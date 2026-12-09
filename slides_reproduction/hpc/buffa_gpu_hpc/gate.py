"""Fail-closed CUDA gate; run only within allocated GPU job."""
import argparse, hashlib, json, os, subprocess, time, tempfile
from copy import deepcopy
import pandas as pd
from pathlib import Path
import numpy as np
import torch
from census_cyclops import model, aggregation, pipeline
from census_cyclops.cohort import load_frozen
from census_cyclops.circular import kuiper_statistic
from census_cyclops.gpu_backend import GPUTrainer, configure_cuda, gpu_identity, gpu_topk_cosine
from census_cyclops.robustness_checkpoint import runtime_identity
from threadpoolctl import threadpool_limits


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def identity(frozen,config):
    root=Path(pipeline.__file__).parent.parent.parent
    manifest=json.loads((root/'CUDA_SOURCE.json').read_text())
    for n,h in manifest['files'].items():
        if sha(root/n)!=h:raise RuntimeError('CUDA source mismatch: '+n)
    return {'source_manifest_sha256':sha(root/'CUDA_SOURCE.json'), 'scientific_fingerprint':pipeline.implementation_fingerprint(),
            'runtime':runtime_identity(),'config_sha256':sha(config),'freeze_sha256':sha(frozen/'freeze.json'),
            'export_sha256':sha(frozen/'export.json'),'gate_sha256':sha(__file__)}

def timed(f,*a,**kw):
    torch.cuda.synchronize(); t=time.perf_counter(); r=f(*a,**kw);torch.cuda.synchronize();return r,time.perf_counter()-t

def fit_comparison(x,w,cfg):
    with threadpool_limits(limits=1):
        a,tc=timed(model._fit_cpu,x,cfg,w);b,tg=timed(model._fit_gpu,x,cfg,w)
    np.testing.assert_array_equal(a.phase_valid_mask,b.phase_valid_mask)
    assert a.phase_valid_mask.all(),'Pilot has undefined phases'
    d1,d2=a.diagnostics,b.diagnostics
    align=max(abs(np.mean(np.exp(1j*(a.phases-b.phases)))),abs(np.mean(np.exp(1j*(a.phases+b.phases)))))
    v1,v2=float(kuiper_statistic(a.phases)),float(kuiper_statistic(b.phases))
    result={'cpu_seconds':tc,'gpu_seconds':tg,'phase_alignment':float(align),'cpu_kuiper':v1,'gpu_kuiper':v2,
            'cpu_objective':d1['selected_evaluation_objective'],'gpu_objective':d2['selected_evaluation_objective'],
            'cpu_reconstruction':d1['full_training_reconstruction_loss'],'gpu_reconstruction':d2['full_training_reconstruction_loss'],
            'cpu_selected':[d1['selected_restart'],d1['selected_epoch']], 'gpu_selected':[d2['selected_restart'],d2['selected_epoch']]}
    print('FIT',json.dumps(result),flush=True)
    assert align>=.999,'Phase agreement below prespecified pilot threshold'
    assert abs(v1-v2)<=.005,'Kuiper difference exceeds pilot threshold'
    np.testing.assert_allclose(result['cpu_objective'],result['gpu_objective'],rtol=1e-4,atol=1e-6)
    np.testing.assert_allclose(result['cpu_reconstruction'],result['gpu_reconstruction'],rtol=1e-4,atol=1e-6)
    return result

def knn_comparison(q,r,k,*,synthetic=False,all_expression=None):
    with threadpool_limits(limits=1):
        (a,b),tc=timed(aggregation._topk_cosine_cpu,q,r,k,reference_chunk=20000)
    (c,d),tg=timed(gpu_topk_cosine,q,r,k,reference_chunk=20000)
    np.testing.assert_allclose(b,d,rtol=0,atol=1e-12)
    # Order changes among near-equal values are separately counted. Any change
    # of membership must be within 1e-12 of the CPU cutoff and rare.
    changed=0;order_changed=int(np.count_nonzero(np.any(a!=c,axis=1)))
    for j in range(len(q)):
        lost=set(a[j])-set(c[j]); added=set(c[j])-set(a[j])
        if lost or added:
            changed+=1
            for idx in lost|added:
                value=float(np.clip(1-q[j]@r[idx],0,2))
                assert abs(value-b[j,-1])<=1e-12,'Non-tie neighbor membership disagreement'
    result={'queries':len(q),'references':len(r),'k':k,'cpu_seconds':tc,'gpu_seconds':tg,'order_changed_rows':order_changed,'membership_changed_rows':changed,'max_distance_error':float(np.max(abs(b-d)))}
    if all_expression is not None:
        ma=all_expression[a].mean(axis=1); mb=all_expression[c].mean(axis=1)
        result['max_averaged_expression_difference']=float(np.max(abs(ma-mb)))
        result['mean_averaged_expression_difference']=float(np.mean(abs(ma-mb)))
    print('KNN',json.dumps(result),flush=True)
    if synthetic:np.testing.assert_array_equal(a,c)
    else:assert changed/len(q)<=.01,'More than 1% of pilot queries have different neighbor membership'
    return result

def adam_comparison():
    rng=np.random.default_rng(17);x=rng.normal(size=(33,7));w=rng.uniform(.2,3,len(x));p=model._initialize(x.shape[1],rng)
    for lam in (0.,.1,1.):
        cfg=model.ModelConfig(epochs=3,restarts=1,uniformity_weight=lam,learning_rate=.003,batch_size=16)
        t=GPUTrainer(x,w,p,cfg);params={k:v.copy() for k,v in p.items()};m={k:np.zeros_like(v) for k,v in p.items()};v={k:np.zeros_like(z) for k,z in p.items()};step=0
        for _ in range(3):
            perm=rng.permutation(len(x));batches=[perm[:16],perm[16:]]
            for batch in batches:
                _,g,_=model.loss_and_gradients(params,x[batch],w[batch],uniformity_weight=lam,temperature=cfg.temperature,radius_epsilon=cfg.radius_epsilon)
                norm=np.sqrt(sum(np.sum(z*z) for z in g.values()));factor=min(1.,cfg.gradient_clip/max(norm,1e-30));step+=1
                for k in params:
                    z=g[k]*factor;m[k]=.9*m[k]+.1*z;v[k]=.999*v[k]+.001*z*z
                    params[k]-=cfg.learning_rate*(m[k]/(1-.9**step))/(np.sqrt(v[k]/(1-.999**step))+1e-8)
            t.epoch(batches)
            for k,val in t.parameters().items():np.testing.assert_allclose(val,params[k],atol=1e-10,rtol=1e-9)
    print('PASS weighted multi-step Adam, tail batch, CUDA graph capture/replay',flush=True)

def integration_check(parent):
    """Exercise the production CUDA dispatch and resume path with synthetic data only."""
    from census_cyclops.cohort import write_synthetic_fixture
    from census_cyclops import robustness, matched_panel
    cfg=deepcopy(pipeline.load_config())
    cfg['model'].update(epochs=3,restarts=1,batch_size=128)
    cfg['knn'].update(k=50,anchor_cap=60)
    genes=list(dict.fromkeys(cfg['core_text_sensitivity_panel']+cfg['expanded_panel']))
    rng=np.random.default_rng(20261208)
    rows,blocks=[],[]
    for group,cell_type in [('normal','basal cell'),('malignant','malignant cell')]:
        for donor in range(3):
            phases=rng.uniform(0,2*np.pi,60)
            offsets=np.linspace(0,2*np.pi,len(genes),endpoint=False)
            x=rng.poisson(2*(1+.7*np.cos(phases[:,None]-offsets)))
            blocks.append(x)
            for i in range(60):
                rows.append({'cell_type':cell_type,'donor_id':f'{group}_{donor:03d}',
                    'dataset_id':f'synthetic_{group}','collection_id':f'synthetic_{group}',
                    'raw_sum':float(6000+x[i].sum())})
    # Temporary files on the actual persistent filesystem test the actual checkpoint path.
    with tempfile.TemporaryDirectory(prefix='cuda_synthetic_gate_',dir=parent) as name:
        work=Path(name); frozen=work/'frozen'; config=work/'config.json'
        write_synthetic_fixture(frozen,pd.DataFrame(rows),np.vstack(blocks),genes)
        pipeline.write_json(config,cfg)
        a=robustness.run(frozen,work/'robustness',config_path=config,allow_synthetic=True,quick=True,resume=True)
        assert len(a['completed'])==6 and not a['blocked'],a.get('blocked')
        assert a['fits_executed_this_invocation']==46,a
        b=robustness.run(frozen,work/'robustness',config_path=config,allow_synthetic=True,quick=True,resume=True)
        assert len(b['completed'])==6 and not b['blocked'] and b['fits_executed_this_invocation']==0,b
        matched_panel.run(frozen,work/'panel',config_path=config,allow_synthetic=True,quick=True,resume=True)
        manifests=sorted((work/'panel'/'fits').rglob('fit_checkpoint.json'))
        before={str(p.relative_to(work)):sha(p) for p in manifests}
        assert len(before)==8,before
        matched_panel.run(frozen,work/'panel',config_path=config,allow_synthetic=True,quick=True,resume=True)
        after={str(p.relative_to(work)):sha(p) for p in manifests}
        assert before==after,'Completed factorial manifests changed on resume'
    print('PASS synthetic CUDA integration: 46 robustness fits, 8 factorial arms, verified resume',flush=True)
    return {'evidence_kind':'synthetic_software_test','cells':len(rows),'robustness_fits':46,'robustness_resume_new_fits':0,'factorial_arms':8,'factorial_manifests_preserved':True}


def main():
    p=argparse.ArgumentParser();p.add_argument('--frozen',type=Path,required=True);p.add_argument('--config',type=Path,required=True);p.add_argument('--record',type=Path,required=True);p.add_argument('--verify-only',action='store_true');a=p.parse_args()
    configure_cuda(); ident=identity(a.frozen,a.config)
    if a.verify_only:
        prior=json.loads(a.record.read_text());assert prior['status']=='passed' and prior['identity']==ident,'CUDA gate identity changed; do not bypass';print('Verified CUDA gate identity',flush=True);return
    if a.record.exists():raise FileExistsError('Gate record already exists; use --verify-only or new run root')
    rng=np.random.default_rng(918273);r=rng.normal(size=(133,17));r/=np.linalg.norm(r,axis=1,keepdims=True)
    results={'random_knn':knn_comparison(r[[1,4,8,90]],r,10,synthetic=True)}
    r=np.vstack([np.tile([1.,0.],(73,1)),np.tile([0.,1.],(31,1))]);results['tied_knn']=knn_comparison(r[[0,85]],r,50,synthetic=True)
    # Exercise actual cross-block tie merging, not just the small one-tile fixture.
    r=np.vstack([np.tile([1.,0.],(33000,1)),np.tile([0.,1.],(100,1))]);results['cross_tile_ties']=knn_comparison(r[[0,33050]],r,50,synthetic=True)
    adam_comparison()
    results['synthetic_integration']=integration_check(a.record.parent)
    x=rng.normal(size=(35,6));w=rng.uniform(.1,2,len(x));results['synthetic_fit']=fit_comparison(x,w,model.ModelConfig(epochs=3,restarts=1,batch_size=16,evaluation_every=1,seed=12))
    obs,counts,genes,prov=load_frozen(a.frozen);cfg=pipeline.load_config(a.config);pipeline.validate_feature_availability(cfg,genes,prov)
    assert len(obs)==1430625 and len(genes)==38,'Unexpected cohort axes; inspect original archive'
    assert cfg['model']['epochs']==200 and cfg['model']['restarts']==3 and cfg['knn']['k']==50 and cfg['knn']['anchor_cap']==10000
    expression=aggregation.normalize_counts(counts,obs.raw_sum.to_numpy(float))
    del counts
    for pop in ('malignant','epithelial_all'):
        selection=np.flatnonzero(pipeline.population_mask(obs,pop))
        selection=selection[np.argsort(obs.iloc[selection].cell_id.to_numpy(str),kind='stable')]
        population_expression=expression[selection]
        for panel in ('core_panel','expanded_panel'):
            cols=[genes.index(g) for g in cfg[panel] if g in genes]
            x=population_expression[:,cols]
            eligible=np.linalg.norm(x,axis=1)>0
            x=x[eligible]; all_x=population_expression[eligible]
            r=x/np.linalg.norm(x,axis=1,keepdims=True)
            # A small anchor sample against ALL eligible references; not an
            # approximation to the reference pool used by the full workflow.
            q=r[np.sort(rng.choice(len(r),min(len(r),64),replace=False))]
            results[pop+'_'+panel+'_knn']=knn_comparison(q,r,50,all_expression=all_x)
            del r,all_x,q
            if panel=='core_panel':
                sample=x[np.sort(rng.choice(len(x),min(len(x),4096),replace=False))]
                pilot=model.ModelConfig(**{**cfg['model'],'epochs':3,'restarts':1,'evaluation_every':1})
                results[pop+'_short_fit']=fit_comparison(sample,None,pilot)
                # Fixed, smaller biological sample, full original optimizer settings.
                sample=x[np.sort(rng.choice(len(x),min(len(x),1024),replace=False))]
                results[pop+'_full_setting_subset_fit']=fit_comparison(sample,None,model.ModelConfig(**cfg['model']))
            del x
        del population_expression
    record={'status':'passed','identity':ident,'results':results,'pilot_only':True,'cells':len(obs),'genes':len(genes),'peak_cuda_allocated_bytes':torch.cuda.max_memory_allocated(),'peak_cuda_reserved_bytes':torch.cuda.max_memory_reserved()}
    tmp=a.record.with_name(a.record.name+'.tmp');tmp.write_text(json.dumps(record,indent=2)+'\n');tmp.replace(a.record)
    print('PASS all CUDA gate checks; pilot only',flush=True)
if __name__=='__main__':main()
