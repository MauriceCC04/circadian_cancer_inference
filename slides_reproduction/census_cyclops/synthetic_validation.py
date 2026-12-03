"""Exercise the complete frozen-cohort pipeline on explicitly artificial cells.

Every output carries synthetic evidence labels. This verifies computation and
artifact generation; it is not execution of the presentation's Census cohort.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort import write_synthetic_fixture
from .pipeline import DEFAULT_CONFIG, POPULATIONS, load_config, run, write_json
from .robustness import alignment_score, run as run_robustness


def make_fixture(directory, genes, *, seed=20261203, cells_per_donor=60):
    rng = np.random.default_rng(seed)
    rows, counts, truth = [], [], []
    # Identical periodic gene functions in every named population. Malignant
    # fixture labels merely change the sampling distribution of true phase.
    # Thus concentration in this toy is deliberately NOT a dysfunctional clock.
    offsets = np.linspace(0, 2*np.pi, len(genes), endpoint=False)
    for pop_index, (population, cell_type) in enumerate(POPULATIONS.items()):
        if population == 'epithelial_all':
            continue
        for donor_index in range(3):
            donor = f'fixture_{population}_donor{donor_index}'
            if population == 'malignant':
                phase = rng.vonmises(.5, 1.5, size=cells_per_donor) % (2*np.pi)
            else:
                phase = rng.uniform(0, 2*np.pi, size=cells_per_donor)
            depth_scale = rng.lognormal(0, .35, size=cells_per_donor)
            baseline = 1.8 * (1 + .15*np.sin(np.arange(len(genes))))
            mean = baseline[None] * (1 + .8*np.cos(phase[:,None]-offsets[None])) * depth_scale[:,None]
            x = rng.poisson(mean)
            totals = rng.poisson(6000*depth_scale) + x.sum(axis=1)
            for i in range(cells_per_donor):
                # Stable integer ID becomes release:joinid after freezing.
                joinid = len(rows)
                rows.append({'soma_joinid':joinid,'cell_type':cell_type,'donor_id':donor,
                             'raw_sum':float(totals[i]),'dataset_id':f'fixture_dataset_{pop_index}'})
                truth.append({'soma_joinid':joinid,'true_phase_rad':float(phase[i]),
                              'population':population,'donor_id':donor})
            counts.append(x)
    obs=pd.DataFrame(rows)
    write_synthetic_fixture(directory,obs,np.vstack(counts),genes)
    truth=pd.DataFrame(truth)
    truth.to_csv(Path(directory)/'synthetic_truth_for_validation_only.tsv',sep='\t',index=False)
    write_json(Path(directory)/'synthetic_design.json',{
        'evidence_kind':'synthetic_fixture','seed':seed,'cells_per_donor':cells_per_donor,
        'all_gene_functions_periodic_and_shared_across_populations':True,
        'malignant_label_meaning':'artificial category with nonuniform true-phase sampling; no cancer biology is simulated',
        'truth_used_for_training_or_model_selection':False,
        'purpose':'unit/integration demonstration, never a recovered presentation result'})
    return truth


def validate(out, *, config_path=DEFAULT_CONFIG, include_robustness=True):
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    cfg=deepcopy(load_config(config_path))
    cfg['model'].update(epochs=60,restarts=2,batch_size=128)
    genes=list(dict.fromkeys(cfg['core_text_sensitivity_panel']+cfg['expanded_panel']+cfg['window_genes']))
    fixture=out/'fixture'
    if not (fixture/'freeze.json').exists():
        truth=make_fixture(fixture,genes,seed=cfg['model']['seed'])
    else:
        truth=pd.read_csv(fixture/'synthetic_truth_for_validation_only.tsv',sep='\t')
    write_json(out/'synthetic_analysis_config.json',cfg)
    state=run(fixture,out/'pipeline',config_path=out/'synthetic_analysis_config.json',
              populations=['malignant','epithelial_all','luminal_epithelial'],allow_synthetic=True,resume=True)
    scores=[]
    completed={(item['stage'],item['population']) for item in state['completed']}
    truth_map=truth.set_index('soma_joinid').true_phase_rad
    for population in ['malignant','epithelial_all','luminal_epithelial']:
        file=out/'pipeline'/'core_single_cell'/population/'phases.tsv.gz'
        if ('core_single_cell',population) not in completed or not file.exists():
            continue
        phases=pd.read_csv(file,sep='\t')
        actual=phases.soma_joinid.map(truth_map).to_numpy(float)
        scores.append({'population':population,'stage':'core_single_cell',
                       'circular_agreement_up_to_rotation_and_reflection':alignment_score(phases.phase_rad,actual),
                       'evidence_kind':'synthetic','truth_used_to_train':False,
                       'biological_phase_accuracy_established':False})
    pd.DataFrame(scores).to_csv(out/'synthetic_true_phase_agreement.tsv',sep='\t',index=False)
    robust=None
    if include_robustness:
        robust=run_robustness(fixture,out/'robustness',config_path=out/'synthetic_analysis_config.json',
                              allow_synthetic=True,quick=True)
    summary={'evidence_kind':'synthetic','purpose':'computational verification only',
             'pipeline_status':state['status'],'pipeline_completed_fits':len(state['completed']),
             'pipeline_failures':state['failed'],
             'robustness_completed':robust['completed'] if robust else [],
             'robustness_blocked':robust['blocked'] if robust else [],
             'presentation_Census_cells_used':0,'presentation_biological_results_reproduced':False}
    write_json(out/'SYNTHETIC_EXECUTION.json',summary)
    return summary


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('reproduction_results/synthetic'))
    parser.add_argument('--config',type=Path,default=DEFAULT_CONFIG)
    parser.add_argument('--skip-robustness',action='store_true')
    args=parser.parse_args(argv)
    state=validate(args.out,config_path=args.config,include_robustness=not args.skip_robustness)
    if state['pipeline_failures'] or state['robustness_blocked']:
        raise SystemExit(2)


if __name__=='__main__':
    main()
