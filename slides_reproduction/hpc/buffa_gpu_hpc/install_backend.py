#!/usr/bin/env python3
"""Build a separate CUDA source tree from a verified pinned CPU checkout."""
from pathlib import Path
import argparse, hashlib, json, shutil, subprocess, tempfile
PIN='8008e6e171b064ee925aca61a9dde3228104dedf'
EXPECTED={'model.py':'923e23143b06f6e8ca1031fa0ab2602f37527042f90bb26c054f0f3bc990f056',
'aggregation.py':'da0681aebbfce926b8668109189b2363c9afe83e224cc43afeca70e6b47c7fd3',
'pipeline.py':'6fb97d3b983969372e1142179d9d808e5f6373343857cc1d132017e2ef7f72f8',
'robustness_checkpoint.py':'d8410e89bade2e7865f0f0cdeb46fe381727e3a195f84747aa562a1199a673fc'}

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def once(s,a,b):
    if s.count(a)!=1: raise RuntimeError('Unexpected pinned source: '+a[:100])
    return s.replace(a,b,1)

def patch_model(s):
    start=s.index('def _fit(x, config, sample_weight):')
    end=s.index('\ndef fit_cyclops',start)
    f=s[start:end].replace('def _fit(', 'def _fit_gpu(',1)
    a=f.index('        first = {name:'); b=f.index('        for epoch in range',a)
    f=f[:a]+'        trainer = GPUTrainer(train, train_weights, params, cfg)\n'+f[b:]
    f=once(f,'                score, _, metrics = loss_and_gradients(', '                params = trainer.parameters()\n                score, _, metrics = loss_and_gradients(')
    a=f.index('            for batch in batches:'); b=f.index('    if best is None:',a)
    f=f[:a]+'            trainer.epoch(batches)\n'+f[b:]
    f=once(f,'"numpy_affine_unit_circle_affine_autoencoder"','"cuda_fp64_affine_unit_circle_affine_autoencoder"')
    f=once(f,'"config": asdict(cfg),','"config": asdict(cfg), "cuda_backend": gpu_identity(),')
    return s+'\nfrom .gpu_backend import GPUTrainer, gpu_identity\n'+f+'\n_fit_cpu = _fit\n_fit = _fit_gpu\n'

def inventory(root):
    return {str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and '__pycache__' not in p.parts and p.suffix!='.pyc' and p.name!='CUDA_SOURCE.json'}

def main():
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);args=p.parse_args()
    src,dst=args.source.resolve(),args.destination.resolve()
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=src,text=True).strip()!=PIN: raise RuntimeError('Wrong source commit')
    if subprocess.check_output(['git','status','--porcelain','--untracked-files=no'],cwd=src,text=True).strip(): raise RuntimeError('Source has modified tracked files')
    if dst.exists():
        m=json.loads((dst/'CUDA_SOURCE.json').read_text())
        if m['source_commit']!=PIN or m['files']!=inventory(dst) or m['installer_sha256']!=sha(__file__) or m['backend_sha256']!=sha(Path(__file__).with_name('gpu_backend.py')): raise RuntimeError('CUDA checkout changed; preserve it and use a new destination')
        print('Existing CUDA source verified',dst);return
    tmp=Path(tempfile.mkdtemp(prefix='cuda_source_',dir=dst.parent))
    try:
        tracked=subprocess.check_output(['git','ls-files','-z','--','slides_reproduction/census_cyclops','slides_reproduction/reproduction_specification'],cwd=src).decode().split('\0')
        for f in filter(None,tracked):
            a=src/f; b=tmp/f
            if a.is_symlink() or not a.is_file(): raise RuntimeError('Missing or symlink tracked source '+f)
            b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)
        root=tmp/'slides_reproduction'/'census_cyclops'
        for name,h in EXPECTED.items():
            if sha(root/name)!=h: raise RuntimeError('Pinned source hash mismatch: '+name)
        model=root/'model.py';model.write_text(patch_model(model.read_text()))
        a=root/'aggregation.py';a.write_text(a.read_text()+'\n_topk_cosine_cpu = _topk_cosine\nfrom .gpu_backend import gpu_topk_cosine as _topk_cosine\n')
        a=root/'pipeline.py';a.write_text(once(a.read_text(),'"downstream.py", "pipeline.py")','"downstream.py", "pipeline.py", "gpu_backend.py")'))
        a=root/'robustness_checkpoint.py';s=a.read_text();s=once(s,'"machine": platform.machine(), "packages": versions}', '"machine": platform.machine(), "packages": versions,\n            "cuda_backend": __import__(__package__ + ".gpu_backend", fromlist=["gpu_identity"]).gpu_identity()}');a.write_text(s)
        shutil.copy2(Path(__file__).with_name('gpu_backend.py'),root/'gpu_backend.py')
        for a in root.glob('*.py'): compile(a.read_text(),str(a),'exec')
        m={'source_commit':PIN,'installer_sha256':sha(__file__),'backend_sha256':sha(root/'gpu_backend.py'),'files':inventory(tmp)}
        (tmp/'CUDA_SOURCE.json').write_text(json.dumps(m,indent=2)+'\n');tmp.rename(dst)
    except BaseException:
        shutil.rmtree(tmp);raise
    print('CUDA source prepared',dst)
if __name__=='__main__': main()
