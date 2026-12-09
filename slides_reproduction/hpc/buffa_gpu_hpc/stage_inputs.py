"""Extract only the full frozen input archive to a new directory, then verify via pipeline."""
import hashlib, json, shutil, stat, sys, tempfile, zipfile
from pathlib import Path, PurePosixPath
FROZEN='data/census/2025-11-08/frozen_feature_intersection'
CONFIG='data/census/2025-11-08/analysis_feature_intersection.json'
# Exact byte identities from the user's previously reviewed audit ZIP.
EXPECTED={CONFIG:'d501f1a79f432604cb7215503873d7740f782b2b4d0575a0f0328be8a14562d1',
          FROZEN+'/freeze.json':'b97fdf3920ab3a08439f29ab848d72edb89f8c88abe9b0283a1a874b084cd8c4',
          FROZEN+'/export.json':'fc64ac1dbb49b64b2936743283a2c662ebbf1cbc9783a59c34ecd7dffc867da1'}


def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def verify_manifests(directory):
    for name,expected in EXPECTED.items():
        if digest(directory/name)!=expected:
            raise RuntimeError('Input manifest differs from earlier audit: '+name)
    for name in ('freeze.json','export.json'):
        record=json.loads((directory/FROZEN/name).read_text())
        for member,expected in record['files'].items():
            path=directory/FROZEN/member
            if path.is_symlink() or digest(path)!=expected:
                raise RuntimeError('Frozen input file hash mismatch: '+member)
    print('Original audit manifests and all declared input files verified',flush=True)

def stage(archive,dst):
    archive,dst=Path(archive),Path(dst)
    h=digest(archive)
    if dst.exists():
        if json.loads((dst/'transfer.json').read_text())['archive_sha256']!=h:raise RuntimeError('Input archive changed; preserve existing staged files')
        verify_manifests(dst); print('Existing staged input verified');return
    tmp=Path(tempfile.mkdtemp(prefix='input_stage_',dir=dst.parent))
    try:
        with zipfile.ZipFile(archive) as z:
            seen=set();total=0
            for m in z.infolist():
                n=m.filename.rstrip('/'); parts=n.split('/'); mode=stat.S_IFMT(m.external_attr>>16)
                if not n or n in seen or '\\' in n or '\x00' in n or PurePosixPath(n).is_absolute() or any(p in ('','.','..') or ':' in p for p in parts) or mode not in (0,stat.S_IFREG,stat.S_IFDIR) or m.flag_bits&1:raise ValueError('Unsafe archive member '+repr(n))
                seen.add(n); total+=m.file_size
                if not (n.startswith(FROZEN+'/') or n==CONFIG or (m.is_dir() and n in ('data','data/census','data/census/2025-11-08',FROZEN))):raise ValueError('Unexpected archive member '+n)
            if total>4*1024**3:raise ValueError('Archive expands beyond 4 GiB; check quota and contents before changing cap')
            for m in z.infolist():
                p=tmp/m.filename.rstrip('/')
                if m.is_dir():p.mkdir(parents=True,exist_ok=True)
                else:
                    p.parent.mkdir(parents=True,exist_ok=True)
                    with z.open(m) as a,p.open('xb') as b:shutil.copyfileobj(a,b)
        for n in (CONFIG,FROZEN+'/freeze.json',FROZEN+'/export.json',FROZEN+'/counts.npz',FROZEN+'/obs.tsv.gz',FROZEN+'/genes.json'):
            if not (tmp/n).is_file():raise ValueError('Missing '+n)
        verify_manifests(tmp)
        (tmp/'transfer.json').write_text(json.dumps({'archive_sha256':h,'uncompressed_bytes':total},indent=2)+'\n');tmp.rename(dst)
    except BaseException:shutil.rmtree(tmp);raise
    print('Staged',total,'bytes')
if __name__=='__main__':stage(*sys.argv[1:])
