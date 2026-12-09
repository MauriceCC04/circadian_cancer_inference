"""Basic local process flock and rename checks; not a distributed durability guarantee."""
import fcntl, hashlib, pathlib, subprocess, sys, tempfile
root=pathlib.Path(sys.argv[1])
with tempfile.TemporaryDirectory(prefix='filesystem_probe_',dir=root) as name:
    p=pathlib.Path(name); lock=p/'lock'
    code='''import fcntl,sys
with open(sys.argv[1], 'a+b') as f:
    try:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:
        sys.exit(0 if sys.argv[2]=='blocked' else 2)
    sys.exit(0 if sys.argv[2]=='free' else 3)
'''
    with lock.open('a+b') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        subprocess.run([sys.executable,'-c',code,str(lock),'blocked'],check=True)
    subprocess.run([sys.executable,'-c',code,str(lock),'free'],check=True)
    a=p/'stage';a.mkdir();(a/'payload').write_bytes(b'checkpoint probe\n');b=p/'complete';a.rename(b)
    assert not a.exists() and (b/'payload').read_bytes()==b'checkpoint probe\n'
print('PASS same-node process lock/release and directory rename; not a distributed crash-durability test')
