"""Stage 2. Rational-table replay. Output directory is supplied by replay.py."""
from pathlib import Path
import subprocess, sys, os, shutil, hashlib
from table import data
if not __debug__: raise RuntimeError("assertions required")
base=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve()
import json
exe=out/('integer.exe' if os.name=='nt' else 'integer')
version,digest,source=json.loads((out/'compiled.json').read_text('ascii'))
assert source==hashlib.sha256((base/'integer.rs').read_bytes()).hexdigest()
assert digest==hashlib.sha256(exe.read_bytes()).hexdigest()
print(version,flush=True)
tab=data()
print('AGM',hashlib.sha256(tab).hexdigest(),flush=True)
for a,b,k,n,t in [(16,126,32,128,32),(128,158,64,256,32),(160,318,64,256,32),(320,382,128,256,64)]:
    r=subprocess.run([str(exe),*map(str,(a,b,k,n,t))],input=tab,stdout=subprocess.PIPE,check=True)
    modes=[]
    for l in r.stdout.decode().splitlines():
        print(l,flush=True)
        assert l.startswith('PASS ')
        d,*v=map(int,l.split()[1:])
        modes.append(d)
    assert modes==list(range(a,b+1,2))
    print('COVER',a,b,len(modes),flush=True)
print('COMPLETE')
