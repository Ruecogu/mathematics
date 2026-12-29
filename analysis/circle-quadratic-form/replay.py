"""Offline source replay in a fresh directory. See README.md."""
from pathlib import Path
import subprocess,sys,os,json,hashlib
from concurrent.futures import ThreadPoolExecutor
from check import check
if not __debug__:raise RuntimeError('enable assertions')
base=Path(__file__).resolve().parent
assert len(sys.argv) in (3,4) and sys.argv[1].isascii() and sys.argv[1].isalnum()
out=base/('run-'+sys.argv[1])
assert (out/'compiled.json').is_file(),'use compile.py first'
workers=int(sys.argv[3]) if len(sys.argv)>3 else 4
assert workers>0
for name,digest in json.loads((base/'sources.json').read_text('ascii')).items():
    assert hashlib.sha256((base/name).read_bytes()).hexdigest()==digest,name
os.environ.update(TEMP=str(out),TMP=str(out),PYTHONIOENCODING='utf-8')
py=[sys.executable,'-B','-X','utf8']
def run(name,args):
    with (out/(name+'.log')).open('x',encoding='utf-8') as o:
        subprocess.run(py+args,cwd=base,stdout=o,stderr=subprocess.STDOUT,check=True)
        if name=='tail':print('proof160.py 0',file=o)
    print('completed',name,flush=True)
def low(group):run(group,['low/verify.py',group])
if __name__=='__main__':
    part=sys.argv[2]
    assert part in ('low','mid','tail','all')
    if part in ('mid','all'):run('middle-replay',['mid/run.py',str(out)])
    if part in ('low','all'):
        run('checks',['checks.py'])
        with ThreadPoolExecutor(min(2,workers)) as pool:list(pool.map(low,['trial','rank']))
    if part in ('tail','all'):run('tail',['tail/proof160.py',str(workers)])
    if part=='all':print(json.dumps(check(out),indent=2))
