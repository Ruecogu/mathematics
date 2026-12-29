"""Stage 1. Run python -B compile.py TAG."""
from pathlib import Path
import subprocess, sys, os, json, hashlib, shutil


if not __debug__: raise RuntimeError("enable assertions")
base=Path(__file__).resolve().parent
assert len(sys.argv) ==2 and sys.argv[1].isascii() and sys.argv[1].isalnum()
for name,digest in json.loads((base/'sources.json').read_text('ascii')).items():
    assert hashlib.sha256((base/name).read_bytes()).hexdigest()==digest,name
out=base/('run-'+sys.argv[1])
out.mkdir(exist_ok=False)
os.environ.update(TEMP=str(out),TMP=str(out),PYTHONIOENCODING='utf-8')
base=base/'mid'
rustc=os.environ.get('RUSTC')
if not rustc:
    rustc=subprocess.check_output(['rustup','which','rustc']).decode().strip() if shutil.which('rustup') else shutil.which('rustc')
assert rustc
exe=out/('integer.exe' if os.name=='nt' else 'integer')
assert not exe.exists()
version=subprocess.check_output([rustc,'--version']).decode().strip()
link=[]
if os.name=='nt' and 'windows-msvc' in subprocess.check_output([rustc,'-vV']).decode():
    link=['-C','linker=rust-lld','-C','linker-flavor=lld-link']
subprocess.run([rustc,*link,'--edition','2021','-C','opt-level=3','-C','overflow-checks=yes','-C','debuginfo=0','-C','panic=abort',str(base/'integer.rs'),'-o',str(exe)],cwd=out,check=True)

digest=hashlib.sha256(exe.read_bytes()).hexdigest()
with (out/'compiled.json').open('x',encoding='ascii') as o:
    json.dump([version,digest,hashlib.sha256((base/'integer.rs').read_bytes()).hexdigest()],o)
print(version,digest)
