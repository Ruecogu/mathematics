"""Execute the six offline checks from any working directory."""
from pathlib import Path
import subprocess
import sys

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O or -OO.')
    here=Path(__file__).resolve().parent
    for name in ('compare','verify','witness','control','rank_test','check'):
        print('\n['+name+'.py]',flush=True)
        subprocess.run([sys.executable,'-B','-E',name+'.py'],cwd=here,check=True)
    print('\nAll six checks passed.')
