"""Integer witnesses for the six period identities. Python standard library only."""
from collections import defaultdict
from math import gcd
from pathlib import Path
import sys
import relations as r

# Represent the six left sides with right sides subtracted.
def target(n):
    ref,z=r.targets(n)
    for name,a,b,c in {
        2:[('DY',2,-1,0),('XD',6,-1,0)],
        3:[('XUY',1,1,0)],
        4:[('XVUY',1,-1,-1),('XUUY',2,-1,-2),('UVXY+UXUY',2,-3,2)]
    }[n]:
        v=defaultdict(int)
        for row,m in zip([z[name],*ref.values()],[a,b,c]):
            for w,x in row.items():v[w]+=m*x
        yield name,{w:x for w,x in v.items() if x}

def reduce(v,b):
    # Track row provenance using negative integer indices, separate from word keys.
    while True:
        h=max((w for w in v if isinstance(w,str)),default=None)
        if h is None or h not in b:return h,v
        u=b[h]
        a,c=u[h],v[h]
        v={k:v.get(k,0)*a-u.get(k,0)*c for k in v.keys()|u.keys()}
        d=gcd(*v.values())
        v={k:x//d for k,x in v.items() if x}

def generate():
    for n in (2,3,4):
        basis={}
        for i,row in enumerate(r.eqs(n)):
            h,v=reduce({**row,-1-i:1},basis)
            if h is not None:basis[h]=v
        for name,row in target(n):
            h,v=reduce({**row,0:-1},basis)
            assert h is None and v[0]
            if v[0]<0:v={k:-a for k,a in v.items()}
            yield ' '.join([name,str(v[0])]+[f'{-1-i}:{v[i]}' for i in sorted(v,reverse=True) if i<0])

def verify():
    # No elimination is used here. Check each column of every supplied witness.
    lines=Path(__file__).with_name('witness.txt').read_text('ascii').splitlines()
    assert len(lines)==6
    for n in (2,3,4):
        rows=list(r.eqs(n))
        for name,t in target(n):
            label,den,*pairs=lines.pop(0).split()
            assert label==name and int(den)>0
            z=defaultdict(int)
            for item in pairs:
                i,c=map(int,item.split(':'))
                assert 0<=i<len(rows)
                for w,a in rows[i].items():z[w]+=a*c
            assert {w:v for w,v in z.items() if v}=={w:v*int(den) for w,v in t.items()}
            print(name,len(pairs),'rows verified')
    assert not lines

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    if sys.argv[1:]==['--generate']:print(*generate(),sep='\n')
    else:verify()
