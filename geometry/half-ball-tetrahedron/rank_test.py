'Fixed-row-space regression. The two rank targets are expanded by hand before comparison with targets().'
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ
import relations as r
from collections import Counter
c=sorted(set(min(w,r.conj(w)) for w in r.words(4)))
idx={w:i for i,w in enumerate(c)}
base=list(r.eqs(4))
def rank(rows):
    return DomainMatrix({i:{idx[w]:ZZ(a) for w,a in row.items()} for i,row in enumerate(rows) if row},(len(rows),len(idx)),ZZ).rank()
R={'0mmm':3,'m0mm':2,'mm0m':1,'01mm':-1,'0m1m':-1,'0mm1':-1,'m01m':-1,'m0m1':-1,'mm01':-1}
T={'000m':1,'0001':-1}
def target(k):
    d=Counter(T)
    for a in 'ij0':
        for b in 'ij0':
            for e in 'm1':
                w='0'+a+b+e
                d[min(w,r.conj(w))]-=2*(-1)**((a=='0')+(b=='0')+(e=='1'))
    for w,v in R.items():d[w]+=k*v
    return {w:v for w,v in d.items() if v}
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required.')
    q,x=r.targets(4)
    assert R==q['R'] and T==q['T']
    assert target(2)==r.row(*[(w,-2*c) for w,c in x['XUUY'].items()],*T.items(),*[(w,2*c) for w,c in R.items()])
    print('rows',len(base),'cols',len(c))
    ranks=[rank(base+rows) for rows in ([],[target(1)],[target(2)],[R])]
    print('original, +wrong, +correct, +R',ranks)
    assert ranks==[209,210,209,210]
    assert r.elim(target(1),r.pivots(4)) and not r.elim(target(2),r.pivots(4))

    # Subfamilies in the original order, with no additional equations.
    it=iter(base)
    fam=[[],[],[]]
    for w in r.words(4):
        fam[0].append(next(it))
        if 'i' not in w and 'j' not in w:fam[1].append(next(it))
    fam[2]=list(it)
    print('family sizes',list(map(len,fam)))
    from fractions import Fraction as Q
    from math import lcm
    a,b,c0=Q(16,231),Q(77,3072),Q(487673,1025024)
    assert c0-(a+b)/2==Q(376567,878592) and 2*a+b+c0==Q(640,1001)
    # Full fourth-weight line minus its two reference values.
    raw=[(-a,x['UVXY+UXUY']),(a+c0,x['XVUY']),(b,x['XUUY']),
         (-b-Q(376567,878592),T),(-Q(640,1001),R)]
    den=lcm(*(k.denominator for k,h in raw))
    joint=r.row(*[(w,int(k*den)*v) for k,h in raw for w,v in h.items()])
    for omit in (0,1,2,None):
        b={}
        for i,rows in enumerate(fam):
            if i==omit:continue
            for v in rows:
                d=r.elim(v,b)
                if d:b[max(d)]=d
        for name,h in x.items():
            j,l={'XVUY':(2,2),'XUUY':(1,2),'UVXY+UXUY':(3,-2)}[name]
            v=r.row(*[(w,2*y) for w,y in h.items()],*[(w,-j*y) for w,y in T.items()],*[(w,-l*y) for w,y in R.items()])
            assert bool(r.elim(v,b))==(omit is not None)
        assert bool(r.elim(joint,b))==(omit is not None)
        print('omitted family, rank, each target and joint row contained' ,omit,len(b),omit is None)
