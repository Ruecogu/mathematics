"""End-to-end exact algebra. Analytic inputs are in halfball.tex."""
import io
from contextlib import redirect_stdout
from pathlib import Path
from collections import defaultdict
import sympy as sp
import reduce_ball as rb
import relations as rel

def verify():
    if not __debug__:raise RuntimeError('Assertions are required.')
    # Independent rational-function check of every outer partial fraction.
    # Common denominator y^9(1+y^2)^17 leaves polynomials of degree <=50.
    for a in range(-9,42):
        h=rb.pf(a,17)
        assert all((u==rb.O and -7<=k<=9) or
                   (u in (rb.I,-rb.I) and 1<=k<=17) for u,k in h)
        for j in range(1,52):
            y=rb.E*j
            assert sum((v*(y-u)**(-k) for (u,k),v in h.items()),rb.O)==y**a/(rb.E+y*y)**17
    print("51 rational partial fractions verified")
    n,d=rb.reduce_z()
    assert all(k[0]!=6 for k in d)
    # At z=1, (A,B,C)=(2p,2p,p). Collapse the endpoint monomials.
    upper=defaultdict(rb.Q)
    for (j,m,l,a,i),v in d.items():
        if j==5:upper[l+sum(m),a,i]+=v*2**(m[0]+m[1])
    nt=sum(j==5 for j,*_ in d)
    merged=len(d)-nt+len(rb.clean(upper))
    assert (len(d),nt,merged)==(1372,200,1263)
    print("arc terms before and after endpoint substitution:",len(d),merged)
    x=rb.gather(d)
    assert (len(x),len({w for l,w,a in x}),len({(l,w) for l,w,a in x}))==(2155,109,119)
    assert n==17 and all(-9<=a<=41 for k,w,a in x)
    assert max(k+len(w) for k,w,a in x)==4
    out=rb.reduce_y(n,x)
    f=io.StringIO()
    with redirect_stdout(f):rb.show(out)
    actual=Path(__file__).with_name("coeff.txt").read_text().splitlines()
    assert sorted(actual)==sorted(f.getvalue().splitlines())
    print("z terms, y terms, final terms:",len(d),len(x),len(out))
    Q=sp.Rational
    A=Q(16,231)
    B=Q(77,3072)
    C=Q(487673,1025024)
    terms={4:{'':-Q(253973,4612608),'Z':-Q(8415,65536)},
           2:{'Z':Q(4208788,9018009),'XY':C,'XD':-B,'DY':A},
           0:{'XY':-Q(5169805,1731457728),'XUY':Q(4171738,9018009),
              'UVXY':-A,'UXUY':-A,'XVUY':C+A,'XUUY':B,'XXXY':-B}}
    table=defaultdict(int)
    for power,group in terms.items():
        for word,c in group.items():
            for w,u in ([('i',sp.I),('j',-sp.I)] if word=='Z' else rel.formal(word)):
                table[power,w or '-']+=c*u
    assert {k:v for k,v in table.items() if v}=={(int(p),w):Q(a)+sp.I*Q(b) for p,w,a,b in map(str.split,actual)}
    print("compact period identity checked")
    solved=rel.check()
    P,L=sp.symbols('P L')
    xy=P**2/4
    xxx=P**4/48
    lm=xy*L**2/2
    reference={'Q':xy,'QL':xy*L,'T':xxx,'R':lm}
    values={'':1,'Z':-P/2,'XY':xy,'XXXY':xxx}
    for name,weights in solved.items():
        values[name]=sum(Q(c.numerator,c.denominator)*reference[tag] for tag,c in weights.items())
    # Check printed coefficients only after solving. Values used below come from elimination.
    displayed={'DY':xy/2,'XD':xy/6,'XUY':-xy*L,'XVUY':xxx+lm,
               'XUUY':xxx/2+lm,'UVXY+UXUY':3*xxx/2-lm}
    assert solved.keys()==displayed.keys()
    assert all(sp.expand(values[k]-v)==0 for k,v in displayed.items())
    assert terms[0]['UVXY']==terms[0]['UXUY']
    terms[0]['UVXY+UXUY']=terms[0].pop('UVXY')
    terms[0].pop('UXUY')
    cut=sum((sp.I*P/2)**power*sum(c*values[w] for w,c in group.items()) for power,group in terms.items())
    cap=81*P*(Q(55229,270270)-8415*P/131072)/128
    ans=Q(9469773,16032016)-678*P/5005+(810*L**2/1001-Q(18772821,16032016)*L-Q(15509415,2052098048))/P
    assert sp.expand(cap+81*cut/(8*P**3)-ans)==0
    print('cut',sp.collect(sp.expand(cut),P))
    print('F',ans)
    print('numeric diagnostic',ans.subs({P:sp.pi,L:sp.log(2)}).evalf(66))
if __name__=='__main__':verify()
