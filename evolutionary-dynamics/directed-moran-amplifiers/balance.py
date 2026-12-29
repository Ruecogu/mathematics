"""Check level weights, degrees and block counts at selected scales."""
from fractions import Fraction as F

def test(t):
    K=4**t
    I=range(t+1)
    gates=[K//4**i for i in I]
    D=[5*2**i for i in I]
    d=[D[i]+(i<t) for i in I]
    m=sum(gates[i]*D[i] for i in I)
    g=sum(gates)
    h=2*K-2**t
    assert m==5*h and g==(4*K-1)//3
    hub=F(1,h)
    parent=0
    for i in reversed(I):
        core=F(d[i],5*h)
        assert (F(4,5)+F(1,d[i]))*core==(4*core+hub)/5
        flow=(D[i]*core+parent)/d[i]
        assert 0<core<=2 and 0<flow<=F(2*D[i],5*h)
        if i:
            parent=d[i-1]*flow/4
            assert 0<parent<=F(3,2)
    assert flow==F(1,K) and F(m,5)*hub==1
    for n in [2*K*K,2*K*K+1,4*K*K-1,4*K*K]:
        b=n-1-g-m-64*K
        assert K*K<=b<=4*K*K
        E=2*b+64*K+5*m+sum(gates[i]*d[i] for i in I)
        assert 2*n-E==64*K-4*m+g+3>24*K
        q,z=divmod(b,K)
        mass=0
        for size,count in [(q,K-z),(q+1,z)]:
            if not count:
                continue
            gate=flow/size
            outer=b*gate
            assert K<=size<=4*K and F(1,2)<=outer<=2 and outer/b==gate
            assert size*gate==flow
            mass+=size*count*outer
        assert mass/b==1
    print(t,K,g,m,flow,2*n-E)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for t in range(4,13):
        test(t)
