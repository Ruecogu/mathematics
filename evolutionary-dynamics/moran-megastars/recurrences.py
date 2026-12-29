"""Rational checks for the two clique equations, deficit increments and finite bounds."""
from fractions import Fraction as F
from math import isqrt

def recurrences(k,r):
    df=dg=F(0)
    for x in range(k,0,-1):
        up=r*x*(k-x)/k
        down=F(x*(k-x+1),k)
        df=(1+up*df)/down
        dg=(F(x,k)+up*dg)/down
        assert df==F(k,k-x+1)*sum(r**(j-x)/j for j in range(x,k+1))
        assert dg==(r**(k-x+1)-1)/((r-1)*(k-x+1))
        def inc(y):
            return 1/(r-1)+1/((r-1)**2*y)
        assert (x+1)*inc(x+1)-r*x*inc(x)==-x
    return k

def bound(k):
    A=F(2**k-1,k)
    a=isqrt(isqrt(int(A**3)))
    assert a**4<=A**3<(a+1)**4
    b=k*k
    H=[F(0)]*(k+1)
    for x in reversed(range(k)):
        H[x]=H[x+1]+F(2**(k-x)-1,k-x)
    G=H[0]
    C=sum(H[x]/2**(k-x) for x in range(1,k+1))
    c=2*(2*C+1)/a
    P=(1-F(2,a)-F(2,b+1))/(4*b+1)
    assert c<1 and P>0
    f=(1-c)*(a+2)/4
    lower=2*a*P*f/(G+f)
    assert int(lower)<lower
    print(k,a,int(lower),float(lower-int(lower)))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(sum(recurrences(k,r) for k in range(1,65)
              for r in (F(101,100),F(3,2),F(2),F(17))))
    for k in (48,64,96,128):
        bound(k)
