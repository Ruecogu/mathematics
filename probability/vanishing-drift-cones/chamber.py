"""Finite checks of Appendix B of survival.tex, in the coordinates v."""
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial, exp

def H(x,y):
    # Remove the common factor 32 sqrt(2/pi).
    return x*y*(x*x-y*y) if x>y>0 else 0

def coefficients(order):
    # Weyl alternating sum of exp(t (wa-a).v), before replacement.
    a=(4,2)
    v=(2,1)
    c=[F(0)]*(order+1)
    for p in permutations(range(2)):
        for signs in product((-1,1),repeat=2):
            det=(1 if p[0]==0 else -1)*signs[0]*signs[1]
            power=sum(v[i]*(signs[i]*a[p[i]]-a[i]) for i in range(2))
            for j in range(order+1):
                c[j]+=F(det*power**j,factorial(j))
    return c

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for x in range(2,33):
        for y in range(1,x):
            assert 4*H(x,y)==H(x-1,y)+H(x+1,y)+H(x,y-1)+H(x,y+1)
    c=coefficients(6)
    # kappa = pi/(8*4!), with two factors 32 sqrt(2/pi) H(2,1).
    predicted=F(2*(32*H(2,1))**2,8*factorial(4))
    assert not any(c[:4]) and c[4]==predicted
    # exp(2)>1+2+2+8/6=19/3. Use a rational lower bound.
    assert 500*(1-F(3,19)-F(3,19)**2)>predicted
    print('Taylor', *c)
    print('unperturbed',predicted,'first-step lower estimate',500*(1-exp(-2)-exp(-4)))
