"""Check a pointwise Laurent minorant via integer Bernstein coefficients."""
from math import comb, lcm
from moments import free,Q
from functools import cache
E=10**24
B=10**5
@cache
def matrix(n):
    d=lcm(*(comb(n,j) for j in range(n+1)))
    return [[d*comb(i,j)//comb(n,j) for j in range(i+1)] for i in range(n+1)]

def good(z,depth):
    if min(z)>=0:return True
    if z[0]<0 or z[-1]<0 or not depth:return False
    n=len(z)-1
    a,b=[],[]
    for j in range(n,-1,-1):
        a.append(z[0]<<j)
        b.append(z[-1]<<j)
        z=[x+y for x,y in zip(z,z[1:])]
    return good(a,depth-1) and good(b[::-1],depth-1)

def positive(p,a,b):
    # coefficients of B^n p((a+(b-a)u)/B)
    n=len(p)-1
    c=[v*B**(n-i) for i,v in enumerate(p)]
    v=[(b-a)**j*sum(comb(i,j)*c[i]*a**(i-j) for i in range(j,n+1)) for j in range(n+1)]
    return good([sum(x*y for x,y in zip(row,v)) for row in matrix(n)],40)

def certify(h,r):
    # P=(r[0]/x + r[1]+r[2]x^2+...)/E
    p=[-r[0]]
    for c in r[1:]:p.extend([-c,0])
    p.pop()
    if not positive(p,0,h):return False
    z=[0,0]+[v*B**3 for v in p]
    for j in range(4):z[j]+=E*comb(3,j)*(-h)**(3-j)*B**j
    return positive(z,h,310000)

def score(r):
    assert r[0]<=0
    alpha=4*81*Q(355,113)*Q(3988,535815)
    return (alpha*r[0]+sum(c*free(i) for i,c in enumerate(r[1:])))/E
