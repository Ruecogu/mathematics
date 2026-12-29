from lower import *
from moments import anchor
D=10**12
@cache
def cheb(i):
    if not i:return [1]
    if i==1:return [1,-2]
    p=cheb(i-1)+[0]
    return [2*a-4*b-c for a,b,c in zip(p,[0]+p,cheb(i-2)+[0,0])]
@cache
def moment(i):
    return sum(c*anchor(j) for j,c in enumerate(cheb(i)))
def integral(r):
    return sum(c*moment(i) for i,c in enumerate(r))/D
def valid(h,k,r):
    # q_s(x)+(t-s)q'_s(x) at s=h/B, t=k/B
    a=[0]*(2*len(r)-1)
    for i,z in enumerate(r):
        for j,v in enumerate(cheb(i)):a[2*j]-=v*z
    p=[v*h*h for v in a]
    p[0]+=(2*h-k)*B*D
    if not positive(p,0,h):return False
    p=[0,0,0]+[v*B**2 for v in a]
    p[0]+=D*(2*k-h)*h
    p[1]-=D*3*k*B
    p[2]+=D*3*B**2
    return positive(p,h,B)
