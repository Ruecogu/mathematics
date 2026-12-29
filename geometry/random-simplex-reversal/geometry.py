"""Exact scalar checks supplemental to the integral derivations."""
from fractions import Fraction as Q
from math import comb
from moments import free,anchor

def constants():
    j0=Q(2,81)*sum(Q(comb(4,k)*(-1)**k*2**(4-k),k+3) for k in range(5))
    j1=Q(2,243)*sum(Q(comb(5,i)*comb(5-i,j)*3**(5-i-j)*(-1)**(i+j)*2**(7+i),(7+i)*(4+j)) for i in range(6) for j in range(6-i))
    j2=Q(2,16)*Q(4,3)**5*Q(1,8)*(Q(1,7)-Q(2,8)+Q(1,9))
    assert j0==Q(22,945) and j1+j2==Q(3988,535815) and 3*(j1+j2)/j0==Q(1994,2079)
    def atan(n):
        x=sum(Q((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(6))
        return x,x+Q(1,13*n**13)
    assert Q(31415,10000)<16*atan(5)[0]-4*atan(239)[1]
    assert 16*atan(5)[1]-4*atan(239)[0]<Q(355,113)
    # 24 det E[XX^t] and 120 det Cov(X) on the original 4D cone
    assert free(0)==anchor(0)==1
    assert anchor(1)==10*24*Q(2,15)**3*Q(1,15)
    assert free(1)==10*120*Q(2,15)**3*Q(2,75)
    ball_moments()
    bound(4,31)
    assert inv(4)==Q(2145,4096) and bound(4)>Q(1003,1000)

from bisect import bisect_left
def cosine(k):
    # upper bound for integral_0^{pi/2} cos^k
    return Q(355,226) if k==0 else Q(1) if k==1 else Q(k-1,k)*cosine(k-2)

def halfgamma(n):
    # Gamma(n/2) with sqrt(pi) factored out if n is odd
    return Q(1) if n in (1,2) else Q(n-2,2)*halfgamma(n-2)

def inv(d):
    a,b,c,e=d*d+1,d+2,d*d+2,d+1
    assert a%2+b%2==c%2+e%2
    return halfgamma(a)*halfgamma(b)/(halfgamma(c)*halfgamma(e))

def poly(d):
    # g(z) = even part of (1+f(z))^(d+1) minus 1.
    # In dimension 3 use f(z)>=z. Clear all denominators by 16.
    a={}
    for k in range(2,d+2,2):
        if d!=4:
            a[k]=16*comb(d+1,k)
        else:
            for j in range(k+1):
                r=k+2*j
                a[r]=a.get(r,0)+(16>>k)*comb(5,k)*comb(k,j)*3**(k-j)*(-1)**j
    assert sum(a.values())==16*(2**d-1)
    return a

def bound(d,n=4096,D=10**10):
    def weights(k):
        return [D*2*n*n*(n*n-i*i)**k//(n*n+i*i)**(k+1) for i in range(1,n+1)]
    a,b=weights(d-2),weights(d*d)
    t=[D*2*i*n//(n*n-i*i) for i in range(n)]
    p=poly(d)
    # Prefix sums for each monomial up to the clipping point.
    def prefix(k):
        r=[0]
        for v,w in zip(t,b):
            r.append(r[-1]+w*v**k)
        return r
    sums={k:prefix(k) for k in [0,*p]}
    def row(i):
        m=bisect_left(t,(D*D+t[i]-1)//t[i]) if t[i] else n
        return sum(Q(c*t[i]**k*sums[k][m],D**(2*k)) for k,c in p.items())+sum(p.values())*(sums[0][-1]-sums[0][m])
    total=sum(w*row(i) for i,w in enumerate(a))
    # Unaccelerated cross-check on small grids.
    if n<=40:
        brute=0
        for i,w in enumerate(a):
            for j,v in enumerate(b):
                z=min(Q(1),Q(t[i]*t[j],D*D))
                f=(3*z-z**3)/2 if d==4 else z
                brute+=w*v*8*((1+f)**(d+1)+(1-f)**(d+1)-2)
        assert total==brute
    return inv(d)*(1+total/(16*D**2*n**2*cosine(d-2)*cosine(d*d)))



def ball_moments():
    # Test the two shape parameters directly against the unsplit coefficient.
    from math import prod
    for d in (2,3,4,5,6,8,11,19,32):
        for k in range(1,8):
            a=1+Q(d,2)
            b=(d+1)*(a+k-1)
            ratio=prod((b-j)/(a+j) for j in range(k))
            m=Q((d+1)**(d+1),d**d)**k
            for i in range(1,d+1):
                u=Q(d,2)+Q(i,d+1)
                v=Q(1,2)+Q(i,d*(d+1))
                m*=prod((u+j)/(u+v+j) for j in range(k))
            assert m==ratio
            if k==1:assert m==d+1
    print("63 checks of the independent beta factors passed.")
