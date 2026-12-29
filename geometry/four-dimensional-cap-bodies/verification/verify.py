"""Integer verification for Eight directions. See Appendix A of eight.pdf.
Python >=3.10, standard library. No random choices or external input.
"""
from array import array
from bisect import bisect_right
from fractions import Fraction
from math import isqrt, factorial
from pathlib import Path

Q = 1048576
Z = 10**15
P = 10**11
LEVELS = 1536
EPS_DEN = 10**6  # certify F <= -1/EPS_DEN, including the antipodal limit
assert Z % EPS_DEN == 0
GAP = 512
TOP = 314159265358979323847
SCALE = 10**20


def ceildiv(a,b):
    return -(-a//b)


def atan(n,m):
    return sum(Fraction((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(m))


def trigs():
    # pi/4 = atan(1/2)+atan(1/3). Form angles by a coarse and a fine rotation.
    assert 4*SCALE*(atan(2,42)+atan(3,26)) > TOP-1
    assert 4*SCALE*(atan(2,43)+atan(3,27)) < TOP
    assert TOP*TOP < 10*SCALE*SCALE
    def base(k,n):
        # Reuse the numerator and denominator in each successive Taylor term.
        x,y = k*TOP,n*SCALE
        # 14 terms: through degree 26 or 27. Floor each term in SCALE units.
        p,q,ca,sa=1,1,0,0
        for j in range(14):
            ca+=((-1)**j*p*SCALE)//q
            p*=x
            q*=y*(2*j+1)
            sa+=((-1)**j*p*SCALE)//q
            p*=x
            q*=y*(2*j+2)
        return ca,sa
    assert 2**28*SCALE < factorial(28)
    small=[base(i,Q) for i in range(1024)]
    table=array("q")
    for i in range(512):
        c,s=base(i,1024)
        table.extend(((s*a+c*b)*Z)//(SCALE*SCALE) for a,b in small)
    table.append(Z)
    table.extend(table[1:-1][::-1])
    table.extend(-v for v in table[:])
    assert len(table)==2*Q and 100*Z<SCALE
    lower=[]
    for j in range(LEVELS,-1,-1):
        c,_=base(j,3*LEVELS)
        c-=3
        assert c>0
        lower.append(isqrt((c*Z)**2//(2*SCALE*SCALE+c*c)))
    assert lower==sorted(lower)
    # A composite trapezoidal sum uses one copy of each endpoint, two of all others.
    vals=sorted(lower+lower[1:-1])
    pref=[0]
    for v in vals: pref.append(pref[-1]+v)
    return table,vals,pref


def polar_cdf(beta,A):
    # z=sin(theta); use a chord of either cos(theta) or the unclipped integral.
    rad=S[beta]+2
    b=isqrt((400-A*A)*Z*Z)
    step=GAP
    width=Q//2+beta
    size=ceildiv(width,step)
    def value(x):
        t=20*rad+A*(S[x-Q//2]+2)
        u=max(0,ceildiv(Z*t,b))
        v=max(0,S[x]-2)
        if not v:
            y=2*u
        else:
            j=bisect_right(CUTS,u*Z//v)
            y=ceildiv(j*u*Z-PARTIAL[j]*v,Z*LEVELS)
        return S[x]+2,y
    # Tick numbers are shifted by Q/2, so they start at the south pole.
    heights0=array('q')
    heights1=array('q')
    areas=array('q',[0])
    C0,U0=value(0)
    for i in range(size):
        lo=i*step
        hi=min(width,lo+step)
        h=hi-lo
        C1,U1=value(hi)
        if C0+C1 < U0+U1:
            left,right=C0,C1
        else:
            left,right=U0,U1
        # The selected branch plus theta^2 is convex (radian measure).
        extra=ceildiv(P*5*h*h,2*Q*Q)
        f0=ceildiv(left*P,Z)+extra
        f1=ceildiv(right*P,Z)+extra
        assert 0 <= f0 <= 3*P and 0 <= f1 <= 3*P
        heights0.append(f0)
        heights1.append(f1)
        areas.append(areas[-1]+h*(f0+f1))
        C0,U0=C1,U1
    def integral_at(x,upper):
        if x>=width:return areas[-1]
        assert x>=0
        j,d=divmod(x,step)
        f=heights0[j]
        h=min(step,width-j*step)
        v=(heights1[j]-f)*d*d
        return areas[j]+2*f*d+((v+h-1)//h if upper else v//h)
    def area(anchor,delta):
        # Fold arcsin(sin(...)) at both poles and clip at the target cap latitude.
        # Return 2*P*Q/pi times the upper integral, rounded up.
        offset=anchor+Q//2
        lo=abs(offset-delta)
        hi=Q-abs(Q-offset-delta)
        assert 0<=lo<=hi<=Q
        return integral_at(hi,True)-integral_at(lo,False)
    return area


def parse(p):
    raw=[tuple(map(int,row.split())) for row in p.read_text(encoding="ascii").splitlines()]
    l,n,m=raw[0]
    assert l*TOP < 201*(SCALE//1000)*Q and 516096*128==63*Q
    assert 201**2*(10*20+8*9) < 1000**2*(20-9)
    assert n==488 and m==76 and len(raw)==1+n+m and l==66754
    nodes=raw[1:m+1]
    assert all(len(node)==34 for node in nodes)
    bands=[]
    for r,a,w,j,x in raw[m+1:]:
        assert 0<l<r<=516096 and r-l<66754 and 5<=a<=9 and w>0
        assert 0<=j<m-1 and 0<=x<=10**7
        A,B=nodes[j:j+2]
        v=[(10**7-x)*y+x*z for y,z in zip(A,B,strict=True)]
        assert len(v)==34
        den=sum(z*z for z in v)*100000
        assert den>0
        h=[]
        for z in v:
            y=isqrt((z*z*399996*10**16)//den)
            assert y*y*den <= z*z*399996*10**16 < (y+1)**2*den
            h.append(y if z>=0 else -y)
        assert sum(k*k for k in h)<=399996*10**11<4*10**16
        bands.append((l,r,a,w,h))
        l=r
    assert l==516096
    return bands


def test(a,b,targetB,targetA):
    l,u,_,p,h=a
    n,v,_,q,g=b
    start=l+n
    assert max(u,v)<start<Q
    # Multiply (F + 1/EPS_DEN) by sin(delta), then by Z^2.
    coeff=[]
    curvature=0
    for k in range(17):
        dot=h[2*k]*g[2*k]+h[2*k+1]*g[2*k+1]
        coeff.append(dot*Z//((k+1)*10**16))
        curvature+=ceildiv((k+1)*abs(dot)*Z*Z,10**16)
    coeff[0]+=Z//EPS_DEN
    curvature+=Z*Z//EPS_DEN
    c=S[Q//2+u]-2
    d=S[Q//2+v]-2
    assert c>0 and d>0
    numA=Z**3*p*TOP
    denA=8*q*c*Q*P*SCALE
    numB=Z**3*q*TOP
    denB=8*p*d*Q*P*SCALE
    curvature+=ceildiv(Z**3*p,q*c)+ceildiv(Z**3*q,p*d)
    # Allow a unit for coefficient floors and two units for tabulated sines.
    guard=17*Z+2*sum(map(abs,coeff))
    def at(t):
        if t==Q:return 0
        bound=guard+ceildiv(targetB(u,t)*numA,denA)+ceildiv(targetA(v,t)*numB,denB)
        for k,w in enumerate(coeff,1):
            bound+=w*S[k*t%(2*Q)]
        return bound
    # Include both pole crossings and crossings of target cutoffs.
    kinks=[Q-u-v,Q//2-u,Q//2-v,Q//2+u,Q//2+v]
    cut=sorted({start,Q}|{z for z in kinks if start<z<Q})
    stack=[(l,r,at(l),at(r)) for l,r in zip(cut,cut[1:])]
    leaves=0
    while stack:
        x,y,f,g0=stack.pop()
        assert max(f,g0)<=0,("value",x,y,f,g0)
        # Sharp secant bound (sqrt(-f) + sqrt(-g0))^2, rounded down.
        if 5*curvature*(y-x)**2 <= (-f-g0+2*isqrt(f*g0))*Q*Q:
            leaves+=1
            continue
        m=(x+y)//2
        assert x<m<y,("resolution",x,y,f,g0)
        z=at(m)
        stack.extend(((x,m,f,z),(m,y,z,g0)))
    return leaves


def check(path):
    global S,CUTS,PARTIAL
    S,CUTS,PARTIAL=trigs()
    bands=parse(path)
    from itertools import combinations_with_replacement
    seen=set()
    print("max diagonal numerator / 10^16",max(sum(x*x for x in r[4]) for r in bands))
    total=0
    for A in range(5,10):
        for B in range(A,10):
            # Keys of first have pitch A and are targets from pitch B, and conversely.
            first={i:polar_cdf(row[1],B) for i,row in enumerate(bands) if row[2]==A}
            second=first if A==B else {j:polar_cdf(row[1],A) for j,row in enumerate(bands) if row[2]==B}
            for i,left in first.items():
                for j,right in second.items():
                    if A==B and j<i:continue
                    try:
                        total+=test(bands[i],bands[j],right,left)
                    except AssertionError:
                        print("pair",i,j)
                        raise
                    pair=tuple(sorted((i,j)))
                    assert pair not in seen
                    seen.add(pair)
        print("through",A,"pairs",len(seen), "intervals",total,flush=True)
    assert seen==set(combinations_with_replacement(range(len(bands)),2))
    assert len(seen)==119316
    print("angle subintervals",total)
    print("PASS: F <= -1 /",EPS_DEN)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check(Path(__file__).with_name("eight_cert.txt"))
