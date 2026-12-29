"""Alternative 53-dimensional primitive calculation. Run python -B control.py with assertions enabled."""
import sys
from pathlib import Path
from collections import defaultdict
from functools import cache
from itertools import combinations
import sympy as S
from sympy import QQ_I as G, QQ, Rational as q
source = Path(__file__).resolve().parent
sys.path.insert(0, str(source))
import reduce_ball as rb

def geometry():
    # Signed retained extension r into the opposite half of a disk.
    r, X, B, w = S.symbols("r X B w")
    def dr(f):
        z = S.diff(f,r) + S.diff(f,B)/w - r*S.diff(f,w)/w
        return S.cancel(z.subs(X,w*w+r*r))
    A = X*B + r*w
    M = 2*w**3/3
    U = (X**2*B-r*w*(X-2*r*r))/4
    V = (3*X**2*B+r*w*(5*X-2*r*r))/12
    assert list(map(dr,[A,M,U,V])) == [2*w,-2*r*w,2*r*r*w,2*w**3/3]
    h, m, b, c, k, t = S.symbols("h m b c k t")
    s2 = 1-m*m
    X = 1-h*h
    P = q(1,2)+h*h-h**4/6
    J = P*B-m*c/2-4*h*b/3+h**3*m*k/(6*s2)
    J1 = S.diff(P,h)*B-4*b/3+2*h*h*m*k/(3*s2)
    def dh(f):
        return S.diff(f,h)-h*S.diff(f,k)/k+(S.diff(f,c)+m*(S.diff(f,B)+h*S.diff(f,b))/X)/k
    for a in (dh(J)-J1,dh(J1)-2*(X*B+m*h*k/s2)):
        assert S.rem(S.cancel(a).as_numer_denom()[0], k*k-s2+h*h, k)==0
    assert S.expand(2*h/3-m/4+2*S.integrate((t-h)*(1-t*t),(t,h,1))-(P-2*h/3-m/4))==0
    # Compute the outer cap anew via a trigonometric substitution.
    A = S.integrate(X**5*(P-2*h/3-h*h/8),(h,0,1))
    def moment(j):
        return S.gamma(q(j+1,2))*S.gamma(q(13,2))/(2*S.gamma(q(j+14,2)))
    R = sum(v*moment(i) for (i,),v in S.Poly(P-2*h/3,h).terms())
    assert S.expand(A-R)==q(55229,270270)-8415*S.pi/131072
    y,z = S.symbols("y z")
    t = (z+1/z)/2
    w = S.I*(z-1/z)/2
    s, m = 2*y/(1+y*y), (1-y*y)/(1+y*y)
    assert S.cancel((w+S.I*t*m)/(w-S.I*t*m)-(y*y-z*z)/(1-y*y*z*z))==0
    assert S.cancel((s*w+S.I*m)/(s*w-S.I*m)-(z-y)*(z+1/y)/((z+y)*(z-1/y)))==0
    print('moments, distance derivatives, cap and angle factors OK')

O,E,I = G.zero,G.one,G(0,1)
def intvec(f,x):
    v = S.Poly(f,x)
    assert v.degree() <= 52
    return {j:int(c) for (j,),c in v.terms()}

def inverse():
    # Common denominator D = y^9 (1+y^2)^17 (1-y^2).
    # Primitive N/B, B=y^8(1+y^2)^16. Suppress N[8] to remove the constant.
    y = S.Symbol('y')
    B = y**8*(1+y*y)**16
    D = B*y*(1-y**4)
    cols = {j:intvec((j-8)*y**j*(1-y**4)-32*y**(j+2)*(1-y*y), y)
            for j in range(49) if j!=8}
    for j,f in enumerate([y,y-1,y+1,1+y*y,(1+y*y)/y],49):
        cols[j] = intvec(S.cancel(D/f),y)
    A = S.Matrix(53,53,lambda i,j: cols[list(cols)[j]].get(i,0))
    L = A.inv()
    assert A*L==S.eye(53)
    op = defaultdict(list)
    for (i,j),v in L.todok().items():
        op[j].append((list(cols)[i],G(QQ(v.p,v.q))))
    return op

def shuffle(a,b):
    for idx in combinations(range(len(a)+len(b)),len(a)):
        x,y=iter(a),iter(b)
        yield tuple(next(x) if i in idx else next(y) for i in range(len(a)+len(b)))

@cache
def reg(w):
    # Vanishing constant term of G_{1^k} times the remaining word.
    n = next((j for j,v in enumerate(w) if v!=E),len(w))
    if not n:return {w:E}
    s = defaultdict(lambda:O)
    for z in shuffle(w[:n],w[n:]):
        if z!=w:
            for u,v in reg(z).items():s[u]-=v
    return s

@cache
def lower(w):
    # Taylor series of G_w through order eight.
    if not w:return [E]+[O]*8
    a, t = w[0], lower(w[1:])
    d = [O]
    for j in range(1,9):
        d.append(t[j]/j if a==O else ((j-1)*d[-1]-t[j-1])/(j*a))
    return d

def outer(data):
    op = inverse()
    pool = defaultdict(lambda:defaultdict(lambda:O))
    result = defaultdict(lambda:O)
    correction=defaultdict(lambda:O)
    for (p,w,a),v in data.items():
        pool[p,w][a+9]+=v
        pool[p,w][a+11]-=v
    x = S.Symbol('x')
    factors = {a:intvec(S.cancel(x*(1-x**4)/(x-int(a.x))),x)
               for a in [O,E,-E]}
    for a in (I,-I):factors[a]={1:a,2:E,3:-a,4:-E}
    for size in range(max(len(w) for p,w in pool),-1,-1):
        for (p,w),v in list(pool.items()):
            if len(w)!=size: continue
            coeff = defaultdict(lambda:O)
            for j,u in v.items():
                assert 0<=j<=52
                for i,b in op[j]:coeff[i]+=u*b
            for a,c in [(O,coeff[49]),(E,coeff[50]),(-E,coeff[51]),
                        (I,(coeff[53]-I*coeff[52])/2),(-I,(coeff[53]+I*coeff[52])/2)]:
                if a==O and not w:continue
                for t,q0 in reg((a,)+w).items():result[p,t]+=c*q0
            N = [(j,c) for j,c in coeff.items() if j<=48 and c]
            hi = sum((v for j,v in N),O)/65536
            for t,q0 in reg(w).items():result[p,t]+=hi*q0
            for j,c in N:
                if j<=8:
                    for i in range((8-j)//2+1):
                        result[p,()]-=c*int(S.binomial(-16,i))*lower(w)[8-j-2*i]
                if w and j<=8:
                    for i in range((8-j)//2+1):
                        correction[p]+=c*int(S.binomial(-16,i))*lower(w)[8-j-2*i]
                if w:
                    for k,b in factors[w[0]].items():
                        pool[p,w[1:]][j+k]-=c*b
    assert {p:v for p,v in correction.items() if v}=={2:E/2160}
    print('lower endpoint correction p^2/2160 verified')
    return {k:v for k,v in result.items() if v}

if __name__ == '__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    geometry()
    n,d = rb.reduce_z()
    data = rb.gather(d)
    assert n==17 and len(data)==2155
    out = outer(data)
    chars = {O:'0',E:'1',-E:'m',I:'i',-I:'j'}
    got = {(p,''.join(chars[a] for a in w) or '-'):(str(c.x),str(c.y)) for (p,w),c in out.items()}
    rows = (source/'coeff.txt').read_text(encoding='utf-8').splitlines()
    assert len(rows)==len(got)==71
    for line in rows:
        p,w,a,b=line.split()
        assert got[int(p),w]==(a,b)
    print('alternative outer primitive and finite parts agree with all 71 rows')
