"""Alternative check for the two certificate tables. Run python -B replay.py."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import comb as C, factorial as fac, prod, lcm, isqrt


if not __debug__:
    raise RuntimeError("Enable assertions. Do not use -O or -OO.")

def checked_data():
    def read(name, count):
        rows = [list(map(int, line.split())) for line in
                Path(__file__).with_name(name).read_text("ascii").splitlines()]
        if len(rows) != count:
            raise ValueError(name + ": row count")
        return rows

    free_rows = read("witness.txt", 14)
    anchor_rows = read("anchor.txt", 20)
    cuts = [0, 1000, 1500, 2000, 2500, 3500, 5000, 8500, 12000, 15000, 20000]
    knots = [700, 1250, 1800, 2250, 3000, 4300, 6950, 10000, 13500, 17500]
    endpoints = cuts[1:] + [25000, 34000, 50000, 80000]
    for i, row in enumerate(free_rows):
        if not 3 <= len(row)-1 <= 12 or len(row)-1 != (12 if i<6 else 10):
            raise ValueError("witness.txt: coefficient count")
        if row[0] != endpoints[i] or row[1] > 0:
            raise ValueError("witness.txt: threshold or inverse coefficient")
    lengths = [47, 47, 51, 53, 51, 37, 24, 19, 13, 11]
    for i, row in enumerate(anchor_rows):
        j, side = divmod(i, 2)
        if not 1 <= len(row)-2 <= 53 or len(row)-2 != lengths[j]:
            raise ValueError("anchor.txt: coefficient count")
        if row[:2] != [knots[j], cuts[j+side]] or not cuts[j] < knots[j] < cuts[j+1]:
            raise ValueError("anchor.txt: incomplete or mismatched pair")
    return free_rows, anchor_rows

free_rows, anchor_rows = checked_data()

# Interpolatory quadrature at n+1 equally spaced nodes, exact through degree n.
def nodes(n, width=1):
    x = [F(i*width, n) for i in range(n+1)]
    for a in x:
        p = [F(1)]
        for b in x:
            if a == b: continue
            p = [(s-b*t)/(a-b) for s,t in zip([0]+p,p+[0])]
        yield a, sum(c*width**i/i for i,c in enumerate(p,1))

def integral(n,f,width=1):
    return sum(w*f(a) for a,w in nodes(n,width))

j0 = F(2,81)*integral(6,lambda v:v**2*(2-v)**4)
j1 = F(2,243)*integral(11,lambda x:integral(8,lambda v:x**6*v**3*(3-x-v)**5),2)
j2 = F(1,64)*F(4,3)**5*integral(8,lambda t:t**2*(1-t)**6)
j = j1+j2
assert j0==F(22,945) and j==F(3988,535815) and 3*j/j0==F(1994,2079)
@cache
def rf(n):
    return prod((F(5+2*i,2) for i in range(n)), start=F(1))

def scale(k):
    return F(C(2*k+3,3),8**k)*prod(F(d+2*i) for d in (1,2,3) for i in range(k))

def anchor(k):
    row=[2**k*fac(k+1)]
    for n in range(1,k+1):
        v,r=divmod(row[-1]*(2*n-1),2*(k-n+2))
        assert not r
        row.append(v)
    rowfactor=4/((2*k+4)*rf(k)*row[0])
    sq=[sum(a*b for a,b in zip(row,row[i::-1])) for i in range(k+1)]
    return scale(k)*fac(k)*rowfactor**4*sum(a*b for a,b in zip(sq,reversed(sq)))

def free(k):
    # Euler derivative of R=P^5 gives P ER=5R EP. P is first scaled to integers.
    p={}
    for a in range(k+1):
        for c in range(k-a+1):
            for b in range(k-a-c+1):
                d=k-a-b-c
                p[a,b,c]=4/((4+2*d+2*a+b)*fac(a)*fac(b)*fac(c)*rf(d))
    den=lcm(*(v.denominator for v in p.values()))
    p={e:int(v*den) for e,v in p.items()}
    p0=p.pop((0,0,0))
    @cache
    def coeff(i,h,l):
        n=i+h+l
        if not n: return p0**5
        v=sum((6*(a+b+c)-n)*w*coeff(i-a,h-b,l-c)
              for (a,b,c),w in p.items() if a<=i and b<=h and c<=l)
        q,r=divmod(v,n*p0)
        assert not r
        return q
    out=sum((-1)**j*C(k,j)*fac(k-j)**2*fac(2*j)*coeff(k-j,2*j,k-j) for j in range(k+1))
    coeff.cache_clear()
    return scale(k)*F(out,den**5)

A=list(map(anchor,range(53)))
G=list(map(free,range(13)))
assert A[0]==G[0]==1 and G[1]==2*A[1]==480*F(2,15)**3*F(1,15)
print("a1,f1,f5,f6,f12",A[1],G[1],G[5],G[6],G[12],flush=True)

# Positivity via Mobius substitution x=(a+b*y)/(d*(1+y)), y>=0.
def polynomial_ok(p,a,b,d,depth=0):
    assert depth<=40
    z=[p[-1]]
    power=d
    for j,c in enumerate(reversed(p[:-1]),1):
        z=[b*s+a*t+power*c*C(j,i) for i,(s,t) in enumerate(zip([0]+z,z+[0]))]
        power*=d
    if min(z)>=0:return True
    if min(z[0],z[-1])<0:return False
    return (polynomial_ok(p,2*a,a+b,2*d,depth+1)
            and polynomial_ok(p,a+b,2*b,2*d,depth+1))

B=100000
E=10**24
alpha=4*81*j*F(355,113)
low={}
for h,r,*s in free_rows:
    assert r<=0 and h not in low and 0<h<B and 2<=len(s)<=11 and len(s)<=len(G)
    p=[0]*(2*len(s))
    p[0]=-r
    p[1::2]=[-u for u in s]
    q=[0,0]+[B**3*v for v in p]
    for i,v in enumerate([-h**3,3*h*h*B,-3*h*B*B,B**3]):q[i]+=E*v
    assert polynomial_ok(p,0,h,B) and polynomial_ok(q,h,310000,B)
    low[h]=(r*alpha+sum(G[i]*v for i,v in enumerate(s)))/E

# Evaluate the new anchor tests in the power basis, via the binomial formula.
D=10**12
last=0
u={h:(1-v)*B/h for h,v in low.items()}
u[0]=3*alpha
for i,(h,k,*r) in enumerate(anchor_rows):
    assert 1 <= len(r) <= len(A)
    p=[0]*(2*len(r)-1)
    p[0]=sum(r)
    for n,v in enumerate(r[1:],1):
        for j in range(1,n+1):
            num=(-4)**j*n*C(n+j,2*j)
            assert num%(n+j)==0
            p[2*j]+=num//(n+j)*v
    small=[-v*h**2 for v in p]
    small[0]+=D*B*(2*h-k)
    big=[D*(2*k-h)*h,-3*k*D*B,3*D*B**2]+[-B*B*v for v in p]
    assert polynomial_ok(small,0,h,B) and polynomial_ok(big,h,B,B)
    assert len(p[::2]) == len(r) <= len(A)
    gap=sum(A[j]*v for j,v in enumerate(p[::2]))/D-u[k]
    assert gap>F(1,250)
    if i%2==0:
        assert last==k<h
        point=h
    else:
        assert point==h<k
        last=k
    print(i,h,k,int(10**6*gap),flush=True)
assert last==20000 and i==19
low[B]=(G[6]-F(121,100)*G[5])**2/(1331*G[12])
assert G[6]>F(121,100)*G[5]
for a,b,j in [(20,25,2),(25,34,3),(34,50,4),(50,80,7),(80,100,24)]:
    print(a,b,int(10**12*(low[b*1000]-A[j]*F(200*j,a*(2*j+3))**(2*j)*F(3,2*j+3)**3)))
    assert low[b*1000]>A[j]*F(200*j,a*(2*j+3))**(2*j)*F(3,2*j+3)**3


print("Replay passed.")