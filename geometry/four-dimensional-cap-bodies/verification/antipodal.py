"""Direct rational antipodal check, using only the original table."""
from fractions import Fraction as F
from math import factorial, isqrt, floor, ceil
from pathlib import Path

if not __debug__:
    raise RuntimeError("No -O")
raw = [list(map(int, s.split())) for s in Path(__file__).with_name("eight_cert.txt").read_text("ascii").splitlines()]
Q = 1 << 20
H = 10**8

def arctan(n, count):
    return sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(count))

# Machin, with alternating enclosures
pl = 16*arctan(5, 16)-4*arctan(239, 7)
pu = 16*arctan(5, 17)-4*arctan(239, 6)
assert 3 < pl < pu < F(22,7)
def trig(x, odd, n):
    return sum((-1)**j*x**(2*j+odd)/factorial(2*j+odd) for j in range(n))

def row(line):
    b,A,rho,k,t = raw[line-1]
    v = [x*10**7+t*(y-x) for x,y in zip(raw[k+1],raw[k+2],strict=True)]
    norm2 = sum(x*x for x in v)
    h = [(-1 if x<0 else 1)*isqrt((x*x*99999*H*H)//(25000*norm2)) for x in v]
    x,y = b*pl/Q,b*pu/Q
    assert 0 < x < y < 1
    return rho,A,h,trig(x,1,12),trig(y,1,13),trig(y,0,12),trig(x,0,13)

def ordered(i,j):
    _,A,_,s,t,c,d = i
    _,_,_,u,v,_,_ = j
    k = isqrt((400-A*A)*10**40)
    a = (20*u-A*t)*10**20/((k+1)*d)
    b = (20*v-A*s)*10**20/(k*c)
    assert 0 < a <= b < 1 and 3*a*a > 1
    return 2*a-1,2*b-1

i,j = row(354),row(374)
D = F(sum((-1)**(k//2)*x*y for k,(x,y) in enumerate(zip(i[2],j[2],strict=True))),H*H)
r = F(i[0],j[0])
a,b = ordered(i,j)
c,d = ordered(j,i)
for name,q in [('anchor first',r),('swapped',1/r)]:
    lo,hi = D+(q*a+c/q)/2,D+(q*b+d/q)/2
    print(name, floor(lo*10**12),ceil(hi*10**12),"units 10^-12")
    assert (hi < F(-2,10000) if q==r else lo > F(14,10000))

