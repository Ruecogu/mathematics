"""Small rational checks for the manuscript. No external inputs."""
from fractions import Fraction as F
from math import factorial as fac
from itertools import product
if not __debug__:raise RuntimeError
# Machin arctangent series.
def atan(n,k):
    return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(k))
assert 16*atan(5,8)-4*atan(239,9)>F(314159,100000)
assert 16*atan(5,9)-4*atan(239,8)<F(22,7)
assert F(1024,405)<F(64,25)
assert 13**2*4<7*10**2 and F(43,13*432)<F(1,128)
assert sum(F(1,fac(i)) for i in range(6))+F(7,6*fac(6))<F(68,25)
assert F(68,25)**7<9*128 and F(32*22,7*63)<F(8,5)
assert 16*F(10001,10000)<F(1001,1000)**2*(1+F(9999,10000))**3*(3-F(9999,10000))
assert F(30,31)*2*744==1440 and F(1440,24)==60
print('P4 through P7 rational checks passed')
# Trigonometric intercepts by rational lower bounds on arccos.
last=old_m=old_b=0
for M,B,H in [(500,2114,317560),(1600,12168,573513),(2700,26829,752474),(3633,42090,880585)]:
    m=F(M,10000);b=F(B,100000);h=F(H,10**6)
    assert (b-old_b)/(m-old_m)>last
    last=(b-old_b)/(m-old_m);old_m,old_b=m,b
    assert m<1-2/F(314159,100000)
    assert sum((-1)**k*h**(2*k)/fac(2*k) for k in range(6))>1-m
    assert (b/2+(1-m)*h)**2>2*m-m*m
print('four rational intercepts passed')
# endpoint constants
def log_bounds(y):
    z=(y-1)/(y+1)
    a=2*sum(z**(2*k+1)/(2*k+1) for k in range(6))
    return a,a+2*z**13/(13*(1-z*z))
L,H=log_bounds(F(2))
assert F(693,1000)<L<H<F(694,1000)
assert 6*H+log_bounds(F(100,64))[1]<F(461,100)
assert F(2,3)*F(194,800)*(48*L-F(461,100))>F(46,10)
assert F(2*22*115,7*7*29)+F(3200*1000,2**24*29)<F(358,100)
assert 100**6>3**25
assert 1-F(1,4*2**48)-F(3,2)/(72*L)>F(96,100)
assert F(1,25)*F(24,25)**24<F(2,100)
assert F(2*31*100,79*97)<F(81,100)
print('two analytic ends passed')
# Quartic discriminant, product, and both changes of variables on rational examples.
N=0
for i in range(1,96):
    y=F(i,32)
    if y==1:continue
    t=y*y-1
    a,b=-t,t+4-4*y
    c,d=sorted([8-t,t+4+4*y])
    assert a<b<c<d
    P=(c-a)*(d-b)
    assert P==(64*y if y>1 else 4*(1+y)**3*(3-y))
    assert (b-a)*(d-c)==4*abs(y-1)**3*(3+y)
    for v in (F(1,5),F(1,2),F(4,5)):
        L=c-a;M=c-b
        u=a+L*(b-a)/(L-M*v)
        du=L*M*(b-a)/(L-M*v)**2
        s=t+u;D=8-s;Z=8*s-(t-u)**2
        assert s*D*Z==(u-a)*(u-b)*(c-u)*(d-u)>0
        assert (D/2)**2-D*Z/(4*s)==-D*t*u/s
        assert du**2*4*v*(1-v)*(P*(1-v)+(b-a)*(d-c)*v)==4*s*D*Z
        N+=1
print('quartic checks',N)

"""Rational arithmetic checks for inequalities used outside the grid."""
from fractions import Fraction as Q
from math import factorial
if not __debug__:raise RuntimeError('assertions required')
b=Q(1,2**36)
a=100*b
u=Q(1,10**6)
# Upper e bound by geometric majorant of the tail, lower bound by finite sum.
assert sum(Q(1,factorial(k)) for k in range(9))+Q(10,9*factorial(9))<Q('2.72')
assert Q('2.72')**81<(1/a)**4
assert sum(Q('.7')**k/factorial(k) for k in range(5))>2
assert 1-a/4-Q(3,2)/(Q('1.5')*Q('20.25'))>Q('.95')
assert (1+a)/(1-a/2)**3<Q('1.001')**2
assert 100**19>50**20
assert (1+Q(8,5)*(u/8)**3)**2*8/(8-u)<Q('1.001')**2
assert (1+Q(8,5)*(1-u/8)**3)>Q('2.599')
assert Q('2.6')**2*8/(8-u)<Q('2.601')**2
assert Q('2.6')**2<10**6*u*(8-u)
assert 64/(u*u-b*b)<2**64
assert Q('.97')**2*Q('1.04')<1 and Q('.97')*Q('1.01')<1
assert Q('.98')*Q('.97')*Q('20.25')/4>Q('4.81')
diff=Q('3.42')-2*Q(22,7)*Q('3.602')/7
assert diff>0 and diff**2>16000**2*8*b
assert Q('3.42')/Q('4.81')<Q('.82')<Q(53,64)
assert Q('.05')*Q('.95')**19<Q('.02')
assert 2*Q('1.001')/(Q('2.599')*Q('.97'))<Q('.8')
L=1+36*Q('.7')
assert 602**2*2500*b*b*(L*L+L+Q(1,2))<Q(1,10**8)
print('endpoint constants PASS')

assert 23*H/2<8
assert F(98,100)*F(97,100)*(36*F(693,1000)-F(461,100))/4>F(482,100)
assert F(358,100)/F(482,100)<F(82,100)
assert F(32**2,3)*F(22,7)**4/16<46**2
print('joint checks PASS')

# Exact simulation of a discarded binary64 formula, no floating operations.
def step(x):
    assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if Q(2)**k>x:k-=1
    assert -1020<=k<=1020
    return Q(2)**(k-52)
def upper(x):
    if x<0:return -lower(-x)
    unit=step(x)
    r=round(x/unit)*unit
    return r+step(r)
def lower(x):
    if x<0:return -upper(-x)
    unit=step(x)
    r=round(x/unit)*unit
    u=step(r)
    return r-(u/2 if r==2**52*u else u)

g=Q(210271,1048576)
z=Q(-6341879394205695,288230376151711744)
B=Q(7856436152729599,2251799813685248)
a=Q(11,64)*g
old=upper(upper(upper(z*z)/B)-lower(lower(a)*z))
diff=z*z/B-a*z-old
assert diff==Q(1883722686196739459861,151965576243018150804808622964979252854784)>0
print('rejected binary64 formula, deficit',diff)
