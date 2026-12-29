"""Local-only comparison. Run with python -B -I compare.py. No input files."""
from fractions import Fraction as Q
from sympy import symbols, cancel, pi, Rational as R
h,mu,k,a,b,c = symbols('h mu k a b c')
s2=1-mu**2
x=1-h*h
u=mu*h*k/s2
B=pi/2+a
A=x*B+u
# Ferudun (5), (6), (8). q*sqrt(1-q^2)=u/x on the cut domain.
q2=mu**2*h**2/(s2*x)
for e in [1,-1]:
    be=pi/2+e*a
    t=e*u/x
    fA=x*(be+t)
    fS=x**2*(be-t*(1-2*q2))/4
    fT=x**2*(be/4+t*(5-2*q2)/12)
    fM2=R(4,9)*x**3*(1-q2)**3
    assert cancel(fA-x*be-e*u)==0
    assert cancel(fS-(x**2*be-e*u*(x-2*mu**2*h**2/s2))/4)==0
    assert cancel(fT-(3*x**2*be+e*u*(5*x-2*mu**2*h**2/s2))/12)==0
    assert cancel(fM2-R(4,9)*(1-h**2/s2)**3)==0
C=(pi+2*b-2*h*B-h*A)/3
M=x*A/4+mu*(s2*(pi/2-c)-h*k)/(4*s2)
jp=2*pi*h/3-mu*pi/4+2*(M-h*C)
P=R(1,2)+h*h-h**4/6
for e in [1,-1]:
    old=jp if e==1 else pi*P-jp
    new=P*(pi/2+e*a)-e*(mu*c/2+4*h*b/3-h**3*mu*k/(6*s2))
    assert cancel(old-new)==0
print("Ferudun (5)-(8) versus the section formulas: all scaled moments and both distances match")
# Absolute determinant with the last column reflected. A single height reflection need not preserve volume.
from sympy import Matrix
# Use four distinct points whose reflected fourth height changes the determinant magnitude.
pnts=Matrix([[1,0,0,R(1,4)],[1,R(1,2),0,R(1,4)],[1,0,R(1,2),R(1,4)],[1,0,0,R(1,2)]])
first=abs(pnts.det())
pnts[3,3]*=-1
second=abs(pnts.det())
assert (first,second)==(R(1,16),R(3,16))
print("absolute lifted determinants before/after one height reflection:",first,second)
def atan_pair(q,n):
    term=lambda j:Q((-1)**j,(2*j+1)*q**(2*j+1))
    r=sum(map(term,range(n)))
    return sorted([r,r+term(n)])
al,au=atan_pair(5,52)
bl,bu=atan_pair(239,16)
pl,pu=16*al-4*bu,16*au-4*bl
n=82
ll=sum(Q(2,(2*j+1)*3**(2*j+1)) for j in range(n))
lu=ll+Q(2,(2*n+1)*3**(2*n+1))*Q(9,8)
def bracket(Lminus,Lplus):
    return Q(810,1001)*Lminus**2-Q(18772821,16032016)*Lplus-Q(15509415,2052098048)
nl,nu=bracket(ll,lu),bracket(lu,ll)
assert nl<nu<0 and pl>3
fl=Q(9469773,16032016)-Q(678,5005)*pu+nl/pl
fu=Q(9469773,16032016)-Q(678,5005)*pl+nu/pu
gl,gu=fl-9*pu/1024,fu-9*pl/1024
assert gl>Q(1,2067) and gu<Q(1,2066)
def out(name,l,u):
    m=10**35
    lo=int(l*m); hi=int(u*m)+1
    assert 0<Q(lo,m)<l<u<Q(hi,m) and hi==lo+1
    print(name,lo,hi,"(strict bounds divided by 10^35)")
out("F",fl,fu)
out("F - 9pi/1024",gl,gu)
out("Sylvester 5, not convex position",15*fl/(2*pu),15*fu/(2*pl))
out("4D lift zonoid volume",fl/4,fu/4)
out("E abs(det)",6*fl,6*fu)
d=int(1/gu)
assert Q(1,d+1)<gl<gu<Q(1,d)
print("gap lies strictly between 1/%s and 1/%s"%(d+1,d))
print("All numerical bounds are for the written expression, conditional on the geometric identity.")