"""Rational counterchecks. Not required by verify.py."""
import verify as v
from itertools import product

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


M=v.M
def recurrence(y,k):
    u=1;w=y
    for _ in range(k):
        u,w=w,2*y*w-u
    return u
def check_polynomial():
    n=0
    for k in (3,5,7):
        pts=[i*(M//1024) for i in range(-1024,1025)]
        for x,y in v.crit[k]:
            pts.extend(range(x-2,y+3))
        for x in pts:
            assert v.odd(x,k)==(M*recurrence(Q(x,M),k))//1
            n+=1
    print('odd floors',n)
def check_phase(trial):
    v.trial=trial
    modes=(4,6,10) if trial else (0,2,8,12,14)
    ed=v.grid(False,trial)
    m=len(ed)-1
    count=0
    for t in range(2048):
        i=t*1499%(m//2)
        j=(i,m-i-1,i+t*521%(m-2*i),min(m-i-1,v.bisect_left(ed,4*M+ed[i])))[t%4]
        A,B=ed[i:i+2];C,E=ed[j:j+2]
        values=v.phase(A,B,C,E)
        for p,q in ((A,C),(B,E),(A,E),(B,C),((A+B)//2,(C+E)//2)):
            if p+q>8*M:continue
            x=Q((p+q-2*M)**2,2*(M+p)*(M+q))-1
            for d,(l,h) in zip(modes,values,strict=True):
                assert l<=M*recurrence(x,d//2)<=h
                count+=1
    print('phase sample',modes,count)
def check_signed_rows():
    # Inject both signs into g_i, g_j, previous jumps and C'H endpoints.
    v.trial=True
    v.L=[3*M,2*M];v.H=[5*M,6*M]
    v.hw=[M,M];v.wl=[M,M]
    count=0
    for a,z in product((-v.T,-81,0,1,v.T),repeat=2):
        v.gs=[[a,z]]
        for lower,upper in [(-7*M,-3*M),(-2*M,M),(0,0),(M,7*M)]:
            for prior in (-100*M,0,100*M):
                s=[1,prior,0,[prior,prior,prior,0,0,0]]
                v.add(s,0,1,M,3*M,0,0,M,2*M,[(M,lower,upper)])
                e,r,R,E,rl,rh=s[3]
                assert E==max((e-prior)*y for y in (M,2*M))
                assert rl==min((r-prior)*y for y in (M,2*M))
                assert rh==max((R-prior)*y for y in (M,2*M))
                for K,u,h,c in product((1,3),(2,6),(3,5),(lower,upper)):
                    actual=Q(a*M*K*u,h+u)/v.T-Q(z*c*u,v.T)
                    assert r<=actual<=R
                    count+=1
    print('signed residuals',count)
check_polynomial()
check_phase(False)
check_phase(True)
check_signed_rows()
print('counterchecks PASS')
