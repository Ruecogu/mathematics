"""A second enclosure of each scalar table entry using a rationalized parameter."""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'tail'))
if not __debug__:raise RuntimeError('assertions required')
import tables_exact as table
Q=1<<112
S=1<<384
assert table.Q==Q and __debug__
def atan(n,k):
    return sum(F((-1)**i,n**(2*i+1)*(2*i+1)) for i in range(k))
def pi(k):
    return 4*(atan(2,k)+atan(3,k))
pl=pi(210)*S
pu=pi(211)*S
PL=pl.numerator//pl.denominator
PU=pu.numerator//pu.denominator+1
assert PL<PU and PU-PL<=2

def check_entry(x,negative,lower,upper,scale=Q,scaled=False):
    a=x*(S//scale)
    y=isqrt(S*(S-a if negative else S+a))
    Y=min(S if negative else 3*S, y+1)
    def param(z):
        if negative:
            return a**3*(3*S+z)*S**5//((S+z)**6*(3*S-z))
        return a**3*(3*S+z)*S**2//(16*z*(S+z)**3)
    def pref(z):
        return isqrt((S+z)**3*(3*S-z))//S if negative else isqrt(S*z)
    A=B=S
    b=isqrt(param(Y))
    c=isqrt(param(y))+1
    for i in range(18):
        A,b=(A+b)//2,isqrt(A*b)
        B,c=(B+c+1)//2,1+isqrt(B*c-1)
    assert b>0 and b<=B
    if scaled:
        f=16 if negative else 4
        assert lower*B*(pref(Y)+1)<=f*x*S*S,(x,negative,lower)
        assert upper*b*pref(y)>=f*x*S*S,(x,negative,upper)
        return
    f=8 if negative else 2
    assert lower*B*(pref(Y)+1)<=f*x*PL*S, (x,negative,lower)
    assert upper*b*pref(y)>=f*x*PU*S, (x,negative,upper)
def run():
    for negative in (False,True):
        lo,hi,lut=table.build_fg(negative)
        i=0
        assert lo[0]==hi[0]==0
        x=Q>>84
        end=Q if negative else Q*8
        while x<end:
            i+=1
            check_entry(x,negative,lo[i],hi[i])
            base=1<<(x.bit_length()-1)
            x+=base//(32 if base<Q>>50 else 256 if base<Q>>10 else 4096)
        assert x==end and len(lo)==len(hi)==i+2
        check_entry(x,negative,lo[-1],hi[-1])
        print('G' if negative else 'F',i+1,'positive entries enclosed',flush=True)
def logs(y,n):
    z=(y-1)/(y+1)
    r=2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    return r, r+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def tails():
    p,q=logs(F(2),6)
    assert p>F(693,1000) and q<F(694,1000)
    assert 6*q+logs(F(100,64),6)[1]<F(461,100)
    assert F(23,2)*q<8
    assert 2*F(PU,S)*115/(7*29)+F(3200000,29*2**24)<F(358,100)
    assert F(2,3)*F(194,800)*(48*p-F(461,100))>F(46,10)
    assert 100**6>3**25
    assert F(1,4*2**48)+F(3,2)/(72*p)<F(4,100)
    assert F(24,25)**24/25<F(2,100)
    assert F(6200,79*97)<F(81,100)
    print('analytic tails OK')
if __name__=='__main__':
    tails()
    run()

if __name__=='__main__':
    import runpy,struct
    u=runpy.run_path(str(base/'low'/'verify.py'))
    mid=runpy.run_path(str(base/'mid'/'table.py'))
    for neg in [False,True]:
        L,H=u['table'](neg)
        assert L[0]==H[0]==0
        for i in range(1,len(L)):
            check_entry(u['keys'][i],neg,L[i],H[i],u['M'],True)
        print('low','G' if neg else 'F',len(L)-1,'positive entries enclosed',flush=True)
    count=[0,0]
    for x,l,h,g,G in struct.iter_unpack('<5Q',mid['data']()):
        if x==0:
            assert l==h==g==G==0
            continue
        check_entry(x,False,l,h,mid['X'],True)
        count[0]+=1
        if x<=mid['X']:
            check_entry(x,True,g,G,mid['X'],True)
            count[1]+=1
        else:assert (g,G)==pair
        if x==mid['X']:pair=(g,G)
    print('mid F G',*count,'positive entries enclosed',flush=True)
