"""Independent evaluation of finite sums by concatenation and power series."""
from functools import cache
import mpmath as mp
from pathlib import Path
import sys
mp.mp.dps=75
M=300
char={'i':1j,'j':-1j,'1':1,'m':-1,'0':0}
@cache
def series(w):
    if not w:return [mp.mpf(1)]+[mp.mpf(0)]*M
    assert w[-1]!=0
    a=w[0]
    h=series(w[1:])
    v=[mp.mpf(0)]
    # z*dG/dz = z/(z-a) G_tail
    for n in range(1,M+1):
        v.append(h[n]/n if a==0 else ((n-1)*v[-1]-h[n-1])/(n*a))
    return v
@cache
def half(w):
    return mp.polyval(series(w)[::-1],mp.mpf('0.5'))
def value(w):
    return sum((-1)**j*half(tuple(1-a for a in w[:j][::-1]))*half(w[j:]) for j in range(len(w)+1))
def number(q):
    u,_,v=q.partition('/')
    return mp.mpf(u)/int(v or '1')
def check(data):
    pi=mp.pi
    cap=81*pi*(mp.mpf(55229)/270270-8415*pi/131072)/128
    cut=mp.mpc(0)
    for line in data.splitlines():
        p,w,r,i=line.split()
        z=value(tuple(char[a] for a in w.strip('-')))
        cut+=(number(r)+mp.j*number(i))*(mp.j*pi/2)**int(p)*z
    ans=cap+81*cut/(8*pi**3)
    print(mp.nstr(ans,65))
    assert abs(ans.imag)<1e-64
    L=mp.log(2)
    exact=mp.mpf(9469773)/16032016-678*pi/5005+(810*L**2/1001-18772821*L/16032016-mp.mpf(15509415)/2052098048)/pi
    assert abs(ans-exact)<mp.mpf('1e-65')
    print('absolute difference below 1e-65 (diagnostic)')
if __name__=='__main__':check(sys.stdin.read() if len(sys.argv)>1 else Path(__file__).with_name('coeff.txt').read_text())
