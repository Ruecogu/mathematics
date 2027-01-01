"""Certificates in Information in the Pairing. Python 3.13, standard library.
Run python -B -X utf8 verify.py. All proof comparisons are rational.
"""
from fractions import Fraction as Q
from itertools import product
from functools import cache
from pathlib import Path
from math import factorial

bits = (0, 1)
pairs = list(product(bits, repeat=2))
refs = [
[19958613,33554433,33554432,47150252,20053887,36419318,30704262,47068359,20040506,30689547,36404603,47054978,19185174,33554432,33554432,47923691],
[25872494,33554432,33554432,41236371,26827049,36281032,30834435,40288262,26820603,30827833,36274430,40281816,25329858,33554432,33554432,41779007],
[4169117,5576669,43985593,48456809,131738,23953835,634002,65911127,5550204,14211775,44363083,58459838,7389474,54468136,12230572,60123172],
[13806278,31457688,63873093,65867627,13806278,31457688,63873093,65867627,14261560,63811833,31585484,65836896,14261560,63811833,31585484,65836896]]
def milli(*a): return tuple(Q(i,1000) for i in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b,strict=True))
def prob(y,q): return q if y else 1-q

def series(t):
    z=(t-1)/(t+1)
    return 2*sum(z**j/j for j in range(1,36,2))

@cache
def log(r):
    assert r>0
    t,j=Q(r),0
    while t<1: t,j=t*2,j-1
    while t>=2: t,j=t/2,j+1
    mid=series(t)+j*series(Q(2))
    tail=2*Q(1,3)**37/(37*(1-Q(1,9)))
    return mid+min(j,0)*tail,mid+(1+max(j,0))*tail

def lin(*terms):
    lo=hi=0
    for a,(l,u) in terms:
        lo+=min(a*l,a*u)
        hi+=max(a*l,a*u)
    return lo,hi

def H(p):
    assert sum(p)==1 and min(p)>0
    return lin(*[(-x,log(x)) for x in p])
def h(t): return H([1-t,t])
def exact(t): return (t,t)
def show(name,x):
    print(name,*(format(float(a),'.14f') for a in x))

W=[milli(14,596,122,967),milli(93,902,508,508)]
d=[milli(1157,2343),milli(3405,1283)]
u=[milli(-720,-675),milli(-102,464)]
kappa=[Q('0.108081'),Q('0.102802'),Q('-.7236'),Q('-.2095')]
params=[milli(80,200,424),milli(38,400,203)]
limits=[]
for j in range(4):
    i=j%2
    upper=[]
    for ref,(f,g) in zip(refs[j],product(pairs,repeat=2),strict=True):
        w=[];r=[]
        for x in bits:
            if j<2:
                t,b,a=params[i]
                l=2*f[x]-1
                z=(1+(2*x-1)*(t+b*l))/2
                reward=a*(2*x-1)*sum(prob(y,z)*(2*g[y]-1) for y in bits)-Q('.016')*l
            else:
                z=W[i][2*x+f[x]]
                reward=u[i][x]-d[i][x]*sum(prob(y,z) for y in bits if g[y]!=x)
            w.append(z);r.append(reward)
        nu=(1-Q(ref,2**26),Q(ref,2**26))
        q=dot(nu,w)
        for x in bits:
            bx=r[x]-log(nu[x])[0]+w[x]*log(q)[1]+(1-w[x])*log(1-q)[1]
            upper.append(bx)
    assert len(upper)==32 and max(upper)<kappa[j]
    limits.append(max(upper))
    print('column',j+1,'upper maximum',float(max(upper)))
if Path('main.tex').exists():
    tex=Path('main.tex').read_text(encoding='utf-8-sig')
    rows=tex.split('% BEGIN POINTS\n')[1].split('% END POINTS')[0].splitlines()
    assert len(rows)==16
    for row,fg,nums in zip(rows,product(pairs,repeat=2),zip(*refs),strict=True):
        assert row.split('&')[0].strip()==''.join(str(t) for a in fg for t in a)
        assert tuple(map(int,row.rstrip(' \\').split('&')[1:5]))==nums

# Signed model, including the optional noisy type output.
v=params[0][0]*params[1][1]+params[1][0]*params[0][1]
Dpair=(params[0][2]*(1-params[1][1])+params[1][2]*(1-params[0][1]))/2
assert Dpair==Q('.2084') and v==Q('.0396')
assert sum(Q(20**j, factorial(j)) for j in range(30))>10**8
loss=(kappa[0]+kappa[1])/2+Q(1,10**8)-(params[0][2]+params[1][2])/2+Dpair
F=lin((1,log(2)),(-1,h((1+v)/2)))
assert loss==Q('.00034151') and F[0]/2>v*v/4==Q('.00039204')
assert v*v/4-loss==Q('.00005053')
assert h(Q(1,10**9))[1]<Q('.00000003')
show('F(v)/2',lin((Q(1,2),F)))

# Free actions. Average over actual binary physical outputs and both masks.
p=milli(179,113,89,619)
g=[(0,0),(1,0),(1,1),(1,1)]
P=[a/4 for a in (milli(292,708)*2+milli(268,732)*2)]
assert min(min(z,1-z) for w in W for z in w)==Q('.014')
marg=[Q(0)]*8
Y=E=D=Q(0)
for mask in bits:
    q=[Q(0)]*4
    for j,(x,z) in enumerate(pairs):
        for i,b in enumerate((x,z)):
            marg[4*i+2*mask+b]+=p[j]/4
            E+=p[j]*(u[i][b]-kappa[i+2])/4
        for y,t in pairs:
            a,b=y^mask,t^mask
            mass=p[j]*prob(a,W[0][2*x+z])*prob(b,W[1][2*z+x])
            idx=2*a+b
            q[idx]+=mass
            Y+=mass*(y+t)/4
            D+=mass*(d[0][x]*(x!=g[idx][0])+d[1][z]*(z!=g[idx][1]))/4
    assert q==list(map(Q,['.200248842','.120466158','.330970158','.348314842']))
assert marg==P and Y==Q(1,2) and E==Q('.278636') and D==Q('.149208933403')
half=Q(1,2)
Rb=lin((1,H(P)),(-1,log(2)),(half,H(q)),(-half,H(p)))
L0=lin((1,H(P)),(-1,log(2)),(1,exact(E-3*Q(1,2**96))))
cut=lin((1,L0),(-1,Rb))
c=lin((1,log(8)),(-1,h(Q('.001'))),(-Q('.001'),log(7)))
for name,r in [('H(P)',H(P)),('Rb',Rb),('L(0)',L0),('cut',cut),('c',c)]:
    show(name,r)
assert 0<Rb[0]<=Rb[1]<Q('1.407630') and c[0]>H(P)[1]
assert Q('.156750095352')<cut[0]<=cut[1]<Q('.156750095353')
assert Q('1.407629176392')<Rb[0]<=Rb[1]<Q('1.407629176393')
assert Q('2.069588376418')<c[0]<=c[1]<Q('2.069588376419')
assert Q('1.564379271745')<L0[0]<=L0[1]<Q('1.564379271746')
assert c[0]-H(P)[1]>Q('.09')
assert H(P)[0]-log(2)[1]-h(Q('.14'))[1]-Q('.14')*log(7)[1]>0
assert c[0]-Rb[1]>Q('.6619592')
assert c[1]-L0[0]+Q('.1567')<Q('.6619092')
for bound,goal in zip(limits,map(Q,['.10808039','.10280183','-.72365161','-.20954123']),strict=True):
    assert bound<goal
for t,gap in [(D,'.00754116'),(Q('.149708933403'),'.00704116'),(Q('.1567'),'.00005009535')]:
    assert cut[0]-t>Q(gap)
    print('D',float(t),'certified gap >',gap)
assert L0[0]-Q('.149708933403')>Q('1.414670')
assert c[0]-Q('1.407640')>c[1]-L0[0]+Q('.149708933403')+Q('.007030')
print('PASS')
