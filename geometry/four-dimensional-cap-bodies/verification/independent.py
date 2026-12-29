"""Independent replay. Run in the review directory with python -I -B -u independent.py."""
from array import array
from bisect import bisect_left
from fractions import Fraction as Rat
from hashlib import sha256
from math import factorial, isqrt
from itertools import accumulate
from pathlib import Path

if not __debug__:
    raise SystemExit('assertions required')
Q = 1 << 20
H = Q // 2
Z, P, R = 10**17, 10**12, 10**27
pi_hi = 3141592653589793238462643384
def atan(q, n):
    return sum(Rat((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(n))
# Machin: tan(4 atan(1/5)) = 120/119. Subtract atan(1/239).
assert pi_hi-1 < R*(16*atan(5,24)-4*atan(239,9))
assert R*(16*atan(5,25)-4*atan(239,8)) < pi_hi
assert 100*pi_hi**2 < 987*R**2
assert 1000*66754*pi_hi < 201*R*Q
assert 2**36*R < factorial(36)
def series(t,n,b):
    # signed terms truncated down; angle and tail each contribute <1, total <20
    assert 0 <= 2*t <= n
    return sum((-1)**j * R * (t*pi_hi)**k // ((n*R)**k * factorial(k))
               for j,k in enumerate(range(b,36,2)))
def sc(i,n):
    return series(i,n,1), series(i,n,0)
# Addition error < 81/R. Rounded to nearest integer with total error < 1.
assert 162*Z < R
lo = [sc(i,Q) for i in range(512)]
quarter = array('q')
for i in range(1024):
    s,c = sc(i,2048)
    quarter.extend(((s*v+c*u)*Z+R*R//2)//(R*R) for u,v in lo)
S = quarter + array('q',[Z]) + quarter[:0:-1]
S.extend(array('q',(-s for s in S[:])))
assert len(S)==2*Q and S[0]==S[Q]==0 and S[H]==Z

src = Path('eight_cert.txt').read_bytes()
assert sha256(src).hexdigest()=='29180bfd0a3e2009087944a6161deb5b8304f8e91f81ea55f8b558d858a401de'
header,*rows=[tuple(map(int,line.split())) for line in src.splitlines()]
assert header==(66754,488,76) and len(rows)==564
nodes=rows[:76]
assert all(len(row)==34 for row in nodes)
caps=[]
diags=[]
left=66754
for right,A,p,j,t in rows[76:]:
    assert 0<right-left<66754 and 5<=A<=9 and p>0 and 0<=j<75 and 0<=t<=10**7
    w=[10**7*x+t*(y-x) for x,y in zip(nodes[j],nodes[j+1])]
    norm=sum(x*x for x in w)
    assert norm>0
    h=[]
    for x in w:
        target=399996*10**11*x*x
        root=isqrt(target//norm)
        assert root*root*norm<=target<(root+1)**2*norm
        h.append(-root if x<0 else root)
    diags.append(sum(x*x for x in h))
    caps.append((left,right,A,p,h))
    left=right
assert left==63*Q//128 and max(diags)<=399996*10**11
print('rows, max diagonal / 10^16, min/max widths:',len(caps),max(diags),
      min(c[1]-c[0] for c in caps),max(c[1]-c[0] for c in caps))

M=1536
psi=[]
for i in range(M+1):
    c=series(i,3*M,0)-20
    assert c>0
    r=isqrt((c*Z)**2//(2*R*R+c*c))
    psi.extend([r]*(1 if i in (0,M) else 2))
psi.sort()
B=list(accumulate(psi,initial=0))
def up(a,b):
    assert b>0
    return -((-a)//b)
def envelope(A,v):
    stop=H+v
    den=isqrt((400-A*A)*Z**2)
    target=20*(S[v]+1)
    def bounds(x):
        # heights rounded upward directly on P grid
        w=max(0,up((target+A*(S[x-H]+1))*Z,den))
        c=max(0,S[x]-1)
        n=bisect_left(psi,up(w*Z,c)) if c else 2*M
        y=up((n*w*Z-B[n]*c)*P,M*Z**2)
        return (up((S[x]+1)*P,Z),y)
    levels=array('q')
    areas=array('q',[0])
    a=b=0
    for x in range(0,stop,512):
        d=min(512,stop-x)
        c,y=bounds(x+d)
        # Fix one branch over the whole cell; G vanishes at the south pole, but Y may be positive.
        if x==0:
            a,b=bounds(0)
        f,g=(a,c) if a+c<=b+y else (b,y)
        extra=up(987*d*d*P,400*Q*Q)
        f+=extra
        g+=extra
        assert min(f,g)>=0 and max(f,g)<=3*P
        levels.extend((f,g))
        areas.append(areas[-1]+d*(f+g))
        a,b=c,y
    def prefix(x,sign):
        assert 0<=x<=stop
        k,r=divmod(x,512)
        z=sign*areas[k]
        if not r:
            return z
        d=min(512,stop-512*k)
        return z+up(sign*r*((2*d-r)*levels[2*k]+r*levels[2*k+1]),d)
    return prefix

cache={}
def directed(A,u,v,p,q):
    if (A,v) not in cache:
        cache[A,v]=envelope(A,v)
    area=cache[A,v]
    cosine=S[H+u]-1
    assert cosine>0
    mul=Z**3*p*pi_hi
    div=8*q*cosine*P*Q*R
    def value(t):
        # Fold separately at the two poles, then clip the north end.
        x=H+u-t if t<=H+u else t-H-u
        y=H+u+t if t<=H-u else 3*H-u-t
        y=min(y,H+v)
        assert 0<=x<H and x<=y
        integral=area(y,1)+area(x,-1)
        assert integral>=0
        return up(mul*integral,div)
    return value,up(p*Z**3,q*cosine)

# Supplemental direct bound at the antipode, without cancelling sin(delta).
def antipodal(A,u,v):
    numer=max(0,20*(S[v]+1)-A*(S[u]-1))
    denom=(S[H+u]-1)*isqrt((400-A*A)*Z**2)
    x=up(Z**2*numer,denom)
    n=bisect_left(psi,x)
    return min(Z,up(n*x-B[n],M))

anti_max=-10**40
def pair(i,j):
    global anti_max
    l,u,A,p,h=caps[i]
    r,v,D,q,k=caps[j]
    alt=sum((-1)**(b//2)*h[b]*k[b] for b in range(34))
    anti=alt*(Z//10**16)+up(p*p*antipodal(A,u,v)+q*q*antipodal(D,v,u),2*p*q)
    assert anti<=-Z//10**6
    anti_max=max(anti_max,anti)
    start=l+r
    edges=[start]
    assert max(u,v)<start<Q
    fw,c1=directed(A,u,v,p,q)
    bw,c2=directed(D,v,u,q,p)
    coef=[]
    curvature=Z**2//10**6+c1+c2
    for m in range(1,18):
        d=h[2*m-2]*k[2*m-2]+h[2*m-1]*k[2*m-1]
        coef.append((Z*d+(m*10**16)//2)//(m*10**16))
        curvature+=up(m*abs(d)*Z**2,10**16)
    coef[0]+=Z//10**6
    err=sum(map(abs,coef))+9*Z
    def bound(t):
        if t==Q:
            return 0
        z=err+fw(t)+bw(t)
        a=t
        for b in coef:
            z+=b*S[a & (2*Q-1)]
            a+=t
        assert z<0,(i,j,t,z)
        return z
    cuts=sorted({start,Q}|{t for t in (H-u,H+u,H-v,H+v,Q-u-v) if start<t<Q})
    # Traverse from left to right. No rounding down of the square root needed.
    end=start
    f=bound(start)
    count=0
    least=Q
    for b in cuts[1:]:
        pending=[(b,bound(b))]
        while pending:
            x,g=pending.pop()
            width=x-end
            assert width>0
            delta=987*curvature*width**2+200*Q**2*(f+g)
            if delta<=0 or delta**2 <= (400*Q**2)**2*f*g:
                end,f=x,g
                least=min(least,width)
                edges.append(x)
                count+=1
            else:
                assert width>=2,(i,j,end,x)
                mid=end+width//2
                pending.extend(((x,g),(mid,bound(mid))))
        assert end==b
    assert end==Q and f==0
    record=(f'{i+78} {j+78} '+ ' '.join(map(str,edges))+'\n').encode('ascii')
    old=log.readline()
    if old:
        assert old==record
    else:
        log.write(record)
    return count,least,Q-start
total=coverage=done=0
minwidth=Q
hardest=(0,0,0)
from sys import argv
start_j,end_j=map(int,argv[1:]) if len(argv)>1 else (0,len(caps))
assert 0<=start_j<end_j<=len(caps)
log=Path('coverage.txt').open('a+b')
log.seek(0)
for j in range(start_j):
    for i in range(j+1):
        a,b,*xs=map(int,log.readline().split())
        assert (a,b)==(i+78,j+78) and xs[0]==caps[i][0]+caps[j][0] and xs[-1]==Q
        assert all(x<y for x,y in zip(xs,xs[1:]))
for j in range(start_j,end_j):
    for i in range(j+1):
        count,w,length=pair(i,j)
        total+=count
        minwidth=min(minwidth,w)
        coverage+=length
        done+=1
        hardest=max(hardest,(count,i,j))
    if j%50==49:
        print(j+1,done,total)
assert done==sum(range(start_j+1,end_j+1))
assert coverage==sum(Q-caps[i][0]-caps[j][0] for j in range(start_j,end_j) for i in range(j+1))
if end_j==len(caps):
    assert not log.read(1)
print('PASS pairs, leaves, grid length, min width, max leaves with zero-based indices:',
      done,total,coverage,minwidth,hardest)

log.close()
print('max direct antipodal upper bound / 10^17:',anti_max)
