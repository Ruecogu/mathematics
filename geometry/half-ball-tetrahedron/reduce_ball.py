"""Reduction for a solid half-ball. Use Python 3.11+ with -B and SymPy."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb
from sympy import QQ, QQ_I as G, ring
I=G(0,1)
O=G.zero
E=G.one
roots=[O,E,-E,I,-I]
# j -> sign, exponent of alpha_j = sign*y^exponent
alpha={0:(0,0),1:(1,1),2:(-1,1),3:(1,-1),4:(-1,-1)}
forms=({1:1,2:1,3:-1,4:-1},{1:1,2:-1,3:-1,4:1},{0:1})
def dec(m):
    for i,d in enumerate(m):
        if d:yield i,d,m[:i]+(d-1,)+m[i+1:]

# p=i*pi/2. A=2ia, B=2ib, C=ic. T=sin(c), D=cos(c)/i.
def start():
    R,T,D,s,m,p,A,B,C=ring('T,D,s,m,p,A,B,C',QQ)
    X=1-s**2*T**2
    f=-4*D**6/9
    P=R.one/2+s**2*T**2-s**4*T**4/6
    poly=R.zero
    for e in (1,-1):
        H=p+e*A/2
        u=e*m*T*D
        area=X*H-u
        S=(X**2*H+u*(X-2*m**2*T**2))/4
        L=(3*X**2*H-u*(5*X-2*m**2*T**2))/12
        J=P*H-e*(m*C/2+2*s*T*B/3+s**2*m*T**3*D/6)
        poly+=s*D*L*(area*S+f)*J
    out=defaultdict(Q)
    for (t,d,h,j,l,a,b,c),q in poly.items():
        q=Q(int(q.numerator),int(q.denominator))/2**(t+d)
        for u in range(t+1):
            for v in range(d+1):
                out[t+d-2*u-2*v,(a,b,c),h,j,l]+=q*comb(t,u)*comb(d,v)*(-1)**v
    return {k:v for k,v in out.items() if v}

# Integrate z^n M dlog z. Endpoints tagged 5 (z=1), 6 (z=-i).
@cache
def primitive(n,m):
    if n==0:return {(0,m,0,0):Q(1)}
    r=defaultdict(Q)
    r[5,m,0,0]+=Q(1,n)
    r[6,m,0,(-n)%4]-=Q(1,n)
    for i,d,m1 in dec(m):
        for l,coef in forms[i].items():
            q=Q(-d*coef,n)
            if l==0:
                for key,v in primitive(n,m1).items():r[key]+=q*v
                continue
            sign,ex=alpha[l]
            r[l,m1,n*ex,0]+=q*sign**(n%2)
            for k in (range(1,n+1) if n>0 else range(n+1,1)):
                w=q*sign**((n-k)%2)*(1 if n>0 else -1)
                for (j,t,power,ip),v in primitive(k,m1).items():
                    r[j,t,power+(n-k)*ex,ip]+=w*v
    return {k:v for k,v in r.items() if v}

@cache
def expand_y(h,j,extra):
    # s^h mu^j dy with Jacobian, over (1+y^2)^(extra+2)
    r=defaultdict(int)
    for k in range(j+1):
        for a in range(extra-h-j+1):
            r[1+h+2*(k+a)]+=2**(h+2)*comb(j,k)*(-1)**k*comb(extra-h-j,a)
    return {k:v for k,v in r.items() if v}

def reduce_z():
    poly=start()
    extra=max(h+j for n,m,h,j,l in poly)
    d=defaultdict(Q)
    for (n,m,h,j,l),q in poly.items():
        for (f,t,a,i),c in primitive(n,m).items():
            if f==6 and (t[0] or t[2]):continue
            for b,x in expand_y(h,j,extra).items():
                d[f,t,l,a+b,i%2]+=(-1 if i>=2 else 1)*q*c*x
    return extra+2,{k:v for k,v in d.items() if v}


def clean(d):return {k:v for k,v in d.items() if v}
def scaleadd(d,h,c):
    for k,v in h.items():d[k]+=c*v
def endpoint(j,z):
    if not j:return {}
    s,e=alpha[j]
    return {z*s:1} if e==1 else {s*E/z:1,O:-1}
def between(j,l):
    if j==l:return {}
    u,e=alpha[j]
    v,f=alpha[l]
    if j==0 or l==0 or e==f:return {O:e or f}
    a=E if u==v else I
    return {a:1,-a:1,O:-1}
def zero():return O
@cache
def words(j,m):
    a,b,c=m
    if j==5:return {(a+b+c,()):E*2**(a+b)}
    if j==6:
        if a or c:return {}
        # B=2p-2log(1+iy)+2log(1-iy)
        if not b:return {(0,()):E}
        d=defaultdict(zero)
        for (k,w),v in words(6,(0,b-1,0)).items():
            for u in (I,-I):
                for i in range(len(w)+1):
                    d[k,w[:i]+(u,)+w[i:]]+=v*(-2 if u==I else 2)
            d[k+1,w]+=2*v
        return clean(d)
    d=defaultdict(zero)
    if j in (0,1,2):d[1+a+b+c,()]=E*2**(a+b)/(1+a+c)
    def term(f,t,form,coef):
        if form:
            for (k,w),v in words(f,t).items():
                for u,x in form.items():d[k,(u,)+w]+=v*(coef*x)
    term(5,m,endpoint(j,E),1)
    term(6,m,endpoint(j,-I),-1)
    for i,h,t in dec(m):
        if i==0:term(j,t,{O:-2},h)
        for l,c1 in forms[i].items():
            form=between(j,l)
            term(j,t,form,h*c1)
            term(l,t,form,-h*c1)
    d=clean(d)
    assert all(not w or w[-1]!=O for k,w in d)
    return d

def gather(data):
    d=defaultdict(zero)
    for (j,m,l,a,i),q in data.items():
        val=G(QQ(q.numerator,q.denominator))*I**i
        for (k,w),c in words(j,m).items():d[l+k,w,a]+=val*c
    return clean(d)


def binom(m,j):
    return comb(m,j) if m>=0 else (-1)**j*comb(j-m-1,j)
@cache
def pf(a,n):
    # y^a/(1+y^2)^n. (u,k) denotes (y-u)^(-k); k<=0 only for u=0.
    d=defaultdict(zero)
    for j in range((-a+1)//2):d[O,-a-2*j]=E*binom(-n,j)
    for j in range((a-2*n)//2+1):d[O,2*n-a+2*j]=E*binom(-n,j)
    for u in (I,-I):
        for b in range(n):
            q=sum(Q(binom(a,b-j)*binom(-n,j),2**(n+j)) for j in range(b+1))
            d[u,n-b]=G(QQ(q.numerator,q.denominator))*u**(a-n-b)
    return clean(d)
@cache
def multiply(u,j,v):
    # (y-u)^(-j)/(y-v)
    if j<=0:
        d={(v,1):v**(-j) if j else E}
        for k in range(-j):d[O,-k]=v**(-j-1-k) if k<-j-1 else E
        return clean(d)
    if u==v:return {(u,j+1):E}
    d={(v,1):(v-u)**(-j)}
    for k in range(1,j+1):d[u,k]=-(v-u)**(k-1-j)
    return d
@cache
def taylor(w,n):
    if not w:return E if not n else O
    if not n:return O
    a=w[0]
    if a==O:return taylor(w[1:],n)/n
    return -sum((a**(k-n)*taylor(w[1:],k) for k in range(n)),O)/n
@cache
def regular(w):
    if not w or w[0]!=E:return {w:E}
    k=0
    while k<len(w) and w[k]==E:k+=1
    d=defaultdict(zero)
    for j in range(k,len(w)):
        scaleadd(d,regular(w[1:j+1]+(E,)+w[j+1:]),-E/k)
    return clean(d)
def reduce_y(n,x):
    # Integrate the rational prefactor by parts in order of decreasing word length.
    pool=defaultdict(lambda:defaultdict(zero))
    out=defaultdict(zero)
    for (p,w,a),c in x.items():scaleadd(pool[p,w],pf(a,n),c)
    for size in range(4,-1,-1):
        for p,w in list(pool):
            if len(w)!=size:continue
            for (u,k),c in clean(pool[p,w]).items():
                if k==1:
                    if u!=O or w:out[p,(u,)+w]+=c
                    continue
                assert u!=E
                d=c/(1-k)
                out[p,w]+=d*(E-u)**(1-k)
                if u==O:
                    if k>=1:out[p,()]-=d*taylor(w,k-1)
                elif not w:out[p,()]-=d*(-u)**(1-k)
                if w:scaleadd(pool[p,w[1:]],multiply(u,k-1,w[0]),-d)
    ret=defaultdict(zero)
    for (p,w),c in clean(out).items():
        for t,q in regular(w).items():ret[p,t]+=q*c
    return clean(ret)
def calc():
    n,d=reduce_z()
    return reduce_y(n,gather(d))
abc={O:'0',E:'1',-E:'m',I:'i',-I:'j'}
def show(ret):
    for (p,w),c in sorted(ret.items(),key=lambda x:(len(x[0][1]),x[0][0],str(x[0][1]))):
        print(p,''.join(abc[a] for a in w) or '-',c.x,c.y)
if __name__=='__main__':show(calc())
