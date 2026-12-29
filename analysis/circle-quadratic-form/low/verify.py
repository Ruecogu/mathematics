"""Integer/rational verification of D in {0,2,...,14}. No third-party imports.
python -B verify.py [trial|rank]
Only rank.json and trial.json are external inputs of a full run.
"""
from math import isqrt,ceil
import math,json,sys
from pathlib import Path
from bisect import bisect_left,bisect_right
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("assertions required")
base=Path(__file__).resolve().parent

PREC=208
S=1<<PREC
def ceilroot(n):
    return math.isqrt(n-1)+1 if n else 0
def node(x,neg):
    # x denotes x/S
    x=min(x,S if neg else 8*S)
    v=S*(S-x if neg else S+x)
    l=math.isqrt(v); h=ceilroot(v)
    if neg:
        # sqrt A, sqrt B
        a=math.isqrt(((S+l)**3*(3*S-h))//(S*S))
        A=ceilroot(-(-((S+h)**3*(3*S-l))//(S*S)))
        b=math.isqrt(((S-h)**3*(3*S+l))//(S*S))
        B=ceilroot(-(-((S-l)**3*(3*S+h))//(S*S)))
        num=16*x
    else:
        a=math.isqrt(S*l); A=ceilroot(S*h)
        b=math.isqrt(((l-S)**3*(3*S+l))//(16*S*S))
        B=ceilroot(-(-((h-S)**3*(3*S+h))//(16*S*S)))
        num=4*x
    assert min(a,b)>0
    for _ in range(13):
        a,b=(a+b)//2,math.isqrt(a*b)
        A,B=(A+B+1)//2,ceilroot(A*B)
    return num*S//max(A,B),-(-num*S//min(a,b))

# Build the complete table once. Use a coarser relative mesh near zero.

M=1<<80
V=8*M
T=1<<20

def grid(coarse,trial):
    p=[0] if coarse else [j*(M>>41) for j in range(32)]
    for j in range(-12 if coarse else -36,2):
        x=(M<<max(j,0))>>max(-j,0)
        k=max(4,(16 if trial else 32)>>max(0,(-j)//2)) if coarse else max(32,(512 if trial else 256)*x//M)
        assert x%k==0
        p.extend(x+r*(x//k) for r in range(k))
    return p+[4*M]+[V-x for x in reversed(p)]

def prepare(group):
    global trial,ds,ce,ed,m,n,I,H,L,wl,hw,ps,gs
    assert group in ('trial','rank')
    trial=group=='trial'
    ds=(4,6,10) if trial else (0,2,8,12,14)
    ce=grid(True,trial)
    ed=grid(False,trial)
    m=len(ed)-1
    n=len(ce)-1
    assert (n,m)==((202,6144) if trial else (346,4160))
    assert ed[32]==M>>36 and ce[1]==M>>12 and set(ce)<=set(ed)
    for edges in (ed,ce):
        assert all(x<y for x,y in zip(edges,edges[1:]))
        assert all(x+y==V for x,y in zip(edges,reversed(edges)))
    ps=[];gs=[]
    data=json.loads((base/(group+'.json')).read_text('ascii'))
    assert tuple(t[0] for t in data)==ds
    for d,rows,g in data:
        assert type(d)==int and len(rows)==n//2-1
        P=[[0]*n for _ in range(n)]
        for i,row in enumerate(rows,1):
            assert len(row)==n-1-2*i
            for j,x in enumerate(row,i):
                assert type(x)==int and ce[i+1]+ce[j+1]<=V and 1<=j<n-1
                P[i][j]=P[j][i]=x
        if trial:
            assert len(g)==m and all(type(y)==int and abs(y)<=T for y in g)
            assert not any(g[:32]+g[-32:])
        else:assert g==[]
        ps.append(P);gs.append(g)
    I=[bisect_right(ce,x)-1 for x in ed[:-1]]
    assert all(ce[k]<=ed[i]<ed[i+1]<=ce[k+1] for i,k in enumerate(I))
    L=[];H=[];wl=[];hw=[]
    for i,(x,y) in enumerate(zip(ed,ed[1:])):
        L.append(fm(min(x,6*(V-y))))
        H.append(fp(min(y,6*(V-x))))
        wl.append((5*V**3+8*x**3)*M*M//(5*V**3*ceilroot(y*(V-x))))
        if i<m-32:
            z=isqrt((x or y)*(V-y))
            assert z>0
            hw.append(-(-(5*V**3+8*y**3)*M*H[i]//(5*V**3*z)))
        else:hw.append(None)
    
    assert min(wl[32:-32])>0
keys=[0]
for j in range(-68,3):
    k=8192 if j>=-7 else 1024 if j>=-16 else 128
    a=(M<<max(j,0))>>max(-j,0)
    keys.extend(a+i*(a//k) for i in range(k))
keys.append(V)
assert all(x<y for x,y in zip(keys,keys[1:]))
def table(neg):
    lo,hi=[0],[0]
    for x in keys[1:]:
        if neg and x>M:break
        a,b=node(x*(S//M),neg)
        lo.append(a//(S//M))
        hi.append(-(-b//(S//M)))
    return lo,hi

def init_tables():
    global fl,fh,gl,gh
    fl,fh=table(False)
    gl,gh=table(True)

def fm(x):return fl[bisect_right(keys,x)-1]
def fp(x):return fh[bisect_left(keys,x)]

# Exact floors of M*T_k(x/M), k odd.
def odd(x,k):
    z=x*x
    if k==3:return (4*x*z>>160)-3*x
    if k==5:return (x*z*(16*z-(20<<160))>>320)+5*x
    assert k==7
    return (x*z*((64*z-(112<<160))*z+(56<<320))>>480)-7*x

def critical(k):
    if k==3:return [(-M//2,-M//2),(M//2,M//2)]
    def deriv(x):
        z=x*x
        if k==5:return (16*z-(12<<160))*z+(1<<320)
        return ((64*z-(80<<160))*z+(24<<320))*z-(1<<480)
    positive=[]
    for a in ((309,809) if k==5 else (222,623,900)):
        l=a*M//1000;h=(a+1)*M//1000+1
        assert deriv(l)*deriv(h)<0
        while h-l>1:
            mid=(l+h)//2
            if deriv(l)*deriv(mid)<0:h=mid
            else:l=mid
        assert deriv(l)*deriv(h)<0
        positive.append((l,h))
    all_roots=[(-h,-l) for l,h in reversed(positive)]+positive
    assert len(all_roots)==k-1 and all(x[1]<y[0] for x,y in zip(all_roots,all_roots[1:]))
    return all_roots
crit={k:critical(k) for k in (3,5,7)}

def odd_range(l,h,k):
    a=odd(l,k);b=odd(h,k)
    low=min(a,b);high=min(M,max(a,b)+1)
    for j,(x,y) in enumerate(crit[k]):
        if x>h:break
        if l<=y:
            if j&1:low=-M
            else:high=M
    return low,high

def twice(l,h):
    a=0 if l<=0<=h else min(abs(l),abs(h))
    z=max(abs(l),abs(h))
    return (a*a>>79)-M,min(M,(z*z>>79)+1-M)

def phase_floor(t,u):
    return ((t+u-2*M)**2 << 79)//((M+t)*(M+u))-M

def phase(A,B,C,E):
    # Only i<=j. The two coordinate intervals coincide or B<=C.
    if B+E<=2*M:
        l=phase_floor(B,E);h=phase_floor(A,C)
    elif A+C<2*M:
        l=-M;h=max(phase_floor(A,C),phase_floor(B,E))
    else:
        l=phase_floor(min(B,max(A,C-4*M)),C)
        if E-A<=4*M:h=phase_floor(B,E)
        elif E-B>=4*M:h=phase_floor(A,E)
        else:h=max(phase_floor(A,E),phase_floor(B,E))
    h=min(M,h+1)
    assert -M<=l<=h<=M
    x,y=twice(l,h)
    if trial:return ((x,y),odd_range(l,h,3),odd_range(l,h,5))
    return ((M,M),(l,h),twice(x,y),odd_range(x,y,3),odd_range(l,h,7))
# Shared row state [column count, b, Bsum, [e,r,R,Esum,Rminsum,Rmaxsum] per mode].
def initial():
    return [[0,0,0]+[[0]*6 for _ in ds] for i in range(m)]

def add(st,i,j,kl,kh,rm,rp,yl,yh,values):
    assert j==st[0]
    st[0]+=1
    l=L[j];h=H[j]
    left=max(0,l+rm)
    right=h+rp
    assert right>0
    b=max(kl//301,kl*left//(H[i]+left))
    db=b-st[1];st[1]=b
    st[2]+=db*(yl if db>=0 else yh)
    if trial:
        B=-(-kh*right//(L[i]+right))
        assert b<=B
    coeff=hw[j];weight=wl[i]
    for k,(error,lower,upper) in enumerate(values):
        v=st[3+k]
        e=-(-error*coeff//weight)
        de=e-v[0];v[0]=e
        v[3]+=de*(yh if de>=0 else yl)
        if trial:
            cl=lower*(l if lower>=0 else h)>>80
            cu=-(-upper*(h if upper>=0 else l)>>80)
            a=gs[k][i];z=gs[k][j]
            r=(a*(b if a>=0 else B)-z*(cu if z>=0 else cl))>>20
            R=-((-a*(B if a>=0 else b)+z*(cl if z>=0 else cu))>>20)
            assert r<=R
            dr=r-v[1];dR=R-v[2]
            v[1]=r;v[2]=R
            v[4]+=dr*(yl if dr>=0 else yh)
            v[5]+=dR*(yh if dR>=0 else yl)

def sweep(st,start,stop):
    fifth=M**5
    for i in range(start,stop):
        A=ed[i];B=ed[i+1]
        rows=[p[I[i]] for p in ps]
        for j in range(max(32,i),m-max(i,32)):
            C=ed[j];E=ed[j+1]
            sl=A+C;su=B+E
            dl=max(0,V-su);du=V-sl
            ac=4*A*C;be=4*B*E
            kl=isqrt(fifth//(su*(su*du+be)))
            kh=isqrt(fifth//(sl*(sl*dl+ac)))+1
            al=(isqrt(dl*dl+dl*ac//sl)-dl)//2
            au=(isqrt(du*du+du*be//su)-du)//2+1
            cm=fm(max(0,min(dl+al,6*(sl-au))))
            cp=fp(min(du+au,6*(su-al)))
            rm=cm-gh[bisect_left(keys,min(au,M))]
            rp=cp-gl[bisect_right(keys,al)-1]
            wm=max(L[i],L[j],cm,L[i]+L[j]+rm)
            wp=H[i]+H[j]+rp
            assert 0<wm<=wp
            sd=isqrt(dl<<80)
            suroot=isqrt(du<<80)+1
            values=[]
            col=I[j]
            for row,(l,h) in zip(rows,phase(A,B,C,E),strict=True):
                lower=2*(kl if l>=0 else kh)*l//(wp if l>=0 else wm)
                upper=-(-2*(kh if h>=0 else kl)*h//(wm if h>=0 else wp))
                w=row[col]
                if w:
                    x=w*sd;y=w*suroot
                    if w<0:x,y=y,x
                    err=max(upper-(x>>32),-((-y)>>32)-lower)
                else:err=max(upper,-lower)
                assert -M<=l<=h<=M and lower<=upper and err>=0
                values.append((err,lower,upper))
            if i>=32:
                add(st[i],i,j,kl,kh,rm,rp,2*isqrt(max(0,V-B-C)<<80),2*suroot,values)
            if i!=j:
                add(st[j],j,i,kl,kh,rm,rp,2*isqrt(max(0,V-E-A)<<80),2*suroot,values)

def inertia(P,N):
    assert all(x>0 for x in N[1:-1])
    inds=range(1,n-1)
    mat=[[( (1<<152)//N[i] if i==j else 0 )-(P[i][j]<<48) for j in inds] for i in inds]
    neg=0;small=None
    for k,v in enumerate(mat):
        s=v[k]
        assert s
        neg+=int(s<0)
        if small is None or abs(s)<small:small=abs(s)
        for i in range(k+1,len(mat)):
            a=mat[i];t=-v[i]
            for j in range(i,len(mat)):
                a[j]+=t*v[j]//s
                mat[j][i]=a[j]
            a[i]-=len(mat)-k-1
    return neg,small

def finish(st):
    results=[]
    assert len(st)==m and all(st[i][0]==m-i for i in range(32,m-32))
    print('rows',m-64,'ordered pairs',sum(r[0] for r in st))
    beta=Q(53 if trial else 63,64)
    for k,d in enumerate(ds):
        N=[0]*n;J=norm=0;peak=Q(0)
        for i in range(32,m-32):
            b=Q(st[i][2],M*M)
            e,r,R=(Q(x,M*M) for x in st[i][3+k][3:])
            gap=beta*b-e
            assert gap>0 and e>=0 and r<=R
            peak=max(peak,e/b)
            dt=Q(ed[i+1]-ed[i],M)
            N[I[i]]+=ceil((1<<72)*dt*H[i]/M/gap)
            if trial:
                a=Q(gs[k][i],T)
                q=max(z*z/b-(1-beta)*a*z for z in (r,R))
                J+=ceil((1<<60)*dt*max(q*L[i],q*H[i])/M)
                norm+=ceil((1<<48)*dt*H[i]/M*a*a*Q(11,168)*fp(ed[i])/ed[i])
        neg,small=inertia(ps[k],N)
        assert neg<=int(trial or d==0)
        print('D',d,'negative',neg,'minpivot',small,'max E/B',peak,flush=True)
        if trial:
            tau=Q({4:999,6:993,10:981}[d],1000)
            slack=-Q(J,1<<60)-Q(1,10**8)-(1-tau)*(1-beta)*Q(norm,1<<48)
            print('J numerator',J,'norm numerator',norm,'slack',slack,flush=True)
            assert slack>0
        results.append((d,N,J,norm,neg))
    return results

def reverse(P,N):
    # Reverse order. Power 96. Lower Schur by entry floors with full diagonal debit.
    idx=list(range(len(N)-2,0,-1))
    mat=[[((1<<168)//N[i] if i==j else 0)-(P[i][j]<<64) for j in idx] for i in idx]
    signs=[]
    for i,row in enumerate(mat):
        s=row[i]
        assert s
        signs.append(s)
        for j in range(i+1,len(mat)):
            # Store only the upper triangle.
            t=row[j];r=mat[j]
            for k in range(j,len(mat)):
                r[k]-=t*row[k]//s
            r[j]-=len(mat)-1-i
    return sum(x<0 for x in signs),min(map(abs,signs))

def audit(group,st,results):
    v=sys.modules[__name__]
    m=v.m
    assert len(st)==m and len(results)==len(v.ds)
    for k,d in enumerate(v.ds):
        N=[0]*v.n
        J=norm=0
        for i in range(32,m-32):
            s=st[i]
            assert s[0]==m-i
            b=s[2]
            e,r,R=s[3+k][3:]
            assert 0<=1000*e<768*b and r<=R
            x=v.ed[i];delta=v.ed[i+1]-x
            L=v.L[i];H=v.H[i]
            gap=(53 if v.trial else 63)*b-64*e
            assert gap>0
            N[v.I[i]]-=(-(delta*H<<78))//gap
            if v.trial:
                g=v.gs[k][i]
                num=max(z*(64*v.T*z-11*g*b)*h for z in (r,R) for h in (L,H))
                J-=(-(delta*num<<60))//(64*v.T*b*v.M**4)
                norm-=(-(11*delta*H*g*g*v.fp(x)<<48))//(168*x*v.M**2*v.T**2)
        neg,small=reverse(v.ps[k],N)
        assert neg<=int(v.trial or d==0)
        assert results[k]==(d,N,J,norm,neg)
        print('reverse',d,'negative',neg,'minpivot',small,flush=True)
        if v.trial:
            slack=-Q(J,1<<60)-Q(1,10**8)
            den=Q(11*norm,64<<48)
            assert den>0 and slack>Q({4:1,6:7,10:19}[d],1000)*den
            limit=1-slack/den
            print('J',J,'norm',norm,'lambda <=',limit,'strict ppm',(limit*10**6)//1+1,flush=True)
        print('PASS',d,flush=True)
    print('crosscheck PASS',group)

if __name__=='__main__':
    init_tables()
    groups=sys.argv[1:] or ['trial','rank']
    for name in groups:
        prepare(name)
        state=initial()
        for start in range(0,m//2,256):
            print('sweep',name,start,flush=True)
            sweep(state,start,min(start+256,m//2))
        audit(name,state,finish(state))
