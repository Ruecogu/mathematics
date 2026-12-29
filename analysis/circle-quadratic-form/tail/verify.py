"""Run: python -B verify.py [D0 [workers [sections...]]]. Standard library only."""
import tables_exact as tb
from tables_exact import Q,Q2,X,P,CUT,FEES,SLOPES,lower,upper,wrange
from math import isqrt
from bisect import bisect_right
from functools import lru_cache
import sys
if not __debug__: raise RuntimeError("no -O")
def install(tables):
    global F,G
    F,G,tb.W=tables
    tb.G=G
def prepare():
    tb.constants()
    tables=tb.build_fg(False),tb.build_fg(True),tb.build_w()
    install(tables)
    assert lower(Q//2,F)>79*Q//10 and upper(Q,G)<1452*Q//100
    return tables
def grid(a,b,n):
    return [(Q*i//n)>>(0-j) if j<0 else (Q*i<<j)//n
            for j in range(a,b) for i in range(n,2*n)]+[(Q<<2)>>(2-b)]
@lru_cache(None)
def strips(m):
    y=[0]
    for j in range(-30,-1):
        y.extend(grid(j,j+1,max(12,m>>max(0,-j-5)))[:-1])
    y=y+[Q//2]+[Q-k for k in reversed(y)]
    out=[]
    for a,b in zip(y,y[1:]):
        assert a<b
        i=a*a+(Q-a)**2;j=b*b+(Q-b)**2
        out.append((a*a*Q//i,-(-b*b*Q//j),min(i,j)//Q,-(-max(i,j)//Q),b-a))
    return out
def savings(branch,den,D):
    # Heights are integers in units 1/Q. A clipped ramp is affine between
    # its knots. Bucket all slope changes to evaluate every cap at once.
    caps=[k*den//2 for k in (2,3,4,5,6,7,8,10,12,14,16,18,20,24,28,32,40,48,64,96,128)]
    n=len(caps)
    area=[0]*(n+1); mass=[0]*(n+1)
    inc=[0]*(n+1); jumps=[0]*(n+1)
    old=0; old_i=0
    for h,dk in branch:
        i=bisect_right(caps,h)
        area[i]+=h*dk
        mass[i]+=dk
        if old<h:
            inc[i]+=h;inc[old_i]-=old
            jumps[i]+=1;jumps[old_i]-=1
        old=h;old_i=i
    am=sum(mass); jm=0
    av=jv=0
    best=[0]*4
    for i,cap in enumerate(caps):
        am-=mass[i];jm-=jumps[i]
        av+=area[i];jv+=inc[i]
        A=(av+am*cap)*D
        J=(jv+jm*cap)*Q
        assert A>=0 and J>=0
        for k in range(4):
            best[k]=max(best[k],SLOPES[k]*A-FEES[k]*J)
    return sum(best)
TAU=9998
def row(t,T,m,D):
    # lower endpoint t, upper T. All ordinary real inputs in units 1/Q.
    v=X-T; V=X-t
    assert t>=CUT and v>=CUT and T>t
    jt=lower(min(t,6*v),F); JT=upper(min(T,6*V),F)
    g=wrange(t,T)[0]
    root=isqrt(T*Q)+1
    den=val=0
    left=[];right=[]
    for p,q,l,L,dx in strips(m):
        u=v*p>>P; U=-(-V*q>>P)
        d=v*(Q-q)>>P; e=-(-V*(Q-p)>>P)
        s=t+u; S=T+U
        z=s*d+4*t*u; Z=S*e+4*T*U
        # a and r increasing separately in d and tu/(t+u)
        a=(isqrt(d*d+4*d*t*u//s)-d)//2
        A=min(Q,T,U,(isqrt(e*e+4*e*T*U//S)-e)//2+1)
        assert 0<=a<=A<s
        b=lower(min(u,6*(t+d)),F)
        B=upper(min(U,6*(T+e)),F)
        c=lower(min(d+a,6*(s-A)),F)
        C=upper(min(e+A,6*(S-a)),F)
        h=b+c-upper(A,G)
        wl=max(jt+h,jt,b,c)
        wh=JT+B+C-lower(a,G)
        assert 0<wl<=wh
        lo,hi=wrange(u,U)
        # Compare numerator and tau*B before division. Omit negative lower h.
        up=4*B*hi*root//g+1
        cost=2*isqrt(u*Q)*max(0,h)
        raw=up-TAU*cost//10000
        highdiv=(isqrt(S*Z*Q)+1)*wh*L
        lowdiv=isqrt(s*z*Q)*wl*l
        assert lowdiv>0
        val+=-((-raw*dx*Q2)//(lowdiv if raw>=0 else highdiv))
        den+=(cost*dx*Q2)//highdiv
        if 4*Q+U<t:
            br=left; diff=t-4*Q-U; span=T-4*Q-u
        elif 4*Q+u>T:
            br=right; diff=4*Q+u-T; span=4*Q+U-t
        else:
            continue
        ht=(4*b*lo*root*(Q+u)*Q2)//((isqrt(S*U*e*Q)+1)*wh*g*span)
        dk=(diff*isqrt(u*d)*dx*Q)//((Q+U)*L*(isqrt(Z)+1))
        br.append((ht,dk))
    assert den>0
    budget=sum(savings(branch,den,D) for branch in (left,right) if branch)
    gap=budget-val*Q*D*100000
    return gap*10**9//(den*Q*D*100000)
# Each side has initial rows split into disjoint subranges of indices.
SECTIONS=[(-48,-9,16,20),(-9,-3,96,96),(-3,0,160,160),(0,2,192,192)]
def job(args):
    i,side,start,end,D=args
    a,b,n,m=SECTIONS[i]
    cuts=grid(a,b,n)
    cells=[0]*5
    worst=None
    def visit(y,Y,j):
        nonlocal worst
        t,T=(X-Y,X-y) if side else (y,Y)
        z=row(t,T,m<<j,D)
        if z>0:
            cells[j]+=1
            if worst is None or z<worst[0]:worst=(z,t,T)
        else:
            assert j<4,('unresolved',args,t,T,j,z)
            mid=(y+Y)//2
            visit(y,mid,j+1)
            visit(mid,Y,j+1)
    for k in range(start,end):visit(cuts[k],cuts[k+1],0)
    assert sum(v<<(4-j) for j,v in enumerate(cells))==16*(end-start)
    count=sum(v*len(strips(m<<j)) for j,v in enumerate(cells))
    return args,cells,count,worst
def main(D,workers,sections):
    assert D>0 and workers>0 and len(set(sections))==len(sections)
    tables=prepare()
    jobs=[]
    for i in sections:
        a,b,n,m=SECTIONS[i]
        for side in [0,1]:
            for k in range(0,(b-a)*n,16):
                jobs.append((i,side,k,min(k+16,(b-a)*n),D))
    import multiprocessing as mp
    results={}
    with mp.Pool(workers,initializer=install,initargs=(tables,)) as pool:
        for key,cells,count,worst in pool.imap_unordered(job,jobs):
            assert key not in results
            print('OK',*key,*cells,count,*worst,flush=True)
            results[key]=(sum(cells),count,worst[0])
    assert set(results)==set(jobs)
    for i in sections:
        s=[v for k,v in results.items() if k[0]==i]
        print('PASS',D,i,sum(z[0] for z in s),sum(z[1] for z in s),min(z[2] for z in s),flush=True)
if __name__=='__main__':
    args=list(map(int,sys.argv[1:]))
    main(args[0] if args else 256,args[1] if len(args)>1 else 4,args[2:] or [0,1,2,3])
