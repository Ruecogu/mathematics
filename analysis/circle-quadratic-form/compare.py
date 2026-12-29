"""Read-only compression trial. Run with python -B compare.py.
Uses the original tables and strips, reimplements bounds and clipped sums.
"""
import sys
from pathlib import Path
from math import isqrt
from itertools import product
root=Path(__file__).resolve().parent/'tail'
sys.path.insert(0,str(root))
import verify as v
from tables_exact import lower,upper,wrange,Q,X
if not __debug__:raise RuntimeError

def compare(t,T,m,tables):
    F,G,_=tables
    low_w=wrange(t,T)[0]
    R=isqrt(T*Q)+1
    J=lower(min(t,6*(X-T)),F); j=upper(min(T,6*(X-t)),F)
    total=den=0
    branches=[[],[]]
    for p,q,l,L,dx in v.strips(m):
        u=(X-T)*p//Q; U=-(-(X-t)*q//Q)
        d=(X-T)*(Q-q)//Q; e=-(-(X-t)*(Q-p)//Q)
        s,S=t+u,T+U
        z,Z=s*d+4*t*u,S*e+4*T*U
        def a(x,y,b):
            return (isqrt(b*b+4*x*y*b//(x+y))-b)//2
        A=min(Q,T,U,a(T,U,e)+1); small=a(t,u,d)
        f=lower(min(u,6*(t+d)),F); g=upper(min(U,6*(T+e)),F)
        h=f+lower(min(d+small,6*(s-A)),F)-upper(A,G)
        wlow=max(J,J+h,f,lower(min(d+small,6*(s-A)),F))
        wtop=j+g+upper(min(e+A,6*(S-small)),F)-lower(small,G)
        w,W=wrange(u,U)
        C=2*isqrt(u*Q)*max(h,0)
        P=4*g*W*R//low_w+1
        raw=P-9998*C//10000
        divmax=(isqrt(S*Z*Q)+1)*wtop*L
        divmin=isqrt(s*z*Q)*wlow*l
        total+=-(-raw*dx*Q*Q//(divmax if raw<0 else divmin))
        den+=C*dx*Q*Q//divmax
        a1=4*Q+u-T; a2=4*Q+U-t
        if a1<=0<=a2:continue
        near,far=sorted((abs(a1),abs(a2)))
        ht=(4*f*w*R*(Q+u)*Q*Q)//((isqrt(S*U*e*Q)+1)*wtop*low_w*far)
        dk=near*isqrt(u*d)*dx*Q//((Q+U)*L*(isqrt(Z)+1))
        branches[int(a1>0)].append((ht,dk))
    # Same 21 caps. Use a single line, two lines or all four lines.
    schemes=[[(36330,42090)],[(16000,12168),(20330,29922)],list(zip(v.SLOPES,v.FEES))]
    scores=[0]*len(schemes)
    for branch in branches:
        opts=[(0,0)]
        for r in [2,3,4,5,6,7,8,10,12,14,16,18,20,24,28,32,40,48,64,96,128]:
            C=den*r//2
            old=inc=area=0
            for h,k in branch:
                curr=min(h,C)
                inc+=max(0,curr-old)
                area+=k*curr
                old=curr
            opts.append((area*160,inc*Q))
        for k,scheme in enumerate(schemes):
            scores[k]+=sum(max(a*i-b*j for i,j in opts) for a,b in scheme)
    return [(s-total*160*100000*Q)*10**9//(den*Q*160*100000) for s in scores]

def sample():
    tables=v.prepare()
    logs=['tail.log']
    logdir=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/'reference'
    rows={}
    for name in logs:
        for line in (logdir/name).read_text().splitlines():
            if not line.startswith('OK '):continue
            i,side,l,h,D,*rest=map(int,line.split()[1:])
            assert D==160
            rows.setdefault((i,side),[]).append(tuple(rest[-3:]))
    assert len(rows)==8 and all(len(a)>=2 for a in rows.values())
    for (i,side),vals in sorted(rows.items()):
        a,b,n=[(-48,-9,16),(-9,-3,96),(-3,0,736),(0,2,928)][i]
        cuts=v.grid(a,b,n)
        for score,t,T in sorted(vals)[:2]:
            y,Y=(X-T,X-t) if side else (t,T)
            from bisect import bisect_right
            idx=bisect_right(cuts,y)-1
            u,w=cuts[idx:idx+2]
            m=[20,96,736,928][i]
            while (u,w)!=(y,Y):
                mid=(u+w)//2
                if Y<=mid:w=mid
                else:u=mid
                m*=2
                assert u<=y<Y<=w and m<=16*n
            r=compare(t,T,m,tables)
            print(i,side,idx,m,t,T,*r,flush=True)
            assert r[-1]==score
if __name__=='__main__':sample()
