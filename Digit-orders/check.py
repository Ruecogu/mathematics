"""Exact finite checks for digit-orders.tex. Run with python -B check.py."""
from fractions import Fraction as Q
from itertools import permutations, product, combinations

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
I = range(3)
cyclic = tuple(((j-1)%3, j, (j+1)%3) for j in I)
orders = cyclic + tuple(p[::-1] for p in cyclic)
assert set(orders) == set(permutations(I))


def scores(M):
    return tuple(sum(M[i][j] for n,i in enumerate(p) for j in p[:n])
                 for p in orders)


def run(play):
    rows = [[0]*3 for _ in I]
    w = 1
    for z, i in play:
        assert sum(z) == w
        w = z[i]
        rows[i] = [x+y for x,y in zip(rows[i],z)]
    assert w == 1
    return rows


def witnesses():
    M = run([((1,1,-1),1), ((1,-1,1),2), ((1,-1,1),2),
             ((-1,1,1),0), ((-1,-1,1),0), ((-1,1,-1),1)])
    assert scores(M) == (0,)*6 and M[0][2] == 2
    assert M[0][1:]==[0,2]
    assert {abs(u*(M[0][1]*v+M[0][2]*w))
            for u,v,w in product((-1,1),repeat=3)}=={2}
    print("six moves", M, scores(M))
    moves = [(1,-1,1)]*3 + [(-1,1,1)] + [(1,-1,-1)]*3 + [(-1,1,-1)]
    M = run((z,int(z[-1]<0)) for z in moves)
    assert max(map(abs,scores(M))) == 2 and M[0][2] == -M[1][2] == 4
    print("eight moves", M, scores(M))
    A = [[0,1,-1],[-1,0,1],[1,-1,0]]
    assert set(scores(A)) == {-1,1}
    assert sum((A[i][j]-A[j][i])**2 for i in I for j in I) == 24


def step(Y,s):
    forbidden = {(i-1 if y*s<0 else i+1)%3: i
                 for i,y in enumerate(Y) if y}
    if len(forbidden)<3:
        j = min(set(I)-set(forbidden))
    else:
        assert min(Y)>0 or max(Y)<0
        j = min(I, key=lambda a: abs(Y[forbidden[a]]))
    return tuple(-s if i==j else s for i in I)


def verify_policy(depth):
    # State includes all six *raw* sums before the current subtree.
    states = {(1,(0,)*6):1}
    total = 0
    for d in range(1,depth+1):
        new = {}
        for (s,P),count in states.items():
            Y = tuple(x-(1-s)//2 for x in P[:3])
            assert all(P[k]+P[k+3]==1-s for k in I)
            z = step(Y,s)
            assert sum(z)==s
            for i in I:
                B = tuple(x+sum(z[j] for j in p[:p.index(i)])
                          for x,p in zip(P,orders))
                key = (z[i],B)
                new[key] = new.get(key,0)+count
        states = new
        total += len(states)
        assert sum(states.values())==3**d
        maxima = tuple(max(abs(x) for s,P in states for x in P[:k])
                       for k in (3,6))
        assert maxima==(1+(d+2)//3,)*2
        if d in (1,2,3,4,12,24,48,51):
            print("depth, states, strict maxima (cyclic, all)",d,len(states),maxima)
    assert 8*maxima[-1]**2 < depth**2
    print("total nonroot states by level",total,"leaf paths",sum(states.values()))


def potentials():
    values=range(-19,20,2)
    for a,h,c in product(values, repeat=3):
        w=a+h+c
        z=(a,h,c)
        # The same index must work before and after scaling, including
        # when the original right side is negative. Use sixths as units.
        gain=[z[i-1]-z[(i+1)%3] for i in I]
        rhs=[2+abs(z[i])-abs(w) for i in I]
        assert any(gain[i]>=0 and gain[i]>=rhs[i] and 5*gain[i]>=3*rhs[i]
                   for i in I)
        # Directly average the three orders on the blocks, in fifths.
        gains=[sum(weight*(2*sum(z[j] for j in p[:p.index(i)])-w+z[i])
                   for p,weight in zip(cyclic,(2,2,1))) for i in I]
        assert gains==[-3*h+c,3*a-c,h-a]
        assert max(gains[i]+abs(w)-abs(z[i])+2*(i==2) for i in I)>=4
    print("odd triples verified",len(values)**3)


def formula(b,d):
    c=Q((b-2)*(b*b-1),12*b*b)
    even=Q(b,2)*(1+(Q(2,b)-1)**(d-1))
    return c*d+Q(b**d-1,2*b**d)+Q(b+1,12*b)*(even+1-Q(2,b))


def parity(b,depth):
    # Quotient by permuting the divergence coordinates. All successor
    # histograms are independent of the ordering of tied zero coordinates.
    states={(1,(0,)*b):1}
    for d in range(1,depth+1):
        new={}
        for (w,D),count in states.items():
            assert sum(D)==0 and max(map(abs,D))<=2
            assert sum(abs(x)==2 for x in D)==D.count(-2*w)<=1
            z=[1 if x>0 else -1 if x<0 else 0 for x in D]
            plus=(w-sum(z)+D.count(0))//2
            for j in range(b):
                if z[j]==0:
                    z[j]=1 if plus else -1
                    plus-=int(plus>0)
            assert sum(z)==w
            h=[x-y for x,y in zip(D,z)]
            assert sum(x*x for x in h)==sum(x%2==0 for x in D)
            for j in range(b):
                a=h.copy()
                a[j]+=w
                key=(z[j],tuple(sorted(a)))
                new[key]=new.get(key,0)+count
        states=new
        assert sum(states.values())==b**d
        div=Q(sum(sum(x*x for x in D)*c for (_,D),c in states.items()),b**d)
        assert div==Q(b,2)*(1+(Q(2,b)-1)**(d-1))+1-Q(2,b)
    print("parity policy verified through depth",depth,"for alphabet",b)


def quadratic(b,d):
    letters=range(b)
    words=list(product(letters,repeat=d))
    perms=list(permutations(letters))
    n=len(words)
    best=None
    for X in product((-1,1),repeat=n):
        W=sum(X)
        sums={u:sum(x for v,x in zip(words,X) if v[:len(u)]==u)
              for t in range(d+1) for u in product(letters,repeat=t)}
        triangle_total=0
        norm_total=0
        obj=0
        for u in words:
            M=[[0]*b for i in letters]
            for t,i in enumerate(u):
                for j in letters:
                    M[i][j]+=sums[u[:t]+(j,)]
            A=[[M[i][j]-M[j][i] for j in letters] for i in letters]
            T=sum((A[i][j]+A[j][k]+A[k][i])**2
                  for i,j,k in combinations(letters,3))
            triangle_total+=T
            D2=sum(sum(row)**2 for row in A)
            F2=sum(x*x for row in A for x in row)
            norm_total+=F2
            assert 2*(T+D2)==b*F2
            val=0
            for p in perms:
                raw=sum(x for v,x in zip(words,X)
                        if tuple(map(p.index,v))<tuple(map(p.index,u)))
                assert raw==sum(M[i][j] for a,i in enumerate(p) for j in p[:a])
                val+=raw**2
            av=Q(val,len(perms))
            assert av==Q((W-sums[u])**2,4)+Q(T+(b+1)*D2,12*b)
            obj+=av/n
        energy=sum(Q(s*s,b**len(u)) for u,s in sums.items() if 0<len(u)<d)
        assert Q(triangle_total,n)==(b-2)*((b-Q(1,b))*energy+b-Q(W*W,b))
        assert obj>=Q((b-2)*(b*b-1)*d,12*b*b)+Q(n-1,2*n)
        if (b,d,X)==(3,1,(1,1,-1)):
            assert obj==Q(7,9) and norm_total==4*n
        best=min(best,obj) if best is not None else obj
    assert best==formula(b,d)
    print("alphabet, depth, signings, exact min mean square",b,d,2**n,best)


if __name__ == "__main__":
    witnesses()
    potentials()
    verify_policy(51)
    for args in [(3,1),(3,2),(5,1)]:
        quadratic(*args)
    for b in (3,5,7,9,17,31):
        parity(b,60)
    print("all checks passed")
