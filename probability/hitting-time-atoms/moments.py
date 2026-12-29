"""Exact graph check. Vertex 0 is the target. Only the standard library is used."""
from fractions import Fraction as F

def graph(m,cubic,pad):
    r=2**m
    adj=[set() for _ in range(r+1)]
    def join(i,j):
        assert i!=j and i not in adj[j] and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)
    def add(n):
        start=len(adj)
        adj.extend(set() for _ in range(n))
        return start
    for i in range(r):
        join(i,i+1)
    for j in range(m):
        n=2**(2*m-j)-1
        a=add(n)
        join(2**j,a)
        for i in range(1,n):
            join(a+i,a+(i-1)//2)
    t=len(adj)
    assert t==2*r*r-r+1-m and max(map(len,adj))==3
    if cubic:
        for u in range(t):
            for piece in range(3-len(adj[u])):
                n=4+(pad if u==piece==0 else 0)
                a=add(n+1)
                for j in range(n):
                    join(a+j,a+j+1)
                join(a+n,a)
                for j in range(n//2):
                    join(a+j,a+j+n//2)
                join(u,a+n)
        assert len(adj)==6*t+10+pad and all(len(row)==3 for row in adj)
    elif pad:
        a=add(pad)
        join(0,a)
        for i in range(a,a+pad-1):
            join(i,i+1)
    return adj,r

def solve(adj,rhs):
    # Eliminate from the last vertex down. Check every original equation afterwards.
    n=len(adj)
    A=[{v:F(-1) for v in row if v} for row in adj]
    b=list(map(F,rhs))
    for u in range(1,n):
        A[u][u]=F(len(adj[u]))
    for u in reversed(range(1,n)):
        pivot=A[u].pop(u)
        assert pivot>0
        b[u]/=pivot
        for v in A[u]:
            A[u][v]/=pivot
        for v in A[u]:
            av=A[v].pop(u)
            b[v]-=av*b[u]
            for j,x in A[u].items():
                A[v][j]=A[v].get(j,0)-av*x
    b[0]=F(0)
    for u in range(1,n):
        b[u]-=sum(x*b[j] for j,x in A[u].items())
    for u in range(1,n):
        assert sum(b[u]-b[j] for j in adj[u])==rhs[u]
    return b

def check(m,cubic,pad):
    adj,x=graph(m,cubic,pad)
    H=solve(adj,list(map(len,adj)))
    Z=solve(adj,[len(row)*(2*H[i]-1) for i,row in enumerate(adj)])
    g=solve(adj,[int(i==x) for i in range(len(adj))])
    var=Z[x]-H[x]**2
    assert var+H[x]==sum((g[u]+g[v])*(H[u]-H[v])**2
                          for u,row in enumerate(adj) for v in row if u<v)
    E=(2*m+1)*4**m-2*x+2
    assert H[x]==(9*E+24*x if cubic else E)
    print(m,cubic,pad,len(adj),H[x],var)
    return H[x],var

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for m in range(2,6):
        for cubic in (False,True):
            assert check(m,cubic,0)==check(m,cubic,14)
