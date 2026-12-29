"""Standalone alternative audit. Direct literal erasures from disjoint cycle words.
Uses only itertools, math. Does not import classify or read its results.
"""
from itertools import permutations,combinations
from math import factorial

def words(p):
    seen=set()
    for x in range(len(p)):
        if x not in seen:
            a=[]
            while x not in seen:
                a.append(x)
                seen.add(x)
                x=p[x]
            yield a

def name(p):
    return ''.join('('+''.join(str(i+1) for i in a)+')' for a in words(p))

def inverse(p):
    q=[0]*len(p)
    for i,x in enumerate(p):
        q[x]=i
    return tuple(q)

def mirror(p):
    return tuple(len(p)-1-x for x in reversed(p))

def orbit(p):
    return min(p,inverse(p),mirror(p),inverse(mirror(p)))

def local(p):
    assert p[0]==0 and len(list(words(p)))==2
    r=(0,5,4,3,2,1)
    return tuple(r[p[i]] for i in r)

def erase(p):
    # For each label, write the cycles with that label omitted.
    n=len(p)
    w=list(words(p))
    for i in range(n):
        q=[None]*(n-1)
        for a in w:
            last=a[-1] if a[-1]!=i else a[-2] if len(a)>1 else i
            for x in a:
                if x!=i:
                    q[last-(last>i)]=x-(x>i)
                    last=x
        yield tuple(q)

def classify():
    m=6
    pats=list(permutations(range(m)))
    reps=sorted(set(map(orbit,pats)))
    assert len(reps)==230
    # One representative per global orbit suffices.
    hist={p:[] for p in reps}
    for n in range(7,11):
        nxt={}
        # Each lane has n! < 2^24. Use pre-expanded masks for fast addition.
        width=24
        if n==7:
            prev={p:1<<(width*i) for i,p in enumerate(reps)}
        total=0
        for p in permutations(range(n)):
            mask=0
            for q in erase(p):
                mask |= prev.get(q,0)
            total+=mask
            if n<10 and mask:
                nxt[p]=mask
        prev=nxt
        for i,p in enumerate(reps):
            hist[p].append(factorial(n)-((total>>(i*width))&((1<<width)-1)))
        print(n,len({tuple(v) for v in hist.values()}),flush=True)
    pairs=[(p,q) for p,q in combinations(reps,2) if hist[p]==hist[q]]
    assert len(pairs)==4
    for p,q in pairs:
        assert orbit(local(p))==q
        print(name(p),name(q),hist[p])
if __name__=='__main__':
    classify()
