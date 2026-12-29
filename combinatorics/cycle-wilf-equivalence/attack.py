"""Separate subset-enumeration attacks on the local bijection and orbit count."""
from itertools import permutations,combinations
from math import factorial
from collections import Counter

def blocks(p):
    unused=set(range(1,len(p)+1))
    while unused:
        x=min(unused)
        w=[]
        while x in unused:
            unused.remove(x)
            w.append(x)
            x=p[x-1]
        yield tuple(w)

def normalize(w):
    a=sorted(w)
    j=w.index(a[0])
    return tuple(a.index(x)+1 for x in w[j:]+w[:j])

def transform(p):
    q=[0]*len(p)
    for w in blocks(p):
        s=min(set(range(1,len(p)+1))-set(w),default=len(p)+1)
        u=sorted(x for x in w if x>s)
        r=dict(zip(u,reversed(u)))
        for x in w:
            y=p[x-1]
            q[r.get(x,x)-1]=r.get(y,y)
    return tuple(q)

def occurrences(p,tail):
    # All six-subsets, keeping singleton multiplicities. The minimum label
    # must be in a different cycle from all five remaining labels.
    parts=list(blocks(p))
    result=[]
    for chosen in combinations(range(1,len(p)+1),6):
        for w in parts:
            if chosen[0] in w or len(w)<5:
                continue
            seq=tuple(x for x in w if x in chosen)
            if len(seq)==5 and normalize(seq)==tail:
                result.append(chosen)
    return result

def audit():
    a=(1,2,3,5,4)
    b=(1,2,5,4,3)
    for n in range(6,9):
        count=0
        unequal=0
        example=None
        diff=Counter()
        for p in permutations(range(1,n+1)):
            q=transform(p)
            assert transform(q)==p
            assert list(map(set,blocks(p)))==list(map(set,blocks(q)))
            f=occurrences(p,a)
            g=occurrences(q,b)
            assert bool(f)==bool(g)
            count+=not f
            if len(f)!=len(g):
                diff[len(f)]+=1
                diff[len(g)]-=1
                unequal+=1
                if example is None:
                    example=(list(blocks(p)),f,list(blocks(q)),g)
        print('size',n,'avoiders',count,'unequal multiplicities',unequal)
        if example is not None:
            print(example)
        actual={k:v for k,v in diff.items() if v}
        assert actual==({3:2,4:-4,5:2} if n==8 else {})
        print('frequency differences sigma minus tau',actual)
    for m in range(3,10):
        f=g=0
        for suffix in permutations(range(2,m+1)):
            w=(1,)+suffix
            rev=normalize(tuple(m+1-x for x in w))
            f+=w==rev
            g+=w==(1,)+rev[:0:-1]
        t=m//2
        assert f==(0 if m%2 else 2**(t-1)*factorial(t-1))
        assert g==2**(t-1+m%2)*factorial(t)
        print('length',m,'f,g,pairs',f,g,(factorial(m-1)-f-g)//4)
if __name__=='__main__':
    audit()
