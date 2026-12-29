"""Python 3.10+, stdlib. Count all single cycle-pattern containments by deletion.
Permutation represented by successor tuple, zero-based; reported in cycles, one-based.
Default max size 9, override by e.g. python -B classify.py 10.
"""
from itertools import permutations
from math import factorial
import sys

def cycles(p):
    seen=set()
    for i in range(len(p)):
        if i in seen:
            continue
        j=i
        block=[]
        while j not in seen:
            block.append(j+1)
            seen.add(j)
            j=p[j]
        yield tuple(block)

def show(p):
    return ''.join('('+''.join(map(str,c))+')' for c in cycles(p))

def inv(p):
    return tuple(p.index(i) for i in range(len(p)))

def rc(p):
    return tuple(len(p)-1-i for i in p[::-1])

def canon(p):
    return min(p, inv(p), rc(p), inv(rc(p)))

def insert(p,d):
    # digits are 1-based predecessor names; 0 for a new singleton
    if not d:
        return p+(len(p),)
    return p[:d-1]+(len(p),)+p[d:]+(p[d-1],)

def decode(k,t):
    if not k:
        return ()
    return insert(decode(k-1,t//k), t%k)

def parents(k):
    """Yield codes of all deletions, followed by the permutation itself."""
    if not k:
        yield (), ()
        return
    for code,(dels,p) in enumerate(parents(k-1)):
        pred=inv(p)
        base=tuple((k-1)*d for d in dels)
        yield base+(code,),insert(p,0)
        for d in range(1,k):
            i=d-1
            a=pred[i]
            after=0 if a==i else a+1-(a>i)
            rows=tuple(b+d-1 for b in base[:i])+(base[i]+after,)+tuple(b+d for b in base[d:])
            yield rows+(code,),insert(p,d)

def direct_delete(p,i):
    # splice i from successor function, then standardize
    q=[p[i] if v==i else v for j,v in enumerate(p) if j!=i]
    return tuple(v-(v>i) for v in q)

def test(k):
    prev={():0}
    for n in range(1,k+1):
        cur={}
        for t,(rows,p) in enumerate(parents(n)):
            assert p==decode(n,t)
            assert rows==tuple(prev[direct_delete(p,i)] for i in range(n))
            cur[p]=t
        assert len(cur)==factorial(n)
        prev=cur

def add_counts(buf,counts,w):
    lanes=int.from_bytes(b'\x01'*(len(buf)//w),'little')
    for j in range(w):
        v=int.from_bytes(buf[j::w],'little')
        for b in range(min(8,len(counts)-8*j)):
            counts[j*8+b]+=(v & (lanes<<b)).bit_count()

def count(m,N):
    pats=[decode(m,t) for t in range(factorial(m))]
    signatures={p:() for p in pats}
    w=(len(pats)+7)//8
    prev=[1<<t for t in range(len(pats))]
    print('m',m,'trivial orbits',len(set(map(canon,pats))))
    for n in range(m+1,N+1):
        buf=bytearray()
        counts=[0]*len(pats)
        nxt=[]
        for t,(rows,p) in enumerate(parents(n)):
            mask=0
            for r in rows:
                mask |= prev[r]
            if n<N:
                nxt.append(mask)
            buf.extend(mask.to_bytes(w,'little'))
            if len(buf)>=w*8192:
                add_counts(buf,counts,w)
                buf.clear()
        assert t+1==factorial(n)
        if buf:
            add_counts(buf,counts,w)
        prev=nxt
        groups={}
        for p,c in zip(pats,counts):
            s=signatures[p]+(factorial(n)-c,)
            signatures[p]=s
            groups.setdefault(s,set()).add(canon(p))
        assert all(signatures[canon(p)]==s for p,s in signatures.items())
        print('through n',n,'signatures',len(groups),flush=True)
        if len(groups)==len(set(map(canon,pats))):
            break
    for s,g in sorted(groups.items()):
        if len(g)>1:
            print(s,' '.join(map(show,sorted(g))))
    if m==6:
        for label in ['(1)(23465)','(1)(23654)','(123)(456)','(123)(465)']:
            p=next(p for p in pats if show(p)==label)
            print(label, signatures[p], 'representative',show(canon(p)))
        assert len(groups)<=len(set(map(canon,pats)))-4

if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 9
    assert 9<=N<=10
    test(8)
    print('all one-step deletions checked through n=8')
    for m in range(1,7):
        count(m,N)
