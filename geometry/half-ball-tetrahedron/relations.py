"""Linear identities of convergent real cyclotomic periods, weights <=4."""
from itertools import product
from functools import cache
from collections import defaultdict
from math import gcd
letters='1imj'
def mul(a,b):return letters[(letters.index(a)+letters.index(b))%4]
def conj(w):return w.translate(str.maketrans('ij','ji'))
def row(*items):
    d=defaultdict(int)
    for w,c in items:

        d[min(w,conj(w))]+=c
    assert all(w[0]!='1' and w[-1]!='0' for w,c in d.items() if c)
    return {w:c for w,c in d.items() if c}
@cache
def shuffle(x,y):
    if not x or not y:return [x+y]
    return [x[0]+z for z in shuffle(x[1:],y)]+[y[0]+z for z in shuffle(x,y[1:])]
def split(w):
    a='1'
    for j,b in enumerate(w):
        if b!='0':
            yield j+1,mul(a,conj(b))
            j0=j
            break
    else:return
    for k,c in enumerate(w[j0+1:],j0+1):
        if c!='0':
            yield k-j0,mul(b,conj(c))
            j0=k
            b=c
def join(t):
    w=''
    a='1'
    for j,b in t:
        a=mul(a,conj(b))
        w+='0'*(j-1)+a
    return w
def stuff(x,y):
    if not x or not y:
        yield x+y,1
        return
    for t,c in stuff(x[1:],y):yield x[:1]+t,c
    for t,c in stuff(x,y[1:]):yield y[:1]+t,c
    u=(x[0][0]+y[0][0],mul(x[0][1],y[0][1]))
    for t,c in stuff(x[1:],y[1:]):yield (u,)+t,-c
def words(n):
    for w in map(''.join,product('0'+letters,repeat=n)):
        if w[0]!='1' and w[-1]!='0':yield w
def eqs(n):
    tr={'0':'1','1':'0','m':'','i':'j','j':'i'}
    for w in words(n):
        yield row((w,1),*((''.join(a),-(-1)**(n+a.count('m'))) for a in product(*(tr[c]+'m' for c in w[::-1]))))
        if 'i' not in w and 'j' not in w:
            yield row((w,1),*((''.join(a),-2**w.count('0')) for a in product(*({'1':'1m','m':'ij','0':'0'}[c] for c in w))))
    for k in range(1,n//2+1):
        for x in words(k):
            for y in words(n-k):
                yield row(*((w,1) for w in shuffle(x,y)),*((join(t),-c) for t,c in stuff(tuple(split(x)),tuple(split(y)))))
def simplify(d):
    g=gcd(*d.values())
    return {k:v//g for k,v in d.items() if v}
def elim(d,basis):
    while d:
        h=max(d)
        if h not in basis:break
        e=basis[h]
        a,b=e[h],d[h]
        d=simplify({k:a*d.get(k,0)-b*e.get(k,0) for k in d.keys()|e.keys()})
    return d
@cache
def pivots(n):
    basis={}
    for r in eqs(n):
        d=elim(r,basis)
        if d:basis[max(d)]=d
    return basis
def formal(w):
    A={'X':[('0',1)],'Y':[('m',1),('1',-1)],'D':[('i',1),('j',1)],
       'V':[('m',1),('1',1),('0',-1)],'U':[('i',1),('j',1),('0',-1)]}
    for t in product(*(A[x] for x in w)):
        yield ''.join(x for x,c in t),(-1)**sum(c<0 for x,c in t)
def targets(n):
    # Values to solve for in the quotient. No guess about their coefficients.
    def word(s):
        return row(*formal(s))
    def logarithm(k):
        return row(*((z,c) for w,c in formal('XY') for z in shuffle(w,'m'*k)))
    if n==2:return {'Q':word('XY')},{s:word(s) for s in ('DY','XD')}
    if n==3:return {'QL':logarithm(1)},{'XUY':word('XUY')}
    return {'T':word('XXXY'),'R':logarithm(2)},{
        'XVUY':word('XVUY'),'XUUY':word('XUUY'),
        'UVXY+UXUY':row(*formal('UVXY'),*formal('UXUY'))}

def solve(n,basis):
    # Lowercase word keys sort above all the tag keys beginning with '!'.
    from fractions import Fraction
    b=dict(basis)
    refs,tests=targets(n)
    for name,v in refs.items():
        t=elim({**v,'!'+name:-1},b)
        if not t or max(t).startswith('!'):return None
        b[max(t)]=t
    ans={}
    for name,v in tests.items():
        t=elim({**v,'!target':-1},b)
        if any(not x.startswith('!') for x in t):return None
        ans[name]={x:Fraction(-t.get('!'+x,0),t['!target']) for x in refs}
    return ans

def check():
    if not __debug__:raise RuntimeError('Assertions are required.')
    answers={}
    for n in (2,3,4):
        b=pivots(n)
        print('weight, rank, columns',n,len(b),len(set(min(w,conj(w)) for w in words(n))))
        a=solve(n,b)
        assert a is not None
        print(a)
        answers.update(a)
    return answers

if __name__=='__main__':check()
