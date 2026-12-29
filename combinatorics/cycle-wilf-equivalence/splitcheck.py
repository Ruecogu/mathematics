"""Execute independent.py's literal-erasure check in five bounded batches.
Run python -B splitcheck.py j, j=0,...,4, then python -B splitcheck.py sum.
Outputs use exclusive creation. No input from classify.py.
"""
from independent import permutations,orbit,erase,name,local,combinations
from math import factorial
import sys
reps=sorted(set(map(orbit,permutations(range(6)))))
assert len(reps)==230
def batch(j):
    assert 0<=j<5
    prev={p:1<<(24*i) for i,p in enumerate(reps)}
    totals=[]
    for n in range(7,11):
        nxt={}
        total=0
        if n==10:
            hosts=((i,)+p for i in (2*j,2*j+1)
                   for p in permutations(tuple(x for x in range(10) if x!=i)))
        else:
            hosts=permutations(range(n))
        for t,p in enumerate(hosts,1):
            mask=0
            for q in erase(p):
                mask |= prev.get(q,0)
            total+=mask
            if n<10 and mask:
                nxt[p]=mask
        assert t==(factorial(n) if n<10 else factorial(n)//5)
        prev=nxt
        totals.append(total)
    with open('batch%d.txt'%j,'x',encoding='ascii') as out:
        for v in totals:
            print(hex(v),file=out)
    print(j,'ok')
def finish():
    rows=[]
    for j in range(5):
        with open('batch%d.txt'%j,encoding='ascii') as f:
            rows.append([int(s,16) for s in f])
    assert all(row[:3]==rows[0][:3] for row in rows)
    totals=rows[0][:3]+[sum(r[3] for r in rows)]
    hist={p:tuple(factorial(n)-((t>>(24*i))&((1<<24)-1))
                  for n,t in enumerate(totals,7)) for i,p in enumerate(reps)}
    print('distinct signatures',[len({v[:k] for v in hist.values()}) for k in range(1,5)])
    pairs=[(p,q) for p,q in combinations(reps,2) if hist[p]==hist[q]]
    assert len(pairs)==4
    for p,q in pairs:
        assert orbit(local(p))==q
        print(name(p),name(q),hist[p])
if __name__=='__main__':
    if sys.argv[1]=='sum':
        finish()
    else:
        batch(int(sys.argv[1]))
