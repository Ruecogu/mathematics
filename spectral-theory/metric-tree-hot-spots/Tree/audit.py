"""Local checks for fixed.tex, using only the standard library.
Run python -B -I -S audit.py. No files are read or written.
"""
from math import sin, cos, tan, atan2, acos, sqrt, hypot, pi
from itertools import combinations


def adj(edges):
    a = [[] for _ in range(len(edges)+1)]
    for u, v in edges:
        a[u].append(v)
        a[v].append(u)
    return a


def canonical(edges):
    a = adj(edges)
    def root(x, p):
        return '(' + ''.join(sorted(root(y, x) for y in a[x] if y != p)) + ')'
    return min(root(x, -1) for x in range(len(a)))


def trees(max_n):
    # Removing a leaf of a reduced tree either preserves reduction or
    # leaves one bivalent vertex. Reverse these two operations.
    by_n = [dict() for _ in range(max_n+1)]
    by_n[2]['edge'] = [(0,1)]
    for n in range(2, max_n+1):
        for edges in by_n[n].values():
            yield edges
            if n+1 <= max_n:
                for v, neighbors in enumerate(adj(edges)):
                    if len(neighbors) >= 3:
                        e = edges+[(v,n)]
                        by_n[n+1][canonical(e)] = e
            if n+2 <= max_n:
                for i, (v,w) in enumerate(edges):
                    e = edges[:i]+edges[i+1:]+[(v,n),(n,w),(n,n+1)]
                    by_n[n+2][canonical(e)] = e


def cut_check(edges):
    a = adj(edges)
    leaves = [i for i, row in enumerate(a) if len(row)==1]
    all_leaves = (1 << len(leaves))-1
    parents = [a[i][0] for i in leaves]

    def component(v,p):
        return (1 << v) | sum(component(u, v) for u in a[v] if u != p)

    cuts = []
    for v, w in edges:
        comp = component(v, w)
        mask = sum(1 << i for i, x in enumerate(leaves) if (comp >> x) & 1)
        cuts.extend([mask, all_leaves ^ mask])

    # Independent hull calculation by stripping every dispensable leaf.
    hull = [0]*(all_leaves+1)
    chosen = [tuple(i for i in range(len(leaves)) if mask >> i & 1)
              for mask in range(all_leaves+1)]
    for mask in range(1, all_leaves+1):
        remaining = set(range(len(a)))
        protected = {leaves[i] for i in chosen[mask]}
        while True:
            old = len(remaining)
            for v in list(remaining-protected):
                if sum(w in remaining for w in a[v]) < 2:
                    remaining.remove(v)
            if len(remaining)==old:
                break
        hull[mask] = sum(1 << v for v in remaining)
    splits = [(0, 'joint'), (all_leaves, 'free'),
              (all_leaves//3, 'pairwise alternating'), (1, 'pairwise one')]
    counts = {}
    for sub, label in splits:
        cap = [sum((sub>>i)&1 for i in ids) +
               len({parents[i] for i in ids if not (sub>>i)&1}) for ids in chosen]
        allowed = [x == m.bit_count() for m, x in enumerate(cap)]
        pairs = set()
        for p in range(1, all_leaves+1):
            if not allowed[p]:
                continue
            rem = all_leaves ^ p
            q = rem
            while q:
                if allowed[q] and not (hull[p]&hull[q]):
                    pairs.add((p.bit_count(),q.bit_count()))
                q = (q-1)&rem
        predicted = {(i,j) for m in cuts for i in range(1,cap[m]+1)
                     for j in range(1,cap[all_leaves ^ m]+1)}
        assert pairs == predicted
        counts[label] = pairs
    return counts['joint']


def check_counts():
    counts = {}
    mins = {}
    for e in trees(12):
        n = len(e)+1
        counts[n] = counts.get(n,0)+1
        for p,q in cut_check(e):
            mins[p,q] = min(mins.get((p,q),n),n-1)
    for (p,q), cost in mins.items():
        expected = 1 if p == q == 1 else 2*(max(p,q) if min(p,q)==1 else p+q)+1
        assert expected == cost
    assert sum(counts.values()) == 66
    print('Reduced trees by order:',counts)
    print('Cut/hull comparisons:',4*sum(counts.values()),'minimal ordered costs:',len(mins))

    for splits, ok in [((2,1,2,1),True), ((2,2,1,1),False)]:
        e = [(0,1)]
        for i, length in enumerate(splits):
            v = i//2
            for _ in range(length):
                w = len(e)+1
                e.append((v,w))
                v = w
        for v, row in enumerate(adj(e)):
            for _ in range(3-len(row)):
                e.append((v,len(e)+1))
        assert len(e) == 17
        assert ((3,3) in cut_check(e)) == ok
        print('Figure 1:',splits,'admits (3,3):',ok)


def check_crossing(t):
    # Root 0, active branches on 1,2. The third direction is a
    # noncritical fork whose total length is below one.
    h1,h2 = .43,.37
    G1 = 2*sqrt(1-h1*h1)
    G2 = sqrt(1-h2*h2)+sqrt(.89**2-h2*h2)
    A,B = hypot(h1,G1),hypot(h2,G2)
    phi1,phi2 = atan2(G1,h1),atan2(G2,h2)
    l,m,n = .12,.13,.19
    r = tan(m)+tan(n)
    Y = (sin(l)+r*cos(l))/(cos(l)-r*sin(l))
    J = sqrt(A*A-t*t)+t*Y
    rho = hypot(J,t)/B
    g = t*(cos(l)+Y*sin(l))
    vals = [t,h1,-rho*h2,g,1,1,-rho,-rho*.89,g/cos(m),g/cos(n)]
    edges = [(0,1,acos(t/A)-phi1), (0,2,acos(-t/(rho*B))-phi2),
             (0,3,l), (1,4,acos(h1)), (1,5,acos(h1)),
             (2,6,acos(h2)), (2,7,acos(h2/.89)), (3,8,m),(3,9,n)]
    residual = [0.]*10
    for u,v,d in edges:
        assert 0 < d < pi
        for i,j in [(u,v),(v,u)]:
            residual[i] += (vals[j]-vals[i]*cos(d))/sin(d)
    assert max(map(abs,residual)) < 1e-12
    assert [i for i,x in enumerate(vals) if x==max(vals)]==[4,5]
    assert [i for i,x in enumerate(vals) if x==min(vals)]==[6]

    def inertia(k):
        # L_w-M, using half-angle masses instead of endpoint derivatives.
        diag = [0.]*10
        links = []
        for u,v,d in edges:
            r = tan(k*d/2)
            w = (r+1/r)/2
            diag[u] += w-r
            diag[v] += w-r
            links.append((u,v,w))
        for u,v,w in reversed(links):
            assert abs(diag[v]) > 1e-12
            diag[u] -= w*w/diag[v]
        return sum(x<0 for x in diag)
    indices = inertia(.9999),inertia(1.0001)
    assert indices == (1,2)
    return max(map(abs,residual))


if __name__ == '__main__':
    check_counts()
    errs = [check_crossing(i/1000) for i in range(-30,31)]
    print('Vertex crossing, noncritical fork:',len(errs),'max flux error:',max(errs))
    print('Inertia of L_w-M below/above crossing: (1, 2) throughout.')
