"""Exact examples and edge-by-edge certificates. Python 3.9+, standard library.
python -B -I -S certificate.py             # five-edge example and controls
python -B -I -S certificate.py 3 2         # deterministic construction
python -B -I -S certificate.py 3 2 --full  # also print exact data and residues
"""
from fractions import Fraction as Q
from math import isqrt, prod
from itertools import count, islice
import argparse


def require(condition, message):
    if not condition:
        raise ValueError(message)


def odd_prime(p):
    return (type(p) is int and p > 2 and p % 2 == 1
            and all(p % d for d in range(3, isqrt(p)+1, 2)))


def witness(params, fields):
    """Check the arithmetic certificate only. Return its residue matrix.
    No primality, integrality or unit assumption is delegated to callers.
    """
    require(0 < len(params) == len(fields), "wrong dimensions")
    require(all(type(t) in (int, Q) for t in params), "use exact rational data")
    seen, matrix = set(), []
    for j, (p, i) in enumerate(fields):
        require(odd_prime(p), "modulus is not an odd prime")
        require(p not in seen, "repeated prime")
        seen.add(p)
        require(type(i) is int and (i*i+1) % p == 0, "bad root of -1")
        row = []
        for k, t in enumerate(params):
            m, q = t.numerator, t.denominator
            den = (q-i*m) % p
            require(den != 0, f"pole at row {j}, column {k}")
            z = (q+i*m)*pow(den, -1, p) % p
            require((z == 0) == (j == k), f"wrong zero at row {j}, column {k}")
            row.append(z)
        matrix.append(row)
    return matrix


def cs(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def central_tangent(x, y):
    """x,y = tan(phi_+),tan(phi_-). The sign selects the arc in (0,pi)."""
    require(all(type(v) in (Q, int) and v >= 0 for v in (x, y)) and x+y > 0,
            "expected nonnegative rational root ratios, at least one positive")
    require(x*y != 1, "central tangent undefined at pi/2")
    return Q(x+y, x*y-1)


def tree(r, s, free):
    """Recover c and L, check the real inequalities and flux equations.
    Free data on a branched side are t_B followed by pairs t_a,t_b.
    """
    require(all(type(m) is int and m >= 1 for m in (r, s)), "invalid counts")
    require(len(free) == sum(2*m-1 for m in (r, s) if m > 1), "wrong free data")
    if r == s == 1:
        return ["interval"], [Q(1, 2)]
    require(all(type(t) is Q and 0 < t < 1 for t in free), "bad half-angle")
    data, labels, params, ratios = iter(free), [], [], []
    for sign, m in zip("+-", (r, s)):
        if m == 1:
            ratios.append(Q(0))
            continue
        tB = next(data)
        h, G = cs(tB)
        labels.append(sign+"B")
        params.append(tB)
        for j in range(1, m):
            ta, tb = next(data), next(data)
            ca, sa = cs(ta)
            cb, sb = cs(tb)
            tc = (ca*cb-sa*sb-h)/(sa*cb)
            require(cb > h and 0 < tc < sb/cb, "inadmissible fork")
            S = sb+cb*tc
            g = cb*sa+S*ca
            require(cb*ca-S*sa == h and g == (cb-h*ca)/sa > 0, "fork mismatch")
            require(g*g+h*h == cb*cb+S*S > 1, "amplitude mismatch")
            G += g
            labels.extend(sign+edge+str(j) for edge in "abc")
            params.extend((ta, tb, tc))
        ratios.append(G/h)
    x, y = ratios
    tL = central_tangent(x, y)
    require((tL > 0) == (x*y > 1), "wrong central branch")
    return labels+["L"], params+[tL]


def primes():
    for p in count(9, 4):
        if odd_prime(p):
            i = next(j for j in range(1, p) if (j*j+1) % p == 0)
            yield p, i


def residues(r, s, target, i):
    """Free phases in the order B,a1,b1,... on + then -."""
    active = "+" if r > 1 else "-"
    for sign, m in zip("+-", (r, s)):
        if m == 1:
            continue
        yield 0 if target == sign+"B" else 2
        for j in range(1, m):
            pair = (i, i)
            if target == sign+"B" and j == 1:
                pair = (2, 1)
            if target == "L" and sign == active and j == 1:
                pair = (Q(7,3), Q(1,2))
            for edge, xy in zip("abc", [(0,2), (2,0), (Q(4,5),1)]):
                if target == sign+edge+str(j):
                    pair = xy
            yield from pair


def construct(r, s):
    base = []
    for m in (r, s):
        if m > 1:
            base.extend([Q(1,2)] + [Q(1,5), Q(1,4)]*(m-1))
    free, fields = lift(r, s, base, 1000)
    if min(r, s) > 1:
        require(tree(r, s, free)[1][-1] > 0, "uniform box must give L < pi/2")
    return free, fields


def lift(r, s, base, d):
    """One CRT lift. Keep the initial central branch. Increase d if needed."""
    require(type(d) is int and d > 0, "invalid inverse step")
    labels, initial = tree(r, s, base)
    if r == s == 1:
        return base, [(5, 3)]
    eligible = (f for f in primes() if all(t.denominator % f[0] for t in base))
    fields = list(islice(eligible, len(labels)))
    M = prod(p for p, _ in fields)
    accum = [0]*len(base)
    for label, (p, i) in zip(labels, fields):
        weight = (M//p)*pow(M//p, -1, p)
        for j, value in enumerate(residues(r, s, label, i)):
            z = value.numerator*pow(value.denominator, -1, p) % p
            u = (z-1)*pow(i*(z+1), -1, p) % p
            t = base[j]
            accum[j] += weight*(u-t.numerator*pow(t.denominator, -1, p))
    free = [t+Q(x % M, d*M+1) for t, x in zip(base, accum)]
    require(all(0 <= u-t < Q(1,d) for u,t in zip(free,base)), "outside box")
    _, final = tree(r, s, free)
    require(final[-1]*initial[-1] > 0, "branch changed: increase d")
    return free, fields


def show(r, s, free, fields, full):
    labels, ts = tree(r, s, free)
    matrix = witness(ts, fields)
    print(f"PASS  r={r}  s={s}  edges={len(ts)}  primes={[p for p,_ in fields]}")
    if full:
        print("edge   t   p   i   |   Z residues in edge order")
        for label, t, (p,i), row in zip(labels, ts, fields, matrix):
            value = (str(t) if t.denominator.bit_length() < 2000
                     else hex(t.numerator)+"/"+hex(t.denominator))
            print(label, value, p, i, "|", *row)
    return ts


def reject(params, fields, expected):
    try:
        witness(params, fields)
    except ValueError as e:
        require(expected in str(e), f"unexpected rejection: {e}")
        print("REJECT as expected:", e)
        return
    raise RuntimeError("negative control accepted")


def small_angles():
    """Two branched sides with an obtuse central phase, before and after CRT."""
    base = [Q(1,5), Q(1,6), Q(1,32)]*2
    _, initial = tree(2, 2, base)
    require(initial[:4] == initial[4:8] and initial[3] == Q(127,53196)
            and initial[-1] == -Q(4036466400,737917559), "symmetric real example")
    free, fields = lift(2, 2, base, 10**6)
    reject(initial, fields, "pole at row 0, column 0")
    _, final = tree(2, 2, free)
    require(final[-1] < 0, "expected an obtuse central phase")
    rows = witness(final, fields)
    require(sum(bool(z) for row in rows for z in row) == 72, "matrix count")
    print("PASS  small angles: both sides branched, L > pi/2, 9 unique zeros")
    return free, fields


def examples():
    free = [Q(2,5), Q(1,11), Q(1,4)]
    fields = [(29,12),(61,50),(17,13),(97,22),(41,9)]
    ts = show(2, 1, free, fields, True)
    require(ts == free+[Q(161,435),-Q(115,51)], "wrong example")
    small_angles()
    reject([Q(8,15),Q(12,35),Q(10,23)],
           [(289,251),(1369,1252),(629,438)], "odd prime")
    reject([Q(1,2)], [(5,2)], "pole")
    reject([Q(1,2)], [(5,1)], "bad root")
    for r,s in [(1,1),(2,1),(1,2),(2,2),(3,2),(4,7),(8,1)]:
        free, fields = construct(r,s)
        show(r,s,free,fields,False)
    free[3:5] = free[1:3]
    _, repeated = tree(8,1,free)
    reject(repeated,fields,"wrong zero")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", nargs="*", type=int)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    if not args.counts:
        examples()
    elif len(args.counts) == 2 and min(args.counts) > 0:
        r,s = args.counts
        show(r,s,*construct(r,s),args.full)
    else:
        parser.error("supply two positive counts or no arguments")