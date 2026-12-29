"""Local exact stress tests for sharp.tex. Standard library only.
These finite checks are independent of the asymptotic proof.
"""
from fractions import Fraction as Q
from math import comb


def fair_list(q, omit_one=False):
    # Coefficients proportional to ideal centered size probabilities.
    a = [1]
    for j in range(q + 1):
        w = 2**(q-j)
        if omit_one and w == 1:
            continue
        for _ in range((j+1)**2):
            a = [x+y for x, y in zip(a + [0]*w, [0]*w + a)]
    return a


def test_kernel(q):
    a = fair_list(q)
    m = len(a)-1
    assert m <= 12*2**q
    assert sum(a) == 2**sum((j+1)**2 for j in range(q+1))
    step = 2**(q-1)
    # At nontrivial step-th roots of unity the polynomial vanishes
    # to order at least four. Compare moments by direct summation.
    for e in range(4):
        values = [sum(a[k]*k**e for k in range(r, m+1, step))
                  for r in range(step)]
        assert len(set(values)) == 1
    J = 6*((m+step-1)//step)
    table = [4*J**2 + (2*j-J)**2 for j in range(J+1)]
    v = [0]*(J*step+m+1)
    for j, p in enumerate(table):
        for k, c in enumerate(a):
            v[j*step+k] += p*c
    assert all(v[k-1]*v[k+1] > v[k]**2 for k in range(m+1, J*step))
    broken = fair_list(q, True)
    assert all(x == 0 for x in broken[1::2])
    assert sum((-1)**j*x for j, x in enumerate(broken)) == sum(broken)
    # Width one is essential in this ideal dyadic example.
    return J*step-m-1


def test_frequency_cover():
    count = 0
    for q in range(21):
        for i in range(1, 3217):
            # At the endpoint use 22/7 as a rational overestimate of pi.
            theta = Q(22*i, 7*3216)
            if theta*2**q < 1:
                continue
            j = next((j for j in range(q+1) if theta*2**(q-j) <= 1), q)
            assert Q(1, 2) <= theta*2**(q-j) <= Q(22, 7)
            assert 2**q*theta <= 2**j*Q(22, 7)
            count += 1
    return count


def test_levels():
    count = 0
    for b in (2, 3, 5, 8):
        for h in range(1, 10):
            for M in range(h+1):
                arities = [b+1]*M + [b]*(h-M)
                capacity = (b+1)**M*b**(h-M)
                for w in sorted({1, 2, b, capacity-1, capacity, capacity//2}):
                    if not 1 <= w <= capacity:
                        continue
                    k, size, depth = w, w, 0
                    for r in reversed(arities):
                        k = (k+r-1)//r
                        size += k
                        depth += 1
                        if k == 1:
                            break
                    assert k == 1 and size <= 3*w
                    assert depth <= 1 + (w-1).bit_length()
                    count += 1
    return count


def test_paths():
    count = 0
    for x in (2**18, 2**30):
        a, b = 1, 1+x
        for i in range(2, 101):
            a, b = b, b+x*a
            j = (i+1)//2
            assert b == sum(comb(i+1-k,k)*x**k for k in range(j+1))
            if i % 2 == 0:
                assert abs(Q(b, a*(j+1))-1) <= Q(4*j*j, x)
                count += 1
    return count


if __name__ == '__main__':
    print("height tests", test_levels())
    print("path adjustment tests", test_paths())
    print("frequency tests", test_frequency_cover())
    print("strict inequalities by dyadic example", [test_kernel(q) for q in range(2,9)])
