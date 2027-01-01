"""Exact rational certificates for the manuscript. Run python -B verify.py."""
from fractions import Fraction as Q
from functools import cache
from math import comb

E = 2 * Q(1, 3)**53 / (1 - Q(1, 9))


def series(t):
    v = (t - 1) / (t + 1)
    return 2 * sum(v**i / i for i in range(1, 52, 2))


@cache
def log(r):
    j, t = 0, Q(r)
    assert t > 0
    while t >= 2:
        j, t = j + 1, t / 2
    while t < 1:
        j, t = j - 1, t * 2
    lo = series(t) + j * series(Q(2))
    return lo + min(0, j) * E, lo + (1 + max(0, j)) * E


def sum_of(*pairs):
    left = right = 0
    for a, (l, u) in pairs:
        left += min(a*l, a*u)
        right += max(a*l, a*u)
    return left, right


def h(t):
    return sum_of((-t, log(t)), (t-1, log(1-t)))


def w(s):
    t = s * Q(511, 512)
    return sum_of((1, h(t)), (t, log(511)))


def certify(key, bounds, a, b):
    l, u = bounds
    assert Q(a) < l <= u < Q(b), (key, float(l), float(u))
    print(key, 'in', (a, b))


b = log(Q(512, 511))[1] + log(512)[1]/511
slacks = []
for n in range(1, 16):
    c = 1
    for k in range(n+1):
        assert c == comb(n, k)
        slacks.append((Q(409, 1000) + (Q(5*k, n)-1)/4 - (log(c)[1]+b)/n, n, k))
        c = c * (n-k) // (k+1)
s, n, k = min(slacks)
assert len(slacks) == 135 and (n, k) == (15, 3) and s > Q(35, 10**6)
print('135 cases, min lower bound at', n, k, 'approximately', float(s))
p, eps = Q(1, 5), Q(1, 10**6)
g = sum_of((Q(4, 80), log(560)), (Q(1, 80), log(1820)))
f = sum_of((1, h(p)), (1-p, w(eps)), (p, log(512)), (-1, w(p+(1-p)*eps)))
certify('g', g, '.410229236437', '.410229236439')
certify('f', f, '.003379809144', '.003379809146')
certify('w', w(eps), '.00002101271', '.00002101272')
assert h(p)[0] > g[1] and g[0] - f[1] > Q('.40684942729')
assert g[0] - Q('.409') - (1-p) * w(eps)[1] > Q('.00121')
assert 4*16*2+16*3 == 176
assert 4*(16-3)+16-4 == 64
print('Both request-distortion gaps certified.')
