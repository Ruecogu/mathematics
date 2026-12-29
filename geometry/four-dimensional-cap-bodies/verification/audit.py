"""Read-only checks on inputs, the independent partition and the per-band squared norms.
Python 3.10+ standard library. No stored partition is used to prove the inequalities.
"""
from hashlib import sha256
from pathlib import Path
from math import isqrt
import sys

if not __debug__:
    raise SystemExit("Assertions must be enabled.")
HERE = Path(__file__).resolve().parent
Q = 2**20
TABLE = "29180bfd0a3e2009087944a6161deb5b8304f8e91f81ea55f8b558d858a401de"
PARTITION = "ea0324f55bfe6ead03066ad2539fe772930095afb936e53677d7b5ec8a138a69"
raw = (HERE/"eight_cert.txt").read_bytes()
assert sha256(raw).hexdigest() == TABLE
header, *rows = [tuple(map(int, line.split())) for line in raw.splitlines()]
assert header == (66754, 488, 76) and len(rows) == 564
nodes = rows[:76]
assert all(len(v) == 34 for v in nodes)
left = header[0]
bands = []
diag = []
for right, A, weight, j, t in rows[76:]:
    assert left < right <= 516096 and right-left < header[0]
    assert 5 <= A <= 9 and weight > 0 and 0 <= j < 75 and 0 <= t <= 10**7
    w = [x*10**7 + (y-x)*t for x,y in zip(nodes[j], nodes[j+1], strict=True)]
    den = 25000*sum(z*z for z in w)
    assert den > 0
    diag.append(sum(isqrt(99999*10**16*z*z//den)**2 for z in w))
    bands.append((left, right))
    left = right
assert left*128 == 63*Q and max(diag) == 39999599877167614
print("Table and diagonal checks passed.")
if len(sys.argv) == 1:
    raise SystemExit(0)
if len(sys.argv) != 2:
    raise SystemExit("Supply at most one partition path.")
src = Path(sys.argv[1])
digest = sha256()
pairs = length = pieces = 0
shortest = Q
with src.open("rb") as stream:
    for j, (y, v) in enumerate(bands):
        for i, (x, u) in enumerate(bands[:j+1]):
            record = stream.readline()
            digest.update(record)
            a, b, *points = map(int, record.split())
            assert (a, b) == (78+i, 78+j)
            assert max(u,v) < x+y == points[0] < points[-1] == Q
            for t in (Q-u-v, Q//2-u, Q//2+u, Q//2-v, Q//2+v):
                if x+y < t < Q:
                    assert t in points
            for lo, hi in zip(points, points[1:]):
                assert lo < hi
                length += hi-lo
                shortest = min(shortest, hi-lo)
                pieces += 1
            pairs += 1
    assert stream.read(1) == b""
assert (pairs, pieces, length, shortest) == (119316, 3416748, 68812788561, 1)
assert digest.hexdigest() == PARTITION
print("Partition checked:", pairs, "pairs,", pieces, "intervals,", length,
      "ticks, minimum width", shortest)
print("SHA256", digest.hexdigest())
