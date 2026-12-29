"""Reproduce outputs and compare the two printed certificate tables."""
import hashlib
import re
import subprocess
import sys
from fractions import Fraction as Q
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions. Do not use -O or -OO.")

base = Path(__file__).resolve().parent
def lines(name):
    return (base / name).read_text(encoding="utf-8").splitlines()

def payload():
    records = lines("SHA256SUMS")
    found = set()
    for record in records:
        h, name = record.split("  ")
        assert name not in found and Path(name).name == name
        assert hashlib.sha256((base/name).read_bytes()).hexdigest() == h, name
        found.add(name)
    required = set("""README.md threshold.pdf threshold.tex verify.py
                     check.py replay.py reject.py check.out replay.out reject.out
                     anchor.txt witness.txt geometry.py moments.py lower.py anchor.py""".split())
    assert found == required
    print("SHA-256 verified for all",len(found),"listed files.",flush=True)

def planar():
    # Integrate the planar triangle expression with b=a*z.
    def m(k):
        return Q(1,k+1)-Q(2,k+2)+Q(1,k+3)
    triangle = Q(6,8)*((m(1)+m(3))/9 + m(2)/12)
    assert triangle == Q(1,96) == Q(1,2)**4/6
    # 2I(ball)/vol(ball)^3 and 2J(half-ball,o)/vol(half-ball)^2, divided by pi^2.
    a = sum(Q(2*comb(4,k)*(-1)**k,2*k+1) for k in range(5))
    assert 4*a/Q(4,3)**3 == Q(48,35)
    assert 4*Q(1,2)**3/Q(2,3)**2 == Q(9,8)
    assert 4-3*Q(355,113)**2/8 > 0
    print("Section constants checked.",flush=True)

def run(name):
    p = subprocess.run([sys.executable, "-B", "-E", "-S", name+".py"],
                       cwd=base, capture_output=True, text=True)
    if p.returncode or p.stdout.splitlines()!=lines(name+".out"):
        raise RuntimeError((name,p.returncode,p.stdout,p.stderr))
    print(name, "matches the recorded output.", flush=True)
    return p.stdout.splitlines()

def tables():
    rows = []
    for line in lines("threshold.tex"):
        m = re.fullmatch(r"\s*((?:\d+&){3,4}\d+)(?:\\\\)?\s*",line)
        if m:
            rows.append(list(map(int,m.group(1).split("&"))))
    assert len(rows) == 15
    main = run("check")
    assert rows == [list(map(int, line.split())) for line in main[3:-1]]
    replay = run("replay")
    results = [list(map(int,line.split())) for line in replay[1:-1]]
    assert len(results) == 25
    for i,(a,b,s,l,r) in enumerate(rows[:10]):
        assert results[2*i:2*i+2] == [[2*i,s,a,l],[2*i+1,s,b,r]]
    for i,(a,b,j,m) in enumerate(rows[10:]):
        assert [2,3,4,7,24][i] == j
        lo,hi,gap = results[20+i]
        assert [a,b,m] == [1000*lo,1000*hi,gap]
    print("All 15 manuscript rows agree with both runs.",flush=True)
    run("reject")

if __name__ == "__main__":
    payload()
    planar()
    tables()
    print("Offline verification passed.")