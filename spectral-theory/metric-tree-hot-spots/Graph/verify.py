"""Offline verifier, independent of the generator and TeX. Python 3.9+.
python -B -I -S verify.py [cases.json]
Input format is described in README.md. The checks use exact arithmetic.
"""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json
import sys


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def unpack(case):
    r, s = case["counts"]
    check(all(type(n) is int and n >= 1 for n in (r,s)), "invalid counts")
    labels = []
    for sign,n in zip("+-",(r,s)):
        if n > 1:
            labels.append(sign+"B")
            for j in range(1,n):
                labels += [sign+e+str(j) for e in "abc"]
    labels += ["L" if labels else "interval"]
    data = case["edges"]
    check([row[0] for row in data] == labels, "unexpected edge list")
    values = {}
    for edge,t,p,i in data:
        check(type(t) is str and type(p) is int and type(i) is int, "invalid fields")
        if "0x" in t:
            a,b = t.split("/")
            values[edge] = F(int(a,16),int(b,16))
        else:
            values[edge] = F(t)
    return values


def geometry(case):
    """Transfer unit tip data to the roots; test the opposite root boundary."""
    v = unpack(case)
    if "interval" in v:
        check(v["interval"] > 0 and case["branch"] == "interval", "invalid interval")
        return ()
    ratios = []
    for sign,m in zip("+-",case["counts"]):
        if m == 1:
            ratios.append(F(0))
            continue
        t = v[sign+"B"]
        check(0 < t < 1, "direct phase outside (0,pi/2)")
        h = (1-t*t)/(1+t*t)
        rho = 2*t/(1-t*t)
        for j in range(1,m):
            a,b,c = [v[sign+e+str(j)] for e in "abc"]
            check(0 < a < 1 and 0 < b < t and 0 < c < 2*b/(1-b*b), "invalid fork")
            # Normalized admittance at the fork and transfer back over a.
            ta = 2*a/(1-a*a)
            load = 2*b/(1-b*b)+c
            denom = 1-ta*load
            check(denom > 0, "handle would not stay positive")
            H = (1-b*b)/(1+b*b) * (1-a*a)/(1+a*a) * denom
            check(H == h, "unequal designated tips")
            rho += (ta+load)/denom
        ratios.append(rho)
    # Start the central solution with value 1 and derivative -x. Its end
    # value and derivative pointing back are proportional to the following
    # pair, with a common positive scale. Enforce the second root condition.
    x,y = ratios
    L = v["L"]
    check(L != 0, "zero tangent")
    sign = 1 if L > 0 else -1
    check(case["branch"] == ("acute" if sign > 0 else "obtuse"), "branch label")
    end = sign*(1-x*L)
    back = sign*(L+x)
    check(end < 0 and back+y*end == 0, "central matching")
    return tuple(ratios)


def arithmetic(case):
    """Test Gaussian numerators and denominators without dividing mod p."""
    values = unpack(case)
    seen = set()
    for edge,_,p,i in case["edges"]:
        check(p > 2 and all(p % j for j in range(2,isqrt(p)+1)), "composite modulus")
        check(p not in seen and (i*i+1) % p == 0, "prime or square root")
        seen.add(p)
        zeros = []
        for key,t in values.items():
            real, imag = t.denominator, i*t.numerator
            check((real-imag) % p != 0, "noninvertible denominator")
            if (real+imag) % p == 0:
                zeros.append(key)
        check(zeros == [edge], "off-diagonal or missing zero")
    return len(values)**2


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("cases.json")
    cases = json.loads(path.read_text(encoding="utf-8"))
    check(isinstance(cases,list) and cases, "no cases")
    for case in cases:
        geometry(case)
        n = arithmetic(case)
        print("PASS",case["id"],case["counts"],case["branch"],n,"entries")