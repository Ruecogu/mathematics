"""Positive and negative controls. Run with python -B -I -S regression.py."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import runpy

root = Path(__file__).resolve().parent
g = runpy.run_path(str(root/"certificate.py"))
v = runpy.run_path(str(root/"verify.py"))
cases = {c["id"]: c for c in json.loads((root/"cases.json").read_text(encoding="utf8"))}
check = v["check"]


def reject(f, text, *args):
    try:
        f(*args)
    except ValueError as e:
        check(text in str(e), f"unexpected failure: {e}")
        print("REJECT as expected:", e)
        return
    raise RuntimeError("negative control accepted")


def encode(t):
    if max(abs(t.numerator).bit_length(), t.denominator.bit_length()) < 6000:
        return str(t)
    return hex(t.numerator)+"/"+hex(t.denominator)


def pack(r,s,free,fields):
    labels, ts = g["tree"](r,s,free)
    branch = "interval" if r == s == 1 else "acute" if ts[-1] > 0 else "obtuse"
    return {"counts":[r,s], "branch":branch,
            "edges":[[k,encode(t),p,i] for k,t,(p,i) in zip(labels,ts,fields)]}


def match_frozen(key, result):
    expected = dict(cases[key])
    expected.pop("id")
    check(result == expected, "fixture mismatch: "+key)


base = [F(1,5),F(1,6),F(1,32)]*2
free, fields = g["lift"](2,2,base,10**6)
initial = pack(2,2,base,fields)
rho = F(41021,49200)
check(v["geometry"](initial) == (rho,rho), "symmetric admittances")
raw = list(v["unpack"](initial).values())
check(raw[:4] == raw[4:8] and raw[3]==F(127,53196)
      and raw[-1] == -F(4036466400,737917559), "symmetric example")
print("PASS symmetric real data, including the repeated edges")
reject(v["arithmetic"],"noninvertible denominator",initial)
# Conjugating the first root removes the pole. Both B columns now vanish.
duplicate = deepcopy(initial)
duplicate["edges"][0][3] = 8
check([j for j,t in enumerate(raw) if (t.denominator+8*t.numerator)%13 == 0]
      == [0,4], "both direct branches must vanish")
reject(v["arithmetic"],"off-diagonal",duplicate)
reject(g["witness"],"wrong zero at row 0, column 4",raw,[(13,8)]+fields[1:])
small = pack(2,2,free,fields)
match_frozen("small",small)
x,y = v["geometry"](small)
check(F(4,5)<x<F(9,10) and F(4,5)<y<F(9,10) and x!=y and x*y<1, "small angles")
check(v["arithmetic"](small)==81, "small certificate")
print("PASS small CRT, product below 1, all 81 entries")
uniform = pack(2,2,*g["construct"](2,2))
match_frozen("uniform",uniform)
x,y = v["geometry"](uniform)
check(x*y>1 and v["arithmetic"](uniform)==81, "uniform certificate")
print("PASS same topology, product above 1, all 81 entries")
# The pole and its two sides are unit tests for the phase helper alone.
pole = F(2)
e = F(1,10**20)
reject(g["central_tangent"],"undefined",F(1,2),pole)
check(g["central_tangent"](F(1,2),pole-e)<0<g["central_tangent"](F(1,2),pole+e),
      "near-pole signs")
# Reversing the central angle and conjugating its target root preserves
# the arithmetic test. Both the nominal branch and the boundary must pass.
bad = deepcopy(small)
bad["edges"][-1][1] = str(-F(bad["edges"][-1][1]))
bad["edges"][-1][3] = bad["edges"][-1][2] - bad["edges"][-1][3]
v["arithmetic"](bad)
reject(v["geometry"],"branch label",bad)
bad["branch"] = "acute"
reject(v["geometry"],"central matching",bad)
bad = deepcopy(small)
bad["edges"][3][1] = "1/1000"
reject(v["geometry"],"unequal designated tips",bad)
bad = deepcopy(small)
bad["edges"][0][2:]=[289,251]
reject(v["arithmetic"],"composite",bad)
reject(g["witness"],"odd prime",[F(8,15),F(12,35),F(10,23)],
       [(289,251),(1369,1252),(629,438)])
reject(g["witness"],"pole",[F(1,2)],[(5,2)])
reject(g["witness"],"bad root",[F(1,2)],[(5,1)])
for key,r,s in [("interval",1,1),("negative-side",1,2),("unequal",3,2)]:
    match_frozen(key,pack(r,s,*g["construct"](r,s)))
match_frozen("five",pack(2,1,[F(2,5),F(1,11),F(1,4)],
                         [(29,12),(61,50),(17,13),(97,22),(41,9)]))
# A denominator divisible by the first eligible prime must force it to be skipped.
other = [F(1,2),F(1,5),F(3,13)]
f2,p2 = g["lift"](2,1,other,1000000)
check(p2[0][0] == 17, "denominator prime")
v["geometry"](pack(2,1,f2,p2))
v["arithmetic"](pack(2,1,f2,p2))
cells = 0
for r,s in list(product(range(1,9), repeat=2))+[(1,19),(23,2),(11,13)]:
    c = pack(r,s,*g["construct"](r,s))
    v["geometry"](c)
    cells += v["arithmetic"](c)
check(cells == 55579, "grid")
print("PASS independent recheck of 67 generated pairs:",cells,"entries")