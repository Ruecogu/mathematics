"""Run from the source directory with python -B -I -S crosscheck.py.
Read the certificate, recipe and increment tables from the TeX source. No TeX execution or optional packages.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import prod
import runpy

if not __debug__:
    raise RuntimeError("crosscheck requires assertions")

api = runpy.run_path("certificate.py")
src = Path("certificates.tex").read_text(encoding="utf-8")


def tables():
    for block in src.split(r"\hline")[1:]:
        rows = block.split(r"\end{array}")[0].splitlines()
        yield [[item.strip() for item in line.strip().rstrip("\\").split("&")]
               for line in rows if "&" in line]


example, recipe, increments = tables()
labels, ts = api["tree"](2, 1, [F(2,5), F(1,11), F(1,4)])
fields = [(int(row[2]), int(row[3])) for row in example]
matrix = api["witness"](ts, fields)
assert [row[0] for row in example] == [name.strip("+1") for name in labels]
assert [F(row[1]) for row in example] == ts
assert [list(map(int,row[4:])) for row in example] == matrix
print("TeX five-edge certificate: all entries match")

# Recompute the selected fork on each row over the rationals.
for edge, *data in recipe:
    w,x,y,left,right,n,d = map(F,data[:7])
    P,T = 1+w*w,1-w*w
    H,K = w*(x*x-1)*(y*y+1),2*w*(x*x*y*y+1)-2*P*x*y
    N,D = 2*w*x*(y*y+1)-P*y*(x*x+1),y*(x*x-1)
    assert (H-K,H+K,N,D) == (left,right,n,d)
    if D:
        assert T+N/D == F(data[-1])
    else:
        assert edge=="b" and N and data[-1]==r"\text{--}"
    num,den = P*D+T*D+N,P*D-T*D-N
    assert num/den == dict(B=F(1,5),a=F(7,3),b=-1,c=F(7,3),L=0)[edge]
    for t in (w+1,x+1,y+1,right,den,left,n,d,num):
        if not t:
            continue
        for value in (abs(t.numerator), t.denominator):
            for p in (2,3,5,7):
                while value % p == 0:
                    value //= p
            assert value == 1
print("TeX residue prescription: five rows, all nonzero constants are 7-smooth")

# Check actual output against every prescribed free phase, and use the
# direct edge and aggregate fork admittances to recompute the central data.
count = cells = 0
for r,s in list(product(range(1,9),repeat=2))+[(1,19),(23,2),(11,13)]:
    free, fields = api["construct"](r,s)
    labels, ts = api["tree"](r,s,free)
    rows = api["witness"](ts,fields)
    assert len(ts)==1+sum(3*m-2 for m in (r,s) if m>1)
    count += 1
    cells += len(ts)**2
    if r==s==1:
        continue
    for (p,i),row,target in zip(fields,rows,labels):
        assert p>7 and p%4==1 and 2*i<p
        active = ("+" if r>1 else "-") if target=="L" else target[0]
        typ = target.strip("+-0123456789")
        w,x,y = next(list(map(F,line[1:4])) for line in recipe if line[0]==typ)
        fork = target[2:] if typ in ("a","b","c") else "1"
        for label,found in zip(labels[:-1],row[:-1]):
            name = label[1]
            if name=="c":
                continue
            if name=="B":
                expected = w if label[0]==active else F(2)
            elif label[0]==active and label[2:]==fork:
                expected = x if name=="a" else y
            else:
                expected = F(i)
            assert (found*expected.denominator-expected.numerator)%p==0
    values = dict(zip(labels,ts))
    rho = []
    for sign,m in zip("+-",(r,s)):
        if m==1:
            rho.append(F(0))
            continue
        t = values[sign+"B"]
        adm = 2*t/(1-t*t)
        for j in range(1,m):
            a,b,c = (values[sign+e+str(j)] for e in "abc")
            ta,tb = 2*a/(1-a*a),2*b/(1-b*b)
            T = tb+c
            assert 1-ta*T>0
            adm += (ta+T)/(1-ta*T)
        rho.append(adm)
    assert (1-prod(rho))*ts[-1]+sum(rho)==0
print("Certified size pairs:",count,"matrix cells:",cells)

# Compare both printed CRT rows and the prime list to exact lift data.
origin = [F(1,5), F(1,6), F(1,32)]*2
free, fields = api["lift"](2,2,origin,10**6)
small = src.split(r"\label{sec:small}")[1]
p_row, i_row = [list(map(int, line.strip().rstrip("\\").split("&")[1:]))
                for line in small.splitlines() if line.strip().startswith(("p&", r"\iota&"))]
assert list(zip(p_row,i_row)) == fields
M = prod(p for p,i in fields)
assert "M="+str(M) in small
assert [row[0] for row in increments]==["+","-"]
R = [int(val) for row in increments for val in row[1:]]
assert len(R)==6 and all(0<=r<M for r in R)
assert [t+F(r,10**6*M+1) for t,r in zip(origin,R)] == free
print("TeX small-angle example: prime list, roots, M and all six increments match")