"""Finite checks for the examples in dyadic.tex. Run python -B verify.py."""
from fractions import Fraction as F
from itertools import product
from math import atan, cos, exp, log, pi, sin, sqrt, tan, acos, prod
from pathlib import Path
from hashlib import sha256
import re


if not __debug__:
    raise RuntimeError("Enable assertions")


def base(d):
    return {v: prod(F(2 - abs(x), 4) for x in v)
            for v in product((-1, 0, 1), repeat=d)}


def check(law, mean, raw):
    assert min(law.values()) > 0
    assert sum(law.values()) == 1
    for i in range(len(mean)):
        assert sum(a*v[i] for v, a in law.items()) == mean[i]
        for j in range(len(mean)):
            assert sum(a*v[i]*v[j] for v, a in law.items()) == raw[i][j]


t, f, delta, alpha = F(1, 100), F(1, 30), F(1, 10**9), F(-7, 3)
L = {v: a*(1+2*t*v[2]+2*delta*(v[0]+v[1])+2*alpha*t*v[0]*v[1])
     for v, a in base(3).items()}
check(L, [delta, delta, t],
      [[F(1,2),alpha*t/2,0], [alpha*t/2,F(1,2),0], [0,0,F(1,2)]])
assert 100*(1-exp(-4))**3 > 64
for d in (2,3):
    from math import gamma
    norm_inv_sq = 2**(1-d)*gamma(1.5)**d/gamma(1.5*d)
    k = 2**(1-d)*pi**(d/2)/gamma(1.5*d)
    assert abs(k/norm_inv_sq*2**d - 4**d) < 1e-10

M = int(t**-4)
eta = f/(2*M*M+f)
L = {v: a*(1+2*t*sum(v)+2*f*v[0]*v[1]-2*f*(sum(x*x for x in v)-1))
     for v, a in base(2).items()}
check(L, [t]*2, [[(1-f)/2,f/2],[f/2,(1-f)/2]])
L = {v:a*(1-eta) for v,a in L.items()}
L[M,-M] = L[-M,M] = eta/2
check(L, [(1-eta)*t]*2, [[(1-eta)/2,0],[0,(1-eta)/2]])

M, eta = int(t**-1), 2*t**3
L = {v:a*(1+2*t*sum(v)) for v,a in base(2).items()}
L[1,1] -= eta*M*M/(2*(1-eta))
L[-1,-1] -= eta*M*M/(2*(1-eta))
L[0,0] += eta*M*M/(1-eta)
L = {v:a*(1-eta) for v,a in L.items()}
L[M,M] = eta
check(L, [(1-eta)*t+eta*M]*2, [[(1-eta)/2,0],[0,(1-eta)/2]])
print("Mass, positivity, first and raw second moments, constants OK")

for theta in (pi/2, 2*pi/3, 0.95*pi):
    beta = pi*sin(theta)/theta**2
    z = 1.e-6
    theta2 = 2*atan(tan(theta/2)/sqrt(1-2*z))
    assert abs((pi/theta-pi/theta2)/z-beta)<1.e-5
for a in (-1.5,1.5):
    z = 1.e-6
    assert abs((pi/acos(-a*z)-2)/z+4*a/pi)<1.e-5
print("Finite differences for both wedge exponents OK")

# Only the following document checks require PyMuPDF.
import pymupdf as fitz
pdf = fitz.open("dyadic.pdf")
if Path("dyadic.log").is_file():
    logfile = Path("dyadic.log").read_text(errors="replace")
    assert not re.search(r"Overfull|Underfull|Missing character|Warning|^!", logfile, re.M)
    print("Local compilation log checked")
else:
    print("No compilation log present. Compile dyadic.tex twice to check the log.")
tex = Path("dyadic.tex").read_text(encoding="utf-8")
labels = re.findall(r"\\label\{([^{}]+)\}", tex)
refs = re.findall(r"\\(?:eq)?ref\{([^{}]+)\}", tex)
assert len(labels)==len(set(labels)) and set(refs)<=set(labels)
uris = set()
for page in pdf:
    text = page.get_text()
    assert '??' not in text and len(text)>400
    for word in page.get_text('words'):
        x,y,X,Y = word[:4]
        assert x>25 and y>25 and X<page.rect.width-25 and Y<page.rect.height-25
    uris.update(i['uri'] for i in page.get_links() if 'uri' in i)
print(len(pdf), "pages,",len(labels),"labels,",len(refs),"cross-references")
print(*sorted(uris),sep='\n')
assert len(uris)==8
for file in ("dyadic.pdf","dyadic.tex"):
    b = Path(file).read_bytes()
    print(file,len(b),sha256(b).hexdigest())
