# Independent reconstruction target

Use only this document and eight_cert.txt for a fresh implementation. The target is an inequality on a continuum. Finite sampling alone does not prove it. All angles are in radians. This file states the analytic problem independently of the manuscript's algorithm.

## Data

Set $Q=1048576$ and $H=10^8$. Decode the ASCII text as rows of whitespace-separated decimal integers. The header is $(66754,488,76)$. Lines 2 through 77 contain vectors $u_0,\ldots,u_{75}$ with 34 coordinates each. Each subsequent row $(b,A,p,j,t)$ defines one band with integer endpoints $l,b$, where the first $l$ is 66754 and each later $l$ is the preceding $b$. Require
\[
 0<l<b\le516096,\quad b-l<66754,\quad 5\le A\le9,\quad
 p>0,\quad 0\le j<75,\quad 0\le t\le10^7 .
\]
Require 488 bands and final $b=516096$. Define
\[
 \ell=l\pi/Q,\quad \beta=b\pi/Q,\quad a=A/20,\quad \rho=p,\quad
 w=(10^7-t)u_j+t u_{j+1}\ne0 .
\]
For $m=0,\ldots,33$ use
\[
 h[m]=\frac{\operatorname{sgn}(w[m])}{H}
 \left\lfloor\sqrt{\frac{99999H^2w[m]^2}{25000\sum_n w[n]^2}}\right\rfloor .
\]
The zero components stay zero. Set $h_k=(h[2k],h[2k+1])$, $0\le k\le16$.

## Two separate tests

First verify $\sum_k\|h_{ik}\|^2\le99999/25000$ for every band $i$. Then take every unordered pair of bands, allowing two distinct tips to have the same band. For **all** real $\ell_i+\ell_j\le\delta\le\pi$ verify
\[
 \sum_{k=0}^{16}\frac{h_{ik}\cdot h_{jk}}{k+1}U_k(\cos\delta)
 +\frac{\rho_i^2\Phi_{ij}(\delta)+\rho_j^2\Phi_{ji}(\delta)}{2\rho_i\rho_j}
 \le-10^{-6}.
\]
Here $U_0(x)=1$, $U_1(x)=2x$, $U_{k+1}(x)=2xU_k(x)-U_{k-1}(x)$.

For the ordered term $i\to j$, put $s=\sin\beta_j$ and
\[
 z(y)=\sin\beta_i\cos\delta+y\cos\beta_i\sin\delta,\qquad
 \Phi_{ij}(\delta)=\tfrac12\int_{-1}^1 f(z(y))\,dy .
\]
Use $f(z)=0$ for $z>s$, $f(-1)=\mathbf1_{a_i\le s}$ and otherwise
\[
 f(z)=T\left(\frac{s+a_i z}{\sqrt{(1-a_i^2)(1-z^2)}}\right).
\]
For $1/3<x<1/\sqrt3$ write $\alpha=\arccos(\sqrt2 x/\sqrt{1-x^2})$. The CDF is
\[
 T(x)=
 \begin{cases}
 0 & x\le1/3,\\
 (6/\pi)[x(\pi/3-\alpha)-\pi/6+\arcsin(\sin\alpha/\sqrt3)]
    & 1/3<x<1/\sqrt3,\\
 2x-1 & 1/\sqrt3\le x<1,\\
 1 & x\ge1.
 \end{cases}
\]
The middle branch integrates $\cos v/\sqrt{2+\cos^2v}$ with primitive $\arcsin(\sin v/\sqrt3)$.

## Audit points

* At $\delta=\pi$ use $z=-\sin\beta_i$ and $U_k(-1)=(-1)^k(k+1)$. Multiplication by the sine of the separation loses the endpoint unless recovered by a limit or a separate estimate.
* Reverse the whole ordered term, including tilt, cutoff and weight, to obtain its counterpart. Reversing just the weights is a useful negative control.
* Record how the interval interiors, cutoff crossings, tangencies and both endpoints were covered. Preserve a failing pair, interval and enclosures on an inconclusive run. The number of accepted intervals can depend on the method.
* This test certifies the numerical lemma. The reduction from illumination to this lemma is a separate mathematical argument.
