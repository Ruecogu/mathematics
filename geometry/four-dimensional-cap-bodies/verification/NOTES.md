# Second calculation for Lemma 6

The two implementations use the same table, the latitude integral (12) and the derivative bound (13). The second uses different precision, rounding, subdivision and an extra check at $\pi$. Its range $[a,b)$ selects the second zero-based band index $j$ and tests $0\le i\le j$ for every $a\le j<b$. The diagonal at zero is separate from the test on two distinct tips in one band.

## Enclosures in independent.py

Use $Q=2^{20}$ and scales $R=10^{27}$, $Z=10^{17}$, $P=10^{12}$. Machin's identity follows by taking the tangent of $4\arctan(1/5)$, which gives $120/119$, and subtracting $\arctan(1/239)$ in the first quadrant. Alternating rational sums enclose $\pi$ and give $\pi^2<9.87$. For the trigonometric series, eighteen signed floors cost less than $18/R$. The angle perturbation and the tail each cost less than $1/R$ since $2^{36}R<36!$. The two products in angle addition cost less than $81/R$ together. Since $162Z<R$, nearest rounding leaves less than one unit of sine error at scale $Z$.

For the 1,536 inner trapezoids, subtract twenty units from the cosine approximation at scale $R$ before applying the increasing transformation for $\psi$. Equalities in the positive parts contribute zero. Use the same branch over each entire outer cell as required by Appendix A. At the south pole the minimum $G$ vanishes, though $Y$ may be positive. Round heights up at scale $P$ and add $\lceil987Pd^2/(400Q^2)\rceil$ to each end for width $d$ ticks. Round the negative lower prefix upwards. Full prefixes fit since $6PQ<2^{63}$.

Nearest rounding of the seventeen kernel coefficients gives a total guard $9Z+\sum|e_k|$ including the sine errors. With curvature bound $K$ and endpoint upper bounds $f,g\le0$ all scaled by $Z^2$, set
\[
 D=987Kd^2+200Q^2(f+g).
\]
Accept if $D\le0$ or $D^2\le(400Q^2)^2fg$. This implies $K(d\pi/Q)^2/2\le(\sqrt{-f}+\sqrt{-g})^2$, the sufficient chord test on every real point of the interval. Each line of coverage.txt gives the two physical table line numbers and all successive endpoints in ticks. The audit checks the partition, including interior folds and cutoff crossings. The inequality tests run in independent.py itself.

## Endpoint and order

Multiplication by $\sin\delta$ erases the endpoint at $\pi$. Appendix A uses continuity there. The second calculation also evaluates a direct upper bound for each pair using $U_k(-1)=(-1)^k(k+1)$ and the CDF trapezoids. Its reported maximum applies only to this endpoint.

For physical table lines 354 and 374, antipodal.py uses alternating rational bounds on $\pi$, sine and cosine, with adjacent integer bounds at scale $10^{20}$ for the tilt denominator. Both CDF arguments lie in the linear branch. In units of $10^{-12}$ the correct value lies in $[-208719031,-208719030]$. Reversing only the weight ratios gives $[1457025832,1457025833]$, violating (10) for that modified expression. Exchanging both complete rows leaves (10) unchanged.
