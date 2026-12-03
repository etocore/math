# A finite-frequency guard against the collision blind spot

November 25, 2026. Same centered two-versus-two chord and calibrated linear phase nuisance as in the preceding note. Let x be frequency in units of bandwidth and t=hΩ/2. Write E(t)=min_λ Eν[(sin³(tx)−λx)²]; the unnormalized Fourier chord information is 4E(t). We intentionally use the raw rather than t^(-6)-normalized quantity at large t.

## Construction and exact guarantees

Put equal masses on each ± pair, using absolute radii and total masses
```
x = (1/3, 2/3, 1, sqrt(2)/3)
p = (3/8, 1/4, 1/8, 1/4).
```
These have E[x²]=1/3, the same RMS as uniform. There is no exact blind spot for t>0. For all t≥1, E(t)≥(3/(20t))^6/800. This exponent is sharp for this specific design: infinitely many t give E(t)=O(t^(-6)). At small t, E(t)/t^6 tends to 353/8748, which is 1.7654 times the uniform limit 4/175 (versus 2.4306 times for the nonrobust local optimum).

**Proof.** Set y=t/3, S=sin y, c=cos y, w_i=p_i x_i², r=∑w_i=1/3 and g_i=sin³(tx_i)/x_i. The exact weighted variance identity is
```
E(t) = (1/r) sum_(i<j) w_i w_j (g_i−g_j)².
```
The first three g_i are 3 S³ times (1, 4c³, (4c²−1)³/3). The last two multipliers cannot both be within 1/4 of 1: if |4c³−1|<1/4, then 0<c<7/10, 4c²−1<1, and (4c²−1)³/3<1/3. Because the pairwise coefficients with the first radius are at least 1/144, sqrt(E)≥|S|³/16. For the last radius, g_4=3 sin³(sqrt(2)y)/sqrt(2); its difference from g_1 is at most 12 sqrt(E). Hence |sin(sqrt(2)y)|³≤20 sqrt(2) sqrt(E). Writing M=max(|sin y|,|sin(sqrt(2)y)|), we obtain
```
M^6/800 ≤ E(t) ≤ 729 M^6 .
```
The upper bound follows from λ=0 and |sin(ky)|≤k|sin y|. This equivalence explains why the first three harmonics are useful: they convert a *nonzero nuisance mimic* into a simultaneous near-zero problem, to which irrational-frequency arithmetic applies. Irrationality immediately excludes exact simultaneous zeros for y>0.

For a quantitative lower bound take k,l nearest to y/π,sqrt(2)y/π and D=max(|y−πk|,|sqrt(2)y−πl|). Then M≥2D/π. If (k,l)≠(0,0), the norm |2k²−l²|≥1 gives |sqrt(2)k−l|≥1/(sqrt(2)|k|+|l|). As y≥1/3, the denominator is ≤5y, while |sqrt(2)k−l|≤(sqrt(2)+1)D/π. Thus M≥1/(20y). If k=l=0 then M≥2y/π≥1/(20y) directly. This proves the uniform lower bound. Conversely take Pell pairs p,q from (p+q sqrt(2))=(1+sqrt(2))^n and y=πq. The first three signals vanish and the fourth has phase distance π/(p+sqrt(2)q) from an integer multiple of π. The exact residual is (5/24) sin^6(π/(p+sqrt(2)q)), so t^6 E(t) tends along this sequence to (5/24)(3π²/(2sqrt(2)))^6. The small-t result follows by the Taylor expansion and the exact moments m_4=31/162, m_6=73/486: m_6−m_4²/r=353/8748.

## Scope and prior

An arbitrary finite array still has arbitrarily small responses: anchor one frequency at a sine zero and apply simultaneous Dirichlet approximation to the others. In contrast a continuous uniform scan tends to 5/16. Any all-rational design has exact periodic zeros. [Pensky–Sapatinas §2 and §4](https://arxiv.org/html/1102.2298) already uses badly approximable parameters in boxcar deconvolution; the extra solution here is a harmonic triple that converts low profiled information into actual simultaneous near-zeros. No claim of priority outside this model.
