# Three different nonlinear edge laws: global star–triangle rigidity

November 25, 2026. For three even C^4 functions F_i on R, F_i(0)=0 and F_i''>0 everywhere, write E(x)=min_z Σ_i F_i(x_i−z). If E is any sum of functions of pairwise voltage differences, then either all F_i are quadratic, or there are A,B>0 and angles 0<α_i<π/2 with Σα_i=π such that
```
F_i'(v) = A arctan(tan(α_i) tanh(Bv)).
G_ij'(v) = A arctan(cot(α_k) tanh(Bv)), k the remaining index.
```
Here G_ij(0)=0, and E=Σ_{i<j}G_ij(x_i−x_j). These nonlinear examples are the known classical Faddeev–Volkov family, not a novelty claim. This derivation supplies a necessity argument under the stated assumptions, without an integrability hypothesis. A potential loophole, the physically unreachable part of a saturated branch's current range, disappears for a globally reducible smooth even star.

## Derivation in current coordinates

Let U_i=(F_i')^(-1) on (−L_i,L_i), H_i=F_i''∘U_i, a_i=H_i(0)>0, S=Σa_i, b_i=S−a_i. The eliminated Hessian obeys E_ij=−H_i H_j/ΣH, with currents s_i whose sum is zero. A pairwise response must have E_ij depending only on x_i−x_j (take mixed rectangular differences even if candidate summands are not smooth). Differentiating H_iH_j/ΣH along fixed U_i(s_i)−U_j(s_j) gives the necessary identity
```
Σ_i H_i'(s_i)[H_j(s_j)+H_k(s_k)]=0.
```
It is also sufficient: the fixed-difference set is connected since the sum of two currents is strictly increasing in their common voltage shift. Thus mixed entries depend only on pair differences; integrating and using translation invariance, evenness and the origin normalization gives exact equality of energies.

At currents (s,−s,0), evenness integrates the identity to b_i(H_i(s)−a_i)=b_j(H_j(s)−a_j) on every pairwise overlap. Denote the common function there by φ, and set C_ij=1/(b_i b_j), C=Σ_{i<j}C_ij. Locally all three curvature charts share φ, and the identity becomes
```
Σ_i φ_i' + Σ_(i<j) C_ij(φ_i'φ_j+φ_iφ_j')=0,
φ_i=φ(s_i).
```
If two a_i differ, exchange their currents s,t and subtract. The unequal coefficients leave (φ'(s)−φ'(t))φ(u)+(φ(s)−φ(t))φ'(u)=0 with u=−s−t. Differentiating at t=0 gives φ'^2−φφ''=Dφ where D=φ''(0). Differentiating the unexchanged identity at currents (s,−s−u,u), u=0, gives
```
(1+C_ij φ)φ'' = C_ij φ'^2 + D[1+(C_ik+C_jk)φ].
```
Combining gives φ''=D(1+Cφ) locally. If all the a_i agree, their locally identical H_i instead obey the previous note's doubling equation, giving the same three local forms for 1+Cφ: constant 1, cosine, or hyperbolic cosine.

## Why the local classification is global

Order L_1≤L_2≤L_3. Use the displayed nonlinear ODE on the overlap (−L_2,L_2) of the two largest domains; the third current only moves infinitesimally around zero, so it does not restrict this overlap. Its denominator 1+C_ij φ>0 since φ>−a_i b_i and a_i<b_j for distinct i,j. Uniqueness extends the local explicit solution throughout the overlap. The largest chart then satisfies a first-order linear ODE for H_3 from the original identity, holding one known current locally fixed and letting the other balance. Its leading coefficient is a sum of two strictly positive curvatures. This continues the same solution through all reachable |s_3|<min(L_3,L_1+L_2); use overlapping local fixed-current charts.

Since U_i'=1/H_i must integrate to infinity at its positive endpoint, the increasing cosh branch fails already for the smallest domain, and the constant branch forces unlimited domains and quadratic costs. In the cosine branch H_i=a_i+d_i(cos(cs)−1) with c>0 and d_i=1/(C b_i)=b_j b_k/(2S). Let κ=sqrt(S/(a_1 a_2 a_3)), q_i=κa_i. The first positive zero is 2arctan(q_i)/c. Because q_1q_2q_3=q_1+q_2+q_3, the positive angles arctan q_i sum to π; the three first-zero endpoints satisfy strict triangle inequalities. The smaller charts must end at their first zeros, so the largest chart reaches its first zero before the other two's sum. It too must end there: no unreachable tails.

Integrating 1/H_i gives U_i(s)=(2κ/c) artanh(tan(cs/2)/q_i), yielding A=2/c, B=c/(2κ), α_i=arctan q_i. The sine addition identity verifies the invariant for the cosine branch, with factor 1−C(1/C)=0. The complementary triangle parameters follow from the classical identity below. Quadratic weights are G_ij''=a_i a_j/S.

[Classical star–triangle action, Eqs. 41–45](https://arxiv.org/pdf/hep-th/0703041) and [the Faddeev–Volkov variational formula, Eq. 4.67](https://arxiv.org/pdf/1602.07076) establish the same existence family. No priority claim for the necessity proof. Numerical checks across 12,000 heterogeneous triplets (36,000 current comparisons plus saturation angles, max discrepancy <9e−12) supplement, but do not replace, the proof.
