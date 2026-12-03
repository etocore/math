# Closing the four-moment weak-channel gap
## An explicit positive five-atom countermodel with exact third-moment cancellation

Date: 8 September 2026.

**Status.** Independent written derivation extending the earlier project notes. The construction and finite witness arithmetic have been checked with rational arithmetic, and six general rational-function identities have been checked symbolically. This is not a Lean-checked theorem, a peer-reviewed result, a claim of worldwide novelty, or an application to experimental particle measurements. No existing repository or certificate acceptance rule was changed.

## 1. Precisely the same problem as before

Set

\[
c=\tfrac12,\qquad 0<h\le\tfrac14,\qquad 0\le\kappa\le\tfrac14,
\]

and define the baseline positive matrix-valued measure

\[
\Sigma_0=\tfrac12(1,-\kappa)^T(1,-\kappa)\delta_{c-h}
+\tfrac12(1,\kappa)^T(1,\kappa)\delta_{c+h}.
\]

The fixed observations are its **four** full matrix moments

\[
Y_r=\int x^r\,d\Sigma_0(x),\qquad r=0,1,2,3.
\]

The uncertainty set contains every finite real symmetric positive-semidefinite 2-by-2 matrix-valued measure Sigma on [0,1] satisfying

\[
\|C_r-Y_r\|_2\le\epsilon,\qquad C_r=\int x^r\,d\Sigma(x),\quad r=0,1,2,3.
\]

There is no atom-count restriction and no exclusion of a continuous part. The baseline is compatible, so the set is nonempty. Define the two **closed** bands

\[
J_-=[c-3h/2,c-h/2],\qquad J_+=[c+h/2,c+3h/2].
\]

Let epsilon_4^*(h,kappa) be the supremum of the budgets for which every compatible measure has strictly positive trace weight in both bands. Include 0 in the set before taking the supremum, so epsilon_4^*=0 also denotes the case where the property fails even at zero noise.

This is a baseline-centered support robustness question. It is not minimax estimation of individual masses over arbitrary data, nor a claim of a uniform nonvanishing weight fraction as kappa tends to zero. Error norms remain in the original fixed x-moment coordinates throughout.

## 2. The result

For the complete stated parameter box,

\[
\boxed{\frac{h^2\kappa^2}{16}\le\epsilon_4^*(h,\kappa)
\le256h^2\kappa^2.}
\]

Thus the threshold is comparable to h^2 kappa^2 for kappa>0, including kappa<h. At kappa=0 it is zero. The constants are deliberately loose; no exact optimal constant is asserted.

The lower bound is the earlier quadratic channel witness. The new ingredient is an explicit positive countermodel avoiding BOTH bands and matching every first-channel and cross-channel moment through order 3 exactly. Its only residuals are second-channel diagonal errors of order h^2 kappa^2.

## 3. Lower bound, recalled with its proof

For a band J=[a-d,a+d] and a vector u, let

\[
p_{a,d}(x)=1-(x-a)^2/d^2=\sum_{r=0}^2q_r x^r.
\]

Everywhere on the real line p_{a,d}<=1_J. The scalar measure nu_u=u^T Sigma u is positive, so

\[
\nu_u(J)\ge\sum_{r=0}^2q_r u^T Y_r u
-\|u\|^2\sum_{r=0}^2|q_r|e_r.
\]

For J_+/J_-, choose respectively u_+=(kappa,1)^T and u_-=(kappa,-1)^T, with a=c+/-h and d=h/2. Each direction kills the opposite baseline residue, and the baseline polynomial integral is 2 kappa^2.

Because a is in [1/4,3/4], d<=1/8<a,

\[
\sum|q_r|=\frac{(a+1)^2}{d^2}-1<\frac{49}{4h^2},
\quad \|u\|^2\le\frac{17}{16}.
\]

Consequently,

\[
\nu_{u_\pm}(J_\pm)\ge2\kappa^2-\frac{14\epsilon}{h^2}.
\]

At epsilon<=h^2 kappa^2/16 this is at least (9/8)kappa^2>0 when kappa>0. Since tr Sigma(J)>=nu_u(J)/||u||^2, both trace weights are positive. At kappa=0 the claimed lower threshold is simply zero; no positive-weight conclusion at zero noise is inferred from this witness.

This argument is valid for arbitrary positive matrix measures, including continua. It uses only moment orders 0,1,2.

## 4. A general five-point construction

Temporarily choose any

\[
\frac{3h}{2}<a<b<\frac12.
\]

Use centered coordinates t=x-c. Put

\[
s=h^2,\quad A=a^2,\quad B=b^2,\quad L=A+B-2s,
\quad \tau=\frac{L}{B-A}.
\]

Define positive first-channel pair weights

\[
p=\frac{s(B-s)}{A L},\qquad
q=\frac{s(A-s)}{B L},\qquad
r=1-p-q.
\]

The identities pA+qB=s and A>s imply p+q<=s/A<1, so r>0. Also L>0 and tau>1.

Set the channel slopes

\[
z_a=\frac{\kappa\tau a}{h},\qquad
z_b=\frac{\kappa\tau b}{h}.
\]

The proposed measure is

\[
\begin{aligned}
\Sigma_5={}&\frac p2(1,-z_a)^T(1,-z_a)\delta_{c-a}
+\frac p2(1,z_a)^T(1,z_a)\delta_{c+a}\\
&+r(1,0)^T(1,0)\delta_c\\
&+\frac q2(1,z_b)^T(1,z_b)\delta_{c-b}
+\frac q2(1,-z_b)^T(1,-z_b)\delta_{c+b}.
\end{aligned}
\]

All five residues are PSD rank-one matrices. Negative cross-channel entries do not mean negative spectral weight: each matrix is an explicitly nonnegative multiple of a vector outer product. Every support location lies strictly inside [0,1] and outside both closed bands.

The near pair and the far pair have opposite channel orientations. That is the ingredient absent from the earlier three-state competitor.

## 5. Exact centered-moment calculation

Let M_j denote the centered moments in t=x-c. The baseline has

\[
M_0^0=\begin{pmatrix}1&0\\0&\kappa^2\end{pmatrix},\quad
M_1^0=\begin{pmatrix}0&\kappa h\\\kappa h&0\end{pmatrix},
\]

\[
M_2^0=h^2M_0^0,\qquad M_3^0=h^2M_1^0.
\]

For the proposed measure, symmetry kills odd diagonal and even off-diagonal entries. The remaining equations are

\[
pA+qB=s,
\]

\[
\tau(pA-qB)=s,\qquad
\tau(pA^2-qB^2)=s^2.
\]

They imply exact agreement of the complete first-channel and cross-channel moment sequences through order 3. The weak-channel total mass is kappa^2 tau^2.

Define

\[
D=\kappa^2(\tau^2-1)
=\frac{4\kappa^2(A-s)(B-s)}{(B-A)^2}\ge0.
\]

Direct expansion of the weak-channel second moment gives

\[
\frac{\kappa^2\tau^2}{s}(pA^2+qB^2)-\kappa^2s
=\frac{A+B}{2}D.
\]

Therefore the exact centered differences are

\[
\Delta M_0=D E_{22},\qquad \Delta M_1=0,
\qquad \Delta M_2=\frac{A+B}{2}D E_{22},\qquad \Delta M_3=0.
\]

Here E_22 is the matrix with a single 1 in its bottom-right corner.

## 6. Return to the original measurement coordinates

It would be incorrect to assert the same noise norm after an h-dependent coordinate rescaling. Instead, use the exact binomial identity for the fixed center c=1/2:

\[
C_j=\sum_{i=0}^j\binom ji c^{j-i}M_i.
\]

The RAW moment differences are consequently

\[
\Delta C_0=D E_{22},\qquad
\Delta C_1=cD E_{22},
\]

\[
\Delta C_2=\left(c^2+\frac{A+B}{2}\right)D E_{22},
\qquad
\Delta C_3=\left(c^3+\frac{3c(A+B)}2\right)D E_{22}.
\]

Because A,B<1/4 and c=1/2, all four scalar multipliers lie in [0,1], with the first exactly 1. Thus

\[
\boxed{\max_{0\le j\le3}\|C_j(\Sigma_5)-Y_j\|_2=D.}
\]

This is an exact distance, not just a row-sum estimate. It is proportional to kappa^2 and contains no h^3 kappa term.

## 7. A uniform choice and explicit constant

Choose

\[
a=\frac85h,\qquad b=\frac{12}{25}.
\]

For every 0<h<=1/4, a<=2/5<12/25<1/2 and a>3h/2. The far points are 1/50 and 49/50, so the construction does not need an atom at inverse-mass coordinate zero.

With alpha=8/5 and s=h^2,

\[
\frac{D}{h^2\kappa^2}
=\frac{4(\alpha^2-1)(b^2-s)}{(b^2-\alpha^2s)^2}.
\]

For kappa>0 this ratio increases on 0<s<=1/16. One elementary way to check monotonicity is to write it as

\[
4(\alpha^2-1)\left[
\frac1{b^2-\alpha^2s}
+\frac{(\alpha^2-1)s}{(b^2-\alpha^2s)^2}\right].
\]

Both positive summands increase. At s=1/16 the ratio equals

\[
\frac{1637025}{7744}<256.
\]

Hence D<=256 h^2 kappa^2 throughout the parameter box. The explicit positive measure avoids both bands and is compatible at epsilon=D; it remains compatible for larger budgets. This proves the upper bound in Section 2.

At kappa=0, D=0 and the two different measures agree in all four observed matrices exactly. Therefore no nonnegative noise budget forces the bands at kappa=0, and epsilon_4^*=0 under the stated convention.

## 8. How the construction was obtained, rather than guessed

Assume symmetric near and far pairs with first-channel total weights p,q, channel slopes z_a,z_b, and first-channel variance pA+qB=s. Exact cross moments of orders 1 and 3 require

\[
pa z_a=\kappa h\frac{B-s}{B-A},\qquad
qb z_b=-\kappa h\frac{A-s}{B-A}.
\]

The weak-channel total weight, after PSD rank-one completion, is p z_a^2+q z_b^2. Cauchy-Schwarz gives

\[
(|pa z_a|+|qb z_b|)^2
\le(pA+qB)(p z_a^2+q z_b^2).
\]

Thus it is at least kappa^2 tau^2. Equality is achieved with z_a/a=-z_b/b=kappa tau/h, yielding the displayed p and q.

This is a constrained Gram/Schur-complement completion combined with exact moment cancellation. It minimizes the required weak-channel zeroth moment within this fixed symmetric geometry and exact cross-moment constraints. It is NOT asserted to solve the global countermodel optimization over all support geometries.

The old finite-Weil Hermite and Schur mechanisms motivated these constraints. Its raw Smith exponents do not, by themselves, imply this support threshold. Positivity and the change in allowable state count are handled explicitly here.

## 9. Why far support matters

As h tends to zero with a=alpha h and b fixed,

\[
q=O(h^4),\qquad qz_b^2=O(\kappa^2h^2).
\]

Thus the far pair has total trace weight O(h^4+kappa^2 h^2). These small positive tails can cancel the third cross-moment mismatch while costing only O(h^2 kappa^2) in the observed weak-channel diagonal moments.

The previous three-state countermodel was restricted to distances O(h) from the center. That restriction was not part of the allowed model class. Its h^3 kappa mismatch was therefore a property of that particular competitor, not a proved information-theoretic obstruction.

The present theorem allows support anywhere in [0,1]. It does not establish the same threshold if all possible competitors must be confined to an O(h) neighborhood, or if an independent bound forbids the far spectral weight. Those would be different model classes.

## 10. One additional scalar coefficient changes the result

The existing FIVE_MOMENT_NOTE.md establishes, with its separate quartic Hermite minorant and three-state countermodel,

\[
\frac{h^2(h^2+\kappa^2)}{72}
\le\epsilon_5^*(h,\kappa)\le9h^2(h^2+\kappa^2).
\]

That is prior project work, not a result first derived in this note. It adds C_4 as an independently measured matrix.

In fact its proof needs only the extra scalar (C_4)_11, in addition to the four complete matrices already observed. The quartic scalar witness uses only the first-channel moments, and the channel witness uses orders 0,1,2. The old full-five-moment countermodel also satisfies this weaker observation contract. Therefore the same lower/upper bounds hold for four full matrices plus (C_4)_11, with absolute error <=epsilon on this extra scalar.

For the new five-state competitor, the fourth first-channel difference is exactly

\[
\Delta(C_4)_{11}
=\frac{2s(A-s)(B-s)}{A+B-2s}
\asymp h^4.
\]

Lower first-channel differences vanish, so this is the same in raw and centered coordinates. This explains how the additional scalar can detect the ambiguity even when kappa vanishes.

Comparison, always for the stated baseline-centered unknown-order support question:

| Measurements | Robustness scale |
|---|---|
| Four complete matrix moments | h^2 kappa^2 |
| Those four matrices plus the scalar (C_4)_11 | h^2(h^2+kappa^2) |

This is not a statement of equal experimental costs. In an EFT application a higher expansion coefficient can be much harder to determine; that requires a justified measurement and theory-error model.

## 11. Exact example and independent finite checker

Take h=1/100 and kappa=1/1000000. The baseline locations are 49/100 and 51/100. The target bands are [97/200,99/200] and [101/200,103/200]. The five-state countermodel has locations

\[
\frac1{50},\quad\frac{121}{250},\quad\frac12,\quad\frac{129}{250},\quad\frac{49}{50}.
\]

None is in either band. Its exact maximum four-moment error is

\[
D=\frac{89817}{33103912960000000000}
\approx2.7131837891\times10^{-15}.
\]

The approximate display is not used in checking. `weak_channel.json` contains rational observations, four error budgets, the target bands, and all five rational residue matrices.

The independent finite verifier receives no h or kappa. It checks support, PSD of each residue, avoidance of both closed bands, recomputes all four raw moments, and verifies ||E||_2<=epsilon using the exact 2-by-2 PSD tests for epsilon I +/- E. It does not trust the closed-form residual formula or a floating eigensolver.

At the smaller budget h^2 kappa^2/16=1/160000000000000000, the quadratic lower certificates instead force positive projected weight in both bands. The theorem brackets a threshold; it does not identify every intermediate budget.

## 12. Verification record and limits

Executed:

- `python -S -m unittest -v`: 13 methods passed, including 500 exact-rational noisy controls with varying atom counts.
- The countermodel grid includes zero channel, both h/kappa orderings, very small rational parameters, boundary h=1/4, and 42 parameter pairs.
- Forged or understated budgets, an atom on a closed-band endpoint, indefinite/asymmetric residues, floating rational inputs, and changed observations are rejected.
- `python symbolic_checks.py`: six general rational-function identities simplify exactly to zero; SymPy is optional and is not a verifier dependency.
- Four JSON examples were produced and independently accepted, including an exactly indistinguishable zero-channel example.

The universal theorem follows from the displayed proof, not from a finite grid or randomized controls. Python runtime, its rational arithmetic implementation, and file IO are not formally verified by these tests. No Lean theorem or GitHub CI result is claimed for this addition.

## 13. Prior work and novelty boundary

The source project artifacts are `spectral_assumption_frontier/RESEARCH_NOTE.md` and `finite_weil_reuse_audit/FIVE_MOMENT_NOTE.md`. The finite-Weil files `paper/two-node-collision-normal-form.md`, `paper/exact-two-node-collision-constants.md`, and `paper/frame-schur-proof.md` motivate cancellation and Gram elimination but do not contain this five-state construction or prove this support threshold.

Relevant external primary sources inspected on 8 September 2026 include:

- Batenkov and Yomdin, *Geometry and Singularities of the Prony mapping*, arXiv:1301.1336, https://arxiv.org/abs/1301.1336.
- Wan and Zhou, *Matrix moment approach to positivity bounds and UV reconstruction from IR*, JHEP 02 (2025) 168, https://arxiv.org/html/2411.11964v1.
- Mutzel and Tilloy, *Certified spectral functions from lattice Monte Carlo data*, arXiv:2606.09791, https://arxiv.org/html/2606.09791v1. In particular this already treats positive spectral functional/interval bounds using convex duality; generic spectral-band certification is not a novelty claim available here.

This inspection does not establish absence of our exact specialization from the literature. The candidate contribution is a sharp joint channel/collision/observation-order comparison for the explicitly stated robust support problem, including constructive positive countermodels. It is not invention of moment duality, Schur complements, Hermite interpolation, matrix moments, or a new fundamental physical law.
