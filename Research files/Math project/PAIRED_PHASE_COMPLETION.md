# Which extra paired seesaw coefficient repairs phase cancellation?

Research derivation for review, 9 September 2026.
Parent: Spectral Witness PR #7, `7bb9f47a3c24b6563dcaa84194d347ccb24e58f9`.

## Status

This addition answers the specific next question in the cross-paper research
memorandum. It does NOT complete the general inverse-EFT problem.

1. Adding A0 does not necessarily restore positive-noise band identification when
   arbitrarily large masses and aggregate Yukawa norms are allowed. A finite,
   explicit high-mass construction proves this limitation.
2. Adding the independent A2 instead supplies a positive mixed residual. For a
   two-location, one-active-flavor baseline it yields a band guarantee uniform
   over ALL baseline phases, not merely arbitrary competitor phases.
3. The resulting phase-uniform WORST-CASE precision has h^4 scaling. We do not
   prove matching upper constants or rates for every fixed phase configuration.

These are written mathematical arguments in the stated tree-source moment class,
with exact arithmetic tests. Not Lean-formalized, independently refereed, a
worldwide novelty determination, a loop calculation, or an experimental result.
Lu's paired moments, mixed Nambu positivity and exact finite-rank mechanisms are
prior work. The exact zero-noise argument below is a specialization of those
mechanisms, not a claim to have invented Gram-rank reconstruction.

## 1. Fixed units, observation model and baseline boundary

Choose a fixed reference mass Mref. Write dimensionless variables and coefficients

    x_i=(Mref/M_i)^2 in (0,1], r_i=|y_i|^2 x_i, |p_i|=1,
    B_n=Mref^(2n+2) B_n^physical = sum_i r_i x_i^n,
    A_n=Mref^(2n+1) A_n^physical = sum_i r_i p_i x_i^(n-1/2).

The phase p_i is the phase of y_i^2, not of y_i. B_n is real and nonnegative;
A_n is complex. r_i denotes normal spectral weight, not probability.

The admissible mathematical class includes every finite positive measure on
(0,1] times the unit phase circle with the required finite integrals. This covers
arbitrary finite numbers of sterile states, arbitrary phases and arbitrary
degenerate multiplicities, plus measure limits. The finite constructions can be
realized by choosing |y_i|^2=r_i/x_i and half the argument of p_i as a Yukawa phase.
No all-loop or nonperturbative realization of arbitrary continuum limits follows.

The new baseline consists of TWO nonzero phase-pure contributions at DISTINCT
a,b. It may have ANY relative phase. It is not a theorem uniform over baselines
with arbitrary internal phase cancellation at each mass. Competitors, however,
are unrestricted in phase and multiplicity.

Normal-coefficient errors are absolute values. Anomalous-coefficient errors are
COMPLEX MODULI in the fixed units above. Deriving both from experimental data or
loop-corrected EFT matching remains outside this calculation.

## 2. Why A0 can fail to close the ambiguity

Suppose a baseline and a band-avoiding finite alternative already agree on
B0,...,BN and A1,...,AP. Let d be the difference between their finite A0 values.

At a new location x=delta^2, a state of phase d/|d| and normal weight |d| delta
has contributions

    Delta A0=d,
    Delta B_n=|d| delta^(2n+1),
    Delta A_n=d delta^(2n), n>=1.                            (1)

Hence it corrects A0 EXACTLY, while the differences in every finite prefix of
the other coefficients tend to zero with delta. Choose delta below the lower
edge of every target band. The alternative still avoids all bands.

For exact rational computation of a complex d, split its real and imaginary
parts between two states at the same location, with phases +/-1 and +/-i.
Their total weight is (|Re d|+|Im d|)delta. Put C=|Re d|+|Im d| and choose

    delta=min(root_cap, epsilon/(2C)), 0<root_cap<=1.         (2)

For every epsilon>0, all normal-prefix errors and all A_n errors for n>=1 are
then <=epsilon/2, and A0 matches exactly. The construction is finite for each
positive epsilon; no state is literally placed at infinite mass.

**Consequence.** Whenever an exact old-data empty-band alternative exists, adding
A0 cannot by itself give a strictly positive robustness threshold in this
unrestricted class. This is an approximation/closure statement. It need not imply
that an enlarged exact-data problem has an empty-band solution at epsilon=0.

### 2.1 A fully rational example, not a floating-point fit

Use five rational positive square roots

    s_j = 7/10+(j-2)/100, j=0,...,4, x_j=s_j^2.

Let c_j=1/prod_(ell!=j)(x_j-x_ell), Z=sum_(j even)c_j,
and r_j=|c_j|/Z. The signed measure sum c_j delta_(x_j) annihilates every
polynomial of degree <=3, by the leading-coefficient formula for interpolation.
Thus odd and even parts, normalized by Z, have exactly equal B0,...,B3.

The locations and weights are

| j | x_j | r_j |
|---|---|---|
| 0 | 289/625 | 6721/51520 |
| 1 | 4761/10000 | 143/280 |
| 2 | 49/100 | 19591/26128 |
| 3 | 5041/10000 | 137/280 |
| 4 | 324/625 | 19043/159040 |

Use j=1,3 as the two-state baseline. Its phases are

    p_- = (1-t^2-2it)/(1+t^2),
    p_+ = (1-t^2+2it)/(1+t^2), t=1/2500.

Their relative squared-Yukawa phase is 4 arctan(t), about 0.0016 radians. Define
S3=sum_(j even)r_j s_j and z=A1_baseline/S3. Exact rational arithmetic gives
|z|<1. At each even location, realize z as a convex combination of two unit
phases. An explicit rational construction is:

    dx=Re z-1, dy=Im z,
    T=-2dx/(dx^2+dy^2), w=1/T,
    p=1+T(dx+i dy), z=(1-w)*1+w*p.                           (3)

For z!=1 in the unit disk, T>=1, 0<w<=1 and |p|=1. The case z=1 is immediate.
This gives <=6 genuine sterile columns at the three even locations, matching
B0,...,B3 and A1 EXACTLY.

The two closed target bands, with half-width (b-a)/4, are

    [0.4691,0.4831], [0.4971,0.5111].

All even locations avoid both. Equations (1)-(2) add at most two states at a
fourth, much smaller x, match A0 exactly and approximate the rest to arbitrary
positive precision. The executable demonstrates epsilon=10^-12 and 10^-24.

This example has unequal weights and center 0.4901. It is an explicit information
obstruction, not an invocation of the centered equal-weight theorem below.

### 2.2 Essential physical qualification: the coupling budget

This construction is NOT uniform in aggregate Yukawa strength. For the single-
phase tail, sum |y|^2=|d|/delta diverges as delta->0. Even if individual columns
are split to keep each coupling small, a uniform aggregate bound is not preserved.

If a physical assumption supplies sum |y_i|^2<=Y for the added sector, then
Cauchy-Schwarz gives

    |Delta A0|^2 <= Y Delta B0.                             (4)

That blocks arbitrary A0 correction with vanishing normal weight. A fixed upper
mass bound also blocks the delta->0 route. Such restrictions can make A0 useful.
The result is not that the Weinberg operator is useless; it is that omitted
mass/coupling restrictions cannot be silently assumed. Earlier minimal-multiplicity
reconstruction from dimension-five/six information concerns a different class.

## 3. A2 completes a nonnegative residual without common phases

The useful observation set is

    B0, B1, B2, A1, A2.                                     (5)

B3 may also be supplied but is NOT needed. A1,A2 are complex, so this is seven
real numbers, not five real measurements. A0 is not required.

For the two baseline atoms at a<b, define

    w_- = sqrt(a)p_-, w_+ = sqrt(b)p_+,
    sigma=(b-a)/(w_+-w_-), tau=sigma*w_- -a.                 (6)

The denominator cannot vanish since |w_-|!=|w_+|. By construction,

    a+tau=sigma*w_-, b+tau=sigma*w_+.

Taking squared moduli at the two roots proves the exact quadratic identity

    |x+tau|^2-|sigma|^2 x = (x-a)(x-b).                     (7)

In particular,

    |tau|^2=ab, 2 Re tau-|sigma|^2=-(a+b).                  (8)

For EVERY admissible competing measure, define

    E = integral |x+tau-sigma*p*sqrt(x)|^2 dmu(x,p) >=0.    (9)

It is evaluated from (5):

    E = B2+(2 Re tau+|sigma|^2)B1+|tau|^2 B0
          -2 Re[sigma A2+sigma conjugate(tau) A1].          (10)

The coefficients sigma,tau are a PROPOSAL. The finite checker takes them and the
proposed endpoints as inputs, verifies (8), and evaluates (10) from observations.
It does not receive the true states, a phase-alignment hypothesis or a state count.

### 3.1 Exact data: support, not just a nonzero phase defect

At the baseline E=0. Exact agreement on (5) forces E=0 for every competitor.
A nonnegative integrand of zero integral vanishes almost everywhere. Then
x+tau=sigma*p*sqrt(x); taking moduli and applying (7) gives

    (x-a)(x-b)=0.

All positive normal support is at a or b. B0 and B1 fix the aggregate normal
weights at those two locations. This does not determine the number of identical
columns realizing a residue.

This differs from D1=B0 B1-|A1|^2, which can be positive at just one mass because
of phases. E combines independent A1 and A2 and enforces a mass polynomial.

In Lu's Nambu framework, the relevant 3-by-3 principal submatrix is

    H = [[B1,A1,A2],
         [conjugate(A1),B0,B1],
         [conjugate(A2),B1,B2]]
      = integral (p sqrt(x),1,x)(p sqrt(x),1,x)^dagger dmu.

It is a principal submatrix of the r=1 mixed Hankel matrix. The residual (9) is
its quadratic form. This identifies exactly which known Gram mechanism we use.
We are not claiming that zero-noise rank-nullspace arguments are new.

## 4. A universal finite-noise certificate

Let |sigma|<=sbar and |tau|<=tbar be verified scalar bounds, and put

    K=(1+sbar+tbar)^2.
    P(x)=(x-a)(x-b).

For 0<=x<=1, the reverse triangle inequality and (7) imply

    P(x)^2
      <= (|x+tau|+|sigma|sqrt(x))^2
            |x+tau-sigma*p*sqrt(x)|^2
      <= K |x+tau-sigma*p*sqrt(x)|^2.                       (11)

Thus integral P^2 dmu <= K E. This argument holds for every unit phase, every
multiplicity and the stated positive measure limits.

Let Ehat be (10) evaluated on observations. With independent DECLARED norm
bounds eB0,eB1,eB2,eA1,eA2, an upper bound on the true E is

    Eupper=Ehat+|tau|^2 eB0+|2 Re tau+|sigma|^2|eB1+eB2
                 +2 sbar(tbar eA1+eA2).                   (12)

A negative Eupper indicates incompatibility with the positive residual and is
reported, not clipped into an apparently successful bound.

Let d=(b-a)/4 be each target half-width. For the left target use

    L_a(x)=(x-b)/(a-b),
    q_a(x)=[1-(x-a)^2/d^2] L_a(x)^2.

Globally q_a<= (25/16) 1_[a-d,a+d]. Also

    q_a = L_a^2 - P^2/[d^2(a-b)^2].                         (13)

The right target is analogous. Let Ghat_a be the observed quadratic functional
(B2-2bB1+b^2B0)/(a-b)^2, and eg_a its coefficientwise error bound. Then

    mu([a-d,a+d]) >= (16/25) *
       [Ghat_a-eg_a-K Eupper/(d^2(a-b)^2)].                 (14)

This is a finite-data certificate for ARBITRARY input observations satisfying
the model/error contract, not only the baseline used for the next rate theorem.
It proves an absolute normal weight. Negative bounds are inconclusive.

No missing moments, numerical rank decision, fitted phases, or PSD clipping are
trusted. The global inequalities, not a sampled grid, justify the support bound.

## 5. Phase-uniform lower rate and a matching WORST-CASE obstruction

Fix a=1/2-h, b=1/2+h, 0<h<=1/8, with normal baseline weights 1/2 at each point.
Let both baseline unit phases be arbitrary. Each of the five quantities (5) has
error <=epsilon; for A1,A2 use complex modulus. The competitors are unrestricted
as in Section 1.

**Theorem.** If epsilon<=h^4/320, every compatible spectrum satisfies

    mu(J_a)>=4/25, mu(J_b)>=4/25.                           (15)

The constant is conservative and independent of BOTH baseline phases.

Proof: reverse triangle inequality in (6) gives

    |sigma| <= (b-a)/(sqrt(b)-sqrt(a))=sqrt(a)+sqrt(b)<=sqrt(2)<3/2,
    |tau|=sqrt(ab)<=1/2.

Consequently K<=9. From (8), 2 Re tau+|sigma|^2=2|sigma|^2-1 has absolute value
<=3. The raw coefficient error cost in E is at most

    N<=1/4+3+1+2(3/2)(1+1/2)=35/4.

For a competitor epsilon-close to the BASELINE observations, E<=N epsilon,
since E_baseline=0. Each Lagrange-square functional differs from its baseline
value 1/2 by at most epsilon/h^2. Here d^2(a-b)^2=h^4. Thus (13) integrates to

    integral q >= 1/2-epsilon/h^2-(315/4)epsilon/h^4
                >= 1/2-80epsilon/h^4,

where h<=1 suffices in the last step. At epsilon<=h^4/320 the expression is
>=1/4; division by 25/16 proves (15).

The theorem is baseline-centered. For a separately perturbed observed center,
use the measured-score formula (12)-(14); one must not silently replace its
error sum by the baseline-centered epsilon.

**Worst-case upper bound.** At COMMON baseline phase choose the standard
three-location alternative with weights 1/8,3/4,1/8 at c-2h,c,c+2h and the same
phase. It matches B0,...,B3 exactly and avoids both bands. Its A1 and A2 errors
are the fourth finite differences of sqrt(x) and x^(3/2), divided by eight.
On [1/4,3/4],

    |(sqrt x)^(4)|<=120,
    |(x^(3/2))^(4)|<=18.

Hence |Delta A1|<=15h^4 and |Delta A2|<=9h^4/4. It is a compatible empty-band
spectrum at epsilon=15h^4. Finite tree-source Yukawa realizations exist.

Writing epsilon*(h,p_-,p_+) for the threshold for the data (5), we have

    epsilon*(h,p_-,p_+) >= h^4/320 for EVERY phase pair,
    h^4/320 <= inf_(phase pair)epsilon*(h,p_-,p_+) <=15h^4.  (16)

This is a PHASE-UNIFORM WORST-CASE h^4 law. It is not a matching h^4 upper rate
for each fixed noncoherent phase pair. Some phases may be easier; that question
remains open here. Nor is it a general growing-state-count law.

## 6. Reproducible noisy comparison

The rational baseline and exact old-data alternative are those in Section 2.1.
At tolerance 10^-12, an A0 correction at a fourth, extremely heavy location
still leaves both bands empty. It also works at tolerance 10^-24. This does not
respect a fixed total-Yukawa cap; the report exposes the growing norm.

For the A2-enabled experiment, supply B0,B1,B2,A1,A2 with nonzero rational
perturbations in EVERY supplied coefficient and valid error budgets 10^-12.
The universal formula (14) gives approximately

    left normal weight >=0.32610007948232494,
    right normal weight >=0.31238579380209863.

The exact rational lower bounds, all observed data, the proposed sigma/tau,
and all alternative states are stored in JSON. Decimal display is not acceptance.
These are absolute weights with baseline B0=1, not confidence percentages or
an experimentally determined sterile mass. The example uses center 0.4901 and
unequal weights, so it invokes (14), not the symmetric constants in (15).

## 7. Validation and physical implications

The new test module has 24 test methods, including 240 noisy arbitrary-phase
controls with 1-12 states, a direct sum-of-squares comparison, rational square
and phase construction, phase-uniform constant checks, both A0 escape budgets,
and rejection of missing A2, forged identities, understated bounds and inexact
numerical inputs. Universal inequalities are the proof; tests supplement it.

Separate SymPy checks reduce both identities in (8) to zero for arbitrary real
square roots and independently parameterized rational-circle phases. Wolfram
was attempted but its context connection failed and evaluator returned HTTP 502.
No Wolfram check or new Lean proof is claimed.

The meaningful new within-project comparison is:

    A0: an unbounded x^(-1/2) kernel, susceptible to an arbitrarily-heavy tail
        without an aggregate coupling bound;
    A2: completes a B/A mixed squared residual with bounded kernels,
        allowing a phase-uniform certificate for this two-location baseline.

A1 and A2 are source-kernel coefficients at nominal dimensions seven and nine,
while B0,B1,B2 are at six, eight and ten. These labels are not a derivation of
a measured collider observable, a reduced operator-basis matching, or a loop-
stable relation. No change to the existing certificate-core schema/Lean claims.

This advance removes the prior need for aligned BASELINE phases in this
particular one-flavor two-location problem. It does not resolve general flavor
geometry, arbitrary baseline cancellation at degenerate masses, real data,
loop corrections, or the sharp threshold as a function of each individual phase.

## Sources and provenance

- J. Lu, arXiv:2609.00888v1, paired moment definitions, Theorem 2 and equations
  (37)-(44), plus finite-rank reconstruction in Sections V-VI. The 3-by-3 Gram
  matrix above is a principal submatrix of that existing mixed construction.
  https://arxiv.org/html/2609.00888v1
- Spectral Witness `PHASE_ROBUST_SUPPORT.md` at parent 7bb9f47: its old h^4
  result assumes common BASELINE phase and uses B0,...,B3,A1.
- Cross-paper research memorandum, 9 September 2026: the finite dephasing
  ambiguity, arbitrary-multiplicity aggregate realization, and the proposal
  to compare adding A0 versus A2. That memorandum was exploratory, not a
  repository theorem or external peer review.
- E. Fernandez-Martinez et al., arXiv:2209.04461 / JHEP 03 (2023) 057,
  physical motivation for phase cancellation. Our tail construction is a
  separate algebraic argument, not an all-loop symmetry-protected model.
  https://arxiv.org/abs/2209.04461

Worldwide originality of (14)-(16) and this observation-contract comparison
has not been established. An independent specialist review is still needed.
