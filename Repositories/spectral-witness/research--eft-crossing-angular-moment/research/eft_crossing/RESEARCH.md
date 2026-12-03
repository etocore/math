# Scalar EFT matching and an angular-information theorem

Research draft, 8 September 2026. Independent written derivation for review.
No Lean formalization, independent peer review, established novelty, CERN
measurement, loop error bound, or nonperturbative UV-completion claim. No change
to the existing version-1 checker, schema, or theorem assumptions.

## 1. A physical matching calculation, not a relabeling of Wilson coefficients

We specify a local scalar theory, include its crossed diagram and contact term,
and derive its moment map. The application is a controlled tree-level scalar
benchmark, NOT CMS W-gamma or SMEFT matching.

Use real light fields chi, phi_1, phi_2 of common positive mass m_l, real heavy
fields S_j with M_j>2m_l, and canonical kinetic terms. Let phi=(phi_1,phi_2)^T,
let g_j be real vectors, and set

    Delta_j=M_j^2-2m_l^2 > 0,
    K=K0+sum_j g_j g_j^T/Delta_j,  K0>=0.

Take the potential

    V=(m_l^2/2)(chi^2+phi^T phi)+(1/2)sum_j M_j^2 S_j^2
       +sum_j S_j chi(g_j^T phi)+(1/2)chi^2 phi^T K phi.

All interactions have dimension at most four in four dimensions. Exactly,

    V=(m_l^2/2)(chi^2+phi^T phi)
       +(1/2)sum_j M_j^2[S_j+chi(g_j^T phi)/M_j^2]^2
       +(1/2)chi^2 phi^T[K0+sum_j g_j g_j^T
                              (1/Delta_j-1/M_j^2)]phi.

Every term is nonnegative. The classical potential is bounded below, with a
unique zero at the origin when m_l>0. This is not a statement about the quantum
effective potential at all scales; renormalization can require extra counterterms.

## 2. The full tree amplitude for chi phi_a -> chi phi_b

Let s+t+u=4m_l^2 and nu=(s-u)/2=s-2m_l^2+t/2. The process has s-channel and
u-channel heavy exchange and a contact vertex -2K. It has no heavy t-channel
exchange because the required chi-chi-S and phi-phi-S vertices are absent.

    A_ab(s,t)=sum_j g_ja g_jb[1/(M_j^2-s)+1/(M_j^2-u)]-2K_ab,

so

    A(nu,t)=-2K0+sum_j g_j g_j^T
      [1/(Delta_j+t/2-nu)+1/(Delta_j+t/2+nu)-2/Delta_j].      (1)

This is even in nu. Other crossing-related flavor amplitudes follow from the
same Lagrangian; one must NOT demand s<->t invariance of this single ordered
flavor amplitude. A(0,0)=-2K0 is the SAME in every competing model. Microscopic
contact matrices K differ, but an observed constant is not silently omitted.

Derivatives in this note hold nu fixed. In original variables,

    partial_t|nu = partial_t|s-(1/2)partial_s.

Amplitude Taylor coefficients are not directly measured cross sections.

## 3. Wilson operators and the positive moment map

Eliminating a heavy field at tree level, J_j=chi g_j^T phi, gives

    L_eff=L_light-(1/2)chi^2 phi^T K phi
           +(1/2)sum_j J_j(M_j^2+Box)^(-1)J_j
         = ... +(1/2)sum_(n>=0),ab D_n,ab
                  (chi phi_a)(-Box)^n(chi phi_b),
    D_n=sum_j g_j g_j^T/M_j^(2n+2).

This derivative basis contains operators of dimension 4+2n. It is not the
Warsaw SMEFT basis; no equation-of-motion reduction is asserted.

Choose a FIXED reference Lambda with Delta_j>=Lambda^2. Define

    x_j=Lambda^4/Delta_j^2,
    W_j=Lambda^4 g_j g_j^T/Delta_j^3,
    z=nu^2/Lambda^4,
    F(z)=Lambda^4[A(nu,0)-A(0,0)]/(2nu^2).

The removable value at zero is defined by continuity. Direct algebra gives

    F(z)=sum_j W_j/(1-z x_j),
    C_r=[z^r]F=sum_j x_j^r W_j
       =(Lambda^(4r+4)/2)[nu^(2r+2)]A(nu,0).                 (2)

The weights are PSD and 0<x_j<=1. Brackets mean Taylor COEFFICIENTS, including
factorial normalization when derivatives are used.

Crossing has changed the physical coordinate: x is a squared inverse mass GAP,
not the earlier unsymmetrized convention Lambda^2/M^2. The inverse map is

    M_j^2=2m_l^2+Lambda^2/sqrt(x_j).

An x-window [a,b], a>0, becomes the reversed mass window

    [sqrt(2m_l^2+Lambda^2/sqrt(b)),
     sqrt(2m_l^2+Lambda^2/sqrt(a))].

Four forward matrices are the nu^2,nu^4,nu^6,nu^8 coefficients. In the massless
power counting they first occur at scalar operator dimensions 8,12,16,20.
At positive light mass, the expansion about the crossing center resums mass
insertions: these labels do not identify one Wilson coefficient exactly. The
exact relation is (2), not an operator-dimension shortcut.

### Local tree realization of the positive countermodels

For any finite measure with x_j>0, factor W_j into rank-one pieces v_j v_j^T
and introduce a heavy field for each piece. Set

    Delta_j=Lambda^2/sqrt(x_j),
    M_j^2=2m_l^2+Delta_j,
    g_j=Delta_j^(3/2)v_j/Lambda^2.

For Lambda^2>2m_l^2 the heavy particles lie above the light-pair threshold.
The stable potential above realizes the measure and keeps A(0,0) common.
Thus the forward counterexamples do have local tree-level realizations with
positive kinetic terms, rather than being arbitrary matrices labeled QFT.
They change heavy couplings and contact terms; additional measurements can
resolve them. This is not an all-loop or nonperturbative completion theorem.

Scaling g by alpha and K,K0 by alpha^2 scales every spectral coefficient and
absolute error by alpha^2. Fixed finite examples can have small couplings,
but no loop remainder below the tiny h,kappa-dependent threshold is proved.

### Explicit forward truncation bound

For 0<=z<1, positivity and geometric summation give

    ||F(z)-sum_(r=0)^N C_r z^r||_2
      <= z^(N+1)/(1-z)||C0||_2
      <= z^(N+1)/(1-z)tr(C0).                              (3)

The code tests the conservative trace bound. This accounts for the omitted
TREE geometric series, not loops, widths, detector effects, or nonlinear
conversion of amplitudes to cross sections.

## 4. A mixed coefficient gives genuinely different spectral information

From (1), the nu^(2r+2) coefficient at fixed t is
2 sum_j g_j g_j^T/(Delta_j+t/2)^(2r+3). Therefore

    T_r=-Lambda^(4r+6)/(2r+3)[nu^(2r+2)t]A(nu,t)
       =sum_j x_j^(r+1/2)W_j.                              (4)

In particular T_0,11=integral sqrt(x)dSigma_11(x).
It is not another arbitrary channel or a forward coefficient inferred by a fit.
In massless derivative counting, nu^2 t corresponds to dimension ten, whereas
C4 requires nu^10, dimension twenty-four. At m_l>0 use (4) directly.

The sqrt(x) angular kernel is specific to this scalar exchange class.
Higher spins, derivative vertices, or loops need not obey it. A PSD forward
measure alone does not justify this angular matching.

## 5. A support theorem with the one extra angular scalar

This is an independent derivation, not an assertion about an existing paper.

Fix c=1/2, 0<h<=1/8, 0<=kappa<=1/4 and

    Sigma0=(1/2)(1,-kappa)^T(1,-kappa)delta_(c-h)
          +(1/2)(1,kappa)^T(1,kappa)delta_(c+h),
    J_±=[c±h-h/2,c±h+h/2].

Allow all finite PSD 2x2 measures on [0,1], with any atom count or a continuum.
Their four C0,...,C3 matrices have operator errors <=epsilon from the baseline,
and T_0,11 has absolute error <=epsilon. The baseline ensures nonemptiness.
Let epsilon_angle* be the supremum of budgets for which all such measures have
positive trace weight in BOTH closed bands. This is a baseline-centered support
question, not mass estimation for all central observations or particle counting.

**Proposition.** With deliberately conservative constants,

    h^2(h^2+kappa^2)/14400 <= epsilon_angle*
                          <= 15h^2(h^2+kappa^2).             (5)

### Lower bound: a Hermite remainder supplies a global witness

Let a=c-h,b=c+h,f(x)=-sqrt(x). Let H_f be the cubic Hermite interpolant at a,b
matching both value and first derivative. For 0<x<=1,

    f''''(x)=15/(16x^(7/2)) >=15/16.

The repeated-node Hermite remainder (fourfold Rolle argument) gives

    R(x)=f(x)-H_f(x)>=(5/128)(x-a)^2(x-b)^2.                 (6)

For x=0 extend by continuity. No bounded derivative at zero is assumed.
With z=(x-c)/h, use

    H_+(z)=(2-z)(1+z)^2/4,
    p_+(z)=H_+(z)-(3/2)(z^2-1)^2.

The exact identities

    p_+=(z+1)^2(2z-1)(4-3z)/4,
    1-p_+=(z-1)^2(6z^2+13z+8)/4,
    6z^2+13z+8=6(z+13/12)^2+23/24

prove p_+<=1_[1/2,3/2] globally. Reflect for the left band. Consequently

    Q_±(x)=H_±((x-c)/h)-192R(x)/(5h^4)                     (7)

is a band minorant, by (6), and retains the 0/1 cardinal values at a,b. Q uses
only powers x^0,...,x^3 and sqrt(x). Its first-channel baseline integral is 1/2.

An explicit rational specialization uses alpha=sqrt(a),beta=sqrt(b),
d=2alpha beta(alpha+beta)^3. The coefficients of H_f are

    [-alpha^2 beta^2(alpha^2+3alpha beta+beta^2)/d,
     -(alpha^4+3alpha^3 beta+7alpha^2 beta^2+3alpha beta^3+beta^4)/d,
     (2alpha^2+alpha beta+2beta^2)/d,-1/d].

For y=sqrt(x), the residual factors as

    -y-H_f(y^2)=(y-alpha)^2(y-beta)^2
      [y^2+2(alpha+beta)y+alpha^2+3alpha beta+beta^2]/d.      (8)

The finite example verifies (6) independently with nonnegative Bernstein
coefficients of the bracket minus (5/128)(y+alpha)^2(y+beta)^2 on [0,1].
This is an exact whole-interval certificate, not a sampled-positivity test.

All errors remain in the ORIGINAL coefficient coordinates. Since
1/2<=alpha,beta<=1 and alpha+beta>=1, the coefficient sum of H_f is at most
5/2+30+10+2=89/2. The coefficient sum of H_±((x-c)/h) is bounded by

    1/2+9/(8h)+27/(32h^3)<1/h^4.

Thus the total absolute cost of (7), including the sqrt term, is less than

    [1+(192/5)(89/2+1)]/h^4<1800/h^4.

Integration against the positive first-channel measure gives

    Sigma_11(J_±)>=1/2-1800epsilon/h^4.                    (9)

At epsilon<=h^4/7200 both weights are at least 1/4. The quadratic channel
witness, using u_±=(kappa,±1) and 1-(x-c∓h)^2/(h/2)^2, gives independently

    u_±^T Sigma(J_±)u_±>=2kappa^2-14epsilon/h^2.

Its cost bound follows from ||u||^2<=17/16 and the scalar coefficient sum
<49/(4h^2). It is positive at epsilon<=h^2kappa^2/16 when kappa>0.
Use (9) when h^4>=h^2kappa^2 and the channel witness otherwise. This proves
the lower bound in (5), including kappa=0.

### Upper bound: a positive spectrum avoiding both bands

Put residues (1/8)(1,±2kappa)^T(1,±2kappa) at c±2h and (3/4)diag(1,0) at c.
All locations lie in [1/4,3/4] and avoid both bands. Their raw errors are

    Delta C0=Delta C1=0,
    Delta C2=diag(0,3kappa^2h^2),
    Delta C3=[[0,3kappa h^3],[3kappa h^3,(9/2)kappa^2h^2]].

For S=h^4+h^2kappa^2, 2kappa h^3<=S bounds every matrix error by 6S.
The extra sqrt moment error is exactly the fourth central finite difference
of sqrt at c-2h,...,c+2h divided by eight. The fourfold integral formula and
|(sqrt)''''|<=120 on [1/4,3/4] imply |Delta T_0,11|<=15h^4<=15S.
An empty-band compatible measure thus exists at epsilon=15S. This proves
(5), not merely an upper bound for one reconstruction algorithm.

## 6. The old four-forward-moment obstruction survives this physical matching

For completeness let a0=8h/5,b0=12/25,s0=h^2,A0=a0^2,B0=b0^2,
L=A0+B0-2s0,tau=L/(B0-A0), and

    p=s0(B0-s0)/(A0 L), q=s0(A0-s0)/(B0 L), r=1-p-q,
    z_a=kappa tau a0/h, z_b=kappa tau b0/h.

Put (p/2)(1,±z_a)^T(1,±z_a) at c±a0, r diag(1,0) at c, and
(q/2)(1,∓z_b)^T(1,∓z_b) at c±b0. All five locations avoid both bands and
are positive. pA0+qB0=s0 ensures r>0. The identities

    tau(pA0-qB0)=s0, tau(pA0^2-qB0^2)=s0^2

give exact agreement of first-channel and cross moments through order three.
Only the weak diagonal differs. Its maximum raw matrix norm is exactly

    D=4kappa^2(A0-s0)(B0-s0)/(B0-A0)^2<=256h^2kappa^2.

Indeed D/(h^2kappa^2)=4((8/5)^2-1)(b0^2-h^2)/(b0^2-(8h/5)^2)^2
increases for h^2<=1/16, and its endpoint is 1637025/7744<256.
Together with the preceding quadratic lower witness this gives the inherited
threshold h^2kappa^2/16<=epsilon_4*<=256h^2kappa^2. At kappa=0 this
five-state alternative agrees exactly through all four forward observations.
Section 3 now realizes these measures as local tree amplitudes.

The new result replaces the added forward C4 measurement by the genuinely
different mixed coefficient T_0,11. It does not infer that datum from old data.
Nor does it assert an equal experimental cost for the two observation sets.

## 7. Finite benchmark and verification boundary

Use alpha=20/29,beta=21/29,h=41/1682,kappa=10^-6,epsilon=10^-11.
At each forward order perturb by (epsilon/100)[[1,-1],[-1,1]]. Observe the
angular scalar (alpha+beta)/2+epsilon/100. These are synthetic deterministic
uncertainties, not statistical confidence regions. Both two- and five-state
models fit the same four forward matrices. Adding the angular scalar excludes
the exhibited alternative, and the universal witnesses (7) force more than
49% of the first channel's total weight into EACH band. The exact calculation
uses the separate total-weight upper bound (observed C0)_11+epsilon.

Run from the repository root:

    python -S -m unittest discover -s research/eft_crossing -v
    python -S research/eft_crossing/run_benchmark.py

The initial local suite passed twenty methods, including 80 noisy rational
controls with 1-10 atoms. Optional separate SymPy checks established seven
algebraic identities, and an 80-digit physical-propagator evaluation agreed
with the matched moment and mixed-derivative formulas below 1e-65. These
additional checks are regression evidence, not a proof of the universal result
or a loop calculation. No new Lean build or axiom audit was run locally.

The model construction descends from the earlier conversation artifact
weak_channel_closure/PROOF.md. The EFT matching and angular theorem above are
new project derivations; they do not follow automatically from the earlier
Lean theorem. No license or release is introduced. This remains research on a
feature branch, not a replacement of the checked certificate core.

## 8. Prior work and remaining physics

Relevant primary sources inspected:

* Wan and Zhou, Matrix moment approach to positivity bounds and UV reconstruction
  from IR, arXiv:2411.11964, JHEP 02 (2025) 168.
  https://arxiv.org/html/2411.11964v1
* Calisto, Cheung, Remmen, Sciotti, Tarquini, Inverse Problem in Effective Field
  Theory, arXiv:2604.15423v2, PRL 137 (2026) 071601.
  https://arxiv.org/html/2604.15423v2
* de Rham, Melville, Tolley, Zhou, Positivity Bounds for Scalar Theories,
  arXiv:1702.06134, PRD 96 (2017) 081702.
  https://arxiv.org/abs/1702.06134
* Du, Zhang, Zhou, Triple crossing positivity bounds for multi-field theories,
  arXiv:2111.01169, JHEP 12 (2021) 115.
  https://arxiv.org/abs/2111.01169

Matrix moments, Hermite interpolation, beyond-forward information, and local
scalar exchange are established mechanisms. The candidate specialization is
the matched h,kappa support comparison for the specific mixed coefficient,
with constructive positive converse models. Its literature novelty is NOT
established. The result does not contradict reconstruction from sufficiently
many coefficients in a declared finite meromorphic model.

Next: calculate or rigorously budget corrections to (4) within a declared
physical class, then compare that budget to the witness margin. Unknown higher
spins, loop cuts and widths are not automatically handled. A real CMS analysis
also needs charge/spin matching, parton and detector response, and a calibrated
likelihood. None has been supplied by this scalar benchmark.
