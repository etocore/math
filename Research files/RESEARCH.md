# An explicit EFT matching bridge and an angular-information theorem

Research draft, 8 September 2026. Independent derivation for review. No Lean
formalization, peer review, established novelty, CERN measurement, loop error
bound, or nonperturbative UV-completion claim. This directory does not change
the version-1 certificate or its assumptions.

## 1. The change of question

We stop treating a positive measure as an automatically realizable scattering
amplitude. Instead we give a local scalar Lagrangian, derive all tree diagrams
for one specified process, keep its crossed diagram and contact term, and only
then identify the moments. The application is a controlled scalar field-theory
benchmark, not CMS W-gamma or SMEFT matching.

There are two findings:

* The existing forward support ambiguity has an explicit classically stable,
  local, power-counting-renormalizable tree-level realization.
* A scalar mixed coefficient involving momentum transfer supplies the kernel
  sqrt(x). In the specified benchmark it restores a robustness scale
  h^2(h^2+kappa^2), even though four forward matrices alone have scale
  h^2 kappa^2. This changes the information used; it does not contradict the
  four-forward-observation bound.

## 2. Local scalar model and classical stability

Use real light fields chi, phi_1, phi_2 with common positive mass m_l, real heavy
fields S_j with M_j>2m_l, and canonical kinetic terms in four dimensions. Let
phi=(phi_1,phi_2)^T and g_j be real two-vectors. Define

    Delta_j = M_j^2 - 2 m_l^2 > 0,
    K = K0 + sum_j g_j g_j^T / Delta_j,       K0 >= 0,

and the potential

    V = (m_l^2/2)(chi^2+phi^T phi)
        + (1/2) sum_j M_j^2 S_j^2
        + sum_j S_j chi (g_j^T phi)
        + (1/2) chi^2 phi^T K phi.

All interactions have dimension at most four; g_j has mass dimension one.
Completing squares gives exactly

    V = (m_l^2/2)(chi^2+phi^T phi)
        + (1/2) sum_j M_j^2 [S_j + chi(g_j^T phi)/M_j^2]^2
        + (1/2) chi^2 phi^T [K0 + sum_j g_j g_j^T
                                  (1/Delta_j - 1/M_j^2)] phi.

Every displayed remainder is nonnegative. Thus the classical potential is
bounded below, and the origin is its unique zero when m_l>0. This is not a
proof that the quantum effective potential has identical properties at all
scales. Extra counterterms can be needed in the renormalized theory.

The contact matrix K may differ between competing models. Its choice fixes a
common amplitude value at the crossing center, so a difference in that value
is not being hidden by simply omitting an observed constant.

## 3. All tree diagrams for chi phi_a -> chi phi_b

Let s+t+u=4m_l^2 and use

    nu = (s-u)/2 = s-2m_l^2+t/2.

There is an s-channel S_j diagram, a u-channel S_j diagram, and the contact
vertex -2K_ab. There is no S_j chi chi or S_j phi_a phi_b vertex, hence no
heavy t-channel diagram in this particular process. The amplitude is

    A_ab(s,t) = sum_j g_ja g_jb [1/(M_j^2-s)+1/(M_j^2-u)] - 2K_ab,

or, equivalently,

    A(nu,t) = -2K0 + sum_j g_j g_j^T
       [1/(Delta_j+t/2-nu)+1/(Delta_j+t/2+nu)-2/Delta_j].        (1)

It is exactly even under nu -> -nu. Crossing into different external-species
processes is supplied by the same Lagrangian; it is NOT correct to impose
s<->t invariance on this single ordered flavor amplitude.

At nu=t=0, A=-2K0 for every model in this construction. The derivative below is
at fixed nu. At fixed s instead, derivatives differ by the chain rule:

    partial_t|nu = partial_t|s - (1/2) partial_s.

These are amplitude Taylor coefficients, not directly measured cross sections.

## 4. Explicit Wilson-operator and moment matching

Eliminating each heavy field at tree level, with J_j=chi g_j^T phi, gives

    L_eff = L_light - (1/2)chi^2 phi^T K phi
            + (1/2)sum_j J_j (M_j^2+Box)^(-1) J_j
          = ... + (1/2)sum_(n>=0) sum_ab D_n,ab
                  (chi phi_a)(-Box)^n(chi phi_b),
    D_n = sum_j g_j g_j^T / M_j^(2n+2).

This off-shell derivative basis has operators of dimension 4+2n; it is not a
Warsaw SMEFT basis, and equation-of-motion basis reduction is not performed.

Choose a FIXED reference Lambda with Delta_j>=Lambda^2. Put

    x_j = Lambda^4/Delta_j^2 in (0,1],
    W_j = Lambda^4 g_j g_j^T/Delta_j^3 >= 0,
    z = nu^2/Lambda^4,
    F(z) = Lambda^4 [A(nu,0)-A(0,0)]/(2 nu^2).

The apparent singularity at nu=0 is removable. Equation (1) gives exactly

    F(z) = sum_j W_j/(1-z x_j),
    C_r = [z^r]F = sum_j x_j^r W_j
        = (Lambda^(4r+4)/2) [nu^(2r+2)] A(nu,0).              (2)

Brackets denote coefficients, not derivatives without factorial normalization.

This x is NOT the original unrestricted exchange convention Lambda^2/M^2.
Here the crossed amplitude leads to the squared inverse gap:

    M_j^2 = 2m_l^2 + Lambda^2/sqrt(x_j).

A spectral x-window [a,b] with a>0 maps to the reversed mass window

    [sqrt(2m_l^2+Lambda^2/sqrt(b)),
     sqrt(2m_l^2+Lambda^2/sqrt(a))].

Four forward moments C_0,...,C_3 therefore mean nu^2,nu^4,nu^6,nu^8
coefficients. In massless derivative counting these first occur at scalar
operator dimensions 8,12,16,20, NOT four arbitrarily selected dimension-six
coefficients. At m_l>0 the expansion about the crossing center resums mass
insertions; those dimension labels are not exact identifications of a single
massive-theory Wilson coefficient. The exact statement is (2).

### Realizing any finite positive countermodel in this tree-level class

Factor W_j=v_j v_j^T (or split a higher-rank weight into rank-one pieces) and set

    Delta_j=Lambda^2/sqrt(x_j),
    M_j^2=2m_l^2+Delta_j,
    g_j=Delta_j^(3/2) v_j/Lambda^2.

Provided Lambda^2>2m_l^2, all heavy fields lie above the light-pair threshold.
Together with K above this realizes the desired measure, with a common light
sector and common A(0,0). The old finite counterexamples have x>0, so no
infinite-mass atom is needed. Their microscopic heavy/contact couplings differ.
Other scattering measurements can distinguish them.

Scaling all g_j by alpha and K,K0 by alpha^2 rescales all spectral weights and
absolute coefficient errors by alpha^2. For a fixed finite example the classical
parameters can be made perturbatively small. This does NOT establish a loop
error bound smaller than an arbitrarily tiny h,kappa-dependent separation scale.
All results in this section refer to tree-level coefficients.

### Truncation is separate from loops

For 0<=z<1 and C_0 finite, geometric summation gives a genuine bound

    ||F(z)-sum_(r=0)^N C_r z^r||_2
       <= z^(N+1)/(1-z) ||C_0||_2
       <= z^(N+1)/(1-z) tr(C_0).                            (3)

The code tests the conservative trace bound. Fitting coefficients to amplitude
values must include this remainder and any other theory/measurement errors.
This bound does not cover light-loop cuts, widths or nonlinear cross sections.

## 5. Momentum transfer supplies a half-step moment

The coefficient of nu^(2r+2) at fixed t is

    2 sum_j g_j g_j^T /(Delta_j+t/2)^(2r+3).

Consequently the normalized mixed coefficient is

    T_r = -Lambda^(4r+6)/(2r+3) [nu^(2r+2)t] A(nu,t)
        = sum_j x_j^(r+1/2) W_j.                            (4)

In particular,

    T_0,11 = integral sqrt(x) dSigma_11(x).

For massless derivative counting this is a nu^2 t coefficient of total
Mandelstam degree three (a dimension-ten scalar operator), whereas C_4 would
require nu^10 (dimension twenty-four). The mixed coefficient is information
lost by forward projection. It is not determined by forward crossing symmetry.
For m_l>0 use the exact coefficient normalization (4), not a dimension shortcut.

The moment kernel sqrt(x) in (4) is specific to this spin-zero exchange class.
Unknown higher spins, additional derivative vertices or loop terms need not
obey (4). A PSD forward spectrum alone does not establish the angular map.

## 6. A new support-robustness comparison, with a complete proof

This section is an independent derivation, not a theorem claimed to be in the
old repository or in the cited literature.

Use the same baseline as earlier:

    c=1/2, 0<h<=1/8, 0<=kappa<=1/4,
    Sigma0=(1/2)(1,-kappa)^T(1,-kappa) delta_(c-h)
          +(1/2)(1,kappa)^T(1,kappa) delta_(c+h),
    J_±=[c±h-h/2,c±h+h/2].

Allow EVERY finite PSD 2x2 measure on [0,1], including continua. Compatibility
means operator error <=epsilon for C_0,...,C_3 and absolute error <=epsilon for
the one additional scalar T_0,11. Data are centered exactly at the baseline.
Let epsilon_angle* be the supremum of budgets for which every compatible
measure puts positive trace weight in both CLOSED bands. This is not uniform
mass estimation over arbitrary central observations or an exact state count.

**Proposition (conservative constants).**

    h^2(h^2+kappa^2)/14400 <= epsilon_angle*
                          <= 15 h^2(h^2+kappa^2).             (5)

For comparison, the preceding four-forward-moment result is
h^2 kappa^2/16 <= epsilon_4* <= 256 h^2 kappa^2. A self-contained summary
of its construction is given in Section 7. The observation sets differ.

### 6.1 Scalar Hermite witness for sqrt(x)

Write a=c-h,b=c+h and f(x)=-sqrt(x). Let H_f be the cubic Hermite interpolant
satisfying H_f(a)=f(a),H_f'(a)=f'(a),H_f(b)=f(b),H_f'(b)=f'(b).
For 0<x<=1,

    f''''(x) = 15/(16 x^(7/2)) >= 15/16.

The repeated-node Hermite remainder, obtained by the fourfold Rolle argument,
implies, for all x>0 in [0,1],

    R(x):=f(x)-H_f(x) >= (5/128)(x-a)^2(x-b)^2.              (6)

The endpoints a,b are positive. At x=0 extend (6) by continuity; no bounded
derivative at zero is assumed.

For z=(x-c)/h put

    H_+(z)=(2-z)(1+z)^2/4,
    p_+(z)=H_+(z)-(3/2)(z^2-1)^2.

The identities

    p_+=(z+1)^2(2z-1)(4-3z)/4,
    1-p_+=(z-1)^2(6z^2+13z+8)/4,
    6z^2+13z+8=6(z+13/12)^2+23/24

show p_+<=1_[1/2,3/2] on the real line. Reflect for the left band. Then

    Q_±(x)=H_±((x-c)/h) - 192 R(x)/(5h^4)                  (7)

lies below the respective band indicator, by (6), and equals the appropriate
0/1 cardinal values at a,b. Unlike the quartic p, Q contains only powers
x^0,...,x^3 and sqrt(x). Its baseline first-channel integral is exactly 1/2.
It is therefore computable from the declared four forward matrices and T_0,11.

For explicit checking let alpha=sqrt(a),beta=sqrt(b),d=2alpha beta(alpha+beta)^3.
The coefficients of H_f in ascending x powers are

    [-alpha^2 beta^2(alpha^2+3alpha beta+beta^2)/d,
     -(alpha^4+3alpha^3 beta+7alpha^2 beta^2+3alpha beta^3+beta^4)/d,
     (2alpha^2+alpha beta+2beta^2)/d, -1/d].

With y=sqrt(x), its residual factors exactly as

    -y-H_f(y^2) = (y-alpha)^2(y-beta)^2
       [y^2+2(alpha+beta)y+alpha^2+3alpha beta+beta^2]/d.      (8)

The finite rational example additionally checks (6) by a Bernstein-basis
nonnegativity certificate for the bracket after subtracting
(5/128)(y+alpha)^2(y+beta)^2. It is a whole-interval certificate, not a grid test.

### 6.2 The error bound stays in fixed measurement units

For the stated box, 1/2<=alpha,beta<=1 and alpha+beta>=1. The four absolute
H_f coefficients sum to at most 5/2+30+10+2=89/2. The x-coefficient sum of
H_±((x-c)/h) is at most

    1/2+9/(8h)+27/(32h^3) < 1/h^4.

Thus the total absolute coefficient cost of (7), INCLUDING its sqrt(x)
coefficient, is less than

    [1+(192/5)(89/2+1)]/h^4 < 1800/h^4.

Every compatible measure therefore obeys

    Sigma_11(J_±) >= 1/2 - 1800 epsilon/h^4.                (9)

At epsilon<=h^4/7200 both first-channel band weights are at least 1/4.
The previous quadratic channel witness gives

    u_±^T Sigma(J_±)u_± >= 2kappa^2 - 14epsilon/h^2,
    u_±=(kappa,±1),

so epsilon<=h^2 kappa^2/16 suffices when kappa>0. If h^4 is larger than
h^2kappa^2 use (9); otherwise use the quadratic witness. This proves the
lower bound in (5), including kappa=0.

### 6.3 Positive countermodel proving the upper scale

Use three atoms at c-2h,c,c+2h with residues

    W_±=(1/8)(1,±2kappa)^T(1,±2kappa),
    W_c=(3/4)diag(1,0).

They avoid both bands and lie in [1/4,3/4] for h<=1/8. Their raw differences are

    Delta C0=Delta C1=0,
    Delta C2=diag(0,3kappa^2 h^2),
    Delta C3=[[0,3kappa h^3],[3kappa h^3,(9/2)kappa^2 h^2]].

Put S=h^4+h^2kappa^2. Since 2kappa h^3<=S, each matrix error is at most 6S.
The sqrt moment discrepancy is exactly the fourth central finite difference
of sqrt evaluated at c-2h,...,c+2h, divided by eight. The fourfold integral
formula for that finite difference and |(sqrt)''''|<=120 on [1/4,3/4] give

    |Delta T_0,11| <= (120/8)h^4 = 15h^4 <= 15S.

Thus a compatible empty-band positive spectrum exists at epsilon=15S,
proving the upper bound in (5). A finite test is not needed for the universal
argument. Constants are not optimal. This theorem uses the specified sqrt
measurement map, not an arbitrary angular observable in a general QFT.

## 7. Why the old forward ambiguity survives crossing

For completeness, set a0=8h/5,b0=12/25,s0=h^2,A0=a0^2,B0=b0^2,
L=A0+B0-2s0,tau=L/(B0-A0). Let

    p=s0(B0-s0)/(A0 L), q=s0(A0-s0)/(B0 L), r=1-p-q,
    z_a=kappa tau a0/h, z_b=kappa tau b0/h.

Place (p/2)(1,±z_a)^T(1,±z_a) at c±a0, r diag(1,0) at c, and
(q/2)(1,∓z_b)^T(1,∓z_b) at c±b0. All weights are PSD; pA0+qB0=s0
ensures r>0. All five support points avoid both bands and are strictly positive.
The cross-moment identities tau(pA0-qB0)=s0 and tau(pA0^2-qB0^2)=s0^2
leave only second-channel diagonal differences. Their maximum raw matrix norm is

    D=4kappa^2(A0-s0)(B0-s0)/(B0-A0)^2 <=256h^2kappa^2.

The first-channel and cross-channel moments agree through order three exactly.
This proves the forward upper obstruction; the quadratic witness above supplies
the lower bound. The map in Section 4 realizes both measures as the stated
crossing-consistent tree amplitudes. It does not transfer an arbitrary positive
measure into an all-loop relativistic theory.

## 8. Concrete finite calculation and provenance

The exact example uses alpha=20/29,beta=21/29, hence c=1/2 and h=41/1682;
kappa=10^-6. The original four moments are perturbed by
(epsilon/100)[[1,-1],[-1,1]] at each order, epsilon=10^-11. The angular
measurement is (alpha+beta)/2+epsilon/100. All uncertainty bounds are synthetic
simultaneous deterministic inputs, not standard deviations or confidence levels.

Both the baseline and five-state countermodel fit the four-matrix budgets. The
additional scalar excludes that countermodel. More importantly, the two universal
witnesses (7) force over 49% of the first channel's total spectral weight into
EACH band for all compatible positive measures. Their fractions use the checked
upper total-weight bound (observed C0)_11+epsilon. Exact outputs are in
benchmark.json; rounded displays are not used in acceptance.

`matching.py` implements this research calculation independently. Its model
formulas reproduce the earlier conversation artifact weak_channel_closure/PROOF.md;
its new EFT matching and angular theorem are derived above. It does not import or
alter the production checker. Twenty exact test methods cover crossing, moment
normalization, the mixed coefficient, potential completion, domain guards,
forward tails, positive countermodels, global polynomial certificates, and
80 unknown-order rational noisy controls. Seven optional SymPy identities and
an 80-digit direct propagator calculation provide separate regression checks.

No new Lean build is available locally, and no fresh axiom audit is claimed.
The earlier compiled two-state theorem does not automatically prove (5).

## 9. Prior work and what is still open

Primary sources inspected for this direction:

1. Wan and Zhou, Matrix moment approach to positivity bounds and UV reconstruction
   from IR, arXiv:2411.11964; JHEP 02 (2025) 168. Matrix moments, crossing,
   multi-field constraints and scalar UV reconstruction are established machinery.
   https://arxiv.org/html/2411.11964v1
2. Calisto, Cheung, Remmen, Sciotti, Tarquini, Inverse Problem in Effective Field
   Theory, arXiv:2604.15423v2; PRL 137 (2026) 071601. Their meromorphic
   log-derivative construction recovers poles/zeros from sufficient coefficients;
   this work concerns noisy finite selected observations with unknown model order.
   https://arxiv.org/html/2604.15423v2
3. de Rham, Melville, Tolley, Zhou, Positivity Bounds for Scalar Theories,
   arXiv:1702.06134; PRD 96 (2017) 081702. Beyond-forward derivatives already
   supply EFT constraints. We do not claim discovery of angular information.
   https://arxiv.org/abs/1702.06134
4. Du, Zhang, Zhou, Triple crossing positivity bounds for multi-field theories,
   arXiv:2111.01169; JHEP 12 (2021) 115. General crossing has additional tensor
   and partial-wave restrictions; (4) is not a universal higher-spin formula.
   https://arxiv.org/abs/2111.01169

The candidate new specialization is the matched h,kappa support threshold for
one explicitly normalized mixed scattering coefficient, with positive converse
models. No absence from the literature has been proved. The field-theory
realization and Hermite weak-duality tools themselves are elementary/classical.

The next physics work should quantify corrections to (4) in a FIXED declared
class (for example bounded higher-spin contamination or a calculated loop
remainder), then test whether its error is below the new witness margin. A CMS
observable map remains a different task: no Standard Model charge/spin matching,
PDF convolution, detector response, or calibrated experimental likelihood has
been supplied here. None is needed to state this tree-level research result;
all are needed before calling it a CERN result.
