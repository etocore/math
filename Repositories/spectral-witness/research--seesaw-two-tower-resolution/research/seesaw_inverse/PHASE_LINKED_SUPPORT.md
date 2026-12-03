# Two anomalous coefficients tie phase information to spectral support

Research derivation, 9 September 2026. Parent: Spectral Witness PR #7,
`7bb9f47a3c24b6563dcaa84194d347ccb24e58f9`.

**Status.** A new written derivation within this project, with exact rational
finite checks. Not independently reviewed, Lean-formalized, experimentally
calibrated, or established as novel in the literature. The normal/anomalous
seesaw towers and mixed Gram positivity are prior work. This note does not
change the version-1 certificate contract, prove an all-loop seesaw statement,
or assert an unrestricted multiflavor theorem.

The result below allows arbitrary **baseline** phases, not just arbitrary
competitor phases. It also explains a limitation of adding A0 without a bound
on arbitrarily large masses or the collective Yukawa norm.

## 1. Fixed normalization and the precise problem

Fix a physical reference mass Mref. Write dimensionless coefficients

    B_n = Mref^(2n+2) B_n^physical,
    A_n = Mref^(2n+1) A_n^physical.

In one active flavor set x_i=(Mref/M_i)^2, r_i=|y_i|^2 x_i, and p_i=y_i^2/|y_i|^2.
Assume M_i>=Mref>0 and hence 0<x_i<=1. The tree source-kernel equations are

    B_n = sum_i r_i x_i^n,
    A_n = sum_i r_i p_i x_i^(n-1/2),       r_i>=0, |p_i|=1.       (1)

The coefficients are those of the redundant source kernel, not arbitrary Warsaw
basis entries or cross sections. The finite countermodels below are realized by
choosing |y_i|^2=r_i/x_i and a square-root phase of p_i. No fixed sterile count is
imposed. For lower bounds one can more generally allow a finite positive measure
on (x,p) in (0,1] times the unit circle. Its x-marginal is the normal measure mu.
A1,A2 exist whenever B0 is finite. A0 additionally requires integrability near x=0.

Use the baseline

    c=1/2, 0<h<=1/8, x_-=c-h, x_+=c+h,
    mu0=(1/2)delta_(x_-)+(1/2)delta_(x_+),
    arbitrary unit phases p_-,p_+.

The closed target bands are J_i=[x_i-h/2,x_i+h/2]. Define

    tau^2 = |p_+-p_-|^2/4 in [0,1],
    S = h^2(h^2+tau^2).                                      (2)

The observation contract in this note is ONLY

    |B_n-B_n^0|<=epsilon, n=0,1,2,
    |A_n-A_n^0|<=epsilon, n=1,2.                              (3)

The A errors are complex moduli. There are three real normal and two complex
anomalous coefficients. B3 and A0 are not used by the lower certificate.
Adding measurements does not invalidate a lower bound, but its converse must
then be checked for the enlarged contract separately.

Let epsilon_* be the supremum of budgets for which every spectrum satisfying
(3) has positive normal weight in both target bands. The baseline makes the
compatibility class nonempty. This is a baseline-centered support threshold,
not a global minimax mass estimator, a unique state count, or a theorem for
arbitrary central data.

**Theorem (written proof below).** For every baseline in this box,

    S/1728 <= epsilon_* <= 25 S.                             (4)

At the stated lower budget, each band contains at least 4/25 of absolute normal
weight in the normalization B0^0=1. Since the true B0 need not equal one under
noise, a fractional claim divides by a separately bounded B0.

Thus epsilon_* is comparable to h^2(h^2+tau^2), uniformly in these two parameters.
Coherent phases give h^4. A fixed nonzero relative phase gives h^2. This does not
say phase cancellation always helps: the joint A1,A2 information is essential.

## 2. A nonnegative residual from the two anomalous coefficients

Let t_-=sqrt(x_-), t_+=sqrt(x_+), and set

    beta = 2h/(p_+ t_+ - p_- t_-),
    d = x_- - beta p_- t_- .                                 (5)

The denominator cannot vanish at distinct x. Both baseline states satisfy

    x_i-d = beta p_i sqrt(x_i).

Taking squared moduli at the two nodes gives the exact identities

    2 Re d+|beta|^2=2c,
    |d|^2=c^2-h^2,
    |x-d|^2-|beta|^2 x=(x-x_-)(x-x_+)=P(x).                  (6)

For an arbitrary allowed state define

    R(x,p)=|x-d-beta p sqrt(x)|^2 >= 0.

Its measured integral is

    E = B2+(|beta|^2-2 Re d)B1+|d|^2 B0
          -2 Re[ beta (A2-conjugate(d) A1) ].                (7)

The baseline gives E=0, regardless of its phases. The reverse triangle
inequality and (6) imply

    R(x,p) >= (|x-d|-|beta|sqrt(x))^2
            = P(x)^2/(|x-d|+|beta|sqrt(x))^2.                (8)

The denominator is positive on the prescribed support. Consequently, exact
E=0 forces x to lie at one of the two roots, even for arbitrary phases and
multiplicity. Normal B0,B1 then fix the aggregate weights at those roots.
This exact observation alone is not the noisy theorem; the next step supplies
uniform error propagation and band bounds.

### Gram interpretation and observable diagnostics

The 3-by-3 matrix

    G = [[B0, A1, B1],
         [conjugate(A1), B1, conjugate(A2)],
         [B1, A2, B2]]

is the Gram matrix G_ij=integral conjugate(f_i)f_j dmu for
(f_0,f_1,f_2)=(1,p sqrt(x),x). It is positive, and

    E=(-d,-beta,1)^dagger G(-d,-beta,1).

This is a small structured Gram certificate, not an assumption of a detected
exact rank in noisy data.

At the baseline with B0=1,

    V=B2-B1^2=h^2,
    D=B0 B1-|A1|^2=|p_+t_+-p_-t_-|^2/4,
    |beta|^2=h^2/D.                                         (9)

The scale in (4) is therefore comparable to V D within this baseline family.
D alone cannot certify mass splitting: equal masses with opposing phases can
have D>0 but V=0. The mixed residual (7) is what ties phase information to mass.
One cannot obtain a universal theorem for arbitrary noisy inputs by inserting
estimated V,D into (4); the finite witness and its errors must be checked.

## 3. A global window witness, with no phase oracle for the competitor

For target i and the other target j, put

    ell_i(x)=(x-x_j)/(x_i-x_j),
    K=1/(2h^2)+8|beta|^2/h^4,
    Q_i(x,p)=ell_i(x)^2-K R(x,p).                            (10)

For x outside J_i let delta=|x-x_i|>=h/2. Since
|x_i-d|=|beta|sqrt(x_i) and x,x_i<=1,

    |x-d|+|beta|sqrt(x) <= delta+2|beta|.

Using (8), whenever x is not the other root,

    ell_i(x)^2/R(x,p)
       <= (delta+2|beta|)^2/(4h^2 delta^2)
       <= 1/(2h^2)+8|beta|^2/h^4=K.

At the other root ell_i=0 and Q_i<=0 directly. Thus Q_i<=0 outside its band.
Inside its band, R>=0 and |ell_i|<=5/4. Therefore globally,

    Q_i(x,p) <= (25/16) 1_(J_i)(x),
    mu(J_i) >= (16/25)[integral ell_i^2 dmu-K E].            (11)

This is valid for every allowed phase and arbitrary unknown-order measures,
not just spectra following a proposed phase-versus-mass law. The baseline score
before multiplication by 16/25 is 1/2.

All required kernels are in (3). For arbitrary measured data, expand (10) as

    Q_i integral = sum_(n=0)^2 qB_n B_n + Re[qA_1 A1+qA_2 A2].

Then subtract sum |qB_n| eB_n + sum |qA_n| eA_n. The rational checker receives
the observed coefficients, their budgets, and a proposal (x_-,x_+,beta,d). It
rechecks (6) exactly; it does not need the hidden generating states. Complex
moduli in the penalty are enclosed from above by rational square-root brackets.

## 4. Explicit uniform lower constant

The reverse triangle inequality in (5) gives

    |beta| <= t_-+t_+ <= sqrt(2),   |d|<=1/2.

The absolute raw-coordinate coefficient cost of E is less than 9:

    1 + ||beta|^2-2 Re d| + |d|^2 + 2|beta|(1+|d|)
      <= 1+3+1/4+9/2 < 9.

The cost of ell_i^2 is (1+x_j)^2/(4h^2)<1/h^2. Therefore a competitor in (3)
satisfies

    integral Q_i >= 1/2 - epsilon/h^2 - 9 K epsilon
                  >= 1/2 -72 epsilon(h^2+|beta|^2)/h^4.      (12)

Let Delta^2=|p_+t_+-p_-t_-|^2. Exactly,

    Delta^2=(t_+-t_-)^2+4 sqrt(c^2-h^2) tau^2,
    |beta|^2=4h^2/Delta^2.

In our box Delta^2<=2 and Delta^2>=h^2+tau^2. For the latter,
(t_+-t_-)^2=4h^2/(t_++t_-)^2>=2h^2 and
4 sqrt(1/4-h^2)>=sqrt(15)/2>1. Hence

    h^4/(h^2+|beta|^2)=h^2 Delta^2/(Delta^2+4)>=S/6.

At epsilon<=S/1728 the penalty in (12) is at most 1/4, so (11) gives
mu(J_i)>=4/25. This proves the lower side of (4).

## 5. Explicit three-state upper obstruction for the same contract

A global rephasing changes neither the errors nor the normal data. Relabel if
needed and write p_+-=q exp(+-i theta), 0<=theta<=pi/2, |q|=1. Put

    a=cos(theta/2), b=sin(theta/2), u(z)=a+i b z.

The baseline phases are q(a+-i b)^2 and its normal residues are 1/2. Use the
classical alternative normal grid at z=-2,0,2, with weights w=1/8,3/4,1/8, but
assign ACTUAL residues and phases

    r(z)=w |u(z)|^2=w(a^2+b^2 z^2),
    p(z)=q u(z)^2/|u(z)|^2.                                 (13)

They are positive residues and unit phases. They have total normal mass one.
Every alternative point x=c+hz is outside both target bands. Its normal errors
are exactly

    Delta B0=Delta B1=0,   Delta B2=3b^2h^2.                  (14)

Let L be the 3-point-minus-2-point binomial functional acting on scalar kernels.
For f_n(x)=x^(n-1/2), n=1,2, the anomalous difference is

    Delta A_n = q[a^2 Lf_n-b^2 L(z^2 f_n)+2iab L(z f_n)].     (15)

On x in [1/4,3/4], both kernels satisfy the conservative derivative bounds
|f''|<=2, |f'''|<=12, |f''''|<=120. The fourth finite difference divided by eight,
plus the product rule, gives for h<=1/8

    |Lf| <=15h^4,
    |L(zf)| <=(39/4)h^3,
    |L(z^2f)| <=(111/16)h^2.

Thus Young's inequality 2|b|h^3<=h^4+b^2h^2 yields

    |Delta A_n| <=(99/4)h^4+(267/16)b^2h^2
                <=25(h^4+b^2h^2)<=25 S,                   (16)

because tau^2=sin^2(theta)=4a^2b^2>=b^2. Together with (14), this is a seesaw-valid
empty-band countermodel at budget 25S. It proves the upper side of (4), not merely
failure of a numerical solver. This particular construction has bounded mass
coordinates and finite total Yukawa norm; it does not require the runaway tail
used in the separate A0 limitation below.

## 6. Why A0 alone is not a universal repair under our unrestricted assumptions

The previous synthesis constructed phase-imperfect data for which
{B0,B1,B2,B3,A1} admit a different, empty-band spectrum exactly. An EXACT RATIONAL
example is now included, rather than only a small-angle asymptotic:

- baseline sqrt(x)=20/29,21/29, r=1/2;
- let v=1/2048, a=(1-v^2)/(1+v^2), b=2v/(1+v^2),
  baseline phases p_+-=(a+-ib)^2;
- alternative sqrt(x)=(19/29,39/58,41/58,43/58);
- normal weights (249/30415,222191/2020480,268841/353920,5613/45920).

All four normal moments agree exactly. Let s_alt=sum r_i sqrt(x_i) and
z=A1_baseline/s_alt. The code checks a positive rational convex combination of
phases p_-,1,p_+ equals z. Splitting every alternative residue in those proportions
gives 12 actual unit-phase sterile contributions, not a nonunit phase assigned
to a single state. A1 agrees exactly; all four mass locations avoid both bands.
A0 and A2 differ.

For ANY finite discrepancy Delta in A0, add an extremely heavy state with
x=t^2, residue r=t|Delta| and phase Delta/|Delta|. Its contributions are

    A0=Delta,  A1=t^2 Delta,  A2=t^4 Delta,
    B_n=t^(2n+1)|Delta|.                                    (17)

Alternatively use at most two states with phases selected from +-1,+-i and total
residue t(|Re Delta|+|Im Delta|); this version is entirely rational in the example.
As t->0, A0 is repaired exactly, while all finitely many normal moments and A1
change arbitrarily little. These added locations remain outside both bands.
Consequently the small-phase baseline in this example has ZERO positive robust
support threshold even after A0 is added to {B0,...,B3,A1}, in this unrestricted
mass/coupling class. This is an arbitrarily-close countersequence, not a claim of
one exactly matching all extended observations at zero noise.

**Essential caveat.** The total squared Yukawa norm of (17) is |Delta|/t and
becomes unbounded. This is an algebraic tree-level statement with no collective
coupling cap, not a controlled perturbative counterexample at arbitrarily small
t. A physical bound on mass or total coupling can defeat this mechanism. If
sum_tail |y_i|^2<=Ymax, Cauchy-Schwarz implies

    |Delta A0|^2 <= (Delta B0) Ymax.                          (18)

Thus the tail must cost at least |Delta A0|^2/Ymax in B0. A per-state bound with
unlimited multiplicity does not automatically supply a uniform collective cap.
This limitation concerns the old observation set, not the theorem (4).

## 7. Physics interpretation and boundaries

A2 supplies the mass-weighted phase information missing when only A1 is used.
The observable positive residual (7) tests whether those phases are consistent
with the specified mass locations. A positive D alone cannot do that.

In Lu's unreduced source-kernel counting, B0,B1,B2 have dimensions 6,8,10 and
A1,A2 have dimensions 7,9. The theorem thus uses coefficient information up to
source dimension ten. This is not a measurement-cost estimate or a claim of
extracting these entries from an available neutrino data set. A0 is dimension
five, but lower operator dimension does not make it interchangeable with A2.

The baseline contains two individual coherent residues, with arbitrary relative
phase. It does NOT include arbitrary internally incoherent aggregates at each
baseline mass. The competitors do include arbitrary multiplicity and phases.
The exact fully cancelling degenerate pairs from the previous synthesis remain
an important limiting case that no blanket 'anomalous data always help' statement
can exclude. Nothing here infers a unique UV Lagrangian, proves exactly two
particles, or imports the scalar all-loop dispersion theorem into the seesaw.

## 8. Sources, novelty and validation

Source-derived material: Jianlong Lu, arXiv:2609.00888v1, equations (24)-(27) and
Sections V-VI, for paired towers, source-basis dimensions, and mixed Gram/Hankel
positivity. The leading d5/d6 reconstruction literature cited there remains
relevant. The finite-dimensional Gram, Cauchy-Schwarz, localization, and finite-
difference mechanisms are established mathematics.

The project-specific deductions in this note are the explicit normalized residual,
the arbitrary-baseline-phase two-sided support law for contract (3), and the
A0-tail versus A2 comparison under declared model assumptions. Their worldwide
originality is NOT established. These were derived directly here, not returned
as a theorem by a literature-search plugin.

Primary source inspected: https://arxiv.org/html/2609.00888v1
Prior repo result: PHASE_ROBUST_SUPPORT.md at the parent commit (coherent baseline).
Prior synthesis: /mnt/data/eft_cross_paper_synthesis/RESEARCH_SYNTHESIS.md, sections 1-2.

Consensus returned relevant neighboring seesaw literature but no theorem matching
this exact contract in the query used. Acumen's results were off-target, and were
not used as evidence. Both Wolfram context and evaluator calls returned 502 errors;
no Wolfram verification is claimed. Local exact Fraction tests and a separate
SymPy identity check are recorded in the package. These are not independent
human review or proof-assistant verification.

Reproduce from this folder with:

    python -S -m unittest -v test_paired_phase.py
    python -S run_paired_phase.py --out phase_results.json

The implementation rejects missing A2, bad phase/support inputs, negative budgets,
forged radial identities, and overclaimed output bounds. All acceptance arithmetic
is rational; any decimal outputs are labeled display-only. GitHub CI status is
recorded separately for the actual commit, not assumed from a prior green build.
