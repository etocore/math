# A calculated light cut and the actual cost of spectral localization

Research calculation, 9 September 2026. Built on PR #6 at
`d2f1499c4261493e9a1e4a1f0253999e122ae172`.

**Completed:** the leading light-two-particle absorptive integral in the specified
scalar theory, including both exchange diagrams and their contact interference;
rational numerical enclosures for its first seven matrix moments; propagation
through the existing band filters; and a quantitative *conditional* requirement
on an uncomputed amplitude remainder.

**Not completed:** the real one-loop amplitude, full one-loop matching coefficients,
an all-order remainder bound, a full-QFT spectral-band certificate, or collider
analysis. No new Lean theorem or originality claim. A quadrature remainder is not
a loop-truncation remainder. Passing tests does not verify these Python programs
in a proof assistant.

## 1. Renormalized input convention and safe integration domain

Use the local scalar interaction and contact choice of `RESEARCH.md`, with stable
external chi, phi_1, phi_2 of common on-shell mass squared m²=3/10. Use real
renormalized heavy mass parameters and cubic couplings at a fixed reference scale
mu=1, with the renormalized contact K=sum_j g_j g_j^T/Delta_j and K0=0 at that
scale. Other allowed renormalized couplings can be set to zero there; they are not
assumed to remain zero under running. This is a parameter convention for the
leading calculation, not a calculation of finite counterterms. Changing parameter
scheme at the next perturbative order changes the absorptive result beyond the
order computed here. In particular, M_j are not claimed to be exact stable poles
above their open decay thresholds.

Set Omega=Lambda²=1. The light cut is omega in [a,Omega], a=2m²=3/5, or physical
s in [6/5,8/5]. Assume no subthreshold bound states and no additional lighter
species. The simultaneous sign symmetries permit chi-phi final states in this
sector; the next light multiparticle threshold is four particles. Our upper
energy squared 8/5 is below 16m²=24/5 and below every heavy mass squared. Thus the
only on-shell final states on this interval are the two chi-phi channels. Heavy
and additional light intermediate states can still occur virtually.

Choose rational square-root spectral positions

    y_j = (959/1435, 5/7, 1087/1435),   x_j=y_j²,
    Delta_j=1/y_j,   M_j²=Delta_j+3/5,
    w_j=(3/16,5/8,3/16), z_j=(-2,0,2),
    v_j=(1,kappa*z_j)^T,  kappa=1/8,
    G_j=g_j g_j^T=alpha² Delta_j³ w_j v_j v_j^T, alpha=1/10.

All G_j are exact rational PSD matrices; square roots needed to choose individual
g_j do not enter the tree amplitude. Their spectral residues are W_j=G_j/Delta_j³
=alpha² w_j v_j v_j^T. The three x_j form an arithmetic progression centered at
25/49, with spacing 2h, h=65472/2059225. They are approximately
0.44661511, 0.51020408, 0.57379305. Target half-width is h/2.

This center differs from the c=1/2 *scaling theorem*. We use the general exact
localization inequality, valid for these actual centers, NOT its c=1/2 constants.
The parameters are specified theory inputs, not observed CERN measurements.

## 2. The leading physical cut, not a manufactured positive density

For physical angle cosine zeta, write

    s=2m²+omega, q=s-4m², u=-(q/2)(1+zeta),
    A0(s,zeta)=sum_j G_j [1/(M_j²-s)+1/(M_j²-u)-2/Delta_j].

The complete tree expression, including the negative contact term, is squared.
No contact/exchange interference is dropped. With the invariant-amplitude and
phase-space normalization of `COMMON_SPECTATOR_DISPERSION.md`,

    rho^(1)(omega) = beta(s)/(32*pi) int_-1^1 A0^T A0 dzeta,
    beta(s)=sqrt(1-4m²/s).

This is the O(alpha^4), one-loop absorptive coefficient on the specified interval.
It follows from the optical theorem with tree amplitudes and all open final states.
It includes the cuts associated with contact, mixed, and exchange-squared terms;
it is not just one selected Feynman graph. Real local counterterms do not add an
absorptive part at this order. They matter in the amplitude at the next step.

The low-energy moment contribution is

    L_r^(1) = Omega^(2r+2)/(32*pi²)
              int_a^Omega beta(s)/omega^(2r+3)
                   int_-1^1 A0^T A0 dzeta d omega.             (1)

This is NOT a full one-loop Wilson coefficient. It is only the restricted cut
integral used for improved/energy-restricted positivity. Heavy-region contributions,
real parts, external-leg corrections, and renormalized matching have not been
computed. Nor is (1) identified with the exact low integral at finite coupling.

## 3. Removing the threshold square root

Put v=beta(s), so 0<=v<=1/2 and

    omega=a(1+v²)/(1-v²), d omega/dv=4av/(1-v²)²,
    s=2a/(1-v²).

Equation (1) becomes the integral over a rational rectangle of

    H_r(v,zeta)/pi²,
    H_r=(Omega/a)^(2r+2) v²(1-v²)^(2r+1)
         /[8(1+v²)^(2r+3)] * A0(v,zeta)^T A0(v,zeta).        (2)

The propagator sum is rational too:

    A0 = sum_j G_j [(1-v²)/(D_j-2a-D_j v²)
                 +(1-v²)/(D_j+[-D_j+a(1+zeta)]v²)
                 -2/Delta_j], D_j=M_j².

Thus no numerical square root or finite-difference derivative is used in the
acceptance calculation. The code separately checks (1)-(2) at rational points.

## 4. Numerical enclosures: proof of the error bound

We use a 12-point Gauss-Legendre rule in zeta, and 16 beta panels, each with a
12-point rule. The exact Legendre polynomial is generated by its rational
recurrence. Disjoint rational sign-change brackets isolate all twelve roots;
there are as many brackets as the degree. Bisection encloses each root and the
weight formula 2/[(1-x²) P_n'(x)²] encloses its exact positive weight.

Every elementary interval operation rounds outward to a 192-bit dyadic grid with
integer arithmetic. Pi is enclosed with Machin's identity
pi=16 atan(1/5)-4 atan(1/239) and rational alternating-series errors. Floating
values are used only to DISPLAY results.

For analytic f bounded by M on radius-R complex disks around a real integration
interval of length ell, the standard Gaussian remainder and Cauchy estimate give

    |int f - G_n f| <=
      ell^(2n+1) (n!)^4 M / [(2n+1)((2n)!)² R^(2n)].       (3)

Here is an explicit check that the required complex domains avoid poles. Use
R_v=1/10, R_zeta=4, b=1/2, U=b+R_v=3/5. For beta disks and real zeta, the two
propagator denominators have lower modulus bounds

    d_s,j=Delta_j-a-D_j U² >0,
    d_u,j=D_j(1-U²)>0.

For angle disks and real beta they have lower bounds

    d_s,j^z=Delta_j-a-D_j b²>0,
    d_u,j^z=D_j(1-b²)-a b² R_zeta>0.

All four are verified with rational arithmetic. Let T_j=tr(G_j), and define

    B_v=sum_j T_j[(1+U²)/d_s,j+(1+U²)/d_u,j+2/Delta_j],
    B_z=sum_j T_j[1/d_s,j^z+1/d_u,j^z+2/Delta_j].

Then each complex entry of H_r is bounded respectively by

    M_v,r=(Omega/a)^(2r+2) U²(1+U²)^(2r+1)
                /[8(1-U²)^(2r+3)] * B_v²,
    M_z,r=(Omega/a)^(2r+2) b²/8 * B_z².

The holomorphic extension is A0^T A0, NOT a conjugated nonholomorphic expression;
it equals the physical Gram matrix on the real domain. The operator-norm bound
||G_j||<=tr(G_j) and submultiplicativity justify the entry bounds.

To combine the two quadratures, write I_v I_z-Q_v Q_z as
I_v(I_z-Q_z)+(I_v-Q_v)Q_z. Exact angular Gauss weights are positive and sum to two.
If E_n denotes (3), the total error BEFORE dividing by pi² is at most

    b E_n(2,R_zeta,M_z,r)
        + 2 N E_n(b/N,R_v,M_v,r), N=16.                    (4)

The interval evaluation encloses the ideal tensor rule; adding (4) encloses the
integral. The Legendre/Gaussian remainder is standard quadrature theory, not a new
algorithm or Lean proof. The largest resulting ENTRY half-width over r=0,...,6 is
less than 4.71e-22. An operator-norm error around entry midpoints is bounded by the
maximum row sum of the entry radii, not by one entry radius alone.

An optional independent calculation integrates the angular variable analytically
using logarithms, then the ORIGINAL omega variable with mpmath at 70 digits.
All 21 numerical values fall in the rational enclosures; maximum deviation from
the interval midpoints is about 1.61e-35. That is a regression check, not the
justification of (4).

## 5. Computed moments and localization stress test

Midpoint displays (the stored JSON has rational interval endpoints):

| r | (L_r^(1))_11 | (L_r^(1))_12 | (L_r^(1))_22 |
|---|---:|---:|---:|
|0|8.567269636639e-7|6.636968245048e-9|5.300200598584e-10|
|1|1.161266724683e-6|8.285368011741e-9|7.079593333350e-10|
|2|1.679259903044e-6|1.084928152357e-8|1.007726199124e-9|
|3|2.614372217201e-6|1.508888871172e-8|1.544394318338e-9|
|4|4.399615821375e-6|2.255129220860e-8|2.561988066395e-9|
|5|7.982709674958e-6|3.649857923945e-8|4.593498215582e-9|
|6|1.549050722824e-5|6.402516058189e-8|8.833115621260e-9|

This cut lies at x=Omega²/omega² in [1,25/9], outside all three high-energy bands.
Our polynomial filters have a global sign proof, so they are nonpositive there.
For channel filters that combine a polynomial zero and a channel projection,
computed low-cut functionals are

    (-0.00461105935125, -0.01632470055385, -0.00408108408026).

Their TREE reference numerators are

    (0.000029296875, 0.00009765625, 0.000029296875).

The ratios of magnitudes are about 157.39, 167.16, 139.30. For the scalar degree-six
filters, the analogous ratios are about 89054, 106863, 89052. Narrow localization
amplifies a physically small continuum. Positivity of the density does not mean a
sign-changing band filter integrates it positively.

The leading-cut numerical subtraction penalties are below 6.69e-18 for channel
filters and 1.58e-13 for scalar filters. Those are far below the corresponding
reference numerators. This controls integration accuracy, not missing physics.

We deliberately DO NOT generate fictitious full data as tree+L^(1), subtract L^(1),
and call the returned tree bands a QFT result. That omits other one-loop pieces
by construction. The output is explicitly a TREE-REFERENCE margin diagnostic.
Actual full coefficients have not been measured or calculated here.

## 6. A radiative moment diagnostic

Set P(x)=prod_j(x-x_j). The tree reference obeys

    int P(x)² dSigma_tree,11 = 0.

But the calculated low cut alone gives

    int P(x)² dSigma_low,11^(1) = 2.760098880669263e-6,

with interval half-width below 6.51e-22. Its sign is robustly positive. This is a
computed leading-order violation of the tree-only annihilating-moment identity.
It does not determine the full one-loop coefficient sequence. For an EXACT
positive spectrum, the corresponding full functional is at least its exact
low-energy restriction; replacing that restriction by this leading calculation
still needs the remainder bound discussed next. Full unitarity can impose more
than moment positivity, as emphasized in Riembau (2212.14056).

## 7. What accuracy would make the low subtraction physically reliable?

Suppose a SEPARATE argument establishes

    ||A_exact(s,zeta)-A0(s,zeta)||_2 <= eta

on this entire low-energy rectangle, with no additional open states. Define
Amax=max ||A0||. Since each propagator sum is positive and maximized at s=s_max,
u=0, a rational bound is

    Amax <= tr A0(s_max,u=0) = 0.044420170600394764... .

Expanding (A0+E)^dagger(A0+E) gives

    ||A_exact^dagger A_exact-A0^T A0|| <= 2 Amax eta+eta².

Consequently,

    ||L_r^exact-L_r^(1)|| <= V_r(2 Amax eta+eta²),
    V_r <= [(Omega/a)^(2r+2)-1]/[16*pi²(2r+2)].             (5)

The volume bound uses beta<=1 and integrates omega^(-2r-3) exactly. It is
conservative. For a filter q and direction u the penalty is at most

    ||u||² sum_r |q_r| V_r (2 Amax eta+eta²).

An integer-square-root computation gives a safe eta reserving at most one quarter
of each tree reference numerator for this remainder, including numerical error.
For all three channel filters, eta around 4.23e-9 or smaller is sufficient under
this conservative envelope. The corresponding scalar-filter requirement is about
3.88e-11. These are REQUIREMENTS, not computed values of the true remainder.
`eta_is_proved_for_actual_QFT` is false in every output record.

Other errors in full EFT coefficients and in the remaining high-energy analysis
must also be included. An eta bound alone is not full knowledge of those inputs.
If new final states open below the cutoff, (5) additionally needs their amplitudes.

## 8. Weak coupling tradeoff, with exact scope

Under g->alpha*g and K->alpha²*K, tree moments scale as alpha² and this leading
cut as alpha^4. The ratio of the worst channel-filter light contribution to its
tree numerator is therefore

| alpha | ratio |
|---|---:|
|1/10|167.1649|
|1/100|1.671649|
|1/1000|0.01671649|

This is a calculation of the LEADING term, not a uniform or all-order perturbative
bound. Making alpha small reduces this relative contribution, but reduces the
absolute EFT signal and available experimental error margin too. Changing units
or rescaling observed channels is not the same as changing physical couplings.

## 9. Reproduction, provenance, and references

At the repository root:

    python -S -m unittest discover -s research/eft_crossing -v
    python -S research/eft_crossing/run_light_cut.py --out /tmp/light_cut_results.json

The new implementation contains 20 test methods, including 250 directed-arithmetic
controls, polynomial exactness of Gauss rules, different-order integration,
kinematic and PSD guards, threshold/normalization checks, alpha scaling, propagation
budgets, and explicit non-claims about uncomputed full-QFT errors. The existing
`multistate_lower.py` is reused unchanged at blob
`4f53ab5b2734d6b57ae10560a9d8f8657f6b04b9`.

Primary references for established inputs:

- de Rham, Melville, Tolley, Zhou, *Positivity Bounds for Scalar Theories*,
  arXiv:1702.06134: exact-amplitude positivity assumptions and subtractions.
- Ye, He, Gu, *Positivity Bounds in Scalar Effective Field Theories at One-loop
  Level*, arXiv:2408.10318: why all same-order contributions and interference must
  be retained; a positive cut is not a positivity claim for each Wilson coefficient.
- Riembau, *Full Unitarity and the Moments of Scattering Amplitudes*,
  arXiv:2212.14056: constraints beyond the positive-moment relaxation.
- NIST DLMF Section 3.5(v), https://dlmf.nist.gov/3.5 : Gaussian quadrature remainder.

The arithmetic and detailed bounds here are our explicit calculation for the
specified model. They are not independent peer review, proof-assistant validation,
or a claim that the standard cut or quadrature mechanisms are new.
