# Crossing, unitarity, and spectral cuts for the actual EFT channel basis

Research derivation for review. This note completes the channel/crossing step
left conditional in `DISPERSIVE_EXTENSION.md` at commit
`47565e99d1c8fa4ce95bc7d72095028f2da090c9`. It also narrows the earlier claim about
transferring an information obstruction to exact interacting QFTs.

Status: written conditional physics derivation and exact arithmetic controls.
Not Lean-formalized, independently refereed, experimentally calibrated, or an
established novelty claim. No loop amplitude or collider dataset is computed.
The derivation uses standard scalar crossing, unitarity, and dispersion inputs;
our contribution here is specifying them for the actual channel block and
composing them with the existing finite-data lower certificates.

## 1. Physical assumptions and what is not assumed

Use stable, self-conjugate spin-zero external particles chi, phi_1, phi_2,
with the SAME physical pole mass m>0 and common relativistic LSZ normalization.
For a fixed center-of-mass energy and momenta, the incoming channel states are

    |a> = |chi(p) phi_a(-p)>, a=1,2.

They have identical kinematics and phase-space normalization. Treat arbitrary
coherent superpositions of the phi labels as allowed external states.

These are assumptions about asymptotic particles, not merely equal bare masses.
The arbitrary g_j couplings in RESEARCH.md do not protect phi mass degeneracy
against radiative corrections. Degenerate renormalized pole masses and a residue-
normalized basis must be imposed (or protected in an appropriate enlarged model).
Unequal-mass channels require a new kinematic derivation; no such extension is
claimed here.

Assume the exact scattering theory has a unitary S matrix, scalar crossing,
Hermitian analyticity, and fixed-t=0 analyticity with a mass gap and sufficient
large-complex-energy boundedness for TWO subtractions. In particular assume that
the large contour in the twice-subtracted Cauchy formula vanishes. No massless
forward exchange is allowed. Known first-sheet subthreshold poles must be retained
explicitly or subtracted with a stated error. For simplicity, below we work with
no unremoved subthreshold poles and cuts starting at the light-pair threshold.

A classically bounded-below potential is NOT a proof of a nonperturbative UV
completion satisfying these assumptions. The renormalizable scalar model on this
branch is a tree-level example, not an existence proof for that exact S matrix.

## 2. The actual crossing operation closes on the two-channel block

Define A_ab(s,t) for chi(p1) phi_a(p2) -> chi(p3) phi_b(p4), with

    s+t+u=4m^2, nu=(s-u)/2=s-2m^2+t/2.

Use all-incoming momenta q=(p1,p2,-p3,-p4). The field labels are
(chi,phi_a,chi,phi_b). Interchanging slots 1 and 3 exchanges two identical real
bosonic chi fields. Momentum conservation gives

    (q3+q2)^2=(q1+q4)^2=u,   (q3+q1)^2=t.

Thus crossing/Bose permutation gives the analytic identity

    A_ab(s,t)=A_ab(u,t), or A_ab(nu,t)=A_ab(-nu,t).          (1)

There is no flavor rotation, fermion sign, helicity phase, or hidden conjugate
channel: the crossed particle is the common self-conjugate scalar chi.

In the ordered component vector (A11,A12,A21,A22), this crossing matrix is I4.
Crossing slots 2 and 4 instead gives

    A_ab(nu,t)=A_ba(-nu,t).

Its component matrix is

    X_phi = [[1,0,0,0], [0,0,1,0], [0,1,0,0], [0,0,0,1]].

Combining with (1) yields A=A^T. On independent components (A11,A12,A22),
crossing is I3. This derivation applies to the full amplitude under the assumptions,
not just to the two tree propagators.

### Why this does not prove positivity for arbitrary channel rearrangements

On a general two-particle tensor R_(ij,kl), crossing 1<->3 acts as
R_(ij,kl) -> R_(kj,il), a partial transpose. It is not a positive map in general.
For example let R=v v^T with v=(1,0,0,1) in the ordered pair basis
(00,01,10,11). R is PSD, but after this index exchange

    X(R)=[[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]].

For w=(0,1,-1,0), w^T X(R)w=-2. Even R+X(R) has this negative quadratic form.
This is an algebraic obstruction, not a purported physical amplitude example.

In contrast, in the fixed-spectator block R_(chi a,chi b), crossing the first
index pair fixes the block exactly. Crossing the other pair transposes it; a
transpose of a Hermitian PSD matrix is PSD too. The common spectator is doing
real work. This is consistent with established factorized-state positivity,
not a proof that it supplies the strongest positivity bounds of a full multifield EFT.

## 3. Optical-theorem derivation of the positive matrix

Write S=1+iT. S^dagger S=1 gives

    (T-T^dagger)/(2i) = T^dagger T/2.

Restrict the incoming states to |a>, but sum/integrate over ALL allowed final
states X with their physical phase space. With a common normalization,

    rho_ab(s) = Abs A_ab(s,0)
              = (1/2) sum_X integral dPhi_X T_(X a)^* T_(X b).  (2)

Therefore, for any complex vector c,

    c^dagger rho(s)c
       = (1/2) sum_X integral dPhi_X |sum_a T_(X a)c_a|^2 >=0.

This is a Gram matrix, not an entrywise sign restriction. Off-diagonal entries
can be negative. By (1) and the other scalar crossing, A is symmetric. Hermitian
analyticity then makes rho a real-symmetric PSD matrix on this channel block,
matching the existing real certificate contract. Abs denotes (A-A^dagger)/(2i);
only after these symmetry conditions may it be identified with entrywise Im A.

Positivity is a statement about the FULL absorptive amplitude. An arbitrary
finite-order truncation of a loop series, an interference contribution, or the
quantity rho_full-rho_SM need not separately be PSD.

## 4. Both cuts, subtraction constants, and the exact normalization

At t=0, put omega=s'-2m^2 for a physical positive-cut energy; reserve t for
momentum transfer, not the integration variable. The light two-body threshold is

    s_th=4m^2, omega_0=2m^2.

Set rho(omega)=Abs A(s'=2m^2+omega,0). Crossing and Hermitian analyticity give
Disc A(-omega)=-Disc A(omega)=-2i rho(omega), with the sheets specified by
A(-omega+i0)=A(omega-i0).

The twice-subtracted Cauchy representation has subtraction polynomial
A(0)+nu A'(0). Evenness sets A'(0)=0. The positive and negative cuts give

    A(nu)-A(0)
      = (nu^2/pi) integral_(omega_0)^infinity
           rho(omega)/omega^2 [1/(omega-nu)+1/(omega+nu)] d omega
      = (2nu^2/pi) integral_(omega_0)^infinity
           rho(omega)/[omega(omega^2-nu^2)] d omega.        (3)

A(0) is not assumed zero or equal to its tree value; it is subtracted. Known
pole pieces must also be included in this operation when present. A theory
requiring more subtractions does not automatically satisfy (3).

Choose a FIXED reference Lambda with Lambda^2<=omega_0 and define

    z=nu^2/Lambda^4, x=Lambda^4/omega^2,
    dSigma = pushforward[(Lambda^4/pi)rho(omega)d omega/omega^3].

Then for |nu|<omega_0,

    F(z)=Lambda^4[A(nu)-A(0)]/(2nu^2)
        = integral dSigma(x)/(1-zx),
    C_r=integral x^r dSigma(x)
       =(Lambda^(4r+4)/2)[nu^(2r+2)]A(nu).                 (4)

The limit at nu=0 is removable. The measure is finite when the second Taylor
coefficient exists; its support is contained in [0,1]. Expanding the kernel is
justified by uniform convergence on smaller analytic disks and the finite trace
measure. Delta functions can be treated as spectral measures, not ordinary
densities, wherever actual stable poles are allowed.

For the algebraic zero-width test rho=pi gg^T delta(omega-Delta), equations
(3)-(4) return

    A(nu)-A(0)=gg^T[1/(Delta-nu)+1/(Delta+nu)-2/Delta],
    x=Lambda^4/Delta^2, W=Lambda^4 gg^T/Delta^3.

This fixes the factor of two unambiguously. In RESEARCH.md the heavy mediators
have M>2m and nonzero chi-phi couplings: they can decay and are NOT stable poles
of the exact interacting amplitude. The delta-function regression is the tree/
zero-width limit, not a claim of stable heavy particles above an open decay channel.

## 5. Light cuts are present even with a heavy tree spectrum

The scalar Lagrangian has the simultaneous sign symmetries
(chi,S_j)->(-chi,-S_j) and (phi_1,phi_2,S_j)->(-phi_1,-phi_2,-S_j).
The chi-phi channel has the joint charges of chi phi, and its lightest ordinary
continuum is a chi-phi pair. Assume no lower bound state or unremoved pole in
this sector. With stable physical masses m this gives omega_0=2m^2.

The first perturbative cut already exhibits the issue. For the contribution of
light two-particle intermediate states, with standard invariant-amplitude
normalization and beta(s)=sqrt(1-4m^2/s),

    rho_ab^(one loop)(s)|_(two light particles)
       = beta(s)/(32pi) sum_c integral_(-1)^1 dzeta
           A_tree,ca(s,zeta)^* A_tree,cb(s,zeta).           (5)

This follows by inserting tree amplitudes into (2), with
integral dPhi_2=beta/(8pi). It is a cut formula, NOT a computation of the real
one-loop amplitude, counterterms, or an angular error budget.

For the branch's contact choice K0=0, at threshold

    A_tree(4m^2,0)
       = sum_j [8m^4/(Delta_j(Delta_j^2-4m^4))] g_j g_j^T. (6)

For Delta_j>2m^2 these coefficients are positive. Nonzero couplings generally
produce a nonzero light cut immediately above threshold, despite A_tree(0,0)=0.
Near threshold (5) is beta/(16pi) times A_thr^T A_thr at leading order.
Consequently the heavy-pole gap cannot serve as the analytic threshold of the
FULL amplitude after interactions are included.

Example of the scale issue: m^2=1/4 and Lambda^2=1 give
omega_0=1/2 and x_max=(Lambda^2/omega_0)^2=4, not 1.
The previous tree support [0,1] is not retained automatically.

## 6. Two valid light-spectrum treatments, plus a useful special case

### 6.1 Keep the full spectrum

Choose Lambda^2<=omega_0. Then (4) includes all light and heavy spectral weight
on [0,1]. A lower band certificate is valid, but its target is an energy band of
the FULL absorptive spectrum. High-energy states made of the light particles can
occupy that band. Positive weight is not by itself evidence of a new elementary
particle or a BSM contribution.

If instead a heavy normalization is kept, the full support is [0,x_max], with
x_max explicitly enlarged. Do not silently discard x>1. The localized polynomial
filters in MULTISTATE_LOWER_BOUND.md have a GLOBAL real-line sign proof. Their
individual lower-bound inequality therefore remains valid even on this larger
support, provided the required moments are finite. Other witnesses, such as SOS
certificates that use x(1-x)>=0, do NOT have this extension automatically.
The old fixed-center scaling and physical measurement interpretation must not
be assumed invariant under a change of normalization.

### 6.2 Restrict the exact spectral integral by energy

Fix Omega>omega_0 (dimension mass squared) and set Lambda^2=Omega. Define

    I_low(nu)=(2nu^2/pi) integral_[omega_0,Omega)
                 rho(omega)/[omega(omega^2-nu^2)] d omega,
    B_high(nu)=A(nu)-A(0)-I_low(nu).

The high-energy integral includes [Omega,infinity). Define its normalized
coefficients by

    C_r^high = Omega^(2r+2)/2 [nu^(2r+2)]A(nu) - L_r,
    L_r = Omega^(2r+2)/pi integral_[omega_0,Omega)
                      rho(omega)/omega^(2r+3) d omega.    (7)

Then C_r^high=int_[0,1] x^r dSigma_high(x), with
x=Omega^2/omega^2 and dSigma_high positive by restriction of the EXACT measure.
This is the energy-cut version of improved positivity. It is NOT a subtraction
of an arbitrary SM model at all energies. Every high-energy light-particle
continuum above Omega remains in Sigma_high.

If normalized coefficient estimates Y_r have error e_r and the low-energy
integrals have estimates Lhat_r with certified errors delta_r, then

    Chat_r=Y_r-Lhat_r,
    ||Chat_r-C_r^high||_2 <= e_r+delta_r.                   (8)

The corresponding scalar-only statements use absolute values. Any pole-
subtraction, matching, renormalization, truncation, or measurement uncertainty
also belongs in the input error set. Correlations can be retained with the
previous joint-uncertainty machinery; the norm triangle bound in (8) is conservative.

The numerical matrices Chat_r need NOT themselves be PSD. Positivity is a property
of the unknown true restricted measure; clipping Chat_r to a PSD cone is not part
of the theorem. The error of Lhat must be established by a calculation or data.
This note DOES NOT supply physical low-energy loop integrals or their errors.

For a filter q(x) and projection u, (8) gives the existing bound with penalty

    ||u||^2 sum_r |q_r|(e_r+delta_r),

rather than pretending the subtraction is exact. This is implemented and tested.

## 7. What now transfers to interacting EFTs

Under Sections 1-4, a true forward amplitude supplies the real PSD moments used
by the polynomial lower certificate. Loops and continua need no separate error
budget merely for the EXACT structural identity (4): they are in the measure.
If the coefficients are only approximated by a finite EFT/loop calculation, its
errors still need bounds. Exact structure is not exact knowledge of inputs.

Thus a positive witness computed from valid full-amplitude (or energy-restricted)
coefficient estimates is a conditional spectral-support theorem for the interacting
amplitude. It does not require a fixed state count or a zero-width approximation.
The angular identity T0=int sqrt(x)dSigma remains specific to scalar tree exchange;
(1)-(4) do not establish it at loop level or for general intermediate spin.

### Necessary correction to the old upper-bound interpretation

The earlier dispersive note said the atomic countermodels automatically extend
the information obstruction to interacting spectra. This is true ONLY in the
positive-measure relaxation. It is NOT an all-order QFT impossibility theorem.

PSD of rho is only one consequence of unitarity. Full unitarity also ties the
absorptive part to scattering amplitudes nonlinearly, including the light-cut
contribution (5). Assigning an arbitrary positive density and inserting it into
(3) does not prove that it is the S matrix of a local unitary QFT. Pure heavy deltas
coupled to open light channels in particular are not exact interacting spectra.

Our lower certificates apply to every positive measure and hence to the smaller
physical class if the mapping assumptions hold. To obtain a matching UPPER law
for exact QFTs we still need TWO actual interacting theories (or a controlled
family) whose FULL coefficient differences have the required h,kappa scaling.
The existing tree realizations and finite positive countermodels do not do this.
Accordingly the completed h^(2k-2)(h^2+kappa^2) TWO-SIDED theorem remains a theorem
of its declared moment class, with a tree-level realization and a conditional
full-amplitude LOWER implication. No all-loop minimax law is asserted.

## 8. Exact computational controls and synthetic spectral-cut replay

`dispersion.py` implements exact index-crossing operations, optical Gram controls,
normalization identities, support endpoints, synthetic continuum integrals, and
IR subtraction with both budgets required. These finite controls are not a proof
of crossing, analyticity, or unitarity for a physical theory.

`run_dispersion.py` combines the k=3 baseline with the continuous PSD density
(1/100)(1,1/3)^T(1,1/3) dx on x in [1,4]. This is explicitly SYNTHETIC spectral
data, not a computed one-loop density or a claimed exact QFT. Its moments are
integrated exactly. Nonzero rational measurement and IR-estimation perturbations
are bounded separately by 10^-13 per order. Their combined budget is 2*10^-13.
The unchanged polynomial certificate applied after subtraction gives positive
trace-weight bounds in all three high-energy bands. The same filters on the
unsubtracted moments give negative bounds (inconclusive, NOT a countermodel).
No physical correction margin is claimed from this manufactured IR estimate.

## 9. Sources, provenance, and next physical obligation

Primary literature checked for the outside-context derivation:

- X. Li et al., *Positivity in Multi-Field EFTs*, arXiv:2101.01191, equations
  (1)-(4): four-index crossing, optical-theorem generators, low-energy subtraction;
  factorized external-state bounds do not exhaust the full multifield cone.
  https://arxiv.org/html/2101.01191
- C. de Rham et al., *Positivity Bounds for Scalar Theories*, arXiv:1702.06134,
  unitarity/analyticity discussion and dispersion construction: mass gap, pole
  subtraction, twice-subtracted bounds on exact amplitudes.
  https://arxiv.org/html/1702.06134
- S.-L. Wan and S.-Y. Zhou, *Matrix moment approach to positivity bounds and UV
  reconstruction from IR*, arXiv:2411.11964: matrix moments and the nontrivial
  crossed contribution in generic multifield inverse-EFT problems.
  https://arxiv.org/html/2411.11964v1

The fixed-spectator specialization, threshold diagnostic, and budget bookkeeping
above are derived here, not quoted as theorems of those papers. Their mathematical
originality is not established. The lower filter used in the replay is the
repository's existing `multistate_lower.py`; its formula is unchanged.

The next unresolved physical calculation is a controlled low-energy absorptive
integral (or a measured one) in a stated renormalized model, with a simultaneous
coefficient-error budget. Alternatively, retain the full light spectrum and use
valid full-amplitude coefficient errors. For a sharp ALL-ORDER information limit,
a physical pair of completions must additionally be constructed and controlled.
