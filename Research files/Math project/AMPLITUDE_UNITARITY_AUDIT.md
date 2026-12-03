# The unavoidable imaginary correction and a phase-aware EFT error budget

Research calculation, 9 September 2026. Parent research commit:
`7a63eebe3f0d90a5b65aa21adb261a82acd8b1ac` in Spectral Witness PR #6.

**Completed in this addition:** the leading imaginary part of the on-shell
amplitude on the low-energy physical rectangle, including its angular dependence;
an exact-unitarity necessary lower bound on the distance from the fixed real tree
amplitude; and a substantially less conservative, phase-separated propagation of
amplitude uncertainty into the spectral subtraction.

**Not completed:** the real renormalized one-loop amplitude, a bound on the
higher imaginary correction, full interacting EFT coefficients, or a full-QFT
spectral certificate. The new inequality is conditional on a unitary scattering
theory with the external-state conventions of `COMMON_SPECTATOR_DISPERSION.md`.
It is not a construction of such a theory. No new Lean theorem or claim of
worldwide mathematical/physics novelty is made.

## 1. The physical question and unchanged parameters

`LIGHT_CUT_CALCULATION.md` calculated the leading low-energy spectral integrals
and derived a conservative SUFFICIENT uniform-amplitude target of about
4.233254145e-9 for the three channel filters. It did not assert that the actual
amplitude satisfies that target. We now test whether any exact unitary amplitude
could satisfy it at the fixed benchmark point.

Use the same renormalized tree reference A0, all exchange/contact interference,
equal on-shell light masses m^2=3/10, cutoff Omega=1, alpha=1/10 and kappa=1/8.
The low interval is s in [6/5,8/5]. The only open final states are the two chi-phi
channels, under the previously stated spectrum and symmetry assumptions.

Write beta=sqrt(1-4m^2/s), 0<=beta<=1/2, and zeta=cos(theta), -1<=zeta<=1.
The exact heavy mass parameters and coupling matrices are those in
`light_cut.benchmark_model()`. They are not measured collider inputs. All results
below refer to this fixed real reference amplitude and normalization.

## 2. Calculate the complete leading imaginary amplitude, not just its integral

Define real symmetric matrix Legendre coefficients

    B_l(s) = (1/2) integral_-1^1 P_l(t) A0(s,t) dt,
    A0(s,zeta) = sum_l (2l+1) B_l(s) P_l(zeta).

For incoming and outgoing unit directions n_i,n_f, n_i.n_f=zeta, the two-body
unitarity cut at order alpha^4 gives

    Im A1(s,zeta) = beta/(64 pi^2) integral_S2
             A0(s,n_f.n) A0(s,n.n_i) dOmega_n.                 (1)

The factor follows from the same distinguishable-particle phase space as the
previous forward formula. Both available intermediate flavor channels are summed
by the matrix product. This is NOT an elementwise square. Different coupling
matrices need not commute.

Legendre addition and orthogonality give

    (1/(4pi)) integral_S2 P_l(n_f.n) P_m(n.n_i) dOmega_n
       = delta_lm P_l(zeta)/(2l+1).

Consequently,

    Im A1(s,zeta) = beta/(16pi) sum_l (2l+1) B_l(s)^2 P_l(zeta). (2)

At zeta=1 this returns exactly

    Im A1(s,1) = beta/(32pi) integral_-1^1 A0(s,t)^T A0(s,t) dt. (3)

Equation (2) includes all one-loop imaginary contributions on this interval,
because there are no other on-shell intermediate states there. Real local
counterterms and stable external-leg normalization do not add an absorptive part
at this order. It does not supply the real one-loop part. In particular, neither
(2) nor a partial dispersive integral reconstructs the complete virtual amplitude
without the other cuts, subtraction/renormalization data and same-order terms.
The matrix in (2) need not be PSD away from the forward direction; only (3) has
that implication.

### 2.1 Uniform, exact-arithmetic computational remainder

Let omega=s-2m^2, b=(s-4m^2)/2, D_j=M_j^2, a_j=D_j+b. The angular tree amplitude is

    A0(s,zeta) = sum_j G_j[1/(Delta_j-omega)-2/Delta_j
                             +1/(a_j+b zeta)].

Only the last reciprocal is expanded. For r_j=b/a_j<1,

    1/(a_j+b zeta) = (1/a_j) sum_(n=0)^N (-r_j zeta)^n + remainder,

and uniformly on [-1,1] the amplitude operator error is at most

    e_N(s) = sum_j tr(G_j) r_j^(N+1)/(a_j(1-r_j)).             (4)

Let A_N denote that exact matrix polynomial. The Legendre integrals of A_N are
rational and are evaluated by integrating monomials, without fitting a numerical
partial-wave spectrum. If M0(s) bounds sup_zeta ||A0(s,zeta)||_2, the sphere
convolution error is at most

    ||Im A1-Im A1,N||_2 <= beta/(16pi) [2M0 e_N+e_N^2].      (5)

This follows by expanding the difference of the TWO matrix products in (1),
using submultiplicativity and the sphere's area 4pi. M0 is bounded by the trace of
the positive tree matrix at the maximal real corner (s,u=0). The same scalar
propagator factors are positive throughout the physical rectangle.

N=20 gives small rational tails; pi and all interval operations use the existing
outward dyadic arithmetic. A separately implemented forward Gauss/Cauchy integral
checks (3). Exact tests additionally compare the Legendre convolution against a
sphere integral calculated by independent monomial and azimuthal integration,
including noncommuting coefficient matrices.

## 3. Actual imaginary-amplitude values

At s=8/5, beta=1/2, the midpoints are:

| zeta | (Im A1)_11 | (Im A1)_12 | (Im A1)_22 |
|---|---:|---:|---:|
| -1 | 1.769115614089578e-5 | 2.123468788565704e-7 | 1.235363260420563e-8 |
| 0 | 1.769548574200224e-5 | 2.123019299401706e-7 | 1.235649068858469e-8 |
| 1 | 1.769984404424856e-5 | 2.122567945193218e-7 | 1.235936579736048e-8 |

At this energy the N=20 operator remainder bound in (5) is below 1.80e-27.
The independent forward quadrature's entry half-width is below 5.88e-26; the
intervals overlap for all three independent entries. These errors are errors in
evaluating the LEADING coefficient, not bounds on the exact amplitude's remaining
perturbative expansion. The full JSON also records three physical energies.

## 4. An exact-unitarity obstruction to the previous uniform target

The following necessary bound does NOT identify the leading cut with the exact
absorptive amplitude and does NOT assume higher loop corrections are negligible.
It is a direct conditional implication of the exact optical theorem.

Fix an energy and suppose an exact amplitude obeys

    sup_zeta ||A(s,zeta)-A0(s,zeta)||_2 <= eta.               (6)

Let E=A-A0, and choose the first incoming channel e1. Define the computed tree
quadratic functional

    r0(s) = beta/(32pi) integral_-1^1 ||A0(s,zeta)e1||^2 dzeta.

Unitarity, retaining at least these two intermediate channels, implies

    Im A11(s,1) >= beta/(32pi) integral ||(A0+E)e1||^2
                >= r0(s) - beta M0(s) eta/(8pi).             (7)

For the second inequality, discard the nonnegative ||E e1||^2 term and bound the
cross term by 2M0 eta pointwise on an interval of length two. Additional final
states cannot weaken this lower bound.

Because A0,11(s,1) is real, (6) also implies Im A11(s,1)<=eta. Hence

    eta >= r0(s) / [1+beta M0(s)/(8pi)].                    (8)

A rational lower enclosure of r0 and upper enclosure of the denominator make (8)
a finite check. At s=8/5, the implemented necessary lower bound is

    eta >= 1.768421630396334...e-5.                           (9)

The previous sufficient target was about 4.233254144955e-9. The new lower bound
is more than 4177 times that target. Thus NO exact unitary amplitude can satisfy
that particular uniform-complex-error target about this fixed real A0.

This does NOT prove the actual subtraction inaccurate at that scale. The old
requirement was sufficient, not necessary, and used a conservative worst-case
propagation. It does not rule out spectral inference, correlated error bounds,
a different physical coupling, or a better complex reference amplitude. Scheme
changes that alter the definition of A0 require a new comparison. Real finite
counterterms cannot evade (8) while leaving the same real reference fixed.

## 5. Why this need not destroy the subtraction: preserve real and imaginary parts

For a REAL channel vector u, write

    A = A0 + R + i J,
    R = Re A - A0, J = Im A.

Then exactly,

    ||Au||^2 - ||A0 u||^2
       = 2 (A0 u).(R u) + ||R u||^2 + ||J u||^2.            (10)

The imaginary part does not interfere linearly with a real tree amplitude in this
real projected quadratic form. This statement must not be replaced by a false
matrix identity: A^dagger A also contains the imaginary commutator of its real
and imaginary parts when the matrices do not commute. That commutator vanishes
in a real-vector quadratic form (and the physical integrated symmetric channel
block has the previously derived reality property).

Write J=I1+S, where I1 is the now calculated leading imaginary amplitude. Suppose
SEPARATE estimates establish, on the entire rectangle,

    ||R||_2 <= r,   ||S||_2 <= j.                            (11)

Directional versions for the particular u suffice as well. Let b_u(beta) bound
||A0 u||/||u|| and i_u(beta) bound ||I1 u||/||u||. Then (10) gives

    | ||Au||^2 - ||A0u||^2 |
       <= ||u||^2 [2b_u r+r^2+(i_u+j)^2].                  (12)

These are conditional bounds. The calculation DOES NOT establish (11) for the
physical theory. In particular setting j=0 in a budget chart is a conditional
slice, not a claim that all imaginary higher orders vanish.

The known square I1^T I1 is of order alpha^8. It is one positive contribution to
the optical expression at that order, not the complete correction at that order.
The uncomputed real correction interferes at order alpha^6 and cannot be omitted
when making a perturbative physical claim.

## 6. Keep the correlated moment combination inside the energy integral

For the low-cut interval all target bands and filter zeros lie below x=1. Our
factorized localization polynomials q therefore obey q(x)<0 on the low interval
x in [1,(Omega/(2m^2))^2]. We propagate the functional

    K(q,u) = sum_r q_r u^T L_r u

as ONE integral, rather than assigning independent worst-case errors to each L_r.
With a=2m^2 and omega=a(1+beta^2)/(1-beta^2), the positive weight, after bounding
or integrating the angle over its length two, is

    dW_u(beta) = ||u||^2 (Omega/a)^2
       beta^2(1-beta^2)/(4pi^2(1+beta^2)^3)
       [-q(Omega^2/omega(beta)^2)] d beta.                  (13)

The pointwise tree bound uses f_j,max(beta)=1/(Delta_j-omega)+1/(Delta_j+a)-2/Delta_j:

    b_u(beta) <= sum_j f_j,max(beta) ||G_j u||/||u||,
    M0(beta) <= sum_j f_j,max(beta) tr G_j,
    i_u(beta) <= beta M0(beta)b_u(beta)/(16pi).             (14)

The last inequality follows directly from the sphere convolution (1), so it bounds
I1 at all physical angles, not only the nine evaluated sample points.

Define upper bounds on four positive integrals

    W = integral dW_u, B = integral b_u dW_u,
    I = integral i_u dW_u, J2 = integral i_u^2 dW_u.

The new joint functional-error bound is

    |K_exact-K_leading| <= 2r B + (r^2+j^2)W + 2j I + J2.  (15)

It retains both channel dependence and energy dependence. No statistical
independence of coefficient errors is asserted. This is a deterministic treatment
of their shared amplitude origin.

### 6.1 Rational positive-integral bounds, without a guessed quadrature error

The executable partitions beta in 256 equal panels [l,u]. All f_j,max, b_u and i_u
are increasing and nonnegative. For x>=1, -q(x) is an increasing product of
positive squared distance factors, so -q(x(beta)) decreases with beta. On one
panel, bound beta^2 by u^2, 1-beta^2 by 1-l^2, (1+beta^2)^(-3) by (1+l^2)^(-3),
and -q by its value at l. Evaluate b_u,i_u at u and multiply by panel length.
Sum these upper rectangles. The square roots in ||G_j u||/||u|| and pi have
rational enclosures; sums round outward to the dyadic grid.

These are upper bounds on the whole real intervals. No sampled smoothness or
uncomputed derivative bound is used. Refinement improves them. The scalar
volume can also be bounded by beta_max/(32pi^2) times the exact polynomial
integral of -q on [1,(Omega/a)^2]; the energy-resolved method is much tighter.

## 7. Quantified new accuracy requirements, not claimed physical error bounds

Reserve one quarter of each positive TREE reference numerator for the low-cut
subtraction. Deduct the existing integration-error penalty. Solving (15) gives
the following conditional slices (j=0):

| Channel-filter band | Old uniform complex target | New real-error slice | Slice ratio |
|---|---:|---:|---:|
| Left | 5.58248e-9 | 2.46372e-6 | 441.33 |
| Middle | 4.23325e-9 | 2.36323e-6 | 558.25 |
| Right | 5.07990e-9 | 2.83571e-6 | 558.22 |

The ratio compares DIFFERENT error contracts, not two actual correction estimates.
The first demands smallness of the full complex correction; the second treats
the calculated leading imaginary part explicitly and is conditional on the
specified residual imaginary error. It is not an experimental resolution gain.

A NONZERO joint requirement also fits all three channel filters:

    ||Re A-A0||_2 <= 1e-6,
    ||Im A-I1||_2 <= 1e-5,                                (16)

on the whole rectangle. Under (16), (15) spends respectively less than 41.27%,
43.02%, and 35.85% of the reserved quarter-margins, excluding the separately
accounted tiny numerical subtraction errors. These bounds are not yet proved
for the actual model. The output says so explicitly.

The upper bound J2 for the known imaginary-square contribution alone occupies
less than 0.002% of each channel filter's reserved quarter-margin. This is why
the unavoidable imaginary amplitude does not, by itself, doom the subtraction.
The looser scalar filters require real errors around 1.3e-8 in the j=0 slice;
the proposed rectangle (16) FAILS their budget check, and that failure is reported.
It is not an impossibility result for all possible scalar witnesses.

No tree-plus-selected-cut data are manufactured and certified as exact QFT
coefficients. The full high-energy coefficient estimates and their errors are
still missing. This remains a tree-reference sensitivity/accuracy calculation.

## 8. What the next virtual calculation must actually include

The full real one-loop amplitude in the chosen renormalized parameters still
requires the same-order bubble, vertex, propagator/mixing, box and external-leg
normalization contributions, with a fully specified finite counterterm scheme.
The leading imaginary calculation does not fix those subtraction data. A real
one-loop answer would still leave a higher-order remainder to bound or measure.

The next task is therefore NOT to prove the excluded 4.23e-9 full-complex norm
bound. It is to calculate a real correction and compare it with (15), while
controlling the residual imaginary part about I1. A parameter change or a
loop-improved central reference must be propagated into the existing coefficient
and spectral budgets; it is not permission to assume the tree bands reappear.

## 9. Reproduce and provenance

At the repository root:

    python -S -m unittest discover -s research/eft_crossing -v
    python -S research/eft_crossing/run_amplitude_unitarity.py --out /tmp/amplitude.json

The new module has 21 test methods: exact noncommuting sphere-convolution controls,
Legendre moments, geometric amplitude tails, two independent forward enclosures,
several partial-wave truncations, threshold/alpha/channel limits, the exact-unitarity
floor on algebraic unitary controls, real/imaginary separation, positive-integral
bounds, domain rejection, and explicit rejection of claims about uncomputed physics.
The exact algebraic unitary controls are not offered as local QFT examples.

Reused code, unchanged Git blob fingerprints:

- light_cut.py: e1c6ad09f7ca51f383b983695d9db70987dce6a1
- run_light_cut.py: 7e9eadb849c3f31e20a4410f47eb1bc2135fe767
- multistate_lower.py: 4f53ab5b2734d6b57ae10560a9d8f8657f6b04b9

The exact identities, estimates and numerical values in this note are this
project's derivation. The following primary sources provide the established
physics/mathematical context; none asserts this benchmark's numerical conclusion:

- Riembau, *Full Unitarity and the Moments of Scattering Amplitudes*,
  arXiv:2212.14056, especially the distinction between PSD moments and nonlinear
  unitarity. https://arxiv.org/html/2212.14056
- Ye, He, Gu, *Positivity Bounds in Scalar Effective Field Theories at One-loop
  Level*, arXiv:2408.10318v2, including same-order interference and matching.
  https://arxiv.org/html/2408.10318v2
- NIST DLMF 14.30.8-9, spherical-harmonic orthogonality and addition theorem.
  https://dlmf.nist.gov/14.30

Finite computation is not independent peer review, a proof-assistant verification,
or evidence of novelty of these standard unitarity and error-propagation mechanisms.
