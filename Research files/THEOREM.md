# Conditional spectral certificates from incomplete linear observations

Research implementation, 8 September 2026 (US Eastern). Written proof and exact
rational regression tests. Not peer reviewed, not a Lean theorem, not a proof of
Python correctness, and not an experimental CMS spectral result. The general
mechanism is established moment/convex weak duality, not a new mathematical
framework invented by this project.

## 1. What has changed

The earlier quantum benchmark allowed invertible re-expression of an already
specified vector of measured moments. Here the observation operator may be
rectangular, rank deficient, and redundant. Unknown moment entries are not
replaced by zero. Bounded and unrestricted nuisance directions are explicit.

An earlier conversation claimed that spectral certifiability was equivalent to
a target vector lying in the row space of the observation matrix. That is too
strong. Row-space membership characterizes exact linear representation on an
UNCONSTRAINED vector space, not all bounds obtainable on its positive-measure
subset. The checker below also uses global polynomial inequalities and so can
certify functionals not in that row space. A counterexample is in Section 7.

## 2. Fixed conventions and assumptions

Let Sigma be a finite real-symmetric positive-semidefinite 2-by-2 matrix-valued
Borel measure supported on X=[0,1]. It may have any number of atoms and/or a
continuous part. Define C_r=integral x^r dSigma(x), 0<=r<=d. Coordinates are

    m = (C_0,11, C_0,12, C_0,22, ..., C_d,11, C_d,12, C_d,22).

Thus N=3(d+1). There is just ONE independent off-diagonal coordinate. For a
coefficient vector q with triples (a_r,b_r,c_r), define

    Q_q(x) = sum_r x^r [[a_r,b_r/2],[b_r/2,c_r]].

Then q^T m = integral tr(Q_q(x) dSigma(x)). The factor 1/2 in Q, or equivalently
the factor 2 on a cross-coordinate coefficient, is essential.

Let R be any real n-by-N matrix; full rank, injectivity and complete moments are
not required. Let b be a known offset, B unrestricted nuisance directions, and
S bounded nuisance directions. Compatibility means that there exist nu, alpha,
and e with

    b + Rm + B nu = y_hat + e + S alpha,
    e^T Gamma^{-1} e <= rho^2,  ||alpha||_infinity <= 1,
    nu unrestricted, Gamma positive definite, rho>=0.                 (1)

Gamma is a declared uncertainty SHAPE. Calling it a covariance or assigning a
coverage probability requires a separate statistical argument. The theorem is
conditional on (1), the positive representation, and a correct response map.
Source normalization, physical matching, nonlinear terms and model discrepancy
are not verified by an algebraic certificate.

## 3. Basic observable dual bound

Choose z in R^n such that B^T z=0. Let Q_z=Q_(R^T z). Pairing (1) with z gives

    integral tr(Q_z dSigma) = z^T(y_hat-b) + z^T e + z^T S alpha.

Cauchy-Schwarz in the Gamma metric and box duality imply

    integral tr(Q_z dSigma)
       >= z^T(y_hat-b) - rho sqrt(z^T Gamma z) - ||S^T z||_1.        (2)

The same expression with both penalties added is an upper bound. This proof
allows z to have been proposed using the data; all bounds hold on the same
simultaneous deterministic uncertainty event. It does not make a pointwise
standard-error estimate into that event.

Unrestricted nuisance cancellation is required by this route. If B^T z is
nonzero, an unrestricted nu can contribute an arbitrarily signed amount. A
failed cancellation check is rejection of that witness, not an impossibility
result for every possible inference method.

## 4. Global matrix inequalities convert observation bounds into spectral bounds

Let P(x) be a symmetric matrix polynomial and suppose

    P(x) - Q_z(x) + eta I >= 0 for all x in [0,1], eta>=0.           (3)

Suppose M is a proved upper bound on total trace mass tr Sigma([0,1]). Then

    integral tr(P dSigma)
       >= z^T(y_hat-b) - rho sqrt(z^T Gamma z)
          - ||S^T z||_1 - eta M.                                 (4)

If eta=0, no total-mass bound is needed. To justify integration of (3), let
mu=tr Sigma. The entries of Sigma are absolutely continuous with respect to mu,
and its Radon-Nikodym matrix W(x) is PSD mu-almost everywhere. For PSD F,W,
tr(FW)>=0, so (3) integrates to the claimed inequality. Equivalently one can
first verify simple-function integrals and use bounded approximation; every
polynomial here is bounded on the compact support. Atomic measures are a
special case, not an assumption in (4).

For a band J and channel vector u, it is enough to construct P=p(x)uu^T with

    p(x) <= 1_J(x) for all x in [0,1].

Then u^T Sigma(J)u >= integral tr(P dSigma), so (4) is a projected band-weight
bound. A positive bound forces positive trace weight in J. It does not prove a
number of particles, isolated resonances, an empty gap, or a UV completion.

More generally, measurement kernels K_i(x) need not be polynomials. Whenever
z eliminates the free nuisances and sum_i z_i K_i(x) <= W(x), the integral of W
has the corresponding bound (2). The present implementation handles polynomial
kernels through R and a sufficient set of polynomial witnesses; it does not
implement arbitrary analytic kernels or prove dual completeness/attainment.

## 5. Exact finite acceptance conditions

The executable computes every polynomial coefficient rationally. It accepts a
supplied certificate for (3) only when the following identity holds EXACTLY:

    P(x)-Q_z(x)+eta I
       = sum_l w_l g_l(x) f_l(x) f_l(x)^T.                         (5)

Here w_l>=0, f_l is a rational 2-vector polynomial, and g_l is one of

    1, x, 1-x, x(1-x).

Every right-side summand is PSD on [0,1]. Full coefficient equality is checked,
not PSD at a grid of points. We make no assertion that this particular bounded
certificate format finds every valid inequality.

A rational t>=0 is accepted as a noise-penalty enclosure only if

    t^2 >= rho^2 z^T Gamma z.

The final claimed bound L must satisfy

    L <= z^T(y_hat-b) - t - ||S^T z||_1 - eta M.                    (6)

If eta>0, the checker also requires a total-mass upper certificate. Choose z_M
with B^T z_M=0 and prove by the same rational sum-of-squares scheme

    Q_(R^T z_M)(x)-I >= 0 on [0,1].

An accepted rational M>=0 must exceed

    z_M^T(y_hat-b) + t_M + ||S^T z_M||_1,
    t_M>=0, t_M^2 >= rho^2 z_M^T Gamma z_M.

This proves tr Sigma([0,1])<=M; it is not an assumed scale hidden inside (6).
No recursive mass certificate is required. The eta branch controls a UNIFORM
one-sided polynomial residual, not arbitrary errors in an unverified physical
response matrix.

The parser is bounded, uses integer/fraction strings, and verifies Gamma>0
with rational LDL. Singular covariance/shape matrices are rejected rather than
silently regularized. A future semidefinite-shape extension must handle exact
range constraints and null directions explicitly.

The JSON `latent_space` label prevents an accidental direct call using a
Wilson-coefficient response. It is only a contract/type check. Relabeling a
false physical map as a moment map does not make the physics true.

## 6. Two proved global band templates

The reused quadratic template is

    p(x)=1-(x-a)^2/d^2, J=[a-d,a+d], d>0.

It is <=1 inside J and <=0 outside J, hence p<=1_J globally.

The quartic Hermite template, with z=(x-c)/h and h>0, is

    p_+(z) = (z+1)^2(2z-1)(4-3z)/4,
    1-p_+(z) = (z-1)^2(6z^2+13z+8)/4,
    6z^2+13z+8 = 6(z+13/12)^2+23/24 > 0.

Its positive set lies in (1/2,4/3), and p_+<=1 everywhere. It is consequently
below the indicator of [1/2,3/2]. Reflect z for the left template. These are
fixed globally justified templates, not arbitrary polynomials whose signs were
inferred numerically. Coefficients are expanded in the original x coordinates.

## 7. Why the exact-row-space criterion was too restrictive

For unrestricted m, the following are equivalent:

    q=R^T z for some z,
    q^T m is determined exactly by Rm for every m,
    q^T d=0 for every d in ker R.

This is elementary finite-dimensional linear algebra. A null vector d with
Rd=0 but q^T d!=0 disproves the exact identity. It does NOT prove that a PSD
moment sequence can be perturbed by d, or that two positive spectra realize
that difference, or that a band is unidentifiable.

For a concrete counterexample to the stronger claim, consider a scalar positive
measure nu on [0,1] and only observe m_0=integral dnu and m_1=integral x dnu.
The second moment m_2 is outside the row space. Nevertheless, for any a,

    x^2 - (2ax-a^2) = (x-a)^2 >=0,
    m_2 >= 2a m_1 - a^2 m_0.

With m_0=1, m_1=3/4 and a=3/4, m_2>=9/16 for exact data. The supplied noisy
example obtains a bound greater than 0.56099 under its declared ellipsoid,
using three redundant observations (m_0,m_1,m_0+m_1). Its exact-identity test
fails while its positive-polynomial certificate succeeds. It is a bound on
m_2, not a particle count or a band occupancy claim.

Conversely, if R depends ONLY on C_0, positivity does not magically determine
spectral location. For any compatible PSD C_0=W and any x_0 in the support,
Sigma=W delta_(x_0) has the same observed values. Choosing x_0 outside a queried
proper band disproves any positive occupancy claim from those observations
alone, absent more assumptions. This is a genuine positive countermodel, unlike
an arbitrary coordinate-space null direction.

## 8. Redundant observations and untrusted dual proposals

When exact representation is desired, the code solves

    minimize z^T Gamma z
    subject to R^T z=q and B^T z=0.

Because Gamma>0 this objective is strictly convex in z. With A formed by stacking
R^T and B^T, a feasible stationary solution obeys

    [[Gamma,A^T],[A,0]] (z,lambda) = (0,(q,0)).

Redundant constraints can make the multiplier nonunique without changing the
unique minimizing z. Rational RREF produces a proposal; the checker rechecks
its identities and all penalty bounds. This is minimum VARIANCE among exact
representations, not maximization of the full observed bound with systematic
penalties, not an optimal spectral witness search, and not a completeness proof.

For two independent measurements of the same number with variances 1 and 4,
the exact proposal is z=(4/5,1/5), with quadratic variance 4/5. Repeating a datum
without an appropriate joint uncertainty model is not extra information.

## 9. Coordinate invariance

For an invertible change of the SAME measurement coordinates T, set

    R'=TR, b'=Tb, y_hat'=T y_hat, Gamma'=T Gamma T^T,
    S'=TS, B'=TB, z'=T^{-T}z.

Then R'^T z'=R^T z, B'^T z'=B^T z, and

    z'^T(y_hat'-b')=z^T(y_hat-b),
    z'^T Gamma' z'=z^T Gamma z,
    S'^T z'=S^T z.

All exact residual identities and the reported bound are unchanged. The model
Mahalanobis distance is unchanged as well. Rescaling an operator without
rescaling its errors is a different observation model, not this invariance.

## 10. Meaning of acceptance, rejection and nonexistence

An accepted lower bound is a conditional universal statement. It does not prove
that a compatible measure exists. The examples separately check a compatible
baseline to avoid a vacuous physical interpretation.

An accepted finite compatible model verifies its residues, support, moment
map and declared nuisance/error coordinates. If it avoids a band, it refutes
universal positive occupancy in that band for this mathematical observation
contract. It is not automatically a countermodel inside a particular QFT.

A rejected witness, missing row-space representation, failed solver, or rejected
particular alternative is INCONCLUSIVE concerning all other witnesses/models.

If a zero new-physics measure (with the appropriate known offset and nuisances)
is compatible, no sound certificate can force positive new-physics spectral
weight. The code includes this control. We have not established zero-measure
compatibility for actual CMS data because that likelihood and physical map have
not been assembled.

## 11. Why this does not yet yield CMS mass windows

The retrieved CMS response describes functions of dimension-6 SMEFT Wilson
coefficients, not the latent moments m. At linear order it has the form

    mu(theta)=b + D_CMS theta + nonlinear/model remainder.

To use this theorem one still needs an independently derived physical relation
such as theta=M m+N nu, with the right amplitude, spin/crossing structure,
subtractions, normalization and running convention. Only THEN could one set
R=D_CMS M and B=D_CMS N. Remainders must be uniformly bounded over the allowed
model class or treated in a justified non-Gaussian/nonlinear analysis. A
parameter derivative at one fitted point is not a globally valid R by itself.

None of the source files retrieved here supplies that physical M. The public
combined fit includes nonlinear and hybrid likelihood elements. A rectangular
linear checker does not convert all of those into a calibrated ellipsoid.

The sentence in the preceding conversation claiming this extension would make
the CMS release directly usable was therefore premature. The artifact records
a source/version audit and a printed response transcription, NOT a CERN spectrum
fit. See CMS_AUDIT.md for exact acquired/missing inputs.

## 12. Relation to existing work and test scope

The underlying inequality is established weak duality for positive measures.
Lawrence's model-free spectral reconstruction explicitly allows bounding target
kernels outside the linear span of measurement kernels through positivity:
https://arxiv.org/html/2408.11766
Matrix moments and the extra conditions required for their physics application
are studied by Wan and Zhou:
https://arxiv.org/html/2411.11964v1

Our contribution in this artifact is a tested exact finite certificate format
for incomplete moment observations, a correction of the overly strong
row-space claim, and a reproducible implementation of sufficient inequalities.
The original matched h,kappa scaling propositions are not reproved as new
results for arbitrary R or arbitrary covariance. Nothing here establishes
worldwide novelty, supremacy over established optimizers, a local QFT
realization, or an information-theoretically complete implementation.

Finite rational regression tests check the computation and adversarial inputs.
The universal implication is supported by the displayed proof. No new Lean
proof, external referee review, Python verification or GitHub CI run is claimed.
