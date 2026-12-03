# Spectral-band witnesses under incomplete linear observations

Research note, 8 September 2026 (US Eastern date).

**Status:** self-contained conditional mathematical derivations and exact-rational
Python implementations. Not a new Lean theorem, independent referee review,
novelty claim, or analysis of numerical CERN tables. The method is a specialization
of established positive-measure duality. It extends the prior project's
invertible-reexpression checker to rectangular observation maps and positive slack.

## 1. Specify the forward map, not just the names of the measurements

Let Sigma be a finite real-symmetric positive-semidefinite 2-by-2 matrix-valued
Borel measure on [0,1]. Its moments are

    C_r = integral_[0,1] x^r dSigma(x),  0 <= r <= K.

There is no restriction on atom count, rank of residues, or a continuous part.
For each r use independent coordinates (C_r,11, C_r,12, C_r,22); concatenate
them into m in R^(3(K+1)). Do not list the off-diagonal twice. Coefficients
of u^T C_r u are (u_1^2, 2 u_1 u_2, u_2^2).

Let R be any n-by-3(K+1) matrix, b a known affine offset. The declared error
contract is existence of e, beta, nu such that

    y_hat = b + R m + S beta + N nu + e,
    e^T Gamma^(-1) e <= rho^2,
    ||beta||_infinity <= 1,  nu arbitrary,  Gamma positive definite.

All errors must be simultaneous and must include the needed forward-model
remainders. Gamma is a shape matrix, not automatically a correctly estimated
covariance; rho is a declared radius, not automatically a confidence quantile.
The physical truth of this map and error set are hypotheses. No schema identifier,
array dimension, or rational calculation establishes their physical validity.

## 2. General kernel certificate

For the ith row of R define a symmetric matrix polynomial K_i(x) by

    K_i(x) = sum_r x^r [[R_(i,3r), R_(i,3r+1)/2],
                       [R_(i,3r+1)/2, R_(i,3r+2)]].

Then (R m)_i = integral tr(K_i(x) dSigma(x)). For any z in R^n put
K_z(x) = sum_i z_i K_i(x).

Fix a band J and a nonzero real direction u. Suppose

    N^T z = 0,
    K_z(x) <= 1_J(x) u u^T in Loewner order for all x in [0,1].     (A)

Then every compatible Sigma satisfies

    u^T Sigma(J) u >= z^T(y_hat-b)
                     - rho sqrt(z^T Gamma z) - ||S^T z||_1.        (B)

**Proof.** A finite PSD matrix measure admits a PSD matrix density with respect
to its finite trace measure. The trace of the product of two PSD matrices is
nonnegative, so integrating (A) gives u^T Sigma(J)u >= z^T Rm. From the
observation equation,

    z^T Rm = z^T(y_hat-b) - z^T e - z^T S beta,

since N^T z=0. Cauchy-Schwarz after writing e=Gamma^(1/2)w gives
|z^T e| <= rho sqrt(z^T Gamma z). Box duality gives
|z^T S beta| <= ||S^T z||_1. This proves (B).

The same argument works for appropriately integrable, non-polynomial measured
kernels. The implementation in this package only checks the polynomial moment
case. A negative or zero lower bound is inconclusive. An accepted universal
conditional bound alone does not establish that the compatibility set is
nonempty; the benchmark supplies compatible measures separately.

## 3. Exact linear recovery is one sufficient construction, not the only one

If p(x)=sum_r p_r x^r <= 1_J(x) globally, put Q(x)=p(x)u u^T and
let q be its independent-moment functional coefficients. Solving

    R^T z = q,  N^T z = 0                                        (C)

makes K_z=Q and proves (A). It is not necessary to recover m or invert R.

Over UNRESTRICTED m,nu, exact linear recovery of the fixed functional q^T m
from Rm+Nnu is possible if and only if (q,0) belongs to the row space of [R N].
If it does not, finite-dimensional linear algebra supplies (v,w) satisfying

    Rv+Nw=0,  q^T v != 0.

This is an algebraic ambiguity in unrestricted coordinates. It is NOT automatically
a difference between feasible PSD moment sequences, a positive spectral
countermodel, or an impossibility proof for a band bound.

In particular, condition (C) is not a necessary condition for a useful
positivity-assisted lower bound. Replacing 'sufficient' by a general physical
'if and only if' would be an error. This corrects the earlier proposed framing.

## 4. Positive slack repairs the over-restrictive row-space test

Instead of K_z=Q, it is enough to establish

    Q(x)-K_z(x) >= 0 on [0,1].                                   (D)

The implemented sufficient certificate is an exact identity

    Q(x)-K_z(x) = Z_d(x)^T G Z_d(x)
                 + x(1-x) Z_e(x)^T H Z_e(x),                     (E)
    Z_d(x) = (I, x I, ..., x^d I)^T,  G>=0, H>=0.

The Gram matrices G,H are rational. The checker tests PSD by exact Schur
elimination, including singular zero pivots, and matches every polynomial
coefficient. Since x(1-x)>=0 on [0,1], identity (E) proves (D). It never
substitutes a finite grid for the pointwise matrix inequality. This is a
sufficient certificate family, not a claimed completeness theorem for our
restricted templates or implementation.

Only two inherited p templates are accepted: the quadratic
1-(x-a)^2/d^2 and the globally justified reflected Hermite quartic from the
prior quantum benchmark. Their explicit forms and parameter guards are in the
unchanged legacy_bandcheck.py. They are not arbitrary polynomials supplied by
an optimizer without a proof.

### A concrete counterexample to 'no exact lift means no band bound'

Let nu = e_1^T Sigma e_1, J=[3/10,1/2], and

    p(x) = 1 - ((x-2/5)/(1/10))^2 = -15 + 80x - 100x^2.

Suppose we measure only these two first-channel combinations:

    y_0 = integral 1 dnu,
    y_1 = integral k(x) dnu,
    k(x) = -15 + 79x - 99x^2.

The full moment-coordinate dimension is nine for K=2, but R has two rows.
The p functional has no exact lift: a combination of 1 and k would need
simultaneously 79 alpha=80 and 99 alpha=100, which is impossible.

Nevertheless

    p(x)-k(x)=x(1-x)>=0 on [0,1],  p(x)<=1_J(x).

Therefore nu(J)>=y_1. With measured center y_hat=(1,19/25), shape
Gamma=10^(-8) I_2, rho=1, and no nuisance, the exact result is

    nu(J) >= 19/25-1/10000 = 7599/10000,
    nu([0,1]) <= 10001/10000,
    nu(J)/nu([0,1]) >= 7599/10001 > 75.98%.

A unit atom at x=2/5 is explicitly compatible, so the example is not vacuous.
All inputs are synthetic and declared, not CMS measurements. The PSD slack is
H=diag(1,0), G=0. Both the failure of the exact lift and the positive certificate
are independently rechecked in the code.

## 5. Choosing an exact lift without inverting the moment map

Among lifts satisfying (C), one can minimize z^T Gamma z. Let
A=[R N] and t=(q,0). The rational KKT equations are

    Gamma z - A lambda = 0,
    A^T z = t.

Rational row reduction solves the possibly singular block system

    [[Gamma,-A],[A^T,0]] (z,lambda)^T = (0,t)^T.

Redundancy can make lambda nonunique; Gamma>0 makes the minimizing z unique.
If z_* solves it, every feasible z=z_*+w satisfies A^T w=0, so

    z^T Gamma z = z_*^T Gamma z_* + w^T Gamma w.

This proves the variance minimum. It does not minimize the systematic penalty,
the complete data-dependent lower-bound objective, or all positive-slack
witnesses. For rho=0 it remains a permitted but unnecessary choice.

An unconstrained nuisance direction that cannot be cancelled invalidates that
dual vector. It must not be assigned zero merely because it is weakly measured.
Bounding it with independent information changes the appropriate error contract.

## 6. Fractions and coordinate invariance

If t is an exact lift of the constant u u^T functional, the same error argument
yields

    u^T Sigma([0,1])u <= t^T(y_hat-b)
                        +rho sqrt(t^T Gamma t)+||S^T t||_1 = U.

For L>0 and U>0, nu_u(J)/nu_u([0,1])>=L/U. There is no assumption that the
entire matrix measure is normalized. For implementation, both square-root
penalties are rational upper bounds verified by squaring. Claims can be wider
than the computed result, never narrower. A fraction must be between 0 and 1.

Under an invertible re-expression T of the SAME measurements, transform

    y_hat'=T y_hat, b'=Tb, R'=TR,
    Gamma'=T Gamma T^T, S'=TS, N'=TN, z'=T^(-T)z.

K_z, the mean, the noise penalty, the systematic penalty, and nuisance cancellation
are unchanged. Congruence of Gamma is essential. Rescaling an operator or
measurement without transforming its errors does not satisfy this invariance.
The same physical query, not a silently altered direction, is being compared.

## 7. What qualifies as an information obstruction

A genuine empty-band countermodel contains explicit PSD residue matrices,
support locations, and nuisance coordinates. The checker recomputes the moment
sequence, predicts Rm+b+S beta+Nnu, checks the joint ellipsoid, and verifies
zero trace weight in the CLOSED target bands. This proves that the declared
observations do not force those bands to be occupied in the PSD-measure class.

A failed RREF lift only proves failure of exact linear recovery of one functional.
A failed SOS search only means that search has not found a sufficient witness.
A failed finite-grid model search is not proof that no positive measure exists.
No strong-duality, optimizer-attainment, or universal search completeness is
claimed by this package.

## 8. Relevance and novelty boundary

The prior benchmark covered selected moment entries followed by an invertible
coordinate change. This package adds rectangular maps, exact least-variance
lifts, unbounded nuisance cancellation, and rational matrix-polynomial positive
slack. These are implemented proof mechanisms, not a newly invented theory of
duality. See Lawrence, 'Model-free spectral reconstruction via Lagrange duality',
arXiv:2408.11766, especially its measurement-kernel formulation and discussion
of matrix-valued densities. Our previous joint h,kappa scaling results remain
a separate candidate contribution requiring literature and independent review.

No mathematical certificate establishes that CMS Wilson coefficients actually
obey a proposed positive spectral model. That missing physical matching problem
is discussed separately in CMS_INTAKE_AUDIT.md.

## 9. Background-only preflight for a genuinely positive BSM signal model

If Sigma denotes only the proposed new spectral contribution and the declared
physical class admits Sigma=0, first test whether the observed data are compatible
with b+S beta+Nnu for some allowed nuisances. A verified compatible zero measure
has zero spectral weight in every band. Consequently no universal strictly
positive BSM band bound can hold under that same observation contract.

This is a logical consequence of an exhibited feasible model, not a claim that
any particular CMS dataset has passed the test. It is valid only after the
background/signal decomposition and its uncertainty are justified. Subtracting
a background does not in general leave a positive measure unless that property
has been separately established. The new finite checker accepts the empty atom
list to represent the zero measure, and tests both its compatibility and the
rejection of forged positive lower bounds for the same synthetic input.
