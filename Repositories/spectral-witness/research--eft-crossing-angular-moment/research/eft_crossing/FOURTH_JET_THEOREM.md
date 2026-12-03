# Fourth-jet universality for the two-band inverse-EFT obstruction

Research draft, 8 September 2026. This is a written derivation for review, not a
Lean theorem, peer review, or established novelty claim. It generalizes the
specific `x^4` and `sqrt(x)` examples already developed on this branch.

## 1. Setup

Let

    a = c-h,  b = c+h,

with `0<h` and `[c-2h,c+2h]` contained in the allowed spectral interval.  The
first-channel baseline measure is

    mu_2 = (1/2) delta_a + (1/2) delta_b.

The canonical positive three-point alternative is

    mu_3 = (1/8) delta_(c-2h) + (3/4) delta_c + (1/8) delta_(c+2h).

It matches `mu_2` exactly on every polynomial of degree at most three.  This is
the scalar first-channel part of the three-state matrix countermodel used in the
main EFT note.

For a function `f`, write

    L_h[f] = int f d(mu_3-mu_2).

## 2. Exact fourth-difference identity

Directly,

    L_h[f]
      = (1/8) [ f(c-2h) - 4 f(c-h) + 6 f(c)
                - 4 f(c+h) + f(c+2h) ].                    (1)

Thus `L_h` annihilates every cubic polynomial.  If `f` is four times
continuously differentiable on `[c-2h,c+2h]`, the standard fourth divided-
difference mean-value theorem gives a point `xi` in that interval for which

    L_h[f] = (h^4/8) f''''(xi).                             (2)

Consequently, if a sign `s in {+1,-1}` and constants `0<m<=M` satisfy

    m <= s f''''(x) <= M

throughout `[c-2h,c+2h]`, then

    (m/8) h^4 <= s L_h[f] <= (M/8) h^4.                    (3)

This makes the relevant information class explicit: modulo the already measured
cubic forward moments, the first response of a smooth additional scalar
observable to this hidden positive deformation is its fourth jet.

Examples:

* `f(x)=x^4`: `f''''=24`, so `L_h[f]=3 h^4` exactly.
* `f(x)=x^5`: `L_h[f]=15 c h^4` exactly.
* `f(x)=sqrt(x)` on a compact positive interval has a nonzero fourth derivative;
  the angular EFT observable of `RESEARCH.md` is therefore in the same fourth-jet
  information class, despite appearing at a different derivative order of the
  scattering amplitude.

Any additional observable whose kernel is a cubic polynomial lies in the span of
the four forward moments and gives exactly zero against this countermodel.

## 3. General Hermite witness from a sign-definite fourth derivative

The fourth-jet condition does more than distinguish the displayed countermodel.
It supplies a universal spectral-band witness.

Assume `f in C^4([0,1])` and choose a sign `s` such that

    g = s f,      g''''(x) >= m > 0                         (4)

on the full allowed support.  Let `H_g` be the cubic Hermite interpolant to `g`
at `a,b`, matching both values and first derivatives.  The repeated-node Hermite
remainder gives, for every `x in [0,1]`,

    R_g(x) := g(x)-H_g(x)
      = g''''(xi_x)/4! * (x-a)^2 (x-b)^2
      >= (m/24) (x-a)^2 (x-b)^2.                           (5)

No spectral grid is used in (5).

Let `z=(x-c)/h` and let

    H_+(z) = (2-z)(1+z)^2/4

be the cubic Hermite cardinal polynomial with value 0 at `z=-1`, value 1 at
`z=+1`, and zero first derivative at both nodes.  The previously checked global
minorant is

    p_+(z) = H_+(z) - (3/2)(z^2-1)^2
            <= 1_[1/2,3/2](z).                            (6)

Define

    Q_+(x) = H_+((x-c)/h) - 36 R_g(x)/(m h^4).             (7)

Since `(x-a)^2(x-b)^2 = h^4(z^2-1)^2`, equations (5)-(6) imply

    Q_+(x) <= p_+(z) <= 1_[c+h/2,c+3h/2](x).              (8)

Reflect the construction for the left band.  Because `R_g(a)=R_g(b)=0`, the
baseline integral of either witness is exactly `1/2`.

Crucially, `Q_+` is a linear combination of only

    1, x, x^2, x^3, f(x).

Indeed `R_g=s f-H_g` and both `H_g` and the cardinal term are cubic.  Therefore
four forward scalar coefficients plus one independently measured `f`-observable
are sufficient to evaluate this globally valid support certificate.

Let `A_f(c,h,m)` denote the sum of the absolute coefficients multiplying the four
raw moments and the `f` observable in (7).  With equal absolute error budget
`epsilon`, every compatible positive measure obeys

    mu(J_+) >= 1/2 - A_f(c,h,m) epsilon,                    (9)

and similarly on the left.  Whenever `f` ranges in a fixed smooth family,
`c` stays in a compact interior interval, `m` stays bounded away from zero, and
the raw monomial coefficients of `H_g` stay uniformly bounded, equation (7)
gives

    A_f(c,h,m) = O(h^-4).                                  (10)

Hence the `f` observable produces a positive-band guarantee at error scale
`epsilon = Omega(h^4)`.

The explicit `-sqrt(x)` calculation in `RESEARCH.md` is (7) with
`m=15/16`; `36/m=192/5`, exactly the coefficient already obtained there.  The
`x^4` case is the polynomial specialization.

## 4. Matrix-channel consequence

Return to the two-channel baseline

    Sigma_0 = (1/2)(1,-kappa)^T(1,-kappa) delta_(c-h)
            + (1/2)(1, kappa)^T(1, kappa) delta_(c+h).

Suppose the four forward matrix moments `C_0,...,C_3` are observed with common
operator-norm error `epsilon`, and the additional first-channel functional

    F_f = int f(x) dSigma_11(x)

has absolute error at most `epsilon`.

The existing quadratic channel witness guarantees the two bands at scale

    epsilon = Omega(h^2 kappa^2).                           (11)

Under the uniform conditions of Section 3, the fourth-jet witness guarantees
them at scale

    epsilon = Omega(h^4).                                  (12)

Using whichever witness is stronger gives

    epsilon_f^*(h,kappa) = Omega(h^4+h^2 kappa^2)
                          = Omega(h^2(h^2+kappa^2)).         (13)

For the converse, use the positive three-state matrix spectrum from `RESEARCH.md`.
Its four forward matrix discrepancies are at most a fixed constant times

    S = h^4 + h^2 kappa^2,

because the cross residual `kappa h^3` is bounded by `(h^4+h^2 kappa^2)/2`.
Its additional first-channel discrepancy is exactly `L_h[f]`; if
`|f''''|<=M` on `[c-2h,c+2h]`, equation (2) gives

    |Delta F_f| <= (M/8) h^4 <= (M/8) S.                  (14)

Therefore

    epsilon_f^*(h,kappa) = O(h^2(h^2+kappa^2)).            (15)

Combining (13) and (15) gives the general scaling law

    epsilon_f^*(h,kappa) asymp h^2(h^2+kappa^2),           (16)

with constants depending on the declared kernel family, support interval, and
raw-coordinate normalization.

This is a conditional theorem schema: the lower-bound constant requires an
explicit uniform control of `A_f`; the upper bound requires a finite bound on
`|f''''|` over the local five-point interval.  The exponent statement is not
asserted for a family of kernels whose fourth derivative degenerates with
`h,kappa` or whose measurement errors are rescaled with those parameters.

## 5. EFT interpretation

The scalar crossing model on this branch produces two concrete kernels:

* forward higher-order coefficient: `f(x)=x^4`;
* mixed angular coefficient: `f(x)=sqrt(x)` (up to the sign used by the witness).

They belong to the same fourth-jet universality class for the inverse problem,
even though they occur at very different derivative orders in the low-energy
amplitude.  The forward `x^4` datum corresponds to the `nu^10` coefficient in the
normalization of `RESEARCH.md`, while the angular `sqrt(x)` datum comes from the
mixed `nu^2 t` coefficient.

Thus the physically relevant design question is not simply "measure one more
Wilson coefficient."  It is:

> Which experimentally accessible low-energy observable has a kernel with a
> nonvanishing fourth-jet component modulo the already measured cubic forward
> moments, at the smallest propagated uncertainty and theory-remainder cost?

This is the candidate bridge from collision geometry to EFT measurement design.
It does not establish that the angular observable is experimentally cheaper, nor
that a realistic SMEFT or collider likelihood realizes the scalar kernel.

## 6. Connection to finite-Weil

The old finite-Weil collision work identifies successively invisible directions
by quotienting lower jets and projecting onto the first surviving derivative.
Here the same mechanism appears in a positive truncated-moment problem:

    span{1,x,x^2,x^3} is invisible to the canonical positive deformation,

while the quotient class of `f` is detected first by `f''''` at order `h^4`.
The positivity/Hermite remainder then turns that first surviving jet into a
global support witness.  The finite-Weil Smith exponents are motivation for this
jet filtration; they are not being cited as a proof of (16).

## 7. Next question

The next nontrivial extension is a multi-state cluster.  For `k` nearby baseline
states, test whether the first model-order-free support obstruction is governed by
the `2k`-th jet modulo polynomials of degree `2k-1`, and determine how matrix
channel rank/wedge information enters that hierarchy.  The two-state result above
is the `k=2` case and gives a concrete conjecture rather than an unsupported
extrapolation.
