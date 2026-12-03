# Even-jet hierarchy for model-order-free inverse EFT

Research draft, 8 September 2026. This is a self-contained derivation and a
conjectural research direction for the matrix-channel extension. The scalar
statements below are elementary exact consequences of finite differences and
Hermite interpolation. They are not claimed as new to approximation/moment
theory. Their proposed role in inverse EFT and the sharp multi-channel extension
require literature review and independent mathematical review.

## 1. An exact k-state versus (k+1)-state ambiguity

Fix an integer `k>=1`, a center `c`, and `h>0` such that all points

    c-kh, c-(k-1)h, ..., c+kh

lie in the allowed spectral interval.  Define two positive probability measures
on the alternating grid.  With `j=0,...,2k`, put

    w_j = binom(2k,j) / 2^(2k-1).

The odd-index measure has exactly `k` atoms,

    mu_k = sum_(j odd) w_j delta_(c+(j-k)h),                 (1)

and the even-index measure has `k+1` atoms,

    mu_(k+1) = sum_(j even) w_j delta_(c+(j-k)h).           (2)

Both have total mass one because the even and odd binomial sums are each
`2^(2k-1)`.

Their signed difference is the normalized centered `2k`-th finite difference:

    int f d(mu_(k+1)-mu_k)
      = 2^(-(2k-1)) sum_(j=0)^(2k) (-1)^j binom(2k,j)
          f(c+(j-k)h).                                      (3)

Since `2k` is even, the sign convention agrees with the ordinary forward finite
difference.

Every polynomial of degree at most `2k-1` is annihilated.  Hence

    int x^r dmu_(k+1) = int x^r dmu_k,
    r=0,...,2k-1.                                           (4)

For the first omitted monomial,

    int x^(2k) d(mu_(k+1)-mu_k)
      = (2k)! h^(2k) / 2^(2k-1).                            (5)

Thus an unrestricted positive spectrum can change its state count from `k` to
`k+1` while preserving the first `2k` scalar moment observations exactly.

For `k=2`, equations (1)-(2) are precisely

    mu_2 = (1/2)delta_(c-h)+(1/2)delta_(c+h),

    mu_3 = (1/8)delta_(c-2h)+(3/4)delta_c+(1/8)delta_(c+2h),

which underlies the four-forward-moment obstruction already used in this project.
For `k=3`, the exact pair is

    mu_3 = (3/16)delta_(c-2h)+(5/8)delta_c+(3/16)delta_(c+2h),

    mu_4 = (1/32)delta_(c-3h)+(15/32)delta_(c-h)
           +(15/32)delta_(c+h)+(1/32)delta_(c+3h).

## 2. General smooth observable: the first surviving jet

If `f` is `C^(2k)` on the grid interval, the divided-difference mean-value
theorem gives some `xi` between `c-kh` and `c+kh` with

    int f d(mu_(k+1)-mu_k)
      = h^(2k) f^(2k)(xi) / 2^(2k-1).                       (6)

Therefore if a sign `s` and constants `0<m<=M` obey

    m <= s f^(2k)(x) <= M

on the interval, then

    m h^(2k)/2^(2k-1)
      <= s int f d(mu_(k+1)-mu_k)
      <= M h^(2k)/2^(2k-1).                                (7)

This is the general jet-filtration statement:

> after forward moments `1,x,...,x^(2k-1)` have been fixed, the canonical
> positive model-order deformation is invisible to every observable in their
> span, and a smooth additional kernel first sees it through its `2k`-th jet.

This is an exact obstruction for the declared positive-measure class.  It is not
an assertion that every possible alternative spectrum is of the alternating
binomial form.

## 3. The alternatives avoid k shrinking target bands

The `k` baseline atoms in (1) have spacing `2h`; every alternative atom in (2)
is at distance exactly `h` from its nearest baseline atom.  Therefore the closed
bands

    J_j = [x_j-h/2, x_j+h/2]

around the `k` baseline atoms contain no support of `mu_(k+1)`.  Equations (4)
therefore imply:

> with only scalar moments through degree `2k-1`, even exact noiseless data do
> not force positive spectral weight in any of these baseline-centered bands
> when the state count is unrestricted.

For inverse EFT this distinguishes exact reconstruction under an assumed
`k`-state UV ansatz from what the finite coefficient set itself forces.

## 4. One extra kernel with a sign-definite 2k-th derivative can restore bands

There is a matching general witness mechanism.

Let the baseline nodes be `x_1,...,x_k`.  Let `H_j` denote the Hermite cardinal
polynomial of degree at most `2k-1` satisfying

    H_j(x_i)=delta_(ij),    H_j'(x_i)=0       for all i.     (8)

Let

    P(x)=prod_i (x-x_i).

Because each unwanted baseline node is a double zero of `H_j`, and `1-H_j` has
a double zero at `x_j`, there exists a finite constant `lambda_j>0` such that

    p_j(x)=H_j(x)-lambda_j P(x)^2
      <= 1_(J_j)(x)                                          (9)

throughout the compact allowed support.  In normalized collision coordinates
`z=(x-c)/h` with fixed normalized node positions and band widths proportional to
`h`, `lambda_j` can be chosen independent of `h`: the relevant ratios extend
continuously through the double zeros and decay at infinity because the
numerator has degree at most `2k-1` while `P^2` has degree `2k`.

Now let `f in C^(2k)` on the full support.  Choose a sign `s` such that

    g=s f,    g^(2k)(x)>=m>0.                               (10)

Let `H_g` be the degree-`2k-1` Hermite interpolant matching `g,g'` at every
baseline node.  The repeated-node remainder is

    R_g(x)=g(x)-H_g(x)
          = g^(2k)(xi_x)/(2k)! P(x)^2
          >= m/(2k)! P(x)^2.                               (11)

Thus

    Q_j(x)=H_j(x)-lambda_j (2k)! R_g(x)/m                  (12)

satisfies `Q_j<=1_(J_j)` globally.  It uses only the already measured forward
moments through degree `2k-1` and the one additional scalar functional

    F_f = int f dmu.                                        (13)

At the baseline nodes `R_g=0`, so its baseline expectation is exactly the
positive binomial weight of node `j`.

When the raw coefficients of the Hermite interpolants stay uniformly controlled
in a fixed interior collision family, rescaling `P(x)^2=h^(2k) P_z(z)^2` shows
that the noise cost of (12) is `O(h^(-2k))`.  Therefore positive band weight is
certifiable at absolute error scale

    epsilon = Omega(h^(2k)).                                (14)

Equation (7) supplies a canonical positive alternative whose extra-functional
discrepancy is `O(h^(2k))`, giving the matching obstruction scale for this
family.  Explicit constants require fixing the support, normalized nodes,
measurement normalization, and derivative bounds of `f`.

## 5. EFT interpretation

In an EFT dispersion/matching problem, the low-energy measurements define
kernels `f_alpha(x)` acting on the heavy spectral measure.  The hierarchy above
suggests classifying new observables by their image in the jet quotient

    C^(2k) / P_(2k-1),                                      (15)

rather than merely by counting Wilson coefficients.  An observable already in
the span of the measured forward kernels cannot break the canonical ambiguity.
A kernel with a nonzero sign-controlled `2k`-th jet can.

For `k=2`, the scalar-crossing model on this branch gives two examples in the
same fourth-jet class:

    f(x)=x^4                (higher forward derivative),
    f(x)=sqrt(x)            (mixed angular derivative).

The latter occurs at substantially lower derivative order in that particular
amplitude.  This motivates an EFT design principle:

> seek low-energy observables whose spectral kernels have a large component in
> the first unseen jet quotient, after propagating their actual experimental and
> theory errors.

No claim is made that derivative order alone determines experimental cost.

## 6. Relation to finite-Weil and the next open theorem

The finite-Weil collision work used confluent/Hermite coordinates to identify the
first derivative jet surviving after lower jets are quotiented out.  Equations
(3)-(7) show an especially transparent positive-measure analogue: alternating
binomial measures realize the `2k`-th finite-difference functional exactly.

The unresolved part, and the potentially new inverse-EFT theorem, is the full
matrix-channel version.  For multiple nearly degenerate heavy states with
coupling vectors `v_j`, determine how exterior products / channel-rank defects
combine with the scalar `h^(2k)` obstruction.  The `k=2` project result

    h^4 + h^2 kappa^2

suggests a sum of a pure collision jet and lower-order channel-wedge terms, but
no general formula is asserted here.  That formula should be derived rather than
guessed.
