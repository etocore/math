# Matrix-valued jet hierarchy for inverse EFT

**Update:** Read `MULTISTATE_LOWER_BOUND.md` for the subsequent lower-bound result
and observation audit. The upper construction below remains valid. For k=3 the
proposed input set C0,...,C4 plus (C6)_11 does NOT admit the conjectured uniform
h^4(h^2+kappa^2) lower law: an exact six-state counterexample is now given. Adding
the independent scalar (C5)_11 yields a completed contract with a proved written
two-sided law. The channel-only polynomial-filter lower bound does not need this
extra scalar. Do not silently supply the missing coefficient.

Research note, 8 September 2026. Exact algebraic construction for review.
Not Lean-formalized, peer reviewed, or established as novel. This note proves an
explicit information obstruction; it does not by itself prove a matching lower
bound for arbitrary matrix-valued spectra.

## 1. Scalar interlacing pair

Fix an integer k>=1, center c, scale h>0, and normalized coordinates

    z_j = j-k,  j=0,...,2k,
    x_j = c+h z_j.

Split the normalized 2k-th binomial finite difference into its even and odd
parts. Define probability measures

    mu_even = 2^(-(2k-1)) sum_(j even) C(2k,j) delta_(x_j),
    mu_odd  = 2^(-(2k-1)) sum_(j odd ) C(2k,j) delta_(x_j).

The even support contains k+1 points and the odd support contains k points.
Their signed difference L_k=mu_even-mu_odd satisfies

    L_k[p]=0                    for every polynomial deg p < 2k,
    L_k[x^(2k)] = A_k h^(2k),
    A_k = (2k)! / 2^(2k-1).

This is the normalized centered 2k-th finite difference.

## 2. Affine channel law

Attach to every support point the SAME two-channel coupling law

    v(z) = (1, kappa z)^T

and rank-one PSD residue

    W_j = weight_j v(z_j) v(z_j)^T.

Let Sigma_even and Sigma_odd denote the resulting matrix-valued positive
measures. Their matrix moments are

    C_r = integral x^r dSigma(x).

For the signed matrix difference Delta C_r=C_r(even)-C_r(odd), entrywise

    (Delta C_r)_11 = L_k[x^r],
    (Delta C_r)_12 = kappa L_k[x^r z],
    (Delta C_r)_22 = kappa^2 L_k[x^r z^2],

where z=(x-c)/h.

Because z has degree one in x after multiplication by h^(-1), finite-difference
annihilation gives immediately

    Delta C_r = 0,  r=0,...,2k-3.                              (1)

At the first visible matrix order r=2k-2, the 11 and 12 entries still vanish,
while

    L_k[x^(2k-2) z^2]
      = h^(-2) L_k[x^(2k) - 2c x^(2k-1) + c^2 x^(2k-2)]
      = A_k h^(2k-2).

Therefore

    Delta C_(2k-2)
      = [[0,0],[0,A_k kappa^2 h^(2k-2)]].                    (2)

This is exact.

The coupling wedge is also explicit:

    det[v(z_i),v(z_j)] = kappa (z_j-z_i).

Thus the first matrix-visible defect is quadratic in the channel-wedge scale.
It is not produced by negative residues: every residue on both sides is PSD.

## 3. The k=2 case recovers the earlier EFT countermodel

For k=2,

    mu_odd  = (1/2)delta_(c-h)+(1/2)delta_(c+h),
    mu_even = (1/8)delta_(c-2h)+(3/4)delta_c+(1/8)delta_(c+2h).

With v(z)=(1,kappa z), the residues are exactly

    (1/2)(1,+/-kappa)^T(1,+/-kappa)

for the two-state baseline and

    (1/8)(1,+/-2kappa)^T(1,+/-2kappa),
    (3/4)diag(1,0)

for the three-state alternative. Formula (2) gives

    Delta C_2 = diag(0, 3 kappa^2 h^2),

since A_2=4!/2^3=3. This is the matrix part of the previously derived
h^2(h^2+kappa^2) obstruction.

## 4. The new k=3 case

For k=3,

    mu_odd = (3/16)delta_(c-2h)+(5/8)delta_c+(3/16)delta_(c+2h),

    mu_even = (1/32)delta_(c-3h)
            +(15/32)delta_(c-h)
            +(15/32)delta_(c+h)
            +(1/32)delta_(c+3h).

Both are positive probability measures and their supports interlace. With the
affine channel law above,

    Delta C_0 = Delta C_1 = Delta C_2 = Delta C_3 = 0.

Because A_3=6!/2^5=45/2,

    Delta C_4
      = [[0,0],[0,(45/2) kappa^2 h^4]].                     (3)

Meanwhile a pure strong-channel sixth moment has

    Delta (C_6)_11 = (45/2) h^6.                            (4)

For the finite observation contract C_0,...,C_4 and the independent scalar
(C_6)_11, this pair is compatible once the common error budget reaches

    (45/2) h^4 max(h^2,kappa^2).

Thus h^4(h^2+kappa^2) is an upper obstruction scale, not a universal lower
threshold. The subsequent note supplies a stronger counterexample for this
incomplete contract and proves a two-sided theorem after adding (C5)_11.

## 5. General model-order obstruction

Equations (1)-(2) give for every k>=1 an explicit k-state versus (k+1)-state
matrix-valued positive ambiguity:

    C_0,...,C_(2k-3) are identical exactly,

and the first matrix moment that can see affine channel diversity is

    ||Delta C_(2k-2)||_2 = A_k kappa^2 h^(2k-2).             (5)

The first pure strong-channel moment invisible to the scalar hierarchy is

    |Delta (C_(2k))_11| = A_k h^(2k).                       (6)

For the observation contract consisting of the complete matrix moments through
2k-2 plus (C_(2k))_11, this competitor gives the exact discrepancy

    A_k h^(2k-2) max(kappa^2,h^2)
      ~ h^(2k-2)(h^2+kappa^2).                              (7)

It also matches (C_(2k-1))_11 exactly, so the same obstruction remains valid when
that scalar is supplied. For a different smooth scalar kernel, a bound on its
2k-th derivative over the support is needed instead of reusing A_k unchanged.
No arbitrary additional measurements can be inserted into this contract without
checking their discrepancies too.

## 6. Why this is an exterior-power statement

For two channels, the only nontrivial coupling exterior product is the 2x2
wedge. Along v(z)=(1,kappa z),

    v(z_i) wedge v(z_j) = kappa(z_j-z_i).

The matrix residue uses v v^T, so the first ambiguity defect that survives after
lower scalar jets cancel is quadratic in this wedge scale. This explains the
kappa^2 factor in (5) without interpreting a Gram whitening artifact as physical.

The finite-Weil collision audit is relevant as methodology, not as a theorem
transfer: it warns that raw Smith grades need not survive Gram formation or
singular whitening. Here no such transfer is assumed. The matrix moments and
positive residues are written and compared directly.

## 7. Follow-up: lower bounds and coefficient selection

A fixed two-channel vector cannot annihilate all other baseline states for k>2.
The follow-up `MULTISTATE_LOWER_BOUND.md` solves this by a polynomial factor that
removes k-2 unwanted nodes plus a channel vector that removes one more. It proves
a lower scale kappa^2 h^(2k-2) using the matrix moments through 2k-2 alone.

For the additional h^(2k) contribution the scalar sequence must be sufficient.
The follow-up proves a fixed-k two-sided theorem for the completed polynomial
contract C0,...,C_(2k-2), (C_(2k-1))_11, (C_(2k))_11. It also gives an explicit
six-state countermodel showing that the missing (C5)_11 invalidates the proposed
k=3 lower law for the smaller contract. The angular variant has its own explicit
kernel and coefficient conditions.

The lower bounds hold against arbitrary positive matrix-valued spectra; they do
not assume the competitor follows the baseline's affine coupling law. These are
written mathematical derivations, not new Lean proofs or worldwide novelty claims.

## 8. EFT interpretation

In the scalar crossing model of RESEARCH.md, C_r are forward crossing-even EFT
amplitude coefficients. The construction therefore gives explicit local
(tree-level) heavy-scalar realizations on both sides whenever the support lies
inside the allowed x interval. It says that a finite EFT truncation can hide a
change in UV model order even with nonparallel channel couplings.

The mathematical statement concerns this particular baseline and its declared
information, not all coupling geometries or a quantum-corrected amplitude.
Extra coefficient orders, angular kernels, theory errors, and state assumptions
must be identified explicitly before transferring an obstruction to physics.
