# Certified finite Weil perturbation: chi_-3 to chi_-4

**Date:** 2026-07-23  
**Status:** interval-certified finite-dimensional theorem.

## Packet space

The space is spanned by 12 Gaussian packets of width `sigma = 0.1`, centered at

\[
\pm \tfrac12\log q,\qquad q\in\{2,3,4,5,7,8\}.
\]

Let `B` be their Gram matrix. Let `A_{-3}` and `A_{-4}` be the finite Weil matrices for the primitive odd quadratic characters `chi_-3` and `chi_-4`.

## Certified statements

The two characters have the same parity, so their gamma-factor contributions cancel. The exact finite-space identity is

\[
A_{-4}-A_{-3}
=
\log(4/3)B+
\sum_{n\ge2}
\frac{(\chi_{-4}(n)-\chi_{-3}(n))\Lambda(n)}{\sqrt n}\,T_n.
\]

Using outward interval arithmetic, exact Kronecker values, all prime powers through 1000, and an explicit tail bound, the computation certifies

\[
\left\|
\sum_{n\ge2}
\frac{(\chi_{-4}(n)-\chi_{-3}(n))\Lambda(n)}{\sqrt n}\,T_n
\right\|_B
< 2.965.
\]

More sharply, for the full operator difference,

\[
\boxed{\|A_{-4}-A_{-3}\|_B<2.933.}
\]

The full bound is certified by proving both interval matrices

\[
2.933B+(A_{-4}-A_{-3})>0,
\qquad
2.933B-(A_{-4}-A_{-3})>0.
\]

Therefore, for every ordered generalized eigenvalue on this packet space,

\[
\boxed{
|\lambda_j(A_{-4},B)-\lambda_j(A_{-3},B)|<2.933.
}
\]

## Numerical certificate margins

For `2.933 B + (A_-4-A_-3)`, the residual-Cholesky certificate gives

- `s0 = 2.2486412119739969e-3`
- `rho = 9.8581364363772614e-35`
- margin `> 2.2486412119739969e-3`.

For `2.933 B - (A_-4-A_-3)`, it gives

- `s0 = 1.4308060643771613e-5`
- `rho = 9.7213382813003177e-35`
- margin `> 1.4308060643771613e-5`.

The entrywise prime tail beyond 1000 is bounded by

\[
4.851428837880613\times10^{-254}.
\]

## Scope

This is a theorem only about the named 12-dimensional Gaussian compression. It does not prove GRH, positivity on the full Weil test space, or any uniform conductor law.
