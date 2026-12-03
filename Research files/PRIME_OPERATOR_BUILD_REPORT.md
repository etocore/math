# Prime-operator build report

**Date:** 2026-07-23  
**Base:** L-function laboratory v7 with the first \(\chi_{-3}\) interval certificate

## Built

The schematic prime decomposition has been replaced by an implementation synchronized with the exact convention in `scripts/lfun.py`.

The new universal matrices are

\[
T_n(V)=-\bigl(C_V(\log n)+C_V(-\log n)\bigr),
\]

where

\[
C_V(x)_{ij}
=
\sigma\sqrt\pi
\exp\!\left(-\frac{(x-(\mu_i-\mu_j))^2}{4\sigma^2}\right).
\]

The arithmetic coefficient is exactly the existing laboratory coefficient

\[
\beta_L(n)=b_L(n)/\sqrt n.
\]

Thus

\[
P_L(V)=\sum_{n\ge2}\beta_L(n)T_n(V).
\]

## Mathematical result

`FINITE_PRIME_OPERATORS.md` now contains complete proofs of:

1. exact finite prime-power decomposition;
2. superpolynomial Gaussian decay of \(\|T_n\|_B\);
3. absolute operator-norm convergence under polynomial coefficient growth;
4. coefficientwise perturbation stability;
5. generalized Weyl eigenvalue stability;
6. the same-parity Dirichlet conductor identity.

The proof uses the intrinsic Gram norm

\[
\|M\|_B=\|B^{-1/2}MB^{-1/2}\|_2,
\]

rather than the coordinate-dependent raw matrix norm.

## Correction made during formalization

An earlier outline proposed proving uniqueness by varying one Euler coefficient at a time. That is not justified within the class of actual L-functions because arbitrary coefficient sequences need not be realizable. The final theorem instead defines each \(T_n\) directly from the translated-correlation kernel. Uniqueness by free coefficient variation is stated only for the larger formal coefficient space.

## New files

- `FINITE_PRIME_OPERATORS.md`
- `PRIME_OPERATOR_BUILD_REPORT.md`
- `scripts/prime_operators.py`
- `scripts/prime_operator_audit.py`
- `tests/test_prime_operators.py`
- `prime_operator_audit.json`
- `prime_operator_audit.txt`
- `PRIME_OPERATOR_SHA256SUMS`

## Current proof boundary

The analytic convergence theorem is rigorous. The generated numerical audit remains floating point. The next certification task is to interval-enclose selected \(\|T_n\|_B\) values and a complete coefficientwise perturbation bound for a named pair of L-functions.
