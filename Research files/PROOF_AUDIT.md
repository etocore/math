# Proof audit: universal prime-power operators

Date: 2026-07-23

## What was checked

The proof was rebuilt from the exact conventions in `scripts/lfun.py`, rather than from the earlier schematic description.

The prime loop is

```python
A -= w * (_corr(mu, LOGN[n], s) + _corr(mu, -LOGN[n], s))
```

with `w = L.coef(n)`, and `_corr` equal to

\[
\sigma\sqrt\pi\exp\left(-\frac{(x-(\mu_i-\mu_j))^2}{4\sigma^2}\right).
\]

This exactly yields

\[
T_n=-\bigl(C_V(\log n)+C_V(-\log n)\bigr),
\qquad
P_{L,M}=\sum_{2\le n\le M}\beta_L(n)T_n.
\]

## Proof status

The following now have complete proofs under explicitly stated hypotheses:

1. Linear independence of distinct translated Gaussians and positive definiteness of the Gram matrix.
2. Symmetry of every universal prime-power matrix.
3. Exact finite prime-power decomposition of the truncated prime bilinear form.
4. Entrywise Gaussian decay.
5. Intrinsic Gram-norm decay.
6. Superpolynomial decay in `n`.
7. Absolute operator-norm convergence for polynomially bounded normalized coefficients.
8. Absolute convergence for zeta and primitive real Dirichlet characters.
9. Coefficientwise perturbation stability.
10. Generalized-eigenvalue stability by Weyl's inequality.
11. Exact same-parity Dirichlet conductor-shift identity.

## Corrections relative to the earlier draft

- The decomposition theorem is proved from the bilinear prime-side formula, not merely by citing the code loop.
- The Gaussian linear-independence proof is completed using an explicit Vandermonde argument.
- The convergence threshold is sharpened from `R > A + 2` to the sufficient condition `R > A + 1`.
- The Dirichlet convergence corollary is stated directly from `|chi(n)| <= 1` and `Lambda(n) <= log n`.
- Canonicity of `T_n` is kept separate from any false claim that genuine L-function Euler coefficients can be varied independently.
- The scope is restricted to self-dual real coefficients. No complex-character Hermitian pairing is silently assumed.

## Computational regression

The existing test suite was run unchanged:

```text
7 passed in 16.14s
```

This regression confirms synchronization with the current floating-point implementation. It is not used as a substitute for the analytic proofs.
