# Finite prime-power operators for Gaussian Weil sections

**Status:** theorem and implementation synchronized with `scripts/lfun.py`  
**Date:** 2026-07-23  
**Scope:** finite Gaussian packet spaces; self-dual completed L-functions with real logarithmic-derivative coefficients

## 1. Exact convention used by the laboratory

Let

\[
g_\mu(u)=\exp\!\left(-\frac{(u-\mu)^2}{2\sigma^2}\right),
\qquad \sigma>0,
\]

and let

\[
V=\operatorname{span}\{g_{\mu_1},\ldots,g_{\mu_N}\}
\]

for distinct real centers \(\mu_1,\ldots,\mu_N\). The packet Gram matrix is

\[
B_{ij}=\langle g_{\mu_i},g_{\mu_j}\rangle
=\sigma\sqrt\pi\,
\exp\!\left(-\frac{(\mu_i-\mu_j)^2}{4\sigma^2}\right).
\]

Write the logarithmic derivative of the arithmetic L-function as

\[
-\frac{L'}{L}(s)
=\sum_{n\ge2}\frac{b_L(n)}{n^s},
\]

where \(b_L(n)\) is supported on prime powers. The generalized laboratory stores the normalized coefficient

\[
\beta_L(n)=\frac{b_L(n)}{\sqrt n}.
\]

Thus:

\[
\beta_\zeta(n)=\frac{\Lambda(n)}{\sqrt n},
\]

and for a primitive real Dirichlet character \(\chi\),

\[
\beta_\chi(n)=\frac{\chi(n)\Lambda(n)}{\sqrt n}.
\]

This is exactly the convention implemented by `LFun.coef` in `scripts/lfun.py`.

## 2. The universal translated-correlation matrices

Let \(\widetilde g(u)=g(-u)\). A direct Gaussian integration gives

\[
(g_{\mu_i}*\widetilde g_{\mu_j})(x)
=
\sigma\sqrt\pi\,
\exp\!\left(
-\frac{(x-(\mu_i-\mu_j))^2}{4\sigma^2}
\right).
\]

Define the matrix \(C_V(x)\) by

\[
C_V(x)_{ij}
=(g_{\mu_i}*\widetilde g_{\mu_j})(x).
\]

For every integer \(n\ge2\), define the universal prime-power matrix

\[
\boxed{
T_n(V)
=-\bigl(C_V(\log n)+C_V(-\log n)\bigr).
}
\]

The matrix \(T_n(V)\) depends only on the packet space \(V\), its chosen Gaussian coordinates, and \(n\). It does not depend on the L-function.

The plus-minus pairing makes \(T_n(V)\) real symmetric:

\[
T_n(V)_{ji}=T_n(V)_{ij}.
\]

## 3. Exact finite decomposition

### Theorem 3.1 - finite prime-power decomposition

For every cutoff \(M\ge2\), the prime contribution computed by `scripts/lfun.py` is exactly

\[
P_{L,M}(V)
=
\sum_{2\le n\le M}\beta_L(n)T_n(V).
\]

#### Proof

The prime loop in `scripts/lfun.py` subtracts, for each \(n\),

\[
\beta_L(n)
\left[
C_V(\log n)+C_V(-\log n)
\right].
\]

By the definition of \(T_n(V)\), this summand is \(\beta_L(n)T_n(V)\). Summing over \(2\le n\le M\) proves the identity. \(\square\)

### Important precision about uniqueness

The matrices \(T_n(V)\) are canonical because they are individually defined by the translated packet correlations. We do **not** claim that uniqueness can be proved by independently varying every Euler coefficient among actual L-functions. Arbitrary coefficient sequences need not arise from L-functions. Uniqueness under free coefficient variation is valid only in the larger formal coefficient space.

## 4. Intrinsic operator norm

A matrix of a quadratic form is coordinate-dependent. The relevant operator norm is therefore not the raw Euclidean matrix norm. Define

\[
\|M\|_B
=
\left\|B^{-1/2}MB^{-1/2}\right\|_2.
\]

This is the spectral norm of the operator represented by the form matrix \(M\) in the packet Gram metric. The generalized eigenvalues of \((A,B)\) are the ordinary eigenvalues of

\[
B^{-1/2}AB^{-1/2}.
\]

## 5. Gaussian decay and norm convergence

Let

\[
D_V=\max_{i,j}|\mu_i-\mu_j|.
\]

For \(\log n\ge D_V\), both translated correlations satisfy

\[
|C_V(\pm\log n)_{ij}|
\le
\sigma\sqrt\pi
\exp\!\left(
-\frac{(\log n-D_V)^2}{4\sigma^2}
\right).
\]

Therefore

\[
\max_{i,j}|T_n(V)_{ij}|
\le
2\sigma\sqrt\pi
\exp\!\left(
-\frac{(\log n-D_V)^2}{4\sigma^2}
\right).
\]

Since an \(N\times N\) matrix satisfies

\[
\|M\|_2\le N\max_{i,j}|M_{ij}|,
\]

and

\[
\|B^{-1/2}\|_2^2=\lambda_{\min}(B)^{-1},
\]

we obtain

\[
\boxed{
\|T_n(V)\|_B
\le
\frac{2N\sigma\sqrt\pi}{\lambda_{\min}(B)}
\exp\!\left(
-\frac{(\log n-D_V)^2}{4\sigma^2}
\right).
}
\]

### Lemma 5.1 - superpolynomial decay

For every \(R>0\),

\[
\|T_n(V)\|_B=O_{V,\sigma,R}(n^{-R}).
\]

#### Proof

Put \(x=\log n\). For fixed \(D_V,\sigma,R\),

\[
\frac{(x-D_V)^2}{4\sigma^2}-Rx\longrightarrow+\infty
\qquad(x\to\infty).
\]

Hence

\[
\exp\!\left(-\frac{(x-D_V)^2}{4\sigma^2}\right)
=O(e^{-Rx})=O(n^{-R}).
\]

Apply the preceding norm bound. \(\square\)

### Theorem 5.2 - absolute operator-norm convergence

Assume

\[
|\beta_L(n)|=O(n^A)
\]

for some finite \(A\). Then

\[
P_L(V)=\sum_{n\ge2}\beta_L(n)T_n(V)
\]

converges absolutely in \(\|\cdot\|_B\).

#### Proof

Choose \(R>A+2\). Lemma 5.1 gives

\[
|\beta_L(n)|\,\|T_n(V)\|_B
=O(n^{A-R}),
\]

and \(A-R<-2\). The scalar majorant is summable, so the operator series converges absolutely. \(\square\)

This theorem is unconditional once the stated polynomial-growth hypothesis on \(\beta_L(n)\) is available. It uses neither RH nor GRH.

## 6. Perturbation stability

Let two coefficient sequences \(\beta\) and \(\widetilde\beta\) satisfy the convergence hypothesis, and write

\[
P_\beta(V)=\sum_{n\ge2}\beta(n)T_n(V),
\qquad
P_{\widetilde\beta}(V)=\sum_{n\ge2}\widetilde\beta(n)T_n(V).
\]

### Theorem 6.1 - coefficientwise perturbation bound

\[
\boxed{
\|P_{\widetilde\beta}(V)-P_\beta(V)\|_B
\le
\sum_{n\ge2}
|\widetilde\beta(n)-\beta(n)|\,\|T_n(V)\|_B.
}
\]

#### Proof

Absolute convergence permits termwise subtraction:

\[
P_{\widetilde\beta}-P_\beta
=
\sum_{n\ge2}
(\widetilde\beta(n)-\beta(n))T_n.
\]

The result follows from the triangle inequality in the finite-dimensional operator norm. \(\square\)

### Corollary 6.2 - generalized eigenvalue stability

Suppose two finite Weil form matrices have the same Gram matrix \(B\) and the same archimedean and pole terms, differing only in their prime coefficients. Let their ordered generalized eigenvalues be \(\lambda_1\le\cdots\le\lambda_N\) and \(\widetilde\lambda_1\le\cdots\le\widetilde\lambda_N\). Then

\[
\boxed{
|\widetilde\lambda_j-\lambda_j|
\le
\|P_{\widetilde\beta}-P_\beta\|_B
\le
\sum_{n\ge2}
|\widetilde\beta(n)-\beta(n)|\,\|T_n(V)\|_B
}
\]

for every \(j\).

#### Proof

Whiten both generalized problems using \(B^{-1/2}\), then apply Weyl's inequality for Hermitian matrices followed by Theorem 6.1. \(\square\)

## 7. Dirichlet conductor shifts

For primitive real Dirichlet characters of the same parity,

\[
W_{\chi_q}(r)
=
\log(q/\pi)
+
\Re\psi\!\left(\frac14+\frac a2+\frac{ir}{2}\right).
\]

Therefore changing \(q_1\) to \(q_2\) changes the archimedean form by

\[
\log(q_2/q_1)B.
\]

For same-parity characters \(\chi_1,\chi_2\), with no pole terms,

\[
A_{\chi_2}-A_{\chi_1}
=
\log(q_2/q_1)B
+
\sum_{n\ge2}
\bigl(\beta_{\chi_2}(n)-\beta_{\chi_1}(n)\bigr)T_n.
\]

After whitening, the conductor term is exactly the scalar operator

\[
\log(q_2/q_1)I.
\]

This identity gives the rigorous finite-operator form of the laboratory's observation that conductor enters as an additive logarithmic baseline while the Euler coefficients supply the depletion.

## 8. What has been proved, and what has not

Proved here:

- the exact universal prime-power decomposition used by the code;
- a Gaussian superpolynomial decay bound for each universal operator;
- absolute operator-norm convergence under polynomial coefficient growth;
- a coefficientwise perturbation bound;
- generalized eigenvalue stability in the Gram metric;
- the exact additive conductor identity for same-parity primitive real Dirichlet characters.

Not proved here:

- a conductor-uniform bound for every automorphic family;
- a bounded depletion constant for varying packet spaces;
- any statement about RH or GRH;
- a Hermitian construction for complex characters;
- interval certification of the perturbation constants produced by the audit script.

## 9. Implementation and audit

- `scripts/prime_operators.py` implements \(B\), \(C_V(x)\), \(T_n(V)\), intrinsic norms, decay bounds, and perturbation checks.
- `tests/test_prime_operators.py` checks exact agreement with the original `scripts/lfun.py` prime loop, linearity, Gaussian decay, and Weyl stability.
- `scripts/prime_operator_audit.py` produces `prime_operator_audit.json` and `prime_operator_audit.txt`.

The numerical audit is a regression and consistency layer. The analytic statements above do not depend on floating-point output.
