# Finite-Weil mechanisms worth carrying into Spectral Witness

Date: 8 September 2026.

## Scope and method

This is a targeted source/proof review, not a certification of every file, historical commit, or repository theorem. Live GitHub reads inspected relevant notes and code at these pinned snapshots:

| Snapshot | Commit |
|---|---|
| `main` | `2567605735e27e7fd11e464a34e8e31fc9a0e1b7` |
| `research/packet-transform-theory` | `a0f3dd7a95a9a1e1977b15cfc590e00b7d1ceaca` |
| `research/finite-weil-commutant-proof` | `81cc3d89a97077a504ccfb36d70aef3bfb1de79d` |
| `research/collision-filtration` | `294af97ea4dafa2411e82f5915604e75d0260f4a` |

The full repository could not be cloned in this runtime because GitHub DNS resolution failed. Source reads through the connected GitHub tool succeeded. The checks in this directory are independent reconstructions of selected formulas, not an upstream CI rerun. No repository files, branches, or PRs were changed.

## 1. Hermite interpolation gives explicit dual witnesses and inverse directions

Sources on the packet-transform snapshot:

- `paper/packet-transform-realization.md`, Sections 2, 5, and 6.
- `paper/exact-m-node-deepest-constant.md`, Sections 2–4.
- `paper/exact-two-node-collision-constants.md`, Sections 2–7.

For the moment map \(m_r=\sum_j u_jx_j^r\), polynomial coefficients pair with data variations as
\[
\sum_r a_r\,\delta m_r
=\sum_jp(x_j)\,\delta u_j+u_jp'(x_j)\,\delta x_j,
\quad p(x)=\sum_ra_rx^r.
\]
The old notes make this constructive. With Lagrange polynomials \(\ell_j\), they use
\[
H_j(x)=[1-2\ell_j'(x_j)(x-x_j)]\ell_j(x)^2,
\quad K_j(x)=(x-x_j)\ell_j(x)^2.
\]
The polynomials satisfy the exact value/derivative cardinal conditions, and their coefficient vectors form the rows of the inverse confluent moment Jacobian (with the node rows divided by \(u_j\)). This identity is sound under distinct nodes and nonzero weights and was independently checked exactly for sizes 2–5.

**Transfer:** use the same value/derivative cancellation architecture to propose moment inequalities and to construct alternative spectra agreeing to selected moment orders. The new order-free problem still requires global polynomial inequalities or PSD-positive competitors. A signed or complex interpolation formula is not automatically a positive spectral measure.

**Boundary:** uniqueness in the old realization note concerns an entire exponential polynomial, or a finite model under its stated order assumptions. It does not imply uniqueness from four noisy coefficients with unrestricted state count.

## 2. Kernel-to-cokernel reduction isolates genuinely observable first-order changes

Source: `paper/exact-two-node-collision-constants.md`, Lemma 2.1.

For a differentiable square matrix family \(J(h)=J_0+hJ_1+o(h)\), define
\[
K=\ker J_0,\quad L=\ker J_0^*,\quad T=P_LJ_1|_K.
\]
The nonzero singular values of \(T\) are the first-order constants of the vanishing singular values of \(J(h)\). The written proof uses block elimination by factors tending to the identity. This is a valid finite-dimensional mechanism, not an appeal to a nondegenerate eigenvalue formula at a degenerate point.

For the two-node raw moment map, the note obtains a linear scale and a cubic scale. The cubic constant is an orthogonal residual of the third jet, divided by \(12\sqrt2\). In the simple four-moment example with nodes \(0,h\) and fixed weights \(1,2\), the predicted constants are
\[
\sigma_{\min}/h^3\to1/(2\sqrt2),\qquad
\sigma_{\rm next}/h\to4/\sqrt5.
\]
Independent 100-digit controls agree with these constants. These are numerical regression checks in addition to the written proof, not interval enclosures.

**Transfer:** eliminate changes explainable by nuisance couplings before identifying the first new measurement signal. For two small parameters, analyze the actual bivariate expressions or specified scaling paths. Do not equate a full finite-parameter Jacobian exponent with an unrestricted support-recovery threshold.

## 3. The exact frame-Schur argument is stronger than crude positivity estimates

Source on main: `paper/frame-schur-proof.md`, Sections 1–5.

For the finite frame actually defined there,
\[
K(v)=\sum_{r=0}^{N-1}\frac{v^r}{r!}w_r(v)w_r(v)^T,
\]
the note derives
\[
\mu_s(v)\asymp v^s,\qquad
\langle w_k(v),u_s(v)\rangle=O(v^{s-k})\quad(k<s),
\]
and
\[
\mu_s(v)=\frac{\gamma_s^2}{s!}v^s+o(v^s),
\quad \gamma_s=\|(I-\Pi_{s-1})m_s\|.
\]
The key step solves the lower-frame Gram system, whose limiting Gram matrix remains positive definite. Positivity alone would only give the weaker estimate \(O(v^{(s-k)/2})\). The full frame equations reveal additional cancellations.

**Transfer:** when a rough norm estimate loses a power, examine exact compatibility equations and Schur complements before concluding information has been lost. Keep the weak directions whose scaling is being investigated.

**Boundary:** the finite frame identity is not an automatic exact identity for the untruncated Gaussian kernel. The note's later parity-chain application has additional context; the present audit does not certify every subsequent exceptional-width claim.

## 4. Exterior powers prevent determinant-only reasoning

Source: `paper/complete-cluster-constant-hierarchy.md`, abstract theorem in Sections 1–3.

If an analytic or continuous invertible-factor normal form \(J=A\operatorname{diag}(h^{e_i})B\) has been established, the norm of the kth exterior power of \(J^{-1}\) equals the reciprocal product of its k smallest singular values. Where the maximizing exponent set is unique, rescaling this exterior power gives a rank-one limit. Its norm supplies the exact cumulative constant.

The abstract conditional argument is sound. The application inherits the hypotheses and proof status of the claimed normal form; it does not establish that normal form by itself.

**Transfer:** inspect independent minors and cumulative singular products, not just a determinant, when classifying collision scales. A determinant is a product of eigenvalues, not a resolution threshold.

## 5. Exact symmetry analysis is available, but reduction must preserve the whole problem

Sources on the commutant snapshot:

- `paper/14_translation_span_theorem.md`.
- `paper/15_symmetric_toeplitz_commutant.md`.

The paired Gaussian translations on an equally spaced grid span the symmetric Toeplitz operator system. The proof reduces to independence of \(1,\cosh(\alpha s),\ldots\). The commutant proof diagonalizes path adjacency and computes endpoint couplings, obtaining
\[
(\mathcal T_N^{\rm sym})'=\operatorname{span}\{I,J\}
\]
for reversal \(J\), \(N\ge2\). This is real, finite linear algebra. Exact commutant-nullity tests for \(N=2,\ldots,6\) pass independently.

**Transfer:** symmetry can suggest paired positive countermodels and reduce a witness search. But it is lossless only when the support, uncertainty set, observations, and target are invariant. Reflection mixes raw moments, so independent equal raw-moment error balls are not automatically reflection-invariant. The new paired construction is an explicitly verified ansatz, not a proof that every optimizer can be chosen symmetric.

**Boundary:** span of a continuous shift family is not a proof of well-conditioned recovery from a chosen finite set of measurements. Algebra generation by matrix products is also not the same as experimentally measuring those products.

## 6. Metric-aware variational analysis and explicit remainder bounds are reusable safeguards

Sources on main:

- `paper/11_variational_foundation.md`.
- `finite_weil/operators.py`.
- `paper/14_certified_prime_tail.md`.
- `paper/12_pole_term.md` and `paper/13_pole_cancellation.md`.

The generalized Rayleigh quotient and simultaneous congruence of the form and Gram matrices are valid. The code deliberately discards Gram modes when a tolerance is provided. Its own documentation explains that this changes the trial space. Such truncation can remove the very direction under study: for example, \(B=\operatorname{diag}(1,t)\), \(A=\operatorname{diag}(1,-t)\) have generalized spectrum \(\{1,-1\}\) for every \(t>0\), but deleting the small second Gram mode leaves only \(+1\).

The prime-tail note proves an explicit analytic remainder bound but correctly labels its implementation floating point rather than interval certified. This is a template for retaining a mathematical remainder budget, not a ready-made bound for an unrelated EFT spectral tail.

The pole note derives an indefinite rank-two cross-pairing. The cancellation experiments show why omitting a required term can produce a spurious apparent spectral effect. Such signed terms must not be imported as PSD spectral weights in the current model.

## 7. Which older claims not to inherit wholesale

The later `paper/24_collision_theorem_audit.md` explicitly corrects proof and scope issues. It distinguishes the physical-coordinate raw Jacobian from affine collision charts, generic from universal complex configurations, and polynomial moments from Gaussian synthesis and the Weil/whitening pipeline.

The later `paper/28_global_collision_filtration.md` uses a specified affine-gauge source lattice. Its exponent list is not the physical-coordinate list used in raw moment sensitivity. This audit preserves those distinctions rather than treating every file labelled 'proved' as interchangeable.

Do not carry forward an infinite-dimensional operator, a global RH/GRH implication, or an order-free inverse theorem from finite residuals, finite positivity, or a finite-order normal form.

## 8. A concrete payoff, separately derived

`NEW_COUNTERMODEL.md` gives an independently derived five-atom positive competitor. It uses exact moment cancellation with a weak remote pair to remove the old \(\kappa h^3\) discrepancy. For the precisely stated baseline-centered four-matrix-moment problem it gives
\[
h^2\kappa^2/16\le\epsilon_{\rm band}\le320h^2\kappa^2,
\quad0<h\le1/16,\quad0<\kappa\le1/4.
\]
The prior proof only matched this scaling for \(h\le\kappa\). The new derivation therefore closes the exponent gap in the nearly parallel regime of this restricted benchmark, subject to independent checking of the written proof. It does not establish optimal constants, universal measurement performance, or worldwide originality.

This is an application of the repository's constructive style, not a theorem attributed to the repository.

## 9. Literature boundary

The underlying ideas have established antecedents. The live check consulted these primary sources:

- Batenkov and Yomdin, *Geometry and Singularities of the Prony Mapping*, Journal of Singularities 10 (2014), 1–25, arXiv:1301.1336. https://arxiv.org/abs/1301.1336
- Barthelme and Usevich, *Spectral Properties of Kernel Matrices in the Flat Limit*, SIAM J. Matrix Anal. Appl. 42 (2021), 17–57, arXiv:1910.14067. https://arxiv.org/abs/1910.14067
- Bertsimas and Popescu, *Optimal Inequalities in Probability Theory: A Convex Optimization Approach*, SIAM J. Optimization 15 (2005), 780–804. https://doi.org/10.1137/S1052623401399903

These establish relevant prior frameworks, not precedence or originality of the exact new matrix-valued local construction. A theorem-by-theorem novelty comparison remains necessary.

## Reproduction

- `python -S exact_checks.py`: 10 passing test methods, including 500 exact-rational parameter cases, Hermite inverse identities, PSD/support checks, and Toeplitz commutant dimensions.
- `python analytic_regressions.py`: symbolic identities (SymPy) and 100-digit regression controls (mpmath).
- `exact_results.json`, `analytic_results.json`, and the corresponding logs preserve outputs.

The scripts are new independent audit artifacts. No new Lean theorem was compiled; the source audits are mathematical review, not proof-assistant output.
