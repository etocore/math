# Joint mass–channel resolution in a two-state EFT exchange model

**Date:** 8 September 2026  
**Scope:** Four matrix-valued low-energy coefficients, two heavy scalar exchange contributions, fixed dimensionless coordinates, deterministic coefficient errors.  
**Status:** Self-contained derivations for review, symbolic identity checks, numerical controls, and one independently checkable exact-rational finite certificate. Not peer reviewed; no claim of worldwide novelty; no experimental particle measurements; not a general inverse-EFT theorem.

## Executive result

In the explicitly defined local family below, put

\[
Q=h^2+\kappa^2,
\]

where the baseline inverse-squared-mass separation is \(2h\), and \(\kappa\) measures independence of the observed coupling channels. At baseline the angle between coupling vectors is \(\theta=2\arctan\kappa\).

With four full coefficient matrices and absolute operator-norm error at most \(\epsilon\) per coefficient, the local worst-case error in the unordered inverse masses has order

\[
\boxed{\epsilon/(h^2+\kappa^2)}
\]

in the small-noise regime specified in Section 6. An upper bound is attained by a data-only block-moment pencil. A matching lower scaling follows from two explicit positive-residue exchange models whose noisy observations can coincide.

Thus recovering masses to an error small compared with their separation requires, up to fixed constants in this model,

\[
\boxed{\epsilon\ll h(h^2+\kappa^2).}
\]

For aligned channels this becomes a cubic precision requirement in \(h\). Independent channels can change it to a requirement linear in \(h\), with a factor \(\kappa^2\). This is a statement about local mass reconstruction with nuisance couplings, not about detecting the existence of a second particle in every possible model.

The crossover is a specialized consequence of established moment/pencil machinery. The potentially useful result here is the complete two-sided calculation, the physically admissible ambiguity construction, and the non-oracle exact error certificate. Literature precedence for this exact joint specialization remains unestablished.

## 1. Physical and observational assumptions

Use a fixed reference mass to make

\[
x_j=M_{\rm ref}^2/M_j^2
\]

dimensionless. All coefficients and error norms are in a fixed normalization, not rescaled by the unknown collision size. For a restricted tree-level heavy-scalar exchange response, after known contact/light-sector terms have been removed, write

\[
\mathcal A(z)=\sum_{j=1}^{2}\frac{v_jv_j^T}{1-zx_j},
\qquad
C_r=\sum_{j=1}^{2} x_j^r v_jv_j^T,
\quad r=0,1,2,3.
\]

The residue matrices are positive semidefinite and rank one. Real couplings are sufficient for this work. We assume \(0\le x_j\le X_{\max}\) and exactly two visible exchange states, with the lifted feature matrix defined below of rank two. Degenerate mass values are permitted if their channel couplings still supply rank two.

Observe complete symmetric matrices

\[
Y_r=C_r+E_r,\qquad \|E_r\|_2\le e_r.
\]

These are deterministic bounds, not standard deviations. Complete coefficient matrices, their error budgets, the state-count assumption, and the support bound are substantive inputs. They are not claimed to be automatically accessible in a collider experiment.

An additional known remainder can be absorbed in the coefficient budgets. An unknown continuum, arbitrary contact terms, an unbounded extra-state contribution, or a different spectral representation is outside the theorem.

The scalar correspondence with the finite-Weil collision branch is

\[
c_r=\sum_j u_jx_j^r.
\]

The physical-coordinate Smith exponents for two nodes are \(0,0,1,3\). These characterize the full weight-and-position Jacobian, not the mass error alone. All proofs here are direct and do not require assuming the branch's general Smith theorem.

## 2. Lift channel information and coefficient order together

Let \(V=[v_1\ v_2]\), \(X=\operatorname{diag}(x_1,x_2)\). Define

\[
H_0=\begin{pmatrix}C_0&C_1\\C_1&C_2\end{pmatrix},
\qquad
H_1=\begin{pmatrix}C_1&C_2\\C_2&C_3\end{pmatrix},
\qquad
O=\begin{pmatrix}V\\VX\end{pmatrix}.
\]

Then exactly

\[
H_0=OO^T,\qquad H_1=OXO^T.
\]

This block-Hankel/observability factorization is standard matrix-moment and realization mathematics, not an originality claim. Its useful feature is that \(O\) can have full column rank even when \(V\) does not: different inverse masses can supply independence across coefficient orders. Conversely, independent coupling columns can supply rank even if masses coincide.

For arbitrary two coupling vectors with \(u_j=\|v_j\|^2\), let

\[
c=\frac{|v_1^Tv_2|}{\|v_1\|\|v_2\|}\in[0,1].
\]

The two nonzero eigenvalues of \(H_0\) are the eigenvalues of \(O^TO\), whose determinant is

\[
\boxed{
\det(O^TO)=u_1u_2\left[
(1+x_1^2)(1+x_2^2)(1-c^2)+c^2(x_1-x_2)^2
\right].
}
\]

**Proof.** The diagonal entries of \(O^TO\) are \(u_j(1+x_j^2)\); the squared off-diagonal entry is \(u_1u_2c^2(1+x_1x_2)^2\). Use

\[
(1+x_1^2)(1+x_2^2)-(1+x_1x_2)^2=(x_1-x_2)^2.
\]

This identity makes the two sources of distinguishability explicit. It does not yet give a noise theorem or an optimality result.

## 3. An a posteriori spectral enclosure with no oracle subspace

Build \(\widehat H_0,\widehat H_1\) from the observed \(Y_r\). Their error norms are bounded by

\[
\eta_0\le\left\|\begin{pmatrix}e_0&e_1\\e_1&e_2\end{pmatrix}\right\|_2,
\qquad
\eta_1\le\left\|\begin{pmatrix}e_1&e_2\\e_2&e_3\end{pmatrix}\right\|_2.
\]

Here and below \(\eta_i\) denotes a chosen upper bound; equality is not required. The maximum row sum of either nonnegative budget matrix is also a valid bound. In particular, \(e_r=\epsilon\) gives \(\eta_0=\eta_1=2\epsilon\).

### Proposition 1: any verified compression works

Choose any full-column-rank real matrix \(P\) with two columns, possibly entirely from the noisy observations. Set

\[
S=P^TP,\qquad \widehat B=P^T\widehat H_0P,
\qquad \widehat A=P^T\widehat H_1P.
\]

Suppose a number \(\beta>\eta_0\) has been verified to satisfy

\[
\widehat B\succeq\beta S.
\]

If the exact target has the two-state representation of Section 1, the ordered generalized eigenvalues \(\widehat x_j\) of \((\widehat A,\widehat B)\) satisfy

\[
\boxed{
\max_j|\widehat x_j-x_j|
\le r:=\frac{\eta_1+X_{\max}\eta_0}{\beta}.
}
\]

The implementation checks the stronger strict inequality \(\widehat B-\beta S\succ0\) because it is easy to verify exactly.

### Proof

For the exact compressed metric \(B=P^TH_0P\),

\[
B\succeq (\beta-\eta_0)S\succ0.
\]

But \(B=(P^TO)(P^TO)^T\). Thus the square matrix \(P^TO\) is invertible. Consequently the exact compressed pencil

\[
(P^TH_1P,P^TH_0P)
\]

has the exact spectrum \(\{x_1,x_2\}\). This is true even if \(P\) is not close to the exact signal subspace.

For any nonzero coefficient vector \(z\), let \(q=z^TAz/(z^TBz)\). Since \(0\preceq H_1\preceq X_{\max}H_0\), one has \(0\le q\le X_{\max}\). Then

\[
\widehat q-q
=
\frac{z^T(\widehat A-A)z-qz^T(\widehat B-B)z}
{z^T\widehat Bz}.
\]

Its magnitude is at most

\[
\frac{(\eta_1+X_{\max}\eta_0)z^TSz}{\beta z^TSz}.
\]

Apply the generalized Rayleigh min–max principle to the two quotient functions on the same coefficient space. This proves the ordered eigenvalue bound. QED.

### Consequences and boundaries

The projector need not be estimated with a separate Davis–Kahan error term: exact two-state algebra plus the verified metric condition suffices. This is not a statement that noisy subspaces are generally exact.

A numerical proposal can be obtained from the leading two eigenvectors of \(\widehat H_0\). A rational approximation to that proposal is equally legitimate if it passes the exact metric check. The guarantee is conditional on rank two; extra unbudgeted states invalidate that step.

Data can certify a lower bound of two on lifted rank if the second eigenvalue exceeds the error budget. Finite noisy data cannot, in general, rule out arbitrary additional states of arbitrarily small strength. Our certificate therefore does NOT infer the exact state count from data.

Nonoverlapping mass-coordinate intervals certify a resolved splitting within the assumed model. Rank two alone does not certify two distinct masses. Individual coupling eigenvectors can remain ambiguous even if the unordered spectrum is enclosed.

## 4. A physically admissible joint-collision family

Fix \(x_*=1/2\), and define

\[
0<h\le1/4,\quad 0\le\kappa\le1/4,\quad 0\le t\le h,
\]

\[
D=\begin{pmatrix}1&0\\0&\kappa\end{pmatrix},
\qquad
T_t=\begin{pmatrix}1/2&h\\h&1/2+t\end{pmatrix},
\qquad
C_r(t)=DT_t^rD.
\]

The eigenvalues are

\[
x_\pm(t)=\frac12+\frac t2\pm\sqrt{h^2+t^2/4}.
\]

They lie in \([1/4,1)\). Diagonalize \(T_t=R_tX_tR_t^T\), and set \(V_t=DR_t\). Then

\[
C_r(t)=V_tX_t^rV_t^T,
\]

so every member is a valid two-state positive-residue model. When \(\kappa=0\), both states still have nonzero residues in the first channel for \(h>0\); the second channel is redundant. No state is being silently removed as the lower-bound construction varies \(t\).

Indeed, each residue strength is bounded below by \((1-1/\sqrt5)/2\) in this parameter box. At \(t=0\),

\[
v_\pm=\frac1{\sqrt2}(1,\pm\kappa)^T,
\qquad
\cos\theta=\frac{1-\kappa^2}{1+\kappa^2},
\quad \theta=2\arctan\kappa.
\]

For \(0\le t\le h\), the angle changes only by bounded factors; it does not jump from nearly parallel to independent as part of the ambiguity construction. More explicitly, its sine divided by the baseline sine lies between 1 and \(\sqrt5/2\) when \(\kappa>0\).

The baseline mass gap is \(2h\); for general \(t\) the gap is between \(2h\) and \(\sqrt5h\). The center is allowed to move. Treating the center and residues as unknown is essential for a meaningful inverse problem with nuisance parameters.

## 5. Uniform upper bound through the joint collision

The nonzero spectrum of \(H_0\) equals the spectrum of

\[
G_t=D^2+T_tD^2T_t.
\]

At a general center \(c\), its entries are

\[
G_{00}=1+c^2+\kappa^2h^2,
\quad
G_{01}=h[c+\kappa^2(c+t)],
\quad
G_{11}=h^2+\kappa^2[1+(c+t)^2],
\]

and direct expansion gives

\[
\det G_t=h^2(1+\kappa^4)
+\kappa^2\left[1+c^2+(c+t)^2+(c(c+t)-h^2)^2\right].
\]

For \(c=1/2\) in the stated parameter box, let \(Q=h^2+\kappa^2\). Then

\[
\boxed{\frac12Q\le b:=\lambda_2(H_0)\le2Q,}
\]

where \(\lambda_2(H_0)\) means the smaller of its two positive eigenvalues.

**Proof.** The determinant is at least \(Q\). The trace is at most

\[
1+\tfrac14+\tfrac1{16}
+\tfrac1{16}(1+\tfrac1{16}+\tfrac9{16})
<2.
\]

Hence \(b=\det G_t/\lambda_{\max}(G_t)\ge Q/2\). For the upper bound, use \(b\le G_{11}\le h^2+(25/16)\kappa^2\le2Q\). QED.

For equal coefficient errors \(\epsilon\), select the leading two-dimensional subspace of \(\widehat H_0\) in exact arithmetic. Its observed metric floor satisfies

\[
\widehat b\ge b-2\epsilon.
\]

If \(\epsilon<Q/8\), then \(\widehat b>Q/4>2\epsilon\). Proposition 1, with \(X_{\max}=1\), gives the conservative bound

\[
\boxed{\max_j|\widehat x_j-x_j|\le16\epsilon/Q.}
\]

This is an existence/algorithmic upper bound in exact or sufficiently accurate arithmetic. The rational certificate producer is not claimed to succeed at every arbitrarily small scale with fixed binary64 precision; its verifier checks every certificate it does return without trusting binary64.

## 6. A matching local lower scaling: different theories, shared data

Subtract the baseline \(C_r(0)\). At center \(c=1/2\), exact differences are

\[
E_0=0,
\qquad
E_1=\begin{pmatrix}0&0\\0&\kappa^2t\end{pmatrix},
\]

\[
E_2=\begin{pmatrix}
0&\kappa ht\\
\kappa ht&\kappa^2(t+t^2)
\end{pmatrix},
\]

\[
E_3=\begin{pmatrix}
h^2t&\kappa h(\tfrac32t+t^2)\\
\kappa h(\tfrac32t+t^2)&
\kappa^2(\tfrac34t+\tfrac32t^2+2h^2t+t^3)
\end{pmatrix}.
\]

Let \(d_C(t)=\max_{0\le r\le3}\|E_r\|_2\). Then

\[
\boxed{\frac12 tQ\le d_C(t)\le3tQ.}
\]

**Lower bound.** The \((2,2)\) entry of \(E_1\) is \(\kappa^2t\), and the \((1,1)\) entry of \(E_3\) is \(h^2t\). Thus

\[
d_C(t)\ge t\max(h^2,\kappa^2)\ge tQ/2.
\]

**Upper bound.** For a symmetric \(2\times2\) matrix, the operator norm is at most the sum of the magnitudes of its diagonal entries and one off-diagonal magnitude (decompose it into two diagonal matrices and one symmetric off-diagonal matrix). Use \(\kappa h\le(\kappa^2+h^2)/2\), \(0\le t\le h\le1/4\). This gives

\[
\|E_1\|\le tQ,\quad
\|E_2\|\le\tfrac74tQ,\quad
\|E_3\|\le\tfrac{35}{16}tQ<3tQ.
\]

The ordered spectral distance obeys

\[
\|x(t)-x(0)\|_\infty\ge t/2.
\]

Now choose

\[
t=\min\left(h,\frac{2\epsilon}{3Q}\right),
\qquad
Y_r=\tfrac12[C_r(0)+C_r(t)].
\]

The same \(Y_r\) lies within \(\epsilon\) of each theory in every coefficient. Any estimator, deterministic or otherwise using only these data, must have worst-case expected or deterministic error at least half the spectral distance for one of the two hypotheses; the deterministic triangle inequality is sufficient here. Therefore

\[
\boxed{
R_{h,\kappa}(\epsilon)
\ge\min\left(\frac h4,\frac{\epsilon}{6Q}\right),
}
\]

where \(R\) is the deterministic minimax error for the local family \(t\in[0,h]\), measured in the ordered/sorted \(\ell^\infty\) spectral distance, with independent operator-norm coefficient error balls. The estimator may even be told the family parameters \(h,\kappa\); the shared observation still prevents distinguishing its members.

Combining upper and lower bounds, for example when \(0<\epsilon\le hQ/100\), gives

\[
\boxed{
\frac{\epsilon}{6(h^2+\kappa^2)}
\le R_{h,\kappa}(\epsilon)
\le\frac{16\epsilon}{h^2+\kappa^2}.
}
\]

The constants are deliberately conservative, not optimized.

### Resolution interpretation

To recover masses to an error small compared with their gap, the relevant scale is \(\epsilon\sim hQ\), up to fixed constants. A sufficient condition making the returned intervals disjoint for every allowed noise realization is \(\epsilon<hQ/32\), using the conservative upper constant above. A lower obstruction at the same power-law scale follows by taking \(t=h\).

- If \(\kappa\ll h\): the precision scale is \(h^3\).
- If \(h\ll\kappa\): the precision scale is \(h\kappa^2\).
- The crossover is \(h\) comparable to \(\kappa\).

This is NOT a universal particle-count detection threshold. For example, a known equal-weight two-state model versus a single state can expose a variance at order \(h^2\), a different question. It is also NOT a claim about all EFT coefficients, all channel configurations, or all error distributions.

## 7. Why this is connected to the finite-Weil collision work

At \(\kappa=0\), the first-channel differences satisfy exactly

\[
\Delta c_0=\Delta c_1=\Delta c_2=0,
\qquad \Delta c_3=h^2t.
\]

For \(t\) of order \(h\), two different mass spectra are separated in the data only at order \(h^3\). The masses move by order \(h\), while the nuisance weights change by order one. This is compatible with the raw two-node Jacobian spectrum \(0,0,1,3\) without incorrectly identifying the smallest full-Jacobian singular value with the mass-only error rate.

The channel deformation preserves \(C_0\) exactly but creates additional data differences at orders \(\kappa^2t\) and \(\kappa ht\). After combining channel and coefficient information, the common denominator becomes \(h^2+\kappa^2\).

The useful connection is therefore the geometry of nearly indistinguishable theories, not a proposed identification of primes with particles.

## 8. Exact-rational finite certificate

`rational_certificate.py` contains two distinct stages:

1. **Proposal:** floating arithmetic proposes a two-dimensional compression basis.
2. **Verification:** represent that basis exactly by rational numbers; perform all acceptance checks, matrix products, metric-floor tests, and root enclosures using Python integers and `Fraction` only.

For the compressed \(2\times2\) pencil, \(\det(\widehat A-x\widehat B)\) is a rational quadratic. Its square-root discriminant is enclosed using integer square roots of scaled integers. Sylvester's criterion checks \(S\succ0\) and \(\widehat B-\beta S\succ0\). The rational radius from Proposition 1 is added to the exact root intervals.

The verifier can run with `python -S`, without loading NumPy, SciPy, or any third-party package. It rejects a forged metric floor and forged spectrum interval. It is a small exact arithmetic checker, not a formally verified proof assistant. Its logical guarantee is conditional on the stated model, support, and input error bounds.

### Worked example

Take

\[
h=1/1000,\quad\kappa=1/5,\quad t=0,\quad\epsilon=1/10^6.
\]

The true inverse masses are \(0.499\) and \(0.501\). The observed coefficients have explicit rational symmetric perturbations, verified exactly to obey the operator-norm budgets. The reconstruction receives no hidden masses, gap, coupling parameter, or exact subspace.

The returned exact rational intervals have the following **outward-widened decimal presentation**:

\[
x_1\in[0.498909,\ 0.499078],
\qquad
x_2\in[0.500915,\ 0.501084].
\]

They are disjoint. The rational common error radius is approximately \(8.42087\times10^{-5}\).

Using only the first channel at the same error level, the certificate producer abstains because the metric is unresolved. More importantly, an explicit alternative \(t=h\) fits the same first-channel observations within their error budgets. Its spectrum is approximately

\[
(0.499381966,\ 0.501618034).
\]

The first three scalar coefficients are exactly unchanged; the fourth changes by \(h^3=10^{-9}\). This provides a genuine information obstruction, not merely an algorithm failure. In the full matrix data, the second channel distinguishes the theories; already \(\Delta(C_1)_{22}=4\times10^{-5}\).

This does not compare equal experimental costs or equal total numbers of scalar observations. The full matrix observation contains genuinely more information.

## 9. Executed numerical and symbolic checks

`run_experiments.py` records:

- Exact symbolic expansion of the metric determinant and all coefficient-difference formulas.
- 3,000 floating-point trials over mass separations, coupling parameters, nuisance deformations, channel rotations, and noise levels. The estimator sees only coefficient matrices, budgets, and a support bound.
- 90 explicit ambiguity pairs, checking their coefficient distance scaling and common-midpoint behavior.
- One rational demo with exact input-error verification and exact conditional spectral enclosure.
- Forged-certificate rejection checks.

Results: 1,823 trials returned disjoint intervals; 1,164 returned overlapping spectral enclosures; 13 abstained for insufficient rank signal. No coverage failures occurred among returned floating-point enclosures in this sweep, using the recorded numerical tolerance. The largest observed error/radius ratio was about 0.538. The sweep does not itself prove worst-case coverage or constitute an exact certificate.

All 14 unit tests passed. The exact certificate was separately verified under `python -S`. Environment versions, seeds, full CSV rows, and logs are included.

## 10. Originality comparison and claim boundary

### What is already established

- Matrix moments and UV-spectrum reconstruction from EFT coefficients: Wan and Zhou (2025).
- Reconstruction of amplitude poles/zeros through Hankel pencils and logarithmic derivatives: Calisto et al. (2026).
- Moment/Vandermonde collision geometry, positive-source super-resolution, and sharp scalar recovery limitations: Batenkov and collaborators; Liu and Ammari.
- Multi-observation spectral stability theory: Li et al. (2022).

We do not claim to have invented any of those frameworks. The determinant identity and basic Rayleigh quotient estimate are elementary. Our calculations do not establish that the exact two-parameter specialization has never appeared in matrix-moment or system-identification literature.

### What this research unit adds to our project

- A fully specified four-coefficient observation model.
- A joint mass/channel observability scale.
- A valid family of competing positive-residue theories, giving a matched local lower scaling rather than relying on random tests.
- A data-dependent compression theorem avoiding an oracle signal subspace.
- An exact-rational, independently checkable finite enclosure for a concrete noisy example.

The local two-state result is substantially narrower than the previously proposed general resolution theorem. It should be reviewed as a self-contained mathematical proposition, not marketed as a new physical principle.

### Unresolved physics/application questions

The main next question is whether the result survives a realistic observation map: which coefficient entries are measurable, with what covariance and systematic theory error? Missing entries cannot simply be filled in, and an error standard deviation cannot be substituted for a deterministic bound without a stated statistical coverage construction.

Three or more states, nested mass clusters, partial coupling rank, loops/cuts, and unknown additional heavy contributions are not handled by the local minimax theorem. The general a posteriori compression idea can be extended under suitable exact-rank assumptions, but that is not a solution to unknown-rank UV reconstruction.

## 11. Sources inspected on 8 September 2026

1. S.-L. Wan and S.-Y. Zhou, *Matrix moment approach to positivity bounds and UV reconstruction from IR*, JHEP 02 (2025) 168. https://arxiv.org/abs/2411.11964 ; https://link.springer.com/article/10.1007/JHEP02%282025%29168
2. F. Calisto, C. Cheung, G. N. Remmen, F. Sciotti, M. Tarquini, *Inverse Problem in Effective Field Theory*, Phys. Rev. Lett. 137 (2026) 071601. https://arxiv.org/html/2604.15423v2 ; DOI 10.1103/9gtg-yjmv
3. P. Liu and H. Ammari, *Super-resolution of positive near-colliding point sources*, arXiv:2212.00536. https://arxiv.org/abs/2212.00536
4. D. Batenkov, G. Goldman, Y. Yomdin, *Super-resolution of near-colliding point sources*, arXiv:1904.09186. https://arxiv.org/abs/1904.09186
5. W. Li, Z. Zhu, W. Gao, W. Liao, *Stability and Super-resolution of MUSIC and ESPRIT for Multi-snapshot Spectral Estimation*, arXiv:2105.14304; IEEE Transactions on Signal Processing (2022). https://arxiv.org/abs/2105.14304
6. `etocore/finite-Weil`, `research/collision-filtration`, `paper/23_raw_moment_smith_theorem.md`, fetched blob SHA `245655afdd94d8268557d5ec3b2f04804e27d7c0`. https://github.com/etocore/finite-Weil/blob/research/collision-filtration/paper/23_raw_moment_smith_theorem.md
7. Prior conversation artifact `physics_bridge.md`, dated 8 September 2026. Its exact full-rank-channel pencil and perturbation calculation were used as the starting point; the current work lifts them to mixed channel/moment information.
