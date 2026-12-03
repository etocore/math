# Cross-field research map: finite-information inverse seesaw

**Prepared 9 September 2026. Research synthesis for future work, not a new repository claim.**

No repository files, pull requests, or certificate acceptance predicates were changed. This memo separates original-paper results, elementary calculations made in this session, and proposed research. It does not establish literature novelty, a new noisy matrix theorem, an experimentally usable sterile-mass bound, or an all-loop completion.

## Executive finding

The most actionable connection is between paired seesaw residues and the covariance/pseudo-covariance formalism for complex signals. It supplies a constructive description of which *aggregate residues at a fixed mass* can come from underlying Majorana coupling columns. Allowing arbitrary multiplicity weakens uniqueness but makes this local feasibility problem a convex positive-semidefinite cone.

A second connection, to symmetry-protected pseudo-Dirac neutrinos, supplies an essential negative control: arbitrary normal spectra can be lifted so that the entire anomalous tower vanishes. This makes a phase-independent claim that anomalous data always improve mass resolution untenable. It does not contradict the repository's phase-coherent-baseline theorem.

Semiparametric information geometry suggests how to identify new measurements that cannot be imitated by nuisance spectra or phase changes. Causal matrix interpolation suggests using genuine finite-energy response data directly instead of first trying to infer a long Taylor series. These connections point toward a classification of identifiable physical statements, not an indiscriminate extrapolation of a single h/kappa power law.

## 1. What was inspected and what the tools actually contributed

The inspected GitHub head of draft PR #7 was `7bb9f47a3c24b6563dcaa84194d347ccb24e58f9`, branch `research/seesaw-two-tower-resolution`, in `etocore/spectral-witness`. The actual `PHASE_ROBUST_SUPPORT.md` was read, not only the older PR description. Its h^4 theorem is centered on a two-mass baseline with coherent anomalous phases, while competitors can have arbitrary phases and multiplicity. This distinction is preserved here.

Consensus supplied useful leads in complex-signal statistics, matrix analytic continuation, semiparametric quantum estimation, approximate positive-measure reconstruction, and symmetry-protected seesaws. Fetched Consensus records were used as discovery metadata; original paper text or publisher records were then consulted for the main claims. Publication years are distinguished from preprint years.

Acumen was queried on inverse EFT, incomplete quantum inference, and spectral analytic continuation. The returned nearest-neighbor facts were mostly general accelerator, funding, or quantum-company news. They supplied no technical result used below. Feedback was sent about this mismatch. No technical conclusion in this memo relies on those news records.

The Wolfram context endpoint returned an error, but its computational kernel worked. It checked the complex factorization below with symbolic matrix entries and the Stieltjes divided-difference identity. An additional local exact SymPy script checks concrete controls. Neither is a substitute for independent theorem review.

## 2. Existing seesaw objects and normalization

In the tree-level source-kernel setting under discussion, use a fixed mass reference to make inverse masses dimensionless, and write

\[
B_n=\sum_i x_i^n u_i u_i^\dagger,\qquad
A_n=\sum_i x_i^{n-1/2}u_i u_i^T,\qquad x_i>0.
\]

These follow from the tower definitions in Lu [1] after absorbing the mass factors in the couplings. This is not a statement that arbitrary independently fitted SMEFT coefficients already form these towers. Source-kernel operators, basis changes, renormalization, and observable matching must be treated explicitly before a physical application.

At a fixed mass location x, define normalized aggregate matrices

\[
R=\sum_j u_j u_j^\dagger,\qquad S=\sum_j u_j u_j^T.
\]

This S has its known mass factor removed: in Lu's aggregate convention it equals S_Lu/M. The contributions at this mass are x^n R and x^(n-1/2) S. R is Hermitian and S is symmetric.

Lu's Section VI.2, equations (65)-(66), gives the aggregate compatibility block and a multiplicity rank lower bound. It does not identify normal rank with the number of distinct masses. Our task is not to rediscover those statements, but to connect their constructive converse and noisy use to established matrix theory.

## 3. Connection A: complex covariance supplies a constructive residue cone

### 3.1 Established result being imported

Complex signal processing uses a Hermitian covariance R and a symmetric pseudo-covariance S. Its augmented covariance is

\[
G(R,S)=\begin{pmatrix}R&S\\\bar S&\bar R\end{pmatrix}.
\]

The paired feasibility criterion G >= 0 and the corresponding realification are standard in this literature. See Schreier-Scharf [2] and, explicitly, Theorems 1 and 3 of Zeng et al. [3]. This is an algebraic equivalence of structures, not a claim that neutrinos are random communication signals, nor that their residues equal an experimental covariance matrix.

### 3.2 Elementary consequence for the fixed-mass seesaw problem

For fixed exact R=R^dagger and S=S^T, the following are equivalent:

1. There are finitely many complex columns u_j giving both aggregate sums above.
2. G(R,S) is positive semidefinite.

Necessity follows by summing the outer products of (u_j, conjugate(u_j)). For sufficiency let

\[
Q=\frac1{\sqrt2}\begin{pmatrix}I&iI\\I&-iI\end{pmatrix}.
\]

The conjugation symmetry makes H=Q^dagger G Q a real symmetric PSD matrix. Factor it over the reals as H=VV^T, retaining only rank(H) nonzero columns. If v=(a,b) is one real column, Qv=((a+ib)/sqrt(2),(a-ib)/sqrt(2)) has the required conjugate-pair form. Summing those columns reconstructs G and hence R,S.

This also proves the exact minimum number of columns in this fixed-support realization:

\[
N_{\min}=\operatorname{rank}G.
\]

A representation with N columns cannot have rank above N, and realification constructs one attaining equality. This is a minimum over tree-level residue factorizations at an already specified mass, not the actual number of particles in nature and not a distinct-mass counter. Extra decoupled columns and nonminimal decompositions are not excluded.

### 3.3 Canonical coherence coordinates and an explicit construction

When R is positive definite on its r-dimensional supported range, form

\[
K=R^{-1/2} S R^{-T/2}=V\operatorname{diag}(s_1,\ldots,s_r)V^T
\]

by Takagi factorization. PSD of G is equivalent to 0 <= s_j <= 1. Write w_j=R^(1/2)V e_j, then choose

\[
u_{j,+}=\sqrt{(1+s_j)/2}\,w_j,\qquad
u_{j,-}=i\sqrt{(1-s_j)/2}\,w_j.
\]

Direct multiplication gives the required R and S. The nonzero number of columns is 2r minus the number of s_j equal to one. This is an explicit way to turn an admissible aggregate pair into couplings.

For example R=I_2 and S=diag(1,3/5) are realized by

\[
(1,0)^T,\quad (0,2/\sqrt5)^T,\quad (0,i/\sqrt5)^T.
\]

The augmented eigenvalues are 2, 8/5, 2/5, 0, so the minimum is three columns at one mass. Normal rank is only two. Wolfram checked the more general factorization with a fully symbolic complex 2x2 congruence; the local script checks this example independently.

### 3.4 What this opens, and what it does not

For known candidate support points, all admissible aggregate residues can be optimized in a structured PSD cone and then explicitly realized. The optimizer need not guess an arbitrary number of individual phases or Yukawa columns. That is a useful route to *seesaw-valid* countermodels rather than matrices that merely pass unrelated Hankel tests.

For unknown support, put s=sqrt(x). The pair can be treated as a structured PSD matrix-valued measure, observed through even kernels s^(2n) in its R block and odd kernels s^(2n-1) in its S block. A_0 requires inverse-power integrability, or a declared positive lower support endpoint; it must not be inserted at s=0 without treatment. A finite atomic feasible measure can be factored support point by support point as above.

However, a finite collection of PSD Nambu/Hankel matrices does not by itself prove existence of the full supported matrix measure. Missing moments, support localizers, and extension/flatness conditions remain genuine constraints. The construction is an exact *pointwise residue* result, not a completed truncated-moment sufficiency theorem.

In finite noisy data, rank and whitening require particular care. A tiny measured eigenvalue must not be inverted or discarded without a justified uncertainty statement. Near rank boundaries the correct question is which lower-rank models remain compatible, rather than the exact algebraic rank of rounded input.

## 4. Connection B: approximate lepton number is a physically motivated blind direction

### 4.1 Source context

Symmetry-protected low-scale seesaws use nearly degenerate pseudo-Dirac pairs. Their opposing Majorana contributions can suppress lepton-number-violating signals. Fernandez-Martinez, Marcano and Naredo-Tuero [4] analyze how distinct low-scale constructions can share leading EFT information while having different heavy splittings. This means phase cancellation deserves a central benchmark, not treatment solely as adversarial algebra.

### 4.2 An all-orders-in-moment-index counterconstruction

Take any normal residue u u^dagger at x. Replace it by two degenerate columns

\[
u_+=u/\sqrt2,\qquad u_-=i u/\sqrt2.
\]

The sum of u_j u_j^dagger is unchanged, while the sum of u_j u_j^T vanishes. Therefore this replacement preserves every B_n and makes every A_n exactly zero.

Apply it to both sides of any positive normal-moment ambiguity. The resulting seesaw spectra preserve that ambiguity and agree in the *entire* anomalous tower. In particular the usual two- versus three-location normal example becomes four versus six Majorana columns at two versus three mass locations. B_0 through B_3 agree, and A_n=0 for every n>=0. The local regression explicitly checks n=0,...,8; the pair cancellation proves all n.

This does not contradict the current h^4 result: that result is centered on coherent, nonzero anomalous baseline data. It does rule out a phase-uniform assertion that enough anomalous coefficient orders must always improve a fixed normal-data inverse problem when multiplicity is unrestricted.

This is a tree residue construction and the familiar exact-pair cancellation. It is not a new all-loop theorem about a phenomenological model, nor a fit to neutrino observations.

### 4.3 How coherence loss enters the existing witness

For equal normal weights at c-h and c+h, let s_minus=sqrt(c-h), s_plus=sqrt(c+h), and relative anomalous phase phi. Put S0=(s_minus+s_plus)/2. Direct algebra gives

\[
|A_1|^2=S_0^2-s_-s_+\sin^2(\phi/2).
\]

Thus delta=S0-|A1| is nonnegative and, for small phi, delta is approximately sqrt(c) phi^2/8 as h tends to zero. The current Hermite witness has positive sqrt-kernel coefficient 192/(5h^4). Replacing coherent A1 by its phase-reduced modulus spends 192 delta/(5h^4) of its baseline margin. Its sufficient condition therefore needs coherence loss of order h^4, in addition to measurement errors of that order.

This only characterizes the current witness. It is not a proven universal phase threshold; a fuller paired-tower observation set or another witness may perform differently. The real future target is a joint classification in mass gap, phase coherence, flavor geometry and uncertainty, with separate coherent and symmetry-protected limits.

## 5. Connection C: semiparametric inference identifies what cannot be imitated

Tsang, Albarelli and Datta [5] develop quantum semiparametric estimation: infer a small number of functionals while allowing a much larger unknown state. Tsang's July 2026 preprint [6] further develops classical/quantum channel and statistical geometry. These are directly relevant conceptual comparators, although their smooth local estimation bounds are not the same objects as our global spectral-band certificates.

The following is a conventional local Gaussian illustration, not a new claim from our project. Stack real and imaginary observed components into y. Let a target deformation have data derivative j and nuisance deformations have derivatives forming columns of J_N. With positive definite measurement covariance Gamma, the component not reproducible by nuisance changes is

\[
j_{eff}=(I-\Pi_{\mathrm{range}(\Gamma^{-1/2}J_N)})\Gamma^{-1/2}j.
\]

The squared norm is the efficient local information in this elementary model. Adding a measured quantity helps only when it adds a distinguishable component after the nuisance effects and actual errors are accounted for.

The connection to our collision work is a research inference: the first derivative can vanish or be imitated; then one must examine the first higher jet that survives. Finite-Weil's Hermite cancellations describe exactly this kind of delayed visibility algebraically. Semiparametric geometry adds the correct measurement/noise metric.

Important obstacle: positive spectra live on a cone. At an atomic boundary, admissible perturbations are not all signed directions. A tangent *space* obtained by permitting unphysical negative weights can exaggerate ambiguity. We would need an analysis of realizable tangent cones/higher-order perturbations and finite positive countermodels. Fisher information or a Cramer-Rao inequality alone cannot establish our discontinuous support statement.

For the full observed Nambu block, singular values of B1^(-1/2) A1 (B0^T)^(-1/2) are canonical-correlation-like invariants on validated ranges. They need not isolate phase effects: different mass weights also enter. They are useful coordinates to investigate, not a universal replacement for all geometry by a single scalar D.

## 6. Connection D: causal interpolation can work with the measurements actually available

Huang, Gull and Lin [7] study noisy matrix-valued Green-function continuation with causality constraints, pole proposals, and semidefinite relaxation. Their setting is different physically, but the positive resolvent structure overlaps with normal seesaw responses. This is a mature comparison field, not a claim that positivity-based continuation is new.

For a normalized scalar or matrix measure, consider

\[
G(t)=\int\frac{d\mu(x)}{1+tx},\qquad t>0.
\]

Then, for t_i != t_j,

\[
\frac{G(t_i)-G(t_j)}{t_j-t_i}
=\int\frac{x\,d\mu(x)}{(1+t_i x)(1+t_j x)}.
\]

The completed block kernel is a Gram object. On the diagonal its limit is -G'(t_i); that derivative must not be silently treated as measured. Complex Nevanlinna-Pick formulations provide related kernels from appropriate complex response values, but one must derive which values are actually available in the physical problem.

A future certificate could work with finite-energy resolvent kernels or other properly matched observables directly. A rational function lying below a spectral-window indicator can be integrated using the actual response samples. This avoids pretending that a few observations independently determine many high Taylor coefficients.

Two restrictions are nonnegotiable. Actual kernel samples must be independently measured or supplied by a validated calculation. And if a numerical algorithm projects noisy data onto a causal cone, the final statement must still refer to the original justified uncertainty region, not treat that fitted projection as exact observations.

## 7. A correction to the proposed log-derivative hybrid

Calisto et al. [8] use a nonlinear amplitude transformation involving A'/A to extract tree-level pole/zero structure. That representation is a relevant algorithmic and analytic comparator.

But calculating A'/A coefficients from the *same noisy coefficient vector* does not create a second information channel. The two representations share all input uncertainty. Indistinguishable coefficient prefixes remain indistinguishable under the corresponding deterministic transformation. Nonlinear reparameterization may expose algebraic structure or aid proposal generation; it does not create an independent constraint that excludes an otherwise compatible spectrum.

Independent physical measurements of another response, stronger justified physical constraints, or new coefficient orders can add information. Duplicating transformed observations and giving them independent errors cannot.

Likewise, Nambu doubling is not a declaration of a new physical subsystem or an entangled bipartition. An entanglement witness should not be imported merely because a doubled PSD matrix resembles a density matrix.

## 8. Recommended future mathematical target

A concrete candidate program is:

**Determine which finite noisy paired EFT observations force distinct mass bands, which only force additional coupled Majorana directions at an already known mass, and which remain ambiguous because of phase cancellation.**

First establish the exact paired-residue completion formulation and its supported measure constraints. Then analyze a two-flavor benchmark containing three deliberately different controls: distinct masses with coherent anomalous phases, exactly degenerate masses with phase complexity, and pseudo-Dirac-cancelled pairs. Keep the true finite observation map, a fixed normalization, and declared real/imaginary joint errors.

Compare normal-only, scalar-projected paired, and full paired-matrix certificates under the SAME observation uncertainty. Each claim must terminate in an exact or enclosed dual lower witness, an explicitly factored compatible seesaw countermodel, or an undecided result. A failed optimizer is not the countermodel. A nonzero defect is not a distinct-mass certificate. A numerical pole list is not a uniquely compelled Lagrangian.

A useful positive result would be a noise/coherence boundary with both achievable guarantees and realizable adversaries, rather than only an improved numerical fit. A useful negative result would show precisely when an additional anomalous observable cannot help and identify the independently measurable direction that can break the ambiguity.

No generic kappa law should be asserted before these controls are separated. No need to discard the scalar-loop work: its lessons about physical matching, uncertainty propagation, and full-QFT versus positive-measure converses are exactly the safeguards this program needs.

## 9. Evidence ledger and reading scope

[1] Jianlong Lu. *The Type-I Seesaw as a Relativistic Fermionic Proximity Effect: Spectral Moments, EFT Consistency, and Sterile-Sector Reconstruction*. arXiv:2609.00888v1, submitted 1 September 2026. Primary HTML inspected, particularly tower definitions, mixed Nambu positivity, and VI.2. A preprint, not assumed independently validated here.
https://arxiv.org/html/2609.00888v1

[2] Peter J. Schreier and Louis L. Scharf. *Second-order analysis of improper complex random vectors and processes*. IEEE Transactions on Signal Processing 51 (2003), 714-725. DOI 10.1109/TSP.2002.808085. Consensus record fetched and author-institution metadata/abstract inspected; original full article was not retrieved. Used to identify the field, not as evidence that every technical detail was read.
https://ris.uni-paderborn.de/record/40904

[3] Yong Zeng, Cenk M. Yetis, Erry Gunawan, Yong Liang Guan and Rui Zhang. *Transmit Optimization with Improper Gaussian Signaling for Interference Channels*. arXiv:1207.5206v2, 2013 version; DOI 10.1109/TSP.2013.2254480. Primary HTML sections II-A and II-C inspected. Theorems 1 and 3 state the augmented feasibility and realification machinery explicitly and attribute its earlier sources.
https://arxiv.org/html/1207.5206v2

[4] Enrique Fernandez-Martinez, Xabier Marcano and Daniel Naredo-Tuero. *HNL mass degeneracy: implications for low-scale seesaws, LNV at colliders and leptogenesis*. JHEP 03 (2023) 057, arXiv:2209.04461. DOI 10.1007/JHEP03(2023)057. Consensus fetched and primary HTML inspected for symmetry-protected cancellation, higher multiplicity, and differences among low-scale realizations.
https://arxiv.org/html/2209.04461v2

[5] Mankei Tsang, Francesco Albarelli and Animesh Datta. *Quantum Semiparametric Estimation*. Physical Review X 10 (2020) 031023. DOI 10.1103/PhysRevX.10.031023. Consensus fetched; publisher abstract and summary verified. The preprint is from 2019, not the journal publication year.
https://journals.aps.org/prx/abstract/10.1103/PhysRevX.10.031023

[6] Mankei Tsang. *Unified theory of classical and quantum semiparametric efficiency*. arXiv:2607.21524v1, submitted 23 July 2026. Consensus fetched and primary HTML inspected in the introduction and relevant statistical/channel geometry sections. This is a recent preprint, not a paper from the last five days and not presented here as peer reviewed.
https://arxiv.org/html/2607.21524v1

[7] Zhen Huang, Emanuel Gull and Lin Lin. *Robust analytic continuation of Green's functions via projection, pole estimation, and semidefinite relaxation*. Physical Review B 107 (2023) 075151. DOI 10.1103/PhysRevB.107.075151; arXiv:2210.04187. Consensus fetched; primary manuscript and publisher metadata inspected. Preprint 2022, journal publication 2023.
https://arxiv.org/html/2210.04187
https://journals.aps.org/prb/abstract/10.1103/PhysRevB.107.075151

[8] Francesco Calisto, Clifford Cheung, Grant N. Remmen, Francesco Sciotti and Michele Tarquini. *Inverse Problem in Effective Field Theory*. Physical Review Letters 137 (2026) 071601, arXiv:2604.15423v2. DOI 10.1103/9gtg-yjmv. Primary manuscript and current metadata inspected. Important comparator; no superiority or contradiction with its stated finite-tree reconstruction is established here.
https://arxiv.org/abs/2604.15423

[9] Wan and Zhou. *Matrix moment approach to positivity bounds and UV reconstruction from IR*. JHEP 02 (2025) 168, arXiv:2411.11964. Established matrix-moment EFT comparator. Primary HTML inspected at framework level in this pass; a full theorem-by-theorem comparison remains necessary.
https://arxiv.org/abs/2411.11964

[10] Local project baseline: `research/seesaw_inverse/PHASE_ROBUST_SUPPORT.md` at the pinned GitHub head above. Repository content was accessed with the connected GitHub reader. No claim of an independent new run of its existing CI is made in this research pass.

## 10. Reproduction and limitations of the checks

Run `python check_connections.py` with SymPy installed. It checks a rank-three degenerate-residue example, a complex factorization and realification, a four- versus six-column zero-anomalous countermodel, the scalar Stieltjes kernel identity, a finite exact Gram matrix, a phase-loss identity, and equality of transformed log-derivative prefixes from identical inputs. Output is stored in `check_results.json`.

The accompanying Wolfram file and recorded output document a separate symbolic engine calculation. These checks test algebra. They do not establish the physical assumptions of the original papers, statistical coverage of an experimental uncertainty model, asymptotic optimality, worldwide originality, or a complete finite-noise matrix support theorem.
