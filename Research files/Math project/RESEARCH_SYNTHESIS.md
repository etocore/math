# Inverse EFT: cross-paper connections worth testing

Research memorandum, 9 September 2026.

## Status and scope

This is a research synthesis and a set of independently worked mathematical deductions, not a claim of a new physics discovery. No repository files, pull requests, published claims, or certificate contracts were changed. The relevant source branch is `etocore/spectral-witness`, PR #7, head `7bb9f47a3c24b6563dcaa84194d347ccb24e58f9` at inspection. Its phase-robust result concerns a coherent baseline, arbitrary competitor phases, the particular observation set B0,B1,B2,B3,A1, and a fixed spectral normalization. It is not uniform over arbitrary baseline phases.

Tools used: Consensus for literature discovery and fetched paper records; Acumen for recent leads; primary papers through web retrieval; GitHub for the actual research boundary; local SymPy and exact rational arithmetic for new checks. Wolfram's context and evaluator endpoints both failed to connect on this attempt. No Wolfram verification is claimed here. The standalone `check_connections.py` needs SymPy; it is not the repository's standard-library certificate checker or a Lean proof.

The most useful connection is between paired seesaw residues and the covariance/complementary-covariance cone of complex signal processing. A second connection, to symmetry-protected neutrino models, exposes why baseline phase coherence must become an explicit resource. A third, to Christoffel functions and experimental design, suggests a quantitative way to replace hand-chosen filters. A fourth clarifies exactly what a log-derivative transform can and cannot add.

## 1. Seesaw residues as a complex covariance realizability problem

### Source-derived ingredients

Lu, arXiv:2609.00888v1, defines correlated normal and anomalous towers and gives a necessary aggregate compatibility matrix at a degenerate sterile mass, with its rank a multiplicity lower bound (Section VI.2, equations 65-66). The covariance/complementary-covariance literature studies the same pair of Hermitian and complex-symmetric algebraic objects in a different application. A directly inspectable characterization is Tauboeck, arXiv:1105.0769, Theorem 2.11; Schreier and Scharf (2003) develop the associated second-order complex-signal framework. These are prior results, not new matrix-positivity mechanisms.

### Our normalization and constructive deduction

Fix one positive inverse-squared-mass coordinate x. Write the normalized coupling columns as u_j=sqrt(x)y_j. Strip the fixed mass factors and define

    R = sum_j u_j u_j^dagger,
    S = sum_j u_j u_j^T.

Their contributions to the EFT towers are

    B_n = x^n R,
    A_n = x^(n-1/2) S.

Assume R=R^dagger and S=S^T. Define

    K(R,S) = [[R, S], [S^dagger, R^T]].

**Finite algebraic realization statement.** There exists a finite collection of complex coupling columns producing R and S if and only if K(R,S) is positive semidefinite. Moreover, the minimum number of nonzero coupling columns in such a realization is rank K. This counts columns at this already fixed mass, not distinct mass values or a unique UV Lagrangian.

Necessity follows because

    K = sum_j (u_j, conjugate(u_j)) (u_j, conjugate(u_j))^dagger.

For sufficiency, form the real symmetric matrix

    H = (1/2) [[Re(R+S), Im(S-R)],
               [Im(S+R), Re(R-S)]].

With

    T = [[I, iI], [I, -iI]],

one has exactly K=T H T^dagger. Since T is invertible, positivity and rank are equivalent for H and K. Factor H=LL^T over the reals, with q=rank H columns, partition L vertically as (A;B), and put U=A+iB. Expanding gives UU^dagger=R and UU^T=S. The q columns of U are the required couplings. Every realization needs at least rank K columns because each contributes a rank-one matrix; this factorization attains that count. The realification argument also covers singular R without unstable whitening.

For R=LL^dagger positive definite, the equivalent condition is that the complex-symmetric matrix L^(-1)S L^(-T) have all Takagi singular values sigma_j in [0,1]. Let its Takagi factor be Q diag(sigma_j)Q^T and v_j=LQe_j. Then the pair of columns

    u_j,+ = sqrt((1+sigma_j)/2) v_j,
    u_j,- = i sqrt((1-sigma_j)/2) v_j

contributes v_j v_j^dagger to R and sigma_j v_j v_j^T to S. Omit the zero second column at sigma_j=1.

### Why this matters to our project

We can search over aggregate Hermitian/symmetric residue pairs without guessing a sterile-field count at every candidate mass, and then factor an accepted pair into explicit Yukawa columns. This closes a finite algebraic realizability question that a mere necessary positivity check leaves unstated. It does not prove that a finite list of noisy moments has a representing measure, establish all-loop matching, or bypass constraints imposed by an additional physical model. Those are separate questions.

It also distinguishes two types of inverse information: the number of mass locations and the minimum internal multiplicity at each location. They must not be conflated with the rank of one small measured block.

The implementation checks the realification identity for an arbitrary symbolic 2-by-2 Hermitian R and symmetric S, and constructs an exact complex example with rank K=3 from three columns at one mass. The latter could never be evidence for three different masses.

## 2. Symmetry-protected cancellation: coherence is a resource, not just nuisance noise

### Source-derived physical motivation

Fernandez-Martinez, Marcano and Naredo-Tuero, arXiv:2209.04461 / JHEP 03 (2023) 057, explain how approximate lepton-number symmetry produces pseudo-Dirac heavy-neutrino pairs and how different low-scale seesaw realizations can have different splittings despite the same leading dimension-five and dimension-six effective operators. This makes cancellation a physically motivated regime to investigate, not only an adversarial algebraic curiosity. No identification of all cancellations with a protecting symmetry is asserted.

### Exact cancellation observation

At a fixed mass, replace any coupling column u by

    u/sqrt(2),  i u/sqrt(2).

The normal residue is unchanged, while the anomalous residue vanishes:

    (u/sqrt(2))(u/sqrt(2))^dagger
      +(iu/sqrt(2))(iu/sqrt(2))^dagger = uu^dagger,

    (u/sqrt(2))(u/sqrt(2))^T
      +(iu/sqrt(2))(iu/sqrt(2))^T = 0.

Doing this at every mass preserves the entire normal tower and makes every anomalous coefficient zero. It is the familiar algebra behind a cancelling degenerate pair. Combined with any two normal spectra matching a finite moment prefix, it creates two paired-tower examples that match that prefix and the entire zero anomalous tower.

Therefore no uniform theorem can claim that anomalous measurements always restore lost normal-spectrum information over all phase/multiplicity patterns. The existing repository theorem is not contradicted: its central data are coherent, not identically anomalous-zero.

### A sharper deduction: a small phase change can remove the current guarantee

The following is a new calculation within this synthesis, not a theorem attributed to the cited papers.

Fix c>0 and a small h with all five points c-2h,...,c+2h inside the prescribed positive support. Let

    mu2 = (1/2)delta_(c-h)+(1/2)delta_(c+h),
    mu3 = (1/8)delta_(c-2h)+(3/4)delta_c+(1/8)delta_(c+2h).

Their normal moments B0,...,B3 agree exactly. The second measure avoids the two closed bands of radius h/2 around c-h and c+h. Define the maximal coherent anomalous moments

    S2 = [sqrt(c-h)+sqrt(c+h)]/2,
    S3 = [sqrt(c-2h)+6sqrt(c)+sqrt(c+2h)]/8.

The fourth derivative of sqrt(x) is negative, so S3<S2. Expansion, checked symbolically, gives

    S2-S3 = 15 h^4/(128 c^(7/2)) + O(h^6).

Give the two baseline states the anomalous phases exp(-i theta) and exp(+i theta). These are the phases of the squared Yukawa couplings; their relative phase is 2 theta. Then

    A1(theta) = [sqrt(c-h) exp(-i theta)
                 +sqrt(c+h) exp(i theta)]/2,

    |A1(theta)|^2 = S2^2-sqrt(c^2-h^2) sin(theta)^2.

Whenever |A1(theta)|<=S3, the three-location normal alternative can match the anomalous datum EXACTLY, using at most two states at each location. Put t=|A1|/S3 and phi=arg A1. At each alternative location of normal weight r, choose weights r(1+t)/2 and r(1-t)/2 with anomalous phases exp(i phi) and -exp(i phi). Their sum is the desired normal weight and their net anomalous contribution is t exp(i phi) times the coherent value. Summing gives exactly A1.

Hence there is an explicit at-most-six-state seesaw alternative that matches

    B0,B1,B2,B3,A1

with ZERO observational error and no weight in either target band, provided

    sin(theta)^2 >= (S2^2-S3^2)/sqrt(c^2-h^2).

The right side is

    15 h^4/(64 c^4)+O(h^6).

Thus the sufficient phase scale for this counterconstruction is theta=O(h^2), not a phase of order one. This does not identify an optimal phase boundary, show failure for every nonzero phase, or address an enlarged observation contract containing A0, A2, or B4. It identifies a concrete missing parameter in any attempted uniform theorem extending our current coherent-baseline result.

An exact-rational bracket check establishes the strict condition at c=1/2, h=1/100 and tan(theta/2)=1/10000. The normal baseline has two states, the alternative at most six states at three masses. No grid or floating-point equality is used to establish the feasibility condition. The reported approximate relative anomalous phase is 0.0004 radians; its smallness is not an experimental sensitivity claim.

### Research consequence

The relevant question is not simply whether arbitrary competitor phases are permitted. It is how much the central observations themselves constrain coherent anomalous information. A useful general theorem should include a quantitative coherence deficit, mass separation, coupling geometry, and a precisely declared set of observed tower entries. Our present h^4 theorem is one boundary regime of such a problem, not a uniform answer over all phase patterns.

## 3. Christoffel functions: a possible common language for hidden-state capacity and measurement design

### Discovery and source audit

Acumen returned a relevant lead, Xiaoyu Li's arXiv:2606.17215. Its current v2 discusses Christoffel functions as limits of low-degree moment certificates in robust learning. The application is method-specific robust learning, not an EFT theorem. Its revision history reports corrections to a former counterexample. I also found a displayed exact comparison in Fact 3.4 that cannot be used as written: eta/(1+eta)<eta for eta>0, whereas the ensuing sentence invokes eta<=eta/(1+eta). This local issue is not a verdict on all results in the paper, but it is enough to avoid importing its threshold claim wholesale.

The safer mathematical starting points are classical moment inequalities and the documented connection of Christoffel-Darboux polynomials to optimal design, e.g. de Castro, Gamboa, Henrion and Lasserre, arXiv:2009.03546 / Optimization Letters (2021).

### A bound we can derive directly

Let H_d be a positive definite scalar moment matrix with entries m_(i+j), i,j=0,...,d, and let v_d(t)=(1,t,...,t^d)^T. If a compatible positive measure has an atom of weight w at t, then

    H_d-w v_d(t)v_d(t)^T >= 0.

Conjugating by H_d^(-1/2) gives the necessary and exact *matrix-downdate* condition

    w <= 1/[v_d(t)^T H_d^(-1) v_d(t)] = lambda_d(t).

Equivalently,

    lambda_d(t)=min {p^T H_d p : p(t)=1, degree p<=d}.

This is a scalar Christoffel variational quantity. It upper-bounds a possible point weight. It is not a lower band certificate. It is not, by itself, sufficient to construct a representing measure on the required compact interval. Support localizers, singular/range conditions, and the rest of the moment problem remain relevant. Even on unbounded support one must distinguish maxima from suprema in boundary cases.

### Paired seesaw extension to test

Build the mixed sequence

    N_r = [[B_(r+1), A_(r+1)],
           [A_(r+1)^dagger, B_r^T]].

A state at x with normalized coupling u contributes x^r n(x,u)n(x,u)^dagger, where

    n(x,u)=(sqrt(x)u, conjugate(u)).

The corresponding block Hankel matrix has feature column

    phi_d(x,u)=v_d(x) tensor n(x,u).

For positive definite H, the same downdate argument bounds a hypothetical state's weight by

    w <= 1/[phi_d(x,u)^dagger H^(-1) phi_d(x,u)].

This is a necessary, direction-dependent bound, not a completed sharp seesaw law. For singular H the correct range test is essential; replacing the inverse by a pseudoinverse without it is invalid. Inverting an uncertain nearly singular matrix also requires a verified metric lower bound and correct error propagation.

The proposed use is to connect three tasks: a budget for hidden spectral weight, construction of difficult alternatives, and selection of additional observables that most reduce uncertainty in a specified spectral target. The finite-Weil audit's warning about singular whitening remains binding: raw Jacobian Smith exponents cannot simply be assigned to this quadratic Hankel object.

## 4. Log derivatives, Jacobi resolvents and information conservation

### Sources and correction to our earlier suggestion

Calisto et al., arXiv:2604.15423, use a logarithmic derivative to organize poles and zeros. Perotti and Wojtylak, arXiv:1712.01155 / LAA (2018), study Padé approximants through tridiagonal resolvents and analyze poles, zeros, residues and errors. These suggest a shared realization-theoretic description.

But a log derivative calculated from the same measured EFT coefficients is NOT an additional independent data channel. It can change coordinates and algorithms; it cannot rule out two spectra that already have exactly the same original measured data.

For F(z)=sum a_n z^n with a0 nonzero, and F'/F=sum c_n z^n,

    c_n=[(n+1)a_(n+1)-sum_(j=1)^n a_j c_(n-j)]/a0.

Thus the transformed prefix is determined recursively by the original prefix. Its uncertainty is correlated with that prefix. Treating both as independent constraints double-counts evidence. A zero a0 requires a separate normalization/factorization argument.

### Where weak residues reappear

Take the positive two-pole resolvent

    G(z)=w1/(z-a)+w2/(z-b),  a<b, w1,w2>0.

Exactly,

    G(z)=(w1+w2)(z-z0)/[(z-a)(z-b)],
    z0=(w1*b+w2*a)/(w1+w2),
    b-z0=w2(b-a)/(w1+w2).

As the second residue becomes weak, its pole approaches a cancelling zero. The log derivative is

    G'/G=1/(z-z0)-1/(z-a)-1/(z-b).

Removing residue amplitudes from the signed pole-zero formula has not removed weak-state conditioning; it has expressed that conditioning as near pole-zero cancellation. This direct calculation gives a precise place to apply collision methods rather than assuming logarithmic preprocessing creates new information.

For a finite Jacobi matrix J, its scalar resolvent satisfies

    e1^T(zI-J)^(-1)e1=det(zI-J_minor)/det(zI-J).

The derivative of its logarithm is the difference of traces of the two resolvents. This is a useful bridge between positive spectral measures and signed pole-zero geometry. It does not say every EFT amplitude is such a scalar Stieltjes resolvent or that every Padé pole corresponds to a physical particle. A continuum can yield discrete rational approximants.

## 5. Additional physical lead, without a premature collider claim

The July 2026 preprint by Garcia-Garcia, Gonzalez-Lopez, Marcano and Naredo-Tuero, arXiv:2607.19461, studies neutrino t-channel collider processes and stresses light-heavy interference and the difference between LNV and LNC/flavor-violating channels. Its direct lesson for us is that a kernel-level sterile response cannot be equated with an experimental cross section by omitting the light spectrum. The paper is a lead for a future observable map, not a dataset already analyzed by this project.

## 6. What to do with these connections

The immediate mathematical target should be a **coherence-dependent information frontier for finite paired seesaw data**, with explicit arbitrary-multiplicity realizations on the obstruction side. Start with B0,...,B3,A1, whose baseline phase boundary is now visibly nonuniform. Then add A0 or A2 as genuine new measurements and determine what changes. Preserve support, norms, and physical normalization throughout.

The covariance realification provides a constructive search space for genuine tree-level Yukawa alternatives. The Christoffel/Schur viewpoint provides candidate quantitative diagnostics and design objectives. The old Hermite/collision work provides explicit invisible deformations and asymptotic expansions. Calisto-style pole-zero reconstruction remains useful as a proposal generator, but not an independent source of observations.

A useful outcome could be either a positive theorem showing which observable restores a lost guarantee, or a sharp impossibility statement in a physically motivated near-cancellation regime. The present calculation supplies evidence and explicit constructions for a research direction; it is not yet the complete frontier or a worldwide novelty determination.

## Sources inspected

1. Jianlong Lu, *The Type-I Seesaw as a Relativistic Fermionic Proximity Effect: Spectral Moments, EFT Consistency, and Sterile-Sector Reconstruction*, arXiv:2609.00888v1. https://arxiv.org/html/2609.00888v1
2. P. J. Schreier and L. L. Scharf, *Second-order analysis of improper complex random vectors and processes*, IEEE Transactions on Signal Processing 51 (2003), 714-725. DOI 10.1109/TSP.2002.808085. Author-institution record: https://ris.uni-paderborn.de/record/40904
3. Georg Tauboeck, *Complex-Valued Random Vectors and Channels: Entropy, Divergence, and Capacity*, arXiv:1105.0769; IEEE Transactions on Information Theory 58 (2012), 2729-2744, DOI 10.1109/TIT.2012.2184638. Theorem 2.11 and proof inspected in the PDF. https://arxiv.org/pdf/1105.0769
4. E. Fernandez-Martinez, X. Marcano and D. Naredo-Tuero, *HNL mass degeneracy: implications for low-scale seesaws, LNV at colliders and leptogenesis*, JHEP 03 (2023) 057, arXiv:2209.04461. https://link.springer.com/article/10.1007/JHEP03(2023)057
5. Xiaoyu Li, *Sum-of-Squares Degree Barriers for the Reweighted-Hinge Method in Robust Halfspace Learning: A Christoffel-Function Characterization*, arXiv:2606.17215v2. Lead and caveat only; not imported as a certified theorem. https://arxiv.org/html/2606.17215v2
6. Y. de Castro, F. Gamboa, D. Henrion and J. B. Lasserre, *Dual optimal design and the Christoffel-Darboux polynomial*, Optimization Letters 15 (2021), 3-8, arXiv:2009.03546. https://arxiv.org/abs/2009.03546
7. Calisto et al., *Inverse Problem in Effective Field Theory*, arXiv:2604.15423v2. https://arxiv.org/html/2604.15423v2
8. L. Perotti and M. Wojtylak, *Matrix methods for Pade approximation: numerical calculation of poles, zeros and residues*, Linear Algebra and its Applications 548 (2018), 95-122, arXiv:1712.01155. https://arxiv.org/abs/1712.01155
9. C. Garcia-Garcia, M. Gonzalez-Lopez, X. Marcano and D. Naredo-Tuero, *Neutrino t-channels at Colliders: When Light Neutrinos Matter*, arXiv:2607.19461v1. https://arxiv.org/html/2607.19461v1

Repository sources: `PHASE_ROBUST_SUPPORT.md` at Spectral Witness commit 7bb9f47; `paper/24_collision_theorem_audit.md` on finite-Weil's research/collision-filtration branch, retrieved during this review.
