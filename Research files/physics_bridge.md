# A finite-Weil connection to inverse effective field theory

Date: 2026-09-08
Status: research connection, elementary derivations, and executed toy-model controls. Not a new-physics discovery, not a novelty claim, and not an interval certificate.

## 1. The exact scalar identification

Consider the exchange contribution of m heavy scalar fields coupled to the same light-sector current, at tree level, with known local/contact terms removed:

A(s) = sum_j g_j^2 / (M_j^2 - s).

For |s| < min M_j^2:

A(s) = sum_(r>=0) c_r s^r,

c_r = sum_j u_j x_j^r,
x_j = 1/M_j^2,
u_j = g_j^2/M_j^2 > 0.

Thus the first 2m expansion coefficients are literally the raw moment map in the finite-Weil collision branch. Fix reference units before comparing coefficient or parameter norms. This is a deliberately restricted exchange model, not a claim that arbitrary scattering amplitudes or all SMEFT Wilson coefficients have this representation.

For x_j=x_*+h xi_j, a fixed binomial change of moment coordinates removes x_* and is analytic/invertible independently of h. With nonzero finite couplings and positive finite masses, (u,x) and (g,M) are related by a nonsingular local coordinate map. This does not authorize singular h-dependent changes of noise units.

The branch's stated generic physical-coordinate Smith exponents are

0,0,1,...,m-1,m+1,...,2m-1.

Analytic invertible source and target factors remain bounded with bounded inverses near a fixed generic collision shape. Consequently the Jacobian singular-value orders have these exponents. For m=3 this is 0,0,1,2,4,5. These describe local parameter sensitivity, not a universal finite-error recovery theorem, not a particle-count theorem, and not a list of operator dimensions.

The affine-chart exponents in the branch are different because the source lattice changes. The physical-coordinate list is the relevant starting point here.

## 2. Two-resonance sanity check

Take equal u_j=w and inverse squared masses x-h and x+h. Then

c0=2w,
c1=2wx,
c2=2w(x^2+h^2).

Therefore

c0*c2-c1^2=4w^2 h^2.

At h=0 the exchange kernel becomes one pole with combined residue. Finite noisy coefficients need not distinguish a sufficiently close pair. This elementary example is known moment geometry, not an originality claim.

## 3. Multiple channels change what is identifiable

If heavy field j couples to light-sector currents indexed by a, let g_j be its coupling vector. Its tree-level matrix response is

A(s)=sum_j g_j g_j^* /(M_j^2-s).

Writing v_j=g_j/M_j and V=[v_1 ... v_m], its coefficient matrices obey

C_r=V diag(x_j^r) V^*.

For the simple case of exactly m fully observed channels with square invertible V:

B=C0=V V^* >0,
A=C1=V X V^*,
X=diag(x_1,...,x_m).

Then

B^(-1/2) A B^(-1/2)=U X U^*,
U=B^(-1/2)V,
U U^*=I.

Thus C1 z=x C0 z recovers the unordered inverse-squared-mass spectrum exactly. This elementary fact belongs to established matrix moment/pencil mathematics; it is not offered as a new theorem.

Importantly, B need not become singular when masses coincide. Its conditioning is governed by the independence of the coupling vectors. Individual coupling eigenvectors do become ambiguous at degeneracy, even though the unordered mass spectrum has stable absolute errors. Degenerate labels are not physical observables in this argument.

### A gap-independent perturbation bound

Assume b=lambda_min(B)>0, 0<=A<=Xmax B, and Hermitian input errors E0,E1 obey

||E0||_2<=epsilon0<b,
||E1||_2<=epsilon1.

Let xhat_j be the ordered generalized eigenvalues of (A+E1,B+E0). Then

max_j |xhat_j-x_j| <= (epsilon1+Xmax*epsilon0)/(b-epsilon0).

Proof: for a unit vector z, set q=(z^*Az)/(z^*Bz), with 0<=q<=Xmax. The difference between the perturbed and exact Rayleigh quotients is

[z^*E1 z - q z^*E0 z]/[z^*(B+E0)z].

Its magnitude is at most (epsilon1+Xmax*epsilon0)/(b-epsilon0). The min-max principle yields the bound for every ordered eigenvalue.

No inverse mass separation appears. This does not resolve splittings below the resulting error bars. It concerns absolute error in an unordered spectrum. It also assumes the complete coefficient matrices and their error budgets are available. Fewer channels, incomplete entries, unknown rank, nearly parallel coupling vectors, and unmodelled states require separate analysis.

For two unit coupling vectors at angle theta, lambda_min(V V^*)=1-|cos(theta)|, so the bound deteriorates as theta goes to zero. This identifies an important joint-degeneracy question: mass gaps and coupling-direction independence can both control reconstruction.

## 4. Positivity is a different question from reconstructing every mass

For scalar positive moments, H_ij=c_(i+j) satisfies

q^* H q = sum_j u_j |sum_i q_i x_j^i|^2 >=0.

A certified negative value rules out the positive spectral representation in this specified channel and model, subject to its assumptions. Passing finitely many tests does not establish a complete quantum field theory. General scattering amplitudes require the correct subtractions, crossing and spin structure, and treatment of light thresholds/loops.

Do not apply this positivity interpretation to the Hankel matrices of A'/A without further work. Those moments include signed contributions from amplitude zeros as well as poles. A negative eigenvalue of that signed matrix is not by itself a ghost or a unitarity violation.

## 5. Executed checks

`check_bridge.py` performs three checks:

1. A 90-digit mpmath SVD of the six-coefficient Jacobian for three inverse masses x=(1-h,1,1+2h) and positive weights (1,1.3,0.8). Measured last-decade singular-value exponents are approximately (0.000013,0.000001,1.000082,1.999957,4.000002,4.999946), consistent with (0,0,1,2,4,5).
2. A three-channel model with a well-conditioned non-diagonal coupling matrix. Add fixed symmetric errors of operator norm 1e-8 to both C0 and C1. Recovered inverse masses have maximum absolute errors about 1.47e-8 to 2.06e-8 as h decreases from 1e-2 to zero, below the analytically derived bound (evaluated in floating point) of roughly 3.3e-8.
3. The exact two-resonance determinant formula.

The generating coupling matrix is not passed to the eigensolver; recovery uses only C0 and C1. These are deliberately different observation models: scalar moments versus complete multiple-channel matrices. This is not a same-data speed or performance comparison. There are no physical measurements here.

## 6. The research target, not yet established

A channel-rank-sensitive resolution theorem for inverse effective field theory:

- specify which masses or combinations of masses/couplings are identifiable;
- quantify dependence on mass-cluster geometry, coupling rank, coefficient order, covariance, and systematic theory error;
- distinguish inability to reconstruct from failure of positive spectral compatibility;
- prove both attainable accuracy and unavoidable ambiguity in a defined observation model;
- compare with established Prony/confluent Vandermonde stability theory and current matrix-moment EFT reconstruction.

The strongest next small model is two or three heavy scalar resonances with independently variable mass spread and coupling angle. The completely scalar and completely full-rank cases above give the two limiting controls. Intermediate rank and simultaneous coupling/mass degeneracy are the nontrivial proposed target.

Finite sets of coefficients do not in general uniquely determine a UV completion. Finite-resonance, rank, tail and coupling assumptions must be stated. Loop cuts, widths, renormalization, and experimental coefficient covariance are not represented by these toy models.

## 7. Prior work and novelty boundary

- Shi-Lin Wan and Shuang-Yong Zhou, "Matrix moment approach to positivity bounds and UV reconstruction from IR," JHEP 02 (2025) 168. arXiv:2411.11964. Matrix moment positivity and UV reconstruction are already established subjects.
- Francesco Calisto, Clifford Cheung, Grant N. Remmen, Francesco Sciotti, Michele Tarquini, "Inverse Problem in Effective Field Theory," Physical Review Letters 137 (2026) 071601. arXiv:2604.15423. A logarithmic-derivative construction relates low-energy coefficients to signed moments of amplitude poles and zeros and recovers them with a matrix pencil.
- Brando Bellazzini et al., "Positive moments for scattering amplitudes," Physical Review D 104 (2021) 036006. arXiv:2011.00037.
- Dmitry Batenkov and Nuha Diab, "Super-resolution of generalized spikes and spectra of confluent Vandermonde matrices," arXiv:2203.11923 (ACHA 2023). Relevant existing sharp collision/recovery bounds.
- Weilin Li et al., "Stability and Super-resolution of MUSIC and ESPRIT for Multi-snapshot Spectral Estimation," arXiv:2105.14304. Relevant existing multi-observation stability theory.
- Repository input: etocore/finite-Weil, research/collision-filtration, paper/23_raw_moment_smith_theorem.md and paper/28_global_collision_filtration.md.

The elementary scalar identification, matrix pencil and perturbation calculation are not claimed new. The exact novelty of a proposed joint-collision physics theorem remains to be established through a more exhaustive comparison.
