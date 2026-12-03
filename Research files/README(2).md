# SU(2) Wilson strip and Schur audit (2026-11-28)

**Scope.** This is a finite open two-plaquette calculation, an abstract multiscale sufficient condition, and an obstruction to one naive continuum strategy. It is not a proof of the four-dimensional Yang–Mills mass gap. No external repository was modified. The Lean source is an uncompiled draft of the algebraic sublemmas: no Lean executable was available and toolchain download failed. The analytic/probabilistic steps below have not been formalized. No novelty claim is made.

## Reproduction

- `python strip_audit.py` (Python dependencies: numpy, scipy, sympy, mpmath). It verifies polynomial identities exactly in SymPy, evaluates the exact strip moments and one-dimensional conditional integrals numerically, and checks the conditional density normalization and mean. `results.txt` records the successful run. Numerical quadrature is not interval-certified.
- In a working Lean 4 + Mathlib project, copy `SchurAudit.lean` into the project and run `lake env lean SchurAudit.lean`. Inspect diagnostics and the `#print axioms` output. The draft was not executed here.

## 1. Quadratic-loss Schur estimate

For a,c >= 0 and |z| <= theta sqrt(ac), with theta >= 0, write x=sqrt(a), y=sqrt(c). The identity

    x²-2 theta xy+y² - [x²/2 + (1-2 theta²)y²]
      = (x-2 theta y)²/2

proves the estimate. For orthogonal decompositions with fine energy >= a_* ||u||², coarse energy >= previous-scale energy on v (isometric identification), and positive retention factors 1-2 theta_j², the lower bound after N steps is min(lambda_0,a_*/2) product_{j<=N}(1-2 theta_j²). If sum theta_j² converges and all factors are positive, the product is positive: choose a tail with total loss <1/2 and use product(1-d_j) >= 1-sum d_j on that tail. This is a conditional operator comparison theorem, not a proof that a Wilson family has these comparisons.

The exact scalar Schur complement is unchanged by choice of trial corrector:

    c-b²/a = c-2bx+ax²-(b-ax)²/a.

Thus a more accurate trial can improve the *certificate* but cannot change the exact Schur energy.

## 2. Two-plaquette Wilson strip

On a 2x1 open rectangle, choose a tree consisting of the four horizontal edges and the left vertical edge. The two surviving vertical edges are U and V. Plaquette traces are tr(U)/2 and tr(U^{-1}V)/2, up to inversion, which preserves SU(2) trace. All Haar factors on tree links can be integrated out. Remaining gauge symmetry acts by simultaneous conjugation.

With h(G)=tr(G)/2, the joint law is

    dmu_b(U,V) = Z_b^{-2} exp(b h(U) + b h(U^{-1}V)) dU dV,
    Z_b = 2 I_1(b)/b.

Define W=U^{-1}V. Haar invariance implies U and W are IID with tilted Haar density exp(b h(G))/Z_b. V=UW.

Write X0=h(U), Y0=h(V), m=I_2(b)/I_1(b), d=I_3(b)/I_1(b). The fundamental and spin-1 characters, central convolution, and h²=(1+chi_1)/4 give

    E X0=m, E Y0=m²,
    Var X0=(1+3d)/4-m²,
    Var Y0=(1+3d²)/4-m⁴,
    E[Y0|U]=m X0.

For centered normalized X,Y, let rho=E XY=m sqrt(Var X0/Var Y0), and q=||E[X|V]||². Using the quaternion scalar coordinate v0=h(V), conditional on V=v, U has sphere density proportional to exp(b u·(e0+v)). If s=sqrt((1+v0)/2), then

    E[X0|V=v] = s m(2bs).

The density of V relative to Haar is Z_(2bs)/Z_b². These are exact identities and give the one-dimensional quadrature in the Python file.

Let P=E[.|U], Q=E[.|V], D=2I-P-Q, acting on real centered gauge-invariant L² functions. P and Q are orthogonal projections. Define the coarse unit vector X and fine unit vector Z=(Y-rho X)/sqrt(1-rho²); PZ=0. Direct computation gives

    c=<X,DX>=1-q,
    a=<Z,DZ>=(1-rho² q)/(1-rho²),
    <Z,DX>=-rho(1-q)/sqrt(1-rho²).

Hence the relative mixed-block coefficient must be at least

    theta_witness² = rho² (1-q)/(1-rho² q).

### Weak-coupling limit

Standard large-b Bessel expansions give m=1-3/(2b)+3/(8b²)+O(b^-3) and d=1-4m/b. Consequently Var X0=3/(2b²)+O(b^-3), Var Y0=6/b²+O(b^-3), and rho -> 1/2.

To compute q, note E[X0|V]=s m(2bs). On v0>=0, the Bessel expansion is uniform since s>=1/sqrt(2), and

    s m(2bs)=1+(v0-1)/4-3/(4b)+O((1-v0)²+b^-2).

The tilted Haar trace density is proportional to exp(bx) sqrt(1-x²) on [-1,1]. Direct Laplace estimates give E(1-X0)^j=O(b^-j) for fixed j. Quaternion norm and V=UW yield 1-v0 <= 2[(1-h(U))+(1-h(W))], and hence E(1-v0)^4=O(b^-4). The event v0<0 has exponentially small probability, by the same bound and the exponential concentration of U,W. Therefore the remainder in the displayed expansion is O(b^-2) in L², while the linear term has standard deviation O(b^-1). Taking variances gives Var(E[X0|V])=Var(Y0)/16+O(b^-3), so q -> 1/4. The witness tends to 1/sqrt(5), not zero. This only obstructs a generic assertion that relative mixed-block couplings vanish with bare gauge coupling; it does not rule out a better four-dimensional decomposition.

## 3. Exact cyclic symmetrization and uniform strip gap

For IID group elements U_1,...,U_k and V=U_1...U_k, let f and g be centered real square-integrable observables of U_1 and V, with g invariant under conjugation. Cyclic permutations of the U_i preserve the conjugacy class of V. The joint distribution is invariant under these permutations, so all E[f(U_i)g(V)] equal E[f(U_1)g(V)]. Independence gives E[(sum_i f(U_i))²]=k E[f(U_1)²]. Cauchy–Schwarz now yields

    |Cov(f(U_1),g(V))| <= (1/sqrt(k)) sqrt(Var(f) Var(g)).

For the gauge-invariant subspace in the strip take k=2. Since mu_b is invariant under simultaneous conjugation, the conditional expectations P and Q preserve gauge invariance, and their ranges consist of class functions. Thus |<p,q>|<=rho_* ||p|| ||q|| for p in ran P and q in ran Q on the centered space, with rho_*=1/sqrt(2).

For any centered F, set p=PF, q=QF and s=||p||²+||q||². Then ||p+q||²<= (1+rho_*) s and s=<F,p+q>. Cauchy–Schwarz gives s²<=(1+rho_*)||F||² s, so s<=(1+rho_*)||F||², including s=0. Therefore

    <F,DF> >= (1-1/sqrt(2)) ||F||²

uniformly for all b>0. This is a bound for the finite strip's gauge-fixed two-block heat-bath generator, not the physical Hamiltonian. It does not produce an infinite-volume 4D mass gap.

## 4. Conditional version and precise remaining obstacle

Given a boundary sigma-field S, if group-valued variables are conditionally IID, the preceding argument applies separately on each fibre, with conditionally centered observables and class functions. It gives a uniform conditional variance estimate. But

    Var(F) = E[Var(F|S)] + Var(E[F|S]).

The second term is not controlled by fibre mixing. For example, a nonconstant F measurable with respect to S has zero conditional variance. One needs a quantitative coarse-boundary comparison that controls this remaining term.

A useful extension: if a cyclically invariant joint law is not independent, and for every centered f the off-diagonal covariances of f(U_i), f(U_j) are at most epsilon Var(f), the same averaging argument yields

    rho_max(U_1,V) <= sqrt((1+(k-1)epsilon)/k)

for class-function g(V). This follows by bounding the variance of the sum. Cyclic symmetry alone is insufficient: set all U_i equal to the same random variable on {I,H} with H^k != I. The product determines the common variable and maximal correlation is one.

Four-dimensional plaquette variables obey overlapping Bianchi constraints; the independent-plaquette factorization is not available there. A uniform coarse-boundary comparison, or a rigorous replacement for the small pairwise-covariance estimate along the tuned 4D Wilson trajectory, remains to be proved. Furthermore the pressure criterion and the block Poincare criterion measure different operators. A comparison must match the physical block scaling, not just an abstract heat-bath gap. Existence/nontriviality and the infinite-volume continuum axioms must also be verified for the same tuned theory.

## Sources and scope checks

- https://github.com/jlthermoelectric/4Y-M (formal strong-coupling and Schur framework; explicitly not a mass-gap proof)
- https://github.com/anaxia-research/4Y-M (conditional one-box pressure route; also includes free-field pressure obstruction)
- https://arxiv.org/abs/2204.12737 (Shen, Zhu, Zhu; functional inequalities at strong coupling)
- https://faculty.wharton.upenn.edu/wp-content/uploads/2012/04/Maximum-corr-coeff.pdf (Dembo, Kagan, Shepp; related IID-sum maximal correlation)
- https://doi.org/10.1016/0550-3213(82)90231-0 (Batrouni; plaquette formulation and Bianchi constraints)
- https://www.claymath.org/millennium/yang-mills-the-maths-gap/ (official problem status and description)
