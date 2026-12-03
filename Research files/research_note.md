# Finite-Weil: collision geometry, structured error, and signed spectral detection

**Date:** 2026-09-08  
**Status:** Research derivations supplied for mathematical review, plus executed exploratory controls. Not a proof of RH/GRH, not an interval certificate, and not a claim of worldwide novelty.

## 1. What was inspected

The principal sources were `etocore/finite-Weil` at main commit
`2567605735e27e7fd11e464a34e8e31fc9a0e1b7` and collision branch commit
`294af97ea4dafa2411e82f5915604e75d0260f4a`.

Main sources:
- `paper/13_pole_cancellation.md`
- `paper/14_certified_prime_tail.md`
- `paper/15_zero_recovery.md`
- `paper/16_small_sigma_regime.md`
- `paper/frame-schur-proof.md`
- `experiments/zero_recovery.py`
- `finite_weil/gamma.py`
- `docs/RESEARCH_MAP.md`

Collision sources:
- `paper/24_collision_theorem_audit.md`
- `paper/28_global_collision_filtration.md`

Also read: `docs/PHASE2_EXPLORATORY_RUN_PLAN.md` on
`research/phase-2-certified-high-band` at
`a09c11ac54a5e6d4c28bb417d26c7bed74fae6cf`. This is an exploratory plan, not a completed certified high-band experiment.

The other accessible projects were surveyed through their repository metadata and selected files: Worldline Atlas, Senescere, and Loomcore. They did not supply an additional established mathematical theorem used below.

A full local clone was unavailable because container networking could not resolve GitHub. The included code is an independent reconstruction of retrieved formulae and selected estimator conventions. The complete upstream test suite was not run. No remote repository changes were made.

## 2. Research target

Connect the following pieces:

1. the collision branch's exact moment-Jacobian filtration;
2. stable Gaussian derivative coordinates;
3. the arithmetic prime-tail bound;
4. a signed test that distinguishes a pair of real spectral parameters from a conjugate nonreal pair.

The proposed main target is a **quantitative, collision-uniform detectability theorem for prime-built finite Weil sections**, with a complete arithmetic error budget. This is stronger than demonstrating that low zeros can be fitted, but weaker than proving global Weil positivity.

The calculations below supply local ingredients. They do not establish a uniform theorem for an unknown infinite zero background.

## 3. Transfer from raw moments to continuous Gaussian synthesis

This addresses one explicit boundary in the collision audit, for a carefully specified target and source lattice.

### Proposition 1: analytic Hermite factorization

Fix a positive width sigma and let H = L²(R). Define the H-valued analytic curve

    phi_x(t) = exp(-(t-x)^2/(2 sigma²)).

Fix distinct normalized nodes xi_j and let x_j(h) = h xi_j. Let

    F(u,x) = sum_j u_j phi_(x_j)
    M_r(u,x) = sum_j u_j x_j^r,    0 <= r < 2m.

Use the same physical source variables `(u_1,...,u_m,x_1,...,x_m)` in both Jacobians. Then, for small h, there exists an analytic operator

    A(h): C^(2m) -> H

with an analytic left inverse, such that

    J_F(h) = A(h) J_M(h).

Consequently their source divisibility filtrations agree after identifying the Gaussian image bundle with C^(2m). Their singular values are comparable by constants independent of sufficiently small real h. In particular, the generic raw-moment Smith exponents transfer to this continuous, fixed-width Gaussian synthesis model in the SAME physical source lattice.

### Proof

For h != 0, form the H-valued Hermite interpolation polynomial

    H_h(x) = sum_(r=0)^(2m-1) a_r(h) x^r

satisfying both

    H_h(x_j(h)) = phi_(x_j(h))
    H_h'(x_j(h)) = partial_x phi_(x_j(h)).

Newton-Hermite divided differences of an analytic function extend analytically when their nodes coincide. The assertion remains true for an H-valued analytic function, either by its convergent Taylor series or the contour-integral definition of divided differences. Thus the coefficients extend through h=0 and

    a_r(0) = (partial_x^r phi_0)/r!.

Define A(h)c = sum_r a_r(h)c_r. Applying the interpolation conditions separately to each weight column and each physical-position column gives the exact identity J_F = A J_M; the factor u_j in a position column is the same on both sides.

The vectors partial_x^r phi_0, for 0<=r<2m, are linearly independent: they are a Gaussian multiplied by polynomials of distinct degrees. Hence A(0) is injective. Choose a fixed bounded linear map ell:H->C^(2m) with ell A(0)=I. For h small, ell A(h) remains invertible, so

    L(h) = (ell A(h))^(-1) ell

is an analytic left inverse. The analytic decomposition into the image of A(h) and the fixed complement ker ell gives an equivalent target representation `(J_M,0)`.

For real h near zero there are constants c,C>0 such that

    c ||v|| <= ||A(h)v||_H <= C ||v||.

Apply these inequalities to J_M and use min-max for singular values. QED.

### Boundaries

This does not automatically prove equivalence for an arbitrary sampled target; its sampling map must retain the necessary jets. It does not allow a non-unimodular change from physical positions to normalized shape variables without tracking that change. It does not turn a missing Smith grade into a negative Weil direction.

The audit's physical-coordinate generic spectrum is

    0,0,1,...,m-1,m+1,...,2m-1.

The later regular affine collision-chart spectrum is

    0,0,1,3,4,...,2m-1.

Those are different source lattices. Proposition 1 does not identify them or erase the distinction. The same target factorization can be composed with a specified source chart, but its source transformation must still be accounted for.

The underlying Hermite/divided-difference mechanism is classical. The contribution here is a concrete proof specialized to the repository's stated continuous-Gaussian transfer question, not a claim to have invented Hermite interpolation.

## 4. A collision-uniform bound for the structured prime tail

This section concerns **m value packets**, not the 2m-column mixture Jacobian above.

For real nodes c_0,...,c_(m-1), replace Gaussian translates by their Newton divided differences

    b_j = phi[c_0,...,c_j],    0<=j<m.

For distinct nodes this is an invertible change of basis. Apply the SAME congruence to the Gram matrix, the Weil matrix, and the prime-tail matrix. Generalized eigenvalues and inertia are unchanged. If all nodes collide at c, then

    b_j -> partial_x^j phi_c / j!,

so the transformed Gram matrix tends to a positive-definite Gaussian-jet Gram matrix. Its smallest eigenvalue therefore has a positive lower bound b_* on a sufficiently small compact collision neighborhood.

Let T_N(d) be the omitted infinite prime kernel, with coefficient bound

    |beta(n)| <= log(n)/sqrt(n).

Let D bound the largest absolute difference of real nodes. Choose a radius r>0 and let L=log N satisfy L>=max(2,D+r). Define

    I_sigma(a;L) = integral_L^infinity u exp(u/2) exp(-(u-a)^2/(4 sigma²)) du.

The repository supplies its closed form:

    I_sigma(a;L)
      = exp(a/2 + sigma²/4) [
          (a+sigma²) sigma sqrt(pi) erfc((L-a-sigma²)/(2 sigma))
          + 2 sigma² exp(-(L-a-sigma²)^2/(4 sigma²))
        ].

### Proposition 2: structured bound without inverse collision powers

Set

    M_N = 2 sqrt(pi) sigma exp(r²/(4 sigma²)) I_sigma(D+r;L).

If E_dd is the matrix of the omitted prime kernel in the divided-difference basis, then

    |(E_dd)_(jk)| <= binom(j+k,j) r^(-(j+k)) M_N.

Consequently,

    || B_dd^(-1/2) E_dd B_dd^(-1/2) ||_2
      <= (M_N/b_*) max_j sum_(k=0)^(m-1) binom(j+k,j) r^(-(j+k)).

For fixed m,sigma,D,r and the collision neighborhood, the right-hand side contains no inverse power of the node separation. It decays Gaussian-fast in log N.

### Proof

For a complex argument z within distance r of a real d with |d|<=D,

    |exp(-(z +/- log n)^2/(4 sigma²))|
      <= exp(r²/(4 sigma²))
         exp(-(log n-(D+r))²/(4 sigma²)).

Both branches satisfy this inequality when log n>D+r. Bounding coefficients by log n/sqrt n and using the repository's decreasing-summand integral comparison gives |T_N(z)|<=M_N.

Cauchy's derivative estimate yields

    |T_N^(j+k)(d)| <= (j+k)! r^(-(j+k)) M_N.

The mixed Hermite-Genocchi integral formula for divided differences divides this supremum by j! k!, giving the entrywise bound. The matrix is real symmetric. Its spectral norm is bounded by its largest absolute row sum, and congruence by B_dd^(-1/2) costs at most 1/b_*. QED.

### What this fixes, and what it does not

The old coarse estimate divides an entrywise tail estimate by lambda_min(B_raw). Near collisions, B_raw degenerates. However, entries of an analytic omitted-prime kernel are NOT independently adversarial errors; their divided differences satisfy derivative bounds.

This theorem controls that **structured analytic truncation error**. It does not remove arbitrary measurement noise, roundoff amplification from a careless divided-difference implementation, or the statistical difficulty of separating nearly identical sources. Stable coordinates must be evaluated directly via derivatives/divided-difference algorithms, not by subtracting nearly equal binary64 entries.

Numerical evaluation of erfc, Gram floors, gamma terms, etc. still requires outward-rounded intervals before a result can be called certified. No numerical interval bound is claimed here.

## 5. Signed collision law

Let the spectral parameter be z=(rho-1/2)/i. A real z corresponds to a zero on the critical line; a quartet with parameters +/-gamma +/- i a corresponds to displacement |Re rho-1/2|=a.

For fixed centers mu_j and width sigma define the analytic feature vector

    f(z) = sqrt(2 pi) sigma exp(-sigma² z²/2) (exp(i mu_j z))_j.

Let B be the positive Gaussian Gram matrix and W=B^(-1/2). Choose Q with orthonormal columns annihilating the whitened finite real background and the baseline feature vectors f(+/-gamma). This is an idealized finite-model construction, with background specified.

For a real split, the positive-frequency pair contributes

    f(gamma+b) f(gamma+b)* + f(gamma-b) f(gamma-b)*.

For an off-axis split, the correct contribution is instead

    f(gamma+i a) f(gamma-i a)* + f(gamma-i a) f(gamma+i a)*.

The negative-frequency partners are included as well. The asterisk denotes conjugate transpose.

Set

    v_+ = Q* W f'(+gamma),
    v_- = Q* W f'(-gamma),
    D_jet = 2(v_+v_+* + v_-v_-*).

### Proposition 3: the sign of squared splitting survives the collision

After projection, the real and imaginary splits satisfy

    R_real(b) = +b² D_jet + O(b⁴),
    R_off(a)  = -a² D_jet + O(a⁴).

### Proof

Write u=f(gamma), v=f'(gamma). For real splitting,

    f(gamma +/- b) = u +/- b v + O(b²).

Since Q*Wu=0, only the two outer products of the first derivative survive at second order. They contribute +2b² vv* after whitening and projection.

For imaginary splitting,

    f(gamma +/- i a) = u +/- i a v + O(a²).

In the cross-pairing the first surviving product is

    (i a v)(-i a v)* = -a² vv*.

The reversed pairing gives the same result. Symmetry under a->-a removes odd orders, and the negative-frequency pair is treated identically. QED.

If C=lambda_max(D_jet)>0, then

    lambda_min(R_off(a)) = -C a² + O(a⁴).

If the quartic remainder is bounded by C_4 a⁴ and all remaining errors in the relevant projected operator have norm at most eta, then

    lambda_min(R_computed) <= -C a² + C_4 a⁴ + eta.

This gives a sufficient condition for a negative computed value:

    C a² > C_4 a⁴ + eta.

For a guaranteed interval-certified negative value, the computation must also add its error enclosure back to the observed value. If eta=epsilon is precisely the arithmetic operator error, a simple conservative sufficient condition is

    C a² > C_4 a⁴ + 2 epsilon.

An unmodelled background needs its own additional allowance. The leading displacement-resolution scale is still proportional to sqrt(epsilon/C), under these finite-model and nondegeneracy assumptions. This is not a universal exclusion radius for zeta zeros.

### Why not fit two almost identical modes directly?

Near collision, individual roots have square-root sensitivity. The pair's squared splitting is a more regular variable: q=b² for two real parameters and q=-a² for a conjugate nonreal pair. The projected derivative block detects the sign of q without first requiring accurate separate recovery of two nearly coincident frequencies.

No missing Smith grade alone proves this sign. The sign follows from the correct conjugate pairing in the Weil form. Furthermore, zero-side amplitudes are constrained by the Gaussian envelope and integer multiplicities; they are not freely variable Prony weights. The raw moment-Jacobian exponent list therefore must not be copied verbatim into a claimed zero-detection rate. The signed law above is derived directly with the correct feature envelope.

## 6. Executed controls

All raw values and environment versions are in `results.json`. The script prints no mathematical certificate.

### 6.1 Signed local control

Parameters: sigma=0.1; 41 centers spaced 0.15 on [-3,3]; four positive-frequency background ordinates and their negatives; a double baseline at +/-25.010857580145688; all Gram modes retained. The whitened Gram condition number is approximately 39.29785. The projected dimension is 31.

Predicted C = 1.2226468170909526.

| a | computed negative eigenvalue | ratio to -C a² |
|---:|---:|---:|
| 0.1 | -0.0124159177315 | 1.0154950 |
| 0.03 | -0.00110190526846 | 1.0013842 |
| 0.01 | -0.000122283473488 | 1.0001537 |
| 0.003 | -0.0000110039735555 | 1.0000138 |
| 0.001 | -0.00000122264869547 | 1.0000015 |

The same-size real splits give the positive leading derivative block. These are deliberately injected spectral controls, not actual off-line zeta zeros. The projection is oracle-informed in this control; an end-to-end blind estimator remains to be constructed and tested.

### 6.2 Cosine-filter failure

A synthetic quartet at +/-25.010857580145688 +/- 0.01 i, sampled at step0.04 on [0,10], gave matrix-pencil growth rates

    +0.010000000000035578
    -0.009999999999588490

but the ordinary-cosine amplitude ratios were approximately

    -418003576.1714
    +418003578.1748.

Both were outside the repository's (0.5,2) acceptance range and were discarded. The raw mode estimator resolved the intended departure, but the subsequent filter rejected it. The repository already warns that this can happen; this control demonstrates an instance. Near-degenerate least squares makes exact acceptance outcomes platform-sensitive.

### 6.3 Independent prime-side reconstruction

Using sigma0.1, 251 samples on [0,10], prime cutoff176216, and a fixed eight-pair model order, the independently reconstructed prime-side kernel yielded frequencies

    14.134725141735673
    21.022039638735016
    25.010857580000100
    30.424876125641443
    32.935061588701750
    37.586177226234440
    40.918691694445734
    43.327022682368295.

No reference zero locations entered the forward arithmetic assembly. Reference values were used only afterward for grading. Doubling the Gauss-Legendre gamma quadrature from2048 to4096 nodes changed the samples by at most1.02152e-12. Agreement with the 14-reference-zero comparison signal was about7.03e-13. Neither number is a rigorous error enclosure.

This is a normalization/regression check, not evidence of new zero locations, completeness, or RH.

### 6.4 Structured-tail control

At80 decimal digits, sigma0.7, three nodes (-h,0,h), compare the SAME omitted finite prime-power block 16<n<=4096 before and after exact divided-difference congruence.

| h | coarse raw-coordinate bound | actual relative norm of finite block |
|---:|---:|---:|
| 0.1 | 6.12477e3 | 2.18519709 |
| 0.01 | 5.67852e7 | 2.16238547 |
| 0.001 | 5.67413e11 | 2.16215806 |
| 0.0001 | 5.67409e15 | 2.16215578 |

The transformed Gram floor stays near0.457 instead of collapsing. The control supports the distinction between structured-tail behavior and the coarse raw estimate. It uses a finite omitted block and high-precision floating arithmetic, not the infinite-tail theorem evaluated in intervals.

## 7. A complementary two-packet completeness specialization

This derivation is useful for identifying where the computational difficulty resides. It belongs to the established family of boundedness/positivity reformulations of RH, not an asserted new route around those difficulties.

Fix sigma>0 and define the full, untruncated Gaussian Weil kernel

    K_sigma(d) = 2 pi sigma² sum_rho
       exp(sigma²(rho-1/2)²) exp(d(rho-1/2)),

with multiplicities over nontrivial zeta zeros. Standard zero-counting bounds and the Gaussian factor give absolute locally uniform convergence. Functional-equation and conjugation symmetries make K real and even on the real axis. Its prime-side realization is the completed explicit formula, including the pole terms.

### Proposition 4

For any one fixed sigma>0, the following are equivalent:

1. RH;
2. K_sigma is bounded on [0,infinity);
3. the two-by-two matrix with diagonal K_sigma(0) and off-diagonal K_sigma(d) is positive semidefinite for every real d.

### Proof

Under RH, writing rho=1/2+i gamma gives a cosine sum with positive Gaussian weights. Therefore |K_sigma(d)|<=K_sigma(0), proving 1=>3=>2.

If K_sigma is bounded on the positive real axis, its one-sided Laplace transform is holomorphic for Re s>0. In Re s>1/2, termwise integration gives

    integral_0^infinity exp(-sd) K_sigma(d) dd
      = 2 pi sigma² sum_rho
          exp(sigma²(rho-1/2)²)/(s-(rho-1/2)).

The Gaussian weights make the right side a normally convergent meromorphic sum off its discrete poles. At s=rho-1/2, the residue is the nonzero Gaussian weight times the positive integer multiplicity. Such a pole cannot occur in Re s>0 if the left side is holomorphic there. Thus no zero has Re rho>1/2. The functional equation excludes Re rho<1/2 as well. QED.

For d>0, the corresponding Gaussian Gram matrix is

    B = sqrt(pi) sigma [[1,r_d],[r_d,1]],
    r_d = exp(-d²/(4 sigma²)).

The generalized eigenvalues are exactly

    (K_sigma(0)+K_sigma(d))/(sqrt(pi) sigma (1+r_d)),
    (K_sigma(0)-K_sigma(d))/(sqrt(pi) sigma (1-r_d)).

Thus a failure is visible in a two-packet span at SOME separation, in principle. It does not follow that the separation is feasible, uniformly bounded, or lies on a fixed sampled grid. Larger separation requires an exponentially larger prime range under the current direct-sum implementation. Increasing matrix dimension is therefore not the only resource; aperture and precision are also fundamental.

Suzuki's screw-function work already proves a scalar boundedness equivalence by closely related transform reasoning. This Gaussian specialization needs literature review before any originality claim. It establishes no positive bound on the actual kernel.

## 8. The decisive next result

The next deliverable should be an end-to-end, non-oracle version of the signed test:

- Work in derivative/divided-difference coordinates without dropping small Gram directions.
- Estimate a baseline and clustered derivative subspace from arithmetic samples, with no unit-circle-only acceptance filter.
- Freeze the resulting trial function before certification.
- Evaluate its SCALAR Weil form independently using pole, gamma, conductor, and prime terms, plus structured tail and outward-rounded arithmetic bounds.
- Test separately on real near-collisions, exact multiple roots, nonreal quartets, noisy controls, wrong pole orientation, and insufficient cutoffs.

A crucial distinction: validity of a certified negative value on a fixed trial function does NOT require the fitted zeros to be correct. The fitting step selects a function; the independent arithmetic evaluation checks it. Model accuracy affects sensitivity and efficiency, not the logical meaning of a genuinely certified sign.

For a finite idealized background the negative curvature law is supplied above. To obtain a theorem for the true infinite problem, the unresolved tasks include quantitative residual-background control, collision-uniform construction of useful trial functions, and explicit constants for the remainder and all arithmetic errors. No finite collection of successful controls supplies these automatically.

The potentially publishable target is a matched upper/lower relation among displacement, height, nearby spectral spacing, packet geometry, prime cutoff, and total error: a **detectability law for arithmetic spectral defects**, not an extrapolation from positive numerical matrices.

## 9. Relation to existing literature and originality boundary

The ingredients have established relatives:

- Batenkov and Yomdin, *Geometry and Singularities of the Prony mapping*, arXiv:1301.1336: collisions, divided differences, and the relationship between roots and polynomial coefficients.
- Batenkov and Diab, *Super-resolution of generalized spikes and spectra of confluent Vandermonde matrices*, arXiv:2203.11923, ACHA65(2023): sharp clustered/confluent singular-value and recovery bounds.
- Barthelme and Usevich, *Spectral Properties of Kernel Matrices in the Flat Limit*, arXiv:1910.14067, SIAM J. Matrix Anal. Appl.42(2021): flat-kernel spectral asymptotics.
- Suzuki, *Aspects of the screw function corresponding to the Riemann zeta-function*, arXiv:2206.03682, JLMS(2023): Weil-related positivity and boundedness equivalents of RH; Theorem1.6 is the boundedness result.
- Shi, *Construction of Finite Hilbert--Polya Matrices from Weil's Explicit Formula*, arXiv:2609.04908v1, submitted2026-09-04: a related recent preprint explicitly separates reconstruction from RH and identifies relative metric control as an unresolved issue. Its claims have not been independently validated here.

Accordingly, none of the following is claimed new in general: primes determine zeros; collisions lead to derivative jets; nonreal zero pairs can yield indefinite Weil forms; boundedness of a suitable zero-generated function can characterize RH.

The concrete work supplied here is the specialized Hermite factorization, the structured prime-tail bound that remains finite through a fixed-size collision, the projected signed splitting calculation, and reproducible controls connecting those calculations to the actual estimator conventions. Their exact originality beyond this repository remains unestablished. The central infinite-background detectability theorem remains a research target.

## 10. Source links

- https://github.com/etocore/finite-Weil/tree/2567605735e27e7fd11e464a34e8e31fc9a0e1b7
- https://github.com/etocore/finite-Weil/tree/294af97ea4dafa2411e82f5915604e75d0260f4a
- https://github.com/etocore/finite-Weil/blob/a09c11ac54a5e6d4c28bb417d26c7bed74fae6cf/docs/PHASE2_EXPLORATORY_RUN_PLAN.md
- https://arxiv.org/abs/1301.1336
- https://arxiv.org/abs/2203.11923
- https://arxiv.org/abs/1910.14067
- https://arxiv.org/abs/2206.03682
- https://arxiv.org/abs/2609.04908
