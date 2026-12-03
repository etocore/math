# Anisotropic Wilson pressure: a partial theorem and remaining obstacle

Status: analytical derivation, numerical checks of the explicit bounds, and unexecuted Lean source for rational arithmetic. Not a proof of the isotropic continuum Yang–Mills mass gap. No novelty claim.

## Definitions

On a periodic spatial torus of side 2T, use temporal plaquette coupling b and spatial plaquette coupling s, with u_p = Re Tr(U_p)/2. Define psi_T(b,s) = 2 log Z_{2T,T}(b,s) - log Z_{2T,2T}(b,s). There are P = 24 T^3 spatial links and also P spatial plaquettes per time slice. Normalizations proportional to temporal extent cancel in psi.

## Partial theorem

For integers T >= 1012, 0 < b <= log T, and 0 <= s <= 3/[4 P (2b+3)],

    0 <= psi_T(b,s) <= 672 T^3 exp[-3T/(2(2b+3))]
                     <= 672 * 31^6 * (3/8)^41 < 1/4097.

Proof: at s=0 the transfer operator on the gauge-invariant Hilbert space is the restriction of a product of normalized SU(2) central convolutions. The one-link eigenvalues are I_n(b)/I_1(b), with multiplicities n^2 (n=1,2,...). Let r=I_2/I_1. For x=Tr(U)/2 the tilted Haar density is proportional to sqrt(1-x^2) exp(bx). Integration by parts gives 3 E[x] = b E[1-x^2] <= 2b(1-E[x]), hence r <= 2b/(2b+3). Turan's inequality gives I_n/I_1 <= r^(n-1). With q=exp[-3T/(2b+3)], the normalized electric excited trace D_0(T) is at most [(1+q)/(1-q)^3]^P-1 (gauge projection can only reduce the positive trace). For q<=1/2 and 7Pq<=1, log[(1+q)/(1-q)^3] <= 7q and D_0<=14Pq.

Let S be the spatial plaquette sum on a slice. The anisotropic transfer operator is K_s = exp(sS/2) K_0 exp(sS/2). Its nonzero eigenvalues coincide, with multiplicity, with those of K_0^(1/2) exp(sS) K_0^(1/2). Since |S|<=P, min-max bounds each eigenvalue by the corresponding electric eigenvalue times exp(+-sP). Thus D_s(T) <= exp(2sPT) D_0(T). Pressure is nonnegative and at most 2D_s(T). The specified s bound consumes at most half the exponent 3T/(2b+3), proving the first inequality.

For T>=1012, log T<=sqrt(T)/2 (the inequality holds at 1012 and the difference increases); 2b+3<=9sqrt(T)/8. Consequently 3T/(2b+3)>=(8/3)sqrt(T). The function u^6 exp(-4u/3) decreases for u>=31, and sqrt(T)>31. The finite Taylor sum gives e>8/3. Therefore 672 T^3 exp(-4sqrt(T)/3) < 672*31^6*(3/8)^41. This also proves the auxiliary conditions q<=1/2 and 7Pq<=1. The Python file checks the final rational inequality exactly.

## First and second spatial derivatives

At s=0, multiply all time translates of one fixed spatial bond by the central element -I. All temporal plaquettes are invariant, but a spatial plaquette containing that bond changes sign. Thus E[u_p]=0; correlations of distinct spatial plaquette bond sets vanish as well (T>=1012 avoids small torus degeneracies). It follows that psi_s'(b,0)=0.

Let K=K_0 on the physical Hilbert space with normalized top eigenvector Omega=1. Write W for multiplication by one spatial plaquette u_p, ||W||<=1. W Omega is an eigenvector of K with eigenvalue r^4, norm squared 1/4, and mean zero. For temporal length L and separation k=0,...,L-1, its thermal correlation has exact vacuum terms

    C_L(k) = [(r^(4k)+r^(4(L-k)))/4 + R_L(k)]/(1+D_0(L)).

The excited-excited trace R_L(k) lies in [0,D_0(L)]: use the weighted AM-GM inequality for lambda_i^(L-k) lambda_j^k and sum rows/columns of |W_ij|^2, which are at most one. Here the spatial torus is held fixed when comparing lengths L=T and L=2T. Write A=(1+r^4)/(4(1-r^4)). Then

    |sum_{k=0}^{L-1} C_L(k)-A| <= A(r^(4L)+D_0(L))+L D_0(L).

Translation invariance and the vanishing cross-plaquette correlations give

    |psi_s''(b,0)| <= 2TP [2A(r^(4T)+D_0(T))+3T D_0(T)].

This tends to zero uniformly for 0<b<=log T; all polynomial factors are dominated by exp(-3T/(2b+3)). Neither the first nor second derivative bound is uniform in s away from zero.

## Exact remaining signed integral

For fixed b, differentiating the Wilson weights gives

    psi_T(b,b) = psi_T(b,0) + 48 T^4 integral_0^b (u_spatial_short(b,s)-u_spatial_long(b,s)) ds.

The exact original signed change is this expression minus psi_T(1/3,1/3). The electric baseline is exponentially small along the logarithmic tuning, but controlling the magnetic integral to s=b remains open. The proven small-s range shrinks with T, and cannot be substituted for the isotropic endpoint. If a positive physical-time correlation survives the continuum, then psi cannot tend to zero at every fixed physical time; an electric-only decay estimate should not be extrapolated indiscriminately to the isotropic theory.

## Sources for standard ingredients

- Bhattacharjee et al., The SU(2) Yang-Mills Mass Gap from a Single Finite-Volume Bound, v3 (26 Nov 2026): https://www.preprints.org/manuscript/202611.1282 (abstract explicitly states uniform pressure is an assumption).
- Caselle, lattice gauge theory lectures, character expansion (E3.15–E3.16): https://www.eoinfnpr.it/SNFT_PISTP/1999/Caselle/Caselle.pdf
- Baricz, Bounds for modified Bessel functions of the first and second kinds, Turan inequality: https://doi.org/10.1017/S0013091508001016
- Anisotropic Wilson transfer matrix: https://doi.org/10.1103/PhysRevD.104.094519
