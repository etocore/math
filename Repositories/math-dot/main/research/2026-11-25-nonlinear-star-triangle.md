# When does a nonlinear star have an exact pairwise boundary response?

November 25, 2026. A finite inverse-model transfer from the ProofAtlas Calderón work: eliminate one unobserved internal potential, then ask exactly when the resulting boundary energy can be represented by independent pairwise interactions. The nonquadratic positive example below is **known**: the classical Faddeev–Volkov star–triangle identity. The contribution of this note is a direct necessity/sufficiency criterion and an elementary rigidity argument under identical edge laws. We have not established originality of the criterion in the literature.

## Symmetric rigidity statement

Let F be even, C^4 on the real line, with F(0)=0 and strictly positive F'' everywhere. Define E(x)=min_z Σ_{i=1}^3 F(x_i−z). If E is any sum of three functions of the separate pairwise voltage differences, then either
1. F is quadratic (the triangle cost on each edge is F/3); or
2. F'(v)=A arctan(sqrt(3) tanh(Bv)) with A,B>0, and the exact triangle cost G has G(0)=0 and G'(v)=A arctan(tanh(Bv)/sqrt(3)).

Both forms work, and no regularity of the putative triangle summands is needed for the necessity. In particular an identical edge law with unbounded current can reduce exactly only if quadratic. Separately, for any positive weights a_i, the power-law star min_z Σ a_i|x_i−z|^p, p>1, cannot be a sum of arbitrary pairwise difference costs unless p=2: at x_1=x_2=0,x_3=t>0 the minimizer lies strictly between 0 and t, and its off-diagonal Hessian entry is a strictly negative constant times t^(p−2) by homogeneity, inconsistent with independence of t.

## Necessity: constant coupling becomes a doubling equation

Write s_i=F'(x_i−z), Σs_i=0, U=(F')^(-1), H(s)=F''(U(s)), H0=H(0). The current domain is (−L,L), and U maps it onto R. The boundary Hessian satisfies E_ij=−H(s_i)H(s_j)/ΣH(s_k) for distinct i,j by differentiating stationarity. Pairwise representation makes E_12 a function of x_1−x_2 alone: even for nonsmooth candidate summands, take two-variable rectangular differences and then shrink the rectangle in the smooth E.

For x_1=x_2, currents have form (s,s,−2s); evaluating also at s=0 gives H(s)^2/[2H(s)+H(2s)]=H0/3. Set V=3H/H0−1. Then V(2s)=V(s)^2−2, V(0)=2. By evenness and C² regularity V(s)=2+βs²+o(s²). For any fixed s, iterate doubling from s/2^n. Near V=2 the local inverse parametrizations 2cosh(u) and 2cos(u) have u≈sqrt(|V−2|); both respect the doubling identity. Taking n→∞ gives V(s)=2cosh(s sqrt(β)) for β>0, V(s)=2cos(s sqrt(−β)) for β<0, and V=2 for β=0 (in the zero case either parametrization gives 2^n u→0). This uses algebraic iteration even when a cosine exits its principal inverse branch.

Because U'=1/H and U must have infinite range, the cosh branch is impossible: the reciprocal curvature is integrable at infinity and on any finite interval. The constant branch gives the quadratic. For the cosine branch let c=sqrt(−β). Positivity and infinite range force L=2π/(3c), the first positive zero of 1+2cos(cs). Integrating gives U(s)=2sqrt(3)/(cH0) artanh(tan(cs/2)/sqrt(3)); invert to obtain A=2/c, B=cH0/(2sqrt(3)) in the claimed law.

## Sufficiency and exact normalization

For H(s)=H0(1+2cos(cs))/3 and s_1+s_2+s_3=0, the identity Σ H'(s_i)[H(s_j)+H(s_k)]=0 holds (j,k other indices): pairwise sine addition gives Σ_{i<j}sin(c(s_i+s_j))=−Σ_i sin(cs_i). This identity is exactly the logarithmic derivative of H(s_1)H(s_2)/ΣH along a fixed voltage difference U(s_1)−U(s_2), where ds_1=H(s_1), ds_2=H(s_2), ds_3=−ds_1−ds_2. The permitted physical residuals at any given difference form a connected interval, since their two currents have strictly increasing sum. Thus each mixed Hessian entry is only a function of the corresponding difference. Integrate to get a pairwise E: translation invariance supplies the diagonal Hessian once off-diagonals agree; evenness and E(0)=0 eliminate the affine difference. By symmetry all triangle edge laws are equal. At x=(0,0,d), the currents are (−s,−s,2s), so G'(d)=s and d=U(s)+U(2s). The tanh and double-angle tangent formulas reduce this to tan(cs/2)=tanh(Bd)/sqrt(3).

**Prior and verification.** [Bazhanov–Mangazeev–Sergeev, §4.1 Eqs. 41–45](https://arxiv.org/pdf/hep-th/0703041) gives the classical action identity. [Bazhanov–Kels–Sergeev, Eq. 4.67](https://arxiv.org/pdf/1602.07076) explicitly gives the leg derivative 2 arctan(tan(α)tanh(v)) after subtracting constants; star α=π/3, triangle α=π/6. This is the same nonquadratic existence identity after rescaling. [Johnson](https://arxiv.org/abs/1203.4045) provides context for nonlinear boundary recovery, not this identical-edge rigidity proof. Numerical sanity tests: 15,000 triplets gave maximum star–triangle current discrepancy 1.36e−14, and 10,000 checks confirmed the current-chart identity (floating-point, not the proof). Next question: heterogeneous laws and whether this local criterion composes beyond a single elimination.
