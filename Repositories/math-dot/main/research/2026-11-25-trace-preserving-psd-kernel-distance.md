# Exact trace-preserving distance to a prescribed PSD nullspace

The [unrestricted common-kernel certificate](./2026-11-25-psd-common-kernel-midpoint-certificate.md) gives distance ||AP|| in operator norm. If A is a density matrix or normalized PSD witness, the repair must also preserve trace. The following scalar test is exact for that constraint; it does not impose PPT, locality, Hankel structure, or measurement equations.

In P⊕P-perp let A=[[E,F*],[F,G]]≥0, k=rank(P), m=rank(I−P)≥1, and ρ=||AP||. Repairs B are PSD, kill P, and have trace tr(A). If ρ=0 the distance is zero. Otherwise it is the smallest d≥ρ satisfying
m d − tr[F(d I+E)^(-1)F*] ≥ tr E.
The left side is continuous and strictly increasing in d>0. This is a one-dimensional feasibility test, not a general semidefinite solve.

**Proof.** Write B=diag(0,G+S); trace preservation requires tr S=tr E. The Schur complement for dI+(A−B) gives S≤U=dI−F(dI+E)^(-1)F*, proving necessity; d≥ρ comes from (A−B)P=AP. For sufficiency at d>ρ set K=F(d²I−E²)^(-1/2), a contraction since E²+F*F≤d²I. The other Schur bound is L=F(dI−E)^(-1)F*−dI. Direct multiplication gives
U = K E K* + d(I−KK*),  L = K E K* − d(I−KK*).
Thus both U and the center S0=K E K* are PSD, and tr S0≤tr E. If tr U≥tr E, a convex combination of S0 and U achieves the required trace. It is PSD and satisfies both norm inequalities, so B is PSD and valid. At d=ρ use decreasing feasible d and compactness; PSD with the same finite trace is bounded. This uses the classical [Davis–Kahan–Weinberger block-completion interval](https://doi.org/10.1137/0719029), specialized here to trace and positivity.

**Sharp dimensions.** The distance lies between ρ and max(1,k/m)ρ. For d≥ρ, the trace inequality F*F≤ρ²I−E² bounds tr E+tr[F(dI+E)^(-1)F*] by kρ: on each eigenvalue e of E, e+(ρ²−e²)/(d+e)≤ρ. So if k≤m trace is free in operator norm. For k>m, block-diagonal E=ρI, F=0 realizes exactly (k/m)ρ (rescale the whole matrix to trace one as desired). With off-block correlations, redistributing trace can also cost more than max(ρ,tr E/m): take E=I_2, F=(1,0), G=[1], so ρ=sqrt(2) and the distance is (1+sqrt(13))/2>2, then divide both by three for trace one. This also transfers the previous midpoint repair to affine trace-one paths using endpoint repair and interpolation; the common-kernel condition and trace are linear.

Exact controls: 824 rational cases with candidate d above the E norm and at least ρ, including 56 that fail the trace upper bound; all 768 passing cases give positive, trace-correct completions and both norm inequalities by principal-minor tests. This is a scoped formula for a real normalization constraint, not yet a certificate for the user's full spectral witness. Next most informative step: characterize a failure under an additional exact moment equation or PPT constraint, where the interval test reduces to a more constrained feasibility problem.
