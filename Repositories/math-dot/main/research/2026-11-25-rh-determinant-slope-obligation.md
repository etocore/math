# RH slope source audit and a sharp finite-packet spectral certificate

## What the source actually says

Read the original community mirror at 40e56bab, [src/Main.lean](https://github.com/leanprover-community/riemann-hypothesis/blob/40e56bab/src/Main.lean), and [SlopeIneqMean.lean](https://github.com/leanprover-community/riemann-hypothesis/blob/40e56bab/src/Formalism/HarderNarasimhan/HarderNarasimhanProofs/SlopeIneqMean.lean). The top-level unconditional theorem is an alias of `rhOfAll`; the separate Dirichlet theorems are not general Hecke or automorphic RH. This read does not re-run a kernel. [Lean FRO/Mathlib's joint statement](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/) and [Sutherland's verification record](https://math.mit.edu/~drew/grh/) cover the check status.

A distinction that matters for transfer: the declaration `slope_inequality_mean` is not itself a theorem that a collection of nearly orthogonal maps is injective. The pinned proof takes a single nonzero-on-the-module map, sets s to mean log of its operator norms over infinite places, and rescales the target's place metrics by c_v=||φ||_v exp(−s), with mean log c_v=0. This leaves lattice slope terms unchanged and makes the local operator norms equal exp(s); the max-slope branch still explicitly assumes injectivity on the module. The [Pei roadmap](https://peabrane.github.io/files/pei-2026-claimed-lean-proof-rh-roadmap.pdf), §§3.2–3.4, discusses the larger family of period maps and overlap controls needed upstream/downstream. Its description of the mean label bundles different layers; the literal theorem above establishes the place normalization, not the frame construction. Separately the original [LocalQuadraticParts.lean](https://github.com/leanprover-community/riemann-hypothesis/blob/40e56bab/src/Formalism/SharpRestriction/Divisibility/LocalQuadraticParts.lean) defines the arithmetic locality predicate adm2. [Alpöge's announcement](https://alpo.ge/remark.pdf) identifies repeated theta lifts and divisibility as part of the proof. No forced divisibility is thereby implied for arbitrary Gaussian packets.

The more direct historical cousin of finite-Weil compression is the **separate August** [Alpöge–Furman paper](https://arxiv.org/abs/2608.13637), which explicitly uses a rank–trace estimate on finite Weil compressions and has a different target (critical-line zero proportions). Do not infer that the November result is a corollary of the user's finite-dimensional repository.

## Transfer that is justified: block moment certificates

Partition a Hermitian operator H on a finite orthogonal direct sum. In block i write dimension n_i, mean µ_i=tr H_ii/n_i, and centered squared Frobenius size V_i=tr[(H_ii−µ_i I)^2]. Suppose off-diagonal block norm is at most b_ij=b_ji>=0. Define
```
ell_i = µ_i − sqrt((n_i−1)V_i/n_i),   ell_i=µ_i when n_i=1;
C_ii=ell_i,   C_ij=−b_ij for i≠j.
```
Then λ_min(H) >= λ_min(C). This is the sharp universal bound from these summaries alone, with no PSD assumption on H.

Proof: for each smallest diagonal-block eigenvalue, its negative deviation must be compensated by the other n_i−1 deviations. Applying Cauchy–Schwarz gives the stated ell_i. For a vector with components v_i, put t_i=||v_i||. Off-diagonal quadratic terms are bounded below by −2 b_ij t_i t_j, so the global Rayleigh quotient is bounded by that of C on t. Sharpness: choose each nontrivial diagonal block with one eigenvalue ell_i and all others equal to µ_i+(µ_i−ell_i)/(n_i−1). Set every off-diagonal block to the rank-one map of magnitude −b_ij pairing those same selected first axes. The invariant span of the first axes has exactly matrix C; the other directions have eigenvalue ≥ell_i, which in turn is ≥λ_min(C). This proves the summary cannot be improved without more structure. The one-block trace bound is classical, see [Wolkowicz–Styan's trace-bound line of work](https://doi.org/10.1016/0024-3795(80)90258-0) and [Benedetto–Fickus frame-potential diagnostics](https://arxiv.org/abs/2112.02916) for adjacent context.

In two blocks a simple all-rational positivity sufficiency test is ell_1>0, ell_2>0, and ell_1 ell_2>b_12², using outward rational enclosures for the square roots when necessary. Separate block statistics can be decisive even with zero coupling: H=diag(1,1,5,5) gives global trace-only floor 3−sqrt(12)<0, but the two-block test gives the exact minimum 1.

## Connection to the actual finite-Weil artifact

The pinned [packet model](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/finite_weil/packets.py) gives B_ij=sqrt(π)σ exp(−(t_i−t_j)^2/(4σ²)) and the symmetric translation block −(C(s)+C(−s)). The [experiment](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/experiments/convergence.py) uses evenly spaced symmetric centers and a Gram retention tolerance; [operators.py](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/finite_weil/operators.py) computes intrinsic spectra by whitening. Reflection of the center index commutes with the Gram and with each two-sided translation block because it interchanges C(s) and C(−s). Hence for those blocks the even/odd splitting is exact at the analytic level. If the assembled form also preserves reflection, compute the two summaries on the corresponding certified retained Gram subspaces. The spectral traces can be calculated there via tr(B_i^(-1) A_i) and tr[(B_i^(-1) A_i)^2], as the pencil is similar to its Hermitian whitening. If parity-breaking coupling is only bounded, retain the b_12 term. A uniformly positive finite certificate still says nothing about omitted packet modes or infinite-dimensional limit.

Exact replay: 864 synthetic integer block matrices, principal-minor checks against the sharp two-block criterion (nonnegative variant in the code), and a global-versus-block negative control. No native numerical or runtime gain is claimed. Next verify full assembly and interval errors with an actual parameter sweep; if the coarse certificate is vacuous there, record a null result rather than altering the benchmark.

```js
const det=A=>A.length===0?1n:A[0].reduce((s,x,j)=>s+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
function psd(A){for(let m=1;m<2**A.length;m++){const take=A.map((_,i)=>i).filter(i=>m>>i&1);if(det(take.map(i=>take.map(j=>A[i][j])))<0n)return false;}return true;}
let fixtures=0;for(let d=2;d<=4;d++)for(let e=2;e<=4;e++)for(let a=0n;a<=3n;a++)for(let b=0n;b<=3n;b++)for(let c=0n;c<=5n;c++){
 const m1=7n,m2=11n,L1=m1-BigInt(d-1)*a,L2=m2-BigInt(e-1)*b;
 const V1=BigInt(d*(d-1))*a*a,V2=BigInt(e*(e-1))*b*b;
 if((m1-L1)**2n*BigInt(d)!==BigInt(d-1)*V1||(m2-L2)**2n*BigInt(e)!==BigInt(e-1)*V2)throw "variance";
 const A=Array.from({length:d+e},(_,i)=>Array.from({length:d+e},(_,j)=>i===j?(i===0?L1:i<d?m1+a:i===d?L2:m2+b):(i===0&&j===d||i===d&&j===0)?-c:0n));
 const expected=L1>=0n&&L2>=0n&&L1*L2>=c*c;
 if(psd(A)!==expected)throw "sharp";
 fixtures++;
}
const dim=4n,T=12n,V=16n;
if(T*T*dim>=V*(dim-1n)*dim*dim)throw "negative control";
console.log({fixtures});
```
