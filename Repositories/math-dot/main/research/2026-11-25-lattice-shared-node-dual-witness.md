# Positivity projection almost never preserves full-rank shared spectral lines

**Scope.** The closed matrix-valued Hausdorff moment cone on [0,1] with the complete time-moment grid 0,...,D, a fixed positive-definite quadratic metric, and full-rank matrix weights at each specified spectral line. This does not analyze rank-one physical residues, a singular metric, or discretized/lattice data with additional structural constraints.

## Normal cone from the node polynomial

Let E be the real space of m-by-m Hermitian matrices, r=m², paired by trace. Write K for the spectra of moment arrays M_j=∫x^j dW(x), W a positive semidefinite matrix measure. K is closed: a bounded sequence of arrays has bounded tr M0, hence bounded variation of W and a weakly convergent subsequence on the compact interval. Its dual is exactly the coefficient arrays of Hermitian matrix polynomials Q(x) PSD for every x in [0,1], by testing rank-one atoms and then integrating. For a given signal X with distinct support x_i and every W_i positive definite, such a polynomial complements X precisely when Q(x_i)=0 at every node: its trace pairing with each W_i is nonnegative and vanishes only at zero.

For an interior node, every scalar quadratic form of Q is nonnegative on both sides, so its derivative is zero along with its value. Polarization makes Q'(x_i)=0 as a matrix. At endpoints only one zero is forced. With k interior nodes and e included endpoints, let p(x) be the product of their interior squared factors times x if 0 is present and (1-x) if 1 is present, and let τ=2k+e. Every complementing polynomial is exactly p(x) R(x) where R is PSD throughout [0,1] and deg R<=D-τ (positivity extends by continuity at the zeros). Conversely every such polynomial complements X. If D<τ there is no nonzero complement.

Let the metric be G=Σ^{-1}, Σ positive definite. Use the standard normal-cone condition for nearest projection: P_K(Y)=X iff Y−X=−Σ coeff(p R), with R as above. At D=τ and specified nodes this is only a single m-by-m PSD dual matrix. Define L(Y)=Σ_j p_j Y_j, where here the summation sign is a sum over j and p_j are polynomial coefficients. If P_K(Y) is supported on the specified nodes with PD residues, its unique possible dual matrix is C=−(L Σ L*)^{-1}L(Y). The inverse exists because L is surjective. Check C PSD and reconstruct and verify X=Y+Σ L*C against the specified Vandermonde support with PD weights; if both pass, projection is certified. The equality L(X)=0 alone need not imply supported physical data.

## Shared-line obstruction

Fix k>=1, e and D>=τ. The entire set of inputs Y whose projection has that number of shared nodes with PD residues is an image of parameters: k interior coordinates, (k+e)r residue coordinates, and (D−τ+1)r dual polynomial coefficients. The map is polynomial; restricting it to countably many bounded boxes shows that its image is Lebesgue null when its dimension is less than the ambient dimension (D+1)r. The deficit is
```
k(r−1).
```
Consequently for m>1 and absolutely continuous noise across all observation coordinates, nearest causal-cone projection almost surely does **not** return that full-rank common-line pattern, even with unknown (moving) locations and however small the noise. This conclusion does not say which other pattern is selected. In particular it does not rule out lower-rank weights on some locations or recovery of nearby clusters. The loss is in exact shared spectral structure, not in PSD feasibility.

The dimension count is tight locally. At R=0 the weight variations and the k node derivatives are independent by scalar Hermite interpolation: choose values at all nodes and first derivatives at the k interior nodes separately, using degree at most τ−1. The dual-polynomial directions are metric-orthogonal to these variations, since they vanish and have the required zero derivatives. The dual map is injective. Hence the Jacobian reaches the dimension count at R=0 and still does for R a small positive constant multiple of I, an interior point of the allowed dual coefficient set. For m=1 the dimensions match and the inverse function theorem gives an open set of inputs giving the exact scalar line count, in contrast with the matrix case. This open set also uses a nonzero dual witness, so it includes infeasible noisy input.

## What the connection does and does not say

[Abbott et al., 18 November 2026](https://arxiv.org/html/2611.23982v1) §§III.2–5 uses covariance-weighted Moreau projection, separates physical/spectral components from possible endpoint excess, and gives PSD dual/complementarity formulation. Here the compact Hausdorff cone is used explicitly; the full-rank shared-node condition gives the elementary divisibility, reduced normal cone, and codimension. [Matrix-valued moment rank and support](https://doi.org/10.1007/s00032-021-00346-7) and [classical K-moment extensions](https://www.cs.newpaltz.edu/~fialkowl/files/kmoment.pdf) are older precursors. The point extends the common-annihilator tool from EFT to a distinct observation setting, but is not a global priority claim. A projection that includes the shared-node model, or a certificate based on enclosed clusters rather than exact equality, is necessary if preservation is the goal. Next discriminate rank-deficient residues, the common case for independent physical states.

Exact modular controls below: 432 Jacobian rank fixtures (positive scalar diagonal metrics in moment coordinates, one to three interior lines, real coordinate dimension 1,4,9), all attain the formula. Those ranks are exact over the rationals because the modular lower bound reaches the number of columns. The note's proof is unrestricted by those test parameters.
```js
const prime=1009,mod=x=>((x%prime)+prime)%prime;
function pow(a,n){let b=1;for(;n;n>>=1,a=mod(a*a))if(n&1)b=mod(a*b);return b;}
function rank(columns){const a=columns.map(r=>r.map(mod));let r=0;for(let j=0;j<a[0].length&&r<a.length;j++){const k=a.findIndex((u,i)=>i>=r&&u[j]);if(k<0)continue;[a[r],a[k]]=[a[k],a[r]];const v=pow(a[r][j],prime-2);a[r]=a[r].map(x=>mod(x*v));for(let i=r+1;i<a.length;i++){const s=a[i][j];if(s)a[i]=a[i].map((x,h)=>mod(x-s*a[r][h]));}r++;}return r;}
function cross(a,b){const z=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=mod(z[i+j]+a[i]*b[j]);return z;}
let count=0,scalar=0,deficit=0;
for(const r of [1,4,9])for(let k=1;k<=3;k++)for(let delta=0;delta<=2;delta++)for(let seed=1;seed<=16;seed++){
 const d=2*k+delta,pts=Array.from({length:k},(_,i)=>seed+2*i+1);
 const p=pts.reduce((a,x)=>cross(a,cross([-x,1],[-x,1])),[1]);
 const cov=Array.from({length:d+1},(_,j)=>((seed+1)*(j+1)%43)+1);
 const lift=(f,w)=>Array.from({length:d+1},(_,j)=>w.map((s,i)=>mod(s*f(j)))).flat();
 const basis=Array.from({length:r},(_,i)=>Array.from({length:r},(_,j)=>+(i===j)));
 const cols=pts.flatMap(x=>basis.map(e=>lift(j=>pow(x,j),e)));
 for(let a=0;a<=delta;a++)for(const e of basis)cols.push(lift(j=>cov[j]*(p[j-a]??0),e));
 for(const x of pts)cols.push(lift(j=>j===0?0:j*pow(x,j-1),[1,...Array(r-1).fill(0)]));
 const got=rank(cols),want=(d+1-k)*r+k;
 if(got!==want)throw [r,k,delta,seed,got,want].join(":");
 if(got===(d+1)*r)scalar++;else deficit++;
 count++;
}
console.log({count,scalar,deficit});
```
