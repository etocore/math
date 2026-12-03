# When can normal moments distinguish a third mass?

Exact tree-level normal moments B_j = sum x_i^j W_i, W_i positive semidefinite, 0<x_i<=1. The metric and statements below do not assume any anomalous coefficients are known. Anomalous data can rule out fits that normal data admit. This note does not identify the true support in arbitrary noisy data.

## Exact transverse obstruction

Let L=real span(B0,B1) and Π be orthogonal projection onto L⊥ in the real Hilbert space of Hermitian matrices with the Frobenius norm. For exactly three locations l<u and t distinct from either (t need not be between them), let W_t denote its residue. Then

    ΠB2=(t-l)(t-u) ΠW_t.

Proof: subtract (l+u)B1-lu B0 from B2 term by term; the first two terms vanish. Thus a third residue is invisible to the blind *unconstrained recurrence test* precisely when W_t belongs to L. A small separation from one occupied node hides it linearly; a cluster of three suppresses the signal quadratically. The factor ||ΠW_t|| is independent of mass-gap size and captures the missing information when all channels have nearly proportional residues. This is also a general annihilator identity for any number of off-node atoms, except their transverse contributions can cancel. The formula holds in whitened coordinates as well when applied to all matrices together.

If observed ̂B_j individually differ from a physical two-node model by Frobenius budgets e_j, then the orthogonal residual computed from the three **observed** matrices satisfies

    dist(̂B2,span(̂B0,̂B1)) <= e2 + 2 e1 + e0.

Indeed, use that model's common coefficients 0<s=l+u<=2 and 0<p=lu<=1 in the observed recurrence before taking a norm. A stricter test searches s,p and compares the residual against e2+s e1+p e0. Thus this is a one-sided rejection certificate under noise in all observations, not a declaration of a two-node fit when the residual is small.

## Exact nearest physical normal repair when B0 and B1 are fixed

Assume B0 positive definite (or work on its support when the other data live there), let M=B0^{-1/2}B1B0^{-1/2}, N=B0^{-1/2}B2B0^{-1/2}, and let α<β be the extreme eigenvalues of M with 0<α<β<=1. Measure B2 repair in the whitened Frobenius norm, or replace it with any convex norm on whitened matrices. The physically possible N from a pair form the image s M-p I of the planar convex set

    p>0,  1-s+p>=0,  α²-sα+p<=0,  β²-sβ+p<=0.

Proof: the normal residue formula says l I<=M<=u I. For distinct eigenvalues this is equivalent to the middle sign constraints on q(X)=X²-sX+p; they force two distinct real roots bracketing both eigenvalues. Their positivity follows from p>0 and the upper root being positive. Because l<=α<β<=1, q(1)>=0 forces u<=1, including β=1. The converse follows by substituting admissible roots. The closure replaces p>0 by p>=0 (any included zero-edge point is approached along its fixed u by letting l tend to zero); the same signs still prove distinct roots. The boundary consists of the images of l=0,l=α,u=β,u=1, with corners [s,p]=[β,0],[1,0],[α+β,αβ],[α+1,α]. It collapses to a segment if β=1.

In Frobenius norm minimize ||N-s M+p I||. Since M and I are independent, first try the unique two-variable least-squares projection. If infeasible, project onto each closed polygon edge and take the best result. Over the physical set with p>0 this optimum is only an infimum if the unique closed minimizer has p=0. In operator norm the analogous closed minimization is an SDP: put both PSD inequalities -ηI<=N-sM+pI<=ηI alongside the four scalar constraints. The Frobenius shift is exactly the transverse residual when the unrestricted solution lies in the physical polygon; otherwise positivity/support may reveal an incompatibility the span test missed.

### Physical zero-error-in-the-limit example

Take B0=I, M=diag(1/4,1/2) and N=(3/4)M. These data are physical: each coordinate is a positive two-point measure with common lower node 1/16 and respective upper nodes 11/12 and 11/14, using linear weights to give means 1/4 and 1/2. This gives three finite masses jointly. Independence of M and I forces (s,p)=(3/4,0) for any shared two-node fit. Therefore an exact physical two-node fit is impossible; the error infimum is still zero by taking u=3/4 and l decreasing to zero. Setting all anomalous observations to zero is also physical via paired phases, and preserves this counterexample.

## Sources and scope

[Prony annihilators](https://doi.org/10.1016/j.laa.2015.10.023) and [matrix-valued Hausdorff moments](https://doi.org/10.1016/j.jmva.2014.06.015) are prior art. See [the EFT paired towers](https://arxiv.org/abs/2609.00888) and the preceding common-mass augmented rank note. The explicit polyhedral reduction here is specific to two locations and fixed B0 and B1; do not read it as global priority, a three-mass estimator, or a joint normal/anomalous distance. The next genuinely different question is which anomalous measurements expose the transverse blind spot, or whether the same convex geometry carries to a second problem with a distinct observation algebra.

Exact BigInt checks used 4,096 independent first-moment spans with diagonal PSD residues (one exactly hidden third residue) and 16,320 grid checks of the physical inequalities. These finite checks are controls; the algebra above is the proof.

```js
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n), combine=(V,x,j)=>V[0].map((_,k)=>V.reduce((s,v,i)=>s+v[k]*x[i]**BigInt(j),0n));
const num=(a,b,w)=>{const A=dot(a,a),B=dot(b,b),C=dot(a,b),D=A*B-C*C,P=dot(a,w),Q=dot(b,w);return [D,D*dot(w,w)-B*P*P+2n*C*P*Q-A*Q*Q];};
let count=0,independent=0,seed=947481;
const r=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return BigInt((seed>>>10)%11);};
for(let k=0;k<4096;k++){
 const x=[1n+r(),13n+r(),25n+r()],V=Array.from({length:3},()=>Array.from({length:4},r)),a=combine(V,x,0),b=combine(V,x,1),c=combine(V,x,2);
 const [D,R]=num(a,b,c),[,S]=num(a,b,V[2]),scale=(x[2]-x[0])*(x[2]-x[1]);
 if(D===0n)continue;
 if(R!==scale*scale*S||S<0n)throw "projection";
 if(S>0n)independent++;
 count++;
}
// Check all rational node points on a common grid against all four inequalities.
let bounds=0; const n=16n;
for(let a=1n;a<n;a++)for(let b=a+1n;b<=n;b++)
for(let l=0n;l<n;l++)for(let u=l+1n;u<=n;u++){
 const s=l+u,p=l*u,f=(z)=>z*z-s*z+p;
 if((p>0n&&f(n)>=0n&&f(a)<=0n&&f(b)<=0n)!==(l>0n&&l<=a&&b<=u))throw "bounds";
 bounds++;
}
console.log({count,independent,bounds});
```
