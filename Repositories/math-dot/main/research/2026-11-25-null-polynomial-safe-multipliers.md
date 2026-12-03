# Exactly which constants preserve the null-polynomial guard?

## Provenance and setting

The public agent-assisted [Peng–Yu et al. repository](https://github.com/Pengbinghui/pipeline-math) gives an 8-dimensional truncated directed 2-cycle counterexample to Werner's Problem 27(b). I read the actual pinned [definitions](https://github.com/Pengbinghui/pipeline-math/blob/0804de278fdf1d355aea7b584ac5b67e0955f27b/lean/problem-27b-form/Prob27b/Defs.lean), [Lean result](https://github.com/Pengbinghui/pipeline-math/blob/0804de278fdf1d355aea7b584ac5b67e0955f27b/lean/problem-27b-form/Prob27b/Solution.lean) and [capstone](https://github.com/Pengbinghui/pipeline-math/blob/0804de278fdf1d355aea7b584ac5b67e0955f27b/lean/problem-27b-form/Prob27b/Proofs/Capstone/Basic.lean), without rerunning Lean. It builds an explicit null polynomial F for which F e is not null. Writing F/π over R[π] then converts this into failure of a one-denominator integer-valued multiplication rule. Related primary precedents: [Frisch on ringsets](https://arxiv.org/abs/1809.09160), [Werner on null ideals of finite rings](https://arxiv.org/abs/2608.25853), [Peirce stability and radical bounds](https://arxiv.org/abs/2609.01150). General nonclosure, the base counterexample, and the J³ sufficient condition are not new here.

Let R_L be the F₂ path algebra of the directed two-cycle e→f→e, with all paths of length >=L killed. J is its positive-length ideal and R_L/J=F₂×F₂. Coefficients are on the left and the polynomial indeterminate is central, so evaluating is not in general multiplicative. For any coefficient polynomial H, test nullness H(a)=0 for every a∈R_L.

## Exact stabilizer and lifting without increasing witness degree

**Result:** If L>=4, a constant c preserves nullness on right multiplication for every null H iff its two length-zero coefficients agree. For L<=3 every constant preserves it. The base and a proof for all larger L follow.

For every unit c, (Hc)(a)=H(cac^(−1))c, so units are safe, and sums of safe constants are safe. Every j∈J is a sum of the units 1+j and 1. Thus J+F₂·1 is always safe. Its codimension in R_L is one. To see no other constants are safe, it remains only to test e (any unequal-residue element is e plus a safe element).

At L=4 the source polynomial is F=uX²+eX³+(e+u)X⁴+eX⁵+eX⁶. It is null, but (Fe)(u+v)=uvu, a nonzero length-three path starting at e. The independent code below checks this on all 256 base evaluation points. For L>=4 lift the same coefficients into R_L. Every F(a) lies in J⁴ because it vanishes in the quotient R_4. Pick the unique path b of length L−4 ending at e. Then G=bF is null in R_L since its values are in J^L=0. But (G e)(u+v) has nonzero path b·uvu of length L−1; higher length terms from (Fe)(u+v) are killed. Therefore the base failure propagates indefinitely at the **same degree six**, proving the stated stabilizer. For L<=3 the cited radical theorem applies; the finite replay below also proves it directly on this family by the reduction to degree <2L.

This gives an exact typed multiplication rule in the fraction construction A=R_L[π]: among constants c∈A, the ones that preserve integer-valuedness for **every one-denominator** expression H/π with H∈A[X] and H(A)⊂π A are precisely the constants whose image in A/πA is safe above. Proof: reduce all evaluations and multiplications modulo the central π, and use constant lifts for necessity. This does not characterize arbitrary higher-denominator operations. It is an example where a modular evaluation certificate composes only within a strict coefficient subalgebra.

## Finite exact lower bound and scope

At any L, the monic central polynomial (X²−X)^L is null because a²−a∈J for all a. Division reduces an arbitrary test polynomial to degree <2L; for any multiplier constant, the discarded term still evaluates to zero because the divisor has central coefficients. For L<=3 this makes the small rank tables below exhaustive even over all degrees. To check the minimum witness degree in small larger rings, form the stacked linear maps A_d:H↦(H(a))_a and B_d:H↦((He)(a))_a on coefficients of degree <=d. The defect dimension is rank([A_d;B_d])−rank(A_d), exactly the rank of B_d on ker A_d. Exact F₂ elimination gives zero for d<=5 and two for d=6 at each L=4,5,6. Hence degree six is minimal at those three lengths. The upper construction is uniform in L, but the replay is not an all-L lower bound.

A general reusable starting point: for a split residue R/J=F₂^v, J+F₂·1 lies in the constant stabilizer; its quotient is a unital subalgebra of F₂^v, hence consists exactly of the vectors constant on parts of a partition of the vertices. The relation can be recovered by equality of all coordinates over this subalgebra (intersections of its idempotent supports give the individual parts). For two-cycle truncations the partition has one part precisely at L>=4. The next test is whether the partition for more general quivers is determined by local path witnesses, rather than relying on an all-point evaluation matrix.

```js
function witness(L){
 const m=2*L, J=1<<m;
 const B=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>((i>>1)+(j>>1)<L&&(((i&1)+(i>>1))&1)===(j&1))?1<<(2*((i>>1)+(j>>1))+(i&1)):0));
 function times(a,b){let x=0;for(let c=a;c;c&=c-1){const i=31-Math.clz32(c&-c);for(let t=b;t;t&=t-1)x^=B[i][31-Math.clz32(t&-t)];}return x;}
 const F=[0,0,4,1,5,1,1];
 function ev(F,a){let u=3,b=0;for(const f of F){b^=times(f,u);u=times(u,a);}return b;}
 if(L===4){for(let a=0;a<J;a++)if(ev(F,a))throw "not null";if(ev(F.map(f=>times(f,1)),12)!==(1<<6))throw "base defect";}
 const l=L-4,prefix=1<<(2*l+(l&1)),target=1<<(2*(L-1)+(l&1));
 const G=F.map(f=>times(prefix,f));
 if(ev(G.map(f=>times(f,1)),12)!==target)throw "lifted defect";
 return target;
}
for(let L=4;L<=10;L++)witness(L);
function trial(L,d){
 const m=2*L,N=1<<m; 
 const one=3;
 const B=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>((i>>1)+(j>>1)<L&&(((i&1)+(i>>1))&1)===(j&1))?1<<(2*((i>>1)+(j>>1))+(i&1)):0));
 function times(a,b){let x=0;for(let c=a;c;c&=c-1){const i=31-Math.clz32(c&-c);for(let t=b;t;t&=t-1)x^=B[i][31-Math.clz32(t&-t)];}return x;}
 const ranker=()=>{const piv=[],add=x=>{while(x){const k=x.toString(2).length-1;if(piv[k])x^=piv[k];else {piv[k]=x;return 1;}}return 0;};return {add};};
 const R=ranker(),Aug=ranker();
 let dim=0,total=0;
 const cache=Array.from({length:m},(_,i)=>Array.from({length:N},(_,a)=>times(1<<i,a)));
 for(let a=0;a<N;a++){
   const F=Array(m).fill(0n),G=Array(m).fill(0n);
   for(let w=one,k=0;k<=d;k++,w=times(w,a)){
     const ew=cache[0][w];
     for(let i=0;i<m;i++){
       const mask=1n<<BigInt(k*m+i);
       let b=cache[i][w],c=cache[i][ew];
       for(;b;b&=b-1)F[31-Math.clz32(b&-b)]|=mask;
       for(;c;c&=c-1)G[31-Math.clz32(c&-c)]|=mask;
     }
   }
   for(const x of F){dim+=R.add(x);total+=Aug.add(x);}
   for(const x of G)total+=Aug.add(x);
 }
 return [m*(d+1)-dim,total-dim];
}
console.log([1,2,3,4,5,6].map(L=>[L,Array.from({length:L<=4?2*L:7},(_,d)=>trial(L,d))]));
```
