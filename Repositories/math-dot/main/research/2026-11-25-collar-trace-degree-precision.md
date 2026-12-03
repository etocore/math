# Exact precision cost of invariant descent on a critical cover

Use the preceding family 019 circle construction. A is the integral circle algebra, λ=ζ_p−1; the cover B is finite free with tensor monomial basis z^α, 0<=α_i<p for i=1,...,d. Write y_i=1+λ z_i and y_i^p=q_i∈A^×. Independent cyclic generators multiply the y_i by ζ_p; denote normalized invariant averaging over coordinate subset S by E_S. Precision here is measured in λ-adic digits (divide by p−1 for base-p valuation units).

## Degree-local loss, including partial descent

Expanding each z_i=(y_i−1)/λ in character eigenvectors gives
```
E_S(z^α) = (−1/λ)^(Σ_{i∈S} α_i) ∏_{i∉S} z_i^α_i.
```
Only the constant character on each averaged factor survives, since α_i<p. Hence the sharp worst-case loss on an allowed monomial support is L=max_α Σ_{i∈S} α_i. Equivalently, independent input coefficients known to varying λ-adic precision N_α yield guaranteed output precision min_α (N_α−Σ_{i∈S} α_i), sharp by perturbing a monomial attaining the minimum. Advancing N for irrelevant coordinates is unnecessary. An unrestricted bound loses |S|(p−1) digits; a sparse total eliminated degree q loses at most q, even across a huge cover. This is a worst-case independent-uncertainty statement; structured cancellations can give better exact instance behavior.

On the full integral B, however, there is no A-linear invariant retraction even to A/(λ^N) for any N>=1. A single translation satisfies σ(z_i)−z_i=1+λ z_i. Invariance and preservation of scalars would give 0=1+λ D(z_i) mod λ^N, impossible after reduction mod λ. Thus the precision loss cannot be uniformly removed by swapping in another integral invariant linear decoder. A non-invariant decoder can read a basis coordinate.

## Exact lossless lattice for every order of partial elimination

In the i-th factor use the integral triangular basis k_a=y_i z_i^a=z_i^a+λ z_i^(a+1) for 0<=a<p−1, and k_{p−1}=z_i^(p−1). Then E_i(k_a)=0 below p−1, and E_i(k_{p−1})=(−1/λ)^(p−1). In the tensor basis, for any subset S the output is integral exactly if the coefficients whose index is p−1 on every element of S are divisible by λ^((p−1)|S|). No cross-coefficient cancellation is missing because these terms have distinct complementary basis indices. Therefore lossless descent for **every** subset is exactly the lattice with one diagonal factor λ^((p−1)n(α)) per tensor basis vector, where n(α) counts occurrences of the top index p−1. The multiplicity at exponent (p−1)j is binomial(d,j)(p−1)^(d−j); the determinant exponent is (p−1)d p^(d−1) for d>=1. This is an explicit module index/diagonalization over A, not an assumption that A is a DVR beyond the coefficient valuation.

The full lossless lattice is not usually a ring. For odd p in one factor both y and y z^(p−2) have zero average; their product has average q/λ^(p−2), which is not integral. If one needs multiplication as well as elimination, the eigenbasis order C=A[y_1,...,y_d] is stable and all its partial averages are integral. It is maximal among orders containing C that have integral full normalized average: the trace pairing (f,g)↦E_all(fg) is perfect on C because an eigenbasis monomial pairs with its complementary exponents with a unit ∏q_i, and other entries are zero. If a larger order had integral average on every element, every element would pair integrally against C, placing it in the trace dual C itself. This does not assert uniqueness among orders not containing C.

## Overlap, replay, and next question

The tools are classical character orthogonality and finite étale trace, with a critical Kummer–Artin–Schreier model from [Sekiguchi–Oort–Suwa](https://numdam.org/articles/10.24033/asens.1586/). [Family 019 §5](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-p-adic-section-conjecture-October-6-2026/build/sections/05-arbitrary-roots.tex) uses all-sheet root extraction and collar precision but does not supply the input-dependent trace guard above. [Fast norms in smooth-degree fields](https://doi.org/10.1007/s40993-022-00402-0) is related in exploiting changed cyclotomic bases, but addresses a different computational problem. Formula above is a concrete descent lattice for this model, not a new theorem about global curve gluing or a proved speedup on the exact-counting project. A fair transfer test would identify actual invariant averaging and sparse eliminated degrees in a native counting artifact before claiming gains.

Exact replay tests 28 symbolic single-variable character controls (including the odd-prime product), and enumerates 3,730 tensor indices in small cases to match the multiplicities and determinant exponent.
```js
let replay=0,sharp=0;const mod=(x,m)=>((x%m)+m)%m;
function choose(n,k){let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c;}
for(const p of [2,3,5,7,11])for(let a=0;a<p;a++){
 const N=17n,buf=Array(p).fill(0n);
 // scaled numerator (y-1)^a in the eigenbasis, with y^p=17
 for(let j=0;j<=a;j++)buf[j%p]+=choose(a,j)*((-1n)**BigInt(a-j))*N**BigInt(Math.floor(j/p));
 if(buf[0]!==(-1n)**BigInt(a))throw "degree";
 if(a<p-1){
   const b=[0n,...buf.slice(0,-1)];b[0]=N*buf[p-1];
   if(b[0]!==0n)throw "trace-kernel";
   const second=[N*b[p-1],...b.slice(0,-1)];
   if(a===p-2&&second[0]!==N)throw "subring obstruction";
 }
 replay++;
}
for(const p of [2,3,5,7])for(let d=1;d<=4;d++){
 const count=Array(d+1).fill(0);
 for(let key=0;key<p**d;key++){
  let n=key,k=0;for(let j=0;j<d;j++){if(n%p===p-1)k++;n=Math.floor(n/p);}
  count[k]++;
 }
 for(let k=0;k<=d;k++)if(BigInt(count[k])!==choose(d,k)*BigInt(p-1)**BigInt(d-k))throw "multiplicities";
 if(count.reduce((v,k,j)=>v+k*j,0)!==d*p**(d-1))throw "index";
 sharp+=p**d;
}
console.log({replay,sharp});
```
