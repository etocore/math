# ProofAtlas family 019: the critical-depth annular root test

## Source and load-bearing mechanism

[The October 6 family 019 manuscript, section 5](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-p-adic-section-conjecture-October-6-2026/build/sections/05-arbitrary-roots.tex) forms characters with slope one using cycles in the skeleton of a Jacobian, building on [Baker–Rabinoff](https://arxiv.org/abs/1308.3864v1), Proposition 6.1 and Corollary 6.6. A character becomes a constant times T(1+h) with uniform h small on a trimmed collar. Pullback along multiplication by m provides a root of the whole character; the log/exp formula handles the factor 1+h when v_p(h)>v_p(m)+1/(p−1). It is important that the root is analytic on the whole inverse image, not merely at one evaluated point or on a selected sheet. The manuscript asserts a local section theorem and specific global consequences, not resolution of the unrestricted global section conjecture. I did not audit the global proof or its valuation-localization dependencies.

The calculation below tests the excluded equality boundary in a finite-coefficient circle model, using the classical [Sekiguchi–Oort–Suwa deformation](https://numdam.org/articles/10.24033/asens.1586/) and repeated p-th powering. It is not a correction to the manuscript's strict inequality or a replacement for its general collar argument over a completed algebraic closure.

## Exact critical-depth criterion

Let K be a finite extension of Q_p with absolute ramification degree p−1 that contains a primitive p-th root ζ_p; p=2 allows the unramified case and ζ_2=−1. Put λ=ζ_p−1, a uniformizer, κ the finite residue field, A=O_K⟨T,T⁻¹⟩ the complete integral restricted Laurent series algebra with residue κ[T,T⁻¹]. Write r>=1, H=λ^p p^(r−1). For c∈A, the unit 1+Hc has an analytic p^r-th root in the circle algebra A[1/λ] **iff**
```
z^p−z = c mod λ
```
has a solution in κ[T,T⁻¹]. The depth of H is exactly r+1/(p−1). The criterion continues to be sufficient for a root of the form 1+λz over more ramified extensions; the necessity proof for arbitrary analytic roots here uses the minimal ramification hypothesis.

Proof: F_1(Z)=((1+λ Z)^p−1)/λ^p has integral coefficients. Its reduction is Z^p−Z because pλ^(1−p)≡−1 mod λ, from expanding (1+λ)^p=1, and all intermediate coefficients reduce to zero. When s>=1, the map after one more p-th power on 1+H_s W, where H_s=λ^p p^(s−1), becomes
```
((1+H_s W)^p−1)/(p H_s) ≡ W mod λ.
```
The first coefficient is one, and the other binomial terms have positive valuation because v_p(H_s)>1/(p−1). Thus F_r(Z)=((1+λ Z)^(p^r)−1)/H has the same reduction Z^p−Z for all r. A solution of the reduced equation lifts by Hensel's lemma since the derivative reduces to −1. Conversely, any root y in the circle algebra has Gauss norm one, by multiplicativity and y^(p^r) of norm one. Its reduction satisfies (ȳ−1)^(p^r)=0 in the reduced Laurent polynomial ring, giving y=1+λz for z∈A. This proves necessity.

## An explicit whole-circle obstruction

Write the residual Laurent polynomial as c̄=Σ c_n T^n, including negative exponents. A nonzero exponent uniquely lies in a chain n p^j with p not dividing n. In an Artin–Schreier image its coefficients along that chain must obey
```
b_{-1}=0;   b_j=b_{j−1}^p−c_{n p^j}.
```
If J is the last residual exponent on the chain, a finitely supported preimage exists iff b_J=0, equivalently Σ_{j=0}^J c_{n p^j}^{p^(J−j)}=0. The constant coefficient separately needs Tr_{κ/F_p}(c_0)=0 because the trace-zero subspace is the image of Frobenius minus identity (kernel F_p and dimensions agree). Conversely these checks construct finite support preimages for all chains and a constant. The test works on each circle separately for a product of sheets. A nonzero nonconstant obstruction remains after any extension of the residue field, in particular after all unramified coefficient extensions. A constant obstruction vanishes after an unramified extension of degree divisible by p.

In Q_2, 1+2^(r+1)T has no root on the entire circle, and 1+2^(r+1)(T²−T) does, though both have the same critical Gauss-valuation depth. Scalar evaluations can miss a whole-circle obstruction: for p=2 take c̄=T+1 in F_2[T,T⁻¹]. The only nonzero F_2 residue value T=1 makes c̄ vanish there, so every Z_2-unit specialization passes, but the Laurent chain of T obstructs an analytic root. Above the threshold c̄=0 and the obstruction disappears.

Exact finite controls: 2,046 normalized binomial coefficients for r<=10 at p=2, and all 20,207 coefficient words of length five across four prime fields checked against the explicit Artin–Schreier image. This is an explicit test for the critical collar model, not a priority claim: the deformation mechanism is classical. Next examine when restrictions or changes of sheet annihilate the obstruction without losing injectivity of the retained information.
```js
let binomial=0,orbits=0;
for(let r=1n;r<=10n;r++){
 const N=2n**r,D=2n**(r+1n);let b=1n;
 for(let j=1n;j<=N;j++){
  b=b*(N-j+1n)/j;const C=b*(-2n)**j;
  if(C%D!==0n||(C/D&1n)!==(j<=2n?1n:0n))throw "normalized binomial";
  binomial++;
 }
}
for(const p of [2,3,5,7]){
 const J=4,mod=x=>((x%p)+p)%p,codings=new Set();
 for(let a=0;a<p**J;a++){
  let x=a,prev=0,key=0,pow=1;
  for(let j=0;j<=J;j++){
   const cur=x%p;x=Math.floor(x/p);
   key+=mod(prev-cur)*pow;pow*=p;prev=cur;
  }
  codings.add(key);
 }
 for(let C=0;C<p**(J+1);C++){
  let x=C,b=0;
  for(let j=0;j<=J;j++){b=mod(b-(x%p));x=Math.floor(x/p);}
  if((b===0)!==codings.has(C))throw "orbit";
  orbits++;
 }
}
console.log({binomial,orbits});
```
