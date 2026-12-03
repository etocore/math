# Minimum cover degree and descent cost for simultaneous critical roots

Circle model from the preceding family 019 note: K is a finite extension of Q_p of absolute ramification degree p−1 containing ζ_p, λ=ζ_p−1, and A=O_K⟨T,T⁻¹⟩. Integral special fiber R=κ[T,T⁻¹]. Consider finitely many units u_i=1+λ^p p^(r_i−1)c_i with r_i>=1. Let d be the dimension over F_p of the classes of the c̄_i in R/(F−1)R, where F is Frobenius. Each class is explicit via the constant trace and reductions along distinct exponent orbits n p^j.

**Result.** The minimum rank of a nonempty finite étale A-algebra on whose generic fiber all u_i have p^(r_i)-th roots is p^d. There is a connected elementary abelian cover of this rank, with group (Z/p)^d. If one insists on normalized invariant trace to descend arbitrary integral data, its sharp worst-case loss is d base-p digits (under v_p(p)=1). A nonconstant obstruction is not removed by any monomial change T=a S^m, even when p divides m.

## Why the minimum rank is p^d

In the Laurent ring, an Artin–Schreier equation solvable in κ(T) is already solvable in R: a finite pole away from 0 or infinity would be multiplied by p in z^p−z and cannot occur. Thus the d independent classes stay independent over κ(T). Adjoining roots for a basis produces a field of degree p^d. For clarity, the finite splitting extension embeds its Galois group in F_p^d by the translations of the roots; a proper subgroup would admit a nonzero F_p-linear functional vanishing on it, so that linear combination of roots would already lie in κ(T), contrary to independence.

If B is any finite étale A-algebra and y∈B[1/λ] is a requisite root, then y is integral in B: a representation y=λ^(−n)b with n>0 and b not divisible by λ would give b^(p^r)=0 mod λ, impossible since B/λ is reduced (finite étale over R). The same reduction gives (ȳ−1)^(p^r)=0, so y=1+λz. The preceding critical polynomial criterion now applies inside B and forces z̄^p−z̄=c̄_i. Each field of the generic special fiber therefore contains the p^d extension. Its degree, and the rank of B as a sum of such degrees, is a multiple of p^d.

To attain it, for each basis c̄_i select its original u_i. Write H=λ^p and define G_r(W)=((1+H W)^(p^(r−1))−1)/(H p^(r−1)). This reduces to W mod λ, by repeated deep p-th powering. Hensel gives c_i'∈A with G_{r_i}(c_i')=c_i exactly. Adjoin z_i with F_1(z_i)=c_i', where F_1(Z)=((1+λ Z)^p−1)/H. This is a monic degree-p equation with unit derivative on the quotient (mod λ it is −1, and finite free A-modules are complete). Thus each step is finite étale. The reductions of the resulting joint algebra embed in the p^d field and are a domain, since they are finite free over R and generic fiber is that field. So the algebra is connected: any idempotent reducing to 0 or 1 must itself equal that constant by λ-adic separation. Its generic fiber contains roots 1+λ z_i. Every dependent residual class then becomes an Artin–Schreier image; lift its root by Hensel applied to its normalized critical polynomial, with derivative −1 mod λ. No further degree increase. Multiplying the single roots 1+λ z_i independently by ζ_p gives the group actions, already on the integral algebra since z_i is sent to ζ_p z_i+1.

## Monomial restriction and descent are distinct

In the nonconstant quotient choose the unique reduced exponents n≠0 not divisible by p by replacing a_n T^(n p^j) with a_n^(p^(−j)) T^n. For T=a S^m in the residue ring with a≠0, m positive and m=p^s b, such a reduced term maps to coefficient (a_n a^n)^(p^(−s)) at exponent b n. Those exponents stay distinct, coefficients stay nonzero, and no nonconstant obstruction is lost. Extension of the perfect residue coefficient field likewise preserves them. The additive cover above does kill the chosen classes, but preserves the original input ring by injection.

The characteristic-zero invariant retraction over the generic fiber is uniquely the normalized trace Trace/p^d: averaging is the identity on invariant elements and any invariant linear retraction factors through it. Trace is integral. Exact loss of d digits is witnessed by z_1^(p−1)⋯z_d^(p−1). On the residual Galois fiber the trace of this product factors into the p-translation sums; each equals −1 by the standard sums of powers in F_p. Hence its integral trace is a unit (reduces to (−1)^d). A coordinate projection in a finite free basis can be integral, but it is not the invariant averaging operation.

## Prior work and boundary

[Family 019 §3](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-p-adic-section-conjecture-October-6-2026/build/sections/03-patching.tex) needs simultaneous boundary triviality on entire inverse collars to glue full covers. Its geometric problem includes the coordinate and descent to proper curves; this circle result treats only near-one units and does not replace the manuscript's cover, improve its global degree, or imply a section conjecture. [Sekiguchi–Oort–Suwa, 1989, Chapter I](https://www.numdam.org/item/10.24033/asens.1586.pdf) is the classical Kummer–Artin–Schreier mechanism; [Ebadi 2611.16254](https://arxiv.org/abs/2611.16254) is recent distinct use of reduced pole order in determining pullback conductors. No priority claim. A useful independent discriminator is which generally non-invariant descent maps can preserve the computation's intended quantity without the trace's precision loss.

Exact replay below verifies 2,560 reduced monomial pullbacks, 208 trace sums, 448 p=2 critical lifts in degree-two finite rings, and 1,080 elementary joint-rank comparisons. They are controls for the algebra, not a substitute for the proofs.
```js
let pullbacks=0,trace=0,lifts=0,s=455771;const rng=()=>s=(Math.imul(s,1664525)+1013904223)>>>0;
for(const p of [2,3,5,7,11]) {
 const mod=x=>((x%p)+p)%p;
 function canonical(terms){const a=new Map();for(let [n,v] of terms){if(n===0)continue;while(n%p===0)n/=p;a.set(n,mod((a.get(n)||0)+v));}return [...a].filter(([,v])=>v).sort(([x],[y])=>x-y);}
 for(let z=0;z<512;z++){
   const terms=Array.from({length:12},()=>[((rng()>>>8)%101)-50,(rng()>>>11)%p]);
   const m=1+(rng()>>>15)%32,a0=1+(rng()>>>12)%(p-1);
   const inv=a=>{for(let b=1;b<p;b++)if(a*b%p===1)return b;throw "inv";};
   const pow=(a,n)=>{if(n<0){a=inv(a);n=-n;}let power=1;while(n-- >0)power=mod(power*a);return power;};
   const before=canonical(terms),after=canonical(terms.map(([n,v])=>[n*m,mod(pow(a0,n)*v)]));
   let d=m;while(d%p===0)d/=p;
   if(JSON.stringify(after)!==JSON.stringify(before.map(([n,v])=>[n*d,mod(pow(a0,n)*v)])))throw "pullback";
   pullbacks++;
 }
 for(let j=0;j<p;j++)for(let z=0;z<p;z++){
  let n=0n;for(let i=0;i<p;i++)n+=BigInt(z+i)**BigInt(j);
  if(n%BigInt(p)!==BigInt(j===p-1?p-1:0))throw "trace";
  trace++;
 }
}
for(let r=1n;r<=7n;r++)for(let c=0n;c<64n;c++){
 const M=2n**(r+9n),mod=x=>((x%M)+M)%M;
 const mul=([a,b],[d,e])=>[mod(a*d+b*e*c),mod(a*e+b*d+b*e)];
 let y=[1n,-2n];for(let j=0n;j<r;j++)y=mul(y,y);
 let h=1n+4n*c;for(let j=1n;j<r;j++)h=mod(h*h);
 if(y[0]!==h||y[1]!==0n)throw "degree two lift";
 lifts++;
}
let joint=0,seed2=374822;const rng2=()=>seed2=(Math.imul(seed2,1664525)+1013904223)>>>0;
for(const p of [2,3,5])for(let d=1;d<=3;d++)for(let fixture=0;fixture<120;fixture++){
 const v=Array.from({length:4},()=>Array.from({length:d},()=>(rng2()>>>13)%p));
 const enumer=(n,k)=>Array.from({length:n},(_,a)=>Array.from({length:k},()=>{const u=a%p;a=Math.floor(a/p);return u;}));
 const img=new Set(enumer(p**4,4).map(a=>Array.from({length:d},(_,j)=>a.reduce((s,b,i)=>s+b*v[i][j],0)%p).join()));
 const dual=new Set(enumer(p**d,d).map(b=>v.map(a=>a.reduce((s,y,j)=>s+y*b[j],0)%p).join()));
 if(img.size!==dual.size)throw "dual lift dimension";
 joint++;
}
console.log({pullbacks,trace,lifts,joint});
```
