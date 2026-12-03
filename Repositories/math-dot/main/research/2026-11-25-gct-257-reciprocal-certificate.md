# L-gct-257: exactly 22 real roots, certified with half the sign samples

Source: [merged PR #14650](https://github.com/open-goat/pequalnp-proofs/pull/14650), [pinned Lean proof](https://github.com/open-goat/pequalnp-proofs/blob/4a78df77d3f7b2f10900dc4153d71242f71b9190/lean/PEqualNP/Outside/L_gct_257.lean). It independently credits the three-binomial seed to PR #14351 and interval verification to L-gct-261. The merged statement refutes the proposed at-most-19 bound for three signed cubes of binomials, exhibiting at least 22 real roots. I did not rerun Lean. Below is an independent exact BigInt replay, a smaller sign certificate and an exact count of this specific witness.

## Symmetry and root count

Let F be the source polynomial multiplied by 20,000,000³, the positive common denominator of the three cubes. The script expands all three cubics to verify the signed coefficients. There are 12 nonzero terms, with alternating signs in exponent order, all exponents even, degree D=76,812. In addition to the evenness used in the merged proof, its coefficient list satisfies
```
coefficient(D−j) = −coefficient(j).
```
Hence F(x)=−x^D F(1/x) for nonzero x, and F(1)=0. The six sample values
```
0.99850, 0.99955, 0.99967, 0.99975, 0.99984, 0.99995
```
have certified signs + − + − + −. Continuity gives five distinct roots in (0,1) and reciprocal symmetry gives five in (1,∞). Together with 1 this makes 11 distinct positive roots. Descartes' rule of signs allows at most 11 positive roots counted with multiplicity, so these are all simple and exhaustive. Evenness gives 11 simple negative roots, and the constant term is nonzero. Therefore there are **exactly 22 real roots**, no others.

More generally, for an even real anti-reciprocal polynomial with 2t nonzero alternating coefficients, t sign samples in (0,1) witnessing t−1 crossings suffice to certify saturation of the 4t−2 simple nonzero real-root bound. Symmetry doubles the information from each crossing before applying the sparse bound. Not every structured expression has this symmetry, and no universal root bound for sums of cubes follows.

## Exact arithmetic, not a floating point check

All six signs follow at scale 10^12 rather than the source's 10^85, using nonnegative interval powers, exact integer floor for lower products and exact ceiling for upper products. Five decimal places suffice for the sample locations, and the code never evaluates unrestricted enormous numerator powers. For the rounded six points and this particular routine, a 10^11 trial left the first sign unresolved; do not treat 10^12 as optimal across other routines or sample points. The proof uses six signs instead of 12, not a measured wall-clock or Lean speedup.

See [Koiran, Shallow Circuits with High-Powered Inputs](https://arxiv.org/abs/1004.4960) and [Koiran–Portier–Tavenas](https://arxiv.org/abs/1205.1015) for the broader real τ context and prior sparsity tools. This certifies a property of one witness, not P vs NP, the real τ conjecture, or priority. The next useful test is whether enforcing the reciprocal symmetry at construction time produces a genuinely larger family of extremal examples rather than a tighter verifier for one seed.

```js
const positive=[["30371328000",0],["3744000000000000000",25600],["14197251584851116093",34310],["8000000000000000000000",38412],["4732417194950372031",50694],["584064000000000",64012]];
const negative=[["584064000000000",12800],["4732417194950372031",26118],["8000000000000000000000",38400],["14197251584851116093",42502],["3744000000000000000",51212],["30371328000",76812]];
const coeff=[...positive.map(([c,e])=>[e,BigInt(c)]),...negative.map(([c,e])=>[e,-BigInt(c)])].sort((a,b)=>a[0]-b[0]);
const deg=coeff.at(-1)[0];
if(coeff.length!==12||coeff.some(([e,c],i)=>e%2||!c||(i&&c*coeff[i-1][1]>=0n)||!coeff.some(([f,d])=>f===deg-e&&d===-c)))throw "symmetry";
const seed=[[[12804,20000000n],[25604,-3120n]],[[0,3120n],[12800,-20000000n]],[[8706,-1678911n],[16898,1678911n]]];
const E=new Map();
for(const f of seed)for(const [i,a] of f)for(const [j,b] of f)for(const [k,c] of f){
 const n=i+j+k;E.set(n,(E.get(n)||0n)+a*b*c);
}
const expanded=[...E].filter(([,v])=>v).sort((a,b)=>a[0]-b[0]);
if(expanded.length!==coeff.length||expanded.some(([e,c],i)=>coeff[i][0]!==e||coeff[i][1]!==c))throw "cube expansion";
const S=10n**12n;
function m([a,b],[c,d]){return [a*c/S,(b*d+S-1n)/S];}
function pow(x,n){let w=[x,x],v=[S,S];while(n){if(n%2)v=m(v,w);n=Math.floor(n/2);if(n)w=m(w,w);}return v;}
const xs=[99850n,99955n,99967n,99975n,99984n,99995n];
if(xs.some((x,i)=>x<=0n||x>=100000n||(i&&x<=xs[i-1])))throw "samples";
const bound=xs.map((y,i)=>{
 const x=y*(S/100000n);let l=0n,h=0n;
 for(const [e,c] of coeff){const [a,b]=pow(x,e);l+=c*(c>0n?a:b);h+=c*(c>0n?b:a);}
 const signedMargin=i%2===0?l:-h;
 if(signedMargin<=0n)throw "sign";
 return signedMargin.toString();
});
console.log({degree:deg,signedLowerMargins:bound});
```
