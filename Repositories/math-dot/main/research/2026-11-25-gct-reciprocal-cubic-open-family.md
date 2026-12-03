# Constructing symmetric 22-root cubic witnesses, not just certifying one

Follow-up to the [independently replayed L-gct-257 certificate](https://github.com/etocore/math-dot/blob/614969bba64ed0decb8b6875edd0eb50e5a7952b/research/2026-11-25-gct-257-reciprocal-certificate.md), inheriting the seed credited in [merged PR #14650](https://github.com/open-goat/pequalnp-proofs/pull/14650). No claim about the unrestricted real τ conjecture or general circuit lower bounds.

Let M,δ,K be positive even integers, put D0=2M+δ, and set
```
P_{M,δ,K;a,b}(x) =
    (x^(M+δ) − a x^D0)^3 + (a−x^M)^3
    + [b(x^(D0−K) − x^K)]^3.
```
This makes evenness and anti-reciprocity structural: the first two binomials are negatives of each other's reciprocal with reversal length D0, and the third is itself anti-reciprocal. Cubing gives reversal length 3D0.

## Two inequivalent verified families, with explicit coefficient room

Both exponent triples
```
(M,δ,K) = (12800,4,8706) and (12806,4,8710)
```
give **exactly 22 simple real roots** for every (a,b) in the entire closed nondegenerate rectangle
```
31199900 / 200000000000 <= a <= 31200100 / 200000000000
1678861  / 20000000     <= b <= 1679011  / 20000000 .
```
Their exponent patterns are not exponent scalings of one another. For each triple the exact cubic expansion has 12 distinct nonzero terms in alternating sign order for all positive a,b; within the rectangle neither coefficient can be zero. An independent directed-rounding computation encloses the three binomial cubes for **all** coefficients in the rectangle at the six sample points from the earlier note: .99850, .99955, .99967, .99975, .99984, .99995. Signs are + − + − + −. Evenness, anti-reciprocity, continuity, and Descartes establish 22 simple roots as before. This proves an open family around each center (the rectangles have nonempty interiors), not a perturbation estimated only numerically.

The computerized search scanned 297 nearby exponent triples with the center coefficients. Two passed that fixed six-sample test, including the new exponent pattern. Nonpasses only mean this test refused to certify them, not that they have fewer roots. Related classical root-count tools and real τ context are [Koiran](https://arxiv.org/abs/1004.4960) and [Koiran–Portier–Tavenas](https://arxiv.org/abs/1205.1015).

## Infinitely many primitive exponent patterns

Keep the original a=3120/20,000,000, b=1678911/20,000,000, and for each integer q>=10^11 use
```
(M_q,δ_q,K_q)=(12800q+2,4q,8706q).
```
At the six points x_i^(1/q) the polynomial is precisely the original real-exponent formula with M replaced by 12800+2/q. For M in [12800,12801], each of the three binomials has absolute value at most one at x_i (because x_i∈(0,1), positive exponents, 0<a,b<1), and |log x_i|<.002 by (1−x_i)/x_i. Their derivatives in M have magnitudes at most (1+2a)|log x_i|, |log x_i|, and 2b|log x_i|, respectively. Thus |dP/dM| <= 3(2+2a+2b)|log x_i| <.036. The previous exact sign replay gives a lower bound on the smallest absolute P(x_i) of more than 2×10^(−12): its lowest signed margin divided by 10^12 times 20,000,000³ gives >2×10^(−12). The change <.072/q <=7.2×10^(−13) preserves all six signs. The original consecutive exponent gaps are at least 12; in the normalized new exponents all changes are smaller than 12 (each exponent is affine in M with slope between 0 and 6, M changes by 2/q), so their original alternating order is unchanged. It follows that all these even polynomials have exactly 22 simple real roots.

These are not merely monomial reparameterizations. The gcd of all their expanded exponents equals two: it divides gcd(M_q,3δ_q,3K_q), hence gcd(M_q,6q), whose only possibilities are 2 and 6. If 3 divides M_q then q is 2 mod 3, and the nonzero exponent D0+K_q=2M_q+8710q is not divisible by 3. Every exponent is even. After removing the common x² substitution there are genuinely distinct primitive degrees. The construction leaves root count constant as exponent magnitudes grow; it offers no counterexample to any bound polynomial in circuit size.

## Replay

The script constructs and tests the coefficient order, independently evaluates a rational enclosure for each rectangle using monotonic cubing, and checks the two sets of signs. All multiply/divide round outward, not floating point. The continuous large-q estimates are the proof above rather than a finite sample.
```js
const S=10n**16n,Q=20000000n,X=[99850n,99955n,99967n,99975n,99984n,99995n].map(x=>x*(S/100000n));
const mp=([a,b],[c,d])=>[a*c/S,(b*d+S-1n)/S];
const caches=X.map(()=>new Map());
function pow(i,n){if(caches[i].has(n))return caches[i].get(n);let r=[S,S],v=[X[i],X[i]];for(let e=n;e>0;e=Math.floor(e/2)){if(e%2)r=mp(r,v);if(e>1)v=mp(v,v);}caches[i].set(n,r);return r;}
function terms(M,d,K,A,B){
 const L=2*M+d;const t=[[[M+d,Q],[L,-A]],[[0,A],[M,-Q]],[[K,-B],[L-K,B]]],out=new Map();
 for(const f of t)for(const [i,a] of f)for(const [j,b] of f)for(const [k,c] of f)out.set(i+j+k,(out.get(i+j+k)||0n)+a*b*c);
 return [...out].filter(([,b])=>b).sort((a,b)=>a[0]-b[0]);
}
function cert(M,d,K,A=3120n,B=1678911n){const T=terms(M,d,K,A,B);if(T.length!==12||T.some(([e,c],i)=>e%2||i&&c*T[i-1][1]>=0n))return "";
 let result="";for(let i=0;i<X.length;i++){let l=0n,h=0n;for(const [e,c] of T){const [a,b]=pow(i,e);l+=c*(c>0n?a:b);h+=c*(c>0n?b:a);}result+=l>0n?"+":h<0n?"-":"?";}return result;}

function rectangle(M,d,K,amin,amax,bmin,bmax){
 let result="",L=2*M+d,QR=Q*10000n;
 for(let i=0;i<X.length;i++){
   const [p0,p1]=pow(i,M+d),[q0,q1]=pow(i,L),[r0,r1]=pow(i,M),[s0,s1]=pow(i,K),[t0,t1]=pow(i,L-K);
   if(t1>=s0)throw "third sign";
   const left=[QR*p0-amax*q1,amin*S-QR*r1,bmax*(t0-s1)];
   const right=[QR*p1-amin*q0,amax*S-QR*r0,bmin*(t1-s0)];
   const lo=left.reduce((a,b)=>a+b*b*b,0n),hi=right.reduce((a,b)=>a+b*b*b,0n);
   if(lo>hi)throw "enclosure";
   result+=lo>0n?"+":hi<0n?"-":"?";
 }
 return result;
}


const out=[];
for(const [M,K] of [[12800,8706],[12806,8710]]){
 if(cert(M,4,K)!=="+-+-+-")throw "center";
 const signs=rectangleCheck(M,K);
 if(signs!=="+-+-+-")throw signs;
 out.push({M,K,signs});
}
function rectangleCheck(M,K){return rectangle(M,4,K,31199900n,31200100n,16788610000n,16790110000n);}
console.log(out);
```
