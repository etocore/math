# Nonlinear measurements recover the hidden parameters of a loop

November 25, 2026. Known graph: four hidden vertices in a cycle, with one separately observed pendant leaf each. The 8 edge costs are a_e v²/2 + λ_e v⁴/4 with all a_e,λ_e positive and independently unknown. This is not a claim about unknown topology or global uniqueness.

**Exact result:** the quadratic boundary energy has Jacobian rank 6 for the 8 a's at a_e=1. The quadratic and quartic jets together have rank 16 for all 16 parameters at a_e=1, λ=(1,1,1,1,1,1,1,2), ordering the four pendants then four cyclic edges. Thus the two jets give local joint recovery here, and on an open dense subset of positive parameters by real analyticity. The deliberately uniform λ=1 control has rank only 14. If a is known, the quartic jet alone recovers all eight λ at unit a. At a=λ=1 with the constraint λ=a the two jets also give rank 8 for the eight unknowns.

## Derivation

The linear hidden voltage for boundary x is v=Rx/15 with R circulant first row (7,3,2,3), because its equation is (3I−adj(C4))v=x. Let B be the signed incidence restricted to hidden-vertex potentials: rows −e_i for pendants and e_i−e_(i+1 mod 4) on the cycle. Write D=15 times the full linear drops (x_i−v_i, v_i−v_(i+1)) and P=BRB^T. Differentiate the harmonic equation: varying a_f gives ∂(Δv_e^lin)/∂a_f=−P_ef D_f/225. Quadratic stationarity implies the homogeneous degree-four energy is Σ λ_e(Δv_e^lin)^4/4, since the actual nonlinear minimizer differs from the linear one by O(||x||³) and does not affect the quartic term through the quadratic energy. Hence the following rows are the exact Jacobian of the measured E_2 and E_4 after fixed scaling:
```
quadratic:   (D_f², 0)                        [scale 2·15²]
quartic:     (−4 D_f Σ_e λ_e D_e³ P_ef, 15 D_f⁴) [scale 4·15⁵].
```
Translation invariance leaves 3 variables, so a homogeneous quadratic has at most 6 coefficients. A nonzero 6×6 minor attains this bound; an 8×8 quartic weight minor identifies λ at fixed a. For uniform λ the code checks two independent integer vectors which vanish under all quadratic and quartic rows on the grid (1,y,z,0), y,z=−2,…,2. That grid determines degree≤4 polynomials in y,z and hence the original homogeneous forms. This proves rank at most 14, and block rank gives at least 14. Increasing the last cycle coefficient to 2 makes the displayed 16×16 Jacobian minor invertible. The inverse function theorem applies to the selected 16 scalar jet measurements. Its minor is an analytic function of all positive parameters and is not identically zero, so full rank is open dense. Finite-amplitude noise and global ambiguity are separate.

**Prior:** [Curtis–Morrow](https://epubs.siam.org/doi/10.1137/0402019) already uses products of discrete harmonic gradients for linear coefficient recovery, and [Cârstea–Feizmohammadi–Kian–Krupchyk–Uhlmann](https://arxiv.org/abs/2103.05917) uses higher-order harmonic-products for continuum nonlinear Calderón. The result here is the exact small-loop joint rank certificate and its symmetry failure, not a claim that higher-order linearization is new.

## Exact replay

The following returns three nonzero residues mod the prime 1,000,003, certifying the integer minors, and checks both uniform null vectors as exact integers. Run as the body of a function (or wrap in an IIFE).
```javascript
const p=1000003n,mod=a=>(a%p+p)%p;
const inv=a=>{let v=1n,k=p-2n;for(;k;k>>=1n,a=mod(a*a))if(k&1n)v=mod(v*a);return v;};
function det(A){
 A=A.map(v=>v.map(mod)); let d=1n;
 for(let i=0;i<A.length;i++){
  let k=A.findIndex((r,j)=>j>=i&&r[i]!==0n);if(k<0)return 0n;
  if(k!==i){[A[i],A[k]]=[A[k],A[i]];d=-d;}
  const a=A[i][i],b=inv(a);d=mod(d*a);
  for(let j=i+1;j<A.length;j++){let m=mod(A[j][i]*b);A[j]=A[j].map((z,l)=>mod(z-m*A[i][l]));}
 }return mod(d);
}
const R=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>[7n,3n,2n,3n][(j-i+4)%4]));
const B=Array.from({length:8},(_,i)=>Array.from({length:4},(_,j)=>i<4?(j===i?-1n:0n):(j===i-4?1n:j===(i-3)%4?-1n:0n)));
const P=B.map(u=>B.map(v=>u.reduce((s,a,i)=>s+a*R[i].reduce((t,b,j)=>t+b*v[j],0n),0n)));
let Q=[],W=[],A=[],U=[];
for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++){
 const x=[1n,BigInt(y),BigInt(z),0n],v=R.map(r=>r.reduce((s,a,i)=>s+a*x[i],0n));
 const d=B.map((r,e)=>r.reduce((s,b,i)=>s+b*v[i],e<4?15n*x[e]:0n));
 const q=d.map(v=>v*v),w=d.map(v=>v**4n),g=w.map(v=>15n*v);
 const m=extra=>d.map((df,f)=>-4n*df*d.reduce((s,de,e)=>s+de**3n*P[e][f]*(extra&&e===7?2n:1n),0n));
 Q.push(q);W.push(w);A.push(q.concat(Array(8).fill(0n)),m(true).concat(g));U.push(q.concat(Array(8).fill(0n)),m(false).concat(g));
}
const qid=[0,1,2,5,6,10], jid=[0,1,2,3,4,5,7,9,10,11,12,13,15,17,20,21];
const residues=[det(qid.map(i=>Q[i].slice(0,6))),det(W.slice(0,8)),det(jid.map(i=>A[i]))];
if(residues.join()!=="975703,51803,487447")throw Error('determinant');
for(const w of [[2,2,-2,-2,-8,0,8,0,7,7,-7,-7,-16,0,16,0],[-2,2,2,-2,0,-8,0,8,-7,7,7,-7,0,-16,0,16]])
 if(U.some(r=>r.reduce((s,a,j)=>s+a*BigInt(w[j]),0n)!==0n))throw Error('kernel');
return residues.map(String);
```
