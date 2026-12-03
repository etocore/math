# How much phase coherence exposes a normally invisible third mass?

Exact tree-level source-kernel moments. There are two orthogonal active directions. The first sees masses at dimensionless locations l<t with positive normal weights w,v, the second sees a single location u>t with positive weight; 0<l<t<u<=1. Residues are diagonal in this basis. At each first-channel location the aggregate complex phase averages z_l,z_t can be any point of the unit disk (split into two actual phases with positive weights). There is no bound on the number of states at a mass. The two-channel observations are B0,B1,B2,A1,A2.

## Sharp statement

Put a=sqrt(l), b=sqrt(t), c=sqrt(u). The normal observations **always** have a unique common two-location fit {r,u}, where
```
r = [w(u-l)l+v(u-t)t]/[w(u-l)+v(u-t)]  in (l,t).
```
The joint normal-and-anomalous observations have a common two-location fit if and only if
```
|(u-l)b z_t - (u-t)a z_l| <= c(t-l).
```
For equal phase purity |z_l|=|z_t|=η, every relative phase is compatible precisely for η≤c(b-a)/(u-ab); some relative phase is compatible precisely for η≤c(a+b)/(u+ab). Thus above the latter threshold, which is strictly below 1, the third mass is forced relative to every common two-mass model regardless of relative phase. At intermediate purity the relative phase matters. The thresholds do not depend on the two normal weights.

## Proof

Any common pair's monic annihilator q must vanish at u because of the second direction, and must satisfy w q(l)+v q(t)=0 in the first. This yields {r,u}. A one-location solution fails already in the first direction. First-channel B0 and B1 determine the two reconstructed weights. They are positive: r is a weighted mean of l,t with a higher multiplier on l, so r < (wl+vt)/(w+v) < u.

Write A1=wa z_l+vb z_t and A2=wla z_l+vtb z_t for the first channel. The reconstructed anomalous residue at r is (u A1-A2)/(u-r); its norm is at most sqrt(r) times the reconstructed normal weight, by the triangle inequality and concavity of sqrt applied with weights w(u-l),v(u-t). There is no obstruction at r. The second direction has no obstruction either, because its original node u is kept.

The ratio of anomalous to normal residues at u in the first direction is
```
[ v(t-r)b z_t - w(r-l)a z_l ]/[v(t-r)-w(r-l)]
= [(u-l)b z_t - (u-t)a z_l]/(t-l).
```
The denominator on the left is strictly positive; the equality uses w(u-l)(r-l)=v(u-t)(t-r). The residue is physical exactly when the ratio is at most c in modulus. Sufficiency is constructive: at each reconstructed direction and node split the aggregate into up to two actual phases. No off-diagonal entries are needed and none can save a failed diagonal bound.

For equal purity the extremal norms occur at equal or opposite phases. The corresponding unscaled magnitudes after division by t-l are η(u+ab)/(a+b) and η(u-ab)/(b-a). Strictness of the best-case threshold follows from u+ab-c(a+b)=(c-a)(c-b)>0. This also gives a quantitative one-sided witness: keeping the normal observations exact, an observed strict excess g=|A2-r A1|-c(B1-r B0) cannot be repaired by perturbing A1,A2 by budgets e1,e2 with r e1+e2<g. This is a lower bound, not necessarily the joint distance.

Example a=1/4,b=1/2,c=3/4 gives all-phase threshold 3/7 and best-phase threshold 9/11; coherent equal phases and purity 9/11 are exactly attainable by a two-location fit, while coherent purity 1 is not. Absolute robustness still decreases with the normal weight of the reconstructed node. The result does not address noisy normal data or overlapping flavor residues.

## Prior work and replay

Bases: [the EFT paired towers](https://arxiv.org/abs/2609.00888), [classical complex moment flat extension](https://cs.newpaltz.edu/~fialkowl/files/tcmp2.pdf), [matrix-valued analogue](https://doi.org/10.1007/s00032-021-00346-7) and the project's earlier one-active-flavor coherent-support residual. The pure endpoint already has a scalar exact support argument in that earlier work. The added result here is the sharp decoherence/phase boundary when normal data admit a second common support, including constructive compatibility. No priority claim. [Abbott et al., November 18](https://arxiv.org/abs/2611.23982) independently uses cone projection for noisy matrix-valued lattice-correlator moments; its broader causal cone is a useful transfer target but does not encode this restricted two-location count.

Exact replay: 16,128 rational phase/weight fixtures, 9,408 feasible and 6,720 rejected. Explores 0 and 1 coherence, both sharp thresholds, and three rational relative phases, not a substitute for proof.
```js
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a;}
function q(n,d=1n){const f=gcd(n,d);return d<0n?[-n/f,-d/f]:[n/f,d/f];}
const mul=(x,y)=>q(x[0]*y[0],x[1]*y[1]),add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>add(x,[-y[0],y[1]]),div=(x,y)=>q(x[0]*y[1],x[1]*y[0]),sq=x=>mul(x,x),le=(x,y)=>sub(x,y)[0]<=0n,eq=(x,y)=>sub(x,y)[0]===0n;
let trials=0,pass=0,fail=0;
for(let j=1n;j<=7n;j++)for(let k=j+1n;k<=8n;k++)for(let m=k+1n;m<=9n;m++)for(let w=1n;w<=4n;w++)for(let v=1n;v<=4n;v++){
 const a=q(j,10n),b=q(k,10n),c=q(m,10n),l=sq(a),t=sq(b),u=sq(c),W=q(w),V=q(v),R=div(add(mul(l,mul(W,sub(u,l))),mul(t,mul(V,sub(u,t)))),add(mul(W,sub(u,l)),mul(V,sub(u,t))));
 const B0=add(W,V), B1=add(mul(l,W),mul(t,V)),B2=add(mul(sq(l),W),mul(sq(t),V)),mass=sub(B1,mul(R,B0)),lhsCap=mul(sq(c),sq(mass)),rhsCap=mul(R,sq(sub(mul(u,B0),B1)));
 if(!eq(B2,sub(mul(add(u,R),B1),mul(mul(u,R),B0)))||mass[0]<=0n)throw "recurrence";
 const best=div(mul(c,add(a,b)),add(u,mul(a,b))),worst=div(mul(c,sub(b,a)),sub(u,mul(a,b)));
 if(!le(worst,best)||le(q(1n),best))throw "threshold order";
 for(const eta of [q(0n),worst,best,q(1n)])for(const [co,si] of [[q(1n),q(0n)],[q(-1n),q(0n)],[q(3n,5n),q(4n,5n)]]){
   const S0=mul(eta,mul(W,a)),S1=mul(eta,mul(V,b)),A1R=add(S0,mul(co,S1)),A1I=mul(si,S1),A2R=add(mul(l,S0),mul(t,mul(co,S1))),A2I=mul(t,mul(si,S1));
   const E=add(sq(sub(A2R,mul(R,A1R))),sq(sub(A2I,mul(R,A1I))));
   const T=add(sq(sub(mul(u,A1R),A2R)),sq(sub(mul(u,A1I),A2I)));
   const X=mul(sub(u,l),b),Y=mul(sub(u,t),a),z=mul(sq(eta),sub(add(sq(X),sq(Y)),mul(q(2n),mul(co,mul(X,Y)))));
   const test=le(z,mul(sq(c),sq(sub(t,l))));
   if(le(E,lhsCap)!==test||!le(T,rhsCap))throw "capacity";
   if(co[0]===co[1]&&test!==le(eta,best))throw "best";
   if(-co[0]===co[1]&&test!==le(eta,worst))throw "worst";
   if(test)pass++;else fail++;trials++;
 }
}
console.log({trials,pass,fail});
```
