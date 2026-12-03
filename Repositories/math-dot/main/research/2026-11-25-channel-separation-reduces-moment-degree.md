# Channel separation lowers the exact moment requirement

We observe the complete matrix Hausdorff moments M_0,...,M_D of W=Σ_i W_i δ_{x_i} on [0,1]. Each positive semidefinite W_i has range S_i spanned by a subset of a single common orthonormal basis e_1,...,e_m. The weights need not themselves be diagonal; overlapping ranges may carry off-diagonal correlations. Let k_a count strictly interior nodes containing e_a, and e_a^{count} count the two possible endpoints containing e_a. Define
```
D* = max_a (2 k_a + e_a^{count}).
```
This is the **minimum degree for uniqueness among all PSD matrix measures**, and also the minimum degree of a nonnegative dual polynomial with exactly those node kernels and positive definite elsewhere. At D>=D*, the previous rank-one open-basin versus higher-rank null dichotomy applies locally even to perturbations that rotate the ranges off the common axes. Here D* can be 2 for arbitrarily many interior lines on distinct channels, whereas reading only the trace requires degree 2 times the number of interior lines for uniqueness.

## Sharp uniqueness and degree witness

For each a, form p_a(x) as the product of (x−x_i)² over interior nodes containing e_a, of x if the left endpoint contains e_a, and of (1−x) if the right endpoint contains e_a. Empty product is 1. The diagonal matrix polynomial Q=diag(p_a) is PSD on the whole interval, PD except at the specified nodes, and its kernel at x_i is exactly S_i. Complementarity forces any representing PSD measure to be supported at those nodes with its ranges contained in S_i: test the trace measure and observe that positive definiteness away from the nodes forces zero positive mass there; at a node zero trace pairing restricts the range. Its (a,b) entry is supported at nodes shared by both coordinates. Their number is at most D+1, so the complete moment grid determines the entry by ordinary Vandermonde interpolation.

If D<D*, choose an overloaded channel a. Any strict dual witness would have a nonzero nonnegative scalar diagonal polynomial on that channel, vanishing at every active node; the interior zeros have even multiplicity and the endpoints at least one, contradiction. Nonuniqueness of the matrix measure is also exact: subtract a small positive multiple of e_a e_a* from each corresponding weight at the active nodes, preserving PSD because the weight is PD on S_i. The removed scalar measure on channel a has truncated moment vector in the interior of the scalar degree-D cone: every nonzero dual nonnegative polynomial has positive pairing by the same root count. Subtract from that scalar moment vector a sufficiently small amount of an atom at an arbitrary new point; interiority leaves a residual in the cone. Add that new scalar measure back on channel a. The full moment matrices are unchanged and a new support point has positive weight. This does not require that the original matrices commute.

## The lower degree keeps the projection-dimension formula

The dual complementarity equations for Hermitian coefficients are Q(x_i)S_i=0 and, at interior nodes, P_i Q'(x_i)P_i=0. For a fixed entry (a,b), value constraints are at the union of the two channels' nodes, and derivative constraints at their interior intersection. The count is k_a+k_b+|E_a∪E_b|, where E_a is the endpoint set. Since |E_a∪E_b|−(|E_a|+|E_b|)/2<=1, the count is at most D*+1. Scalar Hermite interpolation makes the constraints independent for every entry at degree D*. Real and imaginary off-diagonal coordinates satisfy the same argument. Independence persists in a neighborhood as the ranges rotate, since the appropriate minors remain nonzero.

The displayed Q is strict in the relative complementarity space. Near a constrained interior node, its S_i block has positive quadratic lower bound, its perpendicular block is PD, and its cross block is zero in the common basis; at an endpoint the S_i bound is linear in distance. Small coefficient perturbations in the constraint space preserve PSD by the scaled quadratic-form estimate in the previous rank-profile note. This strictness persists for nearby nodes and subspaces: use a continuous local right inverse to the still-independent constraints to correct the base polynomial so it obeys the moved constraints. In a continuously rotated frame at each node, divide the S_i block by the squared interior distance (linear at an endpoint), and the cross block by its square root. These scaled blocks extend continuously to the node (one-sided at endpoints), by the value and derivative zeros. The original strict positive lower bound persists on each compact small node neighborhood, and ordinary positivity persists away from the nodes.

Therefore the bundle-dimension calculation of the previous note applies at D>=D*: each interior rank h_i costs h_i²−1 in ambient dimension, and each endpoint costs zero. For the full-rank Jacobian argument, independence of the dual linear constraints is exactly what is needed for independence of weight and movable-node tangent directions: they are transposes of the value constraints and the W_i pairing with the compressed derivative constraints. Moving ranks one give open input regions, higher interior ranks give an input subset of smaller dimension locally for profiles near this alignment. This statement does not claim every non-aligned profile is regular at the same degree.

## Exact witness example and provenance

For m distinct channel vectors with one interior node each and PD scalar weights there, degree 2 (three full matrix observations) suffices. At degree 1 it is easy to replace each point by two interior points bracketing it and preserving its mass and mean. The trace-only lower bound sees all m distinct nodes and forces degree 2m for unique scalar reconstruction. This compares information in complete matrix evaluations versus trace, not costs of measuring one scalar versus all entries.

[Abbott et al., §§III.3 and VI](https://arxiv.org/html/2611.23982v1) already places matrix-valued moments in causality projection and discusses operator-resolved spectral ranks and GEVP methods. [Dette–Nagel matrix moments](https://doi.org/10.1016/j.jmva.2014.06.015) and [confluent block Vandermonde](https://arxiv.org/abs/1303.5869) provide related background. The separate ingredients are classical; the deliverable is the sharp channel-load degree, direct lower countermodel, and same-degree projection analysis under coordinate-range hypotheses. No priority claim. Next consider non-aligned ranges by replacing scalar load with the least-degree vector polynomial conditions, or rotate to independent ProofAtlas algebra.

Exact controls: 1,024 profiles, 17,383 confluent ranks at the predicted degree, 86,955 exact diagonal sign/zero checks; replay below uses [0,16] instead of [0,1], an affine normalization.
```js
const P=1009,mod=x=>((x%P)+P)%P;
function pow(a,n){let w=1;for(;n;n>>=1,a=mod(a*a))if(n&1)w=mod(a*w);return w;}
function rank(A,d){if(!A.length)return 0;A=A.map(a=>a.map(mod));let q=0;for(let col=0;col<=d&&q<A.length;col++){
 const k=A.findIndex((r,i)=>i>=q&&r[col]);if(k<0)continue;[A[k],A[q]]=[A[q],A[k]];const a=pow(A[q][col],P-2);A[q]=A[q].map(x=>mod(x*a));
 for(let i=q+1;i<A.length;i++){const b=A[i][col];if(b)A[i]=A[i].map((x,j)=>mod(x-b*A[q][j]));}q++;
}return q;}
let profiles=0,pairs=0,grid=0,seed=32722, biggestGap=0;
const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let i=0;i<1024;i++){
 const m=2+i%7,k=1+((rng()>>>12)%9),left=!!(rng()>>>14&1),right=!!(rng()>>>15&1);
 const xs=[...Array.from({length:k},(_,i)=>i+1),...(left?[0]:[]),...(right?[16]:[])];
 const S=xs.map(()=>1+((rng()>>>12)%((1<<m)-1))), at=(s,a)=>!!(s&(1<<a));
 const T=Array.from({length:m},(_,a)=>xs.reduce((v,x,j)=>v+(at(S[j],a)?(x===0||x===16?1:2):0),0));
 const D=Math.max(...T);biggestGap=Math.max(biggestGap,2*k+Number(left)+Number(right)-D);
 for(let a=0;a<m;a++)for(let b=a;b<m;b++){
   const vs=[],ds=[];
   xs.forEach((x,j)=>{if(at(S[j],a)||at(S[j],b))vs.push(x);if(x!==0&&x!==16&&at(S[j],a)&&at(S[j],b))ds.push(x);});
   const A=[...vs.map(x=>Array.from({length:D+1},(_,i)=>pow(x,i))),...ds.map(x=>Array.from({length:D+1},(_,i)=>i?i*pow(x,i-1):0))];
   if(rank(A,D)!==A.length)throw "rank";
   pairs++;
 }
 for(let x=0;x<=16;x++)for(let a=0;a<m;a++){
   let v=1n,zero=false;
   xs.forEach((z,j)=>{if(at(S[j],a)){zero=zero||x===z;v*=BigInt(z===0?x:z===16?16-x:(x-z)**2);}});
   if(v<0n||(!v)!==zero)throw "strict";
   grid++;
 }
 profiles++;
}
console.log({profiles,pairs,grid,biggestGap});
```
