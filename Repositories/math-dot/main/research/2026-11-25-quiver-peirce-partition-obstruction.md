# A path-support certificate for safe multiplication in quiver algebras

Let A be a finite-dimensional monomial quiver algebra over F₂: its basis is the finite set of surviving paths (including one length-zero idempotent per vertex), and the product is concatenation when that path survives, zero otherwise. Examples include all length truncations below L. A polynomial with left coefficients in A and a central indeterminate is null if F(a)=0 for every a∈A. We want to multiply F on the right by constants without losing this guard, even though general substitution is not multiplicative.

## The computable partition

For each surviving path P sweep through its suffixes, including the empty suffix. For every pair of suffixes of this *same* P that use exactly the same set of individual arrows (ignore multiplicities but distinguish parallel arrows), join their starting vertices. Take connected components of these joins to get a partition of the vertices. A diagonal constant c=Σ_v c_v e_v is safe whenever its labels c_v are constant on each part. Arbitrary radical terms can be added to c without changing this conclusion, because every radical element is a sum of the units 1+j and 1, which individually preserve nullness by conjugation.

**Proof.** Write a=Σ_ρ a_ρ ρ over all surviving basis paths, including vertices, with independent bits a_ρ. For each fixed output path P, expand its coefficient in F(a) as a polynomial in these bits and reduce all powers a_ρ^k with k>0 to a_ρ. The squarefree polynomial representing a function on the full Boolean cube is unique. In an individual expansion term, the coefficient from F supplies the prefix of P, and the remaining factors from powers of a concatenate to a suffix. The union of the arrow sets of the positive-length paths ρ appearing in that term's squarefree monomial is exactly the arrow set of that suffix. Repeated factors do not change the union, and the vertex variables contribute no arrows. On replacing F by Fc that individual term is multiplied by c at the join between prefix and suffix, because a coefficient path times e_v retains precisely the paths ending at v. All contributions to one squarefree monomial in the coefficient of a fixed P therefore receive the same multiplier when labels obey our partition. Their sum was zero and remains zero. This includes the empty-suffix monomials and constants.

If every surviving path is edge-simple, all suffix arrow sets of a fixed path are distinct and all constants are safe. For any quiver of shortest directed cycle length g this holds for a length truncation L≤g+1: repeating an arrow requires a subpath of length at least g+1. At the other extreme, every computed partition part lies inside a strongly connected component: when an earlier and a later suffix have the same arrow set, the later suffix includes the first arrow of the earlier one, so there are paths in both directions between their starts. The criterion can be strictly finer than the strongly connected components (an oriented 3-cycle with L=4 is the smallest example here). This is a sufficient rule, not a claim of necessity for every quiver. It is computable by listing surviving paths, sweeping each path once with a growing edge-set dictionary, and applying union–find to those dictionary collisions. The number of surviving paths is part of its cost.

There is an exact general baseline when the full evaluation map is feasible. For length truncation L, (X²−X)^L is a null monic polynomial with central coefficients, so dividing reduces all tests to degrees below 2L. A constant c is safe precisely when all linear evaluation rows for (Fc)(a) lie in the row space of the rows for F(a). The replay below compares that exhaustive baseline with the suffix rule. It tests ten explicit quivers/truncations, including a directed 3-cycle with L=4 (all constants safe), the same cycle with L=5 (only all-equal residues; 32,768 points), an acyclic directed path, and two-cycles with outgoing tail edges. The sufficient rule is exact on these fixtures; they do not establish general necessity.

## Prior art and transfer boundary

The source lineage is [Peng–Yu et al., Problem 27(b) formal capstone](https://github.com/Pengbinghui/pipeline-math/blob/0804de278fdf1d355aea7b584ac5b67e0955f27b/lean/problem-27b-form/Prob27b/Proofs/Capstone/Basic.lean), [Werner's idempotent reduction](https://arxiv.org/html/2608.25853), and [Wu's triangular Peirce criterion](https://arxiv.org/html/2609.01150), which already implies safe SCC blocks by taking differences of closed condensation prefixes. The point here is the strictly finer repeated-arrow suffix test directly on surviving path supports, and its finite controls. [Dugas–Huisgen-Zimmermann on length truncations](https://arxiv.org/abs/1407.2672) concerns a distinct homological structure. No global priority claim. The practical motif is to track which summands may collide under identification, then require the multiplying label to agree before cancellation. It does not prove a SAT improvement; the next test is to see whether collisions actually merge every predicted pair in larger quivers or whether a sharper invariant can separate them.

```js
function model(n,edges,L){
 const P=Array.from({length:n},(_,i)=>({start:i,end:i,word:[]}));
 for(let len=1;len<L;len++){
   for(const p of P.filter(v=>v.word.length===len-1))edges.forEach(([a,b],e)=>{if(p.end===a)P.push({start:p.start,end:b,word:[...p.word,e]});});
 }
 const nP=P.length, ids=new Map(P.map((a,i)=>[a.start+":"+a.word.join(","),i]));
 const B=P.map(a=>P.map(b=>a.end===b.start&&a.word.length+b.word.length<L?1<<ids.get(a.start+":"+[...a.word,...b.word].join(",")):0));
 return {P,B,nP};
}
function predict(n,edges,L){
 const {P}=model(n,edges,L),p=Array.from({length:n},(_,i)=>i);
 const root=i=>p[i]===i?i:(p[i]=root(p[i]));
 for(const path of P){
  let set=0,v=path.end;const seen=new Map([[set,v]]);
  for(let z=path.word.length-1;z>=0;z--){
    const e=path.word[z];set|=1<<e;v=edges[e][0];
    if(seen.has(set))p[root(v)]=root(seen.get(set));else seen.set(set,v);
  }
 }
 return p.map((_,i)=>root(i));
}
function actual(n,edges,L){
 const {P,B,nP:m}=model(n,edges,L),N=1<<m,D=2*L;
 if(m>15)throw "too large";
 function times(a,b){let t=0;for(let i=a;i;i&=i-1){const v=31-Math.clz32(i&-i);for(let j=b;j;j&=j-1)t^=B[v][31-Math.clz32(j&-j)];}return t;}
 const mul=Array.from({length:m},(_,i)=>Array.from({length:N},(_,x)=>times(1<<i,x)));
 const masks=Array.from({length:D},(_,k)=>P.map((_,i)=>1n<<BigInt(k*m+i)));
 const pp=[],diag=(1<<n)-1;
 function red(x,put){while(x){const j=x.toString(2).length-1;if(pp[j])x^=pp[j];else{if(put)pp[j]=x;return x;}}return x;}
 function rows(a,mask){
  const R=Array(m).fill(0n);
  for(let w=diag,k=0;k<D;k++,w=times(w,a))for(let i=0;i<m;i++){
    if(!(mask>>P[i].end&1))continue;
    for(let x=mul[i][w];x;x&=x-1)R[31-Math.clz32(x&-x)]|=masks[k][i];
  }
  return R;
 }
 for(let a=0;a<N;a++)for(const r of rows(a,diag))red(r,true);
 const safe=[],pred=predict(n,edges,L);
 for(let c=0;c<=diag;c++){
   let yes=true;
   outer:for(let a=0;a<N;a++)for(const r of rows(a,c))if(red(r,false)){yes=false;break outer;}
   const implied=pred.every((j,i)=>(c>>j&1)===(c>>i&1));
   if(implied&&!yes)throw "bad certificate";
   if(yes)safe.push(c);
 }
 return {n,edges,L,ringDimension:m,pred,safe};
}
const base=[ [3,[[0,1],[1,2]],4], [3,[[0,1],[1,2],[2,0]],4], [3,[[0,1],[1,0]],4],
 [3,[[0,1],[1,0],[1,2]],4], [3,[[0,1],[1,0],[0,2]],4], [3,[[0,0],[0,1],[1,2]],4], [3,[[0,1],[1,2],[2,0]],3],
 [2,[[0,0],[0,1],[1,0]],3], [2,[[0,1],[1,0]],5]];
base.push([3,[[0,1],[1,2],[2,0]],5]);
console.log(base.map(a=>actual(...a)));
```
