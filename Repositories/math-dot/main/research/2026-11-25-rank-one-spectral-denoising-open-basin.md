# Rank-one spectral lines can survive causal denoising

**Setting.** The compact matrix Hausdorff moment cone K on [0,1], complete Hermitian m-by-m observations from degrees 0 through D, and any fixed positive-definite quadratic metric G. A signal X has k>0 distinct interior lines and e distinct endpoints (e in {0,1,2}) with PSD residues W_i of prescribed ranks h_i>0. Write S_i=range(W_i). Assume D>=τ=2k+e. This is a result on exact projected moment strata, not a full noise-risk estimate or a generic statement about all projected spectra.

**Dichotomy.** The inputs whose projection realizes this rank profile have local maximal dimension
```
(D+1)m² − Σ_{i interior}(h_i²−1).
```
If an interior rank exceeds one, the input set is Lebesgue null. If every interior rank is one, even if some endpoint ranks are higher, there are open sets of inputs outside K whose projections realize that exact count and ranks. In fact such open sets come arbitrarily close to every signal X of the profile. This contrast with full-rank interior weights matters for nondegenerate physical states.

## 1. Linear part of the normal cone

The dual cone consists of coefficient arrays of Hermitian matrix polynomials Q(x) positive semidefinite throughout the interval. A complementary Q must satisfy
```
Q(x_i) S_i=0 at every node;
P_i Q'(x_i) P_i=0 at every interior node (P_i orthogonal projection onto S_i).
```
The first condition follows by trace complementarity with each PSD W_i. The second follows by differentiating nonnegative scalar quadratic forms at their interior minimum and using polarization on S_i. With Q already PSD the first condition suffices for complementarity. The two linear equations together describe its possible affine span.

The value constraint removes a_i=m²−(m−h_i)² independent real dimensions, and the derivative constraint removes h_i² more at an interior node. These counts add even for changing or overlapping subspaces: componentwise Hermite interpolation on values and the selected first derivatives is onto using degrees at most τ−1.

## 2. All counted dual dimensions are genuine

For each interior node set f_i(x)=(x−x_i)². At a present left or right endpoint take f_i=x or 1−x, respectively. Put p=∏ f_i. Then
```
Q0(x)=p(x) I + Σ_i [p(x)/f_i(x)] (I−P_i)
```
has degree at most τ and is PSD, with exact kernel S_i at each node and no other zeros. Near x_i it dominates a positive constant times f_i P_i+(I−P_i): the coefficient p/f_i is bounded below and all other terms in Q0 are PSD. Away from node neighborhoods it dominates a positive constant times I.

A small coefficient perturbation H in the linear constraint space preserves PSD. Near each interior x_i, its S_i diagonal block is O(ε|x−x_i|²) and its cross block O(ε|x−x_i|); near an endpoint those blocks are O(ε|x−x_i|), which is even better than the required O(ε sqrt(|x−x_i|)) for the cross block. The perpendicular block is O(ε) throughout. Applying 2ab<=a²+b² after scaling by sqrt(f_i) bounds the perturbation in quadratic-form magnitude by a constant times ε[f_i P_i+(I−P_i)]. The same statement by continuity holds at the node. Thus Q0 is relatively interior in the whole counted linear space. This argument needs PSD of the polynomial on the entire interval, not merely a finite grid check.

## 3. Projection geometry and sharp dimension

Write Σ=G^{-1}. Every input landing in the profile has the form Y=X−Σ coeff(Q) by the cone projection condition, with Q complementary. A rank-h_i Hermitian PSD weight has a_i real degrees of freedom (choose its h_i-plane and a PD form on it). Add k variables for movable interior nodes and add the dual dimension from Section 1. Cancellation leaves ambient dimension minus Σ(h_i²−1). The normal constraint spaces form a smooth constant-rank bundle over the rank-profile parameter charts by the same Hermite interpolation. Countably many bounded local charts show nullity when the dimension is deficient; this applies to any noise law absolutely continuous in the full ambient space.

The parameterization has full column rank at dual Q=0. Weight and node tangents of X are independent by Hermite interpolation: independently isolate the value and derivative at each node and use W_i≠0. The weight tangent consists of Hermitian blocks with zero S_i-perpendicular to S_i-perpendicular block, so complementing polynomials kill it. Node tangents are annihilated by the derivative constraint. Thus dual directions are G-orthogonal to the primal tangents and supply independent columns. Rank persists at a sufficiently small positive multiple of Q0. The admissible parameter domain is open relative to the bundle there by Section 2, also under small changes in the nodes and ranges (the bounds are uniform in a sufficiently small chart). If the count equals ambient dimension the inverse function theorem gives an open set. Nonzero Q implies that input is outside K since the projection differs from the input. These open sets approach X as the multiple of Q0 tends to zero; this does not give a lower bound on their probability as noise tends to zero.

## Relation to prior work and next discriminator

[Abbott et al., 2026-11-18](https://arxiv.org/html/2611.23982v1) derives the Hankel projection and complementarity under a covariance metric and discusses rank-one resolvable states (Secs. III.3–5). [Matrix moment flat extension](https://doi.org/10.1007/s00032-021-00346-7) and [identifiable PSD strata and strict complementarity](https://sites.math.washington.edu/~ddrusv/Thesis_Drusvyatskiy.pdf) are related mechanisms; no global priority claim. Neither the rank of an unstructured Hankel matrix nor merely its projection being feasible proves retention of exact distinct pinned physical lines. The proof here identifies which movable Hausdorff support/rank patterns have open projection basins. Next test whether different ranges lower the required number of observed moments, since the explicit τ bound ignores the geometry of their overlaps.

Exact modular control below checks 864 finite value/derivative constraint systems; 345 profiles all rank-one at interior nodes and 519 deficient. These cover coordinate planes and moving rank profiles and check independence by exact rank, not positivity or the open-set theorem.
```js
const P=1009,mod=x=>((x%P)+P)%P;
function pow(a,n){let w=1;for(;n;n>>=1,a=mod(a*a))if(n&1)w=mod(w*a);return w;}
function rk(rows,n){rows=rows.map(r=>r.map(mod));let k=0;for(let j=0;j<n&&k<rows.length;j++){const i=rows.findIndex((a,h)=>h>=k&&a[j]);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];const v=pow(rows[k][j],P-2);rows[k]=rows[k].map(x=>mod(v*x));for(let h=k+1;h<rows.length;h++){const t=rows[h][j];rows[h]=rows[h].map((x,m)=>mod(x-t*rows[k][m]));}k++;}return k;}
let n=0,open=0,nullCases=0,s=52371;const rng=()=>s=(Math.imul(s,1664525)+1013904223)>>>0;
for(let m=2;m<=4;m++)for(let k=1;k<=3;k++)for(let e=0;e<=2;e++)for(let seed=0;seed<32;seed++){
  const d=2*k+e+(seed%3),r=m*m,rows=[];
  const pts=[...Array.from({length:k},(_,i)=>i+2),...[0,97].slice(0,e)];
  const h=pts.map((_,i)=>i<k&&seed%4===0?1:1+((rng()>>>12)%m));
  for(let a=0;a<pts.length;a++){
    const x=pts[a], inS=i=>((i+a)%m)<h[a];
    for(let i=0;i<m;i++)for(let j=0;j<m;j++){
      const t=i*m+j;
      if(inS(i)||inS(j))rows.push(Array.from({length:(d+1)*r},(_,idx)=>idx%r===t?pow(x,Math.floor(idx/r)):0));
      if(a<k&&inS(i)&&inS(j))rows.push(Array.from({length:(d+1)*r},(_,idx)=>{const b=Math.floor(idx/r);return idx%r===t&&b>0?b*pow(x,b-1):0;}));
    }
  }
  const a=h.map(x=>2*m*x-x*x),actual=rk(rows,(d+1)*r),expected=a.reduce((v,x)=>v+x,0)+h.slice(0,k).reduce((v,x)=>v+x*x,0);
  if(actual!==expected||actual-a.reduce((v,x)=>v+x,0)-k!==h.slice(0,k).reduce((v,x)=>v+x*x-1,0))throw "codim";
  if(h.slice(0,k).every(x=>x===1))open++;else nullCases++;
  n++;
}
console.log({n,open,nullCases});
```
