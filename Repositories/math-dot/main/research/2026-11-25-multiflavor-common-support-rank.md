# Two common masses: exact multiflavor compatibility and minimum state count

Scope: exact tree-level source-kernel coefficients; tests existence of a model supported at at most two shared masses. Does not prove that more complicated spectra cannot yield the same data, or that the EFT coefficients are currently measured. This application is independently derived here, not claimed to be globally novel.

## Formula and proof

Use x=(M_ref/M)^2 in (0,1] and w=sqrt(x)y. Then
B_j=sum x^j w w* and A_j=sum x^(j-1/2) w w^T. Thus B_j are Hermitian and A_j symmetric. A common flavor conjugation convention gives an equivalent test.

Fix 0<l<u<=1. Writing D=u-l, the only allowed residues are
```
W_l=(u B0-B1)/D,    W_u=(B1-l B0)/D
C_l=(u A1-A2)/D,    C_u=(A2-l A1)/D
```
where W_x is the normal residue, C_x is the anomalous residue in A1, and P_x=C_x/sqrt(x). Require
```
B2=(l+u)B1-lu B0
R_x=[[W_x,P_x],[conj(P_x),conj(W_x)]]  ⪰ 0  at both nodes.
```
These conditions are necessary and sufficient, and the minimum number of nonzero-coupling states on those nodes is rank(R_l)+rank(R_u). For rational exact data one can instead test [[x W_x,C_x],[conj(C_x),conj(W_x)]], obtained by nonsingular block scaling; the rank is unchanged. No irrational matrix entries have to be constructed.

Proof: each actual state at x contributes the outer product of (w,conj(w)) to R_x. The linear moment equations determine the residues uniquely. Conversely, let T map a real pair (a,b) to (a+ib,a-ib). For Hermitian W and symmetric P, T^{-1} R (T^{-1})* is a real symmetric matrix, PSD iff R is PSD. Its real rank decomposition factors it with exactly rank(R) real columns (a,b). These give valid w=a+ib and Yukawa columns y=w/sqrt(x). Any representation needs at least that many columns because each term is rank one; the disjoint nodes add. A zero residue means that node is unused.

**Blind recovery when B0 and B1 are real-linearly independent.** Solve B2=s B1-p B0 in their real span; the two coefficients are unique, for example from the 2-by-2 Hilbert–Schmidt Gram system and a full residual equality. Roots of X²-sX+p are the only candidate nodes. Check distinctness, 0<l<u<=1, and both PSD tests. A one-node fit is impossible under independence. If B1=m B0, blind recovery can instead leave a continuum: exponent s alone picks p=sm-B2/B0 when B2 is proportional to B0; this writeup does not classify its feasible interval or one-node degenerate cases.

## Scalar checks miss mixed flavor obstructions

With l=1/4, u=9/16 choose W_l=W_u=I₂, P_u=0 and P_l=[[0,2],[2,0]]. Each coordinate fit passes, and the normal entries uniquely describe the residues at the proposed pair. The shared fit fails: R_l has eigenvalue -1, and projection onto (1,1)/sqrt(2) exposes |P|=2 > W=1. With P_l=P_u=0 instead, the full minimum count is 8, even though each separate coordinate fit needs only 4. For a physically realized example where each coordinate has its own two-node fit but no shared pair exists even without anomalous information, take first-coordinate nodes 1/4 and 3/4, second-coordinate nodes 3/8 and 5/8, both equally weighted and with A=0 realized by cancellation. Then B0=I, B1=I/2, but B2=diag(5/16,17/64) is not proportional to I.

## Provenance, checks, and next question

The ProofAtlas 380 source geometry used a shared affine constraint to couple separate parts of a construction. Here the shared object is the annihilating quadratic, and feasibility of every residue adds a cone test. The coupling pattern motivated the test; its proof is linear moment interpolation and ordinary augmented covariance, not a consequence of the polytope result. See [ProofAtlas 380 source commit](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6), [Lu's paired source towers](https://arxiv.org/abs/2609.00888), [matricial flat extension](https://arxiv.org/abs/2311.10179), and [augmented covariance, eq. 26](https://www.commsp.ee.ic.ac.uk/~mandic/research/Augmented_Statistics_Report.pdf). Classical facts overlap; no global priority claim. Compare the one-active-flavor phase-linked analysis, which concerns forced bands under coefficient noise, not exact blind common-node reconstruction or a joint rank lower bound.

Exact BigInt replay below recovered 640 residues (including zero-rank cases), rejected 640 deliberately indefinite mutations, and rejected the displayed off-diagonal obstruction. For rational test nodes x=(j/4)^2, it works directly on scaled moment numerators and checks the real covariance against twice the generating sum of real outer products. It does not test noisy root recovery. Next: bound distinguishability of a nearby third mass when the observable span of B0,B1 is poorly conditioned, rather than equating exact recurrences with robust support.

```js
const zeros=(n,m)=>Array.from({length:n},()=>Array(m).fill(0n));
const det=(m)=>m.length===0?1n:m[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(m.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
function psdRank(m){let rank=0;for(let k=1;k<2**m.length;k++){const ids=m.map((_,i)=>i).filter(i=>k>>i&1),d=det(ids.map(i=>ids.map(j=>m[i][j])));if(d<0n)return -1;if(d>0n)rank=Math.max(rank,ids.length);}return rank;}
function rep(vs,d){const m=zeros(2*d,2*d);for(const v of vs)for(let i=0;i<2*d;i++)for(let j=0;j<2*d;j++)m[i][j]+=v[i]*v[j];
return [0,1,2,3].map((k)=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>[m[i][j]+m[i+d][j+d],m[i+d][j]-m[i][j+d],m[i][j]-m[i+d][j+d],m[i+d][j]+m[i][j+d]][k])));}
const flat=(a,b)=>a.flat().every((v,i)=>v===b.flat()[i]);
let seed=23423432; const rng=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed;};
let checked=0,rejected=0;
for(let q=0;q<320;q++){
 const d=1+q%3,n=2*d,i1=BigInt([1,2,3][q%3]),i2=i1+1n,j1=i1*i1,j2=i2*i2, gap=j2-j1;
 if(gap<=0n)continue;
 const V=[0,1].map((z)=>Array.from({length:1+rng()%(n+1)},()=>Array.from({length:n},()=>BigInt((rng()>>>11)%13-6))));
 const [L,U]=V.map(v=>rep(v,d));
 const rec=[Array.from({length:4},()=>zeros(d,d)),Array.from({length:4},()=>zeros(d,d))];
 for(let k=0;k<4;k++)for(let i=0;i<d;i++)for(let j=0;j<d;j++){
   const l=L[k][i][j],u=U[k][i][j],b=k<2?l+u:i1*l+i2*u,bp=k<2?j1*l+j2*u:j1*i1*l+j2*i2*u;
   if(k<2&&j1*j1*l+j2*j2*u!==(j1+j2)*bp-j1*j2*b)throw "normal recurrence";
   const dl=gap*(k<2?1n:i1),du=gap*(k<2?1n:i2);
   if((j2*b-bp)%dl!==0n||(bp-j1*b)%du!==0n)throw "div";
   rec[0][k][i][j]=(j2*b-bp)/dl;
   rec[1][k][i][j]=(bp-j1*b)/du;
 }
 for(let z=0;z<2;z++){
   const [br,bi,pr,pi]=rec[z];
   const m=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<d?(j<d?br[i][j]+pr[i][j]:pi[i][j-d]-bi[i][j-d]):(j<d?pi[i-d][j]+bi[i-d][j]:br[i-d][j-d]-pr[i-d][j-d])));
   const expected=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>2n*V[z].reduce((sum,v)=>sum+v[i]*v[j],0n)));
   if(!flat(m,expected)||psdRank(m)!==psdRank(expected))throw "recovery";
   m[0][0]=-1n;if(psdRank(m)!==-1)throw "reject";rejected++;checked++;
 }
}
if(psdRank([[1n,2n,0n,0n],[2n,1n,0n,0n],[0n,0n,1n,-2n],[0n,0n,-2n,1n]])!==-1)throw "cross";
console.log({checked,rejected});
```
