# Directional prime tails help, but the discrepancy-only relaxation is exhausted on this sweep

Compare the same 120 center-extent-six finite-Weil cases as in the [intrinsic signed-tail note](https://github.com/etocore/math-dot/blob/da7697f40d8fc63f6e3a5971781c8dbfb8f73ca0/research/2026-11-25-finite-weil-intrinsic-signed-tail.md). All results on these inputs are floating-point reconnaissance. The order bounds below are exact analytical statements. The only number-theoretic input assumed is the same explicit consequence of checked Dirichlet GRH as in the preceding notes.

## Recenter exactly before charging uncertainty

In intrinsic whitened packet coordinates let K(u) be the compressed sum of translations ±u, M(u)=K'(u)−K(u)/2, L=log N, and r(u)=(Ψ_χ(exp u)−e_χ exp u)/sqrt(exp u). The signed tail of the **negative** prime contribution adds, in addition to its known negative principal-character main term, the deterministic endpoint r(L)K(L) and the residual ∫_L^∞ r(u)M(u) du. Absorb that endpoint into H_0 exactly. In particular this run's scalar comparison uses the **same** recentered H_0, so gains below do not conflate recentering with the directional envelope.

For the explicit discrepancy envelope |r(u)|≤P_χ(u), set S=∫P_χ(u)|M(u)|du, using the Hermitian matrix absolute value. Since −|M|<= sign·M<=|M| for every sign in [−1,1], integration gives the two-sided Loewner remainder ±S. The lower eigenvalue of H_0−S is at least as strong as λ_min(H_0)−∫P_χ(u)||M(u)||du. One can rigorously integrate on a compact interval by enclosing ±M(u) with |M(midpoint)|+Lipschitz·halfwidth I and then applying a positive weight bound; it is unnecessary to assert operator-norm Lipschitzness for the nonlinear map M↦|M|. Add the earlier scalar Gaussian far envelope to S as a multiple of I. No interval eigencalculation is claimed in this replay.

## The actual information limit of using only a pointwise discrepancy envelope

For an arbitrary measurable scalar r obeying the envelope, the exact worst-case lower eigenvalue is
```
min_(||v||=1) [ v*H_0 v − ∫ P_χ(u) |v*M(u)v| du ].
```
Indeed jointly minimize over r and v, interchange the two infima, and for fixed v choose r(u)=−P_χ(u) sign(v*M(u)v). The dominated, continuous function of v attains its minimum on the sphere. The Loewner test may be weaker because |v*M v|≤v*|M|v. In a finite sample version this is the familiar interval matrix-cube relaxation; see [Ben–Tal and Nemirovski](https://www2.isye.gatech.edu/~nemirovs/SIOPT_MC_2002.pdf). For a simple distinct example let H_0 have 2 on the diagonal and 6/5 off diagonal, and one uncertain matrix M=diag(1,−1), weight one. H_0−|M| has minimum −1/5, yet the true worst over scalar [-1,1] is 2−sqrt(61)/5>0. The lower envelope is useful, not generically optimal.

The relaxation discards real arithmetic constraints: prime-power jumps, the compatibility of r across nearby u, and signs of the particular primitive character. A single failure for an admissible synthetic r refutes a *robust method based only on that envelope*, not positivity for the true prime tail.

## Numerical outcomes and stop rule

Same 90 default and 30 deep cases (N=262144), pole omitted as in the original quick sweep, including for D=1. At 256 quadrature subintervals per segment, the directional lower floor improved in 119/120 relative to the matched scalar bound (90/90 quick, 29/30 deep). Upper median reduction in the effective subtraction from the recentered minimum was about 1.21× quick and 1.02× deep, maximum about 2.62× quick. All 120 still fail positivity. Decreasing the quadrature to 128 moved the floor by up to .213 quick and .000145 deep, so do not read the quoted values as rigorous margins.

119/120 recentered matrices already have a negative *numerical* minimum; since zero residual is allowed by the relaxation, no tighter robust method with only the pointwise envelope could help them if those signs are subsequently certified. The sole positive center (D=13,n=4,σ=.5,N=100) was about .162, and the directional lower estimate about −132.8. An adverse synthetic r(u)=−P_χ(u) on the compact window and zero afterwards is admissible in the relaxed integral; its calculated minimum was about −38.6. This large-gap numerical control says not to invest in tightening this particular envelope relaxation further on the same suite. A useful return would require actual local signed count information, a different basis, or an explicit interval-certified positive pilot. The result is not evidence against any zero hypothesis. Rotate back to an independent source before expanding the same tail variants.

```js
const PI=Math.PI, SQ=Math.sqrt, exp=Math.exp, ln=Math.log;
const zeros=(n,m)=>Array.from({length:n},()=>Array(m).fill(0));
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
function mm(A,B){const C=zeros(A.length,B[0].length);for(let i=0;i<A.length;i++)for(let k=0;k<B.length;k++)for(let j=0;j<B[0].length;j++)C[i][j]+=A[i][k]*B[k][j];return C;}
function eigen(A){
 const W=A.map(r=>r.slice()), n=W.length;
 for(let sweep=0;sweep<90;sweep++){let max=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const v=W[i][j];max=Math.max(Math.abs(v),max);if(Math.abs(v)<1e-13)continue;
   const phi=.5*Math.atan2(2*v,W[j][j]-W[i][i]),c=Math.cos(phi),s=Math.sin(phi),a=W[i][i],b=W[j][j];
   for(let k=0;k<n;k++)if(k!==i&&k!==j){const x=W[k][i],y=W[k][j];W[k][i]=W[i][k]=c*x-s*y;W[k][j]=W[j][k]=s*x+c*y;}
   W[i][i]=c*c*a-2*c*s*v+s*s*b;W[j][j]=s*s*a+2*c*s*v+c*c*b;W[i][j]=W[j][i]=0;
  }
  if(max<2e-13)return W.map((r,i)=>r[i]).sort((a,b)=>a-b);
 }throw "Jacobi";
}
function whiten(A,B){
 const n=B.length,L=zeros(n,n),M=zeros(n,n);
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=B[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];L[i][j]=i===j?SQ(v):v/L[j][j];if(!Number.isFinite(L[i][j]))throw "Gram";}
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=i===j?1:0;for(let k=j;k<i;k++)v-=L[i][k]*M[k][j];M[i][j]=v/L[i][i];}
 const H=mm(mm(M,A),tr(M));return H.map((r,i)=>r.map((x,j)=>(x+H[j][i])/2));
}
function proj(n,sgn){const m=sgn>0?Math.ceil(n/2):Math.floor(n/2),Q=zeros(n,m);for(let i=0;i<m;i++){Q[i][i]=1/SQ(2);Q[n-1-i][i]=sgn/SQ(2);if(i===n-1-i)Q[i][i]=1;}return Q;}
function diagBound(A){const n=A.length,m=A.reduce((s,r,i)=>s+r[i],0)/n;let v=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)v+=(A[i][j]-(i===j?m:0))**2;return m-SQ((n-1)*v/n);}
function digamma(x,y){let v=0;for(let i=0;i<20;i++,x++)v-=x/(x*x+y*y);
 const den=x*x+y*y,a=x/den,b=-y/den,c=a*a-b*b,d=2*a*b;let u=c,w=d;
 v+=.5*ln(den)-a/2;
 for(const f of [1/12,-1/120,1/252,-1/240,1/132,-691/32760]){v-=f*u;[u,w]=[u*c-w*d,u*d+w*c];}
 return v;
}
function gamma(sigma,a,delta,N){let v=0;const h=10/N;for(let j=0;j<=N;j++){const z=j*h,t=z/sigma;v+=(j===0||j===N?1:j%2?4:2)*digamma((a+.5)/2,t/2)*exp(-z*z)*Math.cos(delta*t);}return 2*sigma*h*v/3;}
function plist(N){const s=new Uint8Array(N+1),out=[];for(let p=2;p<=N;p++)if(!s[p]){for(let x=p*p;x<=N;x+=p)s[x]=1;for(let v=p,k=1;v<=N;v*=p,k++)out.push([v,p,k]);}return out.sort((a,b)=>a[0]-b[0]);}
function leg(D,p){if(D===1)return 1;if(D%p===0)return 0;if(p===2)return [1,7].includes((D%8+8)%8)?1:-1;
 let a=(D%p+p)%p,b=1,n=(p-1)/2;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)b=b*a%p;return b===1?1:-1;
}
const q=262144,pr=plist(q),kern=new Map(),ts=new Map();
function integral(delta,sig,L){const mu=delta+sig**2,stop=Math.max(L+10*sig,mu+12*sig),N=1000,h=(stop-L)/N;let v=0;
 for(let i=0;i<=N;i++){const u=L+i*h;v+=(i===0||i===N?1:i%2?4:2)*u*exp(u/2-(((u-delta)/(2*sig))**2));}return v*h/3;
}
function lag(D,n,sig,N){
 const a=+(D<0),t=12/(n-1),s0=SQ(PI)*sig,G=x=>exp(-((x/(2*sig))**2)),key=[n,sig,a].join();
 if(!kern.has(key)){let mx=0;const A=Array.from({length:n},(_,i)=>{const v=gamma(sig,a,i*t,1024),w=gamma(sig,a,i*t,2048);mx=Math.max(mx,Math.abs(v-w));return w;});kern.set(key,[A,mx]);}
 const [g,err]=kern.get(key),B=Array.from({length:n},(_,i)=>s0*G(i*t));
 const A=B.map((v,i)=>v*ln(Math.abs(D)/PI)+g[i]);
 for(const [k,p,e] of pr){if(k>N)break;const v=leg(D,p);if(!v)continue;const c=s0*ln(p)*(e%2?v:1)/SQ(k),l=ln(k);
   for(let i=0;i<n;i++)A[i]-=c*(G(i*t-l)+G(i*t+l));
 }
 const tailKey=[n,sig,N].join();if(!ts.has(tailKey)){
  const L=ln(N),E=Array.from({length:n},(_,i)=>s0*[i*t,-i*t].reduce((s,d)=>{const m=(d-sig**2+SQ((sig**2-d)**2+8*sig**2))/2;
   const f=u=>u*exp(-u/2-(((u-d)/(2*sig))**2));return s+integral(d,sig,L)+f(Math.max(L,m))-f(L);},0));
  ts.set(tailKey,E);
 }
 const T=ts.get(tailKey);
 const toeplitz=A=>A.map((_,i)=>A.map((_,j)=>A[Math.abs(i-j)]));
 return [toeplitz(A),toeplitz(B),toeplitz(T),err];
}

function Pi(u,degree,logQ){
 if(u>=ln(100))return (u/(2*PI)+2)*logQ+(u*u/(8*PI)+2)*degree;
 const z=ln(18.8)+u-2*ln(u);
 return (z/(2*PI)+2.3)*logQ+(z*z/(8*PI)+1.3)*degree+.3*u+14.6;
}
const Pc=(u,D)=>D===1?Pi(u,1,0):Pi(u,2,ln(Math.abs(D)))+Pi(u,1,0);
function simp(f,l,h,n=512){if(h<=l)return 0;const t=(h-l)/n;let s=0;for(let i=0;i<=n;i++)s+=(i===0||i===n?1:i%2?4:2)*f(l+i*t);return s*t/3;}
function psi(D,N){let z=-(D===1?N:0);for(const [v,p,e] of pr){if(v>N)break;const b=leg(D,p);if(b)z+=(e%2?b:1)*ln(p);}return z;}
function cancellation(D,N,d,s,Z){
 const L=ln(N),G=u=>exp(-(((u-d)/(2*s))**2)),cut=Math.max(L+14*s,d+14*s);
 const points=[L,ln(100),d-s*s,cut].filter(x=>x>=L&&x<=cut).sort((a,b)=>a-b);
 let val=Math.abs(Z)/SQ(N)*G(L);
 for(let i=1;i<points.length;i++)val+=simp(u=>Pc(u,D)*Math.abs(.5+(u-d)/(2*s*s))*G(u),points[i-1],points[i]);
 // For the principal character only: integrate the known continuous main term.
 const U=Math.max(L+14*s,d+s*s+14*s);
 const J=D===1?simp(u=>exp(u/2)*G(u),L,U,1024):0;
 return [val,J];
}

function cholMap(B){
 const n=B.length,L=zeros(n,n),M=zeros(n,n);
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=B[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];L[i][j]=i===j?SQ(v):v/L[j][j];}
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=i===j?1:0;for(let k=j;k<i;k++)v-=L[i][k]*M[k][j];M[i][j]=v/L[i][i];}
 return M;
}
function normSym(A){const e=eigen(A);return Math.max(Math.abs(e[0]),Math.abs(e.at(-1)));}
const fit=new Map(),old=[];
for(const D of [1,-3,5,8,13])for(const n of [4,8,16])for(const sig of [.5,1])for(const N of [50,100,250,262144])old.push({D,n,sig,N,Z:psi(D,N)});
function geometry(n,sig,sg){
 const key=[n,sig,sg].join();if(fit.has(key))return fit.get(key);
 const [_,B]=lag(1,n,sig,50),Q=proj(n,sg),Qt=tr(Q),BB=mm(mm(Qt,B),Q),W=mm(cholMap(BB),Qt),Wt=tr(W);
 const h=12/(n-1),f=SQ(PI)*sig,G=t=>exp(-((t/(2*sig))**2));
 const basis=Array.from({length:n},(_,k)=>mm(mm(W,Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(Math.abs(i-j)===k)))),Wt));
 const D=basis.map((_,k)=>(1/(2*sig**2)-(h*k)**2/(4*sig**4))*f*G(h*k));
 const model=co=>basis[0].map((r,i)=>r.map((_,j)=>basis.reduce((a,T,k)=>a+co[k]*T[i][j],0)));
 const dnorm=SQ(Math.max(0,eigen(model(D)).at(-1)));
 const ar=(u,j)=>model(basis.map((_,k)=>{const g=(d)=>G(u-d),d=h*k;return f*(j===0?g(d)+g(-d):(-.5-(u-d)/(2*sig**2))*g(d)+(-.5-(u+d)/(2*sig**2))*g(-d));}));
 const out={dnorm,K0:u=>ar(u,0),M1:u=>ar(u,1),norm0:u=>normSym(ar(u,0)),norm1:u=>normSym(ar(u,1)),gramMin:eigen(BB)[0],BB,W};
 fit.set(key,out);return out;
}

function absMat(A) {
 const W=A.map(r=>r.map((v,j)=>v)),n=W.length,Q=zeros(n,n);
 for(let i=0;i<n;i++)Q[i][i]=1;
 for(let sweep=0;sweep<90;sweep++){
  let max=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const v=W[i][j];max=Math.max(Math.abs(v),max);if(Math.abs(v)<1e-13)continue;
   const phi=.5*Math.atan2(2*v,W[j][j]-W[i][i]),c=Math.cos(phi),s=Math.sin(phi),a=W[i][i],b=W[j][j];
   for(let k=0;k<n;k++){
    if(k!==i&&k!==j){const x=W[k][i],y=W[k][j];W[k][i]=W[i][k]=c*x-s*y;W[k][j]=W[j][k]=s*x+c*y;}
    const x=Q[k][i],y=Q[k][j];Q[k][i]=c*x-s*y;Q[k][j]=s*x+c*y;
   }
   W[i][i]=c*c*a-2*c*s*v+s*s*b;W[j][j]=s*s*a+2*c*s*v+c*c*b;W[i][j]=W[j][i]=0;
  }
  if(max<2e-13){
   const U=Q.map(r=>r.map((v,j)=>v*Math.abs(W[j][j]))),E=mm(U,tr(Q));return [E,Math.max(...W.map((r,j)=>Math.abs(r[j])))];
  }
 } throw "absolute Jacobi";
}
const cache=new Map();
function mesh(n,sig,sg,N,steps){
 const key=[n,sig,sg,N,steps].join();if(cache.has(key))return cache.get(key);
 const g=geometry(n,sig,sg),L=ln(N),end=12+14*sig, pts=[L,ln(100),end].filter(x=>x>=L&&x<=end).sort((a,b)=>a-b),nodes=[];
 for(let k=1;k<pts.length;k++){
  const a=pts[k-1],b=pts[k],h=(b-a)/steps;if(a===b)continue;
  for(let i=0;i<=steps;i++){
   const u=a+i*h,[E,op]=absMat(g.M1(u));nodes.push({u,E,raw:g.M1(u),op,w:h/3*(i===0||i===steps?1:i%2?4:2)});
  }
 }
 const x={nodes,end,B:g.K0(L),g};cache.set(key,x);return x;
}
function result(o,sg,steps,A){
 const {D,n,sig,N,Z}=o, m=mesh(n,sig,sg,N,steps),H=mm(mm(m.g.W,A),tr(m.g.W)),k=H.length;
 const endpoint=Z/SQ(N),B=m.B;
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)H[i][j]+=endpoint*B[i][j];
 const far=simp(u=>Pc(u,D)*2*n*SQ(PI)*sig/m.g.gramMin*(.5+(u+12)/(2*sig**2))*exp(-(((u-12)/(2*sig))**2)),m.end,m.end+8*sig,256);
 const R=zeros(k,k),T=zeros(k,k);let scalar=far;
 for(const {u,E,raw,op,w} of m.nodes){
  const c=w*Pc(u,D);scalar+=c*op;for(let i=0;i<k;i++)for(let j=0;j<k;j++){R[i][j]+=c*E[i][j];T[i][j]+=c*raw[i][j];}
 }
 for(let i=0;i<k;i++)R[i][i]+=far;
 const reference=eigen(H)[0],dir=eigen(H.map((r,i)=>r.map((x,j)=>x-R[i][j])))[0],s=reference-scalar;
 let norm=eigen(R).at(-1);
 if(dir+1e-5<s||norm>scalar+1e-5)throw "order";
 const adverse=eigen(H.map((r,i)=>r.map((x,j)=>x-T[i][j])))[0];
 return {reference,dir,s,scalar,norm,far,adverse,block:k};
}
const rows=[];
for(const o of old){
 const {D,n,sig,N,Z}=o,[A]=lag(D,n,sig,N);
 const base=A.map((_,i)=>A.map((_,j)=>{const d=12*(i-j)/(n-1);return A[i][j]-SQ(PI)*sig*(cancellation(D,N,d,sig,Z)[1]+cancellation(D,N,-d,sig,Z)[1]);}));
 const blocks=[result(o,1,256,base),result(o,-1,256,base)],control=[result(o,1,128,base),result(o,-1,128,base)];
 const take=(k,cs=blocks)=>Math.min(...cs.map(x=>x[k])),ref=take("reference"),s=take("s"),dir=take("dir");
 rows.push({D,n,sig,N,ref,s,dir,scalarTail:ref-s,directionalTail:ref-dir,improvement:(ref-s)/(ref-dir),verify:Math.abs(take("dir",control)-dir),normRatio:Math.max(...blocks.map(x=>x.scalar))/Math.max(...blocks.map(x=>x.norm)),dimensions:blocks.map(x=>x.block),adverse:take('adverse')});
}
const stat=a=>{const g=a.map(v=>v.improvement).sort((a,b)=>a-b);return {n:a.length,improved:a.filter(v=>v.dir>v.s+1e-7).length,positive:a.filter(v=>v.dir>0).length,smallestDirectionTail:Math.min(...a.map(v=>v.directionalTail)),ratios:[g[0],g[Math.floor(g.length/2)],g.at(-1)],largestRefine:Math.max(...a.map(v=>v.verify))};};
console.log({quick:stat(rows.filter(x=>x.N!==q)),deep:stat(rows.filter(x=>x.N===q)),all:stat(rows),rows});

```
