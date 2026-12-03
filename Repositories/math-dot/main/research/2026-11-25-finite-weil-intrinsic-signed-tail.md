# Intrinsic finite-Weil tails: take a packet-operator norm before integrating

Use the [pinned Gaussian packet overlaps](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/finite_weil/packets.py), the [finite prime assembly](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/finite_weil/explicit_formula.py), and the preceding [character-cancellation tail calculation](https://github.com/etocore/math-dot/blob/caeed85a6e55c364dedf9daeacc583b432149282/research/2026-11-25-finite-weil-character-cancellation-tail.md). That entry relies on the Dirichlet GRH results reported in [Sutherland's verification log](https://math.mit.edu/~drew/grh/) and uses [Grenié–Molteni's explicit discrepancy inequalities](https://arxiv.org/pdf/1312.4463). Our benchmark is numerical, not a new proof of GRH or an interval certificate.

## Intrinsic operator identity

Let P be the L²-orthogonal projection onto one retained packet subspace (e.g. an even or odd block), U(u) translation, and K(u)=P(U(u)+U(−u))P as an operator on that subspace. Its matrix in physical orthonormal coordinates is W(C(u)+C(−u))W*, with W the packet Gram whitening map and C the unnormalized translated packet overlaps. Write Z(x)=Ψ_χ(x)−e_χ x as before, L=log N, and M=K'−K/2. Apart from the global minus sign in the prime convention, the recentered tail is exactly
```
− [Z(N)/sqrt(N)] K(L) − ∫_L^∞ [Z(exp u)/sqrt(exp u)] M(u) du .
```
The principal term is subtracted into the center, not into the remainder; its handling is unchanged from the scalar calculation. This identity follows from operator-valued Stieltjes partial summation, entry by entry in a finite basis. Let |Z(exp u)|/sqrt(exp u)≤P_χ(u) be the explicit discrepancy bound. Then the intrinsic tail radius is at most
```
η = |Z(N)|/sqrt(N) ||K(L)||
    + ∫_L^∞ P_χ(u) ||M(u)|| du.
```
In contrast with the old route, taking the norm here first keeps the correlated entries inside the physical matrix before taking absolute values. Neither radius is guaranteed to dominate the other for all inputs; take the tighter valid result for the same center.

## Exact compact-grid certificate strategy

Put d=||∂_x P||, finite for Gaussian packets. Translation is unitary and commutes with derivatives. The bounds ||K||≤2, ||K'||≤2d, and ||K''||≤2d² follow by moving one derivative onto the other packet in the second derivative term (integration by parts). Therefore the function ||M|| is Lipschitz with constant ≤2d²+d. We can get d² from the generalized eigenvalue of the derivative Gram; its entries are B_ij[1/(2σ²)−(c_i−c_j)^2/(4σ⁴)]. On each compact grid cell, enclose the midpoint norm and add this Lipschitz constant times half the cell width. Multiply by an upper enclosure for P_χ on that cell. This is a rigorous route for producing an integral upper bound; the numeric replay below does not implement interval rounding.

For a far cutoff T>=Δ, where Δ=max|c_i−c_j|, the coordinate formulas, Gaussian overlap and ||W||²=1/λ_min(B_parity) give
```
||M(u)|| <= 2 n sqrt(π) σ / λ_min(B_parity)
            · [1/2+(u+Δ)/(2σ²)] exp(−(u−Δ)^2/(4σ²))  for u>=T .
```
This bound uses the total packet count n. With T also beyond log 100 the far integral is explicitly Gaussian times a cubic, so one can evaluate or enclose the full infinite residual. The implementation uses the directly whitened norms up to Δ+14σ, after that numerically integrates the far formula for another 8σ (noncertified truncation).

## Independent numerical replay on the same 120 cases

- Improved upon the coordinatewise signed radius on 60/90 quick cases and 30/30 deep cases. Upper median improvement was about 5.35× and 6.10× respectively. The worst quick case was about 20% worse than the coordinatewise bound, supporting the use of both.
- The largest numerical gain was D=13,n=16,σ=1,N=250: about 46.4 million to 564, an ~82,200× change in the estimated upper allowance, **not** measured error or runtime. Even that is too large to certify positivity. At D=5,n=8,σ=.5,N=250 the gain was much smaller (238 to 206).
- Zero cases pass tail-adjusted positivity. Estimated intrinsic radii across all cases run from about 9 to 738. Quadrature at 128 vs 256 subintervals per segment moved the reported radii by at most about 0.16%; this is a numeric check, not proof of enclosure.

A sharper directional envelope is available without new arithmetic input: replace scalar ηI by |Z(N)|/sqrt(N) |K(L)| + ∫ P_χ(u)|M(u)|du in the Loewner order, where |.| denotes matrix absolute value. It remains a two-sided order enclosure by diagonalizing each Hermitian integrand, and in particular lets directions of large uncertainty differ across u. The numerical advantage is not established here. After this test, rotate to a distinct source if the same benchmark remains far from a discriminating certificate. The results only apply to these finite packet experiments and should not be read as evidence about infinite-dimensional positivity or about P vs NP.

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
 const out={dnorm,norm0:u=>normSym(ar(u,0)),norm1:u=>normSym(ar(u,1)),gramMin:eigen(BB)[0],BB,W};
 fit.set(key,out);return out;
}
const cache=new Map();
function sampled(n,sig,sg,N,nsteps){
 const key=[n,sig,sg,N,nsteps].join();if(cache.has(key))return cache.get(key);
 const v=geometry(n,sig,sg),L=ln(N),last=12+14*sig,grid=[L,ln(100),last].filter(x=>x>=L&&x<=last).sort((a,b)=>a-b);
 const nodes=[];
 for(let side=1;side<grid.length;side++){
   const a=grid[side-1],b=grid[side];if(b===a)continue;
   const h=(b-a)/nsteps;
   for(let j=0;j<=nsteps;j++){const x=a+j*h;nodes.push([x,h/3*(j===0||j===nsteps?1:j%2?4:2)*v.norm1(x)]);}
 }
 const out={nodes,boundary:v.norm0(L),last,gramMin:v.gramMin,dnorm:v.dnorm};
 cache.set(key,out);return out;
}
function estimate(D,n,sig,sg,N,Z,steps){
 const v=sampled(n,sig,sg,N,steps), sum=v.nodes.reduce((s,[u,w])=>s+w*Pc(u,D),0);
 const stop=v.last+8*sig;
 const asym=u=>Pc(u,D)*2*n*SQ(PI)*sig/v.gramMin*(.5+(u+12)/(2*sig**2))*exp(-(((u-12)/(2*sig))**2));
 const far=simp(asym,v.last,stop,256);
 // Both quadratures are numeric. The far formula analytically extends to infinity; this replay omits its negligible numerical remainder.
 return [Math.abs(Z)/SQ(N)*v.boundary+sum+far,far];
}
const rows=[];
for(const o of old){
 const {D,n,sig,N,Z}=o;let newTail=0,eta=0,a128=0,far=0,lo=Infinity;
 const [A,B,E]=lag(D,n,sig,N);
 const lags=E[0].map((e,i)=>{const d=12*i/(n-1),z=SQ(PI)*sig*(cancellation(D,N,d,sig,Z)[0]+cancellation(D,N,-d,sig,Z)[0]);return D===1?z:Math.min(e,z);});
 const env=A.map((r,i)=>r.map((_,j)=>lags[Math.abs(i-j)]));
 const rd=A.map((_,i)=>A.map((_,j)=>{const d=12*(i-j)/(n-1);return A[i][j]-SQ(PI)*sig*(cancellation(D,N,d,sig,Z)[1]+cancellation(D,N,-d,sig,Z)[1]);}));
 for(const sg of [1,-1]){
  const v=geometry(n,sig,sg),[a,f]=estimate(D,n,sig,sg,N,Z,256),[b]=estimate(D,n,sig,sg,N,Z,128);
  eta=Math.max(eta,a);far=Math.max(far,f);a128=Math.max(a128,b);
  const absQ=proj(n,sg).map(r=>r.map(Math.abs));
  newTail=Math.max(newTail,Math.max(...mm(mm(tr(absQ),env),absQ).map(r=>r.reduce((a,b)=>a+b,0)))/v.gramMin);
  const low=diagBound(mm(mm(v.W,rd),tr(v.W)));
  lo=Math.min(lo,low-a);
 }
 rows.push({D,n,sig,N,entry:newTail,intrinsic:eta,ratio:newTail/eta,far,diff:Math.abs(eta-a128)/eta,positive:lo>0});
}
const stat=a=>{const r=a.map(x=>x.ratio).sort((a,b)=>a-b);return {n:a.length,range:[r[0],r[Math.floor(r.length/2)],r.at(-1)],wins:a.filter(x=>x.ratio>1).length,positive:a.filter(x=>x.positive).length,tailRange:[Math.min(...a.map(x=>x.intrinsic)),Math.max(...a.map(x=>x.intrinsic))],farMax:Math.max(...a.map(x=>x.far)),relRefine:Math.max(...a.map(x=>x.diff))};};
console.log({quick:stat(rows.filter(x=>x.N!==q)),deep:stat(rows.filter(x=>x.N===q)),all:stat(rows),rows});

```
