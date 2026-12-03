# Finite-Weil tail: use character cancellation rather than counting every prime positively

Scope: Gaussian finite-Weil pencils from [etocore/finite-Weil, pinned 25676057](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/paper/14_certified_prime_tail.md), using primitive quadratic characters. Analytic inequalities below invoke the Dirichlet GRH statements certified by [independent checks in Sutherland's log](https://math.mit.edu/~drew/grh/). The inequality does not assume GRH for general number fields; the only Dedekind zeta functions used are those of Q and quadratic fields, where ζ_K=ζ L(χ_D). This is an application of confirmed external mathematics, not a new proof of GRH or a certificate of positivity.

## Explicit signed majorant and Gaussian smoothing

For real x>=3 put Ψ_χ(x)=Σ_(n<=x) Λ(n)χ(n) and Z_χ(x)=Ψ_χ(x)−e_χ x, where e_χ=1 for the primitive conductor-one character, otherwise 0. For real u=log x, define P_(d,q)(u) using [Grenié–Molteni, Corollaries 1.2–1.3](https://arxiv.org/pdf/1312.4463):
```
x>=100:    P_(d,q)=(u/(2π)+2)log q +(u²/(8π)+2)d.
3<=x<100:  w=log(18.8)+u−2log u;
           P_(d,q)=(w/(2π)+2.3)log q +(w²/(8π)+1.3)d+.3u+14.6.
```
For q=1 use P_(1,1). For a nonprincipal primitive quadratic character of fundamental discriminant D and q=|D|, use P_χ=P_(2,q)+P_(1,1). Indeed, equality of logarithmic Euler derivatives gives Ψ_K=Ψ+Ψ_χ, including ramified prime powers, so the difference is bounded by the sum of the two prime-ideal errors. Thus |Z_χ(x)|<=sqrt(x)P_χ(log x) across the whole tested range.

For a signed lag δ let L=log N, g(u)=exp[−(u−δ)^2/(4σ²)], h(x)=x^(−1/2)g(log x), and
```
J_δ = ∫_N^∞ h(x) dx
    = exp(δ/2+σ²/4) σ sqrt(π) erfc((L−δ−σ²)/(2σ)).
```
For the weighted prime tail R_δ=Σ_(n>N) Λ(n)χ(n)h(n), Stieltjes integration by parts gives
```
R_δ−e_χ J_δ = − Z_χ(N) h(N) −∫_N^∞ Z_χ(x) h'(x) dx.
```
The endpoint is Z_χ(N) for the strict n>N tail; the far endpoint is zero by Gaussian decay. Substitution x=e^u then proves
```
|R_δ−e_χ J_δ|
 <= |Z_χ(N)| N^(−1/2) g(L)
    + ∫_L^∞ P_χ(u) |1/2 + (u−δ)/(2σ²)| g(u) du.
```
In the integrand the sqrt(x) discrepancy exactly cancels x^(−1/2). Thus there is no exp(δ/2) size penalty in the error centered on the kernel, unlike the previous unsigned bound with all positive weights. For x>=100 the integral splits at u=δ−σ² into polynomial-times-Gaussian moments of degree at most three; derivatives of exp and erfc give closed antiderivatives or interval-ready recurrences. Below 100 the logarithms can be enclosed over a finite interval. Numerical code here uses quadrature, not a certified implementation.

Add the signed-lag bounds for ±δ times sqrt(π)σ in the coordinate envelope. For nonprincipal χ we take the pointwise minimum of this and the preceding unsigned envelope, centered at the same truncated matrix. For q=1, **recenter** the truncated prime matrix by subtracting sqrt(π)σ(J_δ+J_(-δ)); the old and new radii then have different centers. Do not simply drop its main term, or compare its new radius with an unchanged raw pencil. This correction handles only the prime sum; it is distinct from the pole term.

## Actual numerical contrast at the previous benchmark parameters

Independent JS replay uses the same 90 quick-profile and 30 deep matrix parameter cases as the previous entry (N=262144 in the deep group). Center extent 6 and historical pole omitted, even for q=1; no positivity interpretation for the pole-free principal model. It computes ψ at the finite boundary from primes, checks the explicit discrepancy there, and uses the same parity envelopes and numerical Gram whitening. Magnitudes are floating evaluations of analytically proved formulas, not interval certificates or estimates of actual omitted sums.

- Nonprincipal quick: cancellation shrinks the worst-block unsigned tail allowance **42×–198×** on all 72 cases (upper median about 94×), still 0/72 positivity certificates.
- Nonprincipal deep: **89×–306×** on 24 cases (upper median about 208×), still 0/24 positivity certificates.
- Principal: new residual radius is 169×–1061× smaller in 24 pole-free cases, but this is **after analytic recentering**. Still no positivity certificate.
- Example D=5, n=8, σ=.5, N=250: max-block allowance about 16,003 falls to 238, still much larger than the scale of the observed truncated minimum (about −.54).

This moves the bottleneck from missing prime-sign cancellation to needing a tighter smoothed direct discrepancy and a bound that respects the Gram geometry. Next compare a bound for the whole Gaussian kernel before splitting into coordinate entries, or use local signed prime counts, and validate on the same benchmark before claiming a useful positivity certificate.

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
const rows=[];
for(const D of [1,-3,5,8,13])for(const n of [4,8,16])for(const sig of [.5,1])for(const N of [50,100,250,262144]){
 const [A,B,E,ge]=lag(D,n,sig,N),Z=psi(D,N);
 if(Math.abs(Z)>SQ(N)*Pc(ln(N),D))throw "prefix check";
 const raw=E[0],newE=[],M=[],oldA=A[0]; 
 for(let i=0;i<n;i++){
   const d=12*i/(n-1),[p,j]=cancellation(D,N,d,sig,Z),[v,k]=cancellation(D,N,-d,sig,Z);
   newE.push(SQ(PI)*sig*(p+v));M.push(SQ(PI)*sig*(j+k));
 }
 const env=A.map((_,i)=>A.map((_,j)=>D===1?newE[Math.abs(i-j)]:Math.min(newE[Math.abs(i-j)],raw[Math.abs(i-j)])));
 const recenter=A.map((r,i)=>r.map((a,j)=>a-M[Math.abs(i-j)]));
 let oldTail=0,newTail=0,floor=Infinity,trueTrunc=Infinity;
 for(const sg of [1,-1]){
  const Q=proj(n,sg),Qt=tr(Q),pick=M=>mm(mm(Qt,M),Q),bb=pick(B),absQ=Q.map(r=>r.map(Math.abs));
  const den=eigen(bb)[0],norm=M=>Math.max(...mm(mm(tr(absQ),M),absQ).map(r=>r.reduce((p,q)=>p+q,0)))/den;
  const nt=norm(env);newTail=Math.max(newTail,nt);oldTail=Math.max(oldTail,norm(E));
  const HH=whiten(pick(recenter),bb);
  floor=Math.min(floor,diagBound(HH)-nt);trueTrunc=Math.min(trueTrunc,eigen(HH)[0]);
 }
 rows.push({D,n,sig,N,oldTail,newTail,ratio:oldTail/newTail,floor,trueTrunc,farRatio:raw.at(-1)/newE.at(-1),principalMain:M.at(-1),Z});
}
function stats(rows){
 const m=rows.map(x=>x.ratio).sort((a,b)=>a-b), f=rows.map(x=>x.farRatio).sort((a,b)=>a-b);
 return {n:rows.length,both:[m[0],m[Math.floor(m.length/2)],m.at(-1)],far:[f[0],f[Math.floor(f.length/2)],f.at(-1)],positivity:rows.filter(x=>x.floor>0).length,newTail:[Math.min(...rows.map(x=>x.newTail)),Math.max(...rows.map(x=>x.newTail))]};
}
console.log({nonPrincipalQuick:stats(rows.filter(r=>r.D!==1&&r.N!==q)),nonPrincipalDeep:stats(rows.filter(r=>r.D!==1&&r.N===q)),principal:stats(rows.filter(r=>r.D===1)),rows});

```
