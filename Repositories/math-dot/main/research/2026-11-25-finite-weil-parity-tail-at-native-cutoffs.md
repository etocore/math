# Finite-Weil tail bound at native cutoffs: exact extension, negative benchmark

Baseline: [finite-Weil chapter 14](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/paper/14_certified_prime_tail.md), [assembly](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/finite_weil/weil_operator.py), [quick profile](https://github.com/etocore/finite-Weil/blob/2567605735e27e7fd11e464a34e8e31fc9a0e1b7/experiments/run.py). The previous block certificate was independent of this model. This pass uses the model's actual kernels, center range, discriminants, cutoff, dimension and width values and preserves the quick sweep's omitted zeta pole convention.

## Exact uniform extension to every integer N>=2

For a signed lag δ let f(x)=(log x)/sqrt(x) exp(−(log x−δ)^2/(4σ²)). Its log derivative in u=log x>0 is 1/u−1/2−(u−δ)/(2σ²); that expression is strictly decreasing from positive infinity to negative infinity. The unique peak is at x_*=exp(u_*), where
```
u_*=(δ−σ² + sqrt((σ²−δ)^2+8σ²))/2.
```
For continuous nonnegative unimodal f tending to zero and integrable on [N,∞), the trapezoid on any unit interval exceeds the integral there by at most half the variation on it: at every interior point t, the difference from the average of its two endpoint values in absolute value is at most half their summed variations through t. Sum these inequalities and let the upper endpoint tend to infinity. The trapezoid sum is f(N)/2+Σ_(n>N) f(n); total variation is 2 max_[N,∞) f−f(N). Therefore
```
Σ_(n>N) f(n) <= ∫_N^∞ f(x) dx + f(max(N,x_*))−f(N).
```
The integral is the pinned chapter's closed form. Replace each signed-lag summand of its envelope by this expression. This extends the exact prime-tail inequality to every integer N>=2 using the identical absolute prime majorant; when N is after the actual mode the correction is zero. In particular the old requirement log N>=12 for extent six is no longer a validity requirement, but the bound may still be large. No p-adic divisibility from the November RH proof is used or inferred.

## Reflection and generalized spectra

Every original kernel is an even function of the difference of centers: scalar conductor times Gram, cosine gamma, two-sided translations, and optional cosh pole. The analytic matrices are Toeplitz for equal spacing and commute with reversal. Computing a numerical kernel with n distinct lags instead of the n(n+1)/2 upper-triangle entries uses this identity; it is not a measured runtime result or a new fact about Toeplitz matrices.

If E is the nonnegative coordinatewise error envelope and Q_i is an orthonormal parity basis, `|Q_i^T T Q_i| <= |Q_i|^T E |Q_i|` entrywise. Combining its max row sum with the smallest Gram eigenvalue of that parity block gives a rigorous bound formula η_i on the intrinsic tail norm, provided those quantities are rigorously enclosed. This formula deliberately does not assume an even-minus-odd cancellation after absolute values. Subtract each η_i from that block's trace-variance floor separately, then take the smaller floor.

## Outcome, not an interval-certified numerical theorem

Independent Javascript replay below implements the pinned Fourier/digamma form with composite quadrature and a spectral Jacobi check, rather than importing or pretending to run the original SciPy pipeline. Initial conditions match the quick profile: 5 discriminants (1,−3,5,8,13), dimensions (4,8,16), widths (.5,1), cutoffs (50,100,250), symmetric extent 6, pole omitted. All these numerical Gram modes passed the 1e−12 retention test. The analytic parity identity was checked numerically: the full and blocked minima differed by at most 1.8e−12 on those 90 cases and 4.8e−12 on 30 extra cases at N=262144. Refining the gamma quadrature from 1024 to 2048 subintervals changed sampled kernel values by at most 7.6e−15, only a convergence check.

- Block trace floors numerically improved over global trace floors on 90/90 quick and 30/30 deep cases.
- The uncorrected native truncated minima and the parity floors were positive in only 1/90 quick cases and 0/30 deeper cases.
- **No case passed** the tail-adjusted bound for positivity, let alone for λ_min>log q. The estimated max-per-case tail allowances were ~10,177 to 4.66e9 in the quick group, ~3,694 to 1.97e9 in the deep group. These are floating evaluations of a proved upper-bound formula, not measured actual errors or certified numbers.
- Example D=5,n=8,σ=.5,N=262144: intrinsic truncated minimum about −.006672; parity floor nearly matches it (−.006673), but the crude magnitude of the tail allowance is still about 4,116.

The correction fixes a domain-of-validity issue, not the substantive problem. The real next discriminator is to use character-dependent cancellation, stronger Gaussian localization, or a small enough basis/extent where the retained Gram is not overwhelmed by the unsigned long-lag estimate. This negative result cannot be used to reject RH/GRH or any infinite-dimensional positivity statement. No publication or modification of the original project.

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
const rows=[];
for(const D of [1,-3,5,8,13])for(const n of [4,8,16])for(const sig of [.5,1])for(const N of [50,100,250,262144]){
 const [A,B,E,ge]=lag(D,n,sig,N);
 const b=eigen(B);if(b[0]<=1e-12*b.at(-1))throw "retention mismatch";
 const H=whiten(A,B),full=eigen(H)[0],whole=diagBound(H),threshold=ln(Math.abs(D));
 let parity=Infinity,spec=Infinity,tail=0,safe=Infinity;
 for(const sg of [1,-1]){
  const Q=proj(n,sg),Qt=tr(Q),pick=M=>mm(mm(Qt,M),Q),bb=pick(B),HH=whiten(pick(A),bb);
  const ex=eigen(HH)[0],low=diagBound(HH),absQ=Q.map(r=>r.map(Math.abs)),en=mm(mm(tr(absQ),E),absQ);
  const eta=Math.max(...en.map(r=>r.reduce((p,q)=>p+q,0)))/eigen(bb)[0];
  parity=Math.min(parity,low);spec=Math.min(spec,ex);tail=Math.max(tail,eta);safe=Math.min(safe,low-eta);
 }
 rows.push({D,n,sig,N,whole,parity,full,spec,tail,safe,ge,threshold});
}
const diag=(a)=>({n:a.length,parityBetter:a.filter(r=>r.parity>r.whole+1e-8).length,rawPositiveFull:a.filter(r=>r.full>0).length,rawPositiveParity:a.filter(r=>r.parity>0).length,positiveAfterTail:a.filter(r=>r.safe>0).length,aboveLogQ:a.filter(r=>r.safe>r.threshold).length,tailRange:[Math.min(...a.map(r=>r.tail)),Math.max(...a.map(r=>r.tail))],minAgreement:Math.max(...a.map(r=>Math.abs(r.full-r.spec))),gamma:Math.max(...a.map(r=>r.ge))});
console.log({quick:diag(rows.filter(r=>r.N!==q)),deep:diag(rows.filter(r=>r.N===q)),rows});
```
