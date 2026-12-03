const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const Q=(x,y=1n)=>{if(y<0n){x=-x;y=-y;}const d=gcd(x,y);return [x/d,y/d];};
const A=(p,q)=>Q(p[0]*q[1]+q[0]*p[1],p[1]*q[1]);
const N=p=>[-p[0],p[1]];
const M=(p,q)=>Q(p[0]*q[0],p[1]*q[1]);
const pow=(p,n)=>Q(p[0]**BigInt(n),p[1]**BigInt(n));
const Z=Q(0n),I=Q(1n);
const v=x=>{let n=0;x=BigInt(x);while(x&&x%2n===0n){x/=2n;n++;}return n;};
const mod=(x,m)=>((x%m)+m)%m;
function inv(x,m){let [a,b,c,d]=[mod(x,m),m,1n,0n];while(b){const q=a/b;[a,b,c,d]=[b,a%b,d,c-q*d];}if(a!==1n)throw Error('nonunit');return mod(c,m);}
function residue(q,k){if(k<=0||q[1]%2n===0n)throw Error('nonintegral');let m=1n<<BigInt(k);return mod(q[0]*inv(q[1],m),m);}
function add(p,q){return Array.from({length:Math.max(p.length,q.length)},(_,i)=>A(p[i]??Z,q[i]??Z));}
function mul(p,q,k=p.length+q.length-1){const r=Array(Math.min(k,p.length+q.length-1)).fill(Z);for(let i=0;i<p.length;i++)for(let j=0;j<q.length&&i+j<r.length;j++)r[i+j]=A(r[i+j],M(p[i],q[j]));return r;}
function shift(p,t,alpha){let out=[Z];for(let i=p.length-1;i>=0;i--)out=add(mul(out,[Q(t),Q(alpha)]),[p[i]]);return out;}
const valuation=q=>q[0]===0n?Infinity:v(q[0])-v(q[1]);
const same=(p,q)=>p[0]===q[0]&&p[1]===q[1];
const div=(p,q)=>Q(p[0]*q[1],p[1]*q[0]);
let matrices=0,pivots=0,entries=0,supports=0,strict=0;
for(let a=3;a<=6;a++)for(let i=0;i<=a-2;i++)for(const t0 of [-1,1,3])for(const zeta of [1,2]){
 const L=2**a,H=2**(i+1),t=t0*2**i;
 if(t< -L||t>=L)continue;
 const T=t+2*L*zeta,q=Math.min(L/H,8),n=q,m=Math.max(2,q-(zeta-1));
 let C=I;for(let j=-L;j<L;j++)C=M(C,Q(BigInt(T-j),BigInt(j?-j:1)));
 const X=Array.from({length:n},(_,j)=>BigInt(T+H*j)),Y=Array.from({length:m},(_,j)=>BigInt(H*j));
 const f=Array(n).fill(I),g=Array(m).fill(I),K=X.map(x=>Y.map(y=>div(C,Q(x-y))));
 const B=X.map(()=>Y.map(()=>Z));
 let fac=1n;
 for(let k=0;k<Math.min(n,m);k++){
  if(k)fac*=BigInt(k);
  const E=(i,j)=>div(M(C,M(f[i],g[j])),Q(X[i]-Y[j]));
  const D=E(k,k),bound=a+1+v(zeta)-i+2*k+2*v(fac);
  if(valuation(D)!==bound)throw Error('pivot');
  const U=Y.map((_,j)=>j<k?Z:div(E(k,j),D)),V=X.map((_,j)=>j<k?Z:div(E(j,k),D));
  if([...U,...V].some(x=>valuation(x)<0))throw Error('nonintegral');
  for(let j=0;j<m;j++){if((U[j][0]!==0n)!==(j>=k))throw Error('support');supports++;}
  for(let i=0;i<n;i++)for(let j=0;j<m;j++)B[i][j]=A(B[i][j],M(D,M(V[i],U[j])));
  for(let j=k+1;j<n;j++)f[j]=M(f[j],Q(X[j]-X[k],X[j]-Y[k]));
  for(let j=k+1;j<m;j++)g[j]=M(g[j],Q(Y[j]-Y[k],Y[j]-X[k]));
  strict+=+(bound>a+1+v(zeta)-i+k+v(fac));pivots++;
 }
 for(let j=0;j<n;j++)for(let k=0;k<m;k++){if(!same(K[j][k],B[j][k]))throw Error('reconstruction');entries++;}
 matrices++;
}
console.log({matrices,pivots,entries,supports,strict});
