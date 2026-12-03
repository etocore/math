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
function evaluate(a,u,i,t,tight){
const L=2**a,D=L/2**i,H=2**(i+1),T=t+2*L,p=L+1;
const h=Math.ceil(3*L/u),nh=Math.ceil((L*(2*L-1)+1)/(L*(2*u-2+2**(1-u))));
let P0=p+(nh*(u-i)-1)*(a+1-i);for(let d=1;d<=a-i;d++)P0+=nh*D*d*Math.min(d,u-i)/2**d;
const P=tight?P0:p+8*h*D+8*L*(a+1),mask=(1n<<BigInt(P))-1n;
const w0=a+1-i,w1=w0+1,span=L+1;
let C=I;for(let z=-L;z<L;z++)C=M(C,Q(BigInt(T-z),BigInt(z?-z:1)));
const ker=(x,y)=>residue(M(C,Q(1n,BigInt(T-y+x))),P);
const key=(i,j)=>i*span+j;
const ops={mul:0,weightDrops:0,joinMul:0};
function multiply(a,b){const c=new Map();for(const [i,x] of a)for(const [j,y] of b){
  const k=i+j,w=w0*Math.floor(k/span)+w1*(k%span);
  if(w>=P){ops.weightDrops++;continue;}
  ops.mul++;const z=((c.get(k)??0n)+x*y)&mask;if(z)c.set(k,z);else c.delete(k);
 }return c;}
const groups=[];
for(let g=0;g<2;g++){
 const y0=g*2**i,local=(1-g)*2**i;
 let arr=[],direct=[];
 const rows=Array.from({length:L},(_,x)=>x).filter(x=>(x>>i&1)===g);
 for(let j=0;j<2;j++){
  const col=local+H*j;
  const linear=x=>{const z=ker(x,y0),o=ker(x,y0+H);return new Map([[0,ker(x,col)],[span,z],[1,(o-z)&mask]].filter(k=>k[1]!==0n));};
  const invlin=p=>{const q=new Map([...p].map(([i,x])=>[i,(-x)&mask]));q.set(0,(1n+(q.get(0)??0n))&mask);if(!q.get(0))q.delete(0);return q;};
  const x0=linear(rows[0]),x1=linear(rows[1]),same=multiply(x0,x1);
  for(const [k,v] of multiply(invlin(x0),invlin(x1))){const z=((same.get(k)??0n)+v)&mask;if(z)same.set(k,z);else same.delete(k);}
  let f=same;
  for(const x of rows.slice(2)){const l=linear(x);let bit=+(local+H-x===2**i);f=multiply(f,bit?l:invlin(l));}
  arr.push(f);const dir=[];
  for(let k=0;k<2;k++){
   const d=x=>(ker(x,col)+ker(x,y0+H*k))&mask;
   const v0=d(rows[0]),v1=d(rows[1]);let val=(v0*v1+(1n-v0)*(1n-v1))&mask;
   for(const x of rows.slice(2)){const z=d(x);val=(val*(local+H-x===2**i?z:1n-z))&mask;}
   dir.push(val);
  }direct.push(dir);
 }
 groups.push({arr,direct});
}
let exact=0n,sum=0n;for(let j=0;j<2;j++)for(let k=0;k<2;k++)exact=(exact+groups[0].direct[j][k]*groups[1].direct[k][j])&mask;
for(let f=0;f<2;f++)for(let g=0;g<2;g++){
 const get=(grp,a,b)=>{const z=[];const keys=new Set([...grp.arr[0].keys(),...grp.arr[1].keys()]);
 for(const k of keys)if(+(k%span!==0)===a){const v=((grp.arr[1].get(k)??0n)+(b?0n:grp.arr[0].get(k)??0n))&mask;if(v)z.push({w:w0*Math.floor(k/span)+w1*(k%span),v});}return z;};
 const A=get(groups[0],f,g),B=get(groups[1],g,f),size=Math.min(P,L*w1+1);
 const bsum=Array(size).fill(0n);for(const b of B)if(b.w<size)bsum[b.w]=(bsum[b.w]+b.v)&mask;
 for(let k=1;k<size;k++)bsum[k]=(bsum[k]+bsum[k-1])&mask;
 for(const a of A)if(a.w<P){const q=bsum[Math.min(P-1-a.w,size-1)];if(q){ops.joinMul++;sum=(sum+a.v*q)&mask;}}
}
if(sum!==exact)throw Error('direct mismatch');
return {P,ops,out:sum};
}
const results=[];
for(const [a,u,i,ts] of [[5,4,3,[-24,-8,8,24]],[6,5,4,[-48,-16,16,48]],[7,6,5,[-96,-32,32,96]]]){
for(const t of ts){const s=Date.now(),old=evaluate(a,u,i,t,false),m=Date.now(),now=evaluate(a,u,i,t,true),end=Date.now();if(old.out% (1n<<BigInt(now.P))!==now.out)throw Error('budget mismatch');
results.push({a,t,P:[old.P,now.P],mul:[old.ops.mul+old.ops.joinMul,now.ops.mul+now.ops.joinMul],drops:now.ops.weightDrops,ms:[m-s,end-m]});}}
console.log(results);
