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
function run(a,i,P,t,choices,method){
const L=2**a,H=2**(i+1),T=t+2*L,span=L+1,md=1n<<BigInt(P),mask=md-1n;
let C=I;for(let z=-L;z<L;z++)C=M(C,Q(BigInt(T-z),BigInt(z?-z:1)));
const W=(x,y)=>residue(M(C,Q(1n,BigInt(T+x-y))),P);
const ops={row:0,join:0,setup:0};
function factor(rows,ys){
 const A=rows.map(x=>ys.map(y=>W(x,y)));
 if(method==='newton')return {src:[[1n,1n],[0n,1n]], tar:A.map(([x,y])=>[x,(y-x)&mask]),w:[a+1-i,a+2-i]};
 const src=[],tar=A.map(()=>[]),w=[],R=A.map(row=>[...row]),remaining=new Set(R.keys()),columns=new Set([0,1]);
 while(columns.size){
   let min=P,r,c;for(const x of remaining)for(const y of columns)if(R[x][y]&&v(R[x][y])<min){min=v(R[x][y]);r=x;c=y;}
   if(min===P)break;const den=1n<<BigInt(min),n=md/den,ip=inv(R[r][c]/den,n);
   const f=ys.map((_,j)=>columns.has(j)? (R[r][j]/den*ip)%n:0n);
   const g=rows.map((_,j)=>remaining.has(j)?R[j][c]:0n);
   src.push(f);for(let j=0;j<rows.length;j++)tar[j].push(g[j]);w.push(min);
   columns.delete(c);remaining.delete(r);
   for(const j of remaining)for(const k of columns){R[j][k]=(R[j][k]-g[j]*f[k])&mask;ops.setup++;}
 }
 return {src,tar,w};
}
const G=[0,1].map(g=>{
 const rows=Array.from({length:L},(_,x)=>x).filter(x=>(x>>i&1)===g),y0=g*2**i,local=(1-g)*2**i;
 return {rows,y0,local,fac:factor(rows,[y0,y0+H])};
});
function lit(p,b){return b?p:[(1n-p[0])&mask,...p.slice(1).map(x=>(-x)&mask)];}
function child(g,loc,src){
 const {rows,y0,local,fac}=g;
 const Zs=fac.src.map(xs=>xs.reduce((s,z,i)=>src>>i&1?(s+z)&mask:s,0n));
 const weights=Zs.map((z,i)=>z?fac.w[i]+v(z):P);
 if(weights.length!==2)throw Error('precision for rank2 control');
 const wk=k=>weights[0]*Math.floor(k/span)+weights[1]*(k%span);
 const pol=(j,bit)=>{const x=rows[j];const h=( (loc&1?W(x,local):0n)+(loc&2?W(x,local+H):0n) )&mask;return lit([h,...fac.tar[j].map((c,i)=>c*Zs[i]&mask)],bit);};
 const map=p=>new Map(p.map((x,i)=>[[0,span,1][i],x]).filter(([,x])=>x));
 function mul(A,B){const C=new Map();for(const [i,x] of A)for(const [j,y] of B){const k=i+j;if(wk(k)>=P)continue;ops.row++;
    const q=((C.get(k)??0n)+x*y)&mask;if(q)C.set(k,q);else C.delete(k);}
 return C;}
 let p=mul(map(pol(0,0)),map(pol(1,0)));
 for(const [k,x] of mul(map(pol(0,1)),map(pol(1,1)))){const y=((p.get(k)??0n)+x)&mask;if(y)p.set(k,y);else p.delete(k);}
 for(let j=2;j<rows.length;j++){let bit=+(local+H-rows[j]===2**i);p=mul(p,map(pol(j,bit)));}
 let direct=1n;const row=x=>((loc&1?W(x,local):0n)+(loc&2?W(x,local+H):0n)+(src&1?W(x,y0):0n)+(src&2?W(x,y0+H):0n))&mask;
 const u0=row(rows[0]),v0=row(rows[1]);direct=(u0*v0+(1n-u0)*(1n-v0))&mask;
 for(let j=2;j<rows.length;j++){const x=rows[j],d=row(x);direct=(direct*(local+H-x===2**i?d:1n-d))&mask;}
 const bins=Array(P).fill(0n);for(const [k,z] of p)bins[wk(k)]=(bins[wk(k)]+z)&mask;
 if(bins.reduce((x,y)=>(x+y)&mask,0n)!==direct)throw Error('direct child');return {bins,direct};
}
let sum=0n,goal=0n,nonzero=0;
for(const c of choices)for(const d of choices){
 const A=child(G[0],c,d),B=child(G[1],d,c);let p=0n,seen=0n;
 const s=[];for(let k=0;k<P;k++){seen=(seen+B.bins[k])&mask;s.push(seen);}
 for(let k=0;k<P;k++)if(A.bins[k]&&s[P-1-k]){p=(p+A.bins[k]*s[P-1-k])&mask;ops.join++;}
 if(p!==((A.direct*B.direct)&mask))throw Error('matched pair');
 nonzero+=+(p!==0n);sum=(sum+p)&mask;goal=(goal+A.direct*B.direct)&mask;
}
if(sum!==goal)throw Error('direct joint');return {sum,ops,nonzero};
}
const out=[];
for(const [a,i,P] of [[5,3,107],[6,4,174],[7,5,308]])for(const [label,patterns] of [['sparse',[1,2]],['includes-dense',[1,2,3]]]){
 const t=2**i;const old=run(a,i,P,t,patterns,'newton'),neu=run(a,i,P,t,patterns,'pivot');
 if(old.sum!==neu.sum)throw Error('basis mismatch');
 out.push({a,i,P,label,old:old.ops,neu:neu.ops,nonzero:[old.nonzero,neu.nonzero]});
}
console.log(out);
