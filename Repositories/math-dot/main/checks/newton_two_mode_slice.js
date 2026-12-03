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
const results=[];
function packet(a,u,i){
const L=2**a,M0=L,D=L/2**i,b=D/2-1,H=2**(i+1),t=2**i,T=t+2*L,p=M0+1;
const h=Math.ceil(3*M0/u),nh=Math.ceil((M0*(2*L-1)+1)/(L*(2*u-2+2**(1-u))));
const old=p+8*h*D+8*M0*(a+1);
let neu=p+(nh*(u-i)-1)*(a+1-i);
for(let d=1;d<=a-i;d++)neu+=nh*D*d*Math.min(d,u-i)/2**d;
const mask=(1n<<BigInt(old))-1n;
let Common=I;for(let z=-L;z<L;z++)Common=M(Common,Q(BigInt(T-z),BigInt(z?-z:1)));
let factorial=1n;for(let j=1;j<=b;j++)factorial*=BigInt(j);
const w=a+1-i+b+v(factorial);
const grp=[];
let direct=[1n,1n];
for(let g=0;g<2;g++){
 const y0=g*2**i, same=y0+H*b,other=(1-g)*2**i+H*b;
 let coeff=[1n];
 let sumChecked=1n;
 for(let x=0;x<L;x++)if(((x>>i)&1)===g){
   const l=residue(M(Common,Q(1n,BigInt(T-other+x))),old);
   const bit=+(other-x===t);
   const k=bit?l:(1n-l)&mask; if((k&1n)!==1n)throw Error('constant not odd');
   let prod=1n;for(let j=0;j<=b;j++)prod*=BigInt(T-y0+x-H*j);
   let q=residue(M(Common,Q(factorial*BigInt(H)**BigInt(b),prod)),old);
   if(!bit)q=(-q)&mask;
   const tmp=Array(coeff.length+1).fill(0n);
   for(let j=0;j<coeff.length;j++){
      tmp[j]=(tmp[j]+coeff[j]*k)&mask;
      tmp[j+1]=(tmp[j+1]+coeff[j]*q)&mask;
   }
   coeff=tmp;sumChecked=(sumChecked*(k+q))&mask;
 }
 if((coeff.reduce((x,y)=>x+y,0n)&mask)!==sumChecked)throw Error('slice value');
 grp.push(coeff);
}
let oldN=0,newN=0,oldBudget=0,newBudget=0, oldSum=0n,newSum=0n,bareSum=0n;
let neuMask=(1n<<BigInt(neu))-1n;
for(let j=0;j<grp[0].length;j++)for(let k=0;k<grp[1].length;k++){
const product=(grp[0][j]*grp[1][k])&mask, wt=w*(j+k);
if(wt>=old&&product!==0n)throw Error('old weight');
if(wt>=neu&&(product&neuMask)!==0n)throw Error('new weight');
if(wt<old){oldBudget++;oldSum=(oldSum+product)&mask;oldN+=+(product!==0n);}
if(wt<neu){newBudget++;newSum=(newSum+product)&neuMask;newN+=+((product&neuMask)!==0n);}
bareSum=(bareSum+product)&mask;
}
if(oldSum!==bareSum||newSum!==(oldSum&neuMask))throw Error('sum');
return {a,u,i,old,neu,w,oldBudget,newBudget,oldN,newN};
}
for(const [a,u,i] of [[6,4,0],[6,4,3],[7,5,4],[7,6,5],[8,5,4]])results.push(packet(a,u,i));
console.log(results);
