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
function full(a,u,i){
const L=2**a,D=L/2**i,H=2**(i+1),t=2**i,T=t+2*L,p=L+1;
const h=Math.ceil(3*L/u),nh=Math.ceil((L*(2*L-1)+1)/(L*(2*u-2+2**(1-u))));
const old=p+8*h*D+8*L*(a+1);
let neu=p+(nh*(u-i)-1)*(a+1-i);for(let d=1;d<=a-i;d++)neu+=nh*D*d*Math.min(d,u-i)/2**d;
const mask=(1n<<BigInt(old))-1n,sm=(1n<<BigInt(neu))-1n;
const w0=a+1-i,w1=w0+1;
let C=I;for(let z=-L;z<L;z++)C=M(C,Q(BigInt(T-z),BigInt(z?-z:1)));
const ker=(x,y)=>residue(M(C,Q(1n,BigInt(T-y+x))),old);
const groups=[];
for(let g=0;g<2;g++){
 const y0=g*2**i,local=(1-g)*2**i;
 const arr=[[[1n]],[[1n]]], direct=[[1n,1n],[1n,1n]];
 let n=0;
 for(let x=0;x<L;x++)if(((x>>i)&1)===g&&x!==y0){
  const raw=ker(x,y0),one=ker(x,y0+H);
  const Y=+(local+H-x===t);
  const q0=Y?raw:(-raw)&mask,q1=Y?(one-raw)&mask:(raw-one)&mask;
  if(q0%(1n<<BigInt(w0))||q1%(1n<<BigInt(w1)))throw Error('weight');
  for(let j=0;j<2;j++){
   const w=ker(x,local+H*j),k=Y?w:(1n-w)&mask;
   const f=arr[j], next=Array.from({length:n+2},(_,h)=>Array(n+2-h).fill(0n));
   for(let l=0;l<=n;l++)for(let m=0;l+m<=n;m++){
    let z=f[l][m];next[l][m]=(next[l][m]+z*k)&mask;
    next[l+1][m]=(next[l+1][m]+z*q0)&mask;
    next[l][m+1]=(next[l][m+1]+z*q1)&mask;
   }
   arr[j]=next;
   for(let jj=0;jj<2;jj++){const cross=ker(x,y0+H*jj);
       direct[j][jj]=(direct[j][jj]*(Y?w+cross:1n-w-cross))&mask;}
  }
  n++;
 }
 groups.push({arr,direct,n});
}
let reference=0n;for(let j=0;j<2;j++)for(let k=0;k<2;k++)reference=(reference+groups[0].direct[j][k]*groups[1].direct[k][j])&mask;
let sum=[0n,0n],budget=[0,0],nonzero=[0,0];
for(let f=0;f<2;f++)for(let g=0;g<2;g++){
 const get=(grp,active,other)=>{const a=[];for(let l=0;l<=grp.n;l++)for(let m=0;l+m<=grp.n;m++)if(+(m>0)===active){
     const z=(grp.arr[1][l][m]+(other?0n:grp.arr[0][l][m]))&mask;
     a.push({w:w0*l+w1*m,z,v:z?v(z):old});
   }return a;};
 const A=get(groups[0],f,g),B=get(groups[1],g,f),mx=(L-2)*w1;
 const bins=Array(mx+1).fill(0n);
 for(const b of B)bins[b.w]=(bins[b.w]+b.z)&mask;
 for(let j=1;j<bins.length;j++)bins[j]=(bins[j]+bins[j-1])&mask;
 for(let j=0;j<2;j++){
    const P=[old,neu][j],m=[mask,sm][j];
    for(const a of A){
      if(a.w<P)sum[j]=(sum[j]+a.z*bins[Math.min(P-1-a.w,bins.length-1)])&m;
      for(const b of B){if(a.w+b.w<P){budget[j]++;nonzero[j]+=+(a.v+b.v<P);}
        else if(a.v+b.v<P)throw Error('invalid discard');}
    }
 }
}
if(sum[0]!==reference||sum[1]!==(reference&sm))throw Error('whole evaluator');
return {a,u,i,old,neu,budget,nonzero,nonzeroResidual:sum[1]!==0n};
}
const out=[[5,4,3],[6,5,4],[7,6,5],[5,3,0]].map(x=>full(...x));console.log(out);
