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
function prepare(a,u,m,exact){
 const L=2**a,alpha=BigInt(2*L);
 const S=Array.from({length:2*L},(_,i)=>i-L);
 const old=Math.ceil(3*m/u);
 const h=exact?Math.ceil((m*(2*L-1)+1)/(L*(2*u-2+2**(1-u)))):old;
 const pts=S.filter(t=>t&&v(t)<u);
 const rows=pts.map(t=>{
   const i=v(t),q=h*(u-i);
   let E=I,U=[I];
   for(const z of pts)if(z!==t){
     const k=h*(u-v(z)), d=BigInt(t-z);
     E=M(E,pow(Q(BigInt(-z),d),k));
     const beta=Q(alpha,d); const seq=[I];
     for(let j=1;j<q;j++)seq.push(M(M(seq[j-1],N(beta)),Q(BigInt(k+j-1),BigInt(j))));
     U=mul(U,seq,q);
   }
   const w=Q(BigInt(-t),alpha),coeff=[];
   for(let j=0;j<q;j++){let s=Z;for(let k=0;k+j<q;k++)s=A(s,M(U[k]??Z,pow(w,k+j)));coeff.push(M(E,s));}
   const loss=x=>x[0]===0n?0:Math.max(0,v(x[1])-v(x[0]));
   const lambda=Math.max(...coeff.map(loss));
   if(lambda!==loss(coeff[q-1]))throw Error('top coefficient not sharp');
   return {t,q,coeff,lambda,guard:exact?lambda:8*h*(L/2**i)+8*m*(a+1)};
 });
 if(rows.reduce((r,x)=>r+x.q,0)<=m*(2*L-1))throw Error('insufficient jets');
 return {rows,S,alpha};
}
function deformed(S,m,left,right){
 const c0=S.filter(t=>t).reduce((p,t)=>p*BigInt(-t),1n);
 const W=Array.from({length:m},(_,x)=>Array.from({length:m},(_,y)=>{
   let r=[Q(1n,c0)];for(const t of S)if(t!==y-x)r=mul(r,[Q(BigInt(-t)),I]);return r;
 }));
 let F=[Z];
 for(let X=0;X<2**m;X++)if(right(X))for(let Y=0;Y<2**m;Y++)if(left(Y)){
   let term=[I];
   for(let x=0;x<m;x++){
     let g=[Z];for(let y=0;y<m;y++)if(X&(1<<y))g=add(g,W[x][y]);
     if(!(Y&(1<<x)))g=add([I],g.map(N));
     term=mul(term,g);
   }
   F=add(F,term);
 }
 return F;
}
const pc=x=>x.toString(2).replace(/0/g,'').length;
const cases=[
 [(x)=>pc(x)%2===0,(x)=>pc(x)<=1],
 [(x)=>!!(x&1),(x)=>pc(x)%2===1],
 [(x)=>x!==0,(x)=>x===0||x===3],
 [(x)=>(x&3)!==3,(x)=>!!(x&1)||pc(x)===1],
];
const stats={families:0,pairedRuns:0,sharpPerturbations:0,oldJets:0,newJets:0,oldPayloadBits:0,newPayloadBits:0};
for(let a=1;a<=2;a++)for(let u=1;u<=a;u++)for(let m=2;m<=Math.min(3,2**a);m++){
 const old=prepare(a,u,m,false),neu=prepare(a,u,m,true);
 stats.families++;
 for(const [left,right] of cases){
  const f=deformed(neu.S,m,left,right);
  let count=0n;for(let x=0;x<2**m;x++)if(left(x)&&right(x))count++;
  if(f[0][0]!==count||f[0][1]!==1n)throw Error('direct');
  for(const p of [3,8]){
   for(const [r,key] of [[old,'old'],[neu,'new']]){
    let z=Z;
    for(const {t,q,coeff,guard,lambda} of r.rows){
     const F=shift(f,BigInt(t),r.alpha);
     for(let j=0;j<q;j++)z=A(z,M(coeff[j],Q(residue(F[j]??Z,p+guard))));
     stats[key+'Jets']+=q;stats[key+'PayloadBits']+=q*(p+guard);
     if(key==='new'){
      const d=M(coeff[q-1],Q(1n<<BigInt(p+lambda-1)));
      if(residue(d,p)!==(1n<<BigInt(p-1)))throw Error('one fewer bit did not fail');
      if(residue(M(d,Q(2n)),p)!==0n)throw Error('full guard failed');
      stats.sharpPerturbations++;
     }
    }
    if(residue(z,p)!==count%(1n<<BigInt(p)))throw Error('incorrect recovery');
   }
   stats.pairedRuns++;
  }
 }
}
console.log(stats);
