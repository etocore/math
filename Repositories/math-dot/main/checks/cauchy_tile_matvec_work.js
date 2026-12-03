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
function fixture(a,i,P){
 const L=2**a,H=2**(i+1),t=2**i,T=t+2*L,modulus=1n<<BigInt(P),mask=modulus-1n;
 const S=Array.from({length:L},(_,x)=>x).filter(x=>(x&(1<<i))===0);
 const tiles=Array.from({length:2**i},(_,r)=>S.map((y,j)=>[y,j]).filter(([y])=>y%H===r));
 let C=I;for(let z=-L;z<L;z++)C=M(C,Q(BigInt(T-z),BigInt(z?-z:1)));
 const W=(x,y)=>residue(M(C,Q(1n,BigInt(T+x-y))),P);
 const K=S.map(x=>S.map(y=>W(x,y)));
 const test={oldModes:0,newModes:0,preprocessMult:0,unitInv:0,weights:[]};
 let N=[],D=[];
 const mode=(u,v)=>[u.flatMap((z,i)=>z?[[i,z]]:[]),v.flatMap((z,i)=>z?[[i,z]]:[])];
 for(const tile of tiles){
   for(let b=0;b<tile.length;b++){
     const fact=l=>{let z=1n;for(let k=2;k<=l;k++)z*=BigInt(k);return z;};
     const f=fact(b),y0=tile[0][0];
     const v0=S.map(x=>{let q=1n;for(let j=0;j<=b;j++)q*=BigInt(T+x-y0-H*j);
                  return residue(M(C,Q(f*BigInt(H)**BigInt(b),q)),P);});
     if(!v0.some(Boolean))continue;
     const u0=S.map(y=>{if(y%H!==y0)return 0n;const j=(y-y0)/H;
                  return j>=b?fact(j)/fact(b)/fact(j-b):0n;});
     N.push(mode(u0,v0));test.oldModes++;
   }
   let row=new Set(S.keys()),col=new Set(tile.map(z=>z[1])),R=K.map(x=>x.slice());
   while(row.size&&col.size){
      let mi=P,r,c;
      for(const x of row)for(const j of col){const q=R[x][j];if(q&&v(q)<mi){mi=v(q);r=x;c=j;}}
      if(mi===P)break;
      const md=1n<<BigInt(P-mi),mi2=md-1n,ip=inv(R[r][c]>>BigInt(mi),md);test.unitInv++;
      const u1=S.map((_,j)=>col.has(j)?((R[r][j]>>BigInt(mi))*ip)&mi2:0n);
      const v1=S.map((_,x)=>row.has(x)?R[x][c]:0n);
      D.push(mode(u1,v1));test.newModes++;test.weights.push(mi);
      row.delete(r);col.delete(c);
      for(const x of row)for(const j of col)if(v1[x]&&u1[j]){R[x][j]=(R[x][j]-v1[x]*u1[j])&mask;test.preprocessMult++;}
   }
 }
 const apply=(modes,X)=>{
   let out=S.map(()=>0n),adds=0,muls=0;
   for(const [u,w] of modes){let z=0n;for(const [j,c] of u)if(X[j]){z=(z+c)&mask;adds++;}if(!z)continue;
     for(const [j,c] of w){out[j]=(out[j]+c*z)&mask;muls++;}}
   return {out,adds,muls};
 };
 let seed=1219+a+i+P;const rn=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>16;};
 const sums={dense:[0,0,0,0],sparse:[0,0,0,0],all:[0,0,0,0]};
 let cases=0;
 for(const [kind,num] of [['dense',32],['sparse',32],['all',1]])for(let i=0;i<num;i++){
    const X=S.map(()=>kind==='all'||rn()%32<(kind==='dense'?16:2));
    const direct=K.map(row=>row.reduce((r,z,i)=>X[i]?(r+z)&mask:r,0n));
    const x=apply(N,X),y=apply(D,X);
    if(x.out.some((r,i)=>r!==direct[i])||y.out.some((r,i)=>r!==direct[i]))throw Error('matvec');
    for(const [i,v] of [x.adds,x.muls,y.adds,y.muls].entries())sums[kind][i]+=v;cases++;
 }
 delete test.weights;return {a,i,P,cases,test,sums};
}
const out=[[5,2,8],[6,3,10],[6,3,376],[7,5,308],[5,0,20]].map(t=>fixture(...t));console.log(out);
