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
function nu(x,p){let n=0;if(x===0n)throw Error('duplicate');while(x%p===0n){n++;x/=p;}return n;}
function minima(X,Y,p,scale){
 const items=[...X.map(x=>[x,0]),...Y.map(x=>[x,1])];
 const key=(a,b)=>(a*(Y.length+1)+b);
 const put=(M,a,b,z)=>{const k=key(a,b),old=M.get(k);if(old===undefined||old>z)M.set(k,z);};
 function tree(S,parent){
  if(S.length===1)return new Map([[0,0],[S[0][1]?1:Y.length+1,0]]);
  let h=Infinity;for(let i=0;i<S.length;i++)for(let j=0;j<i;j++)h=Math.min(h,nu(S[i][0]-S[j][0],p));
  const bins=new Map(),modulus=p**BigInt(h+1);
  for(const x of S){const k=mod(x[0],modulus);if(!bins.has(k))bins.set(k,[]);bins.get(k).push(x);}
  let dp=new Map([[0,0]]);
  for(const bin of bins.values()){const out=new Map();for(const [k,x] of dp)for(const [l,y] of tree(bin,h))
    put(out,Math.floor(k/(Y.length+1))+Math.floor(l/(Y.length+1)),k%(Y.length+1)+l%(Y.length+1),x+y);dp=out;}
  for(const [k,score] of dp){const a=Math.floor(k/(Y.length+1)),b=k%(Y.length+1);dp.set(k,score+(h-parent)*((a-b)**2-a-b)/2);}
 return dp;}
 const z=tree(items,0);return Array.from({length:Math.min(X.length,Y.length)+1},(_,k)=>z.get(key(k,k))+scale*k);
}
function determinant(R){if(!R.length)return I;let out=Z;for(let i=0;i<R[0].length;i++){const x=M(R[0][i],determinant(R.slice(1).map(row=>row.filter((_,j)=>j!==i))));out=A(out,i%2?N(x):x);}return out;}
function subsets(n,k){return Array.from({length:2**n},(_,x)=>x).filter(x=>x.toString(2).replace(/0/g,'').length===k).map(x=>Array.from({length:n},(_,i)=>i).filter(i=>x>>i&1));}
let seed=342997;const rn=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>12;};
let minors=0;for(let it=0;it<128;it++){
 const p=it%2?2n:3n,n=2+it%3,m=2+(it>>2)%3;
 const pts=new Set();while(pts.size<n+m)pts.add(BigInt(rn()%101-50));const A0=[...pts],X=A0.slice(0,n),Y=A0.slice(n),scale=Math.max(...X.flatMap(x=>Y.map(y=>nu(x-y,p))))+it%3;
 const a=minima(X,Y,p,scale);for(let k=1;k<a.length;k++){let best=Infinity;for(const I0 of subsets(n,k))for(const J of subsets(m,k)){
  const d=determinant(I0.map(i=>J.map(j=>Q(p**BigInt(scale),X[i]-Y[j]))));
  best=Math.min(best,nu(d[0],p)-nu(d[1],p));minors++;
 }if(best!==a[k])throw Error('minor DP');}
}
const arch=minima([9n,11n],[0n,2n],2n,3);
if(arch.join(',')!=='0,3,8')throw Error('archive');
console.log({minors, matrices:128, arch});
