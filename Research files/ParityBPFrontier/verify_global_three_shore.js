// Run with Node.js: node verify_global_three_shore.js
function verifyGlobal(){
 function H(V,memo){
  let mask=V.reduce((s,i)=>s|1<<i,0);
  if(memo.has(mask))return memo.get(mask);
  let out=new Set([0,mask]);
  if(V.length>=2){let n=V.length,k=Math.floor(n/2);
   for(let i=0;i<n;i++){
    let J=Array.from({length:k},(_,j)=>V[(i+j)%n]).sort((a,b)=>a-b),jm=J.reduce((s,v)=>s|1<<v,0);
    let K=V.filter(v=>!(jm>>v&1));
    for(let A of H(J,memo))out.add(A);
    for(let A of H(K,memo))out.add(jm|A);
   }
  }
  memo.set(mask,out);return out;
 }
 function d(w,m){return w.reduce((s,x,j)=>s+((m>>j&1)?x:0),0)}
 function check(w,system,h){
  let D=w.reduce((s,x)=>s+x,0),lo=Math.min(0,D),hi=Math.max(0,D),N=w.length,full=(1<<N)-1;
  let reachable=new Set([0]);
  for(let i=0;i<N;i++){
   let nxt=new Set();
   for(let U of reachable)for(let j=0;j<N;j++)if(!(U>>j&1)){
    let W=U|1<<j;if(!system.has(W))continue;
    let s=d(w,W);if(s>=lo-h&&s<=hi+h)nxt.add(W);
   }
   reachable=nxt;
  }
  if(!reachable.has(full))throw Error("no chain "+w);
 }
 let tested=0,sz=[];
 for(let n=1;n<=9;n++){
  const V=Array.from({length:n},(_,i)=>i),sys=H(V,new Map()),h=Math.ceil(Math.log2(n));
  for(let code=0;code<3**n;code++){
   let a=code,w=[];for(let i=0;i<n;i++){w.push(a%3-1);a=Math.floor(a/3)}
   check(w,sys,h);tested++;
  }
  sz.push({n,sets:sys.size});
 }
 function matchColor(C){
  let V=C.map((_,i)=>i),pairs=[];
  while(V.length){
   let cnt=[0,0,0];for(let j of V)cnt[C[j]]++;
   if(Math.max(...cnt)>V.length/2)throw Error("invalid remaining counts");
   let major=cnt.findIndex(x=>x===V.length/2),found=-1;
   for(let i=0;i<V.length;i++){let u=V[i],v=V[(i+1)%V.length];if(C[u]!==C[v]&&(major<0||C[u]===major||C[v]===major)){found=i;break}}
   if(found<0)throw Error("no pair");
   let u=V[found],v=V[(found+1)%V.length];pairs.push([Math.min(u,v),Math.max(u,v)]);
   V=V.filter(x=>x!==u&&x!==v);
  }
  let B=new Set(pairs.map(p=>p[0])),R=C.map((_,i)=>i),out=[];
  while(R.length){let i=R.findIndex((u,j)=>B.has(u)&&!B.has(R[(j+1)%R.length]));if(i<0)throw Error("no selector match");
   let u=R[i],v=R[(i+1)%R.length];out.push([Math.min(u,v),Math.max(u,v)].join(","));R=R.filter(x=>x!==u&&x!==v);}
  if(out.sort().join(";")!==pairs.map(p=>p.join(",")).sort().join(";"))throw Error("selector mismatch");
  let c=[0,0,0];for(let [u,v] of pairs){if(C[u]===C[v])throw Error("monochrome");c[C[u]+C[v]-1]++}
  if(c.some(x=>x!==C.length/6))throw Error("wrong triangle counts");
 }
 let colors=0;
 for(let n of [6,12]){
  let m=n/3,C=Array(n).fill(0),k=[m,m,m];
  function rec(i){if(i===n){matchColor(C);colors++;return}
    for(let a=0;a<3;a++)if(k[a]){k[a]--;C[i]=a;rec(i+1);k[a]++}}
  rec(0);
 }
 let intervalChecks=0,threshold=null,cert=[];
 for(let a=1;a<=500;a++){
  let n=6*a,N=2*n,m=3*a,M=2**Math.ceil(Math.log2(N)),p=[0,0,0];
  function update(z,delta){if(z%2===0)p[Math.floor((z/2)/(2*a))]+=delta}
  for(let j=0;j<n;j++)update(j,1);
  for(let i=0;i<N;i++){
   if(p.reduce((s,x)=>s+x,0)!==m)throw Error("middle layer size");
   let q=p.map(x=>2*a-x);
   if(Math.max(...p)+Math.max(...q)<2*a+Math.ceil(3*a/2))throw Error("interval obstruction");
   intervalChecks++;
   update(i,-1);update((i+n)%N,1);
  }
  let size=BigInt(N)*BigInt(M),ex=3*Math.ceil(a/2);
  let fails=size**4n<2n**BigInt(ex);
  if(fails&&threshold===null)threshold=a;
  if([50,100,200,500].includes(a))cert.push({a,data:n,copies:M,middleUpper:Number(size),exponent:`${ex}/4`,fails});
 }
 function goodCount(g){
  const [a,b,c]=g,N=a+b+c,cap=Math.floor(N/2),W=(b+1)*(c+1),Z=c+1;
  let all=Array((a+1)*W).fill(0n),good=Array(all.length).fill(0n);
  all[0]=good[0]=1n;
  for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)for(let k=0;k<=c;k++){
   if(i+j+k===0)continue;let s=i*W+j*Z+k;
   for(let step of [i?W:0,j?Z:0,k?1:0])if(step){all[s]+=all[s-step];good[s]+=good[s-step]}
   if(Math.max(i,j,k)+Math.max(a-i,b-j,c-k)>cap)good[s]=0n;
  }
  return {g,total:all.at(-1).toString(),good:good.at(-1).toString(),atLeastHalf:good.at(-1)*2n>=all.at(-1)};
 }
 return {tested,sz,colors,intervalChecks,threshold,cert,balancedOrders:[1,2,3,4,5,10,20,30].map(a=>goodCount([2*a,2*a,2*a])),unevenOrders:[[20,20,10],[24,20,16],[28,28,8],[40,32,28]].map(goodCount)};
}
console.log(JSON.stringify(verifyGlobal(),null,2));
