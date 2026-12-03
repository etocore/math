function bitval(n){if(!n)throw Error('zero valuation');let r=0;for(;n%2===0;n/=2)r++;return r;}
function counts(weights,degree,cut){const d=Array.from({length:degree+1},()=>Array(cut).fill(0n));d[0][0]=1n;
for(const w of weights)for(let k=1;k<=degree;k++)for(let j=w;j<cut;j++)d[k][j]+=d[k-1][j-w];
return Array.from({length:cut},(_,j)=>d.reduce((s,row)=>s+row[j],0n));}
function pivots(X,Y,c){
 const xv=X.map(x=>X.map(y=>x===y?0:bitval(x-y))),yv=Y.map(x=>Y.map(y=>x===y?0:bitval(x-y))),uv=X.map(x=>Y.map(y=>bitval(x-y)));
 const r=new Set(X.keys()),s=new Set(Y.keys()),f=X.map(()=>0),g=Y.map(()=>0),w=[];
 while(r.size&&s.size){
   let min=Infinity,i,j;
   for(const k of r)for(const l of s){const v=c+f[k]+g[l]-uv[k][l];if(v<min){min=v;i=k;j=l;}}
   if(min<(w.at(-1)??0))throw Error('decreasing');
   w.push(min);r.delete(i);s.delete(j);
   for(const x of r)f[x]+=xv[x][i]-uv[x][j];for(const y of s)g[y]+=yv[y][j]-uv[i][y];
 }
 return w;
}
function trial(a,u,i){
 const L=2**a,D=2**(a-i),n=L/2,H=2**(i+1),p=L+1,T=2**i+2*L;
 const h=Math.ceil((L*(2*L-1)+1)/(L*(2*u-2+2**(1-u))));
 let P=p+(h*(u-i)-1)*(a+1-i);for(let j=1;j<=a-i;j++)P+=h*D*j*Math.min(j,u-i)/2**j;
 const Y=Array.from({length:L},(_,j)=>j).filter(j=>(j&(1<<i))===0),X=Y.map(y=>y+T);
 const tiles=Array.from({length:2**i},(_,j)=>Y.filter(x=>x%H===j));
 const acc=w=>{const T=counts(w,n,P),pref=[];let s=0n;for(const t of T){s+=t;pref.push(s);}return T.reduce((r,t,i)=>r+t*pref[P-1-i],0n);};
 let fac=0,N=[];for(let b=0;b<D/2;b++){if(b)fac+=bitval(b);for(let j=0;j<tiles.length;j++)N.push(a+1-i+b+fac);}
 const old=acc(N),tiers=[];let prior=N;
 for(let step=1;step<=tiles.length;step*=2){
 let W=[],source=0,target=0;for(let j=0;j<tiles.length;j+=step){
  const y=tiles.slice(j,j+step).flat();W.push(...pivots(X,y,a+1));source+=y.length*(y.length+1)/2;target+=n*y.length-y.length*(y.length-1)/2;
 }
 W.sort((x,y)=>x-y);
 if(source+target!==n*(n+1)||W.some((v,j)=>v<prior[j]))throw Error('support or tier monotonicity');
 const C=acc(W);tiers.push({step,source,target,ratio:Number(C)/Number(old),count:C.toString()});prior=W;
 }
 return {a,u,i,n,P,tiers};
}
const out=[[6,4,3],[7,5,4],[7,6,5]].map(v=>trial(...v));console.log(out);
