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
function calc(a,u,i){
 const L=2**a,D=L/2**i,p=L+1,t=2**i,T=t+2*L,h=Math.ceil((L*(2*L-1)+1)/(L*(2*u-2+2**(1-u))));
 let P=p+(h*(u-i)-1)*(a+1-i);for(let j=1;j<=a-i;j++)P+=h*D*j*Math.min(j,u-i)/2**j;
 const Y=Array.from({length:L},(_,j)=>j).filter(j=>(j&(1<<i))===0),X=Y.map(y=>y+T);
 const S=pivots(X,Y,a+1),N=[];let fac=0;
 for(let b=0;b<D/2;b++){if(b)fac+=bitval(b);for(let j=0;j<2**i;j++)N.push(a+1-i+b+fac);}
 if(N.length!==S.length||N.some((z,i)=>z>S[i]))throw Error('ordering');
 const acc=w=>{const T=counts(w,Y.length,P),pref=[];let s=0n;for(const t of T){s+=t;pref.push(s);}return T.reduce((r,t,i)=>r+t*pref[P-1-i],0n);};
 const old=acc(N),neu=acc(S);
 return {a,u,i,P,N:[N[0],N.at(-1)],S:[S[0],S.at(-1)],old:old.toString(),neu:neu.toString(),fraction:Number(neu)/Number(old) ,evalSupport:[2**i*(D/2)*(D/2+1)/2,Y.length*(Y.length+1)/2]};
}
const out=[[5,4,0],[6,4,3],[7,5,4],[7,6,5],[8,5,4]].map(x=>calc(...x));
console.log(out);
