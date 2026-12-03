function bitval(n){if(!n)throw Error('zero valuation');let r=0;for(;n%2===0;n/=2)r++;return r;}
function counts(weights,degree,cut){const d=Array.from({length:degree+1},()=>Array(cut).fill(0n));d[0][0]=1n;
for(const w of weights)for(let k=1;k<=degree;k++)for(let j=w;j<cut;j++)d[k][j]+=d[k-1][j-w];
return Array.from({length:cut},(_,j)=>d.reduce((s,row)=>s+row[j],0n));}
function paired(a,u,i){const L=2**a,M=L,D=L/2**i,p=M+1,degree=M/2;
const h=Math.ceil(3*M/u),nh=Math.ceil((M*(2*L-1)+1)/(L*(2*u-2+2**(1-u))));
const old=p+8*h*D+8*M*(a+1);
let neu=p+(nh*(u-i)-1)*(a+1-i);
for(let d=1;d<=a-i;d++)neu+=nh*D*d*Math.min(d,u-i)/2**d;
let weights=[],f=0;for(let b=0;b<D/2;b++){if(b)f+=bitval(b);for(let j=0;j<2**i;j++)weights.push(a+1-i+b+f);}
const maximum=weights.at(-1)*M;
const table=counts(weights,degree,Math.min(old,maximum+1));
function accumulate(p){let prefix=[],s=0n;for(const v of table){s+=v;prefix.push(s);}return table.reduce((r,v,j)=>j<p?r+v*prefix[Math.min(p-1-j,table.length-1)]:r,0n);}
const oldN=accumulate(old),newN=accumulate(neu);
if(old>maximum){let z=1n;for(let k=1;k<=degree;k++)z=z*BigInt(weights.length+k)/BigInt(k);if(z*z!==oldN)throw Error('stars/bars check');}
return {a,u,i,M,D,p,h,nh,old,neu,types:weights.length*2,maximum,oldN:oldN.toString(),newN:newN.toString(),fraction:Number(newN)/Number(oldN)};}
const results=[paired(6,4,3),paired(7,5,4),paired(7,6,5),paired(8,5,4)];
console.log(results);
