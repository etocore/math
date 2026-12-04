// Run: node verify_three_shore.js
function verifyThreeShore() {
  function passes(d) {
    const D=d.reduce((s,x)=>s+x.reduce((u,v)=>u+v,0),0);
    const lo=Math.min(0,D),hi=Math.max(0,D);
    const sums=d.map(x=>x.reduce((s,t)=>s+t,0));
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
      let u=sums[i];if(lo<=u&&u<=hi)return true;
      for(const x of d[j]){u+=x;if(lo<=u&&u<=hi)return true;}
    }
    return false;
  }
  let exhaustive=0,random=0;
  for(let a=1;a<=3;a++) {
    const n=6*a;
    for(let m=0;m<(1<<n);m++){
      const d=Array.from({length:3},(_,g)=>Array.from({length:2*a},(_,i)=>m>>(2*a*g+i)&1?1:-1));
      if(!passes(d))throw Error("bipartition counterexample");
      exhaustive++;
    }
  }
  let seed=1937241;const next=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
  for(let a of [10,20,50,100])for(let k=0;k<1000;k++){
    const d=Array.from({length:3},()=>Array.from({length:2*a},()=>next()>>>31?1:-1));
    if(!passes(d))throw Error("random bipartition counterexample");
    random++;
  }
  const certificates=[];
  for(let a=1;a<=30;a++){
    const B=BigInt(6*(2*a+1));
    const fail=B**4n<2n**BigInt(3*a);
    if(a>=10&&!fail)throw Error("expected strict spectral failure");
    if(a===9||a===10||a===20||a===30)certificates.push({a,variables:6*a,upperSupports:Number(B),failure:fail});
  }
  let dimensionChecks=0;
  for(let a=1;a<=100;a++)for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)for(let k=0;k<=2*a;k++){
    const p=[0,0,0];p[i]=2*a;p[j]=k;
    const q=p.map(x=>2*a-x);
    if(6*a-Math.max(...p)-Math.max(...q)!==2*a)throw Error("incorrect price cap");
    dimensionChecks++;
  }
  return {exhaustive,random,dimensionChecks,certificates};
}
console.log(JSON.stringify(verifyThreeShore(),null,2));
