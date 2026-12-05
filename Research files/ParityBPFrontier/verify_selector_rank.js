// Exact finite checks for the selector-pruned parity-BP research frontier.
// Run with Node.js: node verify_selector_rank.js
// Bit masks represent multilinear monomials, BigInt counts preserve path multiplicities,
// and GF(2) coefficient-matrix ranks use exact binary elimination.
function runFrontierProbe() {
  let seed=0x6e624eb7;
  const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
  const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
  const subsets=x=>{const out=[];for(let s=x;;s=(s-1)&x){out.push(s);if(s===0)break}return out};
  const bits=x=>{const r=[];for(let i=0;i<30;i++)if(x>>i&1)r.push(i);return r};
  function matching(v,B){
    const a=v.slice(), E=[];
    while(a.length){
      let found=false;
      for(let i=0;i<a.length;i++){
        const u=a[i],w=a[(i+1)%a.length];
        if((B>>u&1)&&!(B>>w&1)){E.push([u,w]);a.splice(a.indexOf(u),1);a.splice(a.indexOf(w),1);found=true;break}
      }
      if(!found)throw Error("no removable pair");
    }
    return E;
  }
  const pairProduct=(P,E)=>{let out=P;for(const [u,v] of E)out=out.flatMap(x=>[x|(1<<u),x|(1<<v)]);return out};
  function polynomial(n,v){
    const mask=v.reduce((s,i)=>s|(1<<i),0), out=[];
    for(const B of subsets(mask))if(pop(B)*2===v.length)out.push(...pairProduct([B<<n],matching(v,B)));
    return out;
  }
  function rank(P,L,R){
    const rb=bits(R), rows=new Map(),piv=new Map();
    for(const a of P){
      let c=0;for(let j=0;j<rb.length;j++)if(a>>rb[j]&1)c|=1<<j;
      rows.set(a&L,(rows.get(a&L)||0n)^(1n<<BigInt(c)));
    }
    for(let x of rows.values()){
      while(x){const i=x.toString(2).length-1;if(piv.has(i))x^=piv.get(i);else{piv.set(i,x);break}}
    }
    return piv.size;
  }
  function cat(m){let b=1;for(let i=1;i<=m;i++)b=b*(m+i)/i;return b/(m+1)}
  const eqSet=(a,b)=>{const s=new Set(a);return s.size===a.length&&a.length===b.length&&new Set(b).size===b.length&&b.every(x=>s.has(x))};
  const peelResults=[];
  for(const n of [2,4,6,8,10]){
    const all=Array.from({length:n},(_,i)=>i),P=polynomial(n,all),full=(1<<n)-1,seen=new Set(),cache=new Map();
    let states=0,rankChecks=0;
    function walk(v,E,I,O){
      const key=E.map(([a,b])=>a*n+b).sort((a,b)=>a-b).join(",");
      if(seen.has(key))return;seen.add(key);
      const rest=full^(I|O), r=v.length/2;
      const a=P.filter(x=>((x>>n)&I)===I&&((x>>n)&O)===0).map(x=>x&~(I<<n));
      if(!cache.has(rest))cache.set(rest,polynomial(n,v));
      const b=pairProduct(cache.get(rest),E);
      if(!eqSet(a,b))throw Error("peeling identity "+n+" "+key);
      states++;
      for(let orient=0;orient<1<<E.length;orient++){
        let L=rest;for(let j=0;j<E.length;j++)L|=1<<E[j][orient>>j&1];
        const R=(full|(rest<<n))^L;
        if(pop(L)!==pop(R)||rank(a,L,R)!==(2**E.length)*cat(r))throw Error("hybrid rank "+n+" "+key);
        rankChecks++;
      }
      for(let j=0;j<v.length;j++){
        const u=v[j],w=v[(j+1)%v.length];
        walk(v.filter(x=>x!==u&&x!==w),E.concat([[u,w]]),I|(1<<u),O|(1<<w));
      }
    }
    walk(all,[],0,0);
    peelResults.push({n,monomials:P.length,states,rankChecks,selectorRank:rank(P,full,full<<n)});
  }
  function randomDAG(n){
    const full=(1<<n)-1,raw=[],verts=new Set([0,full]);
    for(let k=0;k<8;k++){
      const perm=Array.from({length:n},(_,i)=>i);
      for(let i=n-1;i>0;i--){const j=rnd(i+1);[perm[i],perm[j]]=[perm[j],perm[i]]}
      let u=0,i=0;
      while(i<n){
        const len=Math.min(n-i,1+rnd(3)),newbits=perm.slice(i,i+len);
        const v=newbits.reduce((s,b)=>s|(1<<b),u);
        const l=rnd(4)===0?0:1<<newbits[rnd(newbits.length)];
        raw.push([u,v,l]);verts.add(u);verts.add(v);u=v;i+=len;
      }
    }
    const vs=[...verts].sort((a,b)=>pop(a)-pop(b)||a-b),idx=new Map(vs.map((v,i)=>[v,i]));
    const E=raw.map(([a,b,l])=>[idx.get(a),idx.get(b),l]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
    const U=Array(vs.length).fill(0);
    for(const [u,v,l] of E){if(U[u]&l)throw Error("not syntactically multilinear");U[v]|=U[u]|l}
    return {N:vs.length,E,U};
  }
  function counts(N,E){
    const dp=Array.from({length:N},()=>new Map());dp[0].set(0,1n);
    for(const [u,v,l] of E)for(const [a,c] of dp[u]){
      if(a&l)throw Error("repeated variable");const b=a|l;dp[v].set(b,(dp[v].get(b)||0n)+c);
    }
    return dp[N-1];
  }
  let graphs=0,restrictions=0,rankCuts=0;
  for(let test=0;test<360;test++){
    const nx=2+rnd(4),ny=2+rnd(4),n=nx+ny,full=(1<<n)-1,Y=((1<<ny)-1)<<nx;
    const {N,E,U}=randomDAG(n),P=counts(N,E);
    graphs++;
    for(const I of subsets(Y))for(const O of subsets(Y^I)){
      const Ep=(I&~U[N-1])?[]:E.filter(([u,v,l])=>!(l&O)&&(I&(U[v]&~U[u]))===(l&I)).map(([u,v,l])=>[u,v,l&~I]);
      const actual=counts(N,Ep),exp=new Map();
      for(const [a,c] of P)if((a&I)===I&&!(a&O))exp.set(a&~I,c);
      if(actual.size!==exp.size||[...actual].some(([a,c])=>exp.get(a)!==c))throw Error("exact path multiplicities");
      restrictions++;
      if((restrictions%7)===0){
        const Z=full&~(I|O);let L=0;for(const i of bits(Z))if(rnd(7)<3)L|=1<<i;
        const R=Z^L,k=1+rnd(N-1),cut=new Set(Ep.filter(([u,v])=>u<k&&v>=k).map(e=>e[1]));
        const budget=[...cut].reduce((b,v)=>b+2**(Math.min(pop(U[v]&L),pop(U[v]&R))+Math.min(pop(L&~U[v]),pop(R&~U[v]))),0);
        const poly=[...actual].filter(([a,c])=>c%2n===1n).map(e=>e[0]);
        if(rank(poly,L,R)>budget)throw Error("separator rank budget");
        rankCuts++;
      }
    }
  }
  return {peelResults,graphs,restrictions,rankCuts};
}
console.log(JSON.stringify(runFrontierProbe(), null, 2));
