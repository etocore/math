// Run with a trusted, pinned checkout as the only argument. See DistanceFrame.md.
import assert from 'node:assert/strict';
import {aq, d, tables, init, dist, shuffled, read, turns, f} from './range_readout.mjs';

const centers = Array.from({length:12},(_,i)=>{
  const g = aq.makePassDGeom(tables,0,i);
  return [g.xRing,g.yRing,0];
});
function snapshot(geom, tick, words, mode) {
  const sw = turns(tick,aq.PASS_D_CONSTANTS.SWIRL_TURN_DT_F);
  const om = turns(tick,geom.omTdt);
  return Array.from({length:13},(_,i)=>{
    const word = i===12 ? words[6]&255 : (words[i>>1] >>> (16*(i%2)))&65535;
    const sig = tables.sigLam[i];
    const lb = mode==='mirror' ? f(1-sig) : mode==='zero' ? 0 : sig;
    const p = aq.encodePassDWord(word,256,8,tables.sigPsi[i],lb,om,sw,geom,tables);
    return [p.xw,p.yw,p.zl];
  });
}

const stats = {oneLostMin:1,twoLostMin:1,frames:0,rawPositive:0,rawNegative:0,min:1,max:-1,
  mirroredMax:-1,zeroMaxAbs:0,swappedMaxError:0,allSeedRows:0,abstentions:0};
const seen = new Set();
for (let s=0;s<5;++s) for (let i=0;i<12;++i) {
  const g = aq.makePassDGeom(tables,s,i);
  const row = (12*s+i)%32;
  seen.add(row);
  const words = init.slice(7*row,7*row+7);
  const C = centers[i];
  const near = centers.filter(x=>x!==C).sort((a,b)=>dist(C,a)-dist(C,b)).slice(0,2);
  for (let t=1;t<=900;++t) {
    const [A,B] = shuffled([...near]);
    const lengths = [dist(C,A),dist(C,B),dist(A,B)];
    const ranges = mode => shuffled(snapshot(g,t,words,mode).map(p=>[dist(p,C),dist(p,A),dist(p,B)]));
    const rows = ranges('base');
    const rays = [];
    const score = read(lengths,rows,8,rays);
    const rev = read([lengths[1],lengths[0],lengths[2]],rows.map(([c,a,b])=>[c,b,a]).reverse());
    stats.swappedMaxError = Math.max(stats.swappedMaxError,Math.abs(score+rev));
    // Only the oracle knows indices. Positive selects the first candidate.
    const expected = centers[(i+11)%12];
    const sign = A===expected ? 1 : -1;
    // Exhaustive single and double losses. No tag identities needed.
    let sx=0,sy=0,sh=0,sk=0;
    for (const [x,y] of rays) { sx+=x; sy+=y; sh+=x*x-y*y; sk+=2*x*y; }
    for (let j=0;j<13;++j) {
      const [a,b] = rays[j];
      const x=sx-a, y=sy-b, h=sh-(a*a-b*b), k=sk-2*a*b;
      stats.oneLostMin = Math.min(stats.oneLostMin,sign*(2*x*y*h-(x*x-y*y)*k)/12**3);
      for (let l=0;l<j;++l) {
        const [p,q] = rays[l];
        const u=x-p,v=y-q;
        stats.twoLostMin = Math.min(stats.twoLostMin,
          sign*(2*u*v*(h-(p*p-q*q))-(u*u-v*v)*(k-2*p*q))/11**3);
      }
    }
    const raw = sign*read(lengths,rows,0);
    if (raw>0) ++stats.rawPositive;
    if (raw<0) ++stats.rawNegative;
    stats.min = Math.min(stats.min,sign*score);
    stats.max = Math.max(stats.max,sign*score);
    const opposite = sign*read(lengths,ranges('mirror'));
    const zero = Math.abs(read(lengths,ranges('zero')));
    stats.mirroredMax = Math.max(stats.mirroredMax,opposite);
    stats.zeroMaxAbs = Math.max(stats.zeroMaxAbs,zero);
    if (zero<0.001) ++stats.abstentions;
    ++stats.frames;
    // Base trajectory only. The other two observations hold the payload fixed.
    aq.stepPassDFib200Packed13(words,0,0,t-1,g,tables);
  }
}
stats.allSeedRows = seen.size;
console.log(JSON.stringify(stats,null,2));
assert(stats.oneLostMin>0.001 && stats.twoLostMin>0.001);
assert(stats.min>0.001 && stats.mirroredMax< -0.001);
assert(stats.swappedMaxError<1e-10 && stats.allSeedRows===32);
assert.equal(stats.abstentions,stats.frames);
assert(stats.rawPositive && stats.rawNegative);
