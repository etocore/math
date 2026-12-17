// Paired Pass D replay with native 12 and regular p-vessel extensions.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { aq,tables,init,dist,shuffled,random,read,turns,f } from './range_readout.mjs';
const spec = JSON.parse(readFileSync(new URL('./phase_geometry.json',import.meta.url)));
const tags = spec.forward_angles.map(k=> (1-k/spec.denominator)%1);
const revised = tables.sigLam.slice();
tags.forEach((v,i)=> { revised[i]=(Math.floor(tables.sigLam[i]*256)+v)/256; });
const report = {offsets:Array.from(revised.slice(0,13)), rings:[]};
function normal() {
  return Math.sqrt(-2*Math.log(1-random()))*Math.cos(2*Math.PI*random());
}
const levels=[0,0.00001,0.0001,0.0003,0.001];
function counts(){return {correct:0,wrong:0,abstain:0};}
function tally(rec,s){rec[s>0.001?'correct':s< -0.001?'wrong':'abstain']++;}
function arm(){return {scores:levels.map(counts),lost7:counts(),min:1,maxRayError:0,roundTrips:0,edges:[]};}
for (const p of [12,...spec.prime_vessels]) {
  const ring={p,frames:p*4500,original:arm(),designed:arm()};
  const range = Array.from({length:p},(_,i)=>i);
  const fixed = p===12?tables:{...tables,
    vesselCos:Float32Array.from(range,i=>Math.cos(2*Math.PI*i/p)),
    vesselSin:Float32Array.from(range,i=>Math.sin(2*Math.PI*i/p))};
  const centers=range.map(i=>{
    const g=aq.makePassDGeom(fixed,0,i);
    return [g.xRing,g.yRing,0];
  });
  for (const i of range) for(let s=0;s<5;++s){
    const C=centers[i], near=centers.filter(q=>q!==C).sort((a,b)=>dist(C,a)-dist(C,b)).slice(0,2);
    const row=(p*s+i)%32, g=aq.makePassDGeom(fixed,s,i);
    const arms=[ring.original,ring.designed].map((rec,k)=>({
      rec, tab:k?{...fixed,sigLam:revised}:fixed, words:init.slice(7*row,7*row+7)}));
    for(let t=1;t<=900;t++){
      const [A,B]=shuffled([...near]), lens=[dist(C,A),dist(C,B),dist(A,B)];
      const sign=A===centers[(i+p-1)%p]?1:-1;
      const ord=shuffled(Array.from({length:13},(_,j)=>j));
      const noise=ord.map(()=>[normal(),normal(),normal()]);
      const om=turns(t,g.omTdt), sw=turns(t,aq.PASS_D_CONSTANTS.SWIRL_TURN_DT_F);
      for(const {rec,tab,words} of arms){
        const rows=ord.map(j=>{
          const word=j===12?words[6]&255:(words[j>>1]>>>(16*(j%2)))&65535;
          const args=[256,8,tab.sigPsi[j],tab.sigLam[j],om,sw,g,tab];
          const pos=aq.encodePassDWord(word,...args);
          assert.equal(aq.decodePassDWord(pos,...args),word);
          ++rec.roundTrips;
          const pt=[pos.xw,pos.yw,pos.zl];
          return [dist(pt,C),dist(pt,A),dist(pt,B)];
        });
        const rays=[];
        const vote=read(lens,rows,8,rays);
        rec.min=Math.min(rec.min,sign*vote);
        tally(rec.scores[0],sign*vote);
        if(s===0 && t===1) rec.edges.push(centers.indexOf(vote>0?A:B));
        tally(rec.lost7, sign*read(lens,rows.slice(0,6)));
        for(let j=0;j<13;j++){
          const phi=sign*2*Math.PI*256*(tab.sigLam[ord[j]]+sw);
          rec.maxRayError=Math.max(rec.maxRayError,Math.hypot(
            rays[j][0]-Math.cos(phi),rays[j][1]-Math.sin(phi)));
        }
        for(let k=1;k<levels.length;k++){
          const perturb=rows.map((r,j)=>r.map((v,m)=>(Math.sqrt(v)+levels[k]*noise[j][m])**2));
          tally(rec.scores[k],sign*read(lens,perturb));
        }
        aq.stepPassDFib200Packed13(words,0,0,t-1,g,tab);
      }
      for(let j=0;j<7;j++) assert.equal(arms[0].words[j],arms[1].words[j]);
    }
  }
  for(const rec of [ring.original,ring.designed]){
    assert.equal(rec.scores[0].correct,ring.frames);
    assert.deepEqual(rec.edges,range.map(i=>(i+p-1)%p));
  }
  assert.equal(ring.designed.lost7.correct,ring.frames);
  report.rings.push(ring);
  console.error(p,ring.designed.min,ring.designed.maxRayError);
}
report.rangeSigma=levels;
console.log(JSON.stringify(report,null,2));
