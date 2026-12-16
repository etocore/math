import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {createRuntime} from './machine.mjs';
const [depth=1,width=32,rounds=2,perturb=0]=process.argv.slice(2).map(Number);
for(const n of [depth,width,rounds,perturb]) assert(Number.isSafeInteger(n));
assert(depth>=0 && rounds>0 && width>=32 && width<=96 && width%32===0);
assert(perturb===0 || perturb===1);
const {nativeSlots,createNode,publicPort,deliver,begin,finish}=createRuntime(width);
const levels=Array.from({length:depth+1},()=>[]);
let nextId=0;
function build(level,boundary) {
  const id=nextId++;
  const delta=perturb && level===depth && levels[level].length===0 ? 1 : 0;
  const node=createNode(id,boundary,delta);
  levels[level].push(node);
  const slots=nativeSlots(id);
  node.children=level===depth ? [] : slots.map(b=>build(level+1,b));
  node.slots=level===depth ? slots : [];
  return node;
}

const root=build(0,null);
const all=levels.flat();
assert.equal(new Set(all.map(n=>n.cpu.ramJunctions.q.buffer)).size,all.length);
assert.equal(new Set(all.map(n=>n.cpu.signals.buffer)).size,all.length);
assert.equal(new Set(all.map(n=>n.cpu.romU11.biasTheta.buffer)).size,all.length);
const summary=[], snapshots=createHash('sha256');
let observations=0,passCalls=0,feedbackChecks=0;
for(let t=0;t<rounds;t++) {
  for(const n of all) begin(n);
  const pending=[];
  for(let level=depth;level>=0;level--) {
    for(const n of levels[level]) {
      const nested=n.children.length>0;
      const slots=nested?n.children.map(publicPort):n.slots;
      const expect=nested?n.children.map(ch=>ch.expectedPublic):n.slots.map(b=>b[4]);
      const {advanced,visible}=await finish(n,slots,expect,
        i=>nested?publicPort(n.children[i])[4]:n.slots[i][4]);
      passCalls++; observations+=width; snapshots.update(Buffer.from(visible));
      for(let i=0;i<width;i++) {
        if(nested) pending.push([n.children[i],advanced[i]]);
        else n.slots[i][4]=advanced[i];
      }
    }
  }
  for(const [n,value] of pending) {deliver(n,value); feedbackChecks++}
  const ports=root.children.map(n=>publicPort(n)[4]);
  summary.push({round:t+1,root:publicPort(root)[4],rootChildPorts:ports});
}
const cpuCycles=all.reduce((s,n)=>s+n.cpu.cycles,0);
for(const n of all) assert(n.cpu.verifyAllJunctionsA10().passed);
const results={sourceCommit:'274bd2b9a1f4435cca674fa5fd362c18f35e5f34',
 depth,width,rounds,perturbFirstLeaf:perturb,instancesByLevel:levels.map(l=>l.length),
 machines:all.length,compositeParticleSlots:all.length-1,
 primitiveLeafSlots:levels[depth].length*width,upstreamParticlePasses:passCalls,
 AQ8RCycles:cpuCycles,observationsCopiedAndCleared:observations,
 parentToChildWrites:feedbackChecks,observationDigest:snapshots.digest('hex'),
 rootHistory:summary,allChecksPassed:true};
console.log(JSON.stringify(results,null,2));
