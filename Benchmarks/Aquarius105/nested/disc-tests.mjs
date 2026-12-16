import assert from 'node:assert/strict';
import {verifyDisc} from './disc-audit.mjs';
import {executeStackedCapacityV2,packStackedV2Elements} from './upstream/stackedNativeService.ts';

const mods=[251,253,255],count=96;
const elements=Array.from({length:count},(_,i)=>({
  payloadWord:(i*0x10101)>>>0,
  z:[0,250,47][i%3],
  rho:[0,252,102][i%3],phi:[0,254,172][i%3],vessel:i%12
}));
const packed=packStackedV2Elements(elements);
const slots=elements.map((_,i)=>{
  const s=Buffer.alloc(32);s.writeUInt32LE(packed[i],0);
  for(let j=0;j<7;j++) s.writeUInt32LE(packed[count+7*i+j],4*(j+1));
  return s;
});
const out=await executeStackedCapacityV2({backend:'cpu-reference',allowFallback:false,
  inputMode:'caller-packed',packedInputWords:packed,nElements:count,decodeLimit:count,
  retainGeometry:true,exportGeometry:true,useVessel:true,crtModuli:mods,crtDeltas:[17,29,43],
  crtSteps:1n,oddStride:1,fibTicks:1,payloadSeed:0});
verifyDisc(out,slots,mods);
const mutators={
  axial(g){g[2]+=1/mods[0]},
  radial(g){const r=Math.hypot(g[0],g[1]); const k=1+1/(r*mods[1]);g[0]*=k;g[1]*=k},
  angular(g){rotate(g,0,2*Math.PI/mods[2])},
  vessel(g){rotate(g,4,2*Math.PI/12)}
};
function rotate(g,start,angle) {
  const x=g[start],y=g[start+1],c=Math.cos(angle),s=Math.sin(angle);
  g[start]=c*x-s*y;g[start+1]=s*x+c*y;
}
for(const [name,mutate] of Object.entries(mutators)) {
  const geom=out.retainedGeometryFloats.slice();mutate(geom);
  assert.throws(()=>verifyDisc({...out,retainedGeometryFloats:geom},slots,mods),
                /geometry disagrees/,name);
}
// Also change axial geometry and decoded output together, exercising the independent input check.
const geom=out.retainedGeometryFloats.slice();
mutators.axial(geom);
const decoded=out.decodedOutputs.map((d,i)=>i===0?{...d,z:d.z+1}:d);
assert.throws(()=>verifyDisc({...out,decodedOutputs:decoded,retainedGeometryFloats:geom},slots,mods),
              /inverse disagrees/);
console.log('96 clean lanes passed and five injected coordinate faults were rejected.');
