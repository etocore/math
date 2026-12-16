import assert from 'node:assert/strict';
import {verifyDisc} from './disc-audit.mjs';
import {assembleAq8r} from './upstream/assembler.ts';
import {Aq8rJunctionMachine} from './upstream/netlist.ts';
import {buildStackedFullPayload,executeStackedCapacityV2} from './upstream/stackedNativeService.ts';

export function createRuntime(width) {
const base=64, record=128, moduli=[251,253,255];
const block=Array.from({length:width},(_,i)=>i);
const observe=i=>['LD R1, [241]', 'LD R2, ['+(record+i)+']',
                  'XOR R2, R1', 'ST R2, ['+(record+i)+']'];
// Reapply the same XOR instructions to undo every receipt before the next round.
const rom=assembleAq8r([
  'LD R0, [2]', 'LD R1, [1]', 'ADD R0, R1', 'ADDI R0, 1', 'ST R0, [2]',
  ...block.flatMap(i=>[...observe(i),'LD R1, [241]','ADD R0, R1']),
  'LDI R3, 127','AND R0, R3','ST R0, ['+(base+4)+']',
  ...block.flatMap(observe),'JMP 0'
].join('\n')).words;
const step=(machine,n)=>{for(let i=0;i<n;i++) machine.stepCycle()};
const seed=i=>(Math.imul(i+1,0x9e3779b1)^0x0619a015)>>>0;
const localInit=id=>(id*29+7)&255;
const cpuBytes=(node)=>node.cpu.ramJunctions.exportBytes();

function extractSlot(batch,i) {
  const words=new Uint32Array(8);
  words[0]=batch[i]; words.set(batch.subarray(width+7*i,width+7*i+7),1);
  const bytes=Buffer.alloc(32);
  for(let j=0;j<8;j++) bytes.writeUInt32LE(words[j],4*j);
  return bytes;
}

function insertSlot(batch,i,bytes) {
  batch[i]=bytes.readUInt32LE(0);
  for(let j=1;j<8;j++) batch[width+7*i+j-1]=bytes.readUInt32LE(j*4);
}


function nativeSlots(id) {
  const payload=buildStackedFullPayload(width,seed(id),moduli,true);
  return block.map(i=>extractSlot(payload,i));
}
function createNode(id,boundary,delta=0) {
  const cpu=new Aq8rJunctionMachine(rom);
  const ownLocal=(localInit(id)+delta)&255;
  cpu.ramJunctions.writeByte(2,ownLocal);
  if(boundary) for(let j=0;j<32;j++) cpu.ramJunctions.writeByte(base+j,boundary[j]);
  return {id,cpu,expectedLocal:ownLocal,expectedPublic:0,feedback:0};
}
function publicPort(n) {return Buffer.from(cpuBytes(n).subarray(base,base+32))}
function deliver(n,value) {n.cpu.ramJunctions.writeByte(1,value); n.feedback=value}
function begin(n) {
  assert.equal(cpuBytes(n)[1],n.feedback);
  n.expectedLocal=(n.expectedLocal+n.feedback+1)&255;
  step(n.cpu,5);
  assert.equal(cpuBytes(n)[2],n.expectedLocal);
}
async function finish(n,slots,expect,reread) {
  const packed=new Uint32Array(8*width);
  for(let i=0;i<width;i++) {
    insertSlot(packed,i,slots[i]);
    assert.equal((slots[i].readUInt32LE(4)&0xfffff),expect[i]);
  }
  const out=await executeStackedCapacityV2({backend:'cpu-reference',allowFallback:false,
    inputMode:'caller-packed',packedInputWords:packed,nElements:width,decodeLimit:width,
    retainGeometry:true,exportGeometry:true,useVessel:true,crtModuli:moduli,crtDeltas:[17,29,43],crtSteps:1n,oddStride:1,fibTicks:1,payloadSeed:0});
  assert.equal(out.resolvedBackend,'cpu-v2-reference');
  verifyDisc(out,slots,moduli);
  for(const k of ['m1InverseErrors','crtInverseErrors','bennettUncomputeErrors']) assert.equal(out.audit[k],0);
  const expectedAdvanced=expect.map((z,i)=>{
    const a=slots[i][0],b=slots[i][1];
    const fib=b+256*((a+b)&255);
    return (z+fib+17)%251;
  });
  const advanced=out.decodedOutputs.map((v,i)=>{
    assert.equal(v.z,expectedAdvanced[i]); return v.z;
  });
  const visible=slots.map(b=>b[4]);
  for(let i=0;i<width;i++) n.cpu.bus.rxQueue.push(visible[i],advanced[i]);
  step(n.cpu,6*width+3);
  const actual=cpuBytes(n);
  assert.deepEqual([...actual.subarray(record,record+width)],visible);
  
  n.expectedPublic=(n.expectedLocal+expectedAdvanced.reduce((s,z)=>s+z,0))&127;
  assert.equal(actual[base+4],n.expectedPublic);
  // Keep source ports stable throughout observe/unobserve.
  for(let i=0;i<width;i++) {
    const source=reread(i);
    assert.equal(source,visible[i]); n.cpu.bus.rxQueue.push(source);
  }
  step(n.cpu,4*width+1);
  const end=n.cpu.snapshot();
  assert.equal(end.pc,0); assert.equal(end.halt,0);
  assert.equal(n.cpu.bus.rxQueue.length,0);
  assert(end.ram.subarray(record,record+width).every(b=>b===0));
  assert.equal(end.ram[base+4],n.expectedPublic);
  return {advanced,visible};
}
return {nativeSlots,createNode,publicPort,deliver,begin,finish};
}
