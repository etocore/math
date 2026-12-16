import assert from 'node:assert/strict';

// Verify the frame actually used by machine.mjs: one Fibonacci tick, zero seed,
// one CRT step, 12 sectors, and the default per-lane optical phase reference.
const tau=2*Math.PI;
const positiveMod=(v,m)=>((v%m)+m)%m;

export function verifyDisc(out,slots,moduli) {
  const [L,R,P]=moduli;
  const geometry=out.retainedGeometryFloats;
  assert(geometry instanceof Float32Array,'missing retained disc geometry');
  assert.equal(geometry.length,6*slots.length);
  assert.equal(out.decodedOutputs.length,slots.length);
  for(let i=0;i<slots.length;i++) {
    const at=6*i;
    const [x,y,z,w,vx,vy]=geometry.subarray(at,at+6);
    assert([x,y,z,w,vx,vy].every(Number.isFinite),'non-finite disc coordinate');
    assert.equal(w,0,'reserved coordinate');
    assert(Math.abs(Math.hypot(vx,vy)-8.4)<1e-5,'vessel ring radius');
    const baseWord=(Math.imul(i,2654435761)+28633115)>>>0;
    const angle=Math.atan2(y,x)/tau-baseWord/(2**32);
    const got=[
      Math.floor(z*L),
      Math.floor((Math.hypot(x,y)-1)*R),
      Math.floor(positiveMod(angle,1)*P),
      positiveMod(Math.round(Math.atan2(vy,vx)*12/tau),12)
    ];
    const slot=slots[i];
    const raw=slot.readBigUInt64LE(4);
    const original=[
      Number(raw&0xfffffn),Number((raw>>20n)&0x3ffffn),
      Number((raw>>38n)&0xfffffn),Number((raw>>58n)&15n)
    ];
    const [a,b]=slot;
    const fib=b+256*((a+b)&255);
    const delta=[fib+17,fib+29,fib+43,5];
    const mods=[L,R,P,12];
    const decoded=out.decodedOutputs[i];
    assert.deepEqual(got,[decoded.z,decoded.rho,decoded.phi,decoded.vessel],
                     'retained geometry disagrees with decoded output at lane '+i);
    const restored=got.map((v,j)=>positiveMod(v-delta[j],mods[j]));
    assert.deepEqual(restored,original,'geometry inverse disagrees with input at lane '+i);
  }
}
