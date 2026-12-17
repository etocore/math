// Shared pinned Pass D fixtures and unsigned range readout.
import { aq, d, tables, root, turns, f } from './pass_d_source.mjs';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
function fixture(key, Type) {
  const spec = d.bins[key];
  const bytes = readFileSync(resolve(root,'engine/runtime/fixtures/geometry',spec.file));
  assert.equal(createHash('sha256').update(bytes).digest('hex'), spec.sha256);
  return new Type(bytes.buffer.slice(bytes.byteOffset,bytes.byteOffset+bytes.length));
}
tables.tabPsiTF2 = fixture('tab_psi_t_f2', Float32Array);
tables.sigPsi = fixture('sig_psi', Float32Array);
tables.sigLam = fixture('sig_lam', Float32Array);
assert.deepEqual(Array.from(tables.sigLam.slice(0,13), t=>(256*t%1)*131072),
  [104571,65904,46550,63880,1532,92181,5394,61574,77776,126063,81974,72564,126812]);
const init = fixture('fib200_init32', Uint32Array);
const dist = (a,b) => (a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2;
let seed = 1024;
function random() {
  seed = (Math.imul(1664525,seed)+1013904223) >>> 0;
  return seed / 2**32;
}
function shuffled(xs) {
  for (let i=xs.length-1;i>0;--i) {
    const j = Math.floor(random()*(i+1));
    [xs[i],xs[j]] = [xs[j],xs[i]];
  }
  return xs;
}

// The readout receives squared ranges only. The two neighbor columns are arbitrary.
// Each row contains ranges to the occupied vessel, candidate A and candidate B.
function read([ca,cb,ab], rows, doublings=8, rays=null) {
  const sumLen = 2*Math.sqrt(2*(ca+cb)-ab);
  const diffLen = 2*Math.sqrt(ab);
  let u=0,v=0,h=0,k=0;
  for (const [c,a,b] of rows) {
    const da = c + ca - a, db = c + cb - b;
    let x = -(da+db)/sumLen, y = (da-db)/diffLen;
    const r = Math.hypot(x,y);
    assert(r>0);
    x /= r; y /= r;
    for (let t=0;t<doublings;t++) [x,y] = [x*x-y*y,2*x*y];
    if (rays) rays.push([x,y]);
    u += x; v += y; h += x*x-y*y; k += 2*x*y;
  }
  return (2*u*v*h - (u*u-v*v)*k) / rows.length**3;
}

export {aq, d, tables, init, dist, shuffled, random, read, turns, f};
