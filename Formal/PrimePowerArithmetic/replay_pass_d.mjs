// Node 20+. Supply the root of a trusted aquariuslab/computer checkout.
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import assert from 'node:assert/strict';
const root = process.argv[2];
assert(root, 'Usage: node replay_pass_d.mjs /path/to/computer');
const pinned = {
  "engine/runtime/fixtures/geometry/pass_d_tab_th_f2.bin": "354040dbeccd9132f78b527b23ec709f20c29759",
  "engine/runtime/fixtures/geometry/tables_manifest.json": "0d7cc94da685e1434745e08d99df0972de8c21dd",
  "engine/runtime/kernels/ts/fib200_a10_eval.mjs": "886951956399f99574cf04244a4ca294d1dc1af1",
  "engine/runtime/kernels/ts/geometry_runtime.mjs": "c06c60ddf861c48f498005db2907321b59646447"
};
const data = {};
for (const [path, sha] of Object.entries(pinned)) {
  const bytes = readFileSync(resolve(root, path));
  const git = createHash('sha1').update('blob ' + bytes.length + '\0').update(bytes).digest('hex');
  assert.equal(git, sha, path);
  data[path.split('/').pop()] = bytes;
}
const aq = await import(pathToFileURL(resolve(root, 'engine/runtime/kernels/ts/geometry_runtime.mjs')));
const d = JSON.parse(data['tables_manifest.json']).pass_d;
const buf = data['pass_d_tab_th_f2.bin'];
assert.equal(createHash('sha256').update(buf).digest('hex'), d.bins.tab_th_f2.sha256);
const tables = {
  shellA: Float32Array.from(d.shell_a), shellInvA: Float32Array.from(d.shell_inv_a),
  shellOmTdt: Float32Array.from(d.shell_om_tdt), vesselCos: Float32Array.from(d.vessel_cos),
  vesselSin: Float32Array.from(d.vessel_sin),
  tabThF2: new Float32Array(buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.length))
};
const f = Math.fround;
function turns(t, step) {
  const x = f(f(t) * step);
  return f(x - Math.floor(x));
}
function encode(geom, tick, word) {
  const p = aq.encodePassDWord(word, 256, 8, 0, 0, turns(tick, geom.omTdt),
    turns(tick, aq.PASS_D_CONSTANTS.SWIRL_TURN_DT_F), geom, tables);
  return [p.xw, p.yw, p.zl];
}
let seed = 271828;
function shuffle(items) {
  for (let i = items.length - 1; i > 0; i--) {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    const j = seed % (i+1);
    [items[i], items[j]] = [items[j], items[i]];
  }
  return items;
}
const det = (a,b) => a[0]*b[1] - a[1]*b[0];
const dist2 = (a,b) => (a[0]-b[0])**2 + (a[1]-b[1])**2;
function unit(x,y) {
  const r = Math.hypot(x,y);
  assert(r > 0);
  return [x/r,y/r];
}
// Detector. No word, shell, sector number, timestamps or ordered input.
function read(points, center, ring) {
  const phases = points.map(([x,y,z]) => {
    const X = (x-center[0])/1.6, Y = (y-center[1])/1.6, u = X*X+Y*Y;
    return [unit(X,Y), unit(0.5-u, Math.sqrt(u)*z/0.96)];
  });
  const near = ring.filter(c => c !== center).sort((a,b) => dist2(a,center)-dist2(b,center)).slice(0,2);
  const edges = [];
  let next, minScore = Infinity;
  for (let i=0; i<phases.length; ++i) {
    const [p,m] = phases[i];
    for (let j=0; j<i; ++j) {
      const [q,n] = phases[j];
      const gap = dist2(p,q);
      if (gap <= 0.02**2 || gap >= 0.06**2 || dist2(m,n) >= 0.20**2) continue;
      const score = det(p,q)*det(m,n);
      minScore = Math.min(minScore, Math.abs(score));
      const choices = near.filter(c => det(center,c)*score > 0);
      assert.equal(choices.length, 1);
      if (next) assert.equal(next, choices[0]);
      next = choices[0];
      edges.push([i,j]);
    }
  }
  assert(next && edges.length);
  return {next, edges, minScore};
}
const gcd = (a,b) => b ? gcd(b, a%b) : a;
const vessels = Array.from({length:12}, (_,i) => i);
const centers = vessels.map(i => {
  const g = aq.makePassDGeom(tables, 0, i);
  return [g.xRing,g.yRing];
});
let total = 0, margin = Infinity;
const byShell = [];
for (const [shell, cycles] of d.constants.SHELL_N_TURNS.entries()) {
  let accepted = 0;
  const successors = new Map();
  const repeat = gcd(cycles,6), period = 900/repeat;
  for (const v of vessels) {
    const geom = aq.makePassDGeom(tables, shell, v);
    const ticks = shuffle(Array.from({length:900}, (_,t) => t+1));
    const cloud = ticks.map(t => encode(geom, t, 0x924d));
    for (const [mirror,flipZ] of [[1,1],[-1,1],[1,-1],[-1,-1]]) {
      const ring = centers.map(([x,y]) => [x,mirror*y]);
      const obs = cloud.map(([x,y,z]) => [x,mirror*y,flipZ*z]);
      const result = read(obs, ring[v], shuffle([...ring]));
      assert.equal(result.next, ring[(v-flipZ+12)%12]);
      assert.equal(result.edges.length, 900*repeat);
      for (const [i,j] of result.edges) {
        const gap = Math.abs(ticks[i]-ticks[j]) % period;
        assert(gap === 1 || gap === period-1);
      }
      if (mirror === 1 && flipZ === 1) {
        successors.set(centers[v],centers[ring.indexOf(result.next)]);
        accepted += result.edges.length;
        margin = Math.min(margin, result.minScore);
      }
    }
  }
  // Follow the selected unit from the marked origin. No sector numbers
  // enter the path construction. Numeric indices below are just the oracle.
  const path = [centers[0]];
  while (path.length < 12) path.push(successors.get(path.at(-1)));
  assert.equal(new Set(path).size, 12);
  assert.equal(successors.get(path.at(-1)), path[0]);
  for (const x of centers) for (const y of centers) {
    const a = path.indexOf(x), b = path.indexOf(y);
    const i = centers.indexOf(x), j = centers.indexOf(y);
    assert.equal(path[(a+b)%12],centers[(i+j)%12]);
    assert.equal(path[(a*b)%12],centers[(144-i*j)%12]);
  }
  byShell.push(accepted);
  total += accepted;
}
console.log(JSON.stringify({clouds:60, samples:54000, byShell, total, minAbsScore:margin,
  coordinateVariants:4, orderedArithmeticPairs:720, word:'0x924d', step:'v-1', heightReversed:'v+1'}));
