// Node 20+. Supply the root of a trusted aquariuslab/computer checkout.
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import assert from 'node:assert/strict';
const root = process.argv[2];
assert(root, 'Usage: node <replay script> /path/to/computer');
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

export { aq, d, tables, root, turns, f };
