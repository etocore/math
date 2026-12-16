import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {mkdtempSync,readFileSync,rmSync,writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';

const file=name=>fileURLToPath(new URL(name,import.meta.url));
const read=name=>JSON.parse(readFileSync(file(name),'utf8'));
for(const [source,sha] of Object.entries(read('source-blobs.json'))) {
  const bytes=readFileSync(file('upstream/'+source));
  assert.equal(createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex'),sha,source);
}
const dir=mkdtempSync(join(tmpdir(),'aquarius-verify-'));
function run(script,args=[]) {
  return execFileSync(process.execPath,[file(script),...args],{cwd:dir,encoding:'utf8'});
}
function reproduce(name,script,args) {
  const actual=JSON.parse(run(script,args));
  assert.deepEqual(actual,read(name+'.json'),'Fresh execution differs from '+name+'.json');
  console.log('Fresh execution matched '+name+'.json');
  return actual;
}
try {
  process.stdout.write(run('disc-tests.mjs'));
  const first=reproduce('depth1','run.mjs',['1','32','2']);
  const baseline=reproduce('depth2','run.mjs',['2','32','2']);
  const changed=reproduce('perturb-depth2','run.mjs',['2','32','2','1']);
  const serialReference=join(dir,'depth1-fresh.json');
  writeFileSync(serialReference,JSON.stringify(first));
  const multi=reproduce('parallel','parallel.mjs',[serialReference]);
  assert.deepEqual(baseline.instancesByLevel,[1,32,1024]);
  assert.equal(baseline.allChecksPassed,true);
  assert.equal(changed.allChecksPassed,true);
  assert.deepEqual(multi.rootHistory,first.rootHistory);
  assert.equal(baseline.rootHistory.length,2);assert.equal(changed.rootHistory.length,2);
  for(let i=0;i<2;i++) {
    const a=baseline.rootHistory[i],b=changed.rootHistory[i];
    assert.deepEqual([a.root,b.root],[[69,70],[52,55]][i]);
    assert.notEqual(a.rootChildPorts[0],b.rootChildPorts[0]);
    assert.deepEqual(a.rootChildPorts.slice(1),b.rootChildPorts.slice(1));
  }
  console.log('Fresh serial, perturbed and threaded traces and child isolation verified.');
} finally {rmSync(dir,{recursive:true,force:true})}
