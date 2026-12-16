import assert from 'node:assert/strict';
import {once} from 'node:events';
import {readFileSync} from 'node:fs';
import {isMainThread,Worker,parentPort,workerData,threadId} from 'node:worker_threads';
import {createRuntime} from './machine.mjs';

const width=32;
const {nativeSlots,createNode,publicPort,deliver,begin,finish}=createRuntime(width);
if(!isMainThread) {
  const local=workerData.map(({id,slot})=>({
    node:createNode(id,slot),slots:nativeSlots(id),published:null
  }));
  parentPort.postMessage({ready:true});
  for await(const [msg] of messages(parentPort)) {
    if(msg.stop) break;
    const reports=[];
    for(const [i,entry] of local.entries()) {
      const {node,slots}=entry;
      if(entry.published) {
        assert.deepEqual(publicPort(node),entry.published);
        deliver(node,msg.commands[i]);
      }
      begin(node);
      const {advanced}=await finish(node,slots,slots.map(b=>b[4]),j=>slots[j][4]);
      for(let j=0;j<width;j++) slots[j][4]=advanced[j];
      assert(node.cpu.verifyAllJunctionsA10().passed);
      entry.published=publicPort(node);
      reports.push({id:node.id,bytes:entry.published,expected:node.expectedPublic});
    }
    parentPort.postMessage({threadId,reports});
  }
  parentPort.close();
} else {
  const root=createNode(0,null),ports=nativeSlots(0),workers=[];
  const groups=Array.from({length:4},(_,k)=>ports.slice(8*k,8*k+8).map((slot,j)=>({slot,id:1+k*8+j})));
  const rootHistory=[],threads=new Set();
  try {
    const ready=groups.map(group=>{
      const w=new Worker(new URL(import.meta.url),{workerData:group}); workers.push(w);
      return once(w,'message');
    });
    await Promise.all(ready);
    let commands=null;
    for(let round=1;round<=2;round++) {
      const pending=workers.map((worker,k)=>{
        const response=once(worker,'message');
        worker.postMessage({commands:commands?.slice(8*k,8*k+8)});
        return response;
      });
      // Root is runnable at the same time as the child threads, before any join.
      begin(root);
      const replies=await Promise.all(pending);
      const children=[];
      for(const [{threadId:tid,reports}] of replies) {
        threads.add(tid);children.push(...reports);
      }
      children.forEach((ch,i)=>assert.equal(ch.id,i+1));
      const held=children.map(ch=>Buffer.from(ch.bytes));
      const result=await finish(root,held,children.map(ch=>ch.expected),i=>held[i][4]);
      commands=result.advanced;
      rootHistory.push({round,root:publicPort(root)[4],rootChildPorts:result.visible});
    }
    const serial=JSON.parse(readFileSync(process.argv[2] ?? new URL('depth1.json',import.meta.url)));
    assert.equal(threads.size,4); assert.deepEqual(rootHistory,serial.rootHistory);
    assert(root.cpu.verifyAllJunctionsA10().passed);
    console.log(JSON.stringify({machines:33,childWorkerThreads:threads.size,
      rootRunsOnMainThread:true,rootHistory,matchedSerial:true},null,2));
  } finally {
    await Promise.all(workers.map(w=>w.terminate()));
  }
}

// The parent sends at most one outstanding command to each worker.
async function* messages(port) {
  while(true) yield await once(port,'message');
}
