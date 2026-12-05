// driftlet/worker's thread in a Node worker that also reports its own heap (test2/lineage.test.js): as
// live-worker.js, and a message { id, op: 'heap' } is answered here, after a macrotask and two full
// collections, with { id, ok: true, value: bytes } (this isolate's used heap and its external memory,
// a typed array's storage). Run on its own, it does nothing.
import { parentPort } from 'node:worker_threads';
import { getHeapStatistics } from 'node:v8';
import { serve } from '../../src2/worker-thread.js';

if (parentPort) {
  const served = [];
  serve({ postMessage: (m) => parentPort.postMessage(m), addEventListener: (type, fn) => { if (type === 'message') served.push(fn); } });
  parentPort.on('message', async (data) => {
    if (data?.op !== 'heap') { for (const fn of served) fn({ data }); return; }
    await new Promise((resolve) => setImmediate(resolve));
    globalThis.gc?.(); globalThis.gc?.();
    const h = getHeapStatistics();
    parentPort.postMessage({ id: data.id, ok: true, value: globalThis.gc ? h.used_heap_size + h.external_memory : null });
  });
}
