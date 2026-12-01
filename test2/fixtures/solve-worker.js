// Compiles and solves a posted definition off the main thread, posting back the whole result (see
// test2/portability.test.js). Run on its own (node --test reads every file under test/ once this
// is test/fixtures/), it does nothing.
import { parentPort, workerData } from 'node:worker_threads';
import { compile } from '../../src2/index.js';

if (parentPort) {
  const device = compile(workerData.def);
  let r = device.solve();
  for (const V of workerData.steps) r = device.solve({ from: r, V: { right: V } });
  parentPort.postMessage(r);
}
