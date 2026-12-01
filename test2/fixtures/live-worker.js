// driftlet/worker's thread in a Node worker (test2/worker.test.js, test2/live.test.js): src2's
// worker-thread.js served on worker_threads' parentPort, as a module Worker serves its own scope. Run
// on its own (node --test reads every file under test/ once this is test/fixtures/), it does nothing.
import { parentPort } from 'node:worker_threads';
import { serve } from '../../src2/worker-thread.js';

if (parentPort) serve({ postMessage: (m) => parentPort.postMessage(m), addEventListener: (type, fn) => parentPort.on(type, (data) => fn({ data })) });
