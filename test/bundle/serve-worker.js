// A Node worker serving the driftlet/worker thread at workerData.url (test/bundle/dist.test.js's stand-in
// for a browser's module Worker, which serves its own scope)
import { parentPort, workerData } from 'node:worker_threads';

const { serve } = await import(workerData.url);
serve({ postMessage: (m) => parentPort.postMessage(m), addEventListener: (type, fn) => parentPort.on(type, (data) => fn({ data })) });
