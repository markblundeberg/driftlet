// A module Web Worker that compiles and solves a posted definition and posts back the whole result
// (test2/fixtures/web-worker.html, run by tools/smoke.js in headless Chrome). Anywhere but a
// Worker (node --test reads every file under test/ once this is test/fixtures/) it does nothing.
import { compile } from '../../src2/index.js';

if (typeof WorkerGlobalScope !== 'undefined' && globalThis instanceof WorkerGlobalScope) {
  globalThis.onmessage = ({ data: { def, steps } }) => {
    try {
      const device = compile(def);
      let r = device.solve();
      for (const V of steps) r = device.solve({ from: r, V: { right: V } });
      globalThis.postMessage({ result: r });
    } catch (e) {
      globalThis.postMessage({ error: `${e.name}: ${e.message}` });
    }
  };
}
