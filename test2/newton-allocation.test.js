// The steady Newton iteration and branch's corrector step: what each makes per iteration once warm.
// Typed arrays are counted by a Proxy on their constructors (as the other allocation tests do), by
// difference between two runs that differ only in how many iterations they take; the heap retained
// across many iterations is measured after a full collection (node --expose-gc).
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve, newton } from '../src2/steady.js';
import { coldStart } from '../src2/start.js';
import { branch } from '../src2/branch.js';
import { diode } from './slice-fixtures.js';

const typed = ['Float64Array', 'Int32Array', 'Uint8Array', 'Float32Array', 'Uint32Array'];
function counted(fn, where = null) {
  let constructed = 0;
  const natives = typed.map((name) => [name, globalThis[name]]), limit = Error.stackTraceLimit;
  Error.stackTraceLimit = 64; // (deep enough to see the frame asked for)
  try {
    for (const [name, Native] of natives) {
      globalThis[name] = new Proxy(Native, {
        construct(target, args, newTarget) {
          if (!where || where(new Error().stack)) constructed++;
          return Reflect.construct(target, args, newTarget);
        },
      });
    }
    const result = fn();
    return { constructed, result };
  } finally {
    for (const [name, Native] of natives) globalThis[name] = Native;
    Error.stackTraceLimit = limit;
  }
}
const collect = () => { globalThis.gc(); globalThis.gc(); return process.memoryUsage().heapUsed; };

test('steady Newton: one typed array per iteration (its law residuals, the iterate\'s own), and no heap kept', { skip: !globalThis.gc }, (t) => {
  // a cold start with steps held to 0.05 thermal units: many full iterations of the same kind
  const model = compile({ ...diode({ Va: 0.3 }), grid: { minCells: 200 } }), start = coldStart(model, model.driveSample({}));
  const run = (maxIterations) => newton(model, start, {}, { maxStep: 0.05, maxIterations });
  run(5);
  const a = counted(() => run(20)), b = counted(() => run(40));
  const iterations = b.result.diagnostics.iterations - a.result.diagnostics.iterations;
  assert.equal(iterations, 20);
  // (before: 7, the row floors' two scratch arrays twice, measure()'s limits, and −F for the right-hand
  // side; now measure()'s law residuals alone, kept by the iterate and its trial apart)
  assert.equal((b.constructed - a.constructed) / iterations, 1, `typed arrays per iteration (${a.constructed} for 20, ${b.constructed} for 40)`);
  // (the heap rises ~0.5 MB while the code warms and then falls back: warm it first. A slot-sized
  // array kept per iteration would be ~4.8 MB over these 1000)
  for (let k = 0; k < 10; k++) run(200);
  const before = collect();
  for (let k = 0; k < 5; k++) run(200);
  const heap = collect() - before;
  assert.ok(heap < 512 * 1024, `heap kept over 1000 iterations: ${heap} B`);
  t.diagnostic(`${model.layout.n} slots: ${(b.constructed - a.constructed) / iterations} typed array per iteration, ${heap} B kept over 1000 iterations`);
});

test('branch\'s corrector: no typed array per corrector step (its point\'s identities, once at convergence, aside), and no heap kept', { skip: !globalThis.gc }, (t) => {
  const model = compile(diode()), s = solve(model, null);
  assert.ok(s.ok, s.reason);
  branch(model, s.state, { terminal: 'left', to: 0.2, stability: false });
  // typed arrays made inside correct(): under its frame, not under the identities it judges once at
  // convergence nor the state it returns (correctorState). Before: 10.7 per corrector step, islandsOf's
  // four row arrays at every evaluation, the damped step's copy of δ, the identities' copy of it, and
  // correct()'s own scratch per call. (Plan buffers are made once per plan: 2 here, allowed.)
  const { constructed, result } = counted(() => branch(model, s.state, { terminal: 'left', to: 0.5, stability: false }),
    (stack) => stack.includes('at correct (') && !stack.includes('at identitiesAt (') && !stack.includes('at correctorState ('));
  assert.ok(result.ok, result.reason);
  assert.ok(result.diagnostics.corrector > 50, `${result.diagnostics.corrector} corrector steps`);
  assert.ok(constructed <= 2, `typed arrays in ${result.diagnostics.corrector} corrector steps: ${constructed}`);
  for (let k = 0; k < 3; k++) branch(model, s.state, { terminal: 'left', to: 0.5, stability: false });
  const before = collect();
  for (let k = 0; k < 3; k++) branch(model, s.state, { terminal: 'left', to: 0.5, stability: false });
  const heap = collect() - before;
  assert.ok(heap < 512 * 1024, `heap kept over three traces: ${heap} B`);
  t.diagnostic(`${result.diagnostics.corrector} corrector steps, no typed array in them; ${heap} B kept over three traces`);
});
