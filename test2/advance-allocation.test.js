import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { sample, stepNewton } from '../src2/step-newton.js';
import { stepEquation } from '../src2/step-equation.js';
import { storagePlan } from '../src2/storage.js';
import { isomers } from './slice-fixtures.js';

test('transient Newton reuses its typed-array storage at 2,000 blocks', { skip: !globalThis.gc }, (t) => {
  const def = isomers({ muA: 0, muB: 0, cA: 0.75, cB: 0.75, V: 0 });
  def.grid = { minCells: 1999 };
  const model = compile(def);
  assert.equal(model.layout.sizes.length, 2000);
  const opts = { maxIterations: 24, stepTol: 1e-9, levelTol: 2e-14, rowTol: 2e-13, balanceTol: 1e-8 };
  const diagnostics = { iterations: 0, factorizations: 0, conservationError: 0 };
  const newton = stepNewton(model, opts, diagnostics);
  const equation = stepEquation(model, model.drive(), storagePlan(model), opts, diagnostics);
  let old = sample(model), next = sample(model);
  const initialized = advance(model, null, {}, { t1: 0 });
  assert.ok(initialized.ok, initialized.reason);
  old.u.set(initialized.state.u); old.uLo.set(initialized.state.uLo);
  equation.use(old, null, 1e-4, 0);
  assert.equal(newton(equation, old), null);

  function run(n) {
    for (let k = 0; k < n; k++) {
      next.u.set(old.u); next.uLo.set(old.uLo);
      equation.use(old, null, 1e-4, 0);
      const why = newton(equation, next);
      if (why) return why;
      const swap = next;
      next = old;
      old = swap;
    }
    return null;
  }
  const collect = () => { globalThis.gc(); globalThis.gc(); return process.memoryUsage(); };
  assert.equal(run(300), null);
  performance.now();
  const previous = diagnostics.iterations, before = collect(), start = performance.now();
  assert.equal(run(100), null);
  const elapsed = performance.now() - start, after = collect();
  assert.equal(diagnostics.iterations - previous, 100);
  const heap = after.heapUsed - before.heapUsed, buffers = after.arrayBuffers - before.arrayBuffers;
  assert.equal(buffers, 0, 'no retained array buffers after warm-up');
  assert.ok(heap < 64 * 1024, `retained heap delta ${heap} B`);
  let constructed = 0, reason;
  const constructors = ['Float64Array', 'Int32Array', 'Uint8Array'].map((name) => [name, globalThis[name]]);
  try {
    for (const [name, Native] of constructors) {
      globalThis[name] = new Proxy(Native, {
        construct(target, args, newTarget) {
          constructed++;
          return Reflect.construct(target, args, newTarget);
        },
      });
    }
    reason = run(100);
  } finally {
    for (const [name, Native] of constructors) globalThis[name] = Native;
  }
  assert.equal(reason, null);
  assert.equal(constructed, 0, 'no typed-array constructor calls on the warmed path');
  t.diagnostic(`100 Newton iterations and BE steps, ${(elapsed / 100).toFixed(3)} ms/step, heap delta ${heap} B, array buffer delta ${buffers} B, typed-array constructors ${constructed}`);
});
