// Warm a factor and the storage action before entering Arnoldi's iteration loop.
// Count typed-array constructions between its start/end hooks, excluding setup,
// projected QR, polishing and profile publication.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { stability } from '../src2/stability.js';
import { salt, diode } from './slice-fixtures.js';

test('2,000 blocks: Arnoldi uses no new typed arrays per iteration', (t) => {
  for (const [name, definition, shifts] of [
    ['salt', salt({ V: 0, grid: { hmin: 0.5e-9, hmax: 0.5e-9 } }), [0]],
    ['diode', { ...diode({ Va: 0.3 }), grid: { minCells: 1000 } }, [0, { re: 0, im: 1e9 }]], // (2,001 nodes: 2,000 blocks with its face's ties shared)
  ]) {
    const model = compile(definition), { state, ok, reason } = solve(model, null);
    assert.ok(ok, reason);
    assert.ok(model.layout.sizes.length >= 2000);
    const options = { shifts, modes: 4, dimension: 36 };
    const warm = stability(model, state, options);
    assert.ok(warm.ok, warm.reason);
    const native = [Float64Array, Int32Array, Uint8Array, Uint32Array];
    let iterating = false, count = 0, steps = 0, result;
    function traceArnoldi(event) {
      iterating = event.phase === 'start';
      if (!iterating) steps += event.steps;
    }
    const durations = [];
    for (let k = 0; k < 3; k++) {
      const start = performance.now();
      const measured = stability(model, state, options);
      durations.push(performance.now() - start);
      assert.ok(measured.ok, measured.reason);
    }
    durations.sort((a, b) => a - b);
    try {
      for (const Constructor of native) {
        globalThis[Constructor.name] = new Proxy(Constructor, {
          construct(target, args, newTarget) {
            if (iterating) count++;
            return Reflect.construct(target, args, newTarget);
          },
        });
      }
      result = stability(model, state, { ...options, traceArnoldi });
    } finally {
      for (const Constructor of native) globalThis[Constructor.name] = Constructor;
    }
    assert.ok(result.ok, result.reason);
    assert.equal(count, 0);
    assert.ok(steps >= 16);
    t.diagnostic(`${name}: ${model.layout.sizes.length} blocks, ${steps} Krylov steps, ${result.modes.length} modes, ${(durations[1] / result.modes.length).toFixed(1)} ms per mode`);
  }
});
