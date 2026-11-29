// Impedance at 2,000 blocks: no typed array made per frequency (the call's work arrays, the
// plan's factor storage and its complex parts are made once and reused), and the time each
// frequency costs. Counted by difference: the same call with 10 and with 110 frequencies.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { impedance } from '../src2/impedance.js';
import { salt, diode } from './slice-fixtures.js';

const devices = () => ({
  'salt cell, 2,001 nodes (two laws on the border)': salt({ V: 0, grid: { hmin: 0.5e-9, hmax: 0.5e-9 } }),
  'pn diode at 0.3 V, 2,001 nodes and a face': { ...diode({ Va: 0.3 }), grid: { minCells: 1000 } }, // (2,000 blocks with its face's ties shared: L, the face and R one block)
});

function counted(fn) {
  let constructed = 0;
  const constructors = ['Float64Array', 'Int32Array', 'Uint8Array', 'Float32Array', 'Uint32Array'].map((name) => [name, globalThis[name]]);
  let result;
  try {
    for (const [name, Native] of constructors) {
      globalThis[name] = new Proxy(Native, {
        construct(target, args, newTarget) {
          constructed++;
          return Reflect.construct(target, args, newTarget);
        },
      });
    }
    result = fn();
  } finally {
    for (const [name, Native] of constructors) globalThis[name] = Native;
  }
  return { constructed, result };
}

test('impedance at 2,000 blocks: no typed array per frequency, and its cost', { skip: !globalThis.gc }, (t) => {
  for (const [name, def] of Object.entries(devices())) {
    const model = compile(def);
    assert.ok(model.layout.sizes.length >= 2000, `${model.layout.sizes.length} blocks`);
    const s = solve(model, null);
    assert.ok(s.ok, s.reason);
    const omegas = (m) => Array.from({ length: m }, (_, k) => 10 ** (1 + (k % 10)));
    impedance(model, s.state, { omegas: omegas(10) }); // (warm: the module's code paths)
    const few = counted(() => impedance(model, s.state, { omegas: omegas(10) }));
    const many = counted(() => impedance(model, s.state, { omegas: omegas(110) }));
    assert.ok(few.result.ok && many.result.ok, 'every frequency converged');
    assert.equal(many.constructed - few.constructed, 0, `${name}: typed arrays made per frequency (${few.constructed} for 10, ${many.constructed} for 110)`);
    // the cost of a frequency, probed (the default) and not, from 110 against 10
    const time = (probe) => {
      const start = performance.now();
      impedance(model, s.state, { omegas: omegas(10), probe });
      const mid = performance.now();
      impedance(model, s.state, { omegas: omegas(110), probe });
      return (performance.now() - mid - (mid - start)) / 100;
    };
    t.diagnostic(`${name}: ${model.layout.sizes.length} blocks, ${model.layout.n} slots; per frequency ${time(true).toFixed(2)} ms probed, ${time(false).toFixed(2)} ms unprobed; ${few.constructed} typed arrays per call, none per frequency`);
  }
});
