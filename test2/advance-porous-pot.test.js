import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY } from '../src2/index.js';
import { aqueous, half, IONS, metal, ohmic } from '../src2/kit.js';

const ions = ['Zn2+', 'Cu2+', 'K+', 'SO42-', 'Cl-'], trace = 1e-3;
const zincV = IONS['Zn2+'].mu0 / (2 * FARADAY), copperV = IONS['Cu2+'].mu0 / (2 * FARADAY);
const anolyte = { 'Zn2+': 100, 'Cu2+': trace, 'K+': trace, 'SO42-': 100, 'Cl-': 3 * trace };
const catholyte = { ...anolyte, 'Zn2+': trace, 'Cu2+': 100 };
const reaction = (equation, solid) => ({ ...half(equation, { [solid]: 0 }), k0: 1e-3, alpha: 0.5 });
const zinc = reaction('Zn2+ + 2 e- = Zn(s)', 'Zn(s)');
const copper = reaction('Cu2+ + 2 e- = Cu(s)', 'Cu(s)');

function cell(wall) {
  const water = aqueous(ions, { epsr: 0 }), pot = aqueous(ions, { epsr: 0, material: 'pot' });
  for (const ion of Object.values(pot.materials.pot.species)) ion.D /= 10;
  return compile({
    T: 298.15, library: [water, pot, metal('Zn'), metal('Cu')],
    regions: [
      { name: 'Zn', material: 'Zn', length: 1e-3 },
      { name: 'anolyte', material: 'water', length: 0.01, c0: anolyte },
      { name: 'wall', material: wall, length: 5e-3, c0: anolyte },
      { name: 'catholyte', material: 'water', length: 0.01, c0: catholyte },
      { name: 'Cu', material: 'Cu', length: 1e-3 },
    ],
    interfaces: {
      'Zn|anolyte': { phi: 'uncharged', reactions: [zinc, copper] },
      'catholyte|Cu': { phi: 'uncharged', reactions: [copper] },
    },
    contacts: { left: ohmic({ carriers: ['e-'], V: zincV }), right: ohmic({ carriers: ['e-'] }) },
    grid: { hmin: 1e-5, hmax: 2e-4 },
  });
}

function run(wall) {
  const dev = cell(wall);
  const start = dev.advance({ by: 1e-6, step: 1e-6, method: 'be', V: { right: copperV } });
  assert.ok(start.ok, start.reason);
  const by = 1e-10, R = 0.03, to = start.time + by;
  const opts = { from: start, to, promise: false, numerics: { initialStep: 1e-14, maxAttempts: 200 } };
  const loaded = dev.advance({ ...opts, V: { right: zincV }, R: { right: R } });
  const open = dev.advance({ ...opts, I: { right: 0 } });
  for (const [r, resistance] of [[loaded, R], [open, Infinity]]) {
    assert.ok(r.ok, `${wall}: ${r.reason}`);
    assert.equal(r.time, to);
    const { V, current } = r.terminals.right;
    const expected = (zincV - V) / resistance;
    assert.ok(Math.abs(current - expected) < 1e-7, `${wall}: ${current} against the load law ${expected}`);
    // Replay at the measured voltage with a single voltage-held BE step. This solves the
    // same species and electrode laws without a free terminal or a terminal cut. The span
    // is short enough that the loaded voltage changes by much less than the current bar.
    const held = dev.advance({ from: start, to, step: by, method: 'be', V: { right: V }, promise: false });
    assert.ok(held.ok, held.reason);
    assert.ok(Math.abs(held.terminals.right.current - expected) < 1e-4,
      `${wall}: voltage-held ${held.terminals.right.current} against ${expected}`);
    assert.ok(r.interfaces['Zn|anolyte'].rates[1].rate > 0, 'the trace of Cu²⁺ still plates onto Zn');
  }
  return loaded.terminals.right.V - zincV;
}

test('porous Daniell: the folded electrode balance resolves the load and open circuit as the voltage-held route does', () => {
  const pot = run('pot'), water = run('water');
  assert.ok(pot > 0 && water - pot > 0.2, `the slow wall lowers the loaded voltage: ${pot} V against ${water} V`);
});
