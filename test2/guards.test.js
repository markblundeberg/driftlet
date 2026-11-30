// Calls and definitions that ran into an internal error, or compiled into a stall, refused by name
// instead (the Stage 3 draft's §6.10 and §6.11).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { newton, solve } from '../src2/steady.js';

import { semiconductor } from '../src2/data.js';

const hold = { terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk', V: 0 };
const si = semiconductor('Si');
const slab = (L = 1e-6) => ({ T: 300, species: si.species, materials: si.materials, regions: [{ name: 'si', material: 'Si', length: L }],
  contacts: { left: hold, right: hold }, grid: { hmin: L / 20, hmax: L / 10 } });

test('newton from a null start is a reason naming the cold start, not a TypeError', () => {
  const model = compile(slab());
  for (const start of [null, undefined, {}]) {
    const r = newton(model, start);
    assert.equal(r.ok, false);
    assert.match(r.reason, /^newton: it starts from a state .* has no cold start of its own: .*solve\(model, null\) makes the cold start/);
  }
  const s = solve(model, null);
  assert.ok(s.ok, s.reason);
  assert.ok(newton(model, s.state).ok, 'from a state it runs');
  const other = compile(slab(2e-6));
  assert.match(newton(other, s.state).reason, /^newton: the state is another model's/);
});

