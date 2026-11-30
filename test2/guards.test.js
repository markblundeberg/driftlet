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
  assert.match(newton(other, s.state).reason, /^newton: the state is another device's \(its key [0-9a-f]+\): a state moves to a new device by carry\(model, state\)/);
});

// test2/slice-facts.test.js's two gel regions, X⁺ and Y⁺ blocked at the face, with a driven channel
// of the user's own (an extension's record) on the right region's first node
import { constant } from '../src2/constitutive.js';
import { FARADAY as F } from '../src2/constants.js';
const gel = { epsr: 78, species: { 'X+': { D: 1e-9, mu0: 0, cRef: 1000 }, 'Y+': { D: 1e-9, mu0: 0, cRef: 1000 } } };
const half = (name, cX, cY) => ({ name, material: 'gel', length: 1e-6, fixedCharge: -(cX + cY) * F, c0: { 'X+': cX, 'Y+': cY } });
const gels = { T: 298.15, species: [{ name: 'X+', z: 1 }, { name: 'Y+', z: 1 }], materials: { gel },
  regions: [half('a', 1.5, 0.5), half('b', 0.5, 1.5)], interfaces: [{ species: { 'X+': 'blocked', 'Y+': 'blocked' } }],
  contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } } };
const pump = (nu) => (spec) => ({ id: 'pump:0', unknowns: [], stores: [], holds: [], ties: [],
  channels: [{ id: 'pump', carries: 'species', secondLaw: 'driven', work: { by: 'pump', name: 'ATP' },
    nu: nu(spec.grid.regionStart[1]), support: [], law: constant, params: [1e-12], inputs: [] }] });

test('a driven channel that makes net charge is refused at compile, naming it and its charge per event', () => {
  // X⁺ made from nothing: Σν·z = +1. Before, it compiled, and Newton stalled with no reason why
  const makes = pump((g) => [[`eta@${g}:0`, 1]]);
  assert.throws(() => compile(gels, { records: (r, spec) => [...r, makes(spec)] }),
    /^CompileError: pump:0 › pump \(its affinity, −Σν·level\): it makes net charge, \+1 e per event .*balance it/);
  // X⁺ made for Y⁺ taken, Σν·z = 0: a driven exchange compiles (its chemistry is its work's)
  const swaps = pump((g) => [[`eta@${g}:0`, 1], [`eta@${g}:1`, -1]]);
  const model = compile(gels, { records: (r, spec) => [...r, swaps(spec)] });
  assert.ok(model.layout.channels.some((c) => c.id === 'pump' && c.secondLaw === 'driven'));
});
