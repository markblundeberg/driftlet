// A light can be off: flux 0 (Beer–Lambert's) or rate 0 (a uniform one) is the dark device, so a dark
// curve keeps the definition's shape, a light slider reaches 0, and dev.edit({ 'light/sun/flux': 0 })
// darkens a device. Asked 5 Dec 2026 by the solar port (demo-f5), when 0 was refused as "must be a
// positive number". A source's channels are its boxes' deposits, and a box that takes none has none
// already (features.js light, `rate > 0`), as one outside its material or past exp's underflow does; so
// at 0 the compiled device is the no-light one's, channel for channel, and its results agree to the last
// bit. Where 0 and a small light part is physics, not the model: a sealed species the light makes and
// nothing takes has a steady state only in the dark (the last test).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src2/index.js';
import { ohmic, semiconductor } from '../src2/kit.js';

const cell = (light) => compile({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e18) }, { name: 'p', material: 'Si', length: 10e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  ...(light && { light }),
  grid: { hmin: 1e-9, hmax: 0.2e-6 },
});
const same = (a, b, what) => {
  assert.equal(a.length, b.length, what);
  for (let k = 0; k < a.length; k++) assert.ok(a[k] === b[k] || (Number.isNaN(a[k]) && Number.isNaN(b[k])), `${what} at ${k}: ${a[k]} against ${b[k]}`);
};

for (const [shape, light] of [['flux 0', { sun: { material: 'Si', flux: 0, alpha: 1e5 } }], ['rate 0', { sun: { material: 'Si', rate: 0 } }]]) {
  test(`a light at ${shape} is the dark device: its solves equal the no-light definition's, bit for bit, and it reads no light`, () => {
    const off = cell(light), dark = cell(null);
    for (const V of [0, 0.4, -0.5]) {
      const a = off.solve({ V: { right: V } }), b = dark.solve({ V: { right: V } });
      assert.ok(a.ok && b.ok, a.reason ?? b.reason);
      assert.equal(a.terminals.right.current, b.terminals.right.current, `the current at ${V} V`);
      same(a.phi, b.phi, `φ at ${V} V`);
      same(a.c['e-'], b.c['e-'], `c(e-) at ${V} V`);
      assert.equal(a.light.sun.total, 0, 'it absorbs nothing');
      assert.ok(a.light.sun.rate.every((x) => x === 0), 'nowhere');
    }
  });
}

test('edit darkens a lit device: flux → 0, the lit state carried and solved, is the dark device\'s at open circuit; and back', () => {
  const lit = cell({ sun: { material: 'Si', flux: 1e-3, alpha: 1e5 } }), dark = cell(null);
  const oc = lit.solve({ I: { right: 0 } });
  assert.ok(oc.ok, oc.reason);
  assert.ok(oc.terminals.right.V > 0.3, `lit, it holds a photovoltage (${oc.terminals.right.V} V)`);
  const off = lit.edit({ 'light/sun/flux': 0 }), r = off.solve({ from: off.carry(oc) });
  assert.ok(r.ok, r.reason);
  const d = dark.solve({ I: { right: 0 } });
  assert.ok(Math.abs(r.terminals.right.V - d.terminals.right.V) <= 1e-9, `dark open circuit ${r.terminals.right.V} V against the no-light device's ${d.terminals.right.V} V`);
  assert.equal(r.light.sun.total, 0);
  // and on again, from the dark state: the lit photovoltage back
  const on = off.edit({ 'light/sun/flux': 1e-3 }), back = on.solve({ from: on.carry(r) });
  assert.ok(back.ok, back.reason);
  assert.ok(Math.abs(back.terminals.right.V - oc.terminals.right.V) <= 1e-9 * oc.terminals.right.V, `${back.terminals.right.V} against ${oc.terminals.right.V}`);
});

test('a negative light is still refused, saying 0 is dark', () => {
  assert.throws(() => cell({ sun: { material: 'Si', flux: -1e-3, alpha: 1e5 } }), /light\.sun\.flux \(photons, mol\/\(m²·s\), 0 is dark\) must be a number ≥ 0, got -0\.001/);
  assert.throws(() => cell({ sun: { material: 'Si', rate: -1 } }), /light\.sun\.rate \(mol\/\(m³·s\), 0 is dark\) must be a number ≥ 0/);
  assert.throws(() => cell({ sun: { material: 'Si', flux: 1e-3, alpha: 0 } }), /light\.sun\.alpha .*must be a positive number/);
});

// Where 0 and a small light part: a neutral X the light makes and nothing takes, sealed in (both
// contacts pass only carriers). Dark, X's amount is conserved and the device has a steady state; at any
// positive rate X piles up without end and it has none (at 1e-9 mol/(m³·s) the solve is refused, its
// border singular in X's level). So 0 is not the limit of small lights for the steady problem, and is
// exactly the dark one: its conserved amounts are the no-light device's, X among them.
// (The absorber of light.test.js, strictly neutral, with X added.)
test('a light at 0 conserves what the dark device conserves: a sealed species it would make keeps its amount', () => {
  const T = 298.15, F = 96485.33212, RT = 8.314462618 * T, NA = 1e-2, D = 1e-3, k = 1 / (1e-6 * NA), d = 50e-6;
  const def = (light) => ({
    T, species: [{ name: 'e-', z: -1, cRef: 1 }, { name: 'h+', z: 1, cRef: 1 }, { name: 'X', z: 0, cRef: 1 }],
    materials: { abs: { epsr: 0, species: { 'e-': { D, mu0: 0 }, 'h+': { D, mu0: 20 * RT }, X: { D, mu0: 0 } } } },
    regions: [{ name: 'abs', material: 'abs', length: d, fixedCharge: -F * NA, c0: { 'e-': 1e-6, 'h+': NA, X: 1 } }],
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { abs: k } }],
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' }, right: { V: 0, terminal: 'h+', species: { 'h+': 'equilibrium' }, phi: 'bulk' } },
    ...(light && { light }), grid: { hmin: d / 400, hmax: d / 40, ratio: 1.1 },
  });
  const dark = compile(def(null)).solve(), off = compile(def({ sun: { material: 'abs', rate: 0, makes: { X: 1 } } })).solve();
  assert.ok(dark.ok && off.ok, dark.reason ?? off.reason);
  assert.deepEqual(off.amounts, dark.amounts);
  assert.deepEqual(off.amounts.map((a) => [a.label, a.closed]), [["X in region 'abs'", true]]);
  same(off.c.X, dark.c.X, 'c(X)');
});
