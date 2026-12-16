// A neutral film, sealed ends. Under each pad the level relative to the metal obeys V″ = V/ℓ²,
// flat at the outer edge. The two coshes add ℓ coth(w/ℓ) each to the length of the gap.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';
import { check, hodgkinHuxley } from '../src/kit.js';

const T = 300, D = 2.6e-5, n = 0.01, sigma = F ** 2 * D * n / (R * T), um = (v) => v * 1e-6;
function film(ell, [a, b], V, grid) {
  const pad = (x, y, V) => ({ region: 'f', window: [um(x), um(y)], V, terminal: 'e-', species: { 'e-': { type: 'conductance', G: sigma / um(ell) ** 2 } } });
  return compile({ T, species: [{ name: 'e-', z: -1, cRef: 1 }], materials: { m: { epsr: 0, species: { 'e-': { D, mu0: 0 } } } },
    regions: [{ name: 'f', material: 'm', length: 100e-6, donors: n }], ports: { source: pad(2, a, 0), drain: pad(b, 98, V) }, grid });
}
const length = (l, [a, b]) => um(b - a + l / Math.tanh((a - 2) / l) + l / Math.tanh((98 - b) / l));
const said = (r) => r.warnings.find((w) => w.code === 'grid.error');

test('finite pads, weak to stiff, separated by a gap anywhere in the cells, both signs', () => {
  let count = 0;
  for (const grid of [undefined, { minCells: 5 }, { hmin: 1e-6, hmax: 2e-5, ratio: 2 }]) for (const ends of [[48, 52], [20.3, 26.5], [27.3, 32.7], [49.9, 50.1], [43, 57]]) {
    for (const ell of [1e3, 50, 10, 1.2, 1, Math.sqrt(sigma) / 10]) for (const V of [-0.025, 0.01]) {
      const r = film(ell, ends, V, grid).solve();
      assert.ok(r.ok, r.detail);
      const off = r.terminals.drain.current * length(ell, ends) / (V * sigma) - 1;
      assert.ok(Math.abs(off) < 0.02, `${JSON.stringify(grid)}, ${ends}, ℓ ${ell}, ${V} V: ${100 * off}%`);
      count++;
    }
  }
  assert.equal(count, 180);
});

test('an aligned uniform grid stays put even for a stiff pad. A peak it misses invalidates a small estimate', () => {
  const ends = [48, 52], grid = { minCells: 50 }, dev = film(0.2, ends, 0.01, grid), r = dev.solve();
  assert.deepEqual(dev.x, film(1e4, ends, 0.01, grid).x);
  const mixed = structuredClone(dev.definition);
  mixed.ports.source.species['e-'] = 'equilibrium';
  assert.deepEqual(compile(mixed).x, dev.x);
  assert.ok(r.terminals.drain.current * length(0.2, ends) / (0.01 * sigma) > 1.07);
  assert.equal(said(r)?.trust, 'none');
  const pair = film(2.5, ends, 0.01, grid).edit({ 'ports/source/window': [um(46), um(48)], 'ports/drain/window': [um(52), um(54)] }).solve();
  assert.ok(pair.terminals.drain.current * um(4 + 5 / Math.tanh(2 / 2.5)) / (0.01 * sigma) > 1.03);
  assert.equal(said(pair)?.trust, 'none');
  assert.equal(check(r, { refine: false, order: false }).gridErrors, null);
  for (const grid of [undefined, { minCells: 7 }]) assert.deepEqual(film(1e4, [21.7, 22.3], 0, grid).x, film(1e4, ends, 0, grid).x);
  // A gated membrane split into windows away from nodes must leave the axon's grid alone.
  const area = 2 / 238e-6, { gates, species } = hodgkinHuxley({ T, area }), salt = { 'Na+': 50, 'K+': 400, 'Cl-': 450 };
  const membrane = (a, b) => ({ region: 'axon', window: [a, b], V: 0, area, capacitance: { C: 0.01, zeroCharge: 0 }, bath: { c: salt, reference: 'phi' }, gates, species });
  const axon = (ports) => compile({ T, species: Object.keys(salt).map((name) => ({ name, z: name.endsWith('+') ? 1 : -1, cRef: 1000 })),
    materials: { w: { epsr: 0, species: Object.fromEntries(Object.keys(salt).map((s) => [s, { D: 1e-9, mu0: 0 }])) } },
    regions: [{ name: 'axon', material: 'w', length: 0.06, c0: salt }], ports });
  const stim = { region: 'axon', window: [0, 1e-3], terminal: 'K+', I: 0, species: { 'K+': { type: 'conductance', G: 1e6 } } };
  assert.deepEqual(axon({ a: membrane(0, 0.06), stim }).x, axon({ a: membrane(0, 0.06) }).x);
  assert.deepEqual(axon({ a: membrane(0, 0.023), b: membrane(0.023, 0.06) }).x, axon({ a: membrane(0, 0.06) }).x);
});

test('a neutral exchange linearized about c has transfer length √(Dc/k)', () => {
  const c = 5, k = D * c / um(1) ** 2, delta = 1e-5;
  const pad = (x, y, u) => ({ region: 'f', window: [um(x), um(y)], species: { X: { type: 'exchange', k, mu: R * T * u } } });
  const r = compile({ T, species: [{ name: 'X', z: 0, cRef: c }], materials: { m: { epsr: 0, species: { X: { D, mu0: 0 } } } },
    regions: [{ name: 'f', material: 'm', length: 100e-6, c0: { X: c } }], ports: { source: pad(2, 48, 0), drain: pad(52, 98, delta) } }).solve();
  assert.ok(r.ok, r.detail);
  assert.ok(Math.abs(r.terminals.drain.supply.X * length(1, [48, 52]) / (D * c * delta) - 1) < 0.005);
});
