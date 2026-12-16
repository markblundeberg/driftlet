// A window shorter than its transfer length, where a change of drive must keep every box.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, GAS_CONSTANT as R, FARADAY as F } from '../src/index.js';

const T = 300, D = 2.6e-5, n = 0.01, sigma = F ** 2 * D * n / (R * T), um = (x) => x * 1e-6;
const pad = (a, b, ell, drive) => ({ region: 'film', window: [um(a), um(b)], ...drive, terminal: 'e-', species: { 'e-': { type: 'conductance', G: sigma / um(ell) ** 2 } } });
const film = { T, species: [{ name: 'e-', z: -1, cRef: 1 }], materials: { m: { epsr: 0, species: { 'e-': { D, mu0: 0 } } } }, regions: [{ name: 'film', material: 'm', length: um(100), donors: n }] };
const drives = [{ I: 0 }, { V: 0 }, { V: 0, R: 1e-5 }];
const at = (drive) => Object.fromEntries(Object.entries(drive).map(([k, v]) => [k, { tap: v }]));
const ok = (r) => { assert.ok(r.ok, r.detail); return r; };

test('a sealed peak under a tap stays in the film through I, V and series R switches in both directions', () => {
  const X = { x: [0, 45, 50, 55, 100].map(um), values: [1, 1, 100, 1, 1] };
  const make = (drive) => compile({ ...film, species: [...film.species, { name: 'X', z: 0, cRef: 1 }],
    materials: { m: { epsr: 0, species: { ...film.materials.m.species, X: { D: 1e-12, mu0: 0 } } } },
    regions: [{ ...film.regions[0], c0: { X } }], contacts: { left: { terminal: 'e-', V: 0, phi: 'bulk', species: { 'e-': 'equilibrium' } } },
    ports: { tap: pad(49, 51, 2.1, drive) } });
  const amount = ({ x, c }) => x.reduce((s, v, j) => j ? s + (v - x[j - 1]) * (c.X[j] + c.X[j - 1]) / 2 : s, 0);
  for (const drive of drives) {
    const dev = make(drive);
    let from = ok(dev.advance({ by: 1e-6 }));
    const initial = amount(from);
    for (const next of [drives[1], drives[0], drives[2], drives[1], drives[2], drives[0]]) {
      from = ok(dev.advance({ from, by: 1e-6, ...at(next) }));
      for (const q of [amount(from), from.amounts[0].amount]) assert.ok(Math.abs(q / initial - 1) < 1e-10, q + ' for ' + initial);
      assert.deepEqual(from.x, Array.from(dev.x));
      assert.equal(from.c.X.length, dev.x.length);
    }
  }
});

test('short pads have one mesh and one resistance across cold solves and a warm sweep of drive kinds', () => {
  const ell = 2.1, resistance = um(2 + 2 * ell / Math.tanh(2 / ell)) / sigma;
  for (const grid of [undefined, { minCells: 8 }]) {
    const make = (drive) => compile({ ...film, grid, ports: { source: pad(47, 49, ell, { V: 0 }), tap: pad(51, 53, ell, drive) } });
    const x = make(drives[0]).x;
    for (const drive of drives) {
      const dev = make(drive);
      assert.deepEqual(dev.x, x);
      let from = ok(dev.solve());
      for (const next of [{ V: 0.01 }, { I: 1000 }, { V: 0.02, R: 1e-5 }, { I: -500 }, { V: -0.01 }]) {
        const cold = ok(dev.solve(at(next)));
        from = ok(dev.solve({ from, ...at(next) }));
        for (const r of [cold, from]) {
          assert.deepEqual(r.x, Array.from(x));
          assert.equal(r.c['e-'].length, x.length);
          const { V, current } = r.terminals.tap;
          assert.ok(Math.abs(V / current / resistance - 1) < 0.02, V / current + ' for ' + resistance);
        }
      }
    }
  }
});

test('twenty separately readable windows along a cable keep its input conductance with at most one extra node per seam', () => {
  const length = 0.01, c = 100, D = 2e-9, s = F ** 2 * D * c / (R * T), ell = 0.00035;
  const wall = (a, b) => ({ region: 'axon', window: [a, b], terminal: 'K+', V: 0, area: 4000, capacitance: { C: 0.01, zeroCharge: 0 }, species: { 'K+': { type: 'conductance', G: s / ell ** 2 } } });
  const windows = (count, grid) => compile({ T, grid, species: [{ name: 'K+', z: 1, cRef: c }], materials: { m: { epsr: 0, species: { 'K+': { D, mu0: 0 } } } },
    regions: [{ name: 'axon', material: 'm', length, fixedCharge: -F * c }], contacts: { left: { terminal: 'K+', V: 0.001, species: { 'K+': 'equilibrium' }, phi: 'bulk' } },
    ports: Object.fromEntries(Array.from({ length: count }, (_, j) => ['wall' + j, wall(length * j / count, length * (j + 1) / count)])) });
  for (const grid of [undefined, { hmin: 1e-6, hmax: 2e-4, minCells: 50 }]) {
    const dev = windows(20, grid), want = 0.001 * s / ell * Math.tanh(length / ell);
    assert.ok(dev.x.length <= windows(1, grid).x.length + 19, dev.x.length);
    const r = ok(dev.solve());
    assert.ok(Math.abs(r.terminals.left.current / want - 1) < 0.005);
    const split = ok(dev.solve({ from: r, V: { wall10: 0.001 } }));
    assert.ok(split.terminals.wall10.current > 0 && split.terminals.wall11.current < 0);
  }
});

test('a finite pad refines its own side of the edge and spends minCells once per region', () => {
  for (const [grid, budget] of [[{ minCells: 7 }, 70], [{ minCells: 100, hmin: 1e-8, hmax: um(1) }, 200]]) {
    const dev = compile({ ...film, grid, ports: { source: pad(2, 48, 1, { V: 0 }), tap: pad(52, 98, 1, { V: 0.01 }) } });
    const want = 0.01 * sigma / um(4 + 2 / Math.tanh(46));
    assert.ok(dev.x.length <= budget, dev.x.length);
    assert.ok(Math.abs(ok(dev.solve()).terminals.tap.current / want - 1) < 0.02);
  }
});

test('aligned pads at zero bias warn once in impedance and the suggested cells recover the cosh resistance', () => {
  const measure = (dev, f) => ok(dev.impedance({ from: ok(dev.solve()), terminal: 'tap', f }));
  const make = (ell, drive = { V: 0 }) => compile({ ...film, grid: { minCells: 50 }, ports: { source: pad(0, 50, ell, { V: 0 }), tap: pad(52, 100, ell, drive) } });
  const errors = (r) => r.warnings.filter((w) => w.code === 'grid.error');
  for (const ell of [0.4, 1, 2, 4]) {
    const dev = make(ell), exact = um(2 + ell / Math.tanh(50 / ell) + ell / Math.tanh(48 / ell)) / sigma;
    assert.equal(dev.x.length, 51);
    assert.equal(errors(ok(dev.solve())).length, 0);
    assert.equal(errors(ok(dev.solve({ V: { tap: 0.01 } }))).length, 1);
    for (const f of [[0], [1000], [0, 1, 1000]]) {
      const coarse = measure(dev, f), warnings = errors(coarse);
      assert.ok(coarse.Z.re[0] / exact < 0.98);
      assert.equal(warnings.length, 1);
      assert.equal(warnings[0].signal, true);
      const fine = measure(dev.regrid(warnings[0].regrid), f);
      assert.ok(fine.Z.re.every((v) => Math.abs(v / exact - 1) < 0.01));
      assert.equal(errors(fine).length, 0);
    }
  }
  const held = make(1).edit({ 'ports/source/species/e-': 'equilibrium', 'ports/tap/species/e-': 'equilibrium' });
  for (const dev of [make(1000), held, make(0.4, { V: 0, R: 0.01 })]) assert.equal(errors(measure(dev, [0, 1, 1000])).length, 0);
});
