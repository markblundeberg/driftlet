// A wide blocking cell can take nearly all the plate's charge without changing its composition
// by 1%. Judge the layer itself, even with a small capacitor in series or early in a voltage step.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { check } from '../src/kit.js';
import { compile as build } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { solution } from '../src/readout.js';
import { EPS0, FARADAY as F } from '../src/constants.js';
import { T, RT, VT, saltCell, CACL2 } from './diffuse-fixtures.js';

const epsr = 78.4, eps = epsr * EPS0, c = 100, D = 1e-9, L = 1e-3;
const lambda = Math.sqrt(eps * RT / (2 * F * F * c)), tau = lambda * L / (2 * D);
const fine = { hmin: 0.025 * lambda, hmax: L / 20, ratio: 1.1 };
function cell(V, { C = Infinity, length = L, grid, statistics } = {}) {
  const contact = (V) => ({ V, ...(C === Infinity ? { phi: { type: 'pinned', zeroCharge: 0 } } : { capacitance: { C, zeroCharge: 0 } }) });
  const ion = { D, mu0: 0, cRef: 1000 };
  return compile({ T, species: [{ name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }],
    materials: { water: { epsr, species: { 'Na+': ion, 'Cl-': ion }, statistics } },
    regions: [{ name: 'salt', material: 'water', length, c0: { 'Na+': c, 'Cl-': c } }],
    contacts: { left: contact(0), right: contact(V) }, grid });
}
function layers(r) {
  assert.ok(r.ok, r.reason);
  return r.warnings.filter((w) => w.code === 'grid.debye');
}
const charge = (r) => Math.abs(r.terminals.right.charge);

// Two isolated Gouy–Chapman layers. Salt conservation gives y² + 2ay = 1 for y = √(c_bulk/c),
// then the Stern drop q/C and the diffuse drop v add to V/2.
function exact(V, C) {
  let lo = 0, hi = V / 2, q;
  for (let k = 0; k < 80; k++) {
    const v = (lo + hi) / 2, a = (2 * lambda / L) * (Math.cosh(v / (2 * VT)) - 1);
    q = Math.sqrt(8 * eps * RT * c) * (Math.hypot(1, a) - a) * Math.sinh(v / (2 * VT));
    if (v + q / C < V / 2) lo = v; else hi = v;
  }
  return q;
}

test('weak blocking layers at rest are judged against Gouy–Chapman, even behind a Stern capacitance', () => {
  for (const [V, C] of [[0.0001, Infinity], [0.2, 0.01]]) {
    const coarse = cell(V, { C }).solve(), resolved = cell(V, { C, grid: fine }).solve(), ref = exact(V, C);
    assert.deepEqual(layers(resolved), []);
    assert.ok(Math.abs(charge(resolved) / ref - 1) < 0.002);
    const error = charge(coarse) / ref - 1;
    assert.ok(C === Infinity ? error > 490 : error > 0.013 && error < 0.015, String(error));
    const w = layers(coarse);
    assert.equal(w.length, 2);
    for (const x of w) {
      assert.ok(Math.abs(x.pressureRatio - 499.1) < 0.1, x.message);
      assert.match(x.message, /499 times.*pressure.*layer.*terminal/i);
    }
  }
});

test('a graded grid can miss 1% even where its wall cell alone looks fine', () => {
  const V = 0.001, grid = { hmin: 0.25 * lambda, hmax: L / 20, ratio: 1.2 };
  for (const ratio of [1.2, 1.04]) {
    const r = cell(V, { grid: { ...grid, ratio } }).solve(), w = layers(r);
    const error = charge(r) / exact(V, Infinity) - 1;
    assert.equal(error > 0.01, ratio === 1.2);
    assert.equal(w.length, ratio === 1.2 ? 2 : 0);
    for (const x of w) {
      assert.ok(x.error < 0.01 && Math.abs(x.pressureRatio - 1 - error) < 1e-6);
      assert.match(x.message, /grid ratio/);
    }
  }
});

test('overlapping layers retain the interior field in the pressure balance', () => {
  const V = 0.0001, length = lambda, ref = eps * V / (2 * lambda * Math.tanh(0.5));
  const resolved = cell(V, { length, grid: { minCells: 200 } }).solve();
  assert.deepEqual(layers(resolved), []);
  assert.ok(Math.abs(charge(resolved) / ref - 1) < 1e-5);
  // Two cells, by symmetry zero charge at the middle node, so D there is εV/L.
  const coarse = cell(V, { length, grid: { minCells: 2 } }).solve(), w = layers(coarse);
  assert.equal(w.length, 2);
  const support = Math.hypot(eps * V / length, Math.sqrt(8 * eps * RT * coarse.c['Na+'][1]) * Math.sinh(V / (4 * VT)));
  for (const x of w) assert.ok(Math.abs(x.pressureRatio - charge(coarse) / support) < 1e-7, x.message);
});

test('a blocking face in a 2:1 salt compares each side with its own osmotic pressure', () => {
  // Each bath fixes its total concentration at 30 mol/m³, many Debye lengths away.
  for (const reversed of [true, false]) {
    const model = build(saltCell({ ions: CACL2(), V: 0.0005, analytic: false, reversed }));
    const s = solve(model, null), w = layers(s), r = solution(model, s.state);
    const q = Math.abs(r.faceReadouts[0].displacement);
    assert.equal(w.length, 2);
    for (const x of w) {
      const excess = r.c['Ca2+'][x.node] + r.c['Cl-'][x.node] - 30;
      const support = Math.sqrt(2 * 78.3 * EPS0 * RT * excess);
      assert.ok(Math.abs(x.pressureRatio * support / q - 1) < 1e-7, x.message);
    }
  }
});

test('zero charge, round-off, neutral bulk and analytic layers stay quiet, and nonideal layers get no ideal pressure', () => {
  for (const V of [0, 1e-16, 1e-12]) assert.deepEqual(layers(cell(V).solve()), []);
  assert.deepEqual(layers(solve(build(saltCell()), null)), []);
  const w = layers(cell(0.0001, { statistics: [{ type: 'lattice', species: ['Na+', 'Cl-'], cMax: 5000 }] }).solve());
  assert.equal(w.length, 2);
  for (const x of w) assert.ok(x.pressureRatio === undefined && !/pressure/.test(x.message));
});

test('the step charges a single box long before its net charge reaches 1% of gross', () => {
  const coarse = cell(0.2), resolved = cell(0.2, { grid: fine });
  let a = coarse.solve({ V: { right: 0 } }), b = resolved.solve({ V: { right: 0 } });
  for (const [t, expected] of [[0.03, 0.015], [0.3, 0.154], [1, 0.505], [3, 1.44]]) {
    const step = (dev, from) => dev.advance({ from, to: t * tau, V: { right: 0.2 }, rtol: 1e-4 });
    a = step(coarse, a); b = step(resolved, b);
    assert.deepEqual(layers(b), []);
    const error = charge(a) / charge(b) - 1;
    assert.ok(error > 0.01 && Math.abs(error / expected - 1) < 0.02, String(error));
    const w = layers(a);
    assert.equal(w.length, 2, String(t));
    for (const x of w) {
      assert.ok(x.boxFraction > 0.9999 && x.boxFraction <= 1, x.message);
      assert.equal(x.pressureRatio, undefined);
    }
  }
});

test('check fails the transient grid with nearly all the charge in one long half-cell, even when two coarse grids agree', () => {
  const dev = cell(0.2), half = cell(0.2, { grid: { hmin: L / 2000, hmax: L / 40, ratio: Math.sqrt(1.2) } });
  let a = dev.solve({ V: { right: 0 } }), b = half.solve({ V: { right: 0 } });
  for (const t of [0.03, 0.3, 1, 3]) {
    const step = (d, from) => d.advance({ from, to: t * tau, V: { right: 0.2 }, rtol: 1e-4 });
    a = step(dev, a); b = step(half, b);
    assert.ok(a.ok && b.ok && Math.abs(charge(a) / charge(b) - 1) < 0.01);
    const report = check(a), grid = report.items.find((it) => it.name === 'grid');
    assert.equal(grid.ok, false, report.text);
    assert.match(grid.summary, /half-cell.*Debye/);
    assert.equal(report.ok, false);
    assert.ok(check(a, { refine: false }).ok);
  }
});

test('a 1 mV step still charges too fast on cells 30 Debye lengths wide', () => {
  const V = 0.001, coarse = cell(V, { grid: { hmin: 30 * lambda, hmax: L / 20 } }), resolved = cell(V, { grid: fine });
  let a = coarse.solve({ V: { right: 0 } }), b = resolved.solve({ V: { right: 0 } });
  for (const [t, expected] of [[0.3, 0.146], [1, 0.53]]) {
    const step = (d, from) => d.advance({ from, to: t * tau, V: { right: V }, rtol: 1e-5 });
    a = step(coarse, a); b = step(resolved, b);
    assert.deepEqual(layers(b), []);
    const linear = eps * V / (2 * lambda) * -Math.expm1(-t);
    assert.ok(Math.abs(charge(b) / linear - 1) < 0.002);
    assert.ok(Math.abs(charge(a) / charge(b) - 1 - expected) < 0.003);
    assert.equal(layers(a).length, 2);
    assert.equal(check(a).items.find((it) => it.name === 'grid').ok, false);
  }
  // On a uniform grid the decaying root of the linear Debye equation, including
  // the wall half-box, gives C_h/C = √(1 + (h/2λ)²).
  const small = 1e-5, r = cell(small, { length: 300 * lambda, grid: { minCells: 10 } }).solve();
  const ratio = Math.hypot(1, 15);
  assert.ok(Math.abs(charge(r) / (eps * small / (2 * lambda)) - ratio) < 1e-5);
  const w = layers(r);
  assert.equal(w.length, 2);
  for (const x of w) assert.ok(Math.abs(x.pressureRatio - ratio) < 1e-5, x.message);
});
