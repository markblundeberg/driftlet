// A layer the grid doesn't resolve says so wherever it forms (conditions.js layerResolution, the
// grid.debye warning): at a contact's plate, an electrode's face, a junction, each by its kind's
// measured error law, past 1%. The groundwork review's three silent cases (its finding 1), each
// against its reference: the blocking salt cell's plates against Gouy–Chapman–Stern (+35% at 2 λ_D
// and +138% at 10 λ_D, silent before), the thin cell's electrode current against its finest grid
// (+2% at resolution 0.22, silent before: the threshold was 1), a pn diode's current with 100 nm
// cells at its junction (+3%, silent before: junctions weren't read).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { LAYER_LAW } from '../src2/conditions.js';
import { semiconductor } from '../src2/data.js';
import { FARADAY as F, GAS_CONSTANT as R, AVOGADRO, EPS0 } from '../src2/constants.js';
import { thinCell } from './electrode-fixtures.js';
import * as fx from './slice-fixtures.js';

const grid = (r) => r.warnings.filter((w) => w.code === 'grid.debye');
const solved = (def, V) => {
  const m = compile(def); let s = solve(m, null);
  if (V !== undefined) s = solve(m, s.state, { V: { right: V } });
  assert.ok(s.ok, s.reason);
  return { m, s, sol: solution(m, s.state) };
};

test('a contact\'s plate: the blocking salt cell at 0.1 V, resolved silent, at 2 and 10 λ_D warned of as a plate, its estimate no less than the error against Gouy–Chapman–Stern', () => {
  // the fixture's own law: per plate ΔV/2 = q/C + 2V_T asinh(q/√(8εRTc)), q by bisection
  const T = 298.15, VT = (R * T) / F, eps = 78.4 * EPS0, c = 1, C = 0.2;
  let lo = 0, hi = 1;
  for (let k = 0; k < 200; k++) { const q = (lo + hi) / 2; if (q / C + 2 * VT * Math.asinh(q / Math.sqrt(8 * eps * R * T * c)) > 0.05) hi = q; else lo = q; }
  const gcs = (lo + hi) / 2, lambda = Math.sqrt((eps * R * T) / (2 * F * F * c));
  for (const [hmin, warns] of [[5e-10, false], [2 * lambda, true], [10 * lambda, true]]) {
    const { s, sol } = solved(fx.salt({ V: 0.1, grid: { hmin, hmax: Math.max(hmin, 2e-8), ratio: 1.1 } }));
    const err = Math.abs(sol.terminals.right.charge / gcs - 1), w = grid(s);
    assert.equal(w.length > 0, warns, `hmin ${hmin}: error ${err} against Gouy–Chapman–Stern, warnings ${JSON.stringify(w.map((x) => x.message))}`);
    if (!warns) { assert.ok(err < 0.01, `resolved: ${err}`); continue; }
    assert.ok(w.every((x) => x.kind === 'plate') && w.length === 2, 'both plates');
    assert.ok(w[0].error >= err && err > 0.3, `estimate ${w[0].error} against the error ${err}`);
    assert.match(w[0].message, /^a layer the grid doesn't resolve \(nodes? 0[^)]*\): at its wall the cell, [0-9.e-]+ m, is [0-9.]+ times the local Debye length .*\(a plate's charge/);
    assert.deepEqual(sol.gridLayers.map((l) => l.kind), ['plate', 'plate'], 'solution() reads the same layers');
  }
});

test('an electrode: the thin cell at +0.3 V, its current 2% off at resolution 0.22 warned of, silent where resolved', () => {
  const at = (hmin) => solved(thinCell(0.3, { grid: { hmin, hmax: 2e-9, ratio: 1.1 } }));
  const ref = at(2.5e-11), coarse = at(1e-10), I = (r) => r.sol.terminals.left.current, err = Math.abs(I(coarse) / I(ref) - 1);
  assert.equal(grid(ref.s).length, 0, JSON.stringify(ref.s.warnings));
  const w = grid(coarse.s).filter((x) => x.kind === 'electrode');
  assert.ok(err > 0.015 && w.length === 1, `error ${err}, ${JSON.stringify(coarse.s.warnings.map((x) => x.message))}`);
  assert.ok(Math.abs(w[0].error / err - 1) < 0.3, `estimate ${w[0].error} against ${err}`);
  assert.ok(Math.abs(w[0].resolution - 0.218) < 0.01, `resolution ${w[0].resolution}`);
});

test('a junction: a pn diode with 100 nm cells at its junction warned of (its current 2–4% off), and with hmax alone; silent on 2 nm cells', () => {
  const lib = semiconductor('Si'), perCm3 = (n) => (n * 1e6) / AVOGADRO;
  const ohmic = (V) => ({ V, terminal: 'e-', phi: 'bulk', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } } });
  const def = (grid) => ({ T: 300, species: lib.species, materials: lib.materials,
    regions: [{ name: 'n', material: 'Si', length: 1e-6, fixedCharge: F * perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, fixedCharge: -F * perCm3(1e16) }],
    contacts: { left: ohmic(0), right: ohmic(0) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid });
  const I = (r) => r.sol.terminals.right.current;
  const fine = solved(def({ hmin: 5e-10, hmax: 2e-8, ratio: 1.05 }), 0.5), good = solved(def({ hmin: 2e-9, hmax: 2e-8, ratio: 1.05 }), 0.5);
  assert.equal(grid(good.s).length, 0, JSON.stringify(good.s.warnings.map((x) => x.message)));
  for (const g of [{ hmin: 1.25e-7, hmax: 1.25e-7 }, { hmax: 1e-7 }]) {
    const coarse = solved(def(g), 0.5), err = Math.abs(I(coarse) / I(fine) - 1), w = grid(coarse.s);
    assert.ok(err > 0.02 && w.length >= 1 && w.every((x) => x.kind === 'junction'), `${JSON.stringify(g)}: error ${err}, ${JSON.stringify(w.map((x) => x.message))}`);
    assert.ok(Math.max(...w.map((x) => x.error)) >= 0.5 * err, `estimate ${Math.max(...w.map((x) => x.error))} against ${err}`);
  }
  assert.ok(LAYER_LAW.junction < LAYER_LAW.plate && LAYER_LAW.plate < LAYER_LAW.electrode);
});
