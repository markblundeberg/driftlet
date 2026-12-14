// The end cell that holds a layer of charge, solved again inside (src/wall-cell.js): the cell's map against closed
// forms and an integration of its own, and the estimate it gives (src/grid-error.js) against refined solves.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT, EPS0, units } from '../src/index.js';
import { aqueous, check, semiconductor, ohmic, vacuumZeroCharge } from '../src/kit.js';
import { ACCEPTED } from '../src/steady.js';
import { gridError } from '../src/grid-error.js';
import { gridReadings, trustOf } from '../src/grid-voice.js';
import { finerGrid } from '../src/grid.js';
import { ownerOf } from '../src/api.js';
import { solveCell } from '../src/wall-cell.js';
import { families, rng, hash } from '../bench/families.js';

const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.max(Math.abs(b), 1e-300), `${what}: ${a} against ${b} (allowed ${tol})`);

// what the cell takes in at its left and gives at its right, −ε̂φ̂′ at each end
const displacement = ({ h, eps, z, fixed }, drop, { left, right }) => {
  const q = (hat) => z.reduce((t, zi, i) => t + zi * hat[i], (fixed * h) / 2);
  return [(-eps * drop) / h - q(left), (-eps * drop) / h + q(right)];
};

test('a weak layer in one cell: Debye–Hückel\'s coth α and csch α, from a thin cell to one of a thousand Debye lengths', () => {
  const c0 = 100, lambda = 1e-9, eps = 2 * c0 * lambda * lambda, u = [1e-6, -0.4e-6];
  for (const alpha of [0.01, 0.1, 0.5, 1, 3, 10, 100, 1000]) {
    const cell = { h: alpha * lambda, eps, z: [1, -1], D: [1e-9, 1e-9], fixed: 0 }, at = (v) => [c0 * Math.exp(-v), c0 * Math.exp(v)];
    const got = displacement(cell, u[1] - u[0], solveCell(cell, at(u[0]), at(u[1]), u[1] - u[0]));
    const X = 1 / Math.tanh(alpha), B = 1 / Math.sinh(alpha), want = [X * u[0] - B * u[1], B * u[0] - X * u[1]].map((v) => (eps / lambda) * v);
    // (to a part in 300 of what the grid's own sheets of charge get wrong)
    const sheet = [0, 1].map((k) => (eps / lambda) * ((u[0] - u[1]) / alpha + (k ? -1 : 1) * (alpha / 2) * u[k]));
    for (const k of [0, 1]) assert.ok(Math.abs(got[k] - want[k]) < 4e-3 * Math.max(Math.abs(sheet[k] - want[k]), 1e-9 * Math.abs(want[k])), `α ${alpha}, end ${k}: ${got[k]} against ${want[k]}, the grid's ${sheet[k]}`);
  }
});

test('a strong layer in one cell: Gouy and Chapman\'s profile, its charge and its salt, at drops to 10 kT/e', () => {
  const c0 = 100, lambda = 1e-9, eps = 2 * c0 * lambda * lambda;
  for (const u0 of [1, 4, 10]) for (const alpha of [0.2, 2, 30, 1000]) {
    const h = alpha * lambda, at = (x) => 4 * Math.atanh(Math.tanh(u0 / 4) * Math.exp(-x / lambda)), uR = at(h), cell = { h, eps, z: [1, -1], D: [1e-9, 1e-9], fixed: 0 };
    const ends = (v) => [c0 * Math.exp(-v), c0 * Math.exp(v)], r = solveCell(cell, ends(u0), ends(uR), uR - u0), [dL, dR] = displacement(cell, uR - u0, r);
    const field = (v) => ((2 * eps) / lambda) * Math.sinh(v / 2);
    near(dL, field(u0), 7e-3, `u ${u0}, α ${alpha}: the wall's charge`);
    assert.ok(Math.abs(dR - field(uR)) < 7e-3 * field(u0), `u ${u0}, α ${alpha}: what passes on, ${dR} against ${field(uR)}`);
    // the salt over the bulk's: ∫2c₀(cosh u − 1) dx, dx = −λ du/2sinh(u/2)
    const salt = r.left[0] + r.left[1] + r.right[0] + r.right[1] - 2 * c0 * h;
    assert.ok(Math.abs(salt - 4 * c0 * lambda * (Math.cosh(u0 / 2) - Math.cosh(uR / 2))) < 7e-3 * 4 * c0 * lambda * Math.cosh(u0 / 2), `u ${u0}, α ${alpha}: its salt ${salt}`);
  }
});

// Poisson and the ions' constant fluxes integrated from the left end by Runge–Kutta: the values it reaches at the
// right, what the two hats weigh, and the displacements, none of it the cell's recipe.
function shot({ h, eps, z, D, fixed }, c0, slope, N, steps = 20000) {
  const m = z.length, dx = h / steps, f = (x, y) => {
    const out = new Float64Array(y.length), rho = z.reduce((t, zi, i) => t + zi * y[i], fixed);
    for (let i = 0; i < m; i++) { out[i] = -N[i] / D[i] - z[i] * y[i] * y[m + 1]; out[m + 2 + i] = (1 - x / h) * y[i]; out[2 * m + 2 + i] = (x / h) * y[i]; }
    out[m] = y[m + 1]; out[m + 1] = -rho / eps;
    return out;
  };
  let y = Float64Array.from([...c0, 0, slope, ...c0.map(() => 0), ...c0.map(() => 0)]);
  for (let k = 0; k < steps; k++) {
    const x = k * dx, plus = (b, s) => y.map((v, i) => v + s * b[i]);
    const k1 = f(x, y), k2 = f(x + dx / 2, plus(k1, dx / 2)), k3 = f(x + dx / 2, plus(k2, dx / 2)), k4 = f(x + dx, plus(k3, dx));
    y = y.map((v, i) => v + (dx / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
  }
  return { cR: Array.from(y.subarray(0, m)), drop: y[m], left: y.subarray(m + 2, 2 * m + 2), right: y.subarray(2 * m + 2), slopeR: y[m + 1] };
}
test('a cell that carries current, over fixed charge, its field turning inside it: the amounts and the fluxes of an integration from one end', () => {
  const lambda = 1e-9, c0 = 100, eps = 2 * c0 * lambda * lambda;
  for (const [what, cell, c, slope, N] of [
    ['a salt at rest', { z: [1, -1], fixed: 0 }, [60, 180], -0.9 / lambda, [0, 0]],
    ['a current across a layer', { z: [1, -1], fixed: 0 }, [160, 70], 0.55 / lambda, [2e-2, 0]],
    ['a 2:1 salt with support, three fluxes', { z: [2, -1, 1], fixed: 0 }, [50, 180, 40], 0.5 / lambda, [1e-2, -2e-2, 1.5e-2]],
    ['a fixed charge, the field turning', { z: [1, -1], fixed: -80 }, [110, 25], -0.1 / lambda, [5e-3, 0]],
  ]) {
    const full = { h: 1.6 * lambda, eps, D: cell.z.map((_, i) => 1e-9 * (1 + i)), ...cell }, want = shot(full, c, slope, N), got = solveCell(full, c, want.cR, want.drop);
    assert.ok(want.cR.every((v) => v > 0), what);
    c.forEach((_, i) => {
      const half = full.h / 2; // (what the grid takes for the same amounts)
      for (const [side, cEnd] of [['left', c[i]], ['right', want.cR[i]]]) assert.ok(Math.abs(got[side][i] - want[side][i]) < 1e-2 * Math.abs(half * cEnd - want[side][i]), `${what}: species ${i}, ${side}: ${got[side][i]} against ${want[side][i]}, the grid's ${half * cEnd}`);
      assert.ok(Math.abs(got.flux[i] - N[i]) < 5e-3 * Math.max(...N.map(Math.abs), 1e-4), `${what}: flux ${i}: ${got.flux[i]} against ${N[i]}`);
    });
  }
});

test('the map\'s slopes: exact at rest, against differences', () => {
  const cell = { h: 5e-9, eps: 2e-16, z: [1, -1], D: [1e-9, 2e-9], fixed: 10 }, cL = [400, 25], drop = 1.2, cR = cL.map((c, i) => c * Math.exp(-cell.z[i] * drop)), kept = {};
  const value = (p) => solveCell(cell, cL.map((c, i) => c * Math.exp(p[i])), cR.map((c, i) => c * Math.exp(p[2 + i])), drop + p[4], kept), base = value([0, 0, 0, 0, 0]);
  for (let p = 0; p < 5; p++) {
    const step = 1e-5, at = (s) => value([0, 1, 2, 3, 4].map((k) => (k === p ? s * step : 0))), [a, b] = [at(1), at(-1)];
    for (const side of ['left', 'right', 'flux']) for (const i of [0, 1]) {
      const size = side === 'flux' ? 1e-9 * 400 / 5e-9 : 400 * 5e-9;
      assert.ok(Math.abs((a[side][i] - b[side][i]) / (2 * step) - base.d[p][side][i]) < 1e-4 * size, `${side} ${i} along ${p}`);
    }
  }
});

// --- in a device

// A page's supercapacitor: 1 mm of salt between two plates, each behind a compact layer of C F/m², on the default grid.
// Truth: Gouy and Chapman's layer in series with it, the two alike, and the gap far too long for them to thin its salt.
const T = 298.15, VT = (GAS_CONSTANT * T) / F, EPSR = 78.4;
const supercap = (c, C) => { const plate = (V) => ({ V, capacitance: { C, zeroCharge: 0 } }); return compile({ T, library: [aqueous(['Na+', 'Cl-'], { epsr: EPSR })], regions: [{ name: 'gap', material: 'water', length: units.mm(1), c0: { 'Na+': c, 'Cl-': c } }], contacts: { left: plate(0), right: plate(0.2) } }); };
function plateCharge(c, C, V) {
  const q = (u) => Math.sqrt(8 * EPSR * EPS0 * GAS_CONSTANT * T * c) * Math.sinh(u / 2);
  let lo = 0, hi = V / (2 * VT);
  for (let k = 0; k < 100; k++) { const u = (lo + hi) / 2; if (2 * (u * VT + q(u) / C) < V) lo = u; else hi = u; }
  return q(lo);
}
test('a supercapacitor on the default grid, its double layers a thousandth of a cell: told its charge is 27% high, and how to mend it', () => {
  for (const [c, C, off] of [[100, 0.2, 0.267], [1000, 0.2, 0.0872], [100, 0.02, 0.0275], [1, 0.2, 1.94]]) {
    const dev = supercap(c, C), r = dev.solve(), truth = plateCharge(c, C, 0.2), q = r.terminals.right.charge;
    near(q / truth - 1, off, 0.02, `${c} mol/m³, ${C} F/m²: how far off the grid is`);
    const report = check(r, { order: false }), w = r.warnings.find((x) => x.code === 'grid.error');
    assert.equal(report.gridErrors.trust, 'about');
    near(report.gridErrors.terminals.right.charge, q - truth, 0.02, 'said by check');
    const item = report.items.find((i) => i.name === 'grid');
    assert.equal(item.ok, false);
    if (c >= 100) assert.ok(item.details.diffs.every((d) => d.rel < 1e-3), 'a grid twice as fine is blind to it');
    assert.match(item.summary, /Believe the estimate: a layer of charge inside one cell looks much the same from a cell half as long$/);
    assert.ok(w, r.warnings.map((x) => x.code).join());
    assert.match(w.reading, /^(left|right) charge$/);
    near(Math.abs(w.error), q - truth, 0.02, 'said by the solve');
    assert.match(w.detail, /the (left|right) contact's charge about .* too (large|high|low) .*\. A layer of charge lies inside the cell at x = .* in region 'gap' grid: \{ hmin: .*, hmax: 5e-5, ratio: 1\.2 \}$/);
    const mended = dev.regrid(w.regrid).solve();
    assert.ok(mended.ok && mended.x.length < 200, mended.reason);
    near(mended.terminals.right.charge, truth, 0.01, 'on the grid it asks for');
    assert.ok(!mended.warnings.some((x) => /^grid/.test(x.code)), mended.warnings.map((x) => x.code).join());
  }
});

// the estimate at the state a cold solve returns: { r, est, off(key, truth) }
function estimated(dev, call) {
  let est;
  const r = dev.solve({ ...call, numerics: { [ACCEPTED]: (a) => { est = gridError(a, { cold: true }); } } });
  assert.ok(r.ok && est?.ok, r.reason ?? est?.reason);
  return { r, est, readings: new Map(gridReadings(ownerOf(r).model, r.state, est).map((q) => [q.key, q])) };
}
// stress's device k of a family, its cells f times shorter
function device(family, k, f = 1) {
  const { def, plan } = families[family](rng(hash(family) + k)), dev = compile(def);
  const V0 = plan.relative ? dev.solve({ I: { [plan.side]: 0 } }).terminals[plan.side].V : 0, call = { V: { [plan.side]: V0 + plan.V } };
  return { call, dev: f === 1 ? dev : dev.regrid({ regions: finerGrid(def, ownerOf(dev.solve(call)).model.spec, f) }) };
}
// Each truth is the same device on cells 8 and 16 times shorter, extrapolated (second order), or 16 and 32 where
// those hadn't settled.
test('electrodes and cells from the stress families, 2 to 71% off: each said to a twentieth of its error', () => {
  for (const [family, k, key, truth, off] of [
    ['echem', 1, 'left supply e-', -0.000901737, 0.214], ['echem', 9, 'left current', -10.9552, -0.331], ['echem', 15, 'face 0:0', 5.05676e-6, 0.194], ['echem', 25, 'right current', -11.6018, -0.228],
    ['echem', 42, 'face 1:0', -5.14415e-7, -0.408], ['echem', 55, 'face 1:0', 2.11311e-12, 0.714], ['echem', 58, 'right supply e-', 2.67684e-7, 0.209], ['echem', 80, 'right supply Fe3+', 1.08244e-7, 0.64],
    ['cell', 28, 'region:0 stored', -0.123269, -0.0203], ['cell', 81, 'right charge', 0.108078, 0.0359],
  ]) {
    const { dev, call } = device(family, k), { est, readings } = estimated(dev, call), q = readings.get(key), scale = Math.max(q.scale, Math.abs(truth)), what = `${family} ${k}, ${key}`;
    near((q.value - truth) / scale, off, 0.02, `${what}: how far off the grid is`);
    near(q.error, q.value - truth, 0.05, `${what}: the error said`);
    assert.ok(est.layers.length > 0, what); assert.equal(trustOf(est), 'about', what);
  }
});

test('and where the grid is right, it says so: layers in a cell that move no reading by 1%', () => {
  let solved = 0;
  for (const [family, ks] of [['echem', [22, 37, 54, 82]], ['cell', [16, 23, 78]], ['mos', [0, 4, 6, 9, 10, 13]]]) for (const k of ks) {
    const { dev, call } = device(family, k), { r, est } = estimated(dev, call);
    solved += est.layers.length > 0;
    assert.ok(!r.warnings.some((w) => w.code === 'grid.error'), `${family} ${k}: ${r.warnings.map((w) => w.message).join('; ')}`);
  }
  assert.equal(solved, 13);
});

test('a charge is warned of at a blocking contact, which has nothing else to read, and nowhere else: check has it', () => {
  const charge = ({ r, est, readings }) => ({ off: Math.max(...['left', 'right'].map((t) => Math.abs(readings.get(`${t} charge`).relative) || 0)), trust: trustOf(est), warned: r.warnings.find((w) => w.code === 'grid.error')?.reading });
  // stress's cell 3, a current between two baths, and its cell 5, a bath and a blocking plate
  const moving = device('cell', 3), still = device('cell', 5);
  const a = charge(estimated(moving.dev, moving.call)), b = charge(estimated(still.dev, still.call));
  assert.ok(a.off > 0.015 && a.trust === 'about'); assert.equal(a.warned, undefined);
  assert.ok(b.off > 0.015 && b.trust === 'about'); assert.match(b.warned, / charge$/);
  // a gold contact on n-silicon at 0 V: its charge 5% off and more, and nobody's reading
  const si = { T: 300, library: [semiconductor('Si')], regions: [{ name: 's', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, grid: { hmin: 4e-8, hmax: 5e-8 } };
  si.contacts.left = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, capacitance: { C: 10, zeroCharge: vacuumZeroCharge(si, 5.0, { material: 'Si', anchor: 'e-', offset: 4.05 }) } };
  const c = charge(estimated(compile(si), {}));
  assert.ok(c.off > 0.05, `${c.off}`); assert.equal(c.warned, undefined);
});

test('a plate with no charge to speak of, beside one that has, is no alarm, though its few are all the grid\'s', () => {
  // φ = V_T(x/L)³ over the fixed charge that makes it: none on the left plate, 3εV_T/L on the right. The grid puts h²/L² of εV_T/L on the left.
  const L = 1e-6, vt = (GAS_CONSTANT * 300) / F, eps = 10 * EPS0, plate = (V) => ({ V, phi: { type: 'pinned', zeroCharge: 0 } });
  for (const [cells, warned] of [[10, false], [4, true]]) {
    const r = compile({ T: 300, species: [{ name: 'X', z: 0 }], materials: { m: { epsr: 10, species: { X: { D: 1e-9, mu0: 0, cRef: 1 } } } }, regions: [{ name: 'film', material: 'm', length: L, c0: { X: 1 }, fixedCharge: { x: [0, L], values: [0, (-6 * eps * vt) / (L * L)] } }], contacts: { left: plate(0), right: plate(vt) }, grid: { hmax: L / cells, minCells: cells } }).solve(), unit = (eps * vt) / L;
    assert.ok(r.ok, r.reason);
    near(Math.abs(r.terminals.left.charge), unit / (cells * cells), 1e-6, 'the left plate\'s, all of it error'); near(Math.abs(r.terminals.right.charge), 3 * unit, 0.03, 'the right plate\'s');
    near(Math.abs(check(r, { refine: false }).gridErrors.terminals.left.charge), unit / (cells * cells), 1e-6, 'check has it');
    assert.equal(r.warnings.some((w) => w.code === 'grid.error'), warned, `${cells} cells`);
  }
});

test('recombination inside a Schottky diode\'s depletion layer, on cells as long as a third of it, its first one solved again: the total, 93% of it gone, to 3%', () => {
  const tau = 1e-9, diode = { T: 300, library: [semiconductor('Si')], regions: [{ name: 's', material: 'Si', length: 2e-6, donors: units.perCm3(1e16) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: -0.35 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }], grid: { hmin: 1.2e-7, hmax: 1.5e-7 } };
  diode.contacts.left = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, capacitance: { C: 10, zeroCharge: vacuumZeroCharge(diode, 4.85, { material: 'Si', anchor: 'e-', offset: 4.05 }) } };
  const dev = compile(diode), { r, est, readings } = estimated(dev, {}), truth = dev.regrid({ hmin: 2e-9, hmax: 2e-8, ratio: 1.1 }).solve().bulkReactions[0].total, q = readings.get('bulk 0');
  assert.ok(est.layers.length === 1 && trustOf(est) === 'about');
  assert.ok(Math.abs(q.error / (q.value - truth) - 1) < 0.03, `${q.error} of ${q.value - truth}`);
  assert.ok(Math.abs((q.value - truth) / truth + 0.93) < 0.005);
  const item = check(r, { order: false }).items.find((i) => i.name === 'grid');
  assert.equal(item.ok, false);
  assert.match(item.summary, /about 93% too small by the estimate, about 85% too small by the finer solve's change\. Cells this coarse are past what one halving can measure: refine the grid \(dev\.regrid\) and check again$/);
});

test('a silver electrode refined three times over: the cell\'s own solution hands over to the expansion, one sign throughout', () => {
  // (stress's echem 11, 1.15 RT of silver\'s level spent across its first cell; its current on 32 and 64 times shorter cells, extrapolated)
  const truth = -3.33180655, said = [1, 2, 4, 8].map((f) => { const { dev, call } = device('echem', 11, f), { r, est, readings } = estimated(dev, call); return { layers: est.layers.length, ratio: readings.get('left current').error / (r.terminals.left.current - truth) }; });
  assert.deepEqual(said.map((q) => q.layers), [1, 1, 0, 0]);
  for (const [k, { ratio }] of said.entries()) assert.ok(ratio > 0.7 && ratio < 1.05, `${2 ** k} times shorter: ${ratio} of the error`);
});
