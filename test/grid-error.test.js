// The grid's error in a reading, estimated from the solution and Newton's own factor (src/grid-error.js),
// against devices whose continuum solution is known in closed form, and against refined solves.
//
// A–E are manufactured solutions, each isolating one kind of row: a closed amount, its target, the charge a
// held potential reads, the rows Newton makes of islands, cuts and laws, and a reaction's total. A linear
// profile would absorb most of these terms (a box's integral, a flux's bow and a source's slope are all zero
// on it), so each solution here is curved. Signs are grid minus continuum throughout.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY as F, GAS_CONSTANT, EPS0, AVOGADRO } from '../src/index.js';
import { ohmic, bath, aqueous, semiconductor, metal } from '../src/kit.js';
import { compile as compileCore } from '../src/compile.js';
import { solve, ACCEPTED, makeRowPlan } from '../src/steady.js';
import { gridError, primitives, assembleDefect, solveDefect, moments, boxMoment, derivatives, fluxDefect, sourceDefect, beamDefect } from '../src/grid-error.js';
import { form } from '../src/forms.js';
import { families, rng, hash } from '../bench/families.js';
import { terminalCuts, chooseCuts } from '../src/terminal-cuts.js';

const T = 300, RT = GAS_CONSTANT * T, VT = RT / F, L = 1e-6;
// a solve and the estimate made beside it, at its own factor
function estimated(dev, call = {}, how) {
  const seen = new Map();
  const r = dev.solve({ ...call, numerics: { [ACCEPTED]: (a) => seen.set(a.state.u, gridError(a, how)) } });
  assert.ok(r.ok, r.reason);
  const est = seen.get(r.state.u);
  assert.ok(est, 'the state returned is one Newton accepted with its factor live');
  return { r, est, error: (key) => { assert.ok(est.ok, est.reason); const x = est.readings.get(key); assert.ok(x, `no reading ${key}: ${[...est.readings.keys()].join(', ')}`); return x.error; } };
}
const near = (got, want, tol, what) => assert.ok(Math.abs(got - want) <= tol, `${what ?? ''} ${got} for ${want} (within ${tol})`);

test('a segment\'s defect: what a source, its slope and a bowed potential leave between the flux at its middle and the fitted one, against quadrature', () => {
  // the fitted flux is ∫N e^ψ/∫e^ψ_lin: for N = N₀ + s·(x − m) + s′(x − m)²/2, ψ = P·t + bow, by Simpson's rule
  const h = 2;
  const fitted = (P, N, bow) => {
    let num = 0, den = 0;
    for (let k = 0; k <= 4000; k++) {
      const t = k / 4000, w = k === 0 || k === 4000 ? 1 : k % 2 ? 4 : 2, line = Math.exp(P * t - Math.max(P, 0));
      num += w * N((t - 0.5) * h) * line * Math.exp((bow * h * h * t * (t - 1)) / 2); den += w * line;
    }
    return num / den;
  };
  for (const P of [0, 0.1, -0.1, 0.49, 0.51, -3, 8, 40]) {
    near(fluxDefect(h, 0, P, 0, 3, 0), -fitted(P, (x) => 3 * x, 0), 1e-9 * 3 * h, `a constant source at P ${P}`);
    near(fluxDefect(h, 0, P, 0, 0, 5), -fitted(P, (x) => (5 * x * x) / 2, 0), 1e-9 * 5 * h * h, `its slope at P ${P}`);
    // (first order in the bow: N_true/N_fitted − 1 → −β)
    const bow = 1e-4;
    near(fluxDefect(h, 1, P, bow, 0, 0), 1 / fitted(P, () => 1, bow) - 1, 2e-3 * bow * h * h * moments(P).W + 1e-12, `the bow at P ${P}`);
    // a source on a part of the segment, by its integral: the same number where it covers the whole
    near(sourceDefect(7, h, P, (a, b) => 3 * (b - a)), fluxDefect(h, 0, P, 0, 3, 0), 1e-10 * 3 * h, `a source by its integral at P ${P}`);
    const edge = -0.37, lit = (a, b) => 3 * Math.max(0, Math.min(b, 8 + edge) - a);
    near(sourceDefect(7, h, P, lit, [8 + edge]), -fitted(P, (x) => (x < edge ? 3 * (x - edge) : 0), 0), 2e-3 * 3 * h, `a source that stops inside the segment at P ${P}`);
  }
  // a beam that fills the segment, in closed form: the same number as its integral, from either side, thin cells and thick, its
  // decay against the drift (where a light passes as much as P carries, 0)
  for (const down of [1, -1]) for (const q of [0.049, 0.051, 0.3, 2, 9, 60]) for (const P of [0, 1e-7, 0.3, -0.3, 2, -2, 18, -18, 300, -300]) {
    const alpha = q / h, from = down > 0 ? 7 : 7 + h, fall = (x) => Math.exp(-alpha * Math.abs(x - from)), size = -Math.expm1(-q);
    const total = (a, b) => (down > 0 ? fall(a) : fall(b)) * -Math.expm1(-alpha * (b - a));
    const beam = { from: 0, to: 20, alpha, runs: [[5, 15]], total, at: (x) => ({ value: alpha * fall(x), slope: -down * alpha * alpha * fall(x) }) };
    near(beamDefect(beam, 7, h, P), sourceDefect(7, h, P, total), 1e-4 * size, `a beam at αh ${q}, P ${P}, ${down}`);
  }
  // the series below |P| = 1/2 meets the closed form there
  near(moments(0.5 - 1e-12).W, moments(0.5 + 1e-12).W, 1e-12);
});

test('a box\'s defect and the derivatives it reads: exact for a parabola on an uneven grid, inside and at an end', () => {
  const h = [0.3, 0.5, 0.2, 0.7], x = [0, 0.3, 0.8, 1, 1.7], f = (t) => 2 - 3 * t + 4 * t * t, I = (t) => 2 * t - 1.5 * t * t + (4 * t * t * t) / 3;
  const { d1, d2 } = derivatives(h, x.map(f));
  x.forEach((t, k) => {
    near(d1[k], -3 + 8 * t, 1e-12); near(d2[k], 8, 1e-12);
    const hL = k ? h[k - 1] : 0, hR = k < 4 ? h[k] : 0;
    near(boxMoment(hL, hR, d1[k], d2[k]), I(t + hR / 2) - I(t - hL / 2) - ((hL + hR) / 2) * f(t), 1e-13, `node ${k}`);
  });
});

const tracer = { T, species: [{ name: 'X', z: 0 }], materials: { m: { epsr: 10, species: { X: { D: 1e-9, cRef: 1, mu0: 0 } } } } };

test('A. a sealed tracer in a linear grade: the amount kept is the only error, e_η = ln[(h/2)coth(h/2)]', () => {
  for (const n of [4, 8, 16]) {
    const dev = compile({ ...tracer, regions: [{ name: 'film', material: 'm', length: L, c0: { X: 1 }, grade: { species: { X: { mu0: { x: [0, L], values: [0, -RT] } } } } }], contacts: {}, grid: { minCells: n } });
    const { r, est } = estimated(dev), t = 0.5 / n, exact = Math.log(t / Math.tanh(t));
    near(Math.log(Math.exp(0) / Math.expm1(1) / r.c.X[0]), exact, 1e-10, 'the solve is that far off');
    // (second order: the estimate's own error falls as h⁴, the tangent's as h⁴ too)
    est.correction.forEach((e) => near(e, exact, 0.2 * exact * t, `${n} cells`));
  }
});

test('B. a c0 that peaks between the nodes: the dose a cold start misses is an error of its target, none of a kept amount\'s', () => {
  const dev = compile({ ...tracer, regions: [{ name: 'film', material: 'm', length: L, c0: { X: { x: [0, L / 8, L / 4, L], values: [1, 3, 1, 1] } } }], contacts: {}, grid: { minCells: 4 } });
  // the nodes read 1 everywhere, the continuum's mean is 1.25: e = δc/c = 0.25 to first order
  const cold = estimated(dev, {}, { cold: true });
  near(cold.r.c.X[0], 1, 1e-12);
  cold.est.correction.forEach((e) => near(e, 0.25, 1e-10));
  assert.equal(cold.est.target, 'c0');
  assert.equal(estimated(dev).est.target, 'c0', 'found from the amounts the state holds');
  const kept = estimated(dev, {}, { cold: false });
  assert.equal(kept.est.target, 'kept');
  kept.est.correction.forEach((e) => near(e, 0, 1e-12));
});

test('C. φ = V_T(x/L)³ over its fixed charge: the plates\' charges are off by −h² and +h² and nothing else is; held at no charge, the left\'s V is off by +h²V_T', () => {
  const wall = (drive) => ({ ...drive, phi: { type: 'pinned', zeroCharge: 0 } });
  for (const n of [4, 8, 16]) {
    const eps = 10 * EPS0, q0 = (eps * VT) / L, h2 = 1 / (n * n);
    const film = { name: 'film', material: 'm', length: L, c0: { X: 1 }, fixedCharge: { x: [0, L], values: [0, (-6 * eps * VT) / (L * L)] } };
    const run = (left) => estimated(compile({ ...tracer, regions: [film], contacts: { left: wall(left), right: wall({ V: VT }) }, grid: { minCells: n } })).error;
    const held = run({ V: 0 });
    near(held('left charge') / q0, -h2, 1e-12, 'the left charge'); near(held('right charge') / q0, h2, 1e-12, 'the right charge');
    const floating = run({ I: 0 });
    near(floating('left V') / VT, h2, 1e-12, 'the floating V');
    near(floating('left charge') / q0, 0, 1e-12, 'its charge'); near(floating('right charge') / q0, 0, 1e-12, 'the far charge');
  }
});

test('D. the rows Newton solves: an island\'s sum, a terminal\'s cut and the laws take the defect of the transfers that cross them, at 2⁶⁵ of one that doesn\'t', () => {
  // Six rows and two held boxes; b = (3, K, 11, 13) on the transfers 6→0→1→2→7. Rows 0 and 1 are an island
  // pinned at 0, the left supply (gauge 2) is read at a cut, rows 3 and 5 are taken by a law, +17 bordered
  // and −19 in place. K crosses nothing read: the members' sums would lose the −8 beside 2⁶⁵.
  for (const fold of [false, true]) for (const K of [5, 2 ** 65]) {
    const n = 6, unit = (i) => form([i], [1]);
    const channels = [[6, 0], [0, 1], [1, 2], [2, 7]].map(([i, j], index) => ({ index, carries: 'species', slot: -1, ends: [{ row: i, nu: -1 }, { row: j, nu: 1 }], law: {}, offset: index, inputs: [{ form: unit(0) }] }));
    const J = Array.from({ length: n }, (_, i) => ({ form: unit(i), scatter: i === 0 && fold ? form([0, 4], [1, 2]) : unit(i) }));
    const layout = { n, stores: [], channels, terminalSlot: [4, -1], terminalFold: [fold ? [[0, 2]] : [], []],
      node: [1, 2, 3, 2, 0, 1], gauge: [2, 2, 2, 0, 1, 0], kind: ['level', 'level', 'level', 'level', 'V', 'level'],
      rowKind: ['balance', 'balance', 'balance', 'balance', 'terminal', 'balance'],
      readbacks: [{ index: 6, node: 0, terminal: 0, gauge: 2, kind: 'supply' }, { index: 7, node: 4, terminal: 1, gauge: 2, kind: 'supply' }],
      stencils: { J, M: [], normJ: new Array(n).fill(1) }, sizes: [n], border: 0 };
    const model = { layout, terminals: [{ name: 'left' }, { name: 'right' }], drive: () => ({ conserved: [] }) };
    const laws = [3, 5].map((row) => ({ row, local: row === 5, terms: [{ store: { inputs: [{ form: unit(row) }] } }] }));
    const b = Float64Array.of(3, K, 11, 13), { assembled } = assembleDefect(layout, { b, a: [] });
    if (K === 5) assert.deepEqual([...assembled], [-2, -6, -2, 0, fold ? -10 : -6, 0]);
    // (the cut of least conductance: through the contact's own transfer, or its own row)
    const cuts = chooseCuts(model, terminalCuts(model, new Set([3, 5])), { slopes: [5, 1, 4, 6] }, 7);
    assert.equal(cuts[0].at, fold ? -1 : 1);
    const border = makeRowPlan(model, laws, [{ pin: 0, rows: [0, 1] }], cuts);
    const op = border.plan.bind({ J: new Array(n).fill(1), M: [], fixed: border.fixed, laws: [1, 1], a: 1, b: 0 });
    op.factor({ probe: false });
    const { e, reason } = solveDefect({ model, op, plan: border.plan, border }, { b }, assembled, [17, -19]);
    assert.ok(e, reason);
    // the island's level −8 − e₁ = −2 (with K = 5), the cut's voltage the sum over what crosses it
    const want = [-8 + (K + 1), K === 5 ? -6 : 11 - K - 0, -2, 17, -6, -19];
    if (K === 5) want.forEach((v, i) => near(e[i], v, 1e-10, `e${i}`));
    else { near(e[2], -2, 1e-10); near(e[3], 17, 1e-10); near(e[5], -19, 1e-10); near(e[0] + e[1], -8, 1e-9 * 2 ** 65); }
  }
});

test('E. A ⇌ B between held ends, A = 2 + cosh x: the reaction\'s total and the supplies that feed it are off by the box\'s rule and by the samples, both', () => {
  // D/L² = 1/s, k = 0.5/s: the net rate is cosh x, its integral sinh 1
  const mat = { D: L * L, cRef: 1, mu0: 0 };
  const end = (x) => ({ species: Object.fromEntries(['A', 'B'].map((k, i) => [k, { type: 'equilibrium', mu: RT * Math.log(2 + (1 - 2 * i) * Math.cosh(x)) }])) });
  for (const [n, tol] of [[4, 0.02], [8, 0.005], [16, 0.0015]]) {
    const dev = compile({ T, species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }], materials: { m: { epsr: 0, species: { A: mat, B: mat } } },
      regions: [{ name: 'film', length: L, material: 'm' }], contacts: { left: end(0), right: end(1) }, bulkReactions: [{ equation: 'A = B', kf: { m: 0.5 } }], grid: { minCells: n } });
    const { r, error } = estimated(dev), truth = r.bulkReactions[0].total / L - Math.sinh(1);
    near(error('bulk 0') / L, truth, tol * truth, `the total on ${n} cells`);
    // the flux of A at x is −sinh x: none enters at 0, sinh 1 at 1
    const right = r.terminals.right.supply.A / L - Math.sinh(1), left = r.terminals.left.supply.A / L;
    near(error('right supply A') / L, right, tol * truth, 'the right supply'); near(error('left supply A') / L, left, tol * truth, 'the left supply');
    near(error('left supply A') + error('right supply A'), error('bulk 0'), 1e-12 * L, 'what is supplied is what reacts');
  }
});

// round24/c's photoconductor: n-Si 1e15 cm⁻³, 300 µm, ohmic ends, a uniform lamp, e⁻ + h⁺ recombination
const bar = (grid) => {
  const N = units.perCm3(1e15), tau = 1e-6, length = 300e-6;
  return { T, library: [semiconductor('Si')], regions: [{ name: 'bar', material: 'Si', length, donors: N }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (tau * N) } }], light: { lamp: { material: 'Si', rate: (1e-3 * 1e21) / tau / AVOGADRO } }, grid };
};

test('a photoconductor\'s gain, the difference of two currents: the two signed errors subtracted give the gain\'s, 6.7% at 100 V on 89 nodes and the change of sign at 1 V', () => {
  const span = 300e-6;
  // references: the same device on h_max L/9600, h_min 1 nm, ratio 1.05 (Astra's, 11 Dec 2026)
  for (const [V, grid, ref, tol] of [[100, { hmin: 10e-9, hmax: span / 10 }, 2.1516183512178224, 0.01], [10, { hmin: 10e-9, hmax: span / 100 }, 2.0179337074911587, 0.01], [1, { hmin: 10e-9, hmax: span / 300 }, 1.1531478674157896, 0.03]]) {
    const lit = compile(bar(grid)), dark = lit.edit({ 'light/lamp/rate': 0 });
    const a = estimated(lit, { from: lit.solve(), V: { right: V } }), b = estimated(dark, { from: dark.solve(), V: { right: V } });
    const FG = F * a.r.light.lamp.total, gain = (a.r.terminals.right.current - b.r.terminals.right.current) / FG;
    const predicted = (a.error('right current') - b.error('right current')) / FG;
    near(predicted, gain - ref, tol * Math.abs(gain - ref), `${V} V`);
    assert.equal(a.error('light lamp'), 0);
  }
});

const salt = (contacts, extra = {}) => ({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 78.3, T }), metal('Pt')], regions: [{ name: 'metal', material: 'Pt', length: 1e-6 }, { name: 'cell', material: 'water', length: 50e-9, c0: { 'K+': 10, 'Cl-': 10 } }], contacts, ...extra });
const junction = (contacts, grid = { hmin: 4e-9, hmax: 60e-9 }) => ({ T, library: [semiconductor('Si')], regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }, { name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }],
  contacts, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-8, tauP: 1e-8 } } }], grid });

test('a diode held at a voltage and at the current it passes there: I\'s error is −dI/dV times V\'s, through the plain rows and through the cut', () => {
  const V = 0.5, held = compile(junction({ left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) })), at = estimated(held, { V: { left: V } });
  const I = at.r.terminals.left.current, up = held.solve({ from: at.r, V: { left: V + 1e-4 } }), down = held.solve({ from: at.r, V: { left: V - 1e-4 } });
  const g = (up.terminals.left.current - down.terminals.left.current) / 2e-4;
  const driven = estimated(held, { from: at.r, I: { left: I } });
  near(driven.r.terminals.left.V, V, 1e-9);
  assert.equal(driven.error('left current'), 0);
  assert.ok(Math.abs(at.error('left current') / I) > 1e-3, 'an error worth reading');
  near(driven.error('left V'), -at.error('left current') / g, 1e-5 * Math.abs(at.error('left current') / g));
  // and behind a resistance, both: I = (V_s − V)/R
  const R = 0.5 / I, behind = estimated(held, { from: at.r, V: { left: V + I * R }, R: { left: R } });
  near(behind.error('left current'), -behind.error('left V') / R, 1e-9 * Math.abs(behind.error('left V') / R));
  near(behind.error('left current'), at.error('left current') / (1 + R * g), 1e-5 * Math.abs(at.error('left current')));
  // against the same device four and eight times finer: the second order's limit, (16·a₄ … )
  const fine = [4, 8].map((f) => compile(junction({ left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, { hmin: 4e-9 / f, hmax: 60e-9 / f, ratio: 1.2 ** (1 / f) })).solve({ V: { left: V } }).terminals.left.current);
  const limit = fine[1] + (fine[1] - fine[0]) / 3;
  near(at.error('left current'), I - limit, 0.1 * Math.abs(I - limit), 'the estimate against refined solves');
});

test('a face\'s ties shared or kept as multipliers: one estimate', () => {
  const def = { T, species: semiconductor('Si').species, materials: semiconductor('Si').materials, regions: [{ name: 'p', material: 'Si', length: 1e-6, fixedCharge: -units.perCm3(1e16) * F }, { name: 'n', material: 'Si', length: 1e-6, fixedCharge: units.perCm3(1e17) * F }],
    contacts: Object.fromEntries(['left', 'right'].map((s) => [s, { terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk', V: 0 }])), grid: { hmin: 4e-9, hmax: 60e-9 } };
  const errors = ['shared', 'multipliers'].map((ties) => {
    let est;
    const r = solve(compileCore(def, { ties }), null, { V: { left: 0.4 } }, { [ACCEPTED]: (a) => { est = gridError(a); } });
    assert.ok(r.ok && est.ok, r.reason ?? est.reason);
    return est.readings;
  });
  for (const [k, { error }] of errors[0]) near(errors[1].get(k).error, error, 1e-6 * Math.abs(error) + 1e-18, k);
  assert.ok(Math.abs(errors[0].get('left current').error) > 0);
});

test('an electrode\'s current through its diffuse layer: within 6% of a 7% error, its wall cells solved again, and within 3% two refinements on, where none is', () => {
  // stress's echem 6: copper in 37 mM CuCl₂, 39 mV across 155 µm, the layers on cells a ninth of λ_D. The
  // current is the Frumkin factor's, 17 times more wrong than the charge that sets it.
  const { def, plan } = families.echem(rng(hash('echem') + 6)), call = { V: { right: plan.V } };
  const at = (f) => compile({ ...def, grid: { hmin: def.grid.hmin / f, hmax: def.grid.hmax / f, ratio: def.grid.ratio ** (1 / f) } });
  const runs = [1, 4].map((f) => estimated(at(f), call)), far = [8, 16].map((f) => at(f).solve(call).terminals.right.current), limit = far[1] + (far[1] - far[0]) / 3;
  const [coarse, finer] = runs.map(({ r, error, est }) => ({ off: r.terminals.right.current / limit - 1, said: error('right current') / limit, layers: est.layers.length, faces: [error('face 0:0'), error('face 1:0')] }));
  near(coarse.off, 0.0746, 0.0005); near(coarse.said, coarse.off, 0.06 * coarse.off); assert.deepEqual([coarse.layers, finer.layers], [1, 0]);
  near(finer.said, finer.off, 0.03 * finer.off);
  // Cu²⁺ + 2 e⁻: each face passes the terminal's current, its error and all
  for (const f of finer.faces) near(Math.abs(f) * 2 * F, Math.abs(finer.said * limit), 1e-6 * Math.abs(finer.said * limit));
});

// Each kind of term in a device of its own, against the same device refined (the limit of the last two
// refinements at second order): [name, (f) → [definition, call], the refinement judged, its two references,
// the reading, its error there (relative), the estimate's tolerance (a share of that error)]
const um = 1e-6, g = (hmin, hmax, f) => ({ hmin: hmin / f, hmax: hmax / f, ratio: 1.2 ** (1 / f) });
const Si = (o) => ({ T, library: [semiconductor('Si')], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-8, tauP: 1e-8 } } }], ...o });
const pn = [{ name: 'p', material: 'Si', length: 2 * um, acceptors: units.perCm3(1e17) }, { name: 'n', material: 'Si', length: 8 * um, donors: units.perCm3(1e16) }];
const X = (D) => ({ D, mu0: 0, cRef: 1000 });
const level = (c, z) => (z ? { type: 'equilibrium', offset: (VT / z) * Math.log(c / 1000) } : { type: 'equilibrium', mu: RT * Math.log(c / 1000) });
const side = (c) => ({ terminal: 'X-', V: 0, phi: 'bulk', species: { 'A+': level(c[0], 1), 'L-': level(c[1], -1), AL: level(c[2], 0), 'X-': level(c[3], -1) } });
const DEVICES = [
  ['strictly neutral, φ bent by the fluxes alone: a liquid junction at I = 0', (f) => [{ T, library: [aqueous(['H+', 'K+', 'Cl-'], { epsr: 0, T, D: { 'H+': 9.3e-9 } })], regions: [{ name: 's', material: 'water', length: 100 * um, c0: { 'H+': 10, 'K+': 10, 'Cl-': 20 } }],
    contacts: { left: bath({ 'H+': 100, 'K+': 1, 'Cl-': 101 }, { reference: 'Cl-', V: 0 }), right: bath({ 'H+': 1, 'K+': 10, 'Cl-': 11 }, { reference: 'Cl-', V: 0 }) }, grid: { minCells: 8 * f } }, { I: { right: 0 } }], 2, [8, 16], 'right V', -0.00196, 0.03],
  ['strictly neutral over a table of fixed charge, its bend at a node', (f) => [{ T, library: [aqueous(['K+', 'Na+', 'Cl-'], { epsr: 0, T })], regions: [{ name: 's', material: 'water', length: 100 * um, fixedCharge: { x: [0, 50 * um, 100 * um], values: [0, -8 * F, 0] }, c0: { 'K+': 10, 'Na+': 1, 'Cl-': 11 } }],
    contacts: { left: bath({ 'K+': 30, 'Na+': 1, 'Cl-': 31 }, { reference: 'Cl-', V: 0 }), right: bath({ 'K+': 2, 'Na+': 8, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }) }, grid: { minCells: 8 * f } }, { V: { right: 0.1 } }], 1, [4, 8], 'left supply K+', 0.0082, 0.02],
  ['strictly neutral with a reaction, sources in every cell', (f) => [{ T, species: [['A+', 1], ['L-', -1], ['AL', 0], ['X-', -1]].map(([name, z]) => ({ name, z })), materials: { w: { epsr: 0, species: { 'A+': X(2e-9), 'L-': X(1e-9), AL: X(0.5e-9), 'X-': X(2e-9) } } }, regions: [{ name: 's', material: 'w', length: 20 * um, c0: { 'A+': 20, 'L-': 10, AL: 1, 'X-': 10 } }],
    contacts: { left: side([30, 20, 1, 10]), right: side([12, 2, 10, 10]) }, bulkReactions: [{ equation: 'A+ + L- = AL', kf: { w: 1 } }], grid: { minCells: 8 * f } }, { V: { right: 0.02 } }], 8, [32, 64], 'left current', 1.28e-4, 0.1],
  ['a lamp over a quarter of one cell', (f) => [Si({ bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }], regions: [{ name: 'b', material: 'Si', length: 20 * um, donors: units.perCm3(1e15) }], light: { lamp: { material: 'Si', rate: 1, from: 4.1 * um, to: 4.35 * um } }, grid: { minCells: 20 * f } }), { V: { right: 0.5 } }], 1, [32, 64], 'bulk 0', -0.053, 0.05],
  ['a beam absorbed within a cell, in a junction', (f) => [Si({ regions: pn, light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e7, toward: '-x' } }, grid: g(5e-9, 0.4 * um, f) }), { V: { left: 0.3 } }], 2, [4, 8], 'left current', 0.00068, 0.1],
  ['a doping table with a slope between two steps', (f) => [Si({ regions: [{ name: 'b', material: 'Si', length: 2 * um, donors: { x: [0, 0.7 * um, 0.9 * um, 2 * um], values: [1e16, 1e16, 2e17, 2e17].map(units.perCm3) } }], grid: { minCells: 60 * f } }), { V: { right: 0.2 } }], 2, [4, 8], 'left charge', 0.00071, 0.03],
  ['a straight μ° grade carrying a flux', (f) => [{ T, species: [{ name: 'X', z: 0 }, { name: 'Y', z: 0 }], materials: { m: { epsr: 0, species: { X: { D: 1e-9, mu0: 0, cRef: 1 }, Y: { D: 2e-9, mu0: 0, cRef: 1 } } } }, regions: [{ name: 's', material: 'm', length: 10 * um, grade: { species: { X: { mu0: { x: [0, 10 * um], values: [0, -3 * RT] } } } } }],
    contacts: { left: { species: { X: { type: 'equilibrium', mu: 0 }, Y: 'blocked' } }, right: { species: { X: 'blocked', Y: { type: 'equilibrium', mu: -RT } } } }, bulkReactions: [{ equation: 'X = Y', kf: { m: 50 } }], grid: { minCells: 8 * f } }, {}], 4, [8, 16], 'bulk 0', 0.0020, 0.03],
  ['a sealed salt cell: two amounts kept, two plates', (f) => [{ T, library: [aqueous(['K+', 'Cl-'], { epsr: 78.3, T })], regions: [{ name: 's', material: 'water', length: 40e-9, c0: { 'K+': 5, 'Cl-': 5 } }], contacts: Object.fromEntries(['left', 'right'].map((s) => [s, { V: 0, capacitance: { C: 0.2, zeroCharge: 0 } }])), grid: g(0.5e-9, 3e-9, f) }, { V: { right: 0.1 } }], 1, [4, 8], 'right charge', 0.0034, 0.02],
  ['a membrane between resolved layers, crossed by permeabilities', (f) => [{ T, library: [aqueous(['K+', 'Na+', 'Cl-'], { epsr: 78.3, T })], regions: [['i', { 'K+': 100, 'Na+': 10, 'Cl-': 110 }], ['o', { 'K+': 5, 'Na+': 105, 'Cl-': 110 }]].map(([name, c0]) => ({ name, material: 'water', length: 60e-9, c0 })),
    interfaces: { 'i|o': { capacitance: { C: 0.01 }, species: { 'K+': { type: 'permeability', P: 1e-2 }, 'Na+': { type: 'permeability', P: 1e-3 }, 'Cl-': 'blocked' } } }, contacts: { left: bath({ 'K+': 100, 'Na+': 10, 'Cl-': 110 }, { reference: 'Cl-', V: 0 }), right: bath({ 'K+': 5, 'Na+': 105, 'Cl-': 110 }, { reference: 'Cl-', V: 0 }) }, grid: g(0.3e-9, 5e-9, f) }, { V: { right: 0.06 } }], 1, [4, 8], 'left current', 1.76e-4, 0.03],
];
for (const [name, make, f, refs, key, size, tol] of DEVICES) test(`${name}: the estimate against refined solves`, () => {
  const read = (r) => { const [, who, what] = /^(\S+) (.*)$/.exec(key) ?? []; return who === 'bulk' ? r.bulkReactions[0].total : /^supply/.test(what) ? r.terminals[who].supply[what.slice(7)] : r.terminals[who][what]; };
  const solve = (k) => { const [def, call] = make(k); return [compile(def), call]; };
  const { r, error } = estimated(...solve(f)), [a, b] = refs.map((k) => { const [dev, call] = solve(k); return read(dev.solve(call)); }), limit = b + (b - a) / 3;
  const off = read(r) - limit;
  near(off / Math.abs(limit), size, 0.05 * Math.abs(size), 'the error itself');
  near(error(key), off, tol * Math.abs(off), key);
});

test('an observer changes nothing: the state, the readings and the diagnostics of a solve are the same to the bit, estimated or not', () => {
  const cases = [
    [compile(bar({ hmin: 10e-9, hmax: 30e-6 })), { V: { right: 10 } }],
    [compile(junction({ left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) })), { I: { left: 10 } }],
    [compile(salt({ left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }) }, { interfaces: { 'metal|cell': { capacitance: { C: 0.2, zeroCharge: 0 } } } })), { V: { left: 0.1 } }],
  ];
  for (const [dev, call] of cases) {
    const plain = dev.solve(call), { r, est } = estimated(dev, call);
    assert.ok(est.ok, est.reason);
    for (const k of ['u', 'uLo']) assert.deepEqual([...r.state[k]].map((v) => Object.is(v, -0) ? '-0' : v), [...plain.state[k]].map((v) => Object.is(v, -0) ? '-0' : v));
    assert.deepEqual(r.terminals, plain.terminals);
    assert.deepEqual(r.diagnostics, plain.diagnostics);
  }
});

test('what has no defect here declines by name, and leaves the solve alone', () => {
  const si = junction({ left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) });
  const says = (def, why) => { const { est } = estimated(compile(def)); assert.equal(est.ok, false); assert.match(est.reason, why); assert.ok(est.declined.length > 0); };
  says({ ...si, geometry: { area: { x: [0, 0.5e-6, 2e-6], values: [1, 2, 2] } } }, /a cross-section that bends in 'p'/);
  const graded = { ...tracer, regions: [{ name: 'film', material: 'm', length: L, c0: { X: 1 }, grade: { species: { X: { mu0: { x: [0, L / 2, L], values: [0, RT, 0] } } } } }], contacts: {} };
  says(graded, /a curved μ° grade in 'film'/);
  says({ ...graded, regions: [{ name: 'film', material: 'm', length: L, c0: { X: 1 }, grade: { species: { X: { D: { x: [0, L / 2, L], values: [1e-9, 2e-9, 1e-9] } } } } }] }, /a curved D grade in 'film'/);
  says({ ...graded, regions: [{ name: 'film', material: 'm', length: L, c0: { X: 1 }, mixing: 1e-9 }], contacts: Object.fromEntries(['left', 'right'].map((s) => [s, { species: { X: { type: 'equilibrium', mu: 0 } } }])) }, /eddy mixing in 'film'/);
});
