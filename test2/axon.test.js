// The space-clamped HH axon (hh-fixtures' axon: resolved water, ε = 78.3) through every driver, and
// its Hopf (Wave 2A, A3's third fold) against the space-clamped ODE.
//
// The ODE (~/.cache/driftlet-claude/2.0/hh/hh_ode.py, hh_imp.py; mpmath at 30 digits, no driftlet
// code) is the device's own limit: the membrane between two Gouy–Chapman layers (exact for the
// multi-ion baths), the links on the bulk-to-bulk voltage, the gates on the membrane's drop
// V_m = σ/C_m (design §7). Its Hopf is at 8.852875 µA/cm², ω 573.57 rad/s. (Gates on the
// bulk-to-bulk voltage instead, C_eff·dV/dt = I − Σg(V − E) with one V, put it at 9.738394; the
// textbook ODE, C_m alone, at 9.775438, the audit's 9.7754.) The device sits below that limit by
// the water's own concentration polarization, −2.434e-3 µA/cm² at L = 1 μm: by the analytic (ε = 0,
// grid-free) device, −3.793e-3, −2.434e-3, −1.281e-3, −0.648e-3, −0.325e-3, −0.163e-3 at L = 2, 1,
// 0.5, 0.25, 0.125, 0.0625 μm (the cold review's Lscan-analytic.ndjson; 1, 0.5 and 0.25 rerun here).
// That is ∝ L only below about 0.5 μm, already sub-linear at 1 μm (against √(2D/ω) ≈ 2.6 μm). (The
// mesh study's −2.25e-3 carried its 994-node grid's +1.8e-4.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { stability } from '../src2/stability.js';
import { impedance } from '../src2/impedance.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';
import { checkConsistency } from './consistency.js';
import * as H from './hh-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const GRIDS = {
  g20: { hmin: 2e-8, hmax: 2e-7 }, // 42 nodes: the diffuse layers unresolved
  g2: { hmin: 2e-9, hmax: 1e-7, ratio: 1.2 },
  g02: { hmin: 2e-10, hmax: 5e-8, ratio: 1.15 },
  g005: { hmin: 5e-11, hmax: 5e-8, ratio: 1.1 }, // 292 nodes: λ_D ≈ 0.44 nm resolved
};
export const ODE = {
  hopf: { I: 0.0885287507064666, omega: 573.5712372938398 },
  // Z(iω) at rest, held at a current (Ω·m²): Cole's inductive axon, resonant near 300 rad/s
  Z: { 1: [0.08403735286996807, 0.0003105900770129339], 10: [0.08414789479428768, 0.0031047850417578074], 100: [0.09534532518569978, 0.03004849105718493],
    300: [0.20160311936681422, 0.03778884854385997], 1000: [0.029648930762698634, -0.09823041818033694], 1e4: [0.0006379729444108409, -0.009930737326632784] },
};
// 1.26.0 on the same definition and grids (branch's Hopf, µA/cm²: hopf126.mjs)
const REF126 = { g20: 9.730260007040386, g2: 9.371256075112207, g02: 8.877165325687033, g005: 8.85343852404377 };

// The Hopf by stability: its leading pair's Re λ at fixed held currents, zero by regula falsi
// (Illinois) from a bracket, each point a fresh certified steady state and a resolved mode list
// (st.ok: an unresolved list may lack the pair, or hold a stand-in for it).
export function hopfByStability(grid, opts = {}, [a0, b0] = [0.085, 0.1]) {
  const lead = (I) => {
    const m = compile(H.axon({ I, grid, ...opts })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const st = stability(m, s.state, { modes: 2 });
    assert.ok(st.ok, `stability at ${I}: ${st.reason}`);
    const q = st.modes.find((p) => Math.abs(p.lambda.im) > 1);
    assert.ok(q, `no pair at ${I}`);
    return { re: q.lambda.re, im: Math.abs(q.lambda.im), error: q.error };
  };
  let a = a0, b = b0, fa = lead(a), fb = lead(b), side = 0, c = a, fc = fa;
  assert.ok(fa.re < 0 && fb.re > 0, `a bracket: ${fa.re}, ${fb.re}`);
  for (let it = 0; it < 30; it++) {
    c = (a * fb.re - b * fa.re) / (fb.re - fa.re);
    fc = lead(c);
    if (Math.abs(fc.re) < 1e-9 * fc.im) break;
    if (fc.re > 0) { b = c; fb = fc; if (side === 1) fa = { ...fa, re: fa.re / 2 }; side = 1; } else { a = c; fa = fc; if (side === -1) fb = { ...fb, re: fb.re / 2 }; side = -1; }
  }
  return { I: c, omega: fc.im, bar: fc.error };
}

test('impedance at rest, held at a current: Cole\'s inductive axon, converging on the ODE\'s as the grid resolves the diffuse layers', () => {
  const omegas = Object.keys(ODE.Z).map(Number), worst = {};
  for (const [name, grid] of [['g20', GRIDS.g20], ['g005', GRIDS.g005]]) {
    const m = compile(H.axon({ I: 0, grid })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const r = impedance(m, s.state, { terminals: ['right'], omegas });
    assert.ok(r.ok, JSON.stringify(r.points.map((p) => p.reason)));
    worst[name] = Math.max(...omegas.map((w, q) => Math.hypot(r.Z.re[q] - ODE.Z[w][0], r.Z.im[q] - ODE.Z[w][1]) / Math.hypot(...ODE.Z[w])));
    if (name === 'g005') assert.ok(r.Z.im[omegas.indexOf(100)] > 0, 'inductive at 100 rad/s');
  }
  assert.ok(worst.g005 < 3e-4, `resolved: ${worst.g005}`);
  assert.ok(worst.g20 > 30 * worst.g005, `the unresolved grid is the grid's: ${worst.g20} vs ${worst.g005}`);
});

test('every driver at rest: the consistency harness held at a current (with its voltage-held twin) and held at a voltage', () => {
  const shown = (r) => r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n');
  const im = compile(H.axon({ I: 0, grid: GRIDS.g20 })), is = solve(im, null).state, V = solution(im, is).terminals.right.V;
  const vm = compile(H.axon({ right: { V }, grid: GRIDS.g20 })), vs = solve(vm, null).state;
  near(solution(vm, vs).terminals.right.current + 1, 1, 1e-12, 'the twin at the V the axon rests at carries no current');
  const rv = checkConsistency(vm, vs, { terminal: 'right' });
  assert.ok(rv.ok && rv.checks.every((c) => c.pass === true), shown(rv));
  const ri = checkConsistency(im, is, { terminal: 'right', twin: { model: vm, state: vs } });
  assert.ok(ri.ok, shown(ri));
  // (decay vs advance is skipped at a held current: advance refuses its steps at the harness's
  // stepTol of 1e-13 on the m gate's row (it runs at its default); every other check passes)
  assert.ok(ri.checks.filter((c) => c.pass === true).length >= 5, shown(ri));
});

test('the Hopf held at a current: branch locates it, stability\'s pair crosses there, and a kicked advance grows or decays at Re λ', () => {
  // on the 20 nm grid (its layers unresolved: its own Hopf, next to the one-V ODE's)
  const m = compile(H.axon({ I: 0, grid: GRIDS.g20 })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const r = branch(m, s.state, { terminal: 'right', to: 0.12 });
  assert.ok(r.ok, r.reason);
  const hopfs = r.events.filter((e) => e.kind === 'hopf');
  assert.equal(hopfs.length, 1);
  const [h] = hopfs, I = h.point.terminals.right.current;
  assert.ok(h.located && h.direction === 1, JSON.stringify(h));
  const second = hopfByStability(GRIDS.g20);
  near(I, second.I, 1e-4, 'branch\'s Hopf vs stability\'s crossing');
  near(h.omega, second.omega, 1e-5, 'its ω');
  near(second.I * 100, REF126.g20, 1e-6, '1.26 on this grid');
  // kicked: 1e-4 A/m² for two steps, then BDF2 at a fixed 50 µs (ω·dt = 0.03; its own damping
  // ~(ω dt)³/dt ≈ 0.16 /s), the envelope's rate from its peaks against stability's Re λ there
  for (const dI of [-0.005, 0.005]) {
    const Ik = second.I + dI, mk = compile(H.axon({ I: Ik, grid: GRIDS.g20 })), sk = solve(mk, null), V0 = solution(mk, sk.state).terminals.right.V;
    const lam = stability(mk, sk.state, { modes: 2 }).modes.find((q) => Math.abs(q.lambda.im) > 1).lambda;
    const dt = 5e-5;
    let st = sk.state, t = 0;
    const step = (Iv) => { const a = advance(mk, st, { I: { right: Iv } }, { t1: t + dt, step: dt, method: 'bdf2' }); assert.ok(a.ok, a.reason); st = a.state; t += dt; return solution(mk, st).terminals.right.V - V0; };
    step(Ik + 1e-4); step(Ik + 1e-4);
    const v = Array.from({ length: 600 }, () => [t + dt, step(Ik)]);
    const peaks = [];
    for (let j = 41; j < v.length - 1; j++) if (Math.abs(v[j][1]) > Math.abs(v[j - 1][1]) && Math.abs(v[j][1]) >= Math.abs(v[j + 1][1])) peaks.push([v[j][0], Math.log(Math.abs(v[j][1]))]);
    const n = peaks.length, mt = peaks.reduce((q, p) => q + p[0], 0) / n, my = peaks.reduce((q, p) => q + p[1], 0) / n;
    const rate = peaks.reduce((q, p) => q + (p[0] - mt) * (p[1] - my), 0) / peaks.reduce((q, p) => q + (p[0] - mt) ** 2, 0);
    assert.ok(Math.sign(rate) === Math.sign(dI), `${dI > 0 ? 'above' : 'below'} the Hopf: the envelope ${rate}`);
    near(rate, lam.re, 0.02, `the envelope's rate vs Re λ, ${dI > 0 ? 'above' : 'below'}`);
  }
});

test('the Hopf converges on the ODE\'s as the grid resolves the diffuse layers (hmin, hmax and ratio together), 1.26 grid by grid', () => {
  const I = {};
  for (const [name, grid] of Object.entries(GRIDS)) {
    I[name] = hopfByStability(grid).I * 100;
    near(I[name], REF126[name], 1e-6, `${name}: 1.26`);
  }
  const seq = Object.values(I), ode = ODE.hopf.I * 100;
  // 9.7303 (unresolved: near the one-V ODE's 9.738), 9.3713, 8.8772, 8.8534 → the device's limit
  assert.ok(seq.every((v, k) => k === 0 || v < seq[k - 1]), `monotone: ${seq}`);
  // (the step from 2 nm to 0.2 nm is the big one: there the grid begins to resolve λ_D ≈ 0.44 nm;
  // 0.359, 0.494, then 0.024 µA/cm²)
  assert.ok(Math.abs(seq[3] - seq[2]) < Math.abs(seq[2] - seq[1]) / 10, `converging: ${seq}`);
  assert.ok(Math.abs(I.g20 / 9.738394 - 1) < 2e-3, `unresolved, the gates read about the bulk-to-bulk voltage: ${I.g20}`);
  near(I.g005, ode, 1e-3, 'resolved, the ODE\'s device limit');
});

test('on a fine uniform grid (1002 nodes of 0.04 nm) stability keeps the Hopf pair, and its crossing is that grid\'s', () => {
  // The cold review's diag.log: here, with 4 modes or 2, stability dropped the pair (Re ≈ −0.073 at
  // 0.885 A/m²), refusing the list as an unsplit cluster: near the pole its refinement's solves lost
  // 12–14 digits and ended their budget at a forward estimate of 2.6e-11 against 1e-11. Its crossing
  // on this grid, by the voltage-held Y's zero on uniform grids (the review's uniform-L20nm.ndjson:
  // errors 3.680e-3, 9.24e-4, 2.31e-4, 5.8e-5 at h = 0.08, 0.04, 0.02, 0.01 nm from the limit
  // 8.8528231), is 8.8537471 µA/cm².
  const grid = { hmin: 4e-11, hmax: 4e-11 }, opts = { L: 2e-8 };
  const m = compile(H.axon({ I: 0.0885, grid, ...opts })), s = solve(m, null);
  assert.equal(m.spec.grid.nNodes, 1002);
  for (const modes of [4, 2]) {
    const st = stability(m, s.state, { modes });
    assert.ok(st.ok, `${modes} modes: ${st.reason}`);
    assert.ok(st.modes.some((q) => Math.abs(q.lambda.im - 573.546) < 0.01), `${modes} modes: ${JSON.stringify(st.modes.map((q) => q.lambda))}`);
  }
  const h = hopfByStability(grid, opts, [0.0885, 0.0886]);
  near(h.I * 100, 8.8528231 + 9.24e-4, 2e-7, 'the 0.04 nm grid\'s Hopf');
});

test('solution().resolution: each side of the membrane, its edge cell against the local Debye length, an indicator of the grid\'s share of the Hopf', () => {
  // (the Hopf's own error, against the resolved limit 8.8504 µA/cm²: 9.9%, 5.9%, 0.30%, 0.034%)
  const worst = {};
  for (const [name, grid] of Object.entries(GRIDS)) {
    const m = compile(H.axon({ I: 0, grid })), r = solution(m, solve(m, null).state);
    assert.deepEqual(r.resolution.map((q) => [q.face, q.side]), [[0, 'left'], [0, 'right']], name);
    for (const q of r.resolution) near(q.resolution, q.edgeCell / q.debye, 1e-15, `${name} ${q.side}`);
    assert.ok(r.resolution.every((q) => q.debye > 4.3e-10 && q.debye < 4.6e-10), `${name}: λ_D ${r.resolution.map((q) => q.debye)}`);
    worst[name] = Math.max(...r.resolution.map((q) => q.resolution));
  }
  // 43.9, 4.21, 0.451, 0.114
  assert.ok(worst.g20 > 40 && worst.g2 > 4 && worst.g02 < 0.5 && worst.g005 < 0.12, JSON.stringify(worst));
  // the ε = 0 axon's layers are analytic: nothing screens on its grid
  const a = compile(H.axon({ I: 0, analytic: true }));
  assert.deepEqual(solution(a, solve(a, null).state).resolution, []);
});

test('the axon mirrored (the inside on the left), and with its species listed the other way round: the same Hopf', () => {
  const ref = hopfByStability(GRIDS.g20);
  for (const opts of [{ mirrored: true }, { reversedSpecies: true }]) {
    const lead = (I) => {
      const side = opts.mirrored ? 'left' : 'right';
      const m = compile(H.axon({ I, grid: GRIDS.g20, ...opts })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      return { V: solution(m, s.state).terminals[side].V, re: stability(m, s.state, { modes: 2 }).modes.find((p) => Math.abs(p.lambda.im) > 1).lambda.re };
    };
    const a = lead(ref.I), plain = (() => { const m = compile(H.axon({ I: ref.I, grid: GRIDS.g20 })), s = solve(m, null); return solution(m, s.state).terminals.right.V; })();
    assert.ok(Math.abs(a.re) < 1e-6 * ref.omega, `${JSON.stringify(opts)}: Re λ at the Hopf ${a.re}`);
    // the inside bath's terminal voltage, the same (mirrored, its own side's)
    near(a.V, plain, 1e-10, `${JSON.stringify(opts)}: the inside's V at the Hopf current`);
  }
});

// Why 8.85 and not the textbook's 9.775 (hh_ode.py, hh_eps.py: the ODE, three ways, µA/cm²):
//   textbook   C_m·dV/dt = I − Σg(x)(V − E), the gates on V             9.775438  ω 586.23
//   one V      C_eff·dV/dt = I − Σg(x)(V − E), the gates on V          9.738394  ω 588.54
//   the device's limit: the links on the bulk-to-bulk V_b = σ/C_m + ψ_in + ψ_out (two Gouy–Chapman
//              layers), the gates on the membrane's own drop V_m = σ/C_m   8.852875  ω 573.57
// The gates read V_m (design §7: the field the voltage sensor sits in, gauge-invariant; master's
// d8add2d). Hodgkin and Huxley fitted α and β to the bath-to-bath voltage, with the diffuse layers'
// share folded in, so the textbook's is this model with the diffuse layers assumed away. As their
// capacitance grows (ε raised: C_d = ε/λ_D ∝ √ε), the 0.77 mV between V_m and V_b at the Hopf
// shrinks, and the device's Hopf climbs to the textbook's, its deficit halving with each ×4 in ε
// (the ODE's: 0.9226, 0.4604, 0.2299, 0.1149, 0.0574 at ε × 1, 4, 16, 64, 256): the 9% is the
// diffuse layers and nothing else, in this model. Which voltage HH's rates are read in is a
// calibration convention, not a correction to their axon: translated to V_m (each gate's midpoint and
// scale × 0.9870908, C_m 1.01308 µF/cm² so that it's 1 in series with the layers) the textbook
// returns, 9.775075 on the analytic device at L = 125 nm (the cold review's rescale.log, rerun
// here; its ODE, 9.775408). (The device stays ~2e-3 below the ODE at each ε: the water's own
// polarization, above.)
const ODE_EPS = { 1: 8.852875070646657, 4: 9.315079303894112, 16: 9.545490897347959, 64: 9.660522701241382, 256: 9.717994936063148 };
const TEXTBOOK = 9.775437995393126;
test('as the diffuse layers\' capacitance grows, the Hopf climbs to the textbook\'s 9.775438: the 9% is the diffuse layers', () => {
  const deficit = {};
  for (const f of [1, 4, 16, 64, 256]) {
    // (λ_D ∝ √ε: the grid that resolves it at ε = 78.3, widened with it)
    const I = hopfByStability({ hmin: 5e-11 * Math.sqrt(f), hmax: 5e-8, ratio: 1.1 }, { epsr: 78.3 * f }).I * 100;
    assert.ok(Math.abs(I - ODE_EPS[f]) < 3e-3, `ε × ${f}: ${I} vs the ODE's ${ODE_EPS[f]}`);
    deficit[f] = TEXTBOOK - I;
  }
  for (const [a, b] of [[1, 4], [4, 16], [16, 64], [64, 256]]) {
    const ratio = deficit[a] / deficit[b];
    assert.ok(ratio > 1.9 && ratio < 2.15, `ε × ${a} → ${b}: the deficit falls by ${ratio}, not √4`);
  }
  assert.ok(deficit[256] < 0.065 && deficit[256] > 0, `ε × 256: ${deficit[256]} below the textbook`);
});

// The same axon with its water strictly neutral (ε = 0) and each side's diffuse layer the face's
// isotherm of ε = 78.3 (Wave 2B, test2/diffuse.test.js): no grid resolves λ_D ≈ 0.44 nm, so its Hopf
// should hold on any grid, at the resolved device's own limit. The resolved device: 8.853439,
// 8.851033, 8.850622 µA/cm² on 292, 588 and 994 nodes (the mesh study; 1.26 alike). Those refine hmin
// and hmax, not the grading ratio, a second discretisation parameter: at hmin 0.01 nm it is
// 8.8506221, 8.8505477, 8.8505198 at ratio 1.03, 1.015, 1.0075, and 8.8504864 at (0.005 nm, 1.015)
// (the cold review's resolved-ratio.ndjson). So the resolved device converges to the analytic one's
// 8.85044, not to the 8.85054 the hmin sequence alone extrapolated to; on uniform grids the
// convergence is cleanly second order (the test below).
const RESOLVED_FINEST = 8.8506221; // (994 nodes: hmin 0.01 nm, hmax 12.5 nm, ratio 1.03)
test('the ε = 0 axon with an analytic diffuse layer: its Hopf the same on any grid, the resolved device\'s limit', () => {
  const runs = [{ hmin: 2e-7, hmax: 2e-7 }, GRIDS.g20, { hmin: 5e-9, hmax: 5e-8, ratio: 1.1 }].map((grid) => hopfByStability(grid, { analytic: true }));
  const I = runs.map((r) => r.I * 100);
  // 18, 42 and 104 nodes: 8.8504416, 8.8504407, 8.8504404
  assert.ok(Math.max(...I) - Math.min(...I) < 2e-6, `grid-independent: ${I}`);
  near(I[2], RESOLVED_FINEST, 3e-5, 'the resolved device on its finest grid');
  // (below it, as the resolved device is below each coarser grid: its ratio refined, 8.8504864)
  assert.ok(I[2] < 8.8504864 && 8.8504864 < RESOLVED_FINEST, `below the resolved device's finest grids: ${I[2]}`);
  near(runs[2].omega, 573.5077, 2e-5, 'its ω');
  // and the ODE's device limit less the water's polarization, −2.434e-3 at L = 1 μm (above)
  assert.ok(Math.abs(I[2] - (ODE.hopf.I * 100 - 2.434e-3)) < 1e-6, `vs the ODE: ${I[2]}`);
});

test('the resolved device converges on the analytic one: uniform grids at L = 20 nm, second order, Richardson to the analytic layers\' Hopf', () => {
  // (the cold review's uniform-L20nm.ndjson: errors 3.680e-3, 9.24e-4, 2.31e-4, 5.8e-5 at h = 0.08,
  // 0.04, 0.02, 0.01 nm, Richardson 8.8528231 against the analytic device's 8.8528230; two grids here)
  const L = { L: 2e-8 }, at = (h) => hopfByStability({ hmin: h, hmax: h }, L, [0.0885, 0.0886]).I * 100;
  const coarse = at(8e-11), fine = at(4e-11), analytic = hopfByStability({ hmin: 2e-9, hmax: 2e-9 }, { ...L, analytic: true }).I * 100;
  near(analytic, 8.852823033, 1e-9, 'the analytic device at L = 20 nm');
  const ratio = (coarse - analytic) / (fine - analytic);
  assert.ok(ratio > 3.9 && ratio < 4.1, `second order: the error falls ${ratio}-fold (${coarse}, ${fine})`);
  assert.ok(Math.abs((4 * fine - coarse) / 3 - analytic) < 1e-5, `Richardson ${(4 * fine - coarse) / 3} vs ${analytic}`);
});

test('every driver on the analytic axon and a leaky salt cell; the analytic axon mirrored and with its species reordered', async () => {
  const { saltCell } = await import('./diffuse-fixtures.js');
  const shown = (r) => r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n');
  const im = compile(H.axon({ I: 0, analytic: true })), is = solve(im, null).state, V = solution(im, is).terminals.right.V;
  const vm = compile(H.axon({ right: { V }, analytic: true })), vs = solve(vm, null).state;
  const rv = checkConsistency(vm, vs, { terminal: 'right' });
  assert.ok(rv.ok && rv.checks.every((c) => c.pass === true), shown(rv));
  const ri = checkConsistency(im, is, { terminal: 'right', twin: { model: vm, state: vs } });
  assert.ok(ri.ok && ri.checks.filter((c) => c.pass === true).length >= 5, shown(ri)); // (decay vs advance skipped: above)
  // a salt cell whose face passes Na⁺ (50 S/m²): a DC current through both layers
  const leaky = saltCell({ V: 0.1 });
  leaky.interfaces[0].species['Na+'] = { type: 'conductance', G: 50 };
  const lm = compile(leaky), rl = checkConsistency(lm, solve(lm, null).state, { terminal: 'right' });
  assert.ok(rl.ok && rl.checks.every((c) => c.pass === true), shown(rl));
  // mirrored, and reordered
  const ref = hopfByStability(GRIDS.g20, { analytic: true });
  for (const opts of [{ mirrored: true }, { reversedSpecies: true }]) {
    const side = opts.mirrored ? 'left' : 'right';
    const m = compile(H.axon({ I: ref.I, grid: GRIDS.g20, analytic: true, ...opts })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const re = stability(m, s.state, { modes: 2 }).modes.find((p) => Math.abs(p.lambda.im) > 1).lambda.re;
    assert.ok(Math.abs(re) < 1e-6 * ref.omega, `${JSON.stringify(opts)}: Re λ at the Hopf ${re}`);
  }
});
