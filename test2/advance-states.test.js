// The returned state's promise (advance.js's head): every φ̂, level and stored amount within its scale at the
// call's end, by its carried error (diagnostics.currentPromise.state), judged as a floating V is: over 2×, the
// call again stepping as at rtol·g; over 3× after that, or carried in over 3× (no rerun of this call removes
// it), the warning advance.state-error, the state returned. Before, the states were judged only by the try at
// κ = 1 (removed: 2.0/promise-scales), and outside it reported and never judged: the Fe cell past its fold
// ended at 3.2× its own estimate, ok and silent.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { semiconductor, ohmic, ramp, units } from '../src2/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import { advance } from '../src2/advance.js';
import { brusselator } from './instability-fixtures.js';

// A1's diode (1.x's silicon), its right contact ramped 0 → 0.5 V over 0.5 µs, to 1 µs, a landing every 0.25 µs
function rampedDiode() {
  const si = semiconductor('Si'), sp = si.materials.Si.species, u = units;
  sp['e-'].cRef = u.perCm3(2.8e19); sp['h+'].cRef = u.perCm3(1.04e19); sp['h+'].mu0 = u.eV(1.12);
  const dev = compile({ T: 300, library: [si], regions: [{ name: 'n', material: 'Si', length: u.um(1), donors: u.perCm3(1e17) }, { name: 'p', material: 'Si', length: u.um(1), acceptors: u.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: u.nm(1), hmax: u.nm(20) } });
  const eq = dev.solve();
  return (o = {}) => dev.advance({ from: eq, by: 1e-6, V: { right: ramp({ from: 0, to: 0.5, duration: 0.5e-6 }) }, record: { every: 0.25e-6 }, ...o });
}

test('the diode ramped to 0.5 V: its state\'s carried error read at the end, within its promise, no rerun; each landing\'s current within its own', () => {
  const r = rampedDiode()();
  assert.ok(r.ok, r.reason);
  const s = r.diagnostics.currentPromise?.state;
  assert.ok(s && Number.isFinite(s.ratio) && s.ratio > 0 && s.ratio <= 2, JSON.stringify(s));
  assert.ok((s.row ?? s.store) && Number.isFinite(s.error) && s.scale > 0 && Math.abs(Math.abs(s.error) / s.scale - s.ratio) <= 1e-12 * s.ratio, JSON.stringify(s));
  assert.equal(s.time, 1e-6);
  assert.equal(s.landing, undefined);
  assert.equal(r.diagnostics.stateRerun, undefined);
  assert.ok(!r.warnings.some((w) => w.code === 'advance.state-error'), JSON.stringify(r.warnings.map((w) => w.code)));
  // the right contact's current at each landing against the same call at rtol 1e-7 (54,199 steps; the rtol-1e-6
  // run within 7e-7 A/m² of it): within 3·(rtol·|I| + currentAtol + its resolution)
  const ref = [396.076454364552, 1440.9817479123838, 858.714753336908, 858.7147533368831], T = r.trace.terminals.right;
  assert.deepEqual(r.trace.t, [0, 0.25e-6, 0.5e-6, 0.75e-6, 1e-6]); // (row 0 the call's start: the landings are rows 1–4)
  ref.forEach((I, k) => {
    const n = k + 1;
    const err = T.current[n] - I, scale = 1e-3 * Math.abs(I) + 1e-10 + T.currentResolution[n];
    assert.ok(Math.abs(err) <= 3 * scale, `t ${r.trace.t[n]}: ${T.current[n]} against ${I}, ${(Math.abs(err) / scale).toFixed(3)}× its scale`);
    // and its own estimate, where the error is 100 times the reference's own (7e-7 A/m²): at 0.25 µs and at the
    // ramp's end, 0.5 µs, 9.1e-4 and 3.8e-3 A/m² (0.0023 and 0.0026 of the scale, at κ = √rtol), read 0.82 and
    // 0.65 of it, the second at the kink, which the estimate under-reads; the two at rest are 1e-11, the
    // reference's noise. (The try's file held it to 25% where the error was over a tenth of its scale, which
    // under κ = √rtol it never is: review-dec3b's F6)
    if (Math.abs(err) > 7e-5) assert.ok(T.currentError[n] / err > 0.5 && T.currentError[n] / err < 1.25, `t ${r.trace.t[n]}: currentError ${T.currentError[n]} against the error ${err}`);
  });
  assert.ok(ref.filter((I, k) => Math.abs(T.current[k + 1] - I) > 7e-5).length === 2, 'two landings judged');
});

// The CsF | NaCl free-diffusion junction (C1's, 2.0/perf-traces finding 1) on 100 cells of 4 µm: Cs⁺ and F⁻ at
// 1 nM where the other bath holds them, their traces' feet an error that accumulates (no concentrationAtol, the default:
// each held relative to itself).
function junction() {
  const ions = { Na: [1, 50.11], Cl: [-1, 76.31], Cs: [1, 77.3], F: [-1, 55.4] }, T = 293.15, L = 400e-6, w = 4e-6;
  const D = Object.fromEntries(Object.entries(ions).map(([n, [z, l]]) => [n, (l * 1e-4 * GAS_CONSTANT * T) / (Math.abs(z) * FARADAY * FARADAY)]));
  const names = Object.keys(ions), cl = { Na: 10, Cl: 10, Cs: 135, F: 135 }, cr = { Na: 145, Cl: 145, Cs: 1e-6, F: 1e-6 };
  return compile({ T, species: names.map((n) => ({ name: n, z: ions[n][0], cRef: 1000 })), materials: { water: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: D[n], mu0: 0 }])) } },
    grid: { hmin: w, hmax: w }, regions: [{ name: 'zone', material: 'water', length: L, c0: Object.fromEntries(names.map((n) => [n, { x: [0, L / 2 - w, L / 2 + w, L], values: [cl[n], cl[n], cr[n], cr[n]] }])) }],
    contacts: { left: { V: 0, bath: { c: cl, reference: 'Cl' } }, right: { I: 0, bath: { c: cr, reference: 'Cl' } } } });
}
// the traces' worst |Δc|/(rtol·c) against a reference
const worst = (x, ref) => Math.max(...['Cs', 'F'].flatMap((n) => Array.from(x.c[n], (c, j) => Math.abs(c - ref.c[n][j]) / (1e-3 * Math.abs(ref.c[n][j])))));

test('the free junction to 0.3 ms: per-step control ends its traces past the promise, and the state\'s carried error reads it; the default call within it', () => {
  const dev = junction(), t1 = 3e-4;
  const r = dev.advance({ to: t1 }), local = dev.advance({ to: t1, numerics: { errorControl: 'local' } }), ref = dev.advance({ to: t1, promise: false, rtol: 1e-8 });
  for (const x of [r, local, ref]) assert.ok(x.ok, x.reason);
  // per-step control ('local', κ = 1: the removed try's steps) against promise: false at rtol 1e-8: 4.14× rtol
  // off, and its carried error reads 4.10× (Cs⁺'s amount at 216 µm, the trace's foot)
  const missed = worst(local, ref), read = local.diagnostics.currentPromise.state;
  assert.ok(missed > 3, `κ = 1 is ${missed.toFixed(3)}× rtol off`);
  assert.ok(read?.store && Math.abs(read.ratio / missed - 1) < 0.25, `the carried error read ${JSON.stringify(read)} against ${missed.toFixed(3)}× off`);
  // the default (κ = √rtol): within the promise, 0.446× rtol off, and its estimate says so, 0.447×
  const kept = r.diagnostics.currentPromise.state;
  assert.ok(worst(r, ref) <= 2, `the call: ${worst(r, ref).toFixed(3)}× rtol`);
  assert.ok(kept.ratio <= 2 && Math.abs(kept.ratio / worst(r, ref) - 1) < 0.25 && r.diagnostics.stateRerun === undefined, JSON.stringify(kept));
});

test('a state carried in past 3× its scale: no rerun removes it, so the call is returned with advance.state-error, naming the amount and the ratio', () => {
  const dev = junction(), local = dev.advance({ to: 3e-4, numerics: { errorControl: 'local' } });
  assert.ok(local.ok, local.reason);
  // (to 0.305 ms: 3.96×, the carried 4.10× decaying; by 0.35 ms it is 2.89×, within, and nothing is said)
  const r = dev.advance({ from: local, to: 3.05e-4 });
  assert.ok(r.ok, r.reason);
  const s = r.diagnostics.currentPromise.state;
  assert.ok(s.carriedIn > 3 && s.ratio > 3, JSON.stringify(s));
  assert.equal(r.diagnostics.stateRerun, undefined, 'no rerun: the error is carried in');
  const w = r.warnings.filter((x) => x.code === 'advance.state-error');
  assert.equal(w.length, 1, JSON.stringify(r.warnings));
  assert.equal(w[0].ratio, s.ratio);
  assert.equal(w[0].carriedIn, s.carriedIn);
  assert.match(w[0].where, /^the amount of (Cs|F) at x = /);
  assert.match(w[0].message, /^the amount of (Cs|F) at x = .* \(in the returned state\): its carried error .* mol\/m² at t=0\.000305 is \d+\.\d+× its scale \(rtol·\|S\| \+ concentrationAtol × its box, .* mol\/m²\), over the promised 3×, and \d+\.\d+× its scale was carried in from before this call \(state\.carried\), which no rerun of this call removes \(this call's own: [\d.e-]+×\)\. The state is returned/);
  // (this call's own error, all a rerun could remove, is nothing: 5 µs of steps on a decayed state)
  assert.ok(s.own && s.own.ratio < 0.5, JSON.stringify(s.own));
});

// The Brusselator's limit cycle (instability-fixtures brusselator(3), started 30% off its focus), a flow that
// doesn't contract: its phase error grows with t, and the state's carried error reads it. To 100.094 s in one
// call the steps at κ = √rtol end 8.23× its scale (W's amount at 500 nm); the rerun, stepping as at 0.219·rtol, 1.64×,
// at 2.55× the factorizations (36,051 against 14,111). The phase at the upward crossing of x* nearest 100 s
// (100.49404 s: fixed-step BDF2 at h = 0.004 and 0.002 s, Richardson; review-milne a4-phase), read from
// 10 ms calls after it: 1.3e-5 of t early, against 6.6e-5 unjudged, 5× nearer, as the ratio says.
test('the Brusselator\'s limit cycle to 100 s in one call: its state ends past 2× its scale, and the rerun brings it within, its phase with it', () => {
  const { m, s } = brusselator(3);
  const L = m.layout, names = m.spec.species.map((q) => q.name);
  const X = [...L.kind.keys()].filter((r) => L.kind[r] === 'level' && names[L.species[r]] === 'X'), mx = X[X.length >> 1];
  const u = Float64Array.from(s.state.u);
  for (const r of X) u[r] += Math.log1p(0.3);
  const s0 = { ...s.state, u, time: 0, status: 'start' };
  delete s0.terminals; delete s0.carried; delete s0.history;
  const x0 = s.state.u[mx] + s.state.uLo[mx], xOf = (st) => Math.exp(st.u[mx] + st.uLo[mx] - x0) - 1, tc = 100.49404;
  let r = advance(m, s0, {}, { t1: tc - 0.4 });
  assert.ok(r.ok, r.reason);
  const sr = r.diagnostics.stateRerun, end = r.diagnostics.currentPromise.state;
  assert.ok(sr && sr.runs.length === 2 && sr.runs[0].state.ratio > 3 && sr.tolerance < 0.5, JSON.stringify(sr));
  assert.match(sr.why, /^the amount of [WXY] at x = .* \(in the returned state\): its carried error .* mol\/m² at t=100\.09\d* was \d+\.\d+× its scale/);
  assert.ok(end.ratio <= 2 && !r.warnings.some((w) => w.code === 'advance.state-error'), JSON.stringify(end));
  let st = r.state, prev = xOf(st), t = null;
  for (let k = 1; k <= 80 && t === null; k++) {
    r = advance(m, st, {}, { t1: tc - 0.4 + 0.01 * k });
    assert.ok(r.ok, r.reason);
    const v = xOf(r.state);
    if (prev < 0 && v >= 0) t = st.time + (0.01 * -prev) / (v - prev);
    st = r.state; prev = v;
  }
  assert.ok(t !== null && Math.abs(t - tc) <= 3e-5 * tc, `the crossing at ${t} s against ${tc} s: ${((t - tc) / tc).toExponential(2)} of t`);
});

// A state carried in over 3× is no rerun's to remove, but this call's own error is (2.0/promise-followup, Neon's
// question). The cycle 30% off its focus, one call to 1 s, its carried error then raised by hand on one species'
// levels: on D's (a reservoir species, 100× carried in), whose error the call forgets, the fresh 8.25× on W
// ran no rerun and was warned as carried in; on X's (the cycle's phase, 20× in), which the call carries on.
// The own error, E less what came in carried on alone with no step's defect, is what the reruns judge now.
test('a state carried in over 3× still reruns on this call\'s own error, and says which is which', () => {
  const { m, s } = brusselator(3);
  const L = m.layout, names = m.spec.species.map((q) => q.name);
  const rows = (n) => [...L.kind.keys()].filter((r) => L.kind[r] === 'level' && names[L.species[r]] === n);
  const u = Float64Array.from(s.state.u);
  for (const r of rows('X')) u[r] += Math.log1p(0.3);
  const s0 = { ...s.state, u, time: 0, status: 'start' };
  delete s0.terminals; delete s0.carried; delete s0.history;
  const a = advance(m, s0, {}, { t1: 1 });
  assert.ok(a.ok, a.reason);
  const raised = (n, by) => { const E = Float64Array.from(a.state.carried.E); for (const r of rows(n)) E[r] += by; return { ...a.state, carried: { ...a.state.carried, E } }; };
  // D's, 100× in: the call's own 8.25× reruns to 1.64×, the whole 1.14× at the end, nothing to say
  const d = advance(m, raised('D', 0.1), {}, { t1: 100.094 });
  assert.ok(d.ok, d.reason);
  const sr = d.diagnostics.stateRerun, end = d.diagnostics.currentPromise.state;
  assert.ok(sr && sr.runs.length === 2 && sr.runs[0].state.carriedIn > 3 && sr.runs[0].state.own.ratio > 3, JSON.stringify(sr?.runs.map((x) => x.state)));
  assert.ok(end.own.ratio <= 2 && end.ratio <= 2, JSON.stringify(end));
  assert.ok(!d.warnings.some((w) => w.code === 'advance.state-error'), JSON.stringify(d.warnings));
  // X's, 20× in and growing: the own error reruns as well; the whole, 72.6×, is said as carried in
  const x = advance(m, raised('X', 0.02), {}, { t1: 100.094 });
  assert.ok(x.ok, x.reason);
  assert.ok(x.diagnostics.stateRerun?.runs.length === 2 && x.diagnostics.currentPromise.state.own.ratio <= 2, JSON.stringify(x.diagnostics.currentPromise.state));
  const w = x.warnings.filter((q) => q.code === 'advance.state-error');
  assert.equal(w.length, 1, JSON.stringify(x.warnings));
  assert.match(w[0].message, /after a rerun stepping as at .* its own error, .*, and \d+\.\d+× its scale was carried in from before this call \(state\.carried\), which no rerun of this call removes \(this call's own: \d+\.\d+×\)/);
});
