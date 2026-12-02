// advance's try (the head): each promised, adaptive call is first stepped at κ = 1, its carried error read on
// everything the promise covers (each held current and floating V, each potential and stored amount), and kept
// where that reads within 2× its scale at the end and each landing; else the call at κ = √rtol, as before
// (diagnostics.trial). Where errors are forgotten the try keeps the promise at a fraction of the work; where
// they accumulate it is abandoned (at a state's 6× mid-call, at a landing over 2×, or at the end) and the call
// is κ = √rtol's to the bit. (2.0/kappa-carried: the study, its references and the numbers below.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { semiconductor, ohmic, ramp, pulse, units } from '../src2/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import { axonDef } from './api-fixtures.js';

const same = (a, b) => a.length === b.length && a.every((x, k) => Object.is(x, b[k]));
// (a budget never spent: no try, the call at κ = √rtol from the start; the head says so)
const STRICT = { budgetMs: 1e9 };

// A1's diode (1.x's silicon), its right contact ramped 0 → 0.5 V over 0.5 µs, to 1 µs, a landing every 0.25 µs
function rampedDiode() {
  const si = semiconductor('Si'), sp = si.materials.Si.species, u = units;
  sp['e-'].cRef = u.perCm3(2.8e19); sp['h+'].cRef = u.perCm3(1.04e19); sp['h+'].mu0 = u.eV(1.12);
  const dev = compile({ T: 300, library: [si], regions: [{ name: 'n', material: 'Si', length: u.um(1), donors: u.perCm3(1e17) }, { name: 'p', material: 'Si', length: u.um(1), acceptors: u.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: u.nm(1), hmax: u.nm(20) } });
  const eq = dev.solve();
  return (o = {}) => dev.advance({ from: eq, by: 1e-6, V: { right: ramp({ from: 0, to: 0.5, duration: 0.5e-6 }) }, record: { every: 0.25e-6 }, ...o });
}

test('the diode ramped to 0.5 V, its errors forgotten: the try kept, under two-thirds of κ = √rtol\'s steps, each landing within its promise', () => {
  const call = rampedDiode(), r = call(), k = call(STRICT);
  assert.ok(r.ok && k.ok, r.reason ?? k.reason);
  assert.equal(r.diagnostics.trial?.kept, true, JSON.stringify(r.diagnostics.trial));
  assert.equal(k.diagnostics.trial, undefined);
  // (226 steps against 413 once the O(h²) current check dropped κ; 718 factorizations against 1,199;
  // previously 226/236 against 866/876 under κ on the current check)
  assert.ok(1.5 * r.diagnostics.accepted < k.diagnostics.accepted, `${r.diagnostics.accepted} steps against κ = √rtol's ${k.diagnostics.accepted}`);
  // the right contact's current at each landing against the same call at rtol 1e-7 (54,199 steps; the rtol-1e-6
  // run within 7e-7 A/m² of it): within 3·(rtol·|I| + currentAtol + its resolution). Measured 0.22× at 0.25 µs.
  const ref = [396.076454364552, 1440.9817479123838, 858.714753336908, 858.7147533368831], T = r.trace.terminals.right;
  assert.deepEqual(r.trace.t, [0.25e-6, 0.5e-6, 0.75e-6, 1e-6]);
  ref.forEach((I, n) => {
    const err = T.current[n] - I, scale = 1e-3 * Math.abs(I) + 1e-10 + T.currentResolution[n];
    assert.ok(Math.abs(err) <= 3 * scale, `t ${r.trace.t[n]}: ${T.current[n]} against ${I}, ${(Math.abs(err) / scale).toFixed(3)}× its scale`);
    // (and its own estimate, where the error is over a tenth of its scale: 0.93 of it at 0.25 µs)
    if (Math.abs(err) > 0.1 * scale) assert.ok(Math.abs(T.currentError[n] / err - 1) < 0.25, `t ${r.trace.t[n]}: currentError ${T.currentError[n]} against the error ${err}`);
  });
  // the states the try read: within 2×, where it was kept (0.29× at 0.25 µs, a hole amount by the contact)
  const s = r.diagnostics.currentPromise.state;
  assert.ok(s && s.ratio <= 2, JSON.stringify(s));
});

// The CsF | NaCl free-diffusion junction (C1's, 2.0/perf-traces finding 1) on 100 cells of 4 µm: Cs⁺ and F⁻ at
// 1 nM where the other bath holds them, their traces' feet an error that accumulates (on 400 cells, κ = 1 lands
// 15.5× off, κ = √rtol 1.54×, the carried error 1.02 of the truth: the study).
function junction() {
  const ions = { Na: [1, 50.11], Cl: [-1, 76.31], Cs: [1, 77.3], F: [-1, 55.4] }, T = 293.15, L = 400e-6, w = 4e-6;
  const D = Object.fromEntries(Object.entries(ions).map(([n, [z, l]]) => [n, (l * 1e-4 * GAS_CONSTANT * T) / (Math.abs(z) * FARADAY * FARADAY)]));
  const names = Object.keys(ions), cl = { Na: 10, Cl: 10, Cs: 135, F: 135 }, cr = { Na: 145, Cl: 145, Cs: 1e-6, F: 1e-6 };
  return compile({ T, species: names.map((n) => ({ name: n, z: ions[n][0], cRef: 1000 })), materials: { water: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: D[n], mu0: 0 }])) } },
    grid: { hmin: w, hmax: w }, regions: [{ name: 'zone', material: 'water', length: L, c0: Object.fromEntries(names.map((n) => [n, { x: [0, L / 2 - w, L / 2 + w, L], values: [cl[n], cl[n], cr[n], cr[n]] }])) }],
    contacts: { left: { V: 0, bath: { c: cl, reference: 'Cl' } }, right: { I: 0, bath: { c: cr, reference: 'Cl' } } } });
}

test('the free junction, its traces\' errors accumulating: the try abandoned once a state\'s carried error passes 6×, and the call κ = √rtol\'s to the bit', () => {
  const dev = junction(), r = dev.advance({ to: 0.05 }), k = dev.advance({ to: 0.05, ...STRICT });
  assert.ok(r.ok && k.ok, r.reason ?? k.reason);
  const t = r.diagnostics.trial;
  // (stopped at its 113th step, 1.4 ms in, a Cs⁺ trace's amount at 6.11× its scale; the call's 1,005 steps)
  assert.equal(t?.kept, false, JSON.stringify(t));
  assert.ok(t.over?.step && t.over.store && t.over.ratio > 6 && t.over.ratio < 7, JSON.stringify(t.over));
  assert.match(t.why, /^the try at κ = 1 abandoned: amount@\d+:\d's carried error 6\.\d+× its scale at t=/);
  assert.ok(t.lastTime < 0.05 / 10 && t.accepted < r.diagnostics.accepted / 5, `the try ran ${t.accepted} steps to ${t.lastTime} s`);
  assert.equal(r.diagnostics.accepted, k.diagnostics.accepted);
  assert.ok(same(r.state.u, k.state.u) && same(r.state.uLo, k.state.uLo), 'the call at κ = √rtol, to the bit');
  assert.equal(r.diagnostics.factorizations, k.diagnostics.factorizations + t.factorizations);
});

test('the free junction to 0.3 ms: the try ends 4× off, under the stop, and the end check catches it; the call κ = √rtol\'s, within its promise', () => {
  const dev = junction(), t1 = 3e-4;
  const r = dev.advance({ to: t1 }), k = dev.advance({ to: t1, ...STRICT });
  const local = dev.advance({ to: t1, numerics: { errorControl: 'local' } }), ref = dev.advance({ to: t1, promise: false, rtol: 1e-8 });
  for (const x of [r, k, local, ref]) assert.ok(x.ok, x.reason);
  // what the try read at its end: a Cs⁺ trace's amount 4.10× its scale (the trace's foot), between the keep and the stop
  const t = r.diagnostics.trial;
  assert.equal(t?.kept, false, JSON.stringify(t));
  assert.ok(!t.over.step && !t.over.landing && t.over.time === t1 && t.over.store && t.over.ratio > 2 && t.over.ratio < 6, JSON.stringify(t.over));
  assert.match(t.why, /^amount@\d+:\d read \d\.\d+× its scale at t=0\.0003$/);
  assert.ok(same(r.state.u, k.state.u) && r.diagnostics.factorizations === k.diagnostics.factorizations + t.factorizations, 'the call at κ = √rtol, to the bit, the try\'s work added');
  // the miss was real, and read so: per-step control ('local', the try's own steps) against promise: false at rtol
  // 1e-8, the traces' worst |Δc|/(rtol·c) 4.14 where the try read 4.10; the call it fell back to 0.45
  const worst = (x) => Math.max(...['Cs', 'F'].flatMap((n) => Array.from(x.c[n], (c, j) => Math.abs(c - ref.c[n][j]) / (1e-3 * Math.abs(ref.c[n][j])))));
  assert.equal(local.diagnostics.accepted, t.accepted, 'the try is per-step control\'s run');
  const missed = worst(local);
  assert.ok(missed > 2 && Math.abs(t.over.ratio / missed - 1) < 0.25, `κ = 1 is ${missed.toFixed(3)}× rtol off; the try read ${t.over.ratio.toFixed(3)}×`);
  assert.ok(worst(r) <= 3, `the call: ${worst(r).toFixed(3)}× rtol`);
});

test('the axon\'s upstroke, its error growing: the try abandoned at the first landing over 2×, early, and the call κ = √rtol\'s', () => {
  const dev = compile(axonDef({ mirrored: false })), rest = dev.solve();
  const call = (o = {}) => dev.advance({ from: rest, by: 15e-3, I: { right: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(20) }) }, record: { every: 0.05e-3 }, ...o });
  const r = call(), k = call(STRICT);
  assert.ok(r.ok && k.ok, r.reason ?? k.reason);
  // (V_m at the landing 1.8 ms read 2.43× its scale, 0.8 ms into the pulse; κ = 1 alone ends 51× off at 2.3 ms)
  const t = r.diagnostics.trial;
  assert.equal(t?.kept, false, JSON.stringify(t));
  assert.ok(t.over?.landing && t.over.terminal === 'right' && t.over.ratio > 2 && t.lastTime < 2.5e-3, JSON.stringify(t));
  assert.match(t.why, /^the try at κ = 1 abandoned: right at the landing t=0\.001\d* read \d\.\d+× its scale$/);
  assert.equal(r.diagnostics.accepted, k.diagnostics.accepted);
  assert.ok(same(r.state.u, k.state.u), 'the call at κ = √rtol, to the bit');
  assert.deepEqual(r.trace.terminals.right.V, k.trace.terminals.right.V);
});

test('outside the try (κ = √rtol from the start), the states\' carried error is still read at the end: diagnostics.currentPromise.state, within the promise', () => {
  const k = rampedDiode()(STRICT);
  assert.ok(k.ok, k.reason);
  assert.equal(k.diagnostics.trial, undefined);
  const s = k.diagnostics.currentPromise?.state;
  assert.ok(s && Number.isFinite(s.ratio) && s.ratio > 0, JSON.stringify(s));
  assert.ok(s.row ?? s.store, JSON.stringify(s));
  assert.equal(s.time, 1e-6);
  assert.equal(s.landing, undefined);
  assert.ok(s.ratio < 3, `the interior read ${s.ratio}× its scale, over the promise`);
});
