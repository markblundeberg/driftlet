// A current's scale near its zero (advance.js's head): rtol·max(|I|, Z), Z the size of the passage through zero
// the current is in, rtol-free: where it heads for zero as a line (I·İ < 0, I·Ï/İ² under 1/2), the largest |I|
// since that began; through the zero, held for L/|İ_z|; else 0. And an adaptive BE step's carried error from its
// own half steps, which a kink's damped relaxation doesn't inflate. (2.0/crossing-scale: the numbers below.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import { compile as compileFacade } from '../src2/index.js';
import { semiconductor, ohmic, ramp, units } from '../src2/kit.js';
import { cvCell, sweep } from './cv-fixtures.js';

const rtol = 1e-3, atol = 1e-10;
// each landing's own scale, rtol·|I| + currentAtol + its resolution, and the passage size Z its scale says
const own = (T, n) => rtol * Math.abs(T.current[n]) + atol + T.currentResolution[n];
const passage = (T, n) => (T.currentScale[n] - atol - T.currentResolution[n]) / rtol;

// The Fe³⁺/Fe²⁺ CV recorded every mV, against milne-cv5's whole-sweep reference (fixed-step BDF2 at h = 4e-4,
// 2e-4, 1e-4 s, Richardson, its residual ≲ 1e-8 A/m²): the vertex at 6 s, and the zero crossing between 8.48 and
// 8.49 s (the peak 22.66 A/m² at 3.31 s)
const CV_REF = [[1.81, 0.4677320174541188], [6.0, 8.535303564247508], [6.01, 8.482943462072768], [6.02, 8.467957685540282], [6.03, 8.453085648372332],
  [8.4, 1.6177672432754144], [8.41, 1.453817855260511], [8.42, 1.2854638275446402], [8.43, 1.1126486270898093], [8.44, 0.9353200405511296],
  [8.45, 0.7534305921747151], [8.46, 0.5669379754131104], [8.47, 0.3758054971068998], [8.48, 0.18000253304161415], [8.49, -0.02049500657996779],
  [8.5, -0.2257042034573644], [8.51, -0.43563465108327104], [8.52, -0.6502879704139852], [8.53, -0.8696573235426862], [8.54, -1.0937269279798858],
  [8.55, -1.3224715743268682], [8.56, -1.5558561502866977], [8.57, -1.7938351742944143], [8.58, -2.036352342195053], [8.59, -2.2833400905289563], [8.6, -2.5347191803568156]];

test('the Fe CV recorded every mV: each landing within its scale, the crossing judged against its passage, the estimate after the vertex honest', () => {
  const m = compile(cvCell()), sw = sweep(0.1), start = solve(m, null, { V: { left: sw.from } });
  assert.ok(start.ok, start.reason);
  const call = (o = {}) => advance(m, start.state, sw.drive, { t1: sw.period, breakpoints: sw.breakpoints, record: { every: 0.01 }, ...o });
  const r = call();
  assert.ok(r.ok, r.reason);
  // (measured: 7,128 factorizations at κ = √rtol; 6,390 under the try at κ = 1 it kept, which was removed
  // (2.0/promise-scales); 10,239 under κ on the current check, and 13,502 before the crossing scale)
  assert.ok(r.diagnostics.factorizations < 7500, `${r.diagnostics.factorizations} factorizations`);
  const T = r.trace.terminals.left, at = (t) => r.trace.t.findIndex((x) => Math.abs(x - t) < 1e-9);
  for (const [t, I] of CV_REF) {
    const n = at(t), err = T.current[n] - I;
    assert.ok(Math.abs(err) <= 3 * T.currentScale[n], `t ${t}: ${T.current[n]} against ${I}, ${(Math.abs(err) / T.currentScale[n]).toFixed(3)}× its scale`);
  }
  // the crossing: −0.0205 A/m² at 8.49 s, 2.9e-4 off, 14× rtol·|I|; its passage the current where its descent after
  // the vertex became a line (7.3 A/m²), so 0.04× of its scale: a zero's timing within rtol of L/|İ_z| ≈ 0.37 s
  const z = at(8.49), errZ = T.current[z] - CV_REF[14][1], L = passage(T, z);
  assert.ok(L > 1 && L < 22.66 && Math.abs(errZ) > 3 * own(T, z), `the passage ${L} A/m², the error ${errZ} against rtol·|I| ${own(T, z)}`);
  assert.ok(Math.abs(T.currentError[z] / errZ - 1) < 0.05, `the estimate at the crossing: ${T.currentError[z]} against ${errZ}`);
  // away from any zero, rtol·|I| (the peak's lobe, 1.81 s)
  assert.ok(Math.abs(T.currentScale[at(1.81)] / own(T, at(1.81)) - 1) < 1e-9, 'away from a zero, rtol·|I|');
  // the vertex, at κ = 1 (errorControl 'local': per-step control, the steps the removed try took, long against the
  // double layer's relaxation after it): the BE step after it reads its own error from its half steps (8.9e-5 A/m²
  // for 8.0e-5, 1.11×; the Taylor defect read 0.0186, 233×, the relaxation counted as truncation). (The BDF2 step
  // after it still over-reads: 6.02 s, −244× the truth, 1.45× its scale; not asserted. At κ = √rtol, above, the
  // error there is 2.2e-5, 0.3% of its scale, and both forms read it within 0.5% of the scale.)
  const loc = call({ errorControl: 'local' });
  assert.ok(loc.ok, loc.reason);
  const TL = loc.trace.terminals.left, v = loc.trace.t.findIndex((x) => Math.abs(x - 6.01) < 1e-9), errV = TL.current[v] - CV_REF[2][1];
  assert.ok(Math.abs(TL.currentError[v] / errV - 1) < 0.25, `the estimate after the vertex: ${TL.currentError[v]} against ${errV}`);
});

// The Fe cell held 10 mV above its rest and stepped to 2 mV: its surface still holds the anodic steady state's
// concentrations, so the current turns cathodic (−3.2e-3 A/m² at 25 ms) and decays through its diffusion layer,
// then crosses zero near 24 s toward its small anodic steady current. The reference: promise: false at rtol 1e-9
// (10,155 steps; the rtol-1e-8 run within 3e-10 A/m² of it).
const STEP_REF = { 1: -0.00041713849196170765, 10: -5.6131202965479264e-05, 17: -1.7782585023656848e-05, 18: -1.4384809416855535e-05, 23: -1.6813988248977834e-06,
  24: 1.9453471748712562e-07, 25: 1.8977715918092674e-06, 33: 1.0961726826695596e-05, 34: 1.1681213611540049e-05, 40: 1.481360433004972e-05 };

test('the Fe cell stepped from 10 to 2 mV above rest: its decay judged against itself, the small current\'s zero after it against its own passage, then itself again', () => {
  const m = compile(cvCell()), rest = solve(m, null, { I: { left: 0 } });
  assert.ok(rest.ok, rest.reason);
  const E = solution(m, rest.state).terminals.left.V, s1 = solve(m, null, { V: { left: E + 0.01 } });
  assert.ok(s1.ok, s1.reason);
  const r = advance(m, { ...s1.state, time: 0 }, { V: { left: E + 0.002 } }, { t1: 40, record: { every: 1 } });
  assert.ok(r.ok, r.reason);
  const T = r.trace.terminals.left; // (row n at t = n s: row 0 the call's start)
  for (const [ts, I] of Object.entries(STEP_REF)) {
    const n = Number(ts), err = T.current[n] - I;
    assert.ok(Math.abs(err) <= 3 * T.currentScale[n], `t ${ts}: ${T.current[n]} against ${I}, ${(Math.abs(err) / T.currentScale[n]).toFixed(3)}× its scale`);
    if (Math.abs(err) > 0.1 * T.currentScale[n]) assert.ok(Math.abs(T.currentError[n] / err - 1) < 0.15, `t ${ts}: currentError ${T.currentError[n]} against ${err}`);
  }
  // the decay, to 17 s: a decay opens no passage, rtol·|I| (it approaches zero, but as I·Ï/İ² ≥ 1/2)
  for (const t of [1, 10, 17]) assert.ok(Math.abs(T.currentScale[t] / own(T, t) - 1) < 1e-9, `t ${t}: ${T.currentScale[t]} against rtol·|I| ${own(T, t)}`);
  // its approach as a line from about 17 s, through the zero at 24 s (1.9e-7 A/m², 5.5e-9 off: 27× rtol·|I|), and
  // L/|İ_z| ≈ 10 s past it: judged against its own passage, the current where the approach became a line,
  // ~1.8e-5 A/m², not the 3.2e-3 it decayed from
  for (const t of [18, 23, 24, 25, 33]) {
    const L = passage(T, t);
    assert.ok(L > 1.6e-5 && L < 2.0e-5, `t ${t}: the passage ${L} A/m²`);
  }
  assert.ok(Math.abs(T.current[24] - STEP_REF[24]) > 3 * own(T, 24), 'at the zero rtol·|I| alone would not hold it');
  // and after it, rtol·|I| again
  for (const t of [34, 40]) assert.ok(Math.abs(T.currentScale[t] / own(T, t) - 1) < 1e-9, `t ${t}: past the passage`);
});

test('a turn-on from zero (A1\'s diode ramped from 0 V) and the fall after its peak: each landing\'s scale rtol·|I| of its own size', () => {
  const si = semiconductor('Si'), sp = si.materials.Si.species, u = units;
  sp['e-'].cRef = u.perCm3(2.8e19); sp['h+'].cRef = u.perCm3(1.04e19); sp['h+'].mu0 = u.eV(1.12);
  const dev = compileFacade({ T: 300, library: [si], regions: [{ name: 'n', material: 'Si', length: u.um(1), donors: u.perCm3(1e17) }, { name: 'p', material: 'Si', length: u.um(1), acceptors: u.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: u.nm(1), hmax: u.nm(20) } });
  // (from 0 A/m² at rest to 1441 at 0.5 µs, the ramp's end, then down to 859: no passage opens, so rtol·|I| at
  // each, 0.40 to 1.44 A/m², where a memory of the largest |I| would say rtol·1441 after the peak)
  const r = dev.advance({ from: dev.solve(), by: 1e-6, V: { right: ramp({ from: 0, to: 0.5, duration: 0.5e-6 }) }, record: { every: 0.25e-6 } });
  assert.ok(r.ok, r.reason);
  const T = r.trace.terminals.right;
  assert.ok(Math.abs(T.current[2]) > 1400 && Math.abs(T.current[4]) < 900, `${T.current}`); // (row 0 the call's start)
  // (row 0, the call's start, has no step and so no resolution: its scale rtol·|I| + atol alone)
  assert.ok(Number.isNaN(T.currentResolution[0]) && Math.abs(T.currentScale[0] / (rtol * Math.abs(T.current[0]) + atol) - 1) < 1e-9, `row 0: ${T.currentScale[0]}`);
  T.current.forEach((_, n) => assert.ok(n === 0 || Math.abs(T.currentScale[n] / own(T, n) - 1) < 1e-9, `t ${r.trace.t[n]}: ${T.currentScale[n]} against rtol·|I| ${own(T, n)}`));
});
