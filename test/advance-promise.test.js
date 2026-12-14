// The held-current promise at its edges (advance.js's head): the cold review's findings
// (~/.cache/driftlet-claude/2.0/review-advance-promise), each its own case at the fixture's own grid.
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src/advance.js';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { pore } from './port-fixtures.js';
import { diode } from './slice-fixtures.js';
import { carry, variant } from '../src/carry.js';
import { wire } from './port-rest-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };

// F5a. The pore (port-fixtures pore(): ε = 0, three terminals, its own grid of 1e-8 m, 3001 unknowns),
// its electrode stepped from rest, read at 2e-4 s. The carry's back-substitution asked for 1e-13 with no
// floor stalled on the mouth's rows at the first step (residuals at the rounding of their terms), the
// estimate was dropped, the promise skipped, and the port's current came back 3.51e-6 A/m², ok and
// silent, where the truth is 6.68e-6 (the review's three routes: fixed BDF2 at N = 2048–8192,
// 6.6857e-6; fixed BE with Richardson, 6.67e-6 ± 1.5e-7; adaptive with maxStep 2e-7 and 5e-8, 6.6732e-6
// and 6.6928e-6); and for a 0.5 mV step, −3.98e-7 where fixed BDF2 gives +6.65e-7 and +6.71e-7.
test('the pore at its own grid: its port current\'s estimate is kept, the call held to its promise, the right size and sign', () => {
  const m = compile(pore()), s = ran(solve(m, null, {}), 'at rest'), s0 = { ...s.state, time: 0 };
  // (the 0.5 mV step alone: the old answer was −3.98e-7, the wrong sign as well as the size)
  for (const [dV, truth, bar] of [[0.0005, 6.68e-7, 0.03]]) {
    const a = ran(advance(m, s0, { V: { electrode: dV } }, { t1: 2e-4 }), `a ${dV * 1e3} mV step`), y = a.state.terminals.electrode;
    assert.ok(Number.isFinite(y.currentError) && !a.diagnostics.currentPromise.lost, `${dV} V: the estimate kept (${a.diagnostics.currentPromise.lost})`);
    assert.ok(Math.abs(y.current / truth - 1) < bar, `${dV} V: ${y.current} against ${truth}`);
  }
});

// F5a, the rule: a current with no estimate is never passed silently. Lost (here carried in, as a
// chain does once a call has lost it), it refuses under the promise and is a warning under fixed steps.
test('a lost estimate refuses by name under the promise, and is a named warning under fixed steps', () => {
  const m = compile(pore({ grid: { hmin: 2e-7, hmax: 2e-7 } })), s = ran(solve(m, null, {}), 'at rest');
  const lost = { ...s.state, time: 0, carried: { lost: 'the step ending at t=1e-12: its back-substitution stalled' } }, c = { V: { electrode: 0.005 } };
  const r = advance(m, lost, c, { t1: 1e-6 });
  assert.equal(r.ok, false);
  assert.match(r.reason, /port 'electrode'.*: their currents have no error estimate \(carried in: .*stalled\), so the promise on them can't be kept: the state carries the loss on/);
  const f = ran(advance(m, lost, c, { t1: 1e-6, step: 1e-7 }), 'fixed steps');
  const w = f.warnings.find((x) => x.code === 'advance.estimate-lost');
  assert.ok(w && w.terminals.includes('electrode') && /no promise is checked under fixed steps/.test(w.detail), JSON.stringify(f.warnings));
});

// F1. A drive-kind switch dropped state.carried: after a coarse fixed-step first call (its estimate
// 82× its scale, said and kept), a round trip V → I → V by carry (rule 5: nothing but the terminals
// changes), or the next call naming a series resistance, came back ok 78× and 32× its scale off,
// saying 1.5×. The carried error now survives both routes (carry's rule 6), and the call refuses on it.
test('a drive-kind switch keeps the carried error: carried V → I → V, or R named at the call, the next call says what it carries in, or refuses on it', () => {
  const m = compile(diode({ Va: -1 })), s = ran(solve(m, null, { V: { left: -1 } }), 'steady'), c = { V: { left: -1.1 } }, t1 = 1e-7 / 1024;
  const coarse = ran(advance(m, { ...s.state, time: 0 }, c, { t1: 5e-11, step: 1e-12 }), 'the coarse first call');
  assert.ok(coarse.diagnostics.currentPromise.ratio > 50, 'the coarse call\'s estimate');
  const there = ran(carry(variant(m, { left: 'I' }), coarse.state), 'to I'), back = ran(carry(m, there.state), 'back to V');
  assert.ok(back.state.carried?.E, 'carry keeps the carried error');
  // (and where the promise began: each potential's start and largest excursion, mapped as the unknowns are)
  assert.ok(coarse.state.carried.excursion?.from instanceof Float64Array, 'advance carries where the promise began');
  assert.deepEqual(back.state.carried.excursion, coarse.state.carried.excursion, 'carry keeps each potential\'s excursion');
  const r = advance(m, back.state, c, { t1, rtol: 1e-3 });
  // (said, its size beside the larger current the coarse call reported, or refused: never passed over)
  const told = r.ok && r.warnings.find((w) => w.code === 'advance.accuracy');
  assert.ok(r.ok ? told?.ratio > 3 && told.carriedIn > 3 && told.largest >= Math.abs(coarse.state.terminals.left.current) : /× its scale was carried in from before this call/.test(r.reason), `carried V → I → V: ${r.reason ?? JSON.stringify(told)}`);
  assert.deepEqual(back.state.carried.largest, coarse.state.carried.largest, 'carry keeps the largest current reported');
  // Behind R the switch holds V at the state's own, so the current (V_src − V)/R carries no error at the
  // start, and Kirchhoff gives the other terminal's: the carried error reaches it over the next steps, and
  // the call's estimate must read it. The true current at t1, −0.0991637 A/m², is the same two legs at
  // rtol 1e-7, the first adaptive (rtol 1e-6 agrees to 9e-8): the coarse start leaves 7.2e-3 A/m² in it,
  // 7%. Whether that is over 3× its scale is the reading's resolution's call (behind 1e-12 Ω·m² the scale
  // is mostly the resolution, 1/R times V̂'s rounding, which the last steps set): refused at 4.27× of 1.8e-3
  // A/m² before the jump took Gauss's stable form, ok at 2.89× of 2.6e-3 since (2.0/dec3c-advance), the
  // estimate 1.05× the true error. What F1 was: ok and saying 1.5× where it was 32×.
  const R = advance(m, coarse.state, { V: { left: -1.1 }, R: { left: 1e-12 } }, { t1, rtol: 1e-3 });
  if (!R.ok) assert.match(R.reason, /current: its estimated error .*× its scale .* over the promised 3×/);
  else {
    const y = R.state.terminals.left, wrong = y.current - -0.0991637;
    assert.ok(Math.abs(wrong) > 3e-3, `the coarse start's error is in the current: ${wrong}`);
    assert.ok(y.currentError / wrong > 0.8 && y.currentError / wrong < 1.25, `R named at the call: estimate ${y.currentError} A/m² against the true error ${wrong}`);
    if (R.diagnostics.currentPromise.ratio > 3) return void assert.ok(R.warnings.some((x) => x.code === 'advance.accuracy' && x.ratio > 3), 'past its 3×, and said');
    // (within it only through the resolution, 27× rtol·|I|, and the error over that resolution: said,
    // advance.current-resolution, the current good to about its error: 2.0/advance-edges)
    const w = R.warnings.find((x) => x.code === 'advance.current-resolution');
    assert.ok(w && w.ratio > 3 && Math.abs(w.error) > w.resolution, `said: ${JSON.stringify(R.warnings.map((x) => x.code))}`);
    assert.match(w.detail, /good to about 0\.007\d* A\/m², not to rtol/);
  }
});

// A call's end met by a sliver: its currentResolution, which the promise counts in its scale, is its last
// step's equation's, and a sliver's is far coarser. The diode held at 0.3 V, steps at maxStep 1e-9 s, to a
// hair past ten of them: the last step was 1e-14 s and the resolution 1.3e-6 A/m², 900× the 1.4e-9 at
// t1 = 1e-8 (and the reverse diode behind R, a coarse call's error carried in, passed 7% off as 1.26×,
// F1 above). Now the end is reached by two even steps, as a record's landing is. (Two even steps of half
// the step: a step's resolution goes as 1/h, so about 2× the straight call's by its own law, and its
// rounding part scatters: 1.83× and 2.05× from steady states 3.6e-15 RT apart, the two routes of
// steady's ramp; the sliver was 900×.)
test('a call\'s end is reached by two even steps, not a step and a sliver: its resolution a step\'s', () => {
  const m = compile(diode()), s0 = { ...ran(solve(m, null, { V: { left: 0.3 } }), 'steady').state, time: 0 };
  const at = (t1) => ran(advance(m, s0, { V: { left: 0.3 } }, { t1, maxStep: 1e-9, initialStep: 1e-9 }), `to ${t1}`).state;
  const even = at(1e-8), hair = at(1e-8 * (1 + 1e-6));
  assert.ok(hair.lastStep > 0.25e-9, `the last step ${hair.lastStep} s`);
  assert.ok(hair.terminals.left.currentResolution < 3 * even.terminals.left.currentResolution, `the resolution ${hair.terminals.left.currentResolution} against ${even.terminals.left.currentResolution} A/m² at t1 = 1e-8`);
});

// F2. A trace's landed currents weren't held to the promise: the reverse diode's step recorded at
// 9.8e-11 s (17 e-folds down its decay) in a call to 1e-9 s landed 6.4% off at rtol 1e-3, 69× its scale,
// ok, the end judged alone. Each landing is now judged as the end is, and reruns the call. The truth: the
// design study's three routes, −0.0991485 ± 3e-7 A/m².
test('a trace\'s landing inside a decay is held to the promise: the call reruns on it', () => {
  const m = compile(diode({ Va: -1 })), s = ran(solve(m, null, { V: { left: -1 } }), 'steady'), rtol = 1e-3, at = 1e-7 / 1024;
  const r = ran(advance(m, { ...s.state, time: 0 }, { V: { left: -1.1 } }, { t1: 1e-9, rtol, record: { at: [at, 1e-9] } }), 'the recorded call');
  const k = r.trace.t.indexOf(at), I = r.trace.terminals.left.current[k], res = r.trace.terminals.left.currentResolution[k];
  const scale = rtol * Math.abs(I) + 1e-10 + res;
  assert.ok(Math.abs(I + 0.0991485) <= 3 * scale, `the landing ${I}: ${(Math.abs(I + 0.0991485) / scale).toFixed(1)}× its scale`);
  assert.ok(r.diagnostics.rerun?.first.currentPromise.landing, 'rerun on the landing\'s ratio');
});

// F4. The e-fold cap counted the current's own e-folds, infinite on the way to a zero, and summed them,
// so an oscillation piled them up; and a rerun's cap stayed on for every later call of a chain. A
// reverse diode under a 10 mV, 1 GHz sine (9873 A/m²) read at its zero crossing was refused, "step size
// underflows", as was a sine started from a chain that had once rerun; each is ok from a fresh state.
// Now the cap counts a current's e-folds only where it moves as an exponential mode (its curvature
// index I·Ï/İ² over 0.5), so a zero crossing costs no capped steps, and the promise's scale takes rtol of
// the current's change over the last step where that is larger (a timing promise at a zero).
test('a sine read at its zero crossing, and a sine after a chain that once reran: neither refused, each within its promise', () => {
  const m = compile(diode({ Va: -1 })), s = ran(solve(m, null, { V: { left: -1 } }), 'steady'), s0 = { ...s.state, time: 0 }, f = 1e9;
  const sine = (V0, t0 = 0) => (t) => ({ V: { left: V0 + 0.01 * Math.sin(2 * Math.PI * f * (t - t0)) } });
  // (the crossing the review found from a trace of this sine)
  const z = ran(advance(m, s0, sine(-1), { t1: 1.2547536300751184e-9 }), 'ending at the zero crossing');
  assert.ok(z.diagnostics.currentPromise.ratio <= 3 && Math.abs(z.state.terminals.left.currentError) < 1, JSON.stringify(z.diagnostics.currentPromise));
  const c = { V: { left: -1.1 } }, a = ran(advance(m, s0, c, { t1: 1e-7 / 1024 }), 'call 1, mid-decay');
  assert.ok(a.diagnostics.rerun && a.state.carried.capped, 'call 1 reran and hands on its cap');
  const b = ran(advance(m, a.state, c, { t1: 1e-7 }), 'call 2, a hold');
  // (still capped, as a chain through a decay must be: the cap lets a crossing pass)
  const s3 = ran(advance(m, b.state, sine(-1.1, 1e-7), { t1: 1e-7 + 1.3 / f }), 'call 3, a sine');
  assert.ok(b.state.carried.capped && s3.diagnostics.accepted < 2000, `call 3 in ${s3.diagnostics.accepted} steps`);
});

// F3. Under a moving drive each record landing re-read the current without the drive's rate, so the
// next step counted the C·V̇ term's difference as e-folds: ~0.2 a landing, 32% more steps at 100
// landings in a capped run (the reverse diode ramped −1 → −1.1 V over 5e-11 s, read at 1.2e-10 s, which
// reruns). The re-reads now carry the step's own rate (and the drive's just after the start or a jump).
test('record landings under a ramp leave the e-fold cap\'s count alone: the capped run takes the steps it takes without them', () => {
  const m = compile(diode({ Va: -1 })), s = ran(solve(m, null, { V: { left: -1 } }), 'steady'), T = 5e-11, t1 = 1.2e-10;
  const drive = (t) => ({ V: { left: -1 - 0.1 * Math.min(1, Math.max(0, t / T)) } });
  const run = (record) => ran(advance(m, { ...s.state, time: 0 }, drive, { t1, breakpoints: [T], ...(record && { record }) }), 'the ramp');
  const [none, many] = [run(null), run({ every: t1 / 100 })];
  assert.ok(none.diagnostics.rerun && many.diagnostics.rerun, 'both reran with the cap');
  // (to 1%: each landing refreshes λ, which moves the readings in their last digits; summed before, 38.1 and 46.9)
  const [a, b] = [none, many].map((r) => r.diagnostics.currentPromise.efolds);
  assert.ok(Math.abs(b / a - 1) < 0.01, `e-folds ${b} with 100 landings, ${a} without`);
  // (the landings' own cut steps apart: 100 landings, 1/7 of the steps)
  assert.ok(many.diagnostics.accepted <= 1.1 * none.diagnostics.accepted, `${many.diagnostics.accepted} steps with 100 landings, ${none.diagnostics.accepted} without`);
});

// F5b. A conductor with three terminals (port-rest-fixtures wire(): a port on the metal, an empty
// contact counting as a terminal). The step's matrix at h = 0 is singular there (the metal's far node
// stores nothing: its potential is fixed by rates alone), and with no two-terminal Kirchhoff the call
// read nothing and warned (advance.current-unestimated). Now that node's row is read as its rate at
// h = 0 (step-equation.js's reading form): each current is read from the state, its estimate kept,
// the three sum to zero, and they integrate to the charge passed (measured 2.8e-14 A/m² of 0.094 over
// 0.1 µs at 10 µs, and a sum of 2.8e-17).
test('a conductor with three terminals: each current read from the state, Kirchhoff, the charge passed', () => {
  const m = compile(wire()), s = ran(solve(m, null, {}), 'at rest'), drive = { V: { wire: 0.01 } };
  const a = ran(advance(m, { ...s.state, time: 0 }, drive, { t1: 1e-5 }), 'a 10 mV step');
  assert.ok(!a.warnings.some((x) => x.code === 'advance.current-unestimated'), JSON.stringify(a.warnings));
  assert.ok(!a.diagnostics.currentReading && !a.diagnostics.currentPromise.unestimated, `${a.diagnostics.currentReading}`);
  const T = a.state.terminals, all = Object.values(T);
  for (const [k, t] of Object.entries(T)) assert.ok(Number.isFinite(t.currentError) && Number.isFinite(t.currentResolution), `${k}: ${t.currentError}, ${t.currentResolution}`);
  const sum = all.reduce((p, t) => p + t.current, 0);
  assert.ok(Math.abs(sum) <= all.reduce((p, t) => p + t.currentResolution, 0) + 1e-12 * Math.abs(T.wire.current), `the currents sum to ${sum}`);
  const D = 1e-7, p = ran(advance(m, { ...a.state, carried: undefined }, drive, { t1: 1e-5 + D, maxStep: D / 64, record: { at: [1e-5 + D / 2, 1e-5 + D] } }), 'the span');
  for (const k of ['left', 'wire']) {
    // (row 0 the call's start: the state's own reading there, T's)
    const c = p.trace.terminals[k].current, S = (c[0] + 4 * c[1] + c[2]) / 6, P = p.trace.terminals[k].passed[2] / D;
    assert.ok(Math.abs(c[0] - T[k].current) <= 1e-9 * Math.abs(T[k].current), `${k}: row 0 ${c[0]} against the state's ${T[k].current}`);
    assert.ok(Math.abs(S - P) <= 1e-10 * Math.abs(S), `${k}: the readings integrate to ${S}, the charge passed ${P}`);
  }
});
