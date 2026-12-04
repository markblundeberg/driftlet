// advance's errorEstimate 'milne' (advance.js): each step's local error from the corrector against a
// quadratic predictor through the last three accepted samples, one Newton solve a step where the two
// half steps take three. What it must keep is advance's promise (its head): within about rtol at the
// end, and each held current within 3× its scale or refused by name, with currentError its error.
// The decays' references are the design study's, as in advance-current.test.js.
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { diode, isomers } from './slice-fixtures.js';
import { mos, openBase } from './stability-fixtures.js';
import { cvCell, sweep } from './cv-fixtures.js';
import { brusselator } from './instability-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tolerance, name) => assert.ok(Math.abs(a - b) <= tolerance, `${name}: ${a} vs ${b}, tolerance ${tolerance}`);
const stepped = (def, side, from, to) => {
  const m = compile(def), s = ran(solve(m, null, { V: { [side]: from } }), 'the steady start');
  return { m, s0: { ...s.state, time: 0 }, c: { V: { [side]: to } } };
};
const MILNE = { errorEstimate: 'milne' };

test('errorEstimate is \'milne\' (the default) or \'halves\', and anything else is refused by name', () => {
  const m = compile(isomers({ V: 0 })), start = ran(advance(m, null, { V: { left: 0, right: 0 } }, { t1: 0 }), 'the start').state;
  const r = advance(m, start, { V: { left: 0, right: 0 } }, { t1: 1e-3, errorEstimate: 'predictor' });
  assert.equal(r.ok, false);
  assert.match(r.reason, /errorEstimate is 'halves' or 'milne', got "predictor"/);
  // (the default is Milne's: every BDF2 step after the first three its estimate's, the same steps as
  // asked by name; 'halves' by name takes none)
  const plain = ran(advance(m, start, { V: { left: 0, right: 0 } }, { t1: 1e-3 }), 'the default').diagnostics;
  const named = ran(advance(m, start, { V: { left: 0, right: 0 } }, { t1: 1e-3, errorEstimate: 'milne' }), 'milne by name').diagnostics;
  assert.ok(plain.milne > 0 && plain.milne >= plain.accepted - 4, `Milne's estimate by default: ${plain.milne} of ${plain.accepted} steps`);
  assert.deepEqual([plain.accepted, plain.rejected, plain.factorizations], [named.accepted, named.rejected, named.factorizations]);
  const halves = ran(advance(m, start, { V: { left: 0, right: 0 } }, { t1: 1e-3, errorEstimate: 'halves' }), 'halves by name').diagnostics;
  assert.equal(halves.milne, undefined);
});

// Closed isomers relaxing: the amount's closed form (advance.test.js's adaptive analytic answer). At each
// rtol Milne's error within 1.5× step doubling's (both measured 0.18–0.21 of rtol: its estimate scaled as
// the half steps' is; ten times too lax, it was 0.74–0.97, 3.5–4.5× theirs, and still within rtol, so the
// promise alone doesn't see it), at half step doubling's factorizations or fewer, each at κ = √rtol (its head).
// (Under the try at κ = 1 it had, removed (2.0/promise-scales), both kept it at 1e-3, 1.86 and 1.87 of rtol;
// at 1e-4 and 3e-6 they abandoned it for κ = √rtol's 0.21–0.23.)
test('closed isomers relax to their analytic answer under Milne\'s estimate, as close as step doubling at each rtol, at half its factorizations or fewer', () => {
  const m = compile(isomers({ V: 0 })), zero = { V: { left: 0, right: 0 } };
  const start = ran(advance(m, null, zero, { t1: 0 }), 'the start').state;
  const K = Math.exp(2000 / m.RT), a = 1.5 / (1 + K), exact = a + (1 - a) * Math.exp(-1 - 1 / K);
  for (const rtol of [1e-3, 1e-4, 3e-6]) {
    const runs = Object.fromEntries(['halves', 'milne'].map((e) => [e, ran(advance(m, start, zero, { t1: 0.1, rtol, errorEstimate: e }), `${e} at ${rtol}`)]));
    const error = (e) => Math.abs(solution(m, runs[e].state).amounts[0] / 1e-6 - exact), d = runs.milne.diagnostics;
    assert.ok(error('milne') <= 3 * rtol * exact && error('milne') <= 1.5 * error('halves'), `rtol ${rtol}: Milne's error ${error('milne')} against step doubling's ${error('halves')}`);
    assert.ok(d.milne >= d.accepted - 4 && d.bdf2 > 0, `Milne's estimate on the BDF2 steps: ${d.milne} of ${d.accepted + d.rejected} trials`);
    assert.ok(d.factorizations <= runs.halves.diagnostics.factorizations / 2, `rtol ${rtol}: factorizations ${d.factorizations} against step doubling's ${runs.halves.diagnostics.factorizations}`);
  }
});

// The held-current promise under Milne: each decay ~16–17 e-folds after its step, where the norm can't
// see the mode the current follows. Within 3× its scale or refused by name, and currentError within
// 15% of the true error (the rerun's cap is the estimator's business; the estimate's is the carried
// error's, which Milne doesn't touch).
const DECAYS = [
  { name: 'the reverse diode, 1e-10 s after −1 → −1.1 V', setup: () => stepped(diode({ Va: -1 }), 'left', -1, -1.1), t1: 1e-7 / 1024, truth: -0.0991485, bar: 3e-7 },
  { name: 'the MOS, 1.2e-10 s after 0.8 → 0.85 V', setup: () => stepped(mos(0.8), 'right', 0.8, 0.85), t1: 1e-6 / 8192, truth: -0.32180801, bar: 2.2e-5 },
  { name: 'the open base, 1.5e-11 s after 0.2 → 0.21 V', setup: () => stepped(openBase(), 'right', 0.2, 0.21), t1: 1e-6 / 65536, truth: -3.7010906, bar: 2.2e-4 },
];
for (const d of DECAYS) {
  test(`Milne's estimate, ${d.name}: the current within 3× its promise or refused by name, currentError within 15% of the true error`, () => {
    const { m, s0, c } = d.setup(), rtol = 1e-3;
    const a = advance(m, s0, c, { t1: d.t1, rtol, ...MILNE });
    if (!a.ok) { assert.match(a.reason, /^left's current: its estimated error .* A\/m² at t=.* is .*× its scale/); return; }
    assert.ok(a.diagnostics.milne > 0, 'Milne\'s estimate taken');
    const y = a.state.terminals.left, scale = rtol * Math.abs(y.current) + 1e-10 + y.currentResolution, error = y.current - d.truth;
    assert.ok(d.bar < 0.1 * scale, `the reference resolves the scale: ${d.bar} against ${scale}`);
    assert.ok(Math.abs(error) <= 3 * scale, `${(Math.abs(error) / scale).toFixed(2)}× its scale: ${y.current} against ${d.truth}`);
    const within = Math.abs(error) > 10 * d.bar ? 0.15 : 0.15 + (2 * d.bar) / Math.abs(error);
    assert.ok(Math.abs(y.currentError / error - 1) <= within, `currentError ${y.currentError} against the true error ${error}`);
  });
}

// Across calls: the state carries Milne's chain (state.history.milne: the sample before its previous one
// and the charges passed over the last two steps), so the next call takes Milne's estimate from its first step;
// without it the call starts on the two half steps, three of them, and ends where the chain does to
// within rtol.
test('Milne\'s chain is carried across calls in state.history.milne: the next call takes no half steps', () => {
  const { m, s0, c } = stepped(diode({ Va: 0.3 }), 'left', 0.3, 0.32), rtol = 1e-3;
  const a = ran(advance(m, s0, c, { t1: 1e-9, rtol, ...MILNE }), 'to 1e-9 s');
  const chain = a.state.history.milne;
  assert.ok(chain && chain.depth >= 3 && chain.passed.length === 2, 'the chain in the state');
  const b = ran(advance(m, a.state, c, { t1: 3e-9, rtol, ...MILNE }), 'on, with the chain');
  assert.equal(b.diagnostics.milne, b.diagnostics.accepted + b.diagnostics.rejected, 'every trial Milne\'s');
  const { milne: _, ...history } = a.state.history;
  const cold = ran(advance(m, { ...a.state, history }, c, { t1: 3e-9, rtol, ...MILNE }), 'on, without it');
  assert.equal(cold.diagnostics.accepted + cold.diagnostics.rejected - cold.diagnostics.milne, 3, 'three half-step trials to rebuild it');
  const yb = b.state.terminals.left, yc = cold.state.terminals.left;
  assert.ok(Math.abs(yb.current - yc.current) <= rtol * Math.abs(yb.current), `the two ends: ${yb.current} and ${yc.current}`);
  // (a chain that doesn't fit the model is refused, as any invalid history)
  const bad = advance(m, { ...a.state, history: { ...a.state.history, milne: { ...chain, passed: chain.passed.slice(1) } } }, c, { t1: 3e-9, rtol, ...MILNE });
  assert.equal(bad.ok, false);
  assert.match(bad.reason, /invalid transient history \(its Milne chain/);
});

// The Fe CV recorded every millivolt (record.test.js's) under Milne's estimate at rtol 1e-3, each landed
// current against step doubling's at rtol 1e-6 (fixtures/cv-ref.mjs). Its record cuts a step at every
// landing, so the step ratio changes every 10 ms: a check on the currents themselves, each F·ΔQ/h with a
// bias that depends on its step's ratio, read the biases' difference there (rejections in pairs, and up
// to 2× rtol off away from the zero crossing, 26× its scale at it); on the charge passed, within rtol.
test('the Fe³⁺/Fe²⁺ CV recorded every millivolt under Milne\'s estimate: each current within rtol where it is over 1% of its peak, within 3× its scale at its zero crossing', () => {
  const ref = JSON.parse(readFileSync(new URL('./fixtures/cv-ref.json', import.meta.url), 'utf8'));
  const nu = 0.1, rtol = 1e-3, m = compile(cvCell()), sw = sweep(nu), start = ran(solve(m, null, { V: { left: sw.from } }), 'the start');
  const cv = ran(advance(m, start.state, sw.drive, { t1: sw.period, breakpoints: sw.breakpoints, record: { every: 1e-3 / nu }, rtol, ...MILNE }), 'the sweep');
  const d = cv.diagnostics, I = cv.trace.terminals.left.current.slice(1), peak = Math.max(...ref.I.map(Math.abs));
  assert.equal(I.length, ref.I.length);
  assert.ok(d.milne > 0.9 * d.accepted && d.rejected < 0.02 * d.accepted, `Milne's on ${d.milne} of ${d.accepted} steps, ${d.rejected} rejected`);
  assert.equal(d.restCheck, undefined, 'a sweep never rests: no stability() check (advance.unstable-rest\'s)');
  let far = { ratio: 0 };
  const ratioAt = (k) => Math.abs(I[k] - ref.I[k]) / (rtol * Math.abs(ref.I[k]) + 1e-10);
  I.forEach((x, k) => {
    const r = ref.I[k], ratio = ratioAt(k);
    if (Math.abs(r) > 0.01 * peak && ratio > far.ratio) far = { ratio, t: ref.t[k], x, r };
  });
  assert.ok(far.ratio <= 1, `${far.ratio.toFixed(2)}× rtol·|I| at t=${far.t}: ${far.x} against ${far.r}`);
  // (the zero crossing: the landing of the two either side of the reference's one sign change with the
  // smaller |I|, t = 8.49 s, I = −0.0205 A/m². Taken as the smallest |I| anywhere, it was the sweep's first
  // landing, t = 0.01 s, 0.0184 A/m², 0.0056× its scale where the crossing was 1.63×: the Milne review)
  const flips = ref.I.flatMap((r, k) => (k > 0 && Math.sign(r) !== Math.sign(ref.I[k - 1]) ? [k] : []));
  assert.equal(flips.length, 1, `the reference's current changes sign once: at ${flips.map((k) => ref.t[k])}`);
  const z = Math.abs(ref.I[flips[0]]) < Math.abs(ref.I[flips[0] - 1]) ? flips[0] : flips[0] - 1;
  assert.ok(ref.t[z] > 8 && ref.t[z] < 9, `the crossing at t=${ref.t[z]}`);
  // (within 3× its scale as the call judged it, currentScale: near a zero rtol of its passage's size, 7.3 A/m²
  // here, advance.js's head. Against rtol·|I| the default read 1.1× at κ = √rtol and 14× under the try at κ = 1 it
  // had (since removed), a timing error of 1.5e-5 s, which the promise no longer asks of a zero)
  const scale = cv.trace.terminals.left.currentScale[z + 1]; // (row 0 the call's start)
  assert.ok(Math.abs(I[z] - ref.I[z]) <= 3 * scale, `at the zero crossing, t=${ref.t[z]}: ${(Math.abs(I[z] - ref.I[z]) / scale).toFixed(2)}× its scale (${ratioAt(z).toFixed(2)}× rtol·|I|), ${I[z]} against ${ref.I[z]}`);
});

// Step doubling's own current check (errorEstimate 'halves', now the option; also every call's first
// three steps and each breakpoint's): the two solves' round-off floors in its scale, not subtracted from
// the gap. Subtracted, where the floor is about κ·rtol·|I| the ratio jumped from 0 to several times
// the scale over a factor of 2 in h and the controller chattered on it, locked to the record's
// landings: the CV's first quarter at rtol 1e-4, 158 rejections of 1,612 trials (the whole sweep 342
// of 4,343); in the scale, 17 (37), at 3% fewer factorizations, and its currents within rtol.
test('step doubling\'s current check on the Fe³⁺/Fe²⁺ CV recorded every millivolt at rtol 1e-4: its round-off floor in the scale, so it doesn\'t chatter at the landings', () => {
  const ref = JSON.parse(readFileSync(new URL('./fixtures/cv-ref.json', import.meta.url), 'utf8'));
  const nu = 0.1, rtol = 1e-4, m = compile(cvCell()), sw = sweep(nu), start = ran(solve(m, null, { V: { left: sw.from } }), 'the start');
  const cv = ran(advance(m, start.state, sw.drive, { t1: sw.period / 4, record: { every: 1e-3 / nu }, rtol, errorEstimate: 'halves' }), 'the first quarter');
  const d = cv.diagnostics, I = cv.trace.terminals.left.current.slice(1), peak = Math.max(...ref.I.map(Math.abs));
  assert.equal(d.milne, undefined);
  assert.ok(d.rejected <= 0.03 * d.accepted, `${d.rejected} rejected of ${d.accepted + d.rejected} trials`);
  let far = { ratio: 0 };
  I.forEach((x, k) => {
    near(cv.trace.t[k + 1], ref.t[k], 1e-12, `landing ${k}`); // (row 0 the call's start)
    const r = ref.I[k], ratio = Math.abs(x - r) / (rtol * Math.abs(r) + 1e-10);
    if (Math.abs(r) > 0.01 * peak && ratio > far.ratio) far = { ratio, t: ref.t[k], x, r };
  });
  assert.ok(far.ratio <= 1, `${far.ratio.toFixed(2)}× rtol·|I| at t=${far.t}: ${far.x} against ${far.r}`);
});

// The Milne review's M3, and M2 its consequence: in a run Milne's estimate read 2/3 of what a step
// commits at equal steps (0.39 after a halving), and through the unknowns' third derivative (a level's,
// its ln-amount's) rather than the stored amounts', where BDF2's error is. On the Brusselator's limit
// cycle (instability-fixtures brusselator(3), started 30% off its focus) the phase ran fast by 2.29e-4
// of t at rtol 1e-3, 3.2× step doubling's 7.1e-5, X 32× rtol off by 100 s, ok. The upward crossing of
// x* nearest 100 s: 100.49404 s (fixed-step BDF2 at h = 0.004 and 0.002 s, Richardson; review-milne
// a4-phase). Now the gap in the amounts, 1.5× the local error: 8.1e-5 of t, 6.6e-3 s there.
test('the Brusselator\'s limit cycle under Milne\'s estimate: its phase within 1e-4 of t at 100 s at rtol 1e-3, as step doubling\'s', () => {
  const { m, s } = brusselator(3);
  const L = m.layout, names = m.spec.species.map((q) => q.name);
  const X = [...L.kind.keys()].filter((r) => L.kind[r] === 'level' && names[L.species[r]] === 'X'), mx = X[X.length >> 1];
  const u = Float64Array.from(s.state.u);
  for (const r of X) u[r] += Math.log1p(0.3);
  const s0 = { ...s.state, u, time: 0, status: 'start' };
  delete s0.terminals; delete s0.carried; delete s0.history;
  const x0 = s.state.u[mx] + s.state.uLo[mx], xOf = (st) => Math.exp(st.u[mx] + st.uLo[mx] - x0) - 1;
  const tc = 100.49404;
  let r = ran(advance(m, s0, {}, { t1: tc - 0.4 }), 'to the window'), st = r.state, prev = xOf(st), t = null;
  for (let k = 1; k <= 80 && t === null; k++) {
    r = ran(advance(m, st, {}, { t1: tc - 0.4 + 0.01 * k }), 'in the window');
    const v = xOf(r.state);
    if (prev < 0 && v >= 0) t = st.time + (0.01 * -prev) / (v - prev);
    st = r.state; prev = v;
  }
  assert.ok(t !== null, 'a crossing within ±0.4 s');
  assert.ok(Math.abs(t - tc) <= 1e-4 * tc, `the crossing at ${t} s against ${tc} s: ${((t - tc) / tc).toExponential(2)} of t`);
});

// The Fe CV at rtol 1e-5 through its zero crossing (8.49 s). The charge check floored at the ledger's
// Kirchhoff floor, every Gauss row's rounding (7e-15 mol/m² on its 176 Gauss and neutrality rows, against
// residuals of 1.5e-16 and the terminal's own terms' 1e-23): at rtol 1e-5 that floor set every step, the
// steps stopped shrinking with rtol, and the error stopped falling: 1.5–1.8e-6 A/m² at the crossing at rtol
// 1e-3, 1e-4 and 1e-5 alike, 8.8× its scale at 1e-5, and the recorded sweep refused after three reruns at
// 4.4× (2.0/milne-cv5). A window, so it runs in a test's time: the default run's state at 8.4 s, its
// carried error dropped (the window's own stepping is judged), to 8.5 s at rtol 1e-5, against fixed-step
// BDF2 from the same state at h = 4e-4 and 2e-4 s, Richardson (the whole sweep's order ratios 4.00 from
// 4e-4 to 1e-4, so its residual ~1e-9 A/m² against a scale of 2e-7).
test('the Fe³⁺/Fe²⁺ CV at rtol 1e-5 through its zero crossing: within its promise in its first run, against fixed-step BDF2', () => {
  const nu = 0.1, rtol = 1e-5, m = compile(cvCell()), sw = sweep(nu), start = ran(solve(m, null, { V: { left: sw.from } }), 'the start');
  // (the prep state at 8.4 s run at rtol 1e-4 so the window's reference crosses near −0.0205 A/m²; at
  // default rtol 1e-3, I(8.4) = 1.62 A/m² admits ~1.6e-3 error in s0, which moved truth to −0.0201 once
  // the current check stopped over-stepping the unrecorded sweep at 2,869 steps)
  const s0 = { ...ran(advance(m, start.state, sw.drive, { t1: 8.4, breakpoints: sw.breakpoints, rtol: 1e-4 }), 'to 8.4 s').state };
  delete s0.carried;
  const at = [8.47, 8.49, 8.5], k = 2; // (8.49 s: row 0 is the call's start)
  const window = (o) => ran(advance(m, s0, sw.drive, { t1: 8.5, breakpoints: sw.breakpoints, record: { at }, ...o }), JSON.stringify(o));
  const w = window({ rtol }), [c, f] = [4e-4, 2e-4].map((step) => window({ step }).trace.terminals.left.current[k]);
  // (its scale as the call judged it, currentScale: the passage its state carries in from the descent after the
  // vertex, rtol of 7.3 A/m², advance.js's head; against rtol·|I|, at κ = 1 under the try since removed, it read 4.0×)
  const truth = f + (f - c) / 3, T = w.trace.terminals.left, error = T.current[k] - truth;
  const scale = T.currentScale[k];
  assert.ok(Math.abs(truth + 0.0205) < 2e-4, `the crossing's current ${truth} A/m²`);
  assert.equal(w.diagnostics.rerun, undefined, `no rerun: ${JSON.stringify(w.diagnostics.rerun?.first?.currentPromise)}`);
  assert.ok(Math.abs(error) <= 3 * scale, `at the zero crossing: ${(Math.abs(error) / scale).toFixed(2)}× its scale, ${T.current[k]} against ${truth}`);
  assert.ok(Math.abs(T.currentError[k] / error - 1) < 0.25, `currentError ${T.currentError[k]} against the true error ${error}`);
});
