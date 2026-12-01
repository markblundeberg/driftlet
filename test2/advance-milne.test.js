// advance's errorEstimate 'milne' (advance.js): each step's local error from the corrector against a
// quadratic predictor through the last three accepted samples, one Newton solve a step where the two
// half steps take three. What it must keep is advance's promise (its head): within about rtol at the
// end, and each held current within 3× its scale or refused by name, with currentError its error.
// The decays' references are the design study's, as in advance-current.test.js.
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { diode, isomers } from './slice-fixtures.js';
import { mos, openBase } from './stability-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tolerance, name) => assert.ok(Math.abs(a - b) <= tolerance, `${name}: ${a} vs ${b}, tolerance ${tolerance}`);
const stepped = (def, side, from, to) => {
  const m = compile(def), s = ran(solve(m, null, { V: { [side]: from } }), 'the steady start');
  return { m, s0: { ...s.state, time: 0 }, c: { V: { [side]: to } } };
};
const MILNE = { errorEstimate: 'milne' };

test('errorEstimate is \'halves\' (the default) or \'milne\', and anything else is refused by name', () => {
  const m = compile(isomers({ V: 0 })), start = ran(advance(m, null, { V: { left: 0, right: 0 } }, { t1: 0 }), 'the start').state;
  const r = advance(m, start, { V: { left: 0, right: 0 } }, { t1: 1e-3, errorEstimate: 'predictor' });
  assert.equal(r.ok, false);
  assert.match(r.reason, /errorEstimate is 'halves' or 'milne', got "predictor"/);
  ran(advance(m, start, { V: { left: 0, right: 0 } }, { t1: 1e-3, errorEstimate: 'halves' }), 'halves by name');
});

// Closed isomers relaxing: the amount's closed form (advance.test.js's adaptive analytic answer), at a
// half the factorizations or fewer, Milne's estimate taking every BDF2 step past its first three.
test('closed isomers relax to their analytic answer under Milne\'s estimate, at half step doubling\'s factorizations or fewer', () => {
  const m = compile(isomers({ V: 0 })), zero = { V: { left: 0, right: 0 } };
  const start = ran(advance(m, null, zero, { t1: 0 }), 'the start').state;
  const K = Math.exp(2000 / m.RT), a = 1.5 / (1 + K), exact = a + (1 - a) * Math.exp(-1 - 1 / K);
  const runs = Object.fromEntries(['halves', 'milne'].map((e) => [e, ran(advance(m, start, zero, { t1: 0.1, rtol: 3e-6, errorEstimate: e }), e)]));
  const d = runs.milne.diagnostics;
  for (const [e, r] of Object.entries(runs)) near(solution(m, r.state).amounts[0] / 1e-6, exact, 3e-5, `${e}: the amount`);
  assert.ok(d.milne >= d.accepted - 4 && d.bdf2 > 0, `Milne's estimate on the BDF2 steps: ${d.milne} of ${d.accepted + d.rejected} trials`);
  assert.ok(d.factorizations <= runs.halves.diagnostics.factorizations / 2, `factorizations ${d.factorizations} against step doubling's ${runs.halves.diagnostics.factorizations}`);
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
// and the last three steps' currents), so the next call takes Milne's estimate from its first step;
// without it the call starts on the two half steps, three of them, and ends where the chain does to
// within rtol.
test('Milne\'s chain is carried across calls in state.history.milne: the next call takes no half steps', () => {
  const { m, s0, c } = stepped(diode({ Va: 0.3 }), 'left', 0.3, 0.32), rtol = 1e-3;
  const a = ran(advance(m, s0, c, { t1: 1e-9, rtol, ...MILNE }), 'to 1e-9 s');
  const chain = a.state.history.milne;
  assert.ok(chain && chain.depth >= 3 && chain.currents.length === 3, 'the chain in the state');
  const b = ran(advance(m, a.state, c, { t1: 3e-9, rtol, ...MILNE }), 'on, with the chain');
  assert.equal(b.diagnostics.milne, b.diagnostics.accepted + b.diagnostics.rejected, 'every trial Milne\'s');
  const { milne: _, ...history } = a.state.history;
  const cold = ran(advance(m, { ...a.state, history }, c, { t1: 3e-9, rtol, ...MILNE }), 'on, without it');
  assert.equal(cold.diagnostics.accepted + cold.diagnostics.rejected - cold.diagnostics.milne, 3, 'three half-step trials to rebuild it');
  const yb = b.state.terminals.left, yc = cold.state.terminals.left;
  assert.ok(Math.abs(yb.current - yc.current) <= rtol * Math.abs(yb.current), `the two ends: ${yb.current} and ${yc.current}`);
  // (a chain that doesn't fit the model is refused, as any invalid history)
  const bad = advance(m, { ...a.state, history: { ...a.state.history, milne: { ...chain, currents: chain.currents.slice(1) } } }, c, { t1: 3e-9, rtol, ...MILNE });
  assert.equal(bad.ok, false);
  assert.match(bad.reason, /invalid transient history \(its Milne chain/);
});
