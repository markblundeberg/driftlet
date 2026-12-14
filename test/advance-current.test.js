// advance's held-current promise (advance.js's head): each held terminal's current read from the
// state, returned with currentError, rerun with steps that follow its e-fold time where the estimate
// is over the promise, refused by name where that doesn't bring it in.
//
// The references are the design study's (~/.cache/driftlet-claude/2.0/advance-current-design), each the
// semi-discrete system's truth at that time, shared grid and Newton, by fixed steps alone (no adaptive
// control): the reverse diode's by three routes (BDF2 on a doubling grid and on uniform steps, and
// backward Euler, each Richardson-extrapolated; they agree to 3e-7 A/m²), the MOS's and the open
// base's by the doubling grid (M = 512 and 1024), whose own error is the bar beside each.
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src/advance.js';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { diode } from './slice-fixtures.js';
import { mos, openBase } from './stability-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const stepped = (def, side, from, to) => {
  const m = compile(def), s = ran(solve(m, null, { V: { [side]: from } }), 'the steady start');
  return { m, s0: { ...s.state, time: 0 }, c: { V: { [side]: to } } };
};
// each case in its decay, ~16–17 e-folds after its step: where BDF2's per-step phase error, z³/3 at
// z = h/τ, had summed to 4–7% of the current at rtol 1e-3 and 1e-4, with nothing said
const DECAYS = [
  { name: 'the reverse diode, 1e-10 s after −1 → −1.1 V', setup: () => stepped(diode({ Va: -1 }), 'left', -1, -1.1), t1: 1e-7 / 1024, truth: -0.0991485, bar: 3e-7 },
  { name: 'the MOS, 1.2e-10 s after 0.8 → 0.85 V', setup: () => stepped(mos(0.8), 'right', 0.8, 0.85), t1: 1e-6 / 8192, truth: -0.32180801, bar: 2.2e-5 },
  { name: 'the open base, 1.5e-11 s after 0.2 → 0.21 V', setup: () => stepped(openBase(), 'right', 0.2, 0.21), t1: 1e-6 / 65536, truth: -3.7010906, bar: 2.2e-4 },
];

for (const d of DECAYS) {
  test(`${d.name}: the current within 3× its promise or refused by name, and currentError within 15% of the true error`, () => {
    const { m, s0, c } = d.setup(), rtol = 1e-3;
    const a = advance(m, s0, c, { t1: d.t1, rtol });
    if (!a.ok) { assert.match(a.reason, /^left's current: its estimated error .* A\/m² at t=.* is .*× its scale/); return; }
    const y = a.state.terminals.left, scale = rtol * Math.abs(y.current) + 1e-10 + y.currentResolution;
    // (the reference's bar a tenth of what's judged, and the resolution no larger than rtol of it: the
    // promise here is about the time stepping, not swallowed by its floor)
    assert.ok(d.bar < 0.1 * scale, `the reference resolves the scale: ${d.bar} against ${scale}`);
    assert.ok(y.currentResolution < rtol * Math.abs(y.current), `its resolution ${y.currentResolution} below rtol·|I|`);
    const error = y.current - d.truth;
    assert.ok(Math.abs(error) <= 3 * scale, `${(Math.abs(error) / scale).toFixed(2)}× its scale: ${y.current} against ${d.truth}`);
    // the call was rerun (the first run's estimate was over 2× the scale) and says so, with what the
    // first run's estimate was against its own true error
    const first = a.diagnostics.rerun?.first.currentPromise;
    assert.ok(first, 'rerun with the e-fold cap');
    const firstError = first.current - (first.terminal === 'left' ? d.truth : -d.truth), firstEstimate = first.terminal === 'left' ? first.error : -first.error;
    // (over 10× under the estimate before the Milne review's fixes; 9.8× on the MOS after them, its first
    // run closer: what matters is that it missed past 3×, so the rerun was needed, and that its estimate
    // is judged on an error far above the reference's bar)
    assert.ok(Math.abs(firstError) > 5 * scale, `the first run missed: ${(Math.abs(firstError) / scale).toFixed(1)}× its scale`);
    for (const [estimate, truth, what] of [[firstEstimate, firstError * (first.terminal === 'left' ? 1 : -1), 'the first run'], [y.currentError, error, 'the rerun']]) {
      const ratio = estimate / truth, within = Math.abs(truth) > 10 * d.bar ? 0.15 : 0.15 + (2 * d.bar) / Math.abs(truth);
      assert.ok(Math.abs(ratio - 1) <= within, `${what}: currentError ${estimate} against the true error ${truth} (${ratio.toFixed(3)})`);
    }
    // both terminals read one current, to rounding
    assert.ok(Math.abs(a.state.terminals.right.current + y.current) <= 1e-9 * Math.abs(y.current), 'Kirchhoff between the two readings');
  });
}

// The refusal, by name: an error the rerun can't remove. A first call in coarse fixed steps (fixed
// steps return the estimate and never rerun) leaves the reverse diode's state ~8% off down its decay;
// the next call, adaptive, carries that in, over 3× its scale already: no rerun of this call removes
// it, so it refuses at once, naming the current, the estimate and what was carried in. That is at rtol 1e-6. At 1e-3 the
// error is small beside what the jump passed (some 300 A/m²), and the call is returned, the error's size said.
test('an error carried in from a coarse first call: the next call refuses by name, saying it was carried in', () => {
  const { m, s0, c } = stepped(diode({ Va: -1 }), 'left', -1, -1.1);
  const coarse = ran(advance(m, s0, c, { t1: 5e-11, step: 1e-12 }), 'the coarse fixed-step call');
  const e = coarse.state.terminals.left;
  assert.ok(Math.abs(e.currentError) > 0.02 * Math.abs(e.current), `the coarse call's estimate ${e.currentError} on ${e.current}`);
  assert.ok(coarse.diagnostics.currentPromise.ratio > 3 && !coarse.diagnostics.rerun, 'fixed steps: the estimate said, no rerun');
  const r = advance(m, coarse.state, c, { t1: 1e-7 / 1024, rtol: 1e-6 });
  assert.equal(r.ok, false);
  assert.match(r.reason, /^(left|right)'s current: its estimated error .* A\/m² at t=9\.765625e-11 is .*× its scale .*, and .*× its scale was carried in from before this call \(state\.carried\), which no rerun of this call removes/);
  assert.ok(!r.diagnostics.rerun && r.diagnostics.currentPromise.carriedIn > 3, 'refused without a rerun, on what it carried in');
  const said = ran(advance(m, coarse.state, c, { t1: 1e-7 / 1024, rtol: 1e-3 }), 'beside the larger current on record'), w = said.warnings.find((x) => x.code === 'advance.accuracy'), off = said.state.terminals.left.current - -0.0991485;
  assert.ok(w && w.largest > 100 && Math.abs(Math.abs(w.error / off) - 1) < 0.25, `${JSON.stringify(w)}, off by ${off}`);
});

// Across calls: the state carries its error (state.carried), so a chain of two calls ends where one
// call does, its estimate the true error's.
test('the reverse diode in two calls: the error carried across the seam, the promise kept at the end', () => {
  const { m, s0, c } = stepped(diode({ Va: -1 }), 'left', -1, -1.1), rtol = 1e-3, truth = -0.0991485;
  const a = ran(advance(m, s0, c, { t1: 4e-11, rtol }), 'to 4e-11 s');
  assert.ok(a.state.carried.E.some((v) => v !== 0), 'an error carried');
  const b = ran(advance(m, a.state, c, { t1: 1e-7 / 1024, rtol }), 'on to 9.8e-11 s'), y = b.state.terminals.left;
  const scale = rtol * Math.abs(y.current) + 1e-10 + y.currentResolution, error = y.current - truth;
  assert.ok(Math.abs(error) <= 3 * scale, `${(Math.abs(error) / scale).toFixed(2)}× its scale`);
  assert.ok(Math.abs(y.currentError / error - 1) < 0.15, `currentError ${y.currentError} against ${error}`);
});
