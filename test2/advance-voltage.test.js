// A terminal whose V is an unknown (a held current's) held to advance's promise (its head): within 3×
// of (rtol + atol)·V_T at the call's end and at each landing of a trace, by a rerun that steps as at a
// tighter rtol, or refused by name. The case: the HH axon's spike, V_m growing on its own on the
// upstroke, where the carried error (voltageError) grows with it: at 2.2 ms the first run is 7.2× its
// scale under Milne's estimate and 4.8× under step doubling, at rtol 1e-3 and 1e-4 alike (the error
// goes as rtol there, so a tighter rtol, not the e-fold cap, brings it in).
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { axon } from './hh-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
// a 0.2 A/m² pulse over 1–2 ms from rest
const drive = (t, side) => ({ I: { right: (t > 1e-3 || (t === 1e-3 && side === 'right')) && (t < 2e-3 || (t === 2e-3 && side === 'left')) ? 0.2 : 0 } });
const setup = () => {
  const m = compile(axon({ I: 0, analytic: true })), rest = ran(solve(m, null, { I: { right: 0 } }), 'rest');
  return { m, s0: { ...rest.state, time: 0 }, slot: m.layout.terminalSlot[1] };
};
// V_m at 2.2 ms: Milne's estimate at rtol 1e-8 (21,151 steps; its own carried estimate 2.7e-9 V, 1e-4
// of the scale at rtol 1e-3, 1e-3 at 1e-4; at rtol 1e-7 −0.0197152951)
const TRUTH = -0.0197153014675;

test('the axon\'s membrane V on its upstroke, a held current\'s: within 3× of (rtol + atol)·V_T after a rerun at a tighter rtol, voltageError its error', () => {
  const { m, s0, slot } = setup();
  for (const [rtol, errorEstimate] of [[1e-3, undefined], [1e-4, undefined], [1e-3, 'halves']]) {
    const a = ran(advance(m, s0, drive, { t1: 2.2e-3, breakpoints: [1e-3, 2e-3], rtol, ...(errorEstimate && { errorEstimate }) }), `rtol ${rtol}`);
    const V = (a.state.u[slot] + a.state.uLo[slot]) * m.VT, scale = (rtol + 1e-7) * m.VT, error = V - TRUTH;
    const vr = a.diagnostics.voltageRerun;
    assert.ok(vr && vr.runs[0].voltage.ratio > 3, `the first run over 3×: ${JSON.stringify(vr?.runs?.[0]?.voltage)}`);
    assert.match(vr.why, /^right's V's estimated error .* mV at t=0\.0022 was .*× its scale/);
    assert.ok(Math.abs(error) <= 3 * scale, `rtol ${rtol} ${errorEstimate ?? ''}: ${(Math.abs(error) / scale).toFixed(2)}× its scale, ${V} against ${TRUTH}`);
    assert.ok(Math.abs(a.state.terminals.right.voltageError / error - 1) <= 0.1, `voltageError ${a.state.terminals.right.voltageError} against the true error ${error}`);
    assert.ok(a.diagnostics.currentPromise.voltage.ratio <= 3);
  }
});

// The same spike recorded every 0.05 ms over 15 ms: its end is back at rest, the error damped, but the
// landing at 2.2 ms is held to the promise as the end is, so the call reruns for it.
test('a trace\'s landing on the upstroke is held to the promise on V as the call\'s end is', () => {
  const { m, s0 } = setup();
  const a = ran(advance(m, s0, drive, { t1: 15e-3, breakpoints: [1e-3, 2e-3], record: { every: 0.05e-3 } }), 'the spike recorded');
  const vr = a.diagnostics.voltageRerun, first = vr?.runs?.[0]?.voltage;
  assert.ok(first && first.landing && first.ratio > 3 && first.time > 2e-3 && first.time < 2.6e-3, `the first run's worst V on a landing of the upstroke: ${JSON.stringify(first)}`);
  const k = a.trace.t.findIndex((t) => Math.abs(t - 2.2e-3) < 1e-12), V = a.trace.terminals.right.V[k] - a.trace.terminals.left.V[k];
  assert.ok(Math.abs(V - TRUTH) <= 3 * 1e-3 * m.VT, `V_m at 2.2 ms on the trace: ${V} against ${TRUTH}, ${(Math.abs(V - TRUTH) / (1e-3 * m.VT)).toFixed(2)}× rtol·V_T`);
  assert.ok(a.diagnostics.currentPromise.voltage.ratio <= 3);
});

// A V error carried in over 3× (a state from errorControl 'local', which holds no promise at the end and
// doesn't rerun) can't be removed by rerunning the next call: refused at once, by name.
test('a held current\'s V error carried in over 3× its scale is refused by name', () => {
  const { m, s0 } = setup();
  const loose = ran(advance(m, s0, drive, { t1: 2.2e-3, breakpoints: [1e-3, 2e-3], errorControl: 'local' }), 'under local');
  assert.ok(Math.abs(loose.state.terminals.right.voltageError) > 3 * 1e-3 * m.VT, `carried out: ${loose.state.terminals.right.voltageError} V`);
  const on = advance(m, loose.state, drive, { t1: 2.3e-3 });
  assert.equal(on.ok, false);
  assert.match(on.reason, /^right's V: its estimated error .* mV at t=.* is .*× its scale \(\(rtol \+ atol\)·V_T, .* mV\), over the promised 3×, and .*× its scale was carried in from before this call \(state\.carried\), which no rerun of this call removes/);
});
