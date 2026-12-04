// Three edges of advance's clock and breakpoints (2.0/review-dec3d's findings 2, 3 and 5): a breakpoint a
// hair before a call's end, a state's clock moved by retime(), and a segment late on the clock too short
// for the clock to cut.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, retime, CallError } from '../src2/index.js';
import { advance } from '../src2/advance.js';
import { compile as compileModel } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { ownerOf } from '../src2/api.js';
import { diode } from './slice-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
// the next binary64 time after x (x > 0), n of them on
const up = (x, n = 1) => { const b = new DataView(new ArrayBuffer(8)); b.setFloat64(0, x); b.setBigUint64(0, b.getBigUint64(0) + BigInt(n)); return b.getFloat64(0); };
const largest = (a, b) => { let m = 0; for (let k = 0; k < a.u.length; k++) m = Math.max(m, Math.abs((a.u[k] - b.u[k]) + (a.uLo[k] - b.uLo[k]))); return m; };

// stress2 cell 8 on advance-gauss-floor's grid: NaCl with OH⁻ against a blocking electrode, at rest
const ions = {
  'Na+': { z: 1, D: 1.3993330231115009e-9, mu0: -261905 },
  'Cl-': { z: -1, D: 2.1315177683377585e-9, mu0: -131228 },
  'OH-': { z: -1, D: 5.273e-9, mu0: -157244 },
};
function cell8() {
  const c = { 'Na+': 691.5191266761378, 'Cl-': 489.89919448202335, 'OH-': 201.61993219411457 }, L = 0.0008758290756896417, C = 0.03901802932435284, dV = 0.06206241282983683;
  const def = {
    T: 300,
    library: [{
      species: Object.entries(ions).map(([name, s]) => ({ name, z: s.z, cRef: 1000 })),
      materials: { water: { epsr: 78.3, species: Object.fromEntries(Object.entries(ions).map(([name, s]) => [name, { D: s.D, mu0: s.mu0 }])), T: 300, mu0T: 298.15 } },
    }],
    regions: [{ name: 'cell', material: 'water', length: L, c0: { ...c } }],
    contacts: { left: { bath: { c: { ...c }, reference: 'Cl-' }, V: 0 }, right: { V: 0, capacitance: { C, zeroCharge: 0 } } },
    grid: { hmin: 1e-9, hmax: 4e-5, ratio: 1.5 },
  };
  const dev = compile(def), rest = ran(dev.solve({ V: { right: 0 } }), 'cell 8 at rest');
  return { dV, dev, rest };
}
// At 10⁶ s the clock lies in [2¹⁹, 2²⁰): its resolution is 2⁻³³ s, and 4ε·|t| is 7.6 of them.
const late = 1e6, res = 2 ** -33;

// F5. Late on the clock a step ending within 4ε·|t| of a breakpoint or the end ends on it, so a segment
// shorter than that is one step; rejected, it was proposed again at full length, 100,000 times, then "step
// budget exhausted" (cell 8 at 1e6 s mid-transient, breakpoints 3, 7 or 9 resolutions apart: 269 steps,
// then 331 rejections of 600 at the same length). Now the first rejection that halving can't bring out
// of the window refuses, naming the clock and retime.
test('a segment late on the clock too short to cut: refused at its first rejection, naming the clock', () => {
  const { dV, rest } = cell8(), model = ownerOf(rest).model, from = { ...rest.state, time: late }, e = late + 4096 * res;
  for (const n of [3, 9]) {
    const r = advance(model, from, { V: { right: dV } }, { t1: e + 4096 * res, rtol: 1e-6, breakpoints: [e, e + n * res], maxAttempts: 600 });
    assert.equal(r.ok, false);
    assert.match(r.reason, new RegExp(`^the step from t=1000000\\.0000004768 to t=\\S+ \\(\\S+ s, ${n}\\.00 of the clock's resolution there, ${res} s\\) was rejected \\(local error ratio \\S+\\) and can't be shortened: .*retime\\(state, t\\)`));
    assert.ok(r.diagnostics.rejected < 20, `${n} resolutions: ${r.diagnostics.rejected} rejections`);
  }
});

// F5's by-catch: a ramp under 2δ, the jump probe's spacing (128 resolutions at 1e6 s, 1e-9 of the span near
// zero), read its other knot as a jump and was refused "the drive jumps … without saying so by side". The
// probe now stays within the segment. The ramp over 3 resolutions at 1e6 s is then one step: a 1 nV ramp
// passes; cell 8's 62 mV, whose step is rejected, is refused for the clock; and retimed near zero, where
// the clock resolves it, the same ramp runs (the refusal's remedy, followed).
test('a ramp of a few clock resolutions is no undeclared jump: taken whole, refused for the clock, or run after retime', () => {
  const { dV, dev, rest } = cell8(), from = { ...rest.state, time: late }, e = late + 4096 * res, to = e + 4096 * res;
  const ramp = (amp, t = e) => ({ V: { right: { t: [t, t + 3 * res], values: [0, amp] } } });
  const small = dev.advance({ from, to, ...ramp(1e-9), rtol: 1e-6 });
  assert.ok(small.ok, small.reason);
  assert.equal(small.terminals.right.V, 1e-9);
  const big = dev.advance({ from, to, ...ramp(dV), rtol: 1e-6 });
  assert.equal(big.ok, false);
  assert.doesNotMatch(big.reason, /without saying so by side/);
  assert.match(big.reason, /3\.00 of the clock's resolution there.*can't be shortened/);
  const near = retime(rest, 0), shift = -late;
  const moved = ran(dev.advance({ from: near, to: to + shift, ...ramp(dV, e + shift), rtol: 1e-6 }), 'the same ramp, retimed near zero');
  assert.equal(moved.terminals.right.V, dV);
});

// F3. The clock-span refusal said "use a local clock near zero for the state", and following it led to two
// more refusals: { ...state, time: 0 } is "the previous sample time does not match the transient history",
// and with its history dropped, "step size underflows at t=0: a terminal current overflows"; with
// history.previous.time and history.milne.oldest.time shifted by hand it ran, 3.5e-11 RT off a run on a
// clock from zero. retime(state, t) is that shift, and the refusal names it.
test('retime: the refusal\'s remedy, followed, continues a late transient as a clock from zero does', () => {
  const { dV, dev, rest } = cell8(), V = { right: dV }, rtol = 1e-8, scale = rtol + 1e-7, by = 1e-12;
  const lateRun = ran(dev.advance({ from: { ...rest.state, time: 100 }, to: 100 + 4096 * 2 ** -46, V, rtol }), 'the late transient');
  const refused = dev.advance({ from: lateRun, by, V, rtol });
  assert.equal(refused.ok, false);
  assert.match(refused.reason, /0\.524% duration error.*the cutoff guards a duration.*retime\(r, 0\)/);
  const moved = retime(lateRun, 0);
  assert.equal(moved.time, 0);
  const h = lateRun.state.history;
  assert.equal(moved.history.step, h.step);
  assert.equal(moved.history.previous.time, -h.step);
  assert.equal(moved.history.milne.oldest.time, -h.step - h.milne.step);
  const r = ran(dev.advance({ from: moved, by, V, rtol }), 'retimed, by 1e-12');
  // (the reference: the same two legs on a clock that started at zero, at rtol 1e-10)
  const near = ran(dev.advance({ from: rest, to: lateRun.state.time - 100, V, rtol: 1e-10 }), 'the reference\'s first leg');
  const ref = ran(dev.advance({ from: near, by, V, rtol: 1e-10 }), 'the reference');
  assert.ok(largest(r.state, ref.state) < 0.1 * scale, `off the reference ${largest(r.state, ref.state) / scale}× the promise`);
  // (a duration both clocks represent, 2⁻⁴⁰ s: the continuation on the late clock and on the retimed one
  // take the same steps, to the bit)
  const straight = ran(dev.advance({ from: lateRun, by: 2 ** -40, V, rtol }), 'on the late clock');
  const via = ran(dev.advance({ from: moved, by: 2 ** -40, V, rtol }), 'on the retimed clock');
  assert.equal(largest(straight.state, via.state), 0);
  assert.equal(via.diagnostics.factorizations, straight.diagnostics.factorizations);
  // (and back: the state retimed onto the late clock is the late clock's own, its history's times too)
  const back = retime(via.state, straight.state.time);
  assert.equal(back.history.previous.time, straight.state.history.previous.time);
});

// retime's edges: a jump's impulse moves with the state; a history whose step the new clock can't
// represent, and wrong arguments, throw.
test('retime: impulses move with the state; an unrepresentable history and wrong arguments throw', () => {
  const { dV, dev, rest } = cell8();
  const jumped = ran(dev.advance({ from: { ...rest.state, time: 3 }, by: 0, V: { right: dV } }), 'a jump of no duration');
  assert.equal(jumped.impulses[0].time, 3);
  const moved = retime(jumped.state, 0.5);
  assert.equal(moved.impulses[0].time, 0.5);
  assert.deepEqual(moved.history, { gaussFirst: true });
  ran(dev.advance({ from: moved, by: 1e-11, V: { right: dV } }), 'on from the retimed jump');
  // (a step of femtoseconds near zero, moved to 1e6 s, where the clock resolves 1.2e-10 s)
  const fast = ran(dev.advance({ from: rest, by: 1e-14, V: { right: dV } }), 'a femtosecond transient');
  assert.ok(fast.state.history.step < res);
  assert.throws(() => retime(fast, late), (e) => e instanceof CallError && /under the clock's resolution at t=1000000 s/.test(e.message));
  assert.throws(() => retime(fast), CallError);
  assert.throws(() => retime(fast, NaN), CallError);
  assert.throws(() => retime({}, 0), CallError);
  const failed = dev.advance({ from: { ...rest.state, time: late }, by: 1e-11 });
  assert.throws(() => retime(failed, 0), { name: 'ResultError' });
  // (a steady state, which carries no time, takes the new one)
  assert.equal(retime(rest, 7).time, 7);
});
