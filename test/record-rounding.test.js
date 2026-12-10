// A record time within the clock's rounding of a landing is that landing: of the call's end, on either
// side, the end's row; of its start, row 0 (skipped); of an earlier record time, that time's row. The
// rounding is one rule, 64ε·|t| but never past 1e-9 of the call's span (recordTimes in src/advance.js), the
// window an interior breakpoint already snaps record times in. A page that computes its frame's `to` and its
// record grid by different arithmetic (to = s.time + by against k·Δt) parts them by ulps, and a near-duplicate
// row there is a dt of 6e-17 s to anyone who differences the trace.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { advance } from '../src/advance.js';
import { compile as compileDevice } from '../src/index.js';
import { aqueous } from '../src/kit.js';
import * as fx from './slice-fixtures.js';

// t moved by n ulps (n < 0 toward −∞), positive t
const ulps = (t, n) => {
  const b = new DataView(new ArrayBuffer(8));
  b.setFloat64(0, t);
  b.setBigUint64(0, b.getBigUint64(0) + BigInt(n));
  return b.getFloat64(0);
};

const m = compile(fx.salt({ V: 0 })), rest = solve(m, null), drive = { V: { right: 0.01 } };
const at = (t) => ({ ...rest.state, time: t });
// (the blocking salt cell through the facade, stepped 10 mV at its right plate)
const blocking = () => compileDevice({
  T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 78.4 })],
  regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1 } }],
  contacts: { left: { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 }, right: { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 } },
  grid: { hmin: 1e-9, hmax: 2e-8 },
});

test('a record time an ulp (or a few tens) before the end is the end, as one after it is: one row, on both promise settings', () => {
  // (round 21's case: to 0.36, times [0.35999999999999993] gave rows [0, 0.35999999999999993, 0.36])
  const t0 = 0.3, t1 = 0.36;
  for (const promise of [true, false]) {
    for (const n of [-1, 1, -2, 3, -30, 30]) {
      const r = advance(m, at(t0), drive, { t1, promise, record: { at: [ulps(t1, n)] } });
      assert.ok(r.ok, r.reason);
      assert.deepEqual(r.trace.t, [t0, t1], `promise ${promise}, ${n} ulps from the end`);
      assert.equal(r.trace.terminals.right.current.length, 2);
    }
    // and a time well inside the call, a microsecond before the end, keeps its own row
    const inside = t1 - 1e-6, r = advance(m, at(t0), drive, { t1, promise, record: { at: [inside] } });
    assert.ok(r.ok, r.reason);
    assert.deepEqual(r.trace.t, [t0, inside, t1], `promise ${promise}`);
  }
});

test('a record time within rounding of the start is row 0, and of an earlier record time that time: no row an ulp from another', () => {
  const t0 = 0.36, t1 = 0.4;
  for (const promise of [true, false]) {
    for (const n of [1, 2, 30]) {
      const r = advance(m, at(t0), drive, { t1, promise, record: { at: [ulps(t0, n), 0.38] } });
      assert.ok(r.ok, r.reason);
      assert.deepEqual(r.trace.t, [t0, 0.38, t1], `promise ${promise}, ${n} ulps after the start`);
    }
    for (const n of [-1, 1, 30]) {
      const r = advance(m, at(t0), drive, { t1, promise, record: { at: [0.38, ulps(0.38, n)] } });
      assert.ok(r.ok, r.reason);
      assert.deepEqual(r.trace.t, [t0, Math.min(0.38, ulps(0.38, n)), t1], `promise ${promise}, 0.38 and ${n} ulps from it`);
      assert.equal(r.trace.terminals.right.current.length, 3);
    }
  }
});

test('late on the clock, where a short call\'s steps are ulps, the window shrinks to 1e-9 of the span: each time its own row', () => {
  // (at t = 1e6 s an ulp is 1.2e-10 s, a step the device resolves; 64ε·|t| would be 120 of them)
  const t0 = 1e6, t1 = ulps(t0, 4000), times = [ulps(t0, 3), ulps(t0, 2000), ulps(t1, -3)];
  for (const promise of [true, false]) {
    const r = advance(m, at(t0), drive, { t1, promise, record: { at: times } });
    assert.ok(r.ok, r.reason);
    assert.deepEqual(r.trace.t, [t0, ...times, t1], `promise ${promise}`);
  }
});

test('a frame loop by a fixed duration on one grid k·Δt: each frame\'s rows its start and its end, never a row ulps from either', () => {
  // (the canonical loop: to = s.time + by, its clock summed frame by frame, against the grid's one
  // multiplication; 200 frames part them by up to 35 ulps, before the end and after it; a summed clock
  // leaves 64ε·|t| after 600 to 1,200 frames, drift past any rounding)
  const dev = blocking();
  const dt = 0.06 / 200, grid = Array.from({ length: 200 }, (_, k) => (k + 1) * dt);
  let s, before = 0, after = 0;
  for (const promise of [true, false]) {
    s = dev.solve();
    for (let k = 0; k < 200; k++) {
      const r = dev.advance({ from: s, by: dt, V: { right: 0.01 }, record: { times: grid }, promise });
      assert.ok(r.ok, r.reason);
      if (grid[k] < r.time) before++; else if (grid[k] > r.time) after++;
      assert.deepEqual(r.trace.t, [s.time, r.time], `promise ${promise}, frame ${k}: grid ${grid[k]}, to ${r.time}`);
      s = r;
    }
  }
  // (the grid and the clock did part, on both sides of the end)
  assert.ok(before > 10 && after > 10, `grid before the end ${before}, after ${after}`);
});

test('the facade: to computed one way, times another, and to reached by by', () => {
  const dev = blocking();
  const s0 = dev.solve();
  const s = dev.advance({ from: s0, to: 0.1 + 0.2, V: { right: 0.01 } });
  assert.ok(s.ok, s.reason);
  assert.equal(s.time, 0.30000000000000004);
  // 0.30000000000000004 + 0.06 is 0.36000000000000004, an ulp past the grid's 0.36
  const by = 0.06, grid = [0.3 + 0.03, 0.36];
  assert.equal(ulps(s.time + by, -1), grid[1]);
  for (const promise of [true, false]) {
    const r = dev.advance({ from: s, by, V: { right: 0.01 }, record: { times: grid }, promise });
    assert.ok(r.ok, r.reason);
    assert.deepEqual(r.trace.t, [s.time, grid[0], s.time + by], `promise ${promise}`);
  }
});
