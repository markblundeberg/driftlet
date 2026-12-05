// A trace inside one advance call (the Stage 3 draft's §6.1): options.record, { every: Δt } or
// { at: [t, …] }, lands on each time, without restarting the step control (no breakpoint: the history
// and the step carry on), and reports each terminal's V, current and passed charge there, and each
// jump's impulse. Recording by chunks, one call a landing, restarted the step every time: the
// draft's Fe CV took 40,598 steps for a point a millivolt, against 1,145 for the sweep unrecorded.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance, stepWatch } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import { FARADAY as F } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';
import { cvCell, sweep, c, D, VT, Ehalf } from './cv-fixtures.js';

test('the Fe³⁺/Fe²⁺ CV recorded every millivolt in one call: about the unrecorded call\'s steps, each time landed on, its peak the chunked run\'s and Randles–Ševčík\'s', () => {
  const nu = 0.1, every = 1e-3 / nu, m = compile(cvCell()), sw = sweep(nu), start = solve(m, null, { V: { left: sw.from } });
  assert.ok(start.ok, start.reason);
  const plain = advance(m, start.state, sw.drive, { t1: sw.period, breakpoints: sw.breakpoints });
  const cv = advance(m, start.state, sw.drive, { t1: sw.period, breakpoints: sw.breakpoints, record: { every } });
  assert.ok(plain.ok && cv.ok, `${plain.reason} ${cv.reason}`);
  // the steps: 973 unrecorded under Milne's estimate once the O(h²) current check dropped κ (was 2,869
  // when κ = √rtol tightened the current check to rtol^(3/4); 1,930 before the Milne review's fixes;
  // step doubling took 1,167, one solve a step against three); recorded, at least one a landing (1,200)
  // and under twice the unrecorded call (1,368; one call a landing took 40,598)
  const [n0, n1] = [plain.diagnostics.accepted, cv.diagnostics.accepted];
  assert.ok(n0 > 700 && n0 < 1500, `unrecorded: ${n0} steps`);
  assert.ok(n1 >= 1200 && n1 < 2 * n0, `recorded: ${n1} steps against ${n0} unrecorded`);
  assert.ok(cv.diagnostics.rejected < 3 * plain.diagnostics.rejected + 10, `rejected: ${cv.diagnostics.rejected} against ${plain.diagnostics.rejected}`);
  // each time landed on: k·Δt exactly, but the turn and the end, which fall a bit from their
  // breakpoints (12.000000000000002 / 2) and are reported at them
  // (row 0 the call's start, t0 = 0, then 1,200 landings)
  const tr = cv.trace;
  assert.equal(tr.t.length, 1201);
  tr.t.forEach((t, k) => assert.ok(t === k * every || sw.breakpoints.includes(t), `${k}: ${t}`));
  tr.t.forEach((t, k) => assert.ok(Math.abs(tr.terminals.left.V[k] - sw.E(t)) < 1e-15, `the drive at ${t}: ${tr.terminals.left.V[k]} against ${sw.E(t)}`));
  // the wave: the chunked run's (the draft's cv-zc0.out: 22.660 A/m² at E½ + 28.76 mV, peaks 58.00 mV
  // apart), and Randles–Ševčík's 22.780 within 0.6% (Nicholson and Shain: E½ + 28.5 mV, 57.7 apart)
  const I = tr.terminals.left.current, E = tr.terminals.left.V.map((v, k) => v - tr.terminals.right.V[k]);
  const ka = I.indexOf(Math.max(...I)), kc = I.indexOf(Math.min(...I)), rs = 0.4463 * F * c * Math.sqrt((nu * D['Fe2+']) / VT);
  assert.ok(Math.abs(I[ka] / 22.660 - 1) < 5e-4, `peak ${I[ka]} A/m² against the chunked run's 22.660`);
  assert.ok(Math.abs(I[ka] / rs - 1) < 6e-3, `peak ${I[ka]} against Randles–Ševčík ${rs}`);
  assert.ok(Math.abs((E[ka] - Ehalf) * 1e3 - 28.76) < 0.5 && Math.abs((E[ka] - E[kc]) * 1e3 - 58.0) < 1, `at E½ + ${(E[ka] - Ehalf) * 1e3} mV, ${(E[ka] - E[kc]) * 1e3} mV apart`);
  // each landed current is the state's reading, refreshed there with its carried error (two
  // factorizations a landing), the last the end state's own
  assert.equal(cv.diagnostics.landingReadings, 1200);
  assert.ok(tr.terminals.left.currentError.length === 1201 && tr.terminals.left.currentError.every(Number.isFinite), 'currentError at the start and each landing');
  assert.ok(Math.abs(I.at(-1) - cv.state.terminals.left.current) <= 1e-12 * Math.abs(cv.state.terminals.left.current), `${I.at(-1)} against the state's ${cv.state.terminals.left.current}`);
  // and the call's end is the unrecorded call's, to its rtol
  const end = (r) => solution(m, r.state).terminals.left.current;
  assert.ok(Math.abs(end(cv) - end(plain)) < 1e-3 * Math.max(...I), `at the end: ${end(cv)} against ${end(plain)} A/m²`);
});

test('passed: the charge each terminal has passed since the call began, a jump\'s impulse whole; the blocking salt cell against its plates\' charge', () => {
  // between two blocking Stern plates nothing passes but displacement: what a terminal passed is its
  // plate's change of charge (a state function, solution().terminals[t].charge)
  const m = compile(fx.salt({ V: 0, grid: { hmin: 5e-10, hmax: 2e-8, ratio: 1.1 } })), rest = solve(m, null), q0 = solution(m, rest.state).terminals;
  assert.ok(rest.ok, rest.reason);
  for (const [what, drive, breakpoints] of [
    ['a 0.1 V step at the start', { V: { right: 0.1 } }, undefined],
    ['a 10 µs ramp to 0.1 V', (t) => ({ V: { right: 0.1 * Math.min(1, t / 1e-5) } }), [1e-5]],
  ]) {
    const r = advance(m, rest.state, drive, { t1: 1e-4, breakpoints, record: { every: 1e-6 } });
    assert.ok(r.ok, `${what}: ${r.reason}`);
    const q = solution(m, r.state).terminals, tr = r.trace;
    for (const side of ['left', 'right']) {
      const passed = tr.terminals[side].passed.at(-1), dq = q[side].charge - q0[side].charge;
      assert.ok(Math.abs(passed - dq) < 1e-10 * Math.abs(dq), `${what}, ${side}: passed ${passed} against the plate's ${dq} C/m²`);
    }
    // a step at the start is a jump: its impulse is in the trace and in passed from the first point
    if (!breakpoints) {
      assert.equal(tr.impulses.length, 1);
      const J = tr.impulses[0].terminals.right.charge;
      // (the layers then charge through the bulk, 10× the impulse by the first point at 1 µs; without
      // the impulse, passed would miss the plate's change by more than the check above allows)
      const dq = q.right.charge - q0.right.charge;
      assert.ok(Math.abs(tr.terminals.right.passed.at(-1) - J - dq) > 2e-3 * Math.abs(dq), `the impulse ${J} is seen against ${dq}`);
      // (row 0, t0⁺: the impulse whole and nothing else; the first landing past it)
      assert.ok(J > 0 && tr.terminals.right.passed[0] === J && tr.terminals.right.passed[1] > J, `impulse ${J}, passed at t0⁺ ${tr.terminals.right.passed[0]}, at 1 µs ${tr.terminals.right.passed[1]}`);
      assert.equal(tr.t[0], 0);
      assert.equal(tr.terminals.right.V[0], 0.1, 'row 0 at the new drive');
    } else assert.equal(tr.impulses.length, 0);
    assert.equal(tr.t.length, 101);
    assert.equal(tr.t.at(-1), 1e-4);
  }
});

test('record: at a list of times, with fixed steps (each landing off the grid one step more, the grid kept), and what it refuses', () => {
  const m = compile(fx.diode({ Va: 0 })), s = solve(m, null), drive = { V: { right: 0.3 } };
  const at = [3.3e-10, 1e-9, 7.77e-10];
  const r = advance(m, s.state, drive, { t1: 1e-9, record: { at } });
  assert.ok(r.ok, r.reason);
  assert.deepEqual(r.trace.t, [0, 3.3e-10, 7.77e-10, 1e-9], 'the start, then each sorted, each landed on');
  assert.ok(r.trace.terminals.right.V.every((v) => v === 0.3), 'the right terminal held at its drive');
  // fixed steps of 1e-7 on the salt cell stepped 10 mV: ten, and one more for each of the two landings
  // off the grid, the grid's points all still landed on (its 1e-6 among them)
  const sm = compile(fx.salt({ V: 0 })), rest = solve(sm, null), small = { V: { right: 0.01 } }, at2 = [3.3e-7, 1e-6, 7.77e-7];
  const f = advance(sm, rest.state, small, { t1: 1e-6, step: 1e-7, record: { at: at2 } }), g = advance(sm, rest.state, small, { t1: 1e-6, step: 1e-7 });
  assert.ok(f.ok && g.ok, `${f.reason} ${g.reason}`);
  assert.deepEqual([g.diagnostics.accepted, f.diagnostics.accepted], [10, 12]);
  assert.deepEqual(f.trace.t, [0, 3.3e-7, 7.77e-7, 1e-6]);
  assert.equal(f.state.time, 1e-6);
  // refused by name, before any step
  for (const [record, pattern] of [
    [{ every: 0 }, /^record\.every must be a positive spacing in s, got 0/],
    [{ at: [NaN] }, /^record\.at: each time is a finite number \(s, on the state's clock\), got NaN/],
    [{ every: 1e-10, at: [1e-10] }, /^record takes one of every .* or at .*, got "every", "at"/],
    [{ times: [1e-10] }, /got "times"/],
    [[1e-10], /^record must be \{ every: Δt \} or \{ at: \[t, …\] \}/],
  ]) {
    const x = advance(m, s.state, drive, { t1: 1e-9, record });
    assert.ok(!x.ok && pattern.test(x.reason), `${JSON.stringify(record)}: ${x.reason}`);
  }
  // no record, no trace
  assert.equal(g.trace, undefined);
});

test('record times outside a call\'s span are skipped, not refused: a frame loop passes one grid every frame, and a point at the clock\'s rounding of an end is that end', () => {
  // (refused before, and the facade's refusal read "advance failed, so it has no trace"; migration.md tells
  // pages to keep one grid across frames, and steps.html's 1e-5·1e5^(40/200) = 1.0000000000000003e-4
  // against to: 1e-4 failed its frame: demo-f7's finding 6)
  const m = compile(fx.salt({ V: 0 })), rest = solve(m, null), drive = { V: { right: 0.01 } };
  const one = advance(m, rest.state, drive, { t1: 1e-9, record: { at: [-1, 0, 5e-10, 2e-9, 1e-9, 3e-10] } });
  assert.ok(one.ok, one.reason);
  assert.deepEqual(one.trace.t, [0, 3e-10, 5e-10, 1e-9], 'the start, the times in (0, 1e-9], sorted; −1, 0 and 2e-9 skipped');
  // a frame loop on one log grid, each frame given all of it, its ends off the grid but for rounding
  const grid = Array.from({ length: 201 }, (_, k) => 1e-5 * 1e5 ** (k / 200)), ends = [1e-4, 1.5e-4, 1e-3];
  let from = { ...rest.state, time: 1e-5 };
  const rows = [];
  for (const to of ends) {
    const r = advance(m, from, drive, { t1: to, record: { at: grid } });
    assert.ok(r.ok, `to ${to}: ${r.reason}`);
    rows.push(...r.trace.t.slice(1));
    // (no landing within the clock's rounding of the frame's start: 1.0000000000000003e-4 in the second
    // frame, which would be a step of 2 ulps)
    assert.ok(r.trace.t.slice(1).every((t) => t - from.time > 4 * Number.EPSILON * from.time), `to ${to}: ${r.trace.t.slice(0, 3)}`);
    from = r.state;
  }
  // every grid point in (1e-5, 1e-3] once, at itself or at the frame's end it rounds to, and each end
  const want = [...new Set([...grid.filter((t) => t > 1e-5 && t <= 1e-3).map((t) => ends.find((e) => Math.abs(t - e) <= 4 * Number.EPSILON * e) ?? t), ...ends])].sort((a, b) => a - b);
  assert.deepEqual(rows, want);
  assert.ok(rows.includes(1e-4) && !rows.includes(grid[40]), `${grid[40]} lands on the frame's end, 1e-4`);
});

test('fixed steps recorded on their own grid from clocks that aren\'t 0, and past a breakpoint: each the unrecorded call\'s steps, every point landed', () => {
  // (a record time t0 + k·h is the grid point to rounding, not to the bit: read as off the grid it
  // held the step index, and 56 of the groundwork review's 65 clocks refused "step size underflows")
  const m = compile(fx.salt({ V: 0 })), rest = solve(m, null), drive = { V: { right: 0.01 } };
  let n = 0;
  for (const t0 of [0.1, 0.3, 0.7, 1, 1.7, 12.5, 600, 1e-3, 2.5e-6]) for (const step of [0.1, 1e-3, 1e-6, 3e-7]) {
    const s = { ...rest.state, time: t0 }, t1 = t0 + 10 * step;
    const plain = advance(m, s, drive, { t1, step }), r = advance(m, s, drive, { t1, step, record: { every: step } });
    assert.ok(plain.ok && r.ok, `t0 ${t0}, step ${step}: ${plain.reason ?? ''} ${r.reason ?? ''}`);
    assert.deepEqual([r.diagnostics.accepted, r.diagnostics.be, r.trace.t.length, r.trace.t[0]], [10, plain.diagnostics.be, 11, t0], `t0 ${t0}, step ${step}`);
    const a = r.state.terminals.right.current, b = plain.state.terminals.right.current;
    assert.ok(Math.abs(a - b) <= 1e-9 * Math.max(...r.trace.terminals.right.current.map(Math.abs)), `t0 ${t0}, step ${step}: ${a} against ${b}`); // (at the end of a long step the current is noise, 1e-16)
    n++;
  }
  assert.equal(n, 36);
  // past a breakpoint the grid starts again at it (a triangle's kink, record every step from 0)
  const tri = (t) => 0.1 * (t <= 1e-3 ? t / 1e-3 : 2 - t / 1e-3);
  const k = advance(m, rest.state, (t) => ({ V: { right: tri(t) } }), { t1: 1.5e-3, breakpoints: [1e-3], step: 1e-4, record: { every: 1e-4 } });
  assert.ok(k.ok, k.reason);
  assert.deepEqual([k.diagnostics.accepted, k.trace.t.length], [15, 16]);
});

test('passed under BE and at a BDF2 run\'s first step is the charge the step\'s formula implies: the blocking cell\'s plates to 1e-12, fixed steps on a ramp from rest and a held step', () => {
  // (the trapezoid of step-end currents before: −10.3% (BE) and −9.7% (BDF2) on a ramp in 5 steps,
  // +10.2% on a held step under BE at 1 µs: the groundwork review's finding 4)
  const m = compile(fx.salt({ V: 0, grid: { hmin: 5e-10, hmax: 2e-8, ratio: 1.1 } })), rest = solve(m, null), q0 = solution(m, rest.state).terminals.right.charge;
  for (const method of ['be', 'bdf2']) {
    for (const [what, drive, opts] of [
      ['a ramp to 0.1 V over 1 ms, 5 steps', (t) => ({ V: { right: 0.1 * Math.min(1, t / 1e-3) } }), { t1: 5e-4, step: 1e-4, breakpoints: [1e-3] }],
      ['a held 0.1 V step, steps of 1 µs', { V: { right: 0.1 } }, { t1: 1e-5, step: 1e-6 }],
    ]) {
      const r = advance(m, rest.state, drive, { ...opts, method, record: { every: opts.step } });
      assert.ok(r.ok, `${method}, ${what}: ${r.reason}`);
      const dq = solution(m, r.state).terminals.right.charge - q0, passed = r.trace.terminals.right.passed.at(-1);
      assert.ok(Math.abs(passed / dq - 1) < 1e-12, `${method}, ${what}: passed ${passed} against the plate's ${dq}`);
    }
  }
});

test('the trace\'s end: a point at t1 whatever the spacing, the call\'s total passed, and a refused call\'s trace to where it stopped', () => {
  // (the review's every P/4 to 3.4 P: the last point at 3.25 P was read as the call's total, 13% off)
  const m = compile(fx.salt({ V: 0, grid: { hmin: 5e-10, hmax: 2e-8, ratio: 1.1 } })), rest = solve(m, null), q0 = solution(m, rest.state).terminals.right.charge;
  const P = 2e-5, drive = (t) => ({ V: { right: 0.1 * Math.min(1, t / P) } });
  const r = advance(m, rest.state, drive, { t1: 3.4 * P, breakpoints: [P], record: { every: P / 4 } });
  assert.ok(r.ok, r.reason);
  assert.equal(r.trace.t.at(-1), 3.4 * P);
  assert.equal(r.trace.t.at(-2), 3.25 * P);
  const dq = solution(m, r.state).terminals.right.charge - q0;
  assert.equal(r.trace.total.right, r.trace.terminals.right.passed.at(-1));
  assert.ok(Math.abs(r.trace.total.right / dq - 1) < 1e-10, `total ${r.trace.total.right} against the plate's ${dq}`);
  // a call refused partway returns what it recorded before
  // (150 attempts: Milne's estimate reaches the fourth landing in them, step doubling the 49th)
  const cut = advance(m, rest.state, drive, { t1: 3.4 * P, breakpoints: [P], record: { every: P / 40 }, maxAttempts: 150 });
  assert.ok(!cut.ok && /step budget exhausted/.test(cut.reason), cut.reason);
  assert.ok(cut.trace && cut.trace.t.length > 1 && cut.trace.t[0] === 0 && cut.trace.t.at(-1) < 3.4 * P, JSON.stringify(cut.trace?.t));
  assert.equal(cut.trace.terminals.right.passed.length, cut.trace.t.length);
  assert.ok(Number.isFinite(cut.trace.total.right) && cut.trace.total.right >= cut.trace.terminals.right.passed.at(-1));
  // record.at gets t1 too
  assert.deepEqual(advance(m, rest.state, drive, { t1: 2 * P, breakpoints: [P], record: { at: [P / 2] } }).trace.t, [0, P / 2, 2 * P]);
});

test('a landing on a breakpoint cuts no step, and leaves the steps the unrecorded call\'s to the bit: its reading is on a reader of its own', () => {
  // A resistor with a capacitive contact under a sine (advance.test.js's), where λ, the Ramo weight the
  // steps read for Milne's charge floor, moves between refreshes (4.8e-6 of itself). Read on the steps' own
  // reader, each landing refreshed it, and the steps after the first landing differed from the unrecorded
  // call's (at rtol 1e-3, from 2.19e-11 s on; 1e-5, from 2.0035e-11 s): 2.0/speed-build
  const def = fx.resistor({ V: 0 });
  def.grid = { minCells: 9 }; def.contacts.left.phi = { type: 'capacitive', C: 0.02 }; def.contacts.left.zeroCharge = 0.2;
  const m = compile(def), volts = (left, right) => ({ V: { left, right } });
  const s0 = advance(m, null, volts(0, 0), { t1: 0 });
  assert.ok(s0.ok, s0.reason);
  const drive = (t) => volts(0.002 * Math.sin(t / 1e-11), 0), breakpoints = [2e-11, 4e-11, 6e-11, 8e-11];
  const watch = (f) => { stepWatch.ends = []; try { return [f(), stepWatch.ends]; } finally { stepWatch.ends = null; } };
  for (const rtol of [1e-3, 1e-5]) {
    const opts = { t1: 1e-10, rtol, breakpoints };
    const [a, ea] = watch(() => advance(m, s0.state, drive, opts)), [b, eb] = watch(() => advance(m, s0.state, drive, { ...opts, record: { at: breakpoints } }));
    assert.ok(a.ok && b.ok, `${a.reason} ${b.reason}`);
    assert.equal(b.diagnostics.landingReadings, breakpoints.length + 1, 'each breakpoint and the end read');
    assert.deepEqual(eb, ea, `rtol ${rtol}: the steps`);
    assert.ok(a.state.u.every((x, k) => Object.is(x, b.state.u[k])), `rtol ${rtol}: the state`);
  }
});
