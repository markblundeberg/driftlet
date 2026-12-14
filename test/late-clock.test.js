// The same run wherever its clock stands: a page open for minutes plays a fast device at t = 100 s, where two times closer
// than 1.4e-14 s are one number. Each run here is held against the very same doubles moved to zero (T + x − T, exact), so what
// is left between them is what the clock did to the steps: their number, and the currents read.
// Steps are taken on the segment's own clock; a waveform is read on it between its knots; and a frame that stops between two
// of the clock's ticks hands the next one that clock (state.clock), so a chain of frames is the one call.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, retime } from '../src/index.js';
import { semiconductor, ohmic } from '../src/kit.js';

const diode = () => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 0.166 }, { name: 'p', material: 'Si', length: 1e-6, acceptors: 0.0166 }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }], grid: { hmin: 5e-9, hmax: 1e-7 } });
const counter = (t) => t.mock.method(performance, 'now', ((reads) => () => reads++)(0));
const current = (r) => r.terminals.right.current, steps = (r) => r.diagnostics.accepted + r.diagnostics.rejected;
// a run of calls from rest: each { to | by, … } in s from T, knots likewise, moved by −T + at (at = 0: the late doubles at zero)
function run(dev, rest, T, at, calls) {
  const moved = (x) => T + x - (T - at), out = { I: [], steps: 0, calls: 0, r: null };
  let s = retime(rest, at);
  for (const { to, wave, slices = false, ...rest } of calls) {
    for (;;) {
      const r = dev.advance({ from: s, to: moved(to), ...(wave && { V: { right: { ...wave, t: wave.t.map(moved) } } }), ...(slices && { budgetMs: slices }), ...rest });
      assert.ok(r.ok, `from ${at} s, call ${out.calls + 1}: ${r.detail}`);
      out.steps += steps(r); out.calls++; s = out.r = r;
      if (r.done || !slices) break;
    }
    out.I.push(current(s));
  }
  return out;
}
function same(dev, rest, T, calls, what, within = 1e-5) {
  const zero = run(dev, rest, T, 0, calls), late = run(dev, rest, T, T, calls), most = zero.I.reduce((m, x) => Math.max(m, Math.abs(x)), 0);
  late.I.forEach((x, k) => assert.ok(Math.abs(x - zero.I[k]) <= within * Math.max(Math.abs(zero.I[k]), 1e-3 * most), `${what}, from ${T} s, reading ${k + 1}: ${x} for ${zero.I[k]} A/m²`));
  assert.ok(Math.abs(late.steps / zero.steps - 1) < 0.03, `${what}, from ${T} s: ${late.steps} steps for ${zero.steps}`);
  return { zero, late };
}

const tau = 2e-11, triangle = { t: [0, 0.7 * tau, 2.1 * tau, 2.9 * tau], values: [0, 0.3, 0, 0] };
for (const promise of [true, false]) {
  const named = promise ? 'promised' : 'promise: false';
  test(`a fast device's triangle wave and its square one, in frames and in slices, at any clock (${named})`, (t) => {
    counter(t);
    const dev = diode(), rest = dev.solve();
    for (const T of [1, 1e4]) same(dev, rest, T, [1, 2, 3].map((k) => ({ to: k * tau, wave: triangle, promise })), 'frames of a triangle');
    same(dev, rest, 100, [{ to: 2.5 * tau, wave: triangle, promise, slices: 9 }], 'a triangle in slices');
    const square = { t: [0, 0.4 * tau, 0.4 * tau, tau, tau, 2 * tau], values: [0, 0, 0.3, 0.3, 0, 0] };
    const { late } = same(dev, rest, 1e4, [{ to: 1.3 * tau, wave: square, promise, slices: 9 }], 'a square wave in slices');
    assert.ok(late.calls > 5, `${late.calls} slices`);
  });

  test(`a jump in slices of a step, a rest and another jump, at any clock (${named})`, (t) => {
    counter(t);
    const dev = diode(), rest = dev.solve(), on = { V: { right: 0.3 }, promise }, off = { V: { right: 0 }, promise };
    for (const T of [100, 1e4]) same(dev, rest, T, [{ to: tau, ...on, slices: 5 }, { to: 1e3 * tau, ...off }, { to: 1001 * tau, ...on, slices: 5 }], 'jump, rest, jump');
    // (at 1e6 s the clock's grain is six of these frames: the run is a call to the next tick but one)
    same(dev, rest, 1e6, [{ to: 2 * 2 ** -33, ...on, slices: 2 }], 'a jump at 1e6 s');
  });
}

test('a run stopped between two of the clock\'s ticks goes on as one call, its state cloned, saved as numbers, or moved to another clock', (t) => {
  counter(t);
  const dev = diode(), rest = dev.solve(), T = 100, to = T + 3 * tau, V = { right: { t: [T, T + 4 * tau], values: [0, 0.3] } };
  const whole = dev.advance({ from: retime(rest, T), to, V });
  assert.ok(whole.ok && !('clock' in whole.state), 'a call that ends where it was asked to needs no clock of its own');
  const part = dev.advance({ from: retime(rest, T), to, V, budgetMs: 40 });
  assert.ok(part.ok && !part.done && part.state.clock, part.reason);
  assert.equal(part.state.clock.reads, part.time);
  assert.equal(part.state.clock.origin + part.state.clock.since, part.time);
  // (numbers alone: a page that saves itself)
  const saved = JSON.parse(JSON.stringify(part.state, (_, v) => (v instanceof Float64Array ? { f: [...v] } : v === -Infinity ? { inf: true } : v)), (_, v) => (v?.f ? Float64Array.from(v.f) : v?.inf ? -Infinity : v));
  for (const [what, from] of [['itself', part], ['cloned', structuredClone(part.state)], ['saved', saved]]) {
    const r = dev.advance({ from, to, V });
    assert.ok(r.ok, r.detail);
    assert.equal(steps(part) + steps(r), steps(whole), what);
    assert.ok(Math.abs(current(r) / current(whole) - 1) < 1e-9, `${what}: ${current(r)} for ${current(whole)}`);
  }
  // (handed on another wave, the same from here on and not before: it is read from here)
  const at = part.time - T, knot = T + at / 2, rise = (t) => (0.3 * (t - T)) / (V.right.t[1] - T), bent = { right: { t: [T, knot, V.right.t[1]], values: [rise(knot), rise(knot), 0.3] } };
  assert.ok(knot > T && knot < part.time);
  const other = dev.advance({ from: part, to, V: bent });
  assert.ok(other.ok && (other.impulses ?? []).length === 0, other.detail);
  assert.ok(Math.abs(current(other) / current(whole) - 1) < 1e-6, `${current(other)} for ${current(whole)}`);
  // (moved: the wave with it, and the state is where it was on the ramp, no jump of the part of a tick)
  // (a call that ends within what the old tick left out begins on the new clock's)
  let near = part;
  while (!(retime(near, 0).clock.since > 0)) { near = dev.advance({ from: near, to, V, budgetMs: 4 }); assert.ok(near.ok && !near.done, near.detail); }
  near = retime(near, 0);
  const short = dev.advance({ from: near, by: near.clock.since / 2, V: { right: 0.3 } });
  assert.ok(short.ok, short.detail);
  for (const t0 of [0, 3, 1e3]) {
    const d = t0 - part.time, r = dev.advance({ from: retime(part, t0), to: to + d, V: { right: { t: V.right.t.map((x) => x + d), values: V.right.values } } });
    assert.ok(r.ok, r.detail);
    // (at 1e3 s the wave's own knots are rounded ten times as far, so its ramp has moved under the state: a jump of that size)
    if (t0 > T) { assert.ok(Math.abs(current(r) / current(whole) - 1) < 1e-2, `moved to ${t0} s: ${current(r)} for ${current(whole)}`); continue; }
    assert.deepEqual(r.impulses ?? [], [], `moved to ${t0} s`);
    assert.ok(steps(part) + steps(r) <= steps(whole) + 2 && Math.abs(current(r) / current(whole) - 1) < 1e-4, `moved to ${t0} s: ${steps(part)} + ${steps(r)} steps for ${steps(whole)}, ${current(r)} for ${current(whole)}`);
  }
  // (and a drive that is another: a jump, to where the new one is at the run's own time)
  for (const promise of [true, false]) {
    const jumped = dev.advance({ from: part, to, V: { right: { t: [T, T + 4 * tau], values: [0.1, 0.35] } }, promise }), plain = dev.advance({ from: { ...retime(part, 0), clock: undefined }, to: to - part.time, V: { right: { t: [T - part.time, T + 4 * tau - part.time], values: [0.1, 0.35] } }, promise });
    assert.ok(jumped.ok && plain.ok, jumped.detail ?? plain.detail);
    assert.equal(jumped.impulses.length, 1);
    assert.ok(Math.abs(current(jumped) / current(plain) - 1) < 2e-3, `${current(jumped)} for ${current(plain)}`);
  }
  // (a state saved without one, 2.8.0's, begins on the tick its time reads; and so does one whose time was written by hand)
  const plainly = (from) => { const r = dev.advance({ from, by: tau, V: { right: 0.3 } }); assert.ok(r.ok, r.detail); assert.equal(r.time, from.time + tau); return r; };
  plainly({ ...part.state, clock: undefined });
  const later = { ...part.state, history: undefined, time: T + 1 };
  assert.equal(current(plainly(later)), current(plainly({ ...later, clock: undefined })));
});

test('a frame that stops within half a tick of a knot is past it or still before it, and a wave\'s knot is met once', (t) => {
  counter(t);
  // (a tick at 1e6 s is longer than the first two dozen steps after a jump: frames that stop among them read the knot's own time)
  const dev = diode(), rest = dev.solve(), T = 1e6, grain = 2 ** -33, V = { right: { t: [T, T + grain, T + grain, T + 4 * grain], values: [0, 0, 0.3, 0.3] } };
  for (const promise of [true, false]) {
    let r = retime(rest, T), taken = 0, be = 0, on = 0, impulses = 0;
    do {
      r = dev.advance({ from: r, to: T + 2 * grain, V, promise, budgetMs: 2 });
      assert.ok(r.ok, r.detail);
      impulses += (r.impulses ?? []).filter((p) => p.terminals.right.charge !== 0).length; taken += steps(r); be += r.diagnostics.be;
      if (!r.done && r.time === T + grain && r.terminals.right.V === 0.3) on++;
    } while (!r.done);
    const one = dev.advance({ from: retime(rest, T), to: T + 2 * grain, V, promise });
    assert.ok(on > 3, `${on} frames stopped on the knot's own time`);
    assert.equal(impulses, 1);
    assert.ok(Math.abs(taken / steps(one) - 1) < 0.05, `${taken} steps for ${steps(one)}`);
    assert.ok(be <= one.diagnostics.be + 2, `${be} steps begun afresh, ${one.diagnostics.be} in one call`);
    assert.ok(Math.abs(current(r) / current(one) - 1) < 1e-5, `${current(r)} for ${current(one)}`);
  }
});

test('a wave read in slices begins no slice with a jump of its own rounding: at a ramp\'s foot, or past a point it runs all but straight through', (t) => {
  counter(t);
  const dev = diode(), rest = dev.solve({ V: { right: 0.5 } }), T = 100;
  const slices = (wave, promise, to) => {
    let r = retime(rest, T), n = 0;
    do { r = dev.advance({ from: r, to: T + to, V: { right: wave }, promise, budgetMs: 4 }); assert.ok(r.ok, r.detail); assert.deepEqual(r.impulses ?? [], [], `slice ${n + 1}, ${r.terminals.right.V} V`); n++; } while (!r.done);
    assert.ok(n > 10, `${n} slices`);
  };
  for (const promise of [true, false]) slices({ t: [T, T + 2 * tau], values: [0.5, 0] }, promise, 2 * tau);
  // (under promise: false its corners alone are breakpoints: a point off the line by 4e-10 of the rise is none)
  const [a, b, c] = [T, T + tau, T + 2 * tau];
  slices({ t: [a, b, c], values: [0.5, (0.5 * (c - b)) / (c - a) + 1e-10, 0] }, false, 1.9 * tau);
});

test('a slice that begins where the clock still reads the corner behind it keeps its steps\' history (promise: false)', (t) => {
  counter(t);
  const dev = diode(), rest = dev.solve(), T = 1e6, tick = 2 ** -33, V = { right: { t: [T, T + tick, T + 4 * tick], values: [0, 0, 0.3] } };
  const one = dev.advance({ from: retime(rest, T), to: T + 2 * tick, V, promise: false });
  let r = retime(rest, T), be = 0, on = 0;
  do { r = dev.advance({ from: r, to: T + 2 * tick, V, promise: false, budgetMs: 2 }); assert.ok(r.ok, r.detail); be += r.diagnostics.be; if (r.state.clock && r.time === T + tick) on++; } while (!r.done);
  assert.ok(on > 3, `${on} slices stopped while the clock read the corner`);
  assert.ok(be <= one.diagnostics.be + 2, `${be} steps begun afresh, ${one.diagnostics.be} in one call`);
});

test('a drive changed where a long stretch was cut short steps as finely as at zero', (t) => {
  counter(t);
  // (from 0 s with no knot: the stretch's clock reads hours there, and the jump's steps are a millionth of its grain)
  const dev = diode(), rest = dev.solve(), V = { right: 0.3 };
  let cut = retime(rest, 0);
  do { cut = dev.advance({ from: cut, to: 1e6, V: { right: 0 }, budgetMs: 4 }); } while (cut.time < 1e4);
  assert.ok(!cut.done && cut.state.clock.origin === 0, `${cut.time} s`);
  const there = dev.advance({ from: cut, to: cut.time + 1e-9, V }), here = dev.advance({ from: retime(cut, 0), to: cut.time + 1e-9 - cut.time, V });
  assert.ok(there.ok && here.ok, there.detail ?? here.detail);
  assert.ok(Math.abs(steps(there) / steps(here) - 1) < 0.03, `${steps(there)} steps for ${steps(here)}`);
  assert.ok(Math.abs(current(there) / current(here) - 1) < 1e-5, `${current(there)} for ${current(here)}`);
});

test('a pulse of a few ticks is a pulse, not a knot rounded onto a frame\'s end: at its start, at its end, or where a frame is cut inside it', (t) => {
  counter(t);
  // (eleven ticks at 1e4 s, in a frame a million times as long: a knot that near a frame's end was that end, and both were)
  const dev = diode(), rest = dev.solve(), T = 1e4, long = 1e-4, pulse = (a) => ({ right: { t: [a, a, a + tau, a + tau, T + 1], values: [0, 0.3, 0.3, 0, 0] } });
  for (const a of [T, T + long - 1.5 * tau]) {
    const r = dev.advance({ from: retime(rest, T), to: T + long, V: pulse(a), promise: false, record: { every: long } });
    assert.ok(r.ok, r.detail);
    assert.equal(r.trace.impulses.length, 2, `a pulse ${a - T} s into the frame`);
  }
  let r = dev.advance({ from: retime(rest, T), to: T + tau, V: pulse(T), promise: false, budgetMs: 6 }), cut = 0;
  const off = T + tau;
  while (r.time < off) {
    assert.ok(r.ok && r.terminals.right.V === 0.3, r.detail ?? `${r.terminals.right.V} V at ${(r.time - T) / tau} of the pulse`);
    cut++;
    r = dev.advance({ from: r, to: T + long, V: pulse(T), promise: false, budgetMs: 6 });
  }
  assert.ok(cut > 3, `${cut} frames in the pulse`);
});

test('record times inside a step (promise: false) read it where they are, late on the clock, in one call and in slices', (t) => {
  counter(t);
  const dev = diode(), rest = dev.solve(), T = 1e4, V = { right: 0.3 }, grid = Array.from({ length: 60 }, (_, k) => T + (k + 1) * (tau / 2)), to = grid.at(-1);
  const rows = (at, sliced) => {
    const t = [], I = [];
    let r = retime(rest, at);
    do {
      r = dev.advance({ from: r, to: to - (T - at), V, promise: false, record: { times: grid.map((x) => x - (T - at)) }, ...(sliced && { budgetMs: 4 }) });
      assert.ok(r.ok, r.detail);
      // (a slice's trace begins and ends on the slice's own times besides)
      r.trace.t.forEach((x, k) => { const on = x + (T - at); if (grid.includes(on) && on > (t.at(-1) ?? T)) { t.push(on); I.push(r.trace.terminals.right.current[k]); } });
    } while (!r.done);
    return { t, I };
  };
  const zero = rows(0, false), late = rows(T, false), sliced = rows(T, true);
  assert.deepEqual(late.t, grid);
  assert.deepEqual(zero.t, grid);
  late.I.forEach((x, k) => assert.ok(Math.abs(x - zero.I[k]) <= 1e-9 * Math.abs(zero.I[k]), `row ${k + 1}: ${x} for ${zero.I[k]} A/m²`));
  // (a slice that stops where the clock reads a row's time, part of a tick short of it, reads it at its end)
  assert.deepEqual(sliced.t, grid);
  sliced.I.forEach((x, k) => assert.ok(Math.abs(x / zero.I[k] - 1) < (k < 8 ? 0.3 : 1e-2), `sliced, row ${k + 1}: ${x} for ${zero.I[k]} A/m²`));
  // (and where a tick is longer than a slice, as at 1e6 s, none is lost between two, to a page that drops each slice's row 0)
  const L = 1e6, tick = 2 ** -33, ticks = [1, 2, 3, 4].map((k) => L + k * tick), seen = [];
  let r = retime(rest, L);
  do { r = dev.advance({ from: r, to: ticks[3], V, promise: false, record: { times: ticks }, budgetMs: 4 }); assert.ok(r.ok, r.detail); seen.push(...r.trace.t.slice(1).filter((x) => x > (seen.at(-1) ?? L) && ticks.includes(x))); } while (!r.done);
  assert.deepEqual(seen, ticks);
  // (a run that stops on a condition ends its trace on the moment)
  const level = zero.I[20] * 1.1, met = (at) => { const m = dev.advance({ from: retime(rest, at), to: to - (T - at), V, promise: false, until: { current: { right: { below: level } } }, record: { times: grid.map((x) => x - (T - at)) } }); assert.ok(m.ok && m.stopped, m.detail); return m; };
  const there = met(T), here = met(0), last = (m) => m.trace.terminals.right.current.at(-1);
  assert.equal(there.trace.t.at(-1), there.time);
  assert.ok(Math.abs(last(there) / last(here) - 1) < 1e-9 && Math.abs(last(there) / level - 1) < 1e-3, `${last(there)}, ${last(here)} for ${level}`);
});

test('record rows under the promise are read where they are, and none is lost to a knot near it, late on the clock', (t) => {
  counter(t);
  const dev = diode(), rest = dev.solve(), near = (a, b, within) => Math.abs(a - b) <= within * Math.abs(b);
  // (the jump's current falls by 15% in half a tick of 1e4 s: a row is the run's when it has come to it, not when the clock reads it)
  for (const T of [1e3, 1e4]) {
    const times = [0.5, 1, 1.5, 2, 2.5, 3].map((k) => T + k * tau), V = { right: 0.3 };
    const zero = dev.advance({ from: retime(rest, 0), to: times.at(-1) - T, V, record: { times: times.map((x) => x - T) } });
    assert.ok(zero.ok, zero.detail);
    const I = zero.trace.terminals.right.current;
    const late = dev.advance({ from: retime(rest, T), to: times.at(-1), V, record: { times } });
    assert.ok(late.ok, late.detail);
    assert.deepEqual(late.trace.t.slice(1), times);
    late.trace.terminals.right.current.forEach((x, k) => assert.ok(near(x, I[k], 1e-6), `from ${T} s, row ${k}: ${x} for ${I[k]} A/m²`));
    assert.equal(late.trace.terminals.right.current.at(-1), current(late));
    // (and in slices, to a page that drops each one's row 0)
    const sliced = (at) => {
      const t = [], I = [];
      let r = retime(rest, at);
      do {
        r = dev.advance({ from: r, to: times.at(-1) - (T - at), V, record: { times: times.map((x) => x - (T - at)) }, budgetMs: 3 });
        assert.ok(r.ok, r.detail);
        r.trace.t.forEach((x, k) => { if (k > 0 && times.includes(x + (T - at))) { t.push(x + (T - at)); I.push(r.trace.terminals.right.current[k]); } });
      } while (!r.done);
      return { t, I };
    };
    const a = sliced(T), b = sliced(0);
    assert.deepEqual([a.t, b.t], [times, times]);
    // (within a half of rtol: a slice goes on while the clock reads a row it hasn't come to, so the two are cut at other steps)
    a.I.forEach((x, k) => assert.ok(near(x, b.I[k], 5e-4), `slices from ${T} s, row ${k + 1}: ${x} for ${b.I[k]} A/m²`));
  }
  // (a wave's knots within 64 ticks of the rows: two routes to one time part by that in a long call, and in one of 30 ticks they are two times)
  for (const promise of [true, false]) for (const T of [1e3, 1e4]) {
    const times = [0.1, 0.35, 0.7, 0.95, 1.4, 2.1, 2.5, 3].map((k) => T + k * tau), wave = (d) => ({ right: { t: [0, 0.7, 2.1, 2.9].map((k) => T + k * tau - d), values: [0, 0.3, 0, 0] } });
    const late = dev.advance({ from: retime(rest, T), to: times.at(-1), V: wave(0), promise, record: { times } }), zero = dev.advance({ from: retime(rest, 0), to: times.at(-1) - T, V: wave(T), promise, record: { times: times.map((x) => x - T) } });
    assert.ok(late.ok && zero.ok, late.detail ?? zero.detail);
    assert.deepEqual(late.trace.t.slice(1), times);
    const a = late.trace.terminals.right.current, b = zero.trace.terminals.right.current, most = Math.max(...b.map(Math.abs));
    a.forEach((x, k) => assert.ok(Math.abs(x - b[k]) <= 1e-5 * Math.max(Math.abs(b[k]), 1e-3 * most), `from ${T} s, row ${k}: ${x} for ${b[k]} A/m²`));
  }
});
