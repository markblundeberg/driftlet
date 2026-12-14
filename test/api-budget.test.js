// budgetMs, a call's wall-time budget (1.x's #73 and #77): an animation frame's work, or a cap on a
// call a page can't wait for. Advance checks finite budgets after each attempt. A spent budget
// returns ok: true, done: false, its state and trace, and a warning 'advance.budget'. The next
// frame follows the straight run's step control, including a trial that was rejected. solve: a solve's work before it
// converges is no state (a ramp's or a homotopy's is at another drive or another device), so a spent
// budget is ok: false and done: false, its detail "budget spent, not refused", as 1.x's budgetSpent.
// With no budget the clock is never read and nothing changes: fight to the death. The clock is
// performance.now(), mocked here as in 1.x's test/steady-budget.test.js.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, retime } from '../src/index.js';
import { semiconductor, ohmic, units, pulse, triangle } from '../src/kit.js';
import { advance, stepWatch } from '../src/advance.js';
import { waveAt, knots, internalsOf } from '../src/api.js';
import { saltDef, saltTau as tau } from './api-fixtures.js';

const diodeDef = () => ({
  version: 2, T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
// a clock that moves 1 ms each time it is read, and counts its reads
const ticking = (t) => {
  const clock = { reads: 0 };
  t.mock.method(performance, 'now', () => clock.reads++);
  return clock;
};
const same = (a, b, what) => {
  assert.equal(a.length, b.length, what);
  for (let k = 0; k < a.length; k++) if (a[k] !== b[k]) assert.fail(`${what}[${k}]: ${a[k]} against ${b[k]}`);
};

test('advance budgetMs: a spent budget returns the state reached, done false, and says so; a chain of frames is the straight run, step for step to rounding', (t) => {
  const clock = ticking(t);
  const dev = compile(saltDef()), T = tau / 2, opts = { rtol: 1e-5, promise: false };
  const straight = dev.advance({ to: T, ...opts });
  assert.equal(straight.ok && straight.done, true, straight.reason);
  assert.equal(clock.reads, 0, 'with no budget the clock is never read');
  assert.equal(dev.advance({ to: T, ...opts, budgetMs: Infinity }).done, true);
  assert.equal(clock.reads, 0, 'nor with an infinite one');
  // budgetMs 0: this first attempt is accepted, then the budget stops it, short of to
  const first = dev.advance({ to: T, ...opts, budgetMs: 0 });
  assert.equal(first.ok, true, first.reason);
  assert.equal(first.done, false);
  assert.equal(first.diagnostics.accepted, 1);
  assert.ok(first.time > 0 && first.time < T, `at ${first.time}`);
  assert.equal(first.state.status, 'stepped');
  const said = first.warnings.find((w) => w.code === 'advance.budget');
  assert.ok(said, JSON.stringify(first.warnings));
  assert.match(said.detail, /^budget spent, not refused: the call stopped at t=\S+ s of to=\S+ s after \S+ ms \(budgetMs 0\); the state reached is returned \(done: false\): continue with advance\(\{ from: r, to, budgetMs \}\)/);
  assert.equal(said.time, first.time);
  assert.equal(first.diagnostics.budget.budgetMs, 0);
  // its readouts are of the state reached, at its time
  assert.ok(Number.isFinite(first.c['K+'][3]) && first.time === first.state.time);
  // the chain: one step a frame, and its last frame is the straight run's end, bit for bit
  let r = first, frames = 1;
  while (!r.done && frames < 10000) {
    r = dev.advance({ from: r, to: T, ...opts, budgetMs: 0 });
    assert.equal(r.ok, true, r.reason);
    frames++;
  }
  assert.equal(r.done, true);
  assert.equal(r.time, T);
  assert.equal(frames, straight.diagnostics.accepted, `${frames} frames against ${straight.diagnostics.accepted} steps`);
  // (to rounding, not the bit: a frame's clock is its start plus its steps, the straight run's its own
  // start plus the sum, 6e-15 apart in u at the end)
  // (each unknown is the pair u + uLo)
  const x = (s) => Array.from(s.u, (v, k) => v + s.uLo[k]), a = x(r.state), b = x(straight.state);
  a.forEach((v, k) => assert.ok(Math.abs(v - b[k]) <= 1e-12 * Math.max(1e-6, Math.abs(b[k])), `unknown ${k}: ${v} against ${b[k]}`));
  assert.equal(r.warnings.some((w) => w.code === 'advance.budget'), false, 'the last frame, done, says nothing of a budget');
});

test('advance budgetMs under a drive function: a chain of single-attempt frames keeps its first call\'s step cap, and is the straight run\'s steps', (t) => {
  // (a drive function's call caps its step at its span/32, so a feature between samples can't alias; a
  // frame's own span shrinks as the chain nears to, and its cap with it: the axon's 15 ms pulse took
  // 1,354 frames of shrinking steps to the clock's resolution short of to, refused there. The stopped
  // state carries the cap, history.cap. The facade's waveforms are linear between their knots and take
  // no cap: below)
  ticking(t);
  const dev = compile(diodeDef()), model = internalsOf(dev).model, rest = dev.solve().state, to = 5e-8;
  const w = pulse({ start: 1e-9, width: 1e-8, amplitude: 0.3, rise: 1e-9 });
  const drive = (time, side) => ({ V: { right: waveAt(w, time, time === to ? 'left' : side) } });
  const opts = { t1: to, breakpoints: knots(w, 0, to), promise: false };
  const straight = advance(model, rest, drive, opts);
  assert.equal(straight.ok, true, straight.reason);
  // (the cap sets steps here: the straight run's longest is span/32)
  assert.ok(Math.abs(straight.diagnostics.largestStep - to / 32) <= 1e-12 * to, `largest step ${straight.diagnostics.largestStep} against span/32 ${to / 32}`);
  let r = advance(model, rest, drive, { ...opts, budgetMs: 0 }), frames = 1, accepted = r.diagnostics.accepted;
  while (r.ok && r.diagnostics.budget?.stopped && frames < 10000) {
    r = advance(model, r.state, drive, { ...opts, budgetMs: 0 });
    frames++;
    accepted += r.diagnostics.accepted;
  }
  assert.equal(r.ok && !r.diagnostics.budget?.stopped, true, r.reason);
  assert.equal(accepted, straight.diagnostics.accepted);
  assert.ok(frames > accepted, 'rejected attempts can use a frame of their own');

  // (the state to rounding; its current, back at rest, ~1e-10 A/m², is the step ledger's, at its floor)
  const x = (s) => Array.from(s.u, (v, k) => v + s.uLo[k]), a = x(r.state), b = x(straight.state);
  a.forEach((v, k) => assert.ok(Math.abs(v - b[k]) <= 1e-10 * Math.max(1, Math.abs(b[k])), `unknown ${k}: ${v} against ${b[k]}`));
  assert.ok(Math.abs(r.state.terminals.right.current - straight.state.terminals.right.current) < 1e-9, `${r.state.terminals.right.current} against ${straight.state.terminals.right.current} A/m²`);
});

test('a waveform is linear between its knots, so its call takes no step cap: short frames step as the straight call does, not 32 a frame', () => {
  // (capped at its own span/32, each short call took ≥ 32 steps however smooth its drive: the Fe CV paced
  // at 2 mV a frame took 33 steps a frame where the same span inside one call took ~8, 2.0/stage4/c4-live.
  // A waveform's knots are breakpoints and it is linear between them: a step can miss nothing, as with a
  // drive of numbers)
  // (to a quarter period, mid-ramp: no knot at a frame's start)
  const diode = compile(diodeDef()), rest = diode.solve(), period = 4e-7, to = period / 4;
  const opts = { V: { right: triangle({ from: 0, to: 0.4, period }) }, promise: false };
  const straight = diode.advance({ from: rest, to, ...opts });
  assert.equal(straight.ok, true, straight.reason);
  // frames a twentieth of the straight call's mean step: each takes one step
  const mean = to / straight.diagnostics.accepted, frame = mean / 20;
  let r = straight, steps = 0, frames = 0;
  for (let k = 0; k < 40; k++) {
    r = diode.advance({ from: r, by: frame, ...opts });
    assert.equal(r.ok, true, r.reason);
    steps += r.diagnostics.accepted; frames++;
  }
  assert.equal(steps, frames, `${steps} steps in ${frames} frames`);
  // and a chain of frames each longer than its steps: the straight call's steps over the span, about,
  // and nowhere near 32 a frame
  let chain = rest, chained = 0;
  for (let k = 1; k <= 10; k++) {
    chain = diode.advance({ from: chain, to: (k * to) / 10, ...opts });
    assert.equal(chain.ok, true, chain.reason);
    chained += chain.diagnostics.accepted;
  }
  assert.ok(chained <= straight.diagnostics.accepted + 2 * 10, `${chained} steps in 10 frames against the straight call's ${straight.diagnostics.accepted}`);
  // (each unknown is the pair u + uLo; the chain's end within its tolerance's reach of the straight run's)
  const x = (s) => Array.from(s.u, (v, k) => v + s.uLo[k]), a = x(chain.state), b = x(straight.state);
  a.forEach((v, k) => assert.ok(Math.abs(v - b[k]) <= 1e-3 * Math.max(1, Math.abs(b[k])), `unknown ${k}: ${v} against ${b[k]}`));
});

test('advance budgetMs under the promise: a chain of frames ends within the promise of the straight run; a budget never reruns past itself', (t) => {
  ticking(t);
  const dev = compile(saltDef()), T = tau / 2;
  const straight = dev.advance({ to: T, record: { times: [T / 4, T / 2, T] } });
  assert.equal(straight.ok, true, straight.reason);
  let r = dev.advance({ to: T, budgetMs: 3 }), frames = 1;
  const times = [], wall = [];
  while (frames < 10000) {
    assert.equal(r.ok, true, r.reason);
    if (r.done) break;
    r = dev.advance({ from: r, to: T, budgetMs: 3, record: { times: [T / 4, T / 2, T].filter((s) => s > r.time) } });
    if (r.trace) times.push(...r.trace.t.slice(1)); // (row 0 each frame's start, the frame before's end)
    frames++;
  }
  assert.ok(frames > 3, `${frames} frames`);
  assert.equal(r.done, true);
  // each frame's end is judged by the promise as a call's end is (its ratio in currentPromise), and no
  // budget-stopped frame reran
  const a = straight.c['K+'], b = r.c['K+'];
  for (let g = 0; g < a.length; g++) assert.ok(Math.abs(b[g] - a[g]) < 1e-3 * 5, `node ${g}: ${b[g]} against ${a[g]}`);
  assert.deepEqual(times.filter((s) => s < T), [T / 4, T / 2]);
});

test('advance budgetMs: checked as a time ≥ 0; a recorded frame keeps its trace to where it stopped', (t) => {
  const dev = compile(saltDef());
  for (const bad of [-1, NaN, '12', null]) assert.throws(() => dev.advance({ by: 1, budgetMs: bad }), (e) => e.name === 'CallError' && /^advance: budgetMs is a wall-time budget in ms, a number ≥ 0 \(Infinity for none\)/.test(e.message), String(bad));
  ticking(t);
  const r = dev.advance({ to: tau, budgetMs: 0, record: { every: tau / 1000 } });
  assert.equal(r.ok && !r.done, true);
  assert.ok(r.trace.t.every((s) => s <= r.time), 'the trace ends where the call stopped');
});

test('solve budgetMs: one Newton round at least; a spent budget is ok: false, done: false, its detail "budget spent, not refused", and no state; without one the clock is never read', (t) => {
  const clock = ticking(t);
  const dev = compile(diodeDef());
  const plain = dev.solve({ V: { right: 0.5 } });
  assert.equal(plain.ok, true, plain.reason);
  assert.ok(plain.diagnostics.ramp > 0, 'the cold solve at 0.5 V ramps: more than one Newton round');
  assert.equal(clock.reads, 0, 'with no budget the clock is never read');
  const inf = dev.solve({ V: { right: 0.5 }, budgetMs: Infinity });
  assert.equal(clock.reads, 0);
  same(inf.state.u, plain.state.u, 'u');
  const spent = dev.solve({ V: { right: 0.5 }, budgetMs: 0 });
  assert.equal(spent.ok, false);
  assert.equal(spent.done, false);
  assert.match(spent.detail, /^budget spent, not refused: \S+ ms \(budgetMs 0\) before the solve converged \(after \d+ Newton rounds?\); it may converge given more time: a larger budgetMs, or none/);
  assert.throws(() => spent.state, (e) => e.name === 'ResultError' && /Not finished: .*\(solve\.budget\)/.test(e.message));
  assert.equal(spent.diagnostics.budget.budgetMs, 0);
  // a budget that lasts: the same answer as none, bit for bit
  const lasting = dev.solve({ V: { right: 0.5 }, budgetMs: 1e9 });
  assert.equal(lasting.ok && lasting.done, true, lasting.reason);
  same(lasting.state.u, plain.state.u, 'u');
  same(lasting.state.uLo, plain.state.uLo, 'uLo');
  // one that converges in its first round is never stopped (the first round is whole)
  const warm = dev.solve({ from: plain, budgetMs: 0 });
  assert.equal(warm.ok, true, warm.reason);
  for (const bad of [-1, NaN, '12']) assert.throws(() => dev.solve({ budgetMs: bad }), (e) => e.name === 'CallError' && /^solve: budgetMs is a wall-time budget in ms, a number ≥ 0 \(Infinity for none\)/.test(e.message), String(bad));
});

test('a budgeted rejection returns a resumable frame at the same time, even at zero budget', (t) => {
  const dev = compile(saltDef()), to = tau;
  const clock = ticking(t);
  const opts = { to, rtol: 1e-5, promise: false, numerics: { initialStep: to } };
  for (const budgetMs of [0, 0.5]) {
    const frame = dev.advance({ ...opts, budgetMs, record: { times: [to] } });
    assert.equal(frame.ok && !frame.done, true, frame.reason);
    assert.equal(frame.time, 0);
    assert.equal(frame.diagnostics.rejected, 1);
    assert.equal(frame.diagnostics.accepted, 0);
    assert.ok(frame.warnings.some(({ detail }) => /budget spent, not refused.*No step was accepted.*local error ratio/.test(detail)));
    assert.deepEqual(frame.trace.t, [0]);
  }
  assert.equal(clock.reads, 4);
  // Keep passing initialStep, as a caller who reuses the same options would. Each retry has to
  // continue from the previous proposal, including across structured-clone (Worker) boundaries.
  let r = dev.advance({ ...opts, budgetMs: 0.5 }), rejected = r.diagnostics.rejected;
  while (r.ok && r.time === 0 && rejected < 25) {
    r = dev.advance({ ...opts, from: structuredClone(r.state), budgetMs: 0.5 });
    rejected += r.diagnostics.rejected;
  }
  assert.ok(r.ok && r.time > 0, r.reason ?? 'the frame chain repeated its first trial');
  const ends = [];
  stepWatch.ends = ends;
  try {
    const full = dev.advance(opts);
    assert.ok(full.ok && full.time === to, full.reason);
    assert.ok(Math.abs(r.time - ends[0]) < 1e-14 * to, `first accepted step ${r.time} vs ${ends[0]}`);
  } finally {
    stepWatch.ends = null;
  }
});

test('a rejected frame carries a voltage jump and books its impulse once', (t) => {
  const dev = compile(diodeDef()), rest = dev.solve(), to = 1e-7;
  assert.ok(rest.ok, rest.reason);
  ticking(t);
  const opts = { to, budgetMs: 0, V: { left: 0.3 }, rtol: 1e-5, promise: false, numerics: { initialStep: to },
    record: { times: [to] } };
  const first = dev.advance({ ...opts, from: rest });
  assert.ok(first.ok && !first.done && first.time === 0, first.reason);
  assert.equal(first.state.status, 'stepped');
  assert.equal(first.terminals.left.V, 0.3);
  assert.equal(first.trace.impulses.length, 1);
  const impulse = first.trace.impulses[0].terminals.left.charge;
  assert.ok(Math.abs(impulse) > 1e-6);
  assert.equal(first.trace.total.left, impulse);
  const second = dev.advance({ ...opts, from: structuredClone(first.state) });
  assert.ok(second.ok && !second.done && second.time === 0, second.reason);
  assert.equal(second.terminals.left.V, 0.3);
  assert.deepEqual(second.trace.impulses, []);
  assert.equal(second.trace.total.left, 0);
});

test('a chain of rejected budgeted attempts ends with the refusal one call gives, and what each step read, at any clock', (t) => {
  const dev = compile(saltDef()), initialStep = 8 * 2 ** -33, rest = dev.advance({ to: 0 });
  ticking(t);
  const chain = (late) => {
    const opts = { to: late + 1, budgetMs: 0.5, rtol: 1e-22, maxStep: initialStep, promise: false, numerics: { initialStep, atol: 0 } };
    let r = retime(rest, late), frames = 0;
    do {
      r = dev.advance({ ...opts, from: structuredClone(frames ? r.state : r) });
      frames++;
      if (r.ok) assert.deepEqual([r.done, r.time, r.diagnostics.rejected], [false, late, 1]);
    } while (r.ok && frames < 3000);
    assert.equal(r.ok, false);
    assert.match(r.detail, new RegExp(`^no first step from t=${late} passed: a shorter step read no better \\(local error ratio`));
    return frames;
  };
  const frames = chain(0);
  assert.ok(frames > 1, 'a wall budget alone does not refuse the first frame');
  assert.equal(chain(1e6), frames);
});

test('a budget stops among steps under the absolute clock\'s grain, and the next call goes on from there', (t) => {
  const dev = compile(saltDef()), late = 1e6, step = 1e-12, grain = 2 ** -33, rest = dev.advance({ to: 0 });
  ticking(t);
  const chain = (t0) => {
    let r = retime(rest, t0), steps = 0, still = 0;
    do {
      r = dev.advance({ from: r, to: t0 + grain, step, promise: false, budgetMs: 0 });
      assert.ok(r.ok, r.detail);
      steps += r.diagnostics.accepted;
      if (r.time === t0) still++;
    } while (!r.done);
    return { steps, still, r };
  };
  const there = chain(late), here = chain(0);
  assert.deepEqual([there.steps, here.steps, here.still], [117, 117, 0]);
  assert.ok(there.still > 50, `${there.still} frames while the clock read ${late} s`);
  assert.equal(there.r.time, late + grain);
  same(there.r.state.u, here.r.state.u, 'u');
});

