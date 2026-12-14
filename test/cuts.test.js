// One experiment, cut many ways: whole, in frames of a budget, in slices, cloned, carried, in a Worker, in live(). A page's
// run is the same run however it is called, so all must stop at one moment, or end in one state. The random part is
// bench/cuts.js's (a few of its experiments here; npm run cuts for hundreds); then each thing a cut once lost, by name,
// against a closed form.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, EPS0, retime } from '../src/index.js';
import { live, pulse, ramp, square, triangle, check } from '../src/kit.js';
import { compileInWorker } from '../src/worker.js';
import { nodeWorker } from './worker-fixtures.js';
import { KINDS, experiment, judge } from '../bench/cuts.js';

const ran = (r, what = 'the run') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} against ${b}`);
const codes = (r) => r.warnings.map((w) => w.code);

// Two plates across an oxide, C = ε/d, with a lamp that makes a neutral photoproduct in it: 2 mol/(m³·s) while lit, of which
// no reading of the plates knows anything.
const d = 10e-9, C = (3.9 * EPS0) / d, R = 10, tau = R * C;
const def = {
  T: 298.15, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { oxide: { epsr: 3.9, species: { X: { D: 1e-12, mu0: 0 } } } },
  regions: [{ name: 'oxide', material: 'oxide', length: d, c0: { X: 1 } }],
  contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } },
  light: { lamp: { material: 'oxide', rate: 2, makes: { X: 1 } } }, grid: { minCells: 4 },
};
const dev = compile(def), rest = ran(dev.solve({ light: 0 })), X = (r) => r.c.X[2], on = { lamp: { t: [0, 5e-3, 5e-3, 12e-3], values: [0, 0, 1, 1] } };

test('random experiments, each cut eight ways: one moment, or one end', async () => {
  const open = new Map(), worker = async (of) => open.get(of) ?? open.set(of, await compileInWorker(of, { worker: nodeWorker })).get(of), faults = [];
  let judged = 0, stopped = 0;
  try {
    for (const kind of KINDS) for (let k = 0; k < 4; k++) {
      const v = await judge(experiment(kind, k), { worker });
      if (v.unjudged) continue;
      judged++; stopped += v.stopped;
      for (const { way, why } of v.faults) faults.push(`${kind} ${k}, ${way}: ${why}`);
    }
  } finally { for (const w of open.values()) w.close(); }
  assert.deepEqual(faults, []);
  assert.ok(judged >= 12 && stopped >= 9, `${judged} judged, ${stopped} of them stopped`);
});

test('a frame that ends within rtol of its cutoff is still on its way there, and so is a run whose lamp is switched on just short of it', () => {
  // (0.01 V/s from 55 µV short: 0.5 V at 5.5 ms, the frame at 5 ms 5 µV short of it, rtol\'s own scale 26 µV)
  const from = ran(dev.solve({ V: { right: 0.499945 }, light: 0 })), V = { right: { t: [0, 12e-3], values: [0.499945, 0.500065] } };
  for (const promise of [true, false]) for (const how of [{ right: 0.5 }, { right: { above: 0.5 } }]) {
    const call = { V, to: 12e-3, until: { V: how }, step: 1e-3, promise }, say = `${JSON.stringify(how)}, promise ${promise}`;
    let r = from;
    do r = ran(dev.advance({ from: r, ...call, budgetMs: 0 })); while (!r.done);
    near(r.time, 5.5e-3, 1e-8, `in frames, ${say}`);
    // (and one that ends 0.1 µV short, nearer than a run stops to a level)
    for (const to of [5e-3, 5.49e-3]) {
      r = ran(dev.advance({ from, ...call, to }));
      assert.equal(r.stopped, null);
      r = ran(dev.advance({ from: structuredClone(r.state), ...call }));
      near(r.time, 5.5e-3, 1e-8, `in two clones, cut at ${to} s, ${say}`);
    }
    near(ran(dev.advance({ from, ...call, light: on })).time, 5.5e-3, 1e-8, `relit, ${say}`);
    // (gone on from the stop, it runs on: it has left the level, not come to it)
    const past = ran(dev.advance({ from: r, ...call, until: { V: { right: 0.5 } } }));
    assert.equal(past.stopped, null, `gone on, ${say}`);
  }
  // (a start 10 µV short that no call watched, a solve's, is on its way there as well)
  const V0 = 0.49999, up = { right: ramp({ from: V0, to: 0.50009, duration: 10e-3 }) };
  near(ran(dev.advance({ from: ran(dev.solve({ V: { right: V0 }, light: 0 })), V: up, to: 10e-3, until: { V: { right: 0.5 } } })).time, 1e-3, 1e-8, 'from a solve');
  // (and one 0.1 µV short at a held current, whose drive is switched there to a source behind R)
  for (const promise of [true, false]) {
    const short = ran(dev.advance({ from: rest, I: { right: 1 }, by: (0.5 - 1e-7) * C, until: { V: { right: 0.5 } }, promise })), on = ran(dev.advance({ from: short, V: { right: 0.51 }, R: { right: 0.01 }, by: 1, until: { V: { right: 0.5 } }, promise }));
    assert.equal(short.stopped, null);
    // (0.5 V behind it at once: 1 A/m², 10 mV of IR drop)
    assert.deepEqual([on.stopped?.V, on.time - short.time < 1e-3 * C], ['right', true], `after the switch, ${on.time - short.time} s`);
  }
});

test('a lamp that moves nothing read, switched on just short of a current\'s level at a held voltage, hides none of it', () => {
  // (a salt between two electrodes held 50 mV apart: its current falls as it polarizes)
  const L = 1e-6, end = { terminal: 'Li+', species: { 'Li+': 'equilibrium', 'PF6-': 'blocked', X: 'blocked' }, phi: 'bulk' };
  const salt = compile({
    T: 298.15, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'PF6-', z: -1, cRef: 1000 }, { name: 'X', z: 0, cRef: 1 }],
    materials: { liquid: { epsr: 0, species: { 'Li+': { D: 4e-11, mu0: 0 }, 'PF6-': { D: 8e-11, mu0: 0 }, X: { D: 1e-11, mu0: 0 } } } },
    regions: [{ name: 'cell', material: 'liquid', length: L, c0: { 'PF6-': 1000, X: 1 } }], contacts: { left: { V: 0, ...end }, right: { V: 0, ...end } },
    light: { lamp: { material: 'liquid', rate: 1, makes: { X: 1 } } }, grid: { hmin: L / 40, hmax: L / 10, ratio: 1.3 },
  });
  for (const promise of [true, false]) {
    const call = { from: ran(salt.solve({ light: 0 })), V: { right: 0.05 }, to: 2e-2, promise }, at = (t) => ran(salt.advance({ ...call, record: { times: [t] } })).trace.terminals.right.current[1];
    const level = at(3e-3), stop = ran(salt.advance({ ...call, until: { current: { right: level } } })), slope = (at(3.1e-3) - level) / 1e-4;
    near(stop.time, 3e-3, (3e-3 * level) / -slope, 'the moment');
    const t = stop.time + (0.3e-3 * level) / slope; // (0.3 of its scale short)
    const lit = ran(salt.advance({ ...call, until: { current: { right: level } }, light: { lamp: { t: [0, t, t, 2e-2], values: [0, 0, 1, 1] } } }));
    near(lit.time, stop.time, (2e-3 * level) / -slope, `relit at ${t} s, promise ${promise}`);
    assert.ok(lit.time > t);
    // (and where the first step after it is long enough to pass the level)
    const held = { ...call, step: 5e-4, until: { current: { right: level } } }, whole = ran(salt.advance(held)), from = whole.time - 1e-6;
    near(ran(salt.advance({ ...held, light: { lamp: { t: [0, from, from, 2e-2], values: [0, 0, 1, 1] } } })).time, whole.time, 2e-5, 'in steps of 0.5 ms');
  }
});

test('a charger: current to a cutoff, the voltage held there until the current is down, and round again, the same until throughout', () => {
  const until = { V: { right: 0.5 }, current: { right: 0.1 } };
  for (const promise of [true, false]) {
    const full = ran(dev.advance({ from: rest, by: 1, I: { right: 1 }, until: { V: until.V }, promise }));
    near(full.time, 0.5 * C, 1e-6 * C, 'C·V/I');
    const held = ran(dev.advance({ from: full, by: 1, V: { right: 0.505 }, R: { right: 0.01 }, until, promise }));
    // (0.5 A/m² at once, RC·ln 5 to a fifth of it; 0.5 V itself isn\'t met again)
    assert.equal(held.stopped?.current, 'right');
    near(held.time - full.time, 0.01 * C * Math.log(5), 2e-3 * 0.01 * C, 'RC·ln 5');
    const empty = ran(dev.advance({ from: held, by: 1, I: { right: -1 }, until: { V: { right: { below: 0.1 } } }, promise }));
    near(empty.time - held.time, (held.terminals.right.V - 0.1) * C, 1e-6 * C, 'down again');
  }
});

test('behind a resistance a current is there at once: a limit it starts past stops the run at the switch, at any step', () => {
  for (const promise of [true, false]) for (const mode of [{}, { step: tau, method: 'be' }]) for (const at of [0, tau]) {
    // (1 V behind R on an empty plate: 0.1 A/m², and by Kirchhoff −0.1 at the other; R·C later, a third)
    const V = { right: at ? { t: [0, at, at, 4 * tau], values: [0, 0, 1, 1] } : 1 }, run = (until) => ran(dev.advance({ from: rest, V, R: { right: R }, to: 4 * tau, until, promise, ...mode }));
    for (const until of [{ current: { right: { above: 0.08 } } }, { current: { left: { below: -0.08 } } }]) assert.deepEqual([run(until).stopped?.time, run(until).time], [at, at], JSON.stringify([until, mode, promise]));
    // (a level it comes down to: the closed form, or backward Euler\'s one step of 0.25 RC)
    const r = run({ current: { right: 0.08 } });
    // (and one switched in as the lamp comes on, its source at the plate's own V: no current, and at once past a limit over it)
    const dark = ran(dev.advance({ from: rest, V: { right: 0 }, R: { right: R }, light: 1, to: tau, until: { current: { right: { below: 0.08 } } }, promise, ...mode }));
    assert.equal(dark.time, 0, 'switched in with the lamp');
    near(r.time - at, mode.step ? 0.25 * tau : tau * Math.log(1.25), 1e-3 * tau, `down to 0.08 A/m² from ${at}`);
  }
});

test('two conditions in one long step: the one that is met and left again comes before the one met after it', () => {
  // (a triangle behind R, in steps of RC/5: the plate turns back 0.7 mV past a level it reaches, and the current falls to its
  // limit in the same step)
  const call = { from: rest, V: { right: triangle({ from: 0, to: 0.5, period: 2 * tau }) }, R: { right: R }, to: 1.9 * tau, step: 0.2 * tau };
  const { V } = ran(dev.advance({ ...call, record: { every: 0.2 * tau } })).trace.terminals.right, k = V.indexOf(Math.max(...V)), [p, q, r] = [V[k - 1], V[k], V[k + 1]];
  const a = { V: { right: q + ((r - p) * (r - p)) / (16 * (2 * q - p - r)) } }, b = { current: { right: { below: -0.0042 } } }, run = (until) => ran(dev.advance({ ...call, until }));
  const [first, second, both, reversed] = [run(a), run(b), run({ ...a, ...b }), run({ ...b, ...a })];
  assert.ok(first.stopped && second.stopped && first.time < second.time);
  // (in frames of a step each, whose polynomial needs the steps before)
  const framed = (until) => { let r = rest; do r = ran(dev.advance({ ...call, from: r, until, budgetMs: 0 })); while (!r.done); return r; };
  for (const x of [both, reversed, framed(a), framed({ ...a, ...b })]) { assert.equal(x.stopped.V, 'right'); near(x.time, first.time, 1e-6 * tau, 'both'); }
});

test('a pulse that ends where the call does is over for the next one, named or not; a solve too; and the last value is the one in force', async () => {
  const light = { lamp: pulse({ start: 5e-3, width: 5e-3, amplitude: 1 }) }, V = { right: pulse({ start: 5e-3, width: 5e-3, amplitude: 1 }) };
  for (const promise of [true, false]) {
    const lit = ran(dev.advance({ from: rest, light, V, to: 10e-3, promise }));
    assert.deepEqual([lit.light.lamp.multiple, lit.terminals.right.V], [1, 1], 'it ends on the jump\'s left side');
    near(X(lit), 1.01, 1e-9, 'the dose, 2 × 5 ms');
    for (const [what, from] of [['', lit], [', cloned', structuredClone(lit.state)], [', its clock moved', retime(lit, 0)]]) {
      const dark = ran(dev.advance({ from, by: 10e-3, promise }));
      assert.deepEqual([dark.light.lamp.multiple, dark.terminals.right.V, codes(dark)], [0, 0, []], `unnamed${what}`);
      near(X(dark), 1.01, 1e-9, `the dose after${what}`);
      assert.deepEqual([dark.impulses.length, Math.abs(dark.impulses[0].terminals.right.charge + C) < 1e-6 * C], [1, true], 'the plate empties');
    }
    // (named, the call\'s own value; a V named leaves the lamp\'s jump, and a switch to a current is no V\'s)
    assert.equal(ran(dev.advance({ from: lit, light: 0.5, by: 1e-3, promise })).light.lamp.multiple, 0.5);
    const held = ran(dev.advance({ from: lit, I: { right: 0 }, by: 1e-3, promise }));
    assert.deepEqual([held.light.lamp.multiple, Math.abs(held.terminals.right.V - 1) < 1e-9], [0, true]);
    assert.equal(ran(dev.advance({ from: dark0(lit, promise), by: 1e-3, promise })).light.lamp.multiple, 0, 'and after');
  }
  function dark0(r, promise) { return ran(dev.advance({ from: r, by: 1e-3, promise })); }
  const lit = ran(dev.advance({ from: rest, V, to: 10e-3 }));
  assert.equal(ran(dev.solve({ from: lit })).terminals.right.V, 0);
  // (a cutoff the jump crosses is met as the next call makes it)
  const cut = ran(dev.advance({ from: rest, V: { right: ramp({ from: 0, to: 0, duration: 5e-3 }) }, to: 5e-3, until: { V: { right: 0.5 } } })), step = { t: [0, 5e-3, 5e-3], values: [0, 0, 1] };
  assert.equal(cut.stopped, null);
  const before = ran(dev.advance({ from: rest, V: { right: step }, R: { right: 1e-3 }, to: 5e-3 })), after = ran(dev.advance({ from: before, by: 1e-3, until: { current: { right: { above: 900 } } } }));
  assert.deepEqual([before.terminals.right.current, after.stopped?.time], [0, 5e-3]);
});

test('a wave left unfinished and not named again is said, from a clone, a carried state and a Worker as here; a past one once a chain', async () => {
  const V = { right: { t: [0, 0.02], values: [0, 1] } }, call = { V, to: 0.02, step: 5e-3, promise: false }, there = await compileInWorker(def, { worker: nodeWorker });
  try {
    for (const [where, one] of [['here', dev], ['in a Worker', there]]) {
      const half = ran(await one.advance({ from: await one.solve({ light: 0 }), ...call, budgetMs: 0 })), next = await one.edit({ 'materials/oxide/species/X/D': 2e-12 });
      for (const [what, on, from] of [['', one, half], [', cloned', one, structuredClone(half.state)], [', carried', next, ran(await next.carry(half))]]) {
        const r = ran(await on.advance({ from, to: 0.02, promise: false }));
        assert.deepEqual([codes(r), r.terminals.right.V], [['advance.waveform-dropped'], 0.25], `${where}${what}`);
        assert.match(r.warnings[0].detail, /goes on to t=0\.02 s past/);
        assert.equal(ran(await on.advance({ from, ...call })).terminals.right.V, 1, `${where}${what}, named`);
      }
      assert.match((await one.advance({ from: retime(half, 1), by: 1e-3, promise: false })).warnings[0].detail, /goes on to t=1\.015 s past where that call stopped, t=1 s/);
      const said = [];
      for (let k = 0, r = ran(await one.advance({ from: half, ...call })); k < 4; k++) { r = ran(await one.advance({ from: r, by: 1e-3, V, promise: false })); said.push(codes(r).length); }
      assert.deepEqual(said, [1, 0, 0, 0], `${where}: past, once`);
    }
  } finally { there.close(); }
});

test('live: what a frame left in force stays there when set() names something else: a voltage, a wave part way, one that ended, a load, the light', async () => {
  // (its left plate takes the photoproduct up, so that a lit plate has a steady state)
  const lit = { ...def, contacts: { ...def.contacts, left: { ...def.contacts.left, species: { X: { type: 'exchange', k: 1e-3, mu: 0 } } } } };
  for (const worker of [false, nodeWorker]) {
    const page = live(lit, { worker, promise: false }), right = (x) => [x.info.failed, x.result.terminals.right.V];
    try {
      await page.ready;
      await page.set({ V: { right: 0.2 } });
      await page.advance({ by: 1e-3, V: { right: 0.7 } });
      assert.deepEqual(right(await page.set({ V: { left: 0.1 } })), [false, 0.7]);
      assert.deepEqual(right(await page.advance({ by: 1e-3 })), [false, 0.7]);
      const t = page.result.time;
      await page.advance({ by: 1e-3, V: { right: { t: [t, t + 4e-3], values: [0.7, 1.1] } }, light: 0.25 });
      const part = await page.set({ V: { left: 0 } });
      near(part.result.terminals.right.V, 0.8, 1e-12, 'a quarter of the ramp');
      assert.equal(part.result.light.lamp.multiple, 0.25);
      await page.advance({ by: 1e-3, V: { right: { t: [t, t + 2e-3, t + 2e-3], values: [0.8, 0.8, 0.3] } } });
      assert.deepEqual(right(await page.set({ light: 1 })), [false, 0.3], 'a wave that ended in a jump');
      // (open, it stays open, and the plate keeps its charge; then a source behind R)
      await page.advance({ by: 1e-3, I: { right: 0 } });
      const open = await page.set({ V: { left: 0.2 } });
      assert.equal(open.info.failed, false);
      near(open.result.terminals.right.V, 0.5, 1e-9, 'its plate still 0.3 V above the other');
      await page.advance({ by: 1e-3, V: { right: 0.4 }, R: { right: R } });
      assert.deepEqual((await page.set({ V: { left: 0 } })).result.state.controls, { V: { left: 0, right: 0.4 }, R: { right: R } });
      // (and what set() names is its own)
      assert.deepEqual(right(await page.set({ V: { right: 0.6 } })), [false, 0.6]);
    } finally { page.close(); }
  }
});

test('a fast wave and a far to: a frame asks for the knots it steps to; ten periods of 1 ms meet ten; a wave under the clock\'s ticks is refused in words', () => {
  const wave = (period) => ({ right: square({ period, high: 1, low: 0 }) }), start = performance.now();
  const r = ran(dev.advance({ from: rest, to: 100, V: wave(1e-6), step: 1e-7, promise: false, budgetMs: 0 }));
  assert.ok(performance.now() - start < 2000, `${performance.now() - start} ms`);
  assert.deepEqual([r.time, r.done], [1e-7, false]);
  // (and the current at its start is the plate's, C·dV/dt at 1 V in half a microsecond, not the drive's over a share of 100 s)
  const ramps = { right: triangle({ from: 0, to: 1, period: 1e-6 }) };
  for (const promise of [true, false]) near(ran(dev.advance({ from: rest, to: 100, V: ramps, step: 1e-7, promise, budgetMs: 0, record: { times: [1e-7] } })).trace.terminals.right.current[0], 2e6 * C, 1e-6 * C * 2e6, 'the current at t0');
  // (10 × 1 ms is 10 ms, and 9 × 1 ms and 1 ms more is 1.8e-18 s after it: one edge, not two)
  for (const period of [1e-3, 0.1, 0.3]) for (const promise of [true, false]) assert.equal(ran(dev.advance({ from: rest, to: 12.25 * period, V: wave(period), promise }), `${period} s`).impulses.length, 25);
  const late = dev.advance({ from: retime(rest, 1e7), to: 1e7 + 8 * 2 ** -29, V: wave(1e-9) });
  assert.deepEqual([late.ok, late.code], [false, 'advance.clock']);
});

// (a frame's clock counts one way and the wave's knots another, so a jump falls a tick or two before or after a frame's end: the call stepped across
// those ticks, or was refused there. The jump is that end's, the next frame begins with it, and no frame is lost between two)
test('a jump of a wave a few ticks of the clock from a frame\'s end is at that end', () => {
  const tick = 2 ** -48; // (the clock's at 16 to 32 s)
  for (const promise of [true, false]) for (const off of [-3, -1, 0, 1, 3]) {
    const start = retime(rest, 19), jump = 20 + off * tick, wave = { t: [19, jump, jump, 25], values: [0, 0, 1, 1] };
    const a = ran(dev.advance({ from: start, to: 20, V: { right: wave }, promise, record: { every: 0.25 } }), `${off} ticks`);
    assert.deepEqual([a.time, a.terminals.right.V, (a.impulses ?? []).length, a.trace.t.at(-1)], [20, 0, 0, 20], `${off} ticks: before the jump`);
    const b = ran(dev.advance({ from: a, to: 21, V: { right: wave }, promise }), `${off} ticks, on`);
    assert.deepEqual([b.terminals.right.V, b.impulses?.length, b.impulses?.[0].time], [1, 1, 20], `${off} ticks: after it`);
    near(b.impulses[0].terminals.right.charge, C, 1e-9 * C, 'the jump\'s charge');
  }
  // (a pulse that ends so stays ended in a call that doesn't name it)
  const over = ran(dev.advance({ from: retime(rest, 19), to: 20, V: { right: { t: [19, 19.5, 19.5, 20 - tick, 20 - tick], values: [0, 0, 1, 1, 0] } }, promise: false }));
  assert.equal(ran(dev.advance({ from: over, to: 21, promise: false })).terminals.right.V, 0);
});

test('check(r) judges a run where it stopped, at a cutoff or a budget, not where it was to go', () => {
  for (const how of [{ until: { V: { right: 0.2 } } }, { step: 1e-3, budgetMs: 0 }]) {
    const r = ran(dev.advance({ from: rest, I: { right: 100 * C }, by: 5e-3, ...how })), kept = check(r).items.find((x) => x.name === 'conservation');
    assert.ok(r.time < 5e-3 && kept.ok, kept.summary);
  }
});
