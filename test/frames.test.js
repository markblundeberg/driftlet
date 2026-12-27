// What a frame of a page costs, and what it says when it falls behind. A page hands each frame a waveform of its own,
// from the last frame's value to the slider's, so each begins on a knot, promise: false. Its steps start again there as
// after a corner inside one call, at the length they had, not at the smallest box's crossing time (26 doublings a frame,
// on a 20 nm film of 0.1 nm cells, so that its budget went before its clock moved); and a knot the drive goes straight
// through, inside a wave or between two frames, is no corner at all.
// - ramps a frame, a sine in pieces, a slider that stands still, against the same drive as one call; their ends against
//   a run 50 times tighter;
// - points on a straight line change nothing;
// - advance.behind: frames stopped by their budget, each asking for a new end, whichever clock a page keeps; never a long
//   call in slices, nor frames that reach their ends.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, retime } from '../src/index.js';
import { aqueous, bath, half, metal, ohmic, semiconductor, statusLine } from '../src/kit.js';

// an oxide film of slow vacancies and quick electrons, as a memristor's page has it
const T = 300, L = 20e-9, film = () => compile({ T, species: [{ name: 'e-', z: -1, cRef: 1000 }, { name: 'Vo', z: 2, cRef: 1000 }],
  materials: { oxide: { epsr: 0, species: { 'e-': { D: 1e-9, mu0: 0 }, Vo: { D: 2e-18, mu0: 0 } } } },
  regions: [{ name: 'left', material: 'oxide', length: L / 2, donors: 20, c0: { Vo: 500 } }, { name: 'right', material: 'oxide', length: L / 2, donors: 20, c0: { Vo: 50 } }],
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) }, grid: { hmin: 2e-10, hmax: 2e-10 } });
const dev = film(), DT = 0.016, N = 12, first = dev.advance({ by: 1e-3, V: { left: 0 } }), t0 = first.time, num = { numerics: { concentrationAtol: 1e-3, maxAttempts: 2e4 } };
assert.ok(first.ok, first.reason);
const slider = (k) => Math.sin((2 * Math.PI * k) / 10), wave = (points) => ({ t: points.map((p) => p[0]), values: points.map((p) => p[1]) });
const WAYS = {
  'a ramp a frame to where the slider is': { frame: (k, t) => [[t, slider(k)], [t + DT, slider(k + 1)]], most: 1.45 },
  'a quarter of a frame to get there, then held': { frame: (k, t) => [[t, slider(k)], [t + DT / 4, slider(k + 1)], [t + DT, slider(k + 1)]], most: 1.2 },
  'a sine in pieces': { frame: (k, t) => [0, 1, 2, 3].map((j) => [t + (j * DT) / 3, slider(k + j / 3)]), most: 1.35 },
  'the slider still, five points a frame': { frame: (k, t) => [0, 1, 2, 3, 4].map((j) => [t + (j * DT) / 4, k || j ? 1 : 0]), most: 1.3 },
};
function frames(way, more) {
  let r = first, steps = 0;
  const ends = [];
  for (let k = 0; k < N; k++) {
    r = dev.advance({ from: r, to: t0 + (k + 1) * DT, V: { left: wave(way.frame(k, r.time)) }, promise: false, ...num, ...more });
    assert.ok(r.ok, r.reason);
    steps += r.diagnostics.accepted + r.diagnostics.rejected; ends.push(r.terminals.left.current);
  }
  return { steps, ends };
}
for (const [name, way] of Object.entries(WAYS)) {
  test(`${name}: frames cost about what one call does, and read as a tight run`, () => {
    const all = Array.from({ length: N }, (_, k) => way.frame(k, t0 + k * DT).slice(k ? 1 : 0)).flat();
    const one = dev.advance({ from: first, to: t0 + N * DT, V: { left: wave(all) }, promise: false, ...num });
    assert.ok(one.ok, one.reason);
    const { steps, ends } = frames(way), tight = frames(way, { rtol: 2e-5 }).ends, most = Math.max(...tight.map(Math.abs));
    const whole = one.diagnostics.accepted + one.diagnostics.rejected;
    assert.ok(steps <= way.most * whole, `${steps} steps in ${N} frames, ${whole} in one call`);
    ends.forEach((I, k) => assert.ok(Math.abs(I - tight[k]) <= 3e-3 * Math.max(Math.abs(tight[k]), 0.1 * most), `frame ${k}: ${I} against ${tight[k]}`));
  });
}

test('points the drive goes straight through are no knots: the same steps to the same place', () => {
  const bare = { t: [t0, t0 + 0.01, t0 + 0.05], values: [0, 0.8, 0.8] };
  const full = { t: [t0, t0 + 0.0025, t0 + 0.005, t0 + 0.01, t0 + 0.02, t0 + 0.03, t0 + 0.05], values: [0, 0.2, 0.4, 0.8, 0.8, 0.8, 0.8] };
  const [a, b] = [bare, full].map((left) => dev.advance({ from: first, to: t0 + 0.05, V: { left }, promise: false, ...num }));
  assert.ok(a.ok && b.ok, a.reason ?? b.reason);
  assert.equal(b.diagnostics.accepted, a.diagnostics.accepted);
  a.state.u.forEach((u, j) => assert.ok(Math.abs(u + a.state.uLo[j] - b.state.u[j] - b.state.uLo[j]) < 1e-9, `${a.state.u[j]} against ${b.state.u[j]}`));
  // (and a corner is one: the step is cut to end there)
  const bent = dev.advance({ from: first, to: t0 + 0.05, V: { left: { ...full, values: [0, 0.2, 0.4, 0.8, 0.8, 0.7, 0.8] } }, promise: false, ...num });
  assert.notEqual(bent.diagnostics.accepted, dev.advance({ from: first, to: t0 + 0.05, V: { left: full }, promise: false, ...num }).diagnostics.accepted);
});

test('under the promise, a slider\'s ramps a frame go on, though their tables end a tick of the clock before the frame does', () => {
  // (salt between two blocking plates. Its fifth frame reads a current mid-decay and reruns, and hands its careful steps
  // on: each swing then added to their count, 5,000 steps a frame by the tenth, where this takes some 700; and at the
  // twelfth, whose last point is 2.7e-20 s short of to, they were refused inside that tick)
  const plate = { V: 0, capacitance: { C: 0.2, zeroCharge: 0 }, species: { 'Na+': 'blocked', 'Cl-': 'blocked' } }, dt = 2e-5;
  const cell = compile({ T: 298.15, library: [aqueous(['Na+', 'Cl-'])], regions: [{ name: 'water', material: 'water', length: 1e-5, c0: { 'Na+': 100, 'Cl-': 100 } }], contacts: { left: plate, right: plate }, grid: { hmin: 3e-10, hmax: 5e-7 } });
  const at = (k) => 0.2 * Math.sin((2 * Math.PI * k) / 20);
  let r = cell.solve(), reran = 0, steps = 0, short = 0;
  for (let k = 0; k < 14; k++) {
    const a = r.time ?? 0, to = (k + 1) * dt;
    if (a + dt < to) short++;
    r = cell.advance({ from: r, to, V: { right: { t: [a, a + dt / 4, a + dt], values: [at(k), at(k + 1), at(k + 1)] } }, numerics: { maxAttempts: 2e4 } });
    assert.ok(r.ok, `frame ${k}: ${r.reason}`);
    reran += !!r.diagnostics.rerun; steps = Math.max(steps, k > 5 ? r.diagnostics.accepted : 0);
  }
  assert.ok(reran >= 1 && r.state.carried.capped && short >= 1, `${reran} reruns, ${short} tables short`);
  assert.ok(steps < 1500, `${steps} steps in a frame`);
});

test('a run that falls behind its page says so, by either clock, and a long call in slices does not', () => {
  // (a budget of 0 ms: one step a frame, on any machine)
  const said = (ends, budgetMs, n = 14, from = first) => {
    let r = from;
    const at = [];
    for (let k = 0; k < n; k++) {
      r = dev.advance({ from: r, to: ends(k, r.time), V: { left: { t: [0, 1e-4, 2e-4], values: [0, 0.5, 0], repeat: true } }, promise: false, budgetMs, ...num });
      assert.ok(r.ok, r.reason);
      if (r.warnings.some((w) => w.code === 'advance.behind')) at.push(k);
    }
    return { r, at };
  };
  const counted = said((k, t) => t + 10, 0), clock = said((k) => t0 + 10 * (k + 1), 0);
  for (const { r, at } of [counted, clock]) {
    assert.deepEqual(at, [10, 11, 12, 13], 'after ten such frames in a row');
    assert.match(statusLine(r), /The run is going at (under 0\.1|about \S+)% of the speed the page asks for, /);
    const w = r.warnings.find((x) => x.code === 'advance.behind');
    assert.ok(w.speed < 0.1 && w.by > 0 && w.frames === at.at(-1), JSON.stringify(w));
  }
  assert.deepEqual(said(() => t0 + 100, 0).at, [], 'one end, in slices');
  assert.deepEqual(said((k, t) => t + 1e-5, 1e5).at, [], 'frames that reach their ends');
  // (a page's clock stops at the run's end, Math.min(end, …), with the run still far behind: it goes on saying so, at the
  // share it had, until the run is there; and a run that then goes on at the pace asked says nothing)
  const capped = said((k) => Math.min(t0 + 120, t0 + 10 * (k + 1)), 0, 30), shares = capped.r.warnings.find((w) => w.code === 'advance.behind');
  assert.deepEqual(capped.at, Array.from({ length: 20 }, (_, k) => 10 + k));
  assert.ok(shares.frames === 29 && shares.speed < 0.1, JSON.stringify(shares));
  // (an end asked again before the count is full is a call in slices, whatever came before)
  assert.deepEqual(said((k) => t0 + 10 * (k < 6 ? k + 1 : 7), 0, 30).at, []);
  // (one frame that gets there begins the count again; another clock goes on with it)
  const caught = dev.advance({ from: counted.r, by: 1e-6, promise: false, ...num });
  assert.equal(said((k, t) => t + 10, 0, 1, caught).at.length, 0);
  assert.equal(said((k, t) => t + 10, 0, 1, retime(counted.r, 0)).at.length, 1);
});

// (an electrode's step to 0.5 V past rest, 10 ms of it played over a second, 60 frames, each one's budget 10 looks at a clock
// that counts them. It's behind for its first frames, whose steps are of nanoseconds, and there on time: nothing is slow.
// A page that asks each frame for what the last one ran, w.by, has reached 1 ms by its 600th)
test('a run just past a jump is behind for a moment and there on time: its line blames no computer, and its fix lets it go on', (t) => {
  let looks = 0;
  t.mock.method(performance, 'now', () => (looks += 1));
  const bulk = { 'H+': 500, 'Cl-': 535, 'Fe3+': 5, 'Fe2+': 10 }, cell = compile({ T: 298.15, library: [aqueous(['H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 2e-5, c0: bulk }], interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 0.05 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: bath(bulk, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 1e-8, hmax: 5e-7 } });
  const rest = cell.solve({ I: { left: 0 } }), V = { left: rest.terminals.left.V }, held = cell.solve({ V }), jump = { V: { left: V.left + 0.5 } }, FRAMES = 60, end = 0.01;
  const said = [];
  let r = held;
  for (let k = 1; k <= FRAMES; k++) {
    r = cell.advance({ from: r, to: (end * k) / FRAMES, ...jump, promise: false, budgetMs: 10 });
    assert.ok(r.ok, r.reason);
    for (const w of r.warnings) if (w.code === 'advance.behind') said.push({ k, w });
  }
  assert.ok(said.length >= 5 && said.at(-1).k < FRAMES / 2, said.map((x) => x.k).join());
  assert.ok(r.done !== false && Math.abs(r.time / end - 1) < 1e-9, `${r.time} s of ${end}`);
  for (const { w } of said) {
    assert.doesNotMatch(w.message, /computer|can't/);
    assert.match(w.fix, /^Let it go on: /);
    assert.doesNotMatch(w.fix, /\bby\b/);
  }
});

// (a budget that runs out just after a step was turned back ends the frame on the step before it: that step's currents, not the turned-back one's.
// The clock a budget reads is a counter here, so that it stops among the same steps on any machine)
test('a frame says the current that flows at its end, wherever its budget stopped it', (t) => {
  let reads = 0;
  t.mock.method(performance, 'now', () => (reads += 0.5));
  const diode = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 0.166 }, { name: 'p', material: 'Si', length: 1e-6, acceptors: 0.0166 }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ I: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }], grid: { hmin: 2e-9, hmax: 4e-8 } });
  const frame = 1e-8, P = 3 * frame, hi = 100, given = (at) => { const x = at % P; return x < P / 4 ? (4 * hi * x) / P : x < (3 * P) / 4 ? hi - (2 * hi * (x - P / 4)) / P : 0; };
  let s = diode.solve(), turned = 0;
  for (let n = 0; n < 60; n++) {
    const r = diode.advance({ from: s, to: (Math.floor(s.time / frame + 1e-6) + 1) * frame, I: { right: { t: [0, P / 4, (3 * P) / 4, P], values: [0, hi, 0, 0], repeat: true } }, promise: false, budgetMs: 1 });
    assert.ok(r.ok, r.reason);
    if (!r.done && r.diagnostics.rejected) turned++;
    assert.ok(Math.abs(r.terminals.right.current - given(r.time)) < 1e-6 * hi, `frame ${n}, t = ${r.time} s: ${r.terminals.right.current} A/m², given ${given(r.time)}`);
    s = r;
  }
  assert.ok(turned > 3, `${turned} frames ended after a step turned back`);
});

test('a load alone keeps the source, on a terminal held at its voltage or behind another load', () => {
  const R = 1e-2, dev = compile({ T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'w', material: 'water', length: 1e-5, c0: { 'Cl-': 100 } }],
    contacts: Object.fromEntries(['left', 'right'].map((side) => [side, ohmic({ carriers: ['Na+'], V: 0, phi: 'bulk' })])) });
  const loaded = dev.solve({ V: { right: 0.05 }, R: { right: R } }), held = dev.solve({ V: { right: 0.05 } });
  assert.ok(loaded.ok && held.ok, loaded.reason ?? held.reason);
  for (const next of [10 * R, R / 10]) {
    const both = dev.solve({ from: loaded, V: { right: 0.05 }, R: { right: next } });
    for (const alone of [dev.solve({ from: loaded, R: { right: next } }), dev.advance({ from: loaded, by: 10, R: { right: next }, promise: false })]) {
      assert.ok(Math.abs(alone.terminals.right.current / both.terminals.right.current - 1) < 1e-3, `${alone.kind}: ${alone.terminals.right.current}, ${both.terminals.right.current} with V named`);
      assert.equal(alone.state.controls.V.right, 0.05);
    }
  }
  // (taken away, the terminal is at the source; put before a terminal held at 0.05 V, that is its source)
  assert.equal(dev.solve({ from: loaded, R: { right: 0 } }).terminals.right.V, 0.05);
  const put = dev.solve({ from: held, R: { right: R } });
  assert.ok(Math.abs(put.terminals.right.current / loaded.terminals.right.current - 1) < 1e-9 && put.state.controls.V.right === 0.05, `${put.terminals.right.current}`);
});

// (a frame that ends where a step is a few of the clock's grains long starts the next on a whole one, its history that far out of step: under the
// promise, 55 times rtol off at 300 s, and nothing said)
test('a jump late on the clock, read soon after in budgeted frames, keeps the promise one call keeps', (t) => {
  t.mock.method(performance, 'now', ((reads) => () => reads++)(0));
  const diode = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 0.166 }, { name: 'p', material: 'Si', length: 1e-6, acceptors: 0.0166 }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }], grid: { hmin: 2e-9, hmax: 4e-8 } });
  const rest = diode.solve(), drive = { V: { right: 0.6 } }, want = diode.advance({ from: rest, by: 1e-10, ...drive, rtol: 1e-5 }).terminals.right.current;
  for (const clock of [30, 300]) {
    let s = retime(rest, clock), n = 0, r;
    const to = clock + 1e-10;
    do { r = diode.advance({ from: s, to, ...drive, budgetMs: 0 }); assert.ok(r.ok, r.detail); s = r; n++; } while (!r.done && n < 5000);
    assert.ok(Math.abs(r.terminals.right.current / want - 1) < 1.5e-3, `at ${clock} s: ${r.terminals.right.current} for ${want} A/m², in ${n} frames`);
  }
});
