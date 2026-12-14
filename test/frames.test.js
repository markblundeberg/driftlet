// What a frame of a page costs, and what it says when it can't keep up. A page hands each frame a waveform of its own,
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
import { aqueous, ohmic, statusLine } from '../src/kit.js';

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
    assert.match(statusLine(r), /This computer can't keep up: the run is going at (under 0\.1|about \S+)% of the speed asked for\./);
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
