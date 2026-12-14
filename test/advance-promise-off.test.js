// advance's promise: false (a demo's explicit choice): per-step control at rtol, as 1.x's pages ran, the
// currents from the steps' ledger, each record time inside a step read from the step's interpolant (its
// steps the unrecorded call's), no carried error, no state reading, no rerun, and no claim on the error
// past each step's. Its tier is what it measures, below. It is never silent: the result says
// diagnostics.promise 'off', and currentError and voltageError are absent, not NaN. Its state is a start
// for a promised call, as a solve's is: the promise begins there, said by diagnostics.start 'unpromised'.
// A default call is the promise's, unchanged by the option's existence.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { advance, stepWatch } from '../src/advance.js';
import { compile as compileFacade } from '../src/index.js';
import { ohmic, pulse, semiconductor, triangle, units } from '../src/kit.js';
import { axonDef } from './api-fixtures.js';
import { cvCell, sweep } from './cv-fixtures.js';
import * as fx from './slice-fixtures.js';

const same = (a, b) => a.length === b.length && a.every((x, k) => Object.is(x, b[k]));

test('promise: false says so: diagnostics.promise \'off\', no currentError or voltageError, no currentPromise, its state unpromised', () => {
  // a voltage-held diode, recorded, and the axon fixture held at a current (its V an unknown)
  const diode = compile(fx.diode({ Va: 0.3 })), d0 = solve(diode, null, { V: { left: 0.3 } });
  assert.ok(d0.ok, d0.reason);
  const r = advance(diode, { ...d0.state, time: 0 }, { V: { left: 0.32 } }, { t1: 1e-7, record: { every: 1e-8 }, promise: false });
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.promise, 'off');
  assert.equal(r.diagnostics.currentPromise, undefined);
  assert.equal(r.diagnostics.landingReadings, undefined, 'no state reading at a landing');
  for (const [name, t] of Object.entries(r.state.terminals)) {
    assert.ok(!('currentError' in t) && !('voltageError' in t), `${name}: ${Object.keys(t).join(', ')}`);
    assert.ok(Number.isFinite(t.current) && t.current === t.ledger.current, `${name}: the ledger's current`);
  }
  for (const [name, t] of Object.entries(r.trace.terminals)) {
    assert.ok(!('currentError' in t) && !('currentResolution' in t), `trace ${name}: ${Object.keys(t).join(', ')}`);
    assert.equal(t.current.length, r.trace.t.length);
  }
  assert.deepEqual(r.state.carried, { unpromised: true });
  // the default call, from the same state: its estimates there
  const p = advance(diode, { ...d0.state, time: 0 }, { V: { left: 0.32 } }, { t1: 1e-7, record: { every: 1e-8 } });
  assert.ok(p.ok && p.diagnostics.promise === undefined && p.diagnostics.currentPromise && Number.isFinite(p.state.terminals.left.currentError), p.reason);
  // the axon at a held current, through the facade: no voltageError on its unknown V either, and per-step
  // control named otherwise refused
  const dev = compileFacade(axonDef({ mirrored: false })), rest = dev.solve();
  const ax = dev.advance({ from: rest, by: 3e-3, I: { right: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(20) }) }, record: { every: 0.1e-3 }, promise: false });
  assert.ok(ax.ok, ax.reason);
  assert.equal(ax.diagnostics.promise, 'off');
  for (const name of dev.terminals) {
    assert.ok(ax.terminals[name].currentError === undefined && ax.terminals[name].voltageError === undefined, `${name}: ${Object.keys(ax.terminals[name]).join(', ')}`);
    assert.ok(!('currentError' in ax.trace.terminals[name]), `trace ${name}`);
  }
  assert.throws(() => dev.advance({ from: rest, by: 1e-3, promise: 'no' }), /promise is true .* or false/);
  const g = dev.advance({ from: rest, by: 1e-3, promise: false, numerics: { errorControl: 'global' } });
  assert.ok(!g.ok && /promise: false steps under per-step control/.test(g.reason), g.reason);
});

test('promise: true is the default to the bit: the option\'s existence leaves a default call as it was', () => {
  for (const [name, def, c, step, span] of [['diode', fx.diode({ Va: 0.3 }), { V: { left: 0.3 } }, { V: { left: 0.32 } }, 1e-7],
    ['salt cell', fx.salt({ V: 0.1 }), { V: { right: 0.1 } }, { V: { right: 0.11 } }, 1e-6]]) {
    const m = compile(def), s = solve(m, null, c);
    assert.ok(s.ok, `${name}: ${s.reason}`);
    const a = advance(m, { ...s.state, time: 0 }, step, { t1: span, record: { every: span / 10 } });
    const b = advance(m, { ...s.state, time: 0 }, step, { t1: span, record: { every: span / 10 }, promise: true });
    assert.ok(a.ok && b.ok, `${name}: ${a.reason} ${b.reason}`);
    assert.ok(same(a.state.u, b.state.u) && same(a.state.uLo, b.state.uLo), `${name}: the state`);
    for (const t of Object.keys(a.trace.terminals)) {
      for (const k of ['current', 'currentError', 'currentResolution', 'V']) assert.ok(same(a.trace.terminals[t][k], b.trace.terminals[t][k]), `${name}: trace ${t}.${k}`);
    }
    assert.deepEqual(b.diagnostics, a.diagnostics, `${name}: the diagnostics`);
  }
});

// (each accepted step's end, stepWatch: the times the trace's interpolants span)
function watched(call) {
  stepWatch.ends = [];
  try { return [call(), stepWatch.ends]; } finally { stepWatch.ends = null; }
}

function paced(run, start, times, recordsPerFrame, read) {
  let from = start, steps = 0;
  const values = [];
  for (let k = 0; k < times.length; k += recordsPerFrame) {
    const records = times.slice(k, k + recordsPerFrame);
    from = run(from, records);
    assert.ok(from.ok, from.reason);
    // (each frame's row 0 is its start, the frame before's end: left out, as a joined curve takes it)
    assert.deepEqual(from.trace.t.slice(1), records);
    steps += from.diagnostics.accepted;
    values.push(...read(from).slice(1));
  }
  return { steps, values };
}

const maxDifference = (a, b) => Math.max(...a.map((x, k) => Math.abs(x - b[k])));
// The interpolant a record time inside a step is read from, rebuilt here from the same call's values at its
// step ends (a call recorded at exactly those times lands on them, its steps unchanged): ends are the step
// ends, y(j) a value there (y(−1) the start's), bdf2(j) whether step j (from ends[j − 1] to ends[j]) took
// BDF2's formula. A BDF2 step's is the quadratic through t_{n−1}, t_n, t_{n+1}; a BE step's the line.
function interpolant(ends, t0, j, bdf2) {
  const a = j > 0 ? ends[j - 1] : t0, b = ends[j], h = b - a, p = j > 1 ? ends[j - 2] : t0, hp = a - p;
  return (t, y) => {
    const s = t - a;
    if (!bdf2(j)) return { value: y(j - 1) + ((y(j) - y(j - 1)) * s) / h, slope: (y(j) - y(j - 1)) / h };
    const w0 = (s * (s - h)) / (hp * (hp + h)), w1 = -((s + hp) * (s - h)) / (hp * h), w2 = (s * (s + hp)) / (h * (h + hp));
    const d0 = (2 * s - h) / (hp * (hp + h)), d1 = -(2 * s + hp - h) / (hp * h), d2 = (2 * s + hp) / (h * (h + hp));
    return { value: w0 * y(j - 2) + w1 * y(j - 1) + w2 * y(j), slope: d0 * y(j - 2) + d1 * y(j - 1) + d2 * y(j) };
  };
}
// (the step whose span (ends[j − 1], ends[j]] holds t)
const stepOf = (ends, t) => { let j = 0; while (ends[j] < t) j++; return j; };
// (BDF2's formula where the step has one before it, not across a breakpoint or a jump, at a ratio within
// its bound of 2: advance's bdf2Ratio, whose slack is ulps)
const bdf2Where = (ends, t0, breaks) => (j) => {
  if (j < 1) return false;
  const a = ends[j - 1], p = j > 1 ? ends[j - 2] : t0;
  return !breaks.includes(a) && ends[j] - a <= 2 * (a - p) * (1 + 1e-9);
};

let cv = null;
function cvRuns() {
  if (cv) return cv;
  const nu = 0.1, every = 1e-3 / nu, m = compile(cvCell()), sw = sweep(nu), start = solve(m, null, { V: { left: sw.from } });
  assert.ok(start.ok, start.reason);
  const run = (o) => advance(m, start.state, sw.drive, { t1: sw.period, breakpoints: sw.breakpoints, ...o });
  const [bare, ends] = watched(() => run({ promise: false }));
  const [off, offEnds] = watched(() => run({ promise: false, record: { every } }));
  const [atEnds, atEndsEnds] = watched(() => run({ promise: false, record: { at: ends } }));
  for (const r of [bare, off, atEnds]) assert.ok(r.ok, r.reason);
  cv = { m, start: start.state, sw, run, bare, ends, off, offEnds, atEnds, atEndsEnds };
  return cv;
}

test('promise: false reads a record time inside a step from the step\'s interpolant: the steps are the unrecorded call\'s to the bit', () => {
  // The Fe CV recorded every mV: its steps, each step's end and the state at the call's end, are the
  // unrecorded call's to the bit (before, each record time cut a step: 1,292 steps where unrecorded it
  // took 493), and so are those of the same call recorded at exactly its step ends, each landed on
  const { bare, ends, off, offEnds, atEnds, atEndsEnds } = cvRuns();
  assert.ok(same(offEnds, ends) && same(atEndsEnds, ends), `${offEnds.length} and ${atEndsEnds.length} steps against ${ends.length}`);
  for (const r of [off, atEnds]) assert.ok(same(r.state.u, bare.state.u) && same(r.state.uLo, bare.state.uLo), 'the state at the end');
  assert.equal(off.diagnostics.accepted, bare.diagnostics.accepted);
  assert.ok(off.diagnostics.denseRecords >= 1190, `${off.diagnostics.denseRecords} of 1,200 record times read inside a step`);
  assert.ok(same(atEnds.trace.t.slice(1), ends) && atEnds.diagnostics.denseRecords === undefined, 'recorded at its step ends: each landed on');
});

test('promise: false\'s record times are the step\'s interpolant through the step ends: BDF2\'s quadratic, BE\'s line, the current its slope', () => {
  // The reference: the same call recorded at exactly its step ends (above, the steps unchanged), its passed
  // charge there the steps' own, and the interpolant rebuilt from those values alone. A record time on a
  // step end is that end's values to the bit; one inside a step is the interpolant through the step ends:
  // the passed charge the quadratic through t_{n−1}, t_n, t_{n+1} for a BDF2 step (the line for a BE step: the
  // call's first, the one after the vertex), the current its slope. And the slope at a BDF2 step's end is
  // the current the step reports there (h·I = a·ΔQ − b·ΔQ_prev is BDF2's derivative of that quadratic), so
  // passed and current are one curve. (A linear interpolant on BDF2 steps, or one off by a step, misses this
  // by ~1e-2 A/m²; the bound here is 1e-9 of the peak, rounding.)
  const { sw, ends, off, atEnds } = cvRuns();
  // (each trace's row 0 is the call's start, t0, passed 0: the interpolants' y(−1); left out of the step ends')
  const P = atEnds.trace.terminals.left.passed.slice(1), I = atEnds.trace.terminals.left.current.slice(1), y = (j) => (j < 0 ? 0 : P[j]);
  assert.equal(off.trace.terminals.left.passed[0], 0);
  const bdf2 = bdf2Where(ends, 0, sw.breakpoints), peak = Math.max(...I.map(Math.abs)), tol = 1e-9 * peak;
  let inside = 0, onEnd = 0, worstI = 0, worstP = 0, worstEnd = 0;
  off.trace.t.forEach((t, k) => {
    if (k === 0) return;
    const j = stepOf(ends, t), D = off.trace.terminals.left;
    if (ends[j] === t) {
      onEnd++;
      assert.ok(Object.is(D.current[k], I[j]) && Object.is(D.passed[k], P[j]) && Object.is(D.V[k], atEnds.trace.terminals.left.V[j + 1]), `t = ${t}: the step end's values`);
      return;
    }
    inside++;
    const f = interpolant(ends, 0, j, bdf2)(t, y);
    worstI = Math.max(worstI, Math.abs(D.current[k] - f.slope));
    worstP = Math.max(worstP, Math.abs(D.passed[k] - f.value));
    assert.ok(Math.abs(D.V[k] - sw.drive(t).V.left) <= 4 * Number.EPSILON * Math.abs(sw.drive(t).V.left), `t = ${t}: a held terminal reads its drive (to its thermal units' rounding)`);
  });
  assert.ok(inside > 1000 && onEnd >= 1, `${inside} inside, ${onEnd} on a step end`);
  assert.ok(worstI <= tol, `the current ${worstI} A/m² from the interpolant's slope`);
  assert.ok(worstP <= 1e-12 * Math.max(...P.map(Math.abs)), `passed ${worstP} C/m² from the interpolant`);
  // the slope at each BDF2 step's end, the step's own current there
  ends.forEach((b, j) => { if (bdf2(j)) worstEnd = Math.max(worstEnd, Math.abs(interpolant(ends, 0, j, bdf2)(b, y).slope - I[j])); });
  assert.ok(worstEnd <= tol, `a BDF2 step's slope at its end ${worstEnd} A/m² from its current`);
});

test('promise: false on the axon: a V that is an unknown is read from the quadratic through the three states, and the steps are the unrecorded call\'s', () => {
  // The axon held at a current (its right terminal's V an unknown), recorded every 0.05 ms, through the
  // facade: its steps the unrecorded call's, and each V inside a step the interpolant through the same call's
  // V at its step ends (the steps after each of the pulse's jumps, whose start is the jump's projection and
  // not the step end before it, are left out: the reference has the V before the jump)
  const dev = compileFacade(axonDef({ mirrored: false })), rest = dev.solve(), jumps = [1e-3, 2e-3];
  const call = (o) => dev.advance({ from: rest, by: 15e-3, I: { right: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(20) }) }, promise: false, ...o });
  const [bare, ends] = watched(() => call({})), [off, offEnds] = watched(() => call({ record: { every: 0.05e-3 } }));
  const [atEnds, atEndsEnds] = watched(() => call({ record: { times: ends } }));
  for (const r of [bare, off, atEnds]) assert.ok(r.ok, r.reason);
  assert.ok(same(offEnds, ends) && same(atEndsEnds, ends), `${offEnds.length} and ${atEndsEnds.length} steps against ${ends.length}`);
  assert.equal(off.diagnostics.accepted, bare.diagnostics.accepted);
  const V = atEnds.trace.terminals.right.V.slice(1), y = (j) => V[j], bdf2 = bdf2Where(ends, 0, jumps);
  let checked = 0, worst = 0;
  off.trace.t.forEach((t, k) => {
    if (k === 0) return; // (the call's start)
    const j = stepOf(ends, t), v = off.trace.terminals.right.V[k];
    if (ends[j] === t) { assert.ok(Object.is(v, V[j]), `t = ${t}: the step end's V`); return; }
    const a = j > 0 ? ends[j - 1] : 0, p = j > 1 ? ends[j - 2] : 0;
    if (j < 1 || jumps.includes(a) || (bdf2(j) && (j < 2 || jumps.includes(p)))) return;
    checked++;
    worst = Math.max(worst, Math.abs(v - interpolant(ends, 0, j, bdf2)(t, y).value));
  });
  assert.ok(checked > 250, `${checked} record times checked`);
  assert.ok(worst <= 1e-12, `V ${worst} V from the interpolant`);
});

// record.probes under promise: false read the step's interpolated state, as the terminals' V does (before,
// a probe landed on every record time: a diffusion cell recorded 1000 times took 1023 steps with one probe
// against 78 without, demo-f8's finding 3). The axon of the test above, probed at a node inside it: its φ
// and a gate's fraction, unknowns both, are the quadratic through the three states (the line at a BE
// step), and its K⁺ concentration the exponential of its level's, c = e^ζ; and the steps are the
// unprobed call's. (The steps after each of the pulse's jumps are left out, as above.)
test('promise: false reads record.probes from the step\'s interpolated state: its φ, c and a gate between the steps, and the steps the unprobed call\'s', () => {
  const dev = compileFacade(axonDef({ mirrored: false })), rest = dev.solve(), jumps = [1e-3, 2e-3];
  const g = rest.region.lastIndexOf(rest.region.at(-1)) - 5, x = rest.x[g];
  const probes = [{ x, quantity: 'phi' }, { x, species: 'K+' }, { interface: 'out|in', gate: 'n' }];
  const call = (o) => dev.advance({ from: rest, by: 15e-3, I: { right: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(20) }) }, promise: false, ...o });
  const [bare, ends] = watched(() => call({})), [off, offEnds] = watched(() => call({ record: { every: 0.05e-3, probes } }));
  const [atEnds] = watched(() => call({ record: { times: ends, probes } }));
  for (const r of [bare, off, atEnds]) assert.ok(r.ok, r.reason);
  assert.ok(same(offEnds, ends), `${offEnds.length} steps against ${ends.length}`);
  assert.ok(off.diagnostics.denseRecords > 250, `${off.diagnostics.denseRecords} record times read inside a step`);
  const bdf2 = bdf2Where(ends, 0, jumps), [phiE, cE, nE] = atEnds.trace.probes, [phiD, cD, nD] = off.trace.probes;
  // (y(j): the value at step end j; y(−1) the start's, each trace's row 0)
  const at = (arr, f = (v) => v) => (j) => f(arr[j + 1]);
  let checked = 0, worst = [0, 0, 0];
  off.trace.t.forEach((t, k) => {
    if (k === 0) return;
    const j = stepOf(ends, t), a = j > 0 ? ends[j - 1] : 0, p = j > 1 ? ends[j - 2] : 0;
    if (ends[j] === t) { assert.ok(Object.is(phiD[k], phiE[j + 1]) && Object.is(cD[k], cE[j + 1]) && Object.is(nD[k], nE[j + 1]), `t = ${t}: the step end's readings`); return; }
    if (j < 1 || jumps.includes(a) || (bdf2(j) && (j < 2 || jumps.includes(p)))) return;
    checked++;
    const f = interpolant(ends, 0, j, bdf2);
    worst = [Math.abs(phiD[k] - f(t, at(phiE)).value), Math.abs(cD[k] / Math.exp(f(t, at(cE, Math.log)).value) - 1), Math.abs(nD[k] - f(t, at(nE)).value)].map((d, q) => Math.max(d, worst[q]));
  });
  assert.ok(checked > 250, `${checked} record times checked`);
  assert.ok(worst[0] <= 1e-12 && worst[1] <= 1e-12 && worst[2] <= 1e-12, `φ ${worst[0]} V, c ${worst[1]} relative, n ${worst[2]} from the interpolant`);
});

// A face tie's flux read inside a step (a probe { interface, flux } of a species tied across a Donnan face):
// a step's rate, as the current is, read on the line from the step before's to the step's own (its own alone
// at a BE step). Two strictly neutral NaCl solutions of different materials and a 10 mV ramp at the right
// (donnan.test's Ohm's-law device): the probe inside each step against that line through the same call's
// readings at its step ends, a held level the drive's at its time; and the steps the unprobed call's.
test('promise: false reads a face tie\'s flux inside a step on the line between the steps\' own, and a held level at the drive\'s time', () => {
  const T = 298.15, salt = [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }];
  const nacl = (c) => ({ bath: { c: { 'Na+': c, 'Cl-': c }, reference: 'Cl-' }, V: 0 });
  const dev = compileFacade({
    T, species: salt,
    materials: { w1: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } }, w2: { epsr: 0, species: { 'Na+': { D: 0.5e-9, mu0: 3000 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    regions: [{ name: 'one', material: 'w1', length: 1e-6 }, { name: 'two', material: 'w2', length: 1e-6 }],
    contacts: { left: nacl(10), right: nacl(10 * Math.exp(-3000 / (2 * 8.314462618 * T))) },
    grid: { hmin: 2e-9, hmax: 50e-9 },
  });
  const rest = dev.solve();
  assert.equal(rest.ok, true, rest.reason);
  const probes = [{ interface: 'one|two', flux: 'Na+' }, { x: 2e-6, species: 'Cl-', quantity: 'V' }], ramp = { t: [0, 2e-4], values: [0, 0.01] };
  const call = (o) => dev.advance({ from: rest, by: 2e-4, V: { right: ramp }, promise: false, ...o });
  const [bare, ends] = watched(() => call({})), [off, offEnds] = watched(() => call({ record: { every: 2e-6, probes } }));
  const [atEnds] = watched(() => call({ record: { times: ends, probes } }));
  for (const r of [bare, off, atEnds]) assert.ok(r.ok, r.reason);
  assert.ok(same(offEnds, ends), `${offEnds.length} steps against ${ends.length}`);
  const bdf2 = bdf2Where(ends, 0, [0]), J = atEnds.trace.probes[0], D = off.trace.probes[0], scale = Math.max(...J.map(Math.abs));
  let checked = 0, worst = 0, held = 0;
  off.trace.t.forEach((t, k) => {
    if (k === 0) return;
    // (the right bath's Cl⁻, its reference: its voltage the drive's at the time)
    held = Math.max(held, Math.abs(off.trace.probes[1][k] - (0.01 * t) / 2e-4));
    const j = stepOf(ends, t);
    if (ends[j] === t || j < 1) return;
    const a = ends[j - 1], h = ends[j] - a, line = bdf2(j) ? J[j] + ((J[j + 1] - J[j]) * (t - a)) / h : J[j + 1];
    checked++;
    worst = Math.max(worst, Math.abs(D[k] - line));
  });
  assert.ok(checked > 50 && scale > 0, `${checked} record times checked`);
  assert.ok(worst <= 1e-12 * scale, `the tie's flux ${worst} from the line, ${scale} at most`);
  assert.ok(held <= 1e-15, `the held Cl⁻ voltage ${held} V from the drive`);
});

test('promise: false\'s tier on the Fe CV: per-step control at rtol, read between its steps, within 1.0e-3 of the peak of the promised trace', () => {
  // What it measures (not a bar the record spacing holds up: the steps are the unrecorded call's, 493 for the
  // cycle at rtol 1e-3): the trace recorded every mV within 2.34e-2 A/m² of the promised one, 1.03e-3 of the
  // 22.66 A/m² peak, at 6.01 s, the first record time past the vertex (a knot, where the steps restart
  // with BE: that step's current is its mean, read flat across it; 2.33e-2 from a run at rtol 1e-7). Away
  // from the vertex the steps' own error, within 1.5e-2 at their ends. The bound is 1.25× what's measured.
  // 1.x's pages ran its tol 1e-3, no dtMax, at its 193 steps' ends: within 9.8e-2 of its own 0.03 mV run,
  // 4.3e-3 of the peak (2.0/frame-speed). Recorded every mV and landed on, as before, it read 2.3e-6 off the
  // promised trace in 1,292 steps: both calls held to the same 1 mV steps.
  const { run, off, bare } = cvRuns();
  const promised = run({ record: { every: 1e-3 / 0.1 } });
  assert.ok(promised.ok, promised.reason);
  assert.equal(off.diagnostics.promise, 'off');
  const Ip = promised.trace.terminals.left.current, Io = off.trace.terminals.left.current;
  assert.ok(same(promised.trace.t, off.trace.t) && Ip.length === 1201, 'the same record times');
  const peak = Math.max(...Ip);
  let worst = 0, at = 0;
  for (let k = 0; k < Ip.length; k++) { const d = Math.abs(Io[k] - Ip[k]); if (d > worst) { worst = d; at = promised.trace.t[k]; } }
  assert.ok(worst <= 2.9e-2, `max |ΔI| ${worst} A/m² at ${at} s, ${(worst / peak).toExponential(2)} of the peak ${peak}`);
  assert.equal(off.diagnostics.accepted, bare.diagnostics.accepted);
  assert.ok(off.diagnostics.accepted < 520, `${off.diagnostics.accepted} steps`);
});

test('paced frames on the Fe CV follow one call with comparable step counts', () => {
  const { m, start, sw, off } = cvRuns();
  const run = (from, at) => advance(m, from, sw.drive, { t1: at.at(-1), record: { at }, breakpoints: sw.breakpoints, linearDrive: true, promise: false });
  const { steps, values } = paced((from, at) => run(from.state ?? from, at), start, off.trace.t.slice(1), 6, (r) => r.trace.terminals.left.current);
  const error = maxDifference(values, off.trace.terminals.left.current.slice(1));
  assert.ok(error <= 2.9e-2, `${error} A/m² against one call`);
  assert.ok(steps <= 1.3 * off.diagnostics.accepted, `${steps} paced steps against ${off.diagnostics.accepted}`);
});

test('paced 2 mV CV frames reuse the proposal mid-sweep', () => {
  const m = compile(cvCell()), sw = sweep(), start = solve(m, null, { V: { left: sw.from } });
  assert.ok(start.ok, start.reason);
  const opts = { breakpoints: sw.breakpoints, linearDrive: true, promise: false };
  let r = advance(m, start.state, sw.drive, { ...opts, t1: 2 });
  assert.ok(r.ok, r.reason);
  const steps = [];
  for (let k = 0; k < 10; k++) {
    const t1 = r.state.time + 0.02;
    r = advance(m, r.state, sw.drive, { ...opts, t1, record: { every: 0.01 } });
    assert.ok(r.ok, r.reason);
    steps.push(r.diagnostics.accepted);
    assert.equal(r.trace.t.length, 3);
    if (r.diagnostics.accepted === 1) assert.equal(r.diagnostics.denseRecords, 1);
  }
  assert.ok(steps.every((n) => n <= 2), `steps per frame: ${steps.join(', ')}`);
});

test('promise: false: a frame that continues its state takes row 0 from it, the last row of the frame before, at no factorization; a frame that jumps reads it', () => {
  // (the maintainer's decision, 4 Dec: reading row 0 cost a factorization a frame, the ten paced 2 mV frames
  // 70 against 60, for a row a frame loop drops. 2.0/speed-build)
  const m = compile(cvCell()), sw = sweep(), start = solve(m, null, { V: { left: sw.from } });
  assert.ok(start.ok, start.reason);
  const opts = { breakpoints: sw.breakpoints, linearDrive: true, promise: false };
  const r0 = advance(m, start.state, sw.drive, { ...opts, t1: 2 });
  assert.ok(r0.ok, r0.reason);
  const frames = (record) => {
    let r = r0, factorizations = 0;
    const out = [];
    for (let k = 0; k < 10; k++) {
      r = advance(m, r.state, sw.drive, { ...opts, t1: r.state.time + 0.02, ...(record && { record: { every: 0.01 } }) });
      assert.ok(r.ok, r.reason);
      factorizations += r.diagnostics.factorizations;
      out.push(r);
    }
    return { factorizations, out };
  };
  const recorded = frames(true), plain = frames(false);
  assert.equal(recorded.factorizations, plain.factorizations, 'row 0 costs no factorization');
  assert.equal(recorded.out[0].trace.terminals.left.current[0], r0.state.terminals.left.current, 'the first frame\'s row 0 is its state\'s current');
  for (let k = 1; k < 10; k++) assert.equal(recorded.out[k].trace.terminals.left.current[0], recorded.out[k - 1].trace.terminals.left.current.at(-1), `frame ${k}: row 0 is the frame before's last row`);
  assert.ok(same(recorded.out[9].state.u, plain.out[9].state.u) && same(recorded.out[9].state.uLo, plain.out[9].state.uLo), 'the frames recorded are the frames unrecorded to the bit');
  // A frame that starts on a jump reads row 0 there, t0⁺: the reading a call of no duration with the jump returns
  const d = compile(fx.diode({ Va: 0.3 })), hold = solve(d, null, { V: { left: 0.3 } });
  assert.ok(hold.ok, hold.reason);
  const held = advance(d, hold.state, { V: { left: 0.3 } }, { t1: 1e-9, promise: false });
  assert.ok(held.ok, held.reason);
  const jumped = advance(d, held.state, { V: { left: 0.32 } }, { t1: 2e-9, record: { every: 1e-9 }, promise: false });
  const instant = advance(d, held.state, { V: { left: 0.32 } }, { t1: 1e-9, promise: false });
  assert.ok(jumped.ok && instant.ok, `${jumped.reason} ${instant.reason}`);
  const I0 = jumped.trace.terminals.left.current[0];
  assert.notEqual(I0, held.state.terminals.left.current, 'not the stored current: the jump is drawn');
  assert.equal(I0, instant.state.terminals.left.current, 'the reading at t0⁺');
});

test('paced frames restart on a drive jump even with a large next step', () => {
  const m = compile(fx.diode({ Va: 0.3 })), hold = { V: { left: 0.3 } };
  const start = solve(m, null, hold);
  assert.ok(start.ok, start.reason);
  const r = advance(m, start.state, hold, { t1: 1e-9, initialStep: 1e-7, promise: false });
  assert.ok(r.ok, r.reason);
  assert.ok(r.state.history.next >= 1e-7, 'the hold leaves a large proposal');
  const opts = { t1: r.state.time + 1e-7, promise: false };
  const continued = advance(m, r.state, hold, opts);
  assert.ok(continued.ok, continued.reason);
  assert.equal(continued.diagnostics.accepted, 1, 'the clipped trial still leaves its proposal for the next frame');
  const next = { V: { left: 0.32 } };
  const [jumped, ends] = watched(() => advance(m, r.state, next, opts));
  const [restart, restartEnds] = watched(() => advance(m, { ...r.state, history: undefined }, next, opts));
  assert.ok(jumped.ok && restart.ok, `${jumped.reason} ${restart.reason}`);
  assert.ok(same(ends, restartEnds), 'the jump uses the same steps as a restart without history');
  assert.ok(ends[0] - r.state.time < 0.01 * r.state.history.next, 'the first accepted step resolves the jump');
  assert.equal(jumped.diagnostics.rejected, restart.diagnostics.rejected);
  assert.ok(jumped.diagnostics.be >= 1);
  assert.deepEqual(jumped.state.impulses, restart.state.impulses);
  assert.ok(same(jumped.state.u, restart.state.u) && same(jumped.state.uLo, restart.state.uLo));
});

test('promise: false\'s tier on the axon\'s spike: per-step control at rtol, within 2.5 mV of the promised V_m', () => {
  // What it measures, at the default rtol 1e-3 recorded every 0.05 ms: V_m within 2.48 mV of the promised
  // trace (2.52 mV of a run at rtol 1e-7) at 2.3 ms, on the upstroke, in 175 steps, the unrecorded call's.
  // The worst sits at a step's end: the steps' own error, not the interpolant's (2.60 mV at 2.324 ms, the
  // worst over the step ends; 2.52 over the record times inside steps). At the axon page's setting (rtol
  // 1e-4, maxStep 5e-5 s): 0.43 mV in 502 steps. The bound is 1.25× what's measured. (Landed on, as
  // before: 1.19 mV in 405 steps, the record spacing capping the steps.)
  const dev = compileFacade(axonDef({ mirrored: false })), rest = dev.solve();
  const I = { right: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(20) }) };
  const run = (promise) => dev.advance({ from: rest, by: 15e-3, I, record: { every: 0.05e-3 }, ...(promise === false && { promise }) });
  const promised = run(true), off = run(false);
  assert.ok(promised.ok && off.ok, `${promised.reason} ${off.reason}`);
  assert.equal(off.diagnostics.promise, 'off');
  assert.ok(same(promised.trace.t, off.trace.t) && promised.trace.t.length === 301, 'the same record times');
  const Vm = (r) => r.trace.terminals.right.V.map((v, k) => v - r.trace.terminals.left.V[k]);
  const a = Vm(promised), b = Vm(off);
  let worst = 0;
  for (let k = 0; k < a.length; k++) worst = Math.max(worst, Math.abs(a[k] - b[k]));
  assert.ok(worst <= 3.1e-3, `max |ΔV_m| ${(worst * 1e3).toFixed(3)} mV`);
  assert.ok(off.diagnostics.accepted < 190, `${off.diagnostics.accepted} steps`);
  // Five records per frame (0.25 ms) keep both edges of the pulse on frame boundaries.
  const frames = paced((from, times) => dev.advance({ from, to: times.at(-1), I, record: { times }, promise: false }), rest, off.trace.t.slice(1), 5, Vm);
  const error = maxDifference(b.slice(1), frames.values);
  assert.ok(error <= 3.1e-3, `${error * 1e3} mV against one per-step call`);
  assert.ok(maxDifference(a.slice(1), frames.values) <= 3.1e-3, 'the frame trace also meets the promised-trace tier');
  assert.ok(frames.steps <= 1.3 * off.diagnostics.accepted, `${frames.steps} paced steps against ${off.diagnostics.accepted}`);
});

test('promise: false: a call that starts on a knot of its waveform restarts its steps there, as a call stepping across the knot does', () => {
  // A chain of frames from a triangle's vertex: a straight call to the vertex, then 40 frames each a
  // twentieth of its mean step. Inside a call a knot is a breakpoint, and the step after it is BE, no
  // BDF2 history straddling the corner; a frame that starts on the knot from the last frame's state had
  // that history across it, and its steps were rejected and shrunk: 24 rejections in the 40 frames, 220
  // steps, 134 of them in the first frame (2.0/frame-speed). Restarted there, 6 and 171: the corner itself
  // takes them, one call across the vertex taking 142 steps past it, its first 5e-15 s, which the frame finds
  // from the length the last one's had (frames.test.js). The promised call keeps its history (unchanged).
  const dev = compileFacade({ T: 300, library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: units.nm(1), hmax: units.nm(20) } });
  const period = 2e-7, V = { right: triangle({ from: 0, to: 0.4, period }) };
  const straight = dev.advance({ from: dev.solve(), to: period / 2, V, promise: false });
  assert.ok(straight.ok, straight.reason);
  const frame = period / 2 / straight.diagnostics.accepted / 20;
  let r = straight, rejected = 0, steps = 0;
  for (let k = 0; k < 40; k++) {
    r = dev.advance({ from: r, by: frame, V, promise: false });
    assert.ok(r.ok, `frame ${k}: ${r.reason}`);
    if (k === 0) assert.ok(r.diagnostics.be >= 1, `the first frame starts with BE: ${r.diagnostics.be} BE steps`);
    rejected += r.diagnostics.rejected; steps += r.diagnostics.accepted;
  }
  assert.ok(rejected <= 10 && steps + rejected < 200, `${rejected} rejections in 40 frames (${steps} steps)`);
  // where it ends, against one call from rest to the same time at rtol 1e-6
  const ref = dev.advance({ from: dev.solve(), to: r.time, V, promise: false, rtol: 1e-6 });
  assert.ok(ref.ok, ref.reason);
  const I = r.terminals.right.current, Iref = ref.terminals.right.current;
  assert.ok(Math.abs(I - Iref) <= 1e-5 * Math.abs(Iref), `${I} against ${Iref} A/m²`);
  // the promised frame from the vertex: its history carried on, as before
  const p = dev.advance({ from: dev.advance({ from: dev.solve(), to: period / 2, V }), by: frame, V });
  assert.ok(p.ok && p.diagnostics.be === 0, `${p.reason ?? ''} ${p.diagnostics.be} BE`);
});

test('a demo alternating the tiers needs no solve between: a promised call from a promise: false state begins its promise there, and says so', () => {
  const m = compile(fx.diode({ Va: 0.3 })), s0 = solve(m, null, { V: { left: 0.3 } });
  assert.ok(s0.ok, s0.reason);
  const up = { V: { left: 0.32 } }, down = { V: { left: 0.3 } };
  const a = advance(m, { ...s0.state, time: 0 }, up, { t1: 1e-7, promise: false });
  const b = advance(m, a.state, down, { t1: 2e-7 }), c = advance(m, b.state, up, { t1: 3e-7, promise: false }), d = advance(m, c.state, down, { t1: 4e-7, record: { every: 2e-8 } });
  for (const [what, r] of [['a', a], ['b', b], ['c', c], ['d', d]]) assert.ok(r.ok, `${what}: ${r.reason}`);
  // the promised calls: their promise from their start, nothing carried in, their estimates there
  for (const [what, r] of [['b', b], ['d', d]]) {
    assert.equal(r.diagnostics.start, 'unpromised', `${what}: where its promise begins`);
    assert.equal(r.diagnostics.currentPromise.carriedIn, 0, `${what}: nothing carried in`);
    assert.ok(Number.isFinite(r.state.terminals.left.currentError) && r.diagnostics.currentPromise.ratio <= 3, `${what}: ${r.diagnostics.currentPromise.ratio}`);
    assert.ok(r.state.carried.E instanceof Float64Array, `${what}: its own error carried on`);
  }
  assert.ok(d.trace.terminals.left.currentError.every(Number.isFinite), 'd: an estimate at each landing');
  // a promised call from a solve's state: no start named; and through the facade, alternating too
  assert.equal(advance(m, { ...s0.state, time: 0 }, up, { t1: 1e-7 }).diagnostics.start, undefined);
  const dev = compileFacade(axonDef({ mirrored: false })), rest = dev.solve(), I = { right: 0.2 };
  const fa = dev.advance({ from: rest, by: 1e-4, I, promise: false }), fb = dev.advance({ from: fa, by: 1e-4, I });
  assert.ok(fa.ok && fb.ok, `${fa.reason} ${fb.reason}`);
  assert.ok(fb.diagnostics.start === 'unpromised' && Number.isFinite(fb.terminals.right.voltageError), `${fb.diagnostics.start} ${fb.terminals.right.voltageError}`);
  // a lost estimate in a promised chain is a fault, not a choice: still refused by name
  const lost = advance(m, { ...b.state, carried: { lost: 'a stalled back-substitution' } }, down, { t1: 3e-7 });
  assert.ok(!lost.ok && /carries the loss on/.test(lost.reason), lost.reason);
});
