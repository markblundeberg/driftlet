// A terminal's current read from the state (state-current.js): the discrete Shockley–Ramo reading.
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { diode, chargedWell } from './slice-fixtures.js';
import { openBase } from './stability-fixtures.js';
import { feSpec } from './electrode-fixtures.js';
import { stateCurrent } from '../src2/state-current.js';
import { stepEquation } from '../src2/step-equation.js';
import { storagePlan } from '../src2/storage.js';
import { sample } from '../src2/step-newton.js';
import { evaluate } from '../src2/assemble.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };

// At a steady state ẋ = 0, so the reading is its supplies' rates alone, steady's own current; and the
// left vector is that of the step's matrix at h = 0 (stateCurrent's refresh), one factorization.
test('at a steady state the state reading is steady\'s current, at both terminals', () => {
  for (const [name, def, c] of [['forward diode', diode({ Va: 0.3 }), { V: { left: 0.3 } }], ['reverse diode', diode({ Va: -1 }), { V: { left: -1 } }],
    ['open base', openBase(), { V: { right: 0.2 } }], ['charged well', chargedWell(12), { V: { right: 0.2 } }]]) {
    const m = compile(def), s = ran(solve(m, null, c), name), want = solution(m, s.state).terminals;
    const eqn = stepEquation(m, m.drive(), storagePlan(m), { rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8 }, { conservationError: 0 });
    const sc = stateCurrent(m, eqn), x = sample(m);
    x.u.set(s.state.u); x.uLo.set(s.state.uLo); x.V.set(s.state.driveSample); evaluate(m, x.u, x.uLo, x.V, x.ws);
    assert.ok(sc.refresh(x).ok, `${name}: ${sc.state.why}`);
    const I = sc.read(x, new Float64Array(2));
    m.terminals.forEach((t, k) => assert.ok(Math.abs(I[k] - want[t.name].current) <= 1e-9 * Math.abs(want[t.name].current) + 1e-18, `${name} ${t.name}: ${I[k]} against steady's ${want[t.name].current}`));
  }
});

// The contact's reading differentiates charge over the step: the next solve repairs the accepted
// state's Gauss residual (within Newton's floor), and the repair shows as a·F·Δ/h. The state's
// reading has no storage difference in it. (The design study's offset: 2.0/advance-current-design §2.)
test('a reverse diode mid-decay, stepped 1e-17 s: the state reading stays put where the contact\'s ledger swings by F·Δ/h', () => {
  const m = compile(diode({ Va: -1 })), s = ran(solve(m, null), 'steady'), c = { V: { left: -1.1 } };
  const mid = ran(advance(m, { ...s.state, time: 0 }, c, { t1: 1e-7 / 1024, rtol: 1e-3 }), 'to 9.8e-11 s').state;
  const before = mid.terminals.left.current;
  // (on the ordinary rows: the call's jump entered Gauss's stable form, which carries the residual, and its
  // history carries the mode, under which the ledger moved 4.4e-5 A/m², 1/450 of its swing; 2.0/dec3c-advance)
  const { gaussFirst, ...ordinary } = mid.history;
  assert.equal(gaussFirst, true, 'the call ends in the stable form');
  const carried = ran(advance(m, mid, c, { t1: mid.time + 1e-17, step: 1e-17 }), 'one step of 1e-17 s, the form carried').state.terminals.left;
  assert.ok(Math.abs(carried.ledger.current - before) < 100 * carried.currentResolution, `the stable form's ledger: ${carried.ledger.current}`);
  const tiny = ran(advance(m, { ...mid, history: ordinary }, c, { t1: mid.time + 1e-17, step: 1e-17 }), 'one step of 1e-17 s').state.terminals.left;
  // (in 1e-17 s the current itself moves by I·h/τ, 2e-8 of it; the reading moves within its resolution,
  // where the next solve's repair of the Gauss residual leaves the state)
  assert.ok(Math.abs(tiny.current - before) <= tiny.currentResolution, `the state reading: ${tiny.current} after ${before}, its resolution ${tiny.currentResolution}`);
  assert.ok(Math.abs(tiny.ledger.current - before) > 100 * tiny.currentResolution, `the ledger swung: ${tiny.ledger.current}`);
  // and both terminals read one current
  assert.ok(Math.abs(mid.terminals.right.current + before) <= 1e-9 * Math.abs(before), 'Kirchhoff between the readings');
});

// The Fe cell at a held current. Its held-V terminal, a metal's contact, stores nothing (no supplies'
// storage, no charge of its own), so its Ramo weight is zero whatever the step's matrix at h = 0 is
// (singular there: the metal's row folded into its terminal's, and the electrolyte floating between the
// metals), and its current is its supplies' rates; with the device's only other terminal a source,
// Kirchhoff gives that current with no state in it, exactly, and the reading takes it, with no
// factorization (origin/next tried one, found it singular, and said so in diagnostics.currentReading).
// Against the charge passed under a ramp of the drive: the ledger's current through the left, the state's
// supplies' rates step by step, integrates to the reading's (measured 9.6e-14 A/m² of 10 over 10 ns).
test('the Fe cell at a held current: the held-V terminal\'s weight is zero, read by Kirchhoff with no factorization, and against the charge passed', () => {
  const m = compile(feSpec({ I: 0 })), s = ran(solve(m, null, { I: { right: 0 } }), 'at rest');
  const a = ran(advance(m, { ...s.state, time: 0 }, { I: { right: -10 } }, { t1: 1e-8, rtol: 1e-3 }), 'a −10 A/m² step');
  const { left, right } = a.state.terminals;
  assert.ok(Math.abs(right.current + 10) <= 1e-13 && left.current === -right.current, `${left.current}, ${right.current}`);
  assert.ok(right.currentError === 0 && left.currentError === 0 && left.currentResolution === 0, `${left.currentError}, ${left.currentResolution}`);
  assert.equal(a.diagnostics.currentReading, undefined);
  assert.ok(Number.isFinite(right.voltageError), 'its V\'s carried error');
  const drive = (t) => ({ I: { right: -1e7 * t } }), D = 1e-8;
  const b = ran(advance(m, { ...s.state, time: 0 }, drive, { t1: 1e-6 }), 'a ramp to −10 A/m²').state;
  const p = ran(advance(m, { ...b, carried: undefined }, drive, { t1: 1e-6 + D, maxStep: D / 64, record: { at: [1e-6 + D / 2, 1e-6 + D] } }), 'the span');
  // (row 0 is the call's start, its reading the state's: b's own, the same instant)
  const c = p.trace.terminals.left.current, S = (c[0] + 4 * c[1] + c[2]) / 6, P = p.trace.terminals.left.passed[2] / D;
  assert.ok(Math.abs(c[0] - b.terminals.left.current) <= 1e-9 * Math.abs(b.terminals.left.current), `row 0 ${c[0]} against the state's ${b.terminals.left.current}`);
  assert.ok(Math.abs(S - P) <= 1e-12 * Math.abs(S), `the readings integrate to ${S}, the charge passed through the left ${P}`);
});
