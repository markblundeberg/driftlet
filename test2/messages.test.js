// Messages that misled (the groundwork review's finding 9): a held current past a limiting current
// sent to branch for a fold's other leg; a jump the drive gave without its side, 199.9 s of rejected
// steps before "step budget exhausted"; an undeclared jump's underflow; a bare "singular Schur
// complement". Each now names what it is.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { FARADAY as F } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';
import { cvCell, D, c } from './cv-fixtures.js';

test('a held current past the limiting current says so, naming what the electrode has exhausted, not a fold with another leg', () => {
  const L = 50e-6, limit = (F * D['Fe2+'] * c) / L, def = cvCell({ L });
  def.contacts.left = { ...def.contacts.left, I: 0 };
  const m = compile(def), past = solve(m, null, { I: { left: 1.5 * limit } });
  assert.ok(!past.ok, 'past the limit');
  assert.match(past.reason, /Fe2\+, where the reaction of face 'Pt\|water' takes it(?: \(at its plane, across the diffuse layer\))?, is [0-9.e-]+ of its most in the device: the reaction has exhausted it there, so the held current at left is past what transport to the electrode carried on this ramp/);
  // (whether I(V) has another leg isn't checked, so the reason doesn't claim there is none: the facade
  // review's F4, a cell whose steady I(V) falls past its plateau)
  assert.doesNotMatch(past.reason, /to the other leg|no other leg/);
  assert.match(past.reason, /branch in the current to see whether I\(V\) has another leg\)$/);
  assert.ok(solve(m, null, { I: { left: 0.5 * limit } }).ok, 'below it');
});

test('a drive that jumps at its breakpoint without reading its side is refused before a step, naming it; one that reads it runs; an undeclared jump\'s underflow says to declare it', () => {
  const m = compile(fx.salt({ V: 0, grid: { hmin: 5e-10, hmax: 2e-8, ratio: 1.1 } })), rest = solve(m, null), P = 2e-5;
  const t = Date.now(), r = advance(m, rest.state, (tt) => ({ V: { right: tt < P ? 0.1 : 0.03 } }), { t1: 2 * P, breakpoints: [P] });
  assert.ok(!r.ok && r.diagnostics.accepted === 0 && Date.now() - t < 2000, `${r.reason} (${Date.now() - t} ms)`);
  assert.match(r.reason, /^the drive jumps just before its breakpoint at t=0\.00002 without saying so by side: drive\(t, side\) at a breakpoint gives the value before a jump for 'left' and after it for 'right'/);
  // (and ignoring it the other way: the 'right' side the value before)
  const late = advance(m, rest.state, (tt) => ({ V: { right: tt <= P ? 0.1 : 0.03 } }), { t1: 2 * P, breakpoints: [P] });
  assert.match(late.reason, /^the drive jumps just after its breakpoint at t=0\.00002/);
  assert.ok(advance(m, rest.state, (tt, side) => ({ V: { right: tt < P || (tt === P && side === 'left') ? 0.1 : 0.03 } }), { t1: 2 * P, breakpoints: [P] }).ok, 'by side');
  assert.ok(advance(m, rest.state, (tt) => ({ V: { right: 0.1 * Math.min(1, tt / P) } }), { t1: 2 * P, breakpoints: [P] }).ok, 'a kink, no jump');
  // (an undeclared jump inside a call: step doubling's half steps underflow at it, and the refusal says to
  // declare it. The default's estimate, its gap in the stored amounts through the step's factor, sees the
  // layer's response to the jump as the fast mode it is and steps across, 51 rejections, its end the
  // declared run's: before the Milne review's fixes it underflowed too)
  const undeclared = (tt) => ({ V: { right: tt < 5e-7 ? 0.1 : 0.03 } });
  const u = advance(m, rest.state, undeclared, { t1: 1e-6, errorEstimate: 'halves' });
  assert.ok(!u.ok && /underflows at t=[0-9.e-]+.* \(the drive jumps at t=[0-9.e-]+: a jump is declared in breakpoints/.test(u.reason), u.reason);
  const across = advance(m, rest.state, undeclared, { t1: 1e-6 }), declared = advance(m, rest.state, (tt, side) => ({ V: { right: tt < 5e-7 || (tt === 5e-7 && side === 'left') ? 0.1 : 0.03 } }), { t1: 1e-6, breakpoints: [5e-7] });
  assert.ok(across.ok && declared.ok, `${across.reason} ${declared.reason}`);
  const I = across.state.terminals.right.current, J = declared.state.terminals.right.current;
  assert.ok(Math.abs(I - J) <= 3 * (1e-3 * Math.abs(J) + 1e-10), `across the undeclared jump ${I} A/m², declared ${J}`);
});

test('a singular Schur complement names the border\'s unknowns: the blocking cell at 60 V, its sealed ions', () => {
  const m = compile(fx.salt({ V: 0.1, grid: { hmin: 5e-10, hmax: 2e-8, ratio: 1.1 } })), a = solve(m, null), r = solve(m, a.state, { V: { right: 60 } });
  assert.ok(!r.ok);
  assert.doesNotMatch(r.reason, /operator: singular Schur complement/);
  assert.match(r.reason, /the operator's border, the unknowns solved together after the blocks, is singular: 2 conserved amounts \(the amount of Na\+ held in regions\[0\] and what it reaches; the amount of Cl- held in regions\[0\] and what it reaches\)/);
});

test('a step-size ceiling stall refuses once steps stop growing, naming converging and failing dt scales, not step budget exhausted', () => {
  const m = compile(fx.diode({ Va: 0.3 })), s = solve(m, null, { V: { left: 0.3 } });
  assert.ok(s.ok, s.reason);
  const r = advance(m, s.state, { V: { left: 0.32 } }, { t1: 1e-4, maxIterations: 2, maxAttempts: 5000 });
  assert.ok(!r.ok);
  assert.match(r.reason, /^stalled at t=[0-9.e+-]+: steps of dt ≈ [0-9.e+-]+ s converge, dt ≈ [0-9.e+-]+ s don't \(Newton exceeded 2 iterations/);
  assert.ok(r.diagnostics.accepted + r.diagnostics.rejected < 400, `expected early stall stop, got ${r.diagnostics.accepted}+${r.diagnostics.rejected}`);
  const ok = advance(m, s.state, { V: { left: 0.32 } }, { t1: 1e-7 });
  assert.ok(ok.ok, ok.reason);
});
