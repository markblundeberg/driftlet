// advance's promise: false (1.x's policy, a demo's explicit choice): per-step control, the currents
// from the steps' ledger, no carried error, no state reading at a landing, no rerun. It is never
// silent: the result says diagnostics.promise 'off', and currentError and voltageError are absent, not
// NaN. Its state is a start for a promised call, as a solve's is: the promise begins there, said by
// diagnostics.start 'unpromised'. A default call is the promise's, unchanged by the option's existence.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { compile as compileFacade } from '../src2/index.js';
import { pulse, units } from '../src2/kit.js';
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

test('promise: false on the Fe CV lands within 1.5× 1.x\'s own accuracy of the promised trace, at 1.x\'s steps', () => {
  // The bar: 1.5× 1.x's own accuracy on this sweep. 1.x at its demo setting (dtMax 1 mV, its per-step
  // tolerance) against its own run at 0.03 mV steps: within 1.455e-3 A/m², 6.4e-5 of the 22.655 A/m²
  // peak (its 0.1 mV run within 1.4e-5 of the 0.03 mV one: second order, so that reference has
  // converged): 2.0/speed-parity, runs/cv1x.mjs. 1.5 × 1.455e-3 = 2.2e-3 A/m². (Measured here: 1.42e-3 from
  // the promised trace, 1.52e-3 from 2.0's own converged one, promise: false at rtol 1e-7.)
  const nu = 0.1, every = 1e-3 / nu, m = compile(cvCell()), sw = sweep(nu), start = solve(m, null, { V: { left: sw.from } });
  assert.ok(start.ok, start.reason);
  const run = (promise) => advance(m, start.state, sw.drive, { t1: sw.period, breakpoints: sw.breakpoints, record: { every }, ...(promise === false && { promise }) });
  const promised = run(true), off = run(false);
  assert.ok(promised.ok && off.ok, `${promised.reason} ${off.reason}`);
  assert.equal(off.diagnostics.promise, 'off');
  const Ip = promised.trace.terminals.left.current, Io = off.trace.terminals.left.current;
  assert.ok(same(promised.trace.t, off.trace.t) && Ip.length === 1200, 'the same landings');
  const peak = Math.max(...Ip);
  let worst = 0;
  for (let k = 0; k < Ip.length; k++) worst = Math.max(worst, Math.abs(Io[k] - Ip[k]));
  assert.ok(worst <= 2.2e-3, `max |ΔI| ${worst} A/m², ${(worst / peak).toExponential(2)} of the peak ${peak}`);
  // 1.x's steps (1,213 for this sweep, its landings setting them), and fewer factorizations than the promised
  // call's: 3,832 against 6,390, the promised one its try at κ = 1 kept (10,239 at κ = √rtol from the start),
  // the difference the promise's own work, each landing's reading and the carried error
  assert.ok(off.diagnostics.accepted < 1.15 * 1200, `${off.diagnostics.accepted} steps`);
  assert.ok(off.diagnostics.factorizations < 0.7 * promised.diagnostics.factorizations, `${off.diagnostics.factorizations} factorizations against ${promised.diagnostics.factorizations}`);
});

test('promise: false on the axon\'s spike lands within 1.5× 1.x\'s own accuracy of the promised V_m', () => {
  // The bar: 1.x's twin of this axon (2.0/speed's runs/axon1x.mjs: the same layers, grid, C_m and pulse,
  // 1.x's GHK gates) recorded every 0.05 ms at its defaults against its own run at dtMax 1 µs: V_m within
  // 1.05 mV at the landings (2.0/speed-parity). 1.5 × 1.05 = 1.58 mV. (Measured here: 1.19 mV.)
  const dev = compileFacade(axonDef({ mirrored: false })), rest = dev.solve();
  const run = (promise) => dev.advance({ from: rest, by: 15e-3, I: { right: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(20) }) }, record: { every: 0.05e-3 }, ...(promise === false && { promise }) });
  const promised = run(true), off = run(false);
  assert.ok(promised.ok && off.ok, `${promised.reason} ${off.reason}`);
  assert.equal(off.diagnostics.promise, 'off');
  assert.ok(same(promised.trace.t, off.trace.t) && promised.trace.t.length === 300, 'the same landings');
  const Vm = (r) => r.trace.terminals.right.V.map((v, k) => v - r.trace.terminals.left.V[k]);
  const a = Vm(promised), b = Vm(off);
  let worst = 0;
  for (let k = 0; k < a.length; k++) worst = Math.max(worst, Math.abs(a[k] - b[k]));
  assert.ok(worst <= 1.58e-3, `max |ΔV_m| ${(worst * 1e3).toFixed(3)} mV`);
  assert.ok(off.diagnostics.accepted < 1.3 * 353, `${off.diagnostics.accepted} steps (1.x's twin 353)`);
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
