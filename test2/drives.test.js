// Wave 2A's drives (A1): a terminal held at a current, or a source behind a series resistance.
// The terminal's voltage is then an unknown, its row the terminal's current (layout.js), so every
// driver sees one more row; each test below holds one driver to a closed form or a second route.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { FARADAY as F, GAS_CONSTANT as R } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const drive = (def, side, c) => ({ ...def, contacts: { ...def.contacts, [side]: { ...def.contacts[side], V: undefined, ...c } } });
const steady = (def, controls) => {
  const m = compile(def), s = solve(m, null, controls);
  assert.ok(s.ok, s.reason);
  return { m, s: s.state, sol: solution(m, s.state) };
};

test('drives: a contact holds V, I (A/m², into the device) or V behind R (Ω·m²); what no device can be is refused by name', () => {
  const r = fx.resistor();
  const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
  refuses(drive(r, 'left', { V: 0, I: 1 }), /contacts\.left: give V \(held, or behind R\) or I \(a held current\), not both/);
  refuses(drive(r, 'left', { I: 1, R: 1 }), /contacts\.left\.R: a series resistance is behind a voltage source/);
  refuses(drive(r, 'left', { V: 0, R: 0 }), /contacts\.left\.R \(Ω·m²\) must be a positive number/);
  refuses(drive(drive(r, 'left', { I: 1 }), 'right', { I: -1 }), /both terminals are driven by a current, so nothing sets the device's level/);
  const salt = fx.salt();
  refuses(drive({ ...salt, contacts: { ...salt.contacts, right: { V: 0.1, phi: 'pinned', zeroCharge: 0 } } }, 'right', { I: 1 }), /contacts\.right: driven by a current, but nothing passes it/);
  const m = compile(drive(r, 'left', { I: 2 }));
  assert.deepEqual(m.drive().terminalKinds, ['I', 'V']);
  assert.equal(m.driveSample()[0], 2 / F, 'a held current reads as I/F');
  assert.ok(m.layout.terminalSlot[0] >= 0 && m.layout.terminalSlot[1] === -1, 'its V is an unknown; the held one\'s is the drive\'s');
});

test('a resistor at held current: V_left − V_right = I·L/σ (closed form), either sign, one carrier and two', () => {
  const L = 1e-6, RT = R * fx.T300;
  for (const carriers of [['e-'], ['e-', 'h+']]) {
    const def = fx.resistor({ V: 0, L, carriers }), N = fx.perCm3(1e16), n = carriers.length === 1 ? N : (N + Math.sqrt(N * N + 4 * fx.ni2())) / 2, p = carriers.length === 1 ? 0 : fx.ni2() / n;
    const sigma = (F * F * (fx.si.Dn * n + fx.si.Dp * p)) / RT;
    for (const I of [2e5, -3e6]) {
      const { sol } = steady(drive(def, 'left', { I }));
      near(sol.terminals.left.current, I, 1e-12, `${carriers}, I ${I}: the current held`);
      near(sol.terminals.left.V - sol.terminals.right.V, (I * L) / sigma, 1e-12, `${carriers}, I ${I}: V = I·L/σ`);
    }
  }
});

test('a series resistance shifts the device\'s voltage by exactly I·R', () => {
  const def = fx.resistor({ V: 0 });
  for (const [V, Rs] of [[0.005, 1e-6], [-0.02, 1e-8], [0.01, 1e-10]]) {
    const { sol } = steady(drive(def, 'left', { V, R: Rs }));
    const { V: Vd, current: I } = sol.terminals.left;
    near(V - Vd, I * Rs, 1e-12, `V ${V}, R ${Rs}: V_applied − V_device = I·R`);
    // and the device behind it is the one held at its V: the same current there
    const held = steady(def, { V: { left: Vd } }).sol;
    near(held.terminals.left.current, I, 1e-10, `V ${V}, R ${Rs}: the device at its own V`);
  }
});

test('a diode at held current is the voltage-held one at the voltage it settles to (two routes), and inverts Shockley at low injection', () => {
  const N = fx.perCm3(1e16), L = 2e-6, RT = R * fx.T300, VT = RT / F;
  // (forward: a reverse current is the contact box's majority drift and diffusion cancelling to
  // within a few of their roundings, which the terminal's row, read there, can't hold: REPORT.md)
  for (const Va of [0.3, 0.45, 0.6]) {
    const held = steady(fx.diode({ Va, L })), I = held.sol.terminals.left.current;
    const { sol } = steady(drive(fx.diode({ L }), 'left', { I }));
    near(sol.terminals.left.current, I, 1e-12, `${Va} V: the current held`);
    assert.ok(Math.abs(sol.terminals.left.V - Va) <= 1e-12, `${Va} V: it settles at ${sol.terminals.left.V}`);
    for (let g = 0; g < sol.phi.length; g++) assert.ok(Math.abs(sol.phi[g] - held.sol.phi[g]) <= 1e-12, `${Va} V: φ at node ${g}`);
    for (const sp of ['e-', 'h+']) for (let g = 0; g < sol.phi.length; g++) assert.ok(Math.abs(sol.mu[sp][g] - held.sol.mu[sp][g]) <= 1e-12 * RT, `${Va} V: μ̄ of ${sp} at node ${g}`);
  }
  // at low injection the Shockley law, inverted: V = V_T·ln(1 + I/I_s), within the depletion
  // approximation's own error (its current 1% off, so its voltage V_T/100)
  const vbi = VT * Math.log((N * N) / fx.ni2()), Va = 0.3;
  const W = Math.sqrt(((2 * fx.si.epsr * 8.8541878128e-12 * (vbi - Va)) / F) * (2 / N));
  const Is = F * fx.ni2() * (fx.si.Dp / (N * (L - W / 2)) + fx.si.Dn / (N * (L - W / 2)));
  const I = 0.2;
  const { sol } = steady(drive(fx.diode({ L }), 'left', { I }));
  assert.ok(Math.abs(sol.terminals.left.V - VT * Math.log1p(I / Is)) < 0.01 * VT, `V ${sol.terminals.left.V} vs ${VT * Math.log1p(I / Is)}`);
  // mirrored: the same current held at its p contact (the right) gives the same junction voltage
  const mirror = steady(drive(fx.diode({ L, mirrored: true }), 'right', { I })).sol;
  near(mirror.terminals.right.V - mirror.terminals.left.V, sol.terminals.left.V - sol.terminals.right.V, 1e-9, 'the mirror twin\'s voltage');
});

test('a held current that charges a plate has no steady state, refused by name; at I = 0 the plate keeps its charge', () => {
  const salt = fx.salt({ V: 0 });
  const m = compile(drive(salt, 'right', { I: 1e-3 })), r = solve(m, null);
  assert.equal(r.ok, false);
  assert.match(r.reason, /^the held current at right changes a conserved amount \(combination 2\) at 1\.000e-3 A\/m² of charge: there is no steady state \(advance it\)/);
  const { sol } = steady(drive(salt, 'right', { I: 0 }));
  assert.ok(Math.abs(sol.terminals.right.current) < 1e-20 && Math.abs(sol.terminals.right.charge) < 1e-20, JSON.stringify(sol.terminals.right));
});

test('second law, per kind: a current source is driven (its work the circuit\'s), a series resistance dissipative, both checked', () => {
  const r = fx.resistor();
  const source = P.byKind(compile(drive(r, 'left', { I: 1e5 })), { samples: 2 }), series = P.byKind(compile(drive(r, 'left', { V: 0.01, R: 1e-6 })), { samples: 2 }), plain = P.byKind(compile(r), { samples: 2 });
  for (const k of [source, series]) for (const [name, v] of Object.entries(k)) assert.deepEqual(v.violations, [], name);
  assert.equal(source.driven.channels - plain.driven.channels, 1, 'the source: driven');
  assert.equal(series.dissipative.channels - plain.dissipative.channels, 1, 'the resistance: dissipative');
  assert.deepEqual(P.exempt(compile(drive(r, 'left', { I: 1e5 }))).map((x) => x.channel), ['source@left']);
  // the gauge (a held current isn't shifted by it) and the derivatives of the terminal's row
  for (const def of [drive(r, 'left', { I: 1e5 }), drive(r, 'left', { V: 0.01, R: 1e-6 }), drive(fx.salt(), 'right', { I: 1e-3 })]) {
    const m = compile(def);
    assert.deepEqual(P.electricalGauge(m), []);
    assert.deepEqual(P.derivatives(m, { samples: 4 }), []);
  }
});
