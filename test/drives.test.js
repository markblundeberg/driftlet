// Wave 2A's drives (A1): a terminal held at a current, or a source behind a series resistance.
// The terminal's voltage is then an unknown, its row the terminal's current (layout.js), so every
// driver sees one more row; each test below holds one driver to a closed form or a second route.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { operatorWork, resetOperatorWork } from '../src/operator.js';
import { solution } from '../src/readout.js';
import * as P from '../src/probe.js';
import { FARADAY as F, GAS_CONSTANT as R } from '../src/constants.js';
import * as fx from './slice-fixtures.js';
import * as sf from './stability-fixtures.js';
const { openBase } = sf;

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
  refuses(drive(r, 'left', { V: 0, R: -1 }), /contacts\.left\.R \(Ω·m²\) must be a positive number/);
  refuses(drive(drive(r, 'left', { I: 1 }), 'right', { I: -1 }), /both terminals are driven by a current, so nothing sets the device's level/);
  const salt = fx.salt();
  // (a held current at a pinned contact charges its plate: compiled, no steady state but at I = 0)
  const charging = solve(compile(drive({ ...salt, contacts: { ...salt.contacts, right: { V: 0.1, phi: 'pinned', zeroCharge: 0 } } }, 'right', { I: 1 })), null);
  assert.equal(charging.ok, false);
  assert.match(charging.reason, /the held current at right changes a conserved amount .* there is no steady state/);
  const m = compile(drive(r, 'left', { I: 2 }));
  assert.deepEqual(m.drive().terminalKinds, ['I', 'V']);
  assert.equal(m.driveSample()[0], 2 / F, 'a held current reads as I/F');
  assert.ok(m.layout.terminalSlot[0] >= 0 && m.layout.terminalSlot[1] === -1, 'its V is an unknown; the held one\'s is the drive\'s');
});

test('controls name only what the device has: an unknown terminal, a terminal named twice, a kind its contact doesn\'t hold, refused by name everywhere', () => {
  // controls.I.lfet = 7 was accepted silently (the drives' cold review): solve, advance and newton
  // ran at the definition's drive
  const vm = compile(fx.resistor()), im = compile(drive(fx.resistor(), 'left', { I: 1 }));
  const sv = solve(vm, null).state, si = solve(im, null).state;
  for (const [m, st, c, pattern] of [
    [vm, sv, { I: { lfet: 7 } }, /controls\.I\.lfet: no terminal "lfet" \(this device has left, right\)/],
    [vm, sv, { V: { lfet: 7 } }, /controls\.V\.lfet: no terminal "lfet"/],
    [vm, sv, { Vx: { left: 1 } }, /controls\.Vx: controls take V \(volts\), I \(A\/m²\), R/],
    [im, si, { V: { left: 1 }, I: { left: 2 } }, /controls: terminal left is named twice, in V and in I/],
  ]) {
    const what = JSON.stringify(c);
    for (const [driver, r] of [['solve', solve(m, null, c)], ['newton', newton(m, st, c)], ['advance', advance(m, st, c, { t1: 1e-12 })]]) {
      assert.equal(r.ok, false, `${driver}, ${what}: accepted`);
      assert.match(r.reason, pattern, `${driver}, ${what}`);
    }
    assert.throws(() => m.driveSample(c), pattern, `driveSample, ${what}`);
  }
  // (a kind other than the model's is refused by the model's own drive sample; the verbs switch to
  // the variant that holds it, carry.js, test/carry.test.js)
  assert.throws(() => im.driveSample({ V: { left: 1 } }), /controls\.V\.left: left is driven by a current \(give controls\.I\.left/);
  assert.throws(() => vm.driveSample({ I: { left: 1 } }), /controls\.I\.left: left is driven by a voltage \(give controls\.V\.left\)/);
  // (impedance and branch take terminal names, refused by name already)
  assert.match(impedance(vm, sv, { terminals: ['lfet'], omegas: [1] }).reason, /no terminal "lfet"/);
  assert.match(branch(vm, sv, { terminal: 'lfet', to: 1 }).reason, /no terminal "lfet"/);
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

test('behind a huge resistance the current is the source\'s own, (V_app − V)/R, at both terminals with opposite signs', () => {
  // The supplies' sum read +5.0072e-13 and −4.975e-13 A/m² behind 1e12 Ω·m² (truth 5.0000e-13), and
  // +4.8e-16 and +2.7e-15, one sign, behind 1e30 (truth 5e-31): the drives' cold review, finding 4
  for (const Rs of [1e12, 1e30]) for (const V of [0.5, -0.5]) {
    const { sol } = steady(drive(fx.diode(), 'left', { V, R: Rs })), t = sol.terminals;
    near(t.left.current, (V - t.left.V) / Rs, 1e-12, `${V} V behind ${Rs}: the source's current`);
    near(t.right.current, -t.left.current, 1e-15, `${V} V behind ${Rs}: Kirchhoff`);
    near(V - t.left.V, t.left.current * Rs, 1e-12, `${V} V behind ${Rs}: KVL`);
  }
});

test('a diode at held current is the voltage-held one at the voltage it settles to (two routes), and inverts Shockley at low injection', () => {
  const N = fx.perCm3(1e16), L = 2e-6, RT = R * fx.T300, VT = RT / F;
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

test('a held current too small for its contact box: a reverse diode and an open base, read at a cut (two routes, two grids)', () => {
  // The terminal's row read the current at the contact box, where the majority carriers' drift and
  // diffusion (5e10 A/m² on the default grid) cancel to a reverse diode's 1e-6: the drives' cold
  // review refused 28 of 90 such currents, more on finer grids (finding 3). Read at the cut of least
  // conductance, the row holds them. Truth: the voltage-held solve at the voltage, its current held.
  const route = (def, side, V, cells) => {
    const d = cells ? { ...def, regions: def.regions.map((r) => ({ ...r, grid: { ...(r.grid ?? {}), minCells: cells } })) } : def;
    const vm = compile(d), vs = solve(vm, null, { V: { [side]: V } });
    assert.ok(vs.ok, vs.reason);
    const I = solution(vm, vs.state).terminals[side].current, im = compile(drive(d, side, { I })), r = solve(im, null);
    assert.ok(r.ok, `${side} at ${V} V (${cells ?? 'default'} cells), I = ${I} A/m²: ${r.reason}`);
    const sol = solution(im, r.state);
    near(sol.terminals[side].current, I, 1e-10, `${V} V: the current held`);
    assert.ok(Math.abs(sol.terminals[side].V - V) <= 1e-10 * vm.VT, `${V} V (${cells ?? 'default'} cells): it settles at ${sol.terminals[side].V}`);
    assert.ok(r.diagnostics.cuts?.length === 1, 'its row read at a cut');
  };
  for (const cells of [undefined, 160]) for (const V of [-0.1, -1, -5]) route(fx.diode(), 'left', V, cells);
  route(fx.diode(), 'right', 0.1, 160);
  route(openBase(), 'right', -0.2);
  route(openBase(), 'left', 0.2);
});

test('a held current that charges a plate has no steady state, refused by name; at I = 0 the plate keeps its charge', () => {
  const salt = fx.salt({ V: 0 });
  const m = compile(drive(salt, 'right', { I: 1e-3 })), r = solve(m, null);
  assert.equal(r.ok, false);
  assert.match(r.reason, /^the held current at right changes a conserved amount at 1\.000e-3 A\/m² of charge \(what passes in has no way out: a plate or a sealed store charging\): there is no steady state \(advance it\)/);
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

import { advance } from '../src/advance.js';
import { EPS0 } from '../src/constants.js';
const at = (m, state, controls, options) => { const r = advance(m, state, controls, options); assert.ok(r.ok, r.reason); return r.state; };

test('advance at held current: a resistor from rest reaches the steady solve, and a step in I is a jump with no impulse', () => {
  const def = fx.resistor({ V: 0 }), L = 1e-6, RT = R * fx.T300, sigma = (F * F * fx.si.Dn * fx.perCm3(1e16)) / RT;
  const m = compile(drive(def, 'left', { I: 1e5 }));
  const rest = at(m, null, {}, { t1: 0 });
  assert.ok(Math.abs(solution(m, rest).terminals.left.V) < 1e-12, 'it starts at rest, equilibrium\'s voltage');
  // (the rest state's own drive is I = 0, which a call naming no current keeps: the current is named)
  const s1 = at(m, rest, { I: { left: 1e5 } }, { t1: 1e-9 }), steadyV = solution(m, solve(m, null).state).terminals.left.V;
  near(solution(m, s1).terminals.left.V, steadyV, 1e-9, 'at 1 ns, the steady V');
  near(s1.terminals.left.current, 1e5, 1e-12, 'the current held through every step');
  // a step to 3e5: the voltage moves by ΔI·L/σ at once (the device a resistor), no charge passes in an impulse
  const r = advance(m, s1, { I: { left: 3e5 } }, { t1: 2e-9 });
  assert.ok(r.ok, r.reason);
  for (const imp of r.state.impulses ?? []) for (const x of Object.values(imp.terminals)) assert.ok(Math.abs(x.charge) < 1e-15, `an impulse of ${x.charge} C/m²`);
  near(solution(m, r.state).terminals.left.V - solution(m, s1).terminals.left.V, (2e5 * L) / sigma, 1e-8, 'the voltage step');
});

test('a null start at a held current is the device at rest, the current stepping on from it: a diode and an open base start at 0 V', () => {
  // The null start was the cold start's flat-band composition, which a held current can't drain: a
  // diode held at −1 µA/m² sat at +0.7352 V (its built-in voltage), +0.2159 V after 1 ms, and an open
  // base at +0.119 V at I = 0 (the drives' cold review, finding 2). From rest, in the linear regime
  // (4 µV ≪ V_T) the diode is its own RC: V = (I/G)(1 − e^(−tG/C)), G = Re Y(0) and C = Im Y(ω)/ω of
  // the voltage-held diode at equilibrium (impedance, no advance); it ends at the steady solve's V.
  const vm = compile(fx.diode()), z = impedance(vm, solve(vm, null).state, { terminals: ['left'], omegas: [0, 1e-3] });
  const G = z.Y.re[0], C = z.Y.im[1] / 1e-3, I = -1e-6, m = compile(drive(fx.diode(), 'left', { I }));
  const r0 = advance(m, null, {}, { t1: 0 });
  assert.ok(r0.ok, r0.reason);
  assert.ok(Math.abs(solution(m, r0.state).terminals.left.V) < 1e-12, `at rest: ${solution(m, r0.state).terminals.left.V} V`);
  assert.equal(r0.diagnostics.start, 'rest');
  const s1 = at(m, r0.state, { I: { left: I } }, { t1: 1e-3 }); // (rest's own drive is I = 0: named)
  near(solution(m, s1).terminals.left.V, (I / G) * (1 - Math.exp(-1e-3 * G / C)), 1e-4, '1 ms: the RC of the diode at rest');
  const s2 = at(m, s1, {}, { t1: 100 });
  near(solution(m, s2).terminals.left.V, solution(m, solve(m, null).state).terminals.left.V, 1e-4, '100 s: the steady V');
  // an open base, open circuit: at rest, and stays there
  const ob = compile(drive(openBase(), 'right', { I: 0 })), o = at(ob, null, {}, { t1: 1e-3 });
  assert.ok(Math.abs(solution(ob, o).terminals.right.V) < 1e-12, `open base: ${solution(ob, o).terminals.right.V} V`);
});

test('galvanostatic charging: the salt cell between its Stern plates at a small held current, dV/dt = I/C (plates and diffuse layers in series), V(0+) = I·R_bulk', () => {
  const c0 = 1, C = 0.2, L = 1e-6, epsr = 78.4, D = 1e-9, RT = R * fx.T298, eps = epsr * EPS0;
  const lambda = Math.sqrt((eps * RT) / (2 * F * F * c0)), Cd = eps / lambda; // linear Gouy–Chapman
  const Cs = 1 / (2 / C + 2 / Cd), Rbulk = (L * RT) / (F * F * 2 * D * c0), I = 1e-2;
  const run = (def, side) => {
    const m = compile(drive(def, side, { I })), out = [];
    let s = at(m, null, {}, { t1: 0 });
    for (const t1 of [2e-6, 4e-6]) {
      s = at(m, s, { I: { [side]: I } }, { t1 }); // (the rest state's own drive is I = 0: named)
      const sol = solution(m, s), other = side === 'right' ? 'left' : 'right';
      near(sol.terminals[side].charge, I * t1, 1e-12, `${side}, ${t1} s: Q = I·t`);
      out.push(sol.terminals[side].V - sol.terminals[other].V);
    }
    return out;
  };
  const [V2, V4] = run(fx.salt({ V: 0, c0, C, L, epsr }), 'right');
  const slope = (V4 - V2) / 2e-6, intercept = V2 - slope * 2e-6;
  // the linear regime: the plates' charge 4e-8 C/m², far below the diffuse layer's √(8εRTc) = 3.7e-3
  near(slope, I / Cs, 0.01, 'dV/dt = I/C_series');
  near(intercept, I * Rbulk, 0.05, 'V(0+) = I·R_bulk');
  // mirror (held at the left plate) and permutation (the salt's species reversed): the same voltages
  const [M2, M4] = run(fx.salt({ V: 0, c0, C, L, epsr }), 'left');
  near(M2, V2, 1e-9, 'mirror, 2 µs'); near(M4, V4, 1e-9, 'mirror, 4 µs');
  const permuted = fx.salt({ V: 0, c0, C, L, epsr });
  permuted.species = [...permuted.species].reverse();
  const [P2, P4] = run(permuted, 'right');
  near(P2, V2, 1e-9, 'permuted, 2 µs'); near(P4, V4, 1e-9, 'permuted, 4 µs');
});

import { impedance } from '../src/impedance.js';
const cnear = (a, b, rel, what) => assert.ok(Math.hypot(a[0] - b[0], a[1] - b[1]) <= rel * Math.hypot(b[0], b[1]), `${what}: ${a} vs ${b}`);

test('impedance at held current gives Z directly, the voltage-held 1/Y at the same state; through R, R + Z of the device at its own V', () => {
  const omegas = [0, 1e3, 1e6, 1e9];
  for (const Va of [0.3, 0.55]) {
    const vm = compile(fx.diode({ Va })), vs = solve(vm, null).state, I = solution(vm, vs).terminals.left.current;
    const zv = impedance(vm, vs, { terminals: ['left'], omegas });
    const im = compile(drive(fx.diode(), 'left', { I })), zi = impedance(im, solve(im, null).state, { terminals: ['left'], omegas });
    assert.ok(zv.ok && zi.ok, zv.reason ?? zi.reason ?? JSON.stringify(zi.points.map((p) => p.reason)));
    for (let q = 0; q < omegas.length; q++) {
      cnear([zi.Z.re[q], zi.Z.im[q]], [zv.Z.re[q], zv.Z.im[q]], 1e-12, `${Va} V, ω ${omegas[q]}: Z at held I`);
      cnear([zi.Y.re[q], zi.Y.im[q]], [zv.Y.re[q], zv.Y.im[q]], 1e-12, `${Va} V, ω ${omegas[q]}: its Y = 1/Z`);
    }
  }
  const Rs = 1e-3, rm = compile(drive(fx.diode(), 'left', { V: 0.3, R: Rs })), rs = solve(rm, null).state, zr = impedance(rm, rs, { terminals: ['left'], omegas });
  const Vd = solution(rm, rs).terminals.left.V, dm = compile(fx.diode({ Va: Vd })), zd = impedance(dm, solve(dm, null).state, { terminals: ['left'], omegas });
  assert.ok(zr.ok && zd.ok);
  for (let q = 0; q < omegas.length; q++) cnear([zr.Z.re[q], zr.Z.im[q]], [Rs + zd.Z.re[q], zd.Z.im[q]], 1e-10, `ω ${omegas[q]}: Z behind R`);
});

test('galvanostatic EIS on a blocking cell: the salt cell at I = 0 gives Z at every ω > 0, its plate\'s charge moving by δI/(iω); at DC there is none', () => {
  // the drives' cold review, finding 1: refused at every ω with "the voltage doesn't move: Z = 0".
  // The plate's charge, a law at held current, was held fixed; at ω > 0 it moves by δI/(iω).
  // Truth: the voltage-held 1/Y at the same state, and 1.26 at held I: 1.29317e-4 − 0.0375554i Ω·m²
  // at 1e3 rad/s (drives-review/q6.mjs)
  const omegas = [1e-3, 1, 1e3, 1e6];
  const vm = compile(fx.salt({ V: 0 })), zv = impedance(vm, solve(vm, null).state, { terminals: ['right'], omegas });
  const im = compile(drive(fx.salt({ V: 0 }), 'right', { I: 0 })), is = solve(im, null).state, zi = impedance(im, is, { terminals: ['right'], omegas });
  assert.ok(zv.ok, zv.reason);
  assert.ok(zi.ok, JSON.stringify(zi.points.map((p) => p.reason)));
  for (let q = 0; q < omegas.length; q++) cnear([zi.Z.re[q], zi.Z.im[q]], [zv.Z.re[q], zv.Z.im[q]], 1e-12, `ω ${omegas[q]}: Z at held I against the voltage-held 1/Y`);
  cnear([zi.Z.re[2], zi.Z.im[2]], [1.29317e-4, -0.0375554], 1e-5, '1.26 at held I, 1e3 rad/s');
  const dc = impedance(im, is, { terminals: ['right'], omegas: [0] });
  assert.equal(dc.ok, false);
  assert.match(dc.points[0].reason, /at DC a held current at right would charge a conserved amount/);
});

import { stability } from '../src/stability.js';
import { branch } from '../src/branch.js';
import { newton } from '../src/steady.js';
import { switchDevice } from './branch-fixtures.js';
import { checkConsistency } from './consistency.js';

test('the modes swap roles: at held current the diode\'s new slow mode is −G/C_j, a zero of the voltage-held Y(s)', () => {
  const vm = compile(fx.diode({ Va: 0.3 })), vs = solve(vm, null).state, I = solution(vm, vs).terminals.left.current;
  const im = compile(drive(fx.diode(), 'left', { I })), is = solve(im, null).state;
  const st = stability(im, is, { modes: 2 });
  assert.ok(st.ok, st.reason);
  const [mode] = st.modes, y = impedance(vm, vs, { terminals: ['left'], omegas: [0, 1e3] });
  const G = y.Y.re[0], C = y.Y.im[1] / 1e3;
  near(mode.lambda.re, -G / C, 1e-3, 'λ = −G/C_j (the junction charged through its own conductance)');
  // the voltage-held Y(s) changes sign across it, on the real axis
  const r = impedance(vm, vs, { terminals: ['left'], rates: [mode.lambda.re * (1 + 1e-3), mode.lambda.re * (1 - 1e-3)] });
  assert.ok(r.ok, JSON.stringify(r.points.map((p) => p.reason)));
  assert.ok(r.Y.re[0] * r.Y.re[1] < 0, `Re Y_V: ${r.Y.re[0]}, ${r.Y.re[1]}`);
  // and through R the load's mode moves toward the voltage-held ones: −(G + 1/R)/C at the junction
  const Rs = 1, rm = compile(drive(fx.diode(), 'left', { V: 0.3 + I * Rs, R: Rs })), rs = solve(rm, null).state;
  const sr = stability(rm, rs, { modes: 1 });
  assert.ok(sr.ok, sr.reason);
  near(sr.modes[0].lambda.re, -(G + 1 / Rs) / C, 2e-3, 'under the load, −(G + 1/R)/C_j');
});

test('branch in a held current passes the voltage folds of the switch\'s S, each point the voltage-held device\'s at its (V, I)', () => {
  const S = switchDevice({});
  const vm = compile(S.def, { records: S.records });
  const im = compile(drive(S.def, 'right', { I: 0 }), { records: S.records });
  assert.deepEqual(im.layout.keys.slice(0, -1), vm.layout.keys, 'the voltage read at every node: a global unknown, after the blocks');
  const vTrace = branch(vm, solve(vm, null).state, { to: 1, stability: false });
  assert.deepEqual(vTrace.events.filter((e) => e.kind === 'fold').map((e) => +e.V.toFixed(4)), [0.5, 0.3], 'folded in V at 0.5 and 0.3 V');
  const r = branch(im, solve(im, null).state, { to: 4.5e8, stability: false, states: true });
  assert.ok(r.ok, r.reason);
  // traced in I, the voltage folds are ordinary points (its own folds, where dI/ds = 0, are at the
  // current's peak and trough, beside them: this S is folded in both)
  const folds = r.events.filter((e) => e.kind === 'fold').map((e) => e.V);
  assert.equal(folds.length, 2);
  for (const [Vf, side] of [[0.5, 1], [0.3, -1]]) {
    assert.ok(folds.every((v) => Math.abs(v - Vf) > 5e-3), `no fold in I at the voltage fold ${Vf} V (${folds})`);
    const turn = r.points.findIndex((p, j) => j > 0 && j < r.points.length - 1 && side * (p.V - r.points[j - 1].V) > 0 && side * (r.points[j + 1].V - p.V) <= 0);
    assert.ok(turn > 0 && Math.abs(r.points[turn].V - Vf) < 2e-3, `the trace in I turns in V at ${r.points[turn]?.V}, through ${Vf} V`);
  }
  // each point, in the voltage-held device at its own V (Newton warm from it, the terminal's V
  // dropped): the same state and current
  for (const p of r.points) {
    const st = p.state, k = vm.layout.n;
    const w = newton(vm, { u: st.u.slice(0, k), uLo: st.uLo.slice(0, k), targets: st.targets }, { V: { right: p.V } });
    assert.ok(w.ok, `${p.V} V: ${w.reason}`);
    near(solution(vm, w.state).terminals.right.current, p.I, 1e-10, `${p.V} V: the current`);
    for (let s = 0; s < k; s++) assert.ok(Math.abs(w.state.u[s] + w.state.uLo[s] - st.u[s] - st.uLo[s]) < 1e-7, `${p.V} V: ${vm.layout.keys[s]}`);
  }
});

test('branch behind a resistance publishes the source\'s voltage on each point and event beside the device\'s', () => {
  // The switch behind 2e-10 Ω·m², traced in its source's voltage: its folds were reported "at V =
  // 0.4998, 0.3001", the device's, where the source turns at 0.5800 and 0.3324 V (the drives' cold
  // review, finding 6). Truth: the current-traced branch's V + I·R.
  const S = switchDevice({}), Rs = 2e-10, opts = { records: S.records };
  const rm = compile(drive(S.def, 'right', { V: 0, R: Rs }), opts), b = branch(rm, solve(rm, null).state, { to: 1, stability: false });
  assert.ok(b.ok, b.reason);
  for (const p of b.points) assert.ok(Math.abs(p.source - (p.V + p.terminals.right.current * Rs)) <= 1e-12, `source ${p.source} vs V + I·R ${p.V + p.terminals.right.current * Rs}`);
  const im = compile(drive(S.def, 'right', { I: 0 }), opts), bi = branch(im, solve(im, null).state, { to: 4.5e8, stability: false });
  assert.ok(bi.ok, bi.reason);
  // the source along the current trace turns at a local maximum, then a local minimum
  const src = bi.points.map((p) => p.V + p.I * Rs);
  let top = 1; while (top + 1 < src.length && !(src[top] > src[top + 1])) top++;
  let low = top + 1; while (low + 1 < src.length && !(src[low] < src[low + 1])) low++;
  const bottom = src[low];
  const folds = b.events.filter((e) => e.kind === 'fold');
  assert.equal(folds.length, 2);
  // (the current trace samples the turn; the located fold is its extremum, just beyond the samples)
  assert.ok(folds[0].source >= src[top] && folds[0].source - src[top] < 1e-5, `upper fold: source ${folds[0].source}, current trace ${src[top]}`);
  assert.ok(folds[1].source <= bottom && bottom - folds[1].source < 1e-5, `lower fold: source ${folds[1].source}, current trace ${bottom}`);
  for (const f of folds) near(f.source, f.V + f.point.terminals.right.current * Rs, 1e-12, 'the fold\'s source, V + I·R');
  assert.ok(Math.abs(b.events.at(-1).source - 1) < 1e-12, 'the end at to, in the source\'s volts');
});

test('the small ones: a law the slice can\'t write is a reason, a gate behind R charges through it, and a ramp stalled past a current fold says so', () => {
  // (the drives' cold review, finding 7) The MOS held at I = 0 on its body threw a RangeError: its
  // charge sits in its bulk contact's Gauss readback, a law not yet solved
  const mos = sf.mos(0.8), body = solve(compile(drive(mos, 'left', { I: 0 })), null);
  assert.equal(body.ok, false);
  assert.match(body.reason, /terminal left's charge is in a conserved amount .* its bulk contact's Gauss readback: that law .* is not yet solved/);
  // a gate behind R (refused: "nothing passes it"; 1.26 accepts it): at rest at the source's
  // voltage, Z = R + the voltage-held gate's, and a step of the source charges it through R
  const Rs = 1e-3, omegas = [1, 1e3, 1e6, 1e9], gm = compile(drive(mos, 'right', { V: 0.8, R: Rs })), gs = solve(gm, null);
  assert.ok(gs.ok, gs.reason);
  assert.ok(Math.abs(solution(gm, gs.state).terminals.right.V - 0.8) < 1e-12 && solution(gm, gs.state).terminals.right.current === 0, 'no DC current: the gate at the source');
  const vm = compile(mos), zv = impedance(vm, solve(vm, null).state, { terminals: ['right'], omegas }), zr = impedance(gm, gs.state, { terminals: ['right'], omegas });
  assert.ok(zr.ok && zv.ok, JSON.stringify(zr.points.map((p) => p.reason)));
  for (let q = 0; q < omegas.length; q++) cnear([zr.Z.re[q], zr.Z.im[q]], [Rs + zv.Z.re[q], zv.Z.im[q]], 1e-10, `ω ${omegas[q]}: the gate behind R`);
  const tau = Rs * zv.Y.im[1] / 1e3; // R·C, C from the voltage-held gate at 1e3 rad/s
  const step = advance(gm, gs.state, { V: { right: 0.801 } }, { t1: tau });
  assert.ok(step.ok, step.reason);
  near(solution(gm, step.state).terminals.right.V - 0.8, 1e-3 * (1 - Math.exp(-1)), 2e-3, 'at t = RC the gate is 1 − 1/e of the way');
  // the switch held just past its current fold (4.0568e8 A/m²): that leg's end, found by its ramp; a source pushed past
  // it goes to the other leg, where the march in its voltage finds it, at the voltage and current a held voltage has there
  // (its ramp's step, halved where a trial fails, is the step taken: clipped at the controls, the step
  // asked for went on reaching past them, and 24 of its 61 Newton runs repeated a failed trial exactly,
  // 4,800 iterations; 18,916 factorizations before, 9,316 after (8,738 with the stagnation exit), where
  // the solve just under the fold takes 18: steady-stagnation)
  const S = switchDevice({}), sm = compile(drive(S.def, 'right', { I: 4.05685e8 }), { records: S.records });
  resetOperatorWork();
  const past = solve(sm, null), factorizations = operatorWork.factorizations;
  assert.equal(past.ok, true, past.reason);
  const V = solution(sm, past.state).terminals.right.V, vs = compile(drive(S.def, 'right', { V }), { records: S.records });
  let up = solve(vs, null, { V: { right: 0 } });
  for (let k = 1; k <= 40; k++) up = solve(vs, up.state, { V: { right: (V * k) / 40 } });
  assert.ok(V > 1 && Math.abs(solution(vs, up.state).terminals.right.current / 4.05685e8 - 1) < 1e-6, `${V} V: ${solution(vs, up.state).terminals.right.current} A/m² held there`);
  assert.equal(stability(sm, past.state).verdict, 'stable');
  // (without the march, identities: false, the ramp's own refusal, its reason pointing at the fold)
  const beyond = solve(sm, null, {}, { identities: false });
  assert.equal(beyond.ok, false);
  assert.match(beyond.reason, /a current fold .* likely lies just past the stall/);
  // (and no runaway named: its runs fail at the cap with nothing run toward zero, each species' least
  // over its most within tenfold of where the step started, where the Stefan cell past its limit fell
  // 1e-11 and more: a turning point is no depletion, and the ramp bisects to it as before)
  assert.ok(beyond.diagnostics.runaway === undefined && !/toward zero concentration/.test(beyond.reason), JSON.stringify(beyond.diagnostics.runaway));
  assert.ok(factorizations <= 12000, `${factorizations} factorizations (18,916 with the repeats)`);
});

// The slowest success the stagnation exit must leave alone (steady.js; of every Newton run in test and
// stress, steady-stagnation): the open base held at its emitter's current from 0.2 V converges cold in
// 49 iterations, 28 of them in a row damped to 1/16 of the full step or less (λ 5e-4 to 2e-3) with its
// worst row's residual falling 3%, then a full step and a quadratic finish. The exit's window is 56, twice
// that; at a window under 28 this cold run is stopped and the solve goes to the ramp.
test('a slow cold solve, 28 heavily damped iterations before its quadratic finish, converges in its first Newton run', () => {
  const ob = sf.openBase(), vm = compile(ob), vs = solve(vm, null, { V: { left: 0.2 } });
  assert.ok(vs.ok, vs.reason);
  const I = solution(vm, vs.state).terminals.left.current, r = solve(compile(drive(ob, 'left', { I })), null);
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.ramp, undefined, 'no ramp: the cold run converged');
  let run = 0, most = 0;
  for (const h of r.diagnostics.history) { run = h.lambda <= 1 / 16 ? run + 1 : 0; most = Math.max(most, run); }
  assert.ok(most >= 24 && most < 56, `the longest damped run, ${most} iterations`);
});

test('a cell whose supplies store: Na⁺-reversible electrodes behind Stern plates, Z at held I and behind R against the voltage-held 1/Y (two grids)', () => {
  // The only device here whose held boxes' storage moves under a small signal (the Na⁺ supplied at
  // each electrode charges its Stern plate): what notices the supplies' storage (layout's Mr copy
  // onto the terminal's row) dropped, which only probe.derivatives caught (the drives' cold review,
  // its plant P3, and q8.mjs).
  const contact = { V: 0, terminal: 'Na+', phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, species: { 'Na+': { type: 'equilibrium', offset: 0 }, 'Cl-': 'blocked' } };
  const cell = { ...fx.salt({ c0: 1, L: 1e-6, V: 0 }), contacts: { left: contact, right: contact } }, omegas = [0, 1e2, 1e5, 1e8], V = 0.05;
  for (const cells of [undefined, 40]) {
    const def = cells ? { ...cell, regions: cell.regions.map((r) => ({ ...r, grid: { ...(r.grid ?? {}), minCells: cells } })) } : cell;
    const vm = compile(def), vs = solve(vm, null, { V: { right: V } });
    assert.ok(vs.ok, vs.reason);
    const I = solution(vm, vs.state).terminals.right.current, zv = impedance(vm, vs.state, { terminals: ['right'], omegas });
    const im = compile(drive(def, 'right', { I })), is = solve(im, null);
    assert.ok(is.ok, is.reason);
    const zi = impedance(im, is.state, { terminals: ['right'], omegas });
    const Rs = 3 * Math.abs(zv.Z.re[0]), rm = compile(drive(def, 'right', { V: V + I * Rs, R: Rs })), rs = solve(rm, null);
    assert.ok(rs.ok, rs.reason);
    const zr = impedance(rm, rs.state, { terminals: ['right'], omegas });
    assert.ok(zv.ok && zi.ok && zr.ok, JSON.stringify([zv, zi, zr].map((z) => z.points.map((p) => p.reason))));
    for (let q = 0; q < omegas.length; q++) {
      cnear([zi.Z.re[q], zi.Z.im[q]], [zv.Z.re[q], zv.Z.im[q]], 1e-12, `${cells ?? 'default'} cells, ω ${omegas[q]}: Z at held I`);
      cnear([zr.Z.re[q] - Rs, zr.Z.im[q]], [zv.Z.re[q], zv.Z.im[q]], 1e-12, `${cells ?? 'default'} cells, ω ${omegas[q]}: Z behind R, less R`);
    }
  }
});

test('advance at a tiny held current reads the row at a cut too: a 1% step deep in reverse on a diode and an open base, against the voltage-held twin', () => {
  // Read at the contact box a reverse current is the majority carriers' drift and diffusion
  // cancelling; steady reads it at a cut (round 2), and advance's steps and branch's corrector did
  // not: a 1% step in the held current deep in reverse refused its first 100 s step ("Newton
  // stalled"), and branch in I from rest refused its first tangent. Truth: the voltage-held device,
  // driven by the voltages the held run records at its step ends (fixed steps, the drive sampled
  // there: the same discrete equations), carries the held current; each branch point is the
  // voltage-held steady state at its V.
  const dt = 100, N = 6;
  for (const [name, def, side, Vt] of [['diode', fx.diode(), 'left', -1], ['open base', openBase(), 'right', -0.2]]) {
    const vm = compile(def), vs = solve(vm, null, { V: { [side]: Vt } }), I = solution(vm, vs.state).terminals[side].current;
    const im = compile(drive(def, side, { I })), is = solve(im, null);
    assert.ok(is.ok, is.reason);
    const I2 = 1.01 * I, Vs = [solution(im, is.state).terminals[side].V];
    let s = { ...is.state, time: 0 };
    for (let k = 1; k <= N; k++) {
      const r = advance(im, s, { I: { [side]: I2 } }, { t1: k * dt, step: dt });
      assert.ok(r.ok, `${name}, the held run, step ${k}: ${r.reason}`);
      s = r.state;
      Vs.push(solution(im, s).terminals[side].V);
    }
    assert.ok(Math.abs(Vs.at(-1) - Vt) > 1e-3, `${name}: the voltage moves (${Vs.at(-1)})`);
    let ts = { ...vs.state, time: 0 };
    for (let k = 1; k <= N; k++) {
      const r = advance(vm, ts, (time) => ({ V: { [side]: Vs[k - 1] + ((Vs[k] - Vs[k - 1]) * (time - (k - 1) * dt)) / dt } }), { t1: k * dt, step: dt });
      assert.ok(r.ok, `${name}, the twin, step ${k}: ${r.reason}`);
      ts = r.state;
      // (the same discrete equations: the step's ledger, its storage changes over h, carries I2; the
      // state's reading is the instant's current at the step's end, the ramp's slope there)
      near(ts.terminals[side].ledger.current, I2, 1e-6, `${name}, step ${k}: the twin's current`);
    }
  }
});

test('branch traced in a held current through a reverse diode\'s tiny currents reads the row at a cut: each point the voltage-held device at its V', () => {
  // (before: refused at its first tangent, the bordered solve not converging, from rest to −1 V's current)
  const vm = compile(fx.diode()), I = solution(vm, solve(vm, null, { V: { left: -1 } }).state).terminals.left.current;
  const im = compile(drive(fx.diode(), 'left', { I: 0 })), b = branch(im, solve(im, null).state, { terminal: 'left', to: I, stability: false });
  assert.ok(b.ok, b.reason);
  assert.ok(Math.abs(b.points.at(-1).V + 1) < 1e-9, `it ends at ${b.points.at(-1).V} V`);
  for (const p of b.points.slice(1)) {
    const v = solve(vm, null, { V: { left: p.V } });
    assert.ok(v.ok, v.reason);
    near(solution(vm, v.state).terminals.left.current, p.I, 1e-10, `the point at ${p.V} V`);
  }
});

test('a gate held at a current: its plate\'s charge, a pinned contact\'s Gauss readback, is a law; Q = I·t, kept at I = 0, the voltage-held gate\'s at that V', () => {
  // A held current at a pinned contact was refused at compile: its charge would be a conserved
  // amount in the contact's Gauss readback, which no law summed. The law now sums the readback's
  // displacement channels (by their rates) and the charge booked there. Truth: the charge passed,
  // I·t; the voltage-held gate at the voltage the held one settles to; its 1/Y.
  const mos = sf.mos(0.8), m = compile(drive(mos, 'right', { I: 0 }));
  const charged = at(m, null, { I: { right: 1e-3 } }, { t1: 1e-4 });
  near(solution(m, charged).terminals.right.charge, 1e-7, 1e-12, 'Q = I·t');
  const r = solve(m, at(m, charged, { I: { right: 0 } }, { t1: 1 }), { I: { right: 0 } });
  assert.ok(r.ok, r.reason);
  const s = solution(m, r.state), V = s.terminals.right.V;
  near(s.terminals.right.charge, 1e-7, 1e-12, 'kept at I = 0');
  const vm = compile(mos), vs = solve(vm, null, { V: { right: V } });
  assert.ok(vs.ok, vs.reason);
  near(solution(vm, vs.state).terminals.right.charge, 1e-7, 1e-9, `the voltage-held gate at ${V} V`);
  const omegas = [1, 1e3, 1e6], zi = impedance(m, r.state, { terminals: ['right'], omegas }), zv = impedance(vm, vs.state, { terminals: ['right'], omegas });
  assert.ok(zi.ok && zv.ok, JSON.stringify(zi.points.map((p) => p.reason)));
  for (let q = 0; q < omegas.length; q++) cnear([zi.Z.re[q], zi.Z.im[q]], [zv.Z.re[q], zv.Z.im[q]], 1e-10, `ω ${omegas[q]}: Z at held I`);
});

test('stability at a held current lists both modes of a pair the current makes, in order: the charged well at B = 12 and B = 16', () => {
  // A mode weakly coupled to the terminal, nearly degenerate with a coupled one: held at a current
  // they repel into a pair (B = 12 at 0.2 V: −5670361.59 and −5670494.81, 2.3e-5 apart, either side
  // of the voltage-held pole at −5670422.7). With modes: 6 the default search returned −5670494.81
  // and then −5771544.12, the slower −5670361.59 missed between them, ok (the drives' cold review,
  // finding 5): its list reached past every converged window. Truth: a search shifted to the pair,
  // its basis 64; and at B = 12, the voltage-held Y changing sign around each (impedance, no search).
  for (const [B, brackets] of [[12, [[-5670370, -5670350], [-5670550, -5670450]]], [16, null]]) {
    const def = fx.chargedWell(B), heldV = steady(def, { V: { right: 0.2 } });
    const heldI = steady(drive(def, 'right', { I: heldV.sol.terminals.right.current }));
    const r = stability(heldI.m, heldI.s, { modes: 6 });
    assert.ok(r.ok, r.reason);
    assert.equal(r.modes.length, 6);
    for (let i = 1; i < 6; i++) assert.ok(r.modes[i].lambda.re <= r.modes[i - 1].lambda.re, `B = ${B}: in order at ${i}`);
    const [a, b] = [r.modes[4], r.modes[5]];
    const mid = 0.5 * (a.lambda.re + b.lambda.re), ref = stability(heldI.m, heldI.s, { modes: 8, shifts: [0, mid], dimension: 64 });
    assert.ok(ref.ok, ref.reason);
    const pair = ref.modes.map((m) => m.lambda.re).filter((x) => Math.abs(x - mid) < 1e-4 * Math.abs(mid)).sort((x, y) => y - x);
    assert.equal(pair.length, 2, `B = ${B}: the shifted search's pair: ${ref.modes.map((m) => m.lambda.re)}`);
    near(a.lambda.re, pair[0], 1e-9, `B = ${B}: the pair's slower`);
    near(b.lambda.re, pair[1], 1e-9, `B = ${B}: the pair's faster`);
    assert.ok(Math.abs(a.lambda.re - b.lambda.re) < 1e-4 * Math.abs(a.lambda.re), `B = ${B}: a pair (${a.lambda.re}, ${b.lambda.re})`);
    if (brackets) {
      for (const [[lo, hi], mode] of brackets.map((x, k) => [x, [a, b][k]])) {
        const y = impedance(heldV.m, heldV.s, { terminals: ['right'], rates: [lo, hi] });
        assert.ok(y.ok && y.Y.re[0] * y.Y.re[1] < 0, `B = ${B}: the voltage-held Y changes sign on [${lo}, ${hi}]`);
        assert.ok(mode.lambda.re > lo && mode.lambda.re < hi, `B = ${B}: ${mode.lambda.re} in [${lo}, ${hi}]`);
      }
    }
  }
});

test('the consistency harness under a held current and through a resistance, with the voltage-held twin', () => {
  for (const [name, def, side] of [['diode', fx.diode({ Va: 0.3 }), 'left'], ['resistor', fx.resistor({ V: 0.01 }), 'right']]) {
    const vm = compile(def), vs = solve(vm, null).state, I = solution(vm, vs).terminals[side].current;
    const im = compile(drive(def, side, { I })), r = checkConsistency(im, solve(im, null).state, { terminal: side, twin: { model: vm, state: vs } });
    const show = r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n');
    assert.ok(r.ok, show);
    for (const c of ['Z(0) vs fresh solves', 'Z(0) vs branch', 'decay vs advance', 'pole of Z', 'zero of the voltage-held Y']) assert.equal(r.checks.find((x) => x.name === c)?.pass, true, `${name}, ${c}:\n${show}`);
    const V = def.contacts[side].V ?? 0, rm = compile(drive(def, side, { V, R: 1e-6 })), rr = checkConsistency(rm, solve(rm, null).state, { terminal: side });
    assert.ok(rr.ok, rr.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
    assert.equal(rr.checks.find((x) => x.name === 'Y(0) vs fresh solves')?.pass, true, `${name} behind R`);
  }
});

test('mirror and permutation at held current: the mirrored diode driven at its p contact, and its species reversed, give the same Z and modes', () => {
  const I = 0.2, omegas = [0, 1e6];
  const base = (() => { const m = compile(drive(fx.diode(), 'left', { I })), s = solve(m, null).state; return { m, s, z: impedance(m, s, { terminals: ['left'], omegas }), st: stability(m, s, { modes: 2 }) }; })();
  const permuted = fx.diode(); permuted.species = [...permuted.species].reverse();
  for (const [name, def, side] of [['mirrored', drive(fx.diode({ mirrored: true }), 'right', { I }), 'right'], ['species reversed', drive(permuted, 'left', { I }), 'left']]) {
    const m = compile(def), s = solve(m, null);
    assert.ok(s.ok, `${name}: ${s.reason}`);
    const z = impedance(m, s.state, { terminals: [side], omegas }), st = stability(m, s.state, { modes: 2 });
    assert.ok(z.ok && st.ok, `${name}: ${z.reason ?? st.reason}`);
    for (let q = 0; q < omegas.length; q++) cnear([z.Z.re[q], z.Z.im[q]], [base.z.Z.re[q], base.z.Z.im[q]], 1e-8, `${name}, ω ${omegas[q]}: Z`);
    st.modes.forEach((mode, j) => near(mode.lambda.re, base.st.modes[j].lambda.re, 1e-6, `${name}: mode ${j}`));
  }
});

test('a definition\'s R: 0 is no resistance: the terminal is held at V, as by a call\'s', async () => {
  const { compile: build } = await import('../src/index.js'), { ohmic } = await import('../src/kit.js');
  const bar = (right) => build({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { Cu: { conductor: { species: 'e-', conductivity: 5.96e7 } } },
    regions: [{ name: 'bar', material: 'Cu', length: 0.01 }], contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right } });
  const end = (o) => ohmic({ carriers: ['e-'], V: 1e-3, ...o }), I = (dev, o) => dev.solve(o).terminals.right.current, plain = I(bar(end()));
  assert.deepEqual([I(bar(end({ R: 0 }))), I(bar({ ...end(), R: 0 })), I(bar(end({ R: 1e-9 })), { R: { right: 0 } })], [plain, plain, plain]);
  // (and a slider of R starting there: I = V/(R + L/σ))
  assert.ok(Math.abs(I(bar(end({ R: 0 })), { V: { right: 1e-3 }, R: { right: 1e-9 } }) / (1e-3 / (1e-9 + 0.01 / 5.96e7)) - 1) < 1e-9);
  assert.deepEqual(ohmic({ I: 1, R: 0 }), ohmic({ I: 1 }));
  assert.throws(() => ohmic({ V: 0, R: -1 }), /R must be a series resistance ≥ 0/);
});
