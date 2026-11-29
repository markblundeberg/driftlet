// Floating regions (src2/impedance.js, "Islands"): a MOS capacitor in inversion, an open-base npn,
// a thyristor's two inner layers, a well behind barriers. Each was refused at low ω (its pencil
// singular to working precision) until its island got a border row. The reference values are the
// linear response of the same discrete device about the same steady state by an independent model
// in 70 digits (the cold review's refmp.py: a textbook box scheme in other variables, linearised by
// central differences, banded elimination; ~/.cache/driftlet-claude/2.0/impedance-review/,
// ref-fool4/ and ref-fool/, taken to 1e-20 of themselves at 140 digits). Beside them, routes in this
// tree that share no stencils with impedance: two steady solves.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import * as fx from './slice-fixtures.js';
import { steady, Z, dIdV, c, F } from './impedance-helpers.js';

const layer = (type, N, length) => ({ material: 'Si', length, fixedCharge: (type === 'n' ? 1 : -1) * fx.perCm3(N) * F });
const stack = (layers, Va) => ({ T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si: fx.silicon() }, regions: layers, contacts: { left: fx.ohmic(Va), right: fx.ohmic(0) } });
const mos = (Vg) => ({
  T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si: fx.silicon(), ox: { epsr: 3.9, species: {} } },
  regions: [{ material: 'Si', length: 2e-6, fixedCharge: -fx.perCm3(1e16) * F }, { material: 'ox', length: 1e-8, grid: { minCells: 8 } }],
  interfaces: [{ dipole: 0 }], contacts: { left: fx.ohmic(0), right: { V: Vg, phi: 'pinned', zeroCharge: 0 } },
});
const well = (B) => { const d = fx.chargedWell(B); return { ...d, contacts: { left: d.contacts.left, right: { ...d.contacts.right, V: 0 } } }; };
const against = (r, refs, what, tol = 1e-12) => {
  for (const [w, re, im] of refs) {
    const q = r.omega.indexOf(w), y = [r.Y.re[q], r.Y.im[q]];
    assert.ok(r.points[q].ok, `${what}, ω ${w}: ${r.points[q].reason}`);
    assert.ok(c.abs(c.sub(y, [re, im])) <= tol * c.abs([re, im]), `${what}, ω ${w}: Y ${y} vs the reference ${re} ${im}`);
  }
};

test('a MOS capacitor in inversion: C(ω) from its quasi-static value to its high-frequency one, and Y(0) = 0', () => {
  // p-Si 1e16 cm⁻³ under 10 nm of oxide, the gate at +0.8 V: the inversion layer's electrons reach
  // the bulk only as minority carriers, 1e-17 of the layer's own conductance. Its charge follows a
  // slow gate (C = 3.27881e-3 F/m², the oxide's with the layer behind it) and not a fast one
  // (2.97603e-4: depletion in series), the step between 1e-3 and 1 rad/s.
  const { model, state } = steady(mos(0.8));
  const omegas = [0, 1e-9, 1e-3, 1, 1e3];
  const r = Z(model, state, omegas);
  assert.ok(r.diagnostics.islands.length >= 1, 'the inversion layer is an island');
  assert.ok(r.Y.re[0] === 0 && r.Y.im[0] === 0, `Y(0) ${r.Y.re[0]} ${r.Y.im[0]}: the oxide blocks`);
  against(r, [
    [1e-9, 1.80014367098448840999926341868e-19, 3.27880828680338954254134885375e-12],
    [1e-3, 1.79360398284133771821712380448e-7, 3.26797795407531351346179130046e-6],
    [1, 4.93580045454878647568511785715e-5, 2.98420101260350505079517160586e-4],
    [1e3, 4.93735480985167750681771314394e-5, 2.97602687546442057022607953754e-1],
  ], 'MOS');
  // the quasi-static capacitance by a route that shares no stencils: the gate's charge in two steady
  // solves, dQ/dV (central differences, ±0.1 mV)
  const Q = (V) => {
    const s = solve(model, state, { V: { left: 0, right: V } });
    assert.ok(s.ok, s.reason);
    return solution(model, s.state).terminals.right.charge;
  };
  const dQdV = (Q(0.8001) - Q(0.7999)) / 2e-4, C = r.Y.im[1] / 1e-9;
  assert.ok(Math.abs(C / dQdV - 1) < 1e-6, `C at 1e-9 rad/s ${C} vs dQ/dV ${dQdV}`);
});

test('an open-base npn, a thyristor\'s two floating layers and a well behind B = 28 barriers: Y at low ω and at DC', () => {
  // The npn's base holes and the pnpn's inner electrons and holes are held only by junction leaks.
  // Y(0) by two steady solves too (dI/dV, central differences); the well at 1e-12 and 1e-9 rad/s,
  // where the operator's exchanges, taken for digits lost elsewhere, had left a face's multiplier
  // singular.
  const npn = steady(stack([layer('n', 1e18, 5e-7), layer('p', 1e17, 2e-7), layer('n', 1e16, 1e-6)], 0));
  const r = Z(npn.model, npn.state, [0, 1e-3, 1, 1e6], { terminals: ['left'] });
  assert.ok(r.diagnostics.islands.length >= 1, 'the base is an island');
  against(r, [
    [0, 1.44417913860298755914717322791e-4, 0],
    [1e-3, 1.44435454705997027683796017203e-4, 9.08718828266342169066038212699e-7],
    [1, 1.70067945195206827617251288012e-4, 2.38675481649021024750633631989e-4],
    [1e6, 3.5669955797118522345392620213e-4, 2.37694240379028355338991402054e2],
  ], 'npn, base open');
  // (central differences converge as dV², 2.2e-6 off at 0.1 mV, to a floor of 3e-7 near 30 µV:
  // Richardson on 0.2 and 0.1 mV is within 3.2e-8)
  const G = (4 * dIdV(npn.model, npn.state, 'left', 1e-4) - dIdV(npn.model, npn.state, 'left', 2e-4)) / 3;
  assert.ok(Math.abs(r.Y.re[0] / G - 1) < 1e-6, `npn Y(0) ${r.Y.re[0]} vs dI/dV ${G}`);
  const pnpn = steady(stack([layer('p', 1e18, 3e-7), layer('n', 1e15, 1e-6), layer('p', 1e17, 3e-7), layer('n', 1e18, 3e-7)], 0));
  against(Z(pnpn.model, pnpn.state, [1e-12, 1e-6, 1], { terminals: ['left'] }), [
    [1e-12, 4.26247064881074532976948483234e-6, 9.34760710954579444147812931079e-16],
    [1e-6, 4.26247064881074533487335400487e-6, 9.34760710954579420649297331133e-10],
    [1, 4.26247575267991786794722675804e-6, 9.34760710954579431550695681967e-4],
  ], 'pnpn');
  const w = steady(well(28));
  against(Z(w.model, w.state, [1e-12, 1e-9]), [
    [1e-12, 1.61147779485922031319652388975e-6, 3.11207097844837413695725624807e-15],
    [1e-9, 1.61147779485922031319709486002e-6, 3.11207097844837439337616970771e-12],
  ], 'well B = 28');
});

test('the island border is exact where nothing floats: on and off, the same Y', () => {
  // A row operation and a renaming: on devices it needn't touch (and on one it does, at a frequency
  // where it isn't needed), islands: false gives the same answer.
  for (const [name, def, side, omegas] of [
    ['salt cell', fx.salt({ V: 0 }), 'right', [1, 1e6]],
    ['diode at 0.3 V', fx.diode({ Va: 0.3 }), 'left', [0, 1e6]],
    ['npn, base open, at 1e3 rad/s', stack([layer('n', 1e18, 5e-7), layer('p', 1e17, 2e-7), layer('n', 1e16, 1e-6)], 0), 'left', [1e3, 1e8]],
  ]) {
    const { model, state } = steady(def);
    const on = Z(model, state, omegas, { terminals: [side] }), off = Z(model, state, omegas, { terminals: [side], islands: false });
    for (let q = 0; q < omegas.length; q++) {
      const a = [on.Y.re[q], on.Y.im[q]], b = [off.Y.re[q], off.Y.im[q]];
      assert.ok(c.abs(c.sub(a, b)) <= 1e-12 * c.abs(a), `${name}, ω ${omegas[q]}: ${a} vs ${b}`);
    }
  }
  // and where the island is needed, off is refused, never wrong
  const { model, state } = steady(mos(0.8));
  const off = impedance(model, state, { omegas: [0, 1e-9], islands: false });
  for (const p of off.points) assert.equal(p.ok, false, 'without its island the MOS at low ω is refused');
});
