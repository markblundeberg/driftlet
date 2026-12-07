// A voltage jump beside a metal no contact holds through the metal's own cell: behind a port's
// conductance, behind its contact's resistance, or floating. No finite resistance passes an impulse,
// so the metal keeps its charge at the jump, and what follows is the circuit's RC (step-start.js
// conductorIslands). Each case against its closed form, two ideal capacitors (an oxide in series
// with its faces' capacitances, ideal metals) and the resistance, and where a second spelling exists
// against it too. Before (the oracle's F1, 2.0/oracle-fixes-a): a gate behind a port's conductance
// moved rigidly with its port's drive, its whole C·ΔV passed through G as an impulse, and its current
// was 1e-31 A/m² where the RC starts at 108; a jump beside a metal behind its contact's R, or beside
// a floating one, was refused ("the jump charges do not balance"); a source jump behind R on a
// double-layer cell stalled at 2e-14 s.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, EPS0 } from '../src/index.js';

const metal = (sigma) => ({ conductor: { species: 'e-', conductivity: sigma } });
const series = (...c) => 1 / c.reduce((s, x) => s + 1 / x, 0);
const held = (rest) => ({ terminal: 'e-', species: { 'e-': 'equilibrium' }, ...rest });
const close = (got, want, rel, what) => assert.ok(Math.abs(got - want) <= rel * Math.abs(want), `${what}: ${got} against the closed form ${want}`);

// Cu | SiO₂ 5.6 nm | Au gate | SiO₂ 3.2 nm | Cu, the faces 1000 F/m² (the oxides dominate): the oracle's
// device. gate: the gate's port, or none (floating).
const C_FACE = 1e3, dL = 5.6e-9, dR = 3.2e-9;
const CL = series(3.9 * EPS0 / dL, C_FACE, C_FACE), CR = series(3.9 * EPS0 / dR, C_FACE, C_FACE);
function stack(gate) {
  return {
    T: 300, species: [{ name: 'e-', z: -1 }],
    materials: { Cu: metal(5.96e7), Au: metal(4.5e7), SiO2: { epsr: 3.9, species: {} } },
    regions: [
      { name: 'cuL', material: 'Cu', length: 20e-9 }, { name: 'oxL', material: 'SiO2', length: dL, grid: { hmax: dL / 4 } },
      { name: 'fg', material: 'Au', length: 16e-9 }, { name: 'oxR', material: 'SiO2', length: dR, grid: { hmax: dR / 4 } },
      { name: 'cuR', material: 'Cu', length: 20e-9 },
    ],
    interfaces: Object.fromEntries(['cuL|oxL', 'oxL|fg', 'fg|oxR', 'oxR|cuR'].map((k) => [k, { capacitance: { C: C_FACE, zeroCharge: 0 } }])),
    contacts: { left: held({ V: 0 }), right: held({ V: 0 }) },
    ...(gate && { ports: { gate: { region: 'fg', terminal: 'e-', V: 0, ...gate } } }),
  };
}

// The gate behind G: the right jumps by ΔV, the gate's level jumps by ΔV·C_R/(C_L + C_R) with its
// charge kept, and relaxes to its port's 0 V with τ = (C_L + C_R)/G; its port's current is −G·V_gate(t).
// The same resistance written as the drive's R = 1/G on an ideal link is the second route. (Measured: both
// −107.993 A/m² at 1 ns and −39.7298 at τ, the closed form's digits.)
test('a gate behind its port\'s conductance: a jump beside it is the RC, as the drive\'s R = 1/G', () => {
  const G = 565.7, dV = 0.3, tau = (CL + CR) / G, I0 = G * dV * CR / (CL + CR);
  for (const [label, gate] of [['conductance G', { species: { 'e-': { type: 'conductance', G } } }], ['R = 1/G', { species: { 'e-': 'equilibrium' }, R: 1 / G }]]) {
    const dev = compile(stack(gate)), s0 = dev.solve({});
    assert.ok(s0.ok, s0.reason);
    for (const t of [1e-9, tau]) {
      const r = dev.advance({ from: s0, to: t, V: { right: dV }, rtol: 1e-6 });
      assert.ok(r.ok, `${label} at ${t}: ${r.reason}`);
      close(r.terminals.gate.current, -I0 * Math.exp(-t / tau), 1e-4, `${label}: the gate's current at ${t.toExponential(2)} s`);
      // (Kirchhoff, and the jump's impulse: the gate's charge kept, the right's the series pair's C·ΔV)
      const sum = r.terminals.left.current + r.terminals.right.current + r.terminals.gate.current;
      assert.ok(Math.abs(sum) <= 1e-6 * I0, `${label}: the currents sum to ${sum}`);
      const [jump] = r.impulses;
      assert.ok(Math.abs(jump.terminals.gate.charge) <= 1e-12 * CR * dV, `${label}: the gate passed ${jump.terminals.gate.charge} C/m² at the jump`);
      close(jump.terminals.right.charge, CL * CR / (CL + CR) * dV, 1e-6, `${label}: the right's impulse`);
    }
  }
});

// The port's own drive jumps: the gate keeps its charge, so its level is where it was, and the port
// passes G·ΔV at once, relaxing with the same τ: +G·ΔV·e^(−t/τ) (into the device).
test('a gate behind its port\'s conductance: its port\'s own jump passes G·ΔV, then relaxes', () => {
  const G = 565.7, dV = 0.2, tau = (CL + CR) / G;
  const dev = compile(stack({ species: { 'e-': { type: 'conductance', G } } })), s0 = dev.solve({});
  for (const t of [1e-9, tau]) {
    const r = dev.advance({ from: s0, to: t, V: { gate: dV }, rtol: 1e-6 });
    assert.ok(r.ok, r.reason);
    close(r.terminals.gate.current, G * dV * Math.exp(-t / tau), 1e-4, `the gate's current at ${t.toExponential(2)} s`);
  }
});

// A floating gate (no port, the oracle's F8): its charge kept, its level jumps by ΔV·C_R/(C_L + C_R),
// and the right passes the series pair's C·ΔV, the left its negative.
test('a floating gate: a jump beside it keeps its charge, its level by the capacitive divider', () => {
  const dV = 0.3, dev = compile(stack(null)), s0 = dev.solve({});
  const r = dev.advance({ from: s0, to: 1e-9, V: { right: dV }, rtol: 1e-6 });
  assert.ok(r.ok, r.reason);
  const F = 96485.33212, g = r.region.indexOf(2);
  close(r.mu['e-'][g] / -F, dV * CR / (CL + CR), 1e-6, 'the gate\'s level (V)');
  close(r.impulses[0].terminals.right.charge, CL * CR / (CL + CR) * dV, 1e-6, 'the right\'s impulse');
  close(-r.impulses[0].terminals.left.charge, CL * CR / (CL + CR) * dV, 1e-6, 'the left\'s impulse');
});

// Cu | SiO₂ 5 nm | Cu, the right behind R: either jump, the far contact's or the source's own, is the
// series RC, ΔV/R·e^(−t/RC).
test('a metal behind its contact\'s resistance: a jump on either side is the series RC', () => {
  const d = 5e-9, R = 1e-3, dV = 0.2, C = series(3.9 * EPS0 / d, C_FACE, C_FACE), tau = R * C;
  const dev = compile({
    T: 300, species: [{ name: 'e-', z: -1 }], materials: { Cu: metal(5.96e7), SiO2: { epsr: 3.9, species: {} } },
    regions: [{ name: 'a', material: 'Cu', length: 20e-9 }, { name: 'ox', material: 'SiO2', length: d, grid: { hmax: d / 4 } }, { name: 'b', material: 'Cu', length: 20e-9 }],
    interfaces: { 'a|ox': { capacitance: { C: C_FACE, zeroCharge: 0 } }, 'ox|b': { capacitance: { C: C_FACE, zeroCharge: 0 } } },
    contacts: { left: held({ V: 0 }), right: held({ V: 0, R }) },
  });
  const s0 = dev.solve({});
  for (const [label, V, sign] of [['the far contact jumps', { left: dV }, -1], ['the source jumps', { right: dV }, 1]]) {
    for (const t of [1e-3 * tau, tau]) {
      const r = dev.advance({ from: s0, to: t, V, rtol: 1e-6 });
      assert.ok(r.ok, `${label}: ${r.reason}`);
      close(r.terminals.right.current, sign * (dV / R) * Math.exp(-t / tau), 1e-4, `${label}: the right's current at ${t.toExponential(2)} s`);
    }
  }
});

// Pt | KCl 100 mM (ε = 0) | Pt, blocking double layers (C 0.2 F/m² behind a diffuse layer, Gouy–Chapman's
// ε/λ_D at zero charge), the right behind R: before the ions move (t ≪ L²/D) the cell is R + L/σ in series
// with the two faces, I = ΔV/R_t·e^(−t/τ), τ = R_t·C_f/2. A 5 mV jump, the diffuse layers linear.
// (Before, the source's jump stalled at 2e-14 s; the far contact's was right, the electrolyte's φ̂ not
// moving at it.)
test('a double-layer cell behind its contact\'s resistance: a jump on either side is the series RC', () => {
  const F = 96485.33212, RT = 8.314462618 * 300, c = 100, D = 2e-9, Lw = 1e-4, C = 0.2, R = 1e-2, dV = 0.005;
  const lD = Math.sqrt(78.3 * EPS0 * RT / (F * F * 2 * c)), Cf = series(C, 78.3 * EPS0 / lD);
  const Rt = R + Lw / (F * F / RT * 2 * D * c), tau = Rt * Cf / 2;
  const face = { capacitance: { C, zeroCharge: 0 }, diffuse: { epsr: 78.3 } };
  const dev = compile({
    T: 300, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }, { name: 'e-', z: -1 }],
    materials: { Pt: metal(1e7), water: { epsr: 0, species: { 'K+': { D, mu0: 0, cRef: 1000 }, 'Cl-': { D, mu0: 0, cRef: 1000 } } } },
    regions: [{ name: 'a', material: 'Pt', length: 1e-6 }, { name: 'w', material: 'water', length: Lw, c0: { 'K+': c, 'Cl-': c } }, { name: 'b', material: 'Pt', length: 1e-6 }],
    interfaces: { 'a|w': face, 'w|b': face },
    contacts: { left: held({ V: 0 }), right: held({ V: 0, R }) },
  });
  const s0 = dev.solve({});
  for (const [label, V, sign] of [['the far contact jumps', { left: dV }, -1], ['the source jumps', { right: dV }, 1]]) {
    for (const t of [1e-3 * tau, 0.1 * tau]) {
      const r = dev.advance({ from: s0, to: t, V, rtol: 1e-6 });
      assert.ok(r.ok, `${label}: ${r.reason}`);
      close(r.terminals.right.current, sign * (dV / Rt) * Math.exp(-t / tau), 1e-4, `${label}: the right's current at ${t.toExponential(2)} s`);
    }
  }
});
