// BDF2's fixed steps across a jump in a held voltage (Device.step with method 'bdf2'). The jump's
// charge belongs to the jump: the step that takes it books it, and the step after sees the state
// just after it (t0⁺) as its history, so its current is the rate alone. A cold review (Fable 5.2)
// of 2.0's time steps found 1.26 extrapolating through the displacement from before the jump: the
// second step read DC − ω²/(1+ω)·ΔQ/dt₂, 1.713e6 A/m² where 2.231e6 is right.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Device, EPS0, FARADAY, GAS_CONSTANT } from '../src/index.js';

const AVOGADRO = 6.02214076e23, T = 300, L = 1e-6, V = 0.01, Dn = 3.6e-3, epsr = 11.7;
const ND = 1e22 / AVOGADRO, Nc = 2.8e25 / AVOGADRO;
const contact = { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 } } };
// A uniform n-type resistor with ohmic ends: after a jump ΔV its current is σΔV/L at every t > 0,
// and its ends take the geometric capacitor's charge εΔV/L at the jump itself.
const resistor = (right = {}) =>
  new Device({
    T,
    species: [{ name: 'e-', z: -1 }],
    materials: { Si: { epsr, species: { 'e-': { D: Dn, mu0: 0, cRef: Nc } } } },
    regions: [{ material: 'Si', length: L, fixedCharge: ND * FARADAY }],
    contacts: { left: { ...contact }, right: { ...contact, ...right } },
  });
const sigma = (FARADAY * FARADAY * Dn * ND) / (GAS_CONSTANT * T), dc = (sigma * V) / L, impulse = (epsr * EPS0 * V) / L;
const rel = (a, b) => Math.abs(a / b - 1);

test('bdf2 after a set() jump: the second step reads σΔV/L, the charge passed the jump and the rate', () => {
  // (the first step either way: it's backward Euler, and the history it leaves is what the second reads)
  for (const [dt, w, first] of [[1e-12, 0.5, 'bdf2'], [1e-12, 1, 'bdf2'], [1e-12, 2, 'bdf2'], [1e-13, 1, 'bdf2'], [1e-12, 1, 'be'], [1e-13, 2, 'be']]) {
    const d = resistor();
    d.solve();
    d.set({ contacts: { right: { V } } });
    const s1 = d.step(dt, { method: first }), s2 = d.step(w * dt, { method: 'bdf2' }), s3 = d.step(w * dt, { method: 'bdf2' });
    // The first step is backward Euler and books the jump: DC + εΔV/(L dt).
    assert.ok(rel(s1.terminals.right.current, dc + impulse / dt) < 1e-6, `dt ${dt}: step 1 ${s1.terminals.right.current}`);
    for (const [k, s] of [[2, s2], [3, s3]]) {
      assert.ok(rel(s.terminals.right.current, dc) < 1e-6, `dt ${dt}, ω ${w}: step ${k} reads ${s.terminals.right.current} where σΔV/L = ${dc}`);
      assert.ok(rel(-s.terminals.left.current, dc) < 1e-6, `dt ${dt}, ω ${w}: step ${k} left ${s.terminals.left.current}`);
    }
    // What passed (into the device, solver.termCharge): the jump's charge once, and DC for the
    // time since (as 1.26 already had it).
    const passed = impulse + dc * dt * (1 + 2 * w);
    assert.ok(rel(d.solver.termCharge[1], passed) < 1e-6, `dt ${dt}, ω ${w}: passed ${d.solver.termCharge[1]} where ${passed}`);
    assert.ok(Math.abs(d.solver.termCharge[1] + d.solver.termCharge[0]) < 1e-9 * passed, 'Kirchhoff in the charges');
  }
});

test('bdf2 after a declared step in a waveform: the step after the edge reads σΔV/L', () => {
  const dt = 1e-12, d = resistor({ V: { t: [0, 2 * dt, 2 * dt], values: [0, 0, V] } });
  d.solve();
  const I = [];
  for (let k = 0; k < 5; k++) I.push(d.step(dt, { method: 'bdf2' }).terminals.right.current);
  assert.ok(Math.abs(I[0]) < 1e-6 * dc && Math.abs(I[1]) < 1e-6 * dc, `before the edge: ${I.slice(0, 2)}`);
  assert.ok(rel(I[2], dc + impulse / dt) < 1e-6, `the edge's step: ${I[2]}`);
  for (const k of [3, 4]) assert.ok(rel(I[k], dc) < 1e-6, `step ${k + 1} after the edge reads ${I[k]} where ${dc}`);
});

test('bdf2 on a ramp (no jump): the charge passed is second order, as before', () => {
  // V = r t from t = 0: Q(t) = ε r t/L + σ r t²/(2L). The first step is backward Euler, high by
  // be = σ r dt²/(2L); BDF2 after it is exact on a quadratic and carries that error as
  // e_{k+1} = (4/3) e_k − (1/3) e_{k−1}, which is 1.5 be (1 − 3^−k) after k steps.
  const dt = 1e-12, n = 6, r = V / (n * dt), d = resistor({ V: { t: [0, n * dt], values: [0, V] } });
  d.solve();
  let s;
  for (let k = 0; k < n; k++) s = d.step(dt, { method: 'bdf2' });
  const t = n * dt, exact = (epsr * EPS0 * r * t) / L + (sigma * r * t * t) / (2 * L), be = (sigma * r * dt * dt) / (2 * L);
  const carried = 1.5 * be * (1 - 1 / 729); // (3^6)
  assert.ok(Math.abs(d.solver.termCharge[1] - exact - carried) < 1e-6 * exact, `passed ${d.solver.termCharge[1]} where ${exact} + ${carried}`);
  assert.ok(rel(s.terminals.right.current, (sigma * V) / L + (epsr * EPS0 * r) / L) < 1e-6, `current ${s.terminals.right.current}`);
  assert.ok(Math.abs(d.solver.termCharge[1] + d.solver.termCharge[0]) < 1e-9 * exact, 'Kirchhoff in the charges');
});

test('bdf2 after a jump in a gate port and a gate contact over a dielectric: no current after the jump', () => {
  // No carriers: every charge is Q = C·V at every instant, so after the jump nothing flows. (Through
  // the charges from before it, the second step read −½ of the jump's charge over dt at each.)
  const def = {
    species: [{ name: 'X', z: 0, cRef: 1 }],
    materials: { ox: { epsr: 3.9, species: { X: { D: 0, mu0: 0 } } } },
    regions: [{ name: 'ox', material: 'ox', length: 1e-7, c0: { X: 1 } }],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V: 0, phi: { type: 'capacitive', C: 0.01 }, zeroCharge: 0 } },
    ports: [{ name: 'gate', region: 'ox', from: 4e-8, to: 6e-8, V: 0, area: 1e7, capacitance: { C: 1e-3, zeroCharge: 0 } }],
  };
  for (const patch of [{ ports: { gate: { V: 0.1 } } }, { contacts: { right: { V: 0.1 } } }]) {
    for (const first of ['be', 'bdf2']) {
      const d = new Device(def), dt = 1e-9;
      d.solve();
      d.set(patch);
      const s1 = d.step(dt, { method: first });
      const jump = Object.values(s1.terminals).reduce((m, t) => Math.max(m, Math.abs(t.current) * dt), 0);
      assert.ok(jump > 1e-6, `the jump passes ${jump} C/m²`);
      const P1 = Array.from(d.solver.termCharge);
      for (let k = 2; k <= 3; k++) {
        const sk = d.step(dt, { method: 'bdf2' });
        for (const [name, t] of Object.entries(sk.terminals)) assert.ok(Math.abs(t.current) * dt < 1e-9 * jump, `${JSON.stringify(patch)}, first ${first}: step ${k} at ${name} reads ${t.current} A/m²`);
      }
      d.solver.termCharge.forEach((P, k) => assert.ok(Math.abs(P - P1[k]) < 1e-9 * jump, `terminal ${k} passed ${P - P1[k]} after the jump`));
    }
  }
});
