// A MOS capacitor (p-Si 1e17 cm⁻³, 5 nm SiO₂, Au) stepped from 0.6 V to 0.61 V in inversion: the gate's
// charge jumps at once by the depletion (high-frequency) capacitance, then creeps over minutes to the
// low-frequency one as the inversion layer fills by minority diffusion from the back contact (1.x's
// test/ports.test.js, "MOS without a port: … fills over minutes"; the public oracle's N5, corpus 002720).
// Before, the adaptive steps stayed pinned near 0.2 s: past it each step's Newton converged on its rows
// while the storage and flux at the cut through the e⁻ chain missed each other by more than their
// allowance (1.33e-18 against 1.21e-18 mol/m² at h = 0.228 s, of a step's flux of 4.6e-13), the
// inversion layer's level lost to the plain rows' round-off, and only a fixed step was retried on the
// island rows that resolve it; the advance stalled at 15 s ("steps of dt ≈ 0.114 s converge, dt ≈
// 0.228 s don't"), and run in pieces at 1.002e4 s. Second routes: the low-frequency C from two steady
// states, the steady state at 0.61 V node by node, and the depletion closed form for the first jump.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

const EPS0 = 8.8541878188e-12, F = 96485.33212, RT = 8.314462618 * 300;
const Si = { T: 300, epsr: 11.9, species: { 'e-': { D: 0.0038777999679653298, mu0: 0, cRef: 46.495093880867714 }, 'h+': { D: 0.001163339990389599, mu0: 108063.57197810723, cRef: 17.269606298608004 } } };
const NA = 1e23 / 6.02214076e23; // mol/m³
const mos = {
  T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: { Si, Au: { conductor: { species: 'e-', conductivity: 45167118.33785005 } }, SiO2: { epsr: 3.9, species: {} } },
  regions: [
    { name: 'p-Si', material: 'Si', length: 5e-7, fixedCharge: -F * NA },
    { name: 'oxide', material: 'SiO2', length: 5e-9, grid: { hmin: 5e-10, hmax: 1e-9 } },
    { name: 'gate', material: 'Au', length: 5e-8 },
  ],
  interfaces: [{ dipole: 0 }, { capacitance: { C: 100, zeroCharge: 0.1 } }],
  contacts: {
    left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' },
    right: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' },
  },
  grid: { hmin: 1e-10, hmax: 1e-8, ratio: 1.1 },
};
const Cox = (3.9 * EPS0) / 5e-9;
const Q = (r) => r.electrodes['oxide|gate'].charge;

test('MOS: after a gate step in inversion, the layer fills over minutes to the low-frequency charge, and the advance runs to its end', () => {
  const dev = compile(mos);
  const s = dev.solve({ V: { right: 0.6 } }), steady = dev.solve({ from: s, V: { right: 0.61 } });
  assert.ok(s.ok && steady.ok, s.reason ?? steady.reason);
  const low = (Q(steady) - Q(s)) / 0.01;
  const r = dev.advance({ from: s, to: 1e5, V: { right: 0.61 } });
  assert.ok(r.ok && r.done, r.reason);
  assert.ok(r.diagnostics.accepted < 1000, `${r.diagnostics.accepted} steps (1.x: under 1000)`);
  const C = (Q(r) - Q(s)) / 0.01;
  // (1.x's bars: the charge that arrived is the low-frequency C to 1e-6, in strong inversion, no current left)
  assert.ok(Math.abs(C / low - 1) < 1e-6 && low / Cox > 0.85, `${C / low - 1}: ${C / Cox} vs ${low / Cox} × C_ox`);
  assert.ok(Math.abs(r.terminals.right.current) < 1e-12, `still ${r.terminals.right.current} A/m² through the oxide`);
  let dmu = 0;
  for (const sp of ['e-', 'h+']) for (let i = 0; i < r.mu[sp].length; i++) if (Number.isFinite(r.mu[sp][i])) dmu = Math.max(dmu, Math.abs(r.mu[sp][i] - steady.mu[sp][i]) / RT);
  assert.ok(dmu < 1e-8, `the end is the steady state at 0.61 V: max |Δμ|/RT ${dmu}`);
});

test('MOS: the gate step\'s first jump is the depletion capacitance, the inversion layer\'s electrons not yet arrived', () => {
  const dev = compile(mos);
  const s = dev.solve({ V: { right: 0.6 } });
  const r = dev.advance({ from: s, to: 1e-3, V: { right: 0.61 } });
  assert.ok(r.ok, r.reason);
  // strong inversion's depletion width, W = √(2ε_s·2ψ_B/(qN_A)), ψ_B = V_T ln(N_A/n_i), and C_HF its
  // series with C_ox (the depletion approximation: 0.1258 C_ox here, against 0.1221 measured)
  const ni = Math.sqrt(Si.species['e-'].cRef * Si.species['h+'].cRef) * Math.exp(-Si.species['h+'].mu0 / (2 * RT));
  const es = 11.9 * EPS0, W = Math.sqrt((2 * es * 2 * (RT / F) * Math.log(NA / ni)) / (F * NA));
  const high = 1 / (1 / Cox + W / es), C = (Q(r) - Q(s)) / 0.01;
  assert.ok(Math.abs(C / high - 1) < 0.05, `${C / Cox} vs ${high / Cox} × C_ox`);
});
