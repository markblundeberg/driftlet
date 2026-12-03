// Two transients that refused where they should follow, at a held current on strictly neutral (ε = 0)
// electrolytes (2.0/jump-refusals), and the one place such a device truly has nothing to follow.
// 1. Fixed steps at a held current on a capacitive, Faradaic port beside a neutral electrolyte (stress2's
//    react 1, here on 30 nodes): every step of 1e-13 to 1e-10 s refused, "the storage and flux at a cut …
//    do not balance". Each step's correction there is the mode that moves φ̂ and every level by z·δ at
//    fixed amounts; at a quiet box it moves an input η − z·φ̂ by an ulp of δ, or by exactly 0, and the
//    audit held such a box to BDF2's history term's rounding alone (b·ΔS_old, an ulp of the step
//    before's δ) against a flux of ~1e-34 mol/m² a step. A store's drift now counts its inputs'
//    rounding under the last correction, 8ε of their terms, as a channel's does.
// 2. A current step into an anion exchanger through a 'bulk' K⁺ contact (fixed charge 1000 mol/m³, K⁺
//    its co-ion at 0.1 mM, A⁻ blocked at the contact): every jump of 5 A/m² or more refused at t ≈ 1e-28
//    s, "Newton stalled at φ". At h = 0 the jump read the held current from the K⁺ supply alone, so K⁺
//    carried all of it out of the end box at 0.1 mM, the device I/t_K (2e4 A/m² at 1 A/m²), every
//    potential 70.15 RT per A/m² off. The end box's charge continuity, every species there, is the row.
// 3. Past Sand's transition time, extracting the co-ion, the contact has no carrier left: refused, as
//    it should be, but saying so.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { bath, check } from '../src2/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';

function checked(r) {
  assert.ok(r.ok, r.reason);
  const bad = check(r, { refine: false }).items.filter((it) => it.ok === false);
  assert.deepEqual(bad.map((it) => `${it.name}: ${it.summary}`), []);
}

test('fixed steps at a held current on a port beside a strictly neutral electrolyte follow it, at every step size', () => {
  const L = 1e-5;
  const def = {
    T: 300,
    species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'M+', z: 1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283000 }, 'Cl-': { D: 2.03e-9, mu0: -131000 }, 'M+': { D: 1e-9, mu0: 70000 } } } },
    regions: [{ name: 'r0', material: 'water', length: L, c0: { 'K+': 30, 'M+': 50, 'Cl-': 80 } }, { name: 'r1', material: 'water', length: L, c0: { 'K+': 20, 'M+': 60, 'Cl-': 80 } }],
    interfaces: { 'r0|r1': { phi: 'uncharged', species: {} } },
    contacts: { left: { bath: { c: { 'K+': 20, 'Cl-': 20 }, reference: 'Cl-', sealed: ['M+'] }, V: 0 }, right: { phi: 'uncharged' } },
    ports: { el: { region: 'r1', window: [L, 2 * L], terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 }, reactions: [{ equation: 'M+ + e- = M(s)', fixed: { 'M(s)': 0 }, k0: 2e-8, alpha: 0.5 }] } },
    grid: { hmin: 4e-7, hmax: 3e-6 },
  };
  const dev = compile(def), rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  for (const h of [1e-13, 1e-12, 1e-11, 1e-10]) {
    const r = dev.advance({ from: rest, by: 30 * h, I: { el: 1e-3 }, step: h });
    checked(r);
    // the same time by adaptive steps, a second route: the port's V within 1e-3 of its move from rest
    const a = dev.advance({ from: rest, by: 30 * h, I: { el: 1e-3 } });
    assert.ok(a.ok, a.reason);
    const moved = a.terminals.el.V - rest.terminals.el.V;
    assert.ok(Math.abs(r.terminals.el.V - a.terminals.el.V) <= 1e-3 * Math.abs(moved), `h ${h}: fixed ${r.terminals.el.V}, adaptive ${a.terminals.el.V}, moved ${moved}`);
  }
});
