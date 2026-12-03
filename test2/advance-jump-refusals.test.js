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

// The exchanger: K⁺ open at the face to a 10 mM bath, so at rest its Donnan co-ion is
// c_K = (−X + √(X² + 4·10²))/2 = 0.09999 mM in the pool.
const X = 1000, DK = 1e-9, DA = 2e-9, Lx = 1e-5, T = 300, RT = GAS_CONSTANT * T;
const exchanger = (hmin, open = true) => compile({
  T, species: [{ name: 'K', z: 1, cRef: 1000 }, { name: 'A', z: -1, cRef: 1000 }],
  materials: { water: { epsr: 0, species: { K: { D: DK, mu0: 0 }, A: { D: DA, mu0: 0 } } } },
  regions: [{ name: 'pool', material: 'water', length: Lx, fixedCharge: X * FARADAY, c0: { K: 1, A: 1 + X } },
    { name: 'bath', material: 'water', length: Lx, c0: { K: 10, A: 10 } }],
  interfaces: { 'pool|bath': { phi: 'uncharged', ...(open ? {} : { species: { K: 'blocked' } }) } },
  contacts: { left: { I: 0, terminal: 'K', phi: 'bulk', species: { K: 'equilibrium' } }, right: bath({ K: 10, A: 10 }, { reference: 'A', V: 0 }) },
  grid: { hmin, hmax: Lx / 8 },
});
const cK = (-X + Math.sqrt(X * X + 400)) / 2, cA = cK + X, g = FARADAY * FARADAY / RT;
const tK = DK * cK / (DK * cK + DA * cA);
// co-ion at the contact under a held current I from t = 0 (semi-infinite, D_K, the flux (1 − t_K)·I/F
// into the box: K⁺ in, at the field's share t_K out): c₀ + 2(1 − t_K)(I/F)·√(t/(π·D_K))
const sand = (I, t) => cK + 2 * (1 - tK) * (I / FARADAY) * Math.sqrt(t / (Math.PI * DK));

test('a current step into an anion exchanger: the jump is the ohmic drop, and the co-ion at the contact moves as √t', () => {
  // the jump, on a coarse grid: the drop of I through the pool and the bath at rest
  const coarse = exchanger(1e-7), rest = coarse.solve();
  assert.ok(rest.ok, rest.reason);
  assert.ok(Math.abs(rest.c.K[0] / cK - 1) < 1e-9, `rest co-ion ${rest.c.K[0]} against ${cK}`);
  const R = Lx / (g * (DK * cK + DA * cA)) + Lx / (g * (DK + DA) * 10);
  for (const I of [10, -10]) {
    const r = coarse.advance({ from: rest, by: 1e-12, I: { left: I } });
    checked(r);
    const dV = r.terminals.left.V - rest.terminals.left.V;
    assert.ok(Math.abs(dV / (I * R) - 1) < 1e-4, `I ${I}: jump ${dV} V against I·R ${I * R} V`);
  }
  // the co-ion, on a grid that resolves its diffusion length √(D_K·t) = 3.2e-7 m at 1e-4 s
  const fine = exchanger(1e-8), from = fine.solve();
  assert.ok(from.ok, from.reason);
  for (const I of [10, -10]) {
    const r = fine.advance({ from, by: 1e-4, I: { left: I } });
    checked(r);
    const moved = r.c.K[0] - cK, expected = sand(I, 1e-4) - cK;
    assert.ok(Math.abs(moved / expected - 1) < 3e-3, `I ${I}: c_K(0) moved ${moved} against ${expected}`);
  }
});

test('the same exchanger with K⁺ blocked at its face takes 100 A/m², the pool gaining exactly I·t/F of it', () => {
  const dev = exchanger(1e-7, false), rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  const r = dev.advance({ from: rest, by: 1e-6, I: { left: 100 } });
  checked(r);
  const inventory = (s) => { let q = 0; for (let i = 1; i < s.x.length; i++) if (s.x[i] <= Lx) q += 0.5 * (s.c.K[i - 1] + s.c.K[i]) * (s.x[i] - s.x[i - 1]); return q; };
  const gained = inventory(r) - inventory(rest), expected = 100 * 1e-6 / FARADAY;
  assert.ok(Math.abs(gained / expected - 1) < 1e-8, `gained ${gained} against I·t/F ${expected}`);
});

test('extracting the co-ion past Sand\'s transition time is refused, naming the exhausted carrier, at the transition time', () => {
  const dev = exchanger(1e-8), rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  for (const I of [-10, -20]) {
    // τ = π·D_K·(F·c₀ / (2(1 − t_K)|I|))²: 7.31e-4 s at 10 A/m², a quarter of it at 20
    const q = FARADAY * cK / (2 * (1 - tK) * Math.abs(I)), tau = Math.PI * DK * q * q;
    const before = dev.advance({ from: rest, by: 0.95 * tau, I: { left: I } });
    assert.ok(before.ok, before.reason);
    const r = dev.advance({ from: rest, by: 2 * tau, I: { left: I } });
    assert.equal(r.ok, false);
    assert.match(r.reason, /^left's V diverges under its held current: it has drawn the amount of K at x = 0 m \(node 0, the left end of region 'pool'\) down to [\d.e+-]+ of its amount at .*transition time/);
    const at = +r.reason.match(/→ [-\d.]+ V at t=([\d.e+-]+)/)[1];
    assert.ok(Math.abs(at / tau - 1) < 1e-2, `I ${I}: refused at ${at} s against τ ${tau} s`);
  }
});
