// Liquid-junction potentials, φ_R − φ_L between two neutral solutions, three ways (1.x's
// test/junction.test.js on 2.0): the kit's henderson() (the two solutions mixed in one proportion at
// every point) and planck() (the steady state of constrained diffusion between two held solutions,
// by shooting), and 2.0 devices: a steady junction between two baths, and a free-diffusion junction
// stepped from a sharp boundary.
//
// The ion sets and conductivities are LJPcalc's (github.com/saglag/LJPcalc, MIT): equivalent
// conductivities from Lange's Handbook (15th ed., Table 8.32), and relative mobilities from JPCalc
// (Barry and Lynch, J. Membr. Biol. 121, 101 (1991)) for gluconate and HEPES, each D = λ·RT/(|z|F²)
// at the set's temperature. The published values: LJPcalc's and JLJP's stationary Nernst–Planck
// solutions, JPCalc's Henderson ones, Ng and Barry's measurements (J. Neurosci. Methods 56, 37
// (1995)).
//
// 2.0 differs from 1.x here in the device only: each bath names its reference (here its first anion:
// the junction's φ difference is what's read, so any reference gives it), and the free junction's
// advance runs at 2.0's default rtol (1e-3, relative; 1.x took an absolute tol of 1e-4): at 1e-4 it
// gave the same potentials to 1 nV, three times slower.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { henderson, planck, IONS } from '../src2/kit.js';
import { readFileSync } from 'node:fs';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';

const V1 = JSON.parse(readFileSync(new URL('./fixtures/v126.json', import.meta.url), 'utf8')); // 1.26's answers (fixtures/v126.mjs)
const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });

const LAMBDA = { // charge, equivalent conductivity (10⁻⁴ m² S/mol)
  K: [1, 73.5], Na: [1, 50.11], Li: [1, 38.69], Cs: [1, 77.3], Zn: [2, 52.8], Mg: [2, 53.06], Ca: [2, 59.5],
  Cl: [-1, 76.31], F: [-1, 55.4], HCO3: [-1, 44.5], H2PO4: [-1, 33], SO4: [-2, 80], Gluconate: [-1, 0.33 * 73.5], HEPES: [-1, 0.3 * 73.5],
};
const ionsAt = (T) => Object.fromEntries(Object.entries(LAMBDA).map(([n, [z, l]]) => [n, { z, D: (l * 1e-4 * GAS_CONSTANT * T) / (Math.abs(z) * FARADAY * FARADAY) }]));
// [name, °C, left (the pipette, say), right (the bath), published value (mV), what it is]
const SETS = [
  ['ZnCl₂ | KCl (JLJP)', 25, { Zn: 9, Cl: 18 }, { Zn: 0.0284, K: 3, Cl: 3.0568 }, -20.79558643, 'stationary'],
  ['NaCl | KCl, 50 mM (Ng and Barry)', 25, { Na: 50, Cl: 50 }, { K: 50, Cl: 50 }, -4.3, 'measured'],
  ['CaCl₂ + MgCl₂ | LiCl (Ng and Barry)', 25, { Ca: 50, Mg: 50, Cl: 200 }, { Li: 100, Cl: 100 }, -8.2, 'measured'],
  ['CsF | NaCl (JPCalc manual)', 20, { Na: 10, Cl: 10, Cs: 135, F: 135 }, { Na: 145, Cl: 145 }, 8.74, 'henderson'],
  ['K-gluconate pipette | bath (Figl et al. 2003)', 20, { K: 145, Na: 13, Mg: 1, HEPES: 5, Gluconate: 145, Cl: 10 }, { K: 2.81, Na: 144.98, Mg: 2, Ca: 1, HEPES: 5, Cl: 148.79 }, 16.05, 'stationary'],
  ['K-gluconate pipette | bath (Figl et al. 2003), JPCalc', 20, { K: 145, Na: 13, Mg: 1, HEPES: 5, Gluconate: 145, Cl: 10 }, { K: 2.81, Na: 144.98, Mg: 2, Ca: 1, HEPES: 5, Cl: 148.79 }, 15.6, 'henderson'],
  ['K-gluconate pipette | ACSF (Walz)', 25, { K: 125, Na: 10, Mg: 1, Cl: 2, Gluconate: 125, HEPES: 10 }, { K: 3, Na: 152.2, Mg: 1.5, Ca: 2.4, Cl: 133.8, H2PO4: 1.2, HCO3: 25, SO4: 1.5 }, 15.729, 'stationary'],
];

// A 2.0 device: the two solutions as baths, a junction zone between, either held in steady state
// (100 µm of water, ε > 0, quasi-neutral at this scale) or grown from a boundary 2 µm wide (strictly
// neutral water, 400 µm, the boundary mid-way). Ions absent from one side are there as a 1 nM trace
// (balanced on the most concentrated ion of the other sign), which shifts nothing measurable.
function junction(left, right, T, { free = false, trace = 1e-6, h = 0.05e-6 } = {}) {
  const names = [...new Set([...Object.keys(left), ...Object.keys(right)])];
  const ions = ionsAt(T);
  const side = (s) => {
    const c = Object.fromEntries(names.map((n) => [n, Math.max(s[n] ?? 0, trace)]));
    const q = names.reduce((a, n) => a + ions[n].z * c[n], 0);
    if (q !== 0) {
      const fix = names.filter((n) => Math.sign(ions[n].z) === -Math.sign(q)).sort((a, b) => c[b] - c[a])[0];
      c[fix] += q / -ions[fix].z;
    }
    return c;
  };
  const cl = side(left), cr = side(right), L = free ? 400e-6 : 100e-6, w = 1e-6;
  const reference = names.find((n) => ions[n].z < 0);
  const region = { name: 'zone', material: 'water', length: L };
  if (free) region.c0 = Object.fromEntries(names.map((n) => [n, { x: [0, L / 2 - w, L / 2 + w, L], values: [cl[n], cl[n], cr[n], cr[n]] }]));
  return compile({
    T,
    species: names.map((n) => ({ name: n, z: ions[n].z, cRef: 1000 })),
    materials: { water: { epsr: free ? 0 : 78.5, species: Object.fromEntries(names.map((n) => [n, { D: ions[n].D, mu0: 0 }])) } },
    regions: [region],
    contacts: { left: { V: 0, bath: { c: cl, reference } }, right: { I: 0, bath: { c: cr, reference } } },
    grid: free ? { hmin: 1e-6, hmax: 1e-6 } : { hmin: h, hmax: h },
  });
}
const dphi = (r) => r.phi.at(-1) - r.phi[0];

test('Henderson and Planck agree for a single salt, with the diffusion potential (t₊ − t₋)V_T ln(c₁/c₂), and so does 2.0\'s steady junction', () => {
  const T = 298.15, ions = ionsAt(T), VT = (GAS_CONSTANT * T) / FARADAY;
  const tp = ions.Na.D / (ions.Na.D + ions.Cl.D), expected = (2 * tp - 1) * VT * Math.log(100 / 10);
  assert.ok(Math.abs(henderson({ Na: 100, Cl: 100 }, { Na: 10, Cl: 10 }, ions) / expected - 1) < 1e-12);
  assert.ok(Math.abs(planck({ Na: 100, Cl: 100 }, { Na: 10, Cl: 10 }, ions) / expected - 1) < 1e-9);
  const r = junction({ Na: 100, Cl: 100 }, { Na: 10, Cl: 10 }, T).solve();
  assert.ok(r.ok, r.reason);
  assert.ok(Math.abs(dphi(r) / expected - 1) < 1e-6, `${dphi(r)} vs ${expected}`);
});

test("Henderson's formula is JPCalc's, and Planck's (by shooting) is 2.0's steady junction and the stationary Nernst–Planck codes'", () => {
  for (const [name, C, left, right, published, kind] of SETS) {
    const T = 273.15 + C, ions = ionsAt(T);
    const H = 1000 * henderson(left, right, ions, { T }), P = 1000 * planck(left, right, ions, { T });
    // 1.x's kit on the same inputs: the same formulas, so the same numbers
    const one = V1.junction.find((j) => j.name === name);
    assert.deepEqual(one.args, [left, right, ions, { T }], `${name}: 1.x's inputs`);
    assert.equal(H, 1000 * one.henderson, name);
    assert.equal(P, 1000 * one.planck, name);
    // (on 1001 nodes, h = 0.1 µm: the grid's own error, second order, is 2.1e-5 mV at most (ZnCl₂'s
    // 300-fold fall in Zn²⁺), a tenth of the bar below; 6.2e-6 on 2001, 1.25e-4 on 401, where it hid a
    // multivalent ion's mobility 1.5e-5 low that 2001 and 1001 catch. The single salt above keeps 2001:
    // its 1e-6 bar is past 1001's 1.4e-6)
    const dev = junction(left, right, T, { h: 0.1e-6 });
    const steady = dev.solve();
    // (the left bath's 1 nM Li⁺ trace against 200 mM Cl⁻ stalled the first cold start, which spreads
    // each held level linearly, where 1.x's converged; the retry from concentrations mixed linearly
    // between the baths converges, 6.3e-7 mV from Planck, as the staged route from a 10 µM trace by
    // edit and carry did: c0.test.js compares the two)
    if (/CaCl₂/.test(name)) assert.equal(steady.diagnostics?.mixedStart, true, `${name}: the cold start's route`);
    assert.ok(steady.ok, `${name}: ${steady.reason}`);
    const S = 1000 * dphi(steady);
    // Two independent ways to the same steady state: finite volumes and shooting.
    assert.ok(Math.abs(S - P) < 2e-4, `${name}: 2.0 ${S} vs Planck ${P} mV`);
    if (kind === 'henderson') assert.ok(Math.abs(H - published) < 0.015, `${name}: Henderson ${H} vs JPCalc's ${published} mV`);
    // LJPcalc and JLJP solve the same equations; the ZnCl₂ set's 300-fold fall in Zn²⁺ leaves
    // theirs 0.02 mV off (a device's converges with the grid, and shooting agrees with it).
    if (kind === 'stationary') assert.ok(Math.abs(P - published) < 0.02, `${name}: Planck ${P} vs ${published} mV`);
    if (kind === 'measured') assert.ok(Math.abs(P - published) < 0.25 && Math.abs(H - published) < 0.25, `${name}: ${P}, ${H} vs measured ${published} mV`);
  }
});

test("a free-diffusion junction stepped from a sharp boundary holds a constant potential, between Henderson's and Planck's for these mixtures", () => {
  for (const [name, C, left, right] of SETS.filter((s) => /JLJP|CsF/.test(s[0]))) {
    const T = 273.15 + C, ions = ionsAt(T), dev = junction(left, right, T, { free: true });
    let from;
    const E = [0.1, 0.5].map((t) => {
      const r = dev.advance({ ...(from && { from }), to: t });
      assert.ok(r.ok, `${name}: ${r.reason}`);
      from = r;
      return 1000 * dphi(r);
    });
    // Self-similar (√(Dt) from 14 to 30 µm, against a boundary 2 µm wide and baths 200 µm away).
    assert.ok(Math.abs(E[1] - E[0]) < 5e-3, `${name}: ${E.join(', ')} mV`);
    const H = 1000 * henderson(left, right, ions, { T }), P = 1000 * planck(left, right, ions, { T });
    const [lo, hi] = [Math.min(H, P), Math.max(H, P)];
    assert.ok(E[1] > lo + 0.01 && E[1] < hi - 0.01, `${name}: free ${E[1]} not between Henderson ${H} and Planck ${P}`);
  }
});

test('Henderson at equal conductivities on the two sides: its limit, −V_T Σ z D Δc / g, continuous with the formula beside it', () => {
  // M⁺X⁻ (D_M = 2D) against N⁺X⁻ at 1.5× the concentration: Σ z² D c is the same on both sides,
  // and the formula's ln(g_R/g_L)/(g_R − g_L) is 0/0, which once returned 0.
  const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, D = 1e-9;
  const ions = { M: { z: 1, D: 2 * D }, N: { z: 1, D }, X: { z: -1, D } };
  const limit = (-VT * (-2 * D * 100 + D * 150 - D * 50)) / (3 * D * 100); // V_T/3
  assert.ok(Math.abs(henderson({ M: 100, X: 100 }, { N: 150, X: 150 }, ions) / limit - 1) < 1e-12);
  for (const c of [150 * (1 + 1e-9), 150 * (1 - 1e-6), 150.0001]) {
    const g = (x) => Math.log(x) / (x - 1), r = (2 * c) / 300; // g_R/g_L, the formula worked by hand
    const a = -2 * D * 100 + D * c - D * (c - 100), expected = (-VT * a * g(r)) / (3 * D * 100);
    assert.ok(Math.abs(henderson({ M: 100, X: 100 }, { N: c, X: c }, ions) / expected - 1) < 1e-9, `c = ${c}`);
  }
});

test("the kit's IONS table is an ions argument: KCl's junction against NaCl from the tables, Henderson's and Planck's one number for a common anion pair", () => {
  // (each a cation exchange across a common anion at one concentration: Planck's and Henderson's
  // agree exactly there, both V_T ln((D_Na + D_Cl)/(D_K + D_Cl)) by Lewis–Sargent)
  const VT = (GAS_CONSTANT * 298.15) / FARADAY, D = (n) => IONS[n].D;
  const LS = VT * Math.log((D('Na+') + D('Cl-')) / (D('K+') + D('Cl-')));
  const H = henderson({ 'Na+': 100, 'Cl-': 100 }, { 'K+': 100, 'Cl-': 100 }, IONS), P = planck({ 'Na+': 100, 'Cl-': 100 }, { 'K+': 100, 'Cl-': 100 }, IONS);
  assert.ok(Math.abs(H / LS - 1) < 1e-12 && Math.abs(P / LS - 1) < 1e-9, `${H}, ${P} vs ${LS}`);
});

test('junction formulas check their inputs, each refusal a KitError', () => {
  const ions = ionsAt(298.15);
  kitError(() => henderson({ Na: 1, Cl: 2 }, { Na: 1, Cl: 1 }, ions), /left solution carries a net charge/);
  kitError(() => planck({ Na: 1, Cl: 1 }, { Rb: 1, Cl: 1 }, ions), /no \{ z, D \} for 'Rb'/);
  kitError(() => henderson({}, { Na: 1, Cl: 1 }, ions), /left solution holds no ions/);
  kitError(() => planck({ Na: 1, Cl: 1 }, {}, ions), /right solution holds no ions/);
  kitError(() => henderson({ Na: 1, Cl: 1 }, { Na: 2, Cl: 2 }, ions, { temperature: 300 }), /henderson: "temperature" is not an option \(T\)/);
  kitError(() => planck({ Na: 1, Cl: 1 }, { Na: 2, Cl: 2 }, ions, { steps: 0 }), /steps is the number of integration steps/);
});
