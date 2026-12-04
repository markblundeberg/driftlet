// zeroCharge as an electrode potential (Wave 2B; definition.js zeroChargeOf): the potential of zero
// charge E against a reference couple in a named solution, converted at compile time to the face's
// V_F − φ_edge at zero charge. Read back through the device, its shift with the solution's
// composition the reference's Nernst slope alone (no specific adsorption), and its gauge.
//
// The cell: Pt | water | Pt, both faces alike, no reaction (blocking), the contacts at one level: by
// symmetry each metal is at zero charge. The water holds Na⁺, Cl⁻ and the couple Fe³⁺/Fe²⁺ (μ° of
// fixtures/electrode-fixtures.js's feSpec, so the conversion isn't trivially E), at 25 °C.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { metal, held, feSpecies } from './electrode-fixtures.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / F;
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const MU0 = { 'Fe3+': -4700, 'Fe2+': -78900, 'Na+': -261905, 'Cl-': -131228 };
const NAMED = { 'Fe3+': 1, 'Fe2+': 2 };
const pzc = (E = 0.2, at = NAMED, equation = 'Fe3+ + e- = Fe2+') => ({ E, vs: { equation, at } });
const cell = (c0, zeroCharge = pzc(), V = 0) => {
  const face = { phi: { type: 'capacitive', C: 0.2 }, zeroCharge };
  return {
    T, species: feSpecies(),
    materials: { water: { epsr: 78.4, species: Object.fromEntries(Object.entries(MU0).map(([k, mu0]) => [k, { D: 1e-9, mu0 }])) }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 1e-6, c0 }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face, face], contacts: { left: held(), right: held({ V }) },
    grid: { hmin: 1e-10, hmax: 2e-8, ratio: 1.1 },
  };
};
const comp = (fe3, fe2, salt) => ({ 'Fe3+': fe3, 'Fe2+': fe2, 'Na+': salt, 'Cl-': salt + 3 * fe3 + 2 * fe2 });
// each metal's charge (C/m²), and E read as a voltmeter would: V_F of each metal less the couple's
// V_F,ref = μ̄_e,ref/(z_e F), μ̄_e,ref = μ̄_Fe²⁺ − μ̄_Fe³⁺ at the middle of the water
function readE(def) {
  const m = compile(def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const sol = solution(m, s.state), g = m.spec.grid, mid = Math.round((g.regionStart[1] + g.regionEnd[1]) / 2);
  const q = m.layout.stores.filter((x) => x.id.startsWith('surface@')).map((x) => x.charge * sol.workspace.amount[x.index] * F);
  const ref = (sol.mu['Fe2+'][mid] - sol.mu['Fe3+'][mid]) / -F;
  return { q, E: [g.regionEnd[0], g.regionStart[2]].map((k) => sol.mu['e-'][k] / -F - ref) };
}

test('read back through the device: at zero charge in the named solution, each metal stands at E against the couple', () => {
  for (const E of [0.2, -0.35]) {
    const r = readE(cell(comp(1, 2, 10), pzc(E)));
    for (const q of r.q) near(q, 0, 1e-12, `E ${E}: each metal at zero charge`);
    for (const e of r.E) near(e, E, 1e-12, `E ${E}: read back`);
  }
  // the couple written the other way round, and doubled: the same reference
  const r = readE(cell(comp(1, 2, 10), pzc(0.2, NAMED, '2 Fe2+ = 2 Fe3+ + 2 e-')));
  for (const e of r.E) near(e, 0.2, 1e-12, 'reversed and doubled');
});

test('another solution: E against the couple in it moves by the couple\'s Nernst slope alone, (RT/F)·Δln(c_Fe²⁺/c_Fe³⁺); the salt moves nothing', () => {
  // (no specific adsorption: at zero charge the layer is flat in any solution, so the metal's
  // V_F − φ is the face's alone, and only the reference moves)
  for (const [fe3, fe2, salt] of [[3, 0.5, 10], [1, 2, 40], [0.2, 5, 3]]) {
    const r = readE(cell(comp(fe3, fe2, salt)));
    const shift = VT * Math.log(fe2 / fe3 / (NAMED['Fe2+'] / NAMED['Fe3+']));
    for (const e of r.E) near(e, 0.2 + shift, 1e-12, `Fe³⁺ ${fe3}, Fe²⁺ ${fe2}, salt ${salt}`);
  }
});

test('the gauge: a shift of references that respects the couple changes nothing; one that breaks it moves the reference electrode, so the device', () => {
  const def = cell(comp(1, 2, 10), pzc(0.2), 0.05);
  // species order Fe³⁺, Fe²⁺, Na⁺, Cl⁻, e⁻: λ_e = λ_Fe²⁺ − λ_Fe³⁺
  assert.deepEqual(P.chemicalGauge(def, [0.3, -0.5, 0.2, -0.4, -0.8]), []);
  assert.ok(P.chemicalGauge(def, [0.3, 0.5, 0.2, -0.4, -0.8]).length > 0, 'a shift breaking the couple is seen');
  // the number it converts to, written as a number: the same device
  const named = readE(cell(comp(1, 2, 10), pzc(0.2), 0.05)).E;
  const zc = 0.2 - (MU0['Fe2+'] + GAS_CONSTANT * T * Math.log(2 / 1000) - MU0['Fe3+'] - GAS_CONSTANT * T * Math.log(1 / 1000)) / F;
  const numeric = readE(cell(comp(1, 2, 10), zc, 0.05)).E;
  for (let k = 0; k < 2; k++) near(numeric[k], named[k], 1e-12, `metal ${k}: the number E − Σν(μ° + RT ln a)/(ν_e z_e F)`);
});

test('zeroCharge against a reference: what is refused by name', () => {
  const c0 = comp(1, 2, 10);
  refuses(cell(c0, { E: 0.2 }), /zeroCharge\.vs must be \{ equation, at \}/);
  refuses(cell(c0, { E: 'x', vs: { equation: 'Fe3+ + e- = Fe2+', at: NAMED } }), /zeroCharge\.E \(V, the potential of zero charge against vs\)/);
  refuses(cell(c0, pzc(0.2, { 'Fe3+': 1 })), /zeroCharge\.vs\.at\.Fe2\+ \(mol\/m³\) must be a positive number/);
  // (the solution's other species are taken, each positive: one rule for at, the uncharged-face piece's item 3)
  assert.equal(readE(cell(c0, pzc(0.2, { ...NAMED, 'Na+': 1, 'Cl-': 8 }))).E[0], readE(cell(c0, pzc(0.2))).E[0], 'the bulk given whole: the same');
  refuses(cell(c0, pzc(0.2, { ...NAMED, 'Na+': -1 })), /zeroCharge\.vs\.at\.Na\+ \(mol\/m³\) must be a positive number/);
  refuses(cell(c0, pzc(0.2, { ...NAMED, 'K+': 1 })), /zeroCharge\.vs\.at\.K\+: not a species of the device/);
  refuses(cell(c0, pzc(0.2, NAMED, 'Fe3+ = Fe2+')), /charge doesn't balance|takes no part/);
  refuses(cell(c0, pzc(0.2, { ...NAMED, 'Cl-': 1 }, 'Fe3+ + Cl- = Fe2+')), /the metal's carrier 'e-' takes no part: not a reference couple/);
  refuses(cell(c0, pzc(0.2, { 'Ag+': 1 }, 'Ag+ + e- = Ag')), /'Ag\+' is not a species/);
  refuses(cell(c0, { E: 0.2, vs: { equation: 'Fe3+ + e- = Fe2+', at: NAMED, junction: 0 } }), /zeroCharge\.vs\.junction: not a field here/);
});
