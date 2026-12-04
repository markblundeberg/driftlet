// review-dec4a's findings (a cold review of 3–4 Dec's merges): three silent wrong answers made loud
// or right, and three small ones. One test per finding, named for what a user would have met.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import * as kit from '../src2/kit.js';

// F1: vs: { ...AgAgCl, … } read ion and offset alone, so an edited fixed (μ°(AgCl) −100 kJ/mol, 101 mV
// of reference) or calomel's equation spread over AgAgCl came out as Ag/AgCl with no word. The
// electrode's equation and fixed now must give its offset, −Σ_fixed ν·μ/(ν_e·F), or it's refused by
// name; the couple written alone is read as written. The same check guards a bath's reference and level().
test('F1: a kit electrode spread with its fixed or its equation edited is refused by name (it read as the kit\'s electrode, 101 mV of reference with no word), and the couple alone reads as written', () => {
  const { aqueous, metal, ohmic, bath, level, half, AgAgCl, SHE } = kit;
  const cell = (zeroCharge, reference = AgAgCl) => ({ T: 298.15, library: [aqueous(['Fe3+', 'Fe2+', 'K+', 'Cl-', 'H+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-4, grid: { hmin: 5e-9, hmax: 5e-6 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.4 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.1 }), right: bath({ 'Fe3+': 1, 'Fe2+': 1, 'K+': 100, 'H+': 1, 'Cl-': 106 }, { reference, V: 0 }) } });
  const at = { 'Cl-': 500 }, q = (r) => r.electrodes['Pt|sol'].charge;
  const read = (vs) => { const r = compile(cell({ E: 0.2, vs })).solve(); assert.ok(r.ok, r.reason); return q(r); };
  // the kit's own electrodes agree with their couples to round-off: read as before
  const kitQ = read({ ...AgAgCl, at }), handQ = read({ equation: AgAgCl.equation, fixed: { ...AgAgCl.fixed }, at });
  assert.ok(Math.abs(kitQ - handQ) <= 1e-9 * Math.abs(handQ), `${kitQ} against ${handQ}`);
  // (the offset the couple gives, by hand: AgCl + e⁻ = Ag + Cl⁻, offset = (μ_Ag − μ_AgCl)/F)
  assert.ok(Math.abs((0 - AgAgCl.fixed.AgCl) / FARADAY - AgAgCl.offset) < 1e-15);
  // the edits, each refused, saying how far apart the two readings are: 9.789 kJ/mol over F, and
  // calomel's (μ_Hg2Cl2 −210.745 kJ/mol over 2F = 1.092 V) against Ag/AgCl's 1.138 V
  const edited = { ...AgAgCl, fixed: { AgCl: -100e3, Ag: 0 }, at };
  const dmV = (9.789e3 / FARADAY) * 1e3, calomel = { ...AgAgCl, equation: 'Hg2Cl2 + 2 e- = 2 Hg + 2 Cl-', fixed: { Hg2Cl2: -210.745e3, Hg: 0 }, at };
  const dCal = (AgAgCl.offset - 210.745e3 / (2 * FARADAY)) * 1e3;
  for (const [vs, mV] of [[edited, dmV], [calomel, dCal]]) {
    assert.throws(() => compile(cell({ E: 0.2, vs })), (e) => {
      assert.equal(e.name, 'DefinitionError', e.message);
      assert.match(e.message, /zeroCharge\.vs is a kit electrode read by its ion and offset, and its equation and fixed, which it also carries, must say the same electrode, and they don't/);
      assert.match(e.message, /or write the couple alone, vs: \{ equation, fixed, at \}, read as written/);
      const got = Number(/ ([\d.]+) mV apart/.exec(e.message)?.[1]);
      assert.ok(Math.abs(got - mV) <= 1e-3 * mV, `${got} mV apart against ${mV} by hand`);
      return true;
    });
  }
  // the couple alone is read as written: μ°(AgCl) −100 kJ/mol moves the charge by about C·101 mV
  const alone = read({ equation: AgAgCl.equation, fixed: { AgCl: -100e3, Ag: 0 }, at });
  assert.ok(Math.abs(alone - kitQ) > 1e-2, `${alone} against ${kitQ}`);
  // and the electrode alone, its offset edited, by its ion and offset (no couple to disagree with)
  const shifted = read({ ion: 'Cl-', offset: AgAgCl.offset + 0.05, at });
  assert.ok(Math.abs(shifted - kitQ) > 1e-3, `${shifted} against ${kitQ}`);
  // an edited offset beside the couple it no longer follows is refused too
  assert.throws(() => compile(cell({ E: 0.2, vs: { ...AgAgCl, offset: AgAgCl.offset + 0.05, at } })), /they don't: offset is 1\.18788\d* V .* 50\.00 mV apart/);
  // fixed without an equation, and nu beside ion, name what isn't read
  assert.throws(() => compile(cell({ E: 0.2, vs: { ion: 'Cl-', offset: AgAgCl.offset, fixed: { AgCl: -100e3 }, at } })), /zeroCharge\.vs is a kit electrode .*: fixed without an equation describes nothing/);
  // a bath's reference reads the same way
  assert.throws(() => compile(cell(0, { ...AgAgCl, fixed: { AgCl: -100e3, Ag: 0 } })), (e) => /contacts\.right\.bath\.reference is a kit electrode read by its ion and offset, .* they don't/.test(e.message));
  // and level(): SHE as the kit gives it reads, an edited H2 μ (1 bar → another pressure) is refused
  const r = compile(cell(0)).solve();
  assert.ok(r.ok, r.reason);
  const g = r.x.length - 3;
  assert.ok(Math.abs(level(r, SHE)[g] - level(r, half(SHE.equation, SHE.fixed))[g]) <= 1e-12);
  assert.throws(() => level(r, { ...SHE, fixed: { H2: 1e3 } }), (e) => e.name === 'KitError' && /^level: the electrode is a kit electrode .* they don't: .* or pass the couple alone, half\(equation, fixed\)$/.test(e.message));
  assert.ok(Number.isFinite(level(r, { ...half(SHE.equation, { H2: 1e3 }) })[g]));
});

// F2: K6 merges two library pieces of one material. An add-on's Debye–Hückel model joined the base's
// only if equal to it in every digit; otherwise it was appended, and the material had two models,
// each with its own κ over its own ions: ε_r 78.4000001 against 78.4 moved HCl + KCl's concentrations
// 6–10% with no word. Now the merge refuses a model that doesn't join, naming the field, and the
// definition takes one Debye–Hückel model a material (a solution has one ionic strength).
test('F2: a library add-on whose Debye–Hückel model differs from the base\'s in a digit is refused by name (it made a second model with its own κ, 6–10% off in silence), and the joined model\'s one κ holds Debye\'s limiting law', () => {
  const { aqueous } = kit;
  const T = 298.15, RT = GAS_CONSTANT * T;
  const dh = (species, o = {}) => ({ type: 'debye-huckel', species, epsr: 78.4, a: 0, ...o });
  const k = aqueous(['K+'], { epsr: 0 });
  const addOn = (stats) => ({ species: k.species, materials: { water: { species: { 'K+': k.materials.water.species['K+'] }, ...(stats && { statistics: stats }) } } });
  const base = (stats = [dh(['H+', 'Cl-'])]) => { const l = aqueous(['H+', 'Cl-'], { epsr: 0 }); if (stats) l.materials.water.statistics = stats; return l; };
  // HCl 10 + KCl 40 mol/m³ between contacts holding H⁺Cl⁻ and K⁺Cl⁻ at the activities of the ideal
  // 10·50 and 40·50 (mol/m³)², so in the bulk c_H·c_Cl·γ_H·γ_Cl = 500 and c_K·c_Cl·γ_K·γ_Cl = 2000
  const mu0 = (s) => (s === 'K+' ? k : base()).materials.water.species[s].mu0;
  const pair = (s, c) => (mu0(s) + mu0('Cl-') + RT * (Math.log(c / 1000) + Math.log(50 / 1000))) / FARADAY;
  const electrode = (d) => ({ ...d, terminal: 'Cl-', phi: 'bulk', species: { 'Cl-': 'equilibrium', 'H+': { type: 'equilibrium', offset: pair('H+', 10) }, 'K+': { type: 'equilibrium', offset: pair('K+', 40) } } });
  const def = (library, extra = {}) => ({ T, library, regions: [{ name: 'a', material: 'water', length: 2e-3, c0: { 'H+': 10, 'K+': 40, 'Cl-': 50 } }], contacts: { left: electrode({ V: 0 }), right: electrode({ I: 0 }) }, grid: { hmin: 1e-5, hmax: 1e-4 }, ...extra });
  // the add-on's model joins the base's: one model over three ions
  const dev = compile(def([base(), addOn([dh(['K+'])])]));
  assert.equal(dev.definition.materials.water.statistics.length, 1);
  const r = dev.solve();
  assert.ok(r.ok, r.reason);
  const g = 5, c = { H: r.c['H+'][g], K: r.c['K+'][g], Cl: r.c['Cl-'][g] };
  // Debye's limiting law (a = 0) with one κ over all three ions, by hand: ln γ = −z²·l_B·κ/2,
  // l_B = F²/(4π·ε·RT·N_A), κ² = F²·Σz²c/(ε·RT)
  const eps = 78.4 * 8.8541878128e-12, NA = 6.02214076e23;
  const lB = (FARADAY * FARADAY) / (4 * Math.PI * eps * RT * NA), kappa = Math.sqrt((FARADAY * FARADAY * (c.H + c.K + c.Cl)) / (eps * RT));
  const lnG = (-lB * kappa) / 2;
  assert.ok(lnG < -0.25, `a non-ideal solution: ln γ = ${lnG}`);
  assert.ok(Math.abs(Math.log(c.H * c.Cl) + 2 * lnG - Math.log(500)) < 1e-6, `ln(c_H·c_Cl·γ²) = ${Math.log(c.H * c.Cl) + 2 * lnG} against ln 500 = ${Math.log(500)}`);
  assert.ok(Math.abs(Math.log(c.K * c.Cl) + 2 * lnG - Math.log(2000)) < 1e-6, `ln(c_K·c_Cl·γ²) = ${Math.log(c.K * c.Cl) + 2 * lnG} against ln 2000`);
  // and the merged material is the hand-written one, to the bit
  const hand = base([dh(['H+', 'Cl-', 'K+'])]);
  hand.species.push(...k.species);
  hand.materials.water.species['K+'] = k.materials.water.species['K+'];
  const rh = compile(def([hand])).solve();
  assert.deepEqual([rh.c['H+'][g], rh.c['K+'][g], rh.c['Cl-'][g]], [c.H, c.K, c.Cl]);
  // a digit of ε_r, or a's, is refused by the field and both values
  const refused = (lib, re) => assert.throws(() => compile(def(lib)), (e) => { assert.equal(e.name, 'DefinitionError', e.message); assert.match(e.message, re); return true; });
  refused([base(), addOn([dh(['K+'], { epsr: 78.4000001 })])], /^library\[1\]: material 'water' is given by two pieces \(first in library\[0\]\), whose Debye–Hückel models differ in epsr \(78\.4 in library\[0\], 78\.4000001 here\): a solution has one ionic strength/);
  refused([base(), addOn([dh(['K+'], { a: 3e-10 })])], /whose Debye–Hückel models differ in a \(0 in library\[0\], 3e-10 here\)/);
  refused([base(), addOn([{ type: 'debye-huckel', species: ['K+'], a: 0 }])], /differ in epsr \(78\.4 in library\[0\], left out, the material's here\)/);
  // two models written by hand in one material: refused the same way
  const two = base([dh(['H+', 'Cl-'])]);
  two.species.push(...k.species);
  two.materials.water.species['K+'] = k.materials.water.species['K+'];
  two.materials.water.statistics.push(dh(['K+']));
  assert.throws(() => compile(def([two])), /materials\.water\.statistics\[1\]: 'water' has Debye–Hückel statistics already \(materials\.water\.statistics\[0\]\): a solution has one ionic strength/);
  // a Debye–Hückel add-on onto a base with none would leave the base's ions out of κ: refused, unless
  // the add-on names them (one model) or the base states them ideal
  refused([base(null), addOn([dh(['K+'])])], /the add-on brings Debye–Hückel statistics that would leave the base's ions 'H\+', 'Cl-' out of its κ/);
  assert.equal(compile(def([base(null), addOn([dh(['K+', 'H+', 'Cl-'])])])).definition.materials.water.statistics.length, 1);
  assert.ok(compile(def([base([{ type: 'ideal', species: ['H+', 'Cl-'] }]), addOn([dh(['K+'])])])).solve().ok);
});
