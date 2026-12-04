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
