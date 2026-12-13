// The kit's half() and level() on 2.0 results (1.x's test/stack.test.js, its half-reaction levels):
// a couple's redox level, −μ̄_e/F where an electrode exchanging electrons by it would sit in
// equilibrium with the local composition, read from a result's μ̄ (and Vstd for the standard level).
//
// 2.0 differs from 1.x here: level takes a result, not a solution, and returns a plain array; a kit
// electrode (AgAgCl, SHE) is { equation, ion, offset } in 2.0, so its level is its ion's V less the
// offset (exact: both are balanced as written), and a half() of the same electrode, its solids in
// fixed, gives the same number by the equation's route. A result carries no species list, so a
// participant's charge is read from the result (V = μ̄/(zF)), or from its name where its μ̄ is 0 at
// every node. A neutral participant's standard μ° is read from the result's muStd (as 1.x's level
// read sol.muStd); a copy of a result without it is refused, naming fixed. The silver cell (Ag⁺ + e⁻ = Ag(s)) waits for fixed participants at faces (#44, B2);
// the Fe³⁺/Fe²⁺ couple on platinum takes its place here.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { aqueous, metal, ohmic, bath, half, level, AgAgCl, SHE, RHE, IONS, units } from '../src/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src/constants.js';

const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });
const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY;
const muAgCl = -109.789e3; // μ°(AgCl), Wagman et al. 1982: the kit's AgAgCl

// Pt | 20 µm of strictly neutral water (K⁺, Cl⁻, Fe³⁺ 5 mM, Fe²⁺ 10 mM) | a bath read by its
// reference, the platinum's electrons the left terminal, open circuit (I = 0): at equilibrium.
const cCl = 535;
function cell(reference, opts = {}) {
  return compile({
    T,
    library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 20e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], I: 0 }), right: bath({ 'K+': 500, 'Cl-': cCl, 'Fe3+': 5, 'Fe2+': 10 }, { reference, V: 0, ...opts }) },
    grid: { hmin: 10e-9, hmax: 0.5e-6 },
  });
}

test('a bath read by a reference electrode: platinum in Fe³⁺/Fe²⁺ against Ag/AgCl reads the difference of their Nernst potentials, three ways', () => {
  // By hand, from the tables' μ°: E(Fe³⁺/Fe²⁺) − E(AgCl/Ag) at the bath's activities. By level(),
  // which finds the wire's level in the solution from μ̄_Cl⁻ with none of bath()'s arithmetic. And
  // the terminal itself.
  const EFe = (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY + VT * Math.log(5 / 10);
  const EAg = (muAgCl - IONS['Cl-'].mu0) / FARADAY - VT * Math.log(cCl / 1000);
  assert.ok(Math.abs((muAgCl - IONS['Cl-'].mu0) / FARADAY - 0.2222) < 1e-4, "E°(AgCl/Ag) on the kit's Cl⁻ is the textbook 0.2222 V");
  const written = half('AgCl + e- = Ag + Cl-', { AgCl: muAgCl, Ag: 0 }); // the same electrode, its solids fixed
  const oxidation = half('Ag + Cl- = AgCl + e-', { AgCl: muAgCl, Ag: 0 }); // and written the other way
  for (const [reference, opts, shift] of [[AgAgCl, {}, 0], [AgAgCl, { offset: 0.1 }, 0.1], ['Cl-', {}, muAgCl / FARADAY]]) {
    const r = cell(reference, opts).solve();
    assert.ok(r.ok, r.reason);
    const wire = level(r, AgAgCl);
    assert.ok(Array.isArray(wire) && wire.length === r.x.length);
    assert.ok(Math.abs(wire.at(-1) - shift) < 1e-12, `the wire's level in the bath, against its terminal at 0: ${wire.at(-1)} for ${shift}`);
    assert.ok(Math.abs(r.terminals.left.V - (EFe - EAg + shift)) < 1e-6, `${r.terminals.left.V} against ${EFe - EAg + shift}`);
    // the equation's route, either way round, is the electrode's to rounding at every node of the water
    for (const h of [written, oxidation]) {
      const v = level(r, h);
      r.region.forEach((reg, g) => { if (reg === 1) assert.ok(Math.abs(v[g] - wire[g]) < 1e-9, `node ${g}: ${v[g]} vs ${wire[g]}`); });
    }
  }
});

test("at equilibrium the platinum's Fermi level sits at the Fe³⁺/Fe²⁺ couple's redox level throughout the water, and the level is NaN in the metal", () => {
  const r = cell(AgAgCl).solve();
  assert.ok(r.ok, r.reason);
  const V = level(r, half('Fe3+ + e- = Fe2+')), std = level(r, half('Fe3+ + e- = Fe2+'), { standard: true }), metalV = r.V['e-'][0];
  assert.ok(Number.isNaN(V[0]));
  let n = 0;
  r.region.forEach((reg, g) => {
    if (reg !== 1) return;
    n++;
    assert.ok(Math.abs(V[g] - metalV) < 1e-9, `node ${g}: ${V[g]} vs the metal's ${metalV}`);
    // and by hand: (μ̄_Fe³⁺ − μ̄_Fe²⁺)/F, the couple's −μ̄_e/F; its standard level (μ°_Fe³⁺ −
    // μ°_Fe²⁺)/F + φ, the formal potential on the tables' μ°, 0.7713 V above φ; and the two apart by
    // V_T ln(c_Fe³⁺/c_Fe²⁺), Nernst's (the 5 and 10 mM the bath holds, at equilibrium)
    assert.ok(Math.abs(V[g] - (r.mu['Fe3+'][g] - r.mu['Fe2+'][g]) / FARADAY) < 1e-12);
    assert.ok(Math.abs(std[g] - r.phi[g] - (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY) < 1e-12, `${std[g] - r.phi[g]}`);
    assert.ok(Math.abs(V[g] - std[g] - VT * Math.log(5 / 10)) < 1e-9, `${V[g] - std[g]}`);
  });
  assert.ok(n > 10);
});

test("the SHE's standard level is φ + μ°_H⁺/F, and its level at pH 3 is 3·ln10·RT/F below it, by the electrode and by the equation", () => {
  const r = compile({
    T,
    species: [{ name: 'H+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'H+': { D: 9.3e-9, mu0: 0 }, 'Cl-': { D: 2.0e-9, mu0: -131.2e3 } } } },
    regions: [{ name: 'w', material: 'water', length: 1e-6 }],
    contacts: { left: bath({ 'H+': 1, 'Cl-': 1 }, { reference: 'Cl-', V: 0 }), right: bath({ 'H+': 1, 'Cl-': 1 }, { reference: 'Cl-', I: 0 }) },
  }).solve();
  assert.ok(r.ok, r.reason);
  const byEquation = half('2 H+ + 2 e- = H2', { H2: 0 });
  for (const she of [SHE, byEquation]) {
    const std = level(r, she, { standard: true }), actual = level(r, she);
    for (let g = 0; g < r.x.length; g++) {
      assert.ok(Math.abs(std[g] - r.phi[g]) < 1e-12, `${std[g]} vs φ ${r.phi[g]}`);
      assert.ok(Math.abs(std[g] - actual[g] - 3 * Math.LN10 * VT) < 1e-9, `${std[g] - actual[g]}`);
    }
  }
});

test('half() writes plain data in the device\'s grammar, and half() and level() refuse what has no level', () => {
  assert.deepEqual(half('Fe3+ + e- = Fe2+'), { equation: 'Fe3+ + e- = Fe2+' });
  const ag = half('AgCl + e- = Ag + Cl-', { AgCl: muAgCl, Ag: 0 });
  assert.deepEqual(JSON.parse(JSON.stringify(ag)), ag);
  kitError(() => half('Fe3+ = Fe2+'), /needs electrons, 'e-', on exactly one side/);
  kitError(() => half('Fe3+ + e- = Fe2+ + e-'), /needs electrons, 'e-', on exactly one side/);
  kitError(() => half('Fe3+ + e- = Fe2+', { 'e-': 0 }), /fixed\.e-: 'e-' is a species of the device/);
  kitError(() => half('Fe3+ + e- = Fe2+', { Ag: 0 }), /fixed\.Ag isn't in/);
  kitError(() => half('Fe3+ + e- = Fe2+', { 'Fe2+': NaN }), /fixed\.Fe2\+ must be a finite μ/);
  kitError(() => half('Fe3+ + e-'), /needs exactly one '='/);
  kitError(() => half('Cl- + Cl- + e- = Cl- + X'), /'Cl-' is on both sides/);
  const r = cell(AgAgCl).solve();
  // unbalanced, a level doesn't move with φ as a level must
  kitError(() => level(r, half('Fe3+ + 2 e- = Fe2+')), /isn't charge-balanced \(Σ ν z = 1 across it\)/);
  kitError(() => level(r, half('Cu2+ + 2 e- = Cu')), /'Cu2\+' is neither a species of this device nor in the half-reaction's fixed/);
  kitError(() => level(r, half('AgCl + e- = Ag + Cl-')), /'AgCl' is neither a species/);
  kitError(() => level(r, SHE), /exchanges 'H\+', which isn't a species of this device/);
  kitError(() => level(r, half('Fe3+ + e- = Fe2+'), { standrd: true }), /level: "standrd" is not an option \(standard\)/);
  kitError(() => level({ phi: [0] }, half('Fe3+ + e- = Fe2+')), /r is a result of a 2\.0 device/);
  // a failed result says why it has no μ̄
  const failed = cell(AgAgCl).solve({ numerics: { maxIterations: 1 } });
  assert.equal(failed.ok, false);
  assert.throws(() => level(failed, AgAgCl), (e) => e.name === 'ResultError');
});

test("a participant's charge is read from the result (at μ̄ = 0 exactly everywhere, refused), and a neutral one's standard μ° from its muStd", () => {
  // Read by 'Cl-' at V = 0 in equilibrium, Cl⁻'s μ̄ is ~1e-49 J/mol at every node: V = μ̄/(zF) still
  // gives its charge, and AgCl + e⁻ = Ag + Cl⁻ written with 2 e⁻ is refused
  const r = cell('Cl-').solve();
  assert.ok(r.ok, r.reason);
  assert.ok(r.mu['Cl-'].every((m) => !Number.isFinite(m) || Math.abs(m) < 1e-40));
  kitError(() => level(r, half('AgCl + 2 e- = Ag + Cl-', { AgCl: muAgCl, Ag: 0 })), /isn't charge-balanced/);
  // At μ̄ = 0 exactly, V is 0 for any z: the balance can't be checked, so it is refused (a name can't
  // say: 'SO42-' is −2, 'H2PO4-' −1). A hand-made result, the readouts level reads.
  const flat = (v) => [v, v];
  const zero = { x: [0, 1], mu: { 'SO42-': flat(0), Na: flat(1e-20) }, V: { 'SO42-': flat(0), Na: flat(1e-20 / FARADAY) }, Vstd: { 'SO42-': flat(0), Na: flat(0) } };
  kitError(() => level(zero, half('X + 2 e- = SO42-', { X: 0 })), /'SO42-' is at μ̄ = 0 exactly wherever it is, so this result can't show its charge/);
  // (and V ≠ 0 anywhere shows it: Na's z = 1 from 1e-20 J/mol, its level (μ̄_Na − μ_X)/F)
  assert.deepEqual(level(zero, half('Na + e- = X', { X: FARADAY })), flat((1e-20 - FARADAY) / FARADAY));
  // a neutral species of the device: its μ̄ is its own, its standard μ° not on the result
  const n = compile({
    T,
    species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'Cl2', z: 0, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: -131.2e3 }, Cl2: { D: 1e-9, mu0: 6.94e3 } } } },
    regions: [{ name: 'w', material: 'water', length: 1e-6 }],
    contacts: { left: bath({ 'Na+': 100, 'Cl-': 100, Cl2: 1 }, { reference: 'Na+', V: 0 }), right: bath({ 'Na+': 100, 'Cl-': 100, Cl2: 1 }, { reference: 'Na+', I: 0 }) },
  }).solve();
  assert.ok(n.ok, n.reason);
  const chlorine = half('Cl2 + 2 e- = 2 Cl-');
  const v = level(n, chlorine);
  // −μ̄_e/F = (μ_Cl₂ − 2μ̄_Cl⁻)/(−2F)·(−1): Σνμ̄ = 0 with ν_e = −2
  assert.ok(Math.abs(v[0] - (2 * n.mu['Cl-'][0] - n.mu.Cl2[0]) / (-2 * FARADAY)) < 1e-12);
  // its standard level: Cl₂ at μ° (6.94 kJ/mol) and Cl⁻ at μ° + zFφ, by hand
  const std = level(n, chlorine, { standard: true });
  assert.ok(Math.abs(std[0] - (2 * (-131.2e3 - FARADAY * n.phi[0]) - 6.94e3) / (-2 * FARADAY)) < 1e-12, `${std[0]}`);
  assert.ok(units.eV(1) === FARADAY);
});

test("SHE dipped in a bath is an RHE: Fe³⁺/Fe²⁺'s E moves 59 mV a pH unit against it, warned of with the offset that reads SHE; RHE, 1 M acid and a cell of hydrogen electrodes say nothing", () => {
  const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, E = (IONS['Fe2+'].mu0 - IONS['Fe3+'].mu0) / -FARADAY + VT * Math.log(0.5);
  const run = (cH, reference) => {
    const b = { 'K+': 100, 'H+': cH, 'Cl-': 135 + cH, 'Fe3+': 5, 'Fe2+': 10 };
    const dev = compile({ T, library: [aqueous(Object.keys(b), { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 2e-5, c0: b }],
      interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] } }, contacts: { left: ohmic({ carriers: ['e-'], I: 0 }), right: bath(b, { ...reference, V: 0 }) } });
    const r = dev.solve();
    assert.ok(r.ok, r.reason);
    return { r, V: r.terminals.left.V, she: r.warnings.filter((w) => w.code === 'definition.she') };
  };
  for (const pH of [3, 7]) {
    const cH = 1000 * 10 ** -pH, a = run(cH, { reference: SHE }), [w] = a.she, shift = VT * Math.log(10) * pH;
    assert.ok(Math.abs(a.V - E - shift) < 1e-6, `${a.V}`);
    assert.ok(Math.abs(w.offset + shift) < 1e-12);
    const b = run(cH, { reference: SHE, offset: w.offset }), h = run(cH, { reference: RHE });
    assert.ok(Math.abs(b.V - E) < 1e-6, `${b.V}`);
    assert.equal(h.V, a.V);
    assert.deepEqual([b.she, h.she], [[], []]);
    assert.deepEqual(level(a.r, RHE), level(a.r, SHE));
  }
  assert.deepEqual(run(1000, { reference: SHE }).she, []);
  const b = { 'H+': 1, 'Cl-': 1 }, cell = compile({ T, library: [aqueous(['H+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'acid', material: 'water', length: 1e-5, c0: b }], contacts: { left: bath(b, { reference: SHE, V: 0 }), right: bath(b, { reference: SHE, V: 0 }) } }).solve();
  assert.deepEqual(cell.warnings, []);
  // and a port's bath, its wire read against the water's φ
  const c = { 'K+': 100, 'H+': 1e-4, 'Cl-': 100.0001 }, port = compile({ T, library: [aqueous(Object.keys(c), { epsr: 0 })], regions: [{ name: 'w', material: 'water', length: 1e-5, c0: c }], contacts: { left: bath(c, { reference: 'Cl-', V: 0 }) },
    ports: { ref: { region: 'w', window: [0, 1e-5], terminal: 'H+', bath: { c, reference: SHE }, species: { 'H+': { type: 'conductance', G: 1e6 } }, I: 0 } } }).solve(), [w] = port.warnings;
  assert.equal(w.where, 'ports.ref.bath.reference');
  assert.ok(Math.abs(port.terminals.ref.V - port.phi[0] - w.offset) < 1e-9 && Math.abs(w.offset + 7 * VT * Math.log(10)) < 1e-9, `${w.offset}`);
});
