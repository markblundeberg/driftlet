// The kit's pure helpers on 2.0 (1.x's test/kit.test.js vacuum tests and test/describe.test.js unit
// slips, ported, and the GHK current against its own formula): ghkCurrent, vacuumLevel,
// vacuumDipole, vacuumZeroCharge, unitWarnings.
//
// 2.0 differs from 1.x here: the vacuum helpers read a 2.0 definition, its library pieces merged
// (api-definition.js mergeLibrary), and refuse with a KitError; their numbers land in a 2.0 face's
// dipole and a capacitance's zeroCharge, which mean what 1.x's did (φ_R − φ_L; V − φ_edge at zero
// charge). unitWarnings returns 2.0's warnings, { code, message, fix, where }, where 1.x returned strings
// (each fix starts with its path), reads 2.0's spelling (library pieces, named regions,
// donors and acceptors in mol/m³, faces keyed 'A|B', capacitance: { C }, ports keyed by name) and
// adds a light source's flux.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile } from '../src/index.js';
import { ghkCurrent, vacuumLevel, vacuumDipole, vacuumZeroCharge, unitWarnings, ohmic, aqueous, metal, semiconductor, units, waterMu0, IONS } from '../src/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src/constants.js';
import { problems } from './page-words.js';

const V1 = JSON.parse(readFileSync(new URL('./fixtures/v126.json', import.meta.url), 'utf8')); // 1.26's answers (fixtures/v126.mjs)
const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });

test("ghkCurrent is the GHK current at unit permeability: its formula where that's finite, F(c_in − c_out) at V = 0, zero at the Nernst potential, finite at any V, and 1.x's", () => {
  const T = 310.15, VT = (GAS_CONSTANT * T) / FARADAY;
  for (const [k, [z, cin, cout, V]] of [[1, 140, 5, -0.065], [1, 140, 5, 0.04], [-1, 10, 110, -0.07], [2, 1e-4, 2, 0.02], [2, 1e-4, 2, -0.09]].entries()) {
    const u = (z * V) / VT, plain = z * FARADAY * u * (cin - cout * Math.exp(-u)) / (1 - Math.exp(-u));
    const I = ghkCurrent(z, cin, cout, V, T);
    assert.ok(Math.abs(I / plain - 1) < 1e-12, `z ${z} at ${V} V: ${I} vs ${plain}`);
    assert.deepEqual(V1.ghk[k].args, [z, cin, cout, V, T]);
    assert.equal(I, V1.ghk[k].I, "1.x's");
  }
  assert.ok(Math.abs(ghkCurrent(1, 140, 5, 0, T) / (FARADAY * 135) - 1) < 1e-15);
  assert.ok(Math.abs(ghkCurrent(1, 140, 5, 1e-9, T) / (FARADAY * 135) - 1) < 1e-6, 'continuous through V = 0');
  // no current at the ion's Nernst potential, V = (V_T/z) ln(c_out/c_in); outward (positive) above it
  const EK = VT * Math.log(5 / 140), ECa = (VT / 2) * Math.log(2 / 1e-4);
  assert.ok(Math.abs(ghkCurrent(1, 140, 5, EK, T)) < 1e-12 * FARADAY);
  assert.ok(Math.abs(ghkCurrent(2, 1e-4, 2, ECa, T)) < 1e-12 * FARADAY);
  assert.ok(ghkCurrent(1, 140, 5, EK + 0.01, T) > 0 && ghkCurrent(1, 140, 5, EK - 0.01, T) < 0);
  // far past the plain form's ∞/∞ (u = −800): the inward limit, z F u c_out
  const far = -800 * VT;
  assert.ok(Math.abs(ghkCurrent(1, 140, 5, far, T) / (FARADAY * -800 * 5) - 1) < 1e-12);
  kitError(() => ghkCurrent(1, 140, 5, 0.01), /ghkCurrent\(z, inside, outside, V, T\)/);
  kitError(() => ghkCurrent(1, -1, 5, 0.01, T), /inside and outside are concentrations ≥ 0/);
  kitError(() => ghkCurrent(1.5, 1, 5, 0.01, T), /z is the ion's charge, an integer/);
});

// A valid baseline (1.x's): an n-type / p-type heterojunction, its two materials a library piece
const hetero = (shiftB = 0) => ({
  species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: {
    A: { epsr: 12.9, species: { 'e-': { D: 2e-2, mu0: units.eV(-4.07), cRef: units.perCm3(4.7e17) }, 'h+': { D: 1e-3, mu0: units.eV(4.07 + 1.42), cRef: units.perCm3(9e18) } } },
    // (B's tables on another φ scale, shifted by shiftB volts: μ°_e by −F·shift, μ°_h by +F·shift)
    B: { epsr: 12.2, species: { 'e-': { D: 1e-2, mu0: units.eV(-3.8 - shiftB), cRef: units.perCm3(5e17) }, 'h+': { D: 5e-4, mu0: units.eV(3.8 + 1.8 + shiftB), cRef: units.perCm3(1e19) } } },
  },
});
const N = units.perCm3(1e16);
const device = (piece, faces) => ({
  T: 300, library: [piece],
  regions: [{ name: 'n', material: 'A', length: 1e-6, donors: N }, { name: 'p', material: 'B', length: 1e-6, acceptors: N }],
  interfaces: faces, contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, grid: { hmin: 1e-9, hmax: 2e-8 },
});

test('vacuum-level alignment: anchors and offsets reproduce Anderson in a solved 2.0 heterojunction, and ionisation energies and gates agree', () => {
  const chiA = 4.07, chiB = 3.8, egA = 1.42, egB = 1.8;
  for (const shift of [0, 0.5]) {
    const lib = hetero(shift), def = device(lib);
    // Anderson: electron affinities on the e⁻ standard level (the conduction band), or ionisation
    // energies on the h⁺ one (the valence band): one dipole, φ_R − φ_L = −shift, undoing B's scale
    const dv = vacuumDipole(def, { material: 'A', anchor: 'e-', offset: chiA }, { material: 'B', anchor: 'e-', offset: chiB });
    const di = vacuumDipole(def, { material: 'A', anchor: 'h+', offset: chiA + egA }, { material: 'B', anchor: 'h+', offset: chiB + egB });
    assert.ok(Math.abs(dv - di) < 1e-12 && Math.abs(dv + shift) < 1e-12, `${dv}, ${di} for ${shift}`);
    const one = V1.vacuumDipole.find((v) => JSON.stringify(v.lib) === JSON.stringify(lib)); // (1.x's, on the same library)
    assert.ok(one, `1.x's vacuumDipole recorded on this library (shift ${shift})`);
    assert.equal(dv, one.dv);
    // solved at equilibrium with that dipole, the conduction band (−Vstd_e⁻, eV) steps by χ_A − χ_B
    // at the face and the valence band (−Vstd_h⁺) by (χ_A + Eg_A) − (χ_B + Eg_B): the vacuum level
    // continuous, whatever scale B's tables are on
    const r = compile(device(lib, { 'n|p': { dipole: dv } })).solve();
    assert.ok(r.ok, r.reason);
    const g = r.region.findIndex((reg) => reg === 1), f = g - 1;
    assert.equal(r.x[f], r.x[g], 'two nodes at the face');
    const Ec = (k) => -r.Vstd['e-'][k], Ev = (k) => -r.Vstd['h+'][k];
    assert.ok(Math.abs(Ec(g) - Ec(f) - (chiA - chiB)) < 1e-9, `ΔEc ${Ec(g) - Ec(f)} at shift ${shift}`);
    assert.ok(Math.abs(Ev(g) - Ev(f) - (chiA + egA - chiB - egB)) < 1e-9, `ΔEv ${Ev(g) - Ev(f)} at shift ${shift}`);
  }
  // φ as the anchor: the offsets are surface potentials χ (V_vac = φ − χ), so φ_R − φ_L = χ_R − χ_L
  const def = { library: [hetero()] };
  assert.ok(Math.abs(vacuumDipole(def, { material: 'A', anchor: 'phi', offset: 0.3 }, { material: 'B', anchor: 'phi', offset: 0.1 }) + 0.2) < 1e-12);
  assert.equal(vacuumLevel(def, { material: 'A', anchor: 'phi', offset: 4 }), -4);
  assert.ok(Math.abs(vacuumZeroCharge(def, 4.5, { material: 'A', anchor: 'e-', offset: chiA }) - (4.5 - chiA - hetero().materials.A.species['e-'].mu0 / FARADAY)) < 1e-12);
});

test("vacuumZeroCharge: a gate of work function W on n-type A holds no charge at the flat-band voltage W − Φ_s, Φ_s = χ + V_T ln(N_c/n)", () => {
  const chiA = 4.07, W = 4.6, C = 0.01;
  const lib = hetero(), def = { T: 300, library: [lib] };
  const zc = vacuumZeroCharge(def, W, { material: 'A', anchor: 'e-', offset: chiA });
  const mos = (V) => compile({
    ...def, regions: [{ name: 'n', material: 'A', length: 2e-6, donors: N }],
    contacts: { left: { V, capacitance: { C, zeroCharge: zc } }, right: ohmic({ V: 0 }) }, grid: { hmin: 1e-9, hmax: 2e-8 },
  }).solve();
  const r0 = mos(0);
  assert.ok(r0.ok, r0.reason);
  const n = r0.c['e-'].at(-1), Nc = lib.materials.A.species['e-'].cRef, VT = (GAS_CONSTANT * 300) / FARADAY;
  const Vfb = W - (chiA + VT * Math.log(Nc / n));
  const charge = (V) => { const r = mos(V); assert.ok(r.ok, r.reason); return r.terminals.left.charge; };
  const [q0, qUp] = [charge(Vfb), charge(Vfb + 0.05)];
  assert.ok(Math.abs(q0) < 1e-6 * Math.abs(qUp), `the gate's charge at flat band ${q0} C/m², 50 mV above it ${qUp}`);
});

test('vacuum helpers check their inputs, naming the fix', () => {
  const def = { library: [hetero()] };
  kitError(() => vacuumDipole(def, { material: 'A', anchor: 'X', offset: 1 }, { material: 'B', anchor: 'e-', offset: 1 }), /left\.anchor must be 'phi' or a charged species/);
  kitError(() => vacuumDipole(def, { material: 'C', anchor: 'e-', offset: 1 }, { material: 'B', anchor: 'e-', offset: 1 }), /unknown material "C" \(the definition has 'A', 'B'\)/);
  kitError(() => vacuumZeroCharge(def, NaN, { material: 'A', anchor: 'e-', offset: 1 }), /workFunction/);
  kitError(() => vacuumLevel(def, { material: 'A', anchor: 'e-', ofset: 1 }), /"ofset" is not an option \(material, anchor, offset\)/);
  kitError(() => vacuumLevel({ library: [hetero(), metal('Au')] }, { material: 'Au', anchor: 'e-', offset: 5 }), /conductor, with no φ/);
  kitError(() => vacuumLevel({ library: [hetero(), hetero(0.1)] }, { material: 'A', anchor: 'e-', offset: 5 }), /^vacuumLevel: library\[1\]: material 'B' is given by two pieces \(first in library\[0\]\) that both give/);
});

// --- unit slips (1.x's describe.test, on 2.0 definitions)
const silicon = (eSpecies = {}) => {
  const s = semiconductor('Si');
  s.materials.Si.species['e-'] = { ...s.materials.Si.species['e-'], ...eSpecies };
  return s;
};
const pn = (lib) => ({
  T: 300, library: [lib],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e17) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
});

test("unitWarnings: a membrane's capacitance in µF/cm² (1 typed for 0.01 F/m²), at a face or a port, which a double layer's bar let by; a region of a metre or more", async () => {
  // (the fable-landing F9: describe caught 9 of 19 slips, and llms.txt promised µF/cm² among them)
  const { hodgkinHuxley } = await import('../src/kit.js');
  const P = { 'K+': { type: 'permeability', P: 1e-8 } }, regions = [{ name: 'out', material: 'water', length: 1e-6 }, { name: 'in', material: 'water', length: 1e-6 }];
  const face = (C, species) => unitWarnings({ regions, interfaces: { 'out|in': { capacitance: { C }, ...(species && { species }) } } });
  assert.deepEqual(face(0.01, P), [], 'a bilayer, 1 µF/cm²');
  const [w] = face(1, P);
  assert.equal(w?.code, 'units.capacitance');
  assert.match(w.message, /^A membrane's capacitance of 100 µF\/cm² is large/);
  assert.match(w.fix, /^interfaces\["out\|in"\]\.capacitance\.C: .*units\.uFperCm2\(1\) is 0\.01/);
  assert.equal(face(1, { 'K+': { G: 3.6 } }).length, 1, 'by its conductance');
  assert.deepEqual(face(1), [], 'a capacitive face nothing crosses: a double layer, 100 µF/cm², is no slip');
  assert.deepEqual(face(1, { 'K+': 'blocked' }), [], 'nor one whose species are blocked');
  // a port with gates (an axon's membrane)
  const hh = hodgkinHuxley({ T: 279.45 }), port = (C) => unitWarnings({ ports: { membrane: { region: 'axon', V: 0, capacitance: { C, zeroCharge: 0 }, gates: hh.gates, species: hh.species } } });
  assert.deepEqual(port(0.01), []);
  assert.deepEqual(port(1).map((x) => x.where), ['ports.membrane.capacitance.C']);
  // a length: 1 typed for 1 µm was 'over a metre' only past it
  assert.deepEqual(unitWarnings({ regions: [{ name: 'Si', material: 'Si', length: 0.5 }] }), []);
  assert.match(unitWarnings({ regions: [{ name: 'Si', material: 'Si', length: 1 }] })[0]?.fix ?? '', /^regions\[0\]\.length: lengths are m/);
});

test('unitWarnings: numbers that look like unit slips, as 2.0 warnings { code, message, fix, where } at their paths as written', () => {
  assert.deepEqual(unitWarnings(pn(silicon())), [], 'a clean diode');
  const slips = unitWarnings(pn(silicon({ D: 36, mu0: 4.05 })));
  assert.equal(slips.length, 2);
  assert.deepEqual(slips.map((w) => [w.code, w.where]), [['units.D', 'library[0].materials.Si.species["e-"].D'], ['units.mu0', 'library[0].materials.Si.species["e-"].mu0']]);
  assert.match(slips[0].message, /^Currents and times are far off: .* \(units\.D\)$/);
  assert.match(slips[0].fix, /^library\[0\]\.materials\.Si\.species\["e-"\]\.D: .*cm2PerS/);
  assert.match(slips[1].message, /4\.05 J\/mol, is small/);
  assert.deepEqual(unitWarnings({ ...pn(silicon({ D: 36, mu0: 4.05 })), T: 25 }).map((w) => w.code), ['units.T', 'units.D', 'units.mu0']);
  // the same quantities written at the top, and 2.0's doping in mol/m³: 1e17 typed for cm⁻³
  const more = unitWarnings({
    T: 25,
    species: [{ name: 'Na+', z: 1, cRef: 1e8 }],
    materials: { x: { epsr: 0.5, species: {} }, Pt: { conductor: { species: 'e-', conductivity: 1e10 } } },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'x', material: 'x', length: 5, fixedCharge: 1e17, c0: { 'Na+': 2e6 } }, { name: 'y', material: 'x', length: 1e-11, donors: 1e17, acceptors: { x: [0, 1], values: [0, 2e7] } }],
    interfaces: { 'Pt|x': { capacitance: { C: 20 }, reactions: [{ equation: 'Na+ + e- = Na', k0: 100, lambda: 0.5 }] } },
    contacts: { left: { V: 300 }, right: { bath: { c: { 'Na+': 2e6 } }, V: -60 } },
    ports: { WE: { capacitance: { C: 20 }, reactions: [{ k0: 100 }], area: 10 }, CE: { area: 1e4 } },
    light: { sun: { material: 'x', flux: 1e17, alpha: 1e6 } },
  });
  assert.ok(!more.some((w) => w.where.startsWith('ports.CE')), 'an area of 1 cm²/cm³ and more is no slip');
  for (const [where, code] of [['T', 'T'], ['species[0].cRef', 'concentration'], ['materials.x.epsr', 'epsr'], ['materials.Pt.conductor.conductivity', 'conductivity'], ['regions[1].length', 'length'], ['regions[1].fixedCharge', 'charge'], ['regions[1].c0["Na+"]', 'concentration'], ['regions[2].length', 'length'], ['regions[2].donors', 'concentration'], ['regions[2].acceptors', 'concentration'],
    ['interfaces["Pt|x"].capacitance.C', 'capacitance'], ['interfaces["Pt|x"].reactions[0].k0', 'k0'], ['interfaces["Pt|x"].reactions[0].lambda', 'lambda'], ['contacts.left.V', 'V'], ['contacts.right.V', 'V'], ['contacts.right.bath.c["Na+"]', 'concentration'],
    ['ports.WE.capacitance.C', 'capacitance'], ['ports.WE.reactions[0].k0', 'k0'], ['ports.WE.area', 'area'], ['light.sun.flux', 'flux']]) {
    const w = more.find((x) => x.where === where);
    assert.ok(w, where);
    assert.equal(w.code, `units.${code}`, where);
    assert.ok(w.fix.startsWith(`${where}: `), w.fix);
    assert.deepEqual(problems(w).filter((p) => !/^(no detail|nothing an author can write in its fix)$/.test(p)), [], w.message); // (its where and fix are all there is)
  }
  assert.equal(more.length, 20, more.map((w) => w.where).join(', '));
  // ions: D in cm²/s and μ° in kJ/mol, the commonest slips in electrochemistry; the kit's own tables none
  const ions = aqueous(['Na+', 'Cl-']);
  assert.deepEqual(unitWarnings({ library: [ions] }), []);
  ions.materials.water.species['Na+'] = { D: 1.33e-5, mu0: -261.9 };
  const ionSlips = unitWarnings({ library: [ions] });
  assert.deepEqual(ionSlips.map((w) => w.where), ['library[0].materials.water.species["Na+"].D', 'library[0].materials.water.species["Na+"].mu0']);
  assert.deepEqual(unitWarnings({ T: 77 }), [], 'liquid nitrogen is a real temperature');
  assert.equal(unitWarnings({ bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6, n1: 6.7e9 } } }] })[0].where, 'bulkReactions[0].srh.Si.n1', 'n₁ per cm³');
  // a large k0 is an exchange current only where electrons take part
  assert.deepEqual(unitWarnings({ interfaces: [{ reactions: [{ equation: 'H+(right) + OH-(left) = H2O', k0: 1000 }] }] }), []);
  assert.equal(unitWarnings({ interfaces: [{ reactions: [{ equation: 'Ag+ + e- = Ag(s)', k0: 1000 }] }] }).length, 1);
  // and only at an electrode: an exciton splitting between two semiconductors has a k0 of a velocity
  // times cRef, by the face's key as by its position
  const organic = { materials: { donor: { epsr: 3, species: {} }, acceptor: { epsr: 3, species: {} }, Ag: { conductor: { species: 'e-', conductivity: 6e7 } } }, regions: [{ name: 'D', material: 'donor', length: 4e-8 }, { name: 'A', material: 'acceptor', length: 4e-8 }] };
  const split = [{ equation: 'X = e-(right) + h+(left)', k0: 1e4 }];
  assert.deepEqual(unitWarnings({ ...organic, interfaces: [{ reactions: split }] }), []);
  assert.deepEqual(unitWarnings({ ...organic, interfaces: { 'D|A': { reactions: split } } }), []);
  assert.equal(unitWarnings({ ...organic, regions: [{ name: 'Ag', material: 'Ag', length: 1e-6 }, organic.regions[0]], interfaces: { 'Ag|D': { reactions: [{ equation: 'Ag+ + e- = Ag(s)', k0: 1000 }] } } }).length, 1);
  // malformed pieces are compile's to refuse: passed over here, never a throw
  assert.deepEqual(unitWarnings({ library: [null, 3], regions: [null], interfaces: { 'a|b': null }, ports: { p: 1 } }), []);
  assert.deepEqual(unitWarnings(undefined), []);
});

// A closed beaker of neutral solution has nothing to measure φ from, and its refusal names the one line that does
test('a closed beaker: refused without a level to measure φ from, and the line the refusal gives titrates acetic acid exactly, its ion conserved', () => {
  const T = 298.15, RT = GAS_CONSTANT * T, Ka = 1000 * 10 ** -4.76, Kw = 1e6 * Math.exp((waterMu0(T) - IONS['OH-'].mu0) / RT), base = 50;
  const water = aqueous(['H+', 'OH-', 'Na+'], { epsr: 0 });
  water.species.push({ name: 'HA', z: 0, cRef: 1000 }, { name: 'A-', z: -1, cRef: 1000 });
  Object.assign(water.materials.water.species, { HA: { D: 1.09e-9, mu0: 0 }, 'A-': { D: 1.09e-9, mu0: -RT * Math.log(Ka / 1000) } });
  const beaker = {
    T, library: [water], regions: [{ name: 'beaker', material: 'water', length: 1e-3, c0: { HA: 100 - base, 'A-': base, 'Na+': base, 'H+': 1e-4, 'OH-': 1e-4 } }],
    bulkReactions: [{ equation: 'HA = H+ + A-', kf: { water: 1e3 } }, { equation: 'H2O = H+ + OH-', fixed: { H2O: waterMu0(T) }, kf: { water: 1 } }],
  };
  assert.throws(() => compile(beaker), /for a closed beaker, one end reading an ion it holds, the kit's ohmic\(\{ carriers: \['Na\+'\], V: 0 \}\)/);
  const r = compile({ ...beaker, contacts: { left: ohmic({ carriers: ['Na+'], V: 0 }) } }).solve();
  assert.ok(r.ok, r.reason);
  const h = r.c['H+'][0];
  assert.ok(Math.abs(h + base - Kw / h - (100 * Ka) / (Ka + h)) < 1e-9 * 100, `charge balance at pH ${-Math.log10(h / 1000)}`);
  assert.ok(r.c['Na+'].every((c) => Math.abs(c / base - 1) < 1e-9), `Na+ ${r.c['Na+'][0]}`);
});
