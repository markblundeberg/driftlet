import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, units } from '../src/index.js';
import { aqueous, bath, describe, ohmic, semiconductor, statusLine } from '../src/kit.js';

const T = 300, length = units.um(2), density = units.perCm3(1e17), V = 0.01;
const resistor = (doping = { donors: density }) => ({
  T,
  library: [semiconductor('Si', { material: 'epitaxy' })],
  regions: [{ name: 'sample', material: 'epitaxy', length, ...doping }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
});
const bias = (dev) => dev.solve({ V: { right: V } });
const byCode = (r, code) => r.warnings.filter((w) => w.code === code);

test("describe() cautions where tabulated Si mobility meets high doping, and a result doesn't carry it, keeping the slab's Einstein current", () => {
  const caution = (def) => describe(def).split('\n').filter((l) => /lightly doped silicon/.test(l));
  const dev = compile(resistor()), r = bias(dev);
  assert.ok(r.ok, r.reason);
  const conductivity = FARADAY * density * 0.15;
  assert.ok(Math.abs(r.terminals.right.current / (conductivity * V / length) - 1) < 1e-10);
  // (an author's caution: on every result, a learner's page that shows r.warnings would carry it on each move)
  assert.deepEqual(r.warnings.map((w) => w.code), []);
  const [line, ...more] = caution(resistor());
  assert.match(line, /sample.*1\.00e\+17 cm⁻³.*e- and h\+.*grade\.species/);
  assert.equal(more.length, 0);
  assert.equal(caution(resistor({ donors: density * 0.9 })).length, 0);
  // (1e17 cm⁻³ typed as 0.166 mol/m³ is cautioned too)
  assert.equal(caution(resistor({ donors: 0.166 })).length, 1);

  const graded = dev.edit({ 'regions/sample/grade': { species: { 'e-': { D: units.cm2PerS(18) } } } });
  assert.match(caution(graded.regrid({ hmax: length / 10 }).definition)[0] ?? '', /dopants, h\+ move/);
  const both = graded.edit({ 'regions/sample/grade/species/h+': { D: units.cm2PerS(7) } });
  assert.equal(caution(both.definition).length, 0);

  // A compensated region scatters off both impurities. The maximum over its own interval
  // includes an interior knot and excludes a larger value beyond its right edge.
  const donors = { x: [0, length / 2, length, 2 * length], values: [0, 0.6 * density, 0, 10 * density] };
  for (const [acceptors, count] of [[0.2 * density, 0], [0.5 * density, 1]]) assert.equal(caution(resistor({ donors, acceptors })).length, count);
  assert.equal(caution(resistor({ fixedCharge: -FARADAY * density })).length, 1);
});

test('a cm²/s diffusivity entered as m²/s warns on the answer without rescaling its Einstein current', () => {
  const def = resistor({ donors: density / 10 });
  const material = def.library[0].materials.epitaxy;
  const D = 38.8, at = 'materials.epitaxy.species["e-"].D';
  material.species['e-'].D = D;
  const dev = compile(def), r = bias(dev);
  assert.ok(r.ok, r.reason);
  const current = (FARADAY * density / 10) * (D / (GAS_CONSTANT * T / FARADAY)) * V / length;
  assert.ok(Math.abs(r.terminals.right.current / current - 1) < 1e-10);
  assert.deepEqual(byCode(r, 'units.D').map((w) => w.where), [at]);
  assert.match(r.warnings.find((w) => w.where === at).fix, /units\.cm2PerS/);
  assert.equal(describe(def).match(/faster than in any real material/g)?.length, 1);
  const fixed = dev.edit({ 'materials/epitaxy/species/e-/D': units.cm2PerS(D) });
  const corrected = bias(fixed);
  assert.equal(byCode(corrected, 'units.D').length, 0);
  assert.ok(Math.abs(r.terminals.right.current / corrected.terminals.right.current / 1e4 - 1) < 1e-10);
  for (const gradeD of [D, { x: [0, length], values: [D, D / 2] }]) {
    const graded = fixed.edit({ 'regions/sample/grade': { species: { 'e-': { D: gradeD } } } });
    const result = bias(graded);
    assert.ok(result.ok, result.reason);
    assert.deepEqual(byCode(result, 'units.D').map((w) => w.where), ['regions[0].grade.species["e-"].D']);
  }
});

// a metal at each carrier's emission velocity, its barrier pinned at the plate, on 2 µm of silicon
const v = 2e4, kT = (GAS_CONSTANT * T) / FARADAY;
const schottky = (zeroCharge, doping, statistics) => {
  const si = semiconductor('Si');
  if (statistics) si.materials.Si.statistics = statistics;
  return { T, library: [si], regions: [{ name: 'Si', material: 'Si', length, ...doping }], grid: { hmin: units.nm(1), hmax: units.nm(40) },
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': { type: 'velocity', v }, 'h+': { type: 'velocity', v, offset: 0 } }, phi: { type: 'pinned', zeroCharge } }, right: ohmic({ V: 0 }) } };
};
const nType = { donors: units.perCm3(1e16) }, pType = { acceptors: units.perCm3(1e16) };

test('a barrier on p-type silicon is zeroCharge: E_g − φ_B, as one on n-type is φ_B: each carrier at the plate N·e^(−φ_B/kT), and no caution', () => {
  const { 'e-': e, 'h+': h } = semiconductor('Si').materials.Si.species, Eg = h.mu0 / FARADAY;
  for (const [name, phiB, zeroCharge, doping, N] of [['e-', 0.85, 0.85, nType, e.cRef], ['h+', 0.3, Eg - 0.3, pType, h.cRef]]) {
    const r = compile(schottky(zeroCharge, doping)).solve();
    assert.ok(r.ok, r.reason);
    assert.ok(Math.abs(r.c[name][0] / (N * Math.exp(-phiB / kT)) - 1) < 1e-9, `${name}: ${r.c[name][0]}`);
    assert.deepEqual(byCode(r, 'definition.barrier'), []);
  }
});

test('a pinned contact that holds more of a carrier than a solid has atoms says so first (definition.barrier), on the result, in describe() and on a refusal, and the warnings it causes step aside', () => {
  const r = compile(schottky(-0.85, nType)).solve();
  assert.ok(r.ok, r.reason);
  assert.deepEqual(r.warnings.map((w) => [w.code, w.note]), [['definition.barrier', undefined], ['statistics.degenerate', true], ['grid.debye', true]]);
  const [w, degenerate, debye] = r.warnings;
  assert.deepEqual([w.side, w.species, w.zeroCharge], ['left', 'e-', -0.85]);
  assert.ok(Math.abs(w.barrier + 0.85) < 1e-12);
  const litres = semiconductor('Si').materials.Si.species['e-'].cRef * Math.exp(0.85 / kT) / 1000;
  assert.ok(Math.abs(Number(/holds ([\d.e+]+) mol\/L/.exec(w.message)[1]) / litres - 1) < 0.06, w.message);
  for (const x of [degenerate, debye]) assert.match(x.fix, /that comes of the left contact's zeroCharge\.$/);
  assert.ok(describe(schottky(-0.85, nType)).includes(w.message));
  // the other carrier's end of the gap, and the right contact
  const deep = schottky(1.5, pType), turned = { ...deep, contacts: { left: deep.contacts.right, right: deep.contacts.left } };
  for (const [def, side] of [[deep, 'left'], [turned, 'right']]) assert.deepEqual(byCode(compile(def).solve(), 'definition.barrier').map((x) => [x.side, x.species]), [[side, 'h+']]);
  // under Fermi–Dirac, half an eV
  const fermi = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }], said = (def) => byCode(compile(def).solve(), 'definition.barrier').length;
  assert.deepEqual([-0.45, -0.55].map((z) => said(schottky(z, nType, fermi))), [0, 1]);
  // an accumulation a metal can make, and a plate aligned by the end's own doping, past N_c
  assert.deepEqual([said(schottky(-0.2, nType)), said({ ...schottky('neutral', { donors: units.perCm3(1e20) }) })], [0, 0]);
  // a layer of one's own carriers, its level far from 0 (an acceptor's LUMO at −4 eV, its contact's sign turned over): refused, and the cause is beside it
  const layer = (zeroCharge) => compile({ T, species: [{ name: 'e-', z: -1 }], materials: { C60: { epsr: 3.5, species: { 'e-': { D: 1e-8, mu0: units.eV(-4), cRef: 1660 } } } }, regions: [{ name: 'a', material: 'C60', length: 4e-8 }],
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: { type: 'pinned', zeroCharge } }, right: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: { type: 'pinned', zeroCharge: 4.2 } } } }).solve();
  const [far] = byCode(layer(-3.8), 'definition.barrier');
  assert.match(far.message, /its barrier for e- is -7\.8 eV/); assert.match(far.fix, /In C60, a barrier of B eV is zeroCharge: 4 \+ B for e-\.$/);
  assert.deepEqual(byCode(layer(4.2), 'definition.barrier'), []);
});

// a face between two strictly neutral waters, a bath at each end
const between = (face, left, right, molecules = {}) => { // (molecules: name → D)
  const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T: 298.15 }), put = (name, z, D = 1e-9) => { water.species.push({ name, z, cRef: 1000 }); water.materials.water.species[name] = { D, mu0: 0 }; };
  put('P-', -1); Object.entries(molecules).forEach(([n, D]) => put(n, 0, D));
  const [a, b] = [left, right].map((c) => Object.fromEntries(water.species.map(({ name }) => [name, c[name] ?? 1e-6])));
  return { T: 298.15, library: [water], regions: ['out', 'in'].map((name) => ({ name, material: 'water', length: 1e-6 })), interfaces: { 'out|in': face }, contacts: { left: bath(a, { reference: 'phi', V: 0 }), right: bath(b, { reference: 'phi', I: 0 }) } };
};

test('an ion that a membrane\'s species leaves out is said, by name: K+ alone let through, and named in full the cell rests at K+\'s Nernst potential', () => {
  const out = { 'Na+': 145, 'K+': 5, 'Cl-': 150 }, inn = { 'Na+': 10, 'K+': 140, 'Cl-': 150 }, wall = { capacitance: { C: 0.01 }, diffuse: { epsr: 78 } }, P = (p) => ({ type: 'permeability', P: p });
  const rest = (species) => { const dev = compile(between({ ...wall, species }, out, inn)), r = dev.solve(); assert.ok(r.ok, r.reason); return { r, dev, V: r.terminals.right.V - r.terminals.left.V }; };
  const nernst = ((GAS_CONSTANT * 298.15) / FARADAY) * Math.log(5 / 140), open = rest({ 'K+': P(1e-7), 'P-': 'blocked' }), [w] = byCode(open.r, 'definition.unnamed');
  assert.ok(Math.abs(open.V - nernst) > 0.05, `${open.V}`); // (it matters: 12 mV for -86)
  assert.deepEqual([w.species, w.where, w.note], [['Na+', 'Cl-'], 'interfaces["out|in"].species', undefined]);
  assert.match(statusLine(open.r), /^Na\+ and Cl- pass freely between 'out' and 'in' here, .* \(definition\.unnamed\)$/);
  assert.match(describe(open.dev.definition), /crossing by a law: K\+ 1\.00e-7 m\/s; blocked: P-; crossing freely: Na\+, Cl-/);
  const shut = rest({ 'K+': P(1e-7), 'P-': 'blocked', 'Na+': 'blocked', 'Cl-': 'blocked' });
  assert.ok(Math.abs(shut.V - nernst) < 1e-4, `${shut.V} for ${nernst}`);
  assert.equal(statusLine(shut.r), '');
  // (an edit names them too, and one that is let through on purpose says so)
  const named = open.dev.edit({ 'interfaces/out|in/species/Na+': 'equilibrium', 'interfaces/out|in/species/Cl-': P(1e-9) }).solve();
  assert.ok(named.ok, named.reason); assert.equal(byCode(named, 'definition.unnamed').length, 0);
});

test('where a face\'s default is right it is quiet: a sieve that shuts one ion out, a cell\'s oxygen, a junction that slows one carrier; and it speaks beside a pump and among molecules', () => {
  const salt = { 'Na+': 100, 'Cl-': 100 }, P = { type: 'permeability', P: 1e-7 }, wall = { capacitance: { C: 0.01 }, diffuse: { epsr: 78 } };
  const said = (def) => { const r = compile(def).solve(); assert.ok(r.ok, r.reason); return byCode(r, 'definition.unnamed').flatMap((w) => w.species); };
  const all = { 'Na+': P, 'K+': P, 'Cl-': P, 'P-': 'blocked' }, gas = { ...salt, O2: 0.2, urea: 1 }, blood = { ...salt, albumin: 0.6, urea: 1 };
  assert.deepEqual(said(between({ species: { 'P-': 'blocked' } }, salt, salt)), []);
  assert.deepEqual(said(between({ species: all }, gas, gas, { O2: 2e-9, urea: 1.4e-9 })), []);
  assert.deepEqual(said(between({ species: { ...all, urea: P } }, gas, gas, { O2: 2e-9, urea: 1.4e-9 })), [], 'what is quicker than a molecule that is slowed may well pass');
  assert.deepEqual(said(between({ species: { ...all, urea: P } }, blood, blood, { albumin: 6e-11, urea: 1.4e-9 })), ['albumin']);
  assert.deepEqual(said(between({ species: { 'K+': P, 'Cl-': P, 'P-': 'blocked' } }, salt, salt)), ['Na+'], 'with no capacitance too');
  const pump = { equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: 5e4, ADP: 0 }, saturating: { vmax: 1e-9, K: { 'Na+': 25, 'K+': 1.5 } } };
  assert.deepEqual(byCode(compile(between({ ...wall, species: { 'Na+': 'blocked', 'K+': 'blocked', 'P-': 'blocked' }, reactions: [pump] }, { ...salt, 'K+': 5, 'Cl-': 105 }, { ...salt, 'K+': 5, 'Cl-': 105 })).solve(), 'definition.unnamed').flatMap((w) => w.species), ['Cl-']);
  // (two liquids that don't mix: how each other ion shares itself out is written, in its two mu0)
  const liquids = between({ dipole: 0, species: { 'K+': P } }, { ...salt, 'K+': 1, 'Cl-': 101 }, { ...salt, 'K+': 1, 'Cl-': 101 }), oil = structuredClone(liquids.library[0].materials.water);
  for (const n of ['Na+', 'Cl-', 'P-']) oil.species[n].mu0 += 2e4;
  liquids.library[0].materials.oil = oil; liquids.regions[1].material = 'oil'; liquids.interfaces['out|in'].species['K+'] = { type: 'conductance', G: 1 }; for (const end of Object.values(liquids.contacts)) end.bath.reference = 'Cl-';
  assert.deepEqual(said(liquids), []);
  const si = (name) => semiconductor('Si', { material: name });
  assert.deepEqual(said({ T, library: [si('a'), si('b')], regions: ['a', 'b'].map((name) => ({ name, material: name, length, donors: density })), interfaces: { 'a|b': { dipole: 0, species: { 'e-': { type: 'conductance', G: 1e6 } } } }, contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } }), []);
});
