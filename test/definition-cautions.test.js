import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, units } from '../src/index.js';
import { describe, ohmic, semiconductor } from '../src/kit.js';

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
