// 0 of an ion in a bath or a c0 that holds others is a trace of it: what a page writes for "pure water" or "no potassium
// outside". The definition keeps the 0, and a note says what stands for it, since a voltage can depend on it.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, describe, ohmic, semiconductor } from '../src/kit.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, phi = { reference: 'phi', V: 0 };
const ok = (r) => (assert.equal(r.ok, true, r.reason), r);
const slab = (ions, left, right, c0 = left, opts = phi) => compile({ T, library: [aqueous(ions, { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4, c0 }], contacts: { left: bath(left, opts), ...(right && { right: bath(right, opts) }) } });
const traces = (dev) => ok(dev.solve()).warnings.filter((w) => w.code === 'definition.trace');

test('pure water beside salt water: 0 salt conducts as its H⁺ and OH⁻ do', () => {
  const ions = ['Na+', 'Cl-', 'H+', 'OH-'], of = (c) => ({ 'Na+': c, 'Cl-': c, 'H+': 1e-4, 'OH-': 1e-4 });
  for (const c of [0, 0.01, 10]) {
    const dev = slab(ions, of(c), of(c)), D = dev.definition.materials.water.species;
    const sigma = ions.reduce((sum, n) => sum + (FARADAY / VT) * D[n].D * of(c)[n], 0);
    assert.ok(Math.abs((ok(dev.solve({ V: { right: 1e-3 } })).terminals.right.current * 1e-4) / 1e-3 / sigma - 1) < 1e-5, `${c} mol/m³`);
    assert.equal(dev.definition.contacts.left.bath.c['Na+'], c, 'the definition as written');
    assert.deepEqual(traces(dev).map((w) => [w.where, w.species, w.note]), c ? [] : [['regions[0].c0', ['Na+', 'Cl-'], true], ['contacts.left.bath.c', ['Na+', 'Cl-'], true], ['contacts.right.bath.c', ['Na+', 'Cl-'], true]]);
  }
});

test('a junction of two salts, each bath 0 of the other\'s cation, has Henderson\'s voltage', () => {
  const ions = ['H+', 'K+', 'Cl-'], dev = slab(ions, { 'H+': 100, 'K+': 0, 'Cl-': 100 }, { 'H+': 0, 'K+': 100, 'Cl-': 100 }, { 'H+': 50, 'K+': 50, 'Cl-': 100 });
  const D = dev.definition.materials.water.species, E = VT * Math.log((D['H+'].D + D['Cl-'].D) / (D['K+'].D + D['Cl-'].D));
  const r = ok(dev.solve({ I: { right: 0 } }));
  assert.ok(Math.abs(r.terminals.right.V - r.terminals.left.V - E) < 2e-5, `${r.terminals.right.V} against ${E}`);
});

test('0 in an edit, in a profile, and of what a bath seals; a bath of nothing, and 0 electrons, are refused', () => {
  const salt = (c) => ({ 'K+': c, 'Cl-': c }), dev = slab(['K+', 'Na+', 'Cl-'], { ...salt(10), 'Na+': 1, 'Cl-': 11 });
  const none = dev.edit({ 'contacts/left/bath/c': { ...salt(10), 'Na+': 0 } });
  assert.ok(Math.abs(ok(none.solve()).c['Na+'][0] - 1e-5) < 1e-9, 'a millionth of the most it holds');
  const x = [0, 1e-4], front = compile({ ...dev.definition, regions: [{ ...dev.definition.regions[0], c0: { 'K+': { x, values: [10, 0] }, 'Cl-': { x, values: [10, 0] }, 'Na+': 0 } }] });
  assert.ok(front.advance({ by: 1e-3 }).ok);
  const sealed = slab(['K+', 'Na+', 'Cl-'], { ...salt(10), 'Na+': 0 }, null, { ...salt(10), 'Na+': 5, 'Cl-': 15 }, { ...phi, sealed: ['Na+'] });
  assert.deepEqual(traces(sealed), []);
  const empty = { ...salt(0), 'Na+': 0 };
  assert.deepEqual([...new Set(traces(dev.edit({ 'contacts/left/bath/c': empty })).map((w) => w.where))], ['contacts.left.bath.c'], 'distilled water beside the other bath: a trace of what that holds');
  assert.throws(() => compile({ ...dev.definition, regions: [{ ...dev.definition.regions[0], c0: undefined }], contacts: { left: { ...dev.definition.contacts.left, bath: { ...dev.definition.contacts.left.bath, c: empty } } } }), /give a concentration > 0/, 'no other place');
  assert.throws(() => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: 0.01, c0: { 'e-': 0, 'h+': 0.01 } }], contacts: { left: ohmic({ V: 0 }) } }), /c0\.e-/);
});

test('a place that holds nothing at all, clean dialysate beside blood, starts with a trace of what the other holds', () => {
  const P = 4e-7, L = 1e-5, c = 15;
  const build = (urea) => compile({
    T: 310, species: [{ name: 'urea', z: 0, cRef: 1000 }], materials: { water: { epsr: 0, species: { urea: { D: 1.5e-9, mu0: 0 } } } },
    regions: [{ name: 'blood', material: 'water', length: L, c0: { urea: c } }, { name: 'dialysate', material: 'water', length: L, c0: { urea } }],
    interfaces: { 'blood|dialysate': { species: { urea: { type: 'permeability', P } } } }, grid: { hmin: 2e-7, hmax: 1e-6 },
  });
  const dev = build(0), [w] = traces(dev);
  assert.deepEqual([w.where, w.species, +w.concentration.toPrecision(6)], ['regions[1].c0', ['urea'], 1.5e-5]);
  // two well-mixed layers level off as exp(−2Pt/L), the membrane being the slow step
  const t = 10, r = ok(dev.advance({ by: t })), left = c / 2 * (1 + Math.exp((-2 * P * t) / L));
  assert.ok(Math.abs(r.c.urea[0] / left - 1) < 2e-3, `${r.c.urea[0]} against ${left}`);
  assert.throws(() => compile({ ...dev.definition, regions: dev.definition.regions.map((g) => ({ ...g, c0: { urea: 0 } })) }), /c0\.urea/, 'none anywhere');
  // and as a bath that flows past: J = P·c from the blood's well-fed side
  const flow = compile({ T: 310, species: [{ name: 'urea', z: 0, cRef: 1000 }], materials: dev.definition.materials, regions: [{ name: 'film', material: 'water', length: L }],
    contacts: { left: bath({ urea: c }, phi), right: bath({ urea: 0 }, phi) } }), s = ok(flow.solve());
  assert.ok(Math.abs(s.flux.urea[0] / ((1.5e-9 * c) / L) - 1) < 1e-5, `${s.flux.urea[0]}`);
});

test('a bath of nothing takes its trace from the other bath, whatever the film starts with, and says so where its own voltage is read by it', () => {
  const salt = (x) => ({ 'Na+': x, 'Cl-': x }), cell = (start, reference, empty = salt(0)) => compile({
    T, library: [aqueous(['Na+', 'Cl-'], { epsr: 0, D: salt(1e-9) })], regions: [{ name: 's', material: 'water', length: 1e-4, c0: salt(start) }],
    contacts: { left: bath(salt(100), { reference, V: 0 }), right: bath(empty, { reference, I: 0 }) } });
  for (const start of [0.01, 1, 100]) {
    const r = ok(cell(start, 'Cl-').solve()), [w] = r.warnings.filter((x) => x.code === 'definition.trace');
    assert.ok(Math.abs(r.terminals.right.V - VT * Math.log(1e6)) < 1e-6, `${start}: ${r.terminals.right.V}`); // (RT/F·ln of the two baths', equal D leaving no junction)
    assert.ok(w && !w.note, 'said to whoever reads the voltage');
  }
  assert.ok(traces(cell(1, 'phi')).every((w) => w.note), 'read by φ, a note');
  // (several, each at its own trace, named)
  const three = compile({ T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4 }], contacts: { left: bath({ 'Na+': 100, 'K+': 1, 'Cl-': 101 }, phi), right: bath({ 'Na+': 0, 'K+': 0, 'Cl-': 0 }, phi) } });
  assert.deepEqual(traces(three).map((w) => [w.species, +w.concentration.toPrecision(3)]), [[['Na+'], 1e-4], [['K+'], 1e-6], [['Cl-'], 1.01e-4]]);
  // (what neither bath has is at one trace in both, and none of it flows; a solvent's amount makes no trace of an ion)
  const none = compile({ T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4, c0: { 'Na+': 50, 'K+': 50, 'Cl-': 100 } }], contacts: { left: bath({ 'Na+': 100, 'K+': 0, 'Cl-': 100 }, phi), right: bath({ 'Na+': 0, 'K+': 0, 'Cl-': 0 }, phi) } });
  const held = ok(none.solve());
  assert.ok(Math.abs(held.c['K+'][0] / held.c['K+'].at(-1) - 1) < 1e-9 && Math.abs(held.c['K+'][0] - 1e-4) < 1e-12, `${held.c['K+'][0]}, ${held.c['K+'].at(-1)}`);
  const lib = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 }); lib.species.push({ name: 'W', z: 0, cRef: 1000 }); lib.materials.water.species.W = { D: 1e-9, mu0: 0 };
  const wet = compile({ T, library: [lib], regions: [{ name: 's', material: 'water', length: 1e-4 }], contacts: { left: bath({ 'Na+': 1e-3, 'K+': 0, 'Cl-': 1e-3, W: 55000 }, { reference: 'Cl-', V: 0 }) } });
  assert.ok(Math.abs(ok(wet.solve()).c['Cl-'][0] / 1e-3 - 1) < 1e-5, 'the reference is as written');
  assert.doesNotMatch(describe(three.definition), /Infinity|NaN/);
  assert.doesNotMatch(describe(cell(1, 'Cl-').definition), /Infinity|NaN/);
});

test('a bath of molecules alone takes phi: \'uncharged\', and describe says no voltage of it', () => {
  const film = (extra) => compile({ T: 310, species: [{ name: 'urea', z: 0, cRef: 1000 }], materials: { water: { epsr: 0, species: { urea: { D: 1.5e-9, mu0: 0 } } } }, regions: [{ name: 'f', material: 'water', length: 1e-5 }],
    contacts: { left: { ...bath({ urea: 15 }, { reference: 'urea', V: 0 }), ...extra }, right: { ...bath({ urea: 0 }, { reference: 'urea', V: 0 }), ...extra } } });
  assert.equal(ok(film({ phi: 'uncharged' }).solve()).flux.urea[0], ok(film({}).solve()).flux.urea[0]);
  assert.doesNotMatch(describe(film({}).definition), /Infinity|the bath φ/);
});
