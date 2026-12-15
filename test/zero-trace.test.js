// 0 of an ion in a bath or a c0 that holds others is a trace of it: what a page writes for "pure water" or "no potassium
// outside". The definition keeps the 0, and a note says what stands for it, since a voltage can depend on it.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, ohmic, semiconductor } from '../src/kit.js';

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
  assert.throws(() => bath(salt(0), phi), /must be a concentration > 0/);
  assert.throws(() => dev.edit({ 'contacts/left/bath/c': { ...salt(0), 'Na+': 0 } }), /give a concentration > 0/);
  assert.throws(() => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: 0.01, c0: { 'e-': 0, 'h+': 0.01 } }], contacts: { left: ohmic({ V: 0 }) } }), /c0\.e-/);
});
