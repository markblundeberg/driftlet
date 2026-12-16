// An ion's charge is written many ways (SO4--, SO4^2-, Zn++, SO₄²⁻); aqueous() takes the library's ions under each, and
// a device named so is the same device to the bit.
import assert from 'node:assert/strict';
import test from 'node:test';
import { compile } from '../src/index.js';
import { aqueous, bath, IONS } from '../src/kit.js';

const SPELLINGS = {
  'SO42-': ['SO4--', 'SO4-2', 'SO4^2-', 'SO4^-2', 'SO4^{2-}', 'SO₄²⁻'],
  'Zn2+': ['Zn++', 'Zn+2', 'Zn^2+', 'Zn²⁺'],
  'Fe3+': ['Fe+++', 'Fe+3', 'Fe³⁺'],
};

test('aqueous takes an ion however its charge is written, under the name given', () => {
  for (const [name, others] of Object.entries(SPELLINGS)) for (const other of others) {
    const [a, b] = [name, other].map((n) => aqueous([n], { T: 310 }));
    assert.deepEqual(b.species, [{ name: other, z: IONS[name].z, cRef: 1000 }]);
    assert.deepEqual(b.materials.water.species[other], a.materials.water.species[name], other);
  }
});

test('a name that is no spelling of an ion it has is still refused', () => {
  for (const name of ['SO4', 'SO4-', 'Fe+', 'Zn', 'toString', 'NO2-', 'Ca2+', 'NO33-', 'Fe₃⁺', 'Fe₃+', 'NO³⁻']) assert.throws(() => aqueous([name]), /no data for/, name);
  // (of one charge, the kit's electrodes name theirs 'Cl-' and 'H+': another spelling is told that one)
  for (const [name, meant] of [['Cl⁻', 'Cl-'], ['Cl−', 'Cl-'], ['H⁺', 'H+'], ['NO₃⁻', 'NO3-'], ['Na+1', 'Na+']]) assert.throws(() => aqueous([name]), (e) => e.message.startsWith(`aqueous: no data for '${name}': write '${meant}' (`), name);
});

test('a device of other spellings follows its temperature and solves to the same numbers', () => {
  const r = (zn, so4) => compile({
    T: 310, library: [aqueous([zn, so4], { epsr: 0 })],
    regions: [{ name: 'cloth', material: 'water', length: 1e-4 }],
    contacts: { left: bath({ [zn]: 10, [so4]: 10 }, { reference: zn, V: 0 }), right: bath({ [zn]: 30, [so4]: 30 }, { reference: zn, V: 0.01 }) },
  }).solve();
  const a = r('Zn2+', 'SO42-'), b = r('Zn++', 'SO4--');
  assert.ok(a.ok && Math.abs(a.terminals.left.current) > 1);
  assert.equal(b.terminals.left.current, a.terminals.left.current);
});

test('a species given only to a material is told where else it goes', () => {
  const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 });
  lib.materials.water.species.O2 = { D: 2e-9, mu0: 16.4e3, cRef: 1000 };
  const build = () => compile({ T: 298.15, library: [lib], regions: [{ name: 'sea', material: 'water', length: 1e-4 }],
    contacts: { left: bath({ 'Na+': 500, 'Cl-': 500, O2: 0.26 }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 500, 'Cl-': 500, O2: 0.1 }, { reference: 'Cl-', V: 0 }) } });
  assert.throws(build, (e) => {
    assert.match(e.message, /no species 'O2'.*\{ name: 'O2', z: 0 \}.*lib\.species\.push/);
    return true;
  });
  assert.throws(() => compile({ library: [lib], T: 298.15, regions: [{ name: 'sea', material: 'water', length: 1e-4 }] }), /species\.O2: unknown species 'O2'.*lib\.species\.push/);
  // (the bath beside it, which leaves it out too, is the second thing to mend)
  const bare = { 'Na+': 500, 'Cl-': 500 };
  assert.throws(() => compile({ library: [lib], T: 298.15, regions: [{ name: 'sea', material: 'water', length: 1e-4 }], contacts: { left: bath(bare, { reference: 'Cl-', V: 0 }) } }), /species\.O2: unknown species 'O2'.*lib\.species\.push/);
  lib.species.push({ name: 'O2', z: 0 }); // (as it says)
  const r = build().solve();
  assert.ok(r.ok && Math.abs(r.c.O2[0] - 0.26) < 1e-9, r.reason);
});
