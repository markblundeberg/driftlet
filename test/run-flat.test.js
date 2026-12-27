// A closed cell's steady state is the cell run flat: said, and only of one, by what its electrodes have used in the state it is. And I: 0
// is taken at a terminal that can pass nothing.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, units } from '../src/index.js';
import { aqueous, bath, H2O, half, IONS, metal, ohmic, semiconductor } from '../src/kit.js';
import { lemon, zinc } from './run-flat-fixture.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, ok = (r) => (assert.equal(r.ok, true, r.reason), r);
const flat = (r) => ok(r).warnings.filter((w) => w.code === 'steady.run-flat').length, spent = (r) => ok(r).warnings.find((w) => w.code === 'steady.run-flat')?.species ?? {};
const wire = ohmic({ carriers: ['e-'], V: 0 }), near = (a, b, what) => assert.ok(Math.abs(a - b) <= 1e-6 * Math.abs(b), `${what}: ${a} against ${b}`);

test('zinc and copper in juice: flat at every held voltage, its own voltage at rest, and a current in time', () => {
  const dev = compile(lemon());
  for (const V of [0, 0.3, 0.7]) { const r = dev.solve({ V: { right: V } }); assert.equal(flat(r), 1); assert.ok(Math.abs(r.terminals.right.current) < 1e-6); }
  const rest = dev.solve({ I: { right: 0 } }), nernst = VT * Math.log(100 / 1000) - (IONS['Zn2+'].mu0 / (2 * FARADAY) + (VT / 2) * Math.log(1 / 1000));
  assert.equal(flat(rest), 0, 'asked for rest, it is rest');
  assert.ok(Math.abs(rest.terminals.right.V - nernst) < 0.005, `${rest.terminals.right.V} against ${nernst}`);
  const run = ok(dev.advance({ from: rest, V: { right: 0.3 }, by: 1 }));
  assert.ok(run.terminals.right.current < -100);
  assert.ok(!run.warnings.some((w) => w.code === 'steady.run-flat'));
});

// two plates and what is between them
const between = (left, right, regions, ions, { epsr = 0, metals = ['Zn', 'Cu'], lib = aqueous(ions, { epsr }), ...more } = {}) => ({ T, library: [lib, ...[...new Set(metals)].map((m) => metal(m))], regions: [{ name: 'a', material: metals[0], length: 1e-6 }, ...regions.map((r) => ({ material: 'water', ...r })), { name: 'b', material: metals[1], length: 1e-6 }],
  interfaces: { [`a|${regions[0].name}`]: { phi: 'uncharged', ...left }, [`${regions.at(-1).name}|b`]: { phi: 'uncharged', ...right } }, contacts: { left: wire, right: wire }, ...more });
const copper = { ...half('Cu2+ + 2 e- = Cu(s)', { 'Cu(s)': 0 }), k0: 0.01, alpha: 0.5 }, hydrogen = { ...half('2 H+ + 2 e- = H2', { H2: 0 }), k0: 1e-7, alpha: 0.25 };
// (every ion pairs with what doesn't react, so what is left is the charge of that: 100 mol/m³ of SO4 2-, and 102 of Cl-)
test('said of a cell that eats itself, at rest and held, and of one open to the air: by what is left, and from where', () => {
  const S = 100.001, daniell = (left) => compile(between({ reactions: left }, { reactions: [copper] }, [{ name: 'zinc sulfate', length: 1e-3, c0: { 'Zn2+': 100, 'Cu2+': 1e-3, 'SO42-': S } }, { name: 'copper sulfate', length: 1e-3, c0: { 'Zn2+': 1e-3, 'Cu2+': 100, 'SO42-': S } }], ['Zn2+', 'Cu2+', 'SO42-']));
  const eaten = daniell([zinc, copper]), rest = eaten.solve({ I: { right: 0 } }), c = spent(rest);
  near(c['Zn2+'], S, 'zinc'); assert.ok(c['Cu2+'] < 1e-30 && Math.abs(rest.terminals.right.V) < 1e-9);
  assert.equal(flat(eaten.solve({ V: { right: 0.8 } })), 1);
  assert.equal(flat(daniell([zinc]).solve({ I: { right: 0 } })), 0, 'one couple a plate: it keeps');
  const corroding = compile(lemon(undefined, [zinc, hydrogen])), r = corroding.solve({ V: { right: 0 } }), run = ok(corroding.advance({ V: { right: 0 }, by: 10 }));
  near(spent(r)['Zn2+'], 51, 'zinc'); assert.ok(run.terminals.right.current < -100, 'as its fix says: in time, from its c0');
  const on = ok(corroding.solve({ from: run, V: { right: 0 } })).warnings.find((w) => w.code === 'steady.run-flat'), [, h, z] = /H\+ from (\S+) .* Zn2\+ from (\S+) to 51/.exec(on.message).map(Number);
  assert.match(on.fix, /from: r/); assert.ok(z > 2 && Math.abs(h + 2 * z - 102) < 2, `from where the run left it: ${on.message}`);
  const lib = aqueous(['H+', 'Zn2+', 'Cl-'], { epsr: 0 }), mu = 16.4e3 + GAS_CONSTANT * T * Math.log(0.26 / 1000);
  lib.species.push({ name: 'O2', z: 0, cRef: 1000 }); lib.materials.water.species.O2 = { D: 2e-9, mu0: 16.4e3 };
  const breathing = compile(between({ reactions: [zinc] }, { reactions: [{ equation: 'O2 + 4 H+ + 4 e- = 2 H2O', fixed: { H2O }, k0: 1e-6, alpha: 0.125 }] }, [{ name: 'liquid', length: 1e-3, c0: { 'H+': 100, 'Zn2+': 1, 'Cl-': 102, O2: 0.26 } }], [], { lib, metals: ['Zn', 'Pt'], ports: { air: { region: 'liquid', window: [801e-6, 1001e-6], species: { O2: { type: 'exchange', k: 1e-2, mu } } } } }));
  near(spent(breathing.solve({ V: { right: 0.8 } }))['Zn2+'], 51, 'zinc');
  assert.equal(flat(breathing.solve({ I: { right: 0 } })), 0);
});

test('not said of what only holds a charge: a coat of hydrogen, traps, the double layers of a thin film', () => {
  const coat = { phi: undefined, capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, surface: { 'H*': { mu0: 0, capacity: 2.2e-5, theta0: 0.5 } }, reactions: [{ equation: 'H+ + e- = H*', k0: 1e-3, alpha: 0.5 }] };
  const plates = compile(between(coat, coat, [{ name: 'acid', length: 5e-5, c0: { 'H+': 1000, 'Cl-': 1000 } }], ['H+', 'Cl-'], { metals: ['Pt', 'Pt'] })), charged = plates.solve({ V: { right: 0.5 } });
  assert.equal(flat(charged), 0); assert.ok(charged.interfaces['a|acid'].theta['H*'] > 0.999 && charged.interfaces['acid|b'].theta['H*'] < 1e-3);
  const mos = compile({ T: 300, library: [semiconductor('Si'), metal('Al')], materials: { SiO2: { epsr: 3.9, species: {} } }, regions: [{ name: 'Si', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e17) }, { name: 'oxide', material: 'SiO2', length: 1e-8 }, { name: 'gate', material: 'Al', length: 2e-8 }],
    interfaces: { 'Si|oxide': { dipole: 0, reactions: [{ equation: 'e-(left) + h+(left) = 0', srh: { vn: 0.1, vp: 0.1 } }] }, 'oxide|gate': { capacitance: { C: 10, zeroCharge: 0.9 } } }, contacts: { left: ohmic({ V: 0 }), right: wire }, grid: { hmin: 2.5e-10, hmax: 5e-8, ratio: 1.15 } });
  assert.equal(flat(mos.solve({ V: { right: 2 } })), 0);
  const stern = { phi: undefined, capacitance: { C: 0.2, zeroCharge: 0 } }, silver = { ...stern, reactions: [{ equation: 'AgCl(s) + e- = Ag(s) + Cl-', fixed: { 'AgCl(s)': -109.8e3, 'Ag(s)': 0 }, k0: 0.01, alpha: 0.5 }] };
  for (const right of [stern, silver]) { const film = compile(between(silver, right, [{ name: 'w', length: 1e-7, c0: { 'K+': 1, 'Cl-': 1 } }], ['K+', 'Cl-'], { epsr: 78.4, metals: ['Ag', 'Ag'], grid: { hmin: 3e-10, hmax: 3e-9, ratio: 1.15 } })), r = film.solve({ V: { right: 0.1 } });
    assert.equal(flat(r), 0); assert.ok(r.c['Cl-'].reduce((m, c) => (c > m ? c : m), 0) > 10, 'its ions brought by the plates\' charge'); }
});

test('not said of two porous carbons that iron charges, which pass a current for good, nor of CO that settles on a plate', () => {
  const carbon = (window) => ({ region: 's', window, terminal: 'e-', V: 0, area: 1e9, capacitance: { C: 0.1, zeroCharge: 0 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.5 }] }), c0 = { 'Fe3+': 500, 'Fe2+': 500, 'Cl-': 2500 };
  const iron = compile({ T, library: [aqueous(Object.keys(c0), { epsr: 0 })], species: [{ name: 'e-', z: -1 }], regions: [{ name: 's', material: 'water', length: 3e-4, c0 }], ports: { a: carbon([0, 1e-4]), b: carbon([2e-4, 3e-4]) } }), r = iron.solve({ V: { b: 0.2 } });
  assert.equal(flat(r), 0); assert.ok(r.terminals.b.current > 1 && r.c['Fe3+'][0] < 250, 'most of the Fe3+ gone into the carbons\' charge');
  const lib = aqueous(['H+', 'Cl-'], { epsr: 0 }), layer = { phi: undefined, capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 } }; lib.species.push({ name: 'CO', z: 0, cRef: 1000 }); lib.materials.water.species.CO = { D: 2e-9, mu0: 0 };
  const coat = compile(between({ ...layer, surface: { 'CO*': { mu0: -60e3, capacity: 2e-5, theta0: 1e-4 } }, reactions: [{ equation: 'CO = CO*', k0: 100 }] }, layer, [{ name: 'acid', length: 1e-4, c0: { 'H+': 100, 'Cl-': 100, CO: 0.1 } }], [], { lib, metals: ['Pt', 'Ag'] })).solve({ V: { right: 0.2 } });
  assert.equal(flat(coat), 0); assert.ok(coat.c.CO[coat.region.indexOf(1)] < 1e-3);
});

test('not said of a cell that can run steadily, nor of a blocked plate', () => {
  const both = compile(lemon(zinc)); // zinc on both sides: what one dissolves the other plates
  for (const V of [0, 0.01]) assert.equal(flat(both.solve({ V: { right: V } })), 0);
  assert.ok(Math.abs(both.solve({ V: { right: 0.01 } }).terminals.right.current) > 1e-4);
  const salt = { 'K+': 10, 'Cl-': 10 }, plate = compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 's', material: 'water', length: 1e-5, c0: salt }],
    interfaces: { 'Pt|s': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(salt, { reference: 'phi', V: 0 }) } });
  assert.equal(flat(plate.solve({ V: { left: 0.1 } })), 0);
});

test('I: 0 at the only terminal anything passes, and at a sealed end, is what they pass', () => {
  const salt = { 'K+': 10, 'Cl-': 10 }, dev = compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-5, c0: salt }], contacts: { left: bath(salt, { reference: 'phi' }) } });
  const r = ok(dev.solve({ I: { left: 0, right: 0 } }));
  assert.deepEqual([r.terminals.left.V, r.terminals.left.current], [0, 0]);
  assert.ok(ok(dev.advance({ from: r, I: { left: 0 }, by: 1 })).ok);
  assert.throws(() => dev.solve({ I: { left: 1 } }), /only terminal anything passes/);
  assert.throws(() => dev.solve({ I: { right: 1 } }), /its current is 0 at any drive/);
});
