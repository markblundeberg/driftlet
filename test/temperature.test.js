// A material's data carry the temperature they are for (src/data.js stamps semiconductor()'s), and a
// device at another is refused by name (definition.js, dataTemperature): 350 K silicon from 300 K
// data compiled before, with n_i² 2.67× low and the mobilities ~1.4× high (the Stage 3 review's
// finding 5, from data.js's own temperature laws, which this test recomputes).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { semiconductor } from '../src/data.js';
import { GAS_CONSTANT } from '../src/constants.js';

const hold = { terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk', V: 0 };
const slab = (lib, T) => ({ ...(T !== undefined && { T }), species: lib.species, materials: lib.materials,
  regions: [{ name: 'si', material: 'Si', length: 1e-6 }], contacts: { left: hold, right: hold }, grid: { hmin: 1e-8, hmax: 1e-7 } });
const ni2 = (lib, T) => { const m = lib.materials.Si.species; return m['e-'].cRef * m['h+'].cRef * Math.exp(-m['h+'].mu0 / (GAS_CONSTANT * T)); };

test('data at another temperature: 300 K silicon in a 350 K device is refused, naming both and the fix', () => {
  const lib = semiconductor('Si');
  assert.equal(lib.materials.Si.T, 300, 'semiconductor() stamps the T its data are for');
  // what the refusal saves: the 300 K data read at 350 K against Green's laws at 350 K
  assert.ok(Math.abs(ni2(semiconductor('Si', { T: 350 }), 350) / ni2(lib, 350) - 2.67) < 0.01, 'n_i² 2.67× low');
  assert.throws(() => compile(slab(lib, 350)), (e) => e instanceof SliceError &&
    /^materials\.Si: its data are for 300 K and the device is at 350 K: make the material at 350 K \(semiconductor\('Si', \{ T: 350 \}\)/.test(e.message) && /or give the device T: 300$/.test(e.message), 'refused by name');
  // a device that gives no T is at the default, and says so
  assert.throws(() => compile(slab(lib)), /the device is at 298\.15 K \(the default, as the definition gives no T\)/);
  // a material of the user's own, stamped, gets the general fix
  const { data: _d, ...unstamped } = lib.materials.Si;
  const own = { ...lib, materials: { Si: { ...unstamped, species: { 'e-': lib.materials.Si.species['e-'] } } } };
  assert.throws(() => compile({ ...slab(own, 310), species: [lib.species[0]], contacts: { left: { ...hold, species: { 'e-': 'equilibrium' } }, right: { ...hold, species: { 'e-': 'equilibrium' } } } }),
    /materials\.Si: its data are for 300 K and the device is at 310 K: give the material its data for 310 K and T: 310, or give the device T: 300/);
});

test('data at the device\'s temperature compile, as does a material that says nothing', () => {
  for (const T of [250, 300, 350]) assert.equal(compile(slab(semiconductor('Si', { T }), T)).T, T);
  const { T: _, ...bare } = semiconductor('Si').materials.Si;
  assert.equal(compile(slab({ ...semiconductor('Si'), materials: { Si: bare } }, 350)).T, 350, 'no T on the material: nothing to compare');
});

test('the fix names the data\'s own name, not the definition\'s key: materials.silicon from semiconductor(\'Si\')', () => {
  // (it suggested semiconductor('silicon', { T: 350 }), which throws: the groundwork review's finding 8)
  const lib = semiconductor('Si'), def = { ...slab(lib, 350), materials: { silicon: lib.materials.Si } };
  def.regions = [{ ...def.regions[0], material: 'silicon' }];
  assert.throws(() => compile(def), /materials\.silicon: its data are for 300 K and the device is at 350 K: make the material at 350 K \(semiconductor\('Si', \{ T: 350, material: 'silicon' \}\) applies its temperature laws/);
  // and the call it names makes data that compile at 350 K
  assert.equal(compile({ ...def, materials: semiconductor('Si', { T: 350, material: 'silicon' }).materials }).T, 350);
  assert.throws(() => semiconductor('silicon'), /no data for 'silicon'/, 'the old suggestion threw');
});

// A material's μ° stamped at another temperature than the device's (mu0T) warn
// where they are read (definition.js mu0Warnings, 1.x's warning; docs/data.md): the Fe cell's
// electrode reactions, at each face, in src and on every result of the facade; not where they cancel
// (no reaction, a cell at 25 °C) and not where the material says its μ° are the device's.
test('μ° at another temperature warn where a reaction reads them, and only there', async () => {
  const { feSpec } = await import('./electrode-fixtures.js');
  const { compile: compile2 } = await import('../src/index.js');
  const { aqueous, metal, ohmic, bath, AgAgCl } = await import('../src/kit.js');
  const fe = compile(feSpec());
  assert.deepEqual(fe.warnings.map((w) => [w.code, w.where, w.reads]), [['definition.mu0T', 'materials.water', ['interfaces[0].reactions[0]', 'interfaces[1].reactions[0]']]]);
  assert.match(fe.warnings[0].message, /^materials\.water: its μ° are for 298\.15 K, but the device is at 300 K, and interfaces\[0\]\.reactions\[0\], interfaces\[1\]\.reactions\[0\] read them: .*Give the material μ° for 300 K and mu0T: 300/);
  const def = feSpec();
  def.materials.water.mu0T = 300;
  assert.deepEqual(compile(def).warnings, [], 'μ° said to be the device\'s');
  const cell = (T, reactions, water = aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0, T })) => compile2({ version: 2, T, library: [water, metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions } },
    contacts: { left: ohmic({ carriers: ['e-'] }), right: bath({ 'K+': 1000, 'Cl-': 1020.003, 'Fe3+': 1e-3, 'Fe2+': 10 }, { reference: AgAgCl, V: 0 }) },
    grid: { hmin: 10e-9, hmax: 1e-6 } });
  const rx = [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }];
  const warm = cell(310.15, rx).solve({ V: { left: 0.4 } });
  assert.equal(warm.ok, true, warm.reason);
  assert.deepEqual(warm.warnings, []);
  const water25 = aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 });
  water25.materials.water.T = 310.15;
  const stale = cell(310.15, rx, water25).solve({ V: { left: 0.4 } });
  assert.equal(stale.ok, true, stale.reason);
  assert.deepEqual(stale.warnings.map((w) => [w.code, w.where]), [['definition.mu0T', 'materials.water']]);
  assert.match(stale.warnings[0].message, /its μ° are for 298\.15 K, but the device is at 310\.15 K, and interfaces\["Pt\|water"\]\.reactions\[0\] reads them/);
  for (const [what, T, r] of [['at 25 °C', 298.15, rx], ['no reaction', 310.15, []]]) {
    const s = cell(T, r).solve({ V: { left: 0.4 } });
    assert.equal(s.ok, true, s.reason);
    assert.deepEqual(s.warnings.map((w) => w.code), [], what);
  }
});
