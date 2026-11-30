// A material's data carry the temperature they are for (src2/data.js stamps semiconductor()'s), and a
// device at another is refused by name (definition.js, dataTemperature): 350 K silicon from 300 K
// data compiled before, with n_i² 2.67× low and the mobilities ~1.4× high (the Stage 3 review's
// finding 5, from data.js's own temperature laws, which this test recomputes).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { semiconductor } from '../src2/data.js';
import { GAS_CONSTANT } from '../src2/constants.js';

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
  const own = { ...lib, materials: { Si: { ...lib.materials.Si, species: { 'e-': lib.materials.Si.species['e-'] } } } };
  assert.throws(() => compile({ ...slab(own, 310), species: [lib.species[0]], contacts: { left: { ...hold, species: { 'e-': 'equilibrium' } }, right: { ...hold, species: { 'e-': 'equilibrium' } } } }),
    /materials\.Si: its data are for 300 K and the device is at 310 K: give the material its data for 310 K and T: 310, or give the device T: 300/);
});

test('data at the device\'s temperature compile, as does a material that says nothing', () => {
  for (const T of [250, 300, 350]) assert.equal(compile(slab(semiconductor('Si', { T }), T)).T, T);
  const { T: _, ...bare } = semiconductor('Si').materials.Si;
  assert.equal(compile(slab({ ...semiconductor('Si'), materials: { Si: bare } }, 350)).T, 350, 'no T on the material: nothing to compare');
});
