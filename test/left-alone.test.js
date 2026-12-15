// A semiconductor's carrier that nothing in the device passes or makes (the holes of an n-type bar between contacts for
// electrons alone) starts at its equilibrium with the doping, n·p = K, where it was refused for want of a c0.
import assert from 'node:assert/strict';
import test from 'node:test';
import { compile, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';
import { aqueous, ohmic, semiconductor, statusLine, units } from '../src/kit.js';

const T = 300, VT = (R * T) / F, L = 10e-6, Si = semiconductor('Si').materials.Si.species;
const K = Si['e-'].cRef * Si['h+'].cRef * Math.exp(-(Si['e-'].mu0 + Si['h+'].mu0) / (R * T));
const bar = (reg, carrier, more = {}) => compile({
  T, library: [semiconductor('Si')], regions: [{ name: 'bar', material: 'Si', length: L, ...reg }],
  contacts: { left: ohmic({ carriers: [carrier], phi: 'uncharged', V: 0 }), right: ohmic({ carriers: [carrier], phi: 'uncharged', V: 0 }) },
  grid: { hmin: 2e-9, hmax: 200e-9 }, ...more,
});
const near = (got, want, tol, what) => assert.ok(Math.abs(got / want - 1) <= tol, `${what}: ${got}, not ${want}`);
const mean = (r, name) => r.x.slice(1).reduce((s, x, i) => s + ((x - r.x[i]) * (r.c[name][i] + r.c[name][i + 1])) / 2, 0) / L;

test('a doped bar between contacts for its majority alone solves, at Ohm\'s current, its minority at K/N', () => {
  for (const [doping, carrier, other] of [['donors', 'e-', 'h+'], ['acceptors', 'h+', 'e-']]) {
    const N = units.perCm3(1e16), dev = bar({ [doping]: N }, carrier), r = dev.solve({ V: { right: 0.1 } });
    assert.ok(r.ok, r.reason);
    near(r.terminals.right.current, ((F * Si[carrier].D * N) / VT) * (0.1 / L), 5e-6, `${doping}' current`);
    near(mean(dev.solve(), other), K / N, 2e-3, 'the minority');
    const run = dev.advance({ by: 1e-9, V: { right: 0.1 } });
    assert.ok(run.ok, run.reason);
  }
});

test('its doping is a slider, and a graded one a profile; undoped, it holds n_i of each', () => {
  const dev = bar({ donors: units.perCm3(1e13) }, 'e-'), from = dev.solve({ V: { right: 0.1 } });
  const next = dev.edit({ 'regions/bar/donors': units.perCm3(1e15) }), s = next.solve({ from: next.carry(from.state) });
  assert.ok(s.ok, s.reason);
  assert.equal(statusLine(next.carry(from.state)), '', 'a few holes more or less are a note');
  near(s.terminals.right.current, ((F * Si['e-'].D * units.perCm3(1e15)) / VT) * (0.1 / L), 1e-3, 'the edited current');
  const profile = { x: [0, L], values: [units.perCm3(1e16), units.perCm3(1e17)] }, g = bar({ donors: profile }, 'e-').solve();
  assert.ok(g.ok, g.reason);
  near(mean(g, 'h+'), (K / L) * (L / (profile.values[1] - profile.values[0])) * Math.log(10), 0.02, 'the profile\'s holes'); // ∫K/N dx
  near(mean(bar({}, 'e-').solve(), 'h+'), Math.sqrt(K), 2e-3, 'undoped');
});

test('a c0 given stays, and where a carrier is made, passed or beside a mobile ion nothing is assumed', () => {
  const N = units.perCm3(1e16), given = bar({ donors: N, c0: { 'h+': 1e-6 } }, 'e-').solve();
  near(mean(given, 'h+'), 1e-6, 2e-3, 'the c0 written');
  const pairs = bar({ donors: N }, 'e-', { bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }] }).solve();
  assert.ok(pairs.ok, pairs.reason);
  const lib = semiconductor('Si');
  lib.species.push({ name: 'X-', z: -1, cRef: 1 });
  lib.materials.Si.species['X-'] = { D: 1e-16, mu0: 0 };
  const ionic = bar({ donors: N, c0: { 'X-': 1e-3 } }, 'e-', { library: [lib] }).solve();
  assert.equal(ionic.code, 'solve.start');
});

test('two pieces of one material may give a species twice with the same numbers', () => {
  const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 }), water = lib.materials.water;
  const build = (extra) => compile({
    T: 298.15, library: [lib], species: [{ name: 'S', z: 0, cRef: 1 }], materials: { water: { ...water, species: { ...water.species, S: { D: 1e-9, mu0: 0 }, ...extra } } },
    regions: [{ name: 'w', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1, S: 1 } }], contacts: { left: ohmic({ carriers: ['Na+'], V: 0 }) },
  });
  assert.equal(build().definition.regions.length, 1);
  assert.throws(() => build({ 'Na+': { D: 5e-9, mu0: 0 } }), /that both give 'Na\+', differently/);
});
