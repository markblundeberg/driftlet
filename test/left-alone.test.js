// A uniform bar between contacts for its majority carrier alone (the electrons of n-type silicon) was refused for want of the amount of the
// other, which nothing passes. Its contacts pass that one too: n·p = K at rest, whatever doping or temperature it came from.
import assert from 'node:assert/strict';
import test from 'node:test';
import { compile, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';
import { aqueous, live, ohmic, semiconductor, statusLine, units } from '../src/kit.js';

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

test('its doping and T are sliders: the same end by any way there, its Fermi levels together at 0 V; undoped, it holds n_i of each', async () => {
  const split = (r) => r.V['e-'][20] - r.V['h+'][20], at = (N) => ({ 'regions/bar/donors': units.perCm3(N) }), N = 1e17;
  let direct = null;
  for (const way of [[1e17], [1e16, 1e17], [1e14, 1e17], [1e18, 1e13, 1e17]]) {
    let dev = bar({ donors: units.perCm3(1e15) }, 'e-'), r = dev.solve();
    const lv = live(dev.definition); await lv.ready;
    let shown = null;
    for (const doping of way) {
      const next = dev.edit(at(doping)), carried = next.carry(r.state);
      r = next.solve({ from: carried }); dev = next; shown = await lv.edit(at(doping));
      assert.deepEqual([statusLine(carried), statusLine(r)], ['', '']);
    }
    for (const x of [r, shown.result]) { assert.ok(Math.abs(split(x)) < 1e-7, `${way}: ${split(x)} V`); near(mean(x, 'h+'), K / units.perCm3(N), 2e-3, `${way}`); }
    lv.close();
    const hot = dev.edit({ T: 350 }), h = hot.solve({ from: hot.carry(r.state) });
    assert.ok(Math.abs(split(h)) < 1e-7);
    direct ??= mean(h, 'h+');
    near(mean(h, 'h+'), direct, 1e-4, 'and at 350 K');
  }
  near(mean(bar({}, 'e-').solve(), 'h+'), Math.sqrt(K), 2e-3, 'undoped');
});

// Where a field or another piece takes part, the answer hangs on how the device was put together, and no default is right: a pn junction
// given each side's own equilibrium holds its Fermi levels 0.6 V apart at 0 V (a review of 15 Dec 2026).
test('a junction, a gate, a graded, a degenerate or a reversed bar still asks for the sealed carrier', () => {
  const N = units.perCm3(1e16), asks = (dev, what) => { const r = dev.solve(); assert.equal(r.code, 'solve.start', `${what}: ${r.ok ? 'solved' : r.code}`); };
  const two = (a, b) => bar({}, 'e-', { regions: [{ name: 'a', material: 'Si', length: 1e-6, ...a }, { name: 'b', material: 'Si', length: 1e-6, ...b }] });
  asks(two({ donors: N }, { acceptors: N }), 'pn');
  asks(two({ donors: N }, { donors: N }), 'two pieces');
  asks(bar({ donors: { x: [0, L], values: [N, 10 * N] } }, 'e-'), 'graded');
  asks(bar({ acceptors: N }, 'e-'), 'p-type between electron contacts');
  const fd = semiconductor('Si'); fd.materials.Si.statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];
  asks(bar({ donors: units.perCm3(1e20) }, 'e-', { library: [fd] }), 'Fermi–Dirac');
  asks(bar({ donors: N }, 'e-', { contacts: { left: { V: 0, capacitance: { C: 0.00345, zeroCharge: 0.4 } }, right: ohmic({ carriers: ['e-'], phi: 'uncharged', V: 0 }) } }), 'a gate');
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
  const fermi = semiconductor('Si'); fermi.materials.Si.statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];
  assert.equal(compile({ T, library: [fermi, fermi], regions: [{ name: 'p', material: 'Si', length: 1e-7, acceptors: 1 }], contacts: { left: ohmic({ V: 0 }) } }).definition.materials.Si.statistics[0].species.length, 2);
  assert.throws(() => build({ 'Na+': { D: 5e-9, mu0: 0 } }), /that both give 'Na\+', differently/);
});
