// Messages in the definition's names (src2/names.js): every key a record makes, in devices that
// between them have every feature the records build, comes out named (no RAW match); a few named
// readings checked word for word; a provoked refusal or two, end to end. The suite-wide check is
// tools/refusals.js, which scans every refusal, warning and throw the suite provokes for a raw key.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { named, RAW, KEY_PATTERNS } from '../src2/names.js';
import * as fx from './slice-fixtures.js';
import { feSpec } from './electrode-fixtures.js';
import { axon } from './hh-fixtures.js';
import { pore } from './port-fixtures.js';
import { bathCell } from './inner-fixtures.js';
import { saltCell } from './diffuse-fixtures.js';
import { thyristor } from './recombination-fixtures.js';
import { slab as hostSlab } from './host-fixtures.js';
import { cable, laviron } from './port-rest-fixtures.js';
import { tethered } from './surface-fixtures.js';
import { semiconductor } from '../src2/data.js';

// a sealed cell between Stern plates, its region named and no c0: the cold agent's one error
const plates = { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, V: 0 };
const sealed = { T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
  materials: { water: { epsr: 78.4, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'cell', material: 'water', length: 1e-6 }], contacts: { left: plates, right: plates } };

// a silicon slab under light, its right contact behind a resistance; in the dark, Fermi–Dirac for e⁻
const si = semiconductor('Si'), hold = { terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk', V: 0 };
const lit = { T: 300, species: si.species, materials: si.materials,
  regions: [{ name: 'absorber', material: 'Si', length: 1e-6, fixedCharge: -1e-3 * 96485 }], light: [{ name: 'sun', material: 'Si', rate: 1e3 }],
  contacts: { left: hold, right: { ...hold, R: 1e-4 } }, grid: { hmin: 2e-8, hmax: 1e-7 } };
// the same silicon in two slabs, a conductance across their face and its contacts' links at a rate
const linked = { ...lit, light: undefined, regions: [{ name: 'a', material: 'Si', length: 5e-7, fixedCharge: -1e-3 * 96485 }, { name: 'b', material: 'Si', length: 5e-7, fixedCharge: -1e-3 * 96485 }],
  interfaces: { 'a|b': { species: { 'e-': { type: 'conductance', G: 1e5 } } } },
  // (its right end passes both carriers at a rate, so it's 'neutral': a 'bulk' end there, holding
  // neither, is refused beside ε > 0 since the equilibrium claim's piece)
  contacts: { left: hold, right: { ...hold, phi: 'neutral', species: { 'e-': { type: 'velocity', v: 1e3 }, 'h+': { type: 'conductance', G: 1e2, offset: 0 } } } } };
// a gas tube under Maxwell–Stefan, beside a stirred water column
const tube = { T: 298.15, species: [{ name: 'A', z: 0, cRef: 1 }, { name: 'B', z: 0, cRef: 1 }],
  materials: { gas: { epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { A: 0, B: 1 / 40 } }, D: { 'A|B': 1e-5 } } } },
  regions: [{ name: 'tube', material: 'gas', length: 1e-2, c0: { A: 0.1 } }],
  contacts: { left: { species: { A: { type: 'equilibrium', mu: 0 } } }, right: { species: { A: { type: 'equilibrium', mu: -1000 } } } }, grid: { hmin: 1e-3, hmax: 2e-3 } };
// a liquid of two species taking room, a reservoir at its left: its closure's pressure at each node and the region's
const syrup = { T: 298.15, species: [{ name: 'A', z: 0, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
  materials: { liq: { epsr: 0, species: { A: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { A: 2.1e-4, S: 1.8e-5 } }, D: { 'A|S': 5e-10 } } } },
  regions: [{ name: 'liq', material: 'liq', length: 1e-4, c0: { A: 500, S: (1 - 0.105) / 1.8e-5 } }],
  contacts: { left: { species: { A: { type: 'equilibrium', mu: 8.314462618 * 298.15 * Math.log(0.5) }, S: { type: 'equilibrium', mu: 8.314462618 * 298.15 * Math.log((1 - 0.105) / 1.8e-5 / 1000) } } }, right: { species: { A: { type: 'equilibrium', mu: 8.314462618 * 298.15 * Math.log(0.4) } } } }, grid: { hmin: 1e-5, hmax: 2e-5 } };
const stirred = { T: 298.15, species: [{ name: 'X', z: 0, cRef: 1000 }], materials: { w: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'column', material: 'w', length: 1e-4, c0: { X: 1 }, mixing: 1e-8 }], contacts: { left: {}, right: {} }, grid: { hmin: 1e-5, hmax: 2e-5 } };

const devices = () => [
  ...Object.entries(fx.all()), ['fe', feSpec()], ['axon', axon()], ['pore', pore()], ['pore, reacting', pore({ extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] })],
  ['bath', bathCell(0.1, { ads: { species: 'Cl-', mu0: -2000, sites: 1e-5, g: 0, k: 1e-3 } })], ['salt', saltCell()], ['thyristor', thyristor()],
  ['host', hostSlab({ V: 0 })], ['cable', cable()], ['laviron', laviron({ k0: 1 })], ['tethered', tethered(0.1)],
  ['sealed', sealed], ['lit', lit], ['degenerate', { ...lit, light: undefined, materials: { Si: { ...si.materials.Si, statistics: [{ type: 'fermi-dirac', species: ['e-'] }] } } }], ['tube', tube], ['syrup', syrup], ['stirred', stirred], ['linked', linked],
].flatMap(([name, def]) => [[name, def, {}], [`${name}, ties as multipliers`, def, { ties: 'multipliers' }]]);

test('every key a record makes is named: unknowns, stores, records, channels and their joins', () => {
  let n = 0;
  const hit = new Set();
  for (const [name, def, options] of devices()) {
    const m = compile(def, options), keys = new Set();
    for (const rec of m.records) {
      keys.add(rec.id);
      for (const u of rec.unknowns) keys.add(u.key);
      for (const st of rec.stores) { keys.add(st.id); if (st.statistic) keys.add(st.statistic); }
      for (const c of rec.channels) { keys.add(`${rec.id} › ${c.id}`); for (const [k] of c.nu) keys.add(k); }
    }
    for (const k of m.layout.keys) keys.add(k);
    for (const k of keys) {
      if (!RAW.test(k)) continue; // (a key of no family: a block name, a tie's alias)
      KEY_PATTERNS.forEach(([p], j) => { p.lastIndex = 0; if (p.test(k)) hit.add(j); });
      const words = named(m.spec, k);
      assert.ok(!RAW.test(words), `${name}: ${k} → ${words}`);
      assert.equal(named(m.spec, words), words, `${name}: naming twice changes nothing (${k})`);
      n++;
    }
  }
  assert.ok(n > 500, `${n} keys named`);
  // (every family the translator knows is met here: a family features.js adds is met by
  // tools/refusals.js's scan, or here once a device builds it)
  const missed = KEY_PATTERNS.filter((_, j) => !hit.has(j)).map(([p]) => p.source);
  assert.deepEqual(missed, [], 'families no device here makes');
});

test('what a key becomes: a species by name, a node by x and region, a face by its key, a gate by its name', () => {
  const m = compile(axon()), spec = m.spec, g = spec.grid.regionStart[1] + 2;
  const sp = spec.species[0].name, x = spec.grid.x[g];
  assert.equal(named(spec, `eta@${g}:0`), `the level of ${sp} at x = ${Number((x * 1e6).toPrecision(4))} µm (node ${g}, region 'in')`);
  const m2 = compile(sealed);
  assert.equal(named(m2.spec, 'region:0'), "region 'cell'");
  assert.equal(named(m2.spec, 'amount@0:1'), "the amount of Cl- at x = 0 m (node 0, the left end of region 'cell')");
  assert.equal(named(m2.spec, 'contact:right › plate@right'), "contact 'right' › the capacitor of contact 'right'");
  assert.equal(named(m2.spec, 'V@left'), "the voltage of contact 'left'");
  // a keyed face, a gate by its name
  const fe = compile({ ...feSpec(), regions: feSpec().regions.map((r, k) => ({ ...r, name: ['wire', 'water', 'counter'][k] })), interfaces: { 'wire|water': feSpec().interfaces[0], 'water|counter': feSpec().interfaces[1] } });
  assert.equal(named(fe.spec, 'face:1'), "face 'water|counter'");
  assert.equal(named(fe.spec, 'bv0@0'), "reactions[0] of face 'wire|water'");
  const gate = m.spec.faces[0].gates[0].name;
  assert.equal(named(m.spec, 'gate@0:0'), `gate '${gate}' of face 'out|in'`);
  // prose that only looks like a key is left alone
  for (const text of ["a uniform light is light: { name: { material, rate } }", 'regions[0].c0', 'controls.V.left']) assert.equal(named(m2.spec, text), text);
  assert.ok(KEY_PATTERNS.length >= 40);
});

test('a refusal end to end: the sealed cell\'s cold start names its region and the c0 to give', () => {
  const r = solve(compile(sealed), null);
  assert.equal(r.ok, false);
  assert.ok(!RAW.test(r.reason), r.reason);
  assert.match(r.reason, /region 'cell': the amount of Na\+ at x = 0 m \(node 0, the left end of region 'cell'\) is sealed in .* must be given \(the region's c0\['Na\+'\]\)/);
});
