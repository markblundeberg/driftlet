// A material's data carry the temperature they are for (src/data.js stamps semiconductor()'s), and a
// device at another is refused by name (definition.js, dataTemperature): 350 K silicon from 300 K
// data compiled before, with n_i² 2.67× low and the mobilities ~1.4× high (the Stage 3 review's
// finding 5, from data.js's own temperature laws, which this test recomputes).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { semiconductor } from '../src/data.js';
import { FARADAY, GAS_CONSTANT } from '../src/constants.js';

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

test('a piece made without a T holds its table\'s numbers at the device\'s; one its writer gave stays', async () => {
  const { compile: compile2 } = await import('../src/index.js');
  const { aqueous, bath, ohmic, H2O, waterMu0 } = await import('../src/kit.js');
  const c = { 'H+': 10, 'K+': 1, 'Cl-': 11 }, T = 310.15;
  const cell = (water, at = T, sealed) => compile2({ T: at, library: [water], regions: [{ name: 's', material: 'water', length: 1e-5, c0: c }],
    contacts: { left: bath(c, { reference: 'phi', sealed }), right: bath({ 'H+': 20, 'K+': 1, 'Cl-': 21 }, { reference: 'phi', sealed }) } });
  const water = (dev) => { const { data: _, ...m } = dev.definition.materials.water; return m; };
  const ions = Object.keys(c), stated = aqueous(ions, { epsr: 0, T });
  assert.deepEqual(water(cell(aqueous(ions, { epsr: 0 }))), water(cell(stated)));
  const current = (dev) => dev.solve({ V: { right: 0.1 } }).terminals.right.current;
  assert.equal(current(cell(aqueous(ions, { epsr: 0 }))), current(cell(stated)));
  // the writer's own numbers stay, beside the table's that move
  const own = aqueous(ions, { D: { 'K+': 1e-9 } });
  own.species.push({ name: 'X', z: 0, cRef: 1000 });
  own.materials.water.species.X = { D: 1e-9, mu0: 0 };
  const m = water(cell(own, T, ['X']));
  assert.deepEqual([m.species['K+'].D, m.species.X.D, m.species['Cl-'].D], [1e-9, 1e-9, stated.materials.water.species['Cl-'].D]);
  assert.equal(m.epsr, aqueous(ions, { T }).materials.water.epsr);
  // a T that is given is meant, and one past the tables is refused
  assert.throws(() => cell(aqueous(ions, { T: 298.15 })), /its data are for 298\.15 K and the device is at 310\.15 K/);
  assert.throws(() => cell(aqueous(ions), 400), /its data are for 298\.15 K and the device is at 400 K/);
  // an edit of T moves them again, one given the device's T too, and a semiconductor's follow
  for (const piece of [aqueous(ions), aqueous(ions, { T })]) assert.deepEqual(water(cell(piece).edit({ T: 320 })), water(cell(aqueous(ions, { T: 320 }), 320)));
  // a μ° of the writer's own was worked out at one T: 2 K on it is noted where it's read, and further the piece is refused as it was
  const gas = (t) => { const w = aqueous(ions, t && { T: t }); w.species.push({ name: 'H2', z: 0, cRef: 1000 }); w.materials.water.species.H2 = { D: 5e-9, mu0: 17.6e3 }; return w; };
  assert.equal(cell(gas(), 300, ['H2']).definition.materials.water.mu0T, 298.15);
  assert.throws(() => cell(gas(), T, ['H2']), /its data are for 298\.15 K and the device is at 310\.15 K/);
  assert.throws(() => cell(gas(T), T, ['H2']).edit({ T: 320 }), /its data are for 310\.15 K and the device is at 320 K/);
  const pn = (Si) => compile2({ T: 350, library: [Si], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 0.01 }, { name: 'p', material: 'Si', length: 1e-6, acceptors: 0.01 }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  const forward = (dev) => dev.solve({ V: { right: 0.4 } }).terminals.right.current;
  assert.equal(forward(pn(semiconductor('Si'))), forward(pn(semiconductor('Si', { T: 350 }))));
  // liquid water's own μ° goes with its ions': K_w at the device's T
  const split = (lib, mu) => compile2({ T, library: [lib], regions: [{ name: 's', material: 'water', length: 1e-6, c0: { 'H+': 1e-4, 'OH-': 1e-4 } }], bulkReactions: [{ equation: 'H+ + OH- = H2O', fixed: { H2O: mu }, kf: { water: 1.4e8 } }],
    contacts: { left: bath({ 'H+': 1e-4, 'OH-': 1e-4 }, { reference: 'phi' }) } });
  const of = (dev) => dev.definition.bulkReactions[0].fixed.H2O;
  assert.equal(of(split(aqueous(['H+', 'OH-'], { epsr: 0 }), H2O)), waterMu0(T));
  const made = (t) => aqueous(['H+', 'OH-'], { epsr: 0, T: t }), near = (a, b) => assert.ok(Math.abs(a - b) < 1e-6, `${a} against ${b}`);
  assert.equal(of(split(made(T), H2O)), waterMu0(T), 'a piece given its T too: its ions are at that T');
  near(of(split(made(T), -237.18e3)), waterMu0(T) - 51); // another table's, typed by hand
  assert.equal(of(split(made(T), waterMu0(T))), waterMu0(T));
  assert.equal(of(split(made(T), -200e3)), -200e3, 'a μ that is no liquid water\'s');
  for (const mu of [H2O, -237.13e3, -237.18e3, -200e3]) for (const by of [[320], [298.15, 320], [299, 280, 320]]) {
    let dev = split(made(T), mu);
    for (const t of by) dev = dev.edit({ T: t });
    assert.deepEqual(dev.definition, split(made(T), mu).edit({ T: 320 }).definition, 'one device by any way there');
  }
});

test('a gas\'s μ° in a piece of its own is held to its temperature as one in the library\'s piece is; ions copied into a membrane are said to be 25 °C\'s', async () => {
  const { compile: compile2 } = await import('../src/index.js'), { aqueous, bath, statusLine } = await import('../src/kit.js');
  const G = 16.4e3, S = 28.1e3 / 298.15, c = { 'Na+': 100, 'Cl-': 100 }, warm = 310.15; // O₂(aq): G° 16.4 and G° − H° 28.1 kJ/mol (Wagman et al.)
  const gas = (mu0, more) => ({ species: [{ name: 'O2', z: 0, cRef: 1000 }], materials: { water: { ...more, species: { O2: { D: 2e-9, mu0 } } } } });
  const pool = (T, ...pieces) => compile2({ T, library: [aqueous(Object.keys(c), { epsr: 0 }), ...pieces].reverse(), regions: [{ name: 'w', material: 'water', length: 1e-3, c0: { ...c, O2: 0.1 } }],
    contacts: { left: { phi: 'uncharged', species: { O2: { type: 'equilibrium', mu: 0 } } }, right: bath(c, { reference: 'phi', sealed: ['O2'] }) } }); // (O₂ at 1 bar)
  for (const T of [warm, 283.15]) assert.throws(() => pool(T, gas(G)), new RegExp(`its data are for 298\\.15 K and the device is at ${T} K: the μ° of O2 doesn't move with T as the library's do.*mu0T: ${T} beside its species`));
  // given at T, and said so, it runs, compiled there or edited: 1.06 mol/m³ in water at 37 °C (Battino, 1983)
  const at = G + (warm - 298.15) * S, cool = pool(298.15, gas(G));
  for (const dev of [pool(warm, gas(at, { mu0T: warm })), cool.edit({ T: warm, 'materials/water/mu0T': warm, 'materials/water/species/O2/mu0': at })]) { const r = dev.solve(); assert.ok(Math.abs(r.c.O2[0] / 1.06 - 1) < 0.1, `${r.c.O2[0]}`); assert.deepEqual(r.warnings, []); }
  assert.throws(() => cool.edit({ T: warm }), /the μ° of O2 doesn't move/); assert.equal(pool(300, gas(G)).definition.materials.water.mu0T, 298.15); pool(warm, gas(0));
  // a membrane of 20 mol/m³ of fixed anions between two baths: Donnan's −(RT/F)·asinh(X/2c), with its ions the library's at T
  const X = 20, donnan = (T, ions) => { const lib = aqueous(Object.keys(c), { epsr: 0 }), piece = ions ? { species: [], materials: { membrane: { epsr: 0, species: ions(lib.materials.water.species) } } } : aqueous(Object.keys(c), { epsr: 0, material: 'membrane' });
    return compile2({ T, library: [lib, piece], regions: ['water', 'membrane', 'water'].map((material, k) => ({ name: 'amb'[k], material, length: 1e-6, ...(k === 1 && { fixedCharge: -X * FARADAY }) })), contacts: { left: bath(c, { reference: 'phi' }), right: bath(c, { reference: 'phi' }) } }).solve(); };
  const off = (r, T) => r.phi[r.region.indexOf(1) + 1] - r.phi[0] + ((GAS_CONSTANT * T) / FARADAY) * Math.asinh(X / 200), copy = (s) => structuredClone(s), code = (r) => r.warnings.map((w) => `${w.code}${w.note ? ', a note' : ''}`);
  for (const T of [283.15, warm]) {
    const copied = donnan(T, copy), made = donnan(T), above = donnan(T, (s) => Object.fromEntries(Object.entries(s).map(([n, p]) => [n, { ...p, mu0: p.mu0 + 2e3 }])));
    assert.ok(Math.abs(off(made, T)) < 1e-6 && Math.abs(off(copied, T)) > 1e-3, `${off(made, T)}, copied ${off(copied, T)} V`); assert.deepEqual([code(made), code(copied)], [[], ['definition.mu0T']]);
    assert.deepEqual(code(above), ['definition.mu0T']); assert.match(above.warnings[0].fix, /your step, over the numbers of aqueous\(names, \{ T: /); // (and one step above the copy)
    assert.match(statusLine(copied), /across a boundary between materials.*used for membrane are for 298\.15 K/); assert.match(copied.warnings[0].fix, /aqueous\(names, \{ material: 'membrane' \}\)/);
  }
  assert.deepEqual([code(donnan(298.15, copy)), code(donnan(300, copy)), code(donnan(warm, () => ({ 'Na+': { D: 1e-9, mu0: -5e3 }, 'Cl-': { D: 1e-9, mu0: 0 } })))], [[], ['definition.mu0T, a note'], []]);
  // both materials by hand, an oil 5 kJ/mol above the table's numbers in the water: the step is its writer's at any T, and nothing is said
  const { species, materials: { water } } = aqueous(Object.keys(c), { epsr: 0 }), step = (by) => ({ epsr: 0, species: Object.fromEntries(Object.entries(water.species).map(([n, p]) => [n, { ...p, mu0: p.mu0 + by }])) });
  const film = compile2({ T: warm, species, materials: { water: step(0), oil: step(5e3) }, regions: ['water', 'oil', 'water'].map((material, k) => ({ name: 'amb'[k], material, length: 1e-6 })), contacts: { left: bath(c, { reference: 'phi' }), right: bath(c, { reference: 'phi' }) } }).solve();
  assert.deepEqual(code(film), []); assert.ok(Math.abs(film.c['Na+'][film.region.indexOf(1) + 1] / (100 * Math.exp(-5e3 / (GAS_CONSTANT * warm))) - 1) < 1e-6);
});

test('a number the writer gave stays through edits of T, though it equals the table\'s at some T on the way', async () => {
  const { aqueous, bath, trap, ohmic } = await import('../src/kit.js');
  const { compile } = await import('../src/index.js');
  const c = { 'K+': 10, 'Cl-': 10 }, D = 1.957e-9; // K⁺'s in the table, at 25 °C
  const cell = (at, opts) => compile({ T: at, library: [aqueous(['K+', 'Cl-'], { epsr: 0, ...opts })], regions: [{ name: 's', material: 'water', length: 1e-5, c0: c }], contacts: { left: bath(c, { reference: 'phi' }), right: bath(c, { reference: 'phi' }) } });
  const ion = (dev, n = 'K+') => dev.definition.materials.water.species[n].D, siemens = (dev) => dev.solve({ V: { right: 0.1 } }).terminals.right.current / 0.1;
  const asked = cell(320, { T: 320, D: { 'K+': D } }), round = asked.edit({ T: 298.15 }).edit({ T: 320 });
  assert.equal(ion(round), D, 'a D held fixed, by way of 25 °C');
  assert.ok(Math.abs(siemens(round) / siemens(asked) - 1) < 1e-9);
  assert.ok(Math.abs(siemens(round) / ((FARADAY ** 2 * 10 * (D + ion(round, 'Cl-'))) / (GAS_CONSTANT * 320 * 1e-5)) - 1) < 1e-6, 'Ohm\'s law with that D');
  // two sliders in one edit, D's at its default; and a changed spread of the piece
  for (const at of [310, 315, 298.15, 300]) assert.equal(ion(cell(298.15).edit({ 'materials/water/species/K+/D': D, T: at })), D, `${at} K`);
  const lib = aqueous(['K+', 'Cl-'], { epsr: 0 }), held = { ...lib.materials.water, species: { ...lib.materials.water.species, 'K+': { D: 1e-9, mu0: lib.materials.water.species['K+'].mu0 } } };
  assert.equal(ion(compile({ ...cell(298.15).definition, materials: { water: held } }).edit({ T: 310 }).edit({ T: 298.15 })), 1e-9);
  // a number nobody gave moves as it does in a device made there
  const moved = cell(300).edit({ T: 315 }).edit({ T: 280 }).edit({ T: 310 });
  assert.deepEqual(moved.definition, cell(310).definition);
  // a trap's level, worked out at 300 K, isn't walked away from by steps of 2 K
  const t = trap(semiconductor('Si', { T: 300 }), { density: 1e-5, tauN: 1e-6, tauP: 1e-6 }), end = ohmic({ V: 0, phi: 'uncharged' });
  const slab = compile({ T: 300, library: [t.library], bulkReactions: t.bulkReactions, regions: [{ name: 's', material: 'Si', length: 1e-6, c0: t.c0 }], contacts: { left: end, right: end } });
  const warm = slab.edit({ T: 302 });
  assert.throws(() => warm.edit({ T: 304 }), /its data are for 302 K and the device is at 304 K/);
  assert.equal(warm.edit({ T: 300 }).definition.T, 300);
  // nor a level the writer set, though it equals the table's at the T it's set at, or at one on the way
  const gap = (t) => semiconductor('Si', { T: t }).materials.Si.species['h+'].mu0, plain = compile({ T: 300, library: [semiconductor('Si', { T: 300 })], regions: [{ name: 's', material: 'Si', length: 1e-6, donors: 0.01 }], contacts: { left: end, right: end } });
  for (const t of [300, 301]) assert.throws(() => plain.edit({ 'materials/Si/species/h+/mu0': gap(t) }).edit({ T: 301 }).edit({ T: 350 }), /its data are for 301 K and the device is at 350 K/);
});

test('a material\'s number put back to what it was is the same device: a state of one is the other\'s', async () => {
  const { compile: compile2 } = await import('../src/index.js'), { aqueous, bath } = await import('../src/kit.js');
  const c = { 'Na+': 10, 'Cl-': 10 }, dev = compile2({ T: 300, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-5, c0: c }], contacts: { left: bath(c, { reference: 'phi' }) } });
  const path = 'materials/water/species/Na+/D', D = dev.definition.materials.water.species['Na+'].D, back = dev.edit({ [path]: 2 * D }).edit({ [path]: D });
  assert.ok(back.solve({ from: dev.solve() }).ok);
  assert.ok(dev.solve({ from: structuredClone(back.solve().state) }).ok);
  assert.throws(() => dev.edit({ [path]: 2 * D }).solve({ from: dev.solve() }), /another device/);
});

test('H⁺ and OH⁻ move with temperature by their own measured slopes, not by viscosity', async () => {
  const { aqueous } = await import('../src/kit.js');
  const D = (T, ion) => aqueous([ion], { T }).materials.water.species[ion].D, cold = 273.15;
  // PHREEQC's own law for them (phreeqc.dat, 2024: D·e^{d/T − d/298.15}·η₂₅/η, d 838 and 487; its T/298.15 as the other ions have it)
  const eta = (T) => { const t = T - 273.15; return 10 ** ((1.1709 * (20 - t) - 0.001827 * (t - 20) ** 2) / (t + 89.93)); };
  for (const [ion, D25, d, within] of [['H+', 9.311e-9, 838, 0.01], ['OH-', 5.273e-9, 487, 0.09]])
    for (const t of [0, 10, 20, 25, 37, 50]) {
      const T = cold + t, theirs = D25 * Math.exp(d / T - d / 298.15) * (eta(298.15) / eta(T)) * (T / 298.15);
      assert.ok(Math.abs(D(T, ion) / theirs - 1) < within, `${ion} at ${t} °C: ${D(T, ion)} against ${theirs}`);
    }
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
  assert.match(fe.warnings[0].detail, /^materials\.water: its μ° are for 298\.15 K, but the device is at 300 K, and interfaces\[0\]\.reactions\[0\], interfaces\[1\]\.reactions\[0\] read them: .*Give the material μ° for 300 K and mu0T: 300/);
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
  assert.match(stale.warnings[0].detail, /its μ° are for 298\.15 K, but the device is at 310\.15 K, and interfaces\["Pt\|water"\]\.reactions\[0\] reads them/);
  for (const [what, T, r] of [['at 25 °C', 298.15, rx], ['no reaction', 310.15, []]]) {
    const s = cell(T, r).solve({ V: { left: 0.4 } });
    assert.equal(s.ok, true, s.reason);
    assert.deepEqual(s.warnings.map((w) => w.code), [], what);
  }
});
