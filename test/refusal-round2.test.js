// The refusals and messages the 2.0 docs ports found (refusal-round2): each refused where it
// shouldn't have, or said what its user can't act on.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { pageTheory } from '../tools/demo-page.js';
import { compile } from '../src/index.js';
import { compile as compileSpec } from '../src/compile.js';
import { solve } from '../src/steady.js';
import * as fx from './slice-fixtures.js';

// api-decisions' D11 cell without its reaction: an ε = 0 two-region cell, a bath on the left, a
// plate port at I 0 on the right, nothing passing the r0 | r1 face
const L = 1e-5;
const portCell = () => compile({
  T: 300,
  species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'M+', z: 1, cRef: 1000 }, { name: 'e-', z: -1 }],
  materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283000 }, 'Cl-': { D: 2.03e-9, mu0: -131000 }, 'M+': { D: 1e-9, mu0: 70000 } } } },
  regions: [{ name: 'r0', material: 'water', length: L, c0: { 'K+': 30, 'M+': 50, 'Cl-': 80 } }, { name: 'r1', material: 'water', length: L, c0: { 'K+': 20, 'M+': 60, 'Cl-': 80 } }],
  interfaces: { 'r0|r1': { phi: 'uncharged', species: {} } },
  contacts: { left: { bath: { c: { 'K+': 20, 'Cl-': 20 }, reference: 'Cl-', sealed: ['M+'] }, V: 0 }, right: { phi: 'uncharged' } },
  ports: { el: { region: 'r1', window: [L, 2 * L], terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 } } },
  grid: { hmin: 4e-7, hmax: 3e-6 },
});

test('Kirchhoff at rest admits its supplies\' rounding: a cell whose one held terminal reads 4e-28 A/m² solves (it was refused), and the charged well at B = 52 is still refused on 1.2e-17', () => {
  // the bath's two supplies carry 0.32 and 0.033 mol/(m²·s) one way at levels of up to 174 RT; their
  // net, 4.0408e-28 A/m², is the state's rounding (2.2e-25 A/m² of it), and the last correction moved
  // nothing (5e-35)
  const r = portCell().solve();
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.identities.kirchhoff, null);
  const I = r.terminals;
  for (const t of ['left', 'right', 'el']) assert.ok(Math.abs(I[t].current) <= 1e-24, `${t}: ${I[t].current}`);
  // an island's leaks resolved above the rounding are still refused: the well at B = 52, solved blind,
  // 1.1688e-17 A/m² against 1.3e-23 (1e-6 of the currents, and a rounding of 1.5e-24; an ε-of-one-way
  // floor, 4.5e-10 there, would pass it)
  const blind = solve(compileSpec(fx.chargedWell(52)), null, {}, { identities: false });
  assert.ok(blind.ok, blind.reason);
  const k = blind.diagnostics.identities.kirchhoff;
  assert.match(k, /^Kirchhoff fails at the converged rows: the terminal currents -2\.91\d\de-25, 1\.168\de-17 A\/m² add to 1\.169e-17, where the state knows them to 1\.3e-23\. /);
  // in words its user can act on
  assert.doesNotMatch(k, /slice/);
  assert.match(k, /an island: a floating region, a well behind barriers, a face that all but blocks\) sits where the start left it.*solve\(\{ from, V \}\)/);
  assert.doesNotMatch(blind.diagnostics.identities.cuts, /slice/);
  assert.match(blind.diagnostics.identities.cuts, /isn't one flux .*solve\(\{ from, V \}\)/);
});

test('Chidsey at its formal voltage comes to the same rest as the held-zero-current cell', async () => {
  const html = readFileSync(new URL('../demos/chidsey.html', import.meta.url), 'utf8');
  const { monolayer } = await pageTheory(html, ['monolayer']);
  for (const [T, lambda, C, numerics] of [
    [274.15, 0.45, 1e-5], [274.15, 0.45, 1e-5, { rtol: 1e-9 }],
    [298.15, 0.85, 1e-6], [298.15, 0.85, 1e-8],
  ]) {
    const def = monolayer(lambda, T);
    def.interfaces['Au|acid'].capacitance.C = C;
    const dev = compile(def), free = dev.solve({ I: { left: 0 } });
    const held = dev.solve({ V: { left: 0 }, ...(numerics && { numerics }) });
    const at = `T = ${T}, λ = ${lambda}, C = ${C}`;
    assert.ok(free.ok, `${at}: ${free.reason}`);
    assert.ok(held.ok, `${at}: ${held.reason}`);
    assert.equal(held.diagnostics.identities.kirchhoff, null);
    assert.ok(Math.abs(free.terminals.left.V) < 2e-17, at);
    // Both surface species start at the same coverage and have the same μ°: the net rate,
    // stored charge and terminal currents vanish at the formal potential.
    for (const r of [held, free]) {
      const f = r.interfaces['Au|acid'];
      for (const theta of [f.theta.Fc, f.theta.FcClO4]) assert.ok(Math.abs(theta - 0.01) < 1e-16, at);
      assert.ok(Math.abs(r.electrodes['Au|acid'].charge) < 1e-21, at);
      assert.ok(Math.abs(f.rates[0].rate) < 1e-26, at);
      for (const side of ['left', 'right']) assert.ok(Math.abs(r.terminals[side].current) < 2e-22, at);
    }
    held.phi.forEach((x, k) => {
      if (Number.isNaN(x)) assert.ok(Number.isNaN(free.phi[k]), `${at}: missing φ[${k}]`);
      else assert.ok(Math.abs(x - free.phi[k]) < 5e-16, `${at}: φ[${k}] ${x} vs ${free.phi[k]}`);
    });
  }
});

test('the diffuse layer\'s edge-cell refusal names the grid option that sets that cell, and the width it gives solves', async () => {
  // NaCl 10 mol/m³ at 0.5 V across a | b, the layer on a's side: its edge half-cell 2.2 nm against the
  // 2.39 nm its state needs (diffuse.test.js's mesh condition). It cited a design note; now it says
  // which option of which region sets that cell
  const grid = { hmin: 4.4e-9, hmax: 1e-7 }, c = { 'Na+': 10, 'Cl-': 10 }, sp = { D: 1e-9, mu0: 0 };
  const dev = compile({ T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { salt: { epsr: 0, species: { 'Na+': sp, 'Cl-': sp } } },
    regions: [{ name: 'a', material: 'salt', length: 1e-6, c0: c, grid }, { name: 'b', material: 'salt', length: 1e-6, c0: c, grid }],
    interfaces: { 'a|b': { capacitance: { C: 0.2 }, diffuse: { epsr: 78.3 }, species: { 'Na+': 'blocked', 'Cl-': 'blocked' } } },
    contacts: { left: { bath: { c, reference: 'Cl-' }, V: 0 }, right: { bath: { c, reference: 'Cl-' }, V: 0.5 } } });
  const r = dev.solve();
  assert.equal(r.ok, false);
  const m = /give that face's edge cell at least ([\d.e+-]+) m, with a margin, as hRight of region 'a', whose right end is at the face \(regions\[0\]\.grid: \{ hRight \}, or dev\.regrid\(\{ regions: \{ "a": \{ …its grid, hRight: ([\d.e+-]+) \} \} \}\); it is capped at the region's hmax and length\/minCells, and the cells are scaled to fit\)/.exec(r.detail);
  assert.ok(m, r.reason);
  assert.doesNotMatch(r.detail, /a0-face|design|slice|docs\/internals/);
  const h = +m[1];
  assert.equal(+m[2], h);
  assert.ok(Math.abs(h - 2 * 2.39e-9) < 0.02e-9, `${h}`);
  // the advice taken, with a margin of 10%: then b's layer, the mirror image, is refused in its own
  // words (b's left end, hLeft), and with both the device solves
  const wider = dev.regrid({ regions: { a: { ...grid, hRight: 1.1 * h } } }), next = wider.solve();
  assert.equal(next.ok, false);
  assert.match(next.detail, /on its right side .* as hLeft of region 'b', whose left end is at the face \(regions\[1\]\.grid: \{ hLeft \}, or dev\.regrid\(\{ regions: \{ "b": \{ …its grid, hLeft: /);
  const both = dev.regrid({ regions: { a: { ...grid, hRight: 1.1 * h }, b: { ...grid, hLeft: 1.1 * h } } }), s = both.solve();
  assert.ok(s.ok, s.reason);
});

test('the kit takes no option it would drop: traces refuses a label or a shift naming nothing it draws, describe and unitWarnings a second argument', async () => {
  // (a sweep of every public function handed a misspelt option, refusal-round2's scratch/fuzzopts.mjs:
  // these four took it and drew or said the default; every other refused it already)
  const kit = await import('../src/kit.js');
  const { semiconductor, ohmic, units, traces, describe, unitWarnings } = kit;
  const def = { T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } };
  const r = compile(def).solve();
  assert.ok(r.ok, r.reason);
  const kitError = (re) => (e) => e.name === 'KitError' && re.test(e.message);
  // a misspelt trace id ('V:e' for 'V:e-') drew the default label
  assert.throws(() => traces(r, { labels: { 'V:e': 'Fermi level' } }), kitError(/^traces: labels\.V:e: no trace 'V:e' is drawn \(the ids drawn: 'V:e-', 'Vstd:e-', 'V:h\+', 'Vstd:h\+'\)/));
  // a trace that this drawing leaves out is not drawn either (standard: false drops 'Vstd:e-')
  assert.throws(() => traces(r, { standard: false, labels: { 'Vstd:e-': 'E_c' } }), kitError(/no trace 'Vstd:e-' is drawn \(the ids drawn: 'V:e-', 'V:h\+'\)/));
  assert.throws(() => traces(r, { shifts: { 'e': 0.1 } }), kitError(/^traces: shifts\.e: no species 'e' is drawn \(a shift is per species drawn: 'e-', 'h\+'\)/));
  assert.throws(() => traces(r, { species: ['e-'], shifts: { 'h+': 0.1 } }), kitError(/shifts\.h\+: no species 'h\+' is drawn/));
  // the right spellings still work, and an undefined entry is no entry
  const t = traces(r, { labels: { 'V:e-': 'Fermi level', 'V:h+': undefined }, shifts: { 'h+': 0.2, 'e-': undefined } });
  assert.equal(t.series.find((s) => s.id === 'V:e-').label, 'Fermi level');
  assert.equal(t.series.find((s) => s.id === 'V:h+').shift, 0.2);
  assert.throws(() => describe(def, { verbose: true }), kitError(/^describe\(def\) takes the definition alone/));
  assert.throws(() => unitWarnings(def, { strict: true }), kitError(/^unitWarnings\(def\) takes the definition alone/));
  assert.match(describe(def), /^2 regions/);
  assert.deepEqual(unitWarnings(def), []);
});

// a cell of two salt solutions across a capacitive face, ions blocked: a membrane
const membrane = (face, V = 0.1) => {
  const grid = { hmin: 2e-9, hmax: 1e-7 }, c = { 'Na+': 100, 'Cl-': 100 }, sp = { D: 1e-9, mu0: 0 };
  return compile({ T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { salt: { epsr: 0, species: { 'Na+': sp, 'Cl-': sp } } },
    regions: [{ name: 'a', material: 'salt', length: 1e-6, c0: c, grid }, { name: 'b', material: 'salt', length: 1e-6, c0: c, grid }],
    interfaces: { 'a|b': { diffuse: { epsr: 78.3 }, species: { 'Na+': 'blocked', 'Cl-': 'blocked' }, ...face } },
    contacts: { left: { bath: { c, reference: 'Cl-' }, V: 0 }, right: { bath: { c, reference: 'Cl-' }, V } } });
};

test('a membrane\'s zeroCharge is refused in words that name the fix (the face\'s dipole), and the dipole is where it holds no charge', () => {
  // it said "capacitance.zeroCharge: not taken here in 2.0 (this takes phi, dipole, …)", which read as
  // planned (docs-reliability 2, docs-conventions 1)
  assert.throws(() => membrane({ capacitance: { C: 0.01, zeroCharge: 0.05 } }), (e) => e.name === 'DefinitionError' &&
    /^interfaces\["a\|b"\]\.capacitance\.zeroCharge: a zero charge is a conductor's .* the displacement through a capacitor is −C·\(Δφ − dipole\), .* leave zeroCharge out, and give dipole \(V\) for a zero charge at another drop$/.test(e.message));
  // what the message says, measured: D = −C·(V − dipole), V the face's drop between its planes, at a
  // dipole of 0, 0.05 and −0.03 V (to 1e-12 of C·V)
  for (const d of [0, 0.05, -0.03]) {
    const r = membrane({ capacitance: { C: 0.01 }, ...(d && { dipole: d }) }).solve(), f = r.interfaces['a|b'];
    assert.ok(r.ok, r.reason);
    assert.ok(Math.abs(f.V - 0.1) < 0.01, `the drop ${f.V}`);
    assert.ok(Math.abs(f.displacement + 0.01 * (f.V - d)) <= 1e-12 * 0.01 * 0.1, `dipole ${d}: D ${f.displacement} against ${-0.01 * (f.V - d)}`);
  }
});

test('messages the docs ports found, each saying what its user can do: \'bulk\' at ε = 0, a port\'s area profile, a metal face\'s two needs, a temperature edit, the cold start\'s sentence, a planned face, vacuumDipole\'s sides', async () => {
  const kit = await import('../src/kit.js');
  const { GAS_CONSTANT, FARADAY, units } = await import('../src/index.js');
  const { aqueous, bath, ohmic, semiconductor, metal, AgAgCl, tabulate, vacuumDipole } = kit;
  const defError = (re) => (e) => e.name === 'DefinitionError' && re.test(e.message);
  const INTERNAL = /src|slice|\b2B\b|a0-face|design|internals\.md|the draft/;
  // 'bulk' at the end of a strictly neutral film of electrons under a gate (templates-semiconductors.md's TFT): it said
  // "Use phi: 'pinned'", which ε = 0 refuses; 'uncharged' is what holds there
  const T = 300, VT = (GAS_CONSTANT * T) / FARADAY;
  const tft = (phi) => compile({ T, species: [{ name: 'e-', z: -1, cRef: 46 }], materials: { film: { epsr: 0, species: { 'e-': { D: 1e-3 * VT, mu0: 0 } } } },
    regions: [{ name: 'channel', material: 'film', length: 10e-6 }],
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi }, right: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi } },
    ports: { gate: { region: 'channel', V: 0, area: 1 / 20e-9, capacitance: { C: 1e-3, zeroCharge: 0.3 } } }, grid: { hmin: 1e-8, hmax: 1e-7 } });
  assert.throws(() => tft('bulk'), defError(/all have one sign\. At ε = 0 give phi: 'uncharged'/));
  assert.ok(tft('uncharged').solve({ V: { gate: 2 } }).ok);
  // a port's area as a profile (2.x): it dumped all 61 points
  const water = aqueous(['Na+', 'Cl-'], { epsr: 0 }), salty = bath({ 'Na+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 });
  const area = tabulate((x) => 1e3 * (1 + x / 1e-5), { x0: 0, x1: 1e-5, n: 61 });
  assert.throws(() => compile({ T: 298.15, library: [water], regions: [{ name: 'w', material: 'water', length: 1e-5 }], contacts: { left: salty },
    ports: { p: { region: 'w', terminal: 'Cl-', V: 0, area, capacitance: { C: 0.2, zeroCharge: 0 } } } }),
  (e) => defError(/^ports\.p\.area: an area varying along the window \(a profile\) is planned for 2\.x, not built yet: give one number, m² of electrode per m³ of the window, got a profile \{ x, values \} of 61 points$/)(e) && e.message.length < 200);
  // a metal face beside ε = 0 water: both laws named, and a double layer's both needs at once (it asked for the
  // capacitor, then the layer; since the uncharged face, it names that too: the uncharged-face piece)
  const fe = (face) => compile({ T: 298.15, library: [aqueous(['Fe3+', 'Fe2+', 'Cl-', 'K+'], { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5 }],
    interfaces: { 'Pt|water': face }, contacts: { left: ohmic({ carriers: ['e-'] }), right: bath({ 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, { reference: AgAgCl, V: 0 }) } });
  const rx = [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-5 }];
  assert.throws(() => fe({ reactions: rx }), defError(/choose its face's law: phi: 'uncharged' \(no double layer.*\) or a double layer, capacitance: \{ C, zeroCharge \}, and diffuse: \{ epsr \} \(78\.3 for water\): the electrolyte is strictly neutral/));
  assert.ok(fe({ phi: 'uncharged', reactions: rx }).solve().ok);
  assert.ok(fe({ capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: rx }).solve().ok);
  // a temperature edit: the refusal names the edit that works (it named only the kit call), and it does
  // (silicon with a μ° of the writer's own, worked out at the old T: without one an edit of T moves it)
  const doped = semiconductor('Si');
  doped.materials.Si.species['h+'].mu0 -= 2e3; // the gap narrowed 21 meV
  const si = compile({ T: 300, library: [doped], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  assert.throws(() => si.edit({ T: 350 }), defError(/in an edit, dev\.edit\(\{ T: 350, 'materials\/Si': semiconductor\('Si', \{ T: 350 \}\)\.materials\.Si \}\)/));
  assert.throws(() => si.edit({ T: 350, library: [semiconductor('Si', { T: 350 })] }), (e) => e.name === 'CallError' && /'materials\/Si': semiconductor\('Si', \{ T: 350 \}\)\.materials\.Si/.test(e.message));
  const hot = si.edit({ T: 350, 'materials/Si': semiconductor('Si', { T: 350 }).materials.Si });
  assert.equal(hot.definition.materials.Si.T, 350);
  assert.ok(hot.solve().ok);
  // the cold start's sentence (docs-statistics 1): "the starting amount of the amount of H+ …'s stretch"
  const aq = aqueous(['H+', 'Cl-'], { epsr: 0 });
  aq.materials.water.statistics = [{ type: 'lattice', species: ['H+', 'Cl-'], cMax: 5000 }];
  const sealed = compile({ T: 298.15, library: [aq], regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'H+': 10, 'Cl-': 10 } }],
    contacts: { left: { terminal: 'Cl-', species: { 'Cl-': 'equilibrium' }, V: 0, phi: 'bulk' } } }).solve();
  if (!sealed.ok) {
    assert.doesNotMatch(sealed.detail, /of the amount of|'s stretch\b/);
    // (worded in dec4a-fixes' form at the merge: the sealed amount, then why no level holds it)
    assert.match(sealed.detail, /the amount of H\+ at x = 0 m .* is sealed in, and no level of its stretch holds its starting amount/);
  }
  // a pinned face of two planes, planned: said without the build's words
  const twoPlanes = () => compile({ T, library: [semiconductor('Si'), semiconductor('Ge')],
    regions: [{ name: 'a', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'b', material: 'Ge', length: 1e-6, donors: units.perCm3(1e17) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, interfaces: { 'a|b': { dipole: 0.1, planes: [{ name: 'p1' }, { name: 'p2' }] } } });
  assert.throws(twoPlanes, (e) => /planes: a pinned face of 2 planes is planned, not built yet/.test(e.message) && !INTERNAL.test(e.message));
  // vacuumDipole's sides swapped against the definition's one face of the two: refused (it gave the
  // negative, silently), in the face's order it is the dipole
  const def = { T, library: [semiconductor('Si'), semiconductor('Ge')], regions: [{ name: 'a', material: 'Si', length: 1e-6 }, { name: 'b', material: 'Ge', length: 1e-6 }] };
  const sideSi = { material: 'Si', anchor: 'e-', offset: 4.05 }, sideGe = { material: 'Ge', anchor: 'e-', offset: 4.0 };
  assert.throws(() => vacuumDipole(def, sideGe, sideSi), (e) => e.name === 'KitError' && /^vacuumDipole: left is 'Ge' and right 'Si', but the definition's face of the two is 'a\|b', 'Si' on its left: its dipole \(φ_R − φ_L\) is vacuumDipole\(def, <the 'Si' side>, <the 'Ge' side>\), this one's negative$/.test(e.message));
  const d = vacuumDipole(def, sideSi, sideGe);
  assert.equal(d, -vacuumDipole({ library: def.library }, sideGe, sideSi));
});

test('a failed advance asked to record says it failed when its trace is read, not that it records nothing unless asked', async () => {
  // a reverse diode's state from coarse fixed steps carries an error over its promise; the next call
  // refuses at once (advance-current.test.js's case), with record given
  const { semiconductor, ohmic, units } = { ...(await import('../src/kit.js')), ...(await import('../src/index.js')) };
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }, { name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  const coarse = dev.advance({ from: dev.solve({ V: { left: -1 } }), by: 5e-11, step: 1e-12, V: { left: -1.1 } });
  assert.ok(coarse.ok, coarse.reason);
  const r = dev.advance({ from: coarse, by: 1e-7 / 1024, record: { every: 1e-11 } });
  assert.equal(r.ok, false);
  assert.throws(() => r.trace, (e) => e.name === 'ResultError' && e.message.startsWith(`advance failed, so it has no trace: ${r.reason}`));
  // unasked, it still says how to ask
  const quiet = dev.advance({ from: coarse, by: 1e-7 / 1024 });
  assert.throws(() => quiet.trace, /records nothing unless asked/);
});

test('a probe reads a membrane\'s flux as r.interfaces does, and a tie\'s per area of the face on a sphere', async () => {
  // a membrane's links were refused ("reports no flux", beside a result that reports it); a tie's flux
  // read its total through the face, not per area, where the cross-section isn't 1
  const { aqueous, bath, semiconductor, ohmic } = await import('../src/kit.js');
  const { units } = await import('../src/index.js');
  const out = { 'Na+': 440, 'K+': 20, 'Cl-': 460 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 450 };
  const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 });
  const cell = compile({ T: 298.15, library: [water],
    regions: [{ name: 'out', material: 'water', length: 1e-6, c0: out }, { name: 'in', material: 'water', length: 1e-6, c0: inside }],
    interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.4 }, species: { 'Na+': { type: 'conductance', G: 10 }, 'K+': { type: 'conductance', G: 300 }, 'Cl-': 'blocked' } } },
    contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', V: -0.065 }) }, grid: { hmin: 20e-9, hmax: 0.2e-6 } });
  const rest = cell.solve();
  assert.ok(rest.ok, rest.reason);
  const probes = [{ interface: 'out|in', flux: 'Na+' }, { interface: 'out|in', flux: 'K+' }];
  const a = cell.advance({ from: rest, by: 1e-4, V: { right: -0.01 }, record: { every: 5e-5, probes } });
  assert.ok(a.ok, a.reason);
  const [na, k] = a.trace.probes, f = a.interfaces['out|in'].flux;
  assert.ok(Math.abs(f['Na+']) > 1e-9 && Math.abs(f['K+']) > 1e-9, JSON.stringify(f));
  assert.ok(Math.abs(na.at(-1) - f['Na+']) <= 1e-12 * Math.abs(f['Na+']), `Na+: ${na.at(-1)} against ${f['Na+']}`);
  assert.ok(Math.abs(k.at(-1) - f['K+']) <= 1e-12 * Math.abs(f['K+']), `K+: ${k.at(-1)} against ${f['K+']}`);
  assert.throws(() => cell.advance({ from: rest, by: 1e-4, record: { every: 5e-5, probes: [{ interface: 'out|in', flux: 'Cl-' }] } }), /reports no flux of "Cl-" \(it reports Na\+, K\+\)/);
  // a heterojunction on a sphere of r0 1 µm, its carriers tied across the face: the probe at the end is
  // the result's flux per area (the face's area is 4π(r0 + 1 µm)², not 1)
  const het = compile({ T: 300, library: [semiconductor('Si'), semiconductor('Ge')], geometry: { type: 'spherical', r0: 1e-6 },
    regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e17) }, { name: 'n', material: 'Ge', length: 1e-6, donors: units.perCm3(1e17) }],
    interfaces: { 'p|n': { step: { species: 'e-', value: 0 } } }, contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  const on = het.solve({ V: { left: 0.3 } });
  assert.ok(on.ok, on.reason);
  const b = het.advance({ from: on, by: 1e-9, record: { every: 5e-10, probes: [{ interface: 'p|n', flux: 'h+' }] } }), hf = b.interfaces['p|n'].flux['h+'];
  assert.ok(b.ok, b.reason);
  assert.ok(Math.abs(hf) > 0, `${hf}`);
  assert.ok(Math.abs(b.trace.probes[0].at(-1) - hf) <= 1e-12 * Math.abs(hf), `h+: ${b.trace.probes[0].at(-1)} against ${hf}`);
});
