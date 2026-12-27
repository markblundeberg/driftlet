// describe(def) (src/describe.js): 1.x's test/describe.test.js on 2.0 definitions. Its numbers are
// closed forms: a Debye length √(εRT/(F²Σz²c)), L²/D, a bath's level (μ° + RT ln(c/c_ref))/(zF).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, EPS0, AVOGADRO, DefinitionError } from '../src/index.js';
import { describe, semiconductor, ohmic, bath, aqueous, metal, half, waterMu0, IONS, SHE, SEMICONDUCTORS, units } from '../src/kit.js';

const Si = semiconductor('Si');
const pn = (grid = { hmin: 1e-9, hmax: 20e-9 }) => ({
  T: 300, library: [Si],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0.5 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e13 } }],
  grid,
});
const debye = (epsr, zzc, T = 300) => Math.sqrt((epsr * EPS0 * GAS_CONSTANT * T) / (FARADAY * FARADAY * zzc));

test('a pn diode: regions with doping and Debye lengths, faces, contacts, time scales and its mobility caution', () => {
  const text = describe(pn()), eps = Si.materials.Si.epsr;
  const nm = (x) => `${+(x * 1e9).toPrecision(3)} nm`;
  assert.match(text, /^2 regions, 2 µm, \d+ nodes, T = 300 K/);
  assert.ok(text.includes(`n [Si] 1 µm: εr ${eps}, fixed charge donor-like 1.00e+17 cm⁻³, Debye length ${nm(debye(eps, units.perCm3(1e17)))}`), text);
  assert.ok(text.includes(`acceptor-like 1.00e+16 cm⁻³, Debye length ${nm(debye(eps, units.perCm3(1e16)))}`), text);
  assert.match(text, /n \| p: same material/);
  assert.match(text, /right: held at 0\.5 V \(terminal e-\); exchanges e-, h\+; φ bulk/);
  assert.match(text, /e- \+ h\+ = 0 in Si/);
  // L²/D with the slower carrier's D
  const D = Math.min(Si.materials.Si.species['e-'].D, Si.materials.Si.species['h+'].D);
  assert.ok(text.includes(`diffusion across n: L²/D up to ${+((1e-12 / D) * 1e12).toPrecision(3)} ps`), text);
  assert.match(text, /warnings:\n {2}Currents through region 'n' may read too large: at 1\.00e\+17 cm⁻³ of dopants, [^\n]*lightly doped silicon[^\n]*$/);
  const light = pn();
  light.regions[0].donors = units.perCm3(9e16);
  assert.doesNotMatch(describe(light), /warnings/);
});

test("the Debye length counts the doping's carriers, even when c0 lists a trace of something else", () => {
  const def = pn();
  def.library = [{ ...Si, species: [...Si.species, { name: 'T', z: 1, cRef: 1 }], materials: { Si: { ...Si.materials.Si, species: { ...Si.materials.Si.species, T: { D: 0, mu0: 0 } } } } }];
  def.regions[0].c0 = { T: 1e-12 };
  assert.match(describe(def), /n \[Si\] 1 µm: .*Debye length 13 nm/);
});

test('a c0 written as a profile ({ x, values }) is read at the nodes, not thrown on', () => {
  const bar = (c0) => ({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'bar', material: 'Si', length: 1e-3, donors: units.perCm3(1e15), c0: { 'h+': c0 } }], contacts: { left: ohmic({ V: 1 }), right: ohmic({ V: 0 }) }, grid: { hmin: 5e-6, hmax: 5e-6 } });
  assert.match(describe(bar({ x: [0, 5e-4, 1e-3], values: [1e-9, 1e-6, 1e-9] })), /bar \[Si\] 1 mm: .*Debye length 130 nm/);
  // a profile that dominates the screening is read at its largest node value (1 mol/m³ of holes)
  assert.match(describe(bar({ x: [0, 5e-4, 1e-3], values: [1e-9, 1, 1e-9] })), /bar \[Si\] 1 mm: .*Debye length 3.76 nm/);
});

test('a coarse grid against the Debye length is warned of, with the unit slips; a definition 2.0 refuses throws', () => {
  const coarse = describe(pn({ hmin: 30e-9, hmax: 50e-9 }));
  assert.match(coarse, /^ {2}n: end cells of [\d.]+ nm are coarser than the Debye length, 13 nm/m);
  const slip = pn();
  slip.library = [{ ...Si, materials: { Si: { ...Si.materials.Si, species: { ...Si.materials.Si.species, 'e-': { ...Si.materials.Si.species['e-'], D: 36 } } } } }];
  assert.match(describe(slip), /warnings:\n(.|\n)*spreads at 36 m²\/s, [^\n]*library\[0\]\.materials\.Si\.species\["e-"\]\.D: if that number is in cm²\/s/);
  assert.throws(() => describe({ species: [] }), DefinitionError);
});

test('a bath read through a reference ion says where its φ, or its SHE level, sits against its terminal', () => {
  const cell = (c, offset) => ({
    T: 298.15, library: [aqueous(Object.keys(c), { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-4 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(c, { reference: 'Cl-', V: 0, ...(offset !== undefined && { offset }) }) },
  });
  const RT = GAS_CONSTANT * 298.15, gap = (c) => -(IONS['Cl-'].mu0 + RT * Math.log(c / 1000)) / FARADAY;
  const kcl = { 'K+': 500, 'Cl-': 500 };
  assert.match(describe(cell(kcl)), new RegExp(`right: .*the bath's φ is at V − ${gap(500).toFixed(3)} V \\(on the usual tables' μ°`));
  assert.match(describe(cell(kcl, gap(500))), /the bath's φ is at V \(/, 'an offset of that much reads φ');
  assert.match(describe(cell({ 'H+': 100, 'Cl-': 100 })), new RegExp(`the bath's SHE level is at V − ${(gap(100) - IONS['H+'].mu0 / FARADAY).toFixed(3)} V`));
  const byPhi = describe({ ...cell(kcl), contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(kcl, { reference: 'phi', V: 0 }) } });
  assert.doesNotMatch(byPhi, /SHE/, 'a bath read by its φ says nothing of SHE');
  assert.match(byPhi, /right: held at 0 V \(terminal: the bath φ\)/);
});

test('an outside out of equilibrium with a reaction at the contact is warned of; ohmic contacts with recombination are not', () => {
  // H⁺ + OH⁻ ⇌ H₂O with the tables' μ°: a bath at 0.1 mM each is a little short of K_w.
  const water = (c) => ({
    T: 298.15, library: [aqueous(['Na+', 'Cl-', 'H+', 'OH-'], { epsr: 0 })],
    regions: [{ name: 'water', material: 'water', length: 1e-5 }],
    contacts: { left: bath({ 'Na+': 100, 'Cl-': 100, 'H+': c, 'OH-': c }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 100, 'Cl-': 100, 'H+': c, 'OH-': c }, { reference: 'Cl-', V: 0 }) },
    bulkReactions: [{ equation: 'H+ + OH- = H2O', fixed: { H2O: -237.1e3 }, kf: { water: 1.4e8 } }],
  });
  const off = describe(water(1e-4));
  const a = +off.match(/contacts\.left: the outside isn't in equilibrium with bulkReactions\[0\] \(H\+ \+ OH- = H2O; A = (-?[\d.]+) RT/)[1];
  assert.match(off, /contacts\.right: the outside isn't in equilibrium/);
  // at c e^{−a/2}, each μ up by −a/2 RT, it's in equilibrium (to the 3 digits A is printed to)
  assert.doesNotMatch(describe(water(1e-4 * Math.exp(-a / 2))), /isn't in equilibrium/);
  assert.doesNotMatch(describe(pn()), /isn't in equilibrium/, 'ohmic contacts hold e⁻ and h⁺ at one level');
});

// Fable round 5's review of 1.x: a region filled from its bath, with no c0, had no Debye length and no
// warning of end cells coarser than it.
test("describe() reads a bath-fed region's Debye length from its bath", () => {
  const c = { 'Na+': 1, 'Cl-': 1 }, lib = aqueous(['Na+', 'Cl-']);
  const text = describe({
    T: 298.15, library: [lib, metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-7 }, { name: 'water', material: 'water', length: 1e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.1 }), right: bath(c, { reference: 'Cl-', V: 0 }) },
    grid: { hmin: 1e-7, hmax: 1e-7 },
  });
  const lambda = debye(lib.materials.water.epsr, 2, 298.15);
  assert.ok(text.includes(`Debye length ${+(lambda * 1e9).toPrecision(3)} nm`), text);
  assert.match(text, /coarser than the Debye length/);
});

// (the docs' silver electrodes write it so, and describe() threw a TypeError on them)
test("a metal's zero charge against a reference electrode is said as given, with the V − φ it comes to: textbook potentials, on either side of the metal", () => {
  const fe = { 'Fe3+': 5, 'Fe2+': 5 }, said = (zeroCharge, at) => {
    const face = { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.4 } }, z = Object.entries(at).reduce((q, [name, c]) => q + IONS[name].z * c, 0);
    const text = describe({
      T: 298.15, library: [aqueous([...Object.keys(at), 'Na+', 'ClO4-'], { epsr: 0 }), metal('Pt')],
      regions: [{ name: 'a', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5, c0: { ...at, 'Na+': 100, 'ClO4-': 100 + z } }, { name: 'b', material: 'Pt', length: 1e-6 }],
      interfaces: { 'a|water': face, 'water|b': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
    });
    return ['a \\| water', 'water \\| b'].map((name) => new RegExp(`^  ${name}: capacitive, C = 0\\.2 F/m², zeroCharge (.*) \\(V − φ (\\S+) V\\);`, 'm').exec(text)?.slice(1) ?? text);
  };
  // V − φ is on the hydrogen scale with the library's μ°: E°(Fe³⁺/Fe²⁺) 0.771 V, E°(Ag⁺/Ag) 0.799 V less 59.16 mV a decade under 1 M
  for (const [words, V] of said({ E: 0, vs: { equation: 'Fe3+ + e- = Fe2+', at: fe } }, fe)) { assert.equal(words, '0 V against Fe3+ + e- = Fe2+ at Fe3+ 5, Fe2+ 5 mol/m³'); assert.ok(Math.abs(V - 0.771) < 3e-3, V); }
  for (const [words, V] of said({ E: -0.7, vs: { ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), at: { 'Ag+': 10 } } }, { 'Ag+': 10 })) { assert.equal(words, '-0.7 V against Ag+ + e- = Ag(s) at Ag+ 10 mol/m³'); assert.ok(Math.abs(V - (0.799 - 2 * 0.05916 - 0.7)) < 2e-3, V); }
  // the kit's electrode by its ion alone: SHE, H⁺ at 1 M
  for (const [words, V] of said({ E: 0.25, vs: { ion: 'H+', offset: SHE.offset, at: { 'H+': 1000 } } }, { 'H+': 1000 })) { assert.equal(words, '0.25 V against the H+ electrode at H+ 1000 mol/m³'); assert.equal(V, '0.25'); }
});

// Butler–Volmer passes an equation's n electrons in one step, e^{α n Fη/RT}: water splitting written as its four-electron
// equation climbs a decade every 30 mV at the default α, where O₂ is measured near 120. Said before a page teaches it
test('several electrons in one step: the Tafel slopes they give, a warning where alpha was left out, and its advice gives the slope asked for', () => {
  const oer = { ...half('2 H2O = O2(g) + 4 H+ + 4 e-', { H2O: waterMu0(298.15), 'O2(g)': 0 }), k0: 1e-10 }, her = { ...half('2 H+ + 2 e- = H2(g)', { 'H2(g)': 0 }), k0: 0.1, alpha: 0.25 };
  const def = (alpha) => ({
    T: 298.15, library: [aqueous(['H+', 'ClO4-'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'cat', material: 'Pt', length: 1e-6 }, { name: 'acid', material: 'water', length: 1e-5, c0: { 'H+': 1000, 'ClO4-': 1000 } }, { name: 'ano', material: 'Pt', length: 1e-6 }],
    interfaces: { 'cat|acid': { phi: 'uncharged', reactions: [her] }, 'acid|ano': { phi: 'uncharged', reactions: [{ ...oer, ...(alpha && { alpha }) }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 1.23 }) },
  });
  const text = describe(def());
  assert.match(text, /α 0\.5, 4 electrons in one step: 29\.6 mV\/decade as written, 29\.6 mV\/decade back/);
  assert.match(text, /α 0\.25, 2 electrons in one step: 118 mV\/decade as written, 39\.4 mV\/decade back/);
  const [advice, ...others] = text.split('\n').filter((l) => /default alpha/.test(l));
  assert.equal(others.length, 0); // (the hydrogen electrode's alpha was given)
  const alpha = +/: ([\d.]+) for 120 mV/.exec(advice)[1];
  assert.doesNotMatch(describe(def(alpha)), /default alpha/);
  // the anode's overpotential over two decades of current, the cathode's and the acid's share taken off at the metal's own face
  const dev = compile(def(alpha)), at = (I, from) => { const r = dev.solve({ ...(from && { from }), I: { right: I } }); assert.ok(r.ok, r.reason); return r; };
  const a = at(0.1), b = at(10, a), eta = (r) => { const k = r.x.indexOf(r.x.at(-1) - 1e-6); return r.terminals.right.V - r.phi[k]; };
  assert.ok(Math.abs((eta(b) - eta(a)) / 2 - 0.12) < 1e-3, `${eta(b) - eta(a)} V over two decades`);
});

test('the dielectric relaxation time is ε/σ, σ by the carriers there and their own D: a p layer\'s holes, an intrinsic layer\'s both, a salt\'s two ions', () => {
  const relax = (def) => Object.fromEntries([...describe(def).matchAll(/dielectric relaxation in (\w+): ~([\d.]+) (\w?)s/g)].map(([, name, v, p]) => [name, v * { '': 1, m: 1e-3, µ: 1e-6, n: 1e-9, p: 1e-12, f: 1e-15 }[p]]));
  // (σ = q(nμ_n + pμ_p), from the tabulated mobilities)
  const q = FARADAY / AVOGADRO, near = (got, want, what) => assert.ok(Math.abs(got / want - 1) < 6e-3, `${what}: ${got} s, expected ${want}`);
  for (const [name, mun, mup] of [['Si', 1500, 450], ['GaAs', 8500, 400]]) {
    const eps = SEMICONDUCTORS[name].epsr * EPS0, def = { ...pn(), library: [semiconductor(name)], bulkReactions: [] };
    def.regions = def.regions.map((g) => ({ ...g, material: name }));
    const t = relax(def);
    near(t.n, eps / (q * 1e17 * mun * 100), `${name} n`); // (cm⁻³ · cm²/Vs · 100 = S/m per C)
    near(t.p, eps / (q * 1e16 * mup * 100), `${name} p`);
  }
  // germanium doped below its n_i: p = N_A/2 + √(N_A²/4 + n_i²), and n as many less N_A
  const Ge = SEMICONDUCTORS.Ge, NA = 1e13, ni2 = Ge.Nc * Ge.Nv * Math.exp((-Ge.Eg * FARADAY) / (GAS_CONSTANT * 300)), p = NA / 2 + Math.sqrt(NA ** 2 / 4 + ni2);
  const ge = relax({ T: 300, library: [semiconductor('Ge')], regions: [{ name: 'bar', material: 'Ge', length: 1e-3, acceptors: units.perCm3(NA) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  near(ge.bar, (Ge.epsr * EPS0) / (q * 100 * (p * Ge.mup + (p - NA) * Ge.mun)), 'Ge');
  // 100 mM KCl: κ = F²c(D₊ + D₋)/RT, from c0 or from the bath
  const c = { 'K+': 100, 'Cl-': 100 }, kappa = (FARADAY ** 2 * 100 * (IONS['K+'].D + IONS['Cl-'].D)) / (GAS_CONSTANT * 298.15);
  for (const c0 of [undefined, c]) {
    const lib = aqueous(['K+', 'Cl-']);
    const t = relax({ T: 298.15, library: [lib], regions: [{ name: 'salt', material: 'water', length: 1e-7, ...(c0 && { c0 }) }], contacts: { left: bath(c, { reference: 'Cl-', V: 0 }), right: bath(c, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 1e-10, hmax: 1e-9 } });
    near(t.salt, (lib.materials.water.epsr * EPS0) / kappa, 'KCl');
  }
});

test('a bath\'s φ is where the solve puts it: a kit electrode away from 25 °C, a reference that is a trace; nothing is said of one with statistics', async () => {
  const { compile } = await import('../src/index.js'), { aqueous, bath, AgAgCl } = await import('../src/kit.js');
  const film = (T, c, reference, more) => { const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 }); Object.assign(lib.materials.water, more); return compile({ T, library: [lib], regions: [{ name: 's', material: 'water', length: 1e-4 }], contacts: { left: bath(c, { reference, V: 0 }) } }); };
  for (const [T, c, reference] of [[323.15, 100, AgAgCl], [298.15, 100, 'Cl-'], [310, 1, 'Na+']]) {
    const dev = film(T, { 'Na+': c, 'Cl-': c }, reference), said = /the bath's φ is at V ([+−]) ([\d.]+) V/.exec(describe(dev.definition)), r = dev.solve();
    assert.ok(Math.abs((said[1] === '−' ? -1 : 1) * said[2] - r.phi[0]) < 6e-4, `${T} K: ${said[0]} against ${r.phi[0]}`);
  }
  assert.doesNotMatch(describe(film(298.15, { 'Na+': 100, 'Cl-': 100 }, 'Cl-', { statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], epsr: 78.3 }] }).definition), /the bath's φ is at/);
});
