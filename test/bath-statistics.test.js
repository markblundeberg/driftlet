import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, AVOGADRO, EPS0, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { AgAgCl, aqueous, bath } from '../src/kit.js';
import { pageTheory } from '../tools/demo-page.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const salt = (c) => ({ 'Na+': c, 'Cl-': c });
const near = (got, want, tol, what) => assert.ok(Math.abs(got - want) <= tol, `${what}: ${got} vs ${want} (±${tol})`);

test('a Debye–Hückel bath holds mixed-valence ions at their closed-form levels against Ag/AgCl', () => {
  const names = ['Cl-', 'Zn2+', 'K+'], trace = 1e-5;
  const c = { 'Zn2+': 12, 'K+': trace, 'Cl-': 24 + trace };
  const lib = aqueous(names, { epsr: 0 });
  const water = lib.materials.water, epsr = 74, a = 0.43e-9;
  water.statistics = [{ type: 'debye-huckel', species: names, epsr, a }];
  const V = 0, offset = -0.035;
  const r = compile({
    T, library: [lib],
    regions: [{ name: 'water', material: 'water', length: 1e-6 }],
    contacts: { left: bath(c, { reference: AgAgCl, V, offset }) },
  }).solve();
  assert.equal(r.ok, true, r.reason);

  const eps = epsr * EPS0, ionic = 0.5 * (4 * c['Zn2+'] + c['Cl-'] + c['K+']);
  const kappa = FARADAY * Math.sqrt(2 * ionic / (eps * RT));
  const bjerrum = FARADAY ** 2 / (4 * Math.PI * eps * AVOGADRO * RT);
  const chemical = ({ name, z, cRef }) => water.species[name].mu0 +
    RT * Math.log((c[name] / cRef) * Math.exp(-(z ** 2) * bjerrum * kappa / (2 * (1 + kappa * a))));
  const phi = V + AgAgCl.offset + offset + chemical(lib.species.find(({ name }) => name === 'Cl-')) / FARADAY;
  near(r.phi[0], phi, 2e-13, 'the bath’s potential at the Ag/AgCl voltage');
  for (const sp of lib.species) {
    near(r.mu[sp.name][0], chemical(sp) + sp.z * FARADAY * phi, 1e-7, `${sp.name} μ̄ (J/mol)`);
    near(r.c[sp.name][0] / c[sp.name], 1, 2e-12, `${sp.name} concentration relative to its bath`);
  }
});

test('a bath of its own lattice material uses the shared vacancy fraction before the Donnan step', () => {
  const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 });
  lib.species.push({ name: 'S', z: 0, cRef: 20 }, { name: 'U', z: 0, cRef: 70 });
  const water = lib.materials.water;
  water.species.S = { D: 1e-9, mu0: 375 };
  const c = { ...salt(420), S: 100, U: 130 }, cMax = 2000, X = 40;
  lib.materials.brine = {
    ...water,
    species: { ...water.species, U: { D: 1e-9, mu0: 0 } },
    statistics: [{ type: 'lattice', species: ['S', 'Cl-', 'U', 'Na+'], cMax }],
  };
  const def = {
    T, library: [lib],
    regions: [{ name: 'exchanger', material: 'water', length: 1e-6, acceptors: X }],
    contacts: { left: bath(c, { material: 'brine', reference: 'Cl-', V: 0 }) },
  };
  const r = compile(def).solve();
  assert.equal(r.ok, true, r.reason);

  const free = (cMax - c['Na+'] - c['Cl-'] - c.S - c.U) / cMax;
  const pair = water.species['Na+'].mu0 + water.species['Cl-'].mu0 + 2 * RT * Math.log(c['Na+'] / (1000 * free));
  near(r.mu['Cl-'][0], 0, 1e-8, 'reference μ̄ (J/mol)');
  near(r.mu['Na+'][0], pair, 1e-8, 'salt μ̄ (J/mol)');
  near(r.mu.S[0], water.species.S.mu0 + RT * Math.log(c.S / (20 * free)), 1e-9, 'neutral solute μ (J/mol)');
  // In the ideal exchanger, c₊c₋ = (c_bath/free)² and c₊ − c₋ = X.
  const anion = Math.hypot(X / 2, c['Cl-'] / free) - X / 2;
  near(r.c['Cl-'][0], anion, 2e-9, 'Donnan co-ion concentration');
  near(r.c['Na+'][0], anion + X, 2e-9, 'Donnan counter-ion concentration');
  near(r.c.S[0], c.S / free, 2e-9, 'neutral solute concentration');
  assert.throws(() => compile({ ...def, contacts: { left: bath({ ...c, S: 1030 }, { material: 'brine', reference: 'Cl-' }) } }),
    /contacts\.left\.bath\.c:.*brine.*lattice/);
});

test('the double-layer demo’s explicit offsets and a lattice bath give the same profile', async () => {
  const html = readFileSync(new URL('../demos/double-layer.html', import.meta.url), 'utf8');
  const { def, sites } = await pageTheory(html, ['def', 'sites']);
  const c = 170, raw = def(c, sites(0.83e-9), 10); // (a compact layer so large that the ions take nearly all of E)
  const { left, right } = raw.contacts;
  const heldRight = bath(salt(c), { reference: 'Cl-', V: right.species['Cl-'].offset });
  const compare = (definition) => {
    const dev = compile(definition), rest = dev.solve();
    assert.equal(rest.ok, true, rest.reason);
    const r = dev.solve({ from: rest, V: { left: 0.187 } });
    assert.equal(r.ok, true, r.reason);
    return r;
  };
  const explicit = compare(raw), withBath = compare({ ...raw, contacts: { left, right: heldRight } });
  assert.deepEqual(withBath.x, explicit.x);
  const same = (a, b, what) => {
    for (let j = 0; j < a.length; j++) near(a[j], b[j], 128 * Number.EPSILON * Math.max(1, Math.abs(b[j])), `${what} at node ${j}`);
  };
  same(withBath.phi, explicit.phi, 'φ');
  for (const name of Object.keys(salt(c))) {
    same(withBath.mu[name], explicit.mu[name], `${name} μ̄`);
    same(withBath.c[name], explicit.c[name], `${name} concentration`);
  }
});

test('unequal lattice baths reach the activity-based Nernst equilibrium across a cation-selective face', () => {
  const cL = 90, cR = 310, cMax = 1000;
  const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 });
  lib.materials.water.statistics = [{ type: 'lattice', species: ['Na+', 'Cl-'], cMax }];
  const dev = compile({
    T, library: [lib],
    regions: ['dilute', 'strong'].map((name) => ({ name, material: 'water', length: 1e-6 })),
    interfaces: { 'dilute|strong': { phi: 'uncharged', species: { 'Na+': 'equilibrium', 'Cl-': 'blocked' } } },
    contacts: { left: bath(salt(cL), { reference: 'Cl-', V: 0 }), right: bath(salt(cR), { reference: 'Cl-', I: 0 }) },
  });
  const r = dev.solve();
  assert.equal(r.ok, true, r.reason);

  const activity = (c) => c / (1 - 2 * c / cMax);
  const step = -VT * Math.log(activity(cR) / activity(cL));
  near(r.phi.at(-1) - r.phi[0], step, 2e-13, 'Donnan φ jump');
  near(r.terminals.right.V - r.terminals.left.V, 2 * step, 2e-13, 'Cl-referenced open-circuit voltage');
  for (const term of Object.values(r.terminals)) {
    near(term.current, 0, 1e-8, 'equilibrium current (A/m²)');
    for (const name of Object.keys(salt(cL))) near(term.supply[name], 0, 1e-13, `${name} equilibrium flux (mol/m²/s)`);
  }
  for (let j = 0; j < r.x.length; j++) {
    const c = r.region[j] === 0 ? cL : cR;
    near(r.mu['Na+'][j], r.mu['Na+'][0], 1e-8, 'the permeable ion’s flat μ̄ (J/mol)');
    for (const name of Object.keys(salt(c))) near(r.c[name][j], c, 1e-9, `${name} on side ${r.region[j]}`);
  }
});

test('a Debye–Hückel bath refuses a composition beyond the dilute branch', () => {
  const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 });
  lib.materials.water.statistics = [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], epsr: 78.4 }];
  const def = (c) => ({
    T, library: [lib],
    regions: [{ name: 'water', material: 'water', length: 1e-6 }],
    contacts: { left: bath(salt(c), { reference: 'Cl-' }) },
  });
  // For a 1:1 salt and a = 0, the dilute branch folds at ℓ_B κ = 4.
  const eps = 78.4 * EPS0, bjerrum = FARADAY ** 2 / (4 * Math.PI * eps * AVOGADRO * RT);
  const fold = (4 / bjerrum) ** 2 * eps * RT / (2 * FARADAY ** 2);
  assert.doesNotThrow(() => compile(def(0.9 * fold)));
  assert.throws(() => compile(def(1.1 * fold)), /contacts\.left\.bath\.c:.*Debye–Hückel.*fold/);
  // For a = ℓ_B/24 and κa = 8, Δ/(2κ) = 1 − 6·8/9² > 0 again, but the activity
  // κ² exp(−ℓ_B κ/(2(1 + κa))) is below its first maximum and has a more dilute root.
  const a = bjerrum / 24, dense = (8 / a) ** 2 * eps * RT / (2 * FARADAY ** 2);
  lib.materials.water.statistics[0].a = a;
  assert.throws(() => compile(def(dense)), /contacts\.left\.bath\.c:.*Debye–Hückel.*fold/);
});

// Near its fold Debye–Hückel has a composition only over a window of φ̂, and a 2:1 salt's neutral one sits near the window's edge (0.07 RT from it at 50 mM in water, a = 0).
// At 2.7.0 the start's bracket stepped over it and past the edge, over and over, and even two like baths had no start: "driftlet couldn't make a first guess".
test('a 2:1 salt by the limiting law between two baths solves to 100 mM, the open circuit the activities\' own', () => {
  const er = 78.3, Q = FARADAY ** 2 / (er * EPS0 * RT), lB = Q / (4 * Math.PI * AVOGADRO);
  const lnG = (c, z) => (-z * z * lB * Math.sqrt(Q * 6 * c)) / 2; // (κ² = Q·Σz²c = Q(4c + 2c))
  for (const [c1, c2] of [[50, 50], [50, 5], [100, 10], [100, 50]]) for (const epsr of [0, er]) {
    const salt = (c) => ({ 'M2+': c, 'X-': 2 * c }), D = 1e-9;
    const r = compile({ T, species: [{ name: 'M2+', z: 2, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }], materials: { w: { epsr, species: { 'M2+': { D, mu0: 0 }, 'X-': { D, mu0: 0 } }, statistics: [{ type: 'debye-huckel', species: ['M2+', 'X-'], epsr: er }] } },
      regions: [{ name: 's', material: 'w', length: 1e-5 }], contacts: { left: bath(salt(c1), { reference: 'X-', V: 0 }), right: bath(salt(c2), { reference: 'X-', I: 0 }) } }).solve();
    assert.ok(r.ok, `${c1} | ${c2} mM: ${r.reason}`);
    if (c1 === c2) { assert.ok(Math.abs(r.terminals.right.V) < 1e-9, `two like baths: ${r.terminals.right.V} V`); continue; }
    // a concentration cell with transference, read by X⁻'s electrodes: V = −(t₊/(z₊ν₊))·Δμ_salt/F, t₊ = 2/3 at equal D (4c·D over 6c·D), μ_salt/RT = ln a₊ + 2 ln a₋
    const salted = (c) => Math.log(c) + lnG(c, 2) + 2 * (Math.log(2 * c) + lnG(c, 1)), V = (VT * (2 / 3) * (salted(c2) - salted(c1))) / 2;
    assert.ok(Math.abs(Math.abs(r.terminals.right.V) / Math.abs(V) - 1) < 2e-3, `${c1} | ${c2} mM at ε ${epsr}: ${r.terminals.right.V} V, the activities' ${V}`);
  }
});
// Beside a blocking plate the start's last box counts the plate's own charge, which no composition short of the fold balances in one cell: it fell back to the plate's φ̂,
// where a solvent of ε 36 has none for a tenth of a millimolar, and the cell had no start.
test('a dilute salt by the limiting law between a bath and a plate solves in a solvent of lower permittivity, as it does with ideal ions', () => {
  for (const c of [0.1, 1, 10]) {
    const make = (statistics) => compile({ T, species: [{ name: 'M+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }], materials: { w: { epsr: 36, species: { 'M+': { D: 1e-9, mu0: 0 }, 'X-': { D: 1e-9, mu0: 0 } }, ...(statistics && { statistics }) } },
      regions: [{ name: 's', material: 'w', length: 1e-7 }], contacts: { left: bath({ 'M+': c, 'X-': c }, { reference: 'X-', V: 0 }), right: { V: 0, capacitance: { C: 0.2, zeroCharge: 0 } } } });
    const r = make([{ type: 'debye-huckel', species: ['M+', 'X-'] }]).solve(), ideal = make().solve();
    assert.ok(r.ok, `${c} mol/m³: ${r.reason}`);
    // (the ions held closer by each other's cloud: a layer of more charge at one voltage, by some tens of percent where it crowds)
    const more = r.terminals.right.charge / ideal.terminals.right.charge;
    assert.ok(more > 1 && more < 1.35, `${c} mol/m³: the plate's charge ${more} times that with ideal ions`);
  }
});
