// check(r) (src/check.js): 1.x's test/checks.test.js on 2.0, and each item broken once on a planted
// wrong answer. A plant edits the state a result holds (r.state.u, a typed array a frozen state can't
// protect) before anything reads it, so every readout and every check sees the wrong answer.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY } from '../src/index.js';
import { semiconductor, ohmic, bath, units, check, KitError, square } from '../src/kit.js';
import { ownerOf } from '../src/api.js';

const item = (report, name) => report.items.find((it) => it.name === name);
const Si = semiconductor('Si'), W = units.um(60.5), flux = 3e-3, alpha = 1e5;
// An n⁺p silicon cell under light (Beer–Lambert), graded from 1 nm at each end to hmax (1.x's).
const solar = (right, { hmin = units.nm(1), hmax = units.um(1), ratio = 1.2 } = {}) => ({
  T: 300, library: [Si],
  regions: [{ name: 'n', material: 'Si', length: units.um(0.5), donors: units.perCm3(1e19) }, { name: 'p', material: 'Si', length: units.um(60), acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic(typeof right === 'number' ? { V: right } : right) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  light: { sun: { material: 'Si', flux, alpha } },
  grid: { hmin, hmax, ratio },
});
// the rows of a result's state that hold a species' level (solved, not held), by node
const levelRows = (r, name) => {
  const { model } = ownerOf(r), L = model.layout, i = model.spec.species.findIndex((s) => s.name === name);
  const rows = [];
  for (let row = 0; row < L.n; row++) if (L.rowKind[row] === 'balance' && L.species[row] === i) rows.push(row);
  return rows;
};

test('check(): the ledger of a lit cell is J = F(G − R), term by term, and an equilibrium has none', () => {
  const r = compile(solar(0.5)).solve(), report = check(r, { refine: false });
  assert.ok(r.ok, r.reason);
  const { ledgers, worst } = item(report, 'balance').details;
  assert.ok(worst < 1e-12, `sums to ${worst}`);
  const e = ledgers.find((l) => l.species === 'e-'), term = (what) => e.terms.find((t) => t.what === what).rate;
  // Every photon absorbed makes a pair: Φ(1 − e^{−αW}) (Beer–Lambert, deposited box by box: exact on any grid).
  assert.ok(Math.abs(term("light 'sun'") / (flux * -Math.expm1(-alpha * W)) - 1) < 1e-9, `${term("light 'sun'")}`);
  // What leaves through the contacts is the current, and the rest recombined: J = F(G − R).
  const out = -term('left contact') - term('right contact');
  assert.ok(out > 0);
  assert.ok(Math.abs(FARADAY * (term("light 'sun'") + term('e- + h+ = 0') - out) / r.terminals.right.current) < 1e-9);
  // (the electrons out at the contacts carry the device's current with the holes': J = F(Σ out_h − Σ out_e))
  const h = ledgers.find((l) => l.species === 'h+'), hOut = h.terms.filter((t) => /contact/.test(t.what)).reduce((a, t) => a - t.rate, 0);
  assert.ok(Math.abs(FARADAY * (-term('right contact') - -h.terms.find((t) => t.what === 'right contact').rate) / r.terminals.right.current + 1) < 1e-9 || hOut > 0);
  assert.match(report.text, /^ok {3}balance: 2 ledgers sum to zero/m);
  assert.match(report.text, /e-: light 'sun': \+2\.99e-3 \(289 A\/m²\)/);
  assert.match(item(report, 'power').summary, /is what is dissipated/);
  assert.equal(item(report, 'power').ok, true);

  const dark = compile({ T: 300, library: [Si], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  const eq = check(dark.solve());
  assert.ok(eq.ok, eq.text);
  assert.equal(item(eq, 'balance').summary, 'nothing flows or reacts (equilibrium)');
  assert.equal(item(eq, 'power').summary, 'nothing is dissipated (equilibrium)');
  assert.ok(item(eq, 'grid').ok, 'round-off currents are not compared');
});

test('check(): the power book of a lit cell on a sub-nm grid is read, not called an equilibrium', () => {
  // On a 0.5 nm grid the degenerate emitter's one-way transport rates (c·D/h) lift the round-off
  // floor past the 146 W/m² the light brings, and the item said "nothing is dissipated (equilibrium)"
  // for a cell passing 180 A/m², its book balanced to 1e-16 (2.0/docs-kit). An equilibrium's powers
  // are round-off, their residual as large as they are; a book that closes to 1e-6 of itself isn't one.
  const r = compile(solar(0.5, { hmin: units.nm(0.5) })).solve(), power = item(check(r, { refine: false }), 'power');
  assert.ok(r.ok, r.reason);
  assert.match(power.summary, /is what is dissipated, 56\.1 W\/m²/, power.summary);
  assert.equal(power.ok, true);
});

test('check(): balance and power each fail a state that is not steady (a planted wrong answer)', () => {
  // The lit cell's electrons pushed up one thermal unit at one node of the p side: its recombination
  // there jumps, so the e⁻ ledger no longer sums.
  const r = compile(solar(0.5)).solve(), rows = levelRows(r, 'e-');
  r.state.u[rows[Math.floor(rows.length * 0.6)]] += 1;
  const bad = check(r, { refine: false });
  assert.equal(item(bad, 'balance').ok, false, item(bad, 'balance').summary);
  assert.match(item(bad, 'balance').summary, /not a steady state/);
  assert.equal(item(bad, 'power').ok, false, item(bad, 'power').summary);
  assert.equal(bad.ok, false);
  // A salt carrying a current between two baths, nothing reacting: a K⁺ level moved inside telescopes
  // out of every species ledger (what its node gains its neighbour loses), and balance can't see it.
  // The second law's book weighs each box by its level, and does.
  const salt = compile({
    T: 298.15,
    species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    regions: [{ name: 'water', material: 'water', length: 100e-6 }],
    contacts: { left: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }), right: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0.01 }) },
    grid: { hmin: 1e-6, hmax: 5e-6 },
  });
  const s = salt.solve();
  assert.ok(check(s, { refine: false }).ok);
  const k = levelRows(s, 'K+');
  const s2 = salt.solve();
  s2.state.u[k[Math.floor(k.length / 2)]] += 1e-3;
  const bad2 = check(s2, { refine: false });
  assert.equal(item(bad2, 'balance').ok, true, 'interior transport telescopes out of the species ledgers');
  assert.equal(item(bad2, 'power').ok, false, item(bad2, 'power').summary);
  assert.equal(bad2.ok, false);
});

test('check(): two reactions with one equation (radiative and SRH recombination) keep a ledger line each', () => {
  const def = solar(0.5);
  def.bulkReactions = [def.bulkReactions[0], { equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }];
  const r = compile(def).solve(), report = check(r, { refine: false });
  assert.ok(r.ok, r.reason);
  const e = item(report, 'balance').details.ledgers.find((l) => l.species === 'e-');
  const term = (what) => e.terms.find((t) => t.what === what)?.rate;
  assert.ok(Math.abs(term('e- + h+ = 0 (bulkReactions[0])') / -r.bulkReactions[0].total - 1) < 1e-12);
  assert.ok(Math.abs(term('e- + h+ = 0 (bulkReactions[1])') / -r.bulkReactions[1].total - 1) < 1e-12);
  assert.equal(term('e- + h+ = 0'), undefined);
  assert.ok(item(report, 'balance').ok, item(report, 'balance').summary);
});

test('check(): the grid check finds a coarse grid, and its change estimates the error (second order: ¾ of it)', () => {
  const r = compile(solar(0.5)).solve(), report = check(r, { order: false });
  const grid = item(report, 'grid');
  assert.equal(grid.ok, false);
  assert.equal(report.ok, false);
  // (1.x's verdict on the same device: 172 → 339 nodes, region 1's charge −1.8688e-3 → −1.8287e-3 C/m², 0.021)
  assert.match(grid.summary, /172 → 339 nodes\), the largest change is region 'p' charge, .* over 0\.01: refine the grid/);
  // Against a grid 16 times as fine, as good as exact here: the coarse grid's error, and the change.
  const exact = compile(solar(0.5, { hmin: units.nm(1) / 16, hmax: units.um(1) / 16, ratio: 1.2 ** (1 / 16) })).solve();
  assert.ok(exact.ok, exact.reason);
  const NA = units.perCm3(1e16), q = (s) => {
    let sum = 0;
    for (let g = 0; g < s.x.length; g++) {
      if (s.region[g] !== 1) continue;
      const h = (g > 0 && s.region[g - 1] === 1 ? s.x[g] - s.x[g - 1] : 0) + (s.region[g + 1] === 1 ? s.x[g + 1] - s.x[g] : 0);
      sum += (FARADAY * (-NA + s.c['h+'][g] - s.c['e-'][g]) * h) / 2;
    }
    return sum;
  };
  const d = grid.details.diffs.find((x) => x.what === "region 'p' charge"), error = d.a - q(exact), change = d.a - d.b;
  assert.ok(Math.abs(d.a / q(r) - 1) < 1e-9, `the check's region charge ${d.a} against the profile's ${q(r)}`);
  assert.ok(change / error > 0.65 && change / error < 0.85, `change ${change} against error ${error}`);
  // Finer, it passes; and a benchmark's tolerance can still ask for more.
  const finer = compile(solar(0.5, { hmin: units.nm(0.25), hmax: units.um(0.25), ratio: 1.2 ** 0.25 })).solve();
  const ok = check(finer, { order: false });
  assert.ok(ok.ok, ok.text);
  assert.equal(check(finer, { tol: 1e-4, order: false }).ok, false);
});

test('check(): a floating terminal compares its voltage (V_oc); a strictly neutral junction has no charge to compare', () => {
  const r = compile(solar({ I: 0 }, { hmin: units.nm(0.25), hmax: units.um(0.25), ratio: 1.2 ** 0.25 })).solve(), report = check(r, { order: false });
  assert.ok(r.ok, r.reason);
  assert.ok(report.ok, report.text);
  const voc = item(report, 'grid').details.diffs.find((d) => d.what === 'right voltage');
  assert.ok(voc && voc.a > 0.5 && Math.abs(voc.b - voc.a) < 1e-3, JSON.stringify(voc));
  // At open circuit each contact passes no current: the electrons it takes are the holes it takes.
  const ledgers = item(report, 'balance').details.ledgers, at = (sp, what) => ledgers.find((l) => l.species === sp).terms.find((t) => t.what === what)?.rate ?? 0;
  for (const side of ['left contact', 'right contact']) assert.ok(Math.abs(at('e-', side) - at('h+', side)) <= 1e-9 * Math.abs(at('e-', side)) + 1e-18, `${side}: e⁻ ${at('e-', side)}, h⁺ ${at('h+', side)}`);

  const junction = compile({
    T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: -261.9e3 }, 'Cl-': { D: 2.03e-9, mu0: -131.2e3 } } } },
    regions: [{ name: 'water', material: 'water', length: 100e-6 }],
    contacts: { left: bath({ 'Na+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 10, 'Cl-': 10 }, { reference: 'Cl-', I: 0 }) },
    grid: { hmin: 1e-6, hmax: 5e-6 },
  });
  const j = check(junction.solve());
  assert.ok(j.ok, j.text);
  assert.ok(item(j, 'grid').details.diffs.every((d) => !/charge/.test(d.what)));
  assert.ok(item(j, 'grid').details.diffs.some((d) => d.what === 'right voltage'));
});

// A closed salt between two blocking electrodes, a step in their voltage: K⁺ and Cl⁻ each conserved.
const capacitor = (V = 0.05) => ({
  T: 298.15,
  species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
  materials: { water: { epsr: 78.3, species: { 'K+': { D: 1.96e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } }, Pt: { conductor: { species: 'e-', conductivity: 9.4e6 } } },
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-7 }, { name: 'water', material: 'water', length: 1e-6, c0: { 'K+': 10, 'Cl-': 10 } }, { name: 'Pt2', material: 'Pt', length: 1e-7 }],
  interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 } }, 'water|Pt2': { capacitance: { C: 0.2, zeroCharge: 0 } } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V }) },
  grid: { hmin: 1e-9, hmax: 5e-8 },
});

test('check(): a transient checks what it conserved against where the call started; a failed result and warnings are reported', () => {
  const dev = compile(capacitor()), s0 = dev.solve({ V: { right: 0 } });
  assert.ok(s0.ok, s0.reason);
  const s = dev.advance({ from: s0, by: 1e-6, V: { right: 0.05 } }), report = check(s);
  assert.ok(s.ok, s.reason);
  assert.ok(report.ok, report.text);
  assert.deepEqual(report.items.map((it) => it.name), ['result', 'warnings', 'conservation', 'grid']);
  assert.match(item(report, 'conservation').summary, /conserved amounts .* kept from the call's start to /);
  // (its grid isn't checked, and it says so rather than passing it)
  assert.equal(item(report, 'grid').ok, null);
  assert.match(item(report, 'grid').summary, /not checked in a transient/);
  // A cold start's too: the definition's amounts.
  const cold = dev.advance({ by: 1e-6 });
  assert.ok(cold.ok && check(cold).ok, check(cold).text);
  // Planted: K⁺ made inside the salt (its level up at one node), and the check sees matter made.
  const bad = dev.advance({ from: s0, by: 1e-6, V: { right: 0.05 } }), k = levelRows(bad, 'K+');
  bad.state.u[k[Math.floor(k.length / 2)]] += 0.1;
  const planted = check(bad);
  assert.equal(item(planted, 'conservation').ok, false, item(planted, 'conservation').summary);
  assert.match(item(planted, 'conservation').summary, /made or lost/);

  // A failed result: nothing else is checked.
  const failed = compile(solar(0.5)).solve({ budgetMs: 0 });
  assert.equal(failed.ok, false);
  const f = check(failed);
  assert.equal(f.ok, false);
  assert.deepEqual(f.items.map((it) => it.name), ['result', 'warnings']);
  // A unit slip asks you to look; it is not a failure.
  const slip = compile(solar(0)).definition;
  slip.materials.Si.species['e-'].D = 36; // cm²/s, not m²/s
  const w = check(compile(slip).solve(), { refine: false });
  assert.equal(item(w, 'warnings').ok, null);
  assert.ok(w.ok, w.text);
  assert.match(w.text, /^\? {4}warnings: .*spreads at 36 m²\/s.*materials\.Si\.species\["e-"\]\.D: if/m);
});

test('check() solves the device again with its species listed in reverse, and fails where that differs', () => {
  // A solve made to land off when the species come reversed stands in for one that isn't steady (1.x's
  // plant): every e⁻ level of the reversed device's state up by 0.01 (1% more electrons).
  const dev = compile(solar(0.5)), first = dev.definition.species[0].name, proto = Object.getPrototypeOf(dev), solve = proto.solve;
  proto.solve = function (...args) {
    const r = solve.apply(this, args);
    if (r.ok && this.definition.species[0].name !== first) for (const row of levelRows(r, 'e-')) r.state.u[row] += 0.01;
    return r;
  };
  let order;
  try {
    order = item(check(dev.solve(), { tol: 1 }), 'order');
  } finally {
    proto.solve = solve;
  }
  assert.ok(order && order.ok === false && /different steady state/.test(order.summary), order?.summary);
  const ok = item(check(compile(solar(0.5)).solve(), { tol: 1 }), 'order');
  assert.ok(ok?.ok === true, ok?.summary);
});

test('check(): a diode passing a small current has ledgers, not equilibrium (balanced flows count however small)', () => {
  const dev = compile({ T: 300, library: [Si], regions: [{ name: 'n', material: 'Si', length: 1.5e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 3e-6, acceptors: units.perCm3(1e16) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 1e-9, hmax: 2e-8 } });
  const balance = (V) => item(check(dev.solve({ V: { right: V } }), { refine: false }), 'balance');
  assert.match(balance(0).summary, /equilibrium/);
  for (const V of [1e-6, 0.3, -1.5]) {
    const b = balance(V);
    assert.ok(b.ok && /(one ledger sums|2 ledgers sum) to zero/.test(b.summary), `${V} V: ${b.summary}`);
  }
});

test('check(): a grid given hLeft and hRight is checked on one with them halved', () => {
  const dev = compile({ T: 300, library: [Si], regions: [{ name: 'Si', material: 'Si', length: 1e-6, donors: units.perCm3(1e16) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0.1 }) }, grid: { hLeft: 1e-9, hRight: 4e-9, hmax: 50e-9 } });
  const s = dev.solve(), x = dev.x;
  assert.ok(Math.abs((x[1] - x[0]) / 1e-9 - 1) < 0.02 && Math.abs((x.at(-1) - x.at(-2)) / 4e-9 - 1) < 0.02);
  const grid = item(check(s, { order: false }), 'grid');
  assert.equal(grid.ok, true, grid.summary);
  assert.ok(Math.abs(grid.details.grids.Si.hLeft - 0.5e-9) < 1e-18 && Math.abs(grid.details.grids.Si.hRight - 2e-9) < 1e-18);
});

// Fable round 5's review of 1.x's checks: the grid check compared the right contact's current alone,
// so a neutral reactant's flux 20× off (a reaction layer thinner than the cells) passed.
test('the grid check compares what each species brings in', () => {
  const species = [{ name: 'A', z: 0, cRef: 1000 }, { name: 'B', z: 0, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }];
  const d = compile({ T: 298.15, species,
    materials: { w: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 }, B: { D: 1e-9, mu0: -20e3 }, 'K+': { D: 2e-9, mu0: -283e3 }, 'Cl-': { D: 2e-9, mu0: -131e3 } } } },
    regions: [{ name: 'w', material: 'w', length: 100e-6, c0: { A: 1e-6, B: 1e-6, 'K+': 10, 'Cl-': 10 } }],
    contacts: { right: bath({ A: 1, B: 1e-6, 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }) },
    bulkReactions: [{ equation: 'A = B', kf: { w: 1e4 } }], grid: { hmax: 20e-6 } });
  const s = d.solve();
  assert.ok(s.ok, s.reason);
  const grid = item(check(s, { order: false }), 'grid');
  // (the reaction's total halves on refinement, and so does what the bath feeds of A: either is named)
  assert.equal(grid.ok, false, grid.summary);
  const fed = grid.details.diffs.find((x) => x.what === 'A: right contact');
  assert.ok(fed && fed.rel > 0.1, JSON.stringify(fed));
});

// Past the continuum's limiting current a grid can hold a steady state the continuum doesn't: stefan.test.js's
// Li⁺ X⁻ cell (t⁰₊ 0.3 in a solvent, Maxwell–Stefan) on 20 cells at 1.19 of its limit (i_lim 1308.105 A/m², that
// file's closed form) converges, its end box at 1.4e-55 of the bulk, 6.56 V across 100 µm, warned by grid.depleted. The
// grid item was unjudged ("?") and check(r).ok true: the carry onto 40 cells stalled at that depleted end,
// and the cell's closed salt read as a history a cold solve wouldn't hold, though it is the definition's.
// Solved cold, 40 cells reach no state past 92.15% of the drive (1.097 of the limit), X⁻ or Li⁺ run toward
// zero: a change of 7.8% in the drive itself (review-dec3c F7). Within a looser tol it isn't judged; under the
// limit the grids compare as ever.
test('check(): a state past the continuum\'s limiting current fails the grid item where the finer grid\'s ramp stops short of its drive', () => {
  const T = 298.15, cS = 10000, c0 = 1000, L = 1e-4, ilim = 1308.1047883743233;
  const li = { terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
  const dev = compile({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: 1 / cS } }, D: { 'Li+|S': 3e-10, 'X-|S': 7e-10, 'Li+|X-': 1e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': c0, 'X-': c0 } }], contacts: { left: { V: 0, ...li }, right: { I: 0, ...li } }, grid: { hmin: L / 20, hmax: L / 20 } });
  const r = dev.solve({ I: { right: 1.19 * ilim } });
  assert.ok(r.ok, r.reason);
  assert.deepEqual(r.warnings.map((w) => w.code), ['grid.depleted']);
  assert.ok(Math.abs(r.warnings[0].error - 0.19) < 0.01, r.warnings[0].message);
  const report = check(r, { order: false }), grid = item(report, 'grid');
  assert.equal(grid.ok, false, grid.summary);
  assert.equal(report.ok, false);
  assert.match(grid.summary, /^on a grid twice as fine the drive ramp reached no state past 92\.\d+% of this drive, Newton running (Li\+|X-) at node 0 toward zero concentration: the drive changes by 0\.07\d between the grids, over 0\.01\. This state is likely the grid's own/);
  const loose = item(check(r, { order: false, tol: 0.1 }), 'grid');
  assert.equal(loose.ok, null, loose.summary);
  assert.match(loose.summary, /stalled at 92\.\d+% of this drive, within 0\.1 of it/);
  // (under the limit the carry holds, and the grids compare: 20 cells against 40 at half of it)
  const under = item(check(dev.solve({ I: { right: 0.5 * ilim } }), { order: false }), 'grid');
  assert.match(under.summary, /^on a grid twice as fine \(21 → 41 nodes\), the largest change is/);
  // (a state holding other amounts than the definition's, here X⁻'s held 1% off, planted: a cold solve
  // wouldn't hold them, so it isn't tried, and the grid goes unjudged, saying so)
  r.state.targets[0] *= 1.01;
  const held = item(check(r, { order: false }), 'grid');
  assert.equal(held.ok, null, held.summary);
  assert.match(held.summary, /^couldn't solve from this state on a grid twice as fine .*from cold it would hold the definition's amounts, not this state's/);
});

test('check() refuses what is not a result a device returned, naming the fix', () => {
  const dev = compile(solar(0.5)), r = dev.solve();
  assert.throws(() => check(dev, r), (e) => e instanceof KitError && /check takes a result in 2\.0: check\(r\)/.test(e.message));
  assert.throws(() => check(dev), (e) => e instanceof KitError && /check takes a result in 2\.0/.test(e.message));
  assert.throws(() => check({ ...r }), (e) => e instanceof KitError && /copy/.test(e.message));
  assert.throws(() => check(r, { refien: false }), (e) => e instanceof KitError && /"refien" is not an option/.test(e.message));
  const z = dev.impedance({ from: r, f: [1] });
  assert.throws(() => check(z), (e) => e instanceof KitError && /reads the state it was given/.test(e.message));
  // A carried state is a start, not a solution.
  const c = dev.regrid({ hmin: 2e-9 }).carry(r);
  assert.ok(c.ok, c.reason);
  const rc = check(c);
  assert.equal(rc.ok, false);
  assert.match(item(rc, 'result').summary, /a carried state is a start, not a solution/);
});

// Neon's fourth review of 1.x (flag 2.1): a metal's conductance is no floor under a current it only
// passes on. A 1 µm sphere of Pt facing a 1 cm Pt counter electrode across 1 cm of electrolyte: the
// counter's conductance set a floor of 304 nA under the electrode's 1.96 nA, and its current, 9.2% off
// on refinement, passed. With the electrolyte's floor the change reads as itself.
const ume = (V = 0.3) => ({
  T: 298.15, geometry: { type: 'spherical', r0: 0.9e-6 },
  species: [{ name: 'e-', z: -1 }, { name: 'A', z: 0, cRef: 1000 }, { name: 'Red', z: 0, cRef: 1000 }, { name: 'Ox', z: 1, cRef: 1000 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
  materials: {
    Pt: { conductor: { species: 'e-', conductivity: 9.4e6 } },
    aq: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 }, Red: { D: 1e-9, mu0: 0 }, Ox: { D: 1e-9, mu0: 0 }, 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } },
  },
  regions: [{ name: 'we', material: 'Pt', length: 0.1e-6 }, { name: 'el', material: 'aq', length: 1e-2 - 1e-6, c0: { A: 1, Red: 1, Ox: 1, 'Na+': 100, 'Cl-': 101 } }, { name: 'ce', material: 'Pt', length: 1e-7 }],
  bulkReactions: [{ equation: 'A = Red', kf: { aq: 1e3 } }],
  interfaces: {
    'we|el': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Red = Ox + e-', k0: 1e-1, alpha: 0.5 }] },
    'el|ce': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Red = Ox + e-', k0: 1e-1, alpha: 0.5 }] },
  },
  contacts: { left: ohmic({ carriers: ['e-'], V }), right: ohmic({ carriers: ['e-'], V: 0 }) },
  grid: { hmin: 2e-6, hmax: 2e-3, minCells: 10 },
});

test('grid check: a metal’s conductance sets no floor under a current it only passes on; at equilibrium nothing is compared', () => {
  const r = compile(ume()).solve(), report = check(r);
  assert.ok(r.ok, r.reason);
  const diffs = item(report, 'grid').details.diffs, I = diffs.find((d) => d.what === 'left current');
  // (1.x's current on this device was 1.959e-9 A, with no diffuse layer; 2.0 gives a strictly neutral
  // electrolyte's countercharge one, and its Frumkin factor makes it 1.794e-9 A)
  assert.ok(Math.abs(Math.abs(I.a) / 1.794e-9 - 1) < 2e-3, `the electrode's current, ${I.a} A`);
  const change = Math.abs(I.b - I.a) / Math.max(Math.abs(I.a), Math.abs(I.b));
  assert.ok(change > 0.05, `the current moved by ${change} on refinement`);
  assert.ok(Math.abs(I.rel - change) <= 1e-12, `current read at ${I.rel}, against a change of ${change}`);
  const face = diffs.find((d) => /Red = Ox \+ e- at face 'we\|el'/.test(d.what));
  assert.ok(face && face.rel > 0.05, `the face's rate read at ${face?.rel}`);
  assert.equal(item(report, 'grid').ok, false, item(report, 'grid').summary);
  assert.equal(item(report, 'order').ok, true, item(report, 'order').summary);
  const eq = check(compile(ume(0)).solve());
  assert.notEqual(item(eq, 'grid').ok, false, item(eq, 'grid').summary);
  assert.ok(eq.ok, eq.text);
});

test('grid check: a device of metals alone passes on its own floor', () => {
  const r = compile({
    T: 298.15, species: [{ name: 'e-', z: -1 }],
    // (one metal: a face between two conductors is planned in 2.0, not built)
    materials: { Pt: { conductor: { species: 'e-', conductivity: 9.4e6 } } },
    regions: [{ name: 'a', material: 'Pt', length: 2e-3 }],
    // (held at a current: between two held voltages 2.0 has nothing to solve, and says so)
    contacts: { left: ohmic({ carriers: ['e-'], I: 1e3 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
  }).solve();
  assert.ok(r.ok, r.reason);
  const R = 2e-3 / 9.4e6;
  assert.ok(Math.abs(r.terminals.left.V - 1e3 * R) <= 1e-9 * 1e3 * R, `${r.terminals.left.V} V against I·R = ${1e3 * R}`);
  const report = check(r);
  assert.ok(report.ok, report.text);
});

// Astra's fifth pass of 1.x (A21): a term that isn't a number fails the balance, instead of vanishing.
test('check(): a NaN in the state fails balance and power, naming it', () => {
  const r = compile(solar(0.5)).solve(), rows = levelRows(r, 'h+');
  r.state.u[rows[5]] = NaN;
  const report = check(r, { refine: false });
  assert.equal(item(report, 'balance').ok, false);
  assert.match(item(report, 'balance').summary, /^not a number: .*h\+'s .* reads NaN/);
  assert.equal(item(report, 'power').ok, false);
  assert.equal(report.ok, false);
});

// The sweep of check over the suite's own results found it: a terminal held at a current, or behind R,
// is its own drive's variant of the device (its V an unknown of its own layout); its state read on the
// voltage-held layout read every ledger "not a steady state".
test('check(): a state held at a current or behind a resistance is read on its own drive', () => {
  const dev = compile({ T: 300, library: [Si], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 2e-9, hmax: 40e-9 } });
  const on = dev.solve({ V: { right: 0.4 } }), I = on.terminals.right.current;
  for (const r of [dev.solve({ from: on, I: { right: I } }), dev.solve({ from: on, V: { right: 0.4 + 1e-5 * I }, R: { right: 1e-5 } })]) {
    assert.ok(r.ok, r.reason);
    const report = check(r);
    assert.ok(report.ok, report.text);
    // V·I at the terminal is what is dissipated
    assert.ok(Math.abs(item(report, 'power').details.dissipation / (0.4 * I) - 1) < 1e-6, item(report, 'power').summary);
  }
});

// A current drive moves the conserved amounts it reaches by ∫I dt/F: the capacitor's right plate,
// driven by a square wave over whole periods, ends with what it started with; read against the charge
// that went through, not the plate's own (~0 at rest), round-off isn't "charge made or lost".
test('check(): a transient at a held current keeps its amounts less what the current brought in, a waveform integrated by its knots', () => {
  const dev = compile(capacitor()), s0 = dev.solve({ V: { right: 0 } });
  const steady = dev.advance({ from: s0, by: 1e-6, I: { right: 0.1 } }), wave = dev.advance({ from: s0, by: 10e-6, I: { right: square({ high: 0.2, low: -0.2, period: 1e-6 }) } });
  for (const r of [steady, wave]) {
    assert.ok(r.ok, r.reason);
    const c = item(check(r), 'conservation');
    assert.equal(c.ok, true, c.summary);
    assert.match(c.summary, /less what its current brought in/);
  }
  // Planted: electrons made in the right plate (its level up), which the current didn't bring.
  const bad = dev.advance({ from: s0, by: 1e-6, I: { right: 0.1 } }), e = levelRows(bad, 'e-');
  bad.state.u[e.at(-1)] += 1e-3;
  const c = item(check(bad), 'conservation');
  assert.equal(c.ok, false, c.summary);
});

test("the grid item refines an insertion host's grid (a wire has none): a steady Li flux through a host on a grid twice as fine", async () => {
  // (the host was skipped with the wires: '58 → 58 nodes … ok' on the battery template, a grid compared
  // with itself, the fable-landing F8). Li in through a port at x = 0, out at the right contact, which
  // holds it at x = 0.1: a steady flux down the host
  const { batteryParticle, T } = await import('./host-fixtures.js');
  const { GAS_CONSTANT } = await import('../src/constants.js');
  const { def } = batteryParticle();
  const dev = compile({
    ...def, geometry: undefined, grid: { hmin: 5e-8, hmax: 5e-7 },
    contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium', Li: { type: 'equilibrium', mu: -4 * FARADAY + GAS_CONSTANT * T * Math.log(0.1 / 0.9) } }, V: 0 } },
    ports: { electrolyte: { ...def.ports.electrolyte, window: [0, 10e-9] } },
  });
  const r = dev.solve({ V: { electrolyte: -3.95 } });
  assert.ok(r.ok, r.reason);
  assert.ok(r.c.Li[0] > 8 * r.c.Li.at(-1), `a flux down the host: Li ${r.c.Li[0]} → ${r.c.Li.at(-1)} mol/m³`);
  const grid = check(r).items.find((i) => i.name === 'grid');
  assert.equal(grid.ok, true, grid.summary);
  const [coarse, fine] = grid.details.nodes;
  assert.ok(fine >= 2 * coarse - 3, `the host refined: ${coarse} → ${fine} nodes (${grid.summary})`);
});

// A ledger's terms sum, exactly, to its solved balance rows' residuals, and the solve accepts each row
// within its own floor (row-floor.js), so a ledger within its rows' summed floors is steady to the solve's
// own test. Where that floor is above the ledger's own terms, the check can't tell the flow from none:
// unjudged (null), said. echem 13 behind 2e7 Ω·m² (stress's 3a, 1e3 times its chord) passes 1.15e-10 A/m²,
// right to 1.7e-10 against the cell held at its V (the second route, here to 1e-8); its counter's e⁻
// ledger closed to 1.1e-4 of 1.2e-15 mol/(m²·s) after a cold Newton stop, where that metal's rows' floors
// sum to 5.1e-7, and balance called it "not a steady state". (A planted wrong answer still fails: the lit
// cell's above, whose floor this would have to exceed. Plants on this strictly neutral cell, Fe³⁺'s levels
// or φ moved, stay under 1e-10 of what its channels carry one way, which balance calls round-off, as before.)
test('check(): a ledger below the solve\'s own tolerance on its rows is unjudged, not failed (echem 13 behind 2e7 Ω·m²)', async () => {
  const { families, rng, hash } = await import('../bench/families.js');
  const { def, plan } = families.echem(rng(hash('echem') + 13)), dev = compile(def), side = plan.side;
  const rest = dev.solve({ V: { [side]: 0 } }), cold = dev.solve({ V: { [side]: plan.V } });
  assert.ok(rest.ok && cold.ok);
  const R = (1e3 * Math.abs(plan.V)) / Math.abs(cold.terminals[side].current - rest.terminals[side].current);
  const r = dev.solve({ V: { [side]: plan.V }, R: { [side]: R } });
  assert.ok(r.ok, r.reason);
  const I = r.terminals[side].current, held = dev.solve({ V: { [side]: r.terminals[side].V } });
  assert.ok(Math.abs(held.terminals[side].current - I) <= 1e-8 * Math.abs(I), `${I} A/m² behind R, ${held.terminals[side].current} held at its V`);
  const b = item(check(r, { refine: false }), 'balance');
  assert.equal(b.ok, null, b.summary);
  assert.match(b.summary, /^e- in counter's ledger closes only to [0-9.e-]+ of its terms, [0-9.e-]+ mol\/\(m²·s\) \([0-9.e-]+ A\/m²\), which are below the solve's own tolerance on its rows, [0-9.e-]+: a flow too small for this check to judge/);
  const counter = b.details.ledgers.find((l) => l.title === 'e- in counter');
  assert.ok(counter.floor > Math.max(...counter.terms.map((t) => Math.abs(t.rate))), 'its floor above its terms');
});

// Within a floor below its terms, a ledger past 1e-6 of them is ok, the floor said: what the solve itself
// would accept. react 38 held at its bias, K⁺ in r1 (7.4e-9 mol/(m²·s); its rows' floors 4.0e-13): one
// node's K⁺ level planted 1e-5 RT up moves its reaction there, and the ledger by 3.4e-6 of its terms, 0.064
// of its floor (failed by the relative bar before); planted 1e-3 RT, 6.3 times its floor, it fails. (So the
// floor lets through a level off by up to ~1.6e-4 RT at one reacting node here, the edge between the two.)
test('check(): a ledger past 1e-6 of its terms but within its rows\' floor is ok, the floor said; past the floor it fails (react 38, a planted K⁺ level)', async () => {
  const { families, rng, hash } = await import('../bench/families.js');
  const { def, plan } = families.react(rng(hash('react') + 38)), dev = compile(def), side = plan.side;
  const planted = (d) => {
    const r = dev.solve({ V: { [side]: plan.V } });
    assert.ok(r.ok, r.reason);
    const rows = levelRows(r, 'K+');
    r.state.u[rows[Math.floor(rows.length / 2)]] += d;
    return item(check(r, { refine: false }), 'balance');
  };
  const within = planted(1e-5);
  assert.equal(within.ok, true, within.summary);
  assert.match(within.summary, /^3 ledgers sum to zero \(to 3e-6, K\+ in r1's 2\.5e-14 mol\/\(m²·s\) within the solve's own tolerance on its rows, 4\.0e-13\)/);
  const past = planted(1e-3);
  assert.equal(past.ok, false, past.summary);
  assert.match(past.summary, /only to 3\.4e-4: not a steady state/);
});
