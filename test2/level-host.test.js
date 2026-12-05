// kit level() inside an insertion host: 'Li+ + e- = Li' there gave NaN at every node, unsaid (the
// insertion port, demo-f4, 5 Dec 2026), since Li⁺ is no species of the host (Li⁰ is). level() is an
// electron's level, −μ̄_e/F where the couple is in equilibrium with the local composition, and with no
// Li⁺ anywhere it has none to make: so it refuses, naming Li⁺, and writes out what was likely meant,
// Li⁺'s own level in equilibrium with the host's lithium and electrons, V_Li⁺ = (μ_Li − μ̄_e⁻)/F, with
// the code that reads it. The check: that code, run on the result, against the page's own hand formula.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { half, level, AgAgCl } from '../src2/kit.js';
import { levelOf } from '../src2/level.js';

// demos/insertion.html's host at Ω = 0 (its definition, verbatim but for Ω)
const T = 298.15, RT = GAS_CONSTANT * T, cMax = 20000, L = 2e-6, mu0 = -293.3e3, x0 = 0.03, Om = 0, skin = 5e-9;
const E = (x) => -(mu0 + RT * Math.log(x / (1 - x)) - 2 * Om * x) / FARADAY;
const host = () => compile({
  T,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-15, mu0, cMax, g: (-2 * Om) / RT } } } },
  regions: [{ name: 'host', material: 'host', length: L, c0: { Li: x0 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: E(x0) } },
  ports: { electrolyte: { region: 'host', window: [0, skin], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } },
  grid: { hmin: 5e-9, hmax: 40e-9, ratio: 1.1 },
});

test('level() of Li⁺ + e⁻ = Li inside an insertion host refuses, naming Li⁺ and V_Li⁺ = (μ_Li − μ̄_e⁻)/F, whose code reads the page\'s hand formula exactly', () => {
  const dev = host(), rest = dev.solve(), run = dev.advance({ from: rest, I: { right: -0.5 }, by: 200 });
  for (const r of [rest, run]) {
    assert.ok(r.ok, r.reason);
    let message = '';
    assert.throws(() => level(r, half('Li+ + e- = Li')), (e) => { assert.equal(e.name, 'KitError'); message = e.message; return true; });
    assert.match(message, /^level: 'Li\+' is at no node of this result, so the electron level of "Li\+ \+ e- = Li" .* is NaN everywhere\. Li\+'s own level .* is V_Li\+ = \(μ_Li − μ̄_e-\)\/F: /);
    const code = /: (r\.x\.map\(.*\))$/.exec(message)[1];
    const read = new Function('r', 'FARADAY', `return ${code};`)(r, FARADAY);
    const hand = r.mu.Li.map((mu, k) => (mu - r.mu['e-'][k]) / FARADAY); // the page's liLevel
    assert.deepEqual(read, hand);
    assert.ok(hand.every(Number.isFinite), 'finite at every node of the host');
    // (Li⁺'s level near the surface sits near the electrolyte's, 0 V vs Li, its exchange fast)
    assert.ok(Math.abs(hand[0] - r.terminals.electrolyte.V) < 0.05, `V_Li⁺ at the surface ${hand[0]} V against the electrolyte's ${r.terminals.electrolyte.V} V`);
  }
});

test('the refusal\'s formula is the couple\'s own balance: two electrons, a fixed participant, and a neutral left out (levelOf on a copy of a result)', () => {
  const F = FARADAY;
  // 'Mg2+ + 2 e- = Mg' with Mg2+ nowhere: V_Mg2+ = (μ_Mg − 2 μ̄_e)/(2F)
  const r = { x: [0, 1], mu: { Mg: [-1000, -2000], 'e-': [3e4, 3.1e4], 'Mg2+': [NaN, NaN] }, V: { 'e-': [-3e4 / F, -3.1e4 / F], 'Mg2+': [NaN, NaN] }, Vstd: { 'e-': [0, 0], 'Mg2+': [NaN, NaN] } };
  const z = { Mg: 0, 'e-': -1, 'Mg2+': 2 };
  let m = '';
  assert.throws(() => levelOf(r, half('Mg2+ + 2 e- = Mg'), false, (n) => z[n]), (e) => { m = e.message; return true; });
  assert.match(m, /V_Mg2\+ = \(0\.5 μ_Mg − μ̄_e-\)\/F/);
  const read = new Function('r', 'FARADAY', `return ${/: (r\.x\.map\(.*\))$/.exec(m)[1]};`)(r, F);
  // the second route: μ̄_Mg2+ + 2 μ̄_e = μ_Mg, so V_Mg2+ = μ̄_Mg2+/(2F)
  r.mu.Mg.forEach((mu, k) => assert.ok(Math.abs(read[k] - (mu - 2 * r.mu['e-'][k]) / (2 * F)) <= 1e-15 * Math.abs(read[k])));
  // a fixed solid: 'AgCl + e- = Ag + Cl-' with Cl- nowhere: μ̄_Cl- = μ_AgCl + μ̄_e − μ_Ag, so
  // V_Cl- = −μ̄_Cl-/F = (−μ̄_e + 109800 J/mol)/F, Cl⁻ 1.138 V above the electrons (AgAgCl's 1.13788)
  const s = { x: [0], mu: { 'e-': [1e4], 'Cl-': [NaN] }, V: { 'e-': [-1e4 / F], 'Cl-': [NaN] }, Vstd: { 'e-': [0], 'Cl-': [NaN] } };
  assert.throws(() => levelOf(s, half('AgCl + e- = Ag + Cl-', { AgCl: -109.8e3, Ag: 0 }), false, (n) => ({ 'e-': -1, 'Cl-': -1 })[n]), /V_Cl- = \(−μ̄_e- \+ 109800 J\/mol\)\/F: r\.x\.map\(\(_, k\) => \(-r\.mu\['e-'\]\[k\] \+ 109800\) \/ FARADAY\)/);
});

test('a couple whose species meet at some node reads NaN only where one is absent; species that never meet are refused', () => {
  // the host's electrons with a kit electrode's ion absent: refused by name, as it was
  const r = host().solve();
  assert.throws(() => level(r, AgAgCl), /exchanges 'Cl-', which isn't a species of this device/);
  const ok = { x: [0, 1], mu: { 'Fe3+': [1e3, NaN], 'Fe2+': [0, NaN], 'e-': [0, 0] }, V: { 'Fe3+': [1e3 / (3 * FARADAY), NaN], 'Fe2+': [1e-30, NaN], 'e-': [0, 0] }, Vstd: {} };
  const v = levelOf(ok, half('Fe3+ + e- = Fe2+'), false, (n) => ({ 'Fe3+': 3, 'Fe2+': 2, 'e-': -1 })[n]);
  assert.ok(Number.isFinite(v[0]) && Number.isNaN(v[1]), `${v}`);
  // each somewhere but never together: NaN everywhere, said
  const apart = { ...ok, mu: { 'Fe3+': [1e3, NaN], 'Fe2+': [NaN, 0], 'e-': [0, 0] } };
  assert.throws(() => levelOf(apart, half('Fe3+ + e- = Fe2+'), false, (n) => ({ 'Fe3+': 3, 'Fe2+': 2, 'e-': -1 })[n]), /no node of this result holds every participant of "Fe3\+ \+ e- = Fe2\+" together \('Fe3\+', 'Fe2\+', each somewhere\)/);
});
