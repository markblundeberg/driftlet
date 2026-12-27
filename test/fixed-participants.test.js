// Fixed participants (1.x's `fixed`, #44): a reaction's participant that isn't a species of the
// device (a solid, the solvent, a gas at a set pressure, ATP) at a fixed activity, given by its μ in
// J/mol. It takes no part in the rate's prefactor (activity 1), and its share of the affinity,
// −Σν·μ/RT, is a constant: a chemostat. In bulk reactions (mass action), at a conductor's face and at
// a port (Butler–Volmer). Its validations, each against a closed form or against 1.x's own test:
// water's ion product and its relaxation from a reservoir of H₂O (test/reactions.test.js), two
// electrodes with solid couples at equilibrium (test/steady.test.js), iron in acid at the
// Wagner–Traud mixed potential (test/ports.test.js), and H₂ evolution into a gas at a set pressure
// through an adsorbed intermediate (test/port-surface.test.js's closed forms, with H₂ fixed in place
// of dissolved). The second law's ledger books what the reservoir brings in.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { solution } from '../src/readout.js';
import { advance } from '../src/advance.js';
import * as P from '../src/probe.js';
import { FARADAY as F } from '../src/constants.js';
import { compile as compile2 } from '../src/index.js';
import { aqueous, metal, ohmic, bath, AgAgCl } from '../src/kit.js';
import { herBare, tafelTheta, TAFEL, RT, VT } from './port-rest-fixtures.js';
import { muH2O, Kw, waterBox, silver, complexed, IRON, iron, herFixed, sink, sinkProfile } from './fixed-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const solved = (def, controls) => { const m = compile(def), s = solve(m, null, controls); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const clean = (m, what) => {
  assert.deepEqual(P.secondLaw(m, { samples: 16 }), [], `${what}: second law`);
  assert.deepEqual(P.derivatives(m, { samples: 4 }), [], `${what}: derivatives`);
  assert.deepEqual(P.electricalGauge(m, { samples: 4 }), [], `${what}: electrical gauge`);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], `${what}: ${kind}`);
};

test('water: H₂O a fixed participant, c(H⁺)·c(OH⁻) = K_w at equilibrium, the H⁺ − OH⁻ moiety conserved, written either way', () => {
  const c0 = { 'H+': 1e-2, 'OH-': 1e-3, 'Na+': 10, 'Cl-': 10.009 };
  // (closed: H⁺ − OH⁻ is what neither spelling changes, 9e-3 mol/m³, so c_H = (d + √(d² + 4K_w))/2)
  const d = c0['H+'] - c0['OH-'], cH = (d + Math.sqrt(d * d + 4 * Kw)) / 2;
  for (const reaction of [
    { nu: { 'H+': -1, 'OH-': -1, H2O: 1 }, fixed: { H2O: muH2O }, kf: { water: 1.4e8 } },
    { equation: 'H2O = H+ + OH-', fixed: { H2O: muH2O }, kf: { water: 1.4e-2 } }, // (from the reservoir: nothing of the device's consumed)
  ]) {
    const { m, sol } = solved(waterBox(c0, reaction));
    const g = sol.x.length >> 1;
    near(sol.c['H+'][g] * sol.c['OH-'][g], Kw, 1e-9, `${reaction.equation ?? 'nu'}: the ion product`);
    near(sol.c['H+'][g], cH, 1e-9, `${reaction.equation ?? 'nu'}: c(H⁺)`);
    for (const name of ['Na+', 'Cl-']) near(sol.c[name][g], c0[name], 1e-12, `${name}, a spectator`);
    clean(m, reaction.equation ?? 'nu');
  }
});

test('water from a reservoir in time: dc/dt = k_f·(1 − c²/K_w) from c₀, c = √K_w·tanh(k_f·t/√K_w + atanh(c₀/√K_w))', () => {
  // (H⁺ and OH⁻ made in pairs from equal starts, uniform: neutral throughout, nothing moves)
  const s = Math.sqrt(Kw), kf = 1e-4, c0 = 0.2 * s, tau = s / kf; // (τ = 1 s)
  const m = compile(waterBox({ 'H+': c0, 'OH-': c0, 'Na+': 10, 'Cl-': 10 }, { equation: 'H2O = H+ + OH-', fixed: { H2O: muH2O }, kf: { water: kf } }));
  let state = null;
  for (const t of [0.25, 1, 3]) {
    const a = advance(m, state, {}, { t1: t * tau, rtol: 1e-7 });
    assert.ok(a.ok, a.reason);
    state = a.state;
    const sol = solution(m, state), want = s * Math.tanh(t + Math.atanh(c0 / s));
    for (const name of ['H+', 'OH-']) near(sol.c[name][7], want, 2e-6, `t = ${t} τ: c(${name})`);
  }
});

test('a sink into a solid: X diffusing in from a contact and turning into Y(s) at μ_Y, c = c_eq + (c_L − c_eq)·cosh((L − x)/λ)/cosh(L/λ), second order in the grid', () => {
  const err = [4e-7, 2e-7].map((h) => {
    const { m, sol } = solved(sink({ h }));
    if (h === 2e-7) clean(m, 'sink');
    return sol.x.reduce((e, x, j) => Math.max(e, Math.abs(sol.c.X[j] / sinkProfile(x) - 1)), 0);
  });
  assert.ok(err[1] < 2e-5 && Math.abs(err[0] / err[1] - 4) < 0.2, `errors ${err}`);
});

test('two electrodes with solid couples at equilibrium: the voltages follow from the solids alone, in any listing (1.x\'s steady test)', () => {
  const VL = (22363 - 25802) / F;
  for (const order of ['as written', 'species reversed', 'reactions reversed']) {
    const { m, sol } = solved(silver(order));
    near(sol.terminals.left.V, VL, 1e-9, `silver, ${order}: V_L`);
    if (order === 'as written') clean(m, 'silver');
  }
  const VR = -0.11393122468143702 + (2 * -14333 + 27421) / (3 * F);
  for (const order of ['as written', 'species reversed']) {
    const { sol } = solved(complexed(order));
    near(sol.terminals.right.V, VR, 1e-9, `complexed, ${order}: V_R`);
  }
});

test('iron in acid corrodes at the Wagner–Traud mixed potential, between its two couples\' levels; driven anodically it sits higher (1.x\'s port test)', () => {
  const { m, sol } = solved(iron(0));
  const g = 0, vFe = (sol.mu['Fe2+'][g] - IRON.muFe) / (2 * F) / VT, vH = (sol.mu['H+'][g] - IRON.muH2 / 2) / F / VT; // (each level less its solid's or gas's μ)
  const K1 = IRON.k1 * Math.sqrt(sol.c['Fe2+'][g] / 1000), K2 = IRON.k2 * (sol.c['H+'][g] / 1000);
  const V = (VT / 2) * Math.log((K1 * Math.exp(vFe) + K2 * Math.exp(vH)) / (K1 * Math.exp(-vFe) + K2 * Math.exp(-vH)));
  const Vp = sol.terminals.iron.V;
  assert.ok(Math.abs(Vp - V) < 1e-6, `${Vp} vs ${V} V`);
  assert.ok(vFe * VT < Vp && Vp < vH * VT, `between the couples: ${vFe * VT} < ${Vp} < ${vH * VT}`);
  // iron dissolving (Fe²⁺ made: the first reaction backward) as hydrogen comes off (the second forward)
  const fe = sol.mu['Fe2+'], cFe = sol.c['Fe2+'];
  assert.ok(cFe.at(-1) > IRON.c['Fe2+'] && fe.at(-1) > fe[0], 'Fe²⁺ made in the film, diffusing out to the bath');
  clean(m, 'iron at I = 0');
  // a fixed μ is on the species' own scale, so moving the references leaves the device as it was only
  // where each reaction's species keep their sum (λ_Fe + 2λ_e = 0, 2λ_H + 2λ_e = 0; Cl⁻ free), the solid's
  // and the gas's μ unmoved; a shift of e⁻ alone moves both couples against their fixed partners
  assert.deepEqual(P.chemicalGauge(iron(0), [2, 1, 0.7, -1]), [], 'a shift the reactions keep');
  assert.ok(P.chemicalGauge(iron(0), [0, 0, 0, -1]).length > 0, 'a shift of e⁻ alone shows');
  const driven = solved(iron(0.05)).sol;
  assert.ok(driven.terminals.iron.V > Vp + 0.01, `driven anodically: ${driven.terminals.iron.V} vs ${Vp}`);
  near(driven.terminals.iron.current, 0.05, 1e-9, 'its current');
});

test('H₂ evolution into a gas at a set pressure (H₂ fixed): each node\'s coverage the Volmer–Heyrovsky steady state, and by Volmer–Tafel', () => {
  for (const muH2 of [RT * Math.log(1e-6), 0]) {
    for (const mu0 of [-3e4, -7e4]) for (const V of [0.2, 0, -0.3]) {
      const { m, sol } = solved(herFixed({ V, mu0, muH2 }));
      const p = sol.ports[0];
      let rate = 0;
      p.x.forEach((x, j) => {
        const ref = herBare(Math.exp(sol.mu['H+'][j] / RT - sol.phi[j] / VT), Math.exp(muH2 / RT), sol.phi[j] / VT, V / VT, mu0);
        assert.ok(Math.abs(p.bare[j] / ref.bare - 1) < 1e-11 && Math.abs(p.theta.Hads[j] / ref.theta - 1) < 1e-11, `μ_H₂ ${muH2}, μ° ${mu0}, V ${V}, node ${j}: θ₀ ${p.bare[j]} vs ${ref.bare}`);
        rate += ref.rate;
      });
      // (below the couple's level, hydrogen comes off: electrons from the metal into the film: a current out of the device at the port, negative)
      if (V === -0.3) assert.ok(sol.terminals.electrode.current < 0 && rate > 0, `V ${V}: ${sol.terminals.electrode.current} A/m², ${rate}`);
      if (mu0 === -3e4 && V === 0) clean(m, `HER, μ_H₂ ${muH2}`);
    }
  }
  // Volmer–Tafel, 2 H_ads = H₂(g): r₃ = k₃(θ² − a_H₂·θ₀²·e^{−2μ°_ads/RT}) with a_H₂ = e^{μ/RT}
  const muH2 = RT * Math.log(1e-3);
  for (const V of [0.1, -0.2]) {
    const d = herFixed({ V, mu0: TAFEL.mu0, muH2 });
    d.ports[0].reactions = [{ equation: 'H+ + e- = Hads', k0: TAFEL.k1, alpha: TAFEL.a1 }, { equation: '2 Hads = H2', fixed: { H2: muH2 }, k0: TAFEL.k3 }];
    const { sol } = solved(d);
    const p = sol.ports[0];
    p.x.forEach((x, j) => {
      const th = tafelTheta(Math.exp(sol.mu['H+'][j] / RT - sol.phi[j] / VT), Math.exp(muH2 / RT), sol.phi[j] / VT, V / VT);
      assert.ok(Math.abs(p.theta.Hads[j] / th - 1) < 1e-10, `Tafel, V ${V}, node ${j}: θ ${p.theta.Hads[j]} vs ${th}`);
    });
  }
});

test('the second law\'s ledger books what a fixed participant brings in: input = dissipation + out, the reservoir\'s share named', () => {
  for (const [what, def] of [['iron driven', iron(0.05)], ['HER', herFixed({ V: -0.3, mu0: -3e4, muH2: RT * Math.log(1e-3) })], ['sink', sink()]]) {
    const { m, s } = solved(def);
    const L = P.ledger(m, s.state);
    assert.ok(L.ok, L.reason);
    assert.ok(Math.abs(L.residual) <= 1e-9 * L.scale, `${what}: residual ${L.residual} of ${L.scale}`);
    if (what === 'HER') assert.ok(L.input.some((x) => /^fixed: H2 in ports\['electrode'\]\.reactions\[1\]$/.test(x.work) && x.power !== 0), `${what}: ${JSON.stringify(L.input)}`);
    // (the sink: X taken in at the contact's level and turned into Y(s) at μ_Y, RT·ln 1e4 below it, so
    // the reservoir's share is all the dissipation and what the contact brings, r·(μ_X,L − μ_Y))
    if (what === 'sink') assert.ok(L.input.length === 1 && L.input[0].work === 'fixed: Y(s) in bulkReactions[0]' && L.input[0].power > 0, `${what}: ${JSON.stringify(L.input)}`);
  }
});

test('through the facade: iron\'s rest potential against the bath\'s AgAgCl, Nernst\'s with the solid at its μ, and its refusals in the definition\'s names', () => {
  // Fe²⁺ + 2e⁻ = Fe(s) at a Pt face, the bath (AgAgCl: Cl⁻'s level `offset` above the wire's electrons) at
  // the right, the Pt open (I = 0): μ̄_Fe²⁺ + 2μ̄_e = μ_Fe, μ̄_e = −F·V, the bath's levels from its
  // composition, so V_L − V_R = (μ°_Fe²⁺ + 2μ°_Cl⁻ + RT·ln(c_Fe·c_Cl²/c_ref³) − μ_Fe)/2F + offset.
  const lib = aqueous(['K+', 'Cl-', 'Fe2+'], { epsr: 0 }), mu0 = (n) => lib.materials.water.species[n].mu0;
  const def = (reaction, left = ohmic({ carriers: ['e-'], I: 0 })) => ({
    version: 2, T: 298.15, library: [lib, metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [reaction] } },
    contacts: { left, right: bath({ 'K+': 1000, 'Cl-': 1020, 'Fe2+': 10 }, { reference: AgAgCl, V: 0 }) },
    grid: { hmin: 10e-9, hmax: 2e-6 },
  });
  for (const muFe of [0, 5e3]) {
    const r = compile2(def({ equation: 'Fe2+ + 2 e- = Fe(s)', k0: 1e-3, fixed: { 'Fe(s)': muFe } })).solve();
    assert.ok(r.ok, r.reason);
    const want = (mu0('Fe2+') + 2 * mu0('Cl-') + RT * Math.log((10 * 1020 * 1020) / 1e9) - muFe) / (2 * F) + AgAgCl.offset;
    near(r.terminals.left.V - r.terminals.right.V, want, 1e-12, `μ_Fe ${muFe}: the rest potential`);
  }
  // a zero charge against a reference couple with its solids fixed, Ag|AgCl's AgCl + e⁻ = Ag + Cl⁻ in the
  // named solution: the number E − Σν·μ/(ν_e·z_e·F) over the rest, (−μ_AgCl + μ_Ag + μ̄°_Cl⁻(c))/F here
  const muAgCl = -109.789e3, cCl = 1020, at = mu0('Cl-') + RT * Math.log(cCl / 1000), V = { V: { left: -0.6 } };
  const zc = (zeroCharge) => { const d = def({ equation: 'Fe2+ + 2 e- = Fe(s)', k0: 1e-3, fixed: { 'Fe(s)': 0 } }, ohmic({ carriers: ['e-'] })); d.interfaces['Pt|water'].capacitance.zeroCharge = zeroCharge; return compile2(d).solve(V); };
  const a = zc({ E: 0.1, vs: { equation: 'AgCl + e- = Ag + Cl-', fixed: { AgCl: muAgCl, Ag: 0 }, at: { 'Cl-': cCl } } }), b = zc(0.1 - (-muAgCl + at) / F);
  assert.ok(a.ok && b.ok, a.reason ?? b.reason);
  near(a.terminals.left.current, b.terminals.left.current, 1e-12, 'zeroCharge against Ag|AgCl, and its number');
  near(a.terminals.left.charge, b.terminals.left.charge, 1e-12, 'the metal\'s charge, so');
  const says = (d, pattern) => assert.throws(() => compile2(d), (e) => e.name === 'DefinitionError' && pattern.test(e.message), `expected ${pattern}`);
  says(def({ equation: 'Fe2+ + 2 e- = Fe(s)', k0: 1e-3 }), /^interfaces\["Pt\|water"\]\.reactions\[0\]\.equation: 'Fe\(s\)' is not a species \(the device has [^)]*Fe2\+[^)]*\)\. .*give its μ in interfaces\["Pt\|water"\]\.reactions\[0\]\.fixed/);
  // (a species misspelt, too, and told only to give a μ the page made it a reservoir, its current wrong with no word: the device's own names come first)
  says(def({ equation: 'Fe+2 + 2 e- = Fe(s)', k0: 1e-3, fixed: { 'Fe(s)': 0 } }), /'Fe\+2' is not a species \(the device has K\+, Cl-, Fe2\+, e-\)\. If it's a slip for one of them, spell it so; if it's held at a fixed activity/);
  says(def({ equation: 'Fe2+ + 2 e- = Fe(s)', k0: 1e-3, fixed: { 'Fe(s)': 0, Fe: 0 } }), /^interfaces\["Pt\|water"\]\.reactions\[0\]\.fixed\.Fe: not a participant of the reaction/);
  // (a material misspelt gets the definition's own names, at a bath's end before the bath is read against it)
  const swap = (r, material) => { const d = def({ equation: 'Fe2+ + 2 e- = Fe(s)', k0: 1e-3, fixed: { 'Fe(s)': 0 } }); d.regions[r].material = material; return d; };
  for (const [r, name] of [[0, 'platinum'], [1, 'Water']]) says(swap(r, name), new RegExp(`^regions\\[${r}\\]\\.material: unknown material "${name}" \\(the definition has 'water', 'Pt'\\)$`));
  says({ ...swap(0, 'Pt'), bulkReactions: [{ equation: 'Fe2+ + 2 Cl- = salt', fixed: { salt: 0 }, kf: { sea: 1 } }] }, /^bulkReactions\[0\]\.kf\.sea: unknown material \(the definition has 'water', 'Pt'\)$/);
});

test('a fixed participant is checked: its μ given and finite, a name the reaction has and no species, neutral, and not every participant', () => {
  const box = (reaction) => waterBox({ 'H+': 1, 'OH-': 1, 'Na+': 1, 'Cl-': 1 }, reaction);
  refuses(box({ equation: 'H+ + OH- = H2O', kf: { water: 1 } }), /bulkReactions\[0\]\.equation: 'H2O' is not a species.*give its μ in bulkReactions\[0\]\.fixed/);
  refuses(box({ equation: 'H+ + OH- = H2O', fixed: { H2O: NaN }, kf: { water: 1 } }), /bulkReactions\[0\]\.fixed\.H2O.*must be a finite number/);
  refuses(box({ equation: 'H+ + OH- = H2O', fixed: { H2O: muH2O, Water: 0 }, kf: { water: 1 } }), /bulkReactions\[0\]\.fixed\.Water: not a participant of the reaction/);
  refuses(box({ equation: 'H+ + OH- = H2O', fixed: { H2O: muH2O, 'Na+': 0 }, kf: { water: 1 } }), /bulkReactions\[0\]\.fixed\.Na\+: 'Na\+' is a species of the device, whose level is its own/);
  refuses(box({ equation: 'H+ + OH- = H2O', fixed: 3, kf: { water: 1 } }), /bulkReactions\[0\]\.fixed must map/);
  refuses(box({ equation: 'H+ = H2O', fixed: { H2O: muH2O }, kf: { water: 1 } }), /charge is not balanced/);
  refuses(box({ equation: 'Ice = H2O', fixed: { H2O: muH2O, Ice: 0 }, kf: { water: 1 } }), /every participant is fixed/);
  refuses(box({ equation: '0 = H+ + OH-', kf: { water: 1 } }), /nothing is consumed.*fixed participant/);
  refuses(box({ equation: 'H+ + OH- = S', fixed: { S: 0 }, srh: { water: { tauN: 1, tauP: 1 } } }), /SRH kinetics.*no fixed participants/);
  // at a face and at a port: the same words, by their paths
  const s = silver('as written');
  s.interfaces[0].reactions[0].fixed = { 'S00B(s)': 1 };
  refuses(s, /interfaces\[0\]\.reactions\[0\]\.equation: 'S00A\(s\)' is not a species.*give its μ in interfaces\[0\]\.reactions\[0\]\.fixed/);
  const h = herFixed({ V: 0, mu0: -3e4, muH2: 0 });
  h.ports[0].reactions[1].fixed = { H2: 0, Hads: 0 };
  refuses(h, /ports\[0\]\.reactions\[1\]\.fixed\.Hads: 'Hads' is the port's surface species/);
});
