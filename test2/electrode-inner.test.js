// An inner plane beside a conductor's face (features.js conductorFace, innerSide): a specifically
// adsorbed species on an IHP between the metal and the outer plane, the triple layer. And zeroCharge
// against a reference with an adsorbate on the face (definition.js zeroChargeOf): its conversion
// solves the triple layer at zero charge, and its shift with composition is Esin–Markov's integral.
//
// The closed forms (inner-fixtures.js), stated before testing, and their ranges:
// - The triple layer at a held E = V_F − φ_bulk: σ_M = C(E − zc − x1), C_i(x1 − x2) = σ_M + q_a,
//   q_d(x2) = −C_i(x1 − x2) (Grahame, the multi-ion first integral), q_a = z_a·F·Γ_s·θ, θ from
//   Frumkin's isotherm at the inner plane against its species in the bulk (flat across the layer).
//   Bulk fixed by a bath (a contact holding the salt). Tested at E −0.4 to 0.2 V, Cl⁻ (g 0, 2) and Na⁺
//   (g 0) in 10 mol/m³ NaCl, θ 1e-4 to 0.19, C 0.2, C_i 0.8 F/m², Γ_s 1e-6 mol/m², at 25 °C.
// - Its rate: at a held E the adsorbate's Γ relaxes at λ = −(∂r/∂θ)/Γ_s, the planes re-solved at each
//   θ, r = k·(c_OHP/c_ref)·(1 − θ)·(1 − e^{−a}), with the bulk and the layers fast against it (k = 1e-9:
//   λ ≈ 2–9e-4 s⁻¹ against the salt's diffusion, 49 s⁻¹). A reaction across the face: Butler–Volmer
//   at the outer plane's concentrations and drop x2 (Frumkin), drawn across the layer (draw.js), x2
//   the triple layer's: ferricyanide reduced, −0.1 to −1.3 V.
// - At zero charge (σ_M = 0) in a named solution: q_d(x2) = −q_a, x1 = x2 + q_a/C_i, and the Stern
//   gap's zeroCharge V_F − φ_inner = E_pzc − (V_F,ref − φ_bulk) − x1. Esin–Markov: along a change of
//   composition s at fixed charge, (∂(V_F − φ_bulk)/∂s)_σ = −Σ_i (∂Γ_i/∂σ_M)_s·∂μ_i/∂s, Γ_i each ion's
//   whole excess (diffuse and adsorbed), from dγ = −σ_M d(V_F − φ_b) − Σ Γ_i dμ_i. Tested from 10 to
//   40 mol/m³ NaCl, the couple Fe³⁺/Fe²⁺ (1, 2 mol/m³) fixed, so its reference fixed.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { advance } from '../src2/advance.js';
import { branch } from '../src2/branch.js';
import * as P from '../src2/probe.js';
import { FARADAY as F } from '../src2/constants.js';
import { checkConsistency } from './consistency.js';
import { RT, tripleFace, pzcOf, relaxRate, bathCell } from './inner-fixtures.js';
import { conc, faceRate, DIP, dipCell } from './draw-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const ADS = { 'Cl-': { species: 'Cl-', mu0: -6000, sites: 1e-6 }, 'Na+': { species: 'Na+', mu0: -6000, sites: 1e-6 } };
const CASES = [['Cl-', 0], ['Cl-', 2], ['Na+', 0]];
const planes = (m, s) => {
  const f = solution(m, s).faces;
  return { ...Object.fromEntries(f.filter((e) => e.kind === 'plane').map((e) => [e.plane, e.value])), theta: f.find((e) => e.kind === 'adsorbate').theta };
};
const faceOf = (name, g, E) => ({ c: [10, 10], z: [1, -1], E, ia: name === 'Na+' ? 0 : 1, dmu: 6000, sites: 1e-6, g });
// the working electrode of Frumkin's cell (draw-fixtures.js) with Cl⁻ adsorbed on an inner plane
const dipInner = (o = {}, k = 1e3) => {
  const def = dipCell(0, o), i = o.mirrored ? 1 : 0, side = o.mirrored ? 'left' : 'right';
  def.interfaces[i] = { ...def.interfaces[i], inner: { [side]: { C: 0.8, adsorbates: { 'Cl-': { mu0: -6000, sites: 1e-6, g: 2, k } } } } };
  return def;
};
const sweep = (m, side, V, n = 10) => {
  let s = solve(m, null);
  for (let k = 1; k <= n && s.ok; k++) s = solve(m, s.state, { V: { [side]: (V * k) / n } });
  assert.ok(s.ok, s.reason);
  return s.state;
};

test('the triple layer beside a metal at a held potential: its planes and θ against the closed form; the resolved electrode converging on it', () => {
  for (const [name, g] of CASES) for (const V of [-0.4, -0.1, 0.2]) {
    const m = compile(bathCell(V, { ads: { ...ADS[name], g, k: 1e-3 } })), s = solve(m, null);
    assert.ok(s.ok, `${name}, g ${g}, ${V} V: ${s.reason}`);
    const p = planes(m, s.state), cf = tripleFace(faceOf(name, g, V));
    assert.ok(Math.abs(p.edge - cf.x2) < 1e-13 && Math.abs(p['edge-inner'] - cf.x1) < 1e-13, `${name}, g ${g}, ${V} V: the planes ${p.edge}, ${p['edge-inner']} vs ${cf.x2}, ${cf.x1}`);
    near(p.theta, cf.theta, 1e-12, `${name}, g ${g}, ${V} V: θ`);
  }
  // the same electrode with its diffuse layer resolved (ε = 78.3): θ at −0.4 V on two grids, toward the closed form at second order
  const cf = tripleFace(faceOf('Cl-', 0, -0.4));
  const gaps = [{ hmin: 2e-11, hmax: 2e-7, ratio: 1.05 }, { hmin: 1e-11, hmax: 1e-7, ratio: 1.025 }].map((grid) => {
    const m = compile(bathCell(-0.4, { ads: { ...ADS['Cl-'], g: 0, k: 1e-3 }, analytic: false, grid })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return Math.abs(planes(m, s.state).theta / cf.theta - 1);
  });
  assert.ok(gaps[1] < 2.5e-4 && gaps[1] < gaps[0] / 3, `resolved: θ's gaps ${gaps}`);
});

test('its rates: the adsorbate\'s slowest mode at a held potential against the closed form; a reaction across the triple layer, Frumkin\'s correction at its outer plane', () => {
  for (const [name, g] of CASES) for (const V of [-0.4, -0.1, 0.2]) {
    const m = compile(bathCell(V, { ads: { ...ADS[name], g, k: 1e-9 } })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const st = stability(m, s.state, { modes: 2 });
    assert.equal(st.verdict, 'stable');
    near(-st.modes[0].lambda.re, relaxRate(faceOf(name, g, V), 1e-9).lambda, 2e-8, `${name}, g ${g}, ${V} V: the slowest rate`);
  }
  // ferricyanide reduced at the working face of Frumkin's cell with Cl⁻ on its inner plane: the
  // current, Butler–Volmer drawn at the outer plane, its drop the triple layer's (from the edge's bulk and E)
  const m = compile(dipInner());
  let state = null;
  for (let k = 1; k <= 13; k++) {
    const V = -0.1 * k, r = solve(m, state, { V: { left: V } });
    assert.ok(r.ok, `${V} V: ${r.reason}`);
    state = r.state;
    const sol = solution(m, state), E0 = m.spec.grid.regionStart[1];
    const c = DIP.names.map((n) => conc(m, sol, n, E0)), E = sol.mu['e-'][m.spec.grid.regionEnd[0]] / -F - sol.phi[E0];
    const tl = tripleFace({ c, z: DIP.z, E, C: DIP.C, zc: DIP.zc, ia: 3, dmu: 6000, sites: 1e-6, g: 2 });
    const fr = faceRate({ c, z: DIP.z, E, C: DIP.C, zc: DIP.zc, iox: 0, ired: 1, k0: DIP.k0, alpha: DIP.alpha, D: DIP.D, phi2: tl.x2 });
    near(sol.terminals.left.current, -F * fr.r, 1e-11, `${V} V: the current`);
  }
});

test('the triple layer beside a metal through every driver, blocking (a bath) and reacting (Frumkin\'s cell): probes, impedance, stability, a jump, branch and the consistency harness; mirrored and permuted', () => {
  // (the exchange fast, k = 1e3: at k = 1e-3 the harness's advance is refused at its cut check, the
  // adsorbate's slow tail, ROADMAP's 2.0 list, as beside a membrane)
  const ads = { ...ADS['Cl-'], g: 2, k: 1e3 };
  for (const [name, def, side, V] of [['the bath cell', bathCell(0, { ads }), 'left', -0.2], ['Frumkin\'s cell', dipInner(), 'left', -0.5]]) {
    const m = compile(def), state = sweep(m, side, V);
    for (const k of ['derivatives', 'electricalGauge']) assert.deepEqual(P[k](m), [], `${name}: ${k}`);
    // (a shift of references respecting the couple ferri + e⁻ = ferro: λ_ferro = λ_ferri + λ_e)
    const lambda = def.species.map((sp) => ({ 'Na+': 0.4, 'K+': 0.4, 'Cl-': -0.9, ferri: 0.3, ferro: -0.5, 'e-': -0.8 })[sp.name]);
    assert.deepEqual(P.chemicalGauge(def, lambda), [], `${name}: the chemical gauge`);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 2 }))) assert.deepEqual(v.violations, [], `${name}: ${kind}`);
    const z = impedance(m, state, { terminals: [side], omegas: [0, 1, 1e3, 1e5] });
    assert.ok(z.ok, `${name}: ${z.reason}`);
    const st = stability(m, state, { modes: 2 });
    assert.ok(st.ok && st.modes.every((q) => q.lambda.re < 0), `${name}: ${st.reason ?? JSON.stringify(st.modes)}`);
    const a = advance(m, state, { V: { [side]: V - 0.01 } }, { t1: 1e-3 });
    assert.ok(a.ok, `${name}: a jump: ${a.reason}`);
    const b = branch(m, state, { terminal: side, to: V - 0.05 });
    assert.ok(b.ok, `${name}: branch: ${b.reason}`);
    const r = checkConsistency(m, state, { terminal: side });
    assert.ok(r.ok && r.checks.every((c) => c.pass === true), `${name}: every check,\n${r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n')}`);
  }
  // mirrored (the metal on the right, its inner plane on its left) and the species listed backwards
  const at = (o, side) => { const m = compile(bathCell(0, { ads, ...o })); return planes(m, sweep(m, side, -0.2, 4)); };
  const base = at({}, 'left');
  for (const [o, side] of [[{ mirrored: true }, 'right'], [{ permuted: true }, 'left']]) {
    const p = at(o, side);
    near(p.theta, base.theta, 1e-12, `${JSON.stringify(o)}: θ`);
    for (const k of ['edge', 'edge-inner']) assert.ok(Math.abs(p[k] - base[k]) < 1e-13, `${JSON.stringify(o)}: ${k} ${p[k]} vs ${base[k]}`);
  }
  const I = (o, side) => { const m = compile(dipInner(o)); return solution(m, sweep(m, side, -0.5, 5)).terminals[side].current; };
  const Ib = I({}, 'left');
  near(I({ mirrored: true }, 'right'), Ib, 1e-9, 'Frumkin\'s cell mirrored');
  near(I({ permuted: true }, 'left'), Ib, 1e-12, 'Frumkin\'s cell permuted');
});

// zeroCharge against Fe³⁺/Fe²⁺ with Cl⁻ adsorbed (feSpec's μ°, so the conversion isn't trivially E):
// the bath cell at a composition s of NaCl, the couple at 1 and 2 mol/m³
const MU0 = { 'Fe3+': -4700, 'Fe2+': -78900, 'Na+': -261905, 'Cl-': -131228 };
const ionsAt = (s) => [['Na+', 1, s], ['Cl-', -1, s + 7], ['Fe3+', 3, 1], ['Fe2+', 2, 2]];
const AT = { 'Na+': 10, 'Cl-': 17, 'Fe3+': 1, 'Fe2+': 2 };
const PZC = { E: 0.2, vs: { equation: 'Fe3+ + e- = Fe2+', at: AT } };
const EM_ADS = { species: 'Cl-', mu0: MU0['Cl-'] - 6000, sites: 1e-6, g: 2, k: 1e3 };
// V_F − φ_bulk at E against the couple at AT: E less V_F,ref − φ_b = (μ̄_Fe²⁺ − μ̄_Fe³⁺)/(−F)·(−1)
const FLAT = 0.2 - (MU0['Fe2+'] + RT * Math.log(2 / 1000) - MU0['Fe3+'] - RT * Math.log(1 / 1000)) / F;
const emRun = (s, V, { analytic = true, zeroCharge = PZC } = {}) => {
  const m = compile(bathCell(V, { ads: EM_ADS, ions: ionsAt(s), mu0: MU0, analytic, extra: { zeroCharge } })), r = solve(m, null);
  assert.ok(r.ok, r.reason);
  const ws = solution(m, r.state).workspace, st = m.layout.stores, idx = (n) => m.spec.speciesIndex.get(n);
  const excess = (n) => st.filter((x) => x.id === `ads@0:right` ? n === 'Cl-' : x.id.startsWith('diffuse@') && x.id.endsWith(`:${idx(n)}`)).reduce((t, x) => t + ws.amount[x.index], 0);
  return { sigma: st.filter((x) => x.id.startsWith('surface@')).reduce((t, x) => t + x.charge * ws.amount[x.index] * F, 0), Na: excess('Na+'), Cl: excess('Cl-'), theta: planes(m, r.state).theta };
};

test('zeroCharge against a reference with an adsorbate: read back at zero charge; at a second composition its shift is the Esin–Markov integral, by the device, the closed form and the excesses', () => {
  // read back: the metal held at E against the couple, in the named solution, is uncharged; its θ the closed form's at σ_M = 0
  const z = [1, -1, 3, 2], face = (s) => ({ c: [s, s + 7, 1, 2], z, ia: 1, dmu: 6000, sites: 1e-6, g: 2 });
  const back = emRun(10, FLAT), cf1 = pzcOf(face(10));
  assert.ok(Math.abs(back.sigma) < 1e-15, `σ_M at E: ${back.sigma}`);
  near(back.theta, cf1.theta, 1e-12, 'θ at zero charge');
  // (resolved, ε = 78.3, its layer on the cells: within its grid's error, σ_M ~ 3e-7 C/m² of the 2e-3 a 10 mV miss would make)
  assert.ok(Math.abs(emRun(10, FLAT, { analytic: false }).sigma) < 1e-6, 'resolved: σ_M at E');
  // the number it converts to, written as a number: V_F − φ_inner at zero charge, the same device
  const numeric = emRun(10, FLAT, { zeroCharge: FLAT - cf1.x1 });
  assert.ok(Math.abs(numeric.sigma) < 1e-15, `the number: σ_M ${numeric.sigma}`);
  // at 40 mol/m³ of salt (the couple, so the reference, fixed): the pzc by secant on the metal's V
  const pzcV = (s) => {
    let a = FLAT, b = FLAT + 0.01, fa = emRun(s, a).sigma, fb = emRun(s, b).sigma;
    for (let k = 0; k < 30 && Math.abs(fb) > 1e-16; k++) { const c = b - (fb * (b - a)) / (fb - fa); a = b; fa = fb; b = c; fb = emRun(s, b).sigma; }
    return b;
  };
  const shift = pzcV(40) - FLAT, cf = pzcOf(face(40)).E - cf1.E;
  assert.ok(Math.abs(shift - cf) < 1e-12, `the device's shift ${shift} vs the closed form's ${cf}`);
  // Esin–Markov: ∫ β ds over 10 → 40, β = −Σ (∂Γ_i/∂σ_M)_s·RT/c_i (dc_Na = dc_Cl = ds), the excesses
  // by central differences in V (h = 1e-4: 1e-3 left 3.6e-9 V, at h²) at the pzc, Gauss–Legendre on 8 points
  const GX = [0.019855071751231856, 0.10166676129318664, 0.2372337950418355, 0.4082826787521751, 0.5917173212478249, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681];
  const GW = [0.05061426814518813, 0.11119051722668724, 0.15685332293894363, 0.181341891689181, 0.181341891689181, 0.15685332293894363, 0.11119051722668724, 0.05061426814518813];
  let integral = 0;
  for (let k = 0; k < 8; k++) {
    const s = 10 + 30 * GX[k], V = FLAT + (pzcOf(face(s)).E - cf1.E), h = 1e-4;
    const up = emRun(s, V + h), dn = emRun(s, V - h), ds = up.sigma - dn.sigma;
    integral += 30 * GW[k] * (-((up.Na - dn.Na) / ds) * (RT / s) - ((up.Cl - dn.Cl) / ds) * (RT / (s + 7)));
  }
  // (−8.36 mV: more salt, more Cl⁻ adsorbed, the pzc negative, as specific anion adsorption moves it)
  assert.ok(shift < -8e-3 && shift > -9e-3, `the shift ${shift}`);
  assert.ok(Math.abs(integral - shift) < 1e-9, `Esin–Markov: ∫β ds ${integral} vs the shift ${shift}`);
  // the gauge: a shift of references respecting the couple (λ_e = λ_Fe²⁺ − λ_Fe³⁺) changes nothing, the adsorbate's μ° moving with Cl⁻'s
  const def = bathCell(FLAT + 0.05, { ads: EM_ADS, ions: ionsAt(10), mu0: MU0, extra: { zeroCharge: PZC } });
  const lambda = def.species.map((sp) => ({ 'Na+': 0.2, 'Cl-': -0.4, 'Fe3+': 0.3, 'Fe2+': -0.5, 'e-': -0.8 })[sp.name]);
  assert.deepEqual(P.chemicalGauge(def, lambda), []);
});

test('an inner plane beside a conductor: what is refused by name', () => {
  const ads = { ...ADS['Cl-'], g: 0, k: 1 }, def = (o = {}) => bathCell(0.1, { ads, ...o });
  // on the metal's side (a plane inside a metal is planned)
  const metalSide = def();
  metalSide.interfaces[0].inner = { left: { C: 0.8, adsorbates: { 'Cl-': { mu0: -6000, sites: 1e-6, k: 1 } } } };
  refuses(metalSide, /interfaces\[0\]\.inner\.left: not taken by this kind of face, side or contact/);
  // zeroCharge against a reference with an adsorbate: the named solution whole and neutral
  const zc = (at) => bathCell(0.1, { ads: EM_ADS, ions: ionsAt(10), mu0: MU0, extra: { zeroCharge: { E: 0.2, vs: { equation: 'Fe3+ + e- = Fe2+', at } } } });
  refuses(zc({ 'Fe3+': 1, 'Fe2+': 2 }), /zeroCharge\.vs\.at\.Na\+: with an adsorbate on the face its triple layer is solved at zero charge in the named solution/);
  refuses(zc({ ...AT, 'Cl-': 18 }), /zeroCharge\.vs\.at: the named solution isn't neutral/);
  refuses(zc({ ...AT, 'K+': 1 }), /zeroCharge\.vs\.at\.K\+: not a species of the device/);
});
