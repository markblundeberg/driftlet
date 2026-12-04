// Specifically adsorbed ions on a face's inner plane (Wave 2B, second step; src2/adsorption.js): a
// triple layer beside a strictly neutral side (with its diffuse isotherm) or a resolved one.
//
// The ranges, known before testing: the blocking cell's potential from −0.6 to 0.3 V, coverages
// 1e-3 to 0.4, Langmuir and Frumkin (g = −2, 0, 2: the isotherm single-valued for g > −4), 1:1 and
// 2:1 salts at 10 and 20 mol/m³, at 25 °C; edge cells 5 to 300 nm on the ε = 0 side (above the
// diffuse layer's mesh condition), 0.1 to 0.3 nm resolved.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { stability } from '../src2/stability.js';
import { impedance } from '../src2/impedance.js';
import { solution } from '../src2/readout.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { coverage, coverageStore, adsorptionRate } from '../src2/adsorption.js';
import * as dual from '../src2/dual.js';
import * as P from '../src2/probe.js';
import { checkConsistency } from './consistency.js';
import { saltCell, NACL, CACL2, RT } from './diffuse-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const innerOf = (name, a, side = 'right') => ({ [side]: { C: 0.8, adsorbates: { [name]: { k: 1e-3, ...a } } } });
const readout = (m, s) => {
  const f = solution(m, s).faces, pl = Object.fromEntries(f.filter((e) => e.kind === 'plane').map((e) => [e.plane, e.value]));
  return { pl, theta: f.find((e) => e.kind === 'adsorbate')?.theta };
};

test('the adsorbate\'s laws: Frumkin\'s isotherm inverted, the store and its exchange, slopes and duals; dissipation ≥ 0', () => {
  const out = new Float64Array(3), s = new Float64Array(3), s2 = new Float64Array(3);
  for (const g of [-3.5, -2, 0, 2, 6]) for (const z of [-30, -4, -0.1, 0, 1.5, 9, 40]) {
    const [t, u, d] = coverage(z, g, out);
    assert.ok(t > 0 && t <= 1 && Math.abs(t + u - 1) < 1e-15, `θ in (0, 1] at ${z}, ${g}`);
    if (t > 1e-12 && u > 1e-12) assert.ok(Math.abs(Math.log(t / u) + g * t - z) <= 1e-12 * Math.max(1, Math.abs(z)), `g ${g}: ln(θ/(1 − θ)) + gθ at ${z}`);
    // (the difference of the smaller of θ and 1 − θ: near θ = 1, θ's own loses its digits)
    const fd = t <= 0.5 ? (coverage(z + 1e-6, g)[0] - coverage(z - 1e-6, g)[0]) / 2e-6 : -(coverage(z + 1e-6, g)[1] - coverage(z - 1e-6, g)[1]) / 2e-6;
    near(d, fd, 1e-6, `g ${g}: dθ/dζ at ${z}`);
  }
  // Langmuir's closed form, θ = 1/(1 + e^{−ζ})
  near(coverage(-2.3, 0)[0], 1 / (1 + Math.exp(2.3)), 1e-15, 'Langmuir');
  // the store and the exchange: slopes against differences, duals against slopes, r·a ≥ 0
  const p = [3e-6, 2], st = coverageStore.value(p, [-1.2], s);
  near(st, 3e-6 * coverage(-1.2, 2)[0], 1e-15, 'Γ_s θ');
  near(coverageStore.inverse(p, st), -1.2, 1e-12, 'its inverse');
  const q = [1e-3, 2];
  for (const x of [[-4, -1, 0.3], [-1, -6, -2], [-2, 1, 1e-7], [-3, -2, -705]]) {
    const r = adsorptionRate.value(q, x, s);
    assert.ok(r * x[2] >= 0, `r·a ≥ 0 at ${x}`);
    for (let k = 0; k < 3; k++) {
      const a = [...x], b = [...x], h = 1e-6;
      a[k] += h; b[k] -= h;
      const fd = (adsorptionRate.value(q, a, s2) - adsorptionRate.value(q, b, s2)) / (2 * h);
      assert.ok(Math.abs(fd - s[k]) <= 1e-6 * (Math.abs(fd) + Math.abs(r)) + 1e-300, `∂r/∂x${k} at ${x}: ${s[k]} vs ${fd}`);
    }
    const X = x.map((v, k) => dual.seed(new Float64Array(4), v, k)), o = new Float64Array(4);
    adsorptionRate.dual(q, X, o);
    for (let k = 0; k < 3; k++) near(o[1 + k], s[k], 1e-15, `dual slope ${k}`);
  }
});

test('the triple layer at a held potential against an independent solve (fixtures/triple.py, mpmath): the planes, θ, σ and q_d; Langmuir and Frumkin, a 1:1 and a 2:1 salt, a neutral adsorbate', () => {
  const lines = readFileSync(new URL('./fixtures/triple-layer.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse).filter((r) => !r.crossing);
  assert.equal(lines.length, 20);
  for (const r of lines) {
    const { species: name, mu0, sites, g } = r.ads, what = `${r.ions.map((x) => x[0])}, ${name} g ${g}, ${r.V} V`;
    const m = compile(saltCell({ ions: r.ions, V: r.V, inner: innerOf(name, { mu0, sites, g }), grid: { hmin: 2e-8, hmax: 1e-7 } })), s = solve(m, null);
    assert.ok(s.ok, `${what}: ${s.reason}`);
    const { pl, theta } = readout(m, s.state);
    for (const [k, ref] of [['left', r.phiOL], ['right-inner', r.phiIR], ['right', r.phiOR]]) assert.ok(Math.abs(pl[k] - ref) < 1e-10, `${what}: φ ${k} ${pl[k]} vs ${ref}`);
    near(theta, r.theta, 1e-9, `${what}: θ`);
    near(0.2 * (pl.left - pl['right-inner']), r.sigmaM, 1e-8, `${what}: σ_M`);
    assert.ok(Math.abs(-0.8 * (pl['right-inner'] - pl.right) - r.qR) < 1e-8 * Math.abs(r.sigmaM), `${what}: q_d`);
  }
});

test('superequivalent adsorption: past the crossing q_d takes σ_M\'s sign, and the crossing is where the independent solve puts it', () => {
  const ref = readFileSync(new URL('./fixtures/triple-layer.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse).find((r) => r.crossing);
  const { mu0, sites, g } = ref.ads;
  const qd = (V) => {
    const m = compile(saltCell({ V, inner: innerOf('Cl-', { mu0, sites, g }), grid: { hmin: 2e-8, hmax: 1e-7 } })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const { pl } = readout(m, s.state);
    return { qd: -0.8 * (pl['right-inner'] - pl.right), sigma: 0.2 * (pl.left - pl['right-inner']) };
  };
  // either side of it: σ_M > 0 throughout; q_d < 0 (equivalent) below, > 0 (superequivalent) above
  const lo = qd(ref.V - 0.02), hi = qd(ref.V + 0.02);
  assert.ok(lo.sigma > 0 && hi.sigma > 0 && lo.qd < 0 && hi.qd > 0, JSON.stringify([lo, hi]));
  // the crossing, by secant on q_d(V)
  let a = ref.V - 0.02, b = ref.V + 0.02, fa = lo.qd, fb = hi.qd;
  for (let k = 0; k < 30 && Math.abs(b - a) > 1e-13; k++) { const c = b - (fb * (b - a)) / (fb - fa); a = b; fa = fb; b = c; fb = qd(c).qd; }
  assert.ok(Math.abs(b - ref.V) < 1e-9, `the crossing at ${b} V vs ${ref.V}`);
});

test('the Maxwell relation from dΩ = −Q dV − Σ Γ_i dμ_i, both sides by differences of solves, and Esin–Markov as its coordinate change', () => {
  // Q = C(φ_IHP − φ_OL), the charge conjugate to V; Γ_salt the ions' total excess (both layers and
  // the adsorbate); m = RT ln c, every ion's μ moving by dm as the baths' salt does
  for (const [ions, g] of [[NACL(10), 0], [NACL(10), 2], [CACL2(10), 0]]) {
    const at = (V, scale) => {
      const m = compile(saltCell({ ions: ions.map(([n, z, c]) => [n, z, c * scale]), V, inner: innerOf('Cl-', { mu0: -6000, sites: 1e-6, g }), grid: { hmin: 2e-8, hmax: 1e-7 } })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const { pl } = readout(m, s.state), ws = evaluate(m, s.state.u, s.state.uLo, m.driveSample({}), workspace(m));
      return { Q: 0.2 * (pl['right-inner'] - pl.left), G: m.layout.stores.filter((st) => st.isotherm || st.id.startsWith('ads@')).reduce((t, st) => t + ws.amount[st.index], 0) };
    };
    const V0 = 0.1, h = 1e-4, d = 1e-4;
    const dQdm = (at(V0, 1 + d).Q - at(V0, 1 - d).Q) / (2 * d * RT), up = at(V0 + h, 1), dn = at(V0 - h, 1);
    const dGdV = (up.G - dn.G) / (2 * h), dQdV = (up.Q - dn.Q) / (2 * h);
    near(dQdm, dGdV, 1e-6, `${ions.map((x) => x[0])}, g ${g}: (∂Q/∂m)_V vs (∂Γ/∂V)_m`);
    // Esin–Markov, (∂V/∂m)_Q: V re-solved to hold Q as the salt moves, against −(∂Γ/∂Q)_m
    const Q0 = at(V0, 1).Q, Vat = (scale) => { let V = V0; for (let k = 0; k < 20; k++) { const a = at(V, scale).Q, b = at(V + 1e-5, scale).Q, dV = ((Q0 - a) * 1e-5) / (b - a); V += dV; if (Math.abs(dV) < 1e-13) break; } return V; };
    near((Vat(1 + d) - Vat(1 - d)) / (2 * d * RT), -dGdV / dQdV, 1e-6, `${ions.map((x) => x[0])}, g ${g}: Esin–Markov`);
  }
});

test('no fake capacitance: beside an ε = 0 side the face\'s capacitance doesn\'t move with the edge cell\'s width; beside a resolved side, the sheet converges on it', () => {
  const C = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); const z = impedance(m, s.state, { terminals: ['right'], omegas: [1] }); assert.ok(z.ok); return z.Y.im[0]; };
  const inner = innerOf('Cl-', { mu0: -6000, sites: 1e-6, g: 0 });
  const Cs = [5e-9, 2e-8, 1e-7, 3e-7].map((h) => C(saltCell({ V: 0.1, inner, grid: { hmin: h, hmax: Math.max(h, 1e-7) } })));
  // 0.0803934396 F/m² on every width (1.26's ε = 0 face with no layer: 0.0908, 0.138, 0.181, 0.184)
  for (const c of Cs) near(c, Cs[0], 1e-10, 'the same capacitance on every edge cell');
  // a resolved salt (ε = 78.3) with the same inner plane: θ on 0.3 and 0.1 nm cells, toward the analytic's
  const analytic = (() => { const m = compile(saltCell({ V: 0.1, inner })), s = solve(m, null); return readout(m, s.state).theta; })();
  const res = [{ hmin: 3e-10, hmax: 5e-8, ratio: 1.1 }, { hmin: 1e-10, hmax: 2.5e-8, ratio: 1.05 }].map((grid) => {
    const m = compile(saltCell({ V: 0.1, analytic: false, inner, grid })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return readout(m, s.state).theta;
  });
  assert.ok(Math.abs(res[1] - analytic) < Math.abs(res[0] - analytic) / 3 && Math.abs(res[1] / analytic - 1) < 5e-4, `${res} → ${analytic}`);
});

test('the exchange\'s kinetics: the slowest mode at a held potential, Γ_s·θ relaxing at λ = −(∂r/∂θ)/Γ_s with the planes re-solved, against an independent solve (fixtures/relax.py)', () => {
  // (k = 1e-9: λ ~ 1e-4 s⁻¹, far below the salt's diffusion, ~2.5e3 s⁻¹, which the independent solve
  // takes as instantaneous.) The exchange's prefactor at the outer plane's concentration and onto
  // the bare sites, (c_OHP/c_ref)·(1 − θ), Langmuir and Frumkin, a 1:1 and a 2:1 salt
  const lines = readFileSync(new URL('./fixtures/relax.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
  for (const r of lines) {
    const { species: name, ...a } = r.ads, ions = r.ions[0][1] === 2 ? CACL2(10) : NACL(10);
    const m = compile(saltCell({ ions, V: r.V, inner: innerOf(name, a), grid: { hmin: 5e-8, hmax: 1e-7 } })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    near(readout(m, s.state).theta, r.theta, 1e-9, `${name}, g ${a.g}, ${r.V} V: θ`);
    const st = stability(m, s.state, { modes: 2 });
    assert.equal(st.verdict, 'stable');
    near(-st.modes[0].lambda.re, r.lambda, 1e-8, `${name}, g ${a.g}, ${r.V} V: the slowest rate`);
  }
});

test('the triple layer through the probes and every driver; stable at equilibrium on coarse cells; mirrored and reordered, the same state', () => {
  for (const [ions, name, g] of [[NACL(10), 'Cl-', 2], [CACL2(10), 'Ca2+', 0]]) {
    const def = saltCell({ ions, V: 0.1, inner: innerOf(name, { mu0: -6000, sites: 1e-6, g }), grid: { hmin: 5e-8, hmax: 1e-7 } }), m = compile(def);
    assert.deepEqual(P.derivatives(m), []);
    assert.deepEqual(P.electricalGauge(m), []);
    assert.deepEqual(P.chemicalGauge(def, [0.4, -0.9]), []);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], kind);
    const s = solve(m, null);
    assert.ok(s.ok, s.reason);
    assert.equal(stability(m, s.state, { modes: 3 }).verdict, 'stable');
  }
  // a cell whose membrane passes Na⁺: a DC current through both layers and past the adsorbate. (Its
  // exchange fast, k = 1e3: at k = 1e-3 the harness's advance is refused at its cut check, the
  // adsorbate's slow tail ~1e-23 mol/m² against a tolerance scaled by flux, ROADMAP's 2.0 list.)
  const leaky = saltCell({ V: 0.1, inner: innerOf('Cl-', { mu0: -6000, sites: 1e-6, g: 2, k: 1e3 }), grid: { hmin: 5e-8, hmax: 1e-7 } });
  leaky.interfaces[0].species['Na+'] = { type: 'conductance', G: 50 };
  const lm = compile(leaky), r = checkConsistency(lm, solve(lm, null).state, { terminal: 'right' });
  // (the pole of Y open: its slowest mode isn't coupled to the right terminal)
  assert.ok(r.ok && r.checks.filter((c) => c.pass === true).length >= 3, r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  // mirrored (the adsorbing side on the left, the voltage there) and with the ions listed backwards
  const ref = (() => { const m = compile(saltCell({ V: 0.1, inner: innerOf('Cl-', { mu0: -6000, sites: 1e-6, g: 2 }) })); return readout(m, solve(m, null).state); })();
  const mir = saltCell({ V: 0, inner: innerOf('Cl-', { mu0: -6000, sites: 1e-6, g: 2 }, 'left') });
  mir.contacts.left.V = 0.1;
  const mm = compile(mir), rm = readout(mm, solve(mm, null).state);
  near(rm.theta, ref.theta, 1e-12, 'mirrored: θ');
  near(rm.pl['left-inner'], ref.pl['right-inner'], 1e-12, 'mirrored: the inner plane');
  const mr = compile(saltCell({ V: 0.1, reversed: true, inner: innerOf('Cl-', { mu0: -6000, sites: 1e-6, g: 2 }) })), rr = readout(mr, solve(mr, null).state);
  near(rr.theta, ref.theta, 1e-12, 'reordered: θ');
});

test('Frumkin\'s isotherm for every g > −4 against a 50-digit reference (fixtures/frumkin.py): θ, 1 − θ and dθ/dζ within its conditioning; a strong repulsion through a device', () => {
  // (ζ(θ) = ln(θ/(1 − θ)) + gθ rises for every g > −4, 1/(θ(1 − θ)) ≥ 4: θ(ζ) single-valued, g > 0 a
  // repulsion. The unguarded Newton fell into a two-cycle past g ≈ 11.475: coverage(6, 12) was 0.9952,
  // the 2B faces review's finding 3. The bound: y = ζ − gθ formed from numbers of size max(|ζ|, g)
  // carries a few of their ulps, θ that times dθ/dζ)
  for (const l of readFileSync(new URL('./fixtures/frumkin.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse)) {
    const o = coverage(l.zeta, l.g), slope = Number(l.slope), bound = 8 * Number.EPSILON * (1 + Math.max(Math.abs(l.zeta), Math.abs(l.g))) * slope;
    assert.ok(Math.abs(o[0] - Number(l.theta)) <= bound + 2 * Number.EPSILON * Number(l.theta), `g ${l.g}, ζ ${l.zeta}: θ ${o[0]} vs ${l.theta}`);
    assert.ok(Math.abs(o[1] - Number(l.bare)) <= bound + 2 * Number.EPSILON * Number(l.bare), `g ${l.g}, ζ ${l.zeta}: 1 − θ ${o[1]} vs ${l.bare}`);
    assert.ok(Math.abs(o[2] / slope - 1) <= 1e-12, `g ${l.g}, ζ ${l.zeta}: dθ/dζ`);
  }
  assert.ok(Math.abs(coverage(6, 12)[0] - 0.5) < 1e-15 && Math.abs(coverage(10, 20)[0] - 0.5) < 1e-15, 'the review\'s two cases');
  // a dense sweep of the isotherm's residual where Newton can cycle or spiral (the review's
  // cov_fuzz.mjs: at g = 20 two of its 7300 points, ζ 3.22 and 16.77, spiral without closing in)
  for (const g of [11.475, 12, 20, 50, 200]) {
    for (let zeta = -40; zeta <= 40 + g; zeta += 0.0137) {
      const [t, u] = coverage(zeta, g), r = Math.log(t / u) + g * t - zeta;
      assert.ok(Math.abs(r) <= 16 * Number.EPSILON * (1 + Math.abs(zeta) + g), `g ${g}, ζ ${zeta}: residual ${r}`);
    }
  }
  // through a device: g = 20 (the review's batch4.mjs g: "Newton did not converge … inner@0:right")
  for (const a of [{ g: 20, mu0: -45000 }, { g: 15, mu0: -40000 }]) {
    const m = compile(saltCell({ V: 0.1, inner: innerOf('Cl-', { sites: 3e-6, k: 1e3, ...a }), grid: { hmin: 2e-8, hmax: 1e-7 } })), s = solve(m, null);
    assert.ok(s.ok, `${JSON.stringify(a)}: ${s.reason}`);
    const th = readout(m, s.state).theta;
    assert.ok(th > 0.05 && th < 0.95, `${JSON.stringify(a)}: θ ${th} mid-range`);
  }
});

test('inner planes: their spelling, and what is refused by name', () => {
  const d = (a, extra = {}) => saltCell({ V: 0.1, inner: { right: { C: 0.8, adsorbates: { 'Cl-': { mu0: -6000, sites: 1e-6, k: 1e-3, ...a } }, ...extra } } });
  refuses(d({ g: -4 }), /g: a Frumkin attraction g ≤ −4 splits the isotherm into two phases \(planned\)/);
  refuses(d({ charge: { inner: 0.5 } }), /adsorbates\.Cl-\.charge: not taken by this kind of face, side or contact/);
  refuses(d({ theta0: 1 }), /theta0 must be a coverage in \(0, 1\)/);
  refuses(d({ sites: 0 }), /sites \(mol\/m²\) must be a positive number/);
  refuses(saltCell({ V: 0.1, inner: { right: { C: 0.8, adsorbates: { 'Cl-': { mu0: 0, sites: 1e-6, k: 1 }, 'Na+': { mu0: 0, sites: 1e-6, k: 1 } } } } }), /several adsorbates sharing a plane's sites are planned/);
  refuses(saltCell({ V: 0.1, inner: { right: { C: 0.8, adsorbates: { 'K+': { mu0: 0, sites: 1e-6, k: 1 } } } } }), /unknown species 'K\+'/);
  // an inner plane where no capacitive face between electrolytes is: a pinned face's, a conductor's
  const pinned = saltCell({ V: 0.1, analytic: false });
  pinned.interfaces[0] = { inner: { right: { C: 0.8, adsorbates: {} } } };
  refuses(pinned, /interfaces\[0\]\.inner: not taken by this kind of face, side or contact/);
});
