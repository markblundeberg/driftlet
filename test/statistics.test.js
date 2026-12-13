// Non-ideal statistics (Wave 2C, first step; src/statistics.js, src/fermi.js): each model's c(ζ)
// and K = ∂c/∂ζ, its stores and Scharfetter–Gummel in μ̄, against closed forms and an independent
// reference; beside each equilibrium a rate (a slab's slowest mode, π²D_chem/4L²).
//
// Closed forms, each with its boundary conditions and range, stated before testing:
// - 𝓕_{1/2}, 𝓕_{−1/2} = −Li_{3/2}(−e^x), −Li_{1/2}(−e^x): mpmath at 40 digits (fixtures/fermi.py),
//   x from −40 to 60.
// - An n⁺/n junction at equilibrium (ε = 11.7, both carriers held at V = 0 by 'bulk' contacts,
//   full ionisation, neutral bulks with holes negligible, n = N_D): μ̄ flat, and
//   V_bi = V_T·[𝓕_{1/2}⁻¹(N_D1/N_c) − 𝓕_{1/2}⁻¹(N_D2/N_c)] (V_T·ln(N_D1/N_D2) under Boltzmann), for
//   N_D1 from 0.1 to 20 N_c.
// - A slab of one neutral species, held at its level at x = 0 and blocked at x = L, uniform at
//   rest: its slowest mode −π²D_chem/(4L²), D_chem = D·c·∂ζ/∂c (lattice gas D/(1 − x), Fermi–Dirac
//   D·𝓕_{1/2}/𝓕_{−1/2}, Redlich–Kister D·(1 + x(1 − x)g′/RT)/(1 − x)); on 100 cells, its grid error
//   (πh/2L)²/12 ≈ 2e-5.
// - Debye–Hückel (one a for every ion): ln γ_i = −z_i²ℓ_Bκ/(2(1 + κa)), κ² = F²Σz²c/(εRT); a 1:1
//   salt under the limiting law (a = 0) folds at κ = 4/ℓ_B, ζ_fold = ln(8/(Qℓ_B²c_ref)) − 2, Q =
//   F²/(εRT); its salt diffuses at D_amb·(1 + ∂ln γ±/∂ln c), D_amb = 2D₊D₋/(D₊ + D₋).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { stability } from '../src/stability.js';
import { solution } from '../src/readout.js';
import { fermiHalf, fermiMinusHalf, fermiHalfInverse } from '../src/fermi.js';
import { evaluate, rkConvex, statStore, sgStat, dhMargin, KIND } from '../src/statistics.js';
import { sg } from '../src/constitutive.js';
import * as dual from '../src/dual.js';
import * as P from '../src/probe.js';
import { FARADAY as F, GAS_CONSTANT, EPS0, AVOGADRO } from '../src/constants.js';
import { semiconductor, SEMICONDUCTORS } from '../src/data.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;

test('𝓕_{1/2} and 𝓕_{−1/2} against mpmath\'s polylog (fixtures/fermi.py) from −40 to 60, and the inverse through them', () => {
  for (const l of readFileSync(new URL('./fixtures/fermi.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse)) {
    assert.ok(l.routes < 1e-20, `x ${l.x}: the fixture's two routes agree`);
    const a = Number(l.F12), b = Number(l.Fm12);
    assert.ok(Math.abs(fermiHalf(l.x) / a - 1) < 2e-14, `𝓕_{1/2}(${l.x}): ${fermiHalf(l.x)} vs ${a}`);
    assert.ok(Math.abs(fermiMinusHalf(l.x) / b - 1) < 2e-14, `𝓕_{−1/2}(${l.x}): ${fermiMinusHalf(l.x)} vs ${b}`);
    assert.ok(Math.abs(fermiHalfInverse(a) - l.x) <= 2e-14 * Math.max(1, Math.abs(l.x)), `𝓕⁻¹ at ${l.x}: ${fermiHalfInverse(a)}`);
  }
});

// the models' blocks as definition.js builds them
const Q = (F * F) / (78.3 * EPS0 * RT), lB = Q / (4 * Math.PI * AVOGADRO);
const MODELS = {
  'fermi-dirac': [1, 1, 46.5], 'fermi-dirac order 0': [2, 1, 5e3], lattice: [3, 3, 5000, 1000, 1000, 300],
  'redlich-kister': [4, 1, 3e4, 3e4, 2, -1.5, 0.4], 'debye-huckel': [5, 3, Q, lB, 4e-10, 1000, 1000, 1000, 1, -1, 2],
};

test('the models: K = ∂c/∂ζ by differences, symmetric, positive definite; ideal in the dilute limit; the laws\' slopes and duals', () => {
  const c = new Float64Array(16), K = new Float64Array(256), c2 = new Float64Array(16), K2 = new Float64Array(256);
  for (const [name, M] of Object.entries(MODELS)) {
    const m = M[1];
    for (let t = 0; t < 12; t++) {
      const z = Array.from({ length: m }, (_, a) => (name === 'debye-huckel' ? -7 + 0.4 * t - 0.1 * a : -9 + 1.3 * t - 0.7 * a));
      evaluate(M, z, c, K);
      for (let b = 0; b < m; b++) {
        const zp = [...z], zm = [...z], h = 1e-6; zp[b] += h; zm[b] -= h;
        evaluate(M, zp, c2, K2); const cp = c2.slice(0, m);
        evaluate(M, zm, c2, K2); const cm = c2.slice(0, m);
        evaluate(M, z, c, K);
        for (let a = 0; a < m; a++) {
          assert.ok(Math.abs((cp[a] - cm[a]) / (2 * h) - K[a * m + b]) <= 1e-8 * K[a * m + a], `${name} at ${z}: K[${a}][${b}]`);
          assert.ok(Math.abs(K[a * m + b] - K[b * m + a]) <= 1e-14 * K[a * m + a], `${name}: symmetric`);
        }
      }
      // positive definite: its leading minors (m ≤ 3)
      const k = (a, b) => K[a * m + b];
      assert.ok(k(0, 0) > 0 && (m < 2 || k(0, 0) * k(1, 1) - k(0, 1) ** 2 > 0), `${name}: positive definite at ${z}`);
    }
    // dilute: c → c_ref e^ζ (every species dilute together)
    // (Debye–Hückel's ln γ goes as √c: at ζ = −40 still −4e-9, at −80 below 1e-17)
    const z0 = name === 'debye-huckel' ? -80 : -40, z = Array(m).fill(z0);
    evaluate(M, z, c, K);
    const crefs = { 'fermi-dirac': [46.5], 'fermi-dirac order 0': [5e3], lattice: [1000, 1000, 300], 'redlich-kister': [3e4], 'debye-huckel': [1000, 1000, 1000] }[name];
    for (let a = 0; a < m; a++) assert.ok(Math.abs(c[a] / (crefs[a] * Math.exp(z0)) - 1) < 1e-12, `${name}: dilute`);
  }
  // the store's and SG's slopes against differences, their duals against the slopes; SG at a dilute
  // Fermi–Dirac species is sg's flux; consistent inputs (ζ_R − ζ_L = e − d), r·A ≥ 0
  const s = new Float64Array(8), s2 = new Float64Array(8);
  const p = [1e-3, 0, 1, ...MODELS['fermi-dirac']];
  for (const [zL, e, d] of [[-30, 0.3, -1.2], [2, -0.5, 3], [10, 1e-3, 0.4], [-3, 1.0, -20], [40, -2, 0.1]]) {
    const x = [zL, zL + e - d, e, d], N = sgStat.value(p, x, s);
    assert.ok(N * -e >= 0, `dissipative at ${x}`);
    if (zL < -20) assert.ok(Math.abs(N / sg.value([1e-3 * 46.5], x, s2) - 1) < 1e-12, 'dilute: sg\'s');
    sgStat.value(p, x, s);
    for (let q = 0; q < 4; q++) {
      const a = [...x], b = [...x], h = 1e-6; a[q] += h; b[q] -= h;
      const fd = (sgStat.value(p, a, s2) - sgStat.value(p, b, s2)) / (2 * h);
      assert.ok(Math.abs(fd - s[q]) <= 1e-6 * (Math.abs(fd) + Math.abs(N)) + 1e-300, `∂N/∂x${q} at ${x}: ${s[q]} vs ${fd}`);
    }
    const X = x.map((v, q) => dual.seed(new Float64Array(5), v, q)), o = new Float64Array(5);
    sgStat.dual(p, X, o);
    for (let q = 0; q < 4; q++) assert.ok(Math.abs(o[1 + q] - s[q]) <= 1e-15 * Math.abs(s[q]) + 1e-300, `sg dual ${q}`);
  }
  // a store's inverse (one-species models)
  // (on sites, past ζ ≈ 20 an amount can't carry 1 − x: the inverse is conditioned there, not wrong)
  for (const M of [MODELS['fermi-dirac'], MODELS['fermi-dirac order 0'], MODELS['redlich-kister']]) {
    for (const z of [-20, -1, 0.5, 6, M[0] === 4 ? 18 : 30]) {
      const pp = [2e-7, 0, ...M], amount = statStore.value(pp, [z], s);
      assert.ok(Math.abs(statStore.inverse(pp, amount) - z) <= 1e-9 * Math.max(1, Math.abs(z)), `inverse at ${z}`);
    }
  }
  // Redlich–Kister's convexity: the regular solution's Ω < 2RT exactly
  assert.ok(rkConvex([1.999]).least > 0 && rkConvex([2.001]).least <= 0, 'Ω = 2RT');
});

// An n⁺/n silicon junction, Sze & Ng's N_c and N_v (the band data: src/data.js); its doping in units of N_c
const NC = 2.8e25 / AVOGADRO, NV = 2.65e25 / AVOGADRO;
function junction({ ND1, ND2, fd = true, grid = { hmin: 1e-10, hmax: 2e-9 }, reverse = false } = {}) {
  const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
  const species = [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }];
  const regions = [{ material: 'si', length: 2e-7, fixedCharge: F * ND1 * NC }, { material: 'si', length: 2e-7, fixedCharge: F * ND2 * NC }];
  return {
    T: 300, species: reverse ? [...species].reverse() : species,
    materials: { si: { epsr: 11.7, species: { 'e-': { D: 3.6e-3, mu0: 0, cRef: NC }, 'h+': { D: 1.2e-3, mu0: 1.12 * F, cRef: NV } }, ...(fd && { statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'] }] }) } },
    regions, interfaces: [{ dipole: 0 }], contacts: { left: hold, right: hold }, grid,
  };
}

// The lattice's capacitance K_aa = c_a·(1 − θ_a) at saturation: 1 − θ_a summed from the bare sites and the
// others (c_a·(s − w_a)/s cancelled to 0 past a bare fraction of 1e-16, 1e-3 off at 1e-13: a full
// surface's capacitance 0, which the probe's convexity check refused on a face's H(ads) at μ° −91 RT).
// Langmuir with one species, K = c_max·e^ζ/(1 + e^ζ)² = c_max·θ·θ₀; with two, K_11 = c_max·θ₁(θ₀ + θ₂).
test('the lattice\'s capacitance keeps its digits at saturation: one species to ζ = 200, two with the second nearly full', () => {
  const c = new Float64Array(2), K = new Float64Array(4);
  for (const z of [5, 30, 37, 91, 200]) {
    evaluate(Float64Array.from([KIND.lattice, 1, 1e-5, 1e-5]), [z], c, K);
    const want = (1e-5 * Math.exp(-z)) / ((1 + Math.exp(-z)) * (1 + Math.exp(-z)));
    assert.ok(Math.abs(K[0] / want - 1) < 1e-14, `ζ ${z}: K ${K[0]} vs ${want}`);
  }
  // (θ₂ ≈ 1 − e^{−60}, θ₁ = e^{−40}·θ₂: K_11 = c_max·θ₁·(1 − θ₁) ≈ c_max·θ₁, the bare sites' share 1e-26 of it)
  evaluate(Float64Array.from([KIND.lattice, 2, 1, 1, 1]), [20, 60], c, K);
  const w1 = Math.exp(20), w2 = Math.exp(60), s = 1 + w1 + w2, th1 = w1 / s, th0 = 1 / s, th2 = w2 / s;
  assert.ok(Math.abs(K[0] / (th1 * (th0 + th2)) - 1) < 1e-14 && Math.abs(K[3] / (th2 * (th0 + th1)) - 1) < 1e-14, `K ${K[0]} ${K[3]}`);
});

test('a degenerate n⁺/n junction at equilibrium: μ̄ flat, V_bi from 𝓕_{1/2}⁻¹, on any grid (the mesh instrument: hmin × 10 and ÷ 10)', () => {
  const VT300 = (GAS_CONSTANT * 300) / F;
  for (const [ND1, ND2] of [[5, 0.01], [20, 0.5], [0.1, 0.001]]) {
    const want = VT300 * (fermiHalfInverse(ND1) - fermiHalfInverse(ND2));
    for (const hmin of [1e-9, 1e-10, 1e-11]) {
      const m = compile(junction({ ND1, ND2, grid: { hmin, hmax: 2e-9 } })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const sol = solution(m, s.state);
      assert.ok(sol.mu['e-'].every((v) => Math.abs(v) < 1e-9) && sol.mu['h+'].every((v) => Math.abs(v) < 1e-9), 'μ̄ flat');
      assert.ok(Math.abs(sol.phi[0] - sol.phi.at(-1) - want) < 1e-12, `N_D ${ND1}/${ND2} N_c, hmin ${hmin}: V_bi ${sol.phi[0] - sol.phi.at(-1)} vs ${want}`);
    }
    // (Boltzmann's, ln(N_D1/N_D2), is another number where N_D1 nears N_c)
    if (ND1 >= 1) assert.ok(Math.abs(VT300 * Math.log(ND1 / ND2) - want) > 1e-3);
  }
  // mirrored and reordered
  const ref = (() => { const m = compile(junction({ ND1: 5, ND2: 0.01 })); const s = solve(m, null); return solution(m, s.state).phi; })();
  const rev = compile(junction({ ND1: 5, ND2: 0.01, reverse: true })), sr = solve(rev, null);
  assert.ok(solution(rev, sr.state).phi.every((v, g) => Math.abs(v - ref[g]) < 1e-12), 'reordered');
});

// one neutral species in a slab under a model: held at x = 0 (its level), blocked at L
function slab(stat, { L = 1e-5, c = 600, D = 1e-9, cRef = 1000, n = 100 } = {}) {
  return {
    T, species: [{ name: 'A', z: 0, cRef }],
    materials: { m: { epsr: 0, species: { A: { D, mu0: 0 } }, statistics: [stat] } },
    regions: [{ material: 'm', length: L, c0: { A: c }, grid: { hmin: L / n, hmax: L / n } }],
    contacts: { left: { species: { A: { type: 'equilibrium', mu: NaN } }, phi: 'neutral' }, right: {} },
  };
}

test('a rate beside each equilibrium: a slab\'s slowest mode at D·c·∂ζ/∂c, the statistics\' thermodynamic factor, for the lattice gas, Fermi–Dirac and Redlich–Kister', () => {
  const D = 1e-9, L = 1e-5, c = 600, cases = [
    ['lattice', { type: 'lattice', species: ['A'], cMax: 1000 }, (x) => D / (1 - x)],
    ['fermi-dirac', { type: 'fermi-dirac', species: ['A'] }, null],
    ['redlich-kister', { type: 'redlich-kister', species: ['A'], cMax: 1000, A: [1.2 * RT, 0.5 * RT] }, null],
  ];
  const c1 = new Float64Array(4), K1 = new Float64Array(16);
  for (const [name, stat, Dc] of cases) {
    const d = slab(stat);
    // the held level: the model's ζ at c (its store's inverse), μ = RT·ζ (μ° = 0)
    const m0 = compile({ ...d, contacts: { left: { species: { A: { type: 'equilibrium', mu: 0 } }, phi: 'neutral' }, right: {} } });
    const st = m0.layout.stores.find((x) => x.id === 'amount@50:0'), zeta = st.law.inverse(st.params, c * st.measure);
    d.contacts.left.species.A.mu = RT * zeta;
    const m = compile(d), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    none(P.derivatives(m), `${name}: derivatives`);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, `${name}: ${kind}`);
    const M = st.params.slice(2);
    evaluate(M, [zeta], c1, K1);
    const Dchem = Dc ? Dc(c / 1000) : (D * c1[0]) / K1[0];
    const want = (Math.PI ** 2 * Dchem) / (4 * L * L), sm = stability(m, s.state, { modes: 2 });
    assert.equal(sm.verdict, 'stable');
    assert.ok(Math.abs(-sm.modes[0].lambda.re / want - 1) < 1e-4, `${name}: slowest ${-sm.modes[0].lambda.re} vs ${want}`);
  }
});

test('Debye–Hückel: γ± against its closed form; the fold of the limiting law where it should be, just outside a solve, just inside a refusal by name; its salt\'s rate', () => {
  const salt = (zeta, { a = 0, n = 50, Dp = 1e-9, Dm = 2e-9 } = {}) => {
    const bath = { terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: VT * zeta }, 'Cl-': { type: 'equilibrium', offset: -VT * zeta } } };
    return {
      T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
      materials: { w: { epsr: 0, species: { 'Na+': { D: Dp, mu0: 0 }, 'Cl-': { D: Dm, mu0: 0 } }, statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], epsr: 78.3, a }] } },
      regions: [{ material: 'w', length: 1e-6, c0: { 'Na+': 100, 'Cl-': 100 }, grid: { hmin: 1e-6 / n, hmax: 1e-6 / n } }],
      contacts: { left: bath, right: {} },
    };
  };
  // γ± at the bath's level: c = c_ref·e^ζ/γ, ln γ = −ℓ_Bκ/(2(1 + κa)) with κ² = 2Qc, solved here by bisection
  for (const [zeta, a] of [[-6, 0], [-3, 4e-10], [-1.5, 0], [-1, 3e-10]]) {
    const m = compile(salt(zeta, { a })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const ws = solution(m, s.state).workspace, st = m.layout.stores.find((x) => x.id === 'amount@10:0'), cc = ws.amount[st.index] / st.measure;
    const lng = (cv) => { const k = Math.sqrt(2 * Q * cv); return (-lB * k) / (2 * (1 + k * a)); };
    // (below the limiting law's fold, c = 8/(Qℓ_B²), where ln c + ln γ turns back; with a > 0 it is monotone)
    let lo = 0, hi = a === 0 ? 8 / (Q * lB * lB) : 1e5;
    for (let k = 0; k < 200; k++) { const mid = 0.5 * (lo + hi); if (Math.log(mid / 1000) + lng(mid) < zeta) lo = mid; else hi = mid; }
    assert.ok(Math.abs(cc / lo - 1) < 1e-12, `ζ ${zeta}, a ${a}: c ${cc} vs ${lo}`);
  }
  // the fold, a = 0: ζ_fold = ln(8/(Q ℓ_B² c_ref)) − 2
  const fold = Math.log(8 / (Q * lB * lB * 1000)) - 2;
  const outside = compile(salt(fold - 2e-3)), so = solve(outside, null);
  assert.ok(so.ok, so.reason);
  assert.equal(stability(outside, so.state, { modes: 2 }).verdict, 'stable');
  assert.throws(() => { const r = solve(compile(salt(fold + 2e-3)), null); if (!r.ok) throw new Error(r.reason); }, /no composition at ζ = .* on Debye–Hückel's dilute branch at the cold start's levels: past its fold there .* Either the device's own levels are past it/);
  // the fold's margin is the one conditions.js states (DH_MARGIN 1e-6), not the fixed point's reach:
  // Δ/2κ = 1 − ℓ_Bκ/4 for a 1:1 salt at a = 0, from 0.5 down to 1e-6 (κ = r·κ_fold, κ_fold = 4/ℓ_B);
  // a state 1e-6 in ζ short of the fold (margin 1e-3) solves, and one past it has no κ. (The fixed
  // point stopped at 400 rounds: NaN from a margin of 0.01, 2825 of 2883 mol/m³, refused as past the
  // fold: the ports review's finding 8.)
  const Mdh = Float64Array.from([KIND.debyeHuckel, 2, Q, lB, 0, 1000, 1000, 1, -1]);
  for (const r of [0.5, 0.99, 0.999, 0.9999, 0.99999, 0.999999]) {
    const kap = (r * 4) / lB, cv = (kap * kap) / (2 * Q), z = Math.log(cv / 1000) - (lB * kap) / 2, want = 1 - (lB * kap) / 4;
    const got = dhMargin(Mdh, [z, z]);
    assert.ok(Math.abs(got / want - 1) < 1e-3, `κ/κ_fold ${r}: margin ${got}, closed form ${want}`);
  }
  for (const d of [1e-12, 1e-6, 0.05]) assert.ok(Number.isNaN(dhMargin(Mdh, [fold + d, fold + d])), `past the fold by ${d}`);
  const near = solve(compile(salt(fold - 1e-6)), null);
  assert.ok(near.ok, `1e-6 short of the fold: ${near.reason}`);
  // its salt's rate: D_amb·(1 + ∂ln γ±/∂ln c) at the bath's c, the slowest mode π²D/(4L²) (a = 4 Å)
  const a = 4e-10, zeta = -2.5, m = compile(salt(zeta, { a, n: 100 })), s = solve(m, null);
  const st = m.layout.stores.find((x) => x.id === 'amount@50:0'), c = solution(m, s.state).workspace.amount[st.index] / st.measure;
  const k = Math.sqrt(2 * Q * c), tf = 1 - (lB * (k / 2)) / (2 * (1 + k * a) ** 2), Damb = (2 * 1e-9 * 2e-9) / 3e-9;
  const want = (Math.PI ** 2 * Damb * tf) / (4 * 1e-12), sm = stability(m, s.state, { modes: 2 });
  assert.ok(Math.abs(-sm.modes[0].lambda.re / want - 1) < 1e-4, `salt mode ${-sm.modes[0].lambda.re} vs ${want} (thermodynamic factor ${tf})`);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
});

test('the generalised Einstein relation, two routes to one current: a species held at ζ_L and ζ_R carries N = (D/L)∫c dζ (the pressure\'s difference): exact on any grid for the lattice gas, second order for Fermi–Dirac and Redlich–Kister', () => {
  // (N = −(Dc/RT)∂μ/∂x with μ = RT ζ, constant D and N: dx = −(D/N) c dζ, so N·L = D·[P(ζ_L) − P(ζ_R)],
  // P = ∫c dζ, here by Simpson's rule on the model's own c(ζ), independent of the flux's discretisation)
  const D = 1e-9, L = 1e-5, c1 = new Float64Array(4), K1 = new Float64Array(16);
  for (const stat of [{ type: 'lattice', species: ['A'], cMax: 1000 }, { type: 'fermi-dirac', species: ['A'] }, { type: 'redlich-kister', species: ['A'], cMax: 1000, A: [1.2 * RT, 0.5 * RT] }]) {
    const zL = 1.5, zR = -2;
    const errs = [20, 80, 320].map((n) => {
      const d = slab(stat, { n });
      d.contacts = { left: { species: { A: { type: 'equilibrium', mu: RT * zL } }, phi: 'neutral' }, right: { species: { A: { type: 'equilibrium', mu: RT * zR } }, phi: 'neutral' } };
      const m = compile(d), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const M = m.layout.stores.find((x) => x.id === 'amount@5:0').params.slice(2);
      const N = solution(m, s.state).supply.find((x) => x.key === 'eta@0:0').value;
      let P = 0;
      const k = 4000, hz = (zL - zR) / k, c = (z) => (evaluate(M, [z], c1, K1), c1[0]);
      for (let j = 0; j <= k; j++) P += (j === 0 || j === k ? 1 : j % 2 ? 4 : 2) * c(zR + j * hz);
      P *= hz / 3;
      return Math.abs(N / ((D / L) * P) - 1);
    });
    // (a lattice gas of one species with no field along it is exact on any grid, as 1.x's docs say:
    // its excess's drift is the one Scharfetter–Gummel integrates exactly; the others second order)
    if (stat.type === 'lattice') assert.ok(errs.every((e) => e < 1e-13), `lattice: exact, ${errs}`);
    else assert.ok(errs[2] < 1e-5 && errs[1] < errs[0] / 10 && errs[2] < errs[1] / 10, `${stat.type}: second order, ${errs}`);
  }
});

test('Debye–Hückel in a concentration cell: 100 | 10 mM NaCl between Cl⁻-reversible baths at no current reads 2t₊V_T[ln(c₁/c₂) + ln γ₁ − ln γ₂], the limiting law\'s 5 mV from the ideal; second order in h (the mesh instrument)', () => {
  // (ε = 0, D₊ 1.334e-9, D₋ 2.032e-9, t₊ = D₊/(D₊ + D₋) constant; each bath at its c: ζ = ln(c/c_ref) + ln γ(c),
  // Cl⁻ the terminal at offset 0, Na⁺ at 2V_Tζ, so the bath fixes the salt's level alone)
  const lng = (c, a) => { const k = Math.sqrt(2 * Q * c); return (-lB * k) / (2 * (1 + k * a)); };
  const tp = 1.334 / (1.334 + 2.032);
  for (const a of [4e-10, 0]) {
    const want = 2 * tp * VT * (Math.log(10) + lng(100, a) - lng(10, a));
    const errs = [1e-6, 1e-7, 1e-8].map((h) => {
      const bath = (c, extra) => ({ terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: 2 * VT * (Math.log(c / 1000) + lng(c, a)) }, 'Cl-': { type: 'equilibrium', offset: 0 } }, ...extra });
      const m = compile({ T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
        materials: { w: { epsr: 0, species: { 'Na+': { D: 1.334e-9, mu0: 0 }, 'Cl-': { D: 2.032e-9, mu0: 0 } }, statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], epsr: 78.3, a }] } },
        regions: [{ material: 'w', length: 1e-5, c0: { 'Na+': 50, 'Cl-': 50 }, grid: { hmin: h, hmax: h } }],
        contacts: { left: bath(100, { V: 0 }), right: bath(10, { I: 0 }) } });
      const s = solve(m, null);
      assert.ok(s.ok, s.reason);
      return Math.abs(solution(m, s.state).terminals.right.V / want - 1);
    });
    assert.ok(errs[2] < 1e-6 && errs[1] < errs[0] / 50 && errs[2] < errs[1] / 50, `a ${a}: ${errs}`);
    assert.ok(Math.abs(want - 2 * tp * VT * Math.log(10)) > (a === 0 ? 5e-3 : 3e-3), 'the activities show');
  }
});

test('a degenerate n⁺p silicon diode (N_D = 5 N_c, Fermi–Dirac for both carriers): its current from 0.1 to 0.3 V against an independent BVP (fixtures/diode_fd.py, scipy\'s collocation), and under Boltzmann statistics another current', () => {
  // (the BVP's doping, N(x) = (N_D − N_A)/2 − (N_D + N_A)/2·tanh((x − 0.2 µm)/1 nm), given here as a
  // fixed-charge profile; silicon at 300 K from src/data.js; mass action k = 1e7 m³/(mol·s), its
  // prefactor k·n·p in concentrations and its affinity from the levels (as the kinetics are; until 30
  // Nov the fixture and driftlet both had k·N_cN_v·e^{ζ_n+ζ_p}, activities; the change moves the
  // BVP's current by −2.1e-5, below this test's offset, so statistics-seams.test.js's rates are what
  // see it); ohmic contacts. What's between them is this grid's h² error at the p side's depletion
  // edge, where the cells have the size the ratio gives them, (1.03 − 1) of the way from the
  // junction, whatever hmin and hmax: 4.7e-5 to 3.4e-5. On the grid twice as fine everywhere it is a
  // quarter, and the two grids' limit is the BVP's)
  const si = semiconductor('Si', { T: 300 }), Nc = si.materials.Si.species['e-'].cRef, NA = 1e17 * 1e6 / AVOGADRO, ND = 5 * Nc;
  const xs = [], vs = [];
  for (let k = -4000; k <= 4000; k++) { const x = 0.2e-6 + k * 5e-12; xs.push(x); vs.push(F * (0.5 * (ND - NA) - 0.5 * (ND + NA) * Math.tanh((x - 0.2e-6) / 1e-9))); }
  const prof = { x: xs, values: vs }, hold = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  const device = (V, fd = true, f = 1) => {
    const mats = structuredClone(si.materials);
    if (fd) mats.Si.statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];
    return { T: 300, species: si.species, materials: mats, regions: [{ material: 'Si', length: 0.2e-6, fixedCharge: prof }, { material: 'Si', length: 1e-6, fixedCharge: prof }],
      interfaces: [{ dipole: 0 }], contacts: { left: hold(0), right: hold(V) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e7 } }], grid: { hmin: 2e-11 / f, hmax: 1e-8 / f, ratio: 1.03 ** (1 / f) } };
  };
  const I = (d) => { const m = compile(d), s = solve(m, null); assert.ok(s.ok, s.reason); return solution(m, s.state).terminals.right.current; };
  for (const r of readFileSync(new URL('./fixtures/diode_fd.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse)) {
    assert.ok(r.Jspread < 1e-12 && Math.abs(r.NvCm3 / SEMICONDUCTORS.Si.Nv - 1) < 1e-12, 'the fixture: its current constant through it, its N_v data.js\'s');
    const J = I(device(r.V));
    assert.ok(Math.abs(J / r.J - 1) < 1e-4, `${r.V} V: ${J} vs the BVP's ${r.J}`);
    // (Boltzmann's: 2.1e-3 more at 0.3 V, the n⁺ side's hole injection, a small share of the current
    // there, which electrons into the p side carry; 20 times the tolerance, 60 times the offset)
    if (r.V !== 0.3) continue;
    assert.ok(Math.abs(I(device(r.V, false)) / J - 1) > 1e-3, 'Boltzmann statistics give another current');
    const J2 = I(device(r.V, true, 2)), off = J / r.J - 1, limit = (4 * J2 - J) / 3;
    assert.ok(Math.abs(off / (J2 / r.J - 1) - 4) < 0.05 && Math.abs(limit / r.J - 1) < 1e-7, `${off} on this grid, ${J2 / r.J - 1} on one twice as fine, their limit ${limit / r.J - 1} off`);
  }
});

test('statistics through the probes on shared models (a three-ion lattice, Debye–Hückel); mirrored and reordered the same state', () => {
  const salt = (stat, order = [0, 1, 2]) => {
    const ions = [['Na+', 1, 100, 1e-9], ['Cl-', -1, 120, 2e-9], ['Ca2+', 2, 10, 0.8e-9]], pick = order.map((k) => ions[k]);
    return {
      T, species: pick.map(([name, z]) => ({ name, z, cRef: 1000 })),
      materials: { w: { epsr: 0, species: Object.fromEntries(pick.map(([name, , , D]) => [name, { D, mu0: 0 }])), statistics: [stat] } },
      regions: [{ material: 'w', length: 1e-6, c0: Object.fromEntries(pick.map(([name, , c]) => [name, c])), grid: { hmin: 5e-8, hmax: 5e-8 } }],
      contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: Object.fromEntries(pick.map(([name, z, c]) => [name, { type: 'equilibrium', offset: (VT / z) * Math.log(c / 1000) }])) }, right: {} },
    };
  };
  for (const stat of [{ type: 'lattice', species: ['Na+', 'Cl-', 'Ca2+'], cMax: 3000 }, { type: 'debye-huckel', species: ['Na+', 'Cl-', 'Ca2+'], epsr: 78.3, a: 4e-10 }]) {
    const d = salt(stat), m = compile(d);
    none(P.derivatives(m), `${stat.type}: derivatives`);
    none(P.electricalGauge(m), `${stat.type}: electrical gauge`);
    none(P.chemicalGauge(d, [0.3, -0.2, 0.7]), `${stat.type}: chemical gauge`);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, `${stat.type}: ${kind}`);
    const s = solve(m, null), r = solve(compile(salt({ ...stat, species: ['Ca2+', 'Na+', 'Cl-'] }, [2, 0, 1])), null);
    assert.ok(s.ok && r.ok, s.reason ?? r.reason);
    const cNa = (mm, st) => { const x = mm.layout.stores.find((q) => q.id === `amount@7:${mm.spec.speciesIndex.get('Na+')}`); return solution(mm, st).workspace.amount[x.index]; };
    assert.ok(Math.abs(cNa(m, s.state) / cNa(compile(salt({ ...stat, species: ['Ca2+', 'Na+', 'Cl-'] }, [2, 0, 1])), r.state) - 1) < 1e-12, `${stat.type}: reordered`);
  }
});

test('statistics: their spelling, and what is refused by name', () => {
  const d = (stat, mat = {}) => { const x = slab(stat); x.contacts.left.species.A.mu = 0; Object.assign(x.materials.m, mat); return x; };
  refuses(d({ type: 'redlich-kister', species: ['A'], cMax: 1000, A: [2.01 * RT] }), /not convex near x = 0\.500 .* a miscibility gap, Ω ≥ 2RT for a regular solution\)\. With μ̄ the unknown/);
  refuses(d({ type: 'insertion', species: ['A'] }), /'insertion' is a host's here/);
  refuses(d({ type: 'custom', species: ['A'] }), /'custom' statistics \(a function\) aren't data: planned/);
  refuses(d({ type: 'fermi-dirac', species: ['A'], order: 1 }), /order: 1\/2 \(a 3D band\) or 0 \(2D\)/);
  refuses(d({ type: 'debye-huckel', species: ['A'], epsr: 78 }), /'A' is neutral; Debye–Hückel's activity coefficients are an ion's/);
  refuses(d({ type: 'lattice', species: ['B'], cMax: 1 }), /unknown species "B"/);
  refuses(d({ type: 'lattice', species: ['A'] }), /cMax \(sites, mol\/m³\) must be a positive number/);
  const two = d({ type: 'lattice', species: ['A'], cMax: 1000 }); two.materials.m.statistics.push({ type: 'fermi-dirac', species: ['A'] });
  refuses(two, /'A' is in two models/);
});
