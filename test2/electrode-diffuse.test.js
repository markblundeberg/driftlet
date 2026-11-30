// A conductor's face beside a strictly neutral (ε = 0) electrolyte (Wave 2B): metal | Stern gap |
// the electrolyte's plane, its diffuse layer an exact Gouy–Chapman isotherm there (src2/diffuse.js),
// and Butler–Volmer read at that plane: Frumkin's correction. Each against a closed form, and
// against the same cell with its layer resolved on the grid (ε = 78.3, fine cells).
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
import { checkConsistency } from './consistency.js';
import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src2/constants.js';
import { metal, held } from './electrode-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const T = 298.15, RT = Rg * T, f = F / RT, EPSR = 78.3, eps = EPSR * EPS0;
const ANALYTIC = { hmin: 5e-8, hmax: 1e-7, ratio: 1.2 }, RESOLVED = { hmin: 5e-11, hmax: 5e-9, ratio: 1.05 };

// Pt | NaCl | Pt, each face capacitive (C, zeroCharge) and blocking: the salt strictly neutral with
// an analytic layer on each face's plane, or resolved (ε = 78.3) on the grid
export function gcsCell(V, { analytic = true, C = 0.2, zc = 0.1, c0 = 10, L = 1e-6, grid, mirrored = false, permuted = false } = {}) {
  const species = [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }];
  return {
    T, species: permuted ? [...species].reverse() : species,
    materials: { water: { epsr: analytic ? 0 : EPSR, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: { 'Na+': c0, 'Cl-': c0 } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [0, 1].map(() => ({ phi: { type: 'capacitive', C }, zeroCharge: zc, ...(analytic && { diffuse: { epsr: EPSR } }) })),
    contacts: mirrored ? { left: held({ V }), right: held() } : { left: held(), right: held({ V }) },
    grid: grid ?? (analytic ? ANALYTIC : RESOLVED),
  };
}
const mid = (m) => (m.spec.grid.regionStart[1] + m.spec.grid.regionEnd[1]) >> 1;
const conc = (m, sol, name, k) => {
  const i = m.spec.speciesIndex.get(name), mat = m.spec.materials[m.spec.regions[m.spec.grid.nodeRegion[k]].material];
  return mat.cRef[i] * Math.exp((sol.mu[name][k] - m.spec.species[i].z * F * sol.phi[k] - mat.mu0[i]) / RT);
};
// Stern and Grahame in series for a 1:1 salt at bulk c: C·(E − φ2) = √(8εRTc)·sinh(fφ2/2), E the
// face's drop from its zero charge; returns the metal's charge and the differential capacitance
function gcs(E, c, C = 0.2) {
  const g = (p) => Math.sqrt(8 * eps * RT * c) * Math.sinh((f * p) / 2);
  let lo = -3, hi = 3;
  for (let k = 0; k < 200; k++) { const p = (lo + hi) / 2; if (C * (E - p) - g(p) > 0) lo = p; else hi = p; }
  const p = (lo + hi) / 2, Cd = Math.sqrt(8 * eps * RT * c) * (f / 2) * Math.cosh((f * p) / 2);
  return { q: g(p), phi2: p, Cdl: 1 / (1 / C + 1 / Cd) };
}

test('a conductor\'s face beside an ε = 0 electrolyte takes a diffuse layer on its plane, and needs one; a resolved electrolyte takes none', () => {
  const d = gcsCell(0.1);
  assert.throws(() => compile({ ...d, interfaces: d.interfaces.map(({ diffuse, ...x }) => x) }), (e) => e instanceof SliceError && /its electrolyte is strictly neutral \(ε = 0\), so its countercharge needs a diffuse layer: give diffuse: \{ epsr \}/.test(e.message));
  const r = gcsCell(0.1, { analytic: false });
  assert.throws(() => compile({ ...r, interfaces: r.interfaces.map((x) => ({ ...x, diffuse: { epsr: EPSR } })) }), (e) => e instanceof SliceError && /a diffuse layer is a strictly neutral \(ε = 0\) electrolyte's; 'water' \(ε > 0\) resolves its own/.test(e.message));
  // (an inner plane, an adsorbate's IHP, is a membrane face's for now: refused beside a conductor)
  assert.throws(() => compile({ ...d, interfaces: d.interfaces.map((x) => ({ ...x, inner: { right: { C: 0.5, adsorbates: {} } } })) }), (e) => e instanceof SliceError && /\.inner: /.test(e.message));
  const m = compile(d);
  assert.deepEqual(m.spec.faces[0].planes.map((p) => [p.name, !!p.diffuse]), [['metal', false], ['edge', true]]);
  assert.equal(m.layers.length, 2, 'one layer on each face');
});

test('Gouy–Chapman–Stern at the blocking metal electrode: the analytic face is the closed form, and the resolved face agrees to its grid error', () => {
  // The analytic face is the model: Stern C in series with the Gouy–Chapman layer, at the bulk the
  // cell's layers leave (they take up salt: 1% of it at 0.3 V across this 1 µm cell). Each face sits
  // at ±V/2 from its zero charge (a symmetric salt, a blocking cell: σ_left = −σ_right).
  for (const V of [0.01, 0.1, 0.3]) {
    const states = [true, false].map((analytic) => {
      const m = compile(gcsCell(V, { analytic })), s = solve(m, null);
      assert.ok(s.ok, `${analytic ? 'analytic' : 'resolved'}, ${V} V: ${s.reason}`);
      const sol = solution(m, s.state);
      return { m, sol, q: sol.electrodes[1].charge, c: conc(m, sol, 'Na+', mid(m)) };
    });
    const [a, r] = states, closed = gcs(V / 2, a.c);
    near(a.q, closed.q, 1e-12, `${V} V: the analytic face's charge, Stern and Grahame`);
    near(a.sol.electrodes[0].charge, -a.q, 1e-12, `${V} V: and the left face's, its opposite`);
    near(r.q, a.q, 3e-4, `${V} V: the resolved face's (hmin 5e-11, ratio 1.05: its grid error)`);
    assert.equal(a.sol.electrodes[1].resolution, 0, 'an analytic layer has no cell to resolve');
  }
  // the cell's differential capacitance dσ/dV (each face moving by dV/2, its bulk with it)
  const at = (V, analytic) => { const m = compile(gcsCell(V, { analytic })), sol = solution(m, solve(m, null).state); return { q: sol.electrodes[1].charge, closed: gcs(V / 2, conc(m, sol, 'Na+', mid(m))).q }; };
  for (const V of [0.01, 0.3]) {
    const dV = 1e-3, [ap, am, rp, rm] = [at(V + dV, true), at(V - dV, true), at(V + dV, false), at(V - dV, false)];
    const Ca = (ap.q - am.q) / (2 * dV), Cr = (rp.q - rm.q) / (2 * dV);
    near(Ca, (ap.closed - am.closed) / (2 * dV), 1e-9, `${V} V: the analytic capacitance, the closed form's`);
    near(Cr, Ca, 5e-4, `${V} V: resolved against analytic`);
  }
});

test('the blocking electrode\'s admittance two ways, up to where the resolved salt\'s own displacement and layer dynamics enter', () => {
  // At zero charge (zeroCharge 0, V = 0) the analytic cell is exactly R_s + 2/(iωC_dl): the bulk a
  // resistor L/κ, each layer an equilibrium capacitance. The resolved cell differs by construction
  // where its salt's ε carries displacement (ω ~ κ/ε = 1.1e8 rad/s) and its layer charges by
  // diffusion (ω ~ D/λ_D² = 1.1e8 rad/s): compared up to 1e5 rad/s, three decades below. There its
  // Re Y is lower by ~3λ_D/L: its layer has a thickness, which the analytic one (on its plane) doesn't,
  // and the bulk resistor it charges through is shorter by it (0.89% at L = 1 µm, 0.065% at 10 µm).
  const omegas = [1, 1e3, 1e5], c0 = 10, L = 1e-6, C = 0.2;
  const Z = (analytic) => { const m = compile(gcsCell(0, { analytic, zc: 0 })), s = solve(m, null); assert.ok(s.ok, s.reason); const z = impedance(m, s.state, { terminals: ['right'], omegas }); assert.ok(z.ok, z.reason); return z; };
  const za = Z(true), zr = Z(false);
  const kappa = (F * F / RT) * 1e-9 * 2 * c0, Rs = L / kappa + 2e-6 / 9.523809523809524e6, Cd = Math.sqrt(8 * eps * RT * c0) * (f / 2), Cc = 1 / (2 / C + 2 / Cd);
  omegas.forEach((w, k) => {
    const re = Rs, im = -1 / (w * Cc), d = re * re + im * im;
    near(za.Y.re[k], re / d, 1e-12, `ω ${w}: Re Y, analytic`);
    near(za.Y.im[k], -im / d, 1e-12, `ω ${w}: Im Y, analytic`);
    near(zr.Y.im[k], za.Y.im[k], 3e-4, `ω ${w}: Im Y, resolved`);
    const gap = 1 - zr.Y.re[k] / za.Y.re[k];
    assert.ok(gap > 0.006 && gap < 0.012, `ω ${w}: Re Y, resolved below analytic by ${gap} (3λ_D/L = 0.0091)`);
  });
});

test('the analytic electrode through every driver: impedance, stability, a jump (no impulse: an ε = 0 bulk has no geometric capacitor) charging at R_s·C, branch, and the consistency harness', () => {
  const m = compile(gcsCell(0.1)), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const st = stability(m, s.state, { modes: 2 });
  assert.ok(st.ok && st.modes.every((q) => q.lambda.re < 0), st.reason ?? JSON.stringify(st.modes));
  // a 10 mV jump: the layers can't charge at once through the bulk, so nothing passes at the jump,
  // and the first current is ΔV/R_s; it settles on the steady plate at 0.11 V
  const a = advance(m, s.state, { V: { right: 0.11 } }, { t1: 1e-9 });
  assert.ok(a.ok, a.reason);
  for (const x of Object.values(a.state.impulses?.[0]?.terminals ?? {})) assert.ok(Math.abs(x.charge) < 1e-15, `impulse ${x.charge}`);
  const c = conc(m, solution(m, s.state), 'Na+', mid(m)), Rs = 1e-6 / ((F * F / RT) * 1e-9 * 2 * c);
  near(a.state.terminals.right.current, 0.01 / Rs, 2e-3, 'the first current, ΔV/R_s');
  const later = advance(m, a.state, { V: { right: 0.11 } }, { t1: 1e-3 }), steady = solve(m, s.state, { V: { right: 0.11 } });
  assert.ok(later.ok && steady.ok, later.reason ?? steady.reason);
  near(solution(m, later.state).electrodes[1].charge, solution(m, steady.state).electrodes[1].charge, 1e-7, 'charged to the steady plate');
  const cold = advance(m, null, { V: { right: 0.1 } }, { t1: 1e-6 });
  assert.ok(cold.ok, `a cold start: ${cold.reason}`);
  const b = branch(m, s.state, { terminal: 'right', to: 0.3 });
  assert.ok(b.ok, b.reason);
  near(solution(m, solve(m, s.state, { V: { right: 0.3 } }).state).terminals.right.V, b.points.at(-1).V, 1e-12, 'branch reaches 0.3 V');
  const r = checkConsistency(m, s.state, { terminal: 'right' });
  assert.ok(r.ok, r.checks.map((x) => `${x.name}: ${x.pass} ${x.note ?? ''}`).join('\n'));
  for (const k of ['derivatives', 'electricalGauge', 'storage']) assert.deepEqual(P[k](m), [], k);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 2 }))) assert.deepEqual(v.violations, [], kind);
  assert.deepEqual(P.chemicalGauge(gcsCell(0.1), [0.3, -0.2, 0.5], { samples: 2 }), []);
});

test('mirror and permutation of the analytic electrode: the same charges', () => {
  const q = (o) => { const m = compile(gcsCell(0.2, o)); return solution(m, solve(m, null).state).electrodes.map((e) => e.charge); };
  const base = q({}), mir = q({ mirrored: true }), per = q({ permuted: true });
  near(mir[0], base[1], 1e-10, 'mirrored'); near(mir[1], base[0], 1e-10, 'mirrored');
  near(per[0], base[0], 1e-12, 'permuted'); near(per[1], base[1], 1e-12, 'permuted');
  // and Frumkin's cell: its working electrode on the right, its species reversed
  const I = (o, side) => { const m = compile(frumkinCell(-0.1, o)), s = solve(m, null); assert.ok(s.ok, s.reason); return solution(m, s.state).terminals[side].current; };
  const Ib = I({}, 'left');
  near(I({ mirrored: true }, 'right'), Ib, 1e-9, 'Frumkin, mirrored');
  near(I({ permuted: true }, 'left'), Ib, 1e-12, 'Frumkin, permuted');
});

// Fe³⁺/Fe²⁺ (0.1 mol/m³ each) in 1 mM NaCl, Pt | water | Pt: the working face's zeroCharge −0.2 V
// charges it positive, the counter's k0 a million times the working one's
import { feSpecies } from './electrode-fixtures.js';
export function frumkinCell(V, { k0 = 1e-5, alpha = 0.4, c = 0.1, salt = 1, C = 0.2, zc = -0.2, analytic = true, grid, mirrored = false, permuted = false } = {}) {
  const face = (k) => ({ phi: { type: 'capacitive', C }, zeroCharge: zc, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: k, alpha }], ...(analytic && { diffuse: { epsr: EPSR } }) });
  const sp = { D: 1e-7, mu0: 0 };
  const faces = [face(k0), face(k0 * 1e6)];
  return { T, species: permuted ? [...feSpecies()].reverse() : feSpecies(), materials: { water: { epsr: analytic ? 0 : EPSR, species: { 'Fe3+': sp, 'Fe2+': sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 1e-6, c0: { 'Fe3+': c, 'Fe2+': c, 'Na+': salt, 'Cl-': salt + 5 * c } }, { material: 'Pt', length: 1e-6 }],
    interfaces: mirrored ? faces.reverse() : faces, contacts: mirrored ? { left: held(), right: held({ V }) } : { left: held({ V }), right: held() },
    grid: grid ?? (analytic ? ANALYTIC : { hmin: 2e-11, hmax: 5e-9, ratio: 1.05 }) };
}

test('Frumkin\'s correction: Butler–Volmer at the outer plane, against an independent solve of Stern, multi-ion Grahame and Butler–Volmer, at low salt where it is large', () => {
  // The independent solve reads the working face's edge node alone (its bulk c and φ, the Fermi
  // level): the plane's drop φ2 from C·(E − zeroCharge − φ2) = −q(φ2), q the multi-ion Grahame charge
  // −sign(φ2)·√(2εRT Σ c_i(e^{−z_i fφ2} − 1)); then r = k0·(c_ox,s/c_ref)^{1−α}(c_red,s/c_ref)^α
  // ·(e^{αa} − e^{−(1−α)a}), c_s = c·e^{−z fφ2}, a = ln(c_ox/c_red) − f·E (μ° equal), I = −F·r
  const k0 = 1e-5, alpha = 0.4, C = 0.2, zc = -0.2, z = [3, 2, 1, -1], names = ['Fe3+', 'Fe2+', 'Na+', 'Cl-'];
  for (const V of [-0.1, -0.05, 0.05, 0.1]) {
    const m = compile(frumkinCell(V)), s = solve(m, null);
    assert.ok(s.ok, `${V} V: ${s.reason}`);
    const sol = solution(m, s.state), E0 = m.spec.grid.regionStart[1], c = names.map((n) => conc(m, sol, n, E0));
    const E = sol.mu['e-'][m.spec.grid.regionEnd[0]] / -F - sol.phi[E0];
    const q = (p) => -Math.sign(p) * Math.sqrt(Math.max(0, 2 * eps * RT * c.reduce((t, ci, i) => t + ci * Math.expm1(-z[i] * f * p), 0)));
    let lo = -2, hi = 2;
    for (let k = 0; k < 300; k++) { const p = (lo + hi) / 2; if (C * (E - zc - p) + q(p) > 0) lo = p; else hi = p; }
    const p2 = (lo + hi) / 2, a = Math.log(c[0] / c[1]) - f * E;
    const rate = (ox, red) => k0 * (ox / 1000) ** (1 - alpha) * (red / 1000) ** alpha * Math.exp(-(1 - alpha) * a) * Math.expm1(a);
    const I = -F * rate(c[0] * Math.exp(-3 * f * p2), c[1] * Math.exp(-2 * f * p2)), plain = -F * rate(c[0], c[1]);
    near(sol.terminals.left.current, I, 1e-12, `${V} V: the current, Frumkin's`);
    assert.ok(Math.abs(Math.log(I / plain)) > 0.8, `${V} V: the correction is large here, ×${I / plain}`);
    // the same cell with its layer resolved (ε = 78.3, hmin 2e-11): Frumkin from the grid itself
    const mr = compile(frumkinCell(V, { analytic: false })), sr = solve(mr, null);
    assert.ok(sr.ok, sr.reason);
    near(solution(mr, sr.state).terminals.left.current, I, 2e-3, `${V} V: the resolved cell's current`);
  }
});

// 1.x's Fe³⁺/Fe²⁺ thin-layer cell (electrode-fixtures.js feSpec) with its water strictly neutral and
// an analytic layer (ε = 78.3) on each face's plane
import { feSpec } from './electrode-fixtures.js';
function feAnalytic(V, grid = { hmin: 1e-8, hmax: 1e-7, ratio: 1.1 }, Dscale = 1) {
  const d = feSpec({ V });
  d.materials.water = { ...d.materials.water, epsr: 0, species: Object.fromEntries(Object.entries(d.materials.water.species).map(([n, sp]) => [n, { ...sp, D: sp.D * Dscale }])) };
  d.interfaces = d.interfaces.map((x) => ({ ...x, diffuse: { epsr: EPSR } }));
  d.grid = grid;
  return d;
}
const sweep = (m, Vs) => { let state = null; return Vs.map((V) => { const r = solve(m, state, { V: { right: V } }); assert.ok(r.ok, `${V} V: ${r.reason}`); state = r.state; return solution(m, state).terminals.right.current; }); };

test('the Fe³⁺/Fe²⁺ fold two ways: the analytic layer agrees at low current and has no fold; the fold is Fe²⁺\'s transport across the anode\'s layer, which an isotherm leaves out', () => {
  // The resolved series converges to the continuum's fold, −87.326 A/m² at −1.13216 V (the electrode
  // review's collocation solve; electrode.test.js's refinement), where I(−0.5 V) = −0.5534909 and
  // I(−1.0 V) = −66.50655 A/m². The analytic layer is in equilibrium with its edge node, so it carries
  // no transport across itself: its model error is the Δμ a flux N needs there, for Fe²⁺ at the anode
  // ~N·λ_D·e^{2fφ2}/(D·c) in RT (Fe²⁺ depleted e^{−2fφ2} at the plane): 0.011 at −0.5 V, 10 at −1.0 V
  // (x/transport.mjs). Measured, the currents part by ~0.04 of it (0.5% at −0.7 V, 9% at −0.9 V).
  const grid = (s) => ({ hmin: 1e-8 / s, hmax: 1e-7 / s, ratio: 1 + 0.1 / s });
  const coarse = sweep(compile(feAnalytic(-0.5, grid(1))), [-0.5, -1.0]), finer = sweep(compile(feAnalytic(-0.5, grid(2))), [-0.5, -1.0]);
  coarse.forEach((I, k) => near(I, finer[k], 1e-5, `the analytic cell at ${[-0.5, -1.0][k]} V: its cells halved (the bulk resolved, no layer to resolve)`));
  near(coarse[0], -0.5534909, 1e-3, '−0.5 V: the continuum\'s, within the transport error (~4e-4) and the layer\'s thickness');
  const over = coarse[1] / -66.50655 - 1;
  assert.ok(over > 0.2 && over < 0.4, `−1.0 V: the analytic cell overshoots the continuum by ${over}, the layer's transport left out`);
  // no fold: |I| rises to −2.5 V (the resolved cell turns at −1.132 V and falls to 23.5 A/m² there)
  const I = sweep(compile(feAnalytic(-0.9)), [-0.9, -1.0, -1.13, -1.3, -1.6, -2.0, -2.5]);
  for (let k = 1; k < I.length; k++) assert.ok(I[k] < I[k - 1], `no fold: ${I.join(', ')}`);
  // the layer's transport made fast (every D ×1000): the resolved cell and the isotherm agree at the
  // old fold's voltage, where at the true D they part by 89%
  const d = feSpec({ V: -1.13 }); d.grid = { hmin: d.grid.hmin / 32, hmax: d.grid.hmax / 4, ratio: 1.025 };
  for (const sp of Object.values(d.materials.water.species)) sp.D *= 1000;
  const [Ia] = sweep(compile(feAnalytic(-1.13, grid(1), 1000)), [-1.13]), [Ir] = sweep(compile(d), [-1.13]);
  near(Ia, Ir, 2e-3, 'D ×1000, −1.13 V: analytic against resolved');
});

test('Cottrell\'s transient with the analytic layer: the 100 µm cell stepped to 0.6 V, I(t) = F·c·√(D/πt)', () => {
  // electrode.test.js's cell, its water strictly neutral: 1 mM of each, 1 M of salt (no migration,
  // a layer of λ_D 0.3 nm whose transport is nothing to the bulk's), k0 1e2 at both faces
  const D = 1e-9, L = 1e-4, c = 1, sp = { D, mu0: 0 };
  const face = { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e2, alpha: 0.5 }], diffuse: { epsr: EPSR } };
  const m = compile({ T, species: feSpecies(),
    materials: { water: { epsr: 0, species: { 'Fe3+': sp, 'Fe2+': sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: { 'Fe3+': c, 'Fe2+': c, 'Na+': 1000, 'Cl-': 1005 } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face, face], contacts: { left: held(), right: held() }, grid: { hmin: 2e-9, hmax: 1e-6, ratio: 1.1 } });
  const rest = solve(m, null);
  assert.ok(rest.ok, rest.reason);
  let state = rest.state, t0 = 0;
  for (const t1 of [1e-3, 1e-2, 1e-1]) {
    const a = advance(m, state, { V: { left: 0.6 } }, { t0, t1 });
    assert.ok(a.ok, `to ${t1} s: ${a.reason}`);
    near(a.state.terminals.left.current, F * c * Math.sqrt(D / (Math.PI * t1)), 5e-3, `I at ${t1} s, Cottrell's`);
    near(a.state.terminals.right.current, -a.state.terminals.left.current, 1e-6, `at ${t1} s: the counter's, its opposite`);
    state = a.state; t0 = t1;
  }
});
