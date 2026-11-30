// Advection and eddy mixing (Wave 2C): a region's velocity (m/s toward +x, uniform: incompressible in
// 1D) carries every mobile species, by exponential fitting with the flow's Péclet number in the drift
// (constitutive.js sgFlow); its mixing D_mix mixes composition without carrying current (mixing, a
// coupled group). A flow is a driven channel, the work its pump's; what it doesn't carry is
// dissipative (probe.js flowSplit), and the ledger counts what it carries. Each closed form with its
// boundary conditions and the range it holds over beside it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { checkConsistency } from './consistency.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { sgFlow } from '../src2/constitutive.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, Dx = 1e-9;
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
// a neutral tracer X in a liquid flowing at v, held at cIn (left) and cOut (right)
const tracer = ({ L = 1e-4, v = 0, Dm = 0, cIn = 1, cOut = 0.1, c0 = 0.5, grid = { hmin: L / 100, hmax: L / 20, ratio: 1.2 } } = {}) => ({
  T, species: [{ name: 'X', z: 0, cRef: 1000 }],
  materials: { w: { epsr: 0, species: { X: { D: Dx, mu0: 0 } } } },
  regions: [{ name: 'w', material: 'w', length: L, c0: { X: c0 }, ...(v && { velocity: v }), ...(Dm && { mixing: Dm }) }],
  contacts: {
    left: { species: { X: { type: 'equilibrium', mu: RT * Math.log(cIn / 1000) } } },
    right: { species: { X: { type: 'equilibrium', mu: RT * Math.log(cOut / 1000) } } },
  },
  grid,
});
const supplied = (m, state, side, key) => solution(m, state).supply.find((s) => s.terminal === side && s.kind === 'supply' && (!key || s.key.endsWith(key))).value;
const cOf = (sol, name, g) => 1000 * Math.exp(sol.mu[name][g] / RT); // (ideal, μ° = 0, c_ref 1000)

test('steady convection–diffusion: c = c_in + Δc·(e^{vx/D} − 1)/(e^{vL/D} − 1) and its flux, at any Péclet number, exact on any grid', () => {
  // (∂c/∂t + v∂c/∂x = D∂²c/∂x², v and D uniform, c(0) = c_in, c(L) = c_out: the steady profile and
  // its flux N = v·c − D·c′ = v·c_in − v·Δc/(e^{Pe} − 1), Pe = vL/D, for every Pe of either sign;
  // exponential fitting is exact for it between each pair of nodes, so node by node on any grid)
  const L = 1e-4, cIn = 1, cOut = 0.1;
  for (const Pe of [1e-3, 0.5, 5, 40, -3, -40]) {
    const v = (Pe * Dx) / L;
    const N = v * cIn - (v * (cOut - cIn)) / Math.expm1(Pe);
    for (const grid of [{ hmin: L / 8, hmax: L / 8 }, { hmin: L / 400, hmax: L / 30, ratio: 1.15 }, { hmin: L / 3000, hmax: L / 200, ratio: 1.02 }]) {
      const m = compile(tracer({ L, v, cIn, cOut, grid })), s = solve(m, null);
      assert.ok(s.ok, `Pe ${Pe}: ${s.reason}`);
      assert.ok(Math.abs(supplied(m, s.state, 'left') / N - 1) < 1e-10, `Pe ${Pe}: the inlet's ${supplied(m, s.state, 'left')} vs ${N}`);
      assert.ok(Math.abs(-supplied(m, s.state, 'right') / N - 1) < 1e-10, `Pe ${Pe}: the outlet's`);
      const sol = solution(m, s.state);
      for (const g of [1, sol.x.length >> 1, sol.x.length - 2]) {
        const want = cIn + ((cOut - cIn) * Math.expm1((v * sol.x[g]) / Dx)) / Math.expm1(Pe);
        assert.ok(Math.abs(cOf(sol, 'X', g) / want - 1) < 1e-10, `Pe ${Pe} at x = ${sol.x[g]}: ${cOf(sol, 'X', g)} vs ${want}`);
      }
    }
  }
});

test('eddy mixing adds D_mix to diffusion: a tracer\'s flux (D + D_mix)·Δc/L, exact; a binary salt\'s ambipolar diffusivity plus D_mix', () => {
  // (a neutral species, uniform μ° and c_ref: −D_mix·∇c beside −D·∇c, so the steady flux between held
  // ends is (D + D_mix)·Δc/L on any grid, the profile linear)
  const L = 1e-4, cIn = 1, cOut = 0.1;
  for (const Dm of [1e-10, 1e-8]) {
    for (const grid of [{ hmin: L / 8, hmax: L / 8 }, { hmin: L / 400, hmax: L / 30, ratio: 1.15 }]) {
      const m = compile(tracer({ L, Dm, cIn, cOut, grid })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const want = ((Dx + Dm) * (cIn - cOut)) / L;
      assert.ok(Math.abs(supplied(m, s.state, 'left') / want - 1) < 1e-10, `D_mix ${Dm}: ${supplied(m, s.state, 'left')} vs ${want}`);
    }
  }
  // (a binary salt between two baths, its current 0 (the right terminal at I = 0): the salt's flux is
  // (D_amb + D_mix)·Δc/L to the grid's second order, D_amb = 2D₊D₋/(D₊ + D₋): the salt's profile
  // is linear only in the continuum, its ln c drift discretised; refined, the error falls by four)
  const Dp = 1.33e-9, Dn = 2.03e-9, Damb = (2 * Dp * Dn) / (Dp + Dn), c1 = 10, c2 = 100, Dm = 1e-9;
  const errs = [8, 16].map((cells) => {
    const m = compile(nacl({ Dm, c1, c2, L, grid: { hmin: L / cells, hmax: L / cells } })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return Math.abs(-supplied(m, s.state, 'left', ':0') / (((Damb + Dm) * (c2 - c1)) / L) - 1);
  });
  assert.ok(errs[1] < 1e-2 && errs[0] / errs[1] > 3.5 && errs[0] / errs[1] < 4.5, `second order toward (D_amb + D_mix)Δc/L: ${errs}`);
});

// NaCl between two baths, c1 (left) and c2 (right), each held by an electrode reversible to Cl⁻ (its
// V the Cl⁻ level, V_Cl = V; Na⁺'s offset the bath's salt, 2V_T ln(c/1000)): the left at V = 0, the
// right at I = 0 (or at V), strictly neutral (ε = 0)
function nacl({ Dm = 0, v = 0, c1 = 10, c2 = 100, L = 1e-4, Dp = 1.33e-9, Dn = 2.03e-9, grid = { hmin: L / 200, hmax: L / 20, ratio: 1.2 }, right = { I: 0 } } = {}) {
  const bath = (c) => ({ terminal: 'Cl-', species: { 'Na+': { type: 'equilibrium', offset: 2 * VT * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  return {
    T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { w: { epsr: 0, species: { 'Na+': { D: Dp, mu0: 0 }, 'Cl-': { D: Dn, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: L, c0: { 'Na+': Math.sqrt(c1 * c2), 'Cl-': Math.sqrt(c1 * c2) }, ...(v && { velocity: v }), ...(Dm && { mixing: Dm }) }],
    contacts: { left: { V: 0, ...bath(c1) }, right: { ...right, ...bath(c2) } },
    grid,
  };
}

test('a binary salt\'s liquid junction EMF is unchanged by eddy mixing: −2t₊(RT/F)·ln(c₂/c₁) between electrodes reversible to Cl⁻', () => {
  // (zero current: Σ z_i J_i = 0, and mixing carries none (zᵀP = 0), so the drift that balances
  // diffusion, φ̂′ = −(D₊ − D₋)/(D₊ + D₋)·(ln c)′, is the same whatever the salt's profile: its integral
  // depends on the ends alone. Between Cl⁻-reversible electrodes the cell's EMF is that diffusion
  // potential less (RT/F)ln(c₂/c₁), −2t₊(RT/F)ln(c₂/c₁), t₊ = D₊/(D₊ + D₋). Discretised, each
  // segment's drop depends on its own profile: the EMF converges to it at second order (1.4e-3 on 16
  // cells, 8.9e-5 on 64, 5.6e-6 on 256), and mixing, changing the profile, moves the discrete EMF by
  // what the grid makes of that: 8.6e-7 of it on 16 cells, 4.4e-9 on 64, 2.5e-11 on 256)
  const c1 = 10, c2 = 100, Dp = 1.33e-9, Dn = 2.03e-9, want = -2 * (Dp / (Dp + Dn)) * VT * Math.log(c2 / c1);
  const emf = (Dm, cells) => {
    const m = compile(nacl({ Dm, c1, c2, grid: { hmin: 1e-4 / cells, hmax: 1e-4 / cells } })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return solution(m, s.state).terminals.right.V;
  };
  const err = [], moved = [];
  for (const cells of [16, 64, 256]) {
    const e0 = emf(0, cells);
    moved.push(Math.max(...[1e-8, 1e-7].map((Dm) => Math.abs(emf(Dm, cells) / e0 - 1))));
    err.push(Math.abs(e0 / want - 1));
  }
  assert.ok(err[2] < 1e-5 && err[0] / err[1] > 12 && err[1] / err[2] > 12, `second order toward ${want} V: ${err}`);
  assert.ok(moved[0] < 2e-6 && moved[0] / moved[1] > 12 && moved[1] / moved[2] > 12, `mixing's change, the grid's alone, vanishing: ${moved}`);
});

// erfc to full precision (the test's own, not the library's): erf's series below 2, the continued
// fraction above, and e^a·erfc(b) formed as one exponent (Ogata–Banks's second term)
function erfcScaled(a, b) {
  if (b < 2) {
    if (b < -2) return Math.exp(a) * (2 - erfcScaled(0, -b));
    let term = b, sum = b;
    for (let n = 1; n < 200 && Math.abs(term) > 1e-18 * Math.abs(sum); n++) { term *= (-b * b) / n; sum += term / (2 * n + 1); }
    return Math.exp(a) * (1 - (2 / Math.sqrt(Math.PI)) * sum);
  }
  let f = b;
  for (let k = 60; k >= 1; k--) f = b + k / 2 / f;
  return Math.exp(a - b * b) / (Math.sqrt(Math.PI) * f);
}

test('a front carried by the flow: its centre moves at v and it spreads as √(2Dt), the profile against Ogata–Banks, second order in the grid', () => {
  // (∂c/∂t + v∂c/∂x = D∂²c/∂x² on x > 0, c(x, 0) = 0, c(0, t) = 1: c = ½[erfc((x − vt)/2√(Dt)) +
  // e^{vx/D}·erfc((x + vt)/2√(Dt))] (Ogata and Banks 1961, from memory, not opened; checked here
  // against the PDE by its own residual below). The domain ends 2 mm out, beyond the front's reach
  // (vt + 8√(Dt) ≈ 1.2 mm at 20 s): semi-infinite to 1e-14. It starts at 1e-6 rather than 0 (the cold
  // start's projection, as the sphere's uptake): a 1e-6 offset, measured against)
  const v = 1e-5, L = 2e-3, c0 = 1e-6; // (advance at rtol 1e-5: at 1e-7 it took 1e5 steps to 10 s, at v = 0 too)
  const exact = (x, t) => 0.5 * (erfcScaled(0, (x - v * t) / (2 * Math.sqrt(Dx * t))) + erfcScaled((v * x) / Dx, (x + v * t) / (2 * Math.sqrt(Dx * t))));
  // (the closed form checked against its PDE by central differences at a few points)
  for (const [x, t] of [[2e-4, 10], [3e-4, 20], [5e-4, 20]]) {
    const hx = 1e-7, ht = 1e-4;
    const ct = (exact(x, t + ht) - exact(x, t - ht)) / (2 * ht), cx = (exact(x + hx, t) - exact(x - hx, t)) / (2 * hx), cxx = (exact(x + hx, t) - 2 * exact(x, t) + exact(x - hx, t)) / (hx * hx);
    assert.ok(Math.abs(ct + v * cx - Dx * cxx) < 1e-6 * (Math.abs(ct) + Math.abs(v * cx)), `Ogata–Banks's residual at ${x}, ${t}`);
  }
  const err = [1, 2].map((k) => {
    const m = compile(tracer({ L, v, cIn: 1, cOut: c0, c0, grid: { hmin: 1e-5 / k, hmax: 2e-5 / k, ratio: 1.05 } }));
    let state = null, t0 = 0, worst = 0;
    for (const t of [10, 20]) {
      const a = advance(m, state, {}, { t0, t1: t, rtol: 1e-5, maxAttempts: 1e5 });
      assert.ok(a.ok, a.reason);
      state = a.state; t0 = t;
      const sol = solution(m, state);
      // the front's centre (c = ½) and its steepest slope 1/√(4πDt): it moves at v and spreads as √(2Dt)
      const g = sol.x.findIndex((x, q) => q > 0 && cOf(sol, 'X', q) < 0.5), x0 = sol.x[g - 1], x1 = sol.x[g];
      const centre = x0 + ((x1 - x0) * (cOf(sol, 'X', g - 1) - 0.5)) / (cOf(sol, 'X', g - 1) - cOf(sol, 'X', g));
      let exactCentre = v * t; // (the closed form's own ½ crossing: near vt, moved by the second term)
      for (let it = 0; it < 60; it++) { const h = 1e-9, f = exact(exactCentre, t) - 0.5, d = (exact(exactCentre + h, t) - exact(exactCentre - h, t)) / (2 * h); exactCentre -= f / d; }
      worst = Math.max(worst, Math.abs(centre - exactCentre) / Math.sqrt(2 * Dx * t));
      for (let q = 1; q < sol.x.length - 1; q += 7) worst = Math.max(worst, Math.abs(cOf(sol, 'X', q) - c0 - (1 - c0) * exact(sol.x[q], t)));
    }
    return worst;
  });
  assert.ok(err[1] < 2e-3 && err[0] / err[1] > 3, `errors ${err} (the profile's, and the centre's in units of √(2Dt))`);
});

test('a pulse carried by the flow: its centre moves at v and it spreads as √(2Dt), against the travelling Gaussian', () => {
  // (∂c/∂t + v∂c/∂x = D∂²c/∂x² on the whole line, c(x, 0) = c_b + A·e^{−(x − x₀)²/2σ₀²}: c = c_b +
  // A(σ₀/σ)·e^{−(x − x₀ − vt)²/2σ²}, σ² = σ₀² + 2Dt, for every t. Here on [0, 3 mm], each end held at
  // c_b more than five widths from the pulse (its tail there below 1e-7 of A), so the line's form to
  // that. Its start is c0 as a function of x, the advance from a null state keeping each node's seed;
  // its centre and variance from the excess's moments over the boxes, the profile node by node;
  // second order in the grid)
  const v = 1e-5, L = 3e-3, x0 = 1e-3, s0 = 60e-6, A = 1, cb = 1e-3, t1 = 10;
  const exact = (x, t) => { const s2 = s0 * s0 + 2 * Dx * t; return cb + A * Math.sqrt((s0 * s0) / s2) * Math.exp(-((x - x0 - v * t) ** 2) / (2 * s2)); };
  const err = [1, 2].map((k) => {
    const h = 10e-6 / k, def = tracer({ L, v, cIn: cb, cOut: cb, grid: { hmin: h, hmax: h } });
    def.regions[0].c0 = { X: (x) => exact(x, 0) };
    const m = compile(def), a = advance(m, null, {}, { t1, rtol: 1e-6, maxAttempts: 1e5 });
    assert.ok(a.ok, a.reason);
    const sol = solution(m, a.state), ws = sol.workspace;
    let m0 = 0, m1 = 0, m2 = 0, worst = 0;
    for (const st of m.layout.stores) {
      const x = sol.x[st.box], c = ws.amount[st.index] / st.measure;
      m0 += st.measure * (c - cb); m1 += st.measure * (c - cb) * x; m2 += st.measure * (c - cb) * x * x;
      worst = Math.max(worst, Math.abs(c - exact(x, t1)) / A);
    }
    const centre = m1 / m0, variance = m2 / m0 - centre * centre;
    return [Math.abs(centre - (x0 + v * t1)) / s0, Math.abs(Math.sqrt(variance - s0 * s0) / Math.sqrt(2 * Dx * t1) - 1), worst, Math.abs(m0 / (A * s0 * Math.sqrt(2 * Math.PI)) - 1)];
  });
  // (the centre at x₀ + vt to 2e-11 of σ₀ and the excess's amount kept to 1e-12, on both grids; the
  // spread √(variance − σ₀²) against √(2Dt), 4.2e-4 then 1.0e-4, and the profile against the closed
  // form, 3.0e-4 then 7.5e-5 of A: second order)
  for (const [q, tol] of [[0, 1e-9], [3, 1e-9]]) assert.ok(err[0][q] < tol && err[1][q] < tol, `measure ${q}: ${err[0][q]}, ${err[1][q]}`);
  for (const q of [1, 2]) assert.ok(err[1][q] < 2e-4 && err[0][q] / err[1][q] > 3.5, `measure ${q}: ${err[0][q]} then ${err[1][q]}`);
});

test('a mixture\'s junction EMF is not: HCl 90 + KCl 10 | HCl 5 + KCl 50 mol/m³, its diffusion potential from Planck\'s (no mixing) toward Henderson\'s (well mixed), 0.62 mV apart, against an independent shooting BVP (fixtures/junction3.py)', () => {
  // (the expert reading's finding 2: "unchanged by mixing" holds for a binary salt only. With three
  // ions the diffusion potential depends on the profile, and mixing, which mixes the solution as a
  // whole, takes it toward Henderson's linear mixing)
  const L = 1e-4, left = { 'H+': 90, 'K+': 10 }, right = { 'H+': 5, 'K+': 50 };
  const bath = (c) => { const cl = c['H+'] + c['K+']; return { terminal: 'Cl-', phi: 'bulk', species: {
    'H+': { type: 'equilibrium', offset: VT * (Math.log(c['H+'] / 1000) + Math.log(cl / 1000)) },
    'K+': { type: 'equilibrium', offset: VT * (Math.log(c['K+'] / 1000) + Math.log(cl / 1000)) }, 'Cl-': { type: 'equilibrium', offset: 0 } } }; };
  const dphi = (Dm) => {
    const m = compile({
      T, species: [{ name: 'H+', z: 1, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
      materials: { w: { epsr: 0, species: { 'H+': { D: 9.31e-9, mu0: 0 }, 'K+': { D: 1.96e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
      regions: [{ name: 'w', material: 'w', length: L, c0: { 'H+': 30, 'K+': 30, 'Cl-': 60 }, ...(Dm && { mixing: Dm }) }],
      contacts: { left: { V: 0, ...bath(left) }, right: { I: 0, ...bath(right) } }, grid: { hmin: L / 256, hmax: L / 256 },
    });
    const s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return solution(m, s.state).terminals.right.V + VT * Math.log(55 / 100); // (the EMF less the Cl⁻ electrodes' (RT/F)ln(c_Cl,2/c_Cl,1))
  };
  const rows = readFileSync(new URL('./fixtures/junction3.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
  const henderson = rows.find((r) => r.henderson).henderson;
  for (const r of rows.filter((q) => q.Dmix !== undefined)) {
    assert.ok(r.miss < 1e-9, 'the fixture\'s shooting closed');
    const got = dphi(r.Dmix);
    assert.ok(Math.abs(got - r.dphi) < 3e-7, `D_mix ${r.Dmix}: ${got} V against the BVP's ${r.dphi}`);
  }
  const planck = rows[0].dphi, mixed = rows.find((q) => q.Dmix === 1e-6).dphi;
  assert.ok(henderson - planck > 6e-4 && Math.abs(mixed - henderson) < 1e-6, `Planck ${planck}, mixed ${mixed}, Henderson ${henderson}`);
});

test('a flow and its mixing through the probes and every driver; the ledger counts what the flow carries; mirrored (v → −v) and reordered, the same', () => {
  const L = 1e-4, v = 2e-5, grid = { hmin: L / 200, hmax: L / 20, ratio: 1.2 };
  const def = nacl({ v, Dm: 5e-10, grid, right: { V: 0.01 } }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  none(P.chemicalGauge(def, [0.3, -0.4]), 'chemical gauge');
  const kinds = P.byKind(m, { samples: 4 });
  for (const [kind, k] of Object.entries(kinds)) none(k.violations, kind);
  assert.ok(kinds.driven.channels > 0 && kinds.dissipative.channels > 0, 'the flow\'s channels driven, the mixing\'s dissipative');
  const s = solve(m, null);
  assert.ok(s.ok, s.reason);
  // the ledger: the pump's input (what the flow carries) = dissipation + what leaves, to rounding
  const book = P.ledger(m, s.state);
  assert.ok(Math.abs(book.residual) < 1e-12 * book.scale, `ledger residual ${book.residual} of ${book.scale}`);
  assert.ok(book.dissipation > 0 && book.input.some((e) => e.work.startsWith('flow')), JSON.stringify(book));
  // (a biased device: no detailed balance and no complete count, so 'stable' by the dissipation
  // certificate)
  const st = stability(m, s.state, { modes: 2 });
  assert.equal(st.verdict, 'stable', st.reason);
  assert.ok(st.modes[0].lambda.re < 0, 'its leading mode decays');
  const z = impedance(m, s.state, { terminals: ['right'], omegas: [1e-2, 1, 1e2] });
  assert.ok(z.ok, z.reason);
  const a = advance(m, s.state, { V: { right: 0.02 } }, { t1: 10 });
  assert.ok(a.ok, a.reason);
  const b = branch(m, s.state, { terminal: 'right', to: 0.05 });
  assert.ok(b.ok, b.reason);
  // the harness, on the flowing salt and on a mixed one at rest (two devices)
  for (const d of [def, nacl({ Dm: 1e-8, grid, right: { V: 0.01 } })]) {
    const mm = compile(d), ss = solve(mm, null);
    assert.ok(ss.ok, ss.reason);
    const r = checkConsistency(mm, ss.state, { terminal: 'right' });
    assert.ok(r.ok && r.checks.every((c) => c.pass !== false), r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  }
  // mirrored: the stack reversed, v → −v; reordered: the species listed the other way
  const I = solution(m, s.state).terminals.right.current;
  const mir = nacl({ v: -v, Dm: 5e-10, grid, c1: 100, c2: 10, right: { V: 0 } });
  mir.contacts.left = { ...mir.contacts.left, V: 0.01 };
  const mm = compile(mir), ms = solve(mm, null);
  assert.ok(ms.ok, ms.reason);
  assert.ok(Math.abs(solution(mm, ms.state).terminals.left.current / I - 1) < 1e-9, `mirrored: ${solution(mm, ms.state).terminals.left.current} vs ${I}`);
  const rev = nacl({ v, Dm: 5e-10, grid, right: { V: 0.01 } }); rev.species = [...rev.species].reverse();
  const rm = compile(rev), rs = solve(rm, null);
  assert.ok(Math.abs(solution(rm, rs.state).terminals.right.current / I - 1) < 1e-12, 'reordered');
  // the mesh instrument: the current at hmin × 10 and / 10 (the grid's own discrete answer moves at
  // second order: the drift's ln c across each cell)
  const at = (h) => { const q = compile(nacl({ v, Dm: 5e-10, grid: { hmin: h, hmax: 20 * h, ratio: 1.1 }, right: { V: 0.01 } })), qs = solve(q, null); assert.ok(qs.ok, qs.reason); return solution(q, qs.state).terminals.right.current; };
  const h0 = L / 200, Is = [at(10 * h0 > L / 4 ? L / 4 : 10 * h0), at(h0), at(h0 / 10)];
  assert.ok(Math.abs(Is[2] / Is[1] - 1) < 1e-3 && Math.abs(Is[1] / Is[0] - 1) < 5e-2, `the mesh: ${Is}`);
});

test('the flow\'s split is exact: the ledger\'s dissipation the fitted profile\'s, RT·[N·ln(c_in/c_out) + v·(c_out − c_in)] for a tracer on any grid; for a charged species against quadrature', () => {
  // (a neutral tracer held at c_in and c_out, steady: the exact profile's dissipation is
  // RT·∫(N − v·c)(−∂η) dx = RT·[N·ln(c_in/c_out) + v·(c_out − c_in)] (the 2C review's closed form), and
  // exponential fitting is that profile node by node, so on any grid: Pe 40 on 2 and 8 cells, both
  // ways. 4611b57's split at the mean level's concentration booked 1.131 and 0.430 of it on 8 cells)
  const L = 1e-4, Pe = 40, v = (Pe * Dx) / L;
  for (const [cIn, cOut] of [[1, 1e-3], [1e-3, 1]]) {
    for (const cells of [2, 8]) {
      const m = compile(tracer({ L, v, cIn, cOut, grid: { hmin: L / cells, hmax: L / cells } })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const book = P.ledger(m, s.state), N = supplied(m, s.state, 'left');
      const want = RT * (N * Math.log(cIn / cOut) + v * (cOut - cIn));
      assert.ok(Math.abs(book.dissipation / want - 1) < 1e-12 && Math.abs(book.input[0].power / (RT * v * (cOut - cIn)) - 1) < 1e-12, `${cIn} → ${cOut}, ${cells} cells: ${book.dissipation} vs ${want}`);
    }
  }
  // a segment's split, charged or not: r·A + v·I against (D/h)∫c·η′² ds over its fitted profile
  // c(s) = (c_L + n/w)e^{−ws} − n/w, η = ln c + d·s, by 65536-panel composite Simpson (an independent
  // route), at random states, a level that rises and falls across the cell among them
  let seed = 3;
  const rand = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647 - 0.5; };
  for (let k = 0; k < 400; k++) {
    const zL = 4 * rand(), zR = 4 * rand(), d = 8 * rand(), Pe2 = 30 * rand(), p = [1, Pe2], e = zR - zL + d, w = d - Pe2;
    const slope = new Float64Array(4), N = sgFlow.value(p, [zL, zR, e, d], slope), P2 = sgFlow.carriedPower(p, [zL, zR, e, d]);
    const cL = Math.exp(zL), n = N, c = (t) => (cL + n / w) * Math.exp(-w * t) - n / w, deta = (t) => (-w * c(t) - n) / c(t) + d;
    let q = 0;
    const M = 65536;
    for (let j = 0; j <= M; j++) { const t = j / M, f = c(t) * deta(t) * deta(t); q += (j === 0 || j === M ? 1 : j % 2 ? 4 : 2) * f; }
    q /= 3 * M;
    assert.ok(Math.abs(N * -e + P2 - q) < 1e-8 * (Math.abs(q) + Math.abs(N * e)), `state ${k}: ${N * -e + P2} vs ${q}`);
  }
});

test('the flow\'s split near rest: its booked dissipation ≥ 0 to 16ε of the terms it sums, and the probe\'s default reaches there', () => {
  // (near rest, c_L = c_R and d = 0, N·A and v·I are first order and their sum second: v·I formed from
  // e^{ζ_R} − e^{ζ_L} carried ulp(v·c), and at span 1e-6 the probe found 25 negatives on this healthy
  // device, 1733 at 1e-9, while its default span, 20, never sampled there: the MS review's finding 6.
  // Now Δc is c·expm1 of the ζ difference, the tolerance 16ε of |N·A| + carriedScale, and half the
  // default's samples lie between span and 1e-15·span)
  const L = 1e-4, salt = (c) => ({ 'Na+': { type: 'equilibrium', offset: VT * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(c / 1000) } });
  const def = { T, species: [{ name: 'X', z: 0, cRef: 1000 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { w: { epsr: 78, species: { X: { D: 1e-9, mu0: 0 }, 'Na+': { D: 1.3e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: L, c0: { X: 1, 'Na+': 10, 'Cl-': 10 }, velocity: 1e-3 }],
    contacts: { left: { V: 0, terminal: 'Na+', phi: 'bulk', species: { X: { type: 'equilibrium', mu: RT * Math.log(1e-3) }, ...salt(10) } },
      right: { V: 0, terminal: 'Na+', phi: 'bulk', species: { X: { type: 'equilibrium', mu: RT * Math.log(2e-3) }, ...salt(10) } } },
    grid: { hmin: L / 20, hmax: L / 20 } };
  const m = compile(def);
  for (const span of [20, 1e-3, 1e-6, 1e-9, 1e-12]) none(P.flowSplit(m, { samples: 128, span }), `flowSplit at span ${span}`);
  const dflt = P.flowSplit(m, { samples: 128 });
  none(dflt, 'flowSplit by default');
  assert.ok(dflt.nearest < 1e-12, `the default's nearest state to rest: |A| ${dflt.nearest}`);
  // the law alone, at rest exactly (c_L = c_R, d = 0, e = 0): N = v·c carried, nothing dissipated, exactly
  for (const Pe of [1e-3, 19.3, -40]) {
    const x = [0.3, 0.3, 0, 0], N = sgFlow.value([1, Pe], x, new Float64Array(4));
    assert.ok(sgFlow.carriedPower([1, Pe], x) === 0, 'nothing carried through a level');
    assert.ok(Math.abs(N / (Pe * Math.exp(0.3)) - 1) < 1e-14, `Pe ${Pe}: N ${N}`);
  }
});

test('flow and mixing: their spelling, and what is refused by name', () => {
  const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
  refuses({ ...tracer({ v: 1e-5 }), geometry: { type: 'spherical', r0: 1e-6 } }, /flow is for a planar device/);
  refuses(tracer({ Dm: -1 }), /mixing/);
  refuses(tracer({ v: Infinity }), /velocity/);
  const stat = tracer({ v: 1e-5 }); stat.materials.w.statistics = [{ type: 'lattice', species: ['X'], cMax: 2000 }];
  refuses(stat, /statistics model, is planned/);
  // a flow into a contact that blocks what it carries (the 2C review's finding 7: at Pe 5 it solved
  // with 148× the inlet's concentration at the wall, unwarned; at Pe 40 Newton stalled, unnamed)
  const wall = tracer({ v: 1e-5 }); wall.contacts.right = {};
  refuses(wall, /the flow carries 'X' into the right contact, which blocks it: in 1D the liquid has nowhere to go/);
  const back = tracer({ v: -1e-5 }); back.contacts.left = {};
  refuses(back, /into the left contact/);
  const away = tracer({ v: -1e-5 }); away.contacts.right = {};
  assert.ok(compile(away), 'a flow away from a blocking contact (an inlet that rejects it) compiles');
});
