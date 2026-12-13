// Maxwell–Stefan transport (Wave 2C, third step; src/stefan.js): a concentrated mixture's fluxes
// from −(c_i/RT)∇μ̄_i = Σ_j (x_j N_i − x_i N_j)/Đ_ij in a declared frame, one coupled group per
// segment. Each closed form with its boundary conditions and the range it holds over beside it.
// References from memory, not opened: Taylor and Krishna, Multicomponent Mass Transfer (Stefan's tube,
// the constant-flux solution); Newman, Electrochemical Systems, ch. 12–14 (a concentrated binary
// electrolyte's t⁰₊, κ and its polarization).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { advance } from '../src/advance.js';
import { impedance } from '../src/impedance.js';
import { stability } from '../src/stability.js';
import { branch } from '../src/branch.js';
import { solution } from '../src/readout.js';
import { transportMatrix } from '../src/stefan.js';
import { compile as apiCompile } from '../src/index.js';
import * as P from '../src/probe.js';
import { checkConsistency } from './consistency.js';
import { operatorWork, resetOperatorWork } from '../src/operator.js';
import { FARADAY as F, GAS_CONSTANT, EPS0, ELEMENTARY_CHARGE, BOLTZMANN } from '../src/constants.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const supplied = (m, state, side, name) => { const i = m.spec.speciesIndex.get(name); return solution(m, state).supply.find((s) => s.terminal === side && s.kind === 'supply' && s.key.endsWith(`:${i}`)).value; };
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };

// --- gases: ideal, neutral, c_ref 1 mol/m³ (μ = RT ln c), a tube of length L, closed by a fixed total
// c_T = 40 mol/m³ (uniform T and p) unless given; ends: each held species' [left, right] concentration
// (null: blocked there). An end holding every species is open (a reservoir)
const gas = (names, D, { frame, closure = { total: 40 }, c0, ends, L = 1e-2, grid, reactions }) => ({
  T, species: names.map((name) => ({ name, z: 0, cRef: 1 })),
  materials: { gas: { epsr: 0, species: Object.fromEntries(names.map((nm) => [nm, { mu0: 0 }])), maxwellStefan: { ...(frame ?? { closure }), D } } },
  regions: [{ name: 'tube', material: 'gas', length: L, c0 }],
  contacts: Object.fromEntries(['left', 'right'].map((side, k) => [side, { species: Object.fromEntries(Object.entries(ends).filter(([, c]) => c[k] !== null).map(([nm, c]) => [nm, { type: 'equilibrium', mu: RT * Math.log(c[k]) }])) }])),
  grid, ...(reactions && { bulkReactions: reactions }),
});

test('Stefan\'s tube: A through a stagnant gas B, N_A = c_T·Đ·ln(x_B,L/x_B,0)/L, exact on any grid, from a uniform start, by solve and by advance', () => {
  // (steady, isothermal, ideal: the liquid surface at the left holds A at x_A0 and blocks B, the top
  // a reservoir of both at x_AL (an open end); c_T uniform by the closure (an ideal gas at uniform T
  // and p). B is stagnant at the steady state (N_B = 0: blocked below, nothing makes it), the gas
  // moving at v = N_A/c_T: x_B(z) = x_B0·(x_BL/x_B0)^{z/L}. With c_T uniform each segment's flux is
  // exact, so the profile and flux are, on any grid. The start is uniform, c_A 20 everywhere and B the
  // closure's. To 100 diffusion times by advance, the same)
  const cT = 40, D = 1e-5, L = 1e-2, xAL = 0.01;
  for (const xA0 of [0.3, 0.6, 0.9, 0.99]) {
    const xB = (z) => (1 - xA0) * Math.exp((z / L) * Math.log((1 - xAL) / (1 - xA0)));
    const N = (cT * D * Math.log((1 - xAL) / (1 - xA0))) / L;
    for (const grid of [{ hmin: L / 8, hmax: L / 8 }, { hmin: L / 100, hmax: L / 20, ratio: 1.3 }, { hmin: L / 1000, hmax: L / 100, ratio: 1.1 }]) {
      const def = gas(['A', 'B'], { 'A|B': D }, { c0: { A: 20 }, ends: { A: [cT * xA0, cT * xAL], B: [null, cT * (1 - xAL)] }, L, grid });
      const { m, s, sol } = solved(def);
      assert.ok(Math.abs(supplied(m, s.state, 'left', 'A') / N - 1) < 1e-12, `x_A0 ${xA0}: ${supplied(m, s.state, 'left', 'A')} vs ${N} mol/(m²·s)`);
      for (let g = 1; g < sol.x.length - 1; g += 3) {
        assert.ok(Math.abs(Math.exp(sol.mu.A[g] / RT) / (cT * (1 - xB(sol.x[g]))) - 1) < 1e-12, `x_A at ${sol.x[g]}`);
        assert.ok(Math.abs(Math.exp(sol.mu.B[g] / RT) / (cT * xB(sol.x[g])) - 1) < 1e-12, `x_B at ${sol.x[g]}`);
      }
      if (grid.hmin !== L / 100) continue;
      const a = advance(m, null, {}, { t1: (100 * L * L) / D });
      assert.ok(a.ok, a.reason);
      assert.ok(Math.abs(supplied(m, a.state, 'left', 'A') / N - 1) < 1e-6, `x_A0 ${xA0}, advanced: ${supplied(m, a.state, 'left', 'A')} vs ${N}`);
    }
  }
});

test('two gases joined at a face (ε = 0, neutral species alone: a face of links): Stefan\'s tube through both, N = c_T·ln(x_B,L/x_B,0)/(L₁/Đ₁ + L₂/Đ₂), exact', () => {
  // (in series, B stagnant in both, c_T uniform: x_B = x_B0·e^{N∫dz/(c_T Đ)}, so the flux is the
  // two lengths over their Đ in series; exact on any grid, as in one. A face between two ε = 0 sides
  // was refused whatever they held, "nothing to hold its charge": φ-free sides hold none. The face
  // passes A and blocks B (a face passing every species of a mixture is refused: both closures would
  // set one composition), each contact a reservoir of both, so each region has one open end and c_T
  // is the reservoirs'; a dipole between them is refused)
  const cT = 40, xA0 = 0.3, xAL = 0.01, D1 = 1e-5, D2 = 3e-6, L1 = 4e-3, L2 = 6e-3, N = (cT * Math.log((1 - xAL) / (1 - xA0))) / (L1 / D1 + L2 / D2);
  const mat = (D) => ({ epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: { closure: { total: cT }, D: { 'A|B': D } } });
  const end = (xA) => ({ species: { A: { type: 'equilibrium', mu: RT * Math.log(cT * xA) }, B: { type: 'equilibrium', mu: RT * Math.log(cT * (1 - xA)) } } });
  const def = (cells) => ({ T, species: ['A', 'B'].map((name) => ({ name, z: 0, cRef: 1 })), materials: { g1: mat(D1), g2: mat(D2) },
    regions: [{ name: 'one', material: 'g1', length: L1, c0: { A: 20 }, grid: { hmin: L1 / cells, hmax: L1 / cells } }, { name: 'two', material: 'g2', length: L2, c0: { A: 20 }, grid: { hmin: L2 / cells, hmax: L2 / cells } }],
    interfaces: [{ species: { B: 'blocked' } }], contacts: { left: end(xA0), right: end(xAL) } });
  for (const cells of [4, 40]) {
    const { m, s } = solved(def(cells));
    assert.ok(Math.abs(supplied(m, s.state, 'left', 'A') / N - 1) < 1e-12, `${cells} cells: ${supplied(m, s.state, 'left', 'A')} vs ${N}`);
  }
  const d = def(4);
  d.interfaces = [{ dipole: 0, species: { B: 'blocked' } }];
  assert.throws(() => compile(d), (e) => e instanceof SliceError && /neither side has a φ .* nothing to align/.test(e.message));
  d.interfaces = [{}];
  assert.throws(() => compile(d), (e) => e instanceof SliceError && /passes every species of 'g1' .* both sides would set one composition/.test(e.message));
});

test('a liquid\'s volume closure, Σ v̄_i c_i = 1: a concentrated electrolyte\'s polarization against its closed form, second order; the solvent\'s level and the volume at every node', () => {
  // (Li⁺ X⁻ in S, the salt's partial molar volume v = v̄₊ + v̄₋ = 5e-5 m³/mol and the solvent's 1e-4
  // (c_S = (1 − v·c)/v̄_S: 9500 at 1 mol/L, 10 000 with no salt). X⁻ blocked, S still, I held: the two
  // ions' equations summed, each ion driven by ∇(η_i + v̄_iλ) with λ = −c_T, the closure's pressure,
  // factor·(c_S + 2c)/c_S·dc = −β·dy (β = N₊/2Đ₊S, y from the enriched end, the salt's thermodynamic factor
  // 1 − v·c + v²c/(2v̄_S)), so G(c) = (2v̄_S − v)²c²/(4v̄_S) − ln(1 − v·c)/v = K − β·y (by hand), K from
  // ∫c = c₀L (X⁻ and S sealed; the liquid moves at v = v̄₊·N₊, X⁻ and S stagnant). As v → 0 G is
  // c + c²/c_S, the frozen solvent's form. Newman's, the factor 1 (the matrix's frame), is
  // c + 2v̄_S·(−c/v − ln(1 − v·c)/v²), which this device misses by 2.4e-2 of c₀. At 0.6 of the limit on 20
  // and 80 cells)
  const c0 = 1000, L = 1e-4, vS = 1e-4, v = 5e-5;
  const G = (c) => ((2 * vS - v) * (2 * vS - v) * c * c) / (4 * vS) - Math.log1p(-v * c) / v;
  const cAt = (K, beta, y) => { let lo = 0, hi = (1 - 1e-12) / v; for (let k = 0; k < 200; k++) { const mid = (lo + hi) / 2; if (G(mid) > K - beta * y) hi = mid; else lo = mid; } return (lo + hi) / 2; };
  const mean = (K, beta) => { let t = 0; const n = 4000; for (let k = 0; k < n; k++) t += cAt(K, beta, ((k + 0.5) * L) / n); return t / n; };
  const Kof = (beta) => { let lo = beta * L, hi = G(0.999 / v); for (let k = 0; k < 100; k++) { const mid = (lo + hi) / 2; if (mean(mid, beta) > c0) hi = mid; else lo = mid; } return (lo + hi) / 2; };
  // the limit: c = 0 at the depleted end (y = L), K = β·L, ∫c = c₀L
  let blo = 0, bhi = 1e9;
  for (let k = 0; k < 80; k++) { const b = (blo + bhi) / 2; if (mean(b * L, b) > c0) bhi = b; else blo = b; }
  const beta = 0.6 * blo, i = 2 * beta * Dp * F, K = Kof(beta);
  const closure = { volumes: { 'Li+': 2e-5, 'X-': 3e-5, S: vS } };
  const errs = [20, 80].map((cells) => {
    const { m, s, sol } = solved(electrolyte({ c0, L, closure, right: { I: i, ...li(c0) }, grid: { hmin: L / cells, hmax: L / cells } }));
    const e = sol.electrolytes[0], cS = sol.c.S; // (its level a full potential now: its c the store's)
    e.x.forEach((_, g) => assert.ok(Math.abs(2e-5 * e.c[g] + 3e-5 * e.c[g] + vS * cS[g] - 1) < 1e-13, `the volume at node ${g}`));
    assert.ok(Math.abs(cS[0] - cS.at(-1)) > 100, 'the solvent follows the salt');
    void m; void s;
    return Math.max(...e.x.map((x, g) => Math.abs(e.c[g] - cAt(K, beta, L - x)) / c0));
  });
  assert.ok(errs[1] < 1e-4 && errs[0] / errs[1] > 8, `second order: ${errs}`);
});

// The constant-flux solution of a ternary through a stagnant third (Toor; Taylor and Krishna, from
// memory): with N_C = 0 and c_T uniform, c_T·dx_i/dz = Σ_j (x_i N_j − x_j N_i)/Đ_ij is linear in
// x = (x_A, x_B) for fixed fluxes, y′ = Φy + φ: integrated by RK4 (2e4 steps, its error ~1e-16 here)
// and the fluxes found by Newton so that x(L) is held.
function ternary({ cT, D: { AB, AC, BC }, x0, xL, L }) {
  const rhs = (y, NA, NB) => [
    (y[0] * (NB / AB + NA / AC) + y[1] * NA * (1 / AC - 1 / AB) - NA / AC) / cT,
    (y[0] * NB * (1 / BC - 1 / AB) + y[1] * (NA / AB + NB / BC) - NB / BC) / cT,
  ];
  const run = (NA, NB, to, steps = 20000) => {
    let y = [...x0];
    const h = to / steps;
    for (let k = 0; k < steps; k++) {
      const k1 = rhs(y, NA, NB), k2 = rhs(y.map((v, i) => v + (h / 2) * k1[i]), NA, NB), k3 = rhs(y.map((v, i) => v + (h / 2) * k2[i]), NA, NB), k4 = rhs(y.map((v, i) => v + h * k3[i]), NA, NB);
      y = y.map((v, i) => v + (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
    }
    return y;
  };
  let N = [(cT * AC * (x0[0] - xL[0])) / L, (cT * BC * (x0[1] - xL[1])) / L];
  for (let it = 0; it < 30; it++) {
    const r = run(N[0], N[1], L).map((v, i) => v - xL[i]);
    const d = 1e-7 * Math.max(Math.abs(N[0]), Math.abs(N[1]));
    const J = [0, 1].map((j) => { const Nj = [...N]; Nj[j] += d; return run(Nj[0], Nj[1], L).map((v, i) => (v - xL[i] - r[i]) / d); });
    const det = J[0][0] * J[1][1] - J[1][0] * J[0][1];
    const step = [(r[0] * J[1][1] - r[1] * J[1][0]) / det, (J[0][0] * r[1] - J[0][1] * r[0]) / det];
    N = [N[0] - step[0], N[1] - step[1]];
    if (Math.hypot(...step) < 1e-15 * Math.hypot(...N)) break;
  }
  return { N, at: (z) => run(N[0], N[1], z, Math.max(1, Math.round((20000 * z) / L))) };
}

test('two gases through a stagnant third (a ternary Stefan tube): the fluxes against the constant-flux solution, second order in the grid', () => {
  // (A and B held at both ends, C blocked at the left and the top a reservoir of all three, C stagnant
  // at the steady state, isothermal, uniform c_T: the fluxes and profiles are the linear ODE's above.
  // The start is uniform, C the closure's: its profile is found.
  // Each species' own exponential fitting is exact, but the coupling between them isn't: the error
  // second order, falling about fourfold with the cells)
  const cT = 40, L = 1e-2, D = { AB: 2e-5, AC: 0.8e-5, BC: 3e-5 }, x0 = [0.3, 0.05], xL = [0.02, 0.25];
  const ref = ternary({ cT, D, x0, xL, L });
  const err = [10, 20, 40].map((cells) => {
    const { m, s } = solved(gas(['A', 'B', 'C'], { 'A|B': D.AB, 'A|C': D.AC, 'B|C': D.BC }, {
      c0: { A: 10, B: 6 },
      ends: { A: [cT * x0[0], cT * xL[0]], B: [cT * x0[1], cT * xL[1]], C: [null, cT * (1 - xL[0] - xL[1])] }, L, grid: { hmin: L / cells, hmax: L / cells },
    }));
    return Math.max(Math.abs(supplied(m, s.state, 'left', 'A') / ref.N[0] - 1), Math.abs(supplied(m, s.state, 'left', 'B') / ref.N[1] - 1));
  });
  assert.ok(err[2] < 1e-3 && err[0] / err[1] > 3.5 && err[1] / err[2] > 3.5, `second order: ${err}`);
});

test('the dilute limit: Maxwell–Stefan → Nernst–Planck, their difference first order in the solute\'s fraction, exactly (c_L + c_R)/2c_S on any grid', () => {
  // (a neutral solute A in a solvent S that stands still and starts uniform at c_S, A held at both
  // ends: Maxwell–Stefan's flux is −Đ·(c_T/c_S)·∇c with c_T = c_S + c, so N_MS·L = Đ·[Δc + Δ(c²)/2c_S]
  // and N_MS/N_NP = 1 + (c_L + c_R)/2c_S, exactly; each segment's c_T/c_S is linear in c, its
  // trapezoid exact, so on any grid. Against Nernst–Planck with D = Đ on the same grid)
  // (the closure: A takes no room, Σ v̄c = c_S/c_S, so c_S stays at its 1/v̄_S everywhere, sealed in,
  // the region's compression 0, and it is the matrix: A diffuses relative to it)
  const D = 1e-9, L = 1e-4, cL = 2, cR = 0.5;
  for (const cS of [1e2, 1e4, 1e6]) {
    for (const grid of [{ hmin: L / 8, hmax: L / 8 }, { hmin: L / 300, hmax: L / 30, ratio: 1.2 }]) {
      const ms = solved(gas(['A', 'S'], { 'A|S': D }, { closure: { volumes: { A: 0, S: 1 / cS } }, c0: { A: 1 }, ends: { A: [cL, cR] }, L, grid }));
      const np = solved({ T, species: [{ name: 'A', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { A: { D, mu0: 0 } } } }, regions: [{ name: 'w', material: 'w', length: L, c0: { A: 1 } }],
        contacts: { left: { species: { A: { type: 'equilibrium', mu: RT * Math.log(cL) } } }, right: { species: { A: { type: 'equilibrium', mu: RT * Math.log(cR) } } } }, grid });
      const ratio = supplied(ms.m, ms.s.state, 'left', 'A') / supplied(np.m, np.s.state, 'left', 'A');
      assert.ok(Math.abs(ratio - 1 - (cL + cR) / (2 * cS)) < 1e-12, `c_S ${cS}: MS/NP ${ratio} vs 1 + ${(cL + cR) / (2 * cS)}`);
    }
  }
});

// --- a concentrated binary electrolyte: Li⁺ X⁻ in a solvent S (the matrix: its diffusion's frame), ε = 0,
// between two lithium electrodes (Li⁺ held, X⁻ and S blocked); Đ₊S ≠ Đ₋S, so t⁰₊ = Đ₊S/(Đ₊S + Đ₋S) = 0.3.
// Its closure: the ions take no room (v̄ 0), so c_S is 1/v̄_S = c_S everywhere, unless given
const Dp = 3e-10, Dm = 7e-10, Dpm = 1e-10, cS = 10000;
const li = (c) => ({ terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: VT * Math.log(c / 1000) } }, phi: 'bulk' });
// a bath of c, its electrode reversible to Li⁺ (its V the Li⁺ level: V_Li = V; X⁻'s the salt's, V_X − V_Li = −2V_T ln(c/1000))
const bath = (c) => ({ terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 }, 'X-': { type: 'equilibrium', offset: -2 * VT * Math.log(c / 1000) } }, phi: 'bulk' });
function electrolyte({ c0 = 1000, L = 1e-4, left = { V: 0, ...li(c0) }, right = { V: 0, ...li(c0) }, grid = { hmin: L / 40, hmax: L / 40 }, order, frame, closure = { volumes: { 'Li+': 0, 'X-': 0, S: 1 / cS } } } = {}) {
  const species = [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }];
  return {
    T, species: order === 'reversed' ? species.reverse() : species,
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { ...(frame ?? { closure }), D: { 'Li+|S': Dp, 'X-|S': Dm, 'Li+|X-': Dpm } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': c0, 'X-': c0 } }],
    contacts: { left, right }, grid,
  };
}

test('a concentrated binary electrolyte\'s readouts: t⁰₊ = Đ₊S/(Đ₊S + Đ₋S), Newman\'s κ, the thermodynamic factor 1 under ideal statistics', () => {
  // (a uniform solution: t⁰₊ relative to the solvent is Đ₊S/(Đ₊S + Đ₋S) whatever c and Đ₊₋ (the
  // friction matrix solved by hand); 1/κ = (RT/(c_T F²))·[1/Đ₊₋ + c_S·t⁰₋/(c·Đ₋S)], Newman's (from
  // memory, and the same by hand); ideal statistics' thermodynamic factor is 1)
  for (const c0 of [10, 1000]) {
    const { sol } = solved(electrolyte({ c0 }));
    const e = sol.electrolytes[0], cT = 2 * c0 + cS, t = Dp / (Dp + Dm), kappa = 1 / ((RT / (cT * F * F)) * (1 / Dpm + (cS * (1 - t)) / (c0 * Dm)));
    assert.equal(e.cation, 'Li+');
    e.x.forEach((_, g) => {
      assert.ok(Math.abs(e.t0plus[g] - t) < 1e-12 && Math.abs(e.conductivity[g] / kappa - 1) < 1e-12 && Math.abs(e.thermodynamicFactor[g] - 1) < 1e-12 && Math.abs(e.c[g] / c0 - 1) < 1e-12,
        `node ${g}: t⁰₊ ${e.t0plus[g]}, κ ${e.conductivity[g]} vs ${kappa}, factor ${e.thermodynamicFactor[g]}`);
    });
  }
  // a dilute Nernst–Planck salt: t₊ = D₊/(D₊ + D₋), κ = F²(D₊ + D₋)c/RT
  const np = solved({ T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { w: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: 1e-4, c0: { 'Na+': 10, 'Cl-': 10 } }],
    contacts: { left: { V: 0, terminal: 'Na+', species: { 'Na+': { type: 'equilibrium', offset: VT * Math.log(0.01) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(0.01) } }, phi: 'bulk' }, right: {} } }).sol.electrolytes[0];
  // under Debye–Hückel (statistics.js: ln γ± = −ℓ_B κ/(2(1 + κa)), κ² = 2F²c/(εRT)): 1 + d ln γ±/d ln c =
  // 1 − ℓ_B κ/(4(1 + κa)²), from the stores' own K at each node
  for (const c of [1, 100]) {
    const dh = solved({ T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
      materials: { w: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } }, statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], a: 4e-10, epsr: 78.5 }] } },
      regions: [{ name: 'w', material: 'w', length: 1e-4, c0: { 'Na+': c, 'Cl-': c } }],
      contacts: { left: { V: 0, terminal: 'Na+', species: { 'Na+': { type: 'equilibrium', offset: 0 }, 'Cl-': { type: 'equilibrium', offset: -2 * VT * Math.log(c / 1000) } }, phi: 'bulk' }, right: {} } }).sol.electrolytes[0];
    const eps = 78.5 * EPS0, lB = (ELEMENTARY_CHARGE * ELEMENTARY_CHARGE) / (4 * Math.PI * eps * BOLTZMANN * T), kappa = Math.sqrt((2 * F * F * dh.c[0]) / (eps * RT)), a = 4e-10;
    const want = 1 - (lB * kappa) / (4 * (1 + kappa * a) * (1 + kappa * a));
    assert.ok(Math.abs(dh.thermodynamicFactor[0] / want - 1) < 1e-9, `Debye–Hückel at ${c} mol/m³: ${dh.thermodynamicFactor[0]} vs ${want}`);
  }
  assert.ok(Math.abs(np.t0plus[0] - 1.33 / 3.36) < 1e-12 && Math.abs(np.conductivity[0] / ((F * F * 3.36e-9 * 10) / RT) - 1) < 1e-12 && Math.abs(np.thermodynamicFactor[0] - 1) < 1e-12, `${np.t0plus[0]}, ${np.conductivity[0]}, ${np.thermodynamicFactor[0]}`);
});

test('a binary electrolyte\'s readouts for 2:1, 1:2, 3:1 and 2:2 salts, a trace salt and a molten one: t⁰₊ and κ against Newman\'s binary forms', () => {
  // (Newman ch. 12, from memory, and the MS review's own 2×2 solve: t⁰₊ = z₊Đ₀₊/(z₊Đ₀₊ − z₋Đ₀₋),
  // 1/κ = −RT/(c_T z₊z₋F²)·(1/Đ₊₋ + c₀t⁰₋/(c₊Đ₀₋)), c₊ = ν₊c; the 1:1 salt is the test above's. The
  // molten salt (20 000 of salt in 10 of solvent) reads its trace solvent's closure to Newton's
  // resolution, amplified by c/c_S = 2000: 1e-11 there)
  const gcd = (a, b) => (b ? gcd(b, a % b) : a);
  for (const { zp, zm, c, cS, Dp0, Dm0, Dpm0, tol } of [
    { zp: 2, zm: -1, c: 500, cS: 20000, Dp0: 2e-10, Dm0: 9e-10, Dpm0: 5e-11, tol: 1e-13 },
    { zp: 1, zm: -2, c: 800, cS: 5000, Dp0: 6e-10, Dm0: 1e-10, Dpm0: 3e-10, tol: 1e-13 },
    { zp: 3, zm: -1, c: 100, cS: 55000, Dp0: 4e-10, Dm0: 2e-9, Dpm0: 1e-11, tol: 1e-13 },
    { zp: 2, zm: -2, c: 3000, cS: 4000, Dp0: 4e-10, Dm0: 2e-10, Dpm0: 1e-9, tol: 1e-13 },
    { zp: 1, zm: -1, c: 1e-6, cS: 55000, Dp0: 1e-9, Dm0: 2e-9, Dpm0: 1e-10, tol: 1e-13 },
    { zp: 1, zm: -1, c: 20000, cS: 10, Dp0: 1e-9, Dm0: 2e-9, Dpm0: 1e-10, tol: 1e-9 },
  ]) {
    const k = gcd(zp, -zm), cp = (-zm / k) * c, cm = (zp / k) * c, cT = cp + cm + cS, held = { M: { type: 'equilibrium', offset: (VT / zp) * Math.log(cp / 1000) } };
    const { sol } = solved({ T, species: [{ name: 'M', z: zp, cRef: 1000 }, { name: 'X', z: zm, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
      materials: { el: { epsr: 0, species: { M: { mu0: 0 }, X: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { M: 0, X: 0, S: 1 / cS } }, D: { 'M|S': Dp0, 'X|S': Dm0, 'M|X': Dpm0 } } } },
      regions: [{ name: 'el', material: 'el', length: 1e-4, c0: { M: cp, X: cm } }],
      contacts: { left: { V: 0, terminal: 'M', species: held, phi: 'bulk' }, right: { V: 0, terminal: 'M', species: held, phi: 'bulk' } }, grid: { hmin: 1e-5, hmax: 1e-5 } });
    const e = sol.electrolytes[0], t = (zp * Dp0) / (zp * Dp0 - zm * Dm0), kappa = 1 / ((-RT / (cT * zp * zm * F * F)) * (1 / Dpm0 + (cS * (1 - t)) / (cp * Dm0)));
    e.x.forEach((_, g) => assert.ok(Math.abs(e.t0plus[g] / t - 1) < tol && Math.abs(e.conductivity[g] / kappa - 1) < tol && Math.abs(e.c[g] / c - 1) < 1e-12,
      `${zp}:${-zm} at node ${g}: t⁰₊ ${e.t0plus[g]} vs ${t}, κ ${e.conductivity[g]} vs ${kappa}, c ${e.c[g]}`));
  }
});

test('under a volume closure the readouts\' thermodynamic factor carries the closure\'s pressure, 1 − φ_e + φ_e·v̄_e/(ν·v̄_S): the factor the fluxes follow', () => {
  // (the salt's potential per formula unit is Σν_i(η_i + v̄_iλ), λ = −RT·c_T at a uniform mechanical
  // pressure (stefan.js: the ideal stores under a closure are Flory–Huggins's); along the salt, the
  // solvent taking up its volume, dc_T/dc = ν − v̄_e/v̄_S, so 1 + d ln f±/d ln c = 1 − (c·v̄_e/ν)·(ν −
  // v̄_e/v̄_S), by hand, φ_e = v̄_e·c, v̄_e = ν₊v̄₊ + ν₋v̄₋. The sealed salt's relaxation (stefan-frame.test.js)
  // follows the same factor through the fluxes. A 1:1 salt (0.9625), a 2:1 (0.98133) and one whose cation
  // takes negative room, as Na⁺ in water. The ideal stores alone read 1)
  for (const { zp, zm, c, vp, vm, vS, want } of [
    { zp: 1, zm: -1, c: 1000, vp: 2e-5, vm: 3e-5, vS: 1e-4, want: 0.9625 },
    { zp: 2, zm: -1, c: 500, vp: 1e-5, vm: 3e-5, vS: 5e-5, want: 1 - 0.035 + (0.035 * 1.4) / 3 },
    { zp: 1, zm: -1, c: 2000, vp: -1e-6, vm: 1.8e-5, vS: 1.8e-5, want: 1 - 0.034 + (0.034 * 1.7e-5) / (2 * 1.8e-5) },
  ]) {
    const nup = -zm, num = zp, nu = nup + num, ve = nup * vp + num * vm, cp = nup * c, cm = num * c;
    assert.ok(Math.abs(want - (1 - ve * c + (ve * c * ve) / (nu * vS))) < 1e-14, 'the cases\' factors as written');
    const held = { M: { type: 'equilibrium', offset: (VT / zp) * Math.log(cp / 1000) } };
    const { sol } = solved({ T, species: [{ name: 'M', z: zp, cRef: 1000 }, { name: 'X', z: zm, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
      materials: { el: { epsr: 0, species: { M: { mu0: 0 }, X: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { M: vp, X: vm, S: vS } }, D: { 'M|S': 3e-10, 'X|S': 7e-10, 'M|X': 1e-10 } } } },
      regions: [{ name: 'el', material: 'el', length: 1e-4, c0: { M: cp, X: cm } }],
      contacts: { left: { V: 0, terminal: 'M', species: held, phi: 'bulk' }, right: { V: 0, terminal: 'M', species: held, phi: 'bulk' } }, grid: { hmin: 1e-5, hmax: 1e-5 } });
    const e = sol.electrolytes[0];
    e.x.forEach((_, g) => assert.ok(Math.abs(e.thermodynamicFactor[g] - want) < 1e-12 && Math.abs(e.c[g] / c - 1) < 1e-12, `${zp}:${-zm} at node ${g}: factor ${e.thermodynamicFactor[g]} vs ${want}, c ${e.c[g]}`));
  }
});

test('the readouts\' solvent is the neutral species filling the most of the volume, not the one of largest v̄: a salt in water with sucrose, the factor water\'s', () => {
  // (Li⁺X⁻ 500 mol/m³ and sucrose 100 in water, v̄ 1e-5, 2e-5, 2.1e-4 and 1.8e-5 m³/mol: water fills 96%
  // of the volume, sucrose 2.1%. The factor with water taking up the salt's volume, 1 − φ_e + φ_e·v̄_e/(2v̄_S)
  // = 0.99750; definition.js's matrix, the neutral species of largest v̄, made sucrose the solvent and
  // read 0.98607 (the review of 46211a1, its dev2.mjs))
  const li500 = { 'Li+': { type: 'equilibrium', offset: VT * Math.log(0.5) } };
  const { sol } = solved({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }, { name: 'A', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 }, A: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 1e-5, 'X-': 2e-5, S: 1.8e-5, A: 2.1e-4 } }, D: { 'Li+|S': Dp, 'X-|S': Dm, 'Li+|X-': Dpm, 'A|S': 5e-10, 'Li+|A': 2e-10, 'X-|A': 2e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: 1e-4, c0: { 'Li+': 500, 'X-': 500, A: 100 } }],
    contacts: { left: { V: 0, terminal: 'Li+', species: li500, phi: 'bulk' }, right: { V: 0, terminal: 'Li+', species: li500, phi: 'bulk' } }, grid: { hmin: 1e-5, hmax: 1e-5 } });
  const e = sol.electrolytes[0], ve = 3e-5, want = 1 - ve * 500 + (ve * 500 * ve) / (2 * 1.8e-5);
  e.x.forEach((_, g) => assert.ok(Math.abs(e.thermodynamicFactor[g] - want) < 1e-12, `node ${g}: factor ${e.thermodynamicFactor[g]} vs water's ${want}`));
});

// the steady polarization's closed form: with X⁻ blocked (N₋ = 0) and S still (N_S = 0), summing the two
// ions' Maxwell–Stefan equations, dc/dx = −N₊·x_S/(2Đ₊S), x_S = c_S/(c_S + 2c): c + c²/c_S = K − β·x,
// β = N₊/(2Đ₊S) = (1 − t⁰₊)·N₊/D in Newman's terms, K from the anions' conservation, ∫c dx = c₀L; the
// limiting current where c reaches 0 at the depleting end
function polarization(c0, L) {
  const cAt = (K, beta, y) => (cS / 2) * (-1 + Math.sqrt(1 + (4 * (K - beta * y)) / cS));
  const mean = (K, beta) => { let s = 0; const n = 20000; for (let k = 0; k < n; k++) s += cAt(K, beta, ((k + 0.5) * L) / n); return s / n; };
  const K = (beta) => { let lo = beta * L, hi = beta * L + 20 * c0 + (20 * c0 * c0) / cS; for (let k = 0; k < 200; k++) { const mid = (lo + hi) / 2; if (mean(mid, beta) > c0) hi = mid; else lo = mid; } return (lo + hi) / 2; };
  // c(0)² /2 + 2c(0)³/3c_S = β·L·c₀, c(0) + c(0)²/c_S = β·L at the limit
  let lo = 0, hi = 1e12;
  for (let k = 0; k < 300; k++) { const b = (lo + hi) / 2, cz = (cS / 2) * (-1 + Math.sqrt(1 + (4 * b * L) / cS)); if ((cz * cz) / 2 + (2 * cz * cz * cz) / (3 * cS) > b * L * c0) hi = b; else lo = b; }
  return { cAt, K, ilim: ((lo + hi) / 2) * 2 * Dp * F };
}

test('a concentrated binary electrolyte\'s steady polarization (t⁰₊ = 0.3): its profile and limiting current against the closed form, second order; past the limit no steady state', () => {
  // (the cell above at a held current I into its right electrode (Li⁺ running left), steady: the
  // closed form above, c measured from the depleting (left) end; 1 mol/L in 10 mol/L of solvent, the
  // limiting current 9% above the dilute 4FĐ₊Sc₀/L. At 0.5 and 0.95 of it on 20 and 80 cells: the
  // profile's error 4.0e-4 then 2.5e-5 of c₀, and 1.3e-2 then 1.1e-3 near the limit. At 1.05 of it,
  // on 320 cells, no steady state (on 40 a state survives with its end box at 1.8e-5 c₀: the grid's
  // own limit, converging to this one)
  const c0 = 1000, L = 1e-4, { cAt, K, ilim } = polarization(c0, L);
  assert.ok(Math.abs(ilim / ((4 * F * Dp * c0) / L) - 1.1298) < 1e-3, `i_lim ${ilim}`);
  for (const [frac, tol] of [[0.5, 4e-5], [0.95, 2e-3]]) {
    const i = frac * ilim, beta = i / F / (2 * Dp), k = K(beta);
    const errs = [20, 80].map((cells) => {
      const e = solved(electrolyte({ c0, L, right: { I: i, ...li(c0) }, grid: { hmin: L / cells, hmax: L / cells } })).sol.electrolytes[0];
      return Math.max(...e.x.map((x, g) => Math.abs(e.c[g] - cAt(k, beta, L - x)) / c0));
    });
    assert.ok(errs[1] < tol && errs[0] / errs[1] > 8, `${frac} of the limit: ${errs}`);
  }
  const over = compile(electrolyte({ c0, L, right: { I: 1.05 * ilim, ...li(c0) }, grid: { hmin: L / 320, hmax: L / 320 } }));
  assert.equal(solve(over, null).ok, false, 'past the limiting current');
});

test('past the limiting current the ramp names the runaway, a level run toward zero concentration, and tries its target once more only from the bisection\'s floor: the same stall, in under half the factorizations', () => {
  // (the cell above at 1.05 of its limit on 80 cells. Its ramp's step from 87.5% to the controls ran the
  // depleted end's X⁻ from 4.8e-2 of its most to 1.6e-31 in 200 iterations; it then tried f = 1 again from
  // 0.9375, 0.96875, … 0.996, 400 iterations each: 2,897 factorizations, 1,085 without them
  // (stefan-leftovers), 1,092 with the one retry from the floor (review-dec3c F1). The bisection below the
  // target is kept, so the stall is where it was, to the bit: 99.67%, 1.046539 of the continuum's limit,
  // which advance.runaway takes (rampStalled × I) as the limiting current, where stopping at the first
  // runaway would say 87.5%. It is not where the grid's states end: from cold, currents past it up to
  // 1.0466 converge (review-dec3c F6), so the refusal says so, and gives no fold hint)
  const { ilim } = polarization(1000, 1e-4);
  const m = compile(electrolyte({ c0: 1000, L: 1e-4, right: { I: 1.05 * ilim, ...li(1000) }, grid: { hmin: 1e-4 / 80, hmax: 1e-4 / 80 } }));
  resetOperatorWork();
  const r = solve(m, null), n = operatorWork.factorizations, w = r.diagnostics.runaway;
  assert.equal(r.ok, false, 'past the limiting current');
  assert.equal(r.diagnostics.rampStalled, 0.9967041015625, 'the stall, where the bisection put it before');
  assert.ok(w && ['Li+', 'X-'].includes(w.species) && w.node === 0 && w.step[0] === 0.875 && w.step[1] === 1 && w.ratio[0] > 1e-2 && w.ratio[1] < 1e-25 && w.nearest > 0.9967 && w.nearest < 0.997 && w.retried === true, JSON.stringify(w));
  assert.match(r.reason, /^the drive ramp stalled at 99\.67% of the way to the controls: .*\. On its step from 87\.50% to 100\.00% Newton ran the level of (Li\+|X-) at x = 0 m \(node 0, the left end of region 'el'\) toward zero concentration, from [0-9.]+e-2 of its most in the device to [0-9.]+e-3[0-9] \(Newton did not converge in 200 iterations: .*\); the nearest target where a step did the same was 99\.68%, tried once more from 99\.67%, the bisection's floor below it, and failed as above\. The stall is where Newton's steps from the ramp's last state failed, not a bound on the steady states/);
  assert.doesNotMatch(r.reason, /fold/, 'a level run toward zero has no other leg to branch to');
  assert.ok(n < 1500, `${n} factorizations`);
});

// Far past the limit, 4.18 of it on 80 cells: the ramp's stall lands at the same current, 1.046531 of the
// continuum's limit (1.046539 from 1.05), and the step after a lifted ceiling grows again from the retry's,
// doubling: grown from the step before the ceiling instead, it reached far past the target it had just
// lifted, and every such reach ran away, at up to 400 iterations: 3,310 factorizations against 1,256
// (1,104 with no retry, 6,798 before the ceiling: review-dec3c F1, F6).
test('far past the limiting current the ramp stalls at the same current, its steps after a lifted ceiling growing from the retry\'s', () => {
  const { ilim } = polarization(1000, 1e-4);
  const m = compile(electrolyte({ c0: 1000, L: 1e-4, right: { I: 4.18 * ilim, ...li(1000) }, grid: { hmin: 1e-4 / 80, hmax: 1e-4 / 80 } }));
  resetOperatorWork();
  const r = solve(m, null), n = operatorWork.factorizations;
  assert.equal(r.ok, false, 'past the limiting current');
  assert.ok(Math.abs(r.diagnostics.rampStalled * 4.18 - 1.04654) < 1e-3, `stalled at ${r.diagnostics.rampStalled} of 4.18`);
  assert.ok(r.diagnostics.runaway?.retried === true, JSON.stringify(r.diagnostics.runaway));
  assert.ok(n < 2000, `${n} factorizations`);
});

// A runaway on the step onto the controls themselves: before the retry from the bisection's floor, the
// ceiling it set sat at f = 1, so the ramp approached it by halves to 1 − 2⁻¹³ and was refused there,
// "stalled at 99.99%", where the cell converged before the ceiling: on 80 cells at 1.045–1.0465 of the
// continuum's limit (12–14 ramp steps, 2,017–2,496 factorizations; refused in 712–772 with the ceiling),
// and on 20 at 1.20 (review-dec3c F1). These states are past the continuum's limit, the end box at
// 1e-98 to 1e-161 of the bulk: roots of the grid's equations, which check(r)'s grid item fails (check.test.js).
test('a ramp whose step onto the controls ran away reaches them from the bisection\'s floor: past the continuum\'s limit, under the grid\'s, the solve converges', () => {
  const { ilim } = polarization(1000, 1e-4);
  for (const [cells, frac, most] of [[80, 1.046, 1000], [20, 1.2, 1000]]) {
    const m = compile(electrolyte({ c0: 1000, L: 1e-4, right: { I: frac * ilim, ...li(1000) }, grid: { hmin: 1e-4 / cells, hmax: 1e-4 / cells } }));
    resetOperatorWork();
    const r = solve(m, null), n = operatorWork.factorizations;
    assert.ok(r.ok, `${cells} cells at ${frac} of the limit: ${r.reason}`);
    assert.ok(r.diagnostics.ramp > 0 && n < most, `${cells} cells at ${frac}: ramp ${r.diagnostics.ramp}, ${n} factorizations`);
    const e = solution(m, r.state).electrolytes[0];
    assert.ok(Math.min(...e.c) < 1e-90 * 1000, `the depleted end at ${Math.min(...e.c)}`);
  }
});

test('stability\'s state term at a frozen solvent reads the state\'s measured distance: the solvent\'s rows, fed by the velocity alone, are solved to the velocity\'s resolution', () => {
  // (the polarization cell at 10 mV, only S taking room: each box's solvent balance is a flow row, its
  // every term c_S·v, so 0 at rest and 0 exactly in a noise sample. The sample solves left 1e-35 to 1e-51
  // on those rows, read as a backward error of 1 against an atol of 0, and the radius fell back to
  // errorBound's 2e-8 RT: the leading mode's state term 7.20e-7 on λ = −0.876 s⁻¹, proportional to the
  // promise. Measured, 2.26e-14, whatever the promise (stefan-leftovers: across test's stability calls
  // 14 of 1635 states fell back, 1 now, its rows passing and its forward estimate stalled))
  const { m, s } = solved(electrolyte({ right: { V: 0.01, ...li(1000) } }));
  const a = stability(m, s.state, { modes: 3 }), b = stability(m, { ...s.state, errorBound: s.state.errorBound / 10 }, { modes: 3 });
  assert.equal(a.modes.length, 3, a.reason);
  a.modes.forEach((x, k) => {
    assert.equal(x.uncertainty.state, b.modes[k].uncertainty.state, `mode ${k}: the radius measured, not the promise (${x.uncertainty.state} vs ${b.modes[k].uncertainty.state})`);
    assert.ok(x.uncertainty.state < 1e-12 * Math.abs(x.lambda.re), `mode ${k}: state term ${x.uncertainty.state} on λ ${x.lambda.re}`);
  });
});

test('a concentration cell with transference: its EMF (2RT/F)·∫t⁰₋ d ln a± between lithium electrodes, second order; mixed in, Đ₊₋ changes nothing', () => {
  // (Li⁺ X⁻ baths at c₁ (left) and c₂ (right), each held by an electrode reversible to Li⁺, the right
  // at I = 0, the solvent still: zero current, so the drift balancing diffusion is set by t⁰ alone,
  // V_R − V_L = (2RT/F)∫t⁰₋ d ln a±, ideal (a± = c) and t⁰₋ constant: 2t⁰₋(RT/F)·ln(c₂/c₁). (The
  // brief's sign is the other way round, left less right.) Discretised it converges at second order)
  const c1 = 100, c2 = 1000, L = 1e-4, want = 2 * (Dm / (Dp + Dm)) * VT * Math.log(c2 / c1);
  const emf = (cells, D) => {
    const def = electrolyte({ c0: Math.sqrt(c1 * c2), L, left: { V: 0, ...bath(c1) }, right: { I: 0, ...bath(c2) }, grid: { hmin: L / cells, hmax: L / cells } });
    if (D) def.materials.el.maxwellStefan.D['Li+|X-'] = D;
    return solved(def).sol.terminals.right.V;
  };
  const err = [], moved = [];
  for (const cells of [16, 64, 256]) {
    const e = emf(cells);
    err.push(Math.abs(e / want - 1));
    moved.push(Math.abs(emf(cells, 1e-12) / e - 1));
  }
  assert.ok(err[2] < 1e-5 && err[0] / err[1] > 12 && err[1] / err[2] > 12, `second order toward ${want} V: ${err}`);
  // (the ions' mutual friction Đ₊₋, 100× stronger: in the continuum it carries nothing at zero current
  // (N₊ = N₋, x₊ = x₋); discretised the two ions' fitted means differ, so it moves the EMF by what the
  // grid makes of that, 2.3e-2, 1.7e-3, 1.1e-4: vanishing at second order)
  assert.ok(moved[2] < 2e-4 && moved[0] / moved[1] > 12 && moved[1] / moved[2] > 12, `Đ₊₋'s change, the grid's: ${moved}`);
});

test('a drawn Butler–Volmer face on an analytic diffuse layer under Maxwell–Stefan: the dilute limit, Nernst–Planck\'s current as c_S → ∞', () => {
  // (Pt | Fe³⁺/Fe²⁺ in NaCl, ε = 0 with analytic layers | Pt, the left face slow: Maxwell–Stefan with
  // every ion's Đ with the solvent the Nernst–Planck D and the ions' mutual Đ 1e3 (no friction), c_S
  // 1e8, against Nernst–Planck: the draw reads each participant's Đ with the solvent, the dilute limit
  // (draw.js), so the two agree to rounding; 5e-15 measured)
  const ions = ['Fe3+', 'Fe2+', 'Na+', 'Cl-'], cell = (ms) => ({ T, species: [{ name: 'Fe3+', z: 3, cRef: 1000 }, { name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }, ...(ms ? [{ name: 'S', z: 0, cRef: 1000 }] : [])],
    materials: { water: ms ? { epsr: 0, species: Object.fromEntries([...ions, 'S'].map((n) => [n, { mu0: 0 }])), maxwellStefan: { closure: { volumes: { 'Fe3+': 0, 'Fe2+': 0, 'Na+': 0, 'Cl-': 0, S: 1e-8 } },
      D: Object.fromEntries([...ions.map((n) => [`${n}|S`, 1e-7]), ...ions.flatMap((a, i) => ions.slice(i + 1).map((b) => [`${a}|${b}`, 1e3]))]) } } : { epsr: 0, species: Object.fromEntries(ions.map((n) => [n, { D: 1e-7, mu0: 0 }])) },
    Pt: { conductor: { species: 'e-', conductivity: 9.5e6 } } },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 1e-6, c0: { 'Fe3+': 0.1, 'Fe2+': 0.1, 'Na+': 1, 'Cl-': 1.5 } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [1e-5, 1e1].map((k0) => ({ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: -0.2, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0, alpha: 0.4 }], diffuse: { epsr: 78.3 } })),
    contacts: { left: { terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk', V: -0.2 }, right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk', V: 0 } }, grid: { hmin: 5e-8, hmax: 1e-7, ratio: 1.2 } });
  const I = (ms) => solved(cell(ms)).sol.terminals.left.current, np = I(false), ms = I(true);
  assert.ok(Math.abs(ms / np - 1) < 1e-11, `${ms} vs ${np}`);
});

test('the mass frame, in the law: L symmetric and positive semidefinite, Σ M_i·N_i = 0 for every drive; as a device, refused by name', () => {
  // (stefan.js's transportMatrix at a composition: L = C·Q·M⁺·Qᵀ·C with a = C·M (molar masses), so
  // Mᵀ·L = 0 (no drive moves mass), L = Lᵀ, and its eigenvalues ≥ 0; at random compositions spanning
  // three decades, a ternary and a binary. A device in the mass frame is refused: each box's mass is
  // then conserved, a per-node combination the steady solve can't yet find)
  let seed = 7;
  const rand = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647; };
  for (const [m, Mw, D] of [[3, [0.007, 0.145, 0.088], [0, 3e-10, 7e-10, 3e-10, 0, 1e-10, 7e-10, 1e-10, 0]], [2, [0.002, 0.044], [0, 1e-5, 1e-5, 0]]]) {
    for (let k = 0; k < 20; k++) {
      const c = Array.from({ length: m }, () => 10 ** (3 * rand()));
      const Lm = transportMatrix([1, m, 0, 1, -1, ...Mw, ...Array(m).fill(1000), ...D], c);
      const size = Math.max(...Lm.flatMap((row) => Array.from(row, Math.abs)));
      for (let i = 0; i < m; i++) {
        assert.ok(Math.abs(Mw.reduce((q, w, a) => q + w * Lm[a][i], 0)) < 1e-12 * size * Math.max(...Mw), `Mᵀ·L column ${i}`);
        for (let j = 0; j < m; j++) assert.ok(Math.abs(Lm[i][j] - Lm[j][i]) < 1e-12 * size, `symmetric ${i}, ${j}`);
      }
      // positive semidefinite: every 1×1 and 2×2 principal minor ≥ 0, and (ternary) the determinant ≈ 0 (rank m − 1)
      for (let i = 0; i < m; i++) { assert.ok(Lm[i][i] > 0); for (let j = i + 1; j < m; j++) assert.ok(Lm[i][i] * Lm[j][j] - Lm[i][j] * Lm[j][i] > -1e-12 * size * size); }
    }
  }
  const d = gas(['A', 'B'], { 'A|B': 1e-5 }, { frame: { frame: 'mass', M: { A: 0.03, B: 0.03 } }, c0: { A: 20, B: 20 }, ends: { A: [32, 4] } });
  assert.throws(() => compile(d), (e) => e instanceof SliceError && /the mass frame is planned/.test(e.message));
});

test('Maxwell–Stefan through the probes (Onsager symmetry and semidefiniteness per group, at random states and at rest) and every driver; mirrored and reordered, the same; the mesh instrument', () => {
  const def = electrolyte({ right: { V: 0.01, ...li(1000) } }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  none(P.chemicalGauge(def, [0.3, -0.3, 0.2]), 'chemical gauge');
  const kinds = P.byKind(m, { samples: 4 });
  for (const [kind, v] of Object.entries(kinds)) none(v.violations, kind);
  assert.ok(kinds.dissipative.channels > 0, 'the groups checked');
  // the closures' rows: a liquid's volumes over every species, a gas's fixed total
  for (const [d, lambda] of [[electrolyte({ closure: { volumes: { 'Li+': 2e-5, 'X-': 3e-5, S: 1e-4 } }, right: { V: 0.01, ...li(1000) } }), [0.3, -0.3, 0.2]],
    [gas(['A', 'B'], { 'A|B': 1e-5 }, { c0: { A: 20 }, ends: { A: [24, 0.4] } }), [0.3, -0.2]]]) {
    const mc = compile(d);
    assert.equal(mc.layout.closures.filter((cl) => cl.free >= 0).length, mc.spec.grid.nNodes, 'a closure per node (and a liquid\'s pressure relations beside them)');
    none(P.derivatives(mc), 'derivatives, closed');
    none(P.electricalGauge(mc), 'electrical gauge, closed');
    none(P.chemicalGauge(d, lambda), 'chemical gauge, closed');
    for (const [kind, v] of Object.entries(P.byKind(mc, { samples: 4 }))) none(v.violations, `${kind}, closed`);
  }
  const { s, sol } = solved(def);
  const st = stability(m, s.state, { modes: 2 });
  assert.ok(st.verdict === 'stable' || st.verdict === 'undecided', `${st.verdict}: ${st.reason}`);
  assert.ok(st.modes[0].lambda.re < 0, 'its leading mode decays');
  const z = impedance(m, s.state, { terminals: ['right'], omegas: [1e-3, 1, 1e3] });
  assert.ok(z.ok, z.reason);
  const a = advance(m, s.state, { V: { right: 0.02 } }, { t1: 10 });
  assert.ok(a.ok, a.reason);
  const b = branch(m, s.state, { terminal: 'right', to: 0.05 });
  assert.ok(b.ok, b.reason);
  // the harness: the polarization cell and the concentration cell, each held at a voltage
  for (const d of [def, electrolyte({ c0: 300, left: { V: 0, ...bath(100) }, right: { V: 0.01, ...bath(1000) } })]) {
    const mm = compile(d), ss = solve(mm, null);
    assert.ok(ss.ok, ss.reason);
    const r = checkConsistency(mm, ss.state, { terminal: 'right' });
    assert.ok(r.ok && r.checks.every((q) => q.pass !== false), r.checks.map((q) => `${q.name}: ${q.pass} ${q.note ?? ''}`).join('\n'));
  }
  // mirrored (the drive at the left, the current reversed) and reordered
  const I = sol.terminals.right.current;
  const mir = solved(electrolyte({ left: { V: 0.01, ...li(1000) }, right: { V: 0, ...li(1000) } }));
  assert.ok(Math.abs(mir.sol.terminals.left.current / I - 1) < 1e-9, `mirrored: ${mir.sol.terminals.left.current} vs ${I}`);
  const rev = solved(electrolyte({ right: { V: 0.01, ...li(1000) }, order: 'reversed' }));
  assert.ok(Math.abs(rev.sol.terminals.right.current / I - 1) < 1e-12, 'reordered');
  // the mesh instrument: the current at hmin × 10 and / 10 (uniform cells, L/10 … L/1000): second order
  const at = (h) => solved(electrolyte({ right: { V: 0.01, ...li(1000) }, grid: { hmin: h, hmax: h } })).sol.terminals.right.current;
  const Is = [at(1e-5), at(1e-6), at(1e-7)];
  assert.ok(Math.abs(Is[2] / Is[1] - 1) < 1e-4 && Math.abs((Is[0] - Is[1]) / (Is[1] - Is[2])) > 50, `the mesh: ${Is}`);
});

test('maxwellStefan: its spelling, and what is refused by name', () => {
  const refuses = (edit, pattern, base = electrolyte) => { const d = base(); edit(d); assert.throws(() => compile(d), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`); };
  const ms = (d) => d.materials.el.maxwellStefan;
  refuses((d) => { d.materials.el.species['Li+'].D = 1e-9; }, /takes Maxwell–Stefan's Đ .* in place of each species' D/);
  refuses((d) => { delete ms(d).D['Li+|X-']; }, /no Đ for 'Li\+\|X-'/);
  refuses((d) => { ms(d).D['S|Li+'] = 1e-9; }, /the pair is given twice/);
  refuses((d) => { ms(d).frame = 'lab'; }, /frame must be 'volume'/);
  // the solvent's frame, renamed: every species moves, the volume-averaged velocity solved
  refuses((d) => { ms(d).solvent = 'S'; }, /solvent: the solvent's frame is gone: every species of the mixture moves/);
  refuses((d) => { ms(d).frame = 'solvent'; }, /frame: the solvent's frame is gone/);
  refuses((d) => { ms(d).frame = 'mass'; }, /the mass frame is planned/);
  refuses((d) => { d.materials.el.statistics = [{ type: 'debye-huckel', species: ['Li+', 'X-'], a: 3e-10, epsr: 78.5 }]; }, /under a statistics model is planned/);
  refuses((d) => { d.regions[0].velocity = 1e-6; }, /under Maxwell–Stefan, is planned/);
  // the closure: required, one of two forms, every species' volume, some room taken; c0 keeps it
  refuses((d) => { delete ms(d).closure; }, /closure: the mixture's volume follows a closure, which must be given/);
  refuses((d) => { ms(d).closure = { total: 1e4, volumes: { S: 1e-4 } }; }, /closure: one of closure: \{ total: c_T \}/);
  refuses((d) => { delete ms(d).closure.volumes['X-']; }, /closure\.volumes\.X-: every species of the mixture takes a partial molar volume/);
  refuses((d) => { ms(d).closure.volumes.S = 0; }, /closure\.volumes: no species takes room/);
  refuses((d) => { d.regions[0].c0.S = 9000; }, /c0: Σ v̄_i c_i = 0\.9000000000 at x = 0 m, where 'el''s closure holds it at 1/);
  refuses((d) => { ms(d).closure = { total: 1500 }; }, /the other species fill the closure's volume/);
  // an open end (a contact holding every species, a reservoir) keeps the closure; a port holding
  // every species, and a source of volume in a region open at both ends, are refused
  const tube = () => gas(['A', 'B'], { 'A|B': 1e-5 }, { c0: { A: 20 }, ends: { A: [24, 0.4], B: [16, 39.6] } });
  refuses((d) => { d.contacts.right.species.B.mu = RT * Math.log(39); }, /contacts\.right: it holds every species of 'gas' that takes room \(an open end, a reservoir of volume\), so its levels must keep the closure/, tube);
  refuses((d) => { d.ports = [{ name: 'p', region: 'tube', from: 4e-3, to: 6e-3, species: { A: { type: 'equilibrium', mu: RT * Math.log(20) }, B: { type: 'equilibrium', mu: RT * Math.log(20) } } }]; }, /ports\[0\]: it holds every species of 'gas' that takes room at x = .* planned/, tube);
  refuses((d) => { d.bulkReactions = [{ equation: 'A = 2 B', kf: { gas: 5 } }]; }, /bulkReactions\[0\]: it makes or takes volume in 'tube' .* open at both ends .* viscous drag/, tube);
  refuses((d) => { d.ports = [{ name: 'p', region: 'tube', from: 4e-3, to: 6e-3, species: { B: { type: 'exchange', k: 1, mu: 0 } } }]; }, /ports\[0\]: it passes 'B', which take room in 'tube', open at both ends/, tube);
});

// Two liquids evaporating up a tube into air that none of them dissolves (acetone and methanol at 328.5 K, 99.4 kPa, 23.8 cm: Taylor and Krishna's tube, Multicomponent Mass
// Transfer, from memory, not opened). At 2.7.0 no start was found: the air's level, carried down from the top, filled the mouth of the liquid, and the refusal asked for a
// smaller c0. The fluxes are held to Maxwell and Stefan's equations integrated here from the top: they must arrive at the liquid's composition.
test('a tube of three gases, two held at the bottom and the third stagnant: solved from no c0 or any, on Maxwell and Stefan\'s own equations', () => {
  const Tt = 328.5, rt = GAS_CONSTANT * Tt, cT = 99.4e3 / rt, names = ['acetone', 'methanol', 'air'], D = { 'acetone|methanol': 8.48e-6, 'acetone|air': 13.72e-6, 'methanol|air': 19.91e-6 }, L = 0.238;
  const hold = (x) => ({ type: 'equilibrium', mu: rt * Math.log(cT * x) });
  for (const [bottom, top] of [[[0.319, 0.528], [1e-6, 1e-6]], [[0.6, 0.39], [0.01, 0.02]], [[0.3, 0.3], [0.3, 0.2]]]) for (const c0 of [undefined, { acetone: 0.9 * cT, air: 0.05 * cT }]) {
    const r = apiCompile({ T: Tt, species: names.map((name) => ({ name, z: 0, cRef: 1 })), materials: { gas: { epsr: 0, species: Object.fromEntries(names.map((q) => [q, { mu0: 0 }])), maxwellStefan: { closure: { total: cT }, D } } },
      regions: [{ name: 'tube', material: 'gas', length: L, ...(c0 && { c0 }) }],
      contacts: { left: { species: { acetone: hold(bottom[0]), methanol: hold(bottom[1]), air: 'blocked' } }, right: { species: { acetone: hold(top[0]), methanol: hold(top[1]), air: hold(1 - top[0] - top[1]) } } } }).solve();
    assert.ok(r.ok, r.reason);
    const N = names.map((q) => r.flux[q][0]), Dij = (i, j) => D[`${names[Math.min(i, j)]}|${names[Math.max(i, j)]}`];
    assert.ok(Math.abs(N[2]) < 1e-9 * N[1], `the air stands still: ${N[2]}`);
    // c_T·dx_i/dz = Σ_j (x_i N_j − x_j N_i)/Đ_ij, from the top down by RK4
    const slope = (x) => x.map((xi, i) => x.reduce((t, xj, j) => (j === i ? t : t + (xi * N[j] - xj * N[i]) / Dij(i, j)), 0) / cT), n = 2000, h = -L / n;
    let x = [...top, 1 - top[0] - top[1]];
    for (let k = 0; k < n; k++) { const a = slope(x), b = slope(x.map((v, i) => v + (h / 2) * a[i])), c = slope(x.map((v, i) => v + (h / 2) * b[i])), d = slope(x.map((v, i) => v + h * c[i])); x = x.map((v, i) => v + (h / 6) * (a[i] + 2 * b[i] + 2 * c[i] + d[i])); }
    for (const i of [0, 1]) assert.ok(Math.abs(x[i] - bottom[i]) < 1e-3, `${names[i]} at the liquid ${x[i]}, held at ${bottom[i]} (fluxes ${N})`);
  }
});
