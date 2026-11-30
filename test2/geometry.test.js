// Cross-section geometry (Wave 2C): a device whose cross-section A(x) varies, spherical or
// cylindrical shells about a centre r0 to the left of x = 0, or a profile; the conservation laws
// hold for the totals through it (flux × A through each face of a box, ∫A dx in it). Each
// segment's transport is weighted by its length over ∫dx/A, so steady diffusion between nodes is
// exact; a face's laws, per area, act through A there. Ported from 1.x's test/geometry.test.js,
// each closed form with its boundary conditions and range stated beside it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { branch } from '../src2/branch.js';
import * as P from '../src2/probe.js';
import { checkConsistency } from './consistency.js';
import { FARADAY as F, GAS_CONSTANT, EPS0 } from '../src2/constants.js';

const T = 298.15, RT = GAS_CONSTANT * T, Dx = 1e-9;
// A neutral species X between an electrode (left, at r0) that holds it at cIn and the bulk (right)
// at cOut; with no cIn the left end connects nothing (a sphere's centre).
export const shell = (geometry, L, { cIn, cOut, grid = { hmin: L / 200, hmax: L / 20, ratio: 1.3 }, c0 = 1 } = {}) => ({
  T, ...(geometry && { geometry }),
  species: [{ name: 'X', z: 0, cRef: 1000 }],
  materials: { m: { epsr: 0, species: { X: { D: Dx, mu0: 0 } } } },
  regions: [{ name: 'm', material: 'm', length: L, c0: { X: c0 } }],
  contacts: {
    left: cIn === undefined ? {} : { species: { X: { type: 'equilibrium', mu: RT * Math.log(cIn / 1000) } } },
    right: { species: { X: { type: 'equilibrium', mu: RT * Math.log(cOut / 1000) } } },
  },
  grid,
});
// what a contact supplies of X into the device (mol/s through the cross-section)
const supplied = (m, state, side) => solution(m, state).supply.find((s) => s.terminal === side && s.kind === 'supply').value;

test('steady diffusion to a sphere, 4πDΔc/(1/r₀ − 1/r₁), and to a cylinder, 2πDΔc/ln(r₁/r₀): exact on any grid', () => {
  // (the steady diffusion equation ∇·(D∇c) = 0 between r₀ (c = cIn) and r₁ = r₀ + L (c = cOut),
  // for any r₀ > 0, L > 0: c = cIn + Δc·(1/r₀ − 1/r)/(1/r₀ − 1/r₁) in a sphere, ln(r/r₀)/ln(r₁/r₀)
  // in a cylinder (per metre of length); a dilute species, D uniform. Each segment's ∫dx/A makes
  // it exact node by node, whatever the grid, so three grids and to rounding)
  const r0 = 5e-6, L = 200e-6, r1 = r0 + L, cOut = 2, cIn = 1e-3;
  for (const grid of [{ hmin: L / 200, hmax: L / 20, ratio: 1.3 }, { hmin: L / 8, hmax: L / 8 }, { hmin: L / 2000, hmax: L / 100, ratio: 1.05 }]) {
    const sm = compile(shell({ type: 'spherical', r0 }, L, { cIn, cOut, grid })), s = solve(sm, null);
    assert.ok(s.ok, s.reason);
    const cm = compile(shell({ type: 'cylindrical', r0 }, L, { cIn, cOut, grid })), c = solve(cm, null);
    assert.ok(c.ok, c.reason);
    const wantS = (4 * Math.PI * Dx * (cOut - cIn)) / (1 / r0 - 1 / r1), wantC = (2 * Math.PI * Dx * (cOut - cIn)) / Math.log(r1 / r0);
    // (the left contact supplies −flux: the electrode draws X in)
    assert.ok(Math.abs(-supplied(sm, s.state, 'left') / wantS - 1) < 1e-10, `sphere: ${-supplied(sm, s.state, 'left')} vs ${wantS} mol/s`);
    assert.ok(Math.abs(supplied(sm, s.state, 'right') / wantS - 1) < 1e-10, 'sphere: what the bulk supplies');
    assert.ok(Math.abs(-supplied(cm, c.state, 'left') / wantC - 1) < 1e-10, `cylinder: ${-supplied(cm, c.state, 'left')} vs ${wantC} mol/(m·s)`);
    // the 1/r profile node by node (μ = RT ln(c/c_ref))
    const sol = solution(sm, s.state), x = sol.x;
    for (const g of [1, x.length >> 1, x.length - 2]) {
      const r = r0 + x[g], want = cIn + ((cOut - cIn) * (1 / r0 - 1 / r)) / (1 / r0 - 1 / r1);
      assert.ok(Math.abs((1000 * Math.exp(sol.mu.X[g] / RT)) / want - 1) < 1e-10, `sphere at r = ${r}`);
    }
  }
  // planar is the default, A = 1 m² reading as before: D Δc/L
  const pm = compile(shell(undefined, L, { cIn, cOut })), p = solve(pm, null);
  assert.ok(Math.abs(-supplied(pm, p.state, 'left') / ((Dx * (cOut - cIn)) / L) - 1) < 1e-12);
});

test('diffusion into a spherical electrode after a step: Cottrell plus the spherical term, D c (1/√(πDt) + 1/r₀) per area', () => {
  // (∂c/∂t = D∇²c for r > r₀, c = c at t = 0, c(r₀) = 0 for t > 0, c → c far away: the flux per area
  // into the sphere is D c (1/√(πDt) + 1/r₀) exactly, for all t, semi-infinite. The bulk is held
  // 400 µm out, far beyond √(Dt) ≈ 3 µm at 10 ms; halving the cells cuts the error about fourfold)
  const r0 = 10e-6, L = 400e-6, c = 1, A0 = 4 * Math.PI * r0 * r0;
  const err = [1, 2].map((k) => {
    const m = compile(shell({ type: 'spherical', r0 }, L, { cIn: 1e-9, cOut: c, c0: c, grid: { hmin: 0.02e-6 / k, hmax: 20e-6 / k, ratio: 1 + 0.1 / k } }));
    let state = null, t0 = 0;
    return [1e-3, 1e-2].map((t) => {
      const a = advance(m, state, {}, { t0, t1: t, rtol: 1e-5 });
      assert.ok(a.ok, a.reason);
      state = a.state; t0 = t;
      const want = Dx * c * (1 / Math.sqrt(Math.PI * Dx * t) + 1 / r0) * A0;
      return Math.abs(-supplied(m, state, 'left') / want - 1);
    });
  });
  assert.ok(err[1].every((e, j) => e < 3e-4 && err[0][j] / e > 3), `errors ${err}`);
});

test('a sphere filling from its surface, centre at x = 0: the uptake 1 − (6/π²) Σ e^(−n²π²Dt/R²)/n²', () => {
  // (∂c/∂t = D∇²c in r < R, c = 0 at t = 0, c(R) = c_s for t > 0, regular at the centre: Crank's
  // uptake fraction, every t; the centre a contact connecting nothing, A = 0 there. It starts at
  // 1e-12 c_s, 1.x's: the cold start puts each seeded store at its seed for the projection (from the
  // held edge's level, its Newton needed 27 iterations to climb down 12 decades, refused at 24))
  const R = 10e-6, cs = 1;
  const m = compile(shell({ type: 'spherical', r0: 0 }, R, { cOut: cs, c0: 1e-12, grid: { hmin: R / 400, hmax: R / 100, ratio: 1.1 } }));
  const full = (4 / 3) * Math.PI * R ** 3 * cs;
  let state = null, t0 = 0;
  for (const t of [0.005, 0.02, 0.1]) {
    const a = advance(m, state, {}, { t0, t1: t, rtol: 1e-5 });
    assert.ok(a.ok, a.reason);
    state = a.state; t0 = t;
    // (every box, the held surface's too: amounts lists the solved stretch's, without the held box)
    const ws = solution(m, state).workspace, held = m.layout.stores.reduce((q, st) => q + ws.amount[st.index], 0);
    let sum = 0;
    for (let n = 1; n < 200; n++) sum += Math.exp((-n * n * Math.PI * Math.PI * Dx * t) / (R * R)) / (n * n);
    const want = 1 - (6 / (Math.PI * Math.PI)) * sum;
    assert.ok(Math.abs(held / full / want - 1) < 2e-4, `t = ${t}: ${held / full} vs ${want}`);
  }
});

// a 1:1 salt about a sphere of radius a (the left contact at r₀ = a), the bulk held at the right
const salt = (geometry, L, left, { c = 1, grid, epsr = 78.5, D = 2e-9 } = {}) => ({
  T, geometry,
  species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
  materials: { water: { epsr, species: { 'K+': { D, mu0: 0 }, 'Cl-': { D, mu0: 0 } } } },
  regions: [{ material: 'water', length: L, c0: { 'K+': c, 'Cl-': c } }],
  contacts: {
    left,
    right: { V: 0, terminal: 'K+', species: { 'K+': { type: 'equilibrium', offset: (RT / F) * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: (-RT / F) * Math.log(c / 1000) } }, phi: 'bulk' },
  },
  grid,
});

test('Debye–Hückel around a charged sphere: ψ = ψ₀ (a/r) e^(−κ(r−a)), its charge 4πε a (1 + κa) ψ₀', () => {
  // (linearised Poisson–Boltzmann, ∇²ψ = κ²ψ outside a sphere of radius a held at ψ₀ ≪ RT/F, ψ → 0
  // far away (here 20 Debye lengths out): exact in the linear limit, ψ₀ = 0.1 mV; the grid's error
  // second order, its finest cells 0.005 nm against λ_D 9.6 nm)
  const a = 2e-9, c = 1, epsr = 78.5, eps = epsr * EPS0, psi0 = 1e-4;
  const kappa = Math.sqrt((2 * F * F * c) / (eps * RT)), L = 20 / kappa;
  const m = compile(salt({ type: 'spherical', r0: a }, L, { V: psi0, phi: 'pinned', zeroCharge: 0 }, { c, epsr, grid: { hmin: 0.005e-9, hmax: 0.5e-9, ratio: 1.05 } }));
  const s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const sol = solution(m, s.state), psi = (g) => sol.phi[g] - sol.phi.at(-1);
  for (const r of [a + 0.5 / kappa, a + 2 / kappa]) {
    const g = sol.x.findIndex((x) => a + x >= r), rr = a + sol.x[g];
    const want = (psi0 * a * Math.exp(-kappa * (rr - a))) / rr;
    assert.ok(Math.abs(psi(g) / want - 1) < 1e-3, `r − a = ${(rr - a) * kappa} Debye lengths: ${psi(g)} vs ${want} V`);
  }
  const Q = 4 * Math.PI * eps * a * (1 + kappa * a) * psi0;
  assert.ok(Math.abs(sol.terminals.left.charge / Q - 1) < 3e-4, `${sol.terminals.left.charge} vs ${Q} C`);
});

test('the impedance of a spherical electrode in a salt: a leaky spherical capacitor, Y = (σ + jωε)·4π/(1/r₀ − 1/r₁), exact on any grid', () => {
  // (two concentric spherical contacts, each holding both ions of a uniform 1:1 salt in equilibrium:
  // in small signal the charge density stays 0 (δρ obeys a screened diffusion with δρ = 0 at both
  // contacts), so δφ is the vacuum-like 1/r field and the current density is (σ + jωε)·δE, σ =
  // F²(D₊ + D₋)c/RT, at every ω; each segment's SG flux at uniform c and its displacement are exact
  // for it through ∫dx/A, so on any grid. A cylinder's 2π/ln(r₁/r₀) per metre likewise)
  const r0 = 10e-6, L = 90e-6, r1 = r0 + L, c = 1, epsr = 78.5, D = 2e-9;
  const sigma = (F * F * 2 * D * c) / RT, eps = epsr * EPS0;
  const left = { V: 0, terminal: 'K+', species: { 'K+': { type: 'equilibrium', offset: (RT / F) * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: (-RT / F) * Math.log(c / 1000) } }, phi: 'bulk' };
  const omegas = [1e2, 1e6, 1e8, 1e10];
  for (const [geometry, G] of [[{ type: 'spherical', r0 }, (4 * Math.PI) / (1 / r0 - 1 / r1)], [{ type: 'cylindrical', r0 }, (2 * Math.PI) / Math.log(r1 / r0)]]) {
    for (const grid of [{ hmin: L / 6, hmax: L / 6 }, { hmin: L / 300, hmax: L / 30, ratio: 1.2 }]) {
      const m = compile(salt(geometry, L, left, { c, epsr, D, grid })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const z = impedance(m, s.state, { terminals: ['left'], omegas });
      assert.ok(z.ok, z.reason);
      omegas.forEach((w, k) => {
        const want = [sigma * G, w * eps * G], y = [z.Y.re[k], z.Y.im[k]];
        assert.ok(Math.hypot(y[0] - want[0], y[1] - want[1]) / Math.hypot(...want) < 1e-9, `${geometry.type} at ${w} rad/s: Y ${y} vs ${want}`);
      });
    }
  }
});

test('a cross-section through the probes and every driver; a profile A(x) mirrored with the stack, and the species reordered, the same; the mesh instrument on the charged sphere', () => {
  const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
  const r0 = 10e-6, L = 90e-6, c = 1;
  const held = (V) => ({ V, terminal: 'K+', species: { 'K+': { type: 'equilibrium', offset: (RT / F) * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: (-RT / F) * Math.log(c / 1000) } }, phi: 'bulk' });
  const grid = { hmin: L / 300, hmax: L / 30, ratio: 1.2 };
  // the salt between concentric spheres, the inner at 2 mV: a DC path, an ionic current
  const def = salt({ type: 'spherical', r0 }, L, held(0.002), { c, grid }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  none(P.chemicalGauge(def, [0.3, -0.2]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
  const s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const st = stability(m, s.state, { modes: 2 }); // (biased: 'stable' by the dissipation certificate)
  assert.equal(st.verdict, 'stable', st.reason);
  assert.ok(st.modes[0].lambda.re < 0, 'its leading mode decays');
  const z = impedance(m, s.state, { terminals: ['left'], omegas: [1, 1e4, 1e8] });
  assert.ok(z.ok, z.reason);
  const a = advance(m, s.state, { V: { left: 0.004 } }, { t1: 1e-3 });
  assert.ok(a.ok, a.reason);
  const b = branch(m, s.state, { terminal: 'left', to: 0.01 });
  assert.ok(b.ok, b.reason);
  // the harness on two devices: the sphere, and a cylinder's shells
  for (const d of [def, salt({ type: 'cylindrical', r0 }, L, held(0.002), { c, grid })]) {
    const mm = compile(d), ss = solve(mm, null);
    assert.ok(ss.ok, ss.reason);
    const r = checkConsistency(mm, ss.state, { terminal: 'left' });
    assert.ok(r.ok && r.checks.every((q) => q.pass !== false), r.checks.map((q) => `${q.name}: ${q.pass} ${q.note ?? ''}`).join('\n'));
  }
  // a profile A(x), a pit narrowing 3e-6 → 1e-7 m², mirrored: the stack reversed and A(L − x), the
  // left contact's role taken by the right; the species listed the other way
  const prof = { area: { x: [0, L / 3, L], values: [3e-6, 2e-6, 1e-7] } };
  const I = (d, side) => { const mm = compile(d), ss = solve(mm, null); assert.ok(ss.ok, ss.reason); return solution(mm, ss.state).terminals[side].current; };
  const base = I(salt(prof, L, held(0.002), { c, grid }), 'left');
  const mir = salt({ area: { x: [0, (2 * L) / 3, L], values: [1e-7, 2e-6, 3e-6] } }, L, held(0), { c, grid: { ...grid } });
  mir.contacts = { left: held(0), right: held(0.002) };
  assert.ok(Math.abs(I(mir, 'right') / base - 1) < 1e-9, `mirrored: ${I(mir, 'right')} vs ${base} A`);
  const rev = salt(prof, L, held(0.002), { c, grid }); rev.species = [...rev.species].reverse();
  assert.ok(Math.abs(I(rev, 'left') / base - 1) < 1e-12, 'reordered');
  // the mesh instrument: Debye–Hückel's charge at hmin × 10 and / 10 (hmax 0.5 nm, λ_D/19): it moves
  // 2.9e-5, then 2.4e-6, converged in hmin; its 7e-5 from the closed form is the bulk's cells' (hmax
  // 0.05 nm: 5e-6)
  const a0 = 2e-9, epsr = 78.5, kappa = Math.sqrt((2 * F * F * c) / (epsr * EPS0 * RT));
  const Q = (h) => { const mm = compile(salt({ type: 'spherical', r0: a0 }, 20 / kappa, { V: 1e-4, phi: 'pinned', zeroCharge: 0 }, { c, epsr, grid: { hmin: h, hmax: 0.5e-9, ratio: 1.05 } })), ss = solve(mm, null); assert.ok(ss.ok, ss.reason); return solution(mm, ss.state).terminals.left.charge; };
  const Qs = [Q(0.05e-9), Q(0.005e-9), Q(0.0005e-9)];
  assert.ok(Math.abs(Qs[2] / Qs[1] - 1) < 1e-5 && Math.abs((Qs[0] - Qs[1]) / (Qs[1] - Qs[2])) > 8, `the mesh: ${Qs}`);
});

test('geometry: its spelling, and what is refused by name', () => {
  const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
  const L = 1e-4;
  refuses(shell({ type: 'conical', r0: 1e-6 }, L, { cIn: 1, cOut: 1 }), /geometry.type/);
  refuses(shell({ type: 'planar', r0: 1e-6 }, L, { cIn: 1, cOut: 1 }), /planar device has no centre/);
  refuses(shell({ type: 'spherical', r0: -1 }, L, { cIn: 1, cOut: 1 }), /r0/);
  refuses(shell({ area: { x: [0, L], values: [0, 0] } }, L, { cIn: 1, cOut: 1 }), /zero everywhere/);
  refuses(shell({ area: { x: [0, L / 2, L], values: [1, 0, 1] } }, L, { cIn: 1, cOut: 1 }), /vanishes inside the device/);
  // a sphere's centre: a contact there holds nothing
  refuses(shell({ type: 'spherical', r0: 0 }, L, { cIn: 1, cOut: 1 }), /zero at this end .* holds 'X's level/);
  // a profile reads A(x) piecewise linear: steady diffusion through it exact, ∫dx/A per segment
  const prof = { area: { x: [0, L], values: [2e-6, 5e-7] } }, R = ((L * Math.log(2e-6 / 5e-7)) / (2e-6 - 5e-7));
  for (const grid of [{ hmin: L / 5, hmax: L / 5 }, { hmin: L / 300, hmax: L / 30, ratio: 1.3 }]) {
    const m = compile(shell(prof, L, { cIn: 1, cOut: 0.2, grid })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    assert.ok(Math.abs(supplied(m, s.state, 'left') / ((Dx * 0.8) / R) - 1) < 1e-10, `a profile: ${supplied(m, s.state, 'left')} vs ${(Dx * 0.8) / R} mol/s`);
  }
});

test('a face\'s laws, per area, act through the cross-section there: a membrane at r_f in a sphere\'s salt, its resistance 1/(G·4πr_f²) in series with the shells\' spreading resistances, exact on any grid', () => {
  // (a uniform 1:1 salt of equal D between concentric spherical contacts, a capacitive membrane at
  // r_f passing each ion by a conductance G per area: with the ions' conductances in the bulk's own
  // ratio nothing polarises, so the concentration stays uniform and the steady current is ΔV/R,
  // R = (1/r₀ − 1/r_f)/(4πσ) + 1/(2G·4πr_f²) + (1/r_f − 1/r₁)/(4πσ), linear in ΔV and exact on any grid)
  const r0 = 10e-6, L1 = 30e-6, L2 = 60e-6, rf = r0 + L1, r1 = rf + L2, c = 1, D = 2e-9, G = 10, dV = 2e-3;
  const sigma = (F * F * 2 * D * c) / RT;
  const R = (1 / r0 - 1 / rf) / (4 * Math.PI * sigma) + 1 / (2 * G * 4 * Math.PI * rf * rf) + (1 / rf - 1 / r1) / (4 * Math.PI * sigma);
  const held = (V) => ({ V, terminal: 'K+', species: { 'K+': { type: 'equilibrium', offset: (RT / F) * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: (-RT / F) * Math.log(c / 1000) } }, phi: 'bulk' });
  for (const grid of [{ hmin: 5e-6, hmax: 5e-6 }, { hmin: 2e-7, hmax: 3e-6, ratio: 1.2 }]) {
    const def = {
      T, geometry: { type: 'spherical', r0 },
      species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
      materials: { water: { epsr: 78.5, species: { 'K+': { D, mu0: 0 }, 'Cl-': { D, mu0: 0 } } } },
      regions: [{ name: 'in', material: 'water', length: L1, c0: { 'K+': c, 'Cl-': c } }, { name: 'out', material: 'water', length: L2, c0: { 'K+': c, 'Cl-': c } }],
      interfaces: [{ phi: { type: 'capacitive', C: 0.01 }, species: { 'K+': { type: 'conductance', G }, 'Cl-': { type: 'conductance', G } } }],
      contacts: { left: held(dV), right: held(0) }, grid,
    };
    const m = compile(def), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const I = solution(m, s.state).terminals.left.current;
    assert.ok(Math.abs(I / (dV / R) - 1) < 1e-9, `${JSON.stringify(grid)}: ${I} vs ΔV/R ${dV / R} A`);
  }
});
