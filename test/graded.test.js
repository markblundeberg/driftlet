// Graded regions (Wave 2C; definition.js gradeOf, features.js): a species' μ°, c_ref and D and the
// region's ε as profiles { x, values } against the device's x, μ° and c_ref read at nodes, D and ε at
// segments' midpoints. 1.x's test/graded.test.js ported, on silicon's band data (src/data.js)
// where 1.x's had a toy's.
//
// Closed forms, each with its boundary conditions and range, stated before testing:
// - One neutral species A (φ-free) in a region whose μ° rises linearly by Δμ over L, its μ held at
//   μ_L and μ_R by the two contacts: Scharfetter–Gummel is exact for a linear potential on any grid,
//   N = (D/L)[B(Δ)c_L − B(−Δ)c_R], Δ = Δμ/RT, c_L = c_ref e^{μ_L/RT}, c_R = c_ref e^{(μ_R − Δμ)/RT};
//   Δμ from 0.01 to 20 RT.
// - At one level μ at both ends, whatever the profiles: N = 0 exactly and c = c_ref(x)e^{(μ − μ°(x))/RT}.
// - A uniform μ° with D rising linearly D₀ → D₁, A held at c_L, c_R: N = (c_L − c_R)/∫dx/D,
//   ∫dx/D = L ln(D₁/D₀)/(D₁ − D₀); second order in h (D at midpoints).
// - A dielectric (no species) between two metals, ε_r rising linearly e₀ → e₁ over d, behind a
//   Helmholtz C_H at each face: D = ΔV/(∫dx/(ε₀ε_r) + 2/C_H), ∫ = d ln(e₁/e₀)/(ε₀(e₁ − e₀)); second
//   order in h.
// - A graded-gap p layer between two contacts holding both carriers at V = 0: μ̄ flat, no current,
//   n p = N_c(x)N_v e^{−(μ°_e(x) + μ°_h(x))/RT} (Boltzmann; the layer non-degenerate, p/N_v ~ 1e-2).
// - A graded pn diode: Z(ω → 0) = dV/dI, an identity of any steady state, read by central
//   differences (truncation (δV/V_T)²/6 ~ 2.5e-6 at δV = 0.1 mV, Richardson removes it).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { impedance } from '../src/impedance.js';
import { advance } from '../src/advance.js';
import { solution } from '../src/readout.js';
import * as P from '../src/probe.js';
import { checkConsistency } from './consistency.js';
import { semiconductor } from '../src/data.js';
import { FARADAY as F, GAS_CONSTANT, EPS0 } from '../src/constants.js';
import { fermiHalf } from '../src/fermi.js';

const T = 298.15, RT = GAS_CONSTANT * T;
const B = (x) => (Math.abs(x) < 1e-12 ? 1 - x / 2 : x / Math.expm1(x));
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const D = 1e-9, L = 10e-6, cRef = 1000;
const neutral = ({ mu0, muL, muR, grade, grid = { hmin: 5e-9, hmax: 0.5e-6, ratio: 1.2 } }) => ({
  T,
  species: [{ name: 'A', z: 0, cRef }],
  materials: { m: { epsr: 0, species: { A: { D, mu0: 0 } } } },
  regions: [{ material: 'm', length: L, grade: grade ?? { A: { mu0: { x: [0, L], values: [0, mu0] } } } }],
  contacts: { left: { species: { A: { type: 'equilibrium', mu: muL } }, phi: 'neutral' }, right: { species: { A: { type: 'equilibrium', mu: muR } }, phi: 'neutral' } },
  grid,
});
// the flux at the left contact: its held box's supply (mol/m²/s, into the device)
const flux = (m, s) => solution(m, s.state).supply.find((x) => x.key === 'eta@0:0').value;
const cAt = (m, s, g) => { const st = m.layout.stores.find((x) => x.id === `amount@${g}:0`); return solution(m, s.state).workspace.amount[st.index] / st.measure; };

test('graded μ°: a neutral species down a linear μ° carries the exact Scharfetter–Gummel flux on any grid; at one level, nothing, and c = c_ref(x)e^{(μ − μ°(x))/RT}', () => {
  for (const grid of [{ hmin: 5e-9, hmax: 0.5e-6, ratio: 1.2 }, { hmin: 5e-8, hmax: 5e-7 }, { hmin: 5e-10, hmax: 2e-7, ratio: 1.1 }]) {
    for (const [dmu, muL, muR] of [[5 * RT, 0, -RT], [-3 * RT, 0, RT], [20 * RT, 2 * RT, -RT], [0.01 * RT, 0, -0.5 * RT]]) {
      const m = compile(neutral({ mu0: dmu, muL, muR, grid })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const d = dmu / RT, cL = cRef * Math.exp(muL / RT), cR = cRef * Math.exp((muR - dmu) / RT), want = (D / L) * (B(d) * cL - B(-d) * cR);
      assert.ok(Math.abs(flux(m, s) / want - 1) < 1e-9, `${JSON.stringify(grid)}, Δμ° ${d} RT: ${flux(m, s)} vs ${want}`);
    }
  }
  const grade = { A: { mu0: { x: [0, 0.3 * L, 0.5 * L, L], values: [0, 8 * RT, -4 * RT, 2 * RT] }, cRef: { x: [0, L], values: [1000, 50] } } };
  const m = compile(neutral({ muL: RT, muR: RT, grade })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  assert.ok(Math.abs(flux(m, s)) < 1e-25, `flux at one level ${flux(m, s)}`);
  const x = m.spec.grid.x;
  for (let g = 0; g < x.length; g++) {
    const prof = (xs, vs) => { if (x[g] <= xs[0]) return vs[0]; for (let k = 1; k < xs.length; k++) if (x[g] <= xs[k]) return vs[k - 1] + ((vs[k] - vs[k - 1]) * (x[g] - xs[k - 1])) / (xs[k] - xs[k - 1]); return vs.at(-1); };
    const mu0 = prof(grade.A.mu0.x, grade.A.mu0.values), cr = prof(grade.A.cRef.x, grade.A.cRef.values);
    assert.ok(Math.abs(cAt(m, s, g) / (cr * Math.exp((RT - mu0) / RT)) - 1) < 1e-12, `c at x = ${x[g]}`);
  }
  none(P.chemicalGauge(neutral({ muL: RT, muR: 0, grade }), [0.6]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
});

test('graded c_ref off equilibrium: c_ref = c₀e^{kx} at every node of a uniform grid makes −ln c_ref linear there, so the flux is Scharfetter–Gummel\'s exactly, N = (D/L)[B(Δ)c_L − B(−Δ)c_R], Δ = −kL', () => {
  // (A held at c_L and c_R, its μ° uniform: N = −D(∂c/∂x − c ∂ln c_ref/∂x), a drift down −ln c_ref;
  // the profile a table at the nodes' x, read exactly there)
  const n = 50, h = L / n, kx = -3 / L, cL = 400, cR = 900;
  const xs = Array.from({ length: n + 1 }, (_, j) => j * h), crefs = xs.map((x) => 1000 * Math.exp(kx * x));
  const d = neutral({ muL: RT * Math.log(cL / crefs[0]), muR: RT * Math.log(cR / crefs[n]), grade: { A: { cRef: { x: xs, values: crefs } } }, grid: { hmin: h, hmax: h } });
  const m = compile(d), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const Dl = -kx * L, want = (D / L) * (B(Dl) * cL - B(-Dl) * cR);
  assert.ok(Math.abs(flux(m, s) / want - 1) < 1e-10, `${flux(m, s)} vs ${want}`);
});

test('graded D: a neutral species through a D rising linearly is a series of resistances, N = Δc/∫dx/D, second order in h', () => {
  const D0 = 1e-9, D1 = 4e-9, cL = 500, cR = 100, want = (cL - cR) / ((L * Math.log(D1 / D0)) / (D1 - D0));
  const errs = [L / 20, L / 80, L / 320].map((h) => {
    const d = neutral({ muL: RT * Math.log(cL / cRef), muR: RT * Math.log(cR / cRef), grade: { A: { D: { x: [0, L], values: [D0, D1] } } }, grid: { hmin: h, hmax: h } });
    const m = compile(d), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return Math.abs(flux(m, s) / want - 1);
  });
  assert.ok(errs[2] < 1e-5 && errs[1] < errs[0] / 12 && errs[2] < errs[1] / 12, `second order: ${errs}`);
});

test('graded ε: a dielectric between two metals holds D = ΔV/(∫dx/(ε₀ε_r) + 2/C_H), second order in h; its impedance at 1 kHz that capacitance', () => {
  const d = 20e-9, e0 = 3.9, e1 = 25, dV = 0.3, CH = 100, face = { phi: { type: 'capacitive', C: CH }, zeroCharge: 0 };
  const want = dV / ((d * Math.log(e1 / e0)) / (EPS0 * (e1 - e0)) + 2 / CH);
  const def = (h) => ({
    T, species: [{ name: 'e-', z: -1 }],
    materials: { Al: { conductor: { species: 'e-', conductivity: 3.5e7 } }, ox: { epsr: e0, species: {} } },
    regions: [{ material: 'Al', length: 50e-9 }, { material: 'ox', length: d, grade: { epsr: { x: [50e-9, 50e-9 + d], values: [e0, e1] } } }, { material: 'Al', length: 50e-9 }],
    interfaces: [face, face],
    contacts: { left: { V: dV, terminal: 'e-', species: { 'e-': 'equilibrium' } }, right: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } } },
    grid: { hmin: h, hmax: h },
  });
  const plate = (m, s) => { const st = m.layout.stores.find((x) => x.id === 'surface@0'); return Math.abs(st.charge * solution(m, s.state).workspace.amount[st.index] * F); };
  const errs = [d / 10, d / 40, d / 160].map((h) => {
    const m = compile(def(h)), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return Math.abs(plate(m, s) / want - 1);
  });
  assert.ok(errs[2] < 5e-5 && errs[1] < errs[0] / 12 && errs[2] < errs[1] / 12, `second order: ${errs}`);
  const m = compile(def(d / 160)), s = solve(m, null), C = plate(m, s) / dV;
  const z = impedance(m, s.state, { terminals: ['right'], omegas: [2 * Math.PI * 1e3] });
  assert.ok(z.ok);
  assert.ok(Math.abs(Math.abs(z.Y.im[0]) / (2 * Math.PI * 1e3) / C - 1) < 1e-6 && Math.abs(z.Y.re[0]) < 1e-6 * Math.abs(z.Y.im[0]), `Y (${z.Y.re[0]}, ${z.Y.im[0]}) for C ${C}`);
});

// A graded-gap silicon layer (src/data.js's Si at 300 K): e⁻'s μ° falling 15 kJ/mol and N_c falling a
// third, h⁺'s μ° rising 12 kJ/mol, across 2 µm: the band edges tilt by different amounts (the
// quasi-fields), the gap widening by −3 kJ/mol... narrowing: Δ(μ°_e + μ°_h) = −3 kJ/mol
const si = semiconductor('Si', { T: 300 }), Nc = si.materials.Si.species['e-'].cRef, Nv = si.materials.Si.species['h+'].cRef, Eg = si.materials.Si.species['h+'].mu0;
const gapFrom = (x0) => ({
  'e-': { mu0: { x: [x0, x0 + 2e-6], values: [0, -15e3] }, cRef: { x: [x0, x0 + 2e-6], values: [Nc, (2 / 3) * Nc] } },
  'h+': { mu0: { x: [x0, x0 + 2e-6], values: [Eg, Eg + 12e3] } },
});
const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
const layer = (grade, extra = {}) => ({
  T: 300, species: si.species, materials: si.materials,
  regions: [{ material: 'Si', length: 2e-6, fixedCharge: -F * 0.166, grade, ...extra }], // N_A = 1e17 cm⁻³
  contacts: { left: hold, right: hold }, grid: { hmin: 1e-9, hmax: 20e-9 },
});

test('graded gap: at equilibrium μ̄ is flat, nothing flows, and n p = N_c(x)N_v e^{−(μ°_e + μ°_h)/RT}; the standard levels\' tilts sum to the gap\'s', () => {
  const RT300 = GAS_CONSTANT * 300, m = compile(layer(gapFrom(0))), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const sol = solution(m, s.state), x = m.spec.grid.x;
  assert.ok(Math.abs(sol.terminals.right.current) < 1e-12, `current ${sol.terminals.right.current}`);
  assert.ok(sol.mu['e-'].every((v) => Math.abs(v) < 1e-9) && sol.mu['h+'].every((v) => Math.abs(v) < 1e-9), 'μ̄ flat');
  const c = (g, i) => { const st = m.layout.stores.find((q) => q.id === `amount@${g}:${i}`); return sol.workspace.amount[st.index] / st.measure; };
  for (let g = 0; g < x.length; g++) {
    const f = x[g] / 2e-6, ni2 = Nc * (1 - f / 3) * Nv * Math.exp(-(Eg + 12e3 * f - 15e3 * f) / RT300);
    assert.ok(Math.abs((c(g, 0) * c(g, 1)) / ni2 - 1) < 1e-9, `n p at x = ${x[g]}`);
    assert.ok(c(g, 1) / Nv < 0.05, 'non-degenerate');
  }
});

test('graded gap: a face beside a graded region aligns by the standard levels at its edge', () => {
  // (the graded region's e⁻ μ° at its edge 3 kJ/mol, not its material's 0)
  const grade = gapFrom(1e-6);
  grade['e-'].mu0 = { x: [1e-6, 3e-6], values: [3e3, -15e3] };
  const def = layer(grade);
  def.regions.unshift({ material: 'Si', length: 1e-6, fixedCharge: -F * 0.166 });
  def.interfaces = [{ step: { species: 'e-', value: 2000 } }];
  const m = compile(def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  // the step is e⁻'s standard level μ° + zFφ across the face: μ° there is the graded region's at its edge
  const sol = solution(m, s.state), g = m.spec.grid.regionStart[1];
  const jump = (3e3 - F * sol.phi[g]) - (0 - F * sol.phi[g - 1]);
  assert.ok(Math.abs(jump - 2000) < 1e-6, `${jump}`);
});

// a pn diode whose p side is graded (its gap narrowing toward the right contact), recombining
const diode = (V, grade = gapFrom(1e-6)) => ({
  T: 300, species: si.species, materials: si.materials,
  regions: [{ material: 'Si', length: 1e-6, fixedCharge: F * 1.66 }, { material: 'Si', length: 2e-6, fixedCharge: -F * 0.166, ...(grade && { grade }) }],
  interfaces: [{ dipole: 0 }],
  contacts: { left: hold, right: { ...hold, V } },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e9 } }],
  grid: { hmin: 1e-9, hmax: 20e-9 },
});

test('graded gap: the impedance at low frequency is the steady state\'s dV/dI, by Richardson on central differences; grading moves it; the consistency harness', () => {
  const V = 0.45, I = (v, grade) => { const m = compile(diode(v, grade)), s = solve(m, null); assert.ok(s.ok, s.reason); return solution(m, s.state).terminals.right.current; };
  const Rdc = (grade) => {
    const r = (dV) => (2 * dV) / (I(V + dV, grade) - I(V - dV, grade));
    return (4 * r(5e-5) - r(1e-4)) / 3;
  };
  const graded = Rdc(gapFrom(1e-6)), m = compile(diode(V)), s = solve(m, null);
  const z = impedance(m, s.state, { terminals: ['right'], omegas: [2 * Math.PI * 1e-3] });
  assert.ok(z.ok);
  const Re = z.Y.re[0] / (z.Y.re[0] ** 2 + z.Y.im[0] ** 2);
  assert.ok(Math.abs(Re / graded - 1) < 1e-7, `Re Z ${Re} vs dV/dI ${graded}`);
  assert.ok(Math.abs(Rdc(null) / graded - 1) > 0.05, 'grading moves it');
  const r = checkConsistency(m, s.state, { terminal: 'right' });
  assert.ok(r.ok && r.checks.filter((c) => c.pass === true).length >= 3, r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  // a transient settles where the steady solve goes
  const m0 = compile(diode(0)), s0 = solve(m0, null), a = advance(m0, s0.state, { V: { right: 0.4 } }, { t1: 1e-2 });
  const st = solve(m0, s0.state, { V: { right: 0.4 } });
  assert.ok(a.ok && st.ok, a.reason ?? st.reason);
  assert.ok(Math.abs(solution(m0, a.state).terminals.right.current / solution(m0, st.state).terminals.right.current - 1) < 1e-5, 'settled');
});

test('graded μ° and c_ref under Fermi–Dirac: at one level, c = c_ref(x)𝓕_{1/2}((μ − μ°(x))/RT) and nothing flows; off it, the probes (the graded ratio in the flux\'s slopes)', () => {
  const grade = { A: { mu0: { x: [0, L], values: [-2 * RT, 3 * RT] }, cRef: { x: [0, 0.5 * L, L], values: [1000, 300, 2000] } } };
  const fd = (muL, muR) => { const d = neutral({ muL, muR, grade }); d.materials.m.statistics = [{ type: 'fermi-dirac', species: ['A'] }]; return d; };
  const m = compile(fd(2 * RT, 2 * RT)), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  assert.ok(Math.abs(flux(m, s)) < 1e-22, `flux ${flux(m, s)}`);
  const x = m.spec.grid.x;
  for (let g = 0; g < x.length; g += 7) {
    const f = x[g] / L, mu0 = -2 * RT + 5 * RT * f, cr = f <= 0.5 ? 1000 - 1400 * f : 300 + 3400 * (f - 0.5);
    assert.ok(Math.abs(cAt(m, s, g) / (cr * fermiHalf((2 * RT - mu0) / RT)) - 1) < 1e-12, `c at x = ${x[g]}`);
  }
  const off = compile(fd(3 * RT, -RT));
  none(P.derivatives(off), 'derivatives');
  for (const [kind, v] of Object.entries(P.byKind(off, { samples: 4 }))) none(v.violations, kind);
  const so = solve(off, null);
  assert.ok(so.ok && flux(off, so) > 0, so.reason);
});

test('the band data (src/data.js): silicon is Green 1990\'s set, n_i(T) against his Table I from 150 to 500 K and n p = n_i² in a device; Ge and GaAs near the n_i Sze quotes', () => {
  const RT300 = GAS_CONSTANT * 300, perCm3 = (n) => (n * 1e6) / 6.02214076e23;
  const niOf = (name, T) => { const mat = semiconductor(name, { T }).materials[name].species; return Math.sqrt(mat['e-'].cRef * mat['h+'].cRef * Math.exp(-mat['h+'].mu0 / (GAS_CONSTANT * T))) / perCm3(1); };
  // (silicon at 300 K: √(N_c N_v)·e^{−E_g/2kT} from Table I's 2.86e19, 3.10e19 cm⁻³ and 1.1242 eV, by
  // hand 1.0739e10 cm⁻³, where Table I prints 1.07e10; it was 9.65e9 (Altermatt 2003, via
  // PVEducation) before Green's set was opened and taken whole: Nc, Nv and Eg from one source)
  assert.ok(Math.abs(niOf('Si', 300) / 1.0739e10 - 1) < 1e-4, `Si n_i(300 K) ${niOf('Si', 300)}`);
  // n_i(T) and E_g(T) through Green's laws (eqs. 14, 15, Table IV) against his Table I, M. A. Green,
  // J. Appl. Phys. 67, 2944 (1990), opened: n_i within 1% (three digits printed), E_g within 0.5 meV
  const table = [[150, 3.16e-1, 1.1579], [200, 5.03e4, 1.1483], [250, 7.59e7, 1.1367], [300, 1.07e10, 1.1242], [350, 3.92e11, 1.1104], [400, 6.00e12, 1.0968], [450, 5.11e13, 1.0832], [500, 2.89e14, 1.0695]];
  for (const [T, ni, Eg] of table) {
    assert.ok(Math.abs(niOf('Si', T) / ni - 1) < 0.01, `Si n_i(${T} K) ${niOf('Si', T)} vs Table I's ${ni}`);
    const gap = semiconductor('Si', { T }).materials.Si.species['h+'].mu0 / F;
    assert.ok(Math.abs(gap - Eg) < 5e-4, `Si E_g(${T} K) ${gap} vs Table I's ${Eg}`);
  }
  // (Ge's and GaAs's quoted n_i and tolerances: 1.x's test/data.test.js, Sze 2nd ed.'s, not opened)
  for (const [name, ni, tol] of [['Ge', 2.4e13, 0.1], ['GaAs', 1.79e6, 0.15]]) {
    assert.ok(Math.abs(niOf(name, 300) ** 2 / ni ** 2 - 1) < 2 * tol + tol * tol, `${name}: n_i ${niOf(name, 300)} vs ${ni}`);
  }
  // and through a device: an intrinsic silicon slab between contacts holding both carriers at V = 0
  const lib = semiconductor('Si', { T: 300 }), mat = lib.materials.Si.species, want = mat['e-'].cRef * mat['h+'].cRef * Math.exp(-mat['h+'].mu0 / RT300);
  const m = compile({ T: 300, species: lib.species, materials: lib.materials, regions: [{ material: 'Si', length: 1e-6 }],
    contacts: { left: hold, right: hold }, grid: { hmin: 1e-8, hmax: 1e-7 } });
  const s = solve(m, null), ws = solution(m, s.state).workspace, amt = (i) => { const st = m.layout.stores.find((q) => q.id === `amount@20:${i}`); return ws.amount[st.index] / st.measure; };
  assert.ok(s.ok, s.reason);
  assert.ok(Math.abs((amt(0) * amt(1)) / want - 1) < 1e-9, `Si in a device: n p ${amt(0) * amt(1)} vs n_i² ${want}`);
});

test('grade: what it refuses, and says why', () => {
  const bad = (grade, pattern) => refuses(neutral({ grade, muL: 0, muR: 0 }), pattern);
  bad({ B: { mu0: { x: [0], values: [0] } } }, /grade\.B: unknown species 'B'/);
  bad({ A: { D: { x: [0, L], values: [1e-9, 0] } } }, /grade\.A\.D\.values\[1\] must be a diffusion coefficient > 0/);
  bad({ epsr: { x: [0, L], values: [2, 3] } }, /grade\.epsr: 'm' is strictly neutral/);
  bad({ A: { D: { x: [0], values: [1e-9] }, eps: 1 } }, /grade\.A\.eps: not a field here/);
  bad({ A: { cRef: { x: [0, L], values: [1, 0] } } }, /grade\.A\.cRef\.values\[1\] must be a concentration > 0/);
  bad({ A: { mu0: '3' } }, /grade\.A\.mu0 must be a number or a profile/);
  bad({ A: { D: -1e-9 } }, /grade\.A\.D must be a diffusion coefficient > 0 \(m²\/s\), got -1e-9/);
  bad({ A: 'x' }, /grade\.A must be \{ mu0, cRef, D \}/);
  bad({ A: { mu0: { x: [0, 0], values: [0, 1] } } }, /strictly increasing/);
  const lat = neutral({ grade: { A: { cRef: { x: [0, L], values: [1000, 50] } } }, muL: 0, muR: 0 });
  lat.materials.m.statistics = [{ type: 'lattice', species: ['A'], cMax: 5000 }];
  refuses(lat, /only an ideal or Fermi–Dirac species' cRef can be graded/);
});

test('a grade given as a number is that value across the region: a D, a μ° and an εr each the same as a material written with it', async () => {
  const { compile: compileApi } = await import('../src/index.js');
  const { ohmic, semiconductor: semi, units } = await import('../src/kit.js');
  const base = semi('Si'), m = base.materials.Si;
  const D = m.species['e-'].D / 3, mu0 = m.species['e-'].mu0 + 0.05 * F, epsr = 2 * m.epsr;
  const bar = (library, material, grade) => ({ T: 300, library: [library], regions: [{ name: 'n', material, length: 4e-6, donors: units.perCm3(1e16), acceptors: { x: [0, 4e-6], values: [units.perCm3(3e16), 0] }, grade }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, grid: { hmin: 2e-9, hmax: 50e-9 } });
  // (the same Si, its electrons' D and μ° and its εr written into a material of its own)
  const own = { ...base, materials: { Si2: { ...m, epsr, species: { ...m.species, 'e-': { ...m.species['e-'], D, mu0 } } } } };
  const a = compileApi(bar(base, 'Si', { species: { 'e-': { D, mu0 } }, epsr })).solve({ V: { right: 0.3 } });
  const b = compileApi(bar(own, 'Si2')).solve({ V: { right: 0.3 } });
  assert.ok(a.ok && b.ok, a.reason ?? b.reason);
  const rel = Math.abs(a.terminals.right.current / b.terminals.right.current - 1);
  assert.ok(rel < 1e-9, `graded by numbers ${a.terminals.right.current} against the material ${b.terminals.right.current}`);
  // (and each value took effect: the plain material's current differs)
  const plain = compileApi(bar(base, 'Si')).solve({ V: { right: 0.3 } });
  assert.ok(Math.abs(plain.terminals.right.current / b.terminals.right.current - 1) > 0.01);
});
