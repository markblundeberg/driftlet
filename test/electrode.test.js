// A metal electrode (Wave 2A, A2): a conductor region, a capacitive face beside it, and
// Butler–Volmer across that face, aimed at 1.x's Fe³⁺/Fe²⁺ thin-layer cell and its fold.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { solve, newton, bounded } from '../src/steady.js';
import { operatorWork, resetOperatorWork } from '../src/operator.js';
import { solution } from '../src/readout.js';
import * as P from '../src/probe.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
import { metal, held, feSpecies, feSpec, thinCell } from './electrode-fixtures.js';
export { feSpec };

// a Pt wire between two contacts: its carrier's level linear across it, one cell
const wire = (right, { L = 1e-6, sigma } = {}) => ({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { Pt: metal(sigma) }, regions: [{ material: 'Pt', length: L }],
  contacts: { left: held(), right: held(right) } });

test('a conductor: one carrier at a conductivity, ohmic: V = I·L/σ at a held current, I = V/(R + L/σ) behind R', () => {
  const L = 1e-6, sigma = 9.523809523809524e6;
  const m = compile(wire({ I: 5e9 }));
  assert.equal(m.spec.grid.nNodes, 3, 'a wire alone: one node between its ends, whatever its length');
  for (const I of [5e9, -2e8]) {
    const mm = compile(wire({ I })), s = solve(mm, null);
    assert.ok(s.ok, s.reason);
    near(solution(mm, s.state).terminals.right.V, (I * L) / sigma, 1e-13, `I ${I}: V = I·L/σ`);
  }
  const Rs = 1e-12, mr = compile(wire({ V: 1e-3, R: Rs })), sr = solve(mr, null);
  near(solution(mr, sr.state).terminals.right.current, 1e-3 / (Rs + L / sigma), 1e-13, 'behind R');
  // in time (before: every step refused, "singular Schur complement": the projection asked the
  // terminal, which stores nothing, to keep its storage, 0 = 0): a current step, a cold start, and
  // a step of the source behind R, each Ohm's law at once
  const a = advance(m, solve(m, null).state, { I: { right: -2e8 } }, { t1: 1e-6 });
  assert.ok(a.ok, a.reason);
  near(solution(m, a.state).terminals.right.V, (-2e8 * L) / sigma, 1e-13, 'a current step');
  const cold = advance(m, null, { I: { right: 1e9 } }, { t1: 1e-6 });
  assert.ok(cold.ok, cold.reason);
  near(solution(m, cold.state).terminals.right.V, (1e9 * L) / sigma, 1e-13, 'a cold start at a held current');
  const ar = advance(mr, sr.state, { V: { right: 2e-3 } }, { t1: 1e-6 });
  assert.ok(ar.ok, ar.reason);
  near(ar.state.terminals.right.current, 2e-3 / (Rs + L / sigma), 1e-13, 'a step behind R');
  for (const mm of [m, mr]) {
    assert.deepEqual(P.derivatives(mm), []);
    assert.deepEqual(P.electricalGauge(mm), []);
    for (const [kind, v] of Object.entries(P.byKind(mm, { samples: 2 }))) assert.deepEqual(v.violations, [], kind);
  }
});

test('a conductor takes no μ°, c0, fixed charge or grid, and its contact holds its carrier with no φ law', () => {
  refuses({ ...wire({ I: 1 }), materials: { Pt: { conductor: { species: 'e-', conductivity: 1e7 }, mu0: 1 } } }, /materials\.Pt\.mu0: not a field here \(conductor, T, epsr\)/); // (an epsr it takes, and reads none: metal-semiconductor-face.test.js)
  refuses({ ...wire({ I: 1 }), materials: { Pt: metal(0) } }, /materials\.Pt\.conductor\.conductivity \(S\/m\) must be a positive number/);
  refuses({ ...wire({ I: 1 }), regions: [{ material: 'Pt', length: 1e-6, c0: { 'e-': 1 } }] }, /regions\[0\]\.c0: a conductor region takes none/);
  refuses({ ...wire({ I: 1 }), regions: [{ material: 'Pt', length: 1e-6, grid: { hmin: 1e-9 } }] }, /regions\[0\]\.grid: a conductor region takes none/);
  refuses({ ...wire({ I: 1 }), contacts: { left: held({ V: 0, phi: 'pinned', zeroCharge: 0 }), right: held({ I: 1 }) } }, /contacts\.left\.phi: a conductor has no φ to hold/);
  // ('neutral', the public 'uncharged', is what a metal is)
  compile({ ...wire({ I: 1 }), contacts: { left: held({ V: 0, phi: 'neutral' }), right: held({ I: 1, phi: 'neutral' }) } });
  refuses({ ...wire({ I: 1 }), contacts: { left: { V: 0 }, right: held({ I: 1 }) } }, /contacts\.left\.species: a conductor's contact holds its carrier, 'e-', in equilibrium/);
});

import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src/constants.js';
import { evaluate, workspace } from '../src/assemble.js';
// Pt | NaCl in water | Pt, each face capacitive: a blocking cell
const cellDef = (V, { C = 0.2, zc = 0.1, c0 = 1, epsr = 78.4, Lw = 1e-6, T = 298.15, mirrored = false } = {}) => ({
  T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
  materials: { water: { epsr, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } }, Pt: metal() },
  regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: Lw, c0: { 'Na+': c0, 'Cl-': c0 } }, { material: 'Pt', length: 1e-6 }],
  interfaces: [{ phi: { type: 'capacitive', C }, zeroCharge: zc }, { phi: { type: 'capacitive', C }, zeroCharge: zc }],
  contacts: mirrored ? { left: held({ V }), right: held() } : { left: held(), right: held({ V }) },
  grid: { hmin: 1e-10, hmax: 2e-8, ratio: 1.1 },
});
// each face's metal charge (C/m²), the electrolyte's, and C·(V_F − zeroCharge − φ_edge) at each
function charges(m, state) {
  const sol = solution(m, state), ws = sol.workspace, L = m.layout, g = m.spec.grid;
  const metalCharge = L.stores.filter((x) => x.id.startsWith('surface@')).map((x) => x.charge * ws.amount[x.index] * F);
  let electrolyte = 0;
  for (const x of L.stores) if (x.gauss >= 0 && !x.id.startsWith('surface@')) electrolyte += x.charge * ws.amount[x.index] * F;
  const edges = [g.regionStart[1], g.regionEnd[1]], metals = [g.regionEnd[0], g.regionStart[2]];
  const VF = metals.map((k) => sol.mu['e-'][k] / -F);
  return { metalCharge, electrolyte, law: (C, zc) => VF.map((v, k) => C * (v - zc - sol.phi[edges[k]])) };
}

test('the capacitive face beside a conductor: its charge is C·(V_F − zeroCharge − φ_edge), the electrolyte holds its opposite (Gauss across the face), and the cell is the plates and the diffuse layers in series', () => {
  const C = 0.2, zc = 0.1, c0 = 1, epsr = 78.4, T = 298.15, RT = Rg * T;
  for (const V of [0, 0.01, -0.02]) {
    const m = compile(cellDef(V)), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const q = charges(m, s.state), law = q.law(C, zc), scale = Math.max(...q.metalCharge.map(Math.abs), 1e-30);
    // (to rounding of C·|zeroCharge|, the terms the law sums)
    q.metalCharge.forEach((x, k) => assert.ok(Math.abs(x - law[k]) <= 1e-12 * C * zc + 1e-12 * Math.abs(law[k]), `${V} V, face ${k}: ${x} vs C(V_F − zc − φ_E) ${law[k]}`));
    assert.ok(Math.abs(q.metalCharge[0] + q.metalCharge[1] + q.electrolyte) <= 1e-12 * (C * zc + scale), `${V} V: the plates and the electrolyte sum to ${q.metalCharge[0] + q.metalCharge[1] + q.electrolyte}`);
    // small V: Stern C and the linear Gouy–Chapman ε/λ_D at each face, in series
    const lambda = Math.sqrt((epsr * EPS0 * RT) / (2 * F * F * c0)), Cs = 1 / (2 / C + (2 * lambda) / (epsr * EPS0));
    if (V !== 0) near(q.metalCharge[1], Cs * V, 0.005, `${V} V: the right plate's charge, C_series·V`);
  }
  // mirrored (driven at the left): the charges swap
  const a = compile(cellDef(0.01)), b = compile(cellDef(0.01, { mirrored: true }));
  const qa = charges(a, solve(a, null).state), qb = charges(b, solve(b, null).state);
  near(qb.metalCharge[0], qa.metalCharge[1], 1e-9, 'mirror'); near(qb.metalCharge[1], qa.metalCharge[0], 1e-9, 'mirror');
  for (const k of ['derivatives', 'electricalGauge', 'storage']) assert.deepEqual(P[k](a), [], k);
  for (const [kind, v] of Object.entries(P.byKind(a, { samples: 2 }))) assert.deepEqual(v.violations, [], kind);
});

test('a conductor\'s face: capacitive with zeroCharge, no alignment, no other law yet, never between two conductors', () => {
  const d = cellDef(0.01);
  const face = (x) => ({ ...d, interfaces: [x, d.interfaces[1]] });
  refuses(face({ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, dipole: 0.1 }), /interfaces\[0\]\.dipole: a conductor has no φ, so its face takes no alignment/);
  // (an uncharged face, phi: 'neutral', is test/electrode-uncharged.test.js's: with no reaction its metal is disconnected)
  refuses(face({ phi: 'neutral' }), /interfaces\[0\]: an uncharged face \(phi: 'neutral'\) holds no charge and, with no reaction, passes nothing/);
  refuses(face({}), /interfaces\[0\]\.phi: beside a conductor, choose its face's law/);
  refuses(face({ phi: 'pinned', zeroCharge: 0 }), /interfaces\[0\]\.phi: beside a conductor, phi: 'neutral' or \{ type: 'capacitive', C \} with zeroCharge/);
  refuses(face({ phi: { type: 'capacitive', C: 0.2 } }), /interfaces\[0\]\.zeroCharge \(V_F − φ_edge at zero charge, V\) must be a finite number/);
  refuses({ ...d, regions: [d.regions[0], { material: 'Pt', length: 1e-6 }], interfaces: [{}], contacts: { left: held(), right: held({ I: 1 }) } }, /interfaces\[0\]: a face between two conductors \(phi: 'neutral'\) is planned/);
  const m = compile(d);
  assert.deepEqual(m.spec.faces[0].planes.map((p) => p.name), ['metal', 'edge']);
  assert.deepEqual(m.spec.faces[1].planes.map((p) => p.name), ['edge', 'metal'], 'the metal on the right: the stack the other way');
  assert.deepEqual(m.spec.faces.map((f) => f.gaps[1]), [{ dipole: -0.1, C: 0.2 }, { dipole: 0.1, C: 0.2 }], 'its gap: C, dipole −zeroCharge read left to right');
});

import { normalize } from '../src/definition.js';
import { records as featureRecords } from '../src/features.js';
test('a conductor\'s face is built from its stack: the metal\'s side from its planes, C and zeroCharge from its gaps (one source, not a copy beside it)', () => {
  // (before: features read face.C and face.zeroCharge, and the gaps were a description: a dipole of the
  // wrong sign there failed only the test that read it, the review's plant P4)
  const VT = (Rg * 298.15) / F, surface = (spec) => featureRecords(spec).flatMap((r) => r.stores).filter((st) => st.id.startsWith('surface@'));
  const spec = normalize(cellDef(0.01)), base = surface(spec);
  // σ_M = C·(V_F − zeroCharge − φ_edge): the store's constant −z·zeroCharge/V_T, its slope C·V_T/(z²F)
  assert.deepEqual(base.map((st) => st.inputs[0].constant), [0.1 / VT, 0.1 / VT], 'z = −1: +zeroCharge/V_T at both faces');
  assert.deepEqual(base.map((st) => st.params[0]), [(0.2 * VT) / F, (0.2 * VT) / F]);
  const moved = structuredClone(spec);
  moved.faces[0].gaps[1] = { ...moved.faces[0].gaps[1], dipole: 0.3, C: 0.5 };
  moved.faces[1].gaps[0] = { ...moved.faces[1].gaps[0], dipole: 0.05 };
  const st = surface(moved);
  near(st[0].inputs[0].constant, -0.3 / VT, 1e-15, 'metal on the left: zeroCharge = −Σ dipole');
  near(st[0].params[0], (0.5 * VT) / F, 1e-15, 'and C its middle gap\'s');
  near(st[1].inputs[0].constant, 0.15 / VT, 1e-15, 'metal on the right: zeroCharge = +Σ dipole, an outer gap\'s included');
  const odd = structuredClone(spec); odd.faces[0].planes[0].charge = 1;
  assert.throws(() => featureRecords(odd), /no builder for this conductor face's stack/);
});

import { stability } from '../src/stability.js';
const FE = ['Fe3+', 'Fe2+', 'Na+', 'Cl-', 'e-'];
// one electrode, the rest made negligible: a 0.1 µm layer, fast diffusion (no concentration drop),
// 1 M of supporting salt and a Stern C of 1e-4 F/m² (the diffuse layer's drop, a Frumkin shift,
// ~1e-3 of the current at 0.2 V), the counter electrode's k0 a million times the working one's.
// Its oxidant and reductant at unequal concentrations (30 and 3 mol/m³), so that i0 sees the
// reaction orders (with them equal, swapping the two exponents left every test here passing: the
// review's plant P5), and zeroCharge at the Nernst potential, so each face is uncharged at rest.
function bvCell(V, { k0 = 1e-4, alpha = 0.4, ox = 30, red = 3, salt = 1000, C = 1e-4, counter = 1e6, D = 1e-7, L = 1e-7, T = 298.15, n = 1 } = {}) {
  const reduced = n === 1 ? 'Fe2+' : 'Fe+', E = ((Rg * T) / (n * F)) * Math.log(ox / red);
  const face = (k) => ({ phi: { type: 'capacitive', C }, zeroCharge: E, reactions: [{ equation: n === 1 ? 'Fe3+ + e- = Fe2+' : 'Fe3+ + 2 e- = Fe+', k0: k, alpha }] });
  const sp = { D, mu0: 0 }, species = feSpecies();
  if (n !== 1) species[1] = { name: 'Fe+', z: 1, cRef: 1000 };
  return { T, species,
    materials: { water: { epsr: 78.4, species: { 'Fe3+': sp, [reduced]: sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: { 'Fe3+': ox, [reduced]: red, 'Na+': salt, 'Cl-': salt + 3 * ox + (3 - n) * red } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face(k0), face(k0 * counter)], contacts: { left: held({ V }), right: held() }, grid: { hmin: 3e-11, hmax: 2e-9, ratio: 1.15 } };
}

test('Butler–Volmer\'s closed form: I(η) = i0·(e^{(1−α)nfη} − e^{−αnfη}), i0 = nF·k0·(c_ox/c_ref)^{1−α}(c_red/c_ref)^α, its Tafel slopes, and two electrons', () => {
  // (α is 1.x's, the forward (reduction) one: the anodic branch's slope is (1−α)nf, an n-electron
  // step concerted; η is V, each face at its Nernst potential at rest)
  const T = 298.15, f = F / (Rg * T), k0 = 1e-4, alpha = 0.4;
  const I = (eta, n = 1) => { const m = compile(bvCell(eta, { n })), s = solve(m, null); assert.ok(s.ok, s.reason); return solution(m, s.state).terminals.left.current; };
  for (const n of [1, 2]) {
    const i0 = n * F * k0 * (30 / 1000) ** (1 - alpha) * (3 / 1000) ** alpha;
    for (const eta of n === 1 ? [-0.2, -0.1, -0.02, 0.02, 0.1, 0.2] : [-0.1, -0.03, 0.03, 0.1]) near(I(eta, n), i0 * (Math.exp((1 - alpha) * n * f * eta) - Math.exp(-alpha * n * f * eta)), 2e-3, `n ${n}, η ${eta} V`);
  }
  near(Math.log(I(0.2) / I(0.18)) / 0.02, (1 - alpha) * f, 5e-3, 'the anodic Tafel slope (1 − α)f');
  near(Math.log(I(-0.2) / I(-0.18)) / -0.02, -alpha * f, 5e-3, 'the cathodic Tafel slope −αf');
});

// (1.x's Fe³⁺/Fe²⁺ thin-layer cell, feSpec: electrode-fixtures.js)
test('at rest the electrode sits at the Nernst potential: each face\'s affinity zero to rounding, and nothing grows', () => {
  const m = compile(feSpec({ I: 0 })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const sol = solution(m, s.state), g = m.spec.grid, RT = Rg * 300, mid = (g.regionStart[1] + g.regionEnd[1]) >> 1;
  const mat = m.spec.materials[m.spec.regions[1].material], i3 = m.spec.speciesIndex.get('Fe3+'), i2 = m.spec.speciesIndex.get('Fe2+');
  // the face's affinity, Fe³⁺ + e⁻ − Fe²⁺, at its planes (the metal's edge, the electrolyte's)
  for (const [metalNode, edge] of [[g.regionEnd[0], g.regionStart[1]], [g.regionStart[2], g.regionEnd[1]]]) {
    const A = sol.mu['Fe3+'][edge] + sol.mu['e-'][metalNode] - sol.mu['Fe2+'][edge];
    assert.ok(Math.abs(A) <= 1e-9 * RT, `the face's affinity ${A / RT} RT`);
  }
  // Nernst against the bulk: V_F − φ = (μ°_ox − μ°_red)/F + (RT/F)·ln(c_ox/c_red), at the middle
  const c = (sp, k) => Math.exp((sol.mu[sp][k] - m.spec.species[m.spec.speciesIndex.get(sp)].z * F * sol.phi[k] - mat.mu0[m.spec.speciesIndex.get(sp)]) / RT) * mat.cRef[m.spec.speciesIndex.get(sp)];
  const E = (mat.mu0[i3] - mat.mu0[i2]) / F + (RT / F) * Math.log(c('Fe3+', mid) / c('Fe2+', mid));
  near(sol.terminals.right.V - sol.phi[mid], E, 1e-9, 'V_F − φ_bulk, Nernst');
  const st = stability(m, s.state, { modes: 4 });
  assert.ok(st.ok, st.reason);
  assert.ok(st.modes.every((q) => q.lambda.re < -q.error), JSON.stringify(st.modes.map((q) => q.lambda.re)));
});

test('second law on the electrode: Butler–Volmer dissipative (r·A > 0 off A = 0), its duals the slopes; an uphill one is caught', () => {
  const m = compile(feSpec({ V: -0.5 }));
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 2 }))) assert.deepEqual(v.violations, [], kind);
  assert.deepEqual(P.derivatives(m, { samples: 4 }), []);
  assert.deepEqual(P.electricalGauge(m), []);
  assert.equal(m.layout.channels.filter((c) => c.id.startsWith('bv')).length, 2);
  const uphill = compile(feSpec({ V: -0.5 }), { records: (recs) => recs.map((r) => ({ ...r, channels: r.channels.map((c) => (c.id === 'bv0@0' ? { ...c, params: [-c.params[0], ...c.params.slice(1)] } : c)) })) });
  assert.ok(P.byKind(uphill, { samples: 2 }).dissipative.violations.some((v) => v.channel === 'bv0@0' && v.check === 'rate·A > 0'));
  // its definition: each participant on a plane, charge balanced, an electron crossing
  const face = (r) => { const d = feSpec({ V: 0 }); d.interfaces = [{ ...d.interfaces[0], reactions: [r] }, d.interfaces[1]]; return d; };
  refuses(face({ equation: 'Fe3+ + 2 e- = Fe2+', k0: 1 }), /charge doesn't balance/);
  refuses(face({ equation: 'Fe3+ = Fe2+ + Na+', k0: 1 }), /no electron crosses/);
  refuses(face({ equation: 'Fe3+ + e- = Fe2+', k0: 1, alpha: 1.5 }), /alpha must be in \[0, 1\]/);
  refuses(face({ equation: 'Fe3+ + e- = Fe2+', k0: 1, fixed: { 'Fe(s)': 0 } }), /reactions\[0\]\.fixed\.Fe\(s\): not a participant of the reaction/); // (fixed participants: test/fixed-participants.test.js)
});

test('the electrode\'s chemical gauge: a reference shift on the reaction\'s null space changes nothing, zeroCharge moving with the electron\'s; off it, or with zeroCharge left behind, it does', () => {
  // (before: P.chemicalGauge threw on any device with a conductor, reading a conductor's μ°)
  const def = feSpec({ V: -0.5 }), lam = (o) => def.species.map((sp) => o[sp.name] ?? 0), VT = (Rg * 300) / F;
  // Fe³⁺ + e⁻ = Fe²⁺: λ_Fe³⁺ + λ_e⁻ − λ_Fe²⁺ = 0
  const on = lam({ 'Fe3+': 0.3, 'e-': 0.7, 'Fe2+': 1.0, 'Na+': 0.2, 'Cl-': -0.4 });
  assert.deepEqual(P.chemicalGauge(def, on, { samples: 4 }), []);
  assert.deepEqual(P.chemicalGauge(cellDef(0.01), [0.2, -0.4, 0.7], { samples: 4 }), [], 'the blocking cell, its carrier moved');
  assert.ok(P.chemicalGauge(def, lam({ 'e-': 0.7 }), { samples: 2 }).length > 0, 'the electron moved alone: the reaction\'s affinity moves');
  // at the cell's steady state, the shifted cell at the shifted levels: each face's stored charge the
  // same when zeroCharge moves by λ_e·V_T/z_e, and not when it's left where it was
  const A = compile(def), s = solve(A, null), L = A.layout, faces = L.stores.filter((x) => x.id.startsWith('surface@'));
  const u2 = s.state.u.map((v, j) => v + (L.chem[j] >= 0 ? on[L.chem[j]] : 0)), shifted = P.shiftReferences(def, on);
  const a = evaluate(A, s.state.u, s.state.uLo, s.state.driveSample, workspace(A));
  const charge = (d) => { const B = compile(d), b = evaluate(B, u2, s.state.uLo, s.state.driveSample, workspace(B)); return faces.map((x) => b.amount[x.index] / a.amount[x.index] - 1); };
  assert.ok(shifted.interfaces.every((x, f) => Math.abs(x.zeroCharge - def.interfaces[f].zeroCharge - (0.7 * VT) / -1) < 1e-15), 'zeroCharge moved by λ_e·V_T/z_e');
  for (const q of charge(shifted)) assert.ok(Math.abs(q) < 1e-12, `with zeroCharge moved: ${q}`);
  for (const q of charge({ ...shifted, interfaces: def.interfaces })) assert.ok(Math.abs(q) > 0.01, `with zeroCharge left behind, the face's charge moves: ${q}`);
});

import { butlerVolmer } from '../src/constitutive.js';
test('Butler–Volmer far from equilibrium: its exponents summed where an underflow meets an overflow, its rate the true one or ±∞, never NaN or 0 off A = 0', () => {
  // (before: ζ = −750 underflowed the prefactor, and at a = 1000 met expm1's ∞: NaN; at a = −1000, 0)
  const p = [1, 0.5, 1], slope = new Float64Array(2);
  for (const a of [1000, -1000]) {
    const r = butlerVolmer.value(p, [-750, a], slope);
    near(r, Math.sign(a) * Math.exp(-250), 1e-12, `a ${a}: the rate e^{−750 ± α·a}`);
    near(slope[0], r, 1e-15, `a ${a}: ∂r/∂ζ`);
    near(slope[1], 0.5 * Math.exp(-250), 1e-12, `a ${a}: ∂r/∂a`);
  }
  assert.equal(butlerVolmer.value(p, [0, 2000], slope), Infinity, 'beyond a double: +∞');
  assert.equal(butlerVolmer.value(p, [0, -2000], slope), -Infinity, 'and −∞');
  assert.equal(butlerVolmer.value(p, [0, 0], slope), 0, 'zero at A = 0');
  // in range, the product form, bit for bit
  const x = [0.3, 1.7], pre = Math.exp(0.3), r = butlerVolmer.value(p, x, slope);
  assert.equal(r, pre * Math.exp(-0.5 * 1.7) * Math.expm1(1.7));
});

import { impedance } from '../src/impedance.js';
test('the electrode\'s current is read where it\'s resolved: at a held current its row folds the metal\'s nodes in, and the cuts carry the face\'s displacement', () => {
  // the cell at rest, held at 0 V and at I = 0: the same Z at every ω (before: at ω > 0 the cuts
  // missed the surface charge's iω·C and every point was refused; at I = 0 the terminal's row, read
  // through the metal's conductance, cancelled to working precision and stability was refused)
  const omegas = [0, 1, 1e3, 1e6];
  const [zv, zi] = [{ V: 0 }, { I: 0 }].map((drive) => { const m = compile(feSpec(drive)), s = solve(m, null); assert.ok(s.ok, s.reason); return impedance(m, s.state, { terminals: ['right'], omegas }); });
  assert.ok(zv.ok && zi.ok, JSON.stringify([...zv.points, ...zi.points].map((p) => p.reason).filter(Boolean)));
  for (let q = 0; q < omegas.length; q++) {
    near(zi.Z.re[q], zv.Z.re[q], 1e-9, `ω ${omegas[q]}: Re Z`);
    near(zi.Z.im[q], zv.Z.im[q], 1e-9 + (omegas[q] === 0 ? 1 : 0), `ω ${omegas[q]}: Im Z`);
  }
  const m = compile(feSpec({ I: 0 })), st = stability(m, solve(m, null).state, { modes: 2 });
  assert.ok(st.ok, st.reason);
  assert.ok(st.modes.every((q) => q.lambda.re < 0));
  // planted: without the fold, the row through the metal's conductance: refused again
  const unfolded = compile(feSpec({ I: 0 }), { records: (recs) => recs.map(({ terminalRows, ...r }) => r) });
  assert.equal(stability(unfolded, solve(unfolded, null).state, { modes: 2 }).ok, false, 'the fold is what resolves it');
});

import { branch } from '../src/branch.js';
import { advance } from '../src/advance.js';
import { checkConsistency } from './consistency.js';
const I0 = -62.90054296647188;
// the cell traced in current from I0 on its stable leg toward −160 A/m²: it turns back at its fold
function trace(opts = {}) {
  const m = compile(feSpec({ I: I0 }, opts)), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const r = branch(m, s.state, { terminal: opts.mirrored ? 'left' : 'right', to: -160 });
  assert.ok(r.ok, r.reason);
  const folds = r.events.filter((e) => e.kind === 'fold');
  assert.equal(folds.length, 1, JSON.stringify(folds));
  return { m, r, fold: folds[0] };
}

test('the Fe cell traced in current: branch locates its fold, the stability mark changes sign there, and 1.26 agrees on the same grid', () => {
  const { m, r, fold } = trace();
  // 1.26.0 on this grid (~/.cache/driftlet-claude/ref-1.26.0, the same protocol): fold I* =
  // −108.1199193304509 A/m² at V* = −1.1221573990658833, back at I0 at V = −2.035692620317808.
  // This is the test grid's fold, 24% from the continuum's (−87.326 A/m², the refinement test below):
  // two codes sharing one model agree on one grid, which says nothing of the grid. Refining hmin
  // alone moves it to −96.09, −90.63, −88.74, −88.11 (hmin/16), both codes alike, toward about −87.8,
  // the limit of this grid's ratio (1.194): the spacing a Debye length out stays (ratio − 1)·x
  assert.ok(fold.located);
  near(fold.I, -108.1199193304509, 1e-10, 'the fold\'s current');
  assert.ok(Math.abs(fold.V - -1.1221573990658833) < 1e-8, `the fold's voltage ${fold.V}`);
  near(r.points.at(-1).V, -2.035692620317808, 1e-10, 'back at I0, on the far leg');
  // stable before it, one real mode growing after it (a real eigenvalue through zero there)
  const [before, after] = fold.between;
  for (let k = 0; k <= before; k++) assert.equal(r.points[k].growing, 0, `point ${k}`);
  for (let k = after; k < r.points.length; k++) assert.ok(r.points[k].growing >= 1 && r.points[k].stability.real >= 1, `point ${k}`);
  assert.equal(fold.direction, 1, 'a real mode grows past it');
  // its ideal solution: the layer holds Cl⁻ at 25 M at the fold on this grid (37 M at hmin/16),
  // which only ideal statistics allow: 2.0's only ones today (ROADMAP, src statistics)
  const vm = compile(feSpec({ V: fold.V })), sol = solution(vm, solve(vm, null).state), mat = vm.spec.materials[vm.spec.regions[1].material], i = vm.spec.speciesIndex.get('Cl-'), RT = Rg * 300;
  const cl = sol.mu['Cl-'].map((mu, k) => (Number.isFinite(mu) ? mat.cRef[i] * Math.exp((mu + F * sol.phi[k] - mat.mu0[i]) / RT) : 0));
  assert.ok(Math.max(...cl) > 20e3, `the layer's Cl⁻ at ${Math.max(...cl)} mol/m³`);
  // and its grid says so: the anode's edge cell is wider than its local Debye length
  const worst = Math.max(...sol.electrodes.map((e) => e.resolution));
  assert.ok(worst > 1, `solution().electrodes: resolution ${worst}`);
});

test('at hmin/4 alone, 2.0 and 1.26 agree on the fold grid by grid', () => {
  const { fold } = trace({ gridScale: 0.25 });
  near(fold.I, -90.63487120592005, 1e-10, 'hmin/4: 1.26\'s −90.63487120592005');
  assert.ok(Math.abs(fold.V - -1.130907990085411) < 1e-8, `hmin/4: the fold's V ${fold.V}`);
});

test('the fold converges to the continuum\'s, −87.326 A/m² at −1.13216 V, as hmin, hmax and the ratio refine together, at second order', () => {
  // The reference: the continuum problem (PNP, Stern, Butler–Volmer, the three conserved amounts) as
  // a boundary-value problem, solved by SciPy's adaptive collocation (solve_bvp at tolerance 1e-7,
  // 1663–1682 nodes of its own mesh; no code or grid shared with driftlet: the electrode review's
  // febvp_fold.py), held at −1.125, −1.13 and −1.135 V: I = −87.28482149, −87.32229665, −87.31960034
  // A/m², the fold the parabola through them, −87.32606042 A/m² at −1.13216440 V (stable to 1e-9
  // over tolerances 1e-5 … 3e-8). Here the same three voltages, held, on grids that halve hmin,
  // ratio − 1 and hmax at each level: the gap to it falls by ~4 a level (hmin alone stalls near
  // −87.8: the test above), and the last two levels' Richardson extrapolation lands within 1e-5.
  const bvp = { pts: [-87.28482149160710, -87.32229665237494, -87.31960033994588], I: -87.32606041866097, V: -1.1321643996081565 };
  const Vs = [-1.125, -1.13, -1.135], vertex = (I) => {
    const [[x0, y0], [x1, y1], [x2, y2]] = Vs.map((v, k) => [v, I[k]]), den = (x0 - x1) * (x0 - x2) * (x1 - x2);
    const a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den, b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den;
    const c = y1 - a * x1 * x1 - b * x1;
    return { V: -b / (2 * a), I: c - (b * b) / (4 * a) };
  };
  const levels = [[8, 0.1, 1], [16, 0.05, 2], [32, 0.025, 4], [64, 0.0125, 8]].map(([s, dr, hs]) => {
    const d = feSpec({ V: -0.95 }); d.grid = { hmin: d.grid.hmin / s, hmax: d.grid.hmax / hs, ratio: 1 + dr };
    const m = compile(d);
    let state = null;
    let resolution;
    const I = [-0.95, -1.1, ...Vs].map((V) => {
      const r = solve(m, state, { V: { right: V } }), sol = r.ok && solution(m, r.state);
      assert.ok(r.ok, `hmin/${s}, ${V} V: ${r.reason}`);
      state = r.state;
      if (V === -1.13) resolution = Math.max(...sol.electrodes.map((e) => e.resolution));
      return sol.terminals.right.current;
    }).slice(2);
    return { I, fold: vertex(I), resolution };
  });
  // solution().electrodes: each face's edge cell against its local Debye length, an indicator of the
  // current's grid error (at most 0.8·resolution² in the states checked: here 0.09 … 0.19 of it)
  levels.forEach((l, k) => {
    assert.ok(Math.abs(l.I[1] / bvp.pts[1] - 1) <= l.resolution ** 2, `level ${k}: the current's error ${l.I[1] / bvp.pts[1] - 1} against resolution² ${l.resolution ** 2}`);
    if (k) near(levels[k - 1].resolution / l.resolution, 2, 0.05, `level ${k}: the edge cell halves against the Debye length`);
  });
  const gaps = levels.map((l) => l.fold.I - bvp.I);
  for (let k = 1; k < gaps.length; k++) {
    const ratio = gaps[k - 1] / gaps[k];
    assert.ok(ratio > 3.5 && ratio < 4.5, `level ${k}: the gap falls by ${ratio} (second order: 4), ${gaps.join(', ')}`);
  }
  levels.at(-1).I.forEach((I, k) => near(I, bvp.pts[k], 2.5e-4, `hmin/64, ratio 1.0125, hmax/8: I at ${Vs[k]} V`));
  const [a, b] = levels.slice(-2).map((l) => l.fold);
  near(b.I + (b.I - a.I) / 3, bvp.I, 1e-5, 'the fold\'s I, extrapolated');
  assert.ok(Math.abs(b.V + (b.V - a.V) / 3 - bvp.V) < 1e-6, `the fold's V, extrapolated: ${b.V + (b.V - a.V) / 3}`);
});

test('mirror and permutation of the cell: driven at its left electrode, and its species reversed, the same fold', () => {
  const base = trace().fold;
  for (const opts of [{ mirrored: true }, { permuted: true }]) {
    const { fold } = trace(opts);
    near(fold.I, base.I, 1e-8, `${JSON.stringify(opts)}: fold I`);
    assert.ok(Math.abs(fold.V - base.V) < 1e-7, `${JSON.stringify(opts)}: fold V ${fold.V} vs ${base.V}`);
  }
});

test('the cell through every driver at I0 on its stable leg: impedance, advance, and the consistency harness with its voltage-held twin', () => {
  const m = compile(feSpec({ I: I0 })), s = solve(m, null).state, V = solution(m, s).terminals.right.V;
  const vm = compile(feSpec({ V })), vs = solve(vm, null).state;
  near(solution(vm, vs).terminals.right.current, I0, 1e-9, 'the voltage-held cell at the V it settles to: the same current');
  // Z at the held current = 1/Y at the held voltage, at the same state
  const omegas = [0, 1, 1e3, 1e6], zi = impedance(m, s, { terminals: ['right'], omegas }), zv = impedance(vm, vs, { terminals: ['right'], omegas });
  assert.ok(zi.ok && zv.ok, JSON.stringify([...zi.points, ...zv.points].map((p) => p.reason).filter(Boolean)));
  for (let q = 0; q < omegas.length; q++) {
    near(zi.Z.re[q], zv.Z.re[q], 1e-8, `ω ${omegas[q]}: Re Z`);
    assert.ok(Math.abs(zi.Z.im[q] - zv.Z.im[q]) <= 1e-8 * Math.hypot(zv.Z.re[q], zv.Z.im[q]), `ω ${omegas[q]}: Im Z`);
  }
  // a step in the held current, a jump: advance settles on the steady state there
  const a = advance(m, s, { I: { right: -80 } }, { t1: 1 });
  assert.ok(a.ok, a.reason);
  const steady80 = solve(m, s, { I: { right: -80 } });
  near(solution(m, a.state).terminals.right.V, solution(m, steady80.state).terminals.right.V, 1e-6, 'advance to the steady state at −80 A/m²');
  near(a.state.terminals.right.current, -80, 1e-9, 'the held current, every step');
  // the harness, held at the current (with its voltage-held twin) and held at the voltage
  for (const [model, state, twin] of [[m, s, { model: vm, state: vs }], [vm, vs, undefined]]) {
    const r = checkConsistency(model, state, { terminal: 'right', twin });
    assert.ok(r.ok, r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n'));
    assert.ok(r.checks.filter((c) => c.pass === true).length >= 3, r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  }
});

test('a jump beside a conductor\'s face: each metal moves with its contact (its RC an impulse, the geometric capacitor\'s charge), and the cell charges from there', () => {
  // (before: the face node kept its level, so the step resolved the metal's RC spike, ΔV/R_metal,
  // at h ~ 1e-4·RC, where the electrolyte's φ̂ is lost to round-off; Pt at σ = 1e12 was refused)
  const C = 0.2, epsr = 78.4, Lw = 1e-6, dV = 1e-3;
  // the ions can't move at the jump: the field steps uniformly across the water, the plates in series
  const dq = dV / (2 / C + Lw / (epsr * EPS0));
  for (const sigma of [9.523809523809524e6, 1e12]) {
    const d = cellDef(0.01); d.materials.Pt = metal(sigma);
    const m = compile(d), s = solve(m, null);
    const a = advance(m, s.state, { V: { right: 0.01 + dV } }, { t1: 1e-6 });
    assert.ok(a.ok, `σ ${sigma}: ${a.reason}`);
    const imp = a.state.impulses[0].terminals;
    near(imp.right.charge, dq, 1e-9, `σ ${sigma}: the impulse at the right, ΔV/(2/C + L/ε)`);
    near(imp.left.charge, -dq, 1e-9, `σ ${sigma}: and its opposite at the left`);
    const later = advance(m, a.state, { V: { right: 0.01 + dV } }, { t1: 1e-3 }), steady = solve(m, s.state, { V: { right: 0.01 + dV } });
    assert.ok(later.ok && steady.ok, later.reason ?? steady.reason);
    near(charges(m, later.state).metalCharge[1], charges(m, steady.state).metalCharge[1], 1e-6, `σ ${sigma}: charged to the steady plate at 11 mV`);
  }
});

test('Cottrell\'s transient on a 100 µm cell: a step to 0.6 V across two fast Fe³⁺/Fe²⁺ electrodes, I(t) = F·c·√(D/πt) while √(Dt) ≪ L', () => {
  // (before: every jump on this cell was refused, 1 mV to 0.6 V: the review's cottrell.mjs). 1 mM of
  // each, 1 M of salt (no migration), k0 1e2 at both faces: each takes half the step, 0.3 V, ~12 V_T
  // past its Nernst potential, so its reactant's surface concentration is ~e^{−12}·2c: semi-infinite
  // diffusion to each face, the counter's mirror of the working one's, until √(Dt) nears L
  const D = 1e-9, L = 1e-4, c = 1, sp = { D, mu0: 0 };
  const face = { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e2, alpha: 0.5 }] };
  const m = compile({ T: 298.15, species: feSpecies(),
    materials: { water: { epsr: 78.4, species: { 'Fe3+': sp, 'Fe2+': sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: { 'Fe3+': c, 'Fe2+': c, 'Na+': 1000, 'Cl-': 1005 } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face, face], contacts: { left: held(), right: held() }, grid: { hmin: 5e-11, hmax: 1e-6, ratio: 1.1 } });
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

test('refusals beside conductors say what\'s so: a floating electrode starts uncharged, a wire held at both ends carries its ohmic current, Y at a held voltage against a held current is 0', () => {
  // a floating middle electrode, Pt | water | Pt | water | Pt (before: "surface@1 is sealed in … its
  // starting amount must be given (c0)", which a conductor refuses): it starts uncharged. Blocking,
  // each compartment keeps its ions, so the middle stays uncharged and the series of two cells at V
  // is each cell at V/2. Carrying its reaction (a bipolar electrode), no amount of it is conserved
  // (the outer faces' reactions feed both compartments): it floats to its steady charge, and one
  // current passes through
  const one = (V, blocking) => { const d = bvCell(V, { counter: 1, C: 0.2 }); if (blocking) d.interfaces = d.interfaces.map(({ phi, zeroCharge }) => ({ phi, zeroCharge })); return d; };
  const pair = (V, blocking) => { const d = one(V, blocking); return { ...d, regions: [d.regions[0], d.regions[1], d.regions[2], d.regions[1], d.regions[2]], interfaces: [d.interfaces[0], d.interfaces[0], d.interfaces[0], d.interfaces[0]] }; };
  for (const blocking of [true, false]) {
    const m2 = compile(pair(0.2, blocking)), s2 = solve(m2, null);
    assert.ok(s2.ok, `blocking ${blocking}: ${s2.reason}`);
    const q2 = charges(m2, s2.state).metalCharge, sol = solution(m2, s2.state);
    near(sol.terminals.right.current, -sol.terminals.left.current, 1e-9, `blocking ${blocking}: one current through`);
    if (!blocking) { assert.ok(Math.abs(sol.terminals.left.current) > 1e-3, `the bipolar electrode passes ${sol.terminals.left.current} A/m²`); continue; }
    const m1 = compile(one(0.1, true)), s1 = solve(m1, null), q1 = charges(m1, s1.state).metalCharge;
    assert.ok(Math.abs(q2[0] + q2[3]) <= 1e-10 * Math.abs(q2[0]), `the outer plates sum to ${q2[0] + q2[3]} of ${q2[0]}`);
    assert.ok(Math.abs(q2[1] + q2[2]) <= 1e-10 * Math.abs(q2[1]), `the middle electrode's net charge ${q2[1] + q2[2]}`);
    near(q2[0], q1[0], 1e-6, 'the outer plate, the half cell\'s');
    near(q2[1], q1[1], 1e-6, 'the middle\'s left face, the half cell\'s right one');
  }
  // a wire held at a voltage at both ends (before: every driver threw "operator: invalid layout")
  // (and until 2.8.1 compile refused it: nothing to solve)
  const w = compile(wire({ V: 1e-3 }, { L: 1e-6, sigma: 1e7 })), sw = solve(w, null);
  assert.ok(sw.ok, sw.reason);
  near(solution(w, sw.state).terminals.right.current, 1e7 * 1e-3 / 1e-6, 1e-12, 'σ·ΔV/L');
  // Y at the held voltage of a cell whose other terminal holds its current is 0 by Kirchhoff (before:
  // each point refused as "isn't resolved" or "reads exactly 0")
  const m = compile(feSpec({ I: 0 })), s = solve(m, null), z = impedance(m, s.state, { terminals: ['left'], omegas: [0, 1] });
  assert.equal(z.ok, false);
  assert.match(z.reason, /terminal left is held at a voltage and every other terminal holds its current, so by Kirchhoff no current can change: Y there is 0/);
});

test('a held current into the blocking cell: the plate takes I·t, and once the electrolyte has relaxed the voltage climbs at I/C, the plates and diffuse layers in series', () => {
  // (before: its rest, the steady solve at I = 0, was singular, the law on the right plate's charge
  // taking the metal's face row, which the terminal's row folds in; and the first step was 9.5e-33 s,
  // from the folded face charge's ~0. Refused on all 15 of the review's variants)
  const C = 0.2, c0 = 1, epsr = 78.4, I = 1, T = 298.15, RT = Rg * T;
  const d = cellDef(0); d.contacts.right = held({ I: 0 }); delete d.contacts.right.V;
  const m = compile(d), rest = advance(m, null, { I: { right: 0 } }, { t0: 0, t1: 0 });
  assert.ok(rest.ok, rest.reason);
  const lambda = Math.sqrt((epsr * EPS0 * RT) / (2 * F * F * c0)), Cs = 1 / (2 / C + (2 * lambda) / (epsr * EPS0));
  const at = [];
  let state = rest.state, t0 = 0;
  for (const t1 of [2e-5, 1e-4]) {
    const a = advance(m, state, { I: { right: I } }, { t0, t1 });
    assert.ok(a.ok, `to ${t1} s: ${a.reason}`);
    near(charges(m, a.state).metalCharge[1], I * t1, 1e-9, `the right plate at ${t1} s, I·t`);
    at.push(solution(m, a.state).terminals.right.V);
    state = a.state; t0 = t1;
  }
  near((at[1] - at[0]) / 8e-5, I / Cs, 0.01, 'dV/dt, I over the series capacitance');
});


// The electrode review's thin cell (thinCell) refused 43 of its 288 cold solves: a face far from its
// zero charge (zc 1.5 V), at low salt, or behind a stiff Stern C holds a diffuse layer much of the
// 0.1 µm cell's inventory, which neither the cold start nor the ramp from rest could build. Truth by
// a route that shares nothing with the homotopy: cells compiled at zeroCharge λ·zc, each warm from
// the last (Newton, then bounded()), the last a fresh compile of the cell itself.
test('a face far from its zero charge: the cold solve refused is reached by a homotopy in zeroCharge, the state a warm ladder of cells reaches', () => {
  const grid2 = { hmin: 2.5e-11, hmax: 1e-9, ratio: 1.05 }, stepTol = 1e-8;
  const distance = (m, a, b) => { let d = 0; for (let k = 0; k < m.layout.n; k++) if (m.layout.kind[k] === 'phi' || m.layout.kind[k] === 'level') d = Math.max(d, Math.abs((a.u[k] - b.u[k]) + (a.uLo[k] - b.uLo[k]))); return d; };
  for (const [V, o] of [[-0.05, { salt: 1, c3: 0.1, c2: 0.1, zc: 0.2, grid: grid2 }], [0.05, { C: 5, zc: 0.3 }], [0.05, { zc: 1.5, grid: grid2 }]]) {
    const what = `${V} V, ${JSON.stringify({ ...o, grid: undefined })}`, at = (l) => compile(thinCell(V, { ...o, zc: l * o.zc })), m = at(1);
    const r = solve(m, null);
    assert.ok(r.ok, `${what}: ${r.reason}`);
    // (zc 1.5: since the solve's budget ladder its ramp reaches it, a stage's linear solve refactored
    // at budget 1 where budget 4's lost 4.5 digits; 2.4e-14 RT from the ladder's state. Without C: the start
    // across its faces, start.js 3a′, gets there first. C 5 still takes the homotopy)
    assert.ok(r.diagnostics.homotopy?.stages >= 1 || (!o.C && (r.diagnostics.acrossStart || r.diagnostics.ramp >= 1)), `${what}: by the homotopy`);
    assert.equal(r.state.errorBound, 2 * stepTol, `${what}: its bound`);
    let s = solve(at(0), null).state;
    for (let k = 1; k <= 8; k++) {
      const mk = at(k / 8), n = newton(mk, { ...s, modelKey: mk.key });
      assert.ok(n.ok, `${what}: the ladder at ${k}/8: ${n.reason}`);
      s = bounded(mk, n, {}).state;
    }
    assert.ok(distance(m, r.state, s) <= 2 * stepTol, `${what}: ${distance(m, r.state, s)} RT from the ladder's`);
  }
  // k0 1e-30: the faces all but block, the electrolyte between them an island whose level they set. A Newton run is
  // refused by the stretches' balance, with or without the offsets, and solve goes on from there with the iron's balance
  // on a row of its own (the last resort). (Kirchhoff can't judge it: its terminals' currents, 6.5e-21 A/m², are under what the state knows them to,
  // 1.9e-18, its metal supplies 2.4e11 A/m² one way at levels of 19 RT; Kirchhoff refused here
  // first until it admitted that rounding, refusal-round2.)
  // What says it's right: the two faces' Butler–Volmer rates, written out here from the levels and potentials the state
  // has (docs/faces.md's law), cancel; and the same cell 1e16 times faster, its rates still 1e-8 of its diffusion and
  // solved in the ordinary way, has the same levels, since both faces' rates scale with k0.
  const coarse = { k0: 1e-30, grid: { hmin: 1e-10, hmax: 4e-9, ratio: 1.2 } }, RT = Rg * 298.15, alpha = 0.4;
  for (const zc of [0.3, 0]) {
    const at = (k0) => { const m = compile(thinCell(-0.5, { ...coarse, k0, zc })), r = solve(m, null); assert.ok(r.ok, `zc ${zc}, k0 ${k0}: ${r.reason}`); return { m, r, s: solution(m, r.state) }; };
    const { m, r, s } = at(coarse.k0), fast = at(1e-14), g = m.spec.grid, mat = m.spec.materials[m.spec.regions[1].material], index = m.spec.speciesIndex;
    assert.equal(r.diagnostics.mended, true);
    assert.equal(fast.r.diagnostics.mended, undefined);
    const a = (n, k) => Math.exp((s.mu[n][k] - m.spec.species[index.get(n)].z * F * s.phi[k] - mat.mu0[index.get(n)]) / RT);
    const rate = (k0, metal, edge) => { const A = (s.mu['Fe3+'][edge] + s.mu['e-'][metal] - s.mu['Fe2+'][edge]) / RT; return k0 * a('Fe3+', edge) ** (1 - alpha) * a('Fe2+', edge) ** alpha * (Math.exp(alpha * A) - Math.exp(-(1 - alpha) * A)); };
    const left = rate(coarse.k0, g.regionEnd[0], g.regionStart[1]), right = rate(1e6 * coarse.k0, g.regionStart[2], g.regionEnd[1]);
    assert.ok(Math.abs(left + right) < 1e-6 * Math.abs(left) && Math.abs(left) > 0, `zc ${zc}: ${left} at one face, ${right} at the other`);
    near(Math.abs(s.terminals.right.current), F * Math.abs(left), 1e-6, 'and the current is F times it');
    for (const n of ['Fe3+', 'Fe2+', 'Na+', 'Cl-']) for (let k = g.regionStart[1]; k <= g.regionEnd[1]; k++) assert.ok(Math.abs(s.mu[n][k] - fast.s.mu[n][k]) < 1e-6 * RT, `zc ${zc}: ${n} at node ${k}`);
  }
});

// A ramp that solved the rest state and stalled on its way (a held current past the Fe cell's
// fold, which advance shows V running away from) is no start's to mend: the zeroCharge homotopy
// stays out of it (before, it ran a second ramp at λ = 0 and added its own stall to the reason).
// Its failed trials stall, damped steps that don't move the residual (λ 1e-3 to 1e-6, the worst row
// at 1.78e6 its tolerance to 4 digits): the stagnation exit (steady.js) ends each after 56 such
// iterations, where each ran to Newton's cap of 200 before, and the ramp no longer repeats a clipped
// trial. 4,974 factorizations before (10.3 s), 1,642 with the exit alone, 3,965 with the ramp's fix
// alone, 1,343 with both (3.1 s); the converging solve at −100 A/m² takes 48 (steady-stagnation).
test('past the Fe cell\'s fold in current: the ramp\'s own refusal, its fraction said, no homotopy', () => {
  const m = compile(feSpec({ I: -115 }));
  resetOperatorWork();
  const r = solve(m, null), factorizations = operatorWork.factorizations;
  assert.equal(r.ok, false);
  assert.match(r.reason, /^the drive ramp stalled at 94\.\d\d% of the way to the controls: Newton stopped making progress at iteration \d+: its last 56 steps were each cut to 1\/16 of the full one or less .*; worst row the level of Fe2\+ at x = 1 µm/);
  assert.ok(factorizations <= 2000, `${factorizations} factorizations (4,974 before the stagnation exit)`);
  assert.ok(r.diagnostics.rampStalled > 0.9 && r.diagnostics.rampStalled < 1, `${r.diagnostics.rampStalled}`);
  assert.equal(r.diagnostics.homotopy, undefined);
  assert.doesNotMatch(r.reason, /homotopy/);
});
// The Fe cell at −110 A/m² under Milne's estimate (the default) to 0.3 s, run once: the next two tests
// read it, the first its run-away warning, the second its V and its V's promise (the run is 60 s of
// the file's; each test ran its own, to 0.2 and to 0.3 s, until the test-speed review)
let past110 = null;
const runPast110 = () => {
  if (past110) return past110;
  const m = compile(feSpec({ I: I0 })), s = solve(m, null).state;
  return (past110 = { m, s, run: advance(m, s, { I: { right: -110 } }, { t1: 0.3 }) });
};
// A held current past what the electrode can be supplied with, its run-away returned (the model's own
// transient), is named on every estimator: advance.runaway, the exhausted species, the limiting current
// (where steady's ramp in the held current stalls; the test grid's fold is −108.12 A/m²) and V's rate.
// Detected from the reactant at its floor while |dV/dt| grows, not from V's size: at −105 A/m², under
// the limit, it settles and nothing is said. (Milne's run is the shared one, to 0.3 s: its later half's
// rate 785 V/s against 527 before; step doubling's to 0.2 s, 783 against 413. To 0.3 s step doubling
// refuses, V diverging, which the next test reads.)
test('a held current past the Fe cell\'s limit: advance.runaway names the exhausted species, the limit and V\'s rate, under both estimators; just under it, nothing', () => {
  const { m, s, run } = runPast110();
  for (const errorEstimate of ['milne', 'halves']) {
    const r = errorEstimate === 'milne' ? run : advance(m, s, { I: { right: -110 } }, { t1: 0.2, errorEstimate });
    assert.ok(r.ok, `${errorEstimate}: ${r.reason}`);
    const w = r.warnings.filter((x) => x.code === 'advance.runaway');
    assert.equal(w.length, 1, `${errorEstimate}: ${JSON.stringify(r.warnings.map((x) => x.code))}`);
    assert.equal(w[0].terminal, 'right');
    assert.equal(w[0].species, 'Fe3+');
    assert.equal(w[0].held, -110);
    near(w[0].limit, -108.12, 1e-3, `${errorEstimate}: the limiting current`);
    assert.ok(w[0].rate < -500 && w[0].rate > -1000, `${errorEstimate}: dV/dt ${w[0].rate} V/s`);
    // (the stall is this grid's limit, said so: −95.32 on a grid twice as fine, and this grid doesn't resolve
    // the cell's double layers, grid.debye; 2.0/advance-silences)
    assert.match(w[0].detail, /^right's held current, -110\.0 A\/m², is past what the electrode can be supplied with, past this grid's limiting current, about -108\.1 A\/m² \(where steady's ramp in the held current stalls on this grid: the continuum's moves with the grid and can lie well away from it; this grid doesn't resolve a double layer, grid\.debye.*\): Fe3\+ at face .* exhausted by the reaction there.* right's V runs away: .* its mean dV\/dt .* V\/s over the later half against .* before/);
  }
  const under = advance(m, s, { I: { right: -105 } }, { t1: 1 });
  assert.ok(under.ok, under.reason);
  assert.ok(!under.warnings.some((x) => x.code === 'advance.runaway'), JSON.stringify(under.warnings.map((x) => x.code)));
});
// Each potential past 40 RT of motion since the promise began is held to (rtol + atol) of its excursion over 40
// (advance.js's head): here V runs 162 V and the electrolyte's φ tens of volts with it (542 of 543 rows past
// 40 RT). Held to (rtol + atol) RT absolute, 0.026 mV, the same call to 0.2 s took 101,947 factorizations
// under step doubling and 31,110 under Milne's estimate, and its V's error was 131× its scale at 0.3 s
// (2.0/promise-scales). Now 3,314 to 0.3 s, V to 4.1 mV, its error 0.34× that. A chain measures from the
// promise's start (state.carried.excursion): 0 → 0.15 → 0.3 s lands on the one call's V to 1e-8 V, its second
// leg reading the 0.61× carried in against the excursion carried in (against a scale reset at its own start,
// as a per-call reference would, a leg read 32.7×, where 3× carried in refuses at once).
test('a held current run away past the fold: each potential held relative to its excursion, in one call or a chain that carries where the promise began', () => {
  const { m, s, run } = runPast110();
  const d = run.diagnostics, v = d.currentPromise.voltage, V = solution(m, run.state).terminals.right.V;
  assert.ok(d.factorizations < 6000 && !d.voltageRerun, `${d.factorizations} factorizations, ${JSON.stringify(d.voltageRerun?.why)}`);
  assert.ok(v.weight > 100 && v.by === 'excursion' && v.ratio <= 2 && v.scale > 3e-3 && v.scale < 5e-3, JSON.stringify(v));
  const a = advance(m, s, { I: { right: -110 } }, { t1: 0.15 });
  assert.ok(a.ok, a.reason);
  // (V's motion against the left terminal's, held at a voltage: excursion.most holds each row's against each
  // terminal, and against the ground last)
  const vs = m.layout.terminalSlot[m.terminals.findIndex((t) => t.name === 'right')], ex = a.state.carried.excursion;
  const nRef = m.terminals.length + 1, left = m.terminals.findIndex((t) => t.name === 'left'), most = ex?.most[vs * nRef + left];
  assert.ok(ex && Math.abs(ex.from[vs] - (s.u[vs] + s.uLo[vs])) <= 1e-12 * Math.abs(ex.from[vs]) && most > 1000, `V's excursion carried: ${ex && [ex.from[vs], most]}`);
  const b = advance(m, a.state, { I: { right: -110 } }, { t1: 0.3 });
  assert.ok(b.ok, b.reason);
  const w = b.diagnostics.currentPromise.voltage;
  assert.ok(w.carriedIn < 1.5 && w.ratio <= 2 && !b.diagnostics.voltageRerun, JSON.stringify(w));
  near(solution(m, b.state).terminals.right.V, V, 1e-6, 'the chain on the one call\'s V');
});
test('past the fold at a held current, advance says V diverges; just before it, it settles on the steady state', () => {
  // (before: "half step underflows at t=0.2155: Newton stalled at eta@2:1". The test grid's fold is at
  // −108.12 A/m²: at −110 no steady state exists, and V runs from −0.93 V to −97 V in 0.2155 s, its
  // double layers charged by the current the reaction can't carry)
  // (Under Milne's estimate, the default, the step's one solve doesn't stall where the half steps'
  // did, at −97 V, so the call follows V's run-away to t1: −163.41 V at 0.3 s at rtol 1e-3 and 1e-4
  // alike, −97.107 V at 0.2155 s where step doubling stopped at −97.110 V, ~780 V/s, the grid's
  // warning on the layers it no longer resolves; its V's carried error 0.34× its scale, held relative
  // to its excursion (the next test). Step doubling still names the fold.)
  const { m, s, run } = runPast110();
  assert.ok(run.ok, run.reason);
  const V = solution(m, run.state).terminals.right.V;
  assert.ok(V < -150 && V > -180, `V at 0.3 s: ${V}`);
  assert.ok(run.warnings.some((w) => w.code === 'grid.debye'), 'the layers the grid no longer resolves, said');
  assert.ok(run.diagnostics.currentPromise.voltage.ratio <= 3, `its V's error ${run.diagnostics.currentPromise.voltage.ratio}× its scale`);
  const past = advance(m, s, { I: { right: -110 } }, { t1: 0.3, errorEstimate: 'halves' });
  assert.equal(past.ok, false);
  assert.match(past.reason, /^right's V diverges under its held current: Fe3\+ at face '?[^']*'? is [\d.e-]+ of its most in the device, exhausted by the reaction there, past a transition time \(Sand's, where diffusion supplies it\): -0\.92\d+ V at t=.* → -9\d\.\d+ V at t=0\.21\d+, not settling .* and solve from there finds no steady state/);
  const before = advance(m, s, { I: { right: -105 } }, { t1: 5 }), steady = solve(m, s, { I: { right: -105 } });
  assert.ok(before.ok && steady.ok, before.reason ?? steady.reason);
  near(solution(m, before.state).terminals.right.V, solution(m, steady.state).terminals.right.V, 1e-9, 'at −105 A/m² it settles');
});

