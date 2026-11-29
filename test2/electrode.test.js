// A metal electrode (Wave 2A, A2): a conductor region, a capacitive face beside it, and
// Butler–Volmer across that face, aimed at 1.x's Fe³⁺/Fe²⁺ thin-layer cell and its fold.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const metal = (sigma = 9.523809523809524e6) => ({ conductor: { species: 'e-', conductivity: sigma } });
const held = (c = { V: 0 }) => ({ terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk', ...c });

// a Pt wire between two contacts: its carrier's level linear across it, one cell
const wire = (right, { L = 1e-6, sigma } = {}) => ({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { Pt: metal(sigma) }, regions: [{ material: 'Pt', length: L }],
  contacts: { left: held(), right: held(right) } });

test('a conductor: one carrier at a conductivity, one cell, ohmic: V = I·L/σ at a held current, I = V/(R + L/σ) behind R', () => {
  const L = 1e-6, sigma = 9.523809523809524e6;
  const m = compile(wire({ I: 5e9 }));
  assert.equal(m.spec.grid.nNodes, 2, 'one cell, whatever its length');
  assert.deepEqual(m.layout.keys, ['V@right'], 'both nodes held: the terminal\'s V alone');
  for (const I of [5e9, -2e8]) {
    const mm = compile(wire({ I })), s = solve(mm, null);
    assert.ok(s.ok, s.reason);
    near(solution(mm, s.state).terminals.right.V, (I * L) / sigma, 1e-13, `I ${I}: V = I·L/σ`);
  }
  const Rs = 1e-12, mr = compile(wire({ V: 1e-3, R: Rs })), sr = solve(mr, null);
  near(solution(mr, sr.state).terminals.right.current, 1e-3 / (Rs + L / sigma), 1e-13, 'behind R');
  for (const mm of [m, mr]) {
    assert.deepEqual(P.derivatives(mm), []);
    assert.deepEqual(P.electricalGauge(mm), []);
    for (const [kind, v] of Object.entries(P.byKind(mm, { samples: 2 }))) assert.deepEqual(v.violations, [], kind);
  }
});

test('a conductor takes no ε, μ°, c0, fixed charge or grid, and its contact holds its carrier with no φ law', () => {
  refuses({ ...wire({ I: 1 }), materials: { Pt: { conductor: { species: 'e-', conductivity: 1e7 }, epsr: 1 } } }, /materials\.Pt\.epsr: not a field here \(conductor, T\)/);
  refuses({ ...wire({ I: 1 }), materials: { Pt: metal(0) } }, /materials\.Pt\.conductor\.conductivity \(S\/m\) must be a positive number/);
  refuses({ ...wire({ I: 1 }), regions: [{ material: 'Pt', length: 1e-6, c0: { 'e-': 1 } }] }, /regions\[0\]\.c0: a conductor region takes none/);
  refuses({ ...wire({ I: 1 }), regions: [{ material: 'Pt', length: 1e-6, grid: { hmin: 1e-9 } }] }, /regions\[0\]\.grid: a conductor region takes none/);
  refuses({ ...wire({ I: 1 }), contacts: { left: held({ V: 0, phi: 'pinned', zeroCharge: 0 }), right: held({ I: 1 }) } }, /contacts\.left\.phi: a conductor has no φ to hold/);
  refuses({ ...wire({ I: 1 }), contacts: { left: { V: 0 }, right: held({ I: 1 }) } }, /contacts\.left\.species: a conductor's contact holds its carrier, 'e-', in equilibrium/);
});

import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src2/constants.js';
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
  refuses(face({ phi: 'neutral' }), /interfaces\[0\]\.phi: a neutral face beside a conductor is planned/);
  refuses(face({ phi: 'pinned', zeroCharge: 0 }), /interfaces\[0\]\.phi: beside a conductor, 'neutral' or \{ type: 'capacitive', C \}/);
  refuses(face({ phi: { type: 'capacitive', C: 0.2 } }), /interfaces\[0\]\.zeroCharge \(V_F − φ_edge at zero charge, V\) must be a finite number/);
  refuses({ ...d, regions: [d.regions[0], { material: 'Pt', length: 1e-6 }], interfaces: [{}], contacts: { left: held(), right: held({ I: 1 }) } }, /interfaces\[0\]: a face between two conductors \(neutral\) is planned/);
  const m = compile(d);
  assert.deepEqual(m.spec.faces[0].planes.map((p) => p.name), ['metal', 'edge']);
  assert.deepEqual(m.spec.faces[1].planes.map((p) => p.name), ['edge', 'metal'], 'the metal on the right: the stack the other way');
  assert.deepEqual(m.spec.faces.map((f) => f.gaps[1]), [{ dipole: -0.1, C: 0.2 }, { dipole: 0.1, C: 0.2 }], 'its gap: C, dipole −zeroCharge read left to right');
});

import { stability } from '../src2/stability.js';
const FE = ['Fe3+', 'Fe2+', 'Na+', 'Cl-', 'e-'];
const feSpecies = () => [{ name: 'Fe3+', z: 3, cRef: 1000 }, { name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }];
// one electrode, the rest made negligible: a 0.1 µm layer, fast diffusion (no concentration drop),
// 1 M of supporting salt and a Stern C of 1e-4 F/m² (the diffuse layer's drop, a Frumkin shift,
// ~1e-3 of the current at 0.2 V), the counter electrode's k0 a million times the working one's
function bvCell(V, { k0 = 1e-4, alpha = 0.4, c = 10, salt = 1000, C = 1e-4, counter = 1e6, D = 1e-7, L = 1e-7, T = 298.15 } = {}) {
  const face = (k) => ({ phi: { type: 'capacitive', C }, zeroCharge: 0, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: k, alpha }] });
  const sp = { D, mu0: 0 };
  return { T, species: feSpecies(),
    materials: { water: { epsr: 78.4, species: { 'Fe3+': sp, 'Fe2+': sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: { 'Fe3+': c, 'Fe2+': c, 'Na+': salt, 'Cl-': salt + 5 * c } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face(k0), face(k0 * counter)], contacts: { left: held({ V }), right: held() }, grid: { hmin: 3e-11, hmax: 2e-9, ratio: 1.15 } };
}

test('Butler–Volmer\'s closed form: I(η) = i0·(e^{(1−α)fη} − e^{−αfη}), i0 = F·k0·(c_ox/c_ref)^{1−α}(c_red/c_ref)^α, and its Tafel slopes', () => {
  // (α is 1.x's, the forward (reduction) one: the anodic branch's slope is (1−α)f)
  const T = 298.15, f = F / (Rg * T), k0 = 1e-4, alpha = 0.4, c = 10, i0 = F * k0 * (c / 1000) ** (1 - alpha) * (c / 1000) ** alpha;
  const I = (eta) => { const m = compile(bvCell(eta)), s = solve(m, null); assert.ok(s.ok, s.reason); return solution(m, s.state).terminals.left.current; };
  for (const eta of [-0.2, -0.1, -0.02, 0.02, 0.1, 0.2]) near(I(eta), i0 * (Math.exp((1 - alpha) * f * eta) - Math.exp(-alpha * f * eta)), 2e-3, `η ${eta} V`);
  near(Math.log(I(0.2) / I(0.18)) / 0.02, (1 - alpha) * f, 5e-3, 'the anodic Tafel slope (1 − α)f');
  near(Math.log(I(-0.2) / I(-0.18)) / -0.02, -alpha * f, 5e-3, 'the cathodic Tafel slope −αf');
});

// 1.x's Fe³⁺/Fe²⁺ thin-layer cell (test/branch.test.js, feSpec): Pt | water | Pt, each face capacitive
// with Butler–Volmer, its layer resolved at hmin 1.4e-10 m. (Its layer holds Cl⁻ at 20–72 M at the
// fold, in an ideal solution: ideal statistics are 2.0's only ones, so its numbers are this model's
// and not water's: ROADMAP's Wave 2C, non-ideal statistics.)
export function feSpec(drive = { I: -62.90054296647188 }, { gridScale = 1, mirrored = false, permuted = false } = {}) {
  const face = { phi: { type: 'capacitive', C: 0.28032231191173196 }, zeroCharge: 0.18351268186233938, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 0.044465444935077036, alpha: 0.4318889715708792 }] };
  const species = feSpecies();
  const def = {
    T: 300, species: permuted ? [...species].reverse() : species,
    materials: {
      water: { epsr: 78.3, species: { 'Fe3+': { D: 6.04e-10, mu0: -4700 }, 'Fe2+': { D: 7.19e-10, mu0: -78900 }, 'Na+': { D: 1.334e-9, mu0: -261905 }, 'Cl-': { D: 2.032e-9, mu0: -131228 } }, T: 298.15, mu0T: 298.15 },
      Pt: metal(9523809.523809524),
    },
    regions: [{ material: 'Pt', length: 1e-6 }, { c0: { 'Fe3+': 49.26617526505966, 'Fe2+': 2.8287313025525, 'Na+': 14.483483670977007, 'Cl-': 167.93947207126098 }, material: 'water', length: 3.029892868410713e-6 }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face, face],
    contacts: mirrored ? { left: held({ ...drive }), right: held() } : { left: held(), right: held({ ...drive }) },
    grid: { hmin: 1.4284780382255565e-10 * gridScale, hmax: 6.391660743434045e-8, ratio: 1.1937939652428031 },
  };
  if (drive.I !== undefined) def.contacts[mirrored ? 'left' : 'right'].V = undefined;
  return def;
}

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
  refuses(face({ equation: 'Fe3+ + e- = Fe2+', k0: 1, fixed: {} }), /fixed: planned \(A2\)/);
});

import { impedance } from '../src2/impedance.js';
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
