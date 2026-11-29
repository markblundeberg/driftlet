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
