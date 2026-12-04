// The Donnan face (k = 0: no plane, no charge on it, φ free across it; a0-face-design §1, 1.x's
// phi: 'neutral', 2.0's 'uncharged') and a bath of its own material at a contact (a Donnan step at the
// end node), each against an answer that shares no code with driftlet: Donnan's partition, Ohm's law
// at a jump, Teorell–Meyer–Sievers. 1.x's tests ported: neutral.test (the jump at ε = 0 and ε > 0),
// contacts.test (an ion exchanger between baths of their own material), neon3.test (a floating gate
// over a strictly neutral Donnan face).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, DefinitionError } from '../src2/index.js';
import { bath } from '../src2/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import { compile as compileSlice } from '../src2/compile.js';
import * as P from '../src2/probe.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} against ${b} (${(a / b - 1).toExponential(2)})`);
const salt = [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }];
const water = (epsr) => ({ epsr, species: { 'Na+': { D: 1.33e-9, mu0: -261.9e3 }, 'Cl-': { D: 2.03e-9, mu0: -131.2e3 } } });
const nacl = (c, opts = {}) => bath({ 'Na+': c, 'Cl-': c }, { reference: 'Cl-', V: 0, ...opts });

// Water | cation exchanger (fixed charge −X, Cl⁻ absent, Na⁺ 2 RT higher) | water, between 10 mM
// baths (1.x's neutral.test). At equilibrium the exchanger holds c_Na = X, and φ jumps at each face by
// Donnan's potential, Δφ/V_T = ln(c_w/X) − Δμ°/RT = ln(10/50) − 2, taken at the face alone.
const X = 50;
const exchanger = (epsr, interfaces) => ({
  T, species: salt,
  materials: { water: water(epsr), M: { epsr: (epsr * 20) / 78.5, species: { 'Na+': { D: 1e-10, mu0: -261.9e3 + 2 * RT } } } },
  regions: [
    { name: 'wL', material: 'water', length: 100e-9 },
    { name: 'M', material: 'M', length: 200e-9, acceptors: X },
    { name: 'wR', material: 'water', length: 100e-9 },
  ],
  ...(interfaces && { interfaces }),
  contacts: { left: nacl(10), right: nacl(10) },
  grid: { hmin: 0.05e-9, hmax: 5e-9, ratio: 1.1 },
});
const donnanJump = Math.log(10 / X) - 2;

test('ε = 0 materials meet at a Donnan face by default: the jump is Donnan\'s, taken at the face, neutral right up to it', () => {
  const dev = compile(exchanger(0)), r = dev.solve();
  assert.equal(r.ok, true, r.reason);
  const gL = r.region.lastIndexOf(r.region[0]), gR = gL + 1, m = compileSlice(sliceOf(0));
  assert.deepEqual(m.spec.faces.map((f) => [f.name, f.structure, f.planes.length]), [['wL|M', 'donnan', 0], ['M|wR', 'donnan', 0]]);
  near(r.c['Na+'][gL], 10, 1e-9, 'Na⁺ at the water\'s edge');
  near(r.c['Cl-'][gL], 10, 1e-9, 'Cl⁻ at the water\'s edge');
  near(r.c['Na+'][gR], X, 1e-9, 'Na⁺ at the exchanger\'s edge');
  near((r.phi[gR] - r.phi[gL]) / VT, donnanJump, 1e-9, 'the jump at the face, in V_T');
  // no displacement passes it (nothing in its typed list but the links' fluxes): no charge on it
  assert.deepEqual(m.layout.faces.map((f) => f.unknowns.map((e) => [e.kind, e.species])), [[['level', 0]], [['level', 0]]], 'Na⁺\'s tie alone (shared), no D');
  assert.equal(r.interfaces['wL|M'].displacement, null);
});

test('an explicit Donnan face (phi: \'uncharged\') at ε > 0: the same jump, and the ε → 0 limit smooth; an alignment beside it, or 1.x\'s spelling, refused', () => {
  const faces = { 'wL|M': { phi: 'uncharged' }, 'M|wR': { phi: 'uncharged' } };
  for (const epsr of [78.5, 1e-3]) {
    const dev = compile(exchanger(epsr, faces)), r = dev.solve();
    assert.equal(r.ok, true, r.reason);
    const mid = (r.region.indexOf(r.region.at(-1)) + r.region.lastIndexOf(r.region[0])) >> 1;
    near(r.c['Na+'][mid], X, 1e-9, `ε ${epsr}: Na⁺ in the exchanger`);
    near((r.phi[mid] - r.phi[0]) / VT, donnanJump, 1e-9, `ε ${epsr}: the exchanger's φ against the bath's`);
  }
  // the general form, planes: [], is the same device
  const general = compile(exchanger(78.5, { 'wL|M': { planes: [] }, 'M|wR': { planes: [] } })).solve();
  const named = compile(exchanger(78.5, faces)).solve();
  assert.deepEqual(Array.from(general.phi), Array.from(named.phi));
  const refused = (interfaces, pattern) => assert.throws(() => compile(exchanger(78.5, interfaces)), (e) => e instanceof DefinitionError && pattern.test(e.message), `expected ${pattern}`);
  refused({ 'wL|M': { phi: 'uncharged', dipole: 0.1 }, 'M|wR': { phi: 'uncharged' } }, /^interfaces\["wL\|M"\]\.dipole: a Donnan face \(phi: 'uncharged'\) has a free φ jump, set by each side's charge, so an alignment would have no effect/);
  refused({ 'wL|M': { planes: [], gaps: [{ dipole: 0.1 }] }, 'M|wR': faces['M|wR'] }, /^interfaces\["wL\|M"\]\.gaps: a Donnan face/);
  refused({ 'wL|M': { phi: 'uncharged', planes: [{ name: 'S' }] }, 'M|wR': faces['M|wR'] }, /^interfaces\["wL\|M"\]\.planes: a Donnan face \(phi: 'uncharged'\) has no plane/);
  refused({ 'wL|M': { phi: 'pinned', planes: [] }, 'M|wR': faces['M|wR'] }, /^interfaces\["wL\|M"\]\.phi: a face with no plane \(planes: \[\]\) is a Donnan face, phi: 'uncharged'/);
  refused({ 'wL|M': { phi: 'neutral' }, 'M|wR': faces['M|wR'] }, /^interfaces\["wL\|M"\]\.phi: 'neutral' became 'uncharged' in 2\.0 \(a Donnan face/);
  // beside a strictly neutral side a pinned face is refused, naming the Donnan face
  assert.throws(() => compile(exchanger(0, { 'wL|M': { dipole: 0 }, 'M|wR': {} })), /interfaces\["wL\|M"\]: a pinned face beside a strictly neutral \(ε = 0\) side has nothing to hold its charge.*give it phi: 'uncharged' \(a Donnan face/);
});

test('the Donnan face through the probes: its ties conjugate, both gauges, the second law per kind', () => {
  for (const epsr of [0, 78.5]) {
    const m = compileSlice(sliceOf(epsr));
    assert.deepEqual(P.derivatives(m), [], `ε ${epsr}`);
    assert.deepEqual(P.electricalGauge(m), [], `ε ${epsr}`);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], `ε ${epsr}: ${kind}`);
  }
});
// (the exchanger in src2's own spelling, for the probes: a bath as links with offsets against Cl⁻)
function sliceOf(epsr) {
  const def = exchanger(epsr);
  const lv = (mu0, z, c) => (mu0 + RT * Math.log(c / 1000)) / (z * FARADAY);
  const end = { V: 0, terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: lv(-261.9e3, 1, 10) - lv(-131.2e3, -1, 10) }, 'Cl-': { type: 'equilibrium', offset: 0 } } };
  const { T: _, ...rest } = def;
  return { ...rest, T, regions: def.regions.map(({ acceptors, ...r }) => (acceptors ? { ...r, fixedCharge: -acceptors * FARADAY } : r)),
    ...(epsr && { interfaces: [{ phi: 'neutral' }, { phi: 'neutral' }] }), contacts: { left: end, right: end } };
}

// Two strictly neutral NaCl solutions of different materials (Na⁺ 3 kJ/mol higher and slower on the
// right) at Donnan equilibrium, c₂ = c₁·e^{−Δμ°/2RT} (both ions tied across the face), then a 10 mV
// jump at the right. With every amount kept, the current at t = 0⁺ is Ohm's through the two uniform
// solutions in series, V/(L₁/κ₁ + L₂/κ₂), κ = F²c(D₊ + D₋)/RT, the face passing it with no
// resistance of its own; concentration polarization at the face then sets in, ∝ t at first. (Each
// edge's balance rows are summed with the other's by the shared ties, so the two edges' charge is
// one cluster's: alone, each edge's continuity read the other's flux, and every jump across a
// strictly neutral Donnan face with two species linked was refused, "singular Schur complement".)
test('a voltage jump across a strictly neutral Donnan face: Ohm\'s law at t = 0⁺', () => {
  const dmu = 3000, c1 = 10, c2 = c1 * Math.exp(-dmu / (2 * RT)), [Dp1, Dp2, Dm] = [1.33e-9, 0.5e-9, 2.03e-9], L = 1e-6;
  const dev = compile({
    T, species: salt,
    materials: { w1: { epsr: 0, species: { 'Na+': { D: Dp1, mu0: 0 }, 'Cl-': { D: Dm, mu0: 0 } } }, w2: { epsr: 0, species: { 'Na+': { D: Dp2, mu0: dmu }, 'Cl-': { D: Dm, mu0: 0 } } } },
    regions: [{ name: 'one', material: 'w1', length: L }, { name: 'two', material: 'w2', length: L }],
    contacts: { left: nacl(c1), right: nacl(c2) },
    grid: { hmin: 2e-9, hmax: 50e-9 },
  });
  const rest = dev.solve();
  assert.equal(rest.ok, true, rest.reason);
  assert.ok(Math.abs(rest.terminals.right.current) < 1e-9, `at rest ${rest.terminals.right.current} A/m²`);
  const kappa = (D, c) => ((FARADAY * FARADAY) / RT) * c * (D + Dm), V = 0.01, ohm = V / (L / kappa(Dp1, c1) + L / kappa(Dp2, c2));
  const a = dev.advance({ from: rest, by: 1e-9, V: { right: V }, rtol: 1e-8, record: { times: [1e-15, 1e-13, 1e-9] } });
  assert.equal(a.ok, true, a.reason);
  const I = a.trace.terminals.right.current;
  // (row 0, the call's start after the jump's projection, t = 0⁺: Ohm's law itself)
  near(I[0], ohm, 1e-9, 'the current at 0⁺');
  near(I[1], ohm, 1e-9, 'the current at 1 fs');
  near(I[2], ohm, 1e-7, 'at 100 fs');
  assert.ok(I[3] < ohm * (1 - 1e-6), `polarization lowers it by 1 ns: ${I[3] / ohm - 1}`);
});

// 1.x's contacts.test: a strictly neutral cation exchanger (fixed charge −X, Na⁺ partitioning by
// k = e^{−1/2}) straight between two NaCl baths of their own material (water). At each edge the
// co-ion's c₋(c₋ + X) = k·c² (the Donnan step at the contact); through it, at zero current,
// J·L = ∫ (2c + X)/(c/D₊ + (c + X)/D₋) dc over the co-ion's edge values (Teorell–Meyer–Sievers).
test('a bath of its own material against an ion exchanger: a Donnan step at the contact, and the salt flux of Teorell–Meyer–Sievers', () => {
  const ws = water(0).species, Xe = 1000, k = Math.exp(-0.5), Dp = 1e-10, Dm = 2e-10, L = 100e-6;
  const def = (left) => ({
    T, species: salt,
    materials: { water: water(0), ix: { epsr: 0, species: { 'Na+': { D: Dp, mu0: ws['Na+'].mu0 + 0.5 * RT }, 'Cl-': { D: Dm, mu0: ws['Cl-'].mu0 } } } },
    regions: [{ name: 'ix', material: 'ix', length: L, acceptors: Xe }],
    contacts: { left, right: nacl(10, { V: undefined, I: 0, material: 'water' }) },
  });
  const r = compile(def(nacl(100, { material: 'water' }))).solve();
  assert.equal(r.ok, true, r.reason);
  const co = (c) => -Xe / 2 + Math.sqrt((Xe * Xe) / 4 + k * c * c);
  const [cL, cR] = [r.c['Cl-'][0], r.c['Cl-'].at(-1)];
  near(cL, co(100), 1e-9, 'the co-ion at the left edge');
  near(cR, co(10), 1e-9, 'the co-ion at the right edge');
  near(r.c['Na+'][0], cL + Xe, 1e-12, 'neutral at the edge');
  const f = (c) => (2 * c + Xe) / (c / Dp + (c + Xe) / Dm);
  let S = 0;
  const n = 2000, h = (cL - cR) / n;
  for (let j = 0; j <= n; j++) S += (j === 0 || j === n ? 1 : j % 2 ? 4 : 2) * f(cR + j * h);
  near(r.terminals.left.supply['Cl-'], (S * h) / 3 / L, 1e-6, 'the salt flux in at the left');
  // without its material, the bath would be the exchanger at that composition: not neutral, and said so
  assert.throws(() => compile(def(nacl(100))), (e) => e instanceof DefinitionError && /^contacts\.left\.bath: its composition is not neutral with region 'ix''s fixed charge.*give the solution's material \(bath\.material\)/.test(e.message));
  assert.throws(() => compile(def(nacl(100, { material: 'brine' }))), /contacts\.left\.bath\.material: "brine" names no material \(the materials are 'water', 'ix'\)/);
});

// A bath at a graded end is the end material there, at its grade's μ° (a facade read the material's
// own, ungraded: Na⁺ held 3 kJ/mol off at the end, c 1/e^{1.2} of the bath's, silently).
test('a bath at a graded end holds its composition at the end, through the grade', () => {
  const dmu = 3000, ramp = { x: [0, 2e-6], values: [-261.9e3, -261.9e3 + dmu] };
  const r = compile({
    T, species: salt, materials: { water: water(0) },
    regions: [{ name: 'w', material: 'water', length: 2e-6, grade: { species: { 'Na+': { mu0: ramp } } } }],
    contacts: { left: nacl(10), right: nacl(10) },
  }).solve();
  assert.equal(r.ok, true, r.reason);
  near(r.c['Na+'].at(-1), 10, 1e-9, 'Na⁺ at the graded end');
  near(r.c['Cl-'].at(-1), 10, 1e-9, 'Cl⁻ at the graded end');
});

// 1.x's neon3.test (Neon's third review, R3 1.7): a Donnan face between two strictly neutral NaCl
// regions (Na⁺ 5 kJ/mol higher on the right), a bath at the left, the right closed, and a floating
// gate (I = 0, 1 F/m²) over the right region. The first step from the start moves the right face
// node's φ̂ by the Donnan jump, its ions balanced alone: the floating gate takes none of it as charge,
// and the terminals' currents sum to zero.
test('a floating gate over a strictly neutral Donnan face keeps its charge through the first step', () => {
  const dev = compile({
    T, species: salt,
    materials: {
      aqL: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } },
      aqR: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 5000 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } },
    },
    regions: [
      { name: 'L', material: 'aqL', length: 5e-7, c0: { 'Na+': 20, 'Cl-': 20 } },
      { name: 'R', material: 'aqR', length: 5e-7, c0: { 'Na+': 100, 'Cl-': 100 } },
    ],
    interfaces: { 'L|R': { phi: 'uncharged', species: { 'Na+': 'equilibrium', 'Cl-': 'equilibrium' } } },
    contacts: { left: nacl(20), right: { phi: 'uncharged', species: { 'Na+': 'blocked', 'Cl-': 'blocked' } } },
    ports: { fgate: { region: 'R', window: [5e-7, 1e-6], area: 1e6, I: 0, capacitance: { C: 1, zeroCharge: 0 } } },
    grid: { hmax: 1.25e-7, minCells: 4 },
  });
  const s = dev.advance({ by: 1e-9 });
  assert.equal(s.ok, true, s.reason);
  assert.ok(Math.abs(s.terminals.fgate.charge) < 1e-15, `the gate's charge ${s.terminals.fgate.charge}`);
  const sum = s.terminals.left.current + s.terminals.fgate.current;
  assert.ok(Math.abs(sum) < 1e-3, `the terminals' currents sum to ${sum} A/m²`);
  // the 1 ms from the jump in one call (continued from s, the 1 ns call's unresolved decay is carried
  // in, and the current's estimate refuses it, as it should)
  const a = dev.advance({ by: 1e-3 });
  assert.equal(a.ok, true, a.reason);
  assert.deepEqual(a.warnings.map((w) => w.code), ['cold.sealed']);
  assert.ok(Math.abs(a.terminals.fgate.charge) < 1e-15, `after 1 ms, the gate's charge ${a.terminals.fgate.charge}`);
});

// The same gate, relaxed, then a 0.05 V jump at the bath. The jump keeps every amount and the gate's
// charge, so every potential moves by the jump (the jump's continuity on the gate's row; without it, as
// for a step, the projection stalled). A step keeps the gate's own row, which sets its voltage only
// through h × the window's ionic current: a call far shorter than the window's charging time C/g
// (3.1e-8 s) that stalls is refused naming the gate (the react family's review, L2; before, the reason
// named a row in the other region).
test('a jump beside a blocking floating gate moves every potential with it; the gate lags it linearly in t; a call that stalls far below its window\'s charging time is refused naming the gate', () => {
  const dev = compile({
    T, species: salt,
    materials: {
      aqL: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } },
      aqR: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 5000 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } },
    },
    regions: [
      { name: 'L', material: 'aqL', length: 5e-7, c0: { 'Na+': 20, 'Cl-': 20 } },
      { name: 'R', material: 'aqR', length: 5e-7, c0: { 'Na+': 100, 'Cl-': 100 } },
    ],
    interfaces: { 'L|R': { phi: 'uncharged', species: { 'Na+': 'equilibrium', 'Cl-': 'equilibrium' } } },
    contacts: { left: nacl(20), right: { phi: 'uncharged', species: { 'Na+': 'blocked', 'Cl-': 'blocked' } } },
    ports: { fgate: { region: 'R', window: [5e-7, 1e-6], area: 1e6, I: 0, capacitance: { C: 1, zeroCharge: 0 } } },
    grid: { hmax: 1.25e-7, minCells: 4 },
  });
  const rest = dev.advance({ by: 1e-3 });
  assert.equal(rest.ok, true, rest.reason);
  const step = 0.05, a = dev.advance({ from: rest, by: 1e-8, V: { left: step } });
  assert.equal(a.ok, true, a.reason);
  // (1e-8 s on, the window has relaxed by 4e-9 V of its 3.1e-8 s)
  assert.ok(Math.abs(a.terminals.fgate.V - rest.terminals.fgate.V - step) < 1e-7, `the gate moved ${a.terminals.fgate.V - rest.terminals.fgate.V} V`);
  rest.phi.forEach((p, i) => assert.ok(Math.abs(a.phi[i] - p - step) < 1e-7, `φ at node ${i}`));
  assert.ok(Math.abs(a.terminals.fgate.charge) < 1e-15, `the gate's charge ${a.terminals.fgate.charge}`);
  // Early on, the window's relaxation is linear in t: at 1e-9, 1e-10 and 1e-13 s, the 1e-8 s call's lag
  // scaled. (1e-9 s was refused until Gauss's stable form took the steps Newton's rounding floor stalled:
  // advance-gauss-floor.test.js. 1e-10 s and shorter were refused until that form carried the start's
  // Gauss residual rather than adding the start's absolute row back: that re-injected the row's rounding
  // at each step, and the step's error ratio doubled at each halving of the step below 1e-17 s (8.6 at
  // 1.4e-17 s, 7,200 at 1.4e-20 s), a kick ∝ 1/h, to underflow; 2.0/gauss-retry-fix. Now 1e-10 s reads
  // the 1e-8 s slope to 4e-5 and 1e-13 s to 0.5%.)
  const lag = a.terminals.fgate.V - rest.terminals.fgate.V - step;
  for (const by of [1e-9, 1e-10, 1e-13]) {
    const c = dev.advance({ from: rest, by, V: { left: step } });
    assert.equal(c.ok, true, c.reason);
    const lagC = c.terminals.fgate.V - rest.terminals.fgate.V - step, linear = lag * (by / 1e-8);
    assert.ok(Math.abs(lagC - linear) < 0.02 * Math.abs(linear), `the gate lags the jump by ${lagC} V at ${by} s, ${lag} V at 1e-8 s`);
  }
  // (a 1e-16 s call stalled, its Newton's line search at steps of 1e-48 s on the ordinary rows, and was refused
  // naming the gate, its window's charging time C/g 3.1e-8 s. Since the jump takes Gauss's stable form and its
  // steps keep it (2.0/dec3c-advance), it is followed: its lag, 4e-17 V by the line, is under the gate V's own
  // rounding (an ulp of 0.05 V is 7e-18 V), and it comes out within 2e-16 V of the line, where its promise is
  // (rtol + atol) RT, 2.6e-5 V. The gate's note on a stall stays in advance.js for the ordinary rows.)
  const b = dev.advance({ from: rest, by: 1e-16, V: { left: step } });
  assert.equal(b.ok, true, b.reason);
  const lagB = b.terminals.fgate.V - rest.terminals.fgate.V - step;
  assert.ok(Math.abs(lagB - lag * 1e-8) < 1e-15, `the gate lags the jump by ${lagB} V at 1e-16 s, the line ${lag * 1e-8} V`);
});

// A Donnan face ties no φ across it: an insulator between two of them holds no charged species to set
// its φ, which then floats, and compile says so, naming the faces (a solve was singular otherwise).
test('an insulator between two Donnan faces: its φ floats, refused naming the faces', () => {
  const def = (right) => ({
    T, species: salt, materials: { w: water(78.5), ox: { epsr: 4, species: {} } },
    regions: [{ name: 'a', material: 'w', length: 1e-6 }, { name: 'ox', material: 'ox', length: 1e-8 }, { name: 'b', material: 'w', length: 1e-6 }],
    interfaces: { 'a|ox': { phi: 'uncharged' }, 'ox|b': right },
    contacts: { left: nacl(10), right: nacl(10) }, grid: { hmin: 1e-9, hmax: 20e-9 },
  });
  assert.throws(() => compile(def({ phi: 'uncharged' })), (e) => e instanceof DefinitionError && /the electrostatic potential floats over φ at x = 1 µm .*a Donnan face \('a\|ox', 'ox\|b'\) ties no φ across it/.test(e.message));
  const r = compile(def({ dipole: 0 })).solve();
  assert.equal(r.ok, true, r.reason);
});

// With every tie a multiplier (ties: 'multipliers', the kept twin; or 'grouped'), a Donnan face
// between two strictly neutral sides linking two ions has two level ties fixing its one free jump
// once a jump's projection keeps the amounts: the step matrix was singular there, "singular Schur
// complement". It is refused by name, naming the default that takes it. And a reaction across a
// Donnan face is refused as not built.
test('a strictly neutral Donnan face linking two ions under multiplier ties, and a reaction across one, refused by name', () => {
  const def = sliceOf(0);
  def.materials = { ...def.materials, w2: { ...def.materials.water } };
  def.regions = [{ name: 'a', material: 'water', length: 1e-6 }, { name: 'b', material: 'w2', length: 1e-6 }];
  def.grid = { hmin: 2e-9, hmax: 50e-9 };
  for (const ties of ['multipliers', 'grouped']) assert.throws(() => compileSlice(def, { ties }), /face a\|b: a Donnan face between two strictly neutral sides linking Na\+, Cl- needs its ties shared/);
  assert.equal(compileSlice(def).spec.faces[0].structure, 'donnan');
  assert.throws(() => compileSlice({ ...def, interfaces: [{ reactions: [{ equation: 'Na+(left) = Na+(right)', k0: 1 }] }] }), /interfaces\[0\]\.reactions: a reaction across a Donnan face \(phi: 'neutral'\) is not built yet/);
  // a rate link across it (pinned faces have them) is planned; a charge on it is not a Donnan face's
  assert.throws(() => compileSlice({ ...def, interfaces: [{ phi: 'neutral', species: { 'Na+': { type: 'conductance', G: 1 } } }] }), /interfaces\[0\]\.species\.Na\+: a conductance across a Donnan face \(phi: 'neutral'\) is planned/);
  assert.throws(() => compileSlice({ ...def, interfaces: [{ phi: 'neutral', sheetCharge: 1e-3 }] }), /interfaces\[0\]\.sheetCharge: a Donnan face \(phi: 'neutral'\) holds no charge/);
});
