// An uncharged metal face (phi: 'uncharged', 1.x's bare face): the C → 0 limit of a double layer.
// No charge on the face, D = 0 at the electrolyte's edge, V_F − φ_edge free, the reactions the
// face's only rows. Validated against closed forms (test2/uncharged-fixtures.js): Nernst at rest;
// silver plating through a stagnant layer of binary AgNO₃, whose limiting current, surface
// concentration and overpotential are exact with migration in (and beside a resolved electrolyte,
// the Debye layer D = 0 makes at a wall carrying current); the capacitive face's steady state
// converging on it at first order in C with the coefficient Frumkin's correction predicts; and Z
// at rest, Randles' circuit with C_dl = 0.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile as compileDef, SliceError } from '../src2/compile.js';
import { compile, DefinitionError } from '../src2/index.js';
import { translate } from '../src2/api-definition.js';
import * as P from '../src2/probe.js';
import { EPS0, FARADAY as F } from '../src2/constants.js';
import { AG, RT, VT, plating, doubleLayer, nernst, ilim, steady, randles } from './uncharged-fixtures.js';

const rel = (a, b) => Math.abs(a - b) / Math.abs(b);
const within = (a, b, tol, what) => assert.ok(rel(a, b) <= tol, `${what}: ${a} vs ${b} (rel ${rel(a, b).toExponential(2)}, tol ${tol})`);
// the electrolyte's edge node, the metal's, and the face's name
const sides = (r, mirrored) => {
  const e = mirrored ? r.region.lastIndexOf(0) : r.region.indexOf(1);
  return { e, m: mirrored ? e + 1 : e - 1, face: mirrored ? 'layer|Ag' : 'Ag|layer', t: mirrored ? 'right' : 'left', bath: mirrored ? 0 : r.x.length - 1 };
};

test('the uncharged face at rest: the metal at the couple\'s Nernst level exactly, no current, no charge; its records pass the probes', () => {
  for (const [epsr, mirrored] of [[0, false], [78.4, false], [0, true]]) {
    const dev = compile(plating({ epsr, mirrored })), s = sides({ region: [], x: [] }, mirrored);
    const rest = dev.solve({ I: { [s.t]: 0 } });
    assert.ok(rest.ok);
    // (V_F = (μ̄_Ag⁺ − μ_Ag)/F, μ̄_Ag⁺ = RT·ln(c_b/c_ref) at φ_bath = 0: −0.13386510385… V)
    assert.ok(Math.abs(rest.terminals[s.t].V - nernst()) <= 1e-13, `ε ${epsr}${mirrored ? ', mirrored' : ''}: ${rest.terminals[s.t].V} vs Nernst ${nernst()}`);
    // (no reaction at rest, to the levels' double-double roundoff: the cold start puts the metal at
    // the couple's zero affinity, start.js floatingVoltages, and Newton has nothing left to do; its
    // rate, 1.6e-36 mol/(m²·s), is 2.5e-32 of the exchange rate k0·(c_b/c_ref)^{1−α})
    const r0 = AG.k0 * Math.pow(AG.cb / 1000, 1 - AG.alpha);
    assert.ok(Math.abs(rest.interfaces[s.face].rates[0].rate) <= 1e-24 * r0, `no reaction at rest: ${rest.interfaces[s.face].rates[0].rate}`);
    assert.equal(rest.electrodes[s.face].charge, 0, 'no charge on the face');
  }
  // the records: second law per kind (the reaction's r·A ≥ 0 its only dissipation), slopes, both gauges
  // (no zeroCharge, so no reference for a chemical shift to move: λ orthogonal to Ag⁺ + e⁻ = Ag(s))
  for (const epsr of [0, 78.4]) {
    const def1 = translate(plating({ epsr, grid: { hmin: epsr ? 1e-9 : 1e-7, hmax: AG.L / 20 } })).def1, m = compileDef(def1);
    assert.deepEqual(P.secondLaw(m, { samples: 16 }), [], 'second law');
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], kind);
    assert.deepEqual(P.derivatives(m, { samples: 4 }), [], 'derivatives');
    assert.deepEqual(P.electricalGauge(m, { samples: 4 }), [], 'electrical gauge');
    assert.deepEqual(P.chemicalGauge(def1, [0.4, -0.7, -0.4], { samples: 4 }), [], 'chemical gauge');
    assert.ok(!m.layout.stores.some((st) => st.id.startsWith('surface@')), 'no store on the face');
  }
});

test('a steady plating current at half the limit: the edge\'s Ag⁺, φ there and the overpotential against the binary electrolyte\'s closed form to 1e-6 (ε = 0, and ε > 0 with the Debye layer D = 0 makes at the wall)', () => {
  const i = -0.5 * ilim();
  for (const [epsr, mirrored] of [[0, false], [0, true], [78.4, false]]) {
    const dev = compile(plating({ epsr, mirrored })), s0 = sides({ region: [], x: [] }, mirrored);
    const rest = dev.solve({ I: { [s0.t]: 0 } }), r = dev.solve({ from: rest, I: { [s0.t]: i } });
    assert.ok(r.ok);
    const s = sides(r, mirrored), th = steady(i, { epsr }), what = `ε ${epsr}${mirrored ? ', mirrored' : ''}`;
    within(r.c['Ag+'][s.e], th.wall, 1e-6, `${what}: Ag⁺ at the edge`);
    // (the reduction's affinity at the face, μ̄_Ag⁺ + μ̄_e − μ_Ag, read from the result's levels)
    within((r.mu['Ag+'][s.e] + r.mu['e-'][s.m] - AG.muAg) / RT, th.A, 1e-6, `${what}: the face's affinity`);
    // the overpotential: the metal's level from rest (its own ohmic drop i·L_m/σ is 2.5e-13 V, under the tolerance)
    within(r.terminals[s.t].V - rest.terminals[s.t].V, th.dV, 1e-6, `${what}: the overpotential`);
    if (epsr === 0) {
      within(r.c['NO3-'][s.e], r.c['Ag+'][s.e], 1e-15, `${what}: neutral at the edge`);
      within(r.phi[s.e] - r.phi[s.bath], th.phiE, 1e-6, `${what}: φ at the edge`);
    } else {
      // (the Debye layer's: NO₃⁻ over Ag⁺ at the wall e^{2sλ}, the space charge D = 0 asks for)
      // (to 1%: the edge's half cell is 0.05λ, and the node isn't the wall: measured 3.3e-3)
      within(r.c['NO3-'][s.e] / r.c['Ag+'][s.e] - 1, Math.expm1(2 * th.sl), 1e-2, `${what}: the wall's space charge`);
    }
    assert.equal(r.electrodes[s.face].charge, 0, `${what}: no charge on the face`);
    within(r.interfaces[s.face].rates[0].rate, -i / F, 1e-9, `${what}: the face's rate carries the current`);
  }
});

test('a double layer of capacitance C converges on the uncharged face at first order, its coefficient Frumkin\'s', () => {
  // σ = C·(Δ(V_F − φ) from rest) at small C, its countercharge across a diffuse layer of C_d = ε/λ at the
  // wall's Ag⁺, whose drop σ/C_d draws Ag⁺ to the plane: the prefactor's (1 − α)·ψ/V_T, so
  // dV(C) − dV(0) → C·(−(1 − α)·Δ/(C_d·∂ln f/∂A)), f(A) = e^{αA} − e^{−(1−α)A}
  const i = -0.5 * ilim(), th = steady(i), delta = th.dV - th.phiE, a = AG.alpha;
  const Cd = (78.4 * EPS0) / Math.sqrt((78.4 * EPS0 * RT) / (F * F * 2 * th.cs));
  const dlnf = (a * Math.exp(a * th.A) + (1 - a) * Math.exp(-(1 - a) * th.A)) / (Math.exp(a * th.A) - Math.exp(-(1 - a) * th.A));
  const coefficient = (-(1 - a) * delta) / (Cd * dlnf);
  const dV = (face) => { const dev = compile(plating({ face })), rest = dev.solve({ I: { left: 0 } }), r = dev.solve({ from: rest, I: { left: i } }); return { dV: r.terminals.left.V - rest.terminals.left.V, rest: rest.terminals.left.V, sigma: r.electrodes['Ag|layer'].charge }; };
  const zero = dV({ phi: 'uncharged' });
  const per = [1e-3, 1e-4, 1e-5, 1e-6].map((C) => {
    const d = dV(doubleLayer(C));
    assert.equal(d.rest, zero.rest, `C ${C}: the same rest (its zero charge the couple's rest)`);
    // (its error O(C): measured −1.46e-2 at 1e-3, −1.50e-5 at 1e-6, the diffuse layer's own drop)
    within(d.sigma / C, delta, 20 * C, `C ${C}: σ/C, the uncharged face's Δ(V_F − φ_edge)`);
    return (d.dV - zero.dV) / C;
  });
  // first order: (dV(C) − dV(0))/C settles to the coefficient, its own error O(C)
  // (measured 0.91820, 0.93155, 0.93291, 0.93304 at C = 1e-3 … 1e-6: an error 15·C)
  per.forEach((p, k) => within(p, coefficient, 20 * Math.pow(10, -(3 + k)) + 2e-5, `C 1e-${3 + k}: (dV − dV₀)/C`));
  assert.ok(rel(per[3], coefficient) < rel(per[1], coefficient) / 5, 'its error falls with C');
});

test('impedance at the uncharged face: Randles\' circuit with C_dl = 0, R_ct + R_Ω in series with the binary salt\'s Warburg, no arc', () => {
  const dev = compile(plating({ grid: { hmin: 1e-8, hmax: AG.L / 1600 } })), rest = dev.solve({ I: { left: 0 } });
  const f = [1e-4, 1e-3, 1e-2, 0.1, 1, 10, 100, 1e3, 1e4];
  const z = dev.impedance({ from: rest, terminal: 'left', f });
  f.forEach((fk, k) => {
    const th = randles(2 * Math.PI * fk), err = Math.hypot(z.Z.re[k] - th.re, z.Z.im[k] - th.im) / Math.hypot(th.re, th.im);
    assert.ok(err <= 2e-6, `${fk} Hz: Z ${z.Z.re[k]} ${z.Z.im[k]}i vs Randles ${th.re} ${th.im}i (${err.toExponential(2)})`);
  });
  // high above the Warburg's corner the face is R_ct alone, not shorted by a C_dl: Z → L_m/σ + R_Ω + R_ct
  const hi = dev.impedance({ from: rest, terminal: 'left', f: [1e6] }), th = randles(2 * Math.PI * 1e6);
  within(hi.Z.re[0], th.re, 2e-6, 'Z at 1 MHz');
  within(th.re, AG.Lm / AG.sigma + th.Ro + th.Rct, 3e-5, 'Randles at 1 MHz, its Warburg 2e-5 of it');
  assert.ok(Math.abs(hi.Z.im[0]) < 1e-4 * hi.Z.re[0], `no arc: Im Z ${hi.Z.im[0]} at 1 MHz`);
});

test('an uncharged face takes no zero charge, diffuse layer, capacitance, inner plane or surface, needs a reaction, and is never the default: each refused by name', () => {
  const pub = (edit, pattern) => {
    const d = plating(); edit(d.interfaces['Ag|layer'], d);
    assert.throws(() => compile(d), (e) => e instanceof DefinitionError && pattern.test(e.message), `expected ${pattern}`);
  };
  pub((f) => { delete f.phi; }, /\.phi: beside a conductor, choose its face's law: phi: 'uncharged' \(no double layer.*or a double layer, capacitance: \{ C, zeroCharge \}, and diffuse: \{ epsr \}/);
  pub((f, d) => { delete f.phi; d.materials.water.epsr = 78.4; }, /choose its face's law: phi: 'uncharged' .* or a double layer, capacitance: \{ C, zeroCharge \}$/);
  pub((f) => { f.phi = 'neutral'; }, /\.phi: 'neutral' became 'uncharged' in 2\.0 \(beside a metal, 1\.x's bare face/);
  pub((f) => { f.phi = { type: 'uncharged', C: 0.2 }; }, /\.phi\.C: an uncharged face \(phi: 'uncharged'\) holds no charge, the C → 0 limit/);
  pub((f) => { f.capacitance = { C: 0.2, zeroCharge: 0 }; }, /give capacitance or phi, not both/);
  pub((f) => { f.diffuse = { epsr: 78.4 }; }, /\.diffuse: an uncharged face \(phi: 'uncharged'\) holds no charge, so there is no countercharge/);
  pub((f) => { f.inner = { layer: { C: 1, adsorbates: { 'NO3-': { mu0: 0, sites: 1e-5, k: 1 } } } }; }, /\.inner: an uncharged face .* adsorbate holds charge/);
  pub((f) => { f.surface = { Hads: { mu0: 0, capacity: 1e-5 } }; }, /\.surface: an electrode's surface on an uncharged face \(phi: 'uncharged'\) is planned/);
  pub((f) => { delete f.reactions; }, /: an uncharged face \(phi: 'uncharged'\) holds no charge and, with no reaction, passes nothing, so its metal is disconnected from the solution/);
  pub((f) => { f.reactions = []; }, /with no reaction, passes nothing/);
  // (src2's own spelling, and its zeroCharge, which the public spelling has nowhere to put)
  const def1 = translate(plating()).def1, face = def1.interfaces['Ag|layer'];
  assert.equal(face.phi, 'neutral', "'uncharged' is src2's 'neutral'");
  assert.throws(() => compileDef({ ...def1, interfaces: { 'Ag|layer': { ...face, zeroCharge: 0 } } }), (e) => e instanceof SliceError && /\.zeroCharge: an uncharged face \(phi: 'neutral'\) holds no charge, so it has no zero charge to set/.test(e.message));
  // its stack: the metal's plane and the edge's, the middle gap's step free
  assert.deepEqual(compileDef(def1).spec.faces[0].gaps, [{ dipole: 0, C: null }, { dipole: null, C: null }, { dipole: 0, C: null }]);
});
