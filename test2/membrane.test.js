// A capacitive face between two electrolytes (Wave 2A, A3's HH brief, step 2): a membrane between
// resolved diffuse layers (ε = 78.3 on both sides), its links conductances or GHK permeabilities.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import * as P from '../src2/probe.js';
import { FARADAY as F, EPS0 } from '../src2/constants.js';
import * as H from './hh-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const eps = 78.3 * EPS0;
// each side's linear diffuse capacitance ε/λ_D, λ_D from its bath's ionic strength
const lambda = (c) => Math.sqrt((eps * H.RT) / (F * F * Object.entries(c).reduce((a, [s, v]) => a + H.z[s] ** 2 * v, 0)));
export const Ceff = 1 / (1 / 0.01 + lambda(H.inside) / eps + lambda(H.outside) / eps);
// a grid that resolves λ_D ≈ 0.44 nm
export const RESOLVED = { hmin: 0.05e-9, hmax: 0.05e-6, ratio: 1.1 };
const conductances = (G) => ({ ...Object.fromEntries(Object.entries(G).map(([s, g]) => [s, { type: 'conductance', G: g }])), 'A-': 'blocked' });
const voltage = (m, s) => { const sol = solution(m, s); return sol.terminals.right.V - sol.terminals.left.V; };

test('a membrane between resolved diffuse layers: the chord resting potential, its own drop at C_eff/C_m of the bulk one, and its RC impedance', () => {
  // HH's resting conductances, ungated (S/m²)
  const G = { 'Na+': 0.107, 'K+': 3.67, 'Cl-': 3 }, Gm = G['Na+'] + G['K+'] + G['Cl-'];
  const chord = Object.keys(G).reduce((a, s) => a + G[s] * H.E[s], 0) / Gm;
  for (const [grid, resolved] of [[{ hmin: 20e-9, hmax: 0.2e-6 }, false], [RESOLVED, true]]) {
    const m = compile(H.axon({ links: conductances(G), gates: null, grid })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const Vb = voltage(m, s.state), sol = solution(m, s.state), { grid: g } = m.spec;
    // (the ions' steady currents, ~0.1 A/m², drop ~1e-7 V across their μm of water)
    assert.ok(Math.abs(Vb - chord) < 3e-7, `rest ${Vb} vs chord ${chord}`);
    const Vm = sol.phi[g.regionStart[1]] - sol.phi[g.regionEnd[0]];
    if (resolved) near(Vm / Vb, Ceff / 0.01, 1e-4, 'the membrane\'s drop over the bulk-to-bulk one, against C_eff/C_m');
    else assert.ok(Vm / Vb > 0.999, `on 20 nm cells the diffuse layers aren't resolved: ${Vm / Vb}`);
    // its impedance held at its current: R_m/(1 + iωR_mC_eff), resolved
    if (!resolved) continue;
    const omegas = [0, 10, 100, 1e3, 1e4], r = impedance(m, s.state, { terminals: ['right'], omegas });
    assert.ok(r.ok, JSON.stringify(r.points.map((p) => p.reason)));
    omegas.forEach((w, q) => {
      const d = Gm * Gm + (w * Ceff) ** 2, re = Gm / d, im = (-w * Ceff) / d;
      assert.ok(Math.hypot(r.Z.re[q] - re, r.Z.im[q] - im) <= 1e-4 * Math.hypot(re, im), `ω ${w}: ${r.Z.re[q]} ${r.Z.im[q]} vs ${re} ${im}`);
    });
  }
});

test('GHK permeability links: the membrane rests at Goldman–Hodgkin–Katz\'s voltage', () => {
  const Pm = { 'Na+': 1e-9, 'K+': 2e-8, 'Cl-': 5e-9 };
  const links = { ...Object.fromEntries(Object.entries(Pm).map(([s, p]) => [s, { type: 'permeability', P: p }])), 'A-': 'blocked' };
  const ghk = H.VT * Math.log((Pm['K+'] * H.outside['K+'] + Pm['Na+'] * H.outside['Na+'] + Pm['Cl-'] * H.inside['Cl-']) / (Pm['K+'] * H.inside['K+'] + Pm['Na+'] * H.inside['Na+'] + Pm['Cl-'] * H.outside['Cl-']));
  const m = compile(H.axon({ links, gates: null, grid: RESOLVED })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  assert.ok(Math.abs(voltage(m, s.state) - ghk) < 3e-7, `rest ${voltage(m, s.state)} vs GHK ${ghk}`);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 3 }))) assert.deepEqual(v.violations, [], kind);
  assert.deepEqual(P.derivatives(m), []);
});

test('the membrane face: its spelling, and what is refused', () => {
  const base = (face, extra = {}) => ({ ...H.axon({ gates: null, links: conductances({ 'K+': 1 }) }), ...extra, interfaces: [face] });
  const cap = { phi: { type: 'capacitive', C: 0.01 } };
  refuses(base({ phi: { type: 'capacitive', C: -1 } }), /interfaces\[0\]\.phi\.C \(F\/m²\) must be a positive number/);
  refuses(base({ ...cap, zeroCharge: 0 }), /interfaces\[0\]\.zeroCharge: not taken by this kind of face, side or contact/);
  refuses(base({ ...cap, species: { 'K+': { type: 'conductance', G: 1, gates: { n: 4 } } } }), /interfaces\[0\]\.species\.K\+\.gates\.n: the face has no gate 'n'/);
  refuses(base({ ...cap, species: { 'K+': { type: 'conductance' } } }), /interfaces\[0\]\.species\.K\+\.G \(S\/m²\) must be a positive number/);
  refuses(base({ ...cap, species: { 'K+': { type: 'leak', G: 1 } } }), /a link is 'equilibrium', 'blocked', \{ type: 'conductance', G \} or \{ type: 'permeability', P \}/);
  // the ε = 0 version as 1.x built it (its face's charge held in the edge cells, a capacitance set by
  // the mesh): refused, naming the diffuse layer that holds it instead (test2/diffuse.test.js)
  const d = base(cap);
  refuses({ ...d, materials: { water: { ...d.materials.water, epsr: 0 } } }, /its left side is strictly neutral \(ε = 0\), so its countercharge needs a diffuse layer/);
});
