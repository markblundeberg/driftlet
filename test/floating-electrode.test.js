// A floating Pt (its contact at I = 0) in KCl with Fe³⁺/Fe²⁺, Cl⁻ adsorbing on its surface (Cl⁻ = Clads +
// e⁻) and the iron couple on bare sites only: the public oracle's N1 (corpus 001944, 1.x's jacobian test
// "an iron couple on bare sites only, beside an adsorbate"). At its rest every reaction's net rate is
// zero; with any bare site left, the iron couple's is zero only at its equilibrium, μ̄(e⁻) = μ̄(Fe²⁺) −
// μ̄(Fe³⁺) (the closed form, read from the solution's own levels at the bath), −0.648959 V (1.26 the
// same). Before, the cold solve said steady at +2.824 V with no word: the cold start put the face's plane
// at its bulk's φ (ψ = 0) beside a metal its floated voltage had set, the plane's row 1e11 times its
// tolerance, and Newton carried the floating V up to a full chloride layer that throttles the couple to
// 9e-44 mol/(m²·s), 135 RT from equilibrium (start.js balancePlanes). Such a frozen state is now said
// (steady.js frozenReactions, 'solve.frozen'). Second routes: the closed form, and 2.0 held at the
// couple's voltage then released.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY } from '../src/index.js';
import { internalsOf } from '../src/api.js';
import { steadyWarnings } from '../src/steady.js';
import { stateModel } from '../src/carry.js';

const T = 298.15;
const cell = () => ({
  T,
  species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'Fe3+', z: 3, cRef: 1000 }, { name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'e-', z: -1 }],
  materials: {
    water: { epsr: 0, T, mu0T: T, species: { 'K+': { D: 1.957e-9, mu0: -283270 }, 'Cl-': { D: 2.032e-9, mu0: -131228 }, 'Fe3+': { D: 6.04e-10, mu0: -4700 }, 'Fe2+': { D: 7.19e-10, mu0: -78900 } } },
    Pt: { conductor: { species: 'e-', conductivity: 9523809.523809524 } },
  },
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5, c0: { 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 } }],
  interfaces: { 'Pt|water': {
    capacitance: { C: 0.2, zeroCharge: 0.6 }, diffuse: { epsr: 78.4 },
    surface: { Clads: { mu0: -62000, capacity: 2e-5, theta0: 0.1 } },
    reactions: [{ equation: 'Cl- = Clads + e-', k0: 0.001, alpha: 0.5 }, { equation: 'Fe3+ + e- = Fe2+', k0: 0.001, bare: true }],
  } },
  contacts: { left: { I: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } }, right: { V: 0, bath: { c: { 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, reference: 'Cl-' } } },
  grid: { hmin: 1e-8, hmax: 1e-6 },
});

test('N1: a floating Pt in Fe³⁺/Fe²⁺ with Cl⁻ adsorbing solves cold to its rest, the couple\'s Nernst voltage, as 2.0 held there and released does', () => {
  const dev = compile(cell()), r = dev.solve();
  assert.ok(r.ok, r.reason);
  const n = r.x.length - 1, nernst = -(r.mu['Fe2+'][n] - r.mu['Fe3+'][n]) / FARADAY;
  assert.ok(Math.abs(nernst + 0.648959) <= 1e-6, `the closed form ${nernst}`);
  assert.ok(Math.abs(r.terminals.left.V - nernst) <= 1e-9, `Pt's V ${r.terminals.left.V} V where the couple's equilibrium is ${nernst} (before: +2.824, frozen)`);
  assert.deepEqual(r.warnings.map((w) => w.code), []);
  const face = r.interfaces['Pt|water'];
  assert.ok(face.bare > 0.5 && face.bare < 0.6, `bare ${face.bare} (frozen: 2.5e-59)`);
  // second route: held at the couple's voltage, then released, by solve and over 1e4 s
  const held = dev.solve({ V: { left: nernst } }), freed = dev.solve({ from: held, I: { left: 0 } });
  assert.ok(held.ok && freed.ok, held.reason ?? freed.reason);
  assert.ok(Math.abs(freed.terminals.left.V - r.terminals.left.V) <= 1e-9 && Math.abs(freed.interfaces['Pt|water'].bare - face.bare) <= 1e-9, `released: ${freed.terminals.left.V} V, bare ${freed.interfaces['Pt|water'].bare}`);
  const later = dev.advance({ from: r, by: 1e4 });
  assert.ok(later.ok && Math.abs(later.terminals.left.V - r.terminals.left.V) <= 1e-6, later.reason ?? `after 1e4 s: ${later.terminals.left.V} V`);
});

test('N1: a steady state that holds a reaction far from equilibrium because nothing resolves its rate is said frozen (solve.frozen); a held voltage, which supplies any rate, and the rest are not', () => {
  // the frozen state 1.x's start reached: the Pt held at +2.8243 V (a full chloride layer, its sites
  // 2.5e-59 bare), switched to I = 0 as it stands (a switch keeps a steady state's status, carry rule 5).
  // Held, the contact supplies whatever the throttled couple draws: steady, unsaid. Floating, nothing
  // balances the couple's 9e-44 mol/(m²·s) at 135 RT, and its V is the start's, not the couple's.
  const dev = compile(cell()), root = internalsOf(dev).model;
  const held = dev.solve({ V: { left: 2.8242797822700827 } });
  assert.ok(held.ok, held.reason);
  // (2.8 V from its rest: more ions at the layer's plane than a solution holds, and nothing of a frozen state)
  assert.deepEqual(held.warnings.map((w) => w.code), ['statistics.concentrated'], 'held at a voltage: steady');
  assert.ok(held.interfaces['Pt|water'].bare < 1e-50, `bare ${held.interfaces['Pt|water'].bare}`);
  const floating = dev.advance({ from: held, by: 0, I: { left: 0 } });
  assert.ok(floating.ok, floating.reason);
  const said = (r) => steadyWarnings(stateModel(root, r.state), { ok: true, state: r.state, diagnostics: {} });
  const w = said(floating).find((x) => x.code === 'solve.frozen');
  assert.ok(w, `unsaid: ${JSON.stringify(said(floating))}`);
  assert.ok(Math.abs(w.affinity) > 130 && Math.abs(w.affinity) < 140, `its affinity ${w.affinity} RT`);
  assert.ok(Math.abs(w.rate) < 1e-40, `its rate ${w.rate}`);
  assert.match(w.detail, /reactions\[1\] of face 'Pt\|water' \(Fe3\+ \+ e- = Fe2\+\) sits 13\d RT from equilibrium/);
  assert.match(w.detail, /a frozen state, not the rest, and the voltage of 'left', at a held current, is where the start left its charge/);
  assert.ok(!said(held).some((x) => x.code === 'solve.frozen'), 'held: no word');
  assert.deepEqual(said(dev.solve()).map((x) => x.code), [], 'the rest: no word');
});
