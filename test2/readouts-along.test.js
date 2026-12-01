// Readouts along x (Stage 4's B7, 1.x's sol.flux and sol.muStd): each species' flux toward +x across
// each segment, and each species' standard level μ° + zFφ per node; and the Maxwell–Stefan and
// electrolyte readouts through the facade. The flux against Fick's law in series (planar, and the
// cylinder's logarithm), and against each box's balance in a recombining diode; μ° + zFφ against
// Vstd and against the ideal law.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile as compileDevice } from '../src2/index.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { bath } from '../src2/kit.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { longDiode } from './recombination-fixtures.js';
import { feSpec } from './electrode-fixtures.js';

const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);
const T = 298.15, RT = GAS_CONSTANT * T;

// O₂ diffusing from one bath to the other through two waters of different D (and μ°), a salt beside
// it at rest; the face between them a pinned one, O₂ in equilibrium across it
const D1 = 2e-9, D2 = 0.5e-9, L1 = 10e-6, L2 = 20e-6, cL = 0.25, cR = 0.05;
function oxygen(geometry) {
  const water = (D, mu0) => ({ epsr: 78, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 }, O2: { D, mu0 } } });
  return {
    T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'O2', z: 0, cRef: 1 }],
    materials: { w1: water(D1, 0), w2: water(D2, 0) },
    regions: [{ name: 'a', material: 'w1', length: L1 }, { name: 'b', material: 'w2', length: L2 }],
    interfaces: { 'a|b': { dipole: 0 } },
    contacts: { left: bath({ 'Na+': 10, 'Cl-': 10, O2: cL }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 10, 'Cl-': 10, O2: cR }, { reference: 'Cl-', V: 0 }) },
    ...(geometry && { geometry }),
  };
}

test('flux along x: a neutral species between two baths carries Fick\'s flux in series through every segment and the face, planar and cylindrical (a total, mol/s per metre)', () => {
  // planar: N = Δc/(L₁/D₁ + L₂/D₂); Scharfetter–Gummel at z = 0 is Fick's difference, exact for a
  // linear profile, so every segment and the face carry it to round-off
  const planar = compileDevice(oxygen()).solve(), N = (cL - cR) / (L1 / D1 + L2 / D2);
  assert.equal(planar.flux.O2.length, planar.x.length - 1, 'one flux per segment');
  assert.ok(planar.flux.O2.every((v) => rel(v, N) < 1e-11), `O₂: ${Math.min(...planar.flux.O2)} … ${Math.max(...planar.flux.O2)} vs ${N}`);
  assert.ok(['Na+', 'Cl-'].every((s) => planar.flux[s].every((v) => Math.abs(v) < 1e-12 * N)), 'the salt at rest');
  assert.ok(rel(planar.interfaces['a|b'].flux.O2, N) < 1e-11 && rel(planar.terminals.left.supply.O2, N) < 1e-11, 'the face and the left bath\'s supply');
  // a cylinder from r₀: the steady flux through each shell is 2πD·Δc/ln(r₁/r₀), in series; the
  // segments' cross-section is their length over ∫dx/A, so the discrete flux telescopes to it exactly
  const r0 = 5e-6, r1 = r0 + L1, r2 = r1 + L2, Ncyl = (cL - cR) / (Math.log(r1 / r0) / (2 * Math.PI * D1) + Math.log(r2 / r1) / (2 * Math.PI * D2));
  const cyl = compileDevice(oxygen({ type: 'cylindrical', r0 })).solve();
  assert.ok(cyl.flux.O2.every((v) => rel(v, Ncyl) < 1e-10), `O₂ through a cylinder: ${Math.min(...cyl.flux.O2)} … ${Math.max(...cyl.flux.O2)} vs ${Ncyl} mol/(s·m)`);
  // (a face's own flux is per area of the face, as its rates are: the total over 2πr₁)
  assert.ok(rel(cyl.interfaces['a|b'].flux.O2, Ncyl / (2 * Math.PI * r1)) < 1e-10, `the face's ${cyl.interfaces['a|b'].flux.O2} per m² vs ${Ncyl / (2 * Math.PI * r1)}`);
});

test('flux along x: in a diode with SRH, each box\'s fluxes in less out are what recombines in it, the ends\' the contacts\' supplies', () => {
  const m = compile(longDiode({ Va: 0.45 }).def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const sol = solution(m, s.state), { vol } = m.spec.grid, [rx] = sol.bulkReactions, last = sol.x.length - 1;
  let worst = 0, scale = 0;
  for (const name of ['e-', 'h+']) {
    const J = sol.flux[name];
    scale = Math.max(scale, ...J.map(Math.abs));
    // (into box g: the segment on its left, less the one on its right, plus its terminal's supply)
    for (let g = 0; g <= last; g++) {
      const into = (g > 0 ? J[g - 1] : sol.terminals.left.supply[name]) - (g < last ? J[g] : -sol.terminals.right.supply[name]);
      worst = Math.max(worst, Math.abs(into - rx.rate[g] * vol[g]));
    }
  }
  assert.ok(worst < 1e-9 * scale, `the boxes' balances: worst ${worst} against fluxes of ${scale} mol/(m²·s)`);
  // (the face between p and n carries the carriers too: its pair of nodes' segment, the face's flux)
  const f = m.spec.grid.regionEnd[0];
  assert.equal(sol.x[f], sol.x[f + 1], 'the face\'s pair of nodes');
  assert.ok(rel(sol.flux['e-'][f], sol.faces.find((e) => e.kind === 'flux' && e.species === 'e-').value) < 1e-12, 'the face\'s segment');
});

test('muStd: μ° + zFφ per node, Vstd·zF for a charged species, μ° alone for a neutral one, and μ̄ − μ° − zFφ = RT ln(c/c_ref) where ideal; NaN in a metal', () => {
  const d = oxygen();
  d.materials.w1.species.O2.mu0 = 3000; d.materials.w2.species.O2.mu0 = -2000;
  d.materials.w2.species['Na+'].mu0 = 1500;
  const r = compileDevice(d).solve();
  for (const [name, z] of [['Na+', 1], ['Cl-', -1], ['O2', 0]]) {
    r.x.forEach((_, g) => {
      const mu0 = r.region[g] === 0 ? (name === 'O2' ? 3000 : 0) : name === 'O2' ? -2000 : name === 'Na+' ? 1500 : 0;
      assert.ok(Math.abs(r.muStd[name][g] - (mu0 + z * F * r.phi[g])) < 1e-9, `${name} at node ${g}: ${r.muStd[name][g]}`);
      if (z !== 0) assert.ok(Math.abs(r.muStd[name][g] / (z * F) - r.Vstd[name][g]) < 1e-12, `${name}: Vstd`);
      const cRef = name === 'O2' ? 1 : 1000;
      assert.ok(Math.abs(r.mu[name][g] - r.muStd[name][g] - RT * Math.log(r.c[name][g] / cRef)) < 1e-8, `${name} at node ${g}: the ideal law`);
    });
  }
  // (a metal has a Fermi level but no standard level of its carrier: 1.x's NaN)
  const m = compile(feSpec()), s = solve(m, null), sol = solution(m, s.state);
  assert.ok(sol.muStd['e-'].every((v, g) => m.spec.grid.nodeRegion[g] === 1 || Number.isNaN(v)), 'NaN in the metal');
  assert.ok(sol.muStd['Fe3+'].every((v, g) => (m.spec.grid.nodeRegion[g] === 1) === Number.isFinite(v)), 'Fe³⁺ in the water only');
});

test('the facade reads electrolytes and mixtures: a dilute salt\'s κ = F²(D₊ + D₋)c/RT and t₊ = D₊/(D₊ + D₋), a Maxwell–Stefan region\'s velocity', () => {
  const Dp = 1.33e-9, Dm = 2.03e-9, c = 10;
  const r = compileDevice({ T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { w: { epsr: 0, species: { 'Na+': { D: Dp, mu0: 0 }, 'Cl-': { D: Dm, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: 1e-4, c0: { 'Na+': c, 'Cl-': c } }], contacts: { left: bath({ 'Na+': c, 'Cl-': c }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': c, 'Cl-': c }, { reference: 'Cl-', V: 0 }) } }).solve();
  const [e] = r.electrolytes, kappa = (F * F * (Dp + Dm) * c) / RT;
  assert.deepEqual([e.name, e.cation, e.anion, r.electrolytes.length], ['w', 'Na+', 'Cl-', 1]);
  assert.ok(e.conductivity.every((k) => rel(k, kappa) < 1e-9) && e.t0plus.every((t) => rel(t, Dp / (Dp + Dm)) < 1e-12), `κ ${e.conductivity[0]} vs ${kappa}, t₊ ${e.t0plus[0]}`);
  assert.deepEqual(r.mixtures, [], 'no Maxwell–Stefan region');
  // a concentrated binary electrolyte in its solvent, uniform: the volume-averaged velocity 0
  const ms = compileDevice({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: 1 / 30000 } }, D: { 'Li+|S': 1e-9, 'X-|S': 2e-9, 'Li+|X-': 3e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: 1e-4, c0: { 'Li+': 1000, 'X-': 1000 } }],
    contacts: { left: bath({ 'Li+': 1000, 'X-': 1000, S: 30000 }, { reference: 'X-', V: 0 }), right: bath({ 'Li+': 1000, 'X-': 1000, S: 30000 }, { reference: 'X-', V: 0 }) } }).solve();
  assert.ok(ms.ok, ms.reason);
  assert.equal(ms.mixtures.length, 1);
  assert.deepEqual([ms.mixtures[0].name, ms.mixtures[0].closure], ['el', 'volumes']);
  assert.ok(ms.mixtures[0].velocity.every((v) => Math.abs(v) < 1e-15), `v: ${ms.mixtures[0].velocity}`);
  assert.ok(rel(ms.electrolytes[0].t0plus[0], 1 / 3) < 1e-12, `t⁰₊ = Đ₊S/(Đ₊S + Đ₋S): ${ms.electrolytes[0].t0plus[0]}`);
});
