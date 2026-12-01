// A face's readouts beside its ties (Stage 4's B7, 1.x's sol.interfaces[f].{ made, oneWay, V, dipole,
// diffuse, D }): what its reactions make on each side, a permeability's one-way fluxes, the voltage
// across a membrane (and the dipole its gates read it less), its diffuse layers' drops, charges,
// excesses and plane concentrations, and a capacitive face's displacement. Each against a second
// route: the terminal a reaction feeds, Goldman–Hodgkin–Katz's unidirectional flux and Ussing's flux
// ratio, the membrane's Gauss law and Hodgkin–Huxley's steady gates, Gouy–Chapman's closed forms.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile as compileDevice, ResultError } from '../src2/index.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src2/constants.js';
import { feSpec } from './electrode-fixtures.js';
import { metal, held } from './electrode-fixtures.js';
import * as H from './hh-fixtures.js';
import { axonDef } from './api-fixtures.js';

const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, sol: solution(m, s.state) }; };
// Pt | NaCl | Pt, each face capacitive and blocking, the salt strictly neutral with an analytic
// diffuse layer on each face's plane (test2/electrode-diffuse.test.js's gcsCell)
const gcsCell = (V) => ({
  T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
  materials: { water: { epsr: 0, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } }, Pt: metal() },
  regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 1e-6, c0: { 'Na+': 10, 'Cl-': 10 } }, { material: 'Pt', length: 1e-6 }],
  interfaces: [0, 1].map(() => ({ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0.1, diffuse: { epsr: 78.3 } })),
  contacts: { left: held(), right: held({ V }) }, grid: { hmin: 5e-8, hmax: 1e-7, ratio: 1.2 },
});
const B = (x) => (Math.abs(x) < 1e-8 ? 1 - x / 2 : x / Math.expm1(x));

test('made: at each metal of the Fe³⁺/Fe²⁺ cell, its reaction takes e⁻ from the metal\'s side and Fe³⁺, makes Fe²⁺ on the water\'s; the metal\'s terminal supplies what it takes', () => {
  const { m, sol } = solved(feSpec());
  const [a, b] = sol.faceReadouts, ra = sol.faceReactions[0].rate, rb = sol.faceReactions[1].rate;
  // (metal on the left of face 0, on the right of face 1)
  assert.deepEqual(a.made, { left: { 'e-': -ra }, right: { 'Fe3+': -ra, 'Fe2+': ra } });
  assert.deepEqual(b.made, { left: { 'Fe3+': -rb, 'Fe2+': rb }, right: { 'e-': -rb } });
  // a second route: each metal's e⁻ is supplied by its contact, and nothing else moves it at steady state
  const area = m.spec.grid.area[m.spec.grid.regionEnd[0]];
  assert.ok(rel(sol.terminals.left.supply['e-'], -a.made.left['e-'] * area) < 1e-9, `left: supplied ${sol.terminals.left.supply['e-']}, taken ${-a.made.left['e-']}`);
  assert.ok(rel(sol.terminals.right.supply['e-'], -b.made.right['e-'] * area) < 1e-9, `right: supplied ${sol.terminals.right.supply['e-']}, taken ${-b.made.right['e-']}`);
  // (a face with no reaction makes nothing: an empty ledger, not a missing one)
  const { sol: ax } = solved(H.axon({ gates: null, links: { 'K+': { type: 'conductance', G: 3 }, 'Na+': 'blocked', 'Cl-': 'blocked', 'A-': 'blocked' }, analytic: true }));
  assert.deepEqual(ax.faceReadouts[0].made, { left: {}, right: {} });
});

test('oneWay: a permeability\'s one-way fluxes are Goldman–Hodgkin–Katz\'s, P·c·B(zΔφ/V_T) at the planes, their difference the face\'s flux and their ratio Ussing\'s e^{Δμ̄/RT}', () => {
  const Pm = { 'Na+': 1e-9, 'K+': 2e-8, 'Cl-': 5e-9 };
  const links = { ...Object.fromEntries(Object.entries(Pm).map(([s, p]) => [s, { type: 'permeability', P: p }])), 'A-': 'blocked' };
  for (const I of [0, 5]) {
    const { m, sol } = solved(H.axon({ links, gates: null, analytic: true, I }));
    const fr = sol.faceReadouts[0], L = m.spec.grid.regionEnd[0], R = L + 1;
    const plane = Object.fromEntries(sol.faces.filter((e) => e.kind === 'plane').map((e) => [e.plane, e.value]));
    assert.deepEqual(Object.keys(fr.oneWay).sort(), ['Cl-', 'K+', 'Na+'], 'the permeating species, A⁻ blocked');
    for (const [name, P] of Object.entries(Pm)) {
      const z = H.z[name], [toRight, toLeft] = fr.oneWay[name];
      // (each side's concentration at its plane, c_edge·e^{−zψ/V_T}, from the edge's c and the planes' φ)
      const cl = sol.c[name][L] * Math.exp((-z * (plane.left - sol.phi[L])) / H.VT), cr = sol.c[name][R] * Math.exp((-z * (plane.right - sol.phi[R])) / H.VT);
      const d = (z * (plane.right - plane.left)) / H.VT;
      assert.ok(rel(toRight, P * cl * B(d)) < 1e-9, `${name}, I ${I}: toward +x ${toRight} vs GHK ${P * cl * B(d)}`);
      assert.ok(rel(toLeft, P * cr * B(-d)) < 1e-9, `${name}, I ${I}: toward −x ${toLeft} vs GHK ${P * cr * B(-d)}`);
      assert.ok(Math.abs(toRight - toLeft - fr.flux[name]) < 1e-9 * Math.max(toRight, toLeft), `${name}, I ${I}: the difference ${toRight - toLeft} vs the face's flux ${fr.flux[name]}`);
      // Ussing: the one-way fluxes' ratio is e^{Δμ̄/RT}, μ̄ flat across each layer
      assert.ok(rel(toLeft / toRight, Math.exp((sol.mu[name][R] - sol.mu[name][L]) / H.RT)) < 1e-9, `${name}, I ${I}: Ussing's ratio`);
    }
  }
});

test('V and dipole: the voltage across a membrane is φ between its planes, V − dipole = −D/C (its Gauss law), and its gates rest at Hodgkin–Huxley\'s x∞(V − dipole)', () => {
  // HH's rates (J. Physiol. 117, 500, 1952), V in mV, from the paper's forms
  const xl = (x) => (Math.abs(x) < 1e-7 ? 1 + x / 2 : x / (1 - Math.exp(-x)));
  const inf = {
    m: (V) => xl((V + 40) / 10) / (xl((V + 40) / 10) + 4 * Math.exp(-(V + 65) / 18)),
    h: (V) => (0.07 * Math.exp(-(V + 65) / 20)) / (0.07 * Math.exp(-(V + 65) / 20) + 1 / (1 + Math.exp(-(V + 35) / 10))),
    n: (V) => (0.1 * xl((V + 55) / 10)) / (0.1 * xl((V + 55) / 10) + 0.125 * Math.exp(-(V + 65) / 80)),
  };
  for (const dipole of [0, 0.01]) {
    const def = H.axon({ analytic: true });
    def.interfaces = [{ ...def.interfaces[0], dipole }];
    const { m, sol } = solved(def), fr = sol.faceReadouts[0];
    const plane = Object.fromEntries(sol.faces.filter((e) => e.kind === 'plane').map((e) => [e.plane, e.value]));
    assert.ok(Math.abs(fr.V - (plane.right - plane.left)) < 1e-15, `V ${fr.V}`);
    assert.equal(fr.dipole, dipole);
    assert.ok(Math.abs(fr.V - dipole + fr.displacement / m.spec.faces[0].C) < 1e-12, `V − dipole ${fr.V - dipole} vs −D/C ${-fr.displacement / m.spec.faces[0].C}`);
    // (at rest, near −65 mV between the planes; read without the dipole the gates would sit 10 mV off)
    assert.ok(fr.V - dipole < -0.06 && fr.V - dipole > -0.07, `rest ${fr.V - dipole}`);
    const gates = Object.fromEntries(sol.faces.filter((e) => e.kind === 'gate').map((e) => [e.gate, e.value]));
    for (const g of ['m', 'h', 'n']) assert.ok(rel(gates[g], inf[g]((fr.V - dipole) * 1e3)) < 1e-6, `${g}, dipole ${dipole}: ${gates[g]} vs x∞ ${inf[g]((fr.V - dipole) * 1e3)}`);
  }
  // through the facade: the face's V and dipole; at a metal's face V would be a Galvani difference
  // (bookkeeping), so reading it throws, naming why
  const r = compileDevice(axonDef()).solve(), face = r.interfaces['out|in'];
  assert.ok(face.V < -0.06 && face.V > -0.07 && face.dipole === 0 && face.displacement > 0, JSON.stringify(face));
});

test('diffuse: each analytic layer\'s drop ψ, charge and excesses are Gouy–Chapman\'s at its edge\'s concentration, its plane c·e^{−zψ/V_T}, and its charge the metal\'s, opposite', () => {
  const T = 298.15, RT = Rg * T, VT = RT / F, eps = 78.3 * EPS0;
  for (const V of [0.3, -0.2]) {
    const m = compile(gcsCell(V)), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const sol = solution(m, s.state), { grid } = m.spec;
    for (const [f, side, E] of [[0, 'right', grid.regionStart[1]], [1, 'left', grid.regionEnd[1]]]) {
      const d = sol.faceReadouts[f].diffuse[side], c = sol.c['Na+'][E], lambda = Math.sqrt((eps * RT) / (2 * F * F * c)), u = d.psi / VT;
      assert.ok(Math.abs(sol.c['Cl-'][E] / c - 1) < 1e-9, 'a neutral edge');
      const plane = sol.faces.find((e) => e.face === f && e.kind === 'plane').value;
      assert.ok(Math.abs(d.psi - (plane - sol.phi[E])) < 1e-15, `ψ: the plane's φ less the edge's, ${d.psi}`);
      assert.ok(rel(d.charge, -Math.sqrt(8 * eps * RT * c) * Math.sinh(u / 2)) < 1e-9, `V ${V}, face ${f}: q ${d.charge} vs GC ${-Math.sqrt(8 * eps * RT * c) * Math.sinh(u / 2)}`);
      assert.ok(rel(d.excess['Na+'], 2 * c * lambda * Math.expm1(-u / 2)) < 1e-9 && rel(d.excess['Cl-'], 2 * c * lambda * Math.expm1(u / 2)) < 1e-9, `excesses ${JSON.stringify(d.excess)}`);
      assert.ok(rel(d.plane['Na+'], c * Math.exp(-u)) < 1e-12 && rel(d.plane['Cl-'], c * Math.exp(u)) < 1e-12, `plane ${JSON.stringify(d.plane)}`);
      const metal = sol.electrodes.find((e) => e.face === f).charge;
      assert.ok(rel(d.charge, -metal) < 1e-9, `V ${V}, face ${f}: the layer's ${d.charge} against the metal's ${metal}`);
    }
    assert.deepEqual(Object.keys(sol.faceReadouts[0].diffuse), ['right'], 'a layer on the electrolyte\'s side only');
  }
});

test('the facade\'s interfaces: made, oneWay, V, dipole and diffuse by the face\'s name; V where it is bookkeeping throws its reason', () => {
  const r = compileDevice(axonDef()).solve(), face = r.interfaces['out|in'];
  assert.deepEqual(Object.keys(face.diffuse).sort(), ['left', 'right']);
  assert.deepEqual(face.made, { left: {}, right: {} });
  assert.deepEqual(face.oneWay, {}, 'conductances, no permeability');
  // (a flux through each conducting link: the gated ones' too, not only ties')
  assert.deepEqual(Object.keys(face.flux).sort(), ['Cl-', 'K+', 'Na+']);
  assert.ok(Object.values(face.flux).every(Number.isFinite));
  // a metal's face: V is a Galvani difference there
  const metalContact = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' });
  const cell = { T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } }, Pt: { conductor: { species: 'e-', conductivity: 1e7 } } },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-6, c0: { 'Na+': 10, 'Cl-': 10 } }, { name: 'Pt2', material: 'Pt', length: 1e-6 }],
    interfaces: Object.fromEntries(['Pt|water', 'water|Pt2'].map((k) => [k, { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 } }])),
    contacts: { left: metalContact(0.1), right: metalContact(0) } };
  const e = compileDevice(cell).solve(), pt = e.interfaces['Pt|water'];
  assert.ok(e.ok, e.reason);
  assert.throws(() => pt.V, (err) => err instanceof ResultError && /Galvani/.test(err.message), 'V at a metal\'s face');
  assert.throws(() => pt.dipole, (err) => err instanceof ResultError && /zeroCharge/.test(err.message), 'dipole at a metal\'s face');
  assert.ok(Number.isFinite(pt.diffuse.right.psi) && Object.keys(pt.diffuse) + '' === 'right');
});
