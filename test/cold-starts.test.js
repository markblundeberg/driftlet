// Cold starts where a user starts (2.0/cold-starts): a demo page starts from a null state, and the
// templates found three ordinary devices whose cold start failed. Each test checks the cold start
// against a second route to the same state: the same device started from a state carried in, the
// same physics written without the part that broke it, or the same solve from an ideal state. The
// start changes Newton's first guess, never the equations it solves, so the root must be the one the
// second route reaches.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, EPS0, AVOGADRO } from '../src/index.js';
import { aqueous, bath, hodgkinHuxley, ghkCurrent } from '../src/kit.js';
import { bisect } from '../src/start.js';
import { internalsOf } from '../src/api.js';
import { advance } from '../src/advance.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const most = (a, b) => a.reduce((m, v, k) => Math.max(m, Math.abs(v - b[k])), 0);

// An iron port in a 1 mm film of 0.5 M NaCl, a trace of Fe²⁺ (the corrosion-under-a-drop template's
// electrode). The cold start (start.js tier 3) set Fe²⁺'s level at zero affinity with the iron, ~2 M at
// zeroCharge −0.4 V and 6.5e16 mol/m³ at 0, while the projection keeps its seed: from 1e-6 mol/m³ Newton
// walked the exponential down 1 RT an iteration and exceeded its 24 (at 1e-4 it needed 16), and at
// zeroCharge 0 the first factor was singular. Now a charged store kept at its seed starts there.
const ironLib = () => {
  const lib = aqueous(['Na+', 'Cl-', 'Fe2+'], { epsr: 0 });
  lib.species.push({ name: 'e-', z: -1 });
  return lib;
};
const reactions = [{ equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5 }];
// (split: the film in two regions, the port in the first, so the face between them is a row two
// half-boxes share, as at the drop template's rings)
const iron = (rx, c, zeroCharge, split = false) => {
  const c0 = { 'Na+': 500, 'Cl-': 500 + 2 * c, 'Fe2+': c };
  return {
    T: 298.15, library: [ironLib()],
    regions: split ? [{ name: 'film', material: 'water', length: 5e-4, c0 }, { name: 'far', material: 'water', length: 5e-4, c0 }] : [{ name: 'film', material: 'water', length: 1e-3, c0 }],
    ports: { iron: { region: 'film', terminal: 'e-', V: 0, area: 1e3, capacitance: { C: 0.2, zeroCharge }, reactions: rx } },
    grid: { hmin: 2e-5, hmax: 2e-5 },
  };
};

test('a trace species beside a port\'s reaction starts cold: the run is the one from the same state carried in from the reactionless device', () => {
  for (const [c, zeroCharge, split] of [[1e-6, -0.4], [1e-6, 0], [1e-6, -0.4, true]]) {
    const cold = ran(compile(iron(reactions, c, zeroCharge, split)).advance({ by: 0.1 }), `cold, Fe2+ ${c}, zeroCharge ${zeroCharge}${split ? ', split' : ''}`);
    // (the second route, the template's workaround: the reactionless device's cold solve, which holds
    // every seed, carried into the device with the reaction)
    const idle = compile(iron([], c, zeroCharge, split)), dev = idle.edit({ 'ports/iron/reactions': reactions });
    const warm = ran(dev.advance({ from: dev.carry(idle.solve()), by: 0.1 }), 'carried');
    for (const s of ['Fe2+', 'Na+', 'Cl-']) {
      const e = most(cold.c[s], warm.c[s]) / Math.max(...warm.c[s]);
      // (one root: a different one would differ at order one. The two runs' steps may differ, by their
      // first: the split film's are 1.9e-9 of the peak apart, the single film's identical)
      assert.ok(e < 1e-6, `${s} at zeroCharge ${zeroCharge}: the cold run is ${e.toExponential(2)} of its peak from the carried one`);
    }
    assert.ok(Math.max(...cold.c['Fe2+']) > 10 * c, 'and the iron dissolved: Fe2+ above its seed');
  }
});

// A sealed squid-axon cell with a stimulus port (the action-potential template): a pump-less GHK
// membrane between a bath and a cytoplasm sealed at its far end, a K⁺ port held at I. A null start at
// a held current pins the port's terminal at its V at rest (advance.js), but the cold guess under the
// projection took that terminal at the bath's V̂: its K⁺ level, spread from the port, was 25 RT off, the
// cytoplasm's φ̂ by neutrality 11 RT against 0.41 at rest, and the sealed A⁻, flat at its seeds' total,
// e^-47 under its seed beside the membrane: "Newton stalled at the level of A-". At I = 0 the port
// passes nothing, so the cell with it must run as the cell without it, which never had a pin.
function squid(port) {
  const T = 279.45, VT = (GAS_CONSTANT * T) / FARADAY;
  const out = { 'Na+': 440, 'K+': 20, 'Cl-': 450, 'A-': 10 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52, 'A-': 398 };
  const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
  water.species.push({ name: 'A-', z: -1, cRef: 1000 });
  water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
  const hh = hodgkinHuxley({ T }), z = { 'Na+': 1, 'K+': 1, 'Cl-': -1 };
  const ghk = Object.fromEntries(Object.entries(hh.species).map(([ion, { G, gates }]) => {
    const E = (VT / z[ion]) * Math.log(out[ion] / inside[ion]);
    return [ion, { type: 'permeability', P: (G * (-0.065 - E)) / ghkCurrent(z[ion], inside[ion], out[ion], -0.065, T), ...(gates && { gates }) }];
  }));
  return compile({
    T, library: [water],
    regions: [{ name: 'outside', material: 'water', length: 5e-6, c0: out }, { name: 'cytoplasm', material: 'water', length: 20e-6, c0: inside }],
    interfaces: { 'outside|cytoplasm': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.4 }, gates: hh.gates, gating: { ...hh.gating, inside: 'cytoplasm' }, species: { ...ghk, 'A-': 'blocked' } } },
    contacts: { left: bath(out, { reference: 'phi', V: 0 }) },
    ...(port && { ports: { pipette: { region: 'cytoplasm', window: [20e-6, 25e-6], terminal: 'K+', species: { 'K+': { type: 'conductance', G: 1e6 } }, I: 0 } } }),
    grid: { hmin: 50e-9, hmax: 1e-6 },
  });
}

test('a sealed cell with a current-held port starts cold, and at I = 0 runs as the same cell without the port', () => {
  const record = { every: 1e-4, probes: [{ x: 22e-6, quantity: 'phi' }] };
  const a = ran(squid(true).advance({ by: 2e-3, I: { pipette: 0 }, record }), 'with the port');
  const b = ran(squid(false).advance({ by: 2e-3, record }), 'without it');
  // (from the first recorded step on: a trace's row 0 is the cold projection at t0⁺, which the port's pin
  // moves by 2.5e-6 V; the cells agree to 1e-14 V by 0.1 ms, the first step relaxing the difference)
  const e = most(a.trace.probes[0].slice(1), b.trace.probes[0].slice(1));
  assert.ok(e < 1e-9, `the cytoplasm's φ with the port is ${e.toExponential(2)} V from the cell's without it`);
  // (and the membrane charged toward rest from the uncharged start: φ inside below −50 mV by 2 ms)
  assert.ok(a.trace.probes[0].at(-1) < -0.05, `φ inside at 2 ms: ${a.trace.probes[0].at(-1)} V`);
});

// 10 mM HCl between two Ag|AgCl-like contacts written as species links (the concentration-cell
// template, its table μ°), under Debye–Hückel's limiting law. The cold guess's φ̂ is the contacts'
// (−57.66 RT, the table's μ°(Cl⁻) carried into it); φ̂ has a value only where neither ion is past
// Debye–Hückel's fold, a window [−63.4, −52] RT here, and tier 2's search for one from 0 stepped
// ±2^k/8 and jumped from −32 to −64 over it. The start refused, blaming the statistics.
function hcl(c, stats) {
  const T = 298.15, RT = GAS_CONSTANT * T;
  const l = aqueous(['H+', 'Cl-'], { epsr: 0 }), mu0 = (s) => l.materials.water.species[s].mu0;
  if (stats) l.materials.water.statistics = [{ type: 'debye-huckel', species: ['H+', 'Cl-'], epsr: 78.4, a: 0 }];
  const eps = EPS0 * 78.4, lB = FARADAY ** 2 / (4 * Math.PI * eps * RT * AVOGADRO);
  const lnGamma = (-lB * Math.sqrt((2 * FARADAY ** 2 * c) / (eps * RT))) / 2; // (the contacts' activity c·γ either way: one cell, its statistics apart)
  const electrode = (drive) => ({ ...drive, terminal: 'Cl-', phi: 'bulk', species: { 'Cl-': 'equilibrium', 'H+': { type: 'equilibrium', offset: (mu0('H+') + mu0('Cl-') + 2 * RT * (Math.log(c / 1000) + lnGamma)) / FARADAY } } });
  return compile({ T, library: [l], regions: [{ name: 'a', material: 'water', length: 2e-3, c0: { 'H+': c, 'Cl-': c } }], contacts: { left: electrode({ V: 0 }), right: electrode({ I: 0 }) }, grid: { hmin: 1e-5, hmax: 1e-4 } });
}

test('a cold solve under Debye–Hückel finds φ̂ in the window where the statistics hold: the state solved from the ideal one carried in', () => {
  for (const c of [10, 1000]) {
    const cold = ran(hcl(c, true).solve(), `cold, ${c} mol/m³`);
    const ideal = hcl(c, false), dh = ideal.edit({ 'materials/water/statistics': [{ type: 'debye-huckel', species: ['H+', 'Cl-'], epsr: 78.4, a: 0 }] });
    const warm = ran(dh.solve({ from: dh.carry(ideal.solve()) }), 'from the ideal state');
    assert.ok(most(cold.phi, warm.phi) < 1e-9, `φ: ${most(cold.phi, warm.phi)} V apart`);
    // (the offset puts the contacts' activity at c·γ, so the bulk sits at c itself; the ideal cell's at c·γ)
    assert.ok(Math.abs(cold.c['H+'][5] / c - 1) < 1e-9, `H+ ${cold.c['H+'][5]} against ${c}`);
  }
  // the search itself: a decreasing f with a value only on [−63.4, −52], its root at −57.7, from 0
  const f = (x) => (x < -63.4 || x > -52 ? NaN : -57.7 - x);
  assert.ok(Math.abs(bisect(f, 0) + 57.7) < 1e-9, `bisect from 0: ${bisect(f, 0)}`);
});

// docs-device's finding 3: a non-neutral c0 in a strictly neutral region. The cold projection keeps
// each seed and lets the box's neutrality go as the redundant row of a closed cluster, so the charge
// came through, and the first steps relaxed it: refused 611 steps later as a terminal current over its
// promise. 1.x refused the definition. The facade now refuses it before a cold advance (api-awkward's
// CallError, definition.js c0OffNeutral, naming a balancing c0); the projection guards it too, for a
// raw advance(model, null), refusing at its start with the node.
test('a cold advance refuses a c0 that is charged where the region is strictly neutral: the facade by name, the projection on its own', () => {
  const cell = (c0) => compile({ T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4, c0 }],
    contacts: { left: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }), right: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }) } });
  const charged = cell({ 'K+': 10, 'Cl-': 11 });
  assert.throws(() => charged.advance({ by: 1e-6 }), /advance: a cold start begins at each region's c0/);
  const r = advance(internalsOf(charged).model, null, {}, { t1: 1e-6 });
  assert.equal(r.ok, false);
  assert.match(r.reason, /^the Gauss-consistent start: the c0 written is charged at φ at x = [^(]*\(node \d+, region 's'\) \(Σ z·c -1\.00 mol\/m³ there\), in a strictly neutral region/);
  assert.doesNotMatch(r.reason, /solve\(\)'s state/);
  ran(cell({ 'K+': 10, 'Cl-': 10 }).advance({ by: 1e-6 }), 'a neutral c0');
});

// The refusal audit's A4: from a null state, the hint "its first steps follow the cold guess's
// relaxation: solve … at the drive and advance from its state" went on every step failure, a free
// junction's after 71,560 accepted steps. It belongs to a failure in the run's first steps.
test('a null start\'s step failure names the cold guess only in its first steps', () => {
  const dev = compile(iron(reactions, 1e-2, -0.4));
  const early = dev.advance({ by: 1, numerics: { maxAttempts: 3 } });
  assert.equal(early.ok, false);
  assert.ok(early.diagnostics.accepted < 100);
  assert.match(early.detail, /its first steps follow the cold guess's relaxation/);
  const late = dev.advance({ by: 1, numerics: { maxAttempts: 150 } });
  assert.equal(late.ok, false);
  assert.ok(late.diagnostics.accepted >= 100, `${late.diagnostics.accepted} accepted`);
  assert.doesNotMatch(late.reason, /cold guess/);
});

// A plate that starts uncharged on a terminal whose V is free holds no charge to size the first step by: sized by its rounding
// it was 1e-32 s, and every such run was refused.
test('an uncharged electrode left at no current drifts to its couple\'s voltage as its double layer charges', () => {
  const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, C = 0.2, k0 = 1e-6, c = { 'Na+': 500, 'Cl-': 1000, 'Fe2+': 100, 'Fe3+': 100 };
  const dev = compile({ T, library: [aqueous(Object.keys(c), { epsr: 0 })], species: [{ name: 'e-', z: -1 }], regions: [{ name: 'film', material: 'water', length: 1e-4, c0: c }],
    ports: { metal: { region: 'film', window: [0, 3e-5], terminal: 'e-', I: 0, area: 1e6, capacitance: { C, zeroCharge: 0 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0, alpha: 0.5 }] } },
    contacts: { right: bath(c, { reference: 'phi', V: 0 }) } });
  const E = ran(dev.solve(), 'rest').terminals.metal.V, i0 = FARADAY * k0 * 0.1;
  assert.ok(Math.abs(E - 0.769) < 0.003);
  // C dV/dt = 2 i₀ sinh((E − V)/2V_T): tanh((E − V)/4V_T) falls as e^(−i₀t/(C V_T))
  for (const by of [1e-4, 1e-2, 1]) {
    const r = ran(dev.advance({ by }), `${by} s`), V = E - 4 * VT * Math.atanh(Math.tanh(E / (4 * VT)) * Math.exp((-i0 * by) / (C * VT)));
    assert.ok(Math.abs(r.terminals.metal.V - V) < 1e-3, `${by} s: ${r.terminals.metal.V} V, for ${V}`);
  }
  // from 0 V at the first instant, its currents balanced, so a cutoff is met when it's reached and not at the start
  const first = ran(dev.advance({ by: 0 }), 'the start').terminals;
  assert.ok(Math.abs(first.metal.V) < 1e-6 && Math.abs(first.right.current) < 1e-6, `at t = 0: ${first.metal.V} V, ${first.right.current} A/m²`);
  const at = ((C * VT) / i0) * Math.log(Math.tanh(E / (4 * VT)) / Math.tanh((E - 0.3) / (4 * VT)));
  for (const level of [0.3, { above: 0.3 }]) {
    const { stopped } = ran(dev.advance({ by: 1e-3, until: { V: { metal: level } } }), 'to 0.3 V');
    assert.ok(Math.abs(stopped.time / at - 1) < 0.01, `0.3 V at ${stopped.time} s, for ${at}`);
  }
  // and charged at a current from the start
  const on = ran(dev.advance({ by: 1e-3, I: { metal: 100 } }), 'charging');
  assert.ok(Math.abs(on.terminals.metal.current - 100) < 1e-9);
});
