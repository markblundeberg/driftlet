// Hodgkin–Huxley gates (Wave 2A, A3's third fold): each gate a state of its face, x ∈ [0, 1], with
// its own unknown and row, dx/dt = α(V)(1 − x) − β(V)x, V the gap's drop −D/C (design §7); gated
// conductance and GHK links across a capacitive membrane between resolved diffuse layers.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { stability } from '../src/stability.js';
import { solution } from '../src/readout.js';
import { hhGate, gated, linear, sg } from '../src/constitutive.js';
import * as dual from '../src/dual.js';
import * as P from '../src/probe.js';
import * as H from './hh-fixtures.js';
import { compile as publicCompile } from '../src/index.js';
import { aqueous, bath, hodgkinHuxley } from '../src/kit.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const RESOLVED = { hmin: 0.05e-9, hmax: 0.05e-6, ratio: 1.1 };
const rate = (r, V) => { const y = (V - r.midpoint) / r.scale; return r.type === 'exp' ? r.rate * Math.exp(y) : r.type === 'sigmoid' ? r.rate / (1 + Math.exp(-y)) : Math.abs(y) < 1e-8 ? r.rate * (1 + y / 2) : (r.rate * y) / -Math.expm1(-y); };
const xinf = (name, V) => { const a = rate(H.HH_GATES[name].alpha, V), b = rate(H.HH_GATES[name].beta, V); return a / (a + b); };
const gatesOf = (m, s) => Object.fromEntries(solution(m, s).faces.filter((e) => e.kind === 'gate').map((e) => [e.gate, e.value]));
const drops = (m, s) => {
  const sol = solution(m, s), g = m.spec.grid;
  return { Vb: sol.terminals.right.V - sol.terminals.left.V, Vm: sol.phi[g.regionStart[1]] - sol.phi[g.regionEnd[0]] };
};
// the space-clamped ODE at its device limit (~/.cache/driftlet-claude/2.0/hh/hh_ode.py, mpmath, no
// driftlet code): gates at V_m = σ/C_m, links on V_b = σ/C_m + the two Gouy–Chapman drops
export const ODE = { rest: { Vb: -0.06533856238615054, Vm: -0.0645058227183291, modes: [[-121.74524466453236, 0], [-193.28089952411577, 392.0712777547934]] } };

test('the gate law: NeuroML\'s three rates against their closed forms, its slopes against differences and duals', () => {
  const VT = H.VT, slope = new Float64Array(2), s2 = new Float64Array(2);
  const X = [0, 1].map(() => new Float64Array(3)), out = new Float64Array(3), t = [0, 1, 2, 3].map(() => new Float64Array(3));
  const code = (r) => [['exp', 'sigmoid', 'expLinear'].indexOf(r.type), r.rate, r.midpoint, r.scale];
  for (const name of ['m', 'h', 'n']) {
    const g = H.HH_GATES[name], p = [VT, ...code(g.alpha), ...code(g.beta)];
    // (expLinear through its removable point, V = midpoint, and either side)
    for (const V of [-0.1, -0.065, g.alpha.midpoint, g.alpha.midpoint + 1e-9, -0.02, 0.04]) for (const x of [0, 0.3, 1]) {
      const r = hhGate.value(p, [x, V / VT], slope);
      near(r, rate(g.alpha, V) * (1 - x) - rate(g.beta, V) * x, 1e-12, `${name} at ${V}, ${x}`);
      for (let k = 0; k < 2; k++) {
        const h = 1e-6, a = [x, V / VT], b = [x, V / VT];
        a[k] += h; b[k] -= h;
        const fd = (hhGate.value(p, a, s2) - hhGate.value(p, b, s2)) / (2 * h);
        assert.ok(Math.abs(slope[k] - fd) <= 1e-6 * (Math.abs(fd) + Math.abs(r) + 1), `${name} ∂/∂x${k}: ${slope[k]} vs ${fd}`);
      }
      dual.seed(X[0], x, 0); dual.seed(X[1], V / VT, 1);
      hhGate.dual(p, X, out, t);
      near(out[0], r, 1e-12, `${name}: dual value`);
      for (let k = 0; k < 2; k++) assert.ok(Math.abs(out[1 + k] - slope[k]) <= 1e-12 * (Math.abs(slope[k]) + 1), `${name}: dual slope ${k}`);
    }
    // it holds [0, 1]: at x = 0 it rises (α ≥ 0), at 1 it falls (−β ≤ 0); its slope in x is −(α + β)
    for (const V of [-0.1, -0.05, 0, 0.05]) {
      assert.ok(hhGate.value(p, [0, V / VT], slope) >= 0 && hhGate.value(p, [1, V / VT], slope) <= 0 && slope[0] < 0, `${name} at ${V}`);
    }
  }
  // gated: the base rate times Π x^p, its duals the same
  for (const [base, np, inputs] of [[linear, 1, [0.7]], [sg, 1, [-1.2, -0.4, 0.3, 1.1]]]) {
    const law = gated(base, np, 2), p = [2.5, 3, 1], x = [...inputs, 0.6, 0.35], s = new Float64Array(x.length), b = new Float64Array(base.arity);
    near(law.value(p, x, s), base.value(p, inputs, b) * 0.6 ** 3 * 0.35, 1e-14, `gated ${base.name}`);
    const Xd = x.map((v, k) => dual.seed(new Float64Array(x.length + 1), v, k)), o = new Float64Array(x.length + 1);
    law.dual(p, Xd, o, Array.from({ length: law.scratch }, () => new Float64Array(x.length + 1)));
    for (let k = 0; k < x.length; k++) assert.ok(Math.abs(o[1 + k] - s[k]) <= 1e-12 * (Math.abs(s[k]) + 1e-300), `gated ${base.name}: slope ${k} ${o[1 + k]} vs ${s[k]}`);
  }
});

test('the axon at rest: each gate at α/(α + β) of the membrane\'s own drop, the chord rest, its modes the ODE\'s', () => {
  const m = compile(H.axon({ I: 0, grid: RESOLVED })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const { Vb, Vm } = drops(m, s.state), x = gatesOf(m, s.state);
  for (const name of ['m', 'h', 'n']) near(x[name], xinf(name, Vm), 1e-12, `${name} at α/(α + β) of V_m`);
  // the chord rest, at the gates' own conductances
  const g = { 'Na+': H.G['Na+'] * x.m ** 3 * x.h, 'K+': H.G['K+'] * x.n ** 4, 'Cl-': H.G['Cl-'] };
  const chord = Object.keys(g).reduce((a, k) => a + g[k] * H.E[k], 0) / Object.values(g).reduce((a, b) => a + b, 0);
  assert.ok(Math.abs(Vb - chord) < 3e-7, `rest ${Vb} vs chord ${chord}`);
  // against the ODE's device limit (the diffuse layers resolved: V_m is V_b less their drops)
  assert.ok(Math.abs(Vb - ODE.rest.Vb) < 3e-6 && Math.abs(Vm - ODE.rest.Vm) < 3e-6, `V_b ${Vb}, V_m ${Vm} vs the ODE's ${ODE.rest.Vb}, ${ODE.rest.Vm}`);
  const st = stability(m, s.state, { modes: 3 });
  assert.ok(st.ok, st.reason);
  const [real, pair] = ODE.rest.modes;
  near(st.modes[0].lambda.re, real[0], 1e-4, 'the leading real mode');
  near(st.modes[1].lambda.re, pair[0], 3e-4, 'the pair\'s rate');
  near(Math.abs(st.modes[1].lambda.im), pair[1], 3e-4, 'the pair\'s frequency');
  // nothing grows: certified by the contour count on the 20 nm grid (on the resolved one it can't
  // separate the pencil from zero at DC: the modes it finds all decay, as above)
  const mc = compile(H.axon({ I: 0 })), sc = stability(mc, solve(mc, null).state, { modes: 2, contour: true, contourBudget: 16384 });
  assert.equal(sc.verdict, 'stable', sc.reason);
  assert.equal(sc.diagnostics.contour.unstable, 0);
});

test('the gates and links through the probes: duals, both gauges, the second law per kind (gates modulating, links dissipative)', () => {
  for (const links of [undefined, { 'Na+': { type: 'permeability', P: 1e-6, gates: { m: 3, h: 1 } }, 'K+': { type: 'permeability', P: 1.3e-6, gates: { n: 4 } }, 'Cl-': { type: 'permeability', P: 6e-9 }, 'A-': 'blocked' }]) {
    const def = H.axon({ I: 0.05, links }), m = compile(def);
    assert.deepEqual(P.derivatives(m), []);
    assert.deepEqual(P.electricalGauge(m), []);
    const k = P.byKind(m, { samples: 4 });
    assert.equal(k.modulating.channels, 3);
    for (const [kind, v] of Object.entries(k)) assert.deepEqual(v.violations, [], kind);
    // (the reference shifts in the null space: none of the species reacts, so each alone)
    assert.deepEqual(P.chemicalGauge(def, [0.4, -1.1, 0.7, 0.2]), []);
  }
});

// Design §7, master's d8add2d: the gates read the drop the layer carries, −D/C, not a Galvani
// difference. One device described twice: the right side's μ° raised by zFδ for every species and
// the face's dipole −δ is the same device, its membrane charge and its gates unchanged.
test('the gates read the gap\'s drop: the same device with the right side\'s μ° raised by zFδ and the dipole −δ', () => {
  const base = H.axon({ I: 0.05 }), at = (delta) => {
    const d = structuredClone(base);
    d.materials.right = structuredClone(d.materials.water);
    for (const [name, sp] of Object.entries(d.materials.right.species)) sp.mu0 += H.z[name] * 96485.33212331001 * delta;
    d.regions[1].material = 'right';
    d.interfaces[0].dipole = -delta;
    // the inside bath's offsets move with its μ°
    for (const [name, link] of Object.entries(d.contacts.right.species)) link.offset += delta;
    const m = compile(d), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    return { x: gatesOf(m, s.state), V: solution(m, s.state).terminals.right.V };
  };
  const ref = at(0);
  for (const delta of [0.025, -0.025]) {
    const r = at(delta);
    for (const name of ['m', 'h', 'n']) near(r.x[name], ref.x[name], 1e-10, `δ ${delta}: ${name}`);
    // (the inside bath's μ̄ is the same; its offset rose by δ, so its terminal voltage fell by δ)
    near(r.V + delta, ref.V, 1e-9, `δ ${delta}: the terminal voltage, δ lower`);
  }
});

// The docs' voltage clamp (device.md, "Voltage-gated channels"), held cold at every voltage from −150 to +150 mV. At 2.7.0 47 of 183 (three lengths) were refused, +80 mV and up and
// −135 mV and down: a gate all but open has a net rate α(1 − x) − βx whose tolerance, taken of itself, was under what one ulp of x moves it by.
test('a voltage clamp solves at every voltage: each gate at α/(α + β), read from Hodgkin and Huxley\'s own rates', () => {
  const T = 279.45, hh = hodgkinHuxley({ T }), sea = { 'Na+': 440, 'K+': 20, 'Cl-': 460 }, axoplasm = { 'Na+': 50, 'K+': 400, 'Cl-': 450 };
  // their rates at 6.3 °C (1/s, V in mV from outside), α and β of m, h, n, written here
  const expLinear = (k, y) => (Math.abs(y) < 1e-9 ? k : (k * y) / -Math.expm1(-y));
  const rates = { m: [(v) => expLinear(1e3, (v + 40) / 10), (v) => 4e3 * Math.exp(-(v + 65) / 18)], h: [(v) => 70 * Math.exp(-(v + 65) / 20), (v) => 1e3 / (1 + Math.exp(-(v + 35) / 10))], n: [(v) => expLinear(100, (v + 55) / 10), (v) => 125 * Math.exp(-(v + 65) / 80)] };
  for (const length of [1e-5]) {
    const dev = publicCompile({
      T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T })], regions: [{ name: 'out', material: 'water', length, c0: sea }, { name: 'in', material: 'water', length, c0: axoplasm }],
      interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 86 }, gates: hh.gates, gating: { ...hh.gating, inside: 'in', voltage: 'membrane' }, species: hh.species } },
      contacts: { left: bath(sea, { reference: 'phi', V: 0 }), right: bath(axoplasm, { reference: 'phi', V: -0.065 }) },
    });
    for (let mV = -150; mV <= 150; mV += 5) {
      const r = dev.solve({ V: { right: mV / 1000 } });
      assert.ok(r.ok, `${length} m at ${mV} mV: ${r.reason}`);
      const face = r.interfaces['out|in'], V = 1000 * (face.planes.right - face.planes.left);
      for (const [g, [a, b]] of Object.entries(rates)) { const x = a(V) / (a(V) + b(V)); assert.ok(Math.abs(face.gates[g] - x) < 1e-9, `${mV} mV: ${g} ${face.gates[g]}, its rates' ${x}`); }
    }
    for (const mV of [-150, 85, 120]) { const rest = dev.solve(), r = dev.advance({ from: rest, by: 0.2, V: { right: mV / 1000 } }); assert.ok(r.ok, `stepped to ${mV} mV: ${r.reason}`); }
  }
});
