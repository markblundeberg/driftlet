// Saltatory conduction on 2.0 (1.x's test/cable.test.js): a thin axon (a = 5 µm) myelinated, nodes of
// Ranvier 1 µm long every millimetre, each with Hodgkin and Huxley's channels at five times their
// density (nodes are packed with them), and internodes whose membrane is myelin, a capacitance 200
// times smaller and no channels. The axoplasm is a strictly neutral solution whose ions drift along
// x; nothing of cable theory is put in. Against a compartmental cable (each node isopotential, each
// internode 50 passive compartments, backward Euler for V, the gates exponentially), the spike
// crosses −30 mV at each node's middle when the cable says, and jumps 8 mm in about 0.2 ms.
//
// 2.0 differs from 1.x here in three ways, each for a reason found on 1 Dec 2026:
// - 1.x made each node and internode a region of the same axoplasm. 2.0 can't yet join two ε = 0
//   regions of one material (that face is B1's Donnan face; the todo below is 1.x's spelling), so
//   here the axon is one region and each node and internode a port on its window. A window takes
//   each node's share as its box's overlap with it, so the nodes hold a·(1 µm) of membrane on any grid.
// - The stimulus (1.x's kit injector) is a port, its current a control of each call.
// - promise: false (1.x's per-step control). With the default promise on the 24 terminals' currents,
//   the rest's advance took 1109 steps to 0.42 ms (the largest 0.53 µs), where promise: false takes
//   210 steps to 30 ms.
// On 1 Dec 2026 the arrivals were the compartmental cable's to 0.04 µs (held to 0.2 µs) and rest
// Newton's to 1.4e-3 mV.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT } from '../src2/index.js';
import { hodgkinHuxley, pulse } from '../src2/kit.js';

const T = 273.15 + 18.5, RT = GAS_CONSTANT * T, VT = RT / F, mV = 1e-3;
const Cm = 0.01, z = { 'Na+': 1, 'K+': 1, 'Cl-': -1, 'A-': -1 };
// Hodgkin and Huxley's reversal potentials (modern convention: rest −65 mV), the leak's carried by Cl⁻.
const E = { 'Na+': 50 * mV, 'K+': -77 * mV, 'Cl-': -54.387 * mV };
const IN = { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 };
const OUT = Object.fromEntries(['Na+', 'K+', 'Cl-'].map((s) => [s, IN[s] * Math.exp((z[s] * E[s]) / VT)]));
const G = { 'Na+': 1200, 'K+': 360, 'Cl-': 3 }; // S/m² of membrane (120, 36, 0.3 mS/cm²)
// The small ions share one D, set so the axoplasm's resistivity is 35.4 Ω·cm (the impermeant anions barely move).
const DA = 1e-11, D = (1 / 0.354 / ((F * F) / RT) - DA * IN['A-']) / (IN['Na+'] + IN['K+'] + IN['Cl-']);
const gates = hodgkinHuxley({ T }).gates;
// NeuroML's rate forms, from their definitions: exp r·e^y, sigmoid r/(1 + e^{−y}), expLinear r·y/(1 − e^{−y})
const rate = (r, V) => {
  const y = (V - r.midpoint) / r.scale;
  if (r.type === 'exp') return r.rate * Math.exp(y);
  if (r.type === 'sigmoid') return r.rate / (1 + Math.exp(-y));
  return (r.rate * y) / -Math.expm1(-y);
};
const inf = (g, V) => rate(g.alpha, V) / (rate(g.alpha, V) + rate(g.beta, V));

const a5 = 5e-6, am5 = 2 / a5, nodes = 12, Ln = 1e-6, Li = 1e-3, P = Ln + Li, Cmy = Cm / 200, gN = 5;
const offset = (s) => (VT / z[s]) * Math.log(OUT[s] / 1000);
const sp = (Dv) => ({ D: Dv, mu0: 0, cRef: 1000 });
const nodePort = (window) => ({
  window, V: 0, terminal: 'K+', area: am5, capacitance: { C: Cm, zeroCharge: 0 }, gates,
  species: {
    'Na+': { type: 'conductance', G: gN * G['Na+'] * am5, offset: offset('Na+'), gates: { m: 3, h: 1 } },
    'K+': { type: 'conductance', G: gN * G['K+'] * am5, offset: offset('K+'), gates: { n: 4 } },
    'Cl-': { type: 'conductance', G: G['Cl-'] * am5, offset: offset('Cl-') },
  },
});
const myelinPort = (window) => ({ window, V: 0, area: am5, capacitance: { C: Cmy, zeroCharge: 0 } });
// the stimulus, 1.x's injector: K⁺ into node 0 through G (the peak current over the window, 2.5 V headroom)
const stimPort = { window: [0, Ln], V: 0, terminal: 'K+', species: { 'K+': { type: 'conductance', G: 100 / (Ln * 2.5) } } };
const base = {
  T,
  species: Object.entries(z).map(([name, zz]) => ({ name, z: zz })),
  materials: { axoplasm: { epsr: 0, species: { 'Na+': sp(D), 'K+': sp(D), 'Cl-': sp(D), 'A-': sp(DA) } } },
  contacts: { left: {}, right: {} }, // sealed ends
};
const Lx = (nodes - 1) * P + Ln;
const axon = ({ c0 = IN } = {}) => {
  const ports = {};
  for (let k = 0; k < nodes; k++) {
    ports[`node${k}`] = { region: 'axon', ...nodePort([k * P, k * P + Ln]) };
    if (k < nodes - 1) ports[`myelin${k}`] = { region: 'axon', ...myelinPort([k * P + Ln, (k + 1) * P]) };
  }
  ports.stim = { region: 'axon', ...stimPort };
  return { ...base, regions: [{ name: 'axon', material: 'axoplasm', length: Lx, c0 }], ports, grid: { hmin: 20e-6, hmax: 20e-6 } };
};

// The compartmental cable, from rest: each node isopotential, each internode 50 passive compartments,
// backward Euler for V (tridiagonal), the gates exponentially (Rush–Larsen). When the spike crosses
// −30 mV at each node, and rest, the root of the nodes' ionic current.
const Inode = (v, m, hh, n) => gN * (G['Na+'] * m * m * m * hh * (v - E['Na+']) + G['K+'] * n * n * n * n * (v - E['K+'])) + G['Cl-'] * (v - E['Cl-']);
const I0 = (v) => Inode(v, inf(gates.m, v), inf(gates.h, v), inf(gates.n, v));
function compartments() {
  let Vr = -0.065;
  for (let it = 0; it < 60; it++) Vr -= I0(Vr) / ((I0(Vr + 1e-7) - I0(Vr - 1e-7)) / 2e-7);
  const len = [], isNode = [], nodeAt = [];
  for (let k = 0; k < nodes; k++) {
    nodeAt.push(len.length);
    len.push(Ln);
    isNode.push(true);
    if (k < nodes - 1) for (let j = 0; j < 50; j++) (len.push(Li / 50), isNode.push(false));
  }
  const N = len.length, sigma = 1 / 0.354, dt = 1e-7;
  const cap = len.map((l, i) => (isNode[i] ? Cm : Cmy) * am5 * l), gAx = len.slice(1).map((l, i) => sigma / (0.5 * (l + len[i])));
  const V = new Float64Array(N).fill(Vr), x = ['m', 'h', 'n'].map((k) => new Float64Array(N).fill(inf(gates[k], Vr)));
  const lo = new Float64Array(N), di = new Float64Array(N), up = new Float64Array(N), rhs = new Float64Array(N);
  const arrive = new Float64Array(nodes).fill(NaN);
  for (let t = 0; t < 0.45e-3; t += dt) {
    for (let i = 0; i < N; i++) {
      if (!isNode[i]) continue;
      ['m', 'h', 'n'].forEach((k, j) => {
        const al = rate(gates[k].alpha, V[i]), be = rate(gates[k].beta, V[i]), xi = al / (al + be);
        x[j][i] = xi + (x[j][i] - xi) * Math.exp(-(al + be) * dt);
      });
    }
    for (let i = 0; i < N; i++) {
      const A = am5 * len[i];
      let g = 0, Ie = 0;
      if (isNode[i]) {
        const gNa = gN * G['Na+'] * x[0][i] * x[0][i] * x[0][i] * x[1][i], gK = gN * G['K+'] * x[2][i] * x[2][i] * x[2][i] * x[2][i], gL = G['Cl-'];
        g = A * (gNa + gK + gL);
        Ie = A * (gNa * E['Na+'] + gK * E['K+'] + gL * E['Cl-']);
      }
      lo[i] = i > 0 ? -gAx[i - 1] : 0;
      up[i] = i < N - 1 ? -gAx[i] : 0;
      di[i] = cap[i] / dt + g - lo[i] - up[i];
      rhs[i] = (cap[i] / dt) * V[i] + Ie + (i === 0 && t >= 0.1e-3 && t < 0.2e-3 ? 100 : 0);
    }
    for (let i = 1; i < N; i++) {
      const w = lo[i] / di[i - 1];
      di[i] -= w * up[i - 1];
      rhs[i] -= w * rhs[i - 1];
    }
    const prev = nodeAt.map((i) => V[i]);
    V[N - 1] = rhs[N - 1] / di[N - 1];
    for (let i = N - 2; i >= 0; i--) V[i] = (rhs[i] - up[i] * V[i + 1]) / di[i];
    nodeAt.forEach((i, k) => {
      if (Number.isNaN(arrive[k]) && prev[k] < -0.03 && V[i] >= -0.03) arrive[k] = t + (dt * (-0.03 - prev[k])) / (V[i] - prev[k]);
    });
  }
  return { Vr, arrive };
}

test('saltatory conduction: a myelinated axon\'s spike jumps node to node, as a compartmental cable says', () => {
  const dev = compile(axon());
  // From the concentrations given, the membrane settles to rest (no pump: it has no steady state).
  const rest = dev.advance({ to: 30e-3, rtol: 1e-4, promise: false, I: { stim: 0 } });
  assert.ok(rest.ok, rest.reason);
  const { Vr, arrive } = compartments(), Vm = rest.ports.node2.Vm[0];
  // (V_m read against φ: the port's V is 0 and its zeroCharge 0, so V_m is φ at its node)
  const g2 = rest.x.findIndex((x) => x >= 2 * P);
  assert.ok(Math.abs(Vm - rest.phi[g2]) < 1e-12 || Math.abs(Vm - rest.phi[g2 - 1]) < 1e-12, `V_m ${Vm} read off φ`);
  assert.ok(Math.abs(Vm - Vr) < 0.01 * mV, `rest ${Vm} vs ${Vr}`);
  // driftlet, recorded every microsecond: when the spike crosses −30 mV at each node's middle
  const sites = [2, 4, 6, 8, 10];
  const run = dev.advance({ from: rest, by: 0.45e-3, rtol: 1e-5, promise: false, I: { stim: pulse({ start: 30.1e-3, width: 0.1e-3, amplitude: 100 }) }, record: { every: 1e-6, probes: sites.map((n) => ({ x: n * P + Ln / 2, quantity: 'phi' })) } });
  assert.ok(run.ok, run.reason);
  const ts = run.trace.t.map((t) => t - 30e-3);
  const at = (v) => {
    for (let i = 1; i < ts.length; i++) if (v[i - 1] < -0.03 && v[i] >= -0.03) return ts[i - 1] + ((ts[i] - ts[i - 1]) * (-0.03 - v[i - 1])) / (v[i] - v[i - 1]);
    return NaN;
  };
  const got = run.trace.probes.map(at);
  // (on 1 Dec 2026, 0.04 µs at most; 1.x's bound was 1 µs, which 2% faster gate rates passed)
  sites.forEach((n, j) => assert.ok(Math.abs(got[j] - arrive[n]) < 0.2e-6, `node ${n}: ${got[j]} s vs ${arrive[n]}`));
  // 8 mm in about 0.2 ms: some 40 m/s, against 2.7 m/s for the same axon bare (18.73 √(5/238)).
  const v = (8 * P) / (got[4] - got[0]);
  assert.ok(v > 10 * 18.73 * Math.sqrt(a5 / 238e-6), `${v} m/s`);
});

test('1.x\'s spelling: each node and internode a region of one axoplasm', () => {
  const regions = [], ports = {};
  for (let k = 0; k < nodes; k++) {
    regions.push({ name: `node${k}`, material: 'axoplasm', length: Ln, c0: IN });
    ports[`node${k}`] = { region: `node${k}`, ...nodePort([k * P, k * P + Ln]) };
    if (k === nodes - 1) break;
    regions.push({ name: `internode${k}`, material: 'axoplasm', length: Li, c0: IN });
    ports[`myelin${k}`] = { region: `internode${k}`, ...myelinPort([k * P + Ln, (k + 1) * P]) };
  }
  ports.stim = { region: 'node0', ...stimPort };
  // (a window written in device x, k·P, meets its region's start, summed from lengths, a few ulps
  // off: within 1e-12 of the region it is at the end.) The regions of one ε = 0 material meet at
  // Donnan faces, every ion tied across each, through a stimulus's first microsecond. Not continuous:
  // a node's window ends at its faces, so the box on the node's side holds its membrane plate's
  // countercharge at the node's density and the box beside it at the myelin's, 200 times less; each
  // box's ions with its plate's charge are neutral, so the ions' composition steps there and the face
  // holds Donnan's jump for the step, some nV (in one region the same step is spread over a cell)
  const dev = compile({ ...base, regions, ports, grid: { hmin: 0.25e-6, hmax: 25e-6, ratio: 1.3 } });
  const r = dev.advance({ by: 1e-6, I: { stim: 0 } });
  assert.ok(r.ok, r.reason);
  let faces = 0;
  for (let g = 0; g + 1 < r.x.length; g++) {
    if (r.region[g] === r.region[g + 1]) continue;
    faces++;
    assert.equal(r.x[g], r.x[g + 1], `the face after node ${g} has its two edge nodes at one x`);
    const u = (r.phi[g + 1] - r.phi[g]) / VT;
    assert.ok(Math.abs(u) < 1e-6, `φ jumps ${u} V_T at x = ${r.x[g]}`);
    for (const [sp, c] of Object.entries(r.c)) {
      const off = z[sp] * u + Math.log(c[g + 1] / c[g]);
      assert.ok(Math.abs(off) < 1e-12, `${sp} at x = ${r.x[g]}: z·Δφ/V_T + ln(c_R/c_L) = ${off}, the jump ${u} V_T`);
    }
  }
  assert.equal(faces, regions.length - 1);
});

test('a cold advance keeps the c0 it was given, numbers or a table, beside a terminal held at a current', () => {
  // (D2's finding 2: a null start at a held current was the device at rest, and without pumps this
  // axon's is the axoplasm run down to the outside's composition, Na⁺ 630 mol/m³ at 1 ns against
  // the 50 written, V_m −13.7 mV, said only by diagnostics.start 'rest'. A c0 written, numbers or a
  // table, is the start's seeds, the stimulus pinned at its V at rest; the definition's I or the
  // call's alike. With none written the null start is still the device at rest: drives.test.js)
  const table = Object.fromEntries(Object.entries(IN).map(([k, v]) => [k, { x: [0, Lx], values: [v, v] }]));
  for (const [c0, how] of [[IN, 'numbers'], [table, 'a table']]) {
    const def = axon({ c0 });
    def.ports = { node0: def.ports.node0, stim: { ...def.ports.stim, I: 0 } };
    delete def.ports.stim.V;
    const dev = compile(def);
    for (const [r, by] of [[dev.advance({ by: 1e-9 }), 'the definition\'s I'], [compile(axon({ c0 })).advance({ by: 1e-9, I: { stim: 0 } }), 'the call\'s I']]) {
      assert.ok(r.ok, r.reason);
      assert.equal(r.diagnostics.start, 'seeds', `${how}, ${by}`);
      for (const [s, c] of Object.entries(IN)) assert.ok(Math.abs(r.c[s][0] / c - 1) < 1e-6, `${how}, ${by}: ${s} ${r.c[s][0]} mol/m³ at 1 ns, c0 ${c}`);
      // (the membrane from the seeds' charge, 0: an uncharged plate, as at a held voltage; its
      // currents at 0 V move it some 30 µV in 1 ns. At rest it was −13.7 mV)
      assert.ok(Math.abs(r.ports.node0.Vm[0]) < 1e-4, `${how}, ${by}: V_m ${r.ports.node0.Vm[0]} V`);
    }
  }
});
