// Links passed at a rate (1.x's #55 and #31; definition.js rateLink, features.js contact and
// pinnedLink): at a contact a conductance, an exchange or a surface velocity from the outside phase's
// level to the end node, and at a pinned face a conductance or a permeability between its edges.
// Each against a closed form that shares no code with driftlet: 1.x's own tests, ported (the
// minority carriers' S in series with diffusion, Bethe's thermionic emission over a Schottky
// barrier, an exchange in series with diffusion), and the series resistances of a face.
// (Beside them, 1.x on the same devices with the same silicon data agrees to 4e-15 on the
// Schottky diode: ~/.cache/driftlet-claude/2.0/stage4/b4-links/x/same-si.mjs.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { semiconductor, ohmic, units } from '../src2/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import { compile as compileModel } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { translate } from '../src2/api-definition.js';
import { checkConsistency } from './consistency.js';
import * as P from '../src2/probe.js';

const close = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} against ${b} (${a / b - 1}, allowed ${rel})`);
const ok = (r) => { assert.equal(r.ok, true, r.reason); return r; };
const refused = (def, pattern) => assert.throws(() => compile(def), (e) => e.name === 'DefinitionError' && pattern.test(e.message), `expected ${pattern}`);

// --- a contact's surface velocity: 1.x's test/contacts.test.js, ported
const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, W = 2e-6, NA = units.perCm3(1e16);
const base = (V, eLink) => ({
  T, library: [semiconductor('Si')],
  regions: [{ name: 'base', material: 'Si', length: W, acceptors: NA }],
  contacts: {
    left: { V: 0, terminal: 'h+', phi: 'bulk', species: { 'h+': 'equilibrium', 'e-': { type: 'equilibrium', offset: -V } } },
    // (a rate-linked minority leaves the end's neutrality loose beside ε > 0, refused as 'bulk' since
    // the equilibrium claim's piece: the base continues past the contact, 'uncharged', zero field there)
    right: { V: 0, terminal: 'h+', phi: eLink.type === 'equilibrium' ? 'bulk' : 'uncharged', species: { 'h+': 'equilibrium', 'e-': eLink } },
  },
  grid: { hmin: 5e-9, hmax: 50e-9 },
});

test('a surface velocity at a contact: minority electrons through a base, n₀(e^(V/V_T) − 1)/(W/D + 1/S), and nothing at equilibrium', () => {
  // A p-type base with no recombination: electrons injected at the left (their level raised by V
  // above the holes'), collected at the right through a surface velocity S. In low injection the
  // flux is the base's diffusion and the contact's velocity in series (1.x's test, within 1e-5;
  // here 5e-11 off: SG is exact for the linear profile, and the velocity's law is the closed form's)
  const D = semiconductor('Si').materials.Si.species['e-'].D;
  const ref = ok(compile(base(0, { type: 'equilibrium', offset: 0 })).solve()).c['e-'], n0 = ref[ref.length >> 1];
  for (const S of [10, 1e3, 1e5]) {
    const r = ok(compile(base(0.1, { type: 'velocity', v: S, offset: 0 })).solve());
    // (its supply is into the device: the electrons leave at the right)
    close(-r.terminals.right.supply['e-'], (n0 * Math.expm1(0.1 / VT)) / (W / D + 1 / S), 1e-9, `S = ${S} m/s`);
    // and the left contact passes them in, all of them (no recombination)
    close(r.terminals.left.supply['e-'], -r.terminals.right.supply['e-'], 1e-9, `S = ${S} m/s: what comes in`);
  }
  // at equilibrium nothing passes, and the electrons' level is flat to the contact's
  const r = ok(compile(base(0, { type: 'velocity', v: 1e3, offset: 0 })).solve());
  assert.ok(Math.abs(r.terminals.right.supply['e-']) < 1e-12 * (n0 * semiconductor('Si').materials.Si.species['e-'].D) / W, `${r.terminals.right.supply['e-']}`);
  assert.ok(Math.abs(r.mu['e-'].at(-1) - r.mu['e-'][0]) < 1e-9 * GAS_CONSTANT * T, `${r.mu['e-'].at(-1) - r.mu['e-'][0]} J/mol`);
});

// --- Bethe's thermionic emission: 1.x's test, ported
test('a Schottky diode with emission velocities: thermionic emission, short of it by the depletion region in series; swept as cold', () => {
  // A barrier of 0.85 eV on n-Si (1e16 cm⁻³), the electrons crossing at Bethe's v = A*T²/(F N_c).
  // Forward, the current is thermionic emission's, short of it by the drift and diffusion through the
  // depletion region in series (Crowell–Sze): a few percent here (1.x's band, 0.93 … 0.97; 2.0 reads
  // 0.966 … 0.944). Continued from the last voltage by solve({ from }), each as it is cold.
  const A = 1.12e6, phiB = 0.85, Nc = semiconductor('Si').materials.Si.species['e-'].cRef, v = (A * T * T) / (FARADAY * Nc);
  const def = () => ({
    T, library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: 2e-6, donors: units.perCm3(1e16) }],
    contacts: {
      left: { V: 0, terminal: 'e-', phi: { type: 'pinned', zeroCharge: phiB }, species: { 'e-': { type: 'velocity', v }, 'h+': { type: 'velocity', v: 1e4, offset: 0 } } },
      right: ohmic({ V: 0 }),
    },
    grid: { hmin: 1e-9, hmax: 20e-9 },
  });
  const dev = compile(def());
  let s = ok(dev.solve());
  for (const V of [0.1, 0.2, 0.3, 0.4]) {
    s = ok(dev.solve({ from: s, V: { left: V } }));
    const cold = ok(compile(def()).solve({ V: { left: V } }));
    close(s.terminals.left.current, cold.terminals.left.current, 1e-6, `${V} V: swept against cold`);
    const te = A * T * T * Math.exp(-phiB / VT) * Math.expm1(V / VT), ratio = s.terminals.left.current / te;
    assert.ok(ratio > 0.93 && ratio < 0.97, `${V} V: J/J_TE = ${ratio}`);
  }
});

// --- an exchange: 1.x's test/transport.test.js, ported
const RT = GAS_CONSTANT * 298.15, Dx = 1e-9, L = 1e-5, cR = 1;
const bar = (left, faces) => ({
  T: 298.15, species: [{ name: 'X', z: 0, cRef: 1000 }],
  // (ε = 0: a neutral species alone has no φ; 1.x's bar at ε = 10 had one, held by nothing, which
  // 2.0 refuses as floating)
  materials: { m: { epsr: 0, species: { X: { D: Dx, mu0: 0 } } } },
  regions: faces ? [{ name: 'a', material: 'm', length: L / 2 }, { name: 'b', material: 'm', length: L / 2 }] : [{ name: 'bar', material: 'm', length: L }],
  ...(faces && { interfaces: faces }),
  contacts: { left: { species: { X: left } }, right: { species: { X: { type: 'equilibrium', mu: RT * Math.log(cR / 1000) } } } },
  grid: { hmin: L / 10, hmax: L / 10 },
});

test('an exchange link at a contact: N = k (μ_out − μ)/RT in series with diffusion', () => {
  // The bar's left end exchanges X with an outside phase at c_out through a rate constant k; the
  // right end holds c_R. Steady: N = D (c_0 − c_R)/L = k ln(c_out/c_0), solved for c_0.
  const k = 1e-4, cOut = 2;
  const r = ok(compile(bar({ type: 'exchange', k, mu: RT * Math.log(cOut / 1000) })).solve());
  let lo = cR, hi = cOut;
  for (let it = 0; it < 200; it++) {
    const c0 = 0.5 * (lo + hi);
    if ((Dx * (c0 - cR)) / L > k * Math.log(cOut / c0)) hi = c0;
    else lo = c0;
  }
  close(r.terminals.left.supply.X, (Dx * (lo - cR)) / L, 1e-10, 'the supply');
  close(r.c.X[0], lo, 1e-10, 'c at the contact');
  // the face's flux readout along x, the same throughout
  for (const N of r.flux.X) close(N, (Dx * (lo - cR)) / L, 1e-10, 'the flux along x');
});

test('a permeability at a pinned face (a neutral species): N = (c_L − c_R)/(L/D + 1/P), exact on any grid', () => {
  // between two φ-free regions, its drift μ°'s alone (0 here): P·(c_left edge − c_right edge), in
  // series with the two halves' diffusion; the profile linear in each half, SG exact
  const P = 2e-4, cL = 3;
  const r = ok(compile(bar({ type: 'equilibrium', mu: RT * Math.log(cL / 1000) }, { 'a|b': { species: { X: { type: 'permeability', P } } } })).solve());
  const N = (cL - cR) / (L / Dx + 1 / P);
  close(r.terminals.left.supply.X, N, 1e-10, 'the supply');
  close(r.interfaces['a|b'].flux.X, N, 1e-10, 'the face\'s flux');
  assert.deepEqual(r.interfaces['a|b'].links, { X: 'permeability' });
  const [a, b] = [r.c.X[r.region.lastIndexOf(0)], r.c.X[r.region.indexOf(1)]];
  close(a - b, N / P, 1e-10, 'the step across the face');
});

// --- a conductance at a pinned face: a resistor in series with the two regions'
const SLABS = { n: 10, D: 1e-4, l: 1e-6, G: 3e4 };
const slabs = (V, { n, D, l, G } = SLABS) => ({
  T, species: [{ name: 'e-', z: -1 }],
  materials: { cond: { epsr: 10, species: { 'e-': { D, mu0: 0, cRef: n } } } },
  regions: [{ name: 'a', material: 'cond', length: l, fixedCharge: FARADAY * n }, { name: 'b', material: 'cond', length: l, fixedCharge: FARADAY * n }],
  interfaces: { 'a|b': { species: { 'e-': { type: 'conductance', G } } } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V }) },
  grid: { hmin: 2e-9, hmax: 50e-9 },
});
test('a conductance at a pinned face: a single carrier\'s current through two slabs and the face in series, V/(2l/σ + 1/G)', () => {
  // A one-carrier conductor (electrons over a fixed positive charge, neutral in its bulk), two slabs
  // of it either side of a face that passes the electrons by a conductance G (S/m²). In linear
  // response the current is the series resistances', the slabs' l/σ, σ = F²Dn/RT. The face's level
  // drop moves charge into its Debye layers, an even effect in V: the odd part of I(±V) is the line's
  // to (V/V_T)², 1e-5 at 0.1 mV.
  const { n, D, l, G } = SLABS, sigma = (FARADAY * FARADAY * D * n) / (GAS_CONSTANT * T), def = slabs;
  const V = 1e-4, up = ok(compile(def(V)).solve()), dn = ok(compile(def(-V)).solve());
  const I = (up.terminals.right.current - dn.terminals.right.current) / 2;
  close(I, V / (2 * l / sigma + 1 / G), 1e-5, 'the current into the right contact');
  // the face's own: the electrons' flux toward +x carries −F·N toward +x, which is what enters at the
  // right contact flowing toward −x; and it is G·(V_e,L − V_e,R), V_e = μ̄/(−F)
  const f = up.interfaces['a|b'];
  close(-FARADAY * f.flux['e-'], -up.terminals.right.current, 1e-9, 'the face passes the current');
  const VeL = up.mu['e-'][up.region.lastIndexOf(0)] / -FARADAY, VeR = up.mu['e-'][up.region.indexOf(1)] / -FARADAY;
  close(-FARADAY * f.flux['e-'], G * (VeL - VeR), 1e-9, 'its current G·ΔV');
  assert.deepEqual(f.links, { 'e-': 'conductance' });
});

test('contact links read back: terminals[name].links, each species the contact passes by its link\'s type', () => {
  const r = ok(compile(base(0.1, { type: 'velocity', v: 1e3, offset: 0 })).solve());
  assert.deepEqual(r.terminals.right.links, { 'h+': 'equilibrium', 'e-': 'velocity' });
  assert.deepEqual(r.terminals.left.links, { 'h+': 'equilibrium', 'e-': 'equilibrium' });
});

test('rate links through the probes (second law by kind, derivatives, both gauges) and the drivers\' consistency', () => {
  // (each channel's r·A ≥ 0, zero only at A = 0; its Jacobian against its duals; the electrical and
  // chemical gauges, a reference shift moving the outside levels with the inside's)
  const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 2))}`);
  const devices = {
    velocity: base(0.1, { type: 'velocity', v: 1e3, offset: 0 }),
    conductance: base(0.1, { type: 'conductance', G: 1e3, offset: 0 }),
    exchange: bar({ type: 'exchange', k: 1e-4, mu: RT * Math.log(2 / 1000) }),
    'neutral velocity': bar({ type: 'velocity', v: 1e-4, mu: RT * Math.log(2 / 1000) }),
    permeability: bar({ type: 'equilibrium', mu: RT * Math.log(3 / 1000) }, { 'a|b': { species: { X: { type: 'permeability', P: 2e-4 } } } }),
    'face conductance': slabs(1e-3),
  };
  for (const [label, def] of Object.entries(devices)) {
    const { def1 } = translate(def), m = compileModel(def1);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, `${label}: ${kind}`);
    none(P.secondLaw(m, { samples: 16 }), `${label}: second law`);
    none(P.derivatives(m), `${label}: derivatives`);
    none(P.electricalGauge(m), `${label}: electrical gauge`);
    none(P.chemicalGauge(def1, def1.species.map((_, k) => (k % 2 ? -0.2 : 0.3))), `${label}: chemical gauge`);
  }
  // the drivers against each other, where a terminal passes current: Y(0) by impedance, by fresh
  // solves and by branch (the base and the slabs store charge: their decay too)
  for (const label of ['velocity', 'conductance', 'face conductance']) {
    const { def1 } = translate(devices[label]), m = compileModel(def1), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const cc = checkConsistency(m, s.state, { terminal: 'right' });
    assert.ok(cc.ok && cc.checks.some((c) => c.pass === true), `${label}:\n${cc.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n')}`);
  }
});

test('rate links refused where they mean nothing, each saying why', () => {
  const link = (l) => base(0.1, l);
  refused(link({ type: 'velocity', v: 1e3 }), /offset: give V_i − V_terminal/);
  refused(link({ type: 'velocity', v: -1, offset: 0 }), /\.v \(m\/s\) must be a positive number/);
  refused(link({ type: 'velocity', v: 1e3, offset: 0, mu: 0 }), /an offset from the terminal voltage, not a mu/);
  refused(link({ type: 'exchange', k: 1, mu: 0 }), /an exchange is a neutral species'; 'e-' is charged/);
  refused(link({ type: 'velocity', S: 1e3, offset: 0 }), /\.S: not a field here/);
  refused(bar({ type: 'conductance', G: 1 }), /a conductance carries charge; 'X' is neutral/);
  // a metal's contact: its contact resistance is the drive's R
  const metal = { T, species: [{ name: 'e-', z: -1 }], materials: { Cu: { conductor: { species: 'e-', conductivity: 6e7 } } },
    regions: [{ name: 'w', material: 'Cu', length: 1e-3 }], contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: { V: 0, terminal: 'e-', species: { 'e-': { type: 'conductance', G: 1e4 } } } } };
  refused(metal, /R = 1\/G/);
  // a pinned face's gates never move
  refused(bar({ type: 'equilibrium', mu: 0 }, { 'a|b': { species: { X: { type: 'permeability', P: 1, gates: { m: 1 } } } } }), /gate there never moves/);
});
