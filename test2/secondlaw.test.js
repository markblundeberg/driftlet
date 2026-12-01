// The second law end to end, on 2.0's public readouts (1.x's test/secondlaw.test.js). In a steady
// state the free energy brought in through the terminals, Σ N_in·μ̄_out over every species at every
// terminal, equals the total dissipation inside: each flux down its own μ̄ drop, N·(μ̄_L − μ̄_R), and
// each reaction's or link's rate times its affinity, r·A. Every one of those terms is non-negative.
// The identity is exact for the discrete equations (sum each box's balance times its μ̄), so it holds
// the readouts (x, φ, μ̄, c, the terminals' supplies and currents, the faces' rates, the ports'
// currents) to an independent recomputation of every dissipation term from the solution and the
// definition: Scharfetter–Gummel fluxes, Ohm's law in a metal, mass action in the bulk, a link's
// conductance. probe.js's ledger books the same identity from the channels inside; this is the
// outside's view, through what a user reads.
//
// V·I is the electrical part of the input; terminals exchanging several species also trade chemical
// free energy through their levels (a concentration cell at open circuit runs on that alone).
//
// 2.0 differs from 1.x in two devices of four, for one missing feature: a conductance link at a
// contact or at a face that isn't capacitive is B4's (2.0 refuses it today: "only 'equilibrium' and
// 'blocked' are in the 2.0 slice"). The silver cell's link is a capacitive membrane's here (between
// two waters: a capacitive face of two materials needs an alignment 2.0 has no spelling for beside
// capacitance), and the silver-nitrate cell's right contact is reversible; 1.x's two devices are the
// todo tests at the end, to pass when B4 lands. On 1 Dec 2026 1.x gave the four devices below the
// same terminal currents and voltages to 1e-14.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT, units } from '../src2/index.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
const B = (x) => (Math.abs(x) < 1e-8 ? 1 - x / 2 : x / Math.expm1(x)); // Bernoulli's x/(eˣ − 1)

// The ledger from the readouts and the definition: input and each kind of dissipation (W/m²).
function freeEnergyBalance(dev, r) {
  const def = dev.definition, z = Object.fromEntries(def.species.map((s) => [s.name, s.z]));
  const n = r.x.length, materialAt = (g) => def.regions[r.region[g]].material;
  const terms = { transport: 0, conduction: 0, bulk: 0, interface: 0, links: 0 };
  let worst = 0; // the most negative single term
  const add = (key, v) => { terms[key] += v; worst = Math.min(worst, v); };
  // each node's box: its half of each segment beside it in its own region (a face's two nodes
  // share an x, each its own region's)
  const lo = new Array(n), hi = new Array(n);
  for (let g = 0; g < n; g++) {
    lo[g] = g > 0 && r.region[g - 1] === r.region[g] ? (r.x[g - 1] + r.x[g]) / 2 : r.x[g];
    hi[g] = g + 1 < n && r.region[g + 1] === r.region[g] ? (r.x[g] + r.x[g + 1]) / 2 : r.x[g];
  }
  for (let g = 0; g + 1 < n; g++) {
    if (r.region[g] !== r.region[g + 1]) continue;
    const h = r.x[g + 1] - r.x[g], mat = def.materials[materialAt(g)];
    if (mat.conductor) {
      // Ohm's law: N = −σ/(z²F²)·∂μ̄/∂x, dissipating σ/(z²F²h)·Δμ̄²
      const { species: s, conductivity: sigma } = mat.conductor, dmu = r.mu[s][g + 1] - r.mu[s][g];
      add('conduction', (sigma / (z[s] * z[s] * F * F * h)) * dmu * dmu);
      continue;
    }
    for (const [s, { D }] of Object.entries(mat.species)) {
      if (!(D > 0)) continue;
      // Scharfetter–Gummel: N = −(D/h)·B(d)·c_L·expm1(Δη), d = zΔφ/V_T (one material, one μ°)
      const d = (z[s] * (r.phi[g + 1] - r.phi[g])) / VT, deta = (r.mu[s][g + 1] - r.mu[s][g]) / RT;
      add('transport', -(D / h) * B(d) * r.c[s][g] * Math.expm1(deta) * (r.mu[s][g] - r.mu[s][g + 1]));
    }
  }
  // bulk reactions by mass action, from the concentrations: r = k_f·Π c^|ν|·(1 − e^{−a}), a = −Σν·μ̄/RT
  for (const rx of def.bulkReactions ?? []) {
    for (let g = 0; g < n; g++) {
      const kf = rx.kf[materialAt(g)];
      if (!(kf > 0)) continue;
      let P = kf, a = 0;
      for (const [s, nu] of Object.entries(rx.nu)) {
        a -= (nu * r.mu[s][g]) / RT;
        for (let k = 0; k < -nu; k++) P *= r.c[s][g];
      }
      add('bulk', (hi[g] - lo[g]) * P * -Math.expm1(-a) * a * RT);
    }
  }
  // faces: each reaction's rate (read by the face's name) times its affinity, each conductance
  // link's flux G/(z²F²)·Δμ̄ (no readout of it on the facade) times its drop
  const index = Object.fromEntries(def.regions.map((reg, k) => [reg.name, k]));
  const faceFlux = {};
  for (const [name, fc] of Object.entries(def.interfaces ?? {})) {
    const [left, right] = name.split('|'), gL = r.region.lastIndexOf(index[left]), gR = r.region.indexOf(index[right]);
    for (const [s, link] of Object.entries(fc.species ?? {})) {
      if (link?.type !== 'conductance') continue;
      const drop = r.mu[s][gL] - r.mu[s][gR], N = (link.G / (z[s] * z[s] * F * F)) * drop;
      (faceFlux[name] ??= {})[s] = N;
      add('interface', N * drop);
    }
    (fc.reactions ?? []).forEach((rx, k) => {
      // (one species a term: 'Ag+ + e- = Ag(s)'; a fixed participant at its μ, the rest at whichever
      // of the face's two nodes holds them)
      const level = (s) => rx.fixed?.[s] ?? [gL, gR].map((g) => r.mu[s]?.[g]).find(Number.isFinite);
      const side = (txt) => txt.trim().split(/\s+\+\s+/).map((t) => /^(\d*)\s*(\S+)$/.exec(t.trim())).map((m) => [m[2], m[1] ? +m[1] : 1]);
      const [lhs, rhs] = rx.equation.split('=').map(side);
      const a = lhs.reduce((sum, [s, nu]) => sum + nu * level(s), 0) - rhs.reduce((sum, [s, nu]) => sum + nu * level(s), 0);
      add('interface', r.interfaces[name].rates[k].rate * a);
    });
  }
  // input at the contacts: each species' supply at the level its reversible link holds; and ports
  // behind a conductance, G/(z²F²) per volume of the window, from the outside's level zF·V
  let input = 0, electrical = 0;
  for (const [t, g] of [['left', 0], ['right', n - 1]]) {
    for (const [s, N] of Object.entries(r.terminals[t].supply)) {
      // (behind a conductance, from the outside's level zF·V, the drop to the node's dissipated)
      const out = def.contacts[t].species?.[s]?.type === 'conductance' ? z[s] * F * r.terminals[t].V : r.mu[s][g];
      input += N * out;
      add('links', N * (out - r.mu[s][g]));
    }
    electrical += r.terminals[t].current * r.terminals[t].V;
  }
  const portFlux = {};
  for (const [name, port] of Object.entries(def.ports ?? {})) {
    const V = r.terminals[name].V, [x0, x1] = port.window;
    for (const [s, link] of Object.entries(port.species)) {
      if (link?.type !== 'conductance') continue;
      const out = z[s] * F * V;
      portFlux[name] = 0;
      for (let g = 0; g < n; g++) {
        const share = Math.max(0, Math.min(hi[g], x1) - Math.max(lo[g], x0));
        if (!(share > 0) || def.regions[r.region[g]].name !== port.region) continue;
        const N = share * (link.G / (z[s] * z[s] * F * F)) * (out - r.mu[s][g]);
        portFlux[name] += N;
        input += N * out;
        add('links', N * (out - r.mu[s][g]));
      }
    }
    electrical += r.terminals[name].current * V;
  }
  const dissipation = Object.values(terms).reduce((a, b) => a + b, 0);
  return { input, electrical, dissipation, terms, worst, faceFlux, portFlux };
}

const check = (label, dev) => {
  const r = dev.solve();
  assert.ok(r.ok, `${label}: ${r.reason}`);
  const b = freeEnergyBalance(dev, r);
  assert.ok(b.input > 0, `${label}: free energy must come in (${b.input})`);
  assert.ok(Math.abs(b.dissipation / b.input - 1) < 1e-10, `${label}: dissipation ${b.dissipation} vs input ${b.input}`);
  assert.ok(b.worst > -1e-12 * b.input, `${label}: a negative dissipation term (${b.worst})`);
  return { r, b };
};

const Nc = units.perCm3(2.8e19), Nv = units.perCm3(1.04e19);
const ohmic = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
const ions = [{ name: 'Ag+', z: 1, cRef: 1000 }, { name: 'NO3-', z: -1, cRef: 1000 }];
const water = (epsr) => ({ epsr, species: { 'Ag+': { D: 1.65e-9, mu0: 77.1e3 }, 'NO3-': { D: 1.9e-9, mu0: -111.3e3 } } });
const plating = () => ({ capacitance: { C: 0.2, zeroCharge: 0.1 }, reactions: [{ equation: 'Ag+ + e- = Ag(s)', fixed: { 'Ag(s)': 0 }, k0: 1e-3, alpha: 0.3 }] });
const collector = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' });
const salt = { 'NO3-': 10, 'Ag+': 10 };
const silver = (membrane, gel = 'water') => ({
  T,
  species: [...ions, { name: 'e-', z: -1 }],
  materials: { water: water(78.5), gel: water(78.5), Ag: { conductor: { species: 'e-', conductivity: 1e3 } } },
  regions: [
    { name: 'Ag1', material: 'Ag', length: 1e-6 }, { name: 'w1', material: 'water', length: 5e-6, c0: salt }, { name: 'gel', material: gel, length: 5e-6, c0: salt },
    { name: 'Ag2', material: 'Ag', length: 1e-6 }, { name: 'w2', material: 'water', length: 5e-6, c0: salt }, { name: 'Ag3', material: 'Ag', length: 1e-6 },
  ],
  interfaces: { 'Ag1|w1': plating(), 'w1|gel': membrane, 'gel|Ag2': plating(), 'Ag2|w2': plating(), 'w2|Ag3': plating() },
  contacts: { left: collector(0), right: collector(0.4) },
  grid: { hmin: 0.1e-9, hmax: 100e-9, ratio: 1.15 },
});
const links = { terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' };
const nitrate = (right) => ({
  T,
  species: ions,
  materials: { water: water(0) },
  regions: [{ name: 'cell', material: 'water', length: 20e-6, c0: { 'NO3-': 10 } }],
  contacts: { left: { V: 0, ...links }, right: { V: 0.05, ...links, ...right } },
  ports: { p: { region: 'cell', window: [8e-6, 12e-6], V: 0.02, terminal: 'Ag+', species: { 'Ag+': { type: 'conductance', G: 1e7 } } } },
  grid: { hmin: 10e-9, hmax: 0.5e-6 },
});

test('second law: a forward-biased pn diode turns all its electrical input into heat', () => {
  const { b } = check('pn diode', compile({
    T,
    species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: { Si: { epsr: 11.7, species: { 'e-': { D: 36e-4, mu0: 0, cRef: Nc }, 'h+': { D: 12e-4, mu0: units.eV(1.12), cRef: Nv } } } },
    regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic(0), right: ohmic(0.5) },
    bulkReactions: [{ nu: { 'e-': -1, 'h+': -1 }, kf: { Si: 1e13 } }], // diffusion length ~0.15 µm
    grid: { hmin: 1e-9, hmax: 20e-9 },
  }));
  assert.ok(b.terms.bulk > 0.01 * b.input, 'recombination takes a real share'); // (97%)
  // electrons and holes both at the metal's level: all the input is electrical, V·I
  assert.ok(Math.abs(b.electrical / b.input - 1) < 1e-9);
  assert.ok(b.terms.transport > 0);
});

test('second law: a liquid junction at open circuit runs on chemical free energy alone', () => {
  const bath = (c, drive) => ({ bath: { c: { 'Na+': c, 'Cl-': c }, reference: 'Cl-' }, ...drive });
  const { b } = check('liquid junction', compile({
    T,
    species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 78.5, species: { 'Na+': { D: 1.33e-9, mu0: -261.9e3 }, 'Cl-': { D: 2.03e-9, mu0: -131.2e3 } } } },
    regions: [{ name: 'water', material: 'water', length: 10e-6 }],
    contacts: { left: bath(100, { V: 0 }), right: bath(10, { I: 0 }) },
    grid: { hmin: 0.2e-9, hmax: 50e-9, ratio: 1.15 },
  }));
  assert.ok(Math.abs(b.electrical) < 1e-12 * b.input, 'no electrical work at open circuit');
});

test('second law: silver electrodes and a bipolar plate, with resistance, plating at each face and a membrane\'s conductance', () => {
  const { r, b } = check('silver cell', compile(silver({ capacitance: { C: 0.01 }, species: { 'Ag+': { type: 'conductance', G: 20 }, 'NO3-': 'blocked' } })));
  assert.ok(Math.abs(b.electrical / b.input - 1) < 1e-9, 'only electrons cross the terminals');
  assert.ok(b.terms.transport > 0 && b.terms.conduction > 0 && b.terms.interface > 0);
  // in series, one current: the plating at each face and the membrane's flux are each I/F
  const I = r.terminals.right.current;
  for (const face of ['Ag1|w1', 'gel|Ag2', 'Ag2|w2', 'w2|Ag3']) assert.ok(Math.abs(Math.abs(r.interfaces[face].rates[0].rate * F) / I - 1) < 1e-9, `${face}: its plating carries the current`);
  assert.ok(Math.abs((-b.faceFlux['w1|gel']['Ag+'] * F) / I - 1) < 1e-9, 'the membrane passes the current (toward −x: I is into the right terminal)');
});

test('second law: silver nitrate with a port behind a conductance', () => {
  const { r, b } = check('port link', compile(nitrate({})));
  assert.ok(b.terms.links > 0, 'the port\'s link dissipates');
  // the port's flux, recomputed over its window, is what it reads
  assert.ok(Math.abs((b.portFlux.p * F) / r.terminals.p.current - 1) < 1e-9, `${b.portFlux.p * F} vs ${r.terminals.p.current} A/m²`);
});

// 1.x's two devices, waiting on B4 (conductance links at a contact and at a face with no capacitance).
test('second law: silver electrodes and a bipolar plate, the gel joined by a conductance at a plain face (1.x\'s)', { todo: 'B4: a conductance link at a dipole face is refused today' }, () => {
  const { b } = check('silver cell, 1.x', compile(silver({ dipole: 0, species: { 'Ag+': { type: 'conductance', G: 20 } } }, 'gel')));
  assert.ok(b.terms.transport > 0 && b.terms.conduction > 0 && b.terms.interface > 0);
});

test('second law: silver nitrate with a port behind a conductance and a contact through one (1.x\'s)', { todo: 'B4: a conductance link at a contact is refused today' }, () => {
  const { b } = check('port and contact links, 1.x', compile(nitrate({ species: { 'Ag+': { type: 'conductance', G: 50 }, 'NO3-': 'blocked' } })));
  assert.ok(b.terms.links > 0.01 * b.input, 'the links take a real share');
});
