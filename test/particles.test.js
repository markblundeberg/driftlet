// particles(r) (src/particles.js): the dots are a stochastic sample of a result. In a long run each
// cell holds, on average, the dots its concentration gives, the dots crossing each boundary, net, are
// its flux, and each reaction makes and unmakes them at its one-way rates. 1.x's test/particles.test.js
// on 2.0 devices, and two cases 2.0 adds (a face's and a port's reactions, each at its exchange rate
// in equilibrium). Seeded, so each run is the same; the tolerances are four standard deviations of the
// sampling (or what a time-correlated count allows, said where).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, metal, ohmic, bath, half, hodgkinHuxley, particles, KitError } from '../src/kit.js';

const T = 298.15, RT = GAS_CONSTANT * T;
const seeded = (seed) => () => ((seed = (seed * 16807) % 2147483647) - 1) / 2147483646;
const solved = (def) => { const r = compile(def).solve(); assert.ok(r.ok, r.reason); return r; };
const within = (count, want, what, sigma = Math.sqrt(want)) => assert.ok(Math.abs(count - want) < 4 * sigma, `${what}: ${count}, expected ${want} ± ${sigma.toPrecision(3)}`);

// A neutral species diffusing through a gel slab between two baths: c falls linearly from 1 to 0.1
// mol/m³, J = D Δc/L. With decay, it also decays in the slab, X → nothing (its equilibrium
// concentration ~e⁻²⁰), and the far side is closed.
const gel = (length = 1e-4, { decay = 0, right = 'bath' } = {}) => {
  const mu0 = decay ? 20 * RT : 0;
  return {
    version: 2, T, species: [{ name: 'X', z: 0, cRef: 1 }],
    materials: { gel: { epsr: 0, species: { X: { D: 1e-9, mu0 } } } },
    regions: [{ name: 'gel', material: 'gel', length }],
    bulkReactions: decay ? [{ equation: 'X = 0', kf: { gel: decay } }] : [],
    contacts: {
      left: { phi: 'uncharged', species: { X: { type: 'equilibrium', mu: mu0 } } },
      right: right === 'bath' ? { phi: 'uncharged', species: { X: { type: 'equilibrium', mu: mu0 + RT * Math.log(0.1) } } } : { phi: 'uncharged' },
    },
    grid: { hmax: 1e-6 },
  };
};
const slab = (opts) => solved(gel(1e-4, opts));

// Run a swarm, sampling the dots in each cell every step after a warm-up.
// (and count the dots made and unmade: the cells' balance makes up any pair a contact or a reaction
// gets wrong, so the density alone can't see one, but the events do)
const run = (sw, nm, dt, steps) => {
  for (let i = 0; i < steps / 10; i++) sw.step(dt);
  sw.crossed[nm].up.fill(0);
  sw.crossed[nm].down.fill(0);
  const hist = new Float64Array(sw.cells.length), events = { made: 0, unmade: 0 };
  for (let i = 0; i < steps; i++) {
    sw.step(dt);
    for (const d of sw.dots) if (d.species === nm) hist[d.cell]++;
    for (const ev of sw.events) if (ev.species === nm && ev.kind in events) events[ev.kind]++;
  }
  return { mean: hist.map((v) => v / steps), T: dt * steps, events };
};

test('through a slab, the dots fill each cell as its concentration does, and cross it net at the flux', () => {
  const r = slab(), J = (1e-9 * 0.9) / 1e-4;
  assert.ok(Math.abs(r.flux.X[10] / J - 1) < 1e-9);
  const sw = particles(r, { dots: 500, cells: 20, random: seeded(1) });
  const h = sw.cells[0].x1 - sw.cells[0].x0;
  const { mean, T: span, events } = run(sw, 'X', (0.2 * h * h) / 1e-9, 20000);
  assert.deepEqual(events, { made: 0, unmade: 0 }, 'nothing reacts: no dot made or unmade');
  // (the counts are correlated in time, a dot staying ~h²/2D, so 3% where Poisson would say 1%)
  const ex = sw.expected('X');
  mean.forEach((m, K) => assert.ok(Math.abs(m / ex[K] - 1) < 0.03, `cell ${K}: ${m} dots on average, expected ${ex[K]}`));
  // net crossings at the middle boundary: J T / w, give or take √(gross)
  const k = sw.cells.length >> 1, { up, down } = sw.crossed.X;
  within(up[k] - down[k], (J * span) / sw.weight.X, 'net crossings', Math.sqrt(up[k] + down[k]));
});

test('where a species decays, the dots are unmade at its rate, and they fill the profile it leaves', () => {
  const k = 1e-9 / (20e-6 * 20e-6); // a decay length of 20 µm in the 100 µm slab
  const r = slab({ decay: k, right: 'closed' });
  const sw = particles(r, { dots: 400, cells: 25, random: seeded(3) });
  const h = sw.cells[0].x1 - sw.cells[0].x0;
  const { mean, T: span, events } = run(sw, 'X', (0.2 * h * h) / 1e-9, 20000);
  const ex = sw.expected('X');
  mean.forEach((m, K) => { if (ex[K] > 5) assert.ok(Math.abs(m / ex[K] - 1) < 0.05, `cell ${K}: ${m} dots on average, expected ${ex[K]}`); });
  // all that enters is unmade: net entry from the bath is the decay, D c₀ tanh(L/λ)/λ
  const lam = 20e-6, J = (1e-9 * Math.tanh(1e-4 / lam)) / lam;
  assert.ok(Math.abs(r.terminals.left.supply.X / J - 1) < 0.01);
  const { up, down } = sw.crossed.X;
  within(up[0] - down[0], (J * span) / sw.weight.X, 'net dots in from the bath', Math.sqrt(up[0] + down[0]));
  // X → nothing far from equilibrium (its equilibrium c ~e⁻²⁰ of the bath's): every dot that enters is
  // unmade, and none is made (the backward rate, ~2e-9 of the forward one)
  within(events.unmade, (J * span) / sw.weight.X, 'dots unmade');
  assert.ok(events.made < 3, `${events.made} dots made`);
});

// (dots of 400 seeded swarms followed over a transient's frames: the mean in each cell, and the dots made and unmade on the way)
const followed = (from, frames, opts) => {
  const M = 400, hist = new Float64Array(opts.cells), events = { made: 0, unmade: 0 };
  let want;
  for (let j = 0; j < M; j++) {
    const sw = particles(from, { ...opts, random: seeded(7919 * (j + 1)) });
    let t = from.time;
    for (const r of frames) {
      sw.update(r).step(r.time - t);
      t = r.time;
      for (const ev of sw.events) if (ev.kind in events) events[ev.kind] += 1 / M;
    }
    for (const d of sw.dots) hist[d.cell] += 1 / M;
    want = sw.expected('X');
  }
  hist.forEach((n, K) => within(n, want[K], `${frames.length} frames, cell ${K}`, Math.sqrt(want[K] / M)));
  return events;
};
const framesOf = (dev, by, n) => { const from = dev.advance({ by: by * 1e-6 }), out = [from]; for (let k = 0; k < n; k++) { const r = dev.advance({ from: out.at(-1), by }); assert.ok(r.ok, r.reason); out.push(r); } return [from, out.slice(1)]; };

test('through a transient the dots are its concentration however long a frame is: a decay, X = 0, c = 1 + 99 e^(−t)', () => {
  const dev = compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { gel: { epsr: 0, species: { X: { D: 1e-10, mu0: 0 } } } },
    regions: [{ name: 'gel', material: 'gel', length: 1e-3, c0: { X: 100 } }], bulkReactions: [{ equation: 'X = 0', kf: { gel: 1 } }],
    contacts: { left: { phi: 'uncharged' }, right: { phi: 'uncharged' } } });
  for (const [by, n] of [[1, 1], [0.2, 5], [3, 1]]) {
    const [from, frames] = framesOf(dev, by, n);
    assert.ok(Math.abs(frames.at(-1).c.X[0] / (1 + 99 * Math.exp(-by * n)) - 1) < 2e-3);
    const { made, unmade } = followed(from, frames, { dots: 300, cells: 3 });
    // (each dot decays at 1/s, so ∫c dt decay; and 1 mol/(m³·s) is made)
    if (by < 2) assert.ok(made < 0.06 * 300 && Math.abs(unmade / (300 * (0.01 + 0.99 * (1 - Math.exp(-1)))) - 1) < 0.1, `${by} s a frame: ${made} made, ${unmade} unmade`);
  }
});

test('a light brightening through a frame makes its dots and unmakes none, however the step is rounded, split or the result given again', () => {
  // c goes from 1 to 6 mol/m³ in 0.1 s: 100 dots, and 500 made.
  const L = 1e-3, dev = compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { gel: { epsr: 0, species: { X: { D: 1e-10, mu0: 0 } } } }, regions: [{ name: 'gel', material: 'gel', length: L, c0: { X: 1 } }],
    contacts: { left: { phi: 'uncharged' }, right: { phi: 'uncharged' } }, light: { lamp: { material: 'gel', makes: 'X', rate: 100 } } });
  const a = dev.advance({ by: 0.2, light: { lamp: 0 } }), b = dev.advance({ from: a, by: 0.1, light: { lamp: { t: [0.2, 0.3], values: [0, 1] } } });
  assert.ok(b.time - a.time > 0.1, 'the clock\'s rounding');
  for (const steps of [[0.1], [b.time - a.time], [0.05, 0.05], [0, 0.1]]) for (const times of [1, 2]) {
    let n = 0, made = 0;
    for (let j = 1; j <= 100; j++) {
      const sw = particles(a, { weight: L / 100, cells: 3, random: seeded(7919 * j) });
      for (let k = 0; k < times; k++) sw.update(b);
      for (const dt of steps) for (const ev of sw.step(dt).events) { assert.equal(ev.kind, 'made'); made++; }
      n += sw.dots.length;
    }
    within(n / 100, 600, `${steps}, given ${times} times: dots`, Math.sqrt(6));
    within(made / 100, 500, 'made', Math.sqrt(5));
  }
  // a clock set back: the dots are the earlier state's
  const sw = particles(a, { weight: L / 100, cells: 3, random: seeded(5) });
  within(sw.update(b).step(0.1).update(a).dots.length, 100, 'back at the start');
});

test('through a transient of diffusion alone, the dots fill each cell as it does, and all but none are made or unmade', () => {
  const L = 1e-4, dev = compile({ ...gel(L), regions: [{ name: 'gel', material: 'gel', length: L, c0: { X: 0.1 } }] });
  for (const [by, n] of [[1, 1], [1, 4], [0.2, 5]]) { // (L²/D = 10 s)
    const [from, frames] = framesOf(dev, by, n), { made, unmade } = followed(from, frames, { weight: L / 400, cells: 10 });
    assert.ok(made + unmade < 4, `${n} frames of ${by} s: ${made} made, ${unmade} unmade`);
  }
});

test('across a membrane, the dots crossing each way are its one-way fluxes, in Ussing\'s ratio', () => {
  const OUT = { 'K+': 5, 'Cl-': 5 }, IN = { 'K+': 140, 'Cl-': 140 }, VT = RT / FARADAY;
  for (const V of [-0.05, 0.03]) {
    const r = solved({
      version: 2, T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })],
      regions: [{ name: 'out', material: 'water', length: 2e-6, c0: OUT }, { name: 'in', material: 'water', length: 2e-6, c0: IN }],
      interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.3 }, species: { 'K+': { type: 'permeability', P: 1e-5 }, 'Cl-': 'blocked' } } },
      contacts: { left: bath(OUT, { reference: 'phi', V: 0 }), right: bath(IN, { reference: 'phi', V }) },
      grid: { hmin: 20e-9, hmax: 100e-9 },
    });
    // the face's one-way fluxes, in Ussing's ratio J_in/J_out = c_out/(c_in e^{FV_m/RT}) at its planes
    const f = r.interfaces['out|in'], [inward, outward] = f.oneWay['K+'];
    const cOut = f.diffuse.left.plane['K+'], cIn = f.diffuse.right.plane['K+'];
    assert.ok(Math.abs(inward / outward / (cOut / (cIn * Math.exp(f.V / VT))) - 1) < 1e-9, `V ${V}: Ussing's ratio`);
    assert.ok(Math.abs((inward - outward) / f.flux['K+'] - 1) < 1e-9);
    // the dots crossing each way: the one-way flux × T / w, give or take its square root
    const sw = particles(r, { species: ['K+'], dots: 300, cells: 10, random: seeded(7) });
    const h = sw.cells[0].x1 - sw.cells[0].x0;
    const { T: span } = run(sw, 'K+', (0.3 * h * h) / 1.96e-9, 100000);
    const k = sw.cells.findIndex((cl) => cl.region === 1), w = sw.weight['K+'];
    within(sw.crossed['K+'].up[k], (inward * span) / w, `V ${V}: dots across inward`);
    within(sw.crossed['K+'].down[k], (outward * span) / w, `V ${V}: dots across outward`);
  }
});

test('across a Hodgkin–Huxley membrane, dots cross each way at the conductances\' one-way fluxes: their currents net, Ussing\'s ratio', () => {
  // (a linear conductance is a law of the net alone; drawn as a channel its ions cross independently, the
  // one-way fluxes are J⁺ = k·a/(1 − e^{−a}) and J⁻ = k·a/(e^a − 1), k = G·RT/F², a = F(E − V_m)/RT.
  // V_m, the concentrations and the gates are the result's; the rest is worked out here)
  const Thh = 279.45, VT = (GAS_CONSTANT * Thh) / FARADAY, hh = hodgkinHuxley({ T: Thh });
  const OUT = { 'Na+': 440, 'K+': 20, 'Cl-': 460 }, IN = { 'Na+': 50, 'K+': 400, 'Cl-': 450 };
  const dev = compile({
    T: Thh, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T: Thh })],
    regions: [{ name: 'out', material: 'water', length: 1e-6, c0: OUT }, { name: 'in', material: 'water', length: 1e-6, c0: IN }],
    interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 85 }, gates: hh.gates, gating: { ...hh.gating, inside: 'in' }, species: { 'Na+': hh.species['Na+'], 'K+': hh.species['K+'], 'Cl-': 'blocked' } } },
    contacts: { left: bath(OUT, { reference: 'phi', V: 0 }), right: bath(IN, { reference: 'phi', V: -0.065 }) },
    grid: { hmin: 50e-9, hmax: 200e-9 },
  });
  let judged = 0;
  for (const V of [-0.065, 0.02]) {
    const r = dev.solve({ V: { right: V } }), f = r.interfaces['out|in'], L = r.region.lastIndexOf(0), Vm = r.phi[L + 1] - r.phi[L];
    const open = { 'K+': f.gates.n ** 4, 'Na+': f.gates.m ** 3 * f.gates.h };
    for (const nm of ['K+', 'Na+']) {
      const E = VT * Math.log(r.c[nm][L] / r.c[nm][L + 1]), a = (E - Vm) / VT, k = (hh.species[nm].G * open[nm] * VT) / FARADAY;
      const inward = (k * a) / -Math.expm1(-a), outward = (k * a) / Math.expm1(a);
      assert.ok(Math.abs((inward - outward) / f.flux[nm] - 1) < 1e-6, `${nm} at ${V} V: the two less each other are the current`);
      // from sea to sea, as events, and between cells of dots, by the count at the boundary
      for (const cap of [0, Infinity]) {
        const weight = Math.max(inward, outward) * 1e-3, sw = particles(r, { species: [nm], ...(cap ? { dots: 300 } : { weight, cap }), cells: 10, random: seeded(29) });
        const at = sw.cells.findIndex((cl) => cl.region === 1), w = sw.weight[nm], steps = 50, dt = (4000 * w) / Math.max(inward, outward) / steps;
        const ev = { 1: 0, '-1': 0 };
        for (let i = 0; i < steps; i++) for (const e of sw.step(dt).events) if (e.kind === 'cross') ev[e.dir]++;
        if (cap === 0) assert.deepEqual([ev[1], ev[-1]], [sw.crossed[nm].up[at], sw.crossed[nm].down[at]], 'each crossing between seas is an event');
        within(sw.crossed[nm].up[at], (inward * steps * dt) / w, `${nm} at ${V} V, cap ${cap}: dots across inward`);
        within(sw.crossed[nm].down[at], (outward * steps * dt) / w, `${nm} at ${V} V, cap ${cap}: dots across outward`);
        judged++;
      }
    }
  }
  assert.equal(judged, 8);
});

test('at a contact, dots enter and leave at its link\'s one-way rates: a velocity\'s v·c_eq and v·c, an exchange\'s and a conductance\'s', () => {
  // X through the slab from a surface velocity to an exchange: v(1 − c₀) = D(c₀ − c₁)/L = k·ln(c₁/0.1)
  const D = 1e-9, L = 1e-4, v = 2e-5, k = 5e-6;
  const def = gel(L);
  def.contacts = { left: { phi: 'uncharged', species: { X: { type: 'velocity', v, mu: 0 } } }, right: { phi: 'uncharged', species: { X: { type: 'exchange', k, mu: RT * Math.log(0.1) } } } };
  const r = solved(def);
  let lo = 0.1, hi = 1; // c₀, by bisection on the exchange's balance
  for (let i = 0; i < 100; i++) {
    const c0 = (lo + hi) / 2, J = v * (1 - c0), c1 = c0 - (J * L) / D;
    if (c1 > 0 && k * Math.log(c1 / 0.1) > J) hi = c0;
    else lo = c0;
  }
  const c0 = hi, J = v * (1 - c0), a = J / k;
  const sw = particles(r, { dots: 500, cells: 20, random: seeded(31) }), n = sw.cells.length;
  const { T: span } = run(sw, 'X', 0.05, 8000), { up, down } = sw.crossed.X, dots = (flux) => (flux * span) / sw.weight.X;
  within(up[0], dots(v * 1), 'in at the velocity, v·c_eq');
  within(down[0], dots(v * c0), 'out at the velocity, v·c', 1.5 * Math.sqrt(dots(v * c0))); // (the end cell's count, correlated over its hop time)
  within(up[n], dots(J / -Math.expm1(-a)), 'out at the exchange', 1.5 * Math.sqrt(dots(J / -Math.expm1(-a))));
  within(down[n], dots(J / Math.expm1(a)), 'in at the exchange');
  // NaCl held by Cl⁻, its Na⁺ passed by a conductance on the right at rest: both ways at G·RT/F²
  const salt = { 'Na+': 10, 'Cl-': 10 }, G = 50, lib = aqueous(['Na+', 'Cl-'], { epsr: 0 }), mu = lib.materials.water.species;
  const level = (nm, z) => (mu[nm].mu0 + RT * Math.log(10 / 1000)) / (z * FARADAY);
  const rest = solved({
    T, library: [lib], regions: [{ name: 'w', material: 'water', length: 10e-6, c0: salt }], grid: { hmax: 1e-6 },
    contacts: { left: bath(salt, { reference: 'Cl-', V: 0 }), right: { I: 0, terminal: 'Na+', phi: 'uncharged', species: { 'Na+': { type: 'conductance', G }, 'Cl-': 'blocked' } } },
  });
  assert.ok(Math.abs(rest.terminals.right.V - (level('Na+', 1) - level('Cl-', -1))) < 1e-9, 'at rest');
  const sr = particles(rest, { species: ['Na+'], dots: 300, cells: 10, random: seeded(37) }), m = sr.cells.length;
  const { T: t } = run(sr, 'Na+', 2e-3, 4000), each = (((G * RT) / FARADAY ** 2) * t) / sr.weight['Na+'];
  within(sr.crossed['Na+'].up[m], each, 'Na⁺ out at the conductance', 1.5 * Math.sqrt(each));
  within(sr.crossed['Na+'].down[m], each, 'Na⁺ in at the conductance');
});

test('in equilibrium, a port\'s exchange link makes and unmakes dots through its window, each at its rate', () => {
  const k = 50, r = solved({
    T, species: [{ name: 'X', z: 0, cRef: 1 }],
    materials: { gel: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
    regions: [{ name: 'gel', material: 'gel', length: 1e-4 }], contacts: { left: { phi: 'uncharged' }, right: { phi: 'uncharged' } },
    ports: { side: { region: 'gel', window: [0, 1e-4], species: { X: { type: 'exchange', k, mu: 0 } } } },
  });
  const sw = particles(r, { dots: 300, cells: 10, random: seeded(41) }), { T: t, events } = run(sw, 'X', 1e-3, 4000), want = (k * 1e-4 * t) / sw.weight.X;
  within(events.made, want, 'made');
  within(events.unmade, want, 'unmade');
});

test('in equilibrium, a bulk reaction still makes and unmakes dots, each at its one-way rate', () => {
  // X = nothing in a closed gel, at equilibrium (c = c_ref = 1 mol/m³): forward and backward rates
  // both k·c, which the dots show as made and unmade
  const k = 50, r = solved({
    version: 2, T, species: [{ name: 'X', z: 0, cRef: 1 }],
    materials: { gel: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
    regions: [{ name: 'gel', material: 'gel', length: 1e-4, c0: { X: 1 } }],
    bulkReactions: [{ equation: 'X = 0', kf: { gel: k } }],
    contacts: { left: { phi: 'uncharged' }, right: { phi: 'uncharged' } },
  });
  assert.ok(r.bulkReactions[0].rate.every((v) => Math.abs(v) < 1e-9), 'at rest');
  const sw = particles(r, { dots: 300, cells: 10, random: seeded(11) });
  const dt = 1e-3, steps = 4000;
  let made = 0, unmade = 0;
  for (let i = 0; i < steps; i++) {
    sw.step(dt);
    for (const ev of sw.events) { if (ev.kind === 'made') made++; if (ev.kind === 'unmade') unmade++; }
  }
  const want = k * (1e-4 / sw.weight.X) * dt * steps; // each about k × (dots) × T
  within(made, want, 'made');
  within(unmade, want, 'unmade');
});

test('in equilibrium, an electrode\'s reaction makes and unmakes its dots beside the face at its exchange rate, and a port\'s through its window', () => {
  // a silver face at rest (both metals at 0 V): Ag⁺ + e⁻ = Ag both ways at i₀ = k0·(c_plane/c_ref)^{1−α},
  // the plane's Ag⁺ beyond the diffuse layer (its draw across the layer ~1e-5 of it at this k0)
  const alpha = 0.3, k0 = 1e-2, face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0, alpha }] };
  const r = solved({
    version: 2, T, library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')],
    regions: [{ name: 'a', material: 'Ag', length: 1e-6 }, { name: 'w', material: 'water', length: 20e-6, c0: { 'Ag+': 10, 'NO3-': 10 } }, { name: 'b', material: 'Ag', length: 1e-6 }],
    interfaces: { 'a|w': face, 'w|b': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) }, grid: { hmin: 0.2e-6, hmax: 1e-6 },
  });
  const i0 = k0 * Math.pow(r.interfaces['a|w'].diffuse.right.plane['Ag+'] / 1000, 1 - alpha);
  const sw = particles(r, { species: ['Ag+'], dots: 400, cells: 20, random: seeded(13) });
  const first = sw.cells.find((cl) => cl.region === 1), dt = 2e-4, steps = 5000;
  let made = 0, unmade = 0;
  for (let i = 0; i < steps; i++) {
    sw.step(dt);
    for (const ev of sw.events) {
      if (!(ev.x >= first.x0 && ev.x <= first.x1)) continue;
      if (ev.kind === 'made') made++;
      if (ev.kind === 'unmade') unmade++;
    }
  }
  const want = (i0 * dt * steps) / sw.weight['Ag+'];
  within(made, want, 'Ag⁺ made beside the left face');
  within(unmade, want, 'Ag⁺ unmade beside the left face');
  // an iron electrode spread through 10 µm of FeCl₂ (a port), floating: Fe²⁺ + 2e⁻ = Fe both ways at
  // i₀ = k0·(c/c_ref)^{1−α} per m² of electrode, area·L of it per m² of cross-section
  const port = solved({
    version: 2, T, library: [aqueous(['Fe2+', 'Cl-'], { epsr: 0 }), { species: [{ name: 'e-', z: -1 }] }],
    regions: [{ name: 'film', material: 'water', length: 10e-6, c0: { 'Fe2+': 10, 'Cl-': 20 } }],
    ports: { iron: { region: 'film', window: [0, 10e-6], I: 0, terminal: 'e-', area: 1e3, reactions: [{ equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 1, alpha: 0.5 }] } },
    contacts: { right: bath({ 'Fe2+': 10, 'Cl-': 20 }, { reference: 'Cl-', V: 0 }) },
    grid: { hmin: 1e-6, hmax: 1e-6 },
  });
  const sp = particles(port, { species: ['Fe2+'], dots: 300, cells: 10, random: seeded(17) });
  let pm = 0, pu = 0;
  const pdt = 1e-3, psteps = 2000;
  for (let i = 0; i < psteps; i++) {
    sp.step(pdt);
    for (const ev of sp.events) { if (ev.kind === 'made') pm++; if (ev.kind === 'unmade') pu++; }
  }
  const pWant = (1 * Math.sqrt(10 / 1000) * 1e3 * 10e-6 * pdt * psteps) / sp.weight['Fe2+'];
  within(pm, pWant, 'Fe²⁺ made in the port\'s window');
  within(pu, pWant, 'Fe²⁺ unmade in the port\'s window');
});

test('a step far longer than the hop time is still a sample, density and net crossings, and costs little', () => {
  const r = slab(), J = (1e-9 * 0.9) / 1e-4;
  const sw = particles(r, { dots: 500, cells: 20, random: seeded(5) });
  const h = sw.cells[0].x1 - sw.cells[0].x0;
  const t0 = performance.now();
  const { mean, T: span } = run(sw, 'X', (500 * h * h) / 1e-9, 2000); // ~1000 hops a step
  assert.ok((performance.now() - t0) / 2200 < 2, 'a step costs under 2 ms');
  const ex = sw.expected('X');
  mean.forEach((m, K) => assert.ok(Math.abs(m / ex[K] - 1) < 0.05, `cell ${K}: ${m} dots on average, expected ${ex[K]}`));
  const k = sw.cells.length >> 1, { up, down } = sw.crossed.X;
  within(up[k] - down[k], (J * span) / sw.weight.X, 'net crossings', Math.sqrt(up[k] + down[k]));
});

test('a result on another grid redraws the lattice; nonsense, 1.x\'s solution and a copy are refused, naming the fix', () => {
  const a = slab(), sw = particles(a, { dots: 300, random: seeded(9) });
  const b = solved(gel(2e-4, { right: 'closed' }));
  sw.update(b);
  assert.ok(Math.abs(sw.cells.at(-1).x1 - 2e-4) < 1e-12, 'the lattice spans the new device');
  const want = sw.expected('X').reduce((s, v) => s + v, 0);
  within(sw.dots.length, want, 'dots after the redraw');
  const [t, n] = [sw.time, sw.dots.length];
  sw.step(NaN).step(-1); // (a first frame; a clock stepped back) nothing moves
  assert.ok(sw.time === t && sw.dots.length === n);
  const kitError = (f, re) => assert.throws(f, (e) => e instanceof KitError && re.test(e.message), `expected ${re}`);
  kitError(() => sw.step(Infinity), /step\(dt\) takes a finite time/);
  kitError(() => sw.update(null), /update takes a result/);
  kitError(() => sw.update(b, { resampled: true }), /"resampled" is not an option/);
  kitError(() => particles(a, { dots: 0 }), /dots must be/);
  kitError(() => particles(a, { weight: -1 }), /weight of X/);
  kitError(() => particles(a, { weight: 1e-15 }), /would draw/);
  kitError(() => particles(a, { species: ['Y'] }), /no species "Y" in the result \(the device's: X\)/);
  kitError(() => particles(a, { dot: 5 }), /"dot" is not an option/);
  kitError(() => sw.expected('Y'), /no species "Y"/);
  kitError(() => particles({ ...a }), /a copy .* no longer knows its device/);
  kitError(() => particles(compile(gel()), {}), /particles takes a result in 2\.0/);
});

test('about as many cells as asked, and seas by density, so a wider cell among the rest is no sea', () => {
  // nodes 1 µm apart: cells 1.25 µm wide are drawn one node each, not two (the nearer width)
  const a = slab();
  for (const cells of [80, 120]) {
    const n = particles(a, { cells, dots: 300 }).cells.length;
    assert.ok(n > cells / 1.3 && n < cells * 1.3, `${n} cells for ${cells} asked`);
  }
  // a uniform concentration is one density everywhere: no seas at a cap just above it, though each
  // cell (one node, 1 µm, where 0.75 µm was asked) holds more than cap dots
  const flat = solved({ ...gel(1e-4, { right: 'closed' }), regions: [{ name: 'gel', material: 'gel', length: 1e-4, c0: { X: 1 } }] });
  const weight = 1e-8, perTarget = (1 * (1e-4 / 133)) / weight; // dots in a cell of the asked width
  const sw = particles(flat, { cells: 133, weight, cap: 1.2 * perTarget });
  assert.ok(sw.cells.length < 110, 'cells a node wide, wider than asked');
  assert.equal(Array.from(sw.sea.X).reduce((s, v) => s + v), 0, 'no seas');
  assert.ok(Math.abs(sw.dots.length / (1e-4 / weight) - 1) < 0.05, 'all of it in dots');
});

test('a result off a plane is refused (its fluxes are totals through a cross-section, the amounts per area)', () => {
  const sphere = solved({ ...gel(1e-4, { right: 'closed' }), regions: [{ name: 'gel', material: 'gel', length: 1e-4, c0: { X: 1 } }], geometry: { type: 'spherical', r0: 1e-6 } });
  assert.throws(() => particles(sphere), (e) => e instanceof KitError && /a planar device's result, not a spherical one/.test(e.message));
});

test('a metal between two solutions: no dot crosses it inside the lattice, and the cell past it fills', () => {
  // (1.x left the metal out of the lattice once, and the cells either side became neighbours: the
  // right side's dots drained into the left, its first cell 0.1 dots against 33.5 expected; Fable's
  // review. 1.x's device was a metal between two semiconductors sharing its carrier; in 2.0 nothing
  // crosses a metal's face but by a reaction, so here it is a bipolar silver electrode.)
  const face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0: 1e-4 }] };
  const salt = { 'Ag+': 10, 'NO3-': 10 };
  const r = solved({
    version: 2, T, library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')],
    regions: [{ name: 'a', material: 'Ag', length: 1e-6 }, { name: 'w1', material: 'water', length: 10e-6, c0: salt }, { name: 'm', material: 'Ag', length: 2e-6 }, { name: 'w2', material: 'water', length: 10e-6, c0: salt }, { name: 'b', material: 'Ag', length: 1e-6 }],
    interfaces: { 'a|w1': face, 'w1|m': face, 'm|w2': face, 'w2|b': face },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.1 }) }, grid: { hmin: 0.1e-6, hmax: 0.5e-6 },
  });
  const sw = particles(r, { species: ['Ag+'], dots: 400, cells: 30, random: seeded(7) });
  const metalCell = sw.cells.findIndex((c) => c.region === 2), first = metalCell + 1;
  assert.ok(metalCell > 0 && sw.cells[first].region === 3);
  const h = sw.cells[first].x1 - sw.cells[first].x0, dt = (0.05 * h * h) / 1.648e-9, steps = 4000;
  let through = 0, mean = 0;
  for (let k = 0; k < steps; k++) {
    const before = new Map(sw.dots.map((d) => [d, d.cell]));
    sw.step(dt);
    for (const d of sw.dots) {
      const b = before.get(d);
      if (b !== undefined && (b < metalCell) !== (d.cell < metalCell)) through++;
      if (d.cell === first) mean += 1 / steps;
    }
  }
  assert.equal(through, 0);
  const want = sw.expected('Ag+')[first];
  assert.ok(Math.abs(mean / want - 1) < 0.1, `the first cell past the metal: ${mean} dots against ${want}`);
});

test('a dot in a flat potential diffuses at its material\'s D: the mean-square hop distance 2Dt, a graded D read at its node', () => {
  // X at 1 mol/m³ in two closed slabs of gel, D 1e-9 and 4e-9, the second graded to 4e-9 from the
  // material's 1e-9: each dot hops between cells of width h at D/h² each way, so over t its cell moves
  // a mean-square (ΔK·h)² = 2Dt (a continuous-time walk; t short of the slab's ends)
  for (const [graded, D] of [[false, 1e-9], [true, 4e-9]]) {
    const r = solved({
      version: 2, T, species: [{ name: 'X', z: 0, cRef: 1 }],
      materials: { gel: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
      regions: [{ name: 'gel', material: 'gel', length: 1e-4, c0: { X: 1 }, ...(graded && { grade: { species: { X: { D: { x: [0, 1e-4], values: [D, D] } } } } }) }],
      contacts: { left: { phi: 'uncharged' }, right: { phi: 'uncharged' } }, grid: { hmax: 1e-6 },
    });
    const sw = particles(r, { dots: 4000, cells: 50, random: seeded(graded ? 19 : 23) }), h = 1e-4 / sw.cells.length;
    const t = (40 * h * h) / D, start = new Map(sw.dots.filter((d) => d.cell >= 15 && d.cell < 35).map((d) => [d, d.cell]));
    for (let i = 0; i < 40; i++) sw.step(t / 40);
    let msd = 0, n = 0;
    for (const d of sw.dots) if (start.has(d)) { msd += ((d.cell - start.get(d)) * h) ** 2; n++; }
    msd /= n;
    // (its sampling error: (ΔK)² has variance 2(2Dt/h²)² + 2Dt/h² for a walk this long, over n dots)
    const want = 2 * D * t, sd = (h * h * Math.sqrt(2 * (want / (h * h)) ** 2 + want / (h * h))) / Math.sqrt(n);
    within(msd, want, `${graded ? 'graded' : "the material's"} D ${D}: mean-square displacement`, sd);
  }
});

// A battery host: lithium put in at one end and taken out at the other, through two electrolytes held 60 mV apart.
test('in a battery host, the dots fill its lithium\'s profile, cross it at its flux, and come and go at each end at the reaction\'s rates', () => {
  const L = 2e-6, cMax = 3e4, skin = L / 40, port = (window, V) => ({ region: 'host', window, terminal: 'Li+', area: 1 / skin, V, reactions: [{ equation: 'Li+ + e- = Li', k0: 1e-2 }] });
  const def = { T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'Li', z: 0 }, { name: 'e-', z: -1 }], materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-14, mu0: 0, cMax, g: -1 } } } },
    regions: [{ name: 'host', material: 'host', length: L, c0: { Li: 0.5 * cMax } }], contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: 0 } }, ports: { one: port([0, skin], 0.03), other: port([L - skin, L], -0.03) }, grid: { hmin: L / 80, hmax: L / 80 } };
  const r = solved(def), mid = r.x.length >> 1, J = r.flux.Li[mid];
  assert.ok(r.c.Li[0] > 1.5 * r.c.Li.at(-1) && J > 0, `${r.c.Li[0]}, ${r.c.Li.at(-1)}, ${J}`);
  const sw = particles(r, { species: ['Li'], dots: 400, cells: 10, random: seeded(11) }), h = L / 10, { mean, T: time, events } = run(sw, 'Li', (h * h) / 4e-14, 4000);
  sw.expected('Li').forEach((n, k) => assert.ok(Math.abs(mean[k] / n - 1) < 0.06, `cell ${k}: ${mean[k]} dots, expected ${n}`));
  const n = (J * time) / sw.weight.Li, { up, down } = sw.crossed.Li;
  for (const k of [2, 5, 8]) within(up[k] - down[k], n, `net across boundary ${k}`, Math.sqrt(up[k] + down[k]));
  assert.ok(events.made >= n && events.unmade >= n, JSON.stringify([events, n]));
  // (and how fast they jitter: a host's one-way rate across a boundary is D·c_max·√(θ(1 − θ)·θ′(1 − θ′))/h at rest, the geometric mean of the two counted)
  const k = 5, th = [4, 5].map((q) => sw.expected('Li')[q] * sw.weight.Li / h / cMax), oneWay = (1e-14 * cMax * Math.sqrt(th[0] * (1 - th[0]) * th[1] * (1 - th[1]))) / h;
  assert.ok(Math.abs(Math.sqrt(up[k] * down[k]) / ((oneWay * time) / sw.weight.Li) - 1) < 0.1, `${Math.sqrt(up[k] * down[k])} one way, ${(oneWay * time) / sw.weight.Li}`);
});
