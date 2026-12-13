// Two ways a page's first step in time was refused over nothing: a jump whose projection had converged to the rounding
// of its rows (advance.js newtonFloor), and a cold run whose rest, unneeded, was nowhere (seedVoltages).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { hodgkinHuxley, pulse, shift, metal, ohmic, half } from '../src/kit.js';

test('a kick to an axon cut into regions takes as to the same axon whole: the jump, and a spike past the cuts', () => {
  // Hodgkin and Huxley's fibre on 1 mm cells, its membrane three ports. Cut where they meet, the axoplasm's φ at a face
  // rounds at 2e-9 RT, over what a jump's Newton asked for, and the kick was refused at some lengths of the middle piece
  const T = 291.65, VT = (GAS_CONSTANT * T) / FARADAY, a = 238e-6, L = 0.06, at = 0.024;
  const inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 }, outside = { 'Na+': 50 * Math.exp(0.05 / VT), 'K+': 400 * Math.exp(-0.077 / VT), 'Cl-': 52.5 * Math.exp(0.054387 / VT) };
  const D = 1 / 0.354 / (FARADAY / VT) / 502.5, hh = hodgkinHuxley({ T }), area = 2 / a;
  const axon = (middle, cut) => {
    const pieces = [['before', 0, at], ['middle', at, at + middle], ['after', at + middle, L]];
    const ports = Object.fromEntries(pieces.map(([name, lo, hi], k) => [`m${k}`, { region: cut ? name : 'axon', ...(!cut && { window: [lo, hi] }), V: 0, area, capacitance: { C: 0.01, zeroCharge: 0 }, bath: { c: outside, reference: 'phi' }, gates: hh.gates, species: Object.fromEntries(Object.entries(hh.species).map(([ion, link]) => [ion, { ...link, G: link.G * area }])) }]));
    return compile({
      T, species: [['Na+', 1], ['K+', 1], ['Cl-', -1], ['A-', -1]].map(([name, z]) => ({ name, z, cRef: 1000 })),
      materials: { axoplasm: { epsr: 0, species: Object.fromEntries(Object.keys(inside).map((n) => [n, { D: n === 'A-' ? 1e-12 : D, mu0: 0 }])) } },
      regions: cut ? pieces.map(([name, lo, hi]) => ({ name, material: 'axoplasm', length: hi - lo, c0: inside })) : [{ name: 'axon', material: 'axoplasm', length: L, c0: inside }],
      ports: { ...ports, stim: { region: cut ? 'before' : 'axon', window: [0, 1e-3], terminal: 'K+', species: { 'K+': { type: 'conductance', G: 1e6 } }, I: 0 } },
      grid: { hmin: 1e-3, hmax: 1e-3 },
    });
  };
  const kicked = (dev, rise) => {
    const rest = dev.advance({ to: 0.03, promise: false });
    assert.equal(rest.ok, true, rest.detail);
    const r = dev.advance({ from: rest, by: 5e-3, I: { stim: shift(pulse({ start: 0, width: 0.2e-3, amplitude: 30, ...(rise && { rise }) }), rest) }, promise: false, record: { every: 2e-5, probes: [{ x: at, quantity: 'phi' }, { x: 0.05, quantity: 'phi' }] } });
    assert.equal(r.ok, true, r.detail);
    return r.trace;
  };
  // (when φ last rises through 0 on its way up)
  const arrives = ({ t, probes }, j) => { const v = probes[j], k = v.findIndex((x, i) => i > 0 && x > 0); assert.ok(k > 0, `no spike at probe ${j}`); return t[k - 1] + ((t[k] - t[k - 1]) * -v[k - 1]) / (v[k] - v[k - 1]); };
  for (const middle of [0.002, 0.003]) {
    const cut = kicked(axon(middle, true)), soft = kicked(axon(middle, true), 1e-6), whole = kicked(axon(middle, false));
    assert.ok(Math.abs(arrives(cut, 1) - arrives(soft, 1)) < 1e-5, `${middle}: ${arrives(cut, 1)} s, and ${arrives(soft, 1)} s with the kick's edges 1 µs long`);
    // (the cells differ where the cuts are: to a hundredth of the way's time)
    const way = (r) => arrives(r, 1) - arrives(r, 0);
    assert.ok(Math.abs(way(cut) / way(whole) - 1) < 0.02, `${middle}: ${way(cut)} s from 24 to 50 mm cut, ${way(whole)} s whole`);
  }
});

test('a cold run at no current starts where its rest can\'t be found: fuel eaten to the last molecule has no level, and the run never asks for it', () => {
  // a fuel an enzyme burns away for good, two ferricyanides each, above an electrode left open. Its c0 has a voltage, ferri/ferrocyanide's:
  // Nernst's while the fuel goes, and the fuel goes as e^{−kt}
  const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, c0 = { Fuel: 1, Ferri: 150, Ferro: 0.01, 'K+': 550.04, 'Cl-': 100 }, k = 0.5;
  const ASH = 2e6, run = (fuel) => { // (burnt, at 2 MJ/mol: e^{−800} of it is left at rest)
    const z = { Fuel: 0, Ferri: -3, Ferro: -4, 'K+': 1, 'Cl-': -1 };
    const dev = compile({
      T, library: [metal('Pt')], species: Object.entries(z).map(([name, q]) => ({ name, z: q, cRef: 1000 })),
      materials: { water: { epsr: 0, species: Object.fromEntries(Object.keys(z).map((n) => [n, { D: 7e-10, mu0: n === 'Ferro' ? -0.36 * FARADAY : 0 }])) } },
      regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'strip', material: 'water', length: 1e-4, c0: { ...c0, Fuel: fuel } }],
      interfaces: { 'Pt|strip': { phi: 'uncharged', reactions: [{ ...half('Ferri + e- = Ferro'), k0: 0.1 }] } },
      contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: ohmic({ carriers: ['K+'], V: 0 }) },
      bulkReactions: [{ equation: 'Fuel = Ash', fixed: { Ash: -ASH }, kf: { water: k } }],
      grid: { hmin: 1e-6, hmax: 5e-6 },
    });
    const r = dev.advance({ by: 2, I: { left: 0 }, rtol: 1e-6 });
    assert.equal(r.ok, true, r.detail);
    return r;
  };
  const r = run(1), K = r.c['K+'].at(-1);
  assert.ok(Math.abs(r.c.Fuel.at(-1) / Math.exp(-2 * k) - 1) < 1e-5, `${r.c.Fuel.at(-1)} of the fuel left after 2 s`);
  const nernst = 0.36 + VT * Math.log((c0.Ferri / c0.Ferro) * (1000 / K));
  assert.ok(Math.abs(r.terminals.left.V - nernst) < 1e-6, `${r.terminals.left.V} V, Nernst ${nernst}`);
});
