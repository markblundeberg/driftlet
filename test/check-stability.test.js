// check(r)'s stability item, and the count that decides it on a strictly neutral device: the squid axon's membrane
// (Hodgkin and Huxley's gates between two ε = 0 baths' solutions), which rests, then fires on its own past a Hopf
// point. Judged by routes that share nothing with the modes: what the device does in time, and where branch() finds
// the Hopf point.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { aqueous, bath, check, hodgkinHuxley } from '../src/kit.js';
import { electrode } from './bistable-fixtures.js';

const T = 279.45, out = { 'Na+': 440, 'K+': 20, 'Cl-': 450, 'A-': 10 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52, 'A-': 398 };
const hh = hodgkinHuxley({ T }), water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
water.species.push({ name: 'A-', z: -1, cRef: 1000 });
water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
const axon = compile({
  T, library: [water],
  regions: [{ name: 'out', material: 'water', length: 1e-6, c0: out }, { name: 'in', material: 'water', length: 1e-6, c0: inside }],
  interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.4 }, gates: hh.gates, gating: { ...hh.gating, inside: 'in' }, species: { ...hh.species, 'A-': 'blocked' } } },
  contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', V: -0.065 }) },
  grid: { hmin: 20e-9, hmax: 0.2e-6 },
});
const item = (report, name = 'stability') => report.items.find((i) => i.name === name);
const swing = (from, I, by) => {
  const r = axon.advance({ from, by, I: { right: I }, promise: false, record: { every: 2e-4 } }), V = Array.from(r.trace.terminals.right.V), late = V.slice(Math.floor(0.6 * V.length));
  assert.ok(r.ok, r.reason);
  return late.reduce((m, v) => Math.max(m, v), -Infinity) - late.reduce((m, v) => Math.min(m, v), Infinity);
};

test('a steady state the axon would leave fails check(), and it does leave it: driven at 0.2 A/m² it fires; at rest nothing grows, and the contour counts none', () => {
  const rest = axon.solve({ I: { right: 0 } }), held = axon.solve({ I: { right: 0.2 } });
  assert.ok(rest.ok && held.ok);
  const bad = check(held, { refine: false, stability: true }), good = check(rest, { refine: false, stability: true });
  assert.equal(bad.ok, false);
  assert.deepEqual(bad.items.filter((i) => i.ok === false).map((i) => i.name), ['stability'], 'every other item is right');
  assert.match(item(bad).summary, /^the device would leave this state within about 3\.5 ms: with its terminals held as they are, a small disturbance grows 2\.7 times in that time, swinging at 87 Hz\. It is a steady state, but not one a real device stays in/);
  assert.ok(swing(rest, 0.2, 60e-3) > 0.05, 'it fires');
  // (undecided is a prompt to look, and fails nothing)
  assert.equal(good.ok, true);
  assert.equal(item(good).ok, null);
  assert.match(item(good).summary, /contour: true/);
  assert.ok(swing(rest, 1e-4, 60e-3) < 1e-3, 'nudged, it settles');
  const counted = axon.stability({ from: rest, contour: true });
  assert.equal(counted.verdict, 'stable', counted.detail);
  assert.equal(counted.diagnostics.contour.unstable, 0);
  // (refine: false is the check cheap enough for every move: no stability unless asked)
  assert.equal(item(check(rest, { refine: false })), undefined);
  assert.equal(item(check(held, { stability: false })), undefined);
  assert.throws(() => check(rest, { stability: 'yes' }), /stability are true or false/);
});

test('the contour counts no growing mode below the Hopf point branch() finds and a pair above it; its event has the current beside the voltage', () => {
  const b = axon.branch({ from: axon.solve({ I: { right: 0 } }), terminal: 'right', to: 0.06 }), hopf = b.events.find((e) => e.kind === 'hopf');
  assert.ok(b.ok && hopf.located, b.reason);
  // (integrated apart as four ordinary equations in Hodgkin and Huxley's variables, the 13 Dec 2026 review's: 0.03772 A/m² at −59.981 mV)
  assert.ok(Math.abs(hopf.I / 0.03772 - 1) < 2e-3 && Math.abs(hopf.V + 0.059981) < 1e-5, `${hopf.I} A/m², ${hopf.V} V`);
  assert.equal(hopf.I, hopf.point.terminals.right.current);
  assert.equal(b.events.at(-1).I, b.points.at(-1).terminals.right.current);
  for (const [times, count] of [[0.8, 0], [1.2, 2]]) {
    const s = axon.stability({ from: axon.solve({ I: { right: times * hopf.I } }), contour: true });
    assert.equal(s.diagnostics.contour.unstable, count, s.diagnostics.contour.reason);
    assert.equal(s.verdict, count ? 'unstable' : 'stable');
  }
});

test('a point on the middle leg of a folded curve, checked on purpose: it fails as one a device wouldn\'t stay in, and the words say what it is', () => {
  const dev = electrode(), start = dev.solve({ V: { left: 0.3 }, R: { left: 0.05 } });
  assert.ok(start.ok, start.reason);
  const b = dev.branch({ from: start, terminal: 'left', to: -1.6 }), k = b.points.findIndex((p) => p.growing === 1);
  assert.ok(b.ok && k >= 0, b.reason);
  const r = dev.solve({ from: b.points[k].state }), report = check(r, { refine: false, stability: true });
  assert.equal(item(report).ok, false, item(report).summary);
  assert.match(item(report).summary, /the middle leg of a folded curve is made of these/);
});

test('the contour counts a strictly neutral junction between two baths, where the dissipation certificate says the same', () => {
  const left = { 'Na+': 100, 'Cl-': 100 }, right = { 'Na+': 10, 'Cl-': 10 };
  const dev = compile({
    T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'a', material: 'water', length: 1e-5, c0: left }, { name: 'b', material: 'water', length: 1e-5, c0: right }],
    contacts: { left: bath(left, { reference: 'phi', V: 0 }), right: bath(right, { reference: 'phi', V: 0.05 }) }, grid: { hmin: 1e-6, hmax: 2e-6 },
  });
  const from = dev.solve(), plain = dev.stability({ from }), s = dev.stability({ from, contour: true });
  assert.equal(plain.verdict, 'stable', plain.detail);
  assert.equal(s.diagnostics.contour.unstable, 0, s.diagnostics.contour.reason);
  // (a salt of one amount a box, Σz·c = 0: a finite mode for each solved box, and none for the charge)
  const solved = from.x.length - 2 - 1;
  assert.equal(s.diagnostics.contour.degree, solved);
});
