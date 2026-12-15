// The differential oracle's 2.0 adapter (oracle-adapter.js) replays a 1.x scenario as a page written for
// 2.0 would run it, through driftlet's public API. Each test holds one of its paths to that page, the
// same device written by hand in 2.0 and called through the verbs, number for number; or to the 1.x
// call semantics the oracle compares against.
// (History: its slice-era controlsOf named left and right only, always as V: a port's V was missing, so
// every port device's cold start read c_ref·e^NaN and was refused, 234 roots of the oracle's final run;
// and a contact held at a current was held at V = 0 instead, a silent wrong comparison: 2.0/oracle-final,
// "Oracle: bugs found" 1. A set it refused for a reason of its own left the device behind without saying
// so, item 2, and its equilibrium hint read ports held at a current as at rest, item 3.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { mkdtempSync, mkdirSync, writeFileSync, readFileSync, rmSync } from 'node:fs';
import { join } from 'node:path';
import { tmpdir } from 'node:os';
import { create, call, to2 } from '../oracle-adapter.js';
import { compile } from '../src/index.js';
import { wire } from './port-rest-fixtures.js';
import { cvCell } from './cv-fixtures.js';

// A 1.x silicon diode as 1.x's build() hydrated it: unnamed regions, 1.x's contacts, a waveform-free drive.
const diode1x = () => ({
  T: 300,
  species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: { Si: { T: 300, epsr: 11.7, species: { 'e-': { D: 0.0036, mu0: 0, cRef: 46.5 }, 'h+': { D: 0.0012, mu0: 108061, cRef: 17.27 } } } },
  regions: [{ material: 'Si', length: 1e-6, fixedCharge: 1602176.634 }, { material: 'Si', length: 1e-6, fixedCharge: -16021.76634 }],
  contacts: {
    left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' },
    right: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' },
  },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 6.0e5 } }],
  grid: { hmin: 2e-9, hmax: 5e-8 },
});
// the same diode as a page writes it in 2.0: named regions, nothing else to say
const diode2 = () => { const d = diode1x(); d.regions[0].name = 'region0'; d.regions[1].name = 'region1'; return d; };
const levels = (s) => ({ phi: Array.from(s.phi), mu: Object.fromEntries(Object.entries(s.mu).map(([k, v]) => [k, Array.from(v)])), terminals: Object.fromEntries(Object.entries(s.terminals).map(([k, t]) => [k, { V: t.V, current: t.current }])) });
const ofAdapter = (r) => ({ phi: Array.from(r.data.state.phi), mu: Object.fromEntries(Object.entries(r.data.state.mu).map(([k, v]) => [k, Array.from(v)])), terminals: r.data.state.terminals });

test('the oracle adapter holds a port at its V; a cold readout before any solve is dropped, not a refusal that stops the scenario', () => {
  const device = create(wire({ drive: { V: 0.01 } }));
  const cold = call(device, 'solution', []);
  assert.equal(cold.status, 'refused');
  assert.equal(cold.dropped, true, '2.0 has no unsolved state: the call has no counterpart');
  const r = call(device, 'solve', []);
  assert.equal(r.status, 'ok', r.message);
  assert.equal(r.data.state.terminals.wire.V, 0.01);
  const T = r.data.state.terminals;
  assert.ok(Math.abs(T.left.current + T.right.current + T.wire.current) <= 1e-12 * Math.abs(T.wire.current), 'Kirchhoff');
});

test('the oracle adapter drives a contact held at a current by its current, not at V = 0', () => {
  const def = cvCell(); delete def.contacts.left.V; def.contacts.left.I = 1e-3;
  const device = create(def), r = call(device, 'solve', []);
  assert.equal(r.status, 'ok', r.message);
  assert.ok(Math.abs(r.data.state.terminals.left.current - 1e-3) <= 1e-12, `left passes ${r.data.state.terminals.left.current}`);
  assert.ok(r.data.state.terminals.left.V > 0.1, `left floats to ${r.data.state.terminals.left.V} V`);
});

test("1.x's spellings become the 2.0 a page writes: names, a bath read as φ, a capacitor with its zero charge, a port's window, 1.x's bare face", () => {
  const def1 = {
    species: [{ name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }, { name: 'e-', z: -1 }],
    materials: { aq: { epsr: 0, species: { 'Na+': { D: 1e-9, cRef: 1000, mu0: 0 }, 'Cl-': { D: 2e-9, cRef: 1000, mu0: 0 } } }, Pt: { conductor: { species: 'e-', conductivity: 1e6 } } },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'aq', length: 2e-6, c0: { 'Na+': 10, 'Cl-': 10 } }, { material: 'aq', length: 3e-6, c0: { 'Na+': 10, 'Cl-': 10 } }],
    interfaces: [{ reactions: [] }, { phi: 'neutral' }],
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'neutral' }, right: { V: 0.1, bath: { c: { 'Na+': 10 } } } },
    ports: [{ region: 2, from: 1e-6, to: 2e-6, V: 0.2, area: 1e5, capacitance: { C: 0.2 } }],
  };
  const { def2, drives } = to2(def1);
  assert.equal(def2.T, 298.15, "1.x's default temperature, written out");
  assert.deepEqual(def2.regions.map((r) => r.name), ['region0', 'region1', 'region2']);
  assert.equal(def2.interfaces[0].phi, 'uncharged', "1.x's bare face at a conductor beside ε = 0");
  assert.equal(def2.interfaces[1].phi, 'uncharged', "1.x's Donnan face, renamed");
  assert.equal(def2.contacts.left.phi, undefined, "1.x's 'neutral' at a conductor's end: none in 2.0");
  assert.deepEqual(def2.contacts.right.bath, { c: { 'Na+': 10 }, reference: 'phi', sealed: ['Cl-'] }, "no reference: V is the bath's φ; a species left out was sealed in");
  const w = def2.ports['ports[0]'].window;
  assert.ok(Math.abs(w[0] - 4e-6) < 1e-18 && Math.abs(w[1] - 5e-6) < 1e-18, `from/to are metres into the region; window is in device x: ${w}`);
  assert.equal(def2.ports['ports[0]'].region, 'region2');
  assert.deepEqual(def2.ports['ports[0]'].capacitance, { C: 0.2, zeroCharge: 0 }, "1.x's default zero charge at a port");
  assert.deepEqual(drives, { left: { V: 0 }, right: { V: 0.1 }, 'ports[0]': { V: 0.2 } });
  // a capacitive face and contact, and a pinned contact with its alignment
  const g = to2({ ...def1, interfaces: [{ phi: { type: 'capacitive', C: 0.3 }, zeroCharge: 0.1 }, {}], contacts: { left: { phi: { type: 'capacitive', C: 2 }, zeroCharge: -0.2 }, right: { phi: 'pinned', zeroCharge: 0.4 } } }).def2;
  assert.deepEqual(g.interfaces[0], { capacitance: { C: 0.3, zeroCharge: 0.1 } });
  assert.deepEqual(g.contacts.left, { capacitance: { C: 2, zeroCharge: -0.2 } });
  assert.deepEqual(g.contacts.right, { phi: { type: 'pinned', zeroCharge: 0.4 } });
});

test('a 1.x drive set, then solve, is dev.solve({ from, V }): the same numbers as the page writes them', () => {
  const device = create(diode1x());
  assert.equal(call(device, 'solve', []).status, 'ok');
  assert.equal(call(device, 'set', [{ contacts: { right: { V: -0.3 } } }]).status, 'ok');
  const r = call(device, 'solve', []);
  const dev = compile(diode2()), s0 = dev.solve(), s = dev.solve({ from: s0, V: { right: -0.3 } });
  assert.deepEqual(ofAdapter(r), levels(s));
  // a contact switched to a held current (1.x's set of I drops its V)
  call(device, 'set', [{ contacts: { right: { I: 5 } } }]);
  const rI = call(device, 'solve', []), sI = dev.solve({ from: s, I: { right: 5 } });
  assert.deepEqual(ofAdapter(rI), levels(sI));
  assert.ok(Math.abs(rI.data.state.terminals.right.current - 5) < 1e-9);
});

test('a 1.x regrid after a solve is dev.regrid and carry, read unsettled and solved again there where 1.x settles it; then a hardware set is dev.edit and carry', () => {
  const device = create(diode1x());
  call(device, 'solve', []);
  assert.equal(call(device, 'set', [{ grid: { hmin: 1e-9, hmax: 3e-8 } }]).status, 'ok');
  const dev = compile(diode2()), s0 = dev.solve();
  const fine = dev.regrid({ hmin: 1e-9, hmax: 3e-8 }), carried0 = fine.carry(s0), sf = fine.solve({ from: carried0 });
  // 1.x's solution() reads the regridded state as interpolated, unsettled; stability refuses it
  const r0 = call(device, 'solution', []);
  assert.deepEqual(ofAdapter(r0), levels(carried0));
  assert.equal(r0.data.state.steady, false);
  assert.equal(call(device, 'stability', [{}]).status, 'refused');
  const r = call(device, 'solve', []);
  assert.deepEqual(ofAdapter(r), levels(sf));
  assert.equal(r.data.state.steady, true);
  // new hardware: the second region 2 µm long
  const d1 = diode1x();
  assert.equal(call(device, 'set', [{ regions: [d1.regions[0], { ...d1.regions[1], length: 2e-6 }] }]).status, 'ok');
  const carried = call(device, 'solution', []);
  assert.equal(carried.data.state.steady, false, 'a carried state is a start, not a steady state');
  const r2 = call(device, 'solve', []);
  const longer = fine.edit({ 'regions/region1/length': 2e-6 }), s2 = longer.solve({ from: longer.carry(sf) });
  assert.deepEqual(ofAdapter(r2), levels(s2));
});

test("a 1.x step after a drive's jump reads 1.x's convention: the jump's charge spread over the step (2.0 keeps it apart, r.impulses)", () => {
  const def1 = {
    T: 298.15, species: [{ name: 'Li+', z: 1, cRef: 1000 }],
    materials: { solid: { epsr: 0, species: { 'Li+': { D: 1e-11, mu0: 0 } } } },
    regions: [{ name: 'bar', material: 'solid', length: 1e-5, fixedCharge: -9648533.212331 }],
    contacts: { left: { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium' }, phi: 'neutral' }, right: { phi: 'neutral' } },
    ports: [{ name: 'dl', region: 'bar', V: 0, area: 1e6, capacitance: { C: 0.2 } }],
    grid: { hmin: 2.5e-7, hmax: 2.5e-7 },
  };
  const device = create(def1);
  call(device, 'solve', []);
  call(device, 'set', [{ ports: { dl: { V: 0.01 } } }]);
  const r = call(device, 'step', [1e-3]);
  assert.equal(r.status, 'ok', r.message);
  const dev = compile({ ...def1, contacts: { left: { ...def1.contacts.left, phi: 'uncharged' }, right: { phi: 'uncharged' } }, ports: { dl: { region: 'bar', V: 0, area: 1e6, capacitance: { C: 0.2, zeroCharge: 0 } } } });
  const s = dev.advance({ from: dev.solve(), by: 1e-3, step: 1e-3, method: 'be', V: { dl: 0.01 } });
  const jump = s.impulses.reduce((q, e) => q + (e.terminals.dl?.charge ?? 0), 0);
  assert.ok(Math.abs(jump) > 0, 'the jump passes a charge');
  assert.equal(r.data.state.terminals.dl.current, s.terminals.dl.current + jump / 1e-3);
  assert.deepEqual(r.data.state.phi, Array.from(s.phi));
});

test("a set 2.0 refuses leaves the rest of the scenario not run; a set 1.x itself refuses changes nothing in either and doesn't", () => {
  const device = create(diode1x());
  call(device, 'solve', []);
  const own = call(device, 'set', [{ ports: { gate: { V: 1 } } }]);
  assert.equal(own.status, 'refused');
  assert.match(own.message, /no port named 'gate'/);
  assert.equal(call(device, 'solve', []).status, 'ok', '1.x refused that set too: the device is as it was in both');
  // a region of another name after a solve drops the one it was: 2.0 refuses that by name
  const d1 = diode1x();
  const theirs = call(device, 'set', [{ regions: [{ ...d1.regions[0], name: 'other' }, d1.regions[1]] }]);
  assert.equal(theirs.status, 'refused');
  assert.match(theirs.message, /drops 'region0'/);
  const after = call(device, 'solve', []);
  assert.equal(after.status, 'refused');
  assert.match(after.message, /^not run: an earlier set\(\) was refused/);
});

test("the adapter returns 2.0's warnings, by code, and its equilibrium hint leaves out a device with ports (oracle-final item 3)", () => {
  const coarse = diode1x(); coarse.grid = { hmin: 1e-7, hmax: 1e-7 };
  const r = call(create(coarse), 'solve', []);
  assert.equal(r.status, 'ok', r.message);
  assert.ok(r.warnings.some((w) => w.code === 'grid.debye'), JSON.stringify(r.warnings.map((w) => w.code)));
  const still = diode1x(); delete still.bulkReactions;
  const rest = call(create(still), 'solve', []);
  assert.deepEqual(rest.checks.equilibrium.map((e) => e.species).sort(), ['e-', 'h+'], 'a diode at rest, no reactions: each carrier flat across it');
  const ported = call(create(wire({ drive: { V: 0.01 } })), 'solve', []);
  assert.equal(ported.checks.equilibrium, false);
  // a port with no reaction anywhere: a hint of rest only where the default adapter's sufficient condition holds
  const bar = {
    T: 298.15, species: [{ name: 'Li+', z: 1, cRef: 1000 }], materials: { solid: { epsr: 0, species: { 'Li+': { D: 1e-11, mu0: 0 } } } },
    regions: [{ name: 'bar', material: 'solid', length: 1e-5, fixedCharge: -9648533.212331 }],
    contacts: { left: { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium' }, phi: 'neutral' }, right: { phi: 'neutral' } },
    ports: [{ name: 'dl', region: 'bar', V: 0.01, area: 1e6, capacitance: { C: 0.2 } }], grid: { hmin: 2.5e-7, hmax: 2.5e-7 },
  };
  assert.equal(call(create(bar), 'solve', []).checks.equilibrium, false);
});

test("1.x's solve options by 2.0's names: maxSteps is numerics.maxIterations, tol numerics.rtol", () => {
  const capped = call(create(diode1x()), 'solve', [{ maxSteps: 1 }]);
  const hand = compile(diode2()).solve({ numerics: { maxIterations: 1 } });
  assert.equal(hand.ok, false);
  assert.equal(capped.status, 'refused');
  assert.equal(capped.message, hand.reason);
  const tight = call(create(diode1x()), 'solve', [{ tol: 1e-13 }]), s = compile(diode2()).solve({ numerics: { rtol: 1e-13 } });
  assert.deepEqual(ofAdapter(tight), levels(s));
});

test("compare leaves out what a version doesn't read out, files a dropped call apart, and compares warnings as cautions", async () => {
  const { compare } = await import('../tools/oracle/compare.js');
  const dir = mkdtempSync(join(tmpdir(), 'oracle-compare-'));
  try {
    const state = (phi, extra = {}) => ({ x: [0, 1], region: [0, 0], phi, mu: { a: [0, 0] }, time: 0, steady: true, terminalVoltage: 0, terminals: { left: { V: 0, current: 0 }, right: { V: 0, current: 0 } }, ...extra });
    const sides = {
      a: [{ status: 'ok', warnings: [], data: { state: state([0, 1], { charge: 3, conservation: [{ amount: 1 }] }) } },
        { status: 'ok', warnings: ['a caution'], data: { state: state([0, 1]) } },
        { status: 'ok', warnings: [], data: { state: state([0, 1]) } }],
      b: [{ status: 'ok', warnings: [], unread: ['state.charge', 'state.conservation'], data: { state: state([0, 1]) } },
        { status: 'ok', warnings: [], data: { state: state([0, 1]) } },
        { status: 'refused', message: 'none', dropped: true, warnings: [] }],
    };
    for (const [side, calls] of Object.entries(sides)) {
      mkdirSync(join(dir, side));
      writeFileSync(join(dir, side, 'manifest.json'), JSON.stringify({ version: 1, kind: 'replay', corpus: 'c', scenarios: 1 }));
      writeFileSync(join(dir, side, '000000.json'), JSON.stringify({ id: '000000', origin: { suite: 'test', file: 'f', test: 't' }, constructor: { status: 'ok', warnings: [] }, calls: calls.map((c) => ({ ...c, kind: 'solve' })) }));
    }
    const log = console.log; console.log = () => {};
    try { compare(join(dir, 'a'), join(dir, 'b')); } finally { console.log = log; }
    const out = JSON.parse(readFileSync(join(dir, 'b', 'compare.json'), 'utf8'));
    assert.deepEqual(out.scenarios[0].calls.map((c) => c.category), ['agree', 'agree', 'agree', 'dropped']);
    assert.equal(out.cautions['only A warned'], 1);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

test("1.x's step(0) and an advance to now change nothing, the pending drive included; before any state they are dropped", () => {
  const device = create(diode1x());
  assert.equal(call(device, 'step', [0]).dropped, true);
  const s = call(device, 'solve', []);
  call(device, 'set', [{ contacts: { right: { V: 0.2 } } }]);
  const z = call(device, 'step', [0]);
  assert.equal(z.status, 'ok');
  assert.deepEqual(z.data.state.terminals, s.data.state.terminals, 'still at the old drive: 1.x applies no jump at step(0)');
  const a = call(device, 'advance', [0]);
  assert.deepEqual(a.data.state.phi, s.data.state.phi);
  assert.equal(a.data.state.done, true);
});

test("a terminal switched to a held current, then a hardware set: the switch is made before the carry, as 1.x makes it at the set", () => {
  // (corpus 003572: the adapter carried the plate as voltage-held, the switch pending. Made first, the
  // page's route: switch, edit, carry, solve. 2.0's carry still re-derives a current-held plate's charge
  // from the new device's kind (src/carry.js:560, oracle-public REPORT N4): V 1.738 V where the charge
  // kept gives 0.869 V, 1.26's. This test holds the adapter to the page, not to 1.26.)
  const def1 = {
    T: 298.15, species: [{ name: 'X', z: 0 }], materials: { oxide: { epsr: 4, species: { X: { D: 1e-9, cRef: 1, mu0: 0 } } } },
    regions: [{ material: 'oxide', length: 1e-8, c0: { X: 1 } }],
    contacts: { left: { V: 1, zeroCharge: 0, phi: { type: 'capacitive', C: 0.01 } }, right: { V: 0, zeroCharge: 0, phi: 'pinned' } }, grid: { minCells: 8 },
  };
  const device = create(def1);
  call(device, 'solve', []);
  call(device, 'set', [{ contacts: { left: { I: 0 } } }]);
  assert.equal(call(device, 'set', [{ contacts: { left: { phi: { C: 0.02 } } } }]).status, 'ok');
  const r = call(device, 'solve', []);
  const dev = compile({ ...def1, regions: [{ ...def1.regions[0], name: 'region0' }], contacts: { left: { V: 1, capacitance: { C: 0.01, zeroCharge: 0 } }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } } });
  const floated = dev.advance({ from: dev.solve(), by: 0, I: { left: 0 } });
  const e = dev.edit({ 'contacts/left/capacitance': { C: 0.02, zeroCharge: 0 } });
  const s = e.solve({ from: e.carry(floated) });
  assert.deepEqual(ofAdapter(r), levels(s));
  assert.equal(r.data.state.terminals.left.current, 0);
});

test("a name like Object.prototype's own (a species '__proto__') stays an own key through the translation and a set", () => {
  const def1 = { T: 298.15, species: [{ name: '__proto__', z: 0 }], materials: JSON.parse('{"m":{"epsr":0,"species":{"__proto__":{"D":1e-9,"mu0":0,"cRef":1}}}}'), regions: [{ material: 'm', length: 1e-6, c0: JSON.parse('{"__proto__":1}') }], contacts: {} };
  const { def2 } = to2(def1);
  assert.ok(Object.hasOwn(def2.materials.m.species, '__proto__') && Object.getPrototypeOf(def2.materials.m.species) === Object.prototype);
  assert.ok(Object.hasOwn(def2.regions[0].c0, '__proto__'));
});
