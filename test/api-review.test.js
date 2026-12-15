// The cold facade review's findings (~/.cache/driftlet-claude/2.0/review-facade/REPORT.md, F1–F11),
// each as the reviewer met it beside a use that is right and must keep working: a fix is checked
// against both, since three of the review's own first remedies fired on correct programs.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import * as kit from '../src/kit.js';
import { semiconductor, ohmic, bath, aqueous, metal, AgAgCl, pulse, ramp, tabulate, units, IONS } from '../src/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src/constants.js';
import { compile as compile2 } from '../src/compile.js';
import { solve as solve2 } from '../src/steady.js';
import { impedance as impedance2 } from '../src/impedance.js';
import { translate } from '../src/api-definition.js';

const diodeDef = (over = {}) => ({
  version: 2, T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: 2e-9, hmax: 40e-9 }, ...over,
});
const throwsAs = (name, fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, name, e.message); assert.match(e.message, re); return true; });

test('F2: a V on a contact that passes nothing is refused, and so is a drive, Z or a branch at a terminal nothing passes; a plate takes its V', () => {
  // the review's case: { V: 0.5 } alone "solved" the diode at 0.5 V passing 0 (ohmic passes 2198 A/m²)
  const dead = diodeDef();
  dead.contacts.right = { V: 0.5 };
  throwsAs('DefinitionError', () => compile(dead), /^contacts\.right\.V: nothing passes this contact .*ohmic\(\{ V \}\).*capacitance: \{ C, zeroCharge \}.*phi: \{ type: 'pinned', zeroCharge \}/);
  // the contact left out is a sealed end, still a terminal: a call's V or I there, Z or a branch along it
  const sealed = diodeDef();
  delete sealed.contacts.right;
  const dev = compile(sealed);
  assert.deepEqual(dev.terminals, ['left', 'right']);
  throwsAs('CallError', () => dev.solve({ V: { right: 0.5 } }), /^solve: V\.right: nothing passes it: .*its current is 0 at any drive.*ohmic\(\)/);
  throwsAs('CallError', () => dev.solve({ I: { right: 1 } }), /^solve: I\.right: nothing passes it/);
  const rest = dev.solve();
  assert.equal(rest.ok, true, rest.reason);
  throwsAs('CallError', () => dev.advance({ from: rest, by: 1e-9, V: { right: 0.5 } }), /^advance: V\.right: nothing passes it/);
  throwsAs('CallError', () => dev.impedance({ from: rest, f: [1e3] }), /^impedance: terminal right: nothing passes it: .*Y there is 0 at every ω by structure.*\(left\)/);
  throwsAs('CallError', () => dev.branch({ from: rest, to: 0.5 }), /^branch: terminal right: nothing passes it/);
  // Z at the other terminal is 0 by Kirchhoff too (before: ok, Y = 0, Z = ∞, which JSON prints as null)
  const zl = dev.impedance({ from: rest, terminal: 'left', f: [1e3] });
  assert.equal(zl.ok, false);
  assert.match(zl.reason, /every other terminal holds its current or passes nothing, so by Kirchhoff no current can change/);
  // src's own impedance refuses the dead terminal as well
  const m = compile2(translate(sealed).def1), s = solve2(m, null);
  const z2 = impedance2(m, s.state, { terminals: ['right'], omegas: [1] });
  assert.equal(z2.ok, false);
  assert.match(z2.reason, /terminal right passes nothing/);
  // the right uses of a V on a contact that holds no carrier: a plate passes its displacement
  const gate = diodeDef();
  gate.contacts.right = { V: 0.2, capacitance: { C: 3.45e-3, zeroCharge: 0.9 } };
  const g = compile(gate), on = g.solve();
  assert.equal(on.ok, true, on.reason);
  assert.ok(Math.abs(on.terminals.right.V - 0.2) < 1e-12);
  const zg = g.impedance({ from: on, f: [1e3] });
  assert.equal(zg.ok, true, zg.reason);
  const C = zg.Y.im[0] / (2 * Math.PI * 1e3);
  assert.ok(C > 0 && C < 3.45e-3, `a plate in series with the depletion layer, C = ${C} below the plate's 3.45e-3 F/m²`);
  assert.equal(g.solve({ from: on, V: { right: 1 } }).ok, true, 'a call drives the plate');
  const pinned = diodeDef();
  pinned.contacts.right = { V: 0.2, phi: { type: 'pinned', zeroCharge: 0.5 } };
  const p = compile(pinned).solve();
  assert.equal(p.ok, true, p.reason);
  assert.equal(p.terminals.right.current, 0, 'a pinned φ with no carrier passes no steady current');
});

test('F1: a bath that leaves out a species moving beside it is refused, naming a trace and sealed; traces give the junction, sealed says the wall out loud', () => {
  const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, D = (n) => IONS[n].D;
  const ls = VT * Math.log((D('H+') + D('Cl-')) / (D('K+') + D('Cl-'))); // Lewis–Sargent, 26.85 mV
  const cell = (left, right, lo = {}, ro = {}, phi) => ({
    version: 2, T, library: [aqueous(['H+', 'K+', 'Cl-'])], regions: [{ name: 'junction', material: 'water', length: 100e-6 }],
    contacts: { left: { ...bath(left, { reference: 'phi', V: 0, ...lo }), ...(phi && { phi }) }, right: { ...bath(right, { reference: 'phi', I: 0, ...ro }), ...(phi && { phi }) } }, grid: { hmin: 1e-9, hmax: 2e-6 },
  });
  // the review's case: each bath written without the other's cation solved E = 0 exactly, silent
  throwsAs('DefinitionError', () => compile(cell({ 'H+': 100, 'Cl-': 100 }, { 'K+': 100, 'Cl-': 100 })),
    /^contacts\.left\.bath\.c leaves out 'K\+', which moves in 'water' beside it: a bath is a reservoir, .*'K\+': 1e-6 .*sealed: \['K\+'\]/);
  // a trace for none: the junction (the review's 26.8502923 mV against Lewis–Sargent's 26.8502929)
  const tr = 1e-6, r = compile(cell({ 'H+': 100, 'K+': tr, 'Cl-': 100 + tr }, { 'K+': 100, 'H+': tr, 'Cl-': 100 + tr })).solve();
  assert.equal(r.ok, true, r.reason);
  const E = r.terminals.right.V - r.terminals.left.V;
  assert.ok(Math.abs(E - ls) < 2e-9, `E ${E} against Lewis–Sargent ${ls}`);
  // the wall said out loud: each cation held back by the other's bath, the old reading, E = 0 exactly.
  // (Beside ε > 0 a 'bulk' bath that seals an ion lets φ at its end float, the equilibrium claim's
  // Break 1: refused, and each bath takes phi: 'uncharged', the solution continuing past the contact)
  throwsAs('DefinitionError', () => compile(cell({ 'H+': 100, 'Cl-': 100 }, { 'K+': 100, 'Cl-': 100 }, { sealed: ['K+'] }, { sealed: ['H+'] })), /^contacts\.left\.bath: it seals 'K\+', a charged species of 'junction' \(ε > 0\)/);
  const sealedCell = compile(cell({ 'H+': 100, 'Cl-': 100 }, { 'K+': 100, 'Cl-': 100 }, { sealed: ['K+'] }, { sealed: ['H+'] }, 'uncharged')).solve();
  assert.equal(sealedCell.ok, true, sealedCell.reason);
  assert.ok(Math.abs(sealedCell.terminals.right.V - sealedCell.terminals.left.V) < 1e-12);
  // (the sealed cell's own steady state: H⁺ = K⁺ = 100/√2, Cl⁻ = 100√2, by hand)
  assert.ok(Math.abs(sealedCell.c['K+'][0] - 100 / Math.SQRT2) < 1e-6 * 100);
  throwsAs('DefinitionError', () => compile(cell({ 'H+': 100, 'Cl-': 100 }, { 'K+': 100, 'Cl-': 100 }, { sealed: ['Na+'] }, { sealed: ['H+'] })), /^contacts\.left\.bath\.sealed: 'Na\+' is no species of the end material 'water'/);
  // the kit's refusal of a bath of nothing carries the trace too (0 of one beside others is a trace: zero-trace.test.js)
  throwsAs('KitError', () => bath({ 'K+': 0, 'Cl-': 0 }, { reference: 'phi', V: 0 }), /^bath: c\.K\+ must be a concentration > 0 \(mol\/m³\), got 0: .*a trace \(1e-6 of the rest or so.*sealed: \['K\+'\]/);
  throwsAs('KitError', () => bath({ 'H+': 100, 'Cl-': 100 }, { reference: 'phi', V: 0, sealed: ['H+'] }), /^bath: sealed is a list of the species the bath holds back/);
});

test('F3: the kit\'s shift(wave, by) starts a waveform from now, so a second advance\'s pulse fires; the clock stays absolute', () => {
  // (by the namespace: on src before the fix the file still loads, and this test fails alone)
  const { shift } = kit;
  const dev = compile(diodeDef()), on = dev.solve({ V: { right: 0.3 } });
  const p = pulse({ start: 0.2e-6, width: 0.2e-6, amplitude: 0.1, base: 0.3 });
  const first = dev.advance({ from: on, by: 1e-6, V: { right: p }, record: { every: 0.1e-6 } });
  assert.equal(first.ok, true, first.reason);
  // the same pulse again is in the past (D12, right: a frame loop needs it), and shift is the spelling for "from now"
  const again = dev.advance({ from: first, by: 1e-6, V: { right: p }, record: { every: 0.1e-6 } });
  assert.ok(again.trace.terminals.right.V.every((v) => Math.abs(v - 0.3) < 1e-12), 'the pulse in the past holds its last value');
  const next = dev.advance({ from: first, by: 1e-6, V: { right: shift(p, first) }, record: { every: 0.1e-6 } });
  assert.equal(next.ok, true, next.reason);
  const round = (a) => a.map((v) => Math.round(v * 1e6) / 1e6);
  assert.deepEqual(round(next.trace.terminals.right.V), round(first.trace.terminals.right.V));
  assert.deepEqual(shift(p, 1e-6), { t: p.t.map((t) => t + 1e-6), values: p.values });
  const r = ramp({ from: 0.3, to: 0.1, duration: 1e-6 });
  assert.deepEqual(shift(r, on).t, r.t, "a solve's clock is 0");
  throwsAs('KitError', () => shift(r, 'now'), /^shift\(wave, by\): by is a time \(s\) or a result to start from/);
});

test('F5: each 1.x rename is its own verb\'s, naming an option that verb takes', () => {
  const dev = compile(diodeDef()), s = dev.solve();
  const callError = (fn) => { try { fn(); } catch (e) { assert.equal(e.name, 'CallError', e.message); return e.message; } assert.fail('no CallError'); };
  assert.match(callError(() => dev.impedance({ from: s, frequencies: [1e3] })), /^impedance: frequencies became f in 2\.0 \(Hz/);
  assert.match(callError(() => dev.stability({ from: s, frequencies: [1] })), /^stability: frequencies \(Hz\) became shifts/);
  assert.match(callError(() => dev.solve({ tol: 1e-9 })), /^solve: solve has no tol in 2\.0: its row tolerance is solver internals, numerics: \{ rtol \}/);
  assert.doesNotMatch(callError(() => dev.solve({ maxSteps: 10 })), /maxAttempts/);
  assert.doesNotMatch(callError(() => dev.stability({ from: s, terminals: ['right'] })), /impedance excites/);
  assert.equal(dev.solve({ numerics: { rtol: 1e-11 } }).ok, true, 'solve takes numerics.rtol');
});

test('F6: a branch\'s state is its last point\'s, so from: br is where it ended; a point passed as from names point.state', () => {
  const dev = compile(diodeDef()), s = dev.solve({ V: { right: 0.1 } }), br = dev.branch({ from: s, to: 0.3 });
  assert.equal(br.ok, true, br.reason);
  assert.equal(br.state, br.points.at(-1).state);
  assert.equal(br.state.status, 'steady');
  const there = dev.solve({ from: br }), cold = dev.solve({ V: { right: 0.3 } });
  assert.equal(there.ok, true, there.reason);
  assert.ok(Math.abs(there.terminals.right.current - cold.terminals.right.current) < 1e-9 * cold.terminals.right.current);
  assert.equal(dev.impedance({ from: br, f: [1] }).ok, true);
  throwsAs('CallError', () => dev.solve({ from: br.points.at(-1) }), /^solve: from must be a state \(r\.state\) or a result \(r\), got a branch's point: pass its state, from: point\.state/);
});

test('F7: donors and acceptors take a table in device x; a table that misses most of its region warns unless it is handed to a region it covers', () => {
  const F = FARADAY, NA = units.perCm3(1e16), ND = units.perCm3(1e17);
  const implant = tabulate((x) => NA * Math.exp(-((x - 1.5e-6) ** 2) / (2 * (0.2e-6) ** 2)) + 1, { x0: 1e-6, x1: 2e-6, n: 21 });
  const def = diodeDef();
  def.regions[1].acceptors = implant;
  const t = translate(def).def1.regions[1].fixedCharge;
  assert.deepEqual(t.x, implant.x);
  t.values.forEach((v, k) => assert.ok(Math.abs(v + F * implant.values[k]) <= 1e-12 * F * implant.values[k]));
  // two tables meet on the union of their knots
  const two = diodeDef();
  two.regions[0].donors = { x: [0, 1e-6], values: [ND, 2 * ND] };
  two.regions[0].acceptors = { x: [0.5e-6], values: [NA] };
  assert.deepEqual(translate(two).def1.regions[0].fixedCharge, { x: [0, 0.5e-6, 1e-6], values: [F * (ND - NA), F * (1.5 * ND - NA), F * (2 * ND - NA)] });
  const r = compile(def).solve({ V: { right: 0.3 } });
  assert.equal(r.ok, true, r.reason);
  assert.deepEqual(r.warnings.filter((w) => w.code === 'definition.profile'), []);
  // the review's slip: the second region's table in its own x (0…1 µm)
  const slip = diodeDef();
  slip.regions[1].acceptors = { x: implant.x.map((x) => x - 1e-6), values: implant.values };
  const w = compile(slip).solve().warnings.filter((x) => x.code === 'definition.profile');
  assert.equal(w.length, 1, JSON.stringify(w));
  assert.match(w[0].detail, /^regions\[1\]\.acceptors: its table runs over x = 0 to 0\.000001 m, 0\.0% of region 'p' \(x = 0\.000001 to 0\.000002 m\): a profile is in device x, .* shift it by the region's start: x: table\.x\.map\(\(x\) => x \+ 0\.000001\)/);
  // a use that is right: one table handed to every region, the second taking its tail
  const every = diodeDef(), whole = { x: [0, 1e-6], values: [F * ND, F * ND / 2] };
  every.regions[0].fixedCharge = whole; delete every.regions[0].donors;
  every.regions[1].fixedCharge = whole; delete every.regions[1].acceptors;
  every.contacts.right = ohmic({ V: 0 });
  assert.deepEqual(translate(every).warnings, []);
  throwsAs('DefinitionError', () => compile({ ...diodeDef(), regions: [{ ...diodeDef().regions[0], donors: { x: [0, 1e-6], values: [-1, 1] } }, diodeDef().regions[1]] }), /^regions\[0\]\.donors\.values\[0\] must be one of concentrations ≥ 0/);
});

test('F8: an edit that replaces a container whole and drops names it had is refused, naming them and both spellings', () => {
  const dev = compile(diodeDef());
  throwsAs('CallError', () => dev.edit({ contacts: { left: ohmic({ V: 0 }) } }), /^edit: 'contacts': replaces contacts whole .* drops 'right', which it had: to change 'left' alone, write 'contacts\/left' as the path; to drop it too, say so: 'contacts\/right': undefined/);
  throwsAs('CallError', () => dev.edit({ regions: [diodeDef().regions[0]] }), /drops 'p'/);
  // the uses that are right: a path; the whole container with every name; a drop said out loud
  // (a contact of one carrier on silicon, its other one loose beside ε > 0, is refused since the
  // equilibrium claim's piece: these edits hold both)
  assert.equal(dev.edit({ 'contacts/left': ohmic({ V: 0.1 }) }).solve().ok, true);
  const both = dev.edit({ contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0.2 }) } });
  assert.deepEqual(Object.keys(both.definition.contacts), ['left', 'right']);
  const dropped = dev.edit({ contacts: { left: ohmic({ V: 0 }) }, 'contacts/right': undefined });
  assert.deepEqual(Object.keys(dropped.definition.contacts), ['left']);
});

test('F9–F11: src\'s errors as CallErrors and KitErrors, values checked with their choices, record.times, grid.debye past its law, hmin above hmax', () => {
  const dev = compile(diodeDef()), s = dev.solve();
  throwsAs('CallError', () => dev.solve({ I: { left: 1, right: -1 } }), /^solve: contacts: both terminals are driven by a current/);
  throwsAs('KitError', () => semiconductor('Xx'), /^semiconductor: no data for 'Xx'/);
  throwsAs('CallError', () => dev.advance({ from: s, by: 1e-9, method: 'euler' }), /^advance: method is 'bdf2' \(BDF2, the default\) or 'be' \(backward Euler\), got "euler"/);
  throwsAs('CallError', () => dev.advance({ from: s, by: 1e-9, rtol: 0 }), /^advance: rtol is a relative accuracy between 0 and 1/);
  throwsAs('CallError', () => dev.advance({ from: s, by: 1e-9, step: 'x' }), /^advance: step is a fixed step, a time > 0/);
  const late = dev.advance({ from: s, by: 1e-9, record: { times: [NaN] } }); // (a time outside the call is skipped; a non-time refused)
  assert.equal(late.ok, false);
  assert.match(late.reason, /record\.times/);
  assert.doesNotMatch(late.reason, /record\.at/);
  throwsAs('DefinitionError', () => compile(diodeDef({ grid: { hmin: 1e-7, hmax: 1e-9 } })), /^grid: hmin 1e-7 m is above hmax 1e-9 m: hmin is the finest cell .* \(swapped\?\)/);
  // a metre typed for a micron: the layer far past the law's range is said unresolved, not "2.9e+8%"
  const long = diodeDef({ grid: undefined });
  long.regions[0].length = 1; long.regions[1].length = 1;
  const g = compile(long).solve().warnings.filter((w) => w.code === 'grid.debye');
  assert.ok(g.length > 0);
  for (const w of g) {
    assert.doesNotMatch(w.detail, /e\+\d+%/, w.detail);
    assert.match(w.detail, /is unresolved there: .* past 10%, beyond where it was measured/);
  }
});

test('F4: advance.runaway reads a repelled reactant at its reaction plane, so a held current past the limit is named however long the call runs; one below it settles unwarned', () => {
  // The example's Fe cell (an analytic diffuse layer at Pt), 50 µm, oxidising Fe²⁺: at a positive plate
  // Fe²⁺ is repelled, runs out at the layer's plane and refills at the node. At 2 Sand's times the
  // review's 250 µm cell was at 30.85 V, silent (its node back at 36% of the bath's)
  const c = 10, T = 298.15, L = 50e-6;
  const cell = compile({ version: 2, T, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: L }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { equation: 'Fe3+ + e- = Fe2+', at: { 'Fe3+': 1000, 'Fe2+': 1000 } } } }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }] } },
    contacts: { left: ohmic({ carriers: ['e-'] }), right: bath({ 'K+': 1000, 'Cl-': 1000 + 2 * c + 3e-3, 'Fe3+': 1e-3, 'Fe2+': c }, { reference: AgAgCl, V: 0 }) },
    grid: { hmin: 10e-9, hmax: 1e-6 } });
  const VT = (GAS_CONSTANT * T) / FARADAY, E0 = 0.769 - (0.2222 - VT * Math.log(1.02)), s0 = cell.solve({ V: { left: E0 - 0.3 } });
  assert.equal(s0.ok, true, s0.reason);
  const D = IONS['Fe2+'].D, limit = (FARADAY * D * c) / L, i = 20 * limit, sand = Math.PI * D * ((FARADAY * c) / (2 * i)) ** 2;
  const past = cell.advance({ from: s0, I: { left: i }, by: 2 * sand });
  assert.equal(past.ok, true, past.reason);
  const w = past.warnings.filter((x) => x.code === 'advance.runaway');
  assert.equal(w.length, 1, `V ${past.terminals.left.V}: ${JSON.stringify(past.warnings.map((x) => x.code))}`);
  assert.equal(w[0].species, 'Fe2+');
  assert.match(w[0].detail, /Fe2\+ at the reaction plane of face 'Pt\|water' \(its node refilled, the diffuse layer repelling it\) is [0-9.e-]+ of its most in the device/);
  // (its limit is this grid's, said so, near the dilute F·D·c/L: 13.75 A/m² against 13.87; no layer here the
  // grid fails to resolve, so no grid.debye named; 2.0/advance-silences)
  assert.ok(Math.abs(w[0].limit / limit - 1) < 0.02, `the limit ${w[0].limit} A/m² against F·D·c/L = ${limit}`);
  assert.match(w[0].detail, /, past this grid's limiting current, about 13\.75 A\/m² \(where steady's ramp in the held current stalls on this grid: the continuum's moves with the grid and can lie well away from it; a finer grid, dev\.regrid, shows where it lies\)/);
  // below the limit the voltage settles, the plane never empty: nothing said
  const under = cell.advance({ from: s0, I: { left: 0.9 * limit }, by: 10 * L * L / D });
  assert.equal(under.ok, true, under.reason);
  assert.deepEqual(under.warnings.filter((x) => x.code === 'advance.runaway'), []);
});

test('F2, the contact left out: the only terminal anything passes holds V = 0 and takes no I, R or V(t), its V a gauge; two terminals that pass, a plate among them, keep their drives', () => {
  // the review's "or the contact left out": left: ohmic({ V: 0.5 }) beside a sealed right end solved at
  // equilibrium, 0.5 V passing 0, silent (and { V: 0 } written on the sealed end alike)
  for (const right of [undefined, { V: 0 }]) {
    const d = diodeDef();
    d.contacts.left = ohmic({ V: 0.5 });
    if (right) d.contacts.right = right; else delete d.contacts.right;
    throwsAs('DefinitionError', () => compile(d), /^contacts\.left: a voltage \(V\) at the only terminal anything passes \(every other is sealed: .*\), so by charge conservation its current is 0 at any drive, and its V only moves every level together \(a gauge\): give another end a contact that conducts \(the kit's ohmic\(\{ V \}\)\) or a plate/);
  }
  const lone = diodeDef();
  lone.contacts.left = ohmic({ I: 1 });
  delete lone.contacts.right;
  throwsAs('DefinitionError', () => compile(lone), /^contacts\.left: a current \(I\) at the only terminal anything passes/);
  // at V = 0 it compiles, the gauge its own; a call may name V = 0 and nothing else there
  const sealed = diodeDef();
  delete sealed.contacts.right;
  const dev = compile(sealed), rest = dev.solve({ V: { left: 0 } });
  assert.equal(rest.ok, true, rest.reason);
  throwsAs('CallError', () => dev.solve({ V: { left: 0.5 } }), /^solve: V\.left: it is the only terminal anything passes .*\(a gauge\)\. Give another end a contact that conducts \(the kit's ohmic\(\{ V \}\)\) or a plate/);
  throwsAs('CallError', () => dev.solve({ I: { left: 1 } }), /^solve: I\.left: it is the only terminal anything passes/);
  throwsAs('CallError', () => dev.solve({ R: { left: 1 } }), /^solve: R\.left: it is the only terminal anything passes/);
  throwsAs('CallError', () => dev.advance({ from: rest, by: 1e-9, V: { left: ramp({ from: 0, to: 0.5, duration: 1e-9 }) } }), /^advance: V\.left: it is the only terminal anything passes/);
  throwsAs('CallError', () => dev.branch({ from: rest, terminal: 'left', to: 0.5 }), /^branch: terminal left: it is the only terminal anything passes/);
  // the right uses: two contacts that conduct; a contact and a plate (the plate couples by displacement)
  assert.equal(compile(diodeDef({ contacts: { left: ohmic({ V: 0.5 }), right: ohmic({ V: 0 }) } })).solve().ok, true);
  const plate = diodeDef();
  plate.contacts.left = ohmic({ V: 0.5 });
  plate.contacts.right = { capacitance: { C: 3.45e-3, zeroCharge: 0.9 } };
  const pd = compile(plate), on = pd.solve();
  assert.equal(on.ok, true, on.reason);
  assert.equal(pd.impedance({ from: on, terminal: 'left', f: [1e3] }).ok, true);
});
