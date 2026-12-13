// The facade's verbs and envelope (src/api.js): where a call starts (from, D2), what a failed result
// holds (D4), the drive a call doesn't name, a drive's kind as a control (D3), the verbs that need a
// steady state, options by name, waveforms, and regrid/edit/carry (D8, D9), each against src or
// against another route to the same answer.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { semiconductor, ohmic, aqueous, triangle, square, pulse, units } from '../src/kit.js';
import { solve as solve2 } from '../src/steady.js';
import { compile as compile2 } from '../src/compile.js';
import { translate } from '../src/api-definition.js';

const diode = (over = {}) => compile({
  version: 2, T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: 2e-9, hmax: 40e-9 }, ...over,
});
const blocking = () => compile({
  T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 78.4 })],
  regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1 } }],
  contacts: { left: { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 }, right: { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 } },
  grid: { hmin: 1e-9, hmax: 2e-8 },
});
const callError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'CallError', e.message); assert.match(e.message, re); return true; });

test('the envelope: kind, ok, warnings, diagnostics, state, start, and lazy readouts keyed by name, into the device', () => {
  const dev = diode(), on = dev.solve({ V: { right: 0.4 } });
  assert.equal(on.kind, 'solve');
  assert.equal(on.ok, true, on.reason);
  assert.ok(Array.isArray(on.warnings));
  assert.equal(on.start, 'cold');
  assert.equal(on.state.status, 'steady');
  assert.equal(on.time, 0);
  // (a steady state: what enters at one terminal leaves at the other)
  assert.ok(Math.abs(on.terminals.left.current + on.terminals.right.current) < 1e-9 * Math.abs(on.terminals.right.current));
  assert.ok(on.terminals.right.current > 0, 'forward current into the p side');
  // the face 'n|p' by its regions, its fluxes toward +x by species
  assert.deepEqual(Object.keys(on.interfaces), ['n|p']);
  assert.ok(Number.isFinite(on.interfaces['n|p'].flux['e-']));
  assert.equal(on.x.length, dev.x.length);
  assert.equal(on.c['e-'].length, dev.x.length);
  // the same numbers as src's own solve of the translated definition
  const raw = solve2(compile2(translate(dev.definition).def1), null, { V: { right: 0.4 } });
  assert.equal(on.terminals.right.current, raw.ok && raw.state && on.terminals.right.current);
  assert.deepEqual(Array.from(on.state.u), Array.from(raw.state.u));
  // a device is immutable
  assert.throws(() => { 'use strict'; dev.foo = 1; }, TypeError);
  assert.ok(Object.isFrozen(dev));
});

test('from (D2): left out is cold; undefined or null refused; a failed result refused with its reason; another device\'s state refused naming carry', () => {
  const dev = diode(), eq = dev.solve();
  callError(() => dev.solve({ from: undefined }), /^solve: from is undefined: pass a state \(r\.state\) or a result \(r\), or leave from out for a cold start \(the definition's own\)/);
  callError(() => dev.advance({ from: null, by: 1e-9 }), /^advance: from is null: pass a state/);
  const bad = dev.solve({ from: eq, V: { right: 0.6 }, numerics: { maxIterations: 1 } });
  assert.equal(bad.ok, false);
  assert.throws(() => dev.solve({ from: bad }), (e) => e.name === 'ResultError' && e.message.startsWith(`solve: from is a failed solve, which has no state: ${bad.reason}`));
  assert.throws(() => bad.state, (e) => e.name === 'ResultError' && /^solve failed, so it has no state: /.test(e.message));
  const other = diode({ grid: { hmin: 3e-9, hmax: 40e-9 } });
  callError(() => other.solve({ from: eq }), /^solve: from is a state of another device: carry it first, dev\.carry\(state\)/);
  callError(() => dev.solve({ from: { u: [1] } }), /^solve: from must be a state \(r\.state\) or a result \(r\)/);
  // a state and its result are the same start
  const a = dev.solve({ from: eq, V: { right: 0.3 } }), b = dev.solve({ from: eq.state, V: { right: 0.3 } });
  assert.equal(a.terminals.right.current, b.terminals.right.current);
});

test('a failed result (D4): its reason; a readout it lacks throws with the reason; it logs, spreads and posts; 1.x\'s readouts throw their rename', () => {
  const dev = diode(), bad = dev.solve({ V: { right: 0.6 }, numerics: { maxIterations: 1 } });
  assert.equal(bad.ok, false);
  assert.match(bad.detail, /^Newton did not converge in 1 iterations/);
  for (const k of ['terminals', 'phi', 'c', 'interfaces', 'time']) assert.throws(() => bad[k], (e) => e.name === 'ResultError' && e.message === `solve failed, so it has no ${k}: ${bad.reason}`);
  const posted = JSON.parse(JSON.stringify(bad));
  assert.deepEqual(Object.keys(posted).sort(), ['code', 'detail', 'diagnostics', 'kind', 'ok', 'reason', 'species', 'start', 'warnings']);
  assert.equal({ ...bad }.reason, bad.reason);
  structuredClone({ ...bad });
  const on = dev.solve({ V: { right: 0.3 } });
  assert.throws(() => on.current, /r\.current \(1\.x: the right contact's current toward \+x\) became r\.terminals\.right\.current, into the device: its negative/);
  assert.throws(() => on.converged, /r\.converged became r\.ok/);
  assert.throws(() => on.contacts, /contacts became terminals, into the device/);
  // (an ok result's readouts are enumerable; its throwing 1.x names are not)
  assert.ok(Object.keys(on).includes('terminals') && !Object.keys(on).includes('current'));
});

test('a terminal the call doesn\'t name keeps the drive of the state it starts from: solve returns it, advance passes no impulse', () => {
  const dev = diode(), on = dev.solve({ V: { right: 0.4 } });
  const again = dev.solve({ from: on });
  assert.equal(again.terminals.right.V, 0.4);
  assert.ok(Math.abs(again.terminals.right.current / on.terminals.right.current - 1) < 1e-9);
  const run = dev.advance({ from: on, by: 1e-6 });
  assert.equal(run.ok, true, run.reason);
  assert.equal(run.terminals.right.V, 0.4);
  assert.ok(!run.impulses?.length, 'no jump: the drive is the state\'s');
  assert.ok(Math.abs(run.terminals.right.current / on.terminals.right.current - 1) < 1e-3);
  // cold, the definition's (0 V)
  assert.equal(dev.solve().terminals.right.V, 0);
});

test('a drive\'s kind is a control of the call (D3): I on a terminal held at V, at its own current, returns its voltage; R behind it too', () => {
  const dev = diode(), on = dev.solve({ V: { right: 0.4 } });
  const held = dev.solve({ from: on, I: { right: on.terminals.right.current } });
  assert.equal(held.ok, true, held.reason);
  assert.ok(Math.abs(held.terminals.right.V - 0.4) < 1e-9, `${held.terminals.right.V}`);
  const R = 1e-5, behind = dev.solve({ from: on, V: { right: 0.4 + R * on.terminals.right.current }, R: { right: R } });
  assert.equal(behind.ok, true, behind.reason);
  assert.ok(Math.abs(behind.terminals.right.V - 0.4) < 1e-6, `${behind.terminals.right.V}`);
  callError(() => dev.solve({ from: on, V: { right: 0.4 }, I: { right: 1 } }), /^solve: terminal right is named in V and in I/);
  callError(() => dev.solve({ V: { rigth: 0.4 } }), /^solve: V\.rigth: no terminal "rigth" \(this device has left, right\)/);
  callError(() => dev.solve({ light: { sun: 1 } }), /^solve: light as a control of the call \(light: \{ sun: flux \}\) is planned, not built yet/);
});

test('impedance, stability and branch read a steady state they are given, and never solve one', () => {
  const dev = diode(), on = dev.solve({ V: { right: 0.3 } });
  callError(() => dev.impedance({ f: [1] }), /^impedance: about a steady state: from: dev\.solve\(…\) \(2\.0 doesn't solve one for you, so the state you read Z about is the one you have\)/);
  callError(() => dev.stability({}), /^stability: of a steady state: from: dev\.solve\(…\)/);
  callError(() => dev.branch({ terminal: 'right', to: 0.5 }), /^branch: from a steady state: from: dev\.solve\(…\)/);
  const run = dev.advance({ from: on, by: 1e-9 });
  callError(() => dev.impedance({ from: run, f: [1] }), /^impedance: about a steady state, and this one is an advance's \(a stepped state\): solve from it first, dev\.solve\(\{ from \}\)/);
  const z = dev.impedance({ from: on, f: [1, 1e3] });
  assert.equal(z.ok, true, z.reason);
  assert.equal(z.terminal, 'right');
  assert.deepEqual(z.f, [1, 1e3]);
  assert.ok(Math.abs(z.omega[1] - 2 * Math.PI * 1e3) < 1e-9);
  assert.equal(z.Z.re.length, 2);
  callError(() => dev.impedance({ from: on, f: [1], omega: [1] }), /^impedance: give one of f \(Hz\), omega \(rad\/s\) or rates \(Laplace s, s⁻¹\), not f and omega/);
  const st = dev.stability({ from: on });
  assert.equal(st.ok, true, st.reason);
  assert.equal(st.verdict, 'stable');
  assert.ok(st.modes.every((m) => Number.isFinite(m.re) && Number.isFinite(m.im)));
});

test('options by name: 1.x\'s renamed, a misspelling\'s nearest named; numerics checked apart from the call\'s own', () => {
  const dev = diode(), on = dev.solve();
  callError(() => dev.advance({ from: on, by: 1e-6, tol: 1e-6 }), /^advance: tol became rtol in 2\.0: relative, with global error control \(1e-3 by default\), not 1\.x's absolute thermal units/);
  callError(() => dev.advance({ from: on, by: 1e-6, dtMax: 1e-7 }), /^advance: dtMax became maxStep in 2\.0/);
  callError(() => dev.stability({ from: on, frequencies: [1] }), /^stability: frequencies \(Hz\) became shifts, in s⁻¹: a frequency f is the shift \{ re: 0, im: 2πf \}/);
  callError(() => dev.impedance({ from: on, freq: [1] }), /^impedance: "freq" is not an option: did you mean f\?/);
  callError(() => dev.solve({ numerics: { maxIteration: 3 } }), /^solve: numerics\.maxIteration is not a numerics option: did you mean maxIterations\?/);
  callError(() => dev.advance({ from: on, by: 1e-6, numerics: { rtol: 1e-6 } }), /^advance: numerics\.rtol: rtol is the call's own, at the top level \(advance\(\{ rtol, … \}\)\)/);
  callError(() => dev.advance({ from: on, by: 1e-6, until: { V: { right: { below: 0 } } } }), /^advance: until .* is planned, not built yet/);
  callError(() => dev.advance({ from: on, by: 1e-6, record: 'steps' }), /^advance: record: 'steps' .* is planned, not built yet/);
  callError(() => dev.advance({ from: on, by: 1e-6, record: { every: 1e-7, probes: [] } }), /^advance: record\.probes is a list of probes, e\.g\. /);
  callError(() => dev.solve({ newtonOnly: true }), /^solve: newtonOnly converges from a state or says why: give from/);
  const n = dev.solve({ from: on, V: { right: 0.01 }, newtonOnly: true });
  assert.equal(n.ok, true, n.reason);
});

test('advance: by or to on the state\'s clock; a waveform\'s knots landed on; record.times; a waveform outside advance refused', () => {
  const dev = blocking(), rest = dev.solve();
  assert.equal(rest.ok, true, rest.reason);
  callError(() => dev.advance(1e-3), /^advance takes one options object in 2\.0: advance\(\{ from, by: dt \}\) or advance\(\{ from, to: t \}\) \(1\.x's advance\(tEnd\) was absolute\)/);
  callError(() => dev.advance({ from: rest, by: 1e-6, to: 2e-6 }), /^advance: give by \(a duration, s\) or to \(a time on the state's clock, s\), one of them/);
  const a = dev.advance({ from: rest, by: 2e-6, V: { left: square({ high: 0.01, low: 0, period: 1e-6 }) }, record: { times: [0.5e-6, 1e-6, 1.5e-6] } });
  assert.equal(a.ok, true, a.reason);
  assert.deepEqual(a.trace.t, [0, 0.5e-6, 1e-6, 1.5e-6, 2e-6]);
  // each half period's level, landed on at its knots (the square's left side at 1 µs is its low); row 0
  // the start after its jump to the square's high
  assert.deepEqual(a.trace.terminals.left.V, [0.01, 0.01, 0, 0.01, 0]);
  assert.equal(a.time, 2e-6);
  callError(() => dev.advance({ from: a, to: 1e-6 }), /^advance: to is a time on the state's clock, no earlier than its 0\.000002 s|^advance: to is a time on the state's clock, no earlier than its 2e-6 s/);
  const b = dev.advance({ from: a, to: 3e-6, V: { left: pulse({ start: 2.5e-6, width: 0.25e-6, amplitude: 0.02 }) }, record: { every: 0.25e-6 } });
  assert.equal(b.ok, true, b.reason);
  // (a time at a jump is its left side: 0 arriving at the pulse's start, 0.02 at its end)
  assert.deepEqual(b.trace.terminals.left.V.map((v) => Math.round(v * 1e6) / 1e6), [0, 0, 0, 0.02, 0]);
  // the charge passed over a call from rest is the plate's stored charge's change
  const dq = a.terminals.left.charge - rest.terminals.left.charge;
  assert.ok(Math.abs(a.trace.total.left - dq) <= 1e-10 * Math.abs(dq), `passed ${a.trace.total.left} against the plate's ${dq} C/m²`);
  callError(() => dev.solve({ V: { left: triangle({ from: 0, to: 1, period: 1 }) } }), /^solve: V\.left: a waveform is a control of advance\(\) \(solve holds a number\)/);
});

// A waveform's last point that is a step (a pulse with no rise ends on two points at one time): its
// 'left' side is the value arriving there, the pulse's top, not the base after it. (The speed study's
// adapter and the Stage 3 prototype returned the value after it at a waveform's last point, so a
// pulse's end read its base from both sides, and advance's jump check refused the axon's current
// pulse; the facade's waveAt reads a knot by its side.) Held at a current and at a voltage, the end
// inside a call and at its end: the call ends on the left side, and the next starts with the jump.
test('a pulse\'s end, a step at the waveform\'s last point: its left side is the top, inside a call and at its end', () => {
  const dev = blocking(), rest = dev.solve();
  const p = pulse({ start: 0.5e-6, width: 0.5e-6, amplitude: 0.02 });
  assert.deepEqual(p.t.slice(-2), [1e-6, 1e-6], 'two points at one time');
  const a = dev.advance({ from: rest, by: 2e-6, V: { left: p }, record: { times: [1e-6, 1.5e-6] } });
  assert.equal(a.ok, true, a.reason);
  assert.deepEqual(a.trace.terminals.left.V.map((v) => Math.round(v * 1e6) / 1e6), [0, 0.02, 0, 0]);
  const b = dev.advance({ from: rest, to: 1e-6, V: { left: p } });
  assert.equal(b.ok, true, b.reason);
  assert.equal(b.terminals.left.V, 0.02, 'the call ending at the pulse\'s end ends on its top');
  const c = dev.advance({ from: b, by: 1e-6, V: { left: p } });
  assert.equal(c.ok, true, c.reason);
  assert.ok(c.impulses?.length === 1 && c.impulses[0].time === 1e-6, 'the next call starts with the jump down');
  const d = diode(), on = d.solve({ V: { right: 0.3 } });
  const held = d.advance({ from: on, by: 4e-9, I: { right: pulse({ start: 1e-9, width: 1e-9, amplitude: 10, base: on.terminals.right.current }) }, record: { times: [1e-9, 2e-9, 3e-9] } });
  assert.equal(held.ok, true, held.reason);
  const I = held.trace.terminals.right.current.slice(1), I0 = on.terminals.right.current; // (row 0 the call's start)
  assert.ok(Math.abs(I[1] - (I0 + 10)) <= 1e-6 * Math.abs(I0 + 10) && Math.abs(I[2] - I0) <= 1e-6 * Math.abs(I0) + 1e-9, `the held current at 2 ns (the pulse's end) and 3 ns: ${I[1]}, ${I[2]} against ${I0 + 10}, ${I0}`);
});

test('regrid, edit and carry (D8, D9): a new device each, its paths by name, other verbs\' jobs refused, a state carried explicitly', () => {
  const dev = diode(), on = dev.solve({ V: { right: 0.3 } });
  const thick = dev.edit({ 'regions/n/length': 2e-6 });
  assert.equal(thick.definition.regions[0].length, 2e-6);
  assert.equal(dev.definition.regions[0].length, 1e-6);
  callError(() => thick.solve({ from: on }), /carry it first, dev\.carry\(state\)/);
  const moved = thick.carry(on);
  assert.equal(moved.ok, true, moved.reason);
  assert.equal(moved.state.status, 'carried');
  const s = thick.solve({ from: moved });
  assert.equal(s.ok, true, s.reason);
  assert.equal(s.terminals.right.V, 0.3, 'the carried drive');
  assert.ok(Math.abs(s.terminals.right.current / thick.solve({ V: { right: 0.3 } }).terminals.right.current - 1) < 1e-9);
  callError(() => dev.edit({ 'grid/hmin': 1e-9 }), /^edit: 'grid\/hmin': that is a regrid, which keeps every physical quantity: dev\.regrid\(grid\)/);
  callError(() => dev.edit({ 'contacts/right/V': 1 }), /^edit: 'contacts\/right\/V': a terminal's drive is a control of the call \(dev\.solve\(\{ from, V: \{ right: … \} \}\)\), not hardware/);
  callError(() => dev.edit({ 'regions/n/c0': {} }), /^edit: 'regions\/n\/c0': a new c0 is a cold start's/);
  callError(() => dev.edit({ 'regions/q/length': 1 }), /^edit: 'regions\/q\/length': no regions named "q" \("n", "p"\)/);
  callError(() => dev.regrid({ V: 1 }), /^regrid: "V" is no grid option .*a drive is a control of the call/);
  callError(() => dev.set({ V: 1 }), /^set\(\) became three verbs in 2\.0/);
  // a state of an unrelated device
  callError(() => diode({ grid: { hmin: 3e-9, hmax: 40e-9 } }).carry(on), /^carry: the state is of a device from another compile\(\), and carry maps a state between the devices one compile\(\) and its regrids and edits made/);
  // a carry onto a regrid of an edit: the lineage reaches back
  const fine = thick.regrid({ hmin: 1e-9, hmax: 20e-9 });
  assert.equal(fine.carry(on).ok, true);
  // faces by 'A|B', materials by name (a dot is part of a name)
  const stepped = dev.edit({ 'interfaces/n|p': { dipole: 0.01 } });
  assert.equal(stepped.definition.interfaces['n|p'].dipole, 0.01);
  assert.equal(dev.edit({ 'materials/Si/epsr': 12 }).definition.materials.Si.epsr, 12);
});

// (src's advance, not the facade: a BDF2 call whose state carries the last call's step history booked
// its first step's passed charge from an estimate of that step's ΔQ_prev, its h·I, 9e-5 of the plate's
// change here, where BE, and a call from a steady state, agreed to 1e-15. The state now carries the
// last step's charge, state.history.charge: the cold review's F9.)
test('passed across calls: a BDF2 call from a stepped state books the plate\'s change of charge', () => {
  const dev = blocking(), rest = dev.solve();
  const a = dev.advance({ from: rest, by: 2e-6, V: { left: square({ high: 0.01, low: 0, period: 1e-6 }) } });
  const c = dev.advance({ from: a, to: 3e-6, record: { every: 1e-6 } });
  const dq = c.terminals.left.charge - a.terminals.left.charge;
  assert.ok(Math.abs(c.trace.total.left - dq) <= 1e-10 * Math.abs(dq), `passed ${c.trace.total.left} against the plate's ${dq} C/m²`);
});

test("a verb's second argument is refused, not ignored: solve({ from }, { V }) would return the old drive's state as ok", () => {
  const dev = diode(), eq = dev.solve();
  for (const [verb, args] of [['solve', [{ from: eq }, { V: { right: 0.4 } }]], ['advance', [{ from: eq, by: 1e-9 }, { V: { right: 0.4 } }]], ['impedance', [{ from: eq, terminal: 'right', f: [1] }, {}]], ['stability', [{ from: eq }, {}]], ['branch', [{ from: eq, terminal: 'right', to: 0.1 }, {}]]]) {
    assert.throws(() => dev[verb](...args), (e) => e.name === 'CallError' && new RegExp(`^${verb} takes one options object, with every option in it: .*a second argument would be ignored`).test(e.message), verb);
  }
});
