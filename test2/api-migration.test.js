// The Stage 3 draft's migration table (§4) as tests: each 1.x call either works in its 2.0 form or
// throws a message naming that form. One row a case, in the table's order; the definition keys'
// rows are test2/api-definition.test.js's, the kit's test2/api-kit.test.js's, cross-referenced here.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as driftlet from '../src2/index.js';
import { OPTION_RENAMES } from '../src2/api.js';
import { semiconductor, ohmic, aqueous, units } from '../src2/kit.js';

const { compile, Device } = driftlet;
const def = () => ({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 2e-9, hmax: 40e-9 },
});
const says = (fn, re, name) => assert.throws(fn, (e) => { if (name) assert.equal(e.name, name, e.message); assert.match(e.message, re); return true; });

// [1.x, its 2.0 form run, what the 1.x spelling meets]
const ROWS = [
  ['new Device(def)', (dev) => assert.equal(typeof dev.solve, 'function'), () => new Device(def()), /^Device became compile\(def\) in 2\.0: a device is immutable and holds no state; each call takes \{ from: state \} \(dev\.solve\(\{ from: r, V: \{ right: 0\.4 \} \}\)\)/],
  ['dev.solve(opts): the name stays, cold without from', (dev) => assert.equal(dev.solve().start, 'cold'), null, null],
  ['dev.set(…)', (dev) => assert.equal(dev.solve({ from: dev.solve(), V: { right: 0.1 } }).ok, true), (dev) => dev.set({ V: { right: 0.1 } }), /^set\(\) became three verbs in 2\.0: a drive is a control of the call \(dev\.solve\(\{ from, V: \{ right: 0\.4 \} \}\)\), a new grid is dev\.regrid\(grid\), a hardware change is dev\.edit\(patch\); a state moves to the new device by newDev\.carry\(state\)/],
  ['dev.step(dt, { method })', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9, step: 1e-9, method: 'be' }).ok, true), (dev) => dev.step(1e-9), /^step\(dt\) became advance\(\{ from, by: dt, step: dt, method: 'be' \}\)/],
  ['dev.advance(tEnd, opts)', (dev) => { const s = dev.solve(); assert.equal(dev.advance({ from: s, to: 1e-9 }).ok, true); assert.equal(dev.advance({ from: s, by: 1e-9 }).ok, true); }, (dev) => dev.advance(1e-9), /^advance takes one options object in 2\.0: advance\(\{ from, by: dt \}\) or advance\(\{ from, to: t \}\) \(1\.x's advance\(tEnd\) was absolute\)/],
  ['advance tol', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9, rtol: 1e-4 }).ok, true), (dev) => dev.advance({ from: dev.solve(), by: 1e-9, tol: 1e-8 }), /^advance: tol became rtol in 2\.0: relative, with global error control/],
  ['advance dtMax', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9, maxStep: 1e-10 }).ok, true), (dev) => dev.advance({ from: dev.solve(), by: 1e-9, dtMax: 1e-10 }), /^advance: dtMax became maxStep in 2\.0/],
  ['advance dt0', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9, numerics: { initialStep: 1e-12 } }).ok, true), (dev) => dev.advance({ from: dev.solve(), by: 1e-9, dt0: 1e-12 }), /^advance: dt0 became numerics\.initialStep in 2\.0/],
  ['advance maxSteps', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9, numerics: { maxAttempts: 1000 } }).ok, true), (dev) => dev.advance({ from: dev.solve(), by: 1e-9, maxSteps: 1000 }), /^advance: maxSteps became numerics\.maxAttempts in 2\.0/],
  ['advance probes', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9, record: { every: 1e-10 } }).trace.t.length, 10), (dev) => dev.advance({ from: dev.solve(), by: 1e-9, probes: [] }), /^advance: probes moved into record in 2\.0/],
  ['dev.impedance(freqs, { terminal })', (dev) => assert.equal(dev.impedance({ from: dev.solve(), terminal: 'right', f: [1] }).ok, true), (dev) => dev.impedance([1], { terminal: 'right' }), /^impedance takes one options object in 2\.0, impedance\(\{ … \}\): impedance\(\{ from, f: \[\.\.\.\] \}\) about a steady state/],
  ['dev.impedance({ f }) with no steady state', null, (dev) => dev.impedance({ f: [1] }), /^impedance: about a steady state: from: dev\.solve\(…\) \(2\.0 doesn't solve one for you, so the state you read Z about is the one you have\)/],
  ['dev.stability({ frequencies })', (dev) => assert.equal(dev.stability({ from: dev.solve(), shifts: [{ re: 0, im: 2 * Math.PI }] }).ok, true), (dev) => dev.stability({ from: dev.solve(), frequencies: [1] }), /^stability: frequencies \(Hz\) became shifts, in s⁻¹: a frequency f is the shift \{ re: 0, im: 2πf \}/],
  ['stability verdicts', (dev) => assert.ok(['stable', 'unstable', 'undecided'].includes(dev.stability({ from: dev.solve() }).verdict)), null, null],
  ['dev.branch({ terminal, to })', (dev) => assert.equal(dev.branch({ from: dev.solve(), terminal: 'right', to: 0.1 }).ok, true), (dev) => dev.branch({ terminal: 'right', to: 0.1 }), /^branch: from a steady state: from: dev\.solve\(…\)/],
  ['dev.solution()', (dev) => assert.ok(dev.solve().phi.length > 0), (dev) => dev.solution(), /^solution\(\) is the result itself in 2\.0 \(r\.phi, r\.terminals\)/],
  ['dev.solver.time', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9 }).time, 1e-9), (dev) => dev.solver.time, /^the device holds no time in 2\.0: r\.time, a result's clock/],
  ['dev.grid', (dev) => assert.ok(dev.x.length > 2), (dev) => dev.grid, /^dev\.grid became dev\.x \(node positions, m\) in 2\.0/],
  ['sol.current', (dev) => { const r = dev.solve({ V: { right: 0.3 } }); assert.ok(r.terminals.right.current > 0); }, (dev) => dev.solve({ V: { right: 0.3 } }).current, /^r\.current \(1\.x: the right contact's current toward \+x\) became r\.terminals\.right\.current, into the device: its negative/],
  ['sol.terminalVoltage', (dev) => { const r = dev.solve({ V: { right: 0.3 } }); assert.equal(r.terminals.right.V - r.terminals.left.V, 0.3); }, (dev) => dev.solve().terminalVoltage, /^r\.terminalVoltage became r\.terminals\.right\.V − r\.terminals\.left\.V/],
  ['sol.converged', (dev) => assert.equal(dev.solve().ok, true), (dev) => dev.solve().converged, /^r\.converged became r\.ok/],
  ['sol.contacts', null, (dev) => dev.solve().contacts, /^contacts became terminals, into the device/],
  ['trace.current, .voltage, .charge', (dev) => { const r = dev.advance({ from: dev.solve(), by: 1e-9, record: { every: 1e-9 } }); assert.equal(r.trace.terminals.right.current.length, 1); }, (dev) => dev.advance({ from: dev.solve(), by: 1e-9, record: { every: 1e-9 } }).trace.current, /^trace\.current \(1\.x: the right contact's, toward \+x\) became trace\.terminals\.right\.current, into the device: its negative/],
  ['trace.terminals[name].charge', (dev) => assert.equal(dev.advance({ from: dev.solve(), by: 1e-9, record: { every: 1e-9 } }).trace.terminals.right.passed.length, 1), (dev) => dev.advance({ from: dev.solve(), by: 1e-9, record: { every: 1e-9 } }).trace.terminals.right.charge, /^trace\.terminals\[name\]\.charge became \.passed in 2\.0/],
];

for (const [row, works, old, message] of ROWS) {
  test(`1.x ${row}`, () => {
    const dev = compile(def());
    if (works) works(dev);
    if (old) says(() => old(dev), message);
  });
}

test('1.x\'s exports: every one 2.0 retired is a stub that throws its rename; units and the constants stay', () => {
  for (const name of ['Device', 'build', 'layer', 'combine', 'alloy', 'recorder', 'injector', 'photogeneration', 'recombination']) assert.equal(typeof driftlet[name], 'function', name);
  assert.equal(driftlet.units.perCm3(1e6 * 6.02214076e23 / 1e6), 1e6);
  assert.equal(driftlet.FARADAY, 96485.33212331001);
  says(() => driftlet.build(), /^build\(\) became a plain definition in 2\.0/, 'KitError');
});

test('1.x\'s definition keys meet their 2.0 forms (each row in test2/api-definition.test.js)', () => {
  const salt = { T: 298.15, library: [aqueous(['Na+', 'Cl-'])], regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1 } }] };
  const { T, ...noT } = def();
  says(() => compile(noT), /^T: give the device's temperature in K/, 'DefinitionError');
  says(() => compile({ ...def(), version: 1 }), /^version: 1 is driftlet 1\.x's/, 'DefinitionError');
  says(() => compile({ ...def(), regions: [{ material: 'Si', length: 1e-6 }] }), /^regions\[0\]\.name: give each region a name/, 'DefinitionError');
  says(() => compile({ ...salt, contacts: { left: { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 }, right: { phi: 'neutral' } } }), /^contacts\.left\.phi: \{ type: 'capacitive', C \} became capacitance: \{ C, zeroCharge \} in 2\.0/, 'DefinitionError');
  says(() => compile({ ...salt, contacts: { left: { phi: 'neutral' } } }), /^contacts\.left\.phi: 'neutral' became 'uncharged' in 2\.0/, 'DefinitionError');
  says(() => compile({ ...salt, contacts: { left: { bath: { c: { 'Na+': 1, 'Cl-': 1 } } } } }), /^contacts\.left\.bath\.reference: give the bath's reference/, 'DefinitionError');
  says(() => compile({ ...def(), contacts: { left: ohmic(), right: { ...ohmic(), V: { t: [0, 1], values: [0, 1] } } } }), /^contacts\.right\.V: a waveform is a control in 2\.0, not part of the device/, 'DefinitionError');
  says(() => compile({ ...salt, ports: [{ name: 'p', region: 'cell' }] }), /^ports: in 2\.0 ports are an object keyed by name, like contacts/, 'DefinitionError');
  says(() => compile({ ...salt, ports: { p: { region: 'cell', from: 0, to: 1e-7 } } }), /^ports\.p\.from: a port's window is window: \[x0, x1\] in device x in 2\.0/, 'DefinitionError');
  says(() => compile({ ...def(), regions: [{ name: 'n', material: 'Si', length: 1e-6, grade: { 'e-': {} } }] }), /^regions\[0\]\.grade\.e-: grade's species moved under grade\.species in 2\.0/, 'DefinitionError');
  says(() => compile({ ...def(), T: 350 }), /^materials\.Si: its data are for 300 K and the device is at 350 K/, 'DefinitionError');
});

// Every 1.x rename on every verb, the advice followed: a renamed key names an option its own verb
// takes, and a key with no rename on a verb meets that verb's nearest option or none. (One table for
// five verbs sent impedance({ frequencies }) to stability's shifts and solve({ tol }) to advance's
// rtol: the facade review's F5. The rows above try each rename on its own verb only.)
test('1.x option renames, every key on every verb: each names an option that verb takes', () => {
  const dev = compile(def()), s = dev.solve();
  const verbs = {
    solve: (o) => dev.solve(o), advance: (o) => dev.advance({ from: s, by: 1e-9, ...o }), impedance: (o) => dev.impedance({ from: s, f: [1], ...o }),
    stability: (o) => dev.stability({ from: s, ...o }), branch: (o) => dev.branch({ from: s, to: 0.05, ...o }),
  };
  const keys = [...new Set(Object.values(OPTION_RENAMES).flatMap((t) => Object.keys(t)))];
  assert.ok(keys.length >= 12, keys.join(', '));
  const SAMPLE = { rtol: 1e-4, maxStep: 1e-10, initialStep: 1e-12, maxAttempts: 1000, maxSteps: 100, record: { every: 1e-9 }, terminal: 'right', omega: [1], shifts: [{ re: 0, im: 1 }] };
  // (an option a verb takes is never refused as not one: its value may still be refused, or clash)
  const takes = (verb, target) => {
    if (target === 'from' || target === 'by' || target === 'f') return; // (in every call above already)
    if (target === 'branch') { assert.equal(typeof dev.branch, 'function'); return; }
    const [top, inner] = target.split('.'), o = inner ? { numerics: { [inner]: SAMPLE[inner] ?? 1 } } : { [top]: SAMPLE[top] ?? 1 };
    try { verbs[verb](o); } catch (e) { assert.doesNotMatch(e.message, /is not (an|a numerics) option/, `${verb}: ${target}, followed: ${e.message}`); }
  };
  for (const verb of Object.keys(verbs)) {
    for (const k of keys) {
      let message = null;
      try { verbs[verb]({ [k]: 1 }); } catch (e) { assert.equal(e.name, 'CallError', `${verb}({ ${k} }): ${e.message}`); message = e.message; }
      assert.ok(message, `${verb}({ ${k} }) was taken`);
      const renamed = OPTION_RENAMES[verb]?.[k];
      if (renamed) {
        assert.ok(message.startsWith(`${verb}: ${renamed.say}`), `${verb}({ ${k} }): ${message}`);
        takes(verb, renamed.to);
      } else {
        assert.match(message, new RegExp(`^${verb}: "${k}" is not an option`), `${verb}({ ${k} }): ${message}`);
        const near = /did you mean ([\w.]+)\?/.exec(message)?.[1];
        if (near) takes(verb, near);
      }
    }
  }
});
