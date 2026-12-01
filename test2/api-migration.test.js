// The Stage 3 draft's migration table (§4) as tests: each 1.x call either works in its 2.0 form or
// throws a message naming that form. One row a case, in the table's order; the definition keys'
// rows are test2/api-definition.test.js's, the kit's test2/api-kit.test.js's, cross-referenced here.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as driftlet from '../src2/index.js';
import { OPTION_RENAMES } from '../src2/api.js';
import * as kit from '../src2/kit.js';
import { semiconductor, ohmic, bath, aqueous, metal, units, build, combine, alloy, recorder, injector, photogeneration, recombination, hodgkinHuxley } from '../src2/kit.js';
import { readFileSync, existsSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { dirname, join } from 'node:path';
import { axonDef } from './api-fixtures.js';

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
  for (const name of ['Device', 'DeviceError', 'SolverError', 'build', 'layer', 'combine', 'alloy', 'recorder', 'injector', 'photogeneration', 'recombination']) assert.equal(typeof driftlet[name], 'function', name);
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

// --- docs/migration.md, run. Its ```js 2.0 blocks run against src2 and its ```js 1.x blocks against
// src/ while src/ is 1.x (on `next` before the cutover; after it they're skipped, their numbers
// standing as 1.26.0 printed them), each after the setup block of its version above it, and a
// number after `// =>` is held to what its line prints (as test/docs.test.js does). Each message the
// page quotes as `CallError: …` (DefinitionError, ResultError, KitError) is one 2.0 throws at a 1.x
// spelling below, verbatim (up to a closing …), and each spelling below is quoted on the page; a row
// that says a feature is "2.0.0, not yet" or "2.x" is one 2.0 still refuses, so a piece that lands it
// is told to change the row.
const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const page = readFileSync(join(root, 'docs/migration.md'), 'utf8');
const oneX = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8')).version.startsWith('1.') && existsSync(join(root, 'src/device.js'));
const TREE = { '2.0': 'src2', '1.x': 'src' };
const local = (code, tree) => code.replaceAll(/from 'driftlet(?:\/(\w+))?'/g, (_, sub) => `from '${pathToFileURL(join(root, tree, `${sub ?? 'index'}.js`)).href}'`);
const run = (src) => import(`data:text/javascript;base64,${Buffer.from(src).toString('base64')}`);

async function runBlock(code, tree) {
  const printed = new Map();
  globalThis.__migrationLog = (i, ...a) => printed.set(i, `${printed.get(i) ?? ''}${a.map((v) => (typeof v === 'string' ? v : JSON.stringify(v))).join(' ')}\n`);
  const lines = code.split('\n');
  await run(local(lines.map((l, i) => l.replaceAll('console.log(', `__migrationLog(${i}, `)).join('\n'), tree));
  lines.forEach((l, i) => {
    const claim = /\/\/ => ?(.*)$/.exec(l)?.[1];
    if (claim === undefined) return;
    const items = claim.replace(/\([^)]*\)/g, '').split(/[:;]/)[0].split(',').map((x) => x.trim().replaceAll('−', '-')).filter(Boolean);
    assert.ok(items.length > 0, `"// =>" with nothing to check: ${l.trim()}`);
    const out = (printed.get(i) ?? '').replaceAll('−', '-');
    for (const item of items) assert.ok(out.includes(item), `the comment says ${item}, the line printed ${JSON.stringify(out.trim())}: ${l.trim()}`);
  });
}

const setups = {};
let blockNo = 0;
for (const m of page.matchAll(/```js (1\.x|2\.0)( setup)?\n([\s\S]*?)```/g)) {
  const [, version, setup, body] = m, k = ++blockNo, line = page.slice(0, m.index).split('\n').length;
  if (setup) setups[version] = body;
  const code = setup ? body : `${setups[version] ?? ''}\n${body}`;
  const skip = version === '1.x' && !oneX && 'src/ is 2.0 now: the 1.x blocks stand as 1.26.0 printed them';
  test(`docs/migration.md: block ${k} (${version}${setup ?? ''}, line ${line}) runs on ${version} and prints what its comments say`, { skip }, () => runBlock(code, TREE[version]));
}

// The page's quotes: `Name: message`, verbatim, or a prefix of one where it ends in …
const quotes = [...page.matchAll(/`((?:Call|Definition|Result|Kit)Error: [^`]+)`/g)].map((m) => m[1].replaceAll('\\|', '|'));
const quoteOf = (q, said) => (q.endsWith('…') ? said.startsWith(q.slice(0, -1)) : said === q);

// 1.x spellings 2.0 meets with a message the page quotes: [what, the call on 2.0]
const salt = (over = {}) => ({
  T: 298.15, library: [aqueous(['Na+', 'Cl-'])], regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1 } }],
  contacts: { left: bath({ 'Na+': 1, 'Cl-': 1 }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 1, 'Cl-': 1 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 2e-9, hmax: 2e-8 }, ...over,
});
const stepped = (dev) => dev.advance({ from: dev.solve(), by: 1e-12 });
const failed = (dev) => dev.solve({ from: dev.solve(), V: { right: 0.7 }, newtonOnly: true, numerics: { maxIterations: 1 } });
const SPELLINGS = [
  ['kit build()', () => build()], ['kit ohmic(0.5)', () => ohmic(0.5)], ["kit ohmic({ V: 0 }, ['e-'])", () => ohmic({ V: 0 }, ['e-'])],
  ["kit bath(c, 'Cl-')", () => bath({ 'Na+': 1, 'Cl-': 1 }, 'Cl-')], ['kit combine()', () => combine()], ['kit alloy()', () => alloy()],
  ['kit recorder()', () => recorder()], ['kit injector()', () => injector()], ['kit photogeneration()', () => photogeneration()], ['kit recombination()', () => recombination()],
  ['kit hodgkinHuxley({ inside })', () => hodgkinHuxley({ T: 300, inside: {}, outside: {} })],
  ['no T', () => { const { T, ...noT } = def(); compile(noT); }],
  ['a region with no name', () => compile({ ...def(), regions: [{ material: 'Si', length: 1e-6 }] })],
  ['version: 1', () => compile({ ...def(), version: 1 })],
  ["a material's data at another T", () => compile({ ...def(), T: 350 })],
  ['grade by species', () => compile({ ...def(), regions: [{ name: 'n', material: 'Si', length: 1e-6, grade: { 'e-': {} } }] })],
  ["phi: { type: 'capacitive', C }", () => compile(salt({ contacts: { left: { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 }, right: { phi: 'uncharged' } } }))],
  ["a contact's phi: 'neutral'", () => compile(salt({ contacts: { left: { phi: 'neutral' } } }))],
  ['a bath with no reference', () => compile(salt({ contacts: { left: { bath: { c: { 'Na+': 1, 'Cl-': 1 } } } } }))],
  ['a waveform on a contact', () => compile({ ...def(), contacts: { left: ohmic(), right: { ...ohmic(), V: { t: [0, 1], values: [0, 1] } } } })],
  ['ports as an array', () => compile(salt({ ports: [{ name: 'p', region: 'cell' }] }))],
  ["a port's from", () => compile(salt({ ports: { p: { region: 'cell', from: 0, to: 1e-7 } } }))],
  ['gates without gating', () => { const a = axonDef(); const { gating, ...face } = a.interfaces['out|in']; compile({ ...a, interfaces: { 'out|in': face } }); }],
  ['new Device(def)', () => new Device(def())],
  ['e instanceof DeviceError', () => new Error() instanceof driftlet.DeviceError], ['e instanceof SolverError', () => new Error() instanceof driftlet.SolverError], ['dev.set()', (dev) => dev.set({})],
  ["another device's state", (dev) => dev.edit({ 'regions/n/length': 2e-6 }).solve({ from: dev.solve() })],
  ['dev.solution()', (dev) => dev.solution()], ['dev.advance(tEnd)', (dev) => dev.advance(1e-9)], ['dev.step(dt)', (dev) => dev.step(1e-9)],
  ['advance tol', (dev) => dev.advance({ from: dev.solve(), by: 1e-9, tol: 1e-8 })],
  ['impedance(freqs, { terminal })', (dev) => dev.impedance([1], { terminal: 'right' })], ['impedance({ f }), no from', (dev) => dev.impedance({ f: [1] })],
  ['branch({ terminal, to }), no from', (dev) => dev.branch({ terminal: 'right', to: 0.1 })],
  ['dev.solver.time', (dev) => dev.solver.time], ['dev.grid', (dev) => dev.grid],
  ['solve tol', (dev) => dev.solve({ tol: 1e-8 })], ['solve continuation', (dev) => dev.solve({ continuation: true })], ['solve maxSteps', (dev) => dev.solve({ maxSteps: 10 })],
  ['advance dtMax', (dev) => dev.advance({ from: dev.solve(), by: 1e-9, dtMax: 1e-10 })], ['advance dt0', (dev) => dev.advance({ from: dev.solve(), by: 1e-9, dt0: 1e-12 })],
  ['advance maxSteps', (dev) => dev.advance({ from: dev.solve(), by: 1e-9, maxSteps: 10 })], ['advance probes', (dev) => dev.advance({ from: dev.solve(), by: 1e-9, probes: [] })],
  ['impedance frequencies', (dev) => dev.impedance({ from: dev.solve(), frequencies: [1] })], ['stability frequencies', (dev) => dev.stability({ from: dev.solve(), frequencies: [1] })],
  ['branch maxSteps', (dev) => dev.branch({ from: dev.solve(), to: 0.1, maxSteps: 10 })],
  ['sol.current', (dev) => dev.solve().current], ['sol.terminalVoltage', (dev) => dev.solve().terminalVoltage], ['sol.converged', (dev) => dev.solve().converged],
  ['sol.contacts', (dev) => dev.solve().contacts], ['a failed result\'s terminals', (dev) => failed(dev).terminals],
  ['advance with no record: trace', (dev) => stepped(dev).trace],
  ['trace.current', (dev) => dev.advance({ from: dev.solve(), by: 1e-12, record: { every: 1e-12 } }).trace.current],
  ['trace.terminals.right.charge', (dev) => dev.advance({ from: dev.solve(), by: 1e-12, record: { every: 1e-12 } }).trace.terminals.right.charge],
  ...['plates', 'steady', 'iterations', 'steps', 'history', 'T', 'conservation', 'flux', 'D', 'muStd'].map((k) => [`sol.${k}`, (dev) => dev.solve()[k]]),
];

test('docs/migration.md: each message it quotes is one 2.0 throws at a 1.x spelling, and each 1.x spelling here is quoted there', () => {
  const said = SPELLINGS.map(([what, call]) => {
    let message = null;
    try { call(compile(def())); } catch (e) { message = `${e.name}: ${e.message}`; }
    assert.ok(message, `${what}: 2.0 takes it now; its row in docs/migration.md is out of date`);
    return [what, message];
  });
  for (const q of quotes) assert.ok(said.some(([, m]) => quoteOf(q, m)), `docs/migration.md quotes "${q}", which no 1.x spelling here meets: ${said.map(([w, m]) => `\n  ${w}: ${m}`).join('')}`);
  for (const [what, m] of said) assert.ok(quotes.some((q) => quoteOf(q, m)), `${what} meets "${m}", which docs/migration.md doesn't quote`);
});

test('every field of a 1.x solution reads its 2.0 form or throws one: none reads undefined', () => {
  // (1.x 1.26.0's Solution, src/types.js; advance's done and trace aside, which a solve's never had)
  const FIELDS = ['x', 'region', 'species', 'regions', 'phi', 'c', 'mu', 'muStd', 'V', 'Vstd', 'T', 'geometry', 'time', 'steady', 'converged', 'iterations', 'steps', 'substeps', 'history',
    'flux', 'D', 'contacts', 'plates', 'current', 'ports', 'terminalVoltage', 'terminals', 'interfaces', 'bulkReactions', 'charge', 'warnings', 'conservation', 'rejected'];
  const dev = compile(def()), r = dev.solve();
  for (const k of FIELDS) {
    let v;
    try { v = r[k]; } catch (e) { assert.equal(e.name, 'ResultError', `${k}: ${e.message}`); assert.match(e.message, /became|in 2\.0|2\.x/, k); continue; }
    assert.notEqual(v, undefined, `r.${k} reads undefined on 2.0: give it a retired getter (src2/api.js RETIRED_READS) and a row in docs/migration.md`);
  }
  // (each name the page's readouts table gives as a dev.definition field is one)
  for (const k of ['T', 'species', 'regions']) assert.notEqual(dev.definition[k], undefined, k);
  assert.ok(Object.keys(JSON.parse(JSON.stringify(r))).every((k) => !FIELDS.includes(k) || ['x', 'region', 'phi', 'c', 'mu', 'V', 'Vstd', 'time', 'terminals', 'interfaces', 'ports', 'bulkReactions', 'warnings'].includes(k)), 'a retired getter is enumerable');
});

// Rows for 1.x features 2.0 doesn't have yet: [the row's first cell on the page (a substring), its
// status, a call that 2.0 still refuses, what the refusal names]. When one lands, its call stops
// throwing and this test names the row to change.
const electrode = (face = {}) => ({
  T: 298.15, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
  interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }], ...face } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 10e-9, hmax: 2e-6 },
});
const NOT_YET = '**2.0.0, not yet**', LATER = '**2.x**';
const PENDING = [
  ["a face's `phi: 'neutral'` (a Donnan face)", NOT_YET, () => compile({ ...def(), interfaces: { 'n|p': { phi: 'neutral' } } }), /phi/],
  ["a face's `sheetCharge`", LATER, () => compile({ ...def(), interfaces: { 'n|p': { sheetCharge: 1e-3 } } }), /sheetCharge/],
  ["a face's `surface`", NOT_YET, () => compile(electrode({ surface: { A: { mu0: 0, capacity: 1e-5, theta0: 0.5 } } })), /surface/],
  ['links at a pinned face', NOT_YET, () => compile({ ...def(), interfaces: { 'n|p': { species: { 'e-': { type: 'conductance', G: 1 } } } } }), /'equilibrium' and 'blocked'/],
  ['a face reaction at a non-conductor face', NOT_YET, () => { const a = axonDef(); compile({ ...a, interfaces: { 'out|in': { ...a.interfaces['out|in'], reactions: [{ equation: 'K+(left) = K+(right)', k0: 1 }] } } }); }, /reactions/],
  ['interface SRH', NOT_YET, () => compile({ ...def(), interfaces: { 'n|p': { reactions: [{ equation: 'e-(left) + h+(right) = 0', srh: { vn: 1, vp: 1 } }] } } }), /reactions/],
  ["`lambda` (Marcus–Hush–Chidsey)", NOT_YET, () => compile(electrode({ reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10, lambda: units.eV(0.5) }] })), /lambda/],
  ["a reaction's `vmax`, `K`", '**dropped**', () => compile(electrode({ reactions: [{ equation: 'Fe3+ + e- = Fe2+', vmax: 1e-6, K: { 'Fe3+': 1 } }] })), /vmax/],
  ["a reaction's `fixed` participants", NOT_YET, () => compile({ ...def(), bulkReactions: [{ equation: 'photon = e- + h+', fixed: { photon: 0 }, kf: { Si: 1 } }] }), /fixed|photon/],
  ["a bulk reaction's `kf` as a profile", LATER, () => compile({ ...def(), bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: { x: [0, 2e-6], values: [1e8, 1e8] } } }] }), /profile/],
  ["a contact's `bath` of another material", NOT_YET, () => compile(salt({ contacts: { left: { V: 0, bath: { c: { 'Na+': 1, 'Cl-': 1 }, reference: 'Cl-', material: 'water' } } } })), /material/],
  ['contact links `conductance`, `exchange`, `velocity`', NOT_YET, () => compile({ ...def(), contacts: { left: ohmic({ V: 0 }), right: { V: 0, terminal: 'h+', phi: 'bulk', species: { 'h+': { type: 'equilibrium', offset: 0 }, 'e-': { type: 'velocity', S: 1e3 } } } } }), /'equilibrium' and 'blocked'/],
  ["a port's window of no width", LATER, () => compile(salt({ ports: { p: { region: 'cell', window: [5e-7, 5e-7], capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 } } })), /window|width/],
  ["a port's `area` as a profile", LATER, () => compile(salt({ ports: { p: { region: 'cell', window: [2e-7, 8e-7], area: { x: [0, 1e-6], values: [1e6, 1e6] }, capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 } } })), /area|profile/],
  ['custom statistics', LATER, () => { const s = salt(); compile({ ...s, library: undefined, species: s.library[0].species, materials: { water: { ...s.library[0].materials.water, statistics: [{ type: 'custom', evaluate: () => 0 }] } } }); }, /extensions/],
  ['solve `budgetMs`', NOT_YET, (dev) => dev.solve({ budgetMs: 10 }), /budgetMs/],
  ['advance `budgetMs`', NOT_YET, (dev) => dev.advance({ from: dev.solve(), by: 1e-9, budgetMs: 10 }), /budgetMs/],
  ['`trace.probes`', NOT_YET, (dev) => dev.advance({ from: dev.solve(), by: 1e-9, record: { every: 1e-9, probes: [] } }), /probes/],
  ['impedance `profiles`', LATER, (dev) => dev.impedance({ from: dev.solve(), f: [1], profiles: true }), /profiles/],
  ['stability `profiles`', LATER, (dev) => dev.stability({ from: dev.solve(), profiles: true }), /profiles/],
  ...[['`half`, `level`', ['half', 'level']], ['`trap`', ['trap']], ['`ghkCurrent`, `henderson`, `planck`', ['ghkCurrent', 'henderson', 'planck']],
    ['`vacuumLevel`, `vacuumDipole`, `vacuumZeroCharge`', ['vacuumLevel', 'vacuumDipole', 'vacuumZeroCharge']], ['`describe(def)`, `unitWarnings`', ['describe', 'unitWarnings']],
    ['`check(dev, sol)`', ['check']], ['`traces`, `speciesRole`, `typeset`', ['traces', 'speciesRole', 'typeset']], ['`particles`, `polarization`', ['particles', 'polarization']],
    ['`live(def, { onsolution })`', ['live']], ['`perovskiteCell`, `PEROVSKITE_SCANS`, `hysteresis`', ['perovskiteCell', 'PEROVSKITE_SCANS', 'hysteresis']]]
    .map(([row, names]) => [row, NOT_YET, () => { const there = names.filter((n) => kit[n] !== undefined); if (!there.length) throw new Error(`not in src2/kit.js: ${names.join(', ')}`); }, /not in src2\/kit\.js/]),
  ...[['`driftlet/plot`', 'plot.js'], ['`driftlet/worker`', 'worker.js']].map(([row, file]) => [row, NOT_YET, () => { if (!existsSync(join(root, 'src2', file))) throw new Error(`no src2/${file}`); }, /no src2/]),
];
const rows = page.split('\n').filter((l) => l.startsWith('| '));
for (const [row, status, call, names] of PENDING) {
  test(`docs/migration.md: ${row} is ${status.replaceAll('*', '')}, and 2.0 still refuses it`, () => {
    assert.ok(rows.some((l) => l.includes(row) && l.includes(status)), `no row of docs/migration.md holds ${row} as ${status}`);
    assert.throws(() => call(compile(def())), (e) => { assert.match(e.message, names, `${row}: refused for another reason: ${e.message}`); return true; }, `${row}: 2.0 takes it now, so its row in docs/migration.md ("${status}") is out of date`);
  });
}
