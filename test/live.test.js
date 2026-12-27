// The kit's live() (src/live.js): changes made while a step runs taken together and solved once, warm
// from the last good state with no recompile, a cold solve where the warm one fails, the last good
// result held through every failure, advance frames under a budget, and the same results from a
// worker. 1.x's test/live.test.js and test/round5-live.test.js, ported; the check is the device
// itself: each answer equals a direct solve of the same definition at the same drive.
//
// 2.0 differs from 1.x on purpose: set() takes controls (a drive is a call's control, not a definition
// patch), a hardware change is edit(patch), a whole definition define(def); there is no ramp (a 2.0
// solve ramps and continues by itself, so a change the warm solve can't reach is solved cold:
// maxRamp is refused), and onsolution is onresult. 1.x's tests of the ramp's in-between definitions
// and of a kit contact's whole-mark across merges have no 2.0 subject: an edit replaces a path whole.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { CompiledDevice } from '../src/api.js';
import { live, aqueous, bath, AgAgCl, units, KitError, semiconductor, metal, ohmic, statusLine } from '../src/kit.js';
import { nodeWorker, diode } from './worker-fixtures.js';
import { saltDef, saltTau } from './api-fixtures.js';
import { batteryParticle } from './host-fixtures.js';
import { coded } from '../src/plain-words.js';
import { problems } from './page-words.js';
import { FARADAY, GAS_CONSTANT, EPS0 } from '../src/constants.js';

// (a promise that never settles fails the test, its timer cleared when it does settle)
const within = (p, ms = 60000) => {
  let timer;
  return Promise.race([p, new Promise((_, reject) => { timer = setTimeout(() => reject(new Error('hung')), ms); })]).finally(() => clearTimeout(timer));
};
const near = (a, b, tol, what) => assert.ok(Math.abs(a / b - 1) < tol, `${what}: ${a} against ${b}`);
// the next n solves (here, on this thread) made to fail, as a harder change would
const failing = (t, n, when = () => true) => {
  const real = CompiledDevice.prototype.solve;
  let left = n;
  t.mock.method(CompiledDevice.prototype, 'solve', function (...a) {
    const r = real.apply(this, a);
    if (left > 0 && when(a[0] ?? {})) { left--; return { ...r, ok: false, reason: 'made to fail' }; }
    return r;
  });
};

test('changes made during a solve are taken together and solved once, warm, with no recompile, and match a direct solve', async () => {
  for (const worker of [false, nodeWorker]) {
    const seen = [];
    const dev = live(diode(), { worker, onresult: (r, info) => seen.push([r.terminals.right.V, info.start]) });
    try {
      const promises = [];
      for (let k = 1; k <= 10; k++) promises.push(dev.set({ V: { right: 0.04 * k } }));
      const results = await within(Promise.all(promises));
      // the first solve (the definition's own, cold) was under way; the ten changes made one more, warm
      assert.deepEqual(seen, [[0, 'cold'], [0.4, 'from']], `worker ${!!worker}`);
      for (const r of results) assert.equal(r.result, results[9].result);
      const direct = compile(diode(0.4)).solve();
      near(results[9].result.terminals.right.current, direct.terminals.right.current, 1e-9, 'the current');
      assert.equal(dev.result, results[9].result);
      // a control change keeps the device: no recompile
      const device = dev.device, next = await within(dev.set({ V: { right: 0.35 } }));
      assert.equal(dev.device, device, 'the same device');
      assert.equal(next.info.start, 'from');
      assert.equal(next.result.start, 'from');
      assert.ok(next.result.diagnostics.iterations <= 10, `${next.result.diagnostics.iterations} Newton iterations from the last state`);
    } finally {
      dev.close();
    }
  }
});

test('a change the warm solve fails is solved cold; an invalid one keeps the last good result', async (t) => {
  const dev = live(diode());
  await within(dev.ready);
  failing(t, 1, (o) => o.from !== undefined);
  const jumped = await within(dev.set({ V: { right: 0.6 } }));
  assert.ok(!jumped.info.failed && jumped.info.start === 'cold', JSON.stringify(jumped.info));
  near(jumped.result.terminals.right.current, compile(diode(0.6)).solve().terminals.right.current, 1e-9, 'cold at the new drive');
  const bad = await within(dev.set({ V: { right: 'high' } }));
  assert.ok(bad.info.failed && /V\.right is a number/.test(bad.info.error), JSON.stringify(bad.info));
  assert.equal(bad.result, jumped.result);
  const next = await within(dev.set({ V: { right: 0.5 } }));
  assert.ok(!next.info.failed && next.info.start === 'from' && next.result.ok);
  // both failing: the last good result, failed, with both reasons
  failing(t, 2);
  const lost = await within(dev.set({ V: { right: 0.55 } }));
  assert.ok(lost.info.failed && /made to fail$/.test(lost.info.reason) && /made to fail; and from cold, the same/.test(lost.info.detail), JSON.stringify(lost.info));
  assert.equal(lost.result, next.result);
  dev.close();
});

// A failure reaches the one callback a copied recipe uses: onresult is called on a failed change too,
// with the last good result and info { failed: true, reason }, so a page that listens only on onresult
// sees it (it redraws the last good result, and says why where it reads info.failed). Until 5 Dec 2026
// onresult was skipped on a failure, and a slider page that read only onresult showed nothing at all,
// not even in the console: AGENTS.md's second-worst failure, one that never reaches the page.
test('a failed change calls onresult with the last good result and info { failed: true, reason }', async (t) => {
  const seen = [];
  const dev = live(diode(), { onresult: (r, info) => seen.push([r, info]) });
  const good = await within(dev.ready);
  assert.equal(seen.length, 1);
  // both the warm solve and the cold one fail: the last good result, failed, with both reasons
  failing(t, 2);
  const lost = await within(dev.set({ V: { right: 0.55 } }));
  assert.ok(lost.info.failed, JSON.stringify(lost.info));
  assert.equal(seen.length, 2, 'onresult was called on the failure');
  const [r, info] = seen[1];
  assert.equal(r, good.result, 'with the last good result');
  assert.equal(info.failed, true);
  assert.match(info.reason, /made to fail$/);
  assert.match(info.detail, /made to fail; and from cold, the same/);
  t.mock.restoreAll();
  // a change refused alone (no solve made): its error is the reason too
  const bad = await within(dev.set({ V: { right: 'high' } }));
  assert.ok(bad.info.failed);
  assert.equal(seen.length, 3);
  assert.equal(seen[2][0], good.result);
  assert.ok(seen[2][1].failed && /V\.right is a number/.test(seen[2][1].reason), JSON.stringify(seen[2][1]));
  // and the next good change, as before
  const ok = await within(dev.set({ V: { right: 0.2 } }));
  assert.ok(!ok.info.failed && seen.length === 4 && seen[3][0] === ok.result && seen[3][1].failed === false);
  dev.close();
});

test('an invalid definition reports its error instead of a result', async () => {
  for (const worker of [false, nodeWorker]) {
    const dev = live({ ...diode(), T: undefined }, { worker });
    const r = await within(dev.ready);
    assert.equal(r.result, null);
    assert.ok(r.info.failed && /DefinitionError: .*\bT\b/.test(r.info.error), JSON.stringify(r.info));
    const after = await within(dev.set({ V: { right: 0.1 } }));
    assert.ok(after.info.failed && /DefinitionError/.test(after.info.error));
    dev.close();
  }
});

test('in a worker, the same results to the last bit', async () => {
  const there = live(diode(), { worker: nodeWorker }), here = live(diode());
  try {
    for (const V of [0.2, 0.5]) {
      const [a, b] = await within(Promise.all([there.set({ V: { right: V } }), here.set({ V: { right: V } })]));
      assert.deepStrictEqual(structuredClone(a.result), structuredClone(b.result));
    }
    const [a, b] = await within(Promise.all([there.edit({ 'regions/p/acceptors': units.perCm3(3e16) }), here.edit({ 'regions/p/acceptors': units.perCm3(3e16) })]));
    assert.equal(a.info.start, 'carried');
    assert.deepStrictEqual(structuredClone(a.result), structuredClone(b.result));
  } finally {
    there.close();
  }
});

// (1.x's: a contact the kit wrote replaced the old one whole; posted to a worker, a bath swapped from
// Ag/AgCl to bare Cl⁻ kept its 1.14 V offset there. In 2.0 an edit replaces its path whole by design.)
test('an edit replaces a contact whole, in a worker as here: a Cl⁻ concentration cell reads its Nernst voltage', async () => {
  const def = {
    version: 2, T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })],
    regions: [{ name: 'water', material: 'water', length: 100e-6 }],
    contacts: { left: bath({ 'K+': 100, 'Cl-': 100 }, { reference: AgAgCl, V: 0 }), right: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', I: 0 }) },
    grid: { hmin: 1e-6, hmax: 5e-6 },
  };
  const there = live(def, { worker: nodeWorker }), here = live(def);
  const swap = { 'contacts/left': bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }) };
  try {
    const [a, b] = await within(Promise.all([there.edit(swap), here.edit(swap)]));
    assert.ok(!a.info.failed && !b.info.failed, JSON.stringify([a.info, b.info]));
    // two Cl⁻ electrodes in 100 and 10 mM KCl, with the junction between them: the Cl⁻ levels' step,
    // V_T ln 10 less the diffusion potential's share, (2t₊)·V_T ln 10 with t₊ = D₊/(D₊ + D₋)
    const VT = (8.314462618 * 298.15) / 96485.33212, Dp = 1.957e-9, Dm = 2.032e-9;
    assert.ok(Math.abs(b.result.terminals.right.V - ((2 * Dp) / (Dp + Dm)) * VT * Math.log(10)) < 2e-4, `here ${b.result.terminals.right.V}`);
    assert.equal(a.result.terminals.right.V, b.result.terminals.right.V);
  } finally {
    there.close();
  }
});

test('a change the device refuses is refused alone, and the device carries on', async () => {
  const dev = live(diode());
  await within(dev.ready);
  // an edit compile refuses (a region with no length), a drive on no terminal, a 1.x definition patch
  const [bad, nowhere, patch, good] = await within(Promise.all([
    dev.edit({ 'regions/n/length': -1 }), dev.set({ V: { top: 0.1 } }), dev.set({ contacts: { right: { V: 0.2 } } }), dev.set({ V: { right: 0.3 } }),
  ]));
  assert.ok(bad.info.failed && /length/.test(bad.info.error), JSON.stringify(bad.info));
  assert.ok(nowhere.info.failed && /no terminal "top"/.test(nowhere.info.error), JSON.stringify(nowhere.info));
  assert.ok(patch.info.failed && /live\.set takes controls in 2\.0 .*live\.edit\(patch\)/.test(patch.info.error), JSON.stringify(patch.info));
  assert.ok(!good.info.failed && good.result.terminals.right.V === 0.3, JSON.stringify(good.info));
  for (const r of [bad, nowhere, patch]) assert.equal(r.result, good.result);
  // (each says its reason as every failure does, its own error, though the batch's solve succeeded)
  for (const r of [bad, nowhere, patch]) assert.equal(r.info.reason, r.info.error, JSON.stringify(r.info));
  near(good.result.terminals.right.current, compile(diode(0.3)).solve().terminals.right.current, 1e-9, 'the valid change, solved as if alone');
  dev.close();
});

test('a change refused among others that are solved is told to onresult too, after their answer: once each, and the status line keeps it', async () => {
  for (const worker of [false, nodeWorker]) {
    const seen = [], dev = live(diode(), { worker, onresult: (r, info) => seen.push({ V: r.terminals.right.V, info, line: statusLine(info) }) });
    try {
      await within(dev.ready);
      const busy = dev.set({ V: { right: 0.05 } }); // (the rest wait for it, and are one batch on either thread)
      const all = await within(Promise.all([dev.set({ V: { top: 0.1 } }), dev.edit({ 'regions/n/length': -1 }), dev.set({ V: { right: 0.3 } }), dev.set({ V: { top: 0.1 } })]));
      await within(busy);
      assert.deepEqual(all.map(({ info }) => info.failed), [true, true, false, true]);
      const told = seen.slice(-3);
      assert.deepEqual(told.map(({ V, info }) => [V, info.failed]), [[0.3, false], [0.3, true], [0.3, true]], JSON.stringify(seen.map((q) => q.info)));
      assert.match(told[1].info.error, /no terminal "top"/);
      assert.match(told[2].info.error, /length/);
      assert.ok(told.slice(1).every(({ info, line }) => info.reason === info.error && info.code === undefined && line.startsWith('A mistake in this page')), JSON.stringify(told));
      // (and the next good answer clears it, but for the edit, which that answer is still without: until the page edits there again)
      await within(dev.set({ V: { right: 0.2 } }));
      assert.equal(seen.at(-1).line, "This doesn't show a change that was refused before: a new value of 'regions/n/length'. (live.left-out)");
      await within(dev.edit({ 'regions/n/length': 1e-6 }));
      assert.equal(seen.at(-1).line, '');
    } finally { dev.close(); }
  }
});

// live() closed the old device's Worker when a definition replaced it: given a Worker itself, not what starts one, that was
// the new device's too, and every call after waited for good.
// (a cell whose salt runs out past some current: ten times the salt and it carries it. A refusal's line was gone at the next slider's
// answer, which stood at the old current with nothing said; and in a Worker a reset's two calls were two steps, the first of them refused)
test('an answer that leaves out a change refused before says so, until it is asked for again; what a page asks for in one go is one step', async () => {
  // (a closed salt between electrodes reversible to its cation: at most 4FDc/L passes, 154 A/m² here)
  const D = 'materials/liquid/species/Li+/D', salt = (f) => ({ [D]: f * 4e-11, 'materials/liquid/species/X-/D': f * 8e-11 }), end = { V: 0, terminal: 'Li+', phi: 'bulk', species: { 'Li+': { type: 'equilibrium', offset: 0 } } };
  const cell = { T: 298.15, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }], materials: { liquid: { epsr: 0, species: { 'Li+': { D: 4e-11, mu0: 0 }, 'X-': { D: 8e-11, mu0: 0 } } } },
    regions: [{ name: 'liquid', material: 'liquid', length: 1e-4, c0: { 'Li+': 1000, 'X-': 1000 } }], contacts: { left: end, right: end }, grid: { hmin: 1e-6, hmax: 4e-6 } };
  for (const worker of [false, nodeWorker]) {
    const dev = live(cell, { worker }), codes = ({ info }) => (info.warnings ?? []).filter((w) => w.code === 'live.left-out');
    try {
      await within(dev.ready);
      const far = await within(dev.set({ I: { right: 2000 } }));
      assert.ok(far.info.failed && far.info.code === 'limit.depleted', JSON.stringify(far.info));
      const other = await within(dev.edit(salt(1.1))), [w] = codes(other);
      assert.ok(!other.info.failed && Math.abs(other.result.terminals.right.current) < 1e-6);
      assert.match(w.message, /a current of 2000 at the 'right' terminal/);
      assert.deepEqual(problems({ ...w, message: coded(w.message, w.code) }), []);
      assert.match(statusLine(other.info), /refused before.*\(live\.left-out\)$/);
      // (the slider put back, with a call: nothing is left out)
      assert.deepEqual(codes(await within(dev.set({ I: { right: 0 } }))), []);
      // (nor is an edit, refused beside a current, to what was there already)
      assert.ok((await within(Promise.all([dev.set({ I: { right: 2000 } }), dev.edit(salt(1.1))])))[1].info.failed);
      assert.deepEqual(codes(await within(dev.set({ I: { right: 5 } }))), []);
      // an edit refused at a current it can't carry, and the current then moved
      await within(dev.set({ I: { right: 100 } }));
      assert.ok((await within(dev.edit(salt(0.1)))).info.failed);
      const moved = await within(dev.set({ I: { right: 90 } }));
      assert.match(codes(moved)[0].message, new RegExp(`a new value of '${D.replace('+', '\\+')}', and 1 more\\.`));
      // and the two sliders set in one go, where either alone is refused
      const both = await within(Promise.all([dev.set({ I: { right: 2000 } }), dev.edit(salt(1e3))]));
      for (const q of both) { assert.ok(!q.info.failed, q.info.reason); assert.deepEqual(codes(q), []); assert.ok(Math.abs(q.result.terminals.right.current - 2000) < 1e-3); }
    } finally { dev.close(); }
  }
});

// (the definition's own refusals, which are told as the page's mistakes: a temperature its data don't reach, a length that leaves a port outside.
// The call said so, and the next slider's answer, or the next frame, drew the old device with nothing said)
test('an edit its definition refuses, or a whole definition refused, is missing from every answer after it, a frame too, and each says so until the page asks there again', async () => {
  // a neutral film of electrons, 100 S/m (F²Dn/RT, its D kept at another T), between a pad 5 µm wide at each end: J = σV over the gap
  const L = 20e-6, T = 300, pad = (window, V) => ({ region: 'film', window, V, terminal: 'e-', species: { 'e-': 'equilibrium' } }), D = (100 * GAS_CONSTANT * T) / FARADAY ** 2 / 100;
  const film = { T, species: [{ name: 'e-', z: -1, cRef: 100 }], materials: { film: { epsr: 0, species: { 'e-': { D, mu0: 0 } } } }, regions: [{ name: 'film', material: 'film', length: L, fixedCharge: FARADAY * 100 }],
    ports: { source: pad([0, 5e-6], 0), drain: pad([L - 5e-6, L], 0.01) }, grid: { hmin: 1e-7, hmax: 1e-6 } };
  const length = 'regions/film/length', window = 'ports/drain/window', ohm = (V, gap, at = T) => (100 * T * V) / (at * gap), J = (q) => q.result.terminals.drain.current, line = (q) => statusLine(q.info);
  const without = (path) => `This doesn't show a change that was refused before: a new value of '${path}'. (live.left-out)`;
  for (const worker of [false, nodeWorker]) {
    const dev = live(film, { worker });
    try {
      assert.equal(line(await within(dev.ready)), '');
      const shorter = await within(dev.edit({ [length]: 12e-6 }));
      assert.ok(shorter.info.failed && /window/.test(shorter.info.reason), JSON.stringify(shorter.info));
      const moved = await within(dev.set({ V: { drain: 0.02 } }));
      near(J(moved), ohm(0.02, L - 10e-6), 1e-6, "the old length's, by Ohm's law"); assert.equal(line(moved), without(length));
      assert.equal(line(await within(dev.edit({ T: 301 }))), without(length), 'another edit');
      assert.equal(line(await within(dev.advance({ by: 1e-9 }))), without(length), 'a frame');
      // both in one go, and then each alone put back
      const both = await within(Promise.all([dev.edit({ [length]: 12e-6 }), dev.edit({ [window]: [7e-6, 12e-6] })]));
      for (const q of both) { assert.equal(line(q), ''); near(J(q), ohm(0.02, 2e-6, 301), 1e-6, 'the new length'); }
      assert.ok((await within(dev.edit({ [window]: [8e-6, 13e-6] }))).info.failed);
      assert.equal(line(await within(dev.set({ V: { drain: 0.01 } }))), without(window));
      assert.equal(line(await within(dev.edit({ [window]: [7e-6, 12e-6] }))), '', 'put back');
      // a whole definition refused is missing likewise, whatever was refused before it, and a good one clears both
      assert.ok((await within(dev.edit({ [length]: -1 }))).info.failed);
      assert.ok((await within(dev.define({ ...film, regions: [] }))).info.failed);
      for (const next of [() => dev.set({ V: { drain: 0.02 } }), () => dev.edit({ T: 302 }), () => dev.advance({ by: 1e-9 })]) assert.equal(line(await within(next())), "This doesn't show a change that was refused before: a new definition. (live.left-out)");
      assert.equal(line(await within(dev.define(film))), ''); assert.equal(line(await within(dev.set({ V: { drain: 0.02 } }))), '');
    } finally { dev.close(); }
  }
});

test('a Worker given as itself runs one definition after another, a refused one too, and ends with close()', async () => {
  const w = nodeWorker(), ended = [], dev = live({ ...diode(), regions: [] }, { worker: { addEventListener: w.addEventListener, postMessage: w.postMessage, terminate: () => { ended.push(1); return w.terminate(); } } });
  try {
    assert.ok((await within(dev.ready)).info.failed);
    for (const V of [0.1, 0.2]) {
      const defined = await within(dev.define(diode(V)), 10000);
      assert.ok(!defined.info.failed && defined.info.worker, JSON.stringify(defined.info));
      const old = dev.device, set = await within(dev.set({ V: { right: 0.3 } }), 10000), edited = await within(dev.edit({ 'regions/n/length': 2e-6 }), 10000);
      assert.equal(set.result.terminals.right.current, compile(diode(V)).solve({ from: compile(diode(V)).solve(), V: { right: 0.3 } }).terminals.right.current);
      assert.equal(edited.info.start, 'carried', JSON.stringify(edited.info));
      await assert.rejects(old.solve(), /released/, "a replaced device is the Worker's no more");
    }
    const bad = await within(dev.define({ ...diode(), regions: [] }), 10000), after = await within(dev.set({ V: { right: 0.1 } }), 10000);
    assert.ok(bad.info.failed && !after.info.failed && after.result.terminals.right.V === 0.1, JSON.stringify(after.info));
    assert.equal(ended.length, 0);
  } finally { dev.close(); }
  assert.equal(ended.length, 1);
});

// A frame carried onto an edited device is what the page shows until the next one runs: its warnings went with it, so that
// a slider moved on a paused run cleared the status line.
test('a paused run edited keeps its warnings: what the model misses at its state, now of the edited device, and what was said of the run', async () => {
  // (cells of 50 nm in a junction of 13 nm Debye length: grid.debye. A budget of one attempt a frame, each asking 1 µs more: advance.behind)
  const coarse = { ...diode(), grid: { hmin: 5e-8, hmax: 1e-7 } }, said = (r) => r.warnings.filter((w) => !w.note).map((w) => w.code);
  for (const worker of [false, nodeWorker]) {
    const dev = live(coarse, { worker, promise: false, budgetMs: 0 });
    try {
      await within(dev.ready);
      let r;
      for (let k = 0; k < 14; k++) ({ result: r } = await within(dev.advance({ to: 1e-6 * (k + 1), V: { right: 0.4 } })));
      assert.ok(['grid.debye', 'advance.behind'].every((c) => said(r).includes(c)), said(r).join());
      for (const L of [1.1e-6, 1.2e-6]) {
        const { result, info } = await within(dev.edit({ 'regions/n/length': L }));
        assert.equal(info.start, 'carried', JSON.stringify(info));
        assert.ok(said(r).every((c) => said(result).includes(c)), `${said(result)}, where the frame said ${said(r)}`);
        for (const line of statusLine(r).split(' · ').filter((q) => !/grid\.debye/.test(q))) assert.ok(statusLine(info).includes(line), statusLine(info));
      }
      // (an edit that takes the cause away takes the warning: a thousandth of the doping, its Debye length 400 nm)
      const { result } = await within(dev.edit({ 'regions/n/donors': units.perCm3(1e14), 'regions/p/acceptors': units.perCm3(1e13) }));
      assert.ok(!said(result).includes('grid.debye') && said(result).includes('advance.behind'), said(result).join());
      // (and the count goes on: the next late frame says so at once)
      assert.ok(said((await within(dev.advance({ to: 2e-5 }))).result).includes('advance.behind'));
    } finally { dev.close(); }
  }
});

test('a failed change of drive is rolled back exactly: no leftover I', async () => {
  const dev = live(diode());
  await within(dev.ready);
  const huge = await within(dev.set({ I: { right: -1e12 } })); // (reverse, far past what passes)
  assert.ok(huge.info.failed, JSON.stringify(huge.info));
  // (a change of another terminal solves without the failed I: the drive is only what was answered)
  const other = await within(dev.set({ V: { left: 0 } }));
  assert.ok(!other.info.failed && other.result.terminals.right.V === 0, JSON.stringify(other.info));
  const back = await within(dev.set({ V: { right: 0.2 } }));
  assert.ok(!back.info.failed);
  near(back.result.terminals.right.current, compile(diode(0.2)).solve().terminals.right.current, 1e-9, 'held at V again');
  // a held current that passes, then V again: the I is dropped where V is named
  const I = back.result.terminals.right.current;
  const held = await within(dev.set({ I: { right: 2 * I } }));
  assert.ok(!held.info.failed && held.result.terminals.right.V > 0.2, JSON.stringify(held.info));
  const again = await within(dev.set({ V: { right: 0.1 } }));
  assert.ok(!again.info.failed && again.result.terminals.right.V === 0.1);
  dev.close();
});

test("an onresult that throws is reported and doesn't stop the device; set() copies its controls when given", async (t) => {
  let calls = 0;
  const uncaught = [];
  const saved = globalThis.reportError;
  globalThis.reportError = (e) => uncaught.push(e.message);
  t.after(() => { globalThis.reportError = saved; });
  const dev = live(diode(), { onresult() { if (++calls === 1) throw new Error('drawing failed'); } });
  await within(dev.ready);
  const controls = { V: { right: 0.1 } }, p = dev.set(controls);
  controls.V.right = 0.2; // (edited while it waited)
  assert.equal((await within(p)).result.terminals.right.V, 0.1);
  assert.deepEqual(uncaught, ['drawing failed']);
  assert.equal(calls, 2);
  dev.close();
});

test('when nothing has converged, ready and onresult get no result, not the failed try (onresult with null, failed, its reason)', async (t) => {
  failing(t, Infinity);
  const seen = [];
  const dev = live(diode(), { onresult: (r, info) => seen.push([r, info.failed, info.reason]) });
  const r = await within(dev.ready);
  assert.equal(r.result, null);
  assert.ok(r.info.failed && r.info.reason === 'made to fail', JSON.stringify(r.info));
  assert.equal(dev.result, null);
  assert.deepEqual(seen, [[null, true, 'made to fail']]);
  // and a set() after it is solved cold (there is no last state to start from)
  t.mock.restoreAll();
  const s = await within(dev.set({ V: { right: 0.1 } }));
  assert.ok(!s.info.failed && s.info.start === 'cold', JSON.stringify(s.info));
  dev.close();
});

test("in a worker, a change that can't be posted is refused alone, and the others made with it are solved", async () => {
  const dev = live(diode(), { worker: nodeWorker });
  try {
    await within(dev.ready);
    const busy = dev.set({ V: { right: 0.004 } }); // (under way; the next two wait and go together)
    const valid = dev.set({ V: { right: 0.01 } });
    const fn = dev.edit({ 'regions/n/donors': () => 1 });
    await busy;
    const [a, b] = await within(Promise.all([valid, fn]));
    assert.ok(!a.info.failed, JSON.stringify(a.info));
    assert.equal(a.result.terminals.right.V, 0.01);
    assert.ok(b.info.failed && /can't be sent to a worker/.test(b.info.error), JSON.stringify(b.info));
    assert.equal(b.result, a.result);
    assert.equal((await dev.set({})).result.terminals.right.V, 0.01);
  } finally {
    dev.close();
  }
});

test('close() settles every promise owed, and a set() after it', async () => {
  let terminated = 0, posted = 0;
  const stub = () => ({ postMessage() { posted++; }, terminate() { terminated++; }, onmessage: null, onerror: null }); // (never replies)
  const dev = live(diode(), { worker: stub });
  const later = dev.set({ V: { right: 0.1 } });
  await new Promise((r) => setTimeout(r, 10));
  assert.equal(posted, 1, 'the compile was posted');
  dev.close();
  assert.equal(terminated, 1);
  const [r0, r1] = await within(Promise.all([dev.ready, later]), 2000);
  for (const r of [r0, r1]) assert.ok(r.info.failed && r.result === null, JSON.stringify(r.info));
  const after = await within(dev.set({ V: { right: 0.2 } }), 2000);
  assert.ok(after.info.failed && /closed/.test(after.info.error), JSON.stringify(after.info));
  // (each says its reason as every failure does: one under way at close(), one queued, one after)
  for (const r of [r0, r1, after]) assert.equal(r.info.reason, 'the live device was closed', JSON.stringify(r.info));
});

test('advance frames under a budget continue from the last, promise: false as asked, and reach the straight run', async () => {
  for (const worker of [false, nodeWorker]) {
    const T = saltTau / 4, frames = [];
    const dev = live(saltDef(), { worker, budgetMs: 0, promise: false, onresult: (r, info) => frames.push(info) });
    try {
      await within(dev.ready);
      const rest = dev.result;
      const straight = compile(saltDef()).advance({ from: rest.state, to: T, rtol: 1e-4, promise: false });
      let r;
      do r = await within(dev.advance({ to: T, rtol: 1e-4 }));
      while (!r.info.failed && !r.info.done && frames.length < 10000);
      assert.equal(r.info.done, true, JSON.stringify(r.info));
      assert.equal(frames.length - 1, straight.diagnostics.accepted, 'one accepted step a frame (budgetMs 0)');
      assert.ok(frames.slice(1, -1).every((i) => i.start === 'stepped' && i.done === false));
      assert.equal(r.result.time, T);
      r.result.state.u.forEach((v, k) => assert.ok(Math.abs(v + r.result.state.uLo[k] - straight.state.u[k] - straight.state.uLo[k]) <= 1e-12 * Math.max(1e-6, Math.abs(straight.state.u[k])), `unknown ${k}`));
      assert.ok(r.result.warnings.every((w) => w.code !== 'advance.promise'), 'promise: false');
      const ownFrom = await within(dev.advance({ from: rest, by: 1 }));
      assert.ok(ownFrom.info.failed && /leave from out/.test(ownFrom.info.error));
    } finally {
      dev.close();
    }
  }
});

test('an edit between transient frames carries the frame\'s state and continues it, the clock and the lithium kept (here and in a worker); with a set(), solved as before', async () => {
  // (a battery particle mid-discharge has no steady state at its held current: solved, the edit fell
  // back to a cold solve, its filling from 0.54 back to c0's 0.10, warned only by cold.sealed: the
  // fable-landing F7)
  const { def, I, Li0, lithium } = batteryParticle();
  for (const worker of [false, nodeWorker]) {
    const dev = live(def, { worker });
    try {
      await within(dev.ready);
      const mid = await within(dev.advance({ by: 900, I: { right: I } }));
      assert.equal(mid.info.start, 'stepped');
      const e = await within(dev.edit({ 'materials/host/inserted/Li/D': 2e-14 }));
      assert.equal(e.info.start, 'carried', JSON.stringify(e.info));
      assert.equal(e.result.kind, 'carry', 'the carried state as carry returned it (a LiveResult may be a CarryResult)');
      assert.equal(e.result.time, mid.result.time);
      assert.ok(Math.abs(lithium(e.result) / lithium(mid.result) - 1) < 1e-12, `the lithium carried: ${lithium(e.result)} against ${lithium(mid.result)}`);
      const on = await within(dev.advance({ by: 900, I: { right: I } }));
      assert.ok(Math.abs(lithium(on.result) / (Li0 - (I * 1800) / FARADAY) - 1) < 1e-9, `continued: ${lithium(on.result)}`);
      // an edit queued with a set() (both made while a frame runs) is a change of drive too: solved, at
      // I = 0 a sealed particle at rest, its lithium kept
      const s = await within(Promise.all([dev.advance({ by: 1e-3, I: { right: 0 } }), dev.edit({ 'materials/host/inserted/Li/D': 1e-14 }), dev.set({ I: { right: 0 } })]));
      assert.equal(s[1].result, s[2].result, 'taken together');
      assert.equal(s[2].info.start, 'carried', JSON.stringify(s[2].info));
      assert.equal(s[2].result.kind, 'solve');
      assert.ok(Math.abs(lithium(s[2].result) / lithium(on.result) - 1) < 1e-9, `solved at rest: ${lithium(s[2].result)} against ${lithium(on.result)}`);
    } finally {
      dev.close();
    }
  }
});

// A carry reads its terminals' currents and steps φ into place in a strictly neutral region for whoever shows it or steps on
// from it: most of its time there, and nothing to a solve. An edit that is solved at once starts without, and gets the same answer.
test("an edit solved at once starts from a carry without what only a page would show, to the answer of the whole one; and where that start fails, from the whole one", async (t) => {
  const half = (z) => bath({ 'K+': z, 'Cl-': z }, { reference: 'phi', V: 0 });
  const film = { T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'film', material: 'water', length: 1e-4, c0: { 'K+': 10, 'Cl-': 10 } }], contacts: { left: half(10), right: half(100) }, grid: { hmin: 1e-7, hmax: 2e-6 } };
  const cases = [[diode(), { 'regions/n/length': 2e-6 }, { right: 0.4 }], [film, { 'materials/water/species/K+/D': 5e-10 }, { right: 0.05 }], [film, { 'contacts/right/bath/c': { 'K+': 20, 'Cl-': 20 }, 'regions/film/length': 2e-4 }, { right: -0.05 }]];
  for (const worker of [false, nodeWorker]) for (const [def, patch, V] of cases) {
    const dev = live(def, { worker });
    try {
      await within(dev.ready);
      await within(dev.set({ V }));
      const whole = t.mock.method(CompiledDevice.prototype, 'carry'), { result, info } = await within(dev.edit(patch)), used = whole.mock.callCount();
      t.mock.restoreAll();
      assert.equal(info.start, 'carried', JSON.stringify(info));
      if (!worker) assert.equal(used, 0, 'the whole carry was not made');
      const one = compile(def), next = one.edit(patch), by = next.solve({ from: next.carry(one.solve({ V })) });
      for (const [n, p] of Object.entries(by.terminals)) assert.ok(Math.abs(result.terminals[n].V - p.V) < 1e-12 && Math.abs(result.terminals[n].current - p.current) <= 1e-9 * Math.abs(p.current) + 1e-12, `${n}: ${result.terminals[n].current} against ${p.current}`);
      for (const [n, mu] of Object.entries(by.mu)) mu.forEach((v, g) => assert.ok(!(Math.abs(result.mu[n][g] - v) > 1e-6), `${n} at node ${g}`)); // J/mol
    } finally { dev.close(); }
  }
  const dev = live(film);
  await within(dev.ready);
  failing(t, 1, (o) => o.from !== undefined);
  const { info } = await within(dev.edit(cases[1][1]));
  assert.ok(!info.failed && info.start === 'carried', JSON.stringify(info));
  dev.close();
});

// A second edit on the same paused transient is a transient's too: the first edit's result is the carry,
// kind 'carry', which the test for 'a transient frame's state' didn't take, so the second fell through
// to a solve, from which a particle mid-discharge has no steady state at its held current (Neon, 7 Dec).
test('two edits in a row between transient frames each carry the frame\'s state, the clock and the lithium kept', async () => {
  const { def, I, lithium } = batteryParticle();
  for (const worker of [false, nodeWorker]) {
    const dev = live(def, { worker });
    try {
      await within(dev.ready);
      const mid = await within(dev.advance({ by: 900, I: { right: I } }));
      const e1 = await within(dev.edit({ 'materials/host/inserted/Li/D': 2e-14 }));
      const e2 = await within(dev.edit({ 'materials/host/inserted/Li/D': 3e-14 }));
      for (const e of [e1, e2]) {
        assert.equal(e.info.start, 'carried', JSON.stringify(e.info));
        assert.equal(e.result.kind, 'carry', `${e.result.kind}: the second edit carried as the first did`);
        assert.equal(e.result.time, mid.result.time);
        assert.ok(Math.abs(lithium(e.result) / lithium(mid.result) - 1) < 1e-12, `the lithium carried: ${lithium(e.result)} against ${lithium(mid.result)}`);
      }
    } finally {
      dev.close();
    }
  }
});

// (a battery charged on the page, at rest, given a reference electrode: no state is carried to a new port, the changed device was solved from its
// own start, and the charge was gone with nothing said)
test('a charged battery whose edit no state is carried through starts as it was made, and the answer says so; one never charged, or given its amount in the edit, hears nothing', async (t) => {
  const { def, R, I, lithium } = batteryParticle(), wire = { ...def.ports.electrolyte, I: 0 }, reference = { 'ports/reference': wire }, cMax = 50000; delete wire.V;
  // (by Nernst's law and the count of the lithium: 0.88 of the sites an hour at this current)
  const E = (x) => 4 - ((GAS_CONSTANT * def.T) / FARADAY) * Math.log(x / (1 - x)), at = (q, x, what) => near(q.result.terminals.right.V, E(x), 1e-5, what), full = 0.1 + 0.88 / 2;
  const codes = ({ info }) => (info.warnings ?? []).filter((w) => w.code === 'live.afresh');
  const charged = async (dev) => { await within(dev.advance({ by: 1800, I: { right: I } })); const q = await within(dev.set({ I: { right: 0 } })); at(q, full, 'at rest'); return q; };
  for (const worker of [false, nodeWorker]) {
    const dev = live(def, { worker });
    try {
      at(await within(dev.ready), 0.1, 'as made');
      // never charged: its own start is where it was (made twice as wide too, with eight times the lithium)
      for (const more of [{}, { 'regions/particle/length': 2 * R, 'ports/electrolyte/window': [2 * R - 10e-9, 2 * R] }]) {
        const wide = more['regions/particle/length'] ?? R, q = await within(dev.edit({ ...reference, ...more, 'ports/reference': { ...wire, window: [wide - 10e-9, wide] } }));
        assert.equal(q.info.start, 'cold', JSON.stringify(q.info)); assert.equal(statusLine(q.info), ''); await within(dev.define(def));
      }
      const before = await charged(dev), after = await within(dev.edit(reference)), [w] = codes(after);
      assert.ok(w, `nothing said: ${JSON.stringify(after.info)}`);
      at(after, 0.1, 'as made'); assert.equal(after.info.start, 'cold');
      assert.deepEqual(problems({ ...w, message: coded(w.message, w.code) }), []); assert.equal(statusLine(after.info), coded(w.message, w.code));
      assert.match(w.message, /holds 19% of what it held/); near(w.amounts[0].after / w.amounts[0].before, 0.1 / full, 1e-6, 'the lithium'); near(-w.amounts[0].before, lithium(before.result), 1e-12, 'before');
      assert.equal(statusLine((await within(dev.set({ I: { right: 0 } }))).info), '', 'said of that answer');
      // the same with its amount given
      await within(dev.define(def)); await charged(dev);
      const given = await within(dev.edit({ ...reference, 'regions/particle/c0': { Li: full * cMax } }));
      at(given, full, 'given its charge'); assert.equal(statusLine(given.info), '');
      // and an edit its state is carried through keeps it
      const kept = await within(dev.edit({ 'materials/host/inserted/Li/D': 2e-14 }));
      at(kept, full, 'kept'); assert.deepEqual([kept.info.start, statusLine(kept.info)], ['carried', '']);
      if (!worker) {
        // (the old device's own start not to be had, whose edit doubled the amount by itself: the answer all the same, and nothing said that can't be known)
        await within(dev.define(def)); let cold2 = 0; failing(t, 1, (o) => !o.from && ++cold2 === 2);
        const wide = [2 * R - 10e-9, 2 * R], unknown = await within(dev.edit({ 'regions/particle/length': 2 * R, 'ports/electrolyte/window': wide, 'ports/reference': { ...wire, window: wide } })); t.mock.restoreAll();
        assert.equal(cold2, 2, 'asked'); at(unknown, 0.1, 'as made'); assert.deepEqual([unknown.info.start, statusLine(unknown.info)], ['cold', '']);
        await within(dev.define(def)); await charged(dev); await within(dev.edit({ ...reference, 'regions/particle/c0': { Li: full * cMax } }));
        // a drive whose warm solve fails is solved cold too
        failing(t, 1, (o) => o.from); const cold = await within(dev.set({ V: { electrolyte: 0.1 } })); t.mock.restoreAll();
        assert.equal(cold.info.start, 'cold'); near(cold.result.terminals.right.V, 0.1 + E(full), 1e-5, 'c0 is what the edit gave'); assert.equal(statusLine(cold.info), '');
        await within(dev.define(def)); await charged(dev);
        failing(t, 1, (o) => o.from); const gone = await within(dev.set({ V: { electrolyte: 0.1 } })); t.mock.restoreAll();
        near(gone.result.terminals.right.V, 0.1 + E(0.1), 1e-5, 'as made'); assert.match(statusLine(gone.info), /19% of what it held\. \(live\.afresh\)$/);
      }
    } finally { dev.close(); }
  }
});

test("1.x's spellings meet their 2.0 forms: onsolution, maxRamp, and options checked", () => {
  assert.throws(() => live(diode(), { onsolution() {} }), (e) => e instanceof KitError && /onsolution became onresult/.test(e.message));
  assert.throws(() => live(diode(), { maxRamp: 8 }), (e) => e instanceof KitError && /maxRamp is gone in 2\.0/.test(e.message));
  assert.throws(() => live(diode(), { budget: 12 }), (e) => e instanceof KitError && /"budget" is not an option/.test(e.message));
  assert.throws(() => live(diode(), { budgetMs: -1 }), KitError);
});

test('queued definitions use the latest one on each side of a drive change', async () => {
  for (const worker of [false, nodeWorker]) {
    const seen = [];
    const dev = live(diode(), { worker, onresult: (r) => seen.push(r.terminals.right.V) });
    try {
      await within(dev.ready);
      const busy = dev.set({ V: { right: 0.04 } });
      const queued = [
        dev.define({ ...diode(), regions: [] }),
        dev.define(diode(0.12)),
        dev.define(diode(0.16)),
        dev.set({ V: { right: 0.23 } }),
        dev.define(diode(0.28)),
        dev.define(diode(0.32)),
      ];
      const [a, b, c, middle, d, e] = await within(Promise.all(queued));
      await within(busy);
      for (const answer of [a, b, c, middle, d, e]) assert.equal(answer.info.failed, false, answer.info.error ?? answer.info.reason);
      assert.equal(a.result, c.result);
      assert.equal(b.result, c.result);
      assert.equal(d.result, e.result);
      assert.equal(c.info.start, 'cold');
      assert.equal(e.info.start, 'cold');
      assert.deepEqual(seen, [0, 0.04, 0.16, 0.23, 0.32]);
      assert.deepEqual(structuredClone(e.result), structuredClone(compile(diode(0.32)).solve()));
      const [last, skipped, failed] = await within(Promise.all([
        dev.set({ V: { right: 0.32 } }), dev.define(diode(0.39)), dev.define({ ...diode(), regions: [] }),
      ]));
      assert.equal(failed.info.failed, true);
      assert.equal(skipped.info, failed.info);
      assert.equal(skipped.result, last.result);
      assert.equal(seen.at(-1), 0.32);
    } finally {
      dev.close();
    }
  }
});

test("live's set, edit, define and advance refuse a second argument, which they dropped without a word", async () => {
  const lv = live(diode());
  try {
    await lv.ready;
    assert.throws(() => lv.set({ V: { right: 0 } }, { V: { right: 0.4 } }), (e) => e instanceof KitError && /^live\.set takes one argument, with everything in it: .*a second would be ignored/.test(e.message));
    assert.throws(() => lv.edit({}, {}), /live\.edit takes one argument/);
    assert.throws(() => lv.define(diode(), {}), /live\.define takes one argument/);
    assert.throws(() => lv.advance({ by: 1e-9 }, {}), /live\.advance takes one argument/);
    const { info } = await lv.set({ V: { right: 0.1 } });
    assert.equal(info.failed, false);
  } finally {
    lv.close();
  }
});

test('an edit that can\'t be carried in the middle of a transient: the last frame stays, and its device, with the reason; never a cold solve, here or in a Worker', async () => {
  // a film whose one tap holds it all, charged by a current pulse; made longer, it has levels past the tap that no frame holds
  const ion = { D: 1e-9, cRef: 10, mu0: 0 }, L = 4e-8, def = { T: 300, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 78, species: { 'M+': ion, 'X-': ion } } }, regions: [{ name: 'el', material: 'w', length: L, c0: { 'M+': 10, 'X-': 10 } }],
    contacts: { left: { capacitance: { C: 0.05, zeroCharge: 0 }, V: 0 }, right: { capacitance: { C: 0.05, zeroCharge: 0 }, V: 0 } }, ports: { tap: { region: 'el', window: [0, L], terminal: 'M+', species: { 'M+': 'equilibrium' }, V: 0 } }, grid: { minCells: 20 } };
  const longer = { 'regions/el/length': 1.5 * L };
  for (const opts of [{}, { worker: nodeWorker }]) {
    const seen = [], lv = live(def, { ...opts, onresult: (r, info) => seen.push(info) });
    try {
      await lv.ready;
      const frame = await within(lv.advance({ I: { tap: 1000 }, by: 1e-5 })), held = lv.device;
      // (by itself, then queued with a set() behind a step that is running: one batch)
      for (const change of [() => lv.edit(longer), () => { lv.edit(longer); const e = lv.edit(longer); lv.set({ V: { left: 0 } }); return e; }]) {
        const { result, info } = await within(change());
        assert.equal(info.failed, true);
        assert.match(info.reason, /^That change can't be carried into a run under way, so the run stays as it was before it\. \(carry\.not-found\)$/);
        assert.match(info.fix, /the edit can't be carried on from this frame \(carry: the new device has the level of M\+ .*\): start the edited device afresh with define\(\)\.$/i);
        assert.equal(result, frame.result, 'the last frame');
        assert.equal(lv.device, held, 'on its device');
      }
      assert.equal(seen.at(-1).failed, true);
      // the pulse goes on: I·t in, over two frames
      const next = await within(lv.advance({ by: 1e-5 }));
      near(next.result.time, 2e-5, 1e-9, 'the clock'); near(next.result.terminals.tap.current, 1000, 1e-9, 'the current');
      // (the same edit at rest, where no history is lost, is solved cold and says so)
      await within(lv.define(def));
      const rest = await within(lv.edit(longer));
      assert.ok(!rest.info.failed && rest.info.start === 'cold', JSON.stringify(rest.info));
    } finally { lv.close(); }
  }
});

test('worker: true where the page refuses a Worker, as it is made, as it loads, or after: the device runs on the page\'s thread, says so, and answers as it does without one', async () => {
  const saved = globalThis.Worker, refusals = {
    'as it is made': class { constructor() { throw new Error('Refused to create a worker'); } },
    'as it loads': class { postMessage() { setTimeout(() => this.onmessage({ data: { id: 0, loaded: false, message: 'refused by script-src' } }), 1); } terminate() { ended++; } },
    'after': class { postMessage() { setTimeout(() => this.onerror({ message: '' }), 1); } terminate() { ended++; } },
  };
  let ended = 0;
  const here = live(diode()), want = (await here.set({ V: { right: 0.3 } })).result.terminals.right.current;
  assert.equal((await here.ready).info.worker, false);
  try {
    for (const [when, W] of Object.entries(refusals)) {
      globalThis.Worker = W;
      const seen = [], dev = live(diode(), { worker: true, onresult: (r, info) => seen.push(info.failed) }), { result, info } = await within(dev.ready, 5000);
      assert.ok(result?.ok && !info.failed && info.worker === false, `${when}: ${info.reason}`);
      assert.equal((await dev.set({ V: { right: 0.3 } })).result.terminals.right.current, want, when);
      assert.ok((await dev.edit({ 'regions/n/length': 2e-6 })).result.ok, when);
      assert.ok(!seen.includes(true), `${when}: no failure on the page`);
      dev.close();
    }
    assert.equal(ended, 2, 'a Worker that was made is stopped');
    // (a wrong definition is refused as ever, and a worker the page gave its own is not replaced)
    const wrong = await live({ ...diode(), regions: [] }, { worker: true }).ready, given = await live(diode(), { worker: () => new refusals['as it loads']() }).ready;
    assert.ok(wrong.info.failed && /DefinitionError/.test(wrong.info.reason), wrong.info.reason);
    assert.ok(given.info.failed && /couldn't load driftlet/.test(given.info.reason), given.info.reason);
  } finally { if (saved === undefined) delete globalThis.Worker; else globalThis.Worker = saved; here.close(); }
});

test('a gate disconnected on a live page keeps its charge through edits, and its voltage moves; connected again it is where it was', async () => {
  const dev = live({ T: 300, library: [semiconductor('Si'), metal('Al')], materials: { SiO2: { epsr: 3.9, species: {} } }, regions: [{ name: 'Si', material: 'Si', length: 5e-7, acceptors: units.perCm3(1e17) }, { name: 'oxide', material: 'SiO2', length: 1e-8 }, { name: 'gate', material: 'Al', length: 2e-8 }],
    interfaces: { 'Si|oxide': { dipole: 0 }, 'oxide|gate': { capacitance: { C: 10, zeroCharge: 0.05 } } }, contacts: { left: ohmic({ V: 0 }), right: ohmic({ carriers: ['e-'], V: 1 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 2.5e-10, hmax: 2e-8, ratio: 1.15 } });
  const q = (r) => r.electrodes['oxide|gate'].charge, held = (await dev.ready).result, open = (await dev.set({ I: { right: 0 } })).result;
  assert.ok(Math.abs(open.terminals.right.V - 1) < 1e-6 && Math.abs(q(open) / q(held) - 1) < 1e-9, 'disconnected at rest, nothing moves');
  const doped = (await dev.edit({ 'regions/Si/acceptors': units.perCm3(1e18) })).result;
  assert.ok(Math.abs(q(doped) / q(held) - 1) < 1e-9, `its charge: ${q(doped)} of ${q(held)}`);
  // (depletion alone holds it at 1e18: V falls by the difference of the two bendings, the oxide's share kept)
  assert.ok(doped.terminals.right.V < 0.5, `its voltage falls: ${doped.terminals.right.V}`);
  const bend = (r) => { const k = r.region.lastIndexOf(0); return r.phi[k] - r.phi[0]; }, NA = units.perCm3(1e18) * FARADAY, VT = (GAS_CONSTANT * 300) / FARADAY;
  assert.ok(Math.abs(bend(doped) - (q(doped) ** 2 / (2 * 11.7 * EPS0 * NA) + VT)) < 0.01, `the bending ${bend(doped)} is a depletion layer's`);
  const back = (await dev.set({ V: { right: 1 } })).result; assert.equal(back.terminals.right.V, 1); assert.ok(q(back) > q(held), 'connected again, at its voltage');
  dev.close();
});

test('solve() and impedance() on a live device are its device\'s, on the side: the live result stays, before the first one they say so', async () => {
  const curve = [], dev = live(diode(), { onresult(r, info) { if (!info.failed) curve.push([0.1, 0.2, 0.3].map((v) => dev.solve({ from: r, V: { right: v } }).terminals.right.current)); } });
  assert.throws(() => dev.solve(), /^KitError: live: solve\(\) is the device's, and there is none before the first result/);
  const { result } = await dev.ready, alone = compile(diode());
  for (const [k, v] of [0.1, 0.2, 0.3].entries()) assert.ok(Math.abs(curve[0][k] / alone.solve({ V: { right: v } }).terminals.right.current - 1) < 1e-6, `${v} V`);
  assert.equal(dev.result, result);
  assert.ok(dev.impedance({ from: result, terminal: 'right', f: 1e3 }).Z.re[0] > 0);
  dev.close();
});
