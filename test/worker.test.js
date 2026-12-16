// driftlet/worker (src/worker.js, src/worker-thread.js): a compiled device whose verbs run in a Web
// Worker. The check is the device itself: every verb through the worker gives the result compile(def)'s
// device gives on this thread, to the last bit (the whole result, structured-cloned, deep-equal), its
// failures fail the same way (each throwing getter a clone drops armed again, the same message), its
// wrong calls are refused with the same error, and states cross both ways. The worker here is a Node
// worker_threads Worker serving worker-thread.js (test/fixtures/live-worker.js); tools/smoke.js runs
// the same module in a module Web Worker in headless Chrome (test/fixtures/web-worker.html).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { inspect } from 'node:util';
import { resolveObjectURL } from 'node:buffer';
import { compile, CallError, ResultError, DefinitionError } from '../src/index.js';
import { compileInWorker, WorkerDevice } from '../src/worker.js';
import { armorOf, ownerOf, CompiledDevice } from '../src/api.js';
import { units, traces, check, particles, polarization, level, half, speciesRole } from '../src/kit.js';
import { saltDef, saltTau } from './api-fixtures.js';
import { nodeWorker, diode, electrode } from './worker-fixtures.js';

// the whole of a result, as a page would see it posted: every enumerable readout, to the last bit
const whole = (r) => structuredClone(r);
// each non-enumerable getter a result carries (a failed readout, a 1.x rename, a face's V where it has
// none), by path, and what it throws
const armor = (r) => armorOf(r).map(({ path, key, name, message }) => `${[...path, key].join('.')} ${name}: ${message}`).sort();
const same = (there, here, what) => {
  assert.deepStrictEqual(whole(there), whole(here), `${what}: the whole result`);
  assert.deepEqual(armor(there), armor(here), `${what}: what its getters throw`);
};
const rejects = async (p, here, what) => {
  let local;
  try { here(); } catch (e) { local = e; }
  assert.ok(local, `${what}: the device here refuses it`);
  await assert.rejects(p, (e) => {
    assert.equal(e.constructor, local.constructor, `${what}: ${e.name} against ${local.name}`);
    assert.equal(e.message, local.message, what);
    return true;
  });
};

test('every verb through the worker is the device here, to the last bit: solve, advance, impedance, stability, branch; regrid, edit and carry', async () => {
  const there = await compileInWorker(diode(), { worker: nodeWorker });
  try {
    const here = compile(diode());
    assert.ok(there instanceof WorkerDevice);
    assert.deepEqual(there.terminals, here.terminals);
    assert.deepEqual(there.definition, here.definition);
    assert.deepEqual(there.x, here.x);
    assert.deepEqual(there.gating, here.gating);
    const a = await there.solve({ V: { right: 0.3 } }), b = here.solve({ V: { right: 0.3 } });
    assert.equal(a.ok, true, a.reason);
    same(a, b, 'a cold solve');
    // from a result of the worker's, here, and from one of here's, there
    const a2 = await there.solve({ from: b, V: { right: 0.4 } }), b2 = here.solve({ from: a, V: { right: 0.4 } });
    same(a2, b2, 'a warm solve, from the other side\'s state');
    assert.equal(a2.start, 'from');
    same(await there.solve({ from: a2.state, I: { right: a2.terminals.right.current } }), here.solve({ from: b2.state, I: { right: b2.terminals.right.current } }), 'a held current from a state');
    same(await there.impedance({ from: a2, f: [1e3, 1e6] }), here.impedance({ from: b2, f: [1e3, 1e6] }), 'impedance');
    // (its profiles, each point's response inside the device: plain typed arrays, and r.profiles's rename armed again)
    const zp = await there.impedance({ from: a2, f: [1e3], profiles: true });
    same(zp, here.impedance({ from: b2, f: [1e3], profiles: true }), 'impedance with profiles');
    assert.ok(zp.points[0].profile.c['e-'].re instanceof Float64Array);
    assert.throws(() => zp.profiles, (e) => e instanceof ResultError && /r\.points\[k\]\.profile/.test(e.message));
    same(await there.stability({ from: a2, modes: 2 }), here.stability({ from: b2, modes: 2 }), 'stability');
    same(await there.branch({ from: a2, terminal: 'right', to: 0.5 }), here.branch({ from: b2, terminal: 'right', to: 0.5 }), 'branch');
    const adv = { by: 1e-9, V: { right: 0.45 }, record: { every: 2.5e-10 }, promise: false };
    const a3 = await there.advance({ from: a2, ...adv }), b3 = here.advance({ from: b2, ...adv });
    assert.equal(a3.ok, true, a3.reason);
    same(a3, b3, 'advance, recorded');
    same(await there.advance({ from: a2, by: 1e-10 }), here.advance({ from: b2, by: 1e-10 }), 'advance, its trace unrecorded (a throwing getter)');
    const stop = { by: 1e-5, I: { right: 0 }, until: { V: { right: { below: 0.35 } } } }, a4 = await there.advance({ from: a2, ...stop }), b4 = here.advance({ from: b2, ...stop });
    assert.equal(b4.stopped?.V, 'right', b4.reason);
    same(a4, b4, 'advance, stopped where until is met');
    // a new grid and a hardware change, in the same worker; each carries this device's states
    const [fineThere, editThere] = await Promise.all([there.regrid({ hmax: units.nm(25) }), there.edit({ 'regions/n/donors': units.perCm3(2e17) })]);
    const fineHere = here.regrid({ hmax: units.nm(25) }), editHere = here.edit({ 'regions/n/donors': units.perCm3(2e17) });
    assert.deepEqual(fineThere.x, fineHere.x);
    same(await fineThere.carry(a2), fineHere.carry(b2), 'carry onto a regrid');
    const c = await editThere.carry(a2.state), d = editHere.carry(b2.state);
    same(c, d, 'carry onto an edit');
    same(await editThere.solve({ from: c }), editHere.solve({ from: d }), 'solved from the carried state');
  } finally {
    there.close();
  }
});

test('a light turned by name through the worker is the one turned here', async () => {
  const def = { ...diode(), light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e6 }, lamp: { material: 'Si', rate: 10 } } }, there = await compileInWorker(def, { worker: nodeWorker });
  try {
    const call = { light: { lamp: 0.5 }, V: { right: 0.2 } }, b = compile(def).solve(call);
    assert.equal(b.light.lamp.multiple, 0.5, b.reason);
    same(await there.solve(call), b, 'half the lamp');
  } finally {
    there.close();
  }
});

test('a failure fails the same way: its readouts throw its reason, from: it is refused, and 1.x\'s readouts throw their renames', async () => {
  const there = await compileInWorker(diode(), { worker: nodeWorker });
  try {
    const here = compile(diode());
    const call = { V: { right: 3 }, numerics: { maxIterations: 2 } };
    const a = await there.solve(call), b = here.solve(call);
    assert.equal(a.ok, false);
    same(a, b, 'a failed solve');
    assert.throws(() => a.phi, (e) => e instanceof ResultError && e.message === `solve failed, so it has no phi: ${b.reason}`);
    assert.throws(() => a.state, ResultError);
    assert.equal(JSON.stringify(a), JSON.stringify(b), 'a failed result logs as one made here');
    await rejects(there.solve({ from: a }), () => here.solve({ from: b }), 'from: a failed result');
    await rejects(there.carry(a), () => here.carry(b), 'carry of a failed result');
    const ok = await there.solve();
    assert.throws(() => ok.current, (e) => e instanceof ResultError && /terminals\.right\.current/.test(e.message));
    // a face's V between two materials, and a metal face's dipole: none, said on read
    const pt = await compileInWorker(electrode(), { worker: nodeWorker });
    try {
      const e = await pt.solve(), f = compile(electrode()).solve();
      same(e, f, 'an electrode');
      assert.throws(() => e.interfaces['Pt|water'].V, (x) => x instanceof ResultError && /Galvani/.test(x.message));
      assert.throws(() => e.interfaces['Pt|water'].dipole, (x) => x instanceof ResultError && /zeroCharge/.test(x.message));
    } finally {
      pt.close();
    }
  } finally {
    there.close();
  }
});

test('a wrong call is refused with the error the device here throws, and a function in a call is said not to cross', async () => {
  const there = await compileInWorker(diode(), { worker: nodeWorker });
  try {
    const here = compile(diode()), r = here.solve();
    await rejects(there.solve({ tol: 1e-9 }), () => here.solve({ tol: 1e-9 }), 'a 1.x option');
    await rejects(there.solve({ from: undefined }), () => here.solve({ from: undefined }), 'from undefined');
    // (a copy of a result, as a page's own Worker posts it: not a result, and said so)
    assert.throws(() => here.solve({ from: structuredClone(r) }), (e) => e instanceof CallError && /got a copy of a solve result \(spread, cloned or posted\), which is no longer a result: pass its state, from: r\.state/.test(e.message));
    await rejects(there.solve({ from: structuredClone(r) }), () => here.solve({ from: structuredClone(r) }), 'from a copy of a result');
    await rejects(there.impedance({ from: r }), () => here.impedance({ from: r }), 'impedance with no frequencies');
    await rejects(there.advance({ from: r, by: 1e-9, method: 'euler' }), () => here.advance({ from: r, by: 1e-9, method: 'euler' }), 'an unknown method');
    await rejects(there.edit({ grid: {} }), () => here.edit({ grid: {} }), 'an edit that is a regrid');
    await rejects(there.solve({ from: compile(saltDef()).solve() }), () => here.solve({ from: compile(saltDef()).solve() }), 'a state of another device');
    await assert.rejects(there.advance({ from: r, by: 1e-9, until: () => true }), (e) => e instanceof CallError && /can't be sent to a worker/.test(e.message));
    await rejects(compileInWorker({ ...diode(), T: undefined }, { worker: nodeWorker }), () => compile({ ...diode(), T: undefined }), 'a definition compile refuses');
    await assert.rejects(compileInWorker(diode(), { url: 'x.js' }), (e) => e instanceof CallError && /not an option/.test(e.message));
    assert.ok((await there.solve()).ok, 'the worker carries on after each refusal');
  } finally {
    there.close();
  }
});

test("the kit's helpers take a worker's result as a local one: traces, speciesRole and level at once, particles, polarization and check through the device compiled here once", async () => {
  const there = await compileInWorker(diode(), { worker: nodeWorker });
  let cvThere;
  try {
    cvThere = await compileInWorker(electrode(), { worker: nodeWorker });
    const here = compile(diode()), a = await there.solve({ V: { right: 0.3 } }), b = here.solve({ V: { right: 0.3 } });
    assert.deepEqual(traces(a, { energy: true }), traces(b, { energy: true }));
    assert.deepEqual(speciesRole(a, 'e-'), speciesRole(b, 'e-'));
    const pa = particles(a, { species: ['e-'], dots: 50, random: () => 0.5 }), pb = particles(b, { species: ['e-'], dots: 50, random: () => 0.5 });
    assert.deepEqual(JSON.parse(JSON.stringify(pa.dots)), JSON.parse(JSON.stringify(pb.dots)));
    const ca = check(a), cb = check(b);
    assert.equal(ca.ok, true, ca.text);
    assert.deepEqual(ca.items.map((i) => [i.name, i.ok]), cb.items.map((i) => [i.name, i.ok]));
    // a transient's conservation, against the call's start and drive (posted with the result)
    const step = { by: 2e-10, V: { right: 0.35 }, promise: false }, sa = await there.advance({ from: a, ...step }), sb = here.advance({ from: b, ...step });
    const ka = check(sa, { refine: false, order: false }), kb = check(sb, { refine: false, order: false });
    assert.deepEqual(ka.items.map((i) => [i.name, i.ok, i.summary]), kb.items.map((i) => [i.name, i.ok, i.summary]));
    assert.equal(ka.items.find((i) => i.name === 'conservation')?.ok, true, ka.text);
    // (the call each helper reads beside the result: its start, drive and span, as the device here keeps them)
    const call = (r) => { const { from, controls, waves, t0, t1 } = ownerOf(r); return { from: from && structuredClone(from), controls, waves, t0, t1 }; };
    assert.deepStrictEqual(call(sa), call(sb));
    assert.deepStrictEqual(call(a), call(b));
    const cvHere = compile(electrode());
    const s = await cvThere.solve(), t = cvHere.solve();
    assert.equal(s.ok, true, s.reason);
    const Vs = [-0.1, 0, 0.1];
    assert.deepEqual(polarization(s, { interface: 'Pt|water' }, Vs), polarization(t, { interface: 'Pt|water' }, Vs));
    const couple = half('Fe3+ + e- = Fe2+');
    assert.deepEqual(level(s, couple), level(t, couple));
  } finally {
    there.close();
    cvThere?.close();
  }
});

test('an advance in budgeted frames through the worker is the straight run, and close() refuses what is owed and what follows', async () => {
  const there = await compileInWorker(saltDef(), { worker: nodeWorker });
  const here = compile(saltDef()), T = saltTau / 4, opts = { rtol: 1e-4, promise: false };
  const straight = here.advance({ to: T, ...opts });
  let r = await there.advance({ to: T, ...opts, budgetMs: 0 }), frames = 1;
  while (r.ok && !r.done && frames < 10000) {
    r = await there.advance({ from: r, to: T, ...opts, budgetMs: 0 });
    frames++;
  }
  assert.equal(r.done, true, r.reason);
  assert.equal(frames, straight.diagnostics.accepted);
  r.state.u.forEach((v, k) => assert.ok(Math.abs(v + r.state.uLo[k] - straight.state.u[k] - straight.state.uLo[k]) <= 1e-12 * Math.max(1e-6, Math.abs(straight.state.u[k])), `unknown ${k}`));
  const owed = there.advance({ to: T, ...opts });
  there.close();
  await assert.rejects(owed, (e) => e instanceof CallError && /closed/.test(e.message));
  await assert.rejects(there.solve(), (e) => e instanceof CallError && /closed/.test(e.message));
});

test("a worker that fails to load rejects what's owed, and a definition from a worker's result compiles here to the same model", async () => {
  const broken = () => {
    const w = { postMessage() { queueMicrotask(() => w.onerror?.({ message: 'no such script' })); }, terminate() {}, onmessage: null, onerror: null };
    return w;
  };
  await assert.rejects(compileInWorker(diode(), { worker: broken }), (e) => e instanceof CallError && /the worker failed: no such script/.test(e.message));
  // (a worker whose import of the library is refused says so, with the browser's reason)
  const refused = () => {
    const w = { postMessage() { queueMicrotask(() => w.onmessage?.({ data: { id: 0, loaded: false, message: 'Failed to fetch dynamically imported module' } })); }, terminate() {}, onmessage: null, onerror: null };
    return w;
  };
  await assert.rejects(compileInWorker(diode(), { worker: refused }), (e) => e instanceof CallError && /couldn't load driftlet \(Failed to fetch dynamically imported module\): .*Content-Security-Policy/.test(e.message));
  // (a DefinitionError's class crosses too)
  await assert.rejects(compileInWorker({ ...diode(), regions: [] }, { worker: nodeWorker }), DefinitionError);
});

test('face rate entries name .rate on coercion, including after worker transport', async () => {
  const there = await compileInWorker(electrode(), { worker: nodeWorker });
  try {
    const opts = { V: { left: 0.3 } };
    const local = compile(electrode()).solve(opts), remote = await there.solve(opts);
    same(remote, local, 'face rate results');
    const assertRename = (e) => e instanceof ResultError && /r\.interfaces\["Pt\|water"\]\.rates\[0\]\.rate/.test(e.message);
    for (const result of [local, remote]) {
      assert.ok(result.ok, result.reason);
      const entry = result.interfaces['Pt|water'].rates[0];
      assert.ok(Number.isFinite(entry.rate));
      assert.throws(() => 2 * entry, assertRename);
      assert.throws(() => String(entry), assertRename);
      const plain = structuredClone(entry);
      assert.deepEqual(Object.keys(plain), ['face', 'name', 'reaction', 'equation', 'rate', 'total']);
      assert.equal(JSON.stringify(entry), JSON.stringify(plain));
      assert.equal(inspect(entry), inspect(plain));
    }
  } finally {
    there.close();
  }
});

test('frozen compiled devices explain where to keep page state', async () => {
  const local = compile(diode()), remote = await compileInWorker(diode(), { worker: nodeWorker });
  try {
    for (const [dev, proto] of [[local, CompiledDevice.prototype], [remote, WorkerDevice.prototype]]) {
      assert.ok(Object.isFrozen(dev));
      assert.equal(Object.getPrototypeOf(dev), proto);
      assert.ok(dev instanceof Object);
      assert.throws(() => { dev.bulk = 1; }, (e) => e instanceof TypeError && /bulk.*state beside the device.*Map keyed by/.test(e.message));
      assert.equal(dev.bulk, undefined);
      assert.ok((await dev.solve()).ok);
    }
  } finally {
    remote.close();
  }
});

// release() frees a device's model in its worker, and its states still carry, as they do on the page's own
// thread: a page that keeps a sweep's states and releases each device behind it opened on nothing.
test("a released worker device's states still carry, as they do on the page's own thread", async () => {
  const d1 = await compileInWorker(diode(0), { worker: nodeWorker }), here = compile(diode(0));
  try {
    const V = { right: 0.3 }, edit = { 'regions/n/length': units.um(2) }, r1 = await d1.solve({ V });
    const d2 = await d1.edit(edit), d3 = await d2.edit({ 'regions/p/length': units.um(2) }), before = await d2.carry(r1), r2 = await d2.solve({ from: before });
    const branch = await d1.branch({ from: await d1.solve(), terminal: 'right', to: 0.1 }), cut = await d1.branch({ from: await d1.solve(), terminal: 'right', to: 0.5, stability: false, numerics: { maxSteps: 2 } });
    assert.ok(!cut.ok && cut.points.length > 0, 'stopped short, with points');
    d1.release(); d2.release();
    assert.ok(Number.isFinite(r1.terminals.right.current), "its readouts are the page's");
    await assert.rejects(d1.solve(), /this device was released/);
    const local = here.edit(edit).edit({ 'regions/p/length': units.um(2) }), same = local.carry(here.solve({ V }));
    for (const s of [r1, r1.state]) { // (two devices back, as a result and as a state)
      const c = await d3.carry(s);
      assert.ok(c.ok, c.reason);
      assert.deepEqual(c.state.u, same.state.u);
    }
    for (const p of [branch.points[0], branch.points.at(-1), cut.points[0], { state: { ...branch.points[0].state } }]) assert.ok((await d3.carry(p.state)).ok, "a branch's points' too");
    // (and at a held current, whose model isn't the definition's own drive's)
    const d4 = await d3.edit(edit), open = await d4.solve({ I: { right: 0 } }), d5 = await d4.edit({ 'regions/n/length': units.um(3) });
    d4.release();
    for (const c of [await d5.carry(open), await d5.carry(await d5.solve({ I: { right: 0 }, R: { right: 1e-3 } }))]) assert.ok(c.ok, c.reason);
    const c2 = await d3.carry(r2), on = await d3.solve({ from: c2 });
    assert.ok(c2.ok && on.ok, c2.reason ?? on.reason);
    // (another compile()'s state is still refused, released or not)
    const other = await compileInWorker(diode(0), { worker: nodeWorker });
    try {
      const r = await other.solve({ V });
      other.release();
      await assert.rejects(d3.carry(r), (e) => e instanceof CallError && /^carry: /.test(e.message));
    } finally { other.close(); }
  } finally {
    d1.close();
  }
});

test("the library's own Worker starts by origin: from another origin, or a sandboxed frame's opaque one, a classic script of the page's own (blob:) that imports the thread and says it holds early messages", async () => {
  // (Firefox starts a cross-origin module Worker without throwing and fails it later by an error event,
  // so a fallback on a throw never ran there; Chrome starts no module Worker from a blob: URL in an opaque
  // origin, but does a classic one; and an AI chat's canvas allows a Worker only from blob:. This stub
  // starts anything, as Firefox does, and records what it was given.)
  const saved = { Worker: globalThis.Worker, origin: Object.getOwnPropertyDescriptor(globalThis, 'origin') };
  const started = [];
  globalThis.Worker = class { constructor(src, opts) { started.push({ src: String(src), opts }); } postMessage() {} addEventListener() {} terminate() {} };
  try {
    for (const origin of ['https://page.example', 'null', 'file://']) {
      Object.defineProperty(globalThis, 'origin', { value: origin, configurable: true, writable: true });
      void compileInWorker(diode()).catch(() => {}); // (the stub never answers: only how it started is read)
    }
    assert.equal(started.length, 3);
    for (const { src, opts } of started) {
      assert.match(src, /^blob:/, `a script of the page's own: ${src.slice(0, 60)}`);
      assert.equal(opts?.type, undefined, 'a classic Worker');
      // (a dynamic import: fetched as a script, under script-src, where a static one is fetched as a worker,
      // under worker-src; tools/smoke.js holds it in Chrome under a canvas's policy)
      const boot = await resolveObjectURL(src).text();
      assert.match(boot, /^globalThis\.driftletBoot = true; .*import\("file:\/\/.*\/src\/worker-thread\.js"\)/);
      assert.doesNotMatch(boot, /^\s*import\s/m, 'no static import (a classic script has none)');
    }
  } finally {
    globalThis.Worker = saved.Worker;
    if (saved.origin) Object.defineProperty(globalThis, 'origin', saved.origin); else delete globalThis.origin;
  }
});

test("a Worker the browser refuses to construct (a Trusted Types policy throws) rejects as a CallError that says what to do", async () => {
  const saved = globalThis.Worker;
  globalThis.Worker = class { constructor() { throw new TypeError("Failed to construct 'Worker': This document requires 'TrustedScriptURL' assignment."); } };
  try {
    await assert.rejects(compileInWorker(diode()), (e) => e instanceof CallError && /refused to start a Worker \(Failed to construct 'Worker'.*\): without one \(compile\(\)/.test(e.message));
  } finally {
    globalThis.Worker = saved;
  }
});

test("a Worker device refuses a second argument as the page's does, a 1.x form with its own migration message first", async () => {
  const there = await compileInWorker(diode(), { worker: nodeWorker });
  try {
    const eq = await there.solve();
    await assert.rejects(there.solve({ from: eq }, { V: { right: 0.4 } }), (e) => e instanceof CallError && /^solve takes one options object, with every option in it: .*a second argument would be ignored/.test(e.message));
    await assert.rejects(there.advance(1e-9, { from: eq }), (e) => /1\.x's advance\(tEnd\) was absolute/.test(e.message));
  } finally {
    there.close();
  }
});
