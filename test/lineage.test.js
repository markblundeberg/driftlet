// A device's lineage (src/api.js carry; src/live.js; src/worker.js): the compile() a device came
// from and every regrid and edit of it, at any depth. carry maps a state between any two of them, either
// way (a parent's, a child's, a sibling's), by name; a device of another compile() stays refused. No
// device holds the models it came from: a state keeps its own model alive, and no other.
//
// The check for the leak is the heap itself, under --expose-gc (skipped without it): each new model of
// this diode costs about 3.7 MiB, and a chain dev = dev.edit(…) 40 long kept all 40 (149 MiB, 5 Dec
// 2026), as did live's every slider tick, in a worker too. Each bound below is 16 MiB: ten times the
// noise a settled heap shows here (under 1.6 MiB), and a ninth of what the old code held. A heap is read
// after a macrotask and two full collections (a WeakRef this test holds keeps its target until the job
// that made it ends), and counts typed arrays' storage, which heapUsed leaves out. Nor does a result hold
// the one it was solved from: 1,500 moves of a slider would keep 1,500 of them.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Worker } from 'node:worker_threads';
import { compile } from '../src/index.js';
import { internalsOf } from '../src/api.js';
import { compile as compileModel } from '../src/compile.js';
import { edit as editModel, carry as carryModel } from '../src/carry.js';
import { solve } from '../src/steady.js';
import { live } from '../src/kit.js';
import { diode, nodeWorker } from './worker-fixtures.js';
import { compileInWorker } from '../src/worker.js';

const gc = globalThis.gc;
const MiB = 2 ** 20, BOUND = 16 * MiB;
const settle = async () => {
  await new Promise((resolve) => setImmediate(resolve));
  gc(); gc();
  const m = process.memoryUsage();
  return m.heapUsed + m.arrayBuffers;
};
// which of them are still alive, by place, once they are as many as expected or two seconds have gone (node's background compiler can hold the odd
// one for some tenths of a second; what driftlet held would stay)
const living = async (refs, expected) => {
  let alive;
  for (let k = 0; k < 20; k++) {
    alive = refs.flatMap((r, at) => (r.deref() !== undefined ? [at] : []));
    if (alive.length <= expected) break;
    await new Promise((resolve) => setTimeout(resolve, 100));
    await settle();
  }
  return alive;
};
const len = (k) => ({ 'regions/n/length': 1e-6 * (1 + (k + 11) / 200) });
const mib = (b) => `${(b / MiB).toFixed(2)} MiB`;
const near = (a, b, tol, what) => assert.ok(Math.abs(a / b - 1) < tol, `${what}: ${a} against ${b}`);
// (a worker serving src/worker-thread.js whose heap the test can read: fixtures/heap-worker.js)
function heapWorker() {
  const w = new Worker(new URL('./fixtures/heap-worker.js', import.meta.url));
  let n = 0;
  return {
    addEventListener: (type, fn) => w.on(type, type === 'message' ? (data) => fn({ data }) : fn),
    postMessage: (m) => w.postMessage(m),
    terminate: () => w.terminate(),
    heap: () => new Promise((resolve) => {
      const id = `heap${++n}`, on = (data) => { if (data?.id === id) { w.off('message', on); resolve(data.value); } };
      w.on('message', on);
      w.postMessage({ id, op: 'heap' });
    }),
  };
}

test('a chain of edits and regrids holds no model it came from, and a state still held carries onto its end', { skip: !gc }, async () => {
  let d, s0;
  {
    // (the first device unreachable but through its state: only a state is held)
    const first = compile(diode());
    s0 = first.solve({ V: { right: 0.3 } }).state;
    d = first.edit(len(-1));
  }
  const refs = [new WeakRef(internalsOf(d).model)];
  const h0 = await settle();
  for (let k = 0; k < 40; k++) {
    d = k % 5 === 4 ? d.regrid({ hmin: (2 + k / 40) * 1e-9, hmax: 40e-9 }) : d.edit(len(k));
    refs.push(new WeakRef(internalsOf(d).model));
  }
  const h1 = await settle();
  assert.ok(h1 - h0 < BOUND, `40 chained edits and regrids retained ${mib(h1 - h0)}`);
  // every model but the last one's is gone (a WeakRef reads undefined once its target is collected)
  assert.deepEqual(await living(refs, 1), [40], 'the models still alive, by place in the chain');
  // the state keeps its own device's model, so it carries, onto a device 41 edits and regrids from it
  const moved = d.carry(s0);
  assert.equal(moved.ok, true, moved.reason);
  const s = d.solve({ from: moved });
  assert.equal(s.ok, true, s.reason);
  near(s.terminals.right.current, d.solve({ V: { right: 0.3 } }).terminals.right.current, 1e-9, 'the carried state solved, against a cold solve');
});

test("a live device's slider of edits holds one device's model, on this thread and in its worker; the device an edit replaced is released there", { skip: !gc }, async () => {
  const here = live(diode(0.2));
  await here.ready;
  const refs = [new WeakRef(internalsOf(here.device).model)];
  // (read from the tenth edit on: ready's answer holds the first device and the current one another
  // from the first, and the first few grow the heap by about 7 MiB as the code warms up; from there it
  // stays within 1 MiB a tick or ninety)
  for (let k = -10; k < 0; k++) assert.equal((await here.edit(len(k))).info.failed, false);
  refs.push(new WeakRef(internalsOf(here.device).model));
  const h0 = await settle();
  for (let k = 0; k < 30; k++) {
    const { info } = await here.edit(len(k));
    assert.equal(info.failed, false, info.reason);
    assert.equal(info.start, 'carried');
    refs.push(new WeakRef(internalsOf(here.device).model));
  }
  const h1 = await settle();
  assert.ok(h1 - h0 < BOUND, `30 live edits retained ${mib(h1 - h0)} on this thread`);
  // (and the first device's, which ready's answer holds: one, not one a tick)
  assert.deepEqual(await living(refs, 2), [0, 31], 'the models still alive, by tick');
  here.close();

  // in a worker: its own heap, read there (this thread's collections are left alone, so the worker's
  // devices aren't released by this side's FinalizationRegistry: live releases each it replaces)
  const w = heapWorker();
  const there = live(diode(0.2), { worker: () => w });
  try {
    await there.ready;
    const first = there.device;
    for (let k = -10; k < 0; k++) assert.equal((await there.edit(len(k))).info.failed, false);
    await assert.rejects(first.solve(), { name: 'CallError', message: /this device was released \(dev\.release\(\)\), freed in its worker/ }, 'the device the edit replaced is released in the worker');
    const w0 = await w.heap();
    for (let k = 0; k < 30; k++) {
      const { info } = await there.edit(len(k));
      assert.equal(info.failed, false, info.reason);
      assert.equal(info.start, 'carried', 'the last state carried in the worker, by its key, from the device it holds');
    }
    const w1 = await w.heap();
    assert.ok(w1 - w0 < BOUND, `30 live edits retained ${mib(w1 - w0)} in the worker`);
  } finally {
    there.close();
  }
});

test("a slider's solves, each from the last result, hold none before the last two, the warnings read or not: by hand, in live() and from its worker", { skip: !gc }, async () => {
  // (two: the factor kept of the last solve, for the grid's estimate, holds that call's options, and so its from)
  const V = (k) => ({ V: { right: 0.2 + 0.02 * (k % 7) } }), dev = compile(diode());
  let r = dev.solve();
  const refs = [new WeakRef(r)];
  for (let k = 0; k < 12; k++) {
    r = dev.solve({ from: r, ...V(k), ...(k % 3 === 0 && { newtonOnly: true }) });
    assert.equal(r.ok, true, r.reason);
    if (k % 2) assert.ok(Array.isArray(r.warnings));
    refs.push(new WeakRef(r));
  }
  await settle();
  const old = async (refs, first = 0) => (await living(refs, 2 + first)).filter((k) => k < refs.length - 2);
  assert.deepEqual(await old(refs), [], 'older results still alive, by place in the chain');
  for (const worker of [false, nodeWorker]) {
    const lv = live(diode(0.2), { worker });
    try {
      await lv.ready;
      const seen = [new WeakRef(lv.result)];
      for (let k = 0; k < 8; k++) { assert.equal((await lv.set(V(k))).info.failed, false); seen.push(new WeakRef(lv.result)); }
      await settle();
      // (and the first, which ready's answer holds)
      assert.deepEqual(await old(seen, 1), [0], `older results still alive, by tick${worker ? ', from a worker' : ''}`);
    } finally { lv.close(); }
  }
});

test("carry within a lineage goes either way: a sibling's state, and a regrid's carried back to the coarse device", () => {
  const base = compile(diode()), V = { right: 0.3 };
  // siblings: two edits of one device, the first's state onto the second
  const d1 = base.edit({ 'regions/n/length': 1.5e-6 }), d2 = base.edit({ 'regions/p/length': 0.8e-6 });
  const r1 = d1.solve({ V });
  assert.equal(r1.ok, true, r1.reason);
  const m = d2.carry(r1);
  assert.equal(m.ok, true, m.reason);
  const s2 = d2.solve({ from: m });
  assert.equal(s2.ok, true, s2.reason);
  assert.equal(s2.terminals.right.V, 0.3, 'the carried drive');
  near(s2.terminals.right.current, d2.solve({ V }).terminals.right.current, 1e-9, "a sibling's state, carried and solved, against a cold solve");
  // a regrid's state carried back to the coarser device it came from, and on to a sibling of that
  const fine = base.regrid({ hmin: 1e-9, hmax: 20e-9 });
  assert.ok(fine.x.length > base.x.length * 1.5, `${fine.x.length} nodes against ${base.x.length}`);
  const rf = fine.solve({ V });
  for (const dev of [base, d1]) {
    const back = dev.carry(rf);
    assert.equal(back.ok, true, back.reason);
    const b = dev.solve({ from: back });
    assert.equal(b.ok, true, b.reason);
    near(b.terminals.right.current, dev.solve({ V }).terminals.right.current, 1e-9, 'a finer grid\'s state, carried back and solved, against a cold solve');
  }
  // a region added by an edit is refused both ways, naming it: carry would invent or destroy its contents
  const three = base.edit({ regions: [...base.definition.regions, { name: 'p2', material: 'Si', length: 0.5e-6, acceptors: 1e22 }] });
  const r0 = base.solve({ V });
  assert.match(three.carry(r0).reason, /^carry: region 'p2' is new/);
  assert.match(base.carry(three.solve({ V })).reason, /^carry: region 'p2' is gone from the new device/);
  // a device of another compile(): refused (a lineage is one compile()'s), though the names match. (One
  // of the same definition as the state's device is that device, by its key, and takes it as its own.)
  const other = compile(diode());
  assert.throws(() => other.edit({ 'regions/n/length': 1.6e-6 }).carry(r1), { name: 'CallError', message: /^carry: the state is of a device from another compile\(\)/ });
  assert.equal(other.edit({ 'regions/n/length': 1.5e-6 }).carry(r1).carried.same, true);
  // a clone keeps no device: refused where it isn't this device's own state, saying why; a spread copy
  // shares the state's arrays, and carries as it does (twins made by perturbing one word, as
  // advance-gauss-floor's are)
  assert.throws(() => d2.carry(structuredClone(r1.state)), { name: 'CallError', message: /^carry: the state is a copy \(cloned, posted from a Worker, or built from new arrays\) of another device's/ });
  assert.equal(d1.carry(structuredClone(r1.state)).ok, true, "a clone of this device's own state carries, by its key");
  const twin = { ...r1.state, uLo: Float64Array.from(r1.state.uLo, (v) => v + 1e-20) }, t = d2.carry(twin);
  assert.equal(t.ok, true, t.reason);
});

test("src's own edit (carry.js) chains no model either: each holds its parent weakly, and a parent still held carries", { skip: !gc }, async () => {
  const base = compileModel(internalsOf(compile(diode())).meta.def1), start = solve(base, null, { V: { right: 0.3 } });
  assert.equal(start.ok, true, start.reason);
  let m = base;
  const refs = [];
  for (let k = 0; k < 12; k++) { m = editModel(m, len(k)); refs.push(new WeakRef(m)); }
  await settle();
  assert.deepEqual(await living(refs, 1), [11], 'the models still alive, by place in the chain');
  // (a state of the base, held here, carries onto an edit of it: the weak link holds while the base is held)
  const child = editModel(base, len(3)), moved = carryModel(child, start.state);
  assert.equal(moved.ok, true, moved.reason);
});

test("in a worker too: a sibling's state and a regrid's carried back, the same to the last bit as here", async () => {
  const there = await compileInWorker(diode(), { worker: nodeWorker });
  try {
    const here = compile(diode()), V = { right: 0.3 };
    const [d1, d2, fine] = await Promise.all([there.edit({ 'regions/n/length': 1.5e-6 }), there.edit({ 'regions/p/length': 0.8e-6 }), there.regrid({ hmin: 1e-9, hmax: 20e-9 })]);
    const h1 = here.edit({ 'regions/n/length': 1.5e-6 }), h2 = here.edit({ 'regions/p/length': 0.8e-6 }), hf = here.regrid({ hmin: 1e-9, hmax: 20e-9 });
    const sib = await d2.solve({ from: await d2.carry(await d1.solve({ V })) }), back = await there.solve({ from: await there.carry(await fine.solve({ V })) });
    assert.equal(sib.ok && back.ok, true, sib.reason ?? back.reason);
    assert.equal(sib.terminals.right.current, h2.solve({ from: h2.carry(h1.solve({ V })) }).terminals.right.current, "a sibling's");
    assert.equal(back.terminals.right.current, here.solve({ from: here.carry(hf.solve({ V })) }).terminals.right.current, "a regrid's, carried back");
  } finally {
    there.close();
  }
});
