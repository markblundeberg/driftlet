// Two copies of driftlet on one page: a bundle beside /src/, two of jsDelivr's +esm bundles (each
// entry's bundled alone, the engine in each), or two versions. Each copy keeps its own results, so a
// result one copy made, handed to the other's helpers or verbs, has no device there. It is refused
// saying so and naming the fix (load every entry from one place), not as "a copy (spread, cloned or
// posted)": the result is the one a call returned, and the user did nothing to it. A spread, cloned
// or posted copy keeps its own refusal, word for word (docs/migration.md quotes it).
//
// The second copy here is src/ copied to a temporary folder and imported from there: its own module
// graph, as a second bundle's is.
import { test, after } from 'node:test';
import assert from 'node:assert/strict';
import { cpSync, mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { compile, units, CallError } from '../src/index.js';
import { ohmic, semiconductor, KitError, check, dissipation, traces, speciesRole, particles, polarization } from '../src/kit.js';

const dir = mkdtempSync(join(tmpdir(), 'driftlet-copy-'));
after(() => rmSync(dir, { recursive: true, force: true }));
cpSync(fileURLToPath(new URL('../src/', import.meta.url)), join(dir, 'src'), { recursive: true });
writeFileSync(join(dir, 'package.json'), '{ "type": "module" }\n');
const other = await import(pathToFileURL(join(dir, 'src/index.js')).href);
const otherKit = await import(pathToFileURL(join(dir, 'src/kit.js')).href);

// (the README's pn junction, coarser)
const def = (kit) => ({
  T: 300,
  library: [kit.semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(2), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(2), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: kit.ohmic({ V: 0 }), right: kit.ohmic({ V: 0 }) },
  grid: { hmin: units.nm(2), hmax: units.nm(50) },
});
const here = compile(def({ ohmic, semiconductor }));
const there = other.compile(def(otherKit));
const theirs = there.solve();
assert.equal(theirs.ok, true);

// the refusal: the helper's own name and the result's kind first, then the cause and the fix
const ANOTHER = (fn, kind = 'solve') => new RegExp(`^${fn}: this ${kind} result comes from another copy of driftlet loaded beside this one .*load every entry .* from one place`);
const refuses = (fn, call, kind) => assert.throws(call, (e) => {
  assert.match(e.message, ANOTHER(fn, kind));
  assert.doesNotMatch(e.message, /spread, cloned or posted/);
  return true;
});

test("the kit's helpers refuse another copy's result, saying so", () => {
  refuses('check', () => check(theirs));
  refuses('dissipation', () => dissipation(theirs));
  refuses('traces', () => traces(theirs));
  refuses('speciesRole', () => speciesRole(theirs, 'e-'));
  refuses('particles', () => particles(theirs, {}));
  refuses('polarization', () => polarization(theirs, { interface: 'n|p' }, [0, 0.1]));
});

test("a device's verbs refuse another copy's result as from, and carry refuses it, saying so", () => {
  refuses('solve', () => here.solve({ from: theirs }));
  refuses('advance', () => here.advance({ from: theirs, by: 1e-9 }));
  refuses('carry', () => here.carry(theirs));
  // (its state is plain data, and a state belongs to its model by key: the same definition takes it)
  assert.equal(here.solve({ from: theirs.state }).ok, true);
});

test('the other way round too, and each copy takes its own', () => {
  const mine = here.solve();
  assert.throws(() => otherKit.check(mine), (e) => e instanceof otherKit.KitError && ANOTHER('check').test(e.message));
  assert.equal(check(mine).ok, true);
  assert.equal(otherKit.check(theirs).ok, true);
  // (each copy's error classes are its own: an instanceof across copies is false, which is why the
  // fix is one copy)
  assert.throws(() => check(theirs), (e) => !(e instanceof otherKit.KitError) && e instanceof KitError);
  assert.throws(() => here.solve({ from: theirs }), (e) => !(e instanceof other.CallError) && e instanceof CallError);
});

test("a copy of a result, spread or cloned, keeps the copy refusal, word for word", () => {
  const mine = here.solve();
  assert.throws(() => check({ ...mine }), { message: 'check: this solve result is a copy (spread, cloned or posted), which no longer knows its device: check the result the call returned' });
  assert.throws(() => check({ ...theirs }), { message: 'check: this solve result is a copy (spread, cloned or posted), which no longer knows its device: check the result the call returned' });
  assert.throws(() => traces(structuredClone(theirs)), { message: /^traces: this solve result is a copy \(spread, cloned or posted from a Worker\)/ });
});

test("a WorkerDevice refuses another copy's result as from, and carry refuses it, saying so", async () => {
  const { compileInWorker } = await import('../src/worker.js');
  const { nodeWorker } = await import('./worker-fixtures.js');
  const w = await compileInWorker(def({ ohmic, semiconductor }), { worker: nodeWorker });
  try {
    for (const [fn, call] of [['solve', () => w.solve({ from: theirs })], ['carry', () => w.carry(theirs)]]) {
      await assert.rejects(call, (e) => e instanceof CallError && ANOTHER(fn).test(e.message));
    }
    assert.equal((await w.solve({ from: theirs.state })).ok, true);
  } finally {
    w.close();
  }
});
