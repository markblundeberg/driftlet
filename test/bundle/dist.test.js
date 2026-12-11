// The bundle in dist/ (npm run build), as a page uses it: every entry loaded from dist/, beside src/'s
// own copy for comparison. Run by npm run test:dist after a build (CI's bundle job, prepublishOnly).
// - the entries share one engine: a result index's device made is one kit's check, dissipation,
//   traces, speciesRole and plot's bandDiagram take, and worker's devices and errors are the same
//   classes as index's (esbuild's split chunks; jsDelivr's +esm bundles each entry alone, and
//   check(r) across two of them refuses the result);
// - compileInWorker with no worker given starts dist/worker-thread.js (its URL from import.meta.url
//   inside a chunk) and returns the same result, to the bit;
// - every refusal a user sees reads as src's: the error's name, its message, its class's name and its
//   instanceof (minifying renames nothing a user reads: esbuild's --keep-names, no mangling);
// - dist/'s result handed to src/'s kit is refused as another copy's (two copies on one page).
// The numbers themselves: every docs example and demo test run on dist/ (tools/dist-test.js).
import { test, after } from 'node:test';
import assert from 'node:assert/strict';
import { existsSync, readFileSync } from 'node:fs';
import { inspect } from 'node:util';
import { resolveObjectURL } from 'node:buffer';
import { Worker as NodeWorker } from 'node:worker_threads';

assert.ok(existsSync(new URL('../../dist/index.js', import.meta.url)), 'dist/ has no bundle: npm run build first');
const load = async (dir) => ({
  index: await import(`../../${dir}/index.js`), kit: await import(`../../${dir}/kit.js`),
  plot: await import(`../../${dir}/plot.js`), worker: await import(`../../${dir}/worker.js`),
});
const dist = await load('dist'), src = await load('src');

const pn = ({ kit, index: { units } }) => ({
  T: 300,
  library: [kit.semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(2), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(2), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: kit.ohmic({ V: 0 }), right: kit.ohmic({ V: 0 }) },
  grid: { hmin: units.nm(0.5), hmax: units.nm(20) },
});

test("one engine: index's result is kit's and plot's, and the README's numbers come out", () => {
  const { index, kit, plot } = dist;
  const dev = index.compile(pn(dist));
  const eq = dev.solve(), on = dev.solve({ from: eq, V: { right: 0.4 } });
  assert.equal((eq.phi[0] - eq.phi.at(-1)).toFixed(4), '0.7702');
  assert.equal(on.terminals.right.current.toFixed(2), '21.39');
  assert.equal(kit.check(on).ok, true);
  const d = kit.dissipation(on);
  assert.ok(Math.abs(d.total - on.terminals.right.current * 0.4) <= 1e-6 * d.total, `dissipation ${d.total} against I·V`);
  assert.ok(kit.traces(on).series.length > 0);
  assert.equal(kit.speciesRole(on, 'e-').role, 'electron');
  assert.match(plot.bandDiagram(on), /^<svg/);
  // (the same numbers as src's, to the bit)
  const s = src.index.compile(pn(src)).solve({ V: { right: 0.4 } }), b = dev.solve({ V: { right: 0.4 } });
  assert.deepEqual(Array.from(b.phi), Array.from(s.phi));
  assert.equal(b.terminals.right.current, s.terminals.right.current);
});

test("compileInWorker starts dist/worker-thread.js, and its device's results and errors are index's", async () => {
  // (a browser's Worker, stood in for by a Node worker serving the module it's given. A file: URL's
  // origin is 'null', so worker-device.js starts it as from an opaque origin, through a classic blob:
  // script that imports the thread dynamically: that URL is read out of the script)
  const urls = [];
  globalThis.Worker = class {
    constructor(url, opts) {
      assert.equal(opts, undefined, 'a classic Worker');
      const pending = [], on = [];
      this.started = resolveObjectURL(String(url)).text().then((code) => {
        urls.push(JSON.parse(/\bimport\(("[^"]*")\)/.exec(code)[1]));
        this.w = new NodeWorker(new URL('./serve-worker.js', import.meta.url), { workerData: { url: urls.at(-1) } });
        for (const [type, fn] of on) this.w.on(type, type === 'message' ? (data) => fn({ data }) : fn);
        for (const m of pending) this.w.postMessage(m);
      });
      this.on = on; this.pending = pending;
    }
    addEventListener(type, fn) { if (this.w) this.w.on(type, type === 'message' ? (data) => fn({ data }) : fn); else this.on.push([type, fn]); }
    postMessage(m) { if (this.w) this.w.postMessage(m); else this.pending.push(m); }
    terminate() { return this.started.then(() => this.w.terminate()); }
  };
  const origin = Object.getOwnPropertyDescriptor(globalThis, 'origin');
  globalThis.origin = 'null';
  after(() => { delete globalThis.Worker; if (origin) Object.defineProperty(globalThis, 'origin', origin); else delete globalThis.origin; });
  const w = await dist.worker.compileInWorker(pn(dist));
  try {
    assert.deepEqual(urls.slice(0, 1), [new URL('../../dist/worker-thread.js', import.meta.url).href]);
    const there = await w.solve({ V: { right: 0.4 } }), here = dist.index.compile(pn(dist)).solve({ V: { right: 0.4 } });
    assert.deepEqual(Array.from(there.phi), Array.from(here.phi));
    assert.equal(there.terminals.right.current, here.terminals.right.current);
    assert.equal(dist.kit.check(there).ok, true);
    await assert.rejects(w.solve({ bogus: 1 }), (e) => e instanceof dist.index.CallError && e.name === 'CallError');
    await assert.rejects(dist.worker.compileInWorker({ T: 300 }), (e) => e instanceof dist.index.DefinitionError);
  } finally {
    w.close();
  }
});

// Calls each copy refuses, the same calls on each: name, message, class name and instanceof compared.
const REFUSALS = {
  'compile with no T': ({ index }) => index.compile({}),
  'compile, a region with no name': (m) => m.index.compile({ ...pn(m), regions: [{ material: 'Si', length: 1e-6 }] }),
  'solve, an unknown option': (m) => m.index.compile(pn(m)).solve({ bogus: 1 }),
  'solve, V at no terminal': (m) => m.index.compile(pn(m)).solve({ V: { middle: 0.1 } }),
  "1.x's new Device": ({ index }) => new index.Device({}),
  "1.x's dev.set": (m) => m.index.compile(pn(m)).set({}),
  "1.x's r.current": (m) => m.index.compile(pn(m)).solve().current,
  'a field added to a device': (m) => { m.index.compile(pn(m)).note = 1; },
  'semiconductor of nothing known': ({ kit }) => kit.semiconductor('Unobtainium'),
  "1.x's check(dev, r)": (m) => { const dev = m.index.compile(pn(m)); m.kit.check(dev, dev.solve()); },
  'traces of a clone': (m) => m.kit.traces(structuredClone(m.index.compile(pn(m)).solve())),
  'bandDiagram of nothing': ({ plot }) => plot.bandDiagram({}),
  'ohmic, V not a number': ({ kit }) => kit.ohmic({ V: 'x' }),
  // (a budget spent: the wall time in its reason differs from run to run, and is left out)
  "a failed solve's phi": (m) => m.index.compile(pn(m)).solve({ V: { right: 0.4 }, budgetMs: 0.01 }).phi,
};
const outcome = (m, call) => {
  try {
    call(m);
    return { threw: false };
  } catch (e) {
    const classes = { CallError: m.index.CallError, ResultError: m.index.ResultError, DefinitionError: m.index.DefinitionError, KitError: m.kit.KitError, TypeError, RangeError };
    const own = Object.keys(classes).filter((k) => e instanceof classes[k]);
    return { name: e.name, message: e.message.replace(/\d+(\.\d+)? ms/g, 'X ms'), constructor: e.constructor.name, instanceOf: own };
  }
};

test('every refusal reads as src gives it: name, message, class and instanceof', () => {
  for (const [what, call] of Object.entries(REFUSALS)) {
    const a = outcome(src, call), b = outcome(dist, call);
    assert.equal(a.threw, undefined, `${what}: src refused nothing`);
    assert.deepEqual(b, a, what);
  }
  // (the classes, the device and the Worker's device show their own names, as src's)
  const dev = dist.index.compile(pn(dist));
  assert.equal(inspect(dev).split(' ')[0], inspect(src.index.compile(pn(src))).split(' ')[0]);
  for (const k of ['CallError', 'ResultError', 'DefinitionError']) assert.equal(dist.index[k].name, k);
  assert.equal(dist.kit.KitError.name, 'KitError');
  assert.equal(dist.worker.WorkerDevice.name, 'WorkerDevice');
});

test("dist/'s result in src/'s kit, and src/'s in dist/'s, is refused as another copy's", () => {
  const theirs = dist.index.compile(pn(dist)).solve(), mine = src.index.compile(pn(src)).solve();
  assert.throws(() => src.kit.check(theirs), { name: 'KitError', message: /^check: this solve result comes from another copy of driftlet/ });
  assert.throws(() => dist.kit.check(mine), { name: 'KitError', message: /^check: this solve result comes from another copy of driftlet/ });
  assert.throws(() => src.index.compile(pn(src)).solve({ from: theirs }), { name: 'CallError', message: /^solve: this solve result comes from another copy/ });
});

test("npm's tarball carries dist/ whole, beside src/, and nothing stray", async () => {
  const { execFileSync } = await import('node:child_process');
  const { readdirSync } = await import('node:fs');
  const root = new URL('../../', import.meta.url);
  const [pack] = JSON.parse(execFileSync('npm', ['pack', '--dry-run', '--json', '--ignore-scripts'], { cwd: root, encoding: 'utf8', stdio: ['ignore', 'pipe', 'ignore'] }));
  const files = pack.files.map((f) => f.path);
  const tops = new Set(files.map((p) => p.split('/')[0]));
  for (const t of tops) assert.ok(['LICENSE', 'README.md', 'package.json', 'llms.txt', 'src', 'dist', 'docs', 'types'].includes(t), `the tarball has ${t}`);
  const built = readdirSync(new URL('dist/', root));
  assert.deepEqual(files.filter((p) => p.startsWith('dist/')).map((p) => p.slice(5)).sort(), [...built].sort(), "the tarball's dist/ is the build's");
  for (const f of built) assert.match(f, /\.js(\.map)?$/);
  for (const f of built.filter((f) => f.endsWith('.js'))) assert.ok(built.includes(`${f}.map`), `${f} has its map`);
  for (const e of ['index.js', 'kit.js', 'plot.js', 'worker.js', 'worker-thread.js']) assert.ok(built.includes(e), `dist/${e}`);
  // (each map points into src/, which ships beside it, at the same version on a CDN)
  for (const f of built.filter((f) => f.endsWith('.map'))) {
    const map = JSON.parse(readFileSync(new URL(`dist/${f}`, root), 'utf8'));
    for (const s of map.sources) assert.ok(files.includes(new URL(s, new URL('dist/', root)).href.slice(root.href.length)), `${f}: ${s}`);
  }
});

test('dist/worker-thread.js has no static import: its chunk is imported dynamically, as a script (a canvas allows a Worker only from blob:, and Firefox fetches a dynamically imported module\'s static imports as a worker)', () => {
  const code = readFileSync(new URL('../../dist/worker-thread.js', import.meta.url), 'utf8');
  assert.doesNotMatch(code, /(^|[;}\s])import\s*[{*"]/, 'a static import');
  assert.match(code.split('\n')[0], /;const\{[^}]*\bcompile\b[^}]*\}=await import\("\.\/chunk-[\w-]+\.js"\);$/);
  // (started on the thread directly, a module Worker dispatches messages during that await to no one: the
  // thread holds them until it serves, unless driftlet's boot script holds them, as driftletBoot says)
  assert.match(code.split('\n')[0], /^const __held=.*!globalThis\.driftletBoot\?\[\]:null.*addEventListener\("message",__hold\);const\{/);
  assert.match(code, /\bserve\(globalThis\);[^\n]*\nif\(__held\)\{removeEventListener\("message",__hold\);for\(const data of __held\)dispatchEvent\(new MessageEvent\("message",\{data\}\)\)\}\n\/\/# sourceMappingURL/);
  // (the source map shifted a line with it: the thread's first mapped line is its second)
  const map = JSON.parse(readFileSync(new URL('../../dist/worker-thread.js.map', import.meta.url), 'utf8'));
  assert.match(map.mappings, /^;[^;]/);
});
