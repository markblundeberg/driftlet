// A demo page's module script run in Node, against a stand-in DOM (1.x's test/demos.test.js's,
// made a tool): its inputs take the values written in the page (or the ones given), canvases
// accept anything, animation frames run a set number of times, and what the page writes is kept:
// each element's text, each SVG it draws, and each chart() it draws (demos/plot.js's), by element id.
// test/demos.test.js runs every page through it (and test/demos-*.test.js run their theory tests); tools/states.js runs a page's two versions.
//
//   runPage(html, { values, query, frames, moves, plot, root, clock, settle, worker }) → { texts, svgs, charts, errors, ms, moved }
//   pageTheory(html, names) → the named bindings of the page-free head of its script
//   controls(html) → the page's inputs and selects: [{ id, type, min, max, step, value, options }]
//   says(html, ...sentences) → asserts that the page's prose has each, as a test of one opens: the quote is the page's
//   versionsOf(page, { new, base }) → the page's versions, [{ tree, html, from, root }]: with base
//     the page in another tree (a directory, or a git ref) and here, else the page here alone
//   treeAt(spec) → a directory holding a tree: spec itself if it's one, else the git ref's files
//
// root (a directory) runs the page against that tree's src/ and demos/ helpers instead of
// this one's: a page on a base tree beside the same page here. clock: 'virtual' reads performance.now()
// and Date.now() off a counter for the run, each read 0.01 ms on from the last (from 0 every run), so
// a frame budget (budgetMs) and a "solved in" readout are a function of the code's own reads, not
// the machine's load: two runs of one tree draw the same numbers, and two trees differ only where
// their code does. The page's ms is then that clock's too. worker: true gives the page a Worker (a
// stand-in: a Node worker_threads thread serving the tree's src/worker-thread.js, whatever URL the
// page starts it with), so a page whose solves go to driftlet/worker runs them there, and the run
// waits until no request to a Worker is unanswered; without it the page has no Worker (as Node
// hasn't), and its offThread is false.

import { pathToFileURL } from 'node:url';
import { join, basename, resolve } from 'node:path';
import { readFileSync, existsSync, statSync, mkdirSync, renameSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { execFileSync } from 'node:child_process';
import { Worker as ThreadWorker } from 'node:worker_threads';
import { root } from './repo.js';

/** The page's module script (a page has one). */
export function scriptOf(html) {
  const m = /<script type="module">([\s\S]*?)<\/script>/.exec(html);
  if (!m) throw new Error('the page has no <script type="module">');
  return m[1];
}

/** The page's prose as it's read: no script, listing or drawing, tags dropped, whitespace collapsed (R<sub>ct</sub> is Rct). */
export function proseOf(html) {
  return html.slice(html.indexOf('<main>'), html.indexOf('</main>'))
    .replace(/<(script|svg|pre)\b[\s\S]*?<\/\1>/g, ' ').replace(/<[^>]*>/g, '')
    .replaceAll('&lt;', '<').replaceAll('&gt;', '>').replaceAll('&#x27;', "'").replaceAll('&amp;', '&').replace(/\s+/g, ' ');
}

/** Throws unless the page's prose has each of these sentences, so that a test quotes what the page says now. */
export function says(html, ...sentences) {
  const prose = proseOf(html);
  for (const s of sentences) if (!prose.includes(s)) throw new Error(`the page no longer says "${s}": bring the check below it up to what it says now`);
}

const at = (path, dir = root) => pathToFileURL(join(dir, path)).href;

/** The script with its imports pointed at the repo's files (a page's own imports are relative to demos/), or another tree's (dir). */
export function resolved(script, { plot, root: dir = root } = {}) {
  const at = (path) => pathToFileURL(join(dir, path)).href;
  return script
    .replaceAll("'../src/", `'${at('src/')}`)
    .replaceAll("'./plot.js'", `'${plot ?? at('demos/plot.js')}'`)
    .replaceAll("'./common.js'", `'${at('demos/common.js')}'`)
    .replaceAll("'./guess.js'", `'${at('demos/guess.js')}'`);
}

const attrs = (tag) => Object.fromEntries([...tag.matchAll(/([\w-]+)(?:="([^"]*)")?/g)].slice(1).map((m) => [m[1], m[2] ?? '']));

/** The page's controls as written: each input (range, number, checkbox, …) and select, with its value. */
export function controls(html) {
  const out = [];
  for (const m of html.matchAll(/<input\b[^>]*>/g)) {
    const a = attrs(m[0]);
    if (!a.id) continue;
    const type = a.type ?? 'text';
    out.push({ id: a.id, type, min: a.min, max: a.max, step: a.step, value: type === 'checkbox' ? 'checked' in a : a.value ?? '' });
  }
  for (const m of html.matchAll(/<select\b([^>]*)>([\s\S]*?)<\/select>/g)) {
    const a = attrs(`<select${m[1]}>`);
    if (!a.id) continue;
    const options = [...m[2].matchAll(/<option\b([^>]*)>([\s\S]*?)<\/option>/g)].map((o) => ({ ...attrs(`<option${o[1]}>`), text: o[2] }));
    const chosen = options.find((o) => 'selected' in o) ?? options[0];
    out.push({ id: a.id, type: 'select', options: options.map((o) => o.value ?? o.text), value: chosen ? chosen.value ?? chosen.text : '' });
  }
  return out;
}

// Anything: every property is another stand-in, calls return one, and assignments are kept.
function anything(record) {
  const kept = {};
  const target = function () {};
  return new Proxy(target, {
    get(_, key) {
      if (key in kept) return kept[key];
      if (key === Symbol.toPrimitive) return (hint) => (hint === 'number' ? 0 : '');
      if (key === 'then') return undefined;
      return (kept[key] = anything(record));
    },
    set(_, key, value) {
      kept[key] = value;
      record?.(key, value);
      return true;
    },
    apply: () => anything(record),
  });
}

// A module Web Worker serving driftlet/worker, stood in for by a Node thread running the tree's
// src/worker-thread.js (dir) on its parentPort. Each request posted is in flight (by its id) until
// its answer comes back (a release, id 0, isn't counted: its answer, if any, is id 0 too).
function standInWorker(dir, flight, started) {
  const thread = pathToFileURL(join(dir, 'src/worker-thread.js')).href;
  const code = `import { parentPort } from 'node:worker_threads';\nimport { serve } from ${JSON.stringify(thread)};\nserve({ postMessage: (m) => parentPort.postMessage(m), addEventListener: (type, fn) => parentPort.on(type, (data) => fn({ data })) });`;
  return class Worker {
    #thread;
    #on = { message: [], error: [] };
    onmessage = null;
    onerror = null;
    constructor() {
      this.#thread = new ThreadWorker(new URL(`data:text/javascript,${encodeURIComponent(code)}`));
      started.push(this.#thread);
      this.#thread.on('message', (data) => {
        flight.ids.delete(data?.id);
        for (const fn of [this.onmessage, ...this.#on.message]) fn?.({ data });
      });
      this.#thread.on('error', (error) => {
        for (const fn of [this.onerror, ...this.#on.error]) fn?.({ error, message: error.message });
      });
    }
    postMessage(m) {
      if (m?.id !== 0) flight.ids.add(m?.id), flight.posted++;
      this.#thread.postMessage(m);
    }
    addEventListener(type, fn) {
      (this.#on[type] ??= []).push(fn);
    }
    terminate() {
      return this.#thread.terminate();
    }
  };
}

let runs = 0;

/**
 * Runs the page's script against the stand-in DOM. `values` sets inputs before the script reads
 * them ({ id: value }; a checkbox's is true or false), `query` is location.search (without '?'),
 * `frames` the animation frames to run (4), `moves` [[id, value], …] made after it settles, each
 * firing 'input' then 'change' and timed, and `plot` a module URL standing in for ./plot.js.
 * Resolves to what the page wrote, by element id: texts (textContent and innerHTML that isn't an
 * SVG), svgs, charts (each chart() call's spec, the last per canvas), errors (thrown, or written
 * to console.error), the load's ms and each move's ms.
 */
export async function runPage(html, { values = {}, query = '', frames = 4, moves = [], plot, settle = 50, root: dir = root, clock = 'real', worker = false } = {}) {
  if (clock !== 'real' && clock !== 'virtual') throw new Error(`runPage: clock is 'real' or 'virtual', got ${clock}`);
  const script = scriptOf(html);
  const texts = {}, svgs = {}, charts = {}, errors = [];
  const ctls = new Map(controls(html).map((c) => [c.id, c]));
  const elements = new Map();
  const element = (id) => {
    if (!elements.has(id)) {
      const handlers = {};
      const el = anything((key, value) => {
        if (key !== 'textContent' && key !== 'innerHTML') return;
        const s = String(value);
        if (s.startsWith('<svg')) svgs[id] = s;
        else texts[id] = s;
      });
      el.id = id;
      const c = ctls.get(id);
      if (c) {
        const v = Object.hasOwn(values, id) ? values[id] : c.value;
        if (c.type === 'checkbox') el.checked = v === true || v === 'true';
        else el.value = String(v);
        for (const k of ['min', 'max', 'step']) if (c[k] !== undefined) el[k] = c[k];
      }
      el.addEventListener = (type, fn) => (handlers[type] ??= []).push(fn);
      el.dispatch = (type) => (handlers[type] ?? []).forEach((fn) => fn({ type, target: el }));
      el.clientWidth = 600;
      el.clientHeight = 300;
      elements.set(id, el);
    }
    return elements.get(id);
  };
  for (const id of Object.keys(values)) if (!ctls.has(id)) throw new Error(`the page has no input or select '${id}' (${[...ctls.keys()].join(', ')})`);
  let frame = 0, pending = 0;
  const flight = { ids: new Set(), posted: 0 }, threads = [];
  const globals = {
    ...(worker ? { Worker: standInWorker(dir, flight, threads) } : {}),
    document: Object.assign(anything(), {
      getElementById: element,
      querySelector: (sel) => (sel === 'script[type="module"]' ? { textContent: script } : anything()),
      createElement: () => anything(),
      head: anything(),
    }),
    location: { search: query ? `?${query}` : '' },
    window: anything(),
    devicePixelRatio: 1,
    getComputedStyle: () => ({ getPropertyValue: () => '' }),
    requestAnimationFrame: (fn) => {
      if (frame++ >= frames) return;
      pending++;
      setTimeout(() => {
        pending--;
        try {
          fn(performance.now());
        } catch (e) {
          errors.push(e);
        }
      }, 0);
    },
    addEventListener: () => {},
    __demoChart: (canvas, spec) => {
      charts[canvas?.id ?? `chart${Object.keys(charts).length}`] = spec;
    },
  };
  // (a page says on the console why it has no answer, as well as on the page: an error here)
  const consoleError = console.error;
  console.error = (...args) => errors.push(args[0] instanceof Error ? args[0] : new Error(args.map(String).join(' ')));
  const saved = {};
  for (const [k, v] of Object.entries(globals)) {
    saved[k] = Object.getOwnPropertyDescriptor(globalThis, k);
    Object.defineProperty(globalThis, k, { value: v, configurable: true, writable: true });
  }
  // (the virtual clock: an own property on the performance object over its prototype's now, and Date.now)
  const realNow = Object.getOwnPropertyDescriptor(performance, 'now'), realDate = Date.now;
  if (clock === 'virtual') {
    let t = 0;
    Object.defineProperty(performance, 'now', { value: () => (t += 0.01), configurable: true, writable: true });
    Date.now = () => 1.7e12 + Math.floor(t);
  }
  let ms = NaN;
  const moved = [];
  // (until no request to a Worker is unanswered, twice 25 ms apart: a page's next request follows
  // its last answer at once, or a macrotask on; then settle again, and again while that brought more
  // requests, as a page's timer after an answer can; ten minutes at most)
  const answered = async () => {
    if (!worker) return;
    for (let k = 0; k < 24000; ) {
      for (let quiet = 0; quiet < 2 && k < 24000; k++) {
        await new Promise((r) => setTimeout(r, 25));
        quiet = flight.ids.size === 0 ? quiet + 1 : 0;
      }
      const posted = flight.posted;
      await new Promise((r) => setTimeout(r, settle));
      if (flight.posted === posted && flight.ids.size === 0) return;
    }
  };
  try {
    // (a comment unique to the run, so each run evaluates the script afresh)
    const src = `${resolved(script, { plot, root: dir })}\n// run ${++runs}`;
    const t0 = performance.now();
    try {
      await import(`data:text/javascript;base64,${Buffer.from(src).toString('base64')}`);
    } catch (e) {
      errors.push(e);
    }
    ms = performance.now() - t0;
    // Animations run their frames, and live() draws its first diagram a few tasks on.
    const drawsLevels = /levels\(|profiles\(|levelChart\(/.test(script);
    for (let k = 0; k < 400 && (pending > 0 || (drawsLevels && Object.keys(svgs).length === 0 && k < 40)); k++) await new Promise((r) => setTimeout(r, 25));
    await new Promise((r) => setTimeout(r, settle));
    await answered();
    for (const [id, value] of moves) {
      const el = element(id);
      if (typeof value === 'boolean') el.checked = value;
      else el.value = String(value);
      const t = performance.now();
      try {
        el.dispatch('input');
        el.dispatch('change');
      } catch (e) {
        errors.push(e);
      }
      moved.push({ id, value, ms: performance.now() - t });
      await new Promise((r) => setTimeout(r, settle));
      await answered();
    }
  } finally {
    await Promise.all(threads.map((w) => w.terminate()));
    console.error = consoleError;
    if (clock === 'virtual') {
      if (realNow) Object.defineProperty(performance, 'now', realNow);
      else delete performance.now;
      Date.now = realDate;
    }
    for (const [k, d] of Object.entries(saved)) {
      if (d) Object.defineProperty(globalThis, k, d);
      else delete globalThis[k];
    }
  }
  return { texts, svgs, charts, errors, ms, moved };
}

/** A stand-in for demos/plot.js that hands each chart() to the run (runPage's charts), then draws it (a tree's own plot.js: dir). */
export const recordingPlotAt = (dir = root) => `data:text/javascript;base64,${Buffer.from(
  `export * from '${at('demos/plot.js', dir)}';\nimport { chart as draw } from '${at('demos/plot.js', dir)}';\nexport function chart(canvas, spec) { globalThis.__demoChart?.(canvas, spec); return draw(canvas, spec); }\n`,
).toString('base64')}`;
export const recordingPlot = recordingPlotAt(root);

/**
 * The page's script up to `// (All above runs without a page`, its helpers' imports dropped,
 * imported with `names` exported: the page's own physics and theory, for its theory test.
 */
export async function pageTheory(html, names) {
  const script = scriptOf(html);
  const cut = script.indexOf('// (All above runs without a page');
  if (cut < 0) throw new Error("the page's script has no '// (All above runs without a page' line to cut its page-free part at");
  const head = resolved(script.slice(0, cut).replace(/^import .*'\.\/(plot|common|guess)\.js';$/gm, ''));
  if (/document\./.test(head)) throw new Error("the page-free part of the script reads the document");
  return import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { ${names.join(', ')} };`).toString('base64')}`);
}

/**
 * A demo page's versions: with `base` (a directory, or a git ref) the page there, run against that
 * tree's src/ and helpers, beside the page here (`new`: a file; by default demos/<page> in the
 * working tree), a speed or solver change's before and after; without it, the page here alone.
 * Each { tree: 'base' | 'work', html, from, root }.
 */
export function versionsOf(page, { new: n, base } = {}) {
  const name = basename(page).replace(/\.html$/, ''), path = `demos/${name}.html`;
  const working = existsSync(join(root, path)) ? readFileSync(join(root, path), 'utf8') : null;
  const here = n ? { html: readFileSync(n, 'utf8'), from: n } : working !== null ? { html: working, from: `${path} (working tree)` } : null;
  if (!here) throw new Error(`no ${path} in the working tree${base === undefined ? '' : ` to compare with ${base}`}`);
  if (base === undefined) return { name, versions: [{ tree: 'work', ...here, root }] };
  const dir = treeAt(base), file = join(dir, path);
  if (!existsSync(file)) throw new Error(`no ${path} in ${base}${dir === resolve(base) ? '' : ` (${dir})`}`);
  return { name, versions: [{ tree: 'base', html: readFileSync(file, 'utf8'), from: `${path} in ${dir === resolve(base) ? dir : `${base} (${dir})`}`, root: dir }, { tree: 'work', ...here, root }] };
}

/**
 * A tree to run pages from: spec itself where it's a directory (a worktree, a snapshot), else a git
 * ref of this repo, its files extracted once into the system's temporary directory (driftlet-tree-<sha>,
 * reused while it's there).
 */
export function treeAt(spec) {
  if (existsSync(spec) && statSync(spec).isDirectory()) return resolve(spec);
  let sha;
  try {
    sha = execFileSync('git', ['-C', root, 'rev-parse', '--verify', `${spec}^{commit}`], { encoding: 'utf8', stdio: ['ignore', 'pipe', 'ignore'] }).trim();
  } catch {
    throw new Error(`${spec} is neither a directory nor a git ref of ${root}`);
  }
  const dir = join(tmpdir(), `driftlet-tree-${sha}`);
  if (existsSync(join(dir, 'package.json'))) return dir;
  // (extracted beside it, then renamed: a run killed halfway leaves no half tree to reuse)
  const part = `${dir}.part-${process.pid}`;
  rmSync(part, { recursive: true, force: true });
  mkdirSync(part, { recursive: true });
  const tar = execFileSync('git', ['-C', root, 'archive', '--format=tar', sha], { maxBuffer: 1 << 30 });
  execFileSync('tar', ['-x', '-C', part], { input: tar });
  renameSync(part, dir);
  return dir;
}
