// A demo page's module script run in Node, against a stand-in DOM (1.x's test/demos.test.js's,
// made a tool): its inputs take the values written in the page (or the ones given), canvases
// accept anything, animation frames run a set number of times, and what the page writes is kept:
// each element's text, each SVG it draws, and each chart() it draws (demos/plot.js's), by element id.
// test2/demos.test.js runs every 2.0 page through it; tools/states.js runs a page's two versions.
//
//   runPage(html, { values, query, frames, moves, plot }) → { texts, svgs, charts, errors, ms, moved }
//   pageTheory(html, names) → the named bindings of the page-free head of its script
//   controls(html) → the page's inputs and selects: [{ id, type, min, max, step, value, options }]
//   versionsOf(page, { old, new }) → the page's 1.x and 2.0 versions, [{ tree, html, from }]

import { pathToFileURL } from 'node:url';
import { join, basename } from 'node:path';
import { readFileSync, existsSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { root, pageTreeOf } from './trees.js';

export { pageTreeOf };

/** The page's module script (a page has one). */
export function scriptOf(html) {
  const m = /<script type="module">([\s\S]*?)<\/script>/.exec(html);
  if (!m) throw new Error('the page has no <script type="module">');
  return m[1];
}

const at = (path) => pathToFileURL(join(root, path)).href;

/** The script with its imports pointed at the repo's files (a page's own imports are relative to demos/). */
export function resolved(script, { plot } = {}) {
  return script
    .replaceAll("'../src/", `'${at('src/')}`)
    .replaceAll("'../src2/", `'${at('src2/')}`)
    .replaceAll("'./plot.js'", `'${plot ?? at('demos/plot.js')}'`)
    .replaceAll("'./common.js'", `'${at('demos/common.js')}'`)
    .replaceAll("'./common2.js'", `'${at('demos/common2.js')}'`);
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
export async function runPage(html, { values = {}, query = '', frames = 4, moves = [], plot, settle = 50 } = {}) {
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
  const globals = {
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
  let ms = NaN;
  const moved = [];
  try {
    // (a comment unique to the run, so each run evaluates the script afresh)
    const src = `${resolved(script, { plot })}\n// run ${++runs}`;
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
    }
  } finally {
    console.error = consoleError;
    for (const [k, d] of Object.entries(saved)) {
      if (d) Object.defineProperty(globalThis, k, d);
      else delete globalThis[k];
    }
  }
  return { texts, svgs, charts, errors, ms, moved };
}

/** A stand-in for demos/plot.js that hands each chart() to the run (runPage's charts), then draws it. */
export const recordingPlot = `data:text/javascript;base64,${Buffer.from(
  `export * from '${at('demos/plot.js')}';\nimport { chart as draw } from '${at('demos/plot.js')}';\nexport function chart(canvas, spec) { globalThis.__demoChart?.(canvas, spec); return draw(canvas, spec); }\n`,
).toString('base64')}`;

/**
 * The page's script up to `// (All above runs without a page`, its helpers' imports dropped,
 * imported with `names` exported: the page's own physics and theory, for its theory test.
 */
export async function pageTheory(html, names) {
  const script = scriptOf(html);
  const cut = script.indexOf('// (All above runs without a page');
  if (cut < 0) throw new Error("the page's script has no '// (All above runs without a page' line to cut its page-free part at");
  const head = resolved(script.slice(0, cut).replace(/^import .*'\.\/(plot|common2?)\.js';$/gm, ''));
  if (/document\./.test(head)) throw new Error("the page-free part of the script reads the document");
  return import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { ${names.join(', ')} };`).toString('base64')}`);
}

/**
 * A demo page's two versions while it's ported: 1.x's (`old`: a file, or the page at a git rev;
 * by default the newest commit at which demos/<page> imported '../src/', or the working tree's
 * page while it still does) and 2.0's (`new`: a file; by default the working tree's page once it
 * imports '../src2/'). Each { tree: '1.x' | '2.0', html, from }; one of them may be missing.
 */
export function versionsOf(page, { old: o, new: n } = {}) {
  const name = basename(page).replace(/\.html$/, ''), path = `demos/${name}.html`;
  const git = (...a) => execFileSync('git', ['-C', root, ...a], { encoding: 'utf8', maxBuffer: 64 << 20 });
  const working = existsSync(join(root, path)) ? readFileSync(join(root, path), 'utf8') : null;
  let old = null;
  if (o && existsSync(o)) old = { html: readFileSync(o, 'utf8'), from: o };
  else if (o) old = { html: git('show', `${o}:${path}`), from: `${path} at ${o}` };
  else if (working && pageTreeOf(working) === 'src') old = { html: working, from: `${path} (working tree)` };
  else {
    for (const rev of git('log', '--format=%H', '--', path).split('\n').filter(Boolean)) {
      let html;
      try {
        html = git('show', `${rev}:${path}`);
      } catch {
        continue;
      }
      if (pageTreeOf(html) === 'src') {
        old = { html, from: `${path} at ${rev.slice(0, 7)}` };
        break;
      }
    }
  }
  const neu = n ? { html: readFileSync(n, 'utf8'), from: n } : working && pageTreeOf(working) === 'src2' ? { html: working, from: `${path} (working tree)` } : null;
  const versions = [old && { tree: '1.x', ...old }, neu && { tree: '2.0', ...neu }].filter(Boolean);
  if (versions.length === 0) throw new Error(`no version of ${path} to run`);
  for (const v of versions) if (pageTreeOf(v.html) !== (v.tree === '2.0' ? 'src2' : 'src')) throw new Error(`${v.from} isn't a ${v.tree} page (by its imports, tools/trees.js)`);
  return { name, versions };
}
