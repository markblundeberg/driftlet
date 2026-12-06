import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { dirname, join } from 'node:path';
import { pageTreeOf } from '../tools/trees.js';

// Every demo page is a worked example, so it must keep running: its module script runs here
// against a stand-in DOM (inputs take the values written in the page; canvases accept anything),
// through a few animation frames, and must not throw. Pages with level diagrams must draw them.
// These are the pages on 1.x (src/); a page ported to 2.0 (its script imports '../src2/',
// tools/trees.js) runs in test2/demos.test.js, with its theory test in test2/demos-*.test.js.

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const demos = join(root, 'demos');
const pages = readdirSync(demos).filter((f) => f.endsWith('.html') && f !== 'index.html' && pageTreeOf(readFileSync(join(demos, f), 'utf8')) === 'src');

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

for (const page of pages) {
  test(`demos/${page} runs`, async () => {
    const html = readFileSync(join(demos, page), 'utf8');
    const script = /<script type="module">([\s\S]*?)<\/script>/.exec(html)[1];
    const svgs = [];
    const record = (key, value) => key === 'innerHTML' && typeof value === 'string' && value.startsWith('<svg') && svgs.push(value);
    const elements = new Map();
    const element = (id) => {
      if (!elements.has(id)) {
        const el = anything(record);
        const input = new RegExp(`<input id="${id}"[^>]*value="([^"]*)"`).exec(html);
        if (input) el.value = input[1];
        el.addEventListener = () => {};
        el.clientWidth = 600;
        el.clientHeight = 300;
        elements.set(id, el);
      }
      return elements.get(id);
    };
    let frames = 0;
    const errors = [];
    const saved = {};
    const globals = {
      document: Object.assign(anything(record), {
        getElementById: element,
        querySelector: (sel) => (sel === 'script[type="module"]' ? { textContent: script } : anything(record)),
        createElement: () => anything(record),
        head: anything(record),
      }),
      location: { search: '' },
      window: anything(record),
      devicePixelRatio: 1,
      getComputedStyle: () => ({ getPropertyValue: () => '' }),
      requestAnimationFrame: (fn) => {
        if (frames++ < 4) setTimeout(() => {
          try {
            fn();
          } catch (e) {
            errors.push(e);
          }
        }, 0);
      },
      addEventListener: () => {},
    };
    for (const [k, v] of Object.entries(globals)) {
      saved[k] = Object.getOwnPropertyDescriptor(globalThis, k);
      Object.defineProperty(globalThis, k, { value: v, configurable: true, writable: true });
    }
    try {
      const at = (path) => pathToFileURL(join(root, path)).href;
      const src = script
        .replaceAll("'../src/", `'${at('src/')}`)
        .replaceAll("'./plot.js'", `'${at('demos/plot.js')}'`)
        .replaceAll("'./common.js'", `'${at('demos/common.js')}'`);
      await import(`data:text/javascript;base64,${Buffer.from(src).toString('base64')}`);
      // live() and animations finish their work over a few tasks.
      for (let k = 0; k < 40 && (frames < 4 || svgs.length === 0); k++) await new Promise((r) => setTimeout(r, 25));
      await new Promise((r) => setTimeout(r, 50));
    } finally {
      for (const [k, d] of Object.entries(saved)) {
        if (d) Object.defineProperty(globalThis, k, d);
        else delete globalThis[k];
      }
    }
    assert.deepEqual(errors.map((e) => e.stack), []);
    if (/levels\(|profiles\(|levelChart\(/.test(script)) {
      assert.ok(svgs.length > 0, 'it draws its level diagram');
      for (const svg of svgs) assert.doesNotMatch(svg, /NaN/, 'no NaN in the drawing');
    }
  });
}

// Pages that draw their simulation against their own theory say how well they agree: here each one's
// script, up to where it needs a page, is run against the claims its text makes.
async function pageTheory(page, names) {
  const html = readFileSync(join(demos, page), 'utf8');
  assert.equal(pageTreeOf(html), 'src', `demos/${page} runs on 2.0 now: its theory test belongs in test2/demos-*.test.js`);
  const script = /<script type="module">([\s\S]*?)<\/script>/.exec(html)[1];
  const at = (path) => pathToFileURL(join(root, path)).href;
  const head = script
    .slice(0, script.indexOf('// (All above runs without a page'))
    .replace(/^import .*'\.\/(plot|common)\.js';$/gm, '')
    .replaceAll("'../src/", `'${at('src/')}`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  return import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { ${names.join(', ')} };`).toString('base64')}`);
}

// (demos/bistable.html runs on 2.0: its theory test is test2/demos-kinetics.test.js's)
// (demos/frumkin.html runs on 2.0: its theory test is test2/demos-kinetics.test.js's)
// (demos/steps.html runs on 2.0: its theory test is test2/demos-electrodes.test.js's)

// (demos/rde.html runs on 2.0: its theory test is test2/demos-electrodes.test.js's)
// (demos/randles.html runs on 2.0: its theory test is test2/demos-electrodes.test.js's)
// (demos/corrosion.html runs on 2.0: its theory test is test2/demos-kinetics.test.js's)
// (demos/lithium.html runs on 2.0: its theory test is test2/demos-kinetics.test.js's)
// (demos/chidsey.html runs on 2.0: its theory test is test2/demos-kinetics.test.js's)
// (demos/hydrogen.html runs on 2.0: its theory test is test2/demos-kinetics.test.js's)
// (demos/mott-schottky.html runs on 2.0: its theory test is test2/demos-electrodes.test.js's)

// (demos/myelin.html runs on 2.0: its theory test is test2/demos-neuro.test.js's)

// (demos/axon.html runs on 2.0: its theory test is test2/demos-neuro.test.js's)

// (demos/hbt.html runs on 2.0: its theory test is test2/demos-semis.test.js's)
// (demos/mos.html and demos/saturation.html run on 2.0: their theory tests are in test2/demos-semis.test.js and test2/demos-cells.test.js)

// The site's sitemap (sitemap.xml, served at marklundeberg.com/driftlet/) lists every demo page.
test('the sitemap lists every demo page', () => {
  const map = readFileSync(join(root, 'sitemap.xml'), 'utf8');
  const listed = [...map.matchAll(/<loc>https:\/\/marklundeberg\.com\/driftlet\/demos\/([^<]*)<\/loc>/g)].map((m) => m[1] || 'index.html');
  assert.deepEqual(listed.sort(), readdirSync(demos).filter((f) => f.endsWith('.html')).sort());
});

// (demos/charging-starter.html runs on 2.0: its theory test is test2/demos-cells.test.js's)

// (demos/solar-starter.html runs on 2.0: its theory test is test2/demos-semis.test.js's)
