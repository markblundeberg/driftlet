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
// tools/trees.js) runs in test2/demos.test.js, with its theory test.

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
  assert.equal(pageTreeOf(html), 'src', `demos/${page} runs on 2.0 now: its theory test belongs in test2/demos.test.js`);
  const script = /<script type="module">([\s\S]*?)<\/script>/.exec(html)[1];
  const at = (path) => pathToFileURL(join(root, path)).href;
  const head = script
    .slice(0, script.indexOf('// (All above runs without a page'))
    .replace(/^import .*'\.\/(plot|common)\.js';$/gm, '')
    .replaceAll("'../src/", `'${at('src/')}`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  return import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { ${names.join(', ')} };`).toString('base64')}`);
}

// (demos/bistable.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/frumkin.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/steps.html runs on 2.0: its theory test is test2/demos.test.js's)

// (demos/rde.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/randles.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/corrosion.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/lithium.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/chidsey.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/hydrogen.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/mott-schottky.html runs on 2.0: its theory test is test2/demos.test.js's)

test('demos/myelin.html: the spikes against the compartmental cables in its script, as the page says', async () => {
  const { Device } = await import('../src/index.js');
  const { cable, myelinated, bare, SETTLE } = await pageTheory('myelin.html', ['cable', 'myelinated', 'bare', 'SETTLE']);
  // when the spike crosses −30 mV at the cable's points, simulated from rest, against the cable
  const arrivals = (def, th) => {
    const d = new Device(def(false));
    d.advance(SETTLE, { tol: 1e-4 });
    d.set(def(true));
    const end = d.solution().x.at(-1), probes = th.x.filter((x) => x <= end).map((x) => ({ x, quantity: 'phi' }));
    const { t, probes: pr } = d.advance(SETTLE + 2e-3, { tol: 1e-5, probes }).trace;
    return probes.map((_, j) => {
      for (let i = 1; i < t.length; i++) if (pr[j][i - 1] < -0.03 && pr[j][i] >= -0.03) return t[i - 1] + ((t[i] - t[i - 1]) * (-0.03 - pr[j][i - 1])) / (pr[j][i] - pr[j][i - 1]) - SETTLE;
      return NaN;
    });
  };
  const last = (a, th) => {
    const k = a.findLastIndex(Number.isFinite);
    return { sim: a[k], cable: th.t[k] };
  };
  // within 1.5 µs at every point (0.477 ms to 1.9 cm at the defaults; 50 wraps, settling slowest), the bare axon within 4 µs
  const worst = (a, th) => Math.max(...a.map((v, j) => (Number.isFinite(v) ? Math.abs(v - th.t[j]) : 0)));
  for (const p of [{ wraps: 200, Lint: 1e-3, gNode: 5 }, { wraps: 50, Lint: 1e-3, gNode: 5 }]) {
    const th = cable(p), a = arrivals((on) => myelinated(p, on), th);
    assert.ok(worst(a, th) < 1.5e-6 && a.filter(Number.isFinite).length > 30, `${p.wraps} wraps: ${worst(a, th)} s`);
    if (p.wraps === 200) assert.ok(Math.abs(last(a, th).sim - 0.477e-3) < 1e-6);
  }
  const tb = cable({}, { bare: true }), b = arrivals(bare, tb);
  assert.ok(worst(b, tb) < 4e-6, `bare: ${worst(b, tb)} s`);
  // the speeds the text quotes: conduction velocities on the cable three times as long (the simulation
  // follows the cable), and the readout's 1 cm over the time from the pulse at the defaults
  const { velocity } = await pageTheory('myelin.html', ['velocity']);
  const near = (got, want, tol) => assert.ok(Math.abs(got - want) < tol, `${got} m/s for ${want}`);
  const v = (wraps, Lint, gNode) => velocity({ wraps, Lint: Lint * 1e-3, gNode }, { dt: 1e-6 });
  near(v(200, 1, 5), 34.2, 0.2);
  near(v(200, 1, 1), 15.8, 0.2);
  near(v(794, 1, 5), 68.7, 0.4);
  assert.ok(Number.isNaN(v(28.2, 1, 5)) && Math.abs(v(31.6, 1, 5) - 7.1) < 0.3);
  near(v(200, 0.5, 5), 35.9, 0.3);
  near(v(200, 3, 5), 26.9, 0.3);
  const th = cable({ wraps: 200, Lint: 1e-3, gNode: 5 }), x = 10 * 1.001e-3 + 0.5e-6;
  near(x / th.t[th.x.findIndex((xx) => Math.abs(xx - x) < 1e-12)], 35, 0.3);
});

test('demos/axon.html: the spike against the space-clamped Hodgkin–Huxley equations in its script, as the page says', async () => {
  const { Device } = await import('../src/index.js');
  const { axon, hhODE, stimulus, stimOn, SPACES } = await pageTheory('axon.html', ['axon', 'hhODE', 'stimulus', 'stimOn', 'SPACES']);
  // the open sea water: from each pulse, the peak within 1 mV and the upstroke (−30 mV) within 40 µs
  const space = SPACES.open, up = (ts, Vs) => {
    for (let i = 1; i < ts.length; i++) if (Vs[i - 1] < -0.03 && Vs[i] >= -0.03) return ts[i - 1] + ((ts[i] - ts[i - 1]) * (-0.03 - Vs[i - 1])) / (Vs[i] - Vs[i - 1]);
    return NaN;
  };
  for (const p of [{ I: 0.1, period: 25e-3, T: 279.45, na: 1, k: 1, space: 'open' }, { I: 0.1, period: 25e-3, T: 293.15, na: 1, k: 1, space: 'open' }, { I: 1, period: 25e-3, T: 279.45, na: 1, k: 0.2, space: 'open' }]) {
    const probes = [{ x: space.x, quantity: 'phi', region: space.outside }, { x: space.x, quantity: 'phi', region: 'axoplasm' }, ...['m', 'h', 'n'].map((g) => ({ interface: space.face, gate: g }))];
    const d = new Device(axon(p));
    d.advance(space.settle, { tol: 1e-4 });
    d.set({ ports: { stim: { I: stimulus(p) } } });
    const { t, probes: pr } = d.advance(space.settle + 2 * p.period - 1e-3, { tol: 1e-4, dtMax: 5e-5, probes }).trace;
    const k0 = t.findIndex((x, k) => k > 0 && stimOn(x, p) && !stimOn(t[k - 1], p)), V = t.map((_, k) => pr[1][k] - pr[0][k]);
    const ode = hhODE(p, { t0: t[k0], V: V[k0], m: pr[2][k0], h: pr[3][k0], n: pr[4][k0] }, t[k0] + 0.9 * p.period);
    const ts = t.slice(k0), vs = V.slice(k0), peak = Math.max(...vs), odePeak = Math.max(...ode.V);
    assert.ok(peak > -0.02 && Math.abs(peak - odePeak) < 1e-3, `${JSON.stringify(p)}: peak ${peak} vs ${odePeak}`); // (fired; at 20 °C it barely reaches −9 mV)
    assert.ok(Math.abs(up(ts, vs) - up(ode.t, ode.V)) < 40e-6, `${JSON.stringify(p)}: upstroke ${up(ts, vs)} vs ${up(ode.t, ode.V)}`);
  }
});

// (demos/hbt.html runs on 2.0: its theory test is test2/demos.test.js's)
// (demos/mos.html and demos/saturation.html run on 2.0: their theory tests are test2/demos.test.js's)

// The site's sitemap (sitemap.xml, served at marklundeberg.com/driftlet/) lists every demo page.
test('the sitemap lists every demo page', () => {
  const map = readFileSync(join(root, 'sitemap.xml'), 'utf8');
  const listed = [...map.matchAll(/<loc>https:\/\/marklundeberg\.com\/driftlet\/demos\/([^<]*)<\/loc>/g)].map((m) => m[1] || 'index.html');
  assert.deepEqual(listed.sort(), readdirSync(demos).filter((f) => f.endsWith('.html')).sort());
});

// (demos/charging-starter.html runs on 2.0: its theory test is test2/demos.test.js's)

// (demos/solar-starter.html runs on 2.0: its theory test is test2/demos.test.js's)
