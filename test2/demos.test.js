// Every 2.0 demo page runs in the stand-in DOM, plus shared demo helper checks; page theory tests live in test2/demos-{semis,electrodes,kinetics,cells,neuro}.test.js.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { root, oneX } from '../tools/trees.js';
import { runPage, pageTheory, pageTreeOf, scriptOf } from '../tools/demo-page.js';

// The demo pages on 2.0. Each is a worked example, so it must keep running: its module script runs
// against a stand-in DOM (tools/demo-page.js: inputs take the values written in the page, canvases
// accept anything), through a few animation frames, and must neither throw nor say on the console
// that it has no answer; pages with level diagrams must draw them. Pages that draw their simulation
// against their own theory are held to the claims their text makes. Until the cutover a page is
// 2.0's when its script imports '../src2/' (tools/trees.js), and test/demos.test.js runs the rest
// on 1.x; after it, every page is here.

const demos = join(root, 'demos');
const text = (f) => readFileSync(join(demos, f), 'utf8');
const all = readdirSync(demos).filter((f) => f.endsWith('.html') && f !== 'index.html').sort();
const pages = all.filter((f) => pageTreeOf(text(f)) === (oneX ? 'src2' : 'src'));

for (const page of pages) {
  test(`demos/${page} runs on 2.0`, async () => {
    const r = await runPage(text(page));
    assert.deepEqual(r.errors.map((e) => String(e?.stack ?? e)), []);
    if (/levels\(|profiles\(|levelChart\(/.test(scriptOf(text(page)))) {
      assert.ok(Object.keys(r.svgs).length > 0, 'it draws its level diagram');
      for (const svg of Object.values(r.svgs)) assert.doesNotMatch(svg, /NaN/, 'no NaN in the drawing');
    }
  });
}

// One driftlet per page: a page's imports, and its helpers', are all of its own tree (smoke checks
// the requests a page makes in the browser). The helpers proper, demos/helpers.js and plot.js,
// import neither tree; common.js binds them to 1.x and common2.js to 2.0.
test("each page loads its own tree only, and its tree's helpers", () => {
  const imports = (code) => [...code.matchAll(/^\s*(?:import|export)\s[^;]*?from\s+'([^']+)'/gm)].map((m) => m[1]);
  for (const f of all) {
    const got = imports(scriptOf(text(f))), two = pageTreeOf(text(f)) === 'src2';
    const wrong = got.filter((s) => (two ? s.startsWith('../src/') || s === './common.js' : s.startsWith('../src2/') || s === './common2.js'));
    assert.deepEqual(wrong, [], `demos/${f} runs on ${two ? '2.0 (src2/): its helpers are ./common2.js' : oneX ? '1.x (src/): its helpers are ./common.js' : 'src/ (after the cutover there is no src2/ or common2.js)'}`);
  }
  const helper = (f) => imports(readFileSync(join(demos, f), 'utf8'));
  assert.deepEqual(helper('helpers.js'), []);
  assert.deepEqual(helper('plot.js'), []);
  assert.deepEqual(helper('common.js').filter((s) => !s.startsWith('../src/') && s !== './helpers.js'), []);
  if (oneX) assert.deepEqual(helper('common2.js').filter((s) => !s.startsWith('../src2/') && s !== './helpers.js'), []);
});

// ?t=… jumps a page's first run there, once a page: a restart plays from the start. A page is its
// location, so a stand-in DOM's runs (tools/demo-page.js, states.js comparing both trees in one
// process) each jump, where a process-wide flag jumped the first run alone.
test("jumpTo jumps once a page, and each page's first run", async () => {
  const saved = Object.getOwnPropertyDescriptor(globalThis, 'location');
  const page = () => Object.defineProperty(globalThis, 'location', { value: { search: '?t=55' }, configurable: true, writable: true });
  try {
    page(); // (helpers.js reads it as it loads: ?shot)
    const { jumpTo, jumpPending } = await import(pathToFileURL(join(demos, 'helpers.js')).href);
    for (const run of [1, 2]) {
      if (run > 1) page();
      assert.equal(jumpPending(), true, `run ${run}: pending`);
      assert.equal(jumpTo(), 55, `run ${run}: its first start jumps`);
      assert.equal(jumpPending(), false, `run ${run}: no longer pending`);
      assert.equal(jumpTo(), 0, `run ${run}: a restart plays from the start`);
    }
  } finally {
    if (saved) Object.defineProperty(globalThis, 'location', saved);
    else delete globalThis.location;
  }
});

// demos/plot.js keeps its own copy of driftlet/plot's labelParts (so it loads neither tree): it
// splits every label the pages write, and some harder ones, as both trees' do.
test("demos/plot.js's labels are driftlet/plot's, on every label a page writes", async () => {
  const mine = (await import(pathToFileURL(join(demos, 'plot.js')).href)).labelParts;
  const trees = [(await import(pathToFileURL(join(root, 'src2/plot.js')).href)).labelParts];
  if (oneX) trees.push((await import(pathToFileURL(join(root, 'src/plot.js')).href)).labelParts);
  const labels = new Set(['C_ox', 'c_{Zn²⁺}', 'V_{e⁻}', 'E_{Fn} and E_c', 'a_b_c', 'x_{}', 'c_Na⁺ beside c_Cl⁻', 'J_{n}(x)_2', 'R_s + R_ct, + R_W', '1/(2πR_ct C_dl)', '_', 'plain', '']);
  for (const f of all) for (const m of scriptOf(text(f)).matchAll(/label:\s*'([^'\\]*)'/g)) labels.add(m[1]);
  assert.ok(labels.size > 40, `${labels.size} labels`);
  for (const label of labels) for (const theirs of trees) assert.deepEqual(mine(label), theirs(label), JSON.stringify(label));
});

// common2.js's levels() and profiles() draw a 2.0 result (the randles page's state at rest): the
// species' typeset names and colours from the result's device, its regions' extents, no NaN.
test("common2.js's level diagram and profiles draw a 2.0 result", async () => {
  const { atRest } = await pageTheory(text('randles.html'), ['atRest']);
  const { rest } = atRest({ k0: 1e-2, salt: 100, L: 17.8e-6 });
  const saved = { location: globalThis.location, document: globalThis.document };
  globalThis.location = { search: '' };
  try {
    const { levels, profiles } = await import(pathToFileURL(join(demos, 'common2.js')).href);
    const el = { clientWidth: 600, innerHTML: '' };
    levels(el, rest);
    assert.match(el.innerHTML, /^<svg/);
    assert.doesNotMatch(el.innerHTML, /NaN/);
    assert.ok(el.innerHTML.includes('>Fe³⁺</tspan>'), 'V_{Fe³⁺}: the species typeset from its device, in the label');
    profiles(el, rest, { species: ['Fe3+', 'Fe2+', 'Cl-'], xlim: [0.9e-6, 1.2e-6] });
    assert.match(el.innerHTML, /^<svg/);
    assert.doesNotMatch(el.innerHTML, /NaN/);
    for (const name of ['Fe³⁺', 'Fe²⁺', 'Cl⁻']) assert.ok(el.innerHTML.includes(`>${name}</tspan>`), `c_{${name}} in the legend`);
    for (const band of ['>Pt<', '>stagnant layer (water)<']) assert.ok(el.innerHTML.includes(band), `the region ${band} named over its band`);
  } finally {
    for (const [k, v] of Object.entries(saved)) if (v === undefined) delete globalThis[k];
    else globalThis[k] = v;
  }
});


// The site's sitemap (sitemap.xml, served at marklundeberg.com/driftlet/) lists every demo page.
test('the sitemap lists every demo page', () => {
  const map = readFileSync(join(root, 'sitemap.xml'), 'utf8');
  const listed = [...map.matchAll(/<loc>https:\/\/marklundeberg\.com\/driftlet\/demos\/([^<]*)<\/loc>/g)].map((m) => m[1] || 'index.html');
  assert.deepEqual(listed.sort(), readdirSync(demos).filter((f) => f.endsWith('.html')).sort());
});
