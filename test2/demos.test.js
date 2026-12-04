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

test('demos/randles.html: the Randles circuit, from the physics, is the simulated spectrum, as the page says', async () => {
  const { atRest, randles, fs } = await pageTheory(text('randles.html'), ['atRest', 'randles', 'fs']);
  // "under 1% across these controls" (the corners of the sliders, and the middle)
  for (const p of [{ k0: 1, salt: 10, L: 3.2e-6 }, { k0: 1, salt: 10, L: 316e-6 }, { k0: 1e-4, salt: 1000, L: 316e-6 }, { k0: 1e-4, salt: 10, L: 3.2e-6 }, { k0: 1e-2, salt: 100, L: 17.8e-6 }]) {
    const { dev, rest } = atRest(p), th = randles(p), { Z } = dev.impedance({ from: rest, terminal: 'left', f: fs });
    const worst = Math.max(...fs.map((f, k) => {
      const z = th.Z(f);
      return Math.hypot(Z.re[k] - z.re, Z.im[k] - z.im) / Math.hypot(z.re, z.im);
    }));
    assert.ok(worst < 1e-2, `${JSON.stringify(p)}: within ${worst}`);
    // ("the double layer ... is set to have no charge at rest": zero charge stated against the couple)
    const charge = rest.electrodes['Pt|stagnant layer'].charge;
    assert.ok(Math.abs(charge) < 1e-12, `${JSON.stringify(p)}: the face's charge at rest, ${charge} C/m²`);
  }
  // At the start: "the dip between the arcs sits about 11% beyond R_s + R_ct"; "the phase plot's tall peak ...
  // at 1/(2πC_dl√(R_s(R_s + R_ct))), near 1 kHz"; "the corner ... 37 Hz"
  const th = randles({ k0: 0.01, salt: 100, L: 10 ** 1.75 * 1e-6 }), ft = Array.from({ length: 4001 }, (_, k) => 10 ** (-2 + k / 500)), z = ft.map(th.Z);
  const fRC = 1 / (2 * Math.PI * th.Rct * th.Cdl);
  let dip = null;
  for (let k = 1; k < z.length - 1; k++) if (ft[k] < fRC && -z[k].im < -z[k - 1].im && -z[k].im < -z[k + 1].im) dip = z[k];
  const ph = z.map((w) => -Math.atan2(w.im, w.re)), peak = ft[ph.indexOf(Math.max(...ph.slice(1000)))];
  const formula = 1 / (2 * Math.PI * th.Cdl * Math.sqrt(th.Rs * (th.Rs + th.Rct)));
  assert.ok(Math.abs(dip.re / (th.Rs + th.Rct) - 1.11) < 0.02 && Math.abs(peak / formula - 1) < 0.02 && peak > 800 && peak < 1500 && Math.abs(fRC - 37) < 1, `${dip.re / (th.Rs + th.Rct)}, ${peak} against ${formula}, ${fRC}`);
});

test('demos/redox.html: each cycle against the same experiment worked out apart from the solver, as the page says', async () => {
  const { simulate, cvTheory, peaks, ironBulk, electrode, atRest } = await pageTheory(text('redox.html'), ['simulate', 'cvTheory', 'peaks', 'ironBulk', 'electrode', 'atRest']);
  const gap = (v, k0, L, b, cycles = 3) => {
    const sim = simulate(v, k0, L, b, cycles), th = cvTheory({ v, k0, L, b, cycles });
    const at = (t) => {
      let k = th.t.findIndex((x) => x >= t);
      if (k < 1) k = t <= th.t[0] ? 1 : th.t.length - 1;
      return th.I[k - 1] + ((th.I[k] - th.I[k - 1]) * (t - th.t[k - 1])) / (th.t[k] - th.t[k - 1]);
    };
    const top = Math.max(...th.I.map(Math.abs));
    return { worst: Math.max(...sim.t.map((t, j) => Math.abs(sim.I[j] - at(t)) / top)), sim: peaks(sim), th: peaks(th) };
  };
  // ("no double layer, so no charging current"): 2.0 writes a metal's face as a capacitor; the page's holds
  // next to no charge, uncharged at rest (zero charge stated against the couple there, which is E° with
  // equal iron), so the sweep stays the Butler–Volmer and diffusion the theory works out (a real 0.2 F/m²
  // layer is ten times the theory's current at k0 1e-6: Frumkin's effect, Fe³⁺ being 3+)
  const { compile, FARADAY } = await import('../src2/index.js'), { IONS } = await import('../src2/kit.js');
  const rest = atRest(compile(electrode(1e-3, 10 ** 1.25 * 1e-6)));
  const charge = rest.electrodes['Pt|stagnant layer'].charge, E0 = (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY;
  assert.ok(Math.abs(charge) < 1e-12 && Math.abs(rest.terminals.left.V - E0) < 1e-12, `at rest: the face's charge ${charge} C/m², E ${rest.terminals.left.V} against E° ${E0}`);
  // within 1% of the peak current, at the controls' corners and the review's worst setting (the rest is migration)
  for (const [v, L, k0] of [[1e-3, 10 ** 0.5, 1e-6], [0.1, 1000, 10], [10, 10 ** 1.25, 1e-3], [10, 1000, 10], [0.1, 10 ** 1.25, 1e-3], [1e-2, 10 ** 2.25, 10]]) {
    const g = gap(v, k0, L * 1e-6);
    assert.ok(g.worst < 1e-2, `${v} V/s, ${L} µm, k0 ${k0}: ${g.worst}`);
  }
  // a thick layer with slow kinetics still drifts at the tenth cycle: compared cycle for cycle
  assert.ok(gap(1, 1e-5, 10 ** 2.25 * 1e-6, undefined, 10).worst < 1e-2);
  // with a tenth of the iron, a tenth of the gap at a slow scan: it's migration; at a fast one the
  // simulation's own resolution is left, up to 0.3%
  assert.ok(gap(0.1, 1e-3, 10 ** 1.25 * 1e-6, ironBulk(0.5)).worst < 1.5e-3);
  assert.ok(gap(10, 10, 10 ** 1.25 * 1e-6, ironBulk(0.5)).worst < 3.5e-3);
  // the separation by Nicholson's ψ: 57.5 mV reversible, 57.8, 59.9 and 80 at k⁰ 10, 1, 0.1 (0.1 V/s, no
  // ohmic drop), the same at 10 V/s with ten times the k⁰; 65 mV through 1 mm's ohmic drop at k⁰ 10
  const sep = (v, k0, iR = false) => {
    const p = peaks(cvTheory({ v, k0, L: 1e-3, iR }));
    return p.peaked ? 1000 * (p.Ea - p.Ec) : NaN;
  };
  for (const [k0, want] of [[1000, 57.5], [10, 57.8], [1, 59.9], [0.1, 80]]) assert.ok(Math.abs(sep(0.1, k0) - want) < 0.2, `k0 ${k0}: ${sep(0.1, k0)}`);
  assert.ok(Math.abs(sep(10, 1) - sep(0.1, 0.1)) < 0.05 && Math.abs(sep(0.1, 10, true) - 64.7) < 0.3);
  const still = gap(0.1, 10, 1e-3);
  assert.ok(Math.abs(1000 * (still.sim.Ea - still.sim.Ec) - 1000 * (still.th.Ea - still.th.Ec)) < 1.5);
  // the wave's shape: levelled off (a thin layer), still rising (slow kinetics), or peaked
  assert.equal(peaks(cvTheory({ v: 0.1, k0: 1e-3, L: 10 ** 1.25 * 1e-6 })).shape, 'level');
  assert.equal(peaks(cvTheory({ v: 0.1, k0: 1e-6, L: 10 ** 0.5 * 1e-6 })).shape, 'rising');
  assert.equal(still.th.shape, 'peaks');
});
