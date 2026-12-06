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

test('demos/impedance.html: the spectrum is the finite-length Warburg, and the response inside is what the page says', async () => {
  const { dev, warburg, freqs, spectrum, responseAt, L, c0, Dsalt, Dp, Dm, Rb, F, RT } = await pageTheory(text('impedance.html'), ['dev', 'warburg', 'freqs', 'spectrum', 'responseAt', 'L', 'c0', 'Dsalt', 'Dp', 'Dm', 'Rb', 'F', 'RT']);
  const cx = {
    mul: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]],
    div: (a, b) => { const m = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m]; },
    sinh: ([a, b]) => [Math.sinh(a) * Math.cos(b), Math.cosh(a) * Math.sin(b)],
    cosh: ([a, b]) => [Math.cosh(a) * Math.cos(b), Math.sinh(a) * Math.sin(b)],
    abs: (a) => Math.hypot(a[0], a[1]), sub: (a, b) => [a[0] - b[0], a[1] - b[1]],
  };
  // "R_b + R_d tanh√(iωτ)/√(iωτ) ... dashed": within 4.2e-4 of |Z| on the page's grid (measured)
  freqs.forEach((f, k) => { const w = warburg(f); assert.ok(cx.abs(cx.sub([spectrum.re[k], spectrum.im[k]], [w.re, w.im])) < 1e-3 * cx.abs([w.re, w.im]), `${f} Hz: ${spectrum.re[k]} ${spectrum.im[k]} vs ${w.re} ${w.im}`); });
  const x = dev.x, N = x.length, tMinus = Dm / (Dp + Dm), at = (a, g) => [a.re[g], a.im[g]];
  const Vi = (p, name, z, g) => [p.mu[name].re[g] / (z * F), p.mu[name].im[g] / (z * F)];
  for (const f of [...freqs, 1e5]) {
    const { z, p } = responseAt(f);
    // "δV_Ag⁺ is 0 at the left and the excitation at the right" (per volt)
    assert.ok(cx.abs(Vi(p, 'Ag+', 1, 0)) < 1e-12 && cx.abs(cx.sub(Vi(p, 'Ag+', 1, N - 1), [1, 0])) < 1e-12, `${f} Hz: δV_Ag⁺ at the electrodes ${Vi(p, 'Ag+', 1, 0)}, ${Vi(p, 'Ag+', 1, N - 1)}`);
    // the salt "piles up and drains only within a diffusion length √(D/ω) of each electrode": salt
    // diffusion in the symmetric cell, δc(x) = δc(0)·sinh(k(L/2 − x))/sinh(kL/2), k = √(iω/D_s), its
    // size from the current at the left electrode, where nitrate is blocked: −D_s δc'(0) = −t₋·δi/F
    // (δi into the right electrode). Within 7.9e-3 of δc(0) (measured, at 100 kHz: the grid's, where
    // √(D/ω) = 53 nm spans five of the page's 10 nm cells at the electrode; 1.8e-7 at 10 mHz)
    const w = 2 * Math.PI * f, k = [Math.sqrt(w / (2 * Dsalt)), Math.sqrt(w / (2 * Dsalt))], kh = [k[0] * L / 2, k[1] * L / 2];
    const Y = cx.div([1, 0], [z.re, z.im]), c = p.c['Ag+'];
    const want0 = cx.mul([-tMinus / (F * Dsalt), 0], cx.div(cx.mul(Y, cx.div(cx.sinh(kh), cx.cosh(kh))), k));
    let worst = 0;
    x.forEach((xx, g) => { const want = cx.mul(want0, cx.div(cx.sinh([k[0] * (L / 2 - xx), k[1] * (L / 2 - xx)]), cx.sinh(kh))); worst = Math.max(worst, cx.abs(cx.sub(at(c, g), want)) / cx.abs(want0)); });
    assert.ok(worst < 1e-2, `${f} Hz: δc off salt diffusion's closed form by ${worst} of δc(0)`);
    // the two panels are one response: the salt's chemical potential is its concentration's, node by
    // node, δμ̄(Ag⁺) + δμ̄(NO₃⁻) = 2RT·δc/c0 (φ cancels; measured within 5e-14 of the largest)
    const salt = (g) => cx.sub([p.mu['Ag+'].re[g] + p.mu['NO3-'].re[g], p.mu['Ag+'].im[g] + p.mu['NO3-'].im[g]], cx.mul([(2 * RT) / c0, 0], at(c, g)));
    const big = Math.max(...x.map((_, g) => cx.abs(at(c, g)))) * ((2 * RT) / c0);
    x.forEach((_, g) => assert.ok(cx.abs(salt(g)) < 1e-11 * big, `${f} Hz, node ${g}: δμ̄₊ + δμ̄₋ − 2RT·δc/c0 = ${salt(g)}`));
  }
  // "At high frequency ... both ions' voltages slope straight across the cell like the potential in a
  // resistor ... and the impedance is just the bulk resistance R_b": at 100 kHz, the middle half's slopes
  // agree (measured to the last bit: δc there is e^−94 of δc(0)), straight, and Z within 0.5% of R_b (0.43%)
  {
    const { z, p } = responseAt(1e5), g1 = x.findIndex((v) => v >= L / 4), g2 = x.findIndex((v) => v >= (3 * L) / 4);
    const slope = (name, zi, a, b) => cx.div(cx.sub(Vi(p, name, zi, b), Vi(p, name, zi, a)), [x[b] - x[a], 0]);
    const sAg = slope('Ag+', 1, g1, g2), sNO = slope('NO3-', -1, g1, g2);
    assert.ok(cx.abs(cx.sub(sAg, sNO)) < 1e-5 * cx.abs(sAg), `100 kHz: slopes ${sAg} vs ${sNO}`);
    const mid = x.findIndex((v) => v >= L / 2);
    assert.ok(cx.abs(cx.sub(slope('Ag+', 1, g1, mid), slope('Ag+', 1, mid, g2))) < 1e-5 * cx.abs(sAg), '100 kHz: straight');
    assert.ok(Math.abs(z.re / Rb - 1) < 5e-3, `100 kHz: Z ${z.re} vs R_b ${Rb}`);
  }
  // "At low frequency ... nitrate's own voltage flattens ... and Ag⁺ carries all the current": at
  // 10 mHz nitrate's swings 5.5e-4 of the drive across the cell (measured)
  {
    const { p } = responseAt(0.01);
    assert.ok(cx.abs(cx.sub(Vi(p, 'NO3-', -1, N - 1), Vi(p, 'NO3-', -1, 0))) < 1e-3, '10 mHz: nitrate\'s voltage flat');
  }
});

test('demos/rde.html: the Koutecký–Levich and Tafel analysis gives back k⁰ and α, as the page says', async () => {
  const { sweep, theory, kinetic, rpms, Es, E0, Do, Dr, nu } = await pageTheory(text('rde.html'), ['sweep', 'theory', 'kinetic', 'rpms', 'Es', 'E0', 'Do', 'Dr', 'nu']);
  for (const k0 of [1e-4, 1e-2, 0.3]) {
    const run = sweep(k0);
    let worst = 0;
    rpms.forEach((rpm, r) => Es.forEach((E, k) => {
      const th = theory(E, rpm, k0);
      if (Math.abs(th) > 1e-2) worst = Math.max(worst, Math.abs(run.I[r][k] / th - 1));
    }));
    // "less migration, which the supporting salt keeps to 0.1%"; "k⁰ and α come back within 0.05%"
    assert.ok(worst < 1e-3, `k⁰ ${k0}: the currents within ${worst} of the theory`);
    // "no double layer ... the kinetics read the whole of the potential": the face uncharged over the sweep, no
    // diffuse layer beside it (before the uncharged face, 2.0 held 1e-8 F/m² there, its drop under 10 nV)
    assert.ok(run.first.every((s) => s.electrodes['Pt|Levich layer'].charge === 0 && Object.keys(s.interfaces['Pt|Levich layer'].diffuse).length === 0), `k⁰ ${k0}: the face holds a charge or a layer`);
    assert.ok(run.used.length >= 3 && Math.abs(run.back.k0 / k0 - 1) < 5e-4 && Math.abs(run.back.alpha / 0.5 - 1) < 5e-4, `k⁰ ${k0}: back ${JSON.stringify(run.back)} from ${run.used.length}`);
  }
  // "too fast for the disk, by the ×10 rule"; "the simulation's intercepts stay within 0.06% of the true kinetic
  // current however far past it they go"; with 0.5% noise, "about 4% at ten times the plateau and 30% at a hundred",
  // "k⁰ comes back within about 1% for a slow electrode, 3% at 0.01 cm/s and 12% at 0.03 cm/s"
  assert.equal(sweep(1).used.length, 0);
  const errs = (run, k0) => run.kl.filter((p) => p.E < E0 - 0.02).map((p) => [kinetic(p.E, k0) / run.plateau.at(-1), Math.abs(1 / p.a / kinetic(p.E, k0) - 1)]);
  const near = (rows, q0) => rows.reduce((best, r) => (Math.abs(Math.log(r[0] / q0)) < Math.abs(Math.log(best[0] / q0)) ? r : best))[1];
  const clean = errs(sweep(1), 1);
  assert.ok(Math.max(...clean.map((r) => r[0])) > 1000 && clean.every(([, e]) => e < 7e-4), JSON.stringify(clean));
  // over many draws of the noise: "an intercept scatters by about 10% at ten times the plateau, and by its own
  // size or more at a hundred"; "k⁰ comes back within about 1% for a slow electrode, 4% at 0.01 cm/s and 12% at
  // 0.03 cm/s (medians over draws), where a third of the draws leave fewer than the three potentials"
  const draws = (k0, n) => Array.from({ length: n }, (_, k) => sweep(k0, 0.005, k + 1));
  const median = (a) => [...a].sort((x, y) => x - y)[Math.floor(a.length / 2)];
  const rms = (a) => Math.sqrt(a.reduce((t, x) => t + x * x, 0) / a.length);
  const at01 = draws(0.1, 16), scatter = (lo, hi) => rms(at01.flatMap((run) => errs(run, 0.1).filter(([q]) => q > lo && q < hi).map(([, e]) => e)));
  assert.ok(scatter(8, 12) > 0.05 && scatter(8, 12) < 0.2 && scatter(80, 120) > 1, `${scatter(8, 12)}, ${scatter(80, 120)}`);
  for (const [k0, within] of [[1e-3, 0.012], [1e-2, 0.025], [0.1, 0.06]]) {
    const back = median((k0 === 0.1 ? at01 : draws(k0, 16)).map((run) => Math.abs(run.back.k0 / k0 - 1)));
    assert.ok(back < within && back > within / 4, `k⁰ ${k0} with noise: median ${back}`);
  }
  const fast = draws(0.316, 18), fits = fast.filter((run) => run.back);
  assert.ok(fits.length < 16 && fits.length > 6 && Math.abs(median(fits.map((run) => Math.abs(run.back.k0 / 0.316 - 1))) - 0.12) < 0.08, `${fits.length} fits`);
  // "about 3% above a real disk at this Schmidt number (Newman's correction)"; "1.19 times ... a real disk's would be 1.12"
  const sc = nu / Do, newman = 1 + 0.298 * Math.cbrt(1 / sc) + 0.14514 * Math.cbrt(1 / (sc * sc));
  assert.ok(Math.abs(newman - 1.03) < 0.005 && Math.abs(Dr / Do - 1.19) < 0.005 && Math.abs(Math.cbrt((Dr / Do) * (Dr / Do)) - 1.12) < 0.005, `${newman}, ${Dr / Do}`);
});

test('demos/mott-schottky.html: the capacitance against Poisson–Boltzmann, both readings against the cell, and the fits, as the page says', async () => {
  const { compile, units } = await import('../src2/index.js');
  const { theory, measure, reading, fit, cell } = await pageTheory(text('mott-schottky.html'), ['theory', 'measure', 'reading', 'fit', 'cell']);
  const fd = Array.from({ length: 21 }, (_, k) => 10 ** (2 + 0.25 * k));
  for (const [nd, c, holes] of [[1e15, 1, 'none'], [1e16, 100, 'none'], [1e18, 1000, 'none'], [1e16, 100, 'equilibrium']]) {
    const p = { N: units.perCm3(nd), c, holes }, th = theory(p);
    // the flat band on the SHE scale (−0.186 V at 10¹⁶ cm⁻³): where the simulated face holds no charge
    const dev = compile(cell(p)), D = (E) => dev.solve({ V: { left: E } }).interfaces['Si|water'].displacement;
    assert.ok(D(th.Vfb - 1e-4) < 0 && D(th.Vfb + 1e-4) > 0, `${nd}, ${c}: flat band ${th.Vfb}`);
    // "the silicon's φ is V + V_T ln(n₀/N_c)" at the back contact, which holds no field there (2.0's 'uncharged'
    // where the holes are blocked: 1.x held the end neutral, which 2.0 refuses beside a blocked carrier)
    for (const E of [th.Vfb - 0.3, th.Vfb + 0.6]) {
      const s = dev.solve({ V: { left: E } });
      assert.ok(Math.abs(s.phi[0] - E + th.Vfb + 0.39) < 1e-9, `${nd}, ${c}, ${holes}: φ at the back ${s.phi[0] - E} against ${-th.Vfb - 0.39}`);
    }
    // C read in series at 100 Hz: within 0.5% from 0.2 V below the flat band up (short of inversion, with holes)
    for (const q of measure(p, [100])) {
      if (q.E < th.Vfb - 0.2 || (holes === 'equilibrium' && q.E > th.Einv - 0.15)) continue;
      assert.ok(Math.abs(reading(q.Z[0], 100, 'series') / th.C(q.E) - 1) < 5e-3, `${nd}, ${c}, ${holes} at ${q.E}: ${reading(q.Z[0], 100, 'series')} vs ${th.C(q.E)}`);
    }
    // both readings of Z, 100 Hz to 10 MHz, against the cell's circuit (the solution's ε/L across its R), in depletion
    for (const E of [th.Vfb + 0.15, th.Vfb + 0.45]) {
      const [h] = measure(p, fd, [E]);
      h.Z.forEach((z, k) => {
        for (const how of ['series', 'parallel']) assert.ok(Math.abs(reading(z, fd[k], how) / reading(th.Z(fd[k], E), fd[k], how) - 1) < 3e-3, `${nd}, ${c}, ${E}, ${fd[k]} Hz, ${how}`);
      });
    }
  }
  // (−0.1858 V on 2.0's silicon, Green's N_c; 1.x's was −0.1863: "about −0.19 V" either way)
  assert.ok(Math.abs(theory({ N: units.perCm3(1e16), c: 100 }).Vfb + 0.1858) < 1e-4);
  // the fits (1 kHz, in series): from 0.1 V above the flat band about 1% high and 2–4 mV low; from 0.3 V
  // above (the default, +0.1 to +0.5 V at 10¹⁶ cm⁻³), within 0.2% and 0.4 mV, as the theory's own points fit
  const p = { N: units.perCm3(1e16), c: 100 }, th = theory(p);
  const sim = measure(p, [1e3]).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e3, 'series') ** 2 }));
  const near = fit(sim, -0.1, 0.3), dflt = fit(sim, 0.1, 0.5), own = fit(sim.map((q) => ({ E: q.E, y: 1 / th.C(q.E) ** 2 })), 0.1, 0.5);
  assert.ok(near.N / p.N - 1 > 0.005 && near.N / p.N - 1 < 0.012 && near.Vfb - th.Vfb < -0.002 && near.Vfb - th.Vfb > -0.004, `near: ${near.N / p.N - 1}, ${near.Vfb - th.Vfb}`);
  assert.ok(Math.abs(dflt.N / p.N - 1) < 2e-3 && Math.abs(dflt.Vfb - th.Vfb) < 4e-4 && Math.abs(dflt.N / own.N - 1) < 5e-4, `default: ${dflt.N / p.N - 1}, ${dflt.Vfb - th.Vfb}`);
  // across accumulation, far off
  assert.ok(fit(sim, -0.45, 0.1).N / p.N - 1 > 0.5);
  // read in parallel at 1 MHz: the slope nearly right, the flat band 31 mV low (1/C_p² = 1/C² + 2(ωR)² + …)
  const par = fit(measure(p, [1e6]).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e6, 'parallel') ** 2 })), 0.1, 0.5);
  assert.ok(Math.abs(par.N / p.N - 1) < 2e-3 && Math.abs(par.Vfb - th.Vfb + 0.031) < 1.5e-3, `parallel: ${par.N / p.N - 1}, ${par.Vfb - th.Vfb}`);
  // heavily doped in 1 mM: 8% of E − E_fb in the solution at +0.3 V (3.5% of a change), the doping 2–3% high
  // and the flat band a few mV low; read in series at 100 kHz, C down by about a third; read in parallel there, the line turns over
  const hp = { N: units.perCm3(1e18), c: 1 }, hth = theory(hp);
  assert.ok(Math.abs((hth.split(0.3).yw * 0.025693) / (0.3 - hth.Vfb) - 0.083) < 0.003 && Math.abs(hth.C(0.3) / hth.Cw(0.3) - 0.035) < 0.002);
  const hs = measure(hp, [1e3]).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e3, 'series') ** 2 }));
  for (const [a, b] of [[0.1, 0.5], [hth.Vfb + 0.1, hth.Vfb + 0.5]]) {
    const hf = fit(hs, Math.round(a * 20) / 20, Math.round(b * 20) / 20);
    assert.ok(hf.N / hp.N - 1 > 0.02 && hf.N / hp.N - 1 < 0.035 && hf.Vfb - hth.Vfb < -0.001 && hf.Vfb - hth.Vfb > -0.007, `1e18: ${hf.N / hp.N - 1}, ${hf.Vfb - hth.Vfb}`);
  }
  const [at] = measure(hp, [1e5], [0.3]), fall = reading(at.Z[0], 1e5, 'series') / hth.C(0.3);
  assert.ok(fall > 0.62 && fall < 0.72, `series at 100 kHz: ${fall}`);
  assert.ok(fit(measure(hp, [1e5]).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e5, 'parallel') ** 2 })), 0.1, 0.5).slope < 0);
  // holes: none made, the line goes on straight past where inversion would begin (deep depletion); in
  // equilibrium, the simulated 1/C² goes flat (the holes can't follow), where the theory's falls toward 0
  const deep = measure(p, [1e3], [th.Einv + 0.1, th.Einv + 0.4]).map((q) => 1 / reading(q.Z[0], 1e3, 'series') ** 2);
  assert.ok(Math.abs(deep[0] / (1 / th.C(th.Einv + 0.1) ** 2) - 1) < 5e-3 && deep[1] > 1.3 * deep[0], `deep depletion: ${deep}`);
  const ep = { ...p, holes: 'equilibrium' }, eth = theory(ep);
  const inv = measure(ep, [1e3], [eth.Einv + 0.1, eth.Einv + 0.4]).map((q) => reading(q.Z[0], 1e3, 'series'));
  assert.ok(Math.abs(inv[1] / inv[0] - 1) < 0.02 && eth.C(eth.Einv + 0.4) > 10 * inv[1], `${inv} vs ${eth.C(eth.Einv + 0.4)}`);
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
  // ("no double layer, so no charging current"): the page's face is uncharged (phi: 'uncharged', no double
  // layer), so the sweep is the Butler–Volmer and diffusion the theory works out, and at rest it sits at E°
  // with equal iron, holding no charge (a real 0.2 F/m² layer is ten times the theory's current at k0 1e-6:
  // Frumkin's effect, Fe³⁺ being 3+). Before, 2.0 had no such face, and the page held C = 1e-4 F/m².
  const { compile, FARADAY } = await import('../src2/index.js'), { IONS } = await import('../src2/kit.js');
  const rest = atRest(compile(electrode(1e-3, 10 ** 1.25 * 1e-6)));
  const charge = rest.electrodes['Pt|stagnant layer'].charge, E0 = (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY;
  assert.ok(charge === 0 && Math.abs(rest.terminals.left.V - E0) < 1e-12, `at rest: the face's charge ${charge} C/m², E ${rest.terminals.left.V} against E° ${E0}`);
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

test("demos/steps.html: Cottrell's and Sand's theory is the simulation's, as the page says", async () => {
  const { compile } = await import('../src2/index.js');
  const { electrode, atRest, stepE, stepI, rates, E0, Do, Dr, c } = await pageTheory(text('steps.html'), ['electrode', 'atRest', 'stepE', 'stepI', 'rates', 'E0', 'Do', 'Dr', 'c']);
  // at rest, E°; with a double layer, it holds no charge there ("uncharged at rest")
  const bare = compile(electrode()), plain = atRest(bare);
  assert.ok(Math.abs(plain.rest.terminals.left.V - E0) < 1e-9, `at rest ${plain.rest.terminals.left.V} V, E° ${E0}`);
  const layered = compile(electrode(true)), dlRest = atRest(layered);
  const q = dlRest.rest.electrodes['Pt|still solution'].charge;
  assert.ok(Math.abs(q) < 1e-12 && Math.abs(dlRest.rest.terminals.left.V - E0) < 1e-9, `with a double layer at rest: ${q} C/m² at ${dlRest.rest.terminals.left.V} V`);
  // "after about 1/H² ... (2 µs at −0.3 V, 5 ms at −0.1 V)"
  const settle = (eta) => {
    const { kf, kb } = rates(eta), H = kf / Math.sqrt(Do) + kb / Math.sqrt(Dr);
    return 1 / (H * H);
  };
  assert.ok(Math.abs(settle(-0.3) / 2e-6 - 1) < 0.05 && Math.abs(settle(-0.1) / 5e-3 - 1) < 0.06, `${settle(-0.3)}, ${settle(-0.1)} s`);
  // "within 5% of the line only after about ten times that"
  for (const eta of [-0.3, -0.1]) {
    const { kf, kb } = rates(eta), H = kf / Math.sqrt(Do) + kb / Math.sqrt(Dr), th = stepE(eta), t = 10 / (H * H);
    assert.ok(Math.abs(th.current(t) / th.cottrell(t) - 0.95) < 0.01, `${eta} V: ${th.current(t) / th.cottrell(t)} at 10/H²`);
  }
  // with a double layer, at η = −0.1 V: "1.8 times at 0.1 ms and 1.1 at 10 ms"
  {
    const th = stepE(-0.1), r = layered.advance({ from: dlRest.held, to: 1e-2, V: { left: E0 - 0.1 }, record: { times: [1e-4, 1e-2] } });
    const [r1, r2] = [1, 2].map((k) => -r.trace.terminals.left.current[k] / th.current(r.trace.t[k]));
    assert.ok(Math.abs(r1 - 1.8) < 0.08 && Math.abs(r2 - 1.12) < 0.04, `${r1}, ${r2}`);
  }
  // A potential step: the current, with kinetics, from 10 µs to 1 s ("up to 1.2%" at first, the solution's
  // resistance; "0.2% from 1 ms on"), and the profiles
  for (const eta of [-0.5, -0.35, -0.2, -0.1, -0.05, -0.02]) {
    const th = stepE(eta);
    let worst = 0, profile = 0, s = plain.held;
    for (const t of [1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1]) {
      s = bare.advance({ from: s, to: t, V: { left: E0 + eta } });
      assert.ok(s.ok, s.reason);
      const bound = t < 1e-4 ? 1.3e-2 : t < 1e-3 ? 6e-3 : 2e-3;
      worst = Math.max(worst, Math.abs(-s.terminals.left.current / th.current(t) - 1) / bound);
      // (the profiles until 0.1 s: by 1 s the semi-infinite theory is 0.4% from the bath's at its edge, 100 µm out)
      const x0 = s.x[s.region.indexOf(1)];
      s.x.forEach((x, g) => {
        if (s.region[g] !== 1 || t > 0.1) return;
        const off = Math.max(Math.abs(s.c['Fe3+'][g] - th.profile(x - x0, t, Do, -1)), Math.abs(s.c['Fe2+'][g] - th.profile(x - x0, t, Dr, 1)));
        profile = Math.max(profile, off / (2 * bound * c)); // (the same shift as the current's, near the surface)
      });
    }
    assert.ok(worst < 1 && profile < 1, `η ${eta}: the current at ${worst} of its bound, the profiles at ${profile} of theirs`);
  }
  // A current step: the potential until τ, and the transition at τ, where driftlet says why it stops;
  // with a double layer, read late ("crossing E° − 0.25 V at 1.10τ at 0.2 mA/cm², 1.19τ at 0.5 mA/cm²,
  // and not by 1.3τ at 2 mA/cm²")
  for (const [i, late] of [[2, 1.1], [5, 1.19], [20, Infinity]]) {
    const th = stepI(i), fs = [0.1, 0.3, 0.5, 0.7, 0.9];
    const run = bare.advance({ from: plain.rest, to: 0.95 * th.tau, I: { left: -i }, record: { times: fs.map((f) => f * th.tau) } });
    const worst = Math.max(...fs.map((f, k) => Math.abs(run.trace.terminals.left.V[k + 1] - th.potential(f * th.tau))));
    assert.ok(worst < 1e-3, `${i} A/m²: E within ${worst} V`);
    const end = bare.advance({ from: run, to: 1.2 * th.tau, promise: false });
    // (the reason names Fe³⁺ run out at the face; its words vary, a transition time or a fold of I(V))
    assert.ok(!end.ok && /Fe3\+/.test(end.reason) && Math.abs(end.diagnostics.lastTime / th.tau - 1) < 5e-3, `${i} A/m²: the transition at ${end.diagnostics.lastTime} s, τ ${th.tau}: ${end.reason}`);
    let s = dlRest.rest, cross = Infinity;
    for (let k = 1; k <= 520 && cross === Infinity; k++) {
      s = layered.advance({ from: s, to: (k * 1.3 * th.tau) / 520, I: { left: -i }, promise: false });
      assert.ok(s.ok, `${i} A/m² with a double layer, at step ${k}: ${s.reason}`);
      if (s.terminals.left.V < E0 - 0.25) cross = s.time / th.tau;
    }
    assert.ok(late === Infinity ? cross === Infinity : Math.abs(cross - late) < 0.01, `${i} A/m² with a double layer: past E° − 0.25 V at ${cross}τ`);
  }
});

test('demos/junction.html: the junctions against the numbers the page gives', async () => {
  const { compile } = await import('../src2/index.js');
  const { freeJunction, bridgeE, PRESETS, PROBES, ionsAt, henderson, planck, BRIDGE } = await pageTheory(text('junction.html'), ['freeJunction', 'bridgeE', 'PRESETS', 'PROBES', 'ionsAt', 'henderson', 'planck', 'BRIDGE']);
  const mV = (v) => 1000 * v, junction = (r) => mV(r.phi.at(-1) - r.phi[0]);
  const { patch, zinc } = PRESETS, at = (set) => [set.left, set.right, ionsAt(set.T), { T: set.T }];
  // "driftlet gets 15.61 and 16.05" (Henderson, Planck: published 15.6 and 16.05); the zinc junction's
  // Planck against the published -20.796 (LJPcalc, JLJP), which the chart marks: driftlet's is -20.814
  assert.ok(Math.abs(mV(henderson(...at(patch))) - 15.61) < 0.005 && Math.abs(mV(planck(...at(patch))) - 16.05) < 0.005, `${mV(henderson(...at(patch)))}, ${mV(planck(...at(patch)))}`);
  assert.ok(Math.abs(mV(planck(...at(zinc))) + 20.796) < 0.03, `${mV(planck(...at(zinc)))}`);
  // "driftlet's steady state between two baths is it" (Planck's)
  for (const set of [patch, zinc]) {
    const steady = compile(freeJunction(set)).solve();
    assert.ok(steady.ok && Math.abs(junction(steady) - mV(planck(...at(set)))) < 2e-3, `steady ${junction(steady)} mV, Planck ${mV(planck(...at(set)))}`);
  }
  // the free junction: "15.74 for the free junction", the same as it grows (its shape is, once it's
  // wider than the 4 µm it starts from: 15.755 at 1 ms, 15.746 at 10); in ZnCl₂ | KCl,
  // "a bulge of [K⁺], above its own 3 mM, rides the front"
  {
    const dev = compile(freeJunction(patch)), r = dev.advance({ to: 0.3, promise: false, record: { times: [0.1, 0.3], probes: PROBES } });
    const E = r.trace.probes[1].map((b, k) => mV(b - r.trace.probes[0][k])).slice(1);
    assert.ok(E.every((e) => Math.abs(e - 15.74) < 0.005), `the free junction at 0.1 and 0.3 s: ${E} mV`);
    const z = compile(freeJunction(zinc)).advance({ to: 0.1, promise: false });
    assert.ok(Math.max(...z.c['K+']) > 1.02 * zinc.right['K+'], `K+ at most ${Math.max(...z.c['K+'])} mM`);
  }
  // "As a free junction's zone reaches ... the baths ... it turns into Planck's ... On the way it
  // overshoots": on a grid five times as coarse (the page's at 2 µm takes 15 s), past Planck's by
  // 0.1 mV, and Planck's by 1000 s
  {
    const P = mV(planck(...at(patch))), dev = compile(freeJunction(patch)).regrid({ hmin: 10e-6, hmax: 10e-6 });
    const times = Array.from({ length: 61 }, (_, k) => 10 ** (-1 + k / 15));
    const r = dev.advance({ to: 1000, promise: false, record: { times, probes: PROBES } });
    const E = r.trace.probes[1].map((b, k) => mV(b - r.trace.probes[0][k])).slice(1);
    assert.ok(Math.max(...E) - P > 0.08 && Math.abs(E.at(-1) - P) < 0.01, `the overshoot to ${Math.max(...E)}, at 1000 s ${E.at(-1)}, Planck ${P} mV`);
  }
  // the salt bridge: an uncharged frit keeps its junction to a few mV against 0.1 to 300 mM NaCl; against
  // 0.1 mM, "a frit with 0.1 M of charge ... falls by nearly 59 mV for each tenfold dilution" (the
  // slider's most is 99 mM)
  {
    const free = [-1, 2.5].map((e) => junction(bridgeE(10 ** e, 0)));
    assert.ok(free.every((e) => Math.abs(e) < 6), `uncharged: ${free} mV`);
    const [a, b] = [-1, 0].map((e) => junction(bridgeE(10 ** e, 99)));
    assert.ok(a - b > 55 && a - b < 59.2, `99 mM of charge, 0.1 → 1 mM NaCl: ${a} → ${b} mV`);
    const H = (c) => mV(henderson({ 'K+': BRIDGE, 'Cl-': BRIDGE }, { 'Na+': c, 'Cl-': c }, ionsAt(298.15)));
    assert.ok(Math.abs(H(0.1)) < 6 && Math.abs(H(316)) < 6, `Henderson: ${H(0.1)}, ${H(316)} mV`);
  }
});

test('demos/membrane.html: the cell against Teorell–Meyer–Sievers at the sliders\' corners, and the numbers the page gives', async () => {
  const { compile } = await import('../src2/index.js');
  const { cell, sweepOf, tms, c1, VT, Dp, Dm } = await pageTheory(text('membrane.html'), ['cell', 'sweepOf', 'tms', 'c1', 'VT', 'Dp', 'Dm']);
  // "its free-solution value, D₊/(D₊ + D₋) = 0.40"
  assert.equal((Dp / (Dp + Dm)).toFixed(2), '0.40');
  const tPlus = (E, c2) => E / (2 * VT * Math.log(c1 / c2));
  const at = (c2, X, Lw) => {
    const r = compile(cell(c2, X, Lw)).solve();
    assert.ok(r.ok, r.reason);
    return r;
  };
  const E = (r) => r.terminals.right.V - r.terminals.left.V;
  // TMS is "the limit of thin unstirred layers": at the thinnest the slider gives (1 µm), the strongest
  // fixed charge within 1% of it at every dilution; the weakest, whose salt leaks through faster and
  // polarises the layers more, 3.4% below it at c₂ 1 mM, and within 0.1% at 10 nm
  const off = (s) => s.E.map((e, k) => (s.r[k] > 0.05 ? e / s.tms[k] - 1 : 0)); // (not at equal solutions, where both are 0)
  {
    const strong = off(sweepOf(10 ** 0.5 * 1000, 1e-6)), weak = off(sweepOf(10, 1e-6)), limit = off(sweepOf(10, 1e-8));
    assert.ok(Math.max(...strong.map(Math.abs)) < 0.01, `3.2 M of charge, 1 µm layers: ${strong}`);
    assert.ok(weak.every((d) => d <= 1e-9) && Math.min(...weak) < -0.03, `10 mM of charge, 1 µm layers: ${weak}`);
    assert.ok(Math.max(...limit.map(Math.abs)) < 1e-3, `10 mM of charge, 10 nm layers: ${limit}`);
  }
  // "t₊ → 1 for an ideal membrane"; "With less fixed charge, chloride gets in and t₊ falls toward its
  // free-solution value": 0.999 at 3.2 M of charge, 0.42 at 10 mM (c₂ 79 mM)
  const strong = tPlus(E(at(79, 10 ** 0.5 * 1000, 1e-6)), 79), weak = tPlus(E(at(79, 10, 1e-6)), 79);
  assert.ok(strong > 0.995 && weak > 0.4 && weak < 0.45, `t₊ ${strong} at 3.2 M of charge, ${weak} at 10 mM, c₂ 79 mM`);
  // "Thicker ones polarise ... so the membrane sees less of the difference": at 100 µm, below TMS
  {
    const thick = E(at(10, 1000, 1e-4)), thin = E(at(10, 1000, 1e-6)), th = tms(10, 1000);
    assert.ok(thick < 0.95 * th && thin > 0.99 * th, `c₂ 10 mM, 1 M of charge: ${thick} V at 100 µm, ${thin} at 1 µm, TMS ${th}`);
  }
  // the dots: "A strongly charged membrane keeps [Cl⁻] out, far thinner inside than in either solution
  // and thinnest at the dilute side"
  {
    const r = at(10, 10 ** 0.5 * 1000, 10 ** 1.25 * 1e-6), inside = r.region.map((g, k) => (g === 1 ? k : -1)).filter((k) => k >= 0);
    const cl = inside.map((k) => r.c['Cl-'][k]);
    assert.ok(Math.max(...cl) < 0.5 * 10 && cl.at(-1) === Math.min(...cl), `Cl⁻ inside from ${cl[0]} to ${cl.at(-1)} mol/m³`);
  }
});

test('demos/double-layer.html: both layers against Gouy–Chapman and Kilic–Bazant–Ajdari, as the page says', async () => {
  const { layers, at, sites, gouyChapman, kba } = await pageTheory(text('double-layer.html'), ['layers', 'at', 'sites', 'gouyChapman', 'kba']);
  // the slider's corners (salt 1 mM to 0.32 M, ions 0.2 to 1.2 nm) and its start
  for (const [c, a] of [[100, 0.7], [1, 0.2], [1, 1.2], [10 ** 2.5, 0.2], [10 ** 2.5, 1.2]]) {
    const cMax = sites(a * 1e-9), { ideal, crowded } = layers(c, cMax);
    // "Both simulations (points) are drawn against their closed-form theory (lines)": each point to 0.1%
    const worst = (layer, th) => Math.max(...layer.curve.x.map((v, k) => Math.abs(layer.curve.y[k] - th(v)) / Math.max(Math.abs(th(v)), 1e-3 * Math.abs(th(0.5)))));
    assert.ok(worst(ideal, (v) => gouyChapman(v, c)) < 1e-3, `${c} mM, ${a} nm: Gouy–Chapman to ${worst(ideal, (v) => gouyChapman(v, c))}`);
    assert.ok(worst(crowded, (v) => kba(v, c, cMax)) < 1e-3, `${c} mM, ${a} nm: Kilic–Bazant–Ajdari to ${worst(crowded, (v) => kba(v, c, cMax))}`);
    // (the port's own statement: each bulk holds its ions at their levels with φ = 0, so the electrode's V
    // is ψ with no probe solve, the crowded bulk's activity in its offsets: φ at the far end is 0)
    for (const layer of [ideal, crowded]) assert.ok(Math.abs(at(layer, 0).phi.at(-1)) < 1e-12, `${c} mM, ${a} nm: the bulk's φ ${at(layer, 0).phi.at(-1)} V`);
    // "by half a volt the counter-ions at the wall would be packed 10⁸ times denser than in the bulk";
    // "on a lattice ... the counter-ions saturate at one per a³ instead"
    const wall = at(ideal, 0.5).c['Cl-'][0] / c;
    assert.ok(wall > 1e8 && wall < 1e9, `${c} mM: ${wall} times the bulk at the wall`);
    for (const [v, ion] of [[0.5, 'Cl-'], [-0.5, 'Na+']]) {
      const full = at(crowded, v).c[ion][0] / cMax;
      assert.ok(full > 0.99 && full < 1, `${c} mM, ${a} nm, ψ ${v}: ${ion} at ${full} of the lattice at the wall`);
    }
  }
});

test('demos/double-layer-starter.html: its checks hold, as the page says', async () => {
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(text('double-layer-starter.html').split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('// The page:')).replaceAll("'../src2/", `'${pathToFileURL(join(root, 'src2')).href}/`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  const { devices, solveAt, gouyChapman, kilicBazantAjdari } = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { devices, solveAt, gouyChapman, kilicBazantAjdari };`).toString('base64')}`);
  // "At ψ = 0.1 V ... 0.1272 C/m², Gouy–Chapman's ... to 0.04%; with crowding, 0.1063 C/m², ... to 0.05%"
  const ideal = solveAt(devices.ideal, 0.1), crowded = solveAt(devices.crowded, 0.1);
  assert.ok(ideal.ok && crowded.ok);
  const [qi, qc] = [ideal.terminals.left.charge, crowded.terminals.left.charge];
  assert.equal(qi.toFixed(4), '0.1272');
  assert.equal(qc.toFixed(4), '0.1063');
  assert.ok(Math.abs(qi / gouyChapman(0.1) - 1) < 5e-4);
  assert.ok(Math.abs(qc / kilicBazantAjdari(0.1) - 1) < 5e-4);
  // (ψ is the electrode's V, "measured from the solution's own potential": φ at the bulk's end is 0, crowded too)
  for (const r of [ideal, crowded]) assert.ok(Math.abs(r.phi.at(-1)) < 1e-12, `the bulk's φ ${r.phi.at(-1)} V`);
  // "positive ψ charges the electrode positive and draws Cl⁻"; "4.9 M of counter-ions at the wall at 0.1 V"; "capped at 4.8 M"
  assert.ok(ideal.c['Cl-'][0] > ideal.c['Na+'][0]);
  assert.equal((ideal.c['Cl-'][0] / 1000).toFixed(1), '4.9');
  const full = solveAt(devices.crowded, 0.3);
  assert.ok(full.c['Cl-'][0] / 1000 < 4.85 && full.c['Cl-'][0] / 1000 > 4.8);
});

test('demos/channel.html: the conductance against Teorell–Meyer–Sievers, selectivity and rectification, as the page says', async () => {
  const { compile, FARADAY, GAS_CONSTANT } = await import('../src2/index.js');
  const { cell, ivSweep, gcSweep, tmsG, AREA, D } = await pageTheory(text('channel.html'), ['cell', 'ivSweep', 'gcSweep', 'tmsG', 'AREA', 'D']);
  const RT = GAS_CONSTANT * 298.15, VT = RT / FARADAY, X = 10 ** 1.5; // the page's wall charge, 32 mM
  const G = (p) => compile(cell({ pattern: 'uniform', ...p, drive: { V: 1e-4 } })).solve().terminals.right.current / 1e-4; // S/m², small bias
  // "in a 20 nm channel at 1 mM ... conducts at 0.74 of TMS (0.57 at 10 nm, 0.88 at 50 nm)", at 30 mM of wall charge
  for (const [L, want] of [[20e-9, 0.74], [10e-9, 0.57], [50e-9, 0.88]]) {
    const got = G({ cl: 1, cr: 1, X: 30, L }) / tmsG(1, 30, L);
    assert.ok(Math.abs(got - want) < 0.005, `${L * 1e9} nm: ${got} of TMS`);
  }
  // "6.7 GΩ in 1 mM KCl, against the default channel's own 1.5 GΩ": 1/(κd) for d = 10 nm, and the page's start
  const own = 1 / (G({ cl: 1, cr: 1, X, L: 10 ** 1.3 * 1e-9 }) * AREA), kappa = ((FARADAY * FARADAY) / RT) * (D['K+'] + D['Cl-']) * 1;
  assert.equal((own / 1e9).toFixed(1), '1.5');
  assert.equal((1 / (kappa * 10e-9) / 1e9).toFixed(1), '6.7');
  // "long channels are checked against the Teorell–Meyer–Sievers theory": at 500 nm, within 4% from 0.1 mM to 1 M
  const gc = gcSweep({ X, L: 10 ** 2.7 * 1e-9, pattern: 'uniform' });
  for (const [k, g] of gc.G.entries()) assert.ok(Math.abs(10 ** (g - gc.tms[k]) - 1) < 0.04, `500 nm at 10^${gc.c[k]} mM: ${10 ** (g - gc.tms[k])} of TMS`);
  // "goes on conducting when the salt is diluted a thousandfold": from 100 mM to 0.1 mM it falls less than 30×, the
  // uncharged channel 1000×
  const k100 = gc.c.findIndex((e) => Math.abs(e - 2) < 1e-9);
  assert.ok(10 ** (gc.G[k100] - gc.G[0]) < 30 && Math.abs(10 ** (gc.bulk[k100] - gc.bulk[0]) - 1000) < 1e-6);
  // "K⁺'s level is flat through a strongly charged channel ... approaches 2V_T ln(c₁/c₂)" at zero current
  const open = compile(cell({ cl: 1, cr: 10, X: 10 ** 2.5, L: 10 ** 1.3 * 1e-9, pattern: 'uniform', drive: { I: 0 } })).solve();
  const Voc = open.terminals.right.V - open.terminals.left.V, ideal = 2 * VT * Math.log(1 / 10);
  assert.ok(Math.abs(Voc - ideal) < 1e-3 * Math.abs(ideal), `${Voc} V against ${ideal}`);
  const K = open.V['K+'], inside = open.region.map((g, n) => (g === 1 || g === 2 ? K[n] : NaN)).filter(Number.isFinite);
  assert.ok(Math.max(...inside) - Math.min(...inside) < 2e-3, `K⁺'s level through the channel spans ${Math.max(...inside) - Math.min(...inside)} V`);
  // "Charge on one half only, or − on one half and + on the other, makes the current depend on its direction"
  const iv = (pattern) => ivSweep({ cl: 1, cr: 1, X, L: 10 ** 1.3 * 1e-9, pattern });
  const ratio = (s) => -s.I[0] / s.I.at(-1); // |I(−200 mV)| / I(+200 mV)
  assert.ok(Math.abs(ratio(iv('uniform')) - 1) < 1e-6 && ratio(iv('half')) > 1.1 && ratio(iv('bipolar')) > 30, `${ratio(iv('half'))}, ${ratio(iv('bipolar'))}`);
});

test('demos/corrosion.html: the mixed potential and the Evans diagram against their closed forms, as the page says', async () => {
  const { compile, FARADAY, GAS_CONSTANT } = await import('../src2/index.js');
  const { IONS } = await import('../src2/kit.js');
  const { electrode, net, currents, corrosion } = await pageTheory(text('corrosion.html'), ['electrode', 'net', 'currents', 'corrosion']);
  const face = 'Fe|still layer';
  const B = (GAS_CONSTANT * 298.15) / FARADAY; // the anodic Tafel slope over 2.3, with α = ½ for two electrons
  for (const L of [10 ** -4.25, 10 ** -3.25, 1e-3]) {
    // "they agree to 0.1 mV and five digits"
    const dev = compile(electrode(L)), rest = dev.solve({ I: { left: 0 } }), th = corrosion(L), E = rest.terminals.left.V;
    const icorr = 2 * FARADAY * -rest.interfaces[face].rates[0].rate, lim = currents(E, L).limit;
    assert.ok(rest.ok && Math.abs(E - th.E) < 1e-4 && Math.abs(icorr / th.i - 1) < 1e-5, `${L} m: E_corr ${E} against ${th.E}, i_corr ${icorr} against ${th.i}`);
    const at = (d) => dev.solve({ from: rest, V: { left: E + d } });
    // "no double layer": the face uncharged (phi: 'uncharged'), no diffuse layer beside it, at rest and driven
    for (const s of [rest, at(-0.25), at(0.15)]) assert.ok(s.electrodes[face].charge === 0 && Object.keys(s.interfaces[face].diffuse).length === 0, `${L} m: the face holds a charge or a layer`);
    if (L === 10 ** -3.25) {
      // the default: "in the range measured for steel in sea water (−0.35 to −0.45 V vs SHE), here at its
      // negative end"; "on that plateau"; "0.1 V below ... about 1% of its free rate, for a protection current
      // of about oxygen's limit"; Tafel extrapolation and Stern–Geary "within a few percent"
      const prot = currents(E - 0.1, L), tafel = 2 * FARADAY * 5e-6 * Math.exp((E - IONS['Fe2+'].mu0 / (2 * FARADAY)) / B); // the anodic Tafel line alone, at E_corr
      const Rp = 2e-3 / (at(1e-3).terminals.left.current - at(-1e-3).terminals.left.current);
      assert.ok(E < -0.42 && E > -0.45 && icorr / lim > 0.9, `${E} V, ${icorr / lim} of the limit`);
      assert.ok(prot.Fe / icorr < 0.02 && -prot.O2 / lim > 0.98, `${prot.Fe / icorr}, ${-prot.O2 / lim}`);
      assert.ok(Math.abs((Rp * icorr) / B - 1) < 0.035 && Math.abs(tafel / icorr - 1) < 0.05, `R_p·i_corr ${Rp * icorr} against ${B}; Tafel ${tafel / icorr}`);
      // fitted to the measured (net) points: "anywhere from half to 1.6 times i_corr depending on where you fit";
      // "add the plateau back and fit close in, 25 to 75 mV above E_corr, and it comes within 5%"
      const pts = [0.025, 0.05, 0.075, 0.1, 0.125, 0.15].map((d) => [d, at(d).terminals.left.current]);
      const tafelFit = (lo, hi, back = 0) => {
        const p = pts.filter(([d]) => d > lo - 1e-9 && d < hi + 1e-9), n = p.length;
        const x = p.map((q) => q[0]), y = p.map((q) => Math.log(q[1] + back)), mx = x.reduce((a, v) => a + v, 0) / n, my = y.reduce((a, v) => a + v, 0) / n;
        const b = x.reduce((a, v, k) => a + (v - mx) * (y[k] - my), 0) / x.reduce((a, v) => a + (v - mx) * (v - mx), 0);
        return Math.exp(my - b * mx) / icorr;
      };
      const near = tafelFit(0.025, 0.075), far = tafelFit(0.1, 0.15), fixed = tafelFit(0.025, 0.075, lim);
      assert.ok(near > 0.45 && near < 0.65 && far > 1.45 && far < 1.7 && Math.abs(fixed - 1) < 0.06, `${near}, ${far}, ${fixed}`);
      // "about 0.15 V below, the Fermi level passes the iron's own redox level and iron would plate"
      assert.ok(currents(E - 0.13, L).Fe > 0 && currents(E - 0.17, L).Fe < 0, `${currents(E - 0.13, L).Fe}, ${currents(E - 0.17, L).Fe}`);
      // "9% by 0.1 V up, all of it the solution's potential at the face, 2.4 mV there: about half ohmic drop";
      // "with that taken out the two agree to 10⁻⁴"
      const up = at(0.1), g = up.region.indexOf(1), phi = up.phi[g], i = up.terminals.left.current;
      const kappa = ((FARADAY * FARADAY) / (GAS_CONSTANT * 298.15)) * (IONS['Na+'].D * 500 + IONS['Cl-'].D * 500), ohmic = (i * L) / kappa;
      const c = currents(E + 0.1 - phi, L);
      assert.ok(Math.abs(i / net(E + 0.1, L) - 0.91) < 0.01 && Math.abs(phi - 2.4e-3) < 1e-4 && ohmic / phi > 0.4 && ohmic / phi < 0.6, `${i / net(E + 0.1, L)}, φ ${phi}, ohmic ${ohmic}`);
      assert.ok(Math.abs(at(0.15).terminals.left.current / net(E + 0.15, L) - 0.68) < 0.01, '"by 0.15 V up it\'s 32% below"');
      assert.ok(Math.abs(i / (c.Fe + c.O2) - 1) < 2e-4, `with φ taken out: ${i / (c.Fe + c.O2)}`);
    }
    // "for the thinnest layers ... the kinetics share the control"
    if (L === 10 ** -4.25) assert.ok(icorr / lim < 0.6, `${icorr / lim}`);
    // "the cathodic side agrees everywhere"
    for (const d of [-0.25, -0.1, -0.05]) {
      const sol = at(d);
      assert.ok(sol.ok && sol.warnings.length === 0 && Math.abs(sol.terminals.left.current / net(E + d, L) - 1) < 1e-3, `${L} m, ${d} V`);
    }
  }
});

test("demos/chidsey.html: Chidsey's experiment, the fitted rates against the theory, and the numbers the page gives", async () => {
  const { mhcIntegral } = await import('../src2/kernels/marcus.js');
  const { FARADAY, GAS_CONSTANT } = await import('../src2/index.js');
  const { IONS } = await import('../src2/kit.js');
  const { step, rate, etas, mhcI, kT, A, states, marcusFit, formal, Cface } = await pageTheory(text('chidsey.html'), ['step', 'rate', 'etas', 'mhcI', 'kT', 'A', 'states', 'marcusFit', 'formal', 'Cface']);
  // one-level Marcus with its own λ over −1.0 to +0.8 V: 1.02 eV, within 9%; and it turns down past it
  const one = marcusFit(0.85, 298.15);
  assert.ok(Math.abs(one.lam - 1.02) < 0.005 && one.dev < 0.09 && one.dev > 0.08, JSON.stringify(one));
  assert.ok(rate(1.4, 0.85, 298.15, 'marcus1', one) / rate(1.4, 0.85, 298.15) < 0.2);
  for (const [lam, a] of [[33.1, 0], [33.1, 30], [33.1, -30], [19.5, 15]]) assert.ok(Math.abs(mhcI(lam, a) / mhcIntegral(lam, a).I - 1) < 1e-12);
  // the rate constants fitted to the simulated decays, against the theory: 2e-4, across η, T and λ
  for (const [T, lam] of [[298.15, 0.85], [274.15, 0.85], [320.15, 0.5], [298.15, 1.2]]) {
    const at = formal(lam, T), th = at.start.interfaces['Au|acid'].theta;
    // the formal potential is 0 V, as the page states it: the coverages equal there, and the face uncharged
    assert.ok(at.start.ok && Math.abs(at.start.terminals.left.V) < 1e-12 && Math.abs(th.FcClO4 / th.Fc - 1) < 1e-12 && Math.abs(at.start.electrodes['Au|acid'].charge) < 1e-15, `T ${T}, λ ${lam}: ${at.start.terminals.left.V} V, ${JSON.stringify(th)}`);
    for (const e of [-0.9, -0.3, 0.1, 0.5, 0.8]) {
      const s = step(e, lam, T, at);
      assert.ok(Math.abs(s.k / rate(e, lam, T) - 1) < 2e-4, `T ${T}, λ ${lam}, η ${e}: ${s.k} vs ${rate(e, lam, T)}`);
    }
  }
  assert.equal(etas.length, 18);
  // Chidsey's νρ (6.73e4, 7e4 in his abstract): at the formal potential 1.30 s⁻¹ each way at 25 °C, so 2.60 for
  // the step (4% over the 2.5 he set it by), 0.58 at 1 °C, 2.46 at 47 °C; the ceiling 3.5e4 s⁻¹
  assert.equal(A, 6.73e4);
  const k0 = (T) => rate(1e-9, 0.85, T) / 2;
  assert.ok(Math.abs(k0(298.15) - 1.30) < 0.005 && Math.abs(k0(274.15) - 0.58) < 0.005 && Math.abs(k0(320.15) - 2.46) < 0.005);
  assert.ok(Math.abs(2 * k0(298.15) / 2.5 - 1.04) < 0.005);
  assert.ok(Math.abs(A * kT(298.15) * Math.sqrt((4 * Math.PI * 0.85) / kT(298.15)) / 3.5e4 - 1) < 0.01);
  // by 0.8 V: Butler–Volmer 500 times faster; one-level Marcus at its peak, η = λ; the temperature 10% there, ×4 at E°′
  assert.ok(Math.abs(rate(0.8, 0.85, 298.15, 'bv') / rate(0.8, 0.85, 298.15) / 523 - 1) < 0.01);
  const mk = (e) => rate(e, 0.85, 298.15, 'marcus');
  assert.ok(mk(0.85) > mk(0.8) && mk(0.85) > mk(0.9));
  assert.ok(Math.abs(rate(0.8, 0.85, 320.15) / rate(0.8, 0.85, 274.15) - 1.10) < 0.01 && Math.abs(k0(320.15) / k0(274.15) - 4.2) < 0.05);
  // the ceiling's share: half for the oxidation at η = λ, 41% for the sum at 0.8 V, 99.9% by 1.5 V
  const ceil = (T) => A * kT(T) * Math.sqrt((4 * Math.PI * 0.85) / kT(T)), L25 = 0.85 / kT(298.15);
  assert.ok(Math.abs((A * kT(298.15) * mhcI(L25, L25)) / ceil(298.15) - 0.5) < 1e-9);
  assert.ok(Math.abs(rate(0.8, 0.85, 298.15) / ceil(298.15) - 0.41) < 0.005 && rate(1.5, 0.85, 298.15) / ceil(298.15) > 0.998);
  // the activation energy at the formal potential, 0.24 eV (λ/4 = 0.21); 2.60 s⁻¹ for the step's relaxation there
  const Ea = (Math.log(k0(320.15) / k0(274.15)) * (kT(298.15) / 298.15)) / (1 / 274.15 - 1 / 320.15); // (R/F = kT/T)
  assert.ok(Math.abs(Ea - 0.2365) < 0.001, `${Ea}`);
  assert.ok(Math.abs(rate(1e-9, 0.85, 298.15) - 2.60) < 0.005);
  // with the coupling held instead of A (A ∝ 1/√T): 2% at 0.8 V, 3.9-fold at the formal potential
  const fixed = (e, T) => rate(e, 0.85, T) * Math.sqrt(298.15 / T);
  assert.ok(Math.abs(fixed(0.8, 320.15) / fixed(0.8, 274.15) - 1.018) < 0.002 && Math.abs(fixed(1e-9, 320.15) / fixed(1e-9, 274.15) - 3.90) < 0.01);
  // Gerischer's overlaps are the oxidation and reduction rates: their areas against the integral
  for (const [e, lam, T] of [[0.5, 0.85, 298.15], [-0.3, 0.6, 320.15]]) {
    const E = Array.from({ length: 4001 }, (_, k) => -3 + 0.0015 * k), s = states(e, lam, T, E), area = (v) => v.reduce((t, x) => t + x, 0) * 0.0015;
    const L = lam / kT(T), want = mhcI(L, e / kT(T)) / Math.sqrt(4 * Math.PI * L);
    assert.ok(Math.abs(area(s.oxidation) / want - 1) < 1e-3 && Math.abs(area(s.reduction) / (mhcI(L, -e / kT(T)) / Math.sqrt(4 * Math.PI * L)) - 1) < 1e-3);
  }
  // the face, next to no capacitance: "its charging is over within a picosecond" (R_s C, the acid's ideal
  // conductivity over its 1 µm), "and its diffuse layer takes a few µV of the step" (at 0.9 V, after it)
  const kappa = ((FARADAY * FARADAY) / (GAS_CONSTANT * 298.15)) * (IONS['H+'].D + IONS['ClO4-'].D) * 1000, tau = (1e-6 / kappa) * Cface;
  assert.ok(Cface === 1e-5 && tau < 1e-12, `R_s C ${tau} s`);
  const at = formal(0.85, 298.15), end = at.dev.advance({ from: at.start, by: 1e-3, V: { left: 0.9 }, rtol: 1e-4, promise: false });
  const psi = end.interfaces['Au|acid'].diffuse.right.psi, q = end.electrodes['Au|acid'].charge;
  assert.ok(psi > 1e-6 && psi < 1e-5 && Math.abs(q / (Cface * (0.9 - psi)) - 1) < 1e-3, `ψ ${psi} V, the face's charge ${q} C/m²`);
  // "Given 1 µF/cm² ... 4 mV of that step across the diffuse layer instead, and ... the oxidation by 13% at 0.8 V"
  const real = await pageTheory(text('chidsey.html').replace('const Cface = 1e-5;', 'const Cface = 0.01;'), ['step', 'formal', 'Cface']);
  const atR = real.formal(0.85, 298.15), endR = atR.dev.advance({ from: atR.start, by: 1e-3, V: { left: 0.9 }, rtol: 1e-4, promise: false });
  const fast = real.step(0.8, 0.85, 298.15, atR).k / rate(0.8, 0.85, 298.15) - 1;
  assert.ok(real.Cface === 0.01 && Math.abs(endR.interfaces['Au|acid'].diffuse.right.psi - 4e-3) < 1e-4 && Math.abs(fast - 0.13) < 0.005, `${endR.interfaces['Au|acid'].diffuse.right.psi} V, ${fast}`);
});

test("demos/frumkin.html: its theory is the simulation's, as the page says", async () => {
  const { compile, FARADAY } = await import('../src2/index.js');
  const { electrode, theory, opened, planeRate, setSite, ions, reactant, L, sweep, Es, face } = await pageTheory(text('frumkin.html'), ['electrode', 'theory', 'opened', 'planeRate', 'setSite', 'ions', 'reactant', 'L', 'sweep', 'Es', 'face']);
  const jlim = (2 * FARADAY * ions['S2O82-'].D * reactant) / L;
  const runs = {}, sols = {};
  for (const a of [0.1, 0.7]) {
    setSite(a * 1e-9);
    for (const salt of [1, 10, 100, 316]) {
      const swept = sweep(compile(electrode(salt)));
      sols[`${a} ${salt}`] = swept;
      let dip = 0, plateau = 0, kmax = 0, trim = 1, early = 0;
      const j = Es.map((E, k) => {
        const sol = swept[k], i = -sol.terminals.left.current, th = theory(salt, E), cl = theory(salt, E, 'classic');
        assert.ok(sol.ok && sol.warnings.length === 0, `${a} nm, ${salt} mM, ${E} V: ${sol.warnings.map((w) => w.message).join(' ')}`);
        if (i < 0.5 * jlim) dip = Math.max(dip, Math.abs(i / th - 1));
        plateau = Math.max(plateau, Math.abs(i - th) / jlim);
        kmax = Math.max(kmax, planeRate(sol));
        trim = Math.min(trim, th / cl);
        if (planeRate(sol) < 0.1) early = Math.max(early, Math.abs(th / cl - 1));
        return i;
      });
      runs[`${a} ${salt}`] = j;
      // "about 5 m/s at −1.2 V in dilute salt, 10 to 20 in the strongest"
      if (salt === 1) assert.ok(planeRate(swept.at(-1)) > 4 && planeRate(swept.at(-1)) < 7, `${a} nm, 1 mM: k_f at −1.2 V ${planeRate(swept.at(-1))}`);
      if (salt === 316) assert.ok(kmax > 10, `${a} nm, 316 mM: k_f up to ${kmax}`);
      // "to 0.1% where the current is down", "the plateau by about 1%", "below 25 m/s in this window"
      assert.ok(dip < 1e-3 && plateau < 1.2e-2 && kmax < 25, `${a} nm, ${salt} mM: ${dip} in the dip, ${plateau} of the limit, k_f up to ${kmax} m/s`);
      // "costs little until ... k_f past about 1 m/s" (under 3% while it's below 0.1 m/s), "by up to a third at −1.2 V"
      assert.ok(early < 3e-2 && trim > 0.66, `${a} nm, ${salt} mM: the layer's resistance ${early} while k_f < 0.1 m/s, down to ${trim} of the classic`);
    }
  }
  // "with small sites the current turns and rises within the window, while on sites 0.7 nm across ... it keeps falling"
  const past = (j) => j.filter((_, k) => Es[k] < -0.3);
  const small = past(runs['0.1 1']), big = past(runs['0.7 1']);
  assert.ok(small.at(-1) > 1.5 * Math.min(...small), `0.1 nm: ${Math.min(...small)} at the least, ${small.at(-1)} at −1.2 V`);
  assert.ok(big.every((v, k) => k === 0 || v < big[k - 1]), `0.7 nm: ${big}`);
  // "the minimum moves the other way ... −0.79 V in 1 mM and −0.61 V in 0.1 M, where it's a dip of under 10%";
  // "it about doubles from the minimum to −1.2 V in dilute salt (the classic correction's triples)"
  setSite(0.1e-9);
  const fine = Array.from({ length: 101 }, (_, k) => -0.2 - 0.01 * k);
  const least = (salt, kind) => {
    const j = fine.map((E) => theory(salt, E, kind)), k = j.indexOf(Math.min(...j));
    return { E: fine[k], rise: j.at(-1) / j[k], depth: j[k] / theory(salt, 0.4, kind) };
  };
  const [m1, m100] = [least(1), least(100)], c1 = least(1, 'classic');
  assert.ok(Math.abs(m1.E + 0.79) < 0.015 && Math.abs(m100.E + 0.61) < 0.015 && m100.depth > 0.9, `${JSON.stringify(m1)}, ${JSON.stringify(m100)}`);
  assert.ok(Math.abs(m1.rise - 2.1) < 0.2 && Math.abs(c1.rise - 3) < 0.25, `${m1.rise}, ${c1.rise}`);
  // the bulk end at the bulk's composition with φ = 0 there (each ion held at its level, the lattice's activity in
  // it), at the slider's corners
  for (const key of ['0.1 1', '0.1 316', '0.7 1', '0.7 316']) {
    const sol = sols[key].at(-1), salt = +key.split(' ')[1], b = { 'Na+': salt + 2 * reactant + 4e-5, 'F-': salt, 'S2O82-': reactant, 'SO42-': 2e-5 };
    for (const n of Object.keys(b)) assert.ok(Math.abs(sol.c[n].at(-1) / b[n] - 1) < 1e-9, `${key}: ${n} at the bulk end ${sol.c[n].at(-1)} against ${b[n]}`);
    assert.ok(Math.abs(sol.phi.at(-1)) < 1e-9, `${key}: φ at the bulk end ${sol.phi.at(-1)}`);
  }
  // the layer resolved on the grid: no analytic diffuse layer beside the face, and its charge the inner layer's
  for (const sol of sols['0.7 1']) {
    const f = sol.interfaces[face], q = sol.electrodes[face].charge, V = sol.terminals.left.V, phi = sol.phi[sol.region.indexOf(1)];
    assert.ok(Object.keys(f.diffuse).length === 0 && Math.abs(q / (0.17 * (V + 0.19 - phi)) - 1) < 1e-9, `${V} V: ${q} C/m²`);
  }
  // "However fast the reaction, that caps the current at the limiting current times L/(L + K) ... and the cap falls"
  for (const a of [0.1, 0.7]) {
    setSite(a * 1e-9);
    let lastK = 0;
    for (const [k, E] of Es.entries()) {
      const sol = sols[`${a} 1`][k];
      if (E > -0.3) continue;
      const { K } = opened(sol), j = -sol.terminals.left.current;
      assert.ok(K > lastK && j <= (1.02 * jlim * L) / (L + K), `${a} nm, ${E} V: K ${K} after ${lastK}, ${j / jlim} of the limit against ${L / (L + K)}`);
      lastK = K;
    }
  }
  // "Most of K builds up within an ångström or two of the plane"; and the plane's level is what K says it is: the
  // grid's resolved plane against K by quadrature from the edge, two routes: the plane's deficit 1 − u₀ (0.04
  // to 0.18 here) within 1e-4 of K's (in 1.x's analytic layer the plane was drawn by K itself, 1e-6 by
  // construction).
  setSite(0.7e-9);
  for (const [k, E] of Es.entries()) {
    const sol = sols['0.7 1'][k];
    if (E > -0.95) continue;
    const lay = opened(sol), u0 = lay.u[0], k2 = lay.x.findIndex((x) => x > 2e-10);
    const far = u0 + (lay.N * lay.K) / (ions['S2O82-'].D * lay.c['S2O82-']);
    assert.ok((lay.u[k2] - u0) / (lay.u.at(-1) - u0) > 0.5, `${E} V: ${(lay.u[k2] - u0) / (lay.u.at(-1) - u0)} of K within 2 Å`);
    assert.ok(Math.abs(far - 1) < 1e-4 * (1 - u0), `${E} V: the plane's level ${u0}, and back out ${far}`);
  }
});

test('demos/hydrogen.html: the three routes against their steady theory, the Tafel slopes and the volcano, as the page says', async () => {
  const { FARADAY } = await import('../src2/index.js');
  const { steady, sweep, volcano, exchange, Es, dGs, MECHS, electrode, Cface, face } = await pageTheory(text('hydrogen.html'), ['steady', 'sweep', 'volcano', 'exchange', 'Es', 'dGs', 'MECHS', 'electrode', 'Cface', 'face']);
  // the simulated currents and coverages against the theory: 4e-6 (the most at 4.6 A/cm², 4.002e-6 there:
  // 1.x's 3.75e-6, and 2.5e-7 the face's 20 nV, the double layer 2.0 needs under a surface)
  for (const mech of ['volmer', 'heyrovsky', 'tafel']) {
    for (const dG of [-0.2, 0.1, 0.3]) {
      sweep(dG, mech).forEach((s, j) => {
        const th = steady(Es[j], dG, mech);
        assert.ok(Math.abs(s.i - th.i) < 4.05e-6 * Math.max(Math.abs(th.i), 1e-6) && Math.abs(s.theta / th.theta - 1) < 4e-6, `${mech} ${dG} ${Es[j]}: ${s.i} vs ${th.i}`);
      });
    }
  }
  // the volcano's points: 1e-7
  for (const mech of ['volmer', 'heyrovsky', 'tafel']) {
    volcano(mech).forEach((v, j) => {
      const th = exchange(dGs[j], mech);
      assert.ok(Math.abs(v / th - 1) < 1e-7, `${mech} ${dGs[j]}: ${v} vs ${th}`);
    });
  }
  // the Tafel slopes (mV per decade, from ±2 mV): a slow Volmer step 118 on a weak binder and 40 on a strong
  // one (θ near 1), the mirror image of a slow Heyrovsky step's 40 on a weak binder, which bends up through
  // 118 as the surface fills; a slow Tafel step 29.7, then its limit on a full surface, 2F k_T e^{ΔG/kT}
  const slope = (E, dG, mech) => 4 / Math.log10(steady(E - 0.002, dG, mech).i / steady(E + 0.002, dG, mech).i);
  assert.ok(Math.abs(slope(-0.25, 0.2, 'volmer') - 118.3) < 0.2);
  assert.ok(Math.abs(slope(-0.1, -0.2, 'volmer') - 40) < 1 && steady(-0.1, -0.2, 'volmer').theta > 0.9);
  assert.ok(Math.abs(slope(-0.075, 0.2, 'heyrovsky') - 39.5) < 0.3 && steady(-0.075, 0.2, 'heyrovsky').theta < 0.01);
  assert.ok(Math.abs(slope(-0.29, 0.2, 'heyrovsky') - 118) < 6);
  assert.ok(Math.abs(slope(-0.4, 0.2, 'heyrovsky') - 139) < 1 && Math.abs(steady(-0.4, 0.2, 'heyrovsky').x - 0.9) < 0.01); // (the acid's supply)
  // the mirror: the Volmer route at −ΔG the Heyrovsky route at +ΔG, the same current, covered and bare swapped
  for (const E of [0.05, -0.1, -0.2, -0.3, -0.4]) {
    const a = steady(E, -0.2, 'volmer'), b = steady(E, 0.2, 'heyrovsky');
    assert.ok(Math.abs(a.i / b.i - 1) < 1e-9 && Math.abs(a.theta + b.theta - 1) < 1e-9, `mirror at ${E}`);
  }
  // the Tafel route's limit, i₀(1 + e^{ΔG/kT})²: 1.06 i₀ at platinum's −0.09 eV (i₀ from ±1 mV, so 1e-3)
  for (const dG of [-0.09, 0, 0.1]) assert.ok(Math.abs(steady(-1, dG, 'tafel').i / exchange(dG, 'tafel') / (1 + Math.exp((dG * FARADAY) / (8.314462618 * 298.15))) ** 2 - 1) < 1e-3, `tafel limit ${dG}`);
  assert.ok(Math.abs(slope(-0.075, 0.2, 'tafel') - 29.7) < 0.3);
  const lim = 2 * FARADAY * MECHS.tafel.T * Math.exp((-0.2 * FARADAY) / (8.314462618 * 298.15));
  assert.ok(Math.abs(steady(-0.6, -0.2, 'tafel').i / lim - 1) < 1e-3 && steady(-0.6, -0.2, 'tafel').theta > 0.99);
  // the volcano: exactly symmetric about 0 for every route, its legs a decade per 118 meV (per 59 for the Tafel route)
  for (const mech of ['volmer', 'heyrovsky', 'tafel']) for (const d of [0.05, 0.15, 0.25]) assert.ok(Math.abs(exchange(d, mech) / exchange(-d, mech) - 1) < 1e-6, `${mech} ±${d}`);
  const leg = (mech) => 100 / Math.log10(exchange(0.2, mech) / exchange(0.3, mech)); // meV per decade
  assert.ok(Math.abs(leg('heyrovsky') - 118.3) < 1.5 && Math.abs(leg('volmer') - 118.3) < 1.5 && Math.abs(leg('tafel') - 59.2) < 1, `${leg('heyrovsky')} ${leg('tafel')}`);
  // the face, next to no capacitance (driftlet holds a surface only on a double layer): uncharged at
  // equilibrium (its zero charge at E = 0, the acid's φ 0 there), and its diffuse layer at −0.4 V taking
  // "no more than 20 nV of the potential from the steps", on every route
  const { compile } = await import('../src2/index.js');
  for (const mech of ['volmer', 'heyrovsky', 'tafel']) {
    const dev = compile(electrode(0.1, mech)), rest = dev.solve({ V: { left: 0 } }), hard = dev.solve({ from: rest, V: { left: -0.4 } });
    const psi = hard.interfaces[face].diffuse.right.psi;
    assert.ok(Cface === 1e-7 && Math.abs(rest.electrodes[face].charge) < 1e-20 && Math.abs(psi) < 2e-8 && Math.abs(psi) > 1e-9, `${mech}: ${rest.electrodes[face].charge} C/m² at rest, ψ ${psi} V at −0.4 V`);
  }
});

test('demos/cell.html: Mullins–Noda and Cl⁻ at Nernst at the sliders\' corners, the pump below its static head, and the run-down to Donnan, as the page says', async () => {
  const { compile } = await import('../src2/index.js');
  const { check } = await import('../src2/kit.js');
  const { cell, read, nernst, mullinsNoda, donnan, stopPump, rundown, face, pump, VT } = await pageTheory(text('cell.html'), ['cell', 'read', 'nernst', 'mullinsNoda', 'donnan', 'stopPump', 'rundown', 'face', 'pump', 'VT']);
  const at = (Ko, rNa, dG) => ({ Ko: 10 ** Ko, rNa: 10 ** rNa, dG: 1000 * dG });
  const states = [at(0.7, -1.4, 50), at(0, -1.4, 50), at(1.3, -1.4, 50), at(0.7, -2.5, 50), at(0.7, 0, 50), at(0.7, -1.4, 30), at(0.7, -1.4, 60), at(0, 0, 30), at(1.3, -2.5, 60)];
  for (const p of states) {
    const s = compile(cell(p)).solve(), { Vm, o, i } = read(s);
    // "the Mullins–Noda equation ... whatever the pump's kinetics"; "Cl⁻ ... sits at its Nernst potential"
    assert.ok(s.ok && Math.abs(Vm - mullinsNoda(p, o, i)) < 1e-9 && Math.abs(Vm - nernst('Cl-', o, i)) < 1e-9, `${JSON.stringify(p)}: V_m ${Vm}, Mullins–Noda ${mullinsNoda(p, o, i)}, E_Cl ${nernst('Cl-', o, i)}`);
    // the pump runs forward, below its static head: the work per cycle, 3Δμ̄_Na − 2Δμ̄_K, under ΔG_ATP
    const g = s.x.length - 1, work = 3 * (s.mu['Na+'][0] - s.mu['Na+'][g]) - 2 * (s.mu['K+'][0] - s.mu['K+'][g]);
    assert.ok(s.interfaces[face].rates[0].rate > 0 && work > 0 && work < p.dG, `${JSON.stringify(p)}: ${work} J/mol of ${p.dG}`);
  }
  // "the pump's vmax is 1.4 × 10⁻⁷ mol/(m²·s), about 840 pumps per µm² at 100 cycles a second"
  assert.ok(pump(50e3).saturating.vmax === 1.4e-7 && Math.abs((1.4e-7 * 6.02214076e23 * 1e-12) / 100 - 843) < 1);
  // the kit's checks on the steady state pass: the ledgers, the power the ATP brings, the finer grid
  const rest = compile(cell(states[0])).solve(), report = check(rest);
  assert.ok(report.ok && ['balance', 'power', 'grid'].every((n) => report.items.find((it) => it.name === n)?.ok === true), report.text);
  // the pump stopped: "it slides, over hours ... toward Donnan equilibrium", the dashed line: still 24 mV
  // from it at an hour, within 0.1 mV by the chart's 8 h, and there, every permeant ion's step zero
  const run = stopPump(states[0]), { o, i: i0 } = read(run.steady), dn = donnan(o, i0['A-']);
  const hour = read((run.state = rundown(run, 3600))).Vm, eight = read((run.state = rundown(run, 8 * 3600))).Vm;
  assert.ok(Math.abs(hour - dn.Vm) > 0.02 && Math.abs(eight - dn.Vm) < 1e-4, `${hour}, ${eight} V; Donnan ${dn.Vm}`);
  const end = rundown(run, 72 * 3600), { Vm, i } = read(end);
  assert.ok(Math.abs(Vm - dn.Vm) < 1e-5 && ['Na+', 'K+', 'Cl-'].every((s) => Math.abs(i[s] / dn.i[s] - 1) < 1e-4) && Math.abs(-VT * Math.log(dn.r) - dn.Vm) < 1e-15, `${Vm} V against ${dn.Vm}; ${JSON.stringify(i)} against ${JSON.stringify(dn.i)}`);
});

test('demos/myelin.html: the spikes against the compartmental cables in its script, as the page says', async () => {
  const { compile, cable, myelinated, bare, settle, stimulus, STIM, SETTLE, velocity } = await pageTheory(text('myelin.html'), ['compile', 'cable', 'myelinated', 'bare', 'settle', 'stimulus', 'STIM', 'SETTLE', 'velocity']);
  // when the spike crosses −30 mV at the cable's points, simulated from rest (as the page settles it),
  // recorded every microsecond, against the cable
  const arrivals = (def, kind, th) => {
    const dev = compile(def), rest = settle(dev);
    assert.ok(rest.ok, rest.reason);
    const end = rest.x.at(-1), probes = th.x.filter((x) => x <= end).map((x) => ({ x, quantity: 'phi' }));
    const r = dev.advance({ from: rest, to: SETTLE + 2e-3, rtol: 1e-5, maxStep: 5e-6, promise: false, I: { stim: stimulus(STIM[kind]) }, record: { every: 1e-6, probes } });
    assert.ok(r.ok, r.reason);
    const { t, probes: pr } = r.trace;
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
    const th = cable(p), a = arrivals(myelinated(p), 'myelinated', th);
    assert.ok(worst(a, th) < 1.5e-6 && a.filter(Number.isFinite).length > 30, `${p.wraps} wraps: ${worst(a, th)} s`);
    if (p.wraps === 200) assert.ok(Math.abs(last(a, th).sim - 0.477e-3) < 1e-6, `${last(a, th).sim} s to the last point`);
  }
  const tb = cable({}, { bare: true }), b = arrivals(bare(), 'bare', tb);
  assert.ok(worst(b, tb) < 4e-6, `bare: ${worst(b, tb)} s`);
  // the speeds the text quotes: conduction velocities on the cable three times as long (the simulation
  // follows the cable), and the readout's 1 cm over the time from the pulse at the defaults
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

test('demos/axon.html: the spike against the space-clamped Hodgkin–Huxley equations in its script, and the K⁺ piling up behind the Schwann cells, as the page says', async () => {
  const { compile, axon, settle, run, hhODE, stimOn, stimulus, SPACES, OUT } = await pageTheory(text('axon.html'), ['compile', 'axon', 'settle', 'run', 'hhODE', 'stimOn', 'stimulus', 'SPACES', 'OUT']);
  // (every period on the slider, under each outside: a waveform the call takes, at most two points at a
  // time, its pulse where stimOn says. A settling a whole number of periods long put three points at
  // t = 0, refused, in both trees: latency's drag found it)
  for (const space of ['open', 'fh']) {
    for (let ms = 4; ms <= 50; ms++) {
      const p = { I: 0.1, period: ms * 1e-3, space }, w = stimulus(p), S = SPACES[space].settle;
      assert.ok(w.t.every((x, k) => k < 2 || !(x === w.t[k - 1] && x === w.t[k - 2])) && w.t.at(-1) === p.period, `${space}, ${ms} ms: ${JSON.stringify(w.t)}`);
      for (let j = 1; j < w.t.length; j++) {
        if (w.t[j] === w.t[j - 1]) continue;
        const mid = 0.5 * (w.t[j - 1] + w.t[j]), t = Math.ceil(S / p.period) * p.period + mid; // (the waveform's clock is the state's)
        assert.equal(w.values[j] > 0, stimOn(t, p), `${space}, ${ms} ms: on at ${mid} s into the period`);
      }
    }
  }
  const up = (ts, Vs) => {
    for (let i = 1; i < ts.length; i++) if (Vs[i - 1] < -0.03 && Vs[i] >= -0.03) return ts[i - 1] + ((ts[i] - ts[i - 1]) * (-0.03 - Vs[i - 1])) / (Vs[i] - Vs[i - 1]);
    return NaN;
  };
  // The page's run from its settle, recorded at its probes: V_m (φ in − φ out at the membrane), the
  // gates, K⁺ just outside, and the membrane's K⁺ flux.
  const train = (p, pulses) => {
    const s = SPACES[p.space], dev = compile(axon(p)), rest = settle(dev, p);
    assert.ok(rest.ok, rest.reason);
    const probes = [{ x: s.x, quantity: 'phi', region: s.outside }, { x: s.x, quantity: 'phi', region: 'axoplasm' }, ...['m', 'h', 'n'].map((g) => ({ interface: s.face, gate: g })), { x: s.x, species: 'K+', region: s.outside }, { interface: s.face, flux: 'K+' }];
    const r = run(dev, rest, s.settle + pulses * p.period - 1e-3, p, probes);
    assert.ok(r.ok, r.reason);
    const { t, probes: pr } = r.trace, V = t.map((_, k) => pr[1][k] - pr[0][k]);
    // (each pulse's first record: the first lands on the settle's end, row 0)
    const starts = t.flatMap((x, k) => (stimOn(x, p) && (k === 0 || !stimOn(t[k - 1], p)) ? [k] : []));
    // (each pulse's period: its V, its peak, and the HH equations from the membrane's state at its start)
    const period = (j, outside) => {
      const k0 = starts[j], ks = t.map((_, k) => k).filter((k) => k >= k0 && t[k] < t[k0] + p.period - 1e-9);
      const ode = hhODE(p, { t0: t[k0], V: V[k0], m: pr[2][k0], h: pr[3][k0], n: pr[4][k0] }, t[k0] + 0.9 * p.period, 2e-6, outside?.(k0));
      return { k0, ks, ts: ks.map((k) => t[k]), vs: ks.map((k) => V[k]), peak: Math.max(...ks.map((k) => V[k])), ode };
    };
    return { t, V, K: pr[5], JK: pr[6], starts, period };
  };
  // the open sea water: from each pulse, the peak within 1 mV and the upstroke (−30 mV) within 40 µs
  // (1.x's test, moved: its three states, the second pulse)
  for (const p of [{ I: 0.1, period: 25e-3, T: 279.45, na: 1, k: 1, space: 'open' }, { I: 0.1, period: 25e-3, T: 293.15, na: 1, k: 1, space: 'open' }, { I: 1, period: 25e-3, T: 279.45, na: 1, k: 0.2, space: 'open' }]) {
    const { ts, vs, peak, ode } = train(p, 2).period(1);
    const odePeak = Math.max(...ode.V);
    assert.ok(peak > -0.02 && Math.abs(peak - odePeak) < 1e-3, `${JSON.stringify(p)}: peak ${peak} vs ${odePeak}`); // (fired; at 20 °C it barely reaches −9 mV)
    assert.ok(Math.abs(up(ts, vs) - up(ode.t, ode.V)) < 40e-6, `${JSON.stringify(p)}: upstroke ${up(ts, vs)} vs ${up(ode.t, ode.V)}`);
  }
  // Behind the Schwann cells (a permeability across the Donnan face between the sea and the 30 nm
  // space), the default train: "at true rest it's 21" mM, "the space's K⁺ at true rest moves that rest
  // only half a millivolt"; "each spike adds 3 to 4 mM (10 to 12 pmol/cm² of K⁺ leaves per spike)";
  // "between spikes ... K⁺ just outside the membrane climbs from 24 to 27 mM"; "between spikes the
  // membrane climbs to 3 mV above its rest (−59 against −62 mV)"; "each spike's undershoot is
  // shallower than the last"; and the HH equations "fed the space's K⁺ as the simulation has it at
  // each pulse, they agree again, peaks within 0.8 mV" (measured 0.70 at worst; at the sea's they don't fire past the first).
  const p = { I: 0.1, period: 25e-3, T: 279.45, na: 1, k: 1, space: 'fh' }, fh = train(p, 8), open = train({ ...p, space: 'open' }, 1);
  assert.ok(Math.abs(fh.K[0] - 21) < 0.3, `K⁺ at rest ${fh.K[0]} mM`);
  assert.ok(Math.abs(fh.V[0] + 0.062) < 5e-4 && Math.abs(fh.V[0] - open.V[0] - 5e-4) < 2e-4, `rest ${fh.V[0]} V behind the space, ${open.V[0]} in the open`);
  assert.equal(fh.starts.length, 8);
  const periods = fh.starts.map((_, j) => fh.period(j, (k0) => ({ ...OUT, 'K+': fh.K[k0] })));
  periods.forEach(({ k0, ks, peak, ode }, j) => {
    const added = Math.max(...ks.map((k) => fh.K[k])) - fh.K[k0];
    let Q = 0;
    for (let q = 1; q < ks.length; q++) Q -= 0.5 * (fh.JK[ks[q - 1]] + fh.JK[ks[q]] - 2 * fh.JK[0]) * (fh.t[ks[q]] - fh.t[ks[q - 1]]);
    if (j < 4) assert.ok(added > 2.8 && added < 4.1 && Q * 1e8 > 10 && Q * 1e8 < 12.5, `pulse ${j}: +${added} mM, ${Q * 1e8} pmol/cm² of K⁺ out beyond the resting leak`);
    assert.ok(Math.abs(peak - Math.max(...ode.V)) < 8e-4, `pulse ${j}: peak ${peak} V, the HH equations fed the space's K⁺ ${Math.max(...ode.V)}`);
  });
  const ends = periods.map(({ ks }) => fh.K[ks.at(-1)]), late = periods.map(({ ks }) => Math.max(...ks.filter((k) => fh.t[k] > fh.t[ks[0]] + 0.6 * p.period).map((k) => fh.V[k])));
  const under = periods.map(({ ks }) => Math.min(...ks.map((k) => fh.V[k])));
  assert.ok(Math.abs(ends[0] - 24) < 0.5 && Math.abs(ends.at(-1) - 27) < 0.5, `K⁺ at each period's end ${ends}`);
  assert.ok(late.slice(3).every((v) => Math.abs(v + 0.059) < 5e-4), `V_m late in each period ${late}`);
  assert.ok(under.slice(0, 5).every((v, j) => j === 0 || v > under[j - 1]), `undershoots ${under}`);
  // (at the sea's K⁺ the equations fire once and not again: the gap is the point)
  const atSea = [0, 1].map((j) => Math.max(...fh.period(j).ode.V));
  assert.ok(atSea[0] > 0 && atSea[1] < -0.05, `the HH equations at the sea's K⁺: peaks ${atSea}`);
});

test('demos/propagation.html: the spike\'s speed, cable theory\'s √a, its peak, heat block and the Na⁺ it lets in, as the page says', async () => {
  const { compile, axon, settle, run, SETTLE, SITES, Dof, IN } = await pageTheory(text('propagation.html'), ['compile', 'axon', 'settle', 'run', 'SETTLE', 'SITES', 'Dof', 'IN']);
  // From rest, one pulse at SETTLE (a period that divides it), the page's own run: when the spike
  // crosses −30 mV at each site, its peaks there, and Na⁺ at 3 cm against rest.
  const spike = (c, by = 4e-3) => {
    const p = { a: 238.2e-6, T: 291.65, na: 1, period: 10e-3, ...c };
    const dev = compile(axon(p)), rest = settle(dev), r = run(dev, rest, SETTLE + by, p);
    assert.ok(rest.ok && r.ok, rest.reason ?? r.reason);
    const { t, probes } = r.trace;
    const up = (v) => {
      for (let i = 1; i < t.length; i++) if (v[i - 1] < -0.03 && v[i] >= -0.03) return t[i - 1] + ((t[i] - t[i - 1]) * (-0.03 - v[i - 1])) / (v[i] - v[i - 1]);
      return NaN;
    };
    const u = probes.map(up), g = rest.x.findIndex((x) => x >= 0.03);
    return { u, speed: (j) => (SITES[j] - SITES[0]) / (u[j] - u[0]), peaks: probes.map((v) => Math.max(...v)), dNa: r.c['Na+'][g] / rest.c['Na+'][g] - 1 };
  };
  // "the spike runs down the axon at 18.7 m/s, within half a percent of the 18.8 m/s Hodgkin and
  // Huxley computed"; "matches the cable equation, solved separately, to 2e-3 (18.73 m/s)"; the peak
  // "about +25 mV"; Na⁺ "by a few parts per million per spike in the giant axon"
  const hh = spike({});
  assert.ok(Math.abs(hh.speed(2) / 18.73 - 1) < 2e-3 && Math.abs(hh.speed(2) / 18.8 - 1) < 5e-3, `${hh.speed(2)} m/s`);
  assert.ok(hh.peaks.every((v) => Math.abs(v - 0.025) < 1.5e-3), `peaks ${hh.peaks}`);
  assert.ok(hh.dNa > 1e-6 && hh.dNa < 1e-5, `Na⁺ +${hh.dNa}`);
  // "goes as the square root of the radius": 10 µm, from 1 to 3 cm, against 18.73 √(a/238 µm), and
  // Na⁺ "about two in ten thousand" there
  const thin = spike({ a: 10e-6 }, 9e-3), cable = 18.73 * Math.sqrt(10 / 238.2);
  assert.ok(Math.abs(thin.speed(1) / cable - 1) < 0.015 && Math.abs(thin.dNa - 2e-4) < 0.4e-4, `${thin.speed(1)} m/s against ${cable}; Na⁺ +${thin.dNa}`);
  // "With 60% of the Na⁺ channels it slows to 15 m/s; with 40% it can't propagate at all"
  const sixty = spike({ na: 0.6 });
  assert.ok(Math.abs(sixty.speed(2) - 15) < 0.5, `${sixty.speed(2)} m/s`);
  assert.ok(spike({ na: 0.4 }).u.every(Number.isNaN));
  // "at 34.5 °C it still travels, peaking at −20 mV, and at 35 °C it dies out within a few centimetres"
  const warm = spike({ T: 273.15 + 34.5 });
  assert.ok(Number.isFinite(warm.u[2]) && warm.peaks.every((v) => Math.abs(v + 0.02) < 1e-3), `peaks ${warm.peaks}`);
  const hot = spike({ T: 273.15 + 35 });
  assert.ok(Number.isFinite(hot.u[0]) && Number.isNaN(hot.u[1]) && Number.isNaN(hot.u[2]), `crossings ${hot.u}`);
  // the current along the axoplasm "more than half (57%) by K⁺ ... 28% by the large anions ... (Na⁺
  // and Cl⁻ ...) 7% each": each ion's share of the conductivity, z²Dc
  const k = (s) => Dof[s] * IN[s], all = ['Na+', 'K+', 'Cl-', 'A-'].reduce((a, s) => a + k(s), 0);
  assert.deepEqual(['K+', 'A-', 'Na+', 'Cl-'].map((s) => Math.round((100 * k(s)) / all)), [57, 28, 7, 7]);
});

test('demos/daniell.html: the bridged cell against the numbers the page gives', async () => {
  const { compile, FARADAY } = await import('../src2/index.js');
  const { henderson, IONS } = await import('../src2/kit.js');
  const { cell, begin, discharge, copperLeft, capacity, emf0, zincV, anolyte, catholyte, bridge, arm, span } = await pageTheory(text('daniell.html'), ['cell', 'begin', 'discharge', 'copperLeft', 'capacity', 'emf0', 'zincV', 'anolyte', 'catholyte', 'bridge', 'arm', 'span']);
  // "1.10 V apart"; "in this tube the bridge holds 15 times the salt of each solution"
  assert.ok(Math.abs(emf0 - 1.10) < 0.005 && Math.abs((bridge['K+'] * span) / (anolyte['Zn2+'] * arm) - 15) < 1e-12, `${emf0}`);
  const dev = compile(cell('bridge')), names = dev.definition.regions.map((r) => r.name);
  const node = (r, name, end) => (end === 'first' ? r.region.indexOf(names.indexOf(name)) : r.region.lastIndexOf(names.indexOf(name)));
  const start = begin(dev);
  // the start: the zinc held at its couple's level on the SHE scale, so the anolyte's φ starts near 0, not
  // 0.79 V off (−84 mV after the first µs: the zinc's overpotential as it dissolves to plate the trace of Cu²⁺
  // at once), the zinc's face holding no double layer
  assert.ok(start.ok && start.terminals.left.V === zincV && Math.abs(start.phi[node(start, 'anolyte', 'last')]) < 0.1 && start.electrodes['Zn|anolyte'].charge === 0, `φ ${start.phi[node(start, 'anolyte', 'last')]} V`);
  // "at open circuit, as the junctions form, φ steps by +1.05 mV at the zinc side's junction and −0.89 mV at
  // the copper side's (Henderson's formula gives +0.98 and −1.00 mV for these solutions)" (1.x's, measured
  // the same way: +1.052 and −0.888 mV)
  const zincSide = start.phi[node(start, 'salt bridge', 'first')] - start.phi[node(start, 'anolyte', 'last')];
  const copperSide = start.phi[node(start, 'catholyte', 'first')] - start.phi[node(start, 'salt bridge', 'last')];
  assert.ok(Math.abs(zincSide - 1.05e-3) < 5e-6 && Math.abs(copperSide + 0.89e-3) < 5e-6, `${zincSide}, ${copperSide}`);
  assert.deepEqual([henderson(anolyte, bridge, IONS), henderson(bridge, catholyte, IONS)].map((v) => (1e3 * v).toFixed(2)), ['0.98', '-1.00']); // (+0.9849: the page said 0.99 on 1.x)
  // "within the hour it has flooded both with about 0.2 M KCl", at the page's load
  const hour = discharge(dev, start, 3600, 10 ** -1.5), mid = (r, name) => r.c['K+'][(node(r, name, 'first') + node(r, name, 'last')) >> 1];
  assert.ok([mid(hour, 'anolyte'), mid(hour, 'catholyte')].every((c) => c > 180 && c < 240), `${mid(hour, 'anolyte')}, ${mid(hour, 'catholyte')} mM`);
  // "under a heavy load the voltage rises at first": at the slider's heaviest, 36 mV at 10 s, 67 mV at an hour
  const heavy = discharge(dev, start, 3600, 1e-3), Vh = heavy.trace.terminals.right.V.map((V, k) => V - heavy.trace.terminals.left.V[k]);
  const at10 = Vh[heavy.trace.t.findIndex((t) => t >= 10 - 1e-9)];
  assert.ok(Math.abs(at10 - 0.036) < 0.002 && Math.abs(Vh.at(-1) - 0.067) < 0.002, `${at10} V at 10 s, ${Vh.at(-1)} V at an hour`);
  // "at the lightest load here, over ten days, the bridged cell loses about a fifth of its charge this way"
  // (to Cu²⁺ plating onto the zinc): 0.185 of the capacity, flat by day 7 (1.x's 0.1848)
  const cu0 = copperLeft(start);
  let s = start, q = 0;
  for (let d = 1; d <= 10; d++) {
    s = discharge(dev, s, d * 86400, 1);
    q -= s.trace.total.right;
  }
  const plated = 2 * FARADAY * (cu0 - copperLeft(s)) - q;
  assert.ok(Math.abs(plated / capacity - 0.185) < 0.003 && s.terminals.right.V - s.terminals.left.V < 1e-3, `${plated / capacity} of the capacity plated, ${q / capacity} delivered`);
});

test('demos/charging-starter.html: its checks hold, as the page says', async () => {
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(text('charging-starter.html').split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('// The page:')).replaceAll("'../src2/", `'${pathToFileURL(join(root, 'src2')).href}/`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  const { device, rest, stepTo, tau, debye, bulk, gouyChapman, RT } = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { device, rest, stepTo, tau, debye, bulk, gouyChapman, RT };`).toString('base64')}`);
  const F = 96485.33212;
  // The page's clock: 0.01 τ to 1000 τ, 25 points a decade, each advance as the page's (its options
  // read from the script, the budget aside). Returns the charge's fraction of its final value at each.
  const opts = /device\.advance\(\{ from: state, to: step\.t0 \+ times\[k\], V: \{ left: step\.V \}, budgetMs: 12, (.*) \}\);/.exec(script)[1];
  assert.equal(opts, 'promise: false');
  const play = (psi, until = 1000, look = () => {}) => {
    const step = stepTo(psi), pts = [];
    let state = rest;
    for (let k = 0; k < 126 && 10 ** (-2 + k / 25) <= until * 1.0001; k++) {
      const sol = (state = device.advance({ from: state, to: step.t0 + tau * 10 ** (-2 + k / 25), V: { left: step.V }, promise: false }));
      assert.ok(sol.ok && sol.done, `ψ ${psi}: ${sol.reason} at step ${k}`);
      pts.push([(sol.time - step.t0) / tau, (sol.terminals.left.charge - step.D0) / step.Q]);
      look(sol, pts.at(-1)[0]);
    }
    return { step, pts };
  };
  // (at rest the electrode is uncharged at the bulk's φ, which the bath's level puts at 0)
  assert.ok(Math.abs(bulk) < 1e-9 && Math.abs(rest.terminals.left.charge) < 1e-12, `${bulk} V, ${rest.terminals.left.charge} C/m²`);
  const reach = (pts, u) => {
    const k = pts.findIndex(([, q]) => q >= u), [t0, q0] = pts[k - 1], [t1, q1] = pts[k];
    return t0 + ((u - q0) / (q1 - q0)) * (t1 - t0);
  };
  // "After a 5 mV step, the charge still to come falls as e^(−t/τ) from τ to 3 τ, with τ within 0.2% of λL/D̄ = 16 ns"
  assert.equal((tau * 1e9).toFixed(0), '16');
  let early;
  const small = play(0.005, 1000, (sol) => { if (!early) early = sol; });
  const left = (t) => 1 - small.pts[small.pts.findIndex(([s]) => s >= t)][1], when = (t) => small.pts[small.pts.findIndex(([s]) => s >= t)][0];
  const fitted = (when(3) - when(1)) / Math.log(left(1) / left(3));
  assert.ok(Math.abs(fitted - 1) < 2e-3, `τ fitted ${fitted} of λL/D̄`);
  // "Every step settles on the steady state, whose charge is Gouy–Chapman's to 0.04%"
  for (const psi of [0.005, 0.1, 0.2]) assert.ok(Math.abs(stepTo(psi).Q / gouyChapman(psi) - 1) < 5e-4, `ψ ${psi}`);
  assert.ok(Math.abs(small.pts.at(-1)[1] - 1) < 1e-4, 'settled by 1000 τ');
  // "φ halfway across is still 0.49 ψ at 0.01 τ"
  const mid = early.x.findIndex((x) => x >= 15 * debye);
  assert.equal(((early.phi[mid] - bulk) / 0.005).toFixed(2), '0.49');
  // "63% of the charge comes at 2.6 τ for 0.1 V and 32 τ for 0.2 V"; "cosh(Fψ/2RT), 25-fold at 0.2 V"
  const t1 = reach(play(0.1).pts, 1 - Math.exp(-1));
  assert.equal(t1.toFixed(1), '2.6', `0.1 V: 63% at ${t1} τ`);
  let salt;
  const big = play(0.2, 1000, (sol, t) => {
    if (salt === undefined && t >= 10 * (1 - 1e-9)) {
      const k = sol.x.findIndex((x) => x >= 5 * debye);
      salt = (sol.c['Na+'][k] + sol.c['Cl-'][k]) / 200;
    }
  });
  const t2 = reach(big.pts, 1 - Math.exp(-1));
  assert.equal(t2.toFixed(0), '32', `0.2 V: 63% at ${t2} τ`);
  assert.equal(Math.cosh((F * 0.2) / (2 * RT)).toFixed(0), '25');
  // "at 0.2 V the salt five Debye lengths out is down to 43% of the bulk's at 10 τ"
  assert.equal(salt.toFixed(2), '0.43');
});

test('demos/lithium.html: Marcus–Hush–Chidsey plating against its closed form, and the numbers the page gives', async () => {
  const { compile, FARADAY, GAS_CONSTANT } = await import('../src2/index.js');
  const { mhcIntegral } = await import('../src2/kernels/marcus.js');
  const { kinetic, steady, sweep, etas, limit, ceiling, states, mhcI, c, DLi, marcusHush, electrode } = await pageTheory(text('lithium.html'), ['kinetic', 'steady', 'sweep', 'etas', 'limit', 'ceiling', 'states', 'mhcI', 'c', 'DLi', 'marcusHush', 'electrode']);
  const RT = GAS_CONSTANT * 298.15, VT = RT / FARADAY, kT = (lam) => (lam * FARADAY) / RT;
  // its own integral (Simpson) is the library's
  for (const [lam, a] of [[8.56, 0], [8.56, 9.7], [8.56, -9.7], [19.5, 30], [39, -20]]) assert.ok(Math.abs(mhcI(lam, a) / mhcIntegral(lam, a).I - 1) < 1e-12, `I(${lam}, ${a})`);
  // the simulated currents follow the full line: 3e-5 at the defaults, 3e-4 across the controls
  for (const [lam, r, tol] of [[0.22, 5e-6, 3e-5], [0.22, 1e-6, 5e-4], [0.22, 25e-6, 5e-4], [0.5, 5e-6, 5e-4], [0.5, 25e-6, 5e-4], [1, 1e-6, 5e-4], [1, 25e-6, 5e-4], [0.1, 25e-6, 5e-4]]) {
    const { I, states: at } = sweep(lam, r);
    I.forEach((i, k) => {
      const th = steady(etas[k], lam, r);
      assert.ok(Math.abs(i - th) < tol * Math.max(Math.abs(th), 1e-2), `λ ${lam} eV, r ${r} m, η ${etas[k]}: ${i} vs ${th}`);
    });
    // (the page draws each η's levels from the sweep's own state, each solved from the last, where 1.x
    // solved a new device cold: the steady state is the one, to 1e-9 of its current)
    for (const k of [0, 14, 22, 36]) {
      const cold = compile(electrode(etas[k], lam, r)).solve();
      assert.ok(cold.ok && Math.abs(cold.terminals.right.current / at[k].terminals.right.current - 1) < 1e-9, `λ ${lam} eV, r ${r} m, η ${etas[k]}: cold ${cold.terminals.right.current}, swept ${at[k].terminals.right.current}`);
    }
  }
  const mA = (j) => j / 10, r = 5e-6;
  // the two fits, Marcus–Hush (0.34 eV, 8.8) and MHC (0.22 eV, 8.6), within 8% over the measured ±0.25 V;
  // past it MHC levels off and Marcus–Hush turns down
  for (let eta = -0.25; eta <= 0.25001; eta += 0.01) {
    if (Math.abs(eta) < 1e-9) continue;
    assert.ok(Math.abs(marcusHush(eta) / kinetic(eta, 0.22, c) - 1) < 0.08, `η ${eta}: ${marcusHush(eta) / kinetic(eta, 0.22, c)}`);
  }
  assert.ok(marcusHush(-0.6) < marcusHush(-0.45) && kinetic(-0.6, 0.22, c) > kinetic(-0.45, 0.22, c));
  // the ceiling: roughly 300 mA/cm², a quarter more or less for ±0.02 eV in λ, nearer 350 with the exact integral's pair
  assert.ok(Math.abs(ceiling(0.24) / ceiling(0.22) - 1.25) < 0.03 && Math.abs(ceiling(0.22) / ceiling(0.2) - 1.25) < 0.03, `${ceiling(0.24) / ceiling(0.22)}`);
  assert.ok(Math.abs((1.034 * ceiling(0.2326)) / 10 / 350 - 1) < 0.02, `${(1.034 * ceiling(0.2326)) / 10}`);
  // by 0.25 V, Butler–Volmer six times the kinetic current
  assert.ok(Math.abs(kinetic(-0.25, 0.22, c, 'bv') / kinetic(-0.25, 0.22, c) / 6.3 - 1) < 0.02);
  // the kinetic ceiling, 295 mA/cm²; a third of a 5 µm sphere's limit; Butler–Volmer three times the current at −0.25 V; the plateau 225
  assert.equal(Math.round(mA(ceiling(0.22))), 295);
  assert.ok(Math.abs(ceiling(0.22) / limit(r) - 1 / 3) < 0.03, `${ceiling(0.22) / limit(r)}`);
  const bv = steady(-0.25, 0.22, r, 'bv') / steady(-0.25, 0.22, r);
  assert.ok(bv > 2.9 && bv < 3.1, `Butler–Volmer ×${bv}`);
  // past the data: Marcus–Hush–Chidsey levels off below its ceiling, Butler–Volmer runs on to the limit
  const plateau = steady(-0.6, 0.22, r);
  assert.ok(Math.round(mA(plateau)) === 225 && Math.abs(steady(-0.55, 0.22, r) / plateau - 1) < 0.01, `plateau ${plateau}`);
  assert.ok(steady(-0.6, 0.22, r, 'bv') / limit(r) > 0.98);
  // on 25 µm, transport caps the current below the ceiling; λ = 0.5 eV moves the plateau up
  assert.ok(limit(25e-6) < ceiling(0.22));
  assert.ok(steady(-0.6, 0.5, r) > 3 * plateau);
  // α = ½ at η = 0, and the local slope ½ − |η|F/4λ while |η| ≪ λ
  // (the forward rate's slope, d ln I/da at a = −η/kT, by the page's own integral)
  const slope = (eta, lam) => (Math.log(mhcI(kT(lam), -eta / VT + 1e-3)) - Math.log(mhcI(kT(lam), -eta / VT - 1e-3))) / 2e-3;
  assert.ok(Math.abs(slope(0, 0.22) - 0.5) < 1e-6, `${slope(0, 0.22)}`);
  assert.ok(Math.abs(kinetic(-1e-3, 0.22, c) / ((86 * 1e-3) / VT) - 1) < 1e-3, 'the exchange current, from the slope at η = 0');
  // (falling 30% slower than Marcus's ½ − F|η|/2λ at first)
  const fall = (slope(0.001, 0.22) - slope(-0.001, 0.22)) / 0.002 / (1 / (2 * 0.22)); // dα/dη in units of F/2λ
  assert.ok(Math.abs(fall - 0.7) < 0.01, `${fall}`);
  // Gerischer's overlaps are the forward and backward rates: their areas, against the integral
  for (const [eta, lam, cs] of [[-0.25, 0.22, 800], [0.1, 0.22, 1200], [-0.5, 0.6, 500]]) {
    const s = states(eta, lam, cs), dE = s.E[1] - s.E[0], area = (v) => v.reduce((t, x) => t + x, 0) * dE;
    const a0 = -eta / VT + Math.log(cs / c);
    const fwd = (cs / c) * mhcI(kT(lam), a0), back = mhcI(kT(lam), -a0);
    assert.ok(Math.abs(area(s.plating) / area(s.stripping) / (fwd / back) - 1) < 1e-3, `η ${eta}: ${area(s.plating) / area(s.stripping)} vs ${fwd / back}`);
    assert.ok(Math.abs((area(s.plating) * Math.sqrt(4 * Math.PI * kT(lam))) / fwd - 1) < 1e-3, `the area is the rate: ${(area(s.plating) * Math.sqrt(4 * Math.PI * kT(lam))) / fwd}`);
  }
  // Zeng et al.'s closed form at λ = 0.22 eV: 4% low at η = 0, 4.5% high at 0.25 V; the exact integral
  // puts the same curve at λ = 0.23 (to 0.24) eV with an exchange current 3% higher (within 5%)
  const erfc = (x) => {
    const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
    const v = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return x >= 0 ? v : 2 - v;
  };
  const zeng = (l, a) => (Math.sqrt(Math.PI * l) / (1 + Math.exp(-a))) * erfc((l - Math.sqrt(1 + Math.sqrt(l) + a * a)) / (2 * Math.sqrt(l)));
  const L = kT(0.22), I = (l, a) => mhcIntegral(l, a).I;
  assert.ok(Math.abs(zeng(L, 0) / I(L, 0) - 1 + 0.04) < 0.005 && Math.abs(zeng(L, 0.25 / VT) / I(L, 0.25 / VT) - 1.045) < 0.005);
  const ev = Array.from({ length: 50 }, (_, k) => -0.25 + 0.01 * k + (k >= 25 ? 0.01 : 0));
  const net = (f, l, e) => (f(l, e / VT) - f(l, -e / VT)) / f(l, 0);
  let best = null;
  for (let lam = 0.2; lam <= 0.26; lam += 0.0005) {
    const d = ev.map((e) => Math.log(net(I, kT(lam), e) / net(zeng, L, e))), m = d.reduce((s, x) => s + x, 0) / d.length;
    const rms = Math.sqrt(d.reduce((s, x) => s + (x - m) * (x - m), 0) / d.length);
    if (!best || rms < best.rms) best = { lam, rms, i0: Math.exp(-m) };
  }
  assert.ok(Math.abs(best.lam - 0.233) < 0.001 && Math.abs(best.i0 - 1.034) < 0.005 && best.rms < 0.012, JSON.stringify(best));
  // weighed on the currents themselves instead: 0.226 eV and 6% higher, its ceiling 335 mA/cm² (the page: 0.226 to 0.233, 3 to 6%, 335 to 350)
  let abs = null;
  for (let lam = 0.2; lam <= 0.26; lam += 0.0005) {
    const e = ev.map((x) => net(I, kT(lam), x)), z = ev.map((x) => net(zeng, L, x));
    const sc = z.reduce((t, v, k) => t + v * e[k], 0) / e.reduce((t, v) => t + v * v, 0), res = e.reduce((t, v, k) => t + (sc * v - z[k]) * (sc * v - z[k]), 0);
    if (!abs || res < abs.res) abs = { lam, res, i0: sc };
  }
  assert.ok(Math.abs(abs.lam - 0.2265) < 0.001 && Math.abs(abs.i0 - 1.056) < 0.006, JSON.stringify(abs));
  assert.ok(Math.abs((abs.i0 * ceiling(abs.lam)) / 10 - 335) < 3 && Math.abs((best.i0 * ceiling(best.lam)) / 10 - 350) < 4, `${(abs.i0 * ceiling(abs.lam)) / 10}`);
  // the ideal conductivity, Nernst–Einstein's: 2.4 S/m
  const kappa = (FARADAY * FARADAY * c * (DLi + (DLi * 0.62) / 0.38)) / RT;
  assert.ok(Math.abs(kappa - 2.4) < 0.05, `${kappa}`);
});

test('demos/insertion.html: the cycle against the regular solution, its diffusivity and the lithium counted, as the page says', async () => {
  const { compile, FARADAY } = await import('../src2/index.js');
  const { polarization } = await import('../src2/kit.js');
  const { cycler, host, E, volts, liLevel, Q, cMax, RT, L } = await pageTheory(text('insertion.html'), ['cycler', 'host', 'E', 'volts', 'liLevel', 'Q', 'cMax', 'RT', 'L']);
  const turns = (C, OmRT, n) => {
    const run = cycler(OmRT * RT, C), at = [];
    while (run.halves < n) {
      const s = run.slice(Infinity, Infinity);
      assert.ok(s.ok, `${C} C, Ω/RT ${OmRT}: ${s.reason}`);
      if (run.halves > at.length) at.push(run.q / Q);
    }
    return { run, at };
  };
  // The lithium counted from the current is the lithium in the host, and at rest the voltage is the
  // regular solution's at that filling, as is V_e⁻ − V_Li⁺ at every depth (the levels' separation)
  const { run } = turns(2, 1.2, 3), s = run.state;
  let stored = 0;
  for (let k = 1; k < s.x.length; k++) stored += ((s.c.Li[k] + s.c.Li[k - 1]) / 2) * (s.x[k] - s.x[k - 1]);
  assert.ok(Math.abs(stored / (cMax * L) - run.q / Q) < 1e-6, `${stored / (cMax * L)} stored, ${run.q / Q} counted`);
  const rest = run.dev.solve({ from: s, I: { right: 0 } }), ocv = E(run.q / Q, 1.2 * RT);
  assert.ok(rest.ok && Math.abs(volts(rest) - ocv) < 1e-6, `${volts(rest)} V at rest, the OCV ${ocv}`);
  const sep = liLevel(rest).map((v, k) => rest.V['e-'][k] - v);
  assert.ok(sep.every((v) => Math.abs(v - ocv) < 1e-6), `V_e⁻ − V_Li⁺ from ${Math.min(...sep)} to ${Math.max(...sep)} V`);
  // "Slowly, ... the host fills and empties almost completely": at 0.1 C, past 94% and back below 6%
  const slow = turns(0.1, 1.2, 2).at;
  assert.ok(slow[0] > 0.94 && slow[1] < 0.06, `${slow}`);
  // "Faster, ... a cutoff arrives early": at 10 C the first fill turns below 10%
  const fast = turns(10, 1.2, 1).at;
  assert.ok(fast[0] < 0.1, `${fast}`);
  // "from empty, at high rates, each cycle stores a little more than it gives back, and the mean filling
  // ratchets up over many cycles toward half full, where the loop settles": at 2 C each turn above the
  // last of its kind; at 0.5 C, the page's default (diffusion's time L²/D is 1.1 hours), settled about 0.5 by
  // the third cycle
  const up = turns(2, 1.2, 8).at;
  for (let k = 2; k < up.length; k++) assert.ok(up[k] > up[k - 2] && up[k] < 0.5, `${up}`);
  assert.equal(text('insertion.html').match(/id="rate"[^>]*value="([^"]*)"/)[1], String(Math.log10(0.5).toFixed(1)), 'the default rate is 0.5 C');
  const half = turns(0.5, 1.2, 8).at;
  assert.ok(Math.abs((half[6] + half[7]) / 2 - 0.5) < 0.005 && Math.abs(half[7] - half[5]) < 0.005, `${half}`);
  // "its chemical diffusivity is D(1 − 2x(1 − x)Ω/RT) ... the same filling as emptying": the host's
  // impedance at rest at x, at 0.01 Hz × D_chem/D (a diffusion length √(D_chem/ω) of L/16), against the finite-length
  // Warburg of that diffusivity, Z_W = (−dE/dx)/(F c_max √(iω D_chem))·coth(ℓ√(iω/D_chem)), blocked at the
  // back, to 0.5% at x and 1 − x alike. In parallel with it is the port's window, the surface's first
  // ℓ₀ = 4.9 nm held at the electrolyte's level by the fast reaction, a chemical capacitance
  // F²c_max ℓ₀ (dθ/dζ)/RT (5.5% of Re Z at Ω = 0; 0.25% of the capacity, nothing to the cycle), and the
  // diffusion runs over ℓ = L − ℓ₀.
  const D = 1e-15;
  const coth = (s) => { // coth(s(1 + i)), as [re, im]
    const den = Math.cosh(2 * s) - Math.cos(2 * s);
    return [Math.sinh(2 * s) / den, -Math.sin(2 * s) / den];
  };
  for (const OmRT of [0, 1.2, 1.9]) {
    for (const x of [0.2, 0.5, 0.8]) {
      const def = host(OmRT * RT);
      def.regions[0].c0 = { Li: x * cMax };
      def.contacts.right.V = E(x, OmRT * RT);
      const g = -2 * OmRT, Dchem = D * (1 + g * x * (1 - x)), w = 2 * Math.PI * 0.01 * (Dchem / D);
      const dev = compile(def), r = dev.solve(), z = dev.impedance({ from: r, terminal: 'right', omega: [w] });
      assert.ok(r.ok && z.ok);
      const slope = (RT / FARADAY) * (1 / (x * (1 - x)) + g);
      const l0 = r.ports.electrolyte.x.at(-1), [cr, ci] = coth(Math.sqrt(w / Dchem) * (L - l0) / Math.SQRT2);
      const a = slope / (FARADAY * cMax * Math.sqrt(2 * w * Dchem)), zr = a * (cr + ci), zi = a * (ci - cr); // 1/√(iωD) = (1 − i)/√(2ωD)
      const B = (w * FARADAY * FARADAY * cMax * l0 * x * (1 - x)) / ((1 + g * x * (1 - x)) * RT);
      const m = zr * zr + zi * zi, yr = zr / m, yi = -zi / m + B, n = yr * yr + yi * yi;
      const [re, im] = [z.Z.re[0], z.Z.im[0]];
      assert.ok(Math.abs(re / (yr / n) - 1) < 5e-3 && Math.abs(im / (-yi / n) - 1) < 5e-3, `Ω/RT ${OmRT}, x ${x}: Z ${re} ${im}i against ${yr / n} ${-yi / n}i`);
    }
  }
  // "through a reaction at the surface fast enough not to matter here": at the cutoffs' 1% and 99% and
  // the strongest Ω, 10 C (10.7 A/m²) moves the port's level by less than 0.2 mV
  for (const x of [0.01, 0.99]) {
    const def = host(1.9 * RT);
    def.regions[0].c0 = { Li: x * cMax };
    def.contacts.right.V = E(x, 1.9 * RT);
    const r = compile(def).solve(), p = polarization(r, { port: 'electrolyte', x: 0 }, [-2e-4, 2e-4]);
    assert.ok(Math.min(...p.current.map(Math.abs)) > (10 * Q) / 3600, `x ${x}: ${p.current} A/m² at ±0.2 mV`);
  }
});

// The silicon pages. Their numbers moved from 1.x's by silicon's band data alone (docs/migration.md,
// change 5): with 1.x's N_c, N_v and E_g put back, every number pn.html and solar.html draw is 1.x's
// to 1e-6 (the 2.0 port's states, 5 Dec 2026). n_i is now Green's 1.07e10 cm⁻³, where 1.x's was 6.7e9.
const siliconNi = (Si) => {
  const { 'e-': el, 'h+': ho } = Si.materials.Si.species;
  return Math.sqrt(el.cRef * ho.cRef * Math.exp(-(ho.mu0 + el.mu0) / (8.314462618 * 300))) * 6.02214076e23 * 1e-6; // cm⁻³
};

test("demos/pn.html: the I–V curve is Shockley's to a few percent, short diode to long, and the carriers' drift is what the page says", async () => {
  const { ivCurve, diode, compile, Si, el, NA, W, FARADAY } = await pageTheory(text('pn.html'), ['ivCurve', 'diode', 'compile', 'Si', 'el', 'NA', 'W', 'FARADAY']);
  assert.equal(siliconNi(Si).toPrecision(3), '1.07e+10');
  // The lifetime slider's ends: "L far exceeds the 1.5 µm layers" (a short diode) and "L shrinks below
  // the layer thickness" (a long one); "It holds to a few percent until the current is large, where
  // series resistance and rising injection bend the curve below it."
  for (const tau of [-6.2, -10.2]) {
    const kf = 1 / (10 ** tau * NA), Ln = Math.sqrt(el.D / (kf * NA));
    assert.ok(tau > -8 ? Ln > 20 * W : Ln < W, `τ 10^${tau} s: Lₙ ${Ln} m`);
    const iv = ivCurve(kf);
    iv.V.forEach((V, k) => V <= 0.501 && assert.ok(Math.abs(iv.J[k] / iv.theory[k] - 1) < 0.05, `τ 10^${tau} s, ${V.toFixed(2)} V: ${iv.J[k]} against Shockley's ${iv.theory[k]} A/cm²`));
    assert.ok(iv.J.at(-1) < 0.85 * iv.theory.at(-1), `τ 10^${tau} s at 0.7 V: ${iv.J.at(-1)} against ${iv.theory.at(-1)}`);
  }
  // "J/qN in the p layer, against √(3kT/m) = 1.2×10⁵ m/s, is 3×10⁻⁹ of it at the default bias and still
  // only 1% at 0.7 V"
  const vth = Math.sqrt((3 * 1.380649e-23 * 300) / 9.1093837015e-31), dev = compile(diode(1 / (10 ** -6.2 * NA)));
  assert.equal(vth.toPrecision(2), '1.2e+5');
  const at = (V) => Math.abs(dev.solve({ V: { right: V } }).terminals.right.current) / (FARADAY * NA) / vth;
  assert.equal(at(0.3).toPrecision(1), '3e-9');
  assert.equal(at(0.7).toFixed(2), '0.01');
});

test('demos/starter.html: its checks hold, as the page says, and its slider ends solve', async () => {
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(text('starter.html').split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('const slider')).replaceAll("'../src2/", `'${pathToFileURL(join(root, 'src2')).href}/`);
  assert.ok(head.length > 400 && !/document\./.test(head), 'the page-free part of its script');
  const { def, live, compile } = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nimport { compile } from '${pathToFileURL(join(root, 'src2')).href}/index.js';\nexport { def, live, compile };`).toString('base64')}`);
  // "At 0 V the potential step across the junction, r.phi[0] - r.phi.at(-1), is 0.770 V. That is the
  // textbook (kT/q)·ln(N_A N_D/n_i²), with n_i = 1.07×10¹⁰ cm⁻³ from the same band data"
  const rest = compile(def).solve(), step = rest.phi[0] - rest.phi.at(-1), ni = siliconNi(def.library[0]);
  const textbook = ((8.314462618 * 300) / 96485.33212) * Math.log((1e17 * 1e16) / ni ** 2);
  assert.equal(step.toFixed(3), '0.770');
  assert.equal(textbook.toFixed(3), '0.770');
  assert.equal(ni.toPrecision(3), '1.07e+10');
  // The recipe's own path, live() at the slider's ends: "forward current, p to n, is positive"
  const dev = live(def);
  await dev.ready;
  for (const [V, sign] of [[0.7, 1], [-0.5, -1]]) {
    const { result, info } = await dev.set({ V: { right: V } });
    assert.ok(!info.failed, `${V} V: ${info.reason}`);
    assert.equal(Math.sign(result.terminals.right.current), sign, `${V} V`);
  }
  dev.close();
});

test('demos/solar.html: the cell against collection theory, V_T ln(J_sc/J₀ + 1) and the spectral response at the sliders\' corners, as the page says', async () => {
  const { curve, operating, spectral, NA, PHI1, FARADAY } = await pageTheory(text('solar.html'), ['curve', 'operating', 'spectral', 'NA', 'PHI1', 'FARADAY']);
  // "1× light is 1.8 × 10¹⁷ photons per cm² per second, 29 mA/cm² if every one were collected"
  assert.equal(((PHI1 * 6.02214076e23) / 1e4).toPrecision(2), '1.8e+17');
  assert.equal(((FARADAY * PHI1) / 10).toFixed(0), '29');
  // The readout's checks, at the lifetime's ends and the page's own values, and at the wavelength's and
  // light's ends (measured 5 Dec 2026: J_sc within 1.9e-3 of collection theory, V_oc within 0.3 mV, the
  // EQE within 0.0012)
  for (const tau of [-8.2, -6.2, -4.2]) {
    const kf = 1 / (10 ** tau * NA), dark = curve(400, 0, kf).J;
    const corners = tau === -6.2 ? [[600, 1], [400, 1], [1100, 1], [600, 0.1], [600, 3]] : [[600, 1]];
    for (const [nm, light] of corners) {
      const op = operating(nm, light, kf, dark), at = `τ 10^${tau} s, ${nm} nm, ${light}×`;
      assert.ok(Math.abs(op.Jsc / op.theory - 1) < 3e-3, `${at}: J_sc ${op.Jsc} against collection theory's ${op.theory}`);
      assert.ok(Math.abs(op.Voc - op.ideal) < 5e-4, `${at}: V_oc ${op.Voc} against V_T ln(J_sc/J₀ + 1) = ${op.ideal}`);
    }
    if (tau === -6.2) {
      const sp = spectral(1, kf);
      sp.nm.forEach((nm, j) => assert.ok(Math.abs(sp.sim[j] - sp.theory[sp.fine.indexOf(nm)]) < 2e-3, `EQE at ${nm} nm: ${sp.sim[j]} against ${sp.theory[sp.fine.indexOf(nm)]}`));
    }
  }
});

test("demos/solar.html: check() at open circuit books every pair and the light's power, and warns of the emitter's statistics, as the page says", async () => {
  const { curve, operating, NA } = await pageTheory(text('solar.html'), ['curve', 'operating', 'NA']);
  const { check } = await import('../src2/kit.js');
  const kf = 1 / (10 ** -6.2 * NA), op = operating(600, 1, kf, curve(400, 0, kf).J), report = check(op.oc);
  const item = (name) => report.items.find((i) => i.name === name);
  assert.equal(item('balance').ok, true, item('balance').summary);
  assert.equal(item('power').ok, true, item('power').summary);
  // "the emitter's electrons, at 10¹⁹ cm⁻³, are a third of the way to the conduction band's effective
  // density of states ... (there they overstate the density by 12% against Fermi–Dirac's)"
  assert.equal(item('warnings').ok, null);
  assert.match(report.text, /region 'n⁺': e- reaches 0\.3\d\d of its cRef .* 1\.12 times Fermi–Dirac's/);
});

// "Where the light's power goes ... each photon absorbed carries ħω, 59.8 mW/cm² at the page's start
// (600 nm, 0.5 V), in three shares. ħω − E_g, 27.3 ... E_g − Δμ, 17.8 ... What the pairs keep, Δμ ...
// 14.7 mW/cm², is delivered (I·V, 10.2) or lost: electrons and holes running down their quasi-Fermi
// levels (1.6 each) ... recombination, 1.2 in the base and 0.09 in the emitter." Each number the page
// draws from dissipation(r), and each on a second route: the photons' ħω·Φ(1 − e^{−αW}) and
// (ħω − E_g)·Φ(1 − e^{−αW}) from the definition, I·V from the terminal, the pairs' free energy as ∫G(x)(μ̄_e + μ̄_h)dx and the
// base's recombination as ∫k_f(np − n_i²)(μ̄_e + μ̄_h)dx over the result's own levels and densities.
test("demos/solar.html: where the light's power goes, as the page says, each part on a second route", async () => {
  const { cell, budget, NA, PHI1, alphaAt, FARADAY, AVOGADRO } = await pageTheory(text('solar.html'), ['cell', 'budget', 'NA', 'PHI1', 'alphaAt', 'FARADAY', 'AVOGADRO']);
  const { compile } = await import('../src2/index.js');
  const kf = 1 / (10 ** -6.2 * NA), r = compile(cell(0.5, 600, 1, kf)).solve(), b = budget(r, 600, 1), mW = (p, d = 1) => (p / 10).toFixed(d);
  assert.deepEqual([mW(b.absorbed), mW(b.thermalised), mW(b.entropy), mW(b.pairs), mW(b.delivered), mW(b.electrons), mW(b.holes), mW(b.base), mW(b.emitter, 2)],
    ['59.8', '27.3', '17.8', '14.7', '10.2', '1.6', '1.6', '1.2', '0.09']);
  // the page's prose quotes them so
  const page = text('solar.html').replace(/\s+/g, ' ');
  for (const quote of [`ħω, ${mW(b.absorbed)} mW/cm²`, `ħω − E<sub>g</sub>, ${mW(b.thermalised)},`, `E<sub>g</sub> − Δμ, ${mW(b.entropy)},`, `made, ${mW(b.pairs)} mW/cm²`, `(I·V, ${mW(b.delivered)})`,
    `quasi-Fermi levels (${mW(b.electrons)} each)`, `${mW(b.base)} in the base and ${mW(b.emitter, 2)} in the emitter`]) assert.ok(page.includes(quote), `the page says "${quote}"`);
  // the parts add up: the pairs' free energy = delivered + every loss
  assert.ok(Math.abs(b.pairs - b.delivered - b.electrons - b.holes - b.base - b.emitter) < 1e-9 * b.pairs, 'the bars add up');
  // second routes
  const W = 60.5e-6, alpha = alphaAt(600), hw = ((6.62607015e-34 * 2.99792458e8) / 600e-9) * AVOGADRO;
  assert.ok(Math.abs(b.absorbed / (PHI1 * (1 - Math.exp(-alpha * W)) * hw) - 1) < 1e-12, 'the photons absorbed');
  // E_g = 1.1242 eV, silicon's at 300 K in the data (Green's): ħω − E_g per photon absorbed, and the
  // three shares add up to ħω
  assert.ok(Math.abs(b.thermalised / (PHI1 * (1 - Math.exp(-alpha * W)) * (hw - 1.1242 * FARADAY)) - 1) < 1e-9, 'ħω − E_g');
  assert.ok(Math.abs(b.thermalised + b.entropy + b.pairs - b.absorbed) < 1e-12 * b.absorbed, 'the three shares');
  assert.ok(Math.abs(b.delivered / (-r.terminals.right.current * 0.5) - 1) < 1e-12, 'I·V');
  // each carrier's loss, Σ flux·Δμ̄ over the segments from the result's own fluxes and levels
  // (r.flux, per segment toward +x): 6e-16 apart, 6 Dec
  for (const [sp, loss] of [['e-', b.electrons], ['h+', b.holes]]) {
    const own = r.x.slice(1).reduce((a, x, k) => (x > r.x[k] ? a + r.flux[sp][k] * (r.mu[sp][k] - r.mu[sp][k + 1]) : a), 0);
    assert.ok(Math.abs(loss / own - 1) < 1e-9, `${sp}: Σ flux·Δμ̄ ${own} against ${loss}`);
  }
  const trap = (f) => r.x.slice(1).reduce((a, x, k) => a + ((f(k) + f(k + 1)) / 2) * (x - r.x[k]), 0);
  const split = (k) => r.mu['e-'][k] + r.mu['h+'][k];
  // (G integrated exactly on each segment, Δμ linear between its nodes: a trapezoid on G·Δμ was
  // 2.9e-3 off on the 1 µm cells, e^{−αx} curving over 0.4 of its length)
  const light = r.x.slice(1).reduce((a, x, k) => {
    const h = x - r.x[k], Ea = Math.exp(-alpha * r.x[k]), Eb = Math.exp(-alpha * x);
    return h > 0 ? a + PHI1 * (split(k) * (Ea - Eb) + ((split(k + 1) - split(k)) / h) * ((Ea - Eb) / alpha - h * Eb)) : a;
  }, 0);
  assert.ok(Math.abs(b.pairs / light - 1) < 1e-5, `∫G·Δμ: ${light} against ${b.pairs}`); // (9e-7, 6 Dec)
  const ni2 = r.c['e-'][r.x.length - 1] * r.c['h+'][r.x.length - 1]; // (at the back contact, held in equilibrium: n·p = n_i²)
  const rec = trap((k) => (r.region[k] === 1 ? kf * (r.c['e-'][k] * r.c['h+'][k] - ni2) * split(k) : 0));
  // (a trapezoid's weights are the boxes' volumes, so this one agrees to rounding: 4e-16, 6 Dec; it
  // reads the result's densities and levels, not the channels' rates)
  assert.ok(Math.abs(b.base / rec - 1) < 1e-9, `∫k_f(np − n_i²)Δμ in the base: ${rec} against ${b.base}`);
  // and at each slider's ends (past V_oc at 0.65 V the terminal brings power in): the bars add up, no
  // loss is negative, and the pairs keep less than the photons carried
  for (const [V, nm, light, tau] of [[0, 600, 1, -6.2], [0.65, 600, 1, -6.2], [0.5, 400, 1, -6.2], [0.5, 1100, 1, -6.2], [0.5, 600, 0.1, -6.2], [0.5, 600, 3, -6.2], [0.5, 600, 1, -8.2], [0.5, 600, 1, -4.2]]) {
    const at = `${V} V, ${nm} nm, ${light}×, τ 10^${tau} s`, q = budget(compile(cell(V, nm, light, 1 / (10 ** tau * NA))).solve(), nm, light);
    const losses = [q.electrons, q.holes, q.base, q.emitter];
    assert.ok(losses.every((x) => x >= 0), `${at}: a loss < 0: ${losses}`);
    assert.ok(Math.abs(q.pairs - q.delivered - losses.reduce((a, x) => a + x, 0)) < 1e-9 * (q.pairs + Math.abs(q.delivered)), `${at}: the bars add up`);
    assert.ok(q.absorbed > q.pairs && q.pairs > 0 && q.thermalised > 0 && q.entropy > 0, `${at}: absorbed ${q.absorbed}: ħω − E_g ${q.thermalised}, E_g − Δμ ${q.entropy}, kept ${q.pairs}`);
  }
});

// "the same cell on a grid twice as fine, whose currents and charges must agree to 1%": at open
// circuit the finer grid's state is solved from the coarse one carried there, held at I = 0 as the
// coarse one is. (Until 5 Dec 2026 carry() lost the current drive and held the carried V, so the left
// current came out ~8e-3 A/m² where it is 0, read as a change of 1: a false FAIL, the solar port's report.)
test('demos/solar.html: check() at open circuit passes its grid item', async () => {
  const { curve, operating, NA } = await pageTheory(text('solar.html'), ['curve', 'operating', 'NA']);
  const { check } = await import('../src2/kit.js');
  const kf = 1 / (10 ** -6.2 * NA), report = check(operating(600, 1, kf, curve(400, 0, kf).J).oc);
  const grid = report.items.find((i) => i.name === 'grid');
  assert.equal(grid.ok, true, grid.summary);
});

test('demos/solar-starter.html: its checks hold, as the page says', async () => {
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(text('solar-starter.html').split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('// The page:')).replaceAll("'../src2/", `'${pathToFileURL(join(root, 'src2')).href}/`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  const { cell, curve, voltageAt, darkCell, dark, volts } = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { cell, curve, voltageAt, darkCell, dark, volts };`).toString('base64')}`);
  // "At G = 50 ... J_sc = 18.47 mA/cm² and V_oc = 0.5368 V ... superposition ... 0.5371 V, 0.3 mV away"
  const lit = cell(50), light = curve(lit), Jsc = light[0], Voc = voltageAt(lit, 0), superposed = voltageAt(darkCell, Jsc * 10);
  assert.equal(Jsc.toFixed(2), '18.47');
  assert.equal(Voc.toFixed(4), '0.5368');
  assert.equal(superposed.toFixed(4), '0.5371');
  // "the curves part by a few tenths of a percent near the maximum-power point" (0.46 V here: 3.3e-3)
  const P = volts.map((V, k) => V * light[k]), k = P.indexOf(Math.max(...P));
  assert.ok(Math.abs((dark[k] + Jsc) / light[k] - 1) < 5e-3, `at ${volts[k]} V: ${(dark[k] + Jsc) / light[k] - 1}`);
  // "J_sc is 38% of the F·G·(101 µm) the light makes"
  assert.equal(Math.round(((Jsc * 10) / (96485.33212 * 50 * 101e-6)) * 100), 38);
  // the slider's ends solve, the readout's numbers each a number
  for (const G of [5, 100]) {
    const c = cell(G), J = curve(c);
    assert.ok(J.every(Number.isFinite) && J[0] > 0 && Number.isFinite(voltageAt(c, 0)), `G ${G}`);
  }
});

test("demos/hbt.html: the base transit time is Kroemer's, as the page says", async () => {
  const { sweep, solved, transit, Dn, NA, tauN, hbt, grades, layers, gradings } = await pageTheory(text('hbt.html'), ['sweep', 'solved', 'transit', 'Dn', 'NA', 'tauN', 'hbt', 'grades', 'layers', 'gradings']);
  for (const VBE of [0.95, 1.1, 1.25]) {
    const pts = sweep(VBE).points;
    // (the sweep's warm chain of edits lands on the cold solves' steady states)
    for (const k of [0, 12]) assert.ok(Math.abs(pts[k].tau / transit(solved(gradings[k], VBE)).tau - 1) < 1e-10, `V_BE ${VBE}, grading ${gradings[k]}: warm against cold`);
    for (const p of pts) {
      // "within 0.4% across the whole range, slowed down as well as sped up, at every V_BE"
      assert.ok(Math.abs(p.tau / p.theory - 1) < 0.004, `V_BE ${VBE}, grading ${p.g}: τ ${p.tau} vs Kroemer ${p.theory}`);
      // "the base current is mostly the electrons recombining on the way across, Q/τ_n: from half
      // of it … to 90%" (in the neutral base R = n/τ_n, so its share of J_B is β τ_B/τ_n)
      const share = (p.beta * p.tau) / tauN;
      assert.ok(share > 0.48 && share < 0.93, `V_BE ${VBE}, grading ${p.g}: recombination's share ${share}`);
    }
    assert.ok(pts.every((p, k) => k === 0 || (p.tau < pts[k - 1].tau && p.beta > pts[k - 1].beta)), 'τ falls and β rises with the grading');
    // "the width … comes out 3 nm wider than the neutral base"
    const flat = transit(solved(0, VBE)), W = Math.sqrt(2 * Dn * flat.tau);
    assert.ok(W - flat.width > 2e-9 && W - flat.width < 4e-9, `V_BE ${VBE}: fitted ${W}, neutral ${flat.width}`);
  }
  // "a slope of up to 1.2 meV/nm", and "about a Debye length (4 nm here)"
  const sol = solved(0.12, 1.1), t = transit(sol);
  const Ec = (x) => -sol.Vstd['e-'][sol.x.findIndex((v) => v >= x)];
  const slope = ((Ec(t.from + 10e-9) - Ec(t.to - 10e-9)) / (t.to - t.from - 20e-9)) * 1e-9;
  assert.ok(Math.abs(slope - 1.2e-3) < 0.1e-3, `E_c's slope ${slope} eV/nm`);
  const LD = Math.sqrt((13.1 * 8.854e-12 * 0.025852) / (1.602e-19 * NA * 6.022e23));
  assert.ok(Math.abs(LD - 4.2e-9) < 0.3e-9, `Debye length ${LD}`);
  // The grading slider is an edit of the alloy layers' grades: the edited device, from the state
  // carried to it, is the one the definition at that grading compiles to (the same transit time).
  const { compile } = await import(pathToFileURL(join(root, 'src2/index.js')).href);
  const dev = compile(hbt(0.08, 1.1)), edited = dev.edit(Object.fromEntries(Object.entries(grades(-0.12)).map(([name, g]) => [`regions/${name}/grade`, g])));
  const warm = edited.solve({ from: edited.carry(dev.solve()) });
  assert.ok(warm.ok, warm.reason);
  assert.ok(Math.abs(transit(warm).tau / transit(solved(-0.12, 1.1)).tau - 1) < 1e-6, 'an edited grading is the same device as one defined at it');
  assert.deepEqual(layers.map((l) => l[0]), compile(hbt(0, 1)).definition.regions.map((r) => r.name));
  // "The emitter's electrons are not (… 0.66 of Al0.3GaAs's effective density of states, and the
  // subcollector's 0.64 of GaAs's), and the simulation says so: there Boltzmann's density is 1.2 times
  // Fermi–Dirac's. The base … is within them."
  const said = solved(0.08, 1.1).warnings.filter((w) => w.code === 'statistics.degenerate');
  assert.deepEqual(said.map((w) => /region '([^']+)'/.exec(w.message)[1]), ['emitter', 'emitter grade', 'subcollector']);
  assert.deepEqual(said.filter((w) => /'(emitter|subcollector)':/.test(w.message)).map((w) => [/reaches ([\d.]+)/.exec(w.message)[1], /is ([\d.]+) times/.exec(w.message)[1]]), [['0.662', '1.21'], ['0.638', '1.20']]);
});

test('demos/mos.html: the C–V curves against the ideal ones, where the inversion layer stops keeping up, and the anchoring of φ, as the page says', async () => {
  const { mos, sweep, corner, at, VS, Cox, units, FARADAY } = await pageTheory(text('mos.html'), ['mos', 'sweep', 'corner', 'at', 'VS', 'Cox', 'units', 'FARADAY']);
  const { compile } = await import(pathToFileURL(join(root, 'src2/index.js')).href);
  const { semiconductor } = await import(pathToFileURL(join(root, 'src2/kit.js')).href);
  const NA = units.perCm3(1e17), table = sweep(NA, 1e-6);
  // "V_FB = −0.88 V at 10¹⁷ cm⁻³" (Green's silicon: 1.x's band data gave −0.90 V)
  assert.equal(table.theory.VFB.toFixed(2), '-0.88');
  // "Slow enough, it follows the ideal low-frequency C–V curve … to 6 × 10⁻⁴ of C_ox at the slowest"
  const slowest = Math.max(...VS.map((V, j) => Math.abs(table.C[j][0] - at(table.theory.V, table.theory.low, V))));
  assert.ok(slowest < 6e-4, `the slowest, against the ideal low-frequency curve: ${slowest}`);
  // "which raises the capacitance a few percent above that [high-frequency] ideal", in inversion
  for (const V of [0.5, 1, 2]) {
    const j = VS.findIndex((v) => Math.abs(v - V) < 1e-9), above = table.C[j].at(-1) / at(table.theory.V, table.theory.high, V) - 1;
    assert.ok(above > 0.01 && above < 0.06, `${V} V, 1 MHz: ${above} above the frozen ideal`);
  }
  // "(at τ = 1 µs, ~0.02 Hz just past threshold against ~0.016 Hz at 1 V …)"
  const past = corner(table, table.theory.Vth + 0.1), strong = corner(table, 1);
  assert.equal(past.toPrecision(1), '0.02');
  assert.ok(strong > 0.014 && strong < 0.018 && past > strong, `just past threshold ${past} Hz, at 1 V ${strong} Hz`);
  // "Shorter lifetimes move it up, about tenfold per decade of τ; with no generation at all (the
  // slider's top end) … it falls to a few millihertz"
  const fast = corner(sweep(NA, 1e-8), 1), mid = corner(sweep(NA, 1e-7), 1), none = corner(sweep(NA, 0), 1);
  assert.ok(fast / mid > 8 && fast / mid < 12 && mid / strong > 4, `τ 10 ns: ${fast} Hz, 100 ns: ${mid} Hz, 1 µs: ${strong} Hz`);
  assert.ok(none > 1e-3 && none < 1e-2, `no generation: ${none} Hz`);
  // "Any choice gives the same physics, once the gate's zeroCharge … changes to match: the
  // capacitance comes out the same to every digit" (the library's anchoring: φ on the band edge, no
  // step into the oxide, and a zeroCharge of 0.1 V)
  const a = mos(NA, 1e-6), b = { ...mos(NA, 1e-6), library: [semiconductor('Si'), a.library[1]], interfaces: { 'p-Si|SiO2': { dipole: 0 }, 'SiO2|Al': { capacitance: { C: 100, zeroCharge: 0.1 } } } };
  const da = compile(a), db = compile(b);
  let ra = da.solve(), rb = db.solve();
  for (const V of [-2, 0, 1, 2]) {
    ra = da.solve({ from: ra, V: { right: V } });
    rb = db.solve({ from: rb, V: { right: V } });
    const za = da.impedance({ from: ra, f: [1e-3, 1, 1e3] }).Z.im, zb = db.impedance({ from: rb, f: [1e-3, 1, 1e3] }).Z.im;
    za.forEach((z, k) => assert.ok(Math.abs(z / zb[k] - 1) < 1e-12, `${V} V: Z″ ${z} against ${zb[k]}`));
  }
  // "In inversion at low frequency the electrons take it all within a few nanometres of the surface;
  // at high frequency the holes take it at the depletion edge, ~100 nm down"
  const d = compile(mos(NA, 1e-6)), r = d.solve({ V: { right: 1 } }), top = r.x.findLastIndex((_, g) => r.region[g] === 0);
  for (const f of [1e-5, 1e6]) {
    const p = d.impedance({ from: r, f: [f], profiles: true }).points[0].profile, rows = [];
    let qe = 0, qh = 0;
    for (let g = top; g > 0; g--) {
      const dx = r.x[g] - r.x[g - 1], avg = (q) => (q.re[g] + q.re[g - 1]) / 2;
      qe += (FARADAY * avg(p.c['e-']) * dx) / Cox;
      qh -= (FARADAY * avg(p.c['h+']) * dx) / Cox;
      rows.push({ depth: r.x[top] - r.x[g - 1], qe, qh });
    }
    const reach = (key, share) => rows.find((row) => row[key] >= share * rows.at(-1)[key]).depth;
    if (f < 1) assert.ok(qe > 0.99 * (qe + qh) && reach('qe', 0.9) < 5e-9, `${f} Hz: electrons ${qe} of ${qe + qh}, 90% within ${reach('qe', 0.9)} m`);
    else assert.ok(qh > 0.99 * (qe + qh) && reach('qh', 0.5) > 60e-9 && reach('qh', 0.5) < 200e-9, `${f} Hz: holes ${qh} of ${qe + qh}, half within ${reach('qh', 0.5)} m`);
  }
});

test('demos/saturation.html: the cell against the steady current and the ohmic burst, and the transistor against the charge-sheet model, as the page says', async () => {
  const { cell, stretch, steady, Rb, Dp, Dm, L, RT, F, outputCurve, chargeSheet, VDs } = await pageTheory(text('saturation.html'), ['cell', 'stretch', 'steady', 'Rb', 'Dp', 'Dm', 'L', 'RT', 'F', 'outputCurve', 'chargeSheet', 'VDs']);
  // "Half-periods shorter than the diffusion time, (L/2)²/D ≈ 60 ms here (D the salt's ambipolar
  // diffusivity)", and "Below about 4RT/F ≈ 0.1 V it rises in proportion to the voltage"
  assert.equal(((L / 2) ** 2 / ((2 * Dp * Dm) / (Dp + Dm))).toFixed(2), '0.06');
  assert.equal(((4 * RT) / F).toFixed(1), '0.1');
  const rest = cell.solve();
  assert.ok(rest.ok, rest.reason);
  for (const [V, h] of [[0.01, 1], [0.2, 1], [0.1, 0.001], [0.2, 0.001]]) {
    const n = h < 0.01 ? 40 : 3, r = stretch(rest, V, h, n * h, { span: h });
    assert.ok(r.ok, r.reason);
    const I = r.trace.terminals.right.current, sign = Math.sign(I.at(-1)), ohmic = V / Rb, run = I.slice(1).map((i) => (i * sign) / ohmic);
    if (h === 1) {
      // "the current sags toward its steady value, (4FD₊c/L) tanh(FV/4RT) (dashed)": a half-period
      // of 1 s is many diffusion times
      assert.ok(Math.abs((I.at(-1) * sign) / steady(V) - 1) < 2e-3, `${V} V, half-period ${h} s: ${I.at(-1)} against ${steady(V)} A/m²`);
    } else {
      // "reverse the salt before it has piled up, and the current stays near ohmic"
      assert.ok(run.every((x) => x > 0.8 && x < 1.2), `${V} V, half-period ${h} s: from ${Math.min(...run)} to ${Math.max(...run)} of V/R_b`);
    }
    // "each reversal starts with a burst of current limited only by the solution's resistance": within
    // the chart's ±2.2 V/R_b
    assert.ok(Math.max(...run) < 2, `${V} V, half-period ${h} s: a burst of ${Math.max(...run)} V/R_b`);
  }
  // "The dashed curve is the charge-sheet model's current … it's exact for this model, from below
  // threshold to saturation": at the gate slider's ends and between, to 1e-3 of the largest current
  for (const Vg of [0, 1, 2, 3]) {
    const sim = outputCurve(Vg), theory = VDs.map((Vd) => chargeSheet(Vg, Vd)), top = Math.max(...theory);
    sim.forEach((I, k) => assert.ok(Math.abs(I - theory[k]) < 1e-3 * top, `V_G ${Vg} V, V_D ${VDs[k]} V: ${I} against ${theory[k]} µA/µm`));
  }
});

test('demos/bistable.html: its folds are where the load line is tangent, and the marks are as the page says', async () => {
  const { electrode, traceJob, tangents, E0, E1, U1, C } = await pageTheory(text('bistable.html'), ['electrode', 'traceJob', 'tangents', 'E0', 'E1', 'U1', 'C']);
  // "under a potentiostat (R → 0) none is [unstable]": every state traced is certified stable.
  const held = traceJob(electrode, 0, E0, E1);
  assert.ok(held.end.startsWith('reached') && held.points.length > 10, held.end);
  assert.deepEqual([...new Set(held.points.map((p) => p.mark))], ['stable']);
  // "Between −0.2 and −0.7 V … the current falls by a factor of eighty"
  const bare = traceJob(electrode, 0, E0, E1, { step: 0.003, stability: false }), is = bare.points.map((p) => p.i);
  assert.equal(Math.round(Math.max(...is) / Math.min(...bare.points.filter((p) => p.E > -0.9).map((p) => p.i)) / 10), 8);
  // Behind R: an S with two folds at the load line's tangents, unstable between them, and a Hopf
  // point on the busy branch just before its fold.
  for (const R of [0.05, 0.1]) {
    const t = traceJob(electrode, R, E0, U1);
    const folds = t.events.filter((e) => e.kind === 'fold'), hopf = t.events.filter((e) => e.kind === 'hopf');
    const want = tangents(bare, R);
    assert.equal(folds.length, 2, `R ${R}: ${t.events.map((e) => e.kind).join(' ')}`);
    assert.equal(want.length, 2);
    for (const [k, f] of folds.entries()) assert.ok(Math.abs(f.U - want[k].U) < 2e-5, `R ${R}: fold at ${f.U}, tangent at ${want[k].U}`);
    const [hi, lo] = [folds[0].U, folds[1].U];
    // (within two points of a fold, where the real mode crosses zero, 2.0 can say undecided)
    const between = t.points.slice(folds[0].between[1] + 2, folds[1].between[0] - 1);
    assert.ok(between.length > 3 && between.every((p) => p.mark === 'unstable' && !(p.im > 0)), `R ${R}: the middle branch, ${between.map((p) => p.mark).join(' ')}`);
    // Outside the S and its Hopf stretch, nothing grows (2.0 certifies these 'stable' under a
    // potentiostat, and behind R so far says 'undecided': the todo test below).
    const last = Math.max(...t.events.map((e) => e.between[1]));
    const outside = t.points.filter((p, k) => (k < hopf[0].between[0] && p.U > hopf[0].U + 1e-3) || k > last);
    assert.ok(outside.length > 20 && outside.every((p) => p.mark !== 'unstable'), `R ${R}: outside the S`);
    // "The double layer charges through R (RC is 17 ms at 0.1 Ω·m²)"
    if (R === 0.1) assert.equal(Math.round(R * C * 1000), 17);
    // One Hopf on the busy branch just before its fold; at the smaller R, a second on the idle
    // branch a fraction of a millivolt before its own, "about 9 rad/s at 0.05 Ω·m²".
    const busy = hopf.filter((e) => e.i > 8), idle = hopf.filter((e) => !(e.i > 8));
    assert.equal(busy.length, 1, `R ${R}: one Hopf on the busy branch`);
    assert.ok(busy[0].U > hi && busy[0].U - hi < 0.03, `R ${R}: Hopf at ${busy[0].U} V, ${busy[0].i} A/m²`);
    assert.equal(idle.length, R === 0.05 ? 1 : 0, `R ${R}: Hopf on the idle branch`);
    for (const e of idle) assert.ok(e.U < lo && lo - e.U < 1e-3 && e.i < 2 && Math.round(e.omega) === 9, `R ${R}: idle Hopf at ${e.U} V, ${e.i} A/m², ω ${e.omega}`);
  }
});

// 1.x marked the outer branches behind R 'no growing mode found'. 2.0's stability() finds their modes all
// decaying but certifies neither a complete count (its bound is 174 rows with storage, its basis at most
// 128; the finite modes number 130) nor the dissipation form (the drive behind R isn't passive), so it
// says 'undecided', with that reason, and the page draws them thin and grey and shows why
// (test2/stability-reason.test.js; 2.0/bistable-src2's report).
test('demos/bistable.html: behind R the outer branches are undecided, every mode found decaying, and the page says why', async () => {
  const { electrode, traceJob, E0, U1 } = await pageTheory(text('bistable.html'), ['electrode', 'traceJob', 'E0', 'U1']);
  const t = traceJob(electrode, 0.1, E0, U1), first = t.events.find((e) => e.kind === 'hopf');
  // (the busy branch before its Hopf point: the trace's first stretch, from E0 down; the middle branch
  // comes back up through the same U, unstable)
  const busy = t.points.filter((p, k) => k < first.between[0] && p.U > first.U + 1e-3);
  assert.ok(busy.length > 5);
  assert.deepEqual([...new Set(busy.map((p) => p.mark))], ['undecided']);
  assert.ok(busy.every((p) => p.re < 0), 'every leading mode decays');
  assert.match(t.undecided ?? '', /Not decided: the mode count is incomplete .*; the dissipation certificate failed/);
});

test("demos/organic.html: J_sc against exciton diffusion, V_oc against detailed balance at the sliders' corners, and the shortfall the page explains, as the page says", async () => {
  const { operating, thickness, collected, cell, compile, units, FARADAY, PHI1 } = await pageTheory(text('organic.html'), ['operating', 'thickness', 'collected', 'cell', 'compile', 'units', 'FARADAY', 'PHI1']);
  const P = (d, LX, light) => ({ d: units.nm(d), LX: units.nm(LX), light });
  // The readout's two checks, at the page's values and the sliders' corners (measured 6 Dec 2026: V_oc
  // within 5.8e-5 V of V_T ln(J_ph/J₀ + 1); J_sc within 3e-4 of the exciton theory at the page's values,
  // 5–9% under it at 5 nm and 150 nm, which the next part explains)
  for (const [d, LX, light] of [[20, 10, 1], [5, 3, 0.1], [5, 50, 3], [150, 3, 1], [150, 50, 3], [150, 50, 0.1], [20, 10, 3]]) {
    const op = operating(P(d, LX, light)), at = `${d} nm, L ${LX} nm, ${light}×`;
    assert.ok(Math.abs(op.Voc - op.detailed) < 1e-4, `${at}: V_oc ${op.Voc} against detailed balance's ${op.detailed}`);
    assert.ok(op.Jsc < op.theory * (d === 20 ? 1.001 : 1) && op.Jsc > op.theory * 0.9, `${at}: J_sc ${op.Jsc} against the exciton theory's ${op.theory}`);
    if (d === 20) assert.ok(Math.abs(op.Jsc / op.theory - 1) < 1e-3, `${at}: J_sc ${op.Jsc} on the exciton theory's ${op.theory}`);
    assert.ok(Math.abs(op.dark[0]) < 1e-9 * op.Jsc, `${at}: no current in the dark at 0 V (${op.dark[0]})`);
  }
  // "at 150 nm, a 50 nm diffusion length and three times the light ..., 4.98 mA/cm² against 5.45"
  const quoted = operating(P(150, 50, 3));
  assert.equal(quoted.Jsc.toFixed(2), '4.98');
  assert.equal(quoted.theory.toFixed(2), '5.45');
  // The thickness plot: on the curve from 10 to 80 nm (within 0.45%), "at 5 nm, and from about 100 nm,
  // the points fall a few percent under the curve" (4.8–6.4% at 5 and 150 nm, 0.4–1% at 100).
  for (const LX of [3, 10, 50]) {
    const t = thickness(units.nm(LX));
    t.d.forEach((d, k) => {
      const ratio = t.sim[k] / collected(units.nm(d), units.nm(LX)), at = `L ${LX} nm, ${d} nm: EQE ${t.sim[k]} over theory ${ratio}`;
      if (d >= 10 && d <= 80) assert.ok(Math.abs(ratio - 1) < 5e-3, at);
      else if (d === 100) assert.ok(ratio < 0.997 && ratio > 0.98, at);
      else assert.ok(ratio < 0.97 && ratio > 0.92, at);
    });
  }
  // Why: every exciton the theory counts splits (to 1e-3), and the charge-transfer recombination at the
  // face takes back the same fraction at a tenth of the light ("whatever the light"), with carriers the
  // contacts put there: in the dark, the anode's holes at the face through 5 nm, the cathode's electrons
  // beside 150 nm, the built-in 0.8 V divided by thickness.
  for (const d of [5, 150]) {
    const ratios = [1, 0.1].map((light) => {
      const r = compile(cell(P(d, 10, light))).solve(), [split, ct] = r.interfaces['donor|acceptor'].rates.map((x) => x.rate);
      assert.ok(Math.abs(split / (PHI1 * light * collected(units.nm(d), units.nm(10))) - 1) < 1e-3, `${d} nm, ${light}×: the splitting is the theory's`);
      assert.ok(Math.abs(-r.terminals.left.current - FARADAY * (split - ct)) < 1e-9 * FARADAY * split, `${d} nm: J = F(r_split − r_CT)`);
      return ct / split;
    });
    assert.ok(ratios[0] > 0.04 && Math.abs(ratios[1] / ratios[0] - 1) < 0.05, `${d} nm: recombined fraction ${ratios}`);
    const dark = compile(cell(P(d, 10, 0))).solve(), face = Array.from(dark.c['e-']).findIndex(Number.isFinite), n = dark.x.length;
    const donorDrop = dark.phi[face - 1] - dark.phi[0], acceptorDrop = dark.phi[n - 1] - dark.phi[face];
    assert.ok(Math.abs(donorDrop + acceptorDrop - 0.8) < 1e-3, `the built-in voltage, 0.8 V: ${donorDrop + acceptorDrop}`);
    assert.ok(d === 5 ? donorDrop < 0.15 && dark.c['h+'][face - 1] > 1e3 * dark.c['e-'][face] : acceptorDrop < 0.25 && dark.c['e-'][face] > 1e3 * dark.c['h+'][face - 1], `${d} nm: drops ${donorDrop}, ${acceptorDrop}`);
  }
});


test("demos/perovskite.html: its loop against IonMonger's at the seven scan rates (the hysteresis index, P_max, V_oc and the whole loop, tighter than 1.x's test), and the frozen and steady curves, as the page says", async () => {
  const { loopRun, advance, rows, hysteresis, ionmonger, jobs, work, refs, held, cell, N0 } = await pageTheory(text('perovskite.html'), ['loopRun', 'advance', 'rows', 'hysteresis', 'ionmonger', 'jobs', 'work', 'refs', 'held', 'cell', 'N0']);
  // "vacancies, 1.6 × 10¹⁹ cm⁻³ ... moving with D = 1.0 × 10⁻¹⁷ m²/s"; "Held at 1.2 V, past the open-circuit
  // voltage" (the current runs in: J < 0); "layers a nanometre or two thick (the Debye length at this
  // density) ... a few times the background at most" (measured: 3.19 N₀ held, 3.0–3.2 over a loop at any rate)
  assert.ok(Math.abs((N0 * 6.02214076e23) / 1e6 / 1.6e19 - 1) < 1e-12, `N₀ ${N0} mol/m³`);
  assert.ok(Math.abs(cell.materials['MAPbI₃'].species['V+'].D / 1.0e-17 - 1) < 0.01, `D ${cell.materials['MAPbI₃'].species['V+'].D}`);
  assert.ok(held.terminals.right.current > 0, `held at 1.2 V: ${held.terminals.right.current} A/m² into the device`);
  const debye = Math.sqrt((24.1 * 8.8541878128e-12 * 8.314462618 * 298) / (96485.33212 * 96485.33212 * N0));
  assert.ok(debye > 1e-9 && debye < 2e-9, `the Debye length ${debye} m`);
  const peak = (r) => Math.max(...Array.from(r.c['V+']).filter(Number.isFinite)) / N0;
  assert.ok(peak(held) > 2 && peak(held) < 4, `held: the vacancies' layer peaks at ${peak(held)} N₀`);
  const reference = (rate) => readFileSync(join(root, 'test2', 'fixtures', 'ionmonger', `full_${rate}.csv`), 'utf8').trim().split('\n').map((l) => l.split(',').map(Number));
  // "agreeing to a few parts in 10⁴ in the hysteresis index and within half a millivolt along the whole
  // loop" (the suite's, test2/perovskite.test.js, under advance's promise: 2.9e-4 and 0.31 mV; here the
  // page's loop as it steps it, promise: false, measured 6 Dec 2026: the index within 6.8e-4 (at 1 V/s;
  // 1.x's page 2.8e-4), P_max 0.08 W/m², V_oc 0.66 mV, the loop 0.017 mA/cm² where gentle and 0.36 mV
  // where steep)
  assert.equal(ionmonger.length, 7);
  for (const ref of ionmonger) {
    const run = loopRun(ref.rate);
    advance(run, 2 * run.half, Infinity);
    const m = hysteresis(run.trace, run.half), ours = rows(run), theirs = reference(ref.rate), at = `${ref.rate} V/s`;
    assert.ok(Math.abs(m.hi - ref.hi) < 1e-3, `${at}: hysteresis index ${m.hi} against IonMonger's ${ref.hi}`);
    for (const s of ['rev', 'fwd']) {
      assert.ok(Math.abs(m[s].Pmax - ref[s].Pmax) < 0.5, `${at} ${s}: P_max ${m[s].Pmax} against ${ref[s].Pmax} W/m²`);
      assert.ok(Math.abs(m[s].Voc - ref[s].Voc) < 1e-3, `${at} ${s}: V_oc ${m[s].Voc} against ${ref[s].Voc} V`);
    }
    let gentle = 0, steep = 0;
    for (let q = 1; q < theirs.length - 1; q++) {
      const [t, V, J] = theirs[q];
      if (!Number.isFinite(J) || V > 1.15 || t <= 0) continue;
      const k = ours.findIndex(([tk]) => tk >= t);
      if (k <= 0) continue;
      const [[t0, , J0], [t1, , J1]] = [ours[k - 1], ours[k]];
      const gap = Math.abs(J0 + ((J1 - J0) * (t - t0)) / (t1 - t0) - J);
      const slope = Math.abs((theirs[q + 1][2] - theirs[q - 1][2]) / (theirs[q + 1][1] - theirs[q - 1][1])); // mA/cm² per V
      if (slope < 50) gentle = Math.max(gentle, gap);
      else steep = Math.max(steep, gap / slope);
    }
    assert.ok(gentle < 0.03, `${at}: J differs by up to ${gentle} mA/cm² where the curve is gentle`);
    assert.ok(steep < 0.5e-3, `${at}: the steep part is offset by up to ${steep * 1000} mV`);
  }
  // The background jobs: the steady curve every 25 mV from 1.2 V down, the frozen loop's down sweep,
  // then the index at 13 rates. "too fast, and the vacancies never move at all: both sweeps see the same
  // frozen layers and agree again": the frozen curve is the fastest loop's down sweep.
  work(Infinity);
  assert.equal(jobs.length, 0);
  assert.equal(refs.steady.V.length, 49);
  assert.equal(refs.steady.J[0], -held.terminals.right.current / 10);
  assert.equal(refs.hi.length, 13);
  // "the dotted one has them frozen where 1.2 V left them": after the frozen loop's down sweep, the
  // vacancies are the held state's, everywhere (measured: exactly; free to move, by 1.2 times their local density, in the layers)
  const frozenRun = loopRun(1, true);
  advance(frozenRun, frozenRun.half, Infinity);
  const moved = Math.max(...Array.from(frozenRun.state.c['V+'], (c, g) => (Number.isFinite(c) ? Math.abs(c - held.c['V+'][g]) / held.c['V+'][g] : 0)));
  assert.ok(moved < 1e-9, `the frozen vacancies moved by ${moved} of their density`);
  const fast = loopRun(1000);
  advance(fast, fast.half, Infinity);
  const down = rows(fast);
  // (on the gentle part, below 1 V, the 1 kV/s sweep read at each frozen point's V)
  refs.frozen.V.forEach((V, k) => {
    const j = down.findIndex((r) => r[1] <= V);
    if (j <= 0 || V > 1) return;
    const [[, Va, Ja], [, Vb, Jb]] = [down[j - 1], down[j]], J = Ja + ((Jb - Ja) * (V - Va)) / (Vb - Va);
    assert.ok(Math.abs(refs.frozen.J[k] - J) < 0.1, `frozen at ${V} V: ${refs.frozen.J[k]} against the 1 kV/s sweep's ${J}`);
  });
  // "It peaks where one sweep lasts about as long as the vacancies take to rearrange, a few seconds"
  const top = refs.hi.reduce((a, b) => (b.hi > a.hi ? b : a));
  assert.ok(top.rate >= 0.1 && top.rate <= 0.4 && 1.2 / top.rate > 2 && 1.2 / top.rate < 15, `the index peaks at ${top.rate} V/s (${top.hi})`);
});

test('demos/stack.html: the stack against its theory, the rungs, the splay and where the power goes, as the page says', async () => {
  const h = text('stack.html');
  const T = await pageTheory(h, ['player', 'theory', 'theoryInstant', 'cell', 'i0', 'OCV', 'E', 'volts', 'cellsAt', 'powerOf', 'limit', 'kappa', 'tau', 'Rel', 'Rct', 'R0', 'Rinf', 'tplus', 'L', 'c', 'asEnergies']);
  const { player, theory, cell, i0, OCV, volts, cellsAt, powerOf } = T;
  const nodes = (p, r, name) => r.region.flatMap((g, j) => (g === p.regions.indexOf(name) ? [j] : []));
  const settle = (p, I, opts = {}) => {
    const s = p.dev.solve({ from: p.rest, I: { right: -I }, ...opts });
    assert.ok(s.ok, `${p.cells} cells at ${I} A/m²: ${s.reason}`);
    return s;
  };
  // "a cell's open-circuit voltage of 3.34 V": at open circuit the stack is the sum of its cells', a
  // weak cell, the whole stack's potential and all
  assert.equal(OCV.toFixed(2), '3.34');
  for (const cells of [1, 2, 3, 4]) {
    for (const [weak, offset] of [[i0, 0], [i0 / 100, -2], [i0 / 100, 2]]) {
      const p = player({ cells, weak, offset }), open = settle(p, 0, { V: { left: offset } });
      assert.ok(Math.abs(p.rest.terminals.right.current) < 1e-9, `the rest held at n·OCV carries ${p.rest.terminals.right.current} A/m²`);
      assert.ok(Math.abs(volts(open) - cells * OCV) < 1e-9, `${cells} cells (cell 2 at ${weak} A/m², the − end at ${offset} V): ${volts(open)} V at open circuit`);
      // the settled stack against the closed form (the salt's straight profile, its diffusion potential,
      // Butler–Volmer at each face): "within 0.01 mV a cell up to 40 mA/cm², and within 0.6 mV at the
      // slider's ends"
      for (const I of [-850, -400, -100, 100, 400, 850]) {
        const d = Math.abs(volts(settle(p, I)) - theory(I, cells, weak)) / cells;
        assert.ok(d < (Math.abs(I) <= 400 ? 1e-5 : 6e-4), `${cells} cells, cell 2 at ${weak} A/m², ${I} A/m²: ${d} V a cell off the theory`);
      }
    }
  }
  const p = player({ cells: 3 });
  // Each cell's pieces against the theory's: the electrolyte's drop, each face's overpotential (its
  // V_e⁻ − V_Li⁺ less its rest value), at 40 mA/cm²; and each cell is one of the stack's three
  const at400 = settle(p, 400), parts = cellsAt(p, at400), th = cell(400);
  for (const q of parts) for (const k of ['V', 'drop', 'anode', 'cathode']) assert.ok(Math.abs(q[k] - th[k]) < 1e-5, `${k}: ${q[k]} against ${th[k]}`);
  assert.ok(Math.abs(parts.reduce((a, q) => a + q.V, 0) - volts(at400)) < 1e-9, 'the cells add up to the stack (less the metals’ ohmic drops, 1e-10 V)');
  // "each cell's levels are the last one's lifted by its voltage": where the cells are identical, node
  // by node, settled and on the way there (1 s after the current starts from rest)
  const moving = p.dev.advance({ from: p.rest, to: 1, I: { right: -400 } });
  assert.ok(moving.ok, moving.reason);
  for (const r of [at400, moving]) {
    const Vc = volts(r) / 3, one = nodes(p, r, 'electrolyte 1');
    for (const k of [2, 3]) {
      const these = nodes(p, r, `electrolyte ${k}`);
      assert.equal(these.length, one.length);
      const off = Math.max(...these.map((j, m) => Math.abs(r.V['Li+'][j] - r.V['Li+'][one[m]] - (k - 1) * Vc)));
      assert.ok(off < 1e-9, `cell ${k}'s V_Li⁺ is cell 1's lifted by ${k - 1} × ${Vc} V, to ${off} V`);
      const plate = r.V['e-'][nodes(p, r, k === 3 ? 'aluminium' : `plate ${k}`)[0]] - r.V['e-'][nodes(p, r, 'plate 1')[0]];
      assert.ok(Math.abs(plate - (k - 1) * Vc) < 1e-9, `metal ${k}'s Fermi level ${plate} V above plate 1's`);
    }
  }
  // "the two part by twice the cell's voltage per cell (6.68 eV at rest), because they carry opposite
  // charges": μ̄_Li⁺/F − μ̄_e⁻/F (eV) between cell k's ions and the metal below them, at rest and at
  // 40 mA/cm²; the whole stack's potential moved by Δ moves that gap by 2Δ, and no V_i difference
  assert.equal((2 * OCV).toFixed(2), '6.68');
  const { traces } = await import('../src2/kit.js');
  const gaps = (q, r) => {
    const en = Object.fromEntries(T.asEnergies(traces(r, { species: ['e-', 'Li+'], standard: false }).series).map((l) => [l.id, l.y])); // (the page's lines)
    return Array.from({ length: q.cells }, (_, j) => en['V:Li+'][nodes(q, r, `electrolyte ${j + 1}`)[0]] - en['V:e-'][nodes(q, r, j === 0 ? 'copper' : `plate ${j}`)[0]]);
  };
  for (const r of [p.rest, at400]) {
    const g = gaps(p, r);
    for (let j = 1; j < 3; j++) assert.ok(Math.abs(g[j] - g[j - 1] - (2 * volts(r)) / 3) < 1e-9, `the gap grows ${g[j] - g[j - 1]} eV a cell, the cell ${volts(r) / 3} V`);
  }
  const moved = player({ cells: 3, offset: 1.5 }), m400 = settle(moved, 400, { V: { left: 1.5 } });
  gaps(moved, m400).forEach((g, j) => assert.ok(Math.abs(g - gaps(p, at400)[j] - 3) < 1e-9, `moved 1.5 V, gap ${j + 1} moved ${g - gaps(p, at400)[j]} eV`));
  for (const k of ['V-e-', 'Li+']) {
    const sp = k === 'V-e-' ? 'e-' : 'Li+';
    const d = m400.V[sp].map((v, g) => v - at400.V[sp][g]).filter(Number.isFinite);
    assert.ok(d.every((v) => Math.abs(v - 1.5) < 1e-9), `every ${sp} level moves 1.5 V together`);
  }
  // Small currents: "a cell's resistance is 5.56 Ω·cm² at once and 6.24 settled (2.57 for each
  // electrode, RT/Fi₀)", the electrolyte's share grown by 1/t₊ = 2.63 to 1.10 Ω·cm²; by a second route,
  // the stack's impedance about open circuit at 10⁻⁵ Hz and 10⁵ Hz (its faces hold no double layer, so
  // nothing shunts them), and the settled drop at ±0.1 mA/cm²
  const cm2 = (R) => (R * 1e4).toFixed(2);
  assert.deepEqual([cm2(T.R0), cm2(T.Rinf), cm2(T.Rct), (1 / T.tplus).toFixed(2), cm2(T.Rel / T.tplus)], ['5.56', '6.24', '2.57', '2.63', '1.10']);
  const z = p.dev.impedance({ from: settle(p, 0), terminal: 'right', f: [1e-5, 1e5] });
  assert.ok(z.ok, z.reason);
  assert.ok(Math.abs(z.Z.re[0] / (3 * T.Rinf) - 1) < 1e-4 && Math.abs(z.Z.re[1] / (3 * T.R0) - 1) < 1e-4, `Z ${z.Z.re[0] * 1e4 / 3}, ${z.Z.re[1] * 1e4 / 3} Ω·cm² a cell`);
  for (const I of [1, -1]) assert.ok(Math.abs((3 * OCV - volts(settle(p, I))) / (3 * I * T.Rinf) - 1) < 1e-4, `the drop at ${I} A/m²`);
  // "its conductivity, 2.39 S/m": the high-frequency resistance less the faces', per length
  assert.equal(T.kappa.toFixed(2), '2.39');
  assert.ok(Math.abs(T.L / (z.Z.re[1] / 3 - 2 * T.Rct) / T.kappa - 1) < 1e-3, 'κ from the impedance');
  // "the moment after a change of current with the salt still even": a microsecond after the current
  // starts from rest
  for (const I of [400, -850]) {
    const a = p.dev.advance({ from: p.rest, by: 1e-6, I: { right: -I }, promise: false });
    assert.ok(Math.abs(volts(a) - T.theoryInstant(I, 3)) < 1e-4, `${I} A/m², 1 µs on: ${volts(a)} against ${T.theoryInstant(I, 3)}`);
  }
  // "diffusion's time L²/π²D, 3.4 s across 100 µm": at a small current, the last of the settling
  // falls by e each τ
  assert.equal(T.tau.toFixed(1), '3.4');
  const target = volts(settle(p, 10)), late = [];
  let s = p.rest;
  for (const t of [5, 5 + T.tau, 5 + 2 * T.tau]) {
    s = p.dev.advance({ from: s, to: t, I: { right: -10 } });
    late.push(volts(s) - target);
  }
  for (const k of [1, 2]) assert.ok(Math.abs(Math.log(late[k - 1] / late[k]) - 1) < 0.02, `the gap falls ${Math.log(late[k - 1] / late[k])} e-folds a τ`);
  // "at 93.4 mA/cm² it would run out there": the settled salt at the LiFePO₄'s face, extrapolated
  assert.equal((T.limit / 10).toFixed(1), '93.4');
  const cc = at400.c['Li+'][nodes(p, at400, 'electrolyte 1').at(-1)];
  assert.ok(Math.abs(400 / (1 - cc / T.c) / T.limit - 1) < 1e-3, `the limit from the salt: ${400 / (1 - cc / T.c)} A/m²`);
  // Where the power goes: the parts add to I × (n·OCV − V), each face's is I·η and the electrolyte's
  // I·drop (from the theory), and PF₆⁻, standing still, dissipates nothing; charging as discharging
  for (const I of [400, -600]) {
    const r = settle(p, I), b = powerOf(p, r), th = cell(I);
    assert.ok(Math.abs(b.total - I * (3 * OCV - volts(r))) < 1e-9 * Math.abs(I), `total ${b.total} W/m²`);
    assert.ok(Math.abs(b.out - I * volts(r)) < 1e-9 * Math.abs(I) && Math.abs(b.residual) < 1e-9 * Math.abs(I) && b.metals < 1e-6, 'the book');
    for (const q of b.cells) for (const [k, v] of [['anode', I * th.anode], ['electrolyte', I * th.drop], ['cathode', I * th.cathode]]) assert.ok(Math.abs(q[k] - v) < 5e-5 * Math.abs(I), `${I} A/m², ${k}: ${q[k]} against ${v} W/m²`);
    const d = (await import('../src2/kit.js')).dissipation(r);
    assert.ok(d.parts.filter((q) => q.species === 'PF6-').every((q) => q.power < 1e-9), 'PF₆⁻ dissipates nothing');
  }
  // A weak cell: "at rest you see nothing ... Under current its rung shrinks while discharging and grows
  // while charging, and it takes more than its share of the heat"; the slider edits the stack and
  // carries its state on, and where that settles is where a fresh stack with that cell settles
  const w = player({ cells: 3, I: 400 });
  w.state = w.target;
  w.weaken(i0 / 100);
  const fresh = player({ cells: 3, weak: i0 / 100, I: 400 }).target;
  assert.ok(Math.abs(volts(w.target) - volts(fresh)) < 1e-9, `carried ${volts(w.target)}, fresh ${volts(fresh)}`);
  for (let k = 0; k < 400 && !w.settled(); k++) assert.ok(w.step(0.05, Infinity).ok);
  assert.ok(w.settled(), 'the carried stack settles');
  const [c1, c2] = cellsAt(w, w.target);
  assert.ok(c2.V < c1.V - 0.2, `discharging, cell 2 gives ${c2.V} V, cell 1 ${c1.V}`);
  const chg = player({ cells: 3, weak: i0 / 100, I: -400 }), [d1, d2] = cellsAt(chg, chg.target);
  assert.ok(d2.V > d1.V + 0.2, `charging, cell 2 takes ${d2.V} V, cell 1 ${d1.V}`);
  const heat = powerOf(w, w.target).cells.map((q) => q.anode + q.electrolyte + q.cathode);
  assert.ok(heat[1] > 2 * heat[0], `heat ${heat}`);
  // The page's defaults: three cells, 40 mA/cm² discharging, cell 2 as the rest, playing in real time
  const value = (id) => h.match(new RegExp(`id="${id}"[^>]*value="([^"]*)"`))[1];
  assert.deepEqual(['I', 'n', 'weak', 'offset'].map(value), ['40', '3', '0', '0']);
});
