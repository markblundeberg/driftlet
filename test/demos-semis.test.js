// Theory tests for semiconductor demo pages: pn, starter, solar, solar-starter, hbt, mos, organic, perovskite.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { root } from '../tools/repo.js';
import { pageTheory, runPage, says } from '../tools/demo-page.js';

const demos = join(root, 'demos');
const text = (f) => readFileSync(join(demos, f), 'utf8');

// The silicon pages use Green's band data (n_i = 1.07e10 cm⁻³) and midgap traps.
// The 1.x demos used a band-to-band rate, which misses generation in the depleted junction.
const siliconNi = (Si) => {
  const { 'e-': el, 'h+': ho } = Si.materials.Si.species;
  return Math.sqrt(el.cRef * ho.cRef * Math.exp(-(ho.mu0 + el.mu0) / (8.314462618 * 300))) * 6.02214076e23 * 1e-6; // cm⁻³
};

test('demos/pn.html: midgap traps generate the reverse current in the depleted junction', async () => {
  const { diode, compile, FARADAY, ni2 } = await pageTheory(text('pn.html'), ['diode', 'compile', 'FARADAY', 'ni2']);
  const tau = 10 ** -6.2, def = diode(tau);
  assert.deepEqual(def.bulkReactions[0].srh?.Si, { tauN: tau, tauP: tau });
  const dev = compile(def), ni = Math.sqrt(ni2);
  const currents = [-0.2, -0.5, -1].map((V) => {
    const r = dev.solve({ V: { right: V } });
    assert.ok(r.ok, r.reason);
    // In the depleted interior n,p ≪ n_i, so midgap SRH tends to −n_i/(2τ).
    const rate = r.bulkReactions[0].rate;
    assert.ok(Math.abs(Math.min(...rate) / (-ni / (2 * tau)) - 1) < 0.06, `${V} V: ${Math.min(...rate)}`);
    const generationCurrent = -FARADAY * r.bulkReactions[0].total;
    const current = -r.terminals.right.current;
    assert.ok(generationCurrent / current > 0.9 && generationCurrent / current < 1, `${V} V: generation ${generationCurrent}, current ${current}`);
    return current;
  });
  assert.ok(currents[2] > 3 * currents[0], `reverse current grows with the depleted width: ${currents}`);
});

test("demos/pn.html: diffusion and depletion recombination shape the forward curve and the carriers' drift", async () => {
  const { ivCurve, diode, compile, Si, el, NA, W, FARADAY } = await pageTheory(text('pn.html'), ['ivCurve', 'diode', 'compile', 'Si', 'el', 'NA', 'W', 'FARADAY']);
  assert.equal(siliconNi(Si).toPrecision(3), '1.07e+10');
  // The lifetime slider's ends: "L far exceeds the 1.5 µm layers" (a short diode) and "L shrinks below
  // the layer thickness" (a long one); "It holds to a few percent until the current is large, where
  // series resistance and rising injection bend the curve below it."
  for (const logTau of [-6.2, -10.2]) {
    const tau = 10 ** logTau, Ln = Math.sqrt(el.D * tau);
    assert.ok(logTau > -8 ? Ln > 20 * W : Ln < W, `τ 10^${logTau} s: Lₙ ${Ln} m`);
    const iv = await ivCurve(compile(diode(tau)), tau);
    if (logTau > -8) {
      iv.V.forEach((V, k) => {
        if (V >= 0.349 && V <= 0.501) assert.ok(Math.abs(iv.J[k] / iv.theory[k] - 1) < 0.05, `${V.toFixed(2)} V: ${iv.J[k]} vs ${iv.theory[k]} A/cm²`);
      });
      assert.ok(iv.J.at(-1) < 0.85 * iv.theory.at(-1), 'series resistance and higher injection at 0.7 V');
    } else {
      const at = iv.V.findIndex((v) => v > 0.349);
      assert.ok(iv.J[at] > 10 * iv.theory[at], 'depletion recombination dominates at 0.35 V with a short lifetime');
    }
    // the forward curve's slope between two voltages, as an ideality factor, and where it crosses Shockley's
    const k = (V) => iv.V.findIndex((v) => Math.abs(v - V) < 1e-6), VT = 8.314462618 * 300 / 96485.33212;
    const n = (a, b) => (iv.V[k(b)] - iv.V[k(a)]) / (VT * Math.log(iv.J[k(b)] / iv.J[k(a)]));
    if (logTau > -8) assert.ok(Math.abs(iv.J[k(0.31)] / iv.theory[k(0.31)] - 1) < 0.02 && Math.abs(n(0.31, 0.51) - 1) < 0.03, `long lifetime: ${iv.J[k(0.31)] / iv.theory[k(0.31)]} of Shockley at 0.31 V, n ${n(0.31, 0.51)}`);
    else {
      const meets = iv.V[iv.V.findIndex((v, j) => v > 0.1 && iv.J[j] < iv.theory[j])];
      assert.ok(n(0.21, 0.41) > 1.7 && n(0.21, 0.41) < 2 && Math.abs(meets - 0.65) < 0.03, `short lifetime: n ${n(0.21, 0.41)}, meets Shockley at ${meets} V`);
    }
    assert.ok(iv.J[k(0.69)] < 0.8 * iv.theory[k(0.69)], `τ 10^${logTau} s: ${iv.J[k(0.69)] / iv.theory[k(0.69)]} of Shockley at 0.69 V`);
  }
  says(text('pn.html'), "In forward bias the same traps recombine them. With a long lifetime that hardly shows; with the shortest it takes over nearly the whole curve, which rises half as steeply (an ideality factor near 2) and meets Shockley's only near 0.65 V. At the top, series resistance and rising injection bend the current below Shockley's at any lifetime.");
  // "J/qN in the p layer, against √(3kT/m) = 1.2×10⁵ m/s, is 3×10⁻⁹ of it at the default bias and still
  // only 1% at 0.7 V"
  const vth = Math.sqrt((3 * 1.380649e-23 * 300) / 9.1093837015e-31), dev = compile(diode(10 ** -6.2));
  assert.equal(vth.toPrecision(2), '1.2e+5');
  const at = (V) => Math.abs(dev.solve({ V: { right: V } }).terminals.right.current) / (FARADAY * NA) / vth;
  assert.equal(at(0.3).toPrecision(1), '3e-9');
  assert.equal(at(0.7).toFixed(2), '0.01');
});

test('demos/starter.html: its checks hold, as the page says, and its slider ends solve', async () => {
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(text('starter.html').split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('const [slider')).replaceAll("'../src/", `'${pathToFileURL(join(root, 'src')).href}/`);
  assert.ok(head.length > 400 && !/document\./.test(head), 'the page-free part of its script');
  const { def, live, compile } = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nimport { compile } from '${pathToFileURL(join(root, 'src')).href}/index.js';\nexport { def, live, compile };`).toString('base64')}`);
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

test('demos/solar.html: the cell against collection theory, superposition and the spectral response at the sliders\' corners, as the page says', async () => {
  const { curve, operating, spectral, cell, compile, PHI1, FARADAY } = await pageTheory(text('solar.html'), ['curve', 'operating', 'spectral', 'cell', 'compile', 'PHI1', 'FARADAY']);
  // "1× light is 1.8 × 10¹⁷ photons per cm² per second, 29 mA/cm² if every one were collected"
  assert.equal(((PHI1 * 6.02214076e23) / 1e4).toPrecision(2), '1.8e+17');
  assert.equal(((FARADAY * PHI1) / 10).toFixed(0), '29');
  // The readout's checks, at the lifetime's ends and the page's own values, and at the wavelength's and
  // light's ends. The dashed curve's crossing also has an independent check at held dark current.
  for (const tau of [-8.2, -6.2, -4.2]) {
    const lifetime = 10 ** tau, darkDev = compile(cell(0, 400, 0, lifetime)), dark = (await curve(darkDev)).J;
    const corners = tau === -6.2 ? [[600, 1], [400, 1], [1100, 1], [600, 0.1], [600, 3]] : [[600, 1]];
    for (const [nm, light] of corners) {
      const op = await operating(compile(cell(0, nm, light, lifetime)), nm, light, lifetime, dark), at = `τ 10^${tau} s, ${nm} nm, ${light}×`;
      assert.ok(Math.abs(op.Jsc / op.theory - 1) < 3e-3, `${at}: J_sc ${op.Jsc} against collection theory's ${op.theory}`);
      const darkAtJsc = darkDev.solve({ I: { right: op.Jsc * 10 } });
      assert.ok(darkAtJsc.ok, darkAtJsc.reason);
      assert.ok(Math.abs(op.superposed - darkAtJsc.terminals.right.V) < 2e-4, `${at}: dark curve crossing ${op.superposed} vs held current ${darkAtJsc.terminals.right.V}`);
      assert.ok(Math.abs(op.Voc - op.superposed) < 3e-3, `${at}: V_oc ${op.Voc} vs superposition ${op.superposed}`);
    }
    if (tau === -6.2) {
      const sp = await spectral((nm) => compile(cell(0, nm, 1, lifetime)), 1, lifetime);
      sp.nm.forEach((nm, j) => assert.ok(Math.abs(sp.sim[j] - sp.theory[sp.fine.indexOf(nm)]) < 2e-3, `EQE at ${nm} nm: ${sp.sim[j]} against ${sp.theory[sp.fine.indexOf(nm)]}`));
    }
  }
});

test("demos/solar.html: check() at open circuit books every pair and the light's power, and notes the emitter's statistics, as the page says", async () => {
  const { curve, operating, cell, compile } = await pageTheory(text('solar.html'), ['curve', 'operating', 'cell', 'compile']);
  const { check } = await import('../src/kit.js');
  const lifetime = 10 ** -6.2, dark = (await curve(compile(cell(0, 400, 0, lifetime)))).J;
  const op = await operating(compile(cell(0, 600, 1, lifetime)), 600, 1, lifetime, dark), report = check(op.oc);
  const item = (name) => report.items.find((i) => i.name === name);
  assert.equal(item('balance').ok, true, item('balance').summary);
  assert.equal(item('power').ok, true, item('power').summary);
  // "the emitter's electrons, at 10¹⁹ cm⁻³, are a third of the way to the conduction band's effective
  // density of states ... (there they overstate the density by 12% against Fermi–Dirac's)"
  assert.equal(item('warnings').ok, true); // (a note: 3 mV, on an axis of a volt)
  assert.match(report.text, /e- at .* in region 'n⁺' is too dense for the Boltzmann statistics used there, which count 1\.1 times too many/);
});

// "Where the light's power goes ... each photon absorbed carries ħω, 59.8 mW/cm² at the page's start
// (600 nm, 0.5 V), in three shares. ħω − E_g, 27.3 ... E_g − Δμ, 17.8 ... What the pairs keep, Δμ ...
// 14.7 mW/cm², is delivered (I·V, 10.2) or lost: electrons and holes running down their quasi-Fermi
// levels (1.6 and 1.7) ... recombination, 1.3 in the base and less than 0.01 in the emitter." Each number the page
// draws from dissipation(r), and each on a second route: the photons' ħω·Φ(1 − e^{−αW}) and
// (ħω − E_g)·Φ(1 − e^{−αW}) from the definition, I·V from the terminal, the pairs' free energy as ∫G(x)(μ̄_e + μ̄_h)dx and the
// base's recombination as ∫R_SRH(μ̄_e + μ̄_h)dx over the result's own levels and densities.
test("demos/solar.html: where the light's power goes, as the page says, each part on a second route", async () => {
  const { cell, budget, PHI1, alphaAt, FARADAY, AVOGADRO } = await pageTheory(text('solar.html'), ['cell', 'budget', 'PHI1', 'alphaAt', 'FARADAY', 'AVOGADRO']);
  const { compile } = await import('../src/index.js');
  const lifetime = 10 ** -6.2, r = compile(cell(0.5, 600, 1, lifetime)).solve(), b = budget(r, 600, 1), mW = (p, d = 1) => (p / 10).toFixed(d);
  assert.deepEqual([mW(b.absorbed), mW(b.thermalised), mW(b.entropy), mW(b.pairs), mW(b.delivered), mW(b.electrons), mW(b.holes), mW(b.base), mW(b.emitter, 2)],
    ['59.8', '27.3', '17.8', '14.7', '10.2', '1.6', '1.7', '1.3', '0.00']);
  // the page's prose quotes them so
  const page = text('solar.html').replace(/\s+/g, ' ');
  for (const quote of [`ħω, ${mW(b.absorbed)} mW/cm²`, `ħω − E<sub>g</sub>, ${mW(b.thermalised)},`, `E<sub>g</sub> − Δμ, ${mW(b.entropy)},`, `made, ${mW(b.pairs)} mW/cm²`, `(I·V, ${mW(b.delivered)})`,
    `quasi-Fermi levels (${mW(b.electrons)} and ${mW(b.holes)})`, `${mW(b.base)} in the base and less than 0.01 in the emitter`]) assert.ok(page.includes(quote), `the page says "${quote}"`);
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
  const ni = Math.sqrt(ni2);
  const rec = trap((k) => {
    const n = r.c['e-'][k], p = r.c['h+'][k];
    return r.region[k] === 1 ? ((n * p - ni2) / (lifetime * (n + p + 2 * ni))) * split(k) : 0;
  });
  // (a trapezoid's weights are the boxes' volumes, so this one agrees to rounding: 4e-16, 6 Dec; it
  // reads the result's densities and levels, not the channels' rates)
  assert.ok(Math.abs(b.base / rec - 1) < 1e-9, `∫R_SRH·Δμ in the base: ${rec} against ${b.base}`);
  // at short circuit, the electrons' loss: over half of what the pairs keep, nine tenths of it in the front 3 µm,
  // where the junction is
  says(text('solar.html'), "the electrons' fall through the junction takes most of what the pairs keep");
  {
    const sc = compile(cell(0, 600, 1, lifetime)).solve(), q = budget(sc, 600, 1), front = sc.x.slice(1).reduce((a, x, k) => (x > sc.x[k] && x <= 3e-6 ? a + sc.flux['e-'][k] * (sc.mu['e-'][k] - sc.mu['e-'][k + 1]) : a), 0);
    assert.ok(q.electrons > 0.5 * q.pairs && front > 0.9 * q.electrons, `short circuit: electrons lose ${q.electrons} of ${q.pairs} W/m², ${front} in the front 3 µm`);
  }
  // at open circuit, the split is V_oc at the junction and nothing at each metal, and the electrons' current in the
  // base (cancelled by the holes') is over half of J_sc at this lifetime
  says(text('solar.html'), 'at open circuit they split by qVoc at the junction and close up at each metal. No net current flows then, but electrons and holes still travel together, to recombine in the base or at its contact.');
  for (const tau of [10 ** -8.2, lifetime, 10 ** -4.2]) {
    const dev = compile(cell(0, 600, 1, tau)), sc = dev.solve(), oc = dev.solve({ from: dev.solve({ from: sc, V: { right: 0.4 } }), I: { right: 0 } }), Voc = oc.terminals.right.V, last = oc.x.length - 1;
    const splitV = (k) => (oc.mu['e-'][k] + oc.mu['h+'][k]) / FARADAY, near = oc.x.findIndex((x) => x >= 1e-6), mid = oc.x.findIndex((x) => x >= 30e-6);
    assert.ok(Math.abs(splitV(near) / Voc - 1) < 0.01 && Math.abs(splitV(0)) < 1e-6 && Math.abs(splitV(last)) < 1e-6, `τ ${tau}: split ${splitV(0)}, ${splitV(near)}, ${splitV(last)} V, V_oc ${Voc}`);
    const [je, jh] = [oc.flux['e-'][mid], oc.flux['h+'][mid]];
    assert.ok(je > 0 && Math.abs(je / jh - 1) < 1e-3, `τ ${tau}: in the base electrons ${je}, holes ${jh} mol/(m²·s)`);
    if (tau === lifetime) assert.ok(FARADAY * je > 0.5 * Math.abs(sc.terminals.right.current), `${FARADAY * je} A/m² of J_sc ${sc.terminals.right.current}`);
  }
  // what the emitter loses: a fifth collected at 400 nm, half by 440, at any lifetime on the slider
  says(text('solar.html'), 'So violet light, absorbed in the emitter, is mostly lost to the front contact (a fifth is collected at 400 nm, half by 440;');
  for (const tau of [10 ** -8.2, lifetime, 10 ** -4.2]) {
    const eqe = (nm) => -compile(cell(0, nm, 1, tau)).solve().terminals.right.current / (FARADAY * PHI1);
    assert.ok(Math.abs(eqe(400) - 0.21) < 0.02 && Math.abs(eqe(440) - 0.5) < 0.02, `τ ${tau}: ${eqe(400)} at 400 nm, ${eqe(440)} at 440`);
  }
  // and at each slider's ends (past V_oc at 0.65 V the terminal brings power in): the bars add up, no
  // loss is negative, and the pairs keep less than the photons carried
  for (const [V, nm, light, tau] of [[0, 600, 1, -6.2], [0.65, 600, 1, -6.2], [0.5, 400, 1, -6.2], [0.5, 1100, 1, -6.2], [0.5, 600, 0.1, -6.2], [0.5, 600, 3, -6.2], [0.5, 600, 1, -8.2], [0.5, 600, 1, -4.2]]) {
    const at = `${V} V, ${nm} nm, ${light}×, τ 10^${tau} s`, q = budget(compile(cell(V, nm, light, 10 ** tau)).solve(), nm, light);
    const losses = [q.electrons, q.holes, q.base, q.emitter];
    assert.ok(losses.every((x) => x >= 0), `${at}: a loss < 0: ${losses}`);
    assert.ok(Math.abs(q.pairs - q.delivered - losses.reduce((a, x) => a + x, 0)) < 1e-9 * (q.pairs + Math.abs(q.delivered)), `${at}: the bars add up`);
    assert.ok(q.absorbed > q.pairs && q.pairs > 0 && q.thermalised > 0 && q.entropy > 0, `${at}: absorbed ${q.absorbed}: ħω − E_g ${q.thermalised}, E_g − Δμ ${q.entropy}, kept ${q.pairs}`);
  }
});

const sunlightReference = JSON.parse(readFileSync(new URL('./fixtures/silicon-sunlight.json', import.meta.url), 'utf8'));

test('demos/solar.html: sunlight short-circuit current with a front sink matches a finely binned spectrum', async () => {
  const { cell, compile } = await pageTheory(text('solar.html'), ['cell', 'compile']);
  const fineLight = Object.fromEntries(sunlightReference.fineBeams.map(([flux, alpha], i) => [
    `fine${i}`, { material: 'Si', flux, alpha },
  ]));
  // The page's front contact sinks the holes made near it. Use the same cell at the lifetime
  // slider's ends and its starting value, changing only the light in the reference solve.
  for (const tau of [-8.2, -6.2, -4.2]) {
    const def = cell(0, null, 1, 10 ** tau);
    const actual = compile(def).solve(), fine = compile({ ...def, light: fineLight }).solve();
    assert.ok(actual.ok, actual.reason);
    assert.ok(fine.ok, fine.reason);
    const current = -actual.terminals.right.current, reference = -fine.terminals.right.current;
    assert.ok(Math.abs(current / reference - 1) < 0.005, `τ 10^${tau} s: J_sc ${current} vs ${reference} A/m²`);
  }
});

test('demos/solar.html: pair free energy balances terminal power and losses in sunlight', async () => {
  const { budget, cell, compile, curve, drawBudget, operating } = await pageTheory(text('solar.html'),
    ['budget', 'cell', 'compile', 'curve', 'drawBudget', 'operating']);
  const lifetime = 10 ** -6.2, dark = (await curve(compile(cell(0, 600, 0, lifetime)))).J;
  for (const suns of [0.4, 1]) {
    const dev = compile(cell(0, null, suns, lifetime)), op = await operating(dev, null, suns, lifetime, dark);
    const mpp = op.V.find((v, i) => v * op.lit[i] === op.Pmax);
    for (const [name, r] of [['short circuit', dev.solve()], ['maximum power', dev.solve({ V: { right: mpp } })], ['open circuit', op.oc]]) {
      assert.ok(r.ok, r.reason);
      const b = budget(r, null, suns), el = {}, at = `${suns} suns, ${name}`;
      const losses = b.electrons + b.holes + b.emitter + b.base;
      assert.ok(Math.abs(b.pairs - b.delivered - losses) < 1e-9 * b.pairs, `${at}: pair power does not balance`);
      drawBudget(el, b, r.terminals.right.V);
      // Read the displayed rows, in mW/cm². Each row is rounded to 0.01.
      const rows = [...el.innerHTML.matchAll(/tabular-nums">(-?[\d.]+)<\/span>/g)].map((m) => +m[1]);
      const [pairs, delivered, electrons, holes, emitter, base] = rows.slice(6);
      const sum = delivered + electrons + holes + emitter + base;
      assert.ok(Math.abs(sum - pairs) <= 0.03, `${at}: displayed pair power ${pairs} vs displayed outputs ${sum} mW/cm²`);
    }
  }
});

test('demos/solar.html: the sunlight optical rows agree with full-spectrum integrals at the page thickness', async () => {
  const { budget, cell, compile } = await pageTheory(text('solar.html'), ['budget', 'cell', 'compile']);
  const { incident, belowGap, optical: [[absorbed, escape, thermalised]] } = sunlightReference;
  const lifetime = 10 ** -6.2;
  // Direct spectral integrals at 60.5 µm from tools/fit-silicon-sunlight.py.
  for (const suns of [0.4, 1]) {
    const def = cell(0, null, suns, lifetime);
    const r = compile(def).solve();
    assert.ok(r.ok, r.reason);
    const b = budget(r, null, suns);
    for (const [row, reference, tolerance] of [
      ['incident', incident, 0.001], ['belowGap', belowGap, 0.001],
      ['absorbed', absorbed, 5], ['escape', escape, 5], ['thermalised', thermalised, 1],
    ]) {
      assert.ok(Math.abs(b[row] - suns * reference) <= suns * tolerance,
        `${suns} suns: ${row} ${b[row]} vs ${suns * reference} W/m²`);
    }
  }
});

test('demos/solar.html: thick silicon under sunlight approaches full-spectrum thermalisation', async () => {
  const { budget, cell, compile } = await pageTheory(text('solar.html'), ['budget', 'cell', 'compile']);
  const def = cell(0, null, 1, 10 ** -4.2);
  def.regions[1].length = 1e-3;
  const r = compile(def).solve();
  assert.ok(r.ok, r.reason);
  const b = budget(r, null, 1), reference = sunlightReference.optical[1][2];
  assert.ok(Math.abs(b.thermalised - reference) < 0.5, `1 mm base: thermalisation ${b.thermalised} vs ${reference} W/m²`);
});

test('demos/solar.html: J_sc follows the suns and V_oc rises kT/q ln(10) per decade', async () => {
  const { cell, compile, curve, GAS_CONSTANT, FARADAY, NA, operating } = await pageTheory(text('solar.html'),
    ['cell', 'compile', 'curve', 'GAS_CONSTANT', 'FARADAY', 'NA', 'operating']);
  const lifetime = 10 ** -6.2, dark = (await curve(compile(cell(0, 600, 0, lifetime)))).J;
  const decade = GAS_CONSTANT * 300 / FARADAY * Math.log(10);
  for (const low of [0.1, 0.3]) {
    const at = (suns) => operating(compile(cell(0, null, suns, lifetime)), null, suns, lifetime, dark);
    const dim = await at(low), bright = await at(10 * low);
    assert.ok(dim.Jsc > 0 && Math.abs(bright.Jsc / dim.Jsc / 10 - 1) < 0.005, `J_sc at ${low} and ${10 * low} suns: ${dim.Jsc}, ${bright.Jsc}`);
    assert.ok(Math.abs(bright.Voc - dim.Voc - decade) < 0.002, `V_oc at ${low} and ${10 * low} suns: ${dim.Voc}, ${bright.Voc}`);
    for (const op of [dim, bright]) {
      assert.ok(Math.abs(op.Jsc / op.theory - 1) < 0.003, `J_sc ${op.Jsc} vs collection theory's ${op.theory}`);
    }
  }
});

// "the same cell on a grid twice as fine, whose currents and charges must agree to 1%": at open
// circuit the finer grid's state is solved from the coarse one carried there, held at I = 0 as the
// coarse one is. (Until 5 Dec 2026 carry() lost the current drive and held the carried V, so the left
// current came out ~8e-3 A/m² where it is 0, read as a change of 1: a false FAIL, the solar port's report.)
test('demos/solar.html: check() at open circuit passes its grid item', async () => {
  const { curve, operating, cell, compile } = await pageTheory(text('solar.html'), ['curve', 'operating', 'cell', 'compile']);
  const { check } = await import('../src/kit.js');
  const lifetime = 10 ** -6.2, dark = (await curve(compile(cell(0, 400, 0, lifetime)))).J;
  const report = check((await operating(compile(cell(0, 600, 1, lifetime)), 600, 1, lifetime, dark)).oc);
  const grid = report.items.find((i) => i.name === 'grid');
  assert.equal(grid.ok, true, grid.summary);
});

test('demos/solar-starter.html: its checks hold, as the page says', async () => {
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(text('solar-starter.html').split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('// The page:')).replaceAll("'../src/", `'${pathToFileURL(join(root, 'src')).href}/`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  // (its Worker, as the page starts it: a Node thread serving driftlet/worker stands in for the browser's)
  const { nodeWorker } = await import('./worker-fixtures.js');
  const had = Object.getOwnPropertyDescriptor(globalThis, 'Worker');
  globalThis.Worker = function Worker() { return nodeWorker(); };
  let page, darkCell, dark;
  try {
    page = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { cell, curve, atCurrent, compileInWorker, volts };`).toString('base64')}`);
    // (the dark cell as the page's first show() makes it)
    darkCell = await page.compileInWorker(page.cell(0));
    dark = await page.curve(darkCell);
  } finally {
    if (had) Object.defineProperty(globalThis, 'Worker', had);
    else delete globalThis.Worker;
  }
  const { cell, curve, atCurrent, volts } = page;
  const voltageAt = async (dev, I) => (await atCurrent(dev, I)).terminals.right.V;
  try {
    // "At G = 50 ... J_sc = 23.99 mA/cm² and V_oc = 0.5583 V ... superposition ... 0.5586 V, 0.3 mV away"
    const lit = await darkCell.edit({ 'light/sun': cell(50).light.sun }), light = await curve(lit), Jsc = light.y[0];
    // (the curve is the current delivered, out of the p contact, and its axis says so)
    assert.equal(light.ylabel, 'current out of right (mA/cm²)');
    assert.deepEqual(light.x, volts);
    const Voc = await voltageAt(lit, 0), superposed = await voltageAt(darkCell, Jsc * 10);
    assert.equal(Jsc.toFixed(2), '23.99');
    assert.equal(Voc.toFixed(4), '0.5583');
    assert.equal(superposed.toFixed(4), '0.5586');
    // (the lit cell an edit of the dark one, as the page makes it: the same numbers as compiling it lit)
    const { compile } = await import('../src/index.js');
    assert.equal((await curve(compile(cell(50)))).y[0], Jsc);
    // "the curves part by a few tenths of a percent near the maximum-power point" (2.0e-3 here)
    const P = volts.map((V, k) => V * light.y[k]), k = P.indexOf(Math.max(...P));
    assert.ok(Math.abs((dark.y[k] + Jsc) / light.y[k] - 1) < 5e-3, `at ${volts[k]} V: ${(dark.y[k] + Jsc) / light.y[k] - 1}`);
    // "J_sc is 49% of the F·G·(101 µm) the light makes"
    assert.equal(Math.round(((Jsc * 10) / (96485.33212 * 50 * 101e-6)) * 100), 49);
    // the slider's ends solve, the readout's numbers each a number
    for (const G of [5, 100]) {
      const c = await darkCell.edit({ 'light/sun': cell(G).light.sun }), J = await curve(c);
      assert.ok(J.y.every(Number.isFinite) && J.y[0] > 0 && Number.isFinite(await voltageAt(c, 0)), `G ${G}`);
      const top = Number(/ylim: \[-5, (\d+)\]/.exec(script)[1]);
      assert.ok(Math.max(...J.y) < top, `G ${G}: the curve reaches ${Math.max(...J.y)} mA/cm², its axis ${top}`);
      c.release();
    }
  } finally {
    darkCell.close();
  }
});

test("demos/hbt.html: the base transit time is Kroemer's, as the page says", async () => {
  const { sweep, solved, transit, Dn, NA, tauN, hbt, grades, layers, gradings } = await pageTheory(text('hbt.html'), ['sweep', 'solved', 'transit', 'Dn', 'NA', 'tauN', 'hbt', 'grades', 'layers', 'gradings']);
  for (const VBE of [0.95, 1.1, 1.25]) {
    const pts = (await sweep(VBE)).points;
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
  const { compile } = await import(pathToFileURL(join(root, 'src/index.js')).href);
  const dev = compile(hbt(0.08, 1.1)), edited = dev.edit(Object.fromEntries(Object.entries(grades(-0.12)).map(([name, g]) => [`regions/${name}/grade`, g])));
  const warm = edited.solve({ from: edited.carry(dev.solve()) });
  assert.ok(warm.ok, warm.reason);
  assert.ok(Math.abs(transit(warm).tau / transit(solved(-0.12, 1.1)).tau - 1) < 1e-6, 'an edited grading is the same device as one defined at it');
  assert.deepEqual(layers.map((l) => l[0]), compile(hbt(0, 1)).definition.regions.map((r) => r.name));
  // "The emitter's electrons are not (… 0.66 of Al0.3GaAs's effective density of states, and the
  // subcollector's 0.64 of GaAs's), and the simulation says so: there Boltzmann's density is 1.2 times
  // Fermi–Dirac's. The base … is within them."
  const said = solved(0.08, 1.1).warnings.filter((w) => w.code === 'statistics.degenerate');
  assert.deepEqual(said.map((w) => /region '([^']+)'/.exec(w.detail)[1]), ['emitter', 'emitter grade', 'subcollector']);
  assert.deepEqual(said.filter((w) => /'(emitter|subcollector)':/.test(w.detail)).map((w) => [/reaches ([\d.]+)/.exec(w.detail)[1], /is ([\d.]+) times/.exec(w.detail)[1]]), [['0.662', '1.21'], ['0.638', '1.20']]);
});

test('demos/mos.html: the C–V curves against the ideal ones, where the inversion layer stops keeping up, and the anchoring of φ, as the page says', async () => {
  const { mos, sweep, corner, at, VS, Cox, units, FARADAY } = await pageTheory(text('mos.html'), ['mos', 'sweep', 'corner', 'at', 'VS', 'Cox', 'units', 'FARADAY']);
  const { compile } = await import(pathToFileURL(join(root, 'src/index.js')).href);
  const { semiconductor } = await import(pathToFileURL(join(root, 'src/kit.js')).href);
  const NA = units.perCm3(1e17), table = await sweep(NA, 1e-6);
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
  // the corner over the lifetime slider, at 1 V: tenfold a decade to 0.1 µs, then flattening onto what diffusion
  // from the back contact gives, 5 mHz through this half micron of silicon and 0.4 through 5 µm
  says(text('mos.html'), "Shorter lifetimes move it up, tenfold per decade of τ below about 0.1 µs. At long ones, or with no generation at all (the slider's top end), the electrons can only diffuse in from the back contact: a few millihertz through this half micron of silicon, 0.4 mHz through 5 µm.");
  const at1 = [];
  for (const tau of [1e-9, 1e-8, 1e-7, 1e-5, 0]) at1.push(corner(await sweep(NA, tau), 1));
  const [f9, f8, f7, f5, none] = at1;
  assert.ok([f9 / f8, f8 / f7].every((r) => r > 8 && r < 12) && f7 / strong < 8, `τ 1, 10, 100 ns: ${[f9, f8, f7]} Hz, 1 µs: ${strong} Hz`);
  assert.ok(none > 4e-3 && none < 6e-3 && f5 / none < 1.5, `τ 10 µs: ${f5} Hz, no generation: ${none} Hz`);
  const thick = mos(NA, 0), cornerOf = (def) => {
    const d = compile({ ...def, regions: [{ ...def.regions[0], length: 5e-6 }, ...def.regions.slice(1)] }), f = Array.from({ length: 61 }, (_, k) => 10 ** (-5 + k / 15));
    let r = d.solve();
    for (const V of [0.25, 0.5, 0.75, 1]) r = d.solve({ from: r, V: { right: V } });
    const C = d.impedance({ from: r, f }).Z.im.map((z, k) => -1 / (2 * Math.PI * f[k] * z));
    return f[C.findIndex((c) => c < (C[0] + C.at(-1)) / 2)];
  };
  const deep = cornerOf(thick);
  assert.ok(deep > 3e-4 && deep < 5.5e-4, `5 µm of silicon, no generation: ${deep} Hz`);
  // Boltzmann's overcount, as driftlet's own warning has it: 1.3 times at the page's start, 2.4 at the gate's ends
  says(text('mos.html'), "Its Boltzmann statistics overcount the carriers packed at the surface, as driftlet warns above the plots: 1.3 times at the start, 2.4 at the gate's ends.");
  {
    const d = compile(mos(NA, 1e-6)), over = [0.8, -3, 2].map((V) => {
      let r = d.solve();
      for (let k = 1; k <= 8; k++) r = d.solve({ from: r, V: { right: (V * k) / 8 } });
      const m = r.warnings.find((w) => w.code === 'statistics.degenerate')?.message ?? '';
      return [Number(/count ([\d.]+) times too many/.exec(m)?.[1]), Number(/off by ([\d.]+) mV/.exec(m)?.[1])];
    });
    assert.deepEqual(over.map(([n]) => n), [1.3, 2.4, 2.4]);
    assert.ok(over.slice(1).every(([, mV]) => mV > 45 && mV < 60), `${over} mV`);
    assert.match((await runPage(text('mos.html'))).texts.Q, /driftlet warns: .* too dense for the Boltzmann statistics used there, which count 1\.3 times too many/);
  }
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
  // the depletion edge, where the holes fall to half the doping
  says(text('mos.html'), 'the holes take it at the depletion edge (~100 nm down at 10¹⁷ cm⁻³, three times that at 10¹⁶)');
  for (const [n, lo, hi] of [[1e17, 95, 115], [1e16, 290, 340]]) {
    const N = units.perCm3(n), r = compile(mos(N, 1e-6)).solve({ V: { right: 1.8 } }), end = r.x.findLastIndex((_, g) => r.region[g] === 0);
    const edge = 1e9 * (r.x[end] - r.x[r.x.findIndex((_, g) => r.region[g] === 0 && r.c['h+'][g] < N / 2)]);
    assert.ok(edge > lo && edge < hi, `${n} cm⁻³: the edge ${edge} nm down`);
  }
  // "In inversion at low frequency the electrons take it all within a few nanometres of the surface"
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

test("demos/organic.html: J_sc against exciton diffusion, V_oc against detailed balance at the sliders' corners, and the shortfall the page explains, as the page says", async () => {
  const { operating, thickness, collected, cell, compile, units, FARADAY, PHI1 } = await pageTheory(text('organic.html'), ['operating', 'thickness', 'collected', 'cell', 'compile', 'units', 'FARADAY', 'PHI1']);
  const P = (d, LX, light) => ({ d: units.nm(d), LX: units.nm(LX), light });
  // The readout's two checks, at the page's values and the sliders' corners (measured 6 Dec 2026: V_oc
  // within 5.8e-5 V of V_T ln(J_ph/J₀ + 1); J_sc within 3e-4 of the exciton theory at the page's values,
  // 5–9% under it at 5 nm and 150 nm, which the next part explains)
  for (const [d, LX, light] of [[20, 10, 1], [5, 3, 0.1], [5, 50, 3], [150, 3, 1], [150, 50, 3], [150, 50, 0.1], [20, 10, 3]]) {
    const op = await operating(P(d, LX, light)), at = `${d} nm, L ${LX} nm, ${light}×`;
    assert.ok(Math.abs(op.Voc - op.detailed) < 1e-4, `${at}: V_oc ${op.Voc} against detailed balance's ${op.detailed}`);
    assert.ok(op.Jsc < op.theory * (d === 20 ? 1.001 : 1) && op.Jsc > op.theory * 0.9, `${at}: J_sc ${op.Jsc} against the exciton theory's ${op.theory}`);
    if (d === 20) assert.ok(Math.abs(op.Jsc / op.theory - 1) < 1e-3, `${at}: J_sc ${op.Jsc} on the exciton theory's ${op.theory}`);
    assert.ok(Math.abs(op.dark[0]) < 1e-9 * op.Jsc, `${at}: no current in the dark at 0 V (${op.dark[0]})`);
  }
  // "at 150 nm, a 50 nm diffusion length and three times the light ..., 4.98 mA/cm² against 5.45"
  const quoted = await operating(P(150, 50, 3));
  assert.equal(quoted.Jsc.toFixed(2), '4.98');
  assert.equal(quoted.theory.toFixed(2), '5.45');
  // The thickness plot: on the curve from 10 to 80 nm (within 0.45%), "at 5 nm, and from about 100 nm,
  // the points fall a few percent under the curve" (4.8–6.4% at 5 and 150 nm, 0.4–1% at 100).
  for (const LX of [3, 10, 50]) {
    const t = await thickness(units.nm(LX));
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
  const { loopRun, advance, rows, hysteresis, ionmonger, jobs, work, refs, held, cell, N0, dev } = await pageTheory(text('perovskite.html'), ['loopRun', 'advance', 'rows', 'hysteresis', 'ionmonger', 'jobs', 'work', 'refs', 'held', 'cell', 'N0', 'dev']);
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
  const reference = (rate) => readFileSync(join(root, 'test', 'fixtures', 'ionmonger', `full_${rate}.csv`), 'utf8').trim().split('\n').map((l) => l.split(',').map(Number));
  // the steady vacancies at the TiO₂ and at the spiro: level at 0.90 V, the contacts' Fermi levels apart (the built-in
  // voltage, from the doped layers' own levels), piled at the TiO₂ above it and at the spiro below; and held at 1.2 V,
  // the field left in the perovskite's middle is nothing beside (1.2 − 0.9 V)/400 nm
  says(text('perovskite.html'), "Held at 1.2 V, beyond the cell's built-in voltage (0.9 V, the step between the two contacts' Fermi levels), the field would point backwards, and the vacancies pile up at the TiO₂ until they cancel it.");
  {
    const g = held.x.map((_, k) => k).filter((k) => held.region[k] === 1), ends = (s) => [s.c['V+'][g[0]] / N0, s.c['V+'][g.at(-1)] / N0];
    const flat = dev.solve({ from: held, V: { right: 0.9 } }), low = dev.solve({ from: flat, V: { right: 0 } });
    assert.ok(ends(held)[0] > 3 && ends(held)[1] < 0.2, `1.2 V: ${ends(held)} N₀`);
    assert.ok(ends(flat).every((c) => Math.abs(c - 1) < 0.01), `0.9 V: ${ends(flat)} N₀`);
    assert.ok(ends(low)[0] < 0.6 && ends(low)[1] > 1.6, `0 V: ${ends(low)} N₀`);
    const [a, b] = [0.3, 0.7].map((f) => g.find((k) => held.x[k] >= held.x[g[0]] + f * (held.x[g.at(-1)] - held.x[g[0]])));
    assert.ok(Math.abs((held.phi[b] - held.phi[a]) / (held.x[b] - held.x[a])) < 0.05 * (0.3 / 400e-9), `the field at 1.2 V: ${(held.phi[b] - held.phi[a]) / (held.x[b] - held.x[a])} V/m`);
  }
  // "agreeing to a few parts in 10⁴ in the hysteresis index and within half a millivolt along the whole
  // loop" (the suite's, test/perovskite.test.js, under advance's promise: 2.9e-4 and 0.31 mV; here the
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
  // the best power each curve shows (mW/cm²): the steady one's is the cell's, the frozen scan's flatters it
  says(text('perovskite.html'), "The dashed one is the cell's true performance: a scan too fast to show a loop flatters it, at 21.7 mW/cm² against 20.1.");
  const best = ({ V, J }) => Math.max(...V.map((v, k) => v * J[k])).toFixed(1);
  assert.deepEqual([best(refs.frozen), best(refs.steady)], ['21.7', '20.1']);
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
