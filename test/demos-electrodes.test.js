// Theory tests for electrode voltammetry, transport and impedance demo pages: randles, rde, mott-schottky, redox, steps.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { root } from '../tools/repo.js';
import { pageTheory, says } from '../tools/demo-page.js';

const demos = join(root, 'demos');
const text = (f) => readFileSync(join(demos, f), 'utf8');

test('demos/randles.html: the Randles circuit, from the physics, is the simulated spectrum, as the page says', async () => {
  const { atRest, randles, fs } = await pageTheory(text('randles.html'), ['atRest', 'randles', 'fs']);
  // "under 1% across these controls" (the corners of the sliders, and the middle)
  for (const p of [{ k0: 1, salt: 10, L: 3.2e-6 }, { k0: 1, salt: 10, L: 316e-6 }, { k0: 1e-4, salt: 1000, L: 316e-6 }, { k0: 1e-4, salt: 10, L: 3.2e-6 }, { k0: 1e-2, salt: 100, L: 17.8e-6 }]) {
    const { dev, rest } = await atRest(p), th = randles(p), { Z } = dev.impedance({ from: rest, terminal: 'left', f: fs });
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
  // at √(1 + R_ct/R_s)/(2πR_ctC_dl), near 1 kHz"; "the corner ... 37 Hz"
  const th = randles({ k0: 0.01, salt: 100, L: 10 ** 1.75 * 1e-6 }), ft = Array.from({ length: 4001 }, (_, k) => 10 ** (-2 + k / 500)), z = ft.map(th.Z);
  const fRC = 1 / (2 * Math.PI * th.Rct * th.Cdl);
  let dip = null;
  for (let k = 1; k < z.length - 1; k++) if (ft[k] < fRC && -z[k].im < -z[k - 1].im && -z[k].im < -z[k + 1].im) dip = z[k];
  const ph = z.map((w) => -Math.atan2(w.im, w.re)), peak = ft[ph.indexOf(Math.max(...ph.slice(1000)))];
  says(text('randles.html'), 'sits at √(1 + Rct/Rs)/(2πRctCdl), near 1 kHz');
  const phasePeak = (Rs, Rct, C) => Math.sqrt(1 + Rct / Rs) / (2 * Math.PI * Rct * C), formula = phasePeak(th.Rs, th.Rct, th.Cdl);
  // (the formula itself, on R_s + R_ct‖C alone, where the two resistances are equal as where R_s is small)
  for (const q of [1e-3, 1, 10]) {
    const lag = (f) => { const a = 2 * Math.PI * f * th.Rct * th.Cdl, d = 1 + a * a; return Math.atan2((th.Rct * a) / d, q * th.Rct + th.Rct / d); };
    const fs2 = Array.from({ length: 6001 }, (_, k) => 10 ** (-1 + k / 1000)), best = fs2.reduce((a, f) => (lag(f) > lag(a) ? f : a));
    assert.ok(Math.abs(best / phasePeak(q * th.Rct, th.Rct, th.Cdl) - 1) < 5e-3, `R_s/R_ct ${q}: the phase peaks at ${best} Hz, the formula ${phasePeak(q * th.Rct, th.Rct, th.Cdl)}`);
  }
  assert.ok(Math.abs(dip.re / (th.Rs + th.Rct) - 1.11) < 0.02 && Math.abs(peak / formula - 1) < 0.02 && peak > 800 && peak < 1500 && Math.abs(fRC - 37) < 1, `${dip.re / (th.Rs + th.Rct)}, ${peak} against ${formula}, ${fRC}`);
});

test('demos/rde.html: the Koutecký–Levich and Tafel analysis gives back k⁰ and α, as the page says', async () => {
  const { sweep, theory, kinetic, rpms, Es, E0, Do, Dr, nu } = await pageTheory(text('rde.html'), ['sweep', 'theory', 'kinetic', 'rpms', 'Es', 'E0', 'Do', 'Dr', 'nu']);
  for (const k0 of [1e-4, 1e-2, 0.3]) {
    const run = await sweep(k0);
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
  assert.equal((await sweep(1)).used.length, 0);
  const errs = (run, k0) => run.kl.filter((p) => p.E < E0 - 0.02).map((p) => [kinetic(p.E, k0) / run.plateau.at(-1), Math.abs(1 / p.a / kinetic(p.E, k0) - 1)]);
  const near = (rows, q0) => rows.reduce((best, r) => (Math.abs(Math.log(r[0] / q0)) < Math.abs(Math.log(best[0] / q0)) ? r : best))[1];
  const clean = errs(await sweep(1), 1);
  assert.ok(Math.max(...clean.map((r) => r[0])) > 1000 && clean.every(([, e]) => e < 7e-4), JSON.stringify(clean));
  // over many draws of the noise: "an intercept scatters by about 10% at ten times the plateau, and by its own
  // size or more at a hundred"; "k⁰ comes back within about 1% for a slow electrode, 4% at 0.01 cm/s and 12% at
  // 0.03 cm/s (medians over draws), where a third of the draws leave fewer than the three potentials"
  const draws = async (k0, n) => { const runs = []; for (let k = 0; k < n; k++) runs.push(await sweep(k0, 0.005, k + 1)); return runs; };
  const median = (a) => [...a].sort((x, y) => x - y)[Math.floor(a.length / 2)];
  const rms = (a) => Math.sqrt(a.reduce((t, x) => t + x * x, 0) / a.length);
  const at01 = await draws(0.1, 16), scatter = (lo, hi) => rms(at01.flatMap((run) => errs(run, 0.1).filter(([q]) => q > lo && q < hi).map(([, e]) => e)));
  assert.ok(scatter(8, 12) > 0.05 && scatter(8, 12) < 0.2 && scatter(80, 120) > 1, `${scatter(8, 12)}, ${scatter(80, 120)}`);
  for (const [k0, within] of [[1e-3, 0.012], [1e-2, 0.025], [0.1, 0.06]]) {
    const back = median((k0 === 0.1 ? at01 : await draws(k0, 16)).map((run) => Math.abs(run.back.k0 / k0 - 1)));
    assert.ok(back < within && back > within / 4, `k⁰ ${k0} with noise: median ${back}`);
  }
  const fast = await draws(0.316, 18), fits = fast.filter((run) => run.back);
  assert.ok(fits.length < 16 && fits.length > 6 && Math.abs(median(fits.map((run) => Math.abs(run.back.k0 / 0.316 - 1))) - 0.12) < 0.08, `${fits.length} fits`);
  // "about 3% above a real disk at this Schmidt number (Newman's correction)"; "1.19 times ... a real disk's would be 1.12"
  const sc = nu / Do, newman = 1 + 0.298 * Math.cbrt(1 / sc) + 0.14514 * Math.cbrt(1 / (sc * sc));
  assert.ok(Math.abs(newman - 1.03) < 0.005 && Math.abs(Dr / Do - 1.19) < 0.005 && Math.abs(Math.cbrt((Dr / Do) * (Dr / Do)) - 1.12) < 0.005, `${newman}, ${Dr / Do}`);
});

test('demos/mott-schottky.html: the capacitance against Poisson–Boltzmann, both readings against the cell, and the fits, as the page says', async () => {
  const { compile, units } = await import('../src/index.js');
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
    for (const q of await measure(dev, [100])) {
      if (q.E < th.Vfb - 0.2 || (holes === 'equilibrium' && q.E > th.Einv - 0.15)) continue;
      assert.ok(Math.abs(reading(q.Z[0], 100, 'series') / th.C(q.E) - 1) < 5e-3, `${nd}, ${c}, ${holes} at ${q.E}: ${reading(q.Z[0], 100, 'series')} vs ${th.C(q.E)}`);
    }
    // both readings of Z, 100 Hz to 10 MHz, against the cell's circuit (the solution's ε/L across its R), in depletion
    for (const E of [th.Vfb + 0.15, th.Vfb + 0.45]) {
      const [h] = await measure(dev, fd, [E]);
      h.Z.forEach((z, k) => {
        for (const how of ['series', 'parallel']) assert.ok(Math.abs(reading(z, fd[k], how) / reading(th.Z(fd[k], E), fd[k], how) - 1) < 3e-3, `${nd}, ${c}, ${E}, ${fd[k]} Hz, ${how}`);
      });
    }
  }
  // (−0.1858 V on 2.0's silicon, Green's N_c; 1.x's was −0.1863: "about −0.19 V" either way)
  assert.ok(Math.abs(theory({ N: units.perCm3(1e16), c: 100 }).Vfb + 0.1858) < 1e-4);
  // the fits (1 kHz, in series): from 0.1 V above the flat band about 1% high and 2–4 mV low; from 0.3 V
  // above (the default, +0.1 to +0.5 V at 10¹⁶ cm⁻³), within 0.2% and 0.4 mV, as the theory's own points fit
  const p = { N: units.perCm3(1e16), c: 100 }, th = theory(p), devP = compile(cell(p));
  const sim = (await measure(devP, [1e3])).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e3, 'series') ** 2 }));
  const near = fit(sim, -0.1, 0.3), dflt = fit(sim, 0.1, 0.5), own = fit(sim.map((q) => ({ E: q.E, y: 1 / th.C(q.E) ** 2 })), 0.1, 0.5);
  assert.ok(near.N / p.N - 1 > 0.005 && near.N / p.N - 1 < 0.012 && near.Vfb - th.Vfb < -0.002 && near.Vfb - th.Vfb > -0.004, `near: ${near.N / p.N - 1}, ${near.Vfb - th.Vfb}`);
  assert.ok(Math.abs(dflt.N / p.N - 1) < 2e-3 && Math.abs(dflt.Vfb - th.Vfb) < 4e-4 && Math.abs(dflt.N / own.N - 1) < 5e-4, `default: ${dflt.N / p.N - 1}, ${dflt.Vfb - th.Vfb}`);
  // across accumulation, far off
  assert.ok(fit(sim, -0.45, 0.1).N / p.N - 1 > 0.5);
  // read in parallel at 1 MHz: the slope nearly right, the flat band 31 mV low (1/C_p² = 1/C² + 2(ωR)² + …)
  const par = fit((await measure(devP, [1e6])).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e6, 'parallel') ** 2 })), 0.1, 0.5);
  assert.ok(Math.abs(par.N / p.N - 1) < 2e-3 && Math.abs(par.Vfb - th.Vfb + 0.031) < 1.5e-3, `parallel: ${par.N / p.N - 1}, ${par.Vfb - th.Vfb}`);
  // heavily doped in 1 mM: 8% of E − E_fb in the solution at +0.3 V (3.5% of a change), the doping 2–3% high
  // and the flat band a few mV low; read in series at 100 kHz, C down by about a third; read in parallel there, the line turns over
  const hp = { N: units.perCm3(1e18), c: 1 }, hth = theory(hp), devH = compile(cell(hp));
  assert.ok(Math.abs((hth.split(0.3).yw * 0.025693) / (0.3 - hth.Vfb) - 0.083) < 0.003 && Math.abs(hth.C(0.3) / hth.Cw(0.3) - 0.035) < 0.002);
  const hs = (await measure(devH, [1e3])).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e3, 'series') ** 2 }));
  for (const [a, b] of [[0.1, 0.5], [hth.Vfb + 0.1, hth.Vfb + 0.5]]) {
    const hf = fit(hs, Math.round(a * 20) / 20, Math.round(b * 20) / 20);
    assert.ok(hf.N / hp.N - 1 > 0.02 && hf.N / hp.N - 1 < 0.035 && hf.Vfb - hth.Vfb < -0.001 && hf.Vfb - hth.Vfb > -0.007, `1e18: ${hf.N / hp.N - 1}, ${hf.Vfb - hth.Vfb}`);
  }
  const [at] = (await measure(devH, [1e5], [0.3])), fall = reading(at.Z[0], 1e5, 'series') / hth.C(0.3);
  assert.ok(fall > 0.62 && fall < 0.72, `series at 100 kHz: ${fall}`);
  assert.ok(fit((await measure(devH, [1e5])).map((q) => ({ E: q.E, y: 1 / reading(q.Z[0], 1e5, 'parallel') ** 2 })), 0.1, 0.5).slope < 0);
  // holes: none made, the line goes on straight past where inversion would begin (deep depletion); in
  // equilibrium, the simulated 1/C² goes flat (the holes can't follow), where the theory's falls toward 0
  const deep = (await measure(devP, [1e3], [th.Einv + 0.1, th.Einv + 0.4])).map((q) => 1 / reading(q.Z[0], 1e3, 'series') ** 2);
  assert.ok(Math.abs(deep[0] / (1 / th.C(th.Einv + 0.1) ** 2) - 1) < 5e-3 && deep[1] > 1.3 * deep[0], `deep depletion: ${deep}`);
  const ep = { ...p, holes: 'equilibrium' }, eth = theory(ep);
  const inv = (await measure(compile(cell(ep)), [1e3], [eth.Einv + 0.1, eth.Einv + 0.4])).map((q) => reading(q.Z[0], 1e3, 'series'));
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
  const { compile, FARADAY } = await import('../src/index.js'), { IONS } = await import('../src/kit.js');
  const rest = atRest(compile(electrode(1e-3, 10 ** 1.25 * 1e-6)));
  const charge = rest.electrodes['Pt|stagnant layer'].charge, E0 = (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY;
  assert.ok(charge === 0 && Math.abs(rest.terminals.left.V - E0) < 1e-12, `at rest: the face's charge ${charge} C/m², E ${rest.terminals.left.V} against E° ${E0}`);
  // within 1% of the peak current, at the controls' corners and the review's worst setting (the rest is migration)
  for (const [v, L, k0] of [[1e-3, 10 ** 0.5, 1e-6], [0.1, 1000, 10], [10, 10 ** 1.25, 1e-3], [10, 1000, 10], [0.1, 10 ** 1.25, 1e-3], [1e-2, 10 ** 2.25, 10]]) {
    const g = gap(v, k0, L * 1e-6);
    assert.ok(g.worst < 1.1e-2, `${v} V/s, ${L} µm, k0 ${k0}: ${g.worst}`);
  }
  // a thick layer with slow kinetics still drifts at the tenth cycle: compared cycle for cycle
  assert.ok(gap(1, 1e-5, 10 ** 2.25 * 1e-6, undefined, 10).worst < 1e-2);
  // with a tenth of the iron, a tenth of the gap at a slow scan: it's migration; at a fast one the
  // simulation's own resolution is left, up to 0.3%
  assert.ok(gap(0.1, 1e-3, 10 ** 1.25 * 1e-6, ironBulk(0.5)).worst < 1.5e-3);
  assert.ok(gap(10, 10, 10 ** 1.25 * 1e-6, ironBulk(0.5)).worst < 3.5e-3);
  // the separation by Nicholson's ψ: 57.5 mV reversible, 57.8, 59.9 and 80 at k⁰ 10, 1, 0.1 (0.1 V/s, no
  // ohmic drop), the same at 10 V/s with ten times the k⁰; 60 mV through 1 mm's ohmic drop at k⁰ 10
  const sep = (v, k0, iR = false) => {
    const p = peaks(cvTheory({ v, k0, L: 1e-3, iR }));
    return p.peaked ? 1000 * (p.Ea - p.Ec) : NaN;
  };
  for (const [k0, want] of [[1000, 57.5], [10, 57.8], [1, 59.9], [0.1, 80]]) assert.ok(Math.abs(sep(0.1, k0) - want) < 0.2, `k0 ${k0}: ${sep(0.1, k0)}`);
  assert.ok(Math.abs(sep(10, 1) - sep(0.1, 0.1)) < 0.05 && Math.abs(sep(0.1, 10, true) - 60.3) < 0.3);
  says(text('redox.html'), 'through 1 mm at 0.1 V/s those three read 60, 62 and 82 mV, and at 10 V/s, where the peak current is ten times larger, k⁰ = 10 reads 84.');
  for (const [v, k0, want] of [[0.1, 10, 60], [0.1, 1, 62], [0.1, 0.1, 82], [10, 10, 84]]) assert.ok(Math.abs(sep(v, k0, true) - want) < 0.5, `${v} V/s, k0 ${k0}: ${sep(v, k0, true)}`);
  // the page draws as "this cycle" only the cycle its theory is for: here 2.25 cycles in, each point within 1% of
  // the dashed line's current at its time, where the last whole period would set the second cycle's end against the third's
  {
    const { runPage, recordingPlot } = await import('../tools/demo-page.js'), { series } = (await runPage(text('redox.html'), { query: 't=45', plot: recordingPlot, settle: 200 })).charts.cv;
    const [mine, th] = ['this cycle', 'theory, this cycle (no migration)'].map((l) => series.find((s) => s.label === l)), up = mine.x.slice(1);
    assert.ok(up.length > 200 && up.every((E, k) => E >= mine.x[k] - 1e-6), `this cycle: from ${mine.x[0]} to ${mine.x.at(-1)} V, only up by a quarter cycle`);
    const top = Math.max(...th.y.map(Math.abs));
    mine.x.forEach((E, k) => { const j = th.x.findIndex((x) => x >= E); if (k > 5 && j > 0) assert.ok(Math.abs(mine.y[k] - th.y[j]) < 0.015 * top, `${E} V: ${mine.y[k]} against ${th.y[j]}`); });
  }
  // in acid, at platinum's measured rate (k° 5e-3 cm/s, as docs/templates.md has it)
  assert.ok(ironBulk(5)['H+'] === 500 && /id="k0"[^>]*value="-1\.3"/.test(text('redox.html')));
  const still = gap(0.1, 10, 1e-3);
  assert.ok(Math.abs(1000 * (still.sim.Ea - still.sim.Ec) - 1000 * (still.th.Ea - still.th.Ec)) < 1.5);
  // √v: at 1 mm, I_p/√v holds within 4% from 0.01 to 1 V/s with fast kinetics (k⁰ 10), and has fallen by a fifth by
  // 10 V/s as slower ones (0.1) lag; at 10 µm the current is the same at 1 mV/s and 0.1 V/s
  says(text('redox.html'), 'In a still solution the peak currents grow as √v while the kinetics keep up, and fall short of it as they lag at faster scans; in a thin, stirred layer the current stops depending on v.');
  const Ia = (v, k0, L) => peaks(cvTheory({ v, k0, L, steps: 8000 })).Ia, per = (v, k0) => Ia(v, k0, 1e-3) / Math.sqrt(v);
  for (const v of [0.1, 1]) assert.ok(Math.abs(per(v, 10) / per(0.01, 10) - 1) < 0.04, `k0 10: I_p/√v ${per(v, 10)} at ${v} V/s, ${per(0.01, 10)} at 0.01`);
  assert.ok(per(1, 0.1) < 0.9 * per(0.01, 0.1) && per(10, 0.1) < 0.8 * per(0.01, 0.1) && per(10, 0.1) > 0.6 * per(0.01, 0.1), `k0 0.1: ${[0.01, 1, 10].map((v) => per(v, 0.1))}`);
  for (const k0 of [10, 1e-3]) assert.ok(Math.abs(Ia(0.1, k0, 1e-5) / Ia(1e-3, k0, 1e-5) - 1) < 5e-3, `10 µm, k0 ${k0}: ${Ia(1e-3, k0, 1e-5)}, ${Ia(0.1, k0, 1e-5)}`);
  // the page opens on peaks (the duck), some 100 mV apart, not on a levelled wave
  const set = (id) => 10 ** Number(new RegExp(`id="${id}"[^>]*value="([^"]*)"`).exec(text('redox.html'))[1]);
  const open = peaks(cvTheory({ v: set('rate'), k0: set('k0'), L: 1e-6 * set('L') }));
  assert.ok(open.shape === 'peaks' && Math.abs(1000 * (open.Ea - open.Ec) - 100.5) < 2, `at the start: ${open.shape}, ${1000 * (open.Ea - open.Ec)} mV`);
  // the wave's shape: levelled off (a thin layer), still rising (slow kinetics), or peaked
  assert.equal(peaks(cvTheory({ v: 0.1, k0: 1e-3, L: 10 ** 1.25 * 1e-6 })).shape, 'level');
  assert.equal(peaks(cvTheory({ v: 0.1, k0: 1e-6, L: 10 ** 0.5 * 1e-6 })).shape, 'rising');
  assert.equal(still.th.shape, 'peaks');
});

test("demos/steps.html: Cottrell's and Sand's theory is the simulation's, as the page says", async () => {
  const { compile } = await import('../src/index.js');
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
    // (the reason names the Fe³⁺ run out at the face)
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
