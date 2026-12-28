// Theory tests for cell and nerve demo pages: cell, myelin, axon, propagation.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { root } from '../tools/repo.js';
import { pageTheory, runPage, says } from '../tools/demo-page.js';

const demos = join(root, 'demos');
const text = (f) => readFileSync(join(demos, f), 'utf8');

test('demos/cell.html: Mullins–Noda and Cl⁻ at Nernst at the sliders\' corners, the pump below its static head, and the run-down to Donnan, as the page says', async () => {
  const { compile } = await import('../src/index.js');
  const { check } = await import('../src/kit.js');
  const { cell, read, nernst, mullinsNoda, donnan, stopPump, rundown, face, pump, VT, halfway, lasts } = await pageTheory(text('cell.html'), ['cell', 'read', 'nernst', 'mullinsNoda', 'donnan', 'stopPump', 'rundown', 'face', 'pump', 'VT', 'halfway', 'lasts']);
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
  // each step's sign: cations leak down it (K⁺ out, its step up into the cell; Na⁺ in); and the start's numbers: Na⁺'s
  // nine times K⁺'s, the leaks (the pump's, the other way) 3 : 2, the permeabilities 25 : 1
  says(text('cell.html'), "a step's sign says which way that ion leaks (cations down it, anions up), and its size how hard it's pushed, not how fast it goes: at the start Na⁺'s step is nine times K⁺'s and its leak only 1.5 times, its permeability being 25 times less.", "Inside are 142 mM of anions that can't cross (proteins, phosphates, A⁻); outside, 40 mM.");
  for (const p of states) {
    const { Vm, o, i } = read(compile(cell(p)).solve()), na = Vm - nernst('Na+', o, i), k = Vm - nernst('K+', o, i);
    assert.ok(na < 0 && k > 0, `${JSON.stringify(p)}: steps ${na}, ${k} V`); // (so Na⁺ leaks in, K⁺ out, against the pump, forward above)
    if (p === states[0]) {
      const u = Vm / VT, ghk = (c0, c1) => (u * (c1 - c0 * Math.exp(-u))) / -Math.expm1(-u); // the flux out per P, Goldman–Hodgkin–Katz
      const leak = [-p.rNa * ghk(o['Na+'], i['Na+']), ghk(o['K+'], i['K+'])];
      assert.ok(Math.abs(-na / k - 9.3) < 0.2 && Math.abs(leak[0] / leak[1] - 1.5) < 0.02 && Math.abs(1 / p.rNa - 25) < 0.2, `steps ${na}, ${k} V; leaks ${leak}`);
      assert.ok(Math.abs(i['A-'] - 142) < 0.01 && Math.abs(o['Na+'] + o['K+'] - o['Cl-'] - 40) < 0.01, `${i['A-']} mM inside, ${o['Na+'] + o['K+'] - o['Cl-']} outside`);
    }
  }
  // "the pump's vmax is 1.4 × 10⁻⁷ mol/(m²·s), about 840 pumps per µm² at 100 cycles a second"
  assert.ok(pump(50e3).saturating.vmax === 1.4e-7 && Math.abs((1.4e-7 * 6.02214076e23 * 1e-12) / 100 - 843) < 1);
  // the kit's checks on the steady state pass: the ledgers, the power the ATP brings, the finer grid
  const rest = compile(cell(states[0])).solve(), report = check(rest);
  assert.ok(report.ok && ['balance', 'power', 'grid'].every((n) => report.items.find((it) => it.name === n)?.ok === true), report.text);
  // the first second: up by the pump's own current's worth, "never more than V_T ln(3/2), 10.8 mV"
  says(text('cell.html'), 'never more than 11 mV here', 'VT ln(3/2) = 10.8 mV is the most its own current can be worth');
  assert.ok(Math.abs(1000 * VT * Math.log(1.5) - 10.8) < 0.05);
  const jumps = states.map((p) => {
    const r = stopPump(p), second = read(rundown(r, 1));
    return second.Vm - read(r.steady).Vm;
  });
  assert.ok(jumps.every((j) => j > 0 && j < VT * Math.log(1.5)) && Math.abs(jumps[0] - 3.95e-3) < 1e-4, `${jumps}`);
  // the first cell and the one a third as leaky: halfway in 50 minutes and in 2.4 hours, its K⁺ enough for 67
  // minutes and 3.2 hours at the leak it rests at, and Donnan's V_m the same
  const [first, tight] = [states[0], { ...states[0], rNa: states[0].rNa * 10 ** -0.5 }].map((p) => {
    const r = stopPump(p), { o, i } = read(r.steady), s = rundown(r, 8 * 3600), { t, probes } = s.trace, dn = donnan(o, i['A-']).Vm;
    return { half: halfway({ t, V: t.map((_, k) => probes[1][k] - probes[0][k]) }, dn), lasts: lasts(r.steady), dn };
  });
  assert.ok(Math.abs(60 * first.half - 50.1) < 0.1 && Math.abs(tight.half - 2.4) < 0.05 && Math.abs(60 * first.lasts - 67) < 0.5 && Math.abs(tight.lasts - 3.2) < 0.05 && Math.abs(first.dn - tight.dn) < 1e-6, JSON.stringify([first, tight]));
  // and the page says so when its run ends, beside the guess
  const { texts, errors } = await runPage(text('cell.html'), { query: 't=480&guess=-13,-5' });
  assert.deepEqual(errors, []);
  assert.match(texts.what, /^In the first second the voltage went from −73\.4 mV to −69\.5 mV: .* An hour later it was at −34\.1 mV \(you had −58\.3 mV\), and after 8 hours at −10\.0 mV, where it stays\. Getting halfway there took 50 minutes\.$/);
  assert.match(texts.hours, /held 138 mM of K⁺, .* in 67 minutes\.$/);
  // the pump stopped: over hours, to Donnan equilibrium, the dashed line: still 24 mV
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
  // with part of the K⁺ channels, no rest: at no stimulus and 6.3 °C, the page's equations fire over and over from three
  // quarters down to a tenth, and not at 80% and up, nor at 5 and 0 (−8 mV with none); the device does at 75% and
  // doesn't at 80%; Hodgkin and Huxley's own linear ones do at 60% and not at 65%
  says(text('axon.html'), "Leave three quarters of the K⁺ channels or fewer and the membrane loses its rest: at 6.3 °C it fires over and over with no stimulus at all. Hodgkin and Huxley's own equations do too, from about 60% down. Leave almost none and it sticks depolarized (near −8 mV with none, where the Na⁺ channels' window current meets the Cl⁻ leak).");
  const T = 273.15 + 6.3, quiet = (k) => ({ I: 0, period: 25e-3, T, na: 1, k, space: 'open' });
  const fires = (V) => V.reduce((c, v, j) => c + (j > V.length / 2 && V[j - 1] < -0.03 && v >= -0.03 ? 1 : 0), 0);
  for (const [k, on] of [[1, false], [0.8, false], [0.75, true], [0.5, true], [0.25, true], [0.1, true], [0.05, false], [0, false]]) {
    const { V } = hhODE(quiet(k), { t0: 0, V: -0.062, m: 0.06, h: 0.55, n: 0.34 }, 0.6, 1e-5), count = fires(V);
    assert.ok(on ? count >= 10 : count === 0, `K⁺ at ${100 * k}%, no stimulus: ${count} spikes in the last 300 ms, ${V.at(-1)} V`);
    if (k === 0) assert.ok(Math.abs(V.at(-1) + 0.008) < 1e-3, `no K⁺ channels: ${V.at(-1)} V`);
  }
  for (const [k, on] of [[0.8, false], [0.75, true]]) {
    const p = quiet(k), s = SPACES.open, dev = compile(axon(p)), r = run(dev, settle(dev, p), s.settle + 0.15, p, [{ x: s.x, quantity: 'phi', region: s.outside }, { x: s.x, quantity: 'phi', region: 'axoplasm' }]);
    const count = fires(Array.from(r.trace.probes[1], (v, j) => v - r.trace.probes[0][j]));
    assert.ok(on ? count >= 2 : count === 0, `the device, K⁺ at ${100 * k}%: ${count} spikes in the last 75 ms`);
  }
  const { channels, rateOf } = await pageTheory(text('axon.html'), ['channels', 'rateOf']), { gates } = channels(quiet(1));
  const linear = (k) => { // mV-free: V in volts, conductances in S/m² (120, 36, 0.3 mS/cm²), E_Na +50, E_K −77, E_L −54.387 mV, 1 µF/cm²
    const d = ([V, m, h, n]) => [-(1200 * m * m * m * h * (V - 0.05) + 360 * k * n * n * n * n * (V + 0.077) + 3 * (V + 0.054387)) / 0.01, ...[['m', m], ['h', h], ['n', n]].map(([g, x]) => rateOf(gates[g].alpha, V) * (1 - x) - rateOf(gates[g].beta, V) * x)];
    let y = [-0.065, 0.053, 0.596, 0.318];
    const V = [], dt = 1e-5, add = (y, s, f) => y.map((v, j) => v + s * f[j]);
    for (let j = 0; j < 0.6 / dt; j++) {
      const a = d(y), b = d(add(y, dt / 2, a)), c = d(add(y, dt / 2, b)), e = d(add(y, dt, c));
      y = y.map((v, q) => v + (dt / 6) * (a[q] + 2 * b[q] + 2 * c[q] + e[q]));
      V.push(y[0]);
    }
    return fires(V);
  };
  assert.deepEqual([1, 0.65].map(linear), [0, 0]);
  assert.ok([0.6, 0.3].map(linear).every((c) => c >= 10), `${[0.6, 0.3].map(linear)}`);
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

test('demos/refractory.html: what a second kick does, either side of the threshold, against Hodgkin and Huxley\'s equations, and what the page says of it', async () => {
  const { compile, axon, settle, kicks, run, fired, threshold, atRest, after, equations, REST, END, FIRST } = await pageTheory(text('refractory.html'), ['compile', 'axon', 'settle', 'kicks', 'run', 'fired', 'threshold', 'atRest', 'after', 'equations', 'REST', 'END', 'FIRST']);
  // the threshold, by the equations: high after a spike, below a resting nerve's 19 ms on, and back
  const rest = atRest(), delays = [8e-3, 10e-3, 14e-3, 19e-3, 26e-3], states = after(delays), need = states.map((y) => 100 * threshold(y)), bar = 100 * threshold(rest);
  assert.ok(Math.abs(bar - 5.6) < 0.05 && need[0] > 50 && Math.abs(need[1] - 25.6) < 0.3 && Math.abs(need[2] - 8.5) < 0.2 && Math.abs(need[3] - 4.2) < 0.05 && need[4] > bar, `${bar}; ${need}`);
  // the simulation, a tenth either side of it: fires above, not below
  const dev = compile(axon), at = settle(dev);
  assert.ok(at.ok, at.reason);
  const kicked = (gap, I2, to = gap + 12e-3) => { const r = run(dev, at, REST + to, gap, I2); assert.ok(r.ok, r.reason); const { t, probes: [o, i] } = r.trace; return { t: t.map((x) => x - REST), V: i.map((v, k) => v - o[k]) }; };
  for (const j of [1, 2, 3]) for (const side of [0.9, 1.1]) {
    const { t, V } = kicked(delays[j], (side * need[j]) / 100);
    assert.equal(fired(t, V, delays[j]), side > 1, `${side * need[j]} µA/cm² at ${1e3 * delays[j]} ms`);
  }
  // "A resting nerve only twitches at" the second question's kick, half the first: 5 mV, and no spike
  const twitch = dev.advance({ from: at, to: REST + 15e-3, I: { stim: { ...kicks(20e-3, 0), values: [0, 0, 0.05, 0.05, 0, 0, 0, 0, 0, 0] } }, rtol: 1e-4, maxStep: 5e-5, promise: false, record: { every: 1e-4, probes: [{ x: 5e-6, quantity: 'phi', region: 'outside' }, { x: 5e-6, quantity: 'phi', region: 'axoplasm' }] } });
  const lift = Math.max(...twitch.trace.probes[1].map((v, k) => v - twitch.trace.probes[0][k])) - (at.phi.at(-1) - at.phi[0]);
  assert.ok(lift > 3e-3 && lift < 6e-3 && FIRST === 0.1, `${lift} V`);
  // the causes it gives: 10 ms on, the K⁺ channels put back to rest take off more of the threshold than the Na⁺ channels
  // do; 19 ms on, the K⁺ channels put back put most of the difference back, the Na⁺ channels none
  const swap = (y, j) => 100 * threshold(y.map((v, k) => (k === j ? rest[j] : v)));
  const [ten, later] = [states[1], states[3]];
  assert.ok(swap(ten, 3) < 14 && swap(ten, 2) < need[1] - 2 && swap(later, 3) - need[3] > 0.6 * (bar - need[3]) && Math.abs(swap(later, 2) - need[3]) < 0.1, `${[swap(ten, 3), swap(ten, 2), swap(later, 3), swap(later, 2)]}`);
  // and the page's own words, its two questions' runs over
  const told = async (query) => { const { texts, errors } = await runPage(text('refractory.html'), { query }); assert.deepEqual(errors, []); return texts; };
  const one = await told('t=40&guess=10,-60'), two = await told('t=40&gap=19&I=5');
  assert.equal(one.what, "It didn't fire. The kick lifted the voltage by 7 mV, from −68 mV, and no spike followed. (You drew it reaching 10 mV.)");
  assert.match(one.gates, /40% of the Na⁺ channels were ready to open, against 51% at rest, and the K⁺ channels were 1\.9 times as open as at rest/);
  assert.match(one.takes, /A resting nerve takes 5\.6 µA\/cm²; 10 ms after the first kick, this one needed 25\.\d\./);
  assert.match(two.what, /^It fired: the voltage went up to 9 mV, after 13 mV the first time\.$/);
  assert.match(two.gates, /ready to open, as at rest, and the K⁺ channels were only 9\d% as open as at rest/);
  assert.match(two.takes, /this one needed 4\.2\./);
  const strong = await told('t=40&I=60'); // (its peak comes within 2 ms of the kick)
  assert.match(strong.what, /^It fired: the voltage went up to [4-6] mV/);
  assert.match(strong.gates, /strong enough to win all the same\.$/);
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
