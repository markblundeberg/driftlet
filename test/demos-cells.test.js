// Theory tests for cells, batteries and ions-at-interfaces demo pages: impedance, junction, membrane, double-layer, double-layer-starter, channel, daniell, charging-starter, insertion, saturation, stack.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { root } from '../tools/repo.js';
import { pageTheory, runPage, says } from '../tools/demo-page.js';

const demos = join(root, 'demos');
const text = (f) => readFileSync(join(demos, f), 'utf8');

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
  // the top of the range, 100 Hz to 100 kHz, with double layers resolved in the same cell (ε 78.4): silver that
  // reacts instantly shorts them, and −Z″ only falls there, the Warburg's tail; give each silver an
  // R_ct of 2 Ω·cm² and the arc stands up, its top at 1/(2πR_ctC_dl) within a factor of two
  says(text('impedance.html'), 'There\'s no charge-transfer arc at the top of the range, because the silver is taken to react instantly (Rct = 0), which would short a double layer even if this strictly neutral electrolyte had one');
  {
    const { compile, EPS0 } = await import('../src/index.js'), { aqueous, IONS } = await import('../src/kit.js');
    const f = Array.from({ length: 13 }, (_, k) => 10 ** (2 + k / 4)), Rct = 2e-4, zeroCharge = (IONS['Ag+'].mu0 + RT * Math.log(c0 / 1000)) / F;
    const arc = (silver) => {
      const face = { V: 0, terminal: 'Ag+', species: { 'Ag+': silver, 'NO3-': 'blocked' }, phi: { type: 'pinned', zeroCharge } };
      const d = compile({ T: RT / 8.31446261815324, library: [aqueous(['Ag+', 'NO3-'], { epsr: 78.4 })], regions: [{ name: 'water', material: 'water', length: L, c0: { 'NO3-': c0 } }], contacts: { left: face, right: face }, grid: { hmin: 0.1e-9, hmax: 0.5e-6, ratio: 1.1 } });
      return d.impedance({ from: d.solve(), f }).Z.im.map((z) => -z);
    };
    const instant = arc('equilibrium'), slow = arc({ type: 'conductance', G: 1 / Rct, offset: 0 });
    assert.ok(instant.every((z, k) => k === 0 || z < instant[k - 1]), `instant silver, −Z″ from 100 Hz up: ${instant}`);
    const k = slow.findIndex((z, j) => j > 0 && j < f.length - 1 && z > slow[j - 1] && z > slow[j + 1]);
    const Cdl = (78.4 * EPS0) / Math.sqrt((78.4 * EPS0 * RT) / (2 * F * F * c0)), top = 1 / (2 * Math.PI * Rct * Cdl);
    assert.ok(k > 0 && slow[k] > 0.5 * Rct && f[k] / top > 0.5 && f[k] / top < 2, `R_ct 2 Ω·cm²: −Z″ ${slow}, top expected near ${top} Hz`);
  }
});

test('demos/junction.html: the junctions against the numbers the page gives', async () => {
  const { compile } = await import('../src/index.js');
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
  // 0.1 mM, a frit with 0.1 M of charge (the slider's most is 99 mM) holds the sample above the bridge
  // (φ_sample − φ_bridge positive), by nearly 59 mV more for each tenfold dilution, across two decades
  says(text('junction.html'), "the sample's potential rises against the bridge's by nearly 59 mV for each tenfold dilution", 'ceramic frits with micron pores carry far less, some 0.4 mM, and matter only against samples below about 1 mM');
  {
    const free = [junction(await bridgeE(10 ** -1, 0)), junction(await bridgeE(10 ** 2.5, 0))];
    assert.ok(free.every((e) => Math.abs(e) < 6), `uncharged: ${free} mV`);
    const E99 = [];
    for (const c of [10, 1, 0.1]) E99.push(junction(await bridgeE(c, 99)));
    assert.ok(E99[0] > 50 && E99.every((e, k) => k === 0 || (e - E99[k - 1] > 57 && e - E99[k - 1] < 59.2)), `99 mM of charge, 10, 1, 0.1 mM NaCl: ${E99} mV`);
    // a micron pore with 10 mC/m² on its wall holds 4σ/(Fd) = 0.41 mM: 31 mV against 0.1 mM, 1 mV against 1
    const { FARADAY } = await import('../src/index.js'), ceramic = [junction(await bridgeE(0.1, 0.4)), junction(await bridgeE(1, 0.4)), junction(await bridgeE(10, 0.4))];
    assert.equal(((4 * 0.01) / (FARADAY * 1e-6)).toFixed(1), '0.4');
    assert.ok(ceramic[0] - free[0] > 30 && Math.abs(ceramic[1]) < 4 && Math.abs(ceramic[2]) < 4, `0.4 mM of charge, 0.1, 1 and 10 mM NaCl: ${ceramic} mV`);
    const H = (c) => mV(henderson({ 'K+': BRIDGE, 'Cl-': BRIDGE }, { 'Na+': c, 'Cl-': c }, ionsAt(298.15)));
    assert.ok(Math.abs(H(0.1)) < 6 && Math.abs(H(316)) < 6, `Henderson: ${H(0.1)}, ${H(316)} mV`);
  }
});

test('demos/membrane.html: the cell against Teorell–Meyer–Sievers at the sliders\' corners, and the numbers the page gives', async () => {
  const { compile } = await import('../src/index.js');
  const { cell, sweepOf, tms, c1, VT, Dp, Dm } = await pageTheory(text('membrane.html'), ['cell', 'sweepOf', 'tms', 'c1', 'VT', 'Dp', 'Dm']);
  // with no current the salt leaks as NaCl, each Cl⁻ with a Na⁺ (at the sliders' corners, below)
  says(text('membrane.html'), 'a current would be carried almost entirely by Na⁺. With no current, salt leaks only as fast as the few Cl⁻ get across, each with a Na⁺.');
  for (const [c2, X, Lw] of [[10, 1000, 10 ** 1.25 * 1e-6], [10, 10, 10 ** 1.25 * 1e-6], [1, 1000, 1e-4], [1, 10 ** 3.5, 1e-6]]) {
    const r = compile(cell(c2, X, Lw)).solve(), mid = r.flux['Na+'].length >> 1;
    assert.ok(Math.abs(r.flux['Cl-'][mid]) > 0 && Math.abs(r.flux['Na+'][mid] / r.flux['Cl-'][mid] - 1) < 1e-6, `${c2}, ${X}, ${Lw}: Na⁺ ${r.flux['Na+'][mid]}, Cl⁻ ${r.flux['Cl-'][mid]}`);
  }
  // (driven, at the default: Na⁺ carries over 95% of the current)
  {
    const d = compile(cell(10, 1000, 10 ** 1.25 * 1e-6)), rest = d.solve(), r = d.solve({ from: rest, V: { left: rest.terminals.left.V, right: rest.terminals.right.V + 0.05 } }), m = r.flux['Na+'].length >> 1;
    const extra = (s) => r.flux[s][m] - rest.flux[s][m], t = extra('Na+') / (extra('Na+') - extra('Cl-'));
    assert.ok(t > 0.95, `Na⁺'s share of a current: ${t}`);
  }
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
    const strong = off(await sweepOf(10 ** 0.5 * 1000, 1e-6)), weak = off(await sweepOf(10, 1e-6)), limit = off(await sweepOf(10, 1e-8));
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

test('demos/double-layer.html: both layers behind the compact one against Gouy–Chapman and Kilic–Bazant–Ajdari, as the page says', async () => {
  const { layers, at, sites, behind, gouyChapman, kba } = await pageTheory(text('double-layer.html'), ['layers', 'at', 'sites', 'behind', 'gouyChapman', 'kba']);
  // the sliders' corners (salt 1 mM to 0.32 M, ions 0.2 to 1.2 nm, C 5 to 1000 µF/cm²) and the start: the electrode's
  // charge to 0.1%, and ψ to 0.1 mV, of each theory in series with C
  const q0 = { crowded: (c, cMax) => (v) => kba(v, c, cMax), ideal: (c) => (v) => gouyChapman(v, c) };
  for (const [c, a, C] of [[100, 0.7, 0.2], [1, 0.2, 10], [1, 1.2, 0.05], [10 ** 2.5, 0.2, 0.05], [10 ** 2.5, 1.2, 10]]) {
    const cMax = sites(a * 1e-9), pair = await layers(c, cMax, C), where = `${c} mM, ${a} nm, ${100 * C} µF/cm²`;
    for (const kind of ['ideal', 'crowded']) {
      const { curve, psi } = pair[kind], q = q0[kind](c, cMax), top = Math.max(...curve.y);
      curve.x.forEach((E, k) => {
        const p = behind(E, C, q);
        assert.ok(Math.abs(psi[k] - p) < 1e-4, `${where}, ${kind} at ${E} V: ψ ${psi[k]}, the theory's ${p}`);
        assert.ok(Math.abs(curve.y[k] - Math.sign(E) * q(Math.abs(p))) < 1e-3 * top, `${where}, ${kind} at ${E} V: ${curve.y[k]} C/m²`);
        // (and by the definition of the compact layer: its charge is C times its own drop)
        assert.ok(Math.abs(curve.y[k] - C * (E - psi[k])) < 1e-6 * top, `${where}, ${kind} at ${E} V: C(E − ψ) ${C * (E - psi[k])}`);
      });
      // (the bulk holds its ions at their levels with φ = 0, so the electrode's V is E)
      assert.ok(Math.abs((await at(pair[kind], 0)).phi.at(-1)) < 1e-12, `${where}: the bulk's φ`);
    }
  }
  says(text('double-layer.html'), "At a typical 20 µF/cm², in 0.1 M salt, ψ is about 20 mV of the first 0.1 V and 85 mV of 0.5 V, so crowding hardly shows in the charge: 3% at 1 V. Turn C up and the theories part: the ideal ions' charge runs away, while the crowded layer fills and takes nearly all of E.");
  const cMax = sites(0.7e-9), start = await layers(100, cMax, 0.2), psi = async (l, E) => (await at(l, E)).phi[0], q = async (l, E) => (await at(l, E)).terminals.left.charge;
  assert.equal((1000 * (await psi(start.crowded, 0.1))).toFixed(0), '21');
  assert.equal((1000 * (await psi(start.crowded, 0.5))).toFixed(0), '85');
  assert.equal((100 * (1 - (await q(start.crowded, 1)) / (await q(start.ideal, 1)))).toFixed(0), '3');
  const open = await layers(100, cMax, 10);
  assert.ok((await psi(open.crowded, 1)) > 0.9 && (await at(open.crowded, 1)).c['Cl-'][0] / cMax > 0.99, `at 1000 µF/cm²: ψ ${await psi(open.crowded, 1)} of 1 V`);
  assert.ok((await q(open.ideal, 1)) > 8 * (await q(open.crowded, 1)), `${await q(open.ideal, 1)} against ${await q(open.crowded, 1)} C/m²`);
});

test('demos/double-layer-starter.html: its checks hold, as the page says', async () => {
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(text('double-layer-starter.html').split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('// The page:')).replaceAll("'../src/", `'${pathToFileURL(join(root, 'src')).href}/`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  const { devices, solveAt, gouyChapman, kilicBazantAjdari } = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { devices, solveAt, gouyChapman, kilicBazantAjdari };`).toString('base64')}`);
  // ("of 0.1 V, all but some 20 mV" falls across a real electrode's compact layer: double-layer.html's test)
  says(text('double-layer-starter.html'), 'the compact (Stern) layer of a real electrode, which takes most of the potential you apply (of 0.1 V, all but some 20 mV)');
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
  const { compile, FARADAY, GAS_CONSTANT } = await import('../src/index.js');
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
  const gc = await gcSweep({ X, L: 10 ** 2.7 * 1e-9, pattern: 'uniform' });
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
  const iv = async (pattern) => ivSweep({ cl: 1, cr: 1, X, L: 10 ** 1.3 * 1e-9, pattern });
  const ratio = (s) => -s.I[0] / s.I.at(-1); // |I(−200 mV)| / I(+200 mV)
  const [uniform, half, bipolar] = [ratio(await iv('uniform')), ratio(await iv('half')), ratio(await iv('bipolar'))];
  assert.ok(Math.abs(uniform - 1) < 1e-6 && half > 1.1 && bipolar > 30, `${half}, ${bipolar}`);
  // the reverse current, at positive voltages: it levels off in a channel long beside its depletion layer
  // (100 nm: 50 → 200 mV adds a quarter), and triples where the layer is the whole channel (the default 20 nm)
  says(text('channel.html'), "Reverse bias (a positive voltage here) widens it and leaves only the minority ions to carry a small current, which levels off once the channel is long beside that layer (try 100 nm; at 20 nm it's the whole channel); forward bias (negative) floods it with salt.", 'measured in slits millimetres long');
  for (const [L, lo, hi] of [[100e-9, 1, 1.35], [10 ** 1.3 * 1e-9, 2.5, 4]]) {
    const s = await ivSweep({ cl: 1, cr: 1, X, L, pattern: 'bipolar' }), at = (v) => s.I[s.V.indexOf(v)], grows = at(200) / at(50);
    assert.ok(at(50) > 0 && grows > lo && grows < hi && -at(-200) > 30 * at(200), `${L} m: reverse ${at(50)}, ${at(200)}, forward ${at(-200)}`);
  }
});

test('demos/channel.html draws the channel a result is of, not the one the sliders already ask for', async () => {
  // (the sweep begun with the page ends while a much longer left reservoir is being solved, and draws the old,
  // short channel: read at the new sliders, its window held none of it and the chart threw)
  const { errors, svgs } = await runPage(text('channel.html'), { moves: [['cl', -1]], frames: 0 });
  assert.deepEqual(errors.map((e) => String(e?.message ?? e)), []);
  assert.ok(svgs.conc && svgs.rho, `drawn: ${Object.keys(svgs)}`);
});

test('demos/daniell.html: the cell holds its voltage until the copper runs out, the bridge leaking salt and the pot copper, as the page says', async () => {
  const { compile, FARADAY, GAS_CONSTANT } = await import('../src/index.js');
  const { henderson, IONS } = await import('../src/kit.js');
  const { cell, begin, discharge, copperLeft, capacity, volume, emf0, zincV, anolyte, catholyte, bridge, arm, span, sheet, bore, inside: insideOf } = await pageTheory(text('daniell.html'), ['cell', 'begin', 'discharge', 'copperLeft', 'capacity', 'volume', 'emf0', 'zincV', 'anolyte', 'catholyte', 'bridge', 'arm', 'span', 'sheet', 'bore', 'inside']);
  const page = text('daniell.html'), dev = compile(cell('bridge')), names = dev.definition.regions.map((r) => r.name);
  const node = (r, name, end) => (end === 'first' ? r.region.indexOf(names.indexOf(name)) : r.region.lastIndexOf(names.indexOf(name)));
  const mid = (r, name, sp) => r.c[sp][(node(r, name, 'first') + node(r, name, 'last')) >> 1], volt = (r) => r.terminals.right.V - r.terminals.left.V;
  says(page, 'Each beaker holds 52 mL of 0.1 M ZnSO₄ or CuSO₄, stirred, its sheet of metal (25 cm²) 4 cm from the separator. The bridge is 10 cm of unstirred 3 M KCl in a tube of 1 cm² bore.');
  assert.ok(Math.abs(emf0 - 1.10) < 0.005 && Math.abs(volume * 1e6 - 52) < 0.01 && sheet === 25e-4 && bore === 1e-4 && arm === 0.04 && span === 0.1, `${emf0} V, ${volume} m³`);
  const start = begin(dev), cu0 = copperLeft(start, 'bridge');
  // (the zinc held at its couple's level on the SHE scale, its face without a double layer; the copper counted, the charge it's worth)
  assert.ok(start.ok && start.terminals.left.V === zincV && start.electrodes['Zn|anolyte'].charge === 0 && Math.abs((2 * FARADAY * cu0) / capacity - 1) < 2e-3, `${2 * FARADAY * cu0} C of ${capacity}`);
  // at open circuit, a second in, the two junctions (from each solution's bulk to the bridge's middle) against Henderson
  says(page, "at open circuit φ steps up by about 1 mV at the zinc side's junction and down by as much at the copper side's, as Henderson's formula has it (+0.98 and −1.00 mV)");
  {
    const r = dev.advance({ from: start, to: 1, I: { right: 0 }, promise: false }), at = (name) => r.phi[(node(r, name, 'first') + node(r, name, 'last')) >> 1];
    const H = [henderson(anolyte, bridge, IONS), henderson(bridge, catholyte, IONS)], got = [at('salt bridge') - at('anolyte'), at('catholyte') - at('salt bridge')];
    assert.deepEqual(H.map((v) => (1e3 * v).toFixed(2)), ['0.98', '-1.00']);
    got.forEach((v, k) => assert.ok(Math.abs(v - H[k]) < 1e-4, `${1e3 * v} mV, Henderson ${1e3 * H[k]}`));
  }
  // the voltage at the starting load: the couples' 1.10 V less the drop through the ions' own resistance, by hand
  // (each solution narrowing evenly from the sheet to the bore, and the bridge), within 10 mV; then down a little,
  // until the copper runs out: 0.67 V to 0.62 at 36 h, gone by 48 with all the charge delivered
  says(page, "so it conducts better than the bridge, there's no KCl to leak", 'Each halving costs (RT/2F) ln 2, 9 mV out of 1,100', 'costs up to another 9 over the whole run', 'With a hundredth of the copper left, its logarithm has cost only 59 mV.', 'With nothing connected the cell gives 1.10 V');
  const each = (GAS_CONSTANT * 298.15) / (2 * FARADAY);
  assert.ok(Math.abs(1e3 * each * Math.log(2) - 8.9) < 0.05 && Math.abs(1e3 * each * Math.log(100) - 59.2) < 0.05);
  const course = (d, from, R, hours) => { let r = from, q = 0; const V = [], rs = []; for (const h of hours) { r = discharge(d, r, h * 3600, R); assert.ok(r.ok, r.reason); assert.deepEqual(r.warnings.filter((w) => !w.note).map((w) => w.message), [], `${h} h`); q -= r.trace.total.right; V.push(volt(r)); rs.push(r); } return { V, q, rs, end: r }; };
  const b = course(dev, start, 100, [0.1, 1, 10, 24, 36, 48]);
  const kappa = (c) => (FARADAY * FARADAY / (GAS_CONSTANT * 298.15)) * Object.keys(c).reduce((t, n) => t + IONS[n].z ** 2 * IONS[n].D * c[n], 0), cone = (c) => (arm * Math.log(sheet / bore)) / ((sheet - bore) * kappa(c));
  const inside = cone(anolyte) + cone(catholyte) + span / (bore * kappa(bridge)), byHand = (emf0 * 100) / (100 + inside);
  assert.ok(Math.abs(insideOf(b.V[0], 100) - inside) < 5, `${insideOf(b.V[0], 100)} Ω inside, by hand ${inside}`); // (the page's 65 Ω)
  assert.ok(Math.abs(b.V[0] - byHand) < 0.015, `${b.V[0]} V at 0.1 h, by hand ${byHand} (${inside} Ω inside)`);
  assert.ok(b.V.slice(1, 5).every((v, k) => v < b.V[k]) && b.V[0] - b.V[4] < 0.06 && b.V[5] < 1e-3 && Math.abs(b.q / capacity - 1) < 3e-3, `the bridge's: ${b.V} V, ${b.q / capacity} delivered`);
  const pot = compile(cell('pot')), p0 = begin(pot), p = course(pot, p0, 100, [0.1, 1, 10, 24, 36, 48]);
  assert.ok(p.V.slice(1, 5).every((v, k) => v < p.V[k]) && p.V[3] > 0.74 && p.V[5] < 1e-3 && p.V.slice(0, 5).every((v, k) => v > b.V[k] + 0.05), `the pot's: ${p.V} V`);
  // the bridge's leak: K⁺ in the zinc's solution; and over both, the salt a bridge 3 M strong gives two well-stirred
  // baths by diffusion alone, 2c√(Dt/π) from each end (a day, at the lightest load, less what its frits hold back)
  says(page, "the zinc's holds 13 mM of K⁺ after an hour and 41 after a day, at the starting load", 'The metal ions have 10 cm to go, so the copper is used up long before any of it reaches the zinc.');
  assert.deepEqual([b.rs[1], b.rs[3]].map((r) => mid(r, 'anolyte', 'K+').toFixed(0)), ['13', '41']);
  const light = course(dev, start, 1000, [24, 120, 240, 300]), day = light.rs[0], D = (2 * IONS['K+'].D * IONS['Cl-'].D) / (IONS['K+'].D + IONS['Cl-'].D);
  const given = (mid(day, 'anolyte', 'K+') + mid(day, 'catholyte', 'K+')) / 2, free = (2 * 3000 * Math.sqrt((D * 86400) / Math.PI) * bore) / volume;
  assert.ok(given / free > 0.85 && given / free < 1, `${given} mM of K⁺ a beaker in a day, ${free} by diffusion alone`);
  // the copper that plates straight onto the zinc, of all there is: none through the bridge, even over ten days; through
  // the pot "none at 100 Ω, 7% at 1 kΩ, over ten days"
  says(page, 'The slower the discharge, the bigger its share: none at 100 Ω, 7% at 1 kΩ, over ten days.');
  const lost = (run, from, kind) => (2 * FARADAY * (copperLeft(from, kind) - copperLeft(run.end, kind)) - run.q) / capacity;
  const slow = course(pot, p0, 1000, [24, 120, 240, 300]);
  assert.ok(Math.abs(lost(b, start, 'bridge')) < 1e-3 && Math.abs(lost(light, start, 'bridge')) < 1e-3 && Math.abs(lost(p, p0, 'pot')) < 1e-3, `lost: ${[lost(b, start, 'bridge'), lost(light, start, 'bridge'), lost(p, p0, 'pot')]}`);
  assert.ok(Math.abs(lost(slow, p0, 'pot') - 0.07) < 0.005 && light.V[2] > 0.9 && slow.V[2] > 0.9 && slow.V[3] < 0.01, `the pot at 1 kΩ: ${lost(slow, p0, 'pot')}; ${light.V}; ${slow.V}`);
  // "The rest of the sag is resistance": with half the copper gone, the couples' own 13 mV (Cu²⁺ halved, Zn²⁺ up), and the
  // bridge, its KCl leaked, conducting well over a third less than it did; of the pot's cell, the copper's solution
  {
    const D = (n, name) => IONS[n].D / (name === 'porous pot' ? 10 : 1);
    const ohms = (d, r, name) => { const k = d.definition.regions.findIndex((q) => q.name === name), c = Object.keys(IONS).filter((n) => r.c[n]), at = r.region.flatMap((q, g) => (q === k ? [g] : [])); return at.slice(1).reduce((t, g) => t + (r.x[g] - r.x[g - 1]) / c.reduce((u, n) => u + IONS[n].z ** 2 * D(n, name) * (r.c[n][g] + r.c[n][g - 1]) / 2, 0), 0); }; // (relative: an even cross-section, or the same narrowing at both times)
    assert.ok(Math.max(b.rs[5].c['Zn2+'][node(b.rs[5], 'anolyte', 'first')], p.rs[5].c['Zn2+'][3]) < 200, 'zinc at most doubled: 9 mV');
    const half = discharge(dev, start, 21.3 * 3600, 100), halfPot = discharge(pot, p0, 18 * 3600, 100);
    assert.ok(ohms(dev, half, 'salt bridge') / ohms(dev, start, 'salt bridge') > 1.5 && ohms(dev, half, 'catholyte') < ohms(dev, start, 'catholyte'), 'the bridge');
    assert.ok(ohms(pot, halfPot, 'catholyte') / ohms(pot, p0, 'catholyte') > 1.3 && ohms(pot, halfPot, 'porous pot') / ohms(pot, p0, 'porous pot') < 1.05 && ohms(pot, halfPot, 'anolyte') < ohms(pot, p0, 'anolyte'), 'the pot');
  }
  // and the page's own words when its runs end: the first question's cell beside a guess, and the second's
  {
    const told = async (query) => { const { texts, errors } = await runPage(page, { query }); assert.deepEqual(errors, []); return texts; };
    const one = await told('t=158400&guess=0.4,0'), two = await told('sep=pot&R=3&t=921600');
    assert.match(one.what, /^It started at 0\.668 V\. With half the copper's charge delivered it was still giving 0\.641 V \(you had 0\.\d{3} V\), and with 90%, 0\.61\d V\. Then, after 44 hours, it was gone\.$/);
    assert.match(one.rest, /the bridge act as a resistance of their own, 65 Ω at the start, in series with the load’s 100 Ω, and take 0\.433 V of it\.$/);
    assert.equal(one.lost ?? '', '');
    assert.match(two.what, /^It started at 1\.061 V\. .* still giving 1\.04\d V, .* after 10\.5 days, it was gone\.$/);
    assert.match(two.lost, /Where 7% of the copper went/);
  }
  // at the heaviest load both still hold, and no cell is too long for what moves through it (asserted in course())
  const heavy = course(dev, start, 10, [0.1, 5, 14]);
  assert.ok(heavy.V[0] < 0.16 && heavy.V[2] > 0.13, `${heavy.V}`);
});

test('demos/charging-starter.html: every offered step stays below the ideal-solution caution and passes the charging checks', async () => {
  const { FARADAY, GAS_CONSTANT } = await import('../src/index.js');
  const page = text('charging-starter.html'), script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(page.split('</main>')[1])[1];
  const head = script.slice(0, script.indexOf('// The page:')).replaceAll("'../src/", `'${pathToFileURL(join(root, 'src')).href}/`);
  assert.ok(head.length > 1000 && !/document\./.test(head), 'the page-free part of its script');
  const { device, rest, stepTo, tau, debye, bulk, gouyChapman } = await import(`data:text/javascript;base64,${Buffer.from(`${head}\nexport { device, rest, stepTo, tau, debye, bulk, gouyChapman };`).toString('base64')}`);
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
  const options = page.match(/<select id="psi">(.*?)<\/select>/)[1];
  const voltages = [...options.matchAll(/<option value="([\d.]+)"/g)].map((m) => Number(m[1]));
  assert.deepEqual(voltages, [0.005, 0.05, 0.1]);
  for (const psi of voltages) {
    const step = stepTo(psi), steady = device.solve({ from: rest, V: { left: step.V } });
    assert.ok(steady.ok, steady.reason);
    assert.ok(Math.abs(step.Q / gouyChapman(psi) - 1) < 5e-4, `ψ ${psi}`);
    assert.ok(steady.c['Cl-'][0] < 5e3 && !steady.warnings.some((w) => w.code === 'statistics.concentrated'), `ψ ${psi}`);
  }
  assert.ok(Math.abs(small.pts.at(-1)[1] - 1) < 1e-4, 'settled by 1000 τ');
  // "φ halfway across is still 0.49 ψ at 0.01 τ"
  const mid = early.x.findIndex((x) => x >= 15 * debye);
  assert.equal(((early.phi[mid] - bulk) / 0.005).toFixed(2), '0.49');
  // "63% of the charge comes at 2.6 τ for 0.1 V."
  const t1 = reach(play(0.1).pts, 1 - Math.exp(-1));
  assert.equal(t1.toFixed(1), '2.6', `0.1 V: 63% at ${t1} τ`);
  // what of that is the layer's own capacitance: the bulk's resistance held (no salt drawn from it), charging
  // Gouy–Chapman's capacitor, dq/dt = ψ/V_T − 2 asinh(q/2) (q in √(2εRTc), t in τ)
  says(page, "63% of the charge comes at 2.6 τ for 0.1 V, mostly because the layer's capacitance grows as it charges (2.4 τ from that alone); the salt the layer draws out of the solution adds to it.");
  const alone = (psi) => {
    const v = psi / (GAS_CONSTANT * 298.15 / FARADAY), aim = (1 - Math.exp(-1)) * 2 * Math.sinh(v / 2), f = (q) => v - 2 * Math.asinh(q / 2);
    let q = 0, t = 0;
    for (const dt = 1e-3; q < aim; t += dt) q += dt * f(q + (dt / 2) * f(q));
    return t;
  };
  assert.ok(Math.abs(alone(0.005) - 1) < 0.01 && alone(0.1).toFixed(1) === '2.4', `by its own capacitance: ${alone(0.005)} τ at 5 mV, ${alone(0.1)} at 0.1 V`);
});

test('demos/insertion.html: the cycle against the regular solution, its diffusivity and the lithium counted, as the page says', async () => {
  const { compile, FARADAY } = await import('../src/index.js');
  const { cycler, host, E, volts, liLevel, Q, cMax, RT, L, k0 } = await pageTheory(text('insertion.html'), ['cycler', 'host', 'E', 'volts', 'liLevel', 'Q', 'cMax', 'RT', 'L', 'k0']);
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
  // filling it, the cell against lithium discharges: the current, driven out at the collector, and the voltage above
  // lithium's deliver power, and the voltage falls as it fills
  says(text('insertion.html'), "It's filled until the collector falls to the lower cutoff (against lithium metal, that's the cell discharging)", "slowest half full if Ω isn't zero");
  {
    const first = cycler(1.2 * RT, 0.5), a = first.slice(Infinity, 600), v = volts(a), power = a.terminals.right.V * a.terminals.right.current, b = first.slice(Infinity, 600);
    assert.ok(first.q > 0 && v > 0 && power < 0 && volts(b) < v, `filling: ${first.q} in, ${v} then ${volts(b)} V, ${power} W/m² in at the collector`);
  }
  // "Slowly, ... the host fills and empties almost completely": at 0.1 C, past 94% and back below 6%
  const slow = turns(0.1, 1.2, 2).at;
  assert.ok(slow[0] > 0.94 && slow[1] < 0.06, `${slow}`);
  // "Faster, ... a cutoff arrives early": at 3.2 C, the slider's top, the first fill turns near 10%, and every Ω still cycles
  const fast = turns(10 ** 0.5, 1.2, 1).at;
  assert.ok(fast[0] < 0.12, `${fast}`);
  for (const OmRT of [0, 1.9]) { const w = turns(10 ** 0.5, OmRT, 2).at; assert.ok(w[0] - w[1] > 0.004, `Ω/RT ${OmRT}: ${w}`); }
  // what the reaction costs: the surface's own OCV less the voltage while it fills, 2V_T·asinh(i/2i₀), i₀ = F·k0·√(x(1 − x))
  says(text('insertion.html'), 'at the rate measured for NMC811 (Chen et al., J. Electrochem. Soc. 167, 080534, 2020), which costs a few mV at the start and some 25 at the top rate.');
  for (const [C, lo, hi] of [[0.5, 3, 8], [10 ** 0.5, 22, 45]]) {
    const run = cycler(0, C);
    while (run.q < 0.15 * Q) run.slice(Infinity, Infinity);
    const s = run.state, x = s.c.Li[0] / cMax, cost = E(x, 0) - volts(s), i = (C * Q) / 3600, i0 = FARADAY * k0 * Math.sqrt(x * (1 - x)), want = ((2 * RT) / FARADAY) * Math.asinh(i / (2 * i0));
    assert.ok(Math.abs(cost / want - 1) < 0.05 && 1000 * cost > lo && 1000 * cost < hi, `${C} C: ${1000 * cost} mV at the surface (${x} full), by hand ${1000 * want}`);
  }
  // "from empty, at high rates, each cycle stores a little more than it gives back, and the mean filling
  // ratchets up over many cycles toward half full, near where the loop settles": at 2 C each turn above the
  // last of its kind; at 0.5 C, the page's default (diffusion's time L²/D is 1.1 hours), settled about 0.5 by
  // the third cycle
  const up = turns(2, 1.2, 8).at;
  for (let k = 2; k < up.length; k++) assert.ok(up[k] > up[k - 2] && up[k] < 0.5, `${up}`);
  assert.equal(text('insertion.html').match(/id="rate"[^>]*value="([^"]*)"/)[1], String(Math.log10(0.5).toFixed(1)), 'the default rate is 0.5 C');
  const half = turns(0.5, 1.2, 8).at;
  assert.ok(Math.abs((half[6] + half[7]) / 2 - 0.5) < 0.02 && Math.abs(half[7] - half[5]) < 0.005, `${half}`);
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
      def.ports.electrolyte.reactions = [{ ...def.ports.electrolyte.reactions[0], k0: 1 }]; // (the diffusion alone: a reaction too fast to count)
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
});

test('demos/saturation.html: the cell against the steady current and the ohmic burst, and the transistor against the charge-sheet model, as the page says', async () => {
  const { cell, stretch, steady, Rb, Dp, Dm, L, RT, F, c0, outputCurve, chargeSheet, VDs } = await pageTheory(text('saturation.html'), ['cell', 'stretch', 'steady', 'Rb', 'Dp', 'Dm', 'L', 'RT', 'F', 'c0', 'outputCurve', 'chargeSheet', 'VDs']);
  // "Half-periods shorter than the diffusion time, (L/2)²/D ≈ 60 ms here (D the salt's ambipolar
  // diffusivity)"
  assert.equal(((L / 2) ** 2 / ((2 * Dp * Dm) / (Dp + Dm))).toFixed(2), '0.06');
  // the steady current against the proportional one, FV/4RT of the limit, in the cell itself
  says(text('saturation.html'), "Well below 4RT/F ≈ 0.1 V it rises in proportion to the voltage (at 0.05 V it's 7% short), but at 0.1 V it's already at three quarters of its limit");
  assert.equal(((4 * RT) / F).toFixed(1), '0.1');
  const limit = (4 * F * Dp * c0) / L, settled = (V) => Math.abs(cell.solve({ V: { right: V } }).terminals.right.current) / limit;
  for (const [V, short] of [[0.01, 0.003], [0.05, 0.07]]) assert.ok(Math.abs(1 - settled(V) / ((F * V) / (4 * RT)) - short) < 0.005, `${V} V: ${settled(V)} of the limit, in proportion ${(F * V) / (4 * RT)}`);
  assert.ok(Math.abs(settled(0.1) - 0.75) < 0.01, `0.1 V: ${settled(0.1)} of the limit`);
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
    // (within the chart's ±2.2 V/R_b)
    assert.ok(Math.max(...run) < 2, `${V} V, half-period ${h} s: a burst of ${Math.max(...run)} V/R_b`);
  }
  // the burst: V across the solution, and the salt gradient a settled half-cycle left pushing the same way. Reversing V
  // at fixed salt changes the current by 2V/R, R being the straight gradient's, c₀(1 ± a): R_b·atanh(a)/a, with a the
  // steady current over its limit. So the burst is 2V/R less the steady current (1.4 V/R_b at 0.05 V)
  says(text('saturation.html'), "each reversal starts with a burst of current, limited only by the solution's resistance and driven by the voltage and the salt gradient left from before");
  for (const V of [0.02, 0.05]) {
    const held = cell.solve({ V: { right: V } }), t = held.time + 1e-7, back = cell.advance({ from: held, to: t, V: { right: -V } });
    const got = Math.abs(back.terminals.right.current), a = steady(V) / limit, want = (2 * V) / ((Rb * Math.atanh(a)) / a) - steady(V);
    assert.ok(Math.abs(got / want - 1) < 5e-3 && want > 1.3 * (V / Rb), `${V} V: a burst of ${got} A/m², ${want} from R_b, V/R_b ${V / Rb}`);
  }
  // "The dashed curve is the charge-sheet model's current … it's exact for this model, from below
  // threshold to saturation": at the gate slider's ends and between, to 1e-3 of the largest current
  for (const Vg of [0, 1, 2, 3]) {
    const sim = outputCurve(Vg), theory = VDs.map((Vd) => chargeSheet(Vg, Vd)), top = Math.max(...theory);
    sim.forEach((I, k) => assert.ok(Math.abs(I - theory[k]) < 1e-3 * top, `V_G ${Vg} V, V_D ${VDs[k]} V: ${I} against ${theory[k]} µA/µm`));
  }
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
  const { traces } = await import('../src/kit.js');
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
    const d = (await import('../src/kit.js')).dissipation(r);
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
