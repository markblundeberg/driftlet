// Theory tests for electrode kinetics and stability demo pages: corrosion, chidsey, frumkin, hydrogen, lithium, bistable.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { root } from '../tools/repo.js';
import { pageTheory, recordingPlot, runPage, says } from '../tools/demo-page.js';

const demos = join(root, 'demos');
const text = (f) => readFileSync(join(demos, f), 'utf8');

test('demos/corrosion.html: the mixed potential and the Evans diagram against their closed forms, as the page says', async () => {
  const { compile, FARADAY, GAS_CONSTANT } = await import('../src/index.js');
  const { IONS } = await import('../src/kit.js');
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
  const { mhcIntegral } = await import('../src/kernels/marcus.js');
  const { FARADAY, GAS_CONSTANT, compile } = await import('../src/index.js');
  const { IONS } = await import('../src/kit.js');
  const { step, rate, etas, mhcI, kT, A, states, marcusFit, formal, monolayer, Cface } = await pageTheory(text('chidsey.html'), ['step', 'rate', 'etas', 'mhcI', 'kT', 'A', 'states', 'marcusFit', 'formal', 'monolayer', 'Cface']);
  // one-level Marcus with its own λ over −1.0 to +0.8 V: 1.02 eV, within 9%; and it turns down past it
  const one = marcusFit(0.85, 298.15);
  assert.ok(Math.abs(one.lam - 1.02) < 0.005 && one.dev < 0.09 && one.dev > 0.08, JSON.stringify(one));
  assert.ok(rate(1.4, 0.85, 298.15, 'marcus1', one) / rate(1.4, 0.85, 298.15) < 0.2);
  for (const [lam, a] of [[33.1, 0], [33.1, 30], [33.1, -30], [19.5, 15]]) assert.ok(Math.abs(mhcI(lam, a) / mhcIntegral(lam, a).I - 1) < 1e-12);
  // the rate constants fitted to the simulated decays, against the theory: 2e-4, across η, T and λ
  for (const [T, lam] of [[298.15, 0.85], [274.15, 0.85], [320.15, 0.5], [298.15, 1.2]]) {
    const at = await formal(compile(monolayer(lam, T))), th = at.start.interfaces['Au|acid'].theta;
    // the formal potential is 0 V, as the page states it: the coverages equal there, and the face uncharged
    assert.ok(at.start.ok && Math.abs(at.start.terminals.left.V) < 1e-12 && Math.abs(th.FcClO4 / th.Fc - 1) < 1e-12 && Math.abs(at.start.electrodes['Au|acid'].charge) < 1e-15, `T ${T}, λ ${lam}: ${at.start.terminals.left.V} V, ${JSON.stringify(th)}`);
    for (const e of [-0.9, -0.3, 0.1, 0.5, 0.8]) {
      const s = await step(e, lam, T, at);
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
  const at = await formal(compile(monolayer(0.85, 298.15))), end = at.dev.advance({ from: at.start, by: 1e-3, V: { left: 0.9 }, rtol: 1e-4, promise: false });
  const psi = end.interfaces['Au|acid'].diffuse.right.psi, q = end.electrodes['Au|acid'].charge;
  assert.ok(psi > 1e-6 && psi < 1e-5 && Math.abs(q / (Cface * (0.9 - psi)) - 1) < 1e-3, `ψ ${psi} V, the face's charge ${q} C/m²`);
  // "Given 1 µF/cm² ... 4 mV of that step across the diffuse layer instead, and ... the oxidation by 13% at 0.8 V"
  const real = await pageTheory(text('chidsey.html').replace('const Cface = 1e-5;', 'const Cface = 0.01;'), ['step', 'formal', 'monolayer', 'Cface']);
  const atR = await real.formal(compile(real.monolayer(0.85, 298.15))), endR = atR.dev.advance({ from: atR.start, by: 1e-3, V: { left: 0.9 }, rtol: 1e-4, promise: false });
  const fast = (await real.step(0.8, 0.85, 298.15, atR)).k / rate(0.8, 0.85, 298.15) - 1;
  assert.ok(real.Cface === 0.01 && Math.abs(endR.interfaces['Au|acid'].diffuse.right.psi - 4e-3) < 1e-4 && Math.abs(fast - 0.13) < 0.005, `${endR.interfaces['Au|acid'].diffuse.right.psi} V, ${fast}`);
});

test("demos/frumkin.html: its theory is the simulation's, as the page says", async () => {
  const { compile, FARADAY } = await import('../src/index.js');
  const { electrode, theory, opened, planeRate, setSite, ions, reactant, L, sweep, Es, face } = await pageTheory(text('frumkin.html'), ['electrode', 'theory', 'opened', 'planeRate', 'setSite', 'ions', 'reactant', 'L', 'sweep', 'Es', 'face']);
  const jlim = (2 * FARADAY * ions['S2O82-'].D * reactant) / L;
  const runs = {}, sols = {};
  for (const a of [0.1, 0.7]) {
    setSite(a * 1e-9);
    for (const salt of [1, 10, 100, 316]) {
      const swept = await sweep(compile(electrode(salt)));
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
  const { FARADAY } = await import('../src/index.js');
  const { steady, sweep, volcano, exchange, Es, dGs, MECHS, electrode, Cface, face } = await pageTheory(text('hydrogen.html'), ['steady', 'sweep', 'volcano', 'exchange', 'Es', 'dGs', 'MECHS', 'electrode', 'Cface', 'face']);
  // the simulated currents and coverages against the theory: 4e-6 (the most at 4.6 A/cm², 4.002e-6 there:
  // 1.x's 3.75e-6, and 2.5e-7 the face's 20 nV, the double layer 2.0 needs under a surface)
  for (const mech of ['volmer', 'heyrovsky', 'tafel']) {
    for (const dG of [-0.2, 0.1, 0.3]) {
      (await sweep(dG, mech)).forEach((s, j) => {
        const th = steady(Es[j], dG, mech);
        assert.ok(Math.abs(s.i - th.i) < 4.05e-6 * Math.max(Math.abs(th.i), 1e-6) && Math.abs(s.theta / th.theta - 1) < 4e-6, `${mech} ${dG} ${Es[j]}: ${s.i} vs ${th.i}`);
      });
    }
  }
  // the volcano's points: 1e-7
  for (const mech of ['volmer', 'heyrovsky', 'tafel']) {
    (await volcano(mech)).forEach((v, j) => {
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
  const { compile } = await import('../src/index.js');
  for (const mech of ['volmer', 'heyrovsky', 'tafel']) {
    const dev = compile(electrode(0.1, mech)), rest = dev.solve({ V: { left: 0 } }), hard = dev.solve({ from: rest, V: { left: -0.4 } });
    const psi = hard.interfaces[face].diffuse.right.psi;
    assert.ok(Cface === 1e-7 && Math.abs(rest.electrodes[face].charge) < 1e-20 && Math.abs(psi) < 2e-8 && Math.abs(psi) > 1e-9, `${mech}: ${rest.electrodes[face].charge} C/m² at rest, ψ ${psi} V at −0.4 V`);
  }
});

test('demos/lithium.html: Marcus–Hush–Chidsey plating against its closed form, and the numbers the page gives', async () => {
  const { compile, FARADAY, GAS_CONSTANT } = await import('../src/index.js');
  const { mhcIntegral } = await import('../src/kernels/marcus.js');
  const { kinetic, steady, sweep, etas, limit, ceiling, states, mhcI, c, DLi, marcusHush, electrode } = await pageTheory(text('lithium.html'), ['kinetic', 'steady', 'sweep', 'etas', 'limit', 'ceiling', 'states', 'mhcI', 'c', 'DLi', 'marcusHush', 'electrode']);
  const RT = GAS_CONSTANT * 298.15, VT = RT / FARADAY, kT = (lam) => (lam * FARADAY) / RT;
  // its own integral (Simpson) is the library's
  for (const [lam, a] of [[8.56, 0], [8.56, 9.7], [8.56, -9.7], [19.5, 30], [39, -20]]) assert.ok(Math.abs(mhcI(lam, a) / mhcIntegral(lam, a).I - 1) < 1e-12, `I(${lam}, ${a})`);
  // the simulated currents follow the full line: 3e-5 at the defaults, 3e-4 across the controls
  for (const [lam, r, tol] of [[0.22, 5e-6, 3e-5], [0.22, 1e-6, 5e-4], [0.22, 25e-6, 5e-4], [0.5, 5e-6, 5e-4], [0.5, 25e-6, 5e-4], [1, 1e-6, 5e-4], [1, 25e-6, 5e-4], [0.1, 25e-6, 5e-4]]) {
    const { I, states: at } = await sweep(lam, r);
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
    // potentiostat, and behind R says 'undecided': the test below).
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
// says 'undecided', with that reason (test/stability-reason.test.js; 2.0/bistable-src2's report), and the page
// draws them solid, labelled 'no growing disturbance found' rather than 'stable'.
test('demos/bistable.html: behind R the outer branches have no growing mode found, come back from a kick, and the page says no more; its start shows every crossing', async () => {
  const { electrode, traceJob, settle, topCrossing, E0, E1, U1, Etop, compile } = await pageTheory(text('bistable.html'), ['electrode', 'traceJob', 'settle', 'topCrossing', 'E0', 'E1', 'U1', 'Etop', 'compile']);
  says(text('bistable.html'), 'The traced states are dashed where driftlet finds a small disturbance that grows, and solid where every one it finds dies away.', 'calling it stable takes showing there\'s none, which stability() can do here under a potentiostat but not behind a resistor, where the solid lines say only that it found none.');
  const t = traceJob(electrode, 0.1, E0, U1), first = t.events.find((e) => e.kind === 'hopf');
  // (the busy branch before its Hopf point: the trace's first stretch, from E0 down; the middle branch
  // comes back up through the same U, unstable)
  const busy = t.points.filter((p, k) => k < first.between[0] && p.U > first.U + 1e-3);
  assert.ok(busy.length > 5);
  assert.deepEqual([...new Set(busy.map((p) => p.mark))], ['undecided']);
  assert.ok(busy.every((p) => p.re < 0), 'every leading mode decays');
  // a check of the solid lines apart from stability(): the page's kick (20 mV for 1 ms) at each slider's ends and
  // middle, and the current is back within 1e-4 of itself in 3 s; just past the busy branch's Hopf point it isn't
  const dev = compile(electrode), kicked = (U, R) => {
    const s = settle(dev, null, U, R), up = dev.advance({ from: s, to: s.time + 1e-3, V: { left: U - 0.02 }, R: { left: R }, rtol: 1e-4, promise: false });
    const end = dev.advance({ from: up, to: s.time + 3, V: { left: U }, R: { left: R }, rtol: 1e-4, promise: false }), i = (r) => -r.terminals.left.current;
    assert.ok(Math.abs(i(up) - i(s)) > 0.1, `U ${U}, R ${R}: the kick moves the current`);
    return [i(s), i(end)];
  };
  for (const [U, R] of [[0, 0.05], [-0.5, 0.05], [-0.6, 0.05], [-1.3, 0.05], [0, 0.1], [-0.9, 0.1], [-1.3, 0.1], [-0.5, 10 ** -0.85]]) {
    const [a, b] = kicked(U, R);
    assert.ok(Math.abs(b / a - 1) < 2e-4, `U ${U}, R ${R}: ${a} → ${b} A/m² after a kick`);
  }
  const [busyThere, after] = kicked(-0.62, 0.05);
  assert.ok(busyThere > 8 && after < 1, `past the Hopf point: ${busyThere} → ${after}`);
  // at the smallest resistor there are no folds, and between two Hopf points no state is stable: it oscillates, the same
  // cycle at 3 and at 5 s, idling below the steady current and bursting past five times the busy one (the button's U)
  says(text('bistable.html'), 'At 0.01 Ω·m², too little for two states, no state between −0.29 and −0.35 V is stable, and the cell oscillates for ever (press the button): idle while the layer refills, then a burst of five times the busy current.');
  const small = traceJob(electrode, 0.01, E0, U1), ends = small.events.map((e) => e.U);
  assert.deepEqual(small.events.map((e) => e.kind), ['hopf', 'hopf']);
  assert.ok(Math.abs(ends[0] + 0.29) < 2e-3 && Math.abs(ends[1] + 0.35) < 2e-3 && /\[-2, -0\.345, 0\.1\]/.test(text('bistable.html')), `${ends}`);
  {
    const R = 0.01, U = -0.345, s = settle(dev, null, U, R), go = (from, to, record, u = U) => dev.advance({ from, to, V: { left: u }, R: { left: R }, rtol: 1e-3, promise: false, numerics: { maxAttempts: 1e6 }, ...(record && { record: { every: 5e-4 } }) });
    const cycle = (r) => { const i = r.trace.terminals.left.current.map((x) => -x), t = r.trace.t, up = t.filter((_, k) => k > 0 && i[k - 1] < 24 && i[k] >= 24); return { low: Math.min(...i), high: Math.max(...i), period: (up.at(-1) - up[0]) / (up.length - 1) }; };
    const three = go(go(go(s, 1e-3, false, U - 0.02), 2.5), 3, true), five = go(go(three, 4.5), 5, true), [a, b] = [cycle(three), cycle(five)];
    assert.ok(a.low < 1 && a.high > 5 * 8.9 && Math.abs(b.high / a.high - 1) < 0.01 && Math.abs(b.period / a.period - 1) < 0.01 && Math.abs(a.period - 0.108) < 0.002, `${JSON.stringify(a)}, then ${JSON.stringify(b)}`);
  }
  // the page opens on the three crossings, each inside the chart (its axis from E1 to E0 or the top crossing)
  const html = text('bistable.html'), at = (id) => Number(new RegExp(`id="${id}"[^>]*value="([^"]*)"`).exec(html)[1]), U = at('U'), R = 10 ** at('R');
  const bare = traceJob(electrode, 0, Etop, E1, { step: 0.003, stability: false });
  assert.ok(bare.end.startsWith('reached'), bare.end);
  const crossings = (U, R) => bare.points.flatMap((p, k) => (k > 0 && (p.i - (p.E - U) / R) * (bare.points[k - 1].i - (bare.points[k - 1].E - U) / R) < 0 ? [p.E] : []));
  assert.equal(crossings(U, R).length, 3, `${crossings(U, R)}`);
  assert.ok(crossings(U, R).every((E) => E > E1 && E < E0));
  // "Past about +0.6 V, where the top of the sliders puts it"; and at every corner of them the axis
  // reaches the top crossing, on the traced curve
  const max = (id) => Number(new RegExp(`id="${id}"[^>]*max="([^"]*)"`).exec(html)[1]), top = topCrossing(bare, max('U'), 10 ** max('R'));
  assert.ok(top > 0.6 && top < Etop, `the top crossing ${top} V`);
  assert.equal(topCrossing(bare, U, R), crossings(U, R)[0]);
  // what it draws there: solid lines named for what was found, none named stable; under a potentiostat, stable
  const drawn = async (values) => (await runPage(html, { values, plot: recordingPlot, settle: 200 })).charts.iv.series.map((s) => s.label).filter(Boolean);
  assert.deepEqual((await drawn({})).filter((l) => /stable|disturbance|undecided/.test(l)).sort(), ['no growing disturbance found', 'unstable', 'unstable, oscillating']);
  assert.deepEqual((await drawn({ R: -2.5 })).filter((l) => /stable|disturbance|undecided/.test(l)), ['stable']);
});
