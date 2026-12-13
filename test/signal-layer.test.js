// What driftlet says where its grid is too coarse for a layer of charge, against closed forms that hold on any grid:
// Gouy and Chapman's charge, with a Stern capacitance in series, and Macdonald's impedance of a blocking cell. Random
// salts, lengths, voltages (0 among them, where a plate holds no charge and only the response has any) and grids, through
// every verb; then the sizes src/signal-layer.js gives, and the regrid that mends them.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, EPS0, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, check } from '../src/kit.js';
import { layerElastance, SIGNAL_ERROR } from '../src/signal-layer.js';
import { rng } from '../bench/families.js';
import { c as cx } from './impedance-helpers.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, D = 2e-9, base = aqueous(['K+', 'Cl-']), water = base.materials.water, eps = water.epsr * EPS0;
// (one D, as Macdonald's closed form has)
const salt = { ...base, materials: { water: { ...water, species: Object.fromEntries(Object.entries(water.species).map(([k, v]) => [k, { ...v, D }])) } } };
const debye = (c) => Math.sqrt((eps * RT) / (2 * F * F * c));
// two plates, or one facing a bath; CH: a capacitance between the plate and the solution
const cell = ({ c, L, CH, facing = 'plate' }, grid) => {
  const plate = CH ? { V: 0, capacitance: { C: CH, zeroCharge: 0 } } : { V: 0, phi: { type: 'pinned', zeroCharge: 0 } };
  return compile({ T, library: [salt], regions: [{ name: 'cell', material: 'water', length: L, c0: { 'K+': c, 'Cl-': c } }],
    contacts: { left: facing === 'bath' ? bath({ 'K+': c, 'Cl-': c }, { reference: 'phi', V: 0 }) : plate, right: plate }, ...(grid && { grid }) });
};
// V across the gap and the layer: the plate's charge, 2ε/λ·V_T·sinh(u/2), and the two in series' capacitance
function gouyChapmanStern(c, V, CH) {
  const lambda = debye(c), q = (u) => ((2 * eps * VT) / lambda) * Math.sinh(u / 2);
  let lo = 0, hi = Math.abs(V) / VT;
  for (let k = 0; k < 100; k++) { const u = (lo + hi) / 2; if (u * VT + (CH ? q(u) / CH : 0) > Math.abs(V)) hi = u; else lo = u; }
  const Cd = (eps / lambda) * Math.cosh(hi / 2);
  return { q: Math.sign(V) * q(hi), C: 1 / ((CH ? 1 / CH : 0) + 1 / Cd) };
}
// Macdonald's Z at zero charge and a Laplace rate s: n plates, each d from the middle or from the bath
function macdonald(s, { c, L, CH, facing }) {
  const lambda = debye(c), n = facing === 'bath' ? 1 : 2, d = L / n, k = cx.div(cx.sqrt(cx.add([1, 0], cx.mul(s, [(lambda * lambda) / D, 0]))), [lambda, 0]), k2 = cx.mul(k, k);
  let z = cx.add(cx.div([d, 0], cx.mul([eps * D, 0], k2)), cx.div(cx.tanh(cx.mul(k, [d, 0])), cx.mul(cx.mul(s, [eps * lambda * lambda, 0]), cx.mul(k2, k))));
  if (CH) z = cx.add(z, cx.div([1, 0], cx.mul(s, [CH, 0])));
  return cx.mul([n, 0], z);
}
// the rate a plate charges at, Z's zero: s = −D(1/λ² − k²), d/ε + 1/C_H = (kd − tanh kd)/(ελ²k³)
function charging({ c, L, CH, facing }) {
  const lambda = debye(c), d = facing === 'bath' ? L : L / 2, g = (k) => d / eps + (CH ? 1 / CH : 0) - (k * d - Math.tanh(k * d)) / (eps * lambda * lambda * k * k * k);
  let lo = 1e-9 / lambda, hi = 1 / lambda;
  for (let j = 0; j < 100; j++) { const k = (lo + hi) / 2; if (g(k) > 0) hi = k; else lo = k; }
  return D * (1 / lambda - hi) * (1 / lambda + hi);
}
// the charge a step of V has left at t: V/(s²Z) inverted on Euler's path (Abate and Whitt's weights)
function stepCharge(V, t, p) {
  const M = 14, f = (s) => cx.div([V, 0], cx.mul(cx.mul(s, s), macdonald(s, p)))[0], w = new Float64Array(2 * M + 1).fill(1);
  w[0] = 0.5;
  for (let k = 0, b = 1, sum = 0; k < M; k++) { sum += b / 2 ** M; w[2 * M - k] = sum; b = (b * (M - k)) / (k + 1); }
  let sum = 0;
  for (let k = 0; k <= 2 * M; k++) sum += (k % 2 ? -1 : 1) * w[k] * f([(M * Math.LN10) / (3 * t), (Math.PI * k) / t]);
  return (10 ** (M / 3) / t) * sum;
}

test('every reading a coarse grid puts off is spoken of, in every verb, and none it has right, over random blocking cells', () => {
  const r = rng(27), tally = new Map(), silent = [], wrongly = [];
  // (said of a layer: a warning a page shows, or a failed check; crowding past what a solution holds is said its own way)
  const said = (q) => (q.warnings ?? []).filter((w) => !w.note && /^(grid\.|statistics\.concentrated)/.test(w.code));
  const judge = (verb, what, off, spoken) => {
    const t = tally.get(verb) ?? { of: 0, off: 0, right: 0 };
    tally.set(verb, t);
    t.of++;
    assert.ok(Number.isFinite(off), `${verb} ${what}: ${off}`);
    if (off > 0.05) { t.off++; if (!spoken) silent.push(`${verb} ${off.toPrecision(3)} off: ${what}`); }
    if (off < 0.01) { t.right++; if (spoken) wrongly.push(`${verb} right to ${off.toPrecision(2)}: ${what}`); }
  };
  for (let n = 0; n < 36; n++) {
    const c = r.log(-1, 3), lambda = debye(c), L = Math.min(1e-3, lambda * r.log(1.6, 5)), p = { c, L, facing: r.pick(['plate', 'bath']), ...(r.chance(0.5) && { CH: r.log(-1.3, 0) }) };
    const grid = r.chance(0.35) ? undefined : { hmin: Math.min(L / 60, lambda * r.log(-1.7, 1.3)), hmax: L / r.pick([20, 50]), ratio: r.pick([1.1, 1.2, 1.35]) };
    const V = r.pick([0, 0, 1e-5, 1e-3, 0.05, 0.15]), one = p.facing === 'bath', dev = cell(p, grid), s = dev.solve({ V: { right: V } });
    const what = `${c.toPrecision(3)} mol/m³, ${(L / lambda).toPrecision(3)} λ long, ${p.facing}, C_H ${p.CH?.toPrecision(2) ?? '-'}, ${V} V, grid ${JSON.stringify(grid)}`;
    assert.ok(s.ok, `${what}: ${s.reason}`);
    // (a closed cell so short that its layers take its salt isn't Gouy and Chapman's)
    if (!one && Math.abs(V) > 0.01 && L < 300 * lambda) continue;
    const want = gouyChapmanStern(c, one ? V : V / 2, p.CH), report = check(s, { order: false });
    if (V) judge('solve', what, Math.abs(s.terminals.right.charge / want.q - 1), said(s).length);
    if (V) judge('check', what, Math.abs(s.terminals.right.charge / want.q - 1), !report.ok || said(s).some((w) => w.code === 'statistics.concentrated'));
    if (V) {
      // between the plates' charging and the salt's own diffusion, the differential capacitance
      const omega = 1e-2 * ((D / (L * lambda)) / 2);
      if (omega * L * L < 20 * D) continue;
      const z = dev.impedance({ from: s, omega: [omega] });
      judge('impedance at a charge', what, Math.abs(-1 / (omega * z.Z.im[0]) / (one ? want.C : want.C / 2) - 1), said(z).length);
      continue;
    }
    const rate = charging(p);
    for (const times of [1e-2, 1, 100]) {
      const omega = rate * times, z = dev.impedance({ from: s, omega: [omega] }), true_ = macdonald([0, omega], p), off = cx.abs(cx.sub(cx.div([z.Z.re[0], z.Z.im[0]], true_), [1, 0]));
      judge('impedance at none', `${what}, ω ${times} of the charging rate`, off, said(z).length);
    }
    // (held at V: the charging mode and the salt's diffusion, D(kπ/L)² between plates, D((k + ½)π/L)² from a bath)
    const st = dev.stability({ from: s, modes: 3 }), rates = [rate, ...Array.from({ length: 40 }, (_, k) => D * ((Math.PI * (one ? k + 0.5 : k + 1)) / L) ** 2)];
    judge('stability', what, st.modes.reduce((m, q) => Math.max(m, rates.reduce((b, x) => Math.min(b, Math.abs(-q.re / x - 1)), Infinity)), 0), said(st).length);
    for (const times of [0.03, 1]) {
      const a = dev.advance({ from: s, by: times / rate, V: { right: 1e-4 } });
      assert.ok(a.ok, `${what}: ${a.reason}`);
      const off = Math.abs(a.terminals.right.charge / stepCharge(1e-4, times / rate, p) - 1);
      // (a step's grid.debye comes early, before the layer has filled: judged where the reading is off)
      judge('advance', what, off, off > 0.05 && said(a).length);
    }
    const b = dev.branch({ from: s, terminal: 'right', to: 0.02, stability: false }), end = b.points.at(-1);
    assert.ok(b.ok, `${what}: ${b.reason}`);
    if (one || L > 300 * lambda) judge('branch', what, Math.abs(dev.solve({ from: end.state }).terminals.right.charge / gouyChapmanStern(c, one ? end.V : end.V / 2, p.CH).q - 1), said(b).length);
  }
  const judged = [...tally].map(([verb, { of, off, right }]) => `${verb}: ${of} judged, ${off} off by over 5%, ${right} right to 1%`).join('; ');
  assert.deepEqual(silent, [], judged);
  // (grid.debye's own law is a measured worst, and speaks of a few plates at a charge that are right to 1%)
  assert.deepEqual(wrongly.filter((w) => /^(impedance at none|stability|check)/.test(w)), [], judged);
  for (const [verb, least] of [['solve', 5], ['check', 5], ['impedance at none', 10], ['impedance at a charge', 3], ['advance', 4], ['branch', 4]]) assert.ok(tally.get(verb).off >= least && tally.get(verb).right >= 1, judged);
});

test('how far off: the impedance of a plate at its zero of charge, from 450 times too small to 3%, as Macdonald\'s; the regrid in the warning mends it', () => {
  const lambda = debye(10);
  for (const [p, grid] of [[{ c: 100, L: 1e-3 }], [{ c: 10, L: 1e-4, CH: 0.2 }], [{ c: 10, L: 1e-4, CH: 0.2, facing: 'bath' }], [{ c: 10, L: 200 * lambda }, { hmin: lambda, hmax: 5 * lambda }], [{ c: 10, L: 200 * lambda }, { hmin: lambda / 2, hmax: 5 * lambda }]]) {
    const dev = cell(p, grid), rate = charging(p), f = (w) => w / (2 * Math.PI);
    for (const times of [1e-3, 1]) {
      const read = (d) => { const z = d.impedance({ from: d.solve(), f: [f(rate * times)] }); return { z, off: cx.abs(cx.sub(cx.div(macdonald([0, rate * times], p), [z.Z.re[0], z.Z.im[0]]), [1, 0])) }; };
      const { z, off } = read(dev), [w] = z.warnings;
      assert.equal(w?.code, 'grid.debye');
      assert.equal(w.signal, true);
      assert.equal(w.kind, 'plate', 'the sort of layer, as anywhere');
      assert.ok(Math.abs(w.error / off - 1) < 0.01, `${JSON.stringify(p)}, ω ${times}/τ: said ${w.error}, is ${off}`);
      const mended = read(dev.regrid(w.regrid));
      assert.ok(mended.off < SIGNAL_ERROR, `after the regrid ${mended.off}`);
      assert.deepEqual(mended.z.warnings, []);
    }
  }
  // the words: the whole sweep's worst frequency, and where it stops mattering
  const dev = cell({ c: 100, L: 1e-3 }), z = dev.impedance({ from: dev.solve(), f: [1e6, 1e4, 1] });
  assert.match(z.warnings[0].message, /^The impedance reads 400 times too small at 1 Hz, and is over 2% off up to 10000 Hz: the grid this was calculated on is too coarse for the layer of charge a small signal drives at the left end of region 'cell' and at the right end of region 'cell', about 0\.96 nm thick\. \(grid\.debye\)$/);
  assert.match(z.warnings[0].fix, /^Use dev\.regrid\(warning\.regrid\), or in region 'cell' grid: \{ hmin: /);
  // (only the fast one: the plates hardly matter there, and nothing is said)
  assert.deepEqual(dev.impedance({ from: dev.solve(), f: [1e6] }).warnings, []);
});

test('a mode the layer slows says so: the charging rate of a short cell, against Macdonald\'s zero', () => {
  const lambda = debye(10);
  for (const p of [{ c: 10, L: 30 * lambda }, { c: 10, L: 30 * lambda, facing: 'bath', CH: 0.2 }]) {
    const dev = cell(p, { hmin: lambda, hmax: lambda }), st = dev.stability({ from: dev.solve() }), rate = charging(p), [w] = st.warnings;
    assert.match(w?.message ?? '', /^The mode at -[\d.e+]+ per second reads about [\d.]+% off: /);
    assert.deepEqual([w.signal, w.kind], [true, 'plate']);
    const named = Number(/The mode at (-[\d.e+]+)/.exec(w.message)[1]), mode = st.modes.find((q) => Math.abs(q.re / named - 1) < 5e-3);
    assert.ok(Math.abs(w.error / (rate / -mode.re - 1) - 1) < 0.15, `said ${w.error}, is ${rate / -mode.re - 1}`);
    assert.deepEqual(dev.regrid(w.regrid).stability({ from: dev.regrid(w.regrid).solve() }).warnings, []);
  }
});

test('a layer\'s elastance: the box scheme\'s √(1 + (h/2λ)²) on an even grid, tanh and coth beyond it, and a falling κ² by fine slabs', () => {
  const slab = (h, kappa2) => ({ h, eps: 1, near: (kappa2 * h) / 2, far: (kappa2 * h) / 2, across: [kappa2, kappa2] });
  for (const h of [0.01, 0.3, 2, 100]) {
    const n = Math.ceil(60 / h) + 2, { grid, exact } = layerElastance(Array.from({ length: n }, () => slab(h, 1)));
    assert.ok(Math.abs(grid * Math.sqrt(1 + (h * h) / 4) - 1) < 1e-12 && Math.abs(exact - 1) < 1e-12, `h ${h}: ${grid}, ${exact}`);
  }
  assert.ok(Math.abs(layerElastance([slab(0.7, 1)]).exact - Math.tanh(0.7)) < 1e-15);
  // κ² = e^{−x} over two cells, against two thousand
  const cells = (n) => Array.from({ length: n }, (_, k) => { const h = 2 / n, a = Math.exp(-2 + k * h), b = Math.exp(-2 + (k + 1) * h); return { h, eps: 1, near: (b * h) / 2, far: (a * h) / 2, across: [a, b] }; });
  assert.ok(Math.abs(layerElastance(cells(2)).exact / layerElastance(cells(2000)).exact - 1) < 2e-3);
});
