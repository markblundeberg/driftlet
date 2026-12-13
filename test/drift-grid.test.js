// Grids under a strong field. Scharfetter–Gummel's flux is exact for a flux constant across a cell;
// where the flux varies along a cell longer than kT/(qE), the scheme's flux is the upstream-weighted
// average, first order, and acts as a diffusion (Pe/2)·coth(Pe/2) times the species' own along the drift
// (Pe the cell's drift in kT: docs/numerics.md, fluxes). A learner reads either consequence as physics: a
// hole packet spreading as if the Einstein relation were off by four, a photoconductor's gain above
// its physical limit. Each result says so (warning grid.drift, src/conditions.js), and check()'s grid
// item fails the photoconductor, whose recombination total moves 2% on a grid twice as fine.
//
// 2.0 differs from 1.x here: 1.x had no such warning, and its check compared a reaction's total above
// round-off alone; 2.0's first check floored every ledger term at 1e-6 of the largest current, which
// hid the minority carriers' recombination behind the majority's current (5e-6 against 83 mol/(m²·s)).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, AVOGADRO, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { ohmic, semiconductor, SEMICONDUCTORS, tabulate, check } from '../src/kit.js';

const T = 300, VT = (GAS_CONSTANT * T) / F;
const mun = SEMICONDUCTORS.Si.mun * 1e-4, mup = SEMICONDUCTORS.Si.mup * 1e-4;
const drift = (r) => r.warnings.filter((w) => w.code === 'grid.drift');
const enhancement = (Pe) => (Pe / 2) / Math.tanh(Pe / 2);

// the excess holes' amount, mean and variance on the nodes, by the trapezoid rule
const moments = (x, c, base) => {
  const m = [0, 0, 0];
  for (let g = 1; g < x.length; g++) {
    for (const k of [g - 1, g]) {
      const dp = (c[k] - base[k]) * ((x[g] - x[g - 1]) / 2);
      m[0] += dp;
      m[1] += dp * x[k];
      m[2] += dp * x[k] * x[k];
    }
  }
  return { amount: m[0], mean: m[1] / m[0], variance: m[2] / m[0] - (m[1] / m[0]) * (m[1] / m[0]) };
};

test('Haynes–Shockley in silicon at 100 V/cm: on cells of 7.7 kT the packet spreads (Pe/2)coth(Pe/2) = 3.9 times too fast, and says so; on cells of 0.77 kT, 1.05 times, silently', () => {
  // n-Si at 1e15 cm⁻³, a Gaussian of holes (σ₀ 20 µm, 1e-3 of N_D) laid down as c0 at 0.25 mm of a
  // 1 mm bar, the field 1e4 V/m pushing it toward +x; 0.5 µs later it has moved 225 µm and, at the
  // ambipolar D* (≈ D_p at low injection), grown to σ ≈ 39.5 µm. Whatever the grid, the variance grows
  // at 2·D*·(Pe/2)coth(Pe/2): the scheme's own diffusion, as the warning reads it.
  const L = 1e-3, E = 1e4, ND = units.perCm3(1e15), s0 = 20e-6, x0 = 0.25e-3, t = 0.5e-6;
  const bar = (h, c0) => ({
    T, library: [semiconductor('Si')],
    regions: [{ name: 'bar', material: 'Si', length: L, donors: ND, ...(c0 && { c0 }) }],
    contacts: { left: ohmic({ V: E * L }), right: ohmic({ V: 0 }) },
    grid: { hmin: h, hmax: h },
  });
  for (const [h, warned] of [[20e-6, true], [2e-6, false]]) {
    const rest = compile(bar(h)).solve();
    assert.ok(rest.ok, rest.reason);
    assert.deepEqual(drift(rest), [], 'at rest nothing drifts that varies');
    const mid = rest.x.length >> 1, n0 = rest.c['e-'][mid], p0 = rest.c['h+'][mid];
    const muStar = ((n0 - p0) * mun * mup) / (n0 * mun + p0 * mup), DStar = ((n0 + p0) * mun * mup * VT) / (n0 * mun + p0 * mup);
    const packet = (x) => p0 + 1e-3 * ND * Math.exp(-((x - x0) * (x - x0)) / (2 * s0 * s0));
    const dev = compile(bar(h, { 'h+': tabulate(packet, { x0: 0, x1: L, n: 4001 }) }));
    const s = dev.advance({ to: t, promise: false, numerics: { concentrationAtol: 1e-10 } });
    assert.ok(s.ok && s.done, s.reason);
    const a = moments(dev.x, dev.x.map(packet), rest.c['h+']), b = moments(s.x, s.c['h+'], rest.c['h+']);
    const Pe = (E * h) / VT, spread = (b.variance - a.variance) / (2 * DStar * t);
    // (on 10 Dec 2026: 3.8720 against 3.8716 at 20 µm, 1.0496 against 1.0494 at 2 µm)
    assert.ok(Math.abs(spread / enhancement(Pe) - 1) < 5e-3, `h ${h}: spread ${spread} of 2D*t, (Pe/2)coth(Pe/2) = ${enhancement(Pe)}`);
    assert.ok(Math.abs((b.mean - a.mean) / (muStar * E * t) - 1) < 5e-3, 'it drifts at μ*E whatever the grid');
    const w = drift(s);
    if (!warned) { assert.deepEqual(w.map((x) => x.message), [], `h ${h}`); continue; }
    assert.equal(w.length, 1, JSON.stringify(w.map((x) => x.message)));
    const [x] = w;
    assert.equal(x.species, 'h+');
    assert.match(x.detail, /^region 'bar': h\+ drifts through cells of 2e-5 m at 7\.7 kT each \(a field of 1e\+4 V\/m: kT\/\(qE\) is 2\.6e-6 m\)/);
    assert.ok(Math.abs(x.field / E - 1) < 1e-2, `field ${x.field}`);
    assert.ok(Math.abs(x.diffusion / enhancement(Pe) - 1) < 1e-2, `the diffusion it names, ${x.diffusion}, is the spreading measured`);
    // the hmax it names is under kT/(qE): on it the scheme is second order, the spread within 10% of D*
    assert.ok(x.hmax < VT / E && x.hmax > 0.2 * VT / E, `hmax ${x.hmax}`);
  }
});

// A lit n-Si bar between ohmic contacts (c's photoconductor in the cold round of 10 Dec 2026): G
// pairs, recombination at τ, holes swept to the left contact by the field. Its photocurrent at V, by
// the quasi-neutral picture: the excess holes p(x) solve D p'' + μ_p(V/L) p' − p/τ + G = 0 with p = 0
// at both ohmic ends, the electrons follow (Δn = Δp), and the current is V/∫dx/σ. At large V every
// carrier is swept out before it recombines, and the gain saturates at (μ_n + μ_p)/(2μ_p) = 2.17.
const Lpc = 300e-6, ND = units.perCm3(1e15), tau = 1e-6, G = 1e24 / AVOGADRO;
const photoconductor = (V, grid, rate = G) => ({
  T, library: [semiconductor('Si')],
  regions: [{ name: 'bar', material: 'Si', length: Lpc, donors: ND }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (tau * ND) } }],
  light: { lamp: { material: 'Si', rate } },
  grid,
});
const gainOf = (lit) => {
  const dark = compile(photoconductor(lit.terminals.right.V, ownGrid.get(lit), 0)).solve();
  assert.ok(dark.ok, dark.reason);
  return (lit.terminals.right.current - dark.terminals.right.current) / (F * lit.light.lamp.total);
};
const ownGrid = new WeakMap();
const litAt = (V, grid) => {
  const r = compile(photoconductor(V, grid)).solve();
  assert.ok(r.ok, r.reason);
  ownGrid.set(r, grid);
  return r;
};
function quasiNeutralGain(V) {
  const D = mup * VT, b = mup * (V / Lpc);
  const disc = Math.sqrt(b * b + (4 * D) / tau), r1 = (-b - disc) / (2 * D), r2 = (-b + disc) / (2 * D);
  // p = Gτ[1 − α e^{r1 x} − β e^{r2 (x − L)}], p(0) = p(L) = 0 (r1 < 0 < r2: neither exponential overflows)
  const e1 = Math.exp(r1 * Lpc), e2 = Math.exp(-r2 * Lpc), alpha = (1 - e2) / (1 - e1 * e2), beta = 1 - alpha * e1;
  const n = 200000;
  let resist = 0;
  for (let k = 0; k <= n; k++) {
    const x = (k / n) * Lpc, p = G * tau * (1 - alpha * Math.exp(r1 * x) - beta * Math.exp(r2 * (x - Lpc)));
    resist += ((k === 0 || k === n ? 0.5 : 1) * (Lpc / n)) / (F * (mun * (ND + p) + mup * p));
  }
  return (V / resist - (V * F * mun * ND) / Lpc) / (F * G * Lpc);
}

test("a photoconductor at 100 V on 25 µm cells: its gain past the physical limit is warned, and check()'s grid item fails it on the minority carriers' recombination", () => {
  const limit = (mun + mup) / (2 * mup), coarse = litAt(100, { hmin: 10e-9, hmax: 30e-6 });
  // (2.2978 on 10 Dec 2026, against the quasi-neutral picture's 2.1512; the warning's error 0.043)
  assert.ok(gainOf(coarse) > limit, `gain ${gainOf(coarse)}, the limit ${limit}`);
  const w = drift(coarse);
  assert.equal(w.length, 1, JSON.stringify(w.map((x) => x.message)));
  assert.equal(w[0].species, 'h+');
  assert.ok(w[0].error > 1e-2, `error ${w[0].error}`);
  const report = check(coarse), grid = report.items.find((it) => it.name === 'grid');
  assert.equal(grid.ok, false, grid.summary);
  assert.match(grid.summary, /e- \+ h\+ = 0/, 'the recombination total is what moved');
  assert.equal(report.ok, false);
});

test('the photoconductor on cells of 0.5 µm: no grid.drift, and the gain is the quasi-neutral picture\'s to 0.3%, from 1 to 100 V', () => {
  for (const V of [1, 100]) {
    const r = litAt(V, { hmin: 10e-9, hmax: Lpc / 600 }), gain = gainOf(r), theory = quasiNeutralGain(V);
    assert.deepEqual(drift(r).map((w) => w.message), [], `V ${V}`);
    // (1.15313 against 1.15334, 2.15524 against 2.15116 on 10 Dec 2026)
    assert.ok(Math.abs(gain / theory - 1) < 3e-3, `V ${V}: gain ${gain}, quasi-neutral ${theory}`);
  }
});

test("a lit GaAs junction whose photocarriers are swept across its depletion region on cells of 3 kT doesn't trip grid.drift: they are collected wherever the cell puts them", () => {
  // (bench/families.js semi 31: its electrons' flux varies by 1.8% of the largest within a cell, but
  // the concentration that moves is 4e-8 of the region's electrons, and check()'s grid passes)
  const dev = compile({
    T, library: [semiconductor('GaAs')],
    regions: [{ name: 'p', material: 'GaAs', length: 2.258e-7, acceptors: 0.3768 }, { name: 'n', material: 'GaAs', length: 1.409e-7, donors: 2.756 }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { GaAs: { tauN: 9.23e-6, tauP: 9.23e-6 } } }],
    light: { sun: { material: 'GaAs', flux: 0.004416, alpha: 2.0908e6, to: 3.667e-7 } },
    grid: { hmin: 8.08e-10, hmax: 1.243e-8, ratio: 1.1835 },
  });
  for (const V of [0, -0.44]) {
    const r = dev.solve({ V: { right: V } });
    assert.ok(r.ok, r.reason);
    assert.deepEqual(drift(r).map((w) => w.message), [], `V ${V}`);
  }
});

test("a diode just after a voltage jump doesn't trip grid.drift: its fluxes are far from balance, but nothing has had time to move", () => {
  // (a pn diode jumped 0.2 → −20 V and read 1e-15 s on, a tenth of its cells' transit time: every flux in
  // its depletion region is the jump's, and Scharfetter–Gummel's error over them, carried to the
  // concentrations at once, reads percents of the carriers; by 1e-15 s it has moved e·t, nothing: each
  // region's amounts agree with a grid four times finer to 0.7%)
  const N = units.perCm3(1e16), dev = compile({
    T, library: [semiconductor('Si')],
    regions: [{ name: 'p', material: 'Si', length: 2e-6, acceptors: N }, { name: 'n', material: 'Si', length: 2e-6, donors: N }],
    contacts: { left: ohmic({ V: 0.2 }), right: ohmic({ V: 0 }) },
  });
  const rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  const a = dev.advance({ from: rest, to: 1e-15, V: { left: -20 } });
  assert.ok(a.ok, a.reason);
  assert.deepEqual(drift(a).map((w) => w.message), []);
});

test('a reverse-biased diode whose depletion layer generates trips grid.drift, and the words are a steady state\'s: a current, no moving packet', () => {
  // SRH pairs swept out through cells of many kT: the current is 2.2% low on the default grid, against one of 20 nm cells
  const N = units.perCm3(1e16), diode = (grid) => compile({
    T, library: [semiconductor('Si')],
    regions: [{ name: 'p', material: 'Si', length: 2e-6, acceptors: N }, { name: 'n', material: 'Si', length: 2e-6, donors: N }],
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }],
    contacts: { left: ohmic({ V: -5 }), right: ohmic({ V: 0 }) }, ...(grid && { grid }),
  }).solve();
  const r = diode(), fine = diode({ hmin: 20e-9, hmax: 20e-9 }), off = Math.abs(r.terminals.right.current / fine.terminals.right.current - 1), [w] = drift(r);
  assert.ok(off > 0.01 && w && off < 3 * w.error && off > w.error / 3, `${off} off, said ${w?.error}`);
  assert.match(w.message, /^About [\d.]+% of the h\+ in region 'n' is drawn in the wrong place, and a current it carries can be off by about as much: /);
  assert.doesNotMatch(w.message, /packet/);
  assert.deepEqual(drift(fine), []);
});
