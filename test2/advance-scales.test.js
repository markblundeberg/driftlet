// What each potential's tolerance is (advance.js's head, "What rtol promises"): (rtol + atol) RT, weighed up
// where concentrationAtol holds a trace's level (an amount under concentrationAtol × its box / rtol is held to
// that floor, on its level as on its amount) or where a potential has moved past 40 RT since the promise began
// (electrode.test.js, the Fe cell past its fold). Here concentrationAtol. A level is an unknown and its amount a
// function of it, so a level held to (rtol + atol) RT absolute holds its species' amount relative to itself:
// the default, no floor, every amount relative to itself. Set, the floor reaches the level too (the free
// junction's 1 nM traces at a floor on the amount alone ran 2,129 steps, bit for bit the default's:
// 2.0/promise-scales). It is a concentration (mol/m³; a surface species' mol/m²), times each store's box, so
// the same value is the same floor on any grid (per box in mol/m², it was a floor twice as high in
// concentration on a grid twice as fine, and a default of 1e-30 mol/m² a box let a seed under it drift:
// 2.0/review-dec3b's F1, below).
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';

// The CsF | NaCl free-diffusion junction on 100 cells of 4 µm: Cs⁺ and F⁻ at 1 nM (4e-12 mol/m² a box) where
// the other bath holds them, stand-ins for zero
function junction() {
  const ions = { Na: [1, 50.11], Cl: [-1, 76.31], Cs: [1, 77.3], F: [-1, 55.4] }, T = 293.15, L = 400e-6, w = 4e-6;
  const D = Object.fromEntries(Object.entries(ions).map(([n, [z, l]]) => [n, (l * 1e-4 * GAS_CONSTANT * T) / (Math.abs(z) * FARADAY * FARADAY)]));
  const names = Object.keys(ions), cl = { Na: 10, Cl: 10, Cs: 135, F: 135 }, cr = { Na: 145, Cl: 145, Cs: 1e-6, F: 1e-6 };
  return compile({ T, species: names.map((n) => ({ name: n, z: ions[n][0], cRef: 1000 })), materials: { water: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: D[n], mu0: 0 }])) } },
    grid: { hmin: w, hmax: w }, regions: [{ name: 'zone', material: 'water', length: L, c0: Object.fromEntries(names.map((n) => [n, { x: [0, L / 2 - w, L / 2 + w, L], values: [cl[n], cl[n], cr[n], cr[n]] }])) }],
    contacts: { left: { V: 0, bath: { c: cl, reference: 'Cl' } }, right: { I: 0, bath: { c: cr, reference: 'Cl' } } } });
}

test('concentrationAtol acts on a level: the free junction\'s 1 nM traces, a floor of 2.5 nM set, take half the steps, each amount within rtol of itself + the floor, the majority untouched; a map sets it by species', () => {
  const dev = junction(), t1 = 0.01, rtol = 1e-3, floor = 2.5e-6;
  // (the reference at rtol 1e-5, its traces held to 2.5e-8 mol/m³: within 1% of the scale of rtol 1e-6's, the
  // ratios below to 2 digits)
  const ref = dev.advance({ to: t1, rtol: 1e-5, numerics: { concentrationAtol: 2.5e-8 } }), def = dev.advance({ to: t1 }), r = dev.advance({ to: t1, numerics: { concentrationAtol: floor } });
  for (const x of [ref, def, r]) assert.ok(x.ok, x.reason);
  const off = (x, n, a) => Math.max(...Array.from(x.c[n], (c, j) => Math.abs(c - ref.c[n][j]) / (rtol * Math.abs(ref.c[n][j]) + a)));
  // at the default (no floor), each trace held to rtol of itself: 624 steps, Cs⁺ 1.03× off at its foot. At
  // 2.5 nM, 2.5× a trace: 297 steps, Cs⁺ and F⁻ 0.36× and 0.32× of rtol·c + the floor (3.0× and 2.4× of
  // rtol·c alone, at their feet: what the floor gives up), Na⁺ 6.5e-3× of rtol·c
  assert.ok(r.diagnostics.accepted < 0.6 * def.diagnostics.accepted, `${r.diagnostics.accepted} steps against the default's ${def.diagnostics.accepted}`);
  for (const n of ['Cs', 'F']) {
    assert.ok(off(r, n, floor) <= 1, `${n}: ${off(r, n, floor).toFixed(3)}× rtol·c + concentrationAtol`);
    assert.ok(off(r, n, 0) > 1.5, `${n}: ${off(r, n, 0).toFixed(3)}× rtol·c, the floor's own share`);
    assert.ok(off(def, n, 0) <= 2, `${n} at the default: ${off(def, n, 0).toFixed(3)}× rtol·c`);
  }
  assert.ok(off(r, 'Na', 0) < 0.03, `Na: ${off(r, 'Na', 0)}× rtol·c`);
  // and its end state read so: a trace's level, its tolerance weighed by concentrationAtol, within its promise
  const s = r.diagnostics.currentPromise.state;
  assert.ok(s.row && s.by === 'concentrationAtol' && s.weight > 1 && s.ratio <= 2, JSON.stringify(s));
  // by species: Cs⁺ given the floor, F⁻ none, so F⁻ is held to rtol of itself, and its foot sets the steps
  const m = dev.advance({ to: t1, numerics: { concentrationAtol: { Cs: floor } } });
  assert.ok(m.ok, m.reason);
  assert.ok(off(m, 'Cs', floor) <= 1, `Cs: ${off(m, 'Cs', floor).toFixed(3)}× rtol·c + the floor`);
  assert.ok(off(m, 'F', 0) <= 2, `F, no floor: ${off(m, 'F', 0).toFixed(3)}× rtol·c`);
  assert.ok(m.diagnostics.accepted > 1.5 * r.diagnostics.accepted, `${m.diagnostics.accepted} steps, F⁻ held, against ${r.diagnostics.accepted} with both floored`);
  // and the map floors what it names (2.0/review-dec3c's F4: the assertions above all held with the map
  // ignored, the default's run): Cs⁺ floored alone saves steps, 572 against the default's 624, and a map naming
  // both is the number's run to the bit (297; Na⁺ and Cl⁻, unnamed, keep the default's floor, which binds
  // nothing at 10–145 mol/m³)
  assert.ok(m.diagnostics.accepted < 0.95 * def.diagnostics.accepted, `${m.diagnostics.accepted} steps with Cs⁺ floored, the default's ${def.diagnostics.accepted}`);
  const both = dev.advance({ to: t1, numerics: { concentrationAtol: { Cs: floor, F: floor } } });
  assert.ok(both.ok, both.reason);
  assert.equal(both.diagnostics.accepted, r.diagnostics.accepted);
  for (const n of ['Na', 'Cl', 'Cs', 'F']) assert.ok(both.c[n].every((v, j) => v === r.c[n][j]), `${n}: { Cs, F } is the number's run`);
  const stray = dev.advance({ to: t1, numerics: { concentrationAtol: { Cs: floor, K: floor } } });
  assert.ok(!stray.ok && /concentrationAtol names 'K', no bulk species of this device/.test(stray.reason), stray.reason);
});

// A species a map leaves out is judged as with no concentrationAtol at all, the amount check's own floor (1e-30
// mol/m² a box) included, so {} is the option omitted and flooring one species changes no other's (2.0/review-
// dec3c's F8, the maintainer's decision of 3 Dec). That floor binds the amount check on amounts so small that
// κ·rtol of them is under it: on the reverse diode at rtol 1e-3, electrons at 1e-25 mol/m² a box, 512 steps
// with it and 513 without (on the open base at rtol 1e-6, minority carriers at 1e-24–6e-23, 3.6% more
// factorizations without it). Before, any map dropped it for every species.
test('a map leaves the species it doesn\'t name as with no concentrationAtol: {} is the option omitted, and flooring holes keeps the electrons\' default floor', async () => {
  const { compile: lower } = await import('../src2/compile.js'), { solve } = await import('../src2/steady.js'), { advance } = await import('../src2/advance.js');
  const fx = await import('./slice-fixtures.js');
  const m = lower(fx.diode({ Va: -1 })), s = solve(m, null, { V: { left: -1 } });
  assert.ok(s.ok, s.reason);
  const run = (c) => { const a = advance(m, { ...s.state, time: 0 }, { V: { left: -1.1 } }, { t1: 1e-7, rtol: 1e-3, ...(c !== undefined && { concentrationAtol: c }) }); assert.ok(a.ok, a.reason); return a; };
  const omitted = run(undefined), none = run({}), holes = run({ 'h+': 0 }), electrons = run({ 'e-': 0 }), zero = run(0);
  assert.ok(none.state.u.every((v, i) => Object.is(v, omitted.state.u[i]) && Object.is(none.state.uLo[i], omitted.state.uLo[i])), '{} is the option omitted, to the bit');
  // (where the floor binds: the electrons' without it, given 0 by name or as a number, takes a step more)
  assert.equal(zero.diagnostics.accepted, omitted.diagnostics.accepted + 1, `0: ${zero.diagnostics.accepted} steps against ${omitted.diagnostics.accepted}`);
  assert.equal(electrons.diagnostics.accepted, zero.diagnostics.accepted, '{ e-: 0 } drops the electrons\' floor');
  assert.equal(holes.diagnostics.accepted, omitted.diagnostics.accepted, '{ h+: 0 } keeps the electrons\' floor');
});

// concentrationAtol is a bulk concentration (mol/m³), times each bulk box: a surface store (a bulk ion's adsorbed
// amount, a diffuse layer's excess, a port's or face's surface species) is mol/m², and the number read there as
// mol/m² was a conversion length of 1 m: 1e-3 mol/m³, 1 µM, a floor of 1e-3 mol/m² on an adsorbate of 1e-6
// mol/m² of sites, about 60 monolayers where a monolayer is ~1.7e-5. Those stores take no floor from it (the
// maintainer's decision of 3 Dec), and here, where the bulk is far above 1e-3/rtol, it changes nothing:
// before, 349 steps against 368, the state's worst row moved off the adsorbate (2.0/review-dec3c's F8).
test('concentrationAtol floors no surface store: 1 µM on a salt cell with an adsorbate and diffuse layers is the call without it, to the bit', async () => {
  const { compile: lower } = await import('../src2/compile.js'), { solve } = await import('../src2/steady.js'), { advance } = await import('../src2/advance.js');
  const { saltCell } = await import('./diffuse-fixtures.js');
  const m = lower(saltCell({ V: 0, inner: { right: { C: 0.8, adsorbates: { 'Cl-': { k: 1e-3, mu0: -6000, sites: 1e-6, g: 0 } } } } })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  assert.ok(m.layout.stores.some((st) => /^ads@/.test(st.id)) && m.layout.stores.some((st) => /^diffuse@/.test(st.id)), 'an adsorbate and diffuse layers');
  const run = (o) => { const a = advance(m, s.state, { V: { right: 0.1 } }, { t1: 1e-3, ...o }); assert.ok(a.ok, a.reason); return a; };
  const plain = run({});
  for (const c of [1e-3, { 'Cl-': 1e-3 }]) {
    const a = run({ concentrationAtol: c });
    assert.equal(a.diagnostics.accepted, plain.diagnostics.accepted, `${JSON.stringify(c)}: ${a.diagnostics.accepted} steps against ${plain.diagnostics.accepted}`);
    assert.ok(a.state.u.every((v, i) => Object.is(v, plain.state.u[i])), `${JSON.stringify(c)}: the same state`);
  }
});

// Autocatalysis from a seed (2.0/review-dec3b's F1): A + X = W, W = 2X, so X grows as e^(0.998 t) while A
// lasts, seeded at 1e-30 mol/m³. Under a default floor of 1e-30 mol/m² a box (1e-27 a box of rtol), the seed's
// level went unheld until X passed it near 23 s: ln X at 20 s came out 0.81 RT high and X 2.2× high at 66 s,
// warned with the wrong remedy (a tighter rtol: +0.62 RT at 1e-4, +0.80 at 1e-5). No floor by default: within
// rtol of itself. A floor set over the seed is said to be the cause.
function seed() {
  const RT = GAS_CONSTANT * 298.15, sp = (mu0) => ({ D: 1e-9, mu0, cRef: 1 }), X0 = 1e-30;
  return compile({ T: 298.15, species: ['A', 'X', 'W'].map((name) => ({ name, z: 0 })),
    materials: { film: { epsr: 10, species: { A: sp(30 * RT), X: sp(0), W: sp(15 * RT) } } },
    regions: [{ name: 'film', material: 'film', length: 1e-6, c0: { A: 1, X: X0, W: X0 / 1e3 }, grid: { minCells: 8 } }],
    bulkReactions: [{ equation: 'A + X = W', kf: { film: 1 } }, { equation: 'W = 2 X', kf: { film: 1e3 } }],
    contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } } });
}

test('no floor by default: a seed at 1e-30 mol/m³ that grows 1e8-fold is held to rtol of itself, unwarned; a floor set over it is named as the cause', () => {
  const dev = seed(), lnX = (r) => Math.log(r.c.X[4]);
  // (the reference at rtol 1e-6: ln X = −49.11743; Fable's, by the growth rate from a visible seed, −49.118)
  const ref = dev.advance({ to: 20, rtol: 1e-6 }), def = dev.advance({ to: 20 });
  for (const x of [ref, def]) assert.ok(x.ok, x.reason);
  // −49.11561, 1.8e-3 RT off, its state read 1.82× after one rerun (as merged at 1e-30 mol/m² a box: −48.310)
  assert.ok(Math.abs(lnX(def) - lnX(ref)) <= 3 * 1.001e-3, `ln X ${lnX(def)} against ${lnX(ref)}`);
  assert.deepEqual(def.warnings.filter((w) => w.code === 'advance.state-error'), []);
  // a floor of 1e-20 mol/m³ set, 1e10 over the seed: its level held to the floor's share, ln X 3.2 RT off,
  // and said, naming concentrationAtol as what holds it
  const f = dev.advance({ to: 20, numerics: { concentrationAtol: 1e-20 } });
  assert.ok(f.ok, f.reason);
  const w = f.warnings.filter((x) => x.code === 'advance.state-error');
  assert.equal(w.length, 1, JSON.stringify(f.warnings));
  assert.ok(w[0].floored && /a lower concentrationAtol holds it \(a tighter rtol doesn't\)/.test(w[0].message) && !/a tighter rtol holds it/.test(w[0].message), w[0].message);
});

// The excursion's gauge (2.0/promise-followup, Neon's question): a potential's motion is measured against each
// terminal held at a voltage (a level's against z times its V̂, as the electrical gauge moves them), the least
// over them. Measured from a fixed ground, the same diode stepped by −3 V loosened 232 rows grounded at one end
// and 238 at the other, at a weight of 2.9; now 147 either way, at 1.78. And it is a peak hold: back at 0 V the
// rows it loosened stay loose until a solve starts the promise again (advance.js's head).
test('which end is grounded doesn\'t decide which potentials are loose: a diode stepped by −3 V either way loosens the same rows, and keeps them loose on its way back', async () => {
  const { compile: lower } = await import('../src2/compile.js'), { solve } = await import('../src2/steady.js'), { advance, excursionRefs } = await import('../src2/advance.js');
  const fx = await import('./slice-fixtures.js');
  const m = lower(fx.diode({ Va: 0 })), s0 = solve(m, null, { V: { left: 0, right: 0 } });
  assert.ok(s0.ok, s0.reason);
  // each potential row's least excursion over the columns advance counts (the terminals driven by a voltage), in RT
  const L = m.layout, counts = excursionRefs(m), nRef = counts.length;
  assert.deepEqual(Array.from(counts), [1, 1, 0], 'both ends held at a voltage, the ground not counted');
  const least = (st) => Array.from({ length: L.n }, (_, r) => (['phi', 'level', 'V'].includes(L.kind[r]) ? Math.min(...Array.from(counts).flatMap((h, t) => (h ? [st.carried.excursion.most[r * nRef + t]] : []))) : 0));
  const runs = [{ left: -3, right: 0 }, { left: 0, right: 3 }].map((V) => { const r = advance(m, s0.state, { V }, { t1: 1e-9 }); assert.ok(r.ok, r.reason); return r; });
  const [a, b] = runs.map((r) => least(r.state)), loose = (x) => x.flatMap((v, r) => (v > 40 ? [r] : []));
  assert.ok(loose(a).length > 100, `${loose(a).length} rows past 40 RT`);
  assert.deepEqual(loose(a), loose(b), 'the same rows loose, grounded at either end');
  // (each to within the two runs' own difference, their steps the same but their rounding not: 1.4e-7 RT)
  const apart = Math.max(...a.map((v, r) => Math.abs(v - b[r])));
  assert.ok(apart < 1e-5, `each row's excursion the same, to ${apart} RT`);
  // A source behind a series R is a voltage reference too (2.0/review-dec3c's F5): counted against the held
  // terminal alone, a negligible R on one end loosened 239 or 233 rows at 2.90, by which end had it. Its column
  // is measured against its terminal's V̂, which tracks the source to I·R and, passing no impulse, moves with the
  // device through the jump (against the source itself the jump's instant read 116 RT for every row, a peak
  // the RC time of femtoseconds then undid). Now 147 rows at 1.78 with either end, or both, behind R.
  for (const [where, R] of [['right', { right: 1e-12 }], ['left', { left: 1e-12 }]]) {
    const d = fx.diode({ Va: 0 }), mR = lower({ ...d, contacts: Object.fromEntries(Object.entries(d.contacts).map(([k, c]) => [k, R[k] ? { ...c, R: R[k] } : c])) });
    const sR = solve(mR, null, { V: { left: 0, right: 0 } });
    assert.ok(sR.ok, sR.reason);
    assert.deepEqual(Array.from(excursionRefs(mR)), [1, 1, 0], `${where} behind R: both ends count`);
    const r = advance(mR, sR.state, { V: { left: -3, right: 0 } }, { t1: 1e-9 });
    assert.ok(r.ok, r.reason);
    const nR = counts.length, ex = r.state.carried.excursion;
    // (the R terminal's own V̂ row aside, which the held device lacks)
    const rows = Array.from({ length: mR.layout.n }, (_, k) => k).filter((k) => ['phi', 'level'].includes(mR.layout.kind[k]));
    const leastR = rows.map((k) => Math.min(ex.most[k * nR], ex.most[k * nR + 1]));
    assert.deepEqual(rows.filter((_, i) => leastR[i] > 40).map((k) => mR.layout.keys[k]), loose(a).map((k) => L.keys[k]), `${where} behind R: the same rows loose as held`);
  }
  // back to 0 V for 1 µs: every potential back where it began, its excursion held (a peak hold)
  const back = advance(m, runs[0].state, { V: { left: 0, right: 0 } }, { t1: 1e-9 + 1e-6 });
  assert.ok(back.ok, back.reason);
  const c = least(back.state);
  assert.ok(c.every((v, r) => v >= a[r]) && Math.max(...c) / 40 > 1.5, `the loosest weight back at 0 V: ${Math.max(...c) / 40}`);
});
