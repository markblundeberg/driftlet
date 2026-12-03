// What each potential's tolerance is (advance.js's head, "What rtol promises"): (rtol + atol) RT, weighed up
// where amountAtol holds a trace's level (an amount under amountAtol/rtol is held to amountAtol, on its level
// as on its amount) or where a potential has moved past 40 RT since the promise began (electrode.test.js, the
// Fe cell past its fold). Here amountAtol: a level is an unknown and its amount a function of it, so a level
// held to (rtol + atol) RT absolute held every ideal species' amount relative to itself, whatever amountAtol
// said (the free junction's 1 nM traces at amountAtol 1e-10 ran 2,129 steps, bit for bit the default's:
// 2.0/promise-scales).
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

test('amountAtol acts on a level: the free junction\'s 1 nM traces, a floor of 1e-11 mol/m² set, take half the steps, each amount within rtol of itself + amountAtol, the majority untouched', () => {
  const dev = junction(), t1 = 0.01, dx = 4e-6, rtol = 1e-3, floor = 1e-11;
  // (the reference at rtol 1e-5, its traces held to 1e-13: within 1% of the scale of rtol 1e-6's, the
  // ratios below to 2 digits)
  const ref = dev.advance({ to: t1, rtol: 1e-5, numerics: { amountAtol: 1e-13 } }), def = dev.advance({ to: t1 }), r = dev.advance({ to: t1, numerics: { amountAtol: floor } });
  for (const x of [ref, def, r]) assert.ok(x.ok, x.reason);
  const off = (x, n, a) => Math.max(...Array.from(x.c[n], (c, j) => Math.abs(c - ref.c[n][j]) / (rtol * Math.abs(ref.c[n][j]) + a / dx)));
  // at the default (1e-30, under every amount here), each trace held to rtol of itself: 624 steps, Cs⁺ 1.03× off
  // at its foot. At 1e-11, 2.5× a trace's box: 297 steps, Cs⁺ and F⁻ 0.36× and 0.32× of rtol·c + amountAtol/Δx
  // (3.0× and 2.4× of rtol·c alone, at their feet: what the floor gives up), Na⁺ 6.5e-3× of rtol·c
  assert.ok(r.diagnostics.accepted < 0.6 * def.diagnostics.accepted, `${r.diagnostics.accepted} steps against the default's ${def.diagnostics.accepted}`);
  for (const n of ['Cs', 'F']) {
    assert.ok(off(r, n, floor) <= 1, `${n}: ${off(r, n, floor).toFixed(3)}× rtol·c + amountAtol/Δx`);
    assert.ok(off(r, n, 0) > 1.5, `${n}: ${off(r, n, 0).toFixed(3)}× rtol·c, the floor's own share`);
    assert.ok(off(def, n, 0) <= 2, `${n} at the default: ${off(def, n, 0).toFixed(3)}× rtol·c`);
  }
  assert.ok(off(r, 'Na', 0) < 0.03, `Na: ${off(r, 'Na', 0)}× rtol·c`);
  // and its end state read so: a trace's level, its tolerance weighed by amountAtol, within its promise
  const s = r.diagnostics.currentPromise.state;
  assert.ok(s.row && s.by === 'amountAtol' && s.weight > 1 && s.ratio <= 2, JSON.stringify(s));
});
