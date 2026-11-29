// A face's gates follow the layer's own drop, φ_R − φ_L − dipole (= −D/C), not the Galvani
// difference between the two materials' anchorings. One physical device described two ways: a
// membrane between two identical solutions, clamped, with the right side's material either the
// same as the left or the same water with every ion's μ° raised by z·F·δ and the face's dipole set
// to −δ. That only relabels φ on the right (φ → φ − δ): every μ̄, concentration and the membrane's
// charge are the same, so the gates and the current must be too. Before the fix the gate read the
// relabelled φ: n = 0.5426, 0.1745, 0.8027 at δ = 0, +25, −25 mV, and the current differed 450×
// (the 2.0 face-design review, ~/.cache/driftlet-claude/2.0/stage2/a0-review/gate-gauge-repro.mjs).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Device, FARADAY } from '../src/index.js';
import { build, layer, bath, aqueous } from '../src/kit.js';

const T = 273.15 + 6.3, mV = 1e-3, IONS = ['Na+', 'K+', 'Cl-'], z = { 'Na+': 1, 'K+': 1, 'Cl-': -1 };
const n = { alpha: { type: 'expLinear', rate: 100, midpoint: -55 * mV, scale: 10 * mV }, beta: { type: 'exp', rate: 125, midpoint: -65 * mV, scale: -80 * mV } };
const inside = { 'Na+': 100, 'K+': 100, 'Cl-': 200 }, outside = { 'Na+': 100, 'K+': 10, 'Cl-': 110 };

function device(delta, V) {
  const w = aqueous(IONS, { epsr: 0 });
  const w2 = structuredClone(w.materials.water);
  for (const s of IONS) w2.species[s].mu0 = (w2.species[s].mu0 ?? 0) + z[s] * FARADAY * delta;
  w.materials.water2 = w2;
  const face = { phi: { type: 'capacitive', C: 0.01 }, gates: { n }, species: { 'K+': { type: 'permeability', P: 1e-9, gates: { n: 4 } }, 'Na+': 'blocked', 'Cl-': 'blocked' } };
  if (delta !== null) face.dipole = -delta;
  return build({ T, library: [w], stack: [bath(outside, 'Cl-'), layer('water', 1e-6, { c0: outside }), face, layer(delta === null ? 'water' : 'water2', 1e-6, { c0: inside }), bath(inside, 'Cl-', V)], grid: { hmin: 50e-9, hmax: 200e-9 } });
}

test('a face gate reads the layer drop, so relabelling one side’s φ changes no gate or current', () => {
  const V = -65 * mV, read = (delta) => {
    const sol = new Device(device(delta, V)).solve(), face = sol.interfaces[0];
    assert.ok(sol.converged, `δ = ${delta}`);
    return { gate: face.gates.n, D: face.D, I: sol.contacts.right.current };
  };
  const base = read(null);
  for (const delta of [0, 25 * mV, -25 * mV]) {
    const r = read(delta);
    assert.ok(Math.abs(r.D - base.D) <= 1e-9 * Math.abs(base.D), `δ = ${delta}: charge ${r.D} vs ${base.D}`);
    assert.ok(Math.abs(r.gate - base.gate) <= 1e-9, `δ = ${delta}: gate n ${r.gate} vs ${base.gate}`);
    assert.ok(Math.abs(r.I - base.I) <= 1e-7 * Math.abs(base.I), `δ = ${delta}: current ${r.I} vs ${base.I}`);
  }
});
