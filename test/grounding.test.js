// A device with no terminal held at a voltage, one behind a series resistance and one at a current (advance): Kirchhoff's law sets the
// level of the whole device, on which no charge depends, so a step of any length has it, and a run is the same device's with
// that terminal held at V_s + I·R.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

const ok = (r, what = '') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} against ${b} (allowed ${tol})`);
const ion = (D) => ({ D, mu0: 0, cRef: 1000 }), plate = (zeroCharge) => ({ capacitance: { C: 0.1, zeroCharge } }), fast = { promise: false };

test('a blocking cell of two plates, one behind a resistance, the other at a current: V_s + I·R, whatever the resistance, and the cell between charged as at a held voltage', () => {
  for (const zero of [0.05, 0]) {
    const dev = compile({ T: 298.15, species: [{ name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { water: { epsr: 78, species: { 'Na+': ion(1.3e-9), 'Cl-': ion(2e-9) } } }, regions: [{ name: 'film', material: 'water', length: 1e-7, c0: { 'Na+': 100, 'Cl-': 100 } }], contacts: { left: { V: 0, ...plate(0) }, right: { I: 0, ...plate(zero) } } });
    const s = ok(dev.solve());
    for (const R of [1e-3, 1, 1e3]) for (const I of [0, 1]) {
      const what = `zero of charge ${zero}, ${R} Ω·m², ${I} A/m²`, r = ok(dev.advance({ from: s, by: 1e-5, V: { left: 0.01 }, R: { left: R }, I: { right: I }, ...fast }), what), held = ok(dev.advance({ from: s, by: 1e-5, V: { left: 0.01 + I * R }, I: { right: I }, ...fast }), what);
      near(r.terminals.left.V, 0.01 + I * R, 1e-12 * (1 + R), `${what}: V`); near(r.terminals.left.current, -I, 1e-9, `${what}: the current`);
      near(r.terminals.right.V - r.terminals.left.V, held.terminals.right.V - held.terminals.left.V, 1e-6, `${what}: across the cell`); near(r.terminals.right.charge, 1e-5 * I, 1e-12, `${what}: the plate's charge`);
    }
  }
});

test('a strictly neutral cell at a held current, its bath behind a resistance, from starts a hair apart: none stalls', () => {
  const redox = [{ equation: 'Fe3+ + e- = Fe2+', k0: 0.01, alpha: 0.5 }];
  const dev = compile({ T: 298.15, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }, { name: 'Fe3+', z: 3 }, { name: 'Fe2+', z: 2 }, { name: 'e-', z: -1 }].map((q) => ({ ...q, ...(q.name !== 'e-' && { cRef: 1000 }) })), materials: { water: { epsr: 0, species: { 'K+': { D: 1.957e-9, mu0: -283270 }, 'Cl-': { D: 2.032e-9, mu0: -131228 }, 'Fe3+': { D: 6.04e-10, mu0: -4700 }, 'Fe2+': { D: 7.19e-10, mu0: -78900 } } }, Pt: { conductor: { species: 'e-', conductivity: 9523809.523809524 } } },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5 }], interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { equation: 'Fe3+ + e- = Fe2+', at: { 'Fe3+': 2, 'Fe2+': 8 } } } }, diffuse: { epsr: 78.3 }, reactions: redox } },
    contacts: { left: { I: 30, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 } } }, right: { bath: { c: { 'K+': 500, 'Cl-': 522, 'Fe3+': 2, 'Fe2+': 8 }, reference: 'Cl-' }, V: 0 } }, grid: { hmin: 1e-8, hmax: 5e-7 } });
  const from = ok(dev.advance({ from: ok(dev.solve()), by: 1e-8, V: { right: 0.01 }, R: { right: 1e-3 }, ...fast })), next = dev.edit({ 'materials/water/species/Cl-/mu0': -130728 }), { state } = ok(next.carry(from));
  for (let k = 196; k < 396; k += k < 206 ? 1 : 5) { const r = ok(next.advance({ from: { ...state, uLo: Float64Array.from(state.uLo, (v) => v + ((k - 200) / 200) * 1e-16) }, by: 1e-9, ...fast }), `start ${k}`); near(r.terminals.right.V, 0.01 + 30 * 1e-3, 1e-10, `start ${k}: V`); }
});
