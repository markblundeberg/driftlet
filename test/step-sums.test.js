// The charge a run passes and the heat it makes, where nothing stores either: a resistor's current is right at each step's end
// whatever the step's length, so nothing but the sums themselves says how long it may be (src/step-sums.js).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';
import { aqueous, bath, dissipation, ohmic, pulse, triangle } from '../src/kit.js';

const ok = (r) => { assert.ok(r.ok, r.reason); assert.deepEqual(r.warnings.filter((w) => !w.note), []); return r; };
const end = ohmic({ carriers: ['e-'], V: 0 });
const wire = () => compile({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { wire: { conductor: { species: 'e-', conductivity: 1 } } }, regions: [{ name: 'r', material: 'wire', length: 1e-3 }], contacts: { left: end, right: end } });
const dev = wire(), g = 1000; // S/m²
const sine = { t: Array.from({ length: 201 }, (_, k) => k / 200), values: Array.from({ length: 201 }, (_, k) => 0.1 * Math.sin((Math.PI * (k % 200)) / 100)), repeat: true };
const total = (r) => r.trace.total.right, near = (x, exact, within, what = '') => assert.ok(Math.abs(x - exact) <= within, `${what}: ${x} for ${exact}`);

test('a triangle of current passes its own area, however it is recorded: the sign, and over many cycles', () => {
  for (const promise of [true, false]) for (const [from, n] of [[-0.09, 1], [-0.1, 1], [0, 1], [0, 10]]) for (const every of [0.5, 0.02]) {
    const r = ok(dev.advance({ from: dev.solve(), by: n, I: { right: triangle({ from, to: 0.1, period: 1 }) }, record: { every }, promise }));
    near(total(r), (n * (from + 0.1)) / 2, 2e-3 * 0.05 * n, `from ${from}, ${n} cycles, every ${every}`);
  }
});

test('a zero-mean sawtooth pumps nothing, a pulse keeps its area at any rise', () => {
  for (const apex of [0.4, 0.6]) {
    const V = { t: [0, apex, 1], values: [-0.1, 0.1, -0.1], repeat: true };
    const r = ok(dev.advance({ from: dev.solve(), by: 10, V: { right: V }, record: { every: 1 } }));
    near(total(r), 0, 2e-3 * 10 * g * 0.05, `apex ${apex}`);
  }
  for (const rise of [0.5, 0.9, 1]) {
    const r = ok(dev.advance({ from: dev.solve(), by: 4, V: { right: pulse({ amplitude: 0.1, start: 1, width: 1, rise }) }, record: { every: 4 } }));
    near(total(r), g * 0.1, 2e-3 * g * 0.1, `rise ${rise}`);
  }
});

test('Joule heat under a ramp, a triangle and a sine: V² g, to 1%, in one call or in frames', () => {
  const heat = (V, by, o) => dissipation(ok(dev.advance({ from: dev.solve(), by, V: { right: V }, ...o }))).run.total;
  for (const promise of [true, false]) {
    near(heat(triangle({ from: -0.1, to: 0.1, period: 1 }), 20, { promise }), 20 * g * 0.01 / 3, 0.2 * g * 0.01 / 3, 'triangle');
    near(heat({ t: [0, 1], values: [0, 0.1] }, 1, { promise }), g * 0.01 / 3, 0.01 * g * 0.01 / 3, 'ramp');
    near(heat(sine, 5, { promise }), 5 * g * 0.005, 0.05 * g * 0.005, 'sine');
    let r = dev.solve();
    for (let k = 0; k < 60; k++) r = ok(dev.advance({ from: r, by: 1 / 20, V: { right: triangle({ from: -0.1, to: 0.1, period: 1 }) }, promise }));
    near(dissipation(r).run.total, 3 * g * 0.01 / 3, 0.03 * g * 0.01 / 3, 'frames');
  }
});

test('salt water between two like baths, a triangle of voltage across it: the charge and the heat of its conductance', () => {
  const T = 298.15, c = { 'K+': 100, 'Cl-': 100 }, lib = aqueous(['K+', 'Cl-'], { epsr: 0 }), D = lib.materials.water.species, B = (V) => bath(c, { reference: 'Cl-', V });
  const cell = compile({ T, library: [lib], regions: [{ name: 'salt', material: 'water', length: 1e-4, c0: c }], contacts: { left: B(0), right: B(0) } });
  const G = (F * F * 100 * (D['K+'].D + D['Cl-'].D)) / (R * T * 1e-4);
  const r = ok(cell.advance({ from: cell.solve(), by: 4, V: { right: triangle({ from: 0, to: 0.1, period: 1 }) }, record: { every: 0.5 } }));
  near(total(r), 4 * G * 0.05, 2e-3 * 4 * G * 0.05, 'charge');
  near(dissipation(r).run.total, (4 * G * 0.01) / 3, (0.04 * G * 0.01) / 3, 'heat');
});
