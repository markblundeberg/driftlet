// A distributed plate in a neutral region. The chemical capacitance of the mobile charge
// is in series with the wall. At early times the sealed end is many diffusion lengths away.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { problems } from './page-words.js';
import { compile, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';

const T = 300, VT = R * T / F, D = 1e-9, c = 100, area = 1e8, C = 0.2;
const sigma = F * c * D / VT, effective = 1 / (1 / (area * C) + VT / (F * c)), spread = sigma / effective;
function pore(side) {
  return compile({ T, species: [{ name: 'K+', z: 1, cRef: c }], materials: { m: { epsr: 0, species: { 'K+': { D, mu0: 0 } } } },
    regions: [{ name: 'pore', length: 1e-3, material: 'm', fixedCharge: -F * c }],
    contacts: { [side]: { terminal: 'K+', species: { 'K+': 'equilibrium' }, phi: 'bulk', V: 0 } },
    ports: { wall: { region: 'pore', area, capacitance: { C, zeroCharge: 0 }, V: 0 } } });
}
const fronts = (r) => { assert.ok(r.ok, r.detail); return r.warnings.filter((w) => w.code === 'grid.front'); };

test('a millivolt step at the pore wall, current and charge against the square-root law', () => {
  for (const side of ['left', 'right']) for (const by of [1e-7, 1e-6, 1e-5, 1e-3]) {
    const v = side === 'left' ? 1e-3 : -1e-3, I = v * sigma / Math.sqrt(Math.PI * spread * by);
    const step = (d) => d.advance({ from: d.solve(), by, V: { wall: v }, record: { times: [by] } });
    const error = (r) => Math.max(Math.abs(r.terminals.wall.current / I - 1), Math.abs(r.trace.total.wall / (2 * by * I) - 1));
    const dev = pore(side), r = step(dev), [w] = fronts(r);
    assert.equal(!!w, error(r) > 0.08, `${side}, ${by} s, off ${error(r)}`);
    if (w) {
      assert.equal(w.side, side);
      const fine = step(dev.regrid(w.regrid));
      assert.deepEqual(fronts(fine), []);
      assert.ok(error(fine) < 0.03, `${by}: ${error(fine)}`);
    }
  }
});

test('the first 100 fs of the transistor gate ramp, both contacts charging the gate', () => {
  const end = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'uncharged' };
  const dev = compile({ T, species: [{ name: 'e-', z: -1, cRef: 46 }],
    materials: { film: { epsr: 0, species: { 'e-': { D: 1e-3 * VT, mu0: 0 } } } },
    regions: [{ name: 'channel', material: 'film', length: 1e-5 }], contacts: { left: end, right: end },
    ports: { gate: { region: 'channel', V: 0, area: 5e7, capacitance: { C: 1e-3, zeroCharge: 0.3 } } },
    grid: { hmin: 5e-9, hmax: 1e-7, ratio: 1.05 } });
  const ramp = (d, by) => d.advance({ from: d.solve(), by, V: { gate: { t: [0, 1 / 6e6], values: [0, 3.8] } }, promise: false });
  const r = ramp(dev, 1e-13), fine = ramp(dev.regrid({ hmin: 2.5e-9, ratio: 1.025 }), 1e-13);
  assert.ok(r.terminals.left.current / fine.terminals.left.current > 1.4);
  assert.deepEqual(fronts(r).map((w) => w.side), ['left', 'right']);
  assert.deepEqual(fronts(ramp(dev, 1e-10)), []);
});

test('a distributed line at high frequency, phase and magnitude are mended by the warning’s grid', () => {
  // Z = coth(kL)/(σk), k² = iω/spread. Even at 1 Hz Re(kL) > 12, so coth is 1 to ten places.
  const off = (z, j, f) => {
    const a = Math.sqrt(spread / (4 * Math.PI * f)) / sigma;
    return Math.hypot(z.Z.re[j] / a - 1, z.Z.im[j] / a + 1) / Math.SQRT2;
  };
  for (const side of ['left', 'right']) {
    const dev = pore(side), s = dev.solve(), high = [1e5, 1, 3e3, 1e4, 1e3];
    const read = (f, d = dev) => d.impedance({ from: d === dev ? s : d.solve(), terminal: 'wall', f });
    for (const f of [1, 100, 1e3, 2e3, 3e3, 1e4, 1e5, 1e6]) {
      const z = read(f), [w] = fronts(z);
      assert.equal(!!w, off(z, 0, f) > 0.06, `${side} at ${f} Hz: ${off(z, 0, f)}`);
    }
    const z = read(high), [w, another] = fronts(z);
    assert.equal(another, undefined);
    assert.deepEqual(problems(w), []);
    assert.ok(w.signal && w.side === side && w.share > 0.95);
    assert.match(w.message, /Hz.*phase.*−90°/);
    const behind = dev.solve({ from: s, R: { wall: 1e-3 } });
    const hidden = dev.impedance({ from: behind, terminal: 'wall', f: 1e5 });
    assert.deepEqual(fronts(hidden), []);
    assert.ok(Math.abs(hidden.Z.re[0] / 1e-3 - 1) < 1e-3);
    const onset = off(read(w.f), 0, w.f);
    assert.ok(onset > 0.05 && onset < 0.1, `${w.f} Hz, off ${onset}`);
    assert.ok(Math.atan2(z.Z.im[0], z.Z.re[0]) * 180 / Math.PI < -85);
    const fine = read(high, dev.regrid(w.regrid));
    assert.deepEqual(fronts(fine), []);
    high.forEach((f, j) => assert.ok(off(fine, j, f) < 0.015, `${side}, ${f} Hz, off ${off(fine, j, f)}`));
  }
});

test('two ends that feed one pore are judged together: each alone hides half of a 10% error', () => {
  const h = 2e-6, unit = h / sigma, tau = (h * h) / spread;
  const dev = compile({ ...pore('left').definition, grid: { hmin: h, hmax: h }, regions: [{ name: 'pore', length: 1.28e-4, material: 'm', fixedCharge: -F * c }],
    contacts: Object.fromEntries(['left', 'right'].map((side) => [side, { terminal: 'K+', species: { 'K+': 'equilibrium' }, phi: 'bulk', V: 0 }])) });
  for (const [r, depth] of [[1, 10], [0.3, 300], [30, 10]]) {
    const z = dev.impedance({ from: dev.solve({ R: { wall: (r * unit) / 2 } }), terminal: 'wall', omega: depth / tau }), a = 1 / Math.sqrt(2 * depth);
    const off = Math.hypot((2 * z.Z.re[0]) / unit - r - a, (2 * z.Z.im[0]) / unit + a) / Math.hypot(r + a, a);
    assert.equal(fronts(z).length, off > 0.08 ? 1 : 0, `${r}, ${depth}: off ${off}`);
  }
  const r = dev.advance({ from: dev.solve({ R: { wall: unit / 2 } }), by: 0.01 * tau, V: { wall: 1e-4 } });
  assert.ok(Math.abs((r.terminals.wall.current * unit) / 2e-4 / 0.89646 - 1) > 0.09); // (e^(t/τ)·erfc(√(t/τ)))
  assert.ok(fronts(r).length > 0);
});

test('behind a resistance that takes a tenth of the voltage or most of it, said while the reading is off', () => {
  // The line's end 1/√(iωσE) in series with R; a step's current (V/R)·erfcx(√(t/(σE))/R).
  const dev = pore('left'), rest = (R) => dev.solve({ R: { wall: R } }), line = sigma * effective;
  for (const [f, R] of [[1e4, 1e-7], [1e5, 1e-6], [1e5, 3e-6], [1e6, 3e-7], [1e6, 1e-4], [100, 1e-7]]) {
    const z = dev.impedance({ from: rest(R), terminal: 'wall', f }), a = 1 / Math.sqrt(4 * Math.PI * f * line);
    const off = Math.hypot(z.Z.re[0] - a - R, z.Z.im[0] + a) / Math.hypot(a + R, a);
    assert.equal(fronts(z).length, off > 0.08 ? 1 : 0, `${f} Hz behind ${R}: off ${off}`);
  }
  for (const [by, R] of [[1e-7, 3e-7], [1e-6, 3e-7], [1e-6, 2e-6], [1e-6, 1e-4]]) {
    const u = Math.sqrt(by / line) / R;
    let erfcx = 0;
    for (let k = 0; k < 20000; k++) { const t = (k + 0.5) * 5e-4; erfcx += (Math.exp(-t * t - 2 * u * t) * 1e-3) / Math.sqrt(Math.PI); }
    const r = dev.advance({ from: rest(R), by, V: { wall: 1e-3 } }), off = r.terminals.wall.current / ((1e-3 / R) * erfcx) - 1;
    assert.equal(fronts(r).length, off > 0.08 ? 1 : 0, `${by} s behind ${R}: off ${off}`);
  }
});

test('a charged pore with two cations changing places is left alone', () => {
  // 0.1 ms after a 50 mV step the plate is full. Na+ still diffuses in as H+ leaves, carrying no charge between them.
  const c = { 'Na+': 317, 'ClO4-': 397, 'H+': 80 }, Ds = { 'Na+': 1.4e-9, 'ClO4-': 1.88e-9, 'H+': 9.31e-9 };
  const dev = compile({ T, species: Object.keys(c).map((name) => ({ name, z: name.endsWith('+') ? 1 : -1, cRef: 1000 })),
    materials: { w: { epsr: 0, species: Object.fromEntries(Object.entries(Ds).map(([k, D]) => [k, { D, mu0: 0 }])) } },
    regions: [{ name: 'film', material: 'w', length: 2.5e-4, c0: c }],
    ports: { metal: { region: 'film', V: 0, area: 4e3, capacitance: { C: 0.22, zeroCharge: 0 } } },
    contacts: { right: { V: 0, bath: { c, reference: 'phi' } } }, grid: { hmin: 4e-6, hmax: 1.4e-5 } });
  for (const by of [1e-4, 5e-4, 2e-3]) {
    const r = dev.advance({ from: dev.solve(), by, V: { right: 0.05 }, promise: false });
    assert.ok(Math.abs(r.terminals.right.current) < 1e-4);
    assert.deepEqual(fronts(r), []);
  }
});
