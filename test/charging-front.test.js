// A distributed plate in a neutral region. The chemical capacitance of the mobile charge
// is in series with the wall. At early times the sealed end is many diffusion lengths away.
import { test } from 'node:test';
import assert from 'node:assert/strict';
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
