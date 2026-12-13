import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { aqueous, bath } from '../src/kit.js';
import { FARADAY, GAS_CONSTANT, EPS0 } from '../src/constants.js';

const ok = (r) => (assert.ok(r.ok, r.reason), r);

// A cold advance() is how a cell without a pump is started (device.md, "Membranes"). At 2.7.0 one whose membrane held a fixed charge, or an ion adsorbed on it, between
// strictly neutral solutions was refused: "the c0 written is charged … (Σ z·c 1.67e-13 mol/m³ there)", of a neutral c0. The charge's counter-ions start in its layer.
test('a cell whose membrane holds a charge starts cold from its c0: the charge screened by its own layer (Grahame), and the same rest as solve finds', () => {
  const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, sea = { 'Na+': 145, 'K+': 5, 'Cl-': 150 }, cyto = { 'Na+': 10, 'K+': 140, 'Cl-': 150 }, level = aqueous(['K+'], { epsr: 0, T }).materials.water.species['K+'].mu0;
  const cell = (held) => compile({
    T, library: [aqueous(Object.keys(sea), { epsr: 0, T })],
    regions: [{ name: 'out', material: 'water', length: 1e-5, c0: sea }, { name: 'in', material: 'water', length: 1e-5, c0: cyto }],
    interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78 }, species: { 'K+': { type: 'permeability', P: 1e-6 }, 'Na+': { type: 'permeability', P: 1e-8 }, 'Cl-': 'blocked' }, ...held } },
    contacts: { left: bath(sea, { reference: 'phi', V: 0 }), right: bath(cyto, { reference: 'phi', V: -0.07 }) },
  });
  const ads = { inner: { left: { C: 1, adsorbates: { 'K+': { mu0: level - 5000, sites: 5e-7, g: 0, k: 1e-2, theta0: 0.2 } } } } };
  for (const [what, held, side, sigma] of [['a sheet of −0.01 C/m²', { sheetCharge: -0.01 }, 'in', -0.01], ['a sheet of 0.02 C/m²', { sheetCharge: 0.02 }, 'in', 0.02], ['K⁺ on a fifth of 5e-7 mol/m² of sites', ads, 'out', 0.2 * 5e-7 * FARADAY]]) {
    const dev = cell(held), start = dev.advance({ by: 0 });
    assert.ok(start.ok, `${what}: ${start.reason}`);
    // Grahame's drop from the layer's outer plane to the solution beside it, 150 mol/m³ of 1:1 salt (its edge cell a little less, its counter-ions drawn from there); the plates themselves uncharged
    const psi = 2 * VT * Math.asinh(sigma / Math.sqrt(8 * 78 * EPS0 * GAS_CONSTANT * T * 150)), at = start.interfaces['out|in'].planes, face = start.region.indexOf(1), [edge, plane] = side === 'in' ? [start.phi[face], at.right] : [start.phi[face - 1], at.left], drop = plane - edge;
    assert.ok(Math.abs(drop / psi - 1) < 3e-2, `${what}: ${drop} V across its layer, Grahame's ${psi}`);
    const later = ok(dev.advance({ by: 10 })), rest = ok(dev.solve());
    for (const t of ['left', 'right']) assert.ok(Math.abs(later.terminals[t].current - rest.terminals[t].current) < 1e-3 * Math.abs(rest.terminals.left.current), `${what}: ${t} ${later.terminals[t].current} after 10 s, at rest ${rest.terminals[t].current}`);
    assert.ok(Math.abs(later.interfaces['out|in'].V - rest.interfaces['out|in'].V) < 1e-6, what);
  }
  // (a c0 that is charged is refused as it was)
  assert.throws(() => compile({ ...cell({ sheetCharge: -0.01 }).definition, regions: [{ name: 'out', material: 'water', length: 1e-5, c0: sea }, { name: 'in', material: 'water', length: 1e-5, c0: { ...cyto, 'K+': 141 } }], contacts: { left: bath(sea, { reference: 'phi', V: 0 }) } }).advance({ by: 0 }), /strictly neutral .* make it neutral/);
});
