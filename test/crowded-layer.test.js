import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, EPS0, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath } from '../src/kit.js';

test('a resolved crowded double layer follows Kilic–Bazant–Ajdari at both polarities', () => {
  const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
  const c0 = 100, cMax = 2000, nu = 2 * c0 / cMax, epsr = 78.5;
  const lambda = Math.sqrt(epsr * EPS0 * RT / (2 * F * F * c0));
  const salt = { 'Na+': c0, 'Cl-': c0 };
  const water = aqueous(Object.keys(salt), { epsr });
  water.materials.water.statistics = [{ type: 'lattice', species: Object.keys(salt), cMax }];
  // As in the 1.x resolved cell, the blocking plate pins φ and the bath holds both ion levels.
  // A 2.x analytic diffuse face is Gouy–Chapman's ideal-ion isotherm. The lattice needs ε > 0 here.
  const dev = compile({
    T, library: [water],
    regions: [{ name: 'electrolyte', material: 'water', length: 40 * lambda }],
    contacts: {
      left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } },
      right: bath(salt, { reference: 'Cl-', V: 0 }),
    },
    grid: { hmin: lambda / 400, hmax: lambda / 4, ratio: 1.05 },
  });
  let r = dev.solve();
  assert.ok(r.ok, r.reason);
  const bulk = r.phi.at(-1);
  for (const psi of [2, 10, 40, -20]) {
    r = dev.solve({ from: r, V: { left: bulk + psi * VT } });
    assert.ok(r.ok, `ψ = ${psi}: ${r.reason}`);
    assert.ok(Math.abs((r.phi[0] - r.phi.at(-1)) / VT - psi) < 1e-9, `ψ = ${psi}: wall-to-bath drop`);
    const { 'Na+': na, 'Cl-': cl } = r.c;
    let charge = 0;
    for (let i = 1; i < r.x.length; i++) {
      charge += 0.5 * (r.x[i] - r.x[i - 1]) * F * (na[i - 1] - cl[i - 1] + na[i] - cl[i]);
    }
    // Integrating Poisson's equation with the lattice law gives ln(1 + ν(cosh ψ − 1));
    // the wall field, hence the diffuse charge, is proportional to its square root.
    const want = -Math.sign(psi) * 2 * F * c0 * lambda * Math.sqrt(2 / nu * Math.log1p(2 * nu * Math.sinh(psi / 2) ** 2));
    assert.ok(Math.abs(charge / want - 1) < 5e-4, `ψ = ${psi}: Q = ${charge} C/m² vs ${want}`);
    assert.ok(na.every((c, i) => c + cl[i] <= cMax * (1 + 2 * Number.EPSILON)), `ψ = ${psi}: lattice occupancy`);
    assert.ok(Math.abs(na.at(-1) / c0 - 1) < 1e-12 && Math.abs(cl.at(-1) / c0 - 1) < 1e-12, `ψ = ${psi}: bath composition`);
  }
});
