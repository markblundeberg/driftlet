// The diffuse layer as an isotherm (Wave 2B, first step; src2/diffuse.js): exact multi-ion
// Gouy–Chapman, against closed forms, Poisson–Boltzmann solved in x, and Gibbs adsorption.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { diffuseLayer, diffuseScratch, diffuseUnits, diffuseExcess, diffuseCharge } from '../src2/diffuse.js';
import * as dual from '../src2/dual.js';
import { FARADAY as F, GAS_CONSTANT, EPS0 } from '../src2/constants.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const layer = (c, z, s, { T = 298.15, epsr = 78.3 } = {}) => {
  const n = c.length, out = diffuseScratch(n);
  diffuseLayer(Float64Array.from(c), Float64Array.from(z), n, s, diffuseUnits(epsr * EPS0, GAS_CONSTANT * T, F), out);
  return out;
};

test('a z:z salt: the closed forms q = −√(8εRTc)·sinh(zs/2), Γ_± = (2c/κ)(e^{∓zs/2} − 1)', () => {
  const RT = GAS_CONSTANT * 298.15, eps = 78.3 * EPS0;
  for (const zz of [1, 2]) for (const c of [1, 100, 1000]) for (const s of [-8, -1, -1e-3, 0.3, 4, 12]) {
    const o = layer([c, c], [-zz, zz], s), kappa = Math.sqrt((2 * F * F * zz * zz * c) / (eps * RT));
    near(o.q, -Math.sqrt(8 * eps * RT * c) * Math.sinh((zz * s) / 2), 1e-12, `z ${zz}, c ${c}, s ${s}: q`);
    near(o.gam[1], ((2 * c) / kappa) * Math.expm1((-zz * s) / 2), 1e-9, `z ${zz}, c ${c}, s ${s}: Γ₊`);
    near(o.gam[0], ((2 * c) / kappa) * Math.expm1((zz * s) / 2), 1e-9, `z ${zz}, c ${c}, s ${s}: Γ₋`);
  }
  assert.deepEqual([layer([1, 1], [-1, 1], 0).q, layer([1, 1], [-1, 1], 0).gam[0]], [-0, 0]);
});

test('an asymmetric salt and HH\'s four-ion bath: Poisson–Boltzmann solved in x (scipy solve_bvp, fixtures/pb_bvp.py), and Gauss across the layer', () => {
  const lines = readFileSync(new URL('./fixtures/pb-bvp.ndjson', import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
  for (const r of lines) {
    const o = layer(r.c, r.z, r.s, r);
    near(o.q, r.q, 1e-8, `${r.z}, s ${r.s}: q`);
    r.gam.forEach((g, i) => assert.ok(Math.abs(o.gam[i] - g) <= 1e-7 * Math.max(...r.gam.map(Math.abs)), `${r.z}, s ${r.s}: Γ_${i} ${o.gam[i]} vs ${g}`));
    // invariant 1: F Σ z Γ = q at a neutral bulk
    near(F * r.z.reduce((a, z, i) => a + z * o.gam[i], 0), o.q, 1e-12, `${r.z}, s ${r.s}: F Σ z Γ`);
  }
});

test('Gibbs adsorption: ∂Γ_i/∂s = −∂(q/F)/∂ln c_i and ∂Γ_i/∂ln c_j = ∂Γ_j/∂ln c_i along neutral changes of a neutral bulk; the derivatives the functions\'', () => {
  // HH's outside bath, and a 2:1 salt with a third ion
  for (const [c, z] of [[[398.75, 16.345, 382.745, 32.351], [1, 1, -1, -1]], [[100, 30, 20], [-1, 2, 1]]]) {
    const n = c.length;
    // neutralise exactly (the last ion's concentration)
    const cn = [...c]; cn[n - 1] = -cn.slice(0, n - 1).reduce((a, v, j) => a + z[j] * v, 0) / z[n - 1];
    for (const s of [-3, -0.4, 0.7, 2.5]) {
      const o = layer(cn, z, s), h = 1e-6;
      // derivatives against central differences
      const up = layer(cn, z, s + h), dn = layer(cn, z, s - h);
      for (let i = 0; i < n; i++) near(o.dgds[i], (up.gam[i] - dn.gam[i]) / (2 * h), 1e-6, `∂Γ_${i}/∂s`);
      near(o.dqds, (up.q - dn.q) / (2 * h), 1e-6, '∂q/∂s');
      for (let j = 0; j < n; j++) {
        const cu = [...cn], cd = [...cn]; cu[j] *= 1 + h; cd[j] *= 1 - h;
        const a = layer(cu, z, s), b = layer(cd, z, s);
        near(o.dqdc[j], (a.q - b.q) / (2 * h * cn[j]), 1e-6, `∂q/∂c_${j}`);
        for (let i = 0; i < n; i++) assert.ok(Math.abs(o.dgdc[i * n + j] - (a.gam[i] - b.gam[i]) / (2 * h * cn[j])) <= 1e-6 * Math.abs(o.gam[i] / cn[j]) + 1e-300, `∂Γ_${i}/∂c_${j}`);
      }
      // a neutral direction δ ln c (Σ z_j c_j δ_j = 0), and another
      const dirs = [[1, -1, 0.5, 0.2], [0.3, 0.9, -0.4, 1.1]].map((d) => d.slice(0, n)).map((d) => {
        const w = d.reduce((a, v, j) => a + z[j] * cn[j] * v, 0);
        d[n - 1] -= w / (z[n - 1] * cn[n - 1]);
        return d;
      });
      const dlnc = (d) => ({ gam: Array.from({ length: n }, (_, i) => d.reduce((a, v, j) => a + o.dgdc[i * n + j] * cn[j] * v, 0)), q: d.reduce((a, v, j) => a + o.dqdc[j] * cn[j] * v, 0) });
      const [a, b] = dirs, da = dlnc(a), db = dlnc(b);
      // the Maxwell relation in s: Σ_i a_i ∂Γ_i/∂s = −∂(q/F)/∂(along a)
      near(a.reduce((acc, v, i) => acc + v * o.dgds[i], 0), -da.q / F, 1e-9, `s ${s}: ∂Γ/∂s vs −∂(q/F)/∂ln c along a neutral direction`);
      // and in composition: bᵀ (∂Γ/∂ln c) a = aᵀ (∂Γ/∂ln c) b
      near(b.reduce((acc, v, i) => acc + v * da.gam[i], 0), a.reduce((acc, v, i) => acc + v * db.gam[i], 0), 1e-9, `s ${s}: ∂Γ_i/∂ln c_j symmetric on neutral directions`);
    }
  }
});

test('the laws: Γ_i and −q/F as functions of (ζ, s), their slopes and duals', () => {
  const RT = GAS_CONSTANT * 298.15, { A, B } = diffuseUnits(78.3 * EPS0, RT, F);
  const cRef = [1000, 1000, 1000], z = [-1, 2, 1], c = [100, 30, 40];
  const zeta = c.map((v, j) => Math.log(v / cRef[j])), s = 1.3, n = 3;
  const direct = layer(c, z, s);
  for (let i = 0; i < n; i++) {
    const p = [n, i, A, B, ...cRef, ...z], x = [zeta[i], s, ...zeta.filter((_, j) => j !== i)], slope = new Float64Array(x.length);
    near(diffuseExcess.value(p, x, slope), direct.gam[i], 1e-15, `Γ_${i}`);
    const X = x.map((v, k) => dual.seed(new Float64Array(x.length + 1), v, k)), out = new Float64Array(x.length + 1);
    diffuseExcess.dual(p, X, out, []);
    for (let k = 0; k < x.length; k++) near(out[1 + k], slope[k], 1e-15, `Γ_${i}: dual slope ${k}`);
    near(slope[1], direct.dgds[i], 1e-15, `Γ_${i}: its slope in s`);
  }
  const p = [n, A, B, F, ...cRef, ...z], x = [s, ...zeta], slope = new Float64Array(x.length);
  near(diffuseCharge.value(p, x, slope), -direct.q / F, 1e-15, '−q/F');
  for (let j = 0; j < n; j++) near(slope[1 + j], (-direct.dqdc[j] * c[j]) / F, 1e-14, `−q/F: its slope in ζ_${j}`);
  // its affinity is s, and r·s ≥ 0: a store channel's energy, not a dissipation
  assert.deepEqual(diffuseCharge.affinity, { input: 0, sign: 1 });
  for (const t of [-5, -0.1, 0.1, 5]) assert.ok(diffuseCharge.value(p, [t, ...zeta], slope) * t > 0, `s ${t}`);
});
