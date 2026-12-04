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

// --- step 2: the layer on a face beside a strictly neutral side
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { stability } from '../src2/stability.js';
import { impedance } from '../src2/impedance.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { saltCell, NACL, CACL2, VT as VT25 } from './diffuse-fixtures.js';

// Gouy–Chapman–Stern for the blocking cell, written out here: each side's layer of charge
// q(s) = −sign(s)·√(2εRT Σ c (e^{−z s} − 1)) (the first integral at a neutral bulk), the membrane
// −C·V_m = q(s_L) = −q(s_R) (V_m = φ_R,plane − φ_L,plane), and V = V_m + V_T·(s_L − s_R)
function gcs(ions, Cs, V, epsr = 78.3) {
  const RT = GAS_CONSTANT * 298.15, eps = epsr * EPS0;
  const q = (s) => -Math.sign(s) * Math.sqrt(2 * eps * RT * ions.reduce((a, [, z, c]) => a + c * Math.expm1(-z * s), 0));
  const sOf = (target) => { let lo = -60, hi = 60; for (let k = 0; k < 200; k++) { const mid = 0.5 * (lo + hi); if (q(mid) > target) lo = mid; else hi = mid; } return 0.5 * (lo + hi); };
  const at = (Vm) => { const sL = sOf(-Cs * Vm), sR = sOf(Cs * Vm); return { Vm, sL, sR, V: Vm + VT25 * (sL - sR) }; };
  let lo = 0, hi = V;
  for (let k = 0; k < 200; k++) { const mid = 0.5 * (lo + hi); if (at(mid).V < V) lo = mid; else hi = mid; }
  const r = at(0.5 * (lo + hi));
  // the small-signal capacitance: C_s in series with each layer's dq/dψ
  const Cd = (s) => { const h = 1e-6; return Math.abs(q(s + h) - q(s - h)) / (2 * h * VT25); };
  return { ...r, sigma: Cs * r.Vm, C: 1 / (1 / Cs + 1 / Cd(r.sL) + 1 / Cd(r.sR)), CdL: Cd(r.sL) };
}
const planes = (m, s) => solution(m, s).faces.filter((e) => e.kind === 'plane').map((e) => e.value);

test('Gouy–Chapman–Stern: a blocking cell\'s membrane charge and capacitance, a 1:1 salt and a 2:1 one, against the closed forms', () => {
  for (const ions of [NACL(10), CACL2(10)]) for (const V of [0.01, 0.1, 0.25]) {
    const m = compile(saltCell({ ions, V })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const ref = gcs(ions, 0.2, V), [pL, pR] = planes(m, s.state);
    near(pR - pL, ref.Vm, 1e-10, `${ions.map((x) => x[0])}, ${V} V: the membrane's drop`);
    // the capacitance, from the admittance at 1 rad/s: iωC in series with nothing that dissipates at DC
    const z = impedance(m, s.state, { terminals: ['right'], omegas: [1] });
    assert.ok(z.ok, JSON.stringify(z.points.map((p) => p.reason)));
    near(z.Y.im[0], ref.C, 1e-6, `${ions.map((x) => x[0])}, ${V} V: C in series with both layers`);
    // a 1:1 salt's layer: (ε/λ_D)·cosh(s/2)
    if (ions[0][1] === 1) {
      const lambda = Math.sqrt((78.3 * EPS0 * GAS_CONSTANT * 298.15) / (2 * F * F * 10));
      near(ref.CdL, ((78.3 * EPS0) / lambda) * Math.cosh(ref.sL / 2), 1e-6, `${V} V: (ε/λ_D)·cosh(s/2)`);
    }
  }
});

test('the same cell two ways: the analytic layer on coarse cells against the layer resolved on fine ones (ε = 78.3)', () => {
  const omegas = [1e3, 1e4, 1e5], Y = {};
  for (const [name, analytic, grid] of [['analytic 50 nm', true, { hmin: 5e-8, hmax: 1e-7 }], ['analytic 10 nm', true, { hmin: 1e-8, hmax: 5e-8 }], ['resolved 0.1 nm', false, { hmin: 1e-10, hmax: 2.5e-8, ratio: 1.05 }]]) {
    const m = compile(saltCell({ V: 0.1, analytic, grid })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const z = impedance(m, s.state, { terminals: ['right'], omegas });
    assert.ok(z.ok, JSON.stringify(z.points.map((p) => p.reason)));
    Y[name] = omegas.map((w, q) => [z.Y.re[q], z.Y.im[q]]);
  }
  omegas.forEach((w, q) => {
    const [a, b, r] = ['analytic 50 nm', 'analytic 10 nm', 'resolved 0.1 nm'].map((k) => Y[k][q]);
    assert.ok(Math.hypot(a[0] - b[0], a[1] - b[1]) <= 3e-3 * Math.hypot(...b), `${w} rad/s: the analytic layer's grids`);
    // (up to 1e5 rad/s: above it the resolved salt's own ε carries displacement the ε = 0 bulk can't)
    assert.ok(Math.hypot(b[0] - r[0], b[1] - r[1]) <= 3e-3 * Math.hypot(...r), `${w} rad/s: analytic ${b} vs resolved ${r}`);
  });
});

test('a voltage jump on the strictly neutral cell: no impulse (no geometric capacitor), the current steps to ΔV/R of the bulk', () => {
  // (before: every jump on an ε = 0 device was refused, "singular Schur complement": the projection
  // kept every amount and neutrality, which leave the current through the cell unset; and a depleted
  // ion's negative surface excess made the inventory check's tolerance negative.) At the jump the
  // layers keep their charge, so the face and both layers keep their drops: ΔV falls across the
  // salt, 2L·RT/(F²·Σz²Dc), its RC (~2 µs) decaying the current by 5e-7 at 1 ps
  const d = saltCell({ V: 0.1 }), m = compile(d), s = solve(m, null), dV = 1e-3;
  assert.ok(s.ok, s.reason);
  const R = (2e-6 * GAS_CONSTANT * 298.15) / (F * F * 2 * 1e-9 * 10);
  const a = advance(m, s.state, { V: { right: 0.1 + dV } }, { t1: 1e-12, step: 1e-12 });
  assert.ok(a.ok, a.reason);
  near(a.state.impulses[0].terminals.right.charge, 0, 0, 'no impulse');
  near(a.state.terminals.right.current, dV / R, 1e-6, 'the right terminal\'s current at 1 ps');
  near(a.state.terminals.left.current, -dV / R, 1e-6, 'and the left\'s');
});

test('the mesh condition\'s closed form for a z:z salt is λ_D(1 − sech(zs/2)), with its z: the refusal prints it beside the width its check bisects, the same number for 1:1, 2:2 and 3:3 salts (the old λ_D(1 − sech(s/2)) is 2–4× short)', () => {
  // (the expert reading's finding 3: conditions.js and internals.md had dropped the z; the check
  // itself, the general matrix at fixed charge, was right)
  for (const [zz, V] of [[1, 0.5], [2, 0.3], [3, 0.2]]) {
    const d = saltCell({ ions: [[`M${zz}+`, zz, 10], [`X${zz}-`, -zz, 10]], V, grid: { hmin: 1e-9, hmax: 1e-7 } });
    d.contacts.left.terminal = d.contacts.right.terminal = `X${zz}-`;
    const r = solve(compile(d), null);
    assert.equal(r.ok, false, `${zz}:${zz}`);
    const hit = /\(λ_D ([\d.e+-]+) m\) it needs more than ([\d.e+-]+) m \(for the edge's store and the layer's together to be convex; for this (\d):\d salt λ_D\(1 − sech\(zs\/2\)\) = ([\d.e+-]+) m\)/.exec(r.reason);
    assert.ok(hit && +hit[3] === zz, `${zz}:${zz}: ${r.reason}`);
    const [lambda, check, form] = [+hit[1], +hit[2], +hit[4]], drop = +/diffuse drop of ([\d.-]+) mV/.exec(r.reason)[1] / 1e3 / VT25;
    assert.ok(Math.abs(form / check - 1) < 2e-3, `${zz}:${zz}: the closed form ${form} against the check's ${check}`);
    assert.ok(check / (lambda * (1 - 1 / Math.cosh(drop / 2))) > (zz === 1 ? 0.99 : 1.9), `${zz}:${zz}: the z-less form is short`);
  }
});

test('the mesh condition: just below the edge width the state needs, refused by name; just above, it solves and is stable; bypassed, the growing mode returns', () => {
  // NaCl 10 mol/m³ at 0.5 V: λ_D 3.04 nm, a diffuse drop of 115 mV, so the edge half-cell must
  // exceed λ_D(1 − sech(zs/2)) = 2.39 nm (z = 1)
  const cell = (hmin) => saltCell({ V: 0.5, grid: { hmin, hmax: 1e-7 } });
  const below = compile(cell(4.4e-9)), above = compile(cell(5.6e-9));
  const half = (m) => m.spec.grid.vol[m.spec.grid.regionEnd[0]];
  assert.ok(half(below) < 2.39e-9 && half(above) > 2.39e-9, `${half(below)}, ${half(above)}`);
  const r = solve(below, null);
  assert.equal(r.ok, false);
  assert.match(r.reason, /diffuse layer on its left side is not a stable store at this state: its edge half-cell is 2\.1\d\de-9 m, and at a diffuse drop of 114\.\d\d mV \(λ_D 3\.038e-9 m\) it needs more than 2\.39\de-9 m/);
  const s = solve(above, null);
  assert.ok(s.ok, s.reason);
  // (stable by detailed balance, which stands on the store's convexity: no negative direction)
  const sa = stability(above, s.state, { modes: 3 });
  assert.equal(sa.verdict, 'stable');
  assert.equal(sa.diagnostics.storage.negative, 0);
  // the refusal bypassed (no layers to check): the state solves, and a real mode grows, the storage
  // coefficient through zero (1.x's branch.test.js:868 artefact); the storage form curves down once
  // per side
  const bypass = { ...below, layers: [] }, sb = solve(bypass, null);
  assert.ok(sb.ok, sb.reason);
  const st = stability(bypass, sb.state, { modes: 2 });
  assert.ok(st.modes.length && st.modes[0].lambda.re > 1e6 && st.modes[0].lambda.im === 0, JSON.stringify(st.modes.map((q) => q.lambda)));
  assert.equal(st.diagnostics.storage.negative, 2);
});

test('the mesh condition bypassed, swept across widths: below it the default verdict is never \'stable\' and a shift finds the growing mode; above it, stable and none', () => {
  // (the 2B faces review's finding 7: the bypass test sampled one width, where the default search sees
  // the mode, while at others detailed balance said 'stable' on a state with λ = +6.1e9 s⁻¹. Since the
  // HH review's fixes, the store's inertia withholds 'stable' wherever the form curves down.) The
  // widths are its hunt.mjs's: NaCl 10 mol/m³ at 0.5 V needs a half-cell of 2.395 nm, CaCl₂ 2.100 nm
  const cases = [[NACL(10), 2.395e-9, [4.4e-9, 4.9e-9, 5.05e-9, 5.3e-9]], [CACL2(10), 2.100e-9, [2.4e-9, 2.9e-9, 3.4e-9, 4.0e-9, 4.6e-9]]];
  for (const [ions, need, list] of cases) for (const hmin of list) {
    const m = compile(saltCell({ ions, V: 0.5, grid: { hmin, hmax: 1e-7 } })), half = m.spec.grid.vol[m.spec.grid.regionEnd[0]];
    const b = { ...m, layers: [] }, s = solve(b, null);
    assert.ok(s.ok, s.reason);
    const label = `${ions[0][0]}, half-cell ${half.toExponential(3)}`;
    const plain = stability(b, s.state, { modes: 2 }), shifted = stability(b, s.state, { modes: 2, shifts: [1e9] });
    const grows = (r) => (r.modes ?? []).some((q) => q.lambda.re > 0);
    if (half < need) {
      assert.equal(solve(m, null).ok, false, `${label}: the condition refuses it`);
      assert.notEqual(plain.verdict, 'stable', `${label}: bypassed, never 'stable'`);
      assert.ok(grows(shifted), `${label}: a shift finds the growing mode`);
    } else {
      assert.ok(solve(m, null).ok, `${label}: the condition admits it`);
      assert.equal(plain.verdict, 'stable', `${label}: stable`);
      assert.ok(!grows(shifted), `${label}: no growth`);
    }
  }
});

test('the mesh condition in time: advance checks every accepted state, so a path that leaves the admissible region is refused where it leaves, by name, however the run is split', () => {
  // NaCl 10 mol/m³ stepped 0.1 → 0.5 V (the 2B faces review's finding 1: only the start was checked).
  // While the layers charge, the edge depletes and λ_D grows past its rest values: a grid admissible
  // at both end states can be inadmissible between them (5.6 nm: 2.594 nm of half-cell, 2.595 needed
  // near 6.6 µs); 6 nm stays inside all the way
  const cell = (hmin, V = 0.1) => compile(saltCell({ V, grid: { hmin, hmax: 1e-7 } }));
  const layerRefusal = /^the step ending at t=(\S+): the state there face a\|b's diffuse layer on its left side is not a stable store at this state: its edge half-cell is .* it needs more than/;
  const when = (r) => Number(layerRefusal.exec(r.reason)?.[1]);
  for (const hmin of [4.4e-9, 5.6e-9]) {
    const m = cell(hmin), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const one = advance(m, s.state, { V: { right: 0.5 } }, { t1: 1e-3 }), split = advance(m, s.state, { V: { right: 0.5 } }, { t1: 1e-5 });
    assert.ok(!one.ok && layerRefusal.test(one.reason), `${hmin}: one call: ${one.reason}`);
    assert.ok(!split.ok && when(split) === when(one), `${hmin}: split at 1e-5 s, refused where the one call was (${split.reason})`);
    const cold = advance(cell(hmin, 0.5), null, { V: { right: 0.5 } }, { t1: 1e-3 });
    assert.ok(!cold.ok && layerRefusal.test(cold.reason), `${hmin}: cold at 0.5 V: ${cold.reason}`);
  }
  // (4.4 nm with fixed short steps: named, where it was "Newton stalled at eta@35:0")
  const m44 = cell(4.4e-9), s44 = solve(m44, null), fixed = advance(m44, s44.state, { V: { right: 0.5 } }, { t1: 2e-6, step: 2e-10 });
  assert.ok(!fixed.ok && layerRefusal.test(fixed.reason), fixed.reason);
  // 5.6 nm is admissible at both ends of its path
  const m56 = cell(5.6e-9);
  assert.ok(solve(m56, null).ok && solve(m56, null, { V: { right: 0.5 } }).ok, 'admissible at rest at 0.1 and 0.5 V');
  // 6 nm stays inside: every route passes
  const m6 = cell(6e-9), s6 = solve(m6, null);
  const a = advance(m6, s6.state, { V: { right: 0.5 } }, { t1: 1e-5 }), b = a.ok && advance(m6, a.state, { V: { right: 0.5 } }, { t0: 1e-5, t1: 1e-3 });
  assert.ok(a.ok && b.ok, a.reason ?? b.reason);
  assert.ok(advance(cell(6e-9, 0.5), null, { V: { right: 0.5 } }, { t1: 1e-3 }).ok, 'cold at 0.5 V');
});

test('the mesh condition bypassed on CaCl₂, where the default search misses the growing mode: the store\'s inertia withholds \'stable\', and a shift finds the mode', () => {
  // CaCl₂ 10 mol/m³ at 0.5 V: the left layer's condition asks an edge half-cell of 2.100 nm. At
  // 1.77 nm, bypassed, the default shifts find only decaying modes (−2465 s⁻¹ first), and detailed
  // balance alone said 'stable' (the cold review's mesh3.log: the held-voltage Y(s) has a pole near
  // s = +7.9e8 s⁻¹). The storage form has one negative direction there, so the shortcut doesn't
  // decide; a shift at 1e9 s⁻¹ finds the mode, +7.86e8 s⁻¹. At 2.14 nm, past the condition, the
  // form is convex and the verdict 'stable' stands, the same shift finding no growth.
  const cell = (hmin) => compile(saltCell({ ions: CACL2(10), V: 0.5, grid: { hmin, hmax: 1e-7 } }));
  const half = (m) => m.spec.grid.vol[m.spec.grid.regionEnd[0]];
  const narrow = cell(3.6e-9), wide = cell(4.6e-9);
  assert.ok(half(narrow) > 1.7e-9 && half(narrow) < 1.8e-9 && half(wide) > 2.1e-9, `${half(narrow)}, ${half(wide)}`);
  assert.equal(solve(narrow, null).ok, false, 'the condition refuses it');
  const bypass = { ...narrow, layers: [] }, sb = solve(bypass, null);
  assert.ok(sb.ok, sb.reason);
  const st = stability(bypass, sb.state, { modes: 3 });
  assert.notEqual(st.verdict, 'stable');
  assert.equal(st.diagnostics.storage.negative, 1);
  assert.ok(st.modes.every((q) => q.lambda.re < 0), 'the default search sees only decay');
  assert.match(st.reason, /free energy is not convex at this state \(1 direction where it curves down\)/);
  const shifted = stability(bypass, sb.state, { modes: 2, shifts: [1e9] });
  assert.equal(shifted.verdict, 'unstable');
  near(shifted.modes[0].lambda.re, 7.86e8, 1e-3, 'the growing mode');
  // past the condition (bypassed too, so nothing but the inertia stands in the way)
  const bw = { ...wide, layers: [] }, sw = solve(bw, null);
  assert.ok(sw.ok, sw.reason);
  for (const opts of [{ modes: 3 }, { modes: 2, shifts: [1e9] }]) {
    const r = stability(bw, sw.state, opts);
    assert.equal(r.verdict, 'stable', JSON.stringify(opts));
    assert.equal(r.diagnostics.storage.negative, 0);
  }
});

test('the face\'s isotherm through the probes: duals, both gauges, the second law per kind (its stores jointly symmetric); a flipped charge is caught', () => {
  for (const ions of [NACL(10), CACL2(10)]) {
    const def = saltCell({ ions, V: 0.1 }), m = compile(def);
    assert.deepEqual(P.derivatives(m), []);
    assert.deepEqual(P.electricalGauge(m), []);
    assert.deepEqual(P.chemicalGauge(def, [0.3, -0.7]), []);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], kind);
  }
  // the layer's displacement with its sign flipped: +q/F from plane to edge, not a gradient
  const flipped = { ...diffuseCharge, name: 'flipped',
    value(p, x, s) { const r = diffuseCharge.value(p, x, s); for (let k = 0; k < s.length; k++) s[k] = -s[k]; return -r; },
    dual(p, X, o) { diffuseCharge.dual(p, X, o); for (let k = 0; k < o.length; k++) o[k] = -o[k]; return o; } };
  const m = compile(saltCell({ V: 0.1 }), { records: (recs) => recs.map((r) => ({ ...r, channels: r.channels.map((c) => (c.isotherm ? { ...c, law: flipped } : c)) })) });
  assert.ok(P.byKind(m, { samples: 3 }).store.violations.some((v) => /isotherm/.test(v.check)), 'the flipped layer');
});

test('strictly neutral sides: what takes a diffuse layer, and what is refused by name', () => {
  const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
  const d = saltCell();
  refuses({ ...d, interfaces: [{ ...d.interfaces[0], diffuse: undefined }] }, /its left side is strictly neutral \(ε = 0\), so its countercharge needs a diffuse layer: give diffuse: \{ epsr \}/);
  const r = saltCell({ analytic: false });
  refuses({ ...r, interfaces: [{ ...r.interfaces[0], diffuse: { epsr: 78.3 } }] }, /diffuse: a diffuse layer is a strictly neutral \(ε = 0\) side's/);
  refuses({ ...d, interfaces: [{ phi: 'pinned', species: d.interfaces[0].species }] }, /a pinned face beside a strictly neutral \(ε = 0\) side has nothing to hold its charge/);
  // (a bare face between two strictly neutral sides is a Donnan face, 1.x's default there: no charge on it)
  assert.equal(compile({ ...d, interfaces: [{ species: d.interfaces[0].species }] }).spec.faces[0].structure, 'donnan');
  refuses({ ...d, contacts: { ...d.contacts, left: { V: 0, phi: 'pinned', zeroCharge: 0 } } }, /contacts\.left\.phi: beside a strictly neutral \(ε = 0\) region a contact is 'bulk'/);
});

test('the ε = 0 bulk in frequency: solution().neutralBulk reports where its own displacement would set in, κ/ε, which the model leaves out', () => {
  // (the 2B faces review: the analytic cell's admittance is 0.7% off the resolved one's at 1e6 rad/s,
  // 9% at 1e7 and 68% at 1e8 on 10 mol/m³ NaCl, and impedance says nothing; κ = F²Σz²Dc/RT, ε the
  // layer's, at the bulk's least conductive node: here the cell at rest, uniform)
  const m = compile(saltCell({ V: 0 })), s = solve(m, null), b = solution(m, s.state).neutralBulk;
  assert.equal(b.length, 2);
  const kappa = (F * F * 2 * 1e-9 * 10) / (GAS_CONSTANT * 298.15);
  for (const x of b) {
    assert.ok(Math.abs(x.kappa / kappa - 1) < 1e-9 && x.epsr === 78.3, JSON.stringify(x));
    assert.ok(Math.abs(x.onset / (kappa / (78.3 * EPS0)) - 1) < 1e-9 && x.onset > 1e8 && x.onset < 1.2e8, `onset ${x.onset}`);
  }
  // a resolved cell (no analytic layer) reports none
  assert.equal(solution(compile(saltCell({ V: 0, analytic: false })), solve(compile(saltCell({ V: 0, analytic: false })), null).state).neutralBulk.length, 0);
});

test('the store\'s convexity has a margin: CaCl₂ bypassed at the edge of its mesh condition, a curvature of −1.8e-11 of its scale is unresolved, not a zero', () => {
  // The cold review's F3: the storage form counted a pivot within 1e-10 of its block's scale as a
  // zero, so a store curving down by less than that passed as convex, and the detailed-balance
  // shortcut (or the dissipation certificate, whose bound divides by Q) stood on it. Bisected in V on
  // the 1.95 nm edge half-cell: the layer's pivot crosses zero at 0.40571630 V, with admissible()
  // refusing from there on (it and the device-wide form agree to 3e-10 of the scale). At
  // 0.405716298520565 V the pivot is −1.8e-11: a zero before, and the verdict 'stable'.
  const at = (V) => compile(saltCell({ ions: CACL2(10), V, grid: { hmin: 4.1e-9, hmax: 1e-7 } }));
  const m = at(0.405716298520565);
  assert.equal(solve(m, null).ok, false, 'the condition refuses it');
  const b = { ...m, layers: [] }, s = solve(b, null);
  assert.ok(s.ok, s.reason);
  const st = stability(b, s.state, { modes: 2 });
  assert.equal(st.diagnostics.detailedBalance, true);
  assert.equal(st.diagnostics.storage.ok, false);
  assert.match(st.diagnostics.storage.reason, /the stored amounts' curvature in 1 direction is within 1e-8 of its scale/);
  assert.notEqual(st.verdict, 'stable', st.reason);
  // well inside the condition the store is resolved convex and the shortcut decides
  const w = at(0.4), sw = solve(w, null);
  assert.ok(sw.ok, sw.reason);
  const r = stability(w, sw.state, { modes: 2 });
  assert.equal(r.verdict, 'stable', r.reason);
  assert.deepEqual([r.diagnostics.storage.ok, r.diagnostics.storage.negative], [true, 0]);
});
