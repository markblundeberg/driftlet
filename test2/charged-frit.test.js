// A charged frit between baths, cold: junction.html's salt bridge. 3 M KCl | a strictly neutral frit
// with fixed anions X | a NaCl sample, each bath holding the other side's ions at a 1e-6 mol/m³ trace.
// The cold start's tier 1 spreads each held level linearly in x, mixing the baths' concentrations
// geometrically: Na⁺ 59 µm into the frit (X 9 mM, 10 mM NaCl) started at 4.2e-6 against the steady
// state's 0.84 mol/m³, 12 RT under, and Newton's corrections there grew 12-fold an iteration to 1e18 RT
// (θ 1.00 at every damping: "Newton stalled ... worst row the level of Na+"). The retry that mixes such
// stretches linearly (start.js tier 2c, Henderson's profile) skipped them: a box with fixed charge, and in
// the page's bridge | frit | sample a level shared across a Donnan face, a store each side. 1.x
// converged at every one of the page's cells. Now a strictly neutral box with fixed charge takes the mix,
// its φ̂ by neutrality after (a Donnan equilibrium with the mixed solution), and a Donnan face's level the
// mix on its first side, both sides' φ̂ re-solved.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { bath } from '../src2/kit.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, names = ['K+', 'Na+', 'Cl-'], z = [1, 1, -1];

// Teorell–Meyer–Sievers' model for a mixed electrolyte, solved by shooting: a Donnan equilibrium at each
// face, electroneutral Nernst–Planck inside (Σ z c = X), zero current. Its closed form covers one salt;
// here each half is integrated from its face to the middle by RK4 in c, and the fluxes J_K, J_Na are
// found by Newton on the mismatch there (J_Cl = J_K + J_Na). Returns Δφ, bath to bath, in RT/F.
function tms({ left, right, X, D, L = 1e-3, steps = 20000 }) {
  const donnan = (b) => { // inside c_i = c_i^bath e^{−z_i ψ}: cp e^{−ψ} − cm e^{ψ} = X
    const cp = b[0] + b[1], em = (X + Math.sqrt(X * X + 4 * cp * b[2])) / (2 * cp);
    return { psi: -Math.log(em), c: [b[0] * em, b[1] * em, b[2] / em] };
  };
  const dl = donnan(names.map((n) => left[n])), dr = donnan(names.map((n) => right[n]));
  const rhs = (c, J, out) => {
    let num = 0, den = 0;
    for (let i = 0; i < 3; i++) { num += (z[i] * J[i]) / D[i]; den += z[i] * z[i] * c[i]; }
    for (let i = 0; i < 3; i++) out[i] = -J[i] / D[i] + (z[i] * c[i] * num) / den;
    out[3] = -num / den;
  };
  const run = (c0, J, x0, x1) => {
    const y = [...c0, 0], k = [[], [], [], []], t = [], h = (x1 - x0) / steps;
    for (let s = 0; s < steps; s++) {
      rhs(y, J, k[0]);
      for (let i = 0; i < 4; i++) t[i] = y[i] + 0.5 * h * k[0][i]; rhs(t, J, k[1]);
      for (let i = 0; i < 4; i++) t[i] = y[i] + 0.5 * h * k[1][i]; rhs(t, J, k[2]);
      for (let i = 0; i < 4; i++) t[i] = y[i] + h * k[2][i]; rhs(t, J, k[3]);
      for (let i = 0; i < 4; i++) y[i] += (h / 6) * (k[0][i] + 2 * k[1][i] + 2 * k[2][i] + k[3][i]);
    }
    return y;
  };
  const at = ([jk, jn]) => { const J = [jk, jn, jk + jn], a = run(dl.c, J, 0, L / 2), b = run(dr.c, J, L, L / 2); return { r: [a[0] - b[0], a[1] - b[1]], a, b }; };
  let J = [(D[0] * (left['K+'] - right['K+'])) / L, (D[1] * (left['Na+'] - right['Na+'])) / L];
  for (let it = 0; it < 40; it++) {
    const m = at(J), jac = [[0, 0], [0, 0]];
    for (let k = 0; k < 2; k++) { const Jp = [...J], h = 1e-7 * Math.abs(J[k]); Jp[k] += h; const p = at(Jp); jac[0][k] = (p.r[0] - m.r[0]) / h; jac[1][k] = (p.r[1] - m.r[1]) / h; }
    const det = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0];
    const dJ = [-(m.r[0] * jac[1][1] - m.r[1] * jac[0][1]) / det, -(jac[0][0] * m.r[1] - jac[1][0] * m.r[0]) / det];
    let lam = 1;
    for (; lam > 1e-6; lam /= 2) { const t = at([J[0] + lam * dJ[0], J[1] + lam * dJ[1]]); if ([...t.a.slice(0, 3), ...t.b.slice(0, 3)].every((v) => v > 0) && Math.hypot(...t.r) < Math.hypot(...m.r)) break; }
    J = [J[0] + lam * dJ[0], J[1] + lam * dJ[1]];
    if (Math.abs(dJ[0]) < 1e-12 * Math.abs(J[0]) && Math.abs(dJ[1]) < 1e-12 * Math.abs(J[1])) break;
  }
  const m = at(J);
  return dl.psi + (m.a[3] - m.b[3]) - dr.psi;
}

const D = { 'K+': 1.957e-9, 'Na+': 1.334e-9, 'Cl-': 2.032e-9 };
const water = (f = 1) => ({ epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: D[n] / f, mu0: 0 }])) });
const baths = (c, tr) => [{ 'K+': 3000, 'Na+': tr, 'Cl-': 3000 + tr }, { 'K+': tr, 'Na+': c, 'Cl-': c + tr }];

test('a charged frit between 3 M KCl and dilute NaCl, each bath\'s absent ions at 1e-6: the cold solve converges, to Teorell–Meyer–Sievers\' membrane potential', () => {
  for (const [X, c] of [[9, 10], [99, 100], [9, 1], [0, 10]]) {
    const [left, right] = baths(c, 1e-6);
    const r = compile({
      T, species: names.map((n, i) => ({ name: n, z: z[i], cRef: 1000 })), materials: { water: water(), frit: water(10) },
      regions: [{ name: 'frit', material: 'frit', length: 1e-3, fixedCharge: -X * FARADAY }],
      contacts: { left: bath(left, { reference: 'Cl-', material: 'water' }), right: bath(right, { reference: 'Cl-', material: 'water', I: 0 }) },
      grid: { hmin: 0.5e-6, hmax: 20e-6, ratio: 1.15 },
    }).solve();
    assert.ok(r.ok, `X ${X} mM, ${c} mM NaCl: ${r.reason}`);
    // the terminals read each bath by its Cl⁻: V_R − V_L = Δφ − (RT/F) ln(c_Cl,R / c_Cl,L), Δφ bath to bath
    // (2.0's own phi at the end nodes is inside the frit, past each Donnan step)
    const want = VT * (tms({ left, right, X, D: names.map((n) => D[n] / 10) }) - Math.log(right['Cl-'] / left['Cl-']));
    const got = r.terminals.right.V - r.terminals.left.V;
    // (the grid's: 3.0 µV at hmax 20 µm, 2.5 at 10, 2.0 at 5, hmin 0.5 µm held, at X 9 mM and 10 mM NaCl, 155.1025 mV)
    assert.ok(Math.abs(got - want) < 1.5e-5, `X ${X} mM, ${c} mM NaCl: ${(1000 * got).toFixed(4)} mV, TMS ${(1000 * want).toFixed(4)} mV`);
  }
});

test('junction.html\'s salt bridge, bridge | charged frit | stirred sample: the cold solve converges where the slider reaches, to 1.x\'s junction potential', () => {
  // (four of the page's cells, 1.x's page's Δφ through its own bridgeE; 2.0's page agrees at all 756 of
  // the sliders' cells to 1e-12 mV: bridge-src2's scratch grid-vs-1x.mjs)
  for (const [X, c, onex] of [[9, 10, 0.00855997295277], [99, 10 ** 2.5, 0.00373828868276], [99, 10 ** 0.5, 0.0865731937597], [10 ** 0.2 - 1, 1, 0.00357559751154]]) {
    const [left, right] = baths(c, 1e-6);
    const r = compile({
      T, species: names.map((n, i) => ({ name: n, z: z[i], cRef: 1000 })),
      materials: { water: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: DL[n], mu0: 0 }])) }, frit: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: DL[n] / 10, mu0: 0 }])) } },
      regions: [
        { name: 'bridge', material: 'water', length: 0.2e-3 },
        { name: 'frit', material: 'frit', length: 1e-3, fixedCharge: -X * FARADAY },
        { name: 'sample', material: 'water', length: 0.1e-3, mixing: 1e-5 },
      ],
      contacts: { left: bath(left, { reference: 'Cl-' }), right: bath(right, { reference: 'Cl-', I: 0 }) },
      grid: { hmin: 0.5e-6, hmax: 20e-6, ratio: 1.15 },
    }).solve();
    assert.ok(r.ok, `X ${X.toPrecision(3)} mM, ${c.toPrecision(3)} mM NaCl: ${r.reason}`);
    const dphi = r.phi.at(-1) - r.phi[0];
    assert.ok(Math.abs(dphi - onex) < 1e-9, `X ${X.toPrecision(3)} mM, ${c.toPrecision(3)} mM NaCl: ${dphi} V, 1.x ${onex} V`);
  }
});

// the page's ions: D from the limiting molar conductivities, λ° (S cm² mol⁻¹), D = λ° RT / (z² F²)
const DL = Object.fromEntries(Object.entries({ 'K+': 73.5, 'Na+': 50.11, 'Cl-': 76.31 }).map(([n, l]) => [n, (l * 1e-4 * GAS_CONSTANT * T) / (FARADAY * FARADAY)]));

test('the salt bridge\'s cold solve starts from the mixed concentrations, its stretches spanning nine decades: one Newton run, where the plain start stalled first', () => {
  // (the plain start, tier 1's levels, stalled at 11 of the page's frit sweep's 15 cells, 16–26
  // iterations before the mixed start's 16–17 converged: about a third of each cell. steady.js starts
  // mixed where a stretch's holds span three decades or more, the plain start after it; 2.0/speed-a)
  for (const [X, c] of [[9, 10], [0, 10], [99, 100]]) {
    const [left, right] = baths(c, 1e-6);
    const r = compile({
      T, species: names.map((n, i) => ({ name: n, z: z[i], cRef: 1000 })),
      materials: { water: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: DL[n], mu0: 0 }])) }, frit: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: DL[n] / 10, mu0: 0 }])) } },
      regions: [
        { name: 'bridge', material: 'water', length: 0.2e-3 },
        { name: 'frit', material: 'frit', length: 1e-3, fixedCharge: -X * FARADAY },
        { name: 'sample', material: 'water', length: 0.1e-3, mixing: 1e-5 },
      ],
      contacts: { left: bath(left, { reference: 'Cl-' }), right: bath(right, { reference: 'Cl-', I: 0 }) },
      grid: { hmin: 0.5e-6, hmax: 20e-6, ratio: 1.15 },
    }).solve();
    assert.ok(r.ok, `X ${X} mM, ${c} mM NaCl: ${r.reason}`);
    assert.equal(r.diagnostics.mixedStart, true, `X ${X} mM, ${c} mM NaCl: the mixed start`);
    assert.equal(r.diagnostics.runs, 1, `X ${X} mM, ${c} mM NaCl: ${r.diagnostics.runs} Newton runs, ${r.diagnostics.iterations} iterations`);
  }
});
