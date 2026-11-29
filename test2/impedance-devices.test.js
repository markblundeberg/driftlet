// Impedance of the slice's four devices against closed forms (src2/impedance.js): the resistor's
// R ∥ C, the blocking salt cell's linear PNP (Macdonald) behind its Stern layers with
// Bazant–Thornton–Ajdari's numbers, the forward diode's DC limit and diffusion admittance, the
// isomer cell's dielectric. Each shown failing on a broken module first (the report lists which).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as fx from './slice-fixtures.js';
import { solution } from '../src2/readout.js';
import { steady, Z, dIdV, c, macdonald, F, R, EPS0 } from './impedance-helpers.js';

const decades = (from, to, perDecade) => Array.from({ length: Math.round((to - from) * perDecade) + 1 }, (_, k) => 10 ** (from + k / perDecade));

test('resistor: R in parallel with its geometric capacitance, R from σ = F²z²Dc/RT, one carrier and two, at 0 and 0.01 V', () => {
  // Uniform and neutral, the small signal is a uniform field (δn = 0 everywhere), so its Y is
  // σ/L + iωε/L on any grid. σ from the definition alone: c = N_D for one carrier; n and p from
  // n − p = N_D, np = n_i² for two.
  const ND = fx.perCm3(1e16), L = 1e-6, RT = R * fx.T300, C = (11.7 * EPS0) / L;
  for (const carriers of [['e-'], ['e-', 'h+']]) {
    const n = carriers.length === 1 ? ND : ND / 2 + Math.sqrt((ND * ND) / 4 + fx.ni2()), p = carriers.length === 1 ? 0 : fx.ni2() / n;
    const G = (F * F * (fx.si.Dn * n + fx.si.Dp * p)) / (RT * L), tau = C / G;
    for (const V of [0, 0.01]) {
      const { model, state } = steady(fx.resistor({ ND, L, V, carriers }));
      const omegas = decades(-6, 6, 1).map((x) => x / tau);
      const r = Z(model, state, omegas);
      for (let q = 0; q < omegas.length; q++) {
        const want = c.div([1, 0], [G, omegas[q] * C]);
        assert.ok(c.abs(c.sub([r.Z.re[q], r.Z.im[q]], want)) <= 1e-11 * c.abs(want), `${carriers} at ${V} V, ωτ ${omegas[q] * tau}: ${r.Z.re[q]} ${r.Z.im[q]} vs ${want}`);
      }
    }
  }
});

test('salt cell between blocking plates: linear PNP (Macdonald) behind two Stern layers, second order in the grid; Bazant–Thornton–Ajdari\'s numbers', () => {
  // Symmetric 1 mM salt, equal D = 1e-9 m²/s, a 1 µm gap, ε_r 78.4, Stern C_S = 0.2 F/m² per plate,
  // at rest. The continuum: Z = 2d/(εDk²) + 2 tanh(kd)/(iωελ²k³) + 2/(iωC_S), d = L/2,
  // k² = (1 + iωλ²/D)/λ² (impedance-helpers.js macdonald). The discrete cell on uniform grids of 1
  // and 0.5 nm: its error falls fourfold (3.99 measured) and the Richardson extrapolation is within
  // 7e-7 of the formula from 1 rad/s to 1 GHz·2π. With pinned walls (no Stern) too, the laws there
  // reading the held φ̂ beside them. The numbers (BTA 2004, Phys. Rev. E 70, 021506, whose L is the
  // half gap): λ_D = 9.61370 nm, C_D = ε/λ_D = 0.0722 F/m², δ = C_D/C_S = 0.361, the cell's
  // C = (2/C_D + 2/C_S)⁻¹ = 0.0265263 F/m², R_b = L·RT/(2F²c₀D) = 1.33142e-4 Ω·m², and the charging
  // time τ_c = λ_D·(L/2)/(D(1 + δ)) = R_b·C = 3.53177 µs. On the plateau between 1/τ_c and D/λ²,
  // Re Z = R_b·(1 − 3λ_D/L), the diffuse layers taking their share of the bulk's resistance.
  const eps = 78.4 * EPS0, D = 1e-9, c0 = 1, L = 1e-6, RT = R * 298.15;
  const lam = Math.sqrt((eps * RT) / (2 * F * F * c0)), CD = eps / lam, Ccell = 1 / (2 / CD + 2 / 0.2), Rb = (L * RT) / (2 * F * F * c0 * D);
  assert.ok(Math.abs(lam / 9.6137e-9 - 1) < 1e-5 && Math.abs(Ccell / 0.0265263 - 1) < 1e-5 && Math.abs(Rb / 1.331424e-4 - 1) < 1e-6);
  assert.ok(Math.abs((lam * (L / 2)) / (D * (1 + CD / 0.2)) / (Rb * Ccell) - 1) < 1e-12, 'BTA\'s τ_c is R_b·C');
  const omegas = [1, 1e2, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9];
  const wall = { V: 0, phi: 'pinned', zeroCharge: 0 };
  for (const [name, Cs, make] of [['Stern plates', 0.2, (g) => fx.salt({ V: 0, grid: g })], ['pinned walls', undefined, (g) => ({ ...fx.salt({ V: 0, grid: g }), contacts: { left: wall, right: wall } })]]) {
    const runs = [1e-9, 0.5e-9].map((h) => {
      const { model, state } = steady(make({ hmin: h, hmax: h }));
      const r = Z(model, state, omegas);
      return omegas.map((_, q) => [r.Z.re[q], r.Z.im[q]]);
    });
    omegas.forEach((w, q) => {
      const m = macdonald({ w, eps, D, c0, L, Cs }), size = c.abs(m);
      const e1 = c.abs(c.sub(runs[0][q], m)) / size, e2 = c.abs(c.sub(runs[1][q], m)) / size;
      const rich = c.sub(c.mul([4 / 3, 0], runs[1][q]), c.mul([1 / 3, 0], runs[0][q]));
      assert.ok(e1 / e2 > 3.8 && e1 / e2 < 4.2, `${name}, ω ${w}: second order (${e1}, ${e2})`);
      assert.ok(c.abs(c.sub(rich, m)) <= 2e-6 * size, `${name}, ω ${w}: Richardson ${rich} vs ${m}`);
      // the real part on its own scale (a small part of |Z| away from the RC corner: 1e-4 of it at
      // 1 GHz·2π, where the extrapolation leaves 5.7e-6 of it, its errors falling 4.4-fold there)
      assert.ok(Math.abs(rich[0] / m[0] - 1) <= 1e-5, `${name}, ω ${w}: Re Z ${rich[0]} vs ${m[0]}`);
    });
    if (Cs) {
      // the plateau and the charging: Re Z at 1e4 rad/s is R_b(1 − 3λ/L), and C = −1/(ω·Im Z) at 1 rad/s
      // the cell's, each from the extrapolated grid
      const rich = (q) => c.sub(c.mul([4 / 3, 0], runs[1][q]), c.mul([1 / 3, 0], runs[0][q]));
      assert.ok(Math.abs(rich(2)[0] / (Rb * (1 - (3 * lam) / L)) - 1) < 1e-5, `plateau: ${rich(2)[0]} vs R_b(1 − 3λ/L) ${Rb * (1 - (3 * lam) / L)}`);
      assert.ok(Math.abs(-1 / rich(0)[1] / Ccell - 1) < 1e-5, `C at 1 rad/s ${-1 / rich(0)[1]} vs ${Ccell}`);
    }
  }
});

test('diode forward: the DC limit dI/dV, and the diffusion admittance θ·coth θ of each short side, the junction\'s own loss measured apart', () => {
  // pn at 0.5 V, 1e16 cm⁻³ each side, no recombination: each minority carrier diffuses across its
  // quasi-neutral side, W = L − W_dep/2 (the depletion approximation), to an ohmic contact; linear
  // diffusion with δp(W) = 0 gives the side's admittance G_k·θ coth θ, θ = W·√(iω/D_k), G_k = J_k/V_T
  // (each carrier's current from its own hold's readback), its long-diode limit Re ∝ √ω above D/W².
  // The junction's admittance is 1/(Z − R_s) (R_s the bulks', Re Z at 1e11 rad/s). The depletion
  // capacitance isn't lossless: the space-charge region's own carriers give it a conductance
  // ∝ ω²·C_j², measured at 0 V where diffusion is negligible (4.7e-10·ω²C_j², and 4.6e-10 at −0.5 V)
  // and taken off. Against the closed form, the shape Re Y(ω)/Re Y(0) from 1e8 to 1e10 rad/s
  // within 2% (measured within 1.1%). What the closed form leaves out shows on either side: without
  // that loss taken off, +26% at 1e10 rad/s; at 0.6 V and up, the injection the low-injection form
  // ignores (p/N 5e-3), −4% and growing. (The test this replaces checked 0.6 V, where the two
  // errors cancel to 0.8%: the cold review's find.)
  const N = fx.perCm3(1e16), L = 2e-6, RT = R * fx.T300, VT = RT / F;
  const omegas = [0, 1e8, 3e8, 1e9, 3e9, 1e10, 1e11];
  const junction = (Va) => {
    const { model, state } = steady(fx.diode({ Va }));
    const r = Z(model, state, omegas, { terminals: ['left'] });
    const Yj = omegas.map((_, q) => c.div([1, 0], [r.Z.re[q] - r.Z.re[6], r.Z.im[q]]));
    return { model, state, r, Yj, Cj: Yj[1][1] / 1e8 };
  };
  const rest = junction(0), loss = (w, Cj) => (rest.Yj[5][0] / (rest.Cj * rest.Cj)) * (w / 1e10) * (w / 1e10) * Cj * Cj;
  for (const q of [1, 3, 5]) assert.ok(Math.abs(rest.Yj[q][0] / (rest.Yj[5][0] * (omegas[q] / 1e10) ** 2) - 1) < 0.02, `the loss at 0 V goes as ω²: ω ${omegas[q]}`);
  const Va = 0.5, d = junction(Va);
  assert.ok(Math.abs(d.r.Z.re[0] * dIdV(d.model, d.state, 'left') - 1) < 1e-8, 'the DC limit');
  const sup = Object.fromEntries(solution(d.model, d.state).supply.filter((x) => x.terminal === 'left').map((x) => [x.key, x.value]));
  const Gn = (-F * sup['eta@0:0']) / VT, Gp = (F * sup['eta@0:1']) / VT;
  assert.ok(Math.abs(Gn / Gp / (fx.si.Dn / fx.si.Dp) - 1) < 1e-9, 'J_n/J_p = D_n/D_p, the two sides equal');
  const vbi = VT * Math.log((N * N) / fx.ni2()), W = L - Math.sqrt(((2 * 11.7 * EPS0 * (vbi - Va)) / F) * (2 / N)) / 2;
  const side = (Wk, D, w) => (w === 0 ? [1, 0] : c.mul(c.mul([Wk, 0], c.sqrt([0, w / D])), c.coth(c.mul([Wk, 0], c.sqrt([0, w / D])))));
  const Yd = (w) => c.add(c.mul([Gn, 0], side(W, fx.si.Dn, w)), c.mul([Gp, 0], side(W, fx.si.Dp, w)));
  for (let q = 1; q <= 5; q++) {
    const got = (d.Yj[q][0] - loss(omegas[q], d.Cj)) / d.Yj[0][0], want = Yd(omegas[q])[0] / Yd(0)[0];
    assert.ok(Math.abs(got / want - 1) < 2e-2, `ω ${omegas[q]}: Re Y_j rises ×${got}, θ coth θ ×${want}`);
  }
  // the loss is what made the difference: without it, 26% at 1e10
  assert.ok(d.Yj[5][0] / d.Yj[0][0] / (Yd(1e10)[0] / Yd(0)[0]) - 1 > 0.2, 'the junction\'s own loss, uncorrected');
});

test('the diffusion admittance where nothing has to be subtracted: a trace cation between two Stern electrodes, G·u·coth u', () => {
  // The cold review's closed form (its warburg.mjs): T⁺ (1 µM in 100 mM NaCl, λ_D 0.96 nm in a 10 µm
  // gap) held at both Stern electrodes, which block Na⁺ and Cl⁻. Below the cell's charging rate the
  // bulk field is screened and T⁺ crosses by diffusion between two planes whose concentrations follow
  // the electrodes, so Y_T = G_T·u·coth u, u = (L/2)·√(iω/D_T), G_T = F²D_T·c_T/(RT·L), c_T the bulk's
  // in the steady state. Y_T = Y(with T⁺) − Y(the same cell, plates blocking). Exact at DC; within
  // 1e-4 to ω = 10 rad/s, through the bend at ω ≈ 28 (O(λ_D/L) corrections, growing as λ_D√(ω/D)).
  const T = 298.15, RT = R * T, VT = RT / F, L = 1e-5, c0 = 100, DT = 0.7e-9, cT = 1e-3;
  const grid = { hmin: 1e-10, hmax: L / 100, ratio: 1.15 };
  const cell = (withT) => {
    const mat = { epsr: 78.4, species: { 'Na+': { D: 1e-9, mu0: 0, cRef: 1000 }, 'Cl-': { D: 1e-9, mu0: 0, cRef: 1000 }, ...(withT ? { 'T+': { D: DT, mu0: 0, cRef: 1000 } } : {}) } };
    const el = (V) => (withT ? { V, terminal: 'T+', species: { 'T+': { type: 'equilibrium', offset: VT * Math.log(cT / 1000) } }, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 } : { V, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 });
    return { T, species: [{ name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }, ...(withT ? [{ name: 'T+', z: 1 }] : [])], materials: { water: mat },
      regions: [{ material: 'water', length: L, c0: { 'Na+': c0, 'Cl-': c0 + (withT ? cT : 0), ...(withT ? { 'T+': cT } : {}) }, grid }], contacts: { left: el(0), right: el(0) } };
  };
  const a = steady(cell(true)), b = steady(cell(false));
  const sol = solution(a.model, a.state), mid = Math.floor(a.model.spec.grid.nNodes / 2);
  const G = (F * F * DT * 1000 * Math.exp((sol.mu['T+'][mid] - F * sol.phi[mid]) / RT)) / (RT * L);
  const omegas = [0, 0.1, 1, 3, 10];
  const ya = Z(a.model, a.state, omegas), yb = Z(b.model, b.state, omegas);
  omegas.forEach((w, q) => {
    const yT = [ya.Y.re[q] - yb.Y.re[q], ya.Y.im[q] - yb.Y.im[q]], u = c.mul([L / 2, 0], c.sqrt([0, w / DT]));
    const want = w === 0 ? [G, 0] : c.mul([G, 0], c.mul(u, c.coth(u)));
    assert.ok(c.abs(c.sub(yT, want)) <= (w === 0 ? 1e-12 : 1e-4) * c.abs(want), `ω ${w}: Y_T ${yT} vs G·u·coth u ${want}`);
  });
});

test('isomer cell: its dielectric at every ω; the chemistry, closed and neutral, is silent at the plates', () => {
  // A ⇌ B of neutral isomers between pinned blocking plates: nothing charged moves, so the terminal
  // sees ε/L alone, Z = 1/(iωC) with Re Z exactly 0, at every ω, and Y(0) = 0. (A chemical drive, a
  // reservoir holding A at a contact, would enter as a held level whose value reads a μ control
  // instead of V̂: the same pin on the pencil's border, its response the reservoir's supply; the
  // slice's holds read only terminal voltages, so it isn't built.)
  const { model, state } = steady(fx.isomers({ V: 0 }));
  const C = (10 * EPS0) / 1e-6, omegas = decades(-3, 15, 1);
  const r = Z(model, state, [0, ...omegas]);
  assert.ok(r.Y.re[0] === 0 && r.Y.im[0] === 0);
  omegas.forEach((w, k) => {
    assert.equal(r.Z.re[k + 1], 0, `ω ${w}: Re Z`);
    assert.ok(Math.abs(-1 / (w * r.Z.im[k + 1]) / C - 1) < 1e-12, `ω ${w}: C ${-1 / (w * r.Z.im[k + 1])} vs ${C}`);
  });
});
