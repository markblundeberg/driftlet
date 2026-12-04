// The uncharged metal face's devices and closed forms (test2/electrode-uncharged.test.js): silver
// plating from a binary AgNO₃ solution through a stagnant layer, Ag | layer | bath, its face
// uncharged (no double layer) with Butler–Volmer for Ag⁺ + e⁻ = Ag(s), the silver a fixed
// participant. A binary electrolyte with one ion blocked has an exact steady state, migration
// included (Newman, Electrochemical Systems, §19 on the limiting current with no supporting
// electrolyte): NO₃⁻ carries no flux, so it sits in Boltzmann equilibrium, c₋ ∝ e^{fφ}; neutrality,
// c₊ = c₋ = c, then makes Ag⁺'s flux J = −2D₊·c', its profile linear, and the limiting current
// 2FD₊c_b/L, twice diffusion's. The edge's concentration c_s = c_b·(1 + i/i_lim) (i into the device at
// the metal, anodic positive: plating is i < 0), φ_edge − φ_bulk = V_T·ln(c_s/c_b), Ag⁺'s level drop
// across the layer 2V_T·ln(c_s/c_b), and Butler–Volmer, driftlet's form r = k0·(c_s/c_ref)^{1−α}·
// (e^{αA} − e^{−(1−α)A}) with A the reduction's affinity per RT, solved for A at r = −i/F. The
// metal's Fermi level then moves from rest by 2V_T·ln(c_s/c_b) − V_T·A.
// Beside a resolved electrolyte (ε > 0) the face's D = 0 is a Neumann condition, φ' = 0 at the wall,
// while the quasi-neutral bulk carries a field there, s = c'/c (in V_T per metre): a Debye-thin layer
// of space charge takes up the difference, ψ = ψ_out + sλ·e^{−x/λ} (linear Gouy–Chapman, λ at the
// wall's composition). μ̄ is level across it, so its only effect at O(sλ) is the rate's prefactor,
// read at the wall's c_s·e^{−sλ}: a first-order effect, sλ = 4.3e-5 at L = 100 µm, that the ε = 0
// closed form misses (measured: 8.6e-5 in NO₃⁻/Ag⁺ − 1 at the edge, 1/L in L) and this one has.
// Small-signal, at rest: Z = L_m/σ + R_Ω + R_ct + Z_d, R_Ω = L·RT/(F²c(D₊ + D₋)), R_ct = RT/(F²r₀),
// r₀ = k0·(c/c_ref)^{1−α}, and the finite-length diffusion of the salt at D_amb = 2D₊D₋/(D₊ + D₋),
// Z_d = t₋·RT/(F²cD₊)·tanh(kL)/k, k = √(iω/D_amb), t₋ = D₋/(D₊ + D₋): Randles' circuit with C_dl = 0,
// its Warburg the binary salt's (derivation in ~/.cache/driftlet-claude/2.0/uncharged-face/REPORT.md).
import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src2/constants.js';
import { ohmic, bath } from '../src2/kit.js';

export const T = 298.15, RT = Rg * T, VT = RT / F;
export const AG = { Dp: 1.648e-9, Dm: 1.902e-9, cb: 10, L: 1e-4, k0: 1e-3, alpha: 0.4, muAg: 1500, sigma: 6.3e7, Lm: 1e-6 };
export const couple = { equation: 'Ag+ + e- = Ag(s)', fixed: { 'Ag(s)': AG.muAg } };

// face: the face's own fields (phi 'uncharged' unless given); mirrored: the metal on the right
export function plating({ epsr = 0, L = AG.L, grid, face = { phi: 'uncharged' }, mirrored = false, k0 = AG.k0 } = {}) {
  const regions = [{ name: 'Ag', material: 'Ag', length: AG.Lm }, { name: 'layer', material: 'water', length: L, c0: { 'Ag+': AG.cb, 'NO3-': AG.cb } }];
  const contacts = { left: ohmic({ carriers: ['e-'] }), right: bath({ 'Ag+': AG.cb, 'NO3-': AG.cb }, { reference: 'phi' }) };
  return {
    T,
    species: [{ name: 'Ag+', z: 1, cRef: 1000 }, { name: 'NO3-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr, species: { 'Ag+': { D: AG.Dp, mu0: 0 }, 'NO3-': { D: AG.Dm, mu0: 0 } } }, Ag: { conductor: { species: 'e-', conductivity: AG.sigma } } },
    regions: mirrored ? [...regions].reverse() : regions,
    interfaces: { [mirrored ? 'layer|Ag' : 'Ag|layer']: { ...face, reactions: [{ ...couple, k0, alpha: AG.alpha }] } },
    contacts: mirrored ? { left: contacts.right, right: contacts.left } : contacts,
    grid: grid ?? { hmin: epsr ? 2e-10 : 1e-8, hmax: L / 400 },
  };
}
// a double layer in its place: C, its zero charge at rest (the couple at the bath's Ag⁺), a diffuse
// layer beside the strictly neutral water
export const doubleLayer = (C) => ({ capacitance: { C, zeroCharge: { E: 0, vs: { ...couple, at: { 'Ag+': AG.cb } } } }, diffuse: { epsr: 78.4 } });

// the rest: the couple's level at the bath, φ_bath = 0 (reference 'phi'), V_F = (μ̄_Ag⁺ − μ_Ag)/F
export const nernst = () => (RT * Math.log(AG.cb / 1000) - AG.muAg) / F;
export const ilim = (L = AG.L) => (2 * F * AG.Dp * AG.cb) / L;

// the steady state at i (A/m²): { cs, wall (the edge's Ag⁺), A, dV (V_F less its rest), phiE (φ_edge − φ_bath) };
// epsr > 0 adds the Debye layer at the wall
export function steady(i, { L = AG.L, epsr = 0 } = {}) {
  const cs = AG.cb * (1 + i / ilim(L)), s = (AG.cb - cs) / L / cs;
  const lam = epsr > 0 ? Math.sqrt((epsr * EPS0 * RT) / (F * F * 2 * cs)) : 0, wall = cs * Math.exp(-s * lam);
  const pre = AG.k0 * Math.pow(wall / 1000, 1 - AG.alpha), r = -i / F;
  const rate = (A) => pre * (Math.exp(AG.alpha * A) - Math.exp(-(1 - AG.alpha) * A));
  let lo = -200, hi = 200;
  for (let k = 0; k < 200; k++) { const m = (lo + hi) / 2; if (rate(m) > r) hi = m; else lo = m; }
  const A = (lo + hi) / 2;
  return { cs, wall, A, sl: s * lam, dV: 2 * VT * Math.log(cs / AG.cb) - VT * A, phiE: VT * Math.log(cs / AG.cb) };
}

// Z(ω) at rest, { re, im } Ω·m², the metal's own resistance included
export function randles(omega, { L = AG.L } = {}) {
  const { Dp, Dm, cb: c } = AG;
  const Ro = (L * RT) / (F * F * c * (Dp + Dm)), r0 = AG.k0 * Math.pow(c / 1000, 1 - AG.alpha), Rct = RT / (F * F * r0);
  const Damb = (2 * Dp * Dm) / (Dp + Dm), tm = Dm / (Dp + Dm), w = (tm * RT) / (F * F * c * Dp);
  // k = √(iω/D_amb) = q(1 + i), q = √(ω/(2D_amb)); tanh(kL)/k
  const q = Math.sqrt(omega / (2 * Damb)), x = q * L, y = q * L;
  const d = Math.cosh(2 * x) + Math.cos(2 * y), th = x > 20 ? [1, 0] : [Math.sinh(2 * x) / d, Math.sin(2 * y) / d];
  const kk = q * q * 2; // |k|² for k = q(1 + i)
  const zd = [(th[0] * q + th[1] * q) / kk, (th[1] * q - th[0] * q) / kk];
  return { re: AG.Lm / AG.sigma + Ro + Rct + w * zd[0], im: w * zd[1], Ro, Rct };
}
