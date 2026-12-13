// An insertion host's fixtures (test/host.test.js): a slab of host (Li⁰ on a lattice, its
// electrons ohmic, φ-free), Li inserted through a port's reaction at its left face (the port's
// outside phase the electrolyte, its terminal Li⁺), its electrons collected at the right contact
// (V = 0), which blocks Li (or holds it: transmissive). 25 °C.
import { GAS_CONSTANT, FARADAY as F } from '../src/constants.js';

export const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;

export function slab({ L = 1e-5, D = 1e-14, cMax = 3e4, theta = 0.5, g = 0, mu0 = 0, k0 = 1e-2, alpha = 0.5, w = 2e-9, V, I, sigma = 1e8, grid = { hmin: 1e-9, hmax: 2e-7, ratio: 1.05 }, held = false } = {}) {
  const c0 = theta * cMax;
  // the port at its rest (θ uniform): V = V_T·(ζ(θ) + μ°/RT)
  const rest = VT * (Math.log(theta / (1 - theta)) + g * theta + mu0 / RT);
  return {
    T,
    species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: sigma }, inserted: { Li: { D, mu0, cMax, g } } } },
    regions: [{ name: 'host', material: 'host', length: L, c0: { Li: c0 }, grid }],
    contacts: {
      left: {},
      right: { terminal: 'e-', species: { 'e-': 'equilibrium', ...(held && { Li: { type: 'equilibrium', mu: mu0 + RT * (Math.log(theta / (1 - theta)) + g * theta) } }) } },
    },
    ports: [{ name: 'electrolyte', region: 'host', from: 0, to: w, terminal: 'Li+', area: 1 / w, ...(I !== undefined ? { I } : { V: V ?? rest }),
      reactions: [{ equation: 'Li+ + e- = Li', k0, alpha }] }],
  };
}

// complex arithmetic on [re, im]
const add = (p, q) => [p[0] + q[0], p[1] + q[1]], sub = (p, q) => [p[0] - q[0], p[1] - q[1]];
const mul = (p, q) => [p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0]];
const div = (p, q) => { const d = q[0] ** 2 + q[1] ** 2; return [(p[0] * q[0] + p[1] * q[1]) / d, (p[1] * q[0] - p[0] * q[1]) / d]; };
const csqrt = (p) => { const r = Math.sqrt(Math.hypot(...p)), t = Math.atan2(p[1], p[0]) / 2; return [r * Math.cos(t), r * Math.sin(t)]; };
// coth z = 1 + 2/(e^{2z} − 1) and tanh z = 1 − 2/(e^{2z} + 1), Re z ≥ 0, without overflow or cancellation
function ce2m1([a, b]) { return [Math.expm1(2 * a) * Math.cos(2 * b) - 2 * Math.sin(b) ** 2, Math.exp(2 * a) * Math.sin(2 * b)]; }
export const coth = (z) => (z[0] > 300 ? [1, 0] : add([1, 0], div([2, 0], ce2m1(z))));
export const tanh = (z) => (z[0] > 300 ? [1, 0] : sub([1, 0], div([2, 0], add(ce2m1(z), [2, 0]))));

// The slab's impedance at the port, linearised at a uniform θ (Ω·m², [re, im]): in the window
// [0, w], jω·c_m·u = D_m·u'' + g_r·(v − u) (the insertion, g_r = a·k0·e^{αζ}·(1 − θ), per volume: the
// activity's e^{αζ}, the transition state's site (1 − θ), host.js vacant); beyond
// it, jω·c_m·u = D_m·u''; u' = 0 at the left face; at L, u' = 0 (blocked: Li stays) or u = 0 (held).
// u = δζ of Li, v = δ(V_port − V_collector)/V_T, c_m = c_max·dθ/dζ, D_m = D·c_max·θ(1 − θ) (Darken).
// Inside: u = u_p + B·cosh(q1 x), u_p = g_r v/(g_r + jωc_m), q1² = (jωc_m + g_r)/D_m; beyond:
// f(x) = cosh or sinh of q2(L − x), q2² = jωc_m/D_m, t = f'/f at w; matching at w gives
// A·f(w) = u_p/(1 − t·coth(q1 w)/q1), and I = F·g_r·[w(v − u_p) − A f(w)·t/q1²].
export function slabZ(omega, { L = 1e-5, D = 1e-14, cMax = 3e4, theta = 0.5, g = 0, mu0 = 0, k0 = 1e-2, w = 2e-9, held = false } = {}) {
  const zeta = Math.log(theta / (1 - theta)) + g * theta;
  const cm = (cMax * theta * (1 - theta)) / (1 + g * theta * (1 - theta)), Dm = D * cMax * theta * (1 - theta);
  // (the rate's prefactor reads the store's ζ = η − μ°/RT, gauge-free: e^{αζ}, not e^{α(ζ + μ°/RT)}; and
  // its transition state takes a vacant site, 1 − θ)
  const gr = (1 / w) * k0 * Math.exp(0.5 * zeta) * (1 - theta), jwc = [0, omega * cm];
  const up = div([gr, 0], add([gr, 0], jwc));
  const q1 = csqrt(div(add(jwc, [gr, 0]), [Dm, 0])), q2 = csqrt(div(jwc, [Dm, 0]));
  const x2 = mul(q2, [L - w, 0]);
  const t = mul([-1, 0], mul(q2, held ? coth(x2) : tanh(x2)));
  const Af = div(up, sub([1, 0], div(mul(t, coth(mul(q1, [w, 0]))), q1)));
  const I = mul([F * gr, 0], sub(mul([w, 0], sub([1, 0], up)), div(mul(Af, t), mul(q1, q1))));
  return div([VT, 0], I);
}
// Warburg's finite forms, R_D = RT·L/(F²·D_m), τ = L²·c_m/D_m: blocked R_D·coth(√(jωτ))/√(jωτ),
// held (transmissive) R_D·tanh(√(jωτ))/√(jωτ)
export function warburg(omega, { L = 1e-5, D = 1e-14, cMax = 3e4, theta = 0.5, g = 0, held = false } = {}) {
  const cm = (cMax * theta * (1 - theta)) / (1 + g * theta * (1 - theta)), Dm = D * cMax * theta * (1 - theta);
  const RD = (RT * L) / (F * F * Dm), s = csqrt([0, (omega * L * L * cm) / Dm]);
  return mul([RD, 0], div(held ? tanh(s) : coth(s), s));
}

// The battery template's particle (docs/templates-electrochemistry.md's "a battery particle discharging"), on a coarser grid: a
// sphere of host 5 µm across its radius, Li at x = 0.1 of cMax = 5e4 mol/m³ against an OCV of
// 4 V − V_T ln(x/(1 − x)), its electrons out at the right contact (I: 0 by default), Li⁺ in through a
// port's 10 nm skin at k0 = 1. I is the 0.88C discharge current (A: a sphere's totals); the amount it
// conserves reads −Li + Q/F (mol), so lithium(r) is the lithium the state holds, with what has passed.
export function batteryParticle() {
  const R = 5e-6, cMax = 50000, xs = Array.from({ length: 99 }, (_, k) => (k + 1) / 100), volume = (4 / 3) * Math.PI * R * R * R;
  const def = {
    T, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-14, mu0: -4 * F, cMax, ocv: { x: xs, E: xs.map((x) => 4 - VT * Math.log(x / (1 - x))) } } } } },
    geometry: { type: 'spherical', r0: 0 },
    regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: 0.1 * cMax } }],
    contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
    ports: { electrolyte: { region: 'particle', window: [R - 10e-9, R], terminal: 'Li+', area: 1 / 10e-9, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } },
    grid: { hmin: R / 100, hmax: R / 10 },
  };
  return { def, R, I: -(0.88 * F * cMax * volume) / 3600, Li0: 0.1 * cMax * volume, lithium: (r) => -r.amounts[0].amount };
}
