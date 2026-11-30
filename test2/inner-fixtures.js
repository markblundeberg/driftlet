// Inner planes beside a conductor's face (test2/electrode-inner.test.js): an adsorbate's triple
// layer between a metal and an electrolyte, its independent closed form, and the cells it's tested
// on. None of it src2's code.
import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src2/constants.js';
import { metal, held } from './electrode-fixtures.js';

export const T = 298.15, RT = Rg * T, VT = RT / F, f = F / RT, EPSR = 78.3, eps = EPSR * EPS0;

// The diffuse layer's charge for a drop p = φ_OHP − φ_bulk (V) in a bulk of c (mol/m³) of ions z:
// q = −sign(p)·√(2εRT Σ c(e^{−z f p} − 1)) (Grahame)
export const qDiffuse = (c, z, p) => -Math.sign(p) * Math.sqrt(Math.max(0, 2 * eps * RT * c.reduce((t, ci, i) => t + ci * Math.expm1(-z[i] * f * p), 0)));

// Frumkin's isotherm inverted, θ from ζ = ln(θ/(1 − θ)) + gθ (g > −4), by bisection in y = ln(θ/(1 − θ))
export function frumkin(zeta, g) {
  let lo = -800, hi = 800;
  for (let k = 0; k < 200; k++) { const y = (lo + hi) / 2, t = 1 / (1 + Math.exp(-y)); if (y + g * t > zeta) hi = y; else lo = y; }
  return 1 / (1 + Math.exp(-(lo + hi) / 2));
}

// One conductor's face with an inner plane, the metal left of it: V_F − φ_bulk = E (V), the Stern gap
// C (F/m², its dipole −zc), the inner plane Q (its adsorbate of charge za on sites Γ_s, Frumkin's g,
// μ°_solution − μ°_adsorbed = dmu J/mol, from ion ia of the bulk), its gap Ci onward to the outer
// plane P, the diffuse layer beyond. With x1 = φ_Q − φ_b, x2 = φ_P − φ_b:
//     σ_M = C(E − zc − x1),   Ci(x1 − x2) = σ_M + q_a,   q_d(x2) = −Ci(x1 − x2),   q_a = za·F·Γ_s·θ,
// θ at equilibrium from ln(θ/(1 − θ)) + gθ = ln(c_a/c_ref) − za·f·x1 + dmu/RT (the adsorbate's μ̄
// its species' in the bulk, flat across the layer), or prescribed (theta: the planes at a θ held off
// equilibrium). Given x2, x1 = x2 − q_d(x2)/Ci; the residual σ_M + q_a − Ci(x1 − x2) rises in x2 for an
// anion or a prescribed θ, bisected. Returns the planes, θ, σ_M, q_a and the affinity
// a = η_species − η_adsorbate (in RT).
export function tripleFace({ c, z, E, C = 0.2, zc = 0, Ci = 0.8, ia, dmu, sites, g = 0, cref = 1000, theta: fixed }) {
  const za = z[ia], lnc = Math.log(c[ia] / cref);
  const at = (x2) => {
    const x1 = x2 - qDiffuse(c, z, x2) / Ci;
    const theta = fixed ?? frumkin(lnc - za * f * x1 + dmu / RT, g);
    const qa = za * F * sites * theta, sigmaM = C * (E - zc - x1);
    return { x1, x2, theta, qa, sigmaM, res: sigmaM + qa + qDiffuse(c, z, x2) };
  };
  // (res: σ_M + q_a − Ci(x1 − x2) = σ_M + q_a + q_d)
  let lo = -2, hi = 2;
  const up = Math.sign(at(hi).res - at(lo).res);
  for (let k = 0; k < 200; k++) { const x = (lo + hi) / 2; if (at(x).res * up > 0) hi = x; else lo = x; }
  const r = at((lo + hi) / 2);
  const a = lnc - za * f * r.x1 + dmu / RT - Math.log(r.theta / (1 - r.theta)) - g * r.theta;
  return { ...r, a, cOHP: c[ia] * Math.exp(-za * f * r.x2) };
}

// The face at zero metal charge: E = V_F − φ_bulk there, by bisection on E (σ_M rises with E:
// σ_M = C(E − zc − x1), x1 following E only in part), and its planes
export function pzcOf(face) {
  let lo = -2, hi = 2;
  for (let k = 0; k < 200; k++) { const E = (lo + hi) / 2; if (tripleFace({ ...face, E }).sigmaM > 0) hi = E; else lo = E; }
  const E = (lo + hi) / 2;
  return { E, ...tripleFace({ ...face, E }) };
}

// The exchange's slowest mode at a held E (the bulk and the layers fast against it): Γ_s·θ relaxing at
// λ = −(∂r/∂θ)/Γ_s, r = k·(c_OHP/c_ref)·(1 − θ)·(1 − e^{−a}) at the planes re-solved for each θ, a
// central difference of a in θ (r = 0 at equilibrium, so only a moves), its step relative to the
// smaller of θ and 1 − θ (a step of 1e-6 at θ = 1.8e-4 was 1e-5 off: a ~ ln θ)
export function relaxRate(face, k) {
  const eq = tripleFace(face), h = 1e-5 * Math.min(eq.theta, 1 - eq.theta);
  const da = (tripleFace({ ...face, theta: eq.theta + h }).a - tripleFace({ ...face, theta: eq.theta - h }).a) / (2 * h);
  return { ...eq, lambda: (-k * (eq.cOHP / (face.cref ?? 1000)) * (1 - eq.theta) * da) / face.sites };
}

// Pt | NaCl in water | a bath (the salt held at its contact, a reference: φ_bulk its V, through Cl⁻;
// each ion's μ° from mu0, J/mol, else 0),
// the face capacitive (C 0.2, zeroCharge 0) with an inner plane (C 0.8) holding the adsorbate ads
// ({ species, mu0, sites, g, k }); the water strictly neutral with an analytic layer, or resolved.
// Its metal at V, the bath at 0: E = V. Mirrored, the bath on the left.
export const NACL = [['Na+', 1, 10], ['Cl-', -1, 10]];
export function bathCell(V, { ads, ions = NACL, mu0 = {}, analytic = true, L = 1e-5, grid, mirrored = false, permuted = false, reactions, extra = {} } = {}) {
  const list = permuted ? [...ions].reverse() : ions, side = mirrored ? 'left' : 'right';
  const species = [...list.map(([name, z]) => ({ name, z, cRef: 1000 })), { name: 'e-', z: -1 }];
  const { species: name, ...a } = ads;
  const face = { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, inner: { [side]: { C: 0.8, adsorbates: { [name]: a } } }, ...(analytic && { diffuse: { epsr: EPSR } }), ...(reactions && { reactions }), ...extra };
  const bath = (drive) => ({ ...drive, terminal: 'Cl-', phi: 'bulk',
    species: Object.fromEntries(list.map(([n, z, c]) => [n, { type: 'equilibrium', offset: ((mu0[n] ?? 0) / F + VT * Math.log(c / 1000)) / z }])) });
  const regions = [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: Object.fromEntries(list.map(([n, , c]) => [n, c])) }];
  return {
    T, species: permuted ? species.reverse() : species,
    materials: { water: { epsr: analytic ? 0 : EPSR, species: Object.fromEntries(list.map(([n]) => [n, { D: 2e-9, mu0: mu0[n] ?? 0 }])) }, Pt: metal() },
    regions: mirrored ? regions.reverse() : regions, interfaces: [face],
    contacts: mirrored ? { left: bath({ V: 0 }), right: held({ V }) } : { left: held({ V }), right: bath({ V: 0 }) },
    grid: grid ?? (analytic ? { hmin: 2e-8, hmax: 5e-7, ratio: 1.1 } : { hmin: 2e-11, hmax: 2e-7, ratio: 1.05 }),
  };
}
