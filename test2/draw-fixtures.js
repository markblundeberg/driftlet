// Independent routes for the draw across an analytic diffuse layer (test2/electrode-draw.test.js,
// electrode-diffuse.test.js): the layer's resistance by quadrature in ψ of the Poisson–Boltzmann
// first integral, and the Stern, Grahame and drawn Butler–Volmer closed form at one face, none of
// it src2's code. And Frumkin's dip: ferricyanide reduced at a negatively charged electrode.
import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src2/constants.js';
import { metal, held } from './electrode-fixtures.js';

export const T = 298.15, RT = Rg * T, f = F / RT, EPSR = 78.3, eps = EPSR * EPS0;

// a species' concentration at node k of model m's solution
export function conc(m, sol, name, k) {
  const i = m.spec.speciesIndex.get(name), mat = m.spec.materials[m.spec.regions[m.spec.grid.nodeRegion[k]].material];
  return mat.cRef[i] * Math.exp((sol.mu[name][k] - m.spec.species[i].z * F * sol.phi[k] - mat.mu0[i]) / RT);
}

// the layer's resistance to a trace species of charge zi, K = ∫ (e^{zi fψ} − 1) dx, from the
// multi-ion first integral (dψ/dx)² = (2RT/ε)·Σ c_j(e^{−z_j fψ} − 1): ∫₀^{φ2} (e^{zi fψ} − 1)/|dψ/dx| dψ,
// by Simpson in ψ, signed as x runs away from the plane while ψ runs from φ2 to 0 (dψ/dx has −φ2's
// sign): sign(φ2)·∫₀^{φ2} (e^{zi fψ} − 1)/|dψ/dx| dψ, its integrand finite at ψ = 0
export function layerK(c, z, zi, phi2, n = 4000) {
  const g = (p) => (p === 0 ? (zi * Math.sign(phi2)) / Math.sqrt((RT / eps) * c.reduce((t, cj, j) => t + cj * z[j] * z[j], 0))
    : Math.expm1(zi * f * p) / Math.sqrt((2 * RT / eps) * c.reduce((t, cj, j) => t + cj * Math.expm1(-z[j] * f * p), 0)));
  const h = phi2 / n;
  let sum = g(0) + g(phi2);
  for (let k = 1; k < n; k++) sum += (k % 2 ? 4 : 2) * g(k * h);
  return Math.sign(phi2) * ((sum * h) / 3);
}

// One face's closed form, from its edge node's bulk c (mol/m³, the ions z) and E = V_F − φ_edge: φ2
// from C·(E − zeroCharge − φ2) = −q(φ2), q = −sign(φ2)·√(2εRT Σ c(e^{−z fφ2} − 1)); then one reaction
// ox + e⁻ = red (ions iox, ired; α, k0, D each), the plane's c·e^{−z fφ2}, a = ln(c_ox/c_red) − f·E
// (μ° equal), r̄_f, r̄_b = k0·(c_ox,s/c_ref)^{1−α}(c_red,s/c_ref)^α·e^{αa}, ·e^{−(1−α)a}, and drawn
// r = (r̄_f − r̄_b)/(1 + r̄_f κ_ox + r̄_b κ_red), κ = max(K, 0)/(D c). Returns r, its undrawn r̄_f − r̄_b,
// φ2 and each K. (phi2 given: the plane's drop from elsewhere, a triple layer's: inner-fixtures.js.)
export function faceRate({ c, z, E, C, zc, iox, ired, k0, alpha, D, phi2 }) {
  const q = (p) => -Math.sign(p) * Math.sqrt(Math.max(0, 2 * eps * RT * c.reduce((t, ci, i) => t + ci * Math.expm1(-z[i] * f * p), 0)));
  let lo = -3, hi = 3;
  for (let k = 0; k < 300 && phi2 === undefined; k++) { const p = (lo + hi) / 2; if (C * (E - zc - p) + q(p) > 0) lo = p; else hi = p; }
  const p2 = phi2 ?? (lo + hi) / 2, a = Math.log(c[iox] / c[ired]) - f * E;
  const ox = c[iox] * Math.exp(-z[iox] * f * p2), red = c[ired] * Math.exp(-z[ired] * f * p2);
  const pre = k0 * (ox / 1000) ** (1 - alpha) * (red / 1000) ** alpha, rf = pre * Math.exp(alpha * a), rb = pre * Math.exp(-(1 - alpha) * a);
  const Kox = layerK(c, z, z[iox], p2), Kred = layerK(c, z, z[ired], p2);
  const kox = Math.max(Kox, 0) / (D[0] * c[iox]), kred = Math.max(Kred, 0) / (D[1] * c[ired]);
  return { r: (rf - rb) / (1 + rf * kox + rb * kred), undrawn: rf - rb, phi2: p2, Kox, Kred };
}

// Frumkin's dip: ferri + e⁻ = ferro (z −3, −4, 1 mol/m³ each) in 0.1 M KCl, Pt | water | Pt, 10 µm, the
// working face on the left (zeroCharge 0, so it charges negative as it's driven), the counter's k0
// 1e4 times; the water strictly neutral with an analytic layer, or resolved (ε = 78.3)
export const DIP = { k0: 1e-3, alpha: 0.5, C: 0.2, zc: 0, D: [7e-10, 7e-10], names: ['ferri', 'ferro', 'K+', 'Cl-'], z: [-3, -4, 1, -1] };
export function dipCell(V, { analytic = true, salt = 100, L = 1e-5, grid, mirrored = false, permuted = false } = {}) {
  const species = [{ name: 'ferri', z: -3, cRef: 1000 }, { name: 'ferro', z: -4, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }];
  const sp = (D) => ({ D, mu0: 0 });
  const face = (k) => ({ phi: { type: 'capacitive', C: DIP.C }, zeroCharge: DIP.zc, reactions: [{ equation: 'ferri + e- = ferro', k0: k, alpha: DIP.alpha }], ...(analytic && { diffuse: { epsr: EPSR } }) });
  const faces = [face(DIP.k0), face(DIP.k0 * 1e4)];
  return {
    T, species: permuted ? [...species].reverse() : species,
    materials: { water: { epsr: analytic ? 0 : EPSR, species: { ferri: sp(7e-10), ferro: sp(7e-10), 'K+': sp(2e-9), 'Cl-': sp(2e-9) } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: { ferri: 1, ferro: 1, 'K+': salt + 7, 'Cl-': salt } }, { material: 'Pt', length: 1e-6 }],
    interfaces: mirrored ? faces.reverse() : faces, contacts: mirrored ? { left: held(), right: held({ V }) } : { left: held({ V }), right: held() },
    grid: grid ?? (analytic ? { hmin: 2e-8, hmax: 2e-7, ratio: 1.1 } : { hmin: 1e-11, hmax: 1e-7, ratio: 1.025 }),
  };
}
