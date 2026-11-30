// The rest of 1.x's ports' fixtures (test2/port-links.test.js, port-surface.test.js, cable.test.js,
// wire.test.js): devices whose closed forms are stated beside them, at 25 °C unless said.
import { GAS_CONSTANT, FARADAY as F } from '../src2/constants.js';
import { compile } from '../src2/compile.js';
import { solve, newton } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { branch } from '../src2/branch.js';
import { HH_GATES } from './hh-fixtures.js';

export const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
// an ideal species' offset from its terminal's V for a concentration c (c_ref 1000 mol/m³, μ° 0)
export const off = (z, c) => (VT / z) * Math.log(c / 1000);
const salt = (c) => ({ 'Na+': { type: 'equilibrium', offset: off(1, c) }, 'Cl-': { type: 'equilibrium', offset: off(-1, c) } });
const NaCl = [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }];
export const D = { 'Na+': 1.33e-9, 'Cl-': 2.03e-9 };

// P1: a well held through a window. NaCl in strictly neutral water, 100 µm; the left contact holds
// the salt at cL (V 0), the right end is blocked, and a port holds both ions at cw over [a, L], at
// V. A binary electrolyte at steady state has c'' = 0 whatever its current, so on [0, a] c runs
// linearly from cL to cw, and beyond a nothing flows: the window and the closed end past it sit at
// the port's level (c = cw, φ = V). With ĉ' = (cw − cL)/a and Δφ̂ = V/V_T across [0, a] (the two
// held ends' φ, both ions held), Nernst–Planck for each ion, J± = −D±(c' ± c·φ̂'), gives
//     φ̂' = −K/(2c),  K = −2Δφ̂(cw − cL)/(a·ln(cw/cL)),  J± = D±(−c' ± K/2),
// and the port's current, positive into the device, −F(J₊ − J₋). Exact for the model at any V;
// the grid's error is second order (the profile is not exponential-fitted); its window, the nodes
// with x in [a, L] (exact where a node sits at a).
export function well({ L = 1e-4, a = 6e-5, cL = 100, cw = 30, V = 0.02, h = 2e-6, drive, reversed = false } = {}) {
  return {
    T, species: reversed ? [...NaCl].reverse() : NaCl,
    materials: { water: { epsr: 0, species: { 'Na+': { D: D['Na+'], mu0: 0 }, 'Cl-': { D: D['Cl-'], mu0: 0 } } } },
    regions: [{ name: 'w', material: 'water', length: L, c0: { 'Na+': cL, 'Cl-': cL }, grid: { hmin: h, hmax: h } }],
    contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: salt(cL) }, right: {} },
    ports: [{ name: 'well', region: 'w', from: a, ...(drive ?? { V }), species: salt(cw) }],
  };
}
export function wellClosed({ a = 6e-5, cL = 100, cw = 30, V = 0.02 } = {}) {
  const dphi = V / VT, cp = (cw - cL) / a, K = (-2 * dphi * (cw - cL)) / (a * Math.log(cw / cL));
  const Jp = D['Na+'] * (-cp + K / 2), Jm = D['Cl-'] * (-cp - K / 2);
  return {
    I: -F * (Jp - Jm),
    c: (x) => (x >= a ? cw : cL + cp * x),
    phi: (x) => (x >= a ? V : -(K / 2) * ((a * Math.log((cL + cp * x) / cL)) / (cw - cL)) * VT),
  };
}

// The same well between two regions joined by an equilibrium link (water | gel, ε 78.3 each, so the
// face is pinned), its window reaching the face from either side, or short of it.
export function twoRegions({ region = 'a', from = 3e-5, to, V = 0.02, cw = 30, h = 2e-6 } = {}) {
  const m = (Dp, Dm) => ({ epsr: 78.3, species: { 'Na+': { D: Dp, mu0: 0 }, 'Cl-': { D: Dm, mu0: 0 } } });
  const reg = (name, material) => ({ name, material, length: 5e-5, c0: { 'Na+': 100, 'Cl-': 100 }, grid: { hmin: h, hmax: h } });
  return {
    T, species: NaCl, materials: { water: m(D['Na+'], D['Cl-']), gel: m(0.5e-9, 0.7e-9) },
    regions: [reg('a', 'water'), reg('b', 'gel')], interfaces: [{ dipole: 0 }],
    contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: salt(100) }, right: {} },
    ports: [{ name: 'well', region, from, ...(to !== undefined && { to }), V, species: salt(cw) }],
  };
}

// P2: a conductance per volume along a resistive bar. One mobile carrier (e⁻, D) against a fixed
// positive charge F·N in strictly neutral matter, so neutrality pins c = N and the bar is an ohmic
// line, σ = F²DN/RT, storing nothing. The left contact holds e⁻ at its level (V 0); the right is
// blocked; a port passes e⁻ through G (S/m³) all along it from its outside level, V (offset its
// N's). For the line, r = 1/σ per length, y = G per length: v'' = r·G·(v − V_p), v(0) = 0,
// v'(L) = 0, so the current into the left end is V_p·γ·tanh(γL)/r and the port's impedance (its
// current returns through the left contact)
//     Z = √(r/G)·coth(γL),  γ = √(rG),
// real at every ω (nothing stores). Exact for the model; the grid's error (γh)²-like.
export const BAR = { N: 1, D: 1e-9, L: 1e-4 };
export function bar({ G = 1e6, h = 1e-6, drive = { V: 0 }, leftV = 0, rightV } = {}) {
  const { N, D: De, L } = BAR, o = -VT * Math.log(N / 1000);
  const hold = (V) => ({ terminal: 'e-', phi: 'bulk', V, species: { 'e-': { type: 'equilibrium', offset: o } } });
  return {
    T, species: [{ name: 'e-', z: -1, cRef: 1000 }],
    materials: { m: { epsr: 0, species: { 'e-': { D: De, mu0: 0 } } } },
    regions: [{ name: 'bar', material: 'm', length: L, fixedCharge: F * N, c0: { 'e-': N }, grid: { hmin: h, hmax: h } }],
    contacts: { left: hold(leftV), right: rightV === undefined ? {} : hold(rightV) },
    ports: [{ name: 'p', region: 'bar', terminal: 'e-', ...drive, species: { 'e-': { type: 'conductance', G, offset: o } } }],
  };
}
export function barZ(G) {
  const { N, D: De, L } = BAR, sigma = (F * F * De * N) / RT, r = 1 / sigma, g = Math.sqrt(r * G);
  return { Z: Math.sqrt(r / G) / Math.tanh(g * L), gamma: g, sigma };
}

// P2, neutral: X in a φ-free solvent (no current anywhere), exchanged with an outside at c_out
// through k (mol/(m³·s) per RT of affinity) all along a 10 µm film. Uniform, dc/dt = k·ln(c_out/c):
// linearised, τ = (∂c/∂η)/k = c_out/k; in full, with u = c/c_out, t = (c_out/k)·∫_u^{u0} du/ln u.
export function exchange({ c0 = 20, cOut = 10, k = 1, h = 1e-6 } = {}) {
  return {
    T, species: [{ name: 'X', z: 0, cRef: 1000 }],
    materials: { s: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
    regions: [{ name: 's', material: 's', length: 1e-5, c0: { X: c0 }, grid: { hmin: h, hmax: h } }],
    ports: [{ name: 'air', region: 's', species: { X: { type: 'exchange', k, mu: RT * Math.log(cOut / 1000) } } }],
  };
}

// P4: an electrode's surface. A 1 µm film of NaCl (strictly neutral) on an electrode spread through
// it (a = 1e5 m²/m³ unless said), the bath held at its left; surface and reactions as given.
export function film({ c = 100, a = 1e5, L = 1e-6, h = 1e-7, V = 0, drive, surface, reactions, species = [], c0 = {}, held = {} } = {}) {
  const extra = species.map(([name, z]) => ({ name, z, cRef: 1000 }));
  return {
    T, species: [...NaCl, ...extra, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'Na+': { D: D['Na+'], mu0: 0 }, 'Cl-': { D: D['Cl-'], mu0: 0 }, ...Object.fromEntries(species.map(([n, , Dx]) => [n, { D: Dx, mu0: 0 }])) } } },
    regions: [{ name: 'film', material: 'water', length: L, c0: { 'Na+': c, 'Cl-': c, ...c0 }, grid: { hmin: h, hmax: h } }],
    contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: { ...salt(c), ...held } }, right: {} },
    ports: [{ name: 'electrode', region: 'film', terminal: 'e-', area: a, ...(drive ?? { V }), surface, reactions }],
  };
}

// HER through an adsorbed intermediate (Volmer H⁺ + e⁻ = H_ads, Heyrovsky H_ads + H⁺ + e⁻ = H₂) in
// HCl, H₂ dissolved and held at the bath. 2.0's (1.x's) Langmuir kinetics: Volmer fills a site
// (m = 1), Heyrovsky frees one (m = 0), so per area
//     r₁ = k₁(a_H·θ₀·e^{α₁u₁} − θ·e^{−(1−α₁)u₁}),  u₁ = φ̂ − V̂ + (μ°_H⁺ − μ°_ads)/RT,
//     r₂ = k₂(a_H·θ·e^{α₂u₂} − a_H₂·θ₀·e^{−(1−α₂)u₂}),  u₂ = φ̂ − V̂ + (μ°_ads + μ°_H⁺ − μ°_H₂)/RT,
// and each node's steady state r₁ = r₂ is linear in θ (θ₀ = 1 − θ):
//     θ₀ = (k₁e^{−(1−α₁)u₁} + k₂a_H·e^{α₂u₂})/(k₁(a_H·e^{α₁u₁} + e^{−(1−α₁)u₁}) + k₂(a_H·e^{α₂u₂} + a_H₂·e^{−(1−α₂)u₂})),
// at its own node's a_H, a_H₂ and φ̂: exact, whatever the film's transport does.
export const HER = { k1: 1e-6, k2: 1e-7, a1: 0.5, a2: 0.5, c: 100, cH2: 1e-3 };
export function her({ V = 0, mu0 = -7e4, h = 1e-7, drive } = {}) {
  const { k1, k2, a1, a2, c, cH2 } = HER;
  return {
    T, species: [{ name: 'H+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'H2', z: 0, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'H+': { D: 9.3e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 }, H2: { D: 4.5e-9, mu0: 0 } } } },
    regions: [{ name: 'film', material: 'water', length: 1e-6, c0: { 'H+': c, 'Cl-': c, H2: cH2 }, grid: { hmin: h, hmax: h } }],
    contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: { 'H+': { type: 'equilibrium', offset: off(1, c) }, 'Cl-': { type: 'equilibrium', offset: off(-1, c) }, H2: { type: 'equilibrium', mu: RT * Math.log(cH2 / 1000) } } }, right: {} },
    ports: [{ name: 'electrode', region: 'film', terminal: 'e-', area: 1e5, ...(drive ?? { V }), surface: { Hads: { mu0, capacity: 2e-5, theta0: 1e-6 } },
      reactions: [{ equation: 'H+ + e- = Hads', k0: k1, alpha: a1 }, { equation: 'Hads + H+ + e- = H2', k0: k2, alpha: a2 }] }],
  };
}
// HER by Volmer–Tafel: Volmer H⁺ + e⁻ = H_ads (fills a site, m = 1) and Tafel's chemical step
// 2 H_ads = H₂ (frees two, Δ = −2, m = 0: Butler–Volmer with α = 0), so per area
//     r₁ = k₁(a_H·θ₀·e^{α₁u₁} − θ·e^{−(1−α₁)u₁}),  u₁ = φ̂ − V̂ − μ°_ads/RT,
//     r₃ = k₃(θ² − a_H₂·θ₀²·e^{−2μ°_ads/RT}),
// and each node's steady state r₁ = 2r₃ (its sites' balance; θ₀ = 1 − θ) has one root in θ, r₁ falling
// and r₃ rising with θ: exact per node, whatever the film's transport does.
export const TAFEL = { k1: 1e-6, k3: 1e-5, a1: 0.5, mu0: -1e4 };
export function volmerTafel({ V = 0, h = 1e-7, k3 = TAFEL.k3, drive } = {}) {
  const d = her({ V, mu0: TAFEL.mu0, h, drive });
  d.ports[0].reactions = [{ equation: 'H+ + e- = Hads', k0: TAFEL.k1, alpha: TAFEL.a1 }, { equation: '2 Hads = H2', k0: k3 }];
  return d;
}
export function tafelTheta(aH, aH2, phiHat, Vhat, k3 = TAFEL.k3) {
  const { k1, a1, mu0 } = TAFEL, u1 = phiHat - Vhat - mu0 / RT, E3 = Math.exp((-2 * mu0) / RT);
  const f = (th) => k1 * (aH * (1 - th) * Math.exp(a1 * u1) - th * Math.exp(-(1 - a1) * u1)) - 2 * k3 * (th * th - aH2 * (1 - th) * (1 - th) * E3);
  let lo = 0, hi = 1;
  for (let k = 0; k < 200; k++) { const mid = 0.5 * (lo + hi); if (f(mid) > 0) lo = mid; else hi = mid; }
  return 0.5 * (lo + hi);
}
// Under a statistics model, the prefactor reads H⁺ at its concentration c (as c/c_ref) and the
// affinity at its activity a, so each one-way rate is the ideal one's with a_H replaced: forward by
// c^{1−α}·a^α, backward times (c/a)^{1−α} (Volmer: F₁ = c^{1−α₁}a^{α₁}, B₁ = (c/a)^{1−α₁}; Heyrovsky
// likewise), and the steady state stays linear in θ:
//     θ₀ = (k₁B₁e^{−(1−α₁)u₁} + k₂F₂e^{α₂u₂})/(k₁(F₁e^{α₁u₁} + B₁e^{−(1−α₁)u₁}) + k₂(F₂e^{α₂u₂} + B₂a_H₂e^{−(1−α₂)u₂})).
// (c = a: the ideal form above.)
export function herBare(aH, aH2, phiHat, Vhat, mu0, cH = aH) {
  const { k1, k2, a1, a2 } = HER, u1 = phiHat - Vhat - mu0 / RT, u2 = phiHat - Vhat + mu0 / RT;
  const e1 = Math.exp(a1 * u1), e1b = Math.exp(-(1 - a1) * u1), e2 = Math.exp(a2 * u2), e2b = Math.exp(-(1 - a2) * u2);
  const F1 = cH ** (1 - a1) * aH ** a1, B1 = (cH / aH) ** (1 - a1), F2 = cH ** (1 - a2) * aH ** a2, B2 = (cH / aH) ** (1 - a2);
  const den = k1 * (F1 * e1 + B1 * e1b) + k2 * (F2 * e2 + B2 * aH2 * e2b);
  const bare = (k1 * B1 * e1b + k2 * F2 * e2) / den, theta = (k1 * F1 * e1 + k2 * B2 * aH2 * e2b) / den;
  // and the electrons the two take per area, mol/(m²·s)
  return { bare, theta, rate: k1 * (F1 * bare * e1 - B1 * theta * e1b) + k2 * (F2 * theta * e2 - B2 * aH2 * bare * e2b) };
}

// A thin film's adsorbed couple, O + e⁻ = R + Cl⁻ (O and R on the electrode's sites, neutral; the
// electrons balanced through the chloride), in 1 M NaCl so its chloride barely moves (Γ·a = 1e-2
// mol/m³ against 1000). All but `bare` of the sites hold O or R, so θ_O + θ_R = 1 − bare throughout
// (the reaction neither fills nor frees one: m = 0, K = 1). With μ° 0 for both, a_Cl = 1 and φ = 0 in
// the film, its formal potential is 0 V and, per area, the forward (reduction) rate
// k₀·θ_O·e^{−αE/V_T}, the backward k₀·θ_R·e^{(1−α)E/V_T}: a first-order surface couple of
// k_s = k₀/Γ (1/s). A linear sweep E = E₀ − v·t from rest (Laviron 1979, from his equations as
// derived here, not from his paper):
// - reversible (k_s ≫ v/V_T): Nernstian, θ_O/(1 − bare) = 1/(1 + e^{−E/V_T}), and the current per area
//   i = −(F²vΓ_t/RT)·θ(1 − θ) (θ the fraction of the couple's sites held by O), its peak
//   −F²vΓ_t/(4RT) at E = 0 (Γ_t = Γ(1 − bare));
// - irreversible (k_s ≪ αv/V_T at the peak, the back reaction e^{−E_p/V_T}·… negligible): dθ/dt =
//   −k_f(E)·θ, k_f = k_s·e^{−αE/V_T}, so θ(E) = θ(E₀)·exp(−(V_T/(αv))·(k_f(E) − k_f(E₀))) and
//   i = −FΓ_t·k_f·θ, its peak −FΓ_t·αv/(e·V_T) at E_p = −(V_T/α)·ln(αv/(V_T·k_s)).
// Both hold while the film's ohmic drop and its chloride's change are negligible (here ~1e-7 V and
// 1e-5 of c).
export const LAV = { c: 1000, Gam: 1e-6, a: 1e4, L: 1e-6, bare: 1e-9 };
export function laviron({ k0, alpha = 0.5, V = 0.3, bare = LAV.bare, mirrored = false, reversed = false } = {}) {
  const { c, Gam, a, L } = LAV;
  const def = film({ c, a, L, h: 2.5e-7, V, surface: { O: { mu0: 0, capacity: Gam, theta0: (1 - bare) * 0.5 }, R: { mu0: 0, capacity: Gam, theta0: (1 - bare) * 0.5 } },
    reactions: [{ equation: 'O + e- = R + Cl-', k0, alpha }] });
  if (reversed) def.species = [...def.species].reverse();
  if (mirrored) def.contacts = { left: {}, right: def.contacts.left };
  return def;
}

// P6: a squid giant axon's cable (radius 238 µm, so 2/a = 8403 m² of membrane per m³ of axoplasm),
// 4 cm of strictly neutral axoplasm (Na⁺ 50, K⁺ 400, Cl⁻ 40, A⁻ 410 fixed) at Hodgkin and Huxley's
// 6.3 °C, its membrane a port all along it: C 0.01 F/m², HH's gates, Na⁺ (m³h), K⁺ (n⁴) and the leak
// (Cl⁻) as conductances, against a bath (the outside) whose composition puts every ion's Nernst
// potential at V_r = −65 mV. The inside is held at its composition and V_r at x = 0 (a 'bulk'
// contact: the injecting electrode), the far end sealed. So rest is an equilibrium, every link's
// driving force zero, the gates at x∞(V_r), and a small signal sees the membrane's admittance per area
//     y_m(ω) = Σ g_i·x∞^p + jωC   (the gates' own kinetics move nothing: their current is ∝ V − E_i = 0),
// and the axoplasm's conductivity κ = (F²/RT)·Σ z²Dc. Cable theory then gives the input impedance
// per cross-section of a sealed cable,
//     Z(ω) = coth(L/λ)·λ/κ,  λ(ω) = √(κ/(a_m·y_m)),  λ(0) = √(r_m/r_i),
// with r_m = 1/(a_m·g_m), r_i = 1/κ per unit length and area. Concentrations are frozen in it: the
// ions' own response, membrane fluxes unlike the axial transference piling up, is ~4e-5/ω of Z
// (ω in rad/s), and diffusion over λ is slower still (D/λ² ~ 3e-5 s⁻¹), so the closed form holds
// for ω ≳ 1 rad/s at 1e-4; cable theory itself while λ(ω) ≫ the radius (ω ≲ 1e4 rad/s).
const mV = 1e-3;
export const AXON = { T: 279.45, Vr: -65 * mV, radius: 238e-6, Cm: 0.01, g: { 'Na+': 1200, 'K+': 360, 'Cl-': 3 }, inside: { 'Na+': 50, 'K+': 400, 'Cl-': 40 }, D: { 'Na+': 1.334e-9, 'K+': 1.957e-9, 'Cl-': 2.032e-9 } };
const zAx = { 'Na+': 1, 'K+': 1, 'Cl-': -1 };
export function cable({ L = 0.04, h = 2e-4, drive, reversed = false, mirrored = false, port = {} } = {}) {
  const { T: Ta, Vr, radius, Cm, g, inside, D: Dx } = AXON, VTa = (GAS_CONSTANT * Ta) / F, area = 2 / radius;
  const outside = Object.fromEntries(Object.entries(inside).map(([s, c]) => [s, c * Math.exp((zAx[s] * Vr) / VTa)]));
  const names = ['Na+', 'K+', 'Cl-', 'A-'], sp = names.map((n) => ({ name: n, z: n === 'A-' ? -1 : zAx[n], cRef: 1000 }));
  const hold = { terminal: 'Cl-', phi: 'bulk', ...(drive ?? { V: Vr }), species: Object.fromEntries(['Na+', 'K+', 'Cl-'].map((s) => [s, { type: 'equilibrium', offset: (VTa / zAx[s]) * Math.log(inside[s] / 1000) }])) };
  return {
    T: Ta, species: reversed ? sp.reverse() : sp,
    materials: { axoplasm: { epsr: 0, species: { ...Object.fromEntries(['Na+', 'K+', 'Cl-'].map((s) => [s, { D: Dx[s], mu0: 0 }])), 'A-': { D: 0, mu0: 0 } } } },
    regions: [{ name: 'axon', material: 'axoplasm', length: L, c0: { ...inside, 'A-': 410 }, grid: { hmin: h, hmax: h } }],
    contacts: mirrored ? { left: {}, right: hold } : { left: hold, right: {} },
    ports: [{ name: 'membrane', region: 'axon', V: 0, area, capacitance: { C: Cm, zeroCharge: 0 }, bath: { c: outside }, gates: HH_GATES,
      species: { 'Na+': { type: 'conductance', G: g['Na+'] * area, gates: { m: 3, h: 1 } }, 'K+': { type: 'conductance', G: g['K+'] * area, gates: { n: 4 } }, 'Cl-': { type: 'conductance', G: g['Cl-'] * area } }, ...port }],
  };
}
// NeuroML's rate forms, from their definitions (not the library's): exp r·e^y, sigmoid r/(1 + e^{−y}),
// expLinear r·y/(1 − e^{−y}), y = (V − midpoint)/scale
const rate = (r, V) => { const y = (V - r.midpoint) / r.scale; return r.type === 'exp' ? r.rate * Math.exp(y) : r.type === 'sigmoid' ? r.rate / (1 + Math.exp(-y)) : r.rate * (Math.abs(y) < 1e-12 ? 1 : y / -Math.expm1(-y)); };
export const xInf = (gate, V) => rate(HH_GATES[gate].alpha, V) / (rate(HH_GATES[gate].alpha, V) + rate(HH_GATES[gate].beta, V));
export function cableZ(omega, L = 0.04) {
  const { T: Ta, Vr, radius, Cm, g, inside, D: Dx } = AXON, area = 2 / radius, RTa = GAS_CONSTANT * Ta;
  const gm = g['Na+'] * xInf('m', Vr) ** 3 * xInf('h', Vr) + g['K+'] * xInf('n', Vr) ** 4 + g['Cl-'];
  const kappa = ((F * F) / RTa) * Object.keys(inside).reduce((q, s) => q + Dx[s] * inside[s], 0);
  // γ = 1/λ = √(a_m(g_m + jωC)/κ)
  const gam = csqrt([(area * gm) / kappa, (area * omega * Cm) / kappa]);
  return { Z: cdiv(cothC([gam[0] * L, gam[1] * L]), [kappa * gam[0], kappa * gam[1]]), lambda0: Math.sqrt(kappa / (area * gm)), gm, kappa };
}

// P7: a floating electrode tied through a wire. Fe³⁺/Fe²⁺ in NaCl (strictly neutral water, 10 µm, its
// left end held at the bath's composition, V 0) against a Pt layer (a conductor, one cell) through a
// capacitive face with Butler–Volmer and an analytic diffuse layer; the Pt's far end connects nothing,
// and a port wires it: e⁻ through G (S/m², per area) to the port's level. At I = 0 the wire passes
// nothing and reads the metal's level, which at rest is the couple's: E_rest = V_T·(η_Fe³⁺ − η_Fe²⁺)
// at the bath, = 3·off(Fe³⁺) − 2·off(Fe²⁺) (μ° 0), on any grid.
export const WIRE = { c3: 10, c2: 4, salt: 100 };
export function wire({ drive = { V: 0 }, G = 10, k0 = 1e-5, metalContact, reversed = false } = {}) {
  const { c3, c2, salt: s } = WIRE;
  const sp = [{ name: 'Fe3+', z: 3, cRef: 1000 }, { name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }];
  return {
    T, species: reversed ? sp.reverse() : sp,
    materials: { water: { epsr: 0, species: { 'Fe3+': { D: 6e-10, mu0: 0 }, 'Fe2+': { D: 7e-10, mu0: 0 }, 'Na+': { D: 1.3e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } }, Pt: { conductor: { species: 'e-', conductivity: 1e6 } } },
    regions: [{ name: 'water', material: 'water', length: 1e-5, c0: { 'Fe3+': c3, 'Fe2+': c2, 'Na+': s, 'Cl-': s + 3 * c3 + 2 * c2 }, grid: { hmin: 5e-8, hmax: 5e-7, ratio: 1.2 } }, { name: 'Pt', material: 'Pt', length: 1e-6 }],
    interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, diffuse: { epsr: 78 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0, alpha: 0.5 }] }],
    contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: { 'Fe3+': { type: 'equilibrium', offset: off(3, c3) }, 'Fe2+': { type: 'equilibrium', offset: off(2, c2) }, 'Na+': { type: 'equilibrium', offset: off(1, s) }, 'Cl-': { type: 'equilibrium', offset: off(-1, s + 3 * c3 + 2 * c2) } } }, right: metalContact ?? {} },
    ports: [{ name: 'wire', region: 'Pt', terminal: 'e-', ...drive, species: { 'e-': { type: 'conductance', G } } }],
  };
}
export const E_REST = 3 * off(3, WIRE.c3) - 2 * off(2, WIRE.c2);

// A metal bar alone (σ, length ℓ: one cell), its left end held at V 0 through its carrier, a wire on
// it at V_p through G (per area): G/ℓ per volume lumped on the cell's two half boxes, G/2 each. Node 0
// is held; node 1 floats between the metal's σ/ℓ and the wire's G/2: v₁ = V_p·(G/2)/(σ/ℓ + G/2), and
// the wire passes G/2·(V_p − 0) + G/2·(V_p − v₁) into the device (A/m²): its IR drop.
export function metalBar({ sigma = 1e3, len = 1e-3, G = 1e5, V = 0.01 } = {}) {
  return {
    T, species: [{ name: 'e-', z: -1 }], materials: { Cu: { conductor: { species: 'e-', conductivity: sigma } } },
    regions: [{ name: 'Cu', material: 'Cu', length: len }],
    contacts: { left: { terminal: 'e-', phi: 'bulk', species: { 'e-': 'equilibrium' }, V: 0 }, right: {} },
    ports: [{ name: 'wire', region: 'Cu', terminal: 'e-', V, species: { 'e-': { type: 'conductance', G } } }],
  };
}

// --- complex arithmetic on [re, im]
export const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
export const cdiv = (a, b) => { const d = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; };
export const csqrt = (p) => { const r = Math.sqrt(Math.hypot(p[0], p[1])), t = Math.atan2(p[1], p[0]) / 2; return [r * Math.cos(t), r * Math.sin(t)]; };
export function cothC([a, b]) {
  if (a > 300) return [1, 0];
  const e = Math.exp(2 * a), s = Math.sin(b), w = [Math.expm1(2 * a) * Math.cos(2 * b) - 2 * s * s, e * Math.sin(2 * b)];
  const d = w[0] * w[0] + w[1] * w[1];
  return [1 + (2 * w[0]) / d, (-2 * w[1]) / d];
}
export const rel = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]) / Math.hypot(b[0], b[1]);

// Every driver once, the way a user would, on a port device: solve, newton, impedance, stability,
// advance across a jump of the port's voltage, branch; then held at the current it passes (solve,
// impedance, stability, advance across a current step, branch, a cold advance) and behind a series
// resistance. Returns each driver's outcome: 'ok …' or its refusal's reason.
export function drivers(def, { port, dV = 0.005, jumpT = 1e-3, omegas = [1, 1e3], options = {} } = {}) {
  const out = {}, m = compile(def, options), s = solve(m, null);
  out.solve = s.ok ? 'ok' : s.reason;
  if (!s.ok) return out;
  const t = solution(m, s.state).terminals[port];
  out.V = t.V; out.I = t.current;
  const nw = newton(m, s.state); out.newton = nw.ok ? 'ok' : nw.reason;
  const z = impedance(m, s.state, { terminals: [port], omegas }); out.impedance = z.ok ? 'ok' : z.reason ?? 'refused';
  const st = stability(m, s.state, { modes: 1 }); out.stability = st.ok ? `ok ${st.verdict}` : st.reason;
  const a = advance(m, s.state, { V: { [port]: t.V + dV } }, { t1: jumpT }); out.advance = a.ok ? 'ok' : a.reason;
  const b = branch(m, s.state, { terminal: port, to: t.V + 4 * dV }); out.branch = b.ok ? 'ok' : b.reason;
  const held = structuredClone(def), p = held.ports.find((q) => q.name === port);
  delete p.V; delete p.R; p.I = t.current;
  const mh = compile(held, options), sh = solve(mh, null);
  out.heldSolve = sh.ok ? 'ok' : sh.reason;
  if (sh.ok) {
    out.heldV = solution(mh, sh.state).terminals[port].V;
    const zh = impedance(mh, sh.state, { terminals: [port], omegas }); out.heldImpedance = zh.ok ? 'ok' : zh.reason ?? 'refused';
    const sth = stability(mh, sh.state, { modes: 1 }); out.heldStability = sth.ok ? `ok ${sth.verdict}` : sth.reason;
    // (a tenth of its current: a step 45 times it, onto Butler–Volmer with no capacitance beside it,
    // is a jump no one solve projects)
    const dI = Math.abs(t.current) > 1e-12 ? 0.1 * Math.abs(t.current) : 1e-6;
    const ah = advance(mh, sh.state, { I: { [port]: t.current + dI } }, { t1: jumpT }); out.heldAdvance = ah.ok ? 'ok' : ah.reason;
    const bh = branch(mh, sh.state, { terminal: port, to: t.current + 2 * dI }); out.heldBranch = bh.ok ? 'ok' : bh.reason;
    const ch = advance(mh, null, {}, { t1: jumpT }); out.heldCold = ch.ok ? 'ok' : ch.reason;
  }
  const behind = structuredClone(def), pr = behind.ports.find((q) => q.name === port);
  pr.R = 0.01; pr.V = t.V + t.current * 0.01;
  const mr = compile(behind, options), sr = solve(mr, null);
  out.behindR = sr.ok ? 'ok' : sr.reason;
  if (sr.ok) out.behindV = solution(mr, sr.state).terminals[port].V;
  return out;
}
