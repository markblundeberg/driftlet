// Ports' fixtures (test2/ports.test.js): a porous electrode's pore, strictly neutral (ε = 0), a
// 1:1 salt of equal D, blocked at its back (left: the current collector's side) and open to a bath
// at its mouth (right), a port spread through it holding the double layer (and reactions), at 25 °C.
import { GAS_CONSTANT, FARADAY as F } from '../src2/constants.js';

export const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;

export function pore({ L = 1e-5, c = 100, D = 1e-9, area = 1e6, C = 0.2, zeroCharge = 0, V = 0, grid = { hmin: 1e-8, hmax: 1e-8 }, from, to, reactions, extra = [], terminal } = {}) {
  const ions = [['Na+', 1], ['Cl-', -1], ...extra.map(([n, z]) => [n, z])];
  const c0 = Object.fromEntries([['Na+', c], ['Cl-', c], ...extra.map(([n, , cc]) => [n, cc])]);
  if (extra.length) c0['Cl-'] = c + extra.reduce((q, [, z, cc]) => q + z * cc, 0);
  return {
    T,
    species: [...ions.map(([name, z]) => ({ name, z, cRef: 1000 })), ...(terminal ? [{ name: terminal, z: -1 }] : [])],
    materials: { water: { epsr: 0, species: Object.fromEntries(ions.map(([name]) => [name, { D, mu0: 0 }])) } },
    regions: [{ name: 'pore', material: 'water', length: L, c0, grid }],
    contacts: {
      left: {},
      right: { terminal: 'Cl-', phi: 'bulk', species: Object.fromEntries(ions.map(([name, z]) => [name, { type: 'equilibrium', offset: (VT / z) * Math.log(c0[name] / 1000) }])) },
    },
    ports: [{ name: 'electrode', region: 'pore', area, V, ...(from !== undefined && { from }), ...(to !== undefined && { to }), ...(C && { capacitance: { C, zeroCharge } }), ...(reactions && { reactions, terminal }) }],
  };
}

// The blocking pore's impedance in this model (a Donnan pore at ε = 0; a z:z salt of equal D at
// zero charge, where alone it is exact): the salt's sum stays 0 and the charge density, −aσ, diffuses
// too, so the line's conductance is κ + D·aC; and a Donnan step at the mouth, ψ(0) = −δV/(1 + β),
// β = D·aC/κ, cancels (1 + β) from the prefactor:
//     Z = coth(γL)/(κγ),  γ² = jω·aC/(κ + D·aC),  κ = 2F²Dc/RT
// (de Levie's √(R/(jωC))·coth(L√(jωRC)), R = 1/κ, is its limit D·aC ≪ κ; the conductance's alone
// would give coth(γL)/((κ + D·aC)γ), 2.7e-4 off here). Complex: [re, im].
export function deLevie(omega, { L = 1e-5, c = 100, D = 1e-9, area = 1e6, C = 0.2, exact = true } = {}) {
  const kappa = (2 * F * F * D * c) / RT, aC = area * C, keff = exact ? kappa + D * aC : kappa;
  // γ = √(jω aC/keff) = √(ω aC/(2 keff))·(1 + j)
  const m = Math.sqrt((omega * aC) / (2 * keff));
  const coth = cothC([m * L, m * L]);
  // 1/(κγ) = (1 − j)/(2 κ m)
  const inv = [1 / (2 * kappa * m), -1 / (2 * kappa * m)];
  return [inv[0] * coth[0] - inv[1] * coth[1], inv[0] * coth[1] + inv[1] * coth[0]];
}

// coth z = 1 + 2/(e^{2z} − 1), [re, im], with expm1 (no cancellation at small |z|)
export function cothC([a, b]) {
  const e = Math.exp(2 * a), w = [Math.expm1(2 * a) * Math.cos(2 * b) - 2 * Math.sin(b) ** 2, e * Math.sin(2 * b)];
  const d = w[0] ** 2 + w[1] ** 2;
  return [1 + (2 * w[0]) / d, (-2 * w[1]) / d];
}

// The cells 1.26 answers too (fixtures/ports-126.mjs): a window short of the bath's end box (1.26
// leaves that box to the contact), the double layer alone and with a Fe³⁺/Fe²⁺ reaction, at
// 0 and 30 mV (the couple's rest 23.5 mV: both off it).
// (the couple unequal, so the transfer coefficient's split shows in the prefactor; its rest
// potential then V_T·ln(10/4) = 23.5 mV)
const FE = { extra: [['Fe3+', 3, 10], ['Fe2+', 2, 4]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] };
export const CASES126 = [0, 0.03].flatMap((V) => [
  { label: `double layer, ${V} V`, cell: { from: 1.3e-6, to: 8.7e-6, grid: { hmin: 5e-8, hmax: 5e-8 }, V }, freqs: [1, 1e2, 1e4, 1e6] },
  { label: `double layer and Fe³⁺/Fe²⁺, ${V} V`, cell: { from: 1.3e-6, to: 8.7e-6, grid: { hmin: 5e-8, hmax: 5e-8 }, V, ...FE }, freqs: [1, 1e2, 1e4, 1e6] },
]);
