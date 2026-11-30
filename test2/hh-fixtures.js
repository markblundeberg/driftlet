// The space-clamped axon of 1.x's test/branch.test.js (hhDevice), with resolved water: bath | water
// | capacitive membrane (C = 0.01 F/m²) | water | bath, the outside on the left, at Hodgkin and
// Huxley's 6.3 °C. As a plain 1.x definition (both 2.0 and 1.26 take it): each bath a contact
// holding every species at V + (RT/zF)·ln(c/c_ref) (μ° = 0), so its terminal voltage is its φ
// (1.x's bath with no reference), φ 'bulk'; water ε = 78.3 on both sides, so each side's diffuse
// layer is real and resolved by the grid, in series with the membrane.
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';

export const T = 279.45, RT = GAS_CONSTANT * T, VT = RT / F;
export const inside = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 };
export const outside = (() => {
  const o = { 'Na+': 50 * Math.exp(0.05 / VT), 'K+': 400 * Math.exp(-0.077 / VT), 'Cl-': 40 * Math.exp(0.054387 / VT) };
  o['A-'] = o['Na+'] + o['K+'] - o['Cl-'];
  return o;
})();
export const z = { 'Na+': 1, 'K+': 1, 'Cl-': -1, 'A-': -1 };
const D = { 'Na+': 1.334e-9, 'K+': 1.957e-9, 'Cl-': 2.032e-9, 'A-': 0.5e-9 };
// Nernst levels, V = φ_in − φ_out: E_Na 50, E_K −77, E_Cl −54.387 mV (Hodgkin and Huxley's)
export const E = Object.fromEntries(['Na+', 'K+', 'Cl-'].map((s) => [s, (VT / z[s]) * Math.log(outside[s] / inside[s])]));

// HH's gates at their 6.3 °C (1.x's channels.js, Q10 factor 1 at T), rates in 1/s, voltages in V
const mV = 1e-3;
export const HH_GATES = {
  m: { alpha: { type: 'expLinear', rate: 1000, midpoint: -40 * mV, scale: 10 * mV }, beta: { type: 'exp', rate: 4000, midpoint: -65 * mV, scale: -18 * mV } },
  h: { alpha: { type: 'exp', rate: 70, midpoint: -65 * mV, scale: -20 * mV }, beta: { type: 'sigmoid', rate: 1000, midpoint: -35 * mV, scale: 10 * mV } },
  n: { alpha: { type: 'expLinear', rate: 100, midpoint: -55 * mV, scale: 10 * mV }, beta: { type: 'exp', rate: 125, midpoint: -65 * mV, scale: -80 * mV } },
};
export const G = { 'Na+': 1200, 'K+': 360, 'Cl-': 3 }; // S/m²: 120, 36, 0.3 mS/cm²

export function bath(c, drive, species) {
  return {
    ...drive, terminal: 'Cl-', phi: 'bulk',
    species: Object.fromEntries(species.map((s) => [s, { type: 'equilibrium', offset: (VT / z[s]) * Math.log(c[s] / 1000) }])),
  };
}

// links: the membrane's species links (default HH's, linear and gated); right: the inside bath's
// drive (default a held current I, A/m², into the device); grid: { hmin, hmax, ratio }; epsr the
// water's (78.3; raised, its diffuse layers' capacitance grows as √ε); analytic: the water strictly
// neutral (ε = 0), each side's diffuse layer the face's isotherm of that ε instead.
export function axon({ I = 0, right, L = 1e-6, grid = { hmin: 20e-9, hmax: 0.2e-6 }, links, gates = HH_GATES, mirrored = false, reversedSpecies = false, C = 0.01, epsr = 78.3, analytic = false } = {}) {
  const names = ['Na+', 'K+', 'Cl-', 'A-'];
  const species = (reversedSpecies ? [...names].reverse() : names).map((name) => ({ name, z: z[name], cRef: 1000 }));
  const water = { epsr: analytic ? 0 : epsr, species: Object.fromEntries(names.map((s) => [s, { D: D[s], mu0: 0 }])) };
  const face = {
    phi: { type: 'capacitive', C },
    ...(analytic && { diffuse: { epsr } }),
    ...(gates && { gates }),
    species: links ?? {
      'Na+': { type: 'conductance', G: G['Na+'], gates: { m: 3, h: 1 } },
      'K+': { type: 'conductance', G: G['K+'], gates: { n: 4 } },
      'Cl-': { type: 'conductance', G: G['Cl-'] },
      'A-': 'blocked',
    },
  };
  const out = { name: 'out', material: 'water', length: L, c0: outside, grid }, inn = { name: 'in', material: 'water', length: L, c0: inside, grid };
  const outBath = bath(outside, { V: 0 }, names), inBath = bath(inside, right ?? { I }, names);
  if (!mirrored) return { T, species, materials: { water }, regions: [out, inn], interfaces: [face], contacts: { left: outBath, right: inBath } };
  // mirrored: the inside on the left; the face's links and gates read left to right, so its
  // voltage is φ_out − φ_in: the gates' midpoints and scales flip sign
  const flip = (r) => ({ ...r, midpoint: -r.midpoint, scale: -r.scale });
  const flipped = gates && Object.fromEntries(Object.entries(gates).map(([k, g]) => [k, { alpha: flip(g.alpha), beta: flip(g.beta) }]));
  return { T, species, materials: { water }, regions: [inn, out], interfaces: [{ ...face, ...(gates && { gates: flipped }) }], contacts: { left: inBath, right: outBath } };
}
