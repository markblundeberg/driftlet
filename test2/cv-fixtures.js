// A cyclic voltammogram of Fe²⁺ at platinum (the Stage 3 draft's §5.2, examples/cv.mjs, as its
// adapter compiles it onto src2): 10 mM Fe²⁺ (a trace of Fe³⁺) in 1 M KCl, ε = 0 water 250 µm deep
// (the stagnant layer; the bath at its far end feeds every ion), the face Pt|water a Stern capacitor
// (C 0.2 F/m², zero charge at the couple's E°, a model choice: no Frumkin effect) with its diffuse
// layer below the grid and Butler–Volmer Fe³⁺ + e⁻ = Fe²⁺ (k0 10 mol/(m²·s): k° = 1 cm/s at c_ref
// 1 M, α 0.5); the right a bath read by an Ag/AgCl wire (each ion's offset against Cl⁻, and the
// electrode's 1.13788 V), the left terminal the platinum's electrons. Swept at nu V/s, 0.3 V either
// side of E° against the wire.
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';

export const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, c = 10;
export const D = { 'Fe3+': 6.04e-10, 'Fe2+': 7.19e-10 };
// E° against the wire: 0.769 V (Fe³⁺/Fe²⁺ against SHE from the table's μ°) less Ag/AgCl's at a(Cl⁻) = 1.02
export const E0 = 0.769 - (0.2222 - VT * Math.log(1.02)), Ehalf = E0 + VT * Math.log(Math.sqrt(D['Fe2+'] / D['Fe3+']));

export function cvCell({ grid = { hmin: 10e-9, hmax: 2e-6 }, L = 250e-6 } = {}) {
  return {
    T,
    species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'Fe3+', z: 3, cRef: 1000 }, { name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: {
      water: { epsr: 0, species: { 'K+': { D: 1.957e-9, mu0: -283270 }, 'Cl-': { D: 2.032e-9, mu0: -131228 }, 'Fe3+': { D: D['Fe3+'], mu0: -4700 }, 'Fe2+': { D: D['Fe2+'], mu0: -78900 } }, T, mu0T: T },
      Pt: { conductor: { species: 'e-', conductivity: 9523809.523809524 } },
    },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: L }],
    interfaces: {
      'Pt|water': {
        phi: { type: 'capacitive', C: 0.2 }, zeroCharge: { E: 0, vs: { equation: 'Fe3+ + e- = Fe2+', at: { 'Fe3+': 1000, 'Fe2+': 1000 } } },
        diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }],
      },
    },
    contacts: {
      left: { terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 } } },
      right: { V: 0, terminal: 'Cl-', phi: 'bulk', species: {
        'K+': { type: 'equilibrium', offset: -3.1575773865550802 }, 'Cl-': { type: 'equilibrium', offset: 1.1378828012913678 },
        'Fe3+': { type: 'equilibrium', offset: -0.35624677619006984 }, 'Fe2+': { type: 'equilibrium', offset: -0.6897205086500195 } } },
    },
    grid,
  };
}

// the triangle from E° − 0.3 V to E° + 0.3 V and back at nu V/s, on the state's clock from t0: the
// drive and its breakpoints (its turn and its end)
export function sweep(nu = 0.1, t0 = 0) {
  const from = E0 - 0.3, to = E0 + 0.3, period = (2 * (to - from)) / nu, half = period / 2;
  const E = (t) => { const s = t - t0; return s <= half ? from + nu * s : to - nu * (s - half); };
  return { from, to, period, drive: (t) => ({ V: { left: E(t) } }), breakpoints: [t0 + half, t0 + period], E };
}
