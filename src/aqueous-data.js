import { FARADAY } from './constants.js';

export const T25 = 298.15, T_MIN = 273.15, T_MAX = 323.15;

// Standard enthalpies of formation at 25 °C (kJ/mol), Wagman et al. with corrected nitrate.
const ionEnthalpy = {
  'H+': 0, 'Li+': -278.49, 'Na+': -240.12, 'K+': -252.38, 'Ag+': 105.579,
  'Cu2+': 64.77, 'Zn2+': -153.89, 'Fe2+': -89.1, 'Fe3+': -48.5, 'OH-': -229.994,
  'Cl-': -167.159, 'NO3-': -207.36, 'SO42-': -909.27, 'ClO4-': -129.33,
};

// Formation heat capacities (J/mol/K), from the species' tabulated C°p less that of their
// elements. H⁺'s conventional formation quantities vanish at every T.
const cpH2 = 28.824, cpO2 = 29.355, cpCl2 = 33.907, cpAg = 25.351;
const ionFormationCp = {
  'OH-': -148.5 - cpH2 - cpO2 / 2,
  'Cl-': -136.4 - (cpH2 + cpCl2) / 2,
};

/** Liquid water’s μ° at 25 °C (J/mol). */
export const H2O = -237.129e3;
const agClAt25 = -109.789e3;
const agClFormationCp = 50.79 - cpAg - cpCl2 / 2;
const waterFormationCp = 75.291 - cpH2 - cpO2 / 2;

// Integrate dG/dT = −S with constant formation C°p, anchored at G°(25 °C).
function formationMu(T, G, H, Cp = 0) {
  if (T === T25) return G;
  const dT = T - T25;
  return G + (dT / T25) * (G - H) + Cp * (dT - T * Math.log1p(dT / T25));
}

export function aqueousIonMu0(name, T, G) {
  return formationMu(T, G, ionEnthalpy[name] * 1e3, ionFormationCp[name]);
}

export function waterMu0At(T) {
  return formationMu(T, H2O, -285.830e3, waterFormationCp);
}

const silverChlorideMu0 = (T) => formationMu(T, agClAt25, -127.068e3, agClFormationCp);
const agAgClEquation = 'AgCl + e- = Ag + Cl-';
export function silverChlorideAt(T) {
  const AgCl = silverChlorideMu0(T);
  return Object.freeze({ equation: agAgClEquation, fixed: Object.freeze({ AgCl, Ag: 0 }), ion: 'Cl-', offset: -AgCl / FARADAY });
}

const agAgClOffset = -agClAt25 / FARADAY;

// Recognize the built-in value through copies of a definition, including structured clones.
// An explicitly specified offset or fixed μ stays at the supplied value.
export function referenceAt(ref, T) {
  if (!(T >= T_MIN && T <= T_MAX) || T === T25) return ref;
  if (ref.equation === agAgClEquation && ref.ion === 'Cl-' && ref.offset === agAgClOffset && ref.nu === undefined &&
      ref.fixed?.AgCl === agClAt25 && ref.fixed?.Ag === 0 && Object.keys(ref.fixed).length === 2) {
    return silverChlorideAt(T);
  }
  return ref;
}
