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

// Liquid water and silver chloride among a reaction's fixed participants, however the phase is written: 'H2O', 'H₂O(l)', 'AgCl(s)'
// (not 'H2O(g)').
const PHASES = [[/^H[2₂]O(\(l\))?$/, waterMu0At], [/^AgCl(\((s|cr)\))?$/, silverChlorideMu0]];
/**
 * A reaction's fixed μ (J/mol) beside the library's ions at T: water's and AgCl's, the table's at 25 °C (the kit's, or one typed
 * by hand, within 100 J/mol) or at the T the ions were at, move to T, their difference from the table's kept; any other stays.
 */
export function fixedAt(fixed, from, T) {
  if (![from, T].every((t) => t >= T_MIN && t <= T_MAX)) return fixed;
  return Object.fromEntries(Object.entries(fixed).map(([name, mu]) => {
    // (half the water's by its value, whatever its name: oxygen by one electron, 'H+ + e- = w', w being ½ H₂O less ¼ O₂)
    const table = PHASES.find(([spelt]) => spelt.test(name))?.[1] ?? ([T25, from].some((t) => mu === waterMu0At(t) / 2) ? (t) => waterMu0At(t) / 2 : undefined);
    if (!table || typeof mu !== 'number') return [name, mu];
    const off = (t) => mu - table(t), at = Math.abs(off(T25)) < Math.abs(off(from)) ? T25 : from;
    return [name, at === T || Math.abs(off(at)) > 100 ? mu : table(T) + Math.round(1e3 * off(at)) / 1e3]; // (rounded, so that every way to a T gives the same number)
  }));
}
/** Whether a compiled definition's water is the library's, its ions' μ° the table's at the device's T, so that fixedAt moved its reactions' μ there. */
export const waterFollows = ({ T, materials }) => Object.values(materials ?? {}).some((m) => m?.data?.solvent === 'water' && Math.abs(m.T - T) <= 0.01 &&
  (Math.abs((m.mu0T ?? m.T) - T) <= 0.01 || Object.entries(m.species ?? {}).some(([name, p]) => { const ion = ionNamed(name); return !!ion && p?.mu0 !== 0 && p?.mu0 === waterAt([ion], T).species[ion].mu0; })));

// --- the ions at 25 °C (1.x's table: D at infinite dilution, CRC; μ°, Wagman et al.), and water holding them at T
const freeze = (table) => Object.freeze(Object.fromEntries(Object.entries(table).map(([k, v]) => [k, Object.freeze(v)])));
export const IONS = freeze({
  'H+': { z: 1, D: 9.311e-9, mu0: 0 }, 'Li+': { z: 1, D: 1.029e-9, mu0: -293.31e3 }, 'Na+': { z: 1, D: 1.334e-9, mu0: -261.905e3 },
  'K+': { z: 1, D: 1.957e-9, mu0: -283.27e3 }, 'Ag+': { z: 1, D: 1.648e-9, mu0: 77.107e3 }, 'Cu2+': { z: 2, D: 0.714e-9, mu0: 65.49e3 },
  'Zn2+': { z: 2, D: 0.703e-9, mu0: -147.06e3 }, 'Fe2+': { z: 2, D: 0.719e-9, mu0: -78.9e3 }, 'Fe3+': { z: 3, D: 0.604e-9, mu0: -4.7e3 },
  'OH-': { z: -1, D: 5.273e-9, mu0: -157.244e3 }, 'Cl-': { z: -1, D: 2.032e-9, mu0: -131.228e3 }, 'NO3-': { z: -1, D: 1.902e-9, mu0: -111.25e3 },
  'SO42-': { z: -2, D: 1.065e-9, mu0: -744.53e3 }, 'ClO4-': { z: -1, D: 1.792e-9, mu0: -8.52e3 },
});
// Each ion of more than one charge under the other ways that is written: SO4--, SO4-2, SO4^2-, SO4^{2-}, SO₄²⁻, a superscript a charge
// and a subscript a formula's. (Of one charge, 'Cl-' is how everyone writes it, and the kit's electrodes name theirs so.)
const PLAIN = { '⁺': '+', '⁻': '-', '−': '-', '¹': '1', '²': '2', '³': '3', '₃': '3_', '₄': '4_' };
const plain = (name) => String(name).replace(/[¹²³⁺⁻]+/g, (run) => `^${run}`).replace(/[⁺⁻−¹²³₃₄]/g, (c) => PLAIN[c]);
const spelled = (least) => new Map(Object.entries(IONS).flatMap(([name, { z }]) => {
  const n = Math.abs(z), sign = z > 0 ? '+' : '-', mark = `${n > 1 ? n : ''}${sign}`, base = name.slice(0, -mark.length);
  const formulas = /\d$/.test(base) ? [base, `${base}_`] : [base];
  return [[name, name], ...(n < least ? [] : [mark, sign.repeat(n), `${sign}${n}`, `^${n}${sign}`, `^${sign}${n}`, `^${sign.repeat(n)}`, `^{${n}${sign}}`].flatMap((charge) => formulas.map((b) => [b + charge, name])))];
}));
const SPELLED = spelled(2), MEANT = spelled(1);
/** The table's name for an ion however its charge is written, or undefined. @param {string} name */
export const ionNamed = (name) => {
  const ion = SPELLED.get(name) ?? SPELLED.get(plain(name));
  return ion === name || Math.abs(IONS[ion]?.z) > 1 ? ion : undefined;
};
/** The table's name an ion's is likely meant for, or undefined. @param {string} name */
export const ionMeant = (name) => MEANT.get(plain(name));
export const WATER_EPSR = 78.3;
// (water's viscosity, Korson, Drost-Hansen and Millero 1969 eq. 5; its ε, Malmberg and Maryott 1956: 1.x's)
const viscosity = (T) => { const t = T - 273.15; return 1.002e-3 * Math.exp(Math.LN10 * ((1.1709 * (20 - t) - 0.001827 * (t - 20) * (t - 20)) / (t + 89.93))); };
const permittivity = (T) => { const t = T - 273.15; return 87.74 - 0.40008 * t + 9.398e-4 * t * t - 1.41e-6 * t * t * t; };
// H⁺ and OH⁻ hop, which viscosity doesn't scale: D per kelvin as a share of 25 °C's, from Boudreau's straight
// lines (Diagenetic Models, 1997, as the marelac package tabulates them), (54.4 + 1.555 t) and (25.9 + 1.094 t)·1e-6 cm²/s
const HOPS = { 'H+': 1.555 / (54.4 + 1.555 * 25), 'OH-': 1.094 / (25.9 + 1.094 * 25) };
/** Water holding these ions at T, every number the table's there: a material, stamped with T. */
export function waterAt(names, T) {
  const moved = Math.abs(T - T25) > 0.01, scale = (T / T25) * (viscosity(T25) / viscosity(T));
  const species = Object.fromEntries(names.map((name) => {
    const ion = ionNamed(name), { D, mu0 } = IONS[ion];
    return [name, { D: !moved ? D : D * (HOPS[ion] ? 1 + HOPS[ion] * (T - T25) : scale), mu0: aqueousIonMu0(ion, T, mu0) }];
  }));
  return { epsr: moved ? (WATER_EPSR * permittivity(T)) / permittivity(T25) : WATER_EPSR, species, T, mu0T: T };
}
