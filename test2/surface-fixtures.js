// A conductor face's surface species (test2/surface.test.js, law-versions): 1.x's test/surface.test.js
// devices in 2.0's raw shape. 2.0 has no 'neutral' face beside a conductor, so 1.x's double-layer-free
// electrode becomes a capacitive one, its countercharge on an analytic diffuse layer (or resolved on
// the grid), and each closed form reads the plane's concentrations from the solution (Frumkin's
// correction). A metal held through its carrier at V on the left, a bath on the right.
import { metal, held, bath, T, RT, VT, eV } from './marcus-fixtures.js';
import { FARADAY as F } from '../src2/constants.js';

export { T, RT, VT, eV, F };

// Ferrocene held at the end of a monolayer on gold, in 1 M HClO₄: Fc + ClO₄⁻ = FcClO₄ + e⁻ on
// Γ = 1e-6 mol/m² of sites, its couple's coverage θ_R + θ_O = 0.4 kept (no reaction makes it from the
// solution). The face's C small (1e-3 F/m²): its double layer's charge, and the diffuse drop, small
// beside the couple's.
export const G = 1e-6, TOTAL = 0.4, L = 10e-6;
export const ACID = { 'H+': 1000, 'ClO4-': 1000 }, D = { 'H+': 9.311e-9, 'ClO4-': 1.792e-9 };
export const MU0 = { Fc: 0, FcClO4: -10e3 };
const acidMaterial = (epsr) => ({ epsr, species: { 'H+': { D: D['H+'], mu0: 0 }, 'ClO4-': { D: D['ClO4-'], mu0: -8.52e3 } } });
export function tethered(V, kin = { alpha: 0.5 }, { k0 = 1e-6, C = 1e-3, zeroCharge = 0, analytic = true, reactions = null, surface = null, grid = null } = {}) {
  const def = {
    T,
    species: [{ name: 'H+', z: 1, cRef: 1000 }, { name: 'ClO4-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { acid: acidMaterial(analytic ? 0 : 78.4), Au: metal() },
    regions: [{ name: 'Au', material: 'Au', length: 1e-6 }, { name: 'acid', material: 'acid', length: L, c0: { ...ACID } }],
    interfaces: [{
      phi: { type: 'capacitive', C }, zeroCharge, ...(analytic && { diffuse: { epsr: 78.4 } }),
      surface: surface ?? { Fc: { mu0: MU0.Fc, capacity: G, theta0: 0.3 }, FcClO4: { mu0: MU0.FcClO4, capacity: G, theta0: 0.1 } },
      reactions: reactions ?? [{ equation: 'Fc + ClO4- = FcClO4 + e-', k0, ...kin }],
    }],
    contacts: { left: held(V) },
    grid: grid ?? (analytic ? { hmin: 1e-8, hmax: 0.5e-6 } : { hmin: 2e-11, hmax: 0.5e-6, ratio: 1.15 }),
  };
  def.contacts.right = bath(def, ACID, 'ClO4-');
  return def;
}

// Cl⁻ + * = Cl(ads) + e⁻ on platinum, in 0.1 M KCl: a Langmuir electrosorption isotherm
export const SALT = { 'K+': 100, 'Cl-': 100 };
export function sorbing(V, kin = { alpha: 0.5 }) {
  const def = {
    T,
    species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283.3e3 }, 'Cl-': { D: 2.03e-9, mu0: -131.2e3 } } }, Pt: metal() },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 10e-6, c0: { ...SALT } }],
    interfaces: [{
      phi: { type: 'capacitive', C: 1e-3 }, zeroCharge: 0, diffuse: { epsr: 78.4 },
      surface: { Clads: { mu0: 58e3, capacity: 2e-5, theta0: 0.1 } }, reactions: [{ equation: 'Cl- = Clads + e-', k0: 1e-3, ...kin }],
    }],
    contacts: { left: held(V) },
    grid: { hmin: 1e-8, hmax: 0.5e-6 },
  };
  def.contacts.right = bath(def, SALT, 'Cl-');
  return def;
}

// Ox⁺ + e⁻ = Red on bare sites (bare: true) beside A = A(ads), a chemical step on the sites, A at
// 1 M (θ = θ₀ = ½ at μ° 0); surface: false, the same electrode clean, its k0 as given
const IONS = ['Ox+', 'Red', 'Cl-', 'A'];
export function bareCell(kin, k0, { surface = true, analytic = true, V = -0.1, C = 1e-3, salt = 10 } = {}) {
  const def = {
    T,
    species: [...IONS.map((name) => ({ name, z: name === 'Ox+' ? 1 : name === 'Cl-' ? -1 : 0, cRef: 1000 })), { name: 'e-', z: -1 }],
    materials: { el: { epsr: analytic ? 0 : 78.4, species: Object.fromEntries(IONS.map((name) => [name, { D: 1e-9, mu0: 0 }])) }, Au: metal() },
    regions: [{ name: 'Au', material: 'Au', length: 1e-6 }, { name: 'el', material: 'el', length: 10e-6, c0: { 'Ox+': 10, Red: 10, 'Cl-': salt, ...(salt > 10 && { 'K+': salt - 10 }), A: 1000 } }],
    interfaces: [{
      phi: { type: 'capacitive', C }, zeroCharge: 0, ...(analytic && { diffuse: { epsr: 78.4 } }),
      ...(surface
        ? { surface: { 'A(ads)': { mu0: 0, capacity: G, theta0: 0.3 } }, reactions: [{ equation: 'Ox+ + e- = Red', k0, ...kin, bare: true }, { equation: 'A = A(ads)', k0: 1e-3 }] }
        : { reactions: [{ equation: 'Ox+ + e- = Red', k0, ...kin }] }),
    }],
    contacts: { left: held(V) },
    grid: analytic ? { hmin: 1e-8, hmax: 0.5e-6 } : { hmin: 2e-11, hmax: 0.5e-6, ratio: 1.15 },
  };
  if (salt > 10) { def.species.splice(3, 0, { name: 'K+', z: 1, cRef: 1000 }); def.materials.el.species['K+'] = { D: 1e-9, mu0: 0 }; }
  def.contacts.right = bath(def, { 'Ox+': 10, Red: 10, 'Cl-': salt, ...(salt > 10 && { 'K+': salt - 10 }), A: 1000 }, 'Cl-');
  return def;
}

// Volmer–Tafel on platinum: H⁺ + e⁻ = H(ads), then 2 H(ads) = H₂ (a chemical step on the sites)
export function volmerTafel(V) {
  const def = {
    T,
    species: [{ name: 'H+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'H2', z: 0, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { el: { epsr: 0, species: { 'H+': { D: 9e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 }, H2: { D: 5e-9, mu0: 0 } } }, Pt: metal() },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'el', material: 'el', length: 10e-6, c0: { 'H+': 100, 'Cl-': 100, H2: 1 } }],
    interfaces: [{
      phi: { type: 'capacitive', C: 1e-3 }, zeroCharge: 0, diffuse: { epsr: 78.4 },
      surface: { 'H(ads)': { mu0: -5e3, capacity: 1e-5, theta0: 0.1 } }, reactions: [{ equation: 'H+ + e- = H(ads)', k0: 1e-3, alpha: 0.5 }, { equation: '2 H(ads) = H2', k0: 1e-3 }],
    }],
    contacts: { left: held(V) },
    grid: { hmin: 1e-8, hmax: 0.5e-6 },
  };
  def.contacts.right = bath(def, { 'H+': 100, 'Cl-': 100, H2: 1 }, 'Cl-');
  return def;
}

// 1.x's round 17 fuzzer cell: Pt with H(ads) at μ° −226 kJ/mol (the Volmer step) beside Fe³⁺/Fe²⁺ in
// KCl/HCl; swap lists the reactions the other way round; mirrored puts the electrode on the right of
// its solution, both ends 1 V down; floating, a Pt between two baths, a face each side
const FEH = { 'K+': 20.94, 'H+': 0.01695, 'Fe3+': 8.991, 'Fe2+': 2.5007 };
FEH['Cl-'] = FEH['K+'] + FEH['H+'] + 3 * FEH['Fe3+'] + 2 * FEH['Fe2+'];
const FEH_MU0 = { 'K+': -283270, 'Cl-': -131228, 'H+': 0, 'Fe3+': -4700, 'Fe2+': -194340 }, FEH_D = { 'K+': 1.957e-9, 'Cl-': 2.032e-9, 'H+': 9.311e-9, 'Fe3+': 6.04e-10, 'Fe2+': 7.19e-10 };
export function ironPt({ V = 0.5048, swap = false, mirrored = false, floating = false } = {}) {
  const volmer = { equation: 'H+ + e- = Hads', k0: 1.374e-3, alpha: 0.5 }, iron = { equation: 'Fe3+ + e- = Fe2+', k0: 2.2045e-5, alpha: 0.6626 };
  const face = { phi: { type: 'capacitive', C: 1e-3 }, zeroCharge: 0, diffuse: { epsr: 78.4 }, surface: { Hads: { mu0: -226342, capacity: 2.71e-6, theta0: 0.225 } }, reactions: swap ? [iron, volmer] : [volmer, iron] };
  const water = (name) => ({ name, material: 'water', length: 15.3e-6, c0: { ...FEH } });
  const def = {
    T,
    species: [...Object.keys(FEH_MU0).map((name) => ({ name, z: { 'K+': 1, 'Cl-': -1, 'H+': 1, 'Fe3+': 3, 'Fe2+': 2 }[name], cRef: 1000 })), { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: Object.fromEntries(Object.keys(FEH_MU0).map((n) => [n, { D: FEH_D[n], mu0: FEH_MU0[n] }])) }, Pt: metal() },
    regions: floating ? [water('w1'), { name: 'Pt', material: 'Pt', length: 1e-6 }, water('w2')] : mirrored ? [water('w'), { name: 'Pt', material: 'Pt', length: 1e-6 }] : [{ name: 'Pt', material: 'Pt', length: 1e-6 }, water('w')],
    interfaces: floating ? [face, face] : [face],
    contacts: {},
    grid: { hmin: 1.73e-8, hmax: 1.35e-6 },
  };
  if (floating) {
    def.contacts.left = bath(def, FEH, 'Cl-');
    def.contacts.right = bath(def, FEH, 'Cl-');
  } else if (mirrored) {
    def.contacts.right = held(V - 1);
    def.contacts.left = bath({ ...def, regions: [...def.regions].reverse() }, FEH, 'Cl-', -1);
  } else {
    def.contacts.left = held(V);
    def.contacts.right = bath(def, FEH, 'Cl-');
  }
  return def;
}
