// Marcus–Hush–Chidsey's devices (test2/marcus.test.js, and law-versions): 1.x's test/marcus.test.js
// cells in 2.0's raw shape. A metal held through its carrier, its face capacitive with an analytic
// diffuse layer (2.0 has no 'neutral' face beside a conductor, so 1.x's double-layer-free electrode
// becomes this one, its Frumkin correction read from the solution), or resolved on the grid; an
// electrode port in a strictly neutral solution; and 1.x's adsorbing port (S0 + OH⁻ = Cads + e⁻ on
// Langmuir sites).
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';

export const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
export const eV = (x) => x * F; // (J/mol, the kit's units.eV)
export const metal = () => ({ conductor: { species: 'e-', conductivity: 9.4e6 } });
export const held = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' });

// A bath at a contact as its species links (the facade's bath(c, { reference }), api-definition.js
// bathContact): each species at μ° + RT ln(c/c_ref) in the end material, the reference species' level
// the terminal's V
export function bath(def, c, reference, V = 0) {
  const mat = def.materials[def.regions.at(-1).material], level = {};
  for (const [name, v] of Object.entries(c)) {
    const sp = def.species.find((s) => s.name === name), m = mat.species[name], mu = m.mu0 + RT * Math.log(v / (m.cRef ?? sp.cRef));
    level[name] = sp.z === 0 ? { mu } : { V: mu / (sp.z * F) };
  }
  const base = level[reference].V;
  const species = Object.fromEntries(Object.entries(level).map(([n, l]) => [n, l.V === undefined ? { type: 'equilibrium', mu: l.mu } : { type: 'equilibrium', offset: l.V - base }]));
  return { V, terminal: reference, species, phi: 'bulk' };
}

// Pt | 20 µm of Fe³⁺/Fe²⁺ in Cl⁻ | a bath (1.x's "beside a diffuse layer" cell): the face capacitive
// (C 0.2 F/m², zero charge 0.2 V), Fe³⁺ + e⁻ = Fe²⁺ at k0 1e-2 with kin ({ lambda } or { alpha }).
// analytic: water strictly neutral with a diffuse layer on the face's plane; else ε = 78.4 and the
// layer resolved in fine cells.
export const FE = { 'Fe3+': 1, 'Fe2+': 5, 'Cl-': 13 };
export const FE_MU0 = { 'Fe3+': -4700, 'Fe2+': -78900, 'Cl-': -131228 };
export function feCell(kin, V, { analytic = true } = {}) {
  const def = {
    T,
    species: [{ name: 'Fe3+', z: 3, cRef: 1000 }, { name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: {
      water: { epsr: analytic ? 0 : 78.4, species: { 'Fe3+': { D: 6.04e-10, mu0: FE_MU0['Fe3+'] }, 'Fe2+': { D: 7.19e-10, mu0: FE_MU0['Fe2+'] }, 'Cl-': { D: 2.032e-9, mu0: FE_MU0['Cl-'] } } },
      Pt: metal(),
    },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 20e-6, c0: { ...FE } }],
    interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0.2, ...(analytic && { diffuse: { epsr: 78.4 } }), reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-2, ...kin }] }],
    contacts: { left: held(V) },
    grid: analytic ? { hmin: 1e-7, hmax: 2e-6 } : { hmin: 2e-11, hmax: 1e-6, ratio: 1.15 },
  };
  def.contacts.right = bath(def, FE, 'Cl-');
  return def;
}

// O⁺ + e⁻ ⇌ R behind a 20 µm unstirred layer in 1 M KCl (1.x's mixed-control cell), its kinetics
// slow enough (k0 1e-5 mol/(m²·s)) that Marcus–Hush–Chidsey's rate saturates well below the limiting
// current. At a face (C 0.05 F/m², zero charge 0, an analytic layer), or (port: true) as an electrode
// port over the last 5 µm (area 1e5 m²/m³), the solution's left end sealed.
export const O_MU0 = { 'O+': 10e3, R: -86.485e3, 'K+': -283.3e3, 'Cl-': -131.2e3 };
export const O_D = { 'O+': 1e-9, R: 0.8e-9, 'K+': 1.96e-9, 'Cl-': 2.03e-9 };
export const O_BATH = { 'O+': 1, R: 1, 'K+': 1000, 'Cl-': 1001 };
export const O_L = 20e-6;
// the couple's formal level against the bath's Cl⁻ (its φ: (μ°_Cl + RT ln(c/c_ref))/(−F) below 0)
export const O_E0 = (O_MU0['O+'] - O_MU0.R) / F + (O_MU0['Cl-'] + RT * Math.log(1001 / 1000)) / F;
export function oCell(V, kin = { lambda: eV(0.5) }, { port = false } = {}) {
  const water = { epsr: 0, species: Object.fromEntries(Object.keys(O_MU0).map((n) => [n, { D: O_D[n], mu0: O_MU0[n] }])) };
  const def = {
    T,
    species: [{ name: 'O+', z: 1, cRef: 1000 }, { name: 'R', z: 0, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: port ? { water } : { water, Pt: metal() },
    regions: port ? [{ material: 'water', length: O_L, c0: { ...O_BATH } }] : [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: O_L, c0: { ...O_BATH } }],
    ...(!port && { interfaces: [{ phi: { type: 'capacitive', C: 0.05 }, zeroCharge: 0, diffuse: { epsr: 78.4 }, reactions: [{ equation: 'O+ + e- = R', k0: 1e-5, ...kin }] }] }),
    ...(port && { ports: [{ name: 'wire', region: 0, from: 15e-6, to: O_L, V, terminal: 'e-', area: 1e5, reactions: [{ equation: 'O+ + e- = R', k0: 1e-5, ...kin }] }] }),
    contacts: { left: port ? {} : held(V) },
    grid: port ? { hmin: 5e-8, hmax: 1e-6, ratio: 1.15 } : { hmin: 1e-7, hmax: 1e-6 },
  };
  def.contacts.right = bath(def, O_BATH, 'Cl-');
  return def;
}

// 1.x's adsorbing electrode port: S0 + OH⁻ = Cads + e⁻ (or written back) on Langmuir sites (capacity
// 1e-5 mol/m², Cads at μ° 0), in 10 µm of NaOH/NaCl with an immobile S0, held at drive's V (or I),
// extra reactions after it
export function adsorbing(kin, { eq = 'S0 + OH- = Cads + e-', drive = { V: 0.3 }, extra = [], theta0 = 0.2 } = {}) {
  const c = { 'Na+': 100, 'OH-': 1, 'Cl-': 99 };
  const def = {
    T,
    species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'OH-', z: -1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }, { name: 'S0', z: 0, cRef: 1 }],
    materials: { water: { epsr: 0, species: { 'Na+': { D: 1.334e-9, mu0: -261905 }, 'OH-': { D: 5.27e-9, mu0: -157244 }, 'Cl-': { D: 2.032e-9, mu0: -131228 }, S0: { D: 0, mu0: 0, cRef: 1 } } } },
    regions: [{ name: 'film', material: 'water', length: 10e-6, c0: { ...c, S0: 1 } }],
    ports: [{ name: 'metal', region: 0, from: 0, to: 4e-6, ...drive, terminal: 'e-', area: 1e4, surface: { Cads: { mu0: 0, capacity: 1e-5, theta0 } }, reactions: [{ equation: eq, k0: 1e-4, ...kin }, ...extra] }],
    contacts: { left: {} },
    grid: { hmin: 1e-6, hmax: 1e-6 },
  };
  def.contacts.right = bath(def, c, 'Cl-');
  return def;
}
// (a second reaction on bare metal with no surface species of its own)
export const onBare = (kin) => adsorbing({ lambda: eV(0.4) }, { theta0: 0.5, extra: [{ equation: 'S0 + OH- = e-', k0: 1e-6, bare: true, ...kin }] });
