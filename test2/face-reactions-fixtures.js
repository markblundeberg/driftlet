// Reactions at a face beside no conductor (#33, #34): 1.x's devices for them, in the plain 1.x
// definition shape src2's compile reads (and 1.26 too), each with the 1.x test it's ported from.
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { semiconductor, units } from '../src2/kit.js';

const eV = units.eV;

// --- an organic bilayer solar cell (1.x's test/exciton.test.js, its numbers): light makes neutral
// excitons X in the donor, which diffuse, decay, and split only at the donor|acceptor face,
// X = h⁺(donor) + e⁻(acceptor), e⁻ + h⁺ = 0 the charge-transfer recombination there. The levels on
// the vacuum level (dipole 0), the contacts pinned at their work functions.
//   anode (W 5.0 eV) | donor: holes, excitons | acceptor: electrons | cathode (W 4.2 eV)
export const EXCITON = { T: 300, N: units.perCm3(1e21), EX: 1.7, HOMO: 5.2, LUMO: 4.0, tauX: 1e-9, alpha: 1e7, flux: 1e-3, kSplit: 1e3, kCT: 1e-2 };
export function exciton({ d, LX, right = { V: 0 }, light = 1, h = 0.5e-9, reactions }) {
  const { T, N, EX, HOMO, LUMO, tauX, alpha, flux, kSplit, kCT } = EXCITON, VT = (GAS_CONSTANT * T) / F;
  return {
    T,
    species: [{ name: 'e-', z: -1, cRef: N }, { name: 'h+', z: 1, cRef: N }, { name: 'X', z: 0, cRef: N }],
    materials: {
      donor: { epsr: 3.5, species: { 'h+': { D: 1e-7 * VT, mu0: eV(HOMO) }, X: { D: (LX * LX) / tauX, mu0: eV(EX) } } },
      acceptor: { epsr: 3.5, species: { 'e-': { D: 1e-6 * VT, mu0: eV(-LUMO) } } },
    },
    regions: [{ name: 'donor', material: 'donor', length: d, c0: { X: 1e-12 } }, { name: 'acceptor', material: 'acceptor', length: 40e-9 }],
    interfaces: [{ dipole: 0, reactions: reactions ?? [{ equation: 'X = h+ + e-', k0: kSplit }, { equation: 'e- + h+ = 0', k0: kCT }] }],
    contacts: {
      left: { V: 0, terminal: 'h+', species: { 'h+': 'equilibrium' }, phi: 'pinned', zeroCharge: 5.0 },
      right: { ...right, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'pinned', zeroCharge: 4.2 },
    },
    bulkReactions: [{ equation: 'X = 0', kf: { donor: 1 / tauX } }],
    ...(light > 0 && { light: [{ name: 'sun', material: 'donor', flux: flux * light, alpha, to: d, makes: { X: 1 } }] }),
    grid: { hmin: 0.05e-9, hmax: h },
  };
}

// --- a single-ion conductor (1.x's test/kinetics.test.js): mobile Li⁺ on a fixed negative
// background in two materials, the dipole chosen so both hold c = X at equilibrium; face: the
// face's own fields (its link for Li⁺, its reactions).
export const IONIC = { T: 298.15, X: 100, D: 1e-11, L: 1e-6 };
export function ionic(face, { T = IONIC.T } = {}) {
  const RT = GAS_CONSTANT * T, VT = RT / F, { X, D, L } = IONIC;
  return {
    T,
    species: [{ name: 'Li+', z: 1, cRef: 1000 }],
    materials: { A: { epsr: 30, species: { 'Li+': { D, mu0: 0 } } }, B: { epsr: 30, species: { 'Li+': { D, mu0: 2 * RT } } } },
    regions: [{ name: 'a', material: 'A', length: L, fixedCharge: -X * F }, { name: 'b', material: 'B', length: L, fixedCharge: -X * F }],
    interfaces: [{ dipole: -2 * VT, ...face }],
    contacts: {
      left: { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium' }, phi: 'bulk' },
      right: { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium' }, phi: 'bulk' },
    },
    grid: { hmin: 0.1e-9, hmax: 20e-9, ratio: 1.15 },
  };
}

// --- n⁺ | p silicon whose holes can't cross the face, only recombine there with the n⁺ side's
// electrons, e⁻(left) + h⁺(right) = 0 with SRH velocities (1.x's test/srh.test.js). Light makes
// pairs in the p side at G (a photon reservoir at 3 eV, mass action: its backward rate e^−97 of it).
export const SRH = { T: 300, vn: 1e3, vp: 1e3, G: 10, Lp: 5e-6 };
export const Si = semiconductor('Si');
// degenerate: the n⁺ side doped to 1e20 cm⁻³ under Fermi–Dirac statistics (both carriers, both sides)
export function srhFace({ V = 0, light = true, srh = { vn: SRH.vn, vp: SRH.vp }, dipole = 0, equation = 'e-(left) + h+(right) = 0', k0, degenerate = false } = {}) {
  // (each contact passes its majority alone, the other carrier blocked there: 'neutral', the silicon
  // continuing past it, zero field there; a 'bulk' end beside a carrier it doesn't hold is refused
  // beside ε > 0 since the equilibrium claim's piece)
  const ohmic = (Vc, s) => ({ V: Vc, terminal: s, phi: 'neutral', species: { [s]: 'equilibrium' } });
  return {
    T: SRH.T,
    species: Si.species,
    materials: degenerate
      ? Object.fromEntries(['n', 'p'].map((k) => [k, { ...Si.materials.Si, statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'] }] }]))
      : { n: Si.materials.Si, p: Si.materials.Si },
    regions: [
      { name: 'n', material: 'n', length: 1e-6, fixedCharge: F * units.perCm3(degenerate ? 1e20 : 1e17), c0: { 'h+': 1e-12 } },
      { name: 'p', material: 'p', length: SRH.Lp, fixedCharge: -F * units.perCm3(1e16) },
    ],
    interfaces: [{ dipole, species: { 'e-': 'equilibrium', 'h+': 'blocked' }, reactions: [{ equation, srh, k0 }] }],
    contacts: { left: ohmic(0, 'e-'), right: ohmic(V, 'h+') },
    bulkReactions: light ? [{ equation: 'photon = e- + h+', fixed: { photon: eV(3) }, kf: { p: SRH.G } }] : [],
  };
}

// --- a cell's membrane with the Na⁺/K⁺ pump (1.x's test/membrane.test.js, 37 °C): outside (left) |
// membrane (C 1 µF/cm², GHK permeabilities) | cytoplasm, closed on the right (nothing crosses), the
// pump 3 Na⁺(in) + 2 K⁺(out) + ATP = 3 Na⁺(out) + 2 K⁺(in) + ADP with ATP and ADP fixed, at
// Butler–Volmer (test2/saturating.test.js runs it on a two-state law, 1.x's one-sided vmax/K's successor). Water strictly
// neutral (ε = 0) with the face's analytic diffuse layers, or resolved (ε = 78.3), as 1.x's test
// ran both.
export const CELL = {
  T: 310.15, OUT: { 'Na+': 145, 'K+': 5, 'Cl-': 110, 'A-': 40 }, IN: { 'Na+': 12, 'K+': 140, 'Cl-': 10, 'A-': 142 },
  REST: { 'K+': 1e-8, 'Na+': 0.04e-8, 'Cl-': 0.45e-8 }, // Hodgkin and Katz's 1 : 0.04 : 0.45
};
export const pump = (dG = 50e3, k0 = 1) => ({ equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: dG, ADP: 0 }, k0 });
export function cell({ P = CELL.REST, reactions = [], resolved = false } = {}) {
  const { T, OUT, IN } = CELL, VT = (GAS_CONSTANT * T) / F, ions = ['Na+', 'K+', 'Cl-', 'A-'];
  const z = { 'Na+': 1, 'K+': 1, 'Cl-': -1, 'A-': -1 }, D = { 'Na+': 1.334e-9, 'K+': 1.957e-9, 'Cl-': 2.032e-9, 'A-': 0.5e-9 };
  const grid = resolved ? { hmin: 0.05e-9, hmax: 50e-9, ratio: 1.1 } : { hmin: 50e-9, hmax: 200e-9 };
  return {
    T,
    species: ions.map((name) => ({ name, z: z[name], cRef: 1000 })),
    materials: { water: { epsr: resolved ? 78.3 : 0, species: Object.fromEntries(ions.map((s) => [s, { D: D[s], mu0: 0 }])) } },
    regions: [
      { name: 'outside', material: 'water', length: 1e-6, c0: OUT, grid },
      { name: 'cytoplasm', material: 'water', length: 5e-6, c0: IN, grid },
    ],
    interfaces: [{
      phi: { type: 'capacitive', C: 0.01 }, ...(!resolved && { diffuse: { epsr: 78.3 } }),
      species: { ...Object.fromEntries(['Na+', 'K+', 'Cl-'].map((s) => [s, P[s] ? { type: 'permeability', P: P[s] } : 'blocked'])), 'A-': 'blocked' },
      reactions,
    }],
    contacts: {
      // (the outside a bath: each ion held at V + (RT/zF)·ln(c/c_ref), μ° = 0; the cytoplasm closed)
      left: { V: 0, terminal: 'Cl-', phi: 'bulk', species: Object.fromEntries(ions.map((s) => [s, { type: 'equilibrium', offset: (VT / z[s]) * Math.log(OUT[s] / 1000) }])) },
      right: {},
    },
  };
}
