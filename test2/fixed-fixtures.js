// Fixed participants' devices (test2/fixed-participants.test.js), each with the closed form or the
// 1.x test it's checked against stated beside it, at 25 °C.
import { FARADAY as F } from '../src2/constants.js';
import { her, RT, T } from './port-rest-fixtures.js';
import { metal, held } from './electrode-fixtures.js';

// --- bulk: water in a sealed box, H₂O a fixed participant at μ, so K_w = c_ref²·e^{(μ_H₂O − μ°_H⁺ − μ°_OH⁻)/RT}
export const muH2O = RT * Math.log(1e-14); // (μ° 0 for both ions, c_ref 1 M: K_w = 1e-8 (mol/m³)²)
export const Kw = 1e6 * Math.exp(muH2O / RT);
export function waterBox(c0, reaction) {
  const ion = { D: 1e-9, mu0: 0 };
  return {
    T, species: ['H+', 'OH-', 'Na+', 'Cl-'].map((name) => ({ name, z: name.endsWith('+') ? 1 : -1, cRef: 1000 })),
    materials: { water: { epsr: 78.3, species: { 'H+': ion, 'OH-': ion, 'Na+': ion, 'Cl-': ion } } },
    regions: [{ name: 'box', material: 'water', length: 100e-9, c0, grid: { hmin: 5e-9, hmax: 5e-9 } }],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } },
    bulkReactions: [reaction],
  };
}

// --- a conductor's face: two electrodes with solid couples at equilibrium (1.x's steady.test.js, its
// fuzzer's numbers): each couple S(s) = A⁺ + e⁻ with its solid fixed sets A⁺'s level against its
// electrode's, μ̄_A⁺ = μ(S) + F·V (the electrons' level −F·V), so with one A⁺ between them
// V_L − V_R = (μ(S11A) − μ(S00A))/F, whatever else the cell holds. Here a second couple shares the
// left face, D²⁺ + e⁻ = A⁺, D²⁺'s level following. (1.x's fuzzer cell carried G³⁺, AG⁴⁺ and N instead:
// fuzzerCell, below.)
export const face = (reactions) => ({ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, diffuse: { epsr: 78.3 }, reactions });
export function silver(order) {
  const def = {
    T, species: [['A+', 1], ['F-', -1], ['D2+', 2], ['e-', -1]].map(([name, z]) => (name === 'e-' ? { name, z } : { name, z, cRef: 1000 })),
    materials: {
      water: { epsr: 0, species: { 'A+': { D: 2.3243172943985234e-10, mu0: -21607 }, 'F-': { D: 1.6362096300932947e-9, mu0: 12229 }, 'D2+': { D: 7.2e-10, mu0: -30e3 } } },
      M: metal(1085645.496591289),
    },
    regions: [
      { name: 'M1', material: 'M', length: 1e-6 },
      { name: 'water', material: 'water', length: 1.9969045428519623e-6, c0: { 'A+': 14.458449156935107, 'F-': 469.4061672549616, 'D2+': 227.47 } },
      { name: 'M2', material: 'M', length: 1e-6 },
    ],
    interfaces: [
      face([{ equation: 'S00A(s) = A+ + e-', k0: 32.947969652281095, alpha: 0.5, fixed: { 'S00A(s)': 25802 } }, { equation: 'D2+ + e- = A+', k0: 1e-4, alpha: 0.3 }]),
      face([{ equation: 'S11A(s) = A+ + e-', k0: 2.2354030130687728e-6, alpha: 0, fixed: { 'S11A(s)': 22363 } }]),
    ],
    contacts: { left: held({ I: 0 }), right: held({ V: 0 }) },
    grid: { hmin: 1.9969045428519622e-8, hmax: 1.3312696952346416e-7 },
  };
  if (order === 'species reversed') def.species.reverse();
  if (order === 'reactions reversed') for (const itf of def.interfaces) itf.reactions.reverse();
  return def;
}
// 1.x's fuzzer cell as it was (test/steady.test.js, 'the equilibria of reactions take the same rows'):
// silver's two solid couples with G³⁺, AG⁴⁺ and N, AG⁴⁺ + 3e⁻ = A⁺ at the left face at k₀ 4e-15, A⁺ + G³⁺
// = AG⁴⁺ in the water and AG⁴⁺ + 4e⁻ = N at the right. At equilibrium every level is a couple's: A⁺'s
// the solids', so V_L − V_R = (μ(S11A) − μ(S00A))/F again, and the water's φ̂ the one that holds A⁺, G³⁺
// and AG⁴⁺ against F⁻ (A⁺ 469 mol/m³, G³⁺ and AG⁴⁺ ~1e-24 and 1e-20). Its cold solve took a retry
// (start.js 3a, steady.js neutralStart): loose-ends 3, item 4.
export function fuzzerCell(order) {
  const def = {
    T, species: [['A+', 1], ['F-', -1], ['G3+', 3], ['N', 0], ['AG4+', 4], ['e-', -1]].map(([name, z]) => (name === 'e-' ? { name, z } : { name, z, cRef: 1000 })),
    materials: {
      water: { epsr: 0, species: { 'A+': { D: 2.3243172943985234e-10, mu0: -21607 }, 'F-': { D: 1.6362096300932947e-9, mu0: 12229 }, 'G3+': { D: 3.0234488685206066e-10, mu0: 3130 }, N: { D: 7.592792804803207e-11, mu0: 22977 }, 'AG4+': { D: 1.4210738829864827e-10, mu0: -42893 } } },
      M: metal(1085645.496591289),
    },
    regions: [
      { name: 'M1', material: 'M', length: 1e-6 },
      { name: 'water', material: 'water', length: 1.9969045428519623e-6, c0: { 'A+': 14.458449156935107, 'F-': 469.4061672549616, 'G3+': 151.1841389745432, N: 0.13570880266728685, 'AG4+': 0.3488252935992165 } },
      { name: 'M2', material: 'M', length: 1e-6 },
    ],
    interfaces: [
      face([{ equation: 'S00A(s) = A+ + e-', k0: 32.947969652281095, alpha: 0.5, fixed: { 'S00A(s)': 25802 } }, { equation: 'AG4+ + 3 e- = A+', k0: 3.973379615067484e-15, alpha: 0 }]),
      face([{ equation: 'AG4+ + 4 e- = N', k0: 0.013451793412656647, alpha: 0.7 }, { equation: 'S11A(s) = A+ + e-', k0: 2.2354030130687728e-6, alpha: 0, fixed: { 'S11A(s)': 22363 } }]),
    ],
    bulkReactions: [{ equation: 'A+ + G3+ = AG4+', kf: { water: 0.29414660725796493 } }],
    contacts: { left: held({ I: 0 }), right: held({ V: 0 }) },
    grid: { hmin: 1.9969045428519622e-8, hmax: 1.3312696952346416e-7 },
  };
  if (order === 'species reversed') def.species.reverse();
  if (order === 'reactions reversed') for (const itf of def.interfaces) itf.reactions.reverse();
  return def;
}
// F⁻ is CF⁺ less C²⁺, each level with its solid at the left, and the right electrode level with all
// three: V_R = V_L + (2μ(S00C) − μ(S01CF))/3F.
export function complexed(order) {
  const def = {
    T, species: [['C2+', 2], ['F-', -1], ['E+', 1], ['CF+', 1], ['e-', -1]].map(([name, z]) => (name === 'e-' ? { name, z } : { name, z, cRef: 1000 })),
    materials: {
      water: { epsr: 0, species: { 'C2+': { D: 5.183246578681108e-10, mu0: -22707 }, 'F-': { D: 1.7039236094838368e-9, mu0: -2371 }, 'E+': { D: 7.345979739182845e-10, mu0: 16778 }, 'CF+': { D: 4.0102842475617254e-11, mu0: -61263 } } },
      M: metal(13503964.589985639),
    },
    regions: [
      { name: 'M1', material: 'M', length: 1e-6 },
      { name: 'water', material: 'water', length: 4.5574857648705386e-6, c0: { 'C2+': 295.6958039221225, 'F-': 797.4761452984887, 'E+': 206.0481658485044, 'CF+': 0.03637160573936982 } },
      { name: 'M2', material: 'M', length: 1e-6 },
    ],
    interfaces: [
      face([{ equation: 'C2+ + 2 e- = S00C(s)', k0: 295.1343507546302, alpha: 0.7, fixed: { 'S00C(s)': -14333 } }, { equation: 'CF+ + e- = S01CF(s)', k0: 0.6036981923097351, alpha: 1, fixed: { 'S01CF(s)': -27421 } }]),
      face([{ equation: 'C2+ + 3 e- = F-', k0: 0.20554335828811326, alpha: 0 }]),
    ],
    bulkReactions: [{ equation: 'C2+ + F- = CF+', kf: { water: 0.006209375707347837 } }],
    contacts: { left: held({ V: -0.11393122468143702 }), right: held({ I: 0 }) },
    grid: { hmin: 4.5574857648705384e-8, hmax: 3.0383238432470257e-7 },
  };
  if (order === 'species reversed') def.species.reverse();
  return def;
}

// --- a port: iron spread through 10 µm of acid beside a bath (1.x's ports.test.js). Fe²⁺ + 2e⁻ ⇌ Fe(s)
// and 2H⁺ + 2e⁻ ⇌ H₂(g), each Butler–Volmer with α = ½, iron fixed at μ 0 and hydrogen at 0.01 bar
// (μ = RT·ln 0.01), Fe²⁺ at its μ° (−78.9 kJ/mol, so iron's couple sits 0.35 V below hydrogen's and
// iron corrodes). At I = 0 the
// iron's level V sits where the two rates cancel; with α = ½, at a node,
//     e^{2V/V_T} = (K₁e^{v₁} + K₂e^{v₂})/(K₁e^{−v₁} + K₂e^{−v₂}),
// v each couple's level in V_T (Fe²⁺'s (μ̄ − μ_Fe)/2F, H⁺'s (μ̄ − μ_H₂/2)/F), K each rate's prefactor,
// k₀·(c_Fe/c_ref)^½ and k₀·(c_H/c_ref) (a fixed participant takes none: 1.x's convention).
export const IRON = { k1: 1e-7, k2: 1e-9, muFe: 0, muH2: RT * Math.log(0.01), c: { 'Fe2+': 10, 'H+': 10, 'Cl-': 30 }, mu0: { 'Fe2+': -78.9e3, 'H+': 0, 'Cl-': -131.2e3 } };
export function iron(I) {
  const { c, mu0 } = IRON, ion = (name, D) => ({ D, mu0: mu0[name] });
  // (the bath's levels at its composition: each held at z·(V + offset), offset = (μ° + RT·ln(c/c_ref))/(zF))
  const bath = (name, z) => ({ type: 'equilibrium', offset: (mu0[name] / RT + Math.log(c[name] / 1000)) * (RT / F) / z });
  return {
    T, species: [{ name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'H+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'Fe2+': ion('Fe2+', 7.19e-10), 'H+': ion('H+', 9.31e-9), 'Cl-': ion('Cl-', 2.03e-9) } } },
    regions: [{ name: 'film', material: 'water', length: 10e-6, c0: c, grid: { hmin: 0.5e-6, hmax: 0.5e-6 } }],
    contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: { 'Fe2+': bath('Fe2+', 2), 'H+': bath('H+', 1), 'Cl-': bath('Cl-', -1) } }, right: {} },
    ports: [{ name: 'iron', region: 'film', I, terminal: 'e-', area: 1e3, reactions: [
      { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': IRON.muFe }, k0: IRON.k1, alpha: 0.5 },
      { equation: '2 H+ + 2 e- = H2', fixed: { H2: IRON.muH2 }, k0: IRON.k2, alpha: 0.5 },
    ] }],
  };
}

// --- H₂ evolution into a gas at a set pressure: her()'s Volmer–Heyrovsky through H_ads, with H₂ fixed at
// μ in place of dissolved and held. Each node's coverage is herBare's closed form at a_H₂ = e^{μ/RT}:
// exact per node, whatever the film's transport does. A fixed participant stands at activity 1 in the
// rate's prefactor (1.x's convention, docs/device.md: as a conductor's carrier), where a dissolved H₂
// stood at a_H₂^α, so for the same rates k₀ here is the dissolved one's k₂ times a_H₂^α₂.
export function herFixed({ V, mu0, muH2 }) {
  const d = her({ V, mu0 });
  d.species = d.species.filter((s) => s.name !== 'H2');
  delete d.materials.water.species.H2;
  delete d.regions[0].c0.H2;
  delete d.contacts.left.species.H2;
  const h = d.ports[0].reactions[1];
  d.ports[0].reactions[1] = { ...h, k0: h.k0 * Math.exp((h.alpha * muH2) / RT), fixed: { H2: muH2 } };
  return d;
}

// --- a sink into a solid: X diffusing into 10 µm of a φ-free film from its left contact (held at c_L),
// turning into a solid Y at μ_Y in the film (X = Y(s), mass action k_f), the far end sealed. The rate
// per volume is k_f·c·(1 − e^{−a}), e^{−a} = c_eq/c with c_eq = c_ref·e^{(μ_Y − μ°_X)/RT}, so
//     D·c'' = k_f·(c − c_eq),  c = c_eq + (c_L − c_eq)·cosh((L − x)/λ)/cosh(L/λ),  λ = √(D/k_f).
export const SINK = { D: 1e-9, kf: 10, L: 1e-5, cL: 10, ceq: 1e-3 };
export function sink({ h = 2e-7 } = {}) {
  const { D, kf, L, cL, ceq } = SINK;
  return {
    T, species: [{ name: 'X', z: 0, cRef: 1000 }],
    materials: { s: { epsr: 0, species: { X: { D, mu0: 0 } } } },
    regions: [{ name: 's', material: 's', length: L, c0: { X: cL }, grid: { hmin: h, hmax: h } }],
    contacts: { left: { species: { X: { type: 'equilibrium', mu: RT * Math.log(cL / 1000) } } }, right: {} },
    bulkReactions: [{ equation: 'X = Y(s)', fixed: { 'Y(s)': RT * Math.log(ceq / 1000) }, kf: { s: kf } }],
  };
}
export function sinkProfile(x) {
  const { D, kf, L, cL, ceq } = SINK, lam = Math.sqrt(D / kf);
  return ceq + ((cL - ceq) * Math.cosh((L - x) / lam)) / Math.cosh(L / lam);
}
