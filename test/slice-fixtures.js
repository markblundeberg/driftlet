// The slice's four devices as 1.x definitions (docs/definition.md), shared by its tests. Each comes
// with the analytic prediction its test checks; the numbers are SI, the semiconductor's at 300 K.
import { FARADAY as F, GAS_CONSTANT as R, AVOGADRO } from '../src/constants.js';
import * as dual from '../src/dual.js';

export const T300 = 300, T298 = 298.15;
export const perCm3 = (x) => (x * 1e6) / AVOGADRO;

// Silicon-like ideal carriers: band edges as μ° (e⁻ at the conduction band, h⁺ at minus the
// valence band), effective densities of states as cRef.
export const si = {
  Nc: perCm3(2.8e19), Nv: perCm3(1.04e19), Eg: 1.12 * F, Dn: 3.6e-3, Dp: 1.2e-3, epsr: 11.7,
};
export const silicon = (species = ['e-', 'h+']) => ({
  epsr: si.epsr,
  species: Object.fromEntries(species.map((s) => [s, s === 'e-' ? { D: si.Dn, mu0: 0, cRef: si.Nc } : { D: si.Dp, mu0: si.Eg, cRef: si.Nv }])),
});
export const ohmic = (V, species = ['e-', 'h+']) => ({
  V, terminal: species.includes('e-') ? 'e-' : 'h+', phi: 'bulk',
  species: Object.fromEntries(species.map((s) => [s, { type: 'equilibrium', offset: 0 }])),
});

// 1. A uniformly doped n-type resistor between ohmic contacts: I = σAΔV/L, σ = F²z²Dc/RT.
export function resistor({ ND = perCm3(1e16), L = 1e-6, V = 0.01, carriers = ['e-'] } = {}) {
  return {
    T: T300,
    species: carriers.map((s) => ({ name: s, z: s === 'e-' ? -1 : 1 })),
    materials: { Si: silicon(carriers) },
    regions: [{ material: 'Si', length: L, fixedCharge: ND * F }],
    contacts: { left: ohmic(0, carriers), right: ohmic(V, carriers) },
  };
}

// 2. An abrupt pn homojunction, two separately compiled regions of one material (the face's
// default links: every carrier in equilibrium, φ pinned with no dipole). p on the left unless
// mirrored; Va is the p side's voltage over the n side's.
export function diode({ NA = perCm3(1e16), ND = perCm3(1e16), L = 2e-6, Va = 0, mirrored = false } = {}) {
  const p = { name: 'p', material: 'Si', length: L, fixedCharge: -NA * F };
  const n = { name: 'n', material: 'Si', length: L, fixedCharge: ND * F };
  return {
    T: T300,
    species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: { Si: silicon() },
    regions: mirrored ? [n, p] : [p, n],
    contacts: mirrored ? { left: ohmic(0), right: ohmic(Va) } : { left: ohmic(Va), right: ohmic(0) },
  };
}
export const ni2 = (T = T300) => si.Nc * si.Nv * Math.exp(-si.Eg / (R * T));

// 3. A symmetric binary salt with equal D between two blocking plates, each a Stern capacitor C:
// no DC current, each ion's inventory held, μ̄ flat; per plate, ΔV/2 = q/C + 2V_T asinh(q/√(8εRTc)).
export function salt({ c0 = 1, C = 0.2, V = 0.1, L = 1e-6, epsr = 78.4, grid } = {}) {
  const plate = (V) => ({ V, phi: { type: 'capacitive', C }, zeroCharge: 0 });
  return {
    T: T298,
    species: [{ name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }],
    materials: { water: { epsr, species: { 'Na+': { D: 1e-9, mu0: 0, cRef: 1000 }, 'Cl-': { D: 1e-9, mu0: 0, cRef: 1000 } } } },
    regions: [{ material: 'water', length: L, c0: { 'Na+': c0, 'Cl-': c0 }, ...(grid && { grid }) }],
    contacts: { left: plate(0), right: plate(V) },
  };
}

// 4. A closed A ⇌ B of neutral isomers in one region, a dielectric between two pinned blocking
// plates: c_B/c_A = (cRef_B/cRef_A)·exp(−(μ°_B − μ°_A)/RT), the total held, φ linear.
export function isomers({ muA = 0, muB = -2000, kf = 10, cA = 1, cB = 0.5, L = 1e-6, V = 0.1 } = {}) {
  return {
    T: T298,
    species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }],
    materials: { film: { epsr: 10, species: { A: { D: 1e-9, mu0: muA, cRef: 1000 }, B: { D: 1e-9, mu0: muB, cRef: 1000 } } } },
    regions: [{ material: 'film', length: L, c0: { A: cA, B: cB } }],
    bulkReactions: [{ equation: 'A = B', kf: { film: kf } }],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V, phi: 'pinned', zeroCharge: 0 } },
  };
}

// The slice review's charged well (its N6): one cation over a fixed charge through lead | barrier
// | well | barrier | lead between two bulk contacts 0.2 V apart, the barriers B·RT higher in μ°.
// The well's level is 0.099980 V wherever the barriers dominate (B = 12 … 28, and 1.26.0).
export function chargedWell(B) {
  const RT = R * T298;
  const mat = (mu) => ({ epsr: 78, species: { 'X+': { D: 1e-9, mu0: mu, cRef: 1000 } } });
  const reg = (material) => ({ material, length: 1e-7, fixedCharge: -1 * F });
  const contact = (V) => ({ V, terminal: 'X+', phi: 'bulk', species: { 'X+': 'equilibrium' } });
  return { T: T298, species: [{ name: 'X+', z: 1 }], materials: { lead: mat(0), barrier: mat(B * RT) },
    regions: [reg('lead'), reg('barrier'), reg('lead'), reg('barrier'), reg('lead')], interfaces: Array(4).fill({ dipole: 0 }),
    contacts: { left: contact(0), right: contact(0.2) } };
}

export const all = () => ({ resistor: resistor(), diode: diode({ Va: 0.3 }), salt: salt(), isomers: isomers() });

// A constitutive law no feature of the library has, for a record-only extension in the tests:
// r = k·2·sinh(a/2) of an exchange's affinity a, passive and odd in a.
export const antiport = {
  name: 'antiport', arity: 1, scratch: 2, affinity: { input: 0, sign: 1 },
  value(p, x, s) {
    const e = Math.exp(x[0] / 2), r = p[0] * (e - 1 / e);
    s[0] = (p[0] * (e + 1 / e)) / 2;
    return r;
  },
  dual(p, X, out, [a, b]) {
    dual.scale(a, X[0], 0.5);
    dual.scale(b, a, -1);
    dual.exp(a, a);
    dual.exp(b, b);
    dual.subtract(a, a, b);
    return dual.scale(out, a, p[0]);
  },
};
// A source-free species with held ends and ideal ties. At the supplied
// electrostatic field its activity is affine in cumulative SG resistance.
export function seriesLevels(model, sol, name) {
  const { grid, materials, regions, species } = model.spec;
  const i = species.findIndex(sp => sp.name === name), z = species[i].z;
  let sum = 0;
  const resistance = [0];
  for (let k = 0; k < grid.segLength.length; k++) {
    const r = grid.segRegion[k];
    if (r >= 0) {
      const { D, mu0, cRef } = materials[regions[r].material];
      const phi = z * sol.phi[k] / model.VT;
      const d = z * (sol.phi[k + 1] - sol.phi[k]) / model.VT;
      const invB = d === 0 ? 1 : Math.expm1(d) / d;
      sum += grid.segLength[k] * Math.exp(mu0[i] / model.RT + phi) * invB / (D[i] * cRef[i]);
    }
    resistance.push(sum);
  }
  const eta = sol.mu[name], a = Math.exp(eta[0] / model.RT), b = Math.exp(eta.at(-1) / model.RT);
  return resistance.map(r => Math.log(a + (b - a) * r / sum));
}

// the settle review's N8: a dead end behind a barrier B RT high, stepped warm 0 → 0.1 V; Newton from
// the old state leaves the well where it was, which the cut identity refuses (it can't be solved in
// the slice)
export const deadEnd = (B) => {
  const RT = R * T298, mat = (m) => ({ epsr: 78, species: { 'X+': { D: 1e-9, mu0: m, cRef: 1000 } } });
  const reg = (material) => ({ material, length: 1e-7, fixedCharge: -1 * F, c0: { 'X+': 1 } });
  return { T: T298, species: [{ name: 'X+', z: 1 }], materials: { lead: mat(0), barrier: mat(B * RT) },
    regions: [reg('lead'), reg('barrier'), reg('lead')], interfaces: Array(2).fill({ dipole: 0 }),
    contacts: { left: { V: 0, terminal: 'X+', phi: 'bulk', species: { 'X+': 'equilibrium' } }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } } };
};
