// Recombination's devices (test2/recombination.test.js, the thyristor's), as 1.x definitions.
import { AVOGADRO, FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';

const RT = GAS_CONSTANT * 300;
export const cm6 = (x) => x * 1e-12 * AVOGADRO ** 2, cm3 = (x) => x * 1e-6 * AVOGADRO; // (per particle → per mol)
export const ni2 = fx.ni2(), ni = Math.sqrt(ni2);
export const carriers = [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }];

// A uniform slab between a capacitive plate (its charge stays 0: the slab is neutral and closed)
// and a blocked face, an excess d of both carriers at the start.
export function slab({ ND = fx.perCm3(1e16), d = 0, L = 1e-6, reactions, reversed = false } = {}) {
  const n0 = ND / 2 + Math.sqrt((ND * ND) / 4 + ni2), p0 = ni2 / n0;
  const species = reversed ? [...carriers].reverse() : carriers;
  return {
    n0, p0,
    def: { T: 300, species, materials: { Si: fx.silicon() }, bulkReactions: reactions,
      regions: [{ material: 'Si', length: L, fixedCharge: ND * F, c0: { 'e-': n0 + d, 'h+': p0 + d } }],
      contacts: { left: { V: 0, phi: { type: 'capacitive', C: 0.1 }, zeroCharge: 0 }, right: { V: 0, phi: 'neutral' } } },
  };
}
export const rx = {
  srh: (o = { tauN: 1e-6, tauP: 2e-6 }) => ({ equation: 'e- + h+ = 0', srh: { Si: o } }),
  auger: (Cn = cm6(2.8e-31), Cp = cm6(9.9e-32)) => ({ equation: 'e- + h+ = 0', auger: { Si: { Cn, Cp } } }),
  radiative: (B = cm3(1e-14)) => ({ equation: 'e- + h+ = 0', kf: { Si: B } }),
};

// 1.x's trap(): two immobile states (D = 0), filled by e- + X0 = X- and emptied by X- + h+ = X0 at
// k_n = 1/(τ_n N_t), k_p = 1/(τ_p N_t), the filled state's μ° an electron's μ at n1 above the empty
// one's. In steady state it recombines at the srh law's rate exactly; its charge (Poisson's, which
// the law leaves out) moves the current by O(N_t/N).
export function trapped(def, { Nt, tauN, tauP, doping }) {
  const d = structuredClone(def);
  d.species = [...d.species, { name: 'X0', z: 0 }, { name: 'X-', z: -1 }];
  d.materials.Si.species.X0 = { D: 0, mu0: 0, cRef: Nt };
  d.materials.Si.species['X-'] = { D: 0, mu0: d.materials.Si.species['e-'].mu0 + RT * Math.log(ni / fx.si.Nc), cRef: Nt };
  d.regions.forEach((reg, k) => {
    const n = doping[k] > 0 ? doping[k] : ni2 / -doping[k];
    reg.c0 = { ...reg.c0, X0: (Nt * ni) / (n + ni), 'X-': (Nt * n) / (n + ni) };
  });
  d.bulkReactions = [{ equation: 'e- + X0 = X-', kf: { Si: 1 / (tauN * Nt) } }, { equation: 'X- + h+ = X0', kf: { Si: 1 / (tauP * Nt) } }];
  return d;
}
