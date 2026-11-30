// A blocking salt cell for the diffuse layer's tests (test2/diffuse.test.js): bath | salt | a
// capacitive face C_s that every ion is blocked at | salt | bath, at 25 °C. Analytic: the salt
// strictly neutral (ε = 0), each side's diffuse layer the face's isotherm of ε = 78.3. Resolved: the
// salt itself ε = 78.3, its diffuse layers on the grid. Each bath holds every ion at
// V + (RT/zF)·ln(c/c_ref) (μ° = 0), so its terminal voltage is its φ.
import { GAS_CONSTANT, FARADAY as F } from '../src2/constants.js';

export const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
// ions: [name, z, concentration (mol/m³)], neutral together
export const NACL = (c = 10) => [['Na+', 1, c], ['Cl-', -1, c]];
export const CACL2 = (c = 10) => [['Ca2+', 2, c], ['Cl-', -1, 2 * c]];

// inner: the face's inner planes (definition.js membraneFace), e.g. { right: { C: 0.8, adsorbates: { 'Cl-': { mu0, sites, g, k } } } }
export function saltCell({ ions = NACL(), Cs = 0.2, V = 0.1, analytic = true, grid = { hmin: 5e-9, hmax: 1e-7 }, L = 1e-6, epsr = 78.3, reversed = false, inner } = {}) {
  const list = reversed ? [...ions].reverse() : ions;
  const species = list.map(([name, z]) => ({ name, z, cRef: 1000 }));
  const c0 = Object.fromEntries(list.map(([name, , c]) => [name, c]));
  const bath = (drive) => ({
    ...drive, terminal: 'Cl-', phi: 'bulk',
    species: Object.fromEntries(list.map(([name, z, c]) => [name, z === 0 ? { type: 'equilibrium', mu: RT * Math.log(c / 1000) } : { type: 'equilibrium', offset: (VT / z) * Math.log(c / 1000) }])),
  });
  return {
    T, species,
    materials: { salt: { epsr: analytic ? 0 : epsr, species: Object.fromEntries(list.map(([name]) => [name, { D: 1e-9, mu0: 0 }])) } },
    regions: [{ name: 'a', material: 'salt', length: L, c0, grid }, { name: 'b', material: 'salt', length: L, c0, grid }],
    interfaces: [{ phi: { type: 'capacitive', C: Cs }, ...(analytic && { diffuse: { epsr } }), ...(inner && { inner }), species: Object.fromEntries(list.map(([name]) => [name, 'blocked'])) }],
    contacts: { left: bath({ V: 0 }), right: bath({ V }) },
  };
}
