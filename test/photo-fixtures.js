// A semiconductor under water, its minority carrier made or used at the face: water between a platinum
// counter electrode and a lit p-type oxide (Cu₂O's gap and edge), as a page wrote it. Its face injects electrons into
// a layer depleted of them, the case a step in densities is for (steady.js densityStep).
import { compile, units } from '../src/index.js';
import { aqueous, metal, ohmic, solarPhotonFlux } from '../src/kit.js';

export const T = 298.15;
const Nc = units.perCm3(1e19);
// couple 'oxygen': the counter electrode evolves O₂ at 1.23 V; 'hydrogen': it is a hydrogen electrode, so at V = 0 the dark device is at equilibrium
export function photocathode({ eg = 2.1, edge = -1.1, doping = 1e17, depth = 100e-9, tau = 1e-8, kw = 100, kr = 1e5, couple = 'oxygen', bias = 0 } = {}) {
  const halfH2O = -118565, acid = { 'H+': 1000, 'ClO4-': 1000 };
  return compile({
    T,
    library: [aqueous(['H+', 'ClO4-'], { epsr: 0 }), metal('Pt')],
    species: [{ name: 'h+', z: 1 }],
    materials: { oxide: { epsr: 20, species: { 'e-': { D: 1e-5, mu0: 0, cRef: Nc, band: 'conduction' }, 'h+': { D: 2.5e-6, mu0: units.eV(eg), cRef: Nc, band: 'valence' } } } },
    regions: [
      { name: 'counter', material: 'Pt', length: 1e-6 },
      { name: 'water', material: 'water', length: 10e-6, c0: acid, grid: { hmin: 0.5e-6, hmax: 1e-6 } },
      { name: 'oxide', material: 'oxide', length: 2e-6, acceptors: units.perCm3(doping), grid: { hmin: 0.25e-9, hmax: 25e-9 } },
    ],
    interfaces: {
      'counter|water': { phi: 'uncharged', reactions: [couple === 'oxygen' ? { equation: 'H+ + quarterO2 + e- = halfH2O', fixed: { quarterO2: 0, halfH2O }, k0: 1e-5, alpha: 0.5 } : { equation: 'H+ + e- = halfH2', fixed: { halfH2: 0 }, k0: 1e-4, alpha: 0.5 }] },
      'water|oxide': { dipole: edge, capacitance: { C: 0.2 }, diffuse: { epsr: 78.4 }, reactions: [{ equation: 'e- + H+ = halfH2', fixed: { halfH2: 0 }, k0: kw, alpha: 0 }, { equation: 'e- + h+ = 0', k0: kr, alpha: 0 }] },
    },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ V: -bias }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { oxide: { tauN: tau, tauP: tau } } }],
    light: { sun: { material: 'oxide', flux: solarPhotonFlux(eg), alpha: 1 / depth } },
  });
}
