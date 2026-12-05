// demos/bistable.html's electrode: Hg behind its source and series resistance, an inner layer
// (C 0.17 F/m², zero charge at −0.19 V) and an ideal Gouy–Chapman layer on an electroneutral (ε = 0)
// stagnant layer of 20 µm, peroxodisulfate reduced at the face (k0 2.5e-9 m/s, α 0.125); its current-
// voltage curve folds behind R (two stable branches, an unstable middle one, Hopf points).
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { ohmic, bath, half, WATER_EPSR } from '../src2/kit.js';

const T = 298.15, RT = GAS_CONSTANT * T;
const ions = { 'Na+': [1, 1.334e-9, -261905], 'F-': [-1, 1.475e-9, -278790], 'S2O82-': [-2, 1.145e-9, -1114900], 'SO42-': [-2, 1.065e-9, -744530] };
const names = Object.keys(ions), bulk = { 'Na+': 3.00004, 'F-': 1, 'S2O82-': 1, 'SO42-': 2e-5 }, L = 20e-6;
export const electrodeDefinition = () => ({
  T,
  library: [{ species: [{ name: 'e-', z: -1 }, ...names.map((n) => ({ name: n, z: ions[n][0], cRef: 1000 }))], materials: { Hg: { conductor: { species: 'e-', conductivity: 1.04e6 } }, water: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: ions[n][1], mu0: ions[n][2] }])) } } }],
  regions: [{ name: 'Hg', material: 'Hg', length: 1e-6 }, { name: 'stagnant layer', material: 'water', length: L, c0: bulk }],
  interfaces: { 'Hg|stagnant layer': { capacitance: { C: 0.17, zeroCharge: -0.19 }, diffuse: { epsr: WATER_EPSR }, reactions: [{ ...half('S2O82- + 2 e- = 2 SO42-'), k0: 2.5e-9, alpha: 0.125 }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(bulk, { reference: 'F-', V: 0, offset: -(ions['F-'][2] + RT * Math.log(1e-3)) / FARADAY }) },
  grid: { hmin: 100e-9, hmax: L / 30, ratio: 1.2 },
});
export const electrode = () => compile(electrodeDefinition());
