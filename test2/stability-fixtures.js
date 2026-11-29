// Slice and review devices with analytic rates or independently measurable ring-down.
import { FARADAY as F } from '../src2/constants.js';
import { isomers, ohmic, perCm3, silicon } from './slice-fixtures.js';

export function mos(Vg = 0.8) {
  return {
    T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: { Si: silicon(), ox: { epsr: 3.9, species: {} } },
    regions: [
      { material: 'Si', length: 2e-6, fixedCharge: -perCm3(1e16) * F },
      { material: 'ox', length: 1e-8, grid: { minCells: 8 } },
    ],
    interfaces: [{ dipole: 0 }],
    contacts: { left: ohmic(0), right: { V: Vg, phi: 'pinned', zeroCharge: 0 } },
  };
}

export function openBase() {
  const layer = (N, length) => ({ material: 'Si', length, fixedCharge: perCm3(N) * F });
  return {
    T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: { Si: silicon() }, regions: [layer(1e18, 5e-7), layer(-1e17, 2e-7), layer(1e16, 1e-6)],
    contacts: { left: ohmic(0), right: ohmic(0) },
  };
}

// Independent per-species ODEs with the same spatial diffusion coefficient. Stoichiometric
// columns are supplied explicitly, so the test can place near degeneracies and Hopf pairs.
export function linearChemistry(matrix, { diffusivity = 1e-9, cells = 8 } = {}) {
  const def = isomers({ V: 0, muB: 0 });
  const names = matrix.map((_, i) => 'ABCD'[i]);
  def.species = names.map((name) => ({ name, z: 0 }));
  def.materials.film.species = Object.fromEntries(names.map((name) => [name, { D: diffusivity, mu0: 0, cRef: 1000 }]));
  def.regions[0].c0 = Object.fromEntries(names.map((name) => [name, 1]));
  def.bulkReactions = [];
  def.grid = { minCells: cells };
  return {
    def,
    records(records, { grid }) {
      const law = {
        name: 'affine concentration kinetics', arity: 1,
        value([volume, slope], x, out) {
          const concentration = Math.exp(x[0] + Math.log(1000));
          out[0] = volume * slope * concentration;
          return volume * slope * (concentration - 1);
        },
      };
      records.push({ id: 'kinetics', stores: [], holds: [], ties: [], unknowns: [],
        channels: Array.from(grid.vol, (volume, node) => matrix.flatMap((columns, i) => columns.flatMap((slope, j) => slope === 0 ? [] : [{
          id: `kinetics@${node}:${i}:${j}`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${node}:${i}`, 1]], law,
          params: [volume, slope], work: { by: 'drive', name: 'test source' },
          inputs: [{ activities: [[`amount@${node}:${j}`, 1]] }],
        }]))).flat(),
      });
      return records;
    },
  };
}

export function bistable(rate, width, y0 = 0) {
  const constant = y0 * (width * width - y0 * y0);
  const def = isomers({ V: 0, muB: 0, cA: 1 + y0, cB: 1 });
  def.bulkReactions = [];
  def.grid = { minCells: 10 };
  return {
    def,
    records(records, { grid }) {
      const law = {
        name: 'bistable conversion', arity: 1,
        value([volume], x, out) {
          const c = Math.exp(x[0] + Math.log(1000)), y = c - 1;
          out[0] = -volume * rate * (width * width - 3 * y * y) * c;
          return -volume * rate * (y * (width * width - y * y) - constant);
        },
      };
      records.push({ id: 'bistable', stores: [], holds: [], ties: [], unknowns: [],
        channels: Array.from(grid.vol, (volume, node) => ({
          id: `bistable@${node}`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${node}:0`, -1], [`eta@${node}:1`, 1]],
          law, params: [volume], work: { by: 'drive', name: 'test bistability' }, inputs: [{ activities: [[`amount@${node}:0`, 1]] }],
        })),
      });
      return records;
    },
  };
}
