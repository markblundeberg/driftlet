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
          id: `kinetics@${node}:${i}:${j}`, carries: 'species', secondLaw: 'driven', nu: [[`eta@${node}:${i}`, 1]], law,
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
  return bistableConversion(y0, (y, c, volume, out) => {
    out[0] = -volume * rate * (width * width - 3 * y * y) * c;
    return -volume * rate * (y * (width * width - y * y) - constant);
  });
}

// Retain the two close roots below the precision limit of the expanded cubic's constant.
export function factoredBistable(gap, side) {
  const lower = 0.25, upper = lower + gap, far = -0.5;
  const y0 = side < 0 ? lower : upper;
  const fixture = bistableConversion(y0, (y, c, volume, out) => {
    const a = y - lower, b = y - upper, d = y - far;
    out[0] = volume * c * ((a + b) * d + a * b);
    return volume * a * b * d;
  });
  return { ...fixture, y: y0, rootRadius: gap / 2, exact: -side * gap * (y0 - far) };
}

function bistableConversion(y0, kinetics) {
  const def = isomers({ V: 0, muB: 0, cA: 1 + y0, cB: 1 });
  def.bulkReactions = [];
  def.grid = { minCells: 10 };
  return {
    def,
    records(records, { grid }) {
      const law = {
        name: 'bistable conversion', arity: 1,
        value([volume], x, out) {
          const c = Math.exp(x[0] + Math.log(1000));
          return kinetics(c - 1, c, volume, out);
        },
      };
      records.push({ id: 'bistable', stores: [], holds: [], ties: [], unknowns: [],
        channels: Array.from(grid.vol, (volume, node) => ({
          id: `bistable@${node}`, carries: 'species', secondLaw: 'driven', nu: [[`eta@${node}:0`, -1], [`eta@${node}:1`, 1]],
          law, params: [volume], work: { by: 'drive', name: 'test bistability' }, inputs: [{ activities: [[`amount@${node}:0`, 1]] }],
        })),
      });
      return records;
    },
  };
}

// Exact coefficients for the width-1/2 cubic. Bisect the selected root with 96 fractional bits,
// since rounding the polynomial or using acos near its extremum would move the reference root.
export function nearBistableFold(distance, side) {
  const width = 0.5, rate = 20, fold = width / Math.sqrt(3);
  const y0 = fold * (1 + side * distance);
  const constant = y0 * (width * width - y0 * y0);
  const unit = 1n << 96n, unitSquared = unit * unit, quarter = unitSquared / 4n;
  const target = BigInt(constant * Number(unit)) * unitSquared;
  const at = y => y * (quarter - y * y) - target;
  const turn = BigInt(fold * Number(unit));
  let [lo, hi] = side < 0 ? [unit / 4n, turn] : [turn, unit / 3n];
  if (at(lo) * at(hi) >= 0n) throw new RangeError('the rounded cubic must bracket the selected root');
  const increasing = side < 0;
  while (hi - lo > 1n) {
    const mid = (lo + hi) / 2n;
    if ((at(mid) < 0n) === increasing) lo = mid;
    else hi = mid;
  }
  const exact = Number(BigInt(rate) * (quarter - 3n * lo * lo)) / Number(unitSquared);
  const y = Number(lo) / Number(unit);
  return { ...bistable(rate, width, y0), y, rootRadius: Math.abs(y - fold), exact, constant, rate };
}
