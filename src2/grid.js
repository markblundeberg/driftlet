// The 1D grid: graded cells per region, a doubled node at every region boundary. Copied from
// 1.26.0's src/grid.js (taperedCells, buildGrid; planar only), so that src2 lays out the same nodes
// as 1.x for the same definition, which the differential oracle compares node by node. Each
// region's run of nodes reaches from its left end to its right end; consecutive regions meet at
// two nodes with the same x, joined by a zero-length link (segRegion −1, segFace its face).
//
// Contract: buildGrid(regions, opts) returns { nNodes, x, nodeRegion, segLength, segRegion,
// segFace, vol, regionStart, regionEnd, length }, typed arrays, vol the box length per unit area.
// It throws a RangeError naming the option that can't build a grid.

// The defaults, here only: device.js and check() read them (check()'s grid twice as fine is
// twice these; written out in each, a change to one would refine another grid quietly).
export const DEFAULTS = Object.freeze({ ratio: 1.2, minCells: 8 });
// A region given no grid options at all: fine at its ends, coarse inside.
export const defaultSpacing = (length) => ({ hmin: length / 1000, hmax: length / 20 });
// Whether grid options give any (a field given as undefined is not given): `grid: {}` turned the
// default grading off, 8 uniform cells for 54 graded ones, unwarned (Astra's third pass).
export const gridGiven = (o) => o !== null && typeof o === 'object' && Object.values(o).some((v) => v !== undefined);
const MAX_CELLS = 1e6; // a live demo's grid has hundreds to thousands

/**
 * Cell widths for one region: fine at both ends, growing toward the middle.
 * @param {number} length m
 * @param {import('./types.js').GridOptions} [opts]
 * @returns {number[]} widths summing to `length`
 */
export function taperedCells(length, { hmin, hmax, ratio = DEFAULTS.ratio, minCells = DEFAULTS.minCells, hLeft, hRight } = {}) {
  if (!(length > 0)) throw new RangeError(`region length must be > 0, got ${length}`);
  if (!(ratio >= 1)) throw new RangeError(`grid ratio must be ≥ 1, got ${ratio}`);
  if (!(minCells >= 1)) throw new RangeError(`grid minCells must be ≥ 1, got ${minCells}`); // (0 gave one cell of NaN volume, accepted)
  const cap = Math.min(hmax ?? length / minCells, length / minCells);
  let hl = Math.min(hLeft ?? hmin ?? cap, cap);
  let hr = Math.min(hRight ?? hmin ?? cap, cap);
  if (!(hl > 0 && hr > 0)) throw new RangeError('grid spacing must be > 0');

  const left = [], right = [];
  let sum = 0;
  // The tolerance stops round-off in the running sum from adding a sliver cell.
  while (sum < length * (1 - 1e-12)) {
    // (the guard in buildGrid counts length/hmax; at ratio 1 from a tiny hmin the count is
    // length/hmin, and L/1e9 would have built a billion cells: Fable's review)
    if (left.length + right.length >= MAX_CELLS) throw new RangeError(`more than ${MAX_CELLS.toExponential(0)} cells in a region ${length} m long from hmin ${Math.min(hl, hr).toExponential(1)} m at ratio ${ratio}: raise hmin or the ratio`);
    if (hl <= hr) {
      left.push(hl);
      sum += hl;
      hl = Math.min(hl * ratio, cap);
    } else {
      right.push(hr);
      sum += hr;
      hr = Math.min(hr * ratio, cap);
    }
  }
  const cells = left.concat(right.reverse());
  const scale = length / sum;
  for (let k = 0; k < cells.length; k++) cells[k] *= scale;
  return cells;
}

/**
 * Build the device grid.
 * @param {{length: number, grid?: object, cells?: number[]}[]} regions in order, left to right
 * @param {object} [opts] defaults for every region: { hmin, hmax, ratio, minCells }
 */
export function buildGrid(regions, opts = {}) {
  if (!Array.isArray(regions) || regions.length === 0) throw new Error('grid needs at least one region');
  // (a field given as undefined is not given: set({ grid: { minCells: undefined } }) took the
  // default's place with undefined, and the cell count came out NaN, a TypeError)
  const given = (o) => Object.fromEntries(Object.entries(o ?? {}).filter(([, v]) => v !== undefined));
  // A grid far past any demo's (most often a length given in µm as if in m) would only exhaust
  // memory: refuse it before building it. Each region needs at least length/hmax cells.
  // Each option a positive number (NaN reached the guard below as a cell count of NaN, and its
  // message failed with a TypeError of its own; a smell review's helper).
  regions.forEach((reg, r) => {
    for (const [k, v] of Object.entries({ ...given(opts), ...given(reg.grid) })) {
      if (typeof v !== 'number' || !(v > 0) || v === Infinity) throw new RangeError(`${reg.grid?.[k] !== undefined ? `regions[${r}].grid.` : ''}${k} must be a positive number${k === 'minCells' ? ' of cells' : k === 'ratio' ? ' (≥ 1)' : ' of metres'}, got ${typeof v === 'number' ? v : JSON.stringify(v)}`);
    }
  });
  const least = regions.map((reg) => {
    const g = { ...DEFAULTS, ...given(opts), ...given(reg.grid) };
    return reg.cells ? reg.cells.length : reg.length / Math.min(g.hmax ?? Infinity, reg.length / g.minCells);
  });
  const total = least.reduce((s, n) => s + n, 0);
  if (!(total <= MAX_CELLS)) {
    const r = least.indexOf(Math.max(...least)), g = { ...given(opts), ...given(regions[r].grid) };
    throw new RangeError(`at least ${total.toExponential(1)} cells, past the ${MAX_CELLS.toExponential(0)} a device may have: ${regions[r].name ?? `region ${r}`} is ${regions[r].length} m long at hmax ${g.hmax ?? '(none)'} m. Lengths are in metres (units.um(1) is 1e-6): check them, or raise hmax`);
  }

  const perRegion = regions.map((reg) => reg.cells ?? taperedCells(reg.length, { ...given(opts), ...given(reg.grid) }));
  const nNodes = perRegion.reduce((s, cells) => s + cells.length + 1, 0);
  const nSeg = nNodes - 1;

  const x = new Float64Array(nNodes);
  const nodeRegion = new Int32Array(nNodes);
  const segLength = new Float64Array(nSeg);
  const segRegion = new Int32Array(nSeg); // −1 for a link across a region boundary
  const segFace = new Int32Array(nSeg); // face index for links, −1 otherwise
  const vol = new Float64Array(nNodes); // box volume per unit area
  const regionStart = new Int32Array(regions.length);
  const regionEnd = new Int32Array(regions.length); // inclusive

  let node = 0, x0 = 0;
  for (let r = 0; r < regions.length; r++) {
    const cells = perRegion[r];
    regionStart[r] = node;
    let xi = x0;
    for (let k = 0; k <= cells.length; k++) {
      x[node] = xi;
      nodeRegion[node] = r;
      if (k < cells.length) {
        segLength[node] = cells[k];
        segRegion[node] = r;
        segFace[node] = -1;
        vol[node] += cells[k] / 2;
        vol[node + 1] += cells[k] / 2;
        xi += cells[k];
        node++;
      }
    }
    // Pin the region's right end exactly, so the doubled node's x matches bit-for-bit.
    x0 += regions[r].length;
    x[node] = x0;
    regionEnd[r] = node;
    if (r < regions.length - 1) {
      segLength[node] = 0;
      segRegion[node] = -1;
      segFace[node] = r;
      node++;
    }
  }

  return {
    nNodes,
    x,
    nodeRegion,
    segLength,
    segRegion,
    segFace,
    vol,
    regionStart,
    regionEnd,
    length: x0,
  };
}
