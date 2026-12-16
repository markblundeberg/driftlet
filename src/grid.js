// The 1D grid: graded cells per region, a doubled node at every region boundary. Copied from
// 1.26.0's src/grid.js (taperedCells, buildGrid; planar only), so that src lays out the same nodes
// as 1.x for the same definition, which the differential oracle compares node by node. Each
// region's run of nodes reaches from its left end to its right end; consecutive regions meet at
// two nodes with the same x, joined by a zero-length link (segRegion −1, segFace its face).
//
// Contract: buildGrid(regions, opts) returns { nNodes, x, nodeRegion, segLength, segRegion,
// segFace, vol, area, segArea, regionStart, regionEnd, fine, steps, length }, typed arrays (fine: places.fine, in device x; steps: the nodes either side of each of places.steps): vol each node's box
// (its length per unit area, planar), area A at each node and segArea each segment's (1, planar).
// It throws a RangeError naming the option that can't build a grid.
// applyGeometry(grid, geometry) gives it a cross-section A(x) (crossSection, 1.26's): area at the
// nodes, segArea each segment's length over ∫dx/A (so a flux D·segArea·Δc/h is exact for steady
// diffusion between its nodes; A at its middle where A vanishes at an end, a sphere's centre;
// a zero-length link A at its node), and vol each box's ∫A dx (m³; per metre for a cylinder).

// The defaults, here only: device.js and check() read them (check()'s grid twice as fine is
// twice these; written out in each, a change to one would refine another grid quietly).
export const DEFAULTS = Object.freeze({ ratio: 1.2, minCells: 8 });
// A region given no grid options at all: fine at its ends, coarse inside.
export const defaultSpacing = (length) => ({ hmin: length / 1000, hmax: length / 20 });
// Whether grid options give any (a field given as undefined is not given): `grid: {}` turned the
// default grading off, 8 uniform cells for 54 graded ones, unwarned (Astra's third pass).
export const gridGiven = (o) => o !== null && typeof o === 'object' && Object.values(o).some((v) => v !== undefined);
// Whether they give a ratio over 1 and nothing it could grow from: the default sizes then, at that ratio. (With minCells, or a ratio of 1,
// equal cells are what's asked for.)
export const unsized = (o) => o?.ratio > 1 && ['hmin', 'hmax', 'hLeft', 'hRight', 'minCells'].every((k) => o[k] === undefined);
// The regions argument of a regrid that cuts every cell f-fold: each region that isn't a wire (one cell; a
// host's inserted species diffuse on its grid, so it has one) at its own options' hmin, hmax, hLeft and hRight
// over f, the f-th root of its ratio and f times its minCells, or the default spacing's where no grid is given.
// def the definition, spec its normalised form (definition.js).
const defined = (o) => Object.fromEntries(Object.entries(o ?? {}).filter(([, v]) => v !== undefined));
export function finerGrid(def, spec, f) {
  const out = {};
  def.regions.forEach((reg, r) => {
    const mat = spec.materials[spec.regions[r].material];
    if (mat?.conductor && !mat.inserted) return;
    const g = { ...defined(def.grid), ...defined(reg.grid) };
    if ((!gridGiven(def.grid) && !gridGiven(reg.grid)) || unsized(g)) Object.assign(g, defaultSpacing(reg.length));
    const o = { ratio: f === 2 ? Math.sqrt(g.ratio ?? DEFAULTS.ratio) : Math.exp(Math.log(g.ratio ?? DEFAULTS.ratio) / f), minCells: f * (g.minCells ?? DEFAULTS.minCells) };
    for (const k of ['hmin', 'hmax', 'hLeft', 'hRight']) if (g[k] !== undefined) o[k] = g[k] / f;
    out[reg.name] = o;
  });
  return out;
}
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
    // length/hmin, and L/1e9 would build a billion cells)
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

// A region's cells, with a node at each edge of a window that holds a level in it (places, definition.js portPlaces): the
// potential has a corner there (a current in the gap, none under the pad), and with it inside a cell a resistor of two
// pads rectifies. A graded grid is as fine at places.fine as at the region's ends, each stretch between them
// laid out as a region is; any other edge cuts its cell in two. A step (a gate's end) is between two nodes a hair either side of it: on one node,
// its box half under the gate, a current past it is wrong by its cells' whole share of the drive.
const STEP = 1e-4;
function regionCells({ length, places }, options) {
  if (!places) return taperedCells(length, options);
  // (at a ratio of 1 nothing grows from hmin: the region's cells are all that size, and stay so)
  const { hmin, hLeft, hRight, minCells = DEFAULTS.minCells } = options, grows = !(options.ratio <= 1.001), ratio = grows ? options.ratio ?? DEFAULTS.ratio : DEFAULTS.ratio, cap = Math.min(options.hmax ?? length, length / minCells, grows ? Infinity : hmin ?? Infinity), graded = hmin < cap;
  const on = (list, e) => list.some((v) => Math.abs(v - e) <= places.tol), thin = places.layer > 0 ? 5 * (ratio - 1) * places.layer : Infinity;
  // A stiff pad draws through a strip of width ell. Keep an already aligned uniform grid exactly as written.
  // The end cells grow by h(x) ≤ h(0) + (ratio − 1)x. A short injector there may already be resolved.
  const spacing = (x) => Math.min(cap, (hLeft ?? hmin ?? cap) + (ratio - 1) * x, (hRight ?? hmin ?? cap) + (ratio - 1) * (length - x));
  const rates = places.rates.filter(({ x, ell, width }) => ell < Math.max(width, 4 * spacing(x)));
  if (!places.steps.length && !rates.length && !places.edges.length) return taperedCells(length, options);
  if (!places.steps.length && rates.length && !graded) {
    const cells = taperedCells(length, options), h = length / cells.length, aligned = (x) => Math.abs(x - h * Math.round(x / h)) <= places.tol;
    if (cells.every((v) => Math.abs(v - h) <= places.tol) && places.edges.every(aligned) && rates.every(({ x }) => aligned(x))) return cells;
  }
  const ends = [0, ...places.steps, ...(graded ? places.fine.filter((e) => !on(places.steps, e)) : []), length];
  // A seam in one continuous leak needs a node for separate drives, but no new layer.
  const seams = [], layers = rates.filter((a) => {
    if (!rates.some((b) => a.end !== b.end && Math.abs(a.x - b.x) <= places.tol && a.i === b.i && a.ell === b.ell && a.level === b.level)) return true;
    seams.push(a.x);
    return false;
  });
  for (const { x } of layers) if (!on(ends, x)) ends.push(x);
  ends.sort((a, b) => a - b);
  // With only a cell count given, let the strip open out faster into the coarse interior.
  const x = [0], growth = layers.length ? Math.min(ratio, DEFAULTS.ratio) : ratio;
  const strip = layers.length && !hmin && !hLeft && !hRight && (!options.ratio || !grows) ? 1.35 : growth;
  const corner = (e) => on(places.fine, e) || on(places.steps, e);
  const size = (e, side) => {
    let h = on(places.steps, e) ? Math.min(thin, hmin ?? cap) : on(places.fine, e) ? hmin ?? cap : spacing(e);
    for (const { x, ell, end } of layers) if (end === side && Math.abs(x - e) <= places.tol) h = Math.min(h, Math.max(10 * places.tol, 0.5 * (growth - 1) * ell));
    return h;
  };
  for (let p = 1; p < ends.length; p++) {
    // cap enforces minCells region-wide. A short gap between held levels still needs its own cells.
    const few = graded ? Math.min(minCells, DEFAULTS.minCells) : 2;
    const own = { hmin, hmax: cap, ratio: strip, minCells: corner(ends[p - 1]) || corner(ends[p]) ? few : 1, hLeft: p === 1 ? hLeft : size(ends[p - 1], 0), hRight: p === ends.length - 1 ? hRight : size(ends[p], 1) };
    for (const h of taperedCells(ends[p] - ends[p - 1], own)) x.push(x[x.length - 1] + h);
    x[x.length - 1] = ends[p];
  }
  const kept = new Set(ends), at = (e) => {
    let k = 0;
    while (k < x.length - 2 && x[k + 1] <= e) k++;
    const h = x[k + 1] - x[k], near = e - x[k] <= h / 2 ? k : k + 1, d = Math.abs(e - x[near]);
    if (d <= places.tol) { kept.add(x[near]); return near; }
    kept.add(e);
    // (a node a hundredth of a cell off is moved there, which leaves no sliver of a cell)
    if (d <= 1e-2 * h && !kept.has(x[near])) { x[near] = e; return near; }
    x.splice(k + 1, 0, e);
    return k + 1;
  };
  for (const e of places.edges) at(e);
  for (const e of seams) at(e);
  for (const e of places.steps) {
    const k = at(e), d = Math.max(10 * places.tol, STEP * Math.min(x[k] - x[k - 1], x[k + 1] - x[k]));
    x.splice(k, 1, x[k] - d, ...(on(places.edges, e) ? [x[k]] : []), x[k] + d);
  }
  return x.slice(1).map((v, k) => v - x[k]);
}

// { words, regrid }: the sentence that gives a node's region cells of `to` metres there, and the same as dev.regrid takes it: the option that sets them, hmin (or the end's own
// hLeft, hRight) at a region's end and hmax inside it, both where `to` is shorter than the region's finest; and,
// where no grid is given, the default's other one beside it, since a grid given with one option alone loses the default
// spacing. The sentence before it names the region. def: the definition, spec: its normalised form. whole: every cell of the region that
// long is too long, not the one node's.
const asRegrid = (reg, set) => ({ regions: { [reg.name]: { ...defined(reg.grid), ...set } } });
export function cutCells(def, { grid }, node, to, whole = false) {
  const r = grid.nodeRegion[node], a = grid.regionStart[r], b = grid.regionEnd[r];
  let least = Infinity;
  for (let g = a; g < b; g++) least = Math.min(least, grid.segLength[g]);
  // (the region's ends, and the places inside it laid as fine as they are: regionCells)
  const reg = def.regions[r], ends = [grid.x[a], ...grid.fine.filter((x) => x > grid.x[a] && x < grid.x[b]), grid.x[b]], reach = Math.max(node > a ? grid.segLength[node - 1] : 0, node < b ? grid.segLength[node] : 0), inner = ends.slice(1, -1).some((x) => Math.abs(x - grid.x[node]) < reach);
  const own = { ...def.grid, ...reg.grid }, region = `region '${reg.name}'`, value = Number(to.toPrecision(2)), middle = whole || (node > a && node < b && !inner);
  // (inside, but beside an end: a layer there, which cells that grow from the end cut without cutting the whole region)
  const near = ends.reduce((m, x) => Math.min(m, Math.abs(x - grid.x[node])), Infinity);
  if (middle && !whole && near < 0.05 * def.regions[r].length && value < least) {
    const d = defaultSpacing(reg.length), hmin = Number((to / 2).toPrecision(2)), hmax = Number(d.hmax.toPrecision(2)), ratio = Number((1 + Math.min(0.3, Math.max(0.03, to / (2 * near)))).toPrecision(3)), given = gridGiven(own) && !unsized(own);
    return { words: given ? `Set hmin: ${hmin}, ratio: ${ratio} in the grid of ${region}` : `Give ${region} grid: { hmin: ${hmin}, hmax: ${hmax}, ratio: ${ratio} }`, regrid: asRegrid(reg, { hmin, ...(!given && { hmax }), ratio }) };
  }
  if (!gridGiven(own) || unsized(own)) {
    const d = defaultSpacing(reg.length), few = (v) => Number(v.toPrecision(2)), hmin = middle ? few(Math.min(d.hmin, value)) : value, hmax = middle ? value : few(d.hmax);
    return { words: `Give ${region} grid: { hmin: ${hmin}, hmax: ${hmax} }`, regrid: asRegrid(reg, { hmin, hmax }) };
  }
  const end = node === a && own.hLeft !== undefined ? 'hLeft' : node === b && own.hRight !== undefined ? 'hRight' : 'hmin', keys = !middle ? [end] : value < least ? ['hmin', 'hmax'] : ['hmax'];
  return { words: `Set ${keys.join(' and ')}: ${value} in the grid of ${region}`, regrid: asRegrid(reg, Object.fromEntries(keys.map((k) => [k, value]))) };
}

// The same for cells that grow too fast away from a wall: a quarter of the growth (their first cell keeps its part of the error).
export function growSlower(def, { grid }, node) {
  const reg = def.regions[grid.nodeRegion[node]], own = { ...def.grid, ...reg.grid }, ratio = Number((1 + ((own.ratio ?? DEFAULTS.ratio) - 1) / 4).toPrecision(3)), d = defaultSpacing(reg.length), [hmin, hmax] = [d.hmin, d.hmax].map((v) => Number(v.toPrecision(2)));
  return gridGiven(own) ? { words: `Set ratio: ${ratio} in the grid of region '${reg.name}'`, regrid: asRegrid(reg, { ratio }) } : { words: `Give region '${reg.name}' grid: { hmin: ${hmin}, hmax: ${hmax}, ratio: ${ratio} }`, regrid: asRegrid(reg, { hmin, hmax, ratio }) };
}

/**
 * Build the device grid.
 * @param {{length: number, grid?: object, cells?: number[]}[]} regions in order, left to right
 * @param {object} [opts] defaults for every region: { hmin, hmax, ratio, minCells }
 */
export function buildGrid(regions, opts = {}) {
  if (!Array.isArray(regions) || regions.length === 0) throw new Error('grid needs at least one region');
  // (a field given as undefined is not given: set({ grid: { minCells: undefined } }) would take the
  // default's place with undefined, and the cell count come out NaN, a TypeError)
  const given = (o) => Object.fromEntries(Object.entries(o ?? {}).filter(([, v]) => v !== undefined));
  // A grid far past any demo's (most often a length given in µm as if in m) would only exhaust
  // memory: refuse it before building it. Each region needs at least length/hmax cells.
  // Each option a positive number (NaN would reach the guard below as a cell count of NaN, and its
  // message fail with a TypeError of its own).
  regions.forEach((reg, r) => {
    for (const [k, v] of Object.entries({ ...given(opts), ...given(reg.grid) })) {
      if (typeof v !== 'number' || !(v > 0) || v === Infinity) throw new RangeError(`${reg.grid?.[k] !== undefined ? `regions[${r}].grid.` : ''}${k} must be a positive number${k === 'minCells' ? ' of cells' : k === 'ratio' ? ' (≥ 1)' : ' of metres'}, got ${typeof v === 'number' ? v : JSON.stringify(v)}`);
    }
  });
  // (hmin above hmax, swapped, is refused, not built into a grid of thousands of nodes)
  regions.forEach((reg, r) => {
    const g = { ...given(opts), ...given(reg.grid) };
    if (g.hmin !== undefined && g.hmax !== undefined && g.hmin > g.hmax) throw new RangeError(`${reg.grid?.hmin !== undefined || reg.grid?.hmax !== undefined ? `regions[${r}].grid: ` : ''}hmin ${g.hmin} m is above hmax ${g.hmax} m: hmin is the finest cell (at a face or a wall) and hmax the coarsest, so hmin ≤ hmax (swapped?)`);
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

  const perRegion = regions.map((reg) => reg.cells ?? regionCells(reg, { ...given(opts), ...given(reg.grid) }));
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
    area: new Float64Array(nNodes).fill(1),
    segArea: new Float64Array(nSeg).fill(1),
    regionStart,
    regionEnd,
    fine: regions.flatMap((reg, r) => (reg.places?.fine ?? []).map((at) => x[regionStart[r]] + at)),
    steps: regions.flatMap((reg, r) => (reg.places?.steps ?? []).map((at) => { const to = x[regionStart[r]] + at; let i = regionStart[r]; while (x[i + 1] < to - reg.places.tol) i++; return [i, x[i + 1] > to + reg.places.tol ? i + 1 : i + 2]; })),
    length: x0,
  };
}

// The cross-section A(x) (m²), for a device that isn't planar (1.26's src/grid.js): the conservation
// laws hold for the totals through it, flux × A, and a box holds ∫A dx. A planar device has A = 1
// everywhere, and its currents read as densities.
//   spherical: A = 4π r², cylindrical: A = 2π r (per metre of length), r = r0 + x;
//   a profile: A(x) piecewise linear through the points given, constant beyond them.
// ∫A dx and ∫dx/A over [a, b] are written in the shell's thickness h = b − a and inner radius r,
// the differences of cubes, squares and reciprocals cancelled: a thin shell far from the centre
// comes out of round-off (differenced, a nm shell at 1e6 m would be 37% off, one at 1e16 m of no volume).
export function crossSection(geometry) {
  const { type } = geometry;
  if (type === 'spherical' || type === 'cylindrical') {
    const r0 = geometry.r0, sph = type === 'spherical';
    return {
      at: (x) => (sph ? 4 * Math.PI * (r0 + x) * (r0 + x) : 2 * Math.PI * (r0 + x)),
      integral: (a, b) => {
        const r = r0 + a, h = b - a;
        return sph ? 4 * Math.PI * h * (r * r + r * h + (h * h) / 3) : Math.PI * h * (2 * r + h);
      },
      resistance: (a, b) => {
        const r = r0 + a, h = b - a;
        return sph ? h / (4 * Math.PI * r * (r0 + b)) : Math.log1p(h / r) / (2 * Math.PI);
      },
    };
  }
  const xs = geometry.x, vs = geometry.values, last = xs.length - 1;
  const at = (x) => {
    if (x <= xs[0]) return vs[0];
    if (x >= xs[last]) return vs[last];
    let k = 0;
    while (xs[k + 1] < x) k++;
    return vs[k] + ((vs[k + 1] - vs[k]) * (x - xs[k])) / (xs[k + 1] - xs[k]);
  };
  // over [a, b], split at the profile's points, where A is linear on each piece
  const pieces = (a, b, f) => {
    let s = 0, lo = a;
    for (const xk of [...Array.from(xs).filter((v) => v > a && v < b), b]) {
      s += f(lo, xk, at(lo), at(xk));
      lo = xk;
    }
    return s;
  };
  return {
    at,
    integral: (a, b) => pieces(a, b, (p, q, A1, A2) => ((A1 + A2) / 2) * (q - p)),
    resistance: (a, b) => pieces(a, b, (p, q, A1, A2) => {
      const d = A2 - A1, m = (A1 + A2) / 2;
      return Math.abs(d) < 1e-6 * m ? (q - p) / m : ((q - p) * Math.log(A2 / A1)) / d;
    }),
  };
}

export function applyGeometry(grid, geometry) {
  const { nNodes, x, segLength } = grid;
  if (!geometry || geometry.type === 'planar') return grid;
  const A = crossSection(geometry);
  for (let g = 0; g < nNodes; g++) grid.area[g] = A.at(x[g]);
  for (let s = 0; s < nNodes - 1; s++) {
    const h = segLength[s];
    if (h === 0) grid.segArea[s] = grid.area[s];
    else if (grid.area[s] > 0 && grid.area[s + 1] > 0) grid.segArea[s] = h / A.resistance(x[s], x[s + 1]);
    else grid.segArea[s] = A.at(x[s] + h / 2);
  }
  for (let g = 0; g < nNodes; g++) {
    // (a box ends at a region's end: the doubled node's box is its own region's side alone)
    const lo = g > 0 && segLength[g - 1] > 0 ? x[g] - segLength[g - 1] / 2 : x[g], hi = g < nNodes - 1 && segLength[g] > 0 ? x[g] + segLength[g] / 2 : x[g];
    grid.vol[g] = hi > lo ? A.integral(lo, hi) : 0;
  }
  return grid;
}
