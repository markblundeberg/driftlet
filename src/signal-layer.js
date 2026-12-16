// The layers of charge a small signal drives at the ends of a region, and what the grid makes of them. A state's own
// cautions (conditions.js grid.debye) read the charge it holds; a plate at its zero of charge holds none, and its
// capacitance is all in the response.
//
// CONTRACT
//
// layerElastance(cells) → { grid, exact }: the elastance (V per C) a linear layer shows at its wall, its far end held.
// cells, from the far end to the wall: { h (m), eps (ε·A, F·m), near, far (dq/dφ of the half-box at the cell's wall side
// and far side, F), across (its dq/dφ per length there, F/m, at far and near: [far, near]) }. grid: the box scheme's
// (each half-box at its node's φ, the field between them uniform); exact: φ″ = κ²φ, κ² falling or rising as an
// exponential across each cell.
// signalLayers(model, ws) → [{ region, node, cell, debye, grid, exact, stores }], an entry per end of each region that
// screens on the grid (ε > 0, mobile ions or carriers): its wall node, cell and Debye length there, the elastances from
// the middle of the region to that end, and the charged stores between.
// layerCharge(layer, ws, x, xLo, pins, out) → out, [re, im]: the charge (mol) a response puts in the layer, x + xLo the
// response's slots, each drive's part at slot pins + t.
// signalError(layers, charges, over) → { re, im, each }, each layer's part and their sum: how far the reading over (what the whole response stores or
// passes) moves where each layer's elastance is the continuum's: Σ charge²·(exact − grid)/over, complex (a share:
// the true one is 1 + it times as large). By Cohn's theorem, for the impedance, with charge per volt and over = Y/(iω);
// for a mode's rate, over = Σ δμ̄·δn, twice the free energy it stores.
// signalWarning(model, layers, error, told, words) → a warning, grid.debye with signal: true, sized, with a regrid, of the
// layers no grid.debye in told speaks of, or null where they leave the reading within SIGNAL_ERROR.
//
// signalFront(fronts, pairs, ws, x, xLo, pins, omega, power) keeps the least resolved charging front per region
// in fronts (Map). pairs: conditions.js frontCells. power: |δV̂ δI/F| at the driven terminal.
// frontWarning(model, front) → grid.front with signal: true and a regrid for the highest unresolved frequency.
//
// Linear and quasi-static (the levels flat across the layer), so it is right where the state's own layer is weak; where
// one is strong the state's caution speaks.
import { FARADAY, EPS0 } from './constants.js';
import { addTerm } from './kernels/sum.js';
import { gradedAt } from './definition.js';
import { wording, named } from './names.js';
import { fig, figLength, spots } from './plain-words.js';
import { cutCells } from './grid.js';
import { layeredGrid } from './grid-voice.js';
import { layerKind } from './conditions.js';

// (past this share of the reading a warning speaks)
export const SIGNAL_ERROR = 2e-2;

// What a slab of even κ² shows at its wall, with y behind it: y0·tanh in parallel, as a line's input admittance.
function slab(y, h, eps, across) {
  if (!(across > 0)) return 1 / (1 / y + h / eps);
  const kappa = Math.sqrt(across / eps), y0 = eps * kappa, t = Math.tanh(kappa * h);
  return y === Infinity ? y0 / t : (y + y0 * t) / (1 + (y * t) / y0);
}

export function layerElastance(cells) {
  let grid = Infinity, exact = Infinity;
  for (const { h, eps, near, far, across: [a, b] } of cells) {
    grid = 1 / (1 / (grid + far) + h / eps) + near;
    const turn = a > 0 && b > 0 ? Math.log(b / a) : 0, parts = Math.min(64, Math.ceil(8 * Math.abs(turn)) || 1);
    for (let k = 0; k < parts; k++) exact = slab(exact, h / parts, eps, turn ? a * Math.exp((turn * (k + 0.5)) / parts) : (a + b) / 2);
  }
  return { grid: 1 / grid, exact: 1 / exact };
}

// Each region's charged stores by node, and which of them move (a fixed one screens nothing).
const placed = new WeakMap();
function placesOf(model) {
  if (!placed.has(model)) {
    const { spec, layout: L } = model, { grid, regions, materials, species } = spec, byNode = new Map();
    for (const st of L.stores) if (/^region:/.test(st.record) && st.of === 'species' && st.gauss >= 0 && st.charge) {
      if (!byNode.has(st.box)) byNode.set(st.box, []);
      byNode.get(st.box).push(st);
    }
    const out = [];
    regions.forEach((reg, r) => {
      const mat = materials[reg.material], from = grid.regionStart[r], to = grid.regionEnd[r];
      if (mat.conductor || !(mat.epsr > 0) || to - from < 2) return;
      const moves = (st) => mat.D[st.species] > 0, middle = (from + to) >> 1;
      if (!(byNode.get(middle) ?? []).some(moves)) return;
      // (the charge of the species a model's store reads by its q-th input: its level's slot says which)
      const valence = (st, q) => { const at = st.inputs[q].form.slots.find((s) => L.kind[s] === 'level'); return at === undefined ? (q ? 0 : st.charge) : species[L.species[at]]?.z ?? 0; };
      for (const [node, step] of [[from, 1], [to, -1]]) {
        const nodes = [];
        for (let g = middle; ; g -= step) { nodes.push({ g, eps: gradedAt(mat, reg, grid.x[g]).epsr * EPS0, stores: (byNode.get(g) ?? []).map((st) => ({ st, moves: moves(st), z: st.inputs.map((_, q) => valence(st, q)) })) }); if (g === node) break; }
        out.push({ region: r, node, middle, step, nodes, stores: nodes.flatMap(({ stores }) => stores.map(({ st }) => st)) });
      }
    });
    placed.set(model, out);
  }
  return placed.get(model);
}

export function signalLayers(model, ws) {
  const { grid } = model.spec, perVolt = FARADAY / model.VT, out = [];
  for (const { region, node, middle, step, nodes, stores } of placesOf(model)) {
    // dq/dφ of each node's box at fixed levels, per volume (F/m³)
    const screens = nodes.map(({ g, stores: list }) => {
      let sum = 0;
      for (const { st, moves, z } of list) if (moves) for (let q = 0; q < z.length; q++) sum += st.charge * z[q] * ws.slopes[st.offset + q];
      return (perVolt * Math.max(sum, 0)) / grid.vol[g];
    });
    const cells = [];
    for (let k = 1; k < nodes.length; k++) {
      const g = nodes[k].g, inner = nodes[k - 1].g, seg = Math.min(g, inner), h = grid.segLength[seg], area = grid.segArea[seg], half = (n, s) => (s * area * h) / 2;
      cells.push({ h, eps: ((nodes[k].eps + nodes[k - 1].eps) / 2) * area, near: half(g, screens[k]), far: half(inner, screens[k - 1]), across: [screens[k - 1] * area, screens[k] * area] });
    }
    const wall = screens.at(-1), eps = nodes.at(-1).eps;
    out.push({ region, node, middle, cell: grid.segLength[Math.min(node, node + step)], debye: wall > 0 ? Math.sqrt(eps / wall) : Infinity, ...layerElastance(cells), stores });
  }
  return out;
}

const acc = new Float64Array(2);
function response(terms, ws, x, xLo, pins, out) {
  for (const [k, part] of [[0, 're'], [1, 'im']]) {
    acc[0] = acc[1] = 0;
    for (const st of terms) for (let q = 0; q < st.inputs.length; q++) {
      const { form, drive } = st.inputs[q], slope = (st.charge ?? st.scale) * ws.slopes[st.offset + q];
      for (let j = 0; j < form.slots.length; j++) addTerm(acc, form.weights[j] * slope, x[part][form.slots[j]], xLo[part][form.slots[j]]);
      if (pins >= 0) for (const [t, w] of drive) addTerm(acc, w * slope, x[part][pins + t], xLo[part][pins + t]);
    }
    out[k] = acc[0] + acc[1];
  }
  return out;
}
export function layerCharge(layer, ws, x, xLo, pins, out = [0, 0]) {
  return response(layer.stores, ws, x, xLo, pins, out);
}

// On a uniform line the successive fluxes have ratio r with (1−r)²/r = iωh²/D.
// At |ωh²/D| = 0.65 the complex impedance is about 8% off. A real decay alone can be a steady leak.
const FRONT_LIMIT = 0.65, FRONT_PART = 0.08;
export function signalFront(fronts, pairs, ws, x, xLo, pins, omega, power) {
  const passes = (c) => { const q = c.affinity.input; return Math.abs(c.scale * ws.slopes[c.offset + (q < 0 ? c.inputs.length + q : q)]); };
  const total = (terms) => terms.reduce(([a, b], { z, c }) => { const [p, q] = response([c], ws, x, xLo, pins, [0, 0]); return [a + z * p, b + z * q]; }, [0, 0]);
  // (each end's part of the response, the largest of what is read there: the ends' together say whether it matters)
  const parts = new Map(), found = [];
  // (a plate's end is read twice: each ion's own flow, and the current they carry together, which charges the plate)
  for (const { r, i, node, g, side, c, next, charging, carried } of pairs) for (const line of charging ? [false, true] : [false]) {
    const [a, b] = line ? total(carried.map((q) => ({ z: q.z, c: q.here }))) : response([c], ws, x, xLo, pins, [0, 0]);
    const [u, v] = line ? total(carried.map((q) => ({ z: q.z, c: q.next }))) : response([next], ws, x, xLo, pins, [0, 0]);
    const first = Math.hypot(a, b), past = Math.hypot(u, v);
    if (!(past < 0.6 * first && b * u - a * v > 0.4 * first * past)) continue;
    const depth = ((a - u) * (a - u) + (b - v) * (b - v)) / (first * past);
    if (!(depth > FRONT_LIMIT && Number.isFinite(depth))) continue;
    // Count a substantial part of the response.
    const conductance = line ? carried.reduce((t, q) => t + q.z * q.z * passes(q.here), 0) : passes(c);
    const part = (first * first * (line ? missing(depth) : 1)) / (power * conductance);
    parts.set(node, Math.max(parts.get(node) ?? 0, part));
    found.push({ r, i, node, g, side, f: omega * FRONT_LIMIT / (2 * Math.PI * depth), depth, omega, share: 1 - past / first, part });
  }
  if (!([...parts.values()].reduce((a, b) => a + b, 0) > FRONT_PART)) return;
  for (const { r, part, f, ...front } of found) {
    const old = fronts.get(r), least = Math.min(old?.f ?? Infinity, f);
    if (!(part > 0.1 * FRONT_PART)) continue;
    if (old && old.depth >= front.depth) old.f = least;
    else fronts.set(r, { ...front, f: least });
  }
}


// What the grid leaves out of a line's impedance at its end, over I²/G of the first cell, at s = iωh²/D: the line is 1/√s, the
// grid's, its end half-box charging in parallel with the cell, 1/√(s + s²/4), and that box takes all but √(s + s²/4) − s/2 of the current.
function missing(depth) {
  const root = (re, im) => { const m = Math.hypot(re, im); return [Math.sqrt((m + re) / 2), Math.sqrt((m - re) / 2)]; };
  const [p, q] = root(-depth * depth / 4, depth), [a, b] = root(0, depth), size = p * p + q * q;
  const [x, y] = [a / depth - p / size, -b / depth + q / size];
  return (Math.hypot(x, y) * size) / (p * p + (q - depth / 2) * (q - depth / 2));
}

export function frontWarning(model, { i, node, g, side, f, depth, omega, share }) {
  const { spec, definition } = model, where = wording(spec).at(node), species = spec.species[i].name, cell = spec.grid.segLength[g];
  const cut = cutCells(definition, spec, node, cell * Math.max(1e-4, 0.2 / Math.sqrt(depth)));
  return {
    code: 'grid.front', signal: true, where, species, node, x: spec.grid.x[node], side, cell, f, share, severity: share,
    message: `Above about ${fig(f)} Hz the grid is too coarse to show how far the signal reaches at ${where}. The impedance can look too much like a capacitor, with a phase too close to −90°.`,
    fix: `${cut.words} and compare the impedance again.`, regrid: cut.regrid,
    detail: `At ${fig(omega / (2 * Math.PI))} Hz the oscillating flow of ${species} loses ${fig(100 * share)}% of its amplitude from the first cell to the next. The first cell is ${figLength(cell)} long. The frequency limit is an estimate for a signal spreading by diffusion.`,
  };
}

export function signalError(layers, charges, over) {
  const parts = layers.map(({ grid, exact }, k) => { const [a, b] = charges[k], s = exact - grid; return [s * (a * a - b * b), 2 * s * a * b]; });
  const size = over[0] * over[0] + over[1] * over[1], div = ([a, b]) => [(a * over[0] + b * over[1]) / size, (b * over[0] - a * over[1]) / size];
  const each = size > 0 ? parts.map(div) : parts.map(() => [0, 0]), re = each.reduce((t, [a]) => t + a, 0), im = each.reduce((t, [, b]) => t + b, 0);
  return { re, im, each };
}

// (words: what is off; what it is where the layers' capacitance reads too large, and too small; where)
export function signalWarning(model, layers, { each }, told, { what, reads: [under, above], at = '', more = '' }) {
  const { spec, definition } = model, said = told.filter((w) => w.code === 'grid.debye').map((w) => w.node);
  // (a caution is one for a layer that runs across a face: it speaks for the end beside it too)
  const quiet = layers.map((layer, k) => ({ ...layer, part: each[k], share: Math.hypot(each[k][0], each[k][1]) })).filter(({ node, middle }) => !said.some((g) => (g >= Math.min(node, middle) && g <= Math.max(node, middle)) || Math.abs(g - node) === 1));
  const [re, im] = quiet.reduce(([a, b], { part }) => [a + part[0], b + part[1]], [0, 0]);
  if (!(Math.hypot(re, im) > SIGNAL_ERROR)) return null;
  const most = quiet.reduce((m, l) => Math.max(m, l.share), 0), off = quiet.filter((l) => l.share > 0.1 * most).sort((a, b) => b.share - a.share), [worst] = off;
  const times = Math.hypot(1 + re, im), error = Math.hypot(re, im), place = (l) => spots(wording(spec).at(l.node));
  const by = times > 1.5 || times < 1 / 1.5 ? `${fig(Math.max(times, 1 / times))} times too ${times > 1 ? under : above}` : `about ${fig(100 * error)}% off`;
  const { regions, words } = layeredGrid(definition, spec, off);
  const w = {
    code: 'grid.debye', signal: true, where: `the layer at ${wording(spec).at(worst.node)}`, kind: layerKind(model, worst.node), node: worst.node, x: spec.grid.x[worst.node], cell: worst.cell, debye: worst.debye, resolution: worst.cell / worst.debye, error, severity: worst.cell / worst.debye, regrid: { regions },
    message: `${what} ${by}${at}${more}: the grid this was calculated on is too coarse for the layer of charge a small signal drives at ${place(worst)}${off.length > 1 ? ` and at ${place(off[1])}` : ''}, about ${figLength(worst.debye)} thick.`,
    fix: `Use dev.regrid(warning.regrid), or ${words}.`,
    detail: `a layer the grid doesn't resolve, in the response: ${off.map((l) => `at ${wording(spec).at(l.node)} the cell, ${l.cell.toPrecision(3)} m, is ${(l.cell / l.debye).toPrecision(3)} times the local Debye length (${l.debye.toPrecision(3)} m), and the layer's capacitance on this grid is ${(l.exact / l.grid).toPrecision(3)} times a resolved one's`).join('; ')}. The state may hold no charge there, and solve well; what a small signal charges is off with it (here to first order in the layer's share of the response: docs/internals.md, "A layer only the signal charges"): ${words}`,
  };
  w.message = named(spec, w.message); w.fix = named(spec, w.fix); w.detail = named(spec, w.detail); w.where = named(spec, w.where);
  return w;
}
