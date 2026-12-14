// The grid's error in a steady solution's readings, estimated from the solution itself (grid-voice.js says it:
// a solve's warning grid.error, check(r)'s gridErrors).
//
// CONTRACT
//
// gridError(accepted, { cold }) → { ok: true, readings, largest, bow, target, correction } or { ok: false, reason,
// declined }. accepted is what Newton hands ACCEPTED (steady.js) at the state it returns: { model, state, ws (its
// evaluation), laws, op (the live factor), plan, border, drive, opts }. It reads them and writes none: the
// state, its evaluation and the factor are left as they were, so a solve returns the same bits with an
// observer as without.
// readings: a Map, key → { kind, error, unit }, error the signed grid-minus-continuum difference, to first
// order, in the reading's own units:
//   `<terminal> current` (A/m²), `<terminal> V` (V), `<terminal> charge` (C/m²),
//   `<terminal> supply <species>` (mol/(m²·s)), `bulk <k>`, `face <f>:<k>` and `light <name>` (a process's
//   total, mol/(m²·s)), `<record> stored` (the charge a region's, face's, or contact's stores hold, C/m²).
// layers: [{ region, node, debye }], where a layer of charge is thinner than the end cell that holds it (wall-cell.js):
//   the expansion has nothing to go by there, and the cell's own solution takes its place. debye: the shortest
//   Debye length (m) the layer has once corrected.
// peaks: per bulk reaction of charged species where ε > 0 that cell-rate.js doesn't follow through its cells (one of a trap's states, which stay
//   where they are), { key, share, node }: what its boxes' moments correct of it, one by one, over its total, and where most: small while the
//   grid follows the rate. Where it peaks on few cells (a depletion layer's) every box's moment is large, and the next order as large: past a few
//   percent the size of such a device's error is no size (grid-voice.js PEAKED). (Of neutral species, or where no field is, the size
//   holds far further.) And per species a port spreads, port its name.
// correction: e, the continuum's unknowns less the grid's; largest, its largest level or φ̂ (RT), or, with cells
//   solved again, its largest change of ln c at the other cells' nodes: past ~1 the linearisation means
//   nothing. node: where (−1: nowhere).
// bow: { end, inside, node, debye, past }, the sizes the expansion below is in, at the region ends that carry charge, where a
//   layer is steepest and a box has one neighbour: end, the largest h²|ρ|/ε (RT/F) there (at node), how far the
//   charge bends φ across the cell; debye, the largest h over the node's own Debye length. The estimate falls short
//   of the error as either grows (internals.md): the first shrinks with the drive, the second doesn't, and nor does
//   a layer's relative error. inside, h²|ρ|/ε at its largest elsewhere: a depletion region's of 1 does no harm.
//   past, end's twin in a region whose end cells were solved again: the cells beside those.
// target: 'kept' (a conserved amount is the solved state's own; its value is taken as the question's), or
//   'c0' with cold: true (left out: where the state holds a cold start's amounts of a c0 that varies, holdsSeeds), where
//   a cold start's amount is compared with the definition's c0 integrated; an amount
//   kept within one box (a trap's states, fixed sites) box by box, the rates of what its sites do with it.
// A device with a term this module has no defect for declines whole: declined lists why, by name.
//
// The method (defect correction, used to report and never to correct). The continuum solution U, put into
// the grid's equations, leaves a residual τ = F(U); so J·e = τ for e = U − u, J Newton's own matrix, and a
// reading R(u) is off by τ_R − R′·e, τ_R its own defect. τ comes from what each compiled quantity misses at
// the same nodal values: b[c], a channel's true transfer less its rate, and a[st], a store's true amount
// less the grid's (both "true minus grid"). A channel's −ν·rate makes its share of τ +ν·b, a charge's share
// of Gauss +z·a. A segment's b comes from what varies inside it:
//   - the bow of ψ = zφ̂ + μ°/RT (ψ″ = zφ̂″, φ̂″ from Gauss's law, or where ε = 0 from neutrality): a
//     fraction −β of the flux, β = −ψ″h²W;
//   - its sources s: the fitted flux is N's mean under the weight e^{Pt} (t = x/h), the box balance's is N
//     at the middle: −λ·h·s − (1/8 − W)·h²·s′, λ = coth(P/2)/2 − 1/P, W = λ/P, P the segment's drift;
//   - the displacement's charge q: −h²q′/24.
// A box's integral misses (h_R² − h_L²)·f′/8 + (h_R³ + h_L³)·f″/48. Laws at a point (a face's, a contact's, a
// plate's) miss nothing. docs/internals.md, "The grid's error", has the rows and the closed amounts.
import { FARADAY, EPS0 } from './constants.js';
import { evaluateForm } from './forms.js';
import { affine } from './assemble.js';
import { addTerm } from './kernels/sum.js';
import { sg, sgFlow, linear, ideal, constant } from './constitutive.js';
import { sgStat, statStore } from './statistics.js';
import { crossSection } from './grid.js';
import { profileAt, c0At } from './definition.js';
import { lightBeam } from './features.js';
import { forcedCurrent } from './facts.js';
import { floors } from './row-floor.js';
import { layeredCells, swapCells } from './wall-cell.js';
import { follows, ratesWithin } from './cell-rate.js';
import { processesOf, sourcesOf } from './readout.js';

// λ(P)/P = W and λ for a segment's drift P. (below |P| = 1/2 by series: the closed form's two terms cancel)
export function moments(P) {
  if (Math.abs(P) < 0.5) {
    const q = P * P, W = 1 / 12 - q * (1 / 720 - q * (1 / 30240 - q * (1 / 1209600 - q / 47900160)));
    return { lambda: P * W, W };
  }
  const lambda = 0.5 / Math.tanh(P / 2) - 1 / P;
  return { lambda, W: lambda / P };
}

// A box's integral of f less its length times f at the node (hL, hR the distances to the neighbours).
export const boxMoment = (hL, hR, f1, f2) => ((hR * hR - hL * hL) * f1) / 8 + ((hR * hR * hR + hL * hL * hL) * f2) / 48;

// The first and second derivatives at each of a side's nodes, from the parabola through it and its two
// neighbours (an end's, through the end three). h: the side's segments; f: its nodal values.
export function derivatives(h, f) {
  const n = f.length, d1 = new Float64Array(n), d2 = new Float64Array(n);
  for (let k = 0; k < n; k++) {
    const m = Math.min(Math.max(k, 1), n - 2), a = (f[m] - f[m - 1]) / h[m - 1], b = (f[m + 1] - f[m]) / h[m];
    const c = (2 * (b - a)) / (h[m - 1] + h[m]);
    // (the parabola's slope is a at the middle of the segment left of m)
    d2[k] = c;
    d1[k] = a + c * (h[m - 1] / 2 + (k < m ? -h[m - 1] : k > m ? h[m] : 0));
  }
  return { d1, d2 };
}

// A segment's b for a species: flux the grid's, P its drift, bow its ψ″, s and s1 its smooth source (at the
// middle) and slope.
export function fluxDefect(h, flux, P, bow, s, s1) {
  const { lambda, W } = moments(P);
  return bow * h * h * W * flux - lambda * h * s - (1 / 8 - W) * h * h * s1;
}

// What a cross-section A adds to it (a1 = A′/A at the middle; the grid takes 1/A's mean for it): the flux's −⟨1/A⟩ under e^{Pt}
// over that mean, and the share of what the source makes that a widening shell shifts. (A's curvature enters at P²h², as ψ's next terms do: with none
// of them an ion in a chargeless shell's field, whose flux the grid has exactly, stays so.)
export function shellDefect(h, flux, P, a1, s) {
  const { lambda, W } = moments(P);
  return flux * h * a1 * lambda + h * h * a1 * s * (1 / 8 - W - lambda * lambda);
}
// What a conductance D (or ε) that changes by d1 of itself per metre adds: a cross-section's flux, but that the grid takes it at the middle, not 1/D's
// mean, and the source is none of its own (a shell's grows with A).
export function gradeDefect(h, flux, P, d1, s) {
  const { lambda, W } = moments(P);
  return flux * (h * d1 * lambda - (h * h * d1 * d1) / 12) + h * h * d1 * s * (1 / 4 - 2 * W - lambda * lambda);
}

// −⟨∫_mid^x g⟩ under the weight e^{Pt}, for a source given by its integral(a, b): the same term, where g
// starts or stops inside the segment or falls across it. Two-sided Gauss panels, finer toward the end
// the weight piles up at.
const NODES = [0.1488743389816312, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717];
const WEIGHTS = [0.2955242247147529, 0.2692667193099963, 0.2190863625159820, 0.1494513491505806, 0.0666713443086881];
export function sourceDefect(x0, h, P, integral, breaks = []) {
  const cuts = [0, 0.5, 1];
  for (const b of breaks) if (b > x0 && b < x0 + h) cuts.push((b - x0) / h);
  for (const q of [1, 4, 16]) { const d = q / Math.max(Math.abs(P), 1e-300); if (d < 1) cuts.push(P > 0 ? 1 - d : d); }
  cuts.sort((a, b) => a - b);
  let mass = 0, sum = 0;
  const shift = P > 0 ? P : 0;
  for (let k = 1; k < cuts.length; k++) {
    const a = cuts[k - 1], half = (cuts[k] - a) / 2;
    if (!(half > 0)) continue;
    for (let q = 0; q < NODES.length; q++) for (const side of [-1, 1]) {
      const t = a + half * (1 + side * NODES[q]), w = half * WEIGHTS[q] * Math.exp(P * t - shift);
      mass += w;
      sum += w * (t < 0.5 ? -integral(x0 + h * t, x0 + h / 2) : integral(x0 + h / 2, x0 + h * t));
    }
  }
  return -sum / mass;
}

// A table's (piecewise linear: profileAt) exact integral over [a, b] of p·(x − x0)^m, m = 0 or 1.
export function tableMoment(p, a, b, m = 0, x0 = 0) {
  if (!(b > a)) return 0;
  const cuts = [a, ...Array.from(p.x).filter((x) => x > a && x < b), b];
  let sum = 0;
  for (let k = 1; k < cuts.length; k++) {
    const mid = (cuts[k] + cuts[k - 1]) / 2, half = (cuts[k] - cuts[k - 1]) / 2, off = half / Math.sqrt(3);
    for (const x of [mid - off, mid + off]) sum += half * profileAt(p, x) * (m ? x - x0 : 1);
  }
  return sum;
}

// --- what this module has a defect for

// A grade this module reads: one straight line across the region.
function straight(p, a, b) {
  const va = profileAt(p, a), vb = profileAt(p, b), size = Math.max(Math.abs(va), Math.abs(vb), Math.abs(vb - va));
  return Array.from(p.x).every((x) => !(x > a && x < b) || Math.abs(profileAt(p, x) - (va + ((vb - va) * (x - a)) / (b - a))) <= 1e-12 * size);
}
const flat = (p, a, b) => straight(p, a, b) && profileAt(p, a) === profileAt(p, b);

const LAWS = { sg: [sg, sgFlow, sgStat], ohm: [linear], disp: [linear] }, STORES = [ideal, constant, statStore];
function refusals(model) {
  const { spec, layout: L } = model, out = new Set(), { grid } = spec, curved = spec.geometry && spec.geometry.type !== 'planar';
  spec.regions.forEach((reg, r) => {
    const mat = spec.materials[reg.material], a = grid.x[grid.regionStart[r]], b = grid.x[grid.regionEnd[r]], at = `in '${reg.name}'`;
    if (mat.conductor) { if (mat.inserted) out.add(`a host's inserted species ${at}`); return; }
    if (mat.ms) out.add(`Maxwell–Stefan transport ${at}`);
    if (curved) {
      if (spec.geometry.x?.some((x) => x > a && x < b)) out.add(`a cross-section that bends ${at}`);
      if (reg.fixedProfile) out.add(`a table of fixed charge through a varying cross-section ${at}`);
      if (spec.light?.length) out.add('a light through a varying cross-section');
    }
    if (reg.mixing) out.add(`eddy mixing ${at}`);
    if (reg.gradeEpsr && !(curved ? flat : straight)(reg.gradeEpsr, a, b)) out.add(`a ${curved ? 'graded permittivity through a varying cross-section' : 'curved grade of permittivity'} ${at}`);
    for (const g of reg.grade ?? []) {
      if (g?.D && !(curved ? flat : straight)(g.D, a, b)) out.add(`a ${curved ? 'graded D through a varying cross-section' : 'curved D grade'} ${at}`);
      if (g?.cRef && !straight(g.cRef, a, b)) out.add(`a curved cRef grade ${at}`);
      if (g?.mu0 && !straight(g.mu0, a, b)) out.add(`a curved μ° grade ${at}`);
    }
    if (grid.regionEnd[r] - grid.regionStart[r] < 2) out.add(`fewer than two cells ${at}`);
  });
  for (const p of spec.ports ?? []) {
    if (p.wire || spec.materials[spec.regions[p.region].material].conductor) out.add(`a port on a conductor ('${p.name}')`);
  }
  // every channel and store is a kind read below, under the law it is read as
  for (const c of L.channels) {
    if (/^(face|contact|reaction|light|port):/.test(c.record)) continue;
    const kind = /^segments:/.test(c.record) ? c.id.slice(0, c.id.indexOf('@')) : null;
    if (LAWS[kind]?.includes(c.law)) continue;
    if (out.size) continue; // (named above)
    out.add(`a channel this module doesn't know (${c.record} › ${c.id})`);
  }
  for (const st of L.stores) {
    if (/^(face|contact|port):/.test(st.record)) continue;
    if (/^region:/.test(st.record) && STORES.includes(st.law)) continue;
    if (!out.size) out.add(`a store this module doesn't know (${st.record} › ${st.id})`);
  }
  return [...out];
}

// Each region's places in the layout: per node its species stores, and each segment's channels, and the
// Gauss row its φ̂'s box books in (−1: none, or ε = 0, whose neutrality holds in the integral as at a node).
const maps = new WeakMap();
function mapOf(model) {
  const { spec, layout: L } = model;
  let M = maps.get(L);
  if (M) return M;
  const { grid, species } = spec, ns = species.length, nn = grid.nNodes;
  const store = new Int32Array(nn * ns).fill(-1), flux = new Int32Array(nn * ns).fill(-1), disp = new Int32Array(nn).fill(-1), gauss = new Int32Array(nn).fill(-1);
  const bulk = [], light = [], nRows = L.n;
  for (const st of L.stores) if (/^region:/.test(st.record) && st.of === 'species') store[st.box * ns + st.species] = st.index;
  const speciesOf = (row) => (row < L.n ? L.species[row] : L.readbacks[row - L.n].species);
  for (const c of L.channels) {
    let m;
    if (/^segments:/.test(c.record)) {
      const g = +c.id.slice(c.id.indexOf('@') + 1).split(':')[0];
      if (c.id.startsWith('disp@')) {
        disp[g] = c.index;
        // (a shared face's or a pinned end's row is the one the channel's own end names)
        for (const e of c.ends) gauss[e.nu < 0 ? g : g + 1] = e.row;
      } else flux[g * ns + speciesOf(c.ends[0].row)] = c.index;
    } else if ((m = /^rx(\d+)@(\d+)$/.exec(c.id))) bulk.push({ c, k: +m[1], g: +m[2], ends: c.ends.map((e) => [speciesOf(e.row), e.nu]) });
    else if ((m = /^light@(.*):(\d+)$/.exec(c.id))) light.push({ c, name: m[1], g: +m[2], ends: c.ends.map((e) => [speciesOf(e.row), e.nu]) });
  }
  // the ports: each one's window (device x), what it spreads there, node by node (a channel or a plate, its share w of the window at each node, and the
  // species of the region it makes or takes), and the nodes [from, to] where it holds a species' level
  const ports = (spec.ports ?? []).map((p) => {
    const x0 = grid.x[grid.regionStart[p.region]], spreads = new Map(), share = new Map(p.nodes.map(({ g, w }) => [g, w]));
    const put = (q, id, g, ends) => { const key = id.slice(0, id.lastIndexOf(':')); if (!spreads.has(key)) spreads.set(key, []); spreads.get(key).push({ q, g, w: share.get(g), ends }); };
    for (const c of L.channels) if (c.record === `port:${p.name}` && c.support.length === 1) put(c, c.id, c.support[0][0], c.ends.filter(({ row }) => speciesOf(row) >= 0 && speciesOf(row) < ns && (row < nRows ? L.node[row] : L.readbacks[row - nRows].node) === c.support[0][0]).map((e) => [speciesOf(e.row), e.nu]));
    for (const st of L.stores) if (st.record === `port:${p.name}` && st.of === 'charge') put(st, st.id, st.box, null);
    const held = p.links.map((l) => (l?.type === 'equilibrium' ? [l.held[0], l.held[l.held.length - 1]] : null));
    return { name: p.name, region: p.region, from: x0 + p.from, to: x0 + p.to, spreads: [...spreads.values()], held };
  });
  // what the readings read: each terminal row's own channels, the faces' reactions, the records' charged stores
  const ends = sourcesOf(L), faces = [], stored = new Map(), neutral = new Set();
  for (const { c, kind, of, at } of processesOf(L)) if (kind === 'bv') faces.push({ c, key: `face ${at}:${of}` });
  for (const st of L.stores) if ((st.gauss >= 0 || st.terminal >= 0) && st.charge) {
    if (!stored.has(st.record)) stored.set(st.record, []);
    stored.get(st.record).push(st);
    // (a strictly neutral box's charge is zero at every point: its Gauss row misses nothing)
    const r = /^region:(\d+)$/.exec(st.record);
    if (r && st.gauss >= 0 && !(spec.materials[spec.regions[+r[1]].material].epsr > 0)) neutral.add(st.gauss);
  }
  // the charged species' channels along x, segment by segment, flat: each one's z, slope offset and inputs, an input's slots and weights
  const carry = { seg: [], z: [], channel: [], slope: [], at: [0], slot: [], weight: [] };
  for (let g = 0; g < nn - 1; g++) for (let i = 0; i < ns; i++) {
    const c = L.channels[flux[g * ns + i]];
    if (!c || !species[i].z) continue;
    c.inputs.forEach((x, k) => x.form.slots.forEach((slot, j) => { carry.slot.push(slot); carry.weight.push(x.form.weights[j]); carry.slope.push(c.offset + k); }));
    carry.seg.push(g); carry.z.push(species[i].z * c.scale); carry.channel.push(c.index); carry.at.push(carry.slot.length);
  }
  for (const k of ['seg', 'channel', 'slope', 'at', 'slot']) carry[k] = Int32Array.from(carry[k]);
  for (const k of ['z', 'weight']) carry[k] = Float64Array.from(carry[k]);
  M = { ns, store, flux, disp, gauss, bulk, light, ends, faces, stored, neutral, carry, ports, declined: refusals(model) };
  maps.set(L, M);
  return M;
}

/** What the solved quantities miss, at the state ws evaluates: b per channel, a per store (each a true
 * value less the grid's), and charge per node, the fixed charge's moment where no store holds one. cut: the nodes
 * [from, to] a region keeps, the cells outside them solved again (wall-cell.js): those get their smooth sources
 * alone here, and a box at from or to the half inside. */
export function primitives(model, state, ws, sites = null, cut = null) {
  const { spec, layout: L, RT } = model, { grid, species, regions, materials } = spec, M = mapOf(model), { ns } = M;
  const b = new Float64Array(L.channels.length), a = new Float64Array(L.stores.length), charge = new Float64Array(grid.nNodes);
  const bow = { end: 0, inside: 0, node: -1, debye: 0, past: 0 }, ends = [];
  const acc = new Float64Array(2), V = state.driveSample;
  // (through a cross-section: A at a point, and a box's two moments of it, ∫A(x − x_g) and ∫A(x − x_g)²: three Gauss points a half-box)
  const A = spec.geometry && spec.geometry.type !== 'planar' ? crossSection(spec.geometry) : null;
  const moment = A ? (g, hL, hR, f1, f2) => {
    let one = 0, two = 0;
    for (const [side, w] of [[-1, hL / 2], [1, hR / 2]]) for (let q = -1; q <= 1; q++) { const y = side * (w / 2) * (1 + q * Math.sqrt(0.6)), v = (w / 18) * (q ? 5 : 8) * A.at(grid.x[g] + y); one += v * y; two += v * y * y; }
    return one * f1 + (two * f2) / 2;
  } : (_, hL, hR, f1, f2) => boxMoment(hL, hR, f1, f2);
  // (the same over a part [lo, hi] of a box about x)
  const part = (x, lo, hi, f1, f2) => {
    let one = 0, two = 0;
    for (let q = -1; q <= 1; q++) { const y = (lo + hi) / 2 - x + (q * Math.sqrt(0.6) * (hi - lo)) / 2, v = ((hi - lo) / 18) * (q ? 5 : 8) * (A ? A.at(x + y) : 1); one += v * y; two += v * y * y; }
    return one * f1 + (two * f2) / 2;
  };
  // each bulk reaction's rate per volume at its nodes, and the species' smooth sources there
  const s = new Float64Array(grid.nNodes * ns), runs = new Map();
  for (const { c, k, g, ends } of M.bulk) {
    const r = ws.rate[c.index] / grid.vol[g];
    for (const [i, nu] of ends) s[g * ns + i] += nu * r;
    const key = `${k} ${grid.nodeRegion[g]}`;
    if (!runs.has(key)) runs.set(key, { r: grid.nodeRegion[g], rate: new Float64Array(grid.regionEnd[grid.nodeRegion[g]] - grid.regionStart[grid.nodeRegion[g]] + 1), list: [] });
    const run = runs.get(key);
    run.rate[g - grid.regionStart[run.r]] = r; run.list.push(c);
  }
  // Σ over a box of what is spread as the sites there are: v per volume at each node from g0 on, its moment as a
  // share of the sites' and the sites' own miss (siteMisses); of(g): the site law the quantity goes as, if any.
  // (held: the nodes inside where a port starts or stops holding a level, at each of which a profile has a corner: each side its own parabolas)
  const spread = (g0, values, of, put, held = []) => {
    const corner = held.find((g) => g - g0 >= 2 && g0 + values.length - 1 - g >= 2);
    if (corner !== undefined) {
      const at = corner - g0;
      spread(g0, values.subarray(0, at + 1), of, put, held);
      spread(corner, values.subarray(at), of, (k, v) => put(at + k, v), held);
      return;
    }
    const last = values.length - 1, h = grid.segLength.subarray(g0, g0 + last), at = Array.from(values, (_, k) => of(g0 + k)), on = at.some(Boolean), d = derivatives(h, on ? values.map((v, k) => (at[k] ? v / at[k].density : v)) : values);
    values.forEach((v, k) => put(k, moment(g0 + k, k > 0 ? h[k - 1] : 0, k < last ? h[k] : 0, d.d1[k], d.d2[k]) * (at[k]?.density ?? 1) + (at[k] ? v * grid.vol[g0 + k] * at[k].miss : 0)));
  };
  const corners = (r, of) => M.ports.flatMap((p) => (p.region === r ? of.flatMap((i) => p.held[i] ?? []) : []));
  for (const { r, rate, list } of runs.values()) {
    const channels = new Map(list.map((c) => [+c.id.slice(c.id.indexOf('@') + 1) - grid.regionStart[r], c])), any = list[0];
    const taking = M.bulk.find(({ c }) => c === any).ends.map(([i]) => i);
    spread(grid.regionStart[r], rate, (g) => sites?.(g, taking), (k, v) => { const c = channels.get(k); if (c) b[c.index] += v; }, corners(r, taking));
  }
  // what a port spreads through its window, at a rate per volume read at the nodes there: each share's moment over its box's part of the window, the
  // species it makes or takes along the segments (inside: of one whole in the window; edge: of one it starts or stops in), and a plate's charge
  const spreading = regions.map(() => []), plate = new Float64Array(grid.nNodes), stiff = new Float64Array(grid.nNodes);
  for (const { region, from, to, spreads } of M.ports) for (const list of spreads) {
    const g0 = list[0].g, n = list.length, values = Float64Array.from(list, ({ q, w }) => (q.gauss === undefined ? ws.rate : ws.amount)[q.index] / w), h = grid.segLength.subarray(g0, g0 + n - 1), { d1, d2 } = n > 2 ? derivatives(h, values) : { d1: new Float64Array(n).fill(n > 1 ? (values[1] - values[0]) / h[0] : 0), d2: new Float64Array(n) };
    list.forEach(({ q, g, ends }, k) => {
      const xg = grid.x[g], lo = Math.max(from, g > grid.regionStart[region] ? (grid.x[g - 1] + xg) / 2 : xg), hi = Math.min(to, g < grid.regionEnd[region] ? (grid.x[g + 1] + xg) / 2 : xg);
      const v = part(xg, lo, hi, d1[k], d2[k]);
      if (ends) b[q.index] = v; else { a[q.index] = v; plate[g] += values[k]; stiff[g] += ws.slopes[q.offset] / list[k].w; }
    });
    const ends = list[0].ends;
    if (ends?.length) spreading[region].push({ from, to, g0, values, h, ends });
  }
  const turn = new Float64Array(grid.nNodes); // φ̂″ in each segment
  regions.forEach((reg, r) => {
    const mat = materials[reg.material];
    if (mat.conductor) return; // (a uniform resistance carrying a constant current: nothing missed)
    const g0 = grid.regionStart[r], g1 = grid.regionEnd[r], m = g1 - g0 + 1, h = grid.segLength.subarray(g0, g1);
    const here = species.map((_, i) => i).filter((i) => M.store[g0 * ns + i] >= 0);
    const c = species.map((_, i) => { if (M.store[g0 * ns + i] < 0) return null; const v = new Float64Array(m); for (let k = 0; k < m; k++) v[k] = ws.amount[M.store[(g0 + k) * ns + i]] / grid.vol[g0 + k]; return v; });
    const epsHat = (mat.epsr * EPS0 * RT) / (FARADAY * FARADAY);
    const own = cut?.[r], [k0, k1] = own ? [own[0] - g0, own[1] - g0] : [0, m - 1];
    for (const i of here) {
      spread(g0 + k0, c[i].subarray(k0, k1 + 1), (g) => sites?.(g, [i]), (k, v) => { a[M.store[(g0 + k0 + k) * ns + i]] += v; }, corners(r, [i]));
    }
    const table = reg.fixedProfile, fixed = (x) => (table ? profileAt(table, x) : reg.fixedCharge) / FARADAY;
    if (table && epsHat > 0) for (let k = 0; k < m; k++) {
      const x = grid.x[g0 + k];
      charge[g0 + k] = tableMoment(table, k > 0 ? x - h[k - 1] / 2 : x, k < m - 1 ? x + h[k] / 2 : x) / FARADAY - grid.vol[g0 + k] * fixed(x);
    }
    const z = (i) => species[i].z, ions = here.filter((i) => z(i) !== 0);
    // (strictly neutral: the charge no flux carries, the immobile species' and the table's)
    const still = new Float64Array(m), mobile = new Float64Array(m), net = new Float64Array(m); // (the last two where ε > 0)
    for (const i of ions) if (!(mat.D[i] > 0)) for (let k = 0; k < m; k++) still[k] += z(i) * c[i][k];
    const bent = epsHat > 0 ? null : derivatives(h, still).d2;
    if (epsHat > 0) {
      const all = new Float64Array(m);
      for (const i of ions) for (let k = 0; k < m; k++) { mobile[k] += z(i) * c[i][k]; all[k] += Math.abs(z(i)) * c[i][k]; }
      let held = 0, content = 0;
      for (let k = 0; k < m; k++) { mobile[k] += plate[g0 + k]; net[k] = mobile[k] + fixed(grid.x[g0 + k]); held += Math.abs(net[k]) * grid.vol[g0 + k]; content += all[k] * grid.vol[g0 + k]; }
      if (!own) for (const [k, hk] of [[0, h[0]], [m - 1, h[m - 2]]]) ends.push({ node: g0 + k, charge: Math.abs(net[k]) * grid.vol[g0 + k], held, content, debye: hk * Math.sqrt(ions.reduce((t, i) => t + z(i) * z(i) * c[i][k], 0) / epsHat) });
    }
    // (under a statistics model, each species' excess ex = ζ − ln c at the nodes, a term of its drift beside zφ̂: straight across a segment on the grid, bent in truth)
    const ex = here.map((i) => L.stores[M.store[g0 * ns + i]]).some((st) => st.law === statStore) ? species.map((_, i) => {
      if (!c[i]) return null;
      const v = Float64Array.from(c[i], (ci, k) => (ci > 0 ? affine(L.stores[M.store[(g0 + k) * ns + i]].inputs[0], state.u, state.uLo, V, acc) - Math.log(ci) + (reg.grade?.[i]?.cRef ? Math.log(profileAt(reg.grade[i].cRef, grid.x[g0 + k])) : 0) : 0));
      return { v, d2: derivatives(h, v).d2 };
    }) : null;
    const ion = ions.find((i) => M.flux[g0 * ns + i] >= 0), drop = ion === undefined || ex ? null : Array.from(h, (_, k) => { const c = L.channels[M.flux[(g0 + k) * ns + ion]]; return c.cut ? null : c.inputs[3]; });
    const lights = (spec.light ?? []).map((lt) => ({ lt, beam: lightBeam(spec, lt, reg.material), multiple: V[model.terminals.length + L.lights.indexOf(lt.name)] })).filter(({ beam }) => beam);
    for (let k = 0; k < m - 1; k++) {
      const g = g0 + k, hk = h[k], x0 = grid.x[g], x1 = grid.x[g + 1];
      let curve = 0; // φ̂″ at the middle
      const loose = (i) => !M.ports.some((p) => p.region === r && p.held[i] && g >= p.held[i][0] && g < p.held[i][1]); // (else its level is a port's all along the segment, and so is what is made of it there)
      const made = (i, at) => { // (what the ports make of it per volume at an end, 0 or 1)
        let v = 0;
        for (const { from, to, g0: q0, values, ends } of spreading[r]) for (const [j, nu] of ends) if (j === i && x1 > from && x0 < to) v += nu * Math.min(1, (Math.min(x1, to) - Math.max(x0, from)) / (hk * (1 - 1e-9))) * values[Math.max(0, Math.min(values.length - 1, g + at - q0))];
        return v;
      };
      const before = (i) => (loose(i) ? s[g * ns + i] + (spreading[r].length ? made(i, 0) : 0) : 0), after = (i) => (loose(i) ? s[(g + 1) * ns + i] + (spreading[r].length ? made(i, 1) : 0) : 0);
      // (A′/A there; a segment from a sphere's centre, where A vanishes and the grid takes its middle's, is right to its order)
      const a1 = A && grid.area[g] > 0 && grid.area[g + 1] > 0 ? (grid.area[g + 1] - grid.area[g]) / (hk * grid.segArea[g]) : 0;
      // (a straight grade's at the middle: ε's and D's with what share of themselves they change by per metre, cRef's as −ln cRef, a term of the drift)
      const mid = (x0 + x1) / 2, rise = (p) => (p ? (profileAt(p, x1) - profileAt(p, x0)) / (hk * profileAt(p, mid)) : 0);
      const epsMid = reg.gradeEpsr ? (profileAt(reg.gradeEpsr, mid) * EPS0 * RT) / (FARADAY * FARADAY) : epsHat, e1 = rise(reg.gradeEpsr), Dm = (i) => (reg.grade?.[i]?.D ? profileAt(reg.grade[i].D, mid) : mat.D[i]), d1 = (i) => rise(reg.grade?.[i]?.D), r1 = (i) => rise(reg.grade?.[i]?.cRef);
      if (epsHat > 0) turn[g] = -((mobile[k] + mobile[k + 1]) / 2 + fixed(mid)) / epsMid + ((a1 + e1) * ws.rate[M.disp[g]]) / epsMid;
      const steep = (i) => (ex ? (ex[i].v[k + 1] - ex[i].v[k]) / hk : 0) - (reg.velocity ? reg.velocity / Dm(i) : 0), bend = (i) => (ex ? (ex[i].d2[k] + ex[i].d2[k + 1]) / 2 : 0) + (reg.grade?.[i]?.cRef ? r1(i) * r1(i) : 0);
      if (epsHat > 0 && k >= k0 && k < k1) {
        const qL = mobile[k], qR = mobile[k + 1];
        curve = turn[g];
        // (the expansion's size: how far each node's charge bows φ̂ over the cell)
        for (let q = k; q <= k + 1; q++) {
          const size = (hk * hk * Math.abs(net[q])) / epsMid, at = q !== k0 && q !== k1 ? 'inside' : own ? 'past' : 'end';
          if (at !== 'inside' && size > Math.max(bow.end, bow.past)) bow.node = g0 + q;
          bow[at] = Math.max(bow[at], size);
        }
        // the fixed charge's share of the displacement, its table's kinks and all
        const doped = table ? (tableMoment(table, mid, x1, 1, x1) + tableMoment(table, x0, mid, 1, x0)) / (hk * FARADAY) : 0;
        b[M.disp[g]] = (-hk * (qR - qL)) / 24 + doped + (a1 ? (hk * hk * a1 * (net[k] + net[k + 1])) / 48 : 0) + (e1 ? gradeDefect(hk, ws.rate[M.disp[g]], 0, e1, (net[k] + net[k + 1]) / 2) : 0);
      } else if (ions.length && !(epsHat > 0)) {
        // Σ z_i c_i + held = 0 at every point and c_i′ = −N_i/D_i − c_i·ψ_i′ give φ̂′, and once more φ̂″
        let S = (stiff[g] + stiff[g + 1]) / 2, G = 0, G1 = 0, Mu = 0; // (a plate's charge answers φ̂ as an ion's does)
        const fluxOf = (i) => ws.rate[M.flux[g * ns + i]], mob = ions.filter((i) => mat.D[i] > 0), m1 = new Map();
        const grade = (i) => { const p = reg.grade?.[i]?.mu0; return (p ? (profileAt(p, x1) - profileAt(p, x0)) / (RT * hk) : 0) - r1(i); };
        for (const i of mob) {
          const cm = (c[i][k] + c[i][k + 1]) / 2;
          m1.set(i, grade(i) + steep(i));
          S += z(i) * z(i) * cm; G += (z(i) * fluxOf(i)) / Dm(i); G1 += (z(i) * ((before(i) + after(i)) / 2 - (a1 + d1(i)) * fluxOf(i))) / Dm(i); Mu += z(i) * m1.get(i) * cm;
        }
        // (a table bends at its points alone: the change of its slope across the segment)
        const tilt = (x) => (table ? (fixed(x + hk / 1024) - fixed(x)) / (hk / 1024) : 0);
        const E1 = ((still[k + 1] - still[k] + fixed(x1) - fixed(x0)) / hk - G - Mu) / S;
        let S1 = 0, Mu1 = 0;
        for (const i of mob) {
          const cm = (c[i][k] + c[i][k + 1]) / 2, c1 = -fluxOf(i) / Dm(i) - cm * (z(i) * E1 + m1.get(i));
          S1 += z(i) * z(i) * c1; Mu1 += z(i) * (m1.get(i) * c1 + cm * bend(i));
        }
        if (S > 0) curve = ((bent[k] + bent[k + 1]) / 2 + (tilt(x1 - hk / 1024) - tilt(x0)) / hk - G1 - Mu1 - E1 * S1) / S;
      }
      // (a level held from a point inside the segment on: in a strictly neutral region φ̂ has a corner there, its slopes and curvatures the segments' either
      // side. Over the grid's straight line it is lift at the corner and, on the whole segment's mean, rise)
      const cutAt = !(epsHat > 0) && k > 0 && k < m - 2 ? here.map((i) => L.channels[M.flux[g * ns + i]]?.cut).map((q) => q && (q.L ?? q.R)).find((x) => x !== null && x !== undefined) : undefined;
      const corner = cutAt === undefined || !drop?.[k - 1] || !drop[k + 1] ? null : (() => {
        // (each side's slope carried to the corner along its own curvature, from the two segments nearest)
        const slope = (q) => affine(drop[q], state.u, state.uLo, V, acc) / (z(ion) * h[q]), middle = (q) => grid.x[g0 + q] + h[q] / 2;
        const side = (near, far) => { const at = slope(near), turn = drop[far] ? (slope(far) - at) / (middle(far) - middle(near)) : 0; return [at + turn * (cutAt - middle(near)), turn]; };
        const [before, left] = side(k - 1, k - 2), [after, right] = side(k + 1, k + 2), t = (cutAt - x0) / hk;
        const under = (q) => (q * q) / 4 - (q * q * q) / 6; // (∫₀^q t(1 − t)/2 dt)
        return { left, right, lift: t * (1 - t) * hk * (before - after - (hk * (t * left + (1 - t) * right)) / 2), rise: (hk * t * (1 - t) * (before - after)) / 2 - hk * hk * (left * under(t) + right * under(1 - t)) };
      })();
      for (const i of here) {
        const ci = M.flux[g * ns + i];
        if (ci < 0 || !loose(i)) continue;
        const { inputs, law, cut } = L.channels[ci], P = affine(inputs[inputs.length - 1], state.u, state.uLo, V, acc) + (ex || law === sgFlow ? hk * steep(i) : 0), sL = before(i), sR = after(i);
        // (a link cut at a held window's edge runs over a part of the segment: its flux there, at the box's end)
        if (cut && (cut.L ?? cut.R) !== null) {
          const lo = cut.L ?? x0, hi = cut.R ?? x1;
          b[ci] = fluxDefect(hi - lo, ws.rate[ci], P, z(i) * (corner ? (cut.L === null ? corner.left : corner.right) : curve) + bend(i), (sL + sR) / 2, (sR - sL) / hk) + ((sL + sR) / 2) * ((x0 + x1) / 2 - (lo + hi) / 2);
          const held = cut.L === null ? 1 : 0, at = L.channels[ci].offset;
          if (corner) b[ci] += z(i) * corner.lift * (ws.slopes[at + 3] * (held ? 1 : -1) - ws.slopes[at + held]);
          continue;
        }
        b[ci] = fluxDefect(hk, ws.rate[ci], P, (corner ? 0 : z(i) * curve) + bend(i), (sL + sR) / 2, (sR - sL) / hk);
        if (corner) b[ci] -= ws.rate[ci] * z(i) * corner.rise;
        // (where a port's window starts or stops within the segment, what it spreads is no straight line)
        for (const { from, to, g0: q0, values, ends } of spreading[r]) for (const [j, nu] of ends) if (j === i && ((from > x0 + 1e-9 * hk && from < x1 - 1e-9 * hk) || (to > x0 + 1e-9 * hk && to < x1 - 1e-9 * hk))) {
          const at = (q) => values[Math.max(0, Math.min(values.length - 1, g + q - q0))], mean = (at(0) + at(1)) / 2, covered = Math.min(1, (Math.min(x1, to) - Math.max(x0, from)) / hk);
          b[ci] += nu * (sourceDefect(x0, hk, P, (p, q) => mean * Math.max(0, Math.min(q, to) - Math.max(p, from)), [from, to]) - fluxDefect(hk, 0, P, 0, mean * covered, ((at(1) - at(0)) * covered) / hk));
        }
        if (a1) b[ci] += shellDefect(hk, ws.rate[ci], P, a1, (sL + sR) / 2);
        if (d1(i)) b[ci] += gradeDefect(hk, ws.rate[ci], P, d1(i), (sL + sR) / 2);
        for (const { lt, beam, multiple } of lights) {
          const nu = lt.makes.reduce((t, q) => (q.i === i ? t + q.nu : t), 0);
          if (nu) b[ci] += nu * multiple * beamDefect(beam, x0, hk, P);
        }
      }
    }
  });
  // (an end whose box holds no charge to speak of, a neutral contact's, has no layer, whatever its Debye length)
  const most = ends.reduce((v, q) => Math.max(v, q.held), 0), content = ends.reduce((v, q) => v + q.content / 2, 0);
  for (const q of ends) if (q.charge > 1e-2 * most && q.charge > 1e-9 * content) bow.debye = Math.max(bow.debye, q.debye);
  return { b, a, charge, bow, turn };
}

// sinh(a)/a over sinh(b)/b, at any size of either
export function sinhcRatio(a, b) {
  const A = Math.abs(a), B = Math.abs(b), small = (x) => x < 1e-4, over = (x) => (small(x) ? (1 + (x * x) / 6) * Math.exp(-x) : -Math.expm1(-2 * x) / (2 * x));
  return (Math.exp(A - B) * over(A)) / over(B);
}

// A light's share of a segment's b. Where one run holds the segment the light falls as e^{−qt} across it (q = αh, −αh
// for a beam from the right), v at its middle: −⟨∫_mid^x⟩ = −(vh/q)·(1 − S((P − q)/2)/S(P/2)), S(x) = sinh(x)/x, or at a small
// q, where that cancels, the source and its slope. Where it starts or stops inside, its integral.
export function beamDefect({ from, to, alpha, runs, at, total }, x0, h, P) {
  const x1 = x0 + h;
  if (!(x1 > from && x0 < to)) return 0;
  if (runs.some(([a, b]) => a <= x0 && x1 <= b)) {
    const { value, slope } = at(x0 + h / 2);
    if (!(alpha * h >= 0.05)) return fluxDefect(h, 0, P, 0, value, slope);
    const q = slope < 0 ? alpha * h : -alpha * h;
    return -((value * h) / q) * (1 - sinhcRatio((P - q) / 2, P / 2));
  }
  const clipped = (a, b) => { const lo = Math.max(a, from), hi = Math.min(b, to); return hi > lo ? total(lo, hi) : 0; };
  return sourceDefect(x0, h, P, clipped, [from, to]);
}

/** τ on every physical row (the n solved rows, then the readbacks), from b, a and charge: before a
 * terminal's row takes its supplies (raw), and after (assembled). channels, stores: those that miss anything. */
export function assembleDefect(L, { b, a }, fixedMoment = [], channels = L.channels, stores = L.stores) {
  const n = L.n, hi = new Float64Array(L.nRows ?? n + L.readbacks.length), lo = new Float64Array(hi.length), two = new Float64Array(2);
  const add = (r, w, v, vLo = 0) => { two[0] = hi[r]; two[1] = lo[r]; addTerm(two, w, v, vLo); hi[r] = two[0]; lo[r] = two[1]; };
  for (const c of channels) if (c.slot < 0 && b[c.index] !== 0) for (const e of c.ends) add(e.row, e.nu, b[c.index]);
  for (const st of stores) if (st.gauss >= 0 && a[st.index] !== 0) add(st.gauss, st.charge, a[st.index]);
  for (const [row, v] of fixedMoment) add(row, 1, v);
  // (filled by loops: from's callback costs more than the solve, and a swapped cell asks for ten of these)
  const rounded = (length) => { const v = new Float64Array(length); for (let r = 0; r < length; r++) v[r] = hi[r] + lo[r]; return v; }, raw = rounded(hi.length);
  L.terminalSlot.forEach((ts, t) => {
    if (ts < 0) return;
    for (const rb of L.readbacks) if (rb.terminal === t && rb.kind === 'supply') add(ts, rb.gauge, hi[rb.index], lo[rb.index]);
    for (const [r, w] of L.terminalFold[t]) add(ts, w, hi[r], lo[r]);
  });
  return { raw, assembled: rounded(n) };
}

/** Each law's row: what its target misses (target, zero where the amount is the question's own) less what its
 * amount does. The amounts are facts.js stateFacts's, stretch by stretch and terminal by terminal. */
export function lawDefect(model, laws, a, raw, target = null) {
  const L = model.layout, D = model.facts, miss = new Float64Array(D.ns + D.nt);
  for (const st of L.stores) if (st.row >= 0 && st.row < L.n && D.stretches.id[st.row] >= 0) miss[D.stretches.id[st.row]] += a[st.index];
  for (const st of L.stores) if (st.terminal >= 0) miss[D.ns + st.terminal] += st.charge * a[st.index];
  for (const rb of L.chargeReadbacks) miss[D.ns + rb.terminal] -= raw[rb.index];
  for (const st of L.stores) if (st.row >= L.n) miss[D.ns + L.readbacks[st.row - L.n].terminal] += st.charge * a[st.index];
  return Float64Array.from(laws, (law) => {
    // (an amount kept within one box, a trap's sites, is kept at each point: no integral)
    const boxes = new Set(law.terms.map(({ store }) => store.box));
    if (boxes.size === 1 && !boxes.has(undefined)) return 0;
    let q = 0;
    for (const [s, w] of law.w) q += w * ((target ? target[s] : 0) - miss[s]);
    return q;
  });
}

// The definition's c0 of a store's species, integrated over its box; NaN where it is one number (the seed is exact).
// (a c0 may be any function of x: 32 midpoints a box, and a table's own points)
function seedIntegral(spec, st) {
  const { grid, regions } = spec, g = st.box, r = grid.nodeRegion[g], p = regions[r].c0Profile?.[st.species];
  if (!p || !Number.isFinite(st.seed)) return NaN;
  const x = grid.x[g], lo = g > grid.regionStart[r] ? x - grid.segLength[g - 1] / 2 : x, hi = g < grid.regionEnd[r] ? x + grid.segLength[g] / 2 : x;
  if (p.x) return tableMoment(p, lo, hi);
  let sum = 0;
  for (let q = 0; q < 32; q++) sum += (c0At(regions[r], st.species, lo + ((hi - lo) * (q + 0.5)) / 32) * (hi - lo)) / 32;
  return sum;
}

// What a cold start's amounts miss of the definition's c0, per stretch and terminal (steady.js seedTotal).
function seedMiss(model) {
  const { spec, layout: L, facts: D } = model, out = new Float64Array(D.ns + D.nt);
  for (const st of L.stores) {
    if (st.row < 0 || !/^region:/.test(st.record)) continue;
    const miss = seedIntegral(spec, st) - st.seed;
    if (!Number.isFinite(miss)) continue;
    if (st.row < L.n) out[D.stretches.id[st.row]] += miss; else out[D.ns + L.readbacks[st.row - L.n].terminal] += st.charge * miss;
  }
  return out;
}

// The amounts a cold start keeps within one box (a trap's states, a catalyst's sites): at each point they are the
// definition's, so at a node the grid has them right, and between nodes it has what the node holds. → (box, species)
// → { density (mol/m³ at the node), miss: the definition's amount over the box, over the node's, less 1 } of the law
// one of the species is in, or undefined. Such a box's stores, and the rates of what its sites take part in, go as them.
function siteMisses(model, laws) {
  const { spec, layout: L } = model, { grid } = spec, at = new Map();
  for (const { terms, w } of laws) {
    const stores = terms.map(({ store }) => store), box = stores[0]?.box;
    if (box === undefined || stores.some((st) => st.box !== box || !/^region:/.test(st.record) || !(st.row < L.n))) continue;
    const weight = new Map(w);
    let seed = 0, whole = 0;
    for (const st of stores) { const x = weight.get(model.facts.stretches.id[st.row]) ?? 0, v = seedIntegral(spec, st); seed += x * st.seed; whole += x * (Number.isFinite(v) ? v : st.seed); }
    if (!(seed > 0) || whole === seed) continue;
    for (const st of stores) at.set(`${box}:${st.species}`, { density: seed / grid.vol[box], miss: whole / seed - 1 });
  }
  return at.size ? (g, of) => { for (const i of of) { const q = at.get(`${g}:${i}`); if (q) return q; } return undefined; } : null;
}

/** J·e = τ, on the rows the live factor was made of: border.pack (steady.js) with b in the rates' place. Each
 * row to 1e-12 of its terms; or, where one's terms are rounding, to the floor Newton itself takes it at. */
export function solveDefect({ model, ws, laws, op, plan, border, opts }, { b }, assembled, tauLaw) {
  const L = model.layout, n = L.n, rhs = new Float64Array(plan.size), out = new Float64Array(plan.size);
  const none = new Float64Array(n); // (a slot's transfer is an unknown: it misses nothing)
  const balance = new Float64Array(n);
  for (let r = 0; r < n; r++) balance[r] = -assembled[r];
  if (border) border.pack({ F: balance, rate: b }, none, none, tauLaw, rhs);
  else plan.packRhs(assembled, tauLaw, rhs);
  const solve = (atol) => op.solve(rhs, out, { rtol: 1e-12, atol, xtol: Infinity, allowRefactor: false });
  let report = solve(0);
  if (!report.ok && opts) {
    const atol = new Float64Array(plan.size);
    floors(L, ws, opts, atol);
    if (border) border.pack({ F: balance, rate: b, coefJ: ws.coefJ }, none, none, tauLaw, rhs, opts, atol);
    for (const law of laws) if (!law.local) atol[law.row] = opts.atolRT;
    report = solve(atol);
  }
  if (!report.ok) return { reason: `its linear solve: ${report.reason}` };
  const e = out.subarray(0, n);
  for (let k = 0; k < n; k++) if (!Number.isFinite(e[k])) return { reason: 'its linear solve is not finite' };
  return { e };
}

// Where a level held by a port's window stops inside a region with ε > 0, φ̂ turns a corner there that the region's charge fills in over a Debye length, which
// no form here follows (at rest there is no corner). And where a plate stops inside a strictly neutral region, the ions that answer its charge jump, and their
// profiles have no slope there: no matter where its charge is under a hundredth of theirs (a membrane's), and not followed past that (a transistor's
// gate over a part of its channel). Either in words, or null.
function crossed({ spec, layout: L }, ws, M) {
  const { grid, species, regions, materials } = spec;
  for (const { name, region, spreads } of M.ports) if (!(materials[regions[region].material].epsr > 0)) for (const list of spreads) {
    const ends = [list[0], list[list.length - 1]].filter(({ g }, side) => g !== (side ? grid.regionEnd[region] : grid.regionStart[region]));
    for (const { q, g, w } of list[0].ends ? [] : ends) {
      const ions = species.reduce((t, s, i) => t + (M.store[g * M.ns + i] < 0 ? 0 : (Math.abs(s.z) * ws.amount[M.store[g * M.ns + i]]) / grid.vol[g]), 0);
      if (Math.abs(ws.amount[q.index]) / w > 1e-2 * ions) return `a plate that stops inside '${regions[region].name}' ('${name}')`;
    }
  }
  for (const { region, held } of M.ports) if (materials[regions[region].material].epsr > 0) for (const [i, nodes] of held.entries()) {
    if (!nodes) continue;
    for (const seg of [nodes[0] > grid.regionStart[region] ? nodes[0] - 1 : -1, nodes[1] < grid.regionEnd[region] ? nodes[1] : -1]) {
      const c = seg < 0 ? null : L.channels[M.flux[seg * M.ns + i]];
      // (its rate beside its slope along the level difference that drives it, the last input but one)
      if (c && Math.abs(ws.rate[c.index]) > 1e-6 * Math.abs(ws.slopes[c.offset + c.inputs.length - 2])) return `${species[i].name} passing the edge of a port's window inside '${regions[region].name}', where ε > 0`;
    }
  }
  return null;
}

// The nodes where the mobile ions are under a third of the charge that can't move: 1 there.
function starved({ spec }, ws, M) {
  const { grid, species, regions, materials } = spec, out = new Uint8Array(grid.nNodes);
  for (let g = 0; g < grid.nNodes; g++) {
    const reg = regions[grid.nodeRegion[g]], mat = materials[reg.material];
    if (mat.conductor || !(mat.epsr > 0)) continue;
    let still = (reg.fixedProfile ? profileAt(reg.fixedProfile, grid.x[g]) : reg.fixedCharge) / FARADAY, free = 0;
    for (let i = 0; i < M.ns; i++) {
      const st = M.store[g * M.ns + i], q = st < 0 ? 0 : (species[i].z * ws.amount[st]) / grid.vol[g];
      if (mat.D[i] > 0) free += Math.abs(q); else still += q;
    }
    if (free < Math.abs(still) / 3) out[g] = 1;
  }
  return out;
}

// Whether a state holds the amounts a cold start takes from the definition's c0 (steady.js seedTotal), each to 1e-12 of its
// terms: a solve from one, its controls moved, misses of a c0 profile what the cold one did.
function holdsSeeds({ model, state, laws }) {
  const { spec, layout: L, facts: D } = model;
  if (!spec.regions.some((q) => q.c0Profile?.some(Boolean)) || state.targets?.length !== laws.length) return false;
  const total = new Float64Array(D.ns + D.nt);
  for (const st of L.stores) if (st.row >= 0) {
    const seed = Number.isFinite(st.seed) ? st.seed : st.isotherm ? 0 : NaN;
    if (st.row < L.n) total[D.stretches.id[st.row]] += seed; else total[D.ns + L.readbacks[st.row - L.n].terminal] += st.charge * seed;
  }
  return laws.every((law, j) => {
    let q = 0, size = 0;
    for (const [s, w] of law.w) if (w) { q += w * total[s]; size += Math.abs(w * total[s]); }
    return Math.abs(state.targets[j] - q) <= 1e-12 * size;
  });
}

export function gridError(accepted, { cold = holdsSeeds(accepted) } = {}) {
  const { model, state, ws, laws } = accepted, L = model.layout, M = mapOf(model);
  if (M.declined.length) return { ok: false, reason: `no estimate: ${M.declined.join('; ')}`, declined: M.declined };
  const past = crossed(model, ws, M);
  if (past) return { ok: false, reason: `no estimate: ${past}`, declined: [past] };
  const sites = cold ? siteMisses(model, laws) : null, target = cold ? seedMiss(model) : null;
  // e for what a set of primitives misses (held: the amounts the laws count, where they aren't the rows' own)
  const correct = (p, { moment = [], target = null, held = p.a, channels, stores } = {}) => {
    const { raw, assembled } = assembleDefect(L, p, moment, channels, stores);
    for (const r of M.neutral) { raw[r] = 0; if (r < L.n) assembled[r] = 0; }
    return { raw, ...solveDefect(accepted, p, assembled, lawDefect(model, laws, held, raw, target)) };
  };
  const all = (p) => { const moment = []; p.charge.forEach((v, g) => { if (v !== 0 && M.gauss[g] >= 0) moment.push([M.gauss[g], v]); }); return correct(p, { moment, target }); };
  const cells = layeredCells(model, ws, M);
  let p = null;
  if (cells.length) {
    p = primitives(model, state, ws, sites, cells.kept);
    const none = { a: new Float64Array(L.stores.length), b: new Float64Array(L.channels.length) }, flat = new Float64Array(L.n + L.readbacks.length), one = (like, q) => { const v = like.slice(); if (q) v[q.index] = 1; return v; };
    // (one mol of a Gauss row's charge, of an amount as the laws count it, or of a channel's transfer)
    const push = ({ row, store, channel }) => correct({ a: none.a, b: one(none.b, channel) }, { moment: row === undefined ? [] : [[row, 1]], held: one(none.a, store), channels: channel ? [channel] : [], stores: [] }).e;
    if (!swapCells(accepted, p, cells, { start: () => all(p).e, push, counted: (store) => lawDefect(model, laws, one(none.a, store), flat) })) p = null;
  }
  const layers = [];
  const swapped = p !== null;
  p ??= primitives(model, state, ws, sites);
  let { raw, e, reason } = all(p);
  // (the rates inside the cells, at the levels that gives)
  if (!reason && ratesWithin(model, state, ws, M, p.turn, p.b, e)) ({ raw, e, reason } = all(p));
  if (reason) return { ok: false, reason: `no estimate: ${reason}`, declined: ['the linear solve'] };
  // how far the linear part goes
  let largest = 0, node = -1;
  // (but for a carrier's level where the charge that can't move outweighs all that can, a depletion layer's: 10⁻¹⁷ of one kind beside 10⁻⁴ of the other,
  // it moves by RT and bends no field, and what it does to a rate is read through the cells, cell-rate.js)
  const depleted = starved(model, ws, M), reach = (v, g) => { if (Math.abs(v) > largest) { largest = Math.abs(v); if (g >= 0) node = g; } };
  if (swapped) {
    const solved = new Set(cells.map((q) => q.outer)), acc = new Float64Array(2), shift = (st) => evaluateForm(st.inputs[0].form, e, null, acc);
    for (const st of L.stores) if (M.store[st.box * M.ns + st.species] === st.index && st.law === ideal && !solved.has(st.box) && !depleted[st.box]) reach(shift(st), st.box);
    for (const { region, outer, eps, z, left, right } of cells) {
      const length = (list) => Math.sqrt(eps / list.reduce((t, st, i) => t + (z[i] * z[i] * ws.amount[st.index] * Math.exp(shift(st))) / model.spec.grid.vol[st.box], 0));
      const debye = Math.min(length(left), length(right)), at = layers.find((q) => q.region === region);
      if (!at) layers.push({ region, node: outer, debye }); else if (debye < at.debye) Object.assign(at, { node: outer, debye });
    }
  } else for (let k = 0; k < L.n; k++) if ((L.kind[k] === 'level' && !depleted[L.node[k]]) || L.kind[k] === 'phi' || L.kind[k] === 'V') reach(e[k], L.node[k]);
  const rates = new Map();
  const { regions, materials, species: kinds, grid: { nodeRegion } } = model.spec, fielded = regions.map((q) => materials[q.material].epsr > 0);
  for (const { c, k, g, ends } of M.bulk) {
    if (!fielded[nodeRegion[g]] || !ends.some(([i]) => kinds[i].z !== 0) || follows(M, model, { g, ends })) continue;
    if (!rates.has(k)) rates.set(k, { gross: 0, total: 0, most: 0, node: -1 });
    const q = rates.get(k), moved = Math.abs(p.b[c.index]);
    q.gross += moved; q.total += Math.abs(ws.rate[c.index]);
    if (moved > q.most) { q.most = moved; q.node = g; }
  }
  const peaks = [...rates].map(([k, q]) => ({ key: `bulk ${k}`, share: q.total > 0 ? q.gross / q.total : 0, node: q.node }));
  // (and what a port spreads: wide, against its supply of what it passes)
  for (const { name, spreads } of M.ports) for (const list of spreads) {
    const outside = list[0].q.ends?.map((end) => L.readbacks[end.row - L.n]).find((rb) => rb && rb.node < 0);
    if (!outside || !kinds[outside.species]) continue;
    let gross = 0, total = 0, most = 0, at = -1;
    for (const { q, g } of list) { const moved = Math.abs(p.b[q.index]); gross += moved; total += Math.abs(ws.rate[q.index]); if (moved > most) { most = moved; at = g; } }
    peaks.push({ key: `${name} supply ${kinds[outside.species].name}`, share: total > 0 ? gross / total : 0, node: at, port: name });
  }
  return { ok: true, readings: readingErrors(accepted, p, raw, e), largest, node, bow: p.bow, peaks, target: cold ? 'c0' : 'kept', correction: e, layers };
}

// Each reading's signed error: its own defect less its change along e.
export function readingErrors({ model, ws, drive }, { b, a, charge }, raw, e) {
  const { spec, layout: L, terminals, VT } = model, { species } = spec, M = mapOf(model), out = new Map(), acc = new Float64Array(2);
  const [amps, coulombs, moles] = spec.geometry && spec.geometry.type !== 'planar' ? ['A', 'C', 'mol/s'] : ['A/m²', 'C/m²', 'mol/(m²·s)'];
  const put = (key, kind, error, unit) => out.set(key, { kind, error: error + 0, unit }); // (+ 0: no −0)
  const along = (q) => { // (a channel's rate or a store's amount, along e)
    let sum = 0;
    for (let k = 0; k < q.inputs.length; k++) sum += ws.slopes[q.offset + k] * evaluateForm(q.inputs[k].form, e, null, acc);
    return sum;
  };
  const rateError = (c) => -(b[c.index] + (c.slot >= 0 ? e[c.slot] : along(c)));
  // the held boxes' completed balances
  const back = Array.from(L.readbacks, () => new Float64Array(2));
  L.stencils.Jr.forEach(({ scatter, form }, j) => {
    const v = ws.coefJr[j] * evaluateForm(form, e, null, acc);
    for (let k = 0; k < scatter.slots.length; k++) addTerm(back[scatter.slots[k]], -scatter.weights[k], v, 0);
  });
  const heldError = L.readbacks.map((rb, h) => { addTerm(back[h], 1, raw[rb.index], 0); return back[h][0] + back[h][1]; });
  // currents: a source's reads its own channel; held at a voltage, the supplies', read (two terminals, one
  // steady current) at the segment where the carriers' terms are least, as terminal-cuts.js reads a row
  const current = new Float64Array(terminals.length), sourced = new Uint8Array(terminals.length);
  L.readbacks.forEach((rb, h) => { if (rb.kind === 'supply') current[rb.terminal] += FARADAY * rb.gauge * heldError[h]; });
  for (const { c, t, nu } of M.ends) { current[t] = FARADAY * nu * rateError(c); sourced[t] = 1; }
  if (terminals.length === 2) {
    if (sourced[0] + sourced[1] === 1) current[sourced[0] ? 1 : 0] = -current[sourced[0] ? 0 : 1];
    else if (!sourced[0]) {
      const { seg, z, channel, slope, at, slot, weight } = M.carry, { slopes } = ws;
      let best = NaN, least = Infinity;
      for (let q = 0; q < seg.length;) {
        let sum = 0, gross = 0;
        for (const g = seg[q]; q < seg.length && seg[q] === g; q++) {
          let v = b[channel[q]];
          for (let j = at[q]; j < at[q + 1]; j++) v += slopes[slope[j]] * weight[j] * e[slot[j]];
          sum -= z[q] * v; gross += Math.abs(z[q] * v);
        }
        if (gross < least) { least = gross; best = sum; }
      }
      if (Number.isFinite(best)) { current[0] = FARADAY * best; current[1] = -current[0]; }
    }
  }
  const kinds = drive.terminalKinds ?? [];
  const charged = new Float64Array(terminals.length);
  L.stencils.Mq.forEach(({ scatter, form }, j) => { const v = ws.coefMq[j] * evaluateForm(form, e, null, acc); for (let k = 0; k < scatter.slots.length; k++) charged[scatter.slots[k]] -= scatter.weights[k] * v; });
  for (const rb of L.chargeReadbacks) charged[rb.terminal] += raw[rb.index];
  for (const st of L.stores) if (st.terminal >= 0) charged[st.terminal] -= st.charge * a[st.index];
  terminals.forEach((t, k) => {
    put(`${t.name} current`, 'current', !sourced[k] && forcedCurrent(L, model.facts, kinds, k) ? 0 : current[k], amps);
    put(`${t.name} V`, 'voltage', L.terminalSlot[k] >= 0 ? -VT * e[L.terminalSlot[k]] : 0, 'V');
    put(`${t.name} charge`, 'charge', FARADAY * charged[k], coulombs);
  });
  const into = (key, kind, v, unit) => { const at = out.get(key); if (at) at.error += v; else put(key, kind, v, unit); };
  L.readbacks.forEach((rb, h) => { if (rb.kind === 'supply' && rb.species >= 0) into(`${terminals[rb.terminal].name} supply ${species[rb.species].name}`, 'supply', heldError[h], moles); });
  const bulk = new Map();
  for (const { c, k } of M.bulk) bulk.set(k, (bulk.get(k) ?? 0) + c.scale * rateError(c));
  for (const [k, v] of bulk) put(`bulk ${k}`, 'reaction', v, moles);
  for (const { name } of M.light) if (!out.has(`light ${name}`)) put(`light ${name}`, 'reaction', 0, moles); // (each box takes its exact dose)
  for (const { c, key } of M.faces) into(key, 'reaction', c.scale * rateError(c), moles);
  for (const [record, list] of M.stored) {
    let q = 0;
    for (const st of list) q += st.charge * (a[st.index] + along(st));
    put(`${record} stored`, 'stored', -FARADAY * q, coulombs);
  }
  charge.forEach((v, g) => { if (v !== 0) into(`region:${spec.grid.nodeRegion[g]} stored`, 'stored', -FARADAY * v, coulombs); });
  return out;
}
