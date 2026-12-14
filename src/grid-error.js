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
import { sg, linear, ideal, constant } from './constitutive.js';
import { profileAt, c0At } from './definition.js';
import { lightBeam } from './features.js';
import { forcedCurrent } from './facts.js';
import { floors } from './row-floor.js';
import { layeredCells, swapCells } from './wall-cell.js';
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

// A grade this module reads: μ° alone, one straight line across the region (ψ is then bowed by φ̂ alone).
function straight(p, a, b) {
  const va = profileAt(p, a), vb = profileAt(p, b), size = Math.max(Math.abs(va), Math.abs(vb), Math.abs(vb - va));
  return Array.from(p.x).every((x) => !(x > a && x < b) || Math.abs(profileAt(p, x) - (va + ((vb - va) * (x - a)) / (b - a))) <= 1e-12 * size);
}
const flat = (p, a, b) => straight(p, a, b) && profileAt(p, a) === profileAt(p, b);

const LAWS = { sg, ohm: linear, disp: linear };
function refusals(model) {
  const { spec, layout: L } = model, out = new Set(), { grid } = spec;
  if (spec.geometry && spec.geometry.type !== 'planar') out.add('a varying cross-section');
  spec.regions.forEach((reg, r) => {
    const mat = spec.materials[reg.material], a = grid.x[grid.regionStart[r]], b = grid.x[grid.regionEnd[r]], at = `in '${reg.name}'`;
    if (mat.conductor) { if (mat.inserted) out.add(`a host's inserted species ${at}`); return; }
    if (mat.ms) out.add(`Maxwell–Stefan transport ${at}`);
    if (mat.models?.length) out.add(`a statistics model ${at}`);
    if (reg.velocity) out.add(`a flow ${at}`);
    if (reg.mixing) out.add(`eddy mixing ${at}`);
    if (reg.gradeEpsr && !flat(reg.gradeEpsr, a, b)) out.add(`a graded permittivity ${at}`);
    for (const g of reg.grade ?? []) {
      if (g?.D && !flat(g.D, a, b)) out.add(`a graded D ${at}`);
      if (g?.cRef && !flat(g.cRef, a, b)) out.add(`a graded cRef ${at}`);
      if (g?.mu0 && !straight(g.mu0, a, b)) out.add(`a curved μ° grade ${at}`);
    }
    if (grid.regionEnd[r] - grid.regionStart[r] < 2) out.add(`fewer than two cells ${at}`);
  });
  for (const p of spec.ports ?? []) out.add(`a port ('${p.name}')`);
  // every channel and store is a kind read below, under the law it is read as
  for (const c of L.channels) {
    if (/^(face|contact|reaction|light):/.test(c.record)) continue;
    const kind = /^segments:/.test(c.record) ? c.id.slice(0, c.id.indexOf('@')) : null;
    if (kind && LAWS[kind] === c.law) continue;
    if (/^port:/.test(c.record) || out.size) continue; // (named above)
    out.add(`a channel this module doesn't know (${c.record} › ${c.id})`);
  }
  for (const st of L.stores) {
    if (/^(face|contact|port):/.test(st.record)) continue;
    if (/^region:/.test(st.record) && (st.law === ideal || st.law === constant)) continue;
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
  const bulk = [], light = [];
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
    else if ((m = /^light@(.*):(\d+)$/.exec(c.id))) light.push({ c, name: m[1], g: +m[2] });
  }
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
    carry.seg.push(g); carry.z.push(species[i].z); carry.channel.push(c.index); carry.at.push(carry.slot.length);
  }
  for (const k of ['seg', 'z', 'channel', 'slope', 'at', 'slot']) carry[k] = Int32Array.from(carry[k]);
  carry.weight = Float64Array.from(carry.weight);
  M = { ns, store, flux, disp, gauss, bulk, light, ends, faces, stored, neutral, carry, declined: refusals(model) };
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
  const spread = (g0, values, of, put) => {
    const last = values.length - 1, h = grid.segLength.subarray(g0, g0 + last), at = Array.from(values, (_, k) => of(g0 + k)), on = at.some(Boolean), d = derivatives(h, on ? values.map((v, k) => (at[k] ? v / at[k].density : v)) : values);
    values.forEach((v, k) => put(k, boxMoment(k > 0 ? h[k - 1] : 0, k < last ? h[k] : 0, d.d1[k], d.d2[k]) * (at[k]?.density ?? 1) + (at[k] ? v * grid.vol[g0 + k] * at[k].miss : 0)));
  };
  for (const { r, rate, list } of runs.values()) {
    const channels = new Map(list.map((c) => [+c.id.slice(c.id.indexOf('@') + 1) - grid.regionStart[r], c])), any = list[0];
    const taking = M.bulk.find(({ c }) => c === any).ends.map(([i]) => i);
    spread(grid.regionStart[r], rate, (g) => sites?.(g, taking), (k, v) => { const c = channels.get(k); if (c) b[c.index] = v; });
  }
  regions.forEach((reg, r) => {
    const mat = materials[reg.material];
    if (mat.conductor) return; // (a uniform resistance carrying a constant current: nothing missed)
    const g0 = grid.regionStart[r], g1 = grid.regionEnd[r], m = g1 - g0 + 1, h = grid.segLength.subarray(g0, g1);
    const here = species.map((_, i) => i).filter((i) => M.store[g0 * ns + i] >= 0);
    const c = species.map((_, i) => { if (M.store[g0 * ns + i] < 0) return null; const v = new Float64Array(m); for (let k = 0; k < m; k++) v[k] = ws.amount[M.store[(g0 + k) * ns + i]] / grid.vol[g0 + k]; return v; });
    const epsHat = (mat.epsr * EPS0 * RT) / (FARADAY * FARADAY);
    const own = cut?.[r], [k0, k1] = own ? [own[0] - g0, own[1] - g0] : [0, m - 1];
    for (const i of here) {
      spread(g0 + k0, c[i].subarray(k0, k1 + 1), (g) => sites?.(g, [i]), (k, v) => { a[M.store[(g0 + k0 + k) * ns + i]] = v; });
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
      for (let k = 0; k < m; k++) { net[k] = mobile[k] + fixed(grid.x[g0 + k]); held += Math.abs(net[k]) * grid.vol[g0 + k]; content += all[k] * grid.vol[g0 + k]; }
      if (!own) for (const [k, hk] of [[0, h[0]], [m - 1, h[m - 2]]]) ends.push({ node: g0 + k, charge: Math.abs(net[k]) * grid.vol[g0 + k], held, content, debye: hk * Math.sqrt(ions.reduce((t, i) => t + z(i) * z(i) * c[i][k], 0) / epsHat) });
    }
    const lights = (spec.light ?? []).map((lt) => ({ lt, beam: lightBeam(spec, lt, reg.material), multiple: V[model.terminals.length + L.lights.indexOf(lt.name)] })).filter(({ beam }) => beam);
    for (let k = 0; k < m - 1; k++) {
      const g = g0 + k, hk = h[k], x0 = grid.x[g], x1 = grid.x[g + 1];
      // the sources at the segment's middle and their slopes across it
      let curve = 0; // φ̂″ at the middle
      if (epsHat > 0 && k >= k0 && k < k1) {
        const qL = mobile[k], qR = mobile[k + 1];
        curve = -((qL + qR) / 2 + fixed((x0 + x1) / 2)) / epsHat;
        // (the expansion's size: how far each node's charge bows φ̂ over the cell)
        for (let q = k; q <= k + 1; q++) {
          const size = (hk * hk * Math.abs(net[q])) / epsHat, at = q !== k0 && q !== k1 ? 'inside' : own ? 'past' : 'end';
          if (at !== 'inside' && size > Math.max(bow.end, bow.past)) bow.node = g0 + q;
          bow[at] = Math.max(bow[at], size);
        }
        // the fixed charge's share of the displacement, its table's kinks and all
        const mid = (x0 + x1) / 2;
        const doped = table ? (tableMoment(table, mid, x1, 1, x1) + tableMoment(table, x0, mid, 1, x0)) / (hk * FARADAY) : 0;
        b[M.disp[g]] = (-hk * (qR - qL)) / 24 + doped;
      } else if (ions.length && !(epsHat > 0)) {
        // Σ z_i c_i + held = 0 at every point and c_i′ = −N_i/D_i − c_i·ψ_i′ give φ̂′, and once more φ̂″
        let S = 0, G = 0, G1 = 0, Mu = 0;
        const fluxOf = (i) => ws.rate[M.flux[g * ns + i]], mob = ions.filter((i) => mat.D[i] > 0), m1 = new Map();
        const grade = (i) => { const p = reg.grade?.[i]?.mu0; return p ? (profileAt(p, x1) - profileAt(p, x0)) / (RT * hk) : 0; };
        for (const i of mob) {
          const cm = (c[i][k] + c[i][k + 1]) / 2;
          m1.set(i, grade(i));
          S += z(i) * z(i) * cm; G += (z(i) * fluxOf(i)) / mat.D[i]; G1 += (z(i) * ((s[g * ns + i] + s[(g + 1) * ns + i]) / 2)) / mat.D[i]; Mu += z(i) * m1.get(i) * cm;
        }
        // (a table bends at its points alone: the change of its slope across the segment)
        const tilt = (x) => (table ? (fixed(x + hk / 1024) - fixed(x)) / (hk / 1024) : 0);
        const E1 = ((still[k + 1] - still[k] + fixed(x1) - fixed(x0)) / hk - G - Mu) / S;
        let S1 = 0, Mu1 = 0;
        for (const i of mob) {
          const cm = (c[i][k] + c[i][k + 1]) / 2, c1 = -fluxOf(i) / mat.D[i] - cm * (z(i) * E1 + m1.get(i));
          S1 += z(i) * z(i) * c1; Mu1 += z(i) * m1.get(i) * c1;
        }
        if (S > 0) curve = ((bent[k] + bent[k + 1]) / 2 + (tilt(x1 - hk / 1024) - tilt(x0)) / hk - G1 - Mu1 - E1 * S1) / S;
      }
      for (const i of here) {
        const ci = M.flux[g * ns + i];
        if (ci < 0) continue;
        const P = affine(L.channels[ci].inputs[3], state.u, state.uLo, V, acc), sL = s[g * ns + i], sR = s[(g + 1) * ns + i];
        b[ci] = fluxDefect(hk, ws.rate[ci], P, z(i) * curve, (sL + sR) / 2, (sR - sL) / hk);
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
  return { b, a, charge, bow };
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
  const { raw, e, reason } = all(p);
  if (reason) return { ok: false, reason: `no estimate: ${reason}`, declined: ['the linear solve'] };
  // how far the linear part goes
  let largest = 0, node = -1;
  const reach = (v, g) => { if (Math.abs(v) > largest) { largest = Math.abs(v); if (g >= 0) node = g; } };
  if (swapped) {
    const solved = new Set(cells.map((q) => q.outer)), acc = new Float64Array(2), shift = (st) => evaluateForm(st.inputs[0].form, e, null, acc);
    for (const st of L.stores) if (M.store[st.box * M.ns + st.species] === st.index && st.law === ideal && !solved.has(st.box)) reach(shift(st), st.box);
    for (const { region, outer, eps, z, left, right } of cells) {
      const length = (list) => Math.sqrt(eps / list.reduce((t, st, i) => t + (z[i] * z[i] * ws.amount[st.index] * Math.exp(shift(st))) / model.spec.grid.vol[st.box], 0));
      const debye = Math.min(length(left), length(right)), at = layers.find((q) => q.region === region);
      if (!at) layers.push({ region, node: outer, debye }); else if (debye < at.debye) Object.assign(at, { node: outer, debye });
    }
  } else for (let k = 0; k < L.n; k++) if (L.kind[k] === 'level' || L.kind[k] === 'phi' || L.kind[k] === 'V') reach(e[k], L.node[k]);
  return { ok: true, readings: readingErrors(accepted, p, raw, e), largest, node, bow: p.bow, target: cold ? 'c0' : 'kept', correction: e, layers };
}

// Each reading's signed error: its own defect less its change along e.
export function readingErrors({ model, ws, drive }, { b, a, charge }, raw, e) {
  const { spec, layout: L, terminals, VT } = model, { species } = spec, M = mapOf(model), out = new Map(), acc = new Float64Array(2);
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
    put(`${t.name} current`, 'current', !sourced[k] && forcedCurrent(L, model.facts, kinds, k) ? 0 : current[k], 'A/m²');
    put(`${t.name} V`, 'voltage', L.terminalSlot[k] >= 0 ? -VT * e[L.terminalSlot[k]] : 0, 'V');
    put(`${t.name} charge`, 'charge', FARADAY * charged[k], 'C/m²');
  });
  const into = (key, kind, v, unit) => { const at = out.get(key); if (at) at.error += v; else put(key, kind, v, unit); };
  L.readbacks.forEach((rb, h) => { if (rb.kind === 'supply' && rb.species >= 0) into(`${terminals[rb.terminal].name} supply ${species[rb.species].name}`, 'supply', heldError[h], 'mol/(m²·s)'); });
  const bulk = new Map();
  for (const { c, k } of M.bulk) bulk.set(k, (bulk.get(k) ?? 0) + c.scale * rateError(c));
  for (const [k, v] of bulk) put(`bulk ${k}`, 'reaction', v, 'mol/(m²·s)');
  for (const { name } of M.light) if (!out.has(`light ${name}`)) put(`light ${name}`, 'reaction', 0, 'mol/(m²·s)'); // (each box takes its exact dose)
  for (const { c, key } of M.faces) into(key, 'reaction', c.scale * rateError(c), 'mol/(m²·s)');
  for (const [record, list] of M.stored) {
    let q = 0;
    for (const st of list) q += st.charge * (a[st.index] + along(st));
    put(`${record} stored`, 'stored', -FARADAY * q, 'C/m²');
  }
  charge.forEach((v, g) => { if (v !== 0) into(`region:${spec.grid.nodeRegion[g]} stored`, 'stored', -FARADAY * v, 'C/m²'); });
  return out;
}
