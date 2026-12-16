// particles(r, opts): a result drawn as dots, for the kit (1.x's src/particles.js on a 2.0 result).
// Each dot is a fixed amount of one species, hopping between the cells of a display lattice. The
// hops' one-way rates are set from the result so that, on average, the dots' density is its
// concentration and their net crossing rate is its flux: the dots are a stochastic sample of the
// drift–diffusion solution, not a separate model. Dots are made and unmade by the reactions and a
// port's links (each at its one-way rates) and wherever else the flux diverges (light, a level a port
// holds), and they enter and leave through the contacts and the faces their species cross.
//
// CONTRACT
//
// - r is a 2.0 result with a state (a solve's, an advance's, a branch's), the one its call returned:
//   a copy no longer knows its device, whose D (per node, a graded region's at the node, a host's times its free sites' share), T and
//   reactions' channels the dots need, and is refused, as is a device off a plane (its fluxes are
//   totals through a cross-section, its amounts per area) and a species in a Maxwell–Stefan
//   mixture (no one D). 1.x's particles(sol) took a solution; the options are 1.x's.
// - Across each cell boundary, the one-way fluxes F⁺ (toward +x) and F⁻ are set by their difference,
//   the result's net flux J there, and their product, F⁺F⁻ = F₀², the boundary's exchange. In
//   equilibrium F⁺ = F⁻ = F₀, detailed balance, so the dots settle into the concentration profile
//   whatever F₀ is; F₀ sets only how fast they jitter. Between cells it's Scharfetter–Gummel's:
//   F₀ = (D/h)√(c_K c_K+1)·(d/2)/sinh(d/2), d the step in ψ = μ̄/RT − ln c, which gives a dot in a flat
//   potential the diffusivity D. Where a link passes the species at a rate (a face's permeability or
//   conductance; a contact's conductance, exchange or velocity), the one-way fluxes are the link's
//   own, by detailed balance as a reaction's below: for a permeability r.interfaces[name].oneWay, for
//   a velocity v·c_eq in and v·c out, for a conductance or an exchange (laws of the net alone) the
//   pair of carriers crossing independently, Ussing's ratio. A face the species doesn't pass is
//   closed to it (a metal's face: nothing crosses it but by a reaction).
// - Each reaction, bulk, at a face or at a port, and each port's rate link, makes and unmakes its
//   participants' dots at its one-way rates, read from its compiled channel by detailed balance: F⁺ − F⁻ = r (its rate) and
//   F⁺/F⁻ = e^a (its affinity), so in equilibrium both go on, in balance (∂r/∂a each at a = 0, the
//   exchange rate). Exact for a single step (mass action, Butler–Volmer, Marcus–Hush–Chidsey); for
//   a composite law (SRH's two captures, a rate drawn across a diffuse layer) the step's effective
//   pair; a light's events at its rate. Whatever else the fluxes don't account for, ∂N/∂t − (J_in − J_out) less the reactions'
//   net, is made or unmade in the cell (a port's held level).
// - Through a transient's frames the dots hop and arrive at the new result's rates, which are those at the time's end. Where a reaction,
//   a light or a port makes or unmakes the species, its rates through the frame are those that bring what the dots stand for on
//   average (carried with them, "stands") to the result's N at its end (paced). What is then left is the sampling's, not chemistry:
//   dots added or taken away without an event (settle). Two results can't say what went both ways between them: the events are the
//   least change, each species' own.
// - Where a species is dense, dots would crowd: a cell that would hold more than `cap` of them is
//   drawn as a sea instead (its concentration, shaded), which holds no dots but exchanges them with
//   its neighbours as a contact's reservoir does. So a junction shows its majority carriers as seas
//   and its minority carriers as dots, each one injected, drifting, diffusing and recombining.
import { GAS_CONSTANT } from './constants.js';
import { ownerOf, fromAnotherCopy, anotherCopy } from './api.js';
import { stateModel } from './carry.js';
import { affine } from './assemble.js';
import { levelAt } from './layout.js';
import { gradedAt } from './definition.js';
import { KitError, need, isObj, options } from './kit-error.js';

const ONE_X = "particles takes a result in 2.0: particles(r, opts), r = dev.solve(…) (or an advance's, a branch's; 1.x took a solution)";

// The result as the dots read it, 1.x's solution's fields: x, region, c, mu, D (per node), flux (per
// segment, toward +x), T, time; each face's links, by the face's index (its left region's); each
// contact's links and flux toward +x; a rate link's one-way fluxes there, oneWay[name] = [toward +x,
// toward −x]; and the reactions' and port links' one-way rates of making and unmaking each species at
// each node (mol/(m²·s), through the cross-section).
function view(r, what) {
  need(!(isObj(r) && typeof r.solve === 'function' && r.kind === undefined), ONE_X);
  need(isObj(r) && typeof r.kind === 'string', `${what} takes a result (r = dev.solve(…), or an advance's, a carry's)`);
  need(r.ok, `${what}: the ${r.kind} failed, so it has no state to draw: ${r.reason}`);
  need(r.kind !== 'branch', `${what}: a branch result's points are states, with no profiles to draw: solve from the one you want, dev.solve({ from: br.points[k].state }) (warm at a steady state: it returns at once), and draw that`);
  need(['solve', 'advance', 'carry'].includes(r.kind), `${what}: a${/^[aeiou]/.test(r.kind) ? 'n' : ''} ${r.kind} result holds no state to draw (it reads the state it was given): draw that state's result`);
  const owner = ownerOf(r);
  if (!owner && fromAnotherCopy(r)) throw new KitError(anotherCopy(what, r));
  need(owner, `${what}: this ${r.kind} result is a copy (spread, cloned or posted), which no longer knows its device: pass the result the call returned`);
  const state = r.state, model = stateModel(owner.model, state) ?? owner.model, { spec, layout: L } = model, { grid, species } = spec;
  need(spec.geometry.type === 'planar', `${what}: a planar device's result, not a ${spec.geometry.type} one (its fluxes are totals through a cross-section, the dots' amounts per area)`);
  const nn = grid.nNodes;
  const D = Object.fromEntries(species.map((sp, i) => [sp.name, Float64Array.from({ length: nn }, (_, g) => {
    const reg = spec.regions[grid.nodeRegion[g]], mat = spec.materials[reg.material];
    // (an inserted species hops onto free sites: its one-way rate at rest, host.js hopRate's ∂r/∂a, is D·(1 − θ)·c/h)
    const site = mat.inserted?.get(i);
    if (site) return mat.D[i] * (1 - r.c[sp.name][g] / site.cMax);
    if (mat.conductor || !mat.present?.[i]) return NaN;
    return mat.ms ? NaN : gradedAt(mat, reg, grid.x[g]).D[i];
  })]));
  const interfaces = spec.faces.map((fc) => ({ links: r.interfaces[fc.name]?.links ?? {}, oneWay: {} }));
  const contacts = {};
  for (const side of ['left', 'right']) {
    const t = r.terminals[side];
    contacts[side] = { links: t?.links ?? {}, flux: Object.fromEntries(Object.entries(t?.supply ?? {}).map(([nm, v]) => [nm, side === 'left' ? v : -v])), oneWay: {} };
  }
  // each reaction's and rate link's one-way rates, by detailed balance from its rate and affinity
  const made = Object.fromEntries(species.map((sp) => [sp.name, new Float64Array(nn)]));
  const unmade = Object.fromEntries(species.map((sp) => [sp.name, new Float64Array(nn)]));
  // (the nodes where anything can make or unmake each species)
  const acts = Object.fromEntries(species.map((sp) => [sp.name, new Uint8Array(nn)]));
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {}), acc = new Float64Array(2);
  for (const ch of L.channels) {
    const link = /^(c?link)@(\w+):(\d+)$/.exec(ch.id);
    if (ch.lamp >= 0 && ch.law) {
      // (a light only makes, and unmakes what it bleaches)
      const rate = ch.law.value(ch.params, ch.inputs.map((a) => affine(a, state.u, state.uLo, Vhat, acc)), new Float64Array(ch.inputs.length)) * ch.scale * Vhat[ch.lamp];
      for (const e of ch.ends) {
        const p = levelAt(L, e.row);
        if (!p || p.species >= species.length || !(e.stoich !== 0)) continue;
        acts[species[p.species].name][p.node] = 1;
        (e.stoich > 0 ? made : unmade)[species[p.species].name][p.node] += Math.abs(e.stoich) * rate;
      }
      continue;
    }
    if (!(link || /^((rx|bv|pbv)\d+|plink)@/.test(ch.id)) || !ch.law || !ch.affinity) continue;
    const x = ch.inputs.map((a) => affine(a, state.u, state.uLo, Vhat, acc)), slope = new Float64Array(x.length);
    const k = ch.affinity.input, a = x[k] * ch.affinity.sign, rate = ch.law.value(ch.params, x, slope) * ch.scale;
    // (F⁺ = r/(1 − e^{−a}), F⁻ = F⁺ − r; near a = 0, ∂r/∂a)
    const fwd = Math.abs(a) > 1e-8 ? rate / -Math.expm1(-a) : slope[k] * ch.affinity.sign * ch.scale, bwd = fwd - rate;
    if (!(fwd >= 0 && bwd >= 0)) continue; // (a law with no one-way pair: its net is left to the cell's balance)
    if (link) {
      // (a face's from its left side to its right; a contact's into the device, toward −x at the right)
      const [, type, at, i] = link;
      (type === 'link' ? interfaces : contacts)[at].oneWay[species[i].name] = at === 'right' ? [bwd, fwd] : [fwd, bwd];
      continue;
    }
    for (const e of ch.ends) {
      const p = levelAt(L, e.row);
      if (!p || p.species >= species.length || !(e.stoich !== 0)) continue;
      const nm = species[p.species].name;
      acts[nm][p.node] = 1;
      made[nm][p.node] += e.stoich > 0 ? e.stoich * fwd : -e.stoich * bwd;
      unmade[nm][p.node] += e.stoich > 0 ? e.stoich * bwd : -e.stoich * fwd;
    }
  }
  return {
    x: r.x, region: r.region, regions: spec.regions, species, c: r.c, mu: r.mu, D, flux: r.flux, T: model.RT / GAS_CONSTANT, time: r.time ?? 0,
    interfaces, contacts, made, unmade, acts, state,
    // the nodes where a port holds each species' level, at whatever rate that takes
    held: Object.fromEntries(species.map((sp, i) => [sp.name, new Set(spec.ports.flatMap((p) => (p.links[i]?.type === 'equilibrium' ? p.nodes.map((n) => n.g) : [])))])),
  };
}
// (d/2)/sinh(d/2) = √(B(d)B(−d)).
const shape = (d) => {
  const a = Math.abs(d) / 2;
  if (a < 1e-4) return 1 - (a * a) / 6;
  if (a > 700) return 0;
  return a / Math.sinh(a);
};

/**
 * A swarm of dots: the cells (x0, x1 in m, each one's region), the species drawn, each one's weight
 * (mol/m² per dot), where each is a sea (per cell, 1), the dots, the last step's events (a dot in
 * from or out to a sea, contact or metal, made, unmade, or crossing a face between seas; dir ±1 for a
 * crossing's direction), the dots crossed at each boundary (toward +x, −x) since you last zeroed them,
 * and its clock (s). step(dt) moves it on; update(r) gives it a new result; expected(species) the
 * mean dots per cell. step and update return the swarm.
 * @typedef {{ cells: { x0: number, x1: number, region: number }[], species: string[], weight: Record<string, number>, sea: Record<string, Uint8Array>,
 *   dots: { species: string, cell: number, x: number }[], events: { species: string, kind: 'in' | 'out' | 'made' | 'unmade' | 'cross', x: number, dir?: number }[],
 *   crossed: Record<string, { up: Float64Array, down: Float64Array }>, time: number,
 *   step: (dt: number, opts?: { maxHops?: number }) => Swarm, update: (r: import('./types.js').SolveResult | import('./types.js').AdvanceResult | import('./types.js').CarryResult, opts?: { resample?: boolean }) => Swarm,
 *   expected: (species: string) => Float64Array }} Swarm
 */

// What lies to one side of a cell boundary, for a species.
const NONE = 0, DOT = 1, OUTSIDE = 2; // nothing (closed); a cell of dots; a sea, a contact's reservoir or a metal

/**
 * A swarm of dots sampling a solution's concentrations and fluxes. Amounts are per area (a planar
 * device's). `step(dt)` moves them on in the device's time, at the rates of the solution last
 * given; `update(sol)` gives a new one.
 * @param {import('./types.js').SolveResult | import('./types.js').AdvanceResult | import('./types.js').CarryResult} r a result a device's call returned (it must know its device)
 * @param {object} [opts]
 * @param {string[]} [opts.species] which species (default: every species with a concentration)
 * @param {number} [opts.dots] about how many dots per species (default 200), for the default weight
 * @param {number | Record<string, number>} [opts.weight] amount per dot, mol/m²: one number for every species (so
 *   their dots compare), or { name: weight }; default, each species' total over `dots`
 * @param {number} [opts.cap] the most dots a cell of the asked-for width holds on average before
 *   it's a sea (a density: a wider cell holds more; default ∞)
 * @param {number} [opts.cells] about how many cells across the device (default 120)
 * @param {() => number} [opts.random] a uniform random source in [0, 1) (default Math.random)
 * @returns {Swarm}
 */
export function particles(r, opts) {
  options('particles', opts, ['species', 'dots', 'weight', 'cap', 'cells', 'random']);
  const { species, dots = 200, weight, cap = Infinity, cells = 120, random = Math.random } = opts ?? {};
  let sol = view(r, 'particles');
  const names = species ?? sol.species.map((s) => s.name).filter((nm) => sol.c[nm].some((v) => v > 0));
  need(Array.isArray(names) && names.length > 0, `particles: species is a list of the device's species' names, got ${JSON.stringify(species)}`);
  for (const nm of names) need(sol.c[nm], `particles: no species ${JSON.stringify(nm)} in the result (the device's: ${sol.species.map((s) => s.name).join(', ')})`);
  // (a species in a Maxwell–Stefan mixture moves by its Đ with the others: no one D)
  for (const nm of names) {
    const g = sol.c[nm].findIndex((v, k) => v >= 0 && !Number.isFinite(sol.D[nm][k]));
    need(g < 0, `particles: '${nm}' in region '${sol.regions[sol.region[g]]?.name}' moves in a Maxwell–Stefan mixture (no one D), which particles doesn't draw`);
  }
  need(dots > 0 && Number.isFinite(dots), `particles: dots must be a positive number, got ${dots}`);
  need(cells >= 1 && Number.isFinite(cells), `particles: cells must be a number from 1 up, got ${cells}`);
  need(cap >= 0, `particles: cap must be a number from 0 up, got ${cap}`);
  need(typeof random === 'function', 'particles: random is a uniform random source in [0, 1), a function');
  const MAX = 1e6; // the most dots a swarm will draw

  // The lattice: each region's nodes grouped into runs of node boxes about L/cells wide, so a
  // cell boundary is a segment, where the solution's flux is. (A metal's nodes, with no
  // concentration, are left out.) Drawn again for a solution on another grid.
  let x, nn, box, lattice, nc, at, target;
  function draw(sol) {
    x = Float64Array.from(sol.x);
    nn = x.length;
    box = Float64Array.from(x, (_, g) => ((g > 0 && sol.region[g - 1] === sol.region[g] ? x[g] - x[g - 1] : 0) + (g < nn - 1 && sol.region[g + 1] === sol.region[g] ? x[g + 1] - x[g] : 0)) / 2);
    target = (x[nn - 1] - x[0]) / cells;
    lattice = [];
    sol.regions.forEach((_, r) => {
      const g0 = sol.region.indexOf(r), g1 = sol.region.lastIndexOf(r);
      if (names.every((nm) => !(sol.c[nm][g0] >= 0))) {
        // None of the species here (a metal): one empty cell, so the cells on either side each keep
        // a face of their own. (Left out, they would be neighbours across it, and the dots of the
        // region past a metal hop straight into the one before it.)
        let w = 0;
        for (let g = g0; g <= g1; g++) w += box[g];
        lattice.push({ a: g0, b: g1, region: r, h: w });
        return;
      }
      const start = lattice.length;
      let a = g0, w = 0;
      for (let g = g0; g <= g1; g++) {
        w += box[g];
        // a run ends where one more node's box would take it farther from the target width
        if (g === g1 || w + box[g + 1] - target > target - w) {
          lattice.push({ a, b: g, region: r, h: w });
          [a, w] = [g + 1, 0];
        }
      }
      const last = lattice.length - 1;
      if (last > start && lattice[last].h < target / 2) {
        // a thin last cell joins the one before it
        lattice[last - 1].b = lattice[last].b;
        lattice[last - 1].h += lattice[last].h;
        lattice.pop();
      }
    });
    for (const cl of lattice) {
      cl.x0 = x[cl.a] - (cl.a > 0 && sol.region[cl.a - 1] === cl.region ? (x[cl.a] - x[cl.a - 1]) / 2 : 0);
      cl.x1 = cl.x0 + cl.h;
      let mid = cl.a;
      for (let g = cl.a; g <= cl.b; g++) if (Math.abs(x[g] - (cl.x0 + cl.x1) / 2) < Math.abs(x[mid] - (cl.x0 + cl.x1) / 2)) mid = g;
      cl.mid = mid;
    }
    nc = lattice.length;
    // where each boundary is: k between cells k − 1 and k
    at = Float64Array.from({ length: nc + 1 }, (_, k) => (k < nc ? lattice[k].x0 : lattice[nc - 1].x1));
    swarm.cells = lattice.map(({ x0, x1, region }) => ({ x0, x1, region }));
    swarm.dots = [];
    for (const nm of names) swarm.crossed[nm] = { up: new Float64Array(nc + 1), down: new Float64Array(nc + 1) };
    for (const nm of names) delete S[nm];
  }
  // A sea where a cell would hold more than cap dots for each target width it spans: a density,
  // so a wider cell among the rest doesn't become a sea alone.
  const dense = (m, K) => m > (cap * lattice[K].h) / target;
  const sameGrid = (s) => s.x.length === nn && s.x.every((v, g) => v === x[g]);

  const swarm = {
    cells: [],
    species: names,
    weight: {}, // mol/m² per dot
    sea: {}, // per species, per cell: 1 where it's a sea
    dots: [], // { species, cell, x }
    // what happened in the last step, beyond hops between cells of dots: { species, kind, x, dir }
    // with kind 'in' (a dot from a sea, contact or metal), 'out' (into one), 'made', 'unmade',
    // or 'cross' (from sea to sea through a face); dir ±1 for a crossing's direction
    events: [],
    crossed: {}, // per species, at each boundary (0 … cells): dots across it, { up, down } (toward +x, −x), counted since you last zeroed them
    time: 0,
    update,
    step,
    expected,
  };
  const S = {}; // per species: amounts, boundaries and rates, from the solution

  function amounts(sol, nm) {
    const c = sol.c[nm];
    return Float64Array.from(lattice, (cl) => {
      let n = 0;
      for (let g = cl.a; g <= cl.b; g++) if (c[g] > 0) n += c[g] * box[g];
      return n;
    });
  }

  function fields(sol, nm, prev, resample) {
    const c = sol.c[nm], mu = sol.mu[nm], D = sol.D[nm], J = sol.flux[nm], RT = GAS_CONSTANT * sol.T;
    const N = amounts(sol, nm), w = swarm.weight[nm];
    const on = Uint8Array.from(lattice, (cl) => (c[cl.mid] >= 0 ? 1 : 0));
    const sea = Uint8Array.from(N, (n, K) => (on[K] && dense(n / w, K) ? 1 : 0));
    const psi = Float64Array.from(lattice, (cl, K) => mu[cl.mid] / RT - Math.log(N[K] / cl.h));
    // Boundary k: what lies to each side, its one-way fluxes (mol/(m²·s)), and whether it's a face
    // crossed by a rate link (a membrane), whose crossings between seas are events.
    const left = new Uint8Array(nc + 1), right = new Uint8Array(nc + 1), face = new Uint8Array(nc + 1);
    const up = new Float64Array(nc + 1), down = new Float64Array(nc + 1);
    const pair = (k, net, F0) => {
      const r = Math.hypot(F0, net / 2);
      up[k] = r + net / 2;
      down[k] = r - net / 2;
    };
    const side = (K) => (sea[K] ? OUTSIDE : DOT);
    for (let k = 0; k <= nc; k++) {
      const A = k > 0 && on[k - 1] ? lattice[k - 1] : null, B = k < nc && on[k] ? lattice[k] : null;
      if (A && B && A.b + 1 === B.a) {
        // two cells: within a region, or across a face
        if (A.region !== B.region) {
          const itf = sol.interfaces[A.region];
          if (!itf.links[nm]) continue;
          [left[k], right[k]] = [side(k - 1), side(k)];
          if (itf.oneWay[nm]) {
            face[k] = 1;
            [up[k], down[k]] = itf.oneWay[nm];
            continue;
          }
        }
        [left[k], right[k]] = [side(k - 1), side(k)];
        const hD = A.h / 2 / D[A.mid] + B.h / 2 / D[B.mid];
        // (none of it where either cell is empty: an underflow to 0 makes both ψ infinite)
        pair(k, J[A.b], N[k - 1] > 0 && N[k] > 0 ? (Math.sqrt((N[k - 1] / A.h) * (N[k] / B.h)) * shape(psi[k] - psi[k - 1])) / hD : 0);
      } else if (A || B) {
        // out of the cells: through a contact, or a face to a metal
        const cl = A ?? B, g = A ? A.b : B.a;
        let net, open, own;
        if (g === 0 || g === nn - 1) {
          const ct = sol.contacts[g === 0 ? 'left' : 'right'];
          open = ct.links[nm] !== undefined;
          net = ct.flux[nm]; // toward +x at either end
          own = ct.oneWay[nm];
        } else {
          open = sol.interfaces[A ? A.region : B.region - 1].links[nm] !== undefined;
          net = J[A ? g : g - 1];
        }
        if (!open) continue;
        [left[k], right[k]] = A ? [side(k - 1), OUTSIDE] : [OUTSIDE, side(k)];
        if (own) [up[k], down[k]] = own;
        else pair(k, net, (2 * D[g] * Math.max(c[g], 0)) / cl.h);
      }
    }
    // Made and unmade in each cell (mol/(m²·s)): by the reactions' one-way rates (view: so in
    // equilibrium both go on, in balance), and whatever else the fluxes don't account for,
    // ∂N/∂t − (J_in − J_out) less the reactions' net. Over a time passed since the last result, ∂N/∂t is
    // their difference's, which the rates at its end don't balance: only what a port holding the level
    // makes there is taken so, and the rest is made up at that time's end (settle).
    const made = new Float64Array(nc), unmade = new Float64Array(nc), acts = new Uint8Array(nc);
    lattice.forEach((cl, K) => {
      for (let g = cl.a; g <= cl.b; g++) {
        made[K] += sol.made[nm][g];
        unmade[K] += sol.unmade[nm][g];
        acts[K] |= sol.acts[nm][g] | (sol.held[nm].has(g) ? 1 : 0);
      }
    });
    // (another result at the same time, an edit's, leaves the time still to pass)
    const dt = !prev || resample ? Infinity : sol.time > prev.time ? sol.time - prev.time : prev.due;
    for (let K = 0; K < nc; K++) {
      if (!on[K]) continue;
      if (Number.isFinite(dt)) {
        let held = false;
        for (let g = lattice[K].a; g <= lattice[K].b; g++) held ||= sol.held[nm].has(g);
        if (!held) continue;
      }
      const rest = (Number.isFinite(dt) ? (N[K] - prev.N[K]) / dt : 0) + up[K + 1] - down[K + 1] - (up[K] - down[K]) - (made[K] - unmade[K]);
      if (rest > 0) made[K] += rest;
      else unmade[K] -= rest;
    }
    // Where in a cell a dot sits: in a node's box, chosen by its share of the cell's amount.
    const share = Float64Array.from(x, (_, g) => (c[g] > 0 ? c[g] * box[g] : 0));
    // what the dots there are stand for on average (mol/m²; mean, below, carries it through a step), and how long until they should stand for N
    const stands = N.map((n, K) => (!prev || resample || prev.sea[K] || !prev.on[K] ? n : prev.stands[K]));
    const F = { N, on, sea, left, right, face, up, down, made, unmade, acts, share, time: sol.time, stands, due: dt, slack: Math.max(1e-9 * dt, 8 * Number.EPSILON * sol.time) };
    if (dt < Infinity) paced(F, dt);
    return F;
  }

  // The rates of making and unmaking through a time dt, for the dots to stand for N at its end on average: those at its end are kept for
  // after it. Short of N, less is unmade, then more is made; over it, less is made, then more unmade. (Each pass falls short, where
  // the dots move or react within dt; four leave a percent or so of the difference, or it is small.)
  function paced(F, dt) {
    F.ends = { made: F.made, unmade: F.unmade };
    if (!F.acts.some(Boolean)) return;
    F.made = Float64Array.from(F.made);
    F.unmade = Float64Array.from(F.unmade);
    for (let pass = 0; pass < 4; pass++) {
      mean(F, dt).forEach((m, K) => {
        const n = F.N[K];
        if (!F.acts[K] || !F.on[K] || F.sea[K] || !(n > 0)) return;
        if (m > n) {
          const less = Math.min(F.made[K], (m - n) / dt), left = m - less * dt;
          F.made[K] -= less;
          if (left > n) F.unmade[K] += (n * Math.log(left / n)) / dt;
        } else {
          const less = m > 0 ? Math.min(F.unmade[K], (n * Math.log(n / m)) / dt) : 0, left = m * Math.exp((less * dt) / n);
          F.unmade[K] -= less;
          if (left < n) F.made[K] += (n - left) / dt;
        }
      });
    }
  }

  /**
   * A new solution: the dots keep their places and move on at its rates. A cell that has become a
   * sea absorbs its dots, and one that's no longer a sea is filled. With resample (a jump between
   * steady states, which has no path in time to follow), each cell's dots are thinned or added to
   * by the change in what it's expected to hold, m → m′: each kept with probability m′/m if it
   * falls, Poisson(m′ − m) more if it rises, which takes a Poisson sample of the one into a
   * Poisson sample of the other, moving as few dots as can be. A solution on another grid (a
   * resized device) redraws the lattice, and the dots are placed afresh.
   */
  function update(next, opts) {
    options('particles: update', opts, ['resample']);
    const v = view(next, 'particles: update');
    for (const nm of names) need(v.c[nm], `particles: update: the new result has no species ${JSON.stringify(nm)}`);
    const again = opts?.resample === true;
    if (!again && v.state === sol.state) return swarm; // (the same result twice, as a page that draws itself again gives it)
    return apply(v, again || v.time < sol.time); // (a clock that went back: no path in time to follow)
  }
  function apply(v, resample) {
    sol = v;
    if (!sameGrid(sol)) draw(sol); // (a resized device: the dots placed afresh)
    let total = 0;
    for (const nm of names) total += amounts(sol, nm).reduce((a, n, K) => a + (dense(n / swarm.weight[nm], K) ? 0 : n), 0) / swarm.weight[nm];
    need(!(total > MAX), `particles: this would draw ${total.toPrecision(2)} dots; give a larger weight, or a cap (dense cells as seas)`);
    for (const nm of names) {
      const was = S[nm];
      S[nm] = fields(sol, nm, was, resample);
      const F = S[nm], w = swarm.weight[nm];
      swarm.sea[nm] = F.sea;
      const before = (K) => (!was || was.sea[K] || !was.on[K] ? 0 : was.stands[K] / w);
      swarm.dots = swarm.dots.filter((d) => {
        if (d.species !== nm) return true;
        if (!F.on[d.cell] || F.sea[d.cell]) return false;
        const m = before(d.cell);
        return !(resample && m > 0) || random() * m < F.N[d.cell] / w;
      });
      F.N.forEach((n, K) => {
        if (!F.on[K] || F.sea[K]) return;
        const m = before(K);
        if (m === 0 || resample) for (let j = poisson(Math.max(0, n / w - m)); j > 0; j--) swarm.dots.push(dot(nm, K));
      });
    }
    return swarm;
  }

  /** The dots expected in each cell for a species, at the solution's concentrations. */
  function expected(nm) {
    need(S[nm], `particles: no species ${JSON.stringify(nm)} in this swarm (${names.join(', ')})`);
    return Float64Array.from(S[nm].N, (n) => n / swarm.weight[nm]);
  }

  // A place in cell K for a dot of species nm: a node's box, by its share of the amount, then
  // anywhere in that box. (A dot follows the profile within its cell, as at a depletion edge.)
  function place(nm, K) {
    const cl = lattice[K], share = S[nm]?.share;
    let g = cl.a;
    if (share && S[nm].N[K] > 0) {
      let u = random() * S[nm].N[K];
      while (g < cl.b && (u -= share[g]) > 0) g++;
    } else return cl.x0 + random() * cl.h;
    const lo = g > cl.a ? (x[g - 1] + x[g]) / 2 : cl.x0, hi = g < cl.b ? (x[g] + x[g + 1]) / 2 : cl.x1;
    return lo + random() * (hi - lo);
  }
  const dot = (nm, K) => ({ species: nm, cell: K, x: place(nm, K) });

  // A Poisson count of mean m (a normal one for large m).
  const gauss = () => Math.sqrt(-2 * Math.log(1 - random())) * Math.cos(2 * Math.PI * random());
  function poisson(m) {
    if (m > 50) return Math.max(0, Math.round(m + Math.sqrt(m) * gauss()));
    const e = Math.exp(-m);
    let k = 0;
    for (let p = random(); p > e; p *= random()) k++;
    return k;
  }

  /**
   * Move the dots on by dt (s, the device's time): each hops, and dots are made and unmade, at
   * the solution's rates. A cell a dot would hop out of more than maxHops/4 times in the step is
   * a sea for the step (whatever crosses its sides counted at the one-way fluxes, dots walking in
   * absorbed), then drawn afresh, a new sample of what it holds: so a step much longer than the
   * hop time costs little, and stays a sample of the solution. A dt that's NaN or negative (a
   * first frame, a clock that stepped back) moves nothing.
   */
  function step(dt, { maxHops = 200 } = {}) {
    // (A first frame or a clock stepping back, NaN or negative, moves nothing.)
    swarm.events = [];
    need(dt !== Infinity, 'particles: step(dt) takes a finite time (s), got Infinity');
    if (!(dt > 0)) return swarm;
    // (a step as long as the results are apart, however the two were rounded, ends at the new one)
    const { due, slack } = S[names[0]], there = due <= dt + slack, first = there ? Math.min(due, dt) : dt;
    move(first, maxHops);
    for (const nm of names) S[nm].due -= first;
    if (there) settle();
    if (dt - first > slack) move(dt - first, maxHops);
    return swarm;
  }
  // The time to the result is up: the dots are a sample of its N, and go on at its own rates. What they're still short of N by, or over
  // it, on average, is the sampling's: no event.
  function settle() {
    for (const nm of names) {
      const F = S[nm], w = swarm.weight[nm];
      F.due = Infinity;
      if (F.ends) ({ made: F.made, unmade: F.unmade } = F.ends);
      swarm.dots = swarm.dots.filter((d) => d.species !== nm || !(random() * F.stands[d.cell] > F.N[d.cell]));
      F.N.forEach((n, K) => {
        if (F.on[K] && !F.sea[K]) for (let j = poisson(Math.max(0, n - F.stands[K]) / w); j > 0; j--) swarm.dots.push(dot(nm, K));
      });
      F.stands = Float64Array.from(F.N);
    }
  }
  // What the dots of a species stand for on average, after dt at the rates in F: dm/dt = A m + b over the cells, A tridiagonal
  // (a dot's hops and its end), b what is made and walks in. L-stable, second order (SDIRK2), in 24 equal steps.
  function mean(F, dt) {
    const h = dt / 24, gamma = 1 - Math.SQRT1_2, free = (K) => K >= 0 && K < nc && F.on[K] && !F.sea[K] && F.N[K] > 0;
    const lo = new Float64Array(nc), di = new Float64Array(nc), hi = new Float64Array(nc), b = new Float64Array(nc), m = Float64Array.from(F.stands);
    for (let K = 0; K < nc; K++) {
      if (!free(K)) { if (F.sea[K] || !F.on[K]) m[K] = F.N[K]; continue; }
      di[K] = -((F.right[K + 1] ? F.up[K + 1] : 0) + (F.left[K] ? F.down[K] : 0) + F.unmade[K]) / F.N[K];
      b[K] = F.made[K];
      if (F.left[K] === OUTSIDE) b[K] += F.up[K]; else if (F.left[K] && free(K - 1)) lo[K] = F.up[K] / F.N[K - 1];
      if (F.right[K + 1] === OUTSIDE) b[K] += F.down[K + 1]; else if (F.right[K + 1] && free(K + 1)) hi[K] = F.down[K + 1] / F.N[K + 1];
    }
    // (Thomas, its factors kept)
    const c = new Float64Array(nc), p = new Float64Array(nc), g = gamma * h;
    for (let K = 0; K < nc; K++) { p[K] = 1 - g * di[K] + (K ? g * lo[K] * c[K - 1] : 0); c[K] = (-g * hi[K]) / p[K]; }
    const slope = (y) => {
      const k = new Float64Array(nc);
      for (let K = 0; K < nc; K++) k[K] = (b[K] + di[K] * y[K] + (lo[K] ? lo[K] * y[K - 1] : 0) + (hi[K] ? hi[K] * y[K + 1] : 0) + (K ? g * lo[K] * k[K - 1] : 0)) / p[K];
      for (let K = nc - 2; K >= 0; K--) k[K] -= c[K] * k[K + 1];
      return k;
    };
    for (let j = 0; j < 24; j++) {
      const k1 = slope(m), k2 = slope(m.map((v, K) => v + h * (1 - gamma) * k1[K]));
      for (let K = 0; K < nc; K++) m[K] = Math.max(0, m[K] + h * ((1 - gamma) * k1[K] + gamma * k2[K]));
    }
    return m;
  }
  // a time dt at the rates in S
  function move(dt, maxHops) {
    const fast = {}, saved = {};
    for (const nm of names) {
      const F = S[nm];
      fast[nm] = Uint8Array.from(F.N, (N, K) => {
        if (!F.on[K] || F.sea[K] || !(N > 0)) return 0;
        const rate = ((F.right[K + 1] ? F.up[K + 1] : 0) + (F.left[K] ? F.down[K] : 0) + F.unmade[K]) / N;
        return rate * dt > maxHops / 4 ? 1 : 0;
      });
      if (!fast[nm].some(Boolean)) continue;
      // For this step, those cells are seas.
      saved[nm] = [F.sea, F.left, F.right];
      F.sea = Uint8Array.from(F.sea, (v, K) => v | fast[nm][K]);
      F.left = Uint8Array.from(F.left, (v, k) => (v && k > 0 && fast[nm][k - 1] ? OUTSIDE : v));
      F.right = Uint8Array.from(F.right, (v, k) => (v && k < nc && fast[nm][k] ? OUTSIDE : v));
    }
    // Births first, each at a random moment of the step: made in a cell, or arriving from beyond
    // (a sea, a contact, a metal). Each then moves for the rest of the step. And crossings
    // between seas: through a face, as events; between cells that are seas only for this step,
    // counted.
    const born = [];
    for (const nm of names) {
      const F = S[nm], w = swarm.weight[nm], cr = swarm.crossed[nm];
      for (let K = 0; K < nc; K++) {
        if (!F.on[K] || F.sea[K]) continue;
        const made = F.made[K] / w;
        const fromLeft = F.left[K] === OUTSIDE ? F.up[K] / w : 0, fromRight = F.right[K + 1] === OUTSIDE ? F.down[K + 1] / w : 0;
        const rate = made + fromLeft + fromRight;
        if (!(rate > 0)) continue;
        for (let j = poisson(rate * dt); j > 0; j--) {
          const u = random() * rate, d = dot(nm, K);
          // (no 'in' from a cell that's a sea only for this step)
          if (u < fromLeft) {
            cr.up[K]++;
            if (!fast[nm][K - 1]) swarm.events.push({ species: nm, kind: 'in', x: at[K], dir: 1 });
          } else if (u < fromLeft + fromRight) {
            cr.down[K + 1]++;
            if (!fast[nm][K + 1]) swarm.events.push({ species: nm, kind: 'in', x: at[K + 1], dir: -1 });
          } else swarm.events.push({ species: nm, kind: 'made', x: d.x });
          born.push([d, random() * dt]);
        }
      }
      for (let k = 0; k <= nc; k++) {
        if (F.left[k] !== OUTSIDE || F.right[k] !== OUTSIDE) continue;
        const events = F.face[k] && !(fast[nm][k - 1] || fast[nm][k]);
        if (!events && !(fast[nm][k - 1] || fast[nm][k])) continue;
        for (const [dir, flux, count] of [[1, F.up[k], cr.up], [-1, F.down[k], cr.down]]) {
          const n = poisson((flux / w) * dt);
          count[k] += n;
          if (events) for (let j = 0; j < n; j++) swarm.events.push({ species: nm, kind: 'cross', x: at[k], dir });
        }
      }
    }
    for (const nm of names) S[nm].stands = mean(S[nm], dt);
    const keep = [];
    for (const d of swarm.dots) if (!fast[d.species][d.cell] && walk(d, dt, maxHops, fast[d.species])) keep.push(d);
    for (const [d, t] of born) if (walk(d, dt - t, maxHops, fast[d.species])) keep.push(d);
    swarm.dots = keep;
    // The step's seas drawn afresh, and back to cells of dots.
    for (const nm of Object.keys(saved)) {
      const F = S[nm], w = swarm.weight[nm];
      [F.sea, F.left, F.right] = saved[nm];
      fast[nm].forEach((f, K) => {
        if (f) for (let j = poisson(F.N[K] / w); j > 0; j--) swarm.dots.push(dot(nm, K));
      });
    }
    swarm.time += dt;
  }

  // A dot's hops for a time dt (Gillespie's: exact for rates held fixed): whether it's still in.
  function walk(d, dt, maxHops, fast) {
    const F = S[d.species], cr = swarm.crossed[d.species];
    let t = 0;
    for (let hop = 0; hop < maxHops; hop++) {
      const K = d.cell, N = F.N[K];
      if (!(N > 0)) return true;
      const r = F.right[K + 1] ? F.up[K + 1] / N : 0, l = F.left[K] ? F.down[K] / N : 0, die = F.unmade[K] / N;
      const total = r + l + die;
      if (!(total > 0)) return true;
      t -= Math.log(1 - random()) / total;
      if (t > dt) return true;
      const u = random() * total;
      if (u >= r + l) {
        swarm.events.push({ species: d.species, kind: 'unmade', x: d.x });
        return false;
      }
      const k = u < r ? K + 1 : K, dir = u < r ? 1 : -1;
      (dir > 0 ? cr.up : cr.down)[k]++;
      if ((dir > 0 ? F.right[k] : F.left[k]) === OUTSIDE) {
        if (!fast?.[K + dir]) swarm.events.push({ species: d.species, kind: 'out', x: at[k], dir });
        return false;
      }
      d.cell = K + dir;
      d.x = place(d.species, d.cell);
    }
    return true;
  }

  // The lattice and weights, then the first dots, placed by the concentration.
  draw(sol);
  for (const nm of names) {
    const total = amounts(sol, nm).reduce((a, b) => a + b, 0);
    const w = typeof weight === 'number' ? weight : isObj(weight) && weight[nm] !== undefined ? weight[nm] : total / dots;
    need(w > 0 && Number.isFinite(w), `particles: the weight of ${nm} (mol/m² per dot) must be a positive number, got ${w}` + (total > 0 ? '' : ' (it has nothing to draw)'));
    swarm.weight[nm] = w;
  }
  return apply(sol, false);
}
