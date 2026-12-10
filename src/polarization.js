// polarization(r, where, V, opts): polarization curves at an electrode, for the kit (1.x's
// src/polarization.js on 2.0's compiled channels). Each reaction's rate with the solution beside the
// electrode held as the result has it and the metal's level moved, which is what an Evans diagram
// plots; where the net current crosses zero is the spot's open-circuit (mixed) potential.
//
// CONTRACT
//
// - where: { interface: 'A|B' }, a face with a conductor (a metal) on one side; or { port: name, x },
//   an electrode port, at the node of its window nearest x (m, the device's x; default its first
//   node). V: the metal's level(s), a number or an array: at a face, its carrier's species voltage
//   μ̄/(zF) at the metal's edge node (r.V['e-'] there); at a port, its terminal's V
//   (r.terminals[name].V), the port's drive. 1.x's (device, sol, { face: index }, V) is refused,
//   naming this form; so is a face without a metal (no electrode level) and a result that is a
//   copy (it no longer knows its device).
// - The rates are the solver's own: each reaction's compiled channel (its law, params and inputs,
//   layout.js), its inputs read from r's state with the metal's level variable (the carrier's level
//   at the metal's edge node; a port's terminal V, held by its drive or an unknown) moved by the
//   asked-for step, so every input that reads the metal's level follows it and nothing else moves.
//   At the result's own level the step is 0 exactly and each rate is r's to the bit (a fast
//   couple's near-equilibrium remainder too). No law is written twice here: a kinetics the solver
//   gains is polarization's with it.
// - surface: 'held' (the default: this instant's curves, the surface's coverages as r has them) or
//   'equilibrium' (the steady-state curve): each reaction with surface species at zero affinity, as
//   far as they're independent, the fastest first by exchange rate (∂rate/∂a at a = 0, the surface
//   as held), the totals they leave free kept as r has them (a tethered couple's θ_R + θ_O). Those
//   reactions are `equilibrated`, their rates what the surface's steady balance asks of them, given
//   the others'; one asked for more than a tenth of its exchange rate isn't near equilibrium, and
//   the curve is refused at that V, naming it. (1.x's surfaceEquilibrium, ported: Neon's R4 3.1–3.2.)
// - → { V, current, reactions: [{ equation, level, rate, current, equilibrated? }], bare?,
//   theta? }, plain arrays per V: each reaction's rate (mol/(m²·s) of electrode, toward its
//   products as written), its current (A/m² of electrode, anodic positive: the charge its forward
//   step puts into the solution, −Σ ν·z over the metal's carrier, times F and the rate), its level
//   (the V where its affinity is zero with the surface as held; NaN for a chemical step, which takes
//   no electron from the metal); the net current; with a surface, the bare fraction and each
//   species' coverage at each V.
import { ownerOf, fromAnotherCopy, anotherCopy } from './api.js';
import { stateModel } from './carry.js';
import { affine } from './assemble.js';
import { key } from './features.js';
import { FARADAY } from './constants.js';
import { solveDense } from './kernels/dense.js';
import { KitError, need, isObj, num, options } from './kit-error.js';

const fail = (message) => { throw new KitError(message); };
// The largest share of its exchange rate a step held at equilibrium may pass (see the contract).
const QUASI = 0.1;
const ONE_X = "polarization takes a result in 2.0: polarization(r, { interface: 'A|B' } or { port: name, x }, V) (1.x's polarization(dev, sol, { face }, V) took the device and its solution; a 2.0 result knows its device)";

/**
 * An electrode's polarization curves at the metal's level(s) V, the solution beside it held as r has it.
 * @typedef {{ V: number[], current: number[], reactions: { equation: string, level: number, rate: number[], current: number[], equilibrated?: true }[],
 *   bare?: number[], theta?: Record<string, number[]> }} Polarization
 */
/**
 * @param {import('./types.js').SolveResult | import('./types.js').AdvanceResult | import('./types.js').CarryResult} r a result a device's call returned (it must know its device)
 * @param {{ interface: string } | { port: string, x?: number }} where a face with a metal on one side, or an electrode port (at the node nearest x)
 * @param {number | number[]} V the metal's level(s), V
 * @param {{ surface?: 'held' | 'equilibrium' }} [opts]
 * @returns {Polarization}
 */
export function polarization(r, where, V, opts) {
  need(!(isObj(r) && typeof r.solve === 'function' && r.kind === undefined), ONE_X);
  need(isObj(r) && typeof r.kind === 'string', `polarization takes a result: polarization(r, where, V), r = dev.solve(…) (or an advance's, a carry's)`);
  options('polarization', opts, ['surface']);
  const surfaceMode = opts?.surface ?? 'held';
  need(surfaceMode === 'held' || surfaceMode === 'equilibrium', "polarization: surface must be 'held' (the default) or 'equilibrium'");
  need(r.ok, `polarization: the ${r.kind} failed, so it has no state to read: ${r.reason}`);
  need(r.kind !== 'branch', "polarization: a branch result's points are states: solve from the one you want, dev.solve({ from: br.points[k].state }) (warm at a steady state: it returns at once), and read that");
  need(['solve', 'advance', 'carry'].includes(r.kind), `polarization: a${/^[aeiou]/.test(r.kind) ? 'n' : ''} ${r.kind} result holds no state to read (it reads the state it was given): read that state's result`);
  const owner = ownerOf(r);
  if (!owner && fromAnotherCopy(r)) throw new KitError(anotherCopy('polarization', r));
  need(owner, `polarization: this ${r.kind} result is a copy (spread, cloned or posted), which no longer knows its device: pass the result the call returned`);
  need(isObj(where), "polarization: say where, { interface: 'A|B' } (a face with a metal on one side) or { port: name, x }");
  need(where.face === undefined, `polarization: a face is named in 2.0, { interface: 'A|B' } (1.x's { face: index }): ${ONE_X}`);
  const state = r.state, model = stateModel(owner.model, state) ?? owner.model;
  const { spec, layout: L, VT, RT } = model, { species, grid } = spec;
  const Vhat = Float64Array.from(state.driveSample ?? model.driveSample(state.controls ?? {}));
  const Vs = typeof V === 'number' ? [V] : Array.from(V ?? [], Number);
  need(Vs.length > 0 && Vs.every(num), `polarization: V is the metal's level, a number or an array of them (V), got ${JSON.stringify(V)}`);

  // --- where: the reaction channels, the metal's level variable, the surface
  let site; // { channels: [{ ch, rx }], shift(u, Vh, dV), V0, perArea, surface: { sp, slots } | null }
  if (where.interface !== undefined) {
    need(Object.keys(where).every((k) => k === 'interface'), `polarization: at a face, where is { interface: 'A|B' } alone, got ${JSON.stringify(where)}`);
    const f = spec.faces.findIndex((fc) => fc.name === where.interface);
    need(f >= 0, `polarization: no interface ${JSON.stringify(where.interface)} (the device's: ${spec.faces.map((fc) => `'${fc.name}'`).join(', ') || 'none'})`);
    const fc = spec.faces[f];
    need(fc.structure === 'conductor', `polarization: interfaces['${fc.name}'] has no metal on either side, so no electrode level to move (its reactions' rates are r.interfaces['${fc.name}'].rates)`);
    need((fc.reactions ?? []).length > 0, `polarization: interfaces['${fc.name}'] has no reactions`);
    const metalLeft = fc.planes[0]?.name === 'metal', M = metalLeft ? grid.regionEnd[f] : grid.regionStart[f + 1];
    const i = spec.materials[spec.regions[metalLeft ? f : f + 1].material].conductor.species, z = species[i].z;
    const slot = L.slotOf.get(key.eta(M, i));
    need(slot !== undefined, `polarization: interfaces['${fc.name}']: the metal's level at its edge node is held, not an unknown of the state, so polarization can't move it (give the metal region more than one segment)`);
    const surf = fc.surface ?? [];
    site = {
      name: `interfaces['${fc.name}']`,
      channels: fc.reactions.map((rx, k) => ({ ch: channel(L, `bv${k}@${f}`), rx, carrier: (t) => t.plane === 'metal', surf: (t) => t.plane === 'surface' })),
      // the carrier's level η = μ̄/RT, moved by z·ΔV/V_T
      shift: (u, Vh, dV) => { u[slot] += (z * dV) / VT; },
      V0: r.V[species[i].name][M],
      perArea: 1,
      surface: surf.length ? { sp: surf, slots: surf.map((_, s) => L.slotOf.get(key.faceSurface(f, s))) } : null,
    };
  } else if (where.port !== undefined) {
    need(Object.keys(where).every((k) => k === 'port' || k === 'x'), `polarization: at a port, where is { port: name, x }, got ${JSON.stringify(where)}`);
    const p = (spec.ports ?? []).find((q) => q.name === where.port);
    need(p, `polarization: no port ${JSON.stringify(where.port)} (the device's: ${(spec.ports ?? []).map((q) => `'${q.name}'`).join(', ') || 'none'})`);
    need(p.reactions.length > 0, `polarization: port '${p.name}' has no reactions`);
    need(where.x === undefined || num(where.x), `polarization: x is a position in the port's window (m), got ${JSON.stringify(where.x)}`);
    let node = p.nodes[0];
    if (where.x !== undefined) for (const n of p.nodes) if (Math.abs(grid.x[n.g] - where.x) < Math.abs(grid.x[node.g] - where.x)) node = n;
    const g = node.g, t = model.terminals.findIndex((q) => q.name === p.name), ts = L.terminalSlot[t];
    const A = (p.area ?? 0) * node.w;
    need(A > 0, `polarization: port '${p.name}' has no electrode area at x = ${grid.x[g]}`);
    site = {
      name: `ports['${p.name}']`,
      channels: p.reactions.map((rx, q) => ({ ch: channel(L, `pbv${q}@${p.name}:${g}`), rx, carrier: (tt) => tt.at === 'outside', surf: (tt) => tt.at === 'surface' })),
      // the port's V (over V_T): its drive's, or an unknown where a current or a resistance drives it
      shift: (u, Vh, dV) => { if (ts >= 0) u[ts] += dV / VT; else Vh[t] += dV / VT; },
      V0: r.terminals[p.name].V,
      perArea: A,
      surface: p.surface.length ? { sp: p.surface, slots: p.surface.map((_, s) => L.slotOf.get(`psurf@${p.name}:${s}:${g}`)) } : null,
    };
  } else fail("polarization: say where, { interface: 'A|B' } (a face with a metal on one side) or { port: name, x }");

  // --- each reaction: its law at the state with the metal's level moved by dV and the surface's
  // levels set (ζ_s, or null: as held); its affinity's slope in V; its charge into the solution
  const u0 = state.u, uLo0 = state.uLo, acc = new Float64Array(2);
  const parts = site.channels.map(({ ch, rx, carrier, surf }, k) => {
    need(ch && ch.law && ch.affinity, `polarization: ${site.name}.reactions[${k}] has no rate law with an affinity in the compiled device`);
    let s = 0, q = 0;
    for (const t of rx.nu) if (carrier(t)) { s -= (t.nu * species[t.i].z) / VT; q -= t.nu * species[t.i].z; }
    const sv = rx.nu.filter(surf).map((t) => ({ s: t.s, nu: t.nu }));
    return { k, ch, s, q, surf: sv, equation: rx.equation ?? `reaction ${k}` };
  });
  const evalAt = (pt, dV, zeta, aOverride = null) => {
    const u = Float64Array.from(u0), uLo = Float64Array.from(uLo0), Vh = Float64Array.from(Vhat);
    if (dV !== 0) site.shift(u, Vh, dV);
    if (zeta) site.surface.slots.forEach((sl, x) => { u[sl] = zeta[x] + site.surface.sp[x].mu0 / RT; uLo[sl] = 0; });
    const x = pt.ch.inputs.map((a) => affine(a, u, uLo, Vh, acc)), slope = new Float64Array(x.length);
    const a = x[pt.ch.affinity.input] * pt.ch.affinity.sign;
    if (aOverride !== null) x[pt.ch.affinity.input] = aOverride * pt.ch.affinity.sign;
    const rate = pt.ch.law.value(pt.ch.params, x, slope) / site.perArea;
    return { rate, a, dRate: (slope[pt.ch.affinity.input] * pt.ch.affinity.sign) / site.perArea };
  };
  // (an exchange rate: ∂rate/∂a at a = 0, how fast the step passes what's asked of it near equilibrium)
  const exchange = (pt, dV, zeta) => evalAt(pt, dV, zeta, 0).dRate;

  // the surface as held: each species' ζ = ln(θ/θ₀) from its level, and the bare fraction
  let held = null;
  if (site.surface) {
    const zeta = site.surface.slots.map((sl, x) => u0[sl] + uLo0[sl] - site.surface.sp[x].mu0 / RT), Z = lse(zeta);
    held = { zeta, theta: zeta.map((l) => Math.exp(l - Z)), bare: Math.exp(-Z) };
  }
  const at = Vs.map((v) => ({ dV: v - site.V0, zeta: null, bare: held?.bare }));
  const equilibrated = new Set();
  let eq = null; // (the surface's equilibrium: its rows and Gram matrix, for the equilibrated steps' rates below)
  if (site.surface && surfaceMode === 'equilibrium') {
    // each reaction with surface species: its affinity less its surface part, a_k(V) + Σν ζ_held, at V
    const sparts = parts.filter((pt) => pt.surf.length > 0).map((pt) => {
      const a0 = evalAt(pt, 0, null).a, base = pt.surf.reduce((b, u) => b + u.nu * held.zeta[u.s], a0);
      return { ...pt, b: (dV) => base + pt.s * dV };
    });
    eq = surfaceEquilibrium(sparts, site.surface.sp.length, held, (pt) => exchange(pt, 0, null));
    at.forEach((p) => { const e = eq(p.dV, p.dV + site.V0); p.zeta = e.lnA; p.bare = e.bare; });
    eq.rows.forEach(({ pt }) => equilibrated.add(pt.k));
  }
  const out = parts.map((pt) => {
    const rate = at.map((p) => evalAt(pt, p.dV, p.zeta).rate);
    const a0 = evalAt(pt, 0, null).a;
    return { equation: pt.equation, level: pt.s === 0 ? NaN : site.V0 - a0 / pt.s, rate, q: pt.q };
  });
  // A step held at equilibrium isn't idle: at the steady state its rate is what the surface's balance
  // asks of it, every surface species made as fast as it's used, Σ ν r = 0, the other steps' rates as
  // their kinetics give them (1.x's, Astra's fifth pass): from the rows' Gram matrix. Quasi-equilibrium
  // only while the step is fast for its share: passing y near equilibrium takes it an affinity of about
  // y/i₀, so past a tenth of its exchange rate it's refused, at the first V (as given) where it is.
  if (equilibrated.size) {
    const { rows, gram } = eq, X = site.surface.sp.length;
    at.forEach((p, j) => {
      const made = new Float64Array(X);
      parts.forEach((pt) => { if (!equilibrated.has(pt.k)) for (const u of pt.surf) made[u.s] += u.nu * out[pt.k].rate[j]; });
      const y = solveDense(gram, rows.map(({ r: row }) => -row.reduce((t, x, s) => t + x * made[s], 0)));
      rows.forEach(({ pt }, m) => {
        out[pt.k].rate[j] = y[m];
        const i0 = exchange(pt, p.dV, p.zeta);
        if (!(Math.abs(y[m]) <= QUASI * i0)) {
          fail(`polarization: at V = ${Vs[j]} the surface isn't near equilibrium: ${out[pt.k].equation}, held at equilibrium as the fastest step (by exchange rate, ` +
            `the surface as r has it), would pass ${y[m].toPrecision(3)} mol/(m²·s), ${(Math.abs(y[m]) / i0).toPrecision(3)} times its exchange rate there ` +
            `(${i0.toPrecision(3)}), and a quasi-equilibrium curve needs under ${QUASI}. The surface's steady state there is a solve's (the electrode set to that level); or hold the surface (surface: 'held')`);
        }
      });
    });
  }
  const reactions = out.map((o, k) => ({
    equation: o.equation, level: o.level, rate: o.rate, current: o.rate.map((x) => o.q * FARADAY * x), ...(equilibrated.has(k) && { equilibrated: true }),
  }));
  const current = Vs.map((_, j) => reactions.reduce((t, rx) => t + rx.current[j], 0));
  const result = { V: Vs, current, reactions };
  if (site.surface) {
    result.bare = at.map((p) => p.bare);
    result.theta = Object.fromEntries(site.surface.sp.map((sp, x) => [sp.name, at.map((p) => (p.zeta ? p.bare * Math.exp(p.zeta[x]) : held.theta[x]))]));
  }
  // (2.0's draft docs said coverage, which every readout spells theta: its rename, non-enumerable)
  Object.defineProperty(result, 'coverage', { get() { throw new KitError("polarization's coverage became theta (each species' coverage per V, as r.interfaces[name].theta and r.ports[name].theta spell it)"); } });
  return result;
}

const channel = (L, id) => L.channels.find((c) => c.id === id) ?? null;
// ln(1 + Σ e^l), kept from overflowing
function lse(l) {
  let m = 0;
  for (const x of l) if (x > m) m = x;
  return m + Math.log(l.reduce((s, x) => s + Math.exp(x - m), Math.exp(-m)));
}

// The surface in equilibrium at each level (1.x's surfaceEquilibrium, its numerics unchanged): each
// reaction with surface species at zero affinity, ν·ζ = b(V) (ζ = ln θ/θ₀), as far as they're
// independent, the fastest first (by exchange(pt), with the surface as held: where two would set one
// species, the faster holds it at equilibrium and the other limits), and what they leave free fixed by
// the totals they keep (a tethered couple's θ_R + θ_O, a species no reaction touches). Those free
// directions n are the ones every reaction's ν is orthogonal to, so n·θ is what the surface conserves,
// and with ζ = P(V) + Σ t_k n_k the totals are kept where t minimizes F(t) = ln(1 + Σ e^ζ) − t·(n·θ_held):
// strictly convex while any site is bare, its gradient n·(θ − θ_held) and its Hessian the covariance of
// n over the sites (the bare one at n = 0). Newton's step from the Hessian's square root (Householder),
// the filled total a direction of its own where every reaction keeps the sites filled, the step capped
// and searched along by F's slope (Neon's R4 3.1: a tethered couple 99.99…% covered, and two couples at
// a bare fraction of 1e-15, which fuzzing found; test/polarization.test.js).
// parts: [{ k, surf: [{ s, nu }], b(dV) }]; held: { zeta, theta, bare }. → at(dV) = { lnA, bare }, with
// rows (the independent reactions, { r: ν over the species, pt }) and gram (their Gram matrix).
function surfaceEquilibrium(parts, X, held, exchange) {
  const dot = (a, b) => a.reduce((t, x, j) => t + x * b[j], 0);
  const q = [], rows = [];
  const orth = (v) => {
    const w = Float64Array.from(v);
    for (const b of q) {
      const c = dot(w, b);
      for (let j = 0; j < X; j++) w[j] -= c * b[j];
    }
    return w;
  };
  // (fastest first; an exchange rate that isn't a positive number, as 0; ties in listing order)
  const candidates = parts.map((pt) => { const e = exchange(pt); return { pt, speed: e > 0 ? e : 0 }; }).sort((a, b) => b.speed - a.speed || a.pt.k - b.pt.k);
  for (const { pt } of candidates) {
    const r = new Float64Array(X);
    for (const u of pt.surf) r[u.s] += u.nu;
    const w = orth(r), n = Math.sqrt(dot(w, w));
    if (n <= 1e-9 * Math.sqrt(dot(r, r))) continue;
    q.push(w.map((x) => x / n));
    rows.push({ r, pt });
  }
  // the free directions, the rows' null space, from their reduced echelon form (exact for whole or
  // halved ν, so n·θ is kept exactly)
  const E = rows.map(({ r }) => Array.from(r)), pivots = [];
  let big = 0;
  for (const row of E) for (const x of row) big = Math.max(big, Math.abs(x));
  for (let c = 0, i = 0; c < X && i < E.length; c++) {
    let p = i;
    for (let j = i + 1; j < E.length; j++) if (Math.abs(E[j][c]) > Math.abs(E[p][c])) p = j;
    if (Math.abs(E[p][c]) <= 1e-9 * big) continue;
    [E[i], E[p]] = [E[p], E[i]];
    const lead = E[i][c];
    E[i] = E[i].map((x) => x / lead);
    for (let j = 0; j < E.length; j++) if (j !== i && E[j][c] !== 0) { const f = E[j][c]; E[j] = E[j].map((x, y) => x - f * E[i][y]); }
    pivots.push(c);
    i++;
  }
  const free = [];
  for (let f = 0; f < X; f++) {
    if (pivots.includes(f)) continue;
    const n = new Float64Array(X);
    n[f] = 1;
    pivots.forEach((c, i) => (n[c] = -E[i][f]));
    free.push(n);
  }
  // where every reaction keeps the number of sites filled, the filled total (1, …, 1) goes first, a
  // direction of its own: a nearly full surface is stiff along it by only its bare fraction
  if (free.length > 1 && rows.every(({ r }) => r.reduce((s, x) => s + x, 0) === 0)) {
    free.pop();
    free.unshift(new Float64Array(X).fill(1));
  }
  const k = rows.length, d = free.length, S = X + 1;
  const gram = rows.map((a) => rows.map((b) => dot(a.r, b.r)));
  const nOf = free.map((n) => [...n, 0]);
  const heldTheta = [...held.theta, held.bare];
  const top = heldTheta.reduce((m, x, s) => (x > heldTheta[m] ? s : m), 0);
  const lnHeld = held.zeta.map((l) => (Number.isFinite(l) ? l : 0));
  // (t starts as the held surface's, least squares: N t nearest its ζ; each level then from the last's)
  let t = d > 0 ? solveDense(free.map((a) => free.map((b) => dot(a, b))), free.map((n) => dot(n, lnHeld))) : [];
  const lnAOf = (P, t) => P.map((p, x) => free.reduce((s, n, j) => s + t[j] * n[x], p));
  const occupancy = (P, t) => {
    const lnA = lnAOf(P, t), Z = lse(lnA);
    return [...lnA.map((l) => Math.exp(l - Z)), Math.exp(-Z)];
  };
  const gradient = (th) => nOf.map((n) => th.reduce((g, x, s) => (s === top ? g : g + (n[s] - n[top]) * (x - heldTheta[s])), 0));
  const at = (dV, Vshown) => {
    const P = new Float64Array(X);
    if (k > 0) {
      const y = solveDense(gram, rows.map(({ pt }) => pt.b(dV)));
      rows.forEach(({ r }, j) => { for (let x = 0; x < X; x++) P[x] += y[j] * r[x]; });
    }
    const slope = (tau, dir) => dot(gradient(occupancy(P, t.map((x, j) => x + tau * dir[j]))), dir);
    let cap = 1, best = Infinity, stalled = 0;
    for (let it = 0; d > 0; it++) {
      if (it === 200) fail(`polarization: the surface's equilibrium at V = ${Vshown} didn't converge`);
      const th = occupancy(P, t), g = gradient(th);
      const A = [];
      for (let s = 0; s < S; s++) {
        for (let u = s + 1; u < S; u++) {
          const w = Math.sqrt(th[s]) * Math.sqrt(th[u]), row = nOf.map((n) => w * (n[s] - n[u]));
          if (row.some((x) => x !== 0)) A.push(row);
        }
      }
      A.sort((a, b) => dot(b, b) - dot(a, a));
      const R = householderR(A, d), step = new Array(d);
      for (let i = 0; i < d; i++) step[i] = (-g[i] - R.slice(0, i).reduce((s, row, j) => s + row[i] * step[j], 0)) / R[i][i];
      for (let i = d - 1; i >= 0; i--) step[i] = (step[i] - R[i].slice(i + 1).reduce((s, x, j) => s + x * step[i + 1 + j], 0)) / R[i][i];
      let size = 0;
      for (let x = 0; x < X; x++) { const v = Math.abs(free.reduce((s, n, j) => s + step[j] * n[x], 0)); size = v > size || Number.isNaN(v) ? v : size; }
      if (!Number.isFinite(size)) fail(`polarization: the surface's equilibrium at V = ${Vshown} didn't converge (its Hessian is singular: bare fraction ${th[X]})`);
      if (size < 1e-12) break;
      if (size < 0.5 * best) (best = size), (stalled = 0);
      else if (size < 1e-8 && ++stalled >= 3) break;
      if (size <= 0.25) {
        t = t.map((x, j) => x + step[j]);
        continue;
      }
      const cut = Math.min(1, cap / size), dir = step.map((x) => x * cut);
      const g0 = dot(g, dir);
      if (!(g0 < 0)) fail(`polarization: the surface's equilibrium at V = ${Vshown} didn't converge (Newton's step doesn't descend)`);
      let lo = 1, ghi = slope(1, dir);
      if (ghi > 0) {
        let glo = g0, hi = 1, side = 0;
        lo = 0;
        for (let ls = 0; ls < 60 && hi - lo > 1e-12; ls++) {
          const tau = (lo * ghi - hi * glo) / (ghi - glo), gt = slope(tau, dir);
          if (gt <= 0) {
            (lo = tau), (glo = gt);
            if (side === -1) ghi *= 0.5;
            side = -1;
            if (-gt <= -0.5 * g0) break;
          } else {
            (hi = tau), (ghi = gt);
            if (side === 1) glo *= 0.5;
            side = 1;
          }
        }
        if (cut < 1) cap = Math.max(1, cap / 2);
      } else if (cut < 1) cap *= 4;
      if (!(lo > 0)) fail(`polarization: the surface's equilibrium at V = ${Vshown} didn't converge (no point along Newton's step lowers it)`);
      t = t.map((x, j) => x + lo * dir[j]);
    }
    const lnA = lnAOf(P, t);
    return { lnA, bare: Math.exp(-lse(lnA)) };
  };
  return Object.assign(at, { rows, gram });
}

// The d × d triangle R of A = QR (A's m rows of d, copied), by Householder reflections: AᵀA = RᵀR,
// with R's least diagonal as accurate as A's rows hold it (no AᵀA formed).
function householderR(A, d) {
  const M = A.map((row) => Array.from(row)), m = M.length;
  const R = Array.from({ length: d }, () => new Array(d).fill(0));
  for (let c = 0; c < d; c++) {
    if (c >= m) break;
    const scale = M.slice(c).reduce((s, row) => Math.max(s, Math.abs(row[c])), 0);
    if (scale > 0) {
      let norm = 0;
      for (let i = c; i < m; i++) norm += (M[i][c] / scale) * (M[i][c] / scale);
      const alpha = (M[c][c] > 0 ? -1 : 1) * scale * Math.sqrt(norm);
      const v = M.slice(c).map((row) => row[c]);
      v[0] -= alpha;
      const vv = v.reduce((s, x) => s + x * x, 0);
      if (vv > 0) {
        for (let j = c; j < d; j++) {
          const f = (2 * v.reduce((s, x, i) => s + x * M[c + i][j], 0)) / vv;
          for (let i = c; i < m; i++) M[i][j] -= f * v[i - c];
        }
      }
      M[c][c] = alpha;
    }
    for (let j = c; j < d; j++) R[c][j] = M[c][j];
  }
  return R;
}
