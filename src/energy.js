// Where the energy goes while a state moves: the second law's book of a transient, carried along
// advance's steps in state.energy, read by the kit's dissipation(r).
//
// CONTRACT
//
// The free energy F is a sum over stores: a species' (ideal, under a model, a host's, an
// adsorbate's, a diffuse layer's excess) and each displacement's and plate's. A store's extensive
// amount is X_j, what it costs to add to it Ξ_j = ∂F/∂X_j: a species store's η − zφ̂ (its balance row's
// level, its Gauss row's φ̂), a displacement's −Σν·φ̂ over its ends, a plate's V̂_t − φ̂.
//
// - At a state a step reached, with D_h the step's own derivative, D_h X = (a·ΔX − b·ΔX_prev)/h, a = (1 +
//   2q)/(1 + q), b = q²/(1 + q), q = h/h_prev (BE: q = 0): pairing each balance row with its level and D_h of
//   each Gauss row with its φ̂ gives, exactly,
//     input = dissipation + ties + Σ out + Σ_j Ξ_j·D_h X_j                                          (1)
//   which is what the stores take up at that instant: no remainder in it, since D_h X is what the rows
//   balance. It closes to the step's Newton, and to rounding.
// - Over a run each power P is summed as the steps sum a charge (advance.js bookCharge): E_n = (h·P_n +
//   b·E_n−1)/a, so the sums close as (1) does, at the formula's order. What a store then took up, E_j, isn't
//   its change of free energy over the step, which is a state's:
//     ΔF_j = Ξ_j(n)·ΔX_j − B_j,   B_j = ∫₀¹ (1 − s)·Δx·K(x + s·Δx)·Δx ds ≥ 0                          (2)
//   (the Bregman divergence, from the law's own slopes K: no difference of two energies; a diffuse layer's
//   along a path that keeps its edge neutral, where alone it has a free energy: layerDivergence). Their
//   difference, Σ (E_j − ΔF_j), is stepError: the time formula's own, second order under BDF2 and of
//   either sign, first order and ≥ 0 under BE. So over a run
//     input = dissipation + ties + out + ΔF + stepError + residual                                   (3)
//   the residual rounding and Newton's. B enters (2) and stepError alike, so (3) holds whatever B is: B is
//   checked apart (test/energy.test.js: ΔF round a closed path is 0, and closed forms).
// - A jump of the drive moves the stores at once, at kept amounts: the work done is Ξ at the state after it
//   times ΔX, so what is lost is Σ B_j (half the work, where the stores are linear), whatever resistance the
//   charge crossed. It isn't in the device's channels: its own entry, 'jump'.
// - A gate's fraction stores no free energy (features.js 'state'), so it's in no entry. A species' entry
//   includes its μ° times its change of amount: one that enters or leaves at a bath moves with the μ° table,
//   and out's chemical part by as much the other way.
//
// energyPlan(model) → the entries and the compiled terms, kept per layout.
// energyMeter(model, carried, time) → { step(before, after, h, q, dS, current), jump(before, after, dS,
//   charge), out(): what a state carries }, before and after samples { u, uLo, V, ws } evaluated there, dS the
//   stores' changes (storage.js), current each terminal's over the step, A/m² (its ledger's), charge its
//   impulse, C/m². carried: the last state's energy, or null (the run begins at time).
// state.energy = { from (the run's start, s), power, run (per entry, W and J by the book's unit), last (the
//   last step's energies, for b·E_n−1), change (ΔX of the last step), jump, stored (ΔF per stored entry),
//   scale } (power absent just after a jump: no step behind it).
import { affine } from './assemble.js';
import { affineChange } from './storage.js';
import { channelChange } from './step-equation.js';
import { conductorLink } from './step-start.js';
import { addTerm } from './kernels/sum.js';

const head = (id) => id.slice(0, id.indexOf('@') < 0 ? undefined : id.indexOf('@'));

// Σ of compiled affine inputs, weighted, as one (equal slots and drives merged, so levels cancel exactly)
function combined(list) {
  const slots = new Map(), drive = new Map();
  let constant = 0;
  for (const [x, w] of list) {
    if (!w) continue;
    constant += w * x.constant;
    x.form.slots.forEach((s, k) => slots.set(s, (slots.get(s) ?? 0) + w * x.form.weights[k]));
    for (const [t, v] of x.drive) drive.set(t, (drive.get(t) ?? 0) + w * v);
  }
  const kept = [...slots].filter(([, w]) => w !== 0);
  return { constant, form: { slots: Int32Array.from(kept, ([s]) => s), weights: Float64Array.from(kept, ([, w]) => w) }, drive: [...drive].filter(([, w]) => w !== 0) };
}
// a list of affine inputs in flat arrays, and their values at a sample: each sum kept in two words (exact:
// an affinity, whose levels cancel), or hi and lo apart
function tableOf(list) {
  const start = new Int32Array(list.length + 1), from = new Int32Array(list.length + 1);
  list.forEach((x, i) => { start[i + 1] = start[i] + x.form.slots.length; from[i + 1] = from[i] + x.drive.length; });
  return { n: list.length, start, from, constant: Float64Array.from(list, (x) => x.constant),
    slot: Int32Array.from(list.flatMap((x) => [...x.form.slots])), weight: Float64Array.from(list.flatMap((x) => [...x.form.weights])),
    drive: Int32Array.from(list.flatMap((x) => x.drive.map(([t]) => t))), share: Float64Array.from(list.flatMap((x) => x.drive.map(([, w]) => w))) };
}
function valuesOf(T, s, acc, out, exact = false) {
  const { start, from, constant, slot, weight, drive, share } = T, { u, uLo, V } = s;
  for (let i = 0; i < T.n; i++) {
    if (exact) {
      acc[0] = constant[i]; acc[1] = 0;
      for (let d = from[i]; d < from[i + 1]; d++) addTerm(acc, share[d], V[drive[d]], 0);
      for (let k = start[i]; k < start[i + 1]; k++) addTerm(acc, weight[k], u[slot[k]], uLo[slot[k]]);
      out[i] = acc[0] + acc[1];
    } else {
      let hi = constant[i], lo = 0;
      for (let d = from[i]; d < from[i + 1]; d++) hi += share[d] * V[drive[d]];
      for (let k = start[i]; k < start[i + 1]; k++) { hi += weight[k] * u[slot[k]]; lo += weight[k] * uLo[slot[k]]; }
      out[i] = hi + lo;
    }
  }
  return out;
}
const unknown = (s) => ({ constant: 0, form: { slots: [s], weights: [1] }, drive: [] });

const plans = new WeakMap();
export function energyPlan(model) {
  const L = model.layout;
  let plan = plans.get(L);
  if (plan) return plan;
  const { n } = L, nT = model.terminals.length;
  const holdOf = new Map(L.holds.map((h) => [L.readbacks[h.readback].index, h]));
  // the level of a row: its slot, or what holds it (a neutral hold's φ̂ is still a slot)
  const levelOf = (row) => {
    if (row < n) return unknown(row);
    const h = holdOf.get(row);
    return h.neutral ? unknown(h.slot) : h.level;
  };
  const voltageOf = (t) => (L.terminalSlot[t] >= 0 ? unknown(L.terminalSlot[t]) : { constant: 0, form: { slots: [], weights: [] }, drive: [[t, 1]] });
  const speciesOf = (row) => (row < n ? L.species[row] : L.readbacks[row - n].species);
  const entries = [], index = new Map();
  const entry = (kind, key, record) => {
    const k = `${kind}|${key}`;
    if (!index.has(k)) { index.set(k, entries.length); entries.push({ kind, key: k, record }); }
    return index.get(k);
  };
  // Book a place for each loss and input, including a zero. Only active channels enter the step.
  const channels = L.readChannels.filter((c) => c.carries === 'species').map((c) => {
    const work = c.secondLaw === 'driven' ? `${c.work.by}: ${c.work.name}` : c.fixed && c.secondLaw !== 'tie' ? `fixed: ${c.fixed.name}` : null;
    const splits = c.secondLaw === 'driven' && c.work.by === 'flow' && !!c.law?.carriedPower;
    return { c, splits,
      loss: c.secondLaw === 'tie' ? entry('tie', '', c) : c.secondLaw !== 'driven' || splits ? entry('loss', `${c.record}|${head(c.id)}|${c.ends.length ? speciesOf(c.ends[0].row) : -1}`, c) : -1,
      work: work === null ? -1 : entry('input', work, c) };
  }).filter(({ c }) => !c.off);
  // the stores: X_j's change is dS[index] (a species', a plate's) or a displacement's own (from nS on)
  const nS = L.stores.length, stores = [], charges = [];
  for (const st of L.stores) {
    if (st.of === 'state' || st.law.name === 'constant') continue;
    const xi = combined([...(st.row >= 0 ? [[levelOf(st.row), 1]] : []), ...(st.gauss >= 0 ? [[levelOf(st.gauss), -st.charge]] : []), ...(st.terminal >= 0 ? [[voltageOf(st.terminal), st.charge]] : [])]);
    stores.push({ at: st.index, xi, law: st.law, params: st.params, inputs: st.inputs, scale: 1, ...(st.isotherm && { whole: true }), group: entry('stored', `${st.record}|${head(st.id)}|${st.of === 'species' ? speciesOf(st.row) : -1}`, st) });
  }
  const gaussRow = (r) => (r < n ? L.rowKind[r] === 'gauss' || L.rowKind[r] === 'neutrality' : L.readbacks[r - n].kind === 'charge');
  // (a diffuse layer's excesses and its charge are one isotherm, its divergence taken whole: layerDivergence)
  const layers = new Map();
  for (const st of L.stores) if (st.isotherm) layers.set(st.isotherm, [...(layers.get(st.isotherm) ?? []), st]);
  for (const c of L.channels) {
    if (c.carries !== 'charge' || !c.ends.length || !c.ends.every((e) => gaussRow(e.row))) continue;
    const at = nS + charges.length;
    charges.push({ c, at });
    stores.push({ at, xi: combined(c.ends.map((e) => [levelOf(e.row), -e.nu])), law: c.slot >= 0 ? null : c.law, params: c.params, inputs: c.inputs, scale: c.scale, group: entry('stored', `${c.record}|${head(c.id)}|-1`, c), ...(layers.has(c.isotherm) && { layer: layers.get(c.isotherm) }) });
  }
  // what leaves at each terminal: its held boxes' supplies at their levels, its plates' charge at its
  // voltage, and its held Gauss rows' (the plate facing a pinned or neutral end) at their φ̂
  const supplies = [], plates = [];
  for (const h of L.holds) {
    const rb = L.readbacks[h.readback], level = levelOf(rb.index);
    if (rb.kind === 'supply') supplies.push({ t: rb.terminal, row: rb.index - n, level, stores: L.stores.filter((st) => st.row === rb.index).map((st) => st.index) });
    else plates.push({ t: rb.terminal, level, terms: [...L.stores.filter((st) => st.gauss === rb.index && st.charge !== 0).map((st) => [st.index, -st.charge]),
      ...charges.flatMap(({ c, at }) => c.ends.filter((e) => e.row === rb.index).map((e) => [at, -e.nu]))] });
  }
  for (const st of L.stores) if (st.terminal >= 0) plates.push({ t: st.terminal, level: voltageOf(st.terminal), terms: [[st.index, st.charge]] });
  // (an electrode's face charge: at a jump it comes in through the metal from the contact that holds it, at
  // the contact's level, from which the metal's differs by its own drop)
  const brought = L.stores.flatMap((st) => {
    const link = st.straddles && st.row >= 0 && st.row < n && conductorLink(L, st.row);
    return link ? [{ t: link.terminal, j: st.index, level: levelOf(st.row), drop: combined([[link.input, -1 / link.weight]]) }] : [];
  });
  const electrical = model.terminals.map((t) => entry('electrical', t.name, null)), chemical = model.terminals.map((t) => entry('chemical', t.name, null));
  plan = { entries, index, channels, stores, charges, supplies, plates, brought, electrical, chemical, voltage: model.terminals.map((_, t) => voltageOf(t)), nX: nS + charges.length, nS, nT,
    arity: L.arity,
    A: tableOf(channels.map(({ c }) => c.A)), Xi: tableOf(stores.map((st) => st.xi)) };
  plans.set(L, plan);
  return plan;
}

// --- B, the part of Ξ·ΔX the state's own free energy doesn't keep, per RT

// e^d − 1 − d, by its series where the two cancel
function beyondLinear(d) {
  if (Math.abs(d) > 0.02) return Math.expm1(d) - d;
  return d * d * (1 / 2 + d * (1 / 6 + d * (1 / 24 + d * (1 / 120 + d * (1 / 720 + d / 5040)))));
}
// y − ln(1 + y)
function beyondLog(y) {
  if (Math.abs(y) > 0.02) return y - Math.log1p(y);
  return y * y * (1 / 2 - y * (1 / 3 - y * (1 / 4 - y * (1 / 5 - y * (1 / 6 - y * (1 / 7 - y / 8))))));
}
// Gauss–Legendre on [0, 1], two points and four
const RULES = [
  [[0.21132486540518712, 0.7886751345948129], [0.5, 0.5]],
  [[0.06943184420297371, 0.33000947820757187, 0.6699905217924281, 0.9305681557970263], [0.17392742256872692, 0.32607257743127307, 0.32607257743127307, 0.17392742256872692]],
];
const PANELS = 64;
function divergence(st, before, after, dX, scratch) {
  const { law, params, inputs, at } = st, { acc, x0, dx, x, slope } = scratch;
  if (!law || st.whole) return 0; // (a step of φ̂ fixed by a dipole: linear in what crosses it; an excess: its layer's)
  if (law.name === 'linear') return params[0] > 0 ? (0.5 * st.scale * dX * dX) / params[0] : 0; // (linear: ΔX = C·Δx)
  if (law.name === 'ideal') {
    const S = before.ws.amount[at], y = dX / S; // (ΔX = S·(e^d − 1), so B = S·(y − ln(1 + y)) while y resolves d)
    if (y > -0.9 && y < 1e3) return S * beyondLog(y);
    const d = affineChange(inputs[0], before, after, acc);
    // (from the larger of the two amounts, so neither an overflow nor an underflow enters)
    return d <= 0 ? before.ws.amount[at] * beyondLinear(d) : after.ws.amount[at] * (d > 0.02 ? -Math.expm1(-d) - d * Math.exp(-d) : Math.exp(-d) * beyondLinear(d));
  }
  const m = inputs.length;
  let big = 0;
  for (let k = 0; k < m; k++) { x0[k] = affine(inputs[k], before.u, before.uLo, before.V, acc); dx[k] = affineChange(inputs[k], before, after, acc); big = Math.max(big, Math.abs(dx[k])); }
  if (big === 0) return 0;
  if (st.layer) return layerDivergence(st, RULES[big < 0.05 ? 0 : 1], Math.ceil(big), scratch);
  // (the same nodes' Σ K·Δx is ΔX, which is known: where they miss it, a plateau's step inside the path,
  // the panels are halved)
  const [tau, weight] = RULES[big < 0.05 ? 0 : 1], xs = x[m], ks = slope[m];
  for (let panels = Math.max(1, Math.min(PANELS, Math.ceil(big / 2))); ; panels *= 2) {
    let B = 0, sum = 0;
    for (let p = 0; p < panels; p++) for (let q = 0; q < tau.length; q++) {
      const s = (p + tau[q]) / panels;
      for (let k = 0; k < m; k++) xs[k] = x0[k] + s * dx[k];
      law.value(params, xs, ks);
      let g = 0;
      for (let k = 0; k < m; k++) g += ks[k] * dx[k];
      g *= weight[q] / panels;
      sum += g;
      B += (1 - s) * g;
    }
    // (the line between two states can leave where the law has an amount, past Debye–Hückel's fold: the chord's)
    if (!Number.isFinite(B)) return 0.5 * dX * dx[0] * st.scale;
    if (panels >= PANELS || Math.abs(sum - dX) <= 1e-7 * Math.abs(dX) + 1e-14 * Math.abs(after.ws.amount?.[at] ?? 0)) return B * dx[0] * st.scale;
  }
}

// A diffuse layer's, over its charge (D, its own input s = φ̂_plane − φ̂_edge) and its ions' excesses (Γ_i,
// ζ_i at the edge), from x0 by dx. Its free energy is a state's only while the edge it's an excess over is
// neutral (off it ∂Γ_i/∂s and ∂D/∂ζ_i differ, by z_i times one number), and the straight path between two
// neutral edges leaves that at second order. So the path's φ̂_edge is moved by δ(s) to keep Σ z·c on the line
// between its ends, and B = ∫ (Ξ₁ − Ξ)·K·Ξ′ ds along it.
function layerDivergence(st, [tau, weight], panels, { x0, dx, x, slope, at, turned: ds, left, pull }) {
  const { law, params: p, layer, scale } = st, n = p[0], xs = x[n + 1], ks = slope[n + 1];
  const c = (j, zeta) => p[4 + j] * Math.exp(zeta), z = (j) => p[4 + n + j];
  let N0 = 0, dN = 0;
  for (let j = 0; j < n; j++) { const a = c(j, x0[1 + j]); N0 += z(j) * a; dN += z(j) * a * Math.expm1(dx[1 + j]); }
  let B = 0;
  for (let k = 0; k < panels; k++) for (let q = 0; q < tau.length; q++) {
    const s = (k + tau[q]) / panels;
    let delta = 0, turn = 0;
    for (let it = 0; it < 20; it++) {
      let f = -(N0 + s * dN), g = 0, h = -dN;
      for (let j = 0; j < n; j++) { const a = z(j) * c(j, x0[1 + j] + s * dx[1 + j] - z(j) * delta); f += a; g += z(j) * a; h += a * dx[1 + j]; }
      const move = f / g;
      turn = h / g;
      delta += move;
      if (!(Math.abs(move) > 1e-13)) break;
    }
    xs[0] = x0[0] + s * dx[0] - delta; ds[0] = dx[0] - turn; left[0] = (1 - s) * dx[0] + delta;
    for (let j = 0; j < n; j++) { xs[1 + j] = x0[1 + j] + s * dx[1 + j] - z(j) * delta; ds[1 + j] = dx[1 + j] - z(j) * turn; left[1 + j] = (1 - s) * dx[1 + j] + z(j) * delta; }
    let g = 0, d = 0;
    law.value(p, xs, ks);
    for (let j = 0; j <= n; j++) d += ks[j] * ds[j];
    g += left[0] * d;
    for (let i = 0; i < n; i++) {
      const e = layer[i], own = e.params[1];
      at[0] = xs[1 + own]; at[1] = xs[0];
      for (let j = 0, m = 2; j < n; j++) if (j !== own) at[m++] = xs[1 + j];
      e.law.value(e.params, at, pull);
      let r = pull[0] * ds[1 + own] + pull[1] * ds[0];
      for (let j = 0, m = 2; j < n; j++) if (j !== own) r += pull[m++] * ds[1 + j];
      g += left[1 + own] * r;
    }
    B += (weight[q] / panels) * g;
  }
  return B * scale;
}

export function energyMeter(model, carried, time) {
  const plan = energyPlan(model), { entries, nX, nS, nT, arity } = plan, N = entries.length, RT = model.RT, VT = model.VT;
  const acc = new Float64Array(2), views = () => { const a = new Float64Array(arity); return Array.from({ length: arity + 1 }, (_, k) => a.subarray(0, k)); };
  const scratch = { acc, ...Object.fromEntries(['x0', 'dx', 'at', 'turned', 'left', 'pull'].map((k) => [k, new Float64Array(arity)])), x: views(), slope: views() }, dxs = views();
  const power = new Float64Array(N), run = new Float64Array(N), last = new Float64Array(N), stored = new Float64Array(N);
  let change = new Float64Array(nX), previous = new Float64Array(nX), from = time, jump = 0, scale = 0, stepped = false, moved = false, known = false;
  // (a state's energy of another shape, or none: the run begins here)
  if (carried && [carried.run, carried.stored].every((x) => x instanceof Float64Array && x.length === N) && Number.isFinite(carried.from)) {
    ({ from, jump, scale } = carried);
    run.set(carried.run); stored.set(carried.stored); moved = true;
    if (carried.last instanceof Float64Array && carried.last.length === N && carried.change instanceof Float64Array && carried.change.length === nX) { last.set(carried.last); change.set(carried.change); known = true; }
    if (carried.power instanceof Float64Array && carried.power.length === N) { power.set(carried.power); stepped = true; }
  }
  const A = new Float64Array(plan.channels.length), Xi = new Float64Array(plan.stores.length);
  const at = (x, s) => affine(x, s.u, s.uLo, s.V, acc);
  function changes(before, after, dS) {
    [change, previous] = [previous, change];
    change.set(dS.subarray(0, nS));
    for (const { c, at: j } of plan.charges) change[j] = channelChange(c, before, after, acc, dxs);
  }
  return {
    step(before, after, h, q, dS, current) {
      const a = (1 + 2 * q) / (1 + q), b = known ? (q * q) / (1 + q) : 0;
      changes(before, after, dS);
      // D_h X (with no step before it known, a state saved without one: BE's)
      const dh = known ? (j) => (a * change[j] - b * previous[j]) / h : (j) => change[j] / h;
      power.fill(0);
      valuesOf(plan.A, after, acc, A, true);
      for (let i = 0; i < A.length; i++) {
        const { c, splits, loss, work } = plan.channels[i];
        const r = (c.slot >= 0 ? after.u[c.slot] + after.uLo[c.slot] : after.ws.rate[c.index]) * c.scale, p = r * A[i] * RT;
        if (c.secondLaw !== 'driven') {
          power[loss] += p;
          if (work >= 0) power[work] += r * c.fixed.a * RT;
        } else if (splits) {
          const xs = scratch.x[c.inputs.length];
          for (let k = 0; k < xs.length; k++) xs[k] = at(c.inputs[k], after);
          const w = c.law.carriedPower(c.params, xs) * c.scale * RT;
          power[work] += w; power[loss] += p + w;
        } else power[work] -= p;
      }
      valuesOf(plan.Xi, after, acc, Xi);
      for (let i = 0; i < Xi.length; i++) {
        const st = plan.stores[i], xi = Xi[i], dX = change[st.at];
        power[st.group] += xi * dh(st.at) * RT;
        stored[st.group] += (xi * dX - divergence(st, before, after, dX, scratch)) * RT;
      }
      for (const s of plan.supplies) {
        let supply = after.ws.R[s.row];
        for (const j of s.stores) supply += dh(j);
        power[plan.chemical[s.t]] -= supply * at(s.level, after) * RT;
      }
      for (const p of plan.plates) {
        let dQ = 0;
        for (const [j, w] of p.terms) dQ += w * dh(j);
        power[plan.chemical[p.t]] -= dQ * at(p.level, after) * RT;
      }
      for (let t = 0; t < nT; t++) {
        const e = -at(plan.voltage[t], after) * VT * current[t];
        power[plan.electrical[t]] = e;
        power[plan.chemical[t]] -= e;
      }
      for (let k = 0; k < N; k++) {
        const E = known ? (h * power[k] + b * last[k]) / a : h * power[k];
        last[k] = E; run[k] += E; scale += Math.abs(E);
      }
      stepped = moved = known = true;
    },
    jump(before, after, dS, charge) {
      changes(before, after, dS);
      const out = new Float64Array(nT);
      for (const s of plan.supplies) for (const j of s.stores) out[s.t] -= change[j] * at(s.level, after) * RT;
      for (const p of plan.plates) for (const [j, w] of p.terms) out[p.t] -= w * change[j] * at(p.level, after) * RT;
      let lost = 0;
      for (const { t, j, level, drop } of plan.brought) { const d = at(drop, after) * change[j] * RT; out[t] -= at(level, after) * change[j] * RT + d; lost += d; }
      valuesOf(plan.Xi, after, acc, Xi);
      for (let i = 0; i < Xi.length; i++) {
        const st = plan.stores[i], B = divergence(st, before, after, change[st.at], scratch) * RT, w = Xi[i] * change[st.at] * RT;
        stored[st.group] += w - B; run[st.group] += w - B; lost += B; scale += Math.abs(w);
      }
      for (let t = 0; t < nT; t++) {
        const e = -at(plan.voltage[t], after) * VT * charge[t];
        run[plan.electrical[t]] += e; run[plan.chemical[t]] += out[t] - e;
        scale += Math.abs(e) + Math.abs(out[t] - e);
      }
      jump += lost;
      stepped = known = false;
      moved = true;
    },
    // (null where nothing has moved: a steady start's call of no duration)
    out: () => (!moved ? null : { from, run: Float64Array.from(run), stored: Float64Array.from(stored), jump, scale, ...(stepped && { power: Float64Array.from(power) }), ...(known && { last: Float64Array.from(last), change: Float64Array.from(change) }) }),
  };
}

// A state's energy, read on another drive of the same device (a terminal switched between V, I and R):
// entry by entry, by key. Its steps start afresh there, so only the run's sums go on.
export function energyOnto(model, old, e) {
  const to = energyPlan(model), from = energyPlan(old), at = to.entries.map((x) => from.index.get(x.key));
  if (e.run?.length !== from.entries.length || at.includes(undefined)) return undefined;
  const { power, last, change, ...kept } = e;
  return { ...kept, run: Float64Array.from(at, (k) => e.run[k]), stored: Float64Array.from(at, (k) => e.stored[k]) };
}
