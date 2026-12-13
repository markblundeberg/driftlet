// Convert a potential resolution in RT units into the physical units of the row or cut.
// With compensated levels, unchanged affine differences can still move in their low words.
export const levelFloor = (sensitivity, resolution) => sensitivity * resolution;
export const rowFloor = (gross, sensitivity, rtol, levelTol) => rtol * gross + levelFloor(sensitivity, levelTol);
export const pairResolution = 64 * Number.EPSILON * Number.EPSILON;
const ROUND = 2 * Number.EPSILON;

// Each row's tolerance: rtol of its contributions' magnitudes plus atolRT thermal units of its
// sensitivity, and never less than its multipliers are resolved to. A balance fed by an ideal
// link's multiplier (an immobile node at a face, its flux N 0 at the solution) is known only as
// well as N is, and its partner rows fix N: a partner q resolves it to floor_q/|ν_q|, so row r,
// where N enters as −ν_r·N, has at least |ν_r|·floor_q/|ν_q| from its tightest partner. Its own
// floor alone would ask N to vanish against itself (rtol·|N|: 1.8e-60 against an N of 1.8e-49 that
// the linear solve resolves to 1e-51), or be exactly zero (a zero floor passes no relative
// test). Where no partner has a floor either
// (two immobile nodes joined by a face), the smallest any row has; no row's floor is zero. The
// linear solve takes these floors as its per-row atol, so its ok means "within Newton's own test"
// row by row; its own floor (2ε of a row's undifferenced terms) covers only the rounding of the
// linear system's terms, which for a row of one multiplier at 0 is no floor at all.
// A balance fed by a velocity alone (a closure's flow: a liquid's solvent that alone takes room, its
// amount the closure's and its flux c·v, every term of its row vanishing where v does) is the same:
// known only as well as v is. v enters every species' balance beside it (c_q·v), so the other rows q
// resolve it to res_v = min_q round_q/|∂F_q/∂v|, the largest change in v that moves none of them by
// more than their rounding (round_q: 2ε of row q's terms and 2ε RT of its sensitivity, rounding),
// and such a row r gets Σ_v |∂F_r/∂v|·res_v. Its own floor alone would be rtol of the rounding the factor
// leaves in δv (1e-21 where v is exactly 0, the λ̃ rows in the factor), which passes nothing; where no
// other row reads v (every solute at 0), its own and the least, as before. Lent from the other rows'
// floors (rtol of their terms plus atolRT of their sensitivity), it would be 1e-10 mol/(m²·s) on a port
// cell whose port moves 8e-10 per node, so a water flux wrong by up to that would pass every row, and
// only the polish's last step make it right (test/stefan-frame.test.js). From their rounding it is 5.6e-14
// there, ε·c_S·D/h or so, what the
// elimination resolves v to through the ions' one-way terms, and those solves take their step; a water
// flux off by less than that per node is the polish's alone to put right (the plant's k = 1e-8, its
// water 1e-13 off, still passes at 0 iterations without it). The dilute limit's flow rows converge at
// 1e-8 of it or less, polished or not (c_S 1e2 to 1e6). (Their terms' rounding alone, 2ε·Σ|rate|, lent
// 4e-15 and caught that plant too, but collapses where a species is at rest, its net rates rounding
// themselves: a sealed cell warm from 20 mV to rest stalled at 80 and 160 cells, the water's rows at
// 8e-38 against it)
// A state's row (a gate's fraction, α(1 − x) − βx) is no potential's, so neither term above counts what x's own rounding moves it by: a few ε of α + β at x ≤ 1, its channel's slope
// there. An open gate's net rate, of itself and of kT/e alone, asked for less than one ulp of x.
// (its scratch arrays are the layout's, made once: floors is called every Newton iteration)
const scratch = new WeakMap();
export function floors(L, ws, opts, out) {
  let s = scratch.get(L);
  if (!s) scratch.set(L, (s = { own: new Float64Array(L.n), lent: new Float64Array(L.n), flow: planOf(L), states: L.channels.filter((c) => c.secondLaw === 'modulating' && c.rows.length === 1) }));
  const { own, lent } = s;
  for (let r = 0; r < L.n; r++) own[r] = rowFloor(ws.scale[r], ws.rowJ[r], opts.rtol, opts.atolRT);
  for (const c of s.states) own[c.rows[0]] += 4 * ROUND * Math.abs(c.nu[0] * ws.slopes[c.offset]);
  lent.fill(Infinity);
  for (const c of L.channels) {
    if (c.slot < 0 || c.law || c.rows.length < 2) continue;
    for (let j = 0; j < c.rows.length; j++) {
      for (let q = 0; q < c.rows.length; q++) {
        if (q !== j && own[c.rows[q]] > 0) lent[c.rows[j]] = Math.min(lent[c.rows[j]], (Math.abs(c.nu[j]) * own[c.rows[q]]) / Math.abs(c.nu[q]));
      }
    }
  }
  let least = Infinity;
  for (let r = 0; r < L.n; r++) if (own[r] > 0 && own[r] < least) least = own[r];
  for (let r = 0; r < L.n; r++) {
    out[r] = Number.isFinite(lent[r]) ? Math.max(own[r], lent[r]) : own[r];
    if (!(out[r] > 0)) out[r] = Number.isFinite(least) ? least : Number.MIN_VALUE;
  }
  if (s.flow) lend(s.flow, ws.coefJ, rounding(ws, s.flow.own), out);
  return out;
}

// The same lending for a caller with floors of its own (branch's tangent: the pair's resolution of each
// row's sensitivity), own[r] for the n rows, into out
export function lendFlow(L, ws, own, out) {
  const plan = planOf(L);
  if (plan) lend(plan, ws.coefJ, own, out);
  return out;
}

// Each velocity feeding a flow row, and its resolution by the other rows' rounding (res_v above):
// [[slot, res_v]], empty where there is no flow row. The identities read a flux c·v through a cut as
// known to |∂rate/∂v|·res_v (steady.js cuts)
export function velocityResolution(L, ws, opts) {
  const plan = planOf(L);
  if (!plan) return [];
  const own = plan.own;
  rounding(ws, own);
  return plan.slots.map((v) => [v.slot, resolution(plan, v, ws.coefJ, own)]);
}

// The velocities feeding a flow row (a closure's free row with flow: true), each with its column of
// the J stencils, or null where there is none (once per layout)
const plans = new WeakMap();
function planOf(L) {
  if (!plans.has(L)) plans.set(L, flowPlan(L));
  return plans.get(L);
}
function flowPlan(L) {
  const rows = new Set((L.closures ?? []).filter((cl) => cl.flow && cl.free >= 0).map((cl) => cl.free));
  if (!rows.size) return null;
  const J = L.stencils.J, column = new Map(), feeds = new Set();
  J.forEach((st, j) => {
    st.form.slots.forEach((v, k) => {
      if (L.kind[v] !== 'velocity' || st.form.weights[k] === 0) return;
      if (!column.has(v)) column.set(v, []);
      column.get(v).push([j, st.form.weights[k]]);
      if (Array.from(st.scatter.slots).some((r) => rows.has(r))) feeds.add(v);
    });
  });
  return { rows, slots: [...feeds].map((v) => ({ slot: v, entries: column.get(v) })), J, col: new Float64Array(L.n), own: new Float64Array(L.n) };
}

// v's column |∂F_q/∂v| into plan.col, and res_v = min over the rows q that aren't flow rows of own_q/|∂F_q/∂v|
function resolution(plan, { entries }, coefJ, own) {
  const { rows, J, col } = plan;
  col.fill(0);
  for (const [j, w] of entries) {
    const c = Math.abs(coefJ[j] * w), sc = J[j].scatter;
    for (let k = 0; k < sc.slots.length; k++) col[sc.slots[k]] += c * Math.abs(sc.weights[k]);
  }
  let res = Infinity;
  for (let q = 0; q < col.length; q++) if (col[q] > 0 && own[q] > 0 && !rows.has(q)) res = Math.min(res, own[q] / col[q]);
  return res;
}

// each row's rounding into out (res_v's round_q, above): its floor at rounding's tolerances, 2ε of its
// terms and 2ε RT of its sensitivity (its terms alone, Σ|rate|, are themselves rounding where a species
// is at rest, its channels' net rates a difference of one-way terms of size rowJ)
function rounding(ws, out) {
  for (let r = 0; r < out.length; r++) out[r] = rowFloor(ws.scale[r], ws.rowJ[r], ROUND, ROUND);
  return out;
}
function lend(plan, coefJ, own, out) {
  for (const v of plan.slots) {
    const res = resolution(plan, v, coefJ, own);
    if (!Number.isFinite(res)) continue;
    for (const r of plan.rows) if (plan.col[r] > 0) out[r] = Math.max(out[r], plan.col[r] * res);
  }
}
