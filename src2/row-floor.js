// Convert a potential resolution in RT units into the physical units of the row or cut.
// With compensated levels, unchanged affine differences can still move in their low words.
export const levelFloor = (sensitivity, resolution) => sensitivity * resolution;
export const rowFloor = (gross, sensitivity, rtol, levelTol) => rtol * gross + levelFloor(sensitivity, levelTol);
export const pairResolution = 64 * Number.EPSILON * Number.EPSILON;

// Each row's tolerance: rtol of its contributions' magnitudes plus atolRT thermal units of its
// sensitivity, and never less than its multipliers are resolved to. A balance fed by an ideal
// link's multiplier (an immobile node at a face, its flux N 0 at the solution) is known only as
// well as N is, and its partner rows fix N: a partner q resolves it to floor_q/|ν_q|, so row r,
// where N enters as −ν_r·N, has at least |ν_r|·floor_q/|ν_q| from its tightest partner. Its own
// floor alone would ask N to vanish against itself (rtol·|N|: 1.8e-60 against an N of 1.8e-49 that
// the linear solve resolves to 1e-51, a fuzz device refused for it), or be exactly zero (the cold
// review's finding 4: a zero floor passes no relative test). Where no partner has a floor either
// (two immobile nodes joined by a face), the smallest any row has; no row's floor is zero. The
// linear solve takes these floors as its per-row atol, so its ok means "within Newton's own test"
// row by row; its own floor (2ε of a row's undifferenced terms) covers only the rounding of the
// linear system's terms, which for a row of one multiplier at 0 is no floor at all.
// (its two scratch arrays are the layout's, made once: floors is called every Newton iteration)
const scratch = new WeakMap();
export function floors(L, ws, opts, out) {
  let s = scratch.get(L);
  if (!s) scratch.set(L, (s = { own: new Float64Array(L.n), lent: new Float64Array(L.n) }));
  const { own, lent } = s;
  for (let r = 0; r < L.n; r++) own[r] = rowFloor(ws.scale[r], ws.rowJ[r], opts.rtol, opts.atolRT);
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
  return out;
}
