// A nonlinear store's finite change over a step, keeping its digits (the 2B faces review's
// finding 8): after − before of two evaluated amounts loses ε·|amount| to cancellation, and at a
// step of 1e-18 s on a charged ε = 0 cell, where a diffuse layer's Γ moves by a part in 1e15 of
// itself, that was the whole change. For a small step the change is the path integral of the law's
// slopes along its inputs, ∫₀¹ ∇f(x₀ + τ·dx)·dx dτ, by Simpson's rule (error ~|dx|⁵/2880 of the
// law's scale); for a large one, after − before (its cancellation ε/|dx| relative). The switch at
// max|dx| = 3e-3 (in the inputs' thermal units) puts both near 1e-14 relative. The rule is for slopes that vary over an
// input's own unit, as e^ζ's do: where they turn faster (Debye–Hückel's near its fold) it misses by more than the two
// amounts' rounding, and the difference is taken, so that no step books an amount that isn't there.
//
// pathChange(value, p, x0, dx, before, after) → the change; value(p, x, slope) the law's value.
// No allocation after the first call per arity.
// A lattice's occupancy turns as fast as its curve is flat or cornered (a measured voltage curve's dθ/dζ has a corner at
// each of its points), and needs its digits there too. It has its exact change:
//
// occupancyChange(rise, p, o, at, dz, change) → θ(ζ + dz) − θ(ζ) for ln(θ/(1 − θ)) + r(θ) = ζ rising in θ, at = [θ, 1 − θ,
//   dθ/dζ] at ζ (a scratch, read at once), change the two evaluated occupancies' difference, kept where it is large enough
//   to have its digits; rise(p, o, x, d, out) → out [r(x + d) − r(x), r′(x + d)], its difference formed without
//   cancelling. Newton on ln(1 + d/θ) − ln(1 − d/(1 − θ)) + r(θ + d) − r(θ) = dz, from the difference or, below what that
//   resolves, dz·dθ/dζ; where that leaves (0, 1) or doesn't settle, the difference.
const SWITCH = 3e-3, ROUNDING = 256 * Number.EPSILON;
// Simpson's nodes and weights (made once: a literal here was four arrays a call)
const TAU = [0, 0.5, 1], WEIGHT = [1, 4, 1];
const scratch = new Map();
function buffers(m) {
  if (!scratch.has(m)) scratch.set(m, { x: new Float64Array(m), s: new Float64Array(m) });
  return scratch.get(m);
}
export function pathChange(value, p, x0, dx, before, after) {
  const m = dx.length;
  let big = 0;
  for (let k = 0; k < m; k++) big = Math.max(big, Math.abs(dx[k]));
  if (!x0 || !(big < SWITCH)) return after - before;
  if (big === 0) return 0;
  const { x, s } = buffers(m);
  let total = 0;
  for (let q = 0; q < 3; q++) {
    const tau = TAU[q], w = WEIGHT[q];
    for (let k = 0; k < m; k++) x[k] = x0[k] + tau * dx[k];
    value(p, x, s);
    let d = 0;
    for (let k = 0; k < m; k++) d += s[k] * dx[k];
    total += w * d;
  }
  const path = total / 6, change = after - before;
  let size = Math.abs(before) + Math.abs(after);
  for (let k = 0; k < m; k++) size += Math.abs(s[k] * x[k]);
  return Math.abs(path - change) <= ROUNDING * size ? path : change;
}

const risen = new Float64Array(2);
export function occupancyChange(rise, p, o, at, dz, change) {
  if (dz === 0) return 0;
  if (!(Math.abs(change) < SWITCH)) return change;
  const th = at[0], bare = at[1];
  let d = Math.abs(change) > 1e-9 * th ? change : dz * at[2], last = Infinity;
  for (let k = 0; k < 12; k++) {
    const x = th + d, y = bare - d;
    if (!(x > 0 && y > 0)) return change;
    rise(p, o, th, d, risen);
    const w = x * y, step = (w * (Math.log1p(d / th) - Math.log1p(-d / bare) + risen[0] - dz)) / (1 + w * risen[1]), size = Math.abs(step);
    d -= step;
    // (to the last digits, or to where they stop improving: 1 + w·r′ is small on a flat stretch, and the sum cancels that much)
    if (size <= 4 * Number.EPSILON * Math.abs(d) || (size <= 1e-6 * Math.abs(d) && size >= last / 2)) return d;
    last = size;
  }
  return change;
}
