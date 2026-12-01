// A nonlinear store's finite change over a step, keeping its digits (the 2B faces review's
// finding 8): after − before of two evaluated amounts loses ε·|amount| to cancellation, and at a
// step of 1e-18 s on a charged ε = 0 cell, where a diffuse layer's Γ moves by a part in 1e15 of
// itself, that was the whole change. For a small step the change is the path integral of the law's
// slopes along its inputs, ∫₀¹ ∇f(x₀ + τ·dx)·dx dτ, by Simpson's rule (error ~|dx|⁵/2880 of the
// law's scale); for a large one, after − before (its cancellation ε/|dx| relative). The switch at
// max|dx| = 3e-3 (in the inputs' thermal units) puts both near 1e-14 relative.
//
// pathChange(value, p, x0, dx, before, after) → the change; value(p, x, slope) the law's value.
// No allocation after the first call per arity.
const SWITCH = 3e-3;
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
  return total / 6;
}
