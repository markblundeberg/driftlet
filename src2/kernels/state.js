// Add scale*d to a compact state in place. TwoSum recovers the rounding in each
// increment and renormalizes the pair, so sub-ulp steps survive later subtraction.
export function addToState(u, uLo, d, scale = 1) {
  for (let k = 0; k < u.length; k++) {
    const a = u[k], b = scale * d[k];
    const sum = a + b, bb = sum - a;
    const err = a - (sum - bb) + (b - bb);
    const lo = uLo[k] + err;
    const hi = sum + lo;
    u[k] = hi;
    uLo[k] = lo - (hi - sum);
  }
}
