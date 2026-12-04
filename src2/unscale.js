// A drive's value read back from its scaled sample (a held voltage's V̂ = V/V_T, a held current's
// I/F): of the values that scale to the sample, the one with the shortest decimal, so that what was
// typed reads back as itself. V/V_T·V_T is 0.49999999999999994 for 0.5, and r.terminals.right.V
// === 0.5 was false (the docs-kit port's item 10). The model knows only the sample, and every value
// that scales to it is the same drive to it, so the choice changes no answer, only its reading.
// unscaled(x, scale) → that value, from x·scale and its neighbours within 2 ulp: the shortest that
// scales back to x (the nearest to x·scale among equals), or x·scale where none does.
const bits = new DataView(new ArrayBuffer(8));
function nudged(v, k) {
  bits.setFloat64(0, Math.abs(v));
  bits.setBigUint64(0, bits.getBigUint64(0) + BigInt(k));
  return v < 0 ? -bits.getFloat64(0) : bits.getFloat64(0);
}
export function unscaled(x, scale) {
  const v0 = x * scale;
  if (!Number.isFinite(v0) || Math.abs(v0) < 1e-300) return v0;
  let best = v0, length = Infinity;
  for (const k of [0, -1, 1, -2, 2]) {
    const v = k === 0 ? v0 : nudged(v0, k);
    if (v / scale === x && String(v).length < length) { best = v; length = String(v).length; }
  }
  return best;
}
