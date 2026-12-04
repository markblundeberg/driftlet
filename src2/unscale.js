// A drive's value read back from its scaled sample (a held voltage's V̂ = V/V_T, a held current's
// I/F): of the values that scale to the sample, the one with the shortest decimal, so that what was
// typed reads back as itself. V/V_T·V_T is 0.49999999999999994 for 0.5, and r.terminals.right.V
// === 0.5 was false (the docs-kit port's item 10). The model knows only the sample, and every value
// that scales to it is the same drive to it, so the choice changes no answer, only its reading.
// unscaled(x, scale) → that value: of x·scale and its neighbours within 2 ulp, one of at most 15
// significant digits that scales back to x (a decimal of 15 digits is one double, DBL_DIG, so a value
// typed is recovered exactly), the fewest digits first; else x·scale as it is. A computed value (16 or
// 17 digits: a carried current a switch holds) reads back as x·scale, unless a neighbour within 2 ulp
// of at most 15 digits scales to the same sample: about 1 in 100 do (200,000 draws, 1,417 of 182,594
// at V_T and 2,059 of 182,615 at F, at most 1.5e-16 apart: review-dec4a F6), each the same drive to
// the model. A neighbour of 16 digits is never taken: the shortest of 16 once moved a held current
// off the reading it was taken from by an ulp (test2/carry.test.js F6). Each drive's readback goes
// through here: r.terminals, a state's controls, and a trace's held V (which read V̂·V_T, 0.5 V as
// 0.49999999999999994 beside r.terminals' 0.5).
const bits = new DataView(new ArrayBuffer(8));
function nudged(v, k) {
  bits.setFloat64(0, Math.abs(v));
  bits.setBigUint64(0, bits.getBigUint64(0) + BigInt(k));
  return v < 0 ? -bits.getFloat64(0) : bits.getFloat64(0);
}
export function unscaled(x, scale) {
  const v0 = x * scale;
  if (!Number.isFinite(v0) || Math.abs(v0) < 1e-300) return v0;
  let best = v0, fewest = 16;
  for (const k of [0, -1, 1, -2, 2]) {
    const v = k === 0 ? v0 : nudged(v0, k), n = digits(v);
    if (v / scale === x && n < fewest) { best = v; fewest = n; }
  }
  return best;
}
// significant digits of v as JavaScript prints it (shortest round trip): 0.5 → 1, 1.2e-7 → 2
function digits(v) {
  const m = String(Math.abs(v)).split('e')[0].replace('.', '').replace(/^0+/, '');
  return m.replace(/0+$/, '').length || 1;
}
