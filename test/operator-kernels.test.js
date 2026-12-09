// The operator's real apply, contractReal, runs its loop-invariant cases (measuring with a low word,
// and neither) in loops of their own. Each must be the general loop's arithmetic, the same operations
// in the same order: every output word equal to the bit (Object.is) to the general loop's, kept here
// word for word as it was before the split (2.0/speed-c). Random forms and scatters, with unit and
// non-unit weights, zero coefficients, and values spread over 300 decades so every rounding term counts.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { contractKernel } from '../src/operator.js';

const SPLIT = 134217729;
function productError(a, b, p) {
  const ca = SPLIT * a, ah = ca - (ca - a), al = a - ah;
  const cb = SPLIT * b, bh = cb - (cb - b), bl = b - bh;
  const e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
  return e - e === 0 ? e : 0;
}
// the general loop, as operator.js had it before its cases were split
function reference(P, t0, t1, coef, transposed, v, vLo, hi, lo, scale, spread) {
  const inStart = transposed ? P.sStart : P.fStart, inSlot = transposed ? P.sSlot : P.fSlot;
  const inW = transposed ? P.sW : P.fW, outStart = transposed ? P.fStart : P.sStart;
  const outSlot = transposed ? P.fSlot : P.sSlot, outW = transposed ? P.fW : P.sW;
  const measure = scale !== null;
  for (let t = t0; t < t1; t++) {
    const c = coef[t];
    if (c === 0) continue;
    let h = 0, l = 0, g = 0;
    for (let j = inStart[t], end = inStart[t + 1]; j < end; j++) {
      const w = inW[j], k = inSlot[j], u = v[k], p = w * u, s = h + p, z = s - h;
      l += (h - (s - z)) + (p - z);
      if (w !== 1 && w !== -1) l += productError(w, u, p);
      if (vLo !== null) l += w * vLo[k];
      if (measure) g += Math.abs(p);
      h = s;
    }
    const vh = c * h;
    let vl = c * l;
    if (c !== 1 && c !== -1) vl += productError(c, h, vh);
    const size = measure ? Math.abs(vh) : 0, gross = measure ? Math.abs(c) * g : 0;
    for (let j = outStart[t], end = outStart[t + 1]; j < end; j++) {
      const r = outSlot[j], w = outW[j], a = hi[r], q = w * vh, s = a + q, z = s - a;
      let e = (a - (s - z)) + (q - z) + w * vl;
      if (w !== 1 && w !== -1) e += productError(w, vh, q);
      lo[r] += e;
      hi[r] = s;
      if (measure) {
        const aw = Math.abs(w);
        scale[r] += aw * size;
        spread[r] += aw * gross;
      }
    }
  }
}

function rng(seed) {
  let s = seed >>> 0;
  return () => ((s = (Math.imul(s, 1664525) + 1013904223) >>> 0) / 4294967296);
}
function draw(seed) {
  const r = rng(seed), n = 12 + Math.floor(r() * 20), T = 30 + Math.floor(r() * 40);
  const value = () => (r() < 0.5 ? -1 : 1) * (1 + r()) * 10 ** Math.floor(r() * 300 - 150);
  const weight = () => (r() < 0.6 ? (r() < 0.5 ? 1 : -1) : value() * 1e-140 * 10 ** Math.floor(r() * 10));
  const lists = () => {
    const start = new Int32Array(T + 1), slot = [], w = [];
    for (let t = 0; t < T; t++) { const m = 1 + Math.floor(r() * 4); for (let q = 0; q < m; q++) { slot.push(Math.floor(r() * n)); w.push(weight()); } start[t + 1] = slot.length; }
    return [start, Int32Array.from(slot), Float64Array.from(w)];
  };
  const [fStart, fSlot, fW] = lists(), [sStart, sSlot, sW] = lists();
  const coef = Float64Array.from({ length: T }, () => (r() < 0.1 ? 0 : r() < 0.2 ? (r() < 0.5 ? 1 : -1) : value()));
  const v = Float64Array.from({ length: n }, value), vLo = Float64Array.from(v, (x) => x * 1e-17 * r());
  const start = Float64Array.from({ length: n }, () => (r() < 0.5 ? 0 : value()));
  return { P: { fStart, fSlot, fW, sStart, sSlot, sW }, T, n, coef, v, vLo, start };
}
const same = (a, b, what) => { for (let k = 0; k < a.length; k++) assert.ok(Object.is(a[k], b[k]), `${what}[${k}]: ${a[k]} against the general loop's ${b[k]}`); };

test("contractReal's specialised loops are the general loop's arithmetic, to the bit", () => {
  let checked = 0;
  for (let seed = 1; seed <= 60; seed++) {
    const { P, T, n, coef, v, vLo, start } = draw(seed);
    for (const transposed of [false, true]) for (const lowWord of [false, true]) for (const measuring of [false, true]) {
      const out = () => ({ hi: Float64Array.from(start), lo: Float64Array.from(start, (x) => x * 1e-17), scale: measuring ? new Float64Array(n).fill(0.5) : null, spread: measuring ? new Float64Array(n).fill(0.25) : null });
      const a = out(), b = out();
      contractKernel(P, 0, T, coef, transposed, v, lowWord ? vLo : null, a.hi, a.lo, a.scale, a.spread);
      reference(P, 0, T, coef, transposed, v, lowWord ? vLo : null, b.hi, b.lo, b.scale, b.spread);
      const what = `seed ${seed}, ${transposed ? 'transposed' : 'forward'}, ${lowWord ? 'low word' : 'no low word'}, ${measuring ? 'measuring' : 'not measuring'}`;
      same(a.hi, b.hi, `${what}: hi`); same(a.lo, b.lo, `${what}: lo`);
      if (measuring) { same(a.scale, b.scale, `${what}: scale`); same(a.spread, b.spread, `${what}: spread`); }
      checked++;
    }
  }
  assert.equal(checked, 480);
});

// compileOperator reads a stencil's typed-array forms where they are, without form()'s copy: it must
// refuse what form() and the copy's check refused, in the same words, whether the form is typed
// arrays (read in place) or lists (copied as before), and build the same operator from either.
test('compileOperator checks a form read in place as it checked its copy, and builds the same operator', async () => {
  const { compileOperator } = await import('../src/operator.js');
  const typed = (slots, weights) => ({ slots: Int32Array.from(slots), weights: Float64Array.from(weights) });
  const lists = (slots, weights) => ({ slots: [...slots], weights: [...weights] });
  const cases = [
    [[0, -1], [1, 1], /form: invalid slot/],
    [[0, 1], [1, NaN], /form: invalid weight/],
    [[0, 9], [1, 1], /operator: slot outside layout/],
  ];
  for (const make of [typed, lists]) {
    for (const [slots, weights, words] of cases) {
      assert.throws(() => compileOperator({ sizes: [2, 2], J: [{ form: make(slots, weights), scatter: make([0], [1]) }] }), words);
      assert.throws(() => compileOperator({ sizes: [2, 2], J: [{ form: make([0], [1]), scatter: make(slots, weights) }] }), words);
    }
  }
  const J = [[[0, 1], [1, -1], [0], [1]], [[1, 2], [2.5, 1], [1, 2], [-1, 1]], [[2, 3], [1, -3], [3], [1]], [[0, 3], [1e-3, 1], [0, 1], [1, 1]]];
  const ops = [typed, lists].map((make) => compileOperator({ sizes: [2, 2], J: J.map(([fs, fw, ss, sw]) => ({ form: make(fs, fw), scatter: make(ss, sw) })) }));
  const coefJ = Float64Array.from([2, -0.5, 3e5, 7]), x = Float64Array.from([1, -2, 3.5, 4e-3]), y = ops.map(() => new Float64Array(4));
  ops.forEach((plan, k) => plan.bind({ J: coefJ, M: new Float64Array(0), a: 1, b: 0 }).apply(x, y[k]));
  // (and it is the operator the stencils describe: Σ_t scatter · c_t · (form · x), each row summed here)
  const want = new Float64Array(4);
  J.forEach(([fs, fw, ss, sw], t) => { const f = fs.reduce((a, s, q) => a + fw[q] * x[s], 0); ss.forEach((r, q) => { want[r] += sw[q] * coefJ[t] * f; }); });
  want.forEach((w, k) => assert.ok(Math.abs(y[0][k] - w) <= 1e-12 * Math.abs(w), `row ${k}: ${y[0][k]} against the stencils' ${w}`));
  y[0].forEach((v, k) => assert.ok(Object.is(v, y[1][k]), `row ${k}: ${v} against ${y[1][k]}`));
});
