// The voltage curves of insertion hosts as a page would write or digitize one, for bench/laws.js and bench/families.js: shapes like the measured ones (graphite's steps, a
// layered oxide's slope, a spinel's two nearly flat stretches, a plain line), read at 5 to 200 fillings, evenly or not, to a millivolt or exactly.
const F = 96485.33212331001, RT = 8.31446261815324 * 298.15, VT = RT / F, logit = (x) => Math.log(x / (1 - x)), step = (x, at, wide) => -Math.tanh((x - at) / wide);
const SHAPES = {
  graphite: (r) => { const [a, b] = [r.u(0.15, 0.25), r.u(0.45, 0.6)], s = r.u(0.03, 0.12); return (x) => 0.15 + 0.6 * Math.exp(-x * r0) + 0.04 * step(x, a, s) + 0.02 * step(x, b, s) - 0.03 * x; },
  oxide: (r) => { const slope = r.u(0.5, 1.4), bend = r.u(0, 0.25), wide = r.u(0.08, 0.2); return (x) => 4.4 - slope * x + bend * step(x, 0.6, wide) * 0.5; },
  spinel: (r) => { const gap = r.u(0.05, 0.15), wide = r.u(0.02, 0.06), tilt = r.u(0.005, 0.05); return (x) => 4.05 + gap * 0.5 * step(x, 0.5, wide) - tilt * x; },
  line: (r) => { const slope = r.log(-2, 0); return (x) => 3.8 - slope * x; },
  // (Frumkin's own, and a sharp drop between two flat stretches)
  ideal: (r) => { const g = r.u(-3.5, 30); return (x) => 3.9 - VT * g * x; },
  cliff: (r) => { const at = r.u(0.2, 0.8), drop = r.log(-1, 0.3), wide = r.log(-2.5, -1.3); return (x) => 3 + 0.5 * drop * step(x, at, wide) - 0.02 * x; },
};
const r0 = 60;
/** One of them: { name, x, E } */
export const TABLES = Object.fromEntries(Object.keys(SHAPES).map((name) => [name, (r) => {
  // (what the ideal solution adds, −V_T·ln(x/(1 − x)): all of it as in a formula, some as in a measurement, or none)
  const f = SHAPES[name](r), own = r.pick([1, 1, r.u(0.1, 1), 0]), N = Math.round(r.log(Math.log10(5), Math.log10(200))), edge = r.pick([0.5 / N, 1 / (N + 1), r.log(-3, -1)]);
  let x = Array.from({ length: N }, (_, k) => edge + ((1 - 2 * edge) * k) / (N - 1));
  if (r.chance(0.3)) x = x.map((v, k) => (k && k < N - 1 ? v + (r.u(-0.35, 0.35) * (1 - 2 * edge)) / (N - 1) : v));
  const digits = r.pick([null, 1e-3, 1e-4]), at = (v) => f(v) - own * VT * logit(v);
  return { name, x, E: x.map((v) => (digits ? Math.round(at(v) / digits) * digits : at(v))) };
}]));
/** One the definition takes, compiled: { name, x, E, mu0, p }. (A curve with a flat stretch is drawn again with some of the ideal slope, as its refusal says.) */
export function tableOf(r, ocvTable, RT, F) {
  for (;;) {
    const t = TABLES[r.pick(Object.keys(TABLES))](r), mu0 = r.pick([0, -t.E[t.E.length >> 1] * F, r.u(-5e5, 0)]);
    try { return { ...t, mu0, p: ocvTable({ x: t.x, E: t.E }, mu0, RT, 'ocv', (m) => { throw new Error(m); }) }; } catch { /* another */ }
  }
}

// --- the curve through a table's points as src/ocv.js's contract says it, written again here: Fritsch and Carlson's monotone cubic through what each point has beyond the
// ideal solution's, ζ − ln(x/(1 − x)), straight past the ends: [N, x…, r…, r′…] as the law's own p
export function curveOf({ x, E }, rt = RT) {
  const N = x.length, rs = x.map((v, k) => (-F * E[k]) / rt - logit(v)), h = x.slice(1).map((v, k) => v - x[k]), del = h.map((v, k) => (rs[k + 1] - rs[k]) / v);
  const end = (a, b, p, q) => { if (N === 2) return a; const s = ((2 * p + q) * a - p * b) / (p + q); return s * a <= 0 ? 0 : a * b <= 0 && Math.abs(s) > 3 * Math.abs(a) ? 3 * a : s; };
  const inner = (k) => (del[k - 1] * del[k] > 0 ? (3 * (h[k] + h[k - 1])) / ((2 * h[k] + h[k - 1]) / del[k - 1] + (h[k] + 2 * h[k - 1]) / del[k]) : 0);
  return [N, ...x, ...rs, end(del[0], del[1], h[0], h[1]), ...x.slice(1, -1).map((_, q) => inner(q + 1)), end(del[N - 2], del[N - 3], h[N - 2], h[N - 3])];
}
/** r(x) of such a curve */
export const cubic = (p, x) => {
  const N = p[0];
  if (x <= p[1]) return p[1 + N] + p[1 + 2 * N] * (x - p[1]);
  if (x >= p[N]) return p[2 * N] + p[3 * N] * (x - p[N]);
  let k = 1;
  while (p[k + 1] < x) k++;
  const h = p[k + 1] - p[k], t = (x - p[k]) / h, s = 1 - t;
  return (1 + 2 * t) * s * s * p[k + N] + t * s * s * h * p[k + 2 * N] + t * t * (3 - 2 * t) * p[k + N + 1] - t * t * s * h * p[k + 2 * N + 1];
};
/** E(x) of a table, at a temperature's RT */
export const voltageOf = (t, rt = RT) => { const p = curveOf(t, rt); return (x) => (-rt * (logit(x) + cubic(p, x))) / F; };
