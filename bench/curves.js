// The voltage curves of insertion hosts as a page would write or digitize one, for bench/laws.js and bench/families.js: shapes like the measured ones (graphite's steps, a
// layered oxide's slope, a spinel's two nearly flat stretches, a plain line), read at 5 to 200 fillings, evenly or not, to a millivolt or exactly.
const VT = (8.31446261815324 * 298.15) / 96485.33212331001, logit = (x) => Math.log(x / (1 - x)), step = (x, at, wide) => -Math.tanh((x - at) / wide);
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
