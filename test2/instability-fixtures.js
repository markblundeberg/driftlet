// Native devices built to be unstable, for the dissipation certificate (stability-dissipation.test.js):
// mass-action networks the definition accepts (no species on both sides of a step, so a cubic or
// trimolecular step goes through an intermediate W), neutral species in a film, the reservoirs held
// at both contacts with a fast diffusivity (uniform across the micron), the network's own species
// blocked. The uniform mode is the network's ODE; the rest diffuse at 1e3 s⁻¹ and faster.
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { GAS_CONSTANT } from '../src2/constants.js';

const T = 298.15, RT = GAS_CONSTANT * T;
const sp = (D, mu0) => ({ D, mu0, cRef: 1 });
const film = (names, mu0, fast, c0, reactions, hold, cells = 8) => ({ T, species: names.map((name) => ({ name, z: 0 })),
  materials: { film: { epsr: 10, species: Object.fromEntries(names.map((n) => [n, sp(fast.includes(n) ? 1e-3 : 1e-9, mu0[n])])) } },
  regions: [{ material: 'film', length: 1e-6, c0, grid: { minCells: cells } }],
  bulkReactions: reactions.map(([equation, kf]) => ({ equation, kf: { film: kf } })),
  contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0, species: hold }, right: { V: 0, phi: 'pinned', zeroCharge: 0, species: hold } } });

// Solved at the given concentrations: every level set to them, then Newton from there. from: a
// model of the same layout to take the start's shape from, where this one's cold solve stalls.
function settle(m, MU0, c, from = m) {
  const L = m.layout, base = solve(from, null);
  if (!base.ok) throw new Error(`start: ${base.reason}`);
  const u = Float64Array.from(base.state.u), names = m.spec.species.map((q) => q.name);
  for (let r = 0; r < L.n; r++) if (L.kind[r] === 'level') { const nm = names[L.species[r]]; if (nm in c) u[r] = Math.log(c[nm]) + MU0[nm] / RT; }
  const s = solve(m, { ...base.state, modelKey: m.key, u, uLo: new Float64Array(L.n), status: 'start' });
  if (!s.ok) throw new Error(`solve: ${s.reason}`);
  const at = (name) => { const v = []; for (let r = 0; r < L.n; r++) if (L.kind[r] === 'level' && names[L.species[r]] === name) v.push(Math.exp(s.state.u[r] + s.state.uLo[r] - MU0[name] / RT)); return v; };
  return { m, s, at };
}

// Schlögl's cubic autocatalysis (the cold review's x/schlogl2.mjs): A + 2X = W, W = 3X, X = B, W fast
// (K = 1e3): dx/dt = 6x² − x³ − 11x + 6b, roots 1, 2, 3 at b = 1 (2 unstable); the middle and upper
// roots merge at x* = 2 + 1/√3, b* = 0.935…
const K = 1e3, kf1 = 12, kb2 = 2, k3 = 11, k4 = 6;
const muW = RT * Math.log(K / kb2), muA = muW - RT * Math.log(K / kf1), muB = RT * Math.log(k4 / k3);
const SCHLOGL = { A: muA, B: muB, X: 0, W: muW };
export const schloglRoots = (b) => {
  const f = (x) => x * x * x - 6 * x * x + 11 * x - 6 * b, out = [];
  let prev = f(0);
  for (let i = 1; i < 6000; i++) {
    const x = (i + 0.5) * 1e-3, v = f(x);
    if (prev * v <= 0) { let lo = x - 1e-3, hi = x; for (let k = 0; k < 60; k++) { const mid = (lo + hi) / 2; if (f(lo) * f(mid) <= 0) hi = mid; else lo = mid; } out.push((lo + hi) / 2); }
    prev = v;
  }
  return out;
};
export function schlogl(b, x) {
  const w = (kf1 * x * x + kb2 * x * x * x) / (2 * K);
  const hold = { A: { type: 'equilibrium', mu: muA }, B: { type: 'equilibrium', mu: muB + RT * Math.log(b) } };
  const m = compile(film(['A', 'B', 'X', 'W'], SCHLOGL, 'AB', { A: 1, B: b, X: x, W: w },
    [['A + 2 X = W', kf1], ['W = 3 X', K], ['X = B', k3]], hold));
  return settle(m, SCHLOGL, { X: x, W: w });
}

// The Brusselator: A = X, 2X + Y = W, W = 3X (fast, K = 1e3), B + X = Y + D, X = E, every step's
// reverse e^−12 of its forward (set by the μ⁰s); A, B, D, E held. With W fast, dx/dt = a − (b+1)x +
// x²y and dy/dt = bx − x²y: x* = a, y* = b/a, and a Hopf at b = 1 + a² (the pair a ± i·√(1 − (b − 2)²/4)
// at a = 1: (b − 2)/2 ± i·…). Its cold solve once stalled: the cold start chained zero
// affinities from the reservoirs, e^12 a step (X at 1.6e5, Y at 4e10); it now starts X, Y, W at their
// c0 (start.js tier 3, c0.test.js). The start here still takes its shape from the network at equal
// μ⁰s, as its tests were written against.
const BRUSS = (g) => ({ A: g * RT, B: 3 * g * RT, D: 0, E: -g * RT, X: 0, Y: 2 * g * RT, W: g * RT });
export function brusselatorDef(b, a = 1, g = 12) {
  const MU0 = BRUSS(g), y = b / a;
  return film(['A', 'B', 'D', 'E', 'X', 'Y', 'W'], MU0, 'ABDE', { A: a, B: b, D: 1, E: 1, X: a, Y: y, W: (a * a * y) / K },
    [['A = X', 1], ['2 X + Y = W', 1], ['W = 3 X', K], ['B + X = Y + D', 1], ['X = E', 1]],
    { A: { type: 'equilibrium', mu: MU0.A + RT * Math.log(a) }, B: { type: 'equilibrium', mu: MU0.B + RT * Math.log(b) },
      D: { type: 'equilibrium', mu: MU0.D }, E: { type: 'equilibrium', mu: MU0.E } });
}
export function brusselator(b, a = 1) {
  return settle(compile(brusselatorDef(b, a, 12)), BRUSS(12), { A: a, B: b, D: 1, E: 1, X: a, Y: b / a, W: (a * b) / K }, compile(brusselatorDef(b, a, 0)));
}
