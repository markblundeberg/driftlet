// Random stacks of films between barriers, and the levels each must have, by a route that shares nothing with the solver:
// given φ(x) (0 where the species are neutral; the returned state's where they're charged, Poisson's rows being Newton's),
// every species' level solves a linear network in e^η, an edge D·w/h between neighbours and a rung k·h/2 at each end of a
// film's segment. Star elimination (a node of conductances g_i leaves g_i·g_j/Σg between each pair) only ever adds, so a
// shunt of 1e-30 of its neighbours keeps its digits. It reads no channel, matrix or residual.
// Astra's, for two films (13 Dec 2026), here for any number, with φ.
import { solution } from '../src/readout.js';
import { rng } from '../bench/families.js';

export const T = 298.15, RT = 8.31446261815324 * T, Vt = RT / 96485.33212331001;
const D = 1e-9, cRef = 1000;

// film | barrier | film | …, one to three barriers of 20 to 200 RT, A held at both ends and free to cross, two or three
// partners (one, now and then) joined to it and to each other by reactions of 1e-40 to 1 /s in each film; a third charged
export function draw(seed) {
  const r = rng(seed), bars = r.pick([1, 1, 2, 2, 3]), charged = r.chance(0.35), z = charged ? 1 : 0, names = r.chance(0.2) ? ['A', 'B', 'C', 'E'] : r.chance(0.12) ? ['A', 'B'] : ['A', 'B', 'C'];
  const partners = names.slice(1), same = r.chance(0.5), slowAll = r.chance(0.2);
  const regions = [], materials = {}, kf = new Map();
  const pairs = partners.map((p) => ['A', p]);
  for (let k = 1; k < partners.length; k++) pairs.push([partners[k - 1], partners[k]]);
  const eq = pairs.map(([a, b]) => ({ equation: `${a} = ${b}`, kf: {} }));
  const sp = { D, mu0: 0, cRef }, level = -r.u(2, 6), c = Math.exp(level);
  for (let f = 0; f < 2 * bars + 1; f++) {
    const name = `${f % 2 ? 'bar' : 'film'}${f >> 1}`, H = r.u(20, 200), species = {}, c0 = {};
    for (const s of names) {
      const h = f % 2 && s !== 'A' ? (same ? H : r.u(20, 200)) : 0;
      species[s] = { ...sp, mu0: h * RT }; c0[s] = cRef * c * Math.exp(-h);
    }
    if (charged) { species.X = { ...sp, mu0: 0 }; c0.X = Object.entries(c0).reduce((t, [, v]) => t + v, 0); }
    materials[name] = { epsr: 10, species };
    regions.push({ name, material: name, length: r.log(-7.7, -6.3), c0 });
    if (!(f % 2)) eq.forEach((q, j) => { q.kf[name] = j < partners.length ? (slowAll || r.chance(0.6) ? r.log(-40, -6) : r.log(-6, 0)) : r.chance(0.8) ? r.log(-4, 0) : r.log(-40, -4); });
  }
  const L = level + r.u(-2, 2), R = r.chance(0.1) ? L : level + r.u(-2, 2);
  // (an ion's level is held by an offset from its terminal's 0 V: A's as drawn, X's at the salt's)
  const hold = (mu) => (charged ? { V: 0, terminal: 'A', phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', offset: mu * Vt }, X: { type: 'equilibrium', offset: -(level + Math.log(names.length)) * Vt } } }
    : { V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: mu * RT } } });
  const contacts = { left: hold(L), right: hold(R) };
  const def = { T, species: [...names.map((name) => ({ name, z })), ...(charged ? [{ name: 'X', z: -1 }] : [])], materials, regions, interfaces: Array(2 * bars).fill({ dipole: 0 }), bulkReactions: eq, contacts };
  return { def, info: { seed, bars, charged, names, pairs, L, R } };
}

// the worst difference of a state's levels from the network's (RT), and where
export function truthGap(m, state, def, { names, pairs, L, R }) {
  const s = solution(m, state), x = Array.from(m.x), n = x.length, regionOf = m.spec.grid.nodeRegion;
  const phi = s.phi ? Array.from(s.phi, (v) => v / Vt) : new Array(n).fill(0), z = def.species[0].z;
  // nodes at a face share their levels (every face is an ideal link)
  const id = []; let N = 0;
  for (let i = 0; i < n; i++) id.push(i && x[i] === x[i - 1] ? N - 1 : N++);
  const q = names.length, at = (i, k) => id[i] * q + k, adj = Array.from({ length: N * q }, () => new Map());
  const add = (i, j, g) => { if (!(g > 0)) return; const a = g + (adj[i].get(j) ?? 0); adj[i].set(j, a); adj[j].set(i, a); };
  const mats = def.regions.map((r) => def.materials[r.material].species);
  for (let i = 0; i + 1 < n; i++) {
    if (x[i] === x[i + 1]) continue;
    const reg = regionOf[i + 1] === regionOf[i] ? regionOf[i] : null;
    if (reg === null) throw new Error('segment across a face');
    const h = x[i + 1] - x[i], a = z * phi[i], b = z * phi[i + 1], d = b - a, w = (Math.abs(d) < 1e-12 ? 1 : d / Math.expm1(d)) * Math.exp(-a);
    names.forEach((sp, k) => add(at(i, k), at(i + 1, k), (D / h) * w * Math.exp(-mats[reg][sp].mu0 / RT)));
    pairs.forEach(([p, r], j) => { const kf = def.bulkReactions[j].kf[def.regions[reg].material]; if (!kf) return; for (const g of [i, i + 1]) add(at(g, names.indexOf(p)), at(g, names.indexOf(r)), (h / 2) * kf * Math.exp(-z * phi[g])); });
  }
  const held = new Set([at(0, 0), at(n - 1, 0)]), eta = new Float64Array(N * q), ops = [];
  eta[at(0, 0)] = Math.exp(L); eta[at(n - 1, 0)] = Math.exp(R);
  for (let i = 0; i < N * q; i++) {
    if (held.has(i)) continue;
    const es = [...adj[i]], sum = es.reduce((t, [, g]) => t + g, 0);
    ops.push([i, es, sum]);
    for (const [j, g] of es) { adj[j].delete(i); for (const [l, f] of es) if (l > j) add(j, l, (g / sum) * f); }
  }
  for (const [i, es, sum] of ops.reverse()) for (const [j, g] of es) eta[i] += (g / sum) * eta[j];
  let worst = 0, where = null;
  names.forEach((sp, k) => { for (let i = 0; i < n; i++) { const e = Math.abs(s.mu[sp][i] / RT - Math.log(eta[at(i, k)])); if (!(e <= worst)) { worst = e; where = `${sp}@${i}`; } } });
  return { worst, where };
}
