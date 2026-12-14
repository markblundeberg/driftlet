// A region's end cells, where a layer of charge is thinner than the cell that holds it: each solved again inside,
// between the values its two nodes have, in place of the expansion grid-error.js makes of a cell.
//
// CONTRACT
//
// solveCell(cell, cL, cR, drop, kept) → { left, right, flux, d }: Poisson's equation and each ion's constant flux
// in one cell, on a mesh of its own. cell: { h, eps (εRT/F²), z, D, fixed (the fixed charge, mol/m³) }; cL, cR the
// concentrations at its nodes, drop φ̂_R − φ̂_L. left[i] and right[i] (mol/m²) are ∫(1 − x/h)c_i dx and ∫(x/h)c_i dx,
// flux[i] the species' flux, left to right: all that the rest of the device sees of the cell, since Gauss's law
// weighed with the two hats is
//   −ε̂φ̂′(0) = −ε̂·drop/h − ∫(1 − x/h)ρ dx,   −ε̂φ̂′(h) = −ε̂·drop/h + ∫(x/h)ρ dx,
// the grid's own two rows with a hat's amounts in its half-boxes' place. d[p] = { left, right, flux }: the
// derivatives along ln cL (p = 0 … m − 1), ln cR (m … 2m − 1) and drop (2m), taken with each ion's share of the
// resistance to every point held still (exact at rest; with a current, near enough for Newton). kept ({}) carries
// the mesh and the profile from one call to the next. null where the profile doesn't converge.
// layeredCells(model, ws, M) → the cells to solve again, at most MOST at each end of a region, each with its places
// in the layout (M: grid-error.js mapOf), and kept[r], the nodes [from, to] a region keeps. A cell is one where
// the expansion's size (h²|ρ|/ε, or h over the Debye length where there is charge, however weak beside a wall's field) passes FROM. None in a region
// with anything solveCell hasn't: a graded property, a table of fixed charge, a species that doesn't move.
// swapCells(accepted, p, cells, { start, push, counted }) → true, the cells' places in p filled in: where each
// cell's own solution, the curved laws at the faces and contacts they end at, and the linear device between them
// all agree. p: the primitives without the cells. false, p untouched, where Newton doesn't get there.
// start() is the device's correction e for p as given; push({ row | store | channel }) for one mol of a Gauss
// row's charge, of a store's amount as the conservation laws count it, or of a channel's transfer; counted(store),
// what each law counts of it.
// docs/internals.md, "A layer inside one cell".
import { FARADAY, EPS0 } from './constants.js';
import { evaluateForm } from './forms.js';
import { powi } from './pow.js';
import { affine } from './assemble.js';
import { linear, constant, ideal } from './constitutive.js';
import { solveDense } from './kernels/dense.js';

const FROM = 0.5, MOST = 2;

// The mesh: from each end's Debye length, growing, to a cell of h/COARSE. (Its charge is right to half a percent.)
const FIRST = 0.15, GROWTH = 1.2, COARSE = 24;
function meshOf(h, lambdaL, lambdaR) {
  const most = h / COARSE, side = [[], []];
  let sum = 0, next = [lambdaL, lambdaR].map((l) => Math.min(most, FIRST * l));
  while (sum < h * (1 - 1e-12)) {
    const at = next[0] <= next[1] ? 0 : 1;
    side[at].push(next[at]); sum += next[at];
    next[at] = Math.min(most, next[at] * GROWTH);
  }
  return Float64Array.from([...side[0], ...side[1].reverse()], (d) => (d * h) / sum);
}
// (e^t − 1)/t
const ramp = (t) => (Math.abs(t) < 1e-5 ? 1 + t / 2 : Math.expm1(t) / t);

export function solveCell({ h, eps, z, D, fixed }, cL, cR, drop, kept = {}) {
  const m = z.length, debye = (c) => Math.sqrt(eps / Math.max(z.reduce((t, zi, i) => t + zi * zi * c[i], 0), 1e-300));
  // (the finest Debye length met yet, by octaves: a mesh a converging caller stops changing)
  const octave = (l) => Math.max(-40, Math.floor(Math.log2(l / h))), fine = kept.fine ?? [0, 0], want = [octave(debye(cL)), octave(debye(cR))];
  if (!kept.mesh || want[0] < fine[0] || want[1] < fine[1]) {
    kept.fine = [Math.min(fine[0], want[0]), Math.min(fine[1], want[1])];
    const mesh = meshOf(h, h * powi(2, kept.fine[0]), h * powi(2, kept.fine[1])), x = new Float64Array(mesh.length + 1);
    for (let k = 0; k < mesh.length; k++) x[k + 1] = x[k] + mesh[k];
    const { x: x0, v: v0 } = kept, v = Float64Array.from(x, (xk) => {
      if (!x0) return (drop * xk) / h;
      let j = 0;
      while (j < x0.length - 2 && x0[j + 1] < xk) j++;
      return v0[j] + ((v0[j + 1] - v0[j]) * (xk - x0[j])) / (x0[j + 1] - x0[j]);
    });
    Object.assign(kept, { mesh, x, v });
  }
  const { mesh, x } = kept, n = mesh.length, v = Float64Array.from(kept.v), w = new Float64Array(n + 1);
  for (let k = 0; k < n; k++) { w[k] += mesh[k] / 2; w[k + 1] += mesh[k] / 2; }
  const moved = drop - v[n];
  for (let k = 0; k <= n; k++) v[k] += (moved * x[k]) / h;
  // At a profile v, an ion's flux is constant where c = e^{−zv}(cL·(1 − s) + aR·s), s the share of its resistance
  // ∫e^{zv} to the left of x and aR = cR·e^{z·drop}: cl and cr, the two ends' parts. (Each share is summed from its
  // own end: 1 less the other loses a layer's ion to rounding past some 35 kT/e.)
  const aR = cR.map((c, i) => c * Math.exp(z[i] * drop)), whole = new Float64Array(m), lists = () => z.map(() => new Float64Array(n + 1)), cl = lists(), cr = lists(), part = lists();
  const diag = new Float64Array(n + 1), piv = new Float64Array(n + 1), r = new Float64Array(n + 1);
  const profiles = () => {
    for (let i = 0; i < m; i++) {
      const zi = z[i], resist = part[i], left = cl[i], right = cr[i];
      let sum = 0, e = 1;
      right[0] = 0;
      for (let k = 0; k < n; k++) { sum += resist[k] = mesh[k] * e * ramp(zi * (v[k + 1] - v[k])); e = Math.exp(zi * v[k + 1]); right[k + 1] = (sum * aR[i]) / e; left[k + 1] = 1 / e; }
      whole[i] = sum;
      left[0] = 1; left[n] = 0;
      let rest = 0;
      for (let k = n - 1; k >= 0; k--) { rest += resist[k]; left[k] *= (rest * cL[i]) / sum; }
      for (let k = 1; k <= n; k++) right[k] /= sum;
    }
  };
  // the Poisson rows' residual (r) and tridiagonal (piv, factored), the shares held still; solve: T·y = y's own start, zero at both ends
  const rows = () => {
    for (let k = 1; k < n; k++) {
      let rho = fixed, slope = 0;
      for (let i = 0; i < m; i++) { const c = cl[i][k] + cr[i][k]; rho += z[i] * c; slope += z[i] * z[i] * c; }
      const up = eps / mesh[k - 1], down = eps / mesh[k];
      r[k] = w[k] * rho + down * (v[k + 1] - v[k]) - up * (v[k] - v[k - 1]);
      diag[k] = w[k] * slope + up + down;
      piv[k] = diag[k] - (k > 1 ? (up * up) / piv[k - 1] : 0);
    }
  };
  const solve = (y) => {
    y[0] = y[n] = 0;
    for (let k = 2; k < n; k++) y[k] += ((eps / mesh[k - 1]) * y[k - 1]) / piv[k - 1];
    for (let k = n - 1; k > 0; k--) y[k] = (y[k] + (eps / mesh[k]) * y[k + 1]) / piv[k];
    return y;
  };
  for (let it = 0, most = Infinity; !(most < 1e-10 * (1 + Math.abs(drop))); it++) {
    if (it === 80) return null;
    profiles(); rows(); solve(r);
    most = r.reduce((t, y) => Math.max(t, Math.abs(y)), 0);
    if (!(most < Infinity)) return null;
    const step = Math.min(1, 2 / most);
    for (let k = 1; k < n; k++) v[k] += step * r[k];
  }
  profiles(); rows();
  kept.v = v;
  const hats = (of) => {
    const left = new Float64Array(m), right = new Float64Array(m);
    for (let i = 0; i < m; i++) for (let k = 0; k <= n; k++) { const q = w[k] * of(i, k), t = x[k] / h; left[i] += q * (1 - t); right[i] += q * t; }
    return { left, right };
  };
  const flux = Float64Array.from(z, (_, i) => (D[i] * (cL[i] - aR[i])) / whole[i]), d = [];
  for (let p = 0; p <= 2 * m; p++) {
    // c's change with the profile held (own), the profile's change y, and both
    const own = (i, k) => (p === 2 * m ? z[i] * cr[i][k] : p === i ? cl[i][k] : p === i + m ? cr[i][k] : 0), y = new Float64Array(n + 1);
    for (let k = 1; k < n; k++) for (let i = 0; i < m; i++) y[k] += w[k] * z[i] * own(i, k);
    if (p === 2 * m) y[n - 1] += eps / mesh[n - 1];
    solve(y);
    if (p === 2 * m) y[n] = 1;
    d.push({ ...hats((i, k) => own(i, k) - z[i] * (cl[i][k] + cr[i][k]) * y[k]), flux: Float64Array.from(z, (zi, i) => {
      let stretch = 0; // (d ln ∫e^{zv})
      for (let k = 0; k < n; k++) stretch += (part[i][k] * zi * (y[k] + y[k + 1])) / (2 * whole[i]);
      return (D[i] * (p === i ? cL[i] : p === i + m ? -aR[i] : p === 2 * m ? -zi * aR[i] : 0)) / whole[i] - flux[i] * stretch;
    }) });
  }
  return { ...hats((i, k) => cl[i][k] + cr[i][k]), flux, d };
}

export function layeredCells(model, ws, M) {
  const { spec, layout: L, RT } = model, { grid, species, regions, materials } = spec, { ns } = M, cells = [], kept = [];
  if (spec.geometry && spec.geometry.type !== 'planar') return Object.assign(cells, { kept });
  regions.forEach((reg, r) => {
    const mat = materials[reg.material], g0 = grid.regionStart[r], g1 = grid.regionEnd[r], most = Math.min(MOST, (g1 - g0 - 2) >> 1);
    if (mat.conductor || !(mat.epsr > 0) || reg.fixedProfile || reg.gradeEpsr || reg.grade?.some(Boolean) || most < 1) return;
    const here = species.map((_, i) => i).filter((i) => M.store[g0 * ns + i] >= 0);
    if (!here.length || reg.velocity || M.ports.some((p) => p.region === r) || here.some((i) => M.flux[g0 * ns + i] < 0 || L.stores[M.store[g0 * ns + i]].law !== ideal)) return;
    const eps = (mat.epsr * EPS0 * RT) / (FARADAY * FARADAY), fixed = reg.fixedCharge / FARADAY, z = here.map((i) => species[i].z), D = here.map((i) => mat.D[i]);
    // (there is charge: past 1e-3 of what is there, or, at a weakly charged wall, past a hundredth of the field's)
    const size = (g, h, seg) => {
      let net = fixed, gross = Math.abs(fixed), screen = 0;
      here.forEach((i, j) => { const c = ws.amount[M.store[g * ns + i]] / grid.vol[g]; net += z[j] * c; gross += Math.abs(z[j]) * c; screen += z[j] * z[j] * c; });
      const held = Math.abs(net) * grid.vol[g], charged = Math.abs(net) > 1e-3 * gross || (Math.abs(net) > 1e-9 * gross && held > 1e-2 * (held + Math.abs(ws.rate[M.disp[seg]])));
      return Math.max((h * h * Math.abs(net)) / eps, charged ? h * Math.sqrt(screen / eps) : 0);
    };
    const ends = [g0, g1], stores = (g) => here.map((i) => L.stores[M.store[g * ns + i]]);
    for (const [side, step] of [[0, 1], [1, -1]]) for (let k = 0; k < most; k++) {
      const outer = ends[side], inner = outer + step, seg = Math.min(outer, inner), h = grid.segLength[seg];
      if (!(Math.max(size(outer, h, seg), size(inner, h, seg)) > FROM)) break;
      cells.push({ h, eps, z, D, fixed, region: r, outer, left: stores(seg), right: stores(seg + 1), flux: here.map((i) => L.channels[M.flux[seg * ns + i]]), disp: L.channels[M.disp[seg]] });
      ends[side] = inner;
    }
    if (ends[0] > g0 || ends[1] < g1) kept[r] = ends;
  });
  return Object.assign(cells, { kept });
}

// A cell as what its ends change by: reads, the forms of e it depends on (each ln c at its left, at its right, and
// φ̂_L − φ̂_R), and at(y), its solution there less the grid's, whose rows the factor already holds to first order.
function cellPart(q, { model, state, ws }, acc) {
  const m = q.z.length, kept = {}, stores = [...q.left, ...q.right], half = q.h / 2, reads = [...stores.map((st) => st.inputs[0].form), q.disp.inputs[0].form];
  const c = stores.map((st) => ws.amount[st.index] / model.spec.grid.vol[st.box]), drop = -affine(q.disp.inputs[0], state.u, state.uLo, state.driveSample, acc);
  // (a flux's inputs are ζ_L, ζ_R, η_R − η_L and z·drop)
  const rate = q.flux.map((f) => ws.rate[f.index]), slope = q.flux.map((f, i) => { const s = new Float64Array(2 * m + 1), [a, b, e, d] = ws.slopes.subarray(f.offset, f.offset + 4); s[i] = a - e; s[i + m] = b + e; s[2 * m] = -q.z[i] * (e + d); return s; });
  // (an ion at one level across the cell stays so: its transfer is none, and pushes nothing)
  const moves = q.flux.map((_, i) => Math.abs(Math.log(c[m + i] / c[i]) + q.z[i] * drop) > 1e-9);
  return { stores, channels: q.flux.filter((_, i) => moves[i]), reads, at(y) {
    const now = c.map((v, j) => v * Math.exp(y[j])), s = solveCell(q, now.slice(0, m), now.slice(m), drop - y[2 * m], kept);
    if (!s) return null;
    const along = (of) => Float64Array.from(reads, (_, p) => (p === 2 * m ? -of(s.d[p]) : of(s.d[p]))), only = (list) => list.filter((_, i) => moves[i]);
    const a = stores.map((_, j) => (j < m ? s.left[j] : s.right[j - m]) - half * c[j] * (1 + y[j])), da = stores.map((_, j) => { const g = along((d) => (j < m ? d.left[j] : d.right[j - m])); g[j] -= half * c[j]; return g; });
    const b = rate.map((v, i) => s.flux[i] - v - slope[i].reduce((t, g, p) => t + g * y[p], 0)), db = rate.map((_, i) => along((d) => d.flux[i]).map((g, p) => g - slope[i][p]));
    return { a, da, b: only(b), db: only(db) };
  } };
}
// A law where a solved cell ends (an electrode's reaction, an adsorbed layer): its value at the corrected wall, less
// the straight line the factor holds.
function lawPart(q, isStore, { state, ws }, acc) {
  const x0 = q.inputs.map((x) => affine(x, state.u, state.uLo, state.driveSample, acc)), v0 = (isStore ? ws.amount : ws.rate)[q.index], s0 = Float64Array.from(x0, (_, k) => ws.slopes[q.offset + k]), slope = new Float64Array(x0.length), none = { a: [], da: [], b: [], db: [] };
  return { stores: isStore ? [q] : [], channels: isStore ? [] : [q], reads: q.inputs.map((x) => x.form), at(y) {
    const v = [q.law.value(q.params, Float64Array.from(x0, (x, k) => x + y[k]), slope) - v0 - s0.reduce((t, s, k) => t + s * y[k], 0)], dv = [slope.map((s, k) => s - s0[k])];
    return isStore ? { ...none, a: v, da: dv } : { ...none, b: v, db: dv };
  } };
}

export function swapCells(accepted, p, cells, { start, push, counted }) {
  const L = accepted.model.layout, acc = new Float64Array(2), outer = new Set(cells.map((q) => q.outer)), parts = cells.map((q) => cellPart(q, accepted, acc));
  const touches = (q) => q.inputs.some(({ form }) => form.slots.some((k) => outer.has(L.node[k])));
  for (const list of [L.channels, L.stores]) for (const q of list) if (/^(face|contact):/.test(q.record) && q.law && q.law !== linear && q.law !== constant && !(q.slot >= 0) && touches(q)) parts.push(lawPart(q, list === L.stores, accepted, acc));
  // The ways the parts push on the device, each once: into[j], part's j-th value's shares of them.
  const ways = new Map(), way = (key, what) => { if (!ways.has(key)) ways.set(key, { k: ways.size, what }); return ways.get(key).k; };
  for (const part of parts) part.into = [
    ...part.stores.map((st) => {
      const laws = counted(st), out = [];
      if (st.gauss >= 0 && st.charge) out.push([way(`row ${st.gauss}`, { row: st.gauss }), st.charge]);
      if (laws.some((v) => v !== 0)) out.push([way(`laws ${laws.join()}`, { store: st }), 1]);
      return out;
    }),
    ...part.channels.map((channel) => [[way(`channel ${channel.index}`, { channel }), 1]]),
  ];
  const e0 = start(), H = [...ways.values()].map(({ what }) => push(what)), K = H.length;
  if (!e0 || H.some((e) => !e)) return false;
  for (const part of parts) { part.y0 = part.reads.map((f) => evaluateForm(f, e0, null, acc)); part.Y = part.reads.map((f) => Float64Array.from(H, (e) => evaluateForm(f, e, null, acc))); }
  const dot = (a, b) => { let t = 0; for (let k = 0; k < K; k++) t += a[k] * b[k]; return t; };
  // Newton on q, how hard each way is pushed: what the parts push at e = e0 + Hq
  const q = new Float64Array(K);
  for (let it = 0; it < 60; it++) {
    const F = Float64Array.from(q), J = Array.from(q, (_, i) => Float64Array.from(q, (__, j) => Number(i === j)));
    for (const part of parts) {
      const now = part.at(part.y0.map((v, r) => v + dot(part.Y[r], q)));
      if (!now) return false;
      part.now = now;
      const slopes = [...now.da, ...now.db];
      [...now.a, ...now.b].forEach((v, j) => { for (const [k, w] of part.into[j]) { F[k] -= w * v; part.Y.forEach((Y, r) => { const g = w * slopes[j][r]; if (g !== 0) for (let i = 0; i < K; i++) J[k][i] -= g * Y[i]; }); } });
    }
    const dq = solveDense(J, F);
    let most = 0;
    for (const { Y } of parts) for (const row of Y) most = Math.max(most, Math.abs(dot(row, dq)));
    if (!(most < Infinity)) return false;
    if (most < 1e-9) {
      for (const { stores, channels, now } of parts) { stores.forEach((st, j) => { p.a[st.index] += now.a[j]; }); channels.forEach((c, j) => { p.b[c.index] += now.b[j]; }); }
      return true;
    }
    const step = Math.min(1, 1 / most);
    for (let k = 0; k < K; k++) q[k] -= step * dq[k];
  }
  return false;
}
