// An outside reference for neutral cells: the discrete steady state written from the grid alone,
// solved by an elimination that never subtracts. A neutral species' every channel here is linear
// in activities a = e^η: a segment carries D·pref/h·(a_k − a_k+1) (pref = cRef·e^(−μ°/RT)), a
// first-order reaction S ⇌ P of equal μ° carries kf·vol·pref·(a_S − a_P), a held contact fixes a.
// So the steady state is a resistor network's: every free node at the conductance-weighted mean
// of its neighbours. Eliminating a node joins each pair of its neighbours by g_i·g_j/Σg (the
// star–mesh transform), its pivot the sum of its conductances: positive terms only, so every
// conductance and every level comes out to a few ulps relative however far apart the
// conductances are (Grassmann, Taksar and Heyman's observation for Markov chains), where a
// Newton solve's rows can't see a level a leak 1e-30 of a film's conductance holds. Nodes across
// an ideal face share one unknown. A set of nodes no held one reaches keeps its inventory
// Σ vol·pref·a = Σ vol·c0 at one uniform activity (it has no other steady state).
// networkLevels(model) → { [species]: Float64Array of η (RT) per node, NaN where absent }.
// (The review's truth.py does the same in exact rationals; the two agree to 4e-16 RT on its cells.)
export function networkLevels(model) {
  const s = model.spec, g = s.grid, n = g.nNodes, p = s.species.length, RT = 8.31446261815324 * s.T;
  if (s.species.some((sp) => sp.z !== 0)) throw new RangeError('networkLevels: neutral species only');
  const matOf = Array.from({ length: n }, (_, k) => s.regions[g.nodeRegion[k]].material);
  const pref = (m, i) => (s.materials[m].cRef[i] ? s.materials[m].cRef[i] * Math.exp(-s.materials[m].mu0[i] / RT) : 0);
  const key = new Map();
  let count = 0;
  for (let k = 0; k < n; k++) for (let i = 0; i < p; i++) {
    if (!s.materials[matOf[k]].present[i]) continue;
    if (k && g.segRegion[k - 1] < 0 && key.has(`${k - 1}:${i}`)) key.set(`${k}:${i}`, key.get(`${k - 1}:${i}`));
    else key.set(`${k}:${i}`, count++);
  }
  const adj = Array.from({ length: count }, () => new Map());
  const link = (a, b, w) => {
    if (a === b || !(w > 0)) return;
    adj[a].set(b, (adj[a].get(b) ?? 0) + w);
    adj[b].set(a, (adj[b].get(a) ?? 0) + w);
  };
  for (let k = 0; k < n - 1; k++) {
    const r = g.segRegion[k];
    if (r < 0) continue;
    const m = s.regions[r].material;
    for (let i = 0; i < p; i++) {
      const a = key.get(`${k}:${i}`), b = key.get(`${k + 1}:${i}`);
      if (a !== undefined && b !== undefined) link(a, b, s.materials[m].D[i] * pref(m, i) / g.segLength[k]);
    }
  }
  for (const rx of s.reactions) {
    const [src] = rx.nu.filter((q) => q.nu < 0).map((q) => q.i), [snk] = rx.nu.filter((q) => q.nu > 0).map((q) => q.i);
    if (rx.nu.length !== 2) throw new RangeError('networkLevels: first-order reactions S ⇌ P only');
    for (let k = 0; k < n; k++) {
      const kf = rx.kf[matOf[k]], a = key.get(`${k}:${src}`), b = key.get(`${k}:${snk}`);
      if (!kf || a === undefined || b === undefined) continue;
      if (s.materials[matOf[k]].mu0[src] !== s.materials[matOf[k]].mu0[snk]) throw new RangeError('networkLevels: a reaction between equal μ° only');
      link(a, b, kf * g.vol[k] * pref(matOf[k], src));
    }
  }
  const x = new Float64Array(count).fill(NaN), held = new Uint8Array(count);
  for (const [k, name] of [[0, 'left'], [n - 1, 'right']]) {
    s.contacts[name].links.forEach((c, i) => {
      if (c.type !== 'equilibrium') return;
      const q = key.get(`${k}:${i}`);
      x[q] = Math.exp(c.mu / RT);
      held[q] = 1;
    });
  }
  // components no held node reaches: one activity, set by the inventory
  const seen = new Uint8Array(count);
  for (let j = 0; j < count; j++) {
    if (seen[j]) continue;
    const comp = [j];
    seen[j] = 1;
    for (let t = 0; t < comp.length; t++) for (const q of adj[comp[t]].keys()) if (!seen[q]) { seen[q] = 1; comp.push(q); }
    if (comp.some((q) => held[q])) continue;
    const set = new Set(comp);
    let amount = 0, capacity = 0;
    for (const [kk, q] of key) {
      if (!set.has(q)) continue;
      const [k, i] = kk.split(':').map(Number);
      amount += g.vol[k] * s.regions[g.nodeRegion[k]].c0[i];
      capacity += g.vol[k] * pref(matOf[k], i);
    }
    for (const q of comp) { x[q] = amount / capacity; held[q] = 1; }
  }
  // eliminate the free nodes in order (the grid's order keeps the fill to its band)
  const order = [];
  for (let q = 0; q < count; q++) {
    if (held[q]) continue;
    const nb = [...adj[q]], G = nb.reduce((t, [, w]) => t + w, 0);
    for (let a = 0; a < nb.length; a++) {
      const [i, wi] = nb[a];
      adj[i].delete(q);
      for (let b = a + 1; b < nb.length; b++) link(i, nb[b][0], wi * nb[b][1] / G);
    }
    order.push([q, nb, G]);
  }
  for (let t = order.length - 1; t >= 0; t--) {
    const [q, nb, G] = order[t];
    let sum = 0;
    for (const [j, w] of nb) sum += w * x[j];
    x[q] = sum / G;
  }
  const out = {};
  s.species.forEach((sp, i) => {
    out[sp.name] = Float64Array.from({ length: n }, (_, k) => (key.has(`${k}:${i}`) ? Math.log(x[key.get(`${k}:${i}`)]) : NaN));
  });
  return out;
}
