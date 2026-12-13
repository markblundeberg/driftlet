// Concentration depletion shared by steady Newton and the held-current refusal.
const AMOUNT_ID = /^amount@\d+:\d+$/;

// Evidence carried only on the internal steady result. A fold can deplete species in the later
// transient, so advance also checks what the steady ramp found before or at its stall.
export const rampDepletion = Symbol('ramp depletion');

// each species' least concentration over its boxes over its most (NaN where it has none), and the box
// of the least (exhaustedReactant's stores: a species' amount in a box, not an isotherm's)
export function leastOfMost(model, ws) {
  const S = model.spec.species.length, least = new Float64Array(S).fill(Infinity), most = new Float64Array(S), box = new Int32Array(S).fill(-1);
  for (const st of model.layout.stores) {
    if (st.of !== 'species' || st.isotherm || !(st.measure > 0) || !AMOUNT_ID.test(st.id)) continue;
    const c = ws.amount[st.index] / st.measure;
    if (c < least[st.species]) { least[st.species] = c; box[st.species] = st.box; }
    if (c > most[st.species]) most[st.species] = c;
  }
  return { ratio: Float64Array.from(least, (c, i) => (most[i] > 0 ? c / most[i] : NaN)), box };
}
// Starting at zero is no evidence of depletion. Compare like quantities at the two states.
export const fellTowardZero = (from, to) => from > 0 && to <= 1e-3 * from;

// The share of the current beside a box that these species carry: the larger of the two segments' there, from their
// fluxes at an evaluation, 0 where none is read (a conductor, a neutral flow). A trace can go at a place whose current
// other species carry, and says nothing of how much more can pass.
export function carriedShare(model, ws, box, species) {
  const z = model.spec.species.map((s) => s.z), among = new Set(species), sums = new Map();
  for (const ch of model.layout.channels) {
    const m = /^(?:sg|ms|hop)@(\d+):(\d+)$/.exec(ch.id);
    if (!m || (+m[1] !== box && +m[1] !== box - 1)) continue;
    const s = sums.get(m[1]) ?? [0, 0], I = z[+m[2]] * ws.rate[ch.index];
    s[1] += I;
    if (among.has(+m[2])) s[0] += I;
    sums.set(m[1], s);
  }
  let most = 0;
  for (const [mine, all] of sums.values()) if (all && mine / all > most) most = mine / all;
  return most;
}

// The largest relative drop, optionally corroborated at the same species and box by a steady ramp.
export function ranDown(start, end, sites) {
  let out = null;
  end.ratio.forEach((to, species) => {
    const from = start.ratio[species], box = end.box[species];
    if (!fellTowardZero(from, to) || (out && to / from >= out.to / out.from)) return;
    if (sites && !sites.some((site) => site.species === species && site.box === box)) return;
    out = { species, box, from, to };
  });
  return out;
}
// the same drop with every species that fell so beside that box (a node away at most, in its region), the one that fell
// furthest first: a strictly neutral salt's ions run out together. band: a semiconductor's carrier, which a depletion
// region empties at any current, so its going says nothing of a limit
export function alike(model, start, end, drop) {
  const { regions, materials, grid } = model.spec, r = grid.nodeRegion[drop.box], species = [];
  end.ratio.forEach((to, i) => { if (end.box[i] >= 0 && Math.abs(end.box[i] - drop.box) <= 1 && grid.nodeRegion[end.box[i]] === r && fellTowardZero(start.ratio[i], to)) species.push(i); });
  species.sort((a, b) => end.ratio[a] / start.ratio[a] - end.ratio[b] / start.ratio[b]);
  return { ...drop, species, band: !!materials[regions[r].material].band?.[drop.species] };
}
// Where a state ran out of what carries the current there (carriedShare at least half): of every species that fell so, the
// furthest fallen that does, with its neighbours; { …, carries: true }. Else the furthest fallen, carries: false; null where none fell.
export function emptied(model, start, end, ws) {
  const drops = [];
  end.ratio.forEach((to, species) => { const from = start.ratio[species]; if (fellTowardZero(from, to)) drops.push({ species, box: end.box[species], from, to }); });
  drops.sort((a, b) => a.to / a.from - b.to / b.from);
  const places = drops.map((d) => alike(model, start, end, d)), at = places.find((p) => !p.band && carriedShare(model, ws, p.box, p.species) >= 0.5);
  return at ? { ...at, carries: true } : places.length ? { ...places[0], carries: false } : null;
}
