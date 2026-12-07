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
