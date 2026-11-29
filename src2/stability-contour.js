// Argument count of the law-deflated, island-bordered nominal pencil. Each
// segment is enclosed by sparse Gaussian elimination on a parameter disk.
// Pivot arguments are followed individually with a fixed permutation across
// the segment, so the determinant can turn through several revolutions.
import { contourFactor } from './kernels/contour-factor.js';
import { compileOperator } from './operator.js';
import { form } from './forms.js';

// For native ideal stores, use chemical and electrical perturbations as
// independent coordinates: δη = δζ + z δφ. Applying the shear to forms
// before expansion cancels the storage-to-potential coefficient exactly.
function contourPlan(model, p) {
  const L = model.layout, phi = new Map(), island = new Map();
  if (model.native && model.spec.species.some(sp => sp.z) && model.spec.species.every(sp => Number.isSafeInteger(sp.z))) {
    for (let i = 0; i < L.n; i++) if (L.kind[i] === 'phi') phi.set(L.node[i], i);
  }
  p.islands.forEach(({ rows }, k) => { for (const r of rows) island.set(r, L.n + k); });
  if (!phi.size && !island.size) return p.plan;
  let exact = true;
  const rewrite = f => {
    const weights = new Map();
    const add = (i, w) => {
      const sum = (weights.get(i) ?? 0) + w;
      if (!Number.isSafeInteger(w) || !Number.isSafeInteger(sum)) exact = false;
      weights.set(i, sum);
    };
    f.slots.forEach((i, k) => {
      const w = f.weights[k];
      add(i, w);
      const ph = phi.get(L.node[i]);
      if (L.kind[i] === 'level' && ph !== undefined) add(ph, w * model.spec.species[L.species[i]].z);
      const dc = island.get(i);
      if (dc !== undefined) add(dc, w);
    });
    const terms = [...weights].filter(([, w]) => w !== 0);
    return form(terms.map(([i]) => i), terms.map(([, w]) => w));
  };
  const terms = stencils => stencils.map(stencil => ({ ...stencil, form: rewrite(stencil.form) }));
  const laws = p.laws.map(({ row, local, terms }) => ({
    row, local, forms: terms.flatMap(({ store }) => store.inputs.map(x => rewrite(x.form))),
  }));
  // Also use the existing border variable as the island's common level.
  // Uniform shifts then cancel at the form level in internal affinities.
  const J = terms(p.J), M = terms(p.M), fixed = terms(p.pins);
  return exact ? compileOperator({ sizes: L.sizes, border: p.islands.length, J, M, fixed, laws }) : p.plan;
}

function contourEntries(model, p) {
  const entries = contourPlan(model, p).bind({ ...p.values, b: [0, 1] }).entryEnclosures();
  const L = model.layout, order = new Int32Array(entries.length);
  // Eliminate independent groups at each level of the chain. Leave a
  // face multiplier and its adjacent nodes together so its matching
  // storage and electrostatic rows are available when it is eliminated.
  const groups = [];
  let base = 0, next = 0, joinsNext = false;
  for (let k = 0; k < L.sizes.length; k++) {
    const face = L.blockOrder[k]?.startsWith('f');
    const end = base + L.sizes[k];
    if (!groups.length || !(face || joinsNext)) groups.push([base, end]);
    else groups.at(-1)[1] = end;
    joinsNext = face;
    base = end;
  }
  for (let stride = 1; stride <= groups.length; stride *= 2) {
    for (let k = stride - 1; k < groups.length; k += 2 * stride) {
      const [start, end] = groups[k];
      for (let i = start; i < end; i++) if (L.kind[i] === 'level') order[i] = next++;
      for (let i = start; i < end; i++) if (L.kind[i] !== 'level') order[i] = next++;
    }
  }
  for (let i = base; i < entries.length; i++) order[i] = i;
  const fluxSlots = new Set(L.channels.filter(c => c.carries === 'species' && c.join === 'equilibrium').map(c => order[c.slot]));
  for (const row of entries) for (const term of row) term[0] = order[term[0]];
  const preferred = new Int32Array(order.length);
  order.forEach((r, i) => { preferred[r] = i; });
  return { entries, fluxSlots, preferred };
}

function exterior(entries, fluxSlots) {
  const dynamic = entries.map(row => row.some(([, , m, , em]) => m !== 0 || em !== 0));
  let degree = dynamic.reduce((n, b) => n + Number(b), 0);
  degree -= fluxSlots.size;
  const reversed = entries.map((row, r) => row.map(term => {
    const [c, j, m, ej, em] = term;
    if (fluxSlots.has(c)) {
      // The species rate column enters only storage balances. Scale it
      // by s to cancel the 1/s applied to those rows at infinity.
      if (!dynamic[r] || m !== 0 || em !== 0) return null;
      return term;
    }
    return dynamic[r] ? [c, m, j, em, ej] : term;
  }));
  if (degree < 0 || reversed.some(row => row.includes(null))) return null;
  return { degree, reversed };
}

export function phaseStep(entries, begin, end, disk, preferred, beginRadius = 0) {
  const enclosure = contourFactor(entries, disk.mid, disk.rad, null, preferred);
  if (!enclosure) return null;
  const a = contourFactor(entries, begin, beginRadius, enclosure.order);
  const b = contourFactor(entries, end, 0, enclosure.order);
  if (!a || !b) return null;
  let angle = 0, uncertainty = 0, size = 0;
  const unwrap = theta => theta - 2 * Math.PI * Math.round(theta / (2 * Math.PI));
  for (let k = 0; k < a.pivots.length; k++) {
    const p = a.pivots[k], q = b.pivots[k], { high } = enclosure.pivots[k];
    const center = Math.atan2(high[1], high[0]);
    const diff = unwrap(Math.atan2(q.high[1], q.high[0]) - center) -
      unwrap(Math.atan2(p.high[1], p.high[0]) - center);
    // The segment disk has a pivot angular radius < π/2, and so does
    // each point enclosure. The approximations use the segment's branch.
    angle += diff;
    uncertainty += Math.asin((p.width + p.error) / p.size) + Math.asin(q.error / q.size);
    size += Math.abs(diff);
  }
  uncertainty += 64 * Number.EPSILON * (a.pivots.length + 1) * (1 + size);
  return { angle, uncertainty };
}

export function contourCount(model, p, { contourBudget }) {
  const fail = (reason, stats = {}) => ({ unstable: null, reason, ...stats });
  const { entries, fluxSlots, preferred } = contourEntries(model, p);
  const outside = exterior(entries, fluxSlots);
  if (!outside) return fail('the infinity scaling does not cover these multiplier constraints');
  const { degree, reversed } = outside;
  if (!contourFactor(reversed, 0, 0, null, preferred)) return fail('the leading matrix at infinity could not be certified', { degree });
  let radius = Math.max(1, p.fastest), tail = null;
  for (let k = 0; k < 32 && Number.isFinite(radius); k++, radius *= 2) {
    const t = 1 / radius, rounding = 4 * Number.EPSILON * t + Number.MIN_VALUE;
    tail = phaseStep(reversed, -t, 0, { mid: 0, rad: t + 2 * rounding }, preferred, rounding);
    if (tail) break;
  }
  if (!tail) return fail('the exterior of the contour could not be certified', { degree });
  const stats = { degree, radius, segments: 0, attempts: 0, frequency: 0 };
  if (!contourFactor(entries, 0, 0, null, preferred)) return fail('the pencil could not be separated from zero at DC', stats);
  let step = Math.min(radius, Number.isFinite(p.slowest) ? p.slowest : radius);
  let angle = tail.angle, uncertainty = tail.uncertainty;
  while (stats.frequency < radius && stats.attempts < contourBudget) {
    stats.attempts++;
    const from = stats.frequency, to = Math.min(radius, from + step);
    if (!(to > from)) return fail('the contour could not be separated from the imaginary axis', stats);
    const edge = phaseStep(entries, from, to, { mid: from + (to - from) / 2, rad: (to - from) / 2 + 8 * Number.EPSILON * to }, preferred);
    if (!edge) { step /= 2; continue; }
    stats.frequency = to;
    stats.segments++;
    angle += edge.angle;
    uncertainty += edge.uncertainty;
    step *= 1.6;
  }
  if (stats.frequency < radius) return fail('the contour budget ended before every frequency was certified', stats);
  const turns = degree / 2 - angle / Math.PI, count = Math.round(turns);
  if (count < 0 || count > degree || !(Math.abs(turns - count) + uncertainty / Math.PI < 0.25)) {
    return fail('the accumulated phase could not certify an integer count', { ...stats, turns, uncertainty });
  }
  return { unstable: count || 0, ...stats, uncertainty };
}
