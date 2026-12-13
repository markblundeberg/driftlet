// Argument count of the law-deflated, island-bordered nominal pencil. Each
// segment is enclosed by sparse Gaussian elimination on a parameter disk.
// Pivot arguments are followed individually with a fixed permutation across
// the segment, so the determinant can turn through several revolutions.
import { contourPivots, prepareContourFactor, PIVOT_ERROR, PIVOT_SIZE, PIVOT_STRIDE, PIVOT_WIDTH } from './kernels/contour-factor.js';
import { compileOperator } from './operator.js';
import { form } from './forms.js';

const EPS = Number.EPSILON;
const wrap = (theta, period) => theta - period * Math.round(theta / period);

// Keep a verdict established by another certificate when this one abstains.
// A contradictory count invalidates the combined result (exactly: another count's, where there is one).
export function assessContour(prior, contour, { growing, exactly, completeDecay, passive, balanceConflict, axisUncertain }) {
  const count = contour.unstable;
  if (count === null) return prior;
  if (growing > count || exactly !== undefined && exactly !== count || (completeDecay || passive) && count !== 0) {
    contour.nominalUnstable = count;
    contour.unstable = null;
    contour.reason = 'the count of growing modes disagrees with a verified mode, a stability certificate or another count';
    return null;
  }
  if (axisUncertain || balanceConflict) {
    contour.nominalUnstable = count;
    contour.unstable = null;
    contour.reason = axisUncertain ? 'a verified mode is within its reported error of the imaginary axis'
      : 'a verified mode conflicts with the numerical detailed-balance certificate';
    return prior;
  }
  return count > 0 ? 'unstable' : 'stable';
}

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
      // (a level's gauge weight is its z: a port's surface species, past the device's, has 0)
      if (L.kind[i] === 'level' && ph !== undefined) add(ph, w * L.gauge[i]);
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
  return exact ? compileOperator({ sizes: L.sizes, border: L.border + p.islands.length, J, M, fixed, laws }) : p.plan;
}

// In a strictly neutral region (ε = 0) φ̂ holds no field: it is what keeps Σ z_i·n_i fixed, so the rows' leading
// matrix is singular there (the charge the balances store is a row of its own) and nothing could be said at infinity.
// One balance a node is written as the charge's instead, Σ z_i·(balance i) + s·(the node's charge row, minus the
// charge): the storage the two share cancels term by term, and what is left is the current's own continuity. Across a
// face with a gap (a membrane, an electrode's layer) the two sides' charges are each other's, and one of them is
// written as their sum. Row operations, their determinant a constant, so the zeros stay where they are. A node a law
// or an island has a row of is left alone.
function chargeRows(model, p, entries) {
  const L = model.layout, { grid, regions, materials, faces } = model.spec, taken = new Set(p.lawRows), at = new Map(), charge = new Map();
  for (const { rows } of p.islands) for (const r of rows) taken.add(r);
  // (a storage that cancels to rounding in every term, a contact's neutral box's, is none)
  const none = (list) => list.every(([, , m, , em]) => Math.abs(m) <= em);
  entries.forEach((list, r) => { if (none(list)) entries[r] = list.map(([c, j, , ej]) => [c, j, 0, ej, 0]); });
  for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'balance' && L.gauge[r] !== 0 && L.node[r] >= 0) { if (!at.has(L.node[r])) at.set(L.node[r], []); at.get(L.node[r]).push(r); }
  // Σ w·row over parts [r, w], an algebraic row (no storage) multiplied by s: its entries where no storage is left, or null
  const algebraic = (r) => entries[r].every(([, , m, , em]) => m === 0 && em === 0);
  const combine = (parts) => {
    const sum = new Map();
    for (const [r, w] of parts) {
      const lift = algebraic(r), a = Math.abs(w);
      for (const [c, j, m, ej, em] of entries[r]) {
        const t = sum.get(c) ?? [0, 0, 0, 0, 0];
        if (lift) { t[1] += w * j; t[3] += a * ej; t[4] += a * Math.abs(j); } else { t[0] += w * j; t[1] += w * m; t[2] += a * (ej + 4 * EPS * Math.abs(j)); t[3] += a * em; t[4] += a * Math.abs(m); }
        sum.set(c, t);
      }
    }
    return [...sum].map(([c, [j, m, ej, em, size]]) => (Math.abs(m) <= 16 * EPS * size + em ? [c, j, 0, ej + 4 * EPS * Math.abs(j), 0] : [c, j, m, ej + 4 * EPS * Math.abs(j), em + 8 * EPS * size])).filter(([, ...t]) => t.some((v) => v !== 0));
  };
  for (let q = 0; q < L.n; q++) {
    const g = L.node[q], rows = at.get(g);
    if (L.keys[q] !== `phi@${g}` || !rows || rows.some((r) => taken.has(r)) || materials[regions[grid.nodeRegion[g]].material].epsr > 0 || !algebraic(q)) continue;
    const own = (r) => Math.abs(entries[r].find(([c]) => c === r)?.[2] ?? 0), into = rows.reduce((a, b) => (own(b) > own(a) ? b : a));
    // (a face whose sides share their levels has one set of balances for two nodes' amounts: both their charge rows)
    const shared = [g - 1, g + 1].filter((k) => grid.nodeRegion[k] !== undefined && grid.nodeRegion[k] !== grid.nodeRegion[g] && !at.has(k)).map((k) => L.slotOf.get(`phi@${k}`)).filter((k) => k >= 0 && algebraic(k));
    entries[into] = combine([...rows.map((r) => [r, L.gauge[r]]), [q, 1], ...shared.map((k) => [k, 1])]);
    charge.set(g, into);
  }
  faces.forEach((_, f) => {
    const sides = [grid.regionEnd[f], grid.regionStart[f + 1]].map((g) => charge.get(g) ?? (materials[regions[grid.nodeRegion[g]].material].conductor && at.get(g)?.length === 1 && !taken.has(at.get(g)[0]) ? at.get(g)[0] : -1));
    if (sides.some((r) => r < 0 || algebraic(r))) return;
    const own = []; // (the face's own rows that hold a charge: its planes')
    for (const { slot } of L.faces.find((fc) => fc.index === f)?.unknowns ?? []) if (slot >= 0 && algebraic(slot) && !own.includes(slot)) own.push(slot);
    for (let mask = 0; mask < 1 << Math.min(own.length, 6); mask++) for (const w of [1, -1]) {
      const sum = combine([[sides[0], 1], [sides[1], 1], ...own.filter((_, k) => mask & (1 << k)).map((r) => [r, w])]);
      if (sum.every(([, , m]) => m === 0)) { entries[sides[1]] = sum; return; }
    }
  });
  return entries;
}

function contourEntries(model, p) {
  const entries = chargeRows(model, p, contourPlan(model, p).bind({ ...p.values, b: [0, 1] }).entryEnclosures());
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
  const sweep = phaseSweep(entries, preferred);
  return sweep.step(begin, end, disk, beginRadius);
}

function phaseSweep(entries, preferred) {
  const factor = prepareContourFactor(entries), n = entries.length;
  const diskPivots = contourPivots(n);
  let left = contourPivots(n), right = contourPivots(n), cachedEnd;
  function step(begin, end, disk, beginRadius = 0) {
    const enclosure = factor(disk.mid, disk.rad, null, preferred, diskPivots);
    if (!enclosure) return null;
    // An endpoint factor can be reused when the new enclosure certifies the
    // same order. Positive row scaling does not change the pivot phase.
    if (beginRadius === 0 && cachedEnd === begin && enclosure.order.every((v, i) => v === right.order[i])) {
      [left, right] = [right, left];
    } else if (!factor(begin, beginRadius, enclosure.order, null, left)) return null;
    cachedEnd = undefined;
    if (!factor(end, 0, enclosure.order, null, right)) return null;
    const edge = pivotPhase(enclosure.balls, left.balls, right.balls, n);
    if (edge) cachedEnd = end;
    return edge;
  }
  return { step, regular: () => factor(0, 0, null, preferred, diskPivots) !== null };
}

function pivotPhase(enclosure, a, b, n) {
  let angle = 0, size = 0, beginPhase = 0, endPhase = 0, beginError = 0, endError = 0, utilization = 0;
  for (let k = 0; k < n * PIVOT_STRIDE; k += PIVOT_STRIDE) {
    utilization = Math.max(utilization, (enclosure[k + PIVOT_WIDTH] + enclosure[k + PIVOT_ERROR]) / enclosure[k + PIVOT_SIZE]);
    const center = Math.atan2(enclosure[k + 1], enclosure[k]);
    const start = Math.atan2(a[k + 1], a[k]), stop = Math.atan2(b[k + 1], b[k]);
    const diff = wrap(stop - center, 2 * Math.PI) - wrap(start - center, 2 * Math.PI);
    // The segment disk has a pivot angular radius < π/2, and so does
    // each point enclosure. The approximations use the segment's branch.
    angle += diff;
    beginPhase += start;
    endPhase += stop;
    beginError += Math.asin((a[k + PIVOT_WIDTH] + a[k + PIVOT_ERROR]) / a[k + PIVOT_SIZE]);
    endError += Math.asin(b[k + PIVOT_ERROR] / b[k + PIVOT_SIZE]);
    size += Math.abs(diff) + Math.abs(start) + Math.abs(stop);
  }
  const roundoff = 64 * EPS * (n + 1) * (1 + size);
  if (!(Math.max(beginError, endError) + roundoff < Math.PI / 8)) return null;
  return { angle, utilization, uncertainty: beginError + endError + roundoff, roundoff,
    beginPhase: wrap(beginPhase, Math.PI), endPhase: wrap(endPhase, Math.PI) };
}

export function appendPhase(phase, edge) {
  // Row swaps change the endpoint phase by a multiple of π. Both angle
  // estimates have error < π/8. Their short gap corrects the difference
  // of their errors so that interior endpoint errors telescope.
  const join = wrap(edge.beginPhase - phase.endpoint, Math.PI);
  phase.angle += edge.angle + join;
  phase.absoluteAngle += Math.abs(edge.angle) + Math.abs(join);
  phase.endpoint = edge.endPhase;
  phase.uncertainty += 4 * edge.roundoff;
}

export function contourCount(model, p, { contourBudget }) {
  const fail = (reason, stats = {}) => ({ unstable: null, reason, ...stats });
  const { entries, fluxSlots, preferred } = contourEntries(model, p);
  const outside = exterior(entries, fluxSlots);
  if (!outside) return fail('the infinity scaling does not cover these multiplier constraints');
  const { degree, reversed } = outside;
  const outer = phaseSweep(reversed, preferred);
  if (!outer.regular()) return fail('the leading matrix at infinity could not be certified', { degree });
  if (degree === 0) return { unstable: 0, degree };
  let radius = Math.max(1, p.fastest), tail = null;
  for (let k = 0; k < 32 && Number.isFinite(radius); k++, radius *= 2) {
    const t = 1 / radius, rounding = 4 * Number.EPSILON * t + Number.MIN_VALUE;
    tail = outer.step(-t, 0, { mid: 0, rad: t + 2 * rounding }, rounding);
    if (tail) break;
  }
  if (!tail) return fail('the exterior of the contour could not be certified', { degree });
  const stats = { degree, radius, segments: 0, attempts: 0, frequency: 0 };
  const inner = phaseSweep(entries, preferred);
  if (!inner.regular()) return fail('the pencil could not be separated from zero at DC', stats);
  let step = Math.min(radius, Number.isFinite(p.slowest) ? p.slowest : radius);
  const phase = { angle: 0, uncertainty: 0, absoluteAngle: 0, endpoint: 0 };
  while (stats.frequency < radius && stats.attempts < contourBudget) {
    stats.attempts++;
    const from = stats.frequency, to = Math.min(radius, from + step);
    if (!(to > from)) return fail(`the determinant could not be separated from zero on the imaginary axis near ${from.toExponential(6)} s⁻¹`, stats);
    const edge = inner.step(from, to, { mid: from + (to - from) / 2, rad: (to - from) / 2 + 8 * Number.EPSILON * to });
    if (!edge) { step /= 2; continue; }
    stats.frequency = to;
    stats.segments++;
    appendPhase(phase, edge);
    // Use the tightest pivot disk to propose the next radius. The cube
    // root damps the growth estimate for the quadratic model's remainder.
    // Each proposal still has to pass the same independent enclosure.
    step *= Math.min(1.6, Math.max(1.06, Math.cbrt(0.8 / edge.utilization)));
  }
  if (stats.frequency < radius) return fail(`the contour budget of ${contourBudget} attempts ended at ${stats.frequency.toExponential(6)} s⁻¹ before every frequency was certified`, stats);
  // DC and the reciprocal endpoint at zero are real, with phase zero
  // modulo π. At iR the factor (iR)^degree changes that phase by degree·π/2.
  let { angle, uncertainty } = phase;
  const tailJoin = wrap(tail.beginPhase + (degree % 2) * Math.PI / 2 - phase.endpoint, Math.PI);
  angle += tail.angle + tailJoin - tail.endPhase;
  uncertainty += 4 * tail.roundoff + 64 * EPS * (stats.segments + 1) * (4 + phase.absoluteAngle + Math.abs(tail.angle) + uncertainty);
  const turns = degree / 2 - angle / Math.PI, count = Math.round(turns);
  if (count < 0 || count > degree || !(Math.abs(turns - count) + uncertainty / Math.PI < 0.25)) {
    return fail('the accumulated phase could not certify an integer count', { ...stats, turns, uncertainty });
  }
  return { unstable: count || 0, ...stats, uncertainty };
}
