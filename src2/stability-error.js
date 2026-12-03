// First-order uncertainty at a verified root of the assembled stability pencil: an estimate, in three
// parts. iteration is the refiner's own; entries, the rounding of the pencil's entries, from the
// componentwise magnitudes of its terms; state, how far λ moves because the state isn't exactly the
// root.
//
// The state term bounds, to first order and componentwise, how far λ can move while every potential
// moves by at most a radius: each constitutive slope sampled in its local affine inputs, |slope
// sensitivity| × |x| × |w| summed over the pencil's terms. The radius is the state's distance from
// its root, measured here rather than taken from its promise (steady.js's errorBound, 2·stepTol):
// the larger of BOUND times the largest potential in Newton's next correction, solved on the
// pencil's own rows at zero shift, and NOISE_SIGMAS times the largest potential in Newton's
// correction for a sample of the residual's evaluation noise (noiseSamples, below). One correction
// alone isn't enough: Newton stops where the rounded residual happens to be small, and a second
// correction from a re-converged state was up to 89 times the first. The noise sees what a record
// law rounds inside its own value, which no row's terms do: a cubic 1e-15 from its fold, whose λ
// (1.4e-11 s⁻¹, its sign that rounding's) the state term then exceeds. For record extensions, the
// residual's share along the mode, |wᵀF|/(rate·overlap) times its largest potential, is a floor on
// the radius too (a share drawn per mode for the noise as well added nothing at the fold, and read
// a near-degenerate pair's cancelling eigencomponents as 3e-8 RT). errorBound is the radius only
// where nothing can be measured (a singular DC pencil, conserved amounts' targets that don't match
// the laws), and a state that promises none keeps an unbounded state term: a correction measures
// distance only after the fast finish errorBound certifies.
//
// Measured over test2's and stress2's stability calls (the stability-bar helper's report, 3 Dec
// 2026): the states sat a median 2e7 times closer to their roots than errorBound promised; the
// componentwise propagation is a median 18 times the worst single direction (λ's gradient, signs
// chosen against it) and is kept, a bound over the ball; and |λ(re-converged state) − λ| stayed
// inside the bar everywhere it could be read.
//
// What this is not: the radius is an a posteriori estimate, the propagation first order. At a
// multiple or defective root, or where the pencil is far from normal, λ moves as a power of the
// perturbation below one, which no first-order bar sees (overlap, yᵀMx, small there, widens it, and
// the refiner refuses a condition past 1/√ε). The record interface gives no higher derivatives and
// no certified root enclosure.
import { affine, evaluate, workspace } from './assemble.js';
import { addTerm } from './kernels/sum.js';
import { BOUND, lawAmount } from './steady.js';

const EPS = Number.EPSILON;
// noiseSamples' line: its points, its step in thermal units; and the multiple of the noise taken
const NOISE_POINTS = 8, NOISE_STEP = 1 / 1073741824, NOISE_SIGMAS = 3;
const SIXTH = [1, -6, 15, -20, 15, -6, 1];
// each state's measured radius, per pencil plan (its rows: laws and islands), so a retried search or a
// second call on the same state doesn't measure it again (states are values: u is never written; a
// state is the same one while its u, uLo and drive sample are)
const measuredRadii = new WeakMap();

export function stabilityError(model, state, p, ws, factorAtDC) {
  const L = model.layout;
  const { J, M, srcJ, srcM, multJ } = L.stencils;
  const slopeSize = ws.slopes.length;
  let sensitivity = null, residual = null;
  const gross = new Float64Array(slopeSize), perturbed = new Float64Array(L.arity);
  const localLaws = [...L.channels, ...L.stores];
  const accRe = new Float64Array(2), accIm = new Float64Array(2);
  // (every potential, in thermal units: a level, φ̂, and a terminal's V where it is an unknown)
  const active = (i) => L.kind[i] === 'level' || L.kind[i] === 'phi' || L.kind[i] === 'V';
  let measured;

  // The residual's evaluation noise at the state, as samples (after Moré and Wild's ECnoise, SIAM J.
  // Sci. Comput. 33, 2011): F and the laws' amounts along a line u + (k − NOISE_POINTS/2)·NOISE_STEP·v
  // through it (v a fixed ±1 on every potential, NOISE_STEP 2⁻³⁰ RT, on the low words so the points
  // are exactly on the line), whose sixth differences leave only the rounding (a smooth row's is
  // NOISE_STEP⁶ of its sixth derivative). Each sixth difference over √924 (Σ C(6,k)²) is one sample
  // with the noise of one evaluation and its structure: a channel's rounding enters its two rows with
  // opposite signs and cancels in any conserved sum, as the state's own residual does. Noise drawn
  // row by row instead (|e_r| ≤ ulps of the row's terms, independent signs) put 6.7e-2 RT on an
  // inversion layer's weakly held level, whose actual Newton correction was 1.2e-15. The samples see
  // what a law rounds inside its own value, which a row's terms (ws.scale, the net rates) don't.
  function noiseSamples() {
    const n = L.n, V = Float64Array.from(state.driveSample), at = workspace(model), lo = new Float64Array(n), two = new Float64Array(2);
    const hi = [], lo2 = [], amounts = [];
    let seed = 0x6d2b79f5;
    const v = Float64Array.from(L.kind, (_, k) => {
      if (!active(k)) return 0;
      seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5;
      return seed & 1 ? 1 : -1;
    });
    for (let q = 0; q <= NOISE_POINTS; q++) {
      for (let k = 0; k < n; k++) lo[k] = state.uLo[k] + (q - NOISE_POINTS / 2) * NOISE_STEP * v[k];
      evaluate(model, state.u, lo, V, at);
      // (each row's two words, unrounded: rounded, a row reads ε of the line's own J·δu at each point,
      // noise of no channel's and of no conserved structure, which an island's weak hold amplifies)
      hi.push(Float64Array.from(at.Fhi.subarray(0, n)));
      lo2.push(Float64Array.from(at.Flo.subarray(0, n)));
      amounts.push(p.laws.map((law) => {
        two[0] = two[1] = 0;
        for (const { store, weight } of law.terms) addTerm(two, weight, store.rate ? at.rate[store.index] : at.amount[store.index], 0);
        return [two[0], two[1]];
      }));
    }
    // the sixth differences: C(6,k)(−1)^(6−k) over seven neighbouring points, each summed in two words
    const out = [], scale = 1 / Math.sqrt(924);
    for (let q = 0; q + 6 <= NOISE_POINTS; q++) {
      const r = new Float64Array(n), a = new Float64Array(p.laws.length);
      for (let i = 0; i < n; i++) {
        two[0] = two[1] = 0;
        for (let k = 0; k <= 6; k++) addTerm(two, SIXTH[k], hi[q + k][i], lo2[q + k][i]);
        r[i] = (two[0] + two[1]) * scale;
      }
      for (let j = 0; j < a.length; j++) {
        two[0] = two[1] = 0;
        for (let k = 0; k <= 6; k++) addTerm(two, SIXTH[k], amounts[q + k][j][0], amounts[q + k][j][1]);
        a[j] = (two[0] + two[1]) * scale;
      }
      out.push({ rows: r, laws: a });
    }
    return out;
  }

  // The state's distance from its root, in thermal units (the module head): measured once per call.
  function distance() {
    if (measured !== undefined) return measured;
    measured = state.errorBound ?? Infinity;
    if (!Number.isFinite(measured) || typeof factorAtDC !== 'function') return measured;
    const memo = measuredRadii.get(state.u), same = memo && memo.lo === state.uLo && memo.drive === state.driveSample;
    const known = same ? memo.get(p.plan) : undefined;
    if (known !== undefined) return (measured = known);
    if (p.laws.length && state.targets?.length !== p.laws.length) return measured;
    try {
      const op = factorAtDC(), n = L.n, two = new Float64Array(2);
      const physical = new Float64Array(n + p.islands.length), targets = new Float64Array(p.laws.length);
      const rhs = new Float64Array(p.plan.size), out = new Float64Array(p.plan.size);
      const pack = (rows, island, law) => {
        for (let r = 0; r < n; r++) physical[r] = rows(r);
        for (const [i, { rows: members, pin }] of p.islands.entries()) {
          physical[n + i] = island(members);
          physical[pin] = 0;
        }
        p.laws.forEach((x, j) => { targets[j] = law(x, j); });
        return p.plan.packRhs(physical, targets, rhs);
      };
      const solved = (...terms) => {
        if (!op.solve(pack(...terms), out, { rtol: 1e-13, xtol: 1e-12 }).ok) return NaN;
        let big = 0;
        for (let k = 0; k < n; k++) if (active(k)) big = Math.max(big, Math.abs(out[k]));
        return big;
      };
      // Newton's next correction (an island's row its members' summed balance, as Newton's island rows)
      const step = solved((r) => -ws.F[r], (members) => {
        two[0] = two[1] = 0;
        for (const k of members) addTerm(two, 1, ws.Fhi[k], ws.Flo[k]);
        return -(two[0] + two[1]);
      }, (law, j) => state.targets[j] - lawAmount(law, ws, two)[0]);
      // what the evaluation's noise alone would ask for: Newton's system on each noise sample
      const samples = noiseSamples(), sum = (x) => (members) => {
        let total = 0;
        for (const k of members) total += x[k];
        return total;
      };
      let floor = 0;
      for (const e of samples) floor = Math.max(floor, solved((r) => e.rows[r], sum(e.rows), (law, j) => e.laws[j]));
      const radius = Math.max(BOUND * step, NOISE_SIGMAS * floor);
      if (Number.isFinite(radius)) {
        measured = radius;
        const byPlan = same ? memo : Object.assign(new WeakMap(), { lo: state.uLo, drive: state.driveSample });
        if (!same) measuredRadii.set(state.u, byPlan);
        byPlan.set(p.plan, radius);
      }
    } catch { /* the promise stands */ }
    return measured;
  }

  function sample() {
    sensitivity = new Float64Array(slopeSize);
    for (const record of localLaws) {
      if (!record.law || !record.inputs.length) continue;
      const k = record.inputs.length, input = ws.xs[k], slope = ws.slope;
      for (let i = 0; i < k; i++) input[i] = affine(record.inputs[i], state.u, state.uLo, state.driveSample, ws.acc);
      for (let i = 0; i < k; i++) {
        const f = record.inputs[i].form;
        let size = 0;
        for (let j = 0; j < f.slots.length; j++) if (active(f.slots[j])) size += Math.abs(f.weights[j]);
        if (size === 0) continue;
        const x = input[i], h = Math.max(1e-5, Math.abs(x) * 1e-7);
        input[i] = x + h;
        record.law.value(record.params, input, slope);
        for (let j = 0; j < k; j++) perturbed[j] = slope[j];
        input[i] = x - h;
        record.law.value(record.params, input, slope);
        input[i] = x;
        for (let j = 0; j < k; j++) {
          const at = record.offset + j;
          const local = Math.max(Math.abs(perturbed[j] - ws.slopes[at]), Math.abs(slope[j] - ws.slopes[at]));
          sensitivity[at] += size * local / h;
          gross[at] = Math.max(gross[at], local / h);
        }
      }
    }
  }

  function absolute(f, x, skip) {
    let s = 0;
    for (let i = 0; i < f.slots.length; i++) {
      const k = f.slots[i];
      if (!skip?.has(k)) s += Math.abs(f.weights[i]) * Math.hypot(x.re[k], x.im[k]);
    }
    return s;
  }
  function magnitude(f, x, lo, skip) {
    accRe[0] = accRe[1] = accIm[0] = accIm[1] = 0;
    for (let i = 0; i < f.slots.length; i++) {
      const k = f.slots[i];
      if (skip?.has(k)) continue;
      addTerm(accRe, f.weights[i], x.re[k], lo.re[k]);
      addTerm(accIm, f.weights[i], x.im[k], lo.im[k]);
    }
    return Math.hypot(accRe[0] + accRe[1], accIm[0] + accIm[1]);
  }

  function stateRadius(r, rate) {
    const bound = distance();
    if (!Number.isFinite(bound)) return bound;
    if (model.native) return bound;
    if (!residual) {
      const physical = new Float64Array(L.n + p.islands.length);
      physical.set(ws.F);
      for (const [i, { rows, pin }] of p.islands.entries()) {
        const sum = new Float64Array(2);
        for (const k of rows) addTerm(sum, 1, ws.Fhi[k], ws.Flo[k]);
        physical[L.n + i] = sum[0] + sum[1];
        physical[pin] = 0;
      }
      residual = p.plan.packRhs(physical, new Float64Array(p.laws.length), new Float64Array(p.plan.size));
    }
    accRe[0] = accRe[1] = accIm[0] = accIm[1] = 0;
    let maxLevel = 0;
    for (let i = 0; i < residual.length; i++) {
      addTerm(accRe, residual[i], r.w.re[i], r.wl.re[i]);
      addTerm(accIm, residual[i], r.w.im[i], r.wl.im[i]);
      if (active(i)) maxLevel = Math.max(maxLevel, Math.hypot(r.x.re[i], r.x.im[i]));
    }
    const projected = Math.hypot(accRe[0] + accRe[1], accIm[0] + accIm[1]);
    if (projected === 0) return bound;
    return Math.max(bound, maxLevel * projected / (rate * r.overlap));
  }

  return (r) => {
    if (!sensitivity) {
      try {
        sample();
      } catch {
        sensitivity.fill(Infinity);
      }
    }
    const rate = Math.hypot(r.re, r.im);
    let entries = 0, stateSlope = 0;
    function term(f, sc, src, c, scale, row) {
      if (src < 0) return;
      const u = absolute(f, r.x), y = sc ? absolute(sc, r.w, p.lawRows) : Math.hypot(r.w.re[row], r.w.im[row]);
      entries += (Math.abs(c) + scale * gross[src]) * u * y;
      const x = magnitude(f, r.x, r.xl), w = sc ? magnitude(sc, r.w, r.wl, p.lawRows) : y;
      if (scale > 0 && x > 0 && w > 0) stateSlope += scale * sensitivity[src] * x * w;
    }
    for (let i = 0; i < J.length; i++) term(J[i].form, p.J[i].scatter, srcJ[i], ws.coefJ[i], Math.abs(multJ[i]));
    for (let i = 0; i < M.length; i++) term(M[i].form, p.M[i].scatter, srcM[i], rate * ws.coefM[i], rate);
    let border = L.n + p.islands.length;
    for (const law of p.laws) {
      const row = law.local ? law.row : border++;
      for (const { store, weight } of law.terms) {
        for (let i = 0; i < store.inputs.length; i++) {
          const src = store.offset + i;
          term(store.inputs[i].form, null, src, weight * ws.slopes[src], Math.abs(weight), row);
        }
      }
    }
    const radius = stateRadius(r, rate);
    const entryError = EPS * entries / r.overlap;
    const stateError = stateSlope === 0 ? 0 : stateSlope * radius / r.overlap;
    return { iteration: r.error, entries: Number.isNaN(entryError) ? Infinity : entryError,
      state: Number.isNaN(stateError) ? Infinity : stateError };
  };
}
