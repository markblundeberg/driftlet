// First-order uncertainty at a verified root of the assembled stability pencil.
// Report entry roundoff and state sensitivity separately from iteration error.
// The entry estimate uses the componentwise magnitudes of the pencil's terms.
// The state estimate samples each constitutive slope in its local affine inputs
// and uses the state's errorBound, what steady.js promises of its distance from the
// root in thermal units (a state that promises none gets an unbounded state term).
// For record extensions, the residual
// along the left mode also estimates the missing Newton correction in that direction.
// These are local estimates. The record interface has no higher-derivative bounds
// or certified root enclosure, especially at a multiple root.
import { affine } from './assemble.js';
import { addTerm } from './kernels/sum.js';

const EPS = Number.EPSILON;

export function stabilityError(model, state, p, ws) {
  const L = model.layout;
  const { J, M, srcJ, srcM, multJ } = L.stencils;
  const slopeSize = ws.slopes.length;
  let sensitivity = null, residual = null;
  const gross = new Float64Array(slopeSize), perturbed = new Float64Array(L.arity);
  // what the state promises of its distance from the root (steady.js: errorBound, thermal units in
  // every potential); a state that promises none has no state-sensitivity bar but an unbounded one
  const bound = state.errorBound ?? Infinity;
  const localLaws = [...L.channels, ...L.stores];
  const accRe = new Float64Array(2), accIm = new Float64Array(2);
  const active = (i) => L.kind[i] === 'level' || L.kind[i] === 'phi';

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
