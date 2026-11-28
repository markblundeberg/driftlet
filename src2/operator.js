// compileOperator({sizes,border,J,M,fixed,laws}) resolves sparse row scatters
// and input forms once. J, M and fixed contain {scatter,form} stencils. bind
// snapshots one real coefficient per stencil (default 1), and real or [re,im]
// weights a,b. Fixed terms, including tangents and auxiliary pins, have unit
// pencil weight. A law {row,form} drops every contribution to that interior
// row, pins x[row]-y there, and appends its form as the equation for y. A law
// {row,forms,local:true} whose forms read only its row's block and neighbours
// is written into the row itself, with no y: node-local invariants stay in
// their blocks instead of widening the border with the mesh.
// A law may instead supply forms[], with their slopes in bind({laws}) in
// declaration order. The same plan can then bind a nonlinear total at new states.
// packRhs(balance, targets, out) discards the old forcing, zeros each pin, and
// appends the target RHS values. Call it per real/imaginary component.
//
// Public vectors are Float64Arrays or split {re,im} Float64Arrays of op.size.
// apply, applyT and applyH contract the unexpanded forms, with optional low
// words as their third argument. Matching solves share one factorization.
// expand returns a writable snapshot. factor materializes the same terms, each row
// divided by its largest entry (row equilibration: the preconditioner's only), and caches
// its split. solve publishes only after checking rhs-apply(x) in every row:
// |r_i| <= atol_i + rtol*max(|rhs_i|, sum of magnitudes scattered into i).
// atol is in equation units: a number for every row, or a Float64Array of op.size, one
// per row, where rows' units differ (a row of one difference with a zero RHS, a tie,
// meets no relative test: its scale is its residual). A stalled correction or exhausted
// budget throws.
// Counters count attempted splits, actions (including residuals), and corrections.
import { form, evaluateForm } from './forms.js';
import { addTerm } from './kernels/sum.js';
import { Border, pair } from './border.js';

function checkedForm(f, limit) {
  const copy = form(f.slots, f.weights);
  for (const k of copy.slots) if (k >= limit) throw new RangeError('operator: slot outside layout');
  return copy;
}

function weight(w) {
  if (typeof w === 'number') w = [w, 0];
  if (w.length !== 2 || !Number.isFinite(w[0]) || !Number.isFinite(w[1])) {
    throw new RangeError('operator: invalid pencil weight');
  }
  return w;
}

export function compileOperator({ sizes, border = 0, J = [], M = [], fixed = [], laws = [] }) {
  if (!sizes.length || !Number.isSafeInteger(border) || border < 0) throw new RangeError('operator: invalid layout');
  for (const m of sizes) if (!Number.isSafeInteger(m) || m < 0 || m > 0x7fffffff) throw new RangeError('operator: invalid block width');
  sizes = Int32Array.from(sizes);
  const interior = sizes.reduce((n, m) => n + m, 0);
  const bordered = laws.filter((law) => !law.local).length;
  const physical = interior + border, size = physical + bordered;
  if (size > 0x7fffffff) throw new RangeError('operator: layout exceeds compact slot range');
  const node = new Int32Array(interior);
  let base = 0;
  for (let j = 0; j < sizes.length; j++) {
    node.fill(j, base, base + sizes[j]);
    base += sizes[j];
  }
  const replaced = new Set();
  for (const { row } of laws) {
    if (!Number.isInteger(row) || row < 0 || row >= interior || replaced.has(row)) {
      throw new RangeError('operator: invalid or duplicate law row');
    }
    replaced.add(row);
  }

  const terms = [];
  const counts = [J.length, M.length, fixed.length, 0];
  for (const group of [J, M, fixed]) {
    for (const stencil of group) {
      const input = checkedForm(stencil.form, physical);
      const scatter = checkedForm(stencil.scatter, physical);
      const rows = [], weights = [];
      for (let j = 0; j < scatter.slots.length; j++) {
        const r = scatter.slots[j];
        if (replaced.has(r)) continue;
        if (r < interior) {
          for (const c of input.slots) {
            if (c < interior && Math.abs(node[r] - node[c]) > 1) throw new RangeError('operator: nonlocal interior entry');
          }
        }
        rows.push(r);
        weights.push(scatter.weights[j]);
      }
      terms.push({ scatter: form(rows, weights), form: input });
    }
  }
  const pins = [], equation = new Int32Array(laws.length);
  for (let i = 0, y = physical; i < laws.length; i++) {
    const { row, local } = laws[i];
    const inputs = laws[i].forms ?? [laws[i].form];
    // a local law is the replaced row itself; any other is a border scalar y pinned to x[row]
    equation[i] = local ? row : y;
    for (const input of inputs) {
      const f = checkedForm(input, physical);
      if (local) {
        for (const c of f.slots) {
          if (c >= interior || Math.abs(node[row] - node[c]) > 1) throw new RangeError('operator: a local law reads beyond its row\'s neighbours');
        }
      }
      terms.push({ scatter: form([equation[i]], [1]), form: f });
      counts[3]++;
    }
    if (!local) pins.push({ scatter: form([row], [1]), form: form([row, y], [1, -1]) }), y++;
  }
  for (const pin of pins) terms.push(pin);

  function packRhs(balance, targets, out) {
    if (balance.length !== physical || targets.length !== laws.length || out.length !== size) {
      throw new RangeError('operator: incompatible RHS lengths');
    }
    out.set(balance);
    for (const r of replaced) out[r] = 0;
    for (let i = 0; i < laws.length; i++) out[equation[i]] = targets[i];
    return out;
  }

  function bind({ J, M, fixed, laws, a = 1, b = 0 } = {}) {
    const coefficients = pair(terms.length);
    coefficients.re.fill(1);
    const groups = [J, M, fixed, laws], weights = [weight(a), weight(b), [1, 0], [1, 0]];
    let k = 0;
    for (let g = 0; g < groups.length; g++) {
      const group = groups[g];
      if (group !== undefined && group.length !== counts[g]) throw new RangeError('operator: coefficient count');
      for (let j = 0; j < counts[g]; j++, k++) {
        const v = group === undefined ? 1 : group[j];
        if (!Number.isFinite(v)) throw new RangeError('operator: nonfinite coefficient');
        coefficients.re[k] = v * weights[g][0];
        coefficients.im[k] = v * weights[g][1];
        if (!Number.isFinite(coefficients.re[k]) || !Number.isFinite(coefficients.im[k])) {
          throw new RangeError('operator: coefficient overflow');
        }
      }
    }
    return bound(sizes, size, terms, coefficients);
  }
  return { size, bind, packRhs };
}

function bound(sizes, size, terms, coefficients) {
  const complex = coefficients.im.some(x => x !== 0);
  const acc = new Float64Array(2), action = pair(size), scale = new Float64Array(size);
  const actionLo = pair(size);
  const counts = { factorizations: 0, applies: 0, refinementSteps: 0 };
  const exchanges = [];
  let split, lastResidual = NaN;

  function vector(v, requireImaginary = false) {
    const re = v?.re ?? v, im = v?.im;
    if (!(re instanceof Float64Array) || re.length !== size ||
        (im !== undefined && (!(im instanceof Float64Array) || im.length !== size)) ||
        (requireImaginary && !im)) throw new RangeError('operator: incompatible vector');
    return { re, im };
  }

  function scatterAdd(hi, lo, row, weight, value) {
    acc[0] = hi[row];
    acc[1] = lo[row];
    addTerm(acc, weight, value, 0);
    hi[row] = acc[0];
    lo[row] = acc[1];
  }

  function contract(v, mode, measure, low) {
    counts.applies++;
    action.re.fill(0);
    action.im.fill(0);
    actionLo.re.fill(0);
    actionLo.im.fill(0);
    const imaginary = complex || !!v.im;
    if (measure) scale.fill(0);
    for (let t = 0; t < terms.length; t++) {
      const cr = coefficients.re[t], ci = mode === 'H' ? -coefficients.im[t] : coefficients.im[t];
      if (cr === 0 && ci === 0) continue;
      const term = terms[t];
      const input = mode ? term.scatter : term.form;
      const scatter = mode ? term.form : term.scatter;
      const vr = evaluateForm(input, v.re, low?.re, acc);
      const vi = v.im ? evaluateForm(input, v.im, low?.im, acc) : 0;
      const re = cr * vr - ci * vi, im = ci * vr + cr * vi;
      const magnitude = measure ? Math.hypot(re, im) : 0;
      for (let j = 0; j < scatter.slots.length; j++) {
        const r = scatter.slots[j], w = scatter.weights[j];
        scatterAdd(action.re, actionLo.re, r, w, re);
        if (imaginary) scatterAdd(action.im, actionLo.im, r, w, im);
        if (measure) scale[r] += Math.abs(w) * magnitude;
      }
    }
    for (let r = 0; r < size; r++) {
      action.re[r] += actionLo.re[r];
      if (imaginary) action.im[r] += actionLo.im[r];
    }
  }

  function apply(v, out, mode, vLo) {
    const x = vector(v), dst = vector(out, complex || !!x.im);
    const low = vLo && vector(vLo);
    if (low?.im && !x.im) throw new RangeError('operator: imaginary low word needs an imaginary high word');
    contract(x, mode, false, low);
    dst.re.set(action.re);
    if (dst.im) dst.im.set(action.im);
    return out;
  }

  function expand(promoted, rows) {
    const matrix = new Border(sizes, size, promoted, complex);
    for (let t = 0; t < terms.length; t++) {
      const { scatter, form } = terms[t];
      for (let j = 0; j < scatter.slots.length; j++) {
        const r = scatter.slots[j], s = rows ? rows[r] : 1;
        for (let k = 0; k < form.slots.length; k++) {
          const w = s * scatter.weights[j] * form.weights[k];
          matrix.add(r, form.slots[k], coefficients.re[t] * w, coefficients.im[t] * w);
        }
      }
    }
    return matrix;
  }

  // Row equilibration for the factorization only: each row divided by its largest expanded
  // entry, so partial pivoting compares like with like where rows' units differ by many orders
  // (a carrier balance in mol/(m²·s) beside a Gauss row in mol/m²). Entries are summed into place
  // first, as the factorization sees them. The operator itself, its action and its residuals stay
  // in physical rows: only the preconditioner changes.
  const rowScale = new Float64Array(size);
  function equilibrate() {
    const matrix = expand(new Set(), null), dense = matrix.n === 0 ? null : matrix.A;
    rowScale.fill(0);
    const big = (r, re, im) => { rowScale[r] = Math.max(rowScale[r], Math.hypot(re, im)); };
    // read back every stored entry of the summed expansion
    const { order } = matrix;
    const A = dense;
    for (let i = 0; A && i < A.n; i++) {
      for (let j = Math.max(i - 1, 0); j <= Math.min(i + 1, A.n - 1); j++) {
        const off = (j === i ? A.offB : j < i ? A.offA : A.offC)[i];
        const re = complex ? (j === i ? A.Br : j < i ? A.Ar : A.Cr) : (j === i ? A.B : j < i ? A.A : A.C);
        const im = complex ? (j === i ? A.Bi : j < i ? A.Ai : A.Ci) : null;
        for (let r = 0; r < A.sizes[i]; r++) for (let c = 0; c < A.sizes[j]; c++) {
          const k = off + r * A.sizes[j] + c;
          big(order[A.offX[i] + r], re[k], im ? im[k] : 0);
        }
      }
    }
    const { n, h, B, C, D } = matrix;
    for (let c = 0; c < h; c++) for (let r = 0; r < n; r++) big(order[r], B.re[c * n + r], B.im[c * n + r]);
    for (let r = 0; r < h; r++) {
      for (let c = 0; c < n; c++) big(order[n + r], C.re[r * n + c], C.im[r * n + c]);
      for (let c = 0; c < h; c++) big(order[n + r], D.re[r * h + c], D.im[r * h + c]);
    }
    for (let r = 0; r < size; r++) rowScale[r] = rowScale[r] > 0 && Number.isFinite(rowScale[r]) ? 1 / rowScale[r] : 1;
  }

  function factor({ maxExchanges = 4 } = {}) {
    if (split) return api;
    if (!Number.isSafeInteger(maxExchanges) || maxExchanges < 0) throw new RangeError('operator: invalid exchange budget');
    const promoted = new Set();
    exchanges.length = 0;
    equilibrate();
    for (;;) {
      const candidate = expand(promoted, rowScale);
      counts.factorizations++;
      try {
        candidate.A.factor();
      } catch (cause) {
        const A = candidate.A;
        if (!(A.singularBlock >= 0) || promoted.size >= maxExchanges) {
          throw new Error('operator: interior factorization failed', { cause });
        }
        const slot = candidate.order[A.offX[A.singularBlock] + A.singularColumn];
        promoted.add(slot);
        exchanges.push(slot);
        continue;
      }
      try {
        candidate.factorBorder();
      } catch (cause) {
        throw new Error('operator: singular Schur complement', { cause });
      }
      split = candidate;
      return api;
    }
  }

  const residual = pair(size), x = pair(size), correction = pair(size);
  const realX = { re: x.re };
  // With rows equilibrated, Â = R·A: A⁻¹b = Â⁻¹(R b), A⁻ᵀb = R·Â⁻ᵀb (R real, so for ᴴ too).
  const scaled = pair(size);
  function substitute(rhs, out, mode, imaginary) {
    if (mode) {
      split.solveReverse(rhs, out, mode === 'H', imaginary);
      for (let k = 0; k < size; k++) { out.re[k] *= rowScale[k]; out.im[k] *= rowScale[k]; }
      return;
    }
    for (let k = 0; k < size; k++) { scaled.re[k] = rowScale[k] * rhs.re[k]; scaled.im[k] = rowScale[k] * rhs.im[k]; }
    split.solve(scaled, out, imaginary);
  }
  function solve(rhs, out, mode, { rtol = 1e-13, atol = 0, maxSteps = 8 } = {}) {
    const src = vector(rhs), dst = vector(out, complex || !!src.im);
    const atols = atol instanceof Float64Array ? atol : null;
    if (atols ? atols.length !== size || atols.some((a) => !(a >= 0 && a < Infinity)) : !(Number.isFinite(atol) && atol >= 0)) {
      throw new RangeError('operator: invalid refinement options');
    }
    if (!Number.isFinite(rtol) || rtol < 0 ||
        !Number.isSafeInteger(maxSteps) || maxSteps < 0) throw new RangeError('operator: invalid refinement options');
    lastResidual = NaN;
    factor();
    residual.re.set(src.re);
    if (src.im) residual.im.set(src.im);
    else residual.im.fill(0);
    const imaginary = complex || !!src.im;
    substitute(residual, x, mode, imaginary);
    let previous = Infinity;
    for (let step = 0; ; step++) {
      contract(imaginary ? x : realX, mode, true);
      let error = 0, norm = 0;
      for (let k = 0; k < size; k++) {
        residual.re[k] = src.re[k] - action.re[k];
        residual.im[k] = (src.im ? src.im[k] : 0) - action.im[k];
        const r = Math.hypot(residual.re[k], residual.im[k]);
        if (!Number.isFinite(scale[k])) throw new Error('operator: nonfinite solve scale');
        const limit = (atols ? atols[k] : atol) + rtol * Math.max(scale[k], Math.hypot(src.re[k], src.im ? src.im[k] : 0));
        norm = Math.max(norm, r);
        error = Math.max(error, r === 0 ? 0 : r / limit);
      }
      lastResidual = norm;
      if (!Number.isFinite(norm)) throw new Error('operator: nonfinite solve residual');
      if (error <= 1) break;
      const progress = Number.isFinite(error) ? error : norm;
      if (step >= maxSteps || (step && !(progress < previous))) {
        throw new Error(`operator: refinement failed at step ${step}, residual ${norm}`);
      }
      previous = progress;
      substitute(residual, correction, mode, imaginary);
      counts.refinementSteps++;
      for (let k = 0; k < size; k++) {
        x.re[k] += correction.re[k];
        x.im[k] += correction.im[k];
      }
    }
    dst.re.set(x.re);
    if (dst.im) dst.im.set(x.im);
    return out;
  }

  const api = {
    size, complex, factor,
    solve: (rhs, out, options) => solve(rhs, out, null, options),
    solveT: (rhs, out, options) => solve(rhs, out, 'T', options),
    solveH: (rhs, out, options) => solve(rhs, out, 'H', options),
    apply: (v, out, lo) => apply(v, out, null, lo),
    applyT: (v, out, lo) => apply(v, out, 'T', lo),
    applyH: (v, out, lo) => apply(v, out, 'H', lo),
    expand: () => expand(new Set(), null),
    get diagnostics() {
      return { ...counts, exchanges: [...exchanges], lastResidual,
        borderWidth: split?.h, fromRight: split?.A.fromRight, minPivotRatio: split?.A.minPivotRatio };
    },
  };
  return Object.freeze(api);
}
