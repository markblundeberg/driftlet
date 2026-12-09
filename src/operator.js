// The bordered operator: one set of terms, applied exactly and expanded into a factor.
//
// compileOperator({sizes, border, J, M, fixed, laws}) → plan {size, bind, packRhs, storage}
//   resolves sparse row scatters and input forms once, into flat index arrays. J, M and fixed
//   contain {scatter, form} stencils. A law {row, form} (or {row, forms}) drops every
//   contribution to that interior row, pins x[row] − y there, and appends its form(s) as the
//   equation for its auxiliary y (laws' y follow the border, in declaration order). A law
//   {row, forms, local: true} whose forms read only its row's block and neighbours is written into
//   the row itself, with no y: node-local invariants stay in their blocks instead of widening the
//   border with the mesh (a trap species at 154 nodes: a 13.9 s solve became 0.2 s). A row named
//   by two laws, or outside the physical rows (a local law's, the interior), is refused, as is a
//   local law that reads further.
// plan.bind({J, M, fixed, laws, a = 1, b = 0}) → operator
//   snapshots one real coefficient per stencil (default 1) and real or [re, im] weights: a·J +
//   b·M, with fixed terms (tangents, auxiliary pins) and laws at unit weight. Binding reuses the
//   plan's storage, so it expires the operator bound before: any call on that one throws
//   'operator: expired'. Compile the plan twice for two live operators.
// plan.packRhs(balance, targets, out) discards the old forcing, zeros each law's row and writes
//   each target into its law's equation (a local law's row, or its y). Call it per component.
// plan.storage() → {size, bind({M})}: the storage part alone (M at unit weight, no fixed terms,
//   laws or pins, rows replaced by a law left empty, as in the pencil), for stability's M·v. Its
//   operators have apply, applyT and applyH only, and storage of their own.
//
// Public vectors are Float64Arrays or split {re, im} Float64Arrays of op.size.
// apply, applyT, applyH(v, out, vLo) contract the unexpanded forms, with optional low words vLo;
//   each form is a compensated sum, each term's coefficient × form keeps its product's rounding,
//   and each row's scatter is compensated, rounded once into out.
// expand() returns a plain writable snapshot of the blocks (no factor, no solve).
// logDeterminant() reads {logAbs, phase} from the current factor, or null if a static pivot
// was introduced. This is an estimate, with phase in radians in [−π, π].
// entryEnclosures() gives sparse [column, re, im, reError, imError] lists per row,
// retaining independent real and imaginary coefficient errors after expansion.
// factor({maxExchanges = 4, probe = true}) expands the same terms (each entry a compensated sum,
//   rounded once) into block LU plus a Schur complement for the border, each row first divided by
//   the power of two nearest its largest entry (row equilibration, the factorization's alone:
//   partial pivoting then compares like with like where rows' units differ by orders, a carrier
//   balance beside a Gauss row; the action, the residuals and expand() stay in physical rows;
//   a power of two scales exactly and cannot overflow on a row of 1e-320). Every pivot's digits
//   lost, log₁₀(Σ|terms it was formed from| / |pivot|), is measured (an exact zero has lost them
//   all; a multiplier carries its numerator's magnitudes). A pivot that lost 14 digits or more
//   exchanges its slot into the border; a later exchange that does not gain a digit is not made,
//   unless the factor would otherwise be refused. A Schur complement losing 15 digits first moves
//   the slot W = A⁻¹B amplifies most into the border. A block that cannot be factored at all is
//   refused with a thrown, labelled error. Otherwise digits never refuse on their own: they miss
//   singular operators (rounding accumulates across blocks: a floating chain of 2,000 nodes ends
//   on a noise pivot 1e-15 of its own terms) and flag regular ones (a weakly held level at 15.4
//   digits, which refines). With probe (true, the default) the factor instead refines one fixed
//   generic right-hand side, scaled to each row's coefficients, which a singular operator cannot
//   satisfy, where a consistent one would come back with an arbitrary null component. If that stalls (a regular one that refines slowly is
//   no reason to refuse: 14 digits lost, its backward error still falling), the same slot moves into
//   the border (the split may only grow: a clean pivot of 1e-60 beside unit border terms), and
//   with the budget spent the factor is refused, singular to working precision. The probe costs two
//   substitutions and an action. probe: 'report' probes and records the answer without refusing
//   (diagnostics.probed 'passed' or 'failed'): for a caller whose own forcing and checks decide,
//   such as Newton, whose islands (a base held only by leaks) fail a generic forcing and are solved
//   all the same. probe: false skips it, and nothing then refuses a factor the kernel could make.
// solve, solveT, solveH(rhs, out, {rtol = 1e-13, atol = 0, xtol = 1e-12, maxSteps = 8, lo, report}); atol
//   is in equation units, a number for every row or a Float64Array of op.size, one per row (a
//   caller that won't refine accepts a row at its own floor: Newton's convergence test has one)
//   → {ok, reason, steps, backward, forward, digitsLost, x: out}
//   A caller-owned report object, when given, receives the fields and is returned.
//   refine a (hi, lo) iterate against rhs − apply(x) over every row, border included:
//   - backward: max over rows of (|r_i| − atol − floor·Σ|undifferenced terms|_i) / Σ|terms|_i,
//     the residual beyond what the iterate handed back can represent, relative to the row's own
//     terms: floor is 64ε² when lo is asked for (the pair), 2ε when not (a double vector, which no
//     tighter test can be met by: a tie x₂ − x₃ = 0 misses by an ulp). The rows pass when
//     backward ≤ rtol. A row whose exact solution makes all its terms vanish cannot pass on
//     rounding dust (its residual is its scale) unless refinement reaches the exact 0: give a
//     per-row atol for it (the slice's balance row fed only by a face's flux slot);
//   - forward: |d|/|x| (max norms) for the correction d the factor gives at the returned
//     iterate: an estimate of its relative error. With xtol finite it is measured even when the
//     rows pass, at the cost of one more substitution, and the solve converges only once it is
//     ≤ xtol: a componentwise residual can pass a wrong level (a stiff chain carrying a flux).
//     Newton, which wants only a correction, can pass xtol: Infinity (the rows alone, no extra
//     substitution; forward is then NaN where it was not measured; with rtol 1e-10 a factor's
//     answer passes as it stands), or a loose xtol, which catches a wrong level for one
//     substitution. A stalled return, or one whose rows fail, has forward Infinity: a factor that
//     stopped reducing the error estimates nothing.
//   reason is 'converged' (ok), 'stalled' (neither the forward estimate nor the correction itself,
//   max |d|, halving, and with rows failing nor the backward error falling: |d|/|x| stays near 1
//   while an iterate's error exceeds its size, as a first answer far off falls) or 'budget'
//   (maxSteps corrections). A solve that stalls with its rows failing, on a factor with
//   a border, refactors once with the slot W amplifies most in the border (within the factor's
//   exchange budget: the split may grow for one forcing and not another) and refines again.
//   Set allowRefactor: false to keep a warm split fixed during repeated solves. refine: false returns
//   the factor's answer from one substitution, nothing measured (ok, reason 'unrefined', backward and
//   forward NaN), for a caller that refines what it decides on (Newton's last correction); that
//   caller then passes answered: true with out still holding the unrefined answer to the same rhs on
//   the same factor, and the refined solve starts from it (the iterate it would have formed: no second
//   substitution, and one solve counted for the two calls).
//   Whatever the reason, out gets the best iterate (rows passing first, then the smaller
//   forward, else the smaller backward), and lo, if given, its low word: x is out + lo. steps
//   counts the corrections that iterate took. correction, if given (a vector like out), gets the
//   correction d the factor gave at that iterate, the error estimate forward measures in max norm,
//   component by component (a caller reading a functional of x can bound its error by the same
//   functional of |d|); NaN where none was measured (xtol: Infinity with the rows passing). A bordered law's rows are solved exactly: in K its pin
//   x_row − y = 0 sets y from x_row (the pin is all y occurs in), in Kᵀ and Kᴴ y's row −z_row =
//   rhs_y sets z_row. A solve throws only for non-finite values (a right-hand side, or a solution
//   that overflows), a refused factor, or (solve alone) a nonzero rhs in a bordered law's pinned row.
// diagnostics: {factorizations, applies, refinementSteps, exchanges, borderWidth, fromRight,
//   minPivotRatio, digitsLost, probed ('passed', 'failed', 'skipped'), backward, forward}: counters since bind (the probe's work
//   included), the factor in hand, and the last solve's numbers (NaN before one).
//
// bind, factor, solve and apply allocate no arrays once the plan's storage exists (it is made on
// first use, the imaginary parts on first complex use, a layout's factor storage on first use of
// that exchange; a real operator never makes imaginary factor storage).
import { form } from './forms.js';
import { Layout, Border } from './border.js';
import { modulus } from './kernels/blockTridiagonal.js';

// Work done by every operator, process-wide, for the work-counter benchmark (bench): factorizations,
// solves, refinement steps, actions (applies), and the factorizations' block work, Σ m³ over the
// plan's blocks plus the border's (with its exchanged slots) cubed. Plain counts; nothing reads them
// to decide anything. Reset with resetOperatorWork.
export const operatorWork = { factorizations: 0, solves: 0, refinementSteps: 0, applies: 0, work: 0 };
export const resetOperatorWork = () => { for (const k of Object.keys(operatorWork)) operatorWork[k] = 0; };

const SPLIT = 134217729; // 2^27 + 1, Dekker's split of a double into two 26-bit halves
// The floor under each row's limit, per unit of its undifferenced terms: what the iterate handed
// back can represent. A (hi, lo) pair: its own rounding. A double (no lo asked for): rounding the
// pair to doubles moves a row by up to ε/2 of those terms, and the factor's own answer is within a
// few ε: a tie x₂ − x₃ = 0 from two eliminations misses by an ulp.
const FLOOR_PAIR = 64 * Number.EPSILON * Number.EPSILON, FLOOR_DOUBLE = 2 * Number.EPSILON;
const EXCHANGE_DIGITS = 14; // a pivot keeping fewer than two digits moves its slot into the border
const REFUSE_DIGITS = 15; // one within about 4.5ε of what formed it is rounding alone: singular
const MAX_LAYOUTS = 5; // the base layout and the last four exchanges kept
// The singularity probe (see probeFactor): a loose tolerance, since it asks only whether
// refinement converges at all.
const PROBE_RTOL = 1e-8, PROBE_XTOL = 1e-6, PROBE_STEPS = 8;
const UNIT = [1, 0];

// The rounding of a product p = a·b (Dekker): a·b = p + productError(a, b, p) exactly.
function productError(a, b, p) {
  const ca = SPLIT * a, ah = ca - (ca - a), al = a - ah;
  const cb = SPLIT * b, bh = cb - (cb - b), bl = b - bh;
  const e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
  return e - e === 0 ? e : 0; // (a split that overflows, beyond 1e300: no low word)
}

// A form checked as form() checks it, and against the layout. compileOperator only reads it, into its
// flat arrays, so a form of typed arrays is read where it is, not copied (form()'s copies were 8% of
// double-layer's charge curves, rebuilding row plans, and a tenth of their garbage: 2.0/speed-c).
function checkedForm(f, limit) {
  const { slots, weights } = f;
  if (slots instanceof Int32Array && weights instanceof Float64Array && slots.length === weights.length) {
    for (let j = 0; j < slots.length; j++) if (slots[j] < 0) throw new RangeError('form: invalid slot');
    for (let j = 0; j < weights.length; j++) if (!Number.isFinite(weights[j])) throw new RangeError('form: invalid weight');
    for (let j = 0; j < slots.length; j++) if (slots[j] >= limit) throw new RangeError('operator: slot outside layout');
    return f;
  }
  const copy = form(slots, weights);
  for (const k of copy.slots) if (k >= limit) throw new RangeError('operator: slot outside layout');
  return copy;
}

function weight(w) {
  if (typeof w === 'number') w = [w, 0];
  if (w?.length !== 2 || !Number.isFinite(w[0]) || !Number.isFinite(w[1])) {
    throw new RangeError('operator: invalid pencil weight');
  }
  return w;
}

function vector(v, size, requireImaginary = false) {
  const re = v?.re ?? v, im = v?.im;
  if (!(re instanceof Float64Array) || re.length !== size ||
      (im !== undefined && (!(im instanceof Float64Array) || im.length !== size)) ||
      (requireImaginary && !im)) throw new RangeError('operator: incompatible vector');
  return re === v ? { re } : v;
}

// hi + lo += Σ terms of [t0, t1) applied to v (+ vLo), real coefficients. Forward: forms read v,
// scatters write rows; transposed (T and H alike): the other way round. With scale, also
// scale_r += |w|·|term| and spread_r += |w|·|c|·Σ|form weight·v| (the term before its inputs cancel).
function contractReal(P, t0, t1, coef, transposed, v, vLo, hi, lo, scale, spread) {
  const inStart = transposed ? P.sStart : P.fStart, inSlot = transposed ? P.sSlot : P.fSlot;
  const inW = transposed ? P.sW : P.fW, outStart = transposed ? P.fStart : P.sStart;
  const outSlot = transposed ? P.fSlot : P.sSlot, outW = transposed ? P.fW : P.sW;
  // (the loop-invariant cases each in a loop of its own, the same operations in the same order:
  // a measure's apply, with its low word, was 13% of a warm diode sweep)
  if (scale !== null && vLo !== null) return contractMeasured(t0, t1, coef, inStart, inSlot, inW, outStart, outSlot, outW, v, vLo, hi, lo, scale, spread);
  if (scale === null && vLo === null) return contractPlain(t0, t1, coef, inStart, inSlot, inW, outStart, outSlot, outW, v, hi, lo);
  const measure = scale !== null;
  for (let t = t0; t < t1; t++) {
    const c = coef[t];
    if (c === 0) continue;
    // the form, compensated: h + l = Σ w·(v + vLo)
    let h = 0, l = 0, g = 0;
    for (let j = inStart[t], end = inStart[t + 1]; j < end; j++) {
      const w = inW[j], k = inSlot[j], u = v[k], p = w * u, s = h + p, z = s - h;
      l += (h - (s - z)) + (p - z);
      if (w !== 1 && w !== -1) l += productError(w, u, p);
      if (vLo !== null) l += w * vLo[k];
      if (measure) g += Math.abs(p);
      h = s;
    }
    // the term's value c·(h + l), keeping the product's rounding
    const vh = c * h;
    let vl = c * l;
    if (c !== 1 && c !== -1) vl += productError(c, h, vh);
    const size = measure ? Math.abs(vh) : 0, gross = measure ? Math.abs(c) * g : 0;
    for (let j = outStart[t], end = outStart[t + 1]; j < end; j++) {
      const r = outSlot[j], w = outW[j], a = hi[r], q = w * vh, s = a + q, z = s - a;
      let e = (a - (s - z)) + (q - z) + w * vl;
      if (w !== 1 && w !== -1) e += productError(w, vh, q);
      lo[r] += e;
      hi[r] = s;
      if (measure) {
        const aw = Math.abs(w);
        scale[r] += aw * size;
        spread[r] += aw * gross;
      }
    }
  }
}
// contractReal measuring, with a low word
function contractMeasured(t0, t1, coef, inStart, inSlot, inW, outStart, outSlot, outW, v, vLo, hi, lo, scale, spread) {
  for (let t = t0; t < t1; t++) {
    const c = coef[t];
    if (c === 0) continue;
    let h = 0, l = 0, g = 0;
    for (let j = inStart[t], end = inStart[t + 1]; j < end; j++) {
      const w = inW[j], k = inSlot[j], u = v[k], p = w * u, s = h + p, z = s - h;
      l += (h - (s - z)) + (p - z);
      if (w !== 1 && w !== -1) l += productError(w, u, p);
      l += w * vLo[k];
      g += Math.abs(p);
      h = s;
    }
    const vh = c * h;
    let vl = c * l;
    if (c !== 1 && c !== -1) vl += productError(c, h, vh);
    const size = Math.abs(vh), gross = Math.abs(c) * g;
    for (let j = outStart[t], end = outStart[t + 1]; j < end; j++) {
      const r = outSlot[j], w = outW[j], a = hi[r], q = w * vh, s = a + q, z = s - a;
      let e = (a - (s - z)) + (q - z) + w * vl;
      if (w !== 1 && w !== -1) e += productError(w, vh, q);
      lo[r] += e;
      hi[r] = s;
      const aw = Math.abs(w);
      scale[r] += aw * size;
      spread[r] += aw * gross;
    }
  }
}
// contractReal neither measuring nor with a low word
function contractPlain(t0, t1, coef, inStart, inSlot, inW, outStart, outSlot, outW, v, hi, lo) {
  for (let t = t0; t < t1; t++) {
    const c = coef[t];
    if (c === 0) continue;
    let h = 0, l = 0;
    for (let j = inStart[t], end = inStart[t + 1]; j < end; j++) {
      const w = inW[j], k = inSlot[j], u = v[k], p = w * u, s = h + p, z = s - h;
      l += (h - (s - z)) + (p - z);
      if (w !== 1 && w !== -1) l += productError(w, u, p);
      h = s;
    }
    const vh = c * h;
    let vl = c * l;
    if (c !== 1 && c !== -1) vl += productError(c, h, vh);
    for (let j = outStart[t], end = outStart[t + 1]; j < end; j++) {
      const r = outSlot[j], w = outW[j], a = hi[r], q = w * vh, s = a + q, z = s - a;
      let e = (a - (s - z)) + (q - z) + w * vl;
      if (w !== 1 && w !== -1) e += productError(w, vh, q);
      lo[r] += e;
      hi[r] = s;
    }
  }
}

// (the kernel, for tests: test/operator-kernels.test.js holds its specialised loops to the general one)
export const contractKernel = contractReal;

// The same with complex coefficients (conjugated for H) and v = vr + i·vi (vi may be null).
function contractComplex(P, t0, t1, cre, cim, transposed, conj, vr, vi, vrLo, viLo, hr, hm, lr, lm, scale, spread) {
  const inStart = transposed ? P.sStart : P.fStart, inSlot = transposed ? P.sSlot : P.fSlot;
  const inW = transposed ? P.sW : P.fW, outStart = transposed ? P.fStart : P.sStart;
  const outSlot = transposed ? P.fSlot : P.sSlot, outW = transposed ? P.fW : P.sW;
  const measure = scale !== null;
  for (let t = t0; t < t1; t++) {
    const cr = cre[t], ci = conj ? -cim[t] : cim[t];
    if (cr === 0 && ci === 0) continue;
    let ah = 0, al = 0, ag = 0, bh = 0, bl = 0, bg = 0;
    for (let j = inStart[t], end = inStart[t + 1]; j < end; j++) {
      const w = inW[j], k = inSlot[j], unit = w === 1 || w === -1;
      {
        const u = vr[k], p = w * u, s = ah + p, z = s - ah;
        al += (ah - (s - z)) + (p - z);
        if (!unit) al += productError(w, u, p);
        if (vrLo !== null) al += w * vrLo[k];
        if (measure) ag += Math.abs(p);
        ah = s;
      }
      if (vi !== null) {
        const u = vi[k], p = w * u, s = bh + p, z = s - bh;
        bl += (bh - (s - z)) + (p - z);
        if (!unit) bl += productError(w, u, p);
        if (viLo !== null) bl += w * viLo[k];
        if (measure) bg += Math.abs(p);
        bh = s;
      }
    }
    // (cr + i·ci)(a + i·b): re = cr·a − ci·b, im = ci·a + cr·b, each with its roundings
    let reH, reL, imH, imL;
    {
      const p1 = cr * ah, p2 = ci * bh, s = p1 - p2, z = s - p1;
      reL = (p1 - (s - z)) + (-p2 - z) + productError(cr, ah, p1) - productError(ci, bh, p2) + cr * al - ci * bl;
      reH = s;
    }
    {
      const q1 = ci * ah, q2 = cr * bh, s = q1 + q2, z = s - q1;
      imL = (q1 - (s - z)) + (q2 - z) + productError(ci, ah, q1) + productError(cr, bh, q2) + ci * al + cr * bl;
      imH = s;
    }
    const size = measure ? Math.abs(reH) + Math.abs(imH) : 0;
    const gross = measure ? (Math.abs(cr) + Math.abs(ci)) * (ag + bg) : 0;
    for (let j = outStart[t], end = outStart[t + 1]; j < end; j++) {
      const r = outSlot[j], w = outW[j], unit = w === 1 || w === -1;
      {
        const a = hr[r], q = w * reH, s = a + q, z = s - a;
        let e = (a - (s - z)) + (q - z) + w * reL;
        if (!unit) e += productError(w, reH, q);
        lr[r] += e;
        hr[r] = s;
      }
      {
        const a = hm[r], q = w * imH, s = a + q, z = s - a;
        let e = (a - (s - z)) + (q - z) + w * imL;
        if (!unit) e += productError(w, imH, q);
        lm[r] += e;
        hm[r] = s;
      }
      if (measure) {
        const aw = Math.abs(w);
        scale[r] += aw * size;
        spread[r] += aw * gross;
      }
    }
  }
}

export function compileOperator({ sizes, border = 0, J = [], M = [], fixed = [], laws = [] }) {
  if (!sizes?.length || !Number.isSafeInteger(border) || border < 0) throw new RangeError('operator: invalid layout');
  for (const m of sizes) if (!Number.isSafeInteger(m) || m < 0 || m > 0x7fffffff) throw new RangeError('operator: invalid block width');
  sizes = Int32Array.from(sizes);
  const interior = sizes.reduce((n, m) => n + m, 0);
  const bordered = laws.filter(law => !law.local).length;
  const physical = interior + border, size = physical + bordered;
  let blockWork = 0;
  for (const m of sizes) blockWork += m * m * m;
  if (size > 0x7fffffff) throw new RangeError('operator: layout exceeds compact slot range');
  const node = new Int32Array(interior);
  let base = 0;
  for (let j = 0; j < sizes.length; j++) {
    node.fill(j, base, base + sizes[j]);
    base += sizes[j];
  }
  const replaced = new Uint8Array(size), replacedRows = [];
  // (a bordered law may take a border row, its pin x[row] − y there: a port's terminal voltage, read
  // across its window and so global, whose current's row a held current makes an identity; a local
  // law is written into its row, so that must be the interior's)
  for (const { row, local } of laws) {
    if (!Number.isInteger(row) || row < 0 || row >= (local ? interior : physical) || replaced[row]) {
      throw new RangeError('operator: invalid or duplicate law row');
    }
    replaced[row] = 1;
    replacedRows.push(row);
  }

  // terms in order: J, M, fixed, law forms, pins
  const scatters = [], inputs = [];
  for (const group of [J, M, fixed]) {
    for (const stencil of group) {
      const input = checkedForm(stencil.form, physical);
      const scatter = checkedForm(stencil.scatter, physical);
      const rows = [], weights = [];
      for (let j = 0; j < scatter.slots.length; j++) {
        const r = scatter.slots[j];
        if (replaced[r]) continue;
        if (r < interior) {
          for (const c of input.slots) {
            if (c < interior && Math.abs(node[r] - node[c]) > 1) throw new RangeError('operator: nonlocal interior entry');
          }
        }
        rows.push(r);
        weights.push(scatter.weights[j]);
      }
      scatters.push([rows, weights]);
      inputs.push(input);
    }
  }
  // A law's equation is written into its own row when it is local (its forms read only that row's
  // block and neighbours: a node-local invariant stays in its block), else into a border scalar y
  // pinned to x[row]. Bordered laws take y = physical, physical + 1, … in declaration order.
  let lawForms = 0;
  const equation = new Int32Array(laws.length), pinRows = [], pinY = [];
  for (let i = 0, y = physical; i < laws.length; i++) {
    const { row, local } = laws[i];
    equation[i] = local ? row : y;
    for (const input of laws[i].forms ?? [laws[i].form]) {
      const f = checkedForm(input, physical);
      if (local) {
        for (const c of f.slots) {
          if (c >= interior || Math.abs(node[row] - node[c]) > 1) throw new RangeError('operator: a local law reads beyond its row\'s neighbours');
        }
      }
      scatters.push([[equation[i]], [1]]);
      inputs.push(f);
      lawForms++;
    }
    if (!local) {
      pinRows.push(row);
      pinY.push(y++);
    }
  }
  for (let i = 0; i < pinRows.length; i++) {
    scatters.push([[pinRows[i]], [1]]);
    inputs.push(form([pinRows[i], pinY[i]], [1, -1]));
  }

  const T = inputs.length;
  const fStart = new Int32Array(T + 1), sStart = new Int32Array(T + 1), eStart = new Int32Array(T + 1);
  for (let t = 0; t < T; t++) {
    fStart[t + 1] = fStart[t] + inputs[t].slots.length;
    sStart[t + 1] = sStart[t] + scatters[t][0].length;
    eStart[t + 1] = eStart[t] + inputs[t].slots.length * scatters[t][0].length;
  }
  const fSlot = new Int32Array(fStart[T]), fW = new Float64Array(fStart[T]);
  const sSlot = new Int32Array(sStart[T]), sW = new Float64Array(sStart[T]), eW = new Float64Array(eStart[T]);
  // (by element: set() per term, from a typed array or a list of a few entries, was a fifth of a row plan)
  for (let t = 0; t < T; t++) {
    const { slots, weights } = inputs[t], [rows, rw] = scatters[t], f0 = fStart[t], s0 = sStart[t];
    for (let q = 0; q < slots.length; q++) { fSlot[f0 + q] = slots[q]; fW[f0 + q] = weights[q]; }
    for (let q = 0; q < rows.length; q++) { sSlot[s0 + q] = rows[q]; sW[s0 + q] = rw[q]; }
    let e = eStart[t];
    for (let j = sStart[t]; j < sStart[t + 1]; j++) for (let k = fStart[t]; k < fStart[t + 1]; k++) eW[e++] = sW[j] * fW[k];
  }
  const gM = J.length, gF = gM + M.length, gL = gF + fixed.length, gP = gL + lawForms;
  const P = {
    sizes, size, physical, T, gM, gF, gL, gP, counts: [J.length, M.length, fixed.length, lawForms], blockWork, borderWidth: size - interior,
    fStart, fSlot, fW, sStart, sSlot, sW, eStart, eW, nE: eStart[T], replacedRows: Int32Array.from(replacedRows),
    pinRows: Int32Array.from(pinRows), pinY: Int32Array.from(pinY),
  };
  const core = makeCore(P);

  function packRhs(balance, targets, out) {
    if (balance.length !== physical || targets.length !== laws.length || out.length !== size) {
      throw new RangeError('operator: incompatible RHS lengths');
    }
    out.set(balance);
    for (const r of replacedRows) out[r] = 0;
    for (let i = 0; i < laws.length; i++) out[equation[i]] = targets[i];
    return out;
  }
  return Object.freeze({ size, bind: core.bind, packRhs, storage: () => storagePlan(P) });
}

class Operator {
  #core;
  #generation;
  constructor(core, generation) {
    this.#core = core;
    this.#generation = generation;
    this.size = core.size;
    this.complex = core.ws.complex;
    Object.freeze(this);
  }
  #live() {
    if (this.#core.ws.generation !== this.#generation) throw new Error('operator: expired (its plan was bound again)');
    return this.#core;
  }
  factor(options) {
    this.#live().factor(options);
    return this;
  }
  solve(rhs, out, options) { return this.#live().solve(rhs, out, 0, options); }
  solveT(rhs, out, options) { return this.#live().solve(rhs, out, 1, options); }
  solveH(rhs, out, options) { return this.#live().solve(rhs, out, 2, options); }
  apply(v, out, lo) { return this.#live().apply(v, out, lo, 0); }
  applyT(v, out, lo) { return this.#live().apply(v, out, lo, 1); }
  applyH(v, out, lo) { return this.#live().apply(v, out, lo, 2); }
  expand() { return this.#live().expand(); }
  logDeterminant() { return this.#live().logDeterminant(); }
  entryEnclosures() { return this.#live().entryEnclosures(); }
  get diagnostics() { return this.#live().diagnostics(); }
}

function makeCore(P) {
  const { size, T } = P;
  const ws = {
    generation: 0, complex: false, coefRe: new Float64Array(T), coefIm: null, split: null,
    exchanges: [], counts: { factorizations: 0, applies: 0, refinementSteps: 0 },
    digitsLost: NaN, probed: 'skipped', backward: NaN, forward: NaN, budget: 4, probing: true,
  };

  // work vectors, made on first use; their imaginary parts on first complex use
  const refined = { reason: null, steps: 0, backward: NaN, forward: NaN };
  const names = ['hi', 'lo', 'r', 'x', 'xl', 'd', 'bx', 'bxl', 'bd', 'scaled'];
  let V = null;
  function buffers(imaginary) {
    if (!V) {
      V = { scale: new Float64Array(size), spread: new Float64Array(size) };
      for (const k of names) V[k] = { re: new Float64Array(size), im: null };
    }
    if (imaginary && !V.hi.im) for (const k of names) V[k].im = new Float64Array(size);
    return V;
  }

  // factor storage per exchange layout: the destination of every expansion entry, and a Border
  const layouts = new Map(), rowScale = new Float64Array(size).fill(1);
  function layoutFor(promoted) {
    const key = promoted.join(',');
    let entry = layouts.get(key);
    if (!entry) {
      if (layouts.size >= MAX_LAYOUTS) {
        for (const k of layouts.keys()) if (k !== '') { layouts.delete(k); break; }
      }
      const layout = new Layout(P.sizes, size, promoted), dest = new Int32Array(P.nE);
      const { sStart, sSlot, fStart, fSlot } = P;
      let e = 0;
      for (let t = 0; t < T; t++) {
        for (let j = sStart[t]; j < sStart[t + 1]; j++) {
          for (let k = fStart[t]; k < fStart[t + 1]; k++) dest[e++] = layout.dest(sSlot[j], fSlot[k]);
        }
      }
      entry = { layout, dest, real: null, complex: null };
      layouts.set(key, entry);
    }
    const kind = ws.complex ? 'complex' : 'real';
    entry[kind] ??= new Border(entry.layout, ws.complex);
    return { entry, border: entry[kind] };
  }

  // the same terms into a layout's store, each entry a compensated sum rounded once
  function expandInto(F, dest) {
    F.clear();
    expandTerms(F.re, F.reLo, F.im, F.imLo, dest);
    F.fold();
  }
  function expandTerms(re, reLo, im, imLo, dest) {
    const { eStart, eW } = P;
    const cr = ws.coefRe, ci = ws.complex ? ws.coefIm : null;
    for (let t = 0; t < T; t++) {
      const c = cr[t], d = ci !== null ? ci[t] : 0;
      if (c === 0 && d === 0) continue;
      for (let e = eStart[t], end = eStart[t + 1]; e < end; e++) {
        const w = eW[e], at = dest[e], unit = w === 1 || w === -1;
        if (c !== 0) {
          const p = c * w, a = re[at], s = a + p, z = s - a;
          let err = (a - (s - z)) + (p - z);
          if (!unit) err += productError(c, w, p);
          re[at] = s;
          reLo[at] += err;
        }
        if (d !== 0) {
          const p = d * w, a = im[at], s = a + p, z = s - a;
          let err = (a - (s - z)) + (p - z);
          if (!unit) err += productError(d, w, p);
          im[at] = s;
          imLo[at] += err;
        }
      }
    }
  }

  function factor({ maxExchanges = 4, probe = true } = {}, start = null) {
    if (!Number.isSafeInteger(maxExchanges) || maxExchanges < 0) throw new RangeError('operator: invalid exchange budget');
    if (probe !== true && probe !== false && probe !== 'report') throw new RangeError('operator: probe is true, false or \'report\'');
    if (ws.split) return;
    ws.budget = maxExchanges;
    ws.probing = probe;
    const promoted = start ? [...start] : [];
    ws.exchanges.length = 0;
    for (const e of promoted) ws.exchanges.push(e);
    let previous = Infinity;
    for (;;) {
      const { entry, border: F } = layoutFor(promoted), A = F.A, order = entry.layout.order;
      expandInto(F, entry.dest);
      // each row divided by its largest entry, for the factorization only (row equilibration:
      // partial pivoting then compares like with like where rows' units differ by many orders, a
      // carrier balance beside a Gauss row); the action and the residuals stay in physical rows
      F.equilibrate(rowScale);
      ws.counts.factorizations++;
      operatorWork.factorizations++;
      { const b = P.borderWidth + promoted.length; operatorWork.work += P.blockWork + b * b * b; }
      let failure = null;
      try {
        A.factor();
      } catch (cause) {
        failure = cause;
      }
      const digits = failure ? Infinity : A.digitsLost;
      const block = failure ? A.singularBlock : A.worstBlock, column = failure ? A.singularColumn : A.worstColumn;
      const slot = block >= 0 ? order[A.offX[block] + column] : -1;
      const gains = digits >= REFUSE_DIGITS || (digits >= EXCHANGE_DIGITS && digits <= previous - 1);
      if (gains && slot >= 0 && promoted.length < maxExchanges) {
        promoted.push(slot);
        ws.exchanges.push(slot);
        previous = digits;
        continue;
      }
      // Digits never refuse on their own: a pivot within a few ε of its terms is the usual mark of a
      // singular operator, but a regular one in the gray zone (15 to 16 digits, a weakly held level)
      // refines all the same. They make the factor suspect, and a suspect factor is probed.
      if (failure) {
        const lost = failure ? 'a singular block' : `${digits.toFixed(1)} digits lost`;
        throw new Error(`operator: interior factorization failed: ${lost} at slot ${slot}, after ${promoted.length} exchanges`,
          failure ? { cause: failure } : undefined);
      }
      try {
        F.factorBorder();
      } catch (cause) {
        throw new Error('operator: singular Schur complement', { cause });
      }
      if (F.schurDigits >= REFUSE_DIGITS) {
        // (an interior nearly singular in the direction the border holds: move the slot W = A⁻¹B
        // amplifies most into the border, and try again within the budget)
        const next = F.largestW();
        if (next >= 0 && promoted.length < maxExchanges) {
          promoted.push(next);
          ws.exchanges.push(next);
          previous = Infinity;
          continue;
        }
      }
      ws.split = F;
      ws.digitsLost = Math.max(digits, F.schurDigits);
      ws.probed = 'skipped';
      if (probe) {
        // (passes on converging alone, rows and forward estimate both, to loose tolerances in a solve's
        // own budget: a singular operator's corrections keep their size, so its forward estimate stays
        // near 1 however its rows read (with x of 1e17 its rows' terms swamp the inconsistency, or
        // dwarf it: a leak of 1e-33 under a graded chain read 4e16 and still "improving"), while a
        // regular one that refines slowly, 14 digits lost, gets there; a probe that overflows, with
        // its forcing scaled to the rows, has |K⁻¹|·|K| beyond 1e300)
        let test;
        try {
          test = probeFactor();
        } catch (cause) {
          ws.split = null;
          throw new Error('operator: singular to working precision: a generic right-hand side overflows', { cause });
        }
        if (test.reason !== 'converged' && probe === 'report') {
          // (the caller judges what it gets by other means: Newton, whose own forcing rarely excites
          // a weakly held level, and whose identities test the state it reaches)
          ws.probed = 'failed';
        } else if (test.reason !== 'converged') {
          ws.split = null;
          // Singular, or a split that grows: a clean pivot of 1e-300 beside unit border terms makes
          // W = A⁻¹B 1e300 and the Schur complement a cancellation of such terms. Move the slot W
          // amplifies most (with no border, the worst pivot's) into the border and try again.
          const next = F.h ? F.largestW() : slot;
          if (next >= 0 && promoted.length < maxExchanges) {
            promoted.push(next);
            ws.exchanges.push(next);
            previous = Infinity;
            continue;
          }
          throw new Error(`operator: singular to working precision, or no stable split: a generic right-hand side ` +
            `does not refine (backward ${test.backward.toExponential(1)}, ${ws.digitsLost.toFixed(1)} digits lost` +
            `${F.schurDigits >= REFUSE_DIGITS ? `, ${F.schurDigits.toFixed(1)} in the Schur complement` : ''}, after ${promoted.length} exchanges)`);
        }
        else ws.probed = 'passed';
      }
      return;
    }
  }

  // hi + lo = op(v + vLo), with scale and spread when measuring
  function act(v, vLo, mode, measure, imaginary) {
    ws.counts.applies++;
    operatorWork.applies++;
    const b = buffers(imaginary), { hi, lo } = b;
    hi.re.fill(0);
    lo.re.fill(0);
    if (imaginary) {
      hi.im.fill(0);
      lo.im.fill(0);
    }
    const scale = measure ? b.scale : null, spread = measure ? b.spread : null;
    if (measure) {
      scale.fill(0);
      spread.fill(0);
    }
    if (!ws.complex) {
      contractReal(P, 0, T, ws.coefRe, mode !== 0, v.re, vLo?.re ?? null, hi.re, lo.re, scale, spread);
      if (imaginary && v.im) contractReal(P, 0, T, ws.coefRe, mode !== 0, v.im, vLo?.im ?? null, hi.im, lo.im, scale, spread);
    } else {
      contractComplex(P, 0, T, ws.coefRe, ws.coefIm, mode !== 0, mode === 2, v.re, v.im ?? null,
        vLo?.re ?? null, vLo?.im ?? null, hi.re, hi.im, lo.re, lo.im, scale, spread);
    }
  }

  function apply(v, out, vLo, mode) {
    const x = vector(v, size), dst = vector(out, size, ws.complex || !!x.im);
    const low = vLo === undefined || vLo === null ? null : vector(vLo, size);
    if (low?.im && !x.im) throw new RangeError('operator: imaginary low word needs an imaginary high word');
    const imaginary = ws.complex || !!x.im;
    act(x, low, mode, false, imaginary);
    const { hi, lo } = V;
    for (let k = 0; k < size; k++) dst.re[k] = hi.re[k] + lo.re[k];
    if (dst.im) {
      if (imaginary) for (let k = 0; k < size; k++) dst.im[k] = hi.im[k] + lo.im[k];
      else dst.im.fill(0);
    }
    return out;
  }

  // r = rhs − op(x + xl); returns the backward error (see the head). (rhs − hi is exact where it
  // matters, by Sterbenz's lemma: elsewhere the residual is half the rhs or more, and its rounding
  // below its own ulp.)
  function measure(x, xl, mode, src, imaginary, atol, floor) {
    act(x, xl, mode, true, imaginary);
    const { hi, lo, r, scale, spread } = V, MAX = Number.MAX_VALUE;
    let beta = 0;
    for (let k = 0; k < size; k++) {
      const rr = (src.re[k] - hi.re[k]) - lo.re[k];
      let ri = 0;
      r.re[k] = rr;
      if (imaginary) {
        ri = ((src.im ? src.im[k] : 0) - hi.im[k]) - lo.im[k];
        r.im[k] = ri;
      }
      const mag = imaginary ? modulus(rr, ri) : Math.abs(rr);
      if (!(mag <= MAX && scale[k] <= MAX && spread[k] <= MAX)) {
        const over = x.re.some(v => !(Math.abs(v) <= MAX)) || (imaginary && x.im.some(v => !(Math.abs(v) <= MAX)));
        throw new Error(over ? 'operator: the solution overflows (singular to working precision, or a forcing beyond range)' : 'operator: nonfinite solve residual');
      }
      const excess = mag - (typeof atol === 'number' ? atol : atol[k]) - floor * spread[k];
      if (excess > 0) {
        const relative = excess / scale[k]; // (no terms in the row at all: Infinity)
        if (!(relative <= beta)) beta = relative;
      }
    }
    return beta;
  }

  // max |d| / max |x|, refusing a non-finite correction (max |d| itself left in correctionSize)
  let correctionSize = NaN;
  function ratio(d, x, imaginary) {
    let dm = 0, xm = 0;
    for (let k = 0; k < size; k++) {
      const dv = imaginary ? modulus(d.re[k], d.im[k]) : Math.abs(d.re[k]);
      const xv = imaginary ? modulus(x.re[k], x.im[k]) : Math.abs(x.re[k]);
      if (!(dv <= Number.MAX_VALUE)) throw new Error('operator: nonfinite correction');
      if (dv > dm) dm = dv;
      if (xv > xm) xm = xv;
    }
    correctionSize = dm;
    return xm > 0 ? dm / xm : dm > 0 ? Infinity : 0;
  }

  // x + xl += d, the pair renormalised (TwoSum)
  function accumulate(hi, lo, d) {
    for (let k = 0; k < size; k++) {
      const a = hi[k], b = d[k], s = a + b, z = s - a, e = (a - (s - z)) + (b - z);
      const l = lo[k] + e, h = s + l;
      hi[k] = h;
      lo[k] = l - (h - s);
    }
  }

  // A law's y occurs in its pin row alone (no form reaches past the physical slots). So in K the
  // pin x_row − y = 0 only evaluates y: set it from x_row, pair and all, and the row holds
  // exactly. In Kᵀ and Kᴴ, y's row is −z_row = rhs_y alone: set z_row from it.
  function pin(x, xl, mode, src, imaginary) {
    const rows = P.pinRows;
    for (let i = 0; i < rows.length; i++) {
      const y = P.pinY[i], row = rows[i];
      if (mode === 0) {
        x.re[y] = x.re[row];
        xl.re[y] = xl.re[row];
        if (imaginary) {
          x.im[y] = x.im[row];
          xl.im[y] = xl.im[row];
        }
      } else {
        x.re[row] = -src.re[y];
        xl.re[row] = 0;
        if (imaginary) {
          x.im[row] = src.im ? -src.im[y] : 0;
          xl.im[row] = 0;
        }
      }
    }
  }

  // The factor is of R·K, R the row equilibration: K⁻¹b = (RK)⁻¹(Rb), and K⁻ᵀb = R·(RK)⁻ᵀb (R is
  // real, so K⁻ᴴ likewise).
  function substitute(rhs, out, mode, imaginary) {
    if (mode) {
      ws.split.solveReverse(rhs, out, mode === 2, imaginary);
      for (let k = 0; k < size; k++) out.re[k] *= rowScale[k];
      if (imaginary) for (let k = 0; k < size; k++) out.im[k] *= rowScale[k];
      return;
    }
    const scaled = buffers(imaginary).scaled;
    for (let k = 0; k < size; k++) scaled.re[k] = rowScale[k] * rhs.re[k];
    if (imaginary) for (let k = 0; k < size; k++) scaled.im[k] = rowScale[k] * rhs.im[k];
    ws.split.solve(scaled, out, imaginary);
  }

  function publish(from, fromLo, dst, dstLo, imaginary) {
    dst.re.set(from.re);
    if (dst.im) {
      if (imaginary) dst.im.set(from.im);
      else dst.im.fill(0);
    }
    if (dstLo) {
      dstLo.re.set(fromLo.re);
      if (dstLo.im) {
        if (imaginary) dstLo.im.set(fromLo.im);
        else dstLo.im.fill(0);
      }
    }
  }

  // Refine from x = F⁻¹ src; publish the best iterate to dst (and dstLo, and its correction to
  // dstD); return its numbers.
  function refine(src, dst, dstLo, mode, rtol, atol, xtol, maxSteps, floor, dstD = null, answered = false) {
    const imaginary = ws.complex || !!src.im;
    const { r, x, xl, d, bx, bxl, bd } = buffers(imaginary);
    if (answered) {
      // (dst holds this factor's unrefined answer to src: the substitution below, already made)
      x.re.set(dst.re);
      if (imaginary) x.im.set(dst.im);
    } else {
      r.re.set(src.re);
      if (imaginary) {
        if (src.im) r.im.set(src.im);
        else r.im.fill(0);
      }
      substitute(r, x, mode, imaginary);
    }
    xl.re.fill(0);
    if (imaginary) xl.im.fill(0);
    pin(x, xl, mode, src, imaginary);
    // best: 0 none yet, 1 the current iterate, 2 the copy in bx
    let steps = 0, previousBeta = Infinity, previousPhi = Infinity, previousDelta = Infinity;
    let best = 0, bestPass = false, bestBeta = Infinity, bestPhi = Infinity, bestSteps = 0;
    for (;;) {
      const beta = measure(x, xl, mode, src, imaginary, atol, floor), pass = beta <= rtol;
      let phi = NaN, delta = NaN;
      if (!pass || xtol < Infinity) {
        substitute(r, d, mode, imaginary);
        phi = ratio(d, x, imaginary);
        delta = correctionSize;
      }
      if (best === 0 || (pass && !bestPass) || (pass === bestPass && (pass ? phi < bestPhi : beta < bestBeta))) {
        best = 1;
        bestPass = pass;
        bestBeta = beta;
        bestPhi = phi;
        bestSteps = steps;
      }
      let reason = null;
      if (pass && !(phi > xtol)) reason = 'converged';
      // (progress: the forward estimate halving, or the correction itself, max |d|: |d|/|x| is near 1
      // while the iterate's error exceeds its size, and stays there as the two fall together. A
      // depleted carrier's rows, a column of K scaled by its density, gave the transposed solve a first
      // answer 2^34 off a λ of 1; the corrections went 1.7e10, 31, 2.4e-4, 0, the estimate 1, 0.97:
      // "stalled" at the step that took ten digits off. MOS transients of stress, 2.0/ramo-mos.)
      else if (steps > 0 && !(phi <= 0.5 * previousPhi || delta <= 0.5 * previousDelta || (!pass && beta < previousBeta))) reason = 'stalled';
      else if (steps >= maxSteps) reason = 'budget';
      if (reason !== null) {
        if (best === 1) publish(x, xl, dst, dstLo, imaginary);
        else publish(bx, bxl, dst, dstLo, imaginary);
        if (dstD) {
          // (the correction the factor gave at the published iterate; NaN where none was measured)
          if (Number.isNaN(bestPhi)) {
            dstD.re.fill(NaN);
            if (dstD.im) dstD.im.fill(NaN);
          } else publish(best === 1 ? d : bd, null, dstD, null, imaginary);
        }
        // A correction from a factor that has stopped reducing the error estimates nothing (a
        // nearly singular factor's |d| can be 1e-12 beside an error of 0.9): no forward estimate.
        const forward = reason === 'stalled' || !bestPass ? Infinity : bestPhi;
        refined.reason = reason;
        refined.steps = bestSteps;
        refined.backward = bestBeta;
        refined.forward = forward;
        return refined;
      }
      if (best === 1) {
        bx.re.set(x.re);
        bxl.re.set(xl.re);
        if (dstD) bd.re.set(d.re);
        if (imaginary) {
          bx.im.set(x.im);
          bxl.im.set(xl.im);
          if (dstD) bd.im.set(d.im);
        }
        best = 2;
      }
      accumulate(x.re, xl.re, d.re);
      if (imaginary) accumulate(x.im, xl.im, d.im);
      pin(x, xl, mode, src, imaginary);
      steps++;
      ws.counts.refinementSteps++;
      operatorWork.refinementSteps++;
      previousBeta = beta;
      previousPhi = phi;
      previousDelta = delta;
    }
  }

  function solve(rhs, out, mode, options = {}) {
    const { rtol = 1e-13, atol = 0, xtol = 1e-12, maxSteps = 8, lo, correction, report = {}, allowRefactor = true, refine: refining = true, answered = false } = options;
    // (refining an answer in hand continues the solve that gave it: one solve)
    if (!answered) operatorWork.solves++;
    const rowAtol = atol instanceof Float64Array;
    if (rowAtol ? atol.length !== size || atol.some(a => !(a >= 0 && a < Infinity)) : !(Number.isFinite(atol) && atol >= 0)) {
      throw new RangeError('operator: invalid refinement options');
    }
    if (!Number.isFinite(rtol) || rtol < 0 || !(xtol >= 0) ||
        !Number.isSafeInteger(maxSteps) || maxSteps < 0) throw new RangeError('operator: invalid refinement options');
    const src = vector(rhs, size), dst = vector(out, size, ws.complex || !!src.im);
    const dstLo = lo === undefined ? null : vector(lo, size, !!dst.im);
    const dstD = correction === undefined ? null : vector(correction, size, !!dst.im);
    for (let k = 0; k < size; k++) {
      if (!(Math.abs(src.re[k]) <= Number.MAX_VALUE) || (src.im && !(Math.abs(src.im[k]) <= Number.MAX_VALUE))) {
        throw new RangeError('operator: nonfinite right-hand side');
      }
    }
    if (mode === 0) {
      for (const row of P.pinRows) {
        if (src.re[row] !== 0 || (src.im && src.im[row] !== 0)) {
          throw new RangeError(`operator: law-pinned row ${row} needs a zero right-hand side (packRhs zeros it)`);
        }
      }
    }
    if (!ws.split) factor();
    if (refining === false) return unrefined(src, dst, dstLo, dstD, mode, report, out);
    const floor = dstLo ? FLOOR_PAIR : FLOOR_DOUBLE;
    let { reason, steps, backward, forward } = refine(src, dst, dstLo, mode, rtol, atol, xtol, maxSteps, floor, dstD, answered);
    // Stalled with its rows failing, on a factor that passed its probe: the split may grow for
    // this forcing alone (the fold beside a pivot of 1e-300 refines one rhs and not another).
    // Once, move the slot W amplifies most into the border, refactor and refine again.
    if (allowRefactor && reason === 'stalled' && backward > rtol && ws.split.h && ws.exchanges.length < ws.budget) {
      const next = ws.split.largestW();
      if (next >= 0) {
        const start = [...ws.exchanges, next];
        ws.split = null;
        factor({ maxExchanges: ws.budget, probe: ws.probing }, start);
        ({ reason, steps, backward, forward } = refine(src, dst, dstLo, mode, rtol, atol, xtol, maxSteps, floor, dstD));
      }
    }
    ws.backward = backward;
    ws.forward = forward;
    report.ok = reason === 'converged';
    report.reason = reason;
    report.steps = steps;
    report.backward = backward;
    report.forward = forward;
    report.digitsLost = ws.digitsLost;
    report.x = out;
    return report;
  }

  // refine: false: the factor's answer as it stands, one substitution, no residual or backward error
  // measured (Newton's interior corrections: Newton corrects its own linear error, and refines the
  // correction it would stop on). Its numbers say nothing was measured: backward and forward NaN.
  function unrefined(src, dst, dstLo, dstD, mode, report, out) {
    const imaginary = ws.complex || !!src.im;
    if (imaginary && !src.im) {
      const r = buffers(true).r;
      r.re.set(src.re);
      r.im.fill(0);
      src = r;
    }
    substitute(src, dst, mode, imaginary);
    for (let i = 0; i < P.pinRows.length; i++) {
      const y = P.pinY[i], row = P.pinRows[i];
      if (mode === 0) {
        dst.re[y] = dst.re[row];
        if (imaginary) dst.im[y] = dst.im[row];
      } else {
        dst.re[row] = -src.re[y];
        if (imaginary) dst.im[row] = src.im ? -src.im[y] : 0;
      }
    }
    const MAX = Number.MAX_VALUE;
    for (let k = 0; k < size; k++) {
      if (!(Math.abs(dst.re[k]) <= MAX) || (imaginary && !(Math.abs(dst.im[k]) <= MAX))) {
        throw new Error('operator: the solution overflows (singular to working precision, or a forcing beyond range)');
      }
    }
    if (dst.im && !imaginary) dst.im.fill(0);
    if (dstLo) { dstLo.re.fill(0); if (dstLo.im) dstLo.im.fill(0); }
    if (dstD) { dstD.re.fill(NaN); if (dstD.im) dstD.im.fill(NaN); }
    ws.backward = NaN;
    ws.forward = NaN;
    report.ok = true;
    report.reason = 'unrefined';
    report.steps = 0;
    report.backward = NaN;
    report.forward = NaN;
    report.digitsLost = ws.digitsLost;
    report.x = out;
    return report;
  }

  // A singular operator has no solution for a generic right-hand side, so refining one cannot
  // converge: its corrections keep their size, whatever the pivots read. (Digits lost per pivot
  // miss what accumulates across blocks: a floating chain of 2,000 nodes ends on a noise pivot
  // 1e-15 of its own terms, a graded one far above.) One fixed generic forcing, zero in pinned
  // rows, refined to a loose forward tolerance: a stall refuses the factor.
  let probeStore = null;
  function probeFactor() {
    if (!probeStore) {
      probeStore = { rhs: { re: new Float64Array(size), im: null }, out: { re: new Float64Array(size), im: null }, lo: { re: new Float64Array(size), im: null } };
      probeStore.theta = new Float64Array(size);
      for (let k = 0; k < size; k++) {
        const t = 0.6180339887498949 * (k + 1);
        probeStore.theta[k] = t - Math.floor(t) - 0.5;
      }
    }
    // each row's forcing in proportion to the magnitude of its coefficients, so that K⁻¹ of it
    // is of order one for any scaling of the rows (1e-320·x, or rows of 1 and 1e200)
    const w = probeStore.rhs.re, theta = probeStore.theta, { sStart, sSlot, sW, fStart, fW } = P;
    w.fill(0);
    for (let t = 0; t < T; t++) {
      const c = Math.abs(ws.coefRe[t]) + (ws.complex ? Math.abs(ws.coefIm[t]) : 0);
      if (c === 0) continue;
      let f = 0;
      for (let k = fStart[t]; k < fStart[t + 1]; k++) f += Math.abs(fW[k]);
      for (let j = sStart[t]; j < sStart[t + 1]; j++) w[sSlot[j]] += c * Math.abs(sW[j]) * f;
    }
    for (let k = 0; k < size; k++) w[k] *= theta[k];
    for (const row of P.pinRows) w[row] = 0;
    if (ws.complex && !probeStore.out.im) {
      probeStore.out.im = new Float64Array(size);
      probeStore.lo.im = new Float64Array(size);
    }
    const dst = ws.complex ? probeStore.out : { re: probeStore.out.re, im: null }, lo = ws.complex ? probeStore.lo : { re: probeStore.lo.re, im: null };
    return refine(probeStore.rhs, dst, lo, 0, PROBE_RTOL, 0, PROBE_XTOL, PROBE_STEPS, FLOOR_PAIR);
  }

  // (in arrays of its own, in physical rows: a factor in hand keeps its equilibrated store)
  function expand() {
    const { entry } = layoutFor([]), L = entry.layout, b = L.blocks, total = L.total;
    const re = new Float64Array(total), im = new Float64Array(total);
    const reLo = new Float64Array(total), imLo = ws.complex ? new Float64Array(total) : null;
    expandTerms(re, reLo, ws.complex ? im : null, imLo, entry.dest);
    for (let k = 0; k < total; k++) {
      re[k] += reLo[k];
      if (imLo) im[k] += imLo[k];
    }
    const part = (a, from, to) => a.slice(from, to);
    const A = {
      n: L.widths.length, sizes: Int32Array.from(b.sizes), offA: Int32Array.from(b.offA),
      offB: Int32Array.from(b.offB), offC: Int32Array.from(b.offC), offX: Int32Array.from(b.offX),
    };
    if (ws.complex) {
      Object.assign(A, { Ar: part(re, L.kA, L.kB), Ai: part(im, L.kA, L.kB), Br: part(re, L.kB, L.kC), Bi: part(im, L.kB, L.kC), Cr: part(re, L.kC, L.bB), Ci: part(im, L.kC, L.bB) });
    } else Object.assign(A, { A: part(re, L.kA, L.kB), B: part(re, L.kB, L.kC), C: part(re, L.kC, L.bB) });
    const pairOf = (from, to) => ({ re: part(re, from, to), im: part(im, from, to) });
    return { n: L.n, h: L.h, order: Int32Array.from(L.order), A, B: pairOf(L.bB, L.bC), C: pairOf(L.bC, L.bD), D: pairOf(L.bD, total) };
  }

  function diagnostics() {
    const split = ws.split;
    return {
      ...ws.counts, exchanges: [...ws.exchanges], borderWidth: split?.h, fromRight: split?.A.fromRight,
      minPivotRatio: split?.A.minPivotRatio, digitsLost: ws.digitsLost, probed: ws.probed,
      backward: ws.backward, forward: ws.forward,
    };
  }

  function logDeterminant() {
    if (!ws.split) throw new Error('operator: factor before reading its determinant');
    return ws.split.logDeterminant(rowScale);
  }
  function entryEnclosures() {
    const { entry } = layoutFor([]), total = entry.layout.total;
    const re = new Float64Array(total), im = new Float64Array(total);
    const rl = new Float64Array(total), il = new Float64Array(total);
    expandTerms(re, rl, ws.complex ? im : null, il, entry.dest);
    const maps = Array.from({ length: size }, () => new Map());
    const { sStart, sSlot, sW, fStart, fSlot, fW, eW } = P;
    const splitLimit = Number.MAX_VALUE / SPLIT, normalMin = 2.2250738585072014e-308;
    for (let t = 0, e = 0; t < P.T; t++) {
      const a = Math.abs(ws.coefRe[t]), b = ws.complex ? Math.abs(ws.coefIm[t]) : 0;
      for (let r = sStart[t]; r < sStart[t + 1]; r++) {
        const row = maps[sSlot[r]];
        for (let c = fStart[t]; c < fStart[t + 1]; c++, e++) {
          if ((!a && !b) || sW[r] === 0 || fW[c] === 0) continue;
          const weight = eW[e], product = Math.abs(weight);
          if (!(Math.max(a, b, product, Math.abs(sW[r]), Math.abs(fW[c])) < splitLimit)) {
            throw new RangeError('operator: a term is outside the compensated product range');
          }
          const error = Math.abs(productError(sW[r], fW[c], weight)) + (product < normalMin ? Number.MIN_VALUE : 0);
          const col = fSlot[c];
          let q = row.get(col);
          if (!q) row.set(col, q = [entry.dest[e], 0, 0, 0, 0, 0, 0]);
          q[1] += a * product; q[2] += b * product;
          q[3] += a * error; q[4] += b * error;
          q[5] += Number(a !== 0); q[6] += Number(b !== 0);
        }
      }
    }
    const eps = Number.EPSILON;
    return maps.map(row => Array.from(row, ([column, [i, rg, ig, rw, iw, rt, it]]) => {
      const a = re[i] + rl[i], b = im[i] + il[i];
      // TwoSum/TwoProduct leave only the error of accumulating the low
      // word, then rounding the folded entry. The weight product is separate.
      const bound = (v, gross, weight, terms) => terms === 0 ? 0 :
        8 * eps * Math.abs(v) + 128 * eps * eps * terms * terms * gross + 2 * weight + 32 * terms * Number.MIN_VALUE;
      return [column, a, b, bound(a, rg, rw, rt), bound(b, ig, iw, it)];
    }));
  }

  const core = { size, ws, factor, solve, apply, expand, diagnostics, logDeterminant, entryEnclosures, bind: null };

  core.bind = function bind({ J, M, fixed, laws, a = 1, b = 0 } = {}) {
    const groups = [J, M, fixed, laws], starts = [0, P.gM, P.gF, P.gL];
    const weights = [weight(a), weight(b), UNIT, UNIT];
    for (let g = 0; g < 4; g++) {
      if (groups[g] !== undefined && groups[g].length !== P.counts[g]) throw new RangeError('operator: coefficient count');
    }
    // the operator bound before expires here, even if this bind then fails
    ws.generation++;
    ws.split = null;
    ws.exchanges.length = 0;
    ws.counts.factorizations = ws.counts.applies = ws.counts.refinementSteps = 0;
    ws.digitsLost = ws.backward = ws.forward = NaN;
    ws.probed = 'skipped';
    const imaginaryWeights = weights[0][1] !== 0 || weights[1][1] !== 0;
    if (imaginaryWeights) ws.coefIm ??= new Float64Array(T);
    const { coefRe, coefIm } = ws;
    let complex = false;
    for (let g = 0; g < 4; g++) {
      const group = groups[g], [wr, wi] = weights[g];
      for (let j = 0, k = starts[g]; j < P.counts[g]; j++, k++) {
        const v = group === undefined ? 1 : group[j];
        if (!Number.isFinite(v)) throw new RangeError('operator: nonfinite coefficient');
        coefRe[k] = v * wr;
        if (!Number.isFinite(coefRe[k])) throw new RangeError('operator: coefficient overflow');
        if (imaginaryWeights) {
          coefIm[k] = v * wi;
          if (!Number.isFinite(coefIm[k])) throw new RangeError('operator: coefficient overflow');
          if (coefIm[k] !== 0) complex = true;
        }
      }
    }
    coefRe.fill(1, P.gP);
    if (imaginaryWeights) coefIm.fill(0, P.gP);
    ws.complex = complex;
    return new Operator(core, ws.generation);
  };
  return core;
}

class StorageOperator {
  #plan;
  #generation;
  constructor(plan, generation) {
    this.#plan = plan;
    this.#generation = generation;
    this.size = plan.size;
    this.complex = false;
    Object.freeze(this);
  }
  #live() {
    if (this.#plan.generation !== this.#generation) throw new Error('operator: expired (its plan was bound again)');
    return this.#plan;
  }
  apply(v, out, lo) { return this.#live().apply(v, out, lo, false); }
  applyT(v, out, lo) { return this.#live().apply(v, out, lo, true); }
  applyH(v, out, lo) { return this.#live().apply(v, out, lo, true); }
}

// The M terms alone, over the same flat arrays: rows replaced by laws were dropped from their
// scatters at compile, so this is the pencil's own storage part.
function storagePlan(P) {
  const { size, gM, gF } = P, count = gF - gM, coef = new Float64Array(gF);
  let hi = null, lo = null;
  function part(v, vLo, dst, transposed) {
    hi ??= new Float64Array(size);
    lo ??= new Float64Array(size);
    hi.fill(0);
    lo.fill(0);
    contractReal(P, gM, gF, coef, transposed, v, vLo, hi, lo, null, null);
    for (let k = 0; k < size; k++) dst[k] = hi[k] + lo[k];
  }
  const plan = {
    size, generation: 0,
    apply(v, out, vLo, transposed) {
      const x = vector(v, size), dst = vector(out, size, !!x.im);
      const low = vLo === undefined || vLo === null ? null : vector(vLo, size);
      if (low?.im && !x.im) throw new RangeError('operator: imaginary low word needs an imaginary high word');
      part(x.re, low?.re ?? null, dst.re, transposed);
      if (x.im) part(x.im, low?.im ?? null, dst.im, transposed);
      else if (dst.im) dst.im.fill(0);
      return out;
    },
  };
  function bind({ M } = {}) {
    if (M !== undefined && M.length !== count) throw new RangeError('operator: coefficient count');
    plan.generation++;
    for (let j = 0; j < count; j++) {
      const v = M === undefined ? 1 : M[j];
      if (!Number.isFinite(v)) throw new RangeError('operator: nonfinite coefficient');
      coef[gM + j] = v;
    }
    return new StorageOperator(plan, plan.generation);
  }
  return Object.freeze({ size, bind });
}
