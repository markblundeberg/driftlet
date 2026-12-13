// Finite modes of −J v = λ M v at a Newton-certified state with its drives frozen: a held voltage,
// a held current (the terminal's V then an unknown, its row the current: a terminal-coupled mode is
// then a pole of Z, a zero of the voltage-held Y), or a source behind its resistance (a load).
// stability(model, state, { modes = 4, shifts, dimension, tolerance = 1e-6, ... })
// returns { ok, modes, verdict, window, diagnostics, reason? }. ok is one of two things, and
// window.modesResolved says which: the requested leading list is verified with no gap or
// unresolved candidate in it (modesResolved), or a certificate decided the verdict (the dissipation
// certificate, the count at a driven terminal, or the contour count when asked) while the list stayed unresolved. Then modes may
// not be the leading list (the salt flowing at 2 mm/s: −2106 s⁻¹ listed, −264.6 the rightmost), and
// reason says so after the verdict. Read modes[0] as the leading mode only with modesResolved. Each mode has lambda
// ({re, im}, s⁻¹), error (estimated numerical resolution in s⁻¹), the left and right
// resolvent residuals, a right profile x and a left vector y. A complex conjugate
// pair occupies two slots. left.{re,im} plus left.lo.{re,im} are in the physical
// row order (layout.keys). They use the transpose pairing: yᵀ(J + λM) = 0 and
// yᵀM x = 1 against profile.slots + profile.lo. Thus yᵀδS measures the mode's
// amplitude from physical storage changes. At an unresolved zero beside a
// conserved direction, or if the full lift cannot be represented, left.constrained
// marks a dual defined only on perturbations holding those amounts fixed.
// left is null if the normalized vector cannot be represented.
// uncertainty splits the error into iteration, entry roundoff and sensitivity to
// the state's distance from its root, measured (stability-error.js: Newton's next correction and the
// residual's noise, not errorBound's promise). These are local estimates for the discrete pencil.
// A nonnormal pencil can have larger errors, especially near a multiple root.
//
// Laws replace independent balance rows by wᵀM v = 0, using the exact null space of
// the facts' incidence B. Islands use the same row transformation as impedance.
// The Arnoldi vector is a (scaled) storage right-hand side, so its action is
// T = M K⁻¹ with K = J + σ M. Starting with two applications discards the nilpotent
// part for the slice's index-1 and index-2 faces. Zero Ritz values are outside the
// search, and every candidate is lifted and checked on the pencil from both sides.
// The result's window reports each shift's inverse-map cutoff and the distance to
// the end of its converged Ritz prefix. A failed DC search can retry on a small
// positive shift, recording requestedShift and initialFailure on the resulting disk.
// A list of more than one mode that reaches past every shift's converged window may have a hole (a
// mode the Krylov space didn't split from a near neighbour): it isn't resolved (window.uncovered),
// and with dimension left to the default the search runs again with the basis doubled, to 128,
// until the windows cover it (diagnostics.coverageRetries). At a held current a mode weakly coupled
// to the terminal and a coupled neighbour repel into such a pair: the charged well's, 2.3e-5 apart.
// Even a converged prefix can miss modes. Window rightmost and mode
// multiplicityResolved require a complete finite count.
// A verified growing mode can decide the verdict on its own. 'stable' requires
// resolved decay and either a complete count or native detailed balance to roundoff
// with a convex store: the storage form δη·δn, on the states the algebraic rows allow,
// has no negative direction (storage-inertia.js, a block LDLᵀ; diagnostics.storage). A coupled
// group's balance is the group's (balanceCheck: its L symmetric and semidefinite), and with a
// mixture's velocities the shortcut gives way to the certificate below.
// warnings: conditions.js's at the state, and 'stability.compression' where a verdict other than
// 'stable' stands beside a store that curves down only along a sealed liquid's compression ε
// (diagnostics.storage.compression: the model's missing compressibility, not the liquid's).
// At that threshold the detailed-balance projection has real nonpositive rates;
// a verified growing or oscillatory mode outside its error invalidates the check.
// Or, at any drive, the dissipation certificate (diagnostics.dissipation, dissipation()
// below): the store convex and the symmetric part of the storing rows' pairing with J,
// less rate times the storage form, positive definite on the same states and the
// conserved amounts' constraints, by a margin over its rounding. Every finite mode then
// has Re λ ≤ −rate, without a complete count; a verified mode past that bound refuses the
// result. It is computed whenever the verdict isn't already 'stable' on a native device.
// An undecided verdict's reason names each certificate that failed and what is left.
// Where a terminal is driven, behind a resistance or at a current, and none of these decided: the
// same certificate with that terminal held, and the count of modes its drive lets grow, from the
// terminal's own response (diagnostics.nyquist, stability-nyquist.js). It decides either way, and
// reason then says what the verdict rests on. A list still to be searched again waits for its last search.
// With contour: true a separate argument count on the nominal pencil can
// also decide the verdict. An unavailable count leaves other decisions in
// force and a contradiction refuses the result. A decided verdict with this
// option counts as ok. window.modesResolved and window.modeReason describe
// the requested mode list independently.
// contourBudget bounds the number of attempted imaginary-axis segments.
// A shift is a real number or {re, im} in s⁻¹. Defaults use zero and two scales
// from the continuity rows. dimension bounds the basis per shift (at most 128).
// islands, islandRatio and maxExchanges control the shared island/factor policy.
// traceArnoldi is an internal observation hook around the warmed iteration loop.
import { told, namedError } from './names.js';
import { optionsProblem } from './options.js';
import { atCall } from './carry.js';
import { outside, cautions } from './conditions.js';
import { compileOperator } from './operator.js';
import { lawsOf } from './steady.js';
import { stateFacts } from './facts.js';
import { factorPencil, islandBorder, islandsOf, steadyLinearization } from './linear-analysis.js';
import { arnoldi, dot, norm, vector } from './kernels/arnoldi.js';
import { pairResolution } from './row-floor.js';
import { addTerm } from './kernels/sum.js';
import { stabilityError } from './stability-error.js';
import { slotReadouts } from './mode-shapes.js';
import { assessContour, contourCount } from './stability-contour.js';
import { nyquistCount } from './stability-nyquist.js';
import { signalLayers, layerCharge, signalError, signalWarning, SIGNAL_ERROR } from './signal-layer.js';
import { evaluate, workspace } from './assemble.js';
import { FARADAY } from './constants.js';
import { dissipationForms, dissipationInertia, storageInertia } from './storage-inertia.js';

const EPS = Number.EPSILON;
const RITZ_RESOLUTION = 1e-6;
const BALANCE_ROUNDOFF = 64 * EPS;
const RECIPROCITY = 1e-10;
const DISSIPATION_MARGIN = 1e-8;
const NYQUIST_BUDGET = 400;
const DEFAULTS = {
  modes: 4, tolerance: 1e-6, stateRtol: 1e-11, stateAtolRT: 1e-13,
  islands: true, islandRatio: 1e-8, maxExchanges: 4, contour: false, contourBudget: 1024,
};
const refusal = (reason, fault) => ({ ok: false, verdict: 'undecided', modes: [], reason: `stability: ${reason}`, ...(fault && { fault }) });
const FAILED = { kind: 'search' };

function nominalCount(model, p, opts) {
  try {
    return contourCount(model, p, opts);
  } catch (error) {
    return { unstable: null, reason: `cannot prepare contour: ${error.message}` };
  }
}

// A model owns at most one compiled shape. Islands and the choice of law
// rows depend on the state, so reuse only when both are unchanged.
const pencilCache = new WeakMap();
function pencil(model, ws, drive, options, cache) {
  const L = model.layout, D = model.facts;
  const laws = lawsOf(model, drive, stateFacts(L, D, ws).amounts, ws.amount);
  const lawRows = new Set(laws.map((law) => law.row));
  const islands = options.islands ? islandsOf(L, ws, lawRows, options.islandRatio) : [];
  const key = laws.map(law => law.row).join(',') + ':' +
    islands.map(({ pin, rows }) => pin + '/' + rows.join(',')).join(';');
  const reused = cache.key === key;
  if (!reused) {
    const { transform, pins } = islandBorder(L.n, 0, islands);
    const transformed = (list) => islands.length ? list.map((st) => ({ ...st, scatter: transform(st.scatter) })) : list;
    const J = transformed(L.stencils.J), M = transformed(L.stencils.M);
    const lawStencils = laws.map((law) => ({
      row: law.row, local: law.local,
      forms: law.terms.flatMap(({ store }) => store.inputs.map(input => input.form)),
    }));
    const plan = compileOperator({ sizes: L.sizes, border: L.border + islands.length, J, M, fixed: pins, laws: lawStencils });
    Object.assign(cache, { key, plan, storagePlan: plan.storage(), J, M, pins });
  }
  const { plan, storagePlan, J, M, pins } = cache;
  const storage = storagePlan.bind({ M: ws.coefM });
  const lawCoef = laws.flatMap(law => law.terms.flatMap(({ store, weight }) =>
    store.inputs.map((_, k) => weight * ws.slopes[store.offset + k])));
  const values = { J: ws.coefJ, M: ws.coefM, laws: lawCoef };
  const rowJ = new Float64Array(plan.size), colJ = new Float64Array(plan.size);
  const rowM = new Float64Array(plan.size), colM = new Float64Array(plan.size);
  function sizes(stencils, coefficients, rows, columns, rateRows) {
    for (let j = 0; j < stencils.length; j++) {
      const { scatter, form } = stencils[j];
      const coefficient = Math.abs(coefficients[j]);
      for (let k = 0; k < scatter.slots.length; k++) {
        const r = scatter.slots[k];
        if (lawRows.has(r)) continue;
        for (let q = 0; q < form.slots.length; q++) {
          const s = form.slots[q];
          const a = coefficient * Math.abs(scatter.weights[k] * form.weights[q]);
          rows[r] += a;
          columns[s] += a;
          if (rateRows && L.kind[s] === 'level') rateRows[r] += a;
        }
      }
    }
  }
  const rateRows = new Float64Array(plan.size);
  // (a local law's row, which sizes skips: its own coefficients' size, for search's floor)
  const rowLaw = new Float64Array(plan.size), colLaw = new Float64Array(plan.size);
  for (const law of laws) if (law.local) for (const { store, weight } of law.terms) store.inputs.forEach((x, k) => {
    const c = Math.abs(weight * ws.slopes[store.offset + k]);
    for (let q = 0; q < x.form.slots.length; q++) {
      rowLaw[law.row] += c * Math.abs(x.form.weights[q]);
      colLaw[x.form.slots[q]] += c * Math.abs(x.form.weights[q]);
    }
  });
  sizes(J, ws.coefJ, rowJ, colJ, rateRows);
  sizes(M, ws.coefM, rowM, colM);
  sizes(pins, new Float64Array(pins.length).fill(1), rowJ, colJ);
  let fastest = 0, slowest = Infinity, rankBound = 0;
  // Island sums add a mass row but may be dependent; this count is only an upper bound.
  for (let i = 0; i < plan.size; i++) {
    if (rowM[i] === 0) continue;
    rankBound++;
    const rate = rateRows[i] / rowM[i];
    if (rate > 0 && Number.isFinite(rate)) {
      fastest = Math.max(fastest, rate);
      slowest = Math.min(slowest, rate);
    }
  }
  // A native ideal particle link contracts its two amount coordinates into
  // one. The multiplier is recovered from the discarded balance. Electrical
  // ties already act on algebraic coordinates.
  if (model.native && ws.coefM.every(coefficient => coefficient > 0)) {
    for (const c of L.channels) if (c.carries === 'species' && c.join === 'equilibrium') rankBound--;
  }
  return { plan, storage, values, laws, lawRows, islands, J, M, pins, rowJ, rowM, colJ, colM, rowLaw, colLaw, fastest, slowest, rankBound };
}

function seeded(out, salt = 0) {
  let seed = 0x5143a11 ^ salt;
  for (let i = 0; i < out.re.length; i++) {
    seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5;
    out.re[i] = (seed >>> 0) / 4294967296 - 0.5;
  }
  out.im?.fill(0);
}

function normalization(x, low, scale, acc) {
  for (const part of x.im ? ['re', 'im'] : ['re']) {
    for (let i = 0; i < x.re.length; i++) {
      acc[0] = acc[1] = 0;
      addTerm(acc, scale, x[part][i], low[part][i]);
      const hi = acc[0] + acc[1];
      x[part][i] = hi;
      low[part][i] = acc[1] - (hi - acc[0]);
    }
  }
}

function divide(a, b, c, d, out) {
  const mag = Math.max(Math.abs(c), Math.abs(d));
  if (!(mag > 0)) { out[0] = out[1] = NaN; return; }
  c /= mag; d /= mag;
  const den = c * c + d * d;
  out[0] = (a / mag * c + b / mag * d) / den;
  out[1] = (b / mag * c - a / mag * d) / den;
}

function search(p, shift, options, diagnostics, backedOffDC = false) {
  const n = p.plan.size, complex = shift.im !== 0;
  const op = factor(p, shift.re, shift.im, options);
  const rhs = vector(n, complex), x = vector(n, complex), low = vector(n, complex);
  const work = vector(n, complex), opts = { rtol: 1e-11, xtol: 1e-11, lo: low, report: {}, allowRefactor: false };
  const { rowM } = p, floor = new Float64Array(n), magnitude = Math.hypot(shift.re, shift.im);
  // u = D·M v (D divides by each mass row's coefficient scale), so a carrier
  // with a small population can have equal weight in the search.
  function apply(v, out) {
    for (let i = 0; i < n; i++) {
      rhs.re[i] = rowM[i] * v.re[i];
      if (complex) rhs.im[i] = rowM[i] * v.im[i];
    }
    let report = op.solve(rhs, x, opts);
    // A row whose exact solution sets all its terms to 0 (a contact box's neutrality, its φ̂ and a
    // blocked immobile species' level there decoupled from the forcing) can't pass on the dust
    // elimination leaves in it: its residual is its own scale, backward 1, and the search found
    // nothing (a cable on 21 nodes, 1e-75 in phi@0; on 9 or 33, an exact 0). Once, then, a per-row floor at
    // the solution's scale, the
    // refiner's own, rtol·(|J| + |s|·|M|)·|x|∞ (a local law's row, its law's coefficients): normwise
    // backward at 1e-11.
    if (!report.ok) {
      let big = 0;
      for (let i = 0; i < n; i++) big = Math.max(big, complex ? Math.hypot(x.re[i], x.im[i]) : Math.abs(x.re[i]));
      for (let i = 0; i < n; i++) floor[i] = opts.rtol * (p.rowJ[i] + magnitude * rowM[i] + p.rowLaw[i]) * big;
      report = op.solve(rhs, x, { ...opts, atol: floor });
    }
    if (!report.ok) throw new Error(`shift-invert solve ${report.reason} (backward ${report.backward.toExponential(2)})`);
    p.storage.apply(x, out, low);
    for (let i = 0; i < n; i++) {
      const size = rowM[i];
      if (size === 0) continue;
      out.re[i] /= size;
      if (complex) out.im[i] /= size;
    }
  }
  function prepare(out, seed = 0) {
    seeded(x, seed * 537537);
    p.storage.apply(x, work);
    for (let i = 0; i < n; i++) if (rowM[i] !== 0) work.re[i] /= rowM[i];
    // M already removes one member of each infinite Jordan chain. Two more
    // applications also keep any roundoff in the algebraic seed out of the basis.
    // (purify: false skips them, for the ties prototype's measurement only)
    if (options.purify !== false) {
      apply(work, out);
      apply(out, work);
    }
    out.re.set(work.re);
    if (complex) out.im.set(work.im);
  }
  const qr = arnoldi(n, options.dimension, complex, prepare, apply, options.traceArnoldi, !complex && options.block && options.dimension >= 4);
  diagnostics.steps += qr.steps;
  const candidates = [], inv = new Float64Array(2);
  const radius = 1 / (qr.scale * Math.sqrt(EPS));
  for (const ritz of qr.eigs) {
    if (!(Math.hypot(ritz.re, ritz.im) > Math.sqrt(EPS))) continue;
    divide(1 / qr.scale, 0, ritz.re, ritz.im, inv);
    const re = shift.re - inv[0], im = shift.im - inv[1];
    if (!Number.isFinite(Math.hypot(re, im))) continue;
    const distance = Math.hypot(inv[0], inv[1]);
    // Transform the projected residual as well as the center. Subtracting
    // reciprocal Ritz values from a far shift can lose every digit of a slow rate.
    const locationError = distance * Math.max(ritz.defect, 64 * EPS);
    const nearDC = backedOffDC && Math.hypot(re, im) <= Math.sqrt(EPS) * distance;
    candidates.push({ re, im, ritz, qr, shift, distance, locationError, nearDC, gap: Infinity });
  }
  for (const a of candidates) for (const b of candidates) {
    const gap = Math.hypot(a.re - b.re, a.im - b.im);
    if (a !== b && gap > a.locationError + b.locationError) a.gap = Math.min(a.gap, gap);
  }
  return { candidates, radius, converged: qr.converged, steps: qr.steps };
}

function factor(p, re, im, opts) {
  const b = im === 0 ? re : [re, im];
  return factorPencil(() => p.plan.bind({ ...p.values, b }), { probe: true, maxExchanges: opts.maxExchanges });
}

function scaleResidual(x, low, y, yl, re, im, weights) {
  let error = 0, size = 0;
  for (let i = 0; i < x.re.length; i++) {
    const weight = weights ? weights[i] : 1;
    if (weight === 0) continue;
    const a = y.re[i], b = y.im[i], al = yl?.re[i] ?? 0, bl = yl?.im[i] ?? 0;
    const er = ((x.re[i] - (re * a - im * b)) + (low?.re[i] ?? 0)) - (re * al - im * bl);
    const ei = ((x.im[i] - (im * a + re * b)) + (low?.im[i] ?? 0)) - (im * al + re * bl);
    error = Math.max(error, Math.hypot(er, ei) / weight);
    size = Math.max(size, Math.hypot(x.re[i], x.im[i]) / weight);
  }
  return error / size;
}

function weightedNorm(x, weights, inverse) {
  // For x in the storage image (or its dual); rows with no M do not contribute.
  let scale = 0, sum = 0;
  for (let i = 0; i < weights.length; i++) {
    if (weights[i] === 0) continue;
    const size = Math.hypot(x.re[i], x.im[i]);
    const v = inverse ? size / weights[i] : size * weights[i];
    if (v === 0) continue;
    if (!Number.isFinite(v)) return Infinity;
    if (v > scale) {
      const r = scale / v;
      sum = 1 + sum * r * r;
      scale = v;
    } else {
      const r = v / scale;
      sum += r * r;
    }
  }
  return scale * Math.sqrt(sum);
}

function pencilProduct(w, wl, v, result, re, im) {
  re[0] = re[1] = im[0] = im[1] = 0;
  for (let i = 0; i < w.re.length; i++) {
    addTerm(re, v.re[i], w.re[i], wl.re[i]);
    addTerm(re, -v.im[i], w.im[i], wl.im[i]);
    addTerm(im, v.im[i], w.re[i], wl.re[i]);
    addTerm(im, v.re[i], w.im[i], wl.im[i]);
  }
  result[0] = re[0] + re[1];
  result[1] = im[0] + im[1];
}

function refiner(p, options) {
  const n = p.plan.size;
  const x = vector(n, true), xl = vector(n, true), w = vector(n, true), wl = vector(n, true);
  const rhs = vector(n, true), dual = vector(n, true), kx = vector(n, true);
  const y = vector(n, true), yl = vector(n, true), z = vector(n, true), zl = vector(n, true);
  const numerator = new Float64Array(2), denominator = new Float64Array(2), ratio = new Float64Array(2), sum = new Float64Array(2);
  const innerIm = new Float64Array(2);
  const rightFloor = new Float64Array(n), leftFloor = new Float64Array(n);
  const ro = { rtol: 1e-11, xtol: 1e-11, lo: yl, atol: rightFloor };
  const le = { rtol: 1e-11, xtol: 1e-11, lo: zl, atol: leftFloor };
  // A solve that spends its budget with its rows passing and its forward estimate within 1e-3 of
  // the tolerance is enough for inverse iteration: the mode is accepted on its own resolvent
  // residuals, and the estimate joins its error (inexact). Near the pole on a fine grid the shifted
  // operator loses 12–14 digits and refinement contracts slowly: the HH axon's pair on 1002 nodes of
  // 0.04 nm ended its 8 corrections at a forward estimate of 2.6e-11 against xtol's 1e-11 (backward
  // 3.6e-15), and was dropped at every trial, the mode list then refused as an unsplit cluster.
  const slack = 1e-3 * Math.min(options.tolerance, RITZ_RESOLUTION);
  let inexact = 0, currentMagnitude = 0;
  const enough = (r, o) => r.ok || (r.reason === 'budget' && r.backward <= o.rtol && r.forward <= slack);
  // A row whose exact solution sets all its terms to 0 (an immobile species' level the mode leaves
  // alone, A⁻ along the 51-node cable, or a contact box's neutrality) holds the dust elimination
  // leaves at backward 1, as in the search's solves (searchOperator above): once, then, a per-row
  // floor at the solution's scale, rtol·(|J| + |s|·|M| + a local law's)·|x|∞ (columns for the left
  // solve). Without it the cable's slowest mode, −7.0265e-6 s⁻¹ located to 1e-19, was dropped and
  // the list refused as an unsplit cluster.
  const atScale = (solve, b, out, o, rows, laws, mass, magnitude) => {
    let r = solve(b, out, o);
    if (enough(r, o)) return r;
    let big = 0;
    for (let i = 0; i < n; i++) big = Math.max(big, Math.hypot(out.re[i], out.im[i]));
    const atol = new Float64Array(n);
    for (let i = 0; i < n; i++) atol[i] = Math.max(o.atol[i], o.rtol * (rows[i] + magnitude * mass[i] + laws[i]) * big);
    r = solve(b, out, { ...o, atol });
    return r;
  };
  function step(op) {
    const magnitude = currentMagnitude;
    const forward = atScale((b, out, o) => op.solve(b, out, o), rhs, y, ro, p.rowJ, p.rowLaw, p.rowM, magnitude);
    if (!enough(forward, ro)) throw new Error(`right iteration ${forward.reason} (backward ${forward.backward.toExponential(2)})`);
    const left = atScale((b, out, o) => op.solveT(b, out, o), dual, z, le, p.colJ, p.colLaw, p.colM, magnitude);
    if (!enough(left, le)) throw new Error(`left iteration ${left.reason} (backward ${left.backward.toExponential(2)})`);
    if (!forward.ok) inexact = Math.max(inexact, forward.forward);
    if (!left.ok) inexact = Math.max(inexact, left.forward);
  }
  function next(out, low, hi, lo) {
    const mag = norm(hi);
    if (!(mag > 0 && Number.isFinite(mag))) throw new Error('inverse iteration has no finite vector');
    out.re.set(hi.re); out.im.set(hi.im); low.re.set(lo.re); low.im.set(lo.im);
    normalization(out, low, 1 / mag, sum);
  }
  function iterate(candidate, relativeBump, trial) {
    candidate.qr.lift(candidate.ritz, rhs);
    for (let i = 0; i < n; i++) { rhs.re[i] *= p.rowM[i]; rhs.im[i] *= p.rowM[i]; }
    seeded(dual, 483);
    let { re, im } = candidate;
    const rate = Math.hypot(re, im);
    const wholeCluster = trial === 2 && candidate.gap <= RITZ_RESOLUTION * rate;
    const neighbour = wholeCluster ? Infinity : candidate.gap * (trial ? 0.2 : 0.01);
    const offset = Math.max(16 * EPS * rate, Math.min(rate * relativeBump, neighbour));
    const bump = candidate.nearDC ? candidate.shift.re - re : trial % 2 ? -offset : offset;
    const roundoff = 64 * EPS * (candidate.nearDC ? candidate.distance : rate);
    if (!(Math.abs(bump) > 0 && Number.isFinite(bump))) return null;
    let result = null;
    for (let pass = 0; pass < 4; pass++) {
      // A small real offset keeps the factor away from the pole. Recenter at the
      // quotient if the initial Ritz value or either vector still needs polishing.
      const sr = re + bump, si = im;
      const op = factor(p, sr, si, options);
      inexact = 0;
      const floor = pairResolution / Math.abs(bump), magnitude = Math.hypot(sr, si);
      currentMagnitude = magnitude;
      for (let i = 0; i < n; i++) {
        rightFloor[i] = floor * (p.rowJ[i] + magnitude * p.rowM[i]);
        leftFloor[i] = floor * (p.colJ[i] + magnitude * p.colM[i]);
      }
      step(op);
      for (let it = 0; it < 3; it++) {
        next(x, xl, y, yl);
        next(w, wl, z, zl);
        p.storage.apply(x, rhs, xl);
        p.storage.applyT(w, dual, wl);
        step(op);
      }
      op.apply(x, kx, xl);
      pencilProduct(w, wl, kx, numerator, sum, innerIm);
      pencilProduct(w, wl, rhs, denominator, sum, innerIm);
      divide(numerator[0], numerator[1], denominator[0], denominator[1], ratio);
      const nextRe = sr - ratio[0], nextIm = si - ratio[1];
      // A multiplier can dominate the full coordinate norm. Check the
      // differentiated equations' storage image as well to resolve the mode.
      p.storage.apply(y, kx, yl);
      const right = Math.max(scaleResidual(x, xl, y, yl, ratio[0], ratio[1]),
        scaleResidual(rhs, null, kx, null, ratio[0], ratio[1], p.rowM));
      p.storage.applyT(z, kx, zl);
      const left = Math.max(scaleResidual(w, wl, z, zl, ratio[0], ratio[1]),
        scaleResidual(dual, null, kx, null, ratio[0], ratio[1], p.colM));
      const overlap = Math.hypot(denominator[0], denominator[1]);
      const massNorm = weightedNorm(rhs, p.rowM, true);
      const condition = weightedNorm(w, p.rowM, false) * massNorm / overlap;
      const defect = Math.hypot(ratio[0], ratio[1]) * (left + right + inexact);
      const error = Math.max(candidate.nearDC ? roundoff : 8 * EPS * rate, defect, Math.hypot(nextRe - re, nextIm - im)) * Math.max(1, condition);
      const tolerance = Math.min(options.tolerance, RITZ_RESOLUTION);
      const goal = candidate.nearDC ? Math.max(tolerance * rate, 8 * roundoff) : tolerance * rate;
      if (Number.isFinite(error) && condition < 1 / Math.sqrt(EPS) &&
          left <= tolerance && right <= tolerance && error <= goal) {
        // Since near-degenerate rates can be much closer than the requested tolerance,
        // keep the exact quotient and use a paired overlap for duplicate detection.
        const travel = Math.hypot(nextRe - candidate.re, nextIm - candidate.im);
        if ((wholeCluster || candidate.nearDC) && travel > 8 * candidate.locationError) return null;
        result = { re: nextRe, im: nextIm, error, residual: { left, right }, overlap, wholeCluster };
        break;
      }
      const move = Math.hypot(nextRe - candidate.re, nextIm - candidate.im);
      const movementFloor = candidate.nearDC ? 8 * roundoff : 32 * EPS * Math.hypot(candidate.shift.re, candidate.shift.im);
      if (!(move <= Math.max(1e-2 * rate, movementFloor))) break;
      re = nextRe; im = nextIm;
    }
    if (!result) return null;
    return { ...result, x, xl, w, wl, mass: rhs };
  }
  return (candidate) => {
    if (candidate.nearDC) return iterate(candidate, 0, 0);
    let first;
    const offsets = [1e-4, 1e-3, candidate.gap <= RITZ_RESOLUTION * Math.hypot(candidate.re, candidate.im) ? 1e-4 : 1e-2];
    for (let trial = 0; trial < offsets.length; trial++) {
      try {
        const result = iterate(candidate, offsets[trial], trial);
        if (result) return result;
      } catch (error) {
        first ??= error;
      }
    }
    if (first) throw first;
    return null;
  };
}

function profile(model, ws, x, low) {
  const L = model.layout, { grid } = model.spec;
  const slots = vector(L.n, true), lo = vector(L.n, true);
  let amplitude = 0;
  for (let r = 0; r < L.n; r++) {
    if (L.kind[r] === 'phi' || L.kind[r] === 'level') amplitude = Math.max(amplitude, Math.hypot(x.re[r], x.im[r]));
    slots.re[r] = x.re[r]; slots.im[r] = x.im[r]; lo.re[r] = low.re[r]; lo.im[r] = low.im[r];
  }
  const sum = new Float64Array(2);
  normalization(slots, lo, 1 / amplitude, sum);
  // φ, μ and c as the result reads them, and each store's change of amount (mode-shapes.js
  // slotReadouts; every drive held). yᵀMx sums y[row]·amount over the stores of rows below n, but for
  // a terminal held at its current, whose row stores its charge (its plate's, its boxes' Gauss
  // readbacks) and its held boxes' supplies (layout.js): leftProfiles keeps the whole Mx as storage.
  const { phi, mu, c, amounts } = slotReadouts(model, ws, slots, lo);
  return { x: Float64Array.from(grid.x), phi, mu, c, slots, lo, amounts };
}

function leftProfiles(model, p, cache) {
  const L = model.layout, n = L.n;
  let storage = p.storage;
  if (p.laws.length || p.islands.length) {
    cache.rawStoragePlan ??= compileOperator({ sizes: L.sizes, border: L.border, M: L.stencils.M }).storage();
    storage = cache.rawStoragePlan.bind({ M: p.values.M });
  }
  const amount = vector(n, true);
  const sum = new Float64Array(2), imag = new Float64Array(2), scale = new Float64Array(2);
  const overlap = new Float64Array(2), high = new Float64Array(2), low = new Float64Array(2);
  let border = n + p.islands.length;
  const laws = p.laws.map(({ row, local, w }) => ({
    row, equation: local ? row : border++,
    // (a terminal's charge in the combination, behind a held current: its row is the terminal's)
    // (w its nonzeros, [index, weight] pairs in index order: facts.js)
    support: w.filter(([, weight]) => weight).map(([s, weight]) => [weight, s < model.facts.ns ? model.facts.stretches.lists[s] : [model.layout.terminalSlot[s - model.facts.ns]].filter((x) => x >= 0)]),
  }));

  function lift(r, constrained) {
    const { w, wl } = r;
    const left = { re: w.re.slice(0, n), im: w.im.slice(0, n),
      lo: { re: wl.re.slice(0, n), im: wl.im.slice(0, n) }, constrained };
    function clear(row) {
      left.re[row] = left.im[row] = left.lo.re[row] = left.lo.im[row] = 0;
    }
    function add(row, weight, re, im, reLo, imLo) {
      sum[0] = left.re[row]; sum[1] = left.lo.re[row];
      imag[0] = left.im[row]; imag[1] = left.lo.im[row];
      addTerm(sum, weight, re, reLo);
      addTerm(imag, weight, im, imLo);
      save(row);
    }
    function save(row) {
      left.re[row] = sum[0] + sum[1]; left.lo.re[row] = sum[1] - (left.re[row] - sum[0]);
      left.im[row] = imag[0] + imag[1]; left.lo.im[row] = imag[1] - (left.im[row] - imag[0]);
    }
    p.islands.forEach(({ pin, rows }, i) => {
      clear(pin);
      for (const row of rows) add(row, 1, w.re[n + i], w.im[n + i], wl.re[n + i], wl.im[n + i]);
    });
    for (const { row } of laws) clear(row);
    for (const { equation, support } of constrained ? [] : laws) {
      // If a conservation vector c has cᵀJ = 0, its normalized law row
      // contributes η cᵀM. Add (η/λ)cᵀ to the physical left vector.
      divide(w.re[equation], w.im[equation], r.re, r.im, high);
      divide(wl.re[equation], wl.im[equation], r.re, r.im, low);
      for (const [weight, rows] of support) for (const i of rows) add(i, weight, high[0], high[1], low[0], low[1]);
    }
    pencilProduct(left, left.lo, amount, overlap, sum, imag);
    divide(1, 0, overlap[0], overlap[1], scale);
    if (!scale.every(Number.isFinite)) return null;
    for (let i = 0; i < n; i++) {
      sum[0] = sum[1] = imag[0] = imag[1] = 0;
      addTerm(sum, scale[0], left.re[i], left.lo.re[i]);
      addTerm(sum, -scale[1], left.im[i], left.lo.im[i]);
      addTerm(imag, scale[1], left.re[i], left.lo.re[i]);
      addTerm(imag, scale[0], left.im[i], left.lo.im[i]);
      save(i);
    }
    return [left.re, left.im, left.lo.re, left.lo.im].every(a => a.every(Number.isFinite)) ? left : null;
  }
  return (r, profile) => {
    storage.apply(profile.slots, amount, profile.lo);
    // (the mode's storage Mx on the physical rows, the pairing's other half: a held current's row's
    // is read nowhere else)
    profile.storage = { re: Float64Array.from(amount.re), im: Float64Array.from(amount.im) };
    if (!laws.length) return lift(r, false);
    if (Math.hypot(r.re, r.im) <= r.error) return lift(r, true);
    return lift(r, false) ?? lift(r, true);
  };
}

// At exact detailed balance the native continuity Jacobian is a sum of g·ννᵀ
// in electrochemical levels. On the constrained amount space, the linear map
// from amounts to levels is the free-energy Hessian: positive ideal storage
// energy plus the nonnegative energy of the Gauss solution, when every store is convex
// (a diffuse layer below its mesh condition isn't: storageInertia checks it, the caller
// below). Held voltages do no perturbation work and ties do no work. Thus all finite
// rates are real and nonpositive. At a numerical state use this projection only when each discarded
// off-affinity slope is at the roundoff scale of its channel's conductance.
// A coupled group (a Maxwell–Stefan segment's channels, eddy mixing's) is one process: its rates have
// slopes on each other's affinities, L_ab, and Onsager's reciprocity is a statement about the group,
// L symmetric and positive semidefinite, never each channel alone. So the channels are taken in
// clusters: a group's members, with every ungrouped channel that reads one of their affinities (a
// mixture's volume flow, adv@: its own affinity a member's, the same species across the same segment,
// its rate summed with the member's, or the still species', whose rate reads the members').
// Per cluster, G_ab = sign_b·∂r_a/∂x_b over its distinct affinities (r_a the rates sharing affinity a,
// x_b that affinity's input): its symmetric part positive semidefinite, its skew part within
// RECIPROCITY of √(G_aa·G_bb) (plus that rounding of the cluster's largest), every other slope within
// BALANCE_ROUNDOFF of the cluster's largest conductance. A lone channel is a cluster of one, the
// check as it always was. A slope on a velocity alone (a mixture's volume-averaged v, the closure's
// multiplier: no affinity, no work at v = 0) is outside G; its columns pair with the levels through
// the discrete Gibbs–Duhem residual, which only the closures' hidden constraints remove (storage-
// inertia.js), so with velocities the dissipation certificate decides, not this shortcut (passive,
// below). RECIPROCITY: the computed L of a Maxwell–Stefan group is symmetric to 1e-16–1e-15 of
// √(G_aa·G_bb) at rest (one elimination of a positive definite Laplacian, componentwise accurate:
// stefan.js), a planted Đ₊₋ ≠ Đ₋₊ 1.5 apart gives 0.2 (test/stability-dissipation.test.js).
export function balanceCheck(model, ws, tolerance = RECIPROCITY) {
  if (!model.native) return { ok: false, reason: 'not a native device' };
  const L = model.layout, keyOf = (x) => `${Array.from(x.form.slots)}|${Array.from(x.form.weights)}|${x.constant ?? 0}|${JSON.stringify(x.drive ?? [])}`;
  const multiplier = (x) => x.form.slots.length > 0 && (x.drive ?? []).length === 0 && Array.from(x.form.slots).every((s) => L.kind[s] === 'velocity');
  // (a light has no affinity: on, it drives the state, and there is no balance to check; off, it isn't there)
  const lamp = L.channels.find((c) => c.lamp >= 0 && c.law && ws.rate[c.index] !== 0);
  if (lamp) return { ok: false, reason: `${lamp.id} drives the state` };
  const channels = L.channels.filter((c) => c.law && c.carries === 'species' && !(c.lamp >= 0));
  // clusters: each group's members, joined by every ungrouped channel whose affinity, or any input, is
  // a member's affinity (a lone channel elsewhere is its own cluster, the check as before)
  const parent = channels.map((_, i) => i), find = (i) => (parent[i] === i ? i : (parent[i] = find(parent[i])));
  const join = (i, j) => { parent[find(i)] = find(j); };
  const groupOf = new Map(), affinityOf = new Map();
  channels.forEach((c, i) => {
    if (!c.group) return;
    if (groupOf.has(c.group)) join(i, groupOf.get(c.group)); else groupOf.set(c.group, i);
    affinityOf.set(keyOf(c.inputs[c.affinity.input]), i);
  });
  channels.forEach((c, i) => {
    if (c.group) return;
    for (const x of c.inputs) { const j = affinityOf.get(keyOf(x)); if (j !== undefined) join(i, j); }
  });
  const clusters = new Map();
  channels.forEach((c, i) => { const r = find(i); if (!clusters.has(r)) clusters.set(r, []); clusters.get(r).push(c); });
  let worst = 0, where = null;
  for (const list of clusters.values()) {
    // its affinities: each with its sign and the channels whose rate is along it (one ν between them)
    const index = new Map(), signs = [], nus = [];
    for (const c of list) {
      const k = keyOf(c.inputs[c.affinity.input]), nu = `${Array.from(c.rows ?? [])}|${Array.from(c.nu ?? [])}`;
      if (!index.has(k)) { index.set(k, signs.length); signs.push(c.affinity.sign); nus.push(nu); }
      else if (signs[index.get(k)] !== c.affinity.sign || nus[index.get(k)] !== nu) return { ok: false, reason: `${c.id} shares an affinity with another channel of its cluster but not its sign or stoichiometry` };
    }
    const m = signs.length, G = new Float64Array(m * m), other = [];
    for (const c of list) {
      const a = index.get(keyOf(c.inputs[c.affinity.input]));
      for (let k = 0; k < c.inputs.length; k++) {
        const slope = ws.slopes[c.offset + k], x = c.inputs[k], b = index.get(keyOf(x));
        if (b !== undefined) G[a * m + b] += slope * signs[b];
        else if (!multiplier(x)) other.push([c, slope]);
      }
    }
    let big = 0;
    for (let a = 0; a < m; a++) {
      if (!(G[a * m + a] >= 0)) return { ok: false, reason: `a conductance of ${list[0].id}'s cluster is negative (${G[a * m + a]})` };
      big = Math.max(big, G[a * m + a]);
    }
    for (const [c, slope] of other) if (!(Math.abs(slope) <= BALANCE_ROUNDOFF * big)) return { ok: false, reason: `${c.id} has a slope off its cluster's affinities (${slope.toExponential(3)}, its largest conductance ${big.toExponential(3)})` };
    // reciprocity, then the symmetric part's semidefiniteness (a Cholesky on its unit diagonal: a
    // pivot below −tolerance fails, one within it is a zero)
    const S = new Float64Array(m * m);
    for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) {
      const skew = Math.abs(G[a * m + b] - G[b * m + a]), scale = Math.sqrt(G[a * m + a] * G[b * m + b]) + EPS * big;
      if (a !== b && skew / scale > worst) { worst = skew / scale; where = list[0].group ?? list[0].id; }
      if (!(skew <= tolerance * scale)) return { ok: false, reason: `${list[0].group ?? list[0].id} isn't reciprocal: ∂r/∂A ${G[a * m + b].toExponential(6)} one way, ${G[b * m + a].toExponential(6)} the other, ${(skew / scale).toExponential(2)} of √(L_aa·L_bb) apart, past ${tolerance} (Onsager's L_ab = L_ba)`, worst, where };
      const d = Math.sqrt(G[a * m + a] * G[b * m + b]), sym = (G[a * m + b] + G[b * m + a]) / 2;
      // (beside a conductance that rounds to 0 a coupling must round to 0 too: else indefinite)
      if (!(d > EPS * big) && a !== b && !(Math.abs(sym) <= BALANCE_ROUNDOFF * big)) return { ok: false, reason: `${list[0].group ?? list[0].id}'s L isn't positive semidefinite (a coupling ${sym.toExponential(3)} beside a conductance of 0)`, worst, where };
      S[a * m + b] = d > EPS * big ? sym / d : a === b ? 1 : 0;
    }
    for (let j = 0; j < m; j++) {
      for (let k = 0; k < j; k++) S[j * m + j] -= S[j * m + k] * S[j * m + k];
      if (!(S[j * m + j] >= -tolerance)) return { ok: false, reason: `${list[0].group ?? list[0].id}'s L isn't positive semidefinite (a pivot ${S[j * m + j].toExponential(3)} of its unit diagonal)`, worst, where };
      const piv = S[j * m + j] > tolerance ? Math.sqrt(S[j * m + j]) : 0;
      for (let i = j + 1; i < m; i++) {
        for (let k = 0; k < j; k++) S[i * m + j] -= S[i * m + k] * S[j * m + k];
        if (!piv && !(Math.abs(S[i * m + j]) <= Math.sqrt(tolerance))) return { ok: false, reason: `${list[0].group ?? list[0].id}'s L isn't positive semidefinite (a coupling ${S[i * m + j].toExponential(3)} on a direction of no conductance)`, worst, where };
        S[i * m + j] = piv ? S[i * m + j] / piv : 0;
      }
    }
  }
  return { ok: true, worst, where };
}
function detailedBalance(model, ws) {
  return balanceCheck(model, ws).ok;
}

// A sealed liquid's compression ε (Σ v̄c = 1 + ε, features.js) costs no energy in this model. Where its
// ends exchange the species that take room unevenly (the solvent at one, a roomy cation at the other),
// the conserved amounts no longer pin it, and the storage form curves down along it: compress the
// liquid while the salt moves (−2δI·δS/N_S per box, the form's ideal part notwithstanding). Held at
// δε = 0 the form has no such direction; then the negative is the model's missing compressibility, not
// the liquid's thermodynamics (a liquid's bulk modulus would make it convex), and the result says so:
// in the certificate's reason and, past a verdict of 'stable', as a warning (stability.compression).
// With only a roomy ion exchanged and the solvent sealed, ε moves with that ion's total alone and the
// form stays convex (its share against the ion's own curvature is its volume fraction v̄c < 1).
const COMPRESSION = ', each along its liquid\'s compression ε (held at 0, the form has none): this model gives ε no energy, where a liquid\'s bulk modulus would make it convex, so it is the model\'s missing compressibility speaking, not the liquid\'s thermodynamics. Give the region an open end (a contact holding every species that takes room), or let what its ends exchange balance in volume';
function compressionNegative(model, ws, cache, storage, laws) {
  if (!storage?.ok || !storage.negative) return 0;
  const L = model.layout;
  // (a liquid's: a gas's 1 + ε is its pressure ratio, real thermodynamics)
  const liquid = model.spec.regions.some((reg, r) => L.slotOf.has(`compress@${r}`) && model.spec.materials[reg.material].ms?.closure.total === null);
  if (!liquid) return 0;
  const held = storageInertia(model, ws, cache, laws, { pin: ['compression'] });
  return held.ok && held.negative === 0 ? storage.negative : 0;
}

// The dissipation certificate, at any drive. For a finite mode (J + λM)v = 0 the algebraic rows
// give A v = 0, and pairing each storing row with its own slot gives v*(J v) + λ v*(M v) = 0 over
// those rows. On A's null space v*(M v) is the storage form Q, real (the store is a free energy's
// Hessian, and a Gauss row books the same charges its stores do: what storageInertia already rests
// on) and convex; so Re λ = −Re v*(J v)/Q(v) = −H(v)/Q(v), H the symmetric part of the pairing. With H
// − τQ positive definite there, Re λ ≤ −τ for every finite mode: no growing or neutral mode can hide
// from it, however incomplete the search. It's sufficient, not necessary: near detailed balance H is
// the dissipation and τ the slowest rate; a drive skews J, and a regenerative device (a thyristor
// near its folds) has a direction where H < 0 while every mode still decays. Native devices only (a
// record's store or rate law has no pairing known to be symmetric). rate: the largest τ on a grid of
// 2^(k/8) s⁻¹ that passed, searched down from above the rightmost verified rate.
function dissipation(model, ws, cache, storage, front, slowest, laws, balanced) {
  const early = (reason, extra = {}) => ({ ok: false, reason, ...extra });
  if (!model.native) return early('the dissipation form is defined for native devices: a record\'s store or rate law has no pairing known to be symmetric');
  if (!storage.ok) return early(`the store's convexity check didn't conclude: ${storage.reason}`);
  if (storage.negative) return early(`the stored amounts' free energy is not convex here (${storage.negative} direction${storage.negative > 1 ? 's' : ''})${storage.compression ? COMPRESSION : ''}`);
  const forms = dissipationForms(model, ws, cache, laws);
  // (a mixture's velocity whose closure reads a store a contact holds isn't pinned in the form: said
  // with whatever then fails, since it's the likely cause)
  const loose = forms.unpinned ?? [], free = loose.length ? `; the closure${loose.length > 1 ? 's' : ''} on ${loose.join(' and ')} pin${loose.length > 1 ? '' : 's'} no velocity in it: a species that takes room in ${loose.length > 1 ? 'those boxes' : 'that box'} is held by a contact, so what the box gains of it is the contact's supply, and the constraint its closure puts on the velocities reads the mode's rate itself, which this form can't hold` : '';
  const fail = (reason, extra = {}) => ({ ok: false, reason: reason + free, ...extra });
  // (each test less DISSIPATION_MARGIN·I in the form's scaled variables: definite by more than its
  // rounding. Only on a failure, the same form without it, to say which it was)
  const at = dissipationInertia(forms, 0, DISSIPATION_MARGIN, false);
  if (!at.ok) return fail(`the dissipation form's check didn't conclude: ${at.reason}`, { work: at.work ?? 0 });
  let work = at.work;
  if (at.nonpositive) {
    const bare = dissipationInertia(forms, 0);
    work += bare.work ?? 0;
    // (at detailed balance the form is the dissipation itself, never negative: a negative sign there is
    // rounding, though a zero, a direction that dissipates nothing, can be real)
    if (bare.ok && (!bare.nonpositive || balanced && bare.zero === 0)) return fail(`the dissipation form is definite only within its rounding: by less than ${DISSIPATION_MARGIN} of its scale, which rounding could fake (a slow rate beside a fast one, or a near-cancellation)`, { work });
    const split = bare.ok && bare.zero !== undefined, all = bare.ok ? bare.nonpositive : at.nonpositive;
    const neg = split ? bare.negative : undefined, nil = split ? bare.zero : undefined;
    const parts = split ? [neg && `${neg} direction${neg > 1 ? 's' : ''} where the drive's skew outweighs the dissipation`,
      nil && `${nil} where it is zero to within its rounding (nothing dissipates there, or too little to resolve beside the form's scale)`].filter(Boolean).join(' and ')
      : `${all} direction${all > 1 ? 's' : ''} where it isn't positive (negative or zero: the constraint rows are too nearly dependent to say which)`;
    // (a gate's state has no diagonal in H, so with a gate active nothing passes: say so. Pairing each
    // gate's row with its own state would give it one, its relaxation α + β dissipating, but HH at
    // rest still keeps a direction below zero for every weight per gate from 1e-9 to 1e6: sodium
    // activation is regenerative, as the thyristor is)
    const gated = forms.gates ? `; ${forms.gates} gate state${forms.gates > 1 ? 's' : ''} enter${forms.gates > 1 ? '' : 's'} it with no diagonal of ${forms.gates > 1 ? 'their' : 'its'} own (a gate's row isn't a store), so a device with an active gate never passes it` : '';
    return fail(`the dissipation form has ${parts}${gated}`, { nonpositive: all, ...(split && { negative: neg, zero: nil }), work });
  }
  const pass = (tau) => {
    const r = dissipationInertia(forms, tau, DISSIPATION_MARGIN, false);
    work += r.work ?? 0;
    return r.ok && r.nonpositive === 0;
  };
  // (on a grid of powers of two from above the rightmost verified rate, which bounds τ: the rate is the
  // grid's largest that passes, the same from any start above it, so it doesn't move with the list:
  // the fast-flowing salt's read 3.459, 3.201 or 3.427 s⁻¹ as the search's options changed its list)
  let hi = front && front.lambda.re < 0 ? -front.lambda.re : Number.isFinite(slowest) ? slowest : 0, lo = 0, steps = 0;
  if (hi > 0) { let p = 1; while (p < hi) p *= 2; while (p / 2 >= hi) p /= 2; hi = p; }
  for (let k = 0; k < 24 && hi > 0; k++, steps++) {
    if (pass(hi)) { lo = hi; break; }
    hi /= 2;
  }
  // (then between lo and 2·lo, geometrically: ×√2, ×2^¼, ×2^⅛)
  if (lo > 0) for (const factor of [Math.SQRT2, Math.sqrt(Math.SQRT2), Math.sqrt(Math.sqrt(Math.SQRT2))]) {
    steps++;
    if (pass(lo * factor)) lo *= factor;
  }
  return { ok: true, rate: lo, work, steps: steps + 1 };
}

// A converged prefix in the distance ordering of a shift. A Ritz value
// near a different verified rate is evidence for that location even when
// the back-transformed center lost digits. Stop before the first hole.
function convergedRadius(search, verified) {
  const { candidates, radius, converged } = search;
  if (!converged) return 0;
  let edge = 0;
  for (const c of candidates.slice().sort((a, b) => a.distance - b.distance)) {
    const match = verified.find(({ lambda, resolution }) =>
      Math.hypot(lambda.re - c.re, lambda.im - c.im) <= Math.max(8 * resolution, 2 * c.locationError));
    if (!match && c.ritz.defect > RITZ_RESOLUTION) break;
    const distance = match ? Math.hypot(match.lambda.re - c.shift.re, match.lambda.im - c.shift.im) : c.distance;
    edge = Math.max(edge, distance);
  }
  return Math.min(radius, edge);
}

function coveredRealInterval(disks, lo, hi) {
  const intervals = [];
  for (const d of disks) {
    const r = d.convergedRadius;
    if (!(r > Math.abs(d.shift.im))) continue;
    const half = Math.sqrt(r - Math.abs(d.shift.im)) * Math.sqrt(r + Math.abs(d.shift.im));
    const pad = 64 * EPS * Math.max(r, Math.abs(d.shift.re), Math.abs(lo), Math.abs(hi));
    intervals.push([d.shift.re - half - pad, d.shift.re + half + pad]);
  }
  for (const [a, b] of intervals.sort((a, b) => a[0] - b[0])) {
    if (a > lo) break;
    lo = Math.max(lo, b);
    if (lo >= hi) return true;
  }
  return false;
}

// At a large requested depth, or when a lone positive shift is anchored at
// DC, require the window closest to the tail to have reached it. Skip disks
// that cannot represent the tail even in an exact inverse projection.
function tailCovered(disks, tail) {
  let closest, distance = Infinity;
  for (const d of disks) {
    const here = Math.hypot(tail.lambda.re - d.shift.re, tail.lambda.im - d.shift.im);
    if (here < distance && here <= d.cutoffRadius) {
      closest = d;
      distance = here;
    }
  }
  return closest && distance <= closest.convergedRadius + tail.uncertainty.iteration;
}

function normalMass(out, mass, weights) {
  for (let i = 0; i < weights.length; i++) {
    out.re[i] = weights[i] ? mass.re[i] / weights[i] : 0;
    out.im[i] = weights[i] ? mass.im[i] / weights[i] : 0;
  }
  const n = norm(out);
  for (let i = 0; i < weights.length; i++) {
    out.re[i] /= n;
    out.im[i] /= n;
  }
}

// Orthogonalize only against modes at the same resolved rate. An independent
// storage direction at a repeated root is a second mode, even if its left
// vector overlaps the first.
function removeCopies(x, verified, re, im, error, inner) {
  for (let pass = 0; pass < 2; pass++) {
    for (const prev of verified) {
      const radius = Math.max(RITZ_RESOLUTION * Math.hypot(re, im), 8 * (prev.resolution + error));
      if (Math.hypot(prev.lambda.re - re, prev.lambda.im - im) > radius) continue;
      dot(prev.basis, x, inner, true);
      const [a, b] = inner;
      for (let i = 0; i < x.re.length; i++) {
        x.re[i] -= a * prev.basis.re[i] - b * prev.basis.im[i];
        x.im[i] -= b * prev.basis.re[i] + a * prev.basis.im[i];
      }
    }
  }
  return norm(x);
}

// (its refusals, warnings and throws in the definition's names: names.js)
export function stability(model, state, options) {
  try {
    // (the state's own drive variant: a terminal's kind travels with its state, carry.js)
    const at = atCall(model, state, {}, null);
    if (at.reason) return told(model?.spec, refusal(at.reason));
    ({ model, state } = at);
    const out = stabilityRun(model, state, options);
    // (what the model can't describe at the state it reads: conditions.js cautions)
    const read = state?.u instanceof Float64Array && state.modelKey === model.key;
    const warnings = read ? cautions(model, state.u, state.uLo, state.driveSample ?? model.driveSample(state.controls ?? {})) : [], slow = read && layeredModes(model, state, out.modes, warnings);
    return told(model?.spec, read ? { ...out, warnings: [...warnings, ...(slow ? [slow] : []), ...(out.warnings ?? [])] } : out);
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

// The modes a layer of charge the grid doesn't resolve slows (signal-layer.js): each layer's charge in the mode over the
// Σ δμ̄·δn the mode stores, over the rows that store (a gate's own state apart). The worst, said.
function layeredModes(model, state, modes, told) {
  if (!modes.length || !state.driveSample) return null;
  const L = model.layout, ws = evaluate(model, state.u, state.uLo, state.driveSample, workspace(model)), layers = signalLayers(model, ws), stores = (r) => L.kind[r] === 'level' || L.kind[r] === 'V';
  if (!layers.length) return null;
  let worst = null;
  for (const { lambda, profile: { slots, lo } } of modes) {
    const dot = (f, part, only = () => true) => { let v = 0; f.slots.forEach((r, k) => { if (only(r)) v += f.weights[k] * (slots[part][r] + lo[part][r]); }); return v; };
    let stored = 0;
    L.stencils.M.forEach(({ scatter, form }, j) => { stored += ws.coefM[j] * (dot(scatter, 're', stores) * dot(form, 're') + dot(scatter, 'im', stores) * dot(form, 'im')); });
    const e = signalError(layers, layers.map((layer) => layerCharge(layer, ws, slots, lo, -1).map((v) => FARADAY * v)), [model.RT * stored, 0]), size = Math.hypot(e.re, e.im);
    if (size > SIGNAL_ERROR && !(size <= worst?.size)) worst = { ...e, size, rate: lambda.re };
  }
  return worst && signalWarning(model, layers, worst, told, { what: `The mode at ${worst.rate.toPrecision(3)} per second reads`, reads: ['slow', 'fast'] });
}

export const STABILITY_KEYS = new Set([...Object.keys(DEFAULTS), 'shifts', 'block', 'dimension', 'purify', 'traceArnoldi']);
function stabilityRun(model, state, options = {}) {
  const unknown = optionsProblem('stability', options, STABILITY_KEYS);
  if (unknown) return { ok: false, verdict: 'undecided', modes: [], reason: unknown };
  if (!model || typeof model !== 'object') return refusal('a compiled model is required');
  // (a diffuse layer below its mesh condition is no passive store: its modes would be the mesh's)
  const why = state?.u && outside(model, state.u, state.uLo, state.driveSample ?? model.driveSample(state.controls ?? {}));
  if (why) return refusal(why.why, why.fault);
  let cache = pencilCache.get(model);
  if (!cache) pencilCache.set(model, cache = {});
  // A record's callback can enter stability again. It gets an independent
  // plan while the outer invocation still owns its bound operators.
  if (cache.busy) cache = {};
  cache.busy = true;
  try {
    const deepens = options.dimension === undefined;
    let r = runStability(model, state, options, cache, deepens);
    // a list the converged windows don't cover, with the basis left to the default: search again with
    // it doubled, to 128, until they do (diagnostics.coverageRetries); else that refusal stands
    let retries = 0;
    while (deepens && !r.ok && r.window?.uncovered && r.diagnostics?.dimension < Math.min(128, r.diagnostics.rankBound ?? 128)) {
      const again = runStability(model, state, { ...options, dimension: Math.min(128, 2 * r.diagnostics.dimension) }, cache, deepens);
      retries++;
      if (!again.diagnostics) break;
      r = again;
    }
    if (retries) r.diagnostics.coverageRetries = retries;
    return r;
  } finally {
    cache.busy = false;
  }
}

// (deepens: the caller searches again, its basis doubled, where the list isn't covered; the count waits for the last)
function runStability(model, state, options, cache, deepens) {
  const opts = { ...DEFAULTS, ...options };
  if (!Number.isSafeInteger(opts.modes) || opts.modes < 1 || opts.modes > 64) return refusal('modes must be an integer in [1, 64]');
  if (!(opts.tolerance > 0 && opts.tolerance <= 1e-2)) return refusal('tolerance must be in (0, 0.01]');
  for (const key of ['stateRtol', 'stateAtolRT']) if (!(opts[key] >= 0 && opts[key] <= 1e-6)) return refusal(`${key} must be in [0, 1e-6]`);
  if (!(opts.islandRatio > 0 && opts.islandRatio < 1)) return refusal('islandRatio must be in (0, 1)');
  if (!Number.isSafeInteger(opts.maxExchanges) || opts.maxExchanges < 0) return refusal('maxExchanges must be a nonnegative integer');
  if (typeof opts.contour !== 'boolean') return refusal('contour must be true or false');
  if (!Number.isSafeInteger(opts.contourBudget) || opts.contourBudget < 1) return refusal('contourBudget must be a positive integer');
  if (opts.dimension !== undefined && (!Number.isSafeInteger(opts.dimension) || opts.dimension < 2 || opts.dimension > 128)) {
    return refusal('dimension must be an integer in [2, 128]');
  }
  let p, ws;
  try {
    const linear = steadyLinearization(model, state, opts);
    if (linear.reason) return refusal(linear.reason, { kind: 'unsteady' });
    ws = linear.ws;
    p = pencil(model, ws, linear.drive, opts, cache);
  } catch (error) {
    return refusal(`cannot prepare the pencil: ${error.message}`, FAILED);
  }
  const defaultRates = p.fastest > 0 ? [0, 1e-3 * p.slowest, Math.sqrt(p.slowest) * Math.sqrt(p.fastest)] : [0];
  if (opts.shifts !== undefined && !(Array.isArray(opts.shifts) || ArrayBuffer.isView(opts.shifts))) return refusal('shifts must be a list');
  const shifts = Array.from(opts.shifts ?? [...new Set(defaultRates)], (s) => typeof s === 'number' ? { re: s, im: 0 } : { re: s?.re, im: s?.im });
  if (!shifts.length || shifts.some((s) => !Number.isFinite(s?.re) || !Number.isFinite(s?.im))) {
    return refusal('shifts must be a nonempty list of finite rates (numbers or {re, im}, in s⁻¹)');
  }
  // A single rate to the right of DC can find individual modes while missing
  // a slower branch entirely. Anchor the real native search at DC as well.
  const anchored = model.native && shifts.length === 1 && shifts[0].im === 0 && shifts[0].re > 0;
  if (anchored) shifts.unshift({ re: 0, im: 0 });
  // (detailed balance decides only with a convex store: the storage form's inertia, storage-inertia.js)
  const balanced = detailedBalance(model, ws);
  // (a sealed liquid's compression ε, a border unknown, is free on the algebraic rows alone, and there
  // the store curves down, ε traded against salt: its conserved amounts pin it, and a nonzero mode
  // keeps them. Elsewhere the form is taken without them: they would only remove zeros)
  const storeLaws = model.layout.border > 0 ? p.laws : [];
  // (a mixture's velocities pair with the levels through the discrete Gibbs–Duhem residual, symmetric
  // only on the closures' hidden constraints, which the dissipation form keeps and this shortcut
  // doesn't: there the certificate decides, balanceCheck above)
  const shortcut = balanced && !model.layout.kind.includes('velocity');
  const storage = shortcut ? storageInertia(model, ws, cache, storeLaws) : undefined;
  const passive = shortcut && storage.ok && storage.negative === 0;
  const diagnostics = { steps: 0, detailedBalance: balanced, ...(storage && { storage }), rankBound: p.rankBound, deflation: p.laws.map((l) => l.w.map(([s, x]) => [s, x])),
    islands: p.islands.map(({ pin, rows }) => ({ pin: model.layout.keys[pin], rows: rows.length })), rejected: [] };
  const window = { disks: [], complete: false, rightmost: false };
  if (!p.rankBound) {
    try {
      factor(p, 0, 0, opts);
      window.complete = window.rightmost = window.modesResolved = true;
      if (opts.contour) {
        diagnostics.contour = nominalCount(model, p, opts);
        const verdict = assessContour('stable', diagnostics.contour, { growing: 0, completeDecay: true });
        if (verdict === null) return { ...refusal(diagnostics.contour.reason, FAILED), window, diagnostics };
      }
      return { ok: true, verdict: 'stable', modes: [], window, diagnostics };
    } catch (error) {
      return { ...refusal(error.message, FAILED), window, diagnostics };
    }
  }
  opts.dimension = Math.min(p.rankBound, opts.dimension ?? Math.min(128, Math.max(model.native || opts.shifts ? 24 : 80, 2 * opts.modes + 8)));
  diagnostics.dimension = opts.dimension;
  opts.block = opts.modes > 1 && (!model.native || model.spec.species.filter((sp) => sp.z === 0).length > 1);
  const all = [], searches = [];
  // DC can be singular because it is a pole, or because an algebraic solve
  // stalls on the zero mass term. Retry on a nearby positive storage shift.
  // Record the displacement so a successful distant shift cannot hide this gap.
  for (const shift of shifts) {
    if (window.disks.some(d => d.requestedShift && d.shift.re === shift.re && d.shift.im === shift.im)) continue;
    let q, actual = shift, initialFailure;
    try {
      q = search(p, shift, opts, diagnostics);
    } catch (error) {
      initialFailure = error.message;
      if (shift.re === 0 && shift.im === 0 && Number.isFinite(p.slowest)) {
        for (const scale of [1e-8, 1e-6, 1e-4, 1e-3]) {
          actual = { re: scale * p.slowest, im: 0 };
          if (actual.re === 0) continue;
          try {
            q = search(p, actual, opts, diagnostics, true);
            break;
          } catch { /* try the next nearby shift */ }
        }
      }
    }
    if (!q) {
      window.disks.push({ shift, convergedRadius: 0, reason: initialFailure });
      continue;
    }
    const candidateRadius = q.candidates.reduce((r, c) => Math.max(r, c.distance), 0);
    const disk = { shift: actual, cutoffRadius: q.radius, candidateRadius, converged: q.converged, convergedRadius: 0,
      ...(initialFailure && { requestedShift: shift, initialFailure }) };
    window.disks.push(disk);
    searches.push({ disk, ...q });
    all.push(...q.candidates);
  }
  all.sort((a, b) => b.re - a.re || b.im - a.im);
  const modes = [], verified = [], refine = refiner(p, opts), cross = new Float64Array(2);
  let leftFor;
  const projection = vector(p.plan.size, true), errorAt = stabilityError(model, state, p, ws,
    // (one attempt at the default budget, not factorPencil's ladder: a DC pencil that is singular, a
    // reverse diode held at its current, has the radius fall back to errorBound, and the ladder's
    // budgets cost it 33 factorizations)
    () => p.plan.bind({ ...p.values, b: 0 }).factor({ probe: true, maxExchanges: opts.maxExchanges }));
  diagnostics.refinements = diagnostics.duplicateRitz = 0;
  const requested = Math.min(opts.modes, p.rankBound), scanAll = p.rankBound <= opts.dimension;
  for (const candidate of all) {
    const cutoff = modes.at(-1);
    if (!scanAll && modes.length >= requested && candidate.re < 0 &&
        candidate.re + opts.tolerance * Math.hypot(candidate.re, candidate.im) < cutoff.lambda.re - cutoff.uncertainty.iteration) break;
    // A close Ritz center and the same storage direction are both needed
    // to skip polishing a candidate already found at another shift.
    if (verified.some(m => Math.hypot(m.lambda.re - candidate.re, m.lambda.im - candidate.im) <=
      8 * (m.resolution + candidate.locationError))) {
      candidate.qr.lift(candidate.ritz, projection);
      if (removeCopies(projection, verified, candidate.re, candidate.im, candidate.locationError, cross) < 1e-4) {
        diagnostics.duplicateRitz++;
        continue;
      }
    }
    let r, failure;
    try {
      diagnostics.refinements++;
      r = refine(candidate);
    } catch (error) {
      failure = error.message;
    }
    if (!r) {
      diagnostics.rejected.push({ re: candidate.re, im: candidate.im, shift: candidate.shift,
        defect: candidate.ritz.defect, locationError: candidate.locationError, nearDC: candidate.nearDC,
        reason: failure ?? 'the two-sided inverse iteration did not resolve this Ritz value' });
      continue;
    }
    normalMass(projection, r.mass, p.rowM);
    const independent = removeCopies(projection, verified, r.re, r.im, r.error, cross);
    if (!(independent > 1e-2)) continue;
    const lambda = { re: r.re, im: r.im };
    const uncertainty = errorAt(r);
    const error = uncertainty.iteration + uncertainty.entries + uncertainty.state;
    // (with the entries' cancellation kept, the bars the count at a driven terminal is held to)
    const tight = uncertainty.iteration + uncertainty.coefficients + uncertainty.state;
    const right = profile(model, ws, r.x, r.xl);
    leftFor ??= leftProfiles(model, p, cache);
    const mode = { lambda, error, uncertainty, residual: r.residual, profile: right, left: leftFor(r, right),
      ...(r.wholeCluster && { cluster: true }) };
    verified.push({ lambda, error, tight, resolution: r.error, basis: {
      re: projection.re.map(v => v / independent), im: projection.im.map(v => v / independent),
    } });
    modes.push(mode);
    modes.sort((a, b) => b.lambda.re - a.lambda.re || b.lambda.im - a.lambda.im);
    if (modes.length > opts.modes) modes.pop();
  }
  const unstable = modes.some(({ lambda, error }) => lambda.re > 10 * error);
  const leadingCutoff = modes.at(-1);
  const unresolved = diagnostics.rejected.find(({ re, im, locationError, nearDC }) =>
    (nearDC || locationError <= RITZ_RESOLUTION * Math.hypot(re, im)) && (!leadingCutoff || re >= leadingCutoff.lambda.re - leadingCutoff.uncertainty.iteration) &&
    !verified.some((m) => Math.hypot(m.lambda.re - re, m.lambda.im - im) <=
      8 * m.resolution + (nearDC ? locationError : 64 * EPS * Math.hypot(re, im))));
  const balanceConflict = passive && verified.some(({ lambda, error }) =>
    lambda.re > 10 * error || Math.abs(lambda.im) > 10 * error);
  for (const q of searches) q.disk.convergedRadius = convergedRadius(q, verified);
  const noLeadingReject = modes.length >= requested && !unresolved && !balanceConflict;
  const damped = verified.every(({ lambda, error }) => lambda.re < -10 * error);
  // The upper rank bound counts multiplicity. For a completed list require centers
  // with disjoint estimated disks, so a numerical copy of a repeated root cannot
  // stand in for a missing root.
  window.complete = noLeadingReject && verified.length === p.rankBound && verified.every((a, i) =>
    verified.slice(i + 1).every(b => Math.hypot(a.lambda.re - b.lambda.re, a.lambda.im - b.lambda.im) > a.resolution + b.resolution));
  for (const m of modes) m.multiplicityResolved = window.complete;
  const front = modes[0], last = modes.at(-1);
  const lostDC = window.disks.some(d => (d.shift.re === 0 && d.shift.im === 0 && d.reason) ||
    (d.requestedShift && d.convergedRadius + 64 * EPS * d.shift.re < d.shift.re)) || !!unresolved?.nearDC;
  const covered = last && !lostDC && coveredRealInterval(window.disks, Math.min(last.lambda.re, 0), Math.max(front.lambda.re, 0));
  // Real-axis coverage cannot establish completeness, even for passive pencils.
  window.rightmost = window.complete;
  const narrow = opts.dimension < requested + 4 && !scanAll;
  const onlyDC = shifts.length === 1 && shifts[0].re === 0 && shifts[0].im === 0;
  const dcGap = onlyDC && !model.native &&
    (!scanAll || p.fastest > 100 * window.disks[0].convergedRadius);
  const deep = requested > 16;
  const unverifiedInterior = deep && last && diagnostics.rejected.some(q => {
    const rate = Math.hypot(q.re, q.im);
    const d = window.disks.find(d => d.shift === q.shift);
    return q.locationError <= 0.01 * rate && q.re - q.locationError > last.lambda.re &&
      Math.hypot(q.re - q.shift.re, q.im - q.shift.im) <= d.convergedRadius &&
      !verified.some(m => Math.hypot(m.lambda.re - q.re, m.lambda.im - q.im) <= q.locationError + m.resolution);
  });
  const cluster = last && (diagnostics.rejected.find(({ re, im, locationError }) =>
    locationError <= 1e-3 * Math.hypot(re, im) &&
    re - locationError > last.lambda.re + 0.05 * Math.hypot(re, im) &&
    !verified.some(m => Math.hypot(m.lambda.re - re, m.lambda.im - im) <= RITZ_RESOLUTION * Math.hypot(re, im))) ??
    modes.find((m, i) => i > 0 && Math.hypot(m.lambda.re - modes[i - 1].lambda.re, m.lambda.im - modes[i - 1].lambda.im)
      < RITZ_RESOLUTION * Math.hypot(m.lambda.re, m.lambda.im) &&
      m.lambda.re > 0 && last.lambda.re < 0)?.lambda);
  const tight = unresolved && diagnostics.rejected.some(q => q !== unresolved &&
    Math.hypot(q.re - unresolved.re, q.im - unresolved.im) <= RITZ_RESOLUTION * Math.hypot(q.re, q.im));
  if (cluster || tight) {
    const q = cluster ?? unresolved;
    window.cluster = { re: q.re, im: q.im };
  }
  // A list reaching past every converged window may have a hole: a mode the Krylov space never
  // split from a near neighbour (the charged well at held current: two modes 133 s⁻¹ apart at
  // −5.67e6, the inverse map's values 4e-12 apart against its 6e-4 spread; −5670494.81 and
  // −5771544.12 returned, −5670361.59 between them missed, with modes: 6 and a basis of 24). Any
  // list of more than one mode, not only a deep one.
  const tailGap = last && requested > 1 && (!covered || (deep || anchored) && !tailCovered(window.disks, last));
  if (tailGap && !covered) window.uncovered = true;
  const gap = !window.complete && (lostDC || requested > 1 && (narrow || dcGap || cluster || tailGap || unverifiedInterior));
  window.leadingCovered = !!covered && !gap && !unresolved;
  const resolved = noLeadingReject && !gap;
  let verdict = unstable && !balanceConflict ? 'unstable' : resolved && (window.complete || passive) && damped ? 'stable' : 'undecided';
  window.modesResolved = resolved;
  if (!resolved) window.modeReason = balanceConflict ? 'a verified mode conflicts with the numerical detailed-balance certificate'
    : (tight || gap && cluster) ? 'a cluster could not be split before a faster mode. Try fewer modes or a shift near the cluster.'
    : gap && !onlyDC ? 'the converged windows do not cover the requested leading list. Try a larger dimension or shifts on additional rate scales.'
    : lostDC ? 'the requested DC window could not be verified. Omit shifts to use the default multiscale search.'
    : unresolved ? `could not verify a candidate in the leading window: ${unresolved.reason}`
    : onlyDC ? 'the DC search did not resolve the requested leading modes. Omit shifts to use the default multiscale search.'
    : `${window.disks.find((d) => d.reason)?.reason ?? 'the shifted search did not resolve the requested leading modes'}. Try a larger dimension, fewer modes or shifts on additional rate scales.`;
  // (when neither the count nor detailed balance decided: the dissipation certificate, which also
  // checks a verified growing mode, the two contradicting each other being a refusal)
  let dissipative = false;
  if (verdict !== 'stable' && model.native) {
    let st = storage ?? storageInertia(model, ws, cache, storeLaws);
    const squeezed = compressionNegative(model, ws, cache, st, storeLaws);
    if (squeezed) st = { ...st, compression: squeezed };
    diagnostics.storage = st;
    const d = diagnostics.dissipation = dissipation(model, ws, cache, st, modes[0], p.slowest, p.laws, balanced);
    if (d.ok) {
      const conflict = verified.find(({ lambda, error }) => lambda.re - 10 * error > -d.rate);
      if (conflict) {
        d.conflict = conflict.lambda;
        return { ...refusal(`a verified mode at ${conflict.lambda.re.toExponential(6)} s⁻¹ contradicts the dissipation certificate (every mode decaying at least ${d.rate.toExponential(3)} s⁻¹)`, FAILED), modes, window, diagnostics };
      }
      dissipative = true;
      verdict = 'stable';
    }
  }
  const evidence = { growing: verified.filter(({ lambda, error }) => lambda.re > 10 * error).length,
    completeDecay: window.complete && damped, passive: passive || dissipative, balanceConflict,
    axisUncertain: verified.some(({ lambda, error }) => Math.abs(lambda.re) <= 10 * error) };
  // (and where a terminal is driven, behind a resistance or at a current: the device with that terminal held, and
  // the count of what its drive lets grow, stability-nyquist.js)
  const waits = deepens && !opts.contour && window.uncovered && !resolved && opts.dimension < Math.min(128, p.rankBound);
  let counted = null;
  if (verdict === 'undecided' && !waits && model.native && model.layout.terminalSlot.some((s) => s >= 0) && diagnostics.storage.ok && !diagnostics.storage.negative) {
    const n = diagnostics.nyquist = nyquistCount(model, p, ws, cache, { errorAt, budget: NYQUIST_BUDGET, maxExchanges: opts.maxExchanges });
    verdict = assessContour(verdict, n, { ...evidence, axisUncertain: verified.some(({ lambda, tight }) => !(Math.abs(lambda.re) > 10 * tight)) });
    if (verdict === null) return { ...refusal(n.reason, FAILED), modes, window, diagnostics };
    if (verdict !== 'undecided') { counted = n; evidence.exactly = n.unstable; }
  }
  if (opts.contour) {
    diagnostics.contour = nominalCount(model, p, opts);
    verdict = assessContour(verdict, diagnostics.contour, evidence);
    if (verdict === null) return { ...refusal(diagnostics.contour.reason, FAILED), modes, window, diagnostics };
  }
  // (with detailed balance but no convex store, say why the shortcut didn't decide)
  const unconvex = !(shortcut && !passive && verdict === 'undecided') ? undefined : storage.ok
    ? `the stored amounts' free energy is not convex at this state (${storage.negative} direction${storage.negative > 1 ? 's' : ''} where it curves down), so detailed balance doesn't decide and the search found no growing mode`
    : `detailed balance decides only with a convex store, and its check didn't conclude: ${storage.reason}`;
  const decided = verdict !== 'undecided';
  const byCount = counted && `with '${counted.terminal}' held at its voltage every mode decays (the dissipation certificate), and the count of modes that grow ${counted.behind ? 'behind its resistance' : 'at its current'} is ${counted.unstable}, by Nyquist's criterion, every frequency covered`;
  let reason = counted && decided ? `${byCount}${resolved ? '' : `. Mode search: ${window.modeReason}`}`
    : resolved && decided && (window.rightmost || opts.contour || dissipative) ? undefined
    : (opts.contour || dissipative) && decided ? `the verdict is ${verdict}. Mode search: ${window.modeReason}`
    : (diagnostics.contour?.reason && `the contour count ran and couldn't say: ${diagnostics.contour.reason}`) ?? window.modeReason ?? unconvex ?? (!window.rightmost
      ? 'the bounded search may miss modes farther right. Try a larger dimension or shifts on additional rate scales.'
      : 'the rightmost sign is unresolved within its reported error');
  // (undecided: each certificate tried and why it failed, and what's left to try)
  if (!decided) {
    const d = diagnostics.dissipation, tried = [];
    if (!window.complete) tried.push(`the mode count is incomplete (${verified.length} of at most ${p.rankBound} finite modes verified${p.rankBound > 128 ? '; counting them all would take a basis that size, past the 128 a search holds' : ''})`);
    if (d && !d.ok) tried.push(`the dissipation certificate failed: ${d.reason}`);
    const n = diagnostics.nyquist;
    if (n?.reason) tried.push(`counting what grows at '${n.terminal}' failed: ${n.reason}`);
    if (!opts.contour) tried.push('contour: true would count the growing modes directly');
    if (tried.length) reason = `${reason.replace(/\.$/, '')}. Not decided: ${tried.join('; ')}.`;
  }
  // (a verdict other than 'stable' beside a store that curves down only along a liquid's compression:
  // what the model can't describe, a warning in the verbs' one form)
  const squeezedBy = verdict !== 'stable' && diagnostics.storage?.compression ? model.spec.regions.findIndex((_, r) => model.layout.slotOf.has(`compress@${r}`)) : -1;
  const warnings = squeezedBy < 0 ? [] : [{ code: 'stability.compression', where: `region:${squeezedBy}`, message: `The verdict '${verdict}' may come from the model, not the liquid: region:${squeezedBy} is closed, and how hard its liquid is to squeeze is left out.`, fix: `Give region:${squeezedBy} a contact holding every species that takes room.`, detail: `region:${squeezedBy}: the verdict is ${verdict}, and the stored amounts' free energy curves down in ${diagnostics.storage.compression} direction${diagnostics.storage.compression > 1 ? 's' : ''}${COMPRESSION}` }];
  return { ok: resolved || (opts.contour || dissipative || counted !== null) && decided, modes, verdict, window, diagnostics, ...(reason && { reason, fault: { kind: !decided ? 'undecided' : counted && resolved ? 'counted' : 'modes', ...(counted && { terminal: counted.terminal, behind: counted.behind, growing: counted.unstable }), verdict, contour: !!opts.contour, asked: opts.modes, resolved } }), ...(warnings.length && { warnings }) };
}
