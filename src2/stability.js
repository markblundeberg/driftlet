// Finite modes of −J v = λ M v at a Newton-certified state with frozen held voltages.
// stability(model, state, { modes = 4, shifts, dimension, tolerance = 1e-6, ... })
// returns { ok, modes, verdict, window, diagnostics, reason? }. Each mode has lambda
// ({re, im}, s⁻¹), error (estimated numerical resolution in s⁻¹), the left and right
// resolvent residuals, and a profile. A complex conjugate pair occupies two slots.
// The error bars are local residual estimates for the discrete pencil at this state.
// A nonnormal pencil can have larger errors, especially near a multiple root.
//
// Laws replace independent balance rows by wᵀM v = 0, using the exact null space of
// the facts' incidence B. Islands use the same row transformation as impedance.
// The Arnoldi vector is a (scaled) storage right-hand side, so its action is
// T = M K⁻¹ with K = J + σ M. Starting with two applications discards the nilpotent
// part for the slice's index-1 and index-2 faces. Zero Ritz values are outside the
// search, and every candidate is lifted and checked on the pencil from both sides.
// The result's window lists the shifts used, their Ritz radius cutoffs, and whether
// the finite spectrum is accounted for. The radius only describes the resolvable
// range of the inverse map. A finite verified growing mode can decide the verdict on
// its own. 'stable' needs a complete search or native exact detailed balance, and
// the returned modes' real parts must be negative by ten times their resolution.
// A shift is a real number or {re, im} in s⁻¹. Defaults use zero and two scales
// from the continuity rows. dimension bounds the basis per shift (at most 128).
// islands, islandRatio and maxExchanges control the shared island/factor policy.
// traceArnoldi is an internal observation hook around the warmed iteration loop.
import { compileOperator } from './operator.js';
import { lawsOf } from './steady.js';
import { stateFacts } from './facts.js';
import { factorPencil, islandBorder, islandsOf, steadyLinearization } from './linear-analysis.js';
import { arnoldi, dot, norm, vector } from './kernels/arnoldi.js';
import { pairResolution } from './row-floor.js';
import { addTerm } from './kernels/sum.js';

const EPS = Number.EPSILON;
const DEFAULTS = {
  modes: 4, tolerance: 1e-6, stateRtol: 1e-11, stateAtolRT: 1e-13,
  islands: true, islandRatio: 1e-8, maxExchanges: 4,
};
const refusal = (reason) => ({ ok: false, verdict: 'undecided', modes: [], reason: `stability: ${reason}` });

function pencil(model, ws, drive, options) {
  const L = model.layout, D = model.facts;
  const laws = lawsOf(model, drive, stateFacts(L, D, ws).amounts, ws.amount);
  const lawRows = new Set(laws.map((law) => law.row));
  const islands = options.islands ? islandsOf(L, ws, lawRows, options.islandRatio) : [];
  const { transform, pins } = islandBorder(L.n, 0, islands);
  const transformed = (list) => islands.length ? list.map((st) => ({ ...st, scatter: transform(st.scatter) })) : list;
  const J = transformed(L.stencils.J), M = transformed(L.stencils.M);
  const lawCoef = [];
  const lawStencils = laws.map((law) => ({
    row: law.row, local: law.local,
    forms: law.terms.flatMap(({ store, weight }) => store.inputs.map((input, k) => {
      lawCoef.push(weight * ws.slopes[store.offset + k]);
      return input.form;
    })),
  }));
  const plan = compileOperator({ sizes: L.sizes, border: islands.length, J, M, fixed: pins, laws: lawStencils });
  const storage = plan.storage().bind({ M: ws.coefM });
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
  return { plan, storage, values, laws, islands, rowJ, rowM, colJ, colM, fastest, slowest, rankBound };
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

function search(p, shift, options, diagnostics) {
  const n = p.plan.size, complex = shift.im !== 0;
  const op = factor(p, shift.re, shift.im, options);
  const rhs = vector(n, complex), x = vector(n, complex), low = vector(n, complex);
  const work = vector(n, complex), opts = { rtol: 1e-11, xtol: 1e-11, lo: low, report: {}, allowRefactor: false };
  const { rowM } = p;
  // u = D·M v (D divides by each mass row's coefficient scale), so a carrier
  // with a small population can have equal weight in the search.
  function apply(v, out) {
    for (let i = 0; i < n; i++) {
      rhs.re[i] = rowM[i] * v.re[i];
      if (complex) rhs.im[i] = rowM[i] * v.im[i];
    }
    const report = op.solve(rhs, x, opts);
    if (!report.ok) throw new Error(`shift-invert solve ${report.reason} (backward ${report.backward.toExponential(2)})`);
    p.storage.apply(x, out, low);
    for (let i = 0; i < n; i++) {
      const size = rowM[i];
      if (size === 0) continue;
      out.re[i] /= size;
      if (complex) out.im[i] /= size;
    }
  }
  function prepare(out) {
    seeded(x);
    p.storage.apply(x, work);
    for (let i = 0; i < n; i++) if (rowM[i] !== 0) work.re[i] /= rowM[i];
    // M already removes one member of each infinite Jordan chain. Two more
    // applications also keep any roundoff in the algebraic seed out of the basis.
    apply(work, out);
    apply(out, work);
    out.re.set(work.re);
    if (complex) out.im.set(work.im);
  }
  const qr = arnoldi(n, options.dimension, complex, prepare, apply, options.traceArnoldi);
  diagnostics.steps += qr.steps;
  const candidates = [], inv = new Float64Array(2);
  const radius = 1 / (qr.scale * Math.sqrt(EPS));
  for (const ritz of qr.eigs) {
    if (!(Math.hypot(ritz.re, ritz.im) > Math.sqrt(EPS))) continue;
    divide(1 / qr.scale, 0, ritz.re, ritz.im, inv);
    const re = shift.re - inv[0], im = shift.im - inv[1];
    if (!Number.isFinite(Math.hypot(re, im))) continue;
    candidates.push({ re, im, ritz, qr, shift, gap: Infinity });
  }
  for (const a of candidates) for (const b of candidates) {
    const gap = Math.hypot(a.re - b.re, a.im - b.im);
    if (a !== b && gap > 8 * EPS * Math.hypot(a.re, a.im)) a.gap = Math.min(a.gap, gap);
  }
  return { candidates, radius, converged: qr.converged };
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
  function step(op) {
    const forward = op.solve(rhs, y, ro);
    if (!forward.ok) throw new Error(`right iteration ${forward.reason} (backward ${forward.backward.toExponential(2)})`);
    const left = op.solveT(dual, z, le);
    if (!left.ok) throw new Error(`left iteration ${left.reason} (backward ${left.backward.toExponential(2)})`);
  }
  function next(out, low, hi, lo) {
    const mag = norm(hi);
    if (!(mag > 0 && Number.isFinite(mag))) throw new Error('inverse iteration has no finite vector');
    out.re.set(hi.re); out.im.set(hi.im); low.re.set(lo.re); low.im.set(lo.im);
    normalization(out, low, 1 / mag, sum);
  }
  return (candidate) => {
    candidate.qr.lift(candidate.ritz, rhs);
    for (let i = 0; i < n; i++) { rhs.re[i] *= p.rowM[i]; rhs.im[i] *= p.rowM[i]; }
    seeded(dual, 483);
    let { re, im } = candidate;
    const rate = Math.hypot(re, im) || EPS * (Number.isFinite(p.slowest) ? p.slowest : p.fastest);
    const bump = Math.max(16 * EPS * rate, Math.min(rate * 1e-4, candidate.gap * 0.01));
    if (!(rate > 0 && Number.isFinite(rate))) return null;
    let result = null;
    for (let pass = 0; pass < 4; pass++) {
      // A small real offset keeps the factor away from the pole. Recenter at the
      // quotient if the initial Ritz value or either vector still needs polishing.
      const sr = re + bump, si = im;
      const op = factor(p, sr, si, options);
      const floor = pairResolution / bump, magnitude = Math.hypot(sr, si);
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
      const defect = Math.hypot(ratio[0], ratio[1]) * (left + right);
      const error = Math.max(8 * EPS * rate, defect, Math.hypot(nextRe - re, nextIm - im)) * Math.max(1, condition);
      const goal = options.tolerance * rate;
      if (Number.isFinite(error) && condition < 1 / Math.sqrt(EPS) &&
          left <= options.tolerance && right <= options.tolerance && error <= goal) {
        // Since near-degenerate rates can be much closer than the requested tolerance,
        // keep the exact quotient and use a paired overlap for duplicate detection.
        result = { re: nextRe, im: nextIm, error, residual: { left, right }, overlap };
        break;
      }
      const move = Math.hypot(nextRe - candidate.re, nextIm - candidate.im);
      if (!(move <= Math.max(1e-2 * rate, 32 * EPS * Math.hypot(candidate.shift.re, candidate.shift.im)))) break;
      re = nextRe; im = nextIm;
    }
    if (!result) return null;
    return { ...result, x, xl, w, mass: rhs };
  };
}

function profile(model, ws, x, low) {
  const L = model.layout, { species, grid } = model.spec;
  const phi = vector(grid.nNodes, true);
  const speciesArrays = () => Object.fromEntries(species.map(({ name }) => [name, vector(grid.nNodes, true)]));
  const mu = speciesArrays(), c = speciesArrays();
  for (const v of [phi, ...Object.values(mu), ...Object.values(c)]) {
    v.re.fill(NaN); v.im.fill(NaN);
  }
  const slots = vector(L.n, true), lo = vector(L.n, true);
  let amplitude = 0;
  for (let r = 0; r < L.n; r++) {
    if (L.kind[r] === 'phi' || L.kind[r] === 'level') amplitude = Math.max(amplitude, Math.hypot(x.re[r], x.im[r]));
    slots.re[r] = x.re[r]; slots.im[r] = x.im[r]; lo.re[r] = low.re[r]; lo.im[r] = low.im[r];
  }
  const sum = new Float64Array(2);
  normalization(slots, lo, 1 / amplitude, sum);
  for (let r = 0; r < L.n; r++) {
    const node = L.node[r], kind = L.kind[r];
    const out = kind === 'phi' ? phi : kind === 'level' ? mu[species[L.species[r]].name] : null;
    if (!out) continue;
    const unit = kind === 'phi' ? model.VT : model.RT;
    out.re[node] = unit * (slots.re[r] + lo.re[r]); out.im[node] = unit * (slots.im[r] + lo.im[r]);
  }
  for (const h of L.holds) {
    if (h.neutral) continue;
    const rb = L.readbacks[h.readback];
    const out = h.kind === 'phi' ? phi : mu[species[rb.species].name];
    out.re[rb.node] = out.im[rb.node] = 0;
  }
  for (const store of L.stores) {
    if (store.row < 0) continue;
    const out = c[species[store.species].name];
    for (const part of ['re', 'im']) {
      sum[0] = sum[1] = 0;
      for (let k = 0; k < store.inputs.length; k++) {
        const f = store.inputs[k].form;
        for (let j = 0; j < f.slots.length; j++) {
          const r = f.slots[j];
          addTerm(sum, f.weights[j] * ws.slopes[store.offset + k], slots[part][r], lo[part][r]);
        }
      }
      out[part][store.box] = (sum[0] + sum[1]) / store.measure;
    }
  }
  return { x: Float64Array.from(grid.x), phi, mu, c, slots, lo };
}

// At exact detailed balance the native continuity Jacobian is a sum of g·ννᵀ
// in electrochemical levels. On the constrained amount space, the linear map
// from amounts to levels is the free-energy Hessian: positive ideal storage
// energy plus the nonnegative energy of the Gauss solution. Held voltages do
// no perturbation work and ties do no work. Thus all finite rates are real and
// nonpositive. A nonzero off-affinity slope means this argument cannot be used
// at the supplied state, even when the steady residual is very small.
function detailedBalance(model, ws) {
  if (!model.native) return false;
  for (const c of model.layout.channels) {
    if (!c.law || c.carries !== 'species') continue;
    for (let k = 0; k < c.inputs.length; k++) {
      const slope = ws.slopes[c.offset + k];
      if (k === c.affinity.input ? slope * c.affinity.sign < 0 : slope !== 0) return false;
    }
  }
  return true;
}

export function stability(model, state, options = {}) {
  const opts = { ...DEFAULTS, ...options };
  if (!Number.isSafeInteger(opts.modes) || opts.modes < 1 || opts.modes > 64) return refusal('modes must be an integer in [1, 64]');
  if (!(opts.tolerance > 0 && opts.tolerance <= 1e-2)) return refusal('tolerance must be in (0, 0.01]');
  for (const key of ['stateRtol', 'stateAtolRT']) if (!(opts[key] >= 0 && opts[key] <= 1e-6)) return refusal(`${key} must be in [0, 1e-6]`);
  if (!(opts.islandRatio > 0 && opts.islandRatio < 1)) return refusal('islandRatio must be in (0, 1)');
  if (!Number.isSafeInteger(opts.maxExchanges) || opts.maxExchanges < 0) return refusal('maxExchanges must be a nonnegative integer');
  if (opts.dimension !== undefined && (!Number.isSafeInteger(opts.dimension) || opts.dimension < 2 || opts.dimension > 128)) {
    return refusal('dimension must be an integer in [2, 128]');
  }
  let p, ws;
  try {
    const linear = steadyLinearization(model, state, opts);
    if (linear.reason) return refusal(linear.reason);
    ws = linear.ws;
    p = pencil(model, ws, linear.drive, opts);
  } catch (error) {
    return refusal(`cannot prepare the pencil: ${error.message}`);
  }
  const defaultRates = p.fastest > 0 ? [0, 1e-3 * p.slowest, Math.sqrt(p.slowest) * Math.sqrt(p.fastest)] : [0];
  if (opts.shifts !== undefined && !(Array.isArray(opts.shifts) || ArrayBuffer.isView(opts.shifts))) return refusal('shifts must be a list');
  const shifts = Array.from(opts.shifts ?? [...new Set(defaultRates)], (s) => typeof s === 'number' ? { re: s, im: 0 } : { re: s?.re, im: s?.im });
  if (!shifts.length || shifts.some((s) => !Number.isFinite(s?.re) || !Number.isFinite(s?.im))) {
    return refusal('shifts must be a nonempty list of finite rates (numbers or {re, im}, in s⁻¹)');
  }
  const passive = detailedBalance(model, ws);
  const diagnostics = { steps: 0, detailedBalance: passive, rankBound: p.rankBound, deflation: p.laws.map((l) => Array.from(l.w)),
    islands: p.islands.map(({ pin, rows }) => ({ pin: model.layout.keys[pin], rows: rows.length })), rejected: [] };
  const window = { disks: [], complete: false };
  if (!p.rankBound) {
    try {
      factor(p, 0, 0, opts);
      window.complete = true;
      return { ok: true, verdict: 'stable', modes: [], window, diagnostics };
    } catch (error) {
      return { ...refusal(error.message), window, diagnostics };
    }
  }
  opts.dimension = Math.min(p.rankBound, opts.dimension ?? Math.min(128, Math.max(24, 2 * opts.modes + 8)));
  const all = [];
  for (const shift of shifts) {
    try {
      const q = search(p, shift, opts, diagnostics);
      window.disks.push({ shift, cutoffRadius: q.radius, converged: q.converged });
      all.push(...q.candidates);
    } catch (error) {
      window.disks.push({ shift, reason: error.message });
    }
  }
  all.sort((a, b) => b.re - a.re || b.im - a.im);
  const modes = [], verified = [], refine = refiner(p, opts), cross = new Float64Array(2);
  const requested = Math.min(opts.modes, p.rankBound), scanAll = p.rankBound <= opts.dimension;
  for (const candidate of all) {
    const cutoff = modes.at(-1);
    if (!scanAll && modes.length >= requested && candidate.re < 0 &&
        candidate.re + opts.tolerance * Math.hypot(candidate.re, candidate.im) < cutoff.lambda.re - cutoff.error) break;
    let r, failure;
    try {
      r = refine(candidate);
    } catch (error) {
      failure = error.message;
    }
    if (!r) {
      diagnostics.rejected.push({ re: candidate.re, im: candidate.im, defect: candidate.ritz.defect,
        reason: failure ?? 'the two-sided inverse iteration did not resolve this Ritz value' });
      continue;
    }
    const duplicate = verified.some((prev) => {
      if (Math.hypot(prev.lambda.re - r.re, prev.lambda.im - r.im) > 8 * (prev.error + r.error)) return false;
      dot(prev.left, r.mass, cross, false);
      return Math.hypot(cross[0], cross[1]) > 0.1 * r.overlap;
    });
    if (duplicate) continue;
    const lambda = { re: r.re, im: r.im };
    const mode = { lambda, error: r.error, residual: r.residual, profile: profile(model, ws, r.x, r.xl) };
    verified.push({ lambda, error: r.error, left: { re: r.w.re.slice(), im: r.w.im.slice() } });
    modes.push(mode);
    modes.sort((a, b) => b.lambda.re - a.lambda.re || b.lambda.im - a.lambda.im);
    if (modes.length > opts.modes) modes.pop();
  }
  const unstable = modes.some(({ lambda, error }) => lambda.re > 10 * error);
  const leadingCutoff = modes.at(-1);
  const unresolved = diagnostics.rejected.find(({ re, im, defect }) =>
    defect <= opts.tolerance && (!leadingCutoff || re >= leadingCutoff.lambda.re - leadingCutoff.error) &&
    !verified.some((m) => Math.hypot(m.lambda.re - re, m.lambda.im - im) <=
      8 * m.error + 64 * EPS * Math.hypot(re, im)));
  const balanceConflict = passive && verified.some(({ lambda, error }) =>
    lambda.re > 10 * error || Math.abs(lambda.im) > 10 * error);
  const resolved = modes.length >= requested && !unresolved && !balanceConflict;
  const damped = verified.every(({ lambda, error }) => lambda.re < -10 * error);
  // The upper rank bound counts multiplicity. For a completed list require centers
  // with disjoint estimated disks, so a numerical copy of a repeated root cannot
  // stand in for a missing root.
  window.complete = resolved && verified.length === p.rankBound && verified.every((a, i) =>
    verified.slice(i + 1).every(b => Math.hypot(a.lambda.re - b.lambda.re, a.lambda.im - b.lambda.im) > a.error + b.error));
  const verdict = unstable && !balanceConflict ? 'unstable' : resolved && (window.complete || passive) && damped ? 'stable' : 'undecided';
  return {
    ok: resolved, modes, verdict, window, diagnostics,
    ...(resolved && verdict !== 'undecided' ? {} : { reason: resolved
      ? 'the finite search is incomplete or its rightmost sign is unresolved'
      : balanceConflict ? 'a verified mode conflicts with the exact detailed-balance pencil'
        : unresolved ? `could not verify the Ritz value ${unresolved.re} + ${unresolved.im}i s⁻¹: ${unresolved.reason}`
        : window.disks.find((d) => d.reason)?.reason ?? 'the shifted search did not resolve the requested leading modes' }),
  };
}
