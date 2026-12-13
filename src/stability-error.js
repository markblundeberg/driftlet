// First-order uncertainty at a verified root of the assembled stability pencil: an estimate, in three
// parts. iteration is the refiner's own; entries, the rounding of the pencil's entries, from the
// componentwise magnitudes of its terms (and coefficients, the same for the solves' own action, which
// rounds each term's coefficient alone and sums its form exactly: a metal's 1e12 S/m² times the
// difference it carries, not times each level); state, how far λ moves because the state isn't exactly the
// root.
//
// The state term bounds, to first order and componentwise, how far λ can move while every potential
// moves by at most a radius: each constitutive slope sampled in its local affine inputs, |slope
// sensitivity| × |x| × |w| summed over the pencil's terms. The radius is the state's distance from
// its root, measured here rather than taken from its promise (steady.js's errorBound, 2·stepTol):
// the larger of BOUND times the largest potential in Newton's next correction, solved on the
// pencil's own rows at zero shift, and NOISE_SIGMAS times the root mean square, over sixteen
// uncorrelated samples of the residual's evaluation noise (noiseSamples, below), of the largest
// potential in Newton's correction for a sample. One correction alone isn't enough: Newton stops
// where the rounded residual happens to be small, and a second correction from a re-converged state
// was up to 89 times the first. The noise sees what a record law rounds inside its own value, which
// no row's terms do: a cubic 1e-15 from its fold, whose λ (1.4e-11 s⁻¹, its sign that rounding's)
// the state term then exceeds. For record extensions, the residual's share along the mode,
// |wᵀF|/(rate·overlap) times its largest potential, is a floor on the radius too (a share drawn per
// mode for the noise as well added nothing at the fold, and read a near-degenerate pair's
// cancelling eigencomponents as 3e-8 RT). errorBound is the radius only where nothing can be
// measured (a singular DC pencil, conserved amounts' targets that don't match the laws, a
// correction or one sample's that the factor doesn't solve to its tolerance: 1e-13 of each row's terms
// beyond a floor of 64ε² of its sensitivity, a flow row's lent it by the velocity, as branch's
// tangent's), and a state that
// promises none keeps an unbounded state term: a correction measures distance only after the fast
// finish errorBound certifies.
//
// Measured over test's and stress's stability calls: the states sat a median 2e7 times closer to their
// roots than errorBound promised; the
// componentwise propagation is a median 18 times the worst single direction (λ's gradient, signs
// chosen against it) and is kept, a bound over the ball; and |λ(re-converged state) − λ| stayed
// inside the bar everywhere it could be read.
//
// Near a fold the noise is the whole bar (J⁻¹ divides it by λ), and there it was measured against a
// cubic whose roots and rounding error are known exactly (the fold-bar helper's report, 3 Dec 2026;
// test/stability-error.test.js). Over 2143 states either side of the fold, to 2e-11 of it: the
// propagation was first order's own everywhere (λ's error over slope × true distance one constant,
// with the state's noise displacement up to its whole distance from the fold); the floor read the
// cubic's rounding error σ as 0.78σ to 1.20σ (10% to 90%: a χ on 16); and λ was within one bar of
// the exact root's in every one (the median 0.15 bars, the worst 0.88), the radius itself short in
// 2, by 1.14 at most. The floor's first form, the largest of three overlapping sixth differences
// along a line of signs drawn per potential, read 0.06σ to 2.4σ, and left 131 of the 2143 outside,
// the worst by 5.9 bars: one draw's spread, on a uniform film whose cells' identical rounding the
// signs had split.
//
// What this is not: a bound. The radius is an a posteriori estimate, the propagation first order.
// - The noise term is a three-sigma level from sixteen samples, and is exceeded as one is. Noise
//   that is smooth along the line reads as signal (a bias; a library function whose error varies
//   slowly with its argument): the root is the root of the laws as evaluated.
// - BOUND times Newton's correction is twice the distance at a simple root. Where Newton's
//   convergence is linear it is less: at a fold each correction halves the distance (Newton at a
//   singular root: Decker and Kelley 1980, cited from memory), so twice it is the distance and no more
//   (measured: 1.000, on states left 1e4 root gaps and more from their root), and at a cusp, two
//   thirds of it.
// - Where the noise's displacement is comparable with the distance to a fold, the root's own
//   displacement is its square root, and past the fold there is no root: the linear radius
//   over-reads there, the bar exceeds |λ|, and the verdict is withheld (all 853 states without a
//   pair of real roots, undecided), not bounded.
// - At a multiple or defective root of the pencil, or where it is far from normal, λ moves as a
//   power of the perturbation below one, which no first-order bar sees (overlap, yᵀMx, small
//   there, widens it, and the refiner refuses a condition past 1/√ε). The record interface gives
//   no higher derivatives and no certified root enclosure.
import { affine, evaluate, workspace } from './assemble.js';
import { addTerm } from './kernels/sum.js';
import { BOUND, lawAmount } from './steady.js';
import { pairResolution, lendFlow } from './row-floor.js';

const EPS = Number.EPSILON;
// noiseSamples' line: its points, its step in thermal units, the degree of polynomial its contrasts
// are blind to, and each kind of potential's salt in the direction's draw; and the multiple of the
// noise's root mean square taken
const NOISE_POINTS = 22, NOISE_STEP = 1 / 1073741824, NOISE_SMOOTH = 5, NOISE_SIGMAS = 3;
const KIND_SALT = { level: 0x6d2b79f5, phi: 0x1b873593, V: 0x52dce729 };
const CONTRASTS = contrasts(NOISE_POINTS, NOISE_SMOOTH + 1);
// each state's measured radius, per pencil plan (its rows: laws and islands), so a retried search or a
// second call on the same state doesn't measure it again (states are values: u is never written; a
// state is the same one while its u, uLo and drive sample are)
const measuredRadii = new WeakMap();

// Orthogonal polynomial contrasts on N equispaced points, of every degree from `from` up: integer
// vectors, each orthogonal to every polynomial of lower degree and to the others (Gram–Schmidt on
// the monomials, exactly), with 1/‖c‖ as its scale. There are N − from of them: applied to N
// evaluations with independent noise of one size they are as many uncorrelated samples of that
// noise, with no trace of a polynomial of degree below `from` in what was evaluated. Each comes
// with its coordinates in the points' `from`-th differences, differences[j] the weight of the one
// starting at point j (integers too: a vector blind to those polynomials is a sum of such
// differences), which is how noiseSamples applies it.
export function contrasts(N, from) {
  const gcd = (a, b) => {
    if (a < 0n) a = -a;
    if (b < 0n) b = -b;
    while (b) [a, b] = [b, a % b];
    return a;
  };
  const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0n);
  const basis = [];
  for (let n = 0; n < N; n++) {
    let v = Array.from({ length: N }, () => 1n);
    for (let k = 0; k < n; k++) v = v.map((x, i) => x * BigInt(2 * i - (N - 1)));
    for (const b of basis) {
      const bb = dot(b, b), vb = dot(v, b);
      v = v.map((x, i) => x * bb - vb * b[i]);
      const g = v.reduce(gcd, 0n);
      v = v.map((x) => x / g);
    }
    basis.push(v);
  }
  // the `from`-th forward difference's weights, (−1)^(from − k) C(from, k)
  let stencil = [1n];
  for (let k = 0; k < from; k++) stencil = [...stencil, 0n].map((x, j, all) => (j ? all[j - 1] : 0n) - x);
  const exact = (x) => {
    const y = Number(x);
    if (!Number.isSafeInteger(y)) throw new RangeError('contrasts: too many points for exact weights');
    return y;
  };
  return basis.slice(from).map((v) => {
    const rest = [...v], differences = [];
    for (let j = 0; j + from < N; j++) {
      const w = rest[j] / stencil[0];
      differences.push(w);
      for (let k = 0; k <= from; k++) rest[j + k] -= w * stencil[k];
    }
    return { weights: v.map(exact), differences: differences.map(exact), scale: 1 / Math.sqrt(Number(dot(v, v))) };
  });
}

// (a, aLo) ← (b, bLo) − (a, aLo), the high words' difference exact (TwoSum)
function differ(a, aLo, b, bLo) {
  for (let i = 0; i < a.length; i++) {
    const x = b[i], y = -a[i], s = x + y, t = s - x;
    aLo[i] = (x - (s - t)) + (y - t) + (bLo[i] - aLo[i]);
    a[i] = s;
  }
}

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
  // Sci. Comput. 33, 2011): F and the laws' amounts at NOISE_POINTS equispaced points of a line
  // through it, u + k·NOISE_STEP·v (NOISE_STEP 2⁻³⁰ RT, on the low words, so the points are on the
  // line), and of those the orthogonal polynomial contrasts of degree above NOISE_SMOOTH (contrasts,
  // above). A contrast leaves only the rounding (a smooth row's share is NOISE_STEP⁶ of its sixth
  // derivative), and each is one sample with the noise of one evaluation and its structure: a
  // channel's rounding enters its two rows with opposite signs and cancels in any conserved sum, as
  // the state's own residual does. Noise drawn row by row instead (|e_r| ≤ ulps of the row's terms,
  // independent signs) would put 6.7e-2 RT on an inversion layer's weakly held level, whose actual
  // Newton correction is 1.2e-15. The samples see what a law rounds inside its own value, which a row's
  // terms (ws.scale, the net rates) don't.
  //
  // The line's direction v is drawn from the state's values: potentials of one kind holding the same
  // value, bit for bit, take the same step (one of ±17/32 … ±1, from the value's bits), so cells that
  // round alike in the state (a uniform film's, a symmetric device's mirror pair) round alike at
  // every point, and their noise adds in a sample as it does in the state. Signs drawn per potential
  // read a uniform film's eleven cells as independent, and its uniform mode's noise low.
  function noiseSamples() {
    const n = L.n, V = Float64Array.from(state.driveSample), at = workspace(model), lo = new Float64Array(n), two = new Float64Array(2);
    const word = new Float64Array(1), bits = new Uint32Array(word.buffer);
    const v = Float64Array.from(L.kind, (kind, k) => {
      if (!active(k)) return 0;
      word[0] = state.u[k] + state.uLo[k] + 0;
      let h = Math.imul(bits[0] ^ KIND_SALT[kind], 0x9e3779b1) ^ Math.imul(bits[1], 0x85ebca6b);
      h ^= h >>> 15; h = Math.imul(h, 0xc2b2ae35); h ^= h >>> 13;
      return (h & 1 ? 1 : -1) * (32 - ((h >>> 1) & 15)) / 32;
    });
    // each point's rows and amounts, in two words (unrounded: rounded, a row reads ε of the line's
    // own J·δu at each point, noise of no channel's and of no conserved structure, which an island's
    // weak hold amplifies)
    const hi = [], lo2 = [], amountHi = [], amountLo = [];
    for (let q = 0; q < NOISE_POINTS; q++) {
      for (let k = 0; k < n; k++) lo[k] = state.uLo[k] + (q - (NOISE_POINTS >> 1)) * NOISE_STEP * v[k];
      evaluate(model, state.u, lo, V, at);
      hi.push(Float64Array.from(at.Fhi.subarray(0, n)));
      lo2.push(Float64Array.from(at.Flo.subarray(0, n)));
      const a = new Float64Array(p.laws.length), aLo = new Float64Array(p.laws.length);
      for (const [j, law] of p.laws.entries()) {
        two[0] = two[1] = 0;
        for (const { store, weight } of law.terms) addTerm(two, weight, store.rate ? at.rate[store.index] : at.amount[store.index], 0);
        a[j] = two[0]; aLo[j] = two[1];
      }
      amountHi.push(a);
      amountLo.push(aLo);
    }
    // their differences of order NOISE_SMOOTH + 1, each difference taken in two words: what is left
    // at point j is the difference starting there, the rounding alone, and fits one word
    for (let order = 1; order <= NOISE_SMOOTH + 1; order++) {
      for (let q = 0; q + order < NOISE_POINTS; q++) {
        differ(hi[q], lo2[q], hi[q + 1], lo2[q + 1]);
        differ(amountHi[q], amountLo[q], amountHi[q + 1], amountLo[q + 1]);
      }
    }
    // and each contrast, from its coordinates in those differences, is one sample
    return CONTRASTS.map(({ differences, scale }) => {
      const r = new Float64Array(n), a = new Float64Array(p.laws.length);
      for (const [q, weight] of differences.entries()) {
        const w = weight * scale, row = hi[q], rowLo = lo2[q], amount = amountHi[q], amountLow = amountLo[q];
        for (let i = 0; i < n; i++) r[i] += w * (row[i] + rowLo[i]);
        for (let j = 0; j < a.length; j++) a[j] += w * (amount[j] + amountLow[j]);
      }
      return { rows: r, laws: a };
    });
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
      // Each row's floor (branch's tangent's): 64ε² of its sensitivity to the potentials, what the
      // iterate's potentials resolve, and a row fed by a velocity alone (a closure's flow: the frozen
      // solvent's balance, its terms c·v all vanishing where v does) the velocity's resolution by the
      // rows that read it (row-floor.js lendFlow). With none, such a row's rhs in a noise sample is 0
      // exactly and the solve's dust on it, 1e-35 to 1e-51 mol/(m³·s) beside rows of 1e-19, read as a
      // backward error of 1: 26 of stefan.test.js's 493 sample solves stalled there, 7 of its 29 states
      // falling back to errorBound (stefan-leftovers). An island's row, its members' summed sensitivity
      const atol = new Float64Array(p.plan.size);
      for (let r = 0; r < n; r++) atol[r] = pairResolution * Math.max(ws.rowJ[r], Number.MIN_VALUE);
      lendFlow(L, ws, atol, atol);
      p.islands.forEach(({ rows: members }, i) => { let q = 0; for (const k of members) q += ws.rowJ[k]; atol[n + i] = pairResolution * q; });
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
        if (!op.solve(pack(...terms), out, { rtol: 1e-13, atol, xtol: 1e-12 }).ok) return NaN;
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
      let square = 0;
      for (const e of samples) {
        const size = solved((r) => e.rows[r], sum(e.rows), (law, j) => e.laws[j]);
        square += size * size;
      }
      const floor = Math.sqrt(square / samples.length);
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
    let entries = 0, coefficients = 0, stateSlope = 0;
    function term(f, sc, src, c, scale, row) {
      if (src < 0) return;
      const u = absolute(f, r.x), y = sc ? absolute(sc, r.w, p.lawRows) : Math.hypot(r.w.re[row], r.w.im[row]);
      entries += (Math.abs(c) + scale * gross[src]) * u * y;
      const x = magnitude(f, r.x, r.xl), w = sc ? magnitude(sc, r.w, r.wl, p.lawRows) : y;
      coefficients += (Math.abs(c) + scale * gross[src]) * x * w;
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
    return { iteration: r.error, entries: Number.isNaN(entryError) ? Infinity : entryError, coefficients: EPS * coefficients / r.overlap,
      state: Number.isNaN(stateError) ? Infinity : stateError };
  };
}
