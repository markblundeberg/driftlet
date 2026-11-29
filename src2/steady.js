// The steady solve: damped Newton on the bound operator. newton(model, start, controls, options)
// → { ok: true, state, diagnostics } | { ok: false, reason, diagnostics }; it never returns an
// unconverged state as a solution.
//
// The equations: every physical row F(x) = 0, except that each conserved combination w (the
// drive's facts) replaces one balance row of its support, through the operator's law mechanism,
// by its amount wᵀS(x) = target, the target read once from the starting state. Every replaced
// row is still checked at the end against its combination's scale (the discarded equation must
// telescope). Steps: solve K δ = −F (refined against the operator's true residual, each row to
// its own floor, no forward stop; a factor the operator refuses, or a solve that does not come back
// ok, ends Newton with the operator's reason, never a step; the first factor of each run is probed
// in report mode, and diagnostics.matrix says whether a generic forcing would refine: an island,
// a level held only by leaks, fails that and is solved all the same, its state then judged by the
// identities below), scale δ so no potential moves more than maxStep thermal units, then halve
// until Deuflhard's natural monotonicity test passes: the simplified correction K⁻¹F(x + λδ),
// with the same factorization, shrinks to θ ≤ 1 − λ/4 of δ in the largest potential's change
// (a λ too small for 1 − λ/4 to differ from 1 passes nothing: it would accept a step that moves
// nothing). It is affine-invariant, so no row scaling decides a step (a residual merit Σ(F_r/J_r)²
// let a slow reaction under fast diffusion look converged while the inventory moved 37% per step).
// Converged: every row within rtol of the sum of its contributions' magnitudes, or within atolRT
// thermal units of its sensitivity (no row's floor is zero: floors()), each law within lawTol of
// its amount, and the Newton correction at that point below stepTol thermal units in every
// potential. That correction is then taken where every row still passes after it (the polish: one
// evaluation, no solve). Then three global identities each row's test can't see, a slow mode's:
// Kirchhoff over the held boxes' supplies (read back from their own balances, so the currents
// disagree by exactly the rows' summed residuals), each stretch's balance, and one flux along each
// stretch between its sources, each against what the last correction would still move it by. All
// three are judged and reported (diagnostics.identities); the first that fails is the reason
// (options.identities: false returns the state anyway, diagnostics.unchecked naming it: for a test
// that a check is reached, never for a solution). maxStalls steps in a row at the smallest damping
// end the solve with a reason. A current drive is refused: its laws are facts, its solve isn't in
// the slice.
//
// solve(model, state, controls, options) adds the policy: from the state where one is given,
// then cold (keeping the state's held amounts), and where that fails at a drive away from
// equilibrium, a ramp from every terminal at the first's voltage, halving its steps where one
// fails. When Newton stalls before reaching the global identities on weakly coupled balances,
// retry from the ramp's last certified state using the shared island row transformation and a
// residual summed over the external channels.
// The damped Newton step and all certification checks still apply. A state from another model is
// refused. The returned state owns its buffers and retains
// the supplied state's time and records the thermal step tolerance for its consumers.
// A steady solve starts a fresh transient history.
import { compileOperator } from './operator.js';
import { evaluate, workspace, EVALUATED } from './assemble.js';
import { addToState } from './kernels/state.js';
import { addTerm } from './kernels/sum.js';
import { lawRows, stateFacts } from './facts.js';
import { coldStart } from './start.js';
import { floors, rowFloor } from './row-floor.js';
import { islandBorder, islandsOf } from './linear-analysis.js';
import { form } from './forms.js';

export { floors };

const OPTIONS = {
  maxIterations: 200, maxStep: 10, rtol: 1e-11, atolRT: 1e-13, lawTol: 1e-12, stepTol: 1e-8, kirchhoffTol: 1e-6, minDamping: 1 / 1024, maxStalls: 8,
  solveTolerances: [1e-12, 1e-8], trace: null, // trace({ it, lambda, theta, worst }) on each trial step
};

// One linear solve: Newton's correction, each row to its own floor (atol, Newton's own convergence
// test) and to the tighter of the tolerances it reaches (an inexact direction serves Newton), with
// no forward stop (xtol: Infinity): Newton's next residual is evaluated on the true state. The
// factor takes the probe option given (Newton reports its first factor's, and refuses on its own
// identities). The rtol reached, or the reason the solve failed: a refused factor or a solve that
// does not come back ok becomes Newton's own refusal, never a step. (probe: the factor's option.)
export function direction(op, rhs, out, atol, opts, probe = false) {
  // A face multiplier's zero-diagonal block can go singular under one exchange budget and not
  // another (the open-base npn's cold start on one mesh in three: "singular Schur complement" at
  // iteration 0, the branch review). The same ladder impedance and stability retry (factorPencil).
  let refused;
  for (const maxExchanges of [4, 1, 8, 16]) {
    try {
      op.factor({ probe, maxExchanges });
      refused = null;
      break;
    } catch (error) {
      refused ??= error;
    }
  }
  if (refused) return refused.message;
  let report;
  for (const rtol of opts.solveTolerances) {
    try {
      report = op.solve(rhs, out, { rtol, atol, xtol: Infinity });
    } catch (error) {
      return error.message;
    }
    if (report.ok) return rtol;
  }
  return `the linear solve did not converge at rtol ${opts.solveTolerances.at(-1)} (${report.reason} after ${report.steps} steps, ` +
    `backward error ${report.backward.toExponential(2)}, ${report.digitsLost.toFixed(1)} digits lost)`;
}

// The laws a drive implies, bound to stores: each a weighted list of amounts and the row it takes.
export function lawsOf(model, drive, amounts, storeAmounts) {
  const L = model.layout, D = model.facts;
  const rows = lawRows(L, D, drive.conserved, amounts, storeAmounts);
  return drive.conserved.map((w, j) => {
    const terms = [];
    for (const st of L.stores) {
      if (st.row < 0 || st.row >= L.n) continue; // (a held box's store is its terminal's)
      const weight = w[D.stretches.id[st.row]];
      if (weight !== 0) terms.push({ store: st, weight });
    }
    // local where every amount it sums reads only the row's block and its neighbours (an
    // immobile species' own node): it then takes its row in place, no border scalar
    const local = terms.every(({ store }) => store.inputs.every((x) => Array.from(x.form.slots).every((s) => Math.abs(L.block[s] - L.block[rows[j].row]) <= 1)));
    return { w, row: rows[j].row, stretch: rows[j].stretch, terms, local };
  });
}

function lawAmount(law, ws, two) {
  two[0] = 0; two[1] = 0;
  let size = 0;
  for (const { store, weight } of law.terms) {
    const a = ws.amount[store.index];
    addTerm(two, weight, a, 0);
    size += Math.abs(weight * a);
  }
  return [two[0] + two[1], size];
}

function planOf(model, laws, J = model.layout.stencils.J, fixed = [], border = 0) {
  const L = model.layout;
  return compileOperator({
    sizes: L.sizes, border, J, M: L.stencils.M, fixed,
    laws: laws.map((law) => ({ row: law.row, local: law.local, forms: law.terms.flatMap(({ store }) => store.inputs.map((x) => x.form)) })),
  });
}

const ISLAND_RATIO = 1e-8;

function islandNewtonPlan(model, laws, islands) {
  const L = model.layout, n = L.n, { transform, pins } = islandBorder(n, 0, islands);
  const J = L.stencils.J.map(st => ({ ...st, scatter: transform(st.scatter) }));
  const plan = planOf(model, laws, J, pins, islands.length);
  const fixed = new Float64Array(pins.length).fill(1);
  const balance = new Float64Array(n + islands.length), sums = islands.map(() => new Float64Array(2));
  const rates = islands.map(() => []), sensitivities = islands.map(() => []);
  for (const c of L.channels) {
    if (c.carries !== 'species') continue;
    const ends = c.ends.filter(e => e.row < n);
    const scatter = transform(form(ends.map(e => e.row), ends.map(e => e.nu)));
    scatter.slots.forEach((row, k) => { if (row >= n) rates[row - n].push([c, scatter.weights[k]]); });
  }
  J.forEach(({ scatter }, j) => scatter.slots.forEach((row, k) => {
    if (row >= n) sensitivities[row - n].push([j, Math.abs(scatter.weights[k]) * L.stencils.normJ[j]]);
  }));
  function pack(ws, u, uLo, lawResidual, rhs, opts, atol) {
    for (let r = 0; r < n; r++) balance[r] = -ws.F[r];
    islands.forEach(({ pin }, i) => {
      const sum = sums[i];
      sum.fill(0);
      let gross = 0, slope = 0;
      // The summed balance contains only transfers into or out of the island.
      // Construct it before adding the rates, with the same signs as −F.
      for (const [c, w] of rates[i]) {
        const rate = c.slot >= 0 ? u[c.slot] : ws.rate[c.index];
        addTerm(sum, w, rate, c.slot >= 0 ? uLo[c.slot] : 0);
        gross += Math.abs(w * rate);
      }
      balance[pin] = 0;
      balance[n + i] = sum[0] + sum[1];
      if (!atol) return;
      for (const [j, w] of sensitivities[i]) slope += w * Math.abs(ws.coefJ[j]);
      atol[pin] = opts.atolRT;
      atol[n + i] = rowFloor(gross, slope, opts.rtol, opts.atolRT) || Number.MIN_VALUE;
    });
    plan.packRhs(balance, lawResidual, rhs);
  }
  return { plan, fixed, pack };
}

function lawSlopes(laws, ws) {
  const out = [];
  for (const law of laws) for (const { store, weight } of law.terms) for (let k = 0; k < store.inputs.length; k++) out.push(weight * ws.slopes[store.offset + k]);
  return out;
}

const vhat = (model, controls) => Float64Array.from(model.terminals, (t) => (controls.V?.[t.name] ?? t.V) / model.VT);

// Residuals against their tolerances: the worst row, the laws' residuals, and whether all pass.
function measure(model, ws, laws, targets, replaced, opts) {
  const L = model.layout, { F, scale } = ws, two = new Float64Array(2);
  const limits = floors(L, ws, opts, new Float64Array(L.n));
  let worst = { ratio: 0 }, ok = true;
  for (let r = 0; r < L.n; r++) {
    if (replaced.has(r)) continue;
    const limit = limits[r];
    const ratio = Math.abs(F[r]) / (limit || Number.MIN_VALUE);
    if (!(ratio <= 1)) ok = false;
    if (ratio > worst.ratio || !Number.isFinite(ratio)) worst = { ratio, row: L.keys[r], F: F[r], scale: scale[r] };
  }
  const lawResidual = new Float64Array(laws.length);
  laws.forEach((law, j) => {
    const [amount, size] = lawAmount(law, ws, two);
    lawResidual[j] = targets[j] - amount;
    const ratio = Math.abs(lawResidual[j]) / (opts.lawTol * Math.max(size, Math.abs(targets[j])) || Number.MIN_VALUE);
    if (!(ratio <= 1)) ok = false;
    if (ratio > worst.ratio) worst = { ratio, row: `law ${j} (stretch of ${L.keys[law.row]})`, F: lawResidual[j], scale: size };
  });
  return { worst, ok, lawResidual };
}

// The discarded balance of each law, which must telescope at a solution: within rtol of the
// summed scale of the rows its combination adds up.
function telescopes(model, ws, laws, opts) {
  const L = model.layout, D = model.facts;
  for (const law of laws) {
    let size = 0;
    for (let r = 0; r < L.n; r++) {
      if (L.rowKind[r] !== 'balance') continue;
      const w = law.w[D.stretches.id[r]];
      if (w) size += Math.abs(w) * (opts.rtol * ws.scale[r] + opts.atolRT * ws.rowJ[r]);
    }
    if (!(Math.abs(ws.F[law.row]) <= size * Math.max(1, Math.abs(law.w[law.stretch])) + Number.MIN_VALUE)) {
      return { row: L.keys[law.row], F: ws.F[law.row], limit: size };
    }
  }
  return null;
}

// Whether an evaluation is finite: every residual row and every operator coefficient.
function finite(ws) {
  for (const v of ws.F) if (!Number.isFinite(v)) return false;
  for (const v of ws.coefJ) if (!Number.isFinite(v)) return false;
  for (const v of ws.amount) if (!Number.isFinite(v)) return false;
  return true;
}

// Kirchhoff at a steady state, the charge-weighted sum of every balance: the terminals' currents
// add to zero, to kirchhoffTol of their sizes plus ten times what the last Newton correction would
// still move them by (an a posteriori estimate of how well they're known: about their own size
// where they're round-off at an equilibrium, tiny where they're converged, and blind, like the
// factorization, to the mode an island's level lives in, which is what this check is for). Each row can pass its own test while a part of the
// device whose level only leaks set (an island: a floating base behind minority-carrier layers,
// its leaks 1e-24 of its own conductance) sits wherever the start left it; then the sum doesn't,
// and the solve says so. (The bordered row that solves such a part, 1.x's islands round, is not
// in the slice.) A reason, or null.
function kirchhoff(model, u, ws, delta, opts) {
  const F = 96485.33212331001, I = new Float64Array(model.terminals.length), dI = new Float64Array(I.length);
  const L = model.layout;
  for (const rb of L.readbacks) {
    if (rb.kind !== 'supply' || rb.gauge === 0) continue;
    I[rb.terminal] += F * rb.gauge * ws.R[rb.index - L.n];
  }
  // what the last correction would still move each supply by: its channels' drifts
  for (const c of L.channels) {
    for (const { h, nu } of c.readback) {
      const rb = L.readbacks[h];
      if (rb.kind === 'supply' && rb.gauge !== 0) dI[rb.terminal] += F * Math.abs(rb.gauge * nu) * drift(c, ws, delta);
    }
  }
  let sum = 0, size = 0, floor = 0;
  for (let t = 0; t < I.length; t++) { sum += I[t]; size += Math.abs(I[t]); floor += Math.abs(dI[t]); }
  if (Math.abs(sum) <= opts.kirchhoffTol * size + 10 * floor) return null;
  return `Kirchhoff fails at the converged rows: the terminal currents ${Array.from(I, (v) => v.toExponential(4)).join(', ')} A/m² add to ${sum.toExponential(3)}. ` +
    'A part of the device whose level only weak leaks set (an island) is beyond what each row\'s test can see, and beyond the slice';
}

// How much the last correction δ would still move a channel's rate: its slot's change, or its
// slopes along δ, plus that product's own rounding. δ is a double vector, so where it carries a
// large common part (a law's round-off moving a closed region's level as one) its differences
// are known only to ulp(δ), and a slope times a difference of δ is known no better.
function drift(c, ws, delta) {
  if (c.slot >= 0) return Math.abs(delta[c.slot]) * (1 + 4 * Number.EPSILON);
  let d = 0, size = 0;
  c.inputs.forEach((x, k) => {
    for (let j = 0; j < x.form.slots.length; j++) {
      const t = ws.slopes[c.offset + k] * x.form.weights[j] * delta[x.form.slots[j]];
      d += t; size += Math.abs(t);
    }
  });
  return Math.abs(d) + 4 * Number.EPSILON * size;
}
const rateOf = (c, u, ws) => (c.slot >= 0 ? u[c.slot] : ws.rate[c.index]);

// Per stretch: transfers telescope, so the sum of a stretch's balance rows is its row of B times
// its columns' rates (reactions, exchanges), which a steady state zeroes; measured against the
// same a posteriori floor as Kirchhoff. It sees a slow mode in a neutral species (an isomer
// reaction too slow to resolve, frozen where it began) and a dilute tracer under a large current,
// which carry no charge for Kirchhoff to see. (The cold review's sketch, its finding 1.)
function stretchBalance(model, u, ws, delta, opts) {
  const L = model.layout, D = model.facts, ns = D.stretches.lists.length;
  const sum = new Float64Array(ns), size = new Float64Array(ns), floor = new Float64Array(ns);
  for (const { channel: c, col } of D.columns) {
    const r = rateOf(c, u, ws), d = drift(c, ws, delta);
    for (const [s, v] of col) { if (s < ns) { sum[s] += v * r; size[s] += Math.abs(v * r); floor[s] += Math.abs(v) * d; } }
  }
  for (let s = 0; s < ns; s++) {
    if (!(Math.abs(sum[s]) <= opts.kirchhoffTol * size[s] + 10 * floor[s])) {
      return `the stretch of ${L.keys[D.stretches.lists[s][0]]} doesn't balance at the converged rows: its reactions and exchanges add to ${sum[s].toExponential(3)} of ${size[s].toExponential(3)} mol/(m²·s). ` +
        'A mode too slow for each row\'s test to see (a reaction too slow to resolve, a part only leaks reach)';
    }
  }
  return null;
}

// Per chain (a stretch's rows along its transfers): between sources a 1D stretch carries one flux,
// so every transfer is a cut measuring it, each at its own resolution (its rounding, what the last
// correction would still move it by, and what a level change of stepTol across it would). Each cut
// must agree with the best-resolved one, the sources on the rows between them added; and the best
// must agree with the chain's two ends, which are cuts too and exact ones (nothing crosses the end
// of a stretch: the flux through a cut is the sources on its upstream rows, and minus those
// downstream; an exchange with a held box is a source on its row). The sources between two cuts
// are summed directly, each with its own magnitude, never as a difference of running totals,
// which would carry ε of everything upstream (a lead's round-off: two barriers' fluxes 31 times
// apart passed under it, the slice review's N1 at B = 112). This sees a charged well behind
// barriers that only leaks reach (two barriers carried 2.8e-56 and −2.7e-33 A/m² into it, the
// slice review's N6), and a dead end behind one barrier (no second sharp cut, but its far end:
// the settle review's N8, a well 0.1 V off after a voltage step).
function cuts(model, u, ws, delta, opts) {
  const L = model.layout, D = model.facts, eps = 4 * Number.EPSILON;
  const source = new Map(), magnitude = new Map(), sourceDrift = new Map();
  for (const { channel: c } of D.columns) {
    const r = rateOf(c, u, ws), d = drift(c, ws, delta);
    c.rows.forEach((row, j) => {
      source.set(row, (source.get(row) ?? 0) + c.nu[j] * r);
      magnitude.set(row, (magnitude.get(row) ?? 0) + Math.abs(c.nu[j] * r));
      sourceDrift.set(row, (sourceDrift.get(row) ?? 0) + Math.abs(c.nu[j]) * (d + eps * Math.abs(r)));
    });
  }
  for (const chain of D.chains) {
    if (!chain || chain.edges.length < 1) continue;
    const m = chain.edges.length, N = new Float64Array(m), sigma = new Float64Array(m);
    const g = new Float64Array(m); // each cut's conductance per RT of level across it (a multiplier's: ∞)
    for (let k = 0; k < m; k++) {
      for (const { channel: c, sign } of chain.edges[k]) {
        const r = rateOf(c, u, ws);
        N[k] += sign * r;
        sigma[k] += Math.abs(sign) * drift(c, ws, delta) + eps * Math.abs(r);
        if (c.slot >= 0) g[k] = Infinity;
        else c.inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (L.kind[x.form.slots[q]] === 'level' || L.kind[x.form.slots[q]] === 'phi') g[k] += Math.abs(ws.slopes[c.offset + j] * x.form.weights[q]); });
      }
    }
    // the sources on rows a … b (chain order), summed directly: their sum, magnitude, resolution
    const span = (a, b) => {
      let p = 0, mag = 0, dr = 0;
      for (let j = a; j <= b; j++) { const row = chain.rows[j]; p += source.get(row) ?? 0; mag += magnitude.get(row) ?? 0; dr += sourceDrift.get(row) ?? 0; }
      return [p, mag, dr];
    };
    // A cut resolves the flux to its σ, and a disagreement that a level change of stepTol across
    // the two cuts would absorb is no disagreement: a state can't be held to more than that. So the
    // reference is the cut with the least of σ + stepTol·g, and every other must agree with it to
    // ten times both (where a cut is a barrier, e^−88 of a segment's conductance, nothing absorbs a
    // gap; in a closed region at rest, 1e-32 between two ordinary cuts is nothing).
    const res = (k) => sigma[k] + opts.stepTol * g[k];
    let best = 0;
    for (let k = 1; k < m; k++) if (res(k) < res(best)) best = k;
    if (!Number.isFinite(res(best))) continue;
    const fail = (what) => `the flux of ${L.keys[chain.rows[0]]}'s stretch isn't one flux at the converged rows: ${N[best].toExponential(3)} mol/(m²·s) at its best-resolved cut, ${what}. ` +
      'A part of the device only leaks reach (an island, a dead end behind a barrier) sits wherever the start left it; solving it is not in the slice';
    for (let k = 0; k < m; k++) {
      if (k === best) continue;
      const lo = Math.min(k, best), hi = Math.max(k, best), [p, mag, dr] = span(lo + 1, hi); // N_hi − N_lo: the sources on rows lo+1 … hi
      const gap = Math.abs((N[hi] - N[lo]) - p), tol = 10 * (res(k) + res(best) + dr) + eps * mag;
      if (opts.traceCuts) opts.traceCuts({ k, best, N: N[k], Nbest: N[best], sigma: sigma[k], sigmaBest: sigma[best], gap, tol });
      if (!(gap <= tol)) return fail(`${N[k].toExponential(3)} at another, the sources between them ${(k > best ? p : -p).toExponential(3)}`);
    }
    const [pa, maga, dra] = span(0, best), [pb, magb, drb] = span(best + 1, m);
    if (!(Math.abs(N[best] - pa) <= 10 * (res(best) + dra) + eps * maga)) return fail(`the sources upstream of it ${pa.toExponential(3)}`);
    if (!(Math.abs(N[best] + pb) <= 10 * (res(best) + drb) + eps * magb)) return fail(`the sources downstream of it, to the stretch's end, ${(-pb).toExponential(3)}`);
  }
  return null;
}

// Per process (a reaction's channels wherever they run, a terminal's exchanges of one species:
// driveFacts' groups), each conserved combination w of every other column changes at exactly
// Σ (w·col_c)·r_c over the process's own channels, which a steady state must make zero. Judged
// against those terms' own gross and their own drift, so a fast column elsewhere in the stretch
// (which w cancels) can't cover a slow one: the settle review's N7, a reaction too slow to
// resolve beside a fast partner in its stretch, where the stretch's balance passed under the
// partner's drift with every node consuming B.
function groupBalance(model, u, ws, delta, opts, drive) {
  for (const group of drive.groups) {
    if (!group.combinations.length) continue;
    const rates = group.members.map(({ channel: c }) => rateOf(c, u, ws)), drifts = group.members.map(({ channel: c }) => drift(c, ws, delta));
    for (const coefficients of group.combinations) {
      let sum = 0, size = 0, floor = 0;
      coefficients.forEach((v, k) => { sum += v * rates[k]; size += Math.abs(v * rates[k]); floor += Math.abs(v) * drifts[k]; });
      if (!(Math.abs(sum) <= opts.kirchhoffTol * size + 10 * floor)) {
        const c = group.members[0].channel;
        const what = group.key.startsWith('reaction') ? 'the reaction' : group.key.startsWith('exchange') ? 'the supply' : 'the process';
        return `${what} of ${c.record} › ${c.id} (with its ${group.members.length - 1} like it) doesn't come to rest at the converged rows: a combination only it changes moves at ${sum.toExponential(3)} of ${size.toExponential(3)} mol/(m²·s). ` +
          'A mode too slow for each row\'s test to see (a reaction too slow to resolve, a part only leaks reach)';
      }
    }
  }
  return null;
}

export function newton(model, start, controls, options = {}) {
  return runNewton(model, start, controls, options, false);
}

function runNewton(model, start, controls, options, useIslands) {
  const opts = { ...OPTIONS, ...options };
  const L = model.layout, drive = model.drive(controls), Vhat = vhat(model, controls);
  if (drive.kinds.some((k) => k !== 'V')) return { ok: false, reason: 'a current drive is not in the 2.0 slice\'s steady solve (its laws are: driveFacts)', diagnostics: {} };
  const ws = workspace(model), trial = workspace(model);
  const u = Float64Array.from(start.u), uLo = Float64Array.from(start.uLo);
  evaluate(model, u, uLo, Vhat, ws);
  const amounts = stateFacts(L, model.facts, ws).amounts;
  const laws = lawsOf(model, drive, amounts, ws.amount);
  // Each law's target: the amount held from the start, its closed stretches' prescribed amounts
  // where the start says (a definition's c0), else the starting state's.
  const targets = start.targets && start.targets.length === laws.length ? Float64Array.from(start.targets)
    : Float64Array.from(laws, (law) => {
      const two = new Float64Array(2);
      for (const [s, a] of amounts.entries()) {
        const w = law.w[s];
        if (w) addTerm(two, w, Number.isFinite(start.seeded?.[s]) ? start.seeded[s] : a, 0);
      }
      return two[0] + two[1];
    });
  const replaced = new Set(laws.map((law) => law.row));
  const plain = planOf(model, laws);
  let plan = plain, border, shape = '';
  const potential = Uint8Array.from(L.kind, (k) => (k === 'phi' || k === 'level' ? 1 : 0));
  const diagnostics = { iterations: 0, factorizations: 0, refinementSteps: 0, dampedSteps: 0, laws: laws.length, history: [] };
  let rhs = new Float64Array(plan.size), delta = new Float64Array(plan.size), atol = new Float64Array(plan.size);
  let simplified = new Float64Array(plan.size);
  const tu = new Float64Array(L.n), tuLo = new Float64Array(L.n);
  // the natural norm: the largest change of a potential, in thermal units
  const norm = (v) => {
    let big = 0;
    for (let k = 0; k < L.n; k++) if (potential[k]) big = Math.max(big, Math.abs(v[k]));
    return big;
  };
  let stalled = 0;
  if (!finite(ws)) return { ok: false, reason: 'the starting state overflows a rate or an amount', diagnostics };
  let m = measure(model, ws, laws, targets, replaced, opts);

  for (let it = 0; ; it++) {
    if (it >= opts.maxIterations) {
      return { ok: false, reason: `Newton did not converge in ${opts.maxIterations} iterations: worst row ${m.worst.row}, residual ${m.worst.F} at ${m.worst.ratio.toExponential(2)} times its tolerance`, diagnostics };
    }
    if (useIslands) {
      const islands = islandsOf(L, ws, replaced, ISLAND_RATIO);
      const key = islands.map(({ pin, rows }) => `${pin}/${rows.join(',')}`).join(';');
      if (key !== shape) {
        shape = key;
        border = islands.length ? islandNewtonPlan(model, laws, islands) : undefined;
        plan = border?.plan ?? plain;
        rhs = new Float64Array(plan.size);
        delta = new Float64Array(plan.size);
        atol = new Float64Array(plan.size);
        simplified = new Float64Array(plan.size);
      }
    }
    const op = plan.bind({ J: ws.coefJ, M: ws.coefM, laws: lawSlopes(laws, ws), fixed: border?.fixed, a: 1, b: 0 });
    // Each row's floor: what Newton itself accepts there, its convergence tolerance. A direction
    // off by less moves no row past it; a double correction reaches about ulp(δ)·J_r, below it.
    floors(L, ws, opts, atol);
    for (const r of replaced) atol[r] = opts.atolRT;
    let y = L.n + (border?.fixed.length ?? 0);
    laws.forEach((law, j) => { atol[law.local ? law.row : y++] = opts.lawTol * Math.abs(targets[j]); });
    if (border) border.pack(ws, u, uLo, m.lawResidual, rhs, opts, atol);
    else plan.packRhs(ws.F.map((v) => -v), m.lawResidual, rhs);
    const solved = direction(op, rhs, delta, atol, opts, it === 0 ? 'report' : false);
    if (it === 0) diagnostics.matrix = op.diagnostics.probed === 'failed'
      ? 'singular to working precision for a generic forcing (its first factor\'s probe): a converged state rests on the identity checks'
      : 'regular';
    if (typeof solved === 'string') {
      return { ok: false, reason: `the Newton system could not be solved at iteration ${it}: ${solved}`, diagnostics: { ...diagnostics, operator: op.diagnostics } };
    }
    diagnostics.loosestSolve = Math.max(diagnostics.loosestSolve ?? 0, solved);
    const size = norm(delta);
    // Converged: every row within its tolerance, and the correction they still ask for below
    // stepTol thermal units. The second sees a slow mode the first can't: a floating base held by
    // leaks 1e-24 of its own conductance passes every row's test at the emitter's level, 0.24 V
    // from where its leaks balance, and only the correction says so.
    if (m.ok && size <= opts.stepTol) {
      // Polish: take the correction already in hand (it costs one evaluation, no solve), and keep
      // it if every row still passes. The rows passed before it at their floors, which atolRT
      // sets at 1e-13 RT of a row's conductance (6e-10 mol/(m²·s) for a majority carrier, 3e-4 of
      // a diode's current); a held box's supply is read back from its own balance, so the
      // terminals' currents then disagree by the rows' residuals summed (7e-7 of the diode's at
      // 0.3 V). The quadratic step takes them to rounding. The identities below are judged at
      // the point returned, against what δ (an upper bound on the next correction) would move.
      tu.set(u); tuLo.set(uLo);
      addToState(tu, tuLo, delta.subarray(0, L.n), 1);
      evaluate(model, tu, tuLo, Vhat, trial);
      if (finite(trial)) {
        const tm = measure(model, trial, laws, targets, replaced, opts);
        if (tm.ok) {
          u.set(tu); uLo.set(tuLo);
          for (const k of EVALUATED) ws[k].set(trial[k]);
          m = tm;
        }
      }
      const bad = telescopes(model, ws, laws, opts);
      if (bad) return { ok: false, reason: `the balance ${bad.row}, replaced by its conservation law, doesn't telescope at the solution: residual ${bad.F}, allowed ${bad.limit}`, diagnostics };
      // every identity, each judged (none hides behind another: a careful check behind a cheap one
      // is reached, and its verdict reported, whichever refuses first)
      const identities = { kirchhoff: kirchhoff(model, u, ws, delta, opts), stretches: stretchBalance(model, u, ws, delta, opts) ?? groupBalance(model, u, ws, delta, opts, drive), cuts: cuts(model, u, ws, delta, opts) };
      diagnostics.identities = identities;
      const k = identities.kirchhoff ?? identities.stretches ?? identities.cuts;
      if (k && opts.identities !== false) return { ok: false, reason: k, diagnostics };
      const state = { modelKey: model.key, u, uLo, targets, status: 'steady', stepTolerance: opts.stepTol, driveSample: Vhat, ...(start.time !== undefined && { time: start.time }), controls: { V: Object.fromEntries(model.terminals.map((t, k) => [t.name, Vhat[k] * model.VT])) } };
      return { ok: true, state, diagnostics: { ...diagnostics, worst: m.worst, lastCorrection: size, ...(k && { unchecked: k }) } };
    }
    let lambda = Math.min(1, opts.maxStep / size);
    const first = lambda;
    let accepted = false, tm, theta = NaN;
    for (; lambda >= opts.minDamping * first; lambda /= 2) {
      tu.set(u); tuLo.set(uLo);
      addToState(tu, tuLo, delta.subarray(0, L.n), lambda);
      evaluate(model, tu, tuLo, Vhat, trial);
      if (!finite(trial)) { theta = Infinity; continue; } // an overflowing trial is a rejected one
      tm = measure(model, trial, laws, targets, replaced, opts);
      if (tm.ok) { accepted = true; break; }
      // Deuflhard's natural monotonicity test: the simplified correction K(x)⁻¹F(x + λδ), with
      // the factorization already made, must shrink. Affine-invariant: no row scaling decides it,
      // so a slow mode under stiff ones (a reaction beside fast diffusion) is measured as a level.
      if (border) border.pack(trial, tu, tuLo, tm.lawResidual, rhs);
      else plan.packRhs(trial.F.map((v) => -v), tm.lawResidual, rhs);
      const ok = direction(op, rhs, simplified, atol, opts);
      theta = typeof ok === 'string' ? Infinity : norm(simplified) / size;
      if (opts.trace) opts.trace({ it, lambda, theta, worst: tm.worst, delta });
      // (a step too small for 1 − λ/4 to differ from 1 can't show a contraction: it's no step. A
      // slow mode's direction growing a hundredfold an iteration once passed here at λ 1e-300,
      // its potentials' correction reaching 1e306 before the solve overflowed)
      const bar = 1 - lambda / 4;
      if (theta <= bar && bar < 1) { accepted = true; break; }
    }
    if (!accepted && !finite(trial)) { // (the smallest step tried, the state kept below)
      return { ok: false, reason: `every damped step at iteration ${it} overflows a rate or an amount (down to ${(lambda * 2).toExponential(1)} of the full one)`, diagnostics };
    }
    if (!accepted) {
      lambda *= 2; // the smallest step tried: a run of these ends below with a reason
      if (++stalled >= opts.maxStalls) {
        return { ok: false, reason: `Newton stalled at iteration ${it}: no step down to ${lambda.toExponential(1)} of the full one shrinks the correction (θ ${theta.toPrecision(3)}); worst row ${m.worst.row}, residual ${m.worst.F}`, diagnostics };
      }
    } else stalled = 0;
    diagnostics.factorizations = (diagnostics.factorizations ?? 0) + op.diagnostics.factorizations;
    diagnostics.refinementSteps = (diagnostics.refinementSteps ?? 0) + op.diagnostics.refinementSteps;
    u.set(tu); uLo.set(tuLo);
    for (const k of EVALUATED) ws[k].set(trial[k]);
    m = tm;
    diagnostics.iterations = it + 1;
    if (lambda < 1) diagnostics.dampedSteps++;
    diagnostics.history.push({ lambda, theta, worst: m.worst.ratio });
  }
}

/** A steady state at the controls: from `state`, or cold; converged, or a reason. */
export function solve(model, state, controls = {}, options = {}) {
  if (state && state.modelKey !== model.key) throw new RangeError(`solve: the state is another model's (${state.modelKey}, not ${model.key})`);
  // (the ramp below re-drives by voltages alone: a current drive must not reach it)
  if (model.drive(controls).kinds.some((k) => k !== 'V')) return { ok: false, reason: 'a current drive is not in the 2.0 slice\'s steady solve (its laws are: driveFacts)', diagnostics: {} };
  const Vhat = vhat(model, controls);
  const warm = state ? newton(model, state, controls, options) : null;
  if (warm?.ok) return warm;
  // cold, holding what the state held where there is one (its laws' targets: a closed salt's
  // inventory must not fall back to its c0 because a warm start failed)
  // (a start the slice can't make is a reason, not a throw)
  const cold = (V) => ({ ...coldStart(model, V), ...(state && { targets: state.targets, time: state.time }) });
  const attempt = (V, c, o) => {
    let start;
    try {
      start = cold(V);
    } catch (error) {
      if (error.name !== 'StartError') throw error;
      return { ok: false, reason: `the cold start: ${error.message}`, diagnostics: {} };
    }
    return newton(model, start, c, o);
  };
  let result = attempt(Vhat, controls, options);
  if (result.ok) return result;
  if (warm) result = { ...result, reason: `from the state: ${warm.reason}; cold: ${result.reason}` };
  // a ramp from equilibrium: every terminal at the first's voltage, then toward the controls
  const V = model.terminals.map((t, k) => Vhat[k] * model.VT);
  if (V.every((v) => v === V[0])) return result;
  const at = (f) => ({ V: Object.fromEntries(model.terminals.map((t, k) => [t.name, V[0] + f * (V[k] - V[0])])) });
  const first = at(0);
  let base = attempt(vhat(model, first), first, options);
  if (!base.ok) return { ...result, reason: `${result.reason}; and from equilibrium: ${base.reason}` };
  let f = 0, step = 0.125, steps = 0, retryAt = 0, firstRefusal;
  while (f < 1) {
    const next = Math.min(1, f + step);
    const r = runNewton(model, base.state, at(next), options, !!firstRefusal);
    steps++;
    if (r.ok) { base = r; f = next; step = Math.min(0.5, step * 2); continue; }
    step /= 2;
    if (step >= 1e-4 && steps - retryAt <= 200) continue;
    if (firstRefusal) return firstRefusal;
    const refusal = { ...r, reason: `the drive ramp stalled at ${(100 * f).toFixed(2)}% of the way to the controls: ${r.reason}` };
    // The global identities already give a diagnosis for this state. Retry
    // only a failure to converge the Newton iteration on the ramp.
    if (r.diagnostics.identities) return refusal;
    const { u, uLo, driveSample } = base.state;
    const ws = evaluate(model, u, uLo, driveSample, workspace(model));
    const laws = lawsOf(model, model.drive(first), stateFacts(model.layout, model.facts, ws).amounts, ws.amount);
    if (!islandsOf(model.layout, ws, new Set(laws.map(law => law.row)), ISLAND_RATIO).length) return refusal;
    firstRefusal = refusal;
    retryAt = steps;
    step = 0.125;
  }
  return { ...base, diagnostics: { ...base.diagnostics, ramp: steps, ...(firstRefusal && { islandRetry: steps - retryAt }) } };
}
