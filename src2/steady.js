// The steady solve: damped Newton on the bound operator. newton(model, start, controls, options)
// → { ok: true, state, diagnostics } | { ok: false, reason, diagnostics }; it never returns an
// unconverged state as a solution.
//
// The equations: every physical row F(x) = 0, except that each conserved combination w (the
// drive's facts) replaces one balance row of its support, through the operator's law mechanism,
// by its amount wᵀS(x) = target, the target read once from the starting state. Every replaced
// row is still checked at the end against its combination's scale (the discarded equation must
// telescope). Steps: solve K δ = −F (refined against the operator's true residual, each row to
// its own floor), scale δ so no potential moves more than maxStep thermal units, then halve
// until Deuflhard's natural monotonicity test passes: the simplified correction K⁻¹F(x + λδ),
// with the same factorization, shrinks to θ ≤ 1 − λ/4 of δ in the largest potential's change.
// It is affine-invariant, so no row scaling decides a step (a residual merit Σ(F_r/J_r)² let
// a slow reaction under fast diffusion look converged while the inventory moved 37% per step).
// Converged: every row within rtol of the sum of its contributions' magnitudes, or within atolRT
// thermal units of its sensitivity, each law within lawTol of its amount, and the Newton
// correction at that point below stepTol thermal units in every potential (a residual test
// alone can't see a slow mode, a floating island's level). maxStalls steps in a row at the
// smallest damping end the solve with a reason.
//
// solve(model, state, controls, options) adds the policy: from the state where one is given,
// then cold (keeping the state's held amounts), and where that fails at a drive away from
// equilibrium, a ramp from every terminal at the first's voltage, halving its steps where one
// fails. A state from another model is refused. The returned state owns its buffers.
import { compileOperator } from './operator.js';
import { evaluate, workspace } from './assemble.js';
import { addToState } from './kernels/state.js';
import { addTerm } from './kernels/sum.js';
import { lawRows, stateFacts } from './facts.js';
import { coldStart } from './start.js';

const OPTIONS = {
  maxIterations: 200, maxStep: 10, rtol: 1e-11, atolRT: 1e-13, lawTol: 1e-12, stepTol: 1e-8, kirchhoffTol: 1e-6, minDamping: 1 / 1024, maxStalls: 8,
  solveTolerances: [1e-12, 1e-8], trace: null, // trace({ it, lambda, theta, worst }) on each trial step
};

// One linear solve, refined to the tighter of the tolerances it reaches (an inexact direction
// serves Newton: against the operator's difference-form scale, a double correction whose
// neighbouring entries nearly cancel stalls at G·ulp(δ), above the default 1e-13 at a cold
// start's large uniform shifts). The rtol reached, or the reason it failed.
function direction(op, rhs, out, atol, opts) {
  for (const rtol of opts.solveTolerances) {
    try {
      op.solve(rhs, out, { rtol, atol });
      return rtol;
    } catch (error) {
      if (!/refinement failed/.test(error.message)) return error.message;
    }
  }
  return `refinement failed at every tolerance down to ${opts.solveTolerances.at(-1)}`;
}

// The laws a drive implies, bound to stores: each a weighted list of amounts and the row it takes.
export function lawsOf(model, drive, amounts, storeAmounts) {
  const L = model.layout, D = model.facts;
  const rows = lawRows(L, D, drive.conserved, amounts, storeAmounts);
  return drive.conserved.map((w, j) => {
    const terms = [];
    for (const st of L.stores) {
      if (st.row < 0) continue;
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

function planOf(model, laws) {
  const L = model.layout;
  return compileOperator({
    sizes: L.sizes, border: 0, J: L.stencils.J, M: L.stencils.M,
    laws: laws.map((law) => ({ row: law.row, local: law.local, forms: law.terms.flatMap(({ store }) => store.inputs.map((x) => x.form)) })),
  });
}

function lawSlopes(laws, ws) {
  const out = [];
  for (const law of laws) for (const { store, weight } of law.terms) for (let k = 0; k < store.inputs.length; k++) out.push(weight * ws.slopes[store.offset + k]);
  return out;
}

const vhat = (model, controls) => Float64Array.from(model.terminals, (t) => (controls.V?.[t.name] ?? t.V) / model.VT);

// Residuals against their tolerances: the worst row, the laws' residuals, and whether all pass.
function measure(model, ws, laws, targets, replaced, opts) {
  const L = model.layout, { F, scale, rowJ } = ws, two = new Float64Array(2);
  let worst = { ratio: 0 }, ok = true;
  for (let r = 0; r < L.n; r++) {
    if (replaced.has(r)) continue;
    const limit = opts.rtol * scale[r] + opts.atolRT * rowJ[r];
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
  for (const c of model.layout.channels) {
    if (!c.terminal?.charge) continue;
    I[c.terminal.index] += F * c.terminal.charge * (c.slot >= 0 ? u[c.slot] : ws.rate[c.index]);
    // what the last correction would still move it by (a computed exchange: its slopes along δ)
    if (c.slot >= 0) dI[c.terminal.index] += F * c.terminal.charge * delta[c.slot];
    else if (c.law) {
      let d = 0;
      c.inputs.forEach((x, k) => { for (let j = 0; j < x.form.slots.length; j++) d += ws.slopes[c.offset + k] * x.form.weights[j] * delta[x.form.slots[j]]; });
      dI[c.terminal.index] += F * c.terminal.charge * d;
    }
  }
  let sum = 0, size = 0, floor = 0;
  for (let t = 0; t < I.length; t++) { sum += I[t]; size += Math.abs(I[t]); floor += Math.abs(dI[t]); }
  if (Math.abs(sum) <= opts.kirchhoffTol * size + 10 * floor) return null;
  return `Kirchhoff fails at the converged rows: the terminal currents ${Array.from(I, (v) => v.toExponential(4)).join(', ')} A/m² add to ${sum.toExponential(3)}. ` +
    'A part of the device whose level only weak leaks set (an island) is beyond what each row\'s test can see, and beyond the slice';
}

export function newton(model, start, controls, options = {}) {
  const opts = { ...OPTIONS, ...options };
  const L = model.layout, drive = model.drive(controls), Vhat = vhat(model, controls);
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
  const plan = planOf(model, laws);
  const potential = Uint8Array.from(L.kind, (k) => (k === 'phi' || k === 'level' ? 1 : 0));
  const diagnostics = { iterations: 0, factorizations: 0, refinementSteps: 0, dampedSteps: 0, laws: laws.length, history: [] };
  const rhs = new Float64Array(plan.size), delta = new Float64Array(plan.size), atol = new Float64Array(plan.size);
  const simplified = new Float64Array(plan.size);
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
    const op = plan.bind({ J: ws.coefJ, M: ws.coefM, laws: lawSlopes(laws, ws), a: 1, b: 0 });
    // Each row's floor: what Newton itself accepts there, its convergence tolerance. A direction
    // off by less moves no row past it; a double correction reaches about ulp(δ)·J_r, below it.
    for (let r = 0; r < L.n; r++) atol[r] = opts.rtol * ws.scale[r] + opts.atolRT * ws.rowJ[r];
    for (const r of replaced) atol[r] = opts.atolRT;
    let y = L.n;
    laws.forEach((law, j) => { atol[law.local ? law.row : y++] = opts.lawTol * Math.abs(targets[j]); });
    plan.packRhs(ws.F.map((v) => -v), m.lawResidual, rhs);
    const solved = direction(op, rhs, delta, atol, opts);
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
      const bad = telescopes(model, ws, laws, opts);
      if (bad) return { ok: false, reason: `the balance ${bad.row}, replaced by its conservation law, doesn't telescope at the solution: residual ${bad.F}, allowed ${bad.limit}`, diagnostics };
      const k = kirchhoff(model, u, ws, delta, opts);
      if (k) return { ok: false, reason: k, diagnostics };
      const state = { modelKey: model.key, u, uLo, targets, status: 'steady', controls: { V: Object.fromEntries(model.terminals.map((t, k) => [t.name, Vhat[k] * model.VT])) } };
      return { ok: true, state, diagnostics: { ...diagnostics, worst: m.worst, lastCorrection: size } };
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
      plan.packRhs(trial.F.map((v) => -v), tm.lawResidual, rhs);
      const ok = direction(op, rhs, simplified, atol, opts);
      theta = typeof ok === 'string' ? Infinity : norm(simplified) / size;
      if (opts.trace) opts.trace({ it, lambda, theta, worst: tm.worst });
      if (theta <= 1 - lambda / 4) { accepted = true; break; }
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
    for (const k of ['Fhi', 'Flo', 'F', 'S', 'scale', 'rowJ', 'slopes', 'coefJ', 'coefM', 'rate', 'amount']) ws[k].set(trial[k]);
    m = tm;
    diagnostics.iterations = it + 1;
    if (lambda < 1) diagnostics.dampedSteps++;
    diagnostics.history.push({ lambda, theta, worst: m.worst.ratio });
  }
}

/** A steady state at the controls: from `state`, or cold; converged, or a reason. */
export function solve(model, state, controls = {}, options = {}) {
  if (state && state.modelKey !== model.key) throw new RangeError(`solve: the state is another model's (${state.modelKey}, not ${model.key})`);
  const Vhat = vhat(model, controls);
  const warm = state ? newton(model, state, controls, options) : null;
  if (warm?.ok) return warm;
  // cold, holding what the state held where there is one (its laws' targets: a closed salt's
  // inventory must not fall back to its c0 because a warm start failed)
  const cold = (V) => ({ ...coldStart(model, V), ...(state && { targets: state.targets }) });
  let result = newton(model, cold(Vhat), controls, options);
  if (result.ok) return result;
  if (warm) result = { ...result, reason: `from the state: ${warm.reason}; cold: ${result.reason}` };
  // a ramp from equilibrium: every terminal at the first's voltage, then toward the controls
  const V = model.terminals.map((t, k) => Vhat[k] * model.VT);
  if (V.every((v) => v === V[0])) return result;
  const at = (f) => ({ V: Object.fromEntries(model.terminals.map((t, k) => [t.name, V[0] + f * (V[k] - V[0])])) });
  const first = at(0);
  let base = newton(model, cold(vhat(model, first)), first, options);
  if (!base.ok) return { ...result, reason: `${result.reason}; and from equilibrium: ${base.reason}` };
  let f = 0, step = 0.125, steps = 0;
  while (f < 1) {
    const next = Math.min(1, f + step);
    const r = newton(model, base.state, at(next), options);
    steps++;
    if (r.ok) { base = r; f = next; step = Math.min(0.5, step * 2); continue; }
    step /= 2;
    if (step < 1e-4 || steps > 200) return { ...r, reason: `the drive ramp stalled at ${(100 * f).toFixed(2)}% of the way to the controls: ${r.reason}` };
  }
  return { ...base, diagnostics: { ...base.diagnostics, ramp: steps } };
}
