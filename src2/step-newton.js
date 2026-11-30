// Private Newton kernel for a transient equation or its startup projection. The equation fills
// preallocated residuals, gross term magnitudes and potential sensitivities from one assembly,
// and binds the linearization at that sample. Trial evaluations never overwrite the current
// factor. A result is accepted only after both the row tests and the measured correction pass.
// measure is a pure function of the sample (its evaluation, the equation's residual at it, and the
// rows' floors), so an accepted trial hands x its point together with its evaluation and measured
// rows (adopt) rather than measuring the same point again: the state a re-measure would leave, bit
// for bit (43% of the CV's assemblies were such repeats). The equation's own work arrays are left as
// the trial's residual wrote them, which is the residual at x.
// A point that passes its rows after a full step is confirmed by the chord correction, the last
// factor's, where that is below 1e-3 of stepTol and a quarter of the step before it; the state then
// differs from a fresh factor's by what the two corrections differ by, at most about the chord's own
// size, a thousandth of stepTol (a third of advance's factorizations go). opts.chordFinish: false
// factors every point instead.
import { countFactor } from './ladders.js';
import { evaluate, workspace, EVALUATED } from './assemble.js';
import { addToState } from './kernels/state.js';
import { rowFloor } from './row-floor.js';
import { overflowReason } from './conditions.js';

export function sample(model) {
  return {
    u: new Float64Array(model.layout.n),
    uLo: new Float64Array(model.layout.n),
    V: new Float64Array(model.terminals.length),
    ws: workspace(model),
  };
}

// every entry finite (a loop: .every(Number.isFinite) boxed each entry, a tenth of a step's allocation)
function finite(a) {
  for (let k = 0; k < a.length; k++) if (a[k] - a[k] !== 0) return false;
  return true;
}

export function stepNewton(model, opts, diagnostics, equationSize = model.layout.n) {
  const L = model.layout;
  const n = L.n, trial = sample(model);
  const potential = Uint8Array.from(L.kind, (k) => Number(k === 'phi' || k === 'level'));
  const rhs = new Float64Array(equationSize), atol = new Float64Array(equationSize), delta = new Float64Array(equationSize);
  const other = new Float64Array(equationSize), next = new Float64Array(equationSize), limit = new Float64Array(equationSize);
  const solveOptions = { atol, rtol: 1e-13, xtol: Infinity };
  const factorOptions = { probe: false };

  function norm(v) {
    let size = 0;
    for (let k = 0; k < n; k++) if (potential[k]) size = Math.max(size, Math.abs(v[k]));
    return size;
  }

  let worstRow = 0;
  const rowName = eqn => eqn.rowName?.(worstRow) ?? L.keys[worstRow];
  function measure(eqn, x, out, floors) {
    evaluate(model, x.u, x.uLo, x.V, x.ws);
    if (!finite(x.ws.amount) || !finite(x.ws.rate)) return Infinity;
    eqn.residual(x);
    let worst = 0;
    for (let r = 0; r < equationSize; r++) {
      const f = eqn.F[r], scale = eqn.scale[r], sens = eqn.sensitivity[r];
      const tolerance = Number.MIN_VALUE + rowFloor(scale, sens, opts.rowTol, opts.levelTol);
      if (!Number.isFinite(f) || !Number.isFinite(tolerance)) return Infinity;
      floors[r] = tolerance;
      out[r] = -f;
      const ratio = Math.abs(f) / tolerance;
      if (ratio > worst) { worst = ratio; worstRow = r; }
    }
    // Replacing a physical row changes the linear system, not its
    // certification. Still require that row to pass its original floor.
    if (eqn.replaced) {
      const { rows, F, scale, sensitivity } = eqn.replaced;
      for (const r of rows) {
        const tolerance = Number.MIN_VALUE + rowFloor(scale[r], sensitivity[r], opts.rowTol, opts.levelTol);
        if (!Number.isFinite(F[r]) || !Number.isFinite(tolerance)) return Infinity;
        const ratio = Math.abs(F[r]) / tolerance;
        if (ratio > worst) { worst = ratio; worstRow = r; }
      }
    }
    return worst;
  }

  // x takes the trial's point, its evaluation and its measured rows (the trial was the last sample
  // the equation's residual read)
  function adopt(x, ratio) {
    x.u.set(trial.u);
    x.uLo.set(trial.uLo);
    for (const k of EVALUATED) x.ws[k].set(trial.ws[k]);
    rhs.set(next);
    atol.set(limit);
    return ratio;
  }

  function propose(x, lambda) {
    trial.u.set(x.u);
    trial.uLo.set(x.uLo);
    addToState(trial.u, trial.uLo, delta, lambda);
  }

  // Converged at x with the correction delta in hand: polish with it (this also resolves multiplier
  // changes when the potentials themselves were converged), and judge the identities.
  function finish(eqn, x) {
    propose(x, 1);
    const polished = measure(eqn, trial, next, limit);
    if (polished <= 1) adopt(x, polished);
    else measure(eqn, x, rhs, atol);
    return eqn.check(x, delta);
  }

  return function run(eqn, x) {
    trial.V.set(x.V);
    let previous = measure(eqn, x, rhs, atol);
    if (previous === Infinity) return overflowReason(model, x.u, x.uLo, x.V, 'the starting assembly overflows');
    // (the last iteration's factor, still live (nothing has bound the plan since), and its correction's size)
    let chord = null, chordFrom = Infinity;
    for (let it = 0; it < opts.maxIterations; it++) {
      // A point that passes its rows is confirmed by its correction alone. A third of all
      // factorizations were taken for that, at the point a full step had just reached: the chord
      // correction, the last factor's, measures it there instead, where it is below 1e-3 of
      // stepTol and a quarter of the step before it; else the point is factored as before. (The
      // chord's correction can differ from Newton's by its own size where the factor's point moved
      // the Jacobian a lot (a thyristor's blocking leg): admitted at stepTol/2 it left each step
      // ~stepTol off, against the quadratic finish's ~0, and the consistency harness's decay, from
      // a 1e-7 kick at stepTol 1e-13, read 3.0e-4 off where Newton's read 2e-5. At 1e-3 of stepTol
      // that is a thousandth of stepTol at worst, and the harness reads Newton's to the bit.)
      if (chord && previous <= 1 && opts.chordFinish !== false) {
        let ok = false;
        try {
          ok = chord.solve(rhs, delta, solveOptions).ok;
        } catch {}
        const size = ok ? norm(delta) : Infinity;
        if (size <= 1e-3 * opts.stepTol && size <= chordFrom / 4) {
          diagnostics.chordFinishes = (diagnostics.chordFinishes ?? 0) + 1;
          return finish(eqn, x);
        }
      }
      let op;
      try {
        op = eqn.bind(x);
        op.factor(factorOptions);
        countFactor(op);
        diagnostics.factorizations++;
        const report = op.solve(rhs, delta, solveOptions);
        diagnostics.iterations++;
        if (!report.ok) return `linear correction ${report.reason} at ${rowName(eqn)} (backward error ${report.backward})`;
      } catch (error) {
        return `the step matrix: ${error.message}`;
      }
      const size = norm(delta);
      if (previous <= 1 && size <= opts.stepTol) return finish(eqn, x);
      chord = op; chordFrom = size;
      // (at most 10 a step: in the potentials, or in what the equation says its step moves, its
      // laws' inputs for a jump's projection, where every potential may move together far further)
      let lambda = Math.min(1, 10 / (eqn.reach ? eqn.reach(delta) : size)), accepted = false;
      for (let j = 0; j < 12; j++, lambda /= 2) {
        propose(x, lambda);
        const ratio = measure(eqn, trial, next, limit);
        if (ratio === Infinity) continue;
        const bar = 1 - lambda / 4;
        if (ratio > 1 || lambda < 1) {
          try {
            const report = op.solve(next, other, solveOptions);
            if (!report.ok || !(bar < 1 && norm(other) <= bar * size)) continue;
          } catch {
            continue;
          }
        }
        accepted = true;
        previous = adopt(x, ratio);
        break;
      }
      if (!accepted) return `Newton stalled at ${rowName(eqn)}`;
    }
    return `Newton exceeded ${opts.maxIterations} iterations at ${rowName(eqn)}`;
  };
}
