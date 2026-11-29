// Private Newton kernel for a transient equation or its startup projection. The equation fills
// preallocated residuals, gross term magnitudes and potential sensitivities from one assembly,
// and binds the linearization at that sample. Trial evaluations never overwrite the current
// factor. A result is accepted only after both the row tests and the measured correction pass.
import { evaluate, workspace } from './assemble.js';
import { addToState } from './kernels/state.js';
import { rowFloor } from './row-floor.js';

export function sample(model) {
  return {
    u: new Float64Array(model.layout.n),
    uLo: new Float64Array(model.layout.n),
    V: new Float64Array(model.terminals.length),
    ws: workspace(model),
  };
}

export function stepNewton(model, opts, diagnostics) {
  const L = model.layout;
  const n = L.n, trial = sample(model);
  const potential = Uint8Array.from(L.kind, (k) => Number(k === 'phi' || k === 'level'));
  const rhs = new Float64Array(n), atol = new Float64Array(n), delta = new Float64Array(n);
  const other = new Float64Array(n), next = new Float64Array(n), limit = new Float64Array(n);
  const solveOptions = { atol, rtol: 1e-13, xtol: Infinity };
  const factorOptions = { probe: false };

  function norm(v) {
    let size = 0;
    for (let k = 0; k < n; k++) if (potential[k]) size = Math.max(size, Math.abs(v[k]));
    return size;
  }

  let worstRow = 0;
  function measure(eqn, x, out, floors) {
    evaluate(model, x.u, x.uLo, x.V, x.ws);
    if (!x.ws.amount.every(Number.isFinite) || !x.ws.rate.every(Number.isFinite)) return Infinity;
    eqn.residual(x);
    let worst = 0;
    for (let r = 0; r < n; r++) {
      const f = eqn.F[r], scale = eqn.scale[r], sens = eqn.sensitivity[r];
      const tolerance = Number.MIN_VALUE + rowFloor(scale, sens, opts.rowTol, opts.levelTol);
      if (!Number.isFinite(f) || !Number.isFinite(tolerance)) return Infinity;
      floors[r] = tolerance;
      out[r] = -f;
      const ratio = Math.abs(f) / tolerance;
      if (ratio > worst) { worst = ratio; worstRow = r; }
    }
    return worst;
  }

  function propose(x, lambda) {
    trial.u.set(x.u);
    trial.uLo.set(x.uLo);
    addToState(trial.u, trial.uLo, delta, lambda);
  }

  return function run(eqn, x) {
    trial.V.set(x.V);
    let previous = measure(eqn, x, rhs, atol);
    if (previous === Infinity) return 'the starting assembly overflows';
    for (let it = 0; it < opts.maxIterations; it++) {
      let op;
      try {
        op = eqn.bind(x);
        op.factor(factorOptions);
        diagnostics.factorizations++;
        const report = op.solve(rhs, delta, solveOptions);
        diagnostics.iterations++;
        if (!report.ok) return `linear correction ${report.reason} at ${L.keys[worstRow]} (backward error ${report.backward})`;
      } catch (error) {
        return `the step matrix: ${error.message}`;
      }
      const size = norm(delta);
      if (previous <= 1 && size <= opts.stepTol) {
        // Polish with the correction already in hand. This also resolves multiplier changes
        // when the potentials themselves were converged.
        propose(x, 1);
        if (measure(eqn, trial, next, limit) <= 1) {
          x.u.set(trial.u);
          x.uLo.set(trial.uLo);
        }
        measure(eqn, x, rhs, atol);
        return eqn.check(x, delta);
      }
      let lambda = Math.min(1, 10 / size), accepted = false;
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
        x.u.set(trial.u);
        x.uLo.set(trial.uLo);
        previous = measure(eqn, x, rhs, atol);
        break;
      }
      if (!accepted) return `Newton stalled at ${L.keys[worstRow]}`;
    }
    return `Newton exceeded ${opts.maxIterations} iterations at ${L.keys[worstRow]}`;
  };
}
