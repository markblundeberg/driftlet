// Private Newton kernel for a transient equation or its startup projection. The equation fills
// preallocated residuals, gross term magnitudes and potential sensitivities from one assembly,
// and binds the linearization at that sample. Trial evaluations never overwrite the current
// factor. A result is accepted only after both the row tests and the measured correction pass.
// measure is a pure function of the sample (its evaluation, the equation's residual at it, and the
// rows' floors), so an accepted trial hands x its point together with its evaluation and measured
// rows (adopt) rather than measuring the same point again: the state a re-measure would leave, bit
// for bit (43% of the CV's assemblies were such repeats). The equation's own work arrays are left as
// the trial's residual wrote them, which is the residual at x.
// Only the correction Newton would stop on is refined: each correction is the factor's answer from
// one substitution, unmeasured (Newton corrects its own linear error), and where the rows pass and
// that answer is within stepTol, the correction is solved again refined (to rtol 1e-13 of each row's
// terms past the rows' floors, as every correction was before), and the refined one decides and
// polishes the point. A refined solve whose rows pass at its first measure returns the factor's answer
// itself, so this moves no result where no correction needed refinement; a line search that finds no
// step along the factor's answer searches again along the refined correction before saying it stalled.
// opts.chordFinish: true (off by default) confirms a point that passes its rows after a full step by
// the chord correction, the last factor's, where that is below 1e-3 of stepTol and a quarter of the
// step before it, instead of a new factorization (a third of advance's factorizations). It isn't
// safe in general, so it is asked for: where the Jacobian moved a lot since the factor (the Fe cell
// held past its fold, its diffuse layers past their e^600 cap at −97 V) the chord read 1e-12 where a
// fresh factor said the point wasn't converged, and the run went on to −163 V at t = 0.3 s instead of
// stalling at 0.2155 s and saying V diverges; no test on the chord itself sees a Jacobian that moved.
// run(eqn, x, floorTol): a time step's Newton (advance's) also converges at its floor where it would
// otherwise exceed maxIterations, its rows passing and its corrections stalled within floorTol (1.x's
// round-off convergence; below).
// The returned run keeps its last factor as run.op (live until its plan is bound again): advance's
// carried error back-substitutes through the step's own matrix (advance.js, carried error). (After a
// chord finish, asked for, that is the factor at the iteration before the accepted point.)
import { countFactor } from './ladders.js';
import { evaluate, workspace, EVALUATED } from './assemble.js';
import { addToState } from './kernels/state.js';
import { rowFloor } from './row-floor.js';
import { overflowReason } from './conditions.js';

export function sample(model) {
  return {
    u: new Float64Array(model.layout.n),
    uLo: new Float64Array(model.layout.n),
    V: new Float64Array(model.layout.drives),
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
  // (a terminal's V̂ is a potential in thermal units too, as steady's and branch's norms count it: left
  // out, a held current's jump through an exponential link, whose Newton moves V̂ alone once φ̂ has
  // settled, measured its corrections as φ̂'s rounding, 6e-16, and the line search's monotonicity
  // test refused every step of a residual converging quadratically: "Newton stalled at the voltage
  // of contact 'right'", at any maxIterations)
  const potential = Uint8Array.from(L.kind, (k) => Number(k === 'phi' || k === 'level' || k === 'V'));
  const rhs = new Float64Array(equationSize), atol = new Float64Array(equationSize), delta = new Float64Array(equationSize);
  const other = new Float64Array(equationSize), next = new Float64Array(equationSize), limit = new Float64Array(equationSize);
  const solveOptions = { atol, rtol: 1e-13, xtol: Infinity }, quickOptions = { refine: false };
  const finishOptions = { atol, rtol: 1e-13, xtol: Infinity, answered: true };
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

  // (most: the iterations a run still on its way past maxIterations may take, a jump's: advance.js JUMP_ITERATIONS)
  const run = function run(eqn, x, floorTol = 0, most = opts.maxIterations) {
    run.op = null;
    run.nearRoundoff = false;
    trial.V.set(x.V);
    let previous = measure(eqn, x, rhs, atol);
    // (the factor's corrections at the iterations whose rows passed, in a row: Newton's floor, below)
    const floor = [];
    // (the iterations in a row, to this one, whose rows passed: a retry's cue, below)
    let passing = 0;
    if (previous === Infinity) return overflowReason(model, x.u, x.uLo, x.V, 'the starting assembly overflows');
    // (the last iteration's factor, still live (nothing has bound the plan since), and its correction's size)
    let chord = null, chordFrom = Infinity;
    for (let it = 0; it < most; it++) {
      // A point that passes its rows is confirmed by its correction alone. A third of all
      // factorizations were taken for that, at the point a full step had just reached: the chord
      // correction, the last factor's, measures it there instead, where it is below 1e-3 of
      // stepTol and a quarter of the step before it; else the point is factored as before. (The
      // chord's correction can differ from Newton's by its own size where the factor's point moved
      // the Jacobian a lot (a thyristor's blocking leg): admitted at stepTol/2 it left each step
      // ~stepTol off, against the quadratic finish's ~0, and the consistency harness's decay, from
      // a 1e-7 kick at stepTol 1e-13, read 3.0e-4 off where Newton's read 2e-5. At 1e-3 of stepTol
      // that is a thousandth of stepTol at worst, and the harness reads Newton's to the bit.)
      if (chord && previous <= 1 && opts.chordFinish === true) {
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
        run.op = op;
        countFactor(op);
        diagnostics.factorizations++;
        op.solve(rhs, delta, quickOptions);
        diagnostics.iterations++;
      } catch (error) {
        return `the step matrix: ${error.message}`;
      }
      let size = norm(delta), refined = false;
      // the correction refined, as every correction was before (its own measure, to rtol 1e-13 of
      // each row's terms past the rows' floors): null, or why it couldn't be
      const refine = () => {
        refined = true;
        try {
          // (delta still holds the factor's answer to rhs: refined from there)
          const report = op.solve(rhs, delta, finishOptions);
          if (!report.ok) return `linear correction ${report.reason} at ${rowName(eqn)} (backward error ${report.backward})`;
        } catch (error) {
          return `the step matrix: ${error.message}`;
        }
        size = norm(delta);
        return null;
      };
      // Only the correction Newton would stop on is refined: where the rows pass and the factor's
      // own answer is within stepTol, the refined correction decides, as before, and polishes the
      // point (finish). The others are the factor's answers unmeasured: Newton corrects its own
      // linear error, and a refined solve on every correction was a quarter of the CV's time.
      if (previous <= 1 && size <= opts.stepTol) {
        const why = refine();
        if (why) return why;
        if (size <= opts.stepTol) return finish(eqn, x);
      }
      // Newton's floor (a time step's, floorTol > 0: 1.x's round-off convergence, src/newton.js 6),
      // only where Newton would otherwise give up, at its last iteration: every run that converged
      // before converges as it did. The rows pass, but the correction no longer shrinks: it is the
      // round-off of rows already within their floors, carried into a mode they barely see. (On a Ge
      // bar's 5 µm cells, 33 Debye lengths, below the dielectric time ε/σ ≈ 2 ps the mode moving φ and
      // both levels together at fixed amounts is held by ε/Δx² alone: its correction sits at ~2e-9
      // thermal units, the rows at 0.004 of their floors, for every iteration, over stepTol 1e-9, and
      // the steps would shrink to 1e-21 s.) Where the last four iterations' rows passed,
      // each correction within floorTol, and two of them didn't shrink 4× from the two before, the
      // correction is refined and decides: within floorTol, converged at the floor, counted
      // (diagnostics.newtonFloor, the largest newtonFloorLargest). (Taken earlier, at three in a row
      // that didn't shrink 4× each, it took the open base's linear tail, 0.26 an iteration, for a
      // floor, 2e-8 RT off, and a MOS kick's plateau that crossed under stepTol later.)
      if (previous <= 1 && floorTol > 0 && size <= floorTol) floor.push(size);
      else floor.length = 0;
      const k = floor.length;
      // The caller can retry these rows in a less noisy form even when a dip in the
      // corrections prevents the round-off finish (advance.js: Gauss rows as their change over the
      // step, the start's residual carried, held to stepTol with no floor; the absolute rows still to
      // their row tolerance). The retry still has to converge. Whether the
      // corrections sit within floorTol doesn't decide it: four iterations whose rows all passed say
      // the rows can tell this point from no nearer one, whatever the correction reads. (Within
      // floorTol alone, the junctions of stress cases 23, 32 and 39 and cell 8 never retried: on a
      // device 1e5–1e6 Debye lengths long, its boxes up to 1e4 of them wide, the absolute Gauss row's
      // rounding, ε_mach of a box's charge F·Σ|z|c·Δx, moves the mode that shifts φ and each level by
      // z·δ at fixed amounts, held by ε alone at steps far below ε/σ, by ε_mach·Δx·ℓ/λ_D² ≈ 4e-7–1.3e-6
      // RT, ℓ the distance to the held end, over floorTol's 3.2e-7: the rows at 1e-4–2.5e-3 of their
      // floors, the correction constant for 23 iterations, and every step there a coin flip, which the
      // stall stop read as "dt ≈ 2e-15 s converges, 4e-15 doesn't" at t ~ 1e-11 s, 1e-5 of ε/σ.)
      if (previous <= 1) passing++;
      else passing = 0;
      if (it === opts.maxIterations - 1 && passing >= 4) run.nearRoundoff = true;
      if (it === opts.maxIterations - 1 && k >= 4 && Math.min(floor[k - 1], floor[k - 2]) >= Math.min(floor[k - 3], floor[k - 4]) / 4) {
        if (!refined) {
          const why = refine();
          if (why) return why;
        }
        if (size <= floorTol) {
          if (size > opts.stepTol) {
            diagnostics.newtonFloor = (diagnostics.newtonFloor ?? 0) + 1;
            diagnostics.newtonFloorLargest = Math.max(diagnostics.newtonFloorLargest ?? 0, size);
          }
          return finish(eqn, x);
        }
      }
      chord = op; chordFrom = size;
      let accepted = false;
      for (;;) {
        // (at most 10 a step: in the potentials, or in what the equation says its step moves, its
        // laws' inputs for a jump's projection, where every potential may move together far further)
        let lambda = Math.min(1, 10 / (eqn.reach ? eqn.reach(delta) : size));
        for (let j = 0; j < (eqn.halvings ?? 12); j++, lambda /= 2) {
          propose(x, lambda);
          const ratio = measure(eqn, trial, next, limit);
          if (ratio === Infinity) continue;
          // (below λ ~ 1e-12 a share of λ/4 is under rounding, or near it: a step that short, toward where an exponential takes over,
          // is asked for a part in 1e12, which one that has got halfway there gives, the correction it began with under 1e24 RT)
          const bar = 1 - Math.max(lambda / 4, lambda < 1 && eqn.halvings ? 1e-12 : 0);
          if (ratio > 1 || lambda < 1) {
            try {
              const report = op.solve(next, other, refined ? solveOptions : quickOptions);
              if (!report.ok || !(bar < 1 && norm(other) <= bar * size)) continue;
            } catch {
              continue;
            }
          }
          accepted = true;
          previous = adopt(x, ratio);
          break;
        }
        if (accepted || refined) break;
        // (no step along the factor's own answer: the line search again along the refined correction,
        // which is what it searched along before, before Newton says it stalled)
        const why = refine();
        if (why) return why;
        if (previous <= 1 && size <= opts.stepTol) return finish(eqn, x);
      }
      if (!accepted) return `Newton stalled at ${rowName(eqn)}`;
    }
    return `Newton exceeded ${most} iterations at ${rowName(eqn)}`;
  };
  return run;
}
