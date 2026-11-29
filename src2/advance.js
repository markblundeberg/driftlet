// advance(model, state, drive, options) integrates to t1 and returns {ok, state, diagnostics}
// or {ok: false, reason, diagnostics}. A null state is projected at t0. A supplied state keeps
// its physical charge and controls at t0. The only slice drive is {V: {left, right}} in volts;
// drive(time, side) samples it ('left' on arrival at a breakpoint, 'right' otherwise).
//
// method: 'bdf2' (default) or 'be'. BDF2 starts with BE and uses ratios up to 2. With step
// supplied the driver takes fixed, clipped steps (a failed solve is refused). Otherwise the
// endpoint error is estimated against two half steps in the same time formula. The norm
// includes storage, potentials and terminal currents, with scales rtol, atol (thermal units),
// amountAtol (mol/m²), currentAtol (A/m²). Rejected trials never change accepted history.
// Set breakpoints to every drive kink/jump. The first step after an edge uses BE. Across a
// prescribed voltage jump that step's current includes the impulse divided by the step size.
// The error test skips that singular current at the edge and still checks its state.
//
// A returned state includes the last step's terminal currents and their estimated numerical
// resolution in A/m². It owns its buffers and one previous sample at most. It is structured-cloneable
// and can be passed back for BDF2 history. No state is returned on failure. A zero-length call
// initializes and qualifies the state without advancing. Each interval owns its work arrays.
import { evaluate } from './assemble.js';
import { sample, stepNewton } from './step-newton.js';
import { projectStart } from './step-start.js';
import { storagePlan } from './storage.js';
import { stepEquation } from './step-equation.js';
import { stateFacts } from './facts.js';
import { addTerm } from './kernels/sum.js';

const OPTIONS = {
  method: 'bdf2', rtol: 1e-4, atol: 1e-7, amountAtol: 1e-30, currentAtol: 1e-10,
  maxStep: Infinity, minStep: 0, maxAttempts: 10000, maxIterations: 24,
  rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8,
};

function optionsProblem(o) {
  if (o.method !== 'be' && o.method !== 'bdf2') return `unknown time formula ${o.method}`;
  if (!(Number.isFinite(o.t0) && Number.isFinite(o.t1) && o.t1 >= o.t0 && Number.isFinite(o.t1 - o.t0))) return 't0 and t1 must define a finite forward interval';
  for (const k of ['rtol', 'atol', 'amountAtol', 'currentAtol', 'minStep', 'rowTol', 'levelTol', 'stepTol', 'balanceTol']) {
    if (!(Number.isFinite(o[k]) && o[k] >= 0)) return `${k} must be finite and nonnegative`;
  }
  for (const k of ['step', 'initialStep']) {
    if (o[k] !== undefined && !(Number.isFinite(o[k]) && o[k] > 0)) return `${k} must be finite and positive`;
  }
  if (typeof o.maxStep !== 'number' || !(o.maxStep > 0) || o.minStep > o.maxStep) return 'invalid minStep or maxStep';
  for (const k of ['maxAttempts', 'maxIterations']) {
    if (!(Number.isSafeInteger(o[k]) && o[k] > 0)) return `${k} must be a positive integer`;
  }
  return null;
}

function validPair(point, n) {
  return point.u instanceof Float64Array && point.uLo instanceof Float64Array &&
    point.u.length === n && point.uLo.length === n && point.u.every(Number.isFinite) && point.uLo.every(Number.isFinite);
}

function sameV(a, b) {
  for (let t = 0; t < a.length; t++) if (a[t] !== b[t]) return false;
  return true;
}

export function advance(model, state, drive = {}, options = {}) {
  const opts = { ...OPTIONS, t0: state?.time ?? 0, ...options };
  const { t0, t1, method } = opts, fixed = opts.step !== undefined;
  const diagnostics = {
    accepted: 0, rejected: 0, be: 0, bdf2: 0, iterations: 0, factorizations: 0, conservationError: 0,
    lastError: null, lastTime: t0, lastRejection: null,
  };
  const fail = (reason) => ({ ok: false, reason, diagnostics });
  const invalid = optionsProblem(opts);
  if (invalid) return fail(invalid);
  const L = model.layout;
  if (state && (state.modelKey !== model.key || !validPair(state, L.n))) return fail('the starting state does not match this model');
  if (state?.time !== undefined && state.time !== t0) return fail('t0 does not match the starting state’s time');
  if (opts.breakpoints !== undefined && (!Array.isArray(opts.breakpoints) || !opts.breakpoints.every(Number.isFinite))) {
    return fail('breakpoints must be an array of finite times');
  }
  const edges = [...new Set(opts.breakpoints ?? [])].filter((t) => t >= t0 && t <= t1).sort((a, b) => a - b);
  const sampleDrive = (V, time, side) => setDrive(V, typeof drive === 'function' ? drive(time, side) : drive);
  function setDrive(V, controls) {
    if (!controls || typeof controls !== 'object') throw new RangeError('advance: each drive sample must be a control object');
    for (let k = 0; k < model.terminals.length; k++) {
      const term = model.terminals[k];
      if ((controls.kind?.[term.name] ?? 'V') !== 'V') throw new RangeError('a current drive is not in the 2.0 slice’s transient solve');
      const value = (controls.V?.[term.name] ?? term.V) / model.VT;
      if (!Number.isFinite(value)) throw new RangeError(`advance: nonfinite voltage at ${term.name}`);
      V[k] = value;
    }
  }

  let old = sample(model), older = sample(model), candidate = sample(model);
  const middle = fixed ? null : sample(model), fine = fixed ? null : sample(model);
  const nextV = new Float64Array(model.terminals.length), coarseI = new Float64Array(nextV.length);
  const coarseD = new Float64Array(nextV.length), coarseSupply = new Float64Array(nextV.length);
  const project = stepNewton(model, opts, diagnostics);
  let changes, eqn, dtLast = 0, lastStep = 0, time = t0, switched = false;
  let coarseFloor = 0, currentResolution = 0;
  function qualify(point) {
    evaluate(model, point.u, point.uLo, point.V, point.ws);
    const { ws } = point;
    if (!ws.F.every(Number.isFinite) || !ws.amount.every(Number.isFinite) ||
      !ws.rate.every(Number.isFinite)) return 'overflows a rate or an amount';
    for (let r = 0; r < L.n; r++) {
      if (L.rowKind[r] !== 'balance' && Math.abs(ws.F[r]) >
        opts.rowTol * ws.scale[r] + opts.levelTol * ws.rowJ[r] + Number.MIN_VALUE) {
        return `is algebraically inconsistent at ${L.keys[r]}`;
      }
    }
    return null;
  }
  try {
    sampleDrive(nextV, t0, 'right');
    if (!state) {
      old.V.set(nextV);
      const reason = projectStart(model, old, project);
      if (reason) return fail(`the Gauss-consistent start: ${reason}`);
    } else {
      if (state.driveSample !== undefined) {
        if (!(state.driveSample instanceof Float64Array) || state.driveSample.length !== nextV.length ||
          !state.driveSample.every(Number.isFinite)) return fail('invalid accepted drive sample');
        old.V.set(state.driveSample);
      } else setDrive(old.V, state.controls ?? {});
      old.u.set(state.u);
      old.uLo.set(state.uLo);
      const invalidStart = qualify(old);
      if (invalidStart) return fail(`the starting state ${invalidStart}`);
      switched = !sameV(old.V, nextV);
      if (state.history) {
        const { previous, step } = state.history;
        if (!previous || !(Number.isFinite(step) && step > 0) || !validPair(previous, L.n) ||
          !(previous.V instanceof Float64Array) || previous.V.length !== nextV.length ||
          !previous.V.every(Number.isFinite)) return fail('invalid transient history');
        if (!switched && t0 !== edges[0] && !state.atBreakpoint) {
          dtLast = step;
          older.u.set(previous.u); older.uLo.set(previous.uLo); older.V.set(previous.V);
          const invalidHistory = qualify(older);
          if (invalidHistory) return fail(`the previous state ${invalidHistory}`);
        }
      }
    }
    changes = storagePlan(model);
    eqn = stepEquation(model, model.drive(), changes, opts, diagnostics);
  } catch (error) {
    return fail(`advance at t=${time}: ${error.message}`);
  }

  const dStore = new Float64Array(L.stores.length), dPlate = new Float64Array(nextV.length);
  function solveStep(out, start, previous, h, last) {
    out.u.set(start.u);
    out.uLo.set(start.uLo);
    eqn.use(start, previous, h, last);
    return project(eqn, out);
  }

  function estimate(skipCurrent) {
    changes(candidate, fine, dStore, dPlate);
    let error = 0;
    for (let r = 0; r < L.n; r++) {
      if (L.kind[r] !== 'phi' && L.kind[r] !== 'level') continue;
      // Potential error in thermal units; keep the comparison independent of the absolute
      // reference of a chemical level or of the voltage gauge.
      const gap = (fine.u[r] - candidate.u[r]) + (fine.uLo[r] - candidate.uLo[r]);
      error = Math.max(error, Math.abs(gap) / (opts.atol + opts.rtol || Number.MIN_VALUE));
    }
    for (const st of L.stores) {
      if (st.row < 0 && st.terminal < 0) continue;
      const j = st.index;
      const size = Math.max(Math.abs(candidate.ws.amount[j]), Math.abs(fine.ws.amount[j]));
      error = Math.max(error, Math.abs(dStore[j]) / (opts.amountAtol + opts.rtol * size || Number.MIN_VALUE));
    }
    if (!skipCurrent) {
      for (let k = 0; k < coarseI.length; k++) {
        const size = Math.max(Math.abs(eqn.current[k]), Math.abs(coarseI[k]));
        // Differentiating charge amplifies the Gauss solve's round-off by 1/h.
        // Refining in time cannot resolve the part of this gap below that floor.
        const gap = Math.max(0, Math.abs(eqn.current[k] - coarseI[k]) - coarseFloor - eqn.currentFloor);
        error = Math.max(error, gap / (opts.currentAtol + opts.rtol * size || Number.MIN_VALUE));
      }
    }
    // For equal half steps the BE endpoint difference is half the coarse local
    // error. The smooth BDF2 cubic defect gives a smaller multiplier for ratios
    // up to two. Use the conservative factor for both methods and for readouts.
    return 2 * error;
  }

  let edge = edges[0] === t0 ? 1 : 0, atBreakpoint = edges[0] === t0 || !!state?.atBreakpoint;
  let stepIndex = 1, segmentStart = t0;
  let step = Math.min(opts.step ?? opts.initialStep ?? (t1 - t0), opts.maxStep);
  if (!fixed) step = Math.max(opts.minStep, step);
  const lastRejection = () => diagnostics.lastRejection ? `: ${diagnostics.lastRejection}` : '';
  for (let attempts = 0; time < t1; attempts++) {
    if (attempts >= opts.maxAttempts) return fail(`step budget exhausted at t=${time}${lastRejection()}`);
    const limit = edges[edge] ?? t1;
    const proposal = fixed ? segmentStart + stepIndex * step : time + step;
    const rounding = 4 * Number.EPSILON * Math.max(Math.abs(limit), Math.abs(time));
    const end = proposal >= limit - rounding ? limit : proposal;
    const h = end - time, hitEdge = end === edges[edge];
    if (!(h > 0)) return fail(`step size underflows at t=${time}${lastRejection()}`);
    const useOlder = method === 'bdf2' && !atBreakpoint && dtLast > 0 && h / dtLast <= 2 + 8 * Number.EPSILON ? older : null;
    let why, error = 0;
    try {
      sampleDrive(candidate.V, end, hitEdge ? 'left' : 'right');
      why = solveStep(candidate, old, useOlder, h, dtLast);
      if (!why) {
        coarseI.set(eqn.current); coarseD.set(eqn.displacement); coarseSupply.set(eqn.supply);
        coarseFloor = eqn.currentFloor;
        currentResolution = eqn.currentResolution;
        if (!fixed) {
          const mid = time + h / 2;
          if (!(mid > time && mid < end)) return fail(`half step underflows at t=${time}${lastRejection()}`);
          const h1 = mid - time, h2 = end - mid;
          sampleDrive(middle.V, mid, 'right');
          fine.V.set(candidate.V);
          why = solveStep(middle, old, useOlder, h1, dtLast)
            ?? solveStep(fine, middle, useOlder ? old : null, h2, h1);
          if (!why) error = estimate(switched);
        }
      }
    } catch (e) {
      return fail(`advance at t=${end}: ${e.message}`);
    }
    diagnostics.lastError = fixed ? null : error;
    if (why || !(error <= 1)) {
      diagnostics.rejected++;
      const problem = why ?? `local error ratio ${error.toPrecision(3)}`;
      diagnostics.lastRejection = problem;
      if (fixed || h / 2 < opts.minStep) return fail(`the step ending at t=${end}: ${problem}`);
      step = h / 2;
      continue;
    }
    diagnostics.accepted++;
    if (useOlder) diagnostics.bdf2++; else diagnostics.be++;
    diagnostics.lastTime = end;
    const spare = older;
    older = old; old = candidate; candidate = spare;
    // The first post-jump BE step includes the charge impulse. The next derivative
    // must not reuse the pre-jump sample even if its ratio would otherwise qualify.
    dtLast = switched ? 0 : h;
    lastStep = h;
    time = end;
    atBreakpoint = hitEdge;
    switched = false;
    stepIndex++;
    if (hitEdge) {
      edge++;
      stepIndex = 1;
      segmentStart = time;
      if (time < t1) {
        try {
          sampleDrive(nextV, time, 'right');
          switched = !sameV(old.V, nextV);
        } catch (e) {
          return fail(`advance at t=${time}: ${e.message}`);
        }
      }
    }
    if (!fixed) {
      const inverseError = 1 / error;
      const ratio = useOlder ? Math.cbrt(inverseError) : Math.sqrt(inverseError);
      // Target the interior of the error limit so small changes in the next defect
      // do not repeatedly send an otherwise smooth trajectory through rejection.
      step = Math.min(opts.maxStep, Math.max(opts.minStep, h * Math.max(0.5, Math.min(2, 0.75 * ratio))));
    }
  }

  const terminals = {};
  const controls = { V: {} };
  for (let k = 0; k < nextV.length; k++) {
    const name = model.terminals[k].name;
    controls.V[name] = old.V[k] * model.VT;
    if (diagnostics.accepted) {
      terminals[name] = { current: coarseI[k], conduction: coarseSupply[k], displacement: coarseD[k], currentResolution };
    }
  }
  const accepted = diagnostics.accepted !== 0;
  const { amounts } = stateFacts(L, model.facts, old.ws), two = old.ws.two;
  const targets = Float64Array.from(model.drive().conserved, (w) => {
    two.fill(0);
    for (let s = 0; s < w.length; s++) if (w[s]) addTerm(two, w[s], amounts[s], 0);
    return two[0] + two[1];
  });
  return {
    ok: true, diagnostics,
    state: {
      modelKey: model.key, u: old.u, uLo: old.uLo, time, controls, driveSample: old.V, targets,
      atBreakpoint, status: accepted ? 'stepped' : state?.status ?? 'initial',
      ...(accepted ? { terminals, lastStep } : state?.terminals && {
        terminals: Object.fromEntries(Object.entries(state.terminals).map(([name, value]) => [name, { ...value }])),
        lastStep: state.lastStep,
      }),
      ...(dtLast > 0 && { history: { step: dtLast, previous: { u: older.u, uLo: older.uLo, V: older.V } } }),
    },
  };
}
