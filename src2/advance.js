// advance(model, state, drive, options) integrates to t1 and returns {ok, state, diagnostics,
// warnings} (warnings, { code, message, where? }: what the model can't describe at its final state,
// conditions.js cautions; steps on errorScale 'change''s floor; a cold start's conserved amounts)
// or {ok: false, reason, diagnostics}. A null state is projected at t0, except where a terminal holds
// a current: there a null state is the device at rest, the steady state (solve's) with every such
// terminal open (I = 0) and the others at their drive at t0, and the current at t0 steps on as a
// jump from it (diagnostics.start: 'rest'; a refused rest is advance's refusal). A cold start's
// composition can't drain through a held current: a diode held at 1 µA/m² started forward-biased
// by its built-in 0.735 V and took ~10 s to forget it (the drives' cold review, finding 2). But where
// a region's c0 is a profile (a table or a function of x), a prepared composition, the null state is
// its seeds, projected as at a held voltage, each terminal whose V is an unknown (a held current's,
// a source's behind R) pinned at its V at rest (diagnostics.start: 'seeds'): at rest the profile
// was gone, ok (the MS review's finding 2), and from the cold guess's V a plate's charge relaxed
// at the Debye time (a salt cell at ε 78 neither projected nor stepped). A
// supplied state keeps
// its physical charge and controls at t0. A drive sample is {V: {name: volts}, I: {name: A/m²}}
// as each terminal's definition takes it (model.driveSample); drive(time, side) samples it
// ('left' on arrival at a breakpoint, 'right' otherwise). A terminal driven by a current, or
// through a resistance, keeps its storage across a jump (it passes no impulse): its voltage moves
// with the algebraic rows.
//
// method: 'bdf2' (default) or 'be'. BDF2 starts with BE and uses ratios up to 2. With step
// supplied the driver takes fixed, clipped steps. A stalled fixed solve retries from its
// accepted sample if a weak island can be resolved by summing its balance rows. Adaptive
// stepping estimates endpoint error against two half steps in the same time formula. The norm
// includes storage, potentials and regular terminal currents, with scales rtol, atol (thermal
// units), amountAtol (mol/m²), currentAtol (A/m²). Rejected trials keep the accepted history.
// Through a cross-section (a geometry) both floors stay per area: currentAtol times each terminal's
// cross-section (a contact's A at its end, a port's mean A over its window), amountAtol times A at
// each store's box, so a microelectrode's step is judged as the planar one's (the 2C review's finding
// 2: at a = 1e-9 m² the charged well's current came out 9.3e-3 off where planar is 6.7e-4, on the
// floor of 1e-10 A).
//
// What rtol promises (adaptive steps; errorControl 'global', the default): at the time a call
// returns, not per step, each quantity the norm measures within about rtol of the trajectory's:
// every potential (φ̂, a level, a current-held terminal's V) within (rtol + atol) RT; every stored
// amount within rtol of itself + amountAtol (a signed one, a capacitor's charge, or within the
// potentials' tolerance across its capacity, (rtol + atol) RT of it, as its voltage is: a charge
// from rest has no amount of its own to be rtol of); every regular terminal current within rtol of itself
// + currentAtol + its reported currentResolution. How: each step's local error is held to κ·rtol,
// κ = √rtol. Held to rtol itself (errorControl 'local', the control before 2.0's), BDF2's error at
// the end grows as the 2/3 power of the local tolerance, so it falls behind rtol as rtol falls:
// the charged well's current came out 6.5, 14 and 65 times rtol off at rtol 1e-3, 1e-4 and 1e-6.
// κ ∝ √rtol makes it proportional to rtol. Measured, not proved: on fifteen devices against
// fixed-step BDF2 references Richardson-extrapolated on a doubling grid
// (~/.cache/driftlet-claude/2.0/advance-accuracy), the worst ratio over currents, voltages,
// potentials and amounts at four times per run was 0.68 at rtol 1e-3, 1.1 at 1e-4 and 2.6 at 1e-6
// (65 at 1e-6 under 'local'); the stated factor is 3. It costs 1.0–4× the factorizations of
// 'local' at one rtol (2.4× in total at 1e-3, 3.1× at 1e-4), so the default rtol is 1e-3: at
// 1.4× the old default's work (rtol 1e-4, 'local'), whose worst was 14 times its rtol, 1.4e-3.
// Its price is the order's: steps go as rtol^(−1/2), against rtol^(−1/3) under 'local'. Where
// errors damp rather than accumulate, it buys nothing: a diffusion front (X into 2 mm of water, 2 µm
// cells) kept its promise under 'local' (0.6–2.6 times rtol at the end), and 'global' overkept it
// (0.03–0.06) at 3–7 times the steps, 2e5 for 10 s at rtol 1e-7. There 'local' is the cheaper
// honest choice.
// What it doesn't cover: a terminal current set by a potential drop far below the potentials'
// tolerance. A reverse diode 1e-10 s after a −1 → −1.1 V step recharges its depletion layer through
// its neutral p side, where the majority level drops 1.5e-7 RT. The state's error there (1e-8 RT,
// well within its promise) is 6.5% of that drop, and the current came out 7% off at rtol 1e-4; the
// step's current check doesn't see it, since it subtracts the contact's Gauss-ledger floor (0.45% of
// that current). Where it is read makes no difference: at a converged step the current at the cut of
// least conductance (as steady reads it) and at the contact agree to 1e-12, by conservation, here
// and on three other devices (2.0/advance-current-cut; ROADMAP). And a small signal on a large
// background, below.
// errorScale says what a stored amount's error is measured against: 'amount' (the default), rtol
// of the amount itself; 'change', rtol of its change over each step (rtol itself, not κ·rtol:
// summed over the steps it is rtol of the amount's change over the run), the norm for a small signal
// on a large background, which 'amount' controls only to rtol of the background (the SRH slab's
// minority excess, 1e-3 of its population, came out 20–22 times rtol of its own change off under
// 'amount' at every rtol). 'change' has a floor: at least the step Newton's resolution of the
// amount, 64·levelTol of it, below which rtol buys nothing (the slab's accuracy plateaus there:
// rtol 1e-6, 1e-7 and 1e-8 ran the identical steps). Where that floor sets a step's error,
// diagnostics.changeFloor counts the step: the accuracy there is the floor's, not rtol's. 'change'
// costs 2–6× 'amount' on the measured devices. With either, amountAtol is an absolute floor in
// mol/m²: below a minority population's own (3.5e-22 a box in an n slab) it caps the relative
// accuracy (1e-30 is 3e-9 of that), so set it below the amounts that matter.
// Declare drive kinks and interior jumps in breakpoints. For narrower smooth signals supply a
// maxStep resolving the drive. One BE step starts the history after an edge. At a voltage jump
// Gauss is projected at fixed independent particle inventories before integrating. The
// impulse is returned separately in state.impulses (C/m², positive into the device).
//
// options.record, { every: Δt } or { at: [t, …] } (times on the state's clock, t0 < t ≤ t1; t1 is
// always the last), asks a trace: result.trace = { t, terminals: { name: { V, current, passed } },
// total: { name: passed over the call }, impulses }, at each time. A refused call returns the trace
// to where it stopped.
// Each is landed on within the one call, the step that would cross it cut to end there (and one
// less than two steps away reached in two even steps); no breakpoint: the BDF2 history and the step
// control carry on through it, a cut step's successor the step the control had proposed. V is the
// drive's at a terminal held at a voltage, else its unknown; current the accepted step's (as the
// state's terminals); passed the charge it has passed into the device since the call began (C/m²):
// each step's charge as its time formula implies it, h·I under BE (the step's current is its mean)
// and (h·I + b·ΔQ_prev)/a under BDF2 (record, below), and each jump's impulse whole. A time within
// a few ulps of a breakpoint is that breakpoint, reported at it; one at a jump is its left side.
// (Recording by chunks restarted the step at every call: the Stage 3 draft's Fe CV took 40,598
// steps for a point a millivolt, recorded here in 1,708, against 1,145 unrecorded.)
//
// Past a fold at a held current, where the step underflows with that terminal's V running away one
// way without slowing and solve from the last state finds no steady state, the reason says that its
// V diverges (a relabelling, never a refusal of its own).
//
// A returned state includes the last step's terminal currents and their estimated numerical
// resolution in A/m², and (state.ties, in the face list's order: ties.js sharedEntries) each shared face tie's flux or
// displacement over that step, read from a side's balance with the step's storage change, as its
// terminal currents are (solution() reports them as faces). It owns its buffers and one previous sample at most. It is structured-cloneable
// and can be passed back for BDF2 history. No state is returned on failure. A zero-length call
// initializes and qualifies the state without advancing. Each interval owns its work arrays.
import { told, namedError } from './names.js';
import { optionsProblem as unknownOption } from './options.js';
import { atCall, fillControls } from './carry.js';
import { admissible, overflowReason, cautions } from './conditions.js';
import { ladders } from './ladders.js';
import { addToState } from './kernels/state.js';
import { sharedEntries } from './ties.js';
import { evaluate } from './assemble.js';
import { sample, stepNewton } from './step-newton.js';
import { projectStart, conductorLink, chargelessTerminal } from './step-start.js';
import { storagePlan } from './storage.js';
import { stepEquation } from './step-equation.js';
import { stateFacts } from './facts.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';
import { solve, chargedAtRest, coldCharge } from './steady.js';

const OPTIONS = {
  method: 'bdf2', rtol: 1e-3, atol: 1e-7, amountAtol: 1e-30, currentAtol: 1e-10, errorScale: 'amount', errorControl: 'global',
  maxStep: Infinity, minStep: 0, maxAttempts: 100000, maxIterations: 24,
  rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8,
};

function optionsProblem(o) {
  if (o.method !== 'be' && o.method !== 'bdf2') return `unknown time formula ${o.method}`;
  if (o.errorScale !== 'amount' && o.errorScale !== 'change') return `errorScale is 'amount' or 'change', got ${JSON.stringify(o.errorScale)}`;
  if (o.errorControl !== 'global' && o.errorControl !== 'local') return `errorControl is 'global' or 'local', got ${JSON.stringify(o.errorControl)}`;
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

// A local inverse rate scale from the same continuity Jacobian used by Newton.
// The interval cap samples a callback before its first and last values can alias.
// (A row holding a signed store, a conductor face's charge, reads its capacity, its stores' slopes:
// the amount one thermal unit moves. Its amount is no scale: at zero charge it is ~0, and a hold of
// the blocking cell at rest started at 4e-30 s, where the electrolyte behind the metal, tied to its
// contact by h·g alone, floated.)
function startingStep(L, x, span, skip) {
  let step = span / 128;
  const capacity = new Float64Array(L.n).fill(-1);
  for (const st of L.stores) {
    if (!st.law.signed || st.row < 0 || st.row >= L.n) continue;
    capacity[st.row] = Math.max(capacity[st.row], 0);
    for (let k = 0; k < st.inputs.length; k++) capacity[st.row] += Math.abs(x.ws.slopes[st.offset + k]);
  }
  // (a terminal's row that folds in a conductor's rows reads theirs: a blocking cell at rest,
  // charged by a held current, started at 9.5e-33 s from the folded face charge's ~0)
  L.terminalSlot.forEach((ts, t) => {
    if (ts < 0) return;
    let c = 0, any = false;
    for (const [r, w] of L.terminalFold[t]) if (capacity[r] >= 0) { c += Math.abs(w) * capacity[r]; any = true; }
    if (any) capacity[ts] = c;
  });
  for (let r = 0; r < L.n; r++) {
    if (skip[r]) continue;
    const amount = capacity[r] >= 0 ? capacity[r] : Math.abs(x.ws.S[r]), response = x.ws.rowJ[r];
    if (amount > 0 && response > 0) step = Math.min(step, 0.25 * (amount / response));
  }
  return step;
}

function bdf2Ratio(h, last, end, time) {
  const uncertainty = 8 * Number.EPSILON * (Math.abs(end) + Math.abs(time) + Math.abs(time - last));
  // Keep the slack below the zero-stability bound even close to clock resolution.
  return h <= 2 * last + Math.min(uncertainty, last / 8);
}

// The times options.record asks a trace at: { every: Δt } (t0 + kΔt for k = 1, 2, … to t1, t1 itself
// where the last falls within rounding of it) or { at: [t, …] } (each in (t0, t1], sorted, each once).
// → null (no trace), the times, or a reason. (A cap of 1e7 times: each holds a sample per terminal.)
function recordTimes(record, t0, t1) {
  if (record === undefined) return null;
  if (record === null || typeof record !== 'object' || Array.isArray(record)) return 'record must be { every: Δt } or { at: [t, …] } (times on the state\'s clock, s)';
  const keys = Object.keys(record);
  if (keys.length !== 1 || !['every', 'at'].includes(keys[0])) return `record takes one of every (a spacing, s) or at (a list of times, s), got ${keys.map((k) => JSON.stringify(k)).join(', ') || 'nothing'}`;
  let times;
  if (record.every !== undefined) {
    const dt = record.every;
    if (!(typeof dt === 'number' && Number.isFinite(dt) && dt > 0)) return `record.every must be a positive spacing in s, got ${dt}`;
    // (counted at the clock's resolution: (t1 − t0)/Δt at t0 = 12.5 s and Δt = 3e-7 s came to
    // 9.99999999 and dropped the last point)
    const clock = 64 * Number.EPSILON * Math.max(Math.abs(t0), Math.abs(t1));
    const n = Math.floor((t1 - t0 + clock) / dt + 1e-9);
    if (n > 1e7) return `record.every: ${n} times from t0 to t1 (at most 1e7)`;
    times = [];
    for (let k = 1; k <= n; k++) {
      const t = t0 + k * dt;
      times.push(t > t1 || Math.abs(t - t1) <= clock + 4 * Number.EPSILON * Math.abs(t1) * k ? t1 : t);
    }
  } else {
    if (!(Array.isArray(record.at) || ArrayBuffer.isView(record.at))) return 'record.at must be a list of times (s, on the state\'s clock)';
    if (record.at.length > 1e7) return `record.at: ${record.at.length} times (at most 1e7)`;
    for (const t of record.at) if (!(typeof t === 'number' && t > t0 && t <= t1)) return `record.at: each time is after the call's start and no later than its end (${t0} < t ≤ ${t1} s), got ${t}`;
    times = [...new Set(record.at)].sort((a, b) => a - b);
  }
  // (and t1 always, the call's end: a trace whose last time fell short of it read as the call's total)
  if (times.at(-1) !== t1) times.push(t1);
  return times;
}

// A cold start (state null) and a jump are each projected in one Newton solve, with no
// continuation; where it can't, the refusal says what reaches the same drive: steady's policy, or
// a ramp (a breakpoint at its end) through ordinary steps.
const COLD_HINT = ' (the cold start is projected in one solve at the drive: start from solve()\'s state there instead, or from rest with a ramp)';
// (a null start's steps that fail: a cold guess relaxing far faster than the device, or a rest
// state stepped to its held current; a solve at the drive starts it where the drive holds it)
const STEPS_HINT = {
  cold: ' (from a null state, its first steps follow the cold guess\'s relaxation: solve(model, null) at the drive and advance from its state)',
  rest: ' (from a null state, the device at rest stepped to its held current: solve(model, null) at the drive and advance from its state)',
};
const JUMP_HINT = ' (a jump is projected in one solve: ramp the drive over a short time instead, or raise maxIterations)';

// (its refusals, warnings and throws in the definition's names: names.js)
export function advance(model, state, drive, options) {
  try {
    // (the state's own drive variant, switched where the drive at t0 names another kind; each terminal
    // it doesn't name keeps the state's drive: carry.js)
    let first = drive ?? {};
    if (typeof drive === 'function') {
      try { first = drive(options?.t0 ?? state?.time ?? 0, 'right') ?? {}; } catch { first = {}; }
    }
    const at = atCall(model, state, first, 'advance');
    if (at.reason) return told(model?.spec, { ok: false, reason: at.reason, diagnostics: {} });
    const own = at.state?.controls;
    const d = typeof drive === 'function' ? (t, side) => fillControls(at.model, drive(t, side), own) : at.controls;
    return told(at.model?.spec, advanceRun(at.model, at.state, d, options));
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

const ADVANCE_KEYS = new Set([...Object.keys(OPTIONS), 't0', 't1', 'step', 'initialStep', 'breakpoints', 'record']);
function advanceRun(model, state, drive = {}, options = {}) {
  const unknown = unknownOption('advance', options, ADVANCE_KEYS);
  if (unknown) return { ok: false, reason: unknown, diagnostics: {} };
  const opts = { ...OPTIONS, t0: state?.time ?? 0, ...options };
  const { t0, t1, method } = opts, fixed = opts.step !== undefined;
  const diagnostics = {
    accepted: 0, rejected: 0, be: 0, bdf2: 0, iterations: 0, factorizations: 0, conservationError: 0,
    lastError: null, lastTime: t0, lastRejection: null, ratioFallbacks: 0, maxFallbackRatio: 0,
  };
  // (a refused call returns the trace it recorded before its refusal, its points to where it stopped)
  let partial = () => null;
  const fail = (reason) => { const trace = partial(); return { ok: false, reason, diagnostics, ...(trace && { trace }) }; };
  // (a null start that fails in its steps: its first instants are the cold guess relaxing, often far
  // faster than the device, or the rest state stepped to its held current; a solve at the drive
  // starts it there instead, the ports review's finding 6, the Fe pore at a held current and behind
  // R. Not where V diverges: that names its cause, and there's no steady state at the drive.)
  const cold = !state;
  const stepFail = (reason) => fail(cold && !/ V diverges under its held current/.test(reason) ? `${reason}${STEPS_HINT[diagnostics.start === 'rest' ? 'rest' : 'cold']}` : reason);
  const underflowFail = (reason) => stepFail(`${reason}${jumpHint(time)}`);
  const invalid = optionsProblem(opts);
  if (invalid) return fail(invalid);
  const L = model.layout;
  if (state && (state.modelKey !== model.key || !validPair(state, L.n))) return fail('the starting state does not match this model');
  if (state?.time !== undefined && state.time !== t0) return fail('t0 does not match the starting state’s time');
  if (opts.breakpoints !== undefined && (!Array.isArray(opts.breakpoints) || !opts.breakpoints.every(Number.isFinite))) {
    return fail('breakpoints must be an array of finite times');
  }
  const edges = [...new Set(opts.breakpoints ?? [])].filter((t) => t >= t0 && t <= t1).sort((a, b) => a - b);
  // the times a trace lands on (recordTimes): each step ending past the next is cut to end on it
  const recorded = recordTimes(opts.record, t0, t1);
  if (typeof recorded === 'string') return fail(recorded);
  // (a record time within a few ulps of a breakpoint is that breakpoint: 600 × 0.01 s and a sweep's
  // turn at 12/2 s differ in the last bit, and the sliver step between them underflowed)
  if (recorded) for (let k = 0; k < recorded.length; k++) for (const e of edges) if (Math.abs(recorded[k] - e) <= 64 * Number.EPSILON * Math.abs(e)) recorded[k] = e;
  // a null start where a terminal holds a current: the device at rest, those terminals open; but
  // where a region's c0 is a profile (a table or a function of x: a prepared composition), the null
  // state is its seeds, projected as at a held voltage, with each terminal whose V is an unknown (a
  // held current's, a source's behind R) pinned at its V at rest (diagnostics.start: 'seeds')
  const kinds = model.drive().terminalKinds ?? [];
  const prepared = model.spec.regions.some((reg) => (reg.c0Profile ?? []).some(Boolean));
  let pins = null;
  if (!state && (kinds.includes('I') || (prepared && kinds.includes('R')))) {
    let c0;
    try {
      c0 = typeof drive === 'function' ? drive(t0, 'right') : drive;
    } catch (error) {
      return fail(`the drive at t0: ${error.message}`);
    }
    const open = { ...c0, I: { ...(c0?.I ?? {}), ...Object.fromEntries(model.terminals.filter((_, k) => kinds[k] === 'I').map((t) => [t.name, 0])) } };
    const rest = solve(model, null, open);
    if (!rest.ok) return fail(`a null start ${prepared ? 'from a c0 profile pins each terminal driven by a current or through a resistance at its V at rest' : 'at a held current is the device at rest'} (a held current's terminal open, I = 0), and its steady solve refused: ${rest.reason}`);
    if (prepared) {
      // (the cold guess's own charge on its plate instead relaxed at the Debye time: on a salt cell at
      // ε 78 neither the projection nor the first steps converged, at a held current or behind R; at
      // rest the prepared profile was gone, the review's finding 2)
      pins = new Map(Array.from(model.layout.terminalSlot).flatMap((ts, t) => (ts >= 0 ? [[t, rest.state.u[ts] + rest.state.uLo[ts]]] : [])));
      diagnostics.start = 'seeds';
    } else {
      state = { ...rest.state, time: t0 };
      diagnostics.start = 'rest';
    }
  }
  const sampleDrive = (V, time, side) => setDrive(V, typeof drive === 'function' ? drive(time, side) : drive);
  // each sample of the drive: a held voltage's V̂, a source's behind its resistance, a held current's
  // I/F (model.driveSample)
  function setDrive(V, controls) {
    if (!controls || typeof controls !== 'object') throw new RangeError('advance: each drive sample must be a control object');
    model.drive(controls);
    V.set(model.driveSample(controls));
  }
  // Where a drive function jumps: sampled at t, t ± δ and t ± 2δ (δ ~1e-9 of the span, at least the
  // clock's resolution), a change across the first δ beyond 1e-9 of the values and 1e3 times the next
  // δ's is a jump, not a slope. At a breakpoint the function must say which side it gives ('left'
  // before a jump, 'right' after); one that ignores its second argument gave the same value on both,
  // and the steps took the jump for a transient: 199.9 s and 99,759 rejected steps before "step budget
  // exhausted" (the groundwork review's finding 9). Refused at the start, naming it; and an underflow
  // near an undeclared jump says to declare it.
  const probeV = new Float64Array(model.terminals.length), probeW = new Float64Array(probeV.length), probeX = new Float64Array(probeV.length);
  function jumpsAt(t, dir, side) {
    if (typeof drive !== 'function') return false;
    const d = dir * Math.max(1e-9 * (t1 - t0), 64 * Number.EPSILON * Math.abs(t));
    setDrive(probeV, drive(t, side)); setDrive(probeW, drive(t + d, side)); setDrive(probeX, drive(t + 2 * d, side));
    for (let k = 0; k < probeV.length; k++) {
      const d1 = Math.abs(probeW[k] - probeV[k]), d2 = Math.abs(probeX[k] - probeW[k]), size = Math.max(Math.abs(probeV[k]), Math.abs(probeW[k]), Math.abs(probeX[k]));
      if (d1 > 1e-9 * size && d1 > 1e3 * d2) return true;
    }
    return false;
  }
  const jumpHint = (t) => {
    try {
      return typeof drive === 'function' && !edges.some((e) => Math.abs(e - t) <= 1e-6 * (t1 - t0)) && (jumpsAt(t, 1, 'right') || jumpsAt(t, -1, 'left'))
        ? ` (the drive jumps at t=${t}: a jump is declared in breakpoints, and the drive gives its two sides there by side)` : '';
    } catch { return ''; }
  };

  let old = sample(model), older = sample(model), candidate = sample(model);
  const middle = fixed ? null : sample(model), fine = fixed ? null : sample(model);
  const nextV = new Float64Array(model.terminals.length), coarseI = new Float64Array(nextV.length);
  const coarseD = new Float64Array(nextV.length), coarseSupply = new Float64Array(nextV.length);
  const coarseTies = new Float64Array(sharedEntries(L).length);
  const impulses = [];
  const project = stepNewton(model, opts, diagnostics);
  let cutNewton;
  let changes, eqn, dtLast = 0, lastStep = 0, time = t0, switched = false;
  let coarseFloor = 0, currentResolution = 0;
  function qualify(point) {
    evaluate(model, point.u, point.uLo, point.V, point.ws);
    const { ws } = point;
    if (!ws.F.every(Number.isFinite) || !ws.amount.every(Number.isFinite) ||
      !ws.rate.every(Number.isFinite)) return overflowReason(model, point.u, point.uLo, point.V, 'overflows a rate or an amount');
    const inadmissible = admissible(model, point.u, point.uLo, point.V); // (a diffuse layer's mesh condition: conditions.js)
    if (inadmissible) return inadmissible;
    for (let r = 0; r < L.n; r++) {
      if (L.rowKind[r] !== 'balance' && L.rowKind[r] !== 'terminal' && L.rowKind[r] !== 'state' && Math.abs(ws.F[r]) >
        opts.rowTol * ws.scale[r] + opts.levelTol * ws.rowJ[r] + Number.MIN_VALUE) {
        return `is algebraically inconsistent at ${L.keys[r]}`;
      }
    }
    return null;
  }
  try {
    for (const e of edges) {
      const right = e < t1 && jumpsAt(e, 1, 'right'), left = e > t0 && jumpsAt(e, -1, 'left');
      if (right || left) {
        return fail(`the drive jumps ${right ? 'just after' : 'just before'} its breakpoint at t=${e} without saying so by side: drive(t, side) at a breakpoint gives the value before a jump for 'left' and after it for 'right', and ${right ? `its 'right' value at t=${e} is not the one just after` : `its 'left' value at t=${e} is not the one just before`} (write it (t, side) => …, side 'right' taking the jump's new value at t; read without its side, the jump falls inside a step, which takes it for a transient, at thousands of rejected steps)`);
      }
    }
    sampleDrive(nextV, t0, 'right');
    if (!state) {
      old.V.set(nextV);
      const reason = projectStart(model, old, project, undefined, undefined, pins);
      // (from the cold guess it is a solve of its own, no continuation in it: a plate at −1 V on a
      // slab, its depletion to set, exceeded 24 iterations, past −1 V it stalls; steady's policy
      // takes it, and advance continues from its state)
      if (reason) return fail(`the Gauss-consistent start: ${reason}${COLD_HINT}`);
      // (a diffuse layer's mesh condition at the start it projected: conditions.js)
      const coldInadmissible = admissible(model, old.u, old.uLo, old.V);
      if (coldInadmissible) return fail(`the Gauss-consistent start: ${coldInadmissible}`);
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
        if (previous.time !== undefined && (!Number.isFinite(previous.time) || previous.time >= t0 ||
          Math.abs(t0 - previous.time - step) > 4 * Number.EPSILON * Math.max(Math.abs(t0), Math.abs(previous.time)))) {
          return fail('the previous sample time does not match the transient history');
        }
        if (!switched && t0 !== edges[0] && !state.atBreakpoint) {
          dtLast = step;
          older.u.set(previous.u); older.uLo.set(previous.uLo); older.V.set(previous.V);
          older.time = previous.time ?? t0 - step;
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

  // (a chargeless terminal's row, beside an ε = 0 bath: its storage is no scale for a first step)
  const noScale = new Uint8Array(L.n);
  L.terminalSlot.forEach((ts, t) => { if (ts >= 0 && chargelessTerminal(model, t)) noScale[ts] = 1; });
  const dStore = new Float64Array(L.stores.length), dPlate = new Float64Array(nextV.length);
  // each conductor face's store whose conductor a contact holds at a voltage (step-start.js)
  const conductorFaces = L.stores.flatMap((st) => {
    const link = st.straddles && st.row >= 0 && st.row < L.n && conductorLink(L, st.row);
    return link ? [{ st, terminal: link.terminal }] : [];
  });
  const amountFloor = new Float64Array(dStore.length);
  // The caller's floor alone. (A floor raised from every balance row's gross flux, 32ε·F·|z|·rowJ,
  // passed a reverse-biased diode's current 12% off as ok, 6.5e-5 A/m² against a 1.16e-4 signal
  // that the readback resolves to 4e-5 of itself: the re-check of the review's fixes,
  // 2.0/advance-recheck. The picovolt step it was aimed at is held by amountFloor below.)
  const currentAtol = terminalAreas(model).map((a) => opts.currentAtol * a);
  // (and a signed store on a balance row, a conductor face's charge: at zero charge its rtol·|amount|
  // is no floor, and the hold of the blocking cell at rest was refused on its 1e-25 mol/m² of noise)
  // A signed store's capacity, the amount one RT of its inputs moves: its error is also judged
  // against the potentials' tolerance across it, (rtol + atol) RT of capacity, as its voltage is
  // (a capacitor's charge from rest has no amount of its own to be rtol of: the double-layer
  // pore's, stepped 10 mV, sat at 1.5e-20 mol/m² of Newton's resolution, 3e-13 RT across its
  // capacity, against rtol of a charge of 1e-19, and every step size was refused at a ratio of 200)
  const capacity = new Float64Array(dStore.length);
  for (const st of L.stores) if (st.terminal >= 0 || (st.law.signed && st.row >= 0 && st.row < L.n)) {
    for (let k = 0; k < st.inputs.length; k++) {
      amountFloor[st.index] += 64 * Number.EPSILON * Math.abs(old.ws.slopes[st.offset + k]);
      if (st.law.signed) capacity[st.index] += Math.abs(old.ws.slopes[st.offset + k]);
    }
  }

  function projectJump() {
    candidate.V.set(nextV);
    const why = projectStart(model, candidate, project, old, changes);
    if (why) return why;
    changes(old, candidate, dStore, dPlate);
    const held = new Float64Array(nextV.length);
    for (const st of L.stores) if (st.row >= L.n) {
      const rb = L.readbacks[st.row - L.n];
      held[rb.terminal] += st.charge * dStore[st.index];
    }
    // a conductor's face charge, carried in through its contact (the metal's RC, an impulse)
    for (const { st, terminal } of conductorFaces) held[terminal] += st.charge * dStore[st.index];
    let net = 0, gross = 0, roundoff = 0;
    const terminals = {};
    for (let k = 0; k < nextV.length; k++) {
      const displacement = FARADAY * dPlate[k], storage = FARADAY * held[k];
      net += displacement + storage;
      gross += Math.abs(displacement) + Math.abs(storage);
      terminals[model.terminals[k].name] = { charge: displacement + storage, displacement, storage };
    }
    for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'gauss' || L.rowKind[r] === 'neutrality') {
      roundoff += FARADAY * (16 * Number.EPSILON * (old.ws.scale[r] + candidate.ws.scale[r])
        + Math.abs(old.ws.F[r]) + Math.abs(candidate.ws.F[r]));
    }
    if (!(Math.abs(net) <= opts.balanceTol * gross + roundoff + Number.MIN_VALUE)) return 'the jump charges do not balance';
    impulses.push({ time, terminals });
    if (recorded) {
      for (let k = 0; k < nextV.length; k++) trace.passedNow[k] += terminals[model.terminals[k].name].charge;
      trace.havePrev = false; // (the jump's charge is no step's: the next is BE)
    }
    const spare = old;
    old = candidate; candidate = spare;
    dtLast = 0;
    switched = false;
    return null;
  }

  // Each step's Newton starts from the line through its history where it has one (BDF2's previous
  // point, the same one the time formula reads): x + (h/h_last)·(x − x_prev). From x alone, the
  // diode's adaptive advance took 4 iterations a solve (1104 of 1213), 13.4 an accepted step with the
  // two half steps; from the line, 3 (bench2: 4728 → 3623). A step after a breakpoint or a jump has
  // no history and starts from x, and so does a fixed step: one far longer than a fast transient
  // already over would carry the transient's slope past it (the diode's 20 fixed steps after its
  // voltage step took 59 iterations from the line, 54 from x). Adaptive steps follow the dynamics.
  const lean = new Float64Array(L.n);
  function solveStep(out, start, previous, h, last) {
    out.u.set(start.u);
    out.uLo.set(start.uLo);
    if (!fixed && previous && last > 0) {
      for (let k = 0; k < L.n; k++) lean[k] = (start.u[k] - previous.u[k]) + (start.uLo[k] - previous.uLo[k]);
      addToState(out.u, out.uLo, lean, h / last);
    }
    eqn.use(start, previous, h, last);
    // (a current- or resistance-driven terminal's row read at a cut: terminal-cuts.js)
    const cut = eqn.cutEquation(start.ws);
    const why = cut ? (cutNewton ??= stepNewton(model, opts, diagnostics, cut.size))(cut, out) : project(eqn, out);
    if (!fixed || !/^Newton (stalled|exceeded)\b/.test(why ?? '')) return why;
    out.u.set(start.u); out.uLo.set(start.uLo);
    evaluate(model, out.u, out.uLo, out.V, out.ws);
    const island = eqn.islandEquation(out.ws);
    if (!island) return why;
    diagnostics.islandRetries = (diagnostics.islandRetries ?? 0) + 1;
    ladders.advanceIsland++;
    return stepNewton(model, opts, diagnostics, island.size)(island, out) ? why : null;
  }

  let currentLimited = false, floorLimited = false;
  const byChange = opts.errorScale === 'change';
  // each step's local tolerance, κ·rtol: κ = √rtol makes the error at the end proportional to rtol (the head)
  const kappa = opts.errorControl === 'global' ? Math.sqrt(opts.rtol) : 1, rtolL = kappa * opts.rtol;
  function estimate() {
    currentLimited = false; floorLimited = false;
    changes(candidate, fine, dStore, dPlate);
    let error = 0;
    for (let r = 0; r < L.n; r++) {
      if (L.kind[r] !== 'phi' && L.kind[r] !== 'level' && L.kind[r] !== 'V') continue;
      // Potential error in thermal units; keep the comparison independent of the absolute
      // reference of a chemical level or of the voltage gauge.
      const gap = (fine.u[r] - candidate.u[r]) + (fine.uLo[r] - candidate.uLo[r]);
      error = Math.max(error, Math.abs(gap) / (kappa * (opts.atol + opts.rtol) || Number.MIN_VALUE));
    }
    for (const st of L.stores) {
      if (st.row < 0 && st.terminal < 0) continue;
      const j = st.index;
      const size = Math.max(Math.abs(candidate.ws.amount[j]), Math.abs(fine.ws.amount[j]));
      // (errorScale 'change': rtol of the amount's change over the step, at least the step Newton's
      // resolution of it, 64·levelTol of the amount)
      // ('change' sums over the steps to rtol of each amount's change over the run, a bound at the end
      // already: it takes rtol, not κ·rtol, which only put every step on the floor below)
      const byRtol = Math.max(byChange ? opts.rtol * Math.abs(fine.ws.amount[j] - old.ws.amount[j]) : rtolL * size, kappa * (opts.atol + opts.rtol) * capacity[j]);
      const floor = byChange ? 64 * opts.levelTol * size : 0;
      const ratio = Math.abs(dStore[j]) / (opts.amountAtol * model.spec.grid.area[st.box] + amountFloor[j] + Math.max(byRtol, floor) || Number.MIN_VALUE);
      if (ratio > error) { error = ratio; floorLimited = floor > byRtol; }
    }
    for (let k = 0; k < coarseI.length; k++) {
      const size = Math.max(Math.abs(eqn.current[k]), Math.abs(coarseI[k]));
      // Differentiating charge amplifies the Gauss solve's round-off by 1/h.
      // Refining in time cannot resolve the part of this gap below that floor.
      const gap = Math.max(0, Math.abs(eqn.current[k] - coarseI[k]) - coarseFloor - eqn.currentFloor);
      const ratio = gap / (currentAtol[k] + rtolL * size || Number.MIN_VALUE);
      if (ratio > error) {
        error = ratio;
        currentLimited = true;
        floorLimited = false;
      }
    }
    // For equal half steps the BE endpoint difference is half the coarse local
    // error. The smooth BDF2 cubic defect gives a smaller multiplier for ratios
    // up to two. Use the conservative factor for both methods and for readouts.
    return 2 * error;
  }

  // The trace (options.record): at each record time, each terminal's V (the drive's where held at a
  // voltage, else its unknown), its current (the accepted step's, as the state's terminals report
  // it) and passed, the charge it has passed into the device since the call began (C/m²): the
  // trapezoid of the step-end currents over each step (the first step after the start or a jump, the
  // step's own current where the start's isn't known), and each jump's impulse whole.
  const nt = nextV.length;
  const trace = recorded && {
    next: 0, t: [], V: model.terminals.map(() => []), current: model.terminals.map(() => []), passed: model.terminals.map(() => []),
    passedNow: new Float64Array(nt), prev: new Float64Array(nt), havePrev: false,
  };
  // (a stepped state whose BDF2 history this call continues: its last step's charge, estimated as
  // that step's h·I, for the first step's formula)
  if (trace && state?.terminals && state.history && state.lastStep > 0 && !switched) {
    model.terminals.forEach((t, k) => { trace.prev[k] = state.lastStep * (state.terminals[t.name]?.current ?? NaN); });
    trace.havePrev = trace.prev.every(Number.isFinite);
  }
  // Each step's charge as its time formula implies it (step-equation.js: h·I = a·ΔQ − b·ΔQ_prev, a =
  // (1 + 2q)/(1 + q), b = q²/(1 + q), q = h/h_prev, BE's q = 0): ΔQ = (h·I + b·ΔQ_prev)/a. Under BE it
  // is h·I, the step's current being its mean; under BDF2 the charge its derivative was taken of,
  // so a terminal whose current is all storage passes exactly its change of charge. (The trapezoid of
  // step-end currents before was first order under BE and at a BDF2 run's first step: −10.3% on a
  // ramp from rest in 5 steps, the groundwork review's finding 4.)
  // the trace as a result reads it: each terminal's V, current and passed at each time; the impulses;
  // and total, each terminal's passed over the call (at a refusal, to the last accepted step)
  function traceOut() {
    return {
      t: trace.t,
      terminals: Object.fromEntries(model.terminals.map((t, k) => [t.name, { V: trace.V[k], current: trace.current[k], passed: trace.passed[k] }])),
      total: Object.fromEntries(model.terminals.map((t, k) => [t.name, trace.passedNow[k]])),
      impulses: impulses.map((p) => ({ time: p.time, terminals: p.terminals })),
    };
  }
  if (trace) partial = () => traceOut();
  function record(h, q) {
    const a = (1 + 2 * q) / (1 + q), b = (q * q) / (1 + q);
    for (let k = 0; k < nt; k++) {
      const dq = (h * coarseI[k] + (q > 0 ? b * (trace.havePrev ? trace.prev[k] : h * coarseI[k] / q) : 0)) / a;
      trace.passedNow[k] += dq;
      trace.prev[k] = dq;
    }
    trace.havePrev = true;
    // (each record time this step ended on: one, or an edge's or t1's that is also a record time)
    // (and one within a few ulps past it, which no step could end on: the same instant)
    while (trace.next < recorded.length && recorded[trace.next] <= time + 64 * Number.EPSILON * Math.abs(time)) {
      trace.t.push(recorded[trace.next++]);
      for (let k = 0; k < nt; k++) {
        trace.V[k].push((L.terminalSlot[k] >= 0 ? old.u[L.terminalSlot[k]] + old.uLo[L.terminalSlot[k]] : old.V[k]) * model.VT);
        trace.current[k].push(coarseI[k]);
        trace.passed[k].push(trace.passedNow[k]);
      }
    }
  }

  let edge = edges[0] === t0 ? 1 : 0, atBreakpoint = edges[0] === t0 || !!state?.atBreakpoint;
  // The step arithmetic runs on the offset tau from the segment's origin (t0, then each edge,
  // exactly), so the clock resolves steps relative to tau, not to t: a jump's femtosecond
  // transient at t = 600 s is below t's own resolution (the branch review's hold after a ramp
  // with a breakpoint at its end failed "half step underflows at t=600"). Absolute times are
  // formed only to sample the drive and to report, and an edge or t1 is reported exactly.
  let stepIndex = 1, segmentStart = 0, origin = t0, tau = 0;
  const span = t1 - t0;
  const maxStep = !fixed && typeof drive === 'function' ? Math.min(opts.maxStep, Math.max(opts.minStep, span / 32)) : opts.maxStep;
  let step = Math.min(opts.step ?? opts.initialStep ?? (dtLast && !switched ? dtLast : startingStep(L, old, span, noScale)), maxStep);
  if (!fixed) step = Math.max(opts.minStep, step);
  const lastRejection = () => diagnostics.lastRejection ? `: ${diagnostics.lastRejection}` : '';
  // Past a fold of I(V) a held current has no steady state, and its terminal's V runs away until the
  // step underflows (on the Fe cell at −110 A/m², about linearly, 400–800 V/s: its double layers
  // charged by the current the reaction can't carry, to −97 V at 0.2 s). Said so only where it is
  // so: at a current-held terminal whose V
  // moved one way over the call's accepted steps (away from zero) without slowing, and from whose last state solve, at
  // that held current, finds no steady state either. (A relabelling of the underflow, never a
  // refusal of its own: before, "half step underflows … Newton stalled at eta@2:1" past the Fe
  // cell's fold.)
  // (the trail: accepted samples since the call's start, thinned by halves to at most 32, so it spans
  // the run-away, not the last steps' collapse: at the Fe cell's −110 A/m² its last 8 steps covered
  // 1e-11 s at −97 V)
  const heldI = model.terminals.map((_, t) => kinds[t] === 'I' && L.terminalSlot[t] >= 0);
  // the store on a lattice nearest its limit at a state, if within 1e-4 of full or empty: a coverage
  // (an adsorbate's, a host's Frumkin sites, p[0] its sites) or a lattice or Redlich–Kister model's
  // (statistics.js: p = [measure, a, kind, m, c_max, …])
  function saturated(point) {
    let best = null;
    for (const st of L.stores) {
      const p = st.params, a = point.ws.amount[st.index];
      const theta = st.law.name === 'coverage' ? a / p[0] : st.law.name === 'statistics' && (p[2] === 3 || p[2] === 4) ? a / (p[0] * p[4]) : NaN;
      if (!Number.isFinite(theta)) continue;
      const room = Math.min(theta, 1 - theta);
      if (room < 1e-4 && (!best || room < best.room)) best = { id: st.id, theta, full: theta > 0.5, room };
    }
    return best;
  }
  let trail = [];
  function underflow(reason) {
    if (!heldI.some(Boolean) || trail.length < 8) return reason;
    const run = trail;
    for (let t = 0; t < heldI.length; t++) {
      if (!heldI[t]) continue;
      const d = run.slice(1).map((p, k) => (p.V[t] - run[k].V[t]) / (p.time - run[k].time));
      // (one way: no sample moves back; at the collapsing steps two in a row can read the same V)
      const way = Math.sign(run.at(-1).V[t] - run[0].V[t]);
      if (way === 0 || !d.every((x) => Number.isFinite(x) && Math.sign(x) !== -way)) continue;
      // (not settling: a state approaching a steady one slows, its dV/dt decaying; here the mean rate
      // over the trail's later half in time is at least half its earlier half's)
      const t0 = run[0].time, tm = (t0 + run.at(-1).time) / 2, k = run.findIndex((p) => p.time >= tm);
      const early = Math.abs(run[k].V[t] - run[0].V[t]) / (run[k].time - t0), late = Math.abs(run.at(-1).V[t] - run[k].V[t]) / (run.at(-1).time - run[k].time);
      if (!(k > 0 && k < run.length - 1 && late >= early / 2 && Math.sign(run.at(-1).V[t]) === way)) continue;
      const here = { modelKey: model.key, u: Float64Array.from(old.u), uLo: Float64Array.from(old.uLo), time, controls: model.controlsOf(old.V), driveSample: Float64Array.from(old.V) };
      let steady;
      try { steady = solve(model, here, here.controls); } catch (error) { steady = { ok: false, reason: error.message }; }
      if (steady.ok) return reason;
      const name = model.terminals[t].name, V0 = run[0].V[t], V1 = run.at(-1).V[t];
      // (a lattice at its limit, a host's or an adsorbate's sites full or empty where the current
      // enters, is the cause rather than a fold of I(V): the ports review's overcharged host)
      const filled = saturated(old);
      return `${name}'s V diverges under its held current: ${V0.toPrecision(6)} V at t=${run[0].time.toPrecision(3)} → ${V1.toPrecision(6)} V at t=${time}, ` +
        `not settling (its mean dV/dt ${late.toPrecision(3)} V/s over the later half against ${early.toPrecision(3)} before), and solve from there finds no steady state (${steady.reason}): ` +
        (filled ? `the held current has ${filled.full ? 'filled' : 'emptied'} ${filled.id} (θ = ${filled.theta.toPrecision(6)}) faster than it spreads, a lattice at its limit, so V runs away ` : 'past a fold of I(V) a held current drives V without bound ') +
        `(the step then underflowed: ${reason})`;
    }
    return reason;
  }
  for (let attempts = 0; time < t1; attempts++) {
    if (attempts >= opts.maxAttempts) return stepFail(`step budget exhausted at t=${time}${lastRejection()}`);
    // (a record time before the next edge or t1 is a landing: the step ends on it, as on an edge,
    // but it is no breakpoint: the history and the step control carry on through it)
    const edgeAbs = edges[edge] ?? t1, landing = recorded !== null && trace.next < recorded.length && recorded[trace.next] < edgeAbs;
    const limitAbs = landing ? recorded[trace.next] : edgeAbs, limit = limitAbs - origin;
    if (switched) {
      try {
        const reason = projectJump();
        // ('the jump …' refusals are the jump's own, its balances; any other is its Newton's)
        if (reason) return fail(`the voltage jump at t=${time}: ${reason}${reason.startsWith('the jump') ? '' : JUMP_HINT}`);
        if (!fixed && opts.initialStep === undefined) step = Math.max(opts.minStep, Math.min(step, startingStep(L, old, limit - tau, noScale)));
      } catch (error) {
        return fail(`the voltage jump at t=${time}: ${error.message}${JUMP_HINT}`);
      }
    }
    // (approaching a record time less than two steps away, two even steps reach it, not a step and a
    // sliver: the sliver's ratio to the step after it passed BDF2's bound of 2, and that step fell
    // back to BE and was rejected, 423 times in the Fe CV recorded every mV, against 11 unrecorded)
    const gap = limit - tau, even = landing && !fixed && gap > step && gap < 2 * step;
    const proposal = fixed ? segmentStart + stepIndex * step : even ? tau + gap / 2 : tau + step, intended = step;
    // limit carries the rounding of limitAbs − origin, so a step that ends within it ends there.
    const rounding = 4 * Number.EPSILON * Math.max(Math.abs(limitAbs), Math.abs(origin), Math.abs(tau));
    const endTau = proposal >= limit - rounding ? limit : proposal;
    const end = endTau === limit ? limitAbs : origin + endTau;
    const h = endTau - tau, hitEdge = endTau === limit && limitAbs === edges[edge];
    if (!(h > 0)) return underflowFail(underflow(`step size underflows at t=${time}${lastRejection()}`));
    const haveHistory = method === 'bdf2' && !atBreakpoint && dtLast > 0;
    const useOlder = haveHistory && bdf2Ratio(h, dtLast, endTau, tau) ? older : null, qStep = useOlder ? h / dtLast : 0;
    let why, error = 0;
    try {
      sampleDrive(candidate.V, end, hitEdge ? 'left' : 'right');
      why = solveStep(candidate, old, useOlder, h, dtLast);
      if (!why) {
        coarseI.set(eqn.current); coarseD.set(eqn.displacement); coarseSupply.set(eqn.supply); coarseTies.set(eqn.ties);
        coarseFloor = eqn.currentFloor;
        currentResolution = eqn.currentResolution;
        if (!fixed) {
          const mid = tau + h / 2;
          if (!(mid > tau && mid < endTau)) return underflowFail(underflow(`half step underflows at t=${time}${lastRejection()}`));
          const h1 = mid - tau, h2 = endTau - mid;
          sampleDrive(middle.V, origin + mid, 'right');
          fine.V.set(candidate.V);
          why = solveStep(middle, old, useOlder, h1, dtLast)
            ?? solveStep(fine, middle, useOlder ? old : null, h2, h1);
          if (!why) error = estimate();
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
      if (fixed || h / 2 < opts.minStep) return stepFail(`the step ending at t=${end}: ${problem}`);
      step = h / 2;
      continue;
    }
    // every accepted state meets the conditions no row says (a diffuse layer's mesh condition,
    // conditions.js): a path that leaves the admissible region is refused where it leaves, by name,
    // never accepted (the 2B faces review's finding 1: only the start was checked, so a run passed
    // or failed by where the caller split it, and with short steps the artefact mode grew to a stall)
    const leaves = admissible(model, candidate.u, candidate.uLo, candidate.V);
    if (leaves) return fail(`the step ending at t=${end}: the state there ${leaves}`);
    diagnostics.accepted++;
    if (floorLimited && !fixed) diagnostics.changeFloor = (diagnostics.changeFloor ?? 0) + 1;
    if (useOlder) diagnostics.bdf2++; else diagnostics.be++;
    if (haveHistory && !useOlder) {
      diagnostics.ratioFallbacks++;
      diagnostics.maxFallbackRatio = Math.max(diagnostics.maxFallbackRatio, h / dtLast);
    }
    diagnostics.lastTime = end;
    const spare = older;
    older = old; old = candidate; candidate = spare;
    if (heldI.some(Boolean)) {
      trail.push({ time: end, V: heldI.map((x, t) => (x ? (old.u[L.terminalSlot[t]] + old.uLo[L.terminalSlot[t]]) * model.VT : 0)) });
      if (trail.length > 32) trail = trail.filter((_, k) => k % 2 === 0);
    }
    dtLast = h;
    older.time = time;
    lastStep = h;
    time = end;
    tau = endTau;
    atBreakpoint = hitEdge;
    switched = false;
    // (a fixed step cut short to land on a record time keeps its grid: the next ends on it again)
    const landed = landing && endTau === limit;
    // (off the grid at the clock's resolution: a record time t0 + k·h formed on the absolute clock is
    // the grid point to rounding, not to the bit, and read as off the grid it held stepIndex, so the
    // next step ended where this one did: 56 of 65 clocks refused, the groundwork review's finding 2)
    if (!(fixed && landed && Math.abs(endTau - proposal) > rounding)) stepIndex++;
    if (recorded) record(h, qStep);
    if (hitEdge) {
      edge++;
      stepIndex = 1;
      segmentStart = 0;
      origin = time;
      tau = 0;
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
      // A differentiated storage output's step-doubling defect has one lower
      // power of h than the state defect.
      const ratio = currentLimited ? (useOlder ? Math.sqrt(inverseError) : inverseError) :
        (useOlder ? Math.cbrt(inverseError) : Math.sqrt(inverseError));
      // Target the interior of the error limit so small changes in the next defect
      // do not repeatedly send an otherwise smooth trajectory through rejection.
      step = Math.min(maxStep, Math.max(opts.minStep, h * Math.max(0.5, Math.min(2, 0.75 * ratio))));
      // (a step cut short to land on a record time, or to reach it evenly, says nothing against the step it was cut from:
      // where its error asks for no smaller step, the next is the one the control had proposed)
      if ((landed || even) && h < intended && 0.75 * ratio >= 1) step = Math.max(step, Math.min(maxStep, intended));
    }
  }

  const terminals = {};
  const controls = model.controlsOf(old.V);
  for (let k = 0; k < nextV.length; k++) {
    const name = model.terminals[k].name;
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
  // (its final state's: conditions.js; steps whose accuracy was the step Newton's floor, not rtol's;
  // a cold start's conserved amounts, the definition's)
  const warnings = cautions(model, old.u, old.uLo, old.V);
  if (diagnostics.changeFloor) warnings.push({ code: 'advance.change-floor', steps: diagnostics.changeFloor, message: `${diagnostics.changeFloor} of its ${diagnostics.accepted} steps had their amounts' error set by the step Newton's resolution (64·levelTol of each amount), not by rtol of their change (errorScale 'change'): the accuracy there is that floor's` });
  const held = cold ? chargedAtRest(model) : [];
  if (held.length) warnings.push(coldCharge(held));
  return {
    ok: true, diagnostics, warnings,
    ...(trace && { trace: traceOut() }),
    state: {
      modelKey: model.key, u: old.u, uLo: old.uLo, time, controls, driveSample: old.V, targets,
      atBreakpoint, status: accepted ? 'stepped' : state?.status ?? 'initial',
      ...(accepted ? { terminals, lastStep } : state?.terminals && {
        terminals: Object.fromEntries(Object.entries(state.terminals).map(([name, value]) => [name, { ...value }])),
        lastStep: state.lastStep,
      }),
      ...(coarseTies.length && (accepted ? { ties: Float64Array.from(coarseTies) } : state?.ties && { ties: Float64Array.from(state.ties) })),
      ...(impulses.length && { impulses }),
      ...(dtLast > 0 && { history: { step: dtLast, previous: { u: older.u, uLo: older.uLo, V: older.V, time: older.time } } }),
    },
  };
}

// Each terminal's cross-section (m², 1 planar): a contact's A at its end node (where A vanishes there, a
// sphere's centre, its first segment's), a port's mean over its window (its nodes' ∫A dx over the
// window's length).
export function terminalAreas(model) {
  const { grid, ports = [] } = model.spec;
  return model.terminals.map((t) => {
    if (t.name === 'left' || t.name === 'right') {
      const g = t.name === 'left' ? 0 : grid.nNodes - 1;
      return grid.area[g] > 0 ? grid.area[g] : grid.segArea[t.name === 'left' ? 0 : grid.nNodes - 2];
    }
    const p = ports.find((q) => q.name === t.name);
    return p ? p.nodes.reduce((q, nd) => q + nd.w, 0) / (p.to - p.from) : 1;
  });
}
