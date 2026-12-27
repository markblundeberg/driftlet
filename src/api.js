// driftlet 2.0's public API: compile(def) → an immutable device with six verbs.
//
// CONTRACT
//
// compile(def) → Device: def a 2.0 definition (api-definition.js translates it onto src's compile;
// a definition it can't compile throws a DefinitionError naming the path and the fix). The device
// holds no state and never changes (frozen). It reads:
//   dev.definition (a copy of the definition, its library merged), dev.terminals (names),
//   dev.x (node positions, m), dev.gating ({ 'A|B': { k, inside, voltage } } per gated face).
// Its verbs each take one options object and return one envelope (a result):
//   { kind, ok, reason?, warnings: [{ code, message, fix?, detail, where?, note? }], diagnostics, state?, start?, …readouts }
//   solve({ from?, V?, I?, R?, light?, newtonOnly?, budgetMs?, numerics? })  state 'steady', done
//   advance({ from?, by | to, until?, V?, I?, R?, light?, record?, rtol?, maxStep?, method?, step?, budgetMs?, promise?, numerics? })
//                                                                  state 'stepped', done, trace with record, stopped with until
//   impedance({ from, terminal = 'right', f | omega | rates, profiles?, numerics? })   f, omega, Z, Y, currents, points
//                                                                  (currents: every terminal's, by name, per volt of the excited one's;
//                                                                  profiles: true, each points[k].profile, the response inside)
// An impedance profile is a stability mode's profile in shape (src/mode-shapes.js), so one reader
// draws both, and sits on its point beside the point's ok and reason (a failed point has none). It is
// per volt of the excited terminal's δV, held at a voltage or driven by a current alike (profile.terminals
// [terminal].V is 1 + 0i): a current-driven column is divided by the δV it makes, so the profile, Y and
// currents are one response in one unit, and per A/m² of the drive a profile is profile·Z (behind a
// series R, per volt of the source, as Y is: the terminal's own V is then 1 − R·Y). Typed arrays
// and plain objects only, so it posts out of a Worker. 1.x's r.profiles[k] throws its rename. The solver's
// raw hook, numerics.response (views of its work arrays, in slots no result names), is refused by name.
//   stability({ from, modes?, shifts?, contour?, numerics? })       verdict, modes [{ re, im, error, profile, left }], window
//                                                                  (each mode's shapes in the result's readouts: src/mode-shapes.js)
//   branch({ from, terminal = 'right', to, stability = true, budgetMs?, numerics? })  points (each with its state), events, end, done,
//                                                                  state (its last point's, so from: br is where it ended)
//   regrid(grid) → Device (same physics); edit(patch) → Device ('/'-paths by name);
//   carry(state) → a result whose state is the state on this device, from any device of its
//   lineage (the compile() it came from and every regrid and edit of it or of them, either way: a
//   parent's, a child's, a sibling's), by src's carry rules (carry.js), which match by name. A state
//   the device returned keeps that device's model alive, so it carries as long as it is held; no device
//   holds the models it came from. A copy of a state that shares none of its arrays (cloned, posted)
//   keeps nothing, so only this device's own carries (a Worker's device finds its siblings among those
//   it holds); a spread copy shares them, and carries as the state does.
// retime(state, t) (exported beside compile) → the same state on a clock that reads t now: every time it
// carries, its BDF2 history's and impulses' too, moved together, so the next advance continues it as on
// the old clock; a waveform's knots and record times are the caller's to shift (the kit's shift).
// Where a call starts: from left out is cold (the definition's own start; start: 'cold'); from: r or
// from: r.state is exactly that state and its drive (start: 'from'); from present but undefined or
// null throws a CallError (a ramp loop's s.state after a failure would otherwise restart cold); a
// cold advance, which starts at the c0 written, throws a CallError where a strictly neutral region's
// c0 isn't neutral (definition.js c0OffNeutral: the node, its charge, a balancing c0); a
// failed result passed as from throws a ResultError with its reason; a state of another device
// throws a CallError naming carry. A terminal the call doesn't name keeps the drive of the state it
// starts from (cold, the definition's); naming I on a terminal held at V (or R, or V on one held at
// I) switches its kind for the call, the state carried exactly. impedance, stability and branch
// need from: a steady state (a solve's or a branch's), and never solve for you.
// Terminals: 'left' is the contact at x = 0 (the first region's outer end), 'right' the one at the last
// region's far end, then each port by its name. A terminal's V is its metal's electrons' level (a bath's:
// its reference electrode's reading; reference 'phi': the bath's φ), in volts on one scale for every
// terminal, so right.V − left.V is what a voltmeter between the two wires reads; its current is into
// the device (a diode with its p side on the right is forward biased at right.V > left.V, its current
// into the right terminal positive). A terminal nothing passes (a sealed end, a port of neutral species)
// takes no drive, Z or branch; nor does the only terminal anything passes beside sealed ends (its
// current 0 by charge conservation, its V a gauge), which holds V = 0. Warnings carry a code to filter on: 'grid.error' (a solve's
// current, voltage, supply or reaction off by over 1% on its grid, by how much and which way: grid-voice.js), 'grid.debye' (a layer the grid
// doesn't resolve past its kind's measured 1% error), 'grid.depleted' (a neutral salt running out inside a cell, what flows there too large, by how much),
// 'grid.salt-end' (a sealed salt under current, the voltage too small as an end empties), 'grid.drift' (a varying flux drifting through cells
// longer than kT/(qE): conditions.js), 'grid.front' (in a transient, a front still inside a contact's or a reacting face's
// first cell, its flux unresolved: conditions.js), 'cold.sealed', 'statistics.debye-huckel',
// 'statistics.degenerate', 'statistics.concentrated' (an ideal solution's solutes past 10 mol/L at a node:
// conditions.js), 'definition.barrier' (a pinned contact holding a carrier far inside its band), 'definition.beam-twice' (two
// sources that look like one beam, each taking all of it), 'solve.unbounded', 'solve.slow' (a steady state that a part only
// slow flows reach would take years to come to: how long), 'solve.frozen' (a reaction far from equilibrium that nothing balances, at a
// rate below the solve's resolution: steady.js frozenReactions), 'advance.change-floor', 'advance.runaway' (a held current
// past an electrode's limiting current: its exhausted species, the limit, V's rate), 'advance.unstable-rest'
// (a call ending at a steady state a growing mode leaves, stepped over: its growth rate and period), 'branch.unlocated',
// 'advance.budget' (a call budgetMs stopped short of to: the time reached, and a promise over 3× there),
// 'advance.behind' (frame after frame so stopped, each asking for a new end: the share of the speed asked),
// 'advance.state-error' (a returned state's carried error over 3× its scale after its reruns, or carried in:
// where, its ratio, error and scale; floored where concentrationAtol held its level), 'advance.accuracy' (a current or a
// floating V over 3× its scale by what earlier calls left, or a current by what is small beside its largest: what, its error, ratio,
// carriedIn and largest), 'advance.gauss-fallback'
// (steps that fell back from Gauss's first form onto the ordinary rows' rounding), 'advance.current-resolution'
// (a current whose error is over 3·(rtol·|I| + currentAtol) and over its resolution, within the promise only
// through the resolution its scale adds: the terminal, the error, the resolution; good to about the error),
// 'advance.split-unread' (a source's terminal whose conduction and displacement are NaN beside its current: its
// charge's Ramo weight not found, its conduction not its supplies' rates alone),
// 'branch.budget' (a branch budgetMs stopped short of to: the V reached, and how to continue),
// 'advance.settled' (a run from a steady state with nothing changed, the c0 written somewhere else),
// 'advance.past-waveform' (a waveform that ends no later than the call's start, held at its last value),
// 'record.face' (a probe on a face that named no region, its two sides apart: the left one read, probe its index),
// 'advance.waveform-dropped' (a state whose call drove a terminal by a waveform that goes on past where it
// stopped, continued by a call that doesn't name that terminal: held at the wave's value there),
// 'steady.run-flat' (a closed cell's steady state, what its electrodes use gone), 'branch.mismatch', 'stability.left' (a mode's left null: a store no readout names, or not representable), 'stability.compression' (a verdict other than 'stable' beside a store that curves down only along a sealed liquid's compression ε, which the model gives no energy), 'impedance.neutral-bulk', 'carry.restart', 'definition.profile' (a region's table
// covering under half its region: a profile is in device x), 'definition.left-behind' (a window, a light's end, a profile or a cross-section an edited length left in its old x: left-behind.js), 'transport.doping-mobility' (lightly doped
// Si mobility at 10¹⁷ cm⁻³ of dopants or more), 'units.D' (a definition's D over 1 m²/s), 'units.gates' (Hodgkin and Huxley's gates at rates for another temperature than the device's), 'light.silicon' (silicon's sunlight on another semiconductor),
// 'carry.charge' (a held voltage's stored
// charge moved by a carry, its before and after, and amounts as carry.amount's), 'carry.amount' (a conserved total the
// carry didn't keep: amounts, each what, before and after), 'carry.c0' (a region's c0 changed, which a carried state doesn't read), 'carry.current' (a carried state's current unread) (docs/internals.md, "Messages,
// warnings"); none where nothing is past its threshold.
// Controls: { V: { terminal: volts }, I: { terminal: A/m² into the device }, R: { terminal: Ω·m² }, light }, light
// the definition's times a multiple, one for every source (0.5) or { source: multiple }: 1 the definition, 0 dark
// (held by a call that doesn't name it as a terminal's drive is; a state's controls.light has every source's,
// and is left out where all are 1); in advance a V, I or light may be a waveform, { t, values, repeat? } (the kit's pulse, square, triangle,
// ramp), on the state's clock, its knots the step control's breakpoints. Options that collide are
// named apart: the call's accuracy knobs at the top (advance's rtol, maxStep, method, step), solver
// internals under numerics, checked by name.
// budgetMs (solve and advance; ms ≥ 0, Infinity or none for no budget, the clock then never read):
// advance checks a finite budget between attempts. A spent frame returns ok: true, done: false,
// its state and trace, and warning 'advance.budget'. The clock stays put when no attempt was
// accepted, and the next trial is carried by the state. Resume with advance({ from: r, to, budgetMs }).
// Stopped among steps the clock can't tell apart, the state carries the run's own (advance.js, its head). solve's first Newton round
// is whole, and a budget spent after it returns ok:
// false, done: false, its detail "budget spent, not refused" and no state (a solve's work before it
// converges is no state). branch stops between steps, at a point a continuation can start from (its
// stability mark decided, certified at fixed drive): ok: true, done: false, its points so far, the
// warning 'branch.budget'; its last point's state carries the trace's own (tangent, step, the start's
// drive), so branch({ from: br, terminal, to, budgetMs }) along the same terminal to the same to
// continues it, and a chain retraces the straight call's points. A result's done is true for every ok
// result a budget didn't stop.
// record: { every | times, probes? }: probes ({ x, species, quantity: 'c' | 'mu' | 'V', region? },
// { x, quantity: 'phi' }, { interface: 'A|B', flux | gate }: probes.js) read at each time landed on,
// trace.probes[j][k], through the same readout as the result's, each checked by name before a step.
// A positive by that cannot advance the clock or rounds by more than 0.1% is refused with its duration,
// clock resolution and remedy, retime (advance.js): the cutoff guards a pulse's length, not accuracy,
// and the promise for an accepted call is at its reported time.
// A wrong call (an unknown option, the wrong type, from undefined, a foreign state, a 1.x spelling)
// throws a CallError naming the fix; a call that runs and can't answer returns ok: false with its
// reason. Every result names the device's species, species: [{ name, z }] in the definition's order
// (1.x's r.species; plain data). A result's readouts are lazy (one solution() on first read): x, phi, mu, c, V, Vstd, muStd,
// flux (each species' along x, per segment), time, terminals[name] = { V, current, charge, supply },
// interfaces['A|B'] = { flux: { species }, displacement, gates, planes, adsorbates, rates, made,
// oneWay, diffuse, V, dipole, sheetCharge (a pinned or capacitive face's), and on a conductor face with a surface theta { species } and bare } (V
// and dipole throw why where the face has none: readout.js
// faceReadouts), ports[name], bulkReactions, light[name] = { rate, total, multiple, and a beam's absorbed and transmitted }, amounts (what the device
// conserves: [{ label, amount, closed }]), electrolytes, mixtures, and the indicators (electrodes['A|B'],
// resolution, layers, neutralBulk, gridLayers). On a failed result each
// readout it lacks, and its state, throws a ResultError naming the reason when read; those
// getters are not enumerable, so a failed result logs, spreads and posts. A partial result keeps
// what it has (advance its trace to where it stopped, stability its verdict 'undecided' and verified
// modes, branch its points). 1.x's readouts (r.current, r.converged, r.terminalVoltage, r.contacts,
// and every other field of a 1.x solution 2.0 names otherwise or lacks: RETIRED_READS) throw their
// rename, and an advance that recorded nothing throws its trace's. Every message is in the
// definition's names (names.js) and the public API's spelling (api-definition.js respell).
// Device (1.x's entry point) is a stub that throws its rename; so are DeviceError and
// SolverError, made or asked of an error (instanceof).
import { compile as compile2 } from './compile.js';
import { solve as solve2, newton as newton2, SOLVE_KEYS, ACCEPTED } from './steady.js';
import { affine, evaluateState, workspace } from './assemble.js';
import { levelAt } from './layout.js';
import { gridError } from './grid-error.js';
import { gridVerdict, FLOW_ERROR } from './grid-voice.js';
import { aside, cautions, crowded, runFlat } from './conditions.js';
import { advance as advance2, ADVANCE_KEYS, clockSpanProblem, clockResolution, ownClock } from './advance.js';
import { impedance as impedance2, IMPEDANCE_KEYS } from './impedance.js';
import { stability as stability2, STABILITY_KEYS } from './stability.js';
import { modeShapes, leftMissing } from './mode-shapes.js';
import { branch as branch2, BRANCH_KEYS } from './branch.js';
import { solutionParts as solutionParts2 } from './readout.js';
import { carry as carry2, stateModel, familyHas } from './carry.js';
import { named, wording, observed } from './names.js';
import { nearest, RENAMES } from './options.js';
import { translate, respell, DefinitionError, isObj, isWave, editDefinition, restarted, regridDefinition, copyPlain, valueAt } from './api-definition.js';
import { placesGiven, leftBehindWarnings } from './left-behind.js';
import { extremeDiffusivityWarnings, siliconLightWarnings, unitWarnings } from './unit-warnings.js';
import { c0OffNeutral } from './definition.js';
import { probeReader } from './probes.js';
import { VISIBLE, fig, spots, coded } from './plain-words.js';
import { plainly } from './refusals.js';
import { ours } from './uncaught.js';

/** @typedef {import('./types.js').Definition} Definition */
/** @typedef {import('./types.js').GridOptions} GridOptions */
/** @typedef {import('./types.js').From} From */
/** @typedef {import('./types.js').State} State */
/** @typedef {import('./types.js').SolveOptions} SolveOptions */
/** @typedef {import('./types.js').AdvanceOptions} AdvanceOptions */
/** @typedef {import('./types.js').ImpedanceOptions} ImpedanceOptions */
/** @typedef {import('./types.js').StabilityOptions} StabilityOptions */
/** @typedef {import('./types.js').BranchOptions} BranchOptions */
/** @typedef {import('./types.js').SolveResult} SolveResult */
/** @typedef {import('./types.js').AdvanceResult} AdvanceResult */
/** @typedef {import('./types.js').ImpedanceResult} ImpedanceResult */
/** @typedef {import('./types.js').StabilityResult} StabilityResult */
/** @typedef {import('./types.js').BranchResult} BranchResult */
/** @typedef {import('./types.js').CarryResult} CarryResult */

export { DefinitionError };
/** A wrong call: an unknown option, the wrong type, from undefined, a foreign state, a 1.x spelling. Its message names the fix. */
export class CallError extends Error {
  /** @param {string} message */
  constructor(message) {
    super(message);
    this.name = 'CallError';
    ours(this);
  }
}
/** A read of what a failed result lacks (its state, a readout), or of a 1.x readout: its message says why. */
export class ResultError extends Error {
  /** @param {string} message */
  constructor(message) {
    super(message);
    this.name = 'ResultError';
    ours(this);
  }
}

// --- 1.x spellings: each meets its 2.0 form
const SET = 'set() became three verbs in 2.0: a drive is a control of the call (dev.solve({ from, V: { right: 0.4 } })), a new grid is dev.regrid(grid), a hardware change is dev.edit(patch); a state moves to the new device by newDev.carry(state)';
// (by verb: a rename is its own verb's, so each names an option that verb takes, its target in to, which
// test/api-migration.test.js follows on every verb; a key with no rename on a verb meets the nearest of that
// verb's own options or numerics. One table for every verb would send impedance's frequencies to stability's
// shifts and solve's tol to advance's rtol)
const BY_TO = "advance takes by (a duration) or to (a time on the state's clock) in 2.0";
const STATE = { to: 'from', say: 'a call starts from: from: r or from: r.state in 2.0' };
export const OPTION_RENAMES = {
  solve: {
    tol: { to: 'numerics.rtol', say: "solve has no tol in 2.0: its row tolerance is solver internals, numerics: { rtol } (relative to each row's scale, 1e-11 by default)" },
    continuation: { to: 'branch', say: 'solve ramps and continues by itself in 2.0; a path you want to see is dev.branch({ from, terminal, to })' },
    // (1.x's continuation steps: its nearest spelling, numerics.maxStep, is a Newton step's cap in
    // thermal units, another knob)
    maxSteps: { to: 'numerics.maxIterations', say: "solve has no maxSteps in 2.0: it ramps and continues by itself until it converges or says why; its Newton iterations are numerics: { maxIterations } (200 by default)" },
    state: STATE,
  },
  advance: {
    tol: { to: 'rtol', say: "tol became rtol in 2.0: relative, with global error control (1e-3 by default), not 1.x's absolute thermal units" },
    dtMax: { to: 'maxStep', say: 'dtMax became maxStep in 2.0' }, dt0: { to: 'numerics.initialStep', say: 'dt0 became numerics.initialStep in 2.0' },
    // (1.x's maxSteps paused a run, ok and not done, its state kept; numerics.maxAttempts, its nearest
    // spelling, is a cap that refuses)
    maxSteps: { to: 'budgetMs', say: "advance has no maxSteps in 2.0: 1.x's paused the run after that many steps (not done, the state kept); 2.0 pauses by a page's frame, budgetMs (ok, done: false, the state reached; go on with advance({ from: r, to, budgetMs })), or by time, by or to. numerics.maxAttempts caps the step attempts and refuses past it (solver internals), no pause" },
    probes: { to: 'record', say: "probes moved into record in 2.0: record: { every: Δt, probes: [{ x, species }, { interface: 'A|B', gate }] }, read at each time the record lands on (r.trace.probes)" },
    tEnd: { to: 'by', say: BY_TO }, t1: { to: 'by', say: BY_TO }, state: STATE,
  },
  impedance: {
    frequencies: { to: 'f', say: "frequencies became f in 2.0 (Hz, a list: impedance({ from, f: [1, 1e3] })), or omega in rad/s" },
    terminals: { to: 'terminal', say: "impedance excites one terminal per call in 2.0: terminal: 'right'" },
    omegas: { to: 'omega', say: 'omegas is omega in 2.0 (rad/s; or f in Hz)' }, state: STATE,
  },
  stability: {
    frequencies: { to: 'shifts', say: 'frequencies (Hz) became shifts, in s⁻¹: a frequency f is the shift { re: 0, im: 2πf }' },
    profiles: { to: 'modes', say: "profiles: every mode carries its shapes in 2.0, r.modes[k].profile (each readout's change per unit of the mode) and r.modes[k].left (the mode's amplitude per unit of each stored readout)" },
    state: STATE,
  },
  branch: {
    // (1.x returned the trace so far; numerics.maxSteps refuses past it)
    maxSteps: { to: 'budgetMs', say: "branch has no maxSteps in 2.0: 1.x's returned the trace's points so far; 2.0 stops a trace partway by budgetMs (ok, done: false, its points so far; go on with branch({ from: br, terminal, to, budgetMs })), or a nearer to. numerics.maxSteps caps its steps and refuses past it (solver internals), no pause" },
    state: STATE,
  },
};
const PROFILES_MOVED = "r.profiles[k] became r.points[k].profile in 2.0: impedance({ from, f, profiles: true }), each point's response inside the device per volt of the excited terminal (phi, mu, c per node, as a stability mode's profile)";
const STATUS_WORDS = { stepped: "an advance's (a stepped state)", carried: "a carry's (a carried state, not yet solved)", initial: 'an initial state' };

function need(ok, message, E = CallError) { if (!ok) throw new E(message); }
// src's refusal of what a call asked for (a drive's variant the definition refuses, a control compile's
// checkControls refuses, a state carry can't map): a CallError in the definition's names and the public
// spelling, never a SliceError or RangeError past the facade
const SRC2_REFUSALS = new Set(['SliceError', 'CompileError', 'CarryError', 'RangeError']);
function calling(verb, meta, run) {
  try {
    return run();
  } catch (error) {
    if (!SRC2_REFUSALS.has(error?.name) || error instanceof CallError) throw error;
    throw new CallError(`${verb}: ${respell(error.message, meta)}`);
  }
}
// advance's accuracy knobs, by value (unchecked, a wrong one would run: method 'euler' as "unknown time
// formula", rtol 0 through a thousand rejected steps)
function accuracyOf(opts) {
  need(opts.method === undefined || ['bdf2', 'be'].includes(opts.method), `advance: method is 'bdf2' (BDF2, the default) or 'be' (backward Euler), got ${JSON.stringify(opts.method)}`);
  need(opts.rtol === undefined || (typeof opts.rtol === 'number' && opts.rtol > 0 && opts.rtol < 1), `advance: rtol is a relative accuracy between 0 and 1 (1e-3 by default; 1e-4 for a finer trace), got ${JSON.stringify(opts.rtol)}`);
  need(opts.maxStep === undefined || (typeof opts.maxStep === 'number' && opts.maxStep > 0), `advance: maxStep is the longest step, a time > 0 (s; Infinity for none), got ${JSON.stringify(opts.maxStep)}`);
  need(opts.step === undefined || (typeof opts.step === 'number' && Number.isFinite(opts.step) && opts.step > 0), `advance: step is a fixed step, a time > 0 (s), got ${JSON.stringify(opts.step)}`);
}

// budgetMs, a call's wall-time budget (ms): a number ≥ 0, Infinity for none (the clock then never read)
function budgetOf(verb, opts) {
  need(opts.budgetMs === undefined || (typeof opts.budgetMs === 'number' && opts.budgetMs >= 0), `${verb}: budgetMs is a wall-time budget in ms, a number ≥ 0 (Infinity for none), got ${JSON.stringify(opts.budgetMs) ?? String(opts.budgetMs)}`);
  return opts.budgetMs === undefined ? {} : { budgetMs: opts.budgetMs };
}

function checkOptions(verb, opts, known, spec) {
  need(opts === undefined || isObj(opts), `${verb} takes one options object in 2.0, ${verb}({ … })${verb === 'advance' ? ": advance({ from, by: dt }) or advance({ from, to: t }) (1.x's advance(tEnd) was absolute)" : verb === 'impedance' ? ": impedance({ from, f: [...] }) about a steady state (from: dev.solve(…); 2.0 doesn't solve one for you)" : ''}`);
  for (const k of Object.keys(opts ?? {})) {
    if (known.includes(k)) continue;
    const renamed = OPTION_RENAMES[verb]?.[k];
    if (renamed) need(false, `${verb}: ${renamed.say}`);
    // (a 1.x name its numerics took, by options.js's renames, before the nearest of the verb's own options,
    // which spelling alone picks (tol is no to); failing that, of its numerics, solver internals by name)
    const old = RENAMES[k]?.split(' ')[0].split(':')[0];
    let near = old && known.includes('numerics') && numericsAllowed(verb).includes(old) ? `numerics.${old}` : nearest(k, new Set(known));
    if (!near && known.includes('numerics')) {
      const inner = nearest(k, new Set(numericsAllowed(verb)));
      if (inner) near = `numerics.${inner.split(' ')[0]}`;
    }
    need(false, named(spec, `${verb}: ${JSON.stringify(k)} is not an option${near ? `: did you mean ${near}?` : ''} (${verb} takes ${known.join(', ')})`));
  }
}

// numerics: a verb's solver internals, by name (src's options less what the call sets itself)
const RESERVED = {
  solve: ['identities', 'traceCuts', 'trace', 'budgetMs', 'budgetStrict'], advance: ['t0', 't1', 'breakpoints', 'record', 'rtol', 'maxStep', 'method', 'step', 'budgetMs', 'linearDrive', 'until'],
  impedance: ['terminals', 'omegas', 'rates', 'trace', 'response', 'profiles'], stability: ['modes', 'shifts', 'contour', 'traceArnoldi'], branch: ['terminal', 'to', 'trace', 'budgetMs', 'stability'],
};
const SRC2_KEYS = { solve: SOLVE_KEYS, advance: ADVANCE_KEYS, impedance: IMPEDANCE_KEYS, stability: STABILITY_KEYS, branch: BRANCH_KEYS };
const numericsAllowed = (verb) => [...SRC2_KEYS[verb]].filter((k) => !RESERVED[verb].includes(k));
function numericsOf(verb, numerics) {
  if (numerics === undefined) return {};
  need(isObj(numerics), `${verb}: numerics is an object of solver options by name`);
  const allowed = numericsAllowed(verb);
  for (const k of Object.keys(numerics)) {
    if (allowed.includes(k)) continue;
    if (RESERVED[verb].includes(k) && ['rtol', 'maxStep', 'method', 'step', 'modes', 'shifts', 'contour', 'terminal', 'to', 'budgetMs', 'stability', 'profiles'].includes(k)) need(false, `${verb}: numerics.${k}: ${k} is the call's own, at the top level (${verb}({ ${k}, … }))`);
    // (impedance's raw hook: views of its work arrays in the layout's slots, valid only inside the call)
    if (verb === 'impedance' && k === 'response') need(false, "impedance: numerics.response is the solver's internal hook (its raw work arrays, in slots no result names): the response itself, in the result's readouts, is profiles: true (r.points[k].profile: phi, mu, c per node, per volt of the excited terminal)");
    const near = nearest(k, new Set(allowed));
    need(false, `${verb}: numerics.${JSON.stringify(k).slice(1, -1)} is not a numerics option${near ? `: did you mean ${near}?` : ''} (${verb}'s numerics: ${allowed.join(', ')})`);
  }
  return { ...numerics };
}

// --- controls and waveforms
function checkWave(w, path) {
  need(w.t.length > 0 && w.t.length === w.values.length, `${path}: a waveform is { t: [...], values: [...] } of one length`);
  w.t.forEach((t, k) => need(typeof t === 'number' && Number.isFinite(t) && (k === 0 || t >= w.t[k - 1]) && (k < 2 || !(t === w.t[k - 1] && t === w.t[k - 2])), `${path}.t must be finite and nondecreasing, at most two points at one time (a step), but t[${k}] is ${t}`));
  w.values.forEach((v, k) => need(typeof v === 'number' && Number.isFinite(v), `${path}.values[${k}] must be a finite number, got ${v}`));
  need(w.repeat === undefined || typeof w.repeat === 'boolean', `${path}.repeat is true or false`);
  need(!w.repeat || w.t.at(-1) > w.t[0], `${path}: a repeating waveform spans a period > 0`);
  for (const k of Object.keys(w)) need(['t', 'values', 'repeat'].includes(k), `${path}.${k}: a waveform is { t, values, repeat }`);
}
// The time of a waveform's point k in its period q: its knots are breakpoints, met and read to the bit, so each is written
// here alone. A period's end is the next one's start, one time and not two a rounding apart.
const knotAt = ({ t }, P, q, k) => (P > 0 && t[k] === t.at(-1) ? t[0] + (q + 1) * P : t[k] + q * P);
const periodOf = (w) => (w.repeat ? w.t.at(-1) - w.t[0] : 0);
// a waveform at t: 'left' the value arriving at t (a step's first point), 'right' leaving it. A knot is matched exactly
// and keeps a step's two sides (a time rounded near a knot is read by interpolation, on its own side of it)
export function waveAt(w, t, side) {
  const ts = w.t, vs = w.values, n = ts.length, P = periodOf(w);
  const q = P > 0 && t > ts[0] ? Math.floor((t - ts[0]) / P) : 0;
  const hits = [];
  for (const qq of P > 0 ? [q - 1, q, q + 1] : [0]) {
    if (qq < 0) continue;
    for (let k = 0; k < n; k++) if (knotAt(w, P, qq, k) === t) hits.push([qq, k]);
  }
  if (hits.length) {
    const [qq, k] = side === 'left' ? hits[0] : hits.at(-1);
    // (leaving a period's end, the next's first value; arriving at a period's start, the last one's last)
    if (P > 0 && side === 'right' && k === n - 1) return vs[0];
    if (P > 0 && side === 'left' && k === 0 && qq > 0) return vs[n - 1];
    return vs[k];
  }
  const s = t - q * P;
  if (s <= ts[0]) return vs[0];
  if (s >= ts[n - 1]) return vs[n - 1];
  const k = ts.findLastIndex((x) => x <= s);
  return vs[k] + ((vs[k + 1] - vs[k]) * (s - ts[k])) / (ts[k + 1] - ts[k]);
}
// a waveform's first knot after t, Infinity past its last
export function nextKnot(w, t) {
  const P = periodOf(w), n = w.t.length;
  // (its points are in order, so in one of these periods the first after t is found by halves)
  for (let q = P > 0 ? Math.max(0, Math.floor((t - w.t[0]) / P) - 1) : 0, periods = P > 0 ? 4 : 1; periods > 0; q++, periods--) {
    if (!(knotAt(w, P, q, n - 1) > t)) continue;
    let lo = 0, hi = n - 1;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (knotAt(w, P, q, mid) > t) hi = mid; else lo = mid + 1; }
    return knotAt(w, P, q, lo);
  }
  return Infinity;
}
// its knots between two times
export function knots(w, t0, t1) {
  const out = [];
  for (let t = nextKnot(w, t0); t < t1; t = nextKnot(w, t)) out.push(t);
  return out;
}
// a waveform's corners: w without the points it runs straight through, its slope the same on both sides to 1e-9 (its
// first and last points beside a hold: the hold's slope is 0). Where nothing is left, w holds one value: its first point
const bent = new WeakMap();
function corners(w) {
  if (bent.has(w)) return bent.get(w);
  const { t, values: v } = w, n = t.length, slope = (k) => (k <= 0 || k >= n ? 0 : (v[k] - v[k - 1]) / (t[k] - t[k - 1]));
  const at = t.map((_, k) => k).filter((k) => {
    if (w.repeat && (k === 0 || k === n - 1)) return true;
    const a = slope(k), b = slope(k + 1);
    return !(Number.isFinite(a) && Number.isFinite(b) && Math.abs(a - b) <= 1e-9 * Math.max(Math.abs(a), Math.abs(b))); // (a step's slope is infinite)
  });
  const out = { t: at.map((k) => t[k]), values: at.map((k) => v[k]), ...(w.repeat && { repeat: true }) };
  bent.set(w, out);
  return out;
}
// Whether a page's clock is leaving the run behind. A frame its budget stopped, after which the next asks for another
// end, is time of the device's never shown; one that asks for the same end again is only a long call in slices, and
// begins the count afresh, as a frame that reaches its end does. But once BEHIND it, a clock stopped at the run's end is
// still the clock the run is behind, and is taken to go on as it went. past: the count the state carries, { to, frames, ran,
// spans, moved, weight } (s of the device's time, the last frames' weighing most: what was run, the frames' own spans, what
// the ends moved on by, and the weights' sum) → { state, said }, the warning after BEHIND such frames in a row that ran under half of what was
// asked; null where this frame reached its end. A page whose ends follow a clock asks what they move on by, one that counts
// each from the state it reached asks the span (its ends move on by what was run alone).
const BEHIND = 10;
function behind(past, raw, t0, t1) {
  if (!raw.diagnostics?.budget?.stopped) return null;
  const went = raw.state.time - t0, stopped = past?.to === t1;
  if (!past || (stopped && past.frames < BEHIND)) return { state: { to: t1, frames: 0, ran: 0, spans: 0, moved: 0, weight: 0 } };
  const [span, move] = stopped ? [past.spans / past.weight, past.moved / past.weight] : [t1 - t0, t1 - past.to];
  const state = { to: t1, frames: past.frames + 1, ran: 0.9 * past.ran + went, spans: 0.9 * past.spans + span, moved: 0.9 * past.moved + move, weight: 0.9 * past.weight + 1 }, { frames } = state;
  const speed = state.ran < 0.5 * state.moved ? state.ran / state.moved : state.ran / state.spans;
  if (frames < BEHIND || !(speed < 0.5)) return { state };
  const by = Number(went.toPrecision(2)), share = speed < 1e-3 ? 'under 0.1%' : `about ${fig(100 * speed, 2)}%`;
  // (by, what this frame ran, is in no fix: just past a jump each frame runs more than the last, and one that asks for no more than that crawls)
  return { state, said: { code: 'advance.behind', speed, frames, ...(by > 0 && { by }), message: `The run is going at ${share} of the speed the page asks for, as it often does for a moment after a sudden change. What it shows is right, only later than it should be.`,
    fix: "Let it go on: just after a start or a jump the steps are tiny, and they grow. Where the line stays, lighten them (promise: false, a larger rtol, a coarser grid), or let the page's clock run slower against the device's.",
    detail: `${frames} frames in a row were stopped by their budgetMs short of the end they asked for, which moved on: of the device's time asked for, ${share} was run (this frame ${went} s of ${t1 - t0} s)` } };
}
// whether t is one of w's knots, to the bit
const onKnot = (w, t) => { const P = periodOf(w), q = P > 0 ? Math.max(0, Math.floor((t - w.t[0]) / P)) : 0; return [q - 1, q, q + 1].some((qq) => qq >= 0 && (P > 0 || qq === 0) && w.t.some((_, k) => knotAt(w, P, qq, k) === t)); };

// a terminal nothing passes (a contact with no connected charged species and no plate, a port of neutral
// species): its current is 0 at any drive, so a drive there, or Z read there, answers nothing (a diode would
// "solve" at 0.5 V passing 0)
const DEAD = 'nothing passes it: its contact connects no charged species and has no capacitive or pinned plate (a port: it exchanges only neutral species)';
// the only terminal anything passes, every other sealed: its current is 0 at any drive by charge conservation
// and its V a gauge, so it holds V = 0 and takes no I, R or V(t) (a diode with its right end sealed would
// "solve" at 0.5 V passing 0)
const LONE = "it is the only terminal anything passes (every other is sealed: no connected charged species, no capacitive or pinned plate), so by charge conservation its current is 0 at any drive and its V only moves every level together (a gauge). Give another end a contact that conducts (the kit's ohmic({ V })) or a plate";
// The call's light: a multiple of what the definition gives, one for every source or { source: multiple }, by name
// → { name: multiple or waveform }. sources: [{ name, kind: 'flux' | 'rate', dark }], the definition's. (Also live's)
const MULTIPLE = "a multiple of the definition's light, a number ≥ 0 (1 is the definition, 0 is dark)";
export function lightOf(where, light, sources, { waves = false } = {}) {
  const prefix = where ? `${where}: ` : '', names = sources.map(({ name }) => name);
  need(light !== null && !Array.isArray(light), `${prefix}light is one multiple for every source (light: 0.5) or one each by name (light: { ${names[0] ?? 'sun'}: 0.5 }), got ${JSON.stringify(light)}`);
  need(sources.length, `${prefix}light: this device has no light to turn: give its definition one, light: { sun: { material, flux, alpha } }, and light: 0.5 is then half of it`);
  const given = isObj(light) && !isWave(light) ? Object.entries(light).map(([name, v]) => [`light.${name}`, v, [name]]) : [['light', light, names]], out = {};
  for (const [path, v, to] of given) {
    const of = sources.filter(({ name }) => to.includes(name));
    need(of.length, `${prefix}${path}: no light '${to[0]}' (this device has ${names.join(', ')})`);
    if (isWave(v)) {
      need(waves, `${prefix}${path}: a waveform is a control of advance() (${where} holds a number)`);
      checkWave(v, `${prefix}${path}`);
      v.values.forEach((x, k) => need(x >= 0, `${prefix}${path}.values[${k}] must be ${MULTIPLE}, got ${x}`));
    } else need(typeof v === 'number' && Number.isFinite(v) && v >= 0, `${prefix}${path} must be ${MULTIPLE}${waves ? ' or a waveform (the kit\'s pulse, square, …)' : ''}, got ${typeof v === 'number' ? v : JSON.stringify(v) ?? String(v)}`);
    // (a multiple of nothing: a slider on it would stay dark without a word. 0 and 1 say what it is)
    need(v === 1 || (isWave(v) ? v.values.every((x) => x === 0) : v === 0) || !of.every(({ dark }) => dark), `${prefix}${path}: its ${of[0].kind} is 0 in the definition, so every multiple of it is dark: give the definition the light that 1 stands for, and hold light: 0 where it is off`);
    for (const { name } of of) out[name] = v;
  }
  return out;
}
export const lightSources = (light) => Object.entries(light ?? {}).map(([name, l]) => { const kind = l.rate !== undefined ? 'rate' : 'flux'; return { name, kind, dark: l[kind] === 0 }; });

function controlsOf(verb, opts, terminals, { waves = false, dead = [], shut = [], lone = null, sources = [] } = {}) {
  const ctl = {}, list = [];
  if (opts.light !== undefined) {
    ctl.light = lightOf(verb, opts.light, sources, { waves });
    for (const [name, w] of Object.entries(ctl.light)) if (isWave(w)) list.push({ k: 'light', name, w });
  }
  for (const k of ['V', 'I', 'R']) {
    const part = opts[k];
    if (part === undefined) continue;
    need(isObj(part), `${verb}: ${k} is { terminal: value } by name, e.g. ${k}: { right: ${k === 'R' ? 50 : 0.4} }`);
    for (const [name, v] of Object.entries(part)) {
      need(terminals.includes(name), `${verb}: ${k}.${name}: no terminal ${JSON.stringify(name)} (this device has ${terminals.join(', ')})`);
      need(!dead.includes(name) || (k === 'I' && v === 0) || (k === 'V' && shut.includes(name)), `${verb}: ${k}.${name}: ${DEAD}, so its current is 0 at any drive. A contact that conducts holds its species (the kit's ohmic()); a gate is a plate (capacitance: { C, zeroCharge }, or phi: { type: 'pinned', zeroCharge })`);
      if (k === 'I' && v === 0 && (name === lone || dead.includes(name))) continue; // (0 is what it passes)
      need(name !== lone || (k === 'V' && v === 0), `${verb}: ${k}.${name}: ${LONE}`);
      if (isWave(v)) {
        need(waves && k !== 'R', `${verb}: ${k}.${name}: a waveform is a control of advance() (${verb} holds a number)`);
        checkWave(v, `${verb}: ${k}.${name}`);
        list.push({ k, name, w: v });
      } else need(typeof v === 'number' && Number.isFinite(v) && (k !== 'R' || v >= 0), `${verb}: ${k}.${name} must be ${k === 'R' ? 'a series resistance ≥ 0 (Ω·m²; 0 is a held voltage)' : 'a finite number'}${waves ? ' or a waveform (the kit\'s pulse, triangle, …)' : ''}, got ${JSON.stringify(v)}`);
      (ctl[k] ??= {})[name] = v;
    }
  }
  for (const name of terminals) need(!(ctl.V?.[name] !== undefined && ctl.I?.[name] !== undefined), `${verb}: terminal ${name} is named in V and in I: a terminal holds one drive (a voltage, a current, or a voltage behind R)`);
  return { ctl, waves: list };
}

// advance's until → the conditions as advance.js takes them, [{ of: 'V' | 'current', terminal (its index), level,
// when: 'reaches' | 'below' | 'above' }]. held(name): 'V' or 'I' where the call holds that drive at a number
const UNTIL = 'until is { V: { terminal: volts } } or { current: { terminal: A/m² } }: a terminal\'s reading and the level to stop at, e.g. until: { V: { right: 3 } }, or { below: 3 } or { above: 3 } in the number\'s place, met at once where it is already past';
function untilOf(until, terminals, held, dead) {
  need(isObj(until), `advance: ${UNTIL}${typeof until === 'function' ? ' (data, not a function: it goes to a Worker)' : ''}`);
  const out = [];
  for (const [of, part] of Object.entries(until)) {
    need(of !== 'I', "advance: until.I: I is what a call holds; the current a run is to stop at is until: { current: { … } }, as r.terminals reads it");
    need(of === 'V' || of === 'current', `advance: until.${of}: ${UNTIL}`);
    need(isObj(part) && Object.keys(part).length > 0, `advance: until.${of} is { terminal: level } by name, e.g. until: { ${of}: { right: ${of === 'V' ? 3 : 0.1} } }`);
    for (const [name, level] of Object.entries(part)) {
      const path = `advance: until.${of}.${name}`, terminal = terminals.indexOf(name), keys = isObj(level) ? Object.keys(level) : [];
      need(terminal >= 0, `${path}: no terminal ${JSON.stringify(name)} (this device has ${terminals.join(', ')})`);
      need(typeof level === 'number' || (keys.length === 1 && (keys[0] === 'below' || keys[0] === 'above')), `${path} is a level (${of === 'V' ? 'V' : 'A/m², into the device'}), or one of { below: level } and { above: level }, got ${JSON.stringify(level) ?? String(level)}`);
      const value = isObj(level) ? level[keys[0]] : level;
      need(typeof value === 'number' && Number.isFinite(value), `${path}${keys[0] ? `.${keys[0]}` : ''} must be a finite number, got ${JSON.stringify(value) ?? String(value)}`);
      need(held(name) !== (of === 'V' ? 'V' : 'I'), `${path}: this call holds ${name}'s ${of === 'V' ? 'voltage' : 'current'} at one value, so it never gets anywhere: stop at its ${of === 'V' ? 'current, until: { current: … }' : 'voltage, until: { V: … }'}`);
      need(of === 'V' || !dead.includes(name), `${path}: ${DEAD}, so its current is 0 throughout`);
      out.push({ of, terminal, level: value, when: keys[0] ?? 'reaches' });
    }
  }
  need(out.length > 0, `advance: ${UNTIL}`);
  return out;
}

// --- results
const results = new WeakSet();
const isResult = (r) => results.has(r);
export { isResult as isResultValue };
// Every result carries BRAND as a non-enumerable key, which a spread or a clone drops; Symbol.for
// makes it one symbol in every copy of driftlet a page loads (a bundle beside /src/, two bundles, two
// versions). So a result with BRAND that isn't one of this copy's was made by another copy, which
// keeps its own results: refused as that, naming the fix, not as a copy the user made.
const BRAND = Symbol.for('driftlet.result');
const brand = (r) => Object.defineProperty(r, BRAND, { value: true });
/** @param {any} r */
export const fromAnotherCopy = (r) => r !== null && typeof r === 'object' && Object.hasOwn(r, BRAND) && !results.has(r);
/** @param {string} fn @param {any} r */
export const anotherCopy = (fn, r) => `${fn}: this ${r.kind} result comes from another copy of driftlet loaded beside this one (a bundle beside /src/, two bundles, or two versions), which keeps its own results: load every entry (driftlet, driftlet/kit, driftlet/plot, driftlet/worker) from one place, all from …/src/ or all from …/dist/`;
// Each result's device, its compiled model and the call that made it ({ verb, from: the state it started from
// or null, controls: the call's V, I, R and light }), for the kit's check(r), which solves that device again (the
// result knows its device). Internal: not exported from index.js.
const owners = new WeakMap();
// What an advance's state says of the waveforms its call drove (state.waves, plain data, so a clone, a Worker and a carry
// keep it; left out where there is nothing to say):
//   on     those that go on past where it stopped, [{ k, name, to }] (to null: it repeats), for advance.waveform-dropped: the
//          next call naming none of their terminals holds each at its value there, so a frame loop written "continue with
//          advance({ from: r, to, budgetMs })" would freeze a triangle sweep, silent
//   ended  those that jump as they end, just there, [{ k, name, value }]: the state is of the jump's left side, and the jump is
//          the next call's, whether or not it names them (lastOf, below): a pulse of light to to doesn't leave the lamp on
//   said   the past waveforms said along the chain, advance.past-waveform: once a chain
//          (each as a digest of it, a string: a page's wave may be a table of thousands)
const digest = (text) => { let a = 2166136261, b = 5381; for (let k = 0; k < text.length; k++) { a = Math.imul(a ^ text.charCodeAt(k), 16777619); b = Math.imul(b, 33) + text.charCodeAt(k) | 0; } return `${(a >>> 0).toString(36)}${(b >>> 0).toString(36)}`; };
const namedIn = (ctl, k, name) => (k === 'light' ? ['light'] : k === 'V' ? ['V', 'I'] : ['V', 'I', 'R']).some((kind) => ctl[kind]?.[name] !== undefined);
// a call's controls, with the last values of the waveforms that ended in a jump where its state stands
function lastOf(from, ctl) {
  for (const { k, name, value } of from?.waves?.ended ?? []) if (!namedIn(ctl, k, name)) (ctl[k] ??= {})[name] = value;
  // (an R alone, on a terminal at a voltage or behind another R, is a new load on the same source, as live()'s set has it. Left to carry.js's
  // switch, which keeps the device as it is, the source would move to V + I·R: 630 V for a diode at 0.65 V given 1 mΩ·m²)
  for (const name of Object.keys(ctl.R ?? {})) if (from?.controls?.V?.[name] !== undefined && ctl.V?.[name] === undefined && ctl.I?.[name] === undefined) (ctl.V ??= {})[name] = from.controls.V[name];
  return ctl;
}
// Whether a call from this state leaves every drive and light as the state has it.
function unmoved(from, ctl) {
  return ['V', 'I', 'R', 'light'].every((k) => Object.entries(ctl[k] ?? {}).every(([name, v]) => v === (from.controls?.[k]?.[name] ?? (k === 'light' ? 1 : k === 'R' ? 0 : undefined))));
}
// Whether a steady state's concentrations are somewhere else than the c0 a definition writes: off by a tenth of the larger, over a
// tenth of a region. (A page that writes "clean water" and starts its run from solve() starts where the salt has long spread through.)
// Where it is furthest off, { region, species, concentration, start } (mol/m³), or null.
function leftStart(def, { x, region, c }) {
  let worst = null;
  def.regions.forEach((reg, r) => {
    const nodes = Array.from(region.keys()).filter((g) => region[g] === r);
    for (const [species, v] of Object.entries(isObj(reg.c0) ? reg.c0 : {})) {
      const was = nodes.map((g) => valueAt(v, x[g])), is = nodes.map((g) => c[species]?.[g]), size = [...was, ...is].reduce((m, y) => (y > m ? y : m), 0), off = is.map((y, k) => Math.abs(y - was[k]));
      let width = 0, at = 0;
      for (let k = 1; k < nodes.length; k++) { if (off[k] > off[at]) at = k; if (off[k] > 0.1 * size && off[k - 1] > 0.1 * size) width += x[nodes[k]] - x[nodes[k - 1]]; }
      if (width > 0.1 * reg.length && !(off[at] <= worst?.off)) worst = { off: off[at], region: reg.name, species, concentration: is[at], start: was[at] };
    }
  });
  return worst && { region: worst.region, species: worst.species, concentration: worst.concentration, start: worst.start };
}
/** (internal, for live()) the controls a state's next call starts from, by number: { V, I, R, light } @param {any} state */
export function controlsAfter(state) {
  const { V, I, R, light } = state.controls, out = { V: { ...V }, I: { ...I }, R: { ...R }, light: { ...light } };
  for (const { k, name, value } of state.waves?.ended ?? []) out[k][name] = value;
  return out;
}
export const ownerOf = (r) => owners.get(r) ?? null;
// A state saved before light was a control has no multiples in its drive samples: its light is the definition's.
function litState(model, state) {
  const n = model.layout.drives, old = (V) => V instanceof Float64Array && V.length === model.terminals.length && V.length < n;
  const lit = (V) => (old(V) ? Float64Array.from({ length: n }, (_, k) => V[k] ?? 1) : V), h = state.history;
  if (!old(state.driveSample) && !old(h?.previous?.V)) return state;
  const at = (x) => (old(x?.V) ? { ...x, V: lit(x.V) } : x);
  return { ...state, driveSample: lit(state.driveSample), ...(h?.previous && { history: { ...h, previous: at(h.previous), ...(h.milne?.oldest && { milne: { ...h.milne, oldest: at(h.milne.oldest) } }) } }) };
}
// each device's compiled model and translation, for the kit's describe(def) (internal, as ownerOf)
const internals = new WeakMap();
export const internalsOf = (dev) => internals.get(dev) ?? null;
// (device → state → its carry for a solve alone, carry.js start: live()'s, on this thread or a Worker's device's)
export const starts = new WeakMap();
// Each state a device returned → that device's compiled model, for carry: a state keeps its own model alive
// and no other (a WeakMap's value lives as long as its key). And each model → its lineage, a token shared by
// a compile() and every device its regrids and edits made, at any depth, in any direction. Nothing holds a
// list of a lineage's models: were every device to hold those it came from, a chain dev = dev.edit(…) (a
// slider's every tick) would keep each model it ever compiled, megabytes apiece. (Not WeakRefs to the models:
// a WeakRef holds its target until the job that made or read it ends, so a synchronous sweep of edits would
// hold every model until it returned.)
const stateOwners = new WeakMap();
const lineages = new WeakMap();
// (and its definition as merged: a region's c0 as the page wrote it, api-definition.js restarted)
const written = new WeakMap();
// (its arrays too: a copy made by spreading it, { ...r.state, uLo }, shares its u or its uLo, so it
// is the state still held, as advance-gauss-floor's twins are; a structured clone shares neither)
const own = (state, model) => {
  if (!state || typeof state !== 'object') return;
  for (const x of [state, state.u, state.uLo]) if (x && typeof x === 'object' && !stateOwners.has(x)) stateOwners.set(x, model);
};
// the model of the device that returned the state, or a state sharing its arrays, of its key
const ownerOfState = (s) => {
  for (const x of [s, s.u, s.uLo]) {
    const m = x && typeof x === 'object' ? stateOwners.get(x) : undefined;
    if (m && familyHas(m, s.modelKey)) return m;
  }
  return undefined;
};
/**
 * (internal, for worker-thread.js: a state posted to a Worker is a copy, which no device returned) The
 * state is taken as returned by the first of candidates (devices) in dev's lineage whose model, or a
 * drive variant of it compiled already, has the state's key: so dev.carry takes it while that device
 * is held. compiling: a candidate's variants for the state's own drive are compiled to look (a device
 * compiled again has none yet).
 * @param {CompiledDevice} dev @param {any} state @param {Iterable<CompiledDevice>} candidates @param {boolean} [compiling]
 */
export function claimState(dev, state, candidates, compiling = false) {
  const mine = lineages.get(internalsOf(dev)?.model);
  if (!isObj(state) || state.modelKey === undefined || stateOwners.has(state) || !mine) return;
  for (const c of candidates) {
    const m = internalsOf(c)?.model;
    if (m && lineages.get(m) === mine && (familyHas(m, state.modelKey) || (compiling && stateModel(m, state)))) return void stateOwners.set(state, m);
  }
}
/**
 * (internal, for worker-thread.js) A device of dev's lineage compiled again from its definition: one the
 * page released, whose state it now carries.
 * @param {CompiledDevice} dev @param {Definition} def
 */
export const kinOf = (dev, def) => new CompiledDevice(def, lineages.get(internalsOf(dev).model));
const RETIRED_READS = {
  current: "r.current (1.x: the right contact's current toward +x) became r.terminals.right.current, into the device: its negative",
  terminalVoltage: 'r.terminalVoltage became r.terminals.right.V − r.terminals.left.V',
  converged: 'r.converged became r.ok (and r.reason when it is false)',
  contacts: 'contacts became terminals, into the device: r.terminals.left and r.terminals.right (at the right contact the sign flips from 1.x\'s toward +x)',
  solution: 'solution() is the result itself in 2.0 (r.phi, r.terminals)',
  // (1.x's solution fields 2.0 has under another name or not at all: each throws its form rather than read
  // undefined, silently, docs/migration.md's readouts table. D is a feature still to come (2.x): a readout
  // that lands replaces its getter here, which is configurable for that)
  steady: "r.steady became r.state.status === 'steady' in 2.0 (r.kind names the verb that made the result)",
  iterations: 'r.iterations became r.diagnostics.iterations in 2.0',
  steps: "r.steps became r.diagnostics in 2.0 (advance's accepted and rejected steps: r.diagnostics.accepted, .rejected)",
  rejected: 'r.rejected became r.diagnostics.rejected in 2.0',
  substeps: "step() became advance({ from, by: dt, step: dt, method: 'be' }) in 2.0; its pieces are r.diagnostics.accepted",
  history: "r.history (the solver's bookkeeping) became r.diagnostics.history in 2.0; a transient's own history travels in r.state",
  T: "r.T became dev.definition.T in 2.0 (the device's temperature, which the definition must give)",
  geometry: 'r.geometry became dev.definition.geometry in 2.0 (planar where it is left out)',
  regions: "r.regions became dev.definition.regions in 2.0 (each by name; r.region is each node's region index, as in 1.x)",
  plates: "r.plates became r.terminals[name].charge in 2.0 (the charge a terminal's plate stores, C/m²)",
  charge: "r.charge (1.x: the device's net charge) became r.amounts in 2.0 (what the device conserves, each { label, amount, closed }), the device being neutral as a whole with its plates' charge in r.terminals[name].charge",
  conservation: "r.conservation became r.amounts in 2.0 (what the device conserves, each { label, amount, closed }; 1.x's drift ledger is not kept: compare r.amounts between two results, or check(r)'s conservation)",
  D: "r.D[name] (1.x: each node's diffusivity) is not in 2.0.0 (2.x); the definition's is dev.definition.materials[material].species[name].D",
};
const READOUTS = ['x', 'phi', 'mu', 'c', 'V', 'Vstd', 'muStd', 'flux', 'region', 'terminals', 'interfaces', 'ports', 'bulkReactions', 'light', 'amounts', 'electrodes', 'resolution', 'layers', 'neutralBulk', 'gridLayers', 'electrolytes', 'mixtures'];
function failedRead(r, what) { throw new ResultError(`${r.kind} failed, so it has no ${what}: ${r.reason}`); }
// impedance's transadmittance by terminal: each terminal's current (into the device) per volt of the
// excited one's δV, over the frequencies (src/impedance.js's currents, (q·nt + a)·k + b, one driven: k = 1)
function currentsOf(raw, model) {
  const nt = model.terminals.length, m = raw.omega.length;
  return Object.fromEntries(model.terminals.map((t, a) => {
    const re = new Float64Array(m), im = new Float64Array(m);
    for (let q = 0; q < m; q++) { re[q] = raw.currents.re[q * nt + a]; im[q] = raw.currents.im[q * nt + a]; }
    return [t.name, { re, im }];
  }));
}
function retiredReads(r) {
  for (const [k, msg] of Object.entries(RETIRED_READS)) if (!(k in r)) Object.defineProperty(r, k, { get() { throw new ResultError(msg); }, enumerable: false, configurable: true });
}
const respelled = (w, meta) => ({ ...w, message: respell(w.message, meta), ...(w.fix !== undefined && { fix: respell(w.fix, meta) }), ...(w.detail !== undefined && { detail: respell(w.detail, meta) }) });
// (as a page gets it: its code after its message)
const shown = (w) => ({ ...w, message: coded(w.message, w.code) });
// why a call has no answer (or a stability() no verdict): reason for the page, code its kind, fix for its author, detail the
// solver's own words whole (refusals.js)
function because(kind, raw, meta, model) {
  const { code, reason, fix } = plainly(kind, raw, model, meta?.merged);
  const r = { reason: coded(respell(reason, meta), code), code, fix: respell(fix, meta), detail: respell(raw.reason, meta) };
  observed({ kind: 'page', code, text: r.reason, fix: r.fix, detail: r.detail });
  return r;
}
// A trace that stands for none (definition.trace, api-definition.js) is said aloud where a result reads it. By a voltage: where a terminal's V
// isn't given and its electrode rests (|affinity| < 1) with a half of its couple still at the trace's level (beside a double layer or a film,
// not its concentration), or on the one ion its contact passes, held at equilibrium, or a membrane on an ion it passes by permeability. At a V that's given, by a source behind an R that drops under
// RT/F too, the electrode makes what's missing, a GHK flux from a trace is nothing, and so is the trace. By a rate: where a contact's bath
// feeds it to a reaction in the solution, past a hundredth of what the reaction's others carry there, or could (OH⁻ written 0 beside acid is
// far more than water's equilibrium leaves), unless they are all traces too; or where a c0 seals it in, and it's past a hundredth both of what
// there is of it now and of another its reaction holds, now and at the start (an enzyme's complex, in salt, may be more than its enzyme).
const TRACE_SHARE = 0.01;
function readBy(model, state, traces) {
  const own = stateModel(model, state) ?? model, { spec, layout: L } = own, { species, grid } = spec, { c, mu, terminals } = solutionParts2(own, state), acc = new Float64Array(2);
  const at = Object.values(terminals), Vhat = state.driveSample ?? own.driveSample(state.controls ?? {}), fed = (name) => at.some((t) => name in t.supply), apart = at.some((t) => Math.abs(t.V - at[0].V) > 1e-6);
  const free = (name) => { const k = own.terminals.findIndex((t) => t.name === name); return L.terminalSlot[k] >= 0 && !(own.terminals[k].drive === 'R' && Math.abs(terminals[name].V / own.VT - Vhat[k]) < 1); }, rests = (ch) => Math.abs(affine(ch.inputs[ch.affinity.input], state.u, state.uLo, Vhat, acc)) < 1;
  const takes = (ch) => ch.ends.map((e) => levelAt(L, e.row)).filter((p) => p && p.species < species.length).map(({ node, species: i }) => ({ node, i, name: species[i].name }));
  const reads = (ch) => { const m = ch.off ? null : /^(?:p?bv\d+@(?:\d+$|(.*):\d+$)|link@)/.exec(ch.id); return m && (m[1] !== undefined ? free(m[1]) : free('left') || free('right')); };
  const held = (side) => { const only = species.map(({ z, name }, i) => ({ z, i, name, node: side === 'left' ? 0 : grid.nNodes - 1 })).filter(({ z, i }) => z && spec.contacts[side].links[i].type !== 'blocked'); return only.length === 1 && spec.contacts[side].links[only[0].i].type === 'equilibrium' && free(side) ? only : []; };
  const halves = apart ? [...L.channels.filter((ch) => reads(ch) && rests(ch)).flatMap(takes), ...held('left'), ...held('right')] : [], within = L.channels.filter((ch) => !ch.off && /^rx\d+@/.test(ch.id)).map(takes);
  return ({ where, species: names, concentration: t }) => {
    const level = ({ node, name }) => c[name].some((v, g) => v > t / 2 && v < 2 * t && Math.abs(mu[name][g] - mu[name][node]) < 0.7 * own.RT);
    if (halves.some((h) => names.includes(h.name) && (where.includes('.bath.') || !fed(h.name)) && level(h))) return true;
    const sealed = spec.regions[/^regions\[(\d+)\]\.c0/.exec(where)?.[1]], little = ({ node, name }) => !fed(name) && c[name][node] < t / TRACE_SHARE;
    if (sealed) return within.some((all) => all.some((a) => spec.regions[grid.nodeRegion[a.node]] === sealed && names.includes(a.name) && little(a) && all.some((o) => !traces(where).includes(o.name) && sealed.c0[o.i] < t / TRACE_SHARE && little(o))));
    const side = /^contacts\.(left|right)\.bath/.exec(where)?.[1];
    if (!side) return false;
    const end = side === 'left' ? 0 : grid.nNodes - 1, region = spec.regions[grid.nodeRegion[end]], { D } = spec.materials[region.material];
    const flow = (name) => (terminals[side].supply[name] ?? 0) / grid.area[end], most = (others) => others.reduce((m, { i, name }) => Math.max(m, Math.abs(flow(name)), (D[i] * c[name][end]) / region.length), 0);
    return within.some((all) => all.some(({ node, name }) => node === end && names.includes(name) && all.some((o) => !traces(where).includes(o.name)) && flow(name) > TRACE_SHARE * most(all.filter((o) => o.name !== name))));
  };
}
function heard(warnings, model, state) {
  const quiet = (w) => w.code === 'definition.trace' && w.note;
  if (!state || !warnings.some(quiet)) return warnings;
  const read = readBy(model, state, (where) => warnings.filter((w) => w.code === 'definition.trace' && w.where === where).flatMap((w) => w.species));
  return warnings.map((w) => { if (!quiet(w) || !read(w)) return w; const { note, ...aloud } = w; return aloud; });
}
function warningsOf(raw, meta, model) {
  const warnings = [...heard(meta?.warnings ?? [], model, raw.state ?? raw.about), ...(raw.warnings ?? []).map((w) => respelled(w, meta))].map(shown);
  for (const { code, message, fix, note, detail } of warnings) observed({ kind: 'page', code, text: message, fix, note, detail });
  return warnings;
}
// r.warnings made when first read, and kept: a list like any other from then on
function warnedLater(r, make) {
  let list = null;
  Object.defineProperty(r, 'warnings', { get: () => (list ??= make()), set(v) { list = v; }, enumerable: true, configurable: true });
}
function envelope(kind, raw, meta, model, extra = {}) {
  const r = { kind, ok: !!raw.ok };
  if (!raw.ok || raw.reason) Object.assign(r, because(kind, { ...raw, reason: raw.reason ?? `${kind}: refused` }, meta, model));
  // The definition's own cautions go on every result.
  r.warnings = warningsOf(raw, meta, model);
  r.diagnostics = raw.diagnostics ?? {};
  Object.assign(r, extra);
  if (!raw.ok) Object.defineProperty(r, 'state', { get() { return failedRead(r, 'state'); }, enumerable: false });
  retiredReads(r);
  results.add(brand(r));
  return r;
}

// a state's readouts, grouped by name (faces by 'A|B', ports by name). A face's V and dipole, where it
// has none (null in solution().faceReadouts), throw why on read rather than read null
const NO_V = (name) => `interfaces['${name}'].V: between two materials, with no gates, the φ step across a face is a Galvani difference (bookkeeping, set by how each material's μ° is anchored), so 2.0 reads no V there; a membrane's (gates, or one material on both sides) is its V. The levels across it are r.mu (or r.V) at its two edge nodes`;
const NO_DIPOLE = (name) => `interfaces['${name}'].dipole: a metal's face has no dipole: a double layer is aligned by its capacitance's zeroCharge (dev.definition.interfaces['${name}'].capacitance.zeroCharge), and an uncharged face (phi: 'uncharged') by its reactions alone`;
// 1.x's port readouts 2.0 reads elsewhere (each would read undefined, silently): a port is a terminal, its V,
// current (1.x's total) and stored charge there, and what it supplies; σ, the plate's charge per area at each
// node, and each reaction's rate per node are not read out. 1.x's current was the total: 2.0's per node is
// nodeCurrent, so .current throws rather than read an array.
const member = (name) => (/^[A-Za-z_$][\w$]*$/.test(name) ? `.${name}` : `[${JSON.stringify(name)}]`);
const PORT_READS = {
  current: (n) => `r.ports${member(n)}.current (1.x: the total it brings into the device, A/m²) became r.terminals${member(n)}.current in 2.0 (a port is a terminal); per node of r.ports${member(n)}.x it is r.ports${member(n)}.nodeCurrent (A/m², a plate's charging not included)`,
  flux: (n) => `r.ports${member(n)}.flux (1.x: each species it brings into the device, mol/(m²·s)) is not read out in 2.0: r.terminals${member(n)}.supply is what it supplies of each species through its outside phase (an electrode's carrier's, mol/(m²·s)), and r.terminals${member(n)}.current its current`,
  area: (n) => `r.ports${member(n)}.area (1.x: the electrode's area per volume at each node, m²/m³) became dev.definition.ports${member(n)}.area in 2.0 (one number over its window)`,
  rates: (n) => `r.ports${member(n)}.rates (1.x: each reaction's net rate per node, mol/(m²·s) of electrode) is not read out in 2.0: r.ports${member(n)}.nodeCurrent is what its reactions (and links) pass into the device at each node of r.ports${member(n)}.x (A/m²), and kit polarization(r, { port: '${n}', x }, V) gives each reaction's rate at a spot of it`,
  coverage: (n) => `r.ports${member(n)}.coverage became r.ports${member(n)}.theta in 2.0 (with a surface: each species' coverage per node by its name, and bare, θ₀)`,
  V: (n) => `r.ports${member(n)}.V became r.terminals${member(n)}.V in 2.0 (a port is a terminal: its voltage, current and stored charge are there)`,
  charge: (n) => `r.ports${member(n)}.charge became r.terminals${member(n)}.charge in 2.0 (the charge its plate stores, C/m² of the device's cross-section)`,
  sigma: (n) => `r.ports${member(n)}.sigma (1.x: its plate's charge per area of electrode at each node, C/m²) is not read out in 2.0: σ = C·(V − zeroCharge − φ) at each node of r.ports${member(n)}.x, from r.terminals${member(n)}.V, r.phi and dev.definition.ports${member(n)}.capacitance (and ∫aσ dx is r.terminals${member(n)}.charge)`,
};
function retiredPort(p) {
  for (const [k, msg] of Object.entries(PORT_READS)) if (!(k in p)) Object.defineProperty(p, k, { get() { throw new ResultError(msg(p.name)); }, enumerable: false });
  return p;
}
// A face rate entry was a scalar in 1.x. Its data is plain; only coercion needs a migration error.
function armFaceRate(entry, face, index) {
  Object.defineProperty(entry, Symbol.toPrimitive, {
    value() {
      const path = `r.interfaces${member(face)}.rates[${index}]`;
      throw new ResultError(`${path} was a number in 1.x. In 2.0 read ${path}.rate for its net rate`);
    },
  });
  return entry;
}
// one readout of a state's solution parts (readout.js solutionParts: each part made when first read)
function readoutOf(s, k, portNames = []) {
  if (k === 'interfaces') {
    const interfaces = {};
    for (const fr of s.faceReadouts ?? []) {
      const g = interfaces[fr.name] = { flux: fr.flux, displacement: fr.displacement, gates: {}, planes: {}, adsorbates: {}, rates: [], made: fr.made, oneWay: fr.oneWay, diffuse: fr.diffuse, links: fr.links, ...(fr.sheetCharge !== null && fr.sheetCharge !== undefined && { sheetCharge: fr.sheetCharge }), ...(fr.theta && { theta: fr.theta, bare: fr.bare }) };
      for (const [key, v, why] of [['V', fr.V, NO_V], ['dipole', fr.dipole, NO_DIPOLE]]) {
        if (v !== null) g[key] = v;
        else Object.defineProperty(g, key, { get() { throw new ResultError(why(fr.name)); }, enumerable: false });
      }
    }
    for (const f of s.faces ?? []) {
      const g = interfaces[f.name];
      if (f.kind === 'gate') g.gates[f.gate] = f.value;
      else if (f.kind === 'plane') g.planes[f.plane] = f.value;
      else if (f.kind === 'adsorbate') (g.adsorbates[f.plane] ??= {})[f.species] = { theta: f.theta, mu: f.mu };
    }
    for (const fr of s.faceReactions ?? []) {
      const rates = interfaces[fr.name].rates;
      rates.push(armFaceRate({ ...fr }, fr.name, rates.length));
    }
    return interfaces;
  }
  // (what the device conserves, labelled: readout.js conservedAmounts; the stretches' own totals stay
  // solution()'s)
  if (k === 'amounts') return s.conserved;
  if (k === 'electrodes') {
    // (keyed by face name, 'A|B', as interfaces, ports and terminals are, and a mode's electrodes; the
    // array's index reads throw the name, as ports' do)
    const electrodes = Object.fromEntries((s.electrodes ?? []).map((e) => [e.name, e]));
    (s.electrodes ?? []).forEach((e, j) => {
      if (!(String(j) in electrodes)) Object.defineProperty(electrodes, j, { get() { throw new ResultError(`r.electrodes[${j}] became r.electrodes[name] in 2.0, by the face's name 'A|B' (here r.electrodes[${JSON.stringify(e.name)}])`); }, enumerable: false });
    });
    return electrodes;
  }
  if (k === 'ports') {
    const ports = Object.fromEntries((s.ports ?? []).map((p) => [p.name, retiredPort(p)]));
    // (1.x's ports were an array in the definition's order: r.ports[k] throws its name rather than read
    // undefined)
    portNames.forEach((name, j) => {
      if (!(String(j) in ports)) Object.defineProperty(ports, j, { get() { throw new ResultError(`r.ports[${j}] became r.ports[name] in 2.0, by the port's name (here r.ports${member(name)})`); }, enumerable: false });
    });
    return ports;
  }
  return s[k];
}
// every readout of a whole solution at once (test/api-linear-readouts differences readouts along a mode)
export const readoutsOf = (s, portNames = []) => Object.fromEntries(READOUTS.map((k) => [k, readoutOf(s, k, portNames)]));
// each readout made when first read, from the state's solution parts, made when first needed: a page
// reading φ, V and c makes no flux profiles, face readouts, electrolyte transport or cautions
function attachReadouts(r, model, state) {
  let parts = null;
  const portNames = (model.spec.ports ?? []).map((p) => p.name), made = new Map();
  const get = (k) => {
    if (!made.has(k)) made.set(k, readoutOf((parts ??= solutionParts2(model, state)), k, portNames));
    return made.get(k);
  };
  for (const k of READOUTS) {
    Object.defineProperty(r, k, r.ok && state ? { get() { return get(k); }, enumerable: true, configurable: true } : { get() { return failedRead(r, k); }, enumerable: false });
  }
  Object.defineProperty(r, 'time', r.ok && state ? { value: state.time ?? 0, enumerable: true } : { get() { return failedRead(r, 'time'); }, enumerable: false });
  return r;
}

// A failed result given as from: what it lacks, and where a branch's traced points are
export function failedFrom(verb, f) {
  return new ResultError(`${verb}: from is a failed ${f.kind}, which has no state: ${f.reason}${f.kind === 'branch' && f.points?.length ? ` (the ${f.points.length} points it traced before it stopped are steady states: from: r.points.at(-1).state)` : ''}`);
}

// --- a state's clock
/**
 * The same state on a clock that reads t now: every time the state carries moves by t − its time,
 * together, so the next advance continues it as it would have on the old clock. Its BDF2 history keeps
 * its steps exactly (each earlier sample's time is re-formed from t and them), and what its step control
 * keeps of the past (an oscillation's turns, a passage through zero) and its impulses move with it.
 * Only timestamps move: its carried error and excursions (the promise's accounting) are kept, the same
 * object, and the state given is not changed. The next calls are on the new clock: to, a waveform's
 * t (its knots, the breakpoints), record times; by, a duration, is the same on either. What the state
 * doesn't hold is the caller's to shift by the same amount: a waveform's knots (the kit's
 * shift(wave, t − r.time)), record times, and a trace already returned. Late on a clock its
 * resolution distorts a short duration (advance refuses a by rounded past 0.1%); a long run with fast
 * pulses late in it moves its state near zero for them.
 * @overload
 * @param {From} from a state (r.state) or a result with one
 * @param {number} t the time its clock reads now (s)
 * @returns {State}
 */
/** @param {any} from @param {any} t */
export function retime(from, t) {
  need(arguments.length === 2, 'retime takes a state and a time: retime(r.state, t) (or a result r), the same state on a clock that reads t now');
  let s = from;
  if (isResult(from)) {
    if (!from.ok) throw new ResultError(`retime: the result is a failed ${from.kind}, which has no state: ${from.reason}`);
    s = from.state;
  }
  need(isObj(s) && s.u instanceof Float64Array && s.modelKey !== undefined, `retime: give a state (r.state) or a result (r), got ${from === null || typeof from !== 'object' ? from : 'an object with no state'}`);
  need(typeof t === 'number' && Number.isFinite(t), `retime: t is the time the clock reads now (s), a finite number, got ${t}`);
  const was = s.time ?? 0, d = t - was, by = (x) => (x === -Infinity ? x : x + d);
  const out = { ...s, time: t };
  const h = s.history;
  if (h && isObj(h)) {
    const history = { ...h };
    if (isObj(h.previous) && Number.isFinite(h.step) && h.step > 0) {
      // (each earlier sample's time from t and the steps, not shifted: the step is what BDF2 reads, and the
      // next call checks the two agree; under the clock's resolution at t, the times are equal and the steps tell them apart)
      const previous = t - h.step;
      history.previous = { ...h.previous, time: previous };
      const m = h.milne;
      if (isObj(m) && isObj(m.oldest) && Number.isFinite(m.oldest.time)) {
        const oldest = Number.isFinite(m.step) && m.step > 0 ? previous - m.step : Math.min(by(m.oldest.time), previous);
        history.milne = { ...m, oldest: { ...m.oldest, time: oldest } };
      }
    }
    // (its step control's memory: an oscillation's half-period turns, the last sign flip, a passage's window)
    if (isObj(h.wobble) && Array.isArray(h.wobble.turns)) {
      history.wobble = { ...h.wobble, turns: h.wobble.turns.map((x) => Math.min(by(x), t)), flip: Math.min(by(h.wobble.flip), t) };
      // (and the rest check it carries: where it was made, and its unstable verdict's)
      const c = h.wobble.checked;
      if (isObj(c) && Number.isFinite(c.at)) history.wobble.checked = { ...c, at: Math.min(by(c.at), t), ...(isObj(c.warning) && { warning: { ...c.warning, at: Math.min(by(c.warning.at), t) } }) };
    }
    if (isObj(h.passage) && Array.isArray(h.passage.until)) history.passage = { ...h.passage, until: h.passage.until.map(by) };
    out.history = history;
  }
  // (a state between two of its clock's ticks stays what it was past the one it reads: a waveform moved by t − r.time meets it where it was)
  const own = ownClock(s, was, was);
  if (own) out.clock = { reads: t, origin: t, since: own.since - (was - own.origin) };
  if (s.waves?.on) out.waves = { ...s.waves, on: s.waves.on.map((w) => ({ ...w, to: w.to === null ? null : by(w.to) })) };
  if (s.stepRetry?.open) out.stepRetry = { ...s.stepRetry, open: { ...s.stepRetry.open, from: t } };
  if (Number.isFinite(s.behind?.to)) out.behind = { ...s.behind, to: by(s.behind.to) };
  if (Number.isFinite(s.energy?.from)) out.energy = { ...s.energy, from: by(s.energy.from) };
  if (Array.isArray(s.impulses)) out.impulses = s.impulses.map((p) => ({ ...p, time: p.time === was ? t : by(p.time) }));
  // (the same state on another clock: its device's, for carry)
  const owner = ownerOfState(s);
  if (owner) stateOwners.set(out, owner);
  return out;
}

// --- results across a Worker (src/worker.js, worker-thread.js). A result posted from a Worker is a
// structured clone: its readouts (enumerable getters) arrive as their values, and every non-enumerable
// getter (a failed result's readouts and state, 1.x's renames, a face's V where it has none, an
// advance's trace where it recorded nothing) is dropped. armorOf lists those, each with the error it
// throws, by path; adoptResult arms them again on the copy and makes it a result of the device that
// made it (owner, as ownerOf reads it), so from: r, check(r), traces(r) and every helper take it.
// The face rate entries' coercion guard is also dropped, and rebuilt from their readout paths.
const ERRORS = { CallError, ResultError, DefinitionError };
const isPlainObj = (v) => v !== null && typeof v === 'object' && !Array.isArray(v) && !ArrayBuffer.isView(v) && Object.getPrototypeOf(v) === Object.prototype;
export function armorOf(r) {
  const out = [];
  const walk = (o, path, depth) => {
    for (const key of Object.getOwnPropertyNames(o)) {
      const d = Object.getOwnPropertyDescriptor(o, key);
      if (d.enumerable) {
        if (depth < 4 && isPlainObj(d.get ? o[key] : d.value)) walk(o[key], [...path, key], depth + 1);
      } else if (d.get) {
        try { d.get.call(o); } catch (error) { out.push({ path, key, name: error?.name ?? 'Error', message: error?.message ?? String(error) }); }
      }
    }
  };
  walk(r, [], 0);
  return out;
}
export function adoptResult(copy, armor, owner) {
  for (const { path, key, name, message } of armor) {
    const at = path.reduce((o, k) => o?.[k], copy);
    if (at === null || typeof at !== 'object' || Object.hasOwn(at, key)) continue;
    const E = ERRORS[name];
    Object.defineProperty(at, key, { get() { if (E) throw new E(message); const e = new Error(message); e.name = name; throw e; }, enumerable: false, configurable: true });
  }
  if (copy.ok && copy.interfaces) {
    for (const [name, face] of Object.entries(copy.interfaces)) face.rates.forEach((entry, k) => armFaceRate(entry, name, k));
  }
  results.add(brand(copy));
  owners.set(copy, owner);
  return copy;
}

// --- the device
// One shared prototype catches writes of new fields on frozen devices. Each device remains an
// ordinary object, so its private fields and methods need no forwarding or rebinding.
export const devicePrototype = new Proxy(Object.freeze({}), {
  set(target, key, value, receiver) {
    if (receiver && devicePrototype.isPrototypeOf(receiver) && !Object.isExtensible(receiver)) {
      throw new TypeError(`Cannot add ${String(key)} to a compiled device: it is immutable. Keep state beside the device or in a Map keyed by it`);
    }
    return Reflect.set(target, key, value, receiver);
  },
});

// A solve's result with the grid's own estimate of its error (grid-error.js), warm or cold, since a slider can take a grid that was fine where
// the page opened past what it resolves: the warning grid.error, where a reading is off; and its word on grid.debye and grid.drift, rules of
// thumb about the same grid, which it overrules where it has judged what they doubt (gridVerdict) and the place they doubt is drawn thinner
// than a line. The estimate is an extra: where it can't be made, nothing changes. It is made when r.warnings is first read: it takes a good part
// of a warm solve's time, and a curve's hundred points are read for their currents. latest: the last state Newton accepted on a model, its factor
// held; for an earlier one Newton from the state makes it again.
const latest = new WeakMap();
const THUMB = (w) => !w.note && (w.code === 'grid.debye' || w.code === 'grid.drift');
function withGridError(raw, accepted, def, cold) {
  const told = raw.warnings ?? [], said = (code) => told.some((w) => w.code === code);
  // (the policy can return a state before the last one it accepted: the factor is another's)
  const { u } = raw.state, v = accepted.state.u;
  if (u.length !== v.length || !u.every((x, k) => Math.abs(x - v[k]) <= 1e-6)) return raw;
  let verdict = null;
  const held = latest.get(accepted.model);
  const judge = (a) => { verdict = gridVerdict(a.model, a.state, gridError({ ...a, ws: evaluateState(a.model, a.state.u, a.state.uLo, a.state.driveSample, workspace(a.model)) }, cold ? { cold } : {}), def); };
  try {
    let live = held?.state === accepted.state;
    // (or a pass that came after and was refused, a step, a spectrum, has taken the factor)
    if (live) try { held.op.diagnostics; } catch { live = false; }
    if (live) judge(held); else newton2(accepted.model, accepted.state, accepted.state.controls, { [ACCEPTED]: judge });
  } catch { return raw; }
  if (!verdict) return raw;
  const { spec } = accepted.model, { grid, regions } = spec, at = (w) => grid.nodeRegion[w.node], { flows, charges, reacting } = verdict;
  // (grid.debye, grid.drift and grid.depleted say themselves that a grid is too coarse, where the estimate, linear, can't say by how much)
  const warning = verdict.warning?.trust === 'none' && ['grid.debye', 'grid.drift', 'grid.depleted'].some(said) ? null : verdict.warning;
  // (what is drawn wrong, and over how much of its region: a layer's shape within its cell, a swept profile by the scheme's shift)
  const thin = (w) => (w.code === 'grid.drift' ? w.shift : w.cell / 2) <= VISIBLE * regions[at(w)].length;
  // (and a layer something reacts in has a peak there that the estimate, reading few cells, can miss whole)
  const still = (w) => w.code === 'grid.drift' || reacting(w.span) <= VISIBLE;
  const overruled = (w) => THUMB(w) && (warning || thin(w)) && (w.kind === 'plate' ? charges : flows) && (warning || still(w));
  // (a reading's error, sized, beside the layers that make it: a page needs one of the two, and the next solve judges the new grid)
  const sized = (w) => warning && (w.code === 'grid.debye' || w.code === 'grid.depleted') && !w.note && warning.trust !== 'none' && warning.regrid.regions[regions[at(w)].name];
  const beside = (w) => (sized(w) || (overruled(w) && warning) ? { ...w, note: true } : overruled(w) ? { ...w, note: true,
    message: `${w.code === 'grid.drift' ? `About ${fig(100 * w.error)}% of the ${w.species} in ${w.where} is drawn in the wrong place, by less than a line's width` : `The grid this was calculated on is coarse for ${spots(w.where)}, which is drawn thinner than a line`}. No current, voltage or reaction here is off by over ${100 * FLOW_ERROR}% for it${w.kind === 'plate' ? ", nor any terminal's charge" : ''}.`,
    detail: `${w.detail}. The grid's own estimate (check(r)'s gridErrors) puts every current, voltage and reaction${w.kind === 'plate' ? ", and every terminal's charge," : ''} within ${100 * FLOW_ERROR}% all the same. What a region or a metal's face stores, and the potential inside the layer, can be further off` } : w);
  // (and where the estimate refuses a size, the thickness rule's isn't given for one)
  const refused = verdict.warning?.trust === 'none' && !warning, words = (w) => (refused && w.code === 'grid.debye' && !w.note ? { ...w,
    message: w.message.replace(/may be off by about [\d.]+%/, 'may be well off'), detail: `${w.detail}. The grid's own estimate can't size it on these cells, and this law, of a cell's length alone, is no guide to it` } : w);
  const warnings = told.map(beside).map(words);
  if (!warning) return { ...raw, warnings };
  const packed = crowded(told), past = warning.node >= 0 ? packed.has(wording(spec).region(at(warning))) : packed.size > 0;
  return { ...raw, warnings: [...warnings, past ? aside(warning) : warning] };
}
// (a function of its own: a closure made in solve() would keep the result it started from, and that one the one before it)
const warnedOfGrid = (r, raw, accepted, def, cold, meta, model) => warnedLater(r, () => warningsOf(withGridError(raw, accepted, def, cold), meta, model));

/**
 * A compiled device: immutable, holding no state. Writes of new fields explain where to keep it.
 * Each verb takes one options object and returns one
 * result; a wrong call throws a CallError naming the fix, and a call that runs and can't answer
 * returns ok: false with its reason. Made by compile(def), never by new.
 */
export class CompiledDevice {
  #model; #def; #meta; #lineage; #given;
  /**
   * @param {Definition} def
   * @param {object} [lineage] (internal: the lineage token of the device a regrid or an edit came from, for carry)
   * @param {{ given?: Map<string, any>, patch?: Record<string, unknown> }} [from] (internal: that device's places in device x, and the edit's patch)
   */
  constructor(def, lineage = {}, { given, patch } = {}) {
    const meta = translate(def);
    try {
      this.#model = compile2(meta.def1);
    } catch (error) {
      if (error?.name === 'SliceError' || error?.name === 'CompileError') throw new DefinitionError(respell(error.message, meta));
      throw error;
    }
    this.#def = meta.merged;
    this.#given = placesGiven(this.#def, given, patch);
    meta.warnings = [
      ...meta.warnings, ...leftBehindWarnings(this.#def, this.#given), ...extremeDiffusivityWarnings(this.#def), ...siliconLightWarnings(this.#def), ...unitWarnings(this.#def).filter((w) => w.code === 'units.gates'),
      ...(this.#model.warnings ?? []).map((w) => ({ ...respelled(w, meta), where: respell(w.where, meta) })),
    ];
    this.#meta = meta;
    this.#lineage = lineage;
    lineages.set(this.#model, lineage);
    written.set(this.#model, this.#def);
    internals.set(this, { model: this.#model, meta });
    starts.set(this, (state) => this.#carried(state, true));
    Object.freeze(this);
  }
  /** A copy of the definition, its library merged into species and materials. @type {Definition} */
  get definition() { return copyPlain(this.#def); }
  /** The terminals' names: 'left' and 'right' always (a contact left out is a wall: its current 0, a drive there refused, naming why), then each port's. @type {string[]} */
  get terminals() { return this.#model.terminals.map((t) => t.name); }
  /** Node positions (m), a copy. @type {Float64Array} */
  get x() { return Float64Array.from(this.#model.x); }
  /** Each gated face's calibration: k (the membrane's share of the bath-to-bath voltage), inside, voltage. @type {Record<string, { k: number, inside: string, voltage: 'membrane' | 'bath-to-bath' }>} */
  get gating() { return copyPlain(this.#meta.gating); }
  get #shut() { return this.#model.terminals.filter((t) => t.shut).map((t) => t.name); }
  get #dead() { return this.#model.terminals.filter((t) => t.passes === false).map((t) => t.name); }
  get #lone() { const p = this.#model.terminals.filter((t) => t.passes !== false); return p.length === 1 ? p[0].name : null; }

  #from(opts, verb) {
    if (!Object.hasOwn(opts, 'from')) return null;
    const f = opts.from;
    need(f !== undefined && f !== null, `${verb}: from is ${f}: pass a state (r.state) or a result (r), or leave from out for a cold start (the definition's own)`);
    let state = f;
    if (fromAnotherCopy(f)) throw new CallError(`${anotherCopy(verb, f)} (or pass its state, from: r.state)`);
    if (isResult(f)) {
      if (!f.ok) throw failedFrom(verb, f);
      state = f.state;
      need(state, `${verb}: from is a ${f.kind} result with no state (${f.kind === 'impedance' || f.kind === 'stability' ? 'it reads the state it was given: pass that' : f.kind === 'branch' ? "it traced none: a point's is r.points[k].state" : 'pass r.state'})`);
    }
    // (a branch's point: its state)
    const point = isObj(state) && !(state.u instanceof Float64Array) && isObj(state.state) && state.state.u instanceof Float64Array;
    // (a copy of a result, spread or posted from a Worker, holds its state too: it was called a branch's point)
    const copied = point && typeof state.kind === 'string';
    need(isObj(state) && state.u instanceof Float64Array && state.modelKey !== undefined, `${verb}: from must be a state (r.state) or a result (r), got ${copied ? `a copy of a ${state.kind} result (spread, cloned or posted), which is no longer a result: pass its state, from: r.state` : point ? "a branch's point: pass its state, from: point.state (or the branch result, from: br, for its end)" : Array.isArray(state) ? 'an array' : typeof state}`);
    need(stateModel(this.#model, state), `${verb}: from is a state of another device: carry it first, dev.carry(state) (a regrid or an edit maps a state by its own rule, never by its index)`);
    return litState(this.#model, state);
  }
  #steady(state, verb) {
    need(state, `${verb}: ${verb === 'impedance' ? "about a steady state: from: dev.solve(…) (2.0 doesn't solve one for you, so the state you read Z about is the one you have)" : verb === 'branch' ? 'from a steady state: from: dev.solve(…)' : 'of a steady state: from: dev.solve(…)'}`);
    need(state.status === 'steady', `${verb}: ${verb === 'impedance' ? 'about' : verb === 'branch' ? 'from' : 'of'} a steady state, and this one is ${STATUS_WORDS[state.status] ?? `'${state.status}'`}: solve from it first, dev.solve({ from })`);
  }
  #result(kind, raw, extra = {}, call = {}) {
    // (its species, each { name, z } in the definition's order, 1.x's r.species: plain data, so it survives a
    // postMessage, and a page typesets a name and reads its charge from it, not from a trace's label)
    const r = envelope(kind, raw, this.#meta, this.#model, { species: this.#model.spec.species.map(({ name, z }) => ({ name, z })), ...extra });
    owners.set(r, { device: this, model: this.#model, meta: this.#meta, ...call });
    // (each state it holds is this device's, for carry: its own, and a branch's points' and events')
    // (read as values: a failed result's state is a getter that throws its reason)
    for (const key of ['state', 'points', 'events']) {
      const v = Object.getOwnPropertyDescriptor(r, key)?.value;
      for (const s of key === 'state' ? [v] : Array.isArray(v) ? v.map((p) => p?.state) : []) {
        own(s, this.#model);
        if (isObj(s) && s.time === undefined) s.time = 0; // (a steady state's clock, as r.time reads it)
      }
    }
    return r;
  }

  /**
   * A steady state: cold (from left out: the definition's own start) or from a state, at the call's
   * controls (a terminal not named keeps the drive of the state it starts from).
   * @param {SolveOptions} [opts]
   * @returns {SolveResult}
   */
  solve(opts = {}) {
    checkOptions('solve', opts, ['from', 'V', 'I', 'R', 'light', 'newtonOnly', 'budgetMs', 'numerics'], this.#model.spec);
    need(arguments.length <= 1, 'solve takes one options object, with every option in it: dev.solve({ from: r, V: { right: 0.4 } }) (a second argument would be ignored)');
    const budget = budgetOf('solve', opts);
    need(opts.newtonOnly === undefined || typeof opts.newtonOnly === 'boolean', 'solve: newtonOnly is true or false');
    const from = this.#from(opts, 'solve'), { ctl: named } = controlsOf('solve', opts, this.terminals, { dead: this.#dead, shut: this.#shut, lone: this.#lone, sources: lightSources(this.#def.light) }), ctl = lastOf(from, named), numerics = { ...numericsOf('solve', opts.numerics), ...budget };
    need(!opts.newtonOnly || from, 'solve: newtonOnly converges from a state or says why: give from (a cold start is the full policy, solve() without newtonOnly)');
    // (its last accepted state, the factor still held: what the grid's estimate is read from)
    const own = numerics[ACCEPTED];
    let last = null;
    numerics[ACCEPTED] = (a) => { last = { model: a.model, state: a.state }; latest.set(a.model, a); own?.(a); };
    let raw = calling('solve', this.#meta, () => (opts.newtonOnly ? newton2 : solve2)(this.#model, from, ctl, numerics));
    if (raw.ok) { const c = (state) => () => solutionParts2(this.#model, state).c, flat = runFlat(this.#model, c(raw.state), from?.status === 'stepped' ? c(from) : null); if (flat.length) raw = { ...raw, warnings: [...(raw.warnings ?? []), ...flat] }; }
    // (done: false where its budget was spent before it converged, which is no refusal: its reason says so)
    const spent = !raw.ok && !!raw.diagnostics?.budget?.spent;
    const r = this.#result('solve', raw, { ...(raw.ok && { state: raw.state }), start: from ? 'from' : 'cold', ...(raw.ok ? { done: true } : spent && { done: false }) }, { from, controls: ctl });
    if (raw.ok && last) warnedOfGrid(r, raw, last, this.#def, !from, this.#meta, this.#model);
    return attachReadouts(r, this.#model, raw.ok ? raw.state : null);
  }

  /**
   * Steps in time, by a duration (by) or to a time on the state's clock (to), under the call's
   * controls (a V or I may be a waveform); record gives a trace, and until stops it when a terminal's
   * V or current gets to a level.
   * @param {AdvanceOptions} opts
   * @returns {AdvanceResult}
   */
  advance(opts) {
    need(isObj(opts), "advance takes one options object in 2.0: advance({ from, by: dt }) or advance({ from, to: t }) (1.x's advance(tEnd) was absolute)");
    // (probes beside a record are the record's)
    if (Array.isArray(opts.probes) && isObj(opts.record) && opts.record.probes === undefined) { const { probes, record, ...rest } = opts; opts = { ...rest, record: { ...record, probes } }; }
    checkOptions('advance', opts, ['from', 'by', 'to', 'V', 'I', 'R', 'light', 'record', 'until', 'rtol', 'maxStep', 'method', 'step', 'budgetMs', 'numerics', 'promise'], this.#model.spec);
    need(arguments.length <= 1, 'advance takes one options object, with every option in it: dev.advance({ from: r, by: 1e-3, V: { right: 0.4 } }) (a second argument would be ignored)');
    const budget = budgetOf('advance', opts);
    const from = this.#from(opts, 'advance');
    // (a cold start begins at the c0 written: one off neutrality in a strictly neutral region can't be
    // started from, so it's refused by name here, where a cold solve, which keeps only sealed totals, is not)
    if (!from) { const off = c0OffNeutral(this.#model.spec); if (off) need(false, `advance: a cold start begins at each region's c0, and ${off}`); }
    const { ctl: named, waves } = controlsOf('advance', opts, this.terminals, { waves: true, dead: this.#dead, shut: this.#shut, lone: this.#lone, sources: lightSources(this.#def.light) });
    const ctl = lastOf(from, named), t0 = from?.time ?? 0;
    need((opts.by === undefined) !== (opts.to === undefined), "advance: give by (a duration, s) or to (a time on the state's clock, s), one of them");
    const t1 = opts.to ?? t0 + opts.by;
    if (opts.by !== undefined) need(typeof opts.by === 'number' && Number.isFinite(opts.by) && opts.by >= 0, `advance: by is a duration ≥ 0 (s), got ${opts.by}`);
    else need(typeof opts.to === 'number' && Number.isFinite(opts.to) && opts.to >= t0, `advance: to is a time on the state's clock, no earlier than its ${t0} s, got ${opts.to}${typeof opts.to === 'number' && opts.to < t0 ? ` (for a duration, by: ${opts.to})` : ''}`);
    accuracyOf(opts);
    // (what each terminal is held at by a number: named here, else as the state has it, else as the definition does)
    const heldAt = (name) => {
      const named = (c) => (c?.I?.[name] !== undefined ? ['I', c.I[name]] : (c?.R?.[name] ?? 0) !== 0 ? ['R'] : c?.V?.[name] !== undefined || c?.R?.[name] === 0 ? ['V', c.V?.[name]] : null);
      const own = named(from?.controls) ?? [this.#model.terminals.find((t) => t.name === name).drive], now = named(ctl) ?? own;
      return now[0] === 'V' && own[0] === 'R' && ctl.R?.[name] === undefined ? 'R' : isWave(now[1]) ? 'wave' : now[0];
    };
    const until = opts.until === undefined ? undefined : untilOf(opts.until, this.terminals, heldAt, this.#dead);
    const options = { ...numericsOf('advance', opts.numerics), t1, ...budget, ...(until && { until }) };
    for (const k of ['rtol', 'maxStep', 'method', 'step']) if (opts[k] !== undefined) options[k] = opts[k];
    // (promise: false, a demo's: per-step control at rtol, as 1.x's pages ran, the currents from the steps'
    // ledger, a record time inside a step read from its interpolant, no error estimate carried or read; the
    // result says diagnostics.promise 'off')
    if (opts.promise !== undefined) {
      need(opts.promise === true || opts.promise === false, `advance: promise is true (the default: each current's error carried and held within 3× its scale) or false (per-step control, as 1.x, with no error estimate), got ${JSON.stringify(opts.promise)}`);
      options.promise = opts.promise;
    }
    if (opts.record !== undefined) {
      const rec = opts.record;
      need(rec !== 'steps', "advance: record: 'steps' (each accepted step) is planned, not built yet: record: { every } or { times }");
      need(isObj(rec), 'advance: record is { every: Δt } or { times: [t, …] } (times on the state\'s clock, s), with probes beside either');
      need(rec.at === undefined, 'advance: record.at is record.times in 2.0');
      const keys = Object.keys(rec).filter((k) => k !== 'probes');
      need(rec.probes === undefined || keys.length > 0, "advance: record.probes are read at the record's times: give every or times beside them (record: { every: Δt, probes })");
      need(keys.length === 1 && ['every', 'times'].includes(keys[0]), `advance: record takes one of every (a spacing, s) or times (a list, s), got ${keys.join(', ') || 'nothing'}`);
      options.record = rec.every !== undefined ? { every: rec.every } : { at: rec.times };
      if (rec.probes !== undefined) options.record.probe = probeReader(this.#model, rec.probes, (m) => need(false, respell(m, this.#meta)));
    }
    // (a wave a few of the clock's ticks long has no knots the steps could land on)
    const quick = waves.find(({ w }) => w.repeat && !(periodOf(w) >= 4 * clockResolution(t0)));
    const clockProblem = clockSpanProblem(t0, t1, opts.by) ?? (quick && `${quick.k}.${quick.name}: the waveform repeats every ${periodOf(quick.w)} s, and at t=${t0} s the clock's resolution is ${clockResolution(t0)} s. Move the state's clock near zero with retime(r, 0), and the wave with it (the kit's shift)`);
    let drive = ctl;
    // (a knot a rounding from the call's end, or from its start, as a frame's clock counts one way and a wave's another, is that end, or that start:
    // a segment of a few of the clock's ticks is no time to step in, and a jump there stopped the run. last: the wave's first knot so near before t1,
    // first: its last so near after t0. Then t1 is on last's left, and t0 on first's right. But none is t0 where the state came to it by
    // its own steps, between two ticks, state.clock: a knot ahead is ahead, and one the clock reads there is behind it. And no nearer
    // than a quarter of the wave's shortest stretch: late on the clock a whole pulse is as near)
    const rounding = Math.min(16 * Number.EPSILON * Math.max(Math.abs(t0), Math.abs(t1)), 1e-6 * (t1 - t0)), between = ownClock(from, t0, t1) !== null, ends = new Map(clockProblem ? [] : waves.map(({ w }) => {
      const near = w.t.reduce((m, t, k) => (k > 0 && t > w.t[k - 1] ? Math.min(m, (t - w.t[k - 1]) / 4) : m), rounding);
      const e = nextKnot(w, t1 - near);
      let first = -Infinity;
      for (let k = between ? Infinity : nextKnot(w, t0); k <= t0 + near; k = nextKnot(w, k)) first = k;
      return [w, { first, last: e < t1 ? e : Infinity }];
    }));
    const valueOf = (w, t, side) => { const { first, last } = ends.get(w); return t >= last ? waveAt(w, last, 'left') : t <= first ? waveAt(w, first, 'right') : waveAt(w, t, t === t1 ? 'left' : side); };
    if (!clockProblem && waves.length) {
      drive = (t, side) => {
        const out = { ...(ctl.V && { V: { ...ctl.V } }), ...(ctl.I && { I: { ...ctl.I } }), ...(ctl.R && { R: { ...ctl.R } }), ...(ctl.light && { light: { ...ctl.light } }) };
        // (a jump at the call's end is the next call's: this one ends on its left side)
        for (const { k, name, w } of waves) out[k][name] = valueOf(w, t, side);
        return out;
      };
      // (each knot is asked for as the steps come to it. And t0 is one, under promise: false, where the call starts on a
      // knot from a state with a step history: the history is of the other side of the corner, and the steps restart there
      // with BE, as at a knot inside a call, so a chain of frames meets the corner as the straight call does, rather than
      // rejecting steps whose BDF2 history spans it. A point it runs straight through is none, there or inside the call.
      // A promised call keeps its history at t0, and every point as a knot: either change would move its results)
      // (most: each wave's largest value, what a sample of it is rounded by)
      const most = Object.fromEntries(['V', 'I', 'R', 'light'].filter((k) => ctl[k]).map((k) => [k, { ...ctl[k] }]));
      for (const { k, name, w } of waves) most[k][name] = w.values.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
      options.breakpoints = { most, start: options.promise === false && from?.history?.step !== undefined && waves.some(({ w }) => onKnot(w, t0) || ends.get(w).first > t0), after: (t) => waves.reduce((least, { w }) => {
        const { first, last } = ends.get(w), e = nextKnot(options.promise === false ? corners(w) : w, Math.max(t, first));
        return Math.min(least, e < last ? e : Infinity);
      }, Infinity) };
      // (linear between its knots, each a breakpoint: no step cap to sample it by, advance's linearDrive)
      options.linearDrive = true;
    }
    let raw = clockProblem
      ? { ok: false, reason: clockProblem, fault: { kind: 'clock', time: t0 }, diagnostics: { accepted: 0, rejected: 0, lastTime: t0 } }
      : calling('advance', this.#meta, () => advance2(this.#model, from, drive, options));
    // (a waveform wholly in the call's past holds its last value throughout: a second advance handed the
    // first one's pulse would read 0, silently. The clock is absolute, so it's said, not changed; once along
    // a chain of calls, since a paced loop hands one wave to every frame, and a warning on every frame after
    // its end is one no data tells from the mistake. And a wave ending at the call's start is past only where
    // the state already holds its last value: else the call applies its last edge)
    const held = (k, name) => from?.controls?.[k]?.[name] ?? (from && k === 'light' ? 1 : undefined);
    // (what a wave drives, and its value there, in words)
    const driven = (k, name) => (k === 'light' ? `light '${name}'` : `'${name}'`), amount = (k, v) => `${fig(v, 4)} ${k === 'I' ? 'A/m²' : k === 'R' ? 'Ω·m²' : k === 'light' ? 'times the strength given' : 'V'}`;
    const past = waves.filter(({ k, name, w }) => !w.repeat && (w.t.at(-1) < t0 || (w.t.at(-1) === t0 && held(k, name) === w.values.at(-1))) && w.values.some((v) => v !== w.values[0]));
    const keyOf = ({ k, name, w }) => `${k}.${name} ${digest(JSON.stringify([w.t, w.values]))}`, said = from?.waves?.said ?? [];
    const fresh = past.filter((p) => !said.includes(keyOf(p)));
    if (raw.ok && fresh.length) raw = { ...raw, warnings: [...(raw.warnings ?? []), ...fresh.map(({ k, name, w }) => ({ code: 'advance.past-waveform', message: `The waveform on ${driven(k, name)} ended at t = ${fig(w.t.at(-1), 4)} s, before this part of the run began (t = ${fig(t0, 4)} s), so ${driven(k, name)} just stays at ${amount(k, w.values.at(-1))}.`, fix: 'To start the wave now, pass shift(wave, r).', detail: `${k}.${name}: the waveform ends at t=${w.t.at(-1)} s, no later than this call's start at t=${t0} s on the state's clock, so it holds its last value, ${w.values.at(-1)}, throughout: the clock is absolute, so if you meant it to start now, shift(wave, r) starts a wave at r's time (said once along a chain of calls: frames of one drive, each handed the whole wave, lose nothing)`, where: `${k}.${name}` }))] };
    const sides = raw.ok ? options.record?.probe?.sides() ?? [] : [];
    if (sides.length) raw = { ...raw, warnings: [...(raw.warnings ?? []), ...sides] };
    if (raw.ok) {
      const at = raw.state.time, goesOn = ({ w }) => w.repeat || w.t.at(-1) > at;
      const on = waves.filter(goesOn).map(({ k, name, w }) => ({ k, name, to: w.repeat ? null : w.t.at(-1) }));
      const ended = waves.filter((x) => !goesOn(x) && waveAt(x.w, at, 'right') !== valueOf(x.w, at, 'left')).map(({ k, name, w }) => ({ k, name, value: waveAt(w, at, 'right') }));
      const all = [...new Set([...said, ...past.map(keyOf)])];
      if (on.length || ended.length || all.length) raw.state.waves = { ...(on.length && { on }), ...(ended.length && { ended }), ...(all.length && { said: all }) };
      const dropped = (from?.waves?.on ?? []).filter(({ k, name }) => !(k === 'light' ? ['light'] : ['V', 'I', 'R']).some((kind) => ctl[kind]?.[name] !== undefined));
      if (dropped.length) raw = { ...raw, warnings: [...(raw.warnings ?? []), ...dropped.map(({ k, name, to }) => ({ code: 'advance.waveform-dropped', message: `${k === 'light' ? `Light '${name}'` : `'${name}'`} was following a waveform and has stopped: it just stays at ${amount(k, held(k, name))}.`, fix: `This call doesn't name it: pass the wave again, ${k}: { ${name}: wave }, or name the value to hold.`, detail: `${k}.${name}: the call this state came from drove it by a waveform that goes on ${to === null ? '(it repeats)' : `to t=${to} s`} past where that call stopped, t=${t0} s, and this call doesn't name ${name}, so it holds the wave's value there, ${held(k, name)}, throughout: to continue the wave, pass it again (advance({ from: r, to, ${k}: { ${name}: wave }, budgetMs }), as each frame of a loop does); to hold it, name the value (${k}: { ${name}: ${held(k, name)} })`, where: `${k}.${name}` }))] };
    }
    // (a run from the end: kept on the state, for the calls that go on from it)
    const settled = raw.ok && from && !waves.length && unmoved(from, ctl) ? (from.status === 'steady' ? leftStart(this.#meta.def1, solutionParts2(this.#model, from)) : from.settled) : null;
    if (settled) {
      raw.state.settled = settled;
      if (t1 > t0) raw = { ...raw, warnings: [...(raw.warnings ?? []), { code: 'advance.settled', ...settled, message: `Nothing changes in this part of the run: it goes on from the steady state, where everything has already settled. Part of region '${settled.region}' holds ${fig(settled.concentration, 3)} mol/m³ of ${settled.species} by then, and is given ${fig(settled.start, 3)} to start with.`, fix: 'To watch it get there, leave from out of the first advance, which then starts at the c0: dev.advance({ by: … }) (a live device starts at its steady state: use compile(def) for that). To see it respond, change a drive in the call.', detail: "from is a solve's state, a steady one, and this call names no drive or light that differs from it; the definition's c0 is somewhere else" }] };
    }
    const late = raw.ok && behind(from?.behind, raw, t0, t1);
    if (late) { raw.state.behind = late.state; if (late.said) raw = { ...raw, warnings: [...(raw.warnings ?? []), late.said] }; }
    const extra = { start: from ? 'from' : 'cold', ...(raw.trace && { trace: traceOf(raw.trace, opts.record?.probes?.length) }) };
    if (raw.ok) extra.state = raw.state;
    const r = this.#result('advance', raw.ok ? raw : { ...raw, reason: respell(raw.reason.replace(/t1\b/g, 'to').replace(/\brecord\.at\b/g, 'record.times'), this.#meta) }, extra, { from, controls: ctl, waves, t0, t1: raw.ok ? raw.state.time : t1 });
    // (done: false where its budget stopped it short of to, the state reached returned: warning advance.budget)
    if (raw.ok && until) Object.defineProperty(r, 'stopped', { value: raw.stopped, enumerable: true });
    if (raw.ok) Object.defineProperty(r, 'done', { value: !raw.diagnostics?.budget?.stopped, enumerable: true });
    if (raw.ok && raw.state?.impulses) Object.defineProperty(r, 'impulses', { value: raw.state.impulses, enumerable: true });
    if (r.trace) retiredTrace(r.trace);
    // (a run that failed has no trace to read, however it was asked, and says so, rather than "records
    // nothing unless asked" with record given)
    else if (!raw.ok && opts.record !== undefined) Object.defineProperty(r, 'trace', { get() { failedRead(r, 'trace'); }, enumerable: false });
    // (1.x's advance traced every accepted step by itself: a copied run.trace.t gets this, not a bare
    // TypeError)
    else Object.defineProperty(r, 'trace', { get() { throw new ResultError("advance records nothing unless asked in 2.0: record: { every: Δt } or { times: [t, …] } gives r.trace at each time (1.x traced every accepted step; r.diagnostics.accepted counts them)"); }, enumerable: false });
    return attachReadouts(r, this.#model, raw.ok ? raw.state : null);
  }

  /**
   * The small-signal impedance at one terminal about a steady state (from: a solve's or a branch's).
   * @param {ImpedanceOptions} opts
   * @returns {ImpedanceResult}
   */
  impedance(opts) {
    checkOptions('impedance', opts, ['from', 'terminal', 'f', 'omega', 'rates', 'profiles', 'numerics'], this.#model.spec);
    need(arguments.length <= 1, 'impedance takes one options object, with every option in it: dev.impedance({ from: r, terminal, f: [1, 1e3] }) (a second argument would be ignored)');
    need(opts !== undefined, "impedance takes one options object in 2.0: impedance({ from, f: [...] }) about a steady state (from: dev.solve(…); 2.0 doesn't solve one for you)");
    const from = this.#from(opts, 'impedance');
    this.#steady(from, 'impedance');
    const given = ['f', 'omega', 'rates'].filter((k) => opts[k] !== undefined);
    need(given.length === 1, `impedance: give one of f (Hz), omega (rad/s) or rates (Laplace s, s⁻¹)${given.length ? `, not ${given.join(' and ')}` : ''}`);
    const list = (k) => { const v = opts[k]; need(Array.isArray(v) || ArrayBuffer.isView(v) || typeof v === 'number', `impedance: ${k} is a list${k === 'f' ? ' of frequencies (Hz)' : ''}, e.g. ${k}: [1, 1e3]`); return typeof v === 'number' ? [v] : Array.from(v); };
    const terminal = opts.terminal ?? 'right';
    need(this.terminals.includes(terminal), `impedance: terminal ${JSON.stringify(terminal)}: no such terminal (this device has ${this.terminals.join(', ')})`);
    need(!this.#dead.includes(terminal), `impedance: terminal ${terminal}: ${DEAD}, so Y there is 0 at every ω by structure: read Z at a terminal that conducts${this.terminals.filter((t) => !this.#dead.includes(t)).length ? ` (${this.terminals.filter((t) => !this.#dead.includes(t)).join(', ')})` : ''}`);
    need(opts.profiles === undefined || typeof opts.profiles === 'boolean', `impedance: profiles is true or false (true: each point's response inside the device, r.points[k].profile), got ${JSON.stringify(opts.profiles) ?? String(opts.profiles)}`);
    const numerics = { ...numericsOf('impedance', opts.numerics), ...(opts.profiles && { profiles: true }) };
    let raw;
    if (opts.rates !== undefined) raw = calling('impedance', this.#meta, () => impedance2(this.#model, from, { ...numerics, terminals: [terminal], rates: list('rates') }));
    else {
      const omegas = opts.f !== undefined ? list('f').map((f) => 2 * Math.PI * f) : list('omega');
      raw = calling('impedance', this.#meta, () => impedance2(this.#model, from, { ...numerics, terminals: [terminal], omegas }));
    }
    const r = this.#result('impedance', { ...raw, about: from }, { terminal });
    // (f as given: 2πf/2π is not f to the last bit)
    if (raw.ok) Object.assign(r, { ...(raw.omega && { f: opts.f !== undefined ? list('f') : Array.from(raw.omega, (w) => w / (2 * Math.PI)), omega: raw.omega }), ...(raw.s && { rates: raw.s }), Z: raw.Z, Y: raw.Y, currents: currentsOf(raw, this.#model), points: raw.points });
    else for (const k of ['f', 'omega', 'Z', 'Y', 'currents', 'points']) Object.defineProperty(r, k, { get() { return failedRead(r, k); }, enumerable: false });
    // (1.x's r.profiles[k]: its rename, not undefined)
    Object.defineProperty(r, 'profiles', { get() { throw new ResultError(PROFILES_MOVED); }, enumerable: false });
    return r;
  }

  /**
   * The linear stability of a steady state: its verdict and the modes it verified.
   * @param {StabilityOptions} opts
   * @returns {StabilityResult}
   */
  stability(opts) {
    checkOptions('stability', opts, ['from', 'modes', 'shifts', 'contour', 'numerics'], this.#model.spec);
    need(arguments.length <= 1, 'stability takes one options object, with every option in it: dev.stability({ from: r, modes: 3 }) (a second argument would be ignored)');
    need(opts !== undefined, 'stability takes one options object: stability({ from }) of a steady state (from: dev.solve(…))');
    const from = this.#from(opts, 'stability');
    this.#steady(from, 'stability');
    const raw = calling('stability', this.#meta, () => stability2(this.#model, from, { ...numericsOf('stability', opts.numerics), ...(opts.modes !== undefined && { modes: opts.modes }), ...(opts.contour !== undefined && { contour: opts.contour }), ...(opts.shifts !== undefined && { shifts: opts.shifts }) }));
    // (a refusal keeps what it has: its verdict, 'undecided', and the modes it verified)
    // (each mode's shapes by the result's own names: src/mode-shapes.js; a left it can't name in full is
    // null, said, never one whose pairing with the profile sums short)
    // (on the model of the state's own drive, as stability read it: a terminal held at its current has
    // its V as an unknown, a slot of its own)
    const own = stateModel(this.#model, from) ?? this.#model;
    const unmapped = new Set(), modes = (raw.modes ?? []).map((m) => {
      const { profile, left, unmapped: u } = modeShapes(own, m);
      for (const id of u) unmapped.add(id);
      const mode = { re: m.lambda?.re ?? m.re, im: m.lambda?.im ?? m.im, error: m.error, profile, left };
      // (1.x's mode.profiles: its rename, not undefined)
      Object.defineProperty(mode, 'profiles', { get() { throw new ResultError('r.modes[k].profiles became r.modes[k].profile in 2.0 (phi, mu, c; termV is profile.terminals[name].V), with left, its dual'); }, enumerable: false });
      return mode;
    });
    const out = { ...raw, about: from, warnings: [...(raw.warnings ?? [])] }, nulls = (raw.modes ?? []).filter((m) => !m.left).length;
    const missing = leftMissing([...unmapped], nulls);
    if (missing) out.warnings.push(missing);
    const r = this.#result('stability', out, { verdict: raw.verdict ?? 'undecided', modes, window: raw.window ?? null });
    // (an ok result has its reason too, envelope: an undecided verdict's, each certificate tried and why it failed,
    // or a decided verdict's word on a mode list it left unresolved (stability.js, its head); dropped, a page
    // would draw an undecided branch with no word why)
    return r;
  }

  /**
   * The curve of steady states along one terminal's drive, from a steady state to `to`, through
   * folds, each point marked stable or not.
   * @param {BranchOptions} opts
   * @returns {BranchResult}
   */
  branch(opts) {
    checkOptions('branch', opts, ['from', 'terminal', 'to', 'stability', 'budgetMs', 'numerics'], this.#model.spec);
    need(arguments.length <= 1, 'branch takes one options object, with every option in it: dev.branch({ from: r, terminal, to: 2 }) (a second argument would be ignored)');
    need(opts !== undefined, 'branch takes one options object: branch({ from, terminal, to }) from a steady state (from: dev.solve(…))');
    const budget = budgetOf('branch', opts);
    const from = this.#from(opts, 'branch');
    this.#steady(from, 'branch');
    const terminal = opts.terminal ?? 'right';
    need(this.terminals.includes(terminal), `branch: terminal ${JSON.stringify(terminal)}: no such terminal (this device has ${this.terminals.join(', ')})`);
    need(!this.#dead.includes(terminal), `branch: terminal ${terminal}: ${DEAD}, so a branch along its drive moves nothing: follow a terminal that conducts`);
    need(terminal !== this.#lone, `branch: terminal ${terminal}: ${LONE}; a branch along its drive moves nothing`);
    need(typeof opts.to === 'number' && Number.isFinite(opts.to), `branch: to is where the branch ends, the terminal's drive (V, or A/m² for a held current), got ${opts.to}`);
    need(opts.stability === undefined || typeof opts.stability === 'boolean', `branch: stability is true (each point marked: its modes' count of growing ones, the default) or false (no marks, no Hopf points: a curve at a fraction of the cost), got ${typeof opts.stability === 'object' ? 'an object' : String(opts.stability)}`);
    const raw = calling('branch', this.#meta, () => branch2(this.#model, from, { ...numericsOf('branch', opts.numerics), terminal, to: opts.to, stability: opts.stability ?? true, ...budget }));
    // (on a refusal, what it traced before it stopped; done, its state is its last point's, so from: br
    // starts where the branch ended)
    const points = raw.points ?? [], last = points.at(-1)?.state;
    // (done: false where its budget stopped it short of to: its points so far, warning branch.budget)
    return this.#result('branch', { ...raw, about: last }, { terminal, points, events: raw.events ?? [], end: raw.end ?? null, ...(raw.ok && last && { state: last }), ...(raw.ok && { done: !raw.diagnostics?.budget?.stopped }) });
  }

  /**
   * The same device on another grid: the top-level options replace the definition's grid and every
   * region's own; regions: { name: options } replaces those regions'. A state moves over by carry().
   * @overload
   * @param {GridOptions & { regions?: Record<string, GridOptions> }} grid
   * @returns {CompiledDevice}
   */
  /** @param {any} grid */
  regrid(grid) {
    need(arguments.length === 1, 'regrid takes one grid object: dev.regrid({ hmin, hmax, ratio, minCells, hLeft, hRight, regions: { name: options } })');
    let def;
    try { def = regridDefinition(this.#def, grid); } catch (error) { throw new CallError(error.message); }
    return new CompiledDevice(def, this.#lineage, { given: this.#given });
  }

  /**
   * The device with a hardware change: '/'-paths by name ('regions/n/length', 'contacts/right',
   * 'interfaces/A|B/capacitance/C'), each value replacing what is there whole (undefined drops it).
   * A state moves over by carry().
   * @overload
   * @param {Record<string, unknown>} patch
   * @returns {CompiledDevice}
   */
  /** @param {any} patch */
  edit(patch) {
    need(arguments.length === 1, "edit takes one patch: dev.edit({ 'regions/n/length': 2e-6 }) ('/'-paths by name, each value replacing what is there whole)");
    let def;
    try { def = editDefinition(this.#def, patch); } catch (error) { throw new CallError(error.message); }
    return new CompiledDevice(def, this.#lineage, { given: this.#given, patch });
  }

  /**
   * A state (or a result's) of a device of this one's lineage (the compile() it came from, and the
   * regrids and edits of it, at any depth and either way), mapped onto this one by its rule (status
   * 'carried': a start, to solve or advance from).
   * @overload
   * @param {From} state
   * @returns {CarryResult}
   */
  /** @param {any} state */
  carry(state) {
    need(arguments.length === 1 && state !== undefined && state !== null, 'carry takes one state: dev.carry(r.state) (or a result r), a state of a device this one was made from by regrid or edit, or made with it from one');
    return this.#carried(state, false);
  }
  #carried(state, start) {
    let s = state;
    if (fromAnotherCopy(state)) throw new CallError(`${anotherCopy('carry', state)} (or pass its state, dev.carry(r.state))`);
    if (isResult(state)) {
      if (!state.ok) throw new ResultError(`carry: the result is a failed ${state.kind}, which has no state: ${state.reason}`);
      s = state.state;
    }
    need(isObj(s) && s.u instanceof Float64Array && s.modelKey !== undefined, 'carry: give a state (r.state) or a result (r)');
    if (stateModel(this.#model, s)) s = litState(this.#model, s);
    let raw;
    // (a state of this device's own family comes back as it is, at its own drive: carried onto the
    // definition's drive kind, a state held at I came back held at its V)
    const own = stateModel(this.#model, s);
    if (own) raw = calling('carry', this.#meta, () => carry2(own, s));
    else {
      let from = ownerOfState(s);
      // (a Worker's result adopted here (adoptResult): its state is a copy, of the device its owner
      // compiles on this thread, owner.local, whose regrids check(r) carries it onto)
      if (!from && isResult(state)) {
        const local = owners.get(state)?.local, m = local && internalsOf(local)?.model;
        if (m && familyHas(m, s.modelKey)) from = m;
      }
      need(from, "carry: the state is a copy (cloned, posted from a Worker, or built from new arrays) of another device's, and only a state a device returned, or one sharing its arrays, keeps its device: pass that state itself (r.state, or the result r); a Worker's device carries onto its own regrids and edits");
      need(lineages.get(from) === this.#lineage, "carry: the state is of a device from another compile(), and carry maps a state between the devices one compile() and its regrids and edits made, keeping its physical quantities: compile this device's definition and solve it cold");
      raw = calling('carry', this.#meta, () => carry2(this.#model, s, { from, start, restarted: restarted(written.get(from), this.#def) }));
    }
    // (and what a chain of calls keeps on its state: its waveforms, what it watched (until.js), and how far behind its page it is)
    if (raw.ok && raw.state !== s) for (const k of ['waves', 'watched', 'behind']) if (s[k] && !raw.state[k]) raw.state[k] = s[k];
    // (a page paints a frame it carried before the next one runs: what the model can't describe there is said of it, as of a frame's)
    if (raw.ok && !start && s.status !== 'steady') { const { u, uLo, driveSample, controls, time = 0 } = raw.state, model = own ?? this.#model; raw = { ...raw, warnings: [...(raw.warnings ?? []), ...cautions(model, u, uLo, driveSample ?? model.driveSample(controls ?? {}), time)] }; }
    const r = this.#result('carry', raw, raw.ok ? { state: raw.state, ...(raw.carried && { carried: raw.carried }) } : {});
    if (raw.ok) Object.defineProperty(r, 'restarted', { value: (raw.warnings ?? []).some((w) => w.code === 'carry.restart'), enumerable: true });
    return attachReadouts(r, this.#model, raw.ok ? raw.state : null);
  }

  // 1.x's, retired: each throws its 2.0 form
  /**
   * @deprecated set() became three verbs in 2.0: a drive is a control of the call (dev.solve({ from, V: { right: 0.4 } })), a new grid is dev.regrid(grid), a hardware change is dev.edit(patch); a state moves to the new device by newDev.carry(state)
   * @param {...unknown} args
   * @returns {never}
   */
  set(...args) { throw new CallError(SET); }
  /**
   * @deprecated step(dt) became advance({ from, by: dt, step: dt, method: 'be' }) in 2.0
   * @param {...unknown} args
   * @returns {never}
   */
  step(...args) { throw new CallError('step(dt) became advance({ from, by: dt, step: dt, method: \'be\' }) in 2.0 (a fixed step; method \'bdf2\' by default)'); }
  /**
   * @deprecated solution() is the result itself in 2.0 (r.phi, r.terminals)
   * @returns {never}
   */
  solution() { throw new CallError(RETIRED_READS.solution); }
  /** @deprecated the device holds no time in 2.0: r.time, a result's clock @type {never} */
  get solver() { throw new CallError('the device holds no time in 2.0: r.time, a result\'s clock (a state is a value each call returns; dev.solver is gone)'); }
  /** @deprecated dev.grid became dev.x (node positions, m) in 2.0; a new grid is dev.regrid(grid) @type {never} */
  get grid() { throw new CallError('dev.grid became dev.x (node positions, m) in 2.0; a new grid is dev.regrid(grid)'); }
}
Object.setPrototypeOf(CompiledDevice.prototype, devicePrototype);

// src's trace as a result reads it: record.probes' readings, one list per probe over the trace's times
// (src keeps one list of readings per time)
function traceOf(raw, probes = 0) {
  const { samples, ...trace } = raw;
  if (samples) trace.probes = Array.from({ length: probes }, (_, j) => samples.map((s) => s[j]));
  return trace;
}

// 1.x's trace readouts (the right contact's, toward +x)
function retiredTrace(trace) {
  const say = (k, now) => Object.defineProperty(trace, k, { get() { throw new ResultError(`trace.${k} (1.x: the right contact's, toward +x) became ${now}`); }, enumerable: false });
  say('current', 'trace.terminals.right.current, into the device: its negative');
  say('voltage', 'trace.terminals.right.V (against the left: minus trace.terminals.left.V)');
  say('charge', 'trace.terminals.right.passed, into the device: its negative');
  for (const t of Object.values(trace.terminals ?? {})) Object.defineProperty(t, 'charge', { get() { throw new ResultError('trace.terminals[name].charge became .passed in 2.0 (the charge passed since the call began, apart from a terminal\'s stored charge)'); }, enumerable: false });
}

/**
 * Compiles a definition into an immutable device. A definition it can't build throws a
 * DefinitionError naming the path and the fix.
 * @param {Definition} def
 * @param {never} [options] (refused: extensions are not in 2.0.0)
 * @returns {CompiledDevice}
 */
export function compile(def, options) {
  need(options === undefined, "compile(def) takes the definition alone; extensions (compile(def, { extensions })) are planned, not built yet", DefinitionError);
  return new CompiledDevice(def);
}

// 1.x's error classes: a missing export fails at link time with no message, and a stub class would
// make a copied catch's e instanceof DeviceError silently false, so each throws its 2.0 form both when
// made and when asked of an error
const retiredClass = (name, message) => {
  const C = class { constructor() { throw new CallError(message); } static [Symbol.hasInstance]() { throw new CallError(message); } };
  Object.defineProperty(C, 'name', { value: name });
  return C;
};
/** @deprecated DeviceError became DefinitionError in 2.0 (compile's refusal of a definition); a wrong call throws a CallError, and reading what a failed result lacks a ResultError. Made or asked of an error (instanceof), it throws this. */
export const DeviceError = retiredClass('DeviceError', 'DeviceError became DefinitionError in 2.0 (compile\'s refusal of a definition); a wrong call throws a CallError, and reading what a failed result lacks a ResultError');
/** @deprecated SolverError is gone in 2.0: a call that runs and can't answer returns ok: false with its reason (r.reason), and a wrong call throws a CallError. Made or asked of an error (instanceof), it throws this. */
export const SolverError = retiredClass('SolverError', "SolverError is gone in 2.0: a call that runs and can't answer returns ok: false with its reason (r.reason), and a wrong call throws a CallError");

// 1.x's entry point: a missing export can't carry a message, so it is a stub
/** @deprecated Device became compile(def) in 2.0: a device is immutable and holds no state; each call takes { from: state }. new Device() throws this. */
export class Device {
  constructor() {
    throw new CallError('Device became compile(def) in 2.0: a device is immutable and holds no state; each call takes { from: state } (dev.solve({ from: r, V: { right: 0.4 } }))');
  }
}
