// Branch continuation: the steady manifold F(x, p) = 0 in one terminal's drive p (its voltage V̂,
// a source's behind its resistance, or a held current's I/F, to in A/m²: a current sweep passes a
// voltage fold as an ordinary point), traced by pseudo-arclength through folds, every point
// certified steady and marked by stability(). For a current the metric counts the span as ten
// thermal units (a current has no thermal scale of its own); each point's V is the terminal's,
// dV/ds and dI/dV per volt of the drive (at a held current, of the terminal's own V), and I its current.
// Behind a resistance two voltages differ: `to`, coverage.step, dVds and dIdV are in the source's
// volts (the drive), and a point's or an event's V is the device's; each point and event then also
// carries `source`, the source's voltage (V + I·R). A driven terminal's current is its source's
// (I, or (V_source − V)/R) and the other terminal's minus it (readout.js). Its row is read at a cut
// in the bordered system, as steady's is (terminal-cuts.js; the cut chosen at the first plan): from
// its contact box a reverse diode's tangent didn't solve.
//
// branch(model, state, { terminal = 'right', to, ...options })
//   → { ok, reason?, terminal, points, events, end, diagnostics, warnings } (warnings, { code, message,
//   where? }: the worst over its points of what the model can't describe there, conditions.js
//   cautions, and each event found and not located, or a stability mismatch)
//
// The state is a steady state Newton certified (steady.js), this model's, rechecked here
// (linear-analysis.js: every row within Newton's floor at its drive sample); a terminal that passes
// nothing (model.terminals[t].passes false), or the only one that passes anything, is refused, its drive
// moving nothing. The other terminals
// stay at their voltages; every conserved combination of the drive's facts keeps its amount (the
// state's targets): the branch is the curve of steady states on the fixed-amount manifold, in
// (x, p), p = V/V_T for a voltage. It runs from the state's drive toward `to` (volts, or A/m²) and ends there.
//
// The equations. Each point solves, by Newton, the solved rows F(x, V̂) = 0 with each law in its row
// (as in the steady solve), and the arclength row
//   Σ_k W·τ_k·(x_k − x_k^A − σ·τ_k) + τ_p·(V̂ − V̂^A − σ·τ_p) = 0,
// A the last point, (τ, τ_p) its unit tangent, σ the step. The metric is the RMS over the
// potentials (every φ̂ and level, thermal units; W = 1 over their count) plus the drive in thermal
// units: a voltage's own scale, never an absolute in the drive's units. Its operator is
// impedance's DC pencil: every terminal's V̂ a border unknown, the stencils' drive parts in their
// forms (so δV̂ is contracted in difference form with the levels it moves), the undriven
// terminals pinned by their own rows, and the driven one's row the arclength condition (its
// coefficients a stencil per potential, rebound per solve), with impedance's island border (a
// row transformation, exact; islands found at each evaluation). The tangent is the same operator
// with the previous tangent as the border's row: [J J_p; τᵀW] [v; v_p] = [0; 1], normalised in the
// metric and oriented along τ (at the start, along e_p toward `to`). A fold is where its v_p
// changes sign: J on the manifold is singular there and the bordered system is not.
//
// Each point is certified, and says how (certified): 'fixed drive', by steady.js's newton from
// the corrected state (its row test, laws and identities: Kirchhoff, stretches, processes, slow
// groups, cuts); or 'arclength', only where that Newton refused on its linear system (singular,
// or not solvable: fixedReason keeps it) at a point beside a fold (|τ_p| below foldTau of the
// largest |τ_p| on the trace; arclengthCertificate), and for a located fold's own point and
// samples: the bordered corrector's own test (every row at Newton's floor, the laws, the
// bordered correction below stepTol, a regular system there, so the point is within about that
// correction of the branch) and steady.js's identities against that correction (identitiesAt),
// Kirchhoff, the cuts and a slow part (slow-cut.js) binding. Any other refusal is a refusal. The stretch and process identities
// are reported there (inconclusive), not binding: at a fold a reaction's rate is stationary in
// its level, so their floor (its drift and level reach) vanishes while the rate keeps a
// second-order residue (½·r″·stepTol², 1.4e-23 of 1.4e-23 mol/(m²·s) on the switch), and the
// fold's critical mode, at λ = 0, can't be told from a frozen one. A located fold's point is
// always 'arclength'. A point's state carries errorBound (steady.js's promise of its distance from
// the root, which stability's error bars read): newton's where its own finish bounds it; else, at a
// corrected point, the corrector's, 2·stepTol (its last correction below stepTol on the bordered
// system that carries the islands' rows, regular there, read to first order: the corrector's
// contraction is not judged, as solve's is); at the start, the start's own; and at a landing (newton
// from a guess between two points) newton's refined by steady.js's bounded(), as solve's results are.
// Each point carries the terminals' V and current (A/m², positive into the
// device), dV/ds and dI/ds along the tangent (dI from the readback stencils with their drive
// parts), dI/dV = (dI/ds)/(dV/ds) (A/(V·m²): at a held voltage the DC admittance, impedance's
// Y(0)), its stability mark and, with states, its state.
//
// A step from A: |ΔV| is held to the ceiling `step` (default a twentieth of the span, AUTO's
// DSMAX; diagnostics.step) before it is taken. It is accepted only if: the corrector converges
// (Newton's own test, the correction below stepTol in every potential and V̂, within maxCorrector
// iterations) and the point is certified; the corrector moved no potential (nor V̂) more than
// maxCorrection thermal units from the predictor, and its miss, in the metric, is at most maxMiss
// times ds·|τ_B − τ_A| (a smooth arc's is about half; a narrow S stepped over misses by the gap
// between its legs with tangents that barely turn), both measured on the corrector's own point;
// no potential moved more than maxDelta thermal units; successive tangents agree (cos ≥ cosTurn);
// the chord agrees with both tangents (cos ≥ cosChord); Hermite's cubic through the ends in V̂
// along the chord doesn't turn twice where the ends' τ_p agree in sign (two folds hidden in one
// step); and no matched complex pair's real part moved by more than 0.75 of the larger of its own
// size, its bar and 1e-3 of its frequency (a pair that rose and fell within the step). Otherwise
// the step halves; below minStep (relative to the span) the trace ends with the last reason. The
// first step is an eighth of the default (min(span/16, 1)), so the controllers below have two
// points; an easy step (≤ 6 corrector iterations, turn cos > 0.99, the corrector within a quarter
// of maxCorrection) doubles the next. With marks, two controllers cap the next step (at most a
// quarter of it at a time, so an estimate that falls short can't approach forever): a real mode
// heading for zero (|λ| falling, same sign) at twice where λ², extrapolated linearly in the
// arclength, vanishes (a fold's λ ~ √distance, so the step crosses it rather than stepping over
// its S), and a matched pair whose Re λ heads for zero at twice where Re λ, extrapolated linearly,
// vanishes (a Hopf point's Re λ crosses linearly: an unstable window is entered).
//
// Marks (stability: true, or stability()'s options; false for none). Each point's mark is
// stability()'s result at its state, summarised: real and pairs, the counts of real modes and of
// modes in complex pairs with Re λ above kBar times their whole uncertainty (iteration + entries +
// the state's tolerance: near a fold the last two dominate), growing their sum; or null
// (undecided, reason kept; a count decided while stability()'s verdict stays 'undecided' keeps that
// verdict's reason) where a returned mode lies within kBar bars of zero, every returned
// mode grows, any shift's disk carries a reason (a shift that failed: at a fold the shift at 0
// fails on the zero mode, and the modes left can be every other one), stability's own count has
// growing modes the list doesn't, or stability refuses.
// Events in a step, each located on the arc from A (Illinois' false position, each sample a point
// by the same corrector):
//   - fold: τ_p changes sign; located to |τ_p| ≤ locateTol (a bracket of 1e-12 of the step at
//     worst); located: false unless its drive is an extremum of the step's. direction: the sign
//     the real mode nearest zero takes past it (+1 if it grows), from the step's two marks; 0 where
//     either is within its bar. Its point (V, dV/ds ≈ 0, mark) is certified 'arclength';
//   - hopf: a matched complex pair (|Im λ| above kBar bars) whose real part changes sign beyond
//     its bars at the two ends; located to |Re λ| within its bar; omega its Im λ (rad/s) there,
//     direction +1 if it grows past it;
//   - mismatch: between two decided marks the growing modes changed by other than the folds'
//     directions (a fold of unknown direction ±1, by parity) and the Hopf points' 2·direction. Real
//     modes and pairs are counted apart, and two growing reals that meet and leave the axis as a
//     pair (or a pair that splits on it) trade two between the counts at no event, their sum kept:
//     accepted where every fold's direction is known and the sum's change is the events' exactly
//     (folds of unknown direction, credited by parity, never explain a pair). Before it is reported the
//     trace returns to the last decided point and retakes the stretch with a quarter of the step,
//     up to maxRefine times. A mismatch makes ok false, with it as the reason;
//   - end: why the trace stopped.
// The result says what an ok trace covered and how its points were certified: coverage { step
// (V), marks, note } and certified { fixedDrive, arclength, inconclusive } (counts of points).
//
// The trace stays in the span between the start's drive and `to`: it lands on `to` (a fold past
// `to` is no event, the landing is on the leg before it), or, where a returning leg crosses the
// start's drive, lands there; each landing is a fixed-drive Newton from the interpolated state.
//
// ok: the trace reached `to` or returned to the start's drive with every count explained.
// Otherwise reason says why (maxSteps, the step's floor and its last reason, a mismatch), and the
// points traced so far are returned. What ok does not promise, in units the result reports:
//   - a feature narrower than `step` (diagnostics.step, V) in V: an unstable window between two
//     Hopf points, or an S, can fall between two points (0.1 mV windows at a 30 mV ceiling; 0.2 mV
//     S's with legs 0.01 RT apart). Set step below the narrowest wanted;
//   - without marks, a fold pair at any width: the trace reaches the fold, where its leg ends,
//     and the corrector lands on the other leg with no guard seeing a jump that small (S's 50 to
//     200 mV wide at a 50 mV ceiling can be stepped over with ok, legs up to about 0.2 thermal units
//     apart; 0.4 with narrower S's). Without marks, folds are what
//     the guards happen to see, and coverage.note says so;
//   - a pair whose peak Re λ stays within its bar (kBar × its error), or a mark that stays
//     undecided across an event (no accounting there: the count resumes at the next decided mark);
//   - a pair or mode the marks never list (stability returns its leading modes only), and a
//     symmetry-breaking branch point (it changes a count with no event: a mismatch, unlocated).
//
// Options: terminal, to; maxSteps (null: max(400, 3·span/step), so a finer step can finish),
// step (null: a twentieth of |to − V_start|, V), foldTau (0.1), maxDelta
// (8 thermal units), maxCorrection (0.5 thermal units), maxMiss (2), initialStep (metric units;
// default min(span/16, 1)/8), minStep (1e-9 of max(1, span)), cosTurn (0.9), cosChord (0.85),
// maxCorrector (12), maxRefine (6), kBar (10), stability (true), states (true), islands (true),
// islandRatio (1e-8), rtol, atolRT, lawTol, stepTol (Newton's: 1e-11, 1e-13, 1e-12, 1e-8),
// locateTol (1e-10), maxLocate (60); trace (a hook on each refused trial); budgetMs (a wall-time budget,
// ms; none or Infinity: the clock never read).
//
// budgetMs: checked between steps, once the call has taken one, at a point a continuation can start
// from (its mark decided, so the accounting never retakes a stretch behind it, and certified at fixed
// drive, as a start is). Spent there, the trace ends ok, diagnostics.budget, the warning branch.budget
// ("budget spent, not refused", naming how to go on), and the last point's state carries the trace's
// own, state.branch { terminal, to, p0 (the trace's starting drive), ds, tauScale, sinceFold, tau, tauP,
// foldAhead, mark, count }. A call from that state along the same terminal to the same to continues the
// trace: its start that state as it was (certified again, not replaced by Newton's polish), its tangent,
// mark and step the carried ones, its span and landings the first call's, maxSteps counting the points
// before it. Any other call from it is a new trace. A chain of one-step calls retraces the straight
// trace's points and events, to rounding (test/branch-budget.test.js).
//
// Cost per point: a few corrector iterations (one real factor and solve each), a fixed-drive
// Newton (usually one iteration), one tangent factor and solve, and one stability() call (about
// three quarters of the time on the reverse diode: 1270 of 1640 ms); a located event adds a point
// per sample (about five).
import { told, namedError } from './names.js';
import { optionsProblem } from './options.js';
import { atCall } from './carry.js';
import { compileOperator } from './operator.js';
import { form } from './forms.js';
import { evaluate, workspace } from './assemble.js';
import { addToState } from './kernels/state.js';
import { addTerm } from './kernels/sum.js';
import { lawsOf, floors, newton, bounded, identitiesAt, BOUND } from './steady.js';
import { stateFacts } from './facts.js';
import { overflowReason, cautions, worstCautions } from './conditions.js';
import { leastOfMost, ranDown, alike } from './depletion.js';
import { islandsOf, islandBorder, factorPencil, steadyLinearization } from './linear-analysis.js';
import { stability as stabilityAt } from './stability.js';
import { FARADAY } from './constants.js';
import { ladders, countFactor } from './ladders.js';
import { pairResolution, rowFloor, lendFlow } from './row-floor.js';
import { terminalCuts, chooseCuts, cutTransform, cutPins, cutReader } from './terminal-cuts.js';
import { powi } from './pow.js';
import { fig } from './plain-words.js';

const EPS = Number.EPSILON;
const OPTIONS = {
  terminal: 'right', maxSteps: null, step: null, maxDelta: 8, maxCorrection: 0.5, maxMiss: 2, foldTau: 0.1, initialStep: null, minStep: 1e-9,
  cosTurn: 0.9, cosChord: 0.85, maxCorrector: 12, maxRefine: 6, kBar: 10,
  stability: true, states: true, islands: true, islandRatio: 1e-8,
  rtol: 1e-11, atolRT: 1e-13, lawTol: 1e-12, stepTol: 1e-8, locateTol: 1e-10, maxLocate: 60,
  trace: null, // trace({ kind: 'reject', key, why, V, ds, B?, miss?, bent?, turn?, chord?, moved? }) on each refused trial
};

const refuse = (reason, extra = {}) => ({ ok: false, reason: `branch: ${reason}`, points: [], events: [], ...extra });

// The amount of one law at an evaluation, compensated, with its size.
function lawAmount(law, ws, two) {
  two[0] = 0; two[1] = 0;
  let size = 0;
  for (const { store, weight } of law.terms) {
    const a = store.rate ? ws.rate[store.index] : ws.amount[store.index]; // (a Gauss readback's channel: its rate)
    addTerm(two, weight, a, 0);
    size += Math.abs(weight * a);
  }
  return [two[0] + two[1], size];
}

// The corrector's certificate for a point fixed-drive Newton refused (or a fold's sample, which
// it isn't asked about): the identities against the bordered correction, Kirchhoff, the cuts and a slow part
// binding, the stretch and process identities inconclusive (beside a fold its critical mode, at
// λ → 0, leaves a reaction's rate a second-order residue that their floor, ∝ the rate's slope,
// no longer covers). Allowed only where Newton's refusal was its linear system's (singular, or
// not solvable) and the point is beside a fold by branch's own measures: |τ_p| below foldTau of
// the largest |τ_p| on the trace, or a fold near (foldAhead: the real mode heading for zero puts
// one within eight steps, or one was located within the last eight points; a slow mode makes fixed-drive Newton singular there long
// before τ_p falls: the switch at rate 1e-9 at 39 µV from its fold, τ_p 0.68 of its largest;
// the prediction counts only where |τ_p| also fell over that step).
// Any other refusal stays a refusal. → { reason } | { inconclusive? }
export function arclengthCertificate({ identities, fixedReason, tauP, tauRef, foldTau = 0.1, foldAhead = false, sample = false }) {
  if (!sample) {
    if (!/could not be solved|singular/.test(fixedReason ?? '')) return { reason: `not certified at fixed drive: ${fixedReason}` };
    if (!(Math.abs(tauP) < foldTau * tauRef) && !foldAhead) return { reason: `not certified at fixed drive (${fixedReason}), and not beside a fold (|dV/ds| ${Math.abs(tauP).toExponential(2)} of ${tauRef.toExponential(2)} on this trace, and none predicted ahead)` };
  }
  const bad = identities.kirchhoff ?? identities.cuts ?? identities.slow?.reason;
  if (bad) return { reason: fixedReason ? `not certified at fixed drive (${fixedReason}), nor by the corrector's identities: ${bad}` : `the corrector's identities: ${bad}` };
  return identities.stretches ? { inconclusive: identities.stretches } : {};
}

// (its refusals, warnings and throws in the definition's names: names.js)
export function branch(model, state, options) {
  try {
    // (the state's own drive variant: a terminal's kind travels with its state, carry.js)
    const at = atCall(model, state, {}, null);
    if (at.reason) return told(model?.spec, refuse(at.reason));
    return told(at.model?.spec, branchRun(at.model, at.state, options));
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

export const BRANCH_KEYS = new Set([...Object.keys(OPTIONS), 'to', 'budgetMs']);
// the wall clock, for budgetMs alone (never read without one)
const wallClock = () => globalThis.performance.now();
function branchRun(model, state, options = {}) {
  const unknown = optionsProblem('branch', options, BRANCH_KEYS);
  if (unknown) return refuse(unknown.slice('branch: '.length));
  const opts = { ...OPTIONS, ...options };
  if (opts.budgetMs !== undefined && !(typeof opts.budgetMs === 'number' && opts.budgetMs >= 0)) return refuse(`budgetMs is a wall-time budget in ms, a number ≥ 0 (Infinity for none), got ${opts.budgetMs}`);
  const budget = Number.isFinite(opts.budgetMs ?? Infinity) ? { ms: opts.budgetMs, start: wallClock() } : null;
  const L = model.layout, D = model.facts, { n } = L, nt = model.terminals.length, VT = model.VT;
  // --- the request
  const t = model.terminals.findIndex((term) => term.name === opts.terminal);
  if (t < 0) return refuse(`no terminal ${JSON.stringify(opts.terminal)} (this device has ${model.terminals.map((term) => term.name).join(', ')})`);
  // (a terminal nothing passes: its current is 0 at any drive, and its drive moves nothing)
  if (model.terminals.filter((term) => term.passes !== false).length === 1 && model.terminals[t].passes !== false) return refuse(`terminal ${opts.terminal} is the only one anything passes (every other sealed), so by charge conservation its current is 0 at any drive and its V a gauge: a branch along it moves nothing`);
  if (model.terminals[t].passes === false) return refuse(`terminal ${opts.terminal} passes nothing (no connected charged species, no capacitive or pinned plate), so its current is 0 at any drive and a branch along it moves nothing: follow a terminal that conducts`);
  // the parameter: the terminal's drive sample, a held voltage's V̂ (to in volts), a source's
  // behind its resistance likewise, a held current's I/F (to in A/m²); unit turns it back
  const kind = model.drive().terminalKinds[t], unit = kind === 'I' ? FARADAY : VT, unitName = kind === 'I' ? 'A/m²' : 'V';
  if (!(typeof opts.to === 'number' && Number.isFinite(opts.to))) return refuse(`to must be a finite ${kind === 'I' ? 'current (A/m²)' : 'voltage (V)'}`);
  for (const key of ['maxDelta', 'minStep', 'stepTol', 'locateTol']) if (!(opts[key] > 0 && opts[key] < Infinity)) return refuse(`${key} must be finite and > 0`);
  if (opts.step !== null && !(opts.step > 0)) return refuse('step must be > 0 (V), or null for a twentieth of the span');
  if (opts.maxSteps !== null && (!Number.isSafeInteger(opts.maxSteps) || opts.maxSteps < 1)) return refuse('maxSteps must be an integer ≥ 1, or null to follow the span over step');
  const lin = steadyLinearization(model, state, { stateRtol: opts.rtol, stateAtolRT: opts.atolRT });
  if (lin.reason) return refuse(lin.reason, { fault: { kind: 'unsteady' } });
  const drive = lin.drive;
  // (a state a budget stopped a branch at carries the trace's own state, state.branch: a call from it
  // along the same terminal to the same to continues that trace, from its start's drive, its tangent
  // and its step; any other call from it is a new trace)
  const cont = state.branch && state.branch.terminal === opts.terminal && state.branch.to === opts.to && state.branch.tau instanceof Float64Array && state.branch.tau.length === n ? state.branch : null;
  // (p0 the trace's starting drive, a continuation's its first call's; its own start is at its state's drive)
  const p0 = cont ? cont.p0 : state.driveSample[t], pTo = opts.to / unit;
  if (pTo === p0) return refuse('to is the starting voltage');
  const span = pTo - p0, direction = Math.sign(span);

  // --- the conserved amounts, held at the start's
  const amounts0 = stateFacts(L, D, lin.ws).amounts;
  let laws;
  try {
    laws = lawsOf(model, drive, amounts0, lin.ws.amount);
  } catch (error) {
    return refuse(`the conserved amounts can't take rows: ${error.message}`, { fault: error.fault ?? { kind: 'unsupported' } });
  }
  const two = new Float64Array(2);
  const targets = state.targets && state.targets.length === laws.length ? Float64Array.from(state.targets)
    : Float64Array.from(laws, (law) => lawAmount(law, lin.ws, two)[0]);
  const replaced = new Set(laws.map((law) => law.row));

  // --- the metric: RMS over the potentials (φ̂ and every level, thermal units), and the drive V̂
  const potential = Uint8Array.from(L.kind, (k) => (k === 'phi' || k === 'level' || k === 'V' ? 1 : 0));
  const potentials = [];
  for (let k = 0; k < n; k++) if (potential[k]) potentials.push(k);
  // (a current has no thermal scale of its own: its span counts as ten thermal units in the metric)
  const W = 1 / Math.max(1, potentials.length), WP = kind === 'I' ? powi(10 / Math.abs(pTo - p0), 2) : 1;
  const dot = (a, ap, b, bp) => {
    let s = 0;
    for (const k of potentials) s += a[k] * b[k];
    return W * s + WP * ap * bp;
  };

  // --- the bordered system: the solved rows (laws in place), each terminal's V̂ a border unknown
  // pinned by its own row except the driven one, whose row is the arclength condition
  // Σ W·τ_k·δx_k + τ_p·δV̂ = rhs (its coefficients bound per solve: a stencil per potential), then
  // each island's level (impedance's row transformation).
  const S = L.stencils;
  const withDrive = (f, d) => (d ? form([...f.slots, ...Array.from(d.slots, (j) => n + j)], [...f.weights, ...d.weights]) : f);
  const driveForm = (x) => (x.drive.length ? form(x.drive.map(([j]) => j), x.drive.map(([, w]) => w)) : null);
  const lawForms = laws.map((law) => law.terms.flatMap(({ store }) => store.inputs.map((x) => withDrive(x.form, driveForm(x)))));
  const lawLocal = laws.map((law, j) => law.local && lawForms[j].every((f) => f.slots.every((sl) => sl < n)));
  const coefJ = new Float64Array(S.J.length + S.JV.length);
  const lawCoefs = new Float64Array(laws.reduce((s, law) => s + law.terms.reduce((q, { store }) => q + store.inputs.length, 0), 0));
  const plans = new Map();
  // (a current- or resistance-driven terminal's row read at a cut, as steady's: terminal-cuts.js;
  // its cut chosen at the first plan, from the start's state)
  const cutTerminals = terminalCuts(model, replaced), readCut = cutReader(model);
  let cutAt = null;
  function planFor(islands) {
    const key = islands.map(({ pin, rows }) => pin + '/' + rows.join(',')).join(';');
    if (plans.has(key)) return plans.get(key);
    const cuts = chooseCuts(model, cutTerminals, ws, n + nt + islands.length);
    cutAt ??= cuts.map((cut) => cut.at);
    const nb = nt + islands.length + cuts.length;
    const { transform: islandT, pins: islandPins } = islandBorder(n, nt, islands), cutT = cutTransform(cuts);
    const transform = (sc) => islandT(cutT(sc));
    const J = [...S.J.map((st) => ({ scatter: transform(st.scatter), form: withDrive(st.form, st.drive) })),
      ...S.JV.map((st) => ({ scatter: transform(st.scatter), form: withDrive(form([], []), st.drive) }))];
    const fixed = [];
    for (let j = 0; j < nt; j++) if (j !== t) fixed.push({ scatter: form([n + j], [1]), form: form([n + j], [1]) });
    fixed.push(...islandPins, ...cutPins(cuts));
    const arcStart = fixed.length;
    for (const k of potentials) fixed.push({ scatter: form([n + t], [1]), form: form([k], [1]) });
    fixed.push({ scatter: form([n + t], [1]), form: form([n + t], [1]) });
    const plan = compileOperator({
      sizes: L.sizes, border: L.border + nb, J, M: [], fixed,
      laws: laws.map((law, j) => ({ row: law.row, local: lawLocal[j], forms: lawForms[j] })),
    });
    const fixedCoef = new Float64Array(fixed.length).fill(1);
    const member = new Map();
    islands.forEach((isl, i) => { for (const r of isl.rows) member.set(r, i); });
    // each cut row's sensitivity: its transformed stencils' (the pack's floor)
    const cutSlopes = cuts.map(() => []);
    J.forEach(({ scatter }, j) => scatter.slots.forEach((r, k) => {
      const i = cuts.findIndex((cut) => cut.row === r);
      if (i >= 0 && j < S.J.length) cutSlopes[i].push([j, Math.abs(scatter.weights[k]) * S.normJ[j]]);
    }));
    const entry = {
      plan, islands, cuts, cutSlopes, nb, arcStart, fixedCoef, member, pinned: new Set([...islands.map((isl) => isl.pin), ...cuts.map((cut) => cut.ts)]),
      rhs: new Float64Array(plan.size), x: new Float64Array(plan.size), lo: new Float64Array(plan.size), simplified: new Float64Array(plan.size),
      balance: new Float64Array(n + nb), lawRhs: new Float64Array(laws.length), atol: new Float64Array(plan.size),
    };
    plans.set(key, entry);
    return entry;
  }

  // --- one evaluation: residuals, slopes and the plan for its islands
  const ws = workspace(model), Vhat = Float64Array.from(state.driveSample);
  const rowLimit = new Float64Array(n);
  let atU, atULo; // (the state at() evaluated: a multiplier's rate is its slot)
  function at(u, uLo, p, plan = true) {
    atU = u; atULo = uLo;
    Vhat[t] = p;
    evaluate(model, u, uLo, Vhat, ws);
    for (let j = 0; j < S.J.length; j++) coefJ[j] = ws.coefJ[j];
    for (let j = 0; j < S.JV.length; j++) coefJ[S.J.length + j] = ws.coefJV[j];
    let q = 0;
    for (const law of laws) for (const { store, weight } of law.terms) for (let j = 0; j < store.inputs.length; j++) lawCoefs[q++] = weight * ws.slopes[store.offset + j];
    floors(L, ws, opts, rowLimit);
    if (!plan) return null;
    const islands = opts.islands ? islandsOf(L, ws, replaced, opts.islandRatio) : [];
    return planFor(islands);
  }
  function finite() {
    for (const v of ws.F) if (!Number.isFinite(v)) return false;
    for (const v of ws.coefJ) if (!Number.isFinite(v)) return false;
    for (const v of ws.amount) if (!Number.isFinite(v)) return false;
    return true;
  }
  // rows within Newton's floors, laws within lawTol; the law residuals into out
  function rowsPass(lawOut) {
    let ok = true, worst = 0;
    for (let r = 0; r < n; r++) {
      if (replaced.has(r)) continue;
      const ratio = Math.abs(ws.F[r]) / (rowLimit[r] || Number.MIN_VALUE);
      if (!(ratio <= 1)) ok = false;
      if (ratio > worst || !Number.isFinite(ratio)) worst = ratio;
    }
    laws.forEach((law, j) => {
      const [amount, size] = lawAmount(law, ws, two);
      lawOut[j] = targets[j] - amount;
      const ratio = Math.abs(lawOut[j]) / (opts.lawTol * Math.max(size, Math.abs(targets[j])) || Number.MIN_VALUE);
      if (!(ratio <= 1)) ok = false;
      if (ratio > worst) worst = ratio;
    });
    return { ok, worst };
  }
  // the right-hand side: −F on the transformed rows, the terminals' pins 0, the arclength row's
  // residual given, each island's row −Σ F over its rows (its pinned row 0)
  // (residual false: the tangent's, every row's residual zero)
  function pack(entry, arcResidual, lawRes, residual = true) {
    const { balance, member, pinned, islands, cuts } = entry;
    balance.fill(0);
    for (let r = 0; r < n; r++) {
      const i = member.get(r);
      if (i !== undefined) balance[n + nt + i] -= ws.F[r];
      if (!pinned.has(r)) balance[r] = -ws.F[r];
    }
    // a cut row: −(the charge its weighted channels carry), from their rates, compensated
    cuts.forEach((cut, i) => {
      two[0] = two[1] = 0;
      let gross = 0, slope = 0;
      if (residual) for (const [c, w] of cut.channels) { const r = c.slot >= 0 ? atU[c.slot] : ws.rate[c.index]; addTerm(two, -w, r, c.slot >= 0 ? atULo[c.slot] : 0); gross += Math.abs(w * r); }
      balance[cut.row] = two[0] + two[1];
      for (const [j, w] of entry.cutSlopes[i]) slope += w * Math.abs(coefJ[j]);
      cut.floor = rowFloor(gross, slope, opts.rtol, opts.atolRT) || Number.MIN_VALUE;
      cut.slope = slope;
    });
    balance[n + t] = arcResidual;
    entry.lawRhs.set(lawRes);
    entry.plan.packRhs(balance, entry.lawRhs, entry.rhs);
    // each row's floor (the solve's atol)
    const { atol } = entry;
    atol.fill(0);
    for (let r = 0; r < n; r++) atol[r] = replaced.has(r) ? opts.atolRT : rowLimit[r];
    for (const r of pinned) atol[r] = EPS;
    for (let j = 0; j < nt; j++) atol[n + j] = EPS;
    islands.forEach((isl, i) => { let s = 0; for (const r of isl.rows) s += rowLimit[r]; atol[n + nt + i] = s; });
    for (const cut of cuts) atol[cut.row] = cut.floor;
    let y = n + entry.nb;
    laws.forEach((law, j) => { atol[lawLocal[j] ? law.row : y++] = opts.lawTol * Math.abs(targets[j]); });
  }
  function bind(entry, tau, tauP) {
    const { fixedCoef, arcStart } = entry;
    potentials.forEach((k, j) => { fixedCoef[arcStart + j] = W * tau[k]; });
    fixedCoef[arcStart + potentials.length] = WP * tauP;
    return () => entry.plan.bind({ J: coefJ, laws: lawCoefs, fixed: fixedCoef, a: 1, b: 0 });
  }
  let sinceFold = Infinity; // (accepted points since the last located fold)
  let tauScale = 1; // (the largest |τ_p| on the trace so far: what 'beside a fold' is measured against)
  const diagnostics = { corrector: 0, factorizations: 0, solves: 0, stability: 0, rejected: {}, certifications: 0, refinements: 0 };
  const reject = (why) => { diagnostics.rejected[why] = (diagnostics.rejected[why] ?? 0) + 1; };
  function factor(entry, tau, tauP, probe) {
    try {
      const op = factorPencil(bind(entry, tau, tauP), { probe, maxExchanges: 4 });
      diagnostics.factorizations++;
      return op;
    } catch (error) {
      return error.message;
    }
  }
  function solve(op, entry, out, lo, tight) {
    diagnostics.solves++;
    let report;
    for (const rtol of tight ? [1e-13, 1e-10] : [1e-12, 1e-8]) {
      try {
        report = op.solve(entry.rhs, out, { rtol, atol: entry.atol, xtol: tight ? 1e-12 : Infinity, ...(lo && { lo }) });
      } catch (error) {
        return error.message;
      }
      if (report.ok) return null;
    }
    return `the bordered solve did not converge (${report.reason} after ${report.steps} steps, backward ${report.backward.toExponential(2)})`;
  }
  const norm = (v, vp) => {
    let big = Math.abs(vp);
    for (const k of potentials) big = Math.max(big, Math.abs(v[k]));
    return big;
  };

  // --- the corrector: Newton on F = 0, the laws, and the arclength row Σ W·τ_k·(x_k − x̂_k) +
  // τ_p·(p − p̂) = 0 (x̂, p̂ the predictor; differences in difference form). From (u, uLo, p).
  // Converged as Newton's own test: every row at its floor, the laws, and the correction below
  // stepTol thermal units in every potential and in V̂. Returns { u, uLo, p, iterations } or a reason.
  // (its trial state and law residuals: the trace's, made once; correct() is never re-entered. The
  // state it returns is its own, made by correctorState)
  const tu = new Float64Array(n), tuLo = new Float64Array(n), lawRes = new Float64Array(laws.length);
  const correctorState = (u0, uLo0) => [Float64Array.from(u0), Float64Array.from(uLo0)];
  function correct(u0, uLo0, pStart, tau, tauP, base, sigma, polish = true) {
    const [u, uLo] = correctorState(u0, uLo0);
    let p = pStart;
    // the arclength residual at (u, uLo, p): Σ W τ_k ((u−uB) + (uLo−uBLo) − σ τ_k) + τ_p (p − pB − σ τ_p)
    const arc = () => {
      let s = 0;
      for (const k of potentials) s += tau[k] * ((u[k] - base.u[k]) + (uLo[k] - base.uLo[k]) - sigma * tau[k]);
      return W * s + WP * tauP * ((p - base.p) - sigma * tauP);
    };
    for (let it = 0; it < opts.maxCorrector; it++) {
      diagnostics.corrector++;
      let entry = at(u, uLo, p);
      if (!finite()) return { reason: overflowReason(model, u, uLo, Vhat, 'a rate or an amount overflows') };
      const pass = rowsPass(lawRes);
      pack(entry, -arc(), lawRes);
      const op = factor(entry, tau, tauP, 'report');
      if (typeof op === 'string') return { reason: `the bordered factor was refused: ${op}` };
      const why = solve(op, entry, entry.x, null, false);
      if (why) return { reason: why };
      const delta = entry.x, size = norm(delta, delta[n + t]);
      if (pass.ok && size <= opts.stepTol) {
        // the polish: the correction in hand, kept where the rows still pass (not for the
        // certificate's second pass, which judges the state it was given)
        if (polish) {
          tu.set(u); tuLo.set(uLo);
          addToState(tu, tuLo, delta.subarray(0, n), 1);
          const pp = p + delta[n + t];
          at(tu, tuLo, pp);
          if (finite() && rowsPass(lawRes).ok) { u.set(tu); uLo.set(tuLo); p = pp; }
        }
        // steady.js's identities at the point, against this last correction: what certifies a
        // point where the fixed-drive Jacobian is singular (beside or at a fold)
        at(u, uLo, p, false);
        const last = (entry.lastDelta ??= new Float64Array(n)); // (the plan's buffer)
        last.set(delta.subarray(0, n));
        const identities = identitiesAt(model, u, ws, last, { rtol: opts.rtol, atolRT: opts.atolRT, lawTol: opts.lawTol, stepTol: opts.stepTol }, drive, laws);
        return { u, uLo, p, iterations: it, identities };
      }
      // damped: no potential moves more than maxStep thermal units, then Deuflhard's test
      let lambda = Math.min(1, 10 / size), accepted = false;
      const d = (entry.step ??= new Float64Array(delta.length)), factored = entry; // (the step in hand, the plan's buffer)
      d.set(delta);
      for (let tries = 0; tries < 6; tries++, lambda /= 2) {
        tu.set(u); tuLo.set(uLo);
        addToState(tu, tuLo, d.subarray(0, n), lambda);
        const pp = p + lambda * d[n + t];
        at(tu, tuLo, pp, false);
        if (!finite()) continue;
        const tp = rowsPass(lawRes);
        if (tp.ok) { accepted = true; u.set(tu); uLo.set(tuLo); p = pp; break; }
        // the simplified correction with the factor in hand (bind snapshots its coefficients, and
        // the trial's evaluation rebinds nothing)
        // the arclength residual at the trial
        const arcTrial = (() => {
          let s = 0;
          for (const k of potentials) s += tau[k] * ((tu[k] - base.u[k]) + (tuLo[k] - base.uLo[k]) - sigma * tau[k]);
          return W * s + WP * tauP * ((pp - base.p) - sigma * tauP);
        })();
        pack(factored, -arcTrial, lawRes);
        let theta = Infinity;
        try {
          const rep = op.solve(factored.rhs, factored.simplified, { rtol: 1e-8, atol: factored.atol, xtol: Infinity });
          if (rep.ok) theta = norm(factored.simplified, factored.simplified[n + t]) / size;
        } catch (error) {
          theta = Infinity;
        }
        if (theta <= 1 - lambda / 4) { accepted = true; u.set(tu); uLo.set(tuLo); p = pp; break; }
      }
      if (!accepted) return { reason: `the corrector found no damped step that shrinks the correction (iteration ${it})` };
    }
    return { reason: `the corrector did not converge in ${opts.maxCorrector} iterations` };
  }

  // --- certification at fixed drive: Newton's own test and identities (steady.js), from here
  const controlsAt = (p) => model.controlsOf(Float64Array.from(state.driveSample, (v, j) => (j === t ? p : v)));
  // (bound: the errorBound the point carries where newton's own finish doesn't bound it, as at a
  // corrected point on an island device, whose newton is one correction on plain rows: the
  // corrector's, or the start's own. A landing, newton from an interpolated guess, has none, and
  // takes solve's refinement instead: steady.js's bounded)
  function certify(u, uLo, p, bound) {
    diagnostics.certifications++;
    const c = controlsAt(p), o = { rtol: opts.rtol, atolRT: opts.atolRT, lawTol: opts.lawTol, stepTol: opts.stepTol };
    let r = newton(model, { u, uLo, targets, time: state.time, recipe: state.recipe }, c, o);
    const slow = r.ok && r.diagnostics.slowOff !== undefined; // (a part the corrector's bound is blind to as well: steady.js)
    if (r.ok && (bound === undefined || slow)) r = bounded(model, r, c, o);
    if (!r.ok) return { reason: r.reason };
    return { state: r.state.errorBound || bound === undefined || slow ? r.state : { ...r.state, errorBound: bound }, iterations: r.diagnostics.iterations };
  }

  // --- the tangent at a point: the bordered solve with the previous tangent as the border's row
  // (or e_p, the drive alone, at the start): [J J_p; τᵀW] [v; v_p] = [0; 1], normalised in the
  // metric and oriented along τ. Also each terminal's current along it (A/m² per unit arclength).
  function tangentAt(u, uLo, p, tau, tauP) {
    const entry = at(u, uLo, p);
    const lawZero = new Float64Array(laws.length);
    // (pack with F replaced by zero: the tangent's right-hand side is the arclength row's 1 alone)
    const keep = Float64Array.from(ws.F);
    ws.F.fill(0);
    pack(entry, 1, lawZero, false);
    ws.F.set(keep);
    // each row's floor: what the pair iterate resolves, 64ε² of its sensitivity to the potentials
    // per unit of the tangent (impedance's), not Newton's residual floor, which leaves a majority
    // level's difference across a contact unresolved (the current it carries is 1e-6 of what
    // flows each way there)
    {
      const { atol } = entry;
      for (let r = 0; r < n; r++) atol[r] = pairResolution * Math.max(ws.rowJ[r], Number.MIN_VALUE);
      // (a row fed by a velocity alone, its sensitivity to the levels ∝ v: the velocity's resolution by
      // the rows that read it, row-floor.js)
      lendFlow(L, ws, atol, atol);
      entry.islands.forEach((isl, i) => { let q = 0; for (const r of isl.rows) q += ws.rowJ[r]; atol[n + nt + i] = pairResolution * q; });
      for (const cut of entry.cuts) atol[cut.row] = pairResolution * Math.max(cut.slope, Number.MIN_VALUE);
      let y = n + entry.nb, c = 0;
      laws.forEach((law, j) => {
        let sens = 0;
        for (const { store } of law.terms) for (let k = 0; k < store.inputs.length; k++) sens += Math.abs(lawCoefs[c++]);
        atol[lawLocal[j] ? law.row : y++] = pairResolution * sens;
      });
    }
    let op = factor(entry, tau, tauP, true);
    let singular = false;
    if (typeof op === 'string') {
      op = factor(entry, tau, tauP, 'report');
      singular = true;
      if (typeof op === 'string') return { reason: `the tangent's factor was refused: ${op}` };
    }
    let why = solve(op, entry, entry.x, entry.lo, true);
    // (a factor whose exchanges leave the refined solve stalled: with face multipliers, the other exchange
    // budgets; a 1e17 diode at −1.574 V on a coarse grid stalls at the default budget with backward error 1
    // and solves at 8. With the faces' ties shared no tangent is known to stall)
    for (const budget of model.ties === 'multipliers' ? [1, 8, 16] : []) {
      if (!why) break;
      ladders.tangentRetry++;
      try { op = bind(entry, tau, tauP)().factor({ probe: !singular, maxExchanges: budget }); diagnostics.factorizations++; countFactor(op); } catch (error) { continue; }
      why = solve(op, entry, entry.x, entry.lo, true);
    }
    if (why) return { reason: `the tangent's solve: ${why}` };
    const x = entry.x, xl = entry.lo;
    // each terminal's current along the solved direction, from the solve's (hi, lo) pair: F·Σ gauge·δR at its
    // held boxes, δR from the readback stencils with their drive parts (δV̂ the driven terminal's, 0
    // elsewhere), each form contracted from both words (a majority level's difference across an ohmic
    // contact's first segment is a tiny difference of two entries near 1: from doubles, a diode's dI/dV at
    // small bias would be half a percent off impedance's Y(0))
    const dI = new Float64Array(nt), acc = new Float64Array(2);
    const dR = new Float64Array(L.readbacks.length), dRlo = new Float64Array(L.readbacks.length);
    for (const [list, coef] of [[S.Jr, ws.coefJr], [S.JrV, ws.coefJrV]]) {
      list.forEach((st, j) => {
        acc[0] = acc[1] = 0;
        if (st.form) for (let q = 0; q < st.form.slots.length; q++) addTerm(acc, st.form.weights[q], x[st.form.slots[q]], xl[st.form.slots[q]]);
        if (st.drive) for (let q = 0; q < st.drive.slots.length; q++) if (st.drive.slots[q] === t) addTerm(acc, st.drive.weights[q], x[n + t], xl[n + t]);
        const val = coef[j] * (acc[0] + acc[1]);
        for (let q = 0; q < st.scatter.slots.length; q++) {
          const h = st.scatter.slots[q];
          two[0] = dR[h]; two[1] = dRlo[h];
          addTerm(two, st.scatter.weights[q], val, 0);
          dR[h] = two[0]; dRlo[h] = two[1];
        }
      });
    }
    L.readbacks.forEach((rb, h) => { if (rb.kind === 'supply' && rb.gauge !== 0) dI[rb.terminal] += FARADAY * rb.gauge * (dR[h] + dRlo[h]); });
    // the unit tangent: normalised in the metric, oriented along τ
    const v = new Float64Array(n);
    for (let k = 0; k < n; k++) v[k] = x[k] + xl[k];
    let vp = x[n + t] + xl[n + t];
    const size = Math.sqrt(dot(v, vp, v, vp));
    if (!(size > 0 && Number.isFinite(size))) return { reason: 'the tangent vanishes or overflows' };
    const scale = (dot(v, vp, tau, tauP) < 0 ? -1 : 1) / size;
    for (let k = 0; k < n; k++) v[k] *= scale;
    vp *= scale;
    for (let j = 0; j < nt; j++) dI[j] *= scale;
    return { v, vp, dI, singular, islands: entry.islands.length };
  }

  // --- stability marks: the count of growing modes, decided by each mode's whole uncertainty
  // (iteration, entries and the state's tolerance): growing above kBar of it, decaying below −kBar
  // of it; null (undecided) when a returned mode is inside its bar, when the last returned mode
  // grows (the count may go on), or when stability refuses.
  const stabilityOptions = opts.stability === true ? {} : opts.stability || null;
  function mark(st) {
    if (!stabilityOptions) return null;
    diagnostics.stability++;
    let r;
    try {
      r = stabilityAt(model, st, stabilityOptions);
    } catch (error) {
      return { ok: false, growing: null, reason: error.message, modes: [] };
    }
    const modes = r.modes.map((m) => ({ re: m.lambda.re, im: m.lambda.im, error: m.error, uncertainty: m.uncertainty }));
    let real = 0, pairs = 0, undecided = null;
    for (const m of modes) {
      const bar = opts.kBar * (m.uncertainty ? m.uncertainty.iteration + m.uncertainty.entries + m.uncertainty.state : m.error);
      if (m.re > bar) { if (m.im === 0) real++; else pairs++; }
      else if (!(m.re < -bar)) undecided = `a mode at ${m.re.toExponential(3)} s⁻¹ is within ${opts.kBar} bars (${bar.toExponential(2)}) of zero`;
    }
    // (a shift whose factor or search failed: the shift at 0 fails at a fold, its zero mode the
    // reason, and the modes left can be every other one; such a call decides nothing here)
    const lost = r.window?.disks?.find((d) => d.reason);
    const modesResolved = r.ok && r.window?.modesResolved !== false;
    if (!modesResolved) undecided = r.ok ? r.window.modeReason : r.reason;
    else if (lost) undecided = `the shift at ${JSON.stringify(lost.shift)} s⁻¹ failed: ${lost.reason}`;
    else if (modes.length && modes.at(-1).re > 0) undecided = 'every returned mode grows: the count may go on';
    else if (!modes.length) undecided = 'no finite mode returned';
    else if (r.verdict !== 'undecided' && (r.diagnostics?.nyquist?.unstable ?? real + pairs) !== real + pairs) undecided = `${r.diagnostics.nyquist.unstable} modes grow by the count at a driven terminal, and the list has ${real + pairs} of them`;
    // (a count decided here whose verdict stability() left undecided keeps stability's reason: what it
    // tried and why each failed; without it bistable's page drew its outer branches grey unsaid)
    return { ok: modesResolved, verdict: r.verdict, growing: undecided ? null : real + pairs, ...(!undecided && { real, pairs }), ...(undecided ? { reason: undecided } : r.verdict === 'undecided' && r.reason && { reason: r.reason }), modes };
  }

  // --- a point: certified state, tangent, currents, mark
  function makePoint(cert, tau, tauP) {
    const s = cert.state, p = s.driveSample[t];
    const tan = tangentAt(s.u, s.uLo, p, tau, tauP);
    if (tan.reason) return { reason: tan.reason };
    at(s.u, s.uLo, p);
    const current = new Float64Array(nt);
    for (const rb of L.readbacks) if (rb.kind === 'supply' && rb.gauge !== 0) current[rb.terminal] += FARADAY * rb.gauge * ws.R[rb.index - n];
    // each terminal's V: its unknown's where a current or a resistance drives it, else the drive's
    const Vof = (j) => (L.terminalSlot[j] >= 0 ? s.u[L.terminalSlot[j]] + s.uLo[L.terminalSlot[j]] : (j === t ? p : state.driveSample[j])) * VT;
    // a driven terminal's current: its source's, exact (readout.js), the other's minus it; else, with
    // two terminals at the ends, read at the cut of least conductance (terminal-cuts.js cutReader):
    // at a contact box a located fold's corrector-certified state read 1% off at breakover
    if (L.terminalSlot[t] >= 0 && nt === 2) {
      current[t] = kind === 'I' ? p * FARADAY : (p * VT - Vof(t)) / model.terminals[t].R;
      current[1 - t] = -current[t];
    } else if (readCut) {
      current[0] = readCut(ws, s.u, s.uLo);
      current[1] = -current[0];
    }
    // (dV/ds and dI/dV per volt of the drive: a held voltage's, a source's behind its resistance, as
    // impedance's Y; at a held current per volt the terminal's own V moves)
    const dVds = (kind === 'I' ? tan.v[L.terminalSlot[t]] : tan.vp) * VT;
    return {
      V: Vof(t), p, ...(kind === 'I' && { I: p * FARADAY }), ...(kind === 'R' && { source: p * VT }), u: s.u, uLo: s.uLo, state: s, tau: tan.v, tauP: tan.vp,
      terminals: Object.fromEntries(model.terminals.map((term, j) => [term.name, { V: Vof(j), current: current[j] }])),
      dVds, dIds: Object.fromEntries(model.terminals.map((term, j) => [term.name, tan.dI[j]])),
      dIdV: Object.fromEntries(model.terminals.map((term, j) => [term.name, tan.dI[j] / dVds])),
      singular: tan.singular,
    };
  }
  // the public record of a point (owned buffers; the state only when asked)
  const publish = (P) => ({
    V: P.V, I: P.terminals[opts.terminal].current, ...(P.source !== undefined && { source: P.source }), terminals: P.terminals, dVds: P.dVds, dIds: P.dIds, dIdV: P.dIdV, stability: P.mark, growing: P.mark ? P.mark.growing : null,
    corrector: P.corrector, certified: P.state.certified ?? 'fixed drive', ...(P.fixedReason && { fixedReason: P.fixedReason }), ...(P.inconclusive && { inconclusive: P.inconclusive }),
    ...(opts.states && { state: P.state }),
  });

  // --- the start
  const cert0 = certify(Float64Array.from(state.u), Float64Array.from(state.uLo), state.driveSample[t], state.errorBound);
  if (cert0.reason) return refuse(`the start isn't certified steady at its drive: ${cert0.reason}`, { fault: { kind: 'unsteady' } });
  // (a continuation's start, certified at fixed drive by the call that took it and again here, is kept
  // as it was: Newton's polish of it moved the rest of a chain by ~stepTol, 1.6e-11 V on the switch)
  if (cont) cert0.state = state;
  const eP = new Float64Array(n);
  let A = makePoint(cert0, eP, direction);
  if (A.reason) return refuse(`the start's tangent: ${A.reason}`, { fault: { kind: 'stuck' } });
  // (the drive's component as the arclength weighs it, √WP·|τ_P|: raw, in I/F through a small cross-section,
  // it would be under 1e-12 everywhere, and a sphere at 1e-12 A refused as at a fold)
  // (said by what the tangent shows: dI/dV from it. At a current held near a diode's reverse saturation,
  // dI/dV = J_s/V_T is tiny, not zero, and "at a fold" would teach a turning point where the curve only runs
  // steeply in V: branch.test's diode to −1e8 A/m²)
  if (!(Math.abs(A.tauP) * Math.sqrt(WP) > 1e-12)) {
    const g = A.dIdV[opts.terminal], unit = model.spec.geometry.type === 'planar' ? 'A/(m²·V)' : 'A/V';
    const slope = Number.isFinite(g) ? `dI/dV ${Number(g.toPrecision(3))} ${unit} there` : 'dI/dV there unresolved';
    return refuse(`the start's tangent has no drive component it can resolve (its weighted part under 1e-12, ${slope}): the I–V curve is ${kind === 'I' ? 'nearly vertical in V there, each step in current moving V by more than the trace resolves (a current held near a saturation current: past it no steady state passes), or at a fold, where it turns back' : 'at a fold there, where it turns back, or flat in the drive'}. ${kind === 'I' ? `Trace it in the voltage instead (branch from a state held at a voltage), which resolves it there` : 'Start the trace a little away from it'}`, { fault: { kind: 'stuck', steep: kind === 'I' } });
  }
  if (cont) {
    // (the tangent the stopped trace carried, exactly: the next predictor is the one it would have taken)
    A.tau = Float64Array.from(cont.tau); A.tauP = cont.tauP;
    if (cont.foldAhead !== undefined) A.foldAhead = cont.foldAhead;
  } else if (Math.sign(A.tauP) !== direction) { for (let k = 0; k < n; k++) A.tau[k] = -A.tau[k]; A.tauP = -A.tauP; A.dVds = -A.dVds; for (const k in A.dIds) A.dIds[k] = -A.dIds[k]; }
  // (and its mark, as the call that took it read it: the step controllers read its modes, and a mark
  // read again in another call differed in its last bits, 2.5e-13 V on the switch past its fold)
  A.mark = cont?.mark !== undefined ? cont.mark : mark(A.state);
  A.corrector = 0;
  tauScale = cont ? cont.tauScale : Math.abs(A.tauP);
  if (cont) sinceFold = cont.sinceFold;
  const points = [A], events = [];
  const result = { ok: true, terminal: opts.terminal, points: null, events, end: null, diagnostics };

  // The point at arclength σ along base's tangent, from a starting guess (u, uLo, p). Certified
  // at fixed drive by Newton (fixed: true), or, for a fold's samples, where the fixed-drive
  // Jacobian is singular, by the corrector's own test: every row at Newton's floor, the laws, and
  // the bordered correction below stepTol (its state then says certified: 'arclength').
  function pointOn(base, sigma, guess, fixed = true) {
    const c = correct(guess.u, guess.uLo, guess.p, base.tau, base.tauP, base, sigma);
    if (c.reason) return { reason: c.reason };
    let cert = fixed ? certify(c.u, c.uLo, c.p, BOUND * opts.stepTol) : null, fixedReason = null;
    if (cert && cert.reason) { fixedReason = cert.reason; cert = null; }
    if (cert) {
      const P = makePoint(cert, base.tau, base.tauP);
      if (P.reason) return P;
      P.corrector = c.iterations;
      P.corrected = c;
      return P;
    }
    // the corrector's own certificate, for a fold's samples, or where fixed-drive Newton refused
    // on its singular linear system beside a fold (arclengthCertificate): its test passed again at
    // the very state published (a pass that takes no step: the bordered correction there below
    // stepTol, on a system that is regular at the fold, bounds the distance to the branch)
    {
      const again = correct(c.u, c.uLo, c.p, base.tau, base.tauP, base, sigma, false); // (unpolished: its test and identities at the published state)
      if (again.reason || again.iterations > 0) return { reason: `the corrector's certificate: a second pass at the point ${again.reason ? `failed: ${again.reason}` : `moved it (${again.iterations} iterations)`}` };
      c.identities = again.identities;
    }
    const st = { modelKey: model.key, u: c.u, uLo: c.uLo, targets: Float64Array.from(targets), ...(state.recipe && { recipe: state.recipe }), status: 'steady', certified: 'arclength', ...(!c.identities.slow?.blurred && { errorBound: BOUND * opts.stepTol }), driveSample: Float64Array.from(state.driveSample).fill(c.p, t, t + 1), controls: controlsAt(c.p) };
    const P = makePoint({ state: st }, base.tau, base.tauP);
    if (P.reason) return P;
    const verdict = arclengthCertificate({ identities: c.identities, fixedReason, tauP: P.tauP, tauRef: tauScale, foldTau: opts.foldTau, foldAhead: (base.foldAhead !== undefined && base.foldAhead < 8 * sigma) || sinceFold < 8, sample: !fixed });
    if (verdict.reason) return { reason: verdict.reason };
    P.corrector = c.iterations;
    P.corrected = c;
    if (fixedReason) { P.fixedReason = fixedReason; diagnostics.arclengthPoints = (diagnostics.arclengthPoints ?? 0) + 1; }
    if (verdict.inconclusive) { P.inconclusive = verdict.inconclusive; diagnostics.inconclusive = (diagnostics.inconclusive ?? 0) + 1; }
    return P;
  }
  const predictor = (base, sigma) => {
    const u = Float64Array.from(base.u), uLo = Float64Array.from(base.uLo);
    addToState(u, uLo, base.tau, sigma);
    return { u, uLo, p: base.p + sigma * base.tauP };
  };
  // a guess between two points: linear in the fraction θ
  const between = (P, Q, theta) => {
    const u = new Float64Array(n), uLo = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      two[0] = P.u[k]; two[1] = P.uLo[k];
      addTerm(two, theta, (Q.u[k] - P.u[k]) + (Q.uLo[k] - P.uLo[k]), 0);
      u[k] = two[0] + two[1]; uLo[k] = two[1] - (u[k] - two[0]);
    }
    return { u, uLo, p: P.p + theta * (Q.p - P.p) };
  };
  // the chord from P to Q in the metric, and its length
  function chord(P, Q) {
    const c = new Float64Array(n);
    for (let k = 0; k < n; k++) c[k] = (Q.u[k] - P.u[k]) + (Q.uLo[k] - P.uLo[k]);
    const cp = Q.p - P.p, len = Math.sqrt(dot(c, cp, c, cp));
    return { c, cp, len };
  }
  // Hermite's cubic p(θ) through P and Q with end slopes len·τ_p: the number of sign changes of
  // p' inside (0, 1). More than the ends show (one where τ_p's sign differs, else none) is two
  // folds hidden in the step.
  function hiddenTurns(P, Q, len) {
    const mA = len * P.tauP, mB = len * Q.tauP, pA = P.p, pB = Q.p;
    const a = 6 * pA + 3 * mA - 6 * pB + 3 * mB, b = -6 * pA - 4 * mA + 6 * pB - 2 * mB, c = mA;
    const roots = [];
    if (Math.abs(a) <= 1e-14 * (Math.abs(b) + Math.abs(c))) { if (b !== 0) roots.push(-c / b); }
    else {
      const disc = b * b - 4 * a * c;
      if (disc > 0) { const s = Math.sqrt(disc), q = -0.5 * (b + (b < 0 ? -s : s)); roots.push(q / a); if (q !== 0) roots.push(c / q); }
    }
    return roots.filter((r) => r > 1e-9 && r < 1 - 1e-9).length;
  }

  // --- locating an event on the arc from base (σ in (0, σB)): Illinois' false position on a
  // scalar g(σ) (τ_p for a fold, a complex pair's real part for a Hopf), each sample a point on
  // the arc, its corrector started from the bracket's interpolation. Stops at |g| ≤ tol or a
  // bracket of 1e-12 of the step.
  function locate(base, B, sigmaB, g, gA, gB, tol, fixed) {
    let lo = { s: 0, g: gA, P: base }, hi = { s: sigmaB, g: gB, P: B }, side = 0, best = null;
    for (let it = 0; it < opts.maxLocate; it++) {
      let s = (lo.s * hi.g - hi.s * lo.g) / (hi.g - lo.g);
      if (!(s > lo.s && s < hi.s)) s = 0.5 * (lo.s + hi.s);
      const P = pointOn(base, s, between(lo.P, hi.P, (s - lo.s) / (hi.s - lo.s)), fixed);
      if (P.reason) return { located: false, note: P.reason, best };
      const value = g(P);
      if (value === null) return { located: false, note: 'a sample\'s mark has no such pair', best };
      best = { s, P, g: value, iterations: it + 1 };
      if (Math.abs(value) <= tol(P) || hi.s - lo.s <= 1e-12 * sigmaB) return { located: true, ...best };
      if (Math.sign(value) === Math.sign(lo.g)) {
        lo = { s, g: value, P };
        if (side === -1) hi.g /= 2;
        side = -1;
      } else {
        hi = { s, g: value, P };
        if (side === 1) lo.g /= 2;
        side = 1;
      }
    }
    return { located: false, note: `not located in ${opts.maxLocate} samples`, best };
  }
  // the complex pairs of a mark (their im > 0 members), and their matching across a step
  const pairs = (mk) => (mk ? mk.modes.filter((m) => m.im > opts.kBar * m.error) : []);
  const barOf = (m) => opts.kBar * (m.uncertainty ? m.uncertainty.iteration + m.uncertainty.entries + m.uncertainty.state : m.error);
  function crossings(mA, mB) {
    const out = [], used = new Set(), listB = pairs(mB);
    for (const a of pairs(mA)) {
      let best = -1, dist = Infinity;
      listB.forEach((b, j) => {
        if (used.has(j)) return;
        const d = Math.hypot(a.re - b.re, a.im - b.im);
        if (d < dist) { dist = d; best = j; }
      });
      if (best < 0) continue;
      used.add(best);
      const b = listB[best];
      out.push({ a, b, crosses: (a.re > barOf(a) && b.re < -barOf(b)) || (a.re < -barOf(a) && b.re > barOf(b)), sameSide: Math.sign(a.re) === Math.sign(b.re) });
    }
    return out;
  }
  // the real mode nearest zero in a mark
  const critical = (mk) => {
    if (!mk) return null;
    let best = null;
    for (const m of mk.modes) if (m.im === 0 && (!best || Math.abs(m.re) < Math.abs(best.re))) best = m;
    return best;
  };
  // the real part of the pair nearest the last one found (a sample's mark computed on demand),
  // by its whole λ: with equal diffusivities a ladder of pairs shares the frequency, only the
  // real part tells them apart
  const pairNear = (ref) => (P) => {
    if (!P.mark) P.mark = mark(P.state);
    let best = null;
    for (const m of pairs(P.mark)) if (!best || Math.hypot(m.re - ref.re, m.im - ref.im) < Math.hypot(best.re - ref.re, best.im - ref.im)) best = m;
    if (best) { P.pair = best; ref.re = best.re; ref.im = best.im; }
    return best ? best.re : null;
  };

  // --- the trace
  const sHat = Math.abs(span) * Math.sqrt(WP); // (the span in the metric's units: a current's, ten)
  // (the first step an eighth of the usual: the marks' step control needs two points for a trend,
  // and a feature within the first step has none)
  let ds = cont ? cont.ds : opts.initialStep ?? Math.min(sHat / 16, 1) / 8;
  // (the points a continued trace's earlier calls took, its start the last of them: maxSteps counts them)
  const before = cont ? cont.count - 1 : 0;
  const dsMin = opts.minStep * Math.max(1, sHat);
  let lastDecided = A.mark && A.mark.growing !== null ? 0 : -1, refinements = 0, lastReason = '';
  // the ceiling on |ΔV| a step: given, or a twentieth of the span (AUTO's DSMAX): the unit in
  // which what ok covers is stated (a window narrower than it can fall between two points)
  const stepCap = (opts.step ?? Math.abs(opts.to - p0 * unit) / 20) / unit;
  diagnostics.step = stepCap * unit;
  // (null: 400, or three steps per ceiling's width of the span where step is set finer)
  const maxSteps = opts.maxSteps ?? Math.max(400, Math.ceil(3 * Math.abs(span) / stepCap));
  const past = (q) => direction * (q - pTo) > 0, behind = (q) => direction * (q - p0) < 0;
  let ended = null;
  let trial = null; // (for the trace hook: the trial in hand)
  const retry = (why, key) => { reject(key); lastReason = why; if (opts.trace) opts.trace({ kind: 'reject', key, why, V: A.V, ds, ...trial }); ds /= 2; };
  // budgetMs: checked between steps, once this call took one, at a point a continuation can start
  // from: its mark decided (nothing for the accounting to retake behind it) and certified at fixed
  // drive (a continuation certifies its start so); spent there, the trace ends ok, its state carrying
  // the trace's own (branch: below), and a call from it along the same terminal to the same to goes on
  // (what a point has run out of since the trace began, for a page's words: depletion.js)
  const ranOut = (P) => {
    const amounts = (u, uLo, V) => leastOfMost(model, evaluate(model, u, uLo, V, workspace(model))), was = amounts(state.u, state.uLo, state.driveSample), now = amounts(P.state.u, P.state.uLo, P.state.driveSample), drop = ranDown(was, now);
    return drop && { ranOut: alike(model, was, now, drop) };
  };
  let budgetStop = null;
  while (!ended) {
    if (budget && points.length > 1 && lastDecided === points.length - 1 && (A.state.certified ?? 'fixed drive') === 'fixed drive') {
      const elapsed = wallClock() - budget.start;
      if (elapsed > budget.ms) { budgetStop = { elapsed }; ended = `budget spent at ${A.V} V after ${Number(elapsed.toPrecision(3))} ms (budgetMs ${budget.ms})`; break; }
    }
    if (before + points.length >= maxSteps) { ended = `maxSteps (${maxSteps}) reached at ${A.V} V (numerics.maxSteps, a cap that refuses: a trace stopped partway with its points kept is budgetMs's, ok and done: false, or a nearer to)`; result.ok = false; result.fault = { kind: 'steps', maxSteps }; break; }
    if (ds < dsMin) { ended = `the step fell below its minimum at ${A.V} V: ${lastReason}`; result.ok = false; result.fault = { kind: 'stopped', ...ranOut(A) }; break; }
    // (the ceiling on |ΔV| taken before the step, not by refusing it: a step doubled past it and
    // halved back would leave the marks' step control a quarter of a step that is still the
    // ceiling's, and an S within it stepped over)
    if (Math.abs(ds * A.tauP) > stepCap) ds = (0.999 * stepCap) / Math.abs(A.tauP);
    const guess = predictor(A, ds);
    const B = pointOn(A, ds, guess);
    if (B.reason) { retry(B.reason, 'corrector'); continue; }
    // how far the corrector went from the predictor: far, and it may have reached another leg
    // (a narrow S stepped over lands on the far leg with a chord still along the tangents); the
    // corrector's own point, not the certified one
    const C = B.corrected;
    let moved = Math.abs(C.p - guess.p);
    for (const k of potentials) moved = Math.max(moved, Math.abs((C.u[k] - guess.u[k]) + (C.uLo[k] - guess.uLo[k])));
    if (moved > opts.maxCorrection) { retry(`the corrector moved ${moved.toFixed(3)} thermal units from the predictor`, 'predictor'); continue; }
    // guards: the largest potential change, the drive cap, tangent continuity, the chord, Hermite
    const { c, cp, len } = chord(A, B);
    let biggest = 0;
    for (const k of potentials) biggest = Math.max(biggest, Math.abs(c[k]));
    const turn = dot(A.tau, A.tauP, B.tau, B.tauP);
    // the corrector's miss (B less the predictor, in the metric) against what the tangents' turn
    // says a smooth arc would miss by: on an arc of curvature κ the miss is κds²/2 and
    // ds·|τ_B − τ_A| is κds², so their ratio is about 1/2 whatever the scale; a step over a
    // narrow S that is small in the state too (both legs alike, the chord along both tangents)
    // misses by the gap between its legs, with tangents that barely turn
    let miss2 = 0, bent2 = 0;
    for (const k of potentials) {
      const e = (C.u[k] - guess.u[k]) + (C.uLo[k] - guess.uLo[k]), d = B.tau[k] - A.tau[k];
      miss2 += e * e; bent2 += d * d;
    }
    const miss = Math.sqrt(W * miss2 + WP * (C.p - guess.p) * (C.p - guess.p)), bent = ds * Math.sqrt(W * bent2 + WP * (B.tauP - A.tauP) * (B.tauP - A.tauP));
    const chordA = dot(c, cp, A.tau, A.tauP) / len, chordB = dot(c, cp, B.tau, B.tauP) / len;
    const signChange = Math.sign(A.tauP) !== Math.sign(B.tauP);
    if (biggest > opts.maxDelta) { retry(`a potential moved ${biggest.toFixed(3)} thermal units`, 'maxDelta'); continue; }
    if (Math.abs(cp) > stepCap * (1 + 1e-12)) { retry(`the drive moved ${(cp * unit).toExponential(3)} ${unitName}, more than step`, 'step'); continue; }
    trial = { B: { V: B.V, dVds: B.dVds }, miss, bent, turn, chord: [chordA, chordB], moved };
    // (a point is certified to stepTol: no miss below it is measured)
    if (miss > opts.maxMiss * bent + opts.stepTol) { retry(`the corrector missed the predictor by ${(miss / Math.max(bent, 1e-300)).toPrecision(3)} times what the tangents' turn allows`, 'miss'); continue; }
    if (turn < opts.cosTurn) { retry(`the tangent turned (cos ${turn.toFixed(4)})`, 'turn'); continue; }
    if (Math.min(chordA, chordB) < opts.cosChord) { retry(`the chord left the tangents (cos ${chordA.toFixed(4)}, ${chordB.toFixed(4)})`, 'chord'); continue; }
    // (two turns where the ends show none; a single one beside a sign change is the fold itself,
    // and a root at an end slope of ~0 can fall either side of the interval's edge)
    if (!signChange && hiddenTurns(A, B, len) >= 2) { retry('Hermite\'s cubic turns inside the step', 'hermite'); continue; }
    B.mark = mark(B.state);
    // a complex pair whose real part moved by more than its own size can have crossed and come back
    const cross = crossings(A.mark, B.mark);
    const jumpy = cross.find(({ a, b, sameSide }) => sameSide && Math.abs(b.re - a.re) > 0.75 * Math.max(Math.min(Math.abs(a.re), Math.abs(b.re)), barOf(a), barOf(b), 1e-3 * a.im));
    if (jumpy && ds > 4 * dsMin) { retry(`a complex pair's real part moved ${jumpy.a.re.toExponential(3)} → ${jumpy.b.re.toExponential(3)} s⁻¹ in one step`, 'pair'); continue; }
    // events in the step, each located on the arc from A
    const found = [];
    if (signChange) {
      const loc = locate(A, B, ds, (P) => P.tauP, A.tauP, B.tauP, () => opts.locateTol, false);
      const F = loc.located ? loc.P : loc.best?.P ?? null;
      // a fold's drive is an extremum: beyond both of the step's ends (by more than rounding)
      const slack = 1e-12 * Math.max(1, Math.abs(A.p), Math.abs(B.p));
      const extremal = F && (direction * A.tauP > 0 ? direction * (F.p - (direction > 0 ? Math.max(A.p, B.p) : Math.min(A.p, B.p))) >= -slack
        : direction * ((direction > 0 ? Math.min(A.p, B.p) : Math.max(A.p, B.p)) - F.p) >= -slack);
      if (F && !F.mark) F.mark = mark(F.state);
      // its direction: the sign the real mode nearest zero takes past it (a fold moves one real mode
      // through 0), from the step's two marks; 0 where either is within its bar
      const cA = critical(A.mark), cB = critical(B.mark);
      const dir = cA && cB && Math.abs(cA.re) > barOf(cA) && Math.abs(cB.re) > barOf(cB) && Math.sign(cA.re) !== Math.sign(cB.re) ? Math.sign(cB.re) : 0;
      found.push({ kind: 'fold', V: F ? F.V : NaN, ...(kind === 'I' && { I: F ? F.I : NaN }), ...(kind === 'R' && { source: F ? F.source : NaN }), located: !!(loc.located && extremal), direction: dir, ...(!loc.located && { note: loc.note }),
        ...(loc.located && !extremal && { note: 'its drive is not an extremum of the step\'s' }),
        dVds: F ? F.dVds : NaN, _P: F, between: [points.length - 1, points.length], samples: loc.best?.iterations ?? 0 });
    }
    for (const x of cross) {
      if (!x.crosses) continue;
      const loc = locate(A, B, ds, pairNear({ re: 0.5 * (x.a.re + x.b.re), im: 0.5 * (x.a.im + x.b.im) }), x.a.re, x.b.re, (P) => (P.pair ? barOf(P.pair) : 0), true);
      const H = loc.located ? loc.P : loc.best?.P ?? null;
      found.push({ kind: 'hopf', V: H ? H.V : NaN, ...(kind === 'R' && { source: H ? H.source : NaN }), omega: H?.pair ? H.pair.im : NaN, re: H?.pair ? H.pair.re : NaN, error: H?.pair ? H.pair.error : NaN,
        located: !!loc.located, ...(!loc.located && { note: loc.note }), direction: Math.sign(x.b.re), _P: H, between: [points.length - 1, points.length], samples: loc.best?.iterations ?? 0 });
    }
    // the span: land on `to` (a fold past it doesn't count: land on the leg before it), or on the
    // start's drive where a returning leg crosses it
    const fp = found.find((e) => e.kind === 'fold' && e.located);
    let land = null;
    {
      let edge = null, from = null, toward = B;
      if (fp && past(fp._P.p)) { found.splice(found.indexOf(fp), 1); edge = pTo; from = A; toward = fp._P; }
      else if (past(B.p)) { edge = pTo; from = fp ? fp._P : A; }
      else if (behind(B.p)) { edge = p0; from = fp ? fp._P : A; }
      if (edge !== null) {
        const theta = Math.min(1, Math.max(0, (edge - from.p) / (toward.p - from.p)));
        const guess = between(from, toward, theta);
        const cert = certify(guess.u, guess.uLo, edge);
        if (cert.reason) { retry(`landing on ${edge * unit} ${unitName}: ${cert.reason}`, 'landing'); continue; }
        const P = makePoint(cert, from.tau, from.tauP);
        if (P.reason) { retry(P.reason, 'landing'); continue; }
        P.mark = mark(P.state);
        P.corrector = 0;
        // (events beyond the edge are not on the trace)
        for (let j = found.length - 1; j >= 0; j--) if (found[j]._P && (past(found[j]._P.p) || behind(found[j]._P.p))) found.splice(j, 1);
        land = { P, why: edge === pTo ? `reached to (${opts.to} ${unitName})` : `returned to the starting drive (${p0 * unit} ${unitName})` };
      }
    }
    const Q = land ? land.P : B;
    // The Morse-index accounting, between decided marks, real modes and complex pairs apart: a fold
    // moves one real mode through 0 (its direction, +1 if it grows past it), a Hopf point a pair
    // (±2). The growing real modes change by the folds' directions, the growing pairs' modes by the
    // Hopf points' 2·direction; no event, no change, but for two modes traded between the counts as
    // a pair meets the real axis (accounted(), at the end). A fold whose direction is unknown (a mark
    // within its bar beside it) is credited ±1 by parity alone, and never a pair's change.
    if (stabilityOptions && Q.mark && Q.mark.growing !== null && lastDecided >= 0) {
      const ref = points[lastDecided];
      const all = [...events.filter((e) => e.between[0] >= lastDecided && (e.kind === 'fold' || e.kind === 'hopf')), ...found];
      const fl = all.filter((e) => e.kind === 'fold'), hopfs = all.filter((e) => e.kind === 'hopf');
      const explained = accounted(ref.mark, Q.mark, all);
      if (!explained) {
        const why = `the growing modes went ${ref.mark.real} real + ${ref.mark.pairs} in pairs → ${Q.mark.real} + ${Q.mark.pairs}, with ${fl.length} fold(s) (directions ${fl.map((e) => e.direction).join(', ') || 'none'}) and ${hopfs.length} Hopf point(s) located (${all.filter((e) => !e.located).length} unlocated)`;
        if (refinements < opts.maxRefine && ds > 4 * dsMin) {
          refinements++;
          diagnostics.refinements++;
          reject('accounting');
          lastReason = why;
          // re-trace from the last decided point with a smaller step
          points.length = lastDecided + 1;
          while (events.length && events.at(-1).between[0] >= lastDecided) events.pop();
          A = points[lastDecided];
          ds /= 4;
          continue;
        }
        found.push({ kind: 'mismatch', V: Q.V, I: Q.terminals[opts.terminal].current, between: [lastDecided, points.length], note: why });
        result.ok = false;
        result.fault ??= { kind: 'mismatch', from: points[lastDecided]?.V, at: Q.V };
        result.reason ??= `branch: a mismatch at ${Q.V} V: ${why}`;
      }
    }
    if (Q.mark && Q.mark.growing !== null) { lastDecided = points.length; refinements = 0; }
    else if (!stabilityOptions) lastDecided = points.length;
    events.push(...found);
    points.push(Q);
    tauScale = Math.max(tauScale, Math.abs(Q.tauP));
    sinceFold = found.some((e) => e.kind === 'fold' && e.located) ? 0 : sinceFold + 1;
    const A0 = A;
    A = Q;
    if (land) { ended = land.why; break; }
    // the next step: longer after an easy one, shorter after a hard one
    const easy = B.corrector <= 6 && turn > 0.99 && biggest < 0.5 * opts.maxDelta && moved < 0.25 * opts.maxCorrection;
    ds = easy ? Math.min(2 * ds, sHat) : turn < 0.97 || B.corrector > 6 || moved > 0.5 * opts.maxCorrection ? ds / 1.5 : ds;
    // (within the ceiling before the controllers below take their quarter of it)
    if (Math.abs(ds * Q.tauP) > stepCap) ds = (0.999 * stepCap) / Math.abs(Q.tauP);
    // The marks as a step controller: a real mode heading for zero, as a fold's does (λ² linear in
    // the arclength), is at most twice its extrapolated distance away from the next point, so a
    // fold is approached and crossed rather than stepped over with its S (an S small in V and in
    // the state too: its legs barely differ, and the guards above can't see it)
    const lam = (P) => {
      if (!P.mark) return null;
      let best = null;
      for (const m of P.mark.modes) if (m.im === 0 && (!best || Math.abs(m.re) < Math.abs(best.re))) best = m;
      return best ? best.re : null;
    };
    const lA = lam(A0), lB = lam(Q);
    if (lA !== null && lB !== null && Math.sign(lA) === Math.sign(lB) && Math.abs(lB) < Math.abs(lA)) {
      const dist = (len * lB * lB) / (lA * lA - lB * lB);
      // (the arclength to the fold this mode predicts: arclengthCertificate's measure; only where
      // |τ_p| fell over the same step, as at a fold: a mode that merely slows along a sweep isn't one)
      if (Math.abs(Q.tauP) < Math.abs(A0.tauP)) Q.foldAhead = dist;
      // (at most a quarter of the step at a time: an estimate that keeps falling short would
      // otherwise approach the fold geometrically and never cross it)
      if (2 * dist < ds) { ds = Math.max(2 * dist, ds / 4, 4 * dsMin); diagnostics.markSteps = (diagnostics.markSteps ?? 0) + 1; }
    }
    // and its twin for pairs: a matched pair whose real part heads for zero (Re λ crosses linearly
    // at a Hopf point) caps the next step at twice the distance where Re λ extrapolates to zero,
    // so a window between two Hopf points is entered, not stepped over with both ends decaying
    for (const { a, b } of crossings(A0.mark, Q.mark)) {
      if (Math.sign(a.re) !== Math.sign(b.re) || !(Math.abs(b.re) < Math.abs(a.re))) continue;
      const dist = (len * Math.abs(b.re)) / (Math.abs(a.re) - Math.abs(b.re));
      if (2 * dist < ds) { ds = Math.max(2 * dist, ds / 4, 4 * dsMin); diagnostics.pairSteps = (diagnostics.pairSteps ?? 0) + 1; }
    }
  }
  result.end = ended;
  if (!result.ok && !result.reason) result.reason = `branch: ${ended}`;
  if (result.fault) Object.assign(result.fault, { unit: unitName, terminal: opts.terminal, to: opts.to, reached: kind === 'I' ? A.I : kind === 'R' ? A.source : A.V, points: before + points.length });
  if (budgetStop) {
    // the trace's own state, for the call that continues it (its last point's state, which from: br is)
    A.state.branch = { terminal: opts.terminal, to: opts.to, p0, ds, tauScale, sinceFold, tau: Float64Array.from(A.tau), tauP: A.tauP, ...(A.foldAhead !== undefined && { foldAhead: A.foldAhead }), mark: A.mark, count: before + points.length };
    diagnostics.budget = { budgetMs: budget.ms, elapsed: budgetStop.elapsed, V: A.V, stopped: true };
  }
  for (const e of events) {
    if (e._P) e.point = publish(e._P);
    delete e._P;
    // (the terminal's current there, whatever is held: the other coordinate of its I–V curve)
    e.I ??= e.point ? e.point.I : NaN;
  }
  events.push({ kind: 'end', V: A.V, I: A.terminals[opts.terminal].current, ...(kind === 'R' && { source: A.source }), why: ended });
  result.points = points.map(publish);
  // (the worst over its points of what the model can't describe: conditions.js cautions)
  const warnings = worstCautions(result.points.map((P) => cautions(model, P.state.u, P.state.uLo, P.state.driveSample ?? model.driveSample(P.state.controls ?? {}))));
  // (and each event it found and couldn't locate, or where the stability marks disagreed: the
  // event lists it, and the warnings say it where a caller reading only ok and warnings looks)
  const step = Number(fig((stepCap * unit) / 4)), finer = `a smaller numerics: { step: ${fig(step)} }`;
  for (const e of events) {
    if (e.kind === 'mismatch') warnings.push({ code: 'branch.mismatch', V: e.V, step, message: `Between points ${e.between[0]} and ${e.between[1]}, near ${fig(e.V, 4)} V, the states change from stable to unstable or back with no turning point found to explain it, so one may be missing.`, fix: `Trace again with ${finer}.`, detail: `the stability marks disagree near V = ${e.V.toPrecision(6)} V (between points ${e.between[0]} and ${e.between[1]}): ${e.note}` });
    else if ((e.kind === 'fold' || e.kind === 'hopf') && e.located === false) warnings.push({ code: 'branch.unlocated', V: e.V, step, message: `${e.kind === 'fold' ? 'The curve turns back' : 'An oscillation sets in'} between points ${e.between?.[0] ?? '?'} and ${e.between?.[1] ?? '?'}${Number.isFinite(e.V) ? `, near ${fig(e.V, 4)} V` : ''}, but exactly where wasn't found.`, fix: `Trace again with ${finer}.`, detail: `a ${e.kind === 'fold' ? 'fold' : 'Hopf point'} between points ${e.between?.[0] ?? '?'} and ${e.between?.[1] ?? '?'}${Number.isFinite(e.V) ? ` near V = ${e.V.toPrecision(6)} V` : ''} was found and not located: ${e.note ?? 'no reason given'}` });
  }
  if (budgetStop) warnings.push({ code: 'branch.budget', V: A.V, to: opts.to, budgetMs: budget.ms, elapsed: budgetStop.elapsed, note: true,
    message: `Not finished: the time allowed (${budget.ms} ms) ran out at ${fig(kind === 'I' ? A.I : A.V, 4)} of ${opts.to} ${unitName}.`,
    fix: `Continue with branch({ from: br, terminal: '${opts.terminal}', to: ${opts.to}, budgetMs }).`,
    detail: `budget spent, not refused: the trace stopped at V = ${A.V} V (${kind === 'I' ? `I = ${A.I} A/m², ` : ''}point ${before + points.length - 1} of the trace) after ${Number(budgetStop.elapsed.toPrecision(3))} ms (budgetMs ${budget.ms}), short of to (${opts.to} ${unitName}); its points so far are returned (done: false): continue from the last point along the same parameter with branch({ from: br, terminal: '${opts.terminal}', to: ${opts.to}, budgetMs }), which picks up the trace's tangent and step` });
  result.warnings = warnings;
  // what an ok result covers, and how its points were certified, where a caller reading only ok
  // sees it
  result.coverage = { step: stepCap * unit, marks: !!stabilityOptions, note: `features narrower than ${(stepCap * unit).toPrecision(3)} ${unitName} in the drive can fall between points${stabilityOptions ? '' : '; without marks a fold pair whose legs differ by up to about 0.4 thermal units can be stepped over at any width'}` };
  result.certified = { fixedDrive: points.filter((P) => (P.state.certified ?? 'fixed drive') === 'fixed drive').length, arclength: points.filter((P) => P.state.certified === 'arclength').length, inconclusive: points.filter((P) => P.inconclusive).length };
  return result;
}

// The Morse-index accounting between two decided marks a and b (each { real, pairs }: its growing
// modes, real and in complex pairs) over the events between them (each { kind: 'fold' | 'hopf',
// direction, located }): a fold moves one real mode through 0 (direction +1 if it grows past it, 0
// unknown, credited ±1 by parity alone), a Hopf point a pair (2·direction). Two growing reals that
// meet on the real axis and leave it as a pair, or a pair that lands on it and splits, trade two
// modes between the counts at no event, their sum kept: on bistable's middle branch behind R, past
// its lower fold, 5.14 and 4.95 s⁻¹ growing became 5.03 ± 0.09i, a 'mismatch' that made the trace's
// ok false. A trade is accepted where every fold's direction is known and the sum's change is the
// events' exactly: folds of unknown direction never explain a pair, traded or not (two of them and a
// growing pair: the Hopf 10 nV from its folds, test/branch.test.js). Exported for its unit test.
export function accounted(a, b, events) {
  const fl = events.filter((e) => e.kind === 'fold'), hopfs = events.filter((e) => e.kind === 'hopf');
  const known = fl.filter((e) => e.direction !== 0), unknown = fl.length - known.length;
  const dReal = b.real - a.real - known.reduce((q, e) => q + e.direction, 0);
  const dPairs = b.pairs - a.pairs - hopfs.reduce((q, e) => q + 2 * e.direction, 0);
  const traded = dPairs !== 0 && unknown === 0 && dReal + dPairs === 0;
  return events.every((e) => e.located) && (traded || dPairs === 0 && Math.abs(dReal) <= unknown && Math.abs(dReal - unknown) % 2 === 0);
}
