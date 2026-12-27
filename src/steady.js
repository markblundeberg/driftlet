// The steady solve: damped Newton on the bound operator. A face's tie is whatever compile made it
// (ties.js): a shared tie is no unknown and no row of its own, a kept one a multiplier; Newton
// sees an ordinary layout either way. newton(model, start, controls, options)
// → { ok: true, state, diagnostics } | { ok: false, reason, diagnostics }; it never returns an
// unconverged state as a solution. Its start is a state (this model's): it has no cold start, and
// a null start, or another model's state, is a reason, not a throw.
//
// The equations: every physical row F(x) = 0, except that each conserved combination w (the
// drive's facts) replaces one balance row of its support, through the operator's law mechanism,
// by its amount wᵀS(x) = target, the target read once from the starting state. Every replaced
// row is still checked at the end against its combination's scale (the discarded equation must
// telescope). A terminal whose voltage is an unknown (a held current, a source behind R), one of
// two at the device's ends, has its row read at a cut (terminalCuts: its row plus z times every
// balance row on its side, the charge carried across the cut of least conductance, its voltage a
// border unknown; diagnostics.cuts says where), not at its contact box, where a reverse junction's
// current is the majority carriers' drift and diffusion cancelling 1e16-fold. Steps: solve K δ = −F (refined against the operator's true residual, each row to
// its own floor, no forward stop; a factor the operator refuses, or a solve that does not come back
// ok, is retried once on the island rows where the state has islands (the same iteration again,
// and the island rows kept to the end of the run: diagnostics.islandRows says from which), and
// otherwise ends Newton with the operator's reason, never a step; the first factor of each run is probed
// in report mode, and diagnostics.matrix says whether a generic forcing would refine: an island,
// a level held only by leaks, fails that and is solved all the same, its state then judged by the
// identities below), scale δ so no potential moves more than maxStep thermal units, then halve
// until Deuflhard's natural monotonicity test passes: the simplified correction K⁻¹F(x + λδ),
// with the same factorization, shrinks to θ ≤ 1 − λ/4 of δ in the largest potential's change
// (a λ too small for 1 − λ/4 to differ from 1 passes nothing: it would accept a step that moves
// nothing). It is affine-invariant, so no row scaling decides a step (a residual merit Σ(F_r/J_r)²
// would let a slow reaction under fast diffusion look converged while its inventory moved a third a step).
// Converged: every row within rtol of the sum of its contributions' magnitudes, or within atolRT
// thermal units of its sensitivity (no row's floor is zero: floors()), each law within lawTol of
// its amount, and the Newton correction at that point below stepTol thermal units in every
// potential. That correction is then taken where every row still passes after it (the polish: one
// evaluation, no solve). Then three global identities each row's test can't see, a slow mode's:
// Kirchhoff over the held boxes' supplies (read back from their own balances, so the currents
// disagree by exactly the rows' summed residuals), each stretch's balance (then each process's own
// combinations, then every set of processes slower than some conductance on the combinations the
// faster ones conserve: slowGroups), and one flux along each stretch between its sources, each
// against what the last correction would still move it by and its rates' level reach (Kirchhoff:
// and what the state's own rounding leaves unknown in each supply's rate). All
// three are judged and reported (diagnostics.identities). Where they pass, one more over every
// combination of the species balances at once (slow-cut.js): a part of the device only slow channels
// reach, inside a stretch or across several, is a set of boxes whose summed balance doesn't close.
// Newton then goes on with that sum as a row (an island's: diagnostics.slowParts, how many), every
// check again after it, and refuses where that fails. Where neither such a set nor a proof of none is
// found, the state is unbounded, saying so; and so it is where a part's balance closes for the checks
// but not for the promise, which the last correction can't see (diagnostics.slowOff, RT): the refinement
// then solves for that part. If Kirchhoff fails, try the polish once
// more on the same factor and right-hand side with no linear row allowances and a two-word direction.
// Keep that step only if it's below stepTol and passes the original identity tests and every row.
// Otherwise the first identity that failed is the reason
// (options.identities: false returns the state anyway, diagnostics.unchecked naming it: for a test
// that a check is reached, never for a solution). maxStalls steps in a row at the smallest damping
// end the solve with a reason, as does a run that has stopped making progress (the stagnation exit,
// at STAGNATION_RUN, below: diagnostics.stagnated). A terminal driven by a current, or through a series resistance,
// has its voltage as an unknown, its row the terminal's current (layout.js): Newton solves it with
// the rest, and a held current that changes a conserved amount (a plate charging) is refused:
// there is no steady state.
//
// What an ok result promises of its distance from the steady state (finishUnbounded): its state
// carries errorBound = BOUND·stepTol (2·stepTol) thermal units, every potential within it of the
// root, when the last correction was solved on rows that see every island's level (island rows, or
// a state with no island: plain rows' floors admit an island's whole error, and its correction is
// short in that level by as much) and either the last full step contracted by SUPERLINEAR (1e-2)
// or less (Newton's quadratic finish: |x − x*| ≤ |δ|/(1 − q), 1.01 stepTol before the polish and
// q of that after it), or the correction is RESOLVED (1e-3 of stepTol, whatever the ratio), or it
// is a single correction with no full step before it on a factor that passed its probe (the
// first-order estimate |x − x*| ≈ |δ|). Otherwise diagnostics.unbounded says why, and the state
// carries no errorBound (diagnostics.within: the error it measures all the same, RT; null where it
// measures none). A correction at its rows' rounding floor bounds nothing either (FLOOR_RUN
// full steps with every row passing whose corrections stop shrinking, undo each other and sit within
// what a few ulps of every row's terms ask for, on plain rows with no island: diagnostics.floor
// { from, correction, rounding }): a run that met it is unbounded however its last correction came
// out, and on the last iteration Newton has it takes the state as it stands, every check applying,
// rather than refuse it (resolved to the floor: two tethered couples at a bare fraction of 2e-15,
// test/rounding-floor.test.js). (diagnostics.finish: the last full step's ratio, null where none, and
// the rows it was solved on.) It is an a posteriori estimate of a contracting iteration, not a
// proof: it reads the ratio it saw as the iteration's. What it can't see: a level a factor that
// failed its probe misses where no island is found, under a quadratic finish (the identities below
// are the only check there). newton() judges its finish and doesn't refine: an unbounded result
// says so and is still a certified steady state (branch's landings take bounded(), its corrected
// points the corrector's own bound: branch.js).
//
// solve(model, state, controls, options) adds the policy: from the state where one is given,
// then cold (keeping the state's held amounts; where Newton from the cold start fails, the start's
// retries: seeds, Henderson's mix, and φ̂ by neutrality where a reaction set a charged level, then
// the V Newton found at a floating electrode: neutralStart), and where that fails at a drive away from
// equilibrium, a ramp from every terminal at the first's voltage, halving its steps where one
// fails, each step's Newton from the line through the last two accepted points (and from the last
// where that fails), and no step reaching for a target where one ran a species toward zero
// concentration (diagnostics.runaway: the ramp bisects below it, and tries it once more from the
// bisection's floor). When Newton stalls before reaching the global identities on weakly coupled balances,
// retry from the ramp's last certified state using the shared island row transformation and a
// residual summed over the external channels.
// If the ordinary policy refuses a physical identity after a failed probe,
// retry that policy with island rows wherever a run's first probe fails.
// Return the original refusal unless the retry passes every check.
// Where all of that finds no state at rest (a ramp that solved its rest state and then stalled
// says diagnostics.rampStalled, its fraction, and takes none: a held current past a fold) and
// the model holds charge at zero drop (a capacitive face's or a plate's zeroCharge: the constant
// of a linear store's input), a homotopy in those constants
// (chargeHomotopy): each scaled by λ, the policy above at λ = 0, then Newton warm from each stage
// to λ = 1, its step doubling on a pass and halving on a refusal down to 1e-3. The last stage is
// the device's own model, its constants restored exactly and every check applying
// (diagnostics.homotopy: its stages); refused, the reason adds where it stalled. Before it, where
// the model has light, a homotopy in the light (lightHomotopy): every light's rate (and every bulk
// reaction's that a fixed participant alone feeds, a photon reservoir's) scaled from 1e-30 up to its own, solveSteady (the charge homotopy its fallback) at the dimmest, then Newton warm from
// each stage (diagnostics.light: its stages and the last scale reached).
// Refused after all that, where a run at these controls passed every row and an identity then refused its state, the
// last resort (lastParts): Newton on from that state, each part of the device that doesn't balance on a row of its own
// (diagnostics.mended).
// Last, where no start was found at all, or a held current's ramp stalled with nothing used up, lastly()'s retries,
// each within its share of work (TRY): a walk in the drive from the state given; the cold start with Newton's steps in densities, from the other end, a walk
// from where it does solve cold, and the march from any start that solves (diagnostics.densities, otherEnd, walk, march).
// A device behind a resistance no steady current passes has one retry instead: held at its source's voltage (atItsSource; diagnostics.atSource).
// (A held current on electrons and holes that all of it refused: the march in the voltage once more, in long strides, for whether the device passes it at all;
// where a light's own current is the limit, already at the ramp's first failed step. saturated)
// (Before any of it: where an amount is fed for ever, by a held current with no way out or by a light whose product nothing
// takes back, noSteadyState says so at once.)
// After this policy certifies the requested drive, a result whose finish doesn't bound its state
// is refined (bounded()): Newton again from the certified state, on island rows wherever it has
// islands, to a correction RESOLVED·stepTol, the damped step and every check applying again. Its
// state is returned if it certifies (diagnostics.refinement: why it ran, the first run's finish and
// correction, the refinement's own work; diagnostics.identities and worst are the refined
// state's); otherwise the first state, its unbounded reason saying the refinement refused too.
// (From a certified state island-row Newton usually finishes in a step or none; a slow tail inside
// islands, a film behind a barrier, takes more.)
// options.identities: false skips the retries, the homotopy and the refinement: its state is unchecked, and
// unbounded where its finish is. A state from another model is refused. The returned state owns
// its buffers, retains the supplied state's time, and carries errorBound where it's promised.
// A steady solve starts a fresh transient history.
import { leastOfMost, ranDown, emptied, rampDepletion } from './depletion.js';
import { told, namedError, speciesLabel, named, nodeWords, wording } from './names.js';
import { optionsProblem } from './options.js';
import { atCall, variant } from './carry.js';
import { outside, overflowReason, cautions, gapped, brokenDown, gridPasses } from './conditions.js';
import { profileAt, switchedOff } from './definition.js';
import { compileOperator, operatorWork } from './operator.js';
import { evaluate, evaluateState, workspace, EVALUATED, affine, forgetEvaluations, rememberEvaluation, inputConstantsChanged } from './assemble.js';
import { isDrawn, drawReport } from './draw.js';
import { addToState } from './kernels/state.js';
import { addTerm } from './kernels/sum.js';
import { lawRows, stateFacts, weightOf, forcedCurrent, describeCombination, fedCombinations } from './facts.js';
import { coldStart } from './start.js';
import { floors, rowFloor, velocityResolution } from './row-floor.js';
import { islandBorder, islandsOf, withCutIslands } from './linear-analysis.js';
import { asIsland, incidence, rowStrength, slowCut } from './slow-cut.js';
import { terminalCuts, chooseCuts, cutStencils, cutPins } from './terminal-cuts.js';
import { form } from './forms.js';
import { leftNullSpace } from './integer.js';
import { FARADAY } from './constants.js';
import { ladders, countFactor } from './ladders.js';
import { linear } from './constitutive.js';
import { VISIBLE, YEAR, fig, figTime, figVolts } from './plain-words.js';

export { floors };

const OPTIONS = {
  maxIterations: 200, maxStep: 10, rtol: 1e-11, atolRT: 1e-13, lawTol: 1e-12, stepTol: 1e-8, kirchhoffTol: 1e-6, minDamping: 1 / 1024, maxStalls: 8,
  solveTolerances: [1e-12, 1e-8], trace: null, // trace({ it, lambda, theta, worst }) on each trial step
};
// What an observer reads of a converged Newton run, under this key of its options (a symbol, so no option by
// name: grid-error.js): called with { model, state, ws, laws, op, plan, border, drive, opts, cold } at the state
// returned, its factor still live. op is the matrix of the last iterate, a correction under stepTol from the
// state. The result is made before the call, and nothing the observer returns is read.
export const ACCEPTED = Symbol('the accepted state and its factor');
export const SOLVE_KEYS = new Set([...Object.keys(OPTIONS), 'identities', 'traceCuts', 'budgetMs', 'budgetStrict']);

// budgetMs (solve's wall-time budget, ms; Infinity or none: the clock never read): one clock for the whole
// policy. Its first Newton round is whole; after it, any round's iteration can stop the solve, which unwinds
// every stage (an exception, never a failed trial for a stage to retry) and returns ok: false, its reason
// "budget spent, not refused" and diagnostics.budget: a solve's work before it converges is no state (a
// ramp's is at another drive, a homotopy's of another device), so there is none to return. The refinement of
// a converged state (bounded()) cut short keeps that state, unbounded. budgetStrict (internal: advance's
// solves after its steps, whose findings are optional and said unread when cut): no round is whole, the clock
// read from the first iteration, so the solve runs past its budget by one iteration at most (a whole first
// round can run past a frame's budget several times over).
const BUDGET_SPENT = Symbol('solve budget spent');
const wallClock = () => globalThis.performance.now();
function solveBudget(ms, strict = false) {
  const start = wallClock();
  const budget = { ms, rounds: 0, elapsed: 0,
    check() { if ((strict || budget.rounds > 0) && (budget.elapsed = wallClock() - start) > ms) throw BUDGET_SPENT; } };
  return budget;
}
// A refusal carries fault, its facts by index for a page's words (refusals.js), beside its reason: what kind it is, and
// for a ramp how far it got and what its last state shows there.
const NOT_FOUND = { kind: 'newton' }, UNVERIFIED = { kind: 'unverified' };
const overflowed = (model, u, uLo, Vhat, plain) => { const reason = overflowReason(model, u, uLo, Vhat, plain); return { reason, fault: reason === plain ? NOT_FOUND : { kind: 'fold' } }; };
const FAILED_PROBE = 'singular to working precision for a generic forcing (its first factor\'s probe): a converged state rests on the identity checks';

// One linear solve: Newton's correction, each row to its own floor (atol, Newton's own convergence
// test) and to the tighter of the tolerances it reaches (an inexact direction serves Newton), with
// no forward stop (xtol: Infinity): Newton's next residual is evaluated on the true state. The
// factor takes the probe option given (Newton reports its first factor's, and refuses on its own
// identities). The rtol reached, or the reason the solve failed: a refused factor or a solve that
// does not come back ok becomes Newton's own refusal, never a step. (probe: the factor's option.)
export function direction(op, rhs, out, atol, opts, probe = false, budgets = [4, 1, 8, 16]) {
  // A factor can go singular under one exchange budget and not another: a face multiplier's zero-diagonal
  // block (an open-base npn's cold start on some meshes: "singular Schur complement" at iteration 0), and,
  // with no multiplier at all, wells, slow switches and dead ends whose pivots the exchanges are spent on.
  // The same ladder impedance and stability retry (factorPencil).
  let refused;
  for (const maxExchanges of budgets) {
    try {
      if (maxExchanges !== 4) ladders.steadyRetry++;
      op.factor({ probe, maxExchanges });
      countFactor(op);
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

// Deuflhard's simplified correction where the factor's first answer needed no refining: that answer,
// one substitution, unmeasured. A non-finite one is refused as a measure would refuse it (θ Infinity).
function unmeasured(op, rhs, out) {
  try {
    op.solve(rhs, out, UNREFINED);
  } catch (error) {
    return error.message;
  }
  for (let k = 0; k < out.length; k++) if (!(Math.abs(out[k]) <= Number.MAX_VALUE)) return 'operator: nonfinite correction';
  return null;
}
const UNREFINED = { refine: false };

// The laws a drive implies, bound to stores: each a weighted list of amounts and the row it takes.
export function lawsOf(model, drive, amounts, storeAmounts) {
  const L = model.layout, D = model.facts;
  const rows = lawRows(L, D, drive.conserved, amounts, storeAmounts);
  // (each stretch's stores with their place in the stores' order: a law's terms are its stretches'
  // stores in that order, as when every law read every store, quadratic in a trap's per-node laws)
  const storesOf = new Map();
  L.stores.forEach((st, k) => {
    if (st.row < 0 || st.row >= L.n) return; // (a held box's store is its terminal's)
    // (a state's row, a gate's fraction, is in no stretch: it conserves nothing. Read as w[−1], undefined,
    // its weight would make every law beside a port's gates NaN)
    const s = D.stretches.id[st.row];
    if (s < 0) return;
    if (!storesOf.has(s)) storesOf.set(s, []);
    storesOf.get(s).push([k, st]);
  });
  return drive.conserved.map((w, j) => {
    const placed = [];
    for (const [s, weight] of w) if (s < D.ns) for (const [k, st] of storesOf.get(s) ?? []) placed.push([k, { store: st, weight }]);
    const terms = placed.sort((a, b) => a[0] - b[0]).map(([, term]) => term);
    // a terminal's charge, where a held current leaves it in a conserved amount: its plates, and its
    // pinned boxes' Gauss readbacks (the box's completed Gauss balance: the displacement channels
    // into it, read by their rates, a term with rate: true, and the charge of the stores booked
    // there; assemble.js books Q the same way)
    for (let t = 0; t < D.nt; t++) {
      const weight = weightOf(w, D.ns + t);
      if (weight === 0) continue;
      for (const st of L.stores) if (st.terminal === t) terms.push({ store: st, weight: weight * st.charge });
      for (const st of L.stores) if (st.row >= L.n && L.readbacks[st.row - L.n].terminal === t && st.charge)
        terms.push({ store: st, weight: weight * st.charge });
      for (const rb of L.chargeReadbacks) {
        if (rb.terminal !== t) continue;
        // (at a held φ that isn't a plate's, an ohmic contact's 'bulk' or 'neutral' box, the law is the
        // semiconductor's whole charge with its contact's, and its Newton system is singular at every
        // exchange budget, a MOS's body at I = 0: refused by name)
        const phiType = model.spec.contacts[L.terminals[t].name]?.phi?.type;
        // With neutrality imposed and no displacement, this readback is zero
        // on the constraint surface. The held species' end-box storage above remains.
        if (rb.neutral && !D.chargeBoxes.get(rb.index).channels.length) continue;
        if (phiType !== 'pinned') throw Object.assign(new RangeError(`laws: terminal ${L.terminals[t].name}'s charge is in a conserved amount (a held current there), and it sits in its ${phiType} contact's Gauss readback: that law (the device's charge with its contact's) is not yet solved, only a pinned contact's (a gate's plate)`), { fault: { kind: 'unsupported', terminal: L.terminals[t].name } });
        for (const c of L.channels) for (const e of c.ends) {
          if (e.row !== rb.index) continue;
          if (c.slot >= 0 || !c.law) throw new RangeError(`laws: terminal ${L.terminals[t].name}'s charge sits in a Gauss readback fed by ${c.record} › ${c.id}, a channel without a law of its own (a multiplier), which no law sums`);
          terms.push({ store: { inputs: c.inputs, offset: c.offset, index: c.index, rate: true, id: c.id }, weight: -weight * e.nu });
        }
        for (const st of L.stores) if (st.gauss === rb.index && st.charge !== 0) terms.push({ store: st, weight: -weight * st.charge });
      }
    }
    // local where every amount it sums reads only the row's block and its neighbours (an
    // immobile species' own node): it then takes its row in place, no border scalar
    const local = terms.every(({ store }) => store.inputs.every((x) => Array.from(x.form.slots).every((s) => Math.abs(L.block[s] - L.block[rows[j].row]) <= 1)));
    return { w, row: rows[j].row, stretch: rows[j].stretch, terms, local };
  });
}

export function lawAmount(law, ws, two) {
  two[0] = 0; two[1] = 0;
  let size = 0;
  for (const { store, weight } of law.terms) {
    const a = store.rate ? ws.rate[store.index] : ws.amount[store.index]; // (a Gauss readback's channel: its rate)
    addTerm(two, weight, a, 0);
    size += Math.abs(weight * a);
  }
  return [two[0] + two[1], size];
}

// Compiled plans are functions of the model and the rows' structure alone (the laws' rows, their stores, the
// islands and cuts a row plan transforms by), so each is made once per model and that structure and leased to
// one live Newton run at a time, as step-equation.js's symbolic part, so that warm solves don't spend their
// time compiling them: a plan's bind expires the operator bound before, so a run that finds the kept one busy
// (a run nested in another on the same model) makes its own. runNewton releases its leases however it
// returns.
const keptPlans = new WeakMap(), KEPT = 16;
function leased(model, key, held, make) {
  let kept = keptPlans.get(model);
  if (!kept) keptPlans.set(model, (kept = new Map()));
  const entry = kept.get(key);
  if (entry && !entry.busy) { entry.busy = true; held.push(entry); return entry.value; }
  const value = make();
  if (!entry) {
    // (the oldest idle entry goes past KEPT: a run's islands can change the structure)
    if (kept.size >= KEPT) for (const [k, e] of kept) if (!e.busy) { kept.delete(k); break; }
    const fresh = { value, busy: true };
    kept.set(key, fresh);
    held.push(fresh);
  }
  return value;
}
const lawsKey = (laws) => laws.map((law) => `${law.row}${law.local ? 'l' : ''}:${law.terms.map(({ store }) => `${store.rate ? 'c' : 's'}${store.index}`).join(',')}`).join(';');

export function planOf(model, laws, J = model.layout.stencils.J, fixed = [], border = 0) {
  const L = model.layout;
  return compileOperator({
    sizes: L.sizes, border: L.border + border, J, M: L.stencils.M, fixed,
    laws: laws.map((law) => ({ row: law.row, local: law.local, forms: law.terms.flatMap(({ store }) => store.inputs.map((x) => x.form)) })),
  });
}

const ISLAND_RATIO = 1e-8;
// The slow parts (slow-cut.js's witnesses) one Newton run takes as islands: a stretch with two barriers has two. And
// those of a state it returned, by its u, for the refinement of that state.
const MAX_SLOW_PARTS = 8, partsOf = new WeakMap();
// SHARP: the level change, in stepTol, a slow part's balance is held to for a state's promise (the checks allow 10). A
// bound read off the last correction is blind to a part's level as the rows are, so a part it finds RESOLVED·stepTol off
// or more takes the bound away, and the refinement solves for it.
const SHARP = 1e-4;

// What a converged run's finish bounds (the module head's promise). SUPERLINEAR: the most the last full step
// may contract by and still be read as Newton's quadratic finish (slow tails contract by 0.3 or more,
// quadratic finishes by 1e-3 and less); RESOLVED: a correction this far below stepTol bounds the state
// whatever the ratio (a tail contracting by 0.999 still sums to stepTol), and it is what solve's refinement
// runs to. BOUND: the distance promised, in stepTol, a margin over the geometric 1/(1 − SUPERLINEAR).
const SUPERLINEAR = 1e-2, RESOLVED = 1e-3;
export const BOUND = 2;

// Why a converged run's last correction may not bound its distance from the root, or null. The correction is
// blind to an island's level unless the rows it was solved on carry the island's summed balance (a plain
// row's floor admits the island's whole error, so a film behind a barrier can sit 1e-7 RT off after a
// correction of 1e-9). Then it bounds the distance if the iteration was contracting quadratically (the last
// full step by SUPERLINEAR or less), or it is RESOLVED below stepTol, or it is a single correction (no full
// step before it to compare) on a factor that passed its probe, where the first-order estimate |x − x*| ≈ |δ|
// holds.
// → null, or { why, within }: the error the iteration's own ratio gives (RT), null where nothing measures it.
function finishUnbounded(L, ws, replaced, size, finish, regular, stepTol) {
  if (finish.rows === 'plain' && islandsOf(L, ws, replaced, ISLAND_RATIO).length) {
    return { why: 'the state has islands and the last correction was solved on plain rows, which are blind to an island\'s level', within: null };
  }
  if (size <= RESOLVED * stepTol) return null;
  if (finish.ratio !== null) {
    return finish.ratio <= SUPERLINEAR ? null : { why: `the last full step contracted by ${finish.ratio.toPrecision(3)}, not quadratically (at most ${SUPERLINEAR}): its correction ${size.toExponential(2)} RT doesn't bound the tail`, within: finish.ratio < 1 ? size / (1 - finish.ratio) : null };
  }
  return regular ? null : { why: `a single correction of ${size.toExponential(2)} RT with no full step before it, on a factor that failed its probe: nothing measures the tail`, within: null };
}

// A correction at its rows' rounding floor. Newton's correction measures the distance to the root only above
// what the residual's own rounding asks for; below it, it is that rounding through K⁻¹, and no step shrinks
// it. Two tethered couples filling a face to a bare fraction of 2e-15 put their four levels' common mode in
// Σθ = 1 − 2e-15, which an amount's sum holds to an ulp of 1, 5% of the bare fraction: the corrections sit at
// a few hundredths of RT with every row passing, and Newton either runs to its cap or dips under stepTol by
// chance and promises a bound it doesn't have (test/rounding-floor.test.js). floorStall: FLOOR_RUN full steps
// in a row with every row passing, the correction not shrinking (the least of the last two at least half the
// least of the two before: a quadratic or linear finish shrinks, noise doesn't), and not coherent (below).
// roundingFloor: the correction a residual of FLOOR_ULPS ulps of every row's terms (its gross, ws.scale; a
// law's amount's) asks for, all of one sign, through the factor in hand: an estimate of the noise's size, not
// a bound (one sign misses cancellations, so it reads low where it errs). Only on plain rows with no island:
// an island's level is held by leaks far under its rows' gross, so plain rows' rounding floor there is one
// island rows would resolve below (the floating base's), and the refinement takes those. What it changes
// (leasedNewton): nothing while Newton converges, but a run that met the floor (above) says so in place of
// its bound, a correction under stopTol after it being that rounding's; and on the last iteration Newton has,
// rows passing, it takes the state as it stands (every check applying) rather than refuse it. Never earlier:
// a floor estimate is a guess, and a state taken as soon as the floor is met can be one Kirchhoff refuses
// (its currents rounding at equilibrium) where the state Newton goes on to find passes. bounded() doesn't
// refine it: the same plain rows round the same. coherent: whether the last FLOOR_RUN corrections add up,
// their sum over twice the largest. At a rounding floor each correction aims at the root as this evaluation's
// rounding places it, so the next undoes the last one's noise and their sum telescopes to two noises (at most
// twice the largest); a mode creeping toward its root, however slowly, moves one way and they add.
const FLOOR_RUN = 6, FLOOR_ULPS = 4;
// the largest of a list's last n (a loop: a spread into Math.max overflows past ~1e5, guards.test.js)
function largestOf(list, n) {
  let big = 0;
  for (let k = Math.max(0, list.length - n); k < list.length; k++) big = Math.max(big, list[k]);
  return big;
}
function floorStall(sizes) {
  const n = sizes.length;
  return n >= FLOOR_RUN && Math.min(sizes[n - 1], sizes[n - 2]) >= 0.5 * Math.min(sizes[n - 3], sizes[n - 4]);
}
function coherent(recent, sum, norm) {
  if (recent.length < FLOOR_RUN) return true;
  sum.fill(0);
  let largest = 0;
  for (const d of recent) { for (let k = 0; k < sum.length; k++) sum[k] += d[k]; largest = Math.max(largest, norm(d)); }
  return norm(sum) > 2 * largest;
}
function roundingFloor(model, op, plan, ws, laws, targets, negF, atol, opts, norm) {
  const L = model.layout, rhs = new Float64Array(plan.size), out = new Float64Array(plan.size), lawPart = new Float64Array(laws.length), two = new Float64Array(2);
  for (let r = 0; r < L.n; r++) negF[r] = FLOOR_ULPS * Number.EPSILON * ws.scale[r];
  laws.forEach((law, j) => { lawPart[j] = FLOOR_ULPS * Number.EPSILON * Math.max(lawAmount(law, ws, two)[1], Math.abs(targets[j])); });
  plan.packRhs(negF, lawPart, rhs);
  const solved = direction(op, rhs, out, atol, opts);
  return typeof solved === 'string' ? null : norm(out);
}
// The stagnation exit: STAGNATION_RUN iterations in a row (or a quarter of maxIterations, where that is
// more), each with a row failing and its step cut to STAGNATION_DAMPING of the full one or less (maxStep's
// cut not counted: that is a long step taken, not a short one) or refused, over which the worst residual
// (against its tolerance) didn't fall by STAGNATION_FALL, end Newton with a reason. The window is twice the
// longest such run seen in a Newton run that went on to converge: 28 iterations, the open base held at its
// emitter's current from 0.2 V, cold, λ 5e-4 to 2e-3 with its worst row's residual barely falling, then a
// full step and a quadratic finish (test/drives.test.js holds it; a window under 29 stops it). At 56 most
// runs that would reach the cap stop early, and none that converge. A cut of 1/4 would count electrode cold
// solves that converge after 33 to 42 such iterations. Not stopped, by design: maxStep's creep (a 500 RT
// correction taken 10 RT at a time) and full steps that walk a level 2 RT an iteration toward an exhausted
// concentration with the worst ratio pinned (a Stefan cell past its limit, which can converge after a long
// walk at a concentration of 1e-130 of the bulk's): nothing local tells such a walk from one whose root is at
// infinity. The ratio clause keeps a heavily damped run that is still reducing its residual.
const STAGNATION_RUN = 56, STAGNATION_DAMPING = 1 / 16, STAGNATION_FALL = 2;
// A run that runs a species toward zero concentration: where Newton ends at its iteration cap or on a step
// that overflows, the species whose least concentration over its boxes (over its most in the device) fell
// most since the run's start, if it fell by a factor of at least 1000 (diagnostics.runaway: { species, box,
// from, to }, the two ratios). A Stefan cell past its limiting current runs its depleted end's Li⁺ down some
// thirty decades in one run, and a ramp would then try the same target from nearer again and again (the drive
// ramp below bisects below such a target and tries it once more only from the bisection's floor). The factor
// separates the two kinds of failure: a ramp step whose every run fails this way falls by 1e-11 or more,
// while steps that fail at the cap or by an overflow for other reasons (a switch held past its fold, its runs
// at a stretch's law) fall by less than tenfold. It names what Newton did, not that there is no root: the
// ramp's bisection below it is what looks for one.
const RAMP_FLOOR = 1e-4, ISLAND_TRIAL = 60, ISLAND_FLOOR = 4e-3;
const floorWords = ({ from, correction, rounding }, dipped, stopTol) => `the correction stalled from iteration ${from} at up to ${correction.toExponential(2)} RT with every row passing, its steps undoing each other, within what the rows' rounding alone asks for (${rounding.toExponential(2)} RT, from ${FLOOR_ULPS} ulps of each row's terms): ` +
  (dipped ? `its last correction, under ${stopTol.toExponential(0)}, is that rounding's too and bounds nothing; ` : '') + `the state is resolved to that, not to ${stopTol.toExponential(0)}`;

const islandsKey = (islands) => islands.map(({ pin, rows, weights }) => `${pin}/${rows.join(',')}${weights ? `*${weights.join(',')}` : ''}`).join(';');

// (a terminal's row read at a cut: terminal-cuts.js)
// Newton's rows, transformed: island rows (islandBorder) and each terminal's row at its cut
// (terminalCuts), or the plain rows where there are neither. The border: the islands' levels, then
// the cut terminals' voltages.
function rowPlan(model, laws, islands, cutTerminals, ws, held) {
  const L = model.layout, n = L.n;
  // each cut terminal's cut: the least summed conductance of the channels its row's weights leave
  const cuts = chooseCuts(model, cutTerminals, ws, n + islands.length);
  if (!islands.length && !cuts.length) return undefined;
  // (its structure: the laws', the islands' and the cuts' places; leased)
  const key = `rows ${lawsKey(laws)} | ${islandsKey(islands)} | ${cuts.map((cut) => `${cut.t}@${cut.at}`).join(';')}`;
  return leased(model, key, held, () => makeRowPlan(model, laws, islands, cuts));
}
export function makeRowPlan(model, laws, islands, cuts) {
  const L = model.layout, n = L.n, { transform: islandT, pins: islandPins } = islandBorder(n, 0, islands);
  const read = cutStencils(L, cuts), J = L.stencils.J.map((st, j) => ({ ...st, scatter: islandT(read[j]) }));
  const pins = [...islandPins, ...cutPins(cuts)];
  const plan = planOf(model, laws, J, pins, islands.length + cuts.length);
  const fixed = new Float64Array(pins.length).fill(1);
  const nb = islands.length + cuts.length;
  const balance = new Float64Array(n + nb), sums = islands.map(() => new Float64Array(2)), two = new Float64Array(2);
  const rates = islands.map(() => []), sensitivities = Array.from({ length: nb }, () => []);
  for (const c of L.channels) {
    if (c.carries !== 'species') continue;
    const ends = c.ends.filter(e => e.row < n);
    const scatter = islandT(form(ends.map(e => e.row), ends.map(e => e.nu)));
    scatter.slots.forEach((row, k) => { if (row >= n && row < n + islands.length) rates[row - n].push([c, scatter.weights[k]]); });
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
    // a cut terminal's row: −(the charge its weighted channels carry), with the same signs as −F
    for (const cut of cuts) {
      two[0] = two[1] = 0;
      let gross = 0, slope = 0;
      for (const [c, w] of cut.channels) {
        const rate = c.slot >= 0 ? u[c.slot] : ws.rate[c.index];
        addTerm(two, -w, rate, c.slot >= 0 ? uLo[c.slot] : 0);
        gross += Math.abs(w * rate);
      }
      balance[cut.ts] = 0;
      balance[cut.row] = two[0] + two[1];
      if (!atol) continue;
      for (const [j, w] of sensitivities[cut.row - n]) slope += w * Math.abs(ws.coefJ[j]);
      atol[cut.ts] = opts.atolRT;
      atol[cut.row] = rowFloor(gross, slope, opts.rtol, opts.atolRT) || Number.MIN_VALUE;
    }
    plan.packRhs(balance, lawResidual, rhs);
  }
  return { plan, fixed, pack, islands: islands.length > 0, cuts: cuts.map((cut) => ({ terminal: cut.terminal, between: [cut.at, cut.at + 1] })) };
}

export function lawSlopes(laws, ws) {
  const out = [];
  for (const law of laws) for (const { store, weight } of law.terms) for (let k = 0; k < store.inputs.length; k++) out.push(weight * ws.slopes[store.offset + k]);
  return out;
}

// the drive sample: a held voltage's V̂, a source's behind its resistance, a held current's I/F
const vhat = (model, controls) => model.driveSample(controls);

// Residuals against their tolerances: the worst row, the laws' residuals, and whether all pass.
// (its limits are the layout's scratch, made once; its law residuals are its own, kept by the caller)
const measureScratch = new WeakMap(), measureTwo = new Float64Array(2);
function measure(model, ws, laws, targets, replaced, opts) {
  const L = model.layout, { F, scale } = ws, two = measureTwo;
  let limits = measureScratch.get(L);
  if (!limits) measureScratch.set(L, (limits = new Float64Array(L.n)));
  floors(L, ws, opts, limits);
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

// The discarded balance of each law, which must telescope at a solution: within the summed floors (floors(),
// each row's tolerance in Newton's test) of the rows its combination adds up, since it is their sum less the
// law's. (Their own floors, rtol of each row's terms, fall short where a row's floor is lent: a sealed
// solvent that alone takes room, its balance rows fed by the velocity alone, has terms that are the rounding
// in v.)
const telescopeScratch = new WeakMap();
function telescopes(model, ws, laws, opts) {
  const L = model.layout, D = model.facts;
  let limits = telescopeScratch.get(L);
  if (!limits) telescopeScratch.set(L, (limits = new Float64Array(L.n)));
  if (laws.length) floors(L, ws, opts, limits);
  for (const law of laws) {
    let size = 0;
    // (the balance rows of the law's stretches, in row order)
    const rows = [];
    for (const [s, w] of law.w) if (s < D.ns) for (const r of D.stretches.lists[s]) if (L.rowKind[r] === 'balance') rows.push([r, w]);
    rows.sort((a, b) => a[0] - b[0]);
    for (const [r, w] of rows) size += Math.abs(w) * limits[r];
    // (a terminal's charge in the law, its row the terminal's: that row's own floor)
    if (law.stretch < 0) size += opts.rtol * ws.scale[law.row] + opts.atolRT * ws.rowJ[law.row];
    if (!(Math.abs(ws.F[law.row]) <= size * Math.max(1, Math.abs(law.stretch >= 0 ? weightOf(law.w, law.stretch) : 1)) + Number.MIN_VALUE)) {
      return { row: L.keys[law.row], F: ws.F[law.row], limit: size };
    }
  }
  return null;
}

// The telescoping check at a state, as newton() makes it at its end, after plant(ws, laws) has had its say: {
// laws, bad } (bad as telescopes'). For a test that plants a source in a law's discarded balance and sees it
// refused (test/stefan-frame.test.js: no device is known to fail it)
export function telescopesAt(model, state, plant = () => {}, options = {}) {
  const opts = { ...OPTIONS, ...options }, ws = workspace(model);
  evaluate(model, state.u, state.uLo, state.driveSample, ws);
  const laws = lawsOf(model, model.drive(state.controls ?? {}), stateFacts(model.layout, model.facts, ws).amounts, ws.amount);
  plant(ws, laws);
  return { laws, bad: telescopes(model, ws, laws, opts) };
}

// Whether an evaluation is finite: every residual row and every operator coefficient.
function finite(ws) {
  const { F, coefJ, amount } = ws;
  for (let k = 0; k < F.length; k++) if (!Number.isFinite(F[k])) return false;
  for (let k = 0; k < coefJ.length; k++) if (!Number.isFinite(coefJ[k])) return false;
  for (let k = 0; k < amount.length; k++) if (!Number.isFinite(amount[k])) return false;
  return true;
}

// Kirchhoff at a steady state, the charge-weighted sum of every balance: the terminals' currents add to zero,
// to kirchhoffTol of their sizes plus ten times what the last Newton correction would still move them by (an
// a posteriori estimate of how well they're known: tiny where they're converged, and blind, like the
// factorization, to the mode an island's level lives in, which is what this check is for), plus what the
// state itself leaves unknown in each supply's rate (its rounding, below). Each row can pass its own test
// while a part of the device whose level only leaks set (an island: a floating base behind minority-carrier
// layers, its leaks 1e-24 of its own conductance) sits wherever the start left it; then the sum doesn't, and
// the solve says so. (The rounding term: a cell at rest whose held supply runs ~0.3 mol/(m²·s) one way at
// levels of 174 RT reads its currents' rounding, ~1e-28 A/m², which no correction explains. A floor of ε of
// each supply's one-way rate would blind the islands this check exists for, a charged well's 1e-17 A/m²
// beside one-way supplies of 1e6 A/m². Where an island's leaks are under it, the stretches' balance sees it
// instead.) A reason, or null.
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
  // and what the state leaves unknown in each supply's rate: its rounding
  let round = 0;
  for (const c of L.channels) {
    for (const { h, nu } of c.readback) {
      const rb = L.readbacks[h];
      if (rb.kind === 'supply' && rb.gauge !== 0) round += F * Math.abs(rb.gauge * nu) * rounding(c, u, ws);
    }
  }
  let sum = 0, size = 0, floor = 0;
  for (let t = 0; t < I.length; t++) { sum += I[t]; size += Math.abs(I[t]); floor += Math.abs(dI[t]); }
  if (Math.abs(sum) <= opts.kirchhoffTol * size + 10 * floor + round) return null;
  return `Kirchhoff fails at the converged rows: the terminal currents ${Array.from(I, (v) => v.toExponential(4)).join(', ')} ${U(model).current} add to ${sum.toExponential(3)}, ` +
    `where the state knows them to ${(opts.kirchhoffTol * size + 10 * floor + round).toExponential(1)}. ${ISLAND_ADVICE}`;
}

// What a refusal of a part only leaks reach can tell its user (Kirchhoff's and the cuts')
const ISLAND_ADVICE = 'A part of the device whose level only weak leaks set (an island: a floating region, a well behind barriers, ' +
  'a face that all but blocks) sits where the start left it, and no row\'s own test can see it. Solve toward this drive from a ' +
  'solved state nearby (solve({ from, V })), in smaller steps, or give that part a path that sets its level';

// What a channel's rate is known to at the state it was evaluated at, the state taken as exact:
// its inputs are summed from the state's two words, each product and partial sum keeping its rounding
// (kernels/sum.js addTerm), so each input is good to about ε² of the terms it sums, and the rate moves
// by its slope times that; and the law's own arithmetic rounds the rate to a few ε of itself. A
// multiplier (a slot) is the state itself. (Drive terms aren't counted: a held drop is of the size
// of the levels it holds apart, inside the 4.)
function rounding(c, u, ws) {
  const eps2 = Number.EPSILON * Number.EPSILON;
  if (c.slot >= 0) return 4 * eps2 * Math.abs(u[c.slot]);
  let d = 0;
  for (let k = 0; k < c.inputs.length; k++) {
    const x = c.inputs[k];
    let terms = Math.abs(x.constant);
    for (let j = 0; j < x.form.slots.length; j++) terms += Math.abs(x.form.weights[j] * u[x.form.slots[j]]);
    d += Math.abs(ws.slopes[c.offset + k]) * terms;
  }
  return 4 * eps2 * d + 4 * Number.EPSILON * Math.abs(ws.rate[c.index]);
}

// How much the last correction δ would still move a channel's rate: its slot's change, or its
// slopes along δ, plus that product's own rounding. δ is a double vector, so where it carries a
// large common part (a law's round-off moving a closed region's level as one) its differences
// are known only to ulp(δ), and a slope times a difference of δ is known no better.
// (its terms flat, termsOf: each input's slope index, weight and slot in the inputs' and forms' order,
// the same products summed in the same order; memoized within one identitiesAt, whose ws and delta
// are fixed: memo.call)
function drift(c, ws, delta) {
  if (c.slot >= 0) return Math.abs(delta[c.slot]) * (1 + 4 * Number.EPSILON);
  const e = termsOf(c);
  if (e.call === memo.call) return e.drift;
  const { slope, weight, slot } = e, slopes = ws.slopes;
  let d = 0, size = 0;
  for (let q = 0; q < slope.length; q++) {
    const t = slopes[slope[q]] * weight[q] * delta[slot[q]];
    d += t; size += Math.abs(t);
  }
  const v = Math.abs(d) + 4 * Number.EPSILON * size;
  if (memo.call) { e.call = memo.call; e.drift = v; }
  return v;
}
// Each channel's input terms, flat (drift's), and those on a level or φ̂ slot (its conductance: levelReach,
// cuts and slowGroups), once per channel: walked through the inputs and forms at every check, they would cost
// a third of a warm solve.
const channelTerms = new WeakMap(), memo = { call: 0 };
let calls = 0;
function termsOf(c) {
  let e = channelTerms.get(c);
  if (e) return e;
  const slope = [], weight = [], slot = [], levelSlope = [], levelWeight = [];
  c.inputs.forEach((x, k) => {
    for (let j = 0; j < x.form.slots.length; j++) { slope.push(c.offset + k); weight.push(x.form.weights[j]); slot.push(x.form.slots[j]); }
  });
  e = { slope: Int32Array.from(slope), weight: Float64Array.from(weight), slot: Int32Array.from(slot), levelSlope, levelWeight, levels: null, call: 0, drift: 0 };
  channelTerms.set(c, e);
  return e;
}
// a channel's terms on a level or φ̂ slot, in the inputs' and forms' order (the layout's kinds)
function levelTermsOf(L, c) {
  const e = termsOf(c);
  if (!e.levels) {
    const s = [], w = [];
    c.inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (L.kind[x.form.slots[q]] === 'level' || L.kind[x.form.slots[q]] === 'phi') { s.push(c.offset + j); w.push(x.form.weights[q]); } });
    e.levels = { slope: Int32Array.from(s), weight: Float64Array.from(w) };
  }
  return e.levels;
}
// What a part holds, Σ by(row)·amount over its rows, and the node where it holds most.
function heldIn(L, rows, by, ws) {
  const its = new Set(rows);
  let amount = 0, most = 0, node = L.node[rows[0]];
  for (const st of L.stores) {
    if (!its.has(st.row)) continue;
    const a = by(st.row) * Math.abs(ws.amount[st.index]);
    amount += a;
    if (Math.abs(a) > most) { most = Math.abs(a); node = L.node[st.row]; }
  }
  return { amount, node };
}
// How long the slowest of the parts a state was solved for takes to come to rest there: { time (s), species, node }, or null.
// solve(i) → the change of every level for one mol/(m²·s) more into part i, from the run's last factor; what that puts in the
// part (its amounts in a dilute one's share, dc = c·dη) is the time one such flow takes to set it.
function slowestPart(L, islands, parts, ws, solve) {
  let slowest = null;
  for (const { rows, weights } of parts) {
    const i = islands.findIndex((isl) => isl.rows === rows), x = i < 0 ? null : solve(i);
    if (!x) continue;
    const of = new Map(rows.map((r, k) => [r, weights ? weights[k] : 1])), { amount } = heldIn(L, rows, (r) => of.get(r) * x[r], ws), time = Math.abs(amount);
    if (Number.isFinite(time) && !(slowest?.time >= time)) slowest = { time, species: [...new Set(rows.map((r) => L.species[r]))], node: heldIn(L, rows, (r) => Math.abs(of.get(r)), ws).node };
  }
  return slowest;
}

// A slow part in words, from its witness: whose levels, where, what feeds it and what crosses out of it, and how long its
// balance takes at that rate to change what it holds. → { reason, fault } (refusals.js: species by index, the node
// where it holds most, its time)
function slowWords(model, { rows, weights, cut, gap, allowed }, ws) {
  const L = model.layout, { channels, rate } = incidence(L), of = new Map(rows.map((r, k) => [r, weights[k]])), flux = U(model).flux;
  let lo = Infinity, hi = -Infinity;
  const heft = new Map(rows.map((r) => [L.species[r], of.get(r)])), { amount, node } = heldIn(L, rows, (r) => Math.abs(of.get(r)), ws);
  for (const r of rows) { lo = Math.min(lo, L.node[r]); hi = Math.max(hi, L.node[r]); }
  // (what the cut leaves, by process: the largest of those that feed it and of those that pass out of it)
  const feeds = new Map(), leaks = new Map();
  for (const [j, a] of cut) {
    const c = channels[j], passes = c.rows.length === 2 && L.species[c.rows[0]] === L.species[c.rows[1]], to = passes ? leaks : feeds, name = passes ? c.id : c.record;
    to.set(name, (to.get(name) ?? 0) + a * rate[j]);
  }
  const say = (map) => [...map].sort((a, b) => Math.abs(b[1]) - Math.abs(a[1])).slice(0, 4).map(([name, r]) => `${name} ${r.toExponential(2)}`).join(', ');
  const species = [...heft.keys()], whom = species.map((i) => `${heft.get(i) === 1 ? '' : heft.get(i) === -1 ? '−' : `${heft.get(i)} `}${speciesLabel(model.spec, i)}`).join(' + ').replaceAll('+ −', '− ');
  const time = amount / Math.abs(gap);
  return {
    fault: { kind: 'slow', species, node, time },
    reason: `a part of the device doesn't come to rest at the converged rows: ${whom}, between ${nodeWords(model.spec, lo)} and ${nodeWords(model.spec, hi)}, taken together, so that every fast process inside it cancels. ` +
      `What is left to feed it, ${feeds.size ? say(feeds) : 'nothing'}, and what passes in and out of it, ${leaks.size ? say(leaks) : 'nothing'}, add to ${gap.toExponential(3)} ${flux}, where a steady state's add to 0 and this one knows them to ${allowed.toExponential(1)}. ` +
      `Its levels sit where the start left them: at that rate it takes ${time.toExponential(1)} s to change what it holds. Over a time well short of that advance shows it, starting from c0; or make what feeds it, or what holds it apart, faster`,
  };
}

const rateOf = (c, u, ws) => (c.slot >= 0 ? u[c.slot] : ws.rate[c.index]);
// the units a refusal names: densities planar, totals through a cross-section (definition.js geometry)
const U = (model) => (model.spec.geometry && model.spec.geometry.type !== 'planar' ? { flux: 'mol/s', current: 'A' } : { flux: 'mol/(m²·s)', current: 'A/m²' });

// A channel's rate is known no better than a level change of atolRT across it moves it (the unit Newton's row
// test admits, in thermal units of each row's sensitivity): its conductance to the levels and φ̂ it reads,
// times atolRT. A multiplier's (a slot) is its slot's own drift alone. (Without it the floors below would be
// only what the last correction still moves a rate by, which is 0 where that part of the state was converged
// before the iteration began, and a warm start would be refused on its reactions' same-signed rounding.)
function levelReach(L, c, ws, opts) {
  if (c.slot >= 0 || !c.law) return 0;
  const { slope, weight } = levelTermsOf(L, c), slopes = ws.slopes;
  let g = 0;
  for (let q = 0; q < slope.length; q++) g += Math.abs(slopes[slope[q]] * weight[q]);
  return opts.atolRT * g;
}

// Per stretch: transfers telescope, so the sum of a stretch's balance rows is its row of B times its columns'
// rates (reactions, exchanges), which a steady state zeroes; measured against the same a posteriori floor as
// Kirchhoff, with each rate's level reach (levelReach). It sees a slow mode in a neutral species (an isomer
// reaction too slow to resolve, frozen where it began) and a dilute tracer under a large current, which carry
// no charge for Kirchhoff to see.
function stretchBalance(model, u, ws, delta, opts) {
  const L = model.layout, D = model.facts, ns = D.stretches.lists.length;
  const sum = new Float64Array(ns), size = new Float64Array(ns), floor = new Float64Array(ns);
  for (const { channel: c, col } of D.columns) {
    // (col is its declared, integer stoichiometry; its rate acts through its scale, a face's cross-section)
    const r = rateOf(c, u, ws) * c.scale, d = (drift(c, ws, delta) + levelReach(L, c, ws, opts)) * c.scale;
    for (const [s, v] of col) { if (s < ns) { sum[s] += v * r; size[s] += Math.abs(v * r); floor[s] += Math.abs(v) * d; } }
  }
  for (let s = 0; s < ns; s++) {
    if (!(Math.abs(sum[s]) <= opts.kirchhoffTol * size[s] + 10 * floor[s])) {
      return `the stretch of ${L.keys[D.stretches.lists[s][0]]} doesn't balance at the converged rows: its reactions and exchanges add to ${sum[s].toExponential(3)} of ${size[s].toExponential(3)} ${U(model).flux}. ` +
        'A mode too slow for each row\'s test to see (a reaction too slow to resolve, a part only leaks reach)';
    }
  }
  return null;
}

// Per chain (a stretch's rows along its transfers): between sources a 1D stretch carries one flux, so every
// transfer is a cut measuring it, each at its own resolution (its rounding, what the last correction would
// still move it by, and what a level change of stepTol across it would). Each cut must agree with the
// best-resolved one, the sources on the rows between them added; and the best must agree with the chain's two
// ends, which are cuts too and exact ones (nothing crosses the end of a stretch: the flux through a cut is
// the sources on its upstream rows, and minus those downstream; an exchange with a held box is a source on
// its row). The sources between two cuts are summed directly, each with its own magnitude, never as a
// difference of running totals, which would carry ε of everything upstream (a lead's round-off, under which
// two barriers' fluxes many times apart would pass). This sees a charged well behind barriers that only leaks
// reach (its two barriers' fluxes decades apart), and a dead end behind one barrier (no second sharp cut, but
// its far end).
function cuts(model, u, ws, delta, opts, vres) {
  const L = model.layout, D = model.facts, eps = 4 * Number.EPSILON;
  // (each row's sources, their magnitude and their drift, by row; rows a chain names that no column feeds
  // read 0)
  const { source, magnitude, sourceDrift } = rowSums(L, D);
  for (const { channel: c } of D.columns) {
    const r = rateOf(c, u, ws), d = drift(c, ws, delta), rows = c.rows, nu = c.nu;
    for (let j = 0; j < rows.length; j++) {
      const row = rows[j];
      source[row] += nu[j] * r;
      magnitude[row] += Math.abs(nu[j] * r);
      sourceDrift[row] += Math.abs(nu[j]) * (d + eps * Math.abs(r));
    }
  }
  // (a velocity's resolution by the rows that read it, where a flow row is fed by it alone: a flux c·v
  // through a cut is known to |∂rate/∂v|·res_v, row-floor.js. A solvent that alone takes room, sealed,
  // carries c_S·v, 0 at one cut and 1e-31 of rounding at another, its level conductance ∝ v nothing)
  for (const chain of D.chains) {
    if (!chain || chain.edges.length < 1) continue;
    const m = chain.edges.length, N = new Float64Array(m), sigma = new Float64Array(m);
    const g = new Float64Array(m); // each cut's conductance per RT of level across it (a multiplier's: ∞)
    for (let k = 0; k < m; k++) {
      for (const { channel: c, sign } of chain.edges[k]) {
        const r = rateOf(c, u, ws);
        N[k] += sign * r;
        // (each in N's units: sign is the scattered ν, a cross-section's total; the rate and its slopes are
        // per area. Per area, the cut's conductance would be 1/a too wide through a small section and a too
        // tight through a large one)
        sigma[k] += Math.abs(sign) * (drift(c, ws, delta) + eps * Math.abs(r));
        if (c.slot >= 0) g[k] = Infinity;
        else {
          const { slope, weight } = levelTermsOf(L, c);
          for (let q = 0; q < slope.length; q++) g[k] += Math.abs(sign * ws.slopes[slope[q]] * weight[q]);
          if (vres.size) c.inputs.forEach((x, j) => x.form.slots.forEach((v, q) => { if (vres.has(v)) sigma[k] += Math.abs(sign * ws.slopes[c.offset + j] * x.form.weights[q]) * vres.get(v); }));
        }
      }
    }
    // the sources on each of the chain's rows (chain order), gathered: span(a, b) sums rows a … b directly
    const rows = chain.rows, P = new Float64Array(m + 1), Mg = new Float64Array(m + 1), Dr = new Float64Array(m + 1);
    for (let j = 0; j <= m; j++) { const row = rows[j]; if (row !== undefined) { P[j] = source[row]; Mg[j] = magnitude[row]; Dr[j] = sourceDrift[row]; } }
    const span = (a, b) => {
      let p = 0, mag = 0, dr = 0;
      for (let j = a; j <= b; j++) { p += P[j]; mag += Mg[j]; dr += Dr[j]; }
      return [p, mag, dr];
    };
    // A cut resolves the flux to its σ, and a disagreement that a level change of stepTol across
    // the two cuts would absorb is no disagreement: a state can't be held to more than that. So the
    // reference is the cut with the least of σ + stepTol·g, and every other must agree with it to
    // ten times both (where a cut is a barrier, e^−88 of a segment's conductance, nothing absorbs a
    // gap; in a closed region at rest, 1e-32 between two ordinary cuts is nothing).
    const res = new Float64Array(m);
    for (let k = 0; k < m; k++) res[k] = sigma[k] + opts.stepTol * g[k];
    let best = 0;
    for (let k = 1; k < m; k++) if (res[k] < res[best]) best = k;
    if (!Number.isFinite(res[best])) continue;
    const fail = (what) => `the flux of ${L.keys[chain.rows[0]]}'s stretch isn't one flux at the converged rows: ${N[best].toExponential(3)} ${U(model).flux} at its best-resolved cut, ${what}. ` +
      ISLAND_ADVICE;
    // (k < best: the sources on rows k+1 … best, each k's sum from its own first row; k > best: rows best+1 …
    // k, one sum grown a row at a time, the same additions in the same order as each summed anew, so the
    // check stays linear in the chain's length)
    let p = 0, mag = 0, dr = 0;
    for (let k = 0; k < m; k++) {
      if (k === best) continue;
      if (k < best) {
        p = 0; mag = 0; dr = 0;
        for (let j = k + 1; j <= best; j++) { p += P[j]; mag += Mg[j]; dr += Dr[j]; }
      } else {
        if (k === best + 1) { p = 0; mag = 0; dr = 0; }
        p += P[k]; mag += Mg[k]; dr += Dr[k];
      }
      const lo = Math.min(k, best), hi = Math.max(k, best); // N_hi − N_lo: the sources on rows lo+1 … hi
      const gap = Math.abs((N[hi] - N[lo]) - p), tol = 10 * (res[k] + res[best] + dr) + eps * mag;
      if (opts.traceCuts) opts.traceCuts({ k, best, N: N[k], Nbest: N[best], sigma: sigma[k], sigmaBest: sigma[best], gap, tol });
      if (!(gap <= tol)) return fail(`${N[k].toExponential(3)} at another, the sources between them ${(k > best ? p : -p).toExponential(3)}`);
    }
    const [pa, maga, dra] = span(0, best), [pb, magb, drb] = span(best + 1, m);
    if (!(Math.abs(N[best] - pa) <= 10 * (res[best] + dra) + eps * maga)) return fail(`the sources upstream of it ${pa.toExponential(3)}`);
    if (!(Math.abs(N[best] + pb) <= 10 * (res[best] + drb) + eps * magb)) return fail(`the sources downstream of it, to the stretch's end, ${(-pb).toExponential(3)}`);
  }
  return null;
}
// cuts' sums by row, zeroed for each call (a scratch per layout: the identities aren't re-entered)
const rowScratch = new WeakMap();
function rowSums(L, D) {
  let s = rowScratch.get(L);
  if (!s) {
    let size = 0;
    for (const { channel: c } of D.columns) for (const row of c.rows) size = Math.max(size, row + 1);
    for (const chain of D.chains) if (chain) for (const row of chain.rows) size = Math.max(size, row + 1);
    s = { source: new Float64Array(size), magnitude: new Float64Array(size), sourceDrift: new Float64Array(size) };
    rowScratch.set(L, s);
  }
  s.source.fill(0); s.magnitude.fill(0); s.sourceDrift.fill(0);
  return s;
}

// Per process (a reaction's channels wherever they run, a terminal's exchanges of one species: driveFacts'
// groups), each conserved combination w of every other column changes at exactly Σ (w·col_c)·r_c over the
// process's own channels, which a steady state must make zero. Judged against those terms' own gross and
// their own drift and level reach, so a fast column elsewhere in the stretch (which w cancels) can't cover a
// slow one: a reaction too slow to resolve beside a fast partner in its stretch, where the stretch's balance
// passes under the partner's drift with every node consuming B.
function groupBalance(model, u, ws, delta, opts, drive) {
  for (const group of drive.groups) {
    if (!group.combinations.length) continue;
    // (through each one's scale: its coefficients are its declared stoichiometry's)
    const rates = group.members.map(({ channel: c }) => rateOf(c, u, ws) * c.scale), drifts = group.members.map(({ channel: c }) => (drift(c, ws, delta) + levelReach(model.layout, c, ws, opts)) * c.scale);
    for (const coefficients of group.combinations) {
      let sum = 0, size = 0, floor = 0;
      coefficients.forEach((v, k) => { sum += v * rates[k]; size += Math.abs(v * rates[k]); floor += Math.abs(v) * drifts[k]; });
      if (!(Math.abs(sum) <= opts.kirchhoffTol * size + 10 * floor)) {
        const c = group.members[0].channel;
        const what = group.key.startsWith('reaction') ? 'the reaction' : group.key.startsWith('exchange') ? 'the supply' : 'the process';
        return `${what} of ${c.record} › ${c.id} (with its ${group.members.length - 1} like it) doesn't come to rest at the converged rows: a combination only it changes moves at ${sum.toExponential(3)} of ${size.toExponential(3)} ${U(model).flux}. ` +
          'A mode too slow for each row\'s test to see (a reaction too slow to resolve, a part only leaks reach)';
      }
    }
  }
  return null;
}

// Slow processes together, judged where they run. Channels with the same column over the stretches (a
// reaction at the nodes of one set of stretches, an exchange) are one class, its conductance the sum of
// theirs (Σ
// ∂rate/∂level| over each channel's inputs; a multiplier's is ∞), so a reaction slow in one film and fast in
// another is two classes, each judged at its own place. The classes are split into slow and fast at every gap
// of more than 100× between their sorted conductances, and through a run without one at least every 100× (a
// ladder up from the slowest), and below any ideal link (within a band of 100× the fast ones' level reach,
// atolRT of their conductance, hides no affinity above 1e-11 RT of a slow one; any split gives an identity a
// steady state satisfies, so more splits refuse nothing that is steady). At each split the fast classes
// conserve the combinations w with w·col = 0: a fast transfer (−a on one stretch, +a on another) joins its
// two stretches into one pool, a fast class with one end (a source, an exchange with a held terminal, whose
// voltage is free) opens its pool, and any other fast class leaves its pool to an exact null space of that
// pool's own rows (pools of up to MAX_POOL stretches; a larger one refuses the state, with that as its
// reason). Each closed pool's combination (weight 1 on its stretches, or the exact basis) changes at Σ
// (w·col)·r over the slow classes alone, which a steady state must make zero, judged against those slow
// terms' gross and their own drift and level reach: a fast class never enters it, so its reach can't cover a
// slow mode. It sees what no single process's combination can: A ⇌ B and A ⇌ C both slow beside a fast B ⇌ C,
// A held, leave no combination of either reaction alone, while B + C is the pair's; and, being local, a film
// where the A reactions are slow beside one where they are fast (classes as whole processes summed over the
// grid would miss it). What it does not see: "local" is per stretch, and a stretch runs through any barrier.
// A slow mode behind a barrier inside one stretch (B and C present in a middle layer at μ° + 60 RT, the A
// reactions slow on one side and fast on the other: one class, film 3's conductance) passes here, and is
// slow-cut.js's to find. Cost: linear in the
// classes and stretches per split (union-find); splits about one per 100× of the conductances' range.
const MAX_POOL = 256, basisCache = new WeakMap(), classCache = new WeakMap();
// The drive's channels by class, each class's column, members and first process's key, in first-seen
// order (a function of the drive's groups alone)
function classesOf(groups) {
  let list = classCache.get(groups);
  if (list) return list;
  const classes = new Map();
  for (const G of groups) {
    for (const { channel: c, col } of G.members) {
      // (a process with no column changes no stretch and no terminal's charge: a reaction at a held
      // node, all its participants held and its charge to the terminal summing to zero, e⁻ + h⁺ → 0 at
      // an ohmic contact. It belongs to no pool, slow or fast; as a fast class it read col[0] of nothing)
      if (!col.size) continue;
      const key = [...col].sort((a, b) => a[0] - b[0]).map(([r, v]) => r + ':' + v).join(' ');
      let cls = classes.get(key);
      if (!cls) classes.set(key, (cls = { col: [...col], members: [], key: G.key }));
      cls.members.push(c);
    }
  }
  list = [...classes.values()];
  classCache.set(groups, list);
  return list;
}
function slowGroups(model, u, ws, delta, opts, drive) {
  const L = model.layout, D = model.facts, rows = D.ns + D.nt, groups = drive.groups;
  // (the classes are the drive's, kept per drive: built once, each member's conductance summed here in the
  // members' order)
  const list = classesOf(groups).map(({ col, members, key }) => {
    let g = 0;
    for (const c of members) {
      if (c.slot >= 0 || !c.law) g = Infinity;
      else { const { slope, weight } = levelTermsOf(L, c); for (let q = 0; q < slope.length; q++) g += Math.abs(ws.slopes[slope[q]] * weight[q]) * c.scale; }
    }
    return { col, g, members, key };
  });
  if (list.length < 3) return null; // (one or two classes: the stretch and process identities have them)
  for (const cls of list) {
    cls.rate = 0; cls.size = 0; cls.floor = 0;
    for (const c of cls.members) {
      const r = rateOf(c, u, ws) * c.scale; // (through its cross-section: col is its declared stoichiometry)
      cls.rate += r; cls.size += Math.abs(r); cls.floor += (drift(c, ws, delta) + levelReach(L, c, ws, opts)) * c.scale;
    }
  }
  const sorted = [...new Set(list.map((c) => c.g).filter(Number.isFinite))].sort((a, b) => a - b);
  // the splits: at every gap of more than 100×, and through a run with no such gap at least every 100× (a
  // ladder from the slowest class up), so classes filling the decades between a slow pair and its fast
  // partner, unrelated chemistry included, can't leave the pair unjudged; and one below any ideal link (a
  // class at ∞), which every finite class is then slower than
  const levels = [];
  for (let k = 0, anchor = sorted[0]; k + 1 < sorted.length; k++) {
    if (sorted[k + 1] > 100 * anchor) { levels.push(sorted[k]); anchor = sorted[k + 1]; }
  }
  if (sorted.length && list.some((c) => c.g === Infinity) && levels.at(-1) !== sorted.at(-1)) levels.push(sorted.at(-1));
  const parent = new Int32Array(rows), open = new Uint8Array(rows), general = new Uint8Array(rows);
  const find = (a) => { while (parent[a] !== a) a = parent[a] = parent[parent[a]]; return a; };
  for (const t of levels) {
    // (a terminal's charge row opens its pool: a held voltage's current is free, a held current's
    // is the terminal row's, not the slow processes')
    for (let r = 0; r < rows; r++) { parent[r] = r; open[r] = r >= D.ns ? 1 : 0; general[r] = 0; }
    const fast = list.filter((c) => c.g > t), slow = list.filter((c) => c.g <= t);
    const union = (a, b) => { a = find(a); b = find(b); if (a !== b) { parent[b] = a; open[a] |= open[b]; general[a] |= general[b]; } };
    for (const c of fast) {
      if (c.col.length === 1) open[c.col[0][0]] = 1;
      else if (c.col.length === 2 && c.col[0][1] === -c.col[1][1]) union(c.col[0][0], c.col[1][0]);
      else { for (let k = 1; k < c.col.length; k++) union(c.col[0][0], c.col[k][0]); general[find(c.col[0][0])] = 1; }
    }
    // (open after the unions: a pool is open if any of its stretches is)
    for (let r = 0; r < rows; r++) if (open[r]) open[find(r)] = 1;
    // each slow class's change of each closed pool it touches: for a pool with weight 1 on its
    // stretches, the sum of the class's entries there; a general pool's classes kept for its basis
    const acc = new Map(), touching = new Map(); // root → [sum, size, floor]; root → classes
    for (const c of slow) {
      const per = new Map();
      for (const [r, x] of c.col) { const q = find(r); if (!open[q]) per.set(q, (per.get(q) ?? 0) + x); }
      for (const [q, v] of per) {
        if (general[q]) { if (!touching.has(q)) touching.set(q, []); touching.get(q).push(c); continue; }
        if (v === 0) continue;
        const a = acc.get(q) ?? [0, 0, 0];
        a[0] += v * c.rate; a[1] += Math.abs(v) * c.size; a[2] += Math.abs(v) * c.floor;
        acc.set(q, a);
      }
    }
    const fail = (sum, size, names) => `the slow processes (${names.join('; ')}) don't come to rest together at the converged rows: a combination the faster ones conserve moves at ${sum.toExponential(3)} of ${size.toExponential(3)} ${U(model).flux}. ` +
      'A mode too slow for each row\'s test to see (reactions too slow to resolve beside a fast one)';
    for (const [q, [sum, size, floor]] of acc) {
      if (size > 0 && !(Math.abs(sum) <= opts.kirchhoffTol * size + 10 * floor)) {
        return fail(sum, size, [...new Set(slow.filter((c) => c.col.some(([r]) => find(r) === q)).map((c) => c.key))]);
      }
    }
    for (const [q, cs] of touching) {
      const rs = [];
      for (let r = 0; r < rows; r++) if (find(r) === q) rs.push(r);
      // (beyond MAX_POOL stretches the exact basis is not computed, and the state is refused: a skipped pool
      // would be a silent hole)
      if (rs.length > MAX_POOL) return `a pool of ${rs.length} stretches joined by a fast process of general stoichiometry is beyond the slow-mode check's exact basis (at most ${MAX_POOL}): its slow processes can't be judged, so the state isn't certified`;
      const index = new Map(rs.map((r, k) => [r, k])), cols = fast.filter((c) => index.has(c.col[0][0]));
      // (the basis depends only on which classes are fast in this pool: cached per model)
      const key = rs.join(',') + '|' + cols.map((c) => c.key + '@' + c.col.map(([r, v]) => r + ':' + v).join(' ')).join(';');
      let cache = basisCache.get(model);
      if (!cache) basisCache.set(model, (cache = new Map()));
      if (!cache.has(key)) cache.set(key, leftNullSpace(rs.map((r) => (cols.length ? cols.map((c) => c.col.find(([x]) => x === r)?.[1] ?? 0) : [0]))));
      for (const wv of cache.get(key)) {
        let sum = 0, size = 0, floor = 0;
        for (const c of cs) {
          let v = 0;
          for (const [r, x] of c.col) if (index.has(r)) v += wv[index.get(r)] * x;
          if (v === 0) continue;
          sum += v * c.rate; size += Math.abs(v) * c.size; floor += Math.abs(v) * c.floor;
        }
        if (size > 0 && !(Math.abs(sum) <= opts.kirchhoffTol * size + 10 * floor)) return fail(sum, size, [...new Set(cs.map((c) => c.key))]);
      }
    }
  }
  return null;
}

// slow-cut.js's verdict at the state: each rate known to its rounding and kirchhoffTol of itself, and to ten times what
// the last correction, its velocity's resolution and a level change of stepTol would move it by, as the cuts above
// allow it.
function slowPart(model, u, ws, delta, opts, laws, vres) {
  const L = model.layout;
  return slowCut(L, u, ws, {
    relative: opts.kirchhoffTol + 64 * Number.EPSILON, level: 10 * Math.max(opts.atolRT, opts.stepTol), velocity: new Map([...vres].map(([v, res]) => [v, 10 * res])),
    more: () => Float64Array.from(incidence(L).channels, (c) => 10 * c.scale * drift(c, ws, delta)), spare: spareRows(model, laws), sharp: { relative: 64 * Number.EPSILON, level: SHARP * opts.stepTol, velocity: 0.1, off: RESOLVED * opts.stepTol },
  });
}

// The rows whose species balance the others' imply: each law's, where its combination is of stretches alone (a
// terminal's charge in it brings that terminal's exchanges into the sum). Beside a law that has one, only where no
// other combination reads the row's stretch, so that the rows still imply each other's one by one.
function spareRows(model, laws) {
  const ns = model.facts.ns, whole = laws.filter((law) => law.stretch >= 0 && !law.w.some(([s, x]) => x && s >= ns));
  if (whole.length === laws.length) return whole.map((law) => law.row);
  return whole.filter((law) => !whole.some((other) => other !== law && weightOf(other.w, law.stretch) !== 0)).map((law) => law.row);
}

// The identities above, judged at an evaluated state against a last correction delta (the
// interior slots): { kirchhoff, stretches, cuts }, each null or its reason, and where all three pass, slow:
// slow-cut.js's verdict over every combination of the species balances, a witness's with its reason and fault. laws: the
// run's, whose rows' balances the others imply. For a caller whose own
// Newton (branch's bordered corrector) converged where this one's Jacobian is singular.
export function identitiesAt(model, u, ws, delta, options, drive, laws = []) {
  const opts = { ...OPTIONS, ...options };
  // (each channel's drift once: ws and delta are fixed here)
  memo.call = ++calls;
  try {
    const vres = new Map(velocityResolution(model.layout, ws, opts));
    const found = {
      kirchhoff: kirchhoff(model, u, ws, delta, opts),
      stretches: stretchBalance(model, u, ws, delta, opts) ?? groupBalance(model, u, ws, delta, opts, drive) ?? slowGroups(model, u, ws, delta, opts, drive),
      cuts: cuts(model, u, ws, delta, opts, vres),
    };
    if (!(found.kirchhoff ?? found.stretches ?? found.cuts)) {
      found.slow = slowPart(model, u, ws, delta, opts, laws, vres);
      if (found.slow.status === 'fail') Object.assign(found.slow, slowWords(model, found.slow, ws));
    }
    return found;
  } finally {
    memo.call = 0;
  }
}

// (controls the device doesn't have, or of the wrong kind, are a reason: model.driveSample's)
function controlsProblem(model, controls) {
  try {
    model.drive(controls);
    model.driveSample(controls);
    return null;
  } catch (error) {
    if (error instanceof RangeError || error.name === 'CompileError') return error.message;
    throw error;
  }
}

// (its refusals, warnings and throws in the definition's names: names.js)
export function newton(model, start, controls, options) {
  try {
    // (the start's own drive variant, switched where the controls name another kind: carry.js)
    const at = atCall(model, start, controls, 'newton');
    if (at.reason) return told(model?.spec, { ok: false, reason: at.reason, diagnostics: {} });
    return told(at.model?.spec, newtonRun(at.model, at.state, at.controls, options));
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

function newtonRun(model, start, controls = {}, options = {}) {
  const unknown = optionsProblem('newton', options, SOLVE_KEYS);
  if (unknown) return { ok: false, reason: unknown, diagnostics: {} };
  // (it has no cold start: a null start is a reason, not a TypeError on start.u)
  if (!start || !start.u || !start.uLo) return { ok: false, reason: `newton: it starts from a state (a solve's, an advance's or a branch's), and has no cold start of its own: got ${start === null ? 'null' : typeof start === 'object' ? 'an object with no u and uLo' : String(start)} (solve(model, null) makes the cold start)`, diagnostics: {} };
  if (start.modelKey !== undefined && start.modelKey !== model.key) return { ok: false, reason: `newton: the state is another model's (${start.modelKey}, not ${model.key})`, diagnostics: {} };
  const bad = controlsProblem(model, controls);
  if (bad) return { ok: false, reason: bad, diagnostics: {} };
  const out = runNewton(model, start, controls, options);
  return { ...out, warnings: steadyWarnings(model, out) };
}

// One Newton run. Where it took a slow part's summed balance as a row and then failed, the refusal is the slow part's (slow:
// the parts taken, and the first one's words), with Newton's reason after it.
function runNewton(model, start, controls, options, flags) {
  const held = [], slow = { parts: flags?.slowParts ?? [], words: null };
  let out;
  try {
    out = leasedNewton(model, start, controls, options, { ...flags, slow }, held);
    if (!out.ok && slow.words && out.reason !== slow.words.reason) {
      const { reason, fault } = slow.words;
      out = { ok: false, fault, reason: `${reason}. Newton with that part's balance as a row of its own: ${out.reason}`, diagnostics: { ...out.diagnostics, identities: { ...out.diagnostics.identities, slow: reason } } };
    }
    return out;
  } finally {
    for (const entry of held) entry.busy = false;
    if (options?.budget) options.budget.rounds++;
    // (solve's account of every run, solveRun: a run cut short by the budget is counted by its rounds)
    if (options?.tally && out) { options.tally.runs++; options.tally.iterations += out.diagnostics?.iterations ?? 0; options.tally.factorizations += out.diagnostics?.factorizations ?? 0; }
  }
}
// The step in densities (options.densities, a retry's: fromDensities, below). Newton's δ scaled whole has no good
// length where a minority carrier's level has to climb an exponential: what a face puts into a depleted layer is
// carried off by a conductance that grows as the carrier's own density, 1e20 times too small at the start, so δ asks
// the level for 1e20 RT, the cap on the step freezes φ̂ with everything else, and θ stays at 1 however short the step.
// In its density the same row is linear. So each level takes what δ asks of its density's logarithm, y = δη − z·δφ̂,
// as that density would change under a linear row: by 1 + ln y past an e-fold up (slope 1 at y = 1), by ln(1 + y) down,
// its row's own root, where a level tens of RT too high would come down an e-fold an iteration, FALL at most; and one
// e-fold where the density is asked below zero, φ̂'s share of δ overshooting. φ̂, the voltages and every other
// unknown take λδ. Within one e-fold it is Newton's own step, so the finish is Newton's. potential(δ): the largest
// change in φ̂ and the voltages, which the cap on a step is for; size(δ): the natural norm of the step it makes;
// step(δ, λ): that step; bent: whether the last one made wasn't λδ.
const FALL = 10; // RT
function densityStep(model) {
  const L = model.layout, n = L.n, out = new Float64Array(n), phi = new Int32Array(n).fill(-1), z = new Float64Array(n);
  for (let k = 0; k < n; k++) {
    const slot = L.kind[k] === 'level' && L.node[k] >= 0 ? L.slotOf.get(`phi@${L.node[k]}`) : undefined;
    if (slot !== undefined) { phi[k] = slot; z[k] = L.gauge[k]; } // (a level's gauge weight: its species' z)
  }
  const made = { bent: false, potential, size: (d) => { let big = potential(d); for (let k = 0; k < n; k++) if (L.kind[k] === 'level') big = Math.max(big, Math.abs(level(d, k, 1))); return big; }, step };
  function potential(d) { let big = 0; for (let k = 0; k < n; k++) if (L.kind[k] === 'phi' || L.kind[k] === 'V') big = Math.max(big, Math.abs(d[k])); return big; }
  function level(d, k, lambda) {
    const moved = phi[k] >= 0 ? lambda * z[k] * d[phi[k]] : 0, y = lambda * d[k] - moved;
    if (y >= -0.5 && y <= 1) return lambda * d[k];
    made.bent = true;
    return moved + (y > 1 ? 1 + Math.log(y) : y < -1 - 1e-9 ? -1 : Math.max(-FALL, Math.log1p(Math.max(y, -1))));
  }
  function step(d, lambda) {
    made.bent = false;
    for (let k = 0; k < n; k++) out[k] = L.kind[k] === 'level' ? level(d, k, lambda) : lambda * d[k];
    return out;
  }
  return made;
}
function leasedNewton(model, start, controls, options, { useIslands = false, probeIslands = false, correctionTol, slow, mend = false }, held) {
  const opts = { ...OPTIONS, ...options };
  const stopTol = correctionTol ?? opts.stepTol;
  const L = model.layout, drive = model.drive(controls), Vhat = vhat(model, controls);
  const charging = noSteadyState(model, drive, Vhat);
  if (charging) return { ok: false, ...charging, diagnostics: {} };
  // (two workspaces leased per model, as the plans are: every array evaluate reads is one it writes
  // first, so a kept one evaluates as a fresh one does)
  const ws = leased(model, 'workspace', held, () => workspace(model)), trial = leased(model, 'trial workspace', held, () => workspace(model));
  const u = Float64Array.from(start.u), uLo = Float64Array.from(start.uLo);
  evaluate(model, u, uLo, Vhat, ws);
  const amounts = stateFacts(L, model.facts, ws).amounts;
  // (a conserved amount the slice can't write as a law is a reason, not a throw: a held current at
  // a pinned contact, its charge a Gauss readback)
  let laws;
  try {
    laws = lawsOf(model, drive, amounts, ws.amount);
  } catch (error) {
    if (!(error instanceof RangeError) || !error.message.startsWith('laws: ')) throw error;
    return { ok: false, reason: error.message.slice('laws: '.length), fault: error.fault ?? { kind: 'unsupported' }, diagnostics: {} };
  }
  // Each law's target: the amount held from the start. A law conserves its stretches' inventory (no held
  // level feeds them: at a held current the current is the only way in), so a cold start's is their seeds'
  // total (a definition's c0), each store's seed where it has one, its starting amount where not, but for a
  // diffuse layer's excess, which counts 0: the layer forms from its edge's ions, as advance's cold
  // projection has it (step-start.js). Read at the start's drop, the inventory would be whichever start's:
  // matchingVoltages' retry moves a V by up to 170 RT/F, and behind a floating metal the cold excess would
  // dwarf the c0 (test/floating-contact.test.js). An unclosed stretch, one a reaction joins to a held level,
  // takes its seeds too: its start's amount would put a host held at I = 0 at its reaction's zero affinity
  // against the port's V, whatever c0 said.
  // (amounts lists the stretches, then each terminal's charge: a cold start's terminal is uncharged, a
  // floating double layer starting uncharged; a stretch's, its seeds)
  const seedTotal = new Float64Array(amounts.length);
  const cold = start.seeded !== undefined; // (coldStart's: a state from a solve or a step carries its amounts)
  if (cold) {
    for (const st of L.stores) {
      if (st.row < 0) continue;
      const seed = Number.isFinite(st.seed) ? st.seed : st.isotherm ? 0 : ws.amount[st.index];
      if (st.row < L.n) seedTotal[model.facts.stretches.id[st.row]] += seed;
      else seedTotal[model.facts.ns + L.readbacks[st.row - L.n].terminal] += st.charge * seed;
    }
  }
  const targets = start.targets && start.targets.length === laws.length ? Float64Array.from(start.targets)
    : Float64Array.from(laws, (law) => {
      const two = new Float64Array(2);
      for (const [s, w] of law.w) if (w) addTerm(two, w, cold ? seedTotal[s] : Number.isFinite(start.seeded?.[s]) ? start.seeded[s] : amounts[s], 0);
      return two[0] + two[1];
    });
  const replaced = new Set(laws.map((law) => law.row));
  const plain = leased(model, `plain ${lawsKey(laws)}`, held, () => planOf(model, laws)), cutTerminals = terminalCuts(model, replaced, { hosts: true });
  // (a current- or resistance-driven terminal's row read at a cut from the start: terminalCuts)
  let border = cutTerminals.length ? rowPlan(model, laws, [], cutTerminals, ws, held) : undefined;
  let plan = border?.plan ?? plain, shape = '';
  const potential = Uint8Array.from(L.kind, (k) => (k === 'phi' || k === 'level' || k === 'V' ? 1 : 0));
  const diagnostics = { iterations: 0, factorizations: 0, refinementSteps: 0, dampedSteps: 0, laws: laws.length, history: [] };
  let rhs = new Float64Array(plan.size), delta = new Float64Array(plan.size), atol = new Float64Array(plan.size);
  let simplified = new Float64Array(plan.size);
  const tu = new Float64Array(L.n), tuLo = new Float64Array(L.n), negF = new Float64Array(L.n); // (−F, packed each iteration)
  // the natural norm: the largest change of a potential, in thermal units
  const norm = (v) => {
    let big = 0;
    for (let k = 0; k < L.n; k++) if (potential[k]) big = Math.max(big, Math.abs(v[k]));
    return big;
  };
  const densities = opts.densities ? densityStep(model) : null;
  let stalled = 0, previousSize, atFloor = null, strength = null, islandRows = [];
  if (slow.parts.length) strength = rowStrength(L);
  // (the stagnation exit's window: each iteration's worst ratio, and the damped run it ends)
  const window = Math.max(STAGNATION_RUN, Math.ceil(opts.maxIterations / 4)), ratios = new Float64Array(window + 1);
  let damped = 0, dampedMost = 0;
  const passing = [], driftSum = new Float64Array(L.n), recent = []; // (the corrections of the full steps in a row whose rows all passed: floorStall)
  if (!finite(ws)) return { ok: false, ...overflowed(model, u, uLo, Vhat, 'the starting state overflows a rate or an amount'), diagnostics };
  let m = measure(model, ws, laws, targets, replaced, opts);
  const startLeast = leastOfMost(model, ws), runaway = () => { const d = ranDown(startLeast, leastOfMost(model, ws)); return d ? { runaway: d } : {}; };

  for (let it = 0; ; it++) {
    opts.budget?.check();
    if (it >= opts.maxIterations) {
      return { ok: false, fault: NOT_FOUND, reason: `Newton did not converge in ${opts.maxIterations} iterations: worst row ${m.worst.row}, residual ${m.worst.F} at ${m.worst.ratio.toExponential(2)} times its tolerance`, diagnostics: { ...diagnostics, ...runaway() } };
    }
    ratios[it % (window + 1)] = m.worst.ratio;
    const before = ratios[(it + 1) % (window + 1)]; // (the ratio `window` iterations ago)
    if (damped >= window && !(m.worst.ratio <= before / STAGNATION_FALL)) {
      return { ok: false, fault: NOT_FOUND, reason: `Newton stopped making progress at iteration ${it}: its last ${window} steps were each cut to 1/${1 / STAGNATION_DAMPING} of the full one or less (the largest ${dampedMost.toExponential(1)} of it), and over them the worst residual went from ${before.toExponential(2)} to ${m.worst.ratio.toExponential(2)} times its tolerance, short of halving; worst row ${m.worst.row}, residual ${m.worst.F}`,
        diagnostics: { ...diagnostics, stagnated: { from: it - window, at: it, ratio: [before, m.worst.ratio], largestStep: dampedMost } } };
    }
    if (useIslands || slow.parts.length) {
      const found = useIslands ? islandsOf(L, ws, replaced, ISLAND_RATIO, { fed: true }) : [], islands = slow.parts.length ? withCutIslands(slow.parts, found, strength) : found;
      islandRows = islands;
      const key = islandsKey(islands);
      if (key !== shape) {
        shape = key;
        previousSize = undefined;
        border = rowPlan(model, laws, islands, cutTerminals, ws, held);
        plan = border?.plan ?? plain;
        rhs = new Float64Array(plan.size);
        delta = new Float64Array(plan.size);
        atol = new Float64Array(plan.size);
        simplified = new Float64Array(plan.size);
      }
    }
    const bind = () => plan.bind({ J: ws.coefJ, M: ws.coefM, laws: lawSlopes(laws, ws), fixed: border?.fixed, a: 1, b: 0 });
    let op = bind();
    // Each row's floor: what Newton itself accepts there, its convergence tolerance. A direction
    // off by less moves no row past it; a double correction reaches about ulp(δ)·J_r, below it.
    floors(L, ws, opts, atol);
    for (const r of replaced) atol[r] = opts.atolRT;
    let y = L.n + (border?.fixed.length ?? 0);
    laws.forEach((law, j) => { atol[law.local ? law.row : y++] = opts.lawTol * Math.abs(targets[j]); });
    if (border) border.pack(ws, u, uLo, m.lawResidual, rhs, opts, atol);
    else { for (let r = 0; r < L.n; r++) negF[r] = -ws.F[r]; plan.packRhs(negF, m.lawResidual, rhs); }
    let solved = direction(op, rhs, delta, atol, opts, it === 0 ? 'report' : false);
    // (a solve that fails on a factor that did factor: the exchange budget that factored first can spend its
    // exchanges on pivots at rounding, a pivot ratio of 1e-38 losing every digit, and another budget's factor
    // solves. Each refactor a fresh binding)
    // (only where the island rows below won't take it: a state with islands goes to those first)
    if (typeof solved === 'string' && solved.startsWith('the linear solve did not converge') && (useIslands || !islandsOf(L, ws, replaced, ISLAND_RATIO, { fed: true }).length)) {
      for (const budget of [1, 8, 16]) {
        diagnostics.factorizations += op.diagnostics.factorizations;
        const again = bind(), retried = direction(again, rhs, delta, atol, opts, it === 0 ? 'report' : false, [budget]);
        op = again;
        if (typeof retried !== 'string') { solved = retried; diagnostics.solveRetries = (diagnostics.solveRetries ?? 0) + 1; break; }
      }
    }
    const probeFailed = it === 0 && op.diagnostics.probed === 'failed';
    if (it === 0) diagnostics.matrix = probeFailed ? FAILED_PROBE : 'regular';
    const directionRefused = typeof solved === 'string';
    // Repack this iteration with summed island balances (a whole stretch fed by a tiny supply alone among them:
    // linear-analysis.js, fed), cancelling the internal exchange before multiplying it. A failed probe alone can
    // select this basis only on a retry of the ordinary solve policy.
    if ((directionRefused || probeIslands && probeFailed) && !useIslands && islandsOf(L, ws, replaced, ISLAND_RATIO, { fed: true }).length) {
      useIslands = true;
      previousSize = undefined;
      ladders.newtonIsland++;
      diagnostics.islandRows = directionRefused ? { from: it, refused: solved } : { from: it, probe: 'failed' };
      it--;
      continue;
    }
    if (directionRefused) {
      return { ok: false, fault: NOT_FOUND, reason: `the Newton system could not be solved at iteration ${it}: ${borderWords(model, laws, op, solved, cold && it === 0)}`, diagnostics: { ...diagnostics, operator: op.diagnostics, ...(probeIslands && runaway()) } };
    }
    diagnostics.loosestSolve = Math.max(diagnostics.loosestSolve ?? 0, solved);
    const exact = solved === opts.solveTolerances[0] && op.diagnostics.refinementSteps === 0;
    const size = norm(delta);
    // Converged: every row within its tolerance, and the correction they still ask for below
    // stepTol thermal units. The second sees a slow mode the first can't: a floating base held by
    // leaks 1e-24 of its own conductance passes every row's test at the emitter's level, 0.24 V
    // from where its leaks balance, and only the correction says so.
    // At the rows' rounding floor: every row passing, the correction no longer shrinking (floorStall),
    // and no larger than what the rows' rounding alone would ask (roundingFloor): it is noise, and the
    // state is resolved to it, not to stopTol (the module head; unbounded below, with its reason).
    if (m.ok && size > stopTol) {
      passing.push(size);
      recent.push(Float64Array.from(delta.subarray(0, L.n)));
      if (recent.length > FLOOR_RUN) recent.shift();
    } else { passing.length = 0; recent.length = 0; }
    if (!atFloor && m.ok && size > stopTol && !border && floorStall(passing) && !coherent(recent, driftSum, norm)) {
      const floor = roundingFloor(model, op, plan, ws, laws, targets, negF, atol, opts, norm);
      if (floor !== null && size <= floor && !islandsOf(L, ws, replaced, ISLAND_RATIO).length) atFloor = { from: it, correction: largestOf(passing, FLOOR_RUN), rounding: floor };
      // (a refinement, bounded()'s, can bound nothing past the floor: it stops there, and bounded() keeps the
      // state it refines)
      if (atFloor && correctionTol !== undefined) return { ok: false, reason: `its correction met its rows' rounding floor: ${floorWords(atFloor, false, stopTol)}`, diagnostics: { ...diagnostics, floor: atFloor } };
    }
    // (at the floor, the last iteration Newton has takes the state as it stands, every check applying;
    // a correction under stopTol after it is that rounding's too, and bounds nothing)
    if (m.ok && (size <= stopTol || (atFloor && it === opts.maxIterations - 1))) {
      // Polish: take the correction already in hand (it costs one evaluation, no solve), and keep
      // it if every row still passes. The rows passed before it at their floors, which atolRT
      // sets at 1e-13 RT of a row's conductance (6e-10 mol/(m²·s) for a majority carrier, 3e-4 of
      // a diode's current); a held box's supply is read back from its own balance, so the
      // terminals' currents then disagree by the rows' residuals summed (7e-7 of the diode's at
      // 0.3 V). The quadratic step takes them to rounding. The identities below are judged at
      // the point returned, using the last measured correction to set their tolerances.
      const polish = (step, lo) => {
        tu.set(u); tuLo.set(uLo);
        addToState(tu, tuLo, step.subarray(0, L.n));
        if (lo) addToState(tu, tuLo, lo.subarray(0, L.n));
        evaluate(model, tu, tuLo, Vhat, trial);
        if (!finite(trial)) return null;
        const tm = measure(model, trial, laws, targets, replaced, opts);
        return tm.ok ? tm : null;
      };
      let tm = polish(delta);
      const bad = telescopes(model, tm ? trial : ws, laws, opts);
      if (bad) return { ok: false, fault: UNVERIFIED, reason: `the balance ${bad.row}, replaced by its conservation law, doesn't telescope at the solution: residual ${bad.F}, allowed ${bad.limit}`, diagnostics };
      // Judge every identity. A tiny linear residual can survive Newton's absolute row allowance: a gold
      // electrode's balance (Chidsey kinetics) at 1e-25 mol/(m²·s), with J ≈ 1e7, sits inside an allowance of
      // 1e-6, its accurately representable correction lost among much larger entries of the solve. Remove the
      // allowance for this retry, keeping the operator's own rounding floor. Judge the retry with the
      // original delta too: it must remove the imbalance without buying tolerance from the very correction
      // that explains it.
      let identities = identitiesAt(model, tm ? tu : u, tm ? trial : ws, delta, opts, drive, laws);
      let finishSize = size;
      if (identities.kirchhoff && opts.identities !== false) {
        const tight = Float64Array.from(delta), lo = new Float64Array(plan.size);
        let refined;
        try { refined = op.solve(rhs, tight, { rtol: solved, atol: 0, xtol: Infinity, lo, allowRefactor: false, answered: true }); }
        catch { /* The optional polish can fail numerically; keep the original verdict. */ }
        diagnostics.refinementSteps += refined?.steps ?? 0;
        const tightSize = refined?.ok ? norm(tight) : Infinity;
        if (tightSize <= stopTol) {
          const better = polish(tight, lo);
          if (better && !telescopes(model, trial, laws, opts)) {
            const checked = identitiesAt(model, tu, trial, delta, opts, drive, laws);
            if (!checked.kirchhoff && !checked.stretches && !checked.cuts) {
              tm = better;
              identities = checked;
              finishSize = Math.max(size, tightSize);
            }
          }
        }
      }
      const { slow: verdict, ...judged } = identities;
      diagnostics.identities = judged;
      let k = judged.kirchhoff ?? judged.stretches ?? judged.cuts;
      // (a witness of a slow part: its summed balance is the equation Newton's rows couldn't see. Newton goes on from
      // here with it as an island's row, and every check comes again)
      // (blurred: one too small for the checks and too large for the promise, unless it has its row already. The refinement
      // takes it as a part: failing there keeps the state it refines)
      const blurred = verdict?.blurred && !slow.parts.some((p) => p.rows.length === verdict.blurred.rows.length && p.rows.every((r, q) => r === verdict.blurred.rows[q])) ? verdict.blurred : null;
      // (mend: the part where an older check sees its imbalance first: lastParts)
      const seen = k && mend ? slowPart(model, tm ? tu : u, tm ? trial : ws, delta, opts, laws, new Map(velocityResolution(L, tm ? trial : ws, opts))) : verdict;
      const witness = seen?.status === 'fail' ? seen : !k && correctionTol !== undefined ? blurred : null;
      if (witness) {
        strength = rowStrength(L);
        const part = slow.parts.length < MAX_SLOW_PARTS ? asIsland(L, witness, replaced) : null;
        if (!k && witness === verdict) slow.words ??= { reason: verdict.reason, fault: verdict.fault };
        if (part && opts.identities !== false && withCutIslands([...slow.parts, part], [], strength)) {
          slow.parts = [...slow.parts, part];
          previousSize = undefined;
          atFloor = null;
          passing.length = recent.length = 0;
          continue;
        }
        if (!k && witness === verdict) {
          k = judged.slow = slow.words.reason;
          if (opts.identities !== false) return { ok: false, fault: slow.words.fault, reason: k, diagnostics };
        }
      }
      if (k && opts.identities !== false) {
        if (options?.unsettled?.controls === controls) options.unsettled.states.push({ ...start, seeded: undefined, u: Float64Array.from(u), uLo: Float64Array.from(uLo), targets });
        return { ok: false, fault: UNVERIFIED, reason: k, diagnostics };
      }
      if (tm) {
        u.set(tu); uLo.set(tuLo);
        for (const k of EVALUATED) ws[k].set(trial[k]);
        m = tm;
      }
      // A damped step or a change of row basis supplies no contraction ratio.
      const finishRatio = previousSize > 0 ? finishSize / previousSize : NaN;
      const finish = { ratio: Number.isFinite(finishRatio) ? finishRatio : null, rows: border?.islands && (useIslands || !slow.parts.length) ? 'islands' : 'plain' };
      const unbounded = atFloor ? { why: floorWords(atFloor, finishSize <= stopTol, stopTol), within: Math.max(atFloor.rounding, atFloor.correction) }
        : verdict?.status === 'undecided' ? { why: `whether a part of the device that only slow flows reach sits where the start left it couldn't be decided: ${verdict.why}`, within: null }
        : finishUnbounded(L, ws, replaced, finishSize, finish, diagnostics.matrix === 'regular', opts.stepTol) ??
          (blurred ? { why: `a part of the device only slow flows reach is some ${blurred.off.toExponential(1)} RT or more from where its balance closes, which the last correction can't see`, within: null } : null);
      const slowest = slow.parts.length ? slowestPart(L, islandRows, slow.parts, ws, (i) => {
        const one = new Float64Array(L.n + (border?.fixed.length ?? 0)), x = new Float64Array(plan.size);
        one[L.n + i] = 1;
        plan.packRhs(one, new Float64Array(laws.length), rhs);
        // (to its relative tolerance alone: a unit of flow can be far under the rows' own)
        return typeof direction(op, rhs, x, new Float64Array(plan.size), opts) === 'string' ? null : x;
      }) : null;
      const state = { modelKey: model.key, u, uLo, targets, status: 'steady', ...(!unbounded && { errorBound: BOUND * opts.stepTol }), driveSample: Vhat, ...(start.time !== undefined && { time: start.time }), ...(start.recipe && { recipe: start.recipe }), controls: model.controlsOf(Vhat) };
      // (ws is the evaluation at (u, uLo, V̂): its warnings and readouts read it again)
      rememberEvaluation(model, u, uLo, Vhat, ws);
      const result = { ok: true, state, diagnostics: { ...diagnostics, worst: m.worst, lastCorrection: finishSize, finish, ...(border?.cuts.length && { cuts: border.cuts }), ...(atFloor && { floor: atFloor }),
        ...(unbounded && { unbounded: unbounded.why, within: unbounded.within }), ...(k && { unchecked: k }), ...(slow.parts.length && { slowParts: slow.parts.length }), ...(slowest && { slowest }), ...(blurred && { slowOff: blurred.off }) } };
      if (slow.parts.length) partsOf.set(state.u, slow.parts);
      opts[ACCEPTED]?.({ model, state, ws, laws, op, plan, border, drive, opts, cold });
      return result;
    }
    const asked = densities ? densities.size(delta) : size;
    let lambda = Math.min(1, opts.maxStep / (densities ? densities.potential(delta) : size));
    const first = lambda;
    let accepted = false, tm, theta = NaN, bent = false;
    for (; lambda >= opts.minDamping * first; lambda /= 2) {
      tu.set(u); tuLo.set(uLo);
      if (densities) addToState(tu, tuLo, densities.step(delta, lambda));
      else addToState(tu, tuLo, delta.subarray(0, L.n), lambda);
      bent = densities?.bent === true;
      evaluate(model, tu, tuLo, Vhat, trial);
      if (!finite(trial)) { theta = Infinity; continue; } // an overflowing trial is a rejected one
      tm = measure(model, trial, laws, targets, replaced, opts);
      if (tm.ok) { accepted = true; break; }
      // Deuflhard's natural monotonicity test: the simplified correction K(x)⁻¹F(x + λδ), with
      // the factorization already made, must shrink. Affine-invariant: no row scaling decides it,
      // so a slow mode under stiff ones (a reaction beside fast diffusion) is measured as a level.
      if (border) border.pack(trial, tu, tuLo, tm.lawResidual, rhs);
      else { for (let r = 0; r < L.n; r++) negF[r] = -trial.F[r]; plan.packRhs(negF, tm.lawResidual, rhs); }
      // (where the direction passed its first measure unrefined, at the first tolerance, the trial is the
      // same factor's substitution, unmeasured: where its measure would pass at once it publishes this very
      // substitution, and where it wouldn't, only θ moves, which steers the damping; every direction is still
      // measured. Where the direction needed refining, so does the trial)
      const ok = exact ? unmeasured(op, rhs, simplified) : direction(op, rhs, simplified, atol, opts);
      theta = typeof ok === 'string' ? Infinity : (densities ? densities.size(simplified) : norm(simplified)) / asked;
      if (opts.trace) opts.trace({ it, lambda, theta, worst: tm.worst, delta });
      // (a step too small for 1 − λ/4 to differ from 1 can't show a contraction: it's no step. Passed, a slow
      // mode's direction growing a hundredfold an iteration would creep on at λ near 1e-300 until the solve
      // overflowed)
      const bar = 1 - lambda / 4;
      if (theta <= bar && bar < 1) { accepted = true; break; }
    }
    // (a step cut to STAGNATION_DAMPING of the full one or less, rows failing, extends the damped run)
    if (!m.ok && (!accepted || lambda <= STAGNATION_DAMPING * first)) { dampedMost = damped ? Math.max(dampedMost, lambda / first) : lambda / first; damped++; } else damped = 0;
    if (!accepted && !finite(trial)) { // (the smallest step tried, the state kept below)
      return { ok: false, ...overflowed(model, tu, tuLo, Vhat, `every damped step at iteration ${it} overflows a rate or an amount (down to ${(lambda * 2).toExponential(1)} of the full one)`), diagnostics: { ...diagnostics, ...runaway() } };
    }
    if (!accepted) {
      lambda *= 2; // the smallest step tried: a run of these ends below with a reason
      if (++stalled >= opts.maxStalls) {
        return { ok: false, fault: NOT_FOUND, reason: `Newton stalled at iteration ${it}: no step down to ${lambda.toExponential(1)} of the full one shrinks the correction (θ ${theta.toPrecision(3)}); worst row ${m.worst.row}, residual ${m.worst.F}`, diagnostics };
      }
    } else stalled = 0;
    previousSize = accepted && lambda === 1 && !bent ? size : undefined;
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

/** A steady state at the controls: from `state`, or cold; converged, or a reason. A converged state
 * the model can't describe (conditions.js cautions), not bounded, or cold with conserved amounts says
 * so in warnings, [{ code, message, where?, … }] (steadyWarnings). */
// (its refusals, warnings and throws in the definition's names: names.js)
export function solve(model, state, controls, options) {
  try {
    // (the state's own drive variant, switched where the controls name another kind; each terminal
    // they don't name keeps the state's drive: carry.js)
    const at = atCall(model, state, controls, 'solve');
    if (at.reason) return told(model?.spec, { ok: false, reason: at.reason, diagnostics: {} });
    return told(at.model?.spec, solveRun(at.model, at.state, at.controls, options));
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

// (diagnostics.iterations and .factorizations count the work the call did, every Newton run of its policy
// summed: a warm attempt, a cold start's retries, a drive ramp's steps, a light's or a charge homotopy's
// stages, the refinement; runs, how many. Newton's own per-run account stays newton()'s.)
const counted = (result, tally) => (tally.runs > 0 && result?.diagnostics
  ? { ...result, diagnostics: { ...result.diagnostics, iterations: tally.iterations, factorizations: tally.factorizations, runs: tally.runs } } : result);
function solveRun(model, state, controls = {}, options = {}) {
  const unknown = optionsProblem('solve', options, SOLVE_KEYS);
  if (unknown) return { ok: false, reason: unknown, diagnostics: {} };
  const bad = controlsProblem(model, controls);
  if (bad) return { ok: false, reason: bad, diagnostics: {} };
  const ms = options.budgetMs;
  if (ms !== undefined && !(typeof ms === 'number' && ms >= 0)) return { ok: false, reason: `budgetMs is a wall-time budget in ms, a number ≥ 0 (Infinity for none), got ${ms}`, diagnostics: {} };
  const tally = { runs: 0, iterations: 0, factorizations: 0 };
  if (!Number.isFinite(ms ?? Infinity)) return counted(policy(model, state, controls, { ...options, tally }), tally);
  const budget = solveBudget(ms, options.budgetStrict === true);
  try {
    return counted(policy(model, state, controls, { ...options, budget, tally }), tally);
  } catch (error) {
    if (error !== BUDGET_SPENT) throw error;
    const elapsed = Number(budget.elapsed.toPrecision(3));
    return counted({ ok: false, fault: { kind: 'budget', budgetMs: ms }, reason: `budget spent, not refused: ${elapsed} ms (budgetMs ${ms}) before the solve converged (after ${budget.rounds} Newton round${budget.rounds === 1 ? '' : 's'}); it may converge given more time: a larger budgetMs, or none`,
      diagnostics: { budget: { budgetMs: ms, elapsed: budget.elapsed, rounds: budget.rounds, spent: true } } }, tally);
  }
}
// The policy's retry on the island rows: a run refused, by an identity check or by a stall, after its first
// factor's probe failed, once more with the island rows wherever a run's first probe fails (again(true)), kept
// only where it passes every check; else the first refusal. (A stall: a region only leaks feed, a p–n–p's base
// with no contact of its own and a trap in it, has its level in no plain row to more than rounding, and Newton
// wanders there at 0.1 RT, its steps cut to nothing.) Both homotopies below take it at their start, and warmStage's
// at each stage after: a lit bar whose undoped channel's levels are set only by leaks to its p⁺ ends is
// refused by Kirchhoff on plain rows at the light's dimmest stage and at each warm stage after it (one
// iteration, the channel left where it was), so the homotopy would never ramp; on the island rows it does.
function islandRetry(first, again, options) {
  if (first.ok || first.diagnostics.matrix !== FAILED_PROBE || options.identities === false) return first;
  const retry = again(true);
  if (retry.ok) return { ...retry, diagnostics: { ...retry.diagnostics, probeIslandRetry: true } };
  // (which found the rest, and a limit on the way from it, has said more than a first that found neither. One that got
  // further and met a cause of its own, a double layer past its form, keeps it)
  return ['newton', 'unverified', 'slow'].includes(first.fault?.kind) && retry.fault?.kind === 'ramp' && retry.fault.limited ? retry : first;
}
const steadyOrIslands = (model, state, controls, options) =>
  islandRetry(solveSteady(model, state, controls, options), (p) => solveSteady(model, state, controls, options, p), options);
// A homotopy's stage, warm from the last: on the island rows where an earlier stage (or the start) took them;
// else plain, and where that fails after its first factor's probe failed, for any reason, once more on the
// island rows (a stage is a fallback's, so a veto isn't waited for: a plain stage can run its iterations out
// with every row inside its tolerance and a channel crawling, refused by no check). { ...result, islands }
// says which rows the stage ended on.
function warmStage(model, state, controls, options, islands) {
  if (islands) return { ...runNewton(model, state, controls, options, { probeIslands: true }), islands };
  const first = runNewton(model, state, controls, options);
  if (first.ok || first.diagnostics.matrix !== FAILED_PROBE || options.identities === false) return { ...first, islands: false };
  const retry = runNewton(model, state, controls, options, { probeIslands: true });
  return retry.ok ? { ...retry, islands: true } : { ...first, islands: false };
}

function policy(model, state, controls, options) {
  if (options.identities === false || !exceeds(model, controls)) return policyOf(model, state, controls, options);
  // (a held current electrons and holes may not supply: FAR_AFTER into a ramp that fails, the march in the voltage says whether the device passes it. Where it doesn't, or a third
  // junction may have another answer, the rest of the policy has FAR_SHARE of work left to find one)
  const { budget: own } = options, count = { passes: 0 }, work = workOf(model, count), far = { march: undefined, from: undefined, until: Infinity, work };
  const budget = { ms: own?.ms, get rounds() { return own?.rounds ?? 0; }, set rounds(n) { if (own) own.rounds = n; }, check() { own?.check(); count.passes++; if (work() > far.until) throw FAR_SPENT; } };
  try {
    return policyOf(model, state, controls, { ...options, budget }, far);
  } catch (error) {
    if (error !== FAR_SPENT) throw error;
    far.until = Infinity;
    const { march } = far;
    return finished(model, march.ok ? march : saturated(model, { ok: false, reason: 'the ramp towards it, and what is tried after it, had found no state in their share of work', diagnostics: {} }, march.seen), state, controls, options);
  }
}
function policyOf(model, state, controls, options, far = null) {
  // (where a terminal's V is the unknown and the drive's ramp stalled, so that no homotopy below applies, the march goes before the island rows' retry: that is the whole
  // policy again, its ramp with it)
  // (nothing to look for where an amount is fed for ever)
  const never = noSteadyState(model, model.drive(controls), vhat(model, controls));
  if (never) return { ok: false, fault: never.fault, reason: `${never.reason}${atSource(model, controls)}`, diagnostics: {}, warnings: [] };
  const states = [], watched = { ...options, far, unsettled: { controls, states } }; // (those an identity refuses at these controls: lastParts)
  let result = solveSteady(model, state, controls, watched), marched = null;
  const met = {}; // (the refusal a march's own start met: what its last retry goes on from)
  if (!result.ok && !result.diagnostics.identities && options.identities !== false && result.diagnostics.rampStalled !== undefined && marchable(model, result)) { marched = voltageMarch(model, state, controls, options, met); if (marched?.ok) result = marched; }
  if (!result.ok) result = islandRetry(result, (p) => solveSteady(model, state, controls, watched, p), options);
  // (only where the policy found no state at rest: a ramp that stalls on its way from one, as at a
  // held current past a fold, is no start's to mend)
  if (!result.ok && options.identities !== false && result.diagnostics.rampStalled === undefined) {
    const g = lightHomotopy(model, state, controls, options);
    if (g?.ok) result = g;
    else if (g) result = { ...result, reason: `${result.reason}; and ${g.what} ramped up from ${LIGHT_FROM} of its own: ${g.reason}`, diagnostics: { ...result.diagnostics, light: g.diagnostics.light } };
  }
  if (!result.ok && options.identities !== false && result.diagnostics.rampStalled === undefined) {
    const h = chargeHomotopy(model, state, controls, options);
    if (h?.ok) result = h;
    else if (h) result = { ...result, reason: `${result.reason}; and a homotopy in the faces' zero-charge offsets: ${h.reason}`, diagnostics: { ...result.diagnostics, homotopy: h.diagnostics.homotopy } };
  }
  if (!result.ok && options.identities !== false && marchable(model, result)) {
    const m = marched ?? voltageMarch(model, state, controls, options, met);
    if (m?.ok) result = m;
    else if (m) result = { ...result, reason: `${result.reason}; and ${m.reason}` };
  }
  if (!result.ok) result = lastParts(model, states, controls, options) ?? result;
  // (a terminal no steady current passes sits at its source: where its row, which at 1e9 Ω·m² sees a current no better than Kirchhoff's, left it elsewhere with
  // every check passed, or no state was found, it is solved held there, and no other retry is for it)
  const sourced = options.identities === false ? [] : unsupplied(model, controls);
  if (sourced.length) {
    if (!result.ok || sourced.some((t) => Math.abs(vhat(model, controls)[t] - result.state.u[model.layout.terminalSlot[t]]) * model.VT > OFF_SOURCE)) {
      const g = atItsSource(model, state, controls, options, sharesOf(model, options));
      if (g.ok) result = g;
      else result = result.ok ? { ok: false, reason: g.reason, fault: { kind: 'newton' }, diagnostics: result.diagnostics } : { ...result, reason: `${result.reason}; and ${g.reason}` };
    }
  } else if (!result.ok && options.identities !== false && (startless(result) || stalledCurrent(result))) {
    const g = lastly(model, state, controls, options, met, !startless(result));
    if (g?.ok) result = g;
    else if (g) result = { ...result, reason: `${result.reason}; and ${g.reason}` };
  }
  // (nothing found, and nothing the current uses up: is it one the device passes at all? The march that asks answers it where it does)
  if (far && !result.ok && result.fault?.kind === 'ramp' && !result.fault.passed && !(result.fault.limited && !carriersAlone(model, result.fault))) {
    far.until = Infinity;
    const m = marchFar(model, state, controls, options, far);
    if (m.ok) result = m;
    else if (m.seen && !m.seen.spent) result = saturated(model, result, m.seen);
  }
  // (ownCold: the cold start tried after the state's was the device's own, no amount of the state's kept in it: live.js)
  if (!result.ok) result = { ...result, reason: `${result.reason}${atSource(model, controls)}`, diagnostics: { ...result.diagnostics, ...(state && !model.drive(controls).conserved.length && { ownCold: true }) } };
  return finished(model, result, state, controls, options);
}
function finished(model, result, state, controls, options) {
  const out = options.identities === false ? result : bounded(model, result, controls, options);
  // (a diffuse layer's isotherm, below its mesh condition, is no passive store: conditions.js)
  const left = out.ok && outside(model, out.state.u, out.state.uLo, out.state.driveSample ?? model.driveSample(out.state.controls ?? {}));
  if (left) return { ok: false, reason: left.why, fault: left.fault, diagnostics: out.diagnostics };
  return { ...out, warnings: steadyWarnings(model, out, { cold: !state, controls }) };
}

// A held current that electrons and holes don't supply: a lit cell's past its photocurrent, a junction's past what leaks
// backwards through it. Never from the shape of the curve: one flat for 30 V can rise a millionfold at 40, where a junction's depletion reaches
// the next. The march goes out in long strides (far) until the current is the one asked, which answers it, or FAR_BROKEN volts lie past the field the gap
// stands, where a real device has long broken down, or FAR_VOLTS. Only the last two are a limit, and they say what was seen.
// It is for a refusal, after the other tries, or a share of them. At once (lightsOwn) only where the current out there is the light's own: between half of a pair a
// photon and a little over one, on a device of two junctions at most (a third can latch, and pass any current at a volt), no reactant used up.
const FAR_BROKEN = 3, FAR_VOLTS = 1000, FAR_ITERATIONS = 60, FAR_AFTER = 1500, FAR_SHARE = 12000, LIGHTS_OWN = [0.5, 1.05], FAR_SPENT = Symbol('the share of work left beside what the march saw');
const marchFar = (model, state, controls, options, far) => (far.march ??= voltageMarch(model, state, controls, options, {}, false, true) ?? { ok: false });
const exceeds = (model, controls) => {
  const kinds = model.drive(controls).terminalKinds, { I = {} } = model.controlsOf(model.driveSample(controls));
  return gapped(model).length > 0 && kinds.filter((k) => k !== 'V').length === 1 && kinds.includes('I') && Object.values(I).some((x) => x !== 0);
};
function junctions(model) {
  const { regions, grid } = model.spec;
  let last = 0, n = 0;
  for (let g = 0; g < grid.nNodes; g++) { const reg = regions[grid.nodeRegion[g]], now = Math.sign(reg.fixedProfile ? profileAt(reg.fixedProfile, grid.x[g]) : reg.fixedCharge ?? 0); if (now && now !== last) { if (last) n++; last = now; } }
  return n;
}
function lightsOwn(model, seen) {
  if (seen.spent) return false;
  const { state } = seen, ws = evaluate(seen.model, state.u, state.uLo, state.driveSample, workspace(seen.model));
  let pairs = 0;
  for (const c of seen.model.layout.channels) if (c.lamp >= 0 && c.law) pairs += Math.abs(ws.rate[c.index] * c.scale);
  const share = Math.abs(seen.current) / (FARADAY * pairs);
  return share > LIGHTS_OWN[0] && share < LIGHTS_OWN[1];
}
const saturated = (model, refusal, { name, given, volts, current, half, broken }) => ({ ...refusal, fault: { kind: 'saturated', terminal: name, asked: given, volts, current, broken, flat: Math.abs(current) < 1.25 * Math.abs(half) },
  reason: `the held current is past what electrons and holes supply: held at voltages instead, ${name} passes ${current.toPrecision(4)} of the ${given.toPrecision(4)} ${U(model).current} asked at ${volts.toPrecision(4)} V, ${broken ? 'well past the field its gap stands' : 'as far as it was followed'}; ${refusal.reason}` });
// (what a terminal held at a voltage passes, A/m² into the device)
function passing(model, st, t) {
  const ws = evaluate(model, st.u, st.uLo, st.driveSample, workspace(model));
  let I = 0;
  for (const rb of model.layout.readbacks) if (rb.kind === 'supply' && rb.terminal === t && rb.gauge) I += FARADAY * rb.gauge * ws.R[rb.index - model.layout.n];
  return I;
}

// The last resort where the policy above refused: a state at these controls whose rows all passed but whose currents, a
// stretch or its slow processes didn't balance. Newton goes on from there with each part that doesn't (slow-cut.js) on a
// row of its own, every check after it: from the last such state, then the first. LAST_ITERATIONS: those that get there
// take a few tens. Null where no such state was met or none comes to rest: the refusal stands as it was.
const LAST_ITERATIONS = 100;
function lastParts(model, states, controls, options) {
  if (options.identities === false) return null;
  const capped = { ...options, maxIterations: Math.min(LAST_ITERATIONS, options.maxIterations ?? Infinity) };
  for (const state of states.length > 1 ? [states.at(-1), states[0]] : states) {
    const r = runNewton(model, state, controls, capped, { mend: true });
    if (r.ok) return { ...r, diagnostics: { ...r.diagnostics, mended: true } };
  }
  return null;
}
// Newton, and where its rows pass and a part doesn't balance, on from there the same way, and once more where that leaves
// another part so: a retry's every run.
function newtonOn(model, start, controls, options, rest = options) {
  let from = start, first;
  for (let round = 0; round < 2; round++) {
    const states = [], left = [], r = runNewton(model, from, controls, { ...options, unsettled: { controls, states } });
    first ??= r;
    if (r.ok) return r;
    const mended = states.length ? lastParts(model, states, controls, { ...rest, unsettled: { controls, states: left } }) : null;
    if (mended) return mended;
    if (!left.length) break;
    from = left.at(-1);
  }
  return first;
}

// Whether a refusal is a start's and not the drive's, which the retries below are for: Newton's (no limit of the model's
// own forms met: a Debye–Hückel fold, a start that can't be made), no state at rest found or a ramp that never got off
// it. A ramp that went some way and stalled met something there, most often a limiting current, which no start gets
// past. stalledCurrent: but a ramp in a held current, where nothing the electrode uses or the current rides on ran out
// on the way (limited, runaway), may have met only Newton's reach, and its march in the voltage is worth as much work
// again.
const startless = ({ fault, diagnostics }) => (fault?.kind === 'newton' || fault?.kind === 'unverified' || (fault?.kind === 'ramp' && !fault.passed)) && !(diagnostics.rampStalled > 1e-2);
const stalledCurrent = ({ fault, diagnostics }) => fault?.kind === 'ramp' && !fault.passed && !fault.limited && !diagnostics.runaway && Object.entries(fault.to.I ?? {}).some(([name, I]) => I !== (fault.from.I?.[name] ?? 0));

// What is tried then, each try within a share of work of its own (TRY), so that a slider at a setting with no answer hears
// it soon. Work is what time goes as, and the same on every machine: the factors' Σ m³, and a pass over the rows for each
// solve, refinement and iteration, in thousands of passes (1,000 are about 0.35 s). Each share is what its try has needed
// where it found an answer (docs/internals.md, the last retries). A walk's starts afresh at each step it takes: going
// forward is the one sign that more of it will serve. In order: from the state given, whose branch ends where that walk
// stalls; in densities; from the other end; from elsewhere; the march. (marching: the march alone, after a current's ramp)
const TRY = { source: 2500, sourceWalk: 2000, state: 1200, densities: 700, otherEnd: 500, elsewhere: 1200, lit: 2000, march: 400, marching: 2000 }, SHARE_SPENT = Symbol('a try\'s share is spent');
const lit = (model, controls) => { const at = model.driveSample(controls); return model.layout.channels.some((c) => c.lamp >= 0 && at[c.lamp] !== 0); };
// (share, find) → find(options), stopped where its work passes share: null then, or the reason where a walk had got going.
const workOf = ({ layout: { n } }, count = { passes: 0 }) => () => (operatorWork.work / 30 + n * (operatorWork.solves + operatorWork.refinementSteps + count.passes)) / 1000;
function sharesOf(model, options) {
  const { budget } = options, count = { passes: 0 }, work = workOf(model, count);
  return (share, find) => {
    let from = work(), moved = false;
    const own = { ms: budget?.ms, rounds: 0, check() { budget?.check(); count.passes++; if (work() - from > share) throw SHARE_SPENT; }, progress() { moved = true; from = work(); } };
    try {
      return find({ ...options, budget: own });
    } catch (error) {
      if (error !== SHARE_SPENT) throw error;
      return moved ? { ok: false, reason: 'a walk in the drive towards the controls stopped short of them, its share of work spent' } : null;
    }
  };
}
function lastly(model, state, controls, options, met, marching) {
  const within = sharesOf(model, options);
  if (marching) { const m = within(TRY.marching, (o) => voltageMarch(model, state, controls, o, met, true)); return m?.ok ? m : null; }
  const on = within(TRY.state, (o) => fromState(model, state, controls, o));
  if (on) return on; // (stalled, it has shown where its branch ends, and a start elsewhere isn't on it)
  return within(TRY.densities, (o) => fromDensities(model, state, controls, o)) ?? within(TRY.otherEnd, (o) => fromItsOtherEnd(model, state, controls, o))
    ?? within(lit(model, controls) ? TRY.lit : TRY.elsewhere, (o) => fromElsewhere(model, state, controls, o)) ?? within(TRY.march, (o) => voltageMarch(model, state, controls, o, met, true));
}

// Terminals behind a resistance that no steady current can pass (facts.js forcedCurrent): nothing drops across it, so
// the steady state is the device held at the source's voltage, and is solved so (its drive variant, this policy's own
// solve of it), then read behind the resistance. Solved behind it instead, the terminal's V is in no row to better than
// the current Kirchhoff can resolve times R: at 1e9 Ω·m², a tenth of a volt off with every check passing, so no other
// retry is for these. A result, a reason, or null where there is no such terminal.
const OFF_SOURCE = 1e-6; // (V)
function unsupplied(model, controls) {
  const kinds = model.drive(controls).terminalKinds, passing = kinds.map((k) => (k === 'I' ? 'I' : 'V'));
  return kinds.flatMap((kind, k) => (kind === 'R' && forcedCurrent(model.layout, model.facts, passing, k) ? [k] : []));
}
function atItsSource(model, state, controls, options, within) {
  const names = unsupplied(model, controls).map((k) => model.terminals[k].name);
  if (!names.length) return null;
  const full = model.controlsOf(model.driveSample(controls)), at = startCall(model, state, { ...full, R: { ...full.R, ...Object.fromEntries(names.map((n) => [n, 0])) } }, null);
  if (at.reason) return { ok: false, reason: at.reason };
  const r = within(TRY.source, (o) => solveSteady(at.model, at.state, at.controls, o)), found = r?.ok ? r : within(2 * TRY.densities, (o) => fromDensities(at.model, at.state, at.controls, o)) ?? within(TRY.sourceWalk, (o) => fromElsewhere(at.model, at.state, at.controls, o));
  if (!found?.ok) return { ok: false, reason: `held at ${names.length > 1 ? 'their sources\' voltages' : 'its source\'s voltage'} instead: ${(found ?? r)?.reason ?? 'no state found in its share of work'}` };
  const back = startCall(at.model, found.state, full, null);
  if (back.reason) return { ok: false, reason: back.reason };
  const landed = newtonOn(model, back.state, controls, options);
  return landed.ok ? { ...landed, diagnostics: { ...landed.diagnostics, atSource: names } } : landed;
}

// The cold start, its retries and its ramp once more, Newton's steps taken in densities (densityStep): where a level
// has an exponential to climb that the cap on a step otherwise never lets it (a lit photoelectrode at 0 V, its face's
// reaction feeding electrons into the accumulation layer's depleted ones, θ 1 at every damping). A result, or null.
function fromDensities(model, state, controls, options) {
  const r = steadyOrIslands(model, state, controls, { ...options, densities: true });
  return r.ok ? { ...r, diagnostics: { ...r.diagnostics, densities: true } } : null;
}

// A cold state by any of the starts there are, for a drive a retry may begin at: the ramp and its retries, then in
// densities, then from the dark. (first: the ramp's refusal, where it has been run)
function anyStart(model, state, controls, options, first = solveSteady(model, state, controls, options)) {
  const r = islandRetry(first, (p) => solveSteady(model, state, controls, options, p), options);
  return r.ok || !startless(r) ? r : inDensities(model, state, controls, options, r) ?? lightHomotopy(model, state, controls, options) ?? r;
}
// (the same start, its first system already refused: no step was taken to take differently)
const inDensities = (model, state, controls, options, refused) => (/^the Newton system could not be solved at iteration 0:/.test(refused.reason) ? null : fromDensities(model, state, controls, options));
// One look at a drive a walk may begin at: the cold start there alone (still: no ramp, which would go by the same place
// each time), from the dark up where there is light, else as it is and in densities.
const LOOK_ITERATIONS = 100;
function look(model, state, controls, options) {
  const still = { ...options, still: true, maxIterations: Math.min(LOOK_ITERATIONS, options.maxIterations ?? Infinity) }, fromDark = lightHomotopy(model, state, controls, still);
  if (fromDark) return fromDark;
  const r = solveSteady(model, state, controls, still);
  return r.ok || !startless(r) ? r : inDensities(model, state, controls, still, r) ?? r;
}

// A device of two terminals, one held at a current, from its other end: the same steady state with that current drawn
// at the other terminal and this one held, every potential moved together by the difference (its gauge, on which
// nothing depends). The cold start chains its levels from the terminal that holds a voltage, and from one electrode of
// a cell they can reach the other 1e34 times off where from the other they arrive. Newton lands it on the drive asked,
// every check applying. A result, or null.
function fromItsOtherEnd(model, state, controls, options) {
  const kinds = model.drive(controls).terminalKinds, i = kinds.indexOf('I'), v = kinds.indexOf('V');
  if (kinds.length !== 2 || i < 0 || v < 0) return null;
  const full = model.controlsOf(model.driveSample(controls)), [open, held] = [model.terminals[i].name, model.terminals[v].name], V = full.V[held], { V: _v, I: _i, ...rest } = full;
  const at = startCall(model, state, { ...rest, V: { [open]: V }, I: { [held]: -full.I[open] || 0 } }, null);
  if (at.reason) return null;
  const r = solveSteady(at.model, at.state, at.controls, options);
  if (!r.ok) return null;
  const slot = at.model.layout.terminalSlot[v], there = (r.state.u[slot] + r.state.uLo[slot]) * model.VT;
  const back = startCall(at.model, r.state, { ...rest, V: { [held]: there }, I: full.I }, null);
  if (back.reason) return null;
  const { gauge, n } = model.layout, u = Float64Array.from(back.state.u), uLo = Float64Array.from(back.state.uLo), shift = new Float64Array(n).map((_, k) => gauge[k] * ((V - there) / model.VT));
  addToState(u, uLo, shift);
  const landed = newtonOn(model, { ...back.state, u, uLo }, controls, options);
  return landed.ok ? { ...landed, diagnostics: { ...landed.diagnostics, otherEnd: held } } : null;
}

// A walk in the drive from where the device does solve, where no start at the drive asked converges. From the state
// given (fromState), where one was and it is steady at its own drive, so that the answer stays on its branch. Else
// (fromElsewhere) from the open circuit, every held terminal but the first at no current (its drive variant, carry.js),
// which puts those voltages where the device has them by itself: where it has several steady states at the voltages
// asked, that leads to the one its open circuit does as the supply is turned up, the one a bench would show. Else from
// a share (WALK_FROM) of the way from the first's voltage to the ones asked, or WALK_OFF volts to a side of them,
// whichever solves first (shares only where the two are further apart than that). (Behind a resistance it is the source's voltage that moves.)
// Each a result, or a reason
// saying how far the walk got, or null where there is nothing to move or nowhere to start.
// A terminal nothing passes (an end with no contact on it, a particle's) is no supply: neither loosed nor the one that holds. And a
// drive variant a retry makes up may be no device, all its levels floating: then it is no start, and the first refusal stands.
const startCall = (...args) => { try { return atCall(...args); } catch (error) { if (error.name !== 'CompileError') throw error; return { reason: error.message }; } };
const WALK_STEP = 0.2, WALK_FAILS = 5, WALK_RUNS = 60, WALK_ITERATIONS = 12, WALK_LAST = 50, WALK_FROM = [0.5, 0.75, 0.25], WALK_OFF = [0.5, -0.5];
function fromState(model, state, controls, options) {
  const from = state?.driveSample, to = model.driveSample(controls);
  if (!(from instanceof Float64Array) || from.length !== to.length || from.every((v, k) => v === to[k])) return null;
  const own = runNewton(model, state, model.controlsOf(from), options);
  return own.ok ? walk(model, own.state, from, controls, options, 'the state given') : null;
}
function fromElsewhere(model, state, controls, options) {
  const kinds = model.drive(controls).terminalKinds, passes = (t) => model.terminals[t].passes !== false, first = kinds.findIndex((k, t) => k === 'V' && passes(t));
  const loose = kinds.flatMap((k, t) => (k !== 'I' && t !== first && passes(t) ? [t] : []));
  if (first < 0 || !loose.length || !model.layout.kind.some((k, s) => k === 'level' && model.layout.gauge[s] !== 0)) return null; // (no voltage moves a device without a charge in it)
  const to = model.driveSample(controls), full = model.controlsOf(to), names = loose.map((t) => model.terminals[t].name);
  const moved = (V) => { const hat = Float64Array.from(to); loose.forEach((t) => { hat[t] = V(t); }); return hat; };
  const open = startCall(model, state, { ...full, V: Object.fromEntries(Object.entries(full.V).filter(([n]) => !names.includes(n))), R: undefined, I: { ...full.I, ...Object.fromEntries(names.map((n) => [n, 0])) } }, null);
  const rest = open.reason ? null : look(open.model, open.state, open.controls, options);
  if (rest?.ok) {
    options.budget?.progress?.();
    const from = moved((t) => { const s = open.model.layout.terminalSlot[t]; return rest.state.u[s] + rest.state.uLo[s]; }), back = startCall(open.model, rest.state, model.controlsOf(from), null);
    if (!back.reason) return walk(model, back.state, from, controls, options, 'its open circuit');
  }
  const shares = loose.some((t) => model.VT * Math.abs(to[t] - to[first]) > WALK_OFF[0]) ? WALK_FROM.map((f) => moved((t) => to[first] + f * (to[t] - to[first]))) : [];
  for (const from of [...shares, ...WALK_OFF.map((d) => moved((t) => to[t] + d / model.VT))]) {
    const r = look(model, state, model.controlsOf(from), options);
    if (!r.ok) continue;
    options.budget?.progress?.();
    return walk(model, r.state, from, controls, options, 'a nearby drive');
  }
  return null;
}
// The walk: the whole drive (held voltages, currents, lights) in a line from the sample from, where state is steady, to
// the controls, by at most WALK_STEP volts at a time, or a quarter of the way in a current or a light; a step halved where
// Newton fails, doubled where it doesn't, each from the line through the last two. Newton has WALK_ITERATIONS there (nearly
// every step that passes takes fewer), then WALK_LAST in densities; a state whose rows pass and whose parts don't balance
// goes on from where it is (lastParts). It stops at WALK_FAILS failed steps or WALK_RUNS runs, so that a refusal is told in time.
function walk(model, state, from, controls, options, where) {
  const to = model.driveSample(controls), kinds = model.drive(controls).terminalKinds, moves = from.map((v, k) => to[k] - v);
  const volts = model.VT * moves.reduce((most, d, k) => (k < kinds.length && kinds[k] !== 'I' ? Math.max(most, Math.abs(d)) : most), 0);
  const longest = Math.min(1, volts > 0 ? WALK_STEP / volts : 1, moves.some((d, k) => d !== 0 && !(k < kinds.length && kinds[k] !== 'I')) ? 0.25 : 1);
  const at = (f) => (f === 1 ? controls : model.controlsOf(from.map((v, k) => v + f * moves[k])));
  const said = (f) => model.terminals.flatMap((t, k) => (moves[k] === 0 ? [] : [`${t.name} at ${kinds[k] === 'I' ? `${((from[k] + f * moves[k]) * FARADAY).toPrecision(4)} ${U(model).current}` : `${((from[k] + f * moves[k]) * model.VT).toPrecision(4)} V`}`])).join(', ') || `${(100 * f).toPrecision(3)}% of the way in light`;
  const quick = { ...options, maxIterations: Math.min(WALK_ITERATIONS, options.maxIterations ?? OPTIONS.maxIterations) };
  let here = { f: 0, state }, before = null, step = longest, runs = 0, fails = 0, last;
  while (here.f < 1 && runs < WALK_RUNS && fails < WALK_FAILS) {
    const f = Math.min(1, here.f + step), c = at(f), go = (start, o = quick) => { runs++; return newtonOn(model, start, c, o, options); };
    let r = null;
    if (before) {
      const u = Float64Array.from(here.state.u), uLo = Float64Array.from(here.state.uLo), lean = u.map((x, k) => x - before.state.u[k] + (uLo[k] - before.state.uLo[k]));
      addToState(u, uLo, lean, (f - here.f) / (here.f - before.f));
      r = go({ ...here.state, u, uLo });
    }
    if (!r?.ok) r = go(here.state);
    if (!r.ok) r = go(here.state, { ...quick, maxIterations: Math.min(WALK_LAST, options.maxIterations ?? OPTIONS.maxIterations), densities: true });
    if (!r.ok) { last = r; step = (f - here.f) / 2; fails++; continue; }
    before = here;
    here = { f, state: r.state, r };
    options.budget?.progress?.();
    step = Math.min(2 * step, longest);
  }
  if (here.f < 1) return { ok: false, reason: `a walk in the drive from ${where} (${said(0)}) stalled with ${said(here.f)}: ${last ? last.reason : `${runs} runs spent`}` };
  return { ...here.r, diagnostics: { ...here.r.diagnostics, walk: { from: model.controlsOf(from), runs } } };
}

// A march in the voltage, where the policy above refused a terminal held at a current (a floating
// continuation): the same device with that terminal held at a voltage instead (its drive variant, carry.js),
// solved where every held terminal rests (the first held voltage), then stepped 2 V_T at a time toward the
// held current (halved where Newton fails, to V_T/64; at most 120 steps, 240 V_T) until its current crosses
// it, and Newton at the held current from the step that crossed (then the one before). Where the held
// current's border is singular at the rest the policy starts from, a junction's conductance there below the
// rows' rounding, this starts where it is resolved: a Si p/n diode at 150 K, J_s ~ 3e-27 A/m², its
// conductance at rest ~1e-25 S/m² against row terms ~1e9, held cold at +10 A/m². At a held current of 0 where
// that rest is an equilibrium (every species channel at zero affinity, none driven: no light, pump or flow),
// it is the answer: an equilibrium carries no current, so the terminal's V is the others' by thermodynamics,
// which the held-current rows can't resolve there (any V within ~0.6 V passes them to rounding at 150 K).
// Behind a resistance the same, its current crossing the load line's, (V_s − V)/R, in place of the held one.
// Only one terminal held at a current or behind a resistance, beside one held at a voltage, and one a steady current can pass
// (facts.js forcedCurrent: a plate's V is its charge's, not a rest's). null where it doesn't apply; else the
// result, or a reason saying how far it got. far: in strides of up to half the way come, each from the line through the last two states, until a real device has
// long broken down (conditions.js brokenDown) or FAR_VOLTS, then seen: { model (the terminal at a voltage), state, name, given, volts, current, half (the current at about
// half those volts), broken, spent (a reactant used up on the way) }.
const MARCH_STEPS = 120, MARCH_RUNS = 200;
// where a march may mend a refusal: at no rest found, or a held current's ramp that never got off it (there a junction's current is e^V of its least step, where a march in
// the voltage goes evenly), and behind a resistance at any fraction, whose load line a march crosses
const marchable = (model, { diagnostics }) => !(diagnostics.rampStalled > (model.drive().terminalKinds.includes('R') ? 1 : 1e-2));
function voltageMarch(model, state, controls, options, met, last = false, far = false) {
  const kinds = model.drive().terminalKinds, held = kinds.flatMap((k, j) => (k === 'V' ? [] : [j]));
  const v0 = kinds.findIndex((k) => k === 'V');
  if (held.length !== 1 || v0 < 0) return null;
  // (the controls in full, every terminal named: the drive sample's)
  const full = model.controlsOf(model.driveSample(controls)), t = held[0], { name, R } = model.terminals[t], behind = kinds[t] === 'R', given = behind ? full.V[name] : full.I[name];
  // (what the terminal's drive passes at V: the held current, or the load line's)
  const load = (V) => (behind ? (given - V) / R : given);
  if (!Number.isFinite(given) || forcedCurrent(model.layout, model.facts, kinds.map((_, k) => (k === t ? 'I' : 'V')), t)) return null;
  const Vm = variant(model, { [name]: 'V' }).at(behind ? { ...controls, R: undefined } : controls);
  const at = (V) => ({ ...full, V: { ...full.V, [name]: V }, I: undefined, R: undefined });
  const strip = ({ I, R: _, ...rest }) => rest;
  const V0 = full.V[model.terminals[v0].name];
  // (the state's held amounts carried over, where one was given: carry.js's V ← I switch)
  const from = state ? atCall(model, state, { ...strip(at(V0)), ...(behind && { R: { [name]: 0 } }) }, null) : null;
  // (last: in the policy's last retries, from any start that solves, the one refused before not run again)
  let r = last || far ? anyStart(Vm, from?.state ?? null, strip(at(V0)), options, last ? met.refused : undefined) : solveSteady(Vm, from?.state ?? null, strip(at(V0)), options);
  if (!r.ok) {
    met.refused = r;
    return null;
  }
  const current = (st) => passing(Vm, st, t);
  const back = (st) => atCall(Vm, st, full, null);
  const I0 = current(r.state);
  if (load(V0) === 0 && atRest(Vm, r.state)) {
    const a = back(r.state);
    if (a.reason) return null;
    return { ...r, state: a.state, diagnostics: { ...r.diagnostics, equilibrium: { terminal: name, V: V0 } } };
  }
  if (load(V0) === I0) return null;
  const sign = Math.sign(load(V0) - I0), what = behind ? `load line from ${given} V behind ${R}` : `held ${given} A/m²`;
  let V = V0, I = I0, Vp = V0, Ip = I0, prev = null, step = 2, steps = 0, runs = 0;
  const start = r, passed = [[V0, I0]], quick = far ? { ...options, maxIterations: Math.min(FAR_ITERATIONS, options.maxIterations ?? Infinity) } : options;
  // (from the line through the last two states, then from the last)
  const onward = (next) => {
    if (far && prev) {
      const u = Float64Array.from(r.state.u), uLo = Float64Array.from(r.state.uLo), k = (next - V) / (V - Vp);
      addToState(u, uLo, u.map((v, q) => k * ((v - prev.state.u[q]) + (uLo[q] - prev.state.uLo[q]))));
      const n = runNewton(Vm, { ...r.state, u, uLo }, strip(at(next)), quick);
      if (n.ok) return n;
    }
    return runNewton(Vm, r.state, strip(at(next)), quick);
  };
  const seenAt = (broken) => ({ ok: false, reason: `a march in ${name}'s voltage, held there instead, reached ${V.toPrecision(4)} V (${I.toPrecision(4)} A/m²) without crossing the ${what}`,
    seen: { model: Vm, state: r.state, name, given, volts: V, current: I, half: passed.findLast(([v]) => Math.abs(v - V0) <= 0.55 * Math.abs(V - V0))[1], broken, spent: usesUp(Vm, start.state, r.state) } });
  while (steps < MARCH_STEPS && runs < MARCH_RUNS) {
    const next = V + sign * step * model.VT;
    const n = onward(next);
    runs++;
    if (!n.ok) {
      step /= 2;
      if (step < (far ? 0.25 : 1 / 64)) return { ok: false, reason: `a march in ${name}'s voltage, held there instead, stalled at ${V.toPrecision(4)} V (${I.toExponential(3)} A/m² there): ${n.reason}` };
      continue;
    }
    // (no test that the current grows each step: near the rest it is rounding, 1e-26 A/m² up and
    // down at 150 K; the cap bounds a march that never crosses)
    prev = r; Vp = V; Ip = I; r = n; V = next; I = current(n.state); steps++; step = Math.min(far ? Math.max(2, Math.abs(V - V0) / (2 * model.VT)) : 2, step * 2);
    if (far) passed.push([V, I]);
    if ((I - load(V)) * sign < 0) {
      if (far && brokenDown(Vm, n.state.u, n.state.uLo).some((w) => w.severity >= FAR_BROKEN)) return seenAt(true);
      if (far && Math.abs(V - V0) >= FAR_VOLTS) return seenAt(false);
      continue;
    }
    const land = (st) => {
      const a = back(st.state);
      if (a.reason) return null;
      const landed = runNewton(model, a.state, controls, options);
      return landed.ok ? { ...landed, diagnostics: { ...landed.diagnostics, march: { terminal: name, steps, runs, crossed: V } } } : null;
    };
    const landed = land(r) ?? land(prev);
    if (landed) return landed;
    // (from no nearer than the last step's ends Newton may not land: where a level far from the terminal is fed by leakage, it has to move with the current, and only the held
    // voltage's rows see it. So on at held voltages, by false position (Illinois's), to where the current is the drive's, and from there)
    let ends = [{ V: Vp, g: Ip - load(Vp), r: prev }, { V, g: I - load(V), r }], side = 0, near = null;
    for (let k = 0; k < 24 && runs < MARCH_RUNS; k++) {
      const [p, q] = ends, log = far && !behind && (p.g + given) / given > 0 && (q.g + given) / given > 0, [gp, gq] = log ? [p, q].map((e) => Math.log((e.g + given) / given)) : [p.g, q.g], at0 = p.V - (gp * (q.V - p.V)) / (gq - gp), mid = at0 > Math.min(p.V, q.V) && at0 < Math.max(p.V, q.V) ? at0 : (p.V + q.V) / 2;
      const n = runNewton(Vm, (Math.abs(p.g) < Math.abs(q.g) ? p : q).r.state, strip(at(mid)), options);
      runs++;
      if (!n.ok) break;
      const now = current(n.state), g = now - load(mid);
      near = n;
      if (Math.abs(g) <= 1e-12 * Math.abs(now) || mid === p.V || mid === q.V) break;
      if (g * sign < 0) { ends = [{ V: mid, g, r: n }, side === -1 ? { ...q, g: q.g / 2 } : q]; side = -1; } else { ends = [side === 1 ? { ...p, g: p.g / 2 } : p, { V: mid, g, r: n }]; side = 1; }
    }
    const nearer = near && land(near);
    if (nearer) return nearer;
    return { ok: false, reason: `a march in ${name}'s voltage, held there instead, crossed the ${what} at ${V.toPrecision(4)} V, and Newton from there refused` };
  }
  return { ok: false, reason: `a march in ${name}'s voltage, held there instead, reached ${V.toPrecision(4)} V (${I.toExponential(3)} A/m²) in ${steps} steps without crossing the ${what}` };
}
// every species channel at zero affinity (to 1e-9 RT) and none driven: an equilibrium
function atRest(model, st) {
  const acc = new Float64Array(2);
  for (const c of model.layout.channels) {
    if (c.lamp >= 0 && st.driveSample[c.lamp] === 0) continue; // (a light at 0 drives nothing)
    if (c.work) return false;
    if (c.carries !== 'species' || !c.law || !c.affinity || !c.inputs?.length) continue;
    const k = c.affinity.input < 0 ? c.inputs.length + c.affinity.input : c.affinity.input;
    if (!(Math.abs(affine(c.inputs[k], st.u, st.uLo, st.driveSample, acc)) <= 1e-9)) return false;
  }
  return true;
}

// A refusal behind a resistance at a terminal no steady current can pass (facts.js forcedCurrent): its V
// there is its source's, so the refusal is the device's held at that V, which may sit volts from where it
// rests at open circuit (a K⁺ contact loaded to 0 V on a region whose K⁺ is blocked: held there, that
// region's salt is e^{ΔV/2V_T} of its open circuit's as an ideal solution, absurdly concentrated). '' where
// none.
function atSource(model, controls) {
  const kinds = model.drive().terminalKinds, passing = kinds.map((k) => (k === 'I' ? 'I' : 'V'));
  const said = [];
  model.terminals.forEach((t, k) => {
    if (kinds[k] !== 'R') return;
    const w = forcedCurrent(model.layout, model.facts, passing, k);
    if (!w) return;
    const what = describeCombination(model, w.filter(([s]) => s < model.facts.ns));
    const Vs = controls.V?.[t.name] ?? t.V;
    said.push(`No steady current can pass '${t.name}': ${what ? `the amount ${what} changes only by its current` : 'its charge changes only by its current (a plate)'}, so what it would put in has no way out, and at a steady state nothing drops across its resistance: its V is its source's, ${Vs} V, and this is the device held there, which may be volts from where it rests (solve({ I: { ${t.name}: 0 } }) gives its open circuit)`);
  });
  return said.length ? `. ${said.join('. ')}` : '';
}

// A steady result's warnings (names.js names them): the state solves the model, but the model may not
// describe it (Debye–Hückel past its range, Boltzmann carriers past degeneracy, a layer the grid doesn't
// resolve: conditions.js cautions); a converged state whose distance from the root isn't bounded
// (diagnostics.unbounded, finishUnbounded); a cold start that set a terminal's conserved charge, under a held
// current, to 0. Said, never refused.
// (cold.sealed speaks only where a cold start chose for the user: a sealed stretch's amount is the c0 the
// definition gave, which is no news, but a terminal's charge conserved under a held current starts at 0,
// which nothing in the definition said; said of every first solve of every sealed cell, it would teach its
// reader to skip it. A battery's charge is conserved too, but only together with what its electrodes hold, its c0.
// So a terminal counts where some combination is of charge alone, the amounts eliminated; and of those the net charge
// of each piece of the device its ions or electrons run through (a metal plate's, a solution's) is no amount a c0 gives, being neutral)
export function chargedAtRest(model, controls = {}) {
  const { facts: { ns, stretches }, layout: L, spec: { grid, regions } } = model, rows = model.drive(controls).conserved.map((w) => new Map(w));
  if (!rows.some((w) => [...w.keys()].some((s) => s >= ns))) return [];
  const root = regions.map((_, r) => r), find = (r) => (root[r] === r ? r : find(root[r])), pieces = new Map();
  const charged = stretches.lists.map((list, s) => ({ s, z: L.gauge[list[0]], at: list.map((row) => grid.nodeRegion[L.node[row]]) })).filter(({ z }) => z);
  for (const { at } of charged) for (const r of at) root[find(r)] = find(at[0]);
  for (const { s, z, at: [r] } of charged) pieces.set(find(r), (pieces.get(find(r)) ?? new Map()).set(s, z));
  rows.push(...pieces.values());
  for (let s = 0; s < ns; s++) {
    const k = rows.findIndex((w) => w.get(s));
    if (k < 0) continue;
    const [pivot] = rows.splice(k, 1), p = pivot.get(s);
    for (const w of rows) {
      const q = w.get(s);
      if (!q) continue;
      // (whole numbers stay whole: p·w − q·pivot)
      for (const i of new Set([...w.keys(), ...pivot.keys()])) w.set(i, p * (w.get(i) ?? 0) - q * (pivot.get(i) ?? 0));
    }
  }
  return model.terminals.filter((_, t) => rows.some((w) => w.get(ns + t))).map((t) => t.name);
}
export const coldCharge = (held) => ({ code: 'cold.sealed', terminals: held, message: `This started with no charge on ${held.map((n) => `'${n}'`).join(' or ')}, whose current is set, not ${held.length > 1 ? 'their voltages' : 'its voltage'}: ${held.length > 1 ? 'the voltages' : 'the voltage'} shown there ${held.length > 1 ? 'follow' : 'follows'} from that choice.`, fix: 'To keep a charge, start from a result that has it: pass from.', detail: `a cold start: the charge of ${held.map((n) => `'${n}'`).join(' and ')}, conserved under ${held.length > 1 ? 'their' : 'its'} held current, starts at 0 (uncharged), which the definition doesn't say: start from a state to keep its own` });

// A steady state is a root of its balances to what the solve resolves. Each stretch's reactions and exchanges
// must cancel (stretchBalance), against their own sum and against a floor: what a level change of atolRT
// across each rate moves it. Beside a metal that floor is large (its conductance's), and a stretch whose
// every rate a throttle has taken below it passes on the floor alone, its rates not cancelling at all. A
// reaction far from equilibrium there isn't balanced, it's frozen: the state moves, too slowly for anything
// to show (an advance from it doesn't), and isn't the rest. Where a terminal floats, its V then isn't set by
// any couple but by where the start left its charge (a floating Pt under a full chloride layer, its iron
// couple 135 RT from equilibrium at ~1e-43 mol/(m²·s), can stop volts apart from one start to the next,
// either "steady"). Said, not refused: a passivated electrode is real, and a page may want the arrested state
// (whose real open circuit, a corrosion potential, is the mixed potential its residual currents set, which
// here are nothing). Far: FROZEN_RT from equilibrium (e^10 of forward over backward; at rest the affinities
// are rounding's, ~1e-10 RT). A stretch that cancels, a held voltage's supply matching the reaction it feeds,
// isn't frozen however slow.
const FROZEN_RT = 10;
function frozenReactions(model, state) {
  const L = model.layout, D = model.facts, ns = D.stretches.lists.length, Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  // (the state's evaluation, as the solve that made it left it: assemble.js evaluateState)
  const ws = evaluateState(model, state.u, state.uLo, Vhat, workspace(model)), acc = new Float64Array(2);
  const sum = new Float64Array(ns), size = new Float64Array(ns);
  for (const { channel: c, col } of D.columns) {
    const r = rateOf(c, state.u, ws) * c.scale;
    for (const [s, v] of col) if (s < ns) { sum[s] += v * r; size[s] += Math.abs(v * r); }
  }
  // (only a stretch nothing supplies freely: one a held level feeds through a terminal held at a
  // voltage or behind R, or a bath, takes up whatever rate its reactions leave, so a slow reaction there
  // is balanced however slow, a metal at a held voltage passing 1e-43 mol/(m²·s) of a throttled couple,
  // the link's rounding, 3e-26, the larger; one fed only at a held current, I/F, or sealed, must make
  // its own reactions cancel)
  const kinds = model.drive(state.controls ?? {}).terminalKinds, free = new Uint8Array(ns);
  for (const { channel: c, col } of D.columns) {
    if (!c.readback.some(({ h }) => { const t = L.readbacks[h].terminal; return !(t >= 0) || kinds[t] !== 'I'; })) continue;
    for (const [s] of col) if (s < ns) free[s] = 1;
  }
  const found = [];
  for (const { channel: c, col } of D.columns) {
    if (c.slot >= 0 || !c.law || !c.A) continue;
    const A = affine(c.A, state.u, state.uLo, Vhat, acc);
    if (!(Math.abs(A) >= FROZEN_RT)) continue;
    const open = [...col].find(([s]) => s < ns && !free[s] && size[s] > 0 && !(Math.abs(sum[s]) <= OPTIONS.kirchhoffTol * size[s]));
    if (!open) continue;
    found.push({ c, A, rate: rateOf(c, state.u, ws) * c.scale, s: open[0] });
  }
  if (!found.length) return null;
  found.sort((a, b) => Math.abs(b.A) - Math.abs(a.A));
  const f = found[0], spec = model.spec, at = (x) => Number(x.toPrecision(3)).toExponential();
  // (its equation where it is a face's reaction; the terminals held at a current that feed its stretch)
  const m = /^bv(\d+)@(\d+)$/.exec(f.c.id), equation = m && spec.faces[+m[2]]?.reactions?.[+m[1]]?.equation;
  const floats = model.terminals.filter((t, k) => kinds[k] === 'I' && D.columns.some(({ channel: c, col }) => col.has(f.s) && c.readback.some(({ h }) => L.readbacks[h].terminal === k))).map((t) => `'${t.name}'`);
  // (a lone floating electrode's voltage at which this reaction would rest: its affinity moves by n/V_T a volt, n its electrons, at levels that stay)
  const metal = m && floats.length === 1 && spec.faces[+m[2]].reactions[+m[1]].nu.find((t) => t.plane === 'metal' && spec.species[t.i]?.z === -1), name = floats.length === 1 && floats[0].slice(1, -1), slot = L.slotOf.get(`V@${name}`);
  const rest = metal && slot !== undefined ? fig((state.u[slot] + state.uLo[slot] - f.A / metal.nu) * model.VT, 3) : null;
  return {
    code: 'solve.frozen', where: named(spec, f.c.id), affinity: f.A, rate: f.rate, ...(rest !== null && { terminal: name, V: Number(rest) }),
    message: `${equation ? `The reaction ${equation}` : named(spec, f.c.id).replace(/^./, (c) => c.toUpperCase())} is stuck ${fig((Math.abs(f.A) * model.spec.RT) / 1000)} kJ/mol from equilibrium, so ${floats.length ? `the voltage of ${floats.join(' and ')}` : 'what it would settle'} is only where the calculation started.`,
    fix: `${rest !== null ? `Solve at V: { ${name}: ${rest} } first, then from that result at I: { ${name}: 0 }` : 'Start from a state near that reaction\'s equilibrium'}.`,
    detail: `steady only to what the solve resolves: ${named(spec, f.c.id)}${equation ? ` (${equation})` : ''} sits ${Math.abs(f.A).toPrecision(3)} RT from equilibrium at a net rate of ${at(f.rate)} ${U(model).flux}${found.length > 1 ? ` (and ${found.length - 1} more reaction${found.length > 2 ? 's' : ''} so)` : ''} that nothing balances: the rates into ${named(spec, L.keys[D.stretches.lists[f.s][0]])} and its stretch add to ${at(sum[f.s])} of ${at(size[f.s])}, where a steady state cancels them. Its rate is throttled below what the solve resolves (its sites covered, or its rate constant): a frozen state, not the rest${floats.length ? `, and the voltage of ${floats.join(' and ')}, at a held current, is where the start left its charge, not one a reaction sets` : ''}. Solved from another start (held at the voltage of that reaction's equilibrium, then released) it may find the rest`,
  };
}

export function steadyWarnings(model, out, { cold = false, controls = {} } = {}) {
  if (!out.ok) return [];
  const st = out.state, warnings = cautions(model, st.u, st.uLo, st.driveSample ?? model.driveSample(st.controls ?? {}));
  const still = frozenReactions(model, st);
  if (still) warnings.push(still);
  if (out.diagnostics?.unbounded) {
    const { within } = out.diagnostics, small = within !== null && within <= VISIBLE, mV = figVolts(within * model.VT);
    warnings.push({ code: 'solve.unbounded', ...(small && { note: true }), message: small ? `Every balance closes, and what is left to solve is about ${mV}, less than a page shows.`
      : `${within === null ? 'A voltage or level here may still be off, by how much couldn\'t be told' : `A voltage or level here may still be off by about ${mV}`}, though every balance closes.`, ...(!small && { fix: 'Before trusting a reading, compare it with a solve from a nearby drive (from: r), or on a finer grid.' }), detail: `converged, but its distance from the steady state isn't bounded (the state carries no errorBound): ${out.diagnostics.unbounded}` });
  }
  // (a steady state out of reach: a note where it takes under a year, which a page's reader may wait for. Not beside a
  // concentration no solution has, or cells that don't hold their ions' fluxes: the leak that sets the time is then the
  // grid's, 3.5e14 years for a salt that settles in 20 ms)
  if (out.diagnostics?.slowest && !warnings.some((w) => ['statistics.concentrated', 'grid.depleted', 'grid.drift'].includes(w.code))) {
    const { time, species, node } = out.diagnostics.slowest, names = species.map((i) => speciesLabel(model.spec, i)), where = wording(model.spec).region(model.spec.grid.nodeRegion[node]);
    warnings.push({ code: 'solve.slow', where, time, ...(time < YEAR && { note: true }), message: `Only very slow flows set the ${names.length > 1 ? `${names.slice(0, -1).join(', ')} and ${names.at(-1)}` : names[0]} in ${where}: this is the steady state, and the device would need ${figTime(time)} to reach it.`,
      ...(time >= YEAR && { fix: `For what it does meanwhile, run it from c0 over a much shorter time, dev.advance({ by: … }), in which ${names.length > 1 ? 'they stay near where they began' : 'it stays near where it began'}.` }),
      detail: `a steady state solved for with the summed balance of ${out.diagnostics.slowParts > 1 ? `${out.diagnostics.slowParts} parts` : 'a part'} only slow flows reach (a slow reaction, or what leaks through a barrier); the slowest, ${names.join(' + ')} in ${where}, relaxes in ${time.toExponential(1)} s, its amounts over what one more mol/(m²·s) moves them by` });
  }
  const held = cold ? chargedAtRest(model, controls) : [];
  if (held.length) warnings.push(coldCharge(held));
  return warnings;
}

// The finish's verdict (finishUnbounded): where it doesn't bound the distance, Newton again from
// the certified state, on island rows where it has islands, to a correction RESOLVED below
// stepTol, every check applying again. Its state is kept when it certifies (its correction is the
// accurate one, and 1e-3 of the first's bar); otherwise the first, saying why it isn't bounded.
// For solve, and for a caller of newton with nothing else to bound its state (branch's landing).
export function bounded(model, result, controls, options = {}) {
  const first = result.diagnostics.unbounded;
  // (a state at its rows' rounding floor, with no island: Newton again on the same rows rounds the same)
  if (!result.ok || !first || result.diagnostics.floor) return result;
  const stepTol = options.stepTol ?? OPTIONS.stepTol;
  let refined;
  try {
    refined = runNewton(model, result.state, controls, options, { useIslands: true, correctionTol: RESOLVED * stepTol, slowParts: partsOf.get(result.state.u) });
  } catch (error) {
    // (a budget spent in the refinement keeps the converged state it refines, unbounded, saying so)
    if (error !== BUDGET_SPENT) throw error;
    return { ...result, diagnostics: { ...result.diagnostics, unbounded: `${first}; its refinement was cut short by the budget (budgetMs ${options.budget.ms})`, refinement: { from: first, budgetSpent: true } } };
  }
  if (!refined.ok) {
    // (at the rows' rounding floor it measured what the first couldn't)
    const floor = refined.diagnostics?.floor;
    return { ...result, diagnostics: { ...result.diagnostics, unbounded: `${first}; and Newton from it on island rows refused: ${refined.reason}`, ...(floor && { within: Math.max(floor.rounding, floor.correction) }), refinement: { from: first, refused: refined.reason } } };
  }
  // A refinement that took no step measured the first state's accurate correction below RESOLVED
  // of stepTol: the first state is within that, and is kept as it was (its polish would move it by
  // rounding), now with its bound.
  if (refined.diagnostics.iterations === 0 && !refined.diagnostics.unbounded) {
    const { unbounded: _u, within: _v, ...d } = result.diagnostics;
    return { ...result, state: { ...result.state, errorBound: refined.state.errorBound },
      diagnostics: { ...d, refinement: { from: first, measured: refined.diagnostics.lastCorrection, iterations: 0, rows: refined.diagnostics.finish.rows } } };
  }
  // the policy's record (its route, ramp, retries) with the judged state's own: its worst row,
  // correction, finish and identities; the first run's finish under refinement
  const { worst, lastCorrection, finish, identities, unbounded, within, unchecked, slowParts, slowest, slowOff, ...work } = refined.diagnostics;
  const { worst: _w, lastCorrection: firstCorrection, finish: firstFinish, identities: _i, unbounded: _u, within: _v, slowOff: _o, ...policy } = result.diagnostics;
  return { ...refined, diagnostics: { ...policy, worst, lastCorrection, finish, identities, ...(unbounded && { unbounded, within }), ...(unchecked && { unchecked }), ...(slowParts && { slowParts }), ...(slowest && { slowest }), ...(slowOff && { slowOff }),
    refinement: { from: first, lastCorrection: firstCorrection, finish: firstFinish, ...work } } };
}

// a held current that changes a conserved amount (a plate charging) leaves no steady state: the reason What a
// singular Schur complement is singular in: the border's unknowns, those Newton solves together after the
// blocks (each conserved amount's law, by its species and region; a terminal's voltage at a held current or
// behind a resistance; the slots exchanged into it). A bare "operator: singular Schur complement" names
// nothing a user can act on.
// (a route from another drive's state: what a refusal of a cold start's guess can offer, said once)
const FROM_ELSEWHERE = 'Where the device solves at another drive (its terminals held at voltages, say), a state from there may start this one: dev.solve({ from: r, … })';
// (atStart: at a cold start's first iteration, where no drive was stepped: what's far is the start's guess,
// and neither a smaller step nor a larger c0 is the remedy)
function borderWords(model, laws, op, solved, atStart = false) {
  if (!/singular Schur complement/.test(solved)) return solved;
  const L = model.layout, { species, regions, grid } = model.spec, parts = [];
  const amounts = (laws ?? []).filter((law) => !law.local).map((law) => {
    const i = L.species[law.row], g = L.node[law.row];
    return i >= 0 && g >= 0 ? `the amount of ${species[i].name} held in ${regions[grid.nodeRegion[g]].name === `region ${grid.nodeRegion[g]}` ? `regions[${grid.nodeRegion[g]}]` : `region '${regions[grid.nodeRegion[g]].name}'`} and what it reaches` : `the law of ${L.keys[law.row]}`;
  });
  if (amounts.length) parts.push(`${amounts.length} conserved amount${amounts.length > 1 ? 's' : ''} (${amounts.join('; ')})`);
  const volts = model.terminals.filter((_, t) => L.terminalSlot[t] >= 0).map((t) => `contact or port '${t.name}'`);
  if (volts.length) parts.push(`the voltage of ${volts.join(' and ')} (its current held, or behind a resistance)`);
  const exchanged = [...new Set(op.diagnostics?.exchanges ?? [])].map((slot) => L.keys[slot]).filter(Boolean);
  if (exchanged.length) parts.push(`${exchanged.join(', ')} (exchanged into it for its pivots)`);
  return `the operator's border, the unknowns solved together after the blocks, is singular${parts.length ? `: ${parts.join('; ')}` : ''}. ${atStart
    ? `At the cold start's guess no correction moves them consistently: no drive was stepped, so it's the guess that's far from a steady state. ${FROM_ELSEWHERE}`
    : "At this drive no correction moves them consistently; a drive that far past the last solved state can ask more of a conserved amount than it holds (a smaller step of the drive, or the amounts' c0)"}`;
}

function noSteadyState(model, drive, Vhat) {
  for (const list of drive.prescribed) {
    const rate = list.reduce((a, [t, w]) => a + w * Vhat[t], 0);
    if (rate !== 0) return { fault: { kind: 'charging', terminals: list.map(([t]) => model.terminals[t].name) }, reason: `the held current${list.length > 1 ? 's' : ''} at ${list.map(([t]) => model.terminals[t].name).join(' and ')} change${list.length > 1 ? '' : 's'} a conserved amount at ${(rate * FARADAY).toExponential(3)} ${U(model).current} of charge (what passes in has no way out: a plate or a sealed store charging): there is no steady state (advance it)` };
  }
  // (and what the lights make that nothing takes back, or out: facts.js fedCombinations. To a part in 1e9, two lights'
  // rates written to cancel)
  const lit = new Set(model.layout.channels.filter((c) => c.lamp >= 0 && c.law && c.work?.by === 'light' && Vhat[c.lamp] !== 0).map((c) => c.lamp));
  if (lit.size) for (const { w, by, currents } of fedCombinations(model.layout, model.facts, drive.kinds, lit)) {
    const parts = [...by.map(([c, a]) => a * c.params[0] * Vhat[c.lamp] * c.scale), ...currents.map(([t, x]) => x * Vhat[t])], rate = parts.reduce((t, x) => t + x, 0);
    if (!(Math.abs(rate) > 1e-9 * parts.reduce((t, x) => t + Math.abs(x), 0))) continue;
    const D = model.facts, L = model.layout, names = [...new Set(by.map(([c]) => L.lights[c.lamp - model.terminals.length]))];
    // (the species whose amounts grow as it goes, whatever the combination's sign; or, where every one of them falls, those)
    const of = (keep) => [...new Set(w.filter(([s, x]) => s < D.ns && keep(x)).map(([s]) => L.species[D.stretches.lists[s][0]]))], grows = of((x) => x * rate > 0);
    return { fault: { kind: 'filling', species: grows.length ? grows : of(() => true), lights: names, more: grows.length > 0 }, reason: `${names.map((n) => `light '${n}'`).join(' and ')} change${names.length > 1 ? '' : 's'} an amount nothing else does, ${describeCombination(model, w)}, at ${rate.toExponential(3)} ${U(model).flux}: no reaction or contact takes it back, so there is no steady state (advance it)` };
  }
  return null;
}

// A ramp in a held current that stalls where the terminal's voltage was turning faster and faster per unit of
// current (the last three steps' slopes rising, the last 4 or more times the first's): the I–V curve's
// turning point (a current fold) likely lies just past the stall, beyond which this leg carries no steady
// state (a switch held just past its fold stalls at 99.99%, its slope there ten times the first's). A hint in
// the reason, not a diagnosis: '' where the voltage wasn't turning.
// (Not where an electrode's reaction has exhausted a participant at the electrode: there the voltage runs
// away toward a limiting current, mass transport carrying no more, which no branch reaches. A participant at
// under 1% of its most anywhere in the device, where the reaction reads it, at the last state the ramp
// reached, is that. Whether I(V) has another leg isn't checked, so the hint doesn't say: a redox cell's
// steady I(V) can fall past its plateau, the diffuse layer throttling the repelled ion.)
function limitingHint(model, state, name) {
  const s = exhaustedReactant(model, state);
  return s && `. At the ramp's last state ${s.species}, where the reaction of ${s.where} takes it${s.plane ? ' (at its plane, across the diffuse layer)' : ''}, is ${s.ratio.toExponential(2)} of its most in the device: the reaction has exhausted it there, so the held current at ${name} is past what transport to the electrode carried on this ramp, and the ramp found no steady state beyond it (a held current below it; advance to see the voltage run away; or branch in the current to see whether I(V) has another leg)`;
}
// the first electrode reaction's participant at under 1% of its most anywhere in the device, where the
// reaction reads it: at its node, or, across an analytic diffuse layer, at the layer's plane (the node's
// concentration times 1 − θ, θ its draw: draw.js drawReport). { species, i, where, face (its index, or -1 for
// a port), ratio, plane (true where the plane, not the node, ran out) } or null (also advance's run-away
// warning, advance.js). (The plane: a reactant the electrode repels runs out there while the node refills by
// diffusion, so the node can read a third of the bath's with the plane at θ = 1.)
export const exhaustedReactant = (model, state) => exhaustedReactants(model, state)[0] ?? null;
// every such participant, in the order of the faces' reactions
function exhaustedReactants(model, state) {
  if (!state) return [];
  const { spec, layout: L } = model, { grid, faces, ports = [], species } = spec;
  const sites = [];
  faces.forEach((fc, f) => {
    if (fc.structure !== 'conductor' || !fc.reactions?.length) return;
    const E = fc.planes[0].name === 'metal' ? grid.regionStart[f + 1] : grid.regionEnd[f];
    for (const rx of fc.reactions) if (!switchedOff(rx)) for (const t of rx.nu) if (t.plane === 'edge') sites.push({ g: E, i: t.i, where: `face '${fc.name}'`, face: f });
  });
  for (const p of ports) for (const rx of p.reactions ?? []) if (!switchedOff(rx)) for (const t of rx.nu ?? []) if (t.at === 'node') for (const { g } of p.nodes) sites.push({ g, i: t.i, where: `port '${p.name}'`, face: -1 });
  if (!sites.length) return [];
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {}), out = [];
  const ws = evaluate(model, state.u, state.uLo, Vhat, workspace(model)), c = new Map();
  for (const st of L.stores) if (st.of === 'species' && !st.isotherm && st.measure > 0 && /^amount@\d+:\d+$/.test(st.id)) c.set(`${st.box}:${st.species}`, ws.amount[st.index] / st.measure);
  // (each drawn participant's largest θ over its face's reactions, by face and species)
  const theta = new Map(), acc = new Float64Array(2);
  for (const ch of L.channels) {
    if (!isDrawn(ch.law)) continue;
    const f = +ch.id.slice(ch.id.indexOf('@') + 1), rx = faces[f]?.reactions?.[+ch.id.slice(2, ch.id.indexOf('@'))];
    if (!rx) continue;
    const free = rx.nu.filter((t) => t.plane === 'edge'), x = ch.inputs.map((a) => affine(a, state.u, state.uLo, Vhat, acc));
    for (const e of drawReport(ch.params, x, ws.rate[ch.index], ch.law)) {
      if (!e.drawn || e.k >= free.length) continue;
      const key = `${f}:${free[e.k].i}`;
      theta.set(key, Math.max(theta.get(key) ?? -Infinity, e.theta));
    }
  }
  for (const s of sites) {
    let most = 0;
    for (const [k, v] of c) if (k.endsWith(`:${s.i}`)) most = Math.max(most, v);
    const here = c.get(`${s.g}:${s.i}`);
    if (here === undefined || !(most > 0)) continue;
    const th = s.face >= 0 ? theta.get(`${s.face}:${s.i}`) : undefined, plane = th === undefined ? here : here * Math.max(0, 1 - th);
    if (plane < 1e-2 * most && !out.some((x) => x.i === s.i && x.where === s.where)) out.push({ species: species[s.i].name, i: s.i, where: s.where, face: s.face, ratio: plane / most, plane: here >= 1e-2 * most });
  }
  return out;
}

// the same, where it went between two states: not a reactant as scarce there to begin with, which says nothing of what came
// between. all: every one (by index) that went so at that place, since where two reactions share a face the first reactant's
// limit is passed on the other's, and the current is at a limit when both are gone
export function usedUp(model, before, after) {
  const now = exhaustedReactants(model, after), was = now.length ? exhaustedReactants(model, before) : [];
  const went = now.filter((x) => !was.some((y) => y.i === x.i && y.where === x.where && x.ratio > 0.1 * y.ratio));
  return went.length ? { ...went[0], all: went.filter((x) => x.where === went[0].where).map((x) => x.i) } : null;
}

// whether what went between two states is matter a current uses: an electrode's reactant, or ions that carried it. Electrons and holes that go, with what ions drift there beside
// them, are a depletion layer
const carriersAlone = (model, { electrode, ranOut }) => { const of = new Set(gapped(model).flatMap(({ n, p }) => [n, p])); return !electrode && !!ranOut && ranOut.species.some((i) => of.has(i)); };
function usesUp(model, before, after) {
  const ws = workspace(model), at0 = leastOfMost(model, evaluate(model, before.u, before.uLo, before.driveSample, ws)), there = evaluate(model, after.u, after.uLo, after.driveSample, ws);
  const electrode = usedUp(model, before, after), ranOut = emptied(model, at0, leastOfMost(model, there), there);
  return !!electrode || (!!ranOut?.carries && !carriersAlone(model, { electrode, ranOut }));
}

// (a runaway's refusal: an electrode's exhausted reactant where there is one, never the fold)
const limitingOnly = (model, ramped, state) => (ramped >= 0 && limitingHint(model, state, model.terminals[ramped].name)) || '';
function foldHint(trail, name, model, state, fallen) {
  const limit = model ? limitingHint(model, state, name) : null;
  if (limit) return limit;
  // (a species gone where it is least: what the current runs out of, whatever the voltage does on the way)
  if (fallen && !fallen.band) return `. At the ramp's last state ${fallen.species.map((i) => `eta@${fallen.box}:${i}`).join(' and ')} had fallen from ${fallen.from.toExponential(2)} to ${fallen.to.toExponential(2)} of its most in the device: this ramp ran out of it there, and found no steady state beyond (hold less, or advance to see it run out)`;
  const turn = turnsBack(trail);
  return turn === null ? '' : `. ${name}'s voltage was turning faster and faster per unit of current, ${turn.toPrecision(2)} times the ramp's first step at its last: a current fold (the I–V curve's turning point) likely lies just past the stall, beyond which this leg carries no steady state (branch in the current traces through it to the other leg)`;
}
// the last step's slope of V in the current over the first's, where the last three rose and it is over 4; else null
function turnsBack(trail) {
  if (trail.length < 4) return null;
  const slope = (k) => (trail[k][1] - trail[k - 1][1]) / (trail[k][0] - trail[k - 1][0]);
  const m = trail.length - 1, first = slope(1), s1 = slope(m - 2), s2 = slope(m - 1), s3 = slope(m);
  if (!(Math.abs(s3) >= 4 * Math.abs(first) && Math.abs(s3) > Math.abs(s2) && Math.abs(s2) > Math.abs(s1))) return null;
  return Math.abs(s3) / Math.abs(first);
}

// A homotopy in the light: where the policy refused, every light's rate (each channel a light drives, a
// constant law's rate: features.js light) scaled by s, solved at s = 1e-30 by solveSteady (the warm start,
// then the cold start and its ramp; and the policy's island retry, islandRetry), the charge homotopy below
// its fallback there, then Newton warm from each stage to s = 1, s growing by a factor that squares on
// success (to 100 at most) and takes its square root on a stall (refused below 1.5): 1.x's generation
// continuation's schedule. A lit junction's carriers sit decades from the dark start's, its quasi-levels
// split by ~ln(G); a cold Newton under the whole light can stall where the dark device's converges at once (a
// lit GaAs junction's open circuit can converge or stall on an ulp of its start). The last stage runs on the
// lights' own rates, restored exactly, so every check is the true model's. null where the model has no light;
// else the result, diagnostics.light { stages, scale } (the last scale reached), and what (the words its
// refusal names it by). A bulk reaction fed by a fixed participant alone (features.js generation: photon = e⁻
// + h⁺ from a photon reservoir at 3 eV, definition.md's spelling of a lamp) is a light too, its rate linear in
// its prefactor: without it a silicon cell under that generation stalls at the junction where the same rate
// as light solves.
const LIGHT_FROM = 1e-30;
function lightHomotopy(model, state, controls, options) {
  const Vhat = vhat(model, controls);
  const lit = model.layout.channels.filter((c) => (c.work?.by === 'light' && c.law && c.params.length === 1 && !(Vhat[c.lamp] === 0)) || c.generation);
  if (!lit.length) return null;
  const lamps = lit.some((c) => c.work?.by === 'light'), fed = lit.some((c) => c.generation);
  const what = `${lamps ? 'the light' : ''}${lamps && fed ? ' and ' : ''}${fed ? 'every reaction a fixed participant alone feeds' : ''}`;
  const rates = lit.map((c) => c.params[0]);
  const set = (s) => { forgetEvaluations(model); lit.forEach((c, k) => { c.params[0] = s === 1 ? rates[k] : s * rates[k]; }); };
  let stages = 0, scale = LIGHT_FROM;
  try {
    set(scale);
    let at = steadyOrIslands(model, state, controls, options);
    if (!at.ok && !options.still && at.diagnostics.rampStalled === undefined) {
      const h = chargeHomotopy(model, state, controls, options);
      if (h?.ok) at = h;
    }
    if (!at.ok) return { ok: false, what, reason: `at ${LIGHT_FROM} of it: ${at.reason}`, diagnostics: { light: { stages, scale: 0 } } };
    let islands = at.diagnostics.probeIslandRetry === true;
    let factor = 100;
    while (scale < 1) {
      const next = Math.min(1, scale * factor);
      set(next);
      const { islands: onIslands, ...r } = warmStage(model, at.state, controls, options, islands);
      islands = onIslands;
      stages++;
      if (r.ok) { at = r; scale = next; factor = Math.min(100, factor * factor); continue; }
      factor = Math.sqrt(factor);
      if (factor < 1.5) return { ok: false, what, reason: `stalled past ${scale.toPrecision(3)} of it: ${r.reason}`, diagnostics: { light: { stages, scale } } };
    }
    return { ...at, diagnostics: { ...at.diagnostics, light: { stages, scale } } };
  } finally {
    set(1);
  }
}

// A homotopy in the zero-charge offsets: where the policy refused, every capacitive store's constant (a
// capacitive face's or a plate's zeroCharge/V_T, the constant of a linear law's input: the charge it holds at
// zero drop) scaled by λ, solved at λ = 0 by the policy, then warm to λ = 1, its step doubling on success and
// halving on a stall (to 1e-3, then refused). A face far from its zero charge (zeroCharge 1.5 V from rest),
// at low salt or with a stiff Stern C, holds a charge whose diffuse excess is much of a thin cell's
// inventory, which Newton can't build from a flat start (a 0.1 µm cell's cold solves, many reached only this
// way). The last stage runs on the device's own constants, restored exactly, so every check is the true
// model's. null where the model has no such constant; else the result, its stages in diagnostics.homotopy.
function chargeHomotopy(model, state, controls, options) {
  const offsets = [];
  for (const st of model.layout.stores) {
    if (st.law !== linear) continue;
    for (const x of st.inputs) if (x.constant !== 0) offsets.push([x, x.constant]);
  }
  if (!offsets.length) return null;
  // (an evaluation remembered at one λ is no other's: assemble.js rememberEvaluation; and the assembly's
  // copy of the inputs' constants follows them, inputConstantsChanged)
  const set = (lambda) => { forgetEvaluations(model); for (const [x, c] of offsets) x.constant = lambda === 1 ? c : lambda * c; inputConstantsChanged(model); };
  let stages = 0;
  try {
    set(0);
    const start = steadyOrIslands(model, state, controls, options);
    if (!start.ok) return { ok: false, reason: `at λ = 0 (no offset): ${start.reason}`, diagnostics: { homotopy: { stages, lambda: 0 } } };
    let lambda = 0, step = 0.25, at = start;
    let islands = start.diagnostics.probeIslandRetry === true;
    while (lambda < 1) {
      const next = Math.min(1, lambda + step);
      set(next);
      const { islands: onIslands, ...r } = warmStage(model, at.state, controls, options, islands);
      islands = onIslands;
      stages++;
      if (r.ok) { at = r; lambda = next; step = Math.min(1, 2 * step); continue; }
      step /= 2;
      if (step < 1e-3) return { ok: false, reason: `stalled past λ = ${lambda.toPrecision(4)} (each offset that fraction of its own): ${r.reason}`, diagnostics: { homotopy: { stages, lambda } } };
    }
    return { ...at, diagnostics: { ...at.diagnostics, homotopy: { stages, of: offsets.length } } };
  } finally {
    set(1);
  }
}

// steady's retry from start.js's tier 3a (attempt, above): the start with φ̂ by neutrality where tier 3
// set charged levels; refused by an identity at its converged rows, the same from the voltages that run
// found where a terminal's V is an unknown (identities off for that run alone: its state is a start, not
// a result). A result, or null.
function neutralStart(model, V, controls, options, state, probeIslands) {
  const start = (extra) => {
    try {
      return { ...coldStart(model, V, { neutral: true, ...extra }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) };
    } catch (error) {
      if (error.name !== 'StartError') throw error;
      return null;
    }
  };
  const first = start({});
  if (!first) return null;
  const r = runNewton(model, first, controls, options, { probeIslands });
  if (r.ok) return { ...r, diagnostics: { ...r.diagnostics, neutralStart: true } };
  const slots = model.layout.terminalSlot;
  if (!r.diagnostics?.identities || !slots.some((s) => s >= 0)) return null;
  const found = runNewton(model, first, controls, { ...options, identities: false }, { probeIslands });
  if (!found.ok) return null;
  const second = start({ voltages: Array.from(slots, (s) => (s >= 0 ? found.state.u[s] + found.state.uLo[s] : undefined)) }); // (Array.from: terminalSlot is an Int32Array, whose map truncates)
  if (!second) return null;
  const r2 = runNewton(model, second, controls, options, { probeIslands });
  return r2.ok ? { ...r2, diagnostics: { ...r2.diagnostics, neutralStart: 'voltages' } } : null;
}

// At a current-held terminal with one reversible ion, seed its voltage by matching that
// ion's electrochemical potential at a voltage-held reservoir. The two terminal voltages
// can differ by volts even at equilibrium when the reservoirs use different references.
// A reaction or a blocked stretch can sustain a difference: this is only a Newton guess.
function matchingVoltages(model, start, V) {
  const L = model.layout, holds = L.holds.filter((h) => h.kind === 'level'), acc = new Float64Array(2);
  const voltages = [];
  for (const [t, kind] of model.drive().terminalKinds.entries()) {
    if (kind !== 'I') continue;
    const own = holds.filter((h) => h.terminal === t && L.readbacks[h.readback].gauge !== 0);
    if (own.length !== 1) continue;
    const h = own[0], slot = L.terminalSlot[t], form = h.level.form;
    if (form.slots.length !== 1 || form.slots[0] !== slot) continue;
    const species = L.readbacks[h.readback].species;
    const refs = holds.filter((r) => L.terminalSlot[r.terminal] < 0 && L.readbacks[r.readback].species === species && !r.level.form.slots.length);
    if (refs.length !== 1) continue;
    const level = (a) => affine(a.level, start.u, start.uLo, V, acc);
    const delta = (level(refs[0]) - level(h)) / form.weights[0];
    if (Number.isFinite(delta) && delta !== 0) voltages[t] = start.u[slot] + delta;
  }
  return voltages.length ? voltages : null;
}

// (a stretch whose holds' concentrations span this many decades or more starts mixed, and is named
// with the staged start where that stalls too: solveSteady)
const MIXED_FIRST = 3;
function solveSteady(model, state, controls, options, probeIslands = false) {
  if (state && state.modelKey !== model.key) throw new RangeError(`solve: the state is another model's (${state.modelKey}, not ${model.key})`);
  const charging = noSteadyState(model, model.drive(controls), model.driveSample(controls));
  if (charging) return { ok: false, ...charging, diagnostics: {} };
  const Vhat = vhat(model, controls);
  const warm = state ? runNewton(model, state, controls, options, { probeIslands }) : null;
  if (warm?.ok) return warm;
  // cold, holding what the state held where there is one (its laws' targets: a closed salt's
  // inventory must not fall back to its c0 because a warm start failed)
  // (a start the slice can't make is a reason, not a throw)
  const cold = (V, voltages) => ({ ...coldStart(model, V, { voltages }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) });
  // (a cold answer that is frozen, a reaction far from equilibrium that nothing balances at a rate the solve
  // can't resolve (frozenReactions), isn't the rest: once more from the start with each face plane balanced
  // (start.js balancePlanes), kept where it converges to a state that isn't. A floating Pt in Fe³⁺/Fe²⁺ with
  // Cl⁻ adsorbing, its plane started far off its tolerance, would land volts from its rest under a full
  // chloride layer. A warm solve's frozen answer stays, said: from a passivated state, that is where its
  // transient stays)
  const attempt = (V, c, o) => {
    const r = attemptCold(V, c, o);
    if (!r.ok || !frozenReactions(model, r.state)) return r;
    let again;
    try { again = { ...coldStart(model, V, { planes: true }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) }; } catch (error) { if (error.name !== 'StartError') throw error; return r; }
    const r2 = runNewton(model, again, c, o, { probeIslands });
    return r2.ok && !frozenReactions(model, r2.state) ? { ...r2, diagnostics: { ...r2.diagnostics, balancedPlanes: true } } : r;
  };
  const attemptCold = (V, c, o) => {
    let start;
    try {
      start = cold(V);
    } catch (error) {
      if (error.name !== 'StartError') throw error;
      return { ok: false, fault: error.fault, reason: `the cold start: ${error.message}`, diagnostics: {} };
    }
    // (mixed first where a stretch's holds span three decades or more, the span past which the staged start
    // below is named: there the plain start, tier 1's levels mixing the holds' concentrations geometrically,
    // stalls before the mixed one converges, a junction's trace or a salt bridge's frit, a third of the way
    // into a cell. Stalled, the plain start follows, and every retry after it, the mixed one's run kept for
    // its own turn below)
    let mixedRun = null;
    const mix = () => {
      if (mixedRun) return mixedRun;
      let again, r2;
      try { again = { ...coldStart(model, V, { mixed: true }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) }; } catch (error) { if (error.name !== 'StartError') throw error; }
      if (again) {
        r2 = runNewton(model, again, c, o, { probeIslands });
        if (r2.ok) r2 = { ...r2, diagnostics: { ...r2.diagnostics, mixedStart: true } };
      }
      return (mixedRun = { r2 });
    };
    if (start.mixable?.some((m) => m.decades >= MIXED_FIRST)) {
      const { r2 } = mix();
      if (r2?.ok) return r2;
    }
    let r = runNewton(model, start, c, o, { probeIslands });
    // (a floating terminal started where the start's chain or a sealed inventory puts it, start.js
    // floatingVoltages: where Newton fails from there, once more from the held terminal's voltage, the
    // plainer start. The floating start converges more often and in fewer iterations, but a few stall from it
    // a few RT from their steady V and converge from the held terminal's. Behind a resistance, the start from
    // its open circuit, retried from its source's voltage)
    if (!r.ok && start.floated) {
      let plain;
      try { plain = { ...coldStart(model, V, { floating: false }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) }; } catch (error) { if (error.name !== 'StartError') throw error; }
      const r2 = plain && runNewton(model, plain, c, o, { probeIslands });
      if (r2?.ok) return { ...r2, diagnostics: { ...r2.diagnostics, floatingStart: false } };
    }
    if (!r.ok) {
      const voltages = matchingVoltages(model, start, V);
      if (voltages) {
        try {
          const retry = runNewton(model, cold(V, voltages), c, o, { probeIslands });
          if (retry.ok) return retry;
        } catch (error) { if (error.name !== 'StartError') throw error; }
      }
    }
    // (a stall from levels the start set at a reaction's zero affinity: a network driven away from
    // equilibrium sits far from there, e^12 per step in the Brusselator. Where the definition seeds them
    // (c0), once more from the seeds; else name them)
    if (!r.ok && start.seedable?.length && !r.diagnostics?.identities) {
      let again;
      try { again = { ...coldStart(model, V, { reactionSeeds: true }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) }; } catch (error) { if (error.name !== 'StartError') throw error; }
      if (again) {
        const r2 = runNewton(model, again, c, o, { probeIslands });
        if (r2.ok) return { ...r2, diagnostics: { ...r2.diagnostics, reactionSeeds: true } };
      }
    }
    // (a compartment nothing placed but an ion that crosses to it, a galvanic cell's far side: once more from where that ion puts it,
    // start.js 3a′, where that is another start)
    if (!r.ok && !r.diagnostics?.identities) {
      let again;
      try { again = { ...coldStart(model, V, { across: true }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) }; } catch (error) { if (error.name !== 'StartError') throw error; }
      if (again?.u.some((v, q) => v !== start.u[q])) {
        const r2 = runNewton(model, again, c, o, { probeIslands });
        if (r2.ok) return { ...r2, diagnostics: { ...r2.diagnostics, acrossStart: true } };
      }
    }
    // (a face whose plane starts with a charge far off its layer's, e^{4ψ} of a Fe(CN)₆⁴⁻ in 0.1 M KCl: once more with each plane balanced, start.js balancePlanes)
    if (!r.ok && !r.diagnostics?.identities) {
      let again;
      try { again = { ...coldStart(model, V, { planes: true }), ...(state && { targets: state.targets, time: state.time, recipe: state.recipe }) }; } catch (error) { if (error.name !== 'StartError') throw error; }
      if (again?.u.some((v, q) => v !== start.u[q])) {
        const r2 = runNewton(model, again, c, o, { probeIslands });
        if (r2.ok) return { ...r2, diagnostics: { ...r2.diagnostics, balancedPlanes: true } };
      }
    }
    // (a stall from levels spread linearly between two holds: a junction's trace, its concentration mixed
    // geometrically between its baths', far under the steady state's beside its own bath (a CaCl₂ + MgCl₂ |
    // LiCl junction's 1 nM Li⁺, start.js tier 2c). Once more from those stretches' concentrations mixed
    // linearly between their holds; stalled again, name them and the staged start)
    if (!r.ok && start.mixable?.length && !r.diagnostics?.identities) {
      const { r2 } = mix();
      if (r2?.ok) return r2;
      const wide = start.mixable.filter((m) => m.decades >= MIXED_FIRST).sort((a, b) => b.decades - a.decades);
      if (wide.length) {
        const names = wide.map((m) => `'${model.spec.species[m.species].name}' (${m.decades.toFixed(1)} decades)`).join(', ');
        return { ...r, fault: { ...r.fault, wide: wide.map((x) => x.species), decades: wide[0].decades }, reason: `${r.reason}. ${names} span${wide.length > 1 ? '' : 's'} that much between the holds that feed ${wide.length > 1 ? 'them' : 'it'}, and the cold start failed from levels spread linearly between the holds and again from concentrations mixed linearly, Henderson's profile (${r2 ? r2.reason : 'no such start'}). Stage it: solve the device with the small concentration raised (its bath's trace two or three decades up), then edit that device back toward this one's baths a few decades at a time, each solve from the last state carried over (staged.edit(patch) → next; next.solve({ from: next.carry(last.state) }))` };
      }
    }
    // (a stall from charged levels the start set at a reaction's zero affinity, at a φ̂ tier 2 chose without
    // them: start.js 3a. Once more with φ̂ by the bulk's neutrality where they sit; where that converges and
    // an identity refuses, once more from the voltages Newton found at the terminals whose V is an unknown,
    // so the levels the start chains from an electrode start from its V: an electrode at I = 0 started at the
    // other's V, 1.39 RT from where its fast couple puts it, with a slow couple under every row's floor
    // keeping the inventory chained from there, is refused by slowGroups, rightly. After an identity's
    // refusal too: what a retry returns passed every check)
    if (!r.ok && start.recharged) {
      const again = neutralStart(model, V, c, o, state, probeIslands);
      if (again?.ok) return again;
    }
    // (the species named with c0 are those the reactionSeeds retry would start at a c0 given, start.js tier
    // 3: a neutral species whose law reads its own level alone, with none given. The others, a charged
    // species (one with a c0 too), a metal's e⁻, are named without it: no c0 moves their start, and "give it
    // c0" would be no advice)
    if (!r.ok && (start.guessed?.length || start.unseedable?.length) && !r.diagnostics?.identities) {
      const list = (is) => is.map((i) => `'${speciesLabel(model.spec, i)}'`).join(', '), them = (is) => (is.length > 1 ? 'them' : 'it');
      const said = [];
      if (start.guessed?.length) said.push(`The cold start put ${list(start.guessed)} at a reaction's zero affinity with the held levels (no c0 for ${them(start.guessed)}), which a network driven away from equilibrium can be far from: give ${them(start.guessed)} c0, a guess at the steady state, which the cold start then takes`);
      const fixed = start.unseedable ?? [];
      if (fixed.length) {
        const z = (i) => model.spec.species[i]?.z ?? 0, charged = fixed.filter(z), others = fixed.filter((i) => !z(i));
        const electrons = charged.some((i) => model.spec.species[i]?.name === 'e-');
        const why = [charged.length && `a charged species' level there follows its reactions and the bulk's neutrality${electrons ? ", and a metal's e⁻ its metal's" : ''}`, others.length && `${list(others)} ${others.length > 1 ? 'have laws that read' : 'has a law that reads'} the other species' levels too`].filter(Boolean).join('; ');
        said.push(`The cold start ${said.length ? 'also ' : ''}put ${list(fixed)} at a reaction's zero affinity with the held levels, which can be far from the steady state, and a c0 doesn't move that start (${why})${r.reason.includes(FROM_ELSEWHERE) ? '' : `. ${FROM_ELSEWHERE}`}`);
      }
      return { ...r, ...(start.guessed?.length && { fault: { ...r.fault, guessed: [...start.guessed] } }), reason: `${r.reason}. ${said.join('. ')}` };
    }
    return r;
  };
  let result = attempt(Vhat, controls, options);
  if (result.ok || options.still) return result;
  if (warm) result = { ...result, reason: `from the state: ${warm.reason}; cold: ${result.reason}` };
  // a ramp from equilibrium: every voltage at the first's (a held current at zero), then toward
  // the controls
  // (in volts and A/m², as the controls are given)
  const kinds = model.drive().terminalKinds, v0 = kinds.findIndex((k) => k !== 'I');
  const value = Array.from(Vhat.subarray(0, kinds.length), (v, k) => v * (kinds[k] === 'I' ? FARADAY : model.VT));
  // (and, where that start fails, from the definition's own drive, no terminal holding a current: equal
  // voltages are no rest for an electrode driven far from its couple's equilibrium, and there the start is
  // the target's hard problem again. bistable's mercury, peroxodisulfate reduced 2.2 V from its couple's E°,
  // refuses every start held cold at −0.3 V and below, and from equal voltages (the product's level corrected
  // by −3.5e5 RT from the flat cold guess, no damping finding descent), where at the definition's 0 V the
  // cold start converges and the ramp from there reaches −0.3 to −1.2 V, as a continuation from the last
  // solved voltages does)
  const own = kinds.includes('I') ? null : Array.from(model.driveSample({}).subarray(0, kinds.length), (v) => v * model.VT);
  const level = value.map((v, k) => (kinds[k] === 'I' ? 0 : value[v0]));
  const starts = [level, ...(own && !own.every((v, k) => v === level[k]) ? [own] : [])].filter((s) => !value.every((v, k) => v === s[k]));
  if (!starts.length) return result;
  let eq = starts[0];
  const at = (f) => {
    const c = { V: {}, ...(controls.light && { light: controls.light }) };
    model.terminals.forEach((t, k) => { const x = eq[k] + f * (value[k] - eq[k]); if (kinds[k] === 'I') (c.I ??= {})[t.name] = x; else c.V[t.name] = x; });
    return c;
  };
  let first, base;
  const refused = [];
  for (const s of starts) {
    eq = s;
    first = at(0);
    base = attempt(vhat(model, first), first, options);
    if (base.ok) break;
    refused.push(`${s === level ? 'from equilibrium' : `from the definition's own drive (${model.terminals.map((t, k) => `${t.name} at ${s[k]} V`).join(', ')})`}: ${base.reason}`);
  }
  if (!base.ok) return { ...result, reason: `${result.reason}; and ${refused.join('; and ')}` };
  const rest = base.state;
  let f = 0, step = 0.125, steps = 0, retryAt = 0, firstRefusal;
  // (a ramp in a held current: each accepted point's fraction and the terminal's voltage, for the
  // hint below when it stalls)
  const ramped = kinds.findIndex((k, j) => k === 'I' && value[j] !== eq[j]), trail = [];
  const track = (fr, st) => { if (ramped >= 0) { const sl = model.layout.terminalSlot[ramped]; trail.push([fr, (st.u[sl] + st.uLo[sl]) * model.VT]); } };
  track(0, base.state);
  // Each step's Newton starts from the line through the last two accepted points (a secant predictor), and
  // where that fails, from the last point. From the last point alone, a contact's held levels jump by the
  // step while the interior's don't, and Newton's first correction of an exponential residual is e^Δ − 1, not
  // Δ: on an HBT's cold solve the minority holes are corrected by −92 RT where they move by +2.4, maxStep
  // damps the step, the corrections grow tenfold an iteration, and the ramp halves to a crawl. A step whose
  // runs ran a species toward zero concentration (diagnostics.runaway, at the iteration cap or an overflow:
  // RUNAWAY_FALL above) sets a ceiling: no later step targets it or past it, each going half the way there at
  // most. Where that half is under the bisection's floor, the ceiling's own target is tried once more, from
  // there (within 2·RAMP_FLOOR of it): reached, the ceiling is lifted and the step grows again from that one;
  // refused, the ramp stalls. Without the ceiling a success would double the step back onto the target that
  // had run away, at up to the iteration cap a try; without the retry, a target reachable only from nearer
  // than a halving's reach would never be reached (a Stefan cell just past its limit). What bounds it: a
  // failed retry ends the ramp (the halved step after it is under the floor), so each ceiling is retried once
  // and costs one more trial (its secant and last-point runs, up to the iteration cap each); every ceiling is
  // set by a failed trial, and the ramp's budget (a failure past 200 trials stalls it) bounds those, so lifts
  // are finite. The bisection itself is kept: its stall is advance.runaway's limiting current.
  // (a ramp passes through states the layers' own forms don't reach, which only a returned state is held to. The first
  // of them is what stopped it, if it stalls: no current past it is one to hold, whatever runs out further on)
  const leftAt = (st) => (model.layers?.length ? outside(model, st.u, st.uLo, st.driveSample) : null);
  let past = null;
  let previous = null, ceiling = Infinity, named = null, firstNamed = null, retry = null;
  // (on the island rows' pass, a second look after a refusal, a trial gets ISLAND_TRIAL iterations (the cold starts before it
  // theirs in full: a film's takes 167); one that ran a species away isn't made again from the last point, and the bracket closes to ISLAND_FLOOR
  // of where it is: enough to name a limit)
  const trial = probeIslands ? { ...options, maxIterations: Math.min(ISLAND_TRIAL, options.maxIterations ?? Infinity) } : options;
  const floorAt = () => (probeIslands ? Math.max(RAMP_FLOOR, ISLAND_FLOOR * f) : RAMP_FLOOR);
  while (f < 1) {
    let next = Math.min(1, f + step), r;
    if (next >= ceiling) {
      next = f + (ceiling - f) / 2;
      // (the bracket below it as fine as the bisection goes: the ceiling's own target once more, from
      // its top, then the stall)
      if (next - f < floorAt()) { if (retry) r = named; else { retry = { from: f }; next = ceiling; } }
    }
    if (r) { /* no run */ } else if (previous) {
      const u = Float64Array.from(base.state.u), uLo = Float64Array.from(base.state.uLo), lean = new Float64Array(u.length);
      for (let k = 0; k < u.length; k++) lean[k] = (base.state.u[k] - previous.state.u[k]) + (base.state.uLo[k] - previous.state.uLo[k]);
      addToState(u, uLo, lean, (next - f) / (f - previous.f));
      r = runNewton(model, { ...base.state, u, uLo }, at(next), trial, { useIslands: !!firstRefusal, probeIslands });
      if (probeIslands && !r.ok && r.diagnostics.runaway && next < ceiling) { ceiling = next; named = r; firstNamed ??= { r, f, next }; }
    }
    if (!r?.ok && r !== named) {
      r = runNewton(model, base.state, at(next), trial, { useIslands: !!firstRefusal, probeIslands });
      if (!r.ok && r.diagnostics.runaway && next < ceiling) { ceiling = next; named = r; firstNamed ??= { r, f, next }; }
    }
    if (r !== named || next < ceiling) steps++;
    // (a target reached lifts its ceiling: the runaway there was the step's, not the target's. The step
    // grows again from the retry's, doubling: past a target a step ran away from, a long one runs away
    // again, at up to 400 iterations, where short ones converge in a few)
    if (r.ok && next >= ceiling) { ceiling = Infinity; named = firstNamed = retry = null; step = Math.max(next - f, RAMP_FLOOR); }
    if (r.ok) { previous = { f, state: base.state }; base = r; f = next; track(f, r.state); past ??= leftAt(r.state); step = Math.min(0.5, step * 2); continue; }
    if (retry && next >= ceiling) retry.r = r;
    const { far } = options;
    if (far && ramped >= 0 && !far.march && far.work() - (far.from ??= far.work()) > FAR_AFTER) {
      const m = marchFar(model, state, controls, { ...options, far: null, unsettled: undefined }, far), one = junctions(model) <= 2;
      if (m.ok && one) return m;
      if (m.seen && one && lightsOwn(model, m.seen)) return saturated(model, { ...r, diagnostics: { ...r.diagnostics, rampStalled: f } }, m.seen);
      if (m.ok || (m.seen && !m.seen.spent)) far.until = far.work() + FAR_SHARE;
    }
    // (half the step taken, not the step asked for: clipped at the controls, a halved step that still reaches
    // past them is the same trial again, the same start and target, failing the same way)
    step = (next - f) / 2;
    // A Newton stall on plain rows at a state with islands goes to island rows at once: halving the step
    // first only crawls (a floating base's cold solve would spend nearly all its factorizations on plain-row
    // ramp steps that island rows take in a few)
    const islandsHere = () => {
      const { u, uLo, driveSample } = base.state;
      const ws = evaluate(model, u, uLo, driveSample, workspace(model));
      const laws = lawsOf(model, model.drive(first), stateFacts(model.layout, model.facts, ws).amounts, ws.amount);
      return islandsOf(model.layout, ws, new Set(laws.map(law => law.row)), ISLAND_RATIO).length > 0;
    };
    const early = !firstRefusal && !r.diagnostics.identities && islandsHere();
    if (!early && step >= floorAt() && steps - retryAt <= 200) continue;
    // (what the ramp's last state shows, for a page: a species down to a thousandth of what it was at the ramp's start,
    // where it is least, and an electrode's reactant under a hundredth of its most. Named as what stopped the ramp
    // (limited) only where the ramp closed on the stall, its nearest failed target within a hundredth of the last
    // passed, and what went is what the electrode uses there or what carries the current there: a ramp that lost
    // Newton early can stop well short of the limit a trace's going suggests. slow: the ramp needed island rows, so parts
    // of the device trade only slowly, and a run in time can empty one of them under a current a steady state carries. over:
    // the share of the stall's current that is the grid's, for the limit a page is told)
    let fallen = null, electrode = null, limited = false, over = 0;
    if (ramped >= 0 && f > 0) {
      const ws = workspace(model), at0 = leastOfMost(model, evaluate(model, rest.u, rest.uLo, rest.driveSample, ws)), there = evaluate(model, base.state.u, base.state.uLo, base.state.driveSample, ws);
      fallen = emptied(model, at0, leastOfMost(model, there), there);
      electrode = usedUp(model, rest, base.state);
      over = gridPasses(model, base.state);
      limited = next - f <= 1e-2 * f && (!!electrode || !!fallen?.carries);
    }
    const fault = past ? { ...past.fault, passed: true, held: ramped >= 0 } : { kind: 'ramp', fraction: f, from: first, at: at(f), to: at(1), inner: r.fault, ranOut: fallen, electrode, limited, over, slow: !!firstRefusal, turning: !firstNamed && turnsBack(trail) !== null };
    if (firstRefusal) return { ...firstRefusal, fault };
    // (the first step that ran away, from where the species was still at a concentration, and the nearest)
    const pct = (x) => `${(100 * x).toFixed(2)}%`, one = firstNamed?.r.diagnostics.runaway;
    // (at the floor: the ceiling's target tried once more from the bracket's top, and failed, its reason r's)
    const floor = !!one && retry?.r === r;
    const toward = one ? `. On its step from ${pct(firstNamed.f)} to ${pct(firstNamed.next)} Newton ran eta@${one.box}:${one.species} toward zero concentration, from ${one.from.toExponential(2)} of its most in the device to ${one.to.toExponential(2)}${firstNamed.r === r ? '' : ` (${firstNamed.r.reason})`}; the nearest target where a step did the same was ${pct(ceiling)}, ` +
      (floor ? `tried once more from ${pct(f)}, the bisection's floor below it, and failed as above` : 'and the ramp tried nothing at or past it again') +
      // (not the fold hint: a level run toward zero is a limiting current's mark, a current with no other leg
      // to branch to, and the stall isn't where the states end: a Stefan cell can stall below currents it
      // converges at from elsewhere)
      `. The stall is where Newton's steps from the ramp's last state failed, not a bound on the steady states (there may be some past it, with that level nearer zero still); a level run toward zero under the drive is the mark of a limiting current, which the controls are likely at or past` : '';
    const sites = [...(one ? [one] : []), ...(fallen ? [{ ...fallen, species: fallen.species[0] }] : [])];
    const refusal = { ...r, fault, [rampDepletion]: past ? [] : sites, reason: `the drive ramp stalled at ${pct(f)} of the way to the controls: ${r.reason}${toward}${one ? limitingOnly(model, ramped, base.state) : foldHint(trail, model.terminals[ramped]?.name, ramped >= 0 ? model : null, base.state, fallen)}${past ? `. Before that the ramp had passed a state the solve wouldn't return: ${past.why}` : ''}`,
      diagnostics: { ...r.diagnostics, rampStalled: f, ...(one && { runaway: { species: model.spec.species[one.species].name, node: one.box, ratio: [one.from, one.to], step: [firstNamed.f, firstNamed.next], nearest: ceiling, retried: floor } }) } };
    // The global identities already give a diagnosis for this state. Retry
    // only a failure to converge the Newton iteration on the ramp.
    if (r.diagnostics.identities) return refusal;
    if (!early && !islandsHere()) return refusal;
    firstRefusal = refusal;
    ladders.rampIsland++;
    retryAt = steps;
    step = 0.125;
    ceiling = Infinity; named = firstNamed = retry = null; // (island rows may reach what plain rows ran away from)
  }
  return { ...base, diagnostics: { ...base.diagnostics, ramp: steps, ...(firstRefusal && { islandRetry: steps - retryAt }) } };
}
