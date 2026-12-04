// The four drivers against each other, on one device at one steady state. Each check compares two
// routes that share the assembler but not the solve that produced the number:
//
//   Y(0) vs fresh solves  impedance's DC admittance at `terminal` against a Richardson-extrapolated
//                         central difference of the terminal current over fresh steady solves at V ± h
//                         (Newton, warm from the state); no pencil, no border.
//   Y(0) vs branch        against branch()'s dI/dV at its first point (the tangent's own solve).
//   decay vs advance      stability's leading real mode λ against advance() carrying a kick of ±ε
//                         along the mode, the stored amounts projected on the mode's left vector: no
//                         pencil, shift or eigen-solve. Each step count's rate gives back the λ BDF2's
//                         recurrence on y' = λy would have produced on those steps (bdf2Lambda); the
//                         two counts' λ̂ must agree within their measured noise, and each must match λ
//                         within that noise or stability's bar. The check's `agreement` field:
//                         { pass, lambdas, difference, tol, sigma, runs, student, draws, kick }.
//   pole of Y             at held voltage a terminal-coupled mode is a pole of Y, a zero of Z(s): Re Z
//                         changes sign across λ(1 ± δ) on the real axis (δ the larger of 1e-4 and four
//                         of the mode's bars). A mode the terminal can't see (a symmetric one under an
//                         odd drive) has none: reported, not failed.
//   pole of Z             the modes swap roles: at a held current the mode is a pole of Z (Re Y changes
//                         sign across λ), and, given the voltage-held twin ({ twin: { model, state } },
//                         the device held at the voltage this state settles to),
//   zero of the voltage-held Y   a zero of the twin's Y(s) continued onto the real axis.
//   Z(0) vs fresh solves  at a held current, the DC impedance against dV/dI over fresh solves at I ± h.
//   amounts               every conserved amount (the state's targets) unchanged along advance's run
//                         and at branch's points.
//
// checkConsistency(model, state, { terminal = 'right', drivers, twin, plant, kicks }) → { ok, checks } (plant: a
// fraction the leading λ is moved by before the decay and pole checks read it, for a test that they see it;
// kicks: the decay check's ladder of kicks in place of KICKS, for a test that draws its rounding again). Each check is
// { name, value, reference, error, tol, pass, note }; pass is true, false, or null (skipped, with
// the note saying why). ok is false if any check failed; a skip never passes silently, it is listed.
// The tolerances are the routes' own: a difference quotient's Richardson spread, advance's measured
// noise and stability's bar, never a fixed number alone. For a Stage 2 feature: build its device, solve
// it, and call this; every driver must agree with every other before the feature is in.
import { solve, newton } from '../src2/steady.js';
import { compile } from '../src2/compile.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { advance } from '../src2/advance.js';
import { branch } from '../src2/branch.js';
import { driveFacts } from '../src2/facts.js';
import { solution } from '../src2/readout.js';
import { storagePlan } from '../src2/storage.js';
import { source as sourceLaw } from '../src2/constitutive.js';
import { FARADAY as FARADAY_ } from '../src2/constants.js';
import { key } from '../src2/features.js';

const current = (model, state, terminal) => solution(model, state).terminals[terminal].current;
const voltage = (model, state, terminal) => solution(model, state).terminals[terminal].V;
const controlsWith = (state, terminal, V) => ({ ...state.controls, V: { ...state.controls.V, [terminal]: V } });
const controlsWithI = (state, terminal, I) => ({ ...state.controls, I: { ...state.controls.I, [terminal]: I } });
const kindOf = (model, terminal) => model.drive().terminalKinds[model.terminals.findIndex((t) => t.name === terminal)];

// at a held current: Z(0) against dV/dI over fresh solves at I ± h (Richardson), the voltage the
// terminal settles to read from each
function zZeroChecks(model, state, terminal, checks, drivers) {
  const Zp = impedance(model, state, { terminals: [terminal], omegas: [0] });
  if (!Zp.ok) { checks.push({ name: 'Z(0)', pass: null, note: `impedance refused: ${Zp.reason ?? Zp.points?.[0]?.reason}` }); return; }
  const z0 = Zp.Z.re[0], I0 = state.controls.I[terminal];
  const slope = (h) => {
    const up = solve(model, state, controlsWithI(state, terminal, I0 + h)), dn = solve(model, state, controlsWithI(state, terminal, I0 - h));
    if (!up.ok || !dn.ok) return { reason: (up.ok ? dn : up).reason };
    return { value: (voltage(model, up.state, terminal) - voltage(model, dn.state, terminal)) / (2 * h) };
  };
  const h = (1e-3 * model.VT) / Math.max(Math.abs(z0), 1e-300), a = slope(h), b = slope(h / 2), c = slope(h / 4);
  if (a.reason || b.reason || c.reason) {
    checks.push({ name: 'Z(0) vs fresh solves', value: z0, pass: null, note: `a steady solve refused: ${(a.reason ?? b.reason ?? c.reason).slice(0, 160)}` });
    return;
  }
  const r1 = (4 * b.value - a.value) / 3, r2 = (4 * c.value - b.value) / 3, spread = Math.abs(r2 - r1), scale = Math.max(Math.abs(z0), Math.abs(r2));
  const tol = Math.max(10 * spread, 1e-7 * scale, 1e-300);
  checks.push({ name: 'Z(0) vs fresh solves', value: z0, reference: r2, error: Math.abs(z0 - r2), tol, pass: Math.abs(z0 - r2) <= tol, note: `Richardson spread ${spread.toExponential(2)}` });
  // and against branch in the current: dV/dI at its first point (the tangent's own solve)
  if (drivers.branch === false) return;
  const r = branch(model, state, { terminal, to: I0 + 50 * h, stability: false });
  if (!r.ok || !r.points.length) { checks.push({ name: 'Z(0) vs branch', value: z0, pass: null, note: `branch refused: ${r.reason}` }); return; }
  const g = 1 / r.points[0].dIdV[terminal], tolB = Math.max(1e-7 * Math.max(Math.abs(z0), Math.abs(g)), 1e-300);
  checks.push({ name: 'Z(0) vs branch', value: z0, reference: g, error: Math.abs(z0 - g), tol: tolB, pass: Math.abs(z0 - g) <= tolB });
}

function yZeroChecks(model, state, terminal, checks, drivers) {
  if (kindOf(model, terminal) === 'I') { zZeroChecks(model, state, terminal, checks, drivers); return; }
  const Y = impedance(model, state, { terminals: [terminal], omegas: [0] });
  if (!Y.ok) { checks.push({ name: 'Y(0)', pass: null, note: `impedance refused: ${Y.reason}` }); return; }
  const y0 = Y.Y.re[0], V0 = state.controls.V[terminal], VT = model.VT;
  // central differences at h and h/2, Richardson; the spread of the two is the route's own error
  const slope = (h) => {
    const up = solve(model, state, controlsWith(state, terminal, V0 + h)), dn = solve(model, state, controlsWith(state, terminal, V0 - h));
    if (!up.ok || !dn.ok) return { reason: (up.ok ? dn : up).reason };
    return { value: (current(model, up.state, terminal) - current(model, dn.state, terminal)) / (2 * h) };
  };
  const h = 1e-3 * VT, a = slope(h), b = slope(h / 2), c = slope(h / 4);
  if (a.reason || b.reason || c.reason) {
    checks.push({ name: 'Y(0) vs fresh solves', value: y0, pass: null, note: `a steady solve refused: ${(a.reason ?? b.reason ?? c.reason).slice(0, 160)}` });
  } else {
    const r1 = (4 * b.value - a.value) / 3, r2 = (4 * c.value - b.value) / 3;
    const spread = Math.abs(r2 - r1), scale = Math.max(Math.abs(y0), Math.abs(r2));
    const tol = Math.max(10 * spread, 1e-7 * scale, 1e-300);
    checks.push({ name: 'Y(0) vs fresh solves', value: y0, reference: r2, error: Math.abs(y0 - r2), tol, pass: Math.abs(y0 - r2) <= tol,
      note: `Richardson spread ${spread.toExponential(2)}` });
  }
  if (drivers.branch === false) return;
  const r = branch(model, state, { terminal, to: V0 + 0.05 * VT, stability: false });
  if (!r.ok || !r.points.length) { checks.push({ name: 'Y(0) vs branch', value: y0, pass: null, note: `branch refused: ${r.reason}` }); return; }
  const g = r.points[0].dIdV[terminal];
  let error = Math.abs(y0 - g), tol = Math.max(1e-7 * Math.max(Math.abs(y0), Math.abs(g)), 1e-300), note;
  if (error > tol && Number.isFinite(error)) {
    // If prescribing this terminal's current changes a conserved inventory, its
    // DC current cannot vary at fixed currents elsewhere. Both slopes must be
    // zero to rounding at the held-box current readback's conductance scale.
    const t = model.terminals.findIndex((term) => term.name === terminal);
    const kind = Object.fromEntries(model.terminals.map((term, j) => [term.name, j === t || term.drive === 'I' ? 'I' : 'V']));
    const facts = driveFacts(model.layout, model.facts, { kind });
    if (facts.prescribed.some((pairs) => pairs.some(([j]) => j === t))) {
      const ws = solution(model, state).workspace;
      const sensitivity = model.layout.readbacks.reduce((sum, rb, h) => sum +
        (rb.terminal === t && rb.kind === 'supply' ? Math.abs(rb.gauge) * ws.rowJr[h] : 0), 0);
      tol = 16 * Number.EPSILON * FARADAY_ / VT * sensitivity;
      note = 'conservation fixes the DC slope to zero; both routes checked against readback round-off';
      error = Math.max(Math.abs(g), Math.abs(y0));
    }
  }
  checks.push({ name: 'Y(0) vs branch', value: y0, reference: g, error, tol, pass: error <= tol, ...(note && { note }) });
  const drift = targetDrift(state, r.points.map((p) => p.state).filter(Boolean));
  if (drift) checks.push({ name: 'amounts along branch', ...drift });
}

function targetDrift(state, states) {
  if (!state.targets?.length || !states.length) return null;
  let worst = 0, scale = 0;
  for (const s of states) for (let i = 0; i < state.targets.length; i++) {
    worst = Math.max(worst, Math.abs(s.targets[i] - state.targets[i]));
    scale = Math.max(scale, Math.abs(state.targets[i]));
  }
  const tol = Math.max(1e-12 * scale, 1e-300);
  return { value: worst, reference: 0, error: worst, tol, pass: worst <= tol };
}

// The kick and its window: the largest kick of 1e-5, 1e-6, 1e-7 that advance runs (the note says
// which). Advance's own trajectory rounds at a fixed floor (its rows' rounding, which Newton reaches
// whatever its stepTol or row tolerances), 1/ε of the kick, and a Richardson spread (this check's bar
// before the recurrence's) samples that floor at random rather than bounding it: semi 12 read 1.3e-5 off its λ at 1e-7 (its rates no
// longer converging past 96 steps) and 2.6e-6 at 1e-6, on one platform within 3× the spread and not
// on the other; at 1e-5 it reads 0.6–3.5e-7 off on both, under the spread's deterministic part (BDF2's
// h³, 1.2e-6). The kick's odd part cancels the even orders; its third is ε²|x|², 1e-10 at 1e-5.
// Past ~1e-5 advance rightly refuses the kicked state as algebraically inconsistent (semi 17 at 1e-5
// does), and a smaller kick is tried. (Later windows were tried too, and were no sharper.)
const T1 = 0.5, T2 = 1.5, KICKS = [1e-5, 1e-6, 1e-7];
// Newton inside each step to 1e-13 RT, not advance's default 1e-9: the kick is 1e-7 to 1e-5 and decays, so
// at the default each step's stopping point is a percent of the signal (the open base read 0.6%
// off its λ, and its rates wandered with the step size instead of converging as h²).
// rtol and atol only to keep Newton's floor under stepTol: under fixed steps they set nothing else
// that moves the solution, but a step Newton would end at its iteration cap is accepted at its floor,
// where its correction stalls within min(1e-6, 1e-2·κ(atol + rtol)) RT (step-newton.js), 3.2e-7 at the
// defaults: on mos 38 and 33 and semi 2 (stress2) a few such steps left one step size's rate 1e-4 to
// 1e-2 off the BDF2 recurrence's (the differences' ratio, BDF2's 4.06, read −1.14, 1.42, −35.5), the others to 1e-11.
// At 1e-12 the floor is 2e-14 at any κ, and those steps converge on an island retry or are refused.
// Where that strict run is refused at every kick (semi 18 and the lit silicon of advance-kicks.test.js
// run out of iterations at 1e-13 RT), the kicks are tried again at advance's own floor (LOOSE); where a
// step was accepted there, the step counts' disagreement stands in for the noise (judgeDecay).
const STEP = { method: 'bdf2', stepTol: 1e-13, rtol: 1e-12, atol: 1e-12 }, LOOSE = { method: 'bdf2', stepTol: 1e-13 };
// Where the ordinary Gauss rows can't be held to stepTol, Newton stalls at their rounding and advance
// retries the step with them read as their change over the step, the step's starting residual carried
// from then on (advance.js solveStep, step-equation.js's head): a fixed charge of about one rounding,
// which moves where that run comes to rest. Each run enters the form at its own step with its own
// residual, so the ± runs rest at different points, and the difference reads as a slow odd part of the
// kick: on stress2's semi 17 (λ −1.22e8 s⁻¹, kick 1e-6), every run entered it, at step 1 to 63 of 200, and
// came to rest ±(0–7)e-13 off along the mode (the unkicked one too: −4.0e-13 on Node 22, +3.3e-13 on
// Node 24), the ± pair's odd part 2e-8 to 2e-6 of the kick at kicks 1e-8 to 7e-6, erratic in sign and
// node; that offset is the step counts' whole disagreement there, 1.25e-6 of λ, 3e-7 on earlier trees, and
// the twin at a tenth of the kick the check then had, one draw of it, under-read it (2.0/semi17). So where a run
// enters the form mid-run, the kicks are run again from the solve's state warmed into it (warmStart,
// below): each run then carries from its first step its own start's residual, the warmed state's plus
// the kick's (zero to first order: on Gauss's rows Jx = −λMx = 0), the same for ±ε; semi 17's
// counts then agree to 4.7e-11 of λ and read it to 1e-10. Where a run still enters it mid-run (a redraw,
// or a fallback from the form), the step counts' disagreement stands in for the noise, unjudged, as at
// Newton's floor. The ladder from the solve's own state is judged as well, as it was before the warming
// (its redraws for the noise, their entries not excusing it), and the check fails where either fails:
// from the warmed state every step is in the form, so a defect on the ordinary rows' steps alone is
// never run there (review-dec3c F3, on its tree and the one twin's σ: BDF2's b off by 1e-3 on those steps
// alone read semi 17's counts 1.10e-5 of λ apart from the solve's state, allowed 5.3e-6, and 8.6e-11
// warmed); b off by 1e-5 on every step, 3.5e-7 warmed against 1e-7, passed from the solve's (2.0e-6
// against 3.8e-6).
// (Since 2.0/rest-start a run from a state no step produced, the solve's kicked, takes the form from its first
// step, as from the warmed state, so semi 17's own ladder reads 4.7e-11 of λ and nothing is warmed: the warming
// runs only where a run falls back from the form, or its device has no ordinary Gauss rows to read so. A
// plant on the ordinary rows' steps alone is then on steps no run from a solve's state takes where the
// form can be had: on 256b792, b off by 1e-3 there passes 76 of stress2's 219 decay checks, 38 of its 39
// semis among them (semi 17 too), and fails the other 143, the same under the one twin as under the redraws.)

// The rates against the recurrence they come from. On a linear mode, the left vector y turns
// advance's step equation into a scalar one: yᵀ applied to a·ΔS − b·ΔS_prev = h·F(u), with
// yᵀ∂F/∂u = λ·yᵀM, gives the amplitude a = yᵀ(S − S₀) BDF2's own recurrence on y' = λy, step by step,
// whatever else the kick excites (yᵀ annihilates every other mode's Mx). So a rate isn't an
// approximation of λ to be extrapolated: it's a known function of λ and the steps taken, and the λ
// that function gives back (bdf2Lambda, a 1D root of a monotone function) is advance's reading of λ to
// its rounding. Measured on every clean case in test2 and stress2, at 48 to 192 equal steps: the rates
// matched the recurrence at stability's λ to 1e-10 to 1e-15 of λ (2.0 decay-recurrence report). Each run
// takes n steps to t1 and n more to t2, twice as long (q = 2 at t1: the variable-step formula's
// coefficients in play, which equal steps leave at q = 1 either way), at n = 8 and 16. Two judgements:
//   agreement  the two step counts' λ̂ agree within their measured noise alone. A scheme that isn't
//              BDF2 on these steps reads a λ̂ that moves with h: every step BE 3% of λ, BDF2's
//              coefficients moved off second order by δ = 1e-4 (b(1 + δ), a = 1 + b/q: consistent,
//              first order) 3.5e-6, the step ratio taken from the wrong step (q = last/dt) 2.5e-2.
//   λ          each λ̂ against stability's λ, within its noise or three of stability's bar.
// The noise is measured by drawing it again: each step count is run again at kicks 1/64, 2/64, … smaller
// (redraw: the same start, the same size of kick). A kick moved by a part in 64 moves every unknown the
// mode reaches by 1e-7 of the mode there, far past its last bits, so every rounding along the run is
// drawn afresh; nothing else moves (the rounding goes as 1/ε, a part in 64 apart; the kick's third order,
// 1e-10, by twice that). Each count's λ̂ is the mean of its runs and its noise their standard error, s/√M,
// taken at Student's t for a false alarm in 1e4 (STUDENT: with two runs 6366 standard errors, with four
// 28, with eight 7.9; the spread of a few draws is itself a draw, and 3 of it isn't three sigma). Two runs
// to begin with, as one twin cost; where t standard errors of either count is more than the floor λ̂ is
// judged at (three of stability's bar, or LAMBDA_FLOOR), or t of the two together more than the agreement's
// floor, four, and then eight (RUNS): of stress2's 219 decay checks 110 take two, 89 four and 19 eight
// (Node 22). A redraw advance refuses, or one off the
// recurrence's steps, is passed over for the next smaller kick; where a round can't be filled, the runs
// of the round before it are judged, at their own t.
// What that replaced (2.0/decay-twins): one twin at a tenth of the kick, the two rates' difference over
// ten as σ_n (rounding at 1/ε, so ten times the run's), and three of it. One difference is under a third
// of its draws' scatter one time in four, so where a device sits at its rounding the bar was a lottery:
// stress2's semi 38 (a 52 fs mode, 590 unknowns; over 200 redraws its λ̂ scatters 1.2e-7 of λ at n = 8 and
// 6.3e-8 at 16, their means within 8e-9 of λ, the same before 2.0/rest-start as after) failed 6 of 41
// redraws on Node 22 and 4 of 41 on Node 24 (7 of 41 before rest-start), and its own draw failed on Node
// 24: 1.27e-7 off, σ₈ read 4.6e-9. semi 13's n = 8 count sat 1.57e-7 off against a σ of 2.3e-8 on both
// (its scatter 5.7e-8: a 2.7σ draw). A twin of the start instead (its low words moved 1e-16 RT, as the
// promise fuzzer twins) doesn't draw the rounding again: on Node 24, 24 of them sat −9.6e-8 ± 5.0e-8 and
// −1.04e-7 ± 2.9e-8 of λ off, sharing the offset a tolerance must see; moved 1e-14 they add a scatter of
// their own (3e-7 at n = 8, tails to 1.4e-6), and at 1e-13 advance refuses them.
// Beside the noise, the agreement has a floor, AGREE_FLOOR of λ, for rounding the redraws don't draw: the projection
// reads the kick to 1e-10 of itself at any ε (consistency.test.js), and a rate is the log of two
// readings. (Its history, each σ there one twin's at a tenth of the kick, so a low draw as likely as a
// floor's worth of anything: the diode behind 1 nΩ (consistency.test.js) read its counts' λ̂ 2.6e-12,
// 1.1e-10, 1.2e-10, 3.3e-10 apart at kicks of 2e-5, 1e-5, 5e-6, 2.5e-6, erratic in sign, where the twins'
// σ said 1e-11; the slow GaAs (advance-kicks.test.js, its steps on island retries) 8.9e-9 against σ
// 1.5e-9; on node 24 semi 26, a 30 fs mode whose own stability bar is 1e-5 of λ, 4.2e-8 against σ 4e-9.)
// The floor is 1e-7, still 3.5× under what δ = 1e-5 moves (3.5e-7; that plant fails 14 of 16
// consistency.test.js tests at 1e-7).
// What the scalar recurrence rests on, and what guards it: the mode linear over the run (the ± kicks
// cancel the even orders; the third is ε²|x|², 1e-10 at 1e-5: an error every redraw shares, which their
// scatter doesn't excuse), each step solved to its rounding (stepTol 1e-13 RT, Newton's floor under it:
// STEP), y a left eigenvector (stability's left residual; without one the δn projection lets neighbours
// in, and the recurrence isn't exact: judged loosely, below), and the steps the ones modelled (advance's
// counts per leg: N/A otherwise). Where the noise can't be drawn so (the first redraw refused, steps
// accepted at Newton's floor, runs entering the Gauss retry's form mid-run), the step counts'
// disagreement stands in for it and agreement isn't asserted.
// What a redraw can't see is what its runs share: the start's own state, the mode's two vectors,
// stability's λ, the kick's nonlinearity. Those are the errors the check is for, or its floors'. One
// more is the instrument's: a reading that is off by the same amount at every kick near ε and by ten
// times that at a tenth of it (stress2's semi 1 and 3, whose left vector is 1e34 on unknowns the mode
// barely moves). 2.0/decay-recurrence settled semi 1 as the reading's own error by scanning the kick, and
// the one twin at a tenth of it was its measure, in one draw, under the name of noise. Now, where the
// redraws' judgement fails, the counts are run again at a tenth of the kick, and three tenths of how far
// each mean moved is allowed beside its noise, and said (judgeDecay, below).
// How the standard errors were checked: the same check on Node 22 and on Node 24 is a redraw the runs
// didn't make (V8's Math.exp differs in its last bit). Of stress2's 219, 65 differ at all between them;
// their means sit apart by at most 2.3 of their joint standard errors at four runs (36 counts, median
// 0.49) and 1.6 at eight (18 counts, median 0.46).
const NS = [8, 16], RUNS = [2, 4, 8], TRIES = 2, KICK_STEP = 1 / 64, TENTH = 0.1, AGREE_FLOOR = 1e-7;
// Student's t, two-sided, at a false alarm in 1e4: P(|T| > t) = 1e-4 at RUNS − 1 degrees of freedom
// (consistency.test.js integrates the density)
const STUDENT = { 1: 6366.198, 3: 28.0001, 7: 7.8846 };
export const DECAY = { runs: RUNS, student: STUDENT, alarm: 1e-4, kickStep: KICK_STEP };
// LAMBDA_FLOOR: each λ̂ against λ, at least this of |λ|. advance's reading has a floor that doesn't go as
// 1/ε, which a twin at a tenth of the kick missed: the Fe³⁺/Fe²⁺ cell near its fold (test2/electrode-draw.test.js) read λ
// 1.5e-9 of it low in both counts at the kick 1e-5, erratically across kicks (n = 16: −1.5e-9, −1.6e-9,
// −3.1e-9 at 1e-5, 3e-6, 1e-6), σ 1.6e-10; λ is the same to 16 digits at a state re-converged to
// stepTol 1e-13, and a third route, −wᵀδF/wᵀδS by central differences of the residual and storage
// along the mode, reads it within 2e-9 (the stability-bar helper's report). Seen once stability's bar
// came down to 5.6e-11 of λ there; a tenth of the 1e-7 a planted λ must be caught at.
const LAMBDA_FLOOR = 1e-8;
export function bdf2Rate(lam, t1, t2, n, legTwoBE = false) {
  // y' = λy over the decay check's two legs, n steps each, the first step BE (and leg two's where
  // advance's counts say it restarted), the rest variable-step BDF2 as step-equation.js forms it:
  // a·(y₊ − y) − b·(y − y₋) = hλ·y₊, q = h/h_last, a = 1 + q/(1 + q), b = q²/(1 + q) → log(y(t2)/y(t1))/(t2 − t1)
  const h1 = t1 / n, h2 = (t2 - t1) / n;
  let older = NaN, old = 1, atT1 = 1, last = 0;
  for (let k = 1; k <= 2 * n; k++) {
    const h = k <= n ? h1 : h2, z = lam * h;
    let next;
    if (k === 1 || (k === n + 1 && legTwoBE)) next = old / (1 - z);
    else {
      const q = h / last, a = 1 + q / (1 + q), b = q * (q / (1 + q));
      next = ((a + b) * old - b * older) / (a - z);
    }
    older = old; old = next; last = h;
    if (k === n) atT1 = old;
  }
  return Math.log(old / atT1) / (t2 - t1);
}
// The λ whose recurrence gives the rate: bisection within a factor 2 of the rate, where bdf2Rate rises
// with λ (its slope 1 to 1.1 at n ≥ 8; consistency.test.js checks it); NaN if no λ there gives it.
export function bdf2Lambda(rate, t1, t2, n, legTwoBE = false) {
  let lo = Math.min(2 * rate, rate / 2), hi = Math.max(2 * rate, rate / 2);
  const f = (l) => bdf2Rate(l, t1, t2, n, legTwoBE) - rate;
  if (!(f(lo) <= 0 && f(hi) >= 0)) return NaN;
  for (let i = 0; i < 200 && hi - lo > 2 * Number.EPSILON * Math.abs(hi); i++) {
    const m = 0.5 * (lo + hi);
    if (f(m) < 0) lo = m; else hi = m;
  }
  return 0.5 * (lo + hi);
}

// The judgement (bdf2Rate, above): rates at NS's step counts, each one's leg two restarted with BE
// (pattern: true/false, or why the steps aren't the recurrence's), λ and its bar (stability's), t1,
// t2, each count's run drawn again (redraw(n, j), j = 1, 2, …: the run at a kick j/64 smaller,
// { rate, be, retries } or { fail }; be its own leg-two pattern, the first run's if it gives none), and how
// the run was made ({ loose: δn projection, floored: steps accepted at Newton's floor, retried: runs that
// entered the Gauss retry's form mid-run, under STEP's head; a redraw's { retries } the same }) →
// { pass, reference, error, tol, agreement: { pass, lambdas, difference, tol, sigma, runs, student, draws }, note }:
// lambdas each count's mean over its runs, sigma their standard errors, student the t they are taken at.
export function judgeDecay(rates, pattern, lam, bar, t1, t2, redraw, { loose = false, floored = 0, retried = 0 } = {}) {
  const odd = pattern.find((p) => typeof p === 'string');
  if (odd) return { pass: null, note: `advance's steps aren't the recurrence's (${odd}): rates ${rates.map((r) => r.toPrecision(6)).join(', ')}` };
  const first = rates.map((r, i) => bdf2Lambda(r, t1, t2, NS[i], pattern[i]));
  const shown = (l) => l.map((x) => x.toPrecision(10)).join(', ');
  if (!first.every(Number.isFinite)) {
    return { pass: false, reference: first.at(-1), agreement: { pass: false, lambdas: first }, note: `no λ within a factor 2 of the rates ${shown(rates)} gives them under BDF2 on these steps` };
  }
  const scale = Math.abs(lam);
  let why = floored ? `${floored} steps accepted at Newton's floor, short of stepTol`
    : retried ? `${retried} runs entered the Gauss retry's form mid-run, each carrying the residual its own entry froze` : null;
  // the noise, drawn: each count's runs, their mean and its standard error, more runs while t of them could
  // matter beside the floor each λ̂ is judged at; a redraw that can't be used ends the drawing (why), and
  // the runs of the last whole round are judged
  const floor = loose ? Math.max(bar, 1e-7 * scale) : Math.max(3 * bar, LAMBDA_FLOOR * scale);
  const mean = (v) => v.reduce((x, y) => x + y, 0) / v.length;
  // one redraw's λ̂, or why it can't be used
  const drawn = (i, j, tenth) => {
    const r = redraw(NS[i], j, tenth), be = r.be ?? pattern[i], at = `the run at a kick ${j}/64 smaller${tenth ? ', a tenth of it,' : ''}`;
    if (r.fail) return { skip: true, why: `${at} was refused (${r.fail.slice(0, 100)})` };
    if (r.retries) return { why: `${at} entered the Gauss retry's form mid-run, carrying the residual its entry froze` };
    if (typeof be === 'string') return { skip: true, why: `${at} didn't take the recurrence's steps (${be})` };
    const l = bdf2Lambda(r.rate, t1, t2, NS[i], be);
    return Number.isFinite(l) ? { l } : { skip: true, why: `${at} gave a rate (${r.rate}) no λ within a factor 2 of it gives` };
  };
  // a count's runs filled to m: a redraw that can't be used (refused, off the recurrence's steps) is passed
  // over for the next smaller kick, TRIES of them a run at most (semi 2's kick of 1e-5 runs, and 63/64 of it
  // runs out of Newton's iterations); one that entered the form mid-run ends the drawing, as the one twin's did
  const fill = (into, i, m, tenth, next) => {
    let j = next[i], last = null;
    while (into[i].length < m && j < TRIES * m) {
      const d = drawn(i, j++, tenth);
      if (d.l !== undefined) into[i].push(d.l);
      else if (d.skip) last = d.why;
      else { next[i] = j; return d.why; }
    }
    next[i] = j;
    return into[i].length < m ? `${last}: of the ${TRIES * m - 1} kicks beside it too few ran for ${m} runs` : null;
  };
  const draws = first.map((l) => [l]), next = first.map(() => 1);
  let lams = first, sigma = null, student = null, runs = 1;
  for (const m of why ? [] : RUNS) {
    for (let i = 0; i < NS.length && !why; i++) why = fill(draws, i, m, false, next);
    if (why) break;
    runs = m; student = STUDENT[m - 1];
    lams = draws.map(mean);
    sigma = draws.map((v, i) => Math.max(Math.sqrt(v.reduce((x, y) => x + (y - lams[i]) * (y - lams[i]), 0) / (m - 1) / m), 64 * Number.EPSILON * scale));
    // (enough runs: t standard errors under each λ̂'s floor, and under the agreement's where it is judged)
    if (student * Math.max(...sigma) <= floor && (loose || student * Math.hypot(sigma[0], sigma[1]) <= AGREE_FLOOR * scale)) break;
  }
  const difference = Math.abs(lams[0] - lams[1]);
  // the noise: t standard errors where it was drawn; else the counts' disagreement stands in, and isn't judged
  const noise = sigma ? sigma.map((x) => student * x) : lams.map(() => 3 * difference);
  // (each λ̂ against λ: its own noise, or stability's bar; where the disagreement stands in for the noise,
  // three of it. Until 2.0/decay-twins the counts' disagreement was added to a measured noise too, as error a
  // count could carry beyond its own σ: semi 13's n = 8 count 1.5e-7 off with σ 2.4e-8, echem 13's 1.45e-9
  // with 3.7e-10. Those σ were one draw; on the means no stress2 check's counts sit beyond their joint
  // noise, and the term let BDF2's b off by 1e-5 pass semi 38, 19 standard errors off at n = 8.
  // moved: how far each count's reading moves with the kick, below; three of it beside the noise)
  const judged = (movedA, movedL) => {
    const tolA = sigma ? Math.max(student * Math.hypot(sigma[0], sigma[1]) + (movedA ? 3 * (movedA[0] + movedA[1]) : 0), AGREE_FLOOR * scale) : null;
    const tols = noise.map((x, i) => {
      const n = x + (movedL ? 3 * movedL[i] : 0);
      return loose ? Math.max(10 * n, 10 * difference, 10 * bar, 1e-6 * scale) : Math.max(n, 3 * bar, LAMBDA_FLOOR * scale);
    });
    const ratios = lams.map((l, i) => Math.abs(l - lam) / tols[i]), w = ratios[0] > ratios[1] ? 0 : 1;
    const agree = loose || !sigma ? null : difference <= tolA, close = ratios.every((r) => r <= 1);
    return { tolA, tol: tols[w], error: Math.abs(lams[w] - lam), agree, close, pass: close && agree !== false };
  };
  let j0 = judged(null, null), kick = null, kickNote = '';
  // A reading that moves with the kick. The redraws are all of one size of kick, and what they share they
  // can't show: an error of the reading that is the same at every kick near ε and goes as 1/ε across a
  // decade. stress2's semi 1 (824 unknowns, λ −5.6e9 s⁻¹; its left vector 1e34 on unknowns the mode moves
  // 1e-8 RT a unit kick, which the runs leave an ulp either way) reads λ 5.5e-4 of it low at the kick 1e-5 in
  // both counts and every redraw (standard errors 1.3e-5), 4.5e-3 high at 1e-6, 8e-2 high at 1e-7 (found
  // by 2.0/decay-recurrence's scan of the kick), the same before 2.0/rest-start, at any stepTol from 1e-11
  // to 1e-14; twins of the start share it at 1e-16 RT and lose it at 1e-14. (semi 3 the same, 3.6e-4 at
  // 1e-5.) So where the redraws' judgement fails,
  // each count is run again at a tenth of the kick (as many runs), and a tenth of how far its mean moved,
  // taken three times, is allowed beside the noise in the judgement that failed (λ's, the agreement's, or
  // both): the old twin's σ, on the means. An error of λ or of the scheme is the same at any kick, moves
  // nothing, and still fails; the tenth's own noise, ten times the kick's, adds about a standard error.
  if (!j0.pass && sigma) {
    const tenth = first.map(() => []), from = first.map(() => 0);
    let no = null;
    for (let i = 0; i < NS.length && !no; i++) no = fill(tenth, i, runs, true, from);
    if (no) kickNote = `; the reading at a tenth of the kick not had (${no})`;
    else {
      const at = tenth.map(mean), moved = at.map((l, i) => Math.abs(l - lams[i]) / 10);
      kick = { lambdas: at, moved };
      j0 = judged(j0.agree === false ? moved : null, j0.close ? null : moved);
      kickNote = `; the redraws' judgement failed, and at a tenth of the kick the counts read ${shown(at)}: a tenth of the move/|λ| ${moved.map((x) => (x / scale).toExponential(1)).join(', ')}, three of it allowed beside the noise`;
    }
  }
  const agreement = { pass: j0.agree, lambdas: lams, difference, tol: j0.tolA, sigma, runs, student, draws: draws.map((v) => v.slice(0, runs)), ...(kick && { kick }) };
  const noiseNote = sigma ? `standard errors/|λ| ${sigma.map((x) => (x / scale).toExponential(1)).join(', ')}, taken ${student.toPrecision(3)}-fold (Student's t at 1 in 1e4)${why ? `; no more runs: ${why}` : ''}`
    : `noise not measured: ${why}; the counts' disagreement stands in`;
  const agreeNote = agreement.pass === null ? `agreement not judged (${loose ? 'no left vector: the recurrence isn\'t exact' : 'no measured noise'})`
    : agreement.pass ? 'the step counts agree' : 'the step counts DISAGREE: not BDF2 on these steps';
  return {
    pass: j0.pass, reference: lams.at(-1), error: j0.error, tol: j0.tol, agreement,
    note: `λ from BDF2's recurrence at n = ${NS.join(', ')} steps a leg${sigma ? `, each the mean of ${runs} runs at kicks 1/64 apart` : ''}: ${shown(lams)} (|Δ|/|λ| ${(difference / scale).toExponential(1)}${j0.tolA === null ? '' : ` against ${(j0.tolA / scale).toExponential(1)}`}; ${noiseNote}${kickNote}); ${agreeNote}`,
  };
}

// A mode's amplitude in a state, for its decay under advance: { of(s), left } (null if the mode moves
// no stored amount). With the mode's left vector y (yᵀMx = 1, and y annihilates every other mode's Mx:
// stability.js's left), a = yᵀ(S − S₀); without one, the stored amounts projected on the mode's own
// δn, ⟨δn, a − a₀⟩/⟨δn, δn⟩ (left null). Each change of storage is storage.js's stable difference of
// its store's law (what advance's step equation books), not S − S₀ from the two absolute storages: a
// difference of absolutes rounds to ε of S, and the sum over y's rows reads that to ε·Σ|y||S|, which
// against a kick of 1e-7 was 6e-4 of the signal on echem 13 (a 1/ε floor that's the same at every
// step size, so Richardson's spread couldn't see it, and that moved with the last bit of V8's
// Math.exp: its verdict flipped between Node 22 and 24, as did semi 7, 14, 18 and 38's). The stable
// one reads the kick itself to 5e-12 at any ε.
export function modeAmplitude(model, state, mode) {
  const L = model.layout, changes = storagePlan(model);
  const sample = (s) => ({ u: s.u, uLo: s.uLo, V: s.driveSample ?? model.driveSample(s.controls ?? {}), ws: solution(model, s).workspace });
  const base = sample(state);
  const dA = new Float64Array(base.ws.amount.length), plates = new Float64Array(model.terminals.length), dS = new Float64Array(base.ws.Sall.length);
  const delta = (s) => changes(base, sample(s), dA, plates);
  const y = mode.left && !mode.left.constrained ? mode.left : null;
  if (y) {
    // the storage change by row, as assemble.js sums S: each store on its row, and a terminal's row
    // (where its voltage is an unknown) its supplies' rows by their gauge, its folded rows and its charge
    const supplies = L.readbacks.filter((rb) => rb.kind === 'supply' && L.terminalSlot[rb.terminal] >= 0);
    return {
      left: y,
      of(s) {
        delta(s);
        dS.fill(0);
        for (const st of L.stores) if (st.row >= 0) dS[st.row] += dA[st.index];
        for (const rb of supplies) dS[L.terminalSlot[rb.terminal]] += rb.gauge * dS[rb.index];
        L.terminalSlot.forEach((ts, t) => {
          if (ts < 0) return;
          for (const [r, w] of L.terminalFold[t]) dS[ts] += w * dS[r];
          dS[ts] += plates[t];
        });
        let sum = 0;
        for (let r = 0; r < L.n; r++) sum += (y.re[r] + y.lo.re[r]) * dS[r];
        return sum;
      },
    };
  }
  // (a gate's state stores no species; a port's surface species, past the device's, has no profile)
  const stores = L.stores.filter((s) => s.row >= 0 && s.row < L.n && s.of === 'species' && s.species < model.spec.species.length);
  const dn = stores.map((s) => s.measure * mode.profile.c[model.spec.species[s.species].name].re[s.box]);
  const norm = dn.reduce((a, b) => a + b * b, 0);
  if (!(norm > 0)) return null;
  return { left: null, of: (s) => (delta(s), stores.reduce((sum, x, i) => sum + dn[i] * dA[x.index], 0) / norm) };
}

// A run's entries into the Gauss retry's form (advance.js solveStep): a retry from the ordinary rows, or a
// fallback from the form onto them, whose own retry enters it again
const gaussEntries = (d) => (d.gaussRetries ?? 0) + (d.gaussFirstFallbacks ?? 0);
// The solve's state advanced unkicked, WARM steps of t₁/16, to where it has entered the Gauss retry's form
// (its history says so: the kicked runs from it take that form from their first step), or null if it
// hasn't, or advance refused. (Why: the decay check's head, under KICKS.)
const WARM = 64;
function warmStart(model, state, t1, step) {
  const t0 = state.time ?? 0, w = advance(model, state, state.controls, { ...step, t1: t0 + (WARM / 16) * t1, step: t1 / 16 });
  return w.ok && w.state.history?.gaussFirst === true ? w.state : null;
}

function modeChecks(model, state, terminal, checks, twin, plant = 0, kicks = KICKS) {
  const st = stability(model, state, { modes: 2 });
  if (!st.ok) { checks.push({ name: 'leading mode', pass: null, note: `stability refused: ${st.reason}` }); return; }
  const mode = st.modes.find((m) => m.lambda.im === 0);
  if (!mode) { checks.push({ name: 'leading mode', pass: null, note: 'no real mode among the leading two' }); return; }
  // (plant: λ moved by that fraction before it's compared, for a test that the checks see it)
  const lam = mode.lambda.re * (1 + plant);
  // decay (or growth) under advance
  const L = model.layout;
  // The mode's amplitude in a state (modeAmplitude, above): its left vector y on the storage change,
  // or, without one, the stored amounts projected on the mode's own δn, which lets neighbouring modes
  // in (the forward diode read 1.8% off), so its tolerance is the loose one and the check says so.
  const amp = modeAmplitude(model, state, mode), y = amp?.left ?? null;
  if (!amp) {
    checks.push({ name: 'decay vs advance', value: lam, pass: null, note: 'the mode moves no stored amount' });
  } else {
    // (from: the state the kicks start from, the solve's own or, once a run has taken a Gauss retry, a warmed
    // one already in the retry's form (warmStart, above), each kicked run then restarted with BE as from
    // the solve's: atBreakpoint, its history kept only for the form; T0 its clock)
    const solved = { from: state, warmed: false, T0: 0 };
    let at = solved;
    const kicked = (eps, { from, warmed } = at) => {
      const p = { ...from, u: from.u.slice(), uLo: from.uLo.slice(), ...(warmed && { atBreakpoint: true }) };
      for (let k = 0; k < L.n; k++) p.uLo[k] += eps * (mode.profile.slots.re[k] + mode.profile.lo.re[k]);
      return p;
    };
    const project = amp.of;
    const t1 = T1 / Math.abs(lam), t2 = T2 / Math.abs(lam);
    let rates, legs, fail, pattern, floored, retried;
    // (each step count's rate; legs keeps every leg for the amounts, pattern whether each count's leg two
    // restarted with BE, or why the steps aren't the recurrence's: n equal steps to t1, n more to t2, BE
    // only where a leg starts)
    const rateAt = (n, kick, keep, step, start = at) => {
      const T0 = start.T0, P = [], e1 = T0 + t1, e2 = T0 + t2;
      let be = null, retries = 0;
      for (const eps of [kick, -kick]) {
        const a = advance(model, kicked(eps, start), state.controls, { ...step, t1: e1, step: (e1 - T0) / n });
        if (!a.ok) return { fail: a.reason };
        const b = advance(model, a.state, state.controls, { ...step, t1: e2, step: (e2 - e1) / n });
        if (!b.ok) return { fail: b.reason };
        if (keep) floored += (a.diagnostics.newtonFloor ?? 0) + (b.diagnostics.newtonFloor ?? 0);
        retries += gaussEntries(a.diagnostics) + gaussEntries(b.diagnostics);
        P.push([project(a.state), project(b.state)]);
        if (keep) legs.push([a.state, b.state]);
        const da = a.diagnostics, db = b.diagnostics;
        const steps = da.accepted === n && db.accepted === n && da.be + da.bdf2 === n && db.be + db.bdf2 === n && da.be === 1 && db.be <= 1
          ? db.be === 1 : `${da.accepted} + ${db.accepted} steps, ${da.be} + ${db.be} of them BE`;
        be = be === null || be === steps ? steps : `the kicks' runs stepped differently (${be}; ${steps})`;
      }
      return { rate: Math.log((P[0][1] - P[1][1]) / (P[0][0] - P[1][0])) / (t2 - t1), be, retries };
    };
    const run = (kick, step) => {
      rates = []; legs = []; pattern = []; fail = undefined; floored = 0; retried = 0;
      for (const n of NS) {
        const r = rateAt(n, kick, true, step);
        if (r.fail) { fail = r.fail; return; }
        rates.push(r.rate); pattern.push(r.be); retried += r.retries;
      }
    };
    let kick, step, refusals;
    const ladder = () => {
      refusals = [];
      for (step of [STEP, LOOSE]) {
        for (kick of kicks) {
          run(kick, step);
          if (!fail) return;
          refusals.push(`at ${kick.toExponential(0)}${step === LOOSE ? ' at its floor' : ''}: ${fail.slice(0, 100)}`);
        }
      }
    };
    ladder();
    // (the solve's own ladder, kept where its runs entered the form mid-run: its steps before the entry are
    // the ordinary rows', which the warmed ladder never runs, so it is judged too, as it was before the
    // warming, its redraws standing for the noise (review-dec3c F3: BDF2's b planted off by 1e-3 on the
    // ordinary rows' steps alone read 1.10e-5 of λ apart against 5.3e-6 there, and 8.6e-11 warmed, passed).
    // A warmed ladder refused falls back to it alone)
    let first = null, fellBack = false;
    if (!fail && retried) {
      const w = warmStart(model, state, t1, step);
      if (w) {
        first = { rates, legs, pattern, floored, kick, step, refusals };
        at = { from: w, warmed: true, T0: w.time };
        ladder();
        if (fail) { ({ rates, legs, pattern, floored, kick, step, refusals } = first); fail = undefined; at = solved; first = null; fellBack = true; }
      }
    }
    const tried = (refusals.length && !fail ? `; the kick ${kick.toExponential(0)} (advance refused ${refusals.join('; ')})` : `; the kick ${kick.toExponential(0)}`) +
      (step === LOOSE && !fail ? `, at advance's Newton floor (${floored} steps taken there)` : '');
    if (fail) {
      checks.push({ name: 'decay vs advance', value: lam, pass: null, note: `advance refused at every kick: ${refusals.join('; ')}` });
    } else if (!rates.every(Number.isFinite)) {
      checks.push({ name: 'decay vs advance', value: lam, pass: null, note: `the projected kick doesn't resolve a decay (rates ${rates.map((r) => r.toPrecision(3)).join(', ')}): the mode is below the projection's rounding` });
    } else {
      // (judged as before the warming: a run's or its redraws' entries into the form not excusing the noise)
      const redrawn = (k, j, tenth) => k * (tenth ? TENTH : 1) * (1 - j * KICK_STEP);
      const asBefore = (n, j, tenth, k, st, start) => ({ ...rateAt(n, redrawn(k, j, tenth), false, st, start), retries: 0 });
      const d = fellBack ? judgeDecay(rates, pattern, lam, mode.error, t1, t2, (n, j, tenth) => asBefore(n, j, tenth, kick, step, solved), { loose: !y, floored })
        : judgeDecay(rates, pattern, lam, mode.error, t1, t2, (n, j, tenth) => rateAt(n, redrawn(kick, j, tenth), false, step), { loose: !y, floored, retried });
      const start = at.warmed ? `; from the state warmed into the Gauss retry's form (${WARM} unkicked steps of t₁/16), a run from the solve's having entered it mid-run`
        : fellBack ? `; from the solve's own state, its runs entering the Gauss retry's form mid-run and judged as before the warming, advance having refused the warmed state's` : '';
      // (the solve's own ladder, its runs' entries into the form not excusing its noise, nor its redraws')
      const d1 = first && (first.rates.every(Number.isFinite)
        ? judgeDecay(first.rates, first.pattern, lam, mode.error, t1, t2, (n, j, tenth) => asBefore(n, j, tenth, first.kick, first.step, solved), { loose: !y, floored: first.floored })
        : { pass: null, note: `the projected kick doesn't resolve a decay (rates ${first.rates.map((r) => r.toPrecision(3)).join(', ')})` });
      const both = !d1 ? d.pass : d.pass === false || d1.pass === false ? false : d.pass === true || d1.pass === true ? true : null;
      const line1 = d1 ? `; and from the solve's own state (the kick ${first.kick.toExponential(0)}, its runs entering the form mid-run, judged as before the warming): ${d1.pass === true ? 'passed' : d1.pass === false ? 'FAILED' : 'not judged'}, ${d1.note}` : '';
      checks.push({ name: 'decay vs advance', value: lam, reference: d.reference, error: d.error, tol: d.tol, pass: both, agreement: d.agreement,
        ...(d1 && { fromSolve: { pass: d1.pass, reference: d1.reference, error: d1.error, tol: d1.tol, agreement: d1.agreement } }),
        note: `${y ? 'left-vector projection' : 'δn projection (no left vector: loose)'}; stability's bar ${mode.error.toExponential(2)}${tried}${start}; ${d.note}${line1}` });
      // each leg against its own start: the kick itself moves the amounts at second order
      let worst = 0, scale = 0;
      for (const [a, b] of [...legs, ...(first?.legs ?? [])]) for (let i = 0; i < a.targets.length; i++) {
        worst = Math.max(worst, Math.abs(b.targets[i] - a.targets[i])); scale = Math.max(scale, Math.abs(a.targets[i]));
      }
      if (legs.length && legs[0][0].targets.length) {
        const tol = Math.max(1e-12 * scale, 1e-300);
        checks.push({ name: 'amounts along advance', value: worst, reference: 0, error: worst, tol, pass: worst <= tol });
      }
    }
  }
  // the modes swap roles. At a held voltage a terminal-coupled mode is a pole of Y: Re Z changes
  // sign across λ. At a held current it is a pole of Z (Re Y = Re 1/Z changes sign), and so a zero
  // of the same device's voltage-held Y(s), continued onto the real axis: given that twin (the
  // device held at the voltage this state settles to), its Re Y changes sign across λ too. The
  // window: λ(1 ± δ), δ the larger of 1e-4 and four of the mode's own bars.
  const atCurrent = kindOf(model, terminal) === 'I', delta = Math.max(1e-4, (4 * mode.error) / Math.abs(lam));
  const reZ = (m, s0, s) => { const p = impedance(m, s0, { rates: [s], terminals: [terminal] }); return p.ok ? p.Z.re[0] : NaN; };
  const reY = (m, s0, s) => { const p = impedance(m, s0, { rates: [s], terminals: [terminal] }); return p.ok ? p.Y.re[0] : NaN; };
  const crosses = (name, f, what) => {
    const a = f(lam * (1 + delta)), b = f(lam * (1 - delta));
    if (!(Number.isFinite(a) && Number.isFinite(b))) checks.push({ name, value: lam, pass: null, note: 'impedance refused beside λ' });
    else if (a * b < 0) checks.push({ name, value: lam, reference: `${what} ${a.toExponential(2)} | ${b.toExponential(2)}`, pass: true });
    else checks.push({ name, value: lam, pass: null, note: `no sign change of ${what} across λ(1 ± ${delta.toExponential(1)}) (${a.toExponential(2)}, ${b.toExponential(2)}): the mode is not coupled to ${terminal}` });
  };
  if (atCurrent) crosses('pole of Z', (s) => reY(model, state, s), 'Re Y');
  else crosses('pole of Y', (s) => reZ(model, state, s), 'Re Z');
  if (twin) crosses('zero of the voltage-held Y', (s) => reY(twin.model, twin.state, s), 'the twin\'s Re Y');
}

// zeros: k — at a held current with its twin, the same check for each real mode among the leading k
// ('zero of the voltage-held Y, mode i', i its index in stability's list): every terminal-coupled one
// must be a zero of the twin's Y (an uncoupled one is a skip). Two nearly equal ones are a pair the
// held current made of a mode weakly coupled to the terminal and its neighbour: the charged well's.
function zeroChecks(model, state, terminal, checks, twin, k) {
  const st = stability(model, state, { modes: k });
  if (!st.ok) { checks.push({ name: 'zeros of the voltage-held Y', pass: null, note: `stability refused: ${st.reason}` }); return; }
  const reY = (s) => { const p = impedance(twin.model, twin.state, { rates: [s], terminals: [terminal] }); return p.ok ? p.Y.re[0] : NaN; };
  st.modes.forEach((mode, i) => {
    if (mode.lambda.im !== 0) return;
    const lam = mode.lambda.re, delta = Math.max(1e-6, (4 * mode.error) / Math.abs(lam)), name = `zero of the voltage-held Y, mode ${i}`;
    const a = reY(lam * (1 + delta)), b = reY(lam * (1 - delta));
    if (!(Number.isFinite(a) && Number.isFinite(b))) checks.push({ name, value: lam, pass: null, note: 'impedance refused beside λ' });
    else if (a * b < 0) checks.push({ name, value: lam, reference: `the twin's Re Y ${a.toExponential(2)} | ${b.toExponential(2)}`, pass: true });
    else checks.push({ name, value: lam, pass: null, note: `no sign change of the twin's Re Y across λ(1 ± ${delta.toExponential(1)}): the mode is not coupled to ${terminal}` });
  });
}

// At a held current with its voltage-held twin: Z(ω) = 1/Y(ω) of the twin at every ω > 0, a decade
// apart from 1e-2 to 1e9 rad/s (a blocking cell's galvanostatic EIS among them, which has no DC
// point). Tolerance: ten times the two readings' round-off, plus the two states' error bounds in
// thermal units (a junction's Z moves by δV/V_T relative to it).
function zOmegaCheck(model, state, terminal, checks, twin) {
  const omegas = [1e-2, 1, 1e2, 1e4, 1e6, 1e9];
  const z = impedance(model, state, { terminals: [terminal], omegas }), y = impedance(twin.model, twin.state, { terminals: [terminal], omegas });
  const bad = [z, y].map((p) => p.points?.find((q) => !q.ok)).find(Boolean);
  if (!z.ok || !y.ok) { checks.push({ name: 'Z(ω) vs the twin\'s 1/Y', pass: null, note: `impedance refused: ${bad?.reason ?? z.reason ?? y.reason}` }); return; }
  let worst = 0, tolAt = 0, pass = true;
  omegas.forEach((w, q) => {
    const re = z.Z.re[q] * y.Y.re[q] - z.Z.im[q] * y.Y.im[q] - 1, im = z.Z.re[q] * y.Y.im[q] + z.Z.im[q] * y.Y.re[q];
    const err = Math.hypot(re, im), tol = 10 * (z.points[q].roundoff + y.points[q].roundoff) + (state.errorBound ?? Infinity) + (twin.state.errorBound ?? Infinity);
    if (err > worst) { worst = err; tolAt = tol; }
    if (!(err <= tol)) pass = false;
  });
  checks.push({ name: 'Z(ω) vs the twin\'s 1/Y', value: worst, reference: 0, error: worst, tol: tolAt, pass, note: `|Z·Y − 1| at ${omegas.length} ω from 1e-2 to 1e9 rad/s` });
}

// require: the names of checks this device must run and pass. A required check that is skipped, or
// never reached, fails (a skip is otherwise listed, not failed: the galvanostatic EIS of a blocking
// cell was refused at every ω with a false reason, and passed as "some check ran").
export function checkConsistency(model, state, { terminal = 'right', drivers = {}, twin, require = [], zeros, plant, kicks } = {}) {
  const checks = [];
  yZeroChecks(model, state, terminal, checks, drivers);
  if (twin && kindOf(model, terminal) === 'I' && drivers.impedance !== false) zOmegaCheck(model, state, terminal, checks, twin);
  if (drivers.stability !== false) modeChecks(model, state, terminal, checks, twin, plant, kicks);
  if (twin && zeros && kindOf(model, terminal) === 'I' && drivers.stability !== false) zeroChecks(model, state, terminal, checks, twin, zeros);
  for (const name of require) {
    const c = checks.find((x) => x.name === name);
    if (!c) checks.push({ name, pass: false, note: 'required, and never reached' });
    else if (c.pass === null) { c.pass = false; c.note = `required, and skipped: ${c.note}`; }
  }
  return { ok: checks.every((c) => c.pass !== false), checks };
}

// The scaled twin (the 2C review's instrument): the same device through a uniform cross-section a
// (m²), its held currents times a and its series resistances over a. Every state and verdict must be
// the planar one's, and every total a times the planar density: a tolerance or a threshold that
// reads a per-area number against a total shows here, at a far from 1 m².
export function scaledTwin(def, a) {
  const L = def.regions.reduce((s, r) => s + r.length, 0);
  const d = structuredClone(def);
  d.geometry = { area: { x: [0, L], values: [a, a] } };
  for (const c of [d.contacts.left, d.contacts.right, ...(d.ports ?? [])]) {
    if (c?.I !== undefined) c.I *= a;
    if (c?.R !== undefined) c.R /= a;
  }
  return d;
}

// checkScaledTwin(def, { areas, terminal, jump, branchTo, controls }) → { ok, checks, judged }: every
// driver on the planar device and on its scaled twins (scaledTwin), each twin's held currents (in
// controls and jump too) times a: solve; newton from the solved state to the jump's controls (a start
// it must move from: from the solved state itself it was converged before it began, and the 2C
// review's cut identity reverted passed it, the MS review's finding 5); impedance at three ω;
// stability's verdict and leading mode; an advance across the jump, and again with the potentials'
// and the currents' floors out of the way (atol 1e3 RT, currentAtol 1e9 A/m²) so its stores' error
// sets its steps, at concentrationAtol a thousandth of the planar state's mean concentration (a floor
// times each store's measure, which scales with a: one read against a total passed unseen); branch. The twin's verdicts the planar ones and its
// totals a times the planar densities: currents and Y to 1e-8, φ to 1e-9 V, newton's to 1e-8, the
// leading mode to 1e-6 (newton's verdict the planar one's, a refusal included), advance's steps the same and its current to 1e-5 (Newton's resolution along
// two rounding paths), branch's points the same and its end to 1e-9 V.
// Each check { a, driver, pass, note }. A driver the planar device refuses is no pass: its check is
// pushed with pass null for every twin and fails the run (`judged` counts the checks that ran).
// (Uniform A alone: what reads A at a wrong place, or a conditioning that a uniform scale leaves
// invariant, islandsOf's, is test2/scaled-twin.test.js's to pin, on a profile.)
export function checkScaledTwin(def, { areas = [1e-12, 1e-6, 1, 1e3], terminal = 'right', jump, branchTo, controls = {} } = {}) {
  const checks = [];
  // a drive sample's held currents times a
  const times = (c, a) => (c?.I ? { ...c, I: Object.fromEntries(Object.entries(c.I).map(([k, v]) => [k, v * a])) } : c);
  let concentrationAtol = null;
  const run = (d, a) => {
    const out = {}, m = compile(d), ctl = times(controls, a), s = solve(m, null, ctl), at = (st) => solution(m, st);
    out.solve = s;
    if (!s.ok) return out;
    const sol = at(s.state), kind = m.drive().terminalKinds[m.terminals.findIndex((t) => t.name === terminal)];
    out.I = Object.fromEntries(Object.entries(sol.terminals).map(([k, v]) => [k, v.current / a]));
    out.V = sol.terminals[terminal].V;
    out.phi = sol.phi;
    // (the planar state's mean concentration, for the stores' floor: a species store's amount over its measure)
    if (concentrationAtol === null) {
      const sp = m.layout.stores.filter((st) => st.of === 'species' && st.measure > 0);
      concentrationAtol = (1e-3 * sp.reduce((q, st) => q + Math.abs(sol.workspace.amount[st.index]) / st.measure, 0)) / sp.length;
    }
    const nw = newton(m, s.state, times(jump ?? controls, a));
    out.newton = nw.ok ? { ok: true, I: at(nw.state).terminals[terminal].current / a, V: at(nw.state).terminals[terminal].V } : { ok: false, reason: nw.reason };
    out.Y = impedance(m, s.state, { terminals: [terminal], omegas: [1, 1e4, 1e8] });
    out.stability = stability(m, s.state, { modes: 1 });
    if (jump) {
      for (const [name, opts] of [['advance', {}], ['advance: stores', { atol: 1e3, currentAtol: 1e9, concentrationAtol }]]) {
        const ad = advance(m, s.state, times(jump, a), { t1: 1e-6, ...opts });
        out[name] = ad.ok ? { steps: ad.diagnostics.accepted, I: at(ad.state).terminals[terminal].current / a } : { reason: ad.reason };
      }
    }
    if (branchTo !== undefined) { const b = branch(m, s.state, { terminal, to: branchTo * (kind === 'I' ? a : 1), stability: false }); out.branch = b.ok ? { n: b.points.length, V: b.points.at(-1).V } : { reason: b.reason }; }
    return out;
  };
  const base = run(def, 1);
  const rel = (x, y) => Math.abs(x - y) / (Math.abs(y) || 1e-300);
  const DRIVERS = ['solve: totals', 'solve: φ', 'newton', 'impedance', 'stability', ...(jump ? ['advance', 'advance: stores'] : []), ...(branchTo !== undefined ? ['branch'] : [])];
  // what the planar device refused (a driver it can't run is skipped for every twin: reported, failing)
  const refused = (driver) => {
    if (!base.solve.ok) return `solve: ${base.solve.reason}`;
    if (driver === 'impedance') return base.Y.ok ? null : base.Y.reason;
    if (driver === 'stability') return base.stability.ok ? null : base.stability.reason;
    if (driver.startsWith('advance') || driver === 'branch') return base[driver]?.reason ?? null;
    return null;
  };
  for (const a of areas) {
    const r = run(scaledTwin(def, a), a), push = (driver, pass, note) => checks.push({ a, driver, pass, note });
    push('solve', r.solve.ok === base.solve.ok, r.solve.ok ? '' : r.solve.reason);
    for (const driver of DRIVERS) {
      const why = refused(driver);
      if (why) { push(driver, null, `skipped: the planar device refused it (${String(why).slice(0, 160)})`); continue; }
      if (!r.solve.ok) { push(driver, false, `the twin's solve refused: ${r.solve.reason}`); continue; }
      if (driver === 'solve: totals') {
        // (a current below 1e-20 A/m² is rounding at a converged state, an equilibrium's: not compared)
        const dI = Math.max(0, ...Object.keys(base.I).filter((k) => Math.abs(base.I[k]) > 1e-20).map((k) => rel(r.I[k], base.I[k])));
        push(driver, dI < 1e-8 && Math.abs(r.V - base.V) < 1e-9, `I/a ${dI.toExponential(2)}, V ${Math.abs(r.V - base.V).toExponential(2)} V`);
      } else if (driver === 'solve: φ') {
        const dphi = Math.max(...base.phi.map((v, g) => (Number.isNaN(v) ? 0 : Math.abs(r.phi[g] - v))));
        push(driver, dphi < 1e-9, `${dphi.toExponential(2)} V`);
      } else if (driver === 'newton') {
        // (its verdict the planar one's, a refusal included: the dead end's cut identity refuses)
        const n = r.newton, b = base.newton;
        push(driver, n.ok === b.ok && (!n.ok || ((Math.abs(b.I) < 1e-20 || rel(n.I, b.I) < 1e-8) && Math.abs(n.V - b.V) < 1e-9)), n.ok ? `ok: I/a ${n.I} vs ${b.ok ? b.I : `refused (${b.reason})`}, V ${n.V}` : `refused: ${n.reason}${b.ok ? '' : ', as planar'}`);
      } else if (driver === 'impedance') {
        push(driver, r.Y.ok && [0, 1, 2].every((k) => Math.hypot(r.Y.Y.re[k] / a - base.Y.Y.re[k], r.Y.Y.im[k] / a - base.Y.Y.im[k]) <= 1e-8 * Math.hypot(base.Y.Y.re[k], base.Y.Y.im[k])), r.Y.ok ? '' : r.Y.reason);
      } else if (driver === 'stability') {
        // (a device that stores nothing, a resistive bar, has no mode: its verdict alone)
        push(driver, r.stability.ok && r.stability.verdict === base.stability.verdict && (!base.stability.modes?.length || rel(r.stability.modes[0].lambda.re, base.stability.modes[0].lambda.re) < 1e-6), `${r.stability.verdict} ${r.stability.modes?.[0]?.lambda.re} vs ${base.stability.verdict} ${base.stability.modes?.[0]?.lambda.re}`);
      } else if (driver.startsWith('advance')) {
        const x = r[driver], b = base[driver];
        push(driver, !x.reason && x.steps === b.steps && rel(x.I, b.I) < 1e-5, x.reason ?? `${x.steps} steps, I/a ${x.I} vs ${b.steps}, ${b.I}`);
      } else if (driver === 'branch') {
        const x = r.branch, b = base.branch;
        push(driver, !x.reason && x.n === b.n && Math.abs(x.V - b.V) < 1e-9, x.reason ?? `${x.n} points to ${x.V} vs ${b.n}, ${b.V}`);
      }
    }
  }
  return { ok: checks.every((c) => c.pass === true), checks, judged: checks.filter((c) => c.pass !== null).length };
}

// Light's reciprocity (M. B. Lundeberg and F. H. L. Koppens, "Thermodynamic reciprocity in scanning
// photocurrent maps", arXiv:2011.04311 (2020), Eqs. 8–9, extending Rau–Brendel (1998) and Donolato
// (1985)). In linear response about equilibrium (B = 0), the current a source deposits at a point
// reaches a terminal with the weight that terminal's dark bias moves the source's products' levels
// there: a light making e⁻ + h⁺ at x sends I/(F·g) = (δV_h(x) − δV_e(x))/δV_b out of the terminal
// (the paper's I, toward its reservoir: minus driftlet's current, positive into the device), and in
// general Σν_i·δμ̄_i(x)/(F·δV_b) over what it makes. Two routes, one per light channel (one per node
// of its material: the generation in that node's box):
//   route 1  the source driven: the light's channel, its law a source whose rate is its own times the
//            V̂ of a port of its own (a port declared only to be a terminal, its records dropped),
//            excited by impedance at ω = 0 with every voltage held: the short-circuit current per
//            unit of the channel's rate;
//   route 2  the terminal driven, dark: impedance's DC response (its hook) at the node the light
//            declares and of what it declares it makes, Σ ν·δη̂ per δV̂ (a held level at its
//            hold's drive weight), read apart from the channel's scatter.
// One factor serves both. The discrete operator at equilibrium is symmetric in the levels (each
// channel's rate, linearised where every affinity is 0, is its conductance times its affinity, and
// the affinity is −Σν·level over the very endpoints it scatters to), so the two agree to rounding
// on any grid, not only as h → 0: each to 64ε of the largest, the solve refined to 1e-15
// (impedance's default stopping point, rtol 1e-13 and xtol 1e-12, left graded diodes' routes 2e-13
// to 8.5e-13 apart, 900 to 3800ε, with and without the grading; refined further, 0.5 to 6ε: the
// refinement's stopping point, not an asymmetry). And Eq. 8 against the light itself:
// the lit device's short-circuit current at the definition's light times 1, 1/2, 1/4 (fresh steady
// solves, Richardson, its spread the tolerance) against Σ r·F·g over every channel, route 2's r.
// The definition is the device dark at equilibrium (every contact at one voltage) with its light
// declared; sample caps the channels driven in route 1 (spread evenly, the ends kept).
// checkReciprocity(def, { terminal, sample, eq8 }) → { ok, checks, r: [{ id, x, r1, r2 }] }.
export function checkReciprocity(def, { terminal = 'right', sample = 24, eq8 = true, solveOptions = { rtol: 1e-15, xtol: 1e-15, maxSteps: 16 } } = {}) {
  const EPS = Number.EPSILON, F = FARADAY_;
  const Vs = new Set(['left', 'right'].map((s) => def.contacts[s]?.V ?? 0));
  if (Vs.size !== 1 || (def.ports ?? []).length) throw new RangeError('checkReciprocity: the device must be at equilibrium, both contacts at one voltage, and have no ports of its own');
  const lit = compile(def), lights = lit.records.filter((rec) => rec.id.startsWith('light:')).flatMap((rec) => rec.channels);
  if (!lights.length) throw new RangeError('checkReciprocity: the definition declares no light (or it falls on no node)');
  // (route 1 drives the channels with an endpoint the device solves for: one whose every product is
  // a contact's held level hands them to its reservoirs, a current of exactly 0 that impedance
  // refuses to read, and route 2's Σν·δη̂ there is its holds' drive weights, Σν·z = 0 likewise)
  const litOf = new Map(lit.layout.channels.map((c) => [c.id, c]));
  const inside = lights.map((c, k) => k).filter((k) => litOf.get(lights[k].id).rows.length > 0);
  const pick = inside.length <= sample ? inside : [...new Set(Array.from({ length: sample }, (_, k) => inside[Math.round((k * (inside.length - 1)) / (sample - 1))]))];
  const driven = new Map(pick.map((k, j) => [lights[k].id, `pair${j}`]));
  const material = lit.spec.regions.findIndex((reg) => !lit.spec.materials[reg.material].conductor);
  const d = { ...def, ports: pick.map((_, j) => ({ name: `pair${j}`, region: material, V: [...Vs][0], area: 1, capacitance: { C: 1, zeroCharge: 0 } })) };
  const rewrite = (recs) => recs.filter((rec) => !rec.id.startsWith('port:pair')).map((rec) => (!rec.id.startsWith('light:') ? rec : {
    ...rec, channels: rec.channels.filter((c) => driven.has(c.id)).map((c) => ({ ...c, law: sourceLaw, params: c.params, inputs: [{ terms: [], constant: 0, drive: [[driven.get(c.id), 1]] }] })),
  }));
  const m = compile(d, { records: rewrite, checkGauge: false }), s = solve(m, null);
  const checks = [], r = [];
  if (!s.ok) return { ok: false, checks: [{ name: 'the dark device', pass: false, note: s.reason }], r };
  const L = m.layout, names = [terminal, ...pick.map((_, j) => `pair${j}`)];
  let dx = null;
  const Y = impedance(m, s.state, { terminals: names, omegas: [0], ...solveOptions, response: ({ terminal: t, x, xLo }) => {
    if (t === terminal) dx = Float64Array.from({ length: L.n }, (_, k) => x.re[k] + xLo.re[k]);
  } });
  if (!Y.ok) return { ok: false, checks: [{ name: 'impedance at ω = 0', pass: false, note: Y.reason ?? Y.points?.[0]?.reason }], r };
  // route 2 where the light says it makes its products, not where its channel scatters them: at its
  // node (its box's) and its makes, each level's δη̂ (a held one its hold's drive weight), so a
  // product scattered to another node shows (a level a shared face tie renamed is read under the
  // channel's own key for it)
  const holdOf = new Map(m.records.flatMap((rec) => rec.holds).filter((h) => h.level).map((h) => [h.key, h.level]));
  const levelOf = (k) => {
    if (L.slotOf.has(k)) return dx[L.slotOf.get(k)];
    if (holdOf.has(k)) return holdOf.get(k).drive.reduce((q, [t, w]) => q + (t === terminal ? w : 0), 0);
    return null;
  };
  const route2 = (c) => {
    const lt = lit.spec.light.find((l) => l.name === c.id.slice('light@'.length, c.id.lastIndexOf(':'))), g = c.support[0][0];
    return lt.makes.reduce((q, t, j) => q + t.nu * (levelOf(key.eta(g, t.i)) ?? levelOf(c.nu[j][0])), 0);
  };
  const darkOf = new Map(m.records.filter((rec) => rec.id.startsWith('light:')).flatMap((rec) => rec.channels).map((c) => [c.id, c]));
  const k = names.length, a = m.terminals.findIndex((t) => t.name === terminal);
  pick.forEach((idx, j) => {
    const c = darkOf.get(lights[idx].id), rate = c.params[0];
    const r1 = -(Y.currents.re[a * k + 1 + j] * m.VT) / (F * rate);
    r.push({ id: c.id, x: lit.spec.grid.x[c.support[0][0]], r1, r2: route2(c) });
  });
  const rmax = Math.max(...r.map((e) => Math.max(Math.abs(e.r1), Math.abs(e.r2))), 1e-300), tol = 64 * EPS * rmax;
  for (const e of r) checks.push({ name: `reciprocity at ${e.id}`, value: e.r1, reference: e.r2, error: Math.abs(e.r1 - e.r2), tol, pass: Math.abs(e.r1 - e.r2) <= tol });
  if (eq8) {
    // the map over every channel, the contacts' too
    const want = lights.reduce((q, c) => q + route2(c) * F * c.params[0], 0);
    const scaled = (f) => ({ ...def, light: def.light.map((lt) => (lt.rate !== undefined ? { ...lt, rate: lt.rate * f } : { ...lt, flux: lt.flux * f })) });
    const J = (f) => { const mm = compile(scaled(f)), ss = solve(mm, null); return ss.ok ? -solution(mm, ss.state).terminals[terminal].current : NaN; };
    const [J1, J2, J4] = [J(1), J(0.5), J(0.25)], c1 = 4 * J2 - J1, c2 = 2 * (4 * J4 - J2), spread = Math.abs(c2 - c1);
    const tol8 = Math.max(10 * spread, 64 * EPS * Math.abs(want));
    checks.push({ name: 'Eq. 8: the light\'s own short-circuit current, Σ r·F·g', value: c2, reference: want, error: Math.abs(c2 - want), tol: tol8, pass: Math.abs(c2 - want) <= tol8,
      note: `Richardson spread ${spread.toExponential(2)}; the light at 1, 1/2, 1/4: ${[J1, J2, J4].map((v) => v.toExponential(6)).join(', ')}` });
  }
  return { ok: checks.every((c) => c.pass), checks, r };
}
