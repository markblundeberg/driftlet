// advance(model, state, drive, options) integrates to t1 and returns {ok, state, diagnostics, warnings} or
// {ok: false, reason, diagnostics}. warnings ({ code, message, where? }) say what the model can't describe at
// its final state (conditions.js cautions), steps on errorScale 'change''s floor, a cold start's conserved
// amounts, a held current past an electrode's limiting current (advance.runaway), and a current within the
// promise only through its resolution (advance.current-resolution).
//
// A null state is projected at t0, except where a terminal holds a current or drives through a resistance.
// There, where the definition writes a region's c0 (a number or a profile, definition.js c0Given), the null
// state is its seeds, projected as at a held voltage, each terminal whose V is an unknown (a held current's,
// a source's behind R) pinned at its V at rest with that terminal open (diagnostics.start: 'seeds'; one that
// stores nothing, chargelessTerminal, is algebraic: its V is solved from its current's balance at the seeds,
// on its load line behind R, its rest V the guess, so row 0 is the c0's own state; where no rest is found, each is
// pinned where the c0's own levels put it, seedVoltages): a rest state would lose the
// composition written (a profile relaxes, a pump-less axon runs down), and the cold guess's V would leave a
// charge on a plate that relaxes at the Debye time. Where no c0 is written, the null state is the device at
// rest, solve's steady state with every such terminal open (I = 0) and the others at their drive at t0, and
// the drive at t0 steps on as a jump from it, which keeps a terminal's charge (diagnostics.start: 'rest'; a
// refused rest is advance's refusal). Either way a plate behind R starts as c0 left it, at the V it rests at,
// and charges through R on the RC curve (test/behind-r.test.js): the cold start's composition is a guess, and
// a held current drains a guess only slowly (a diode held at 1 µA/m² takes seconds to forget a built-in
// forward bias). A supplied state keeps its physical charge and controls at t0.
//
// A drive sample is {V: {name: volts}, I: {name: A/m²}} as each terminal's definition takes it
// (model.driveSample), and light, { name: multiple of its definition's }; drive(time, side) samples it ('left'
// on arrival at a breakpoint, 'right' otherwise). A light that jumps is a corner, no jump: nothing is stored in
// it and no algebraic row reads it, so the state stands and the steps restart there (relight, below). A
// terminal driven by a current, or through a resistance, keeps its storage across a jump (it passes no
// impulse): its voltage moves with the algebraic rows. A held V equal to the starting state's displayed
// voltage keeps its thermal sample where converting that display back to thermal units would round to another
// sample. The comparison is in volts, so a distinguishable new voltage still takes the jump path.
//
// method: 'bdf2' (default) or 'be'. BDF2 starts with BE and uses step ratios up to 2. With step supplied the
// driver takes fixed, clipped steps. A stalled solve or a failed species cut retries a fixed step on summed
// balance rows where levels are weakly held; a successful retry keeps that basis for later fixed steps at
// constant drive.
//
// A Newton solve that reaches its iteration cap with its rows passing for its last four iterations, or a
// converged step whose storage audit (a species cut, a stretch, a process) fails, retries ordinary Gauss rows
// as their changes from the step's start, the start's residual carried (step-equation.js, its head). The
// retry holds Newton to stepTol on those differenced rows, whose rounding is ε of what the step changes; the
// absolute rows to their own row tolerance (their rounding, ε of a box's charge, is all they can say); and
// the physical audits. Once one has converged, later steps take that form first (diagnostics.gaussFirst), and
// so do later calls: the mode is carried in state.history, since a chain of calls re-entering on the ordinary
// rows at each call takes them to their rounding, past the promise at a tight rtol. The steps after a jump,
// and from a start no step produced, begin in it (below). A step the form misses under adaptive steps is
// rejected and retried at half the length in the same form (diagnostics.gaussFirstMisses); a second miss
// before a step is accepted, misses past a tenth of the steps accepted, or any miss of a fixed step, take the
// step as any other, on the ordinary rows and their retries, and the mode ends there
// (diagnostics.gaussFirstFallbacks). Under the promise a fallback is said (advance.gauss-fallback): those
// rows' rounding is no truncation, and the carried error doesn't see it.
// Why the form: the absolute row rounds at ε_mach of a box's charge. At steps far below ε/σ the mode that
// shifts φ̂ by δ and each level by z·δ at fixed amounts is held by ε alone, and that rounding moves it by
// about ε_mach·Δx·ℓ/λ_D² RT (ℓ the distance to the held end), above Newton's floor on an electrolyte 1e5–1e6
// Debye lengths long. Repairing the residual to that rounding at each step puts one rounding into every
// step's state; carried, it stays the rounding of where it was set (test/advance-gauss-floor.test.js).
//
// Adaptive stepping estimates a BDF2 step's endpoint error against a predictor through the last three
// accepted samples (errorEstimate 'milne', the default: one Newton solve a step; its estimate, below, says
// what it keeps and costs); a step with fewer than three accepted since the call's start (or its carried
// chain's), a breakpoint or a jump, a BE step, and every step under errorEstimate 'halves', estimate it
// against two half steps in the same time formula, three solves a step. The norm includes storage, potentials
// and regular terminal currents, with scales rtol, atol (thermal units), concentrationAtol (mol/m³, on bulk
// amounts; none by default), currentAtol (A/m²).
//
// A rejected step is halved, except in an opening: the tries since a segment's start with no history (the
// call's, a jump's, a breakpoint's) before a step there is accepted. There, a try that reads no better than
// the longer one before it (its ratio not under 0.75 of that one's, a solver's rejection reading as ∞) says
// the shorter steps aren't truncation-limited, whose error falls with h, but read the step's own rounding,
// which grows as 1/h (the step matrix's, at femtosecond steps on a redox cell between metal leads). The
// opening then tries 4× the longest tried, and 4× again while each is rejected on its estimate with its
// Newton converged, up to 1/128 of the time to the next breakpoint or the call's end (startingStep's own
// bound on a first step) and maxStep; a solver's rejection there, or the cap, ends it and the halving takes
// up below the shortest tried. What bounds it: no step is accepted but on its own estimate, the same test as
// any; the first step is BE, L-stable, and its half steps' estimate reads a stiff mode the step doesn't
// resolve (h ≫ τ) at about its error, y₀·τ/h either way, so a longer step passing is not the estimate fooled.
// Where it would be fooled is a mode that oscillates faster than the step, which BE damps unseen: charge
// relaxation and diffusion are real modes, a reaction network's cycle is not, and a first step grown past its
// period, inside 1/128 of the call, would miss it, but only where a shorter step had read no better, which a
// resolved oscillation's doesn't; and the end's promise judges the carried error as ever
// (test/advance-opening.test.js). Where no step passes, the refusal says so: the ratios that wouldn't fall,
// what the longer ones read and what stopped them, and what to change; it keeps that account past a first
// step taken below where the opening began, until the steps grow back past it (diagnostics.opening: { from,
// tried, step, grown } where one grew or halved).
//
// Rejected trials keep the accepted history. Through a cross-section (a geometry) both floors stay intensive:
// currentAtol times each terminal's cross-section (a contact's A at its end, a port's mean A over its
// window), concentrationAtol times each bulk store's box (∫A dx), so a microelectrode's step is judged as the
// planar one's.
//
// What rtol promises (adaptive steps; errorControl 'global', the default): at the time a call returns, not
// per step, each quantity the norm measures within about rtol of the trajectory's:
// - every potential (φ̂, a level, a current-held terminal's V) within (rtol + atol) RT while it has moved
//   less than 40 RT (about 1 V at 298 K) since the promise began (at a solve's state, a cold start or a
//   promise: false call's state), and beyond that within (rtol + atol)/40 of its largest excursion since
//   then: a potential that runs away by tens of volts (a redox cell held past its fold) would otherwise hold
//   every step to microvolts of a motion of volts. What that gives up: a difference between two potentials
//   that both moved past 1 V, a barrier or a Nernst offset carried along on a multi-volt motion, is promised
//   only to the sum of its two ends' scales. Measured, not promised, it is far closer, the differences
//   forgetting their errors while the common mode carries them (docs/reliability.md); a device whose
//   differences accumulate error on such a motion would miss. The start and each row's largest excursion are
//   carried in state.carried.excursion (and by carry(), as the error is), so a chain of calls measures from
//   the promise's start as one call does.
//   A motion is measured against the terminals driven by a voltage, a level's against z times their V̂ (as
//   the electrical gauge moves them: φ̂ + s, η_i + z_i·s, V̂_t + s), the least over them, and against the
//   ground where no terminal is (excursionRefs). So which end of a device is grounded doesn't decide which
//   potentials are loose. A held voltage is exact, so a row's absolute error is its error against each. A
//   source behind a series R counts too, measured against its terminal's V̂: that tracks the exact source to
//   I·R and, passing no impulse, moves with the device through a jump (measured against the source itself,
//   the jump's instant would stay in every row's peak). A held current's floating V isn't counted, only
//   judged as a potential: counted, it would hold the rows that ride on its run-away absolutely. A
//   common-mode motion against every voltage-driven terminal still counts.
//   The largest excursion is a peak hold: it only grows from the promise's start, and nothing but a new start
//   (a solve's state, a promise: false call's, a cold start) brings it down, so a potential that ran away and
//   came back stays loose. That is deliberate: the error the steps took while it was loose is still carried,
//   and a scale that tightened on the way back would judge it at a tolerance it was never held to. A level of
//   charge z moves z times as far as φ̂ in a motion against the terminals and is weighed so, its V_i (μ̄/zF)
//   held in volts as φ̂ is; its ln c is held by its amount's own check, relative to itself, whatever z.
// - every stored amount within rtol of itself, its level held to match: a level is an unknown and its amount
//   a function of it, so a level held to (rtol + atol) RT holds its species' amount relative to itself, a 1
//   nM trace's foot as tightly as the majority and a seed at 1e-30 mol/m³ as tightly as either. That is the
//   default: no floor. concentrationAtol (mol/m³, or a map of them by bulk species name) sets one, for a
//   trace that only stands in for zero (a species absent from one side of a junction): times each bulk
//   store's box, an amount under that over rtol is held to it, on its amount and on its level alike, and
//   above it to rtol of itself (CVODE's and DASSL's form, the floor intensive, so one value is one
//   concentration on any grid). A level's tolerance is then (rtol + atol) RT or the floor over ∂S/∂η (the
//   level change that moves the amount by the floor), whichever is larger, the tightest over the stores it
//   moves, weighed at each step's start. What that gives up: such a trace's level, and so its μ̄ and V_i, is
//   promised only to about floor/c RT where its concentration c is under floor/rtol (its amount within the
//   floor, its ln c not within rtol); and a level held to the floor while its amount was small keeps the
//   error it took there once the amount grows. advance.state-error says so and names concentrationAtol as
//   what holds it (floored: true), not rtol. Short of that, a floor set over a seed costs steps rather than
//   accuracy: the end's rerun steps at the tighter rtol its ratio asks. That is the floor misused, not a
//   failure: it is for a trace that stays one.
//   It reaches bulk amounts alone. A surface store (a port's or face's surface species, a bulk ion's adsorbed
//   amount, a diffuse layer's excess) is mol/m², and a concentration's number read as mol/m² is a conversion
//   length of 1 m (1 µM would be some 60 monolayers of a typical adsorbate's sites). Those stores take no
//   floor from it; a map naming a surface species is refused. A species a map leaves out, every species under
//   {}, and every surface store are judged as with no concentrationAtol at all. The amount check keeps a
//   floor of its own, 1e-30 mol/m² a box, on the amount and never its level (AMOUNT_FLOOR), on each store
//   concentrationAtol doesn't set; set, even to 0, concentrationAtol replaces it there (errorScale 'change'
//   on a minority excess needs no floor at all). It binds the amount check where κ·rtol of an amount is under
//   it (minority carriers near 1e-24 mol/m² a box): the amount check holds an ideal amount to κ·rtol of
//   itself, its ζ = η − z·φ̂ held by the level's and φ̂'s checks only to the sum of their two tolerances, so
//   under the floor those govern, up to twice as loose by that reading. (A signed amount, a capacitor's
//   charge, is also held within the potentials' tolerance across its capacity, (rtol + atol) RT of it, as its
//   voltage is: a charge from rest has no amount of its own to be rtol of. So is a diffuse
//   layer's excess, 0 on an uncharged plane: its capacity is what one RT of its levels and its drop moves it by
//   at the state judged, so it is held as tightly as the potentials it's a function of, and no tighter.)
// - every regular terminal current within rtol of itself + currentAtol + its reported currentResolution.
//   Where the error is over 3·(rtol·|I| + currentAtol) and over the resolution too, so that the resolution
//   alone brings it within, it is said (advance.current-resolution): the current is good to about its error.
//
// How: each step's local error is held to κ·rtol, κ = √rtol (its currents' to rtol). Each held current is
// judged at the end and at each landing of a trace by its carried error, with its reruns, and each floating V
// the same (below). The returned state is judged at the end: its carried error, the worst φ̂, level or stored
// amount against its scale (diagnostics.currentPromise.state: { ratio, row | store, error, scale, weight, by,
// floored, carriedIn, own }; under errorScale 'change' the potentials alone: a stored amount's per-step rtol
// of its change sums over the steps to rtol of its change over the run, a bound at the end of its own, and
// the end doesn't judge it), over 2× reruns the call stepping as at a tighter rtol, as a floating V's does
// (diagnostics.stateRerun). Where the state came in over 3× its scale, no rerun of this call removes that, so
// its reruns judge this call's own error (state.own): E less what came in, carried on alone through each
// step's history map with no step's defect, one more residual and back-substitution a step in such a call
// (judged whole, what came in would hide this call's own error from its rerun and take the warning's blame).
// Over 3× after the reruns, or carried in over 3×, the call is returned with the warning advance.state-error
// naming the row or store and its ratio, not refused: a state can be past its promise where every current and
// V a caller reads is within theirs (a limit cycle's phase, a trace's foot), and a chain of frames would
// otherwise stop. So "ok" alone is not "every unknown within rtol": that is ok with no advance.state-error. A
// landing's state (a trace's probes) isn't judged, only the end's.
//
// Why κ = √rtol: held to rtol itself, BDF2's state error at the end grows as the 2/3 power of the local
// tolerance wherever errors accumulate, so it falls behind rtol as rtol falls. κ ∝ √rtol on the state check
// (every potential and stored amount, where the accumulated part of any current's error lives) makes it
// proportional to rtol, with steps going as rtol^(−1/2) against rtol^(−1/3) at κ = 1. The instantaneous
// current check (estimate() under 'halves' and milneEstimate()'s charge-over-h check under 'milne') is
// already O(h²), differentiating an O(h³) charge error by h, so holding it to plain rtol already scales steps
// as rtol^(−1/2); κ·rtol there would force h ∝ rtol^(3/4), over-stepping current-limited runs severalfold.
// Measured, not proved: on fifteen devices against fixed-step BDF2 references Richardson-extrapolated on a
// doubling grid, the worst ratio over currents, voltages, potentials and amounts is within the stated factor
// of 3 at rtol 1e-3, 1e-4 and 1e-6 (docs/reliability.md has the figures). The price, at the promise's edge: a
// current set by a decaying mode the norm can't see (the reverse diode under a 10 Hz sine,
// test/advance-review.test.js) comes back from its reruns near 3× its scale, where κ·rtol on the current
// check would hold it far tighter for several times the work.
//
// What that covers: the error control is local. Each step's state error is held to κ·rtol (its currents' to
// rtol, above), and that bounds the returned state's error only where the trajectory forgets its errors, a
// flow that contracts, so an error committed early decays or at worst stays while later ones join it: a
// decay, a relaxation to rest, a response that follows its drive. Where the flow doesn't contract, the errors
// add up or grow, and no step's check sees it; the carried error, judged at the end, sees what it can:
// - On a limit cycle, an oscillation that sustains itself with no drive to lock its phase, the phase error
//   grows linearly with time, in proportion to rtol: the period is within rtol, and the state at a time
//   drifts past the promise within some tens of periods. The state's carried error reads it, and its rerun
//   brings the phase nearer, as the ratio says (the Brusselator at b = 3). Longer, or in a chain of calls
//   that carries it past 3×, it is said (advance.state-error), not held.
// - A growing mode started near its unstable steady state can be stepped over: the departure's error falls
//   under the tolerance, the steps grow past the mode's period, and BDF2 at such steps damps a growing mode
//   as it damps a decaying one (the Brusselator past its Hopf, started 1e-4 off, comes back to its steady
//   state where the truth is a cycle). The carried error doesn't see it once the steps are at rest (they
//   commit no error to carry there); it does while they damp the oscillation, and a chain of calls then
//   reruns and follows the cycle as it grows. Where the steps followed an oscillation into the state the call
//   ends at, a warning says so (advance.unstable-rest, from stability() there: restCheck, below); a start at
//   the steady state itself, one so near it that the steps outgrow the period within the first cycle, or a
//   real growing mode with no oscillation to follow, it doesn't see.
// What a caller can do: a tighter rtol (the phase error goes as rtol); a maxStep under the period (BDF2 damps
// an oscillation at ω by ~ω⁴h³/4 a second, so a growth σ survives where ω·h < (4σ/ω)^(1/3): h under P/18 for
// a growth of 1% of ω, P/10 for 6%); errorEstimate 'halves', a little stricter; and stability() on a rest
// state a call ends at, which says whether a mode grows there. The measured ratios are on contracting flows
// only.
//
// promise: false (a demo's explicit choice; true by default) is per-step control at rtol (errorControl
// 'local'; 'global' named beside it refuses): no carried error, no state reading at the start, a jump or a
// record time, each current (the trace's and the end's) the step's ledger reading, no rerun, and no claim on
// the error beyond each step's own. A record time inside a step is read from the step's interpolant
// (denseRecord, below: BDF2's quadratic through the last three step ends, BE's line), not landed on, so its
// steps are the unrecorded call's to the bit. It says so: diagnostics.promise 'off', currentError and
// voltageError absent (not NaN), and its state carries no error (state.carried.unpromised: a promised call
// from it starts its promise there, as from a solve's state, diagnostics.start 'unpromised'; a lost estimate
// still refuses). Refusals are as ever: Newton's and the model's. An adaptive frame carries the controller's
// next step separately from the last accepted step. A frame starting on a waveform knot restarts its history,
// and a drive jump projects a new start. What its tier holds is measured in test/advance-promise-off.test.js;
// it is worst at the first record time past a knot, where the steps restart with BE and that step's current
// is its mean.
//
// A terminal current is held to more than the norm sees: each held terminal's current is read from the state
// and returned with currentError, advance's own estimate of its error at that time; where that estimate
// exceeds 3·(rtol·max(|I|, Z) + currentAtol + currentResolution), Z the size of the passage through zero the
// current is in (0 outside one), advance reruns the call with steps that follow the current's e-fold time,
// and refuses, naming the current and the estimate, if that does not bring it in. A passage: where the
// current heads for zero as a line, not a decay (its readings at a step moving toward zero, I·İ < 0, with
// I·Ï/İ² under 1/2, the cap's own test: 1 for an exponential decay or growth, ~0 for a line), Z is the
// largest
// I| since that began; through the zero (a sign change of the readings) Z holds for L/|İ_z|, the time the
// current at its rate there takes to sweep that size L; then 0. So near a zero the promise is on the zero's
// timing, within rtol of the passage's own time L/|İ_z|, which no step size enters (a scale from the step's
// own change would shrink with the steps, and set κ at every crossing); a decay, a growth from zero (a
// turn-on moves away from it) and a jump across it open no passage and keep rtol·|I|. The trace and each
// landing say the scale they were judged against (currentScale).
// Why: a current read while it decays through many e-folds is set by a mode the norm can't see (a reverse
// diode just after a step recharges its depletion layer through a drop of ~1e-7 RT), and BDF2 loses z³/3 of a
// decaying mode a step, z = h/τ, which the step control alone lets grow until, many e-folds in, the current
// is percents off. What each part is:
// - the reading (state-current.js): I = F·(Σ gauge·R − λ·[F; …]), λ the step's matrix's left vector at h = 0,
//   the Shockley–Ramo weight; no storage difference over a step, so neither the Gauss rows' repaired residual
//   nor 1/h enters. Both terminals of a two-terminal device read one current to rounding. conduction and
//   displacement are its split (its boxes' storage and supplies, its charge); ledger the last step's
//   storage-difference reading, {current, conduction, displacement, resolution}, which closes the charge
//   ledger over that step exactly. A terminal whose V is an unknown reads its source (the drive's I, or
//   (V_app − V)/R), its split its charge's rate (displacement, by its own Ramo weight) and the rest
//   (conduction; where that weight can't be found, its supplies' rates where they are its conduction alone,
//   else NaN, warned as advance.split-unread, never a placeholder), and also returns voltageError (volts).
//   Where the step's matrix at h = 0 is singular, each row the trajectory solves as a rate is read as one (a
//   conductor's node that stores nothing, a terminal's row with a conductor's folded in, a closed charge
//   cluster's continuity: step-equation.js's reading form), and λ is that matrix's. A terminal that stores
//   nothing (a metal's contact, a port on a conductor) has λ = 0, its current its supplies' rates, and needs
//   no factorization; where every terminal but one is a source (a held current, a source behind R), Kirchhoff
//   gives that one's current, minus their sum, with no state in it beyond theirs, and the reading takes it,
//   exactly, its error theirs, whether it stores anything or not (its Ramo weight would read the carried
//   error's inconsistent part). Where λ still can't be found (a field floating between conductors' faces,
//   whose continuity couples the device's two ends, beside a terminal that weighs: the probe refuses it) that
//   current is still Kirchhoff's, its split NaN (advance.split-unread), and any other is unestimated, by name
//   (diagnostics.currentReading).
// - currentError: the linearized error carried step by step (state.carried, through every call that passes
//   its state on, through a jump by its projection's own map, and through carry() and a drive switched at a
//   call, mapped as the unknowns are: carry.js's rule 6). The numerical states solve the step's rows; the
//   trajectory solves them with BDF2's defect, −c₃·h³·F̈ (BE's (h²/2)·Ḟ): one back-substitution a step with
//   the step's own factor. Measured, not proved: within about 10% of the true error on decays, looser on an
//   error the step's norm doesn't see. After a kink in the drive, where the step is long against a mode the
//   kink sets relaxing, a defect taken from the rates' differences counts the relaxation BE or BDF2 damps as
//   truncation, by orders of magnitude; so the BE step after a breakpoint carries its half steps' Richardson
//   instead, and the first BDF2 step after it a defect whose F̈ is taken inside the step, from its halves'
//   middle (estimateBE and its head).
//   A current with no estimate is never passed silently: an estimate lost (a back-substitution that misses
//   even its own bound, a jump's projection that fails from the perturbed state, a left solve for a Ramo
//   weight that fails at a landing or the end, or a loss carried in) refuses by name under the promise; under
//   fixed steps or 'local', or for a current that can't be read at all, a warning names each terminal and why
//   (advance.estimate-lost, advance.current-unestimated). The carry's solve asks no row for more than the
//   rounding its rhs is formed with, and keeps a refinement within 1e-6 of its own bound
//   (currentPromise.carryBound).
// - currentResolution: how far the reading moves, to first order, under an ulp of every row's gross in the
//   last step's equation (Σ|μ_r|·ε·scale_r, Jᵀμ = ∇I), with what its Newton left. It is where the promise
//   stops: readings of runs whose steps differ scatter within it.
// - the rerun: above twice the scale (a margin for the estimate's own error), the call again from its start
//   with the cap z ≤ f·√(72·ρ)/(E + 8), E the e-folds the current has changed by since the last jump, less as it grows, ρ =
//   rtol + currentAtol/|I| its scale relative to itself (the sum of z²/3 over them stays under 3·ρ·f²),
//   counted only where the current moves as an exponential mode (I·Ï/İ² over 0.5: on its way to a zero, or
//   through one, its e-folds are infinite and the cap would stall at the clock's resolution), f² = (3 − the
//   estimate carried in, in the scale's units)·(E₀ + 8)/24 at most 1; each reading it counts from has the
//   drive's rate in it, a landing's and a jump's re-read too. An estimate carried in over 3× refuses at once:
//   no rerun of this call removes it. Where the capped rerun leaves it over 3×, a second rerun caps every
//   step too, at 0.9·√(1/ratio) of the capped run's largest (the end error going as h²; once more if that
//   still misses, sized from it): an error the norm can't see that isn't one decaying mode's (a resolved
//   axon's clamp step). Then the refusal: diagnostics.rerun says what each run cost. A state from a rerun
//   carries the cap into the next call (state.carried.capped), which goes on down a decay, through a jump too:
//   without it frame after frame would run over and rerun. Carried in, it holds no current whose decay is over
//   by its next reading (a landing, the end): under currentAtol by then at its step's e-fold rate, with as many
//   e-folds again and 8 to spare (overBy). An underflow under the cap says so, and what loosens it. The cap rests on one decaying mode's law; the estimate, not the cap, is what the promise
//   rests on.
// - a terminal whose V is an unknown (a held current's, a source's behind R): its V's carried error,
//   voltageError, against (rtol + atol)·V_T, at the end and at each landing of a trace (the worst is
//   diagnostics.currentPromise.voltage). Above twice that, the call again stepping as at rtol·g, g =
//   0.9·2/ratio (its promise still rtol's); over 3× after it, once more by the new ratio; then the refusal,
//   naming the terminal and the estimate (diagnostics.voltageRerun says what each run cost; a V error carried
//   in over 3× refuses at once). Its error is no decaying mode's that the cap could follow: on an axon's
//   upstroke (a held current, V_m growing on its own) it goes as rtol, a few times rtol·V_T, and the rerun
//   brings it within 2×. It covers the time stepping since the start state (a solve's, a cold start's, or a
//   promise: false call's: diagnostics.start 'unpromised'), not the grid, a start's own error, or Newton's
//   floor in earlier steps. The rerun is adaptive steps under 'global' only: fixed steps and 'local' return
//   the estimate and diagnostics.currentPromise (its ratio) alone. Cost: up to 3 factorizations a call (the
//   readings at the start and the end, the last step's matrix for the resolution; a reading where no terminal
//   stores anything needs none), a jump's projection again where an error is carried into it, and one
//   back-substitution a step; a rerun, where a call ends inside a decay, costs a few times the call.
//
// errorScale says what a stored amount's error is measured against: 'amount' (the default), rtol of the
// amount itself; 'change', rtol of its change over each step (rtol itself, not κ·rtol: summed over the steps
// it is rtol of the amount's change over the run), the norm for a small signal on a large background, which
// 'amount' controls only to rtol of the background (an SRH slab's minority excess). 'change' has a floor: at
// least the step Newton's resolution of the amount, 64·levelTol of it, below which rtol buys nothing. Where
// that floor sets a step's error, diagnostics.changeFloor counts the step: the accuracy there is the floor's,
// not rtol's. 'change' costs several times 'amount'. With either, concentrationAtol, where set, is an
// absolute floor on each amount and its level (above): over a minority population's own it caps the relative
// accuracy, so set it below the concentrations that matter, and above those that only stand in for zero.
//
// Declare drive kinks and interior jumps in breakpoints. For narrower smooth signals supply a maxStep
// resolving the drive. A drive function is sampled at least 32 times a call (each step at most the call's
// span/32), so a feature between two samples can't alias; options.linearDrive says it is linear between its
// breakpoints (the facade's waveforms, their knots the breakpoints), where no sample can miss anything, and
// lifts that cap, as for a drive of numbers (a short frame of a paced sweep would otherwise take 32 steps
// however smooth its drive). One BE step starts the history after an edge.
// At a voltage jump Gauss is projected at fixed independent particle inventories before integrating. The
// impulse is returned separately in state.impulses (C/m², positive into the device). The projection reads
// each Gauss row it keeps as its change from the sample before (each displacement's and store's a stable
// difference, the sample's residual carried, as the stable form above does), and the steps after it take that
// form first (diagnostics.gaussFirst; where the form can't be had, a channel with no finite change, both stay
// absolute). Read absolutely, the projection would repair the sample's residual, a rounding of a box's
// charge, and so move the mode ε alone holds (φ̂ by δ, each level by z·δ, at fixed amounts) by up to
// ε_mach·Δx·ℓ/λ_D² RT whatever the jump's size, past the promise at a tight rtol; differenced, its rounding
// is ε of what the jump changes. That floor is what a state assembled from absolute Gauss rows is known to in
// that mode, so a cold start's, a carry's (onto a new grid, its rows absolute: carry.js) or a solve's state
// is the trajectory's start only to it; the promise covers the stepping from the start, not the start's own
// error (below), and what it carries from there is continuous in it.
// A start no step produced (a solve's state, a cold start's projection, a carry's, a caller's: a state with
// no history) takes that form from its first step too, as a jump does, so what the steps carry from it is
// continuous in it: its Gauss residual is a rounding of the absolute rows that assembled it, and a first step
// on the ordinary rows would repair it, moving that mode by up to the floor above (a cell held at rest,
// nothing driven, would move off its start, and twin starts a rounding apart would part). In the form the
// rest is its start to the bit at every rtol. A state a step produced keeps the mode its history says
// (above), so a chain of calls is still the one call. Where that floor wasn't binding, the form costs only
// the differenced rows' assembly, every step's.
//
// options.record, { every: Δt } or { at: [t, …] } (times on the state's clock, t0 < t ≤ t1; t1 is always the
// last), asks a trace: result.trace = { t, terminals: { name: { V, current, passed } }, total: { name: passed
// over the call }, impulses }, at the call's start and at each time. A refused call returns the trace to
// where it stopped.
// Row 0 is the call's start, always: t0, the state at t0⁺, after a jump's projection where the call starts on
// one: V the new drive's, passed[0] the jump's impulse whole, so a chain of traces draws the jump between the
// last call's end and this row. Its current is the state's reading there (never 0; NaN where the reading
// can't be made), with the carried error's reading as its currentError and no resolution (NaN: no step).
// Under promise: false, a call that continues a stepped state with no jump at t0 takes it from the state
// instead: the current the state holds, its last step's ledger reading, which is the last row of the call
// that returned it, so joined traces agree there and a frame loop pays no factorization for a row it drops. A
// kink in the drive at the joint is then not in row 0 (its C·ΔV̇ shows from the first step on); a start no
// step produced (a solve's, a cold start's, a carry's) or a jump at t0 still reads it, so the jump is drawn
// as it was. It can show roundoff amplified by a metal contact. It isn't judged as a landing: its error is
// the state's, carried in, and a call continuing a carried-in state doesn't refuse at t0 before it steps (the
// end and the landings are judged as ever). record.at records only its times after t0 (t0 is row 0 anyway),
// skipping the rest. A chain of calls therefore repeats each joint's time: the last row of one call (t_k, its
// end, its current read from the left) and the first of the next (t_k⁺, the same state where no jump is
// there, the same reading but for a kink in the drive, whose displacement C·ΔV̇ it shows under the promise).
// To join traces into one curve, drop each later call's row 0, or keep it where the joint jumps (its V or
// current differs): the jump is then drawn as a vertical step, which is what happened. (A difference quotient
// across the joint divides by zero time: that is the jump, not a sample.)
// Each is landed on within the one call, the step that would cross it cut to end there (and one less than two
// steps away reached in two even steps); no breakpoint: the BDF2 history and the step control carry on
// through it, a cut step's successor the step the control had proposed. V is the drive's at a terminal held
// at a voltage, else its unknown; current the state's reading there, refreshed at each landing with its
// carried error (currentError) and resolution (currentResolution), as the end state's, and held to the
// promise as the end is: the worst of the end and the landings is currentPromise's (landing: true where it is
// a landing's), so a landing over it reruns or refuses the call (one factorization a landing, its error ∇I·E
// there, and the step's own last factor for the resolution). Every reading a record asks (a landing's, row
// 0's) is made on a reader of its own, never the steps': the steps read their reader's λ (Milne's charge
// floor, the e-folds), so refreshed at record times they would follow whether the call was recorded. Beyond
// each record time's cut, a recorded call's steps are the unrecorded call's to the bit (test/record.test.js);
// passed the charge it has passed into the device since the call began (C/m²): each step's charge as its time
// formula implies it, h·I under BE (the step's current is its mean) and (h·I + b·ΔQ_prev)/a under BDF2
// (record, below), and each jump's impulse whole; a call that continues another's BDF2 history takes that
// call's last ΔQ from state.history.charge, so passed closes over a chain of calls as over one. A time within
// a few ulps of an interior breakpoint is that breakpoint, reported once, on its left at a jump. Exact
// breakpoints and the call's end each keep their own reading. A positive record.every that cannot advance the
// starting clock is refused. A breakpoint less than half a step before the end or a landing has its reading
// judged as a landing's too, the end or landing keeping its own: the reading after it follows a sliver step,
// whose resolution, counted in the promise's scale, is far coarser than its readings scatter, so a carried
// error could hide in it. A step ending within 4ε·|t| of a breakpoint or the end ends on it (two
// routes to one time part by that), or within a thousandth of the step where that is less, as late on the clock.
//
// The clock. Steps run on the segment's own clock, the time since its origin (t0, or the last breakpoint), which resolves them
// wherever t stands, and a linear drive is read on it. state.time is a double, rounded; a call that stops between two of its
// ticks (its budget's end, a condition met) returns the segment's clock beside it, state.clock, so the next call goes on as one
// call would. What is left to t is what the caller says in it: a to, a breakpoint, a record time are as good as their doubles.
//
// At a held current, where the step underflows with that terminal's V running away one way without slowing
// and solve from the last state finds no steady state, the reason says that its V diverges (a relabelling,
// never a refusal of its own). It names a depleted contact carrier, or a species whose concentration ran
// toward zero at the same site in the transient and the steady ramp.
//
// No-progress stall stop: under adaptive stepping, if a step's solver (Newton or cut balance) rejects at
// least 80 of the last 200 attempts while advancing t by less than 1e-3 of the remaining span t1 − t0w and
// the largest accepted dt in the window's second half is at most 2× the largest in its first half, the step
// size is pinned below a solver ceiling; the call refuses with "stalled at t=…: steps of dt ≈ … s converge,
// dt ≈ … s don't (…)" rather than burning maxAttempts. The thresholds sit between what passing runs show (at
// most about 60 such rejections in a window, and then with their accepted steps growing severalfold) and a
// pinned stall (over 100, its steps not growing).
// When maxAttempts is exhausted after an estimated step, the refusal gives the latest trial's size,
// acceptance, local error ratio, and the quantity with the largest ratio: a startup rejection's ratio no
// longer describes a long transient's progress.
//
// A returned state includes each terminal's current (above: the state's reading, currentError,
// currentResolution and the last step's ledger), and (state.ties, in the face list's order: ties.js
// sharedEntries) each shared face tie's flux or displacement over that step, read from a side's balance with
// the step's storage change, as its terminal currents are (solution() reports them as faces). It owns its
// buffers and one previous sample at most. It is structured-cloneable and can be passed back for BDF2
// history. No state is returned on failure. A call of no duration (by: 0 or to the state's own time)
// initializes and qualifies the state without advancing; with a new drive it returns the state just after the
// jump, t0⁺: the projection at fixed inventories, its impulse whole (state.impulses), its currents the
// state's reading there (no step's ledger or resolution), status 'stepped', and history { gaussFirst: true }
// where the jump took Gauss's stable form, so the next call's steps begin in it as the one call's would; a
// call of no duration from a state in that form, no step behind it, hands it on too. That can surprise: "by:
// 0" changes the state. But a jump is instantaneous, and t0⁺ is the only state a call of no duration with a
// new V can mean; the old one, returned ok with the new V dropped, would be a silent wrong answer. A caller
// who wants the drive changed without its impulse has no such call: the drive at t0 is the call's, and its
// change is a jump.
//
// The facade checks positive by before stepping: the clock must advance, and (t0 + by) − t0 must be within
// 0.1% of by. The cutoff guards the duration a pulse takes, not accuracy, and is rtol's equal at any rtol.
// What rounding does to a state is set by the absolute rounding δT, not by by: just after a jump a bulk drop
// decaying as dV·e^(−t/RC) moves φ by (dV/V_T)·δT/RC, which late on the clock can be hundreds of the
// promise's scales whatever by is. So an accepted call's promise is at the time it reports, the represented
// t0 + by; what 0.1% refuses is a pulse whose length is no longer the one asked (its fluence, a charge it
// passes). Under ~500 ulps the verdict turns on the request's low bits. The refusal points at retime()
// (api.js), which moves a state's clock near zero, its history with it, where a short duration is
// represented. For to and record's explicit times the caller passes absolute numbers, already rounded by
// JavaScript.
// options.until, [{ of: 'V' | 'current', terminal, level, when }] (until.js), ends the call at the first moment a
// condition is met, t1 otherwise: the result's stopped is { V | current: the terminal, at: the level, time,
// timeError? }, or null. The step that meets one is taken over to end there, so the state is a step's, its history and
// its carried error as at any end. What the watching knew goes on with the state (watched, until.js's memory()), so that
// a chain of calls, of frames or to times of its own, stops where one call does.
// Each interval owns its work arrays.
import { excursions } from './excursion.js';
import { told, namedError, named, nodeWords } from './names.js';
import { optionsProblem as unknownOption } from './options.js';
import { atCall, fillControls, carry as carryState } from './carry.js';
import { admissible, outside, overflowReason, cautions } from './conditions.js';
import { ladders } from './ladders.js';
import { addToState } from './kernels/state.js';
import { inversePower } from './border.js';
import { sharedEntries } from './ties.js';
import { evaluate, evaluateState, rememberEvaluation } from './assemble.js';
import { sample, stepNewton } from './step-newton.js';
import { floatingPlateSlots } from './clusters.js';
import { projectStart, conductorLink, chargelessTerminal } from './step-start.js';
import { coldStart } from './start.js';
import { storagePlan } from './storage.js';
import { stepEquation, carriedGaussRows } from './step-equation.js';
import { watcher } from './until.js';
import { stateFacts, conservedTotals } from './facts.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';
import { unscaled } from './unscale.js';
import { solve, chargedAtRest, coldCharge, exhaustedReactant, usedUp } from './steady.js';
import { stability } from './stability.js';
import { stateCurrent } from './state-current.js';
import { energyMeter } from './energy.js';
import { solution } from './readout.js';
import { c0At, c0Given, c0Shaped } from './definition.js';
import { stepSums } from './step-sums.js';
import { spreadOver } from './host.js';
import { VISIBLE, fig, figVolts } from './plain-words.js';
import { fellTowardZero, leastOfMost, ranDown, alike, rampDepletion } from './depletion.js';

// the wall clock, for budgetMs alone (never read without one)
const wallClock = () => globalThis.performance.now();

const OPTIONS = {
  method: 'bdf2', rtol: 1e-3, atol: 1e-7, concentrationAtol: undefined, currentAtol: 1e-10, errorScale: 'amount', errorControl: 'global', errorEstimate: 'milne', promise: true,
  maxStep: Infinity, minStep: 0, maxAttempts: 100000, maxIterations: 24,
  rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8,
};
const RETRY_OPTIONS = Object.keys(OPTIONS).filter((key) => key !== 'maxAttempts');
// A potential held to (rtol + atol) RT until it has moved this many thermal units from where the
// promise began (about 1 V at 298 K), then to (rtol + atol) of its excursion over it (the head).
const EXCURSION = 40;
// The amount check's own floor on each store concentrationAtol doesn't set (set, even to 0, it replaces it),
// mol/m² a box of cross-section, on the amount alone and never on its level. It binds the amount check on
// amounts so small that κ·rtol of them is under it, and hands them to their level's and φ̂'s checks (the
// head).
const AMOUNT_FLOOR = 1e-30;


// chargeNoise's worst terminal (advance's Milne floor, below): over the Gauss and neutrality rows, in row
// order (chargeRows), each row's rounding of its charge, weighted by the terminal's λ where it has a reading
// (lambdaOf(t), else null: every row unweighted). The unweighted sum is the same for every terminal without a
// reading, so it's made once: a sweep of every row per terminal is O(rows × terminals) a step, which a device
// of many ports feels (test/excursion.test.js).
export function chargeWorst(nT, chargeRows, lambdaOf, cs, os, F, a, b) {
  let worst = 0, plain = NaN;
  for (let t = 0; t < nT; t++) {
    const lam = lambdaOf(t);
    if (!lam && !Number.isNaN(plain)) { worst = Math.max(worst, plain); continue; }
    let v = 0;
    for (let q = 0; q < chargeRows.length; q++) {
      const r = chargeRows[q], w = lam ? Math.abs(lam[r]) : 1;
      if (w) v += w * (16 * Number.EPSILON * (a * (cs[r] + os[r]) + 2 * b * os[r]) + 2 * (a + b) * Math.abs(F[r]));
    }
    if (!lam) plain = v;
    worst = Math.max(worst, v);
  }
  return worst;
}
// The Gauss and neutrality rows, in order (chargeWorst's)
export const chargeRowsOf = (L) => Int32Array.from(L.rowKind.flatMap((kind, r) => (kind === 'gauss' || kind === 'neutrality' ? [r] : [])));

// Which columns of state.carried.excursion.most a potential's excursion is the least over (advance's head):
// each terminal whose drive is a voltage, held at it or a source behind a series R (its column measured
// against its terminal's V̂, which tracks the source to I·R and moves with the device through a jump), and the
// ground, last, where none is.
// → Uint8Array(terminals + 1), 1 where it counts.
export function excursionRefs(model) {
  const L = model.layout, kinds = model.drive().terminalKinds ?? [];
  const nT = L.terminalSlot.length, source = (t) => kinds[t] === 'V' || kinds[t] === 'R', none = !L.terminalSlot.some((_, t) => source(t));
  return Uint8Array.from({ length: nT + 1 }, (_, t) => ((t < nT ? source(t) : none) ? 1 : 0));
}

// Each store's absolute floors in mol (per unit of cross-section, planar): { floors, own }. floors:
// concentrationAtol, a number or a map by a bulk species' name, times the store's box (its measure, ∫A dx),
// on a bulk species' amount (amount@g:i) alone. own: the amount check's own floor, AMOUNT_FLOOR a box of
// cross-section, on every store concentrationAtol doesn't set, so a species a map leaves out, every species
// under {}, and every surface store are judged as with no concentrationAtol at all. A surface store (a port's
// or face's surface species, a bulk ion's adsorbed amount, a diffuse layer's excess) is mol/m², and a
// concentration's number read as mol/m² is a conversion length of 1 m: 1 µM would be some 60 monolayers of a
// typical adsorbate's sites, every such coverage unheld. → that, or the reason a map names no bulk species of
// the device.
const BULK_AMOUNT = /^amount@\d+:\d+$/;
function concentrationFloors(model, given) {
  const { spec, layout: L } = model, floors = new Float64Array(L.stores.length), own = new Float64Array(L.stores.length);
  const bulk = new Set(spec.species.map((q) => q.name));
  if (given !== undefined && typeof given !== 'number') {
    const surface = new Set();
    for (const owner of [...(spec.ports ?? []), ...(spec.faces ?? [])]) for (const sf of owner.surface ?? []) surface.add(sf.name);
    const stray = Object.keys(given).filter((n) => !bulk.has(n));
    if (stray.length) {
      const onSurface = stray.filter((n) => surface.has(n));
      return `concentrationAtol names ${stray.map((n) => `'${n}'`).join(', ')}, no bulk species of this device (its bulk species: ${[...bulk].map((n) => `'${n}'`).join(', ')})${onSurface.length ? `: ${onSurface.map((n) => `'${n}'`).join(', ')} ${onSurface.length > 1 ? 'are surface species' : 'is a surface species'}, its amount in mol/m², which a concentration floor (mol/m³) doesn't reach` : ''}`;
    }
  }
  for (const st of L.stores) {
    const name = st.of === 'species' && st.measure > 0 && BULK_AMOUNT.test(st.id) ? spec.species[st.species].name : null;
    const c = name === null || given === undefined ? undefined : typeof given === 'number' ? given : Object.hasOwn(given, name) ? given[name] : undefined;
    if (c === undefined) own[st.index] = AMOUNT_FLOOR * spec.grid.area[st.box];
    else floors[st.index] = c * st.measure;
  }
  return { floors, own };
}

function optionsProblem(o) {
  if (o.method !== 'be' && o.method !== 'bdf2') return `method is 'bdf2' or 'be' (the time formula), got ${JSON.stringify(o.method)}`;
  if (o.errorScale !== 'amount' && o.errorScale !== 'change') return `errorScale is 'amount' or 'change', got ${JSON.stringify(o.errorScale)}`;
  if (o.errorEstimate !== 'halves' && o.errorEstimate !== 'milne') return `errorEstimate is 'halves' or 'milne', got ${JSON.stringify(o.errorEstimate)}`;
  if (o.errorControl !== 'global' && o.errorControl !== 'local') return `errorControl is 'global' or 'local', got ${JSON.stringify(o.errorControl)}`;
  if (o.promise !== true && o.promise !== false) return `promise is true (the default: each current's error carried and held to its promise) or false (1.x's policy: per-step control, the currents from the steps' ledger, no error estimate), got ${JSON.stringify(o.promise)}`;
  if (o.promise === false && o.errorControl !== 'local') return 'promise: false steps under per-step control (errorControl \'local\'); errorControl \'global\' is the promise\'s';
  if (!(Number.isFinite(o.t0) && Number.isFinite(o.t1) && o.t1 >= o.t0 && Number.isFinite(o.t1 - o.t0))) return 't0 and t1 must define a finite forward interval';
  for (const k of ['rtol', 'atol', 'currentAtol', 'minStep', 'rowTol', 'levelTol', 'stepTol', 'balanceTol']) {
    if (!(Number.isFinite(o[k]) && o[k] >= 0)) return `${k} must be finite and nonnegative`;
  }
  // (a concentration, mol/m³, a surface species' mol/m²; or a map of them by species name, checked
  // against the device's names in the call: concentrationFloors)
  const c = o.concentrationAtol, finite = (x) => typeof x === 'number' && Number.isFinite(x) && x >= 0;
  if (!(c === undefined || finite(c) || (c !== null && typeof c === 'object' && !Array.isArray(c) && Object.values(c).every(finite)))) {
    return `concentrationAtol is a bulk concentration floor, finite and nonnegative (mol/m³), or a map of them by bulk species name ({ Cs: 1e-6 }), got ${JSON.stringify(c)}`;
  }
  for (const k of ['step', 'initialStep']) {
    if (o[k] !== undefined && !(Number.isFinite(o[k]) && o[k] > 0)) return `${k} must be finite and positive`;
  }
  if (typeof o.maxStep !== 'number' || !(o.maxStep > 0) || o.minStep > o.maxStep) return 'invalid minStep or maxStep';
  for (const k of ['maxAttempts', 'maxIterations']) {
    if (!(Number.isSafeInteger(o[k]) && o[k] > 0)) return `${k} must be a positive integer`;
  }
  if (o.budgetMs !== undefined && !(typeof o.budgetMs === 'number' && o.budgetMs >= 0)) return `budgetMs is a wall-time budget in ms, a number ≥ 0 (Infinity for none), got ${o.budgetMs}`;
  if (o.linearDrive !== undefined && typeof o.linearDrive !== 'boolean') return `linearDrive is true (a drive function linear between its breakpoints: no step cap to sample it by) or false, got ${JSON.stringify(o.linearDrive)}`;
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
// (A row holding a signed store, a conductor face's charge, reads its capacity, its stores' slopes: the
// amount one thermal unit moves. Its amount is no scale: at zero charge it is ~0, and a first step scaled by
// it would start at the clock's floor.)
function startingStep(L, x, span, skip) {
  let step = span / 128;
  const capacity = new Float64Array(L.n).fill(-1);
  for (const st of L.stores) {
    if (!st.law.signed || st.row < 0 || st.row >= L.n) continue;
    capacity[st.row] = Math.max(capacity[st.row], 0);
    for (let k = 0; k < st.inputs.length; k++) capacity[st.row] += Math.abs(x.ws.slopes[st.offset + k]);
  }
  // (a terminal's row that folds in a conductor's rows reads theirs: the folded face charge is ~0 at rest and
  // no scale)
  L.terminalSlot.forEach((ts, t) => {
    if (ts < 0) return;
    let c = 0, any = false;
    for (const [r, w] of L.terminalFold[t]) if (capacity[r] >= 0) { c += Math.abs(w) * capacity[r]; any = true; }
    if (any) capacity[ts] = c;
  });
  // (and a plate's on a terminal whose V is free: uncharged, its charge is rounding)
  const plate = new Float64Array(L.n);
  for (const st of L.stores) if (st.terminal >= 0 && L.terminalSlot[st.terminal] >= 0) for (let k = 0; k < st.inputs.length; k++) plate[L.terminalSlot[st.terminal]] += Math.abs(x.ws.slopes[st.offset + k]);
  for (let r = 0; r < L.n; r++) {
    if (skip[r]) continue;
    const amount = capacity[r] >= 0 ? capacity[r] : Math.max(Math.abs(x.ws.S[r]), plate[r]), response = x.ws.rowJ[r];
    if (amount > 0 && response > 0) step = Math.min(step, 0.25 * (amount / response));
  }
  return step;
}

function bdf2Ratio(h, last, end, time) {
  const uncertainty = 8 * Number.EPSILON * (Math.abs(end) + Math.abs(time) + Math.abs(time - last));
  // Keep the slack below the zero-stability bound even close to clock resolution.
  return h <= 2 * last + Math.min(uncertainty, last / 8);
}

// The distance to the next binary64 timestamp on the clock, used in refusals.
export function clockResolution(time) {
  if (time === 0) return Number.MIN_VALUE;
  const bits = new DataView(new ArrayBuffer(8));
  bits.setFloat64(0, time);
  bits.setBigUint64(0, bits.getBigUint64(0) + (time > 0 ? 1n : -1n));
  return bits.getFloat64(0) - time;
}

// Where the last call stopped between two of the clock's ticks, its segment's own clock: state.clock, { reads, origin, since },
// the run's time being origin + since exactly and state.time, what it reads, that time rounded. Null where there is none, where
// the time was since written by hand, or where the call ends within what the tick leaves out.
export function ownClock(state, t0, t1) {
  const c = state?.clock;
  return c && c.reads === t0 && Number.isFinite(c.origin) && Number.isFinite(c.since) && (t1 === t0 || c.since < t1 - c.origin) ? c : null;
}

// The facade still knows the requested duration. The integrator below takes absolute times.
export function clockSpanProblem(t0, t1, by) {
  if (!(by > 0 && Number.isFinite(t0) && Number.isFinite(t1))) return null;
  const span = t1 - t0, relative = Math.abs(span - by) / by;
  if (relative <= 1e-3 && span > 0) return null;
  return `by: requested ${by} s at t=${t0} s, which rounds to ${span} s (${(100 * relative).toPrecision(3)}% duration error, clock resolution ${clockResolution(t0)} s). Past 0.1% the pulse is no longer the length asked (the cutoff guards a duration; a call's accuracy is promised at the time it reports either way). Use a larger by or a representable to; or, to keep a fast pulse's length, move the state's clock near zero with retime(r, 0), which shifts its history with it, shift its waveforms and record times by the same amount (the kit's shift(wave, -r.time)), and track the absolute time separately`;
}

// The times options.record asks a trace at: { every: Δt } (t0 + kΔt for k = 1, 2, … to t1, t1 itself where
// the last falls within rounding of it) or { at: [t, …] } (those in (t0, t1], sorted, each once; the rest
// skipped, so a page passes its whole grid every frame; inside the span, each time as given). A time within
// the clock's rounding of a landing is that landing: of t1, on either side, t1; of t0, t0's row 0; of an
// interior breakpoint, the breakpoint (on its left); of an earlier record time, that time. A grid point a rounding past to
// is to: refused, it would fail the frame, and skipped, it would come back in the next frame as a landing
// ulps after its start; one a rounding before to, a row of its own, is a dt of ulps in a differenced trace.
// → null (no trace), the times, or a reason. (A cap of 1e7 times: each holds a sample per terminal.)
function recordTimes(record, t0, t1, after) {
  if (record === undefined) return null;
  if (record === null || typeof record !== 'object' || Array.isArray(record)) return 'record must be { every: Δt } or { at: [t, …] } (times on the state\'s clock, s)';
  // (and probe, a function of a landing's state returning a list of numbers: the facade's record.probes)
  if (record.probe !== undefined && typeof record.probe !== 'function') return 'record.probe is a function of a state, returning the probes\' readings';
  const keys = Object.keys(record).filter((k) => k !== 'probe');
  if (keys.length !== 1 || !['every', 'at'].includes(keys[0])) return `record takes one of every (a spacing, s) or at (a list of times, s), got ${keys.map((k) => JSON.stringify(k)).join(', ') || 'nothing'}`;
  // The clock's rounding at t: 64ε·|t|, where two routes to one time part (600 × 0.01 s against 12/2 s, a
  // frame's summed to = t + by against a grid's k·Δt: tens of ulps), but never past 1e-9 of the span, which
  // at a late clock is ulps the steps resolve (at t = 1e6 s an ulp is 1.2e-10 s, and a call stepped by single
  // ulps lands on each); from t0 = 0 none, where a first step can end at femtoseconds.
  const cap = 1e-9 * (t1 - t0), near = (t) => Math.min(64 * Number.EPSILON * Math.abs(t), cap);
  let times;
  if (record.every !== undefined) {
    const dt = record.every;
    if (!(typeof dt === 'number' && Number.isFinite(dt) && dt > 0)) return `record.every must be a positive spacing in s, got ${dt}`;
    if (t1 > t0 && t0 + dt === t0) return `record.every: ${dt} s at t=${t0} s cannot advance the clock (clock resolution ${clockResolution(t0)} s). Use a larger spacing, or move the state's clock near zero (retime(state, 0)) and record there`;
    // Count at the clock's resolution, without bringing in extra grid points when Δt is small ((t1 − t0)/Δt
    // can come to 9.99999999 where 10 is meant, and drop the last point).
    const clock = 64 * Number.EPSILON * Math.max(Math.abs(t0), Math.abs(t1));
    const n = Math.floor((t1 - t0 + Math.min(clock, dt / 2)) / dt + 1e-9);
    if (n > 1e7) return `record.every: ${n} times from t0 to t1 (at most 1e7)`;
    times = [];
    for (let k = 1; k <= n; k++) {
      const t = t0 + k * dt;
      const last = Math.abs(t - t1) <= Math.min(dt / 2, clock + 4 * Number.EPSILON * Math.abs(t1) * k);
      times.push(t > t1 || last ? t1 : t);
    }
  } else {
    if (!(Array.isArray(record.at) || ArrayBuffer.isView(record.at))) return 'record.at must be a list of times (s, on the state\'s clock)';
    if (record.at.length > 1e7) return `record.at: ${record.at.length} times (at most 1e7)`;
    times = [];
    for (const t of record.at) {
      if (!(typeof t === 'number' && Number.isFinite(t))) return `record.at: each time is a finite number (s, on the state's clock), got ${t}`;
      if (Math.abs(t - t1) <= near(t1)) times.push(t1);
      else if (t > t0 + near(t0) && t < t1) times.push(t);
    }
  }
  // Land near an interior breakpoint on its left (two routes to one time, 600 × 0.01 s and 12/2 s, can differ
  // in the last bit, and the sliver step between them would underflow). Keep the nearest one if their
  // rounding neighborhoods overlap, and keep the call's end even if it is close to an earlier breakpoint.
  // (64ε·|t|, but no more than 1e-6 of the span, late on the clock a row's own distance from a knot; and a tick at
  // least: at a jump, a time an ulp after it would read the far side, so even where the steps resolve ulps a
  // request there is the jump's left)
  const onto = (e) => Math.max(clockResolution(Math.abs(e)), Math.min(64 * Number.EPSILON * Math.abs(e), 1e-6 * (t1 - t0)));
  for (let k = 0; k < times.length; k++) {
    const t = times[k];
    if (t === t1) continue;
    let nearest = t, distance = Infinity;
    const round = 128 * Number.EPSILON * Math.abs(t);
    for (let e = after(Math.max(t0, t - round)); e <= t + round; e = after(e)) {
      const d = Math.abs(t - e);
      if (d < distance && d <= onto(e)) { nearest = e; distance = d; }
    }
    times[k] = nearest;
  }
  times.push(t1);
  const sorted = [...new Set(times)].sort((a, b) => a - b), kept = [];
  for (const t of sorted) {
    if (kept.length && t - kept.at(-1) <= near(t)) { if (t === t1) kept[kept.length - 1] = t1; }
    else kept.push(t);
  }
  return kept;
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
// (where the c0 written has a shape, a step or a profile, a steady solve would mix it away: no start for
// this call. What starts a sharp step more gently is said instead: spread over a few cells, or coarser
// cells under it)
const C0_HINT = ' (the start is the c0 written, and a steady solve isn\'t it: solve() keeps each sealed stretch\'s total, not the shape c0 gives it, so a closed cell comes out mixed. Where the first steps stall beside a sharp step in c0, spread the step over a few cells as a c0 table, or give the grid coarser cells there, a larger hmin: either starts more gently)';
const COLD_STEPS = 100;
// What a jump's projection may take, where the caller names no maxIterations: a current let go from far past its reaction's exchange current, a battery's at its
// limit, brings an overpotential of 80 RT down an exponential, 1/α RT an iteration.
const JUMP_ITERATIONS = 120;
// each terminal whose V is an unknown at the voltage the c0 written gives it with no current (Map terminal → V̂), or null
// where the start's chain finds none
function seedVoltages(model, controls) {
  let start;
  try { start = coldStart(model, model.driveSample(controls), { seeds: true }); } catch (error) { if (error.name !== 'StartError') throw error; return null; }
  return start.floated ? new Map(Array.from(model.layout.terminalSlot).flatMap((ts, t) => (ts >= 0 ? [[t, start.u[ts] + start.uLo[ts]]] : []))) : null;
}
const JUMP_HINT = ' (a jump is projected in one solve: ramp the drive over a short time instead, or raise maxIterations)';
// (in place of the jump's and the cold start's hints, where the definition's warning says why a held current
// finds no voltage: a host's mu0 far above its OCV curve, its reaction's exchange rate a vanishing fraction
// of k0's, where ramping changes nothing)
const hostHint = (model) => {
  const w = (model.spec.warnings ?? []).find((x) => x.code === 'definition.host-mu0');
  return w ? ` (likely not the step: ${w.where}'s mu0 sits ${(-w.zeta * model.VT).toPrecision(3)} V above its ocv curve, so a reaction making ${w.species} has an exchange rate about e^${(w.zeta / 2).toFixed(1)} (at α = ½) of what it would have with mu0 on the curve, and passes almost no current, and a held current asks a voltage far past the curve: give mu0 near μ on the curve, mu0: ${Math.round(model.spec.materials.find((m) => m.name === w.material).mu0[model.spec.speciesIndex.get(w.species)] + w.zeta * model.spec.RT)} (the warning definition.host-mu0))` : '';
};

// (its refusals, warnings and throws in the definition's names: names.js)
// A carried rest check's outcome (state.history.wobble.checked, restCheck in advance): where it was
// made, how far the state has moved since, and when it is due again (need, or cut: a budget's)
function checkedValid(c) {
  const fin = (x) => typeof x === 'number' && Number.isFinite(x);
  if (!(c && typeof c === 'object' && fin(c.at) && fin(c.drift) && c.drift >= 0 && c.found && typeof c.found === 'object')) return false;
  if (c.cut === true ? !(fin(c.had) && c.had >= 0) : !(fin(c.need) && c.need >= 0)) return false;
  const w = c.warning;
  return w === undefined || (w && fin(w.growth) && w.growth > 0 && (w.period === null || fin(w.period)) && fin(w.off) && fin(w.at));
}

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
    // (a switch named at the call says what its carry said, but carry.restart: the call's own restart)
    // (a drive in time can light a source it starts dark: the model as lit, whose laws hold either way)
    // (what the call before watched goes with a drive's switch too)
    const from = state?.watched && at.state !== state ? { ...at.state, watched: state.watched } : at.state;
    const r = advanceRun(typeof drive === 'function' ? at.model.whole ?? at.model : at.model, from, d, options);
    if (at.warnings?.length && r.ok) r.warnings = [...at.warnings, ...(r.warnings ?? [])];
    return told(at.model?.spec, r);
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

// One call's integration (advanceRun, below, may run it several times). control: { cap, tighten, tolerance }
// (the e-fold step cap on, its factor's extra tightening, the step control's rtol as a fraction of
// the promise's). Its step equation leases the model's
// symbolic part (step-equation.js), released however the attempt returns, so a rerun reuses it.
function attempt(model, state, drive, options, control) {
  const leases = [];
  try {
    return attemptRun(model, state, drive, options, control, leases);
  } finally {
    for (const eqn of leases) eqn.release();
  }
}
function attemptRun(model, state, drive, options, control, leases) {
  const opts = { ...OPTIONS, t0: state?.time ?? 0, ...options };
  const { t0, t1, method } = opts, fixed = opts.step !== undefined;
  // promise: false (per-step control, the head): no carried error, no state reading at the start, a jump or a
  // landing, the currents from the steps' ledger, and no currentError or voltageError in the result
  const promised = opts.promise !== false;
  const diagnostics = {
    accepted: 0, rejected: 0, be: 0, bdf2: 0, iterations: 0, factorizations: 0, conservationError: 0,
    lastError: null, lastTime: t0, lastRejection: null, ratioFallbacks: 0, maxFallbackRatio: 0,
  };
  // (the solves a call takes after its steps, a runaway's limit, a rest check's state and a divergence's
  // diagnosis, take what's left of a finite budget: a frame's promise holds past the steps too. Nothing
  // left, none starts; a solve cut short says so where its finding would have gone)
  const budgetLeft = () => (control.budget ? Math.max(0, control.budget.ms - (wallClock() - control.budget.start)) : Infinity);
  const budgeted = () => (control.budget ? { budgetMs: budgetLeft(), budgetStrict: true } : undefined);
  const spentWords = () => `the call's budget (budgetMs ${control.budget.ms}) was spent first`;
  let time = t0; // (how far the run has got: a refusal's facts read it, before the first step too)
  // (a refused call returns the trace it recorded before its refusal, its points to where it stopped)
  let partial = () => null;
  // (fault: the refusal's facts by index, for a page's words: refusals.js)
  const fail = (reason, fault) => { const trace = partial(); return { ok: false, reason, ...(fault && { fault: { time: fault.kind === 'start' ? t0 : time, to: t1, went: t1 > t0 ? (time - t0) / (t1 - t0) : 0, ...fault } }), diagnostics, ...(trace && { trace }) }; };
  // (a null start that fails in its steps: its first instants are the cold guess relaxing, often far faster
  // than the device, or the rest state stepped to its held current; a solve at the drive starts it there
  // instead. Not where V diverges: that names its cause, and there's no steady state at the drive.)
  const cold = !state, shaped = cold && c0Shaped(model.spec);
  // (a failing step far below a blocking floating gate's window charging time: step-equation.js gateNote)
  const gateHint = (reason) => {
    const note = /^(stalled at|step size underflows|half step underflows)/.test(reason) && eqn?.gateNote?.();
    if (!note || !(lastTried < note.tau)) return '';
    const names = note.names.map((name) => `'${name}'`).join(' and ');
    return ` (the floating gate ${names} has no reaction and floats over a strictly neutral window, whose charging time C/g is ${note.tau.toPrecision(2)} s here: a step far shorter sets its voltage only through h × the window's ionic current, and loses it. Advance by longer, so the steps start longer)`;
  };
  // (in an opening that read no better shorter, its account leads, and what stopped it follows: openingSaid)
  // (the hint only while the run is in its first steps, fewer than COLD_STEPS accepted: a relaxation the
  // steps follow over twenty decades of time at about 1.6× a step. Later the cause is elsewhere, and
  // solve()'s state would be the run's end, not its start)
  // (a raw failure of the steps, whichever way it shows, goes first through the held current's diagnosis,
  // underflow below: past Sand's τ the same exhaustion can surface as an underflow, a stall or a spent
  // budget, and the diagnosis names the reactant behind each. The host's full surface says its own physics,
  // and is left as it is)
  const RAW = /^(stalled at|step size underflows|half step underflows|step budget exhausted|the step ending at)/;
  // (how: what stopped the steps, 'lost' (they no longer converge) or 'attempts'; the held current's account,
  // where its state shows one, goes before it)
  const stepFail = (reason0, how = { kind: 'lost' }) => { const reason = RAW.test(reason0) ? underflow(reason0, /^(step size|half step) underflows/.test(reason0) ? 'underflowed' : 'failed') : reason0, held = how.kind === 'lost' ? heldFault() : null; return fail(`${((said) => (said ? `${said} (where it stopped: ${reason})` : reason))(openingSaid())}${gateHint(reason)}${cold && diagnostics.accepted < COLD_STEPS && !/ V diverges under its held current/.test(reason) ? (shaped ? C0_HINT : STEPS_HINT[diagnostics.start === 'rest' ? 'rest' : 'cold']) : ''}${aside(held)}`, held ?? { ...how, ...(cold && diagnostics.accepted < COLD_STEPS && { cold, shaped }), ...(state?.status === 'carried' && { carried: true }) }); };
  // (under a rerun's e-fold cap, an underflow says the cap set the steps, and what the caller can change)
  const underflowFail = (reason, how) => stepFail(`${reason}${cappedLast ? ' (the steps were set by the rerun\'s e-fold cap, which follows each current\'s scale rtol·|I| + currentAtol: a larger currentAtol, or rtol, loosens it)' : ''}${jumpHint(time)}`, how);
  const invalid = optionsProblem(opts);
  if (invalid) return fail(invalid);
  const L = model.layout;
  if (state && (state.modelKey !== model.key || !validPair(state, L.n))) return fail('the starting state does not match this model');
  if (state?.time !== undefined && state.time !== t0) return fail('t0 does not match the starting state’s time');
  const own = ownClock(state, t0, t1);
  const asked = opts.breakpoints, listed = typeof asked?.after !== 'function';
  if (asked !== undefined && listed && (!Array.isArray(asked) || !asked.every(Number.isFinite))) {
    return fail('breakpoints must be an array of finite times');
  }
  // (the breakpoints: whether t0 is one, and the first after a time, Infinity past the last. A list, or { start, after }, from
  // which each is asked as the steps come to it: a fast wave has millions before a far to)
  const edges = listed ? [...new Set(asked ?? [])].filter((t) => t >= t0 && t <= t1).sort((a, b) => a - b) : [];
  // (none for a state between two ticks: its history is of this side of a knot the clock reads there)
  let onStart = !own && (listed ? edges[0] === t0 : asked.start === true);
  const after = listed ? (t) => edges.find((e) => e > t) ?? Infinity : (t) => { const e = asked.after(t); return e < t1 ? e : Infinity; };
  // the times a trace lands on (recordTimes): each step ending past the next is cut to end on it
  const recorded = recordTimes(opts.record, t0, t1, after);
  if (typeof recorded === 'string') return fail(recorded);
  // a null start where a terminal holds a current or drives through a resistance: the device at rest, those
  // terminals open (I = 0; a source's behind R solved on the variant that holds its terminal at a current,
  // and carried back, carry.js rule 5, its source at the V it rests at); but where the definition writes a
  // region's c0 (a number or a profile: the composition the user means), the null state is its seeds,
  // projected as at a held voltage, with each terminal whose V is an unknown pinned at its V at rest
  // (diagnostics.start: 'seeds'). Either way the drive at t0 then steps on as a jump, and a terminal behind R
  // keeps its charge across it: a plate starts as c0 left it, uncharged, its V the one it rests at, and
  // charges through R from there. (Not the cold guess projected: its V is wherever the floating pass puts it,
  // far from where it rests, and only a vanishing charge can pass R in the first instants. Not the steady
  // state behind R either: that is the source's V for a plate no steady current passes, and the RC curve
  // would start charged.)
  const kinds = model.drive().terminalKinds ?? [];
  const prepared = model.spec.regions.some(c0Given);
  let pins = null;
  if (!state && kinds.some((k) => k === 'I' || k === 'R')) {
    let c0;
    try {
      c0 = typeof drive === 'function' ? drive(t0, 'right') : drive;
    } catch (error) {
      return fail(`the drive at t0: ${error.message}`);
    }
    // (with a c0 written, a terminal behind R that stores nothing, chargelessTerminal, keeps its source in
    // the rest: it has no charge for c0 to leave, its V is algebraic, set at once by its current's balance,
    // and the rest's V, on its load line, is the guess the projection solves it from at the seeds)
    const stores = (k) => kinds[k] === 'I' || (kinds[k] === 'R' && !(prepared && chargelessTerminal(model, k)));
    const opened = model.terminals.filter((_, k) => stores(k)).map((t) => t.name);
    const without = (o) => (o ? Object.fromEntries(Object.entries(o).filter(([name]) => !opened.includes(name))) : o);
    const open = { ...c0, V: without(c0?.V), R: without(c0?.R), I: { ...(c0?.I ?? {}), ...Object.fromEntries(opened.map((name) => [name, 0])) } };
    for (const key of ['V', 'R']) if (!open[key] || !Object.keys(open[key]).length) delete open[key];
    const behindR = opened.some((name) => kinds[model.terminals.findIndex((t) => t.name === name)] === 'R');
    const rest0 = solve(model, null, open);
    // (behind R, the rest is the open variant's: carried back onto this model, its sources at the V it rests at)
    const rest = rest0.ok && behindR ? ((c) => (c.ok ? { ...rest0, state: c.state } : { ok: false, reason: c.reason }))(carryState(model, rest0.state)) : rest0;
    // (a rest that isn't found, with a c0 written, may be no rest at all: a little glucose an enzyme eats to the last
    // molecule has no level when it is gone. The run needs only the voltage each open terminal has on the c0 written,
    // and where the levels there give one (a couple's, at zero affinity: start.js floatingVoltages) that is its pin)
    const atSeeds = !rest.ok && prepared && rest.fault?.kind !== 'charging' ? seedVoltages(model, c0) : null;
    if (!rest.ok && !atSeeds) return fail(`a null start ${prepared ? 'from the c0 written pins each terminal driven by a current or through a resistance at its V at rest' : `${kinds.includes('I') ? 'at a held current' : ''}${kinds.includes('I') && behindR ? ' or ' : ''}${behindR ? 'behind a resistance' : ''}, with no c0 written, is the device at rest`} (${behindR ? 'each such terminal open' : 'a held current\'s terminal open'}, I = 0), and its steady solve refused: ${rest.reason}${behindR ? ' (a start of your own instead: a state held at a voltage, solve({ V: … }), whose charge is the one that voltage puts on it, then advance behind R from it)' : ''}`, { kind: 'rest', inner: rest.fault });
    if (prepared) {
      // (pinned, not left at the cold guess's V: that would put a charge on the plate that relaxes at the
      // Debye time, which on a salt cell at ε 78 neither the projection nor the first steps converge on. A
      // terminal that stores nothing takes its pin as the projection's guess alone, its V solved from its
      // current's balance at the seeds: step-start.js)
      pins = atSeeds ?? new Map(Array.from(model.layout.terminalSlot).flatMap((ts, t) => (ts >= 0 ? [[t, rest.state.u[ts] + rest.state.uLo[ts]]] : [])));
      diagnostics.start = 'seeds';
    } else {
      state = { ...rest.state, time: t0 };
      diagnostics.start = 'rest';
    }
  }
  // A carried voltage can have a thermal sample that does not round-trip through volts.
  // Retain it for the exact displayed value, including subsequent samples of a hold or waveform.
  const roundedVoltages = [];
  if (state?.driveSample instanceof Float64Array) {
    for (const [k, terminal] of model.terminals.entries()) {
      const scaled = state.driveSample[k];
      if (terminal.drive !== 'V' || !Number.isFinite(scaled) || (scaled * model.VT) / model.VT === scaled) continue;
      const volts = unscaled(scaled, model.VT);
      if (volts / model.VT !== scaled) roundedVoltages.push({ k, terminal, volts, scaled });
    }
  }
  const sampleDrive = (V, time, side) => setDrive(V, typeof drive === 'function' ? drive(time, side) : drive);
  // each sample of the drive: a held voltage's V̂, a source's behind its resistance, a held current's
  // I/F (model.driveSample)
  function setDrive(V, controls) {
    if (!controls || typeof controls !== 'object') throw new RangeError('advance: each drive sample must be a control object');
    model.drive(controls);
    V.set(model.driveSample(controls));
    for (const { k, terminal, volts, scaled } of roundedVoltages) {
      if ((controls.V?.[terminal.name] ?? terminal.V) === volts) V[k] = scaled;
    }
  }
  // A start lo past t0 (own): the drive there, on the line it follows from t0, into nextV; and whether the state's own sample is on
  // that line, to the rounding of the waves' largest values (breakpoints.most) and, under promise: false, to the 1e-9 its
  // breakpoints leave a point out for.
  function onLine(lo) {
    const edge = Math.min(after(t0), t1);
    if (!(edge > t0)) return false;
    const far = new Float64Array(L.drives), most = new Float64Array(L.drives);
    if (asked?.most) setDrive(most, asked.most);
    sampleDrive(far, edge, 'left');
    let on = true;
    for (let k = 0; k < far.length; k++) {
      const rise = far[k] - nextV[k], size = Math.max(Math.abs(old.V[k]), Math.abs(nextV[k]), Math.abs(far[k]), Math.abs(most[k]));
      nextV[k] += rise * (lo / (edge - t0));
      on &&= Math.abs(old.V[k] - nextV[k]) <= 8 * Number.EPSILON * size + (opts.promise === false ? 1e-9 * Math.abs(rise) : 0);
    }
    return on;
  }
  // Whether the drive, linear between its knots, leaves t0 as the state's last step (h, from V) came to it: every
  // entry's slope the same, to 1e-9 of it and the rounding of V over h.
  function straightThrough(V, h) {
    const d = (Math.min(after(t0), t1) - t0) / 2, at = new Float64Array(L.drives);
    if (!(d > 0)) return false;
    sampleDrive(at, t0 + d, 'right');
    return at.every((v, k) => {
      const came = (nextV[k] - V[k]) / h, goes = (v - nextV[k]) / d;
      return Math.abs(goes - came) <= 1e-9 * Math.max(Math.abs(goes), Math.abs(came)) + (8 * Number.EPSILON * Math.max(Math.abs(nextV[k]), Math.abs(v))) / Math.min(h, d);
    });
  }
  // Where a drive function jumps: sampled at t, t ± δ and t ± 2δ (δ ~1e-9 of the span, at least the clock's
  // resolution), a change across the first δ beyond 1e-9 of the values and 1e3 times the next δ's is a jump,
  // not a slope. At a breakpoint the function must say which side it gives ('left' before a jump, 'right'
  // after); one that ignores its second argument gives the same value on both, and the steps would take the
  // jump for a transient until the step budget ran out. Refused at the start, naming it; and an underflow
  // near an undeclared jump says to declare it. (δ stays within a quarter of room, the way to the next
  // breakpoint, so the probes don't cross a knot, where a ramp shorter than 2δ would read as a jump. Its two
  // differences are compared per the probes' own spacings, which round at a resolution's δ.)
  const probeV = new Float64Array(L.drives), probeW = new Float64Array(probeV.length), probeX = new Float64Array(probeV.length);
  function jumpsAt(t, dir, side, room = Infinity) {
    if (typeof drive !== 'function') return false;
    const d = dir * Math.min(Math.max(1e-9 * (t1 - t0), 64 * Number.EPSILON * Math.abs(t)), room / 4);
    const tw = t + d, tx = t + 2 * d, w1 = Math.abs(tw - t), w2 = Math.abs(tx - tw);
    if (!(w1 > 0 && w2 > 0)) return false;
    setDrive(probeV, drive(t, side)); setDrive(probeW, drive(tw, side)); setDrive(probeX, drive(tx, side));
    for (let k = 0; k < probeV.length; k++) {
      const d1 = Math.abs(probeW[k] - probeV[k]), d2 = Math.abs(probeX[k] - probeW[k]), size = Math.max(Math.abs(probeV[k]), Math.abs(probeW[k]), Math.abs(probeX[k]));
      if (d1 > 1e-9 * size && d1 * w2 > 1e3 * d2 * w1) return true;
    }
    return false;
  }
  const jumpHint = (t) => {
    try {
      return typeof drive === 'function' && !(onStart && t - t0 <= 1e-6 * (t1 - t0)) && !(after(t - 1e-6 * (t1 - t0)) <= t + 1e-6 * (t1 - t0)) && (jumpsAt(t, 1, 'right') || jumpsAt(t, -1, 'left'))
        ? ` (the drive jumps at t=${t}: a jump is declared in breakpoints, and the drive gives its two sides there by side)` : '';
    } catch { return ''; }
  };

  let old = sample(model), older = sample(model), candidate = sample(model);
  const middle = fixed ? null : sample(model), fine = fixed ? null : sample(model);
  const nT = model.terminals.length, nextV = new Float64Array(L.drives), coarseI = new Float64Array(nT);
  const coarseD = new Float64Array(nT), coarseSupply = new Float64Array(nT);
  const coarseTies = new Float64Array(sharedEntries(L).length);
  // (the last accepted step's ties, at the step's start for the next: a probe of a tie's flux read inside a
  // step, denseRecord; carried in from a stepped state this call's BDF2 history continues)
  const tiesBefore = new Float64Array(coarseTies.length);
  let tiesBeforeOk = false;
  const impulses = [];
  const stepRtol = opts.rtol * (control.tolerance ?? 1), kappa = opts.errorControl === 'global' ? Math.sqrt(stepRtol) : 1;
  // Newton's floor (step-newton.js), in a step and in a projection: where Newton would exceed maxIterations, a
  // correction that stalled with its rows passing is accepted within a hundredth of the step's own tolerance on a
  // potential, κ(atol + rtol) thermal units, and never over 1e-6. (A jump meets it as a step does: in a strictly
  // neutral axon cut into regions the face's φ̂ rounds at 2e-9 RT, over stepTol, however the projection is solved)
  const newtonFloor = Math.min(1e-6, 1e-2 * kappa * (opts.atol + stepRtol));
  const project = stepNewton(model, opts, diagnostics), projectFloored = (equation, x) => project(equation, x, newtonFloor, options?.maxIterations === undefined ? JUMP_ITERATIONS : undefined);
  // (the first-form mode, preferAnchor (solveStep, below), comes in with the state's history: a chain of
  // calls re-entering on the ordinary rows would take them to their rounding before each call's first stall)
  let cutNewton, preferIslands = false, preferAnchor = state?.history?.gaussFirst === true, anchorMissed = false;
  let changes, eqn, energy, dtLast = 0, lastStep = 0, switched = false, relit = false, lastTried = Infinity;
  let open = null, opening = null; // (the opening, and the last one's once a step was accepted below where it began: openingNext, below)
  let coarseFloor = 0, coarseNoise = 0, currentResolution = 0;
  // The last accepted step's ledger, kept where an attempt that may be turned back would write over it, and put back where the call ends on that step.
  const ledgerKept = [coarseI, coarseD, coarseSupply, coarseTies].map((v) => [v, new Float64Array(v.length)]);
  let resolutionKept = 0;
  function lastLedger(keep) {
    for (const [v, kept] of ledgerKept) if (keep) kept.set(v); else v.set(kept);
    if (keep) resolutionKept = currentResolution; else currentResolution = resolutionKept;
  }
  // Each carried Gauss row's allowance (state.gaussAllowance, per row, 0 elsewhere): the largest floor,
  // rowTol·gross + levelTol·sensitivity, the row has had at a state of this trajectory since its residual was
  // last set absolutely. A step carries that residual unrepaired (step-equation.js, its head), so it is a
  // rounding of the row where it was set, not where the state is now. Held to the floor at the state itself,
  // a row whose terms pass through zero (an interface at its point of zero charge, its gross falling by
  // orders of magnitude) would refuse, as algebraically inconsistent, a state the call before returned ok.
  // The allowance grows at every accepted state (and the start's, and a jump's projection), and the state a
  // call returns is qualified against it before it is returned, so a state advance returns ok is one advance
  // accepts; a residual past it is a drift the steps made, named in the call that made it. A state without
  // one (a solve's, a cold start's) brings none; a carry's brings its own (carry.js allowanceOf). A row a projection took out of its equations, a
  // closed cluster's, has the residual the cluster's other rows leave it, which its own floor doesn't know
  // of: within their rounding (implied, step-start.js), what it came out with is its allowance too.
  // test/advance-carried-gauss.test.js
  const carried = new Uint8Array(L.n);
  for (const r of carriedGaussRows(model)) carried[r] = 1;
  const allowance = new Float64Array(L.n), implied = new Float64Array(L.n);
  function allow(ws, projected = false) {
    for (let r = 0; r < L.n; r++) {
      if (!carried[r]) continue;
      const floor = opts.rowTol * ws.scale[r] + opts.levelTol * ws.rowJ[r], left = Math.abs(ws.F[r]);
      allowance[r] = Math.max(allowance[r], projected && left <= implied[r] ? left + floor : floor);
    }
  }
  function qualify(point) {
    // (a state a call just returned is remembered evaluated: rememberEvaluation, at the end below)
    evaluateState(model, point.u, point.uLo, point.V, point.ws);
    const { ws } = point;
    if (!ws.F.every(Number.isFinite) || !ws.amount.every(Number.isFinite) ||
      !ws.rate.every(Number.isFinite)) return overflowReason(model, point.u, point.uLo, point.V, 'overflows a rate or an amount');
    const inadmissible = admissible(model, point.u, point.uLo, point.V); // (a diffuse layer's mesh condition: conditions.js)
    if (inadmissible) return inadmissible;
    for (let r = 0; r < L.n; r++) {
      if (L.rowKind[r] !== 'balance' && L.rowKind[r] !== 'terminal' && L.rowKind[r] !== 'state' && Math.abs(ws.F[r]) >
        Math.max(opts.rowTol * ws.scale[r] + opts.levelTol * ws.rowJ[r], allowance[r]) + Number.MIN_VALUE) {
        return `is algebraically inconsistent at ${L.keys[r]}`;
      }
    }
    return null;
  }
  try {
    for (const [i, e] of edges.entries()) {
      const right = e < t1 && jumpsAt(e, 1, 'right', (edges[i + 1] ?? t1) - e), left = e > t0 && jumpsAt(e, -1, 'left', e - (i > 0 ? edges[i - 1] : t0));
      if (right || left) {
        return fail(`the drive jumps ${right ? 'just after' : 'just before'} its breakpoint at t=${e} without saying so by side: drive(t, side) at a breakpoint gives the value before a jump for 'left' and after it for 'right', and ${right ? `its 'right' value at t=${e} is not the one just after` : `its 'left' value at t=${e} is not the one just before`} (write it (t, side) => …, side 'right' taking the jump's new value at t; read without its side, the jump falls inside a step, which takes it for a transient, at thousands of rejected steps)`);
      }
    }
    sampleDrive(nextV, t0, 'right');
    if (!state) {
      old.V.set(nextV);
      // (failed, once more from where the ions that cross between compartments put each one's φ̂: start.js 3a′)
      // (and last, the first start again, let converge at its rows' rounding as a step may)
      let reason = projectStart(model, old, project, undefined, undefined, pins, null, false, implied);
      if (reason && !projectStart(model, old, project, undefined, undefined, pins, null, false, implied.fill(0), null, true)) reason = null;
      if (reason?.startsWith('Newton exceeded') && !projectStart(model, old, projectFloored, undefined, undefined, pins, null, false, implied.fill(0))) reason = null;
      // (from the cold guess it is a solve of its own, no continuation in it, which a large bias defeats (a
      // plate at −1 V on a slab, its depletion to set); steady's policy takes it, and advance continues from
      // its state)
      if (reason) return fail(`the Gauss-consistent start: ${reason}${/^the c0 written is charged/.test(reason) ? '' : hostHint(model) || (shaped ? C0_HINT : COLD_HINT)}`, /^the c0 written is charged/.test(reason) ? undefined : { kind: 'start', shaped });
      // (a diffuse layer's mesh condition at the start it projected: conditions.js)
      const coldInadmissible = outside(model, old.u, old.uLo, old.V);
      if (coldInadmissible) return fail(`the Gauss-consistent start: ${coldInadmissible.why}`, coldInadmissible.fault);
      evaluateState(model, old.u, old.uLo, old.V, old.ws);
      // (a floating plate's V isn't its pin: the charge written leaves it where the currents balance, as just after a jump)
      const plates = pins && floatingPlateSlots(L);
      if (plates && [...pins.keys()].some((t) => plates.has(t))) {
        candidate.V.set(old.V);
        if (!projectStart(model, candidate, projectFloored, old, storagePlan(model), null, null, false, implied.fill(0)) && !outside(model, candidate.u, candidate.uLo, candidate.V)) [old, candidate] = [candidate, old];
        evaluateState(model, old.u, old.uLo, old.V, old.ws);
      }
      allow(old.ws, true);
    } else {
      if (state.driveSample !== undefined) {
        if (!(state.driveSample instanceof Float64Array) || state.driveSample.length !== nextV.length ||
          !state.driveSample.every(Number.isFinite)) return fail('invalid accepted drive sample');
        old.V.set(state.driveSample);
      } else setDrive(old.V, state.controls ?? {});
      old.u.set(state.u);
      old.uLo.set(state.uLo);
      if (state.gaussAllowance !== undefined) {
        const a = state.gaussAllowance;
        if (!(a instanceof Float64Array) || a.length !== L.n || !a.every((x, r) => x >= 0 && Number.isFinite(x) && (x === 0 || carried[r]))) return fail('invalid Gauss allowance');
        allowance.set(a);
      }
      const invalidStart = qualify(old);
      if (invalidStart) return fail(`the starting state ${invalidStart}`, outside(model, old.u, old.uLo, old.V)?.fault ?? { kind: 'state' });
      allow(old.ws);
      switched = !sameV(old.V, nextV);
      // (a state a budget or a condition stopped inside a ramp: its drive is the ramp's at its own time, not at t0, and no jump; and a
      // jump there is to the new drive at that time)
      if (switched && own && opts.linearDrive === true && onLine(own.since - (t0 - own.origin))) { switched = false; nextV.set(old.V); }
      // (a history of Gauss's mode alone, { gaussFirst: true }, no step behind it: a call of no duration's
      // jump, whose state has no BDF2 history but whose steps would have begun in the form, below)
      const modeOnly = state.history && state.history.gaussFirst === true && Object.keys(state.history).length === 1;
      if (state.history && !modeOnly) {
        const { previous, step } = state.history;
        if (!previous || !(Number.isFinite(step) && step > 0) || !validPair(previous, L.n) ||
          !(previous.V instanceof Float64Array) || previous.V.length !== nextV.length ||
          !previous.V.every(Number.isFinite)) return fail('invalid transient history');
        if (previous.time !== undefined && (!Number.isFinite(previous.time) || previous.time > t0 ||
          Math.abs(t0 - previous.time - step) > 4 * Number.EPSILON * Math.max(Math.abs(t0), Math.abs(previous.time)))) {
          return fail('the previous sample time does not match the transient history');
        }
        // (a knot at t0 the drive goes straight through is no corner: its history is this side's too)
        if (!switched && onStart && !listed && opts.linearDrive === true && straightThrough(previous.V, step)) onStart = false;
        if (!switched && !onStart && !state.atBreakpoint) {
          dtLast = step;
          older.u.set(previous.u); older.uLo.set(previous.uLo); older.V.set(previous.V);
          older.time = previous.time ?? t0 - step;
          const invalidHistory = qualify(older);
          if (invalidHistory) return fail(`the previous state ${invalidHistory}`, outside(model, older.u, older.uLo, older.V)?.fault ?? { kind: 'state' });
          allow(older.ws);
        }
      }
    }
    changes = storagePlan(model);
    energy = energyMeter(model, state?.energy, t0);
    eqn = stepEquation(model, model.drive(), changes, opts, diagnostics);
    leases.push(eqn);
    // (and with a start no step produced, a solve's, a cold start's, a carry's or a caller's state, no
    // history: its steps begin in Gauss's stable form, as a jump's do; the head, "A start no step produced")
    if (!state?.history && eqn.anchorGauss()) { preferAnchor = true; eqn.anchorGauss(false); }
  } catch (error) {
    return fail(`advance at t=${time}: ${error.message}`, { kind: 'lost' });
  }

  // (a chargeless terminal's row, beside an ε = 0 bath: its storage is no scale for a first step)
  const noScale = new Uint8Array(L.n);
  L.terminalSlot.forEach((ts, t) => { if (ts >= 0 && chargelessTerminal(model, t)) noScale[ts] = 1; });
  const dStore = new Float64Array(L.stores.length), dPlate = new Float64Array(nT);
  // each conductor face's store whose conductor a contact holds at a voltage (step-start.js)
  const conductorFaces = L.stores.flatMap((st) => {
    const link = st.straddles && st.row >= 0 && st.row < L.n && conductorLink(L, st.row);
    return link ? [{ st, terminal: link.terminal }] : [];
  });
  const amountFloor = new Float64Array(dStore.length);
  // The caller's floor alone: a floor raised from every balance row's gross flux, 32ε·F·|z|·rowJ, would pass
  // a reverse diode's small current well off as ok, where the readback resolves it far finer. Picovolt steps
  // are held by amountFloor below.
  const currentAtol = terminalAreas(model).map((a) => opts.currentAtol * a);
  // (and a signed store on a balance row, a conductor face's charge: at zero charge its rtol·|amount| is no
  // floor, and Newton's noise there would refuse a hold at rest)
  // A signed store's capacity, the amount one RT of its inputs moves: its error is also judged against the
  // potentials' tolerance across it, (rtol + atol) RT of capacity, as its voltage is (a capacitor's charge
  // from rest has no amount of its own to be rtol of: held to rtol of a tiny charge, every step size is
  // refused on Newton's resolution)
  const capacity = new Float64Array(dStore.length);
  for (const st of L.stores) if (st.terminal >= 0 || (st.law.signed && st.row >= 0 && st.row < L.n)) {
    for (let k = 0; k < st.inputs.length; k++) {
      amountFloor[st.index] += 64 * Number.EPSILON * Math.abs(old.ws.slopes[st.offset + k]);
      if (st.law.signed) capacity[st.index] += Math.abs(old.ws.slopes[st.offset + k]);
    }
  }
  // (a diffuse layer's excess: its capacity at the state judged, as it falls by orders while the layer discharges)
  const capacityAt = (st, ws) => {
    if (!st.law.excess) return capacity[st.index];
    let c = 0;
    for (let k = 0; k < st.inputs.length; k++) c += Math.abs(ws.slopes[st.offset + k]);
    return c;
  };
  // each species store's absolute floor, concentrationAtol (by its species' name, where a map) times
  // its measure: a bulk store's box (m³ a unit of cross-section, planar), a surface store's area. 0
  // by default: every amount relative to itself (the head)
  // (and the amount check's own floor, AMOUNT_FLOOR, on each store concentrationAtol doesn't set; set, even to
  // 0, it replaces it: errorScale 'change' on a small signal needs no floor at all)
  const floorsOf = concentrationFloors(model, opts.concentrationAtol);
  if (typeof floorsOf === 'string') return fail(floorsOf);
  const { floors: atolOf, own: amountOwn } = floorsOf;

  // ---- each held current read from the state, and its error carried (the head: currentError) ----
  const sc = stateCurrent(model, eqn);
  const E = new Float64Array(L.n), Eprevious = new Float64Array(L.n), Enext = new Float64Array(L.n);
  // (where a state's error carried in is over 3× its scale, the part of E that came in, carried on alone, no
  // step's defect added: E less it is this call's own error, which its reruns can remove; stateAt, below)
  const Ein = new Float64Array(L.n), EinPrevious = new Float64Array(L.n), EinNext = new Float64Array(L.n), Eown = new Float64Array(L.n);
  let ownTracked = false;
  // (let: the carried error swaps them, below)
  let probeA = sample(model), probeB = sample(model), probeC = null, probeD = null;
  const readNow = new Float64Array(nT), readFine = new Float64Array(nT), readLast = new Float64Array(nT), zetaOf = new Float64Array(nT), rhoOf = new Float64Array(nT);
  let carryBound = 0, cappedLast = false, lastEq = null, lastRun = null, carryLost = null, readable = false, efolds = 0, zeta = 0, capFactor = 1, coarseCut = false, lastInfo = null;
  if (state?.carried) {
    const c = state.carried;
    if (c.lost) carryLost = `carried in: ${c.lost}`;
    // (a promise: false call's state: a start, as a solve's is, no error carried in; its promise begins
    // here. A lost estimate in a promised chain, above, is a fault and refuses; this was the caller's choice)
    else if (c.unpromised === true) { if (promised) diagnostics.start = 'unpromised'; }
    else {
      if (!(c.E instanceof Float64Array) || c.E.length !== L.n || !c.E.every(Number.isFinite) || !(Number.isFinite(c.efolds) && c.efolds >= 0) ||
        (c.Eprevious !== undefined && !(c.Eprevious instanceof Float64Array && c.Eprevious.length === L.n && c.Eprevious.every(Number.isFinite)))) return fail('invalid carried error (state.carried)');
      E.set(c.E);
      if (dtLast > 0 && c.Eprevious) Eprevious.set(c.Eprevious);
      efolds = c.efolds;
    }
  }
  // ---- each potential's tolerance, (rtol + atol) RT times its weight (the head: what rtol promises) ---- A
  // level's: where its store's floor (concentrationAtol times its measure, atolOf) is more than (rtol + atol)
  // RT of the level moves (an amount under the floor over rtol), the level is held to the floor's share
  // instead, the floor over ∂S/∂η, as the amount is; the tightest of the stores it moves, weighed at the
  // step's start. (A level is an unknown, the amount its function: held to (rtol + atol) RT absolute alone,
  // the level holds every ideal species' amount relative to itself whatever a floor on the amount says.)
  // Every potential's (φ̂, a level, a floating V): past EXCURSION thermal units of motion since the promise
  // began, (rtol + atol) of its largest excursion over EXCURSION. The start and the largest excursion so far
  // are carried in state.carried.excursion, so a chain of calls measures from the promise's start, as one
  // call does (measured from each call's, a chain would judge its carried-in error against a scale reset to
  // absolute).
  const levelW = new Float64Array(L.n).fill(1), potW = new Float64Array(L.n).fill(1), stiffest = new Float64Array(L.n);
  const potRow = new Uint8Array(L.n);
  for (let r = 0; r < L.n; r++) potRow[r] = L.kind[r] === 'phi' || L.kind[r] === 'level' || L.kind[r] === 'V' ? 1 : 0;
  const tracing = L.stores.some((st) => atolOf[st.index] > 0 && !st.law.signed);
  // (the levels concentrationAtol has loosened at any step of this call or the promise's carried chain:
  // an error a level took there is concentrationAtol's to hold, not rtol's, stateSaid's advice)
  const floored = new Uint8Array(L.n);
  const fl = !state?.carried?.lost && state?.carried?.E && state.carried.floored;
  if (fl instanceof Uint8Array && fl.length === L.n) floored.set(fl);
  function levelWeights(point) {
    if (!tracing) return;
    stiffest.fill(Infinity);
    for (const st of L.stores) {
      const floor = st.law.signed ? 0 : atolOf[st.index] / (opts.rtol + opts.atol);
      for (let k = 0; k < st.inputs.length; k++) {
        const slope = Math.abs(point.ws.slopes[st.offset + k]), { slots, weights } = st.inputs[k].form;
        for (let q = 0; q < slots.length; q++) {
          const r = slots[q];
          if (r >= L.n || L.kind[r] !== 'level') continue;
          const moves = slope * Math.abs(weights[q]);
          if (moves > 0) stiffest[r] = Math.min(stiffest[r], Math.max(1, floor / moves));
        }
      }
    }
    for (let r = 0; r < L.n; r++) {
      levelW[r] = stiffest[r] < Infinity ? stiffest[r] : 1;
      if (levelW[r] > 1) floored[r] = 1;
    }
  }
  // (each potential's motion is measured against each terminal held at a voltage, a level's against z times
  // its V̂, as the electrical gauge moves them, φ̂ + s, η_i + z_i·s, V̂_t + s: layout.js. A row's excursion is
  // the least over those terminals of its largest motion against each since the promise began, so which of
  // them is grounded doesn't decide which rows are loose, and a common-mode motion against all of them, a
  // floating V's run-away, still counts. A held voltage is exact, so a row's own error is its error against
  // each. potMostT holds each row's against every terminal, r·nRef + t (a current-held one's kept for when
  // its drive switches), and against the ground last; potMost the least that counts: the held voltages',
  // or the ground's where no terminal holds one. A floating V's own row isn't measured against itself.)
  const nRef = nT + 1, refFrom = new Float64Array(nRef), potMostT = new Float64Array(L.n * nRef);
  const potFrom = new Float64Array(L.n), potMost = new Float64Array(L.n);
  // (a held voltage's column reads the drive's sample, p.V; a terminal whose V is an unknown, a source's behind R
  // or a held current's, its V̂)
  const counts = excursionRefs(model), unknownV = (t) => L.terminalSlot[t] >= 0;
  const termV = (p, t) => (t === nT ? 0 : unknownV(t) ? p.u[L.terminalSlot[t]] + p.uLo[L.terminalSlot[t]] : p.V[t]);
  const ex = !carryLost && state?.carried?.E && state.carried.excursion;
  if (ex) {
    if (!(ex.from instanceof Float64Array && ex.from.length === L.n && ex.from.every(Number.isFinite) && ex.refs instanceof Float64Array && ex.refs.length === nRef && ex.refs.every(Number.isFinite) &&
      ex.most instanceof Float64Array && ex.most.length === L.n * nRef && ex.most.every((x) => Number.isFinite(x) && x >= 0))) return fail('invalid carried error (state.carried.excursion)');
    potFrom.set(ex.from); refFrom.set(ex.refs); potMostT.set(ex.most);
  } else {
    for (let r = 0; r < L.n; r++) potFrom[r] = old.u[r] + old.uLo[r];
    for (let t = 0; t < nRef; t++) refFrom[t] = termV(old, t);
  }
  // (each sample's largest motions, by class of reference: excursion.js)
  const tracker = excursions({ n: L.n, nT, gauge: L.gauge, potRow, counts, slotOf: (t) => L.terminalSlot[t], termV, potFrom, refFrom, potMostT, potMost, carried: !!ex });
  const excursionTo = tracker.to, mostWith = tracker.mostWith, mostAt = tracker.prepare, columnsOut = tracker.columnsOut;
  excursionTo(old);
  // each potential's weight now, and with a trial b's own excursion (a step's check)
  const weightOf = (r, b) => Math.max(levelW[r], (b ? mostWith(r, b) : potMost[r]) / EXCURSION);
  const potTol = (r) => (opts.rtol + opts.atol) * weightOf(r);
  // (what a weight over 1 is: the level of a trace under concentrationAtol, or a potential's excursion)
  const weighed = (r) => (weightOf(r) > 1 ? { weight: weightOf(r), by: levelW[r] >= potMost[r] / EXCURSION ? 'concentrationAtol' : 'excursion' } : {});
  levelWeights(old);
  const perturbed = (into, from, v, s) => {
    into.u.set(from.u); into.uLo.set(from.uLo); into.V.set(from.V);
    addToState(into.u, into.uLo, v, s);
    evaluate(model, into.u, into.uLo, into.V, into.ws);
    evaluatedProbes.add(into);
    return into;
  };
  // Each probe perturbed made and nothing has written since holds its own sample's evaluation (evaluate
  // is a function of the sample alone): holds(p, from, v, s) says whether p's sample is from + s·v to the
  // bit, so that evaluation stands for perturbed's. (The carried error's second state, older + s·E_prev, is
  // the step before's first, old + s·E, whenever s repeats: an evaluation a step.)
  const evaluatedProbes = new Set(), targetU = new Float64Array(L.n), targetLo = new Float64Array(L.n);
  function holds(p, from, v, s) {
    if (!evaluatedProbes.has(p)) return false;
    targetU.set(from.u); targetLo.set(from.uLo);
    addToState(targetU, targetLo, v, s);
    for (let k = 0; k < L.n; k++) if (!Object.is(p.u[k], targetU[k]) || !Object.is(p.uLo[k], targetLo[k])) return false;
    for (let t = 0; t < p.V.length; t++) if (!Object.is(p.V[t], from.V[t])) return false;
    return true;
  }
  const largest = (v) => { let m = 0; for (let k = 0; k < v.length; k++) m = Math.max(m, Math.abs(v[k])); return m; };
  // (reader: the steps' own, sc, or the reader apart, below; only the steps' sets readable)
  function refreshReading(point, reader = sc) {
    const usable = reader.refresh(point).usable;
    if (reader === sc) readable = usable;
    if (reader.state.factored) diagnostics.factorizations++;
    if (!reader.state.ok) diagnostics.currentReading = reader.state.why;
    return usable;
  }
  // The reader apart: a second reader on the same step equation, for every reading a record asks (a
  // landing's, the edge reading a landing ahead sets off, promise: false's row 0). The steps' reader, sc, is
  // refreshed only where the call's own course says (its start, each jump), and its λ is what the steps read:
  // each step's reading for the e-folds and passages (readNow), and Milne's charge floor (chargeNoise,
  // λ-weighted where a reading was made, every row unweighted where none was). Refreshed at the record's
  // times instead, the steps would follow whether the call was recorded. The equation itself keeps nothing
  // between readings and steps: each step's use() resets what useReading set (step-equation.js), so the
  // reader apart shares it.
  let scApart = null;
  const apart = () => (scApart ??= stateCurrent(model, eqn));
  // (a reading whose left solve failed where its λ was wanted, at a landing or the end: its estimate
  // lost, named in currentPromise.unestimated and refused under the promise. Not the carried error's
  // loss, which state.carried passes on: E is whole, and the next call reads afresh.)
  let readingLost = null;
  const readingAt = (point, reader = sc) => {
    const usable = refreshReading(point, reader);
    if (!usable && reader.state.lost) readingLost ??= reader.state.why;
    return usable;
  };
  // the drive's rate per second between two samples, in each terminal's drive units (V̂ at a held
  // voltage and behind R, I/F at a held current; null: none moves). A terminal whose V is an unknown
  // moves the reading only through the rows read as rates at h = 0 (state-current.js)
  const vdot = new Float64Array(nT);
  function driveRate(Va, Vb, dt) {
    let any = false;
    for (let t = 0; t < nT; t++) { vdot[t] = (Vb[t] - Va[t]) / dt; if (vdot[t]) any = true; }
    return any ? vdot : null;
  }
  const work = new Map();
  const buffers = (size) => {
    let b = work.get(size);
    if (!b) work.set(size, b = Object.fromEntries(['rhs', 'sol', 'Fp', 'rc', 'ro', 'roo', 'zero', 'floor', 'Fi', 'rhsI', 'solI', 'floorI'].map((k) => [k, new Float64Array(size)])));
    return b;
  };
  // The carried error through the coarse step. The numerical states solve the step's rows exactly (to
  // Newton's floor); the trajectory solves them with BDF2's defect, its error in differencing the storage,
  // c₃·h³·d³S/dt³ = −c₃·h³·d²F/dt² on a rate row (c₃ = −(1 + ω)/(6ω), ω = h/h_prev: −1/3 at equal steps),
  // BE's −(h²/2)·S̈ = (h²/2)·Ḟ; an algebraic row none. So J·E_new = −G_hist·(E, E_prev) − τ: one
  // back-substitution with the step's own factor (whatever equation its Newton solved: a cut's, an island's),
  // the history's product by a difference of the step's residual, Ḟ and F̈ divided differences of the rates
  // at the step's three samples.
  // (inStep: the first BDF2 step after a BE step, estimated by halves: carried after them, its F̈ from inside
  // the step, below, the coarse step's equation q (its factor, which the halves' solves expired, made again))
  function carry(useOlder, h, inStep = null) {
    Enext.fill(0);
    if (carryLost) return;
    const q = inStep ? inStep.eq : lastEq;
    let op = inStep ? null : lastRun?.op;
    if (!q || (!op && !inStep)) { carryLost = `the step ending at t=${origin + tau + h}: no factor to carry it through`; return; }
    const B = buffers(q.size);
    B.rhs.fill(0);
    // (s a power of two, s·big in [0.5, 1)·1e-7: the perturbation exact, and the same s for as long as big
    // stays within its octave, so that the step before's first state serves as this one's second)
    const big = Math.max(largest(E), useOlder ? largest(Eprevious) : 0), s = big > 0 ? 0.5 * inversePower(1e7 * big) : 0;
    if (big > 0) {
      if (useOlder && !holds(probeB, older, Eprevious, s) && holds(probeA, older, Eprevious, s)) { const p = probeA; probeA = probeB; probeB = p; }
      if (!holds(probeA, old, E, s)) perturbed(probeA, old, E, s);
      if (useOlder && !holds(probeB, older, Eprevious, s)) perturbed(probeB, older, Eprevious, s);
      eqn.use(probeA, useOlder ? probeB : null, h, dtLast); q.residual(candidate); B.Fp.set(q.F);
    }
    // (the part carried in, through the same history map with no defect: its own probes)
    const bigIn = ownTracked ? Math.max(largest(Ein), useOlder ? largest(EinPrevious) : 0) : 0, sIn = bigIn > 0 ? 0.5 * inversePower(1e7 * bigIn) : 0;
    if (bigIn > 0) {
      perturbed(probeC, old, Ein, sIn);
      if (useOlder) perturbed(probeD, older, EinPrevious, sIn);
      eqn.use(probeC, useOlder ? probeD : null, h, dtLast); q.residual(candidate); B.Fi.set(q.F);
    }
    eqn.use(old, useOlder, h, dtLast); q.residual(candidate);
    if (inStep) {
      try { op = q.bind(candidate); op.factor({ probe: false }); diagnostics.factorizations++; } catch (error) { carryLost = `the step ending at t=${origin + tau + h}: its matrix again, for the carried error: ${error.message}`; return; }
    }
    if (big > 0) for (let r = 0; r < q.size; r++) B.rhs[r] = -(B.Fp[r] - q.F[r]) / s;
    if (ownTracked) {
      EinNext.fill(0);
      if (bigIn > 0) {
        for (let r = 0; r < q.size; r++) { B.rhsI[r] = -(B.Fi[r] - q.F[r]) / sIn; B.floorI[r] = 16 * Number.EPSILON * q.scale[r] * (1 + 1 / sIn); }
        let rep;
        try { rep = op.solve(B.rhsI, B.solI, { atol: B.floorI, rtol: 1e-13, xtol: Infinity }); } catch { rep = { ok: false }; }
        // (where its solve fails, the own error is unknown, and the call is judged whole, with no rerun for
        // a state carried in over 3×)
        if (B.solI.every(Number.isFinite) && (rep.ok || rep.backward * Math.exp(rep.digitsLost * Math.LN10) <= 1e-6)) for (let k = 0; k < L.n; k++) EinNext[k] = B.solI[k];
        else ownTracked = false;
      }
    }
    // (each row's floor: the rhs is no better known than the rounding of what it is formed from, ε of
    // the row's gross terms, over s for the history's difference, and for the defect's rates)
    for (let r = 0; r < q.size; r++) B.floor[r] = 16 * Number.EPSILON * q.scale[r] * (1 + (big > 0 ? 1 / s : 0));
    q.rates(candidate, B.rc); q.rates(old, B.ro);
    if (useOlder && inStep) {
      // (F̈ from the rates at the step's start, the halves' middle and its end, h₁ + h₂ = h: no rate from
      // before the step, the head of estimateBE below)
      q.rates(middle, B.roo);
      const w = h / dtLast, a = 1 + w / (1 + w), b = (w * w) / (1 + w), v = 1 + 1 / w, c3 = (a - b * (v * v * v - 1)) / 6, h3 = h * h * h, h1 = inStep.h1, h2 = h - h1;
      for (let r = 0; r < q.size; r++) B.rhs[r] += (c3 * h3 * 2 * ((B.rc[r] - B.roo[r]) / h2 - (B.roo[r] - B.ro[r]) / h1)) / h;
    } else if (useOlder) {
      q.rates(older, B.roo);
      const w = h / dtLast, a = 1 + w / (1 + w), b = (w * w) / (1 + w), v = 1 + 1 / w, c3 = (a - b * (v * v * v - 1)) / 6, h3 = h * h * h;
      for (let r = 0; r < q.size; r++) B.rhs[r] += (c3 * h3 * 2 * ((B.rc[r] - B.ro[r]) / h - (B.ro[r] - B.roo[r]) / dtLast)) / (h + dtLast);
    } else if (fixed) for (let r = 0; r < q.size; r++) B.rhs[r] -= 0.5 * h * (B.rc[r] - B.ro[r]);
    // (an adaptive BE step's own error is taken from its half steps after them, estimateBE, below)
    // (Its rows are asked for no more than that floor, and an error estimate needs two digits, not 1e-13: a
    // refinement that stalls short of it is kept where its own bound, the backward error times 10^digitsLost,
    // is under 1e-6, and the worst kept is said in currentPromise.carryBound. Asked for 1e-13 with no floor,
    // rows whose carried components cancel to a tiny rhs stall at the rounding of their terms, and the
    // estimate would be dropped at the first step, its current unjudged.)
    let report;
    try { report = op.solve(B.rhs, B.sol, { atol: B.floor, rtol: 1e-13, xtol: Infinity }); } catch (error) { report = { ok: false, reason: error.message }; }
    const bound = report.ok ? 0 : report.backward * Math.exp(report.digitsLost * Math.LN10);
    // (and where the refiner's own measure fails, as on rows whose rhs and answer are subnormal, ~1e-300
    // deep in a host slab where nothing has reached, its backward error 1 after no step, the answer is
    // checked by the step's action: each row's residual within its floor, or 1e-10 of the largest rhs)
    if (!report.ok && !(bound <= 1e-6) && B.sol.every(Number.isFinite)) {
      op.apply(B.sol, B.Fp);
      let big = 0;
      for (let r = 0; r < q.size; r++) big = Math.max(big, Math.abs(B.rhs[r]));
      let fits = true;
      for (let r = 0; r < q.size && fits; r++) fits = Math.abs(B.Fp[r] - B.rhs[r]) <= Math.max(B.floor[r], 1e-10 * big);
      if (fits) report = { ...report, ok: true };
    }
    if (!B.sol.every(Number.isFinite) || !(report.ok || bound <= 1e-6)) { carryLost = `the step ending at t=${origin + tau + h}: its back-substitution ${report.reason ?? 'is not finite'}${Number.isFinite(bound) && bound > 0 ? ` (its bound ${bound.toPrecision(2)})` : ''}`; return; }
    if (bound > carryBound) carryBound = bound;
    for (let k = 0; k < L.n; k++) Enext[k] = B.sol[k];
  }
  // An adaptive BE step's own error, from the half steps its control already took: 2·(coarse − fine), BE's
  // Richardson (the coarse step's h² against the fine's two of (h/2)²), added to the error carried through
  // it. The Taylor defect, (h²/2)·Ḟ from the rates' difference over the step, counts a mode the step damps as
  // truncation: after a sweep's vertex, a double layer's charging current flipping sign and relaxing in far
  // less than the step reads as orders of magnitude more than the true error, where this reads about the true
  // one. Fixed steps, with no half steps, keep the defect.
  function estimateBE() {
    if (carryLost) return;
    for (let k = 0; k < L.n; k++) Enext[k] += 2 * ((candidate.u[k] - fine.u[k]) + (candidate.uLo[k] - fine.uLo[k]));
  }
  // And the first BDF2 step after a BE step (the step after a start, a breakpoint or a jump, estimated by
  // halves): its Taylor defect would difference F̈ through the rates at the BE step's start, the breakpoint,
  // which belong to the drive before the kink, before the relaxation the kink sets off (a double layer's
  // charge, its RC far under the step), which the BE step took whole; on a triangle sweep's return that reads
  // the charging current's flip, 2·C·|V̇|·c₃, as the next landing's error, hundreds of times the true one,
  // and reruns the call for nothing. Its F̈ is taken from inside the step instead, the rates at its start,
  // the halves' middle and its end, after the relaxation: on a smooth decay the carried error is then the
  // true one to within a few percent at z = h/τ ≤ 0.1, as the Taylor defect's is, where the halves'
  // Richardson, K(q)·(coarse − fine) as BE's, over-reads 1.2–1.4× (coarse and fine take the history's error
  // by different maps, b/a = 1/3 and 1/6 at q = 1, and the BE step's error before it is of the step's own
  // order). Its cost: the coarse step's factor again (the halves' solves expire it), one factorization a
  // breakpoint or a jump.
  //
  // through a jump: the projection's own map, by differencing it (it keeps compartments' inventories and sets
  // conductors' levels, not K's rows): E after = (projection from x + s·E − x after)/s
  function carryJump(before, after) {
    Eprevious.fill(0); EinPrevious.fill(0);
    const through = (v) => {
      const big = largest(v);
      if (!(big > 0)) return null;
      const s = 1e-5 / big;
      perturbed(probeA, before, v, s);
      // (the projection writes probeB and reads probeA: neither stands for an evaluation after it)
      evaluatedProbes.delete(probeA); evaluatedProbes.delete(probeB);
      probeB.V.set(after.V);
      const why = across(probeB, probeA);
      if (!why) for (let k = 0; k < L.n; k++) v[k] = ((probeB.u[k] - after.u[k]) + (probeB.uLo[k] - after.uLo[k])) / s;
      return why;
    };
    if (carryLost) return;
    const why = through(E);
    if (why) { carryLost = `the voltage jump at t=${time}: its projection from the carried error's perturbed state: ${why}`; return; }
    if (ownTracked && through(Ein)) ownTracked = false;
  }
  // Each terminal's current error read from a state: ∇I·E, the reading's gradient at the state (the reader
  // refreshed there) along the carried error, into grads[t] (each terminal's ∇I, kept for the resolution).
  // The reading I = F·(Σ gauge·R − λ·[F; …]) moves with x through its rates and through λ, and λ is the Ramo
  // weight: in a linear dielectric a terminal's charge is a fixed sum of the device's stored charges and
  // Gauss rows (Kᵀλ = c with c = Kᵀw, w constant), so λ doesn't move with the state, and ∇I·E is the
  // first-order difference I(x) − I(x − E) whole, with no factorization at x − E. What it gives up is second
  // order, ½·E·∇²I·E, under |E| of the first. The drive's rate enters I but not ∇I (state-current.js
  // gradient): its x-derivative, ∂(λ·S_V)/∂x·V̇, is a second derivative of the storage in the drive, zero
  // where a terminal's V enters storage linearly (its plates, its contact's Gauss row).
  // Its own rounding is not the reading's: each entry of ∇I is a sum of the rows' partials, known to a few ε
  // of their gross, so ∇I·E is known to 8ε·Σ gross_k·|E_k|, which the promise's scale (whose resolution is
  // the reading's own rounding) doesn't count. Where that is over a hundredth of the bare scale, rtol·|I| +
  // currentAtol, the terminal's error is the difference instead, I(x) − I(x − s·E) at λ as it stands (λ
  // doesn't move: the same number as with it refreshed, an evaluation and no factorization), whose rounding
  // is the reading's and in its resolution. (Where Kirchhoff makes a reading exact, a diode's other contact
  // at a held current, its rows' partials cancel to an ulp of large terms, and ∇I·E would read a current
  // error where the difference reads 0: test/drives.test.js's step deep in reverse.)
  // current: the reading at the state, with the drive's rate the difference takes (rate).
  const grads = Array.from({ length: nT }, () => new Float64Array(L.n)), gross = new Float64Array(L.n), differenced = new Uint8Array(nT);
  function errorsAt(point, into, current, rate, reader = sc) {
    const big = carryLost ? 0 : largest(E);
    let any = false;
    for (let t = 0; t < nT; t++) {
      reader.gradient(point, t, grads[t], gross);
      let e = 0, rho = 0;
      if (big > 0) for (let k = 0; k < L.n; k++) { e += grads[t][k] * E[k]; rho += gross[k] * Math.abs(E[k]); }
      into[t] = carryLost ? NaN : e;
      differenced[t] = big > 0 && 8 * Number.EPSILON * rho > 0.01 * scaleOf(current[t], t) ? 1 : 0;
      if (differenced[t]) any = true;
    }
    if (any) {
      const s = big < 1e-6 ? 1e-6 / big : 1;
      reader.read(perturbed(probeB, point, E, -s), readFine, rate);
      for (let t = 0; t < nT; t++) if (differenced[t]) into[t] = (current[t] - readFine[t]) / s;
      diagnostics.readingDifferences = (diagnostics.readingDifferences ?? 0) + 1;
    }
    return into;
  }
  // The state's carried error (the end's judgment, the head): each potential's carried error |E_r| against
  // its tolerance (thermal units: a level, φ̂; a floating V is the voltage's own, voltageAt), each store's
  // change under E against its scale as the norm takes it at rtol (rtol·|S| + its floors, concentrationAtol's and the check's own; a
  // signed one, or a layer's excess, at least (rtol + atol) RT across its capacity; under errorScale 'change' none: its per-step
  // rtol of the change sums to the run's). From probe = point + s·E, evaluated: one pass over the stores,
  // no factorization. → the worst { ratio, row | store, error, scale, weight?, by? }.
  const dStoreE = new Float64Array(L.stores.length), dPlateE = new Float64Array(nT);
  function statesCarried(point, probe, s, v = E) {
    let worst = { ratio: 0 };
    for (let r = 0; r < L.n; r++) {
      if (!potRow[r] || L.kind[r] === 'V') continue;
      const ratio = Math.abs(v[r]) / potTol(r);
      if (ratio > worst.ratio) worst = { ratio, row: L.keys[r], error: v[r], scale: potTol(r), ...weighed(r), ...(floored[r] && { floored: true }) };
    }
    if (opts.errorScale === 'change') return worst;
    changes(point, probe, dStoreE, dPlateE);
    for (const st of L.stores) {
      if (st.row < 0 && st.terminal < 0) continue;
      const j = st.index, size = Math.abs(point.ws.amount[j]);
      const scale = atolOf[j] + amountOwn[j] + amountFloor[j] + Math.max(opts.rtol * size, (opts.rtol + opts.atol) * capacityAt(st, point.ws));
      const ratio = Math.abs(dStoreE[j] / s) / (scale || Number.MIN_VALUE);
      if (ratio > worst.ratio) worst = { ratio, store: st.id ?? String(j), error: dStoreE[j] / s, scale, size, ...(st.row >= 0 && st.row < L.n && floored[st.row] && { floored: true }) };
    }
    return worst;
  }
  // (at the end alone, one evaluation a call: diagnostics.currentPromise.state, judged by promisedRuns as a
  // floating V is, a rerun over 2× and a refusal over 3× after it; with what was carried in. A landing's
  // state isn't returned, and isn't read)
  let worstState = null;
  function stateAt(at, landing) {
    if (landing || carryLost) return;
    const big = largest(E);
    if (!(big > 0)) return;
    const s = 0.5 * inversePower(1e6 * big);
    const w = statesCarried(old, perturbed(probeB, old, E, s), s);
    // (this call's own error, E less what came in, where that was over 3×: what a rerun can remove)
    let own = null;
    if (ownTracked) {
      for (let k = 0; k < L.n; k++) Eown[k] = E[k] - Ein[k];
      const b = largest(Eown), so = b > 0 ? 0.5 * inversePower(1e6 * b) : 0;
      own = b > 0 ? statesCarried(old, perturbed(probeB, old, Eown, so), so, Eown) : { ratio: 0 };
    }
    if (!worstState || w.ratio > worstState.ratio) worstState = { ...w, time: at, carriedIn: carriedInState, ...(own && { own }), ...(landing && { landing }) };
  }
  // the promise's scale per terminal: rtol·max(|I|, Z) + currentAtol (+ its resolution, where given), Z the
  // size of the passage through zero the current is in (the head; 0 outside one). A passage opens where the
  // current heads for zero as a line, not a decay: its readings moving toward zero (I·İ < 0) with I·Ï/İ²
  // under 1/2 (the cap's own test: 1 for a decay or a growth, ~0 for a line); its size is the largest |I|
  // since it opened; it closes where that fails before the zero, and through the zero (a sign change of the
  // readings) it holds for the time the current, at its rate there, takes to sweep that size, L/|İ_z|. (A
  // scale from the step's own change would promise the zero's timing to within a span that shrinks with the
  // steps, rtol^1.5 at κ = √rtol where the error goes as rtol, and set κ at every crossing.)
  const passL = new Float64Array(nT), postL = new Float64Array(nT), postUntil = new Float64Array(nT).fill(-Infinity);
  const zeroOf = (t) => Math.max(passL[t], time <= postUntil[t] ? postL[t] : 0);
  const scaleOf = (I, t, res = 0) => opts.rtol * Math.max(Math.abs(I), zeroOf(t)) + currentAtol[t] + res;
  const passageReset = () => { passL.fill(0); postL.fill(0); postUntil.fill(-Infinity); };
  // ---- end of the reading's setup ----

  // The state just after a jump of the drive: to's, its drive set, from's amounts kept. It is a function of the drive and the
  // amounts alone, not of the way there, so where one Newton can't reach it (a depleted channel's contact node under a gate
  // raised 1 V: φ̂ overshoots to where the electrons would be e^30 too many, and comes down 1 RT an iteration) the drive is
  // taken there in parts, each projected from the one before.
  function across(to, from, implied = null) {
    const put = (x, start) => projectStart(model, x, projectFloored, start, changes, null, null, preferAnchor, implied?.fill(0) ?? null), why = put(to, from);
    if (!why || !/^Newton (exceeded|stalled)/.test(why)) return why;
    const end = Float64Array.from(to.V);
    let here = from, spare = sample(model), other = sample(model), done = 0, part = 0.5;
    while (done < 1) {
      const next = Math.min(1, done + part);
      for (let k = 0; k < end.length; k++) spare.V[k] = next === 1 ? end[k] : from.V[k] + next * (end[k] - from.V[k]);
      if (put(spare, here)) { part /= 2; if (part < 1 / 1024) { to.V.set(end); return why; } continue; }
      done = next; part = Math.min(2 * part, 1 - done);
      [here, spare, other] = [spare, other, here === from ? sample(model) : here];
    }
    to.V.set(end); to.u.set(here.u); to.uLo.set(here.uLo);
    evaluate(model, to.u, to.uLo, to.V, to.ws);
    diagnostics.jumpParts = (diagnostics.jumpParts ?? 0) + 1;
    return null;
  }

  function projectJump() {
    candidate.V.set(nextV);
    // (the jump takes Gauss's stable form, and the steps after it keep it: the head, "At a voltage jump")
    if (!preferAnchor && eqn.anchorGauss()) preferAnchor = true;
    const why = across(candidate, old, implied);
    if (why) return why;
    changes(old, candidate, dStore, dPlate);
    const held = new Float64Array(nT);
    for (const st of L.stores) if (st.row >= L.n) {
      const rb = L.readbacks[st.row - L.n];
      held[rb.terminal] += st.charge * dStore[st.index];
    }
    // a conductor's face charge, carried in through its contact (the metal's RC, an impulse)
    for (const { st, terminal } of conductorFaces) held[terminal] += st.charge * dStore[st.index];
    let net = 0, gross = 0, roundoff = 0;
    const terminals = {};
    for (let k = 0; k < nT; k++) {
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
    energy.jump(old, candidate, dStore, model.terminals.map((t) => terminals[t.name].charge));
    if (recorded) {
      for (let k = 0; k < nT; k++) trace.passedNow[k] += terminals[model.terminals[k].name].charge;
      trace.havePrev = false; // (the jump's charge is no step's: the next is BE)
    }
    stepChargeValid = false;
    const spare = old;
    old = candidate; candidate = spare;
    allow(old.ws, true);
    dtLast = 0;
    switched = false;
    // (the projected state is the steps' start: its excursion counts, and its levels' weights)
    excursionTo(old); levelWeights(old);
    return null;
  }

  // Each step's Newton starts from the line through its history where it has one (BDF2's previous point, the
  // same one the time formula reads): x + (h/h_last)·(x − x_prev), an iteration a solve fewer than from x
  // alone. A step after a breakpoint or a jump has no history and starts from x, and so does a fixed step:
  // one far longer than a fast transient already over would carry the transient's slope past it. Adaptive
  // steps follow the dynamics.
  const lean = new Float64Array(L.n), predU = new Float64Array(L.n), predLo = new Float64Array(L.n), potentialSlot = Uint8Array.from(L.kind, (k) => Number(k === 'phi' || k === 'level'));
  function solveStep(out, start, previous, h, last) {
    const guess = () => {
      out.u.set(start.u);
      out.uLo.set(start.uLo);
      if (predictFor === out) {
        // (where Milne's estimate will judge this step and its predictor came closer than this linear start
        // on the step before: Newton starts from the predictor, the quadratic through the last three states)
        predictor(h, last, hOldest, out.u, out.uLo);
      } else if (!fixed && previous && last > 0) {
        for (let k = 0; k < L.n; k++) lean[k] = (start.u[k] - previous.u[k]) + (start.uLo[k] - previous.uLo[k]);
        addToState(out.u, out.uLo, lean, h / last);
      }
    };
    guess();
    eqn.use(start, previous, h, last);
    // (a current- or resistance-driven terminal's row read at a cut: terminal-cuts.js)
    const cut = eqn.cutEquation(start.ws);
    const ordinary = cut ?? eqn;
    const ordinaryRun = cut ? (cutNewton ??= stepNewton(model, opts, diagnostics, cut.size)) : project;
    // A successful island solve has resolved a balance its original rows lost.
    // Keep that basis while the same drive and a weak island are present.
    let island = preferIslands && sameV(start.V, out.V) ? eqn.islandEquation(start.ws) : null;
    if (island) {
      if (!solveIsland(island, out)) return null;
      out.u.set(start.u); out.uLo.set(start.uLo);
    }
    lastEq = ordinary; lastRun = ordinaryRun;
    // (after a Gauss retry that converged, the next steps take that form first: the same rows, read as their
    // change over the step, held to stepTol with no floor, as the retry is, since each retry costs the 24
    // iterations before it. A step it fails is taken as a step out of the mode is: the ordinary rows with
    // their floor, then the island and Gauss retries (this form's again, from where the ordinary rows
    // stopped), and the mode ends there unless that retry converges. It doesn't end as the steps grow past
    // ε/σ: ended there, the ordinary rows stall again or take their floor, at more cost. Its absolute rows
    // are audited at every step, check() in step-equation.js, so a carried residual that grew would end it
    // there)
    if (preferAnchor && !island && eqn.anchorGauss()) {
      diagnostics.gaussFirst = (diagnostics.gaussFirst ?? 0) + 1;
      const first = ordinaryRun(ordinary, out);
      if (!first) return null;
      // (under adaptive steps a miss rejects the step, which is retried at half the length in the same form;
      // a second miss before a step is accepted falls back, and so does every miss once they pass a tenth of
      // the steps accepted, since a form that missed at every other solve would never see a step and its
      // halves all converge, and stall the call at its start. Fallen back at once, a step takes the ordinary
      // rows to their rounding, the very floor the mode is for, which the carried error, truncation's and not
      // rounding's, doesn't see)
      if (!fixed && !anchorMissed && (diagnostics.gaussFirstMisses ?? 0) < 2 + diagnostics.accepted / 10) {
        anchorMissed = true;
        diagnostics.gaussFirstMisses = (diagnostics.gaussFirstMisses ?? 0) + 1;
        return `the first form (Gauss's rows as their change over the step): ${first}`;
      }
      anchorMissed = false;
      diagnostics.gaussFirstFallbacks = (diagnostics.gaussFirstFallbacks ?? 0) + 1;
      preferAnchor = false;
      eqn.anchorGauss(false);
      guess();
    }
    const why = ordinaryRun(ordinary, out, newtonFloor);
    if (!why) return null;
    // (a battery's particle, its terminal's row read by what its lithium stores: step-equation.js hostEquation. Its surface empty or full, or
    // far up or down a cliff of its curve, the row as it is holds its V by rounding alone, and no shorter step mends that)
    const host = eqn.hostEquation(start.ws);
    if (host) {
      diagnostics.hostRetries = (diagnostics.hostRetries ?? 0) + 1;
      guess();
      if (!solveIsland(host, out)) return null;
    }
    // (on island rows, a fixed step that stalled or missed its cut audit; an adaptive one only where it
    // missed the cut, its rows converged: a stall there is halved, the controller's answer to a step too long
    // for Newton, but a missed cut is an island's level lost to the plain rows' round-off, which a shorter
    // step doesn't mend, as a MOS gate step's inversion fill shows: test/mos-fill.test.js)
    if (!island && (fixed ? /^(Newton (stalled|exceeded)\b|the storage and flux at a cut)/ : /^the storage and flux at a cut/).test(why)) {
      if (sameV(start.V, out.V)) island = eqn.islandEquation(start.ws);
      else {
        out.u.set(start.u); out.uLo.set(start.uLo);
        evaluate(model, out.u, out.uLo, out.V, out.ws);
        island = eqn.islandEquation(out.ws);
      }
      if (island) {
        out.u.set(start.u); out.uLo.set(start.uLo);
        diagnostics.islandRetries = (diagnostics.islandRetries ?? 0) + 1;
        ladders.advanceIsland++;
        if (!solveIsland(island, out)) {
          preferIslands = true;
          return null;
        }
      }
    }
    if (ordinaryRun.nearRoundoff && why.startsWith('Newton exceeded') && eqn.anchorGauss()) {
      diagnostics.gaussRetries = (diagnostics.gaussRetries ?? 0) + 1;
      lastEq = ordinary; lastRun = ordinaryRun;
      if (!ordinaryRun(ordinary, out)) { preferAnchor = true; return null; }
    } else if (/^the storage and (flux at a cut|sources)/.test(why) && eqn.anchorGauss()) {
      // A converged step whose storage audit fails: its rows passed, but the same rounding moves the field,
      // so the fluxes, by more than the audit's 1e-8 of them, which the rows (to levelTol of a box's
      // capacity) can't see (a junction stepped from sharp seeds misses its cut audit by such a margin at
      // every step size). Retried from the step's start in Gauss's stable form, held to stepTol and the same
      // audits.
      diagnostics.gaussRetries = (diagnostics.gaussRetries ?? 0) + 1;
      out.u.set(start.u); out.uLo.set(start.uLo);
      lastEq = ordinary; lastRun = ordinaryRun;
      if (!ordinaryRun(ordinary, out)) { preferAnchor = true; return null; }
    }
    return why;
  }

  function solveIsland(island, out) {
    lastEq = island;
    lastRun = stepNewton(model, opts, diagnostics, island.size);
    return lastRun(island, out, newtonFloor);
  }

  let currentLimited = false, floorLimited = false, coarseFactor = null, predictFor = null, predictorCloser = false;
  // null if the latest trial has no estimate, empty if no quantity set its ratio.
  let errorWhere = null;
  const byChange = opts.errorScale === 'change';
  // each step's local tolerance, κ·rtol: κ = √rtol makes the error at the end proportional to rtol (the head);
  // (A rerun for a floating V, advanceRun, steps as at rtol·control.tolerance, its promise still rtol's.)
  const rtolL = kappa * stepRtol;
  // the norm's state part between two samples, b against a (potentials in thermal units, each stored
  // amount against its own scale; byChange's change is c's since the step's start)
  // (e: b's own error, a = b − e, read to first order: each potential's gap e itself, each store's change
  // S_x(b)·e from b's slopes, linearChanges below, and no evaluation of a; Milne's storageGap)
  function statesError(a, b, c, e = null) {
    errorWhere = '';
    floorLimited = false;
    mostAt(b); // (b's motions read afresh: a trial sample is reused)
    if (e) linearChanges(b, e, dStore); else changes(a, b, dStore, dPlate);
    let error = 0;
    for (let r = 0; r < L.n; r++) {
      if (!potRow[r]) continue;
      // Potential error in thermal units; keep the comparison independent of the absolute
      // reference of a chemical level or of the voltage gauge (its weight, above: a level's concentrationAtol,
      // a potential's excursion since the promise began, b's own included)
      const gap = e ? e[r] : (b.u[r] - a.u[r]) + (b.uLo[r] - a.uLo[r]);
      const ratio = Math.abs(gap) / (kappa * (opts.atol + stepRtol) * weightOf(r, b) || Number.MIN_VALUE);
      if (ratio > error) errorWhere = L.keys[r];
      error = Math.max(error, ratio);
    }
    for (const st of L.stores) {
      if (st.row < 0 && st.terminal < 0) continue;
      const j = st.index;
      const size = Math.max(Math.abs(e ? b.ws.amount[j] - dStore[j] : a.ws.amount[j]), Math.abs(b.ws.amount[j]));
      // (errorScale 'change': rtol of the amount's change over the step, at least the step Newton's
      // resolution of it, 64·levelTol of the amount)
      // ('change' sums over the steps to rtol of each amount's change over the run, a bound at the end
      // already: it takes rtol, not κ·rtol, which would only put every step on the floor below)
      const byRtol = Math.max(byChange ? stepRtol * Math.abs(c.ws.amount[j] - old.ws.amount[j]) : rtolL * size, kappa * (opts.atol + stepRtol) * capacityAt(st, b.ws));
      const floor = byChange ? 64 * opts.levelTol * size : 0;
      const ratio = Math.abs(dStore[j]) / (atolOf[j] + amountOwn[j] + amountFloor[j] + Math.max(byRtol, floor) || Number.MIN_VALUE);
      if (ratio > error) {
        error = ratio;
        errorWhere = st.id ?? L.keys[st.row] ?? '';
        floorLimited = floor > byRtol;
      }
    }
    return error;
  }
  // each store's change under a small change v of the unknowns, to first order at an evaluated point: its
  // slopes (∂S/∂input) times each input's form along v (the drive held)
  function linearChanges(point, v, into) {
    const slopes = point.ws.slopes;
    for (const st of L.stores) {
      let d = 0;
      for (let k = 0; k < st.inputs.length; k++) {
        const { slots, weights } = st.inputs[k].form;
        let w = 0;
        for (let q = 0; q < slots.length; q++) w += weights[q] * v[slots[q]];
        d += slopes[st.offset + k] * w;
      }
      into[st.index] = d;
    }
    return into;
  }
  function estimate(h, q, q1, rest) {
    currentLimited = false;
    let error = statesError(candidate, fine, fine);
    for (let k = 0; k < coarseI.length; k++) {
      const size = Math.max(Math.abs(eqn.current[k]), Math.abs(coarseI[k]));
      // Differentiating charge amplifies the Gauss solve's round-off by 1/h, which refining in time can't
      // resolve: the two solves' floors are in the scale, as the promise counts a current's resolution.
      // (Subtracted from the gap instead, max(0, gap − floor), where the floor is about κ·rtol·|I|, the ratio
      // jumps from 0 to several times the scale over a factor of 2 in h, and the controller chatters on it,
      // locked to the landings.)
      const gap = Math.abs(eqn.current[k] - coarseI[k]);
      // (plain stepRtol, not κ·stepRtol: the instantaneous current gap is already O(h²), so plain rtol scales
      // h ∝ rtol^(1/2) while statesError keeps κ·rtol on the accumulating stores; head contract)
      // (the floors doubled with the gap: the 2 below is the half steps' factor for a truncation error, and
      // rounding doesn't double, so a gap within the two solves' floors reads under 1. Not doubled, two
      // solves alternating by Newton's last correction read over 1 at every short step:
      // test/advance-opening.test.js)
      const ratio = gap / (currentAtol[k] + stepRtol * size + 2 * (coarseFloor + eqn.currentFloor) || Number.MIN_VALUE);
      if (ratio > error) {
        error = ratio;
        errorWhere = model.terminals[k].name;
        currentLimited = true;
        floorLimited = false;
      }
    }
    // For equal half steps the BE endpoint difference is half the coarse local
    // error. The smooth BDF2 cubic defect gives a smaller multiplier for ratios
    // up to two. Use the conservative factor for both methods and for readouts.
    return 2 * overSums(error, sums.halves(h, q, q1, ratesOf(candidate, coarseI, coarseX), middleX, ratesOf(fine, eqn.current, fineX), rest, sumFloors(h, fine)));
  }
  // The sums a run adds up, its terminals' charges and their work, judged with the step (step-sums.js): the rates at a solved
  // point (each terminal's current, and ΣV·I), and what a sum can resolve (the currents' atol, the charges' round-off)
  const sums = stepSums(nT, stepRtol, state?.history?.milne?.sums), coarseX = new Float64Array(nT + 1), middleX = new Float64Array(nT + 1), fineX = new Float64Array(nT + 1), floorX = new Float64Array(nT + 1);
  const voltsAt = (point, t) => (L.terminalSlot[t] >= 0 ? point.u[L.terminalSlot[t]] + point.uLo[L.terminalSlot[t]] : point.V[t]) * model.VT;
  function ratesOf(point, current, into) {
    into[nT] = 0;
    for (let t = 0; t < nT; t++) { into[t] = current[t]; into[nT] += voltsAt(point, t) * current[t]; }
    return into;
  }
  function sumFloors(h, point) {
    floorX[nT] = 0;
    for (let t = 0; t < nT; t++) { floorX[t] = h * currentAtol[t] + 2 * FARADAY * coarseNoise; floorX[nT] += Math.abs(voltsAt(point, t)) * floorX[t]; }
    return floorX;
  }
  // (a step the sums refuse is sized as one a current does)
  function overSums(error, ratio) {
    if (!(ratio > error)) return error;
    currentLimited = true; floorLimited = false; errorWhere = model.terminals[0].name;
    return ratio;
  }

  // errorEstimate 'milne' (the default): the step's solution (the corrector) against a quadratic predictor
  // through the last three accepted samples, Milne's device, in place of the two half steps: one Newton solve
  // a step instead of three. Taken on a BDF2 step once three steps are accepted since the call's start (or
  // its carried chain's), a breakpoint or a jump; before, the two half steps.
  // The gap is taken in the stored amounts, where BDF2's error is: each store's change and each terminal
  // charge's over the step against the predictor's through the last three samples' storage, ΔS + l₁·ΔS₁ +
  // l₀·(ΔS₁ + ΔS₂) (the l's the predictor's weights), as the charge passed is below; then through the step's
  // own factor, e = J⁻¹·a·(the gap's rows) (step-equation.js storageRows, one substitution), which gives the
  // potentials theirs and leaves a stiff or algebraic row only the error its coupling gives it (Shampine's
  // filter); its norm is statesError between the trial and the trial less e, read to first order from the
  // trial's own evaluation (each potential's gap e, each store's change S_x·e), the trial less e never
  // evaluated. (A predictor through the unknowns reads their third derivative, a level's ln-amount's, not the
  // amounts': u‴ = S‴/S − 3S′S″/S² + 2(S′/S)³, and where an amount swings tenfold, on a limit cycle, the gap
  // takes the wrong sign on its slow limb.)
  // The gap reads g·S‴: the predictor's own error h·H·HH/6 (H = h + h₁, HH = H + h₂) plus its history's, the
  // step's committed error Δ less the line through the last two (D, below), Δ = c·S‴ with c = L(q)·h³ +
  // (b/a)·c₋₁ (BDF2's local error from exact history, L(q) = (1+q)²/(6q(1+2q)), 2/9 at equal steps, plus the
  // last step's error leaking through its history, b/a). The estimate is 1.5·L(q)·h³·S‴, what a step commits
  // at equal steps (1/3 against 2/9); the memory, which the controller (sizing the next step from this one's
  // estimate alone) doesn't follow, is left out: read with it, the steps chatter, cycling through ×0.4–1.8
  // every few steps. So it reads 1.0 of what a step commits at equal steps, 0.79 after a halving, 1.22 after
  // a doubling, 0.78 while steps shrink by 0.8 a step. (A gap through the unknowns scaled by C = |a·h³ −
  // b·(H³ − h³)|/(a·h·H·HH), 2/9 at equal steps, is right from exact history, 11/9 of the error; but in a run
  // the history is the integrator's own, its error drifting by Δ a step, so it reads the predictor's error
  // alone, 0.67 of what a step commits at equal steps and 0.39 after a halving.)
  // A terminal's current is checked on the charge it passed, P: over a step ΔP = (h·I + b·ΔP₋₁)/a (record's
  // charge, BE's h·I), so a·ΔP − b·ΔP₋₁ = h·I, BDF2's own integral of the current, which errs as a state does
  // at any step ratio. The gap is ΔP against its predictor through the last three P's, judged against
  // h·(currentAtol + rtol·|I|) plus the charges' round-off, each step's F·chargeNoise (step-equation.js: a
  // terminal's own terms' rounding and the Gauss rows' Newton residuals, in charge units, no 1/h; the
  // ledger's floor, every Gauss row's rounding, overstates it many times and would stall the accuracy at a
  // tight rtol). Not the currents themselves: each is F·ΔQ/h through BDF2's formula, whose bias −c(q)·h²·Q‴
  // depends on the step ratio, so after a change of ratio, at each landing of a record, the gap would be the
  // biases' difference, which a shorter step doesn't shrink; and the currents' round-off goes as 1/h, so a
  // shorter step reads worse once short steps fill the history.
  // Measured, not proved: within the promise on the fifteen devices at rtol 1e-3, 1e-4 and 1e-6, at about
  // half step doubling's factorizations; near the charges' floor it rejects single steps and doesn't
  // collapse, a halved step reading lower.
  const milne = !fixed && method === 'bdf2' && opts.errorEstimate === 'milne';
  const oldest = milne ? sample(model) : null, pred = milne ? sample(model) : null, filtered = milne ? sample(model) : null;
  // (Milne's e at the last estimate: filtered, the trial less e, is read from it, never evaluated)
  const milneE = milne ? new Float64Array(L.n) : null, gradStep = milne ? new Float64Array(L.n) : null;
  // (ΔP of the last two accepted steps, and their charge floors)
  const passed = milne ? [new Float64Array(nT), new Float64Array(nT)] : null, passedFloor = [0, 0];
  // (each store's change and each terminal charge's over the last two accepted steps, the predictor's
  // history in the stored amounts; the step being tried's, taken once a trial; the gap; and the
  // committed coefficient c of the last two accepted steps, Δ = c·S‴, 0 for a BE step)
  const nS = L.stores.length;
  const stored = milne ? [new Float64Array(nS), new Float64Array(nS)] : null, plated = milne ? [new Float64Array(nT), new Float64Array(nT)] : null;
  const stepS = milne ? new Float64Array(nS) : null, stepQ = milne ? new Float64Array(nT) : null, gapS = milne ? new Float64Array(nS) : null, gapQ = milne ? new Float64Array(nT) : null;
  const committed = [0, 0];
  let stepTaken = false, milneCheck = pred;
  // (hOldest: the step from the oldest sample to older, kept as a step, not a difference of clock times: late
  // on the clock the difference loses the step's low bits, and a run there would no longer be the one at 0 to
  // the bit)
  let tOldest = NaN, hOldest = NaN, depth = 0;
  if (milne) {
    diagnostics.milne = 0;
    // (a call that continues a history without the chain: the last step's charge as h·I, its ledger's;
    // the error that leaves falls by b/a, a third at equal steps, each step before the estimate reads it)
    if (dtLast > 0) model.terminals.forEach((t, k) => { const T = state.terminals?.[t.name]; passed[0][k] = (state.lastStep ?? 0) * (T?.ledger?.current ?? 0) || 0; });
  }
  // (the chain carried in by a state whose BDF2 history this call continues: state.history.milne)
  const chain = milne && dtLast > 0 ? state.history.milne : undefined;
  if (chain !== undefined) {
    const nT0 = nT;
    // (a chain of depth 1, a call of one step, has no sample before its previous: its oldest is none, and the
    // estimate reads one only from depth 3, each step setting it. Required, the call after a call of one step
    // would refuse its own history: the first frame of a budget's chain, a step of initialStep = by)
    if (!(chain && Number.isSafeInteger(chain.depth) && chain.depth >= 0 &&
      (chain.depth < 2 || (validPair(chain.oldest ?? {}, L.n) && Number.isFinite(chain.oldest.time) && chain.oldest.time <= older.time)) &&
      Array.isArray(chain.passed) && chain.passed.length === 2 &&
      chain.passed.every((P) => P instanceof Float64Array && P.length === nT0 && P.every(Number.isFinite)) &&
      Array.isArray(chain.floors) && chain.floors.length === 2 && chain.floors.every((f) => Number.isFinite(f) && f >= 0) &&
      [chain.stores, chain.plates].every((pair, i) => Array.isArray(pair) && pair.length === 2 && pair.every((v) => v instanceof Float64Array && v.length === (i ? nT : nS) && v.every(Number.isFinite))) &&
      Array.isArray(chain.committed) && chain.committed.length === 2 && chain.committed.every((c) => Number.isFinite(c) && c >= 0))) return fail('invalid transient history (its Milne chain, state.history.milne)');
    depth = chain.depth;
    if (depth >= 2) {
      oldest.u.set(chain.oldest.u); oldest.uLo.set(chain.oldest.uLo); tOldest = chain.oldest.time;
      hOldest = Number.isFinite(chain.step) && chain.step > 0 ? chain.step : older.time - tOldest;
    }
    chain.passed.forEach((P, k) => passed[k].set(P)); chain.floors.forEach((f, k) => { passedFloor[k] = f; });
    chain.stores.forEach((v, k) => stored[k].set(v)); chain.plates.forEach((v, k) => plated[k].set(v)); chain.committed.forEach((c, k) => { committed[k] = c; });
  }
  // Each terminal's charge over the step, what Milne's charge check can resolve (mol/m², the ledger's units):
  // its own terms' rounding (step-equation.js chargeNoise), and every Gauss row's rounding and Newton
  // residual weighted by the terminal's sensitivity to it, its Ramo weight |λ_r| (the reading's, refreshed at
  // the start, a jump and each landing): in a dielectric every row's charge reaches a terminal by Gauss's
  // law, λ ~ 1, and its rounding with it; in a neutral bath, none but its plate's. Where no λ was found,
  // every row unweighted, the ledger's floor. (The ledger's floor everywhere can be ~100× the weighted one on
  // a redox cell, and at a tight rtol it sets every step, the error no longer falling with rtol; the
  // terminal's own terms alone are far too fine, and the steps collapse in a reverse diode's first
  // femtoseconds.)
  const chargeRows = chargeRowsOf(L);
  function chargeNoise(h, useOlder) {
    const q = useOlder ? h / dtLast : 0, a = 1 + q / (1 + q), b = q * (q / (1 + q));
    const lambdaOf = (t) => (sc.state.ok && sc.held[t] ? sc.lambda[t] : null);
    return eqn.chargeNoise + chargeWorst(nT, chargeRows, lambdaOf, candidate.ws.scale, old.ws.scale, candidate.ws.F, a, b);
  }
  // BDF2's committed coefficient for a step of h after h1: Δ = c·S‴, c = L(q)·h³ + (b/a)·c₋₁ (below)
  function committedNext(h, h1) {
    const q = h / h1, a = 1 + q / (1 + q), b = q * (q / (1 + q));
    return (((1 + q) * (1 + q)) / (6 * q * (1 + 2 * q))) * h * h * h + (b / a) * committed[0];
  }
  // the gap in the stored amounts, through the step's factor: the state's error, e = J⁻¹·a·(the gap's
  // rows), its norm (statesError) between the trial and the trial less e. NaN where it can't be had.
  function storageGap(l1, l0) {
    changes(old, candidate, stepS, stepQ); stepTaken = true;
    const s0 = stored[0], s1 = stored[1], q0 = plated[0], q1 = plated[1];
    for (let j = 0; j < nS; j++) gapS[j] = stepS[j] + l1 * s0[j] + l0 * (s0[j] + s1[j]);
    for (let t = 0; t < nT; t++) gapQ[t] = stepQ[t] + l1 * q0[t] + l0 * (q0[t] + q1[t]);
    const q = lastEq, op = lastRun?.op;
    if (!q?.storageRows || !op) return NaN;
    const B = buffers(q.size);
    q.storageRows(gapS, gapQ, B.rhs);
    // (an estimate wants two digits: the factor's first substitution, no refinement, and nothing measured)
    try { op.solve(B.rhs, B.sol, { refine: false }); } catch { return NaN; }
    for (let k = 0; k < L.n; k++) if (!Number.isFinite(B.sol[k])) return NaN;
    // (the trial less e, read to first order from the trial's own evaluation: its potentials' gaps are e, its
    // stores' changes S_x·e, statesError's linear form, sparing an evaluation a step for an estimate that
    // wants two digits, where e is κ·rtol of a thermal unit and the second order is that much of the first.
    // The step's current check reads its current there the same way, the step loop's, milneE)
    for (let k = 0; k < L.n; k++) milneE[k] = B.sol[k];
    return statesError(null, candidate, candidate, milneE);
  }
  // Milne's quadratic predictor through the last three accepted states at the step's end, into (u, uLo),
  // as a pair: old + l₁·(older − old) + l₀·(oldest − old), the weights summing to one, each difference
  // taken as the linear start takes its lean, so the state's low word stays (a floating level held by
  // leaks lives there). A start for the step's Newton (solveStep), which evaluates it as its first measure.
  function predictor(h, h1, h2, u, uLo) {
    const H = h + h1, HH = H + h2;
    const l1 = -(h * HH) / (h1 * h2), l0 = (h * H) / ((h1 + h2) * h2);
    u.set(old.u); uLo.set(old.uLo);
    for (let k = 0; k < L.n; k++) lean[k] = l1 * ((older.u[k] - old.u[k]) + (older.uLo[k] - old.uLo[k])) + l0 * ((oldest.u[k] - old.u[k]) + (oldest.uLo[k] - old.uLo[k]));
    addToState(u, uLo, lean, 1);
  }
  function milneEstimate(h, h1, h2, rest) {
    const H = h + h1, HH = H + h2;
    const l2 = (H * HH) / (h1 * (h1 + h2)), l1 = -(h * HH) / (h1 * h2), l0 = (h * H) / ((h1 + h2) * h2);
    const q = h / h1, a = 1 + q / (1 + q), b = q * (q / (1 + q));
    // (what the step commits, Δ = c·S‴, against what the gap reads, g·S‴: the predictor's error h·H·HH/6
    // plus the history's, Δ less the line through the last two Δ's)
    const cNew = committedNext(h, h1), D = (h * committed[0]) / h1 + (h * H * (committed[0] / h1 - committed[1] / h2)) / (h1 + h2);
    const g = (h * H * HH) / 6 + cNew - D;
    const C = Math.abs(a * h * h * h - b * (H * H * H - h * h * h)) / (a * h * H * HH);
    const factor = g > 0 ? (1.5 * ((1 + q) * (1 + q)) / (6 * q * (1 + 2 * q)) * h * h * h) / g : C;
    currentLimited = false;
    let error = storageGap(l1, l0);
    milneCheck = filtered;
    if (!Number.isFinite(error)) {
      milneCheck = pred;
      diagnostics.milneUnfiltered = (diagnostics.milneUnfiltered ?? 0) + 1;
      for (let k = 0; k < L.n; k++) {
        pred.u[k] = l0 * (oldest.u[k] + oldest.uLo[k]) + l1 * (older.u[k] + older.uLo[k]) + l2 * (old.u[k] + old.uLo[k]);
        pred.uLo[k] = 0;
      }
      pred.V.set(candidate.V);
      evaluate(model, pred.u, pred.uLo, pred.V, pred.ws);
      error = statesError(pred, candidate, candidate);
    }
    // (the currents on the charge each passed: checked on their readings instead, each one's error under e
    // against currentAtol + rtol·|I|, a current at its zero crossing comes back several times its scale,
    // and its call reruns)
    // (P_c − P_p = ΔP + l₁·ΔP₁ + l₀·(ΔP₁ + ΔP₂), the weights summing to 1)
    // (the floor: each step's charge known to F·chargeNoise, step-equation.js: a terminal's own terms and the
    // Gauss rows' residuals. The ledger's floor, every Gauss row's rounding, is tens of times the residuals
    // on a redox cell and above the check's tolerance at a tight rtol, where the steps would stop shrinking
    // with rtol)
    const floor = (FARADAY * coarseNoise) / a + (Math.abs(l1) + Math.abs(l0)) * passedFloor[0] + Math.abs(l0) * passedFloor[1];
    for (let k = 0; k < coarseI.length; k++) {
      const dP = (h * coarseI[k] + b * passed[0][k]) / a, gap = Math.abs(dP + l1 * passed[0][k] + l0 * (passed[0][k] + passed[1][k]));
      // (plain stepRtol, not κ·stepRtol: dividing the O(h³) charge gap by h makes this check O(h²), so
      // plain rtol scales h ∝ rtol^(1/2) while storageGap keeps κ·rtol on the accumulating stores)
      const ratio = gap / (h * (currentAtol[k] + stepRtol * Math.abs(coarseI[k])) + floor || Number.MIN_VALUE);
      if (ratio > error) {
        error = ratio;
        errorWhere = model.terminals[k].name;
        currentLimited = true;
        floorLimited = false;
      }
    }
    error = overSums(error, sums.smooth(h, h1, h2, ratesOf(candidate, coarseI, coarseX), rest, sumFloors(h, candidate)));
    diagnostics.milne++;
    return factor * error;
  }

  // The trace (options.record): at each record time, each terminal's V (the drive's where held at a
  // voltage, else its unknown), its current (the accepted step's, as the state's terminals report
  // it) and passed, the charge it has passed into the device since the call began (C/m²), booked by
  // each step's time formula (bookCharge) with each jump's impulse whole. Each record time is
  // landed on (the step cut to end there), except under promise: false, where one inside a step is read
  // from that step's interpolant (denseRecord).
  const nt = nT;
  const trace = recorded && {
    next: 0, t: [], V: model.terminals.map(() => []), current: model.terminals.map(() => []), currentError: model.terminals.map(() => []), currentResolution: model.terminals.map(() => []), currentScale: model.terminals.map(() => []), passed: model.terminals.map(() => []),
    passedNow: new Float64Array(nt), prev: new Float64Array(nt), havePrev: false,
    // (a dense point's: the passed charge and the step's charge before this step, and the drive there)
    passedBefore: new Float64Array(nt), prevBefore: new Float64Array(nt), denseV: new Float64Array(L.drives),
    // (record.probe: its readings at each time, of the state there, as solution() reads a stepped state:
    // its unknowns, its drive and the step's face ties)
    probe: opts.record.probe, samples: [],
    light: L.lights.map(() => []), // (each light's multiple at each time)
  };
  const recordLight = (V) => L.lights.forEach((_, k) => trace.light[k].push(V[nT + k]));
  // (a stepped state whose BDF2 history this call continues: its last step's charge, as that call booked it
  // (state.history.charge), for the first step's formula. That step's h·I is a·ΔQ − b·ΔQ_prev under BDF2, not
  // ΔQ, and taken for it, Σ passed over chained calls would drift from the plates' charge. Its h·I where a
  // state carries none.)
  const stepCharge = new Float64Array(nt);
  let stepChargeValid = false;
  if (state?.history && dtLast > 0 && !switched) {
    const c = state.history.charge;
    if (c instanceof Float64Array && c.length === nt && c.every(Number.isFinite)) { stepCharge.set(c); stepChargeValid = true; }
    else if (state.terminals && state.lastStep > 0) {
      model.terminals.forEach((t, k) => { const T = state.terminals[t.name]; stepCharge[k] = state.lastStep * (T?.ledger?.current ?? T?.current ?? NaN); });
      stepChargeValid = stepCharge.every(Number.isFinite);
    }
  }
  if (trace && stepChargeValid) { trace.prev.set(stepCharge); trace.havePrev = true; }
  // (record times inside a step read from its interpolant, denseRecord: promise: false's trace under
  // adaptive steps, its terminals and its probes, which read the step's interpolated state)
  const denseTrace = !!trace && !promised && !fixed;
  if (denseTrace && coarseTies.length && dtLast > 0 && state?.ties instanceof Float64Array && state.ties.length === coarseTies.length && state.ties.every(Number.isFinite)) { tiesBefore.set(state.ties); tiesBeforeOk = true; }
  const denseState = denseTrace && trace.probe ? { u: new Float64Array(L.n), uLo: new Float64Array(L.n), ties: new Float64Array(coarseTies.length) } : null;
  // each accepted step's charge by its time formula (below), every step: the next call's ΔQ_prev
  function bookCharge(h, q) {
    const a = (1 + 2 * q) / (1 + q), b = (q * q) / (1 + q);
    for (let k = 0; k < nt; k++) stepCharge[k] = (h * coarseI[k] + (q > 0 ? b * (stepChargeValid ? stepCharge[k] : h * coarseI[k] / q) : 0)) / a;
    stepChargeValid = true;
  }
  // Each step's charge as its time formula implies it (step-equation.js: h·I = a·ΔQ − b·ΔQ_prev, a = (1 +
  // 2q)/(1 + q), b = q²/(1 + q), q = h/h_prev, BE's q = 0): ΔQ = (h·I + b·ΔQ_prev)/a. Under BE it is h·I, the
  // step's current being its mean; under BDF2 the charge its derivative was taken of, so a terminal whose
  // current is all storage passes exactly its change of charge. (A trapezoid of step-end currents is first
  // order under BE and at a BDF2 run's first step.)
  // the trace as a result reads it: each terminal's V, current and passed at each time; the impulses; and
  // total, each terminal's passed over the call (at a refusal, to the last accepted step)
  function traceOut() {
    return {
      t: trace.t,
      ...(trace.probe && { samples: trace.samples }),
      terminals: Object.fromEntries(model.terminals.map((t, k) => [t.name, { V: trace.V[k], current: trace.current[k], ...(promised && { currentError: trace.currentError[k], currentResolution: trace.currentResolution[k], currentScale: trace.currentScale[k] }), passed: trace.passed[k] }])),
      ...(L.lights.length && { light: Object.fromEntries(L.lights.map((name, k) => [name, { multiple: trace.light[k] }])) }),
      total: Object.fromEntries(model.terminals.map((t, k) => [t.name, trace.passedNow[k]])),
      impulses: impulses.map((p) => ({ time: p.time, terminals: p.terminals })),
    };
  }
  if (trace) partial = () => traceOut();
  // a terminal whose V is an unknown (a held current's, a source's behind R): its carried error against
  // the potentials' tolerance, (rtol + atol)·V_T, at the end and at each landing of a trace (the worst,
  // currentPromise.voltage), held to the promise's 3× by advanceRun's rerun as a current is
  let worstVoltage = null;
  function voltageAt(at, landing) {
    if (carryLost) return;
    L.terminalSlot.forEach((ts, k) => {
      if (ts < 0) return;
      const ratio = Math.abs(E[ts]) / potTol(ts);
      if (!worstVoltage || ratio > worstVoltage.ratio) worstVoltage = { terminal: model.terminals[k].name, ratio, error: E[ts] * model.VT, scale: potTol(ts) * model.VT, ...(ownTracked && { own: Math.abs(E[ts] - Ein[ts]) / potTol(ts) }), ...weighed(ts), time: at, ...(landing && { landing }) };
    });
  }
  function record(h, q, dense = false, hp = 0) {
    const a = (1 + 2 * q) / (1 + q), b = (q * q) / (1 + q);
    // (a dense step's interpolant reads the passed charge before it and the step before's charge, as
    // this step's formula took it)
    if (dense) {
      trace.passedBefore.set(trace.passedNow);
      for (let k = 0; k < nt; k++) trace.prevBefore[k] = q > 0 ? (trace.havePrev ? trace.prev[k] : (h * coarseI[k]) / q) : 0;
    }
    for (let k = 0; k < nt; k++) {
      const dq = (h * coarseI[k] + (q > 0 ? b * (trace.havePrev ? trace.prev[k] : h * coarseI[k] / q) : 0)) / a;
      trace.passedNow[k] += dq;
      trace.prev[k] = dq;
    }
    trace.havePrev = true;
    // Near-breakpoint times have already been snapped, so a pending time past this step's reported end needs
    // its own reading, even a single ulp away.
    // (the current at a landing is the state's reading, refreshed there with its carried error and its
    // resolution, as at the call's end: a factorization a landing for the reading (the resolution reads the
    // step's own last factor, where it is live); where it can't be read, the step's ledger current and NaN.
    // Each landing is held to the promise as the end is: its ratio enters currentPromise, so a landing over
    // it reruns the call or refuses it. Judged at the end alone, a landing early in a long call could pass
    // far off its scale.)
    let reading;
    while (trace.next < recorded.length && recorded[trace.next] <= time) {
      // (whether the run has come to a row is the segment's clock's to say. One the clock reads here, part of a tick before the run is there,
      // waits for the step that is: read now, it was 15% off at 1e4 s. And a dense step's end is its own reading)
      const at = recorded[trace.next], past = at - origin - tau, here = at === time && (met || Math.abs(past) <= 1e-6 * h);
      if (!here && past > 0) break;
      trace.next++;
      if (dense && !here) { denseRecord(at, h, q, hp); continue; }
      trace.t.push(at);
      if (reading === undefined && !promised) reading = null; // (the step's ledger current)
      if (reading === undefined) {
        // (on the reader apart: the steps' λ, and their last reading, readLast, stay as the unrecorded
        // call's, so the next step's e-folds count no C·V̇ difference a re-read made)
        reading = finalReading(true, apart());
        // (no reading: each current there the ledger's, with no estimate, and named)
        if (reading) judgeLanding(reading); else for (const t of model.terminals) landingUnestimated.add(t.name);
        diagnostics.landingReadings = (diagnostics.landingReadings ?? 0) + 1;
      }
      if (promised) voltageAt(time, true);
      stateAt(time, true);
      for (let k = 0; k < nt; k++) {
        trace.V[k].push(L.terminalSlot[k] >= 0 ? (old.u[L.terminalSlot[k]] + old.uLo[L.terminalSlot[k]]) * model.VT : unscaled(old.V[k], model.VT));
        trace.current[k].push(reading ? reading.current[k] : coarseI[k]);
        if (promised) {
          trace.currentError[k].push(reading ? reading.error[k] : NaN);
          trace.currentResolution[k].push(reading ? reading.resolution[k] : NaN);
          trace.currentScale[k].push(reading ? scaleOf(reading.current[k], k, reading.resolution[k]) : NaN);
        }
        trace.passed[k].push(trace.passedNow[k]);
      }
      recordLight(old.V);
      if (trace.probe) trace.samples.push(trace.probe({ modelKey: model.key, u: old.u, uLo: old.uLo, driveSample: old.V, time, status: 'stepped', ...(coarseTies.length && { ties: coarseTies }) }));
    }
  }

  // The trace's first row, the call's start t0⁺ (recordStart): the state there after a jump's projection,
  // every call. V the drive's (the new drive's after a jump) or the unknown; current the state's reading
  // there, readLast where the promise read it (at the start, or after its jump), else read now (promise:
  // false, where no step ledger exists yet; one factorization, on the reading form's own plan, so the steps
  // are the unrecorded call's to the bit); NaN where it can't be read, never 0 or a guess; its currentError
  // the carried error's reading there (λ at the state, as errorsAt reads it), its resolution NaN (no step),
  // its scale the promise's; passed the jump's impulse whole (0 without one). Not judged as a landing: the
  // carried error is the state's, and a call continuing a carried-in state mustn't refuse at t0 before it
  // steps.
  // (promise: false, a call that continues a stepped state with no jump at t0: each terminal's current the
  // state holds, the last row of the call that returned it, so joined traces agree and a frame pays no
  // factorization for its row 0; null where the state is no stepped state of this device (a solve's, a
  // carry's: no reading of its own), the call jumped at t0, or a current isn't a number)
  const storedReading = () => (switched || relit || impulses.length ? null : lastReading());
  function lastReading() {
    if (state?.status !== 'stepped' || !state.terminals) return null;
    const v = Float64Array.from(model.terminals, (t) => state.terminals[t.name]?.current);
    return v.every(Number.isFinite) ? v : null;
  }
  let startRecorded = false;
  function recordStart() {
    startRecorded = true;
    const current = new Float64Array(nT).fill(NaN), error = new Float64Array(nT).fill(NaN);
    if (promised) {
      if (readable) { current.set(readLast); errorsAt(old, error, readLast, rateAfter(time)); }
    } else {
      const stored = storedReading();
      if (stored) current.set(stored);
      // (else read now, on the reader apart, so the steps are the unrecorded call's to the bit)
      else if (refreshReading(old, apart())) apart().read(old, current, rateAfter(time));
    }
    trace.t.push(time);
    for (let k = 0; k < nt; k++) {
      trace.V[k].push(L.terminalSlot[k] >= 0 ? (old.u[L.terminalSlot[k]] + old.uLo[L.terminalSlot[k]]) * model.VT : unscaled(old.V[k], model.VT));
      trace.current[k].push(current[k]);
      if (promised) {
        trace.currentError[k].push(error[k]);
        trace.currentResolution[k].push(NaN);
        trace.currentScale[k].push(scaleOf(current[k], k));
      }
      trace.passed[k].push(trace.passedNow[k]);
    }
    recordLight(old.V);
    if (trace.probe) trace.samples.push(trace.probe({ modelKey: model.key, u: old.u, uLo: old.uLo, driveSample: old.V, time, status: dtLast > 0 || impulses.length ? 'stepped' : state?.status ?? 'initial' }));
  }

  // A record time inside a step (promise: false: dense, above), read from the step's own interpolant, the
  // polynomial of its formula's order, rather than landed on. A BDF2 step's: each terminal's passed charge
  // the quadratic through the last two steps' charges, P(t_{n−1}) = −ΔQ_prev, P(t_n) = 0, P(t_{n+1}) = ΔQ,
  // the charges the BDF2 formula implies (record, above), and its current that quadratic's slope, which is
  // the step's own current at t_{n+1} exactly (h·I = a·ΔQ − b·ΔQ_prev is BDF2's derivative of it), so passed
  // and current are one curve; a terminal whose V is an unknown, the quadratic through the three states. A BE
  // step's (a call's first, one after a breakpoint or a jump, one past BDF2's ratio bound): P linear, the
  // current the step's own, its mean, and V the line between the two states. A terminal held at a voltage
  // reads the drive there. The steps are then the unrecorded call's to the bit, where landing on each record
  // time would cut a step and let a fine record grid set the steps.
  function denseRecord(at, h, q, hp) {
    const s = at - origin - tauBefore;
    // (the step's interpolant's weights on the states at t_{n−1}, t_n and t_{n+1}: BDF2's quadratic, BE's line)
    const w0 = q > 0 ? (s * (s - h)) / (hp * (hp + h)) : 0, w1 = q > 0 ? -((s + hp) * (s - h)) / (hp * h) : 1 - s / h, w2 = q > 0 ? (s * (s + hp)) / (h * (h + hp)) : s / h;
    sampleDrive(trace.denseV, at, 'right');
    trace.t.push(at);
    for (let k = 0; k < nt; k++) {
      const ts = L.terminalSlot[k], dq = trace.prev[k], dqPrev = trace.prevBefore[k];
      trace.V[k].push(ts >= 0 ? ((w0 ? w0 * (candidate.u[ts] + candidate.uLo[ts]) : 0) + w1 * (older.u[ts] + older.uLo[ts]) + w2 * (old.u[ts] + old.uLo[ts])) * model.VT : unscaled(trace.denseV[k], model.VT));
      trace.current[k].push(q > 0 ? -dqPrev * ((2 * s - h) / (hp * (hp + h))) + dq * ((2 * s + hp) / (h * (h + hp))) : dq / h);
      trace.passed[k].push(trace.passedBefore[k] + (q > 0 ? -dqPrev * w0 + dq * w2 : (dq * s) / h));
    }
    recordLight(trace.denseV);
    if (denseState) {
      // (a probe reads the step's interpolated state: its unknowns on the same weights, the drive at the
      // time, and each face tie's flux, a step's rate as the current is, on the line from the step before's
      // to the step's own (its own alone at a BE step, or where none came before: constant over it, as a
      // BE step's current))
      const { u, uLo, ties } = denseState;
      for (let r = 0; r < L.n; r++) u[r] = (w0 ? w0 * (candidate.u[r] + candidate.uLo[r]) : 0) + w1 * (older.u[r] + older.uLo[r]) + w2 * (old.u[r] + old.uLo[r]);
      uLo.fill(0);
      for (let j = 0; j < ties.length; j++) ties[j] = q > 0 && tiesBeforeOk ? tiesBefore[j] + ((coarseTies[j] - tiesBefore[j]) * s) / h : coarseTies[j];
      trace.samples.push(trace.probe({ modelKey: model.key, u, uLo, driveSample: Float64Array.from(trace.denseV), time: at, status: 'stepped', ...(ties.length && { ties }) }));
    }
    diagnostics.denseRecords = (diagnostics.denseRecords ?? 0) + 1;
  }

  // each landing's worst ratio to the promise's scale, and the terminals it couldn't estimate
  // (this call's own share of a current's estimate, where what came in is carried alone: ∇I·(E − Ein), on the ∇I just read)
  const ownOf = (t, scale) => { if (!ownTracked) return null; let s = 0; for (let k = 0; k < L.n; k++) s += grads[t][k] * (E[k] - Ein[k]); return { own: Math.abs(s) / scale }; };
  const landingUnestimated = new Set();
  // (the worst current, at the end or a landing, whose estimated error is over 3·(rtol·|I| + currentAtol) and
  // over its resolution, and within the promise only through the resolution the scale adds: the warning
  // advance.current-resolution, at the end below)
  let resolutionCarried = null;
  function carriedByResolution(k, r, scale, at, landing) {
    const e = Math.abs(r.error[k]), bare = scaleOf(r.current[k], k, 0);
    if (!(e > 3 * bare && e > r.resolution[k] && e <= 3 * scale)) return;
    if (!resolutionCarried || e / bare > resolutionCarried.ratio) resolutionCarried = { terminal: model.terminals[k].name, ratio: e / bare, error: r.error[k], current: r.current[k], resolution: r.resolution[k], time: at, ...(landing && { landing: true }) };
  }
  // Each terminal's largest current of those reported since the promise began (state.carried.largest, by name), this call's whole record
  // among them: what a small current's error is small beside, once the reruns are spent (chainsOwn). A peak hold, as a potential's
  // excursion is. Each counts for what is sure of it, less its own error. passedI: the largest any step of this call passed, reported or not (just after a jump, a spike between two readings).
  const sure = (I, error) => Math.max(0, Math.abs(I) - Math.abs(error || 0)) || 0;
  const largestI = Float64Array.from(model.terminals, ({ name }) => Math.max(state?.carried?.largest?.[name] ?? 0, sure(state?.terminals?.[name]?.current, state?.terminals?.[name]?.currentError)));
  const passedI = new Float64Array(nT);
  const judged = (k, r, scale, ratio, at) => {
    largestI[k] = Math.max(largestI[k], sure(r.current[k], r.error[k]));
    return { terminal: model.terminals[k].name, k, ratio, error: r.error[k], current: r.current[k], scale, time: at, ...ownOf(k, scale) };
  };
  // (beside: the current its error is within 3·rtol of; after: the one that passed unreported. Under 'global' alone, whose reruns come first: fixed steps
  // and 'local' return the estimate)
  const besides = ({ k, ...p }) => {
    const small = (I) => !fixed && opts.errorControl === 'global' && p.ratio > 3 && Math.abs(p.error) <= 3 * opts.rtol * I;
    return { ...p, ...(small(largestI[k]) ? { beside: largestI[k] } : small(passedI[k]) && { after: passedI[k] }) };
  };
  // (one over 3× that isn't small beside anything comes before any that is)
  const worse = (p, q) => { const a = p.ratio > 3 && !isSmall(p), b = q.ratio > 3 && !isSmall(q); return a === b ? p.ratio > q.ratio : a; };
  const worstOf = (list) => list.map(besides).reduce((w, p) => (!w || worse(p, w) ? p : w), null);
  // (each terminal's worst landing, by its ratio, and every one over 3×)
  const landings = [];
  function judgeLanding(r) {
    for (let k = 0; k < nT; k++) {
      const scale = scaleOf(r.current[k], k, r.resolution[k]), ratio = Math.abs(r.error[k]) / scale;
      if (!Number.isFinite(ratio)) { landingUnestimated.add(model.terminals[k].name); continue; }
      const p = judged(k, r, scale, ratio, time);
      carriedByResolution(k, r, scale, time, true);
      const j = landings.findIndex((q) => q.k === k && !(q.ratio > 3));
      if (ratio > 3 || j < 0) landings.push({ ...p, landing: true }); else if (ratio > landings[j].ratio) landings[j] = { ...p, landing: true };
    }
  }

  let nextEdge = after(t0), atBreakpoint = onStart || !!state?.atBreakpoint;
  // The step arithmetic runs on the offset tau from the segment's origin (t0, then each edge, exactly), so
  // the clock resolves steps relative to tau, not to t: a jump's femtosecond transient at t = 600 s is below
  // t's own resolution. Absolute times are formed only to sample a drive function and to report, and an edge or t1
  // is reported exactly. Where a call ends between two of the clock's ticks (a budget's stop, a condition met) its
  // state carries both, state.clock, and the next call goes on in the segment as one call would, to the
  // same refusal where its steps collapse. (A jump there starts a segment at t0, at what its tick leaves out.)
  let origin = own && !switched ? own.origin : t0, tau = own ? own.since - (origin === t0 ? t0 - own.origin : 0) : 0, ownEnd = !!own;
  let stepIndex = 1, segmentStart = tau, tauBefore = tau;
  const span = t1 - t0;
  // A linear drive (options.linearDrive) inside a segment, read on the segment's own clock: the line between its ends'
  // samples at tau. (Sampled at the rounded time, a ramp's rise over a step is off by the clock's grain over the step:
  // at t = 1 s, steps of 1e-14 s after a corner read a displacement current percents off, and none passed)
  const linear = typeof drive === 'function' && opts.linearDrive === true;
  const line = { from: new Float64Array(L.drives), to: new Float64Array(L.drives), origin: NaN, edge: NaN, start: 0 };
  function segment() {
    const edge = Math.min(nextEdge, t1);
    if (line.origin !== origin || line.edge !== edge) {
      // (from t0 where the segment began before this call, whose waveform may be another's there)
      const from = Math.max(origin, t0);
      sampleDrive(line.from, from, 'right'); sampleDrive(line.to, edge, 'left');
      line.origin = origin; line.edge = edge; line.start = from - origin;
    }
    return edge - origin - line.start;
  }
  function along(V, at) {
    const span = segment(), s = (at - line.start) / span;
    for (let k = 0; k < V.length; k++) V[k] = line.from[k] + (line.to[k] - line.from[k]) * s;
  }
  // (a state a budget stopped carries its call's cap, history.cap: a frame's span shrinks as the chain nears
  // to, and its own span/32 would take steps that shrink with it, until a frame short of to is at the clock's
  // resolution)
  // (also across a breakpoint the frame stopped on, as the straight run's control carries on through it) A
  // frame can end on a rejected attempt. Resume its proposal ahead of the original initialStep while the
  // start and step settings still match. Clone the opening's list before appending to it.
  const retrySettings = () => [...RETRY_OPTIONS.map((key) => opts[key]), opts.initialStep];
  const savedRetry = state?.stepRetry;
  const settings = savedRetry && retrySettings();
  const retry = !fixed && !switched && (!onStart || state?.atBreakpoint) &&
    savedRetry?.next > 0 && Number.isFinite(savedRetry.next) &&
    Array.isArray(savedRetry.settings) && savedRetry.settings.length === settings.length &&
    savedRetry.settings.every((value, index) => value === settings[index]) ? savedRetry : null;
  const carriedCap = retry?.cap ?? state?.history?.cap;
  const capIn = !fixed && typeof drive === 'function' && carriedCap > 0 && Number.isFinite(carriedCap) ? carriedCap : 0;
  // (none for a drive linear between its breakpoints, options.linearDrive: no sample can miss a feature)
  const maxStep = !fixed && typeof drive === 'function' && opts.linearDrive !== true ? Math.min(opts.maxStep, Math.max(opts.minStep, span / 32, capIn)) : opts.maxStep;
  // (history.next is the controller's proposal, kept through a knot, as a knot inside a call keeps it: the first
  // step after it is BE's, judged on its halves, and shortened where the corner asks. Started afresh, from the
  // smallest box's crossing time, each frame of a page that hands every call a ramp of its own climbed 26
  // doublings to the step the last one had. A promised call newly at a knot does start afresh. At a jump the
  // projection below limits the proposal by a starting step on the new drive.)
  const next = state?.history?.next;
  const nextIn = (!promised || !onStart || state?.atBreakpoint) && next > 0 && Number.isFinite(next) ? next : null;
  let step = Math.min(opts.step ?? retry?.next ?? opts.initialStep ?? nextIn ?? (dtLast && !switched ? dtLast : startingStep(L, old, span, noScale)), maxStep);
  if (!fixed) step = Math.max(opts.minStep, step);
  const lastRejection = () => diagnostics.lastRejection ? `: ${diagnostics.lastRejection}` : '';
  // When a held current has no steady state, its terminal's V can run away until the step underflows (its
  // double layers charged by the current the reaction can't carry, at hundreds of volts a second). Said so
  // only where it is so: at a current-held terminal whose V moved one way over the call's accepted steps
  // (away from zero) without slowing, and from whose last state solve, at that held current, finds no steady
  // state either.
  // (A relabelling of the underflow, never a refusal of its own.)
  // (the trail: accepted samples since the call's start, thinned by halves to at most 32, so it spans the
  // run-away, not the last steps' collapse, which covers picoseconds)
  const heldI = model.terminals.map((_, t) => kinds[t] === 'I' && L.terminalSlot[t] >= 0);
  // the store on a lattice nearest its limit at a state, if within 1e-4 of full or empty: a coverage
  // (an adsorbate's, a host's Frumkin sites or OCV table, p[0] its sites) or a lattice or Redlich–Kister model's
  // (statistics.js: p = [measure, a, kind, m, c_max, …])
  function saturated(point) {
    let best = null;
    for (const st of L.stores) {
      const p = st.params, a = point.ws.amount[st.index];
      // (an OCV table's host, ocv-coverage, its sites p[0] as coverage's)
      const theta = st.law.name === 'coverage' || st.law.name === 'ocv-coverage' ? a / p[0] : st.law.name === 'statistics' && (p[2] === 3 || p[2] === 4) ? a / (p[0] * p[4]) : NaN;
      if (!Number.isFinite(theta)) continue;
      const room = Math.min(theta, 1 - theta);
      if (room < 1e-4 && (!best || room < best.room)) best = { id: st.id, theta, full: theta > 0.5, room };
    }
    return best;
  }
  // A lattice full (or empty) where a held current enters it, at a state (the stall's words, below):
  // saturated()'s { id, theta, full }, and for an insertion host's species (a slab, or a solid sphere or
  // cylinder, the centre sealed) the most a surface at its limit carries in steadily at the host's mean fill
  // θ̄: a constant flux q into it makes a quasi-steady parabola in Φ = c_max·∫ D_chem dθ (host.js spreadOver: in c
  // itself, where the host is ideal), Φ_s − Φ̄ = q·R/(d + 2) (d = 1, 2, 3 for a slab, a cylinder, a sphere; R its
  // depth), so with the surface full (or empty) q_max = (d + 2)·c_max·∫ D_chem dθ/R from θ̄ to 1 (or 0 to θ̄), and as
  // a current F·q_max·A at the surface. (With the ideal host's D it came out above the current that had just filled one
  // whose ions attract.) null where nothing is within 1e-4 of its limit. (Unsaid, a filled surface's stall speaks in
  // solver words, a Newton stall at a level, for a physical limit.)
  function fullSurface(point) {
    const st = saturated(point);
    if (!st) return null;
    const { spec } = model, grid = spec.grid, store = L.stores.find((q) => q.id === st.id), r = store?.row;
    if (!(r >= 0 && r < L.n)) return st;
    const i = L.species[r], g = L.node[r], k = grid.nodeRegion[g], mat = spec.materials[spec.regions[k].material], ins = mat.inserted?.get(i);
    const geo = spec.geometry, d = !geo || geo.type === 'planar' ? 1 : geo.r0 === 0 && grid.x[grid.regionStart[k]] === 0 ? { cylindrical: 2, spherical: 3 }[geo.type] : undefined;
    if (!ins || !d || !(mat.D[i] > 0)) return st;
    let held = 0, sites = 0;
    for (const q of L.stores) {
      if (q.row < 0 || q.row >= L.n || L.species[q.row] !== i || grid.nodeRegion[L.node[q.row]] !== k || !(q.law.name === 'coverage' || q.law.name === 'ocv-coverage')) continue;
      held += point.ws.amount[q.index]; sites += q.params[0];
    }
    const mean = held / sites, depth = grid.x[grid.regionEnd[k]] - grid.x[grid.regionStart[k]];
    const qMax = ((d + 2) * mat.D[i] * ins.cMax * (st.full ? spreadOver(store.law, store.params, mean, 1) : spreadOver(store.law, store.params, 0, mean))) / depth;
    return { ...st, mean, qMax, IMax: FARADAY * qMax * (d === 1 ? 1 : grid.area[g]), shape: ['slab', 'cylinder', 'sphere'][d - 1] };
  }
  // That surface where the current drives it to its limit, and not away: by what this call moved there, or, where that is under its rounding (the last steps
  // before the limit, all a frame may have), by what its stretch takes in. null else
  function driven(full) {
    const store = full && L.stores.find((st) => st.id === full.id);
    if (!store) return null;
    const moved = old.ws.amount[store.index] - amountStart[store.index], { lists, id } = model.facts.stretches;
    const into = Math.abs(moved) > 1e-12 * Math.abs(old.ws.amount[store.index]) ? moved : store.row >= 0 && store.row < L.n ? -lists[id[store.row]].reduce((sum, r) => sum + old.ws.F[r], 0) : 0;
    return into * (full.full ? 1 : -1) > 0 ? { ...full, store } : null;
  }
  // Gather the call's initial concentrations once. A contact passing a single charged species
  // can lose its supply even if the concentration falls everywhere by the same factor.
  const carrierStart = heldI.some(Boolean) ? leastOfMost(model, old.ws) : null, amountStart = heldI.some(Boolean) ? Float64Array.from(old.ws.amount) : null;
  const atStart = heldI.some(Boolean) ? { u: Float64Array.from(old.u), uLo: Float64Array.from(old.uLo), driveSample: Float64Array.from(old.V) } : null;
  const carriers = heldI.map((held, t) => held ? L.stores.filter((st) => st.of === 'species' && st.charge !== 0 && st.row >= L.n
    && L.readbacks[st.row - L.n].kind === 'supply' && L.readbacks[st.row - L.n].terminal === t && L.readbacks[st.row - L.n].node >= 0)
    .map((st) => ({ st, from: old.ws.amount[st.index] })) : []);
  function carrierOut(t, point, steady) {
    const [s] = carriers[t];
    if (carriers[t].length === 1 && fellTowardZero(s.from, point.ws.amount[s.st.index])) {
      return { id: s.st.id, ratio: point.ws.amount[s.st.index] / s.from };
    }
    // Past a fold, large voltage motion can itself deplete a species. Check that the ramp
    // towards the held current also found depletion at the transient's site.
    const sites = steady[rampDepletion];
    if (sites?.length) return ranDown(carrierStart, leastOfMost(model, point.ws), sites);
    return null;
  }
  let trail = [];
  // An oscillation the steps followed, for the check of the rest state a call ends at (restCheck, below):
  // a fixed generic projection of each accepted step's change in the potentials and levels, its sign
  // changes an oscillation's half periods (the last three kept, with the largest step since the last),
  // counted where the change is above Newton's floor; carried from call to call in state.history.wobble,
  // and reset at a jump or a breakpoint, whose kink turns the motion on its own.
  const wobbleW = new Float64Array(L.n);
  let wobbleSum = 0;
  for (let r = 0; r < L.n; r++) if (L.kind[r] === 'phi' || L.kind[r] === 'level' || L.kind[r] === 'V') { wobbleW[r] = Math.sin(1 + 2.399963 * r); wobbleSum += Math.abs(wobbleW[r]); }
  let turns = [], turnSign = 0, sinceTurn = 0, lastMove = Infinity, lastFlip = -Infinity, period = 0;
  // (the rest check's outcome for this record, carried by a chain: restCheck, below)
  let checked = null;
  // (a passage through zero carried in by a state whose history this call continues: history.passage,
  // { L, post, until } per terminal, so a call split at a crossing judges it as the straight one)
  const passIn = dtLast > 0 ? state.history.passage : undefined;
  if (passIn !== undefined) {
    const ok = (v, f) => Array.isArray(v) && v.length === nT && v.every(f);
    if (!(passIn && ok(passIn.L, (x) => Number.isFinite(x) && x >= 0) && ok(passIn.post, (x) => Number.isFinite(x) && x >= 0) && ok(passIn.until, (x) => x === -Infinity || Number.isFinite(x)))) return fail('invalid transient history (its passage through zero, state.history.passage)');
    passL.set(passIn.L); postL.set(passIn.post); postUntil.set(passIn.until);
  }
  const wobbleIn = dtLast > 0 ? state.history.wobble : undefined;
  if (wobbleIn !== undefined) {
    if (!(wobbleIn && Array.isArray(wobbleIn.turns) && wobbleIn.turns.length <= 3 && wobbleIn.turns.every((t) => Number.isFinite(t) && t <= t0) &&
      [-1, 0, 1].includes(wobbleIn.sign) && Number.isFinite(wobbleIn.since) && wobbleIn.since >= 0 && typeof wobbleIn.flip === 'number' && !(wobbleIn.flip > t0) &&
      Number.isFinite(wobbleIn.period) && wobbleIn.period >= 0 && (wobbleIn.checked === undefined || checkedValid(wobbleIn.checked)))) return fail('invalid transient history (its oscillation record, state.history.wobble)');
    turns = [...wobbleIn.turns]; turnSign = wobbleIn.sign; sinceTurn = wobbleIn.since; lastFlip = wobbleIn.flip; period = wobbleIn.period;
    if (wobbleIn.checked) checked = { ...wobbleIn.checked, ...(wobbleIn.checked.warning && { warning: { ...wobbleIn.checked.warning } }), found: { ...wobbleIn.checked.found } };
  }
  function wobble(h, end) {
    let m = 0, big = 0;
    for (let r = 0; r < L.n; r++) {
      if (!wobbleW[r]) continue;
      const d = (candidate.u[r] - old.u[r]) + (candidate.uLo[r] - old.uLo[r]);
      m += wobbleW[r] * d; big = Math.max(big, Math.abs(d));
    }
    lastMove = big;
    if (checked) checked.drift += big;
    const sign = Math.abs(m) > 1e-12 * wobbleSum ? Math.sign(m) : 0;
    // (a half period the steps resolve: a sign change more than two steps from the last. At steps long
    // against the oscillation each step's motion alternates in sign, its remnant aliased, "turns" a step or
    // two apart)
    if (sign && turnSign && sign !== turnSign) {
      const at = end - h / 2;
      // (and the period from the last three that are regular, half periods within 2× of each other, the
      // steps since counted from there: the aliased turns' spacing grows with the steps, irregular)
      if (at - lastFlip > 2 * h) {
        turns.push(at); if (turns.length > 3) turns.shift();
        const p1 = turns[1] - turns[0], p2 = turns[2] - turns[1];
        if (turns.length === 3 && p2 > 0.5 * p1 && p2 < 2 * p1) { period = p1 + p2; sinceTurn = 0; checked = null; }
      }
      lastFlip = at;
    }
    if (sign) turnSign = sign;
    sinceTurn = Math.max(sinceTurn, h);
  }
  // a steady solve at the held current from the last accepted state, within what is left of the budget: asked once, by
  // whichever of the diagnoses below needs it first
  let steadyFound = null;
  function steadyHere() {
    if (steadyFound) return steadyFound;
    if (!(budgetLeft() > 0)) return { ok: false, diagnostics: { budget: { spent: true } } };
    const here = { modelKey: model.key, u: Float64Array.from(old.u), uLo: Float64Array.from(old.uLo), time, controls: model.controlsOf(old.V), driveSample: Float64Array.from(old.V) };
    try { steadyFound = solve(model, here, here.controls, budgeted()); } catch (error) { steadyFound = { ok: false, reason: error.message }; }
    return steadyFound;
  }
  // What the last accepted state shows of a held current the steps couldn't go on with, for a page's words
  // (refusals.js), or null where it shows nothing:
  // { kind: 'full', full, species, node }: a lattice at its limit, which this call drove there;
  // { kind: 'depleted', species, node | where, limit? }: a species gone where the current takes it. Said only where a
  // second route agrees: the contact's one carrier, or the steady ramp to the same current, which runs out of the same
  // species in the same place, at limit;
  // { kind: 'runaway', from, to, since, species?, … }: V running one way with no steady state found at the current, and
  // what is low there, the second route unread (a spent budget) or silent: what is seen, not its cause.
  let away = null, told = false;
  function heldFault() {
    const t = heldI.findIndex((held, k) => held && old.V[k] !== 0);
    if (t < 0) return null;
    // (far: V had run over a volt before nineteen twentieths of the time, so a run stopped at nine tenths is in the
    // run-away too, where the steps of another can fail sooner: no time to offer)
    const late = trail.findLast((p) => p.time <= t0 + 0.95 * (time - t0)), far = !!late && Math.abs(late.V[t] - trail[0].V[t]) > 1;
    const about = { terminal: model.terminals[t].name, current: old.V[t] * FARADAY, far };
    const full = driven(fullSurface(old));
    if (full) return { kind: 'full', full: full.full, ...about, species: [full.store.species], node: full.store.box, ...(full.IMax < Math.abs(about.current) && { most: full.IMax }) };
    const site = usedUp(model, atStart, { u: old.u, uLo: old.uLo, driveSample: old.V }), now = leastOfMost(model, old.ws);
    const [carrier] = carriers[t], alone = carriers[t].length === 1 && fellTowardZero(carrier.from, old.ws.amount[carrier.st.index]);
    if (!site && !alone && !away && !now.ratio.some((x) => x <= 1e-3)) return null;
    const steady = steadyHere();
    // (what went during the call, seen beside a stop it isn't known to have caused)
    const low = () => { const d = site ? null : ranDown(carrierStart, now), s = d && alike(model, carrierStart, now, d); return site ? { species: site.all, where: site.where, ratio: site.ratio } : s && !s.band ? { species: s.species, node: s.box, ratio: s.to } : null; };
    const seen = () => { const l = low(); return l && { kind: 'lost', ...about, ...l }; };
    if (steady.ok) return seen();
    const ramp = steady.fault?.kind === 'ramp' && steady.fault.limited ? steady.fault : null, limit = ramp && ramp.at.I?.[about.terminal] * (1 - ramp.over);
    const from = ramp && Number.isFinite(limit) && limit !== 0 && { limit, slow: ramp.slow };
    const both = site && ramp?.electrode?.where === site.where ? site.all.filter((i) => ramp.electrode.all.includes(i)) : [];
    if (both.length) return { kind: 'depleted', ...about, species: both, where: site.where, ratio: site.ratio, ...from };
    // (in the same place: a space-charge layer's emptiest node isn't the same one in a transient as at rest, nor the first of
    // its ions to go)
    const gone = ramp?.ranOut, { grid, regions } = model.spec;
    const beside = (a, b) => a >= 0 && grid.nodeRegion[a] === grid.nodeRegion[b] && Math.abs(grid.x[a] - grid.x[b]) <= 0.05 * regions[grid.nodeRegion[a]].length;
    const there = gone?.carries ? Array.from(now.ratio.keys()).filter((i) => now.ratio[i] <= 1e-3 * (gone.species.includes(i) ? gone.from : 1) && beside(now.box[i], gone.box)).sort((a, b) => now.ratio[a] - now.ratio[b]) : [];
    if (there.length) return { kind: 'depleted', ...about, species: there, node: now.box[there[0]], ratio: now.ratio[there[0]], ...from };
    const band = (st) => !!model.spec.materials[model.spec.regions[model.spec.grid.nodeRegion[st.box]].material].band?.[st.species];
    if (alone && !band(carrier.st)) return { kind: 'depleted', ...about, species: [carrier.st.species], node: carrier.st.box, ratio: old.ws.amount[carrier.st.index] / carrier.from, ...from };
    if (!away) return seen();
    return { kind: 'runaway', ...about, from: away.from, to: away.to, since: away.since, ...low(), unread: !!steady.diagnostics?.budget?.spent };
  }
  // (that account in the reason, where nothing in it said so)
  const aside = (held) => (!held || told || held.kind !== 'depleted' ? '' : `. The held current is the likelier cause: ${held.species.map((i) => model.spec.species[i].name).join(' and ')} at ${held.where ?? nodeWords(model.spec, held.node)}, down to ${held.ratio.toExponential(2)}${held.limit ? `, where the steady ramp to this current runs out too, at ${held.limit.toPrecision(4)} of ${held.current.toPrecision(4)} ${model.spec.geometry && model.spec.geometry.type !== 'planar' ? 'A' : 'A/m²'}` : ''}`);
  function underflow(reason, how = 'underflowed') {
    // (the collapse left out: samples within 1e-12 of t of the one kept before, steps far under any time of
    // the device's, accepted where the clock barely moves, V among them wobbling by its rounding, or 0/0;
    // read in, they make a run-away look not one way, and leave the underflow unexplained)
    const run = [];
    for (const p of trail) if (!run.length || p.time - run.at(-1).time > 1e-12 * Math.abs(p.time)) run.push(p);
    const full = how === 'underflowed' && heldI.some(Boolean) ? fullSaid(reason) : null;
    if (full) return full;
    if (!heldI.some(Boolean) || run.length < 8) return reason;
    for (let t = 0; t < heldI.length; t++) {
      if (!heldI[t]) continue;
      const d = run.slice(1).map((p, k) => (p.V[t] - run[k].V[t]) / (p.time - run[k].time));
      // (one way: no sample moves back; at the collapsing steps two in a row can read the same V, or one step
      // back by roundoff, past Sand's τ a few parts in 1e11 of the run. A step back under 1e-6 of the run's
      // motion is that)
      const way = Math.sign(run.at(-1).V[t] - run[0].V[t]), jitter = 1e-6 * Math.abs(run.at(-1).V[t] - run[0].V[t]);
      if (way === 0 || !d.every((x, k) => Number.isFinite(x) && (Math.sign(x) !== -way || Math.abs(run[k + 1].V[t] - run[k].V[t]) <= jitter))) continue;
      // (not settling: a state approaching a steady one slows, its dV/dt decaying; here the mean rate
      // over the trail's later half in time is at least half its earlier half's)
      const firstTime = run[0].time, tm = (firstTime + run.at(-1).time) / 2, k = run.findIndex((p) => p.time >= tm);
      const early = Math.abs(run[k].V[t] - run[0].V[t]) / (run[k].time - firstTime), late = Math.abs(run.at(-1).V[t] - run[k].V[t]) / (run.at(-1).time - run[k].time);
      if (!(k > 0 && k < run.length - 1 && late >= early / 2 && Math.sign(run.at(-1).V[t]) === way)) continue;
      const name = model.terminals[t].name, V0 = run[0].V[t], V1 = run.at(-1).V[t];
      // (a budget spent before the solve, or during it: what the steps show without it, V running one way and
      // not settling and a reactant exhausted where its reaction reads it (exhaustedReactant, as
      // advance.runaway reads it), and the solve's finding said unchecked. The diagnosis's solve can take
      // longer than a frame's whole budget)
      const unchecked = (cut) => {
        const site = exhaustedReactant(model, { u: old.u, uLo: old.uLo, driveSample: old.V });
        const motion = `${V0.toPrecision(6)} V at t=${run[0].time.toPrecision(3)} → ${V1.toPrecision(6)} V at t=${time}, not settling (its mean dV/dt ${late.toPrecision(3)} V/s over the later half against ${early.toPrecision(3)} before)`;
        const why = `whether any steady state holds this current, which a steady solve from there tells, is unchecked: ${spentWords()}${cut ? ', the solve cut short' : ''}`;
        return site
          ? `${name}'s V diverges under its held current: ${site.species} at ${site.plane ? `the reaction plane of ${site.where}` : site.where} is ${site.ratio.toExponential(2)} of its most in the device, exhausted by the reaction there, the mark of a held current past a transition time (Sand's, where diffusion supplies it): ${motion}; ${why} (the step then ${how}: ${reason})`
          : `${reason} (${name}'s V ran ${motion}; ${why})`;
      };
      if (Math.abs(V1 - V0) > 0.1) away = { terminal: name, from: V0, to: V1, since: run[0].time }; // (less is no run-away a page would show)
      if (!(budgetLeft() > 0)) { told = true; return unchecked(false); }
      const steady = steadyHere();
      if (steady.ok) return reason;
      told = true;
      if (steady.diagnostics?.budget?.spent) return unchecked(true);
      // (a lattice at its limit, a host's or an adsorbate's sites full or empty where the current enters, is
      // the cause rather than a fold of I(V))
      const filled = saturated(old);
      const out = !filled && carrierOut(t, old, steady);
      if (out?.id) {
        return `${name}'s V diverges under its held current: it has drawn ${out.id} down to ${out.ratio.toExponential(2)} of its amount at t=${t0.toPrecision(3)}, faster than transport brings it there, ` +
          `so past a transition time (Sand's, where diffusion supplies it) the contact has no carrier for the held current: ${V0.toPrecision(6)} V at t=${run[0].time.toPrecision(3)} → ${V1.toPrecision(6)} V at t=${time}, ` +
          `not settling (its mean dV/dt ${late.toPrecision(3)} V/s over the later half against ${early.toPrecision(3)} before), and solve from there finds no steady state (${steady.reason}) ` +
          `(the step then ${how}: ${reason})`;
      }
      if (out) {
        const site = `${model.spec.species[out.species].name} at ${nodeWords(model.spec, out.box)}`;
        const fraction = (100 * steady.diagnostics.rampStalled).toFixed(2);
        return `${name}'s V diverges under its held current: ${site} fell to ${out.to.toExponential(2)} of its most concentrated value in the device, ` +
          `from ${out.from.toExponential(2)} at t=${t0.toPrecision(3)}. The held current is past a transition time (Sand's, where diffusion supplies it): ` +
          `${V0.toPrecision(6)} V at t=${run[0].time.toPrecision(3)} → ${V1.toPrecision(6)} V at t=${time}, ` +
          `not settling (its mean dV/dt ${late.toPrecision(3)} V/s over the later half against ${early.toPrecision(3)} before). ` +
          `The steady ramp also found depletion there and stalled at ${fraction}% of the drive (the step then ${how}: ${reason})`;
      }
      // (an electrode's reactant gone, as the steady ramp to this current finds it: the cause, and no fold)
      const site = filled ? null : exhaustedReactant(model, { u: old.u, uLo: old.uLo, driveSample: old.V }), electrode = steady.fault?.electrode;
      const used = site && electrode && electrode.i === site.i && electrode.where === site.where ? site : null;
      return `${name}'s V diverges under its held current: ${used ? `${used.species} at ${used.plane ? `the reaction plane of ${used.where}` : used.where} is ${used.ratio.toExponential(2)} of its most in the device, exhausted by the reaction there, past a transition time (Sand's, where diffusion supplies it): ` : ''}${V0.toPrecision(6)} V at t=${run[0].time.toPrecision(3)} → ${V1.toPrecision(6)} V at t=${time}, ` +
        `not settling (its mean dV/dt ${late.toPrecision(3)} V/s over the later half against ${early.toPrecision(3)} before), and solve from there finds no steady state (${steady.reason}): ` +
        (filled ? `the held current has ${filled.full ? 'filled' : 'emptied'} ${filled.id} (θ = ${filled.theta.toPrecision(6)}) faster than it spreads, a lattice at its limit, so V runs away ` : used ? '' : 'a held current past a fold of I(V), or past what the device can carry, drives V without bound ') +
        `(the step then ${how}: ${reason})`;
    }
    return reason;
  }
  // A held current past what an electrode's reaction can be supplied with (advance.runaway): a reactant where
  // its reaction reads it, its node or an analytic layer's plane, under 1% of its most in the device at the
  // call's end (steady's exhaustedReactant; a repelled one's plane runs out while its node refills, so the
  // node alone would miss it once the call runs on) while the current-held terminal's |dV/dt| grows over the
  // call's trail (its later half's mean rate above its earlier half's). The run-away is the model's real
  // transient (the reaction carries what transport brings, the rest of the held current charges the double
  // layers), so it is returned, but named: the steps follow it to large voltages with only the grid's
  // warnings. Not from V's size: a held current just under the limit settles, its rate decaying.
  function runawayWarning(unresolved) {
    if (trail.length < 8) return null;
    for (let t = 0; t < heldI.length; t++) {
      if (!heldI[t]) continue;
      const t0 = trail[0].time, t1 = trail.at(-1).time, tm = (t0 + t1) / 2, k = trail.findIndex((p) => p.time >= tm);
      if (!(k > 0 && k < trail.length - 1)) continue;
      const early = Math.abs(trail[k].V[t] - trail[0].V[t]) / (trail[k].time - t0), late = Math.abs(trail.at(-1).V[t] - trail[k].V[t]) / (t1 - trail[k].time);
      if (!(late > early)) continue;
      const here = { u: old.u, uLo: old.uLo, driveSample: old.V }, site = exhaustedReactant(model, here);
      if (!site) return null;
      // (the limiting current: steady's ramp in the held current from 0, which stalls at the fold, its last
      // fraction times the held current. A solve, seconds on a redox cell, taken only once a run-away is
      // seen; what the reaction carries at the end is no measure of it, its double layers by then far past
      // what the grid resolves)
      // (and it is the grid's limit, said so: on a grid that doesn't resolve the double layer it can sit well
      // off the continuum's (docs/definition.md), and check(r)'s grid item fails such a steady state; it isn't
      // always past it. A finer grid's solve to say more costs another 2–3× the one above.)
      const name = model.terminals[t].name, I = terminals[name]?.current, V0 = trail[0].V[t], V1 = trail.at(-1).V[t];
      let limit = null, cut = false;
      if (budgetLeft() > 0) {
        try {
          const steady = solve(model, { modelKey: model.key, ...here, time, controls: model.controlsOf(old.V) }, model.controlsOf(old.V), budgeted());
          if (!steady.ok && steady.diagnostics?.rampStalled > 0) limit = steady.diagnostics.rampStalled * I * (1 - (steady.fault?.over ?? 0));
          cut = !!steady.diagnostics?.budget?.spent;
        } catch { /* (no limit said) */ }
      } else cut = true;
      return {
        code: 'advance.runaway', terminal: name, species: site.species, where: site.where, held: I, limit, ...(cut && { limitUnread: 'budget' }), rate: (trail.at(-1).V[t] - trail[k].V[t]) / (t1 - trail[k].time),
        message: `'${name}' is held at ${fig(I, 3)} A/m², a larger current than the ${site.species} that reaches it can carry${limit !== null ? ` (about ${fig(limit, 3)} A/m²)` : ''}: it runs out there, and the voltage runs away.`,
        fix: `Hold ${limit !== null ? `I: { ${name}: ${fig(0.9 * limit)} }, or one nearer 0` : 'a smaller current, or stop the run sooner'}.`,
        detail: `${name}'s held current, ${I?.toPrecision(4)} A/m², is past what the electrode can be supplied with` + (limit !== null ? `, past this grid's limiting current, about ${limit.toPrecision(4)} A/m² (where steady's ramp in the held current stalls on this grid: the continuum's moves with the grid and can lie well away from it${unresolved ? '; this grid doesn\'t resolve a double layer, grid.debye' : ''}; a finer grid, dev.regrid, shows where it lies)` : cut ? ` (its limiting current unestimated: ${spentWords()} on the steady ramp that finds it; a call without budgetMs says it)` : '') +
          `: ${site.species} at ${site.plane ? `the reaction plane of ${site.where} (its node refilled, the diffuse layer repelling it)` : site.where} is ${site.ratio.toExponential(2)} of its most in the device, exhausted by the reaction there, the rest of the current charging the double layers, and ${name}'s V runs away: ` +
          `${V0.toPrecision(5)} V at t=${t0.toPrecision(3)} → ${V1.toPrecision(5)} V at t=${t1.toPrecision(4)}, its mean dV/dt ${late.toPrecision(3)} V/s over the later half against ${early.toPrecision(3)} before (the model's own transient: a held current below the limit settles)`,
      };
    }
    return null;
  }
  // the reading at the start (after a jump at t0, at the jump), and what the state carries in: its estimate's
  // ratio to the scale at t0 sets the cap's budget (control.cap, the head). (Read before a jump at t0 too: a
  // switch named at the call, R on a held V, can carry an error in, and its refusal says so.)
  let carriedIn = 0, carriedInV = 0;
  if (!carryLost) L.terminalSlot.forEach((ts) => { if (ts >= 0) carriedInV = Math.max(carriedInV, Math.abs(E[ts]) / potTol(ts)); });
  // (and the state's, read as at the end: an evaluation, where an error is carried in)
  let carriedInState = 0;
  if (promised && !carryLost && largest(E) > 0) {
    const s = 0.5 * inversePower(1e6 * largest(E));
    carriedInState = statesCarried(old, perturbed(probeB, old, E, s), s).ratio;
  }
  // (in a rerun whatever came in, however small it reads here: what the state's slow parts hold can reach a current only later, when the
  // current has fallen, and a rerun removes none of it)
  if ((Math.max(carriedInState, carriedInV) > 1 || ((control.rerunOf || control.tolerance < 1) && largest(E) > 0)) && !fixed && opts.errorControl === 'global') {
    ownTracked = true; Ein.set(E); EinPrevious.set(Eprevious);
    probeC = sample(model); probeD = sample(model);
  }
  // (the cap's E: the e-folds each current's scale, |I| + σ, has travelled since the jump, summed step by
  // step: BDF2's error accumulates with every e-fold travelled, up or down. But what has accumulated is small
  // beside a current grown many times over, so the sum shrinks as the current grows, by as much. The floor σ bounds what a zero crossing
  // adds, ~2·ln(|I|/σ).)
  const readOlder = new Float64Array(nT);
  let olderValid = false, hOlder = 0;
  const rebase = () => { olderValid = false; };
  // Whether a current's decay will be over by its next reading, ahead s on: a cap carried in holds the error of a
  // current read while it decays, and one under currentAtol by then has none to hold. At the step's own e-fold
  // rate, it gets there with as many e-folds again and 8 to spare (a slower tail is seen, and capped, as it
  // comes). A rerun's cap holds throughout, its first run having been judged; so does one whose call, watched
  // (until), may end anywhere.
  const overBy = (t, h, ahead) => !control.rerunOf && !watch && readNow[t] * readOlder[t] > 0 && Math.abs(readNow[t]) < Math.abs(readOlder[t])
    && (ahead * zetaOf[t]) / h > 2 * Math.log(Math.abs(readNow[t]) / currentAtol[t]) + 8;
  // each step's passage through zero (scaleOf, above): from the readings at the step's end, start and the
  // step before, readNow, readLast, readOlder (with the drive's rate, as the step's). A zero crossed in the
  // step with a passage open holds its size L for L/|İ_z| past the zero (t_z the readings' line's zero);
  // the approach opens or grows one, and anything else closes it (without three readings, an open one is
  // left as it is: a call's first steps, a jump's)
  function passage(t, h, end) {
    const I = readNow[t], Ip = readLast[t];
    if (!(Number.isFinite(I) && Number.isFinite(Ip))) { passL[t] = 0; return; }
    if (I * Ip < 0) {
      const rate = Math.abs(I - Ip) / h;
      if (passL[t] > 0 && rate > 0) { postL[t] = passL[t]; postUntil[t] = end - h + (h * Math.abs(Ip)) / (Math.abs(Ip) + Math.abs(I)) + passL[t] / rate; }
      passL[t] = 0;
      return;
    }
    if (!olderValid) return;
    const d1 = (I - Ip) / h, d0 = (Ip - readOlder[t]) / hOlder, curv = (I * 2 * (d1 - d0)) / ((h + hOlder) * d1 * d1);
    passL[t] = I * d1 < 0 && curv < 0.5 ? Math.max(passL[t], Math.abs(Ip), Math.abs(I)) : 0;
  }
  // (the drive's rate just after a time, by a forward difference over 1e-6 of the span, short of the next breakpoint,
  // for the reading the first step's e-folds are counted from, as at a landing)
  const rateAfter = (t) => {
    if (typeof drive !== 'function') return null;
    const a = new Float64Array(L.drives), b = new Float64Array(L.drives), d = Math.min(Math.max(1e-6 * (t1 - t0), 64 * Number.EPSILON * Math.abs(t)), (after(t) - t) / 2);
    if (!(t + d > t)) return null;
    sampleDrive(a, t, 'right'); sampleDrive(b, t + d, 'right');
    return driveRate(a, b, (t + d) - t);
  };
  // (before a jump at t0 only where something is carried in: the reading after the jump refreshes anyway)
  if (promised && (!switched || (!carryLost && largest(E) > 0)) && refreshReading(old)) {
    const rate = rateAfter(time);
    sc.read(old, readLast, rate);
    const into = errorsAt(old, new Float64Array(nT), readLast, rate);
    // (against the scale the promise judged it by where the state was returned, its resolution in it: without
    // it, a state that passed would be refused in its next call on the error it carried in)
    for (let t = 0; t < nT; t++) if (Number.isFinite(into[t])) {
      const res = state?.terminals?.[model.terminals[t].name]?.currentResolution;
      carriedIn = Math.max(carriedIn, Math.abs(into[t]) / scaleOf(readLast[t], t, Number.isFinite(res) && res > 0 ? res : 0));
    }
    rebase();
  }
  // the cap's factor: the e-folds since the jump, E₀, and the budget left, 3 − carriedIn (in the
  // scale's units), give z ≤ f·√(72·rtol)/(E + 8), f² = (3 − carriedIn)·(E₀ + 8)/24 at most 1
  if (control.cap) capFactor = (control.tighten ?? 1) * Math.sqrt(Math.min(1, (Math.max(0.3, 3 - carriedIn) * (efolds + 8)) / 24));
  const efoldsIn = efolds;
  // Read the wall clock only for a finite budget, between complete attempts.
  let budgetStop = null;
  // No-progress stall stop (adaptive stepping; head contract): refuses when the step solver rejects
  // >= STALL_REJECTS of the last STALL_WINDOW attempts while advancing t by < STALL_PROGRESS of the
  // remaining span t1 - t0w and accepted dt fails to grow past STALL_GROWTH× between window halves.
  const STALL_WINDOW = 200, STALL_HALF = STALL_WINDOW >> 1, STALL_REJECTS = 80, STALL_PROGRESS = 1e-3, STALL_GROWTH = 2;
  const stallWhyFlag = fixed ? null : new Uint8Array(STALL_WINDOW);
  const stallTime = fixed ? null : new Float64Array(STALL_WINDOW);
  const stallDt = fixed ? null : new Float64Array(STALL_WINDOW);
  let stallWhy = 0, lastWhy = '';
  // (a held current into a lattice at its limit, however its steps ended: the physics first, the steps after; null elsewhere)
  const fullSaid = (steps) => {
    const held = heldI.findIndex(Boolean), full = held >= 0 ? driven(fullSurface(old)) : null;
    if (!full) return null;
    const I = model.controlsOf(old.V).I?.[model.terminals[held].name], u = model.spec.geometry && model.spec.geometry.type !== 'planar' ? 'A' : 'A/m²';
    told = true;
    return `the held current has ${full.full ? 'filled' : 'emptied'} ${full.id} (θ = ${full.theta.toPrecision(6)}) where it enters, faster than transport carries it ${full.full ? 'away' : 'in'}: a host's lattice ${full.full ? 'full at its surface takes no more' : 'empty at its surface gives no more'}, so past t=${time.toPrecision(4)} this current has no continuation (its V runs away). ` +
      (full.qMax !== undefined ? `At the host's mean fill now, θ̄ = ${full.mean.toPrecision(3)}, the most its surface carries ${full.full ? 'in' : 'out'} steadily ${full.full ? 'full' : 'empty'} is (d + 2)·c_max·∫ D_chem dθ/R = ${full.qMax.toPrecision(3)} mol/(m²·s), ${full.full ? 'from θ̄ to 1' : 'from 0 to θ̄'} (a ${full.shape}'s quasi-steady profile)${Number.isFinite(I) ? `, a current of ${full.IMax.toPrecision(3)} ${u} against the ${Math.abs(I).toPrecision(3)} held` : ''}. ` : '') +
      `A smaller current, or a cutoff voltage before the surface ${full.full ? 'fills' : 'empties'} (advance in short calls, testing V) (the steps: ${steps})`;
  };
  const median = (arr) => { arr.sort((a, b) => a - b); return arr[arr.length >> 1]; };
  const recordStall = (attempts, isWhy, dtVal) => {
    if (fixed) return null;
    const idx = attempts % STALL_WINDOW;
    if (attempts >= STALL_WINDOW) stallWhy -= stallWhyFlag[idx];
    stallWhyFlag[idx] = isWhy ? 1 : 0;
    stallTime[idx] = time;
    stallDt[idx] = dtVal;
    if (isWhy) stallWhy++;
    if (attempts < STALL_WINDOW - 1 || stallWhy < STALL_REJECTS) return null;
    const oldest = (attempts + 1) % STALL_WINDOW, t0w = stallTime[oldest], rem = Math.min(t1, time + (watch ? watch.foreseen() : Infinity)) - t0w;
    if (!(rem > 0) || time - t0w >= STALL_PROGRESS * rem) return null;
    let max1 = 0, max2 = 0;
    for (let k = 0; k < STALL_HALF; k++) {
      const d1 = stallDt[(oldest + k) % STALL_WINDOW], d2 = stallDt[(oldest + STALL_HALF + k) % STALL_WINDOW];
      if (d1 > max1) max1 = d1;
      if (d2 > max2) max2 = d2;
    }
    if (max2 > STALL_GROWTH * max1) return null;
    const okDts = [], badDts = [];
    for (let j = 0; j < STALL_WINDOW; j++) {
      if (stallDt[j] > 0) okDts.push(stallDt[j]);
      else if (stallDt[j] < 0) badDts.push(-stallDt[j]);
    }
    const dtBad = median(badDts).toPrecision(3);
    const stalled = okDts.length
      ? `stalled at t=${time}: steps of dt ≈ ${median(okDts).toPrecision(3)} s converge, dt ≈ ${dtBad} s don't (${lastWhy})`
      : `stalled at t=${time}: steps down to dt ≈ ${dtBad} s don't converge (${lastWhy})`;
    const full = fullSaid(stalled);
    if (full) return stepFail(full);
    return stepFail(stalled);
  };
  // The jump at the call's start (switched): projected at fixed inventories (projectJump), the carried
  // error through it, the reading after it. → a refusal, or null. ahead: the time the steps have before
  // their next edge (none for a call of no duration, whose state is the jump's own).
  // Where a light alone changed, nothing moves at that instant: no amount is stored in it, and it makes no net
  // charge, so no algebraic row reads it. The state stands, with no projection and no impulse, and its rates turn.
  function relight() {
    old.V.set(nextV);
    evaluate(model, old.u, old.uLo, old.V, old.ws);
    allow(old.ws);
    switched = false; relit = true;
    return null;
  }
  let jumpStill = false; // (the last jump was a light's alone)
  function jumpHere(ahead) {
    const driveOf = (t, v) => v * (kinds[t] === 'I' ? FARADAY : model.VT), still = model.terminals.every((_, t) => old.V[t] === nextV[t]);
    jumpStill = still;
    try {
      const reason = still ? relight() : projectJump();
      // ('the jump …' refusals are the jump's own, its balances; any other is its Newton's)
      if (reason) return fail(`the voltage jump at t=${time}: ${reason}${reason.startsWith('the jump') ? '' : hostHint(model) || JUMP_HINT}`, { kind: 'jump', terminals: model.terminals.flatMap((term, t) => (old.V[t] !== nextV[t] ? [{ name: term.name, from: driveOf(t, old.V[t]), to: driveOf(t, nextV[t]), kind: kinds[t] === 'I' ? 'I' : 'V' }] : [])) });
      // (the carried error through it, and the reading after it; the cap counts e-folds from here)
      if (promised && !still) carryJump(candidate, old);
      sums.corner();
      efolds = 0; depth = 0; turns = []; turnSign = 0; sinceTurn = 0; lastFlip = -Infinity; period = 0; checked = null;
      if (promised && refreshReading(old)) { sc.read(old, readLast, rateAfter(time)); rebase(); }
      // (a jump is no passage: the current's sign across it says nothing of a zero's timing)
      passageReset();
      if (ahead > 0 && !fixed && opts.initialStep === undefined) step = Math.max(opts.minStep, Math.min(step, startingStep(L, old, ahead, noScale)));
      opened();
      jumpedOnly = true;
      return null;
    } catch (error) {
      return fail(`the voltage jump at t=${time}: ${error.message}${hostHint(model) || JUMP_HINT}`, { kind: 'jump', terminals: [] });
    }
  }
  // A call of no duration (by: 0 or to the state's own time) with a new drive returns the state just after
  // the jump, t0⁺: a jump is instantaneous, and its impulse whole is the call's (the old state, returned ok
  // with the new V dropped, would be a silent wrong answer)
  // The opening (the head, "A rejected step is halved, except in an opening"): the rejections since a
  // segment's start with no history (the call's, a jump's, a breakpoint's) before a step there is accepted;
  // null once one is. { from, tried: [{ h, r, problem }], growing, spent, top, bottom, cap, trigger }
  function opened() { open = fixed ? null : { from: time, tried: [], growing: false, spent: false, top: 0, bottom: Infinity, cap: 0, trigger: null }; opening = null; }
  if (!(dtLast > 0)) opened();
  if (retry?.open) open = { ...retry.open, tried: retry.open.tried.slice() };
  let rejecting = retry?.rejected ?? 0;
  if (retry) { diagnostics.lastRejection = retry.problem; anchorMissed = retry.anchorMissed; }
  // → the next step to try, or 0 to halve as ever. r: the rejection's ratio, Infinity for a solver's.
  function openingNext(h, r, problem) {
    const o = open, grew = h > o.top;
    o.tried.push({ h, r, problem });
    o.top = Math.max(o.top, h); o.bottom = Math.min(o.bottom, h);
    if (o.spent) return 0;
    if (o.growing) {
      // (on while each longer step is rejected on its estimate, its Newton converged, to the cap; a solver's
      // rejection there, a step that couldn't grow (clipped to a landing), or the cap ends it, and the halving
      // takes up again below the shortest tried)
      const next = Math.min(4 * h, o.cap);
      if (Number.isFinite(r) && grew && next > h) return next;
      o.growing = false; o.spent = true;
      return o.bottom / 2;
    }
    const prev = o.tried.at(-2);
    if (!prev || !(h < prev.h) || r < 0.75 * prev.r) return 0;
    o.cap = Math.min(maxStep, (Math.min(nextEdge, t1) - time) / 128);
    o.trigger = [prev, o.tried.at(-1)];
    if (!(4 * o.top <= o.cap)) { o.spent = true; return 0; }
    o.growing = true;
    return 4 * o.top;
  }
  // a step failure in an opening whose longer steps were tried: what the steps read, and what the caller can change
  function openingSaid() {
    const o = open ?? opening;
    if (!o?.trigger || !(o.spent || o.accepted)) return '';
    const read = (x) => `${Number.isFinite(x.r) ? x.r.toPrecision(3) : x.problem} at ${x.h.toPrecision(3)} s`;
    const [a, b] = o.trigger, longer = o.tried.filter((x) => x.h > a.h);
    const least = longer.filter((x) => Number.isFinite(x.r)).reduce((m, x) => (!m || x.r < m.r ? x : m), null);
    const ended = longer.find((x) => !Number.isFinite(x.r));
    // (what stopped the longer steps: a solver's rejection, or the cap, maxStep or 1/128 of the room)
    const byMax = !ended && o.cap === opts.maxStep;
    const cap = ended ? '' : byMax ? `, maxStep ${opts.maxStep} s the longest allowed` : `, 1/128 of the time to the next breakpoint or the call's end (${o.cap.toPrecision(3)} s) the longest a first step takes`;
    const tried = longer.length ? `longer steps to ${o.top.toPrecision(3)} s didn't pass either (${[least && `least ${read(least)}`, ended && `${ended.problem} at ${ended.h.toPrecision(3)} s`].filter(Boolean).join('; ')}${cap})` : `no longer step was tried (${cap.slice(2)})`;
    const taken = o.accepted ? `; its first step was taken at ${o.accepted.toPrecision(3)} s, and the steps after it hadn't grown back past ${o.tried[0].h.toPrecision(3)} s` : '';
    // (no initialStep where the longer steps ended in a solver's rejection: past that, Newton fails)
    const remedy = byMax ? 'a larger maxStep, or a looser rtol' : `a looser rtol${currentLimited ? `${ended ? ' or' : ','} a numerics.currentAtol over the current's rounding` : ''}${ended ? '' : `, or a numerics.initialStep over ${o.top.toPrecision(3)} s`}`;
    return `${o.accepted ? 'the steps' : 'no first step'} from t=${o.from}${o.accepted ? '' : ' passed'}: a shorter step read no better (local error ratio ${read(a)}, then ${read(b)}), so what it read was no truncation error, which falls with the step, and ${tried}${taken}: ${remedy}`;
  }
  // What a spent budget had done, and what would do: the attempts accepted and rejected (an exhausted budget
  // where every step passed is a call that needs more, not a stuck one), the steps at the budget's half-way
  // mark and at its end (no count of what's left: a pace read from the second half can be off by orders where
  // the steps grow later), and where a current's e-fold cap set the steps, a rerun's or one carried in, that
  // it did and what set it off.
  const budgetHalf = Math.floor(opts.maxAttempts / 2);
  let halfway = { time: t0, accepted: 0, step: 0 };
  function budgetSaid() {
    const { accepted: acc, rejected: rej } = diagnostics, n = opts.maxAttempts;
    const counts = `; of the ${n} attempts (numerics.maxAttempts), ${acc} were accepted steps and ${rej} rejected, to t=${time} of to=${t1}`;
    const run = control.rerunOf;
    // (the e-fold cap on: this call's rerun, or a chain's call after one, its state carrying the cap on,
    // state.carried.capped, whose budget would otherwise be spent on capped steps unsaid)
    const rerun = run ? `, in the call's rerun: its first run reached to in ${run.accepted} steps with ${run.terminal}'s current ${run.ratio.toPrecision(3)}× its scale (${run.scale.toPrecision(3)} A/m², rtol·|I| + currentAtol + its resolution) at t=${run.time}, and the rerun's steps were capped to that current's e-fold time, which follows its scale`
      : control.cap ? ', its steps capped to a current\'s e-fold time, a rerun\'s cap the state carried on from an earlier call (state.carried.capped), which follows the current\'s scale' : '';
    const loosen = control.cap ? 'a larger currentAtol, or rtol, loosens the cap' : '';
    if (!(acc > rej)) return `${counts}${rerun}: most attempts were rejected, so the steps there were failing, not just many${loosen ? `: ${loosen}` : ''}`;
    const steps = halfway.step > 0 ? `, its steps ${halfway.step.toPrecision(3)} s at the budget's half-way mark and ${dtLast.toPrecision(3)} s at its end` : '';
    // (a cap given below its default frames a run by steps, as 1.x's maxSteps paused one: 2.0's pause is budgetMs)
    const paused = n < OPTIONS.maxAttempts ? `; a run paused partway, its state kept, as 1.x's maxSteps paused one, is budgetMs's (ok, done: false), a page's frame` : '';
    return `${counts}${rerun}: the steps were being accepted, and the budget, not a failing step, stopped the call${steps}: ${loosen ? `${loosen}; or ` : ''}a larger numerics.maxAttempts reaches further, or a looser rtol, the steps going about as rtol^(−1/2)${paused}`;
  }
  let jumpedOnly = false;
  // ---- until (src/until.js): each condition's reading, at a state the steps reached ----
  // (a V: its unknown, or the drive's where held. A current: the drive's where held; under the promise the state's
  // reading, as the result's; else the step's ledger's)
  let met = null, sought = 0, overrun = 0;
  const watch = opts.until ? watcher(opts.until.map((c) => ({ ...c, terminal: model.terminals[c.terminal].name, anew: c.of === 'current' && kinds[c.terminal] !== 'I' })), opts.until.map((c) => (c.of === 'V' ? (opts.rtol + opts.atol) * model.VT : opts.rtol * Math.abs(c.level) + currentAtol[c.terminal]))) : null;
  const watched = new Float64Array(opts.until?.length ?? 0), untilI = new Float64Array(nT), readI = new Float64Array(nT);
  const currents = watch && opts.until.some((c) => c.of === 'current' && kinds[c.terminal] !== 'I');
  // Under a ramp V is rounded at each step's ends, so a step of h reads a held terminal's current off by C·(V's last digit)/h, the whole of it in
  // the femtoseconds after a corner. Read it over a stretch long enough for that to be a thousandth of it (blurOf), the steps since the last
  // such reading taken together; until then it stands as last read, seen. (C: more than any flat plate's, and the porous ones' own. Too large by a
  // million, the stretch is still under a millionth of the ramp.)
  const ramped = currents && kinds.some((kind) => kind === 'V'), seen = new Float64Array(nT), now = new Float64Array(nT), since = { time: 0, charge: new Float64Array(nT) };
  const plates = ramped ? model.spec.ports.reduce((m, p) => m + (p.capacitance ? p.area * p.capacitance.C * p.nodes.reduce((w, n) => w + model.spec.grid.vol[n.g], 0) : 0), 10) : 0;
  function blurOf(t) {
    if (!ramped || !linear || kinds[t] !== 'V' || !(segment() > 0)) return 0;
    let most = 0;
    for (let k = 0; k < nT; k++) if (line.to[k] !== line.from[k]) most = Math.max(most, Math.abs(line.from[k]), Math.abs(line.to[k]));
    const level = opts.until.reduce((m, c) => (c.terminal === t && c.of === 'current' ? Math.min(m, Math.abs(c.level)) : m), Infinity), size = Math.max(level, Math.abs(seen[t]), now[t]);
    return size > 0 && size < Infinity ? (1e3 * plates * Number.EPSILON * most * model.VT) / size : 0;
  }
  // the currents as a step of h from old reads them, into untilI; → for each condition, the shortest step that reads its current
  function readOver(h) {
    const floors = new Float64Array(opts.until.length);
    if (!ramped) return floors;
    // (the size the run's own step reads it at over the stretch, kept through a search inside that step)
    if (!(sought > 0)) for (let t = 0; t < nT; t++) now[t] = Math.abs(since.charge[t] + readI[t] * h) / (since.time + h);
    opts.until.forEach((c, k) => { if (c.of === 'current') floors[k] = Math.max(0, blurOf(c.terminal) - since.time); });
    for (let t = 0; t < nT; t++) {
      const blur = (1 - 1e-9) * blurOf(t), all = since.time + h;
      if (h < blur) untilI[t] = all < blur ? seen[t] : (since.charge[t] + untilI[t] * h) / all;
    }
    return floors;
  }
  function counted(h) {
    let read = true;
    for (let t = 0; t < nT; t++) if (since.time + h < (1 - 1e-9) * blurOf(t)) read = false;
    if (read) { since.time = 0; since.charge.fill(0); seen.set(untilI); } else { since.time += h; for (let t = 0; t < nT; t++) since.charge[t] += readI[t] * h; }
  }
  function watching(point, current) {
    opts.until.forEach(({ of, terminal: t }, k) => {
      const ts = L.terminalSlot[t];
      watched[k] = of === 'V' ? (ts >= 0 ? (point.u[ts] + point.uLo[ts]) * model.VT : unscaled(point.V[t], model.VT)) : kinds[t] === 'I' ? point.V[t] * FARADAY : current[t];
    });
    return watched;
  }
  // (the call's start, before a jump there: the currents as the call before ended on them, else read, though not only to
  // be left behind by a jump)
  function readHere() {
    if (promised && readable) untilI.set(readLast);
    else if (promised || !(refreshReading(old, apart()) && (apart().read(old, untilI, rateAfter(time)), true))) untilI.fill(NaN);
  }
  // (a jump no larger than a ramp makes in the clock's rounding, as where a frame's end was read at a knot a tick away, is none to a current)
  let slight = false;
  function watchFrom() {
    if (currents && switched && linear && segment() > 0) {
      const tick = 32 * Number.EPSILON * Math.max(Math.abs(t0), Math.abs(t1)) / segment();
      slight = old.V.every((v, k) => Math.abs(nextV[k] - v) <= tick * Math.max(Math.abs(line.to[k] - line.from[k]), Math.abs(v - (older.V[k] || v))) + 8 * Number.EPSILON * Math.abs(v));
    }
    if (currents) {
      const stored = promised ? null : lastReading();
      if (stored) untilI.set(stored); else if (switched && !slight && !promised) untilI.fill(NaN); else readHere();
    }
    const k = watch.begin(watching(old, untilI), state?.watched);
    seen.set(untilI);
    if (!(dtLast > 0) || atBreakpoint) watch.corner();
    if (k >= 0 && !switched) met = { k };
  }
  // (just after a jump. A light's alone moves no current in that instant. Else a current behind a resistance is (its
  // source − its V)/R, and Kirchhoff gives one more; one behind none passes an impulse there, and its reading at that
  // instant may be a metal's own femtoseconds: it is watched from the end of the step after)
  function watchJump() {
    if (slight) { slight = false; watch.corner(); return; }
    if (currents && !jumpStill) {
      let sum = 0, rest = -1, open = 0;
      model.terminals.forEach((term, t) => {
        const ts = L.terminalSlot[t];
        untilI[t] = term.passes === false ? 0 : kinds[t] === 'I' ? old.V[t] * FARADAY : kinds[t] === 'R' && ts >= 0 ? ((old.V[t] - old.u[ts] - old.uLo[ts]) * model.VT) / term.R : NaN;
        if (Number.isFinite(untilI[t])) sum += untilI[t]; else { rest = t; open++; }
      });
      if (open === 1) untilI[rest] = -sum;
    } else if (currents && untilI.some(Number.isNaN)) readHere();
    const k = watch.jumped(watching(old, untilI));
    seen.set(untilI); since.time = 0; since.charge.fill(0);
    if (k >= 0) met = { k };
  }
  if (watch) watchFrom();
  if (switched && !(time < t1)) {
    const failed = jumpHere(0);
    if (failed) return failed;
    if (watch) watchJump();
  }
  // (the trace's row at t0⁺: here where no step follows, else after the first pass's jump, below)
  if (trace && (met || !(time < t1))) recordStart();
  // (a step can end within half a grain of t1, short of it, and time read t1: the run goes on to t1 itself)
  for (let attempts = 0; (time < t1 || (diagnostics.accepted > 0 && tau < t1 - origin)) && !met; attempts++) {
    if (retry && rejecting >= opts.maxAttempts) {
      return stepFail(`step budget exhausted at t=${time} after ${rejecting} consecutive rejected attempts across frames${lastRejection()}`);
    }
    // (a moment being sought is found first: a frame would begin the search again, and none might end it)
    if (control.budget && attempts > 0 && !(sought > 0)) {
      const { ms, start } = control.budget, elapsed = wallClock() - start;
      if (elapsed > ms) {
        // (not where the clock already reads the next edge or the end, half a grain short of it: the next call would
        // begin past an edge this one never met. Nor where it reads a record's row the run hasn't come to. Nor, for a while, among steps collapsing to a few grains of the segment's own
        // clock, tau, as a held current's past its reactant's last: the refusal they come to names it from this call's trail)
        const collapsing = dtLast > 0 && dtLast < 128 * clockResolution(tau) && overrun++ < 2000;
        if (time < Math.min(nextEdge, t1, recorded?.[trace.next] ?? Infinity) && !collapsing) {
          if (rejecting && diagnostics.accepted > 0) lastLedger(false);
          budgetStop = { elapsed, time };
          break;
        }
      }
    }
    if (attempts === budgetHalf) halfway = { time, accepted: diagnostics.accepted, step: dtLast };
    if (attempts >= opts.maxAttempts) {
      const reason = `step budget exhausted at t=${time}`;
      const how = diagnostics.accepted > diagnostics.rejected ? { kind: 'attempts', attempts: opts.maxAttempts, lowered: opts.maxAttempts < OPTIONS.maxAttempts } : undefined;
      if (errorWhere === null) return stepFail(reason + lastRejection() + budgetSaid(), how);
      const size = lastTried.toPrecision(3), ratio = diagnostics.lastError.toPrecision(3);
      const outcome = diagnostics.lastError <= 1 ? 'accepted' : 'rejected';
      const quantity = currentLimited ? `the current at terminal '${errorWhere}'` : errorWhere;
      return stepFail(`${reason} (last ${outcome} step of ${size} s: local error ratio ${ratio}${quantity ? ` for ${quantity}` : ''})${budgetSaid()}`, how);
    }
    // (a record time before the next edge or t1 is a landing: the step ends on it, as on an edge,
    // but it is no breakpoint: the history and the step control carry on through it)
    // (promise: false: a record time inside the step is read from its interpolant, denseTrace, and the
    // step isn't cut for it)
    const hBefore = dtLast, edgeAbs = Math.min(nextEdge, t1), landing = !denseTrace && recorded !== null && trace.next < recorded.length && recorded[trace.next] < edgeAbs;
    const limitAbs = landing ? recorded[trace.next] : edgeAbs, limit = limitAbs - origin;
    if (switched) {
      const failed = jumpHere(limit - tau);
      if (failed) return failed;
      if (watch) watchJump();
      // (met in the jump: the trace ends on the state just after it)
      if (met) { if (trace) recordStart(); break; }
    }
    if (trace && !startRecorded) recordStart();
    // (approaching a record time less than two steps away, two even steps reach it, not a step and a sliver:
    // the sliver's ratio to the step after it would pass BDF2's bound of 2, and that step fall back to BE and
    // be rejected)
    // (and so a breakpoint and the call's end: the end's currentResolution, which the promise counts in its
    // scale, is its last step's equation's, and a sliver's is far coarser, enough to pass a current well off
    // as within its scale: advance-promise.test.js)
    const gap = limit - tau, even = !fixed && gap > step && gap < 2 * step;
    // (so too a condition the readings say is under two steps away; and a step taken over to end where one is met)
    const due = watch && !fixed && !(sought > 0) ? watch.ahead(step) : Infinity, nearly = due > step && due / 2 < (even ? gap / 2 : step);
    const proposal = sought > 0 ? tau + sought : fixed ? segmentStart + stepIndex * step : nearly ? tau + due / 2 : even ? tau + gap / 2 : tau + step, intended = step;
    // A step that ends within the rounding of its limit ends there: 4ε·|t|, two routes to one time (12 × 0.1 s and 1.2 s),
    // but no more than a thousandth of a step, which late on the clock is a step it has to resolve. (An eighth of a fixed one:
    // its grid isn't evened out before the end, and a sliver left there would be read)
    const apartBy = 4 * Number.EPSILON * Math.max(Math.abs(limitAbs), Math.abs(origin), Math.abs(tau));
    const rounding = Math.max(4 * Number.EPSILON * Math.max(Math.abs(limit), Math.abs(tau)), Math.min(apartBy, (fixed ? 0.125 : 1e-3) * Math.min(proposal - tau, gap)));
    const endTau = proposal >= limit - rounding ? limit : proposal;
    const end = endTau === limit ? limitAbs : origin + endTau;
    const h = endTau - tau, hitEdge = endTau === limit && limitAbs === nextEdge;
    lastTried = h;
    if (!(h > 0)) return underflowFail(`step size underflows at t=${time}${lastRejection()}`);
    const haveHistory = method === 'bdf2' && !atBreakpoint && dtLast > 0;
    const useOlder = haveHistory && bdf2Ratio(h, dtLast, endTau, tau) ? older : null, qStep = useOlder ? h / dtLast : 0, rest = Math.max(0, edgeAbs - origin - endTau);
    let why, error = 0, milned = false;
    stepTaken = false;
    try {
      if (linear && endTau !== limit) along(candidate.V, endTau); else sampleDrive(candidate.V, end, hitEdge ? 'left' : 'right');
      // (Milne's estimate will judge this step: its predictor is Newton's start where it came closer last step)
      predictFor = milne && useOlder && depth >= 3 && hOldest > 0 && predictorCloser ? candidate : null;
      why = solveStep(candidate, old, useOlder, h, dtLast);
      predictFor = null;
      // (the factor of the solve whose state the step keeps, and its equation: a landing's resolution
      // reads it while it stays live, finalReading)
      coarseFactor = why ? null : { op: lastRun.op, eq: lastEq };
      if (!why) {
        coarseI.set(eqn.current); coarseD.set(eqn.displacement); coarseSupply.set(eqn.supply); coarseTies.set(eqn.ties);
        coarseFloor = eqn.currentFloor; coarseNoise = chargeNoise(h, useOlder);
        currentResolution = eqn.currentResolution;
        coarseCut = lastEq !== eqn;
        // (the first BDF2 step after a BE step, estimated by halves, is carried after them, its F̈ from inside the
        // step: estimateBE's head. Where Milne's is tried and fails, the halves follow with the defect carried)
        const milneTried = milne && useOlder && depth >= 3 && hOldest > 0;
        const inStep = promised && !fixed && useOlder && !milneTried && lastInfo && !lastInfo.older ? { eq: lastEq } : null;
        if (promised && !inStep) carry(useOlder, h);
        if (milne && useOlder && depth >= 3) {
          const h2 = hOldest;
          if (h2 > 0) { error = milneEstimate(h, dtLast, h2, rest); milned = Number.isFinite(error); }
          if (!milned) diagnostics.milneFallbacks = (diagnostics.milneFallbacks ?? 0) + 1;
        }
        if (!fixed && !milned) {
          const mid = tau + h / 2;
          if (!(mid > tau && mid < endTau)) return underflowFail(`half step underflows at t=${time}${lastRejection()}`);
          const h1 = mid - tau, h2 = endTau - mid;
          if (linear) along(middle.V, mid); else sampleDrive(middle.V, origin + mid, 'right');
          fine.V.set(candidate.V);
          why = solveStep(middle, old, useOlder, h1, dtLast);
          if (!why) ratesOf(middle, eqn.current, middleX);
          why ??= solveStep(fine, middle, useOlder ? old : null, h2, h1);
          if (!why) error = estimate(h, qStep, useOlder ? h1 / dtLast : 0, rest);
          if (!why && promised && !useOlder) estimateBE();
          if (!why && inStep && error <= 1) { inStep.h1 = h1; carry(useOlder, h, inStep); }
        }
      }
    } catch (e) {
      return fail(`advance at t=${end}: ${e.message}`, { kind: 'lost' });
    }
    diagnostics.lastError = fixed ? null : error;
    if (why || !(error <= 1)) {
      if (sought > 0) { watch.refused(); sought = 0; }
      diagnostics.rejected++;
      rejecting++;
      const problem = why ?? `local error ratio ${error.toPrecision(3)}`;
      diagnostics.lastRejection = problem;
      if (why) {
        errorWhere = null;
        lastWhy = why;
      }
      if (fixed || h / 2 < opts.minStep) return stepFail(`the step ending at t=${end}: ${problem}`);
      const stalled = recordStall(attempts, !!why, why ? -h : 0);
      if (stalled) return stalled;
      // (in an opening, a shorter step that read no better: the longer ones, the head)
      if (open) {
        const next = openingNext(h, why ? Infinity : error, problem);
        if (next > 0) { step = next; continue; }
      }
      // (a step at the resolution of the segment's clock: half of it rounds to itself, or to the limit it ends on, and a
      // Milne-estimated step, which takes no half step to see that, would be retried until the step budget ran out: test/host.test.js)
      const mid = tau + h / 2;
      if (!(mid > tau && mid < endTau) || (endTau === limit && mid >= limit - rounding)) return underflowFail(`step size underflows at t=${time}${lastRejection()}`);
      // (a frame's first step past a corner starts at the length the last frame's had: BE's error goes as its square,
      // so what it reads says how much shorter, at most 64 times at once)
      step = onStart && !promised && !why && diagnostics.accepted === 0 ? h * Math.min(0.5, Math.max(1 / 64, 0.7 / Math.sqrt(error))) : h / 2;
      continue;
    }
    // (a condition met inside the step: the step over again, to end there. Before the step's end is judged: it may lie
    // past where the device can go, a cutoff's whole point)
    if (watch) {
      if (currents) { if (promised && readable) sc.read(candidate, untilI, linear && segment() > 0 ? driveRate(line.from, line.to, segment()) : driveRate(old.V, candidate.V, h)); else untilI.set(coarseI); }
      readI.set(untilI);
      const floors = currents ? readOver(h) : null;
      const found = watch.judge(h, watching(candidate, untilI), 4 * Number.EPSILON * tau + 1e-12 * h, floors);
      if (found?.again) {
        sought = found.again;
        diagnostics.sought = (diagnostics.sought ?? 0) + 1;
        const stalled = recordStall(attempts, false, 0);
        if (stalled) return stalled;
        continue;
      }
      if (found) met = { k: found.stop, rate: found.rate };
    }
    // every accepted state meets the conditions no row says (a diffuse layer's mesh condition,
    // conditions.js): a path that leaves the admissible region is refused where it leaves, by name, never
    // accepted. Checked only at the start, a run would pass or fail by where the caller split it, and with
    // short steps the artefact mode grows to a stall
    // (a layer drained by a held current past what reaches it: the current's account, where the state shows one)
    const leaves = outside(model, candidate.u, candidate.uLo, candidate.V);
    if (leaves) { const held = heldFault(); return fail(`the step ending at t=${end}: the state there ${leaves.why}${aside(held)}`, held ?? { ...leaves.fault, held: heldI.some((x, t) => x && old.V[t] !== 0) }); }
    const stalled = recordStall(attempts, false, h);
    if (stalled) return stalled;
    diagnostics.accepted++;
    if (control.budget) lastLedger(true);
    for (let k = 0; k < nT; k++) passedI[k] = Math.max(passedI[k], Math.abs(coarseI[k]));
    const cut = sought > 0 || nearly;
    if (watch) { const k = watch.commit(h, watched); if (k >= 0 && !met) met = { k }; if (ramped) counted(h); sought = 0; }
    rejecting = 0;
    jumpedOnly = false;
    if (open?.trigger) diagnostics.opening = { from: open.from, tried: open.tried.length, step: h, grown: h > open.trigger[0].h };
    // (a first step taken below where the opening began keeps its account until the steps grow back past it,
    // or for ten steps: past them the steps pass on their own, and a failure later is the run's, not its
    // start's: test/messages.test.js)
    if (open?.trigger && h < open.tried[0].h) opening = { ...open, accepted: h, after: 0 };
    else if (opening && (h >= opening.tried[0].h || ++opening.after > 10)) opening = null;
    open = null;
    anchorMissed = false;
    // the error carried on; the e-folds over the step of each current's scale, rtol·(|I| + σ) with σ =
    // currentAtol/rtol (the cap's ζ), where the step's two solves resolve its change (their gap under a
    // tenth). The scale's e-folds are the current's while |I| ≫ σ, none below the floor, and a sign change
    // passes through
    // I| + σ > 0. (The current's own, |ln(I_n/I_n−1)|, are infinite on the way to a zero, and capped by them each
    // step is a fixed fraction of what is left to it until the step underflows. Counted only while rtol·|I|
    // is above currentAtol, an RC's current decaying past it would go uncapped.)
    Eprevious.set(E); E.set(Enext);
    if (ownTracked) { EinPrevious.set(Ein); Ein.set(EinNext); }
    lastInfo = { h, last: dtLast, older: !!useOlder, cut: coarseCut, milne: milned, factor: coarseFactor };
    zeta = 0; zetaOf.fill(0);
    if (readable) {
      const rate = driveRate(old.V, candidate.V, h);
      sc.read(candidate, readNow, rate);
      // (the check against: the half steps' end, or Milne's predictor)
      const check = fixed ? null : lastInfo.milne ? milneCheck : fine;
      // (Milne's filtered check, the trial less e, unevaluated: its reading to first order, I − ∇I·e, for the
      // terminals that get that far, below)
      const linearCheck = check !== null && check === filtered;
      if (check && !linearCheck) sc.read(check, readFine, rate);
      for (let t = 0; t < nT; t++) passage(t, h, end);
      for (let t = 0; t < nT; t++) {
        const r = readNow[t] / readLast[t], size = Math.abs(readNow[t]);
        if (!(r > 0) || !Number.isFinite(r) || !(size > currentAtol[t])) continue;
        const z = Math.abs(Math.log(r));
        // (counted only where the current moves as an exponential mode, its curvature index κ = I·Ï/İ² from
        // the last three readings over 0.5 (1 for a decay or a growth; ~0 where it heads linearly for a zero
        // or swings through one, ~−1 at a sine's turn): the cap's law, z²/3 per e-fold, is a decaying mode's,
        // and a current's e-folds on its way to a zero are infinite. Capped there, each step a fixed fraction
        // of what was left to the zero, the steps would reach the clock's resolution at the first crossing.)
        if (olderValid) {
          const d1 = (readNow[t] - readLast[t]) / h, d0 = (readLast[t] - readOlder[t]) / hOlder, kappa = (readNow[t] * 2 * (d1 - d0)) / ((h + hOlder) * d1 * d1);
          if (!(kappa > 0.5)) continue;
        }
        if (linearCheck) {
          sc.gradient(candidate, t, gradStep);
          let d = 0;
          for (let k = 0; k < L.n; k++) d += gradStep[k] * milneE[k];
          readFine[t] = readNow[t] - d;
        }
        if (!check || Math.abs(readNow[t] - readFine[t]) < 0.1 * z * size) { zetaOf[t] = z; rhoOf[t] = opts.rtol + currentAtol[t] / size; zeta = Math.max(zeta, z); }
      }
      // (E's budget is spent as the currents decay. One that grows by e^g leaves what its error was e^−g of its new
      // scale, so a swing of the drive that isn't a jump, a ramp's or a sine's, begins the count again by itself; the
      // least growth over the currents above their floor, and none where one falls)
      let grown = Infinity;
      for (let t = 0; t < nT; t++) if (Math.abs(readNow[t]) > currentAtol[t]) grown = Math.min(grown, Math.log(Math.abs(readNow[t]) / Math.max(Math.abs(readLast[t]), currentAtol[t])));
      if (grown > 0 && grown < Infinity) efolds *= Math.exp(-grown);
      efolds += zeta;
      readOlder.set(readLast); olderValid = true; hOlder = h;
      readLast.set(readNow);
    }
    if (floorLimited && !fixed) diagnostics.changeFloor = (diagnostics.changeFloor ?? 0) + 1;
    if (useOlder) diagnostics.bdf2++; else diagnostics.be++;
    if (haveHistory && !useOlder) {
      diagnostics.ratioFallbacks++;
      diagnostics.maxFallbackRatio = Math.max(diagnostics.maxFallbackRatio, h / dtLast);
    }
    diagnostics.lastTime = end;
    diagnostics.largestStep = Math.max(diagnostics.largestStep ?? 0, h);
    // (which start the next step's Newton takes: Milne's predictor where it came closer to this step's
    // solution than the linear extrapolation did, in the potentials (Newton's norm). On a steady hold the
    // linear start stays put while the quadratic's weights, Σ|l| ≈ 7 at equal steps and 29 at doubling ones,
    // amplify a floating level's rounding.)
    if (milned && useOlder && depth >= 3 && hOldest > 0) {
      let dp = 0, dl = 0;
      const w = h / dtLast;
      predictor(h, dtLast, hOldest, predU, predLo);
      for (let k = 0; k < L.n; k++) {
        if (!potentialSlot[k]) continue;
        const x = candidate.u[k] + candidate.uLo[k];
        dp = Math.max(dp, Math.abs(x - (predU[k] + predLo[k])));
        dl = Math.max(dl, Math.abs(x - ((old.u[k] + old.uLo[k]) + w * ((old.u[k] - older.u[k]) + (old.uLo[k] - older.uLo[k])))));
      }
      predictorCloser = dp < dl;
    } else predictorCloser = false;
    if (!fixed) wobble(h, end);
    sums.took(h, qStep, ratesOf(candidate, coarseI, coarseX));
    if (milne) {
      oldest.u.set(older.u); oldest.uLo.set(older.uLo); tOldest = older.time; hOldest = dtLast;
      // (this step's ΔP, by its own formula: BDF2's, or BE's h·I)
      const q = useOlder ? h / dtLast : 0, a = (1 + 2 * q) / (1 + q), b = (q * q) / (1 + q), last = passed[1];
      passed[1] = passed[0]; passed[0] = last;
      for (let k = 0; k < nT; k++) last[k] = (h * coarseI[k] + b * passed[1][k]) / a;
      passedFloor[1] = passedFloor[0]; passedFloor[0] = (FARADAY * coarseNoise) / a;
      // (and its stores' and charges' changes, and what it committed: BDF2's, or none modelled for BE)
      if (!stepTaken) changes(old, candidate, stepS, stepQ);
      const s1 = stored[1], q1 = plated[1];
      stored[1] = stored[0]; stored[0] = s1; s1.set(stepS); plated[1] = plated[0]; plated[0] = q1; q1.set(stepQ);
      const cNew = useOlder ? committedNext(h, dtLast) : 0;
      committed[1] = committed[0]; committed[0] = cNew;
      depth = hitEdge ? 0 : depth + 1;
    }
    const spare = older;
    older = old; old = candidate; candidate = spare;
    allow(old.ws);
    // (each potential's largest excursion, and the levels' weights from the next step's start)
    excursionTo(old); levelWeights(old);
    if (heldI.some(Boolean)) {
      trail.push({ time: end, V: heldI.map((x, t) => (x ? (old.u[L.terminalSlot[t]] + old.uLo[L.terminalSlot[t]]) * model.VT : 0)) });
      if (trail.length > 32) trail = trail.filter((_, k) => k % 2 === 0);
    }
    dtLast = h;
    older.time = time;
    lastStep = h;
    time = end;
    tauBefore = tau; tau = endTau; ownEnd = endTau !== limit;
    atBreakpoint = hitEdge;
    switched = false;
    // (a fixed step cut short to land on a record time keeps its grid: the next ends on it again)
    const landed = landing && endTau === limit;
    // (off the grid at the clock's resolution: a record time t0 + k·h formed on the absolute clock is the
    // grid point to rounding, not to the bit, and read as off the grid it would hold stepIndex, and the next
    // step end where this one did)
    if (!(fixed && landed && Math.abs(endTau - proposal) > rounding)) stepIndex++;
    if (stepWatch.ends) stepWatch.ends.push(end);
    // (a record ends on the moment, after the times this step passed on its way there, read from its interpolant)
    if (met && recorded) {
      let last = trace.next;
      while (last < recorded.length && recorded[last] < end) last++;
      if (recorded[last] !== end) recorded.splice(last, 0, end);
    }
    const readsBefore = diagnostics.landingReadings ?? 0;
    if (recorded) record(h, qStep, denseTrace, hBefore);
    if (denseState) { tiesBefore.set(coarseTies); tiesBeforeOk = true; }
    bookCharge(h, qStep);
    if (!milne) changes(older, old, dStore, dPlate);
    energy.step(older, old, h, qStep, milne ? stored[0] : dStore, coarseI);
    // (a breakpoint a hair before the call's end or a landing: the reading there follows a sliver step, and
    // its resolution, which the promise counts in the scale, is that sliver's, far coarser than a step's and
    // far coarser than the readings really scatter. The reading at the breakpoint, the end of a real step, is
    // judged as a landing's, and the end keeps its own verdict: what the sliver moves, its estimate carries.
    // Judged on the sliver alone, a current well off, even of the wrong sign, could pass)
    if (hitEdge && promised && !fixed && (diagnostics.landingReadings ?? 0) === readsBefore) {
      const ahead = (recorded && trace.next < recorded.length ? recorded[trace.next] : t1) - time;
      if (ahead > 0 && ahead < Math.max(h, intended) / 2) {
        const r = finalReading(true, apart());
        if (r) {
          judgeLanding(r);
          diagnostics.edgeReadings = (diagnostics.edgeReadings ?? 0) + 1;
          // (the last such reading's worst current, its ratio and scale: diagnostics.edgeReading)
          let w = null;
          for (let k = 0; k < nT; k++) {
            const scale = scaleOf(r.current[k], k, r.resolution[k]), ratio = Math.abs(r.error[k]) / scale;
            if (Number.isFinite(ratio) && (!w || ratio > w.ratio)) w = { terminal: model.terminals[k].name, ratio, scale };
          }
          if (w) diagnostics.edgeReading = { ...w, time };
        }
      }
    }
    if (hitEdge) {
      sums.corner();
      nextEdge = after(time);
      turns = []; turnSign = 0; sinceTurn = 0; lastFlip = -Infinity; period = 0; checked = null;
      stepIndex = 1;
      segmentStart = 0;
      origin = time;
      tau = 0;
      opened();
      if (watch) watch.corner();
      if (time < t1) {
        try {
          sampleDrive(nextV, time, 'right');
          switched = !sameV(old.V, nextV);
        } catch (e) {
          return fail(`advance at t=${time}: ${e.message}`, { kind: 'lost' });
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
      // (a step shortened for a landing, including a per-step frame's endpoint, says nothing against
      // the proposal where the error asks for no smaller step)
      const clipped = landed || even || cut || (!promised && time === t1);
      if (clipped && h < intended && 0.75 * ratio >= 1) step = Math.max(step, Math.min(maxStep, intended));
      // the e-fold cap (control.cap, the head): BDF2 loses z²/3 of a decaying mode per e-fold, z = h over
      // the scale's e-fold time, z²/(3·rtol) of the scale; z ≤ f·√(72·rtol)/(E + 8) keeps the sum since
      // the jump under 3·f² of it
      if (control.cap && zeta > 0) {
        let cap = Infinity;
        const reading = recorded && trace.next < recorded.length ? recorded[trace.next] : t1;
        for (let t = 0; t < nT; t++) if (zetaOf[t] > 0 && !(overBy(t, h, reading - time))) cap = Math.min(cap, (h * capFactor * Math.sqrt(72 * rhoOf[t])) / (efolds + 8) / zetaOf[t]);
        if (cap < step) { step = Math.max(opts.minStep, cap); diagnostics.capped = (diagnostics.capped ?? 0) + 1; cappedLast = true; } else cappedLast = false;
      } else cappedLast = false;
    }
  }

  // The returned reading at the final state: each current from the state (λ fresh there), its error from the
  // carried E (∇I·E, errorsAt: λ doesn't move with the state), and its resolution: how far the reading moves,
  // to first order, when every row of the last step's equation moves by an ulp of its gross, Σ|μ_r|·ε·scale_r
  // with Jᵀμ = ∇I (J that step's own matrix), plus what its Newton left, |μ·r|, and the reading's own
  // rounding.
  // (Measured: readings of runs whose steps differ scatter with an sd of 0.5–1.0 of √Σ(μ_r·ε·scale_r)²,
  // inside the sum. Newton's own tolerance, rowTol of each row's gross, is no measure of it: it can be orders
  // coarser than where fixed-step routes agree.)
  function finalReading(withResolution = true, reader = sc) {
    let rate = null;
    // (a call of no duration that jumped: the rate just after its jump, as its steps would have begun)
    if (jumpedOnly) rate = rateAfter(time);
    // (a linear drive's is its segment's slope, at any clock: samples a thousandth of a step apart can be none of the clock's grains)
    else if (linear && lastStep > 0 && segment() > 0) rate = driveRate(line.from, line.to, segment());
    else if (typeof drive === 'function') {
      // (the drive's rate at t1, from the left: the second-order backward difference of three samples 1e-3 of
      // the last step apart; first order, a sine's peak would read C·V̈·δ/2 of displacement, and samples much
      // closer would read their own rounding)
      const a = new Float64Array(L.drives), b = new Float64Array(L.drives), c = new Float64Array(L.drives);
      const delta = Math.max(1e-3 * lastStep, 64 * Number.EPSILON * Math.abs(time)), ta = time - delta, dt = time - ta, tb = time - 2 * dt;
      sampleDrive(c, tb, 'right'); sampleDrive(a, ta, 'right'); sampleDrive(b, time, atBreakpoint ? 'left' : 'right');
      for (let t = 0; t < nT; t++) { a[t] = b[t] - (4 * (b[t] - a[t]) - (b[t] - c[t])) / 2; }
      rate = driveRate(a, b, dt);
    }
    const out = { current: new Float64Array(nT), conduction: new Float64Array(nT), displacement: new Float64Array(nT), error: new Float64Array(nT), resolution: new Float64Array(nT).fill(NaN) };
    if (!readingAt(old, reader)) return null;
    reader.read(old, out.current, rate, out);
    // (∇I·E on the λ just refreshed here, errorsAt: grads[t] then holds each ∇I_t for the resolution below)
    errorsAt(old, out.error, out.current, rate, reader);
    if (!lastInfo || !withResolution) return out;
    try {
      eqn.use(older, lastInfo.older ? candidate : null, lastInfo.h, lastInfo.last);
      const q = (lastInfo.cut && eqn.cutEquation(older.ws)) || eqn;
      // The step's own matrix: its Newton's last factor, at the point its last correction polished, where
      // that is still live (nothing has bound its plan since: the state's λ is read on the reading form's
      // own plan, step-equation.js useReading) and of this equation; it differs from the matrix at old by
      // the correction, within stepTol, and the resolution wants two digits. Else (half steps since, an
      // island, a cut made anew) old's own.
      let op = null;
      const kept = lastInfo.factor;
      if (kept?.op && kept.eq === q) {
        try { kept.op.diagnostics; op = kept.op; } catch { op = null; } // (an expired operator throws)
      }
      if (!op) {
        op = q.bind(old);
        op.factor({ probe: false });
        diagnostics.factorizations++;
      }
      q.residual(old);
      const B = buffers(q.size);
      // (each row's rounding: an ulp of its gross, ε·scale_r)
      for (let r = 0; r < q.size; r++) B.floor[r] = Number.EPSILON * q.scale[r];
      for (let t = 0; t < nT; t++) {
        const grad = grads[t];
        B.rhs.fill(0); B.rhs.set(grad);
        // (a bound wants μ to a few digits: where the refinement says it stalled, its answer is checked by
        // the transposed action itself, |Jᵀμ − ∇I| within 1e-9 of ∇I's largest entry: behind R the cut's
        // pinned V row can read a backward error of 1 on its own tiny terms where Jᵀμ meets ∇I. And no row is
        // asked for less than 1e-13 of ∇I's largest entry: where nothing has reached, μ is subnormal and its
        // rows' residuals the subnormal grain, and where μ is large the action's own rounding misses a
        // tighter ask)
        const report = op.solveT(B.rhs, B.sol, { rtol: 1e-13, atol: 1e-13 * largest(grad), xtol: Infinity });
        let good = report.ok && B.sol.every(Number.isFinite);
        if (!good && B.sol.every(Number.isFinite)) {
          op.applyT(B.sol, B.Fp);
          let miss = 0, size = 0;
          for (let r = 0; r < q.size; r++) { miss = Math.max(miss, Math.abs(B.Fp[r] - B.rhs[r])); size = Math.max(size, Math.abs(B.rhs[r])); }
          good = miss <= 1e-9 * size;
        }
        if (!good) { diagnostics.currentReading = `the resolution's left solve: ${report.reason} (backward error ${report.backward})`; continue; }
        let v = 0, realized = 0;
        for (let r = 0; r < q.size; r++) { v += Math.abs(B.sol[r]) * B.floor[r]; realized += B.sol[r] * q.F[r]; }
        out.resolution[t] = v + Math.abs(realized) + reader.rounding(old, t);
      }
    } catch (error) {
      diagnostics.currentReading = `the resolution's matrix: ${error.message}`;
    }
    return out;
  }

  // A steady state the call ends at that a growing mode leaves (advance.unstable-rest). Local error control
  // can't see one: near the state the departure's error falls under the tolerance, the steps grow, and BDF2
  // at a step long against a mode's period damps it as it damps a decaying one (by ~ω⁴h³/4 a second), so the
  // trajectory is held at the state it would leave (the Brusselator past its Hopf comes back to its steady
  // state where the truth is a cycle). Checked where the steps followed an oscillation (three turns of the
  // tracker above, its half periods within 2× of each other), the steps since the last such three's last turn
  // reached a quarter radian of its period (ω·h > 0.25, where BDF2's damping beats a growth of 0.4% of ω; at
  // ~0.34, 1%), and the last step moved no potential by more than rtol + atol: then solve() from the end
  // state, and stability() at the steady state it finds within 10·(rtol + atol) (its certificates first, its
  // Arnoldi search after), and a warning where the verdict is unstable. Nothing on a run that doesn't end so:
  // its cost is a projection a step. It doesn't see a start at the steady state itself (no motion, no turns)
  // nor a real growing mode (no oscillation to follow).
  // A chain of calls carries its tracker (state.history.wobble), and with it the check's outcome
  // (wobble.checked), so a chain checks as the straight call would, once, not once a call: a frame loop that
  // solved for the rest state in every frame would spend each frame's budget on it. A carried outcome stands
  // while the state, after it, has moved (Σ over its steps of the largest change in a potential or level, an
  // upper bound on how far it is from where it was checked) less than the outcome could be changed by: off −
  // 10·(rtol + atol), where it was off the steady state by off (closer it can't have come), and 10·(rtol +
  // atol) where it was at one (the neighbourhood the verdict was read in) or the solve failed. A new
  // oscillation (a regular three of turns), a jump or a breakpoint clears it, with the tracker. A check a
  // budget cut short is carried too, and run again only by a call with more than twice the budget it had (or
  // none): a frame loop pays for it once, not every frame. An unstable verdict carried is said again, as
  // found. diagnostics.restCheck says what the check found, and carried: { at, moved } where it was carried.
  function restCheck() {
    if (fixed || !(period > 0) || !((2 * Math.PI * sinceTurn) / period > 0.25 && lastMove <= opts.rtol + opts.atol)) return null;
    const tol = opts.rtol + opts.atol;
    if (checked && (checked.cut ? control.budget && !(budgetLeft() > 2 * checked.had) : checked.drift < checked.need)) {
      diagnostics.restCheck = { ...checked.found, period, step: sinceTurn, carried: { at: checked.at, moved: checked.drift } };
      return checked.warning ? unstableRest(checked.warning, sinceTurn) : null;
    }
    const controls = model.controlsOf(old.V), check = diagnostics.restCheck = { period, step: sinceTurn };
    const here = { modelKey: model.key, u: Float64Array.from(old.u), uLo: Float64Array.from(old.uLo), time, controls, driveSample: Float64Array.from(old.V) };
    const had = budgetLeft(), keep = (need, warning) => { checked = { at: time, drift: 0, need, found: { ...check }, ...(warning && { warning }) }; };
    const cut = (why) => { check.why = why; checked = { at: time, drift: 0, cut: true, had, found: { ...check } }; return null; };
    let rest, st;
    if (!(had > 0)) return cut(`unchecked: ${spentWords()}`);
    try { rest = solve(model, here, controls, budgeted()); } catch (error) { rest = { ok: false, reason: error.message }; }
    if (!rest.ok && rest.diagnostics?.budget?.spent) return cut(`unchecked: ${spentWords()}, its solve cut short`);
    if (!rest.ok) { check.why = `solve: ${rest.reason}`; keep(10 * tol); return null; }
    // (stability() takes no budget: it starts only with some left, and its Arnoldi search is the check's)
    if (!(budgetLeft() > 0)) return cut(`unchecked: ${spentWords()}, before its stability()`);
    let off = 0;
    for (let r = 0; r < L.n; r++) if (wobbleW[r]) off = Math.max(off, Math.abs((rest.state.u[r] - old.u[r]) + (rest.state.uLo[r] - old.uLo[r])));
    check.off = off;
    if (!(off <= 10 * tol)) { check.why = 'not at the steady state solve finds'; keep(Math.max(off - 10 * tol, 10 * tol)); return null; }
    try { st = stability(model, rest.state, { modes: 2 }); } catch (error) { st = { ok: false, verdict: 'undecided', modes: [], reason: error.message }; }
    check.verdict = st.verdict;
    const mode = st.modes.reduce((best, m) => (!best || m.lambda.re > best.lambda.re ? m : best), null);
    if (st.verdict !== 'unstable' || !mode || !(mode.lambda.re > 0)) { if (st.reason) check.why = st.reason; keep(10 * tol); return null; }
    const growth = mode.lambda.re, im = Math.abs(mode.lambda.im), T = im > 0 ? (2 * Math.PI) / im : null;
    Object.assign(check, { growth, modePeriod: T });
    const found = { growth, period: T, off, at: time };
    keep(10 * tol, found);
    return unstableRest(found, sinceTurn);
  }
  function unstableRest({ growth, period: T, off, at }, since) {
    // (a mode that only grows, resolved by a step of a tenth of its e-fold)
    const step = fig(T ? (T / (2 * Math.PI)) * Math.cbrt((4 * growth * T) / (2 * Math.PI)) / 2 : 0.1 / growth);
    return {
      code: 'advance.unstable-rest', growth, period: T, step: since, maxStep: Number(step), time,
      message: `By t = ${fig(time, 4)} s the curve is flat only because the time steps grew too long: this steady state is unstable, and the device ${T ? `would swing about it every ${fig(T)} s` : `would leave it, ${fig(Math.E)} times farther every ${fig(1 / growth)} s`}.`,
      fix: `Run it again with maxStep: ${step}.`,
      detail: `the state at t=${time} sits at a steady state (within ${off.toPrecision(2)} RT of the one solve finds there${at !== time ? `, checked at t=${at} in this chain of calls, the state moved under ${(checked.drift + 1e-300).toPrecision(2)} RT since` : ''}) that stability() finds unstable: a mode growing at ${growth.toPrecision(3)} s⁻¹${T ? ` with period ${T.toPrecision(3)} s` : ''}. ` +
        `The steps since the oscillation it followed last turned reached ${since.toPrecision(3)} s, long against its period (${period.toPrecision(3)} s), and BDF2 at such steps damps a growing mode as it damps a decaying one, so the trajectory, which leaves the state, was held at it. ` +
        `To follow it: a maxStep under the period (BDF2 damps an oscillation at ω by ~ω⁴h³/4 a second, so this growth survives at ω·h < (4σ/ω)^(1/3)${T ? `, h < ${((T / (2 * Math.PI)) * Math.cbrt((4 * growth * T) / (2 * Math.PI))).toPrecision(2)} s` : ''}), or a tighter rtol, from a state off the steady state`,
    };
  }

  const terminals = {};
  const accepted = diagnostics.accepted !== 0 && !jumpedOnly;
  // A moment's time is set by the reading that met it, and is off by that reading's error over its slope
  // (stopped.timeError). Where the device changes fast there (a lattice about to fill), that little time is most of E at
  // this instant: E's part along the trajectory, ẋ·δt. The state is then judged, and carried on, as the trajectory's own
  // at its moment, δt from this reading of the clock: E less that part, taken only where it is what puts a reading over
  // its scale. (Not under a drive in time, whose clock is its own.)
  let timeError;
  function atItsMoment(read) {
    const { of, terminal: t } = opts.until[met.k], ts = L.terminalSlot[t];
    if (!met.rate || carryLost || (of === 'V' ? ts < 0 : kinds[t] === 'I')) return read;
    const along = (v) => { if (of === 'V') return v[ts]; let s = 0; for (let k = 0; k < L.n; k++) s += grads[t][k] * v[k]; return s; };
    timeError = Math.abs(of === 'V' ? (E[ts] * model.VT) / met.rate : (read?.error[t] ?? NaN) / met.rate);
    const worst = (q) => {
      let w = 0;
      if (q) for (let k = 0; k < nT; k++) { const r = Math.abs(q.error[k]) / scaleOf(q.current[k], k, q.resolution[k]); if (r > w) w = r; }
      L.terminalSlot.forEach((slot) => { if (slot >= 0) w = Math.max(w, Math.abs(E[slot]) / potTol(slot)); });
      const big = largest(E), s = big > 0 ? 0.5 * inversePower(1e6 * big) : 0;
      return big > 0 ? Math.max(w, statesCarried(old, perturbed(probeB, old, E, s), s).ratio) : w;
    };
    const was = fixed || typeof drive === 'function' || opts.errorControl !== 'global' ? 0 : worst(read);
    if (!(was > 2)) return read;
    const q = lastInfo.older ? lastInfo.h / lastInfo.last : 0, a = (1 + 2 * q) / (1 + q), b = (q * q) / (1 + q), motion = new Float64Array(L.n);
    for (let k = 0; k < L.n; k++) {
      const step = (old.u[k] - older.u[k]) + (old.uLo[k] - older.uLo[k]);
      motion[k] = a * step - (q > 0 ? b * ((older.u[k] - candidate.u[k]) + (older.uLo[k] - candidate.uLo[k])) : 0);
    }
    const whole = along(motion);
    if (!whole) return read;
    const kept = [E, Eprevious, Ein, EinPrevious].map((v) => [v, Float64Array.from(v), along(v) / whole]);
    for (const [v, , part] of kept) for (let k = 0; k < L.n; k++) v[k] -= part * motion[k];
    const again = read && finalReading();
    if (worst(again) < was) { diagnostics.atItsMoment = was; return again; }
    for (const [v, was0] of kept) v.set(was0);
    return read && finalReading();
  }
  const read = accepted && promised ? finalReading() : null, reading = met && accepted && promised ? atItsMoment(read) : read;
  const controls = model.controlsOf(old.V);
  // (a call of no duration that jumped: the state's reading just after the jump, with no step's ledger or
  // resolution, and its error the carried one's through the jump; the impulse is state.impulses)
  const jumpReading = jumpedOnly ? finalReading(false) : null;
  if (jumpReading) {
    for (let k = 0; k < nT; k++) {
      const voltageError = promised && L.terminalSlot[k] >= 0 && { voltageError: carryLost ? NaN : E[L.terminalSlot[k]] * model.VT };
      terminals[model.terminals[k].name] = { current: jumpReading.current[k], conduction: jumpReading.conduction[k], displacement: jumpReading.displacement[k], ...(promised && { currentError: jumpReading.error[k] }), ...voltageError };
    }
  }
  for (let k = 0; k < nT; k++) {
    const name = model.terminals[k].name;
    if (!accepted) continue;
    const ledger = { current: coarseI[k], conduction: coarseSupply[k], displacement: coarseD[k], resolution: currentResolution };
    // (a terminal whose voltage is an unknown: its V's carried error, in volts, which needs no reading of the
    // current, so a terminal with no reading, a lattice host held at a current beside three terminals on a
    // conductor, still has its voltageError)
    const voltageError = promised && L.terminalSlot[k] >= 0 && { voltageError: carryLost ? NaN : E[L.terminalSlot[k]] * model.VT };
    terminals[name] = reading
      ? { current: reading.current[k], conduction: reading.conduction[k], displacement: reading.displacement[k], currentError: reading.error[k], currentResolution: reading.resolution[k], ...voltageError, ledger }
      // (promise: false: the ledger's, with no error estimate, absent rather than NaN)
      : { current: coarseI[k], conduction: coarseSupply[k], displacement: coarseD[k], ...(promised && { currentError: NaN }), currentResolution, ...voltageError, ledger };
  }
  // the promise (the head): each current's estimate against 3·(rtol·|I| + currentAtol + its resolution),
  // at the end and at each landing of a trace (the worst of them, its time said)
  if (!promised) diagnostics.promise = 'off';
  if (accepted && promised) {
    // (a terminal whose estimate or resolution isn't a number, or that couldn't be read at all, is named
    // in unestimated, with why, and doesn't hide another's ratio: advanceRun says it, by name)
    const ends = [], unestimated = new Set(landingUnestimated);
    for (let k = 0; k < nT; k++) {
      const scale = reading ? scaleOf(reading.current[k], k, reading.resolution[k]) : NaN, ratio = reading ? Math.abs(reading.error[k]) / scale : NaN;
      if (!Number.isFinite(ratio)) { unestimated.add(model.terminals[k].name); continue; }
      carriedByResolution(k, reading, scale, time, false);
      ends.push(judged(k, reading, scale, ratio, time));
    }
    const atEnd = worstOf(ends) ?? { ratio: 0 }, landed = worstOf(landings), worst = landed && worse(landed, atEnd) ? { ...landed, end: atEnd.ratio } : atEnd;
    if (unestimated.size) Object.assign(worst, { unestimated: [...unestimated], why: carryLost ?? readingLost ?? diagnostics.currentReading ?? 'its estimate or its resolution is not a number' });
    // (a terminal whose V is an unknown: its carried error against the potentials' tolerance, (rtol +
    // atol)·V_T, the worst of the end's and the landings', with what was carried in. The e-fold cap doesn't
    // act on it, a held current having no e-folds; advanceRun's rerun tightens the step's tolerance.)
    voltageAt(time, false);
    stateAt(time, false);
    const voltage = worstVoltage && { ...worstVoltage, carriedIn: carriedInV };
    diagnostics.currentPromise = { ...worst, carriedIn, efolds, efoldsIn, ...(voltage && { voltage }), ...(carryBound > 0 && { carryBound }), ...(control.cap && { capFactor }), ...((carryLost ?? readingLost) && { lost: carryLost ?? readingLost }), ...(worstState && { state: worstState }) };
  }
  const stopped = met && { [opts.until[met.k].of]: model.terminals[opts.until[met.k].terminal].name, at: opts.until[met.k].level, time, ...(Number.isFinite(timeError) && { timeError }) };
  const { amounts } = stateFacts(L, model.facts, old.ws), two = old.ws.two;
  const targets = conservedTotals(model.at(controls).drive().conserved, amounts, two);
  // (its final state's: conditions.js; steps whose accuracy was the step Newton's floor, not rtol's;
  // a cold start's conserved amounts, the definition's)
  const warnings = cautions(model, old.u, old.uLo, old.V, time);
  // (a step that fell back from Gauss's first form took the ordinary rows to their rounding, which the
  // carried error, truncation's alone, doesn't see: solveStep, above)
  if (promised && !fixed && opts.errorControl === 'global' && diagnostics.gaussFirstFallbacks) warnings.push({ code: 'advance.gauss-fallback', steps: diagnostics.gaussFirstFallbacks, note: true, message: `In ${diagnostics.gaussFirstFallbacks} of ${diagnostics.accepted} time steps the voltages inside were rounded to about 10 nV, far below what a page shows.`, detail: `${diagnostics.gaussFirstFallbacks} of its ${diagnostics.accepted} steps fell back from Gauss's rows as their change over the step onto the ordinary rows, taken to their rounding (ε of a box's charge, below the dielectric time ε/σ several 1e-7 RT in φ and each level), which the carried error doesn't see: the state may be past rtol there by that much` });
  // (a current whose error the resolution alone carried into the promise. The scale adds the reading's
  // resolution, the rounding the last step's equation leaves in it, so an error over rtol that the resolution
  // covers passes; where the error is over the resolution too, it isn't that rounding, and the current is
  // good to about its error, not to rtol. Not near I ≈ 0, where the resolution is large and the error under
  // it)
  if (promised && !fixed && opts.errorControl === 'global' && resolutionCarried) {
    const c = resolutionCarried;
    warnings.push({ code: 'advance.current-resolution', terminal: c.terminal, time: c.time, error: c.error, current: c.current, resolution: c.resolution, ratio: c.ratio, ...(c.landing && { landing: true }), ...(Math.abs(c.error) <= VISIBLE * Math.abs(c.current) && { note: true }),
      message: `The current at '${c.terminal}' at t = ${fig(c.time, 4)} s, ${fig(c.current, 3)} A/m², is good only to about ${fig(Math.abs(c.error))} A/m².`,
      fix: 'That is coarser than rtol asks: for better, run the calls before this one at a smaller rtol too.',
      detail: `${c.terminal}'s current at t=${c.time}${c.landing ? ' (a landing of the trace)' : ''}: its estimated error ${Math.abs(c.error).toPrecision(3)} A/m² is ${c.ratio.toPrecision(3)}× rtol·|I| + currentAtol and over its resolution, ${c.resolution.toPrecision(3)} A/m² (the rounding the last step's equation leaves in the reading), which alone brings it within the promise: the current is good to about ${Math.abs(c.error).toPrecision(2)} A/m², not to rtol` });
  }
  // (a terminal whose split couldn't be read beside a finite current: said, never a bare NaN. A source's
  // terminal whose charge's Ramo weight wasn't found and whose conduction isn't its supplies' rates alone,
  // state-current.js)
  for (const [name, T] of Object.entries(terminals)) {
    if (!Number.isFinite(T.current) || (!Number.isNaN(T.conduction) && !Number.isNaN(T.displacement))) continue;
    warnings.push({ code: 'advance.split-unread', terminal: name, time,
      note: true, message: `The current at '${name}' stands (${fig(T.current, 3)} A/m²), but how it splits into conduction and displacement at t = ${fig(time, 4)} s can't be read at this instant.`,
      fix: `Both parts are NaN there. ${T.ledger ? `Show r.terminals${/^[A-Za-z_$][\w$]*$/.test(name) ? `.${name}` : `[${JSON.stringify(name)}]`}.ledger, the split over the last step.` : 'Show the current alone.'}`,
      detail: `${name}'s conduction and displacement at t=${time} aren't read (its charge's Shockley–Ramo weight wasn't found there, and its conduction isn't its supplies' rates alone), so they are NaN; its current, ${T.current} A/m², is its source's and stands${T.ledger ? `, and r.terminals.${name}.ledger has the last step's split, averaged over that step (conduction ${T.ledger.conduction}, displacement ${T.ledger.displacement} A/m²)` : ''}` });
  }
  if (diagnostics.changeFloor) warnings.push({ code: 'advance.change-floor', steps: diagnostics.changeFloor, note: true, message: `In ${diagnostics.changeFloor} of ${diagnostics.accepted} time steps the amounts changed by less than arithmetic can follow: an error far below what a page shows.`, detail: `${diagnostics.changeFloor} of its ${diagnostics.accepted} steps had their amounts' error set by the step Newton's resolution (64·levelTol of each amount), not by rtol of their change (errorScale 'change'): the accuracy there is that floor's` });
  const held = cold ? chargedAtRest(model) : [];
  if (held.length) warnings.push(coldCharge(held));
  // (nor a runaway's at a voltage the call was to stop at: stopping there is what it advises)
  // (not at a budget's stop: each may take a solve, seconds on a redox cell for the runaway's, a frame's work
  // many times over; the call that reaches to judges its own end)
  const runaway = accepted && !budgetStop && !(met && opts.until[met.k].of === 'V') && runawayWarning(warnings.some((w) => w.code === 'grid.debye'));
  if (runaway) warnings.push(runaway);
  const unstable = accepted && !budgetStop && restCheck();
  if (unstable) warnings.push(unstable);
  if (budgetStop) diagnostics.budget = { budgetMs: control.budget.ms, elapsed: budgetStop.elapsed, time, to: t1, stopped: true,
    ...(rejecting > 0 && { nextStep: step }) };
  // (each sample's ws is its evaluation: the next call from this state qualifies it, and its readouts
  // read it, by copy)
  if (accepted) { rememberEvaluation(model, old.u, old.uLo, old.V, old.ws); if (dtLast > 0) rememberEvaluation(model, older.u, older.uLo, older.V, older.ws); }
  // (the state returned, and the sample before it that its history carries, are ones the next call
  // accepts: qualified as its start will be, against the allowance it carries (above, allow). Past it,
  // a carried Gauss residual grew beyond any floor its row has had: a drift the steps made, said here)
  const unqualified = qualify(old);
  if (unqualified) return fail(`the state reached at t=${time} ${unqualified}, past the largest floor its row has had since the call's start (a carried Gauss residual that drifted)`, heldFault() ?? { kind: 'drifted' });
  if (dtLast > 0) {
    const olderUnqualified = qualify(older);
    if (olderUnqualified) return fail(`the state before the last step, at t=${older.time}, ${olderUnqualified}, past the largest floor its row has had since the call's start (a carried Gauss residual that drifted)`, heldFault() ?? { kind: 'drifted' });
  }
  const booked = energy.out(); // (energy.js: the run's energies, and the last step's powers)
  return {
    ok: true, diagnostics, warnings,
    ...(trace && { trace: traceOut() }),
    ...(watch && { stopped }),
    state: {
      modelKey: model.key, u: old.u, uLo: old.uLo, time, ...(ownEnd && { clock: { reads: time, origin, since: tau } }), controls, driveSample: old.V, targets,
      ...(carried.includes(1) && { gaussAllowance: Float64Array.from(allowance) }),
      ...(state?.recipe && { recipe: state.recipe }), // (a carry's, for the next: carry.js recipeOf)
      atBreakpoint, status: accepted || jumpedOnly ? 'stepped' : state?.status ?? 'initial',
      ...(accepted ? { terminals, lastStep } : jumpedOnly ? jumpReading && { terminals } : state?.terminals && {
        terminals: Object.fromEntries(Object.entries(state.terminals).map(([name, value]) => [name, { ...value }])),
        lastStep: state.lastStep,
      }),
      ...(coarseTies.length && (accepted ? { ties: Float64Array.from(coarseTies) } : !jumpedOnly && state?.ties && { ties: Float64Array.from(state.ties) })),
      ...(impulses.length && { impulses }),
      ...(booked && { energy: booked }),
      ...(watch && { watched: watch.memory(!!met) }),
      ...(budgetStop && rejecting > 0 && { stepRetry: { next: step, cap: maxStep, rejected: rejecting,
        problem: diagnostics.lastRejection, open, anchorMissed, settings: retrySettings() } }),
      carried: !promised ? { unpromised: true } : carryLost ? { lost: carryLost } : { E: Float64Array.from(E), ...(dtLast > 0 && { Eprevious: Float64Array.from(Eprevious) }), efolds, largest: Object.fromEntries(model.terminals.map(({ name }, k) => [name, largestI[k]])), excursion: { from: Float64Array.from(potFrom), refs: Float64Array.from(refFrom), most: Float64Array.from(columnsOut()) }, ...(floored.includes(1) && { floored: Uint8Array.from(floored) }), ...(control.cap && { capped: true }) },
      // (a call of no duration that jumped: no step behind its state, and the steps after it take Gauss's
      // stable form, as a call's own steps from its jump would; without it the next call's first steps meet
      // the ordinary rows' rounding and can underflow at a tight rtol. And one with no step behind it whose
      // state came in in the form hands it on, so a chain of calls of no duration is still the one call. A
      // solve's state, no history, keeps none: its next call's steps begin in the form by the start's own
      // rule, "A start no step produced")
      ...(dtLast === 0 && preferAnchor && (budgetStop || jumpedOnly || state?.history?.gaussFirst === true) && { history: { gaussFirst: true } }),
      ...(dtLast > 0 && { history: { step: dtLast, previous: { u: older.u, uLo: older.uLo, V: older.V, time: older.time }, ...(stepChargeValid && { charge: Float64Array.from(stepCharge) }),
        // (a budget stop or a completed per-step frame carries the proposal separately from the
        // accepted step. A completed frame ending on a breakpoint leaves a fresh start.)
        ...(!fixed && (budgetStop || (!promised && accepted && !atBreakpoint)) && { next: step }),
        ...(budgetStop && !fixed && typeof drive === 'function' && opts.linearDrive !== true && { cap: maxStep }),
        wobble: { turns: [...turns], sign: turnSign, since: sinceTurn, flip: lastFlip, period, ...(checked && { checked }) },
        ...(preferAnchor && { gaussFirst: true }),
        ...((passL.some((x) => x > 0) || postUntil.some((x) => x >= time)) && { passage: { L: Array.from(passL), post: Array.from(postL), until: Array.from(postUntil) } }),
        // (errorEstimate 'milne': its predictor's chain, the sample before previous, the charges passed over
        // the last two steps and their floors)
        ...(milne && depth > 0 && { milne: { depth, step: hOldest, oldest: { u: Float64Array.from(oldest.u), uLo: Float64Array.from(oldest.uLo), time: tOldest }, passed: passed.map((P) => Float64Array.from(P)), floors: [...passedFloor],
          stores: stored.map((v) => Float64Array.from(v)), plates: plated.map((v) => Float64Array.from(v)), committed: [...committed], sums: sums.out() } }) } }),
    },
  };
}

// (for tests: where ends is an array, each accepted step's end time is pushed to it, the times a trace's
// interpolants span under promise: false; null by default, nothing kept)
export const stepWatch = { ends: null };
export const ADVANCE_KEYS = new Set([...Object.keys(OPTIONS), 't0', 't1', 'step', 'initialStep', 'breakpoints', 'record', 'chordFinish', 'budgetMs', 'linearDrive', 'until']);
// budgetMs (the call's wall-time budget, an animation frame's): one clock for the call and its reruns, read
// only where a finite budget is given (none, or Infinity: never read, the call as without it). A finite
// budget is checked between attempts, including rejected ones. The first attempt runs whole (with a null
// start at a held current, the rest solve it starts from too). The solves a call takes after its steps
// (advance.runaway's limiting current, the rest check's state, a divergence's diagnosis in a refusal) take
// what's left of it, strictly (steady's budgetStrict: past it by one Newton iteration at most), and none
// starts with nothing left; a finding cut short is said unread (the runaway's limitUnread 'budget',
// diagnostics.restCheck.why, the refusal naming what the steps show and the check unread). At expiry, return
// the state reached. If the last attempt was rejected, its proposal and the opening's trials travel with the
// state, even when no step passed and the clock is unchanged. A projected drive jump and its impulse travel
// once. If the clock cannot express the last accepted interval or the next trial after a rejection, refuse
// for clock underflow, naming the numerical cause where available. A stopped frame returns its trace to the
// state reached and no rerun starts after it. Its promise is judged as at a call's end
// (diagnostics.currentPromise), and where it is over 3× the warning says so instead of a rerun or a refusal:
// the frame is the chain's, whose end, the call that reaches to, is judged as ever. A stopped state carries
// the step its control proposed next (history.next) and its call's step cap (history.cap: a drive function's
// span/32, the first call's, where a frame's own span shrinks as the chain nears to), so the next frame steps
// as the straight run does: a chain of one-step frames is the straight run's steps, to rounding.
const stopped = (r) => !!(r.ok && r.diagnostics.budget?.stopped);
function advanceRun(model, state, drive = {}, options = {}) {
  const unknown = unknownOption('advance', options, ADVANCE_KEYS);
  if (unknown) return { ok: false, reason: unknown, diagnostics: {}, warnings: [] };
  const budget = typeof options.budgetMs === 'number' && Number.isFinite(options.budgetMs) && options.budgetMs >= 0 ? { ms: options.budgetMs, start: wallClock() } : null;
  const r = advanceRuns(model, state, drive, options, budget);
  if (!stopped(r)) return broughtIn(model, r, options);
  const b = r.diagnostics.budget, p = r.diagnostics.currentPromise, v = p?.voltage;
  const over = [
    ...(p?.ratio > 3 ? [`${p.terminal}'s current's estimated error ${p.error.toPrecision(3)} A/m² is ${p.ratio.toPrecision(3)}× its scale (${p.scale.toPrecision(3)} A/m²)`] : []),
    ...(v?.ratio > 3 ? [`${v.terminal}'s V's estimated error ${(v.error * 1e3).toPrecision(3)} mV is ${v.ratio.toPrecision(3)}× its scale (${(v.scale * 1e3).toPrecision(3)} mV)`] : []),
    ...(p?.state?.ratio > 3 ? [says({ ...p.state, what: 'state' }, true).replace(/ at t=\S+ was /, ' is ')] : []),
  ];
  const worst = [...(p?.ratio > 3 ? [{ ...p, what: 'current' }] : []), ...(v?.ratio > 3 ? [{ ...v, what: 'voltage' }] : []), ...(p?.state?.ratio > 3 ? [{ ...p.state, what: 'state' }] : [])].map((q) => offBy(model, q)).find((q) => q.visible);
  const message = worst ? `At t = ${fig(b.time, 4)} s ${worst.words}: the time allowed for this frame (${b.budgetMs} ms) was too short to do better.`
    : `Not finished: the time allowed (${b.budgetMs} ms) ran out at t = ${fig(b.time, 4)} s of ${b.to} s.`;
  const fix = worst ? "A call cut short can't redo its steps: give each a larger budgetMs or a smaller rtol, or promise: false for a rough frame."
    : `Continue with advance({ from: r, to: ${b.to}, budgetMs }).`;
  const detail = `budget spent, not refused: the call stopped at t=${b.time} s of to=${b.to} s after ${Number(b.elapsed.toPrecision(3))} ms (budgetMs ${b.budgetMs}); the state reached is returned (done: false): continue with advance({ from: r, to, budgetMs })` +
    (r.diagnostics.accepted === 0 ? `. No step was accepted at t=${b.time}, the next trial is ${b.nextStep.toPrecision(3)} s (last rejection: ${r.diagnostics.lastRejection})` : '') +
    (over.length ? `. At t=${b.time}, ${over.join(', and ')}, over the promised 3×: a frame can't rerun (a rerun is the whole call again, past the budget), so the frames after it carry the error on, and the call that reaches to is judged as ever. Within the promise: a tighter rtol, or a budget the whole call fits in; promise: false checks none (a page's animation)` : '');
  return { ...r, warnings: [...(r.warnings ?? []), { code: 'advance.budget', time: b.time, to: b.to, budgetMs: b.budgetMs, elapsed: b.elapsed, ...(over.length && { promise: over }), ...(!worst && { note: true }), message, fix, detail }] };
}
// A reading over 3× its scale with this call's own share inside it: the calls before, each within its promise, brought the
// rest, and no rerun here reaches it. Refused, a page that advances frame by frame would lose its run for an error no plot
// shows, at whichever frame the sum passed 3×; so it is said instead (broughtIn), as a state's is, while the linearized
// estimate can be taken at its word: up to a tenth of the current, or V_T.
// And a current that has fallen to little: what was made while it was large is still there, however the steps are cut (a double
// layer's 700 A/m² gone to 7e-4 in a decay, its error 3e-4, which the same run a hundred times tighter confirms). Within 3·rtol of the
// largest current reported there (beside: the record's, and along the chain), it is said too, whoever made it; within 3·rtol of one that passed
// unreported (after), up to a tenth of the reading, as what came in is.
// (own: E less what came in carried on alone, where over 1× came in; else what the sum grew by)
const isSmall = (p) => p.beside !== undefined || (p.after !== undefined && Math.abs(p.error) <= 0.1 * Math.abs(p.current));
const chainsOwn = (model, p, what) => p.ratio > 3 && (isSmall(p) || ((p.own ?? p.ratio - p.carriedIn) <= 3 && Math.abs(p.error) <= (what === 'voltage' ? model.VT : 0.1 * Math.abs(p.current))));
// (and where what came in is over the promise by itself, another rerun has nothing to do)
const broughtOnly = (p) => p.ratio - p.own > 3;
function broughtIn(model, r, options) {
  const p = r.ok && r.diagnostics?.currentPromise, over = !p ? [] : [[p, 'current'], [p.voltage, 'voltage']].filter(([q, what]) => q && chainsOwn(model, q, what));
  if (!over.length) return r;
  const rtol = Number(fig((options.rtol ?? OPTIONS.rtol) / 10));
  return { ...r, warnings: [...(r.warnings ?? []), ...over.map(([q, what]) => {
    const { words, visible } = offBy(model, { ...q, what }), amps = model.spec.geometry && model.spec.geometry.type !== 'planar' ? 'A' : 'A/m²', came = q.own !== undefined ? q.own <= 3 : q.carriedIn > 3, unit = what === 'voltage' ? `${(q.error * 1e3).toPrecision(3)} mV` : `${q.error.toPrecision(3)} ${amps}`;
    return { code: 'advance.accuracy', what, terminal: q.terminal, error: q.error, ratio: q.ratio, rtol, carriedIn: q.carriedIn, ...(q.own !== undefined && { own: q.own }), ...(isSmall(q) && { largest: q.beside ?? q.after }), time: q.time, ...(!visible && { note: true }),
      message: `At t = ${fig(q.time, 4)} s ${words}, ${isSmall(q) ? `small beside the ${fig(q.beside ?? q.after)} ${amps} that has passed there` : 'built up over the run that led here'}${visible ? '' : ', less than a plot shows'}.`,
      fix: `For a closer run, give each call rtol: ${fig(rtol)}${came ? ', or make it one call' : ''}.`,
      detail: `${q.terminal}'s ${what === 'voltage' ? 'V' : 'current'}: its estimated error ${unit} at t=${q.time} is ${q.ratio.toPrecision(3)}× its scale, over the promised 3×, ${came ? `${q.carriedIn.toPrecision(3)}× of it carried in from before this call (state.carried)${q.own !== undefined ? ` (this call's own: ${q.own.toPrecision(2)}×)` : ''}, which no rerun of this call removes${CARRIED_REMEDY}` : `and its reruns didn't bring it within${isSmall(q) ? `; it is within 3·rtol of the ${(q.beside ?? q.after).toPrecision(3)} ${amps} that has passed` : ''}`}` };
  })] };
}
function advanceRuns(model, state, drive, options, budget) {
  // (promise: false is per-step control, errorControl 'local', unless named otherwise, which refuses)
  if (options.promise === false && options.errorControl === undefined) options = { ...options, errorControl: 'local' };
  return promisedRuns(model, state, drive, options, budget);
}
// the call held to the promise at κ = √rtol: its currents' reruns (currentRun), then its floating V's and
// its state's
function promisedRuns(model, state, drive, options, budget) {
  const first = currentRun(model, state, drive, options, 1, budget);
  const adaptive = options.step === undefined && (options.errorControl ?? OPTIONS.errorControl) === 'global';
  if (stopped(first) || !first.ok || !adaptive) return first;
  // A terminal whose V is an unknown, held to its potential's tolerance within 3× as a current is held to its
  // scale, and so the returned state: every φ̂, level and stored amount (the head). Neither error is a
  // decaying mode's that the e-fold cap could follow: on an axon's upstroke (a held current, V_m growing on
  // its own) V's goes as rtol, the step control's local tolerance κ·rtol keeping the end error proportional
  // to rtol (the head). So the rerun steps as at rtol·g, g = 0.9·2/ratio (at least 1e-3), by the worse of the
  // two, its promise still at rtol; where that leaves it over 3×, once more by the new ratio. Then a V over
  // 3× refuses, by name, and a state over 3× is said by a warning (advance.state-error) with the state
  // returned. A V error carried in over 3× refuses at once; a state's carried in over 3× is no rerun's to
  // remove (the state's own reruns skip it) and is warned.
  // (where the state's error carried in was over 3×, its reruns are judged on this call's own error, E less
  // what came in carried on alone: judged whole, what came in would hide this call's own error from its rerun
  // and take its warning's blame)
  const worst = (r, rerunnable) => {
    // (a V carried in over 3×: no rerun of this call reaches it, and it refuses only past 3×, below)
    const p = r.ok && r.diagnostics.currentPromise, v = p?.voltage && !(rerunnable && p.voltage.carriedIn > 3) && { ...p.voltage, what: 'voltage' };
    const st = p?.state && (!(rerunnable && p.state.carriedIn > 3) ? { ...p.state, what: 'state' }
      : p.state.own && { ...p.state.own, time: p.state.time, carriedIn: p.state.carriedIn, what: 'state', own: true });
    return !v ? st : !st ? v : st.ratio > v.ratio ? st : v;
  };
  const w = worst(first, true), v0 = first.diagnostics.currentPromise?.voltage;
  if (v0 && v0.ratio > 3 && v0.carriedIn > 3 && !chainsOwn(model, v0, 'voltage')) return { ok: false, fault: accuracy(v0, 'voltage', options), diagnostics: first.diagnostics, reason: `${says({ ...v0, what: 'voltage' })}, and ${v0.carriedIn.toPrecision(3)}× its scale was carried in from before this call (state.carried), which no rerun of this call removes${CARRIED_REMEDY}` };
  if (!w || !(w.ratio > 2)) return stateSaid(model, first, options);
  const runs = [first];
  let g = 1, last = first;
  while (runs.length < 3) {
    const x = worst(last, true);
    if (!x || !(x.ratio > (runs.length === 1 ? 2 : 3)) || (runs.length > 1 && x.what === 'voltage' && broughtOnly(x))) break;
    g = Math.max(1e-3, g * Math.min(1, (0.9 * 2) / x.ratio));
    last = currentRun(model, state, drive, options, g, budget);
    if (!last.ok || stopped(last)) break;
    runs.push(last);
  }
  // (a rerun that fails where the run before it stood leaves that one: its V within the promise or said, its state said; one out of attempts, only a run
  // within it, as in currentRun)
  const failed = !last.ok && last.reason, spent = last.fault?.kind === 'attempts';
  if (failed) last = runs.findLast((r) => { const { voltage: q, state } = r.diagnostics.currentPromise; return spent ? !(q?.ratio > 3 || state?.ratio > 3) : !(q?.ratio > 3) || chainsOwn(model, q, 'voltage'); }) ?? last;
  const d = last.diagnostics;
  // (diagnostics.voltageRerun where a floating V over 2× set it off, stateRerun where the state alone did)
  const byV = v0 && v0.ratio > 2 && !(v0.carriedIn > 3) ? { ...v0, what: 'voltage' } : null;
  d[byV ? 'voltageRerun' : 'stateRerun'] = {
    why: named(model.spec, says(byV ?? w, true)), tolerance: g,
    runs: runs.map((r) => ({ accepted: r.diagnostics.accepted, rejected: r.diagnostics.rejected, factorizations: r.diagnostics.factorizations, voltage: r.diagnostics.currentPromise?.voltage, state: r.diagnostics.currentPromise?.state })), ...(failed && { failed }),
  };
  for (const r of runs) if (r !== last) { d.factorizations += r.diagnostics.factorizations; d.iterations += r.diagnostics.iterations; }
  if (!last.ok || stopped(last)) return last;
  const p = d.currentPromise.voltage;
  const after = `after ${runs.length - 1 === 1 ? 'a rerun' : `${runs.length - 1} reruns`} stepping as at ${g.toPrecision(2)}× rtol (${w.ratio.toPrecision(3)}× before${w.what === 'voltage' ? '' : `${w.own ? ', its own error' : ''}, at ${w.row ?? w.store}`})`;
  if (p && p.ratio > 3 && !chainsOwn(model, p, 'voltage')) return { ok: false, fault: accuracy(p, 'voltage', options), diagnostics: d, reason: `${says({ ...p, what: 'voltage' })}, ${after}` };
  return stateSaid(model, last, options, runs.length > 1 ? after : '');
}
// A returned state whose carried error is over 3× its scale, its reruns spent or none of this call's able
// to remove it (carried in over 3×): a warning by name and ratio, the call ok, its currents and floating
// V within their own promise (a state can be past it where they aren't: the Brusselator's phase on its
// limit cycle, a trace's level). advance.state-error { where (the row or store, named), ratio, error, scale,
// time, carriedIn }.
function stateSaid(model, r, options, after = '') {
  const s = r.ok && r.diagnostics.currentPromise?.state;
  if (!s || !(s.ratio > 3)) return r;
  const carried = `${after ? `, ${after}` : ''}${s.carriedIn > 3 ? `, and ${s.carriedIn.toPrecision(3)}× its scale was carried in from before this call (state.carried), which no rerun of this call removes${s.own ? ` (this call's own: ${s.own.ratio.toPrecision(3)}×)` : ''}` : ''}`;
  // (where concentrationAtol loosened the level at some step since the promise began, the error is the
  // floor's: a tighter rtol doesn't hold it, only a lower floor does)
  const remedy = s.floored
    ? 'its level was held only to concentrationAtol while its amount was under concentrationAtol/rtol, so a lower concentrationAtol holds it (a tighter rtol doesn\'t)'
    : 'a tighter rtol holds it (the error goes as rtol)';
  const { words, visible } = offBy(model, { ...s, what: 'state' }), atol = options.concentrationAtol, concentrationAtol = s.floored && typeof atol === 'number' ? Number(fig(Math.min(atol / 100, (0.1 * (options.rtol ?? OPTIONS.rtol)) * leastC0(model, s.row)))) : undefined;
  const short = s.floored ? (concentrationAtol !== undefined ? `Run it again at numerics: { concentrationAtol: ${fig(concentrationAtol)} } or smaller (it was ${fig(atol)})` : 'Run it again with a smaller numerics: { concentrationAtol } for it') : s.carriedIn > 3 ? 'Run the calls before this one at a smaller rtol' : 'Run it again at a smaller rtol';
  const message = `At t = ${fig(s.time, 4)} s ${words}, ${fig(s.ratio)} times what this run was asked to hold${visible ? ' (the currents and voltages at its terminals are held)' : ', though less than a plot shows'}.`, fix = `${short}${visible ? '' : ' if it matters'}.`;
  const detail = `${says({ ...s, what: 'state' })}${carried}. The state is returned, its currents and floating voltages held to their own promise as ever; ${remedy}, and a call from this state carries it on`;
  return { ...r, warnings: [...(r.warnings ?? []), { code: 'advance.state-error', where: s.row ?? s.store, ratio: s.ratio, error: s.error, scale: s.scale, time: s.time, carriedIn: s.carriedIn, ...(s.floored && { floored: true }), ...(concentrationAtol !== undefined && { concentrationAtol }), ...(!visible && { note: true }), message, fix, detail }] };
}
// the least a species' c0 is in the region of a level's row: what a floor has to lie under, rtol of it, to hold that level
function leastC0(model, row) {
  const [, g, i] = /^eta@(\d+):(\d+)$/.exec(row ?? '') ?? [], { grid, regions } = model.spec;
  let least = Infinity;
  if (i !== undefined) for (let k = 0, r = grid.nodeRegion[+g]; k < grid.nNodes; k++) if (grid.nodeRegion[k] === r) { const c = c0At(regions[r], +i, grid.x[k]); if (c > 0) least = Math.min(least, c); }
  return least;
}
// An estimate in a reader's words and units, and whether its error is one a reader could see (VISIBLE: of a current or an
// amount, or in thermal units of a voltage or a level).
function offBy(model, p) {
  const error = Math.abs(p.error), near = (what, size) => `${what} is off by about ${size}`;
  if (p.what === 'current') return { words: near(`the current at '${p.terminal}'`, `${fig(error)} A/m²`), visible: !(error <= VISIBLE * Math.abs(p.current)) };
  if (p.what === 'voltage') return { words: near(`the voltage of '${p.terminal}'`, figVolts(error)), visible: !(error <= VISIBLE * model.VT) };
  if (p.store !== undefined) return { words: near(p.store, `${fig((100 * error) / p.size)}%`), visible: !(error <= VISIBLE * p.size) };
  return { words: near(p.row, /^phi@/.test(p.row) ? figVolts(error * model.VT) : `${fig(error * model.spec.RT)} J/mol`), visible: !(error <= VISIBLE) };
}
// What a floating V's or a state's estimate says against its scale (the reruns' and refusals' words):
// a V in mV against (rtol + atol)·V_T (its weight past 40 RT of motion); a state's potential, a level or
// φ̂, in RT against (rtol + atol) RT (its weight: a trace's level under concentrationAtol, an excursion past
// 40 RT); a stored amount in mol/m² against rtol·|S| + concentrationAtol times its box.
function says(p, short = false) {
  const tail = short ? '' : ', over the promised 3×', at = `at t=${p.time}${p.landing ? ' (a landing of the trace)' : ''}`, is = short ? 'was' : 'is';
  const weight = (unit) => (p.weight > 1 ? ` × ${p.weight.toPrecision(3)}, ${p.by === 'concentrationAtol' ? 'a trace\'s level under concentrationAtol' : `its excursion over ${EXCURSION} ${unit}`}` : '');
  if (p.what === 'voltage') return `${p.terminal}'s V${short ? '\'s' : ':'} ${short ? '' : 'its '}estimated error ${(p.error * 1e3).toPrecision(3)} mV ${at} ${is} ${p.ratio.toPrecision(3)}× its scale ((rtol + atol)·V_T${weight('V_T')}, ${(p.scale * 1e3).toPrecision(3)} mV)${tail}`;
  if (p.row !== undefined) return `${p.row} (in the returned state): its carried error ${p.error.toPrecision(3)} RT ${at} ${is} ${p.ratio.toPrecision(3)}× its scale ((rtol + atol) RT${weight('RT')}, ${p.scale.toPrecision(3)} RT)${tail}`;
  return `${p.store} (in the returned state): its carried error ${p.error.toPrecision(3)} mol/m² ${at} ${is} ${p.ratio.toPrecision(3)}× its scale (rtol·|S| + concentrationAtol × its box, ${p.scale.toPrecision(3)} mol/m²)${tail}`;
}
// (what reaches an error carried in from earlier calls: their own rtol, as their error goes as it, or the
// stretch as one call, which judges and reruns it whole)
const CARRIED_REMEDY = ': the calls before at a tighter rtol (the error they carry on goes as their rtol), or the stretch in one call, from where the chain began';
// an error over the promise, for a page's words (refusals.js): its size in the reading's own unit, and what rtol was
const accuracy = (p, what, options) => ({ kind: 'accuracy', what, terminal: p.terminal, error: Math.abs(p.error), value: p.current, time: p.time, carriedIn: p.carriedIn > 3, rtol: options.rtol ?? OPTIONS.rtol });
// The call with its currents held to the promise (the head): a rerun with steps capped to a current's
// e-fold time, then every step capped, then the refusal. tolerance: the step control's rtol as a
// fraction of the promise's (a floating V's rerun, advanceRun).
function currentRun(model, state, drive, options, tolerance, budget = null) {
  let capped = !!(state?.carried?.capped);
  const adaptive = options.step === undefined && (options.errorControl ?? OPTIONS.errorControl) === 'global';
  // (a current with no error estimate is never passed silently: a lost estimate refuses under the promise
  // (adaptive steps, 'global'), and anywhere else, or a current that can't be read at all, is a warning
  // naming each terminal and why)
  const said = (r) => {
    const p = r.ok && r.diagnostics.currentPromise;
    if (!p?.unestimated) return r;
    const key = (n) => ((model.spec.ports ?? []).some((q) => q.name === n) ? `port:${n}` : `contact:${n}`);
    const who = `${p.unestimated.map(key).join(', ')}: ${p.unestimated.length > 1 ? 'their currents have' : 'its current has'} no error estimate`;
    if (p.lost && adaptive) {
      return { ok: false, fault: { kind: 'unestimated', terminals: p.unestimated, carried: /^carried in/.test(p.lost) }, diagnostics: r.diagnostics, reason: `${who} (${p.lost}), so the promise on ${p.unestimated.length > 1 ? 'them' : 'it'} can't be kept${/^carried in/.test(p.lost) ? ': the state carries the loss on from an earlier call, so start from a solve\'s state, or from the chain\'s last state whose estimate was kept' : ''}` };
    }
    const again = adaptive ? { rtol: Number(fig((options.rtol ?? OPTIONS.rtol) / 10)) } : options.step !== undefined ? { step: Number(fig(options.step / 2)) } : {};
    return { ...r, warnings: [...(r.warnings ?? []), { code: p.lost ? 'advance.estimate-lost' : 'advance.current-unestimated', terminals: p.unestimated, ...again, message: `${p.unestimated.length > 1 ? 'The currents' : 'The current'} at ${p.unestimated.map((n) => `'${n}'`).join(', ')} may be right, but nothing here could tell how far off ${p.unestimated.length > 1 ? 'they are' : 'it is'}.`, fix: `Run the call again at ${'rtol' in again ? `rtol: ${fig(again.rtol)}` : 'step' in again ? `step: ${fig(again.step)}` : 'a smaller rtol'} and compare.`, detail: `${who}: ${p.why}${adaptive ? '' : ' (no promise is checked under fixed steps or errorControl \'local\')'}` }] };
  };
  let first = attempt(model, state, drive, options, { cap: capped, tolerance, budget });
  // (the cap a rerun of an earlier call left follows a current by its e-folds: one that starts from nothing, a light put on in the dark, can
  // ask for steps the clock doesn't hold. Failed under it, the call is run as a first call is)
  if (capped && !first.ok) {
    const free = attempt(model, state, drive, options, { cap: false, tolerance, budget });
    if (free.ok) { free.diagnostics.uncapped = first.reason; first = free; capped = false; }
  }
  const promise = first.ok && first.diagnostics.currentPromise;
  if (stopped(first) || !promise || !adaptive || !(promise.ratio > 2) || promise.lost) return said(first);
  // (an error carried in from earlier calls over 3× its scale already: no rerun of this call removes it)
  // (within the promise, over 2× and under 3×, the call is ok: the rerun is for aiming lower, and no rerun of
  // this call reaches what came in)
  const carriedOnly = (p) => `${p.terminal}'s current: its estimated error ${p.error.toPrecision(3)} A/m² at t=${p.time} is ${p.ratio.toPrecision(3)}× its scale (rtol·|I| + currentAtol + its resolution, ${p.scale.toPrecision(3)} A/m²), over the promised 3×, and ${p.carriedIn.toPrecision(3)}× its scale was carried in from before this call (state.carried), which no rerun of this call removes${CARRIED_REMEDY}`;
  if (promise.carriedIn > 3) return promise.ratio > 3 && !chainsOwn(model, promise, 'current') ? { ok: false, fault: accuracy(promise, 'current', options), diagnostics: first.diagnostics, reason: carriedOnly(promise) } : said(first);
  // the rerun: the whole call again, its steps capped to the current's e-fold time (tightened by the
  // ratio where the first run was capped already)
  const tighten = capped ? 0.9 * Math.sqrt(2 / promise.ratio) : 1;
  const rerunOf = { ...promise, accepted: first.diagnostics.accepted };
  let second = attempt(model, state, drive, options, { cap: true, tighten, tolerance, budget, rerunOf }), runs = [first];
  // (where the cap didn't bring it in, the error isn't one decaying mode's, as where the step's norm is blind
  // to the mode its current follows (a resolved axon's clamp step): a second rerun caps every step too, at
  // √(1/ratio) of the capped run's largest, BDF2's end error going as h²)
  // (and again, at most twice, each sized from the run before: the h² law is rough where the error isn't one
  // mode's)
  // (a rerun whose cap alone takes more steps over the call than its step budget can't reach to: without a
  // wall budget it is refused before it runs, on what it would take)
  let unreached = null;
  for (let k = 0; k < 2; k++) {
    const again = second.ok && second.diagnostics.currentPromise;
    if (!(again && again.ratio > 3 && second.diagnostics.largestStep > 0) || broughtOnly(again) || stopped(second)) break;
    if (isSmall(again) && k && !(again.ratio < 0.9 * runs[1].diagnostics.currentPromise.ratio)) break;
    // (aimed at 1× its scale, not 2×: aimed at 2, the rough h² law lands near or past the promised 3)
    const maxStep = Math.min(options.maxStep ?? Infinity, 0.9 * Math.sqrt(1 / again.ratio) * second.diagnostics.largestStep);
    const span = (second.stopped?.time ?? options.t1) - (options.t0 ?? state?.time ?? 0), steps = span / maxStep, allowed = options.maxAttempts ?? OPTIONS.maxAttempts;
    if (!budget && steps > allowed) { unreached = { maxStep, steps, allowed, span }; break; }
    runs.push(second);
    second = attempt(model, state, drive, { ...options, maxStep, minStep: Math.min(options.minStep ?? 0, maxStep) }, { cap: true, tighten, tolerance, budget, rerunOf });
  }
  const d = second.diagnostics;
  d.rerun = {
    why: `${promise.terminal}'s current's estimated error ${promise.error.toPrecision(3)} A/m² at t=${promise.time} was ${promise.ratio.toPrecision(3)}× its scale`,
    first: { accepted: first.diagnostics.accepted, rejected: first.diagnostics.rejected, factorizations: first.diagnostics.factorizations, currentPromise: promise },
    ...(runs.length > 1 && { capped: { accepted: runs[1].diagnostics.accepted, factorizations: runs[1].diagnostics.factorizations, currentPromise: runs[1].diagnostics.currentPromise } }),
    ...(unreached && { unreached }),
  };
  for (const r of runs) { d.factorizations += r.diagnostics.factorizations; d.iterations += r.diagnostics.iterations; }
  if (!second.ok) {
    // (a rerun aims lower, and its short steps can fail where the run before it stood: within the promise, or with an error it can say. One that ran out of
    // numerics.maxAttempts was on its way to the promise, and more of them get there: only a run within it stands for that)
    const stands = runs.findLast((r) => { const q = r.diagnostics.currentPromise; return !(q.ratio > 3) || (second.fault?.kind !== 'attempts' && chainsOwn(model, q, 'current')); });
    if (!stands) return second;
    return said({ ...stands, diagnostics: { ...stands.diagnostics, factorizations: d.factorizations, iterations: d.iterations, rerun: { why: d.rerun.why, failed: second.reason } } });
  }
  if (stopped(second)) return said(second);
  const p = d.currentPromise;
  if (!(p.ratio > 3) || chainsOwn(model, p, 'current')) return said(second);
  // (where the reruns didn't bring it down, it is no error of this call's steps: what the state brought in,
  // judged here against a smaller current's scale (a jump that takes the current from large to small turns an
  // error carried in at a fraction of the old scale into many of the new); currentAtol holds it)
  const stuck = runs.length > 1 && !(p.ratio < 0.7 * promise.ratio);
  // (the rerun not run: what it would take, and what reaches the promise instead)
  const unrun = unreached ? `; the next rerun, every step at most ${unreached.maxStep.toPrecision(3)} s (√(1/ratio) of the largest), would take at least ${unreached.steps.toPrecision(3)} steps over the call's ${unreached.span.toPrecision(3)} s, past numerics.maxAttempts (${unreached.allowed}), so it wasn't run${!stuck && !(p.carriedIn > 0.3) ? `: a numerics.currentAtol over ${(Math.abs(p.error) / 2).toPrecision(2)} A/m² holds it where a current that small is noise, a looser rtol, or a numerics.maxAttempts over ${Math.ceil(unreached.steps)} runs it` : ''}` : '';
  const carried = stuck ? `; the reruns didn't bring it down${p.own <= 3 ? `: it came in with the state, and is judged here against a smaller current's scale (${p.carriedIn.toPrecision(3)}× its scale at the call's start, before any jump there)` : ''}: a numerics.currentAtol of about ${(Math.abs(p.error) / 2).toPrecision(2)} A/m² holds it, or the calls before at a tighter rtol`
    : p.carriedIn > 0.3 ? `; ${p.carriedIn.toPrecision(3)}× its scale was carried in from before this call (state.carried), which no rerun of this call removes${CARRIED_REMEDY}` : '';
  return {
    ok: false, fault: accuracy(p, 'current', options), diagnostics: d,
    reason: `${p.terminal}'s current: its estimated error ${p.error.toPrecision(3)} A/m² at t=${p.time} is ${p.ratio.toPrecision(3)}× its scale (rtol·|I| + currentAtol + its resolution, ${p.scale.toPrecision(3)} A/m²), over the promised 3×, after ${runs.length > 1 ? `${runs.length} reruns, its steps capped to its e-fold time and then every step to √(1/ratio) of the largest` : 'a rerun with steps capped to its e-fold time'} (${promise.ratio.toPrecision(3)}× before${runs.length > 1 ? `, ${runs[1].diagnostics.currentPromise.ratio.toPrecision(3)}× capped` : ''})${unrun}${carried}`,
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
