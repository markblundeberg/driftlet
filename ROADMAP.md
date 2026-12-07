# Roadmap

Where driftlet is, and where it's going. Scope stays sharp: 1D, local physics only (everything
must keep the Jacobian block-tridiagonal), pure JavaScript with no dependencies, fast enough
for live demos.

Since the cutover to 2.0, src/, test/ and bench/ are 2.0's. An entry about 1.x's code (most of
Next, and Done before 2.0) names 1.x's files as they were: v1.26.0 keeps them.

## Done

- **1.0** (2026-10-13), agent-first: the API audited and frozen (every option name checked, with
  the one meant suggested), llms.txt complete and within one read, warnings that say what to do,
  `check()` covering what an agent can't judge, and two rounds of cold agents building demos that
  agree with theory. From here, work follows users' reports.
- Solver core: graded grid with doubled interface nodes, block Thomas, Scharfetter–Gummel in
  quasi-Fermi (expm1) form, compensated double-double $`\bar\mu`$, damped Newton.
- Equilibrium and steady transport: direct steady solves when nothing is conserved, and
  exactly conserving giant steps when something is.
- Materials, regions and explicit per-interface alignment; interface $`\phi`$ laws (dipole, neutral,
  Helmholtz); strictly neutral ($`\varepsilon = 0`$) materials.
- Contacts: fixed levels with offsets, ohmic contacts, baths, gates and Stern layers,
  conductance links.
- Interfaces: blocking, conductance, and Butler–Volmer reactions with signed participants on
  either side (each rate an unknown of the face block); electrodes as conductor regions.
- Circuits: voltage, galvanostatic (incl. open circuit), load resistor.
- Bulk mass-action reactions.
- Strictly neutral regions solved in better-conditioned unknowns on transient steps (current
  continuity for one balance, $`\hat\phi'`$ and $`\eta - z\hat\phi`$ as unknowns): a 3 M KCl salt bridge
  with 1 µM traces of every other ion, between eddy-mixed solutions, runs from its unmixed start
  through days.
- Conserved combinations of reacting stretches (moieties) as constraint rows in the direct
  steady solve, as spectators already were: a closed cell with complexation solves straight to
  its steady state, cold or warm.
- Backward-Euler transients with step halving, and conservation bookkeeping.
- Statistics: one general per-material interface, $`c(\zeta)`$ with its capacitance matrix, and the
  excess-potential Scharfetter–Gummel flux. Fermi–Dirac, lattice gas (Bikerman crowding, site
  filling), Redlich–Kister, Debye–Hückel, custom functions.
- Neutral-combination (insertion) statistics for $`\varepsilon = 0`$ hosts, from an isotherm or a tabulated
  OCV curve, with $`\phi`$ undefined inside.
- Time and frequency: variable-step BDF2; adaptive `advance(tEnd, { tol, budgetMs })` for
  animation; small-signal impedance with complex block Thomas and complex profiles.
- Source continuation for cold starts at bias.
- A first performance pass: a benchmark suite (`npm run bench`, with deterministic counters checked
  against a committed baseline in CI), assembly without per-node
  allocation (about 2× faster), Newton started from the extrapolated state in adaptive
  transients (a third fewer iterations), and a tighter-damping retry for large jumps.
- Conductor regions (metals, fast ion conductors): the carrier's level and a conductivity only (mixed-form Ohm's law, surface charge as
  sheets), capacitive faces aligned by work function, electrode reactions at internal faces,
  bipolar electrodes.
- Internal ports: reservoirs attached to a window of interior nodes (held levels, volumetric
  conductance or exchange), e.g. grounding a 1D MOS channel, or a wire to a whole metal. And
  electrodes spread through a window (a port with Butler–Volmer reactions against its carrier, per
  area of electrode): the metal under a thin film, a crevice's walls, a porous electrode's matrix,
  held or floating at its mixed potential.
- A second-law validation: in steady state the free energy brought in through every terminal,
  $`\sum N\bar\mu`$ over every species, equals the dissipation inside (fluxes down their own $`\bar\mu`$
  drops, reactions by their affinities, interface and conductor resistance), each term $`\ge 0`$,
  exactly for the discrete equations.
- Terminals: the contacts and every port, each held at a voltage, behind a resistance or driven
  by a current (reference electrodes, three-electrode cells, grounded floating electrodes), with
  piecewise-linear waveforms (cyclic voltammetry), impedance at any terminal, and a fast `set()`
  for sources alone. Floating terminal voltages are bordered unknowns.
- Variable block sizes: each block holds only the unknowns that exist at its node, assembled
  straight into compact blocks by region kernels (conductor, dilute, concentrated); a face's
  block holds its displacement, its linked fluxes and its reaction rates. Bookkeeping after each
  step is read from the end boxes and port windows alone. Conductor regions are a single cell.
- Spectators solved directly in steady state, with their amounts as constraints (a bordered
  solve) instead of giant time steps: 5–8× fewer iterations where they occur.
- Transport extras: imposed advection (exact exponential fitting) and current-free eddy mixing
  (an Onsager term projected to carry no current).
- Validation suite (see the README), and docs.
- Shipped as 0.1.0: on npm and jsDelivr, with JSDoc types and a `.d.ts`, live demos on GitHub
  Pages (screenshots in the README), and CI on Node 22, 24 and 26.
- Releases by trusted publishing: a version tag stages the package on npm from GitHub Actions,
  with signed provenance and no stored token, and the owner approves it with 2FA (from 0.1.1).
- A real-browser smoke test of the demos in CI (`npm run smoke`): headless Chrome over the
  DevTools protocol, every control moved to its extremes, failing on any exception, console
  error, failed request or NaN drawn.
- Position-dependent rate constants (`kf` as a profile against x, averaged over each node's box
  so the total is exact on any grid), and Beer–Lambert `photogeneration()` in the kit, validated
  against collection theory from blue to red.
- Membranes as faces: a capacitor with Goldman–Hodgkin–Katz permeabilities, and pumps as
  saturating reactions on it (validated against GHK, Mullins–Noda, the static head and Donnan),
  from the membrane agent's debrief.
- Checks as results: `check(device, sol)` reports each species' ledger (J = F(G − R) under
  light), conservation, and the same device on a grid twice as fine, asked for by the perovskite
  agent.
- Curated devices with reference results from an independent code (`perovskiteCell()` and
  IonMonger's scans of it), and a transient recorder (`recorder()`: the trace across calls,
  frames at set times for scrubbing), both asked for by the perovskite agent.
- Screenshots retaken by script (`npm run shots`): each demo held at a set state (`?t=…`,
  `?phase=…`) on virtual time, so an unchanged page comes out byte-identical.
- Particle cartoons consistent with the model (`particles()` in the kit): dots drawn as a
  sample of a solution's concentrations, hopping at its one-way rates, so their density and net
  crossings agree with the fields at any step.
- Where the power goes (2.0's kit, `dissipation(r)`): the second law's book of a steady state,
  check()'s power item, split by mechanism (each species' transport, each reaction, each face's
  transfer) and place, and along x as W/m³ beside the band diagram, the parts summing to the total;
  validated against I²R in four resistors (a spherical shell's box by box), i·η at a Butler–Volmer
  face, a supported couple's concentration overpotential and an ideal-diode solar cell
  (test/dissipation.test.js), and drawn on the solar cell demo. Not yet: a transient's book (each
  store's dF/dt and the time scheme's remainder).

## Next

0. **One owner for strictly neutral charge (the next design piece).** A strictly neutral node is
   an index-1 DAE: its balances with an algebraic G(u) = 0, ions plus fixed charge plus a port's
   spread charge plus what its box holds of a face's or contact's D. That G is assembled in
   src/regions.js and src/boundaries.js. But src/start.js (equilibrateFaces' qOther, neutralPhi)
   and src/carry.js (netOf, neutralize) each sum their own subset of it. And _chargeRows, assuming
   every step starts on G = 0, deletes any disagreement from the pivot ion. Neon's 1.1 and R2 3.1
   (and tonight's _layOut) were that seam, and so were the 37 tests an exact _chargeRows broke.
   Neon's reading (its round-2 closing note, 20 Nov 2026): they are the map of every path relying
   on the silent deletion. The plan:
   - one gaussResidual(g)/projectNeutral(nodes), from the same terms the Gauss row assembles;
   - every state producer (initFromComposition, equilibrateFaces, carryState, the set()s that move
     charge) projecting through it;
   - then _chargeRows exact (the old charge at every node), with a check that no node enters a step
     off G = 0, the 37 tests read one by one as what each was relying on.

   Done first (20 Nov), the last step:
   - The exact rows were the 37's 16 by then, the other doors closed one by one in the meantime.
     All 16 were round-off: a solved state's net charge of ~1e-16 of its ions', over a step of
     1e-18 s, a current swamping the fluxes. So the rows carry a start's net charge exactly,
     except below 1e-12 of the ions' (round-off) where no gate is.
   - Probed through the whole suite, every real path enters its steps neutral to Newton's
     tolerance (3e-10 at most). The only starts further off were a test that perturbs u on purpose
     and a start that is refused.
   - Past 1e-8, a solution says so.
   - Neon's R2 3.1 device, with its carry fix undone, now keeps both ions to 1e-16 and fails its
     step, saying where. Before, it lost Q_dl/2F unwarned.

   Still open:
   - The producers' single owner, so the starts are right by construction.
   - A start far off neutral can't be carried in one step after a solve: it needs a current of
     δq/dt, which shortening only raises. (Below: Neon finds no physical path that needs it but a
     step in fixed charge.)
   - So does a start at round-off, in proportion: the first step after a solve reads the start's
     Gauss residual, ~1 to 10 ε of the stored ionic charge, as δq/dt through the terminals and the
     ledger alike: 3.0e-8 A/m² in an 86 ns step (the membrane combos' case 18), and 1e-3 A/m² it
     would be at 1 ps. bench/combos' kirchhoff allows exactly that offset (bathStartRoundoff in
     bench/combos/charge.js; Sol's chase, 23 Nov). Removing it would mean a start exact in Gauss.
   - A solve past a statistics model's range takes as long to refuse as its fallback ladder takes
     to search: the Debye–Hückel fixture past its range (test/fixtures) spends 35 s, and 159 of its
     222 held solves converge, so the time is real search, not wasted retries. Two orders of the
     same nested search run (an R-backed contact outside a floating one, then inside it); the
     second has rescued nothing in the suite, combos --n 40 or stress, but nothing there needs it
     either, so it isn't proved idle. A wall detector on the ramp's failures was ruled out: a
     passable basin 1 µV wide gave 18 failures before the ramp reached its target (Astra's chase,
     23 Nov; Neon's analysis before it). What would help: a solvable fixture that needs the second
     order, then sharing what the first order learned with it.

   Neon's third review (21 Nov 2026) audited every sum of this charge (13 places) and designed the
   owner; its plan replaces the one above where they differ:
   - The owner is built from shared term functions (a contact's and a face's capacitive D, a port's
     σ at a node) that both assembly and a gaussResidual(g) call, not read from the assembled Gauss
     row: the producers evaluate it at trial φ̂ many times a node, and a face's D is its own unknown.
     A standing check holds the two equal on every combos family.
   - Each producer's projection is its own:
     - the cold start, φ̂ at fixed η where a bath sets the levels, at fixed c where c0 does;
     - the face start, each passing ion's amount over the pair kept and a floating gate following
       the φ̂ moved under it (done: R3 1.7);
     - a regrid, φ̂ held (so a face's D and a gate's σ are kept) and each η_i shifted by −z_i δ, the
       concentrations moving in the charge direction only;
     - a set() of a gate's C, or a gate added: the concentrations kept and φ̂ jumping at the gates'
       total charge, each port's charge before it kept as its start (a new one's, zero), so the
       first step reads the transfer between gates as currents that sum to zero (R3 1.5: until
       then, the step says its start was off);
     - a step in a gate's V: nothing; the start is on G = 0 at the old drives, and the step solves
       the RC.
   - The t = 0⁺ impulse by transference numbers is dropped. A gate's step has no impulse (φ jumps,
     c and the gate's charge are continuous, the current finite over the RC time); and a local
     t_i split makes ions in a sealed cell, drops i·∇t_i, and can turn a co-ion negative. Only a
     step in a strictly neutral region's fixed charge needs one: refuse it, or solve the
     migration-only projection, −∇·(κ∇Φ) = Δρ_fixed with Φ the potential's impulse.
   - A bench/combos property, neutralG: after each producer (cold start, regrid, a drive step, a
     port's change), every strictly neutral node on G = 0 to 1e-12 of its scale; then one short
     step, no offNeutral warning.

   Done in round 3: the face start's floating gates (R3 1.7), and a step's check of each gated
   strictly neutral stretch, its ions against its gates' starting charges (R3 1.5 now says so).

   Done after it (22 Nov), Neon's plan with one change:
   - The check first: bench/combos' neutralG, which fails on R3 1.7, R2 3.1 and R3 1.5 with their
     fixes undone, and found two more (a regrid's gate start charges 1e-5 off; a sheet-charged
     face's cold start).
   - The owner is the assembled Gauss row itself, read once a round (src/neutral.js), not shared
     term functions: a projection that holds φ̂ or moves it linearly needs the row's non-ion part
     and its slope, not the row at every trial φ̂, so one assembly does, and nothing is written
     twice. A face's D enters as its slot, synced to its own row by the carry.
   - The carry's projections: a gate's hardware, φ̂ jumping at fixed c, the gates' charges kept (R3
     1.5 fixed, its warning kept as a net); a regrid, by stretch: where every ion is closed, φ̂ held
     and c in the charge direction, a held gate's total kept (Neon's rule: the net charge is kept,
     so the capacitors' is); where one is open, φ̂ at the carried levels and a held gate's charge
     read off the state. The change from Neon's plan is that second half: φ̂ held where the ions
     are open kept the coarse grid's error in the gate's charge, 8e-6, where by the levels the
     regridded state is the fine grid's to 1e-8. And φ̂ at the levels in a closed stretch never
     converges: the amounts and the small capacitors chase each other at 1e-5 a round.
   - The transient's cold start projects a box beside a capacitive face or contact that it left off.

   Done after Neon's fourth review (22 Nov), which read the owner and found six holes in it:
   - The joint solve (src/neutral.js, solveNeutral): each node's φ̂ (at its levels, or jumping at
     its concentrations), each closed stretch's level shift and each floating capacitor's voltage
     in one Newton solve. No switch by screening, no 'charge' mode in the producers, no held
     gate's total kept by hand: a regrid's face D lands on the fine grid's own history to 4e-9.
   - Capacitive contacts are capacitors like gates (start charge read off the state at the old
     drive; a hardware change keeps the plate's charge, the box jumping). The groups capacitors
     join are built over every strictly neutral box, with their plates and faces, and each step
     checks each group's start.
   - The cold start: capacitors uncharged, c0 kept (φ̂ jumping), a sheet's counter-charge in its
     edge boxes, closed amounts and floating charges held, never put back.
   - A capacitor's change beside a face to a metal: the metal's sheet starts from its charge before
     the jump (Neon's design, its closing reply), so the first step passes the charge between them
     through their terminals, recorded.

   Still open:
   - A group beside a diffuse layer isn't checked at the step (its rows read the layer's charge).
   - A drive changed in the same set() as a regrid: the solve holds the drives at their old
     values and the step passes the change, as for a drive alone; not yet in the neutralG property.
   - A step in a strictly neutral region's fixed charge: refuse it, or solve the migration-only
     projection (Neon, R3 DESIGN §3.3).

   Seen while fixing round 3, not reproduced yet: check()'s conservation floor and a steady
   solution's Kirchhoff check are sized by the largest area in the grid (src/checks.js
   conservation, src/solution.js), as the stepper's charge floor was (R3 3.1); and the start's
   pinned-contact density check skips a floating contact, though for an equilibrium link the
   density doesn't depend on V (a contact behind R at zeroCharge 20 V is refused only at its
   first solve).


   A second seam, after: assemble emitting steady and storage parts into separate accumulators,
   as DifferenceTerms does, so impedance() no longer takes (X(1e-30) − X(∞))·1e-30 (done:
   `_assembleSplit` and `_assembleSplitDifference` in `src/assemble.js`). Neon's R2 1.1 and 1.2
   both sat there.

1. **Harden the core** (ongoing), so the porcelain doesn't force refactors.
   - Transients with a capacitive contact beside a held electrode (found by `npm run lawsweep`):
     with a membrane capacitor too, the conserved K⁺ total drifted in proportion to the tolerance
     (fixed in 1.2.7: a contact's current lacked the membrane port's ∂/∂V, found by a cold review
     of `src/boundaries.js`; 28 of the failing transients pass with it too, 87 of 870 fail now),
     and some such devices fail their first step at one tolerance and not another. The sweep's second family shows it plainer: 34 of its 60
     transients fail, nearly all with a capacitive contact passing K⁺ (at I = 0 or behind a
     resistance) on a thin polar skin, most within 1e-7 s of the start, before and after the
     fixes of the cold review alike. Two mechanisms found (18 Oct 2026), neither fixed yet: the start's φ̂ runs
     from the left, so behind a closed or floating left end it sits 55 RT from the gauge a bath
     on the right holds (device 846's first step, carrying the whole film there by damped
     updates across a face, fails); and where c0 leaves a face out of equilibrium (S⁺ 1 and 0.1
     either side, so c_Na·c_Cl differs), a first step from the right gauge meets an exactly
     singular pivot (device 843). Starting at the bath's gauge fixed the first and broke the
     second, so it was reverted. The face start (the two nodes at such a face start in its
     equilibrium, each ion's amount kept) fixes both, the gauge offset being a bystander: 32 of
     the 60 fail now, every one with the capacitive contact on its polar skin, where starting at
     the bath's gauge made it worse (36). Its mechanism: the contact starts uncharged, 57 RT
     from the K⁺ level its link holds, and drives it across the skin in the first instant;
     started with the link at equilibrium instead (and the bath's gauge), its capacitor starts
     charged against a skin whose double layer doesn't exist yet, and the failures moved (817
     fixed, 869 broken, those behind a resistance now failing at t = 0). Either start breaks
     Poisson's equation or the link. A projection at t = 0 (every amount held, the potentials
     free) showed it isn't an inconsistent start but a real transient: the link closes 1.47 V
     within ~1e-13 s, below any step. Settled with the owner: a start asked for that violently is
     right to fail on, if it says why and what to do. It does (f1fcc37), and `solve()` first
     then `advance()` runs all 16 tried. A floating electrode's reactions likewise (Argon's
     law8, below). The sweep's devices no longer ask for it (2 Nov): their capacitors' zero
     charge is measured from the bath's φ (the K⁺ offset was right for a capacitor already charged
     1.47 V, not for one starting uncharged, and port p1's capacitance likewise 0.77 V), so each
     starts near its steady state, and all 90 transients that failed settle and agree with
     `solve()` (the sweep: all 735 compared, none differing); the old devices stay as the tests' fixtures,
     `device(c, { charged: true })`. Starting at the bath's gauge was tried again and again left
     alone: 64 of those 90 settle without it, 62 with it, and it moved the round-off-set F5 below
     by 1e-4 V between listings.
   - A floating double layer on a thin polar skin beside a neutral face (the sweep's second
     family, `capK`/`RcapK`): the skin's absolute level is held only through fluxes the storage
     term dwarfs, so at short steps its φ̂ and every η rattle together by ~1e-12/dt thermal units,
     no concentration moving. The error control counts that: at tol 1e-9 it chases it down to the
     shortest step at ~5e-5 s (28 devices; at 1e-8 and looser they run, and the sweep retries at
     1e-7). And `advance(1e-9)` from the cold start fails its first step even at the default tol
     (devices 812, 823), where `advance(1e6)` runs. An error norm on ln c and fields, rather than
     on φ̂ and η, would ignore it, a change to every transient's steps.
   - A port's window counted each of its nodes' whole box (a cold review of `src/boundaries.js`),
     a half cell past each end: up to 27% off on a coarse grid. Fixed in 1.2.8: each node whose box
     reaches into the window takes the part inside, so a window holds `to − from` on any grid
     (whole-region windows were right already). Still open: at a device end whose contact sets φ,
     the end node's share of a capacitance goes to the contact (0.0175 of 0.0200 F/m² for a
     0.2 µm window on 0.05 µm cells), O(h) there.
   - The time stepper's error control (a cold review of `src/timeSteps.js`): its estimate is
     Milne's device as if past states were exact, and reads low through the integrator's own
     (backward Euler by 1 + 1/(2ω), BDF2 by ~1.2), so accepted steps err up to ~1.3 tol. The
     right scales (1/2; (h + hp)/(3h + 4hp + 2hpp)) were tried: backward Euler's at 1/2 stalls
     runs whose state a start leaves off its algebraic equations (it's the low reading at short
     steps that lets them through), and BDF2's alone moved two MOS tests' trajectories. Also from
     the review: each call boundary costs a rejected step (a clamped last step carries a size
     whose ratio refuses BDF2), the backward-Euler estimate just after a jump runs 170–430× its
     true error, and the end-of-call snap (1e-10 of tEnd) is wider than round-off. The consistent
     start would take the first of these with it.
   - From Fable round 2's reviewers, still open: a trace has one point at a drive's jump (the
     value just before it), so a trapezoid of it miscounts; the docs give the right sum (each
     point's current times the step ending there), and a second point at each jump would make
     a trapezoid right too. And a cold `solve()` of an n-Si photoanode in Fe²⁺/Fe³⁺ at 0 V vs SHE
     fails from its own layout: its pseudo-transient ramp stops at the step floor after 23 steps,
     where the same ramp at 0 V from the layout built for 0.5 V converges in 52 (and 0.5 V → 0 V
     warm in 19 iterations). The start's layout, not the solve: one more of the starts below.
     (Fixed in 1.10: the error norm's floating terminals, `dt0` after a call, port traces, each
     face's production, `photogeneration()` toward −x, the return to level contacts,
     `impedance()` re-solving.)
   - The state audit (7 Nov 2026): the solver's state between calls is one list (`STATE` in
     src/solver.js), and test/state.test.js holds each field a run writes to it or to scratch,
     and a failed, refused or read-only call and a rollback to leave a device doing what a twin
     does, bit for bit. Still open: `step()` in src/timeSteps.js keeps its own list of what a
     failed step puts back (the start-of-step arrays), a second hand list beside `STATE`; and a
     `set()` of a drive to the value it already has still restarts the time steps' order (harmless,
     a first-order step).
   - From Fable round 5 (6 Nov 2026), still open:
     - Any grid option (`ratio` alone, `minCells`) drops the default grading from hmin = L/1000:
       a uniform 8-cell grid, unwarned. Documented, but the docs invite tuning `ratio` alone;
       filling the defaults per field would move every result of such a device.
     - The grid check can't see an error that doesn't shrink as hmin and hmax halve (a port's
       window falling between nodes: 20% at 9 nodes, 0.06% change on refinement).
     - Small acceptances: unused keys in `fixed` (a check broke face and port reactions, whose
       `fixed` is read through their sides), a bath material's temperature unwarned; a strictly neutral region's unbalanced `c0` refused
       at the first solve rather than at construction.
     - A regrid loses 7 ppm of a closed stretch's amount to interpolation (documented). (The
       2e-12 by which an `advance()` after a failed `solve()` differed from its twin's was the
       twin's: it lacked the two `set()` calls of drive around the solve, each of which restarts
       the time steps' order. With them, bit for bit the same; the state audit, 7 Nov.)
   - From Fable round 4 (6 Nov 2026), still open:
     - `advance()` at a `tol` its error estimate can't reach now stops where a step can't move
       the clock, `converged: false` (it stalled at a standstill, `converged: true`). The floor is
       the φ̂/η split's round-off at ε > 0 on steps far below the dielectric relaxation (~1e-7,
       measured, 1.x's docs/numerics.md, at 2f7691b); the charge rows remove that mode at ε = 0, and the same
       transform at ε > 0 nodes on short steps might lift it. A run with a small `maxSteps` can
       still end crawling above the clock's resolution (a sphere at tol 1e-7, 4000 steps:
       `converged: true`, current 3× off); a stop on an error that won't shrink was tried and
       broke runs through a jump, whose error is self-similar.
     - The Jacobian test now allows for the differences' own round-off (ε of the row over h), so
       a lit device checks clean, at a light dim enough to check its hole rows (1e19 cm⁻³s⁻¹; at
       1e22, 34 rows would pass a 10% error). A brighter device's rows need a larger step or an
       analytic check.
     - A contact's fluxes are still read from the end box's residuals, a small quantity as the
       difference of large ones on a short step; only a closed contact (every link blocked) now
       passes exactly nothing. Where some links are blocked, a blocked species' slot can hold a
       charge row or a law's row with the linked ions' fluxes in it, so the simple fix (skip it)
       broke a diffuse layer charged through a contact; the link's own law at the solution would
       be exact. With the closed contact fixed, blocking electrodes resolve Z down to 1 µHz, and
       `impedance()`'s "Z isn't resolved" warnings have no device in the tests that triggers them.
     - The lattice model's K at a full lattice cancels to zero (c − c²/c_max); carrying the vacancy
       fraction would keep it. No device effect found (a crowded double layer at 60 kT agrees with
       Kilic–Bazant–Ajdari to 1e-4).
   - From Fable round 3 (5 Nov 2026), still open:
     - `impedance()`: Z measured at a port with no floating terminal gets neither cuts nor the
       region-shift split, so the MOS capacitor's channel port is unresolved (warned) where its
       gate contact resolves to 1e-6. (A floating terminal's δV now carries its readings' error,
       and the floating responses are split too where a reading is unresolved: the Pt island
       behind a bath's 1 Ω·m², once 0.3% off at relError 5e-12, reads Z − R within 4e-10 of the
       held device, and behind 1 kΩ·m² within 2e-7 at relError 4e-6; a MOS gate behind 1e3–1e6
       Ω·m², read at the back contact, Re Z − R within 2e-7 of the held gate's 2869 at 10 nHz–1 mHz;
       Sol's fourth pass.)
     - `stuckReactions` now checks a bulk reaction node by node where it alone changes a
       participant that can't move; a port's reaction out of equilibrium both ways across its
       window, with an immobile surface species, is still checked only for one sign.
     - A strictly neutral (ε = 0) bipolar membrane in reverse bias past ~1.2 V fails cold, warm and
       from a converged transient's state, "lost 12 of its digits" at the CEM | water face, and the
       message's remedy (anchor the region) doesn't help; a 37 s transient and the resolved ε > 0
       model agree on the state (−6.495 A/m²). The neutral junction's co-ions must fall to e^{−45}.
     - The start fills a trap level half full: `trap().c0For()` gives each layer's equilibrium
       filling, which a pn junction's cold solve needs; the start could fill immobile states itself,
       node by node, from the carriers it lays out.
     - `advance()` fails at its first step right after a `set({ T, materials })` jump far in T
       (150 → 500 K at −5 V; 150 → 300 K at 0 V): the minority carriers carry over at e⁻⁶⁸ of the
       new equilibrium (e⁻⁶⁹ at −5 V), so their levels must rise ~68 thermal units within the step, and Newton's divergence
       guard stops the climb (a guard that let shrinking updates go on rescued only one case of
       five). The failure says so now, and jumps of 50 K, or a `solve()` first, get there.
     - Demo pages at a phone's width: the membrane page's three dot-panel captions overprint, the
       myelin level diagram's 40 node lines crowd it; the rde page's Koutecký–Levich axis goes
       negative at E° + 0.1 V; the redox page could show its no-iR separation beside the readout's.
   - Starts needlessly far from where the physics goes (a cold review of `src/start.js`): the
     gauge from the left; an insertion host's shift moving contact-held levels (a two-host
     battery 137 mV from both held contacts); a contact-fed carrier given a c0 (a resistor at rest
     0.2 V off both contacts, 17× the steps); a reaction with a neutral level-held participant
     passed over beside an electrode (0.68 V off). Their common shape: the start's gauge and
     levels should come from what holds them, not from the left. Done, Unreleased: the cold start
     finds its anchors first and runs outward (Neon, 25 Nov; test/start.test.js has each case).
     Still Known in its contract: a floating metal contact behind R or driven (it needs a
     face-rate evaluator), and a held port's capacitance through its window where ε > 0.
     (One more was found and fixed in 2026-10: a non-ideal solution beside an electrode skipped the
     balance an ideal one gets, so a resolved crowded double layer at −0.6 V failed every cold
     solve; it now starts balanced and converges cold.)
   - A capacitive electrode with adsorbates, at no current from an uncharged start 1.65 V from
     where its surface balances (Argon's law8): steady solve and transient both fail, and now
     say why and what to do (hold it at a voltage, solve, then let it float), which works.
   - Floating conductors in $`\eta`$ form. A floating metal is fixed by the mixed form, but the same
     cancellation awaits a floating mixed conductor or semiconductor region held only by face
     reactions or recombination, in steady state (in transients, storage anchors it): a fast
     species across many segments, with a mode only weakly held from outside. Candidates are
     a Grassmann–Taksar–Heyman-style elimination that carries leakage separately, or the mixed
     form for the fast species only. (A failed steady solve already says where it lost its digits.
     Newton's refined solves, which recover a MOS inversion layer's lost level, may cover it.)
     `npm run stress` found the same thing in a bipolar stack's floating base (a p⁺ base between
     light n layers, its holes held ~1e14 weaker than they move within it: 25 digits lost even
     at 10 mV), which refined solves now reach, and in a closed Fe³⁺/Fe²⁺ cell driven by a
     current near its limit, where Fe³⁺ falls 20 orders below Fe²⁺ (33 digits floated), now found
     by held solves instead. Past ~1e-22, a
     solve converged to the wrong level outright (a region behind face conductances 1e-24 of
     its own: the plain solves gave no update along its level at all, so nothing stalled). Such
     regions are now deflated: each one's balance summed over it, in which its own fluxes cancel
     exactly, is bordered like a conserved amount, once the plain solves converge with terminal
     currents that don't add up (and since 2 Nov, one fed only by its faces' reactions, and a
     floating metal: F5 below; since 7 Nov, one with bulk reactions, each node's rate summed).
     Not covered yet: a population held that weakly within a region, or one fed by a port. Measured (2 Nov): an islands round tried and dropped
     isn't the sign of a wrong steady state. It happened 19 times in the law sweep, every one on a
     device that agrees with its transient, none in the suite, and in the stress run only on
     semi 220 (below). Their currents were 1e-18 to 2e-17 A/m² from adding up (equilibrium's
     noise), against 1e-15 to 1e-9 on the floating bases that were wrong. So since 3 Nov a steady
     solution whose terminal currents miss Kirchhoff says so (since 4 Nov, by more than 1e-15
     A/m², 1e-6 of the largest, the floating terminals' gaps and 1e-12 of what the species carry:
     1.x's numerics.md, at 2f7691b); and since 5 Nov the round is also asked for by each island's own balance, and
     a piece the round couldn't sum out, left unbalanced, is warned of.
     Open: warned, not solved, a base whose end piece has a port (a collector contact carrying
     1 mA/m²: 0.135 V off). And a floating base with the species listed holes first, below
     300 K (the three-layer base at 250 K, −0.3 V: 0.246 V off, its currents 5.1e-14 and
     −6.3e-14 A/m², warned): its round walks the level down a thermal unit an update, as it
     should, and midway (the sixth update there) the factorised matrix's plain solve returns
     2e24 at a node of the emitter's minority holes between the cut and the junction, GMRES on
     it doesn't converge, and the round is dropped. The same device listed electrons first
     solves. It belongs with the listings item below. At 150 K (leaks 1e-42 mol/(m²·s)) a base
     at −0.4 V is left 0.16 V short (its round stops partway down; why isn't traced), and some
     end microvolts off;
     both warned. (Fixed 9 Nov: a base behind further layers, n/p⁺/n/n⁺, silent at 200 K and
     0.16 to 0.26 V off, and the three-layer base at 150 K, 0.1 V off under the imbalance's
     floor: the sum reaches through the layers between, a layer it passes isn't summed itself,
     each sum's row is its middle node's, and the imbalance is read against the cuts' fluxes;
     1.x's numerics.md (at 2f7691b). A survey of 360 such solves, ~/.cache/driftlet-claude/base4/survey.mjs, had
     61 silently off and has none.) (Fixed 7 Nov: a floating base whose
     piece has a bulk reaction, hunt A, GaAs at 250 K with band-to-band recombination, which
     converged silently at −4e-10 V where it's −0.1477: each node's rate is in the sum now, and
     a cut passes an end piece's reactions; 1.x's numerics.md (at 2f7691b). Not covered: separateRates takes face
     rates only, so a fast bulk reaction shared by two islands could leave the bordered system
     nearly singular, as F5's fast couple did; hunt A's base has two such islands, e⁻ and h⁺,
     sharing a slow one, and solves.)
   - Kinetic steady states finer than a fast couple's round-off. An electrode at open circuit
     with a fast couple (k0 = 1) and a slow one, fed through a slow transfer at a face (k0 1e-17),
     settles at a balance of ~1e-18 mol/(m²·s), which needs the fast couple's net rate to 1e-20
     of its gross. Steady solves converged silently to states 20–80 mV off (and different in
     each listing of the species), their terminal currents not adding up by ~3e-13 A/m², which
     is about the fast couple's round-off. Found by round 11's fuzzer (its F5). Since 1.1.1 (the
     contact and flat-stretch rows keep a level's low part) its two listings agree to round-off
     and its ledger closes to 4e-16, where they were 4 mV apart. But it isn't the steady state:
     advance() from the solution (0.274922 V) moves at once (the fast couple's rate falls from
     1e-18 to 1.6e-21 mol/(m²·s) within 1 ms), drifts ~20 mV a decade from 1e9 s, and settles by
     1e15 s at 0.195442 V, unmoved to 1e18 s; a cold advance() ends there too. Fixed (2 Nov):
     the Pt's electron balance and the B⁻ pool's, summed over their nodes to their rates alone,
     are pinned like islands', each rate in one sum only (1.x's numerics.md, at 2f7691b), and the solve lands on
     0.195442 V to 1e-9 in either listing, and driven at ±2e-16 or 1e-14 A/m² too. Not covered:
     a time step so long that storage falls below the same round-off (here dt ~1e20 s, from
     1e18) lands on the old state, islands being steady-only; and such a pool or metal fed by a
     bulk reaction or an electrode port. The law sweep's third family (108 such devices: fast and
     slow couples, the pool's transfer, I = 0, a set current or a resistance, either listing) had
     20 settling off before; all agree now (a terminal behind a resistance taking the sum's ∂/∂V).
     Seen on the way, a different case: the stress run's semi 220 (three GaAs layers, no
     recombination, its electrons degenerate past Boltzmann, warned) gave two currents by path at
     −0.2 V, −1.73e-13 A/m² warm and −3.17e-11 cold, unwarned. Fixed (3 Nov): it's a floating p⁺
     base whose holes leak through the n layers at ~4e-15 A/m², ~1e-24 of what they conduct at
     the junctions. An independent leak integral over each state's φ put the warm state's leaks
     in balance to 3e-7, while the cold one's base, at the emitter's level, drained 8.6e-13 A/m²,
     which was the gap between its terminal currents. Its islands round, summed at the faces,
     diverged. Summed out to the n layers' bottlenecks (1.x's numerics.md, at 2f7691b), it now lands on the warm
     answer from cold. The same round was cut off at its dozen updates while still converging,
     walking the base down a thermal unit at a time; those updates no longer count (test:
     test/newton.test.js, a floating base checked against its leaks' balance at four biases).
     Not covered: a base whose neighbour isn't the stretch's end piece. With a fourth layer
     (n/p⁺/n/n⁺) the island is still summed at that face, and cold solves at −0.4, −0.2, −0.1
     and 0.1 V miss Kirchhoff (−0.2 V: 3.29e-11 and −3.83e-11 A/m², where warm gives 1.96e-13);
     they were warned; since 9 Nov the sum reaches through the fourth layer, and they solve.
     Nor a neighbour that has a port. Nor a contact passing holes
     only (n/p⁺/n behind ohmic(0, ['h+'])): from cold at 0.3 V it put −1e-20 A/m² on that terminal
     and 4.25e-15 on the other (true: ±3.59e-15), and with the fourth layer cold solves at −0.2,
     −0.1, 0.1 and 0.3 V and warm ones at 0.1 and 0.3 V miss too, each confirmed by a transient to
     1e18 s. All warned (since 4 Nov: the warning had passed a sum on one terminal as round-off).
   - A decay's tail in a trace. `tol` is absolute, in thermal units, so a step of ΔV is followed
     only to about tol·V_T/ΔV of itself: a double layer stepped by 5 to 250 mV erred in its
     current by 3 to 8 × tol·V_T/ΔV of the peak, and at the default tol the 5 mV step's current
     changed sign past 5.4 RC (the Fable 5.2 docs review, 9 Nov 2026). The docs give a tol for a
     tail (e^−n·ΔV/(80 V_T), within 8% at all three). Candidate: an error control that also
     weighs each terminal's stored charge against what it has passed, so that a small signal
     isn't left to the user's tol (it would change every run's steps: measure the cost first).
     (Its charge, Σ I·dt 22% short there, is `trace.charge` since 9 Nov, exact.)
   - Steady solves that depend on the order species and reactions are listed in. Of random
     reacting devices (round 11's fuzzer: ions, complexations, couples on metals, I = 0 and
     resistive terminals, k0 log-uniform 1e-25 to 1e3), 1.3% of the cells and ~10% of those with
     electrode ports converge in one listing and not another, or to different states, and ~1%
     have a steady state (a long advance() settles to it) that solve() doesn't find. Four causes
     are gone: a pivot left at round-off without being exactly zero, affinity rows picked by
     listing (cells 1.8% before), conserved combinations eliminated in listing order (a trace
     species added to an abundant one, its amount lost to round-off; 1.1.1, from Argon's
     review), and a level's low part dropped at contacts and flat stretches (F5 above, 1.1.1). What's left: Newton paths that differ with the order of a
     block's unknowns (one path crawls or lands on a dead state, which the stuck-reaction warning
     flags); slow port reactions (warned, below); weakly held regions that lose all their digits;
     and devices with more than one steady state. A pair of port couples settled either near the
     fast one's equilibrium or far from it, its reactant at 1e-18 mol/m³, both passing every
     check; which state a solve finds then depends on its path, and advance() from the start
     finds one of them. In that pair, the second state is unstable: kicked by 10 mV and advanced
     with dtMax capped, it left for the first within 2e5 s. check() solves the device again with its
     species reversed, and fails where the two differ (on 2600 of the fuzzer's devices: every
     real disagreement, no false alarm).
   - A stability check after a steady solve: done, `device.stability()` (26 Nov, Neon's in four
     rounds of review). Shift-invert Arnoldi on the dynamic pencil −Jv = λMv, conserved amounts
     taken out by left null vectors of the assembled J, a bar from the left eigenvector, and a
     verdict that never says "stable" (docs/device.md). The two earlier tries failed for reasons
     the reviews found: a determinant's sign is noise in near-neutral directions, and kicks of
     states that weren't steady for the time-dependent equations grew as drift over kick.
     Open around it:
     - **A per-node storage check.** Every box's storage block (∂amount/∂μ, over the directions
       its constraints allow) must be positive in an honest local-equilibrium model. The diffuse
       layer's edge box fails it below its premise, and solution.js now checks that one
       (edgeStorage). Checked everywhere, it would catch modes too fast for any shift to reach,
       with no search.
     - **Branches with their stability:** done, `device.branch()` (27 Nov; Neon's idea and code,
       in seven rounds of review by the maintainer and six by Fable). Known gaps from the last
       review, none a wrong mark or a jump:
       - Two accepted points with a drive 5e-4 and 8e-4 off, on a Fermi–Dirac GaAs p⁺n⁺ diode at
         1.5e-14 A/m² (2 of 6,261 on such stacks). The acceptance check can read the interior cut
         and the far contact on the same side of the junction; checking the driven contact itself
         cancels there. A cut on the far side of the junction from the check would see it.
       - The drive tolerance's scale uses ∂I/∂V from the bordered Schur complement, which is noisy
         on heavily doped stacks (up to 1.8e7× too large on GaAs p⁺n⁺), and no test holds the
         drive tolerance: the consistent linear system is what keeps the points true there.
       - Where a trace stops honestly, or walks slowly, depends on `to` and the start on some
         semiconductor stacks (7 of 19 device-and-start rows).
       - Without marks, an S narrower than a step can still be stepped over (530 of 576 held-out
         membrane traces right; 103 of 144 at 1.2 × the critical resistance).
       - Refused at the start: an electrode whose couple has k0 ≤ 1e-9 m/s under current drive
         (the bordered system is singular). echem_34 swept down stops at 0.866 V, where round 1
         reached 0.705.
     - **`undecided` for semiconductors**: about half of it is the block elimination's accuracy at
       the lowest shift (backward error to 0.8 on extreme MOS doping), not the device.
     - **A mode's share of Z(ω)**: its residue is one product of (w, v) with the terminal's rows.
       It reads cleanly where a few modes dominate, not in a diffusion tail.
     - **A "kick the mode" control** in the Hodgkin–Huxley demo: add a little of the growing mode
       to the state and watch it grow, species by species.
   - Bulk reactions too slow to see. A face reaction that alone changes a combination now stands
     on its affinity in steady solves, at any k0; a bulk reaction can't, since a zero integral
     of its rate doesn't make it zero at every node. K⁺ + A⁻ = KA in a cell whose only reservoir
     is a K⁺ contact solves at kf = 1e-12 but fails at 1e-20 and at 1e-30 silently keeps the
     starting composition (K = 0.1 for 7.5), now with a warning that it isn't a steady state.
     Such a device is at equilibrium throughout (one reservoir drives nothing), which a steady
     solve could recognise and hold, every affinity zero node by node; but a field set up by
     other species' currents could drive a closed charged species round a reaction cycle, so
     the rule needs care. Electrode ports' reactions likewise (spread over a window).
   - Strictly neutral regions on very short steps, where storage dwarfs fluxes. (Round 11's GITT
     agent met it from the other side: two insertion hosts with a background charge, a current
     switched on, at tol ≤ 1e-7 the first step's error control shortens it below ~1e-7 s, where
     Newton no longer converges, and the run stops at t = 0; tol 3e-7 runs.) Interior nodes and
     the edges of neutral faces are solved in better-conditioned unknowns ($`\hat\phi'`$,
     $`\eta - z\hat\phi`$), but at a neutral face the two edge nodes still pass every species' flux
     through its own unknown, which carries storage-sized values, so round-off returns at ~1e-5
     thermal units on steps of ~1e-11 s with 3 M against 1 µM (a sharp junction between such
     solutions now starts, even at tol 1e-6; `npm run hard` keeps it so). The fix may be a
     supernode: each region still supplies its own edge block, and the interface code merges the two
     edge nodes and the face's unknowns into one larger block, so every quantity at the face couples
     to every other. Each species' two edge balances can then be summed, with the face fluxes
     cancelling exactly, into a row whose outside couplings reach only the nodes just beyond. The
     block at each face grows (about threefold) and so do its off-diagonal neighbours; the rest of
     the matrix is unchanged, and the layout stays block-tridiagonal. It may simplify the face code
     generally. Tried as merging alone (each face and its edge nodes factorised as one dense
     block, LU pivoting across all three): it made static pivoting unnecessary (GaAs stacks
     without recombination solved without it), but partial pivoting across the merged block
     picked pivots from other nodes' rows for a nearly empty carrier's column, and Newton diverged
     in most MOS capacitors (462 of 500 stress scenarios); it also hid where a weakly held region
     loses its digits from the conditioning warning. So the summed rows would need a structured
     elimination at the face, not generic pivoting.
   - Fewer Newton iterations where the benchmarks show many: the pn transient (about 1000
     factorisations for 100 ns) and large warm jumps. The pn transient's 295 steps are set by
     BDF2's error control (about 50 a decade over six decades), and almost every one takes three
     updates, 3.5e-3, 7e-6, 3e-11 thermal units, the third predicted by the quadratic estimate
     to within 10%. Stopping at the second saves a third of the factorisations, but leaves each
     step's equations solved only to ~3e-11, and conservation then drifts ~1e-11 a step (the
     tests hold it to 1e-12). A chord update with the second's factors (a residual and a
     back-substitution, no factorisation) would keep it exact, but saves little: assembly costs
     about twice a factorisation here (~100 µs against ~55 µs for the pn diode's 265 blocks of 3,
     and for n-Si | KCl's 315 of up to 5), so ~10% of a transient. Assembly is the larger cost.
   - A port's window reaching an end node whose φ its contact sets leaves that node's half box
     out (its capacitance and exchange), so a porous electrode against a bath has h/2 less
     electrode than drawn: an O(h/L) shortfall in its capacitance and impedance (1.25e-3 at 400
     cells, found by a porous-electrode agent). Including it means the contact supplying that
     box's counter-charge, and its current reading counting it.
2. **Porcelain, for one-shot demos.** An optional layer, the `driftlet/kit` subpath export
   (started, with the vacuum-level alignment helpers), still dependency-free, that writes plain
   specs, so users and LLM agents start from something
   correct. It never hides a physical choice: everything it produces is ordinary, inspectable
   spec data.
   - Done: `build({ library, stack })`, the device as drawn (contact, layers and faces, contact)
     into the plain definition; `ohmic()`, `bath()`, `layer()` with doping as donors and
     acceptors; reactions written as equations (`'Ag+ + e- = Ag(s)'`), with a label for a species
     on both sides of a face; half-reactions as plain data, and `level(sol, half)`, the redox
     level they imply (with `SHE`); `traces(sol)`, the level diagram as plot-ready data, and
     `driftlet/plot`'s `bandDiagram(sol)`, an SVG string; `live(def)` for sliders (merging
     changes made during a solve, warm starts, ramps from the last good state, Worker-backed);
     `describe(def)`, a readable summary with unit-slip and resolution warnings; a small data
     library with a source on every entry, checked against independent tables (13 aqueous
     ions, Si, Ge and GaAs, seven metals); an agent guide, [`llms.txt`](llms.txt), with templates
     and common mistakes, whose code (and a slider page, against a stub document) runs in the
     docs test. See [the kit](docs/kit.md) and [data](docs/data.md).
   - Built-in and open-circuit potentials in `describe()` (they need a solve).
   - Whether the stack form should replace `regions` and `interfaces` in the plain definition
     itself, once it has been used for a while.
   - Half-reactions as vacuum-alignment anchors.
   - Done: voltage-gated channels, Hodgkin–Huxley gates as unknowns of a membrane face (and of
     each node of a membrane port's window) scaling its permeabilities or conductances
     (`hodgkinHuxley()` in the kit), probes at a face, a port's `bath`; the
     [action-potential](demos/axon.html) (with Frankenhaeuser and Hodgkin's periaxonal space),
     [propagation](demos/propagation.html) and [myelin](demos/myelin.html) demos; validated
     against the space-clamped HH equations, the linearised ones (the excitable membrane's
     impedance), the cable equation (18.73 m/s) and a compartmental cable (saltatory
     conduction). Still to come: Markov-scheme channels (states with transitions, for channels
     that HH's independent gates can't describe), calcium (its channels, buffering, and the
     Ca²⁺-activated K⁺ channels behind bursting), and an extracellular space with its own
     resistance along the axon (two lines, ephaptic coupling between neighbouring axons).
     Devices with dozens of ports are slower per step than their grid suggests.
   - Electron transport and the protonmotive force: a mitochondrial or thylakoid membrane as a
     face, with V_H⁺ the quantity that couples the respiratory chain to ATP synthase.
   - From the corrosion agent's review:
     - Done: a cross-section that varies along x (`geometry`), spherical and cylindrical shells
       included. With electrode ports, that's the radial Evans drop, A = 2πr·h(r).
     - Done: rates at a hypothetical level, `polarization()`, for Evans diagrams.
     - Done: an electrode's surface (Langmuir coverages, reactions on bare metal), for passive
       films, and a capacitance through a port's window (a double layer, a gate along a channel),
       which carries a transient through a film's passivation, and a thin-film transistor in the
       saturation demo.
     - Done: a bath's SHE level against its terminal in `describe()`. An agent held the iron at
       V = 0 beside a bath referenced on Cl⁻ (NBS data), 1.37 V anodic, and lost time finding out
       why. Still to come: the same in failure messages, and each terminal against SHE in a
       solution.
     - Done: cheap mid-run parameter changes. `set()` of a reaction's k0 rebuilds the device
       (about 0.4 ms) but now goes on at the step size it had reached, where it used to restart
       from a tiny step (7× the steps in a cyclic voltammogram changing k0 every frame).
   - Done: sources as data (`pulse`, `square`, `triangle`, `ramp`, an `injector` port,
     `recombination` from a lifetime), probes in a transient's trace, `units` back out of SI.
   - Done: an initial profile as plain data, `c0` tabulated against x, so a transient starts
     from an already-injected or relaxing state without simulating how it got there (and
     without a back door around the conservation bookkeeping: it's the definition's start).
   - From the perovskite agent's review: the pieces every demo rebuilds.
     - **More checks.** `check()` covers each species' ledger, conservation and grid
       convergence; still to come are limits that need a device family's theory (V_oc against
       detailed balance, an ionic RC time), a transient's time step against the device's fast
       and slow time scales, and the second law's ledger (free energy in = dissipation ≥ 0, which
       the test suite checks) as a reported item.
     - Done: energy-up band diagrams in `driftlet/plot` (`energy: true`) for electrons and holes,
       with species voltages kept for what that picture can't show: ions, and equilibrium between
       species.
     - **Inputs in the source's vocabulary**: a trap level against a band edge (SRH takes n₁ as a
       concentration today), and `describe()` reporting derived quantities to check against intent
       (built-in voltage, n_i, band offsets, the equilibrium levels against vacuum).
     - **Frozen species** as a named switch (today D → 1e-40) for separating time scales.
     - **More curated devices** with a reference result, as `perovskiteCell()` has IonMonger's
       scans: a silicon solar cell (with silicon's absorption spectrum as data), an organic
       bilayer, an electrochemical cell, each where an independent code or measurement gives
       numbers to check against.
     - **Failure messages that prescribe the next step** (continuation, a smaller first step), as
       the lost-digits warning already does.
   - Done: worked examples: the Daniell cell's voltage ledger, and the electrode pages (Frumkin,
     potential steps, the rotating disk, Randles, corrosion, lithium plating, Chidsey's
     monolayer, hydrogen evolution), each checked against theory solved apart from the solver in
     the page's own script (test/demos.test.js). A ledger's division is specific to its
     device family, so it belongs in a worked example, not the library.

## 2.0

What a major version would clean up. Anything 1.x keeps only for compatibility goes here when it
is kept, so it isn't forgotten; when keeping something would take a contortion, the answer is a
2.0, not the contortion. With no known users yet (no issues, no dependents), a 2.0 is cheap: cut
one when this list is worth it.

- Refuse the 1.17 defaults that 1.18 still accepts on fields that mean nothing there: `V: 0` on a
  port that passes no current, and `fixedCharge`, `velocity` or `mixing` of 0 on a conductor.
- Frozen species as a named switch, replacing the D → 1e-40 idiom (additive in 1.x; 2.0 can refuse
  the idiom).
- With any rename: an optional `version` field in definitions, and errors that name the renames
  ("`foo` became `bar` in 2.0"), since agents copy old definitions long after the API moves on.
- **src: a state's modelKey and law versions** (decided in loose-ends-2): a library law counts in
  the key by its name and `version`, not its source (by source, the speed build's edit of the
  diffuse layer's charge law changed every such device's key, not one number); a law's values are
  its version's, held by test/law-versions.test.js (fingerprints on fixed probes against a table:
  values moved, version not, fails). A law without a version, a user's, counts by its source.
  Chosen over a key from each law's values on probes at compile: that would keep its promise only
  where the probes reach, at compile time on every model, and a 10-digit rounding near a boundary
  would make a state foreign after a refactor, at random; the guard reaches the same probes once, at
  commit, where a person decides. Open: the probes miss a branch they don't reach (say a backward
  form below a = −700), and sg-excess isn't reached by the guard's devices.
- **src: non-ideal statistics (Wave 2C), with a reason on file.** 1.x's Fe³⁺/Fe²⁺ thin-layer cell,
  now in src (test/electrode.test.js), holds Cl⁻ at 25 M in its double layer at the fold on the
  test's grid and 37 M at hmin/16 (6 M at rest: its zeroCharge sits far from its rest potential), in
  an ideal solution (the cell keeps ideal statistics; src's models haven't been tried on it): its fold (−108.12 A/m² on that grid;
  −87.33 A/m² at −1.1322 V in the continuum, by a collocation solve sharing no code or grid, which
  src reaches as hmin, hmax and the ratio refine together, while hmin alone stalls near −87.8, the
  coarse ratio's own limit; src and 1.26 alike grid by grid) is this model's, not water's. The fold
  is Fe²⁺'s transport across the anode's diffuse layer, which depletes it by e^{−2fφ2}: with every D
  ×1000 the resolved cell has none at −1.13 V. With the layer an equilibrium isotherm (ε = 0 water,
  `diffuse`) and its participants drawn across it (src/draw.js, 1.x's F7), the analytic cell folds
  where the continuum does, −87.32598 and −87.32603 A/m² on 66 and 124 nodes (the bulk's grid error),
  at −1.13216 V to 2e-8 (test/electrode-diffuse.test.js); without the draw it has no fold to −2.5 V.
  Its positive control: Frumkin's own fold at low salt near zero charge (2.74985e-5 A/m² at 20.12 mV,
  the draw's θ 4e-10), where the resolved twin agrees at second order. `solution().electrodes` reads
  each participant's θ and the draw's feedback on the layer (1e-6 V_T at the Fe fold).
- **src steady: a slow mode behind a barrier inside one stretch passes.** The slow-process
  identity (`slowGroups`) judges classes per stretch, and a stretch runs through any barrier. Two
  films with a middle layer where B and C sit at μ° + 60 RT, A held at both contacts, A ⇌ B and
  A ⇌ C slow (1e-18 s⁻¹) in film 1 and fast in film 3, B ⇌ C fast in both: film 1's B and C stay
  at the cold start's level, 0.156 to 1.6 RT from the steady state, and `solve` returns ok (16 of
  48 such cells at 60 RT, as on ad76201's steady.js); a start elsewhere gives a second "steady"
  state at the same controls. The fix is to split stretches at slow transfers (a stretch a pool of
  sub-stretches by the same union-find, the transfers as classes). Reproduction:
  test/solve.test.js, "a slow mode behind a barrier" (a todo test). Since the stop's second
  round (29 Nov) such a state is no longer silent: its finish was on plain rows beside an island,
  the refinement on island rows refuses, and the result says `unbounded` with no `errorBound`
  (11 of the 22 ok-and-wrong cells of the review's s4 family; the other 11 the refinement now
  answers right). It is still ok, not refused. Neither cold-start continuation reaches it (29
  Nov: the zeroCharge homotopy has no offset in a neutral cell, and the site start no two-state
  site). A ladder in the slow rate does, up to a point (cells at A ⇌ B, C = 1, 1e-1, …, warm
  Newton and bounded() from each to the next, against the network reference): every rung to 1e-16
  certified within 4e-12 RT or refused, and below it refused or ok with no bound; but the refusals (about half the
  rungs from 1e-9, the flux identity) flip with the state's last bits, its sources upstream of the
  barrier at ±6e-29 beside a 3.4e-28 mol/(m²·s) leak; and at 1e-17 and 1e-18 Newton from the true
  neighbour drifts 5e-5 to 6e-4 RT inside the rows' floors. So the state is beyond what the rows
  resolve, not only beyond the start: reaching it needs film 1's balance on island rows whose
  floors are its external channels' (the slow reactions and the barrier's leak), not its internal
  transport's 1e-10 mol/(m²·s); refusing it needs the split stretches above.
- **src drives: a held current at an ohmic contact of a blocking device.** The MOS capacitor held at
  I = 0 on its body (`drive(sf.mos(0.8), 'left', { I: 0 })` in test/drives.test.js, "the small
  ones"): the conserved amount is the semiconductor's charge with its contact's Gauss readback (a
  'bulk' φ), which telescopes to the gate's. The law is written the way a gate's is (steady.js
  lawsOf: the readback's displacement channels by their rates), but Newton's system came back
  singular at every exchange budget ("singular Schur complement", iteration 0, from the cold
  start), so it is refused by name. Likely the law's border row and the body's floating level
  need the island treatment; not looked into.
- **src steady: what `errorBound` can't see.** A level a factor that failed its probe misses
  where `islandsOf` finds no island, under a quadratic finish: no test of the correction sees it,
  only the identities. None seen in test or the review's families; a probe-failed, island-free
  finish (8 of test's solves) could be refined the same way at one factorization each.

- **src stability: the thyristor's leading mode at a held current, where the digits go** (loose-ends-2;
  the dissipation-fixes report's "J + σM losing 11–30 digits near σ = −2.4e4"). Not in J + σM: the
  interior LU loses 0.8 digits at every shift. The border is two island pins, the floating bases'
  majority levels (e⁻ in the n-base over nodes 87–140, h⁺ in the p-base over 136–226), and the
  11–13 "digits lost in the Schur complement" are the magnitude measure's: each base's net balance,
  2.8e-5 and 8.5e-4 against its internal terms' 5.3 and 8.0 (majority fluxes cancelling, 5.3 and 4.0
  digits), and the 2×2 coupling of the two bases' slow modes (−23723 and −38326 s⁻¹, the
  regenerative pair) cancelling ~2 more. A compensated recomputation of S moves its entries by ≤ 1.2e-11
  relative, so S is accurate; the measure counts cancellation, not error. What fails is acceptance
  near the pole: at δ = 1e-4 of the rate (a = 1) the pinned factor solves a generic right-hand side
  to a componentwise backward error of 2e-15 in one step, but its forward correction can't shrink
  along the mode (the point of a shift near a pole), so the probe calls it stalled (its own forcing,
  zero on the pin rows, at backward 0.22) and refuses it; the exchanges then promote n-base levels
  next to the island (largestW: eta@135:0, eta@131:0, …), which raises the measure to 30–67 digits at
  h = 6–18 and helps nothing. At 1e-3 the probe ends its budget at 3e-6; at 1e-2 it converges
  (6e-10), and at a = 0.9999999 that trial's inverse-iteration solve ended at 1.03e-11 against the
  1e-11 it needs, so the mode was dropped as an unsplit cluster (found again since inverse
  iteration's solves take the search's floor at the solution's scale, loose-ends-2's item 5; at
  a = 0.3 it is still dropped, every trial's factor refused). Probing in report mode instead
  doesn't rescue it: inverse iteration's own test (`enough`) refuses a stalled solve too. So the
  remedy is in stability's acceptance, not the factor: accept a near-pole solve whose rows pass and
  whose forward estimate fails only along the candidate's own direction (the residual after
  removing the mode's component), and don't exchange slots when the near-singular direction is
  already in the island pins. (A dense partial-pivoting LU of the same bound 884 × 884 system gets
  only 1e-4 componentwise, refined 6e-5: no reference there.) Scripts: loose-ends-2/x/thy-*.mjs on
  an instrumented copy (dbg/).

- **src stability: undecided where it should say stable.** Biased devices now decide by the
  dissipation certificate (docs/internals.md; the lit and dark cells, the flowing salt, the
  spherical cell, diodes and resistors to 1.5 V). Still undecided, each saying why: the thyristor
  near its folds, held at a current or a voltage (its dissipation form has a direction where the
  regenerative gain wins, and the contour can't separate its pencil from zero at DC; at 10 and 100
  A/m² the form is definite only to 1e-12 of its scale, under the 1e-8 margin), the spherical salt
  cell at 0.6 V (the form fails; `contour: true` decides it), and Auger alone in a closed p
  slab (0.1 s⁻¹ beside a 1e10 s⁻¹ relaxation: at detailed balance, but its slow mode is below what
  the forms and the search resolve, the search missing it outright). Next: the contour's leading
  matrix at infinity for a strictly neutral device (ε = 0), singular by its index (each neutral
  node's charge row is the charge combination of its balances' storage: the rank bound counts 142
  finite modes on the lit cell, which has 72), so `contour: true` refuses every ε = 0 device; and
  a metric better than the storage form's for regenerative devices. Refusals, never a wrong
  verdict.
- **src advance: its adaptive control on recombination.** The SRH slab's 2.3e-4 at rtol 1e-8 was
  the norm's scale, not the stiffness: each amount's error is measured against the amount, the
  minority population 1001 times the excess the closed form describes; and amountAtol (1e-30 mol/m²)
  is 3e-9 of a box's holes there. `errorScale: 'change'` (the error against the amount's change over
  the step) meets rtol on the excess down to its floor, 64·levelTol of the amount, which it now
  reports (diagnostics.changeFloor); the default stays the amount, as the cheaper norm. Still open:
  the high-injection Auger slab's 7076 steps, 1627 rejected, for its first picosecond (its dielectric
  relaxation ~1e-15 s).
- **src advance: what the held-current promise leaves open.** Each held current is now read from
  the state (the Shockley–Ramo reading, state-current.js), returned with its carried error, and a
  call whose estimate is over the promise reruns with steps that follow the current's e-fold time,
  or refuses by name (advance.js's head; 2.0/advance-current-design and -build). The reverse diode
  1e-10 s after its step, 7.4% off at rtol 1e-4 and silent before, is 0.017% off, the estimate 0.995
  of its error. What's left:
  - **A floating V's rerun redoes the whole call.** A held current's V is now held to the promise
    (voltageError against (rtol + atol)·V_T at the end and each landing; a rerun stepping as at a
    tighter rtol, then a refusal: the axon's upstroke, 7.2× → 1.8×, 2.0/milne-default). It costs 2.5–2.9×
    the first run's factorizations, all of it, where only the spike needed the tighter steps (the
    axon recorded over 15 ms reruns for its landing at 2.2 ms). A tolerance that follows the carried
    error's growth during the run would avoid the rerun; not built.
  - **A field floating between conductors has no Ramo weight beside a terminal that weighs.** The
    step's matrix at h = 0 now reads as rates the rows the trajectory solves as rates (a conductor's
    node that stores nothing, a terminal's row with a conductor's folded in, a closed charge cluster's
    continuity), so a conductor with three terminals (port-rest-fixtures wire(), the cold review's
    F5b), the lattice host (the Milne review's M5) and a three-electrode cell at a held current are
    read, each with its estimate (2.0/conductor-reading). A terminal that stores nothing has the
    weight zero, so the Fe cell needs no factorization at all, and Kirchhoff gives its held-V
    terminal's current exactly. Still unread: an electrolyte between two metals' faces (the Fe
    cell's) is a closed cluster whose continuity is the current through one metal less that through
    the other, a row coupling the device's two ends, outside the block-tridiagonal frame; it is left
    out, so where another terminal weighs (a bipolar electrode: a contact's own electrolyte, a metal,
    the floating one, a metal) the probe refuses the matrix and advance warns by name
    (advance.current-unestimated). Its continuity as a bordered law (the operator's laws, an
    auxiliary unknown in the border) would read it; not built.
  - **An error carried in from earlier calls refuses rather than repairs.** A rerun redoes this call
    only. A chain whose earlier calls ran uncapped can pass the promise in a later call, where only a
    rerun from the jump would help; the refusal says so. A rerun from the time the estimate first
    passed the promise would cost less than one from the call's start.
  - **The cap is one decaying mode's law.** It counts a current's e-folds only where the current moves
    as an exponential mode (its curvature index I·Ï/İ² over 0.5), so a zero crossing no longer stalls
    it (the cold review's F4), and a chain keeps it on. Under a swing it is still no derived control:
    the step-capping rerun (√(1/ratio) on every step) is the general move. The estimate, not the cap,
    carries the promise.
  - **Near a zero of a moving current the promise is on the timing:** the scale is
    rtol·max(|I|, |ΔI|) + currentAtol + currentResolution, ΔI the current's change over a step the
    control proposed, at its rate over the last one,
    so its value there is judged against rtol of a step's change, not of itself.
  - **The resolution is a first-order bound on rounding, measured, not proved:** Σ|μ_r|·ε·scale_r over
    the last step's rows. Readings of runs whose steps differ scatter within it on three devices (sd
    0.5–1.0 of its root-sum-square). It says where the promise stops: the reverse diode's late
    current, 2.07e-6 A/m², is resolved to 9.5e-8.

- **src branch and stability: the HH axon's Hopf on resolved grids.** Once the diffuse layers are
  resolved (0.05 nm cells and finer), stability's bar on the leading pair is 0.3–4.6 s⁻¹. That bar
  is the entries' rounding bound, which grows with the grid, against Re λ moving 20 s⁻¹ per
  µA/cm². Branch's marks near the Hopf are then undecided, and the trace reports a mismatch (ok
  false) instead of the Hopf (test/axon.test.js uses stability's crossing instead). The values
  agree with 1.26 to 1e-7, so the bar is far wider than the error. The contour count can't
  separate the resolved axon's pencil from zero at DC, so its rest is undecided there (certified
  stable on 20 nm cells, at contourBudget 16384).
- **src impedance: near a zero of Y, the readings' agreement refuses early.** Held at a voltage, a
  zero of Y is no singularity of the solve (Z = 1/Y has the pole, and Y is kept). But the check
  that every reading is one current allows ten times their round-off estimates (from the solve's
  last correction) plus 1e-2·currentTol of |I|, and both shrink with |Y| while the readings' spread
  doesn't: the HH axon on 20 nm cells at |Y| ≈ 1.6e-8 A/(V·m²) was refused at a spread of 1.1e-8
  of the current, inside the 1e-6 that ok promises (the cold HH review's hopfy-1.ndjson). Likely
  missing from the allowance: the residuals of the rows between two cuts, which pass at rtol
  1e-13 of their terms (a guess, not yet checked). A refusal, never a wrong Y.
- **src advance: Milne's estimate, the default.** `errorEstimate: 'milne'` (the default since
  2.0/milne-default; 'halves', step doubling, by name) estimates a BDF2 step's error against a
  predictor through the last three accepted samples, one Newton solve a step, its terminal check on
  the charge each terminal passed (advance.js, milneEstimate; 2.0/milne). On the fifteen devices it
  keeps the promise at rtol 1e-3, 1e-4 and 1e-6 (worst over four checkpoints 0.74, 0.75, 1.9; step
  doubling's 1.8, 1.4, 1.4) at 0.75×, 0.77× and 0.34× step doubling's factorizations in all (step
  doubling with its floors in its scale; 2.0/milne-default); bench's adaptive advances 0.69×, at
  2.5× the steps. Step doubling's own
  current check now counts its floors in its scale (the Fe CV at 1e-4: 342 → 37 rejections). Open:
  - **Past a fold at a held current the default runs on.** The Fe cell at −110 A/m²: step doubling's
    half step stalled at −97 V and advance said V diverges; Milne's one solve doesn't stall, and the
    call returns V's run-away to −163 V at 0.3 s (two rtols agree) with the grid's warning on the
    layers it no longer resolves. Not a wrong answer, but the named diagnosis comes only where the
    step underflows.
  - **Its hand-off from a start.** The fourth step after a cold start or jump, Milne's first, reads its
    predictor through the start's singular front (a diffusion front's √t: 286× to 2e5× its scale) and
    halves 5–9 times. A rejection scaled by the error's cube root would take one or two.
  - **Where it gives ground.** The MOS at 1e-3 (0.036 of its scale against 0.0061), the charged well at
    1e-6 (1.9 against 1.4), the forward diode's in-decay point at 1e-3 (1.3 against 0.4, its estimate
    1.02 of its error); a blocking salt cell's ramp takes 3.3× the steps at equal factorizations.
  - **The Milne review's fixes (2.0/milne-fixes).** Its gap is now taken in the stored amounts and
    passed through the step's factor, and read as 1.5× the step's local error, what a step commits at
    equal steps (it read 0.67 of it in a run, 0.39 after a halving, and through the unknowns' third
    derivative: on the Brusselator's cycle 3.2× step doubling's phase drift, now 1.1×). 1.17× and 1.14×
    the factorizations on the fifteen at 1e-3 and 1e-4, the CV +11% (its zero crossing 1.1× its scale,
    was 1.6×), the axon +2.6%. A call's end and breakpoints are reached by two even steps (a sliver's
    resolution had loosened the promise). An undeclared jump is now stepped across (its end the declared
    run's), where step doubling still underflows and names it. Open from it:
  - **What local error control doesn't cover.** A limit cycle's phase error grows as t (8.1e-5 of t at
    the default, as rtol); a growing mode near its unstable steady state can be stepped over at long
    steps. advance.js's head says so; advance.unstable-rest catches the second where the steps followed
    an oscillation into the state (three regular half periods). Not caught: a start at the steady state
    itself, a start so close that the steps outgrow the period within its first cycle (the Brusselator
    at b = 2.1, δ = 1e-6), a real growing mode (a saddle). A global estimate for the amounts (the carried
    error E, read only at terminals now) would see a cycle's drift, not a mode stepped over.
  - **The committed error's memory.** BDF2's committed error carries b/a of the last step's; read with
    it the controller chattered (the open base at 1e-4: 682 rejections against 2), so the estimate is
    memoryless: 0.79 of what a step commits after a halving, 0.78 while steps shrink ×0.8 a step. A
    controller that sizes the next step from c(h) = L(q)h³ + (b/a)c₋₁ would read 1.0 everywhere.
  - **The charge check's floor and its strictness (2.0/milne-cv5).** Its floor was the ledger's, every
    Gauss row's rounding unweighted (7e-15 mol/m² on the Fe CV's 176 rows): at tight rtol it set the
    steps, the error stopped falling with rtol, and the CV at 1e-5 was refused at its zero crossing. Now
    each row's rounding and residual weighted by the terminal's Ramo weight |λ| (by Gauss's law ~1 in a
    dielectric, ~0 across a neutral bath), its own terms and its supplies' Newton drift added: the CV
    passes in its first run at 1e-3, 1e-4 and 1e-5; bench's semiconductors 1.03–1.06×. Unmasked where the
    floor had hidden it: the charge check at κ·rtol is stricter than some currents need (M4's
    over-reading): the CV at 1e-5 takes 158,182 factorizations for 0.0005× its scale at the crossing, 0.024×
    at worst; the ε = 0 cells 1.5–2.2× at 1e-4.
    At rtol instead the CV's crossing came back 18–24× at every rtol: its promise there, rtol·|I| at 1e-3 of
    the peak, needs the κ. The zero crossing's timing scale, rtol·ΔI over the step the control proposes,
    shrinks as rtol^1.5 where the error shrinks as rtol; an rtol-consistent one would let the check run at
    rtol and take back the cost.
  - **The try at κ = 1 (2.0/kappa-carried, landed).** Each call is first stepped at rtol and kept where
    its carried error reads every current, floating V, potential and amount within 2× (abandoned at a
    landing over 2×, a state past 6× mid-call, or a rest after untimed turns that stability() finds
    unstable). The fifteen 0.51× and 0.48× the factorizations at 1e-3 and 1e-4, A1's ramped diode 0.35×,
    every device within its promise; the free junction 1.06×, the axon 1.04×, a current inside its decay
    1.1–1.3×, the Fe CV recorded every mV 0.62× (below). Open:
    - **A current's scale near its zero (2.0/crossing-scale, landed; the owner's decision).** rtol·max(|I|, Z),
      Z the passage's size (where the current heads for zero as a line, I·Ï/İ² < 1/2, the largest |I| since;
      through the zero for Z/|İ_z|), in place of rtol·ΔI over the proposed step, whose timing promise shrank
      as rtol^1.5 and set κ on the CV's crossing. The CV keeps its try: 6,390 factorizations against κ = √rtol's
      10,239, its crossing 0.04× of its scale (Z = 7.3 A/m²). A small current's zero after a large one (the Fe
      cell stepped 10 → 2 mV) is judged against its own passage, 1.8e-5 A/m², not the 3.2e-3 it decayed from.
      Open: Z rests on three readings' curvature, one step's worth; a current that heads for zero as a line and
      turns back short of it is judged against the passage's size while it heads there (the promise as
      written), and against rtol·|I| from the step it turns.
    - **The carried error after a kink in the drive.** The BE step after the CV's vertex carries its half
      steps' Richardson (1.11× the truth where the Taylor defect read 233×), and the first BDF2 step after it
      takes its defect's F̈ inside the step, from its halves' middle (speed-build, 4 Dec): the ferrocene
      triangle's return sweep, 667× its scale where the truth is 0.003×, reads 0.125× and runs no rerun (557
      steps, 7,089 with its two). The halves' Richardson for that step was measured and not taken: coarse and
      fine take the history's error by different maps, and it over-read a smooth decay 1.2–1.43×. Open: 0.125×
      against 0.003× is the residue of the relaxation in the rates BDF2 leaves (its damped mode's rate falls
      as 1/h, not with the mode).
    - **A (κ per row from the carried error) measured and not taken:** √rtol where a row's carried ratio
      passes 0.5, else 1: the fifteen 0.86× and 0.91×, the junction 1.00×, the CV and the axon still
      abandoned (its tightening near the crossing or on the upstroke comes after the error that misses).
    - **A per-step stop at 2×** made 7 false fallbacks on the fifteen at 1e-4 (a state passes 2× in the
      first steps after a jump and is forgotten: the MOS 2.78×, the 0.3 V diode 2.34×); 6× separates them
      from the junction's 15× and the axon's 3,838× with a margin of 2.2 on fifteen devices, no more.
    - Chains: a kept try carries its error, up to 2× its scale, into the next call (at κ = √rtol, ~0.2×);
      a chain whose flow accumulates could reach its 3× sooner. Not seen in the suite's chains; unmeasured.
  - **A current check on the readings (the review's M4).** Each held-voltage current checked on its
    reading's error under the filtered state error, in place of the charge it passed: on the ε = 0 NaCl
    cell at 1 MHz 694 factorizations where the charge's check takes 5,862 (error 0.095× its scale against
    0.0006×), the fifteen at 0.50× and 0.55× the factorizations; but the worst ratios rose to step
    doubling's (the reverse diode 1.7, the ε = 0 cell 1.6) and the Fe CV's zero crossing came back 5.8×
    its scale (its own estimate 2.8×, the call rerun, +47%), so not taken. Behind a small R the reading,
    (V_app − V)/R, needs a floor for the state's resolution (the steps collapsed to 1e-15 s without one).
- **src advance: a held current with gates at a tight stepTol.** The axon held at a current has
  its steps refused at stepTol ≤ 1e-12, Newton over 24 iterations on the m gate's row. It runs
  at the default. The harness's decay-vs-advance check is skipped there; held at a voltage it
  passes at 1e-13.

- **src: the diffuse isotherm's mesh condition at branch's points.** `conditions.js` refuses a
  state below the edge width its layer needs in solve, advance, stability and impedance. Branch's
  points are certified by steady's Newton, not solve, and aren't checked (stability's 'stable' at
  them is: detailed balance now decides only with the storage form convex, src/storage-inertia.js). Also not yet ported from
  1.x's layer: its crowded (lattice) form (its draw, Frumkin/Levich, and the layer beside a
  conductor's face are built).
- **src advance: small steps on a strictly neutral device.** A step shorter than about 1 ns on
  the ε = 0 salt cell (2:1 CaCl₂; at stepTol 1e-13 on 1:1 too) is refused, "singular Schur
  complement": as h → 0 the storage terms swamp the fluxes, and φ̂ + λ with η_i + z_iλ moves only
  the fluxes. It's the index-2 part the jump's projection now handles (its continuity row,
  docs/internals.md); the same row in the step equation, Σ z·(balance) less the stored charge,
  would lift it. Default steps run.
- **src: where 2.0 is slower than 1.x** (a list, begun from Stage 4's D2, 1 Dec 2026; times on one
  busy machine, so the counts are the measure).
  - **The HBT's cold solve** (test/hbt.test.js, grading 0, V_BE 1.1 V, V_CE 2 V): was 132 ramp
    stages, ~6–11 s, against 1.x's ~0.2 s. Found and fixed (loose-ends 3, item 5): each ramp step's
    Newton started from the last accepted point, the collector contact's held levels jumping by the
    step while the interior's didn't, and Newton's first correction of that exponential residual is
    e^Δ − 1, not Δ: the subcollector's electrons −10.219 RT for a true −2.418 at a 1/32 step (e^2.418
    − 1 = 10.219, to every printed digit; 2.349 at 1/64, 0.830 at 1/128), and the minority holes −92
    where they move by +2.42 (−3.1 at 1/64, +0.14 at 1/128); maxStep damped the whole step to 0.106 and
    the holes' corrections grew tenfold an iteration. Now from the line through the last two accepted
    points (and from the last point where that fails): 10 stages (3 failed), ~0.8 s, every grading;
    the final states within 5e-15 RT of the old route's. (Not the block solve's accuracy in a level at
    1e-23 mol/m³, which was the guess.)
  - **Many port terminals under the promise.** The myelinated axon (test/saltatory.test.js: 24 port
    terminals, the nodes', the myelin's and the stimulus) at rtol 1e-4 took 1,109 steps to 0.42 ms
    under the default promise, its largest 0.53 µs, where `promise: false` takes 210 steps to 30 ms;
    the test runs promise: false. Which terminal's current sets the steps isn't measured.
  - The saltatory test itself: 25 s on its 20 µm grid against 1.x's 11 s (D2's report; promise: false
    both times).
- **src advance: a relaxation's current checked per unit step costs rtol^(−3/4)** (loose-ends 3,
  items 2 and 3; for the κ-by-carried-error work). The charge check (milneEstimate's gap against
  h·κ·rtol·|I|) is a check of the current: with the gap c·h³·I/τ² it holds a decay's steps to z = h/τ ≈
  √(κ·rtol), κ = √rtol under 'global', so z ≈ rtol^(3/4). An ε = 0 capacitive Pt face after a 10 mV jump
  (test/surface-fixtures tethered(0.1) with C 1e-3, its surface removed; τ ≈ 2.4e-10 s), to 5τ: 704,
  3,726, 21,338, 121,528 accepted steps at rtol 1e-3 … 1e-6 (×5.3–5.7 a decade), at error 0.5625, the
  controller's no-change point; global 1e-5 lands 0.009 of its rtol·|I| off (over-kept ~100×), 'local'
  at 1e-6 3.0 of it. The 33 e-folds to currentAtol at 1e-6 need ~8e5 steps: the "stall" at ~R_s·C/10
  with 4000 attempts is that. 1.x's adsorbing port, BV driven cathodic (Stage 4 B5a's vs1x.mjs `cath`):
  398, 2,211, 12,397, 69,482 steps to 1e-4 s at rtol 1e-3 … 1e-6, so ~4e5 at 1e-7, past maxAttempts;
  its MHC twin 22 … 3,168, at the same z (1.25e-3 against BV's 1.36e-3 at 1e-4): BV's current falls
  through 2.9 e-folds in 1e-4 s (τ 3.5e-5 s), MHC's through 0.13 (τ 7.7e-4 s). Nothing ε = 0's, the
  face's or BV's: any held-voltage relaxation whose current is held to rtol ≤ 1e-6. With the try at
  κ = 1 (d50f2ba) the BV port is kept at κ = 1 (225 and 704 steps at rtol 1e-4 and 1e-5; 6,975 at 1e-7
  and 69,483 at 1e-9, ok, its rate 3.203142845e-3 and 3.203143083e-3): fixed there. The RC face isn't:
  its try reads the current at 5τ 2.79× (rtol 1e-4) and 2.80× (1e-5) its scale, over the try's 2, and
  the call steps at κ = √rtol as before (its relative error does accumulate over the e-folds, z³/3 a
  step), where it over-keeps ~100× (0.009 of rtol·|I| at 1e-5): a κ between, sized by the e-folds the
  current travels, is the open lever.
- **src steady: a rounding floor at equilibrium and Kirchhoff** (loose-ends 3, item 1). A correction at
  its rows' rounding floor is now taken on Newton's last iteration, unbounded (steady.js floorStall);
  never earlier, because Kirchhoff, judged at an equilibrium whose currents are themselves rounding
  (±1e-18 … 1e-22 A/m²), refuses such a state by chance: its tolerance, kirchhoffTol of the currents
  plus what the last correction moves the supplies by, misses the face's own noise (the correction is
  in the surface levels; no supply channel reads them). Two tethered couples at 1e-13 bare, 0 V:
  refused by Kirchhoff when taken at the floor 180 iterations early, passed at the last. And 1e-14
  bare at 0.1 V still stalls its ramp (now named by Kirchhoff). The well-conditioned fix is the law's:
  a lattice's laws written on the bare sites' amount Γθ₀ (read from the levels to full precision, as the
  readout's bare is) for one couple, not on the couples' amounts alone, whose sum near Γ is where the
  common mode's digits go (u/b: 0.05 RT at 2e-15).
- **src start: 1.x's fuzzer cell without its slow couple** (loose-ends 3, item 4). The cell solves now
  (start.js 3a, steady.js neutralStart, the solve's budget ladder), but with its solids and without AG⁴⁺
  + 3e⁻ = A⁺ Newton still stalls at AG⁴⁺'s level (θ 1, iteration 41), G's inventory (151 mol/m³ of G³⁺
  seeded, all of it N at equilibrium) conserved and redistributed through two fast couples while φ̂
  moves by ~20 RT; and advance's null start, its rest now solved, doesn't project c0 (G³⁺ 151, AG⁴⁺ 0.35
  against ~1e-24 and 1e-20 at rest): "Newton exceeded 24 iterations at AG⁴⁺'s level". Not 1.x's test cell.
- **src advance: a gate's window in the step's continuity form** (loose-ends 3, item 7). The reading
  now joins a current-held gate's plate rows into one cluster (clusters.js joins), so a floating gate
  over half a strictly neutral region is read; the step's own continuity form and the jump's
  projection don't (their clusters still opened by the plate), so the step matrix goes singular below
  the cluster's charging time: the gate held at 1e-3 A/m² refuses at rtol 1e-7, "step size underflows
  at t=3.9e-10 … singular Schur complement" (as before the reading's change). Its join in the step's
  form would lift it, with the step's own rule for when continuity replaces Gauss (h·g < 1e-4·a·C).
- **src advance: two kicked-state stress cases.** The slow GaAs mode's hole cut exposed a
  poorly resolved linear correction. A failed cut now takes the fixed step's island retry,
  which sums the balance before it reaches the factor. The lit silicon mode reached Newton's
  iteration cap with every row passing. Retrying with stable changes of ordinary Gauss rows
  from the step's starting residual lets Newton reach its requested correction tolerance.
  Both decay checks run and compare with their eigenmodes.
- **src advance: its cut check at a slow adsorbate.** With an adsorbate's exchange at k = 1e-3
  mol/(m²·s) the consistency harness's advance is refused at its cut check, a gap of 1.38e-23
  against a tolerance of 1.2e-23. The tolerance is scaled by flux, and Newton's rows by amount
  (test/adsorbates.test.js runs at k = 1e3). An insertion host with its collector blocking Li
  meets it too: the harness's decay is refused at the insertion window's node at t ≈ 2e3 s, its
  tail slow. Its Y(0) is exactly 0, which impedance refuses as unresolved (the test's harness uses
  the transmissive slab).
- **src faces: three limits from the 2B faces review.** (1) zeroCharge against a reference takes
  only a couple of dissolved species (definition.js zeroChargeOf): not SHE (a gas), Ag/AgCl or
  calomel (a solid), and no liquid-junction term; a fixed-activity participant would open them.
  (2) An ε = 0 bulk in frequency: its own displacement is left out, so the analytic cell's
  admittance is 0.7% off the resolved one's at 1e6 rad/s, 9% at 1e7 and 68% at 1e8 (10 mol/m³ NaCl).
  `solution().neutralBulk` reports the onset κ/ε (1.1e8 rad/s there); impedance itself still
  answers above it without a word. (3) The adsorption rate, r = k·(c_OHP/c_ref)·(1 − θ)·(1 − e^{−a}),
  puts all of the inner gap's drop and g·θ on desorption: a transfer (symmetry) coefficient of 0.
  It is thermodynamically sound, but most would write r = k·(c/c_ref)^{1−β}…·(e^{βa} − e^{−(1−β)a}) with a
  symmetry factor β, as Butler–Volmer does. test/fixtures/relax.py takes the same form, so the
  kinetics test checks the code, not the choice.
- **src statistics: what 1.x has that 2.0 doesn't yet.** Custom statistics (a function isn't
  data), 1.x's insertion pair (2.0's host holds neutral Li⁰ instead), and phase separation
  (Cahn–Hilliard: a non-convex Redlich–Kister is refused). Also not yet: Debye–Hückel's
  warnings beyond its range (|ln γ| or κa past 1, warned of since 30 Nov): an ion left out of κ's
  sum (stated ideal; a second Debye–Hückel model in a material is refused since 4 Dec), a model on ε > 0 (1.x's: its single-ion split resolved), a reference-less bath's voltage. Not
  planned: a bound on a resolved layer's unipolarity (the Neon review's §5.2; measured against the
  one-loop self-energy in the layer's own profile, the local law is within 11% through Gouy–Chapman
  layers, and a wall's own screening and images, larger, are outside every statistics model:
  conditions.js); and statistics in a face's diffuse layer (an analytic layer
  beside ions under a model is refused at compile by name: Gouy–Chapman's isotherm is of ideal ions,
  and its charge would generalise as q² = 2εRT·ΔP over the model's pressure, but its excesses Γ_i
  have no closed form).
- **src statistics: a 3e-5 between two routes to a diode's current.** The degenerate n⁺p diode of
  test/statistics.test.js against its independent BVP (test/fixtures/diode_fd.py) differs by a
  steady 2.4e-5 to 4.7e-5. Both routes converge far below that (grids, tolerances), and it is the
  same non-degenerate, with recombination a hundredth, and with the junction half as wide. It is
  held at 1e-4 and not yet attributed. Also, the BVP stops at 0.3 V (solve_bvp's mesh).
- **The band data's sources.** Silicon's N_c, N_v and E_g are now Green, J. Appl. Phys. 67, 2944
  (1990), opened, with his temperature laws (n_i(300 K) = 1.07e10 cm⁻³; src/data.js). Not yet
  opened: the later n_i's, Sproul and Green 1991 (1.00e10) and Altermatt et al. 2003 (9.65e9, known
  through PVEducation), and Sze for silicon's ε, χ and mobilities, and for Ge and GaAs.
- **src hosts: a battery modeller's notes (the ports review).** A host's insertion was
  Butler–Volmer in activities, its exchange current a_Li^α = (θ/(1 − θ))^α·e^{αgθ}, growing without
  bound as the host fills (870× the excluded-site form at θ = 0.999, the Neon review's §5.3). Its
  transition state now takes a site (src/host.js vacant, 1 Dec): F·k0·θ^α(1 − θ)^{1−α}·e^{αgθ}, Bazant's
  excluded-site kinetics and DFN's c_s^α(c_max − c_s)^α at α = ½ (both from memory), vanishing at
  both ends. Both forms are thermodynamically consistent (a positive factor); only the kinetics
  differ, and a lattice-gas insertion needs its vacancy. Not built: a transition state that feels a
  share of the interaction g of its own (here g enters Butler–Volmer's α split of the affinity, the
  vacancy alone the transition state's). The port's voltage
  against the collector is +μ_Li/F, the opposite sign to an OCV against Li/Li⁺ (docs/internals.md
  "Insertion hosts on the slice" says how to read it).
- **src hosts: more of them.** Built: one inserted neutral species on a Frumkin lattice, met
  through a port's reaction (test/host.test.js), on Frumkin's isotherm or a measured OCV table,
  `ocv: { x, E, muRef, z }` (src/ocv.js, 1.x's interpolant and its exact monotonicity check: a Frumkin
  table is the Frumkin host to 1e-10, 1.x's compositions on one table to 1e-13; test/ocv.test.js).
  Not yet: several inserted species sharing sites, g ≤ −4 or a table's plateau (two phases), a host's face toward an electrolyte region
  (Donnan or Butler–Volmer with the host's species on its plane), and a host's carrier with its
  own statistics (a semiconducting host).
- **src ports: the rest of 1.x's.** Built: the capacitance and Butler–Volmer through a window
  (test/ports.test.js); levels held, conductances and exchanges per volume, a bath (test/
  port-links.test.js); an electrode's surface, Langmuir with 1.x's site kinetics (port-surface.test.js);
  gated membrane ports, cable theory out of them (cable.test.js); a wire on a conductor, a floating
  electrode (wire.test.js). docs/internals.md "A port's links, gates, surface and wire". Not yet:
  `area` as a profile; a bath under non-ideal statistics or a graded region; links into an insertion
  host; a point window holding one node's level (1.x's `to === from`; a window of no width is refused
  here, as it is for an electrode); reactions in an ε > 0 region (1.x refused them too); a reaction's
  outside participants beyond its terminal species. Limits found: a surface whose sites no reaction
  fills or frees solves to θ₀ ~ ε/stepTol ≈ 2e-8 only (its law's amounts hold θ₀ in their last
  digits; advance steps it lower; a reformulation conserving the bare sites themselves would lift
  it); a held-current step onto a near-saturated surface with no capacitance beside it is refused at
  its projection (with the double layer it steps); the consistency harness's decay check can't
  separate a window's per-node surface modes (degenerate to 1e-4) or resolve a kick of 1e-7 RT on a
  surface at θ₀ ~ 1e-6, so its tests run on one node, a tenth bare. A held level at a current in an
  ε > 0 region steps as slowly as a contact's does there (the dielectric time, ~1e-10 s: a contact's
  advance there ran out of steps at 4.5e-7 s, a port's refused at 1e-10 s), so the held-current
  tests are strictly neutral.
- **src transport and geometry: what's built and what isn't.** Built (Wave 2C, second step): a
  cross-section A(x) (test/geometry.test.js), a region's flow and eddy mixing (test/flow.test.js)
  and light as a declared source with the second law's ledger (test/light.test.js). Not yet: flow
  through a cross-section (1.x refused it too), flow, mixing and light under a statistics model
  (crowded mixing's K̄, 1.x's `_mixCrowded`), a profile for `velocity` or `mixing`, light through
  several materials as one source (one entry per material, as 1.x's kit). A c0 profile is
  built now (a table or a function of x), with the pulse test beside the front. Seen along the way
  and since settled: an ε = 0 cell's jump refused as a "singular Schur complement" (a fixed charge
  counted as freeing its cluster, fixed); a diffusion front's 1e5 steps at rtol 1e-7 (the global
  control's order, stated in advance.js); a sphere's uptake from c0 = 1e-12 (the cold start now puts
  a seeded neutral store at its seed); biased devices 'undecided' (the dissipation certificate,
  above).
- **src Maxwell–Stefan: what's built and what isn't.** Built: a concentrated mixture's coupled
  transport under ideal statistics with every species moving, the volume-averaged velocity solved per
  segment from the closure (a gas's fixed total or a liquid's partial molar volumes) and the region's
  ends, a sealed region's compression (a gas's pressure), and a binary electrolyte's t⁰₊, κ and
  thermodynamic factor as readouts (test/stefan.test.js, stefan-frame.test.js). The diffusion is in
  the volume frame for a liquid too: the ideal stores under a closure are Flory–Huggins athermal
  mixing, each potential its level plus v̄_i·λ̂, λ̂ = p̂ − c_T the closure's pressure; the matrix's frame
  (Newman's, the solvent's potential from Gibbs–Duhem) was a different thermodynamics from the
  solvent's own store and booked the gap as flow work at v = 0 (the Neon review, 1 Dec). A liquid of
  two species or more taking room carries λ̂ in its levels (λ̃ at each node, its row uniform mechanical
  pressure; the region's p̃ a border unknown where an end is open): what a bath, an electrode, a port
  or a face holds is the full potential, Li | salt | Li's R0 friction's alone (its review, 1 Dec;
  before, 1.2% high at 1 M, 25% low at 4 M with a large cation), and two reservoirs at two pressures
  are refused by name. Where one species alone takes room (a solvent, every solute of v̄ 0) it carries
  λ̂ too: water at a port beside a 100 | 1000 mol/m³ salt gradient moves van 't Hoff's −3.07557e-9
  mol/(m²·s) (0 on every tree before, then refused by name), across a face into a gel, and in a
  reaction at a contact's pressure. Its balance, fed by the velocity alone, takes the velocity's
  resolution as its floor (row-floor.js). An end holding every species that takes room is open to the
  volume, whatever of v̄ 0 it blocks (before, layout refused it unnamed). **2.x, refused by name for
  2.0.0:** a liquid of two species or more taking room with ε > 0, and a lone solvent under ε > 0 held,
  passed or reacted short of an open end (the Maxwell stress in a charged layer's pressure:
  electrostriction, a piece of its own); a liquid open at both ends with a species one end doesn't hold
  (its pressure there can't be computed before the solve). With ions held at both ends a reservoir's
  composition is computed before the solve (φ̂ by its neutrality, epsr 0), so two at one pressure are
  accepted and two at two refused by name; the kit's bath() writes a composition (checked to fill the
  volume) at the ambient pressure, its solvent's pure liquid's p̂ = 1/v̄_S (the solvent the one neutral
  species taking room, or named: closure.solvent), so two baths of one liquid are at one and a molar
  level by hand agrees in the dilute limit. Not built: a sealed liquid's osmotic pressure (a region with
  no open end sits at the ambient pressure, ε keeping its volume, and refuses what makes or takes
  volume). Not yet: Newman's ideal-dilute electrolyte (thermodynamic factor 1 with
  the ions taking room: the solvent's store from Gibbs–Duhem, one salt only); a pressure readout (p̃ is
  an unknown, not read out). Not yet: a device in
  the mass frame (its law is built; each box's mass is then conserved, a per-node combination with
  non-integer weights that facts.js's integer conserved combinations can't find); viscous drag (v
  between two open ends is 0, a volume source there refused); a moving boundary (a liquid region with
  no open end whose volume would change: warned, and a port or reaction making volume there refused);
  a pressure difference driving flow (two reservoirs at two pressures, Darcy; Đ ∝ 1/p for a gas); a face
  passing every species of a mixture (two closures on one composition); Maxwell–Stefan under a
  statistics model (its K in place of C in the friction, the thermodynamic factor in the drive), with
  a flow, eddy mixing or a grade. A held current past the limiting current is refused as "the drive
  ramp stalled … overflows", not by name.
- **src faces: more of the inner plane.** Not built: an adsorbate's charge split over two planes
  (partial charge transfer), several adsorbates on one plane (a shared bare fraction), Frumkin's
  g ≤ −4 (a two-phase coverage), and an inner plane on a conductor's own side (a metal's
  surface states). Built: an inner plane on a conductor face's electrolyte side, with zeroCharge
  against a reference solved at zero charge and the pzc's shift as Esin–Markov's integral
  (test/electrode-inner.test.js).

- **src groundwork for the Stage 3 facade (30 Nov), done:** a material's data carry their `T` and a
  device at another is refused by name (semiconductor() stamps it; 300 K silicon at 350 K had n_i²
  2.67× low); newton from no state is a reason; a driven species channel that makes net charge is
  refused at compile; every refusal, warning and throw names the definition's regions, faces,
  species and terminals (src/names.js; `node tools/refusals.js` scans the suite's for a raw key);
  one `warnings` channel, `{ code, message, where }`, on every verb; solution() reads c, V, Vstd,
  each terminal's supply by species and bulk and face reaction rates; advance's `record` lands a
  trace inside one call (the Fe CV every millivolt in 1,708 steps, not 40,598). Still to come for
  the facade (api-draft §6): light as a control; fixed participants (since built, below);
  `until`; the extension API's handles and compile-time probes, and a mirror probe;
  the bath's 1.x guards; a port's reaction rates as a readout.
- **Fixed participants in src (1 Dec, Stage 4's B2), done:** 1.x's `fixed: { name: μ }` (a solid, the
  solvent, a gas at a set pressure, ATP) in bulk mass action, at a conductor's face, at a port and in
  a zero charge's reference couple (`vs: { equation, fixed, at }`, Ag|AgCl): activity 1 in the
  prefactor, its share of the affinity the constant −Σν·μ/RT, booked by the second law's ledger as
  the reservoir's work (test/fixed-participants.test.js, against closed forms and, where 1.x builds
  the device, 1.x to 3e-15). Not yet: MHC (B5a's); a non-conductor's face since built (B3, above). Found on the way:
  1.x's fuzzer cell of G³⁺/AG⁴⁺/N (test/steady.test.js, 'the equilibria of reactions take the same
  rows') doesn't solve in src, with its solids or without them (Newton stalls; the cold start
  doesn't project): a steady case to chase, not a fixed participant's.
- **Reactions at a face beside no conductor in src (1 Dec, Stage 4's B3), done:** 1.x's #33 and
  #34 at a pinned or a capacitive face: each participant on its side, a species on both sides
  labelled `'Li+(left)'`, by its region's name or its material's (labels at a conductor's face too);
  fixed participants (ATP); Butler–Volmer read at each side's plane (beside an analytic diffuse
  layer, at the layer's plane, undrawn, as the face's permeability links are: a pump's or a
  transfer's draw across the layer is left out); interface SRH `{ vn, vp, n1 }` at a pinned face, p₁
  = n·p·e^{−a}/n₁ from both sides' μ°, c_ref and the dipole, Fermi–Dirac through srhStat
  (test/face-reactions.test.js: 1.x's exciton, ion-transfer, face-SRH and pump tests against their
  closed forms; 1.x on the same definitions to ~1e-15). Saturating kinetics as a reversible
  two-state law, `saturating: { vmax, K, vmaxReverse }` (Haldane's; at a face, a membrane, an
  electrode's face with its layer resolved and a port: test/saturating.test.js), 1.x's one-sided
  `vmax`/`K` refused by name (unbounded on reverse drive, its K independent sites'). Not yet (2.x):
  a two-state law drawn across an analytic layer, or on a face's or a port's sites.
  Not yet: **2.x**, SRH at a capacitive face (its p₁ would follow the drop: a law input, not a
  constant), and a face reaction drawn across a diffuse layer beside no conductor.
- **A conductor face's surface species in src (1 Dec, Stage 4's B5b), done:** 1.x's #37, a port's
  Langmuir surface on a metal's face: levels of the face's own, Butler–Volmer and Marcus–Hush–Chidsey
  read at θ/θ₀ with θ₀^(m+R), `bare`, chemical steps on the sites (Volmer–Tafel, A = A(ads)), drawn
  across an analytic layer with θ₀ inside the draw (draw.js `drawnOnSites`); readouts `theta`, `bare`,
  `made.surface`; carried by name (test/surface.test.js: 1.x's tethered couple, Chidsey's relaxation,
  Laviron's voltammogram and impedance, the electrosorption isotherm, the round-17 cold start, against
  closed forms and 1.x on the same devices, fixtures/surface-1x.json). Found on the way: the lattice
  store's capacitance cancelled to 0 past a bare fraction of 1e-16 (1e-3 off at 1e-13), fixed
  (`statistics@2`); the drawn laws' root cancelled near equilibrium (r̄_f·F_f − r̄_b·F_b: at a = 1e-18
  MHC's came back half the undrawn rate, and branch refused a drawn MHC couple's start at rest,
  "Kirchhoff fails" on 7e-22 A/m²), now written about the undrawn rate (`butler-volmer-drawn@2`,
  `marcus-drawn@2`); and advance after a jump at an ε = 0 capacitive metal face at rtol ≤ 1e-6 stalls at
  steps of ~1e-14 s near t ≈ R_s·C/10, with or without a surface or reaction (the acid cell of
  test/surface-fixtures.js with its surface removed, 4,000 steps to t = 3.9e-11 s at rtol 1e-6): the
  default rtol passes. Not chased.
- **Carry, regrid and edit in src (30 Nov), done:** src/carry.js, set() as three verbs. A drive's
  kind (V, I, V behind R) is a control of the call, compiled once per variant and carried with the
  state, and a terminal the call doesn't name keeps the state's drive in every verb (a V state
  switched to I at its own current solves back to itself); regrid(grid) and edit('/'-path patch)
  give new devices, and carry(state) maps a state by meaning, each closed amount kept to rounding,
  an open stretch's levels kept, then the step's projection; what it would have to invent or destroy
  (a species, region or port added or removed) is refused by name; a state of another device is
  refused by every verb and solution(), and the key counts functions by their source (docs/internals.md,
  "Carry, regrid and edit"). Not yet: light as a control; a port or a region added with a stated
  start (carry refuses both); carry by an explicit map for a renamed region.

- **The Donnan face (1 Dec), done on src:** a face with no plane (k = 0: no charge on it, no
  displacement through it, φ free across it, each side's set by its own charge; `phi: 'uncharged'`, or
  `planes: []`), the default between two strictly neutral sides and beside a φ-free one, as 1.x's; and
  a bath of its own material at a contact (`bath.material`: a solution outside an ion exchanger, its
  levels set at the end node through a Donnan step). 1.x's Donnan tests ported (test/donnan.test.js:
  the jump at ε = 0 and ε > 0 to 1e-9, Teorell–Meyer–Sievers to 1e-6, the floating gate), and a
  voltage jump across a strictly neutral Donnan face against Ohm's law at t = 0⁺ (the shared ties sum
  the two edges' balance rows, so their charge is one cluster's: src/clusters.js). Found on the way:
  a bath at a graded end read the material's μ°, not the grade's there (fixed). Under multiplier
  ties (`ties: 'multipliers'` or `'grouped'`), a strictly neutral Donnan face linking two ions is
  refused by name: two level ties fix its one free jump once the amounts are kept (a singular jump).
  Rate links across it (5 Dec, neuro-src2): a conductance or a permeability, GHK's flux through the
  free jump, each side's φ its own (Frankenhaeuser–Hodgkin's periaxonal space, axon.html's 30 nm
  space): with no tie across the face each strictly neutral edge is its own closed cluster and the
  jump the zero-current one; beside an equilibrium link, the tied species' partition of the amounts
  at each instant (test/donnan.test.js: GHK's flux and potential to 1e-10, the chord-conductance
  potential, a sealed space's two-compartment relaxation to 2e-5 of its step, Gibbs–Donnan by four
  link mixes to 1e-12 with each one's jump at t = 0⁺). Not yet (**2.x**): a reaction across a Donnan
  face, and a face between two conductors (a metal's bare face, 'uncharged', landed 4 Dec), each
  refused by name (docs/migration.md's rows).

- **The perovskite cell (6 Dec, Stage 4's C6), done on src:** the kit's `perovskiteCell`,
  `PEROVSKITE_SCANS` and `hysteresis` (src/perovskite.js), and demos/perovskite.html on 2.0, the last
  page. The cell is 1.x's to the parameter (steady currents within 3e-9 of 1.x's from 0 to 1.2 V), its
  `V` a number (a scan is a call's control). `hysteresis` reads a 2.0 trace (current into the device,
  the cell's voltage against the other terminal), names each sweep by its direction (1.x called the
  sweep before the turn `rev`, wrong for a forward-first scan) and refuses a sweep with no power where
  a lit cell has it (a gathered trace's current taken with the wrong sign). test/perovskite.test.js
  reads every parameter back against IonMonger's parameters_template.m (a loop can't see some: n₁ at
  the TiO₂ face moved by 7e5 leaves every scan within its bounds, since the face's electrons swamp it)
  and holds all 14 of IonMonger's scans, under the promise, within 6e-4 in the index, 1 mV in V_oc and
  0.5 mV along the loop (measured 2.9e-4, 0.66 mV, 0.31 mV). Not yet: speed. A loop is 4–5× 1.x's
  (~800 accepted steps at ~1.8 ms against 1.x's ~520 at ~0.6 ms, promise: false at rtol 1e-3; 2.9–3.1 s
  under the promise), so the page's index plot fills about 4× slower; the speed piece's. The page's
  frozen vacancies are still the D → 1e-40 idiom (above: a named switch).
- **The facade (30 Nov), done on src:** `compile(def)` → an immutable device, six verbs and regrid,
  edit, carry, one envelope (src/api.js, src/api-definition.js, src/kit.js, src/index.js;
  docs/internals.md, "The public API on the slice"): `from` as a value (undefined refused), failed
  readouts throwing their reason, unknown keys and options refused by name with 1.x's renames, the
  2.0 definition (T required, named regions, keyed faces, ports and light, `capacitance`,
  `'uncharged'`, a bath by its reference with 1.x's guards, `gating` on the face), the kit's pieces,
  1.x's entry points as stubs naming their 2.0 form, and the three worked examples as tests. Not
  yet: light as a control; `until` and `record: 'steps'`; extensions; a bath under
  statistics (check(r) and describe(def) landed in Stage 4's C3, traces()
  and src/plot.js in C2, `driftlet/worker` and the kit's live() in C4); user docs (device.md, llms.txt and the README still describe 1.x); a migration page.
  Found on the way, in src's advance: a BDF2 call whose state carries the last call's step history
  books its first step's `passed` without that step's ΔQ_prev (9e-5 of a blocking plate's change of
  charge; test/api-facade.test.js holds it as a todo).
- **src: speed per frame (1 Dec, 2.0/frame-speed), done:** a waveform's call takes no span/32 step cap
  (it is linear between its knots, each a breakpoint: `linearDrive`), so a paced frame steps as the
  straight call would (the Fe CV at 2 mV a frame, 33 steps a frame → 2–4, its two record times a
  frame the floor); a state's evaluation is remembered by its inputs, so a frame's start, a solve's
  warnings and readouts copy it; the steady identities in flat arrays (the pn diode's 4.1 → 0.43 ms);
  solution() made of parts read lazily (the diode's read 3.7 → 0.6 ms). All but the cap bit-identical.
  Not yet: (1) promise: false's tier. Its trace lands on each record time, which caps the steps at the
  record spacing; dense output (each record time read from the step's interpolant, built and measured,
  not merged) takes the Fe CV's cycle in 496 steps against 1,292 but 1.0e-3 of the peak off, against
  the tier's 6.4e-5 (1.x at 1 mV steps), where 1.x's own pages ran at 4.3e-3 (193 steps traced). Which
  tier a demo means is the contract's call. (2) The per-iteration cost (evaluate ~0.35 ms and factor
  plus solve ~0.48 on the 258-node diode against 1.x's ~0.5 for its whole iteration): speed-parity's
  ground. (3) A drag's warm solve starts from the last state; one extrapolated along the drag would
  take fewer of its five iterations (not bit-identical; live's to try).

### The shape: simpler and harder to break

The API list below is the easy half. The other half is internal: 2.0 is the time to reshape the code
so whole classes of fault can't happen, rather than fixing them one review at a time. Notes for
that, not a plan yet.

**Where the faults come from.** The outside reviews of November 2026 (rounds 3–6, about a hundred
confirmed faults fixed, many of them silent wrong answers) sort into four sources, roughly by size:

1. **Features meeting features.** The biggest pile: a port turning off the immobile check of a
   species it doesn't touch, a floating gate behind a resistance, a Hodgkin–Huxley leak on the gated
   ion, kit builders merging their arguments the wrong way round. Every physics feature has its
   analytic test, but tests rarely put two features together, and the pairs grow with the square of
   the feature count.
2. **State that goes stale.** `Device` is a single mutable object holding many caches, and every
   method that changes it has to remember to invalidate, snapshot or roll each one back. A new
   feature adds a path that forgets one: check() passing a solution from before a `set()`, a refused
   `impedance()` using up the pending transient, a throw inside `solve()` leaving the clock moved,
   island flags left out of the snapshot. The 1.19 solution stamp turned one "remember to" into a
   mechanism.
3. **One law written twice.** The steady solver and the time stepper each assemble some boundary and
   interface terms their own way, and the copies drift: the steady pin read the edge levels where the
   other path used the plane (a current 3× off), the collinear-reaction skip lived in two files, and
   the start ignored grades that the regions applied.
4. **Numerical traps.** Integer arrays, sums losing digits, fixed-step quadrature, round-off cut-offs.
   These are tricky in any code; the fixes (compensated sums, graded grids, self-checks) are now
   shared helpers.

**Directions.**

- **One state, one transaction.** Everything that changes the device (`set`, `solve`, `step`,
  `advance`, `impedance`, …) runs as begin, then commit or roll back, over one plain state object.
  Caches are derived from it and stamped, never invalidated by hand, and a solution knows which
  state it came from.
- **One definition per law.** The steady and transient paths, the start and the readout all get
  their face, port and pin terms from a single assembly (the lawRows contract, extended), so a law
  can't mean two things.
- **Normalize once.** Everything after normalization reads only the canonical model, never the raw
  definition; the kit returns plain, deep-copied data.
- **set() as three verbs** (from a question Mark put to Neon, 21 Nov 2026). set() does three jobs
  with different answers to "what's held fixed": a drive (V, I, R, light; the state as it was,
  exact), a regrid (nothing physical changed: c, φ, amounts and charges kept), and a hardware edit
  (a thickness, a doping, ε, a capacitance, a port added). Most carry faults were hardware edits
  where two conventions met. A rule for those: each part keeps its natural variables, those its
  boundary conditions fix, the ensemble solve() already uses (a region open to a bath its levels,
  a sealed compartment its amounts, a floating terminal its charge, a held one its V), then the
  state is projected onto neutrality by the single owner (## Next, item 0). It's the carry, not only
  a guess, for solve() too: with sealed amounts, floating charges or two steady states, the carried
  state picks which one. A hardware edit mid-transient ends the transient (clock kept, history
  cleared, marked restarted) rather than inventing a t = 0⁺.
- **Invariants as the gate.** Before any of this, a randomized suite of properties that hold for any
  device: a steady solve agrees with a long time-stepped run; Z at low frequency agrees with dV/dI
  from two steady solves; one `advance(t)` agrees with many small ones; a definition's key and
  listing order don't change the answer; check() refuses any stale solution. This suite covers the
  combinations (source 1) that reviews only sample, and it is what proves a refactor kept the
  physics.
- **One owner per quantity, from an inventory of the copies** (20 Nov 2026; the inventory and its
  probes are in the maintainer's notes). 17 quantities are computed in more than one place. Two of
  them disagreed when they were found: a capacitive port's charge carried through a new cross-section,
  and a region changing kind. Seven readers decide which side of a drive's jump the state is on, by
  four rules. A terminal's current has six copies, which agree except at a strictly neutral end on
  short steps and right after a drive-only `set()`. Nine predicates decide what a contact's φ law
  sets. In the shape this suggests:
  - Facts are decided once and stored as data: a role record per contact and port (sets φ, holds a
    charge, closed), a transport descriptor per region, and each law's circuit reading.
  - Each quantity is computed once per state, by the kernel that owns its law, with its derivative,
    into stamped arrays: charges, rates, a segment's flux and its ∂, face affinities, the terminal
    currents as solved. Readers never evaluate a law again.
  - The state carries the sources it was solved at, `{ t, before }`, one record in place of
    `sourceTime`, `sourceBefore`, `readV` and `readI`.
  - The order: the invariants first (bench/combos), then the role records (mechanical, checked by
    tools/fingerprint.js), the sources record together with the one transaction, the per-state
    arrays, and carry last, re-expressed as asking the new solver what it must match.
- **What each feature costs.** An honest audit of what the demos and docs use. Something rarely used
  that touches every path is a candidate to move out of the core.

From a fresh-eyes read of the docs and types (19 Nov 2026; its report and probes in the maintainer's
notes), ranked by how much each trips an agent writing its first device:

- **One sign rule for terminal readings.** `terminals`, `ports[k]`, `trace.terminals` and the I
  drives are into the device; `sol.current`, `contacts.*.current/flux`, `trace.current/charge` are
  toward +x; `terminalVoltage` and `trace.voltage` are two names for V_right − V_left. The pn template
  reads one current twice with opposite signs. What belongs to a terminal is into the device, what
  belongs to a place in x is toward +x; drop the duplicates that `terminals` already hold.
- **Grid options keep their own defaults.** Given any grid option, the graded defaults are all off,
  so `{ hmax }` alone makes the end cells 50× coarser, unwarned (a 1.4% limiting-current overshoot at
  an electrode, by device.md). Each option left out should keep its default.
- **`bath()` takes an options object** (`bath(c, { reference, V | I | R, offset, material })`): the
  second argument is today a reference, a half-reaction or a drive, and one ordering once built a
  bath without its reference, silently.
- **One x frame.** A port's `from`/`to` (and `alloy`'s fraction) are metres into the region, every
  profile (a port's own `area` among them) is device x. Device x throughout, or a key that names its
  frame (`window`).
- **Names that don't collide:** `D` is a diffusivity in `sol.D` and a displacement at faces, contacts
  and plates; a face's flux is `N`; `charge` is stored in `sol.charge` but passed in `trace.charge`.
  `displacement`, `flux`, `passed`.
- **`advance(tEnd)` reads as a duration.** `advanceTo(t)` can come in 1.x; 2.0 drops the old name.
- **A changed `c0` in a `set()` patch is refused** (today accepted and ignored on a carried state; a
  warning is the 1.x half), pointing to a new Device.
- **`set()`'s merge-or-replace rule is visible in the data**, not a hidden mark on kit contacts.
- **A port's `zeroCharge` is required**, as at faces and contacts (the docs' first page promises
  alignments are never defaulted; a port's 0 is worth 1.4 V of charge), and sits where theirs does.
- Smaller: `check(dev)` rather than `check(dev, sol)` with two things that must agree; ports
  addressed one way (by name) in the definition, `set()` and the solution; one shape for reaction
  results, `oneWay` (not `forward`) for a one-way rate; T required, or taken from the materials when
  they agree (298.15 K beside 300 K semiconductor data); `'neutral'` as a φ law renamed for what it
  says (`'uncharged'`); the device's internals private, with `dev.time` added in 1.x for the demos
  that read `dev.solver.time`; units in the data tables' keys (`SEMICONDUCTORS` is in eV and cm⁻³);
  `grade: { species, epsr }`; `ocv: { x, values }`; a conductor port's `G` under its own key (S/m²,
  not S/m³); `solve()`'s ramp options named apart from `advance()`'s (`tol`, `maxSteps` mean
  different things in each).

## Later

- **1.x's bulk laws below a ≈ −665 RT (src/regions.js; found on 2.0's, 29 Nov 2026).** With a
  state's inputs (n p e^{−a} = n_i²), `_srhRate` forms n p·(1 − e^{−a}) down to −700, where n p has
  gone denormal: SRH 1.3e-4 low at −699.9 in silicon and, at a 1.42 eV gap, 10% low at −695 and 0
  from −698; mass action (`_bulkMassAction`, `bulkRate`) has no deep form, 0 there and NaN at
  −720 (e^{−a} overflows past −709.8; measured with the formula as bulkRate writes it). 2.0 writes each net rate from its larger one-way rate (constitutive.js). No steady device
  seen reaches the band (a reverse junction holds a ≈ −25), so only Newton iterates and states
  with no generation do. Fix in 1.x as 2.0 did if a device turns up
  (~/.cache/driftlet-claude/2.0/recomb-review-fixes/scratch/law-1x.mjs).
- **Open from Neon's first review (20 Nov 2026).** (Its first point, the left-to-right sweep, is
  done: the cold start finds its anchors and runs outward, mirror-symmetric by construction;
  Unreleased.) A time step's charge rows assume the step starts
  neutral at an ungated node: the pivot species' storage is left out there, so a start that isn't
  neutral there loses the difference from that species, unseen (how Neon 1.1 lost its ions).
  Taking the old charge into that storage at every node, as gated nodes have it, broke 37 tests:
  understand what relies on the present form before changing it. And advance()'s diagnosis of a
  stop at the time's resolution (the error estimate's floor, "loosen tol", or a step as short as
  the device needs) turns on round-off: a start moved by 1e-11 V turned the one into the other in
  test/transient.test.js's floor case. The block elimination is unstable on a well-conditioned
  system that every counter passes (Neon's 4×4, [[ε,1,0,0],[1,1,½,0],[0,½,1,1],[0,0,1,ε]], κ₂ = 4:
  at ε = 1e-15 an error of 0.125 against GEPP's 3e-16, lost 0, perturbed 0, ratio 1): no device in
  a 30-run sweep reached it, but the conditioning note could report growth (max|C′| against the
  blocks' entries), and a fix needs pivoting across blocks or a twisted factorisation.
- **impedance()'s accuracy turns on GMRES's tol.** A factorised solve whose preconditioned residual
  is already under GMRES's tol (1e-8) is used as it stands (src/impedance.js, the relError
  contract). Where the system's condition number is near 1e8, as in a cell of strictly neutral
  water, this means that one ulp in S moves relError by up to 1e7, either way. The ulp is the one
  the 25 Nov steady/storage split removed. Seen there: Pt | water | Pt at 1 MHz, relError 5e-6
  became 1.5e-3, and the left terminal's Re Z moved by 6e-6. Across stress, the tests and
  combos, 7 values got more than 10× worse and 7 more than 10× better. Neon found the cause and
  the numbers. A tol of 1e-11 restores those cases, but costs 23–43% in bench's impedance cases,
  and it moves two tests that sit on the 1e-2 split threshold. Untried: always one GMRES cycle,
  or stop on the estimated error rather than the residual.
- **Ideas from Neon's architecture read (25 Nov 2026).** These are notes, not plans. Neon read the
  source for smells; its counts are its own, not rechecked. Two of its five points are already
  here: storage apart from transport (## Next, item 0's second seam) and set() as three verbs
  (## 2.0). The rest:
  - *Model, State, Workspace.* The Solver carries about 300 fields on one object: physics state,
    history, Jacobian scratch, mode flags and diagnostics together. The split would be an immutable
    model, a plain-value state that a failed solve simply drops, and a scratch workspace per call.
    That is ## 2.0's "one state, one transaction" carried through to the data structures. Mark is
    happy with a rewrite for tidiness alone.
  - *Continuation through folds.* The steady ladder walks one parameter at a time (a voltage, a
    current, a resistance). Where the I–V curve folds back, as Debye–Hückel's spinodal near
    V* ≈ 1.1694 V seems to, such a walk can only halve its stride against the fold: that is the
    Zeno walk. Pseudo-arclength continuation follows the curve's length instead, so it can turn
    the fold, or report that the branch turns. Neon's bolder form, one homotopy from equilibrium
    at s = 0 to every drive on at s = 1, is now the steady solve's second stage (src/homotopy.js,
    Unreleased), after four rounds of review against the ladder solve by solve. The ladder stays,
    for devices solved by giant time steps and as the fallback; Neon's counts over the suite,
    stress and combos --n 40: the path entered 1,497 times, the ladder after a Kirchhoff rollback
    6, the pseudo-transient ramp after a failed path 182 (150 converged).
  - *Fewer rescue layers.* Compensated levels (u + uLo), charge rows, the difference form with GMRES,
    islands and the steady polish each answer a loss of digits. Neon suggests a pivoted or twisted
    block factorisation, or the conductors' mixed flux unknowns used more widely, could replace
    some of them. Caution: as I understand them, most of these losses happen when the residual is
    evaluated, before any factorisation, which pivoting can't recover. Its point that fluxes and
    reactions are evaluated in several places, in more than one layout, is ## 2.0's "one owner per
    quantity" again.

- **The "floating region doesn't balance" warning reads noise against noise** (Neon, homotopy
  round 4, 25 Nov). On round9-mirror's membrane21, mirrored, the ladder's last Newton round also
  leaves islandsFailed set (imbalance 0.20). It goes unwarned only because the terminal currents,
  −7e-26 A/m², fall under 1e-12 of the species' gross; a solve that left 4.6e-25 warned. Where
  nothing crosses a floating region's faces, its imbalance needs a floor in what does cross, as
  the terminal currents have.

- **Open from Neon's second review (20 Nov 2026).** In a transient, check()'s conservation item
  reads only unreacting stretches, so where every species reacts it says "nothing to conserve",
  though the conserved moieties (the laws' combinations) are there to check (R2 2.3). (2.0's check(r)
  checks each conserved combination of the call's drive, reacting moieties included, against the
  call's start, less what a current drive brought in: Stage 4's C3.) And
  _chargeRows' assumption (above) has now been reached through two doors, Neon 1.1 at the cold
  start and R2 3.1 through set({ grid }). Each is closed where it entered, but the charge rows
  taking the old charge at every node would close the room.

- **Open from bench/combos' neutral family (20 Nov 2026; repros in the maintainer's notes).** A
  strictly neutral region whose c0 carries more than its held gate takes within a volt puts φ̂ many
  volts from the gate's V (8–11 V, 300–430 thermal units, at a gate of 7e4–2e5 F/m³). Two things
  fail there. A divalent salt in an ungated region left of the gated one fails cold, saying nothing
  more specific: the left-first sweep starts it at φ̂ = 0 where its steady state follows the gate,
  and monovalent salts recover from that start, where Ca²⁺ doesn't. And a gate floated after a
  held solve fails from the held state, an exact solution of the floated problem (residual 4e-14),
  and converges with a third of the excess. The first is fixed by the anchors-outward start
  (Unreleased; n14 and n15 solve cold). The second is open (case 36 of the uncapped family), so
  the family still keeps its gates within 0.5 V.

- **A perovskite cell at open circuit takes ~2000 Newton iterations from almost any start**
  (test/checks.test.js's V_oc device, found reviewing the anchors-outward start, 25 Nov). c87b373's
  start took 241, but moving its φ̂ in MAPbI₃ by ±1e-12 V took 1952–2750, and the new start's
  1807 is in that range: one lucky point, not a property of the old start. The time goes to the
  generation continuation (a mixed ionic–electronic absorber with mobile V⁺ and n_i = 4.8e-14).

- **Open from bench/combos and round 7 (20 Nov 2026; repros in the maintainer's notes).** A floating
  metal contact (behind R or driven) whose metal meets a face reaction should start at its open-circuit
  level, where its face reactions pass the drive's current, as a port's start does: that needs a
  face-rate evaluator for the start (Stern and diffuse layers, MHC, surfaces). A bulk bath on the left
  could set the running φ̂ itself, making the start gauge-covariant without an electrode on the right.
  Newton's islands round accepts a state after two rounds with an island still 7.7e-5 out of balance,
  unwarned. A reaction balance among mobile species loses its conserved total on long steps as traps
  did (they had no per-node row; a mobile combination has none to fall back on, since its row would
  need the fluxes assembled apart from the rates): measured by Astra's ninth pass, a sealed film whose
  dopant light ionizes (Red = Ox⁺ + e⁻, neither crossing a terminal) gained 1.8e-8 of its total in a
  day and lost 12 ppm in a year on a warning-free grid, converged and passing check(); steps capped
  at 60 s cut it 20-fold, and in the dark it's zero. check() has no ledger for such a closed moiety,
  nor for a trap's per-node totals (it needs a reference carried through set()).

- A sub-grid diffuse layer's draw from everything that crosses it: an ion with a permeability link
  and a face reaction at once is drawn by the reactions alone, its channel at the undrawn plane
  (negligible at a membrane's fluxes, two-fold at 1.4 mol/(m²·s); Argon's review of 1.6.1). And a
  draw that respects a crowded layer's sites (now warned of where the plane overfills).

- **Steady solves the fuzzers still beat (round 15, each with a repro in
  `~/.cache/driftlet-claude/round15/fuzzB/work/`).** A reverse-biased diode behind a large R
  converges cold now (the load line), but its steady solve can stall and be taken as converged at
  round-off (Newton's updates near 1e-6 thermal units, not shrinking), a few µV off with Kirchhoff
  off 1e-6 to 1e-4 (behind 1e7 Ω·m² and 3.2e4 Ω·m²): 4000× and 200× below check()'s grid error
  there, and check()'s balance now fails the worse one. The round-off acceptance could ask the
  residual's true floor (a held solve gets Kirchhoff to 1e-20 A/m²; the scaled rows stop at 3e-14 of
  terms 1e10 times the current). Two terminals behind resistances with nothing held, past ~16 V
  across a silver cell; a resistance beside a current at 30 V (16 and 100 converge); a slow
  reaction's failure unnamed, and whether it converges, varying with the listing order (Y = Z, Y
  mobile in part); and the open-circuit march's sign hint, wrong beside a resistance.

- **From round 9's mirror property (2026-11-20; repros in
  `~/.cache/driftlet-claude/codex/runs/sol9/driftlet/out/repro/`).** Its three refusals are fixed (a
  factorisation from the right where the left loses a column; a carrier fed at both ends started
  from the 'bulk' contact). Left: the same GaAs | InGaAs junction in the dark, its Schottky on the
  left, is still refused cold, since the voltage continuation ramps the right contact, the ohmic one
  there, and a warm step of an ohmic contact at that bias stalls at Newton's round-off acceptance
  (updates rattling at 1e-6 to 8e-6 thermal units) in either orientation, where stepping the
  Schottky contact solves to 1.26 V (ramping the non-'bulk' contact fixes it, untried on the suites);
  the start's level for a carrier fed at two 'bulk' (or two non-'bulk') contacts is still the left's;
  and a device held only in its middle, closed at both ends, would need a twisted factorisation.
  Also seen: membrane 21 seeded at its exact steady state, its bath on the left, warns "a floating region doesn't balance"
  (imbalance ~1, its balance and the fluxes crossing it both round-off, ~1e-23 A/m²), as 1.19.0 did.
- **From round 17's fuzzer (2026-10-30; repros in `~/.cache/driftlet-claude/round17/fuzz/repro/`).** No
  silent wrong answer in ~1,840 devices; the cold start's missing face surface species is fixed. Left:
  a failed solve's warning names the reaction out of equilibrium at the failed iterate, not at the
  start, and its advice (solve without it) can be the wrong one; a closed end reports ~1e-8 A/m² in transients, its end box's balance
  residual (steady states read 0); a port refuses chemical steps (no electron from the electrode).
- **The impedance read by Kirchhoff through held terminals too.** Where a terminal's current is
  lost to round-off but another held terminal's isn't, the measured one's is minus the sum of
  the others': a MOS whose back contact sees the silicon only through a channel port, its gate
  floating, reads Z at the back contact as noise (relError ~100, now warned of) while the
  channel's own reads to 5e-11. Today only terminals that all float are summed this way, from
  their voltages. (From the impedance module's cold review, 2026-10-20.)

- **Water's μ° at other temperatures.** `aqueous(list, { T })` moves D (Stokes–Einstein on
  water's viscosity) and ε_r (Malmberg–Maryott), 0–50 °C, since 5 Nov 2026. Still to come: μ°ᵢ(T)
  from the standard entropies (and heat capacities where tabulated; NBS/CODATA, conventional for
  single ions, which cancel in any neutral combination), checked against K_w(T) and an E°(T) from
  the tables. Also H⁺'s and OH⁻'s D(T), which proton hopping keeps off Stokes–Einstein (22% at
  0 °C), from measured limiting conductivities, and a check of everyone's D above 25 °C. Until
  then μ° are 25 °C's, warned of where a reaction reads them.

- **More interface kinetics.** (Marcus–Hush–Chidsey rates at faces and ports and surface species at
  faces done 2026-10-29.) Surface species carrying charge (in the face's
  φ law) and lateral interactions between them (Frumkin isotherms); and a custom forward rate
  $`r_f(\mathrm{state})`$ as an escape hatch, which the solver multiplies by $`(1 - e^{-A/RT})`$ so
  equilibrium stays exact. Not a bare current–overpotential curve, which loses the concentration
  dependence and can break detailed balance.


- **Cross-species transport coefficients together with cross chemical capacitances.** They're
  the two halves of one Onsager / Jamnik–Maier network, so one shouldn't come without the other.
  This is also the general mixed conductor with $`n > 2`$ mobile species, beyond the metal ($`n = 1`$)
  and insertion-host ($`n = 2`$) cases.
- **Concentration unknowns for dilute regions, as an option.** A hybrid basis: conductor regions
  keep their Fermi level, but a dilute region may ask to be solved internally in $`\{\phi, c_i\}`$
  instead of $`\{\hat\phi, \eta_i\}`$, where storage and neutrality are linear and a strongly diluted
  species (1 µM against 3 M) doesn't cost digits in its level. Transparent to the API: the solution
  still reports $`\bar\mu`$, $`V_i`$ and $`c`$, and faces still align levels.
- **More performance**, measured against the committed benchmark baseline: Newton-iteration
  counts (above), and specialised small-block elimination.
- **Concentration-dependent diffusivities** D(c), beyond what non-ideal statistics already give
  the flux through the chemical potential.
- **More statistics.** Gaussian and exponential densities of states (disordered and organic
  semiconductors), species occupying several lattice sites, several models on one species
  (e.g. crowding plus activity coefficients), and cross-model shared sites.
- **Graded materials.** Done (10 Nov 2026): a region's $`\mu^\circ(x)`$, $`c_{\mathrm{ref}}(x)`$,
  $`D(x)`$ and $`\varepsilon(x)`$ (`regions[r].grade`), with the full $`z\hat\phi + \mu^\circ/RT - \ln c_{\mathrm{ref}}`$ change
  across each segment, checked against the exact flux down a linear $`\mu^\circ`$ and against
  staircases of uniform layers, and $`D`$ and $`\varepsilon`$ against a series resistance and
  capacitance (test/graded.test.js). $`\phi`$'s gauge freedom is a continuous
  function there, with a built-in displacement $`D_{\mathrm{inhomog}}`$ moving to match (ESBD's
  inhomog page); driftlet takes $`D_{\mathrm{inhomog}}`$ only at faces, so within a region it's
  0 and the split of a grading between the charged species is an input. (26ff538 called this
  entry's "continuous gauge freedom" wrong; it wasn't: the model fixes the gauge, the physics
  doesn't.) A grading's $`\mu^\circ`$ given in another gauge, one with a built-in polarization
  $`P_0(x)`$ ($`D_{\mathrm{inhomog}}`$) inside the region, needs no knob of its own: Poisson sees
  only $`\rho_{\mathrm{fixed}} - \nabla\cdot P_0`$, so those $`\mu^\circ`$ as given, with
  $`-dP_0/dx`$ as fixed charge and each jump of $`P_0`$ as a face's `sheetCharge`, is the same
  device (every $`\bar\mu`$, $`\phi`$ and current; only $`D`$'s split of free and bound differs).
  Done 12 Nov (planned with the owner on the 11th): `fixedCharge` as a profile (`{ x, values }`), which also
  covers graded doping; held to that equivalence (the plain diode against its μ° moved by
  $`z_iFf`$ with $`-\varepsilon f''`$ as fixed charge, second order in the cell) and to a
  staircase of uniformly doped layers. Still to come: a graded $`c_{\mathrm{ref}}`$ under the crowded and activity
  models (lattice, Debye–Hückel, insertion); a non-ideal $`\mu^\circ`$ and a Fermi–Dirac
  $`c_{\mathrm{ref}}`$ grade since 13 Nov. Done with it: a bowed alloy (`alloy(…, { bow })`, 13 Nov), the kit's
  `alloy()` (between two library materials, its alignment given as at a face) and a graded-base
  transistor demo (demos/hbt.html, its transit time held to Kroemer's formula).
- **More of the diffuse layer below the grid** (`interfaces[f].diffuse`, src/diffuse.js, done
  2026-10-25 for electrodes, charged faces, membranes' permeabilities and gates, crowding on the
  bulk's lattice, and a reactant's transport across the layer). Not yet: a contact's own (a
  capacitive contact holds its charge in its end cell, warned of); other statistics in the layer
  (Debye–Hückel, Fermi–Dirac); SRH carriers read at the plane; a permeability link's ions'
  transport across it; and the extended space charge of a salt run out at the electrode (past an
  unsupported electrolyte's limiting current), which no thin layer holds.
- **Driven species fluxes.** A terminal driving one species' molar flux instead of the charge
  current (a gas feed at a fixed rate, a neutral species injected), the flux-side twin of a held
  $`\mu`$ for neutral species.
- **Interface states** (charge that depends on the local $`\bar\mu_{\mathrm{e}^-}`$, i.e. Fermi-level
  pinning) and thermionic-emission links at heterojunctions.
- Non-isothermal transport (Soret, Seebeck/Peltier, a heat equation), which stays local.

- **Not planned, though not ruled out: machinery heavier than a library for live demos usually
  needs.** Worth taking on if a demo, or the physics, really calls for it.
  - **Solid phases with complementarity**: a phase at unit activity while any is present, its
    amount never negative (n ≥ 0, saturation index ≤ 0, one of them zero), so it appears,
    dissolves away and reappears: a pit's salt film, a real precipitate (rust rather than an ideal
    solute). It needs semismooth Newton and a stepper that finds when a phase appears or
    vanishes, which is where reactive-transport codes spend their effort. Surface coverage
    (Langmuir, smooth, bounded by its own statistics) stands in for a passive film.
  - **Phase separation (Cahn–Hilliard)**: a non-convex free energy (LFP's miscibility gap) with a
    gradient-energy term, which is still local and block-tridiagonal. A regular-solution OCV
    through the gap is the stand-in. A many-particle electrode comes first (planned with the
    owner and Neon, 5 Dec): each particle a local double-well store (θ, not μ, its unknown, since
    μ(θ) isn't monotone), with no gradient term, joined through the electrolyte. From memory of
    Dreyer et al. (Nat. Mater. 2010) and Bai, Cogswell & Bazant (Nano Lett. 2011), a cell's flat
    plateau and its charge/discharge gap come from particles filling one after another, which a
    single slab's moving front doesn't show (it has no quasi-static gap). Neon's implicit toy
    (identical particles, a resistive electrolyte) filled one by one from the separator at a slow
    rate and all together at a fast one. The catch: the particles must be a population of their
    own (per volume, with a spread of sizes or rates), not one per grid cell, or a graded grid's
    cells become particles of different sizes and regridding moves the steps.

## Out of scope, for good

2D/3D; non-local couplings such as recirculation or one well-mixed reservoir feeding several
faces (a region with large mixing is the local stand-in); anything that breaks the
block-tridiagonal structure.
