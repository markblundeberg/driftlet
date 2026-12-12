# Roadmap

Where driftlet is, and where it's going. Scope stays sharp: 1D, local physics only (everything
must keep the Jacobian block-tridiagonal), pure JavaScript with no dependencies, fast enough
for live demos.

src/, test/ and bench/ are 2.0's. Done before 2.0 names 1.x's files as they were: v1.26.0 keeps
them, and its ROADMAP.md the 1.x record this one was cut from. Next names 2.0's files; Later still
holds some entries written against 1.x, each saying so or naming 1.x's files.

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
- **2.0.0** ([changelog](CHANGELOG.md)): a new API over a new solver. A device is plain data that
  `compile(def)` makes immutable, a state is a value each call returns and the next takes
  (`from`), and `set()`'s three jobs are a call's controls, `regrid` and `edit`, with `carry`
  moving a state by stated rules. Underneath, one model that all five verbs read: stores and
  channels, each law in its own affinity, differentiated by dual numbers and probed at random
  states. It answers the four sources of fault the November 2026 reviews found (about a hundred,
  many silent): features meeting features, now met by random devices put through every verb
  (`npm run stress`, `npm run promise`, test/consistency.js); state gone stale, which a device that
  can't change doesn't hold; one law written twice, where one compiled model can't mean two things;
  and numerical traps, in compensated sums and the rows' own rounding floors. The 1.x API's edges an
  agent met first (a fresh read of 19 Nov) are gone: one sign rule for terminal readings, options
  objects for `bath()` and `ohmic()`, one x frame (`window`), `displacement`, `flux` and `passed`,
  `advance({ by | to })`, `edit` refusing a `c0`, a patch that replaces whole, a port's `zeroCharge`
  required, `check(r)`, ports by name, `T` required, `'uncharged'`, a frozen device with no
  internals on it, `grade: { species, epsr }`, a conductor port's `G` per area, solve's options
  apart from advance's, and errors that name each rename (a `version: 1` definition among them).
  So are 1.x's open items that the new code settled: a small step's tail (`rtol` is relative and
  promised at the time a call returns), a trace's charge across a drive's jump (`passed` and
  `impulses`), the 7 ppm a regrid lost of a closed amount (kept to rounding), a bath's material at
  another temperature and unused keys in `fixed` (refused), one projection for every start that
  must lie on the algebraic rows (a jump's and a carry's: src/step-start.js), and 1.17's defaults
  on fields that mean nothing (a port that does nothing, a conductor's `fixedCharge`).
- **Built for 2.0 beside the API** (Stage 4, 30 Nov–7 Dec 2026; each one's record is in
  docs/internals.md): fixed participants (a solid, a solvent, ATP, a zero charge's couple); reactions
  at a face beside no conductor (each participant on its side, interface SRH at a pinned face,
  saturating kinetics as Haldane's two-state law); a conductor face's surface species (Langmuir
  sites, Butler–Volmer and Marcus–Hush–Chidsey on them, drawn across an analytic layer); the Donnan
  face, rate links across it included; a metal face with no double layer (`phi: 'uncharged'`); a
  bath under a statistics model; impedance's profiles; the perovskite cell, held to IonMonger's 14
  scans; speed per frame (a paced CV frame in 2–4 steps, readouts made when read); the kit's
  `dissipation(r)`; and the two kicked-state stress cases (a failed cut takes the fixed step's
  island retry; ordinary Gauss rows retried from the step's starting residual). What each left
  open is in Next.

## Next

What's open in 2.0's code first, then 1.x's open cases nobody has rerun on 2.0, then features and
pages. What 2.0.0 refuses by name and plans for 2.x is in [docs/migration.md](docs/migration.md)'s
rows marked **2.x**, and in the entries below.

### Open in 2.0

- **The facade's open items (2.x).** Light as a control of the call (today a light's flux is the
  definition's: `dev.edit({ 'light/sun/flux': … })`; the call's `light` is refused, naming that);
  `until`; `record: 'steps'`; extensions (`compile(def, { extensions })`: custom statistics and laws
  named by a string, their compile-time probes, a mirror probe); a port's reaction rates per node as
  a readout (`ports[name].nodeCurrent` and the kit's `polarization` meanwhile); carry onto a device
  with a port or a region added, from a stated start, and by an explicit map for a renamed region
  (both refused by name).
- **Frozen species as a named switch**, in place of the D → 1e-40 idiom (demos/perovskite.html's
  frozen vacancies): it would say what it means, and let `stability` and the promise leave the
  frozen modes out. Additive.
- **Grid options keep their own defaults.** Given any grid option, the graded defaults are all off,
  so `{ ratio }` or `{ minCells }` alone gives a uniform grid of length/`minCells` cells, unwarned
  (docs/device.md, Grid; 1.x's device.md measured a 1.4% limiting-current overshoot at an electrode
  from `{ hmax }` alone).
  Filling each default per field would move every result of such a device; a warning where given
  options turn the grading off is the additive half.
- **A terminal current that's a small difference of large ones** (oracle-fixes-d, 7 Dec). The
  public oracle's lit GaAs bar (p⁺ ends round a 15 µm undoped channel under a gate, symmetric, so
  no current) carries 0.32 A/m² end to end on its own grids, 6e-6 of what the light generates
  (F·∫G = 5.2e4 A/m²): the two junctions' grid errors, which cancel on equal end grids (4.7e-11 with
  the drain on the source's grid) and on 2.0's defaults (165 nodes, 1.1e-11), so a page writing
  defaults doesn't meet it. `check(r)`'s grid item catches it (0.32 → 0.073 A/m² twice as fine);
  the result's own warnings don't (its `grid.debye` names the channel's layer under the gate, a
  different one). What would say so: a warning where a terminal's current is under ~1e-4 of the
  gross currents it's the difference of, naming `check(r)`. A new caution, its threshold to be
  logged across the suite and bench's families first.
- **Leftovers from the December reviews** (each reported by its piece, not rechecked here):
  - advance: an I-held rest's row 0 reads 5.43e-6 A/m², the rest's dropped V low word times its G
    of 6.1e9 (documented in src/advance.js; a fix needs compensated drives). The cold projection
    with a port at I = 0 is 2.5 µV from the one without it at t0⁺, relaxed by the first step.
  - advance: a budgeted run past Sand's time can stop on "step size underflows … singular Schur
    complement" rather than on its V-diverges diagnosis, as the wall clock falls (a CI flake on
    test/budget-solves.test.js).
  - the refusal audit (4 Dec): mos 113 not reached; semi 47's Newton stop one correction apart; mos
    25 stopping at call 41 of 156 on an e-fold cap's underflow (a trajectory accident; it never
    converged).
  - behind R: six react cells (5, 10, 17, 19, 23, 35) refuse their load to 0 V behind 1e3 Ω·m², each
    listed in bench/stress.json.
  - stability: bistable's outer branches behind R are undecided (130 finite modes past the 128
    searched, and the dissipation certificate fails one way; the page draws them grey), where a
    Nyquist count of 1 + R·Y(iω) is the honest route; the Fe³⁺/Fe²⁺ cell's rest flips from undecided
    to stable on 7e-13 RT, a knife edge.
  - the cold start's tier 2b: a metal face's edge box is placed before its reaction's level is
    known (traced, not landed).
  - steady: the frozen-state warning is tested on a state built frozen, since no solve reaches one
    now; the floating Pt of the oracle's N1 still refuses a cold `advance`; F6's equilibrium guard
    against a slow-kinetics cell at I = 0 with unequal couples is argued, not run; impedance at
    0.01 Hz beside a terminal behind R refuses, naming the route that works (held at V, then R),
    and the fix proper (island rows with a terminal's border unknown) isn't built.
  - carry: two floating conductors at once, and a wire's port onto a new cross-section, are read,
    not run; nor are the refusal of an amount the edited device can't hold, and a warning through a
    Worker.
  - **carry at a held current doesn't keep the conserved whole** (the free ions, the contact's box and the
    terminal's charge), only says what moved (src/carry.js rule 2b). What a fix has to meet: every law at
    once, those without a terminal too; all the uncharged contacts of a stretch moving together; a
    terminal that holds a whole stretch moving alone; and `live()` not starting cold in mid-transient unsaid.
  - the kit: `hysteresis` reads P_max at sampled points; face SRH's p₁ follows an edited dipole,
    where IonMonger's wouldn't; a gathered trace cut by a budget has rows that depend on the frames;
    `dissipation(r)` isn't tried at a phone's width, through a Worker, or on an isotherm layer under
    strong polarization.
  - the end-of-call Gauss check has no test (no natural trigger found), and screenshots of budgeted
    `?t=` pages may alternate between two images (redox's jump is unbudgeted since 6 Dec).
  - the heap test's retained delta: CI read 68 KB once against its 64 KiB (46 here); if it recurs,
    take the least of three windows.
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
  them is: detailed balance now decides only with the storage form convex, src/storage-inertia.js).
  The analytic Bikerman (lattice-gas) isotherm from 1.x is still unported. Crowding in a layer
  resolved on the grid is validated against Kilic–Bazant–Ajdari ([reliability](docs/reliability.md#the-validation-table)).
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
  "Insertion hosts" says how to read it).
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

### From 1.x, not yet rerun on 2.0

Each was open on 1.26 (v1.26.0's ROADMAP.md has the case and its repro). 2.0's code is new, and
nobody has measured whether it shares them; each wants its device written for 2.0 and run.

- a floating double layer on a thin polar skin, its φ̂ and levels rattling by ~1e-12/dt at short
  steps (1.x's law sweep, `capK`);
- a cold `solve()` of an n-Si photoanode in Fe²⁺/Fe³⁺ at 0 V against SHE, which failed from its
  own start in 1.x;
- a port's window reaching an end node whose φ its contact sets (its half box's capacitance went to
  the contact, O(h): 0.0175 of 0.0200 F/m²), and a window falling between nodes (20% off at 9 nodes,
  moving 0.06% as the grid halves, which a grid check can't see);
- a strictly neutral bipolar membrane in reverse bias past ~1.2 V, which failed cold, warm and from
  a converged transient;
- a trap level the cold start fills half full (`trapC0` gives each layer's equilibrium filling;
  the start could fill immobile states itself, node by node);
- an advance just after a jump far in T (150 → 500 K at −5 V), now an edit and a carry;
- impedance at a port with no floating terminal (1.x's MOS channel port, unresolved where its gate
  contact resolved to 1e-6);
- a capacitive electrode with adsorbates at no current from an uncharged start 1.65 V from its
  balance (Argon's law8), which 1.x refused saying to hold it at V first;
- 1.x's floating-base cases: a base whose end piece has a port, holes listed first below 300 K, a
  base at 150 K; a pool or metal fed by a bulk reaction or an electrode port; a step so long that
  storage falls below a fast couple's rounding;
- a bulk reaction too slow to see (K⁺ + A⁻ = KA at kf 1e-30, keeping the start's composition; kin
  to the slow mode behind a barrier, above);
- the lattice model's K cancelling at a full lattice (no device effect found);
- `branch`'s gaps from its last 1.x review: two points a drive 5e-4 and 8e-4 off on a Fermi–Dirac
  GaAs p⁺n⁺ diode at 1.5e-14 A/m², ∂I/∂V noisy on heavily doped stacks, an S narrower than a step
  traced without marks, an electrode with k0 ≤ 1e-9 m/s under current drive refused at its start.

### Features and pages

- Built-in and open-circuit potentials in `describe()` (they need a solve), and the derived
  quantities a definition implies (n_i, band offsets, the equilibrium levels against vacuum), to
  check against intent.
- Inputs in the source's vocabulary: a trap level against a band edge (SRH takes n₁ as a
  concentration).
- Half-reactions as vacuum-alignment anchors.
- A bath's SHE level in a refusal's words too (`describe()` has it), and each terminal against SHE
  in a result.
- More of `check(r)`: limits that need a device family's theory (V_oc against detailed balance, an
  ionic RC time), and a transient's steps against the device's fast and slow time scales.
- More curated devices with a reference result, as `perovskiteCell()` has IonMonger's scans: a
  silicon solar cell (with silicon's absorption spectrum as data), an organic bilayer, an
  electrochemical cell.
- Neurons: Markov-scheme channels (states with transitions, for channels HH's independent gates
  can't describe); calcium (its channels, buffering, and the Ca²⁺-activated K⁺ channels behind
  bursting); an extracellular space with its own resistance along the axon (two lines, ephaptic
  coupling).
- Electron transport and the protonmotive force: a mitochondrial or thylakoid membrane as a face,
  with V_H⁺ the quantity that couples the respiratory chain to ATP synthase.
- Stability: a per-node storage check (every box's storage block positive, where
  src/storage-inertia.js checks the storage form's convexity as a whole), a mode's share of Z(ω)
  (its residue, clean where a few modes dominate), and a "kick the mode" control on the
  Hodgkin–Huxley demo.

## Later

- **What each feature costs.** An honest audit of what the demos and docs use: something rarely
  used that touches every path is a candidate to move out of the core (from the 2.0 plan's notes,
  not done in 2.0.0).
- **Units in the data tables' keys.** `SEMICONDUCTORS.Si` is in eV and cm⁻³ under bare names
  (`Eg`, `Nc`); the kit's pieces are SI. Renaming the keys is a major's change.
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
  here: storage apart from transport (1.x's Next, item 0's second seam: v1.26.0's ROADMAP) and set()
  as three verbs (done in 2.0). The rest:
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
  1.x's _chargeRows' assumption (v1.26.0's ROADMAP, Next item 0) had been reached through two doors, Neon 1.1 at the cold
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
