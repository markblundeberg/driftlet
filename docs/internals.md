# Internals

A map of src/ for anyone changing it: what each part is and how it meets its neighbours, what must
stay true and why, what was tried and rejected, and where it's tested. Read [where things
live](#where-things-live) and the section you need. The user-facing reference is the other docs, and
a module's own head comment is its fuller one; this page has what spans modules.

A line marked **Rejected** is a thing somebody built or measured and took out, with the reason. The
tag `v2.4.0` keeps this page as it was before it was cut down, with how each fault was found and
what it measured (its last form is at commit `1f8aa0e9`).

## The rule: a module states its contract

A module whose correctness can't be seen from its call sites says at its head, under `// CONTRACT`
(`grep -rl '^// CONTRACT' src` lists them), what it reads, what it returns or writes, and what must
hold of the result, so that it can be checked on its own. Where the contract and the code disagree,
one of them is wrong: fix both, with a test, in the same commit.

## Two definitions

A device is defined twice. The public definition ([device](device.md)) is what a user writes;
`src/api-definition.js` translates it into src's own, which `src/compile.js` and `src/definition.js`
read ([the public API](#the-public-api-the-facade)). src's keeps driftlet 1.x's spellings where the
public one renamed or regrouped them:

| src | public |
| --- | --- |
| `phi: { type: 'capacitive', C }` with a `zeroCharge` beside it | `capacitance: { C, zeroCharge }` |
| a contact's or face's `phi: 'neutral'` | `'uncharged'` |
| `ports`, `light`: arrays, a port's `from` and `to` in its region | keyed by name, a port's `window` in device x |
| `fixedCharge` | `donors`, `acceptors` (or `fixedCharge`) |
| a contact's links with offsets | `bath: { c, reference }` |

The sections below name src's keys where they differ. src's own refusals throw `SliceError`
(definition.js), `CompileError` or `CarryError`; the facade turns them into the public
`DefinitionError` or `CallError`, in the public spelling. "Slice" in those names and in
`test/slice-*.test.js` is what the build called 2.0's tree.

Some tests compare against driftlet 1.26.0, a second implementation of the same physics (its source
is at the tag `v1.26.0`): they say so, and `tools/oracle` replays its own suite ([reviewing one
module](#reviewing-one-module)).

## Where things live

Every module in src/, in the order a definition meets them (test/repo.test.js holds the table to
src/'s files). The sections after this one go into each; a module's own head comment is its fuller
reference.

| Stage | Modules |
| --- | --- |
| the public face | `index.js` (the entry), `api.js` (`compile` and the verbs), `api-definition.js` (public definition → src's), `left-behind.js` (what an edited length leaves in its old x), `options.js` (each verb's options, by name), `types.js` (JSDoc for `npm run types`), `worker.js`, `worker-device.js` and `worker-thread.js` (driftlet/worker) |
| definition → records | `definition.js` (normalise; refuse by name), `features.js` (each feature instance a record), `grid.js`, `data.js` (band data) |
| the physics a record uses | `constitutive.js` (rate and store laws), `statistics.js`, `fermi.js`, `adsorption.js`, `diffuse.js` (an analytic layer), `draw.js` (a reaction drawn across one), `host.js`, `ocv.js`, `stefan.js`, `kernels/marcus.js`, `kernels/bernoulli.js` |
| records → model | `compile.js`, `layout.js` (slots, rows, blocks, second-law kinds), `ties.js` (face ties), `alignment.js` (a neutral plate's alignment), `facts.js` (conserved combinations, by `integer.js`'s exact algebra), `probe.js` (the records' self-checks and the second law's ledger), `names.js` (internal keys → the definition's names) |
| arithmetic | `constants.js` (physical constants, SI), `forms.js`, `dual.js`, `storage.js`, `row-floor.js`, `pow.js`, `kernels/sum.js`, `kernels/state.js`, `kernels/path.js`, `kernels/dense.js` |
| the operator | `assemble.js` (one assembler for every channel, store, hold and tie), `operator.js`, `border.js`, `kernels/blockTridiagonal.js`, `linear-analysis.js` (island rows), `slow-cut.js` (a part only slow flows reach), `terminal-cuts.js`, `clusters.js` |
| steady | `steady.js`, `start.js` (the cold start), `conditions.js`, `depletion.js`, `grid-error.js` (the grid's error in each reading), `wall-cell.js` (a layer inside one cell), `cell-rate.js` (a reaction's rate inside its cells), `grid-voice.js` (it in words: `grid.error`, `check(r).gridErrors`), `refusals.js` (a refusal's plain reason and its code, from the facts the solver hands up), `plain-words.js` (a warning's numbers and places as a reader takes them) |
| time | `advance.js`, `step-equation.js`, `step-newton.js`, `step-start.js`, `step-sums.js` (the charge and the work a step books, judged with it), `state-current.js`, `excursion.js`, `until.js` (where a step met a condition), `energy.js` (what the stores take up, and the run's energies) |
| small signal and stability | `impedance.js`, `signal-layer.js` (the layers a response charges, and the grid's error in them), `stability.js`, `stability-error.js`, `stability-contour.js`, `stability-nyquist.js`, `storage-inertia.js`, `mode-shapes.js`, `kernels/arnoldi.js`, `kernels/hessenberg.js`, `kernels/contour-factor.js` |
| continuation | `branch.js` |
| reading a state | `readout.js` (`solution()`), `probes.js` (`record.probes`), `unscale.js` |
| across devices | `carry.js` (drive variants, `regrid`, `edit`, `carry`) |
| the kit (driftlet/kit, driftlet/plot) | `kit.js`, `aqueous-data.js` (μ° of the aqueous ions, water and AgCl at T), `sunlight.js` (AM1.5G flux and silicon beams), `kit-error.js`, `check.js`, `describe.js`, `unit-warnings.js`, `hh.js` (Hodgkin and Huxley's rates), `dissipation.js`, `junction.js`, `level.js`, `polarization.js`, `particles.js`, `perovskite.js`, `traces.js`, `plot.js`, `live.js`, `status-line.js`, `uncaught.js` (an error of driftlet's nothing catches, shown on the page) |
| measurement only | `ladders.js` (retry counters; nothing reads them to decide anything) |

## The numerical foundation

Inside src the unknowns are in thermal units: each level η = μ̄/RT, the potential φ̂ = φ/V_T
(V_T = RT/F), a terminal's voltage V̂ likewise, and ζ = η − zφ̂ − μ°/RT, which a concentration is a
function of. Each is kept in two words, hi and lo (`u` and `uLo`), as their differences carry the
currents. A **block** is one node's unknowns (a face's, with its two nodes'), coupled only to its
neighbours'; the **border** is the few unknowns that reach further, a terminal's voltage or a
conservation law's, solved beside the blocks.

An operator is a sum of terms, each a coefficient times a linear form of the unknowns (a flux's
difference of levels) scattered onto a few rows. It's applied exactly, each form summed before it
meets its coefficient, and expanded into a factor; `solve` refines a two-word iterate against the
exact action, so the factor only has to be good enough to converge.
`operator.js`'s head is the reference, `border.js` holds the factor's storage, and `forms.js` and
`dual.js` evaluate the forms and differentiate the laws.

- **Bind expires.** A plan holds one coefficient array, so binding it again expires the operator
  bound before. Compile the plan twice for two live operators.
- **Physical rows stay physical.** Each row is divided by a power of two for the factorization
  alone; the action, the residuals and each row's `atol` are in the row's own units.
- **A conserved law** takes its row through a border unknown `y`, or, if it reads its own block and
  neighbours only, is written into the row (`local: true`), so that the border doesn't grow with the
  mesh.
- **Pivots.** The interior is block LU with static pivots. A pivot that lost 14 digits moves its
  slot into the border, whose Schur complement is formed beside the magnitudes it cancels; a factor
  still losing 15 is refused as singular.
- **Rejected: trusting the pivots' digits alone.** They miss rounding that accumulates across
  blocks, and they flag regular operators too. So `factor` also refines one generic right-hand side,
  which a singular operator can't satisfy, and where that fails moves the slot `A⁻¹B` amplifies most
  into the border.

Tests: operator.test.js, operator-scaling.test.js, operator-kernels.test.js,
blockTridiagonal.test.js, arithmetic.test.js.

### Faces

A face is the cross-section between two regions, read left to right: k planes, each with a name and
a fixed charge, and k + 1 gaps between the left edge, the planes and the right edge. A gap has a
dipole and, optionally, a capacitance; without one it's thin, and φ steps by its dipole alone. Its
`structure` is one of
- `'pinned'`: k = 1, thin gaps, so φ is continuous but for the summed `dipole` (or `step`);
- `'donnan'`: k = 0, no charge, φ's step free;
- `'capacitive'` ([a membrane](#membranes-and-gates)): k = 2, the capacitance in the middle gap,
  with [diffuse layers](#diffuse-layers) and [inner planes](#inner-planes-and-adsorbates) on its
  sides;
- `'conductor'` ([an electrode](#electrodes)).

A pinned face of several planes, or one with a capacitive gap, is refused by name as planned. **To
add a structure,** add a case to `faceStack` (definition.js) and to `face` (features.js); nothing
else should need one. A plane's fixed charge is a constant store in its Gauss row, booked in its
right edge's box (a membrane's on its right plate; a metal's face refuses one, as its charge is its
capacitance's).

**The typed list.** A face's record lists its unknowns: each entry's kind, planes, second-law kind,
and whether its tie is a multiplier or shared. layout.js resolves the list into `L.faces` (slot,
stores, block) and refuses an entry outside the face's block or not of its kind. Facts and readouts
read a face through this list alone.

**Ties** (ties.js). By default an equal level, or φ's dipole step, is shared: R's unknown becomes
L's and the two sides' rows are summed, so the face is index 1, in one block with its two nodes, and
the link's flux is read back from one side's balance. A tie whose flux
another law reads, or one tie over several species, keeps that flux as an unknown of its own (a
multiplier), named in `model.keptTies`. `compile(def, { ties: 'multipliers' })`
makes every tie one (index 2 at a level tie): the twin to check against.

**Every channel declares its second-law kind** (`secondLaw`). compile refuses an undeclared one, or
one that contradicts what the channel is, and probe.js `byKind` runs each kind's check:
- `dissipative` (a flux, a reaction, a coupled group's members together): r·A > 0 off A = 0, r = 0
  at it;
- `store` (a displacement, and every species store): what it books has a symmetric Jacobian in its
  rows' own levels;
- `tie` (an ideal link kept as a multiplier): layout's conjugacy;
- `driven` (a light, a flow, a current source): it names what does its work;
- `modulating` (a gate): its bounds hold and its conductance is nonnegative.

Tests: faces.test.js, ties.test.js, donnan.test.js, sheet-charge.test.js, secondlaw.test.js.

### Drives

A terminal (a contact or a port) is held at a voltage `V`, driven by a current `I` (A/m², positive
into the device), or driven by a source `V` behind a series resistance `R` (Ω·m²); at most one of
the two contacts by a current. Held at V, its voltage is the drive's. Otherwise it is an unknown
(`V@left`, in its end node's block; a port's, or any read beyond its block's neighbours, in the
border, `L.border`), every hold and plate that read the drive's voltage reads that unknown, and its
row is the terminal's current:

```math
I/F = \sum z\,(R + \mathrm{d}S_R/\mathrm{d}t) + \mathrm{d}Q/\mathrm{d}t ,
```

its held boxes' supplies with their storage, and its charge Q. Its stencils are the readback's,
copied onto the row (layout.js), so every driver sees an ordinary row. A current source is a
`driven` channel, a series resistance a `dissipative` one. `model.driveSample(controls)` gives the
drive in the units the inputs read and `model.controlsOf` goes back.

**The row is read at a cut** (`terminal-cuts.js`, whose head is the reference): steady's Newton,
advance's steps and branch add z times every balance row on the terminal's side of the cut of least
conductance, a row operation whose internal transfers cancel exactly.
- **Rejected: reading it at the contact's box.** There a small current is the majority's drift and
  diffusion cancelling (5e10 A/m² against a reverse diode's 1e-6).
- The cuts tried include both ends, every balance row and none. Where nothing passes at a steady
  state the row then reads the resistance alone, (V_s − V)/R; between nodes it would be ion fluxes
  cancelling, whose rounding a large R can't see past.
- **Rejected: a cut for a folded metal terminal that stores nothing,** in a transient step. Its own
  row already reads the electrode's reaction rates, and a remote cut adds the rounding of the
  electrolyte's storage.
- Where no terminal is at a voltage, the one behind R reads the whole device with the far terminal's
  row in the sum (`whole`): Kirchhoff's law, no flux and no storage in it. A jump's projection
  applies the same itself (step-start.js `grounding`).

**A current that changes a conserved amount** (a plate charging) has no steady state, and solve
refuses it by name. At I = 0 the plate's charge is a conservation law, written on the terminal's
row; impedance moves that law's amount by δ(I/F)/s, so galvanostatic EIS on a blocking cell answers
at every ω > 0. A pinned contact's charge (a gate's) is its Gauss readback. At an ohmic contact
(`'bulk'`, next, or `'neutral'`) of a blocking device the same law is refused by name: its Newton system is
singular ([ROADMAP](../ROADMAP.md)).

**A `'bulk'` contact** holds its end box neutral in place of Gauss's law, and the field there lands
on the contact as a plate's charge, booked at the terminal's V. Beside ε > 0 that is an exact,
passive plate only while neutrality ties φ at the end to V: every charged species whose amount there
can change held in equilibrium. So definition.js (`bulkContacts`) refuses it where one is blocked or
passed at a rate, and names the remedies. **Rejected: admitting it.** φ at the end floats and the
contact does work it doesn't book (Re Y < 0, an unsymmetric three-port Y, a non-convex store). An
immobile species that nothing over the end node makes or takes is fixed charge and doesn't count. A
bath is a `'bulk'` end too (equilibrium-claim.test.js holds that at rest any admitted device is a
passive, reciprocal network).

**A pinned plate with zeroCharge `'neutral'`** is aligned once per compile where its end box is
neutral with every terminal at zero (definition.js `neutralPlan` finds what fixes each level there,
alignment.js solves for φ̂; their heads say what is admitted and what is refused).
- The reference is the end's own convention: only reservoirs at the end are made to agree. One
  elsewhere, holding the same species at another offset, leaves the device out of equilibrium at
  zero drive and the plate charged there, neither refused nor warned.
- A port that puts its own plate charge in the end box needs an explicit alignment.
- It works for Maxwell–Stefan mixtures with ε > 0, whose stores have no λ̃ term. In a strictly
  neutral one the closure's pressure enters the stores, so the end is `'bulk'`, which solves
  neutrality and volume together.

**Starts and jumps.**
- A terminal driven by a current or through R keeps its storage across a jump, so it passes no
  impulse. That includes another terminal's plate in its boxes (a port's window reaching the
  contact's end box): let move, its countercharge comes out as a current spike, O(h).
- `advance` from null, with a current or an R and a c0 written: the seeds, projected with each
  unknown V pinned at its V at rest with that terminal open (`diagnostics.start: 'seeds'`). A
  terminal that stores nothing (`chargelessTerminal`) isn't pinned: its V is algebraic, and pinned
  it would read wrong at row 0, so it's solved from its current's balance at the seeds. With no c0
  written, the device at rest with those terminals open (`'rest'`). Where that rest isn't found and a
  c0 is written, the pin is the voltage the c0's own levels give the open terminal (`seedVoltages`): a
  fuel that reacts away for good has no level at rest, and the run needn't have one. **Rejected: starting at the cold
  guess's V, or at the steady state behind R.** A plate then starts with an arbitrary charge.
- Where nothing pumps it, the rest is the run-down device (an axon's, its ions mixed).

**What each verb does with a drive.** Impedance at a held current excites δ(I/F) and reads Z = δV/δI
from the terminal's unknown; a point its pencil loses there (open circuit at low ω, the terminal joined
to the rest by a junction's leak alone) is read with the terminal at its voltage (`heldToo`). Behind R its
Y is per volt of the source. Stability freezes the drive:
at a held current a terminal-coupled mode is a pole of Z, a zero of the voltage-held Y(s). Branch
traces in a current (a voltage fold is then an ordinary point); behind R `to`, the step and dVds are
the source's volts, and points carry `source` beside the device's V.

Tests: drives.test.js, behind-r.test.js, jump-behind-resistance.test.js, junction-start.test.js,
grounding.test.js, cable.test.js, pinned-neutral.test.js, neutral-plate-ends.test.js,
terminal-cuts-work.test.js.

### Electrodes

A conductor is a material `{ conductor: { species, conductivity } }`: one charged carrier, no ε, μ°
or cRef, φ undefined inside. Its region is one cell (two where it's the whole device and has no port, so that a wire held at two voltages has a level to solve for) that stores nothing, its segments ohmic
channels, and its contact holds its carrier with no φ law. A face beside it is capacitive, with a
`zeroCharge`, or uncharged (`phi: 'neutral'`). In [the face's terms](#faces) k = 2: the metal's
plane carries the carrier's level and no φ of its own, and the middle gap holds C and the dipole
−zeroCharge. The metal's surface charge is one store, the carrier's excess at the metal's edge node,
booked in the electrolyte edge's Gauss row. It seeds 0, so a floating conductor starts uncharged.

**What the face can carry** (each channel dissipative, the carrier read on the metal's plane, ions
on the electrolyte's):
- Butler–Volmer, or Marcus–Hush–Chidsey with `lambda` in place of `alpha` (`marcus`,
  kernels/marcus.js).
- A reversible two-state law (`saturating`), at the edge node. It is refused across an analytic
  layer and on a face's sites: the draw assumes mass action's forward and backward rates, and its
  denominator isn't that.
- A surface (`surface`): species on the metal's Langmuir sites, each a level of the face's own
  block, its amount a lattice store. A reaction reads each at θ/θ₀ and takes θ₀^(m+R) (m the bare
  sites its transition state holds, R its surface reactants' Σ|ν|), which is Langmuir kinetics,
  forward ∝ θ₀^m. A reaction with no carrier is a chemical step (no `alpha`).
- Beside an analytic layer that factor scales k₀ inside the draw (`drawnOnSites`, draw.js).
  **Rejected: θ₀^(m+R) on the drawn rate,** as `sited` puts it at a port: the drawn rate isn't
  linear in its undrawn forward and backward rates.

**zeroCharge against a reference,** `{ E, vs: { equation, at } }` (definition.js `zeroChargeOf`):
the potential of zero charge against a couple in equilibrium in the solution at the composition
`at`. Without specific adsorption the layer is flat at zero charge and φ cancels, so it is a closed
form at compile. With an adsorbate it isn't flat: the conversion solves the face's triple layer at
σ_M = 0 in that solution, and the shift with composition is Esin and Markov's integral.

**In time.**
- A jump moves each conductor that a contact holds rigidly with that contact, so its ohmic drop and
  current carry across, and books its face's charge as the impulse. **Rejected: resolving the
  metal's RC** (~1e-14 s): there the electrolyte's φ̂ is lost to Gauss's rounding.
- Any other conductor (behind a port's conductance or a contact's resistance, or floating) keeps its
  charge: its face nodes' sum, their levels moved together (step-start.js `conductorIslands`).
- The face's store is signed, so the starting step and the error floor read its slope, not its
  amount, which is ~0 at zero charge.
- Gauss's rows beside a conductor are stepped as their change over the step: behind a metal the
  electrolyte's φ̂ is tied to the contact by h·g alone, which absolute rounding swamps at short
  steps.
- A driven terminal behind a conductor folds the metal's solved rows into its own (`terminalRows`,
  weight z), so its row reads the current at the face. Anything that pairs rows with slots (the
  storage form) must unfold it. A conductor that runs to an end with no contact on it, a battery's
  particle fed through a port, is folded short of that end (`terminalEnd`): a jump folds it whole, so
  that a reaction 1e15 times slower than the metal's conductance is still read. A steady state chooses
  (terminal-cuts.js `hostCuts`), by the least conductance: the fold short, through the last link; the
  fold whole, at the reactions; or, behind a resistance, the inserted species' balances in it too, the
  resistance alone. Each is wrong for some battery: read through the link a slow reaction is rounding
  (a rest 0.26 V off its curve), at the reactions a very fast one cancels (behind 1e9 Ω·m², 0.7 V off
  its source). Every channel's net weight goes into the row once: left to cancel from copies, the
  metal's terms round away the reaction between them. A time step folds short, and one that fails there
  takes the third (step-equation.js `hostEquation`), which says that the current is what the host stores:
  where the surface is full or empty the reaction conducts e^-38 of its usual, and the link leaves V to
  rounding. At a held voltage it is lithium's whole stretch
  that the slow reaction alone holds: where Newton fails there, the stretch is an island, fed though
  its group is whole (linear-analysis.js `islandsOf`, `fed`).

**The grid.** A charged face's current goes as a Frumkin factor of its diffuse drop, so its grid
error is far larger than its charge's, and `errorBound`, Newton's distance, doesn't see it.
`solution().electrodes` and `.resolution` give each face's edge cell over its local Debye length: an
indicator, at most 0.8·(edgeCell/λ_D)² of the current in the states checked. Refine hmin, hmax and
the ratio together to check.

Tests: electrode.test.js, electrode-draw.test.js, electrode-inner.test.js,
electrode-uncharged.test.js, conductor-reading.test.js, marcus.test.js, saturating.test.js,
surface.test.js, zero-charge.test.js.

### Bulk reactions and recombination

Mass action of any stoichiometry (radiative recombination is `'e- + h+ = 0'`), and on
`'e- + h+ = 0'` SRH and Auger per material (constitutive.js `srh`, `auger`). SRH's n₁ defaults to
the node's n_i (features.js `srhLevels`, a graded region's too) and p₁ = n_i²/n₁. A trap is two
immobile states joined by two reactions: each node keeps its own trap total, a closed compartment,
and a jump's projection keeps that amount.

- **Prefactors read concentrations, affinities read levels.** Under a statistics model a law's
  participants enter as ln(c/c_ref) = ζ − ex (statistics.js `inConcentrations`), while the affinity
  stays −Σν·η; SRH scales each emission by γ = e^(−ex) (`srhStat`). The same holds at a face, a
  port, across an analytic layer, for an adsorbate's exchange and a membrane's permeability
  (features.js `planeKinetics`). **Rejected: activities in the prefactor** (generalised Planck),
  which a lattice takes orders of magnitude from the documented form; the choice is argued in
  [device](definition.md#bulk-reactions). The one exception is a [host's insertion](#insertion-hosts).
- **Each law is written from its larger one-way rate,** so at a < 0 as n p e^(−a)·expm1(a).
  **Rejected: the forward rate × (1 − e^(−a)) throughout:** the forward rate goes denormal against
  an overflowing e^(−a) well before −700 RT.
- wiring.test.js holds every rate law's prefactor to its documented form and refuses a species
  channel that no judge covers, so a new law needs a judge there.
- A store straddles two nodes only where its record declares it (a conductor's surface charge),
  never because a shared tie merged the slots.

Tests: wiring.test.js, recombination.test.js, trap.test.js, statistics-seams.test.js,
reservoir-generation.test.js.

### Membranes and gates

A capacitive face between two regions is a membrane: k = 2, its planes the two edge nodes' (or their
layers'), the middle gap C with the face's dipole. Its displacement D = C·(φ_L − φ_R + dipole) is a
store channel between the two sides' Gauss rows, and each side's countercharge sits in its diffuse
layer, in series with C. Its links are equilibrium ties, conductances G, or GHK permeabilities P (SG
across the face, D/h → P), each optionally gated.

A gate is a state of its face: an unknown of kind `state` with a rate row of its own, relaxed by a
modulating channel at α(V)(1 − x) − β(V)x. A gated link's law is its base law times Π x^p. It
carries no gating charge, as Hodgkin and Huxley's don't. The cold start puts it at α/(α + β); a jump
keeps it.

- **A gate reads the membrane's own drop, −D/C:** the field its sensor sits in, and gauge-invariant.
  **Rejected: reading the bath-to-bath voltage.** Hodgkin and Huxley's α, β and C_m are fits in that
  voltage, so used unchanged they make another axon (its Hopf at 8.85 µA/cm², not the textbook's
  9.78). Translate them: midpoints and scales by the drop's share, C_m up so that it is the fitted
  one in series with the layers (the facade's `gating: { voltage: 'bath-to-bath' }` does).
- **Beside a strictly neutral side the face needs an analytic [layer](#diffuse-layers).**
  **Rejected: holding the countercharge in the edge cell:** the membrane's capacitance would be set
  by the mesh.

Tests: membrane.test.js, axon.test.js, hh.test.js.

### Diffuse layers

A strictly neutral (ε = 0) material carries no field, so each node's Gauss row is its charge. Beside
it a capacitive or conductor face takes `diffuse: { epsr }`: that side's countercharge becomes an
isotherm, exact multi-ion Gouy–Chapman for dilute ions (diffuse.js). The side gets a plane of its
own, a φ̂ in the face's block with its Gauss row. The excesses Γ_i are stores on the edge node's
balance rows and the displacement −q/F from plane to edge is a store channel; together they are one
grand potential's gradient, which the probe checks jointly. On an electrode σ_M + q = 0 at that
plane.

**conditions.js refuses a state where the isotherm isn't a model of the device** (its head derives
each), in solve, at advance's start and every accepted step, in stability and impedance, naming the
edge's ions, since a held current can thin the bulk until one fails:
- *the mesh:* the edge half-cell plus the layer must be positive definite on neutral changes of
  composition (for a z:z salt, h/2 > λ_D(1 − sech(zs/2))), else a storage coefficient is negative
  and a mode grows that the device doesn't have;
- *the bulk:* a semi-infinite layer is off by about 2e^(−2d/λ_D) in a region of length d (half,
  where two layers share it): past 1e-2, d < 2.65 λ_D;
- *curvature:* the isotherm is planar, so past λ_D·|A′|/2A = 1e-2
  ([cross-sections](#cross-sections)). The first-order terms cancel between two like layers.

Branch's points aren't held to these. An ε = 0 bulk has no displacement of its own in frequency:
`solution().neutralBulk` gives the onset, κ/ε.

**Reactions at the plane** (draw.js). Participants read their activities at the plane, c·e^(−zs):
Frumkin's correction. Each is also drawn across the layer, whose resistance K = ∫(c/c(x) − 1)dx is
in series with the reaction, so the rate is the root of one equation in r, unique and with the
affinity's sign where K ≥ 0. It's exact for a trace species; one concentrated enough to shape the
layer is drawn as if it didn't, and `solution().electrodes[].draw` reads how much that matters.
- **Rejected: drawing a participant the layer gathers (K < 0) with its negative resistance.** The
  factor can fall through zero. It's read undrawn: its level is nearly flat across the layer, so the
  face shows the plane's level, and the bulk is off by N·|K|/D, the layer's width. The draw's
  ratio N·K/(D·c) can be large (−25) while the level and the current are right.
- **Rejected: a bounded row for it.** It put the face's level up to 1 RT under the plane's, below
  every level the resolved profile has.

Tests: diffuse.test.js, electrode-diffuse.test.js, gathered-draw.test.js, layer-reach.test.js,
curved-layer.test.js, layer-guard.test.js, neutral-time.test.js.

### Inner planes and adsorbates

A capacitive face's side can take an inner plane,
`inner: { left | right: { C, adsorbates: { species: { mu0, sites, g, k, theta0 } } } }`: an IHP with
a φ̂ of its own, between the side's outer plane and the membrane or metal, its gap `C` a store
channel to the outer plane. The membrane's displacement and gates (or the metal's charge) then span
to the innermost plane, while links and reactions still sit at the outer one. The adsorbate is its
species in another state: a `level` unknown of the face, its amount a store (adsorption.js,
Frumkin), its charge in the inner plane's Gauss row, exchanged with its species at the outer plane
by a dissipative channel, so detailed balance is exact.

- **Rejected: booking the adsorbate's charge in the edge box.** The face's capacitance would depend
  on the cell's width.
- The charge conjugate to the cell's voltage is the membrane's at the inner plane, C·(φ_IHP − φ_OL):
  Maxwell's relation holds with that one.
- One adsorbate a plane, g > −4, and no inner plane on a metal's own side.

**A jump's projection on a strictly neutral device** (clusters.js, whose head is the reference).
Where charge channels close a set of Gauss rows that no terminal reads, kept amounts already fix its
charge: one row is redundant and nothing sets the current, so that row becomes current continuity, Σ
z·F. A current-held terminal whose boxes are held neutral has its boxes' continuity over *every*
species there, I/F = Σ z_i·F_i. **Rejected: reading it from the held supply alone,** which makes the
held species carry the whole current out of the box (right only where its transference number is 1).

Tests: adsorbates.test.js, electrode-inner.test.js, advance-jump-refusals.test.js,
floating-plate-jump.test.js.

### Ports

A port is an outside phase at a terminal's voltage acting through a window [from, to] of one region,
per area of electrode, `area` (m²/m³) times each node's share of the window (its box's overlap), so
the window holds a·(to − from) of electrode on any grid. At each node the record places a plate
store, C·(V − zeroCharge − φ), in the node's Gauss row, which is the terminal's charge, and each
reaction. The outside phase is one held level per outside species, outside every block, at z·(V̂ +
offset/V_T); its readback is the port's current.

- **Rejected: a window of no width.** It would take its node's whole box, a·C·h/2, a capacitance set
  by the mesh. At a point the host is a face.
- A window's end box counts even where a contact sets φ there: its plate's countercharge is in the
  contact's readback. Dropped, the plate is half a cell short.
- The port's voltage, driven by a current or through a resistance, is read across the window, so it
  is a border unknown. At a held current whose window blocks, its plates' charge is a conservation
  law on its own border row; cold, it starts uncharged.
- With three or more terminals there are no cut readings: impedance reads each at its readbacks.
- At a voltage jump the window's end box beside a contact that holds its ions charges at once, an
  impulse a·C·(h/2)·ΔV, O(h).

**Which C to give a pore.** The pore is one potential through its volume (Donnan's form), so its
ions' own capacitance F²Σz²c/RT per volume is in series with C. With x = 1/(aλ_D), the pore's volume
per wall area over λ_D, a slit's linearised Poisson–Boltzmann asks for 1/C = 1/C_Stern +
(λ_D/ε)(coth x − 1/x):
- a pore much wider than λ_D (x ≫ 1): the whole double layer, Gouy–Chapman's ε/λ_D included;
- much narrower (x ≪ 1, the Donnan limit): the Stern layer alone, the ions' term being the diffuse
  layer itself;
- near x ≈ 1 neither: 52% high or 24% low in the diffuse part.

The model is de Levie's transmission line while β = aC/(F²Σz²c/RT) ≪ 1; at high a and low salt
(activated carbon, CDI) it isn't, and `solution().ports` reports β. For a z:z salt of equal D at
zero charge it is exactly Z = coth(γL)/(κγ), γ² = jωaC/(κ + D·aC), which ports.test.js holds.

Tests: ports.test.js, advance-porous-pot.test.js.

### A port's links, gates, surface and wire

A port's other parts, on the same window.

- **A held level** (`'equilibrium'`) holds η at each node inside the window; it is no unknown, and
  the held box's balance is the port's supply. The grid has a node at each edge of the window
  (definition.js `portPlaces`, grid.js `regionCells`), since $`\hat\varphi`$ has a corner there. A node within 1e-2 of a cell of the edge
  is moved to it.
  - On a graded grid the edges that face another held level are laid out as a region's
    ends. Pads 10 µm apart on a gated film: with nodes at the edges alone the current is 14% off at 0.5 V and 32% in saturation, so laid out
    0.4% and 1.2%, for 114 nodes in place of 59.
  - **A rate link** through a window without gates draws through a strip of width $`\ell = \sqrt{Dc/k}`$, with k per RT of affinity
    ($`G RT/(zF)^2`$ for a conductance). Take c from c0, the fixed charge it balances, or cRef. Where the strip is narrower than the window
    or four local cells and shorter than the region, start at half (ratio − 1) of it, at most a tenth, inside the pad at that edge.
    With only a cell count, cells inside the pad can grow by 1.35 each step.
    Where the same species continues at the same rate and offset, split the cell at the join for separate drives without starting a layer.
    The region's length over `minCells` caps every cell. At a gate or facing a held level keep up to eight cells as a local minimum on a graded grid.
    Keep an aligned uniform grid. The same cells serve every drive, so a switch keeps every box's contents. See pad-rates.test.js for the cosh solution and the warning on coarse aligned grids.
  - **A gate's end** (`steps`: a plate whose charge per volt is over a hundredth of what c0 and the doping write) lies between two nodes a hair apart (1e-4 of the next cell),
    so no box is half under it. A neutral film's current is then exact there on any cells. With ε > 0 the film's charge follows the step over a Debye length, known
    before any solve from the plate's own C and area, and the cells start at 5(ratio − 1) of it: one Debye length at 1 V, at the default ratio.
  - **Rejected: one node at a gate's end,** half its box under the gate: the current past it is off by its cells' share of the drive, and the estimate read the
    half box, and the Debye layer inside one cell, as errors of up to 40% where there was 0.01%, and as nothing where there was 21%. **Rejected: a correction for it
    in the estimate** (`crossed`, to f5ebdcc3): right for a neutral film in its linear range, silent or false elsewhere.
  - **Rejected: snapping the edge to the next node:** first order in the grid (−1.6% to −2.9% on 2
    µm cells).
  - **Rejected: cutting the segment's link at the edge, $`\hat\varphi`$ there off the line between its nodes** (to 2.8). With an edge in each of two
    neighbouring cells, a uniform resistor's current was $`2\tanh(U/2)/U`$ of Ohm's at a narrow gap (U the bias in kT/e), whatever the cells.
  - On a carry's way, the old device sits on the new one's nodes, where its edges may have none: it holds the nodes
    inside, or the nearest.
  - Still first order: storage in the edge's boxes, half of each past it.
  - A window reaching an end node whose contact holds the species is refused: two levels one cell
    apart pass the grid's current. One short of the contact has a limit, the drop across the gap.
  - Where a held node is tied onward by an equilibrium link, the port holds every node the link
    ties. **Rejected: holding one end.** The tie stays a multiplier on a held level, and a voltage
    step stalls. Two holds on one level, two ports' or a port's and a contact's, are refused.
- **A conductance or an exchange** is a dissipative channel from the outside level to each node,
  w·k·(η_out − η), k = G·RT/(z²F²) or k. At I = 0 the outside still ties the window's nodes
  together: a large G, or a held level, shorts the window, and `solution().ports[k].shunt` says how
  much passes that way.
- **A bath** gives each linked species' outside level from its composition (ideal statistics, its
  region ungraded for it), against the port's V as its reference electrode reads it.
- **Gates** are states of each node's block, relaxed in V_m = φ − (V − zeroCharge). An axon is a
  strictly neutral axoplasm with its membrane a port along it, and cable theory comes out.
- **A surface** is a Langmuir lattice of sites at each node: each species a level of the node's
  block (a species index past the device's, conserved as a species is). A reaction is times θ₀^(m −
  αΔ) (adsorption.js `sited`), Δ the sites it fills going forward, m = max(Δ, 0), so forward ∝ θ₀^m
  and backward ∝ θ₀^(m − Δ); a chemical step (Tafel's) is the same with α = 0.
  - A step's change of a lattice store is exact: an ideal lattice's in closed form (statistics.js
    `latticeChange`), one with a curve of its own (Frumkin's, Redlich–Kister's, a measured table's)
    the root of its own equation differenced (kernels/path.js `occupancyChange`). What a store books
    is what its amounts say, so a battery's charge closes to rounding. **Rejected: after − before,**
    which loses ε of the amount: near saturation that is above Newton's floor and every step stalls.
    **Rejected: Simpson's rule along the step** for these, which takes the slopes to vary over an RT:
    a table's turn at each of its points, and near a flat stretch within 1e-3 RT, so that steps booked
    lithium no current brought (up to 6e-4 of the sites a charge) and Newton stalled on a slope that
    wasn't the change's. The other stores keep it, and take after − before where the two disagree by
    more than rounding (Debye–Hückel's, near its fold).
  - Known limits: a surface whose θ₀ a reaction sets solves to θ₀ ~ 1e-14; one whose sites nothing
    fills or frees only to ε/stepTol ≈ 2e-8, as its conservation law holds θ₀ in its amounts' last
    digits (advance steps it lower). A held-current step onto a nearly saturated surface with no
    capacitance beside it doesn't project; with the double layer it does.
- **A wire,** a port on a conductor, takes no window and only the carrier's link, G per area over
  the one cell, G/2 a half box. A contact that connects nothing is admitted there: a floating
  electrode.

Tests: port-links.test.js, port-surface.test.js, cable.test.js, wire.test.js, saltatory.test.js,
each beside the closed form of its device (port-rest-fixtures.js).

### Insertion hosts

A host is a φ-free conductor that also holds an inserted neutral species,
`inserted: { Li: { D, mu0, cMax, g } }`, Li⁰ = Li⁺ + e⁻ in the solid. Each node stores
c_max·vol·θ(ζ) (Frumkin's coverage), and neighbours exchange it by a lattice gas's hop (host.js),
Fick exactly at g = 0. It meets the electrolyte through a port's reaction `'Li+ + e- = Li'`: the
port is the electrolyte with its Li reference, its window the host's surface layer. In place of g a
species may take its measured OCV, `ocv: { x, E, muRef, z }` (ocv.js); μ° then shapes only the
activity the port's rate reads.

- The mobility θ(1 − θ) is an excluded-site transition state's. The thermodynamics doesn't imply it
  at g ≠ 0: another transition state gives another D_chem(θ).
- **Rejected: Butler–Volmer in the lattice activity alone.** Its exchange current grows without
  bound as the host fills (870× at θ = 0.999). The transition state takes a site, (1 − θ) per
  inserted Li (`vacant`), so it vanishes at both ends of the lattice. Detailed balance holds either
  way. Along a measured curve it still goes as e^{ζ/2}: a volt's drop in E is e^{19} in the exchange
  current, and a current set above such a cliff takes volts more.
- **Reading the voltage:** the port's V less the collector's is +μ_Li/F, rising as the host fills.
  An OCV against Li/Li⁺ is its negative, −(V_port − V_collector) + μ°_Li,metal/F.
- A held current's cold start keeps the host's c0, since its inventory's only way in is the current.

Tests: host.test.js, ocv.test.js.

### Statistics

A material's `statistics` are models in statistics.js, each taking its species' ζ = η − zφ̂ − μ°/RT
to c(ζ) and K = ∂c/∂ζ, the Hessian of a pressure, so K is symmetric: Fermi–Dirac (order ½ or 0), a
shared lattice, Redlich–Kister on its own sites, Debye–Hückel. A species' store reads the whole
model's ζ, its own first. Transport is Scharfetter–Gummel in μ̄, the excess ex = ζ − ln(c/c_ref) in
the drift (`sgStat`), so a level μ̄ carries nothing and the continuum flux is −(Dc/RT)∂μ̄/∂x. On a
grid that is second order, not exact as ideal SG is. The excess comes in the log domain
(`excessOf`), so a flux stays finite where c underflows.

- **Rejected: admitting a non-convex Redlich–Kister** and refusing the states inside its gap. With
  μ̄ the unknown its isotherm has three compositions at one level there, so no state can sit on the
  unstable branch. It's a property of the parameters, refused at construction (`rkConvex`).
  Adsorption's Frumkin coverage is the same solver.
- **Debye–Hückel's dilute branch folds** at high ionic strength, and a level past the fold has no
  composition. conditions.js refuses a state within 1e-6 of it (`dhMargin`), and a driver whose step
  crossed it says so. Short of the fold the law is first order, so a state with |ln γ| > 1 or κa > 1
  is warned of, which comes before any z:z fold. The bounds are on meaning, not accuracy. The cold
  start's φ̂ search scans at half a unit, since doubling steps jump over the window where every ion
  is short of the fold.
- An ideal e⁻ or h⁺ past a quarter of its c_ref is warned of (Boltzmann's c is 8.5% above
  Fermi–Dirac's there).
- A face's analytic layer is of ideal ions, so beside ions under a model it's refused
  (`layerIsIdeal`); a layer resolved in cells takes the model.
- **φ-free materials.** One that is strictly neutral with only neutral species, or any in a device
  that holds no charge (`uncharged`, whose ε then reads 0), has no φ̂: its contacts take no φ law,
  and a face between two is its links alone. A pinned face beside an ε = 0 side with charged species
  is refused, as its countercharge would have nowhere to sit.

Tests: statistics.test.js, statistics-seams.test.js, bath-statistics.test.js, crowded-layer.test.js,
uncharged-device.test.js.

### Graded regions and band data

A region's `grade` gives a species' μ°, c_ref and D, and ε, as profiles { x, values } in device x:
μ° and c_ref read at nodes, D and ε at segments' midpoints (definition.js `gradedAt`, the one
reader, a face's edges too). A graded c_ref enters Scharfetter–Gummel as its ratio across the
segment, in the drift and on the right end's activity, so a level μ̄ still carries exactly nothing;
it's for ideal and Fermi–Dirac species only. `fixedCharge` may be a profile too: a box holds its
node's value, so a step at a node is off by half its jump times the box, and one between nodes is
exact. data.js's head gives each band number's source, whether it was opened, and how to use another
n_i.

Tests: graded.test.js, data.test.js.

### Cross-sections

`geometry` (shells about a centre r₀, or `{ area: { x, values } }`) gives the grid a cross-section
A(x) (grid.js `applyGeometry`): each box holds ∫A dx, and each segment's transport acts through its
length over ∫dx/A, which makes steady diffusion between two nodes exact for any A. The records carry
it two ways:
- a channel with a rate law takes a `scale`, the cross-section its per-area rate acts through.
  layout.js scatters ν times it, never the affinity, and keeps the declared ν as `stoich`, which the
  conserved combinations (integer) and the process checks read. So a rate stays per area.
- a store at a face or a contact takes A in its parameters (which keeps a diffuse layer's Gibbs
  relation with its charge).

Currents, supplies, charges, amounts, an `I` drive, a series `R` and the impedance are then totals
(per metre for a cylinder); concentrations and a face's rates aren't. A may vanish only at an end
whose contact connects nothing. Flow is planar only.

Tests: geometry.test.js, curved-layer.test.js.

### Flow and mixing

**Flow.** A region's `velocity` (uniform, toward +x) carries every mobile species by exponential
fitting, the Péclet number vh/D in the drift (`sgFlow`), so the steady profile is exact between
nodes at any Pe. Advection exchanges free energy with whatever drives the liquid, so its channel is
`driven`, and its law splits r·A exactly on its fitted profile: r·A + v·I = (D/h)∫c·η′² ≥ 0 is
dissipation and v·I the pump's work (`carriedPower`). probe.js `flowSplit` holds that to 16ε of the
terms summed, the sign being rounding's near rest. **Rejected: splitting at the mean level's
concentration,** which is second order in the grid, tens of percent off on 8 cells at Pe 40.

**Mixing.** `mixing` (D_mix) is one coupled group per segment over the mobile species, projected to
carry no current, zero at a level μ̄, and D_mix exactly for a neutral species. Its projected drive
is written without the cancellation that e_i − z_i·q has.

Both are under ideal statistics. Tests: flow.test.js.

### Light

`light: [{ name, material, makes, from, to, toward, flux, alpha | rate }]` is a declared source:
Beer–Lambert, or a uniform rate. Each node's channel is `driven`, at a constant rate, and takes what
is deposited in its box, so the light makes A_entry·Φ·(1 − e^(−τ)) on any grid and through any
cross-section, τ the sum of α × length over the materials that take it in [from, to]: `absorbs`, one entry for
a number `alpha`, one for each of `alpha: { Si: … }` (any other material is transparent to it). Two sources of
one material each don't know of each other, hence `definition.beam-twice`; the map is also how an author says
that two colours of one flux are meant.

- **The call's multiple is a drive** (`light: 0.5`). The drive sample holds one for each source after
  the terminals' entries (`layout.drives` in all), and assemble.js multiplies the rates of the channels
  whose `lamp` is that entry. So whatever evaluates a model at a state's sample reads the state's light,
  and code that makes a sample of its own must copy those entries: an array cut to the terminals makes
  the rates NaN, not light 1. The records don't change, nor the model's key: a state saved before light
  was a control loads, at light 1. `controls.light` is left out where every multiple is 1.
- **Dark is another set of conserved amounts.** Where a light at 0 was all that made a species, the model
  is read through a view (`model.at(controls)`: the same layout and key, `facts` without those columns),
  and a state's `targets` are its view's. `stateModel` and `atCall` return the view; a transient's whose
  light moves is the whole model, as its laws hold lit or dark. **Rejected: the lit facts at light 0:**
  the steady system is singular in that species.
- **A light that jumps is a corner, no jump** (advance.js `relight`): nothing is stored in it and it
  makes no net charge, so no algebraic row reads it. The state stands, with no projection and no
  impulse, and the steps restart.
- **A statistics model changes nothing in it**: the channel's rate is constant, and what is stored or
  recombines reads the model.
- **There is no stimulated emission or band filling in it.** Detailed balance with the light
  (Shockley and Queisser's) appears only with a radiative recombination you add.
- **The ledger** (probe.js `ledger`): at a steady state, what the light brings in at the levels of
  what it makes equals the dissipation plus what leaves each terminal, to rounding. That is an
  identity of the balances, so its content is each channel's r·A ≥ 0; and the input is the
  generation times the quasi-Fermi splitting, not the photons' free energy. A reaction's fixed
  participants (a solid, a gas at its μ) put a constant in its affinity that no level carries,
  booked as that reservoir's input, `fixed: …`.
- About equilibrium the light obeys reciprocity (Lundeberg and Koppens, arXiv:2011.04311, Eq. 9),
  which consistency.js `checkReciprocity` holds to rounding. An off-affinity slope or a pair split
  between two nodes breaks it.

Tests: light.test.js, light-control.test.js, reciprocity.test.js, fixed-participants.test.js,
light-homotopy.test.js, light-off.test.js.

### Starting profiles and Maxwell–Stefan

**Starting from a c0.** A region's c0 per species is a number, a table or a function of x (the
facade takes no function), read at each node.
- `solve` from null keeps a sealed stretch's total, a diffuse layer's excess counting 0: the layer
  forms from its edge's ions, so the inventory is c0's whichever start converged.
- `advance` from null projects onto each node's seed ([starts](#drives)). Its cold guess,
  `coldStart(…, { seeds: true })`, already sits there: each seeded store at its seed by its law's
  inverse, local neutrality counting seeded charges (not in a diffuse layer's edge box, whose excess
  is what follows φ̂), and two stores sharing a row where they hold their seeds' total. **Rejected:
  guessing a seeded store from its neighbours,** by a reaction's zero affinity or a stretch's one
  flat level: a trace starts tens of RT off and the projection's Newton climbs an exponential.
- A region whose c0 is charged where it must be neutral is refused, naming the node (definition.js
  `c0OffNeutral`; the projection has its own guard for a raw call).

**Maxwell–Stefan** (stefan.js, whose head derives it). `maxwellStefan: { closure, D: { 'A|B': Đ } }`
replaces a material's D with a concentrated mixture's transport: every species takes part and every
one moves. Per segment a species has two channels: its diffusion, a coupled dissipative group in the
volume frame, and what the lab's motion carries of it, a driven channel whose work is the closure's
pressure. `closure` is `{ total: c_T }`, a gas at uniform T and p, or `{ volumes, solvent? }`, a
liquid, Σ v̄_i c_i = 1.

- **Levels are full potentials.** The ideal stores under a volume closure are Flory–Huggins athermal
  mixing: each potential is its store's level plus v̄_i·λ̂, λ̂ = p̂ − c_T. A liquid where two
  species or more take room has λ̃ = v̄_max·λ̂ as an unknown at each node, its row uniform
  mechanical pressure; so a contact, a port or a face holds the potential the species has.
  **Rejected: leaving λ̂ out of the levels:** 1.2% of a lithium cell's dissipation was booked to the
  pressure. Two reservoirs at two pressures are refused.
- So "ideal" for a liquid is ideal per unit volume: a salt's thermodynamic factor is 1 − φ_e +
  φ_e·v̄_e/(ν·v̄_S), near 1 for a small salt in water and 3.2 for sucrose at 1 mol/L.
- **Rejected: the matrix's frame** (Newman's, the solvent's potential from Gibbs–Duhem). It's
  another thermodynamics than the solvent's own store, so the gap was booked as flow work at v = 0,
  and picking the matrix as the neutral species of largest v̄ took sucrose for water's solvent.
- **Rejected: the solvent's frame** (`frame: 'solvent'`, the named species standing still): a closed
  cell relaxed at the true rate over the solvent's volume fraction, whichever gas was named.
- **The closure is a row per box, the velocity an unknown per segment.** Summed with v̄ over a box's
  balances it makes v step by the volume the box's sources make. An end whose contact holds every
  species that takes room is open, else closed; a face is closed. One open end sets v at the closed
  one. Two: v = 0 throughout (no drag is modelled, so a volume source there is refused). None: the
  region's compression, one border unknown, keeps every species conserved; the last box's closure and
  free species go in the border too, since their interior pivot would be rounding. A liquid's
  compression past 1e-6 and a gas's past 1e-2 are warned of; a gas's is its pressure's relative rise.
- **The free species** (the matrix, else the unheld neutral species taking the most room) is the one
  a start's closure sets. A c0 may leave one species out; with all given it must keep the closure to
  1e-9.
- **A solvent that alone takes room** has its balance fed by the velocity alone, every term
  vanishing with v. row-floor.js lends that row the velocity's resolution by the rounding of the
  rows that read it. **Rejected: lending it those rows' floors,** which left a port's water and the
  bath's 40× apart.
- The ambient pressure is the solvent's pure liquid's, p̂ = 1/v̄_S (the one neutral species taking
  room, or the one `closure.solvent` names): where a sealed region sits and where a bath's levels
  are written.
- With ε > 0 the pressure carries the Maxwell stress too, so a liquid where two species take room is
  refused there, as is holding, passing or reacting a lone solvent short of an open end.
- The mass frame's law is built but a device in it is refused: each box's mass is then a conserved
  combination per node with weights that aren't integers, which facts.js can't find.

Tests: c0.test.js, cold-starts.test.js, haynes-shockley.test.js, stefan.test.js,
stefan-frame.test.js.

### Transients

`advance.js` integrates a held drive or a waveform with variable-step BDF2 (or backward Euler),
restarting with a BE step at the call's start, a breakpoint or a jump. Its head is the reference for
what `rtol` promises and how; this section is how the pieces fit and what was tried.

| Piece | Where |
| --- | --- |
| one step's rows, the audits after it, the readings' equation | step-equation.js |
| its Newton | step-newton.js |
| the projection at a start or a jump | step-start.js, clusters.js |
| a store's change over a step | storage.js |
| a terminal's current from the state | state-current.js |
| each potential's largest motion, for its tolerance | excursion.js |
| where a step met a condition (`until`) | until.js |
| where the energy goes (the kit's `dissipation(r)`) | energy.js |

**The rows.** A balance row is a·ΔS − b·ΔS_old + h·F; every other row keeps its own units. A store's
change is a stable finite difference (a dilute amount times `expm1`); only the Jacobian uses its
derivative. Before a step is accepted, conservation, Kirchhoff, each stretch's and process's budget
and the flux cuts are audited with the same time weights. A budget allows each reaction what a level
change of `levelTol` moves its rate (else a trap's capture, its one-way rates ~1e16 times its net,
is refused at every step), and each store what the last correction moved it by, with that move's
rounding.

**Closed charge clusters.** On a short step one Gauss row of a closed cluster becomes its charge
continuity (clusters.js). With every terminal at a voltage it reads the charge rates alone.
**Rejected: feeding the computed previous charge increment back into it:** that increment is
round-off, and the row divides it by h. With a driven terminal it keeps the history term.

**A jump** projects Gauss, ties and closures in one Newton solve at kept amounts; where that fails,
the refusal says what reaches the drive instead (a ramp, or solve's state). `state.impulses` has each
terminal's charge.
- What it ends in depends on the drive and the kept amounts alone, so where Newton runs out the drive
  goes there in parts, each projected from the last (`across`): a depleted channel's contact node under a
  stepped gate overshoots to e^30 of its electrons, and one Newton comes back 1 RT an iteration.
- Its Newton starts with a held contact box's φ̂ moved with its held levels, and caps an iteration
  by the largest change of a store's input. **Rejected: capping the potentials' change:** a jump
  moves them all together while the kept amounts fix each ζ, so a 50 V jump would crawl.
- A call of no duration with a new drive returns that projection, t0⁺; by 0, then on, is the one
  call.

#### Gauss's rows as their change

Read absolutely, a Gauss row rounds at ε_mach of its box's charge. At steps far below ε/σ, and on a
jump, the mode that shifts φ̂ by δ and each level by z·δ changes no amount and is held by ε alone,
so that rounding moves it by about ε_mach·Δx·ℓ/λ_D² RT, ℓ the distance to the held end: above
Newton's floor on an electrolyte 1e5 Debye lengths long. So Gauss's rows can be stepped as ΔF, the
changes in field and stored charge since the step's start, with the start's residual F(x₀) carried.

- **When.** Always beside a conductor, and in the projection and the steps after a jump. From the
  first step of a state no step produced (a solve's, a cold start's, a carry's). Elsewhere after the
  ordinary rows stall or an audit misses, and then first on later steps and later calls
  (`state.history.gaussFirst`; `diagnostics.gaussRetries`, `gaussFirst`).
- **Rejected: repairing the residual,** F(x₀) + ΔF. It puts one rounding of the absolute row into
  every step: twin starts 1e-16 RT apart end several times the promise apart. Carried, they agree.
- **Rejected: beginning a chain's next call, a start's first step or a carried state's on the
  ordinary rows.** Each takes the residual to its rounding once, past the promise at a tight rtol.
- **Rejected: ending the form once the steps outgrow ε/σ.** The ordinary rows stalled again or took
  their floor.
- A step the form misses is halved and retried in it. After a second miss before any accepted step,
  misses past a tenth of the steps, or a fixed step's, the call goes back to the ordinary rows and
  says so (`advance.gauss-fallback`): their rounding is no truncation, so the carried error can't
  see it.
- **The allowance.** The carried residual is a rounding of the row where it was last set absolutely,
  and a later state's floor can fall under it (an interface passing its zero of charge). So a state
  carries each row's largest floor since then (`state.gaussAllowance`), and a restart is held to
  that. **Rejected: qualifying a start against its own floor:** a chain then refuses a state the
  call before returned. A solve's, a cold start's or a projection's state brings none. In DAE terms,
  drift-off is bounded, not projected away.

Tests: advance-gauss-floor.test.js, advance-carried-gauss.test.js, advance-rest-roundtrip.test.js.

#### Step control and the error

- **Milne's device is the default** (`errorEstimate: 'milne'`): a BDF2 step's error from the trial
  against a quadratic through the last three samples, one Newton solve a step where two half steps
  (`'halves'`) take three. The first three steps after a start, a breakpoint or a jump, and every BE
  step, use halves.
- **The gap is taken in the stored amounts,** where BDF2's error is, and passed through the step's
  factor, which gives the potentials their share. **Rejected: the gap in the unknowns,** which
  misread it (a limit cycle's phase drifted 3× as fast). It's read as 1.5 times the step's local
  error, what a step commits at equal steps. **Rejected: with BDF2's memory of the last step's error
  in it:** the controller sizes the next step from this one's alone, and chattered.
- **The terminals' check is on the charge passed,** ΔP = (hI + bΔP₋₁)/a, which errs as a state does.
  **Rejected: on the currents:** their differencing bias changes with the step ratio, at every
  landing of a record, and their round-off goes as 1/h. **Rejected: on each reading's error at
  the trial less its estimated error:** half the work, but a CV's zero crossing came back several times its scale.
  The check's floor weighs each row's rounding by the terminal's Ramo weight, how much of a charge
  there the terminal's own answers ([reading a current](#reading-a-current)). **Rejected: the
  ledger's floor, unweighted:** at a tight rtol it set the steps and the error stopped falling.
- Under `'halves'` the current check counts the two solves' round-off floors in its scale.
  **Rejected: subtracting them from the gap:** the ratio then jumps from 0 to several over a factor
  of 2 in h, and the control chatters.
- **Potentials and amounts are held to κ·rtol a step, κ = √rtol,** since BDF2's accumulated error
  goes as the 2/3 power of the local tolerance; **currents to plain rtol,** since a charge gap over
  h is already second order. **Rejected: κ·rtol on the currents too:** the steps then go as
  rtol^(−3/4), not rtol^(−1/2). **Rejected: trying each call at κ = 1 first** and keeping it where
  the carried error allowed: it saved a few percent at loose rtol, cost 16% at 1e-6 and came out
  less accurate. **Rejected: a κ per row, from its carried error:** it tightens after the error that
  misses.
- **An amount of either sign has no scale of its own.** A plate's charge, an electrode's and a diffuse
  layer's excess pass through 0, where rtol of them is nothing, so each is held to at least (rtol + atol) RT
  across its capacity, the slopes it is a function by: as tightly as the potentials that set it. A law says so
  (`signed`, or `excess` beside an amount that isn't). **Judged against itself,** an excess at rest on an
  uncharged plane read millions of times over, and the call ran again at a thousandth of rtol.
- **The carried error.** Each step back-substitutes BDF2's defect through its own factor, so a
  linearized error comes along, through cuts, jumps and calls (`state.carried`) and through carry().
  It judges each current at the end and at each landing, each floating V, and the returned state;
  past twice a scale the call reruns, and past three it refuses (a current, a V) or warns
  (`advance.state-error`, a state). An error carried in over 3× can't be rerun away: where a reading is
  over by what came in, this call's own share within 3×, it warns (`advance.accuracy`) up to a tenth of the
  current or V_T, past which the linearized estimate isn't taken at its word and it refuses. **Rejected:
  refusing there always:** a page stepping a decay in forty frames was refused at the 34th, 16 µV off.
  (What came in can reach a current only later in the call, from slow parts of the state, so a rerun carries it alone
  whatever it reads at the start.)
- **A small current after a large one.** What was made of its error while a current was large outlasts the current, and no rerun
  cuts it: on the double-layer template under a square wave, 2·10⁻⁷ A/m² in a record that reaches 37, refused at 3.4× the scale. So after the reruns a
  current over its promise is returned all the same, with `advance.accuracy`, where the error is within 3·rtol of the largest current
  reported at that terminal: this call's record, and the calls' before (`state.carried.largest`, a peak hold like a potential's excursion); or of one that passed
  between two reports, up to a tenth of the reading. On twelve calls the page fuzzer found refused, the estimate was within 15% of the error a run at rtol 10⁻⁶ shows on nine, 1.6 times it on one, and
  far over it on two, read a rounding after a jump, which refuse still. **Rejected: that largest as the promise's own scale,** which would loosen runs that keep it now.
- **A rerun that fails** (its steps follow a current's e-folds, or are cut by a share) leaves the run before it, where that one
  stands: within 3×, or with an error that can be said. And a cap a rerun left for the next call is dropped where that call fails under it.
- **After a kink** the BE step carries its halves' Richardson, and the first BDF2 step takes its F̈
  inside the step. **Rejected: the Taylor defect, or one through the breakpoint's rate:** each
  counts a relaxation the step damps as truncation, hundreds of times the truth. **Rejected for that
  BDF2 step: the halves' Richardson,** which over-reads a smooth decay.
- **A reading's error is ∇I·E,** or the difference I(x) − I(x − E) only where the gradient's own
  rounding would show. **Rejected: the difference always:** 10 to 16% more work for a recorded
  trace.
- **A step the audit of a cut misses,** its rows converged, has lost an island's level to rounding,
  and is retried on summed island rows. **Rejected: halving it,** which no shorter step mends. A
  stalled adaptive step is halved; a stalled fixed one takes the island rows too.
- **What local control can't see:** a limit cycle's phase grows as t, and a growing mode stepped
  over at long steps is damped. Where a call ends near a steady state after following an oscillation
  into it, it asks stability() there (`advance.unstable-rest`). The outcome travels with the tracker
  (`state.history.wobble.checked`) until the state could have changed it. **Rejected: checking once
  a call:** a frame loop then solves for the rest state every frame.
- `concentrationAtol`, the excursion weight past 40 RT, and the zero-crossing scale Z are in
  advance.js's head. Excursions are kept by class of reference, not by terminal: rows × classes a
  step, where a myelinated axon has 162 ports at one voltage.
- **Where a budget may stop a run:** on an accepted step, its own ledger returned (a turned-back attempt writes over it), and not where the
  clock already reads the next knot, half a grain before it. Nor, for up to 2,000 steps, among steps collapsing to 128 grains of the segment's
  own clock: the refusal they come to names its reactant from this call's trail.
- **A wave's knot within 16ε of a call's end or start is that end, or that start** (api.js `ends`): a frame's clock counts one way and
  the wave's another, and the few ticks between were no segment to step in. But no nearer than a quarter of the wave's shortest
  stretch (a 20 ps pulse at 1e4 s is eleven ticks, and was lost in a frame of 0.1 ms), nor for a state between ticks, which no such sum made.
- **A frame that begins on a knot** (`promise: false`) restarts with BE at the step its state proposes
  (`history.next`), as a knot inside a call does. **Rejected: from `startingStep`:** the smallest box's crossing
  time, 1e-12 s on a 0.1 nm grid, and 26 doublings a frame. A knot the drive goes straight through is none:
  inside a wave (api.js `corners`), or between two frames (`straightThrough`, against the last step's slope).
  **Rejected: a jump's first step at that length too,** falling back where its halves refuse it: at a
  voltage's jump they nearly always do.
- **A rerun's cap goes on with its state** through later calls, jumps and all. What it saves is reruns:
  the carried estimate judges every call, so a chain without it still keeps its promise, at 2× and a
  rerun every few frames. **Rejected: ending it at a jump,** where the next decay begins: frames after a
  let-go then reran up to 34 times in 150. It holds no current whose decay is over by its next reading
  (`overBy`): held there too, a call on to rest took 2 to 7 times the steps.
- **Its count of e-folds, E, shrinks as the currents grow,** by the factor they grow by: what the error was is
  that much smaller beside them. **Rejected: a sum since the last jump alone.** A slider's ramps are no jumps,
  so under the promise every swing added to it: a supercapacitor's frames went from 317 steps to 5,000.
- A rerun that caps every step, and would need more than `numerics.maxAttempts`, isn't run without a
  `budgetMs`: the refusal says what it would take.
- **`promise: false`** (a demo's) is per-step control alone: currents from each step's ledger,
  record times read from the step's interpolant, no carried error or rerun. Its state is a promised
  call's *start*.

#### Reading a current

Each held terminal's current is read from the state, not from the last step's storage difference
(state-current.js): with Kᵀλ = ∂T/∂x, K the step's matrix at h = 0 and T the terminal's stored
charge, I/F = Σ g·R − λ·F, the discrete Shockley–Ramo theorem. So neither 1/h nor a repaired Gauss
residual enters. The step's own reading, which closes its charge ledger exactly, stays as `ledger`.
- Where K is singular, each row the trajectory solves as a rate is read as one (a conductor's empty
  node, a closed cluster's continuity, a floating gate's window). A terminal that stores nothing has
  λ = 0.
- Where every other terminal is a source, Kirchhoff gives the last one's current exactly.
  **Rejected: its Ramo weight there:** the carried error's linearization needn't keep the device's
  charge zero, and an open circuit read thousands of times its scale.
- λ is factored on the reading form's own plan (`useReading`). **Rejected: a step form's plan:**
  that expires the step's last factor, which the landing's resolution needs.

#### The step's Newton

It is `step-newton.js`'s head: an accepted trial hands on its evaluation, and only the correction
Newton would stop on is refined.
- **Its floor counts as convergence only where it would otherwise run out of iterations,** the rows
  having passed for four and the corrections stalled under min(1e-6, 1e-2·κ(atol + rtol)).
  **Rejected: at the first three such:** a slow linear tail (an open base's, 0.26 an iteration) was
  taken for a floor. A projection's Newton has none.
- **It starts from Milne's quadratic predictor only where the last one beat the linear start.**
  **Rejected: always:** on a steady hold the quadratic amplifies a floating level's rounding.
- **`chordFinish` is off by default,** though it saves a third of the factorizations. It can certify
  a point a fresh factor wouldn't, where the Jacobian moved since the last: a cell held past its
  fold ran on to −163 V instead of saying V diverges.
- What depends on the model alone (symbolic parts, plans) is made once and leased to one live call
  at a time, since a plan's bind expires the operator before; a nested call makes its own.
  speed.test.js pins that the results are the same to the bit.

#### When a step fails

An adaptive step tries these in order, and the first that passes its rows and audits is the step:
1. island rows, if a step at this drive has needed them, or Gauss's rows as their change, if the
   call is in that form. A miss there rejects the step, until there have been too many (above);
2. the ordinary rows, each driven terminal's read at its cut;
3. island rows, if the rows converged and the audit at a cut missed;
4. Gauss's rows as their change, if Newton ran out of iterations at rounding, or a storage audit
   missed. A pass keeps the call in that form.

A step that still fails, or whose error is too large, is halved. The exception is a start's first
tries (the opening): where a shorter one reads no better, the step is grown instead, as what it
reads is then its own rounding, which goes as 1/h. Only once the call gives up does it
look for a reason to name (a carrier run out, depletion.js; a voltage with no steady state).

#### Stopping at a moment

`until`'s conditions are watched on the numerical solution itself (until.js): a trial step that passes
its own checks and ends past a level isn't accepted but taken over from its start, to end where the
readings' polynomial puts the crossing, until the reading is within a hundredth of its scale. So the
state returned is a step's, its history and carried error as at any call's end. One retake does on
most steps.
- **The trial is judged before the state it reaches.** That state may be one the device can't go to (a
  lattice full), which a cutoff is there to avoid.
- **A sliver is avoided, not mended:** where the last three readings put the crossing under 2.2
  steps off, two even steps reach it, as for a record's time.
- **A budget waits for a search under way.** Cut there, each frame of one attempt would begin it
  again.
- **The stall rule counts progress toward the moment,** by the readings' mean rate, where that is nearer than
  `by`: in a call of hours every step before a surface fills is none.
- **The moment's error is its time's.** Where V dives, a δt of microseconds is most of E: E's part along
  the trajectory, ẋ·δt with δt = E_V/V̇. Where E puts a reading past 2× its scale and E less that part
  doesn't, the state is judged and carried as the trajectory's at its moment, and
  `stopped.timeError` is the δt. **Rejected: judging it at the time alone:** a lattice's cutoff 1 ms before
  it filled was 59× over for 0.07 ms, and the reruns that tried to mend that stalled. Not under a
  drive in time, whose clock the shift would be against.
- **The side a condition is watched from is the run's, not the call's.** It travels on the state (`state.watched`) with
  the last readings, so a frame that ends within rtol of a level is still on its way there, and only a stop stands at its
  level and has to leave it. **Rejected: telling a stop by its distance:** within a scale of the level, as a stop is, a
  frame loop's cutoff was disarmed whenever a frame happened to end there, and so was one call's by a lamp switched on.
  A start no call watched stands at a level within a hundredth of its scale.
- **A current on a ramp is read with the ramp's slope, and only where the step moves V enough.** C·dV/dt of a step in which V
  moves by its last digit, or not at all, is rounding: 1 V ramped at 10 mV/s moves by one in some 2e-14 s, and a run told to stop
  at −C·dV/dt/2 stopped in its first step. A held terminal's current is read over a stretch in which C times V's last digit is a thousandth of it (`blurOf`, C taken
  as 10 F/m² and the porous plates' own), and stands as last read until then: at 1 V and 1 V/s, 1 ns. **Rejected: judging the step by how far V moved:** a hold written
  `0.1 + 0.2` after 0.3 has a slope too, of one digit a second, and the discharge on it was never read. And the capacitance read from the step's own equations: a metal's end passes it
  through the state, and it reads as none. A frame that begins a tick of the clock past the corner makes a jump of that tick's rise, and is read on as no jump.
- **A current's side is read at the end of the step after a jump,** where its terminal is held at a voltage: at the jump itself it
  can read 0 or anything, a metal charging in 1e-19 s. Behind a resistance it is (source − V)/R there, and Kirchhoff gives
  one terminal more. A light's jump moves none.
- **Several conditions in one step:** the first met at its end may hide another that was met before and left again, so each
  other's polynomial is looked into once, up to the crossing found.
- What isn't caught: a peak past the level by under a scale, inside one step. A fixed step that can't be taken
  refuses, as without `until`.

Tests: until.test.js, cuts.test.js, and `npm run cuts` (bench/cuts.js): one random experiment, cut many ways.

#### The clock

The facade refuses a positive `by` that can't move the clock, or that rounds by more than 0.1%, and
names `retime(state, t)`, which moves every time a state carries. The cutoff guards a pulse's
length, not accuracy. Step ends within 4ε|t| of a breakpoint or the end land on it, or within a thousandth
of the step where that is less. A breakpoint under half a step before a landing has its own reading judged,
since the reading after that sliver carries the sliver's coarse resolution.

Otherwise what the clock reads doesn't matter to a run (late-clock.test.js: the same doubles moved to zero give the same
steps). At 100 s two times closer than 1.4e-14 s are one, and a fast device steps by a few of those. So:
- Steps run on the segment's own clock, `tau` from its `origin`.
- A waveform is linear between knots, and is read on that clock, as the line between the segment's ends. Read at the
  rounded time, its rise over a short step was percents off, and from 1 s a junction's triangle wave took no first step.
- A record's row is read where the run has come to it on that clock. One `time` reads part of a tick early waits for the step that gets there,
  and a budget doesn't stop before it has.
- A call that stops between two ticks hands on `state.clock`, `{ reads, origin, since }`, and the next goes on in the segment. The
  drive it finds is the line's at `origin + since`, not at `time`; `onLine` tells that from a jump.
- **Rejected: the rounding alone** (`time` and a remainder): `tau` begins near zero in every frame, finer than one call's, and a run whose
  steps collapse, a held current's past Sand's time, is followed twice as far before it is refused (185 one-attempt frames for 90).

What does depend on it is what is said in absolute times: a `to`, a knot, a record time are as good as their doubles, and a
repeating wave written late has a period rounded to the grain. (And to a tick, how long a current's scale is held past its zero,
and the turns an oscillation is told by.)

**Where the energy goes** (energy.js, whose head has the identities). At a state a step reached, input =
dissipation + out + what the stores take up, Σ Ξ·D_h X, to rounding, since D_h X is what the rows balance.
Each accepted step also adds its powers to the run's sums, carried in `state.energy`, with the recursion
that sums a charge, so the run closes too; there the stores' change of free energy is a state's, and what
the formula leaves between the two is `stepError`. Every advance pays for it: about 3% of its time (up to
6% where its steps are cheapest, under `promise: false`), and one vector of the stores' last changes in
the state, a tenth of it.
- A new store needs nothing here if its law gives its slopes and its record its row and Gauss row: its Ξ
  is read off those, and its share of `stepError` is a quadrature of the slopes.
- The book closes whatever that quadrature gives, since it enters `stored` and `stepError` alike. What
  checks it is that ΔF is a state's: round a closed path it is 0 (energy.test.js).

Without external work BE dissipates the model's free energy; BDF2 can raise it on a step. Fixed
steps (`step`) take no promise. Use `maxStep` for a feature of a drive function narrower than its
sampling.

Tests: advance.test.js, advance-promise.test.js, advance-milne.test.js, advance-voltage.test.js,
advance-states.test.js, advance-kink.test.js, advance-crossing.test.js, advance-current.test.js,
state-current.test.js, reading-lost.test.js, excursion.test.js, advance-promise-off.test.js,
advance-rest.test.js, energy.test.js, speed.test.js.

### Steady solve

`newton` is one run and returns a certified state or a reason; `solve` is the policy around it. Both
are in steady.js, whose head has Newton's tests and the identities each result passes (Kirchhoff,
each stretch's balance, slow processes, one flux along each stretch, no slow part, below).

**The order solve tries,** each stage only where the last failed:
1. the supplied state;
2. cold (start.js), then its retries: from the held terminal's V in place of a floating one's; a
   floating single-ion contact's V matched to its ion elsewhere; a reaction's levels from the c0
   seeds; a far compartment by the ion that crosses to it; its face planes balanced (`balancePlanes`:
   ferri/ferrocyanide's double layer); concentrations mixed linearly between two
   holds; φ̂ by neutrality where a reaction set a charged level (`neutralStart`). A frozen answer
   starts once more with its planes balanced too;
3. a ramp from equal voltages, or from the definition's own drive, taking island rows where it
   stalls;
4. all of that on island rows, where it was refused (by an identity, or a stall) after a first
   probe failed;
5. homotopies in the light, then in the faces' zero-charge offsets, then a march in V to a held
   current or a load line;
6. the last resort (`lastParts`): where a run at these controls passed every row and an identity refused
   its state, Newton on from that state with each slow part (below) on a row of its own;
7. `lastly`, only where no start was found, or a held current's ramp stalled with nothing used up:
   at its source's voltage, a walk from the state given, in densities, from its other end, a walk from where
   it does solve cold, the march again from any start that solves;
8. once certified, a refinement where the finish doesn't bound the state (`bounded`).

**The cold start.**
- A terminal whose V is an unknown starts where its levels put it (`floatingVoltages`): the open
  circuit of the reactions that chain to it first, a sealed inventory's last, as only a held current
  conserves that. **Rejected: starting it at its source's V, or another terminal's** (now the
  fallback): tens of RT or more from its couple. Where no steady current can pass it (facts.js
  `forcedCurrent`), its V is its source's.
- Where a stretch's two holds span three decades, the mixed start goes first. **Rejected: the plain
  one first:** linear levels mix concentrations geometrically, and a trace's level starts far enough
  off to stall Newton. The refusal then names the staged route (edit and carry from a larger trace).

**Nothing to look for.** A combination of species that every reaction, exchange and free current keeps, and that a
held current or a light feeds at a net rate, changes for ever whatever the state (`noSteadyState`, from facts.js's
conserved combinations, the dark device's for a light: `fedCombinations`). It's exact, so it's asked first, in a few
milliseconds: `steady.charging`, `steady.filling`.

**The last retries** run after a refusal alone, so nothing that solves moves by a bit, each within a share of work
(`TRY`). Work is the factors' Σ m³/30 and a pass over the rows for each solve, refinement and iteration, which a Newton
run's time follows within about a factor of two where iterations alone are 36 apart between devices; a thousand passes
are some 0.35 ms. Some 220 answers they had found on 18,000 solves (bench's families to 2 V either way and at currents
and loads, a page's sliders, random film stacks), and what each had needed, in thousands of passes:

| try | answers | half by | 9 in 10 by | the most | its share |
| --- | --- | --- | --- | --- | --- |
| at its source | 8 | 400 | 2,300 | 2,300 | 2,500, its walk 2,000 since its last step |
| from the state given | 25 | 200 | 1,300 | 2,900 | 1,200 since its last step |
| in densities | 122 | 30 | 700 | 24,000 | 700 |
| from its other end | 17 | 16 | 20 | 460 | 500 |
| from elsewhere | 38 | 170 | 450 | 670 | 1,200 since its last step |
| the march | 10 | 600 | 990 | 990 | 400, or 2,000 after a ramp |

**Rejected: one cap on them all,** 1,500 iterations: densities spent 5,000 to 20,000 of these before a walk that needed
200 had its turn, and a true refusal took seconds. **Rejected: going on to the others where a walk from the state given
stalled:** twice in 18,000 that found an answer, off the state's branch and at 2,600 and 24,000.
- *Densities* (`densityStep`). A minority carrier's level climbs an exponential: an injected flux is
  constant while the conductance that carries it off grows as the density, so Newton's δ is the flux
  over a conductance 1e20 times too small, and scaled to the cap it freezes φ̂ with θ at 1. Each level
  takes ln of what its density would change by: past one e-fold up, and down, where a level tens of RT too high would
  come down one an iteration. φ̂ takes
  λδ. **Rejected: a walk in V alone,** what a person does by hand: it needs a drive that solves, and at
  some settings none near does. **Rejected: a fall of up to 10 RT where a density below zero is asked:** that is φ̂'s part of
  δ overshooting, and the level runs away from its root; it falls one e-fold.
- *At its source* (`atItsSource`). Behind a resistance that no steady current can pass, V is in no row
  to better than Kirchhoff's resolution times R, a tenth of a volt at 1e9 Ω·m² with every check
  passing, so those are solved held, and no other retry is for them.
- *The walk* starts at the state given (`fromState`), so the answer stays on its branch; cold (`fromElsewhere`), at
  the open circuit, which a device finds by itself, then at shares of the way from equal voltages, then half a
  volt to a side. A step that passes takes Newton 7 iterations, and 97 in 100 no more than 12, so it has 12 before it's
  taken in densities. **Rejected: 50,** on stiff cells the whole share, with densities' 11 behind it. One whose rows pass
  and whose stretches don't balance goes on from where it is (`lastParts`), before the same step is tried from elsewhere.

**The march** runs where the ramp stalled before a hundredth of a held current, and at any fraction
behind a resistance: a wide gap's junction is 0.3 V from its rest at 1e-4 of its current. Where
Newton won't land from the step that crossed, it closes in at held voltages by false position.

**The ramp.**
- Each step's Newton starts on the line through the last two accepted points. **Rejected: from the
  last point alone** (now the fallback): a contact's held levels jump and the interior's don't, and
  Newton's first correction of that exponential residual is e^Δ − 1, not Δ. A transistor's ramp took
  132 stages for 10.
- A step that fails is halved from the step *taken*. **Rejected: from the step asked for:** clipped
  at the target, it's the same trial again.
- A step that ran a species toward zero concentration sets a ceiling, tried once more from just
  below it.

**Newton's exits.**
- *Stagnation:* 56 iterations in a row (or a quarter of `maxIterations`), each with a row failing
  and its step cut to 1/16 or less, over which the worst residual didn't halve. The longest such run
  that went on to converge is 28. **Rejected: stopping runs whose full steps keep moving a level,**
  too: one converged after 140, and nothing local tells it from one whose root is at infinity.
- *A rounding floor:* six full steps, every row passing, whose corrections undo each other, are
  taken only on the last iteration and leave the state unbounded. **Rejected: taking it as soon as
  it's met,** which Kirchhoff can refuse by chance at an equilibrium.
- A factor that fails is retried at other exchange budgets (1, 8, 16); a refused direction at a
  state with islands goes to island rows (the summed balance of a region only leaks connect), and
  the run keeps them.

**A slow part** is a set of species balances, each inside its row's tolerance, whose sum the channels
crossing it can't explain: a film behind a barrier at μ° + 60 RT, its B and C joined fast and fed at 1e-18 /s,
where every older check passes and B sits wherever the start put it. `slow-cut.js` asks, after them, whether the
rates can be moved, each within the width it's known to, so that every balance closes at once. First it carries
the rows' residuals to held levels along the widest channels, a spanning forest taken leaf by leaf, some 1 to 2%
of a warm solve; where a way is too narrow, it eliminates the channels widest first in integer stoichiometry, and
a row that then fails is the part, with its weights. Its weighted balance goes in as an island's row and Newton
goes on, one part after another (two barriers hide two); where that run fails, `solve.slow`. A conservation law's row is left out of the question, its balance being the
others' to imply. A state the check can't decide carries no `errorBound`.
- **How long the part takes** is its amounts over what a unit source moves them by, one more solve on the
  last factor: 1/(k + D·e^−H/L²) for the film above, to 14 digits. The result says it (`solve.slow`, a warning
  past a year): the state is the device's, and nobody will see the device reach it.
- **Not a check: a long `advance`.** It loses such a film near the film's own time (ROADMAP).
- **Where an older check sees the imbalance first** (Kirchhoff, a stretch, slow processes), the same repair is
  the last resort, from the state refused, 100 iterations at most. It turns four in five of those refusals of
  random stacks into answers. It finds no state where there is none: 300 devices drawn without one (past a
  limiting current; made or lit in a sealed film; ions or holes with no way out), each with slow films in it, are
  refused as before. **Rejected: the whole policy again with it on:** two refusals in 200 more, at the price
  of a second policy on every one.
- **The promise is judged more sharply than the state.** The last correction is as blind to a part's level as the
  rows, so a bound read off it can be false. The same question is asked at widths far under a thousandth of the promise,
  and a part that fails there takes the bound away until the refinement has solved for it. **Rejected: at a tenth of
  the promise:** each flux's width counts both its ends, and a film beside a richer one was 27 times further off
  than its widths said.
- **Rejected: the elimination on every solve.** With complexes in every box it was a seventh of a warm solve.
- **Rejected: skipping it where the state has an `errorBound`.** A film's level was 15.6 RT off under one of
  2e-8, on island rows: the islands a strength finds needn't be the part.
- **Rejected: adding up a part's rows unweighted.** Where 2 B ⇌ C is the fast one, the sum still holds its rate;
  weighed 1 and 2 it cancels.
- **Rejected: the state's own islands beside the part from the start.** Four stacks of the first eighteen stalled
  that converge without them. One of 192 needs them, and is refused.
- **Rejected: correcting each row by its pivot alone.** One stack in a hundred was left undecided, a feed spread over
  a film's boxes read as one box's. Spread by width as well, none was.

Tests: slow-cut.test.js, which holds random stacks of films to an elimination of their network that never
subtracts.

**What an ok result promises** is `state.errorBound`, 2·`stepTol`: every potential within it of the
steady state. It's given when the last correction was solved on rows that see every island's level
and the finish was quadratic (a contraction of 1e-2 or less, or a correction under 1e-3 of
`stepTol`, or a single one on a probed factor). Otherwise `diagnostics.unbounded` says why and solve
refines once on island rows. It's an estimate of a contracting iteration, not a proof, and can't see
a level that a factor which failed its probe misses where no island is found. It says nothing of the
grid.

At a strictly neutral bulk contact a held current can conserve an ion pool, the held end's half-cell
included. A current read at a cut may only sum balance rows that a conservation law has left in
place.

Tests: solve.test.js, steady-bound.test.js, rounding-floor.test.js, cold-starts.test.js,
cold-electrode.test.js, cold-held-current.test.js, floating-start.test.js, galvanic-start.test.js,
light-homotopy.test.js, hbt.test.js, solve-work.test.js.

### The grid's error

`grid-error.js` estimates how far each reading of a steady solution is from the continuum's, sign
and all, from the solution and the factor Newton left (its head has the method). `grid-voice.js`
says it: a solve's warning `grid.error`, cold or from a state (api.js `withGridError`), and `check(r)`'s `gridErrors`.
A caller passes an observer under the symbol `ACCEPTED` (steady.js); Newton calls it at each state
it accepts, with the live factor, and the solve returns the same bits with one as without.

The continuum's solution U put into the grid's equations leaves a defect τ = F_h(U), so the
correction e = U − u solves J·e = τ, and a reading R is off by τ_R − R′·e. Two arrays hold what the
grid misses, both true minus grid: b per channel and a per store.

- A box's integral of $`f`$ misses $`(h_R^2 - h_L^2)f'/8 + (h_R^3 + h_L^3)f''/48`$: a store's
  amount, a bulk reaction's rate. A fixed charge's table and a light are integrated exactly.
- A segment's flux, at drift $`P`$ in $`kT`$, misses
  $`h^2\psi'' W N - \lambda h s - (\tfrac18 - W)h^2 s'`$ at its middle, with
  $`\lambda = \tfrac12\coth(P/2) - 1/P`$, $`W = \lambda/P`$, $`s`$ the species' sources there and
  $`\psi'' = z\hat\varphi''`$, from Gauss's law, or in a strictly neutral region from
  $`\sum z_i c_i + \rho = 0`$ held at every point, with $`c_i' = -N_i/D_i - c_i\psi_i'`$.
- A displacement misses $`-h^2 q'/24`$. A law at a point (a face's, a contact's, a plate's) misses
  nothing.
- **What else bends the drift** adds to $`P`$ and $`\psi''`$. A statistics model's excess,
  $`\mathrm{ex} = \zeta - \ln(c/c_{\mathrm{ref}})`$, is straight across a segment on the grid, and its $`\mathrm{ex}''`$ is
  the nodes'. A graded $`c_{\mathrm{ref}}`$ adds $`(c_{\mathrm{ref}}'/c_{\mathrm{ref}})^2`$. A flow adds $`-vh/D`$ to $`P`$, and $`v D'/D^2`$ to $`\psi''`$.
- **Through a cross-section** (`shellDefect`), with $`a_1 = A'/A`$, the flux misses a further
  $`N h a_1 \lambda + h^2 a_1 s\,(\tfrac18 - W - \lambda^2)`$, the displacement
  $`+h^2 a_1 q/24`$, $`\hat\varphi''`$ gains $`-a_1\hat\varphi'`$, and a box's moments are $`A`$'s. A graded $`\varepsilon`$ or
  $`D`$ (`gradeDefect`, $`d_1 = D'/D`$) is taken at the middle, and what is made does not grow with it:
  $`N\,[h d_1 \lambda - h^2 d_1^2/12] + h^2 d_1 s\,(\tfrac14 - 2W - \lambda^2)`$, a light's $`s`$ included. A flow's Péclet number
  over a graded $`D`$ is $`v\int dx/D`$, not the middle's $`vh/D`$, which moves $`P`$ and the flux's driving force alike.
- **A port** spreads its rates and its plate's charge over a window: a source and a charge like a
  bulk reaction's, each share's moment over its box's part of the window, and integrated (`sourceDefect`)
  in the segment where the window starts or stops. A plate's charge answers $`\hat\varphi`$ as an ion's, so in a
  strictly neutral region it joins $`\sum z_i^2 c_i`$. Where a port holds a level nothing is missed: its
  supply meets what is made. The corner $`\hat\varphi`$ turns at the edge of such a window is at a node, so no segment has it inside.
- **Across a gate's end** the ions jump, between two nodes a hair apart (grid.js `steps`): each side's slopes and curvatures are its own,
  and that cell adds nothing.

A channel's end adds $`+\nu b`$ to its row and a charge $`+z a`$ to its Gauss row, held boxes
included; the rows are packed as Newton packs its residual (`makeRowPlan`'s `pack`), so an island's
row or a terminal's cut sums the transfers that cross it. A law's row takes $`-\sum w a`$.
**Rejected: leaving out the held boxes' defects:** a held box's balance and a pinned φ's charge are
readings too, and the whole answer can be there (a cubic potential over its fixed charge is exact at
every node, with both plates' charges off).

**Conserved amounts.** The target is the solved state's own amount (`'kept'`). With `cold: true`, or where the
state still holds what a cold start takes from c0 (`holdsSeeds`: a slider's solve from one), the
estimate also counts what the seeds miss of the definition's c0, which no reading of the final state
shows, nor a carry to a finer grid. An amount kept within one box (a trap's states, fixed sites) is
the definition's at every point, so its defect is the integral over the box against the node's
value, and the rates its sites take part in go with it.

<a id="a-rate-inside-its-cells"></a>**A rate inside its cells** (cell-rate.js). Across a depletion layer carriers go as $`e^{\pm\hat\varphi}`$, and a
recombination rate up and down again within a cell or two, so no parabola through the nodes has its integral. The rate is read along each
cell instead, each carrier on the profile its own flux implies, bent by the cell's charge and by what is made there, and at
the levels the estimate corrects to: a first solve for $`e`$, the rates at $`u + e`$, a second. On a silicon junction whose depletion layer is five cells wide
the total is 13.36% low and said 13.35%; on two cells, 23.84% and 23.82%; with the parabola, 1.8% and 40% too high. In a cell longer than the
layer it holds (one end neutral) $`\hat\varphi`$ bends over the layer's own width, from its drop and the charge that can't move, and is flat beyond. A wafer
without a grid has its whole depletion layer there. Of 206 such silicon diodes' currents over 2% off, 201 are said to within a quarter, and one the wrong way
(with a parabola over the whole cell 49, and 89 the wrong way). **Rejected: the width from the two nodes' mean charge:** about half the error. **Rejected: reading at $`u`$:**
half an RT of $`\hat\varphi`$ moves the peak by a cell, and the sign came out wrong. **Rejected: the potential of the cell solved again** (`solveCell`)
for the parabola under it: the same to three digits. A trap's states don't move, so their rates aren't read this way.
A level held by a port has no unknown, but the carrier still moves. The reaction and the material give the order of the
concentration inputs even if every hole level in a base is held. On the 66-node transistor in grid-voice.test.js the box at
520 nm alone accounts for 15.71 A/m² of recombination. The grid puts the base current 2.19 A/m² high and the estimate agrees.

**What its numbers are worth** (`trustOf`). It is first order, in two lengths at the region ends
that carry charge: `bow.end`, h²|ρ|/ε, how far a node's charge bends φ across its cell (kT/e), and
`bow.debye`, h over the node's Debye length. Over the pages' and stress devices' cold solves, where
both are under 1 nine readings in ten are within a fifth of the error. So: a number under 1, "at
least" it to 3, words past that, or where `largest` (the largest level or φ̂ correction) passes 1
RT, but for a carrier's level in a depletion layer (`starved`), which bends no field. In words alone `grid.error` speaks past 1% where `largest` is under 3 RT and nothing else is amiss (a transistor in saturation, a diode in reverse: its sign, and its size to within a half, held in all 17 tried). Where a larger `largest` is all that's amiss it speaks past 2.5%: on random devices driven hard, all 122 states put 2.5 to 5% off were over 1% off, 114 over 2%
(4 times finer grids; most were liquid junctions), and 34 of 83 put 1 to 2.5% off were right to 1%. With a layer of charge inside a cell, only past 5%. **Rejected: `bow.end` alone:** it shrinks with
the drive and a layer's relative error doesn't. A depletion region's `bow.inside` does no harm. A
reading that is the small difference of two parts' errors can have the wrong sign before any of
these.

<a id="a-neutral-salt-running-out"></a>**A neutral salt running out** (`grid.depleted`, conditions.js `thinned`). The estimate is linear, and
where a current empties a wall node its level is many RT off: no number, and a step isn't
judged by it at all. There the field goes as 1/c, and Scharfetter–Gummel's constant one passes too much: for a
binary salt's blocked co-ion, $`N h/D = (c_0 + c_1)\ln(c_1/c_0)`$ where the solution has
$`2(c_1 - c_0)`$, unbounded as $`c_0 \to 0`$ (first order in h at a limiting current). How much is exact
without the field: Nernst–Planck summed over the ions is
$`\sum c_i' = -\sum N_i/D_i + \rho\,\hat\varphi'`$, $`\rho = -\sum z_i c_i`$ the charge that can't move, so what a cell's $`\sum c_i`$
moves by beyond that is the salt it has misplaced, and its share of $`\sum |N_i| h/D_i`$ over the region, E, is
$`1 - I/I_{grid}`$ where the region limits the current. That's to three digits over 360 states of
random binary salts against the closed form, and to 6e-4 (the fine grid's own) on mixtures and a cation-exchange membrane.
Salt sealed in has its mean held where a bath
holds an end: what is lost at one end moves the whole profile, and the current is off by a further
$`1 + d/2\bar c`$ (d the lost concentration, $`\bar c`$ the mean), up to twice the error: to a tenth of itself on a
battery's electrolyte. A refusal's limiting current is the grid's less that share (`gridPasses`). A terminal limited by something
else is off by less. Said only where the salt halves or more within a cell: where it thins more gently the same sum
is no size for a reading, and a current can be off the other way.

**A concentrated salt** (`liquidLoss`). In one strictly neutral, planar Maxwell–Stefan liquid with no
fixed charge or sources, let the electrodes pass the same one ion, or put a bath at the rich end.
At steady state only that ion passes. Its supply is its lab flux N, and the sole solvent S is
stagnant even when volume moves. Write q for total ions, s for solvent concentration, t = q + s,
u for the solvent's partial molar volume and D for the passing ion's pair diffusivity with S.
Interionic friction cancels in the sum. Equivalently, use the solvent's own equation with its
pressure term. From poor to rich,
$`dG=-t\,d\eta_S=(ut-1)\,dt+dq-q\,d\ln s=|N|\,dx/D`$.
Integrate along the line joining each cell's (q, s) endpoints. This is exact for a binary salt,
where s is affine in q. For several ions the path can bend. The cell's shortfall d is what
the flux asks for less this integral. Keep its sign, since even the same 60% drop can give
either sign (depleted-cells.test.js).

A bath holds the rich end. For sealed salt, restore the mean by taking R off the rich end of G.
The excess of $`\int(q-\bar q)\,dG`$ is about $`\sum (\bar q-q_{mid})d`$ by the trapezoid.
Equate it to $`(q_{rich}-\bar q)R-R^2/(2G'_{rich})`$, taking q linear in G there at fixed
composition ratios. Then $`(\sum d+R)D/(|N|L)`$ estimates the grid's share, neglecting
the depleted end's shift near the limit. A transient, a moving solvent or several passing
species need other accounting.

**A sealed salt under current** (`grid.salt-end`, `saltVoltage`). In a transient, even where the
flow test is quiet, the missing drops can be large beside what is left at the poor end. For an
ideal z:z salt let q be total ion concentration and d the signed missing rise in q across a cell,
from poor to rich. With the fluxes frozen, restoring those rises at fixed mean takes
$`a=\sum (1-x_{mid}/L)d`$ off the poor end, x measured from there. The weight follows by
integrating the linear correction through the cell and its full height beyond. Near the wall
the blocked ion has little flux, so the potential contributes a second log of the salt to the
passing ion's level. The voltage loss is roughly $`2 V_T a/(|z|q_{end})`$. Fluxes and storage
change too. This is a scale for that frame, and from $`a/q_{end}=0.6`$ up even the logarithm
is too nonlinear to quote a size.

One homogeneous planar neutral layer without fixed charge, flow, mixing or sources, with the same
one ion reversible at both ends. Judge the end being drained when it has under half the salt of
the other end and the blocked ion carries at most a tenth of the current in the adjoining cell.
Warn above both 5 mV and 2% of the voltage magnitude. At 9.6 s on the battery template's 300 A/m²
run the scale is 14 mV and the diffusion modes give 15 mV missing. Refine throughout the layer
and replay the drive, since errors from many cells and earlier frames reach the end.

<a id="a-reactions-peak-on-few-cells"></a>**A reaction's peak on few cells** (`peakOf`). Across a depletion layer a recombination rate goes as
$`e^{\hat\varphi}`$, up and down again, and [the rate inside its cells](#a-rate-inside-its-cells) is read for all but a trap's. For a trap's the
sum of its boxes' corrections, each taken positive, over its total tells where the number is no size: past 2%, of 37 random devices
whose estimate put a flow over 1% off, 27 had the size wrong by over a quarter, 10 of them the sign too. So there,
if the estimate puts any flow over 1% off, and past 10% in any case, the warning is in words alone and `gridErrors` is null. What a port spreads counts from 15%, where a flow is put off (an axon on
cells as long as its length constant), and a rate pad from 25% even without that estimate. On just two nodes a pad has no second
difference to measure the curvature. There 3.5% suffices (with two single-cell pads a cell apart, each transfer length 1.5 cells,
the box corrections are 5% of the supply and the current is 3.3% high).

A device with a term this has no defect for declines whole and names it: Maxwell–Stefan, eddy
mixing, a host, a port on a conductor, a cross-section that bends inside a region, a grade that isn't one straight
line, a table of fixed charge or a light through a varying cross-section.

**Known to read low:** a corner of a fixed-charge table inside a cell of a strictly neutral region is taken as spread over the whole cell. A membrane whose charge falls
twelvefold to a point and back is 2.6% off on the default grid and said 1.0%. With a region that ends at the corner, and so a node there, it is 0.07% off and said so.

**When it's made.** The facade makes it when `r.warnings` is first read (api.js `warnedLater`): it is a quarter of a short warm
solve, and a curve's points are read for their currents. It uses the factor Newton left if the device still has it, else one
more Newton step from the state.

Tests: grid-error.test.js, grid-kinds.test.js, grid-voice.test.js; how well it does,
[reliability](reliability.md#accurate-in-space).

#### A layer inside one cell

Where either size passes 0.5 in a region's end cell, `wall-cell.js` solves the cell again instead of
expanding it, and the next cell in if that one passes too (two at most at each end, two left
between). All the device outside sees of a cell is each species' two hat moments and its flux, since
Gauss's law against $`1 - x/h`$ and $`x/h`$ is

```math
-\hat\varepsilon\hat\varphi'(0) = -\hat\varepsilon\frac{\Delta\hat\varphi}{h} - \int_0^h \Big(1-\frac{x}{h}\Big)\frac{\rho}{F}\,dx , \qquad
-\hat\varepsilon\hat\varphi'(h) = -\hat\varepsilon\frac{\Delta\hat\varphi}{h} + \int_0^h \frac{x}{h}\,\frac{\rho}{F}\,dx ,
```

the grid's own two rows with the moments where it has $`h c_i/2`$ (the hats sum to 1, so they keep
the inventory). `solveCell` finds them from the two nodes' concentrations and the drop, with each
ion's flux constant:

```math
c_i = e^{-z_i\hat\varphi}\big[(1 - s_i)\,a_i(0) + s_i\,a_i(h)\big] , \qquad a_i = c_i e^{z_i\hat\varphi} , \qquad
s_i(x) = \int_0^x e^{z_i\hat\varphi} \Big/ \int_0^h e^{z_i\hat\varphi} ,
```

by Newton on Poisson's equation, $`s_i`$ brought up to date at each step, a tridiagonal solve on a
graded mesh.
- **Rejected: the equilibrium profile,** every $`a_i`$ from the wall, which needs no mesh. A current
  through the cell makes its moment at the inner node wrong by $`O(h^2)`$, more than the expansion
  misses on a fine grid.

The cell's terms then depend on the correction $`e`$ itself, since its ends move (`swapCells`). It
takes out what the expansion had there (half-moments, displacement, the flux's bow, but not its
sources) and puts in the cell's values at $`u + e`$ less the grid's. All of it changes the
device's equations in a few places only (a low-rank change), so one solve on the live factor for
each leaves a small dense Newton, its unknowns how much each place is changed. If that fails, the expansion stands.
- The node the two meet at keeps its other half-moment, from a parabola through the kept nodes
  alone. **Rejected: leaving it out,** which reads about half the error.
- A reaction's rate, or an adsorbed layer, at that wall is taken at the corrected wall. **Rejected:
  its tangent alone,** off by 1.7 times where the grid's current was 3.5 times high.
- **Rejected: judging such a device by its kept cells' length over the Debye length,** which
  predicts nothing. Its trust is 'about' while the charge bends φ there by under 3 kT/e (`bow.past`)
  and no kept node's ln c moves by 1, else 'none'.

A region stays with the expansion if it has a graded property, a table of fixed charge, a species
that doesn't move, or under four cells. A bulk reaction is read [through every cell](#a-rate-inside-its-cells), a
swapped one too.

The split by segment, with both ends' moments and the kept half, is Astra's (OpenAI Codex), who
proved it for the linear layer; taking the cell's nonlinear solution at its own moving ends, and
scoring it on devices it hadn't seen, is Neon's (Google Gemini).

Tests: wall-cell.test.js, stress-electrode-grid.test.js.

#### A layer only the signal charges

A plate at its zero of charge holds no layer, so nothing above or below sees one, and its capacitance is
all in the response. signal-layer.js reads the response instead. At each end of a region that screens on
the grid it finds the layer's elastance $`S`$ (V/C) twice, from the middle of the region to the wall: the box
scheme's, each half-box's $`dq/d\varphi`$ at its node and the field even between them, and the continuum's,
$`\varphi'' = \kappa^2\varphi`$ slab by slab, $`\kappa^2`$ an exponential across each cell. On even cells the first is the
second over $`\sqrt{1 + (h/2\lambda_D)^2}`$. With $`q`$ the charge the response puts in the layer, Cohn's theorem gives what
moving each elastance does to the whole,

```math
\frac{\delta Z}{Z} = \sum_{\text{layers}} \frac{i\omega\, q^2\,(S_\text{exact} - S_\text{grid})}{Y} , \qquad
\frac{\delta\lambda}{\lambda} = \sum_{\text{layers}} \frac{q^2\,(S_\text{exact} - S_\text{grid})}{\sum \delta\bar\mu\,\delta n}
```

($`q`$ per volt; the mode's denominator is twice the free energy it stores). It is exact however large where
all the current goes through the layer in series, and to first order where some goes around it (a reaction
beside the layer). Past 2% the result warns `grid.debye` with `signal: true`, its `kind` the layer's sort as ever, sized, at the frequency it is
worst, and no layer is named twice: one the state's own caution speaks of is left to it. It takes the levels flat across the layer, so it is right where the
layer at the state is weak. **Rejected: judging the end cell's length alone,** as `describe()` does: it would speak at every
frequency, of a layer behind a small capacitance or a reaction that shorts it, and say no size.

**Where the signal enters a pad.** With one terminal excited, impedance.js reads the response's drop across
each ungated conductance, in RT. For a cell of length $`h`$ with end drops $`a,b`$, the grid's excess
loss in units of RT is, to leading order,
$`k A h (|a-b|^2/6 + (h/\ell)^2 |a+b|^2/48)`$.
The first term is the trapezoid's excess over a linear drop squared. The second is what the drop saves
by bending between its ends, from $`u''=u/\ell^2`$ with $`\ell^2=Dc/k`$ (the two nodes' mean concentration).
Over 1% of the drive's apparent power, one `grid.error` names the largest contributor. This is a scale for
a resistive line, not a correction to the complex impedance. Storage, competing paths and large changes in
concentration can all upset it. See pad-mesh.test.js.

**How far a signal penetrates.** `signalFront` reads the complex changes in flow through the first two cells at a surface.
For a uniform diffusion line their ratio $`r = \delta N_1/\delta N_0`$ satisfies
$`(1-r)^2/r = i\omega h^2/D`$. At magnitude 0.65 the grid's impedance, the exact one divided by
$`\sqrt{1+i\omega h^2/(4D)}`$, is about 8% off in the complex plane. Scale the frequency to that limit and
the first spacing to a fifth of $`\sqrt{D/\omega}`$. On graded cells both are estimates.
Require a fall in amplitude over 40% and a lag (sine over 0.4), to leave steady leaks alone.
Compare the power scale of that flow, its amplitude squared over the local conductance, with a tenth of
the terminal's apparent power. Where a plate covers the end, count the first half-box too, whose current
relative to the first segment grows as $`\omega h^2/(2D)`$. A large resistance in series can hide the error.

Tests: signal-layer.test.js, charging-front.test.js.

#### Screening charge in a wall box

conditions.js also reads layers directly, for `grid.debye`. A run of nodes with net charge above 1%
of gross is a layer. At a wall (a pinned or capacitive contact, a capacitive or conductor face) the
end box can hold the whole screening charge under that threshold, so Gauss gives the wall
displacement $`Q = D_{1/2} - q`$ from the first segment's displacement and the box's charge, and
`boxFraction` $`= -q/Q`$ past 1% counts it. A cell wider than the Debye length with that fraction
within 1% of 1 is `boxed`.

A second test applies at rest in a planar, uniform, ideal electrolyte at a blocking wall (no fixed
charge, flow, mixing, ports, sources or reactive walls). The pressure balance gives the charge the
computed ion profile supports,

```math
Q_\Pi^2 = D_b^2 + 2\varepsilon RT\sum_i (c_{i,w} - c_{i,b}) ,
```

$`b`$ a node halfway along, and $`|Q|/Q_\Pi > 1.01`$ (`pressureRatio`) warns too. It sees grading
beyond the first cell. **Rejected: omitting $`D_b`$:** overlapping layers then read as an error. The
sum is written in $`c_{i,w}=c_{i,b}\exp(z_i t)`$ with the linear term apart, to keep small
differences. The warning's `error` stays the empirical cell law.

A small step's front can be the entire reading: 1 mV on a silver electrode, or the current that charges a pore.
So its size isn't asked (`trapped`). Compare the first flow with those of the same species along the region
and with the others at that surface. Keep it above 5% of both and clear of round-off. Salt that carries no current counts, being what a contact supplies.
A resistance in series hides a front, as in a thin salt film or a car battery at 260 A. So what the first cell dissipates, or half of it would at the rate the surface
takes the species, has to be 3% of the device's. On the docs' devices the fronts that mattered had 6.6% and more (a WO₃ film 1 mV off its voltage, its current 5 times too large), and those that didn't (under 0.3% off) at most 1.3%.
Where a plate covers the end and its neighbour, what the ions carry together must fall too: two cations changing places in a full pore charge nothing.
There the end's own half-box charges first, and the first cell can look idle just where the grid is worst. With a resistance in series or a layer beside it, what comes through the end is known from them
(`throughOf`): the line beyond would dissipate $`I^2\cdot 2\sqrt{Dt/\pi}/\sigma`$, and what this grid's leaves out of it is what the 3% is asked of, the ends of one device together. In `impedance()` the grid's line has the closed form $`1/\sqrt{s+s^2/4}`$ for $`1/\sqrt{s}`$,
$`s=i\omega h^2/D`$, and the difference is weighed against the whole reading (signal-layer.js `missing`): a pore read 2 times too large behind 0.3 µΩ·m² said nothing.
What a light makes beside the end and lets out through it is taken off first, for a steady one isn't a front. So is what a reaction makes, for a small step: a bath whose H⁺ and OH⁻ are written a little off water's own product draws them for ever. What says so is the storage:
a box that fills with what is made in it is a front all the same. What reacts in the bulk isn't counted in the device's dissipation either, being in series with nothing.
The flow is the whole one, so a small step on top of a standing current through that end can go unsaid.
At early times the share reaching the next cell grows as $`Dt/h^2`$, so its square root gives the scale for a finer grid.

Tests: grid-layers.test.js, drift-grid.test.js, grid-front.test.js, charging-front.test.js.

### Linear stability

`stability(model, state, options)` finds the finite modes of $`-Jv = \lambda Mv`$ at a certified
steady state with its drives frozen (stability.js's head is the reference). Each mode has `lambda`,
an `error`, a right `profile` and a `left` covector in the physical row order with
$`y^\mathsf{T}(J+\lambda M)=0`$ and $`y^\mathsf{T}Mx=1`$ (a transpose pairing, no conjugate), so a
change δS in row storage has amplitude $`y^\mathsf{T}\delta S`$.

| Piece | Where |
| --- | --- |
| the search, the verdict | stability.js, kernels/arnoldi.js, kernels/hessenberg.js |
| the island rows and the factor's retries, shared with impedance | linear-analysis.js |
| an error bar | stability-error.js |
| the two certificates' inertias | storage-inertia.js |
| the count at a driven terminal | stability-nyquist.js |
| the contour count | stability-contour.js, kernels/contour-factor.js |
| shapes in the result's readouts, for a mode and for impedance's `profiles` | mode-shapes.js |

**Reading a result.** `ok` means one of two things, and `window.modesResolved` says which: the
requested modes were verified with no gap in the leading list, or a certificate decided the verdict
while the list stayed unresolved. **`modes[0]` is the leading mode only with `modesResolved`.** Even
a resolved bounded search can miss modes: `window.rightmost` and `multiplicityResolved` need a
complete finite count.

#### The search

Arnoldi on the scaled storage action $`M(J+sM)^{-1}`$, two first applications removing the nilpotent
part of algebraic faces and ties; each conserved direction replaces a row by $`w^\mathsf{T}Mv=0`$;
candidates are refined on the pencil from both sides.
- Default shifts are DC and two scales from the continuity rows; a DC solve that fails retries on a
  small positive shift. A list that reaches past every shift's converged window may have a hole, so
  (with `dimension` left to the default) the basis doubles, up to 128: at a held current a weakly
  coupled mode and its neighbour come as a close pair.
- Each solve is refined componentwise to 1e-11, and one that stalls once more against a per-row
  floor at its solution's scale. **Rejected: the relative test alone:** a row whose exact solution
  is 0 can't pass on rounding dust, and whole lists were lost. Inverse iteration takes the same
  fallback.
- The error bar has iteration, entry-rounding and state terms. It's an estimate of the discrete
  pencil's numerics, with no certified enclosure near a fold or a multiple root. The state term's
  radius is measured (Newton's next correction and the residual's noise); `errorBound` stands in
  only where neither can be. It ignores cancellation between correlated entries, so it can be far
  too wide.

#### The verdict

A growing mode more than ten error bars from zero is `unstable`. `stable` needs resolved decay and
one of: a complete finite count; detailed balance with a convex store; the dissipation certificate;
a zero count at a driven terminal, or the contour's. Otherwise it is `undecided`, and `reason` says which certificates failed.

**Detailed balance** (`balanceCheck`): every off-affinity slope within 64ε of its channel's
conductance. A coupled group is one process: its matrix $`G_{ab} = s_b\,\partial r_a/\partial x_b`$
symmetric to 1e-10 and positive semidefinite. Where a mixture's velocities are present this shortcut
doesn't decide.

**The store must be convex:** the free energy's second variation δη·δn has no negative direction on
the states the algebraic rows allow, read from the inertia of $`K = [[Q, A^\mathsf{T}], [A, 0]]`$ by
a block LDLᵀ. With A's m rows of rank r,
$`\mathrm{In}(K) = \mathrm{In}(Q|_{\ker A}) + (r, r, m - r)`$.
- Its non-positive directions number $`n_-(K) + n_0(K) - m`$ whatever r is; telling negatives from
  zeros needs r, from the same form with a positive store ($`n_-(K_0) = r`$), trusted only when each
  of its pivots is an exact zero or resolved past 1e-8. **Rejected: trusting it always:** nearly
  dependent rows classify differently in K and K₀.
- Q's own zeros are allowed (a strictly neutral node's gauge), but only within 1e-12 of their
  block's scale; a curvature between that and 1e-8 is a refusal. **Rejected: zeros within 1e-10,**
  which called a CaCl₂ layer curving down by 1.8e-11 'stable'.
- **Rejected: relying on each feature's own guard.** With a layer's mesh condition bypassed, the
  shortcut would say 'stable' beside a mode growing at 1e9 s⁻¹ that the default shifts miss.
- A terminal's row with a conductor's balances folded in is paired unfolded. **Rejected: folded,**
  which pairs a face's electrons with V̂ and reads a convex cell as not.
- Unknowns outside the node blocks (a sealed liquid's ε) are a dense border, where the conserved
  amounts join A: with ε free the form curves down.

**The dissipation certificate** (`diagnostics.dissipation`) decides at any drive, without a complete
count. Pairing each storing row with its own slot gives $`\mathrm{Re}\lambda = -H(v)/Q(v)`$ on A's
null space, H the symmetric part of J's pairing. With Q convex and $`H - \tau Q`$ positive definite
there (and on the conserved amounts' constraints), every finite mode has
$`\mathrm{Re}\lambda \le -\tau`$, and every allowed perturbation decays monotonically in Q's norm.
It's Glansdorff and Prigogine's criterion: sufficient, never necessary, and it fails first where a
drive's regeneration makes H indefinite, long before a mode grows.
- $`n_-(K) + n_0(K) - m = 0`$ decides it, from one factorization, less 1e-8 of the identity in
  scaled variables, so a form definite only within rounding is no certificate. `rate` is the largest
  τ that passed, on a grid that doesn't move with the mode list.
- **A mixture's velocity** is a slot no algebraic row reads, so H is zero or indefinite in it.
  `dissipationForms` adds the closure's hidden constraint,
  $`\sum_k (w_k/t)(Jx)_k = \lambda\hat\varepsilon`$, one border unknown per compression, which pins
  it. A closure whose box holds a store its contact holds pins nothing, and the reason names it. A
  store that curves down only along ε is the model's missing compressibility
  (`stability.compression`).
- **It can't decide** a regenerative device near its folds, a metal | electrolyte | metal cell at a
  held current (the metal's link swamps V̂'s pivot), nor one with an active gate. The count below decides the
  first two where the device held at its voltage passes. **Rejected:
  pairing each gate's row with its own state, weighted:** HH at rest keeps a direction below zero
  for every weight from 1e-9 to 1e6, sodium's activation being regenerative.
- It needs `model.native`, as a record's own law has no pairing known to be symmetric. The LDLᵀ is
  unpivoted and the pairing's skew part is taken as zero on the constraint space: both are measured
  by the tests, against dense eigenvalues and null spaces, not proved or checked at run time.
  **Rejected as that measure: max|S|/max|Q| entrywise,** which passed a wrong pairing; it's
  $`\lVert Q^{-1/2} S Q^{-1/2}\rVert_2`$.

**The count at a driven terminal** (`diagnostics.nyquist`, stability-nyquist.js;
[below](#counting-behind-a-resistance)) decides behind a resistance and at a held current, where the
dissipation certificate holds for the device with that terminal held.

**The contour count** (`contour: true`) counts roots in the open right half-plane by the
determinant's argument: each pivot's phase is enclosed on disks along the imaginary axis and at
infinity by the reversed pencil, so multiplicity and roots past the scan count. It is of the
discrete linearisation at the supplied state. A refused count leaves other decisions standing; a
contradiction refuses the result. Where ε = 0 the leading matrix is singular as the rows stand, φ̂ holding the charge the
balances store, so one balance a node is first written as the charge's, its storage cancelled against the node's charge row, and
across a gap the two sides' charges as one (`chargeRows`). A neutral region whose amounts are closed, or an
electrode's face, still isn't covered ([ROADMAP](../ROADMAP.md)).

#### Counting behind a resistance

A drive that isn't a voltage can let a mode grow that the held device lacks. The idea is Nyquist's;
that a solve's dual pair bounds the response over a whole interval is Astra's (13 Dec 2026).

- **The response.** Let N be the states the algebraic rows and the conserved amounts allow, $`N_0`$ those
  with $`\delta\hat V = 0`$ at the driven terminal, and pair each storing row with its own slot, as the
  dissipation form does: $`B_s(u, v) = u\cdot(J + sM)v`$, with
  $`\mathrm{Re}\,B_s(\bar v, v) = H(v) + \mathrm{Re}(s)\,Q(v)`$. Let x(s) in N have $`\delta\hat V = 1`$ and satisfy
  every row but the terminal's. What that row is short of is $`F(s) = B_s(\bar x, x)`$: the 1/R + Y(s) the
  source sees, or Y(s) at a held current.
- **No growing mode is missed.** Say H is positive definite on $`N_0`$ (the certificate again, V̂ pinned, with
  its margin) and Q convex on N. A mode with $`\mathrm{Re}\lambda \ge 0`$ and $`\delta\hat V = 0`$ would have
  $`H + \mathrm{Re}(\lambda)Q = 0`$: there is none. That is the mode the terminal can't see, and a device with one
  is never counted. Any other is x(λ), and F(λ) = 0. F has no pole there, so its zeros in the right half-plane
  are the driven device's growing modes. **Rejected: the winding alone.** Two halves that don't talk, one of
  them unstable, turn F exactly as two stable ones do (stability-nyquist.test.js, `deaf`).
- **Between frequencies.** At iω let w be the left response, $`w^\mathsf{T}(J + i\omega M)v = F\,\delta\hat V(v)`$ for every
  v in N. Exactly,
  $`F(i\omega + i\delta) = F + i\delta\,w^\mathsf{T}Mx + i\delta\,w^\mathsf{T}Me`$, e in $`N_0`$ the change of x. Pairing e with its
  own rows gives $`\lVert e\rVert_H \le |\delta|\,\lVert Mx\rVert_*`$, with $`\lVert\cdot\rVert_*`$ the norm dual to H on
  $`N_0`$, so F keeps within $`\delta^2\,\lVert Mx\rVert_*\lVert M^\mathsf{T}w\rVert_*`$ of a straight line. A step is the
  longest on which that disk clears zero, with 15% to spare; the line turns by less than π, and so does the gap
  to the next solve. **Rejected: a sample a decade:** it read no growing mode for two, at three states beside the
  bistable page's lower Hopf point.
- **At infinity.** Let S be the pairing's skew part in J. If
  $`\cos\theta\,H + \sin\theta\,(\Omega Q - iS)`$ is positive definite on N, it is so for every larger Ω, and
  $`\mathrm{Re}(e^{-i\theta}F(s)) > 0`$ wherever Im s ≥ Ω and Re s ≥ 0. Averaged with its conjugate it gives
  $`H + \Omega\tan\theta\,Q > 0`$, so Re F(s) > 0 wherever Re s ≥ Ω tan θ. Every zero is then inside a rectangle,
  F's argument at iΩ is the principal one, and the growing modes number
  $`(\arg F(i\Omega) - \Delta)/\pi`$, Δ the turning from 0 to Ω. Neither a limit of F nor M's null space is needed.
  The form is tested on $`N_0`$, with the margin, then in the one direction left, at x(iΩ), where it is
  $`\mathrm{Re}(e^{-i\theta}F)`$ less a quarter of a dual norm squared. **Rejected: testing it on N at once:** a metal's
  link, some 1e11 times 1/R, leaves less than the margin. θ is π/4, then less, for carriers that drift and
  store almost nothing.
- **What can't be shown is a reason, not a verdict.** |F| must exceed ten times what the pencil's coefficients,
  the solves and the state's distance from its root move it by, each to first order (stability-error.js, with x
  and w in a mode's place). A verified mode within ten such bars of the axis withholds the count, and one
  that grows where the count has none refuses the result. A charge conserved at the terminal itself, a mixture's
  velocities, and a held device not shown to settle (a thyristor's falling leg, unstable at its voltage; a gate)
  abstain by name. Not shown at run time, as for the certificate: that M's own pairing is symmetric on N (the
  tests measure it; a skew part in proportion to Q, as rounding's is, a turn as small absorbs at any ω), and
  what rounding does at second order.

#### Shapes

A profile's φ, μ and c are read as a solve's are: a face's own plane is no node's, a shared tie's
removed side reads the kept one's, and c is the node's own store. Each stored leaf is $`\delta n/d`$
and the left's $`y_r d`$, so left·profile over every stored leaf is 1 for its own mode, exactly.
**Rejected: a left whose pairing sums short:** a storing row no readout names makes every `left`
null (`stability.left`). A leaf's d is the one thing the pairing can't check, so the tests hold each
to its readout's derivative along the mode. Impedance's `profiles` use the same builder, per volt of
the driven terminal's δV; a response has no left.

Impedance itself (impedance.js's head) takes `rates` in place of frequencies, to evaluate a response
at complex Laplace rates.

Tests: stability.test.js, stability-dissipation.test.js, stability-mixture.test.js,
stability-nyquist.test.js, stability-contour.test.js, stability-error.test.js, stability-left.test.js, scaled-twin.test.js,
stability-oracle.test.js, api-linear-readouts.test.js, impedance-profiles.test.js,
impedance.test.js, impedance-islands.test.js. Fixtures built to be unstable:
instability-fixtures.js.

### Names, warnings and readouts

**Names.** What a user reads is in the definition's words. `names.js` turns each internal key
(`eta@g:i`, `face@f:N:i`, `V@left`, `bv0@f`, …) into what the definition calls it. compile names its
refusals past `normalize`, whose own already name paths, and every verb names its reasons and
warnings at its exit (`model.named(text)` for anything else). **A new key family in features.js
needs a pattern in `KEY_PATTERNS`:** names.test.js names every key of its devices, and
`node tools/refusals.js` runs the suite and scans every refusal and warning for a raw key (`RAW`) or
one read short (`misparse`). A port's or a light's name is carried in the keys, so one with a space
or the keys' punctuation is refused. Every verb refuses an option it doesn't know, naming the
nearest (options.js).

**Run-away currents.** When a held-current step underflows as V runs away and a steady solve finds
no state there, advance names a depleted carrier at the contact or a depleted species elsewhere: its
least concentration over its most fell 1000-fold (depletion.js, the test steady's Newton uses too).
For an interior site the steady ramp must show the same depletion at the same box, since V's motion
past a fold can itself deplete a species.

**Refusals.** A failed result has three texts: `reason`, for a page's reader, `fix`, for its author, and `detail`, the solver's
account. A verb of src says what it knows in `fault`, facts by index beside its reason
(`{ kind: 'ramp', fraction, ranOut, … }`), and the facade words it (refusals.js), never by reading the
solver's prose. A refusal without a fault is the call's own (`call.refused`), in its own words. What a
reason may claim is the point of it: a learner believes a wrong cause that reads well.

| Code | Said where |
| --- | --- |
| `limit.depleted` | a held current past what a species can carry. `solve`: the ramp up to it closed to within 1% on a stall whose last state had an electrode's reactant under 1% of its most, or had lost (1000-fold) ions that carry at least half the current there. `advance`: the state it stopped at has run out, and that ramp from it runs out of the same thing in the same place, or the contact's only carrier is gone. What was as scarce at the start doesn't count, nor a semiconductor's carriers. Either's current is the grid's less what its cells passed over the solution's (`gridPasses`). Held at either: an analytic layer past its form where all its ions are under 1% of their most in the region (`drained`), the current the one at the face |
| `limit.saturated` | a steady held current that electrons and holes don't supply ([how](#a-current-that-levels-off)) |
| `limit.full` | a host's surface within 1e-4 of full or empty, where this call drove it |
| `steady.charging` | a held current with no way out of the device: no steady state |
| `steady.filling` | a light that makes (or uses up) what no reaction, contact or free current takes back: no steady state, whatever its rate |
| `solve.not-found`, `solve.unverified`, `solve.slow`, `solve.start`, `solve.budget` | no answer found (how far the ramp got, where it moved); an answer whose flows don't balance; a part of the device that only very slow flows set, and Newton on its balance didn't find where it ends; no first guess; `budgetMs` spent (`done: false`) |
| `advance.stopped`, `advance.runaway`, `advance.drifted` | the steps stop converging (with what had gone by then, where something had); the same with a held current's voltage running away, and nothing more known; the steps reach the end with more carried rounding than a state may have |
| `advance.start`, `advance.jump`, `advance.steps`, `advance.clock`, `advance.accuracy` | the cold start, or a jump, not taken in one solve; `numerics.maxAttempts` spent on steps that pass; a clock too late for steps so short; a reading past its promise |
| `grid.layer`, `layer.drop`, `layer.reach`, `layer.curved`, `statistics.fold` | a state an analytic layer or Debye–Hückel doesn't describe (conditions.js) |
| `impedance.no-dc`, `impedance.not-found`, `stability.undecided`, `stability.modes`, `stability.counted`, `stability.failed` | Z without limit at 0 Hz; a frequency lost; a verdict not reached (`ok` can be true), reached beside an incomplete list of modes, or counted at a driven terminal |
| `branch.start`, `branch.stopped`, `branch.steps`, `branch.mismatch` | the trace can't start, is lost, spends its steps, or its marks don't add up |
| `from.unsteady`, `carry.not-found`, `drive.unsupported`, `call.refused` | a state that isn't steady enough; a carry that found no state; a current held at a kind of contact not yet solved; the call itself |

#### A current that levels off

A lit cell passes its photocurrent whatever the reverse voltage, and a junction what leaks through it. A held current past that
has a steady state at best at thousands of volts (the solar demo, photocurrent 250 A/m², at −262: −1671 V), and the search for one
ran up to three minutes. Whether the device passes it is asked by the march in the voltage (steady.js `voltageMarch`, `far`): the terminal
held at voltages instead, each up to half as far again as the last, until the current is the one asked, and Newton lands on it; or until 30 V lie
past the field its gap stands (`brokenDown`, three times where `transport.breakdown` speaks), or 1000 V from the start. Only those two are
`limit.saturated`, and its words are what was seen there. **Rejected: the curve's shape.** Read at 2.5, 5 and 10 V and drawn on along √V, it
refused what a floating base passes at 40 V, where its depletion reaches through (0.28 A/m² at 10 V, 28.7 at 40, 4·10⁶ at 50), and
what the docs' Schottky diode passes at 30.

It's asked where the ramp has failed for some half a second of work (`FAR_AFTER`), or last of all. An answer found so is returned at once on a device of two junctions at most. A third can
latch, and pass at under a volt what it blocks at ten, so there it waits for the rest of the policy. A limit seen waits too, for `FAR_SHARE` of work (some
4 s), as another way may still find a state, past breakdown as it is. It's said at once only where the current seen is the light's own, between
half a pair a photon and 1.05 (the perovskite demo: 0.999). Where an electrode's reactant or the ions that carry the current ran out on the way, that is the limit (`limit.depleted`), and nothing is
said of electrons and holes: a lit photocathode's protons.

On 23 devices, 294 currents read off their own curves by held voltages and asked cold: 2.8.0 answers 255, this 284, and every one of those 255. The ten left are
an organic cell's and a photocathode's, flat to a few parts in 10⁸, where the current fixes no voltage.

The field that warning asks about is a rule, for light doping: silicon 3·10⁵ V/cm, germanium 1·10⁵, gallium arsenide 5·10⁵, gallium nitride
2.8·10⁶, each within a third or so of the usual values (from memory). On Sze's one-sided junctions in silicon (300 V at 10¹⁵ cm⁻³, 60 V at 10¹⁶) it
speaks from between a third of the breakdown voltage and 1.4 times it (saturation.test.js).

refusal-words.test.js makes the kinds happen, holds each reason to its length and words, does what its `fix`
says on the same device, and holds `limit.depleted` to closed-form limiting currents: add a new kind there.

**`solution()`** (readout.js's head lists it) evaluates every readout from the channels and stores
the residual uses. A driven terminal's current is its source's, and the other's minus that at a
steady state. readouts.test.js holds each against a second route.

**Records** (advance's `record`, the facade's `{ every | times }`). A call lands on each time with
no breakpoint, so the history carries on through it. A time within the clock's rounding of the end,
the start, an earlier record time or a breakpoint is that one (`recordTimes`; at a jump, its left
reading; a breakpoint's is at most 1e-6 of the span, but a tick, or rows late on the clock would be lost to a knot). `passed` books each step's charge as its time formula implies it, (h·I + b·ΔQ_prev)/a, and
each jump's impulse whole.
- **Rejected: refreshing the steps' own reader at a landing:** the steps then follow whether the
  call was recorded. A landing has a reader of its own.
- Under `promise: false` a time inside a step is read from the step's interpolant, probes too.
  **Rejected: landing on it:** a frame loop then steps at the record's grid.

**Refused by name,** where a guess would run on: a material whose data are for another temperature
(`dataTemperature`), a drive that jumps at a breakpoint without saying so by its side, `newton` from
no state, and a driven species channel that makes net charge.

Tests: names.test.js, names-punctuation.test.js, messages.test.js, readouts.test.js,
readouts-faces.test.js, readouts-along.test.js, record.test.js, record-rounding.test.js,
advance-runaway-names.test.js, refusal-words.test.js, options.test.js.

#### Messages, warnings

Every result carries `warnings`, `[]` where there are none, of
`{ code, message, fix?, detail, where?, note?, …its numbers }`. Two readers, two texts: a page shows `message` to a
learner who can't check it, so it says what on the screen can't be trusted, and by how much, in one or two plain sentences,
without an option's name; `fix` is what its author can write to change that. The author often sees nothing but the page, so
`message` (and a refusal's `reason`) ends in its code, put there once, at the facade's exit (api.js `shown`, `because`), and
codes.md says what each code asks for. `detail` is the measure, its threshold and how it was read.
`note: true` is one where nothing a reader sees is wrong: a note begins where a plot would stop showing it, about a line's width,
1% of a reading (plain-words.js `VISIBLE`) or 5 mV of a voltage on an axis of a volt (`VISIBLE_VOLTS`).
warning-words.test.js holds each message to its length and words, and follows its fix on a small device until the warning goes: add
a new code there, below, and in codes.md. A warning is never a refusal.

- **Rejected: the code on the page only where the page adds it.** Of 24 pages written from llms.txt, 19 showed `message` bare,
  5 no warning at all, and 21 threw `new Error(r.reason)`, where a `code` beside it is lost.
- **Rejected: the fix as data** (a patch to apply). Half of them are a choice (a lower doping, or other statistics), which no patch makes.

| Code | Said where | note |
| --- | --- | --- |
| `grid.error` | an impedance with current crowding under a pad, or a `solve()`, cold or from a state: a flow, a voltage or a blocking contact's charge the grid puts off by over 1% of its scale ([how](#the-grids-error)); silent beside `grid.debye`, `grid.drift` and `grid.depleted` where it has no number | crowded |
| `grid.debye` | a layer the grid doesn't resolve: A·(cell/λ_D)² past 1%, A 0.42 at an electrode, 0.13 at a plate, 0.0012 at a junction, or [the pressure test](#screening-charge-in-a-wall-box); from `impedance()` and `stability()`, one [only the signal charges](#a-layer-only-the-signal-charges) | where `grid.error` sizes it; [overruled](#a-rule-of-thumb-and-the-estimate); crowded |
| `grid.drift` | a varying flux in cells of drift over 1 kT, its error carried to over 1% of the species' amount | where `grid.error` sizes it; [overruled](#a-rule-of-thumb-and-the-estimate) |
| `grid.depleted` | a strictly neutral region whose ions run out inside its cells: the share of the flow its grid has made, past 1% ([how](#a-neutral-salt-running-out)); silent beside `grid.drift` in its region | where `grid.error` sizes it |
| `grid.salt-end` | [a sealed salt at a held current](#a-neutral-salt-running-out) in a transient, its estimated voltage loss over 5 mV and 2%, silent beside `grid.depleted` or `grid.drift` | |
| `grid.front` | a transient: less than half the flow across the first cell at a surface, or at a join of two neutral layers, crosses the next. The warning names the time of that reading. In impedance, the estimated frequency limit for a signal dying away in the first cells | |
| `statistics.debye-huckel` | \|ln γ\| or κa past 1 | |
| `transport.outrun` | e⁻ or h⁺ past 3·10⁵ m/s (by their level's slope and by the field's) over 0.1 V or more, where they carry most of the current and more than would fit at 1e5 m/s, the charge beside them (the doping's and the other carrier's) and 2ε·V/L²: a short channel's, not a depletion layer's or a photodiode's few, of which there would only be more. Always so where the doping sets their number over 0.1 V of the stretch, or in a region neutral from end to end, an undoped bar (conditions.js `outrun`). Silent for a leakage that punches through | |
| `transport.breakdown` | a region with e⁻ and h⁺: over 10 V across contiguous cells past the field its gap stands, 3·10⁷ V/m·(E_g/1.12 eV)² (conditions.js `brokenDown`) | |
| `statistics.degenerate` | an ideal band carrier past a quarter of its c_ref | its voltage off by 5 mV or less |
| `statistics.concentrated` | an ideal solution's solutes past 10 mol/L at a node, or past 20 at an analytic layer's plane | |
| `mixture.compression` | a Maxwell–Stefan region's ε past 1e-6 (a liquid), 1e-2 (a gas) | |
| `steady.run-flat` | a steady state where a species an electrode's reaction takes or makes, and nothing feeds, has moved by over a quarter of itself since the `c0` (or the run solved from), beyond what charging the plates takes (conditions.js `runFlat`): two or more terminals, no ion fed, no insertion host. Silent for a cell that only mixes (a concentration cell), and for one that uses up only what reacts in the bulk too, or under 1e-4 of the most given | |
| `cold.sealed` | a cold start set a charge that a held current conserves to 0 | |
| `solve.unbounded` | a converged state with no error bound | where what's left is small |
| `solve.slow` | a steady state reached by solving for a part only slow flows set (a film behind a barrier): the years it takes, from the last factor's answer to one more mol/(m²·s) into it | where it takes under a year |
| `solve.frozen` | a reaction 10 RT or more from equilibrium, at a rate under what the solve resolves, in a stretch nothing supplies freely (steady.js `frozenReactions`) | |
| `advance.runaway` | a held current past what an electrode can be supplied with: the species, the limiting current (`limitUnread: 'budget'` where not read), V's rate | |
| `advance.unstable-rest` | a call ends at a steady state a growing mode leaves, stepped over | |
| `advance.budget` | `budgetMs` stopped it short of its end | where its promise holds there |
| `advance.behind` | 10 frames in a row stopped by `budgetMs`, each asking for a new end, at under half the speed asked (`state.behind`); past that, a clock stopped at the run's end goes on being counted | |
| `advance.state-error` | the returned state's carried error over 3× its scale; `floored` where `concentrationAtol` held its level, so that a lower floor is the cure, not rtol | under 1% (0.01 RT) |
| `advance.accuracy` | a current or a floating V over 3× its scale by what earlier calls left, or a current by what is small beside its largest | under 1% (of the current, or of V_T) |
| `advance.current-resolution` | a current within the promise only through the resolution its scale adds | under 1% |
| `advance.current-unestimated`, `advance.estimate-lost` | a current with no error estimate, or one lost, where no promise refuses it | |
| `advance.split-unread` | a source's terminal whose conduction and displacement couldn't be told apart: NaN, and the current stands | always |
| `advance.gauss-fallback` | steps back on Gauss's ordinary rows, whose rounding the promise can't see | always |
| `advance.change-floor` | steps on `errorScale: 'change'`'s floor | always |
| `record.face` | a probe on a face, with no `region`, where the two sides were read apart (1e-6 of a concentration, 1 µV) | |
| `advance.settled` | a run from a solve's steady state, no drive or light changed, and a `c0` in the definition off from that state by a tenth of the larger over a tenth of its region; said on every call that goes on so (`state.settled`) | |
| `advance.past-waveform` | a waveform that ends no later than its call's start | |
| `advance.waveform-dropped` | a state left inside a waveform, continued without naming its terminal (`state.waves.on`) | |
| `branch.budget` | `budgetMs` stopped it: the V reached, how to continue | always |
| `branch.unlocated`, `branch.mismatch` | an event found and not located; growing modes its events don't explain | |
| `impedance.neutral-bulk` | a frequency past a tenth of an ε = 0 bulk's onset, κ/ε | |
| `stability.compression` | a verdict other than 'stable' beside a store that curves down only along a sealed liquid's ε | |
| `stability.left` | a mode's `left` null | always |
| `carry.restart` | the BDF2 history isn't carried | always |
| `carry.charge`, `carry.amount` | a held voltage's stored charge, or a conserved total, the carry moved past 1e-9 | `carry.charge` on a regrid, or by 1% or less (a conserved amount never: edits add up) |
| `carry.c0` | an edit gave a region another `c0`, which a carried state doesn't read | |
| `live.afresh` | a `live()` answer from a cold start (an edit no state is carried through, a warm solve that failed) where the state before held another conserved amount, by 1e-3, than both this one and its own device's cold start; not where the edit names a `c0` or a `theta0` | |
| `carry.current` | the carried state's current couldn't be read | |
| `live.left-out` | a `live()` answer not at a control that the page asked for and a solve refused, or without an edit or a `define()` that was refused | |
| `definition.trace` | 0 of an ion or a molecule in a bath or a `c0`, taken as 1e-6 of the most of it anywhere in the device (a `c0`'s by the `c0`s first), or, where there is none, of the most of any ion, balanced on the place's most abundant ion | but for a bath's reference ion, a bath whose ions are all traces, an ion a face's or a port's link passes at a conductance or at equilibrium, or, charged or not, one the result reads: a half still at its trace where an electrode whose V isn't given rests at the couple (or a contact passes that ion alone, held at equilibrium), an ion a membrane passes by permeability where V isn't given and rests at it, a contact's bath feeding a reaction in the solution past 1% of what the reaction's others carry there, or a `c0` sealing in over 1% of what there is of it and of another its reaction holds (a complex, beside less enzyme) |
| `definition.profile` | a table covering under half its region | |
| `definition.left-behind` | after an edited length, a window or a light's edge that was at an end of its region and isn't (by a thousandth of its width), or inside a region that has moved whole, a pipette's apart; a profile or a cross-section a region now reads otherwise, by a thousandth of its range or of the section, but a section where the device is as long as it was; until an edit names it (left-behind.js) | |
| `definition.unnamed` | at a face, a species on both sides that its `species` leaves out, at the default's local equilibrium: an ion beside another ion's rate (a law, or a reaction that takes it across), or beside any at a capacitance; a molecule beside another molecule's, if it's no quicker (D); not one whose mu0 differs from side to side, which says how it shares itself out; a band's carriers never | |
| `definition.mu0T` | μ° for another temperature, where something reads them | within 2 K (some 5 mV) |
| `definition.adsorbate-mu0` | an inner plane's adsorbate 20 RT or more above its dissolved ion's μ°: an adsorption energy written alone | |
| `definition.she` | the kit's `SHE` as the reference of a bath whose H⁺ is over 5 mV off unit activity, beside a terminal that isn't a hydrogen electrode | |
| `definition.host-mu0` | an OCV table whose μ at half full is 20 RT or more below the species' `mu0`, so the rate read against it is tiny | |
| `definition.barrier` | a pinned contact whose law puts more than 10⁶ mol/m³ of e⁻, h⁺ or a band carrier at its plate, a solid's atoms several times over (0.26 eV inside silicon's band), or a Fermi–Dirac one 0.5 eV inside its band (its `statistics.degenerate` and `grid.debye` at the plate are then notes) | |
| `definition.beam-twice` | beams of one flux going one way, each with a number for `alpha`, whose materials take 1% or more of the photons twice | |
| `units.D` | a diffusivity over 1 m²/s | |
| `light.silicon` | `siliconSunlight()`'s beams on a material carrying another semiconductor's data | |
| `units.gates` | Hodgkin and Huxley's gates at rates for another temperature | |
| `transport.doping-mobility` | silicon's lightly doped mobility at 10¹⁷ cm⁻³ of dopants or more | |

("Crowded": in a region past twice `statistics.concentrated`'s bar, where a layer is thinner than an
atom and no finer grid catches it.) The `grid.*` and `statistics.*` laws and their measurements are
in conditions.js, beside each constant.

##### A rule of thumb and the estimate

`grid.debye` and `grid.drift` read a cell against a layer's thickness or a drift: rules that know no answer, worst cases measured on
other devices. At a steady state [the grid's estimate](#the-grids-error) knows this one's, and judges them too (api.js
`withGridError`). Where it has judged what they doubt, every flow within 1% (or the one that isn't named by `grid.error`),
and for a plate every charge too, the rule becomes a note, if what is drawn wrong, half a cell of a layer or the
scheme's shift of a swept profile, is under 1% of its region: a line's width. Elsewhere it speaks as it did: an estimate past its
own range, a plate's charge, a layer that fills the plot, a transient; and a layer where a bulk reaction passes over 1% of a
species' ledger, whose peak on few cells the estimate could miss (a depletion layer's recombination, read at its nodes: a current 3 to 7% off, called right; it is
now read through the cells, but for a trap's states).
Where the estimate refuses a size, `grid.debye` gives none either, and says "may be well off": its percent is a law of the cell's length, and on
silicon diodes on the default grid it was 1 to 9% beside currents 3 to 40 times off. rules-overruled.test.js holds all this on random
devices against finer grids.

Tests: warnings.test.js, warning-words.test.js, rules-overruled.test.js, status-line.test.js, definition-cautions.test.js, left-behind.test.js.

### What a state holds

A state is a plain object, opaque to users past its documented fields (types.js). Whoever adds a
field decides its line here, in carry.js and in `retime`.

| Field | Who writes it | Across a carry |
| --- | --- | --- |
| `modelKey`, `u`, `uLo`, `driveSample`, `controls`, `targets` (each conserved total) | every verb | made again |
| `status` | solve and branch `'steady'`, advance `'stepped'`, carry `'carried'` | `'carried'`; a steady state's drive switched stays `'steady'` |
| `time` | advance; solve passes it on | kept |
| `clock` (the run's own, where `time` is it rounded: the clock, above) | advance | dropped |
| `errorBound` | solve and branch | dropped |
| `certified` (a branch point's) | branch | kept by a drive's switch |
| `recipe` (how far each total is from c0's) | the first carry; solve, advance and branch pass it on | kept |
| `terminals` (its currents) | advance and carry | read again |
| `gaussAllowance` | advance; a carry's projection | mapped, or its projection's own |
| `carried` (the linearized error, its e-folds and excursions; or `lost`, `unpromised`) | advance | mapped; dropped across T |
| `history`: the BDF2 samples and Milne's; `wobble` and `passage` (step control); `next` and `cap` (a frame's); `gaussFirst` | advance | `gaussFirst` alone |
| `watched` (`until`'s conditions, each with its side, and the last readings; until.js), `waves` (the waveforms that go on, those that ended in a jump here, the past ones said; api.js) | advance | kept |
| `stepRetry` (a budget spent mid-retry), `atBreakpoint`, `lastStep`, `ties`, `impulses` | advance, for its next call or the reader | dropped |

A solve hands on `time` and `recipe` alone. `retime` shifts every time a state carries, its
history's and impulses' too.

### Carry, regrid and edit

carry.js holds `regrid`, `edit` and `carry`, and the drive variants they start from. **Its contract,
at its head, states the rules by number; this section says why they are what they are.**

**A drive's kind is a control of the call.** `variant(model, kinds)` compiles the definition with a
terminal held at V, at I or behind R, once per kind set. Every verb starts at
`atCall(model, state, controls)`, which runs on the state's own variant, switches where the call
names another kind, carrying the state across exactly, and fills each terminal the call doesn't name
with the state's drive. **A steady state stays steady, but loses its `errorBound`:** that bounded
the other problem's root.

**Lineage.** `regrid` and `edit` compile from the model's own copy of its definition. An edit's
patch is `'/'`-paths by name, each value replacing what's there whole; the grid, a terminal's drive
and a region's c0 are other verbs' jobs. A state belongs to its device, by key, and is refused by
any other, naming carry.
- The facade's states each keep their model (a `WeakMap` from the state, and from its `u` and `uLo`,
  so a spread copy counts), and a state carries between any two devices that share one `compile()`'s
  lineage token. **Rejected: `WeakRef`s there:** one keeps its target until the job that read it
  ends, so a synchronous sweep of edits holds every model.
- In a Worker a state arrives as a copy, found by its key among the devices the Worker holds, and
  `live()` releases each one an edit replaced. A released device's state comes with the device's definition,
  which the Worker compiles again (it keeps the last one). **Rejected: waiting for the page's
  `FinalizationRegistry`,** which may not run for many ticks.

**What carry keeps.**

| What changed | What carry keeps |
| --- | --- |
| nothing (the same key) | the state itself |
| a drive's kind | every unknown, exactly; the switched drive is the state's own (I its current, V its voltage, a source at V + I·R) |
| the grid | levels at their place, then each conserved total; a species that doesn't move, by place |
| a region's length, or the cross-section | every concentration; a sealed total still c0's goes to what a cold start of the new device holds |
| a material constant, a face, a contact's kind, a reaction | each box's amount, except what a reservoir feeds (below); φ, levels and driven voltages follow |
| T | each node's composition; φ within a region and a held V in volts |
| a species, region or port added or removed; regions reordered or renamed | refused, by name |

**What can't change in no time is the amount in each place** (rule 2). φ, the levels and the driven
voltages follow on the new device's rows. **Rejected: keeping an ion's level and letting φ move:**
the ion has then drifted in no time, with every total exact (a perovskite's vacancies crossed it in
a doping edit, V_oc 55 mV off).
- **An ion that a contact held at a voltage feeds,** with nothing but diffusion between, must be
  able to screen, so it's carried at the level that holds its amount, and φ moves with the contact's
  (`follow`). How far is read in the contact's own box: until the ions there have the net charge
  they had, whatever was edited and however it was written. At a driven contact φ stays and V goes
  the other way. An ion behind a membrane's leak or a wall keeps its amounts, and so do one that
  only a driven end feeds and an adsorbate.
- **Electrons and holes** (by name or `band`) keep their levels. **Rejected: their amounts:** as
  right, but the state then starts a dielectric time away from anything a page shows, at 1e7 A/m²,
  and a steady solve from it takes twenty times the iterations.
- **Across T** the old state is first put in the new thermal units, by volts and J/mol. **Rejected:
  copying the unknowns,** which changes the amounts silently.

**Onto new nodes** (rule 2a) the old device goes on them first, unedited (`onNodes`), and the edit
then goes node to node. In that one step the ions that move keep their levels. **Rejected:
interpolating each ion's amounts:** two ions a part in 1e6 apart are a charge through the bulk,
kilovolts with every total exact. At kept levels they screen each other.
- Each conserved total then gets one unknown λ, the levels of its stretches moving together with any
  driven voltage that stores no charge (`meetLaws`, Newton by differences). A medium's net charge is
  an unknown and an equation in place of its largest ion's (`movesOf`). **Rejected: each ion's own
  shift alone:** the direction that moves every ion by its charge and φ with them changes nothing
  but the walls' charge, which those differences can't show.
- What doesn't move (a trap, a fixed ion, a port's surface) is spread by place, an old box's amount
  evenly over the new boxes it overlaps, so it keeps its density.

**A length isn't a process** (rule 2d). The definition writes densities, so a longer region brings
its fixed charge and its ions with it. **Rejected: keeping a film's ions as they were:** the added
background is a net charge that the carriers hide, and the current is wrong with every book
balanced.
- `restock` puts the old amounts in the new lengths. Each total still what c0 made it changes by
  what c0 makes of the new device (`writtenTotals`), whatever the path. Whether it still is c0's is
  asked once and kept with the state (`state.recipe`). **Rejected: asking again after each edit:**
  in another section or on other nodes the same amounts look like neither.
- What c0 makes is its integral (`madeOf`). **Rejected: its sample on the nodes:** ten cells can
  miss a pulse that two hundred see.
- Onto other nodes alone every total stays, except that a graded fixed charge is read afresh and the
  ions beside it follow by that charge (`resampled`), or a film with no carriers stands at
  kilovolts.
- **The length goes in where the region is neutral** (`cellsBefore`), each old cell growing by how
  little charge it holds. **Rejected: stretching the whole region:** a depletion layer, as wide as
  its charge and voltage make it, fills with dopants and holes where there can be none. Past a
  port's window the new piece is neutral solution, and the electrode's charge stays (`atWindows`).
- The profile is then as near the lengthened one as the totals and each box's net charge allow: one
  multiplier per total. **Rejected: one per species:** a pair of isomers at equilibrium starts to
  react.

**Several edits at once** go in one order, whatever the patch's: the old device onto the new nodes,
its state into the new T's units, what the new lengths and c0 make of each total, then every other
change, box by box, in one go.

**Then the algebraic rows** (rule 3), by the projection a jump takes (step-start.js `projectStart`).
A terminal driven by a current or behind R keeps its stored charge; one held at a voltage keeps its
V, and its charge is what Gauss makes of the state, said where it moves. Every conserved total is
compared at the end (`ledgerOf`); a total that can't be met refuses the carry, as does a fixed
charge edited beside sealed ions where its field can't be put on the rows.
- Where nothing stores charge (ε = 0) no row sets φ̂ along the region: the currents do. So the carry
  takes one step of next to no length (`instant`, rule 3a) and keeps its φ̂ and V̂, if the rows still
  pass and another step goes on from there. **Rejected: keeping all of that step:** fast chemistry
  runs in it, and an edit has then reacted what it carried.
- The clock is kept, and Gauss's [stable form](#gausss-rows-as-their-change); the BDF2 history
  isn't. The carried currents are the Shockley–Ramo reading. **Rejected: reading them as a steady
  state's,** from the contact boxes' supplies, wrong off a steady state by a factor.
- A solve replaces both the step and the currents, most of a carry's time at ε = 0, so `live()`'s edits
  that are solved at once start without (`starts`; api.js), and from the whole carry where that fails.
- Its status is `'carried'`, which impedance, stability and branch refuse: solve from it first.

**A model's key** hashes the definition and the compiled records: a function by its source, but a
library law by its name and `version`. **Bump a law's version when its values move:**
law-versions.test.js evaluates each law its devices reach against a table of fingerprints, and fails
where they moved and the version didn't. What its probes don't reach rests on the version alone.
**Rejected: a key by every law's source,** where an edit that moves no number disowns every saved
state; and **by the laws' values on probes at compile,** which costs every model and turns on a
rounding.

**Checking a carry.** The same device and edit, said another way, must give the same answer: that is
what totals can't see. `npm run carry` asks it of random devices (species reversed, a bath or its
links, an edit in two halves, there and back), and `npm run goes-on` whether the docs' devices carry and
step on at all.

Tests: carry.test.js (the rules, refusals, sessions), carry-laws.test.js (totals),
carry-place.test.js (places, two wires, two spellings), carry-whole.test.js (symmetries, an edit of
size ε), carry-length.test.js, carry-immobile.test.js, carry-drive.test.js, carry-fuzz.test.js,
lineage.test.js, law-versions.test.js.

### The public API: the facade

`src/api.js` is the public API, `src/index.js` its entry (with 1.x's retired exports as stubs that
throw their 2.x form) and `src/kit.js` its kit; `src/api-definition.js` translates the definition.
Each states its contract at its head: the options, the envelope, the translation key by key. What
holds across them:

- **A device is frozen and holds no state;** a result's readouts are lazy (one `solution()` on first
  read) and keyed by name.
- **A wrong call throws, a call that runs and can't answer returns `ok: false`.** Each readout a
  failed result lacks throws its reason when read, through getters that aren't enumerable, so the
  result still logs, spreads and posts.
- **A terminal the call doesn't name keeps the state's drive.** A waveform's knots are the step
  control's breakpoints, read by side, and at the call's end on the left (a jump there is the next
  call's). A repeating wave's knots are written as the breakpoint list writes them, so the two match
  exactly.
- **An impedance, a stability or a branch never solves for you.**
- A contact's bath is neutral to 1e-9 with the end's fixed charge, or alone where it names its own
  material; `'phi'` as a reference is taken only where every bath is read so in one ideal material.
- src's refusals pass through `respell`, which writes its paths and call hints in the public
  spelling: a new src message that quotes a path or a call needs to survive it.

**Budgets** (`budgetMs`). The clock is read only when a budget is finite.
- advance checks between attempts, the first whole, and returns `ok: true, done: false` with the
  state and trace so far. The state carries the control's next step and the call's step cap
  (`history.next`, `history.cap`), so a chain of one-step frames is the straight call's steps.
  **Rejected: a frame's own span/32 as its cap:** it shrinks toward `to`. A waveform takes no such
  cap at all, being linear between breakpoints.
- No rerun starts after a budget's stop: the promise is judged at the state reached and said in the
  warning. Solves a call takes after its steps get what's left (`budgetStrict`), and a finding cut
  short is said unread.
- solve stops with `ok: false` and no state. **Rejected: returning the ramp's state:** it's at
  another drive, or of another device.
- branch stops at a point a continuation can start from, whose state carries the trace's own
  (`state.branch`). **Rejected: a fresh trace from the last point:** past a fold it sets off back
  along its leg.

**Not built, refused by name:** `until`; `record: 'steps'`;
extensions (`compile(def, { extensions })`).

Tests: api-facade.test.js, api-definition.test.js, api-examples.test.js, api-review.test.js,
api-decisions.test.js, api-awkward.test.js, api-migration.test.js (docs/migration.md row by row),
api-budget.test.js, branch-budget.test.js, api-probes.test.js.

## The bundle

`npm run build` bundles the five entries (`index.js`, `kit.js`, `plot.js`, `worker.js`,
`worker-thread.js`) into dist/ with esbuild, run through `npx` at the version package.json pins, so
nothing enters `dependencies`. Its chunks are shared, so a page that loads `dist/index.js` and
`dist/kit.js` reads one engine and one copy of each class, in a few files where src/ is about
ninety. dist/ is built when a version is published (release.yml; `prepublishOnly` by hand), not
committed.

- **Rejected: mangling names.** Every name a user reads (an error's class, a device's in the
  console) reads as src's, and a function's source, which a model's key counts, keeps src's
  distinctions.
- **Rejected: dist/ in package.json's `exports`:** a second path into the package is a second copy
  of it. dist/ is reached by URL.
- tools/thread-imports.js rewrites `dist/worker-thread.js`'s static import as a top-level
  `await import()`, with a holder for messages that arrive meanwhile. **Rejected: the static
  import:** Firefox fetches it as a worker, under a page's `worker-src`.
- **Two copies on one page** each keep their own results. Every result carries
  `Symbol.for('driftlet.result')`, non-enumerable, so one that has it and isn't this copy's is
  refused as another copy's, naming the fix (api.js `fromAnotherCopy`).

`npm run test:dist` runs the entries' test and the docs' and demos' tests on dist/
(tools/dist-hook.js refuses any other module of src/). `DIST=1` serves the pages on dist/ for smoke,
latency and shots, and `DELAY_MS` adds the round trip localhost hides. CI runs it with `--quick`,
without the demos' tests; the release runs it whole.

**The website** is the repository's files with its demos on dist/. In the repository a demo imports `../src/`, so it
runs with no build. `npm run site` (tools/site.js, after `npm run build`) copies the repository to `_site/`, points those
imports at dist/ and names each page's modules in its head (`modulepreload`): a first visit to the pn demo loads 17 files and 0.66 MB
where it loaded 108 and 1.2 MB, and on a slow connection (1.6 Mbit/s, 150 ms) the pn demo draws after 3.9 s where it took 7.2.
.github/workflows/pages.yml publishes it when master moves, and only while the repository's Pages source is "GitHub
Actions". CI runs every demo on it (`SITE=1 npm run smoke`).

Tests: copies.test.js, test/bundle/dist.test.js, site.test.js.

## Reviewing one module

A review of one module reads its contract, its code and its tests, and nothing else unless the
contract points there. Each claim cites `file:line` with the line quoted, and a finding comes with
the device or script that shows it. A claim about code not in view is a question, not a finding.

Beyond the tests, a change to the core is checked by `bench/bench.js --check` (deterministic work
counters), `bench/laws.js` (every law alone at random points, against its formula in 240-bit
arithmetic), `bench/stress.js` and `bench/promise.js` (random devices, every result judged, and
advance's promise against finer references), `bench/pages.js` (whole pages: random sliders dragged on
random devices and our own, through `live()` and a frame loop; for hours, not for CI), and `tools/oracle`, which replays 1.26.0's own suite on
2.x through `oracle-adapter.js` (its README has the commands). A refactor meant to change nothing
changes none of their numbers, and `npm run shots` retakes the demos' screenshots byte for byte.

## Checking a change to the numerics

Say first what besides the suite would show it's right (a closed form, another of driftlet's routes to
the same number, a finer grid), build that, and break it once to see it fail. Then, as they apply:

- **An invariant** (a conserved total, a sign, two spellings of one device) is tested over many random
  devices, from public results and not the code's own bookkeeping. Report the worst case and how
  many refused, each beside the old code's: a fix can pass by refusing.
- **A state moved or rebuilt** (a carry, a regrid) is compared with the same state taken another way:
  at its held voltage and its held current, in one edit and in two, there and back. Every total can
  be right and the physics wrong. Then take one more step from it.
- **Every device we ship** runs: the docs' examples and the demos' have been where random ones don't go.
- **A new law or field** is drawn at random before it's released: `npm run covers -- --gaps` lists
  what no family draws. An inversion that can end at its cap without converging bisects before it can.
- **A new warning** is logged everywhere the suite and bench's families trip it before its threshold
  is settled, and read there as its user would.
- **A check that passes** says how many cases it judged: one that judges fewer finds less.
- **A rewrite** is compared with the last release over all of these before anyone reviews it, and the
  reviewer gets the list of what should survive, what shouldn't, and what the next step must do.
