# Internals

A map of the source for anyone reading or reviewing it: what each module is for, what it
assumes, and the rule that a module states its contract. The user-facing
reference is the other docs; this one is about the code.

## The rule: a module states its contract

A module whose correctness can't be seen from its call sites says at its head what it reads,
what it returns or writes, and what must hold of the result, so that it can be checked on its
own, without the rest of the library in mind. Where the contract and the code disagree, one of
them is wrong: fix both, with a test, in the same commit.

Such a module says so under a `// CONTRACT` heading at its head (`grep -rl '^// CONTRACT' src`), among
them `api.js`, `carry.js`, `check.js`, `diffuse.js`, `statistics.js` and `worker.js`. The sections
below walk through the modules, from the arithmetic up to the public API.

## Two definitions

A device is defined twice. The public definition ([device](device.md)) is what a user writes;
`src/api-definition.js` translates it into src's own definition, which `src/compile.js` and
`src/definition.js` read ([the public API](#the-public-api-the-facade) has the translation). src's
definition keeps driftlet 1.x's spellings where the public one renamed or regrouped them, so a
contributor reading src meets those: a capacitive face or contact is `phi: { type: 'capacitive', C }`
with a `zeroCharge` beside it (public `capacitance: { C, zeroCharge }`), an uncharged contact or face
is `'neutral'` (public `'uncharged'`), ports are an array with `from` and `to` (public: keyed by
name, with a `window`), `donors` and `acceptors` arrive as `fixedCharge`, and a contact's `bath` as
links with offsets. The sections below name src's keys where they differ. Most keys
(`statistics`, `grade`, `geometry`, `mixing`, `c0`, `sheetCharge`, `fixedCharge`) have one spelling
in both.

Some tests compare against driftlet 1.26.0, as a second implementation of the same physics: they
say so, and `tools/oracle` replays 1.26.0's own suite (see [reviewing one
module](#reviewing-one-module)). 1.26.0's source is at the tag `v1.26.0`.

Two names in the tree are the build's, kept. `test/slice-*.test.js` were the first tests of 2.0's
tree (the build called it the slice); they test src/ like any other. src's own refusals throw
`SliceError` (definition.js), `CompileError` or `CarryError`, which the facade turns into the public
`DefinitionError` at compile and a `CallError` in a call (api.js `calling`), in the public spelling.

## Where things live

Every module in src/, in the order a definition meets them (test/repo.test.js holds the table to
src/'s files). The sections after this one go into each; a module's own head comment is its fuller
reference.

| Stage | Modules |
| --- | --- |
| the public face | `index.js` (the entry), `api.js` (`compile` and the verbs), `api-definition.js` (public definition → src's), `options.js` (each verb's options, by name), `types.js` (JSDoc for `npm run types`), `worker.js`, `worker-device.js` and `worker-thread.js` (driftlet/worker) |
| definition → records | `definition.js` (normalise; refuse by name), `features.js` (each feature instance a record), `grid.js`, `data.js` (band data) |
| the physics a record uses | `constitutive.js` (rate and store laws), `statistics.js`, `fermi.js`, `adsorption.js`, `diffuse.js` (an analytic layer), `draw.js` (a reaction drawn across one), `host.js`, `ocv.js`, `stefan.js`, `kernels/marcus.js`, `kernels/bernoulli.js` |
| records → model | `compile.js`, `layout.js` (slots, rows, blocks, second-law kinds), `ties.js` (face ties), `alignment.js` (a neutral plate's alignment), `facts.js` (conserved combinations, by `integer.js`'s exact algebra), `probe.js` (the records' self-checks and the second law's ledger), `names.js` (internal keys → the definition's names) |
| arithmetic | `constants.js` (physical constants, SI), `forms.js`, `dual.js`, `storage.js`, `row-floor.js`, `pow.js`, `kernels/sum.js`, `kernels/state.js`, `kernels/path.js`, `kernels/dense.js` |
| the operator | `assemble.js` (one assembler for every channel, store, hold and tie), `operator.js`, `border.js`, `kernels/blockTridiagonal.js`, `linear-analysis.js` (island rows), `terminal-cuts.js`, `clusters.js` |
| steady | `steady.js`, `start.js` (the cold start), `conditions.js`, `depletion.js`, `grid-error.js` (the grid's error in each reading), `wall-cell.js` (a layer inside one cell), `grid-voice.js` (it in words: `grid.error`, `check(r).gridErrors`), `plain-words.js` (a warning's numbers and places as a reader takes them) |
| time | `advance.js`, `step-equation.js`, `step-newton.js`, `step-start.js`, `state-current.js`, `excursion.js` |
| small signal and stability | `impedance.js`, `stability.js`, `stability-error.js`, `stability-contour.js`, `storage-inertia.js`, `mode-shapes.js`, `kernels/arnoldi.js`, `kernels/hessenberg.js`, `kernels/contour-factor.js` |
| continuation | `branch.js` |
| reading a state | `readout.js` (`solution()`), `probes.js` (`record.probes`), `unscale.js` |
| across devices | `carry.js` (drive variants, `regrid`, `edit`, `carry`) |
| the kit (driftlet/kit, driftlet/plot) | `kit.js`, `aqueous-data.js` (μ° of the aqueous ions, water and AgCl at T), `sunlight.js` (AM1.5G flux and silicon beams), `kit-error.js`, `check.js`, `describe.js`, `unit-warnings.js`, `hh.js` (Hodgkin and Huxley's rates), `dissipation.js`, `junction.js`, `level.js`, `polarization.js`, `particles.js`, `perovskite.js`, `traces.js`, `plot.js`, `live.js` |
| measurement only | `ladders.js` (retry counters; nothing reads them to decide anything) |

## The numerical foundation

- `forms.js` evaluates indexed sums from high and low words. Each constitutive input can carry
  a difference or an affinity as one form. `dual.js` differentiates scalar expressions in a
  fixed set of these local inputs using caller-owned registers.
- `operator.js` compiles row scatters and input forms once, into flat index arrays and, per
  exchange layout, the destination of every expanded entry. Binding fills the plan's one
  coefficient array (imaginary parts only when a weight has one), so a later bind expires the
  operator bound before. Its action contracts each form before multiplying by its coefficient,
  keeping the roundings of the form, of that product and of the scatter. Its adjoint reverses the
  maps and conjugates the weights. `solve` refines a (hi, lo) iterate against that action. It
  stops on a forward estimate as well as on the rows, and returns its best iterate with the numbers
  it measured and a reason; each row may have its own `atol`, in that row's units. Asked
  (`refine: false`), it returns the factor's answer from one substitution, nothing measured. A law takes
  its row through a border scalar `y`, or, if it is node-local (`local: true`), is written into the
  row itself. `plan.storage()` applies the storage part alone.
- `border.js` lays out one exchange (interior, border, promoted slots) and holds its factor
  storage, made once and refilled by each expansion. Each row is divided by the power of two
  nearest its largest entry, for the factorization only (row equilibration). The interior is block
  LU with static pivots
  and the reverse sweep. The border is a Schur complement formed beside the magnitudes it cancels.
  The kernel measures the digits each pivot lost: a pivot that lost 14 exchanges its slot into the
  border, and a factor still losing 15 is refused as singular. Per-pivot digits miss rounding
  that accumulates across blocks, so `factor` also refines one generic right-hand side, which a
  singular operator cannot satisfy, and moves the slot `A⁻¹B` amplifies most into the border
  when that fails. Forward, transpose and adjoint solves share those factors.

### Faces

A face is the cross-section between two regions, read left to right. `interfaces` names faces by their regions' names, `'p|n'`, or by
position as an array. Its definition is k planes, each with a name and a fixed charge, and k + 1
gaps between the neighbours of the left edge, the planes and the right edge. Each gap has a
dipole and, optionally, a capacitance; a gap without one is thin, and φ steps by its dipole alone.
driftlet builds one such structure, `'pinned'`: one plane with no charge and thin gaps, so φ is
continuous except for the gaps' summed dipole. A face-level `dipole` or `step` is that structure's
spelling. Other structures (no plane, several, a capacitive gap, a plane's adsorbates or diffuse
layer) are refused by name as planned. Adding one means a case in `definition.js` (`faceStack`) and
in `features.js` (`face`), not a reshape. A charged plane is built: its fixed charge (the face's
`sheetCharge`, or the plane's `fixedCharge`) is a constant store of σ·A/F in the plane's Gauss row,
booked in its right edge's box (`features.js` `sheet`); a membrane's sits on its right plate, at that
side's outer plane, and a metal's face refuses one (its charge is its capacitance's).

The face's record lists its unknowns, typed. Each entry gives its kind, the planes it sits on, its
second-law kind and whether its tie is a multiplier or shared. A pinned face's are the
multipliers `D` and `flux`, or, once `ties.js` shares a tie, the shared `phi` or `level`, which is
the left edge's unknown. `layout.js` resolves the list into `L.faces`: each entry's slot, the stores
its row books, and its block. Once ties are shared that block is the interface block, the left
node, the face and the right node together; with multipliers it is the face's own. An entry
outside that block, or one not of the kind it says, is refused. Facts and readout read a face
through this list alone.

Every channel declares its second-law kind (`secondLaw`), and compile refuses an undeclared one
or one that contradicts what the channel is. `probe.js` `byKind` runs each kind's own check:
- `dissipative` (SG fluxes, reactions, a coupled group's members): r·A > 0 away from A = 0, and
  r = 0 at it;
- `store` (a displacement, and every species store): the Jacobian of what it books on its rows,
  in those rows' own levels, is symmetric, checked by duals;
- `tie` (an ideal link kept as a multiplier): layout's conjugacy;
- `exchange` (with a declared reservoir): it names what does its work;
- `modulating` (a gate): its bounds are held and its conductance is
  nonnegative.

### Drives

A contact is held at a voltage `V`, driven by a current `I` (A/m², positive into the device), or
driven by a source `V` behind a series resistance `R` (Ω·m²). At most one of the two contacts may
be driven by a current. For a current or a resistance, the terminal's voltage becomes an unknown
in its end node's block (`V@left`). Every hold and plate that read the drive's voltage there reads
that unknown, and its row is the terminal's current. That row is Σ z·(the held boxes' supplies)
less the source's share, with the supplies' storage and the terminal's charge Q as its storage
(I/F = Σ z·(R + dSR/dt) + dQ/dt). Its Jacobian and storage stencils are the readback stencils,
copied onto the row with their gauge weights, so every driver sees one ordinary row. Read there,
a small current is the contact box's majority drift and diffusion cancelling: 5e10 A/m² on a
diode's default grid against a reverse current of 1e-6. So steady Newton reads the row at a cut
(steady.js `terminalCuts`): it adds z times every balance row on the terminal's side of the cut of
least conductance, a row operation whose internal transfers cancel exactly, with the terminal's
voltage a border unknown as an island's level is. The candidates run between the two terminals'
boxes and include both ends: every balance row (the whole device, whose crossing channels are only
the far contact's) and none (the row as it is). Where nothing passes at a steady state, a blocking
plate at the far end or the terminal's own, an end reads the series resistance alone, (V_s − V)/R,
and the blocks solve the device at the terminal's V; read between nodes, it was ion fluxes
cancelling, ~1e4 mol/(m²·s) per RT that round to ~1e-12 against 1/R's 2.7e-13 at 1e6 Ω·m², and
Newton stalled on that rounding (bench's cell 13 behind 1e6 Ω·m²). Advance's steps (the step's storage changes in
the sum) and branch's bordered system read it at a cut the same way (`terminal-cuts.js`). Where no terminal is at a
voltage, the one behind R reads the whole device with the far terminal's own row in the sum (`whole`): Kirchhoff's law, which the
step's plan holds as a constant row, without h, and which a jump's projection applies itself (step-start.js `grounding`). A
conductor's rows behind the contact are folded into the row in layout (`terminalRows`, below).
When the folded terminal has no storage, a transient step uses its electrode balance directly.
A remote cut would add electrolyte storage rounding to a row that already reads the reaction
rates at the electrode. `solution()`
and branch report a driven terminal's current as its source's (I, or (V_app − V)/R), and the other
terminal's as minus that at a steady state.

The source is a declared channel. A current source is `driven` (the circuit's work: its rate is
the applied I/F). A series resistance is `dissipative`, r = (V̂_applied − V̂)·V_T/(R·F), its
affinity reading the applied voltage as its reservoir. `model.driveSample(controls)` gives each
terminal's driven value in the units its inputs read: V/V_T for a voltage, or a source behind R,
and I/F for a current. `model.controlsOf` goes back. A held current that changes a conserved
amount (a plate charging) has no steady state, and the solve refuses it by name. At I = 0, the
plate's charge is a law, written on the terminal's row. In impedance that law's amount moves by
w·δ(I/F)/s, so galvanostatic EIS on a blocking cell answers at every ω > 0. At a pinned contact
(a gate) the plate's charge is the contact's Gauss readback, and its law sums the displacement
channels into that box, by their rates, and the charge booked there. A gate held at a current
therefore charges by I·t and keeps that charge at I = 0. Behind R it charges through R. At an ohmic
contact's held φ ('bulk' or 'neutral') the same law (the device's charge with its contact's) is
refused by name: its Newton system came back singular (ROADMAP, Next).

A `'bulk'` contact holds its end box neutral in place of the box's Gauss law, and the field at the
end lands on the contact as a plate's charge, booked at the terminal's V. Beside ε > 0 that is an
exact, passive plate (an auto-aligned pinned one) only while neutrality ties φ at the end to V:
every charged species whose amount there can change held in equilibrium. So definition.js
(`bulkContacts`, after the reactions and light are read) refuses a `'bulk'` end beside ε > 0 where
one is blocked or passed at a rate, naming it, with `'neutral'` (`'uncharged'`) and a pinned or
capacitive plate as the remedies; an immobile species that no reaction, light or port over the end
node makes or takes is fixed charge there, and doesn't count. A bath is a `'bulk'` end too, so one
that seals an ion there is refused the same way (api-definition.js), `phi: 'uncharged'` its remedy.
Taken, the end's φ floated and the contact did work it didn't book: Re Y < 0, an unsymmetric
three-port Y, a non-convex store, all unwarned (test/equilibrium-claim.test.js, the claim that at
equilibrium a device on any admitted mesh is a passive, reciprocal network to rounding, checked
feature by feature with test/equilibrium-claim.js's checks).

A pinned plate with zeroCharge `'neutral'` puts the alignment at the end box's neutral point at
the common zero-voltage reference. definition.js's `neutralPlan` takes held levels from the end
contact and any port that holds them there. It uses the outside level for a rate link, including
a port's. Every terminal is at zero for this calculation, with charged offsets and neutral
chemical potentials kept. Reservoirs of the same species must agree there. A port that adds
its own plate charge to the end box requires an explicit alignment. The reference is a convention,
the end's own: only reservoirs at the end are made to agree. A reservoir elsewhere that holds the
same species at another offset (the far contact holding X at 0 V where a port rate-links it at 36 mV
over the end) leaves the device at zero drive out of equilibrium, X flowing between them, and the
end box there charged (the plate holding 0.30 C/m² in one such device); that is neither
refused nor warned, and neither is a contact's own rate link doing the same.

An immobile species that nothing makes or takes counts at its c0. The plan uses zero affinity
to tie a reaction's one unknown participant to known levels. When reactions interconvert
immobile site states one for one, the plan uses their zero-affinity level differences and
conserves the sum of their c0s. A blocked mobile species whose level is still unknown takes its
end composition from the device's conserved inventory and is refused by name.

alignment.js reads the compiled Gauss stores and bisects the box's charge in φ̂, with a nested
bisection for each site's total. It checks the relevant affinities, so two trap captures beside
electrons and holes held apart still refuse the alignment. The same charge root works for
Maxwell–Stefan gases and one-volume-carrier liquids with ε > 0 because their stores have
no λ̃ term. A finite root requires mobile charge and charge of both signs, counting the fixed
charge. At a volume-open end, the held composition at the root must satisfy
$`\sum_i \bar{v}_i c_i = 1`$. In a strictly neutral Maxwell–Stefan liquid the closure pressure
enters the stores and the `'bulk'` boundary solves neutrality and volume closure together.
A pinned contact there requires a diffuse layer.

The plate takes −φ̂·V_T once per compile. It follows its own terminal when that voltage changes.
An independently driven port can then move its species away from the reference and charge the
plate. With all species held by the end contact and a compatible reservoir, the plate gives
`'bulk'`'s steady currents and potentials (test/pinned-neutral.test.js and
test/neutral-plate-ends.test.js). The same alignment also applies to a trap at steady state
when the held levels still fix the capture equilibria. A rate link can draw its species away
from that reference under current.

Every driver takes the drives. advance keeps the terminal's storage across a jump, so a step in a
held current passes no impulse. That storage includes another terminal's plate in its boxes, a
port's window reaching the contact's end box: its ions carry the plate's countercharge (once let
move, the cable's injecting contact passed a·C·(h/2)·ΔI·h/κ at a jump, and the spike came 1.8 µs
early at h = 0.4 mm; test/cable.test.js). A null start at a held current or behind R, where the definition
writes a region's c0 (numbers or profiles: definition.js c0Given), is its seeds, projected with each
terminal whose V is an unknown pinned at its V at rest with that terminal open (`start: 'seeds'`); one
that stores nothing (chargelessTerminal: no plate, its boxes strictly neutral) isn't pinned, as its V is
algebraic: the projection solves it from its current's balance at the seeds (behind R on its load line),
its rest V the guess, so row 0 is the state of the c0 written (a closed liquid junction's electrode,
pinned at the mixed rest's V, read 0 mV at row 0 against the junction's 31 mV a nanosecond later,
test/junction-start.test.js); where none is written, the device at rest: solve's state with that terminal open (a
source's behind R solved on the variant holding it at I = 0, carried back), from which the drive
steps on as a jump that keeps its charge. (Behind R the start had been the cold guess at the floating
pass's V, or with a c0 pinned at the steady state behind R, the source for a plate: a gate's RC curve
began at an arbitrary V; test/behind-r.test.js.) Where nothing pumps
it that rest is the run-down device (an axon's, V_m −50 … −11 mV, Na⁺ 630 mol/m³ against the 50
written), which device.md's gated port says. Impedance at a held current excites δ(I/F) and reads Z = δV/δI
from the terminal's own unknown; behind R its Y is per volt of the source. Stability freezes the
drive: at a held current a terminal-coupled mode is a pole of Z, which is a zero of the
voltage-held Y(s). The consistency harness checks that, given the voltage-held twin. Branch traces
in a held current too, and passes a voltage fold as an ordinary point. Behind R its points and
events carry `source`, the source's voltage, beside the device's V. `to`, the step and dVds are in
the source's volts. A terminal's voltage that
some law reads beyond its block's neighbours is compiled as a global unknown after the blocks
(`L.border`), and every operator plan adds it to its border.

### Electrodes

A conductor is a material `{ conductor: { species, conductivity } }`. It has one charged
carrier, no ε, μ° or cRef, and φ is undefined inside it. Its region is one cell: nothing is stored
inside, so its carrier's level is linear across it. Its segments are ohmic, dissipative channels,
and its contact holds its carrier with no φ law. A face beside a conductor is capacitive (src's
`phi: { type: 'capacitive', C }`), with a `zeroCharge`. In the face's terms ([faces](#faces)) it is k = 2: the metal's plane, which carries the carrier's
level and no φ of its own, and the electrolyte's edge, with the gap between them holding C, dipole
−zeroCharge. The builder reads that stack (its planes for the metal's side, its gaps for C and
zeroCharge), with no copy beside it. Its record is one store, the metal's surface charge as the
carrier's excess at the metal's edge node, booked as charge in the electrolyte edge's Gauss row. It
seeds 0, so a floating conductor (between two electrolytes) starts uncharged. A conductor's face may
carry Butler–Volmer reactions, or Marcus–Hush–Chidsey ones (`lambda` in place of `alpha`: the
`marcus` law, $`r = k_0 P\,F(a^\circ)\,(1 - e^{-a})`$ with $`F`$ the Fermi-weighted integral of src/kernels/marcus.js,
read from the same inputs, and beside an analytic layer `marcusDrawn`, drawn as Butler–Volmer is,
since its forward rate goes as its reactants' concentrations and its backward as its products' at a
held Fermi level), or a reversible two-state law (`saturating`, constitutive.js, at the edge node:
its denominator isn't mass action's, so the draw across an analytic layer, which assumes it, is
refused for it, as are a face's sites). Each participant sits on its plane (the carrier on the metal's, the
ions on the edge's), and the channel is dissipative. A conductor's face may also hold a surface
(`surface`, the Langmuir surface a port's electrode takes, on a face): species on the metal's Langmuir sites, each a level of
the face's own in its block, listed on the metal's plane, its amount $`A\Gamma\theta`$ a lattice store
on its own row booked in the electrolyte's edge box. A reaction reads each surface
species at its Langmuir activity $`\theta/\theta_0`$ and takes $`\theta_0^{m+R}`$ ($`m`$ the bare sites its
transition state holds, $`R`$ its surface reactants' $`\sum|\nu|`$), which for Butler–Volmer and
Marcus–Hush–Chidsey alike is the port's Langmuir kinetics, forward $`\propto\theta_0^m`$, backward
$`\propto\theta_0^{m-\Delta}`$. Beside an analytic layer the surface species are undrawn participants of
the drawn law and $`\theta_0^{m+R}`$ scales its $`k_0`$ inside the draw (`drawnOnSites`, draw.js): the
drawn rate isn't linear in its undrawn forward and backward rates, so the factor can't go on its
result as `sited` puts it at a port. A reaction with no carrier is a chemical step on the sites (no
`alpha`). A current- or resistance-driven terminal
behind a conductor folds the metal's solved rows into its own (`terminalRows`, weight z), so its row
reads the current at the face rather than through the metal's conductance. Impedance's cuts carry
the displacement of a store whose rows straddle them.

`zeroCharge` may instead be an electrode potential, `{ E, vs: { equation, at } }`: the potential of
zero charge measured against a reference couple (`'Fe3+ + e- = Fe2+'`, the metal's carrier one
participant) in equilibrium in the solution beside the face at the composition `at`. The couple's
electrons sit at ν_e·μ̄_e = −Σ ν_j μ̄_j, and charge balance cancels φ from V_F,ref − φ. Without specific
adsorption the layer is flat at zero charge, so the face's V_F − φ_edge there is E + V_F,ref − φ, a
closed form at compile time (definition.js zeroChargeOf). A shift of references that respects the
couple moves it as the probe moves a numeric zeroCharge, so the spelling's numbers are
measurable ones (test/zero-charge.test.js). With an adsorbate on the face the layer isn't flat at
zero charge: the conversion solves the face's triple layer at σ_M = 0 in the named solution (`at`
then names each of its ions, neutral), q_d(x2) = −q_a, x1 = x2 + q_a/C_i and θ from the isotherm,
bisected in θ, where its residual rises for an adsorbate of either sign, and the face's number is
V_F − φ_inner there, the Stern gap's dipole. Its shift with composition is the Esin–Markov integral,
(∂(V_F − φ_b)/∂s)_σ = −Σ_i (∂Γ_i/∂σ_M)_s·∂μ_i/∂s, Γ_i each ion's whole excess (test/electrode-inner.test.js:
−8.36 mV from 10 to 40 mol/m³ of NaCl with Cl⁻ adsorbed, the device, the closed form and the
excesses' integral within 1e-10 V).

In time, three things are particular to a conductor. A jump moves each conductor that a contact
holds at a voltage rigidly with that contact, so its ohmic drop and current carry across. Its face's
charge change is booked as the impulse: the geometric capacitor's, since the ions can't move at the
jump. The metal's RC (~1e-14 s for 1 µm of Pt) is not resolved. Any other conductor (behind a port's
conductance, which is an outside resistance rather than the metal's own cell, behind its contact's
resistance, or floating) keeps its charge at a jump: its face nodes' charges are kept as a sum and their
levels move together (step-start.js `conductorIslands`). The face's store is signed, so the
starting step and its error floor read its slope rather than its amount, which is ~0 at zero charge.
Beside a conductor the step's Gauss rows are read as their change over the step. Behind a metal the
electrolyte's φ̂ is tied to its contact by h·g alone, and absolute Gauss round-off left it
unresolved below h ~ 1e-4 of the metal's RC.

A charged face's reaction current carries a Frumkin factor of its diffuse drop, so its grid error
is far larger than its charge's. `errorBound` is Newton's distance and doesn't see it.
`solution().electrodes` gives each face's edge cell against its local Debye length: the current's
relative error has been at most 0.8·(edgeCell/λ_D)² in the states checked. It is an indicator, and
refining hmin, hmax and the ratio together is the check. `solution().resolution` gives the same
for each side of every conductor or capacitive face whose medium screens on the grid (ε > 0), a
membrane's two sides among them: a resolved membrane on a grid that doesn't resolve λ_D is a
different axon, silently (the HH axon's Hopf is 9.9% high at a resolution of 44, 0.30% at 0.45).

### Bulk reactions and recombination

Bulk reactions take the recombination laws on `'e- + h+ = 0'`, per material: `srh: { tauN, tauP,
n1 }` and `auger: { Cn, Cp }` (constitutive.js's `srh` and `auger`, inputs ζ_n, ζ_p and the
affinity), and mass action of any stoichiometry among the species, radiative recombination among
them. SRH's n₁ defaults to n_i from each node's μ° and cRef (ideal statistics' n_i; a graded
region's, features.js srhLevels), and p₁ = n_i²/n₁ there. Under a statistics model each law's prefactor reads concentrations: its
participants' inputs are the model's ζ at the node, read as ln(c/c_ref) = ζ − ex
(statistics.js `inConcentrations`, the excess from the model in the log domain), while the
affinity stays −Σν·η; SRH then scales each emission term by its carrier's γ = e^{−ex} (constitutive.js
`srhStat`, n₁ = γ_n n₁₀), and Butler–Volmer at a resolved face or a port reads its
participants the same way, as do Butler–Volmer drawn across an analytic layer (a modelled
participant there is neutral), an adsorbate's exchange at its outer plane, and a membrane's
permeability, GHK at the planes' concentrations with each side's excess in its drift
(statistics.js sgExcess; features.js planeKinetics). Read in activities, those three had been 14.8×, 5×
and up to 1.7e4× their concentration forms under a lattice.
test/wiring.test.js holds every rate law's prefactor in nine devices against its documented form at
the stores' concentrations, and refuses a species channel there that no judge covers. The one exception is
documented: a host's insertion is Butler–Volmer in activities (ROADMAP). A model of several species (a shared lattice, Debye–Hückel) is no
longer refused there. The choice and its alternative (generalised Planck, activities in the
prefactor) are in [device](device.md#bulk-reactions); test/statistics-seams.test.js holds the rates
at 5 and 20 N_c against mpmath's 𝓕_{1/2}. A graded region's reactions read the node's c_ref. At a negative affinity each law is written from its backward rate,
n p e^{−a}·expm1(a), and at a positive one from its forward rate: the forward rate alone would go
denormal against an overflowing e^{−a} well before −700 RT. Explicit traps (two immobile states, D = 0, filled and emptied by two
mass-action reactions) need nothing more. Each node keeps its own trap total, a closed compartment
of its own. A jump's projection keeps that amount: compile marks a store as straddling two nodes
only as its record declares it (a conductor's surface charge), not as shared ties merge the slots.

### Membranes and gates

A capacitive face between two regions of ε > 0 (src's `{ phi: { type: 'capacitive', C } }`) is a
membrane: k = 2, its planes the two edge nodes, its middle gap C with the face's dipole. Its
displacement D = C·(φ_L − φ_R + dipole) is a store channel between the edges' Gauss rows, and each
side's countercharge sits in its resolved diffuse layer, in series with C. Its links are
'equilibrium' ties, conductances G (the current G·(V_i,L − V_i,R)) or GHK permeabilities P (SG
across the face with D/h → P), each optionally gated. A gate is a state of its face: an unknown
of kind `state`, with a row of its own (a rate row with storage, conserving nothing and holding no
charge) and its fraction stored there. A modulating channel relaxes it at α(V)(1 − x) − β(V)x,
with V the gap's drop −D/C, and a gated link's law is its base law times
Π x^p. A gate carries no gating charge (no capacitive gating current), as Hodgkin–Huxley's don't. A gate reads the membrane's own drop, not the bath-to-bath voltage: that is the field its
sensor sits in, and it is gauge-invariant. Which voltage the rates are read in
is a calibration convention, not a correction to Hodgkin and Huxley: their α, β and C_m are fits in
the bath-to-bath voltage, which folds in the diffuse layers' drop. Read in the membrane's drop
unchanged, they make a different axon, whose space-clamped Hopf with the layers resolved is
8.8504 µA/cm² (the analytic layers' value, which the resolved device converges to), not the
textbook's 9.7754; in that model the 9% is the diffuse layers, and it closes as their capacitance
grows (test/axon.test.js). Translated to the membrane's drop instead (each gate's midpoint and
scale × 0.98709, the drop's share of the bath-to-bath voltage near rest, and C_m 1.01308 µF/cm², so
that C_m in series with the layers is the fitted 1), the textbook returns: the analytic device's Hopf
is 9.775075 µA/cm² at L = 125 nm, the water's polarization below 9.7754, and an independent
ODE gives 9.775408. As physics the layers' share is good to a factor of two at best: at
0.45 M, λ_D = 0.44 nm is an ion's diameter, there is no Stern layer, and ε is water's at 25 °C.
The cold start puts a gate at α/(α + β) of the starting drop. A jump's projection keeps its
fraction. Beside a strictly neutral (ε = 0) side the countercharge needs a diffuse layer (below): held in
the edge cell instead, the membrane's capacitance would be set by the mesh, so that is refused.

### Diffuse layers

A strictly neutral (ε = 0) material carries no field: its segments have no displacement, so each
node's Gauss row is its charge. Beside it, a capacitive face takes `diffuse: { epsr }`, and that
side's countercharge becomes an isotherm (src/diffuse.js, exact multi-ion Gouy–Chapman for
dilute ions). The side gets a plane of its own, a φ̂ in the face's block with its Gauss row. The
layer's excesses Γ_i are stores on the edge node's balance rows, their charge in its Gauss row,
and its displacement −q/F from plane to edge is a store channel. Together they are the gradient
of one grand potential, so the probe checks their joint Jacobian symmetric, at a neutral edge on
neutral directions. The lumped store is passive only above a mesh condition:
the edge half-cell plus the layer at fixed plane charge must be positive definite on neutral
changes of composition (for a z:z salt, h/2 > λ_D(1 − sech(zs/2)), λ_D with its z). `conditions.js` checks it in
solve, advance's start and every accepted step (a path leaving the admissible region is refused
where it leaves), stability and impedance, and refuses below it, naming the edge width
the state needs. Stability checks convexity on the device as a whole as well, before detailed
balance may decide (below).
In frequency an ε = 0 bulk has no displacement of its own: `solution().neutralBulk` reports
where it would set in, κ/ε at the bulk's least conductive node, ε the layer's (an indicator).

A conductor's face beside an ε = 0 electrolyte takes the same layer on its electrolyte plane,
and needs one. The metal's surface charge reads that plane's φ̂ and is booked in its Gauss row, so
σ_M + q = 0 there and the Stern gap is the plane's drop from the metal. Its Butler–Volmer
participants read their activities at the plane, c_edge·e^{−z·s}, beside the same affinity. That is
Frumkin's correction: the outer plane's concentrations, and the drop across the Stern gap alone.
Each participant is drawn across the layer too (`src/draw.js`, Frumkin/Levich): it
crosses the layer against its resistance K = ∫(c/c(x) − 1)dx (`diffuse.js` layerResistance), in
series with the reaction. Mass action puts the forward rate on the reactants' plane concentrations
and the backward one on the products', each drawn by 1 − N·K/(D·c), so the rate is the root of one
equation in r, which rises strictly where K ≥ 0: the root is unique and has the affinity's sign
(dissipative). Where the layer gathers a participant, K < 0 (bounded by its width), is a negative
resistance whose factor can fall through zero. That participant is read undrawn: the layer no
resistance to it, which is its physics to the layer's width. Across a gathering layer the level moves
as dĉ/dx = −N·e^{zψ}/D (ĉ = c·e^{zψ}) with e^{zψ} ≪ 1, nearly flat, so the face node shows the plane's
level. K < 0 is the bulk's span the layer short-cuts: the bulk beside the face is high by N·|K|/D in
concentration, the same at every distance, and the current is off by about |K|/L. Its θ = N·K/(D·c) is
that offset against the face's own concentration, so it can be large (−25 for steps.html's Fe³⁺ at
η = −0.5 V, a reactant nearly exhausted at the face) while the face's level and the current are right:
against a resolved layer there, the face's level is the plane's to 0.004 RT, the current agrees to 6e-6,
and the bulk is 0.33 RT of level high at 2 nm, 0.03 at 16 nm (test/gathered-draw.test.js). (Bounding
the drawn row instead puts that face's level 1 RT under the plane's, below every level the resolved
profile has.) The draw is exact
for a trace species. It is what sets Frumkin's dip's current maximum (ferricyanide, 2.3× there
undrawn) and the Fe³⁺/Fe²⁺ cell's fold.
`solution().electrodes` marks such a face `diffuse: true`, resolution 0, and lists its `draw`: each
electrolyte participant's θ = N·K/(D·c) (a drawn one's plane activity's deficit, 1 − d; a gathered
one's, the bulk's offset beside the face against the face's concentration) and `shift`, the change
in the layer's drop (V_T) its draw would make if the layer's charge felt it. To first order the flux
depletes the layer's content by θ·c·J/K, J = ∫(c(x)/c)·K(x)dx (`diffuse.js` layerDraw). For a
repelled participant J/K goes as e^{−|zs|/2}, so the feedback is small wherever θ is large: 1e-6
V_T for Fe²⁺ at θ 0.91 at the Fe cell's fold, which agrees with the continuum to 3e-7.

The isotherm is a semi-infinite layer, so `conditions.js` also asks it to have bulk enough. With d
its region's length (half that when two layers share the region), a layer at a small drop holds
tanh(d/λ_D) of a semi-infinite one's charge against a midplane and coth(d/λ_D) against a bath, so
it is off by about 2e^{−2d/λ_D}. The analytic face's capacitance comes out
(tanh(d/λ_D) − 1)·C_s/(C_s + εκ) off the resolved one's, within 2% of that deviation at λ_D/d from
0.25 to 0.35 (test/layer-reach.test.js). `solution().layers` reads that `reach` for every layer, and
a state past 1e-2 (d < 2.65 λ_D) is refused by name. A held current can thin the bulk as the layers
take its ions, so this refusal and the mesh condition's both name the edge's ions (a
low-salt cell past its fold: refused at 5124 s, its NaCl down to 0.05 mol/m³ from 1).

The isotherm is planar too. On a curved face (a cross-section, `geometry`) a layer's own capacitance
at small drops is $`\varepsilon(\kappa + A'/2A)`$ (Debye–Hückel about a sphere, $`\varepsilon(\kappa + 1/r)`$;
a cylinder's $`1/2r`$), and the analytic layer keeps the planar $`\varepsilon\kappa`$, so its charge is off
by its share of the series capacitance times the curvature $`\lambda_D|A'|/2A`$ ($`\lambda_D/r`$ on a
sphere), first order: −0.065% at r = 1 µm and −5.9% at 10 nm for 100 mol/m³ NaCl beside a 2 F/m²
gap. Where two like layers face each other the first-order terms cancel, to $`(\lambda_D/r)^2`$.
`solution().layers` reads each layer's `curvature`, and a state past 1e-2 (1% at most) is refused by
name. The resolved layer (ε > 0 to the face) is curved: test/curved-layer.test.js holds it to that
Debye–Hückel closed form within 3e-6 of the charge, for the curvature term from 6.5e-4 to 1.8e-2 of
it. (A sealed inner salt read −52% at r = 1 µm, a ratio of two zeros: its face holds no charge in either
model.)

A conductor's face takes an inner plane on its electrolyte's side (the adsorbates below, the same
records, features.js innerSide): its stack is then metal, inner plane, the electrolyte's plane, the
Stern gap C (its dipole −zeroCharge) between the metal and the inner plane, and C_i onward. The
metal's surface charge faces the inner plane, its store booked in that plane's Gauss row and read
across C to it; reactions keep their participants at the outer plane (Frumkin's correction there,
drawn across the diffuse layer). An inner plane on the metal's side is refused (planned).

### Inner planes and adsorbates

A capacitive face's side can take an inner plane, `inner: { left | right: { C, adsorbates: {
species: { mu0, sites, g, k, theta0 } } } }`: an IHP with a φ̂ of its own between the side's
outer plane (its edge's φ̂, or its diffuse layer's plane) and the membrane, its gap `C` a store
channel to the outer plane. The membrane's displacement and its gates now span the innermost
planes; a link across the face still runs from outer plane to outer plane. The adsorbate is its
species in another state: a `level` unknown of the face (its μ̄, gauge z), its amount Γ_s·θ(ζ) a
store on its own row (src/adsorption.js, Frumkin, ζ = ln(θ/(1 − θ)) + gθ), its charge in the
inner plane's Gauss row. It exchanges with its species at the outer plane by a dissipative
channel, k·(c_OHP/c_ref)·(1 − θ)·(1 − e^{−a}), so detailed balance is exact and equilibrium puts the
adsorbate's μ̄ at the solution's. The charge conjugate to the cell's voltage is the membrane's,
measured at the inner plane, Q = C·(φ_IHP − φ_OL): Maxwell's (∂Q/∂μ_i)_V = (∂Γ_i/∂V)_μ holds with
it (test/adsorbates.test.js). Because the adsorbate's charge sits on its own plane and never in
an edge cell, the face's capacitance doesn't depend on the cell's width (booked in the edge box, it would).
One adsorbate per plane, charge on that plane (no split over two), g > −4.

A jump's projection on a strictly neutral device: a cluster of Gauss rows that charge channels
close and no terminal reads (an ε = 0 node, or a face between two such sides) has its total charge
fixed by kept amounts, so one of its Gauss rows is redundant, and nothing sets the current. That
row becomes current continuity, Σ z·F over the balance rows whose stores book charge in the
cluster. A current-held terminal whose boxes are held neutral (a 'bulk' contact's end box at
ε = 0, `chargelessTerminal`) keeps its own row, the current's balance, but at $`h = 0`$ the supply's
storage rate isn't zero: the box stays neutral while its other charged species, each a kept amount,
flow in, so the held species stores what they bring. Its row is the box's charge continuity,
$`I/F = \sum_i z_i F_i`$ over every species there. Read from the held supply alone, the held species
carried the whole current out of the box: an anion exchanger's 'bulk' K⁺ contact, K⁺ its 0.1 mM
co-ion, made the device carry $`I/t_\text{K}`$ and jumped every potential 70 RT per A/m²
(test/advance-jump-refusals.test.js: the jump is now the ohmic drop $`I\cdot R`$ to 1e-4).

### Ports

A port is the second host for a face's processes: an outside phase at a
terminal's voltage acting through a window [from, to] of one region, per area of electrode,
`area` (m²/m³) times each node's share of the window. A node's share is its box's overlap with the
window, so the window holds a·(to − from) of electrode on any grid. A point window would take its
node's whole box, a·C·h/2, a capacitance set by the mesh, so a window of no width is refused:
at a point the host is a face (a capacitive face or contact). The record places, at each node of
the window, a plate store, C·(V − zeroCharge − φ) per area, in the node's Gauss row (at ε = 0, its
neutrality ρ + aσ = 0), which is the terminal's charge; and each reaction, Butler–Volmer (or
Marcus–Hush–Chidsey), its node participants at their stores' activities. On a surface,
Marcus–Hush–Chidsey reads each surface species at its Langmuir activity $`\theta/\theta_0`$ and takes
$`\theta_0^{m+R}`$ on the whole ($`R`$ its surface reactants' $`\sum|\nu|`$): the same rate as $`\ln P + m\ln\theta_0`$ and
$`\ln Q + (m-\Delta)\ln\theta_0`$ with each at its coverage. The outside phase is one held level per outside species,
outside every block, at z·(V̂ + offset/V_T). Its readback is the port's current, and the probe's
reference shift moves `offset`. A window's end box is kept even where a contact sets φ there: its
plate's countercharge is in the contact's readback (dropped, the plate is half a cell short).
Driven by a current or through a resistance, the port's voltage is an unknown read across the
window, so layout makes it global. Three or more terminals have no cut readings (impedance reads
each terminal at its readbacks). A port held at a current conserves its plates' charge where its
window blocks (a supercapacitor's electrode): that law takes the port's own row, a border row, its
current's balance an identity there (operator.js admits a bordered law in the border); a cold
start's terminal is uncharged. At a voltage jump the window's end box beside a contact that holds
its ions charges at once, an impulse of a·C·(h/2)·ΔV: O(h), gone as h → 0.

What the pore is: its countercharge spread through its volume at one potential (Donnan's form), so
the ions' own capacitance F²Σz²c/RT per volume, (ε/λ_D)·x per wall area with x = 1/(aλ_D) the
pore's volume per wall area over λ_D, sits in series with the port's C. Which C to give depends on
x. Against a slit's linearised Poisson–Boltzmann at zero charge, 1/C should be the Stern layer's
plus (λ_D/ε)(coth x − 1/x) of the diffuse layer: in a pore much wider than λ_D (x ≫ 1), the whole
double layer, Gouy–Chapman's ε/λ_D included, and then β = aC/(F²Σz²c/RT) ≪ 1; in the Donnan limit,
a pore much narrower than λ_D (x ≪ 1), the Stern layer alone, the ions' term being the diffuse layer
itself. Between, near a pore 2λ_D across (x ≈ 1), neither is good to tens of percent: Gouy–Chapman
in C puts the diffuse part 52% high, the Stern layer alone 24% low. test/ports.test.js's pore is the wide case: 100 mol/m³ at a = 1e6 m²/m³, so x = 1040
(λ_D 0.96 nm), C = 0.2 F/m² against the ions' 751 F/m² of wall, β = 2.7e-4. It holds de Levie's line in
that model: for a z:z salt of equal D at zero charge, Z = coth(γL)/(κγ), γ² = jωaC/(κ + D·aC), exact.
D·aC enters twice: in γ, the charge density ρ = −aσ diffusing (the layer's excess conducting at bulk
mobility), and in a Donnan step at the mouth, where the pore's end sits at ψ(0) = −δV/(1 + β),
β = D·aC/κ = aC/(F²Σz²c/RT), which cancels it from the prefactor. Off zero charge or with unequal D the
closed form isn't exact, while the code still matches an independent linearised solve there, its
error second order in h (measured once, not in the suite). Where β ≥ 1, at high a and low salt (activated carbon, CDI), the model leaves de Levie's line
altogether: `solution().ports` reports β per port. The suite also holds ports against an independent linearised
solve with a reaction, and against 1.26.0's ports as a reference.

### A port's links, gates, surface and wire

A port's other parts (`species`, `bath`, `gates`, `surface`, a port on a conductor), on the same
window. test/port-links.test.js, port-surface.test.js, cable.test.js and wire.test.js hold each to a
closed form stated beside its device (test/port-rest-fixtures.js), and to 1.26.0 as a reference where
it has the feature.

- **A held level** (`'equilibrium'`) holds η at each node inside the window, x in [from, to], at the
  outside's level; it is not an unknown, and its supply, the held box's completed balance, is the
  port's. An edge between two nodes cuts that segment's link for the species (features.js cutLink,
  Scharfetter–Gummel ideal, under a model or with a flow): it runs from the free node to the edge,
  over that distance d, at the held level there with φ̂ the segment's linear interpolate (and μ°,
  c_ref read there), so a steady current into the window is second order on any grid (snapped to
  the next node it was first order, −1.6% … −2.9% on 2 µm cells; test/port-links.test.js against
  the well's closed form, and four variants against a fine grid). A node within 1e-2 of a cell of the
  edge is on it (d ≥ h/100). The boxes beside the edge are the nodes', so storage there, a source in
  that cell, and a coupled group's link (Maxwell–Stefan, eddy mixing) keep the node: first order. A window that reaches a device end node whose contact holds the species is refused by
  name: the contact's level and the port's would meet one cell apart, so the current would be the
  grid's (a well: I·h constant from h = 4 to 0.5 µm, ok, no warning); a window short of
  the contact has its limit, the drop across the gap (test/port-links.test.js). Where a held
  node is tied onward by an equilibrium link (a pinned or capacitive face), the port holds every
  node the link ties, the same level by the link, and the link between them is idle: what crosses
  it stays in the port's held boxes, whose balances sum to the port's supply either way. (Held at
  one end only, the face's tie stays a multiplier on a held level, and a voltage step was refused:
  "Newton exceeded 24 iterations" at the window's φ̂.) Two holds on one level, two ports' or a
  port's and a contact's on nodes one link ties, are refused by name.
- **A conductance or an exchange** per volume is a dissipative channel from the port's outside level
  of that species (one held level outside every block, as a reaction's terminal species has) to each
  node, w·k·(η_out − η), k = G·RT/(z²F²) or k (mol/(m³·s)). At I = 0 the outside phase still ties the
  window's nodes together: a large G, or a held level, shorts the window, and `solution().ports[k]`
  reports it, `shunt` = (Σ|I_g| − |Σ I_g|)/2, what passes node to node through the outside phase.
- **A bath** gives each linked species' level outside from its composition, μ° + RT·ln(c/c_ref)
  (ideal statistics; its region ungraded for it), against the outside's φ: the port's V with no
  `reference` or `'phi'`; with a charged species of the bath or a kit electrode `{ ion, offset }` the
  port's V is that electrode's reading in the bath, less the bath's `offset` (the public
  definition requires the reference).
- **Gates** are states of each node's block, each a fraction relaxed by a modulating channel in the
  membrane's voltage there, V_m = φ_g − (V − zeroCharge), and a gated conductance link is its law
  times Π x^p (constitutive.js gated). An axon is then a strictly neutral axoplasm with its membrane
  a port along it, and cable theory comes out: the input impedance coth(L/λ)·λ/κ, λ = √(κ/(a_m·y_m)),
  second order in the grid, while the ions' own response (~4e-5/ω of Z) stays below.
- **A surface** is a Langmuir lattice of the electrode's sites at each node: each species a level of
  the node's block (a species index past the device's: it is conserved with its reactions as a
  species is, and no readout reads it by a species' name), its amount a·w·Γ·θ (statistics.js's
  lattice, c_ref = c_max = Γ, so ζ = ln(θ/θ₀)). A port's reaction reads its prefactor in
  concentrations as a face's does (features.js kinetics, statistics.js inConcentrations): a modelled
  node participant at ln(c/c_ref) = ζ − ex, a surface species at ln θ through its lattice's excess,
  ex = ln(1 + Σw) = −ln θ₀ (excessOf). Where it meets the surface it is then times θ₀^(m − αΔ)
  (adsorption.js sited), which makes Langmuir site kinetics: forward ∝ θ₀^m, backward ∝ θ₀^(m − Δ),
  m = max(Δ, 0) (≥ 1 with `bare`), Δ the sites it fills going forward. A chemical step (no outside
  participant, a surface species taking part: Tafel's 2 H_ads = H₂) is the same with α = 0,
  k0·Π x^|ν|·θ₀^m·(1 − e^{−A}) (test/port-surface.test.js: Volmer–Tafel's steady state per node). The cold start sets a
  lattice's levels from their seeds together (start.js tier 3b), and a step's change of a lattice
  store is its closed form, θ_a′ − θ_a = θ_a·[θ₀′·expm1(dx_a) + Σ_{b≠a} θ_b′·expm1(dx_a − dx_b)]
  (statistics.js latticeChange): after − before loses ε·|amount|, and near saturation an amount
  moves (1 − θ)·amount per RT, so a surface at a bare fraction of 1e-3 jittered 1e-13 RT, above
  Newton's floor, and every step stalled. A surface whose θ₀ a reaction sets solves to θ₀ = 5e-14
  (HER through H_ads, exact per node). One whose sites no reaction fills or frees conserves θ₀, and
  its law sums amounts that hold θ₀ in their last digits: steady's Newton can't resolve the sites'
  common level below θ₀ ~ ε/stepTol ≈ 2e-8 (at 1e-9 a solve stalled on the drive's ramp), though
  advance steps it there. A held-current step onto a near-saturated surface with no capacitance
  beside it (θ₀ 5.8e-7, a 10% step) is a jump no one solve projects ("Newton stalled at V@…"); with
  the port's double layer it steps.
- **A wire**, a port on a conductor (not a host), takes no window and only the carrier's link: G per
  area (S/m²) over the conductor's one cell, G/2 a half box. A conductor's contact that connects
  nothing is admitted where a port wires it: a floating electrode, which a wire at I = 0 reads at its
  rest potential exactly.

### Insertion hosts

A host is a φ-free material: a conductor (its carrier ohmic, no φ) that also holds an inserted
neutral species, `inserted: { Li: { D, mu0, cMax, g } }`, Li⁰ = Li⁺ + e⁻ in the solid. Each node
stores c_max·vol·θ(ζ) (adsorption.js's Frumkin coverage), and neighbours exchange it by
src/host.js's hop, r = (D·c_max/h)·√(θ_L(1 − θ_L)θ_R(1 − θ_R))·2 sinh(a/2). That is Fick exactly for
a lattice gas, dissipative and antisymmetric, and in the continuum a mean-field lattice-gas flux,
mobility θ(1 − θ) (an excluded-site transition state: another gives another D_chem(θ) at g ≠ 0). The host's region
takes a grid and c0 for its inserted species. It meets the electrolyte through a port's reaction
`'Li+ + e- = Li'`: Li⁺ from the port's outside phase (the electrolyte, terminal Li⁺), e⁻ the host's
carrier at the node, Li⁰ at the node. So the port is the electrolyte with its Li reference, and
its window the host's surface layer. Its Butler–Volmer reads Li⁰ at its lattice activity e^ζ and
its transition state takes a site, times (1 − θ) per inserted Li (src/host.js vacant, Bazant's
excluded-site kinetics): the exchange current F·k0·θ^α(1 − θ)^{1−α}·e^{αgθ} vanishes at both ends of
the lattice, √(θ(1 − θ)) at α = ½ and g = 0, where the activity alone, (θ/(1 − θ))^α, grew 870-fold
at θ = 0.999. test/host.test.js holds the finite Warburg forms (coth with
the collector blocking Li, tanh with it holding Li), the chemical capacitance F²·∂c/∂μ, and a
galvanostatic charge whose inventory is I·t/F and whose rest voltage reads μ(θ). In place of g a
host's species may take its measured OCV, `ocv: { x, E, muRef, z }` (src/ocv.js): μ = muRef − zF·E(θ),
read as ζ = ln(θ/(1 − θ)) + r(θ) with r a shape-preserving cubic, its store `tableStore` and its
hop `hopTable` (host.js) carrying the table in their params; μ° then shapes nothing but the activity
a port's rate reads (test/ocv.test.js: a Frumkin table is the Frumkin host, and 1.26.0's compositions on
one table, a reference, agree to 1e-13). How to read that
voltage: the port's V less the collector's is V_Li⁺ − V_e = +μ_Li/F, rising as the host fills. An
OCV against Li/Li⁺ is −(μ_Li − μ°_Li,metal)/F, falling with lithiation: E vs Li = −(V_port −
V_collector) + μ°_Li,metal/F, with μ°_Li,metal the lithium metal's μ in the same gauge (0 where the
host's μ° is measured against it). A held current's cold start keeps the host's c0, its inventory's
only way in being the current.

### Statistics

A material's `statistics` are models in src/statistics.js. Each takes its
species' ζ = η − zφ̂ − μ°/RT to c(ζ) and K = ∂c/∂ζ, the Hessian of a pressure, so K is symmetric. The
models are Fermi–Dirac (𝓕_{1/2}, src/fermi.js, or order 0), a shared lattice, Redlich–Kister on
its own sites, and Debye–Hückel. Each species' store reads the whole model's ζ at its node, its
inputs rotated so its own comes first (layout's Maxwell check reads that one). The probe checks a
model's stores jointly: symmetric, and positive definite by Cholesky. Transport is Scharfetter–
Gummel in μ̄: the excess ex = ζ − ln(c/c_ref) enters the drift, so the flux is zero at a level μ̄
and is −(Dc/RT)∂μ̄/∂x in the continuum (the generalised Einstein relation, D the dilute
coefficient); on a grid it is second order, not exact as ideal SG is (a Fermi–Dirac segment 1–3%
off at |Δζ| = 0.5 and a drift of 10, up to 11%: numerics.md). The excess comes from the model in
the log domain (statistics.js excessOf), so a flux stays finite, and tends to ideal SG's, where c
underflows. A non-convex Redlich–Kister is refused at construction. With μ̄ the unknown, its
isotherm has three compositions at one level inside the loop, so no state can sit on the
unstable branch, and the condition is a property of the parameters. Debye–Hückel's dilute branch
folds at high ionic strength. A level past the fold has no composition, and the cold start names
it (its φ̂ search, start.js bisect, scans at half a unit where its doubling steps jump over the
window in which every ion is short of the fold: 10 mM HCl's is 11 RT wide, 58 RT from 0); conditions.js refuses a state within 1e-6 of the fold (Δ/2κ, statistics.js dhMargin, whose κ
reaches that margin by Newton from below where the fixed point crawls, which gave up at about 0.01, 2%
short in ionic strength; test/statistics.test.js), and a
driver whose step crossed it names it where it said "overflows". Short of the fold the law can be
past where it means anything: it is first order (linearised Poisson–Boltzmann, the cloud outside a),
so a state with some ion's |ln γ| > 1 or κa > 1 comes back with a warning (`statistics.debye-huckel`
in every verb's and solution()'s `warnings`; a z:z salt's fold has |ln γ| = 2(1 + κa), so the warning
always comes first). That bounds meaning, not accuracy (1:1 at a = 4 Å in water: κa = 1 at 0.58 M).
Under ideal statistics an e⁻ or h⁺ past a quarter of its c_ref is warned of the same way: there
Boltzmann's c at a level is 8.5% above Fermi–Dirac's, and at 5 N_c a junction's V_bi is 42.9 mV
off. adsorption.js's Frumkin coverage (a host's lattice too) is the regular solution, one solver.
A face's analytic diffuse layer is Gouy–Chapman's isotherm, of ideal ions, so beside ions under a
model it is refused at compile by name (definition.js layerIsIdeal); a layer resolved in cells
(ε > 0) takes the model like any node. A material that is strictly neutral and holds only neutral species is φ-free (and so is
every material of a device that holds no charge anywhere, whatever its ε: definition.js uncharged; its ε then reads 0,
the ε = 0 twin's model to the bit, and describe() says φ decouples): it has no φ̂, its
contacts take no φ law, and a face between two such materials ties no φ: it is its links alone, and
takes no alignment (before, refused as "a pinned face beside a strictly neutral side", two gases
couldn't be joined). A pinned face beside an ε = 0 side holding charged species stays refused: its
countercharge has no plane charge and no field to sit in.

### Graded regions and band data

A region's `grade` gives a species' μ°, c_ref and D, and the region's ε, as profiles
{ x, values } against the device's x. μ° and c_ref are read at nodes, D and ε at segments' midpoints
(definition.js gradedAt, the one reader: a face's step reads the edge's levels through it). A
graded c_ref enters Scharfetter–Gummel as its ratio ρ across the segment: −ln ρ in the drift and
+ln ρ on the right end's activity (statistics.js sgStat's ρ for a Fermi–Dirac species), so a level
μ̄ still carries exactly nothing. c_ref can be graded only for ideal and Fermi–Dirac species.
`fixedCharge` may be a profile too, read at each node: a box holds its node's value, so
a step at a node is off by half its jump times the box, one between nodes exact (device.md). src/data.js holds the band data: silicon's N_c, N_v and E_g
are one set, Green (1990)'s, with his temperature laws, so n_i(300 K) = 1.07e10 cm⁻³; later work,
not opened, puts it at 1.00e10 and 9.65e9. Its head comment gives each number's source, whether it
was opened, and how to use another n_i.

### Cross-sections

`geometry` (spherical or cylindrical shells about a centre r₀ to the left of x = 0, or
`{ area: { x, values } }`) gives the grid a cross-section A(x) (grid.js `applyGeometry`): each
box holds ∫A dx, and each segment's transport acts through its length over ∫dx/A, which makes steady
diffusion between two nodes exact for any A (the 1/r and ln r profiles on any grid). A face, a contact
and a port window sit at a point of A(x). The records carry it two ways:
- a channel with a rate law takes a `scale`, the cross-section its per-area rate acts through. A
  segment's is its effective area; a face's law's or a contact's, A there. layout.js scatters its ν
  times the scale, never its affinity, and keeps the declared ν beside it as `stoich`, which facts.js's
  conserved combinations read (integer) and the steady and step checks multiply back by the scale.
  A channel's rate therefore stays per area: a face's Butler–Volmer reads as it would in a slab;
- a store at a face or a contact takes A in its parameters (the diffuse layer's A and B, which keeps
  its Gibbs relation with its charge; an adsorbate's sites; a conductor face's and a plate's C).

Currents, supplies, charges and amounts are then totals (A, mol/s, C, mol; per metre for a
cylinder), and an `I` drive, a series `R` and the impedance with them; concentrations and a face's
rates stay per volume and per area. A cross-section may vanish only at an end (a sphere's centre),
whose contact must connect nothing. Flow is planar only. test/geometry.test.js holds steady
diffusion to a sphere and a cylinder, and through a profile (exact on any grid), Cottrell with the
spherical term, a sphere's uptake from its surface, Debye–Hückel around a charged sphere, and a
leaky spherical capacitor's admittance (σ + jωε)·4π/(1/r₀ − 1/r₁), exact on any grid.

### Flow and mixing

A region's `velocity` (m/s toward +x, uniform: incompressible in 1D) carries every mobile species by
exponential fitting with the flow's Péclet number Pe = vh/D in the drift: constitutive.js `sgFlow` is
`sg` at the inputs e − Pe and d − Pe, so the steady convection–diffusion profile is exact between
nodes at any Pe. Advection is neither a dissipative channel nor a store: it exchanges free energy
with whatever drives the liquid, in the continuum v times the solute's osmotic-pressure drop
(−v∫c ∂μ/∂x dx = v·(Π_in − Π_out)): the pump's work against it. So a flow's channel is `driven`, `work: { by: 'flow', name }`, and
its law splits r·A exactly for its fitted profile: along a segment N − v·c = −(D/h)·c·η′, so the
profile dissipates (D/h)∫c·η′² ds = r·A + v·I ≥ 0, I = ∫c dη = Δc + d·∫c ds in closed form, and the
pump puts in v·I (`carriedPower`; for a neutral species the flow carries at the ends' logarithmic
mean). In doubles that ≥ 0 holds to the rounding of the terms summed: near rest (c_L = c_R, d = 0)
r·A and v·I are first order and their sum second, so the booked dissipation is within 16ε of
|r·A| + `carriedScale` (Δc formed as c·expm1, from the larger end), and of either sign below that.
probe.js byKind runs `flowSplit` on it (the dissipation ≥ 0 at random states, half of them near rest,
down to 1e-15 of the span; it needn't vanish at A = 0, the level rising and falling again across a
cell), and the ledger books v·I as the
pump's exchange and r·A + v·I as dissipation, exact on any grid (a split at the mean level's
concentration is second order: 1.131 and 0.430 of the exact dissipation on 8 cells at Pe 40).

A region's `mixing` (D_mix, m²/s) is eddy mixing, −(D_mix/RT)·P∇μ̄ with P = C − (Cz)(Cz)ᵀ/(zᵀCz):
one coupled group per segment over the mobile species (constitutive.js `mixing`), its c̄ each species'
logarithmic mean of its two ends, so it conducts no current (zᵀP = 0), adds D_mix to a neutral
species' diffusivity exactly, and is zero at a level μ̄. Its projected drive is written without the
cancellation e_i − z_i·q has. Both are under ideal statistics (a statistics model's flow and mixing
are refused by name). test/flow.test.js holds the convection–diffusion profile and flux at Pe from
−40 to 40 on three grids, D + D_mix, a binary salt's junction EMF unchanged by mixing (its grid's
change vanishing at second order; a mixture's moves, HCl + KCl from Planck's toward Henderson's,
0.62 mV, held against an independent BVP), and a front against Ogata–Banks: its centre moving at v and spreading
as √(2Dt).

### Light

`light: [{ name, material, makes, from, to, toward, flux, alpha | rate }]` is a declared external
source: Beer–Lambert's G = Φα·e^{−α·depth} (or a uniform rate per volume) over [from, to]. Through a
cross-section Φ is per area at the face it enters by and the beam spreads or converges with A, its
photons conserved (A(x)·Φ(x) = A_entry·Φ·e^{−α·depth}): each node of its material takes what's
deposited in its box, A_entry times the planar closed form, so the light makes A_entry·Φ·(1 −
e^{−αd}) on any grid, d its material's length in [from, to]; it can't enter where A = 0. Its depth is
the path through its own material: other materials are transparent to it, so a window in front
passes the beam intact, and two runs of its material share one beam (test/light.test.js; a beam
absorbed by two materials is one source per material, each seeing the flux that enters it, planned).
What isn't absorbed leaves the device. Each node's channel is `driven`,
`work: { by: 'light', name }`, a constant rate: r ≠ 0 at A = 0, the second law's second kind. Its rate doesn't depend on the quasi-Fermi splitting, so
there's no stimulated emission or band filling in it: detailed balance with the light (Shockley–
Queisser's) appears only if you add radiative recombination yourself. What
it makes (`makes`, 'e- + h+' by default) balances its charge. probe.js `ledger(model, state)` is the
second law's book at a steady state: since each solved balance row's rates sum to 0 there, Σ s·r·A
over the species channels is Σ R_h·η_h over the held boxes, so what the light brings in at the
levels of what it makes equals the dissipation plus what leaves each terminal, to rounding. A
reaction's fixed participants (a solid, the solvent, a gas at a set pressure, at its μ) put a
constant in its affinity, −Σν·μ/RT, that no level of the device carries, so the book counts its
r·a·RT as input too, `fixed: …` by the reaction's participants and path: what that reservoir brings
in (test/fixed-participants.test.js: a sink into a solid, H₂ evolution into a gas, iron driven). That
book is an identity at a steady state (the balance rows sum to zero), so its content is each
channel's r·A ≥ 0; and "what the light brings in" is the generation times the quasi-Fermi
splitting, not the photons' free energy: thermalisation is outside it.
test/light.test.js holds a uniformly lit absorber (n = n₀ + Δ exactly; V_oc its quasi-Fermi
splitting), the short-circuit current qG·L·tanh(d/L), V_oc against kT·ln(I_sc/I₀ + 1), Beer–Lambert's
totals through a slab and a sphere, and the ledger at short circuit, open circuit and under load.
About equilibrium the light obeys Lundeberg and Koppens's reciprocity (arXiv:2011.04311, Eq. 9;
Rau–Brendel's, Donolato's): a pair made at x sends I/(F·g) = (δV_h(x) − δV_e(x))/δV_b out of a
terminal, δV the dark device's response to a bias there. test/consistency.js `checkReciprocity`
computes both from one DC factor (the light's channel driven as a source through a port of its own;
impedance's response at the node the light names) and finds them equal to rounding, 64ε of the map,
since the operator at equilibrium is symmetric in the levels: a p-n diode with and without SRH,
graded μ° and c_ref beside a face, a sphere and a cylinder (test/reciprocity.test.js), and the
absorber against Donolato's cosh((d − x)/L)/cosh(d/L). (Refined only to impedance's default 1e-13
the routes differed by up to 8.5e-13, 3800ε: the solve's stopping point. An off-affinity slope of
1e-9 at A = 0, a pair's h⁺ made at the next node, and a downstream scatter weight of 1 + 1e-9 all
show, the last through a cross-section: on a slab impedance's integer weights refuse it first.)

### Starting profiles and Maxwell–Stefan

A region's `c0` per species may be a number, a table `{ x, values }` against the device's x, or a
function of x; each node's seed is its value at the node, checked positive at
every node. `solve(model, null)` keeps a sealed stretch's seeds' total (a diffuse layer's excess,
which no c0 seeds, counting 0, as in advance's projection: the layer forms from its edge's ions, so the
inventory is c0's whichever start converged); `advance` from a null state
projects onto each node's seed (at a held current or behind R too, numbers or a profile, each
terminal whose V is an unknown pinned at its V at rest, one that stores nothing solved from its current's
balance instead, `diagnostics.start: 'seeds'`; only a device
with no c0 written starts at rest there), and its cold start (`coldStart(…, { seeds: true })`) puts each
seeded neutral store at its seed by its law's inverse, so a start 12 decades below a held level no
longer climbs an exponential's side in the projection's Newton; its local neutrality counts each
seeded charged store at its seed where the box keeps another that follows φ̂ (not in a diffuse
layer's edge box, whose excess would be that one: the salt cell cold at 0.5 V stalled), so a c0 for one carrier
starts neutral around it, the others following (a Ge bar's hole packet had started charged, its
electrons flat beneath it: test/haynes-shockley.test.js). A charged store the
projection keeps at its seed (its compartment unheld, its box free of a diffuse layer's excess)
starts at its seed's level where a reaction would set it at zero affinity, and a row two such
stores share (the half-boxes at a face between regions) where they hold their seeds' total: a
trace of Fe²⁺ beside an iron port had started 21 RT above its seed. So does such a store sealed in a
stretch no reaction or hold reaches, in place of tier 4's one flat level at its seeds' total: a salt
bridge's 1e-6 mol/m³ trace of K⁺ in HCl beside 3.5 M KCl had started 21 RT above its seed, and the
projection's Newton ran out of iterations walking it down. The projection's pins (a
held current's terminals at their V at rest) are the cold guess's terminal voltages too, so the
levels a port's hold feeds start from the V̂ the projection holds. Each closed cluster's net
charge is checked after it converges, and a seed charged in a strictly neutral region is refused,
naming the node (the facade refuses such a `c0` before the call, definition.js c0OffNeutral; this is
the projection's own guard, for a raw `advance(model, null)`), where it had passed with its charge
into the first steps. test/c0.test.js,
test/cold-starts.test.js and flow.test.js's pulse (a Gaussian's centre at x₀ + vt, its spread
√(2Dt), second order) hold it.

A material's `maxwellStefan: { closure, D: { 'A|B': Đ } }` replaces its species' own D with a
concentrated mixture's transport (src/stefan.js): every species of the material takes part and
every one moves, its flux its velocity in the lab. Per segment that is two channels per species: its
diffusion, one coupled group N = −C·Q·M⁺·Qᵀ·C·Δη/h with M the friction Laplacian and Q the frame's
projection (L symmetric and positive semidefinite at any state, byKind's coupled check, zero at a
level μ̄), and what the lab's motion carries of it, c̃_i·u_ref with u_ref = (v − Σ v̄_k J_k)/(Σ v̄_k c̃_k),
so that Σ v̄_i N_i = v on every segment exactly (a driven channel, work by the closure's pressure: its
total r·A per segment is −u_ref·Σ c̃_i Δη_i, the discrete Gibbs–Duhem residual times the volume flow).
The diffusion is in the volume frame, Σ v̄_i J_i = 0, for a liquid as for a gas. The ideal stores are
ideal on the molar scale per box at a fixed volume, and under the closure that free energy is
Flory–Huggins athermal mixing: each species' potential is its store's level plus v̄_i·λ̂, λ̂ = p̂ − c_T
the closure's pressure (RT units; p̂ the mechanical pressure), which Gibbs–Duhem at a uniform
mechanical pressure sets. So "ideal" for a liquid under a volume closure means ideal per unit volume:
a salt's thermodynamic factor is 1 − φ_e + φ_e·v̄_e/(ν·v̄_S), to first order 1 + (r/ν − 1)·φ_e against the
dilute law (r = v̄_e/v̄_S: under 1% per mol/L for a small salt in water, a factor of 3.2 for sucrose at
1 mol/L), and a solute of v̄ 0 keeps the dilute law's 1. The readouts' factor is that one, on the molar
scale (1 + d ln f±/d ln c; Newman's tabulated molal factor is φ_S times it), the salt's volume taken up
by the readout's solvent, the neutral species filling the most of the node's volume. A liquid of two
species or more taking room carries λ̂ in its levels: each node has the unknown λ̃ = v̄_max·λ̂, its row
uniform mechanical pressure, Σ(v̄_max − v̄_k)n_k + vol·(1 + ε) + vol·λ̃ = vol·p̃ (the box's closure taken
out, so λ̃'s own coefficient doesn't cancel), a reservoir's λ̃ by its closure, p̃ = v̄_max·p̂ the region's
(a border unknown set by its first reservoir; in a sealed region, where ε keeps the volume, the ambient
pressure, the solvent's pure liquid's p̂ = 1/v̄_S, so a molar level held there is its full potential in
the dilute limit; 0, the levels' reference, in a liquid whose solvent isn't known). The levels are then the full potentials: a contact, a port, an electrode or a face
holds or links the potential the species has, Σ c_i∇η_i = 0 at a uniform pressure, and the carried
channels' work is the discretisation's residual (5e-8 of a polarized cell's dissipation). Li | salt |
Li's steady resistance is friction's alone, 9.648e-5 Ω·m² at 1 M whatever the thermodynamics; with
the levels short of v̄_iλ̂ (before) it read 9.762e-5 and booked 1.2% of the dissipation to the pressure.
So a reservoir's levels are full potentials, μ_i = μ° + RT·(ln(c_i/c_ref) − v̄_i·c_T) + v̄_i·p, and two at
different pressures at a region's two ends are refused by name (their compositions and the Pa between
them). Where one species alone takes room (a solvent, every solute of v̄ 0) the others' levels are their
full potentials already and λ̂ moves that one's alone: water held, passed or reacted reads van 't Hoff's
$`\bar v_S\,\Delta c_T`$ (a port beside a salt gradient, a face into a gel, A = S at a contact's pressure:
test/stefan-frame.test.js). Its amount is the closure's, so its balance is fed by the velocity alone,
every term vanishing where v does, and the λ̃ rows leave rounding in v (1e-21 where v is exactly 0):
row-floor.js lends such a row the velocity's resolution by the rows that read it,
$`\min_q 2\varepsilon(\mathrm{scale}_q + \mathrm{rowJ}_q)/|\partial F_q/\partial v|`$ (their rounding: a row's terms and its
sensitivity per RT) times its own $`|\partial F/\partial v|`$, the ideal link's rule for a multiplier on
the rows' rounding rather than their floors (their floors lent 1e-10 mol/(m²·s) to a port cell's water
rows moving 7.7e-10 per node, and a warm solve with the polish skipped returned the port's water and
the bath's 40× apart; the rounding lends 5.6e-14, about $`\varepsilon c_S D/h`$, below which the polish
alone puts the water's flux right),
in Newton's test, the discarded law's telescoping, the one-flux identity and branch's tangent. An end
whose contact holds every species that takes room is open to the volume (a reservoir of it), whatever
species of v̄ 0 it blocks. A liquid of two species or more taking room with ε > 0 is refused: in a charged layer the
pressure carries the Maxwell stress too; a solvent that alone takes room under ε > 0 keeps its store's
level, and holding, passing or reacting it short of an open end is refused by name there. The matrix's frame (Newman's: the solvent's potential from
Gibbs–Duhem, its own level never entering) is not used: a different thermodynamics from the
solvent's own store, it booked the gap as flow work at v = 0 (a sucrose cell read 1369 W/m² of flow in
a dissipation of 1862, its check ok), and with the solvent picked as the neutral species of largest v̄
it took sucrose for water's solvent. Each concentration in C is that
species' own Scharfetter–Gummel mean, so the dilute limit is SG exactly, times c̄_T/c̃_solvent (first
order in the solutes' fraction), and binary diffusion through a stagnant gas is exact on any grid
where c_T is uniform; the coupling between species is second order.

`closure` is required: `{ total: c_T }`, an ideal gas at uniform T and p (every v̄ = 1/c_T), or
`{ volumes: { A: v̄, … }, solvent? }`, a liquid, Σ v̄_i c_i = 1 over every species (one at least taking
room; a species of v̄ 0 takes none). A liquid's solvent is its one neutral species taking room, or the
one `solvent` names where several do: its pure liquid's pressure, p̂ = 1/v̄_S, is the ambient one, at
which a sealed region sits and the kit's bath() writes its levels (docs/kit.md). Each box keeps every species' balance and its closure, a row per box
(layout's `closures`: Σ w·amount + constant over the box's stores, in the amount of the species taking
the most room), and each segment carries the volume-averaged velocity v as an unknown of its box
(features.js `mixturePlan`): summed with v̄ over a box's balances, the closure makes v step across the
box by the volume its sources make, one first-order equation per box in the block-tridiagonal
structure. So v is uniform where nothing makes or takes volume, and a port's window or a reaction
that makes volume steps it. An end whose contact holds every species of the mixture is open (a
reservoir; its levels must keep the closure, checked at compile where they are all neutral), else
closed; a face is closed (a face passing every species is refused: both closures would set one
composition). One open end (Stefan's tube, its top open): v is set at the closed end. Two: v = 0 on
the first segment, equal pressures with no viscous drag modelled, so v = 0 throughout, and a source of
volume there is refused by name (how it divides between the ends is drag's). None (a sealed cell, a
plating cell, a membrane-bounded tube): the region's compression ε (Σ v̄c = 1 + ε, one global unknown,
the last box's closure, its free species' level beside it in the border: at an equilibrium a matrix's
level enters nothing but its closure, and the interior pivoted on rounding there) keeps every species
conserved; it stays 0 wherever the ends' volume fluxes agree (sealed; a plating cell at ε_r = 0,
Kirchhoff making the Li⁺ in and out equal), and for a gas 1 + ε is the pressure ratio p/p₀ (a sealed
tube where a reaction makes moles, or a gas trapped while another passes its ends: physical, its Đ
held at the closure's). A liquid's ε past 1e-6 and a gas's past 1e-2 are warned
(`mixture.compression`, conditions.js), and a liquid region with no open end refuses a reaction that
makes or takes volume, and a port passing a neutral species that takes room (a charged one's passage
is tied to the other terminals' by Kirchhoff, so volume-neutral where their species match). `solution().mixtures` reads each region's velocity per segment and
its compression. A start (start.js tier 6, step-start's projection) sets each closure's free species
(the matrix, else the unheld neutral species taking the most room) from the closure. A region's c0 may
leave one species out (the closure gives it), and with every one given must keep the closure to
1e-9. The solvent's frame (`frame: 'solvent'`, `solvent: name`), in which a named species stood
still and a supply from outside each box kept its closure, is refused by name with the rename: in a
transient it relaxed a closed cell at the true rate over the solvent's volume fraction (a 90:10 gas
tube at 10 Đ or 1.11 Đ by which gas was named), and Stefan's tube filled 1% to 15% slow. The mass
frame's law is built, but a device in it is refused: each box's mass is then a conserved combination
per node, which facts.js can't yet find. `solution().electrolytes` reads a binary electrolyte's t⁰₊
(relative to the matrix), κ and thermodynamic factor at each node from the model. test/stefan.test.js
and stefan-frame.test.js hold Stefan's tube (binary, exact from a uniform start, by solve and by
advance; its filling against Arnold's solution; ternary against the constant-flux solution, second
order), two gases joined at a face, sealed gases and liquids relaxing at the true rate (a salt's at φ_S·D times its Flory–Huggins
thermodynamic factor), a sucrose cell between two reservoirs (its flux Flory–Huggins's, no work by the
closure's pressure at v = 0), two
reservoirs, reactions and exchanges that make volume, the compression, a liquid's volume closure
against its polarization's closed form, impedance's Warburg time, the readouts for 2:1, 1:2, 3:1 and
2:2 salts, a drawn Butler–Volmer face (its draw reading each participant's Đ with the matrix, the
dilute limit, draw.js), the dilute limit, a concentrated electrolyte's readouts against Newman's forms
and its steady polarization and limiting current, a concentration cell's EMF with transference, the
mass frame's law, and the probes and every driver.

### Transients

`src/advance.js` advances held-voltage controls with backward Euler or variable-step BDF2.
The step equation uses a stable finite change of each store from `storage.js`. For a dilute
species the change is the old amount times `expm1` of the change in its reduced activity.
Only the Jacobian uses the storage derivative. `step-equation.js` applies the time formula to
continuity rows and retains the algebraic equations in their own units. It checks conservation,
Kirchhoff, stretch and process budgets, and flux cuts before accepting a step. A stretch's or
process's budget allows each of its reactions what a level change of `levelTol` across it moves its
rate (the unit Newton's row test admits, the steady audit's `levelReach`): a trap's capture, its
one-way rates ~3e16 times its net in a neutral region, was otherwise refused at every step. Each
store's allowance in these audits is what the last Newton correction moves it by, and that move's
rounding, $`8\epsilon`$ of its inputs' terms, as a channel's: where the correction is the mode
that shifts $`\hat\phi`$ by $`\delta`$ and each level by $`z_i\delta`$ at fixed amounts, a quiet
box's input moves by an ulp of $`\delta`$ or by exactly 0, and the history term of BDF2 carries the
step before's ulp. Without it, fixed steps at a held current beside a strictly neutral
electrolyte were refused at a flux cut on a coin flip of which box's correction cancelled exactly
(stress's react 1, every step of 1e-13 to 1e-10 s).

On a short step a closed charge cluster can use charge continuity in place of one Gauss row.
With all terminal voltages prescribed, the replacement row reads the sum of charge rates alone.
The cluster's total charge is fixed, so both charge increments in the summed BDF2 balance are zero.
Feeding the computed previous increment
back into that row divided its roundoff by the trial step length. At a nearly uncharged Fe redox
face this produced a current defect even while the sampled voltage was still at open circuit.
The individual balances retain their BDF2 history and the step still audits their physical budgets.
The alternate discretization with current or series-resistance terminal rows retains its history term.

A cold call solves Gauss, ties, and independent initial storage together in `step-start.js`.
An ideal species link preserves the combined initial amount at its endpoints during this
projection. A held contact's species supply includes its half-cell storage change. Both
capacitive plate stores and Gauss readbacks contribute displacement current.

A drive callback returns `{ V: { left, right } }` with voltages in volts. Give each kink and jump
in `breakpoints` and use `drive(t, 'left')` and `drive(t, 'right')` for the two limits of a jump.
Sampling the starting state's exact displayed V preserves its thermal sample when the conversion
through volts would otherwise change it. Other voltages still use the ordinary drive conversion.
The method restarts at an edge. At a voltage jump, the driver projects Gauss at fixed independent
particle inventories before taking a step. Each Gauss row it keeps is read as its change from the
sample before, the sample's residual carried, and the steps after it take that stable form (below)
first: read absolutely, the projection repaired the sample's residual, a rounding of a box's charge,
and moved the mode $`\varepsilon`$ alone holds by up to $`\epsilon_\text{mach}\,\Delta x\,\ell/\lambda_D^2`$
thermal units whatever the jump's size (twin starts $`10^{-16}`$ RT apart came out $`1.1\times10^{-5}`$
RT apart 10 ps after one, 10× the promise at rtol 1e-6; differenced, $`2\times10^{-14}`$). Its Newton starts with each held contact box's φ̂ moved
with the box's held levels (its stores' inputs, so each carrier's ζ, unchanged, and a trapped
state's level beside it with it), and caps an iteration at 10 in the largest change of a store's
input rather than of a potential: a jump moves every potential together while the kept amounts fix
each ζ, so a diode takes a 0.2 → −50 V jump, its impulse the geometric capacitor's ε·ΔV/L. The
cold start and a jump are each one Newton solve with no continuation; where it fails, the refusal
says what reaches the drive instead (steady's state, or a ramp), and a null start's step failure
says so only within its first 100 accepted steps, where the steps can still be following the cold
guess's relaxation. `state.impulses` lists the jump
time and each terminal's instantaneous charge in C/m². The first step measures regular current from the projected state,
and the next step uses BDF2 if its ratio is eligible. Fixed steps use `step` in seconds.
If fixed-step Newton stalls, or a species cut fails its audit at any step, the driver can retry
the same step from the last accepted sample on summed island rows. The sum cancels strong internal
transfers before the factorization, leaving the weak fluxes and storage that set the island's
level. Every original physical row and the cut audit still apply. After a successful retry
the driver tries the island basis first on later steps at unchanged drive. (An adaptive step that
stalls is halved, the controller's answer to a step too long for Newton; one whose rows converged
and whose cut missed has lost an island's level to round-off, which no shorter step mends: a MOS
gate step's inversion fill was held near 0.2 s for 1e5 s of it.)
A call qualifies its start: every algebraic row within its floor, `rowTol` of its terms plus
`levelTol` of its sensitivity. Beside a conductor every Gauss row is stepped as its change, the start's
residual carried and never repaired, so that residual is a rounding of the row where it was last set
absolutely, not where the state is now. Where a row's terms pass through zero (an interface at its point
of zero charge), the floor at the state falls under it: on the bistable page's electrode behind R, the
plane's residual sat at $`-3.7\times10^{-21}`$ mol/m² while its gross fell from $`3.6\times10^{-6}`$ to
$`3.3\times10^{-8}`$, and a chain of one-step frames refused, as inconsistent, the state the call before
had returned. So a state carries each carried row's allowance (`state.gaussAllowance`): the largest floor
the row has had at a state of its trajectory since its residual was set. A restart holds the row to that,
the state a call returns is qualified against it before it is returned (a residual past it is a drift the
steps made, refused in the call that made it), and a switch of a drive's kind keeps it (carry's rule 5); a
solve's, a cold start's or a projection's state brings none. In DAE terms the steps integrate the
differentiated constraint and accept its drift-off at rounding; the allowance bounds that drift by the
trajectory's own floor rather than projecting it away, which would move the mode $`\varepsilon`$ alone
holds (below).
When Newton reaches its limit with every row passing for its last four iterations, or a
converged step fails a storage audit (a species cut, a stretch, a process), ordinary Gauss rows
can be retried as $`\Delta F`$, the changes in field and stored charge from the step's start $`x_0`$,
with the start's residual $`F(x_0)`$ carried, as beside a conductor. What the retry holds: Newton's
correction to `stepTol` on the differenced rows, whose rounding is $`\epsilon_\text{mach}`$ of what
the step changes; the absolute Gauss rows to their own row tolerance, at their rounding, which is
$`\epsilon_\text{mach}`$ of a box's charge; and the usual audits. The driver counts these retries in
`diagnostics.gaussRetries`; after one succeeds, later steps try the stable form first (counted in
`diagnostics.gaussFirst`), and so do later calls, the mode carried in `state.history` (re-entered on
the ordinary rows at each call, a chain of 100 calls took them to their rounding, 3.2× its promise at
rtol 1e-8). A call from a state no step produced (a solve's, a cold start's, a carry's: one with no
history) takes the stable form from its first step, as the steps after a jump do: on the ordinary rows
that first step repaired the start's residual, itself a rounding, and moved the mode
$`\varepsilon`$ alone holds by up to the floor below (a cell held at rest, nothing driven, by
$`6.95\times10^{-7}`$ RT, 6.3× its promise at rtol 1e-8; twin starts $`1.3\times10^{-5}`$ RT
apart); in the form the rest is its start to the bit. Under adaptive steps a step it misses is rejected and retried at half the length in the
same form (`diagnostics.gaussFirstMisses`); a second miss before a step is accepted, misses past a
tenth of the steps, or a fixed step's miss take the step on the ordinary rows and their retries, as any
other step, and the mode ends there (`diagnostics.gaussFirstFallbacks`, said under the promise by
`advance.gauss-fallback`: those rows' rounding is not truncation, which is all the carried error
sees; fallen back at every fifth step, the cell came out 17× its promise at rtol 1e-7). The absolute row
sums a box's charge, $`F\sum_i |z_i| c_i \Delta x`$, and rounds at $`\epsilon_\text{mach}`$ of
it. At steps far below $`\varepsilon/\sigma`$ the mode that shifts $`\hat\phi`$ by $`\delta`$
and each level by $`z_i\delta`$ leaves every amount unchanged and is held by $`\varepsilon`$
alone, so that rounding moves it by about $`\epsilon_\text{mach}\,\Delta x\,\ell/\lambda_D^2`$
thermal units, $`\ell`$ the distance to the held end. On electrolytes $`10^5`$–$`10^6`$ Debye
lengths long that was $`4\times10^{-7}`$–$`4\times10^{-6}`$, above Newton's floor, and five stress
transients stalled at femtosecond steps on it (test/advance-gauss-floor.test.js). Adding the start's
computed residual back instead, $`F(x_0) + \Delta F`$, repairs it to that rounding at every step and
so re-injects one rounding a step: at `rtol: 1e-6` five starts $`10^{-16}`$ RT apart ended up to
$`7\times10^{-6}`$ RT apart, where the promise is $`1.1\times10^{-6}`$ RT a potential. Carried, they agree
to $`10^{-8}`$, and over 1,000 fixed steps the carried absolute residual stayed within 1.2
$`\epsilon_\text{mach}`$ of its row's scale. The mode doesn't end as steps grow past
$`\varepsilon/\sigma`$: ended at 100 times the step that began it, the ordinary rows stalled again or
took their floor, at up to 1.9 times the factorizations.
The driver reports steps that fell back to BE because of their ratio in
`diagnostics.ratioFallbacks` and the largest such ratio in `diagnostics.maxFallbackRatio`.
By default (`errorEstimate: 'milne'`) a BDF2 step's error comes from the trial against a quadratic
predictor through the last three accepted samples, Milne's device: one Newton solve a step where two
half steps take three. The gap is taken in the stored amounts, where BDF2's error is (each store's and
each terminal charge's change against the predictor's through the last three samples' storage), and
passed through the step's own factor, $`e = J^{-1} a\,(\text{the gap's rows})`$ (`step-equation.js`
`storageRows`, one substitution): that gives the potentials their share and leaves a stiff or algebraic
row only what its coupling gives it. Its norm is the states' between the trial and the trial less
$`e`$, read to first order from the trial's own evaluation (each potential's gap $`e`$, each store's change
$`S_x e`$), scaled to 1.5 times the step's local error, what a step commits at equal steps (BDF2's error from
its own history, the last step's leaking through $`b/a`$, is $`3/2`$ of the error from exact history
there). Its terminal check is on the charge each terminal passed,
$`\Delta P = (h I + b\,\Delta P_{-1})/a`$, BDF2's own integral of the current, which errs as a state does
at any step ratio, rather than on the currents, whose differencing bias changes with the step ratio
(at every landing of a record) and whose round-off goes as $`1/h`$. The predictor's chain is carried
from call to call in `state.history.milne`. A call that ends near a steady state, after steps long
against an oscillation they followed, asks `stability()` there and warns where a mode grows
(`advance.unstable-rest`): local error control holds each step, and a growing mode stepped over at
long steps is damped, not seen (advance.js's head says what the control covers). A chain of calls
carries the check's outcome with its tracker (`state.history.wobble.checked`), so it checks once, as
the straight call would: later calls carry it (`diagnostics.restCheck.carried`, an unstable verdict
said again) until the state has moved, summed over its steps, as far as could change it (to within
reach of the steady state the check measured, or out of the neighbourhood it judged), or a new
oscillation, a jump or a breakpoint starts a new record; a check a budget cut short is run again only
with more than twice the budget it had. (Per call, a pump-less axon's frames each solved again for its
run-down steady state, 4.6 RT away, ~120 ms a call.) The first three steps after a call's start (or its
carried chain's), a breakpoint or a jump, a BE step, and every step under `errorEstimate: 'halves'`,
compare the trial to two half steps instead, using the state and terminal currents; that current
comparison counts the two solves' round-off floors from differentiating the charge balance in its
scale (subtracted from the gap, the ratio jumped from 0 to several times the scale over a factor of
2 in $`h`$ where the floor is about the scale, and the step control chattered on it).
The default starting step is bounded by the interval and the continuity Jacobian's rate scale.
Use `maxStep` to resolve narrow features of smooth drives that could fall between samples.
If the call runs out of `numerics.maxAttempts` after an adaptive trial with an error estimate,
the refusal gives the trial's size, whether it was accepted, its local error ratio, and the
potential, stored amount, or terminal current with the largest ratio.

Each terminal's current at the returned time is read from the state, not from the last step's
storage difference (`src/state-current.js`): with $`K^\mathsf{T}\lambda = \partial T/\partial x`$, $`K`$ the step's
matrix at $`h = 0`$ and $`T`$ the terminal's stored charge, $`I/F = \sum g\,R - \lambda\cdot F`$ (plus the drive's
rate through the held voltages), the discrete Shockley–Ramo theorem. Where $`K`$ itself is singular, each
row the trajectory solves as a rate is read as one (a conductor's node that stores nothing, a terminal's
row with a conductor's folded in, a closed charge cluster's continuity: `src/step-equation.js`'s reading
form; a gate whose V is an unknown joins the window it charges into one cluster, its row among the
cluster's sources, which a floating gate over part of a strictly neutral region needs); a terminal that
stores nothing has $`\lambda = 0`$. Where every terminal but one is a source (a held current, a
source behind R), that one's current is minus their sum, Kirchhoff's, exactly, and its error is theirs:
the device's total charge is zero at every instant, which each step's state holds and the carried
error's linearization needn't (through its Ramo weight, a bath contact at open circuit read thousands of
times its zero current's scale); its weight, where it stores something, still splits it into
displacement and conduction. The last step's own reading, which
closes its charge ledger exactly, stays as `ledger`. Beside each current advance carries its error:
the numerical states solve the step's rows, the trajectory solves them with BDF2's defect
$`-c_3 h^3 \ddot F`$, so one back-substitution a step with the step's own factor carries the
linearized error forward (through a cut's or an island's equation, through a jump by differencing
its projection, and from call to call in `state.carried`). A current's error is read from it as
$`\nabla I\cdot E`$ at the state ($`\lambda`$, the Ramo weight, doesn't move with the state in a linear
dielectric, so this is the first-order $`I(x) - I(x - E)`$ whole), or as that difference where the
gradient's own rounding, $`8\varepsilon\sum_k \mathrm{gross}_k|E_k|`$, is over a hundredth of the bare scale (a
reading that Kirchhoff makes exact, its rows' partials cancelling). It is returned as `currentError`, with
`currentResolution`, $`\sum_r |\mu_r|\,\varepsilon\,\mathrm{scale}_r`$ for $`J^\mathsf{T}\mu = \nabla I`$, what an ulp of
every row of the last step moves the reading by. The promise's scale is
$`\mathrm{rtol}\cdot\max(|I|, Z)`$ + currentAtol + currentResolution, Z the size of the passage through zero the
current is in: where it heads for zero as a line (its readings moving toward zero with $`I\ddot I/\dot I^2 < 1/2`$,
the cap's test, 1 for a decay), the largest $`|I|`$ since that began, held through the zero for $`Z/|\dot I_z|`$, so a
zero's timing is promised within rtol of the passage's own time, no step size in it (each landing's scale is
in the trace, `currentScale`). Where the estimate is over twice the promise's
scale, the call runs again with steps capped to the current's e-fold time, and refuses by name if
that doesn't bring it inside three times (advance.js's head); a further rerun with every step capped
($`\sqrt{1/\mathrm{ratio}}`$ of the largest) whose cap alone would take more steps over the call than
`numerics.maxAttempts` isn't run where no `budgetMs` is given: the refusal says what it would take,
at once, rather than after the budget's steps. A terminal whose V is an unknown (a
held current's) is held the same way on its V's carried error (`voltageError`) against
$`(\mathrm{rtol} + \mathrm{atol})\,V_T`$, at the end and at each landing of a trace: that error is no
decaying mode's (the axon's upstroke, $`V_m`$ growing on its own, went as rtol), so its rerun steps as at
a tighter rtol instead of capping steps to an e-fold time. Each step's error is held to
$`\kappa\cdot\mathrm{rtol}`$, $`\kappa = \sqrt{\mathrm{rtol}}`$. The returned state is judged at the end
the same way: its carried error on every $`\hat\phi`$, level and stored amount (a potential's $`|E_r|`$
against its tolerance, a store's change from the state to the state plus $`sE`$, through `storage.js`,
against its rtol scale; the worst in `diagnostics.currentPromise.state`) over twice its scale reruns the
call as a floating V's does (`diagnostics.stateRerun`; where the state came in over three times, the
reruns judge this call's own error, `state.own`, the error less what came in carried on alone, since no
rerun removes that), and over three times after that, or carried in over three times, is said by the
warning `advance.state-error`, the state returned rather than refused (a
limit cycle's phase or a trace's foot can be past its promise where every current and V is within
theirs). Each potential's tolerance is $`(\mathrm{rtol} + \mathrm{atol})`$ RT weighed up two ways: a
level, where `concentrationAtol` is set (none by default: every amount relative to itself), to
$`c_\mathrm{atol}\,v/(\partial S/\partial\eta)`$ where that is larger, $`v`$ its bulk store's box (an
amount under $`c_\mathrm{atol}v/\mathrm{rtol}`$ held to $`c_\mathrm{atol}v`$ on its level as on its amount,
weighed at each step's start; the floor intensive, so one concentration on any grid; it reaches no surface
store, whose amount is mol/m², and a species a map leaves out is judged as with no floor given, the amount
check's own $`10^{-30}`$ mol/m² a box included), and any potential
past 40 RT of motion since the promise began to $`1/40`$ of its largest excursion, its start and excursion
carried in `state.carried.excursion` (and mapped by `carry()` as the error is). A motion is measured
against the terminals driven by a voltage, held or a source behind a series R (that one against its terminal's $`\hat V`$, which tracks the source to $`IR`$ and moves with the device through a jump; a level's against $`z`$ times their $`\hat V`$, as the electrical
gauge moves them), the least over them, so which end is grounded doesn't decide which potentials are
loose (kept by class of reference, `src/excursion.js`: terminals whose voltage moved alike at every sample
since the promise began share one column, so a device with many ports held at one voltage pays rows × classes
a step, not rows × terminals, for the same numbers); and the largest excursion is a peak hold, which only a new start (a solve's state) brings down,
since the error taken while loose is still carried. (A first try at $`\kappa = 1`$, kept where
everything read within twice its scale, was removed: on the fifteen devices it saved 2% at rtol 1e-3 and
7% at 1e-4 and cost 16% at 1e-6, and they came out less accurate under it; bench's adaptive advances,
where it saved most, rose 1.04–1.29× without it, 9.2% over all its benches.) An adaptive BE step
carries its own error from its half steps, $`2(\text{coarse} - \text{fine})`$, where the Taylor defect
$`(h^2/2)\dot F`$ counted a relaxation the step damps as truncation (233× the truth after the CV's vertex), and
the first BDF2 step after it takes its defect's $`\ddot F`$ inside the step, from its halves' middle, not
through the breakpoint's rate (667× the truth at the ferrocene triangle's landing past its vertex, two reruns,
7,089 steps; 557 and none now). The returned state also carries each
face tie's flux or displacement
(`solution().faces`): a multiplier's value, or a shared tie's reading from one side's balance
with the step's own storage change (`state.ties`), which is what the multiplier would have held.

The step's Newton (`step-newton.js`) measures each trial once: an accepted trial hands its point its
evaluation and measured rows (evaluate is a pure function of the sample). It refines only the
correction it would stop on: each correction is the factor's answer, unmeasured, and where the rows
pass and that answer is within `stepTol`, the correction is solved again refined, and the refined one decides and polishes the point; a line search that finds no step along
the factor's answer searches again along the refined correction before Newton says it stalled. A
refined solve whose rows pass at its first measure returns the factor's answer itself, so where no
correction needs refinement the results are those of refining every correction, to the bit (every
case of the suite and both demo targets, when it was measured); elsewhere Newton's path differs within
its own tolerance. A time step's
Newton also converges at its floor, round-off convergence, but only where it would otherwise
exceed maxIterations (so a run that converges without it converges as it would): where its last four
iterations' rows passed and their corrections, each within floorTol = min(1e-6, 1e-2·κ(atol + rtol))
thermal units (a hundredth of what the step's own error norm measures in a potential), didn't shrink
4× over two iterations, the refined correction decides (`diagnostics.newtonFloor`,
`newtonFloorLargest`). Taken at the first three such iterations instead, it took an open base's
linear tail (0.26 an iteration) for a floor, 2e-8 RT off. Below the
dielectric time on cells many Debye lengths wide the mode moving φ and every level together at fixed
amounts is held by ε/Δx² alone, and the rows' round-off held its correction at 1.74e-9 over stepTol
1e-9 on a Ge bar's 5 µm cells (the steps had shrunk to 4e-21 s). A projection's
Newton has no floor. Where Milne's
estimate judges a step, its Newton starts from Milne's predictor (the quadratic through the last three
states, kept as a pair) where the last step's predictor came closer to its solution than the linear
start did: on a steady hold the quadratic's weights amplify a floating level's rounding and the linear
start wins. The carried error's perturbation is a power of two that holds while the error stays within
its octave, so its second perturbed state is the step before's first and that evaluation is reused (a
probe's evaluation stands for a new one only where its sample is the same to the bit). The state's λ at
a landing is factored on the reading form's own plan (`useReading`), never a step form's, which leaves
the step Newton's last factor live for the landing's resolution (the step's own matrix within stepTol, where it is live and of
the same equation). `promise: false` (advance's option, and the facade's) is a demo's: per-step
control at rtol, the currents from each step's ledger, each record time inside a step
read from the step's interpolant (below), no carried error, no reading at a record time, no rerun and
no claim on the error beyond each step's own, said by `diagnostics.promise: 'off'` with currentError and
voltageError absent. Its tier is what that measures (test/advance-promise-off.test.js): the Fe CV
recorded every mV within 1.0e-3 of the peak of the promised trace, worst just past the vertex, and the
axon's V_m within 2.5 mV at rtol 1e-3, worst at a step's end. Its state carries `carried: { unpromised: true }`: a promised call from it takes it as a start,
as a solve's state is one, its promise beginning there (`diagnostics.start: 'unpromised'`); a lost
estimate in a promised chain still refuses. An adaptive per-step frame also carries the controller's
next proposal. BDF2 uses the actual last step for its time formula, and the next trial still takes
the new call's step limits and error test. A waveform knot at the start of a per-step frame restarts
its history. A jump of the drive projects the new start and limits the adaptive trial by the new
starting step. A call of no duration (`by: 0` or `to` the state's own time) with a new drive returns
that projection, the state just after the jump with its impulse whole, and hands the next call the
stable form in `history: { gaussFirst: true }`, so by 0 then on is the one call; a call of no
duration from such a state hands it on again, so by 0, by 0 again, then on is the one call too. The facade refuses
a positive `by` that cannot move the clock or whose represented duration, $`(t_0 + \mathtt{by}) - t_0`$,
differs from the request by more than 0.1%. The refusal gives the requested and represented durations,
the clock's resolution at the start and a remedy, `retime(state, t)`, which moves every time a state
carries (its BDF2 history's from its steps, which it keeps exactly) so that a continuation on the new
clock steps as on the old. The cutoff guards a pulse's length, not accuracy: what rounding does to a
state is set by the absolute rounding, the same for an accepted long `by` late on the clock, and the
accuracy promise for an accepted call is at its reported time. Step ends within $`4\varepsilon|t|`$ of a
breakpoint or the end land on it, so late on the clock a segment that short is one step, and a
rejection of it that halving can't shorten refuses at once, naming the clock. A breakpoint less than
half a step before the end or a landing has its own reading judged as a landing's, since the reading
after the sliver to the end carries the sliver's resolution, far coarser than the readings scatter.

Asked for (`chordFinish: true`, off by default), a point that passes its rows after a full step is confirmed by the chord
correction, the last factor's, where that is below 1e-3 of `stepTol` and a quarter of the step before
it, instead of a new factorization: a third of advance's factorizations, states within ~1e-9 RT of
the default's on the suite. It is off by default because it can certify a point a fresh factor
wouldn't, where the Jacobian moved since the factor: the Fe cell held past its fold went on to
−163 V, its diffuse layers past their cap, instead of saying V diverges.
What depends on the model alone is made once and reused: the step equation's symbolic part (row kinds, clusters, both forms' compiled plans, a cut equation's bordered plan, the Gauss
increments, the ties' reader) and steady's plans are leased to one live call at a time (a call
nested in another on the same model makes its own, since a plan's bind expires the operator bound
before; `advance` and steady's Newton release theirs however they return), and the assembly's and
the storage changes' loops run over flat arrays compiled per layout, the records' own terms in the
same order. A diffuse layer keeps its last eight evaluations, keyed by its arguments' bits, so each
species' excess and the layer's charge read one quadrature. All of it is bit-identical to the walk
it replaced (the chord finish, asked for, is the one change that moves results); `test/speed.test.js`
pins the properties it rests on.

Without external work, BE dissipates the model's convex free energy, including the electric
field and the plate energy. BDF2 can increase ordinary free energy on an individual step.
An interior face's ties are shared by default (`compile(def, { ties })`, `src/ties.js`): R's
tied level, or φ̂ with the dipole, is L's unknown and the two sides' rows are summed, so the face
is index 1 and has no multiplier; a tie another law reads, or one of several species, stays a
multiplier, named in `model.keptTies`. `ties: 'multipliers'` makes every tie a multiplier (index 2 at a level
tie), kept selectable for a release cycle as the twin to check against. A smooth diode ramp recovers full time order in face
flux at a fixed observation time either way. For a floating plate spanning strictly neutral boxes, the voltage jump keeps the plate's charge
and the ions' inventories. Summed Gauss already sets that total charge. The plate's border row can
therefore enforce summed charge continuity across the window during a jump. During short steps a
Faradaic plate can use the same row. A blocking gate integrates the applied current directly.
The first step uses BE and its face flux and
displacement readouts have first-order accuracy there.

### Steady solve

`solve` tries the supplied state, then a cold start, then a voltage ramp from equilibrium.
A terminal whose V is an unknown (held at a current, or behind a resistance where another terminal
holds a voltage) starts where the cold start can read it from the levels it reaches without that
terminal (start.js floatingVoltages: a first pass with the terminal's own holds left out, its
withheld stretches placed by the reactions that chain to them, at zero affinity, and by sealed
inventories, a second chain after those; behind R a reaction's open circuit is read before an
inventory's, which only a held current conserves; where no stretch of its own is reached, the
voltages at which the channels into its held box are at zero affinity, transport into the box
before reactions inside it, which read levels taken from c0). Behind R that is the large-R end, the
open circuit (a Li stack's far face had started n·130 RT from its couple at its source's voltage,
and bistable's mercury refused cold at every source); where Newton fails from it, the start without
it, the held terminal's V or the source's, is tried once. Not where no steady current can pass the
terminal (facts.js `forcedCurrent`: taken as held, its charge enters a conserved amount no other
held current does): its V is then its source's, and the steady start begins there; a refusal says
so, naming the amount (advance's start at t = 0 still floats it, its plate uncharged).
At a floating, single-ion contact a failed cold solve can retry from the voltage that matches its ion's
held electrochemical potential at another reservoir. Distinct reference ions give different terminal
voltages even in equilibrium. Newton still solves the requested current and every conserved amount.
A cold start whose Newton fails is retried once from the definition's seeds where it set levels at a
reaction's zero affinity, and once from concentrations mixed linearly between the holds where a
stretch is held at two places at different concentrations with no reaction on it and no fixed charge in its
boxes, unless they are a strictly neutral region's (a junction's ions between two baths, a salt bridge's
charged frit: tier 1's linear levels mix their concentrations geometrically, and a 1 nM trace's level
there asked Newton for a 9e5 RT correction; start.js tier 2c). Where such a stretch's holds span three
decades or more, the mixed start goes first and the plain one after it (the frit stalled from the plain
start at 11 of junction.html's 15 cells, a third of each cell's time); where that fails too, the refusal names the species, their span in decades and the staged route
(edit + carry from a larger trace). Where the start set a charged level at a reaction's zero
affinity in a box whose φ̂ tier 2 chose without it, it is retried with φ̂ by that box's bulk
neutrality (start.js tier 3a: a fuzzer's cell put A⁺ at 2e11 mol/m³ against F⁻'s 469 in strictly
neutral water), and where that converges and an identity refuses, once more from the voltages Newton
found at the terminals whose V is an unknown, so a slow couple chained from a floating electrode
starts at rest (`diagnostics.neutralStart`). Each ramp step's Newton starts from the line through
the last two accepted points, and from the last point where that fails: from the last point alone a
contact's held levels jump by the step while the interior's don't, and Newton's first correction of
that exponential residual is e^Δ − 1, not Δ (the HBT's ramp took 132 stages, now 10). A current held at a strictly neutral bulk contact can conserve an ion pool, including the held
end half-cell. The time derivative of that half-cell's charge enters the terminal supply. The bulk
contact's Gauss readback vanishes under neutrality when no displacement enters. A current read
at a cut may only sum balance rows that a conservation law has left in place.

A ramp step that fails is halved from the step it took, so a step clipped at the controls isn't
tried again unchanged (the Fe cell past its fold tried f = 0.875 → 1 three times, 400 identical
iterations each). Newton ends a run that has stopped making progress: 56 iterations in a row (or a
quarter of `maxIterations`, where that's more), each with a row failing and its step cut to 1/16 of the
full one or less, over which the worst residual against its tolerance didn't halve
(`diagnostics.stagnated`). Of every Newton run in test and stress (27,564), the longest such run in
one that went on to converge is 28 iterations (the open base held at its emitter's current, cold: then
a full step and a quadratic finish); the window is twice that. It doesn't touch a run whose full steps
keep moving the state with its worst ratio pinned (a level walking toward an exhausted concentration
2 RT an iteration, as in the Stefan cell past its limit): a run converged after 140 such iterations,
and nothing local tells it from one whose root is at infinity.

Inside a
Newton run, a linear solve that fails on a factor that did factor is refactored at the other
exchange budgets (1, 8, 16) before Newton refuses, where no island row takes it.
If the ramp stalls before reaching the global identities on weakly coupled balance rows,
it retries from the last certified point with the island row transformation used by
impedance. The summed right-hand
side uses only channels with a net transfer across the island boundary. This resolves
the floating level even when the internal balance rows span many more digits than its
leaks. The Newton damping, physical row tolerances and final identities still apply.
`stepTol` limits the largest potential correction in thermal units before the final
polish. What an ok result promises is `state.errorBound`, 2·`stepTol`: every potential
within it of the steady state. It is given when the last correction was solved on rows that
see every island's level (island rows, or no island at the state) and the finish was
quadratic: the last full step contracted by 1e-2 or less, or the correction is under 1e-3 of
`stepTol`, or it is a single correction on a factor that passed its probe. Otherwise
`diagnostics.unbounded` names the reason and the state carries no bound. A run whose corrections met
its rows' rounding floor (six full steps with every row passing, the corrections not shrinking and
undoing each other, within what 4 ulps of every row's terms ask for, on plain rows with no island:
`diagnostics.floor`) is unbounded however its last correction came out, and on the last iteration
Newton has it takes the state as it stands, every check applying (two tethered couples at a bare
fraction of 2e-15: their common mode is known to u/b, 0.05 RT). `solve` then runs
Newton again from the certified point on island rows where it has islands, to a correction
of 1e-3 of `stepTol`, with every check, and returns that state if it certifies
(`diagnostics.refinement`), else the first with the reason (a state at its floor isn't refined, and a
refinement that meets one stops there). `newton()` judges its finish
and doesn't refine. The bound is an a posteriori estimate of a contracting iteration, not a
proof, and it can't see a level that a factor which failed its probe misses where no island
is found. `stabilityError` reads `errorBound` and nothing else; a state without one gets an
unbounded state term. Branch's corrected points carry their corrector's bound, and its
landings are refined as `solve`'s results are.
Inside any Newton run, a refused direction (a factor the operator refuses, or a refined solve
that doesn't come back ok) at a state with islands is retried on the same island rows, and
the run keeps them to its end (`diagnostics.islandRows`). An equilibrium has no ramp, so this
is what solves a dead-end well behind a barrier cold: its factor was refused at scattered
barrier heights with either kind of face tie.
If the ordinary solve policy reaches the global checks after a failed first matrix
probe and an identity vetoes the result, `solve` repeats the policy with island rows
where those probes fail. The retry must pass all of the checks to return a state
(`diagnostics.probeIslandRetry`).

### The grid's error

`grid-error.js` estimates how far each reading of a steady solution is from the continuum's, sign and
all, from the solution and the factor Newton left. `grid-voice.js` reads it for a page: a cold solve's
warning `grid.error` (api.js), from the factor the solve already holds, and `check(r)`'s `gridErrors` (check.js),
from one more Newton run at the state. A caller passes an observer under the symbol `ACCEPTED` (steady.js) among `solve`'s options; Newton calls it at each
state it accepts, with the live factor and the rows that factor was made of, after its result is made.
A solve with an observer returns the same bits as one without. `gridError(accepted)` is the estimate.

Put the continuum solution $`U`$, sampled at the nodes, into the grid's equations $`F_h`$: it leaves a
defect $`\tau = F_h(U)`$, so the correction $`e = U - u`$ solves $`J e = \tau`$, and a reading $`R`$ is off
by $`\tau_R - R'e`$, with $`\tau_R`$ its own defect. Two arrays hold everything the grid misses, both
true minus grid: $`b`$ per channel and $`a`$ per store.

- A box's integral of $`f`$ misses $`(h_R^2 - h_L^2)f'/8 + (h_R^3 + h_L^3)f''/48`$: a store's amount, a bulk
  reaction's rate. A fixed charge's table and a light are integrated exactly.
- A segment's flux, at drift $`P`$ in $`kT`$, misses
  $`h^2\psi'' W N - \lambda h s - (\tfrac18 - W)h^2 s'`$ at its middle, with
  $`\lambda = \tfrac12\coth(P/2) - 1/P`$, $`W = \lambda/P`$, $`s`$ the species' sources there and
  $`\psi'' = z\hat\varphi''`$. $`\hat\varphi''`$ is Gauss's law's; in a strictly neutral region it follows from
  $`\sum z_i c_i + \rho = 0`$ held at every point, with $`c_i' = -N_i/D_i - c_i\psi_i'`$.
- A displacement misses $`-h^2 q'/24`$. A law at a point (a face's, a contact's, a plate's) misses nothing.

A channel's end adds $`+\nu b`$ to its row and a charge $`+z a`$ to its Gauss row, held boxes included. The rows
are then packed as Newton packs its residual (`makeRowPlan`'s `pack`, with $`b`$ in the rates' place), so an
island's row and a terminal's cut sum the transfers that cross them and never their members. A law's row
takes $`-\sum w a`$ over its amounts, a pinned plate's through its Gauss readback. A held box's balance and a
pinned φ's charge are readings with defects of their own, and leaving those out can lose the whole answer:
a cubic potential over its fixed charge solves exactly at every node, and both its plates' charges are off.

A conserved amount is the solved state's own (`target: 'kept'`). With `cold: true` the estimate also counts
what the seeds at the nodes miss of the definition's `c0`, which no reading of the final state can show,
nor a finer grid the state is carried to: a carry keeps the sample. An amount kept within one box (a trap's
states, a catalyst's sites) is the definition's at every point, so the grid has it right at the node and
misses what lies between. Its box's stores, and the rates its sites take part in, then go as
the sites: their defect is the definition's integral over the box against the node's value, with the smooth
moment above taken of the rate per site. On a film whose sites peak between two nodes, where the grid gives a
rate 3.16 times low, it reads −76% of it for −68%, and −19.5% for −19.2% at a tenth of the peak.

It is first order in the correction, so two sizes come with it. `largest` is the largest correction to a
level or φ̂, in $`kT`$: past about 1 it means nothing. And at the region ends that carry charge, where a layer
is steepest, the expansion is in two lengths (these are the sizes of a wall whose cells aren't
[solved again](#a-layer-inside-one-cell)): `bow.end`, $`h^2|\rho|/\varepsilon`$ in $`kT/e`$, how far a node's
charge bends φ across its cell, and `bow.debye`, $`h`$ over the node's own Debye length. The first
shrinks with the drive, and a layer's relative error doesn't: a blocking salt cell at 1 mV with a first
cell of $`4.8\,\lambda_D`$ has a plate charge 159% high, read as 93%, at a bow of 0.45. In
$`h/\lambda_D`$ at the wall the estimate over the error falls on one curve from 1 mV to 0.2 V: 1.00 at 0.1,
0.9 at 1, 0.77 at 2, 0.55 at 5, 0.5 at 10. Over every page's and stress device's cold solve, where both are under
1, nine readings in ten are within a fifth of the error. So `grid-voice.js` gives the number while
the larger is under 1, "at least" the number to 3, and words past it. Words too where `largest` passes 1
with no charge about, a species running out within a cell: the estimate read 1.5% for 0.6% on a stack near
its limiting current and 42% for 87% on a reaction layer inside one cell, so `grid.error` speaks there only
past 5%. A reading that is the small
difference of two parts' errors can be wrong in sign before that (echem 11's current, 0.6% off, at a bow of
1.9). `bow.inside` does no such harm at the values a depletion region reaches.

A device with a term this has no defect for declines whole and names it: a varying cross-section, a
statistics model, Maxwell–Stefan, a flow, eddy mixing, a host, a port, a curved μ° grade, or a graded D, ε
or c_ref.

#### A layer inside one cell

Where either of those two sizes passes 0.5 in a region's end cell, `wall-cell.js` solves the cell again instead of
expanding it, and the next cell in too if that one passes as well (two at most at each end, and two left
between). Everything the device outside sees of a cell is in each species' two hat moments and its flux:
integrating $`-\hat\varepsilon\hat\varphi'' = \rho/F`$ against $`1 - x/h`$ and $`x/h`$ gives

```math
-\hat\varepsilon\hat\varphi'(0) = -\hat\varepsilon\frac{\Delta\hat\varphi}{h} - \int_0^h \Big(1-\frac{x}{h}\Big)\frac{\rho}{F}\,dx , \qquad
-\hat\varepsilon\hat\varphi'(h) = -\hat\varepsilon\frac{\Delta\hat\varphi}{h} + \int_0^h \frac{x}{h}\,\frac{\rho}{F}\,dx ,
```

the grid's own two Gauss rows with the moments where it has $`h c_i/2`$. The hats sum to 1, so the moments
keep the inventory too. `solveCell` finds them, given the concentrations at the two nodes and the drop between. In
steady state each ion's flux is constant, so at a profile $`\hat\varphi`$ its concentration is

```math
c_i = e^{-z_i\hat\varphi}\big[(1 - s_i)\,a_i(0) + s_i\,a_i(h)\big] , \qquad a_i = c_i e^{z_i\hat\varphi} , \qquad
s_i(x) = \int_0^x e^{z_i\hat\varphi} \Big/ \int_0^h e^{z_i\hat\varphi} ,
```

and Newton on Poisson's equation, $`s_i`$ brought up to date at each step, has only a tridiagonal to solve. The
mesh starts at 0.15 of each end's Debye length and grows by a fifth a cell, which gives Gouy and Chapman's charge to 0.6%
from half a Debye length to a thousand, at 1 to 45 kT/e. The equilibrium profile, with every $`a_i`$ taken from the wall, would need no
mesh: one quadrature gives it. But a current through the cell makes that moment at the inner node wrong by $`O(h^2)`$,
more than the expansion misses on a fine grid, and stress's echem 11 spends 1.15 kT of silver's level in its first cell.

The cell's terms then depend on the correction itself, $`e`$, since its ends move. `swapCells` takes out what
the expansion had in those cells (both half-moments, the displacement's charge and the flux's bow, but not its
sources), and puts in the cell's values at $`u + e`$ less the grid's, whose rows $`J`$ already holds to first order. The node
the two meet at keeps its other half-moment, from a parabola through the kept nodes alone: without it
echem 11's current on cells half as long reads 0.57 of its error, with it 0.95. What a reaction's rate, or an adsorbed layer, at that wall adds by its curvature
is a term of the same kind, the rate at the corrected wall less its tangent: on an electrode whose current the grid puts 3.5 times high (echem 55), the
tangent alone reads 1.7 times the error. All these push the device in few ways (a Gauss row's charge, a conserved amount, a channel's
transfer: 2 to 10, 20 in a membrane between two baths), so one solve on the live factor for each gives a small dense
Newton in how hard each is pushed. If it fails, the expansion stands and says what it can.

Such a device's `trust` is read from the cells that are left: 'about' while the charge bends φ there by under
$`3\,kT/e`$ (`bow.past`) and no kept node's $`\ln c`$ moves by 1, else 'none'. Their length over the Debye length predicts nothing.
[How well](reliability.md#accurate-in-space). A region stays with the expansion if it has a graded property, a table of fixed charge, a species
that doesn't move, or under four cells. A bulk reaction's defects are the expansion's even in a swapped cell, so one
whose rate changes greatly inside it, recombination in a Schottky diode's depletion layer, can be read far too low.

The split by segment, with both ends' moments and the kept half, is Astra's (OpenAI Codex), who proved it for the linear layer; taking the
cell's nonlinear solution at its own moving ends, and scoring it on devices it hadn't seen, is Neon's (Google Gemini).

#### Screening charge in a wall box

`conditions.js` reads the wall directly. A run of nodes with net charge above 1% of gross
charge still counts as a layer. At a pinned or capacitive contact or a capacitive or conductor
face, the wall box can hold the entire screening charge even below that threshold. With
$`D_{1/2}`$ the first segment's displacement directed into the region and $`q`$ the signed
box charge (both integrated over the cross-section), Gauss gives the wall displacement
$`Q = D_{1/2} - q`$. The warning's `boxFraction` is $`-q/Q`$. Above 1% and with net charge
above $`10^{-9}`$ of gross, a weak wall counts separately so it cannot join adjacent runs.
A cell wider than the local Debye length with this fraction within 1% of unity is `boxed`,
enough to fail the transient grid item even though checking the curve takes another run.

A second test applies at rest in a planar, uniform ideal electrolyte with mobile ions and
a blocking wall. It skips fixed charge, flow, mixing, ports, sources and reactive walls.
The pressure balance gives the wall charge supported by the computed ion profile,

```math
Q_\Pi^2 = D_b^2 + 2\varepsilon RT\sum_i (c_{i,w} - c_{i,b}).
```

Here $`b`$ is an interior node halfway along the node list. Reconstruct $`D_b`$ from the
adjacent segment and its half-cell of charge. Omitting the field would mistake overlapping
layers for an error. To keep small differences, write $`c_{i,w}=c_{i,b}\exp(z_i t)`$
and sum the linear term $`t\sum_i z_i c_{i,b}`$ separately. A `pressureRatio` of
$`|Q|/Q_\Pi > 1.01`$ also warns. The warning's `error` remains the empirical cell law.
The pressure test can see the effect of grading beyond the first cell. It estimates no
terminal error and makes no equilibrium assumption during charging.

### Linear stability

Call `stability(model, state, { modes, shifts, dimension })` from `src/stability.js` after
a successful steady solve. Stability freezes the held terminal voltages. The result's
`modes` are verified Ritz modes in decreasing order of the real part of $`\lambda`$. Each
mode has a split-complex `lambda` in s⁻¹, an estimated numerical `error` in s⁻¹, the
left and right resolvent residuals, and a `profile`. The profile includes the grid,
potential in V, electrochemical levels in J/mol, and species concentrations in mol/m³.
Its `slots` and `lo` hold the complex perturbation in the layout's internal units,
normalised to a largest potential or level of one thermal unit.

Each mode's `left` is a split-complex covector in the physical row order
(`model.layout.keys`). Read the high words `left.re` and `left.im` with
`left.lo.re` and `left.lo.im` to preserve small differences across stiff
regions. With the returned right profile $`x`$, it satisfies
$`y^\mathsf{T}(J+\lambda M)=0`$ to numerical resolution and is normalised
to $`y^\mathsf{T} M x=1`$. The transpose pairing uses no complex
conjugation. The amplitude of a change in physical row storage
$`\delta S`$ is $`y^\mathsf{T}\delta S`$. For distinct resolved
eigenvalues, the left vector annihilates the other modes' storage images.
For a neutral mode whose rate is unresolved beside conserved directions,
or when the full lift cannot be represented, `left.constrained` marks a covector valid on
perturbations preserving those amounts. `left` is null if its normalisation
cannot be represented.

The profile's `phi`, `mu` and `c` are read as a solve's `phi`, `mu` and `c` are (readout.js): a
face's own plane (beside a diffuse layer, an inner one) is no node's, a shared tie's removed side
reads its kept one's, a held box its hold's level, and `c` is the node's own store (`amount@g:i`).
Read otherwise, a node beside an analytic layer had the plane's φ (77× its own δφ in the salt cell)
and the layer's excess as its concentration. `amounts` holds each store's change, and `storage` the
whole $`Mx`$ on the physical rows, the other half of the pairing.

Through the facade (`src/mode-shapes.js`) a mode's shapes are in the result's own readouts. Each
store is read out as one readout $`q = n/d`$ ($`c`$ by the box's measure, θ by its sites, a gate's
fraction as itself, an electrode's charge by $`1/(zF)`$), so the profile's leaf is $`\delta n/d`$
and the left's $`y_r d`$: summed over every stored leaf, left·profile is $`y^\mathsf{T}Mx`$, 1 for
its own mode, exactly. A terminal held at its current stores on its own row its charge $`Q`$ (its
plate, its boxes' Gauss readbacks), its held boxes' supplies by their gauge and any balance rows a
record folded into it: $`Q`$ is read as the terminal's charge, and each supply's or fold's share goes
to its store's own leaf. A storing row no readout names makes every `left` null (warning
`stability.left`), never a left whose pairing sums short. A leaf's $`d`$ is the one thing the pairing
can't check (scaled by $`k`$, left scales by $`k`$ and profile by $`1/k`$), so the tests hold each
profile leaf to its readout's derivative along the mode (`test/api-linear-readouts.test.js`).

Impedance's `profiles: true` reads its response through the same builder (`slotReadouts`, then
`impedanceShapes`): each column's solution scaled to one volt of the driven terminal's δV (a held
current's column divided by the δV̂ in its slot), its pins (each terminal's border unknown: a held
voltage's δV̂, a held current's δ(I/F)) read as every input's drive part, so a held box's store and a
hold's level move with the drive, and $`Mx`$ from the pencil's own `M` and `MV` stencils for a
current-held terminal's charge. No left: a response has no dual. Its tests hold it to finite-length
diffusion's closed form, to the current the point reports (the face's flux, a blocking plate's
$`i\omega\,\delta Q`$) and to 1.26.0's profiles as a reference (`test/impedance-profiles.test.js`).

The physical pencil is $`-Jv = \lambda Mv`$. Each conserved direction from
the drive's incidence matrix supplies an amount row $`w^\mathsf{T} M v=0`$.
The weak-island row sum is shared with impedance and applies to both parts of the
pencil. The Krylov basis is built from the scaled storage action $`M(J+sM)^{-1}`$.
Two initial applications remove the nilpotent part associated with algebraic faces
and flux ties. Near-zero eigenvalues of this inverse map are discarded. Finite candidates
are lifted and refined on the pencil in both directions. The weighting of the error bar
includes the angle between the left vector and the right vector's storage image.
`uncertainty` gives the bar's iteration, entry roundoff and state sensitivity terms.
The state term samples the local change in constitutive slopes at Newton's thermal step
tolerance. The combined bar estimates numerical uncertainty in the discrete pencil.
The constitutive interface supplies first derivatives, so the estimate has no certified
state enclosure near a fold or a multiple root. The state term adds magnitudes of entry
sensitivities. It ignores cancellation between correlated changes in the stiffness and
storage matrices, so it can report a nonzero bar even for state-independent rates in
concentration coordinates. The contour bounds the nominal pencil on the supplied state.

`shifts` accepts real numbers and `{ re, im }` in s⁻¹. The defaults use DC and two scales
from the continuity rows. A single positive real shift on a native device also searches
DC. `dimension` limits the Arnoldi basis per shift. A list of more than one mode that reaches past
every shift's converged window is not resolved, because it may have a hole. With `dimension` left to
the default, the search then runs again with the basis doubled, up to 128, until the windows cover
the list. At a held current this matters: a mode weakly coupled to the terminal, beside a coupled
mode it nearly equals, repels it into a close pair, as on the charged well, and a basis of 24 found
one of the two. `window.disks` gives each shift's
`cutoffRadius` from the inverse map and `convergedRadius` from its converged Ritz prefix.
A failed DC solve retries on a small positive shift to recover the window, including a
possible pole at zero. The disk records `requestedShift` and `initialFailure` when this
happens. Each shift-invert solve is refined componentwise to 1e-11; one that stalls is refined
once more against a per-row floor at its solution's scale, rtol·(|J| + |s|·|M|)·|x|∞ (a local law's
row its own coefficients), since a row whose exact solution is 0 (a contact box's neutrality beside a
blocked immobile species) can't pass on the dust elimination leaves in it: the cable fixture on 21
nodes returned no modes at all for it (test/cable.test.js). Inverse iteration's solves, which verify
each candidate, take the same fallback (the left solve by columns): without it the 4 cm cable on 51
nodes dropped its slowest mode, −7.0265e-6 s⁻¹ located to 1e-19, on A⁻'s rows, and refused its list as
an unsplit cluster, and the thyristor at a held current with a = 0.9999999 lost its leading mode on a
solve that ended at backward 1.03e-11 against 1e-11. `window.leadingCovered` requires the prefixes to span the real interval from DC
through the returned rates with no detected gap. A bounded search can still miss modes,
even inside the disks. For a DC-only search across separated rate scales, omit `shifts`
to recover the default multiscale search.
`window.rightmost` and `mode.multiplicityResolved` require a complete finite count.
`window.cluster` identifies an unresolved cluster that affects the requested list.
`ok` means one of two things, and `window.modesResolved` says which. Either the requested number
of modes was verified and the driver detected no gap or unresolved candidate in the leading list
(`modesResolved`), or a certificate decided the verdict (the dissipation certificate below, or the
contour count when asked) while the list stayed unresolved: then `modes` may not be the leading
list, and `reason` says so after the verdict ("the verdict is stable. Mode search: …"). On the salt
flowing at 2 mm/s, at 50 mV, the certificate decides 'stable' with −2106 s⁻¹ listed first, while
the rightmost mode is −264.6 (by a dense shift-invert). Read `modes[0]` as the
leading mode only with `modesResolved`. A growing mode with a real part above ten error
bars yields `unstable`. `stable` requires resolved decay and either a complete finite count
or native detailed balance to roundoff. The latter requires off-affinity slopes no bigger
than 64 machine epsilons times the channel conductance (`balanceCheck`), and a convex store. A coupled group
(a Maxwell–Stefan segment's channels, eddy mixing's) is one process whose rates read each other's
affinities, so its balance is the group's: the matrix $`G_{ab} = s_b\,\partial r_a/\partial x_b`$ over
its members' affinities (with every ungrouped channel that reads one of them, a mixture's volume flow
among them) symmetric to $`10^{-10}`$ of $`\sqrt{G_{aa}G_{bb}}`$ and positive semidefinite, its other
slopes rounding of its largest conductance. Measured: the claim's sealed Li⁺X⁻ cell at rest is
symmetric to 4e-16, and a planted $`Đ_{+-} = 1.5\,Đ_{-+}`$ is 0.107 apart (the skew is 0.31 of the
relative difference: 1e-8 gives 3.1e-9, caught; 1e-10 gives 3.1e-11, passed as rounding), so
$`10^{-10}`$ sits six decades above the rounding and four below the mode search's resolution, past which
a skew would show as an imaginary part. With a mixture's velocities present the shortcut doesn't
decide (v pairs with the levels through the discrete Gibbs–Duhem residual; see the hidden constraints
below), the certificate does. Then a convex store: the free energy's
second variation δη·δn, on the states the algebraic rows allow, has no negative direction. That
is read from the inertia of the KKT form $`K = [[Q, A^\mathsf{T}], [A, 0]]`$ (Q the storage rows'
δη·(M δx), A's m rows the Gauss, neutrality and face rows), by a block LDLᵀ in the node blocks
(src/storage-inertia.js; `diagnostics.storage`, its `negative` the count). Unknowns outside the
node blocks (a sealed Maxwell–Stefan liquid's compression ε, with its last box's closure and free
species) are a dense border, scaled with the blocks. There the conserved amounts join A: with ε free
the form curves down (the solvent compressed against added salt: per box the ideal Hessian less
δε·Σδn), and a nonzero mode keeps every conserved amount, which pins ε. With A of rank r,
$`\mathrm{In}(K) = \mathrm{In}(Q|_{\ker A}) + (r, r, m - r)`$, so the form's non-positive directions
number $`n_-(K) + n_0(K) - m`$ whatever r is; telling negatives from zeros needs r, which the same
form with a positive store in Q's place gives ($`n_-(K_0) = r`$). That reference is trusted only when
each of its pivots is an exact zero (within $`10^{-12}`$ of its block's scale) or resolved beyond
$`10^{-8}`$: two nearly dependent rows give it a pivot near $`-\sigma^2`$ that it and K needn't
classify alike (the thin cell's 7e-7, which made "1 negative, −1 zero" of a definite form).
Q's own zeros are allowed (a strictly neutral node's gauge stores nothing) but only as zeros to
rounding: they come out at 1e-16–3e-14 of their block's scale, so a zero is one within
$`10^{-12}`$, and a curvature between that and $`10^{-8}`$ is unresolved, a refusal. (Within
$`10^{-10}`$ it used to count as a zero: CaCl₂ with the mesh condition bypassed on a 1.95 nm edge
at 0.405716298520565 V curves down by −1.8e-11 of its scale and was called 'stable'.) A terminal
whose row has a conductor's balance rows folded into it (layout.js `terminalRows`) is paired
unfolded, less each folded row that stores: folded, it paired the face's electron store with
V̂, and the Fe³⁺/Fe²⁺ cell at a held current read as not convex. It costs Σm³ ≈ 12k on the salt cell's 288 unknowns, a few ms. Each
feature still guards its own convexity (the diffuse layer's mesh condition, above), but a store
nothing guards, or a guard bypassed, now withholds the verdict instead of passing it: CaCl₂ with
the mesh condition bypassed at a 1.77 nm edge has one negative direction, and a mode growing at
+7.86e8 s⁻¹ that the default shifts miss. With a negative direction, or a check that doesn't
conclude, the verdict falls to the count, and `reason` says why. The corresponding exact balance
projection has real nonpositive rates. A verified growing or oscillatory mode outside its
error invalidates the check. Otherwise the dissipation certificate below can decide.

Off detailed balance, by any amount (the off-affinity slopes pass 64 machine epsilons at a bias
of 1e-15 V on the dark cell), `stable` can still be certified without a complete count, by the
same pairing. At a finite mode $`(J + \lambda M)v = 0`$ the algebraic rows give $`Av = 0`$, and
pairing each storing row with its own slot gives $`v^*Jv + \lambda\, v^*Mv = 0`$ over those rows.
On $`A`$'s null space $`v^*Mv = Q(v)`$ is real (the store is a free energy's Hessian, and a Gauss
row books the charges its stores do, so the electrostatic part is $`\varepsilon|\nabla\delta\phi|^2`$),
and so $`\mathrm{Re}\lambda = -H(v)/Q(v)`$ with $`H`$ the symmetric part of the pairing of
$`J`$. With $`Q`$ convex and $`H - \tau Q`$ positive definite on that space (and on the conserved
amounts' constraints $`w^\mathsf{T}Mv = 0`$, which a finite nonzero mode keeps), every finite mode
has $`\mathrm{Re}\lambda \le -\tau`$: no growing or neutral mode can hide from it however
incomplete the search. It proves more than that: along the linearised flow $`dQ/dt = -2H \le -2\tau Q`$
for every perturbation the algebraic rows allow, so $`Q`$ decays monotonically at $`2\tau`$, with no
transient growth (H − τQ > 0 bounds the numerical range of the reduced operator in Q's norm).
This is Glansdorff and Prigogine's criterion: $`Q = \delta^2 F`$ the Lyapunov function, $`H`$ the
excess dissipation $`\delta\eta\cdot\delta r`$, sufficient and never necessary. At detailed balance
$`H`$ is the dissipation and $`\tau`$ the slowest rate; a drive adds a skew, and autocatalysis or a
regenerative loop makes the symmetric part itself indefinite (Schlögl's middle root, below), which
is where it fails first, long before a mode grows. Both inertias come from the block LDLᵀ above (src/storage-inertia.js,
`dissipationForms` and `dissipationInertia`; the laws a border diagonalised with the last block),
the dissipation form's decided by $`n_-(K) + n_0(K) - m = 0`$ from its own factorization alone, so
no rank of the constraints can move it, and tested less $`10^{-8}`$ times the identity in the
Ruiz-scaled variables, so a form definite only within its rounding is no certificate (the thyristor's on state at 10 A/m², definite at
$`10^{-12}`$ of its scale but not $`10^{-10}`$). A Maxwell–Stefan
mixture's velocity v is a slot no algebraic row reads (its row is its box's closure,
$`\sum_k w_k n_k + t\,\varepsilon = \text{const}`$, of amounts alone), so on A's null space it is free,
and H, which the balances' carried fluxes make read it but which has no diagonal there, is zero or
indefinite in it: on the claim's sealed cell at rest the dense form's ten zeros are exactly the ten
segment velocities (H 3e-21 of its scale there), and at 10 mV they are a saddle. Along a mode the
closure holds at all times, so $`\lambda(\sum w\,Mx + t\hat\varepsilon) = 0`$ with $`\lambda Mx = -Jx`$
on the balance rows: $`\sum_k (w_k/t)(Jx)_k = \lambda\hat\varepsilon =: \delta`$, one border unknown δ per
compression (the hidden constraint of an index-2 velocity, true for every finite mode, λ = 0 too).
`dissipationForms` adds these rows; they pin v (to 0 in a sealed cell whose exchanges take no room),
and on that space the cell's (H, Q) rates at rest are its verified modes to 1e-8, the certificate
'stable' at 0.2102 s⁻¹ against its leading 0.21814 (10 mV: 0.1928 against 0.20788; a kick under
advance decays at the leading rate to 7e-13). Where a closure's box holds a store its contact holds
(an exchanged ion of v̄ > 0), what the box gains is the contact's supply and the constraint reads λ:
that closure pins nothing, and the reason names it. A sealed liquid's compression ε costs no energy
in the model; where its ends exchange the roomy species unevenly (the solvent at one end, a roomy
cation at the other) the store curves down along ε, and the result names that as the model's missing
compressibility (the form rerun with δε = 0 has no negative; a warning `stability.compression` beside
any verdict but 'stable': one such cell has a mode growing at +2.2e-3 s⁻¹). With only a roomy ion
exchanged the store stays convex: against the ion's own curvature ε's share is its volume fraction
v̄c < 1 (test/stability-mixture.test.js). `diagnostics.dissipation` has `ok`, `rate` (the
largest τ that passed on a grid of $`2^{k/8}`$ s⁻¹, searched down from above the rightmost verified
rate, so it doesn't move with the mode list: on the lit cell 1.923e6 s⁻¹ against its leading
1.987e6), and on a failure the counts and `reason`. A verified mode past −rate refuses the result. The dissipation form needs
`model.native` (a record's store or rate law has no pairing known to be symmetric); the premise
that the storage pairing's skew part vanishes on the constraint space is tested against dense
null spaces, scale-free: $`\kappa = \lVert Q^{-1/2} S Q^{-1/2}\rVert_2`$ on Q's range, the error a
complex mode's $`\mathrm{Re}\lambda = -H/Q`$ makes being about $`\kappa\,|\mathrm{Im}\lambda|`$
(test/stability-dissipation.test.js: at most 2.3e-7 on the cells, the sphere, a diode's face, the
thyristor; a terminal's row paired folded gave 2.2e-4, where the entrywise max|S|/max|Q| read below
1e-6). Nothing measures it at run time. The LDLᵀ is unpivoted: each count is exact for its computed
pivots, and that their signs are right is measured (dense eigenvalues on the null space, the cells
above and the thin cell's family), not proved. It is sufficient, not necessary: a regenerative device
near its folds (the thyristor's on state below about 0.47 V, its blocking leg above about 6 V)
has a direction where $`H < 0`$ while every mode still decays, and so does the spherical salt cell
at 0.6 V (at 0.3 V it passes), Schlögl's upper root within 1% of its fold, and the Brusselator
before its Hopf. Built to be unstable, natively (test/instability-fixtures.js), it never passes:
Schlögl's middle root down to a growth of 1.4e-2 s⁻¹ beside its fold, the Brusselator's growing
pair past $`b = 1 + a^2`$, the thyristor's middle leg behind a load below $`|r_d|`$ (at 0.99 $`|r_d|`$
the search misses the slow growth that det J's sign shows, and the verdict is `undecided`). It can't
decide some devices at all. One with an active gate: a gate's state has no diagonal in $`H`$ (its row
isn't a store); pairing each gate's row with its own state would give it one, its relaxation
$`\alpha + \beta`$ dissipating, but HH at rest keeps a direction below zero for every weight per gate
from 1e-9 to 1e6, sodium activation being regenerative. And a metal | electrolyte | metal cell at a
held current: unfolded its store is convex, but the metal's ohmic link to the terminal is 1e10 times
the face's reaction, and V̂'s last pivot block is resolved only to rounding. It costs one LDLᵀ (a second on a failure, the reference that splits its count) and about six
more for the rate: 7k–41k of Σm³ on bench's stability cases (its `dissipation` counter, which
its baseline doesn't yet record). Otherwise the verdict is `undecided`, and `reason` says
which certificates failed (the count, how many of the rank bound's modes were verified; the
dissipation form, its directions; the contour, if asked) and that `contour: true` is left.

Pass `contour: true` to count growing modes independently of the Krylov search.
`diagnostics.contour.unstable` is the number of finite roots in the open right half-plane,
counted with multiplicity, or `null` with a reason if the count could not be certified.
A zero count and decay of every verified mode give `stable`. A positive count gives
`unstable`. A refused count or a verified mode overlapping the axis withholds the
contour decision. Any prior verdict still applies. Contradictory certificates cause a
refusal. `diagnostics.contour.nominalUnstable` gives the count when it was withheld
despite resolving the nominal pencil. With this option `ok` also accepts a decided
verdict when the requested mode list is unresolved. `window.modesResolved` and
`window.modeReason` report the status of that list. `window.rightmost` and mode
multiplicity still depend on the mode search.

The counter uses the determinant of the same law-deflated, island-bordered pencil.
Sparse elimination tracks each pivot with a quadratic expansion and a remainder on a
complex disk covering an imaginary-axis segment.
Each pivot stays away from zero throughout that disk. Its endpoint phases can therefore
be subtracted on one branch, even when the sum across pivots spans several turns.
At shared endpoints the two phase estimates agree modulo $`\pi`$ within their error bounds.
Joining them on that branch cancels interior endpoint errors while preserving the turns.
The algorithm shrinks a segment when its enclosure fails. At infinity it scales nonzero mass
rows by $`1/s`$ and ideal particle multiplier columns by $`s`$. It verifies the resulting
reversed pencil across a disk about $`1/s=0`$. This certifies the degree and excludes any
roots beyond the scan radius. The reversed pencil also supplies the remaining phase to
infinity. `contourBudget` caps attempted imaginary-axis segments (default 1024). A budget
refusal reports the limit and the last certified frequency. The
certificate pertains to the discrete linearisation at the supplied state. Its entry
enclosures cover numerical expansion and elimination of the nominal coefficients.

`impedance` also accepts `rates` in place of `omegas` to evaluate terminal
response at complex Laplace rates. At held voltage, a terminal-coupled mode gives a pole
of admittance and a zero of impedance. Impedance poles impose zero perturbation current
and belong to the corresponding current-held pencil.

### Names, warnings and readouts

What a user reads is in the definition's words. `src/names.js` turns each internal key family the
records and the layout use (`eta@g:i`, `amount@g:i`, `phi@g`, `face@f:N:i`, `gate@f:k`, `V@left`, and
the record and channel ids `region:r`, `sg@g:i`, `bv0@f`, `contact:left`, `port:base`, …) into what
the definition calls it: a region by its name, a face by its key, a species by its name, a node by
its x, its index and its region, a reaction by its path. `compile` names its refusals past
`normalize` (whose own already name definition paths), and solve, newton, advance, impedance,
stability and branch name their reasons, warnings and throws at their exits (`model.named(text)`
for anything else). Its table is checked two ways: test/names.test.js names every key the records
of eighteen devices make, each family met; `node tools/refusals.js` runs the suite with names.js's
observer installed and scans every refusal, warning and throw it provokes for a raw key (`RAW`)
and for a key names.js read short of (`misparse`: one that runs on past where its pattern stops is
left raw and reported). A port's or a light source's name is carried in the keys, so one holding a
space or the keys' punctuation is refused at compile. Every verb also refuses an option it doesn't
know, naming the nearest spelling (src/options.js).

When a held-current step underflows as the terminal voltage runs away, and a steady solve finds
no state at that current, advance names a depleted carrier at the contact or a depleted species
elsewhere in the device. Steady Newton and advance use the same test for depletion in the device's
boxes. A species' least concentration divided by its most must fall by at least a factor of 1000.
For an interior site the steady ramp must also show depletion of that species at that box, either
at its last converged point or in a failed Newton run. Voltage motion after a current fold can itself
deplete a species, as in the iron cell in test/electrode.test.js. The contact case measures the
single supplied carrier's amount at the contact against its amount at the start of the call.

Every verb's result carries `warnings`, an array ([] where there are none, ok or refused) of
`{ code, message, detail, where?, note?, …its numbers }`. A page shows `message` to a reader who can't check it, so it
says what on the page may be wrong, sized, and what its author can write to change that, in one or two plain
sentences. `detail` is the rest: the measure, its threshold, how it was read. `note: true` is one with nothing in it for
a reader: `advance.budget` on a clean stop and `branch.budget`, `carry.restart`, `advance.gauss-fallback`,
`advance.change-floor` and `stability.left` always; `carry.charge` on a regrid alone; `advance.state-error` and
`advance.current-resolution` where the error is under 1% of the amount or the current (0.01 RT of a level or a voltage), and
`solve.unbounded` where what is left to solve is; `grid.debye` on a cold solve whose `grid.error` sizes the same region's
layer, and both in a region crowded past twice the 10 mol/L of `statistics.concentrated`, where a layer is
thinner than an atom and no finer grid catches it. Each message is held to its length and its words, and its advice is followed on
a small device of its own, the numbers read from the message, until the warning goes (test/warning-words.test.js).
The codes: conditions.js cautions at the state it reads
(`statistics.debye-huckel`; `statistics.degenerate`, a band carrier, a species its material marks
`band: 'conduction' | 'valence'` as semiconductor() does, past a quarter of its c_ref;
`statistics.concentrated`, a solution's ideal solutes summing past 10 mol/L at a node, the ceiling a
real solution has and an ideal one doesn't; `grid.error`, on a cold `solve()` alone (api.js
`withGridError`), a flow, a voltage or a blocking contact's charge the grid puts off by more than 1% of its own scale, by the
estimate in [the grid's error](#the-grids-error), silent beside `grid.drift`, and beside `grid.debye` where it has no number; and `grid.debye`, a layer the grid doesn't resolve: every non-neutral
run of nodes, a contact's plate, a face's side, a junction or a depletion edge, read at its wall
or its worst node, its cell over its local Debye length, warned of where its kind's measured error
law, A·resolution² with A 0.42 at an electrode, 0.13 at a plate and 0.0012 at a junction, passes 1% or
[the pressure test](#screening-charge-in-a-wall-box) finds excess charge.
`solution().gridLayers` lists them all; and `grid.drift`, a species whose flux varies through cells
of drift Pe > 1 in kT, Scharfetter–Gummel's flux error λ(Pe)·s·h carried to the concentration it moves
in the cell's residence time c·(cell volume)/N₁ (N₁ its one-way flux, with a region's eddy mixing beside),
or in a stepped state's time since 0 if shorter, summed over the region past 1% of the species' amount
there; and `grid.front`, in a transient, a contact or a reacting face whose first cell passes on less than half of
the flux that crosses it, the front still inside: conditions.js `trapped`), a cold start that set a terminal's charge, conserved under
a held current, to 0 (`cold.sealed`; a sealed stretch's amount is the c0 it gave, no news), a converged state with no error bound
(`solve.unbounded`), a steady state frozen rather than at rest, a reaction 10 RT or more from
equilibrium whose stretch nothing supplies freely and whose rates don't cancel, passing on the rows'
floors alone (`solve.frozen`, steady.js frozenReactions), steps on errorScale 'change''s floor (`advance.change-floor`), a held current
past what an electrode's reaction can be supplied with, its reactant under 1% of its most at the
reaction's node while the terminal's $`|dV/dt|`$ grows (`advance.runaway`: the species, the grid's
limiting current where steady's ramp stalls, which moves with the grid, or `limitUnread: 'budget'` where a
budgeted call's leftover didn't reach it, V's rate; the run-away is the model's transient and is returned), a call
that ends at a steady state stability() finds unstable after steps long against an oscillation it
followed (`advance.unstable-rest`: the mode's growth rate and period, the step that damped it), a call
`budgetMs` stopped short of its end (`advance.budget`: the time reached, and where it is, a promise over
3× there that a frame can't rerun; `branch.budget`: the V reached, and how to continue), a returned
state's carried error over 3× its scale after its reruns or carried in (`advance.state-error`: the row or
store in `where`, its ratio, error, scale and what was carried in, and `floored` where `concentrationAtol`
held its level, which a lower floor holds and a tighter rtol doesn't), steps that fell back from Gauss's
first form onto the ordinary rows' rounding (`advance.gauss-fallback`: how many), a current at the end or a
landing whose estimated error is over $`3(\mathrm{rtol}\,|I| + \mathtt{currentAtol})`$ and over its resolution,
within the promise only through the resolution its scale adds (`advance.current-resolution`: the terminal,
the error, the resolution and the time; the current is good to about its error, not to rtol), a source's
terminal whose conduction and displacement aren't read beside its current (`advance.split-unread`: the
terminal and the time; its ledger's split is the last step's), a waveform that
ends no later than its call's start, held at its last value throughout (`advance.past-waveform`, at
`V.name` or `I.name`: the clock is absolute, so it's said, not moved; once along a chain of calls, and
a wave ending at the call's start only where the state already holds its last value), a state its
call left inside a waveform continued by a call that names none of its terminals, held at the wave's
value there (`advance.waveform-dropped`, at `V.name` or `I.name`, once: kept per returned state in
api.js, so a Worker's states, posted back as copies, don't carry it), a branch event
found and not located or a stability mismatch (`branch.unlocated`, `branch.mismatch`), and an
impedance past a tenth of an ε = 0 bulk's onset (`impedance.neutral-bulk`), and a stability
verdict other than 'stable' beside a store that curves down only along a sealed liquid's compression
ε, which the model gives no energy (`stability.compression`: the directions, and the remedy). And the definition's
own, on every result (compile finds them: the model's `warnings`): a profile table covering under half
its region (`definition.profile`), a diffusivity above 1 m²/s (`units.D`), and a
material whose μ° are for another temperature than the
device's (`mu0T`) where something reads them, a reaction whose net μ° in it isn't zero or a face passing a
species into another material whose μ° for it differ (`definition.mu0T`: `material`, `mu0T`, `T`, `reads`,
the paths; definition.js mu0Warnings), and an insertion host's OCV table whose μ at half
full sits 20 RT or more below the species' mu0 (`definition.host-mu0`: `material`, `species`, `zeta`,
ζ(½); definition.js hostWarnings), whose reaction's exchange rate is then e^{α·ζ(½)} of its own on the
curve; advance's jump and cold-start refusals name it in place of their ramp hints. Never a refusal.

`solution()` reads, beside φ and μ̄: c, V = μ̄/(zF) and Vstd = μ°/(zF) + φ per species and node (c
its store's amount over its volume, under any statistics model; NaN where absent, V and Vstd for a
neutral species, c and Vstd in a conductor), each terminal's `supply` by species (its held boxes'
supplies, into the device), `bulkReactions[k]` (`rate` per node, mol/(m³·s), and `total`) and
`faceReactions` (each face reaction's rate per area and total), each toward its products as
written. test/readouts.test.js holds each against a second route: c against the ideal law of μ̄
and φ, Vstd's gap against the band data, each carrier's supplies against what recombines, SRH's rate
against its closed form in c, and a face reaction's against the Fe cell's current.

`advance`'s `record` (`{ every }` or `{ at }`, the facade's `{ times }`) lands on each time inside
the call. A positive `every` that cannot move the starting clock on a call with a positive
duration is refused. A record time within the clock's rounding of a landing is that landing
(`recordTimes`: $`64\varepsilon|t|`$): of the end, on either side, the end; of the start, row 0;
of an earlier record time, that time (each of these at most $`10^{-9}`$ of the span, so a late
clock's call stepped by single ulps lands on each); of an interior breakpoint, the nearest
breakpoint, taking its left reading at a jump, whatever the span (an ulp past a jump would read
its far side). An exact breakpoint and the end each keep their own
reading. The step that would cross a record time is cut to end there (or, under two steps away, reached in two even steps), with no
breakpoint: the history and the step control carry on through it; a fixed step lands on its own
grid at the clock's resolution. Under `promise: false` a time inside a step is read from that step's
interpolant instead (`denseRecord`: a BDF2 step's passed charge the quadratic through the last three
step ends and its current that quadratic's slope, which at the step's end is the step's own current; a V
that is an unknown the quadratic through the three states; a BE step's the line and its mean; a probe
reads the state interpolated so, its drive the time's and a face tie's flux on the line from the step
before's to the step's own: before, a probe landed on every record time, a frame loop recording φ on a
10 µs grid stepping at the grid), so the steps are the unrecorded call's to the bit and recording costs none (the Fe CV every mV: 493 steps, where
landing on each took 1,292). Its `trace` gives each terminal's V, current (the state's reading,
refreshed at each landing with its `currentError`, one factorization a landing, its error read as
$`\nabla I\cdot E`$ there, on a reader of its own so the steps never follow the record; two before, the
reading at $`x - E`$ differenced, +16% on the Fe CV every millivolt, +10% on the axon's 300 points) and passed charge at each time, t1 always the last, and `total`, each terminal's passed over the call; a refused call
returns its trace to where it stopped. passed books each step's charge as its time formula implies
it, ΔQ = (h·I + b·ΔQ_prev)/a (step-equation.js's a and b; BE's h·I), and each jump's impulse whole:
on the blocking cell, all of whose current is storage, it is the plates' change of charge to 1e-15
under BE and BDF2, fixed and adaptive. The Fe CV recorded every millivolt takes 1,708 steps in one call, against 1,145 unrecorded and
40,598 by chunks, one call a landing (test/record.test.js).

Refused by name where they ran on or crashed: a material whose data are for another temperature than
the device's (its `T`, which semiconductor() stamps with the data's name, `data: { semiconductor }`,
so the fix names the call that makes them; definition.js dataTemperature, at 0.01 K), a drive that
jumps at a breakpoint without saying so by its side,
newton from no state (it has no cold start), and a driven species channel that makes net charge
(layout's electrical gauge on its affinity; a current source, onto its own terminal's row, is the
circuit's).

### Carry, regrid and edit

`src/carry.js` holds three verbs, `regrid`, `edit` and `carry`, and the drive variants they start
from; its contract is at its head. A drive's kind is a control of the call: `variant(model, kinds)` compiles the
definition with a terminal held at V, at I, or at V behind R, once per kind set, held by the family
of the model it came from. Every verb starts at `atCall(model, state, controls)`: it runs on the
state's own variant (a state names it by its key; its controls name each terminal's kind, R by
value), switches where the call names another kind (I on a terminal held at V, R, V on one held at
I), carrying the state across exactly, and fills each terminal the call doesn't name with the
state's drive (cold, the definition's). `solve(model, s, { I: { left: I0 } })`
from a state held at V switches the terminal; at the state's own current it returns the state (to
3e-15 RT, no Newton iteration), and Z at the held current is 1/Y at the held voltage.

`regrid(model, grid)` and `edit(model, patch)` compile new models from the model's own copy of its
definition (`model.definition`, `model.options`). A regrid's device options replace the definition's
grid and every region's own grid but those it names in `regions`. An edit's patch is `'/'`-paths by
name (a region or port by its name, a face by `'A|B'`, an element without a name by its position),
each value replacing what's there whole; the grid, a terminal's drive and a region's c0 are refused
as other verbs' jobs (regrid; a control of the call; a cold start).

`carry(model, state)` maps a state of the device model was made from (found through regrid's, edit's
and the variants' lineage, or `{ from }`). Across an edit of T it first puts the old state in the new
T's units by what it means (rule 1a: each node's composition kept, φ within a region and a held V in
volts, with the new material's μ° in its levels and the Donnan jump at the kept composition): copied as unknowns, 100 mM of KCl beside its bath came
out 0.018 mM carried from 280 to 310 K, silently, and axon.html's temperature slider then crawled
through a diffusion from its bath. That lineage is weak: each model holds its parent through a
`WeakRef`, so a chain of edits keeps no model it came from once the job that made it ends (a state
holds only its model's key). The facade's `dev.carry` passes `{ from }` always: each state a device
returns keeps that device's model (a `WeakMap` from the state, and from its `u` and `uLo`, so a spread
copy counts, to the model, live while the state is), and
each model knows its lineage, a token one `compile()` shares with every regrid and edit of it, so a
state carries between any two devices of one lineage, either way, and is refused from another. (Not
`WeakRef`s there: a `WeakRef` keeps its target until the job that made or read it ends, so a
synchronous sweep of edits would hold every model until it returned. In a Worker, a state arrives as
a copy, which no device returned: worker-thread.js finds its device by key among those it holds in
the same lineage, and `live()` releases each worker device an edit replaced, rather than waiting for
the page's `FinalizationRegistry`, which a page that allocates little may not run for many ticks:
without it, 30 ticks held 159 MiB in the worker.) Onto another device it keeps each terminal's kind of drive,
landing on the variant of model's family that holds it as the state's device did (unless model is a
variant that switched that terminal itself), so a solve that names nothing keeps the state's drive;
`dev.carry(state)` of a state of its own family returns it as it is:

| What changed | What carry keeps | How |
| --- | --- | --- |
| nothing (the same key) | the state itself | returned as it is |
| a drive's kind (a variant) | everything, exactly; a steady state stays steady (not its `errorBound`, which bounded the other problem's root: a solve bounds it again) | the new terminal's V the old drive's; the switched drive the state's own: I its readout current, V its voltage, a source behind R at V + I·R |
| the grid | a node's unknowns at its place: region by name, fraction along it; every conserved stretch's amount; a face's, port's and terminal's own unknowns by name | linear between old nodes, copied (both words) at one; then rule 2 and 3 below |
| a region's length | the same, by fraction | every concentration, the profile stretched with the region; a sealed total still c0's goes to what a cold start of the new device holds, and each box's net charge stays (rule 2d) |
| a material constant (ε, D, μ°, statistics) | levels where the stretch is open, amounts where it is sealed | rule 2 and 3 |
| a contact's kind (a bath ⇄ a plate) | as above, by what the new device conserves | a bath's held edge box counts in what a seal then keeps |
| a reaction added or removed | each stretch's amount where the new drive conserves it | the new combinations' targets the carried amounts' |
| a face's structure (a dipole, a capacitance) | levels and amounts as above; φ̂ by Gauss | its own unknowns by name |
| a species, region or port added or removed; regions reordered or renamed; any unknown with no counterpart | refused, by name | the reason says what carry would have to invent or destroy |

Rule 2: what can't change in no time is the amount in each place. Every store's amount is the old
one's, box by box, at any drive, and φ, the levels and the driven voltages follow from them on the new
device's rows. (Keep an ion's level instead and let φ move, and the ion has drifted: a perovskite cell's
vacancies, of D 1e-17 m²/s, crossed it in the carry of a doping edit at open circuit, every total exact and V_oc
55 mV off.) An ion that a contact held at a voltage feeds, with
nothing but diffusion between, has to be able to screen, so it is carried at the level that holds its amount, beside a φ that goes with
the contact's (`follow`). Where that φ goes is read in the contact's own box: to where the ions it holds have the net charge they had. Nothing in that
asks what was edited or how it was written, so a bath by its composition and the same links written out carry alike, as do a μ° under a bath and the
same shift in the reaction, a reference electrode, and a temperature with its materials. Where a current drives the contact, φ stays and V goes the other
way, so a wire's change of reference moves V by just that and no ion. Behind a membrane's leak an ion keeps its amounts, as behind a wall, and so do a cell's anions that its membrane blocks and an ion adsorbed on an electrode; so a patch whose
capacitance doubles keeps its charge at open circuit and halves its voltage.

Electrons and holes, by name or by the `band` their material gives them, keep their levels. It isn't a matter of right: keep their amounts and the kilovolts don't come, as long as a doping brings its carriers with it.
But the state then starts a dielectric time away from anything a page shows. On an npn transistor a steady solve from it took 128 iterations for 6, a frame after it five times
the steps, and the first instant read 10⁷ A/m².

A length (rule 2d) isn't something the ions go through. The definition writes densities, so a longer region brings its fixed charge, and
its ions have to come with it: kept as they were, 20 nm more of a perovskite held a net charge of 0.05 C/m², which the contacts' carriers hid, and J_sc fell from
221 to 42 A/m² with every book balanced. `restock` puts the old state's amounts in the new lengths, and the edit then goes node to node as any other. One question is asked, once,
of the state on its own nodes: is each total nothing changes still what c0 made it? The answer is kept with the state (`state.recipe`, each total's difference from c0's, or null for a
history) through every carry, solve and frame after, since in another section or on other nodes the same amounts would look like neither. Those totals (`writtenTotals`) change by what c0 makes of the new device beside what it made of the old,
so a cell holds what its own cold start would, whatever the path. What c0 makes is its integral (`madeOf`), not its sample on some nodes: ten cells can miss a narrow pulse of salt
that two hundred see, and a film that has long since mixed doesn't care. So onto other nodes alone every total stays, with one exception. A graded fixed charge is read
afresh on the new nodes, its sample is another charge by parts in a million, and the ions set beside it have to follow by that much, or a film with no carriers to hide it stands at
kilovolts. They do, by that charge and no more (`resampled`), each in proportion to $`z^2c`$. Both are the device's own and not the path's, so a slider dragged through any grids and back leaves
nothing behind. The length itself goes in where the region is neutral (`cellsBefore`). Stretched whole, a MOS capacitor's depletion layer was a tenth wider and a tenth full of
new dopants with their holes, where there can be none: at an open contact its voltage came out 0.14 V off, and the holes took the next step hundreds of tries to sweep out. A layer is as
wide as its charge and voltage make it, so each old cell grows by $`e^{mw}`$, $`w`$ near 1 where the charge is a small part of the ions' and φ goes by little over a Debye length, and near 0 in
a layer; only where the layers leave no room does everything stretch. Past a port's window the new piece is made of the neighbouring solution, neutral, and the electrode's charge
stays in the window (`atWindows`). The profile is that lengthened one, and as near to it
as those totals and each box's net charge allow: $`c\,e^{\Sigma x\lambda - z\psi}`$, one $`\lambda`$ per total, with $`x`$ what the species counts in it, and one
$`\psi`$ per box. The $`\lambda`$ are per total and not per species so that a pair at equilibrium stays there: lengthened with each isomer given its own c0,
a film at rest started to react. An ion that can't move takes no $`\psi`$, so a background of them is carried as the same charge written `fixedCharge`.

What the tests of a carry kept missing, two reviewers found in an hour each, and it was always one kind of thing: the same device and edit, said another way, gave
another answer. `npm run carry` asks that of random small devices (species in reverse, a bath or its links, two halves of an edit, two edits in either order, there and
back, a nanokelvin more, carriers under other names), whether an instant edit moved what no instant can, and whether another grid changed what the device holds.

Onto new nodes (rule 2a) the old device is put on them first, unedited (`onNodes`, compiled on the new
device's cells), and the edit then goes node to node. The first step is the one place where levels are kept for the
ions that move: each ion's amounts interpolated by themselves leave two ions a part in 10⁶ apart as charge through
the bulk, and with every total exact a 100 µm cell regridded at open circuit started at −4 kV. At kept levels φ
follows by Gauss and they screen one another, and since nothing but the grid has changed, what they move is its error.
Each conserved total then gets one unknown λ: the levels of its stretches, weighed as it weighs them, move
together by λ, and with them the voltage of a contact that stores no charge of its own. Along such a direction no
exchange with a contact changes its affinity, so two contacts on one stretch stay equal. Newton finds the λs on the
projected state, its slopes by differences (`meetLaws`), an ion's total on its logarithm: 5 to 15 projections of
2 to 4 ms. One direction is stiff: every ion of a medium shifted by its charge number, φ with them, changes
nothing but the charge on the walls, 1e-5 to 1e-9 of the ions, and differences along one ion's own shift can't show
it. So each medium's net charge is an unknown and an equation in place of its largest ion's (`movesOf`). Where the medium is
strictly neutral that charge answers to nothing and is skipped; where a reservoir's ion screens the others it isn't stiff, and isn't used.
A species that doesn't move (a trap's two states, a fixed ion, a redox site, a port's surface) is spread by place: an old box's
amount evenly over the new boxes it overlaps, so a place's shares sum to its old total and a trap keeps its density,
half an old cell off at most where that is graded.

A total that can't be met to 1e-9 refuses the carry, as does a fixed charge edited beside sealed ions where its field can't
be put on the rows, naming the charge. Every conserved total is compared at the end (`ledgerOf`), and one that moved past 1e-9 of its
terms is said, `carry.amount`: `amounts`, under r.amounts's labels (on `carry.charge` too, where the charge moved with it).
test/carry-laws.test.js has the totals; test/carry-place.test.js what they can't see of the places (one state carried at two
wires, two spellings of one device, D → 0, a frame that agrees with itself); test/carry-whole.test.js the rest (the mirrored
device, the order of the lists, an edit that changes nothing, a uniform μ°, an edit of size ε, there and back). Rule 3: the step's own projection onto the algebraic rows
(step-start.js `projectStart`, before = the carried state, its `levels` option holding an open
stretch's levels): every box keeps its amount to 128 ulps, and a terminal driven by a current or
behind R its stored charge. One held at a voltage keeps its V, and its stored charge is what Gauss
makes of the carried state: a regrid moves a plate's by its grid error (the salt cell's +0.062% on
55 → 135 nodes mid-transient, +2.2% on 55 → 35), and an edit that changes a sealed region's fixed
charge leaves the difference as the region's net charge, held against the plates (an n slab made
twice as long, its electrons kept: −8.0e-4 C/m² on each plate, 3.9 V across it, where a cold start
of the new device is flat). Each that moves past 1e-9 of its own and the device's charge is
recorded (`carried.charges`) and said (warning `carry.charge`). Where an edit moves it beside a
stretch open to a reservoir, whose levels the carry keeps, the reservoir supplies the counterpart at
once, and the warning names each species' supply: a V-held gate over 600 nm of a 1 µm cell of
100 mM NaCl at ε = 0, narrowed to 300 nm, takes Na⁺ +4.624e-7 and Cl⁻ −4.692e-7 mol/m² from the bath, F(ΔNa − ΔCl) the
gate's lost 0.0899 C/m², where the device itself would take ~1 µs to charge through the solution and
~L²/D for the salt to settle (test/carry.test.js). The clock is kept; the BDF2 history
isn't (warning `carry.restart`), but Gauss's stable form is, where the state's steps were in it
(`history: { gaussFirst: true }`): dropped, a cell's twins carried 10 ps past a jump came out 95–260×
the promise apart at rtol 1e-8, the next steps taking the ordinary rows to their rounding. The terminal currents are the carried state's own, the step's
Shockley–Ramo reading at it (src/state-current.js, the drive held still): read as a steady
state's, they were its contact boxes' supplies, 0.394 A/m² for a regridded diode passing 0.205. The status is `'carried'`, which impedance, stability and branch
refuse: solve from it first.

A state of any other device is refused by every verb and by `solution()`, naming carry. A model's
key hashes the definition and the compiled records (compile.js): a function by its source (two
extensions with one law name and parameters but other code were one key), but a law that states its
`version`, as every library law does, by its name and version, so a library edit that moves no number
keeps every saved state its model's (by source, an edit of the diffuse layer's charge law that moved no number
law changed every such key). A law's values are what its version answers for:
test/law-versions.test.js evaluates each library law the devices there reach, value and slopes at
eight probe levels to 10 digits, against test/fixtures/law-fingerprints.json, and fails where they
moved and the version didn't (an srh rate × (1 + 1e-8) fails it); a wrapper (`concentrations-`,
`gated-`, `sited-`) versions as `1.<its base's>`. What the probes don't reach (a branch past them,
the two laws reached only through a wrapper or not at all, which it prints) rests on the version alone. test/carry.test.js holds regrid then solve against cold on five devices (open,
sealed at ε > 0, sealed and strictly neutral with a port, open with a port, HH gates), each edit
kind's rule and refusal, paths between calls and a chained session against cold; eleven
targeted mutations of the carry each failed one of them when it was built.

### The public API: the facade

`src/api.js` is the public API, `src/index.js` its
entry (`compile`, the error classes, `units` and the constants, and 1.x's retired exports as stubs
that throw their 2.x form, so a 1.x script fails on first use with its fix) and
`src/kit.js` its kit; each states its contract at its head. `compile(def)` translates a public
definition onto src's compile (`src/api-definition.js`) and returns a frozen device holding no state.
Its verbs (`solve`, `advance`, `impedance`, `stability`, `branch`, and `regrid`, `edit`, `carry`)
each take one options object and return one envelope, `{ kind, ok, reason?, warnings, diagnostics,
state?, start?, …readouts }`, its readouts lazy (one `solution()` on first read) and keyed by name
(`terminals.right`, `interfaces['n|p']`, `ports.base`). A wrong call throws a `CallError` naming the
fix (an unknown option, with its rename where it is a 1.x spelling; `from: undefined`; a state of another device, naming
`dev.carry(state)`; impedance, stability or branch without a steady state); a call that runs and
can't answer returns `ok: false`, and each readout it lacks, and its state, throws a `ResultError`
with the reason when read, through getters that aren't enumerable, so a failed result logs, spreads
and posts. A terminal the call doesn't name keeps the state's drive and a drive's kind is a control
(carry.js's `atCall`); a waveform `{ t, values, repeat? }` drives advance, its knots the step
control's breakpoints, read at a knot by side (a repeating wave's knot in period q at x + q·P, as the
breakpoint list writes it, so the two match exactly) and at the call's end on its left side (a jump
there is the next call's). Options that collide are named apart: the call's accuracy knobs at the top
(advance's `rtol`, `maxStep`, `method`, `step`), each verb's solver internals under `numerics`,
checked against the verb's own option list (each src verb exports it).

`budgetMs`, a call's wall-time budget (an animation frame's), reads the clock (`performance.now()`)
only when finite. Advance checks a finite budget between attempts, including rejections. The
first attempt runs whole. At expiry the call returns `ok: true, done: false`, the state and trace
to there, and the warning `advance.budget`. A rejection's next trial and opening search travel
with the state, even when the clock has stayed put. A projected jump and its impulse are returned
once. At a frame boundary, an accepted interval or a proposed retry after a rejection whose
timestamp would be unchanged refuses with clock underflow. The solves a call takes after its steps (the
runaway's limit, the rest check's state, a refusal's divergence diagnosis) take what's left, through
steady's `budgetStrict` (no Newton round whole: past the budget by one iteration at most), and none
starts with nothing left; a finding cut short is said unread. No rerun starts after a budget's stop (a rerun is the whole
call again), so a frame's promise is judged at the state reached and, over 3×, said in that warning
instead of rerun or refused; the call that reaches `to` is judged as ever. The stopped state carries
the step its control proposed next and its call's step cap (`history.next`, `history.cap`: a drive
function's span/32 is the first call's, where a frame's own span shrinks toward `to`), so a chain of
one-step frames is the straight call's steps to rounding (test/api-budget.test.js). The facade's
waveforms take no such cap (advance's `linearDrive`): linear between their knots, each a breakpoint,
no step can miss a feature, so a short frame steps as the straight call would, not 32 times. solve's budget
lets its first Newton round finish, then stops at any iteration with `ok: false`, `done: false`
and no state: a ramp's or a homotopy's state is at another drive or of another device. A refinement of
a converged state (`bounded()`) cut short keeps that state, unbounded and saying why. branch's
budget stops between steps at a point a continuation can start from (its stability mark decided,
certified at fixed drive): `ok: true`, `done: false`, its points so far, `branch.budget`. That point's
state carries the trace's own (`state.branch`: its tangent, step, starting drive, scales and mark), so
`branch({ from: br, terminal, to })` along the same terminal to the same `to` continues the trace (past
a fold a fresh trace from the last point would set off toward `to`, back along its leg) and keeps the
stopped state as it was; another `to` is a new trace. A chain of one-step calls retraces the straight
trace's points and events: bit for bit through the Brusselator's Hopf point, to 2.5e-13 V beside the
switch's folds, where a rounding of each call's afresh-built operator plans grows (test/branch-budget.test.js).
`record.probes` (src/probes.js) reads a species' c, μ̄ or V, or φ, at a point (interpolated between
its two nodes, in the region named or the one side where it is), or a face's flux or gate, at each time
the record lands on, through `solution()` of that landing's state, so a probe at the end is the result's
own readout; each probe is checked by name before a step.

The translation: `T` required; `library` pieces merged by name; regions named (no `|` or `/`),
`donors`/`acceptors` as fixed charge; faces keyed `'A|B'`; `capacitance: { C, zeroCharge }` as src's
capacitive φ law; `'uncharged'` as src's `'neutral'`; ports and light keyed by name, a port's
`window` in device x; a contact's `bath: { c, reference }` as src's links, each species' offset from
its level μ° + RT·(ln(c/c_ref) + ex(c)) against the reference's (a species, a kit electrode `{ ion, offset }`
such as AgAgCl's offset at the device's T from 0 to 50 °C, or `'phi'`, allowed only where every bath, the contacts' and the
ports', is read so in one ideal material). The excess comes from the bath material's compiled
statistics at its composition. A contact bath is neutral to 1e-9 with the end's fixed charge, or
neutral alone when it names its own material. A port's `bath: { c, reference, offset? }` likewise needs its reference,
passed to src's port bath, which reads the port's V as that electrode in the outside. Gates need `gating: { inside, voltage }`: an inside on the left flips each rate's
midpoint and scale (src's gates read φ_right − φ_left), and `voltage: 'bath-to-bath'` scales them by
k = 1 − C·(λ_L/ε + λ_R/ε) and C by 1/k, λ from each side's bath or c0 in the face's ε, so Hodgkin and
Huxley's numbers go in verbatim (`dev.gating` reads k). A function anywhere, 1.x's spellings (a
capacitive φ law, `'neutral'`, a reference-less bath, a waveform on a terminal, ports as an array, a
port's from/to, grade's species at its top) and keys a level doesn't take are refused by name;
src's own refusals pass through `respell`, which writes its paths (`ports[0]`, a contact's `phi.C`)
and call hints (`solve(model, null)`, `carry(model, state)`) in the public spelling.

What it can't do yet, each refused by name ("planned, not built yet"): light as a control of the call;
`until` and `record: 'steps'`; extensions (`compile(def, { extensions })`).
test/api-*.test.js hold it: the three worked
examples through the facade alone (the diode against Shockley's short diode and ε/w, the Fe²⁺ CV
against Randles–Ševčík and 1.26.0's template as a reference, 22.66 A/m², E½ + 28.76 mV, 58.0 mV, and the axon against
Hodgkin and Huxley's ODE to 0.07 mV over a spike at rtol 1e-4, mirrored too) and a chained session,
the migration table row by row, the definition's translations against src's own spelling, and the
envelope; twenty targeted mutations of the facade, nineteen of which failed one of them when it was built.

## The bundle

`npm run build` bundles the five entries (`index.js`, `kit.js`, `plot.js`, `worker.js` and
`worker-thread.js`, the Worker's own module) into dist/ with esbuild, run through `npx` at the version
package.json pins, so nothing enters `dependencies`. Its chunks are split and shared: a page that
loads `dist/index.js` and `dist/kit.js` reads one engine, one `results` set and `owners` map in
api.js, one copy of each error class. A page fetches seven files there, where `src/` is about ninety
modules (the waterfall a CDN's round trip makes long), and about 385 KiB gzip where `src/` is 846.
It is minified for whitespace and syntax only, its names kept (`--keep-names`, no mangling), so
every name a user reads (an error's class, a device's in the console) reads as src's, and a function's
source, which a model's key counts (compile.js `plain`), keeps src's distinctions. Its source maps
point into `src/`, which ships beside it. `new URL('./worker-thread.js', import.meta.url)` in
worker-device.js resolves inside dist/, since the chunks sit beside the entries. After the bundle,
tools/thread-imports.js rewrites `dist/worker-thread.js`'s one static import of its chunk as a
top-level `await import()`, since Firefox fetches a dynamically imported module's static imports as a
worker, under a page's `worker-src` (a chat canvas's allows `blob:` alone), and gives it a holder for
the messages that arrive during that await, unless driftlet's own boot script holds them (it sets
`driftletBoot`); the source map moves a line with it.

dist/ is built when a version is published (release.yml; `prepublishOnly` by hand), not committed. package.json's `exports` stay `src/`: Node and a
page's own bundler read the source, and a second path into the package would be a second copy of it
(below). So dist/ is reached by URL, jsDelivr's `…/dist/index.js`, and not as `driftlet/dist/…`.

Two copies on one page (dist/ beside `src/`, jsDelivr's `+esm`, which bundles each entry alone, or two
versions) each keep their own results. Every result carries `Symbol.for('driftlet.result')`,
non-enumerable, so a spread or a clone drops it and `Symbol.for` makes it the same key in every copy:
a result that has it and isn't one of this copy's is another copy's, refused as that, naming the fix
(api.js `fromAnotherCopy`), where a copy the user made keeps its own refusal (test/copies.test.js).

Its checks: `npm run test:dist` (tools/dist-test.js) runs test/bundle/dist.test.js (the entries
share one engine, compileInWorker starts dist's thread and answers to the bit, each refusal's name,
message, class and instanceof read as src's, the tarball carries dist/ whole) and the docs' and
demos' tests on dist/ through tools/dist-hook.js, which resolves `src/`'s entries to dist/'s and
refuses any other module of `src/`. `DIST=1` serves the pages on dist/ for smoke, latency and shots
(tools/serve.js), and `DELAY_MS` adds a round trip to each request, which localhost otherwise hides.
CI's bundle job runs the build, test:dist without the demos' tests (`--quick`) and smoke on dist/; the
release runs test:dist whole.

## Reviewing one module

A review of one module reads its contract, its code and its tests, and nothing else unless the
contract points there. Each claim cites `file:line` with the line quoted, so it can be checked
mechanically, and a finding comes with the device or script that shows it. A claim about code
not in view is a question, not a finding. Beyond the tests' answers, a change to the core is
checked by `bench/bench.js --check` (the drivers' deterministic work counters: factorisations,
solves, iterations, against `bench/baseline.json`), `bench/stress.js` and `bench/promise.js`
(random devices, every result judged by `check(r)` and `test/consistency.js`, and advance's promise
against finer references, each against its saved summary), and, against 1.26.0 as a second
implementation, `tools/oracle` (1.26.0's suite recorded, then replayed on 1.26.0 through
`tools/oracle/adapter-v1.js` and on 2.x through `oracle-adapter.js` at the repo root, which translates
each 1.x call into the public API; tools/oracle/README.md has the commands). A move or refactor meant to
change nothing changes none of their numbers, and `npm run shots` retakes the demos' screenshots
byte for byte.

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
- **A new warning** is logged everywhere the suite and bench's families trip it before its threshold
  is settled, and read there as its user would.
- **A check that passes** says how many cases it judged: one that judges fewer finds less.
- **A rewrite** is compared with the last release over all of these before anyone reviews it, and the
  reviewer gets the list of what should survive, what shouldn't, and what the next step must do.
