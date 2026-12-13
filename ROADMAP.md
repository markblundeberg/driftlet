# Roadmap

What's next for driftlet: open work, each with what it would change for a page and what makes it
hard, then the limits we know of and what's out of scope. What's done is in the
[changelog](CHANGELOG.md), and how the code works, with what was tried and rejected, in
[internals](docs/internals.md). The tag `v2.4.0` keeps this page as it was, with the measurements
and the 1.x record it came from.

Scope stays sharp: 1D, local physics only (everything must keep the Jacobian block-tridiagonal),
pure JavaScript with no dependencies, fast enough for live demos. 2.x's API is frozen, so what's
below adds to it.

## Next

### What a page could ask for

- **A light that answers in frequency, and in colour.** `light` is a drive of the call, but
  `impedance` excites terminals alone: light-modulated spectra (IMPS, IMVS) need a right-hand side
  from the light's entry in the drive sample, and a name for what they return. A beam's `alpha` is
  still hardware, an edit, and a layer that absorbs and makes no pairs (a metal, a contact layer of one carrier)
  can't take its share of one.
- **`until` at a point inside the device** (a concentration, φ across a membrane), read as
  `record.probes` are: it stops at a terminal's V or current alone.
- **`record: 'steps'`, and extensions** (`compile(def, { extensions })`): a trace at every
  accepted step, and custom statistics or laws named by a string. A function isn't
  data: it can't go to a Worker, and a model's key can't tell two apart. An extension's laws need
  the compile-time probes.
- **A frozen species as a named switch.** demos/perovskite.html freezes its vacancies with D 1e-40.
  A switch would say what it means, and let `stability` and advance's promise leave the frozen modes
  out.
- **A warning where grid options turn the grading off.** Given any one option, the graded defaults
  are all off: `{ ratio: 1.2 }` alone makes 8 equal cells of a region that gets 54 graded ones by
  default, unwarned. Filling each default per field would move every such device's results, so the
  warning is what 2.x can add.
- **A warning where a terminal's current is a small difference of large ones.** A lit symmetric bar
  that should pass nothing can carry its two junctions' grid errors, 6e-6 of what the light makes:
  far under `grid.error`'s scale, and a page would plot it. `check(r)` catches it.
- **Carry onto a device with a port or a region added,** from a stated start, or onto renamed
  regions by a map. Both are refused, since carry would have to invent what they hold.
- **src ports.** A porous electrode's `area` as a profile; a window of no width, holding one node's
  level (as an electrode it has no capacitance that isn't the mesh's); a bath under a statistics
  model or over a graded region; links into an insertion host; per-node reaction rates as a readout.
- **src hosts.** Several inserted species sharing sites; two phases (g ≤ −4, or an OCV table's
  plateau: see [phase separation](#later)); a host's face toward an electrolyte region; a
  semiconducting host, its carrier with statistics of its own; a transition state that feels a share
  of the interaction g, where today only the vacancy does.
- **src statistics.** Custom models (an extension, above); a warning where an ion is left out of
  Debye–Hückel's κ, or where its single-ion split shows on ε > 0; flow, mixing and
  Maxwell–Stefan under a model (its K in place of C in the friction, its thermodynamic factor in the
  drive). Gaussian and exponential densities of states, for organic semiconductors. Several models
  on one species (crowding plus activity). A graded c_ref under the lattice or Debye–Hückel.
- **Analytic layers.** At a contact (a plate's charge needs resolved cells today, and a plate beside
  ε = 0 is refused); of ions under a model (a lattice's has a closed charge, q² = 2εRT·ΔP, but its
  excesses don't); a membrane's ions and SRH's carriers read and drawn across one.
- **Adsorbates and surfaces.** Several species on one plane; charge split over two planes (partial
  charge transfer); an inner plane on a metal's own side (surface states); a symmetry factor β in
  the adsorption rate, which today puts the whole gap's drop on desorption (β = 0: sound
  thermodynamics, but not the form most would write); lateral interactions between surface species.
- **Maxwell–Stefan liquids.** ε > 0 where two species or more take room (in a charged layer the
  pressure carries the Maxwell stress too: electrostriction); two reservoirs at two pressures,
  viscous drag, Darcy flow; a moving boundary; a face passing every species; a pressure readout (p̃
  is an unknown already). The mass frame needs conserved combinations with weights that aren't
  integers.
- **What a device says of itself.** `describe()` with the built-in and open-circuit potentials (they
  need a solve) and n_i; each terminal against SHE in a result; a trap level given against a band
  edge (SRH takes n₁); half-reactions as vacuum anchors.
- **More of `check(r)`.** Limits that need a device family's theory (V_oc against detailed balance,
  an ionic RC time), and a transient's steps against its fast and slow time scales. And
  `dissipation(r)` of a transient: each store's dF/dt, and the time scheme's remainder.
- **More curated devices with a reference result,** as `perovskiteCell()` has IonMonger's scans: a
  silicon cell with silicon's absorption as data, an organic bilayer, an electrochemical cell.
- **Neurons.** Markov-scheme channels; calcium and the channels it opens; a resistive extracellular
  space along the axon (two lines, ephaptic coupling).
- **Electron transport and the protonmotive force:** a mitochondrial or thylakoid membrane as a
  face, V_H⁺ coupling the respiratory chain to ATP synthase.
- **Stability for teaching.** A mode's share of Z(ω) (its residue), and a "kick the mode" control on
  the Hodgkin–Huxley demo.

### Where the solver still refuses or says less than it should

Each is loud: a refusal, a warning or an `undecided`, never a wrong answer without one, but for the
first two.

- **`advance` loses a film that only slow flows move, past about a hundredth of the time it takes to.** Two films
  joined through a 60 RT barrier, one fed at `kf` 1e-18 /s: to 1e16 s its level is right (−7.50120 RT), at 1e17 s
  it's 0.5 RT off, at 1e18 s 1.5 RT, and at 1e50 s under `promise: false` at +39.7 RT for −5.156, its result `ok` with at
  most a note about rounding. At `kf` 1e-17 and 1e17 s it's 0.15 RT off; at 1e-15, right. Likely each step's rows pass as
  the steady solve's did, and the part's summed balance wants a row of its own there too (slow-cut.js): not looked into.
  `solve()` is right on it, and says how long it takes (`solve.slow`).
- **A concentrated (Maxwell–Stefan) electrolyte's limiting current creeps on coarse cells, unwarned.** On ten
  cells of a 100 µm cell it read 33% high at 2 V, on twenty 15%. `grid.depleted` reads the ideal ions' own sum, and here
  the solvent's friction stands in D's place: the ions' friction with one another cancels in the sum, so the same
  accounting should hold with c_S/(c_T·Đ_iS). `check(r)`'s finer solve shows it.
- **An electrode cell at open circuit, cold.** Three of the ten that bench's stress run opens refuse
  `I: 0` from nothing (echem 14, 23 and 39 in bench/stress.json), their right terminal the open one.
  The same cells solve with the left one open, so it's the start's fault, not the device's. A cell
  whose charged inventory two fast couples share refuses too (fixed-fixtures.js `fuzzerCell` without
  its slow couple).
- **A cell behind a large R, loaded to 0 V.** Six of the fifteen that try it in bench's react family
  refuse (5, 10, 17, 19, 23, 35), each with its reason in bench/stress.json. Not looked into.
- **A held current at an ohmic contact of a device nothing passes** (a MOS's body at I = 0) is
  refused by name. Its conserved charge telescopes to the gate's, and the law's row makes the system
  singular; probably the body's floating level needs an island's treatment.
- **`undecided` where the answer is stable.** The dissipation certificate fails near a regenerative
  device's folds (a thyristor, bistable's outer branches behind R) and with active gates.
  `contour: true` decides the gated ones (the squid membrane at rest, 124 modes, in 2 s); it still refuses an ε = 0
  region whose amounts are closed, and an electrode's face, whose matrix at infinity is singular.
  Behind R, a Nyquist count of 1 + R·Y(iω) is the honest route.
- **The thyristor's leading mode at a held current** is dropped for the wrong reason: near a pole
  the factor is good, but the solve's forward estimate can't shrink along the mode itself, so the
  probe refuses it. The remedy is in stability's acceptance (pass a solve whose rows pass and whose
  error is along the candidate), not in the factor (and probing without refusing doesn't help:
  inverse iteration's own test refuses the solve too).
- **Error bars wider than the error** on finely resolved axons: the entries' rounding bound grows
  with the grid, so branch marks its Hopf point undecided where the values agree with 1.26's to 1e-7
  (axon.test.js finds it by stability's crossing).
- **Impedance near a zero of Y** can refuse a good answer: its readings' agreement is allowed a
  share of |Y|, which vanishes there. And with three or more terminals a current lost to rounding at
  one isn't read as minus the sum of the others'.
- **The island treatment in impedance of a terminal behind R** at very low frequency (0.01 Hz):
  solve at V, then R, is the route its refusal names.
- **Branch's points aren't held to an analytic layer's mesh condition** (conditions.js), as a
  solve's are; stability's 'stable' is at them.
- **A current in a bipolar electrode** (a field floating between two metals, with another terminal
  that stores charge) comes without an error estimate (`advance.current-unestimated`): its cluster's
  continuity couples the device's two ends. A law in the border would read it.
- **A surface nearly full whose sites nothing fills or frees** solves only to a bare fraction of
  2e-8, and two couples on one to about 1e-14: the law sums amounts that hold the bare sites in
  their last digits. A law written on the bare sites themselves would lift both.

### Steps advance could save

- **A floating V over its promise reruns the whole call,** 2.5 times the work where an axon's spike
  alone needed the finer steps. A tolerance that follows the carried error's growth would avoid it.
- **Many terminals under the promise:** the myelinated axon (24 ports) took 1,109 steps to 0.42 ms
  where `promise: false` takes 210 to 30 ms (1 Dec, not measured since the current check went to
  plain rtol), so its test uses that. Which current sets them isn't measured.
- **An error carried in from earlier calls** can't be rerun away, so a chain says so instead. A
  rerun from where the estimate first passed would cost less than one from the chain's start.

### From 1.x, not yet rerun on 2.0

Each was open on 1.26 (`v1.26.0`'s ROADMAP.md has the case). 2.0's code is new and nobody has
measured whether it shares them.

- a cold solve of an n-Si photoanode in Fe²⁺/Fe³⁺ at 0 V against SHE;
- a floating double layer on a thin polar skin, its φ̂ and levels rattling at short steps;
- a capacitive electrode with adsorbates at no current, from an uncharged start 1.65 V from its
  balance;
- an open base whose end piece has a port, or with holes listed first below 300 K;
- branch on a degenerate GaAs p⁺n⁺ diode (points off by 5e-4), and an electrode with k₀ ≤ 1e-9 m/s
  under a current.

## Later

- **Water at other temperatures.** `aqueous(list, { T })` moves D and ε_r. Still to come: μ°(T) from
  the standard entropies, checked against K_w(T), and H⁺'s and OH⁻'s D(T), which proton hopping
  keeps off Stokes–Einstein (22% at 0 °C). Until then μ° are 25 °C's, and a warning says where a
  reaction reads them.
- **Cross-species transport coefficients together with cross chemical capacitances:** the two halves
  of one Onsager, Jamnik–Maier network, so not one without the other. The general mixed conductor
  with more than two mobile species.
- **Interface states** (charge that follows the local electron level: Fermi-level pinning), and
  thermionic emission at a heterojunction. A contact has the latter already (a `velocity` link).
- **Driven species fluxes:** a terminal that feeds a species at a fixed molar rate, the flux-side
  twin of a held μ.
- **Concentration-dependent diffusivities** beyond what non-ideal statistics already give.
- **Flow through a cross-section, or velocity and mixing as profiles:** a uniform velocity through a
  varying A doesn't conserve the liquid.
- **A custom forward rate** (an extension) that the solver multiplies by (1 − e^(−A/RT)), so
  equilibrium stays exact. Not a bare current–overpotential curve, which loses the concentrations
  and can break detailed balance.
- **Non-isothermal transport** (Soret, Seebeck, a heat equation), which stays local.
- **For a major: a flux law for a neutral salt that runs out.** Scharfetter–Gummel holds the field constant in a cell;
  in a strictly neutral one it goes as 1/c, so a limiting current on coarse cells reads too large (the warning
  `grid.depleted` says by how much). For ions of one |z| and no fixed charge Planck's field is exact: Σc is linear in a cell and φ̂ linear in
  ln Σc, so $`N_i h/D_i = (c_0 - c_1 e^{z\Delta\hat\varphi})\,/\,\langle e^{z\hat\varphi}\rangle`$ with
  $`\langle e^{z\hat\varphi}\rangle = (\rho^{p+1} - 1)/((p+1)(\rho - 1))`$, $`\rho`$ the ratio of the ends' Σc and
  $`p = z\Delta\hat\varphi/\ln\rho`$: SG again as ρ → 1, still two nodes, zero at equilibrium, and exact for the
  ambipolar profile on any grid (to 4e-14 of an integration of four ions, in a cell alone; not built). It moves today's results, each ion's flux comes to read every
  ion at both ends, and mixed valences, a membrane's fixed charge and statistics need a form of their own.
- **For a major:** the band data's keys (`Eg`, `Nc` in eV and cm⁻³ under bare names, where the kit
  is SI), and moving out of the core what few pages use and every path pays for.

**Not planned, though not ruled out:** machinery heavier than a library for live demos usually
needs, worth taking on if a demo or the physics calls for it.
- **Solid phases with complementarity** (a phase at unit activity while any is present, so it
  appears, dissolves and reappears: a pit's salt film, a real precipitate). It needs semismooth
  Newton and a stepper that finds when a phase appears. Surface coverage stands in for a passive
  film.
- **Phase separation** (Cahn–Hilliard; LFP's miscibility gap). A regular-solution OCV through the
  gap is the stand-in. A many-particle electrode comes first: each particle a local double-well
  store with θ, not μ, its unknown (μ(θ) isn't monotone), joined through the electrolyte, since a
  cell's flat plateau and its charge–discharge gap come from particles filling one after another
  (Dreyer et al. 2010, Bai, Cogswell and Bazant 2011; from memory). The catch: the particles must be
  a population of their own, with a spread of sizes, not one per grid cell, or regridding moves the
  steps.

## Out of scope, for good

2D and 3D; non-local couplings such as recirculation, or one well-mixed reservoir feeding several
faces (a region with large mixing is the local stand-in); anything else that breaks the
block-tridiagonal structure. Research numerics isn't the job either.
