# When a page says (grid.error)

A warning's `message` and a refusal's `reason` are for the person at the page, and end in their code. A page
often has no console in view, so the code is what a reader can pass on: below, what each asks the
page's author for. The exact numbers are in the same warning's `fix` (a refusal's `r.fix`), which the kit's
[`statusLine`](pages.md#the-status-line) logs; a script reads them [from its fields](running.md#using-a-device), not from the words. What each measures is in [internals](internals.md#names-warnings-and-readouts).

| Code | What to write |
| --- | --- |
| `grid.error`, `grid.drift`, `grid.debye` | a finer grid where the message says: `dev.regrid(w.regrid)` where the warning has a `regrid`, else that region's `grid: { hmin, hmax }`, at first a quarter of what they were |
| `grid.depleted`, `grid.front` | a smaller `hmin` at the end it names. For `grid.front`, compare at the same time or frequency on `dev.regrid(w.regrid)` |
| `grid.layer` | the other way: a longer first cell (`hLeft` or `hRight`, `hmin`) beside a face with `diffuse`, or an `epsr` and no `diffuse` |
| `grid.salt-end` | repeat the current history on `dev.regrid(warning.regrid)` and compare voltages at the same time |
| `statistics.degenerate` | `statistics: [{ type: 'fermi-dirac', species: ['e-'] }]` on the material, or a lower doping |
| `statistics.concentrated` | a smaller voltage or current, or less salt; in a solid, `statistics: [{ type: 'lattice', species, cMax }]` |
| `statistics.debye-huckel`, `statistics.fold` | less salt, or a narrower voltage range |
| `mixture.compression`, `stability.compression` | a contact holding every species, where the gas or liquid is closed in |
| `definition.barrier` | a pinned contact's `zeroCharge`: the barrier for electrons, or the gap less the barrier for holes |
| `definition.trace` | the trace you mean, where a voltage or a rate depends on it; a bath or `c0` given 0 takes a millionth of the most of it in the device, or of the salt where there is none: beside 100 mM, more than a nanomolar enzyme |
| `definition.profile` | a table's `x` is the device's, not its region's |
| `definition.left-behind` | the place it names (a port's `window`, a table), in the same `dev.edit` as the length; its old numbers, where it is right as it stands |
| `definition.unnamed` | each ion's way across that membrane, in the face's `species`: `'blocked'`, a `permeability`, or `'equilibrium'` where it does pass freely |
| `definition.mu0T` | `mu0` at the device's `T`, with `mu0T` beside it |
| `definition.host-mu0`, `definition.adsorbate-mu0` | a `mu0` on the host's own `ocv` curve; an adsorbate's on the dissolved ion's scale |
| `definition.she` | `bath(c, { reference: SHE, offset })`, or `reference: RHE` |
| `definition.beam-twice` | one beam, `alpha: { material: α, … }`, for two that are one |
| `units.…` | the number the fix names, through the kit's `units`; for `units.gates`, a nerve's gates at the device's `T`, `hodgkinHuxley({ T }).gates` |
| `light.silicon` | a beam of the material's own: `flux: solarPhotonFlux(gap)`, `alpha` |
| `transport.outrun` | a longer region or a smaller voltage: real carriers stop speeding up at some 1e5 m/s, which driftlet leaves out |
| `transport.breakdown` | a smaller reverse voltage: a real device breaks down, which driftlet leaves out. Where `I` is held, hold `V` |
| `transport.doping-mobility` | the region's `D` at its doping, in `grade` (said by `describe`, not on a result) |
| `cold.sealed` | `from`: a result that holds the charge meant |
| `solve.frozen`, `solve.unbounded` | a start nearer the rest: solve at the voltage named, then let go; a second solve to compare |
| `solve.slow` | on an answer, nothing is wrong: the state is right, and the device would need that long to reach it. For what it does in a time far shorter, `advance` from `c0`. On a refusal, that, or a faster reaction or crossing where the part is fed |
| `solve.not-found`, `solve.unverified`, `solve.start` | nearer settings first, then `from` each in turn; `dev.edit` and `carry` for new hardware, never a new `compile`; a `c0` for what nothing supplies |
| `solve.budget`, `advance.budget`, `branch.budget` | nothing is wrong: call again `from` what came back, or a larger `budgetMs` |
| `limit.depleted`, `limit.full`, `steady.charging` | the device can't: an answer to show. Ask for less current, or run it with `advance` |
| `limit.saturated` | the same, for a solar cell past its photocurrent or a diode past its leakage: hold `V` there and read the current |
| `steady.filling` | the same: a light makes what nothing takes back. A reaction or a contact that does, or `advance` |
| `steady.run-flat` | the cell delivering, which is `advance` from its `c0` (no `from`), or on from a run: its steady state is after it ran down |
| `advance.behind` | just after a jump, often nothing: the first instants take many tiny steps, and it catches up ([a page's way](pages.md#playing-something-in-time)); if it stays, lighter steps: `promise: false`, a larger `rtol`, a coarser grid. (Asking for less time a frame, `by`, silences it and crawls) |
| `advance.runaway` | a smaller current, or `until` a voltage |
| `advance.start`, `advance.jump`, `advance.stopped`, `advance.drifted` | `from: dev.solve()`; a `ramp` for a step |
| `advance.steps`, `advance.clock` | more `numerics: { maxAttempts }` or a larger `rtol`; `retime(r, 0)` |
| `advance.accuracy`, `advance.state-error`, `advance.current-resolution` | a smaller `rtol` in every call of the run, or `promise: false` where rough will do |
| `advance.current-unestimated`, `advance.estimate-lost` | a second run to compare with |
| `advance.unstable-rest` | the `maxStep` named, to see it swing |
| `record.face` | `region` in the probe, the side it is to read |
| `advance.settled` | no `from` in the first `advance`, to start at the `c0`; or a drive to change |
| `advance.past-waveform`, `advance.waveform-dropped` | `shift(wave, r)`; the wave again in every call |
| `carry.charge`, `carry.amount`, `carry.c0`, `carry.current`, `carry.not-found`, `from.unsteady` | a solve before going on, or a cold one on the new device |
| `layer.drop`, `layer.reach`, `layer.curved` | an `epsr` on that side in place of `diffuse`, so that the grid holds the layer; or more salt, less voltage |
| `impedance.neutral-bulk`, `impedance.no-dc`, `impedance.not-found` | the frequencies it can read, or an `epsr` |
| `branch.start`, `branch.steps`, `branch.stopped`, `branch.mismatch`, `branch.unlocated` | a start to one side; a smaller `numerics: { step }`; `stability: false` for the curve alone |
| `stability.undecided`, `stability.modes`, `stability.failed` | `contour: true`, or disturb it and `advance` |
| `stability.counted` | nothing: it says what the verdict rests on, behind a resistance or at a held current |
| `live.afresh` | the run played again from here, or a starting amount in the edit (`'regions/…/c0'`): no state could be carried to the changed device |
| `drive.unsupported` | hold that terminal's `V` |
| `live.left-out` | the refused change again, or its slider put back to what is shown, with a `set()`, an `edit()` or a `define()` |
| `call.refused` | a mistake in the call: its reason says which, in the code's own words |
| `carry.restart`, `advance.split-unread`, `advance.gauss-fallback`, `advance.change-floor`, `stability.left` | nothing: always notes |
