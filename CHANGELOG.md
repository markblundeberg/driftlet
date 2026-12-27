# Changelog

driftlet follows semantic versioning: from 1.0, a change that breaks working code comes only with a
major version.

## 2.9.0 (2026-12-27)

2.9.0 is about pages written by an AI in one go: some 170 were, for questions like "why does a statue turn green?", and what stopped them, or misled them in silence, is mended. First, what may change
on a page that already runs.

**Numbers that can change, and are right now**

- **Two contact pads on a film conduct as Ohm's law has it.** Where the edge of a port's window that holds a level (`'equilibrium'`: a source, a drain, a tap) fell between
  two grid nodes, the potential's corner there was smoothed away. With a pad's edge in each of two neighbouring cells a plain
  resistor came out 46% low at 0.1 V and conducted 18% better one way than the other, with no warning and no estimate of it; with ε > 0 it could be 91%
  low. There's a node at each such edge now, and a neutral film is exact on any grid. With ε > 0 the corner is a Debye length wide, so the grid still matters, and it's said where a layer isn't resolved.
- **So do pads that pass their carriers at a finite rate** (a `conductance` or an `exchange` through a window). Where the current enters in a thin strip at the pad's edge, two such pads 4 µm apart read
  80% too much, and the check passed. The cells under the pad now start at a tenth of that strip, √(σ/G) wide, or less. On the default grid the error fell to 0.16%.
  An aligned uniform grid stays as written. A solve under load and a pad's impedance even at zero bias can warn `grid.error` when it misses the strip.
- **A gate may stop anywhere along a film.** One that stopped short of its pads read 70 to 100 times too much current on a coarse grid; one over part of a film between two contacts, 2 to 12% off, and up to 31% for a neutral film on ten cells.
  The grid has a node a hair either side of the gate's end, and where ε > 0 the cells there start at the charge's own Debye length. A right one is no longer said to have its charge off
  under the gate (`grid.debye`), and a voltage step no longer fails ("singular Schur complement") where a window ends midway between two nodes. (A gate too weak to matter, under 1% of the film's charge, adds no nodes.)
- **What those three change in `dev.x`.** Switching a terminal between V, I and a source behind R keeps every node. On a uniform grid a held pad adds at most one node per edge.
  A stiff rate pad can add a group of cells there (two pads on seven cells, 64 nodes in one example). Matching windows along a passive cable need only a node at each join. A gated membrane and a weak leak leave the grid alone.
  Against 2.8.0 the examples' transistor with held pads goes from 55 nodes to 114, the MOS capacitor from 107 to 115 and the coarse axon with its pipette from 31 to 36. A bare wire has three nodes, where it had two. A window narrower than a cell, refused until now, works.
- **The charge a run passes, and the heat it makes, are right under a ramp.** Each current was right, but a resistor's says nothing of how long a step may be, and a step up or down a ramp could be booked whole at its last current:
  a triangle of current that delivers +5 mC/m² read −10.8 (`trace.total`, `passed`), a triangle of voltage on a wire or salt water 17% low in charge, and its heat up to three times too large (`dissipation(r).run`), with nothing said.
  The steps are now short enough for both, to about 0.1% and 1% (a `step` you fix yourself is taken as given). A device that stores charge (a battery, a cell with double layers) takes nearly the steps it did.
  One that stores none takes more, some 70 a cycle on a wire: 1,600 cycles in one `advance` reach its limit of 100,000 and stop, saying so (`advance.steps`). Run it in shorter stretches, or raise `numerics.maxAttempts`.
- **The library's numbers follow the device's temperature.** `aqueous([...])` and `semiconductor('Si')` made without a `T` now take the device's `T` when it's compiled, where a nerve
  at 310 K, or salt water beside silicon at 300 K, was refused until each piece was given it too. A silicon cell whose `T` was set on the device alone has its gap, mobility and nᵢ at that temperature: at 360 K one page's open-circuit voltage goes from 0.62 to 0.48 V.
  A temperature slider is `dev.edit({ T })`, however the piece was made. A number you gave or changed stays yours, whatever it equals, and a
  piece given a `T` is still refused at another. H⁺ and OH⁻ have their own temperature slopes, so water holding them no longer asks for their D away from 25 °C.
  Liquid water's and silver chloride's `fixed` μ° go with them, however the phase is written (`H2O(l)`, `AgCl(s)`), where it's the 25 °C value to within 100 J/mol: taken as written until now, beside ions at 310 K, water's made neutral water's H⁺ 31% low.
  What you typed stays: a gas's or a trap's own μ° is refused more than 2 K from its temperature, as before, now by name and with the edit to make; ions copied by hand from the 25 °C table are said to be 25 °C's (`definition.mu0T`);
  and a nerve whose `T` moves without its gates says so on every result (`units.gates`): warmed from 6 to 20 °C, its spike lasts 1.44 ms where 0.36 is right.
- **`particles` keeps up with a transient.** Where a frame was long beside what it showed, the dots fell behind: after one lifetime of a decay in a single frame 94 were left for 187, and in ten frames still 5% too few. They now stand for each result they are
  stepped to, however long the frame, and a restart to an earlier time draws them afresh. (So a seeded `random` gives other dots than it did.)
- **A probe at a face reads the side it says.** One written as `5e-6`, where the lengths before it sum to 4.9999999999999996e-6, read the far side of the boundary and said nothing. It's the near side, as documented, and `record.face` says so.
- **A run stopped on a current where a ramp turns** (`until`) could end on 1.9 times the current a capacitor can pass, at the corner itself, or in its first instant where V starts from 1 V. It ends on the current just after the corner.
- **A grid's `ratio` given alone keeps the default sizes.** `grid: { ratio: 1.1 }`, and `dev.regrid({ ratio: 1.1 })`, turned the grading off: 8 equal cells for the default's 54, with nothing said. With `minCells`, or at
  a ratio of 1, the cells are equal as before.
- **A late clock no longer moves a run.** A time is one number, and at 100 s two of them closer than about 1.4e-14 s are
  the same one. An LED played in frames of 0.17 ns took 792 steps from 0 s, and from 100 s was refused; a triangle wave on a fast junction was refused from 1 s; 20 ps of voltage at 1e4 s, at the start or the end of a frame of 0.1 ms, never happened, and
  nothing was said. Steps, waveforms and the frames a budget cuts short now keep the run's own time, and the steps and currents are those from 0 s, at any clock tried to
  1e6 s. A trace's rows that late were read up to half a tick of the clock off, 13 to 16% of a fast current, and those within 64 ticks of a waveform's knot were merged with it: each is read at its own time now, and only one within a millionth of the frame (or a tick) of a knot is the knot's.
  What is still said in clock time is only as good as that number: a `to`, a knot, and a `by` the clock would round by over 0.1%,
  which is refused as before (`advance.clock`; `retime(r, 0)`, which no longer throws where a state's last steps are finer than the clock it is moved to).
- **Two of the docs' templates have a finer grid.** If your page copied one, give it the new one. The battery's electrolyte near its limit (`grid: { hmin: 0.1e-6, hmax: 1e-6 }`, about twice the time a run, still some 2 ms a frame): its
  voltage read 34 mV low of 360 in the last tenth of a second before Sand's time. The LED's emitting layer (`grid: { hmin: units.nm(0.125), hmax: units.nm(1) }`, ten nodes more): at 1 A/m² its light read 16% high, a thin sheet of recombination having fallen between two nodes.

**What a page means plainly no longer stops it**

- **A pump, catalyst or leak slider can go all the way to zero.** A zero `k0`, `saturating.vmax`,
  `P`, `G` or material's `kf` closes that path in both directions. Its reading stays in place at
  zero, and the device conserves what the remaining paths leave sealed. Where it was the only path at an electrode, no current passes at any voltage held (a current can't be held there, and it says so).
- **An electrode can start uncharged at no current, or at a set one.** A porous electrode with a double layer and a reaction, followed from the moment it's made (`advance` with no `from`, its terminal at
  `I: 0`), was often refused at its first step. Its voltage now drifts to its couple's as the double layer charges. Where such a run did start, its first point read the couple's voltage
  (a spike on the plot, and an `until` met before anything had moved): it's the uncharged plate's now.
- **0 of an ion or a molecule is a trace of it.** "Pure water: 0 salt" or "clean dialysate: 0 urea", in a bath or a `c0`, was refused. It's now a millionth of the most of that one anywhere in the device (a `c0`'s, of the most in any `c0`). Of one there is none
  of, it's the same trace everywhere, so none diffuses. A note (`definition.trace`) says so, and it's a warning where the answer rests on the trace: a bath's reference, a bath of nothing, an electrode at rest on half its couple, a membrane on the one ion it passes, a reaction in the solution. (Baths that all hold 0 of everything are refused still.)
  An answer under that warning isn't settled: a later 2.x may give another number there, or refuse. An ordinary voltammogram doesn't depend on the trace, and stays.
- **`aqueous` takes an ion of two or three charges written `SO4--`, `SO4-2`, `SO4^2-` or `SO₄²⁻` too,** where a page with any but the table's own spelling stopped. And a species added to a material but not to the
  species list (dissolved oxygen, say) is refused with the line that adds it.
- **`dev.edit` takes a region's new `c0`** (`'regions/film/c0'`), where a slider of concentrations was refused. The edited device starts cold from it; a state carried there keeps the
  concentrations it had and says so (`carry.c0`), and is refused where nothing feeds the species, so `live()` solves afresh.
- **A `live()` device has `solve()` and `impedance()`,** its device's own, for a curve drawn beside the live picture; it was `live().device.solve()`.
- **Library pieces fit together more easily.** A species two pieces list may have its `cRef` from either one (an electron written with a `cRef` beside `metal('Pt')`'s without), and two pieces of one material may give a species twice
  where the numbers are the same. `e-` and `h+` needn't be listed in `species` where a material names them.
- **Contacts and faces take the obvious:** ions `'blocked'` at an electrode's face, `phi: 'uncharged'` on a metal's contact, `dipole: 0` at a metal's face or between two strictly neutral solutions, an `epsr` on a conductor (read by nothing: there's no field in a metal), a contact's or a port's `R: 0`,
  and `I: 0` at a terminal that can pass nothing, such as the one bath of a closed living cell.
- **Baths too.** One may hold molecules alone (`bath({ urea: 15 }, { reference: 'phi', V: 0 })`, in water with no ions in the model); seal a species it lists at a trace; be read as φ in a material that is another's twin under a new name; and be off neutral by a trace (1e-5 of its charge at most), as a `c0` may, which the ion that carries the most charge there balances.
- **A wire held at two voltages answers,** with its ohmic current. `compile` refused it, "nothing to solve", and a page that drove one end by a current
  after that never opened.
- **More held currents are answered.** A current that only a high voltage passes, a floating base's once its depletion reaches through, say, was often "not found". It's looked for along the voltage now.
- **A run isn't lost** on a current that has fallen to nearly nothing (under the promise, `advance` refused a current of 10⁻⁷ A/m² for an
  error of 10⁻⁷, in a record that reaches 40; it returns now, with the error's size in the warning `advance.accuracy`), nor on a rerun that fails after a good one ("step size underflows").
- **`dissipation(r)` answers for a frame whose `budgetMs` ran out** before any step after a jump of the drive, where it threw: its `run` has the energies so far, and the powers at that instant, which take in what the stores are filling by, are NaN.
- **In a Worker, a released device's states still carry,** as they do on the page's own thread. A page that swept a temperature, releasing each
  device behind it and keeping the states, was refused at its first point and showed nothing.
- **`particles(r)` draws a battery's lithium** in a flat insertion host. It was refused as a Maxwell–Stefan mixture's.
- **`lineChart` takes what other libraries have:** a dash as a pattern (`dash: '5 4'`, `[2, 3]`), an axis open at one end (`ylim: [0, null]` starts it at 0 and fits the rest), and looks it passes over (`strokeWidth`, `opacity`, `legend`); a field that would change what the data say (an
  axis of its own) is still refused. `statusLine` takes a sweep's kept `{ warnings }`, and a solved state's `state.time` is 0, where it was missing, so a sweep may start there.
- **A chart isn't drawn empty or unreadable.** Limits that leave every curve and point outside the frame (a size guessed a thousand times off) fit the data instead. A line with one point so far is a dot, where a live chart's first frame showed its legend and nothing else. Ticks on nearly equal values each have the digits
  that tell them apart (3.96×10⁰, four times over, it was), and a value steady to a hundred-millionth is drawn flat, where the solver's last digits filled the frame as a curve. A series that names no colour is no longer drawn in one another series has by its role.

**What was silent, or wrongly said, speaks up**

- **A picture that isn't at its sliders says so.** In `live()`, a slider moved past what the device can do was refused, and then another slider's answer came back
  at the first one's old value with nothing said. It says now what it leaves out (`live.left-out`), an `edit()` or a `define()` refused outright too, until that change is made again or its slider is put back. And with `worker: true`, calls made in one go
  (a reset button's `set()` and `edit()`) are one step, as they are without a worker: the first could be refused for want of the second.
- **`grid.error` doesn't fall silent as a slider goes on.** The voltage across a thin, dilute salt was said to be off at 430 A/m² (29 mV) and not from 450 to past 600 (72 mV):
  once the estimate was too large to give a number, only 5% was worth a word. It's 2.5% now.
- **0 of one side of an electrode's couple says so aloud.** A platinum wire in Fe²⁺ alone rested at 0.277 V, set by the trace that stands for the missing Fe³⁺ (1e-10 mM
  gives −0.121 V), with only a note: `definition.trace` is a warning now where an electrode rests on such a trace. A voltammogram, where the electrode makes what's missing, stays quiet.
- **A heat under `promise: false` isn't given an error bar it doesn't have.** There `stepError` keeps only the steps' books: a nerve's heat under a current ramp read 46% low beside
  a `stepError` a thousandth of that. [Checking](docs/checking.md) says so now, and to take a heat from a call with the promise (right to 0.1% there).
- **A page that stops on a driftlet error says so.** An error nothing catches (a definition refused as the page loads) left a blank figure and a line in a console nobody opens: 8 of 122 test pages. It's now a bar along the window's
  foot, with the message to paste to whoever made the page, or to the AI that did. Catching the error, or `preventDefault()` on the window's `error` event, keeps it off.
- **A cell solved for a steady state says when that state is the cell run flat** (`steady.run-flat`), and what is left in it: a zinc and a copper plate in juice, where a page drew a current of 0 at every voltage; a Daniell cell whose copper has plated on its zinc, at 0 V.
  To see it deliver, `advance` with no `from`.
- **A run that starts where everything has already settled says so** (`advance.settled`). A page of salt soaking into concrete took `dev.solve()` for its start, which is the end, and drew 100 days in which nothing moved: the
  salt right through on day one. It starts at the `c0` with no `from`: `dev.advance({ by })`.
- **A channel too short for its voltage says so** (`transport.outrun`). Real electrons and holes stop speeding up at some 1e5 m/s, and driftlet's don't: 1 V on 100 nm of silicon reads a current some ten times too large. A reverse-biased junction or a photodiode, where speed doesn't set the current, stays quiet.
- **A voltage past breakdown says so** (`transport.breakdown`): over 10 V across a field the gap wouldn't stand, by a rule of thumb. driftlet has no avalanche, so a diode held at −100 V or −10,000 V answers as if it
  would stand it.
- **A solar cell asked for more than its photocurrent says so** (`limit.saturated`). It was answered by thousands of volts (the solar
  demo at −262 A/m²: −1671 V), or after up to a minute by "there may still be one". It's refused in a second or two now, with the current it levels off at, the voltage where that was read (the search stops where a real device has long broken down), and what to hold instead.
- **A battery's electrolyte says when its voltage reads low** (`grid.salt-end`): at a held current, a little too much salt left at the end that is running dry is a lot of voltage. It says about how much, and a grid that mends it. And a concentrated (Maxwell–Stefan) one at its limiting current says how far off it is (`grid.depleted`).
- **The grid judges itself on more devices.** Its own estimate (`grid.error`, `check(r).gridErrors`) had nothing for a device with a port, a
  statistics model, a varying cross-section, a flow or a graded layer: a transistor, an LED, a microelectrode, an axon. It has now, and 56 of the docs' 60 devices
  are judged, where 43 were. An insertion host, eddy mixing and Maxwell–Stefan transport still aren't. On a grid that leaves a charge layer unresolved it's a rough number, which can have the wrong sign.
- **And it misses less.** Electrons and holes recombine in a thin sheet of the depletion layer, thinner than a page's cells: a silicon junction on cells of 20 to 200 nm was 4% low in reverse with nothing said, and 13% low near 0 V where it
  said 1.8%; both are said to within a tenth of the error. A transistor's base current is judged by its own size, where one 7.5% high was lost beside a collector current 30 times larger. A transistor past pinch-off, a diode in reverse, and traps whose own states are modelled say that a reading may be off, and where, in words alone (`gridErrors` is then null).
- **Two liquids just joined** say while the grid can't follow them (`grid.front`, until now said at contacts and reacting faces alone): in the first moments the flux through the join of two layers read half of what it is.
- **A signal too fast for the grid is said** (`grid.front`). At a high frequency it dies away inside the first cell, and a porous electrode's impedance read a phase of −86° where it's −45°. `impedance()` now gives the frequency above which that
  happens, and a `regrid` that mends it. So does `advance` in the first moments after a small step on a porous electrode, or of a ramp on a transistor's gate, whose charging current read up to four times too small or half too large.
  And a small step is judged as a large one is: 1 mV on a silver electrode in 10 µM read 2.6 times too much charge in its first 10 µs, where only steps past a few mV were said.
- **Two warnings no longer speak out of turn.** A battery started at rest isn't said to start uncharged (`cold.sealed`): its charge is what its electrodes hold, the `c0` it was given. And `grid.front` names the moment it judged, and no longer says which way a reading is off.

- **A length edited alone says what it left behind** (`definition.left-behind`). A port's `window`, a light's `from` and `to`, a cross-section and a region's profile are written in the device's x, and an edit moves only what it names: a MOS capacitor made
  2 µm long kept its channel at 1 µm. Every result says so, with the numbers to give, until an edit names the place. (2.8.0 refused some of these edits, and drew others unsaid.)
- **A battery that loses its charge to an edit says so** (`live.afresh`). A particle charged to 60%, then given a reference electrode, was solved again from the 10% it was made with, unsaid: no state can be carried to a new port.
- **An ion that a membrane's `species` doesn't name says that it crosses freely** (`definition.unnamed`), as at a junction, beside one the page did name. `describe()` lists what crosses a face.
- **A wafer diode with no grid is told how far off its current is.** With its whole depletion layer inside one cell, a current 79 times too small was called right. And 'may be off by about 6%' no longer stands beside a current 3 to 40 times off: it's 'may be well off' where the grid can't be judged.
- **`advance.behind` no longer blames the computer.** Just after a start or a jump a run is behind for a moment and catches up, and the fix says to let it go on: following the old one, a page could crawl for good.
- **A misspelt species in a reaction, or a misspelt material, is refused with the names the device has.** The old advice, to give its μ under `fixed`, built another cell. And `describe()` no longer stops on a zero charge given against a reference electrode (`zeroCharge: { E, vs }`).

**Faster, and shorter**

- **A curve's points no longer wait for the grid to be judged.** It's done when `r.warnings` is first read, so a sweep read for its currents is 13 to 19% faster. One that reads the warnings at every point takes up to 30% longer than it did, since there's more to judge.
- **llms.txt and the templates are rewritten around what pages got wrong.** 34 pages were written from the last draft alone, and 12 had a sentence, a label or a number added by hand that the page's own simulation contradicted.
  The guide now has a section on teaching (ask before you tell, read every sentence off the result, try each control at both ends), a last template that asks and then plays, charts that fit a phone, a line under the figure for what's solved, assumed, by hand and left out,
  and −n·F·E° for a couple of n electrons, where it said −F·E°. Its pn junction, swept, is in docs/templates-semiconductors.md.
- **A template for a photodiode** (docs/templates-semiconductors.md), whose contacts take one carrier each. Two pages lit the pn template as it stood, with contacts that take both, and lost
  a third of their photocurrent there without a word.

## 2.8.0 (2026-12-14)

Fewer pages that say "no answer", silent errors that now speak, and warnings written for the person reading the page. If you use a battery's
voltage table, `until` in a frame loop, or a square wave, update.

**What may look different on a page that works**

- **Every `message` and `reason` is reworded.** They told a page's reader to write `dev.regrid(warning.regrid)`; they now say, in plain words, what
  on the screen can't be trusted and by how much, ending in their code, `(grid.error)`. What the page's author can do is in a new field, **`fix`**,
  and docs/codes.md lists it by code. All of these are prose and may be reworded again; `code` and the named fields are stable, and a number
  a `fix` works out is one of them (`regrid`, `offset`, `maxStep`, …).
- **`check(r).ok` is false for a steady state the device would leave** (a new item, `stability`): an axon held at a current it fires at, a folded
  curve's middle leg. `stability: false` leaves the item out. It's also false where a terminal's charge is off by over twice `tol`: a plate's, 560 times
  too large, used to pass.
- **Small errors are notes, and false alarms are fewer.** The grid's two rules of thumb, `grid.debye` and `grid.drift`, now ask the grid's own error
  estimate first.

**Wrong, and silent**

- **A slider hears that its grid is too coarse.** Only a page's first solve was judged by the grid's own estimate (`grid.error`), so a page that opened well and was
  dragged to a slider's end showed a wrong number in silence: a junction's supply, 56% too large. Every `solve` is judged now. It costs about half a
  millisecond, and a curve of 100 points takes 12 to 31% longer.
- **A battery holds exactly the lithium its current brought.** At a corner of its `ocv` table each time step stored a little more or less than had
  passed, up to 6·10⁻⁴ of the sites, and one battery in a hundred stopped partway. The same for Frumkin's isotherm near g = −4 and a sharp `redlich-kister`.
- **A battery at rest is on its own curve.** Above a steep drop of its `ocv`, where the reaction is very slow, the open-circuit voltage could be 0.26 V off (with
  a warning), and behind a large resistance a very fast reaction left it up to 0.7 V off, with none.
- **A cutoff stops a run however the run is called.** With `until`, a frame that ended within 26 µV of its level forgot which side it came from, and
  the loop charged past it. Under `promise: false` the last rows of its record could come out of order, and a cutoff close to a battery's limit could be looked for
  for minutes.
- **A frame stopped by its budget could report a current that wasn't flowing,** under `promise: false`: that of a time step it had just turned back, 15 A/m²
  where 11 was given. Its voltages and its state were right.
- **`R` named alone changes the load and keeps the source.** The source moved instead, to hold the current as it was, so a page's load slider did nothing.
- **A film behind a high barrier no longer keeps the level it started at.** Two films joined through some 50 RT or more, one fed only by a very slow
  reaction, came back as steady with that film where the cold start put it, up to 0.6 V off. `solve()` now solves for it and says how
  long the device would take to get there (`solve.slow`), or refuses.
- **A limiting current that creeps past its limit says so** (`grid.depleted`). In a salt with nothing else to carry the current, cells a tenth of
  the layer let 11% too much through, and a sweep never said it. The warning sizes it and gives the grid that mends it.
- **An impedance says where its grid is too coarse, and by how much.** A blocking cell at 0 V read its capacitance up to 500 times too large on the
  default grid: the layer holds nothing at rest, so nothing warned.
- **One beam through two materials was absorbed twice** as the documentation had it written. It is now one light,
  `light: { blue: { flux: 1e-3, alpha: { AlGaAs: 2e7, GaAs: 1e6 } } }`, absorbed along its path; the old spelling asks whether you meant one beam.
- **`live`: `set()` of one control put another back** to an older value, after a frame had moved it. And a pulse that ended where a call did left
  the lamp on in the next.
- **`live`: an edit on a paused run cleared its warnings,** and a change refused among others taken with it never reached `onresult`: it has a call of its own
  now. Given a Worker itself, `live` no longer falls silent after `define()`.
- **`particles()` drew a Hodgkin–Huxley membrane as open water.** Ions now cross at the channels' own rates.
- **`SHE` in a bath is a hydrogen electrode at the bath's own pH:** off 1 M H⁺ it warns, and gives the `offset` that reads SHE. `RHE` is the same electrode by
  its own name.
- Also named now: a contact's barrier with the wrong sign or from the wrong band (`definition.barrier`), an adsorbate's `mu0` on the wrong scale, silicon's
  sunlight on another semiconductor, and a double layer denser than a solution can be.

**Refused, and answered now**

- **`solve()` finds its way where it said "couldn't find a steady state here":** a semiconductor in water with no supply, a cell at open circuit, a diode at
  a held current or behind a resistance, a floating base with traps, ferri/ferrocyanide under `diffuse`, a voltage clamp past +80 mV, three vapours. One
  page met 611 refusals over its sliders' 253 settings; now none.
  A setting with no answer is refused later than before, typically in 0.7 s on a page's device and 3 at worst, where it took up to 0.5.
- **A light whose product has nowhere to go is told at once,** `steady.filling`: "the light 'sun' keeps making holes, and nothing in the device takes them
  back". And a current past a limiting one is named, with the current that can be held, in devices with slow parts too.
- **A probe can sit on the face between two regions,** and an axon cut into regions takes a kick. Where the two sides differ, `record.face` says what each has.
- **A square wave of 1 ms no longer stops at 10 ms,** and a fast wave with a far `to` no longer takes seconds to start.
- **Runs start** from a rest that can't be found, at a nearly empty battery, and beside a charged membrane.
- **Frames that each bring their own waveform keep up.** A memristor's page reached 10 ms of its time in 60 frames, and now 1.9 s: frames cost about what
  one call does. Ramps frame after frame under the promise no longer slow to a stop.
- **A battery run past full or empty in a live page** says which limit it met and can be let go or turned round; it blamed the clock, and the run was over.
  A cell stepped late in a run goes on too.
- **A square wave no longer stops a run played in frames** where one of its jumps falls within the clock's rounding of a frame's end.
- **A transistor's gate can be stepped by volts,** any large step of a voltage being taken in parts where it was refused (`advance.jump`), and its mobility changed
  past pinch-off. **A spectrum at open circuit** answers below 1 Hz for a diode or a solar cell.
- **Runs come to rest quickly:** a membrane between double layers takes 180 steps where it took 36,000.
- **A hardware slider under `live` answers sooner,** by up to two thirds in a neutral electrolyte.
- **Light works under Fermi–Dirac** and every other statistics model.

**New**

- **A page that can't keep up says so,** `advance.behind`: after ten frames in a row stopped by `budgetMs`, `statusLine` shows "This computer can't keep up",
  and the author's `fix` says how much of the device's time a frame does reach.
- **`dissipation(r)` answers while a device moves:** what each layer and reaction burns, what each store takes up (`stored`), and the same in joules since
  the run began (`run`). A source switched onto a capacitor loses half its work, and the book says so. See [while it moves](docs/checking.md#while-it-moves).
- **`stability()` can say `stable` behind a resistor** and at a held current, by counting what the drive lets grow at every frequency, and `contour: true`
  decides the squid axon's rest.
- **`statusLine(r)`** (driftlet/kit) is the line of text a page owes its reader: why there's no answer, or what can't be trusted, `''` where nothing is wrong.
- **`lineChart` takes `bands` and `lines`** (a layer, a threshold), and one curve alone shows its `label`.
- **Every point of `branch()` has `I`.** A beam says where its photons went, `r.light[name].absorbed` and `transmitted`.

**The documentation**

- **Each page is read whole in one call:** the long ones are split (docs/device.md and docs/templates.md are maps now), and llms.txt is a fifth shorter.
- **Six templates:** a light-emitting diode, an ion-exchange membrane, a lit semiconductor in water, an electrochromic film, a nerve kicked twice, an axon with a
  stretch numbed.
- **The templates' constants are measured, with their source, or say what they were chosen to show.** If you copied the electrode, the lamp or the battery particle, or
  device.md's squid axon (it fired by itself), take them again. Silicon recombines at traps, so a diode shows its ideality of 2.
- **The demo pages say what they show,** every sentence read against its simulation. The Daniell cell has real beakers, and the double layer its compact layer.

## 2.7.0 (2026-12-13)

Light you can turn like a voltage, runs that stop when something happens, and a battery bug fixed: with a voltage table of your own,
update. Nothing that worked needs changing.

- **Light is a control of the call,** beside `V`, `I` and `R`: `dev.solve({ from, light: 0.5 })` is the definition's light at half,
  `light: { sun: 0.1 }` one source by name, and in `advance` any waveform a voltage takes: a flash, chopped light, a lamp switched off. A
  state holds its light as it does its voltages, every verb reads it, and `r.light[name].multiple` says it. A light slider
  (`live.set({ light })`) is then a warm solve on the same device, as a voltage's is, where it was an edit, a compile and a carry. An edit of
  the flux works as it did, and at light 1 nothing has changed. New template: a lamp switched off, the photovoltage decaying at its
  lifetime's slope (templates.md).
- **A run stops when something happens.** `dev.advance({ from, I: { right: -10 }, by: 7200, until: { V: { right: { below: 3 } } } })`
  discharges to 3 V and ends there, on the moment: a terminal's `V` or its `current`, a limit (`below`, `above`) or a level to reach from
  either side, several at once. `r.stopped` says which and when, or is `null`. The state is one to go on from, so charge, hold and
  discharge are three calls. A page that advanced in short slices and looked after each could miss a cutoff by tens of mV, or
  run past it to where the cell can't go and be refused; the cutoff is now V to a hundredth of what `rtol` asks, and what lies past it
  isn't met (device.md, "Stopping when something happens").
- **A battery on a sloping voltage table no longer stalls.** Reading a filling from its level, Newton could hop between two
  points for ever and give back the wrong one: at one level in some 3000, up to 0.12 of the sites off on a table like a layered
  oxide's, and 0.87 on a Redlich–Kister host. Runs met it as "steps stopped working", or a crawl. It's been so since
  2.0.0. Each level now gives its own filling, and a charge that failed ten minutes in takes a tenth of a second.
- **A chain of calls isn't refused for errors too small to see.** Each call of a frame loop keeps its promise (`rtol`), and what
  each leaves adds up; past three times the scale the next call refused, 16 µV off on half a volt. It now returns, with the size in the
  warning `advance.accuracy` (a `note` where no plot would show it). A call whose own steps can't keep the promise refuses as it did.
- **Hydrogen's `cRef` in kit.md's example** was 1 and is 1000: the gas dissolved to a thousandth of what it does. llms.txt says what to add
  to an electrode past its limiting current, where the excess makes hydrogen.

## 2.6.0 (2026-12-13; not on npm: 2.7.0 has it all)

When there is no answer, the page now says why in words a learner has. Nothing that worked needs changing, but a page that matches the
words of a `reason` should match its `code`.

- **A refusal reads as a sentence for the page's reader.** Where a call can't answer, `r.reason` was the solver's own account, up to
  300 words of it. It now says what the device can't do, or what driftlet couldn't find, where, and what to write to change that: "No
  steady state found for 200 A/m² at 'right': as the current grows from 0, the Li+ and X at the left end of region 'cell' run out at
  about 156 A/m². Hold less, such as I: { right: 140 }, or use advance to watch it run out." All it said before is in the new
  `r.detail`, and `r.code` is a stable name for the kind (`'limit.depleted'`, `'solve.not-found'`, …).
  `live`'s `info` has both beside `info.reason`.
- **A cause is named only where it is known.** Past an electrode's limiting current `advance` could blame the grid's edge cell, or a fold of
  the I–V curve, for a reactant that had run out; past Sand's time it named the salt with `promise: false` and gave Newton's iterations
  without it. Both now name what ran out, checked against the steady current that runs out of it too. Where nothing is known but that the
  solver failed, the reason says an answer wasn't found, not that there is none.
- **A steady current's limit is found more closely** where a solve has ions held back by a membrane or a slow exchange: the reason names the
  current the second, finer ramp reached, not the first's.
- **No more grid cells of 10⁵² m.** Past the voltage an analytic double layer can hold on any grid, the refusal says that, instead of a
  length; and where the region's `hmax` caps the cell it asks for, it names both options.
- **`live(def, { worker: true })` works where a page refuses Workers**: the device runs on the page's thread instead of failing, and
  `info.worker` is false. A Worker the page passes itself still fails as it did.
- **Documentation**, from three pages that agents wrote from it without running them: a template for a battery's electrolyte at a
  current, its cell edited while it runs; how to disconnect a terminal (kit.md); the solar template's `curve(patch)` takes any edit; reactions edited by
  their place, `'bulkReactions/0/kf/Si'`; and the sunlight's absorption table (data.md).

## 2.5.0 (2026-12-12)

Warnings a learner can read, and thickness sliders that keep a device's layers as they are. Nothing that worked needs changing, but a
page that matches the words of a warning's `message` should match its `code`.

- **A warning reads as a sentence for the page's reader.** `r.warnings[k].message` was written for a solver's author, up to 206 words
  of it. It now says what on the page may be wrong, with a size and a unit, and what to write to change that: "The grid is too
  coarse at the left end of region 'cell': the left contact's current reads about 4.6% too small. Use
  dev.regrid(warning.regrid), or hmin: 1.8e-11, ratio: 1.2 in that region." Everything a message said is in the new
  `detail`. Every `code` and field is where it was.
- **`note: true` marks a warning with nothing in it for a reader**: a frame that spent its `budgetMs`, a carry's restart, an error
  smaller than a plot shows, a layer whose effect `grid.error` has already sized. Leave those off the page,
  `r.warnings.filter((w) => !w.note).map((w) => w.message)`, as the starters and llms.txt now do: an animation no longer
  flashes a warning on every frame. `check(r)` lists them and stays `ok` beside them.
- **Grid advice that works when you follow it.** Where regions have grids of their own, `grid.error` said to divide each
  `hmin` and `hmax` and left out `ratio`, and on some cells no amount of that brought the error down. A junction inside a region
  is cut by `hmax`, not `hmin`. And where a solution is crowded far past what one can hold, no finer grid helps: the warnings now say to mend that first.
- **An edit that moves both a charge and an ion total says two things**, `carry.charge` and `carry.amount`, not one inside the other.
  `carry.charge` still carries `amounts`.
- **A longer region grows where it is neutral.** The depletion, accumulation and double layers beside its faces keep their width: they are as wide as their charge and the
  voltage across them make them, whatever lies past. A MOS capacitor's bulk made 10% longer with its contact open used to be 0.14 V off and stall at the next step; it now stays within 0.2 mV of
  where it was. A perovskite's ion layers no longer stretch with its film.
- **A region made longer or shorter past a port's window leaves the window's contents in it**, and a porous electrode keeps its charge and its ions, whichever terminals are held.
- **A cell with no terminal at a voltage**, one end at a current and the other behind a series resistance, could stall at its first step, or say its voltage diverged, from any start where both ends are
  blocking plates, as a MOS capacitor's are, and now and then elsewhere. Kirchhoff's law now sets the cell's level outright: V = V_s + I·R at every step. Its edits carry, too.
- **A width put back in the same edit that opens a valve between two chambers, or switches a reaction on**, gives each total what a cold start has.
- **A thickness slider is a little quicker**: a move of `perovskiteCell()`'s takes about a tenth less time.

## 2.4.0 (2026-12-12)

A state carried onto an edited or regridded device (`carry`, `regrid`, `edit`, and every `live().edit`) now starts from the
right place. Several of these were wrong with `ok: true`, so a page with a thickness slider, or one that edits a device
held at a current, should update.

- **A thickness slider read the wrong current.** Lengthening a region kept the number of its sealed ions and traps, but its fixed
  charge, written as a density, came with the length, and the difference was a net charge nobody had put there.
  `perovskiteCell()` made 5% thicker and solved from the last state read its short-circuit current as 42 A/m² for 221, and 5% thinner
  its best power as 3 W/m² for 201, with nothing said. **A longer region now holds more of the same material**: its sealed ions, traps
  and fixed charge keep their concentrations, and a sealed cell's totals are those a cold start of the new
  device would have, however often the slider goes out and back. A page that relied on a longer region diluting its ions will read
  differently: that's the one change of meaning here.

- **An edit in the middle of a transient moves no ion.** What can't change in no time is the amount in each place; φ, the levels
  and a driven terminal's voltage can. At open circuit, raising the ε of a perovskite, or a dipole at its
  face, used to move slow vacancies across the film at once. An edit now carries alike at a held voltage, at a held current and behind a
  resistance, and 2.2.1's fault there, ions gained or lost (`carry.amount`), is mended.

- **An E° slider written as an ion's `mu0` beside a bath** rescaled the ions (Fe³⁺ at an electrode went from 5 to 0.74 mM for 50 mV) and
  showed a second of drift that isn't there. It now reads as the same edit written in the reaction: the voltage jumps, the
  concentrations stay. So does a bath read by another electrode, or written out as its links.

- **A temperature slider on a solution beside its bath** (T and the materials for it, in one edit) could rescale its ions, K⁺ from 10 mM to 1.6, and which side of a Donnan
  face it favoured depended on which way round the device was written. Every concentration now stays. A solution with
  activity coefficients can be carried across a temperature too, where it was refused.

- **A membrane whose capacitance is edited keeps its charge at open circuit**: doubled, V_m halves and the leaks bring it back over milliseconds, where it used to stay put. So
  does an axon's, with the anions its membrane blocks, at rest or in the middle of a spike.

- **Strictly neutral water (ε = 0)** showed the old φ, and at a held current the old voltage, for one frame after an edit of a diffusivity, a bath or a length. It shows the new one.

- **An ion adsorbed on an electrode keeps its coverage through an edit** of its energy, as everything stored does. It used to jump at once (6.9% to 12.6% for 10 kJ/mol), however slowly it is
  exchanged, and at open circuit take the voltage with it.

- **Far fewer refusals.** Of 5146 cases (a device from the docs or at random, at rest, at a held current or behind a resistance, and one edit), 2.3.0 carried the state and
  stepped on from it in 4705, this version in 5056. Fourteen that went on before don't now: a MOS capacitor's bulk lengthened while its contact is open or behind a
  resistance, where 2.3.0 went on from a voltage 1.7 V off, and a few cells behind a resistance. `live()` then keeps the frame it has, and says why. A cell at
  open circuit no longer starts volts or kilovolts from its answer after a regrid.

- **`live()` keeps a transient it can't carry**: the last frame and its device stay, with `info.failed` and the reason, where it used
  to solve afresh without a word, the clock back at 0. At rest it still solves afresh, and now does so where a carry says it missed
  an amount.

- A neutral species (a dissolved gas, an exciton) keeps its amount through an edit even where a bath feeds it. `carry.charge` no longer says a cold start would neutralize
  a background edited beside sealed ions: its `c0` has to balance the new charge.

- A length slider that changes the number of grid cells costs 1.2 to 2 times what it did.

- **A double layer thinner than its cell is now sized, not just flagged.** A supercapacitor (1 mm of 0.1 M NaCl between two
  plates, the default grid) reads its charge 27% high, and `check(r).ok` was `true`: a grid twice as fine agrees with it to 0.05%,
  both blind to the layer. The estimate now solves such a cell again, on a mesh of its own, so `grid.error` says "about 27% too
  large" and `check(r)` fails. The same goes for an electrode's current through an unresolved layer: on random devices the worst reading is
  said to within a tenth of its error on 189 of 195, where it was 43 ([how](docs/numerics.md#grid-error), [how
  well](docs/reliability.md#accurate-in-space)).
- **What you may see differently in `grid.error`**: it speaks beside `grid.debye` where it has a number; it warns of a
  blocking contact's charge; and where a layer lies inside a cell its `regrid` gives that region the `hmin` the layer
  needs, rather than cutting every cell. A cold solve that warns `solve.unbounded` could lose its estimate, and doesn't now.
- About a millisecond more on a cold solve with such a layer (4 at most on the devices tried), and nothing on one without.

- **A galvanic cell solves at open circuit from a cold start.** `Zn | ZnSO₄ ⋮ CuSO₄ | Cu`, sulfate alone crossing, refused
  `solve({ I: { right: 0 } })` at almost any concentration ("Newton stalled …"), and refused a cold `advance` too. The far side of the separator had nothing to start its φ from
  but the ion that crosses, which wasn't read. It is now: 1.1015 V, and Nernst's voltage to 1 µV for zinc, copper and silver in
  any pairing from 1 mM to 1 M. (A cold `advance` from uncharged double layers at both metals still refuses: start it from a solve.)

- **`describe(def)` says what several electrons in one step do to a Tafel plot.** Butler–Volmer passes an equation's n
  electrons together, so water splitting written as its four-electron equation climbs a decade of current every 30 mV at the default
  `alpha`, where oxygen is measured near 120, and nothing said so. Each such reaction's line now gives its two slopes, and one left
  at the default is warned of, with the `alpha` that gives a measured slope. llms.txt says it too, along with what a contact that
  passes both carriers does to an LED (99% of its current recombines there) and how to set Fermi–Dirac statistics.

- **A `fixedCharge` typed in mol/m³ is said.** It is C/m³ where everything beside it is mol/m³, so a membrane's `-100` for 100 mM was
  96,485 times too small: it solved, with a Donnan potential of −0.0003 mV for −22.6 and no warning. `describe()` and `check()` now say so and what to write, and llms.txt gives the unit.

- **A nerve warmed without its gates is said**: T edited alone left Hodgkin and Huxley's rates at 6.3 °C, and a spike at 25 °C five times too long. The warning gives the temperature
  the gates are for, and the edit.

- **`live()`: two edits in one tick that only hold together** (a bath's two ions, a T and its materials) are tried together where one alone is refused; and a `set()` to the
  drive a transient already has no longer ends it when an edit comes in the same tick.

- **A closed beaker's refusal says what to write.** A neutral solution with no contact has nothing to measure φ from, and an AI asked
  for a titration met four refusals before one that worked. One end that reads an ion the beaker holds,
  `ohmic({ carriers: ['Na+'], V: 0 })`, settles it and passes nothing; the message and llms.txt now say so.

## 2.3.0 (2026-12-12)

- **A cold solve says when its grid makes a reading wrong**: warning `grid.error`, where a current, a
  voltage, a supply or a reaction's total is off by over 1%, with which way, about how much, and a
  `regrid` to pass to `dev.regrid`. Every law holds on any grid, so a coarse one could be 5% off with nothing
  said: `perovskiteCell()` without its grid read its current 4.9% low. The estimate comes from the
  answer itself, with no finer solve ([how](docs/numerics.md#grid-error), [how well](docs/reliability.md#accurate-in-space)). Steady
  states only, and 1 to 2 ms a cold solve.

- **`check(r).gridErrors`: each reading's grid error, signed**, in the result's own shape and units, so
  it can be carried through a subtraction: a photoconductor's two currents can each be right to a few parts in a
  million and its gain 4% off ([example](docs/checking.md#how-far-off-the-grid-is)). `check()`'s grid item now fails
  where the estimate is over twice `tol` and the finer solve couldn't see it, as with a `c0` that peaks between two nodes.

- **A double layer charging on a coarse grid is warned of** (`grid.debye`). A 1 mm salt cell on the default grid
  read its charge 15% high at 0.3 of its charging time and 50% high at 1, with no warning until it was 144%
  high: a wide first cell dilutes the layer below what the check called a layer. `check(r)` of a transient now fails where one cell
  holds the whole layer. At a blocking wall at rest the warning also carries `pressureRatio`, the wall's charge against what its ions' pressure
  can support.

- **A front still inside the first cell is warned of** (`grid.front`), at a contact or a reacting face in a transient. Just after
  a concentration step the profile is thinner than any cell: at 0.1 ms, a 1 mm cell on the default grid read its
  current 47% low, with nothing said. The warning goes once the front is a few cells deep, as the error does.

- **Fixed: a constant current through an electrode cell was refused** at the end of its run, "algebraically inconsistent
  … a carried Gauss residual that drifted", where the electrode started at its zero of charge beside a strong electrolyte (1 M on
  1 µm cells, and not on finer ones). The residual was the salt's own rounding, held to the double layer's far smaller
  floor.

- **Docs**: [Grid error](docs/numerics.md#grid-error), why every book can balance on a wrong answer.

## 2.2.1 (2026-12-12)

Fixes wrong answers that 2.0.0 to 2.2.0 gave without a useful warning. If a page edits, regrids or
carries a device with traps, update it; if one held at a current (open circuit included), update it and
read its warnings.

- **Carrying a state multiplied a device's traps.** `carry`, and so `live().edit` and a solve from a
  regridded state, gave each grid box of a species that doesn't move (a `trap()`'s states, a fixed
  ion, a dopant or a redox site that is a species) its whole region's amount. On docs/kit.md's trap
  diode, raising the doping by 0.01% with `live().edit` read 4.34 A/m² for 1.04, regridding read
  31, and each further edit compounded it. Each box now takes the amount that lay where it does. A
  trap slider is faster too: a carry on 150 nodes took about 140 ms and takes 27.

- **A cell carried at a held current can gain or lose ions, and now says so.** At open circuit, say, the
  carry counts the box beside the driven contact twice, and an edit changes what that box holds:
  lowering an ion's μ° by 5 kJ/mol on a film of 20 cells made 19% more of it, and a solve from the
  carried state keeps that. This isn't mended yet, but every
  total the device conserves is now compared across the carry, and one that moved is named, with its
  before and after, in a warning: `carry.amount`, or `amounts` on `carry.charge`. `live()` passes it on
  after an edit. Solve the edited device afresh, from no state, or hold the terminal at its voltage
  across the edit. `check(r)` on such a state failed sound cells (its grid item said "refine", its order item
  "please report the device"), from its own carry's extra ions; it now says it can't judge them.

- **Two smaller faults in a carry.** An adsorbate replaced by another species on the same sites kept its
  amount under the new name (it's refused now), and a change of T that also changed a `cRef` scaled the
  concentrations by the ratio.

- **`check(r)` failed correct devices with traps.** Its grid item compared one trap box on each grid;
  it now sums them by region, as its text does.

## 2.2.0 (2026-12-11)

- **`lineChart` and `terminalCurve` in `driftlet/plot`: the chart a page leads with.** The level
  diagrams came from the library, but the I–V curve, the voltammogram and the transient beside them
  were each page's own SVG, where a flipped sign or a missing unit goes unseen. `lineChart(series,
  opts)` draws y against x as an SVG string in the level diagrams' style and colours, light and
  dark: both axes titled (a chart without titles is refused), log axes ticked in decades, a legend,
  dashed series for a closed form, marked points. `terminalCurve(source, terminal, opts)` reads a
  sweep's, a branch's or a trace's curve with its titles saying which way the current runs ('current
  into right', or 'out of' with `out: true`) and in what unit (`current: 'mA/cm²'`; a geometry's
  totals in A), and refuses a failed point rather than skip it. The starters draw with them.

- **`compileInWorker` and `live({ worker: true })` run in an AI chat's canvas**: loaded from a CDN, the
  Worker imported driftlet with a static import, which the browser checks against `worker-src`, and
  Claude's artifact canvas allows only `blob:` there, so every call rejected. The Worker now starts as
  a classic `blob:` script that imports driftlet dynamically (checked against `script-src`, which
  allows the CDN), and `dist/worker-thread.js` loads its chunk dynamically too, since Firefox checks a
  dynamically imported module's static imports against `worker-src`. Checked under the canvas's
  policy, and in a sandboxed frame, in Chrome, Firefox and WebKitGTK; `npm run smoke` holds it in
  Chrome. A page on driftlet's own origin keeps its module Worker (a `script-src 'self'` page needs no
  `blob:`). Messages that arrive before the thread serves are held; a refused import, or a Worker the
  browser won't construct, rejects with a `CallError` naming `compile(def)` as the way on, and
  llms.txt shows the one-line fallback. In a canvas, pin `dist/`: `src/`'s modules import each other
  statically, which Firefox refuses there.

- **A `grade` value may be a number**, the same across the region, as docs/device.md said: a
  region's own `D`, `mu0` or `epsr` without a profile. It was refused as "must be a profile".

- **A verb refuses a second argument** (`solve`, `advance`, `impedance`, `stability`, `branch`, on a
  device or a Worker's, and `live`'s `set`, `edit`, `define` and `advance`), naming the one options object: `dev.solve({ from: r }, { V })` ignored the
  drive and returned the old state, `ok`, so a sweep written that way was flat without a word.

- **A diffusivity over 1 m²/s warns on every result** (`units.D`): a D typed in cm²/s solved
  cleanly, 10⁴ too fast. `describe(def)` also cautions where silicon doped to 10¹⁷ cm⁻³ or more
  still uses its tabulated, lightly doped mobility (resistivity there is about half the real, a
  twelfth at 10¹⁹), naming the region and `grade.species` for a doping-specific D.

- **The starters print `r.warnings`**, the charging starter's steps stop at 100 mV (its 0.2 and
  0.25 V put 240 and 1680 mol/L of Cl⁻ at the wall, states the library disowns), the pn and solar
  demos recombine by midgap SRH (the pn diode now shows depletion-layer recombination and reverse
  generation), the Daniell page says its sulfates conduct about three times too well (ion pairing;
  CuSO₄ measured against ideal in docs/experiments.md), and device.md gives an n-electron couple's
  Tafel slopes and k° in cm/s.

- **A grid too coarse for a strong field says so** (`grid.drift`): where cells long against kT/(qE)
  move a region's species by more than 1%, every result warns, naming the region (a Haynes–Shockley
  packet on 20 µm cells at 100 V/cm spread as 3.87 D, `ok`, without a word). And `check(r)`'s grid
  item floors a moving ledger's terms at that ledger's own largest, not the device's largest current:
  a lit photoconductor's recombination total moved 2.1% on a finer grid and passed, its gain 7% high.

- **A liquid junction from its first instant**: a cold `advance` of a strictly neutral cell between
  ion-reversible electrodes starts at the voltage its `c0` gives (0.1 M HCl | 0.1 M NaCl reads the
  junction's 31.2 mV at row 0, where it read the mixed rest state's 0), and the documented trace of
  1e-6 beside 0.1 M now runs, matching an independent Nernst–Planck solve to 6000 s. A refusal from a
  `c0` with a shape no longer offers the steady solve, which mixes a closed cell completely (an agent
  that followed it read 0 mV, `ok`, at every time). Such an electrode's current reads as all
  conduction, without `advance.split-unread`.

- **`describe(def)` reads a `c0` written as a profile** (`{ x, values }`), where it threw `xs is not
  iterable`.

- **Sourced one-sun illumination** with `solarPhotonFlux(Eg)` for AM1.5G photons above a gap and
  `siliconSunlight()` for five silicon absorption bands fitted from 10 nm to 1 mm.
  `SILICON_SUNLIGHT_POWER` gives the irradiance of those bands for power budgets.
  The solar template and demo use the banded light.

- **A sweep in a Worker, worked through**: llms.txt's solar template ends with the I–V curve as a
  light slider moves, edited in one Worker (edit, carry, release), the same code tested on
  `compile(def)`; docs/kit.md has a section on `driftlet/worker`; docs/device.md's solve table says
  `from: undefined` is refused. First-time agents from three model families each named the
  missing example as their costliest gap.

## 2.1.0 (2026-12-10)

- **The CDN pins load a bundle**: `driftlet@2.1.0/dist/index.js` (and `kit.js`, `plot.js`,
  `worker.js`) share one bundle, a few files where `src/` is about ninety; `src/` still works, the
  same code unbundled. Take every entry from one place (not jsDelivr's `+esm`, which bundles each
  entry alone). The README, llms.txt and the starter pages pin `dist/`.
- **Aqueous standard potentials follow temperature** from 0 to 50 °C, including Ag/AgCl references.
  This changes off-25 °C equilibrium and electrode voltages. Use `waterMu0(T)` and
  `agAgCl(T).fixed` for fixed participants. Kit aqueous data carry `mu0T: T`, so the
  temperature warning applies to stale custom data.
- **llms.txt fits one read again** (43 KB, about 19.5k tokens; it had grown to 27k, past an agent's
  25k-token read, which cut its last quarter): the live page comes first, then the rules that keep a
  page right (now with what a solve costs and when to move it to a Worker, a failed `advance`'s
  readable trace, and where a concentration lives for `edit`), then the reference and the templates.
  The MOS capacitor, the silver cell, the cyclic voltammogram (with the iR a deep layer adds at fast
  scans), the battery particle and the membrane moved to docs/templates.md, tests and all.
- **A level diagram takes its page's colour scheme**, not the system's: on a dark-mode machine a plain
  page stays white, and its diagram's ink had turned white with it, so the labels vanished (llms.txt's
  own live page showed it). A page that declares dark (`color-scheme: dark`, or `data-theme="dark"`)
  gets the dark palette; a browser without CSS `light-dark()` keeps the system's, as before. The docs'
  figures, shown as images, follow the system with their paper as well as their ink (2.0.1's showed
  white ink on light paper in GitHub's dark mode). `npm run smoke` checks all three.
- **A result from another copy of driftlet** (two bundles on a page, or a bundle beside `/src/`) is
  refused as that, naming the fix, where it was refused as a copy the user had made.
- **llms.txt says what to do with slider moves that arrive mid-sweep**: one more sweep at the latest value,
  not one per move, and a sweep over hardware as an `edit` in the Worker that holds the device. The
  solar-cell starter page now sweeps in a Worker, as llms.txt's own rule asks.
- **A refusal names the path the definition wrote** in two cases where it didn't: a bad graded species'
  table read `regions[0].grade.e-.D`, without `.species`, and a light source or port whose name holds
  `$&` or `$1` came out garbled (`light.light[0].rate`).
- **An open-circuit transient no longer hangs**: an electrode cell edited to a new bath and advanced
  100 µs at `I: 0` ran for minutes and refused ("step budget exhausted", steps of 0.6 ns), chasing an
  error estimate on the bath's current, which is zero by Kirchhoff. Where every terminal but one holds
  its current (or is a source behind R), that one now reads minus their sum, exactly, with their
  error: the call takes 353 steps and about a second, and a 1 s run no longer warns
  `advance.current-resolution` about the zero current. And a rerun that couldn't fit in
  `numerics.maxAttempts` is refused before it runs, saying what it would take, not after the budget.
- **The guide for agents is linked as plain text** (https://marklundeberg.com/driftlet/llms.txt) from
  the README and the demos page, and listed in the sitemap; a CITATION.cff gives GitHub's "Cite this
  repository".

## 2.0.1 (2026-12-09)

- **`live({ worker: true })` and `compileInWorker` work from a CDN in Firefox, and in a sandboxed
  frame**: from jsDelivr, Firefox failed every call (it reports a cross-origin Worker only later, so
  the fallback never ran), and in an `<iframe sandbox="allow-scripts">`, where an AI chat's preview
  renders a page, so did Chrome (it starts no module Worker from a `blob:` URL in an opaque origin).
  The page's origin now decides how the Worker starts. Checked in Chrome by `npm run smoke` and by
  hand in Firefox 162; Safari not checked. A Worker refused anyway names the likely cause (a
  Content-Security-Policy's `worker-src`) and the way round it.
- **llms.txt's live page** says a failed move in `onresult` itself (`info.failed`), so a page that keeps
  only `onresult` still shows why.
- **Faster steady solves**: a warm sweep takes 0.81–0.88 of 2.0.0's time, with the same answers (the
  solver's inner loops, and Deuflhard's damping test left unmeasured where the step's own correction
  needed no refining; docs/numerics.md).

## 2.0.0 (2026-12-07)

**driftlet 2 is a new API over a new solver.** A device is plain data, `compile(def)` makes it
immutable, and a state is a value: each call starts from the state you pass it (`from`) and returns
a result holding the next. Underneath is one model. Every device compiles into stores (what holds
a species, a charge or a coverage, read from its μ̄) and channels (what passes between them, each a
law in its own affinity), and all five verbs (`solve`, `advance`, `impedance`, `stability`,
`branch`) read that one model, so a law can't mean one thing in a steady state and another in a
transient. The rule is *converge or say why*: a call that can't answer returns `ok: false` with its
reason, reading what a failed result lacks throws that reason, and an answer a verb can't vouch for
carries a warning, `{ code, message, where }`, in the definition's own names. At equilibrium, on a
mesh `compile` admits, the discrete device carries no current and answers as a passive, reciprocal
network to rounding, not to the grid's error ([what's exact](docs/numerics.md#whats-exact-and-what-isnt);
test/equilibrium-claim.test.js). [Moving from 1.x](docs/migration.md) maps every 1.x spelling; each
change below points at its section.

**What breaks.** A 1.x script fails on first use, and each retired spelling names its 2.0 form. A
few answers move with no error at all (the last item): read that one even if your script runs.

- **Definitions** ([change 1](docs/migration.md#1-a-definition-is-plain-data-named-regions-no-build),
  [the definition](docs/migration.md#the-definition)): plain data with named regions, in place of
  the kit's `build()`, `layer()` and `combine()`; `T` required; faces keyed `'A|B'`; ports keyed by
  name, each with `window: [x0, x1]` in device x; `phi: 'neutral'` is `'uncharged'`, and a
  capacitive φ law is `capacitance: { C, zeroCharge }`; a waveform is a call's control, never in a
  contact; the kit's contacts take options objects (`ohmic({ V })`, `bath(c, { reference, V })`).
- **Calls** ([change 2](docs/migration.md#2-compiledef-and-a-state-you-pass-from),
  [the calls](docs/migration.md#the-calls)): `compile(def)` for `new Device(def)`; `set()` became
  three things, a control of the call (`V`, `I`, `R` by terminal name), `dev.regrid(grid)` and
  `dev.edit(patch)`, with `newDev.carry(state)` moving a state onto the new device; a `solve()`
  without `from` starts cold.
- **Results** ([change 3](docs/migration.md#3-a-current-is-into-the-device-ok-is-the-test-a-failed-result-throws-when-read),
  [readouts](docs/migration.md#readouts)): one sign rule, a terminal's current into the device (1.x's
  `sol.current` was the right contact's toward +x); `r.ok` and `r.reason` for `converged`; faces,
  ports and electrodes read by name; warnings as records.
- **Transients** ([change 4](docs/migration.md#4-advance-takes-one-options-object-a-waveform-is-a-control-a-trace-is-asked-for),
  [options](docs/migration.md#options)): `advance({ from, by })` or `{ from, to }` (1.x's
  `advance(tEnd)` was absolute), `step(dt)` folded into it, nothing recorded unless `record` asks,
  and `rtol` relative, promised at the time a call returns, where 1.x's `tol` held each step in
  thermal units.
- **The kit** ([the kit](docs/migration.md#the-kit)): `check(r)`, `traces(r)`, `polarization(r, …)`
  and `live(def, { onresult })` take a result, which knows its device; `recorder`, `injector`,
  `photogeneration` and `recombination` became `record`, a port, `light` and `bulkReactions`.
- **Errors**: `DefinitionError` (compile's), `CallError` (a wrong call), `ResultError` (reading what
  a failed result lacks) and `KitError`, in place of `DeviceError` and `SolverError`.
- **Answers that move without an error** ([change 5](docs/migration.md#5-answers-that-move-without-an-error)):
  silicon's band data are Green's (1990), n_i 1.07e10 cm⁻³, so a silicon diode passes 2.56× 1.x's
  current at the same bias; stability's verdicts are `'stable'` and `'undecided'`; a cold `solve()`
  takes the definition's amounts, not the last state's; an insertion host's port voltage has the
  opposite sign to an OCV, and its diffusivity is (1 − x) times 1.x's at the same `D`. A state from
  1.x isn't read.

**New in 2.0.**

- **The model, held to its physics.** Every law is differentiated by dual numbers, and each compiled
  device can be probed at random states: each law's slopes, the second law channel by channel,
  Onsager's symmetry, both gauges ([consistent](docs/reliability.md#consistent-the-laws-and-the-drivers)).
- **`advance`'s promise**: each terminal current, stored amount and potential within `rtol` at the
  time the call returns, its carried error beside each current (measured on fifteen devices and a
  fuzzer, not proved); `promise: false` for per-step animation, `budgetMs` for a page's frames,
  record times landed on, and `retime()` for a fast pulse late on a long clock.
- **Carry by stated rules**: a closed amount kept in moles, a stretch open to a reservoir kept at its
  levels, a current-held terminal's and a floating conductor's charge kept, a new cross-section read
  per unit of section, a change of `T` at the same composition; what it would have to invent or
  destroy is refused by name ([regrid, edit and carry](docs/running.md#regrid-edit-and-carry)).
- **Readouts**: each terminal's stored `charge` and its `supply` by species; `r.amounts`, what the
  device conserves at its drive; `r.light`; impedance's `currents`, every terminal's per volt of the
  excited one (a transistor's g_m), and `profiles: true`, the response inside the device per volt;
  every stability mode's `profile` and its dual, `left`.
- **Physics 1.x didn't have**: Maxwell–Stefan transport of a concentrated mixture (a gas, or a liquid
  by its partial molar volumes, with its t⁰₊, κ and thermodynamic factor read out); light as a
  declared source with its own line in the second law's book; an inner Helmholtz plane with
  adsorbates; a zero charge against a couple with a solid (`zeroCharge: { E, vs }`, Ag | AgCl);
  saturating kinetics as a reversible two-state law (Haldane's), bounded both ways; an insertion
  host as neutral Li⁰ on a lattice, its exchange current vanishing at both ends; a contact's plate at
  its neutral end's alignment, `phi: { type: 'pinned', zeroCharge: 'neutral' }`.
- **Tools**: the kit's `dissipation(r)`, where a steady state's power goes, by mechanism and along x;
  `check(r)`'s power item, the second law's book; `driftlet/worker`, a device whose verbs run in a Web
  Worker, its states crossing both ways; TypeScript declarations held to real results by a test.

**What 1.x did that 2.0 refuses, by name.**

- Planned for 2.x, refused meanwhile ([the definition](docs/migration.md#the-definition)): a reaction
  across a Donnan face; a face between two conductors; interface SRH at a capacitive face; a bulk
  reaction's `kf` as a profile; a port's window of no width, and its `area` as a profile; one light
  through several materials (one source per material does it); custom statistics, a function; a
  two-state law beside an electrode's analytic diffuse layer or on a face's or a port's sites;
  `branch`'s `voltageBound`; `r.D`, each node's diffusivity.
- Dropped: statistics inside a face's analytic diffuse layer (Gouy–Chapman's isotherm is of ideal
  ions: resolve the layer on the grid); the unsolved device's layout, `dev.solution()` before a
  solve; stability's and branch's internals (`kBar`, `debug`, `solutions`).
- Refused because 1.x's answer was wrong there: a material's data at another `T` (1.x warned; 300 K
  silicon at 350 K had n_i² 2.67× low); a `'bulk'` contact beside a charged species it doesn't hold,
  at ε > 0, whose end did work it didn't book (Re Y < 0 at 1e9 rad/s); 1.x's one-sided `vmax`/`K`,
  which ran backward at 1.9e10 times its `vmax`. Refused for the law's own premise: a grid whose
  cell at an analytic diffuse layer's edge is narrower than the layer's exclusion (1.x took any
  grid). And now said rather than defaulted: a metal's face without a `phi`, a
  metal region beside a semiconductor (its e⁻ `'blocked'`), a bath sealing a charged species beside
  ε > 0, 1.x's insertion statistics (named `inserted`).

## 1.x fixes after 1.26.0, never released

These were fixed on `master`, the 1.x line, after 1.26.0, and came to 2.0's branch in a merge; no
1.x release carries them, and 2.0.0 doesn't contain them as written, since its code is new. Kept
as the record of what was found. Where 2.0 meets the same case: its gates read a membrane's drop
less its dipole (src/features.js), and its time steps after a jump start from the state just after
it (src/advance.js); it has no giant steps and no stuck-reaction check of 1.x's kind, and those two
devices weren't rerun on it. The Fe³⁺/Fe²⁺ peak below was later traced further: the continuum fold
is −87.33 A/m² at −1.1322 V, by a collocation solve sharing no code with driftlet (−87.7 was the
hmin-only series, which stalls near −87.8).

- A face's gates now follow the drop across the face's layer, φ_right − φ_left less its
  `dipole` (−D/C at a capacitive face), instead of the bare φ difference. Between two materials
  that difference is a Galvani potential, bookkeeping: one device described two ways (one side's
  μ° raised by zFδ, the dipole set to −δ) held the same charge on its membrane and opened its K⁺
  gate to 0.54, 0.17 or 0.80, its current differing 450×. Behaviour changes only where a gated face
  has a nonzero dipole; `interfaces[f].V` is reported as before (test/gate-gauge.test.js). Found by
  a design review (Fable 5.2) for 2.0's faces, 29 Nov.
- `step(dt, { method: 'bdf2' })` after a jump at a step's start (a `set()` of a drive, or a
  waveform's edge) now reads the second step's current as the rate alone. BDF2 differenced
  through each terminal's displacement and charge from before the jump, and spread
  ω²/(1+ω) of the jump's charge over the second step: a resistor read 1.713e6 A/m² where σΔV/L
  = 2.231e6, and a gate port over a dielectric −8.9e3 A/m² where nothing flows. The first step's
  history entry is now the state just after the jump (a step of 1e-9 of its dt, solved when a
  BDF2 step first needs it; backward Euler where it doesn't converge). The charge passed, and
  Kirchhoff, are as they were. Not cured: a transient much faster than the steps (a pn diode's
  junction, charging in a nanosecond, under 1 µs steps) still has its charge read into the
  second step (docs/device.md, step()). Found by a cold review (Fable 5.2) of 2.0's time steps, 28 Nov; the fix and its test
  (test/bdf2-jump.test.js) by a separate Claude Opus 5.5 session.
- The steady solve's check for a reaction left off equilibrium where a participant can't move
  (`stuckReactions()`, and the solution's warning) now takes a port to act on a species only at
  the nodes laws.js's `portNodes` gives, where it counted every node of the port's window. An
  immobile Y 1.6 RT off a frozen Y = Z, at a fringe node of an equilibrium port's window (in its
  boxes, outside the nodes whose level it holds), converged with Y at 5 where the steady state has
  1, and no warning; the same node 30 nm outside the window warned ("out of equilibrium by up to
  41.6 mV"). Both now warn. Found by a research pass over the record of 1.18–1.25's faults (Claude
  Opus 5.5) and built and run by its cold review (Claude Fable 5.2), 28 Nov; the fix, from Fable's
  candidate, and its test (test/latent.test.js) by a separate Claude Opus 5.5 session.
- The giant steps' renormalisation of a closed stretch's amount now skips a stretch only when
  every region it spans is a metal (laws.js's `allMetal`, now exported, the rule its islands have
  used since 1.19), where it read the first region alone. A closed e⁻ stretch over metal |
  semiconductor | semiconductor, gated, failed cold with the metal listed first, the refusal
  blaming `bulkReactions[0]` ("out of equilibrium by 119 mV"), and converged mirrored. Both now
  converge to the same state (the semiconductor's e⁻ 2.000604307e-4 mol/m², the metal's sheet
  −6.043072e-8). Found and credited as the entry above; skipping any stretch with a metal in it,
  the other candidate, makes both orientations fail.
- **A correction to 1.26.0's notes and docs.** The Fe³⁺/Fe²⁺ cell they quote, whose current
  peaks at −108.12 A/m², is the number of a grid that leaves the cell's double layer unresolved,
  and driftlet warns of that on its solutions. Refined, the peak moves to −96.1, −90.6, −88.3 and
  −87.7 A/m² (hmin halved four times). `branch()`'s check against it still holds: the fold and the
  `solve()` sweep agree on the same grid, to 3 µV. But −108.12 isn't the cell's peak, and
  device.md now says so. Found by the physics audit of the test suite for 2.0 (Claude Fable 5.2
  and its helpers, 28 Nov).

## 1.26.0 (2026-11-28)

- **`device.branch(opts)`**: traces a steady state along one terminal's drive (V or I) by
  pseudo-arclength continuation, so it goes round folds where a `solve()` sweep would jump. Each
  point is marked by `stability()`, and the trace lists its folds and Hopf points (with ω), and a
  `'stability mismatch'` event wherever the marks change with no event to explain them. `end`
  says why it stopped, and the device is left where it started.
  - Checked against the Fe³⁺/Fe²⁺ cell's current peak (fold at −108.1199 A/m², V −1.12216, to
    3 µV), Hodgkin–Huxley's Hopf onset (9.7286 µA/cm², ω 585.5 rad/s, against 9.7754 by HH's own
    equations; both sides checked by kicked runs), bistable membranes behind a series resistance
    against a reference built without `branch()`, and points re-solved by `solve()`.
  - Tried blind on held-out devices across seven rounds: midpoints between points re-solved and
    re-marked (about 3,000 a round, none skipped), HH conductances it wasn't tuned on, and
    semiconductor stacks under reverse current drive at targets decades apart.
  - Neon's (Gemini) idea and code, 26–27 Nov, in seven rounds of review by the maintainer and six
    cold reviews by Fable. The last two patches are the maintainer's: keeping a fold met on a
    trace's last step (on Fable's candidate), and not counting a located fold's own critical mode
    as growing. Known gaps are in ROADMAP.
- **The [bistable-electrode demo](https://marklundeberg.com/driftlet/demos/bistable.html)**: an
  electrode with a Frumkin S-curve behind a series resistance, its branch traced round both folds
  by `branch()`, each point marked stable or not, and a sweep down and back that jumps where the
  trace says it must.

This is the last 1.x release planned: work toward 2.0, free to break the API, goes on in a branch.

## 1.25.0 (2026-11-26)

- **`device.stability()`**: is the steady state just solved one the device would stay in? It
  linearises the time-dependent equations about the state, under the device's own drives, and
  finds the modes that decay slowest or grow, each with an error bar. It works by shift-invert
  Arnoldi on −Jv = λMv, with conserved amounts taken out first. Its verdicts are `'unstable'`,
  `'neutral within resolution'`, `'no growing mode found'` (within a window it states) and
  `'undecided'` (with the reason); it never says a bare "stable".
  - Checked against Hodgkin–Huxley's Hopf onset (9.7–9.8 µA/cm², against 9.7754 by HH's own
    equations), RC and blocked diffusion (exact to 1e-12), and the falling branch of a peaked
    Fe³⁺/Fe²⁺ cell (+150.65 /s, a kicked advance() agreeing to 0.1%).
  - Tried blind on about 4,000 random devices from driftlet's generators, each `'unstable'`
    checked by a dense solve beside λ and a kicked step. Rounds 1–3 had false alarms and two kinds
    of missed growth; round 4 has neither, `'undecided'` on 1–2%.
  - New in BlockTridiagonal: transposed and conjugate-transposed solves.
  - Neon's (Gemini), 26 Nov, in four rounds of review by the maintainer and three by Fable (each
    from the code, cold).
- A transient's solution now warns where a sub-grid diffuse layer makes its edge cell unstable.
  The layer is stored in the strictly neutral edge node's box, and where it excludes ions over
  more than that half-cell (a charged face in a dilute solution, on cells of a nm or two), the box's
  storage turns negative in some direction. A time step short enough then follows a mode growing
  at around D/δ², which the layer model makes below its premise and the resolved layer doesn't have:
  4.5e9 /s in 32 mM KNO₃ beside Ag at 0.7 V on 1.5 nm cells. The warning counts those directions
  (the negative eigenvalues of the box's storage form, over the directions that keep the bulk
  neutral at the layer's charge). The count matched the growing modes measured at eight meshes of
  two random membrane devices and a binary cell. It gives the rate, and the edge cell that's wide
  enough (stable from 1.5e-8 m on one device, measured between 1.45e-8 and 1.6e-8). Steady states
  are unaffected, and their solutions say nothing. device.md and llms.txt no longer say the layer
  works "on any grid" without saying for what. Found by Fable's review of the stability() branch,
  with a helper's analysis of the mechanism.
- A gated face beside a strictly neutral region now says when its gates read a V the mesh sets.
  The face's charge sits in the cell beside it, which acts as a diffuse layer that wide, and the
  gates read the face's V across it. Finer cells make the drop larger. Space-clamped Hodgkin–Huxley
  under 0.05 A/m² was 0.037 mV off at hmin 20 nm and 0.39 mV at 2 nm, which moved its Hopf current by
  4.5%, with no warning until 1 nm. The solution now warns past 1% of RT/F, giving the drop (0.39 mV
  said, 0.386 mV measured), and suggests `diffuse: { epsr }`. The voltage-clamp template says which
  model it means. Found by Fable while reviewing the stability design.
- The cold start, where every new device begins and a transient's t = 0, now finds what holds each
  region's potential first and lays the rest out from there, outward, instead of sweeping left to
  right. The anchors are, in order: a responding region's neutrality, a held gate over a strictly
  neutral region, held contacts, held electrodes and insertion hosts, then blocking faces. Between
  two anchors the potential runs in proportion to resistance (∫dx/σ, or ∫dx/ε across an insulator).
  A device and its mirror image now start in mirrored states, and the start doesn't move with the
  gauge. Each case the left-first start got wrong is now a test (test/start.test.js; 8 of its 9
  fail on 1.24.0):
  - a two-host battery started 137 mV from both its held contacts;
  - a resistor at rest with c0 given for its carrier started 0.2 V off both contacts, at 17× the steps;
  - a reaction's neutral, level-held participant was passed over beside an electrode, 0.68 V off;
  - a metal whose only reaction was on its right face started at the running φ̂;
  - a divalent salt left of a gated region at 10.9 V failed cold;
  - round 17's mirrored face devices, a metal on the right with c0 given, failed cold.
  A cold steady solve also starts a one-sided diffuse layer at its Stern–Gouy–Chapman balance (a
  transient's t = 0 keeps it uncharged): a Pt | Fe³⁺/Fe²⁺ cell held at 0.9 V solves in 18
  iterations for 23 in 1.24.0, and for 380 with the new start alone. Against 1.24.0's solver, over
  the suite, stress and combos --n 8: of 43,162 steady solves that converge both ways, none moves by
  more than 8e-9 V, and none changes whether it converges. Newton iterations fall 11% (523k → 465k);
  stress's, 14%. The law sweep (978 devices through advance()) agrees as before. Transients from a
  cold start begin where the new start puts them, so their early times differ; settled ones agree
  to 4e-6 V. Neon's (Gemini), 25 Nov, in two rounds of the maintainer's review.
- Newton's islands round could sum a weakly held piece of a stretch whose balance rows another law
  (a conserved amount, a reaction's affinity) had already taken one of. That dropped an independent
  equation, and the round accepted a level gradient at equilibrium: a closed Fe³⁺/Fe²⁺ cell 2.6e-6 RT
  off, by an amount that changed with its cross-section. An island now sums only pieces whose
  balances are all still in place. Found by bench/combos' area property on the new cold start, and
  diagnosed and fixed by Sol (OpenAI Codex), 25 Nov.
- bench/combos' relax property allows the round-off of species currents that cancel at a terminal,
  as its order property does (a lit transistor at rest, ±2.25e5 A/m² of electrons and holes netting
  to 8e-10). And the homotopy remembers a current limit it met in either direction, where it had
  kept only the first. Neon's, 25 Nov.

## 1.24.0 (2026-11-25)

- bench/combos' `kirchhoff` allows, on a first step from a solved state between bulk baths, the
  offset that the start's Gauss residual at round-off makes in both the currents and the ledger
  (it reads as δq/dt: 3.0e-8 A/m² in an 86 ns step), checked against an independent measure of
  that residual and capped at round-off, so a real defect still fails. Three membrane cases at
  --n 40 failed on it; the cause and its numbers are Sol's (OpenAI Codex), 23 Nov.
- A steady solve skips its tightly damped retry (maxStep 3) where the failed Newton rounds show it
  would replay them: they stopped before their iteration limit, no update of theirs exceeded 3, and
  nothing Newton learns changed. The Debye–Hückel fixture past its range makes 470 such retries
  instead of 1,152, and refuses in 35 s instead of 37. All 42,398 steady-solve calls of the
  suite, combos --n 40 and stress come out bit for bit as before. Astra's (OpenAI Codex), 23 Nov.
- impedance() gets its storage Jacobian, the part that multiplies iω, from an assembly that
  writes steady and storage terms into separate accumulators. It no longer takes
  (X(1e-30) − X(∞))·1e-30, and it makes two assemblies where it made six. That difference loses
  a storage entry outright where the steady term beside it is over about 1e46 times larger. Such a
  case is an electrode port with adsorption at k0 = 1e42: its pseudocapacitance came out 0, and
  is now exact, so Z = R_ct(1 − i) at the corner frequency. On five cells compared array by
  array, the old and new Jacobians differ only by an ulp in the storage's diagonal. Elsewhere, Z from the tests, stress and combos --n 8 agrees with 1.23.0's within
  the larger relError of the two, in all 11,599 values. That one ulp can still move relError
  either way, by up to 1e7, where a factorised solve lands near GMRES's tol: see ROADMAP.
  Neon's (Gemini), 25 Nov.
- `solve({ budgetMs })`, a wall-time budget for a steady solve, as `advance()` has. Spent, the
  solve returns `converged: false` with `budgetSpent: true` and a warning saying how long it ran
  ("budget spent", not a refusal). It leaves the device as it was, so a later `solve()` starts
  from the same state. It always allows one full Newton round, and the polish after a converged
  round isn't cut short. Unset, nothing changes: Sol checked all 70,047 fingerprints of the suite,
  identical. The Debye–Hückel fixture past its range, 35 s to refuse, stops at a 200 ms budget
  after 221 ms. Sol's (OpenAI Codex), 25 Nov; the polish exception from the maintainer's review.
- Three faults the combination fuzzer found at --n 40, each a wrong state rather than a tight
  check. A cold start that balanced a sheet-charged face shifted a closed counter-ion's level over
  its whole stretch, so the neutral interior boxes were left 4.9e-5 of their ions off neutral
  (membrane 34): the shift now acts only in the boxes being projected. A regrid of a strictly
  neutral lattice alternated its amount and neutrality corrections, which undid each other to
  2.1e-9 even after 150 rounds (echem 29): they're now solved together. And a pin's linear solve
  that threw left its unit entry in a reused right-hand side, which moved a later steady solve's
  levels by 7e-9 RT (echem 36): it's cleared on the way out. combos --n 40 now passes in every
  family. Astra's (OpenAI Codex), 25 Nov.
- A steady solve that Newton can't make in one go now follows one path, from a state the solver
  has (the last solved state, or the device at equilibrium) to the one asked for, instead of
  climbing the ladder of continuations one drive at a time (the light, then a resistance, then a
  current's voltage march). One parameter carries every drive at once, and the path is followed
  by its length, so it can go round a point where that parameter turns back. No terminal's drive
  is changed on the way, so what solve() keeps fixed (amounts, a floating region's charge) holds
  along all of it. Under a current drive, where the I–V curve has a peak, it lands on the branch
  that rises from zero current, the stable one; past the peak it says no steady state passes the
  current. Where the path's answer still misses Kirchhoff, or the path fails, the ladder runs as
  before, and it's still what devices solved by giant time steps use. Against 1.23.0 plus the
  entries above, over the suite, stress and combos --n 8: of 43,818 steady solves that converge
  both ways, one moves by more than 1e-11 V, a cell passing 3e-19 A/m² whose terminal currents
  the path balances to 1e-16 of themselves where the ladder left 2e-7. Newton iterations fall
  from 910k to 582k and stress --check from 354 s to 279 s. Three refusals that took 36–45 s
  (Debye–Hückel past its range among them) take 0.2–1 s, and no solve's count of warnings
  changes. On seven variants of an iron cell with a peaked I–V, driven at up to 0.995 of each
  peak, the 35 solves land where the ladder does. bench/combos' order property now allows
  round-off of the species' currents where they cancel at a terminal (1e-12 of their sum, as the
  solve's own Kirchhoff check does): lit transistors at rest pass ±2e5 A/m² of electrons and holes
  that net to 1e-10 differently in each order. Neon's (Gemini), 25 Nov, in four rounds of the
  maintainer's review.
- docs/experiments.md, "Against experiment": driftlet held to classic measurements rather than
  analytic limits, each entry runnable and its printed numbers checked by the test suite. KCl's
  conductivity against NIST's primary standards (0.1 mol/kg at 25 °C: 1.483 S/m for 1.2825, the
  gap Debye–Hückel–Onsager's ion correlations, which the model leaves out); the squid axon's
  resting potential in nine solutions against Hodgkin and Katz (1949), within 1 mV in seven;
  and its conduction velocity against Hodgkin and Huxley (1952), 18.7 m/s where their own
  computation gave 18.8 and they measured 21.2.

## 1.23.0 (2026-11-23)

- set() of a held gate's capacitance, window or electrode area over a region with ε > 0 (or a gate
  added there) starts it from the charge it held (a new one's, none), and the first step passes the
  difference through its terminal, which records it, as a gate over strictly neutral boxes already
  did. It was read off the carried state at the new capacitance: the charge jumped with no terminal
  seeing it pass, and the first step drew the counter-charge through the other terminals, Kirchhoff
  broken by −31 A/m² of 31 in a thin-film transistor's first 22 ms step after its gate's C doubled.
- bench/combos: `kirchhoff`, a property that every step keeps Kirchhoff's law, in the terminals'
  currents and in the ledger of what each passes, after each producer of a start (a solve, a
  drive's step, a regrid, a capacitor's C doubled). It found the fault above on its first run.
  Proposed by Neon in its review of the suite's shape.
- A steady solve whose terminal currents miss Kirchhoff by more than round-off (1e-12 of what the
  terminals' species carry) takes one more steady step once it has converged, which puts them at
  round-off rather than at Newton's tolerance. A species that conducts ~1e13 times what flows
  turns a level known to 1e-11 thermal units into a visible current: an insertion host at rest
  beside a bath, with a cross-section of 42 m², read 0.31 A into its
  electron contact and nothing out of the bath, with a warning that the device might be at the
  wrong level (its levels were right to 2e-12 RT). Now it reads 1e-26 A/m². An OCV electrode at
  rest that read 1.2e-13 A/m², taken for round-off in the docs, now reads 3e-27. Found by
  bench/combos' `area` property at --n 40 (membrane case 17). Its floor, and the one at which
  Newton's islands round looks at Kirchhoff, are now 1e-18 A/m² of the larger end's area where
  currents are totals, as the warning's is: bare, a host at rest at 1e-6 m² was left at
  1e-13 A/m² and warned of (Neon's review).

## 1.22.0 (2026-11-22)

One owner of a strictly neutral node's charge, the design from Neon's third review: each node's
Gauss row is read from one assembly at the state (src/neutral.js), and every producer of a state a
step starts from (the carry's set(), the transient's cold start) brings it onto that row, so none
can disagree with what the step solves. Built after a property that catches the old faults:
bench/combos' neutralG, which with their fixes undone fails on Neon's R3 1.7, R2 3.1 and R3 1.5.
Changes what set() does with a gate's hardware over a strictly neutral region (below): the gates'
charges are now kept, where they were read off the state.

- set() of a gate's capacitance, window or electrode area over a strictly neutral region, or a gate
  added or taken away there, keeps the concentrations under it and each gate's charge (a new one's,
  none; a window's new part is new membrane, uncharged), and the potential under it jumps until
  each box is neutral again. The next step passes the charge between the gates and the held ones'
  sources as currents over the solution's RC time. Neon's R3 1.5 (a gate added beside another:
  Kirchhoff broken by 1.9e5 A/m², which 1.21 only warned of) now sums to 1e-9 of the currents, and
  a clamped axon's window widened (test/carry.test.js, 27b), which 1.21 charged in an instant
  with no current through the clamp, charges through the axoplasm and in 40 ms is the device built
  wide, to 1e-6.
- A regrid of a strictly neutral region brings each node onto its Gauss row, exactly: by its
  potential at the carried levels, solved together with every closed amount and every floating
  capacitor's charge in one Newton solve (src/neutral.js, solveNeutral), and each held capacitor's
  start charge (a gate's, a capacitive contact's) read off that state at its old drive. The carry
  held each node's old net charge instead: a capacitive face's D moved with the potential beside it,
  a held gate's start charge was 1e-6 to 5e-5 off what the regridded state holds (a current at the
  first step), and where its rounds ran out (4 of 20 neutral-family regrids), it stopped with an
  amount or a charge up to 1.4e-7 off. A sealed cell's face D regridded now lands on the fine grid's
  own history to 4e-9, where it stayed at the coarse grid's, 4.2e-3 from it.
- Neon's fourth review (Google's successor to Gemini 4 Argon, run by hand in Antigravity) read the
  owner and its producers: six flags there, all real, each now a test in test/neon4.test.js that
  fails on the code before.
  - A capacitive contact beside a strictly neutral end box is a capacitor like a gate: regridded,
    its start charge is read off the state (it was kept from before, and the first 1 ns step's
    currents summed to −1.8e4 A/m² of 1.2 A/m², unwarned); its C or zeroCharge changed, its plate
    keeps its charge and the box's potential jumps (φ held, a sealed cell's ions moved 1e-4 and it
    settled 50% off a fresh device's charge, unwarned). R4 1.1.
  - The groups of strictly neutral boxes that capacitors join (a port's window, a capacitive
    contact's box, a face) are built over every strictly neutral box: a gate whose window reached a
    capacitive face's box had none, so the carry kept no gate's charge beside it and no step checked
    its start (−4.9e4 A/m² from a gate added, unwarned). Each group's start is checked at every step,
    its plates' and faces' charges included. R4 1.2.
  - A gate's window narrowed keeps what its remaining boxes held (it kept the whole window's:
    −8.6e7 A/m²); a hardware change with a regrid in one set() keeps the group's start charges at
    what the new grid's ions balance (−4.1e4 A/m²); a floating gate beside a changed one is solved
    with the jump (89% of its voltage's move was left undone after the carry's 60 rounds). A
    capacitor behind a resistance keeps its charge through a set() as one driven by a current
    does, its voltage moving (a porous electrode behind R had its C doubled as if held, 1.7e-6 of
    its charge off at the start). R4 1.3.
  - Beside a capacitive face to a metal, a capacitor's change moves the face's charge with the
    potential, and the metal's sheet starts from its charge before the jump, as the gate's does: the
    first step passes what moved between them as currents, which their terminals' running charges
    record. It was shared out onto the gate's start, an impulse at the set() that kept Kirchhoff but
    that no terminal saw (0.0115 C/m² between a gate and its Pt). Neon's design, in its closing
    reply to the review.
  - A diffuse layer's edge box no longer takes its face's slope (its side, 0 or 1, was compared with
    'left' and 'right'): a gate taken away over it moved its potential 5 V. R4 1.4.
  - No switch at 1% of the screening between holding the potential and moving it: a trace open ion
    in closed supporting salt (H⁺ at 0.5%, Fe³⁺ at 1.1%) left the salt 1.2e-7 and 8.3e-8 off on a
    regrid, check() failing conservation; now exact. R4 1.5.
  - A transient's cold start starts its capacitors uncharged, `c0` kept, the potential at each box
    a port or a capacitive contact holds charge in where that leaves it neutral (a floating one's
    voltage following), and never puts the start back: a sealed cell between plates at 0 and 1 V
    kept φ = 0 at its right plate, its first 1 ns step's currents summed to −2e8 A/m², and its right
    plate's charge settled with the wrong sign, check() passing. A sheet-charged face beside diffuse
    layers has its counter-charge in its edge boxes at t = 0⁺, as one without does. R4 1.6.
- A floating gate's voltage is held to its charge through a set() to 1e-13 of that charge (it
  stopped at 1e-13 of a thermal volt's worth, 1e5 times a gate's).
- check()'s grid and order checks take their floor under a current from what the species carry
  outside metals. A metal's conductance counted toward it: a 1 cm Pt counter electrode set a 304 nA
  floor under a 1 µm electrode's 1.96 nA, so a 9.2% grid change passed at 6.0e-4, and the order
  check skipped its currents. Neon's fourth review, R4 2.1.
- polarization(…, { surface: 'equilibrium' }) holds the fastest step at equilibrium, by exchange
  rate, not the first listed: with Tafel (k0 1e-3) listed before Volmer (1e2) it held Tafel, θ_H
  stuck at ½, and read 1.2e5 times the solved current, unwarned. It refuses, naming the step, where
  a step held at equilibrium would pass more than a tenth of its exchange rate (Volmer and Tafel at
  equal k0 read 2.6 times the solved current, unwarned). And on a nearly full surface (a tethered
  couple 99.99% covered, swept to −0.5 V) it converges, where its Newton stalled on the rounding
  of its own gradient, the bare fraction kept exactly (it drifted to half at 1e-15): checked to
  1e-14 against Nernst down to a bare fraction of 1e-15. Neon's fourth review, R4 3.1 and 3.2.
- bench/combos: the property neutralG (every strictly neutral node on its Gauss row after the cold
  start, a solve, a drive's step, a regrid, a gate's C doubled and a gate added; each gated
  stretch's start charges against the state's; then a short step that mustn't say its start was
  off), and the neutral family's Donnan faces, baths and floating gates. Its start-charge reader
  sums each group's capacitors, plates included (it read only the gates' own groups, which missed
  R4 1.1 and 1.2).
- A stray copy of two cold-start helpers, pasted inside initFromComposition in 1.21.0, taken out
  (the module's own were the ones called).

## 1.21.0 (2026-11-21)

The faults found by Neon's third review (Google's successor to Gemini 4 Argon, run by hand in
Antigravity), which read our fixes of its second, the time stepper and the statistics: nine flags,
all real, each reproduced before it was fixed, with a test that fails on the old code. Several were
silent wrong answers on ordinary devices: an impedance off in a non-ideal or strictly neutral cell,
a spherical microelectrode's charge 50% off in time, a battery's voltage table accepted where it
folds. Also: a time step from a strictly neutral node off neutral now keeps every species and says
so, where it deleted the difference from one ion. Some OCV tables 1.20 accepted are now refused,
where they fold back. Regression tests are in test/neon3*.test.js.

- Neon's third review (21 Nov 2026) read our fixes of its second, designed the one owner of a
  strictly neutral node's charge (ROADMAP, "## Next" item 0, now its plan), and read the time
  stepper and the statistics. All nine of its flags were real. Regression tests are in
  test/neon3*.test.js.
  - impedance() read at a bath or pinned contact's end box keeps the cell's RC at any statistics
    and any ε (1.1). Round 2's fix, summing the box's passed ions after the contact reads its
    current, covered only ideal boxes with ε > 0: a Bikerman cell of 30 cm of 1 M KCl read Im Z 8%
    low at 10 MHz with no port at all, and a strictly neutral resistance read inductive at 1 GHz
    and 52% off at 10 GHz, relError 3e-11, unwarned. Both now match R/(1 + iωRC) to 1e-9.
  - check()'s grid item sums a port's reaction over the port's own boxes (1.2). Found by
    coordinate, a face's two nodes collided, and a port reaching the face read its neighbour's box:
    a 1 µm catalyst layer beside 1 mm of solution read 100× its turnover and FAILed a solution
    converged to 4e-13. And in a sphere or a cylinder, a face's D and reaction rates are compared
    as totals, as everything else there is (1.3): per area, a 10 µm particle's face set a floor
    that passed its outer double layer 4.9% off its refined value.
  - set() carries a surface's species together, in any listing order, with its bare sites taken
    from the odds (1.4). One at a time, two adsorbates on a near-full surface failed a pure regrid
    (and check()'s grid item) listed one way and passed the other; and a surface 1e-17 bare was
    refused as full, its bare fraction 1 − Σθ cancelled to zero.
  - A step from a gated strictly neutral stretch whose gates and ions disagree says so (1.5). A
    set() adding a gate beside another left the first's charge where it was under the potential the
    carry moved, and the first step broke Kirchhoff by 1.9e5 A/m², unwarned. The carry itself is
    the design piece: each port's charge kept through such a set(), the potential jumping at fixed
    concentrations.
  - A cold device behind a series resistance whose fallback cold start is refused returns
    converged: false, saying why, not a throw out of solve(); a refused fallback's steps are counted
    once; and a solve that ran out of steps while settling says so first (1.6).
  - A floating gate over a strictly neutral face keeps its charge through the face's start (1.7).
    The first step from cold moves the face's potential by its Donnan jump; the gate's voltage,
    left behind, read that as a charge its ions didn't balance: 1.6 MA/m² through the bath, the
    gate locked at 1.6e-3 C/m² for good, and an advance() from the start failed at t = 0.
  - The time stepper's charge error floor is each terminal's own (3.1). Taken from the largest area
    in the grid, a 1 µm spherical electrode in a 1 cm cell had a floor 1e8 times its own, and a
    100 µs ramp was taken in one step, its charge 50% off at tol 1e-3, unwarned.
  - An OCV table is checked for a fold at its exact minimum, every knot and both tails included
    (3.2). Sampled on a grid of 2.5e-4, a table with a fine knot near x = 0 folded back between
    samples and was accepted: evaluate() landed on the wrong branch, 19% off, and a solve at the
    table's own first knot converged 6.7% off it.

- A time step from a strictly neutral node off neutral keeps every species, and says so. The step's
  charge rows assumed it started neutral and deleted any net charge from the most abundant ion.
  Every way into that found so far was closed where it entered (Neon's 1.1, R2 3.1); now the rows
  carry it exactly, as current, past round-off (1e-12 of the ions' charge, where no gate is).
  Past 1e-8 the solution warns, naming the node. Neon's R2 3.1 device with its fix undone keeps
  its ions and fails its step, saying where, where it lost Q_dl/2F unwarned. (Neon's closing
  note: one owner for strictly neutral charge, ROADMAP "Next" 0.)

## 1.20.0 (2026-11-20)

The faults found by two rounds of outside review by Neon (Google's successor to Gemini 4 Argon, run
by hand in Antigravity) over the cold start, impedance, check() and set(). Each was reproduced and
settled before it was fixed, and every fix came with a test that failed first. Of its 26 flags, 22
were real, and the worst were silent wrong answers:
- an impedance read at a bath contact under a port's window came out inductive where it is
  capacitive;
- check()'s grid item passed errors of 6.6%, 14% and 12.5×;
- set({ grid }) mid-transient lost a double layer's counter-ions;
- the cold start lost a gated cell's ions at its first step.

bench/combos crosses fields now, with three families and three symmetry properties from a ninth
pass by OpenAI's GPT-6.2. Two more properties come from the reviews' identities (drivenZ, sealed),
and a family of strictly neutral gated cells. A gate held many volts from the solution under it is
a known limit (ROADMAP).

- set({ grid }) mid-transient keeps a strictly neutral region's ions. A capacitive face's
  counter-charge sits in the region's edge box, an amount per area, and the carry interpolated it
  as a density. Half went to the node beside the edge, which the next step held neutral, and the
  edge node, copied into half the volume, kept half. Pt | 1 µm of 100 mM NaCl | Pt lost
  2.6317e-7 mol/m² of both ions, Q_dl/2F to five digits, converged and unwarned. Each edge box's
  net charge is now carried as an amount (Neon's second review, R2 3.1).
- set({ grid }) carries a surface near full coverage: its odds over the bare sites are scaled, by
  the factor that keeps its amount exactly, where multiplying would pass the sites. A porous
  electrode's hydrogen at bare 1.4e-6 was refused as over its sites, so check()'s grid item
  couldn't solve the refined device. A surface that can't reach its amount is now refused, not
  left short (Neon's second review, R2 3.2).
- check() in a transient asks for the run again with a tighter tol as well as a finer grid.
- check()'s grid item compares the charges where a grid is coarsest as they are: each contact's D,
  a capacitive face's, a port's. The regions' charges were the only ones compared, and only where
  they passed a millionth of the gross ionic charge (max |q| × V). On 1 mm of 1 M KCl that gate
  was 0.26 C/m², over the electrode's 0.058, whose D came out 6.6% off the fine grid's. In a
  symmetric 1 µm cell the two walls' layers cancel in the net charge, and D was 14% off. Both
  passed grid. That gate is now a floor, 1e-9 of the gross taken as its integral (Neon's second
  review, R2 2.1).
- check()'s grid item compares what each port brings in, per species, and what each reaction turns
  over. A port feeding a fast A = B, on 8 cells, brought in 12.5× the fine grid's A, and check()
  said ok throughout (Neon's second review, R2 2.2).
- impedance() measured at a held port with nothing floating splits off the uniform shift as it does at
  a contact. It waited on a contact's cuts, so a port across a membrane from its bath read relError
  2.2e3 and "isn't resolved" at every frequency, where measured at the contact the same two-terminal
  Z read 2e-6 (Neon's second review, R2 1.3).
- impedance() read at a bath or pinned contact whose end box a port's window covers keeps the
  cell's displacement current. There, the box's ions' storage and their charge cancel in the
  current, and summed at the impedance's dt = 1e-30 they left one ULP of v·F·c on the
  concentration columns. Over 30 cm of 1 M KCl in 3 cm cells that was 3e-10 C/m² against a
  displacement of 6e-10: Im Z at 10 kHz came out 9× the RC cell's and inductive, and 104% off
  at 1 GHz, with relError 1e-13 and no warning. On a time step those terms now go in after the
  contact reads its current. (Neon's second review, R2 1.2. Read across a segment, with no port
  there, it was right; the error goes as (h/λ_D)² × 1e-16.)
- bench/combos `drivenZ`: a terminal's impedance is the same held at a voltage and driven by the
  current it passes there, either way round, and the basic family's silver nitrate cell may have
  two ports pumping its closed nitrate in and out. With Neon's R2 1.1 fix undone, 6 of 40 cases fail
  it (a pumped port's Re Z −417 Ω·m², held 0.001); nothing else in combos sees that fault. It
  held on all 930 of 1050 cases it could check (150 per family; the rest skipped: a series R, the only held terminal).
- A steady solve whose fallback cold start the definition refuses under the present drives says so
  and leaves the device as it was. That can happen with a gate floated after a held solve, over a
  strictly neutral region whose c0 the held gate balanced. Before, it threw that refusal ("its
  initial composition carries a net charge"), about a c0 the call never touched (bench/combos'
  neutral family). The solve still fails there, at an 8 V drop across a gate: ROADMAP.
- bench/combos `sealed`: a closed amount after a cold solve and after a cold first step is the
  ∫c0 its definition gave. A new family, `neutral`, has strictly neutral solutions sealed under
  held gates. On the code before Neon's 1.1 fix, the property reads Neon's −5.21e-3 of the Na⁺.
- bench/combos crosses fields: three families from Astra's ninth pass (a mixed ionic–electronic
  film under light, doped Si against an electrolyte, a gated film whose dopant has two valence
  states on shared sites), and three properties from Sol's (gauge: every voltage shifted by a
  constant; scale: lengths stretched with D and ε to match; mirror: the device reflected).
  Gauge and scale held on all 240 devices tried. Mirror found the three devices below.
- A device solves cold the same written either way round (round 9's mirror property, from Codex's
  sweep of bench/combos: three devices solved one way and were refused as their mirror images).
  The block factorisation runs from the left, and a closed, strictly neutral compartment at the left
  end has its φ held by nothing but the face beyond it: a pivot column cancelled to round-off (pivot
  ratio 3e-40 where the other way round has 7e-4), Newton's first update was 1e29 thermal units, and
  two reacting solutions with their bath on the right were refused. Where the factorisation from the
  left loses a column like that, it's done from the right too, and kept where that loses nothing.
  And a carrier fed at both contacts started at the left one's level, so an illuminated GaAs | InGaAs
  junction with its Schottky contact on the left started the GaAs's electrons 59 thermal units from
  their own ohmic contact, and was refused (13.1156 A/m² written the other way); it now starts at the
  level of the contact whose end is plain bulk ('bulk'), where only one is.
- A lattice nearly full, its grid refined, keeps its amount within its sites: set() restored each
  species' amount by multiplying its concentrations, which at a node near capacity asked for more
  than the sites hold, so a gated film's dopant refined from 12 to 24 cells was refused as over
  capacity (4.2302 asked of 4.2289 sites) where a fresh solve on the finer grid holds 4.2112. There,
  a species' odds of a site are scaled instead. (Astra's ninth pass, from new bench/combos families
  crossing fields.)
- A sealed cell with a held gate on a strictly neutral solution keeps its ions through its first
  time step. At a face between two such solutions the start sets the face's t = 0⁺ equilibrium
  (ions shared between its two nodes), balancing the ions alone: under a gate a node's neutrality
  includes the gate's charge, so a gated node gave its counter-ions to the ungated node beside it,
  and the first step, holding that node neutral, dropped them from its Na⁺ balance: 5.2e-3 of the
  ions, 0.0603 C/m² onto the gate, with no warning (check() alone failed it). The gates now count,
  and every node starts neutral with them. (Neon's first review, 1.1.)
- A steady solve no longer stops a catalytic face that turns a solution species into a held
  product through a surface species. A group of species reaching one contact, reacting only among
  themselves, is held at that contact's levels when its reactions balance there; the check left
  out the reactions among surface species alone, and the surface's terms in the others, so A = S,
  S = F with F held 25 kJ/mol below A solved to no flux, A flat at its bath's level, and no warning,
  while a transient settled at 9.78e-3 mol/(m²·s). It now asks whether some coverages balance every
  reaction at once. (Neon's first review, 2.1.)
- The cold start no longer depends on which way round a cell is written, or the order its ports
  are listed in, in four more ways (Neon's first review, 1.3 and 1.5): a held electrode in a
  solution counts before a floating one listed first (at 5 V the floating one's 0 V had the
  solve refused, where the other order solved in one iteration); a held electrode in a second
  solution moves the first, which nothing set, with it (refused at 10 V, its mirror image solving
  in 7); a floating gated contact sets no level; and a gate over part of a strictly neutral
  solution sets the whole region's start, not only the part after it. Also: a hole-only layer
  with 20 V across it starts at finite densities (the start's neutrality search took its clamped
  exponents for a fixed charge's floor, and started at c = ∞), and a pinned contact whose own
  density is beyond a double's range is refused, saying so, where the solve failed on a singular
  block (1.2); and a face's t = 0⁺ split is found in logs, where a partition beyond e^709 gave NaN
  and left the face unequilibrated (1.4).
- `check()` sees more (Neon's first review, 4.2–4.4). Its grid item compares what every species
  brings in at the contacts, the charged ones too, not only the currents: where those cancel
  (ambipolar flow, open circuit, a symmetric cell) nothing it compared moved, and a lit n⁺-Si slab
  between two contacts at 0 V, its collected holes 5% off, passed, as did a salt reacting at its
  contacts on 4 cells, 38× off. A species a reaction turns over is compared as it is, not against
  1e-3 of what it could carry (a reactant's flux 12.7% off read as 4.7e-3). And a solution of
  neutral species alone, copied before a set(), is known as stale by its concentrations (φ, which
  the test compared, is undefined there). Its balance item counts a ledger as moving where a
  moving one shows its reaction's rate is real (a solution species fed by nothing, its face
  reaction balanced in the surface's ledger at 1e-10 of its scale, was set aside as round-off
  beside an ok; Neon's reply on 4.1), and a neutral species' flux floor is its own.
- Three more from Neon's first review. A closed trace beside an abundant species keeps its amount
  where the abundant one's starting profile dips at its region's left end: the stretches' starting
  amounts, which order the conserved basis, read a profile there alone, and a trace's amount came
  out 2.7% off with no warning, or the solve failed (2.4). A law of several species on one lattice
  beside diffuse layers has room for each layer each species reaches: on 1–3 cells it threw "needs
  104 entries, its workspace holds 100" (2.2). And the block factorisation tries the other way
  round where a column is lost to plain round-off (1e-17 to 1e-15 of its terms), not only below
  1e-18: written with its closed compartment first, a membrane cell's solves were quiet at a
  backward error of 0.24, and it took 112 factorisations for the 104 written the other way (3.1).
- `impedance()` at a terminal driven by a current beside another driving the same ion (two ports
  pumping K⁺ in and out at ±1 A/m²) is its held impedance. Such a law's change is the two
  terminals' together, so a time step reads it by the flux, but impedance() cleared that terminal's
  flux reading as if it had been read by the change: Re Z = −19.3 Ω·m² at 1 mHz against the held
  port's 0.0036, relError 5e-13, no warning, and read at a contact, Z moved 9% with the ports'
  order. (Neon's second review, 1.1.)
- `advance()` with a `budgetMs` always makes at least one attempt. A budget spent before the first
  (a small one, or a call whose own setup outran it) returned with nothing done, so an animation
  calling it once a frame stayed at t = 0, `done` false each frame and no warning.
- A fourth starter page, [demos/charging-starter.html](https://marklundeberg.com/driftlet/demos/charging-starter.html):
  a double layer charging after a voltage step, in time, against the RC time λL/D̄ of Bazant, Thornton
  and Ajdari, with the slower charging and salt uptake of a large step. The demo index now names what
  driftlet is (drift–diffusion and Poisson–Nernst–Planck), and the README links the changelog. (From
  a blind test: asked for time-dependent ion transport in JavaScript, ChatGPT reached for a general ODE
  integrator first, and read the version from an old pinned README.)

## 1.19.0 (2026-11-20)

Two more starter pages, a fix for `live()` in a Web Worker, and the faults found by five more
outside reading passes by OpenAI's GPT-6.2, each pointer settled by a helper before it was fixed:
the steady solve and Newton, impedance and the readouts, the kit, statistics, the plots, and then
the time stepper and the steady solve again with their old briefs word for word. Many were silent
wrong answers, and the worst was a slow CV after a rest that read its charge 52% high. A new harness,
[bench/combos](https://github.com/markblundeberg/driftlet/blob/v1.26.0/bench/combos/README.md), builds random devices whose features combine and checks
properties that compare two routes to one answer; it runs in CI and found five more. Some
`solve()` options and definitions 1.18 accepted and ignored are now refused by name. Regression
tests are in test/round4*–round8*.test.js and test/combos.test.js.

- A reacting group at one contact is held flat only where its affinity there is round-off of its
  terms, not anywhere below 1e-9 RT. Held flat, every box reacted with no flux between them: Y = Z held
  5e-10 RT apart at kf 1e10 reacted 16× what the contact passed, sent Y out through a blocked end, and
  passed `check()`. Resolved, the total now matches the continuum's kf·d₀·ℓ·tanh(L/ℓ) to 6e-5. (Round
  8: Astra re-read the steady solve with round 4's brief, and helpers settled each pointer.)
- Opposed currents through one closed pool solve steady: two electrode ports cycling Fe²⁺/Fe³⁺ at
  ±1 mA/m² had been refused at zero steps as "charging" the Fe³⁺; they now match a long transient to
  1e-12 V. A real net feed is still refused, and the message names the other terminals.
- A steady solve keeps each node's immobile inventory through all its stages: a cold retry followed by
  a held solve had re-captured it from the layout (Q 5 → 1, converged, unwarned).
- Slow processes a steady solve leaves where it began are warned of in more places, as the docs
  promised: any reaction off equilibrium in a part of the device no contact, port, flow or fixed
  reservoir reaches (a slow cycle U ⇌ V ⇌ W ⇌ U; a closed pool beside another at equilibrium); rate-link
  contacts pushing both ways, by their summed rates; a face permeability whose levels stay apart where
  nothing passes; a gate behind a huge R away from its source. Where the steady system is solved
  directly, a contact's intake is read from its link's own law, so two very slow exchange contacts no
  longer certify any uniform level.
- On a nearly full lattice, coupled spectators are put back to their amounts in either species order
  (the renormaliser ends with a joint Newton; one order had left Q 7e-5 high). The docs state the
  1e-12 net-feed allowance.
- A steady solve's stages roll back through the one rollback (the whole solver state), not by hand
  through the levels alone: a stage that failed after finite steps had left its capacitors' charges
  behind, and the next stage stored against them (a floating plate's Fe³⁺ + Q/F off by up to 0.58%,
  0.16 mV, unwarned). Five hand-written save sites are gone.
- A Newton call whose islands round fails returns its earlier solution only through the checks every
  converged return passes: that path had skipped the rate-held check and, forced, brought back the
  myelinated axon's false root (+0.42 V) as converged. A refusal in the round's own assembly fails the
  call instead of escaping the solve. `impedance()` rolls the device back when a readout of its steady
  state throws (the readouts had sat outside its restore).
- The floating march claims a limiting current only where the current stopped nearing its target;
  where it was still nearing it at ±20 V, the warning says so and where its pace would pass it (an
  ohmic resistor driven at 100 V's current had been refused as past "a limiting current"). The
  warning's range is the currents actually passed (a peak between the extremes had read "0 to 0"),
  and a start that passes the target exactly is taken.
- Newton's residual check also reads the rows the bordered solve holds (conserved amounts, affinities,
  circuit rows), each against its own response (nothing caught so far: the largest over the suite and
  `bench/combos` is 1e-11 thermal units). A ramp whose stride underflows ends, and giant steps stay
  finite near overflow.
- **A terminal's charge on a flow-through path is in the time steps' error control.** A slow cyclic
  voltammogram after a rest read its charge 52% high at the first vertex, and its cycle's net charge
  with the wrong sign; a resistor's voltage ramp read 0.75 C/m² for 0.5; a backward-Euler current ramp
  read 26% high. The step pair and the later steps (against a predictor, as for the potentials) now
  check every terminal's passed charge, where only floating current-driven terminals' had been
  checked (round 3's fix of the 50% ramp, which reached only that case). The CV now reads 0.07% off at
  the default tolerance. It costs steps where a charge passes through without being stored (that CV:
  152 steps, was 15; Haynes–Shockley weak +6% factorisations, the bench re-baselined), and the docs
  now say which charges are exact (stored ones) and which a quadrature held to the tolerance.
  (Round 7: Sol re-read the time integrator, and found this.)
- The first-step jump exemption counts a try only when its step shrank, and leaves out a stiff gate's
  error: a Hodgkin–Huxley clamp's first step after an edge to −120 mV had been taken at 88× the
  tolerance, m 0.442 where 0.271 is exact (a Na⁺ tail current ~4× high for 40 µs), and repeated
  budgeted calls with one `dt0` could accept a step at 7e5× it.
- A solution read a few ulps past a current's edge reports the current the state passed (it had read
  the drive's value after the edge: 501 of 2800 frames of a square wave stepped by half periods).
- The running terminal charge is summed compensated, so a small current after a large passed charge
  still adds up; a long step after one below 1e-12 of it no longer breaks the next call ("non-finite
  update"); late clocks: a step that can't move the clock isn't taken, two trace rows no longer land
  at one time, a pulse inside a fixed step at 1e9 s is warned of, a 1e16 s period's left limit reads
  right, and `step()` refuses a t + dt past the largest time.
- `impedance()` rolls the device back when its steady solve throws (a user's statistics model, say),
  as it already did when that solve failed or the linear solve threw: left half-solved, a pending step
  response came out different (the next `advance()` took 106 steps where a twin that never called took
  233). The steady settle after a regrid is guarded the same way (no fault was shown there: the next
  call re-settled). Found by `bench/combos`, a new harness that combines features at random and
  compares two routes to one answer (see its README).
- `set()` across a new cross-section keeps a capacitive port's charge per area of electrode, node by
  node, through the solver's own sum. It had been one ratio of areas over every window node, which
  counted an end node a `'bulk'` or pinned contact holds and assumed a uniform σ: the charge carried
  1.9% off, the first 1 ns step read +5.59e5 A/m² where −1.08e-2 is right, and the gap stayed in the
  running charge. A floating port's voltage now holds its charge on the final carried state (it
  jumped 43 mV on the first step).
- `set()` that resizes or reshapes a region keeps its concentrations, as its contract says: the amount
  scales node by node, and a diffuse layer keeps its excess per area. One volume ratio for both had
  moved a 10%-longer 1 mM KCl film's bulk by 6.0e-3, and a polarised bar given a flared cross-section
  by 2.2e-2.
- `set()` that turns a metal region into a non-metal (or back) starts it from its `c0`, as its solution
  says: the metal's sheet charge had been put on its new ions (K⁺ 100.10, Cl⁻ 99.90 at the edge).
  (These three from an inventory of the quantities computed in more than one place; ROADMAP, "2.0".)
- Gate fractions stay in [0, 1] under BDF2: its extrapolated start for a gate is held to that range.
  Fixed steps of 0.1 ms on a +50 → −100 mV clamp took m to −0.027, where the exact relaxation is at
  7.7e-4; the accuracy is otherwise unchanged. (Round 7: Sol re-read the time integrator, and helpers
  settled each pointer.)
- The conservation ledger no longer counts a capacitive contact's charging as the ions it takes in: a
  plate passing K⁺ at 1 A/m² showed 21× the intake, and `check()` failed a good run.
- Two `set()`s of a drive with no step between no longer leave a floating plate at the voltage of the
  first, which never acted (0.05 V and 0.01 C/m² that never passed).
- Reading a solution no longer moves a held terminal's voltage to the far side of an edge, and a
  rebuild that releases a terminal at an edge floats it from where the state was solved.
- A failed `step()` puts back the whole state, its "floating region doesn't balance" warning and the
  sources' time with it (it had its own restore, which missed both); an `advance()` that takes no
  step (`maxSteps: 0`) leaves the time steps' memory and step size as they were.
- `advance()` checks its arguments before solving a pending regrid, so a refused call leaves the
  device as it was; `step()` and `advance()` refuse a `method` other than `'bdf2'` or `'be'`
  (`{ method: 'rk4' }` ran backward Euler, silently).
- Time steps keep a trap's per-node total (any still species that only turn into each other) to
  round-off. Under light, the capture rates' round-off buried each state's storage once steps passed
  X/(εR), and the total floated: a lit trap's totals drifted 3.5e-7 by 1e6 s, and a lit thin-film
  transistor stepped on from its steady state drifted 38% by 1e10 s, its current −2.3e-3 → −116 A/m²,
  unwarned. Each step now keeps the sum by its change in place of one balance, as steady solves
  already did. (Found by `bench/combos`'s semiconductor family.)
- `alloy()` with a `bow` no longer writes a grade that `new Device` refuses (`grade.e-.mu0.x … strictly
  increasing`) when a fraction knot sits within round-off of the layer's end.
- A steady solve no longer converges where a species fed only through rates (a port's channels, a
  contact's conductance) is out of balance: a myelinated axon's Na⁺ had converged cold at +0.42 V and
  2e10 mol/m³, sealed in by shut h gates, 35 thermal units from where its channels balance (every row
  solved to 1e-23 of its largest term; Kirchhoff off by 6e-8 of K⁺'s current). Newton refuses such a
  state, saying how far off it is, and the solve goes on to the axon's rest, −8.2 mV.
- The cold start balances φ̂ against an electrode on the right in any region where nothing on the left
  has set it, moving the regions before it with it: behind a bath or a blocking metal, whether a solve
  converged had depended on the gauge (two solutions in a row behind a bath failed once every voltage
  was moved by 2 V). And a floating porous electrode no longer sets its solution's φ̂ from its own unset
  0 V where another electrode has set it (a Fe³⁺/Fe²⁺ port at I = 0 beside zinc failed from a start
  1.55 V off).
- A floating electrode's double layer is left out of a conservation law its terminal passes none of:
  the total iron, in such a port's circuit row, had carried its charge at weight NaN, and every steady
  solve failed from rest.
- Behind a series resistance, the steady solve's held stage starts from the layout at the held
  voltage: a closed Cu | Zn cell with Stern layers at its open circuit behind 1e-6 to 1e-2 Ω·m² had
  failed, where the same cell without R solved. (These four from `bench/combos`'s membrane and
  electrochemistry families: cold solves of 600 electrochemical devices went from 585 to 599.)
- Level and band diagrams, from an outside read of the plotting code (Astra, a sixth pass): tick
  labels carry the decimals their step needs (four significant digits drew "10990" at 10985 nm on a
  zoomed axis); `traces()` says whether its lines are electron energies and `levelChart` titles its axis
  from that (`levelChart(traces(sol, { energy: true }))` called eV "voltage (V)"); a standard redox
  level on an energy-up chart is labelled E°, as drawn (it said V°, the opposite sign); traces are
  copies, so editing one in place no longer edits the solution; `levelChart` fits its range to what it
  draws, the lines at a zoom's edges included (a line could leave the frame, and edited traces drew an
  empty plot); a metal-only device's level is E_F even beside an unused semiconductor in the library.
  Ranges one ulp wide or holding ±∞ no longer hang the page, and `levelChart` refuses a `range` or `xlim`
  that isn't finite and increasing. A level lying on another of its weight (E_Fp on E_Fn at equilibrium)
  is drawn dashed over it, so both colours show; one half-reaction at two `fixed` μ draws as two levels,
  labelled with the μ.
- `check()` knows which state of which device a solution is of: one from before any `set()` (a
  material's included) fails as "solution", as does the device's own state after a `set()` until it's
  solved. It had passed a wire's old current, 60× the re-solved one, and a cold layout that was no
  solution; copies and twins are compared by their numbers, which no longer miss a change hidden behind
  a metal's NaN φ. Its grid check reads each terminal's current and region's charge against itself
  (a doubled 1 µA/m² port current beside 3.8 A/m² passed), counts diffuse-layer charge, and reads
  floating voltages against the span of the terminals' (the verdict had depended on where 0 V was); a
  current that changes can fail the order check; a NaN term fails, not vanishes; electrode surface
  species have ledgers; a refinement that fails from a state with a history is "?", not a cold
  comparison blaming the grid. (Astra's fifth pass.)
- `polarization()` refuses a solution of another definition (after a k0 change it was 10× off,
  silently; after a regrid, NaN); gives the solved rates bit for bit at the solved level; reads a second
  conductor's carrier at activity 1 (it was NaN); and with `surface: 'equilibrium'`, the equilibrated
  steps carry the rates the surface balance asks of them (Volmer listed first gave 0 for a solved
  0.19 A/m²), marked `equilibrated: true`.
- `planck()`'s steps are graded toward the dilute side and shot from it, right to under 1e-5 µV from 1:1
  to 1e12:1 either way: 100 mM against 0.1 mM was −274 mV for −73.6, silently. It checks itself against
  half its steps. `planck()` and `henderson()` drop neutral solutes and validate T and steps; `henderson()`
  stays finite and exact to 1e17:1.
- The kit's builders, from Astra's fifth pass: `half()` refuses a fixed μ for `e-`, and `bath()` a
  reference electrode carrying one (summed into the offset, it moved the terminal 1 V, silently);
  `bath(c, undefined, drive, opts)` keeps its options (its `material` was dropped: an end concentration
  of 10 where 0.485 was right); `layer()` and `alloy()` given another layer as options take their own
  material and length; two `build()`s from one library no longer share material objects; a material
  given twice must agree in every defined key (one copy's Fermi–Dirac statistics could be dropped,
  depending on order); `trap()` refuses a second trap of the same name in a material (their states
  merged, holes 10% high); `hodgkinHuxley` refuses a leak carried by K⁺ or Na⁺, which replaced the gated
  channel; `build()` refuses a bulk rate keyed only to an alloy's `to` material, which never reached the
  layer, even at fraction 1.
- `trap().c0For` keeps the minority fraction at any doping (at 1e18 cm⁻³ it was 0, and refused); an
  alloy end without its own cRef grades from the species' (it was NaN); `ramp()` and `pulse()` refuse an
  edge below the clock's resolution at its start; `step()` warns when a drive's breakpoint lies inside
  it (a whole pulse inside one step was lost, unwarned; `advance()` lands on them); `injector()` takes
  `area`, for devices with a geometry (its port sat at 1000 V where 0.1 was meant); photogeneration's
  guard outside its span is at most 1e-10 of an absorption length.
- Docs: the injector's uniformity, photogeneration in non-planar devices, a trap's n₁ under
  Fermi–Dirac, `metal()` at 293 K, the time-of-flight recipe's middle, equilibrium constants with
  25 °C μ° at another T (the warning reworded: K is e^(−ΔG°₂₉₈/RT) at the device's T), recombination()'s
  τ = 1/(kf(n₀+p₀)), D from λ° per mole or per equivalent, and the 1989 erratum to the nitrate value.
- `live()`: a ramp after a failed warm solve keeps a kit contact whole and ends on the target itself:
  a series R removed from the contact survived it (1.7e-8 V at a contact set to 0.01, reported as a
  success, and kept as the last good state), and a value ramped to 1e-18 landed at 0. `set()` copies its
  patch; when nothing has converged, `ready` resolves with no solution rather than the unconverged
  try; in a worker, a change that can't be sent is refused alone (valid changes beside it were lost),
  and `close()` settles every promise still owed. (OpenAI's GPT-6.2 Astra, a fifth pass, over the kit.)
- `recorder()`: a frame due where `advance()` ends, but for round-off (every 0.1, advance(0.3)), is kept,
  and `frame(t)` finds it; probes given to `advance()` are refused (the returned trace held another
  probe's values), as is going on after the device's terminals change; a call's `dt0` is its first step
  and its `maxSteps` covers all its pieces; frames already passed are skipped, not duplicated. A
  concentration probe in a metal reads NaN, as `sol.c` does.
- An OCV table gives its own filling near a knot that falls between the construction grid's points
  (it was up to 10.5% off, 2.6 mV on a device, converged and unwarned); a table whose interpolated
  curve turns back between two close knots is refused; an anion host's table (z < 0) takes E rising
  with x, which was refused. (OpenAI's GPT-6.2 Sol, a fifth pass, over the statistics models.)
- Debye–Hückel warns when its model leaves out a charged species of its material: its ionic strength
  counts only the model's own ions (a NaCl + KNO₃ mixture declared as two groups was 7.7 mV off one
  group's, silently). The docs say to list every ion in one model.
- The cold start balances a reacting port in a graded region with the material where the port is (it
  started up to 0.6 RT off, with a made-up current in the first transient); `set()` carries a lattice,
  Redlich–Kister or insertion filling that rounds to full, which it refused; a lattice's ∂c/∂ζ keeps
  the vacancy's share for a saturated species.
- Docs: when eddy mixing is −D_mix∇c (uniform μ° and cRef, every species mobile), the insertion host's
  chemical diffusivity (D/3 for ν = 2, not D/2) and its capacitance's factor |z|, the exceptions to the
  dilute limit, ln(c/cRef), and port bath levels under non-ideal statistics.
- Two more one-file starters beside the pn junction's, each a running page with its whole source to
  copy and a check stated and tested: [the electric double layer at an
  electrode](https://marklundeberg.com/driftlet/demos/double-layer-starter.html) (its charge against
  Gouy–Chapman, and with ions that take space against Kilic–Bazant–Ajdari), and [a solar cell's I–V
  curve](https://marklundeberg.com/driftlet/demos/solar-starter.html) (V_oc against the superposition
  principle, to 0.3 mV). Each is titled for what someone asks an assistant to build: in a blind test,
  ChatGPT found driftlet when asked for a library, but wrote its own solver when asked for a demo.
- In a page using `live(def, { worker: true })`, a contact the kit wrote (`bath()`, `ohmic()`) in a
  change was merged into the old contact rather than replacing it, as `Device.set()` does: the mark
  saying so is a symbol, which a worker's message drops. A bath swapped from Ag/AgCl to bare Cl⁻
  kept its 1.14 V offset there, silently. The marks now travel beside the message.
- A steady solve's reaction pinned at equilibrium at a face with a diffuse layer was held at the edge's
  levels, where its kinetics react at the plane: a closed couple beside a reaction drawing O⁺ across a
  crowded layer settled off by the draw, its face current 3× off, converged and unwarned. The pin
  now reads the plane's level, as the kinetics do. (OpenAI's GPT-6.2 Astra and Sol, fourth passes,
  each found it.)
- The steady solve's check for reactions too slow to resolve (left where the solve began, which a
  warning says) missed three cases: a port reaction less than RT off (its affinities were truncated
  to integers), a reaction split into identical channels (each was what the other's check left in),
  and an immobile species under a port that acts only on other species. Each now warns as a single
  reaction does.
- Currents that balance into one conserved pool (+1 A/m² of K⁺ in at a contact, −1 out at a port) were
  refused as charging, "no steady state"; the solve now finds the one the transient settles to. A net
  feed is still refused.
- A `solve()` that throws (a custom statistics' table ending mid-solve) leaves the device as it was,
  as `step()` and `advance()` do: it had left the state moved, the clock at the last trial step, and
  `solution()` throwing.
- A steady solve reads a waveform current that is zero at the solve's time as passing nothing, as a
  constant 0 is: a pulse not yet begun left an open-circuit electrode's slow couple beside a closed
  Ag⁺ pool 78 mV off equilibrium, warned only generically.
- Giant steps (the steady solve of a device that can't be solved directly) accept a state only once
  the floating terminals have stopped moving too (a gate behind 1e18 Ω·m² was left at −6 mV for
  1 V); keep an amount no law holds from when the solve began, through every stage (a cold retry
  lost 90% of a closed Y + Z unnoticed); and warn of a contact link too slow to resolve, as of a
  stuck reaction.
- The open-circuit march steps past a held solve that fails, and claims a limiting current only
  where it showed one (one failed sample said "no steady state passes the driven current" and
  suggested a sign slip); the held-current fallback meets a small target to 1e-10 of it.
- A failed solve's rollback keeps its floating-region warning; a failure names Newton's own reason
  where nothing more specific applies; a terminal current missing Kirchhoff beside another
  terminal's real current is no longer taken for round-off.
- `solve()` refuses a tol that isn't positive and finite and a maxSteps that isn't a whole number
  ≥ 1 (a NaN tol with maxSteps Infinity hung), and a device whose giant step overflows (D ≲ 1e-300),
  naming the species. Spectators sharing a lattice are renormalised in any listing order.
- Eddy mixing in a graded region weighted its mixing by a mean concentration that left the grade
  out, so the answer depended on which way the device faced: under a 2 RT grade of μ°, the contact
  flux on 8 cells was −6.65e-3 one way and −5.30e-3 mirrored, silently, and disagreed with
  `sol.flux`. Both ways now give −5.928665e-3, as an independent solve of the stated law does.
- A stretch of electrons running from a metal, linked in equilibrium, into a semiconductor was summed
  as a floating metal, leaving out the semiconductor's recombination: driven at the current −10 mV
  passes, it settled at −33.9 mV, converged and silent (its mirror was right). Only a stretch that
  is all metal is summed that way now.
- A capacitive port whose window reaches a strictly neutral end box (contact φ `'neutral'`) charged
  through that end's contact even with the contact at I = 0: a 10 mV gate step sent 5.0 A/m² of K⁺
  out through it, and the terminals summed to +5 A/m². It now matches the same end closed.
- Species and ports named like JavaScript's built-in object properties (`'__proto__'`,
  `'constructor'`) are ordinary keys of every map a solution returns: `__proto__` was missing from
  them, and ν of `'constructor'` in `bulkReactions` came out NaN.
- `impedance()` measured at a current-driven terminal that shares a conserved law with another
  current-driven terminal read that other terminal's row by the law's change, holding its small
  signal to 0, an AC short: a membrane port's Im Z came out 37× too small at 1 kHz, silently. It now
  equals the held twin's, and a sine through the transient's.
- A floating terminal's δV in `impedance()` carries an error estimate from the readings it was solved
  from, and the floating responses are split into their regions' shifts and the rest: a gate behind
  1e4 Ω·m², measured at the back contact at 1 nHz, read Re Z − R = −5.4 for 2869, and a Pt island
  behind a bath's 1 Ω·m² read 0.3% off, both at relError of 1e-9 or below; both are right to 1e-7
  now (the ROADMAP's Known item, rewritten).
- A solution read right after a `set()` of a floating terminal's drive, with no step, reported the new
  drive's current as flowing (a plate set to 2 A/m² read 2 A/m², its terminals summing to −2): it now
  reads what the state was solved at, until a step or solve moves it.
- A refused `impedance()` (a bad terminal name, a frequency of 0 or NaN) solved the steady state
  first, losing a pending step response: its arguments are checked first, and a later throw leaves
  the device as it was.
- `impedance()` where no small-signal current returns (a dielectric up to a neutral contact) throws
  "no current returns" instead of NaN with a round-off warning; its complex divisions are scaled
  (Smith's), and a singular floating-terminal system throws. It warns where its iterative solve
  stopped short by more than relError shows, and its profiles are those of the reading Z kept (the
  docs now say the profiles don't resolve the current where the response is nearly a uniform shift).
- A port that passes no charge (a neutral tracer's exchange) no longer limits where a contact's
  current is read in `impedance()`, and mixing regions keep their cuts: both only added error (up to
  relError 52).
- A reaction's affinity is summed compensated (src/sum.js) wherever a rate or a pin reads it (bulk,
  face, port, Marcus–Hush–Chidsey, the steady pin, the readouts): participants with μ°/RT of ±40 had
  made a fast reaction's flux depend on the order its equation was written in (5e-4 at kf 1e14,
  converged and unwarned; now 1e-15, and 6e-12 from the analytic limit).
- A surface filled almost completely (bare fraction below about 1e-16) no longer stalls a transient:
  the dominant species' storage takes its 1 − θ from the small coverages, and fills complete to about
  1e-36. The coverage warning says so.
- A velocity contact's flux is exact for a small drive (`expm1`; it was 4e-9 off at a drive of 1e-8).
- A first step that fails from c0's layout also names a species started far below what the first
  instant makes of it.
- Docs: the flux scheme is exact on a lattice only with no field along it; eddy mixing is −D_mix∇c
  only with uniform fixed charge; the face invariants' exception for equilibrium links; k_b fixed by
  the standard potentials only for ideal statistics.
- Docs: `conservation`'s intake counts ports as well as contacts, integrated as the steps
  integrate; `bulkReactions`' `total` is mol/s through a cross-section when the device isn't
  planar, and `rate` is NaN only where the material doesn't run the reaction; `sol.current` is the
  right contact's (read `terminals` when there are ports); port and face `rates` are net, forward
  positive.

## 1.18.0 (2026-11-19)

A one-file starter page for agents, and about 70 faults fixed from two more outside reading passes
by OpenAI's GPT-6.2 (Astra over how a definition becomes the model and the cold start, Sol over the
time stepper), most of them silent wrong answers. Some definitions 1.17 accepted with a field it
ignored are now refused by name; the harmless defaults it accepted still work. 50 regression tests
in test/round3.test.js.

- A one-file starter page, [demos/starter.html](https://marklundeberg.com/driftlet/demos/starter.html):
  the agent guide's slider template, running, with its whole source as text and a check to compare
  against (the built-in potential, 0.795 V); a test holds it to llms.txt word for word. The
  template's readout now gives the current p to n. Links point at marklundeberg.com/driftlet (the
  github.io address redirects there), each demo page names itself as canonical, titles say what
  each page is, and a sitemap lists them. From ChatGPT's notes on building a demo with driftlet.

- Time steps and waveforms, from a reading pass by GPT-6.2 Sol over the time stepper (each fault
  confirmed by a probe against a second route before it was fixed; tests in test/round3.test.js):
  - A repeating waveform read the wrong side of an edge a step had landed on, in about half its
    cycles (the time reduced by %: (0.5 % 0.1) is 0.0999…98), so a solve() or impedance() there
    used the wrong drive. Cycles are now counted as the breakpoints are.
  - Edges within 1e-12 of the time counted as passed, so a pulse narrower than that was skipped,
    and late in a long run every edge of a fast repeating wave (a 1 µs square wave at 2e6 s).
    Only an edge that close with the next a thousand times further is stepped across now.
  - The first fixed step onto a current's edge posted the far side's I·dt to the terminal's
    passed charge; a retried half step starting on an edge crossed it by BDF2, a third of its
    charge lost; a call ending a short tail after an edge (5e-6 s at 1e5 s) snapped the clock past
    it, the current through it lost; a startup pair's second half could end an ulp off its target.
  - advance() refuses a negative or zero dtMax, a tol that isn't positive and a fractional
    maxSteps (a negative dtMax ran the clock backwards and converged), and step() a dt below the
    time's resolution; a repeating waveform whose period is below it is an error, not a hang.
  - The passed charge of a terminal driven by a current ramp, on a resistive path, came out up to
    50% high from a long first step (its two quadratures agree at the step's end there, error 0):
    the first step's error now counts that charge too (1–4% more work where a drive ramps).
  - The terminals' traced currents and charges read a resistance's I·R where it was below the
    voltages' round-off (0 where 1e9 A/m² passed); the conservation ledger took one of two terminals
    driven by currents into one stretch as the only one (a leak, and check() failed it); a solution
    read right after a set() of drives alone read the state at the new voltages (a plate charge and
    current that never flowed), and now reads it as solved until a step or a solve moves it.
  - A call that throws (a user's statistics model throwing an Error) leaves the device as it found
    it; a failed cold step puts back the t = 0⁺ projection; BDF2's history is written exact on a
    state at rest (it drifted by ε a step); a first step cut across an animation's frames is seen
    to stall as in one call; the recorder joins each terminal's charge passed.
  - set() copied a patch's drive, link and φ law only after putting the caller's own objects in,
    and the constructor normalized the caller's definition before copying it, so an edit to one
    afterwards reached the model halfway (from Astra's pass over the definition's normalization).

- The definition's normalization and the cold start, from a reading pass by GPT-6.2 Astra (47
  pointers, each settled by a probe; tests in test/round3.test.js). Silent wrong answers:
  - Two ports holding a level either side of a face that carries the species in equilibrium held
    one solver row: the last listed won, the other reported the level difference as its flux.
    Refused now; one there alone solves steady (it was singular).
  - An immobile species drifted with φ in a steady solve where nothing acts on it but a node was
    counted as touched: an equilibrium port's fringe nodes, an electrode's nodes of zero area, a
    rate profile's zero (by up to 100×, or ±25% odd–even). It keeps its amount there now.
  - A port without a surface, overlapping another's film, reacted at that film's bare fraction.
  - Capacitive ports on a dielectric didn't anchor φ (φ NaN, charges 0).
  - A contact at a zero-area end (a sphere's centre, a cylinder's axis) holding a level or φ passed
    a flux the mesh made (1.08 mol/s on 4 cells): refused.
  - A reacting port took a declared species named in `fixed` as its electrode carrier; a port bath
    on a conductor made up V_T·ln c; a μ° grade on an OCV-table insertion species shifted the
    absolute table by Δμ°/F: each refused or resolved now.
  - A species named `__proto__` dropped out of a face equation; a region named 0 was taken for index
    0, ports named 1 and '1' both edited by one set(); |z| past 2³¹ reached the solver as 0.
  - A thin spherical or cylindrical shell far from the centre had its volume and area off (37% for a
    nm shell at 1e6 m); a constant rate profile from far off read 0; `grid: {}` dropped the default
    grading to 8 uniform cells.
- The cold start: a bath without a reference read its floating voltage by its first-listed ion
  (±56 mV by species order), and was refused in one order; a floating capacitance beside a pinned
  end started charged; an electrode at the far end of a c0 profile started balanced with the salt at
  the near end; a floating electrode's start left out its port's links (20 A/m² at I: 0); a species
  held by a port behind a blocked face took the right contact's level and kept it ~c/k; an
  insertion host's wire started at the open circuit only in one species order; a strictly neutral
  region under a held capacitance was refused, or snapped in its first step: ρ + aσ = 0 now.
- Refused now, each with its path: a port driven by a current as a region's only anchor (at
  construction and by set()); a face reaction that moves no charge across counted as coupling the
  sides; a port that acts on no node; a velocity link on a conductor's carrier; MHC with |ν z| ≠ 1;
  a species in two statistics models in either order (ideal among them); SRH or Auger with fixed
  participants; a bath electrode's repeated terms counted once (accepted where they balance); a
  malformed definition (ports not an array, a port area not a number or profile, a hole in any
  array: a waveform's hole had been NaN); a non-string region or port name; a field where it means
  nothing (zeroCharge with no φ law, a voltage, R or terminal on a port that passes no current, an
  entry of `fixed` the reaction doesn't use, r0 on a planar device, fixed charge or flow in a
  conductor), where 1.17's defaults (V: 0, 0) are still accepted.
- Accepted now: a port bath under a μ° grade that doesn't vary across its window, or one listing
  one of several Fermi–Dirac bands declared together; a port window narrower than a box holds its
  width (a point only when to === from). Warned now: a rate profile zero wherever its material is.
  docs: the amount a spectator's c0 profile conserves on a radial grid, and that a port capacitance
  leaves out a pinned or bulk end's box.

## 1.17.0 (2026-11-17)

`set()` carries a solved state by what each value means, rewritten after two outside reading
passes (OpenAI's GPT-6.2 Astra) found 82 faults between them, most of them silent wrong answers, in
the old carry and in the first rewrite; graded statistics (a non-ideal μ°, a Fermi–Dirac c_ref)
and bowed alloys; and three wrong answers of `set()` from a review by GPT-6.2 Sol.


- Bowed alloys: `alloy(from, to, length, { bow: { 'h+': { mu0: C }, epsr: C } })` takes a value
  as (1 − f)a + fb − Cf(1 − f), a band gap's bowing split between its band edges as you give it;
  each straight piece of the composition sampled at 128 points (the midpoint exact, the chords
  within C/131072).
- A species with non-ideal statistics can have its μ° graded, and a Fermi–Dirac one its cRef (a
  degenerate carrier in a graded alloy, whose N_c changes with the composition): every model reads
  ζ at the node's own μ°, and a Fermi–Dirac c = c_ref 𝓕(ζ) scales exactly with the node's c_ref.
  The diode is the limit of a staircase of Fermi–Dirac layers, second order. A cRef under the
  other models is still refused.
- `set()` carries a solved state by what each value means (src/carry.js), where it took shortcuts
  (equal lengths, slot positions, absolute x, ideal identities, per-stretch references): a region
  by name, a node by its place along its region, values through physical quantities (statistics,
  μ°, T, a double layer's charge, a surface's adsorbed amount), each closed amount held, a strictly
  neutral region neutral, a regrid with another change done as two. An outside reading pass by
  OpenAI's GPT-6.2 Astra listed 39 places where it went wrong; 38 were confirmed, most silent, some
  kept through a steady solve (a closed species newly present read 133 where its c0 was 7; a mirrored
  mesh of the same node count copied values to the wrong places, a closed film losing 41%; removing
  a reaction brought back the starting mixture). Each has a test in test/carry.test.js. Regions
  reordered, and a face's reaction taken away, now carry their state where they restarted.
  A second Astra pass read the rewrite and listed 46 more; 44 were confirmed, and all but four are
  fixed (left: an insertion host's background changed with both its populations closed; a lattice's
  cMax lowered below the old c0 refused though the live state fits; ε set to 0 on the same mesh,
  whose first step fails loudly); and a region with a profile (graded doping, a graded μ°) resized
  mid-run keeps its profile in metres while its carried state is stretched to the new length.
  Fixed: species
  matched by name in any order; a strictly neutral node keeps the net charge it held (a port's
  spread countercharge included: zeroed, a refined sealed axon fired an action potential), fixed
  charge counted in C/m³; amounts held region by region (a resized or reshaped region keeps its
  concentrations, its amount scaling with its volume; a fresh region adds its own start), the state
  put at them all together, a species scaled with the others held; a double layer's charge held
  through the rest; a floating capacitor's charge kept, its voltage found; a terminal's stored and
  passed charges scaled one way with its area; per-region grids treated as grids; a face's slots
  carried only where both solvers solve them; a metal turned semiconductor restarts and says so;
  the caller's definition copied, not aliased; a refused patch settles nothing; a state that
  comes out non-finite refused.
  Also: a patch that changes nothing does nothing (it cleared the time steps' history); a call that
  did nothing no longer makes c0 a state; an `advance()` landing on a waveform's jump reads the
  state as the step saw it (it read 72214 A/m² where nothing flowed); a failed settle of a regrid
  says so; a named port patch replaces a link given with its type whole; a cell with a double layer
  at a driven current steps after a change of T (it couldn't, at 0.1 K); a waveform held 'forever' by
  a far last knot read 1.8 ms before t (the before-jump read now backs off by t's own ulps).
- Three silent wrong answers of `set()`, found by a first review from OpenAI's GPT-6.2 Sol: a grid and a
  drive changed in one patch settled the regridded state at the new drive, losing a step's
  response (−859 A/m² where −2.0e7 is right; now as two `set()`s); a floating plate's charge
  doubled with its capacitance at the next `solve()`; and a lattice's new `cMax` read the old
  levels as other concentrations, a third more of a closed amount at the next step.
- Refusals that said the wrong thing: a grid option that isn't a positive number (`minCells: NaN`
  surfaced as a TypeError's text), and a reference electrode with a charged species among its
  fixed participants (it said "isn't charge-balanced").

## 1.16.0 (2026-11-13)

Graded regions grade diffusivity and permittivity too, the kit builds alloys, and fixed charge can
be a profile: graded doping, or another convention's built-in polarization. A graded-base
transistor demo. And fixes from two Fable reviews: what `set()` carries onto a new grid, gradings
the grid doesn't follow, and a port holding a level up to a face.

- `set()`, from a Fable re-check of what it carries (each converged and unwarned before):
  - a new grid with a new `T` or μ° in the same patch moved every concentration (a closed amount
    lost 82%): what's carried is physical, and a closed region keeps its amount exactly on any grid
    (it ratcheted down 0.012% at each regrid, and a transient kept the loss);
  - on a new grid each species follows the profile Scharfetter–Gummel takes within each old cell
    (interpolated linearly in its level, a depleted face's neighbour came out at the geometric mean,
    and a regridded transient's next current read a third of itself);
  - a regridded steady state is solved on its grid before another rebuild and before `step()`, not
    only before `advance()` (stepped unsolved, 23.7 A/m² where 68.8 is right);
  - ports reordered keep their own charges (by name), regions reordered restart and say so, a
    restart's warning survives a further rebuild, and a patch's `c0` is the start of a device
    nothing has solved;
  - a contact the kit wrote (`ohmic()`, `bath()`), and a link or a φ law given with its `type`,
    replaces the old one whole (merged, `bath(c, 'Cl-')` kept an Ag/AgCl bath's 1.138 V offset).
- A port holding a level over its region's last node, beside a face that links the species in
  equilibrium, failed every solve, steady and transient (the block solver found no pivot for the
  face's flux); it's held through the face now, at the next region's first node, and the port reads
  every flux (a Fable re-check's helper; the mirror case always solved).
- `bath(c, half)` writes the half-reaction as `bath.electrode`, which the device checks against
  the reference's charge: under a symbol only `build()` read, an unbalanced one in a plain
  definition set a wrong offset.
- Graded regions, from a Fable review of them: a grading the cells don't follow is warned of
  (μ° and cRef against the chord the flux takes, D and ε against the cell's series value; a 2 nm
  barrier no node landed on passed 4853× too much, unwarned), as is a profile that misses its region
  (one written in the layer's own x graded nothing); a graded ε under Debye–Hückel statistics that
  read the material's ε is refused.
- `fixedCharge` can be a profile `{ x, values }` against the device's x (graded doping), read
  at each node, and the kit's `donors` and `acceptors` can each be one. It's the limit of a
  staircase of uniformly doped layers (64 agree to 2e-5), and it carries another convention's
  built-in polarization: a diode written with every μ° moved by z·F·f and −ε f″ as
  fixed charge is the plain diode, φ shifted by f, to the cell's second order (docs/device.md,
  the gauge). Refused in an insertion host (its background is uniform) and a metal; a profile
  the grid can't follow is warned of.
- Graded regions grade D and ε too: `grade['e-'].D` (m²/s) and `grade.epsr`, profiles against x
  like μ° and cRef, taken at each segment's midpoint, where the flux and the displacement are.
  Held to a series resistance (Δc/∫dx/D) and a series capacitance (ε₀/∫dx/ε_r, its impedance
  too), each second order in the cell, and a diode with D graded is the limit of a staircase.
  `sol.D` reads the profile; a D graded where the material's is 0, or an ε in a strictly neutral
  material, is refused. A non-ideal species' D can now be graded (its μ° and cRef still can't).
- In the kit, `alloy(from, to, length, { fraction, step | dipole })`: a layer between two library
  materials, its composition a profile against the layer's own x, each value that differs going
  linearly with it. The ends line up as at a face between them (a step or a dipole, no default),
  folded into the far end's μ°: held at one end, the layer is that material lined up as the face
  would line it up, to round-off.
- The graded staircase test compared unlike things twice, and passed by their cancelling: its
  layers had no recombination (kf is keyed by material), and its end layers held values half a
  layer in from where the contact reads them. Both fixed; the error is now second order in the
  layers, as it should be.
- Docs: a stray backspace in device.md (a `\bar` written through an unescaped string) is
  `\bar` again, and the docs test refuses control characters in the docs.

- A demo: [a graded-base transistor](https://markblundeberg.github.io/driftlet/demos/hbt.html), AlGaAs/GaAs, built
  with `alloy()`. Its base's quasi-field (E_c tilted, E_v flat) speeds the electrons across, or
  slows them reversed, and the base transit time follows Kroemer's formula to within 0.4% across
  the range (the demos test holds the page to it).
- A solution's `regions[k]` says `graded: true` for a graded region, and the level diagrams label
  it "(GaAs, graded)": an alloy layer's material is its one end.
- The degeneracy warning compared electrons and holes with the material's cRef; in a graded
  region it now reads the node's (an Al₀.₃GaAs emitter written as an alloy was flagged against
  GaAs's N_c).

- Fixed, from a Fable review of the source as a visiting agent reads it (four reviewers, each a
  quarter of src/), each with a test that failed first:
  - `set()` that rebuilt the solver zeroed each terminal's running charge while the clock
    carried on, so `trace.charge` read across a slider move that changed anything but a drive
    was short by all that had passed. It carries on now, by terminal name.
  - `set()` merged a new waveform into the old one: a ramp set over a triangle kept the
    triangle's `repeat`. A drive (`V`, `I`) is now replaced whole.
  - `set()` carried the state over wherever the species were as many, so reordering them
    swapped their amounts. Now only where they're the same, in order.
  - Two ports holding one species' level over the same nodes converged with the last one's level
    and a nonsense flux (−35 mol/(m²·s)) read at the other: refused.
  - `particles()` across a metal between two regions sharing its carrier drained the far
    region's dots into the near one; the metal is an empty cell now.
  - Statistics `{ type: 'ideal' }`, a documented type, threw a TypeError.
  - A port's bath of a species whose μ° or cRef is graded in its region read the material's
    ungraded values: refused. A bath's reference half-reaction that isn't charge-balanced gave a
    wrong offset (by its ν_e): `build()` refuses it. `minCells: 0` gave a grid of NaN volume, and
    a tiny `hmin` at ratio 1 could build a billion cells before the size guard saw them: both
    refused.
  - The time scale a steady solve's giant steps are sized by missed a graded D far below the
    material's.
  - Every module in src/ loads as the first import (five threw: an import cycle through
    SolverError, which lives in errors.js now, still exported as before).

## 1.15.0 (2026-11-10)

Graded regions: a band gap, a density of states or an ion's solvation can vary within one layer.
And the docs have their first figures, each drawn by the example above it.

- Graded regions: `regions[r].grade` gives a species' μ° and cRef as profiles against x, in
  place of its material's, so a band gap, a density of states or an ion's solvation can vary
  within one layer. Each segment's Scharfetter–Gummel flux drifts down the whole change in
  zφ̂ + μ°/RT − ln cRef, so a level μ̄ still carries exactly nothing, and a linear μ° gives the
  exact flux on any grid; a graded diode is the limit of a staircase of thin uniform layers
  joined with no dipole (64 layers agree to 3e-5). How a grading splits between the charged
  species is a convention in the physics (a built-in displacement absorbs any other) and an
  input in driftlet, which takes that displacement only at faces: the docs say which, and a test
  checks the symmetry where faces carry it. Faces and contacts beside a graded region
  read its values at the edge; the start reads each node's. Not yet graded: ε, D, and species
  with non-ideal statistics (refused). In the kit, `layer()` passes `grade` through.
- A neutral species' standard level `muStd` is its μ°, where it was NaN wherever φ is undefined.
- Docs: device.md's `solve`, `step`, `impedance` and `set` each in the shape `advance()` has
  (options table, named notes, what was measured), with `solve()`'s options (`maxSteps`, `tol`,
  `continuation`) documented for the first time; and in llms.txt, a cyclic voltammogram of a
  diffusing couple, held to Randles–Ševčík (0.5%) and a reversible wave's peak separation
  (58.0 mV against 57.7).
- Docs: the first figures. "Reading level diagrams" had no level diagram; it now shows a
  forward-biased pn junction's band diagram, an electrode under current (its overpotential,
  concentration polarisation and Nernst term as gaps on the picture) and a silver cell's species
  voltages (nitrate's line flat, silver ion's carrying the current). Each is the output of the
  example above it: a block fenced `js figure=NAME` draws docs/figures/NAME.svg (`npm run
  figures`), and the docs test redraws it and holds the file to that.

## 1.14.0 (2026-11-09)

A transient's trace now carries each terminal's charge, so the charge passed is read, not summed.

- A transient's trace has each terminal's charge: `trace.charge` (the right contact's, toward
  +x, beside `trace.current`) and `trace.terminals[name].charge`, running totals of the charge
  passed into the device, integrated as the steps integrate a stored charge. Before, the only
  route was to sum current × step, which under BDF2 isn't the charge: a double layer's RC
  charging after a 5 mV step summed 22% short at the default `tol`. Now the difference of two
  points' charges is the stored charge's change, to 1e-9.
- The docs say what `tol` means for a small signal (it is absolute, in thermal units, so a decay's
  current below about tol·V_T/ΔV of its peak is noise, of either sign: at the default `tol` that
  5 mV step's current changed sign past 5.4 RC) and give a `tol` for reading a tail.

## 1.13.0 (2026-11-09)

Two silent wrong answers fixed, both in floating regions (a transistor's unconnected base), and
reference electrodes: a bath can be read as an Ag/AgCl wire would read it.

- A floating region whose carriers react in the bulk, such as a transistor's floating base
  with band-to-band recombination, could converge at the wrong level with no warning: a GaAs
  n/p⁺/n stack at 250 K put its base at −4e-10 V where it sits at −0.148 V, its currents 900
  times too large. Its summed balance (the "islands", docs/numerics.md) now includes each node's
  reaction rate, so it solves to the right level in either listing of the species. The stress
  run's semi 158, a silicon device of that kind whose warm sweep and cold solve disagreed in the
  sixth digit, now agrees.
- A floating region with more than one layer between it and a contact (a floating base behind
  an n/n⁺ collector, n/p⁺/n/n⁺) is solved: its summed balance now reaches through the layers
  between to their bottleneck. A cold solve at 200 K and −0.2 V had left such a base at
  0.0002 V where it sits at −0.1570 V, its currents 7000 times too large, with a warning, and a
  sweep to that bias left it at 0 V with none; in a survey of 360 such solves, 61 were
  wrong with no warning (a base 0.1 V off at 150 K; a few mV off at 300 K with the species
  listed holes first). Now none is silent: the 57 still off (all with holes listed first below
  300 K, or at 150 K) say so, and every as-listed solve from 200 K up is right.

From a Fable 5.2 reader's first day with the docs (9 Nov 2026):

- **Reference electrodes.** A bath can be read by an electrode's half-reaction:
  `bath(c, AgAgCl, V)` puts the terminal where a silver–silver chloride wire would sit in the
  bath, so a working electrode's `V` is its potential against that reference. `AgAgCl` is new
  in the kit, beside `SHE` (μ°(AgCl) = −109.789 kJ/mol: E° = 0.2222 V with the kit's Cl⁻), and
  any `half()` exchanging one of the bath's ions works. The docs had called a bath read by
  `'Cl-'` "an Ag/AgCl reference": that is Cl⁻'s own level, a chlorine electrode's, 1.138 V
  above the wire. Between two alike it makes no difference (the concentration cells are
  unchanged); against a metal electrode it does, and the stirred-solution template in llms.txt
  now uses the electrode itself.
- `check(device, sol)` given a solution from before a later `set()`, solve or advance said
  "FAIL grid … refine the grid", having compared it with the device as it now stood. It says
  the solution isn't the device's present state, and compares nothing else.
- llms.txt says what the library won't do (no tunnelling, impact ionisation, high-field
  mobility or ballistic transport; one temperature; 1D), before a Zener diode is built on it.
- Printed numbers in the docs' examples are now held to their comments (`// => 58.048`): a
  test fails if a line stops printing what its comment says. Two had drifted (an HH potassium
  conductance, 21.12 for 21.10; an axon's speed, 18.8 for 18.7 m/s), and the README's silver
  cell printed 1.0001 of its limiting current where the comment said 0.999: grid error, and
  its grid is now finer.
- Corrected: summing a trace's current under BDF2 was said to be "3% off at the default tol";
  across a double layer's RC charging it is 22% short (the stored charge is right; read that).
  Silicon's n_i from the kit's band data, 6.7e9 cm⁻³, now comes with its consequence (J₀ 2.1×
  low against the accepted 9.65e9) and how to match it.

## 1.12.1 (2026-11-07)

An audit for implicit state: what the solver remembers between calls is now one list (`STATE`
in src/solver.js), and a test holds a failed solve, a refused call, a read and a rollback to
leave a device doing, bit for bit, what a twin that never made the call does. With the last of
round 5's small items.

- The live wrapper's rollback left the drives of the change it undid: a drive changed, then a
  rebuild, and the restored device stayed driven at the new value while its definition said the
  old one. It also kept whether the state had been stepped. Both are restored now.
- A failed `step()` or `advance()` could report an earlier steady solve's diagnostics as its
  own reason (that solve's "the steady system lost 16 of its ~16 digits", or its "no steady
  state"). Each call starts them fresh, and a failed step's warnings say "the step".
- `step(dt)` took any dt: `step(-1)` stepped back to t = −1 and converged, and `step('1')` made
  the clock the string `'-11'`. A negative, infinite or non-number dt is refused; NaN or 0 does
  nothing and says so, as `advance()` does.
- A grid field given as `undefined` (`set({ grid: { minCells: undefined } })`, how a patch removes
  one) crashed the grid with a TypeError; it is as if not given now.
- A rejected first step left the state marked as stepped and forgot where it had been solved, so
  a later steady solve chose its continuation as if a step had been taken.
- Refused, not ignored: an offset on a neutral species' equilibrium link, an empty `kf`, `srh` or
  `auger` map, a neutral contact terminal, and a terminal beside a bath without a reference (that
  bath's V is its φ).
- `check()`'s conservation reads the stretches that reach a terminal too (a broken contact intake
  passed); `describe()` gives a bath-fed region its Debye length from the bath, and so warns of
  end cells coarser than it.

## 1.12.0 (2026-11-06)

Fable 5.1 round 5: contract reviews of the definition's validation, the solver's setup, the kit's
builders and `check()`.

- Two metals in contact pass their carrier by default. A conductor's carrier has D = 0, so the
  default link at a face between two metals blocked it: Au | Pt passed nothing, the Pt at its
  open-circuit potential whatever the applied V, converged and unwarned.
- On a sphere or cylinder (or any varying cross-section), a rate-constant profile's mean in each
  box (absorbed light) and a port window's share of a box were taken along x: a sharply absorbed
  light generated 3% too much on a 14-node grid, a port held 1.5% too much electrode. Both are
  weighted by the cross-section now, exact on any grid as the docs say.
- `set()` giving a region a material that holds a species it didn't started that species from a
  stale slot (133 mol/m³ where its new `c0` said 7), kept for good in a closed stretch: it starts
  from the new `c0` now.
- `check()`: the grid check compared the right contact's current alone, so a neutral reactant's
  flux 20× off passed ("nothing to compare", which is now `?`); it compares every terminal's
  current and each neutral species' flux. `check(device)` on a device not solved since it was
  built or `set()` passed as a converged transient; it fails now. And a frozen reaction into a
  fixed reservoir (water from a closed solution's H⁺ and OH⁻) passed for steady, `check()`
  saying "equilibrium" at 4.6 RT of affinity: `stuckReactions` checks those too.
- Light placed where its material isn't (written from its layer's left end, for an absorber not
  at x = 0) is warned of, with how much of it is lost; it generated a fraction or nothing. So is
  a grid `ratio` with neither `hmin` nor `hmax`: any grid option turns the default grading off,
  and a ratio alone gave uniform cells (125 nm where the default was 1 nm at the ends). The
  defaults stay; the docs say so.
- Refused, where they were accepted and meant something else: a `phi` beside a `bath` (pinned,
  the end was no longer at the bath's composition), a `sheetCharge` on a `'neutral'` face
  (screened by one side alone), a port on a region name two regions share (it went to the
  first), `trap()` on a library without its carriers' `cRef` (it wrote NaN). photogeneration
  over a span far narrower than its position writes a table the device takes, and a contact's
  bath on an insertion host says why it's refused.

## 1.11.0 (2026-11-06)

Fable 5.1 round 4: contract reviews of the boundaries, the statistics models and the time steps,
and round 3's open items.

- New: Auger recombination, `auger: { Si: { Cn, Cp } }` on `e- + h+ = 0` in place of `kf`:
  $`r = (C_n n + C_p p)\,np\,(1 - e^{-A/RT})`$, detailed balance exact under any statistics.
  `units.cm6PerS` and `units.cm3PerS` convert the usual per-particle coefficients.
- `step(dt, { method: 'bdf2' })` across a current switched on lost I·dt/2 of charge for good,
  silently (−10% at 2 ms steps): its history spanned the kink. BDF2 now restarts at a breakpoint a
  step begins on, as `advance()` does.
- A port's `bath` on coupled statistics: listing one ion of a lattice held its level as if the
  others were absent (6 mV off at 1 M on a 5.8 M lattice), and on an insertion host Li⁺ was held
  at +784 RT, filling the host; both converged, unwarned. A bath now lists every species of a
  lattice or Debye–Hückel model it touches, and an insertion host takes none.
- A closed contact (every link blocked) reported the round-off of its end box's storage as a
  current and as flux on time steps (−1.9e-5 A/m² beside 1e-2): it now passes exactly nothing.
  So blocking electrodes' `impedance()` resolves down to 1 µHz (two Gouy–Chapman layers in
  series to 2e-4), where it was "unresolved" below 1e-4 Hz and Re Z 153× too large at 1e-3 Hz.
- A reaction too slow to show, out of equilibrium where one participant can't move (frozen one
  way in one region and the other way in the next), passed for steady: `stuckReactions` now
  checks such nodes one by one, and the solution and `check()` say so.
- `advance()` at a `tol` below what its error estimate can reach (a port's double layer at 1e-8;
  any curved or scaled cross-section at 1e-7) cut its step without end, below the time's own
  resolution, and stopped on `maxSteps` at a standstill with currents of 1e87 and
  `converged: true` (three reviewers met it apart). It now stops where the step can't move the
  clock, `converged: false`, saying to loosen `tol` (below ~2e-7 is out of reach just after a jump
  in a device with ε > 0: docs/numerics.md says why); and a step below the time's resolution
  (`advance(1e300)`) says that, not blames the physics. `advance(Infinity)` set the time to ∞ in
  no steps, converged; it's now an error pointing to `solve()`. `advance()` failing at its first step after a far jump in T names the jump (it
  said "c0's layout"), and how to get there: smaller jumps, or `solve()` first.
- Custom statistics invert near saturation (a custom Langmuir isotherm 99% full was refused).
- Docs: a trace's Σ current·dt is exact for a current drive or under backward Euler; under BDF2 a
  held terminal's charging is first order that way (3% at the default `tol`); `step()` doesn't
  land on breakpoints; an insertion host's K is semidefinite; an OCV table ignores the ion's
  `cRef`; mass action's prefactor is in concentrations, its affinity in activities. The regions'
  own equations (fluxes, storage, reactions, the neutral charge rows) came through their review
  with nothing found.
- Demo pages: the membrane page's dot-panel captions fit a phone; level diagrams draw crowded faces
  (a myelinated axon's nodes) as ticks; the rotating disk's Koutecký–Levich plot reads an
  oxidation as 1/|i|.

## 1.10.1 (2026-11-06)

- `impedance()` solves the steady state again even right after a `solve()`, as before 1.10.0. Taken
  about the state a `solve()` left, a stress electrode's Z at 1 µHz came out non-passive (Re Z
  −2.3e3 of |Z| 1.6e6), where the re-solve also polishes the state. Found by CI's stress run on the
  1.10.0 commits; use 1.10.1 rather than 1.10.0.

## 1.10.0 (2026-11-05)

Fable 5.1 round 3: six reviewers (a convergence hunt, semiconductor physics, the demo pages, and
contract reviews of the steady solver, the impedance and the conservation laws' rows), and round
2's open items.

- `impedance()` read a floating port's capacitance wrong where every other terminal floats. A
  terminal read by its law's change read the uniform shift of every terminal as passing nothing,
  but the law's amount holds the capacitance's charge, which moves with it. Measured through a
  series resistance, Z came out 37% off at 1 kHz, Im Z of the wrong sign, its relError 1e-14,
  without a warning. Now Z − R is the held device's Z to every digit.
- A time step charged a conserved amount's whole change to one terminal where two current-driven
  terminals fed it. K⁺ driven in at a contact and out at a port at equal currents gained I·dt/F a
  step at long steps, the contact passing twice its current, converged and silent; an adaptive run
  crawled at 6 s steps. Such a step now reads the flux.
- Time steps now see a floating terminal's voltage. A capacitive contact behind a resistance,
  against a bath that holds φ, has its charging in that voltage alone: tol 1e-3 and 1e-5 took the
  same steps from τ to 3τ and erred 1% in the charge. Tightening tol now tightens the answer.
- `solve()` reaches more steady states that a sweep reaches:
  - back to level contacts from a state solved at a bias (a Schottky diode at 0 V straight from
    −1 V or beyond, a pn diode from −20 V, a transistor's drain back to 0 V);
  - a gate port held far from its `zeroCharge`, ramped there with the contacts level, several in
    turn (a thin-film transistor 0.8 V and more below threshold failed cold; its whole V_G × V_D grid
    now converges);
  - a solved state carried through `set({ T, materials })` far in temperature (a Si diode from
    150 K to 300 K failed warm), which now falls back to the layout as a transient's state does.
- A steady solve outside `solve()` leaves nothing behind when it fails: an `impedance()` whose
  steady solve failed had left the device at a held stage's state (26.9 V for 0.65 V), and the
  `advance()` its error suggests went on from there. `set({ grid })` on a steady state then a
  change of drive lost the step response; a failed `solve()` left the conservation ledger's
  references and the carried step size changed.
- Warnings that say why: a steady solve out of time steps while still settling names the
  `maxSteps` that finishes it (it said "nothing specific showed why"); a face reaction too slow to
  show is warned of in a device solved by giant steps too.
- `trap().c0For({ donors, acceptors })`: the trap's equilibrium filling for a layer. From c0's
  half filling, a pn junction with charged traps failed its cold solve; from this it converges in
  8 iterations.
- New: `trace.terminals[name]`, every terminal's voltage and current in a trace, ports included;
  `interfaces[f].made`, what a face's reactions make of each species; `photogeneration({ toward:
  '-x' })`, light entering from the right. `dt0` sets a later call's first step too, and
  `impedance()` right after a converged `solve()` linearizes there without solving again.
- Docs: how to count a trace's charge (each point's current times the step ending there; a
  trapezoid counted a 1 ms pulse 2.8× over); a heterojunction face is the diffusion limit; the
  grid error of a sharp rate follows the grading `ratio`; a trap at n₁ = n_i is at the intrinsic
  level, not midgap.
- The demo pages, used as their readers would by a reviewer with five helpers: the redox page's
  peak separations are now the ones its readout shows (the quoted ones left out the ohmic drop);
  the propagation page opens at the 18.7 m/s it promises (its radius slider's default was off its
  grid); the Daniell cell says its 1D bridge floods the beakers; the channel page owns up to the
  access resistance a short pore has; the MOS gate is aluminium, as its flat band is; readouts no
  longer say "1.0e+2%", "NaN" or a seven-digit ceiling, a failed Mott–Schottky fit says so, and
  narrow region labels keep their names; and a dozen sentences said more exactly.

## 1.9.0 (2026-11-05)

- Steady solves now find the level of a floating base held only by its minority carriers' leaks.
  A GaAs n/p⁺/n stack without recombination (the stress run's semi 220) converged from cold with
  its base at the emitter's level, its two terminal currents 3.3e-11 and −3.9e-11 A/m², without a
  warning; swept there warm, it gave the right answer. The base's holes leak through the n layers
  at ~1e-24 of what they conduct at the junctions. The islands round, summed at the junction
  faces, couldn't see that and was dropped; it now sums out to the n layers' bottlenecks. Newton
  on such a leak walks the level a thermal unit an update, and those updates no longer count
  against the round's dozen. Checked against the leaks' balance from the solution's φ, at biases
  −0.5 to 0.3 V.
- A steady solution whose terminal currents don't add up says so, since part of the device may be
  at the wrong level. That's a sum over 1e-15 A/m², 1e-6 of the largest current, the gap between
  what each floating terminal passes and what its fluxes carry (all a device at rest misses by),
  and 1e-12 of the currents its species carry (an ion-exchange membrane at no current passes
  ±93 A/m² of each ion, which cancel to 5e-13). The warning says what fraction of those it is. The floating bases above missed by 3% to 15%. A base behind a fourth layer
  (n/p⁺/n/n⁺), or behind a contact passing holes only, still solves wrong from cold at some
  biases, and is now warned.
- A floating region held only by its leaks now asks for the islands round by its own balance,
  not by the terminal currents' sum (which a second electrode's current, or leaks under 1e-18
  A/m², hid). The law sweep's F5 electrode beside a second electrode carrying 1 mA/m² converged
  80 mV off with check() passing it; a floating base at 200 K sat 0.16 V off; a base in a
  spherical shell, at its contact's level. All three now solve right. A region the round can't
  sum out, left unbalanced, is warned of ("a floating region doesn't balance"). A terminal behind
  a resistance small enough that (V_src − V)/R is the rougher reading reports what its fluxes
  carry: behind 1e-10 Ω·m² a floating base's 1.8e-13 A/m² read 0, and hid a wrong level from the
  Kirchhoff warning. Found by two Fable 5.1 reviewers; open cases on the ROADMAP.
- `bath()` refuses its arguments out of order: `bath(c, { I: 0 }, 'Cl-')` built a bath without
  its reference, silently, so a concentration cell read its diffusion potential rather than its
  Ag/AgCl EMF. Doping over 1e5 mol/m³ (more than a crystal has atoms) is refused, naming
  `donors` or `acceptors` and the `units.perCm3()` it meant; `describe()` had caught it as
  `fixedCharge`, which the user hadn't written. One of driftlet's own tests had that slip (1e22).
  Both found by a cold user (a Fable 5.1 agent).
- `aqueous(names, { T })` moves water's data with temperature, 0 to 50 °C. Each D follows
  Stokes–Einstein on water's viscosity (Korson et al. 1969), within 3% of the measured D at
  0 °C for most of the table's ions and 7–8% for Li⁺ and NO₃⁻; 37 °C's are 1.34 times 25 °C's.
  ε follows Malmberg and Maryott. H⁺ and OH⁻ move by proton hopping, so at another T their D
  are yours to give, `D: { 'H+': … }`. μ° stay 25 °C's, and the material says so (`mu0T`). A
  device warns only where a reaction's net μ° or a face into a material of other μ° reads them, so a
  pump or a channel moving ions within one water doesn't. The templates at 6.3 °C and 37 °C use
  it, and no longer warn about themselves. The cold user's stumble: every physiology template
  warned at every solve. (Its accuracy as checked, K⁺ included, from the reviewer's follow-up:
  within 3% at 0 °C for most ions, 6–8% for K⁺, NO₃⁻ and Li⁺, low when cold; the SHE scale stays
  25 °C's, said in data.md.)
- The terminal-current warning again passes, as 1.8.0 did, a sum that is one terminal's
  round-off where the device has no weakly held region. A battery electrode at rest in
  docs/statistics.md, its electrons' current read at 1.2e-13 A/m² beside Li⁺'s 0, was warned
  from the change above.
- A channel's link across a face beside a strictly neutral cell is warned of, as a reaction
  there was, where holding the face's charge shifts the cell's concentrations by over 1%. That
  shift moves a membrane's GHK currents by the mesh: 1% at hmin 5 nm, and more as the grid is
  refined.
- A face between two regions of one material reports `interfaces[f].V`, the voltage across it,
  gates or none. It was undefined without gates.
- A transient whose call ends a hair before a waveform's jump (within 1e-12 of the time, as a
  target summed from durations often is) now restarts its order there. The next call stepped
  across the jump with BDF2 and its old history, which lost 1/12 of the first step's charge for
  good: a 1 ms current pulse put 8.33% too little on an RC cell's plates, at 1 s, 100 s and 1e5 s
  alike, converged and unwarned (the plates' charge isn't in the error norm). Found by a Fable 5.1
  hunter of transients, which searched 22 other families clean. Its re-check found a second
  route, within one call: a step of regular size ending a few ulps short of the edge, outside
  the landing's tolerance and inside the window that counts the edge passed (1.4% lost). The
  order now restarts after any step ending within that window, and at any call starting in it.
- A `set()` that can't carry the state over, and so restarts from `c0`, says so in the next
  solution's warnings. Taking a pump off a membrane's reactions changed the face's unknowns,
  and a closed cell's run-down then started from its c0, not its rest, converged and unwarned.
  device.md lists what restarts. Found by a Fable 5.1 cold user. Its re-check: the clock now
  carries on through the restart (it read 0, so `advance(20.001)` after a change at 20 s ran
  20 s from c0), and the warning stays on every solution up to the next steady solve. And a
  solved device given a new grid, `set({ grid })`, then `advance()`, failed at once (the
  interpolated state missed neutrality, and storage resisted the first short steps): its steady
  state is solved again on the new grid first.
- `set({ T, materials })` on a live device keeps its concentrations and φ. The carried unknowns
  are potentials over RT, so a new temperature moved every concentration: a cell's 140 mM of K⁺
  read 1.7 mM after 298 → 310 K, and the next `advance()` failed, blaming c0. Now φ stays in
  volts, each species' concentration is kept (exactly, for ideal statistics), and so are a
  metal's level, a surface's coverages and a diffuse layer's drop. Found by the same cold user.
- `impedance()` about a device with no steady state says why, as `solve()` would (a battery
  charging at a driven current, say), and points to a small sine through `advance()`. It had
  said only "did not converge". The docs say a face's probe and `N` are what crosses by its
  links, not what its reactions make, and that a trace's current and voltage are the contacts'
  (a port's voltage is a probe's). From the same cold user.
- Docs, from a Fable 5.1 review of the physics docs:
  - the chemical capacitance per volume is F²K/RT, not RT·K;
  - the Schottky template's Richardson constant is the effective A** (112 A/(cm²K²)), not A*;
  - the library's mobilities are lightly doped (Si's are about halved at 1e17 cm⁻³);
  - Kw moves ~5× between 6 and 25 °C, not 6×;
  - at 1 M, ions conduct ~25% below their limiting D;
  - Zeng's closed form is within 12% to λ = 0.5 eV (the validation table said 9%);
  - an electrode's I > 0 is anodic, and an electrode on the left reads −`trace.voltage`.

## 1.8.0 (2026-11-02)

- A steady solve at a floating electrode whose fast couple must run at a rate below its own
  round-off finds the steady state: round 11's F5 (a Pt with couples at k0 1 and 1e-20, fed
  through a face at 1e-17) converged silently 80 mV off, its electron balance left 3e-18
  mol/(m²·s) off by a solve through the metal's conduction. A metal reached only by contacts
  driven by a current, and a pool fed only by its faces' reactions, now sum their balances to
  their rates like islands, the fast couple kept in one sum; F5 now agrees with a long transient
  to 1e-9 V. A metal behind a resistance too. The law sweep has a third family of such devices
  (108): 20 settled off before, none now.
- `polarization(..., { surface: 'equilibrium' })` takes any surface: a tethered couple keeps its
  total from `sol` with its ratio set by V, and a species made from another surface species follows
  it (both were refused: no reaction made them from the solution alone). Its result gives each
  species' `coverage` along the curve, beside `bare`. Checked against steady solves at each V.
- `npm run lawsweep` compares every device it builds: its capacitors started 1.4 V from their
  links' equilibrium (the sweep's devices, not the library), so 90 transients failed and couldn't
  be compared. All agree now, none differing. It keeps why a transient failed in `--out`.

## 1.7.0 (2026-11-02)

From Gemini 4 Argon's review of 1.6.1, each with its device as a test:
- A steady solve with a face's surface species in a mechanism kept its laws right: the law finder
  read a face reaction without its surface species, so `S = Red` after `Ox+ + e- = S` seemed to change
  Ox⁺ + Red + S alone, took a row at zero affinity where it runs, and that law was lost: converged,
  no warning, a steady current 6× what the transient settles to (−10.98 A/m² for −1.82), with 11× the
  couple the cell held. And a bath species made only from a surface intermediate (Red in `S = Red`)
  was held flat at its bath's level up to the face while that step carried the current: 1.6× too
  much. Both now agree with a long `advance()` to 1e-9.
- `bare: true` on a face reaction with no surface species of its own (a couple, or a metal
  dissolving, on the bare sites a surface leaves) was refused; it now goes as θ₀, Butler–Volmer and
  Marcus–Hush–Chidsey both (checked against the same reaction on clean metal at k0·θ₀).
- `polarization()` at a face with a chemical step (Volmer–Tafel's `2 H = H2`) refused the face; it
  now returns that step's rate, with no current and a level of NaN.
- A neutral species on a lattice beside a diffuse layer that can't move (D = 0) is refused, as a
  charged one was: the layer pushes it out, and it failed to converge.

And from its second round, a hunt for every other place a face reaction was read without its
surface species, each with a script:
- Two steps through a surface intermediate at one face, both at equilibrium in a closed cell
  (Ox⁺ + e⁻ = S, S = Red): pinned at A = 0 in Ox⁺'s and Red's rows, they left S's own row saying
  nothing new, and Ox⁺ + Red + S had no row: dropped, and the solve failed. A reaction's affinity
  now takes its surface species' own row where it can (a kept amount can't take one), and a law
  left only such a row is handed to the time steps, which keep every amount.
- The cold start: a floating metal's level counts its face's surface species (a floating Pt with
  H(ads) beside Fe³⁺/Fe²⁺ started 93 RT off and converged or failed by which reaction came first),
  and an electrode on the right of its solution is balanced as one on the left is (written that
  way round, the same electrode started at φ̂ = 0 and failed).
- A steady solve's renormalization of a spectator on a lattice beside a diffuse layer took the
  layer's excess through the spectator's own concentration alone, with the wrong sign there; it
  now follows every concentration the excess depends on.
- Warnings: a face's surface covered to a bare fraction below 1e-10 is warned of, as a port's was;
  a tethered couple fed by a current is named as what it charges, not a capacitance; and a crowded
  layer whose plane a reaction's draw overfills says it's past what the sub-grid layer covers.
- A time step behind a series resistance reads a tethered couple's current by its change, as it
  does a stretch's (the same answer, the steadier reading over long steps).
- Docs: an ion with a channel and a pump at one face with a diffuse layer is drawn by the pump
  alone (negligible at a membrane's fluxes; on the ROADMAP).

- Every demo page has a sketch beside its introduction: the real thing (a beaker and its electrodes, a
  solar cell's layers, a squid axon in a dish), the line its one dimension runs along drawn in red,
  and under it that slice in cell notation, written from the definition the solver is given
  (contact | n‑Si 4 µm | KCl 100 µm | bulk KCl), so it follows the controls.

## 1.6.1 (2026-10-30)

- A face's surface species enter its cold start, as an electrode port's did: a cold solve at a face with
  an adsorbate failed or converged by which reaction was listed first (the start balanced the first
  without the surface's μ°, volts off; round 17's fuzzer, 45 cold failures).
- Docs: a tethered couple's k_s = k0/Γ, its α's direction, a whole cell, and the solution's iR.
- Docs: MHC's a° is the concentration (formal) convention; a reactant packing a sub-grid diffuse
  layer's plane under current is outside what the layer covers (1.9e-3 at 89% full); chemical steps
  go at a face, not a port; `bare` isn't symmetric under writing a reaction backwards.
- The myelin demo is drawn against compartmental cables worked out in the page (every arrival within
  1.5 µs); it now settles 400 ms before its first pulse (thin myelin's internodes charge in up to
  ~70 ms), and the speeds its text quotes, taken before rest, are corrected (the nodes' spacing has a
  broad best near 1 mm, not "closer is faster").
- The cyclic voltammetry demo compares cycle by cycle (a thick layer drifts for hundreds of cycles), its
  theory steps on at 16,000 steps a cycle; the text gives k⁰ in cm/s too and the separations by
  Nicholson's ψ (57.5 mV reversible, 80 at ψ ≈ 1), the √v scaling, and what the model leaves out; the
  readout tells a levelled wave from one still rising, and reads peaks by a parabola.
- The action potential demo is drawn against the space-clamped Hodgkin–Huxley equations (GHK currents),
  restarted from each pulse: in the open sea the peak within 1 mV and the upstroke within 40 µs; behind
  the Schwann cells, the gap is the K⁺ piling up in the space. No card in the gallery says "no check on the
  page" any more (the Daniell cell's carries no stamp).
- From a review of the two: the myelin page's speeds are now conduction velocities (the slope of arrival
  times on its cable made three times as long), where they had been 1 cm over the time from the pulse,
  the stimulus's reach included: up to 50% apart (16 to 45 m/s across channel density, not 24 to 43; the
  best spacing near 0.5 mm); the spike dies at 28 wraps or fewer; myelin's ion saving is ~200×, not 10×.
  The action potential page's agreement holds away from threshold only, its residual's cause unclaimed;
  heat block as the loss of all-or-none firing; the periaxonal space's K⁺ and depolarization as between
  spikes, not at rest.

## 1.6.0 (2026-10-30)

- Marcus–Hush–Chidsey kinetics at electrode ports too (`lambda` on a port's reaction), with its
  Langmuir sites; the rate at each node checked against the formula from the levels there, and
  each derivative against differences of the rate. From a cold review of it: `polarization()` gave a
  port's MHC reaction on bare metal with no surface species of its own 1/θ₀ too fast; `describe()`
  printed its α as undefined; a semiconductor's band is refused at a port as at a face.
- A non-ideal electrolyte (crowded, say) beside an electrode starts with the electrode's reaction
  balanced, as an ideal one did: it started at φ̂ = 0, putting the whole drive across the face, and a
  resolved crowded double layer at −0.6 V failed every cold solve that a sweep reached. Cold solves
  there now converge, about five times faster, to the swept state.
- A test's "packed plane's resistance" (5.5e6 Ω·cm²) was the gap between two steady states at
  −1 mA/m², one of them on Frumkin's falling branch, unstable at a held current: its R_dc at rest is
  46.24 Ω·cm², the resolved electrode's to 1e-8, and the dip's branch is now checked held at a voltage.
  The Jacobian test also checks a step of 1e-4 s, where a surface's storage no longer hides its
  reactions' derivatives.
- A worked example, hydrogen evolution through adsorbed hydrogen (demos/hydrogen.html): the Volmer,
  Heyrovsky and Tafel steps, their Tafel slopes, and Parsons's volcano.
- A worked example, a semiconductor electrode's Mott–Schottky plot (demos/mott-schottky.html): n-Si in
  KCl against the exact Poisson–Boltzmann theory, where the line bends (accumulation, inversion, deep
  depletion without holes) or misleads (the solution's share, the circuit the capacitance is read
  through). The templates' Mott–Schottky example now reads on the SHE scale and in series.
- The cyclic voltammetry demo is checked against the same experiment worked out apart from the solver
  (diffusion, Butler–Volmer, the ohmic drop): within 1% of the peak current, the rest migration.

## 1.5.0 (2026-10-29)

- Surface species at a face: `interfaces[f].surface`, beside a metal, in the form an electrode
  port's surface takes (Langmuir coverages on shared sites, neutral), held at the node beside the
  face, with the face's reactions (Butler–Volmer or Marcus–Hush–Chidsey) taking and making them:
  a tethered redox couple, an adsorbate, an intermediate. Their storage, conservation (the steady
  solve keeps their amount), Jacobian, impedance and `polarization()` come with them; each
  solution reports `interfaces[f].coverage` and `.bare`. Checked against a tethered couple's Nernst
  coverages, its relaxation after a potential step (Butler–Volmer and Marcus–Hush–Chidsey: Chidsey's
  experiment), Laviron's voltammogram and adsorption impedance, and a Langmuir electrosorption
  isotherm. Internally a port's surface and a face's are one kind of thing (`model.surfaces`).

- Marcus–Hush–Chidsey kinetics at a face: `lambda` (the reorganization energy, J/mol) in place of
  `alpha`, for one electron to or from a metal. The Marcus rate for each level of the metal's band,
  weighted by its occupancy and summed (Chidsey 1991): Butler–Volmer with α = ½ near the couple's
  level, a Tafel plot that bends as it's driven harder, and a rate that saturates instead of
  running on exponentially; the same k0, still exactly zero at equilibrium. The integral is
  computed by the trapezoid rule, which converges geometrically for it (against mpmath at 30
  digits: 1e-12), and the steady current against the closed form for kinetics in series with
  diffusion (5e-4) and the Frumkin-corrected rate at a diffuse layer's plane (1e-10). `polarization()`
  draws its curves. Not yet at an electrode port, and not between a metal and a semiconductor's band.
  `lambda` under 1000 J/mol is warned of as a likely slip for eV.
- Fixed: `polarization()` beside a diffuse layer used the edge node's concentrations and levels
  where the face's reactions see the plane's, so its rates at the metal's own level weren't the
  solved ones (off by up to 1e14 at a strongly charged face, for Butler–Volmer too). Each
  solution's `interfaces[f].diffuse.left`/`.right` now also gives `draw`, each drawn species' μ̄
  at the plane less the edge node's, which it uses. (Found by a cold review.)
- Perchlorate (ClO₄⁻) in the ion library.
- A worked example, Chidsey's experiment (demos/chidsey.html): ferrocene tethered on gold as the
  face's surface, its rate constant fitted to simulated potential-step decays, against the
  overpotential and the temperature.
- A worked example, lithium plating (demos/lithium.html): Marcus–Hush–Chidsey kinetics as fitted to
  ultramicroelectrode measurements, against Butler–Volmer, with Gerischer's picture of the metal's
  filled states against the ion's.

## 1.4.0 (2026-10-25)

- A diffuse layer below the grid: `interfaces[f].diffuse: { epsr }` gives each strictly neutral
  side of a charged face a Gouy–Chapman layer, its drop one more unknown, holding that side's
  share of the face's charge as its ions' surface excesses (exact for any mixture of ideal ions,
  from the first integral of Poisson–Boltzmann), which every amount, conservation law, transient
  and the impedance count; a face reaction's participant there reacts at the plane, at
  c e^{−zFψ/RT} (the Frumkin correction). Before, the face's charge sat as excess ions in the
  edge cell, and an electrode's kinetics depended on the mesh without settling (ferri/ferrocyanide
  in 1 M KCl, charged at rest: R_dc 56.6 to 47.4 Ω·cm² from cells of 300 nm to 1 nm); now 46.399 on
  every grid, which the same electrode with its double layer resolved (ε = 78.4) approaches as its
  cells shrink (6e-5 at 0.0125 nm). Checked against Poisson–Boltzmann solved in x and the z:z closed
  forms, a closed blocking cell's Stern + Gouy–Chapman charge, drop, excesses and salt balance
  (1e-10), its capacitance in the impedance, and charging by a current of ions over steps up to
  1e10 s. At a membrane with a layer on each side, permeability links run between the planes
  (GHK on the planes' concentrations) and gates follow the voltage between them, so a surface
  charge shifts gating and permeation (against an mpmath answer sheet: 1e-14). On a solution whose
  ions are on a lattice, the layer crowds on the same sites (Bikerman), its plane filling to cMax
  and its neutral species displaced (against the BVP and Kilic–Bazant–Ajdari, and the resolved
  lattice, which converges onto it at second order). What a face reaction takes or makes there
  crosses the layer against its resistance, K_i = ∫ (c_i/c_i(x) − 1) dx (by the same quadrature;
  against the BVP, 2e-10): each such species' level at the plane is one more unknown, below the
  edge's by what its flux needs, exact for a species too dilute to shape the layer, the reactant
  a charged electrode repels. So the current to a repelled reactant rises and falls as the
  electrode is driven harder (Frumkin's dip, within 1.5e-6 of the resolved electrode, where
  leaving it out was 68% high), and an electrode whose plane is 99.7% full of ferrocyanide has the
  resolved one's R_dc to 1e-8 (6% off without it). The docs say where the layer stops: a salt run
  out toward an unsupported electrolyte's limiting current, solutions only a few Debye lengths
  wide. The solution reports each layer (`interfaces[f].diffuse`); the mesh warnings at such
  faces now point to it. A template (docs/templates.md): an electrode's double-layer capacitance,
  its minimum at the potential of zero charge, against Gouy–Chapman–Stern.

## 1.3.4 (2026-10-25)

- A steady solve on a device solved directly waits out slow modes to 1e12 of the slowest
  diffusion time, as documented: past 1e6 of it the pseudo-transient jumped to the direct solve,
  whose failure sent it back to its smallest step, round and round below 70 s, where an
  electron-only layer's traps (1e8× denser than the electrons its barriers let in) fill over
  1e3 s. From a fuzzer of one-carrier layers (400 devices: 1 failure left by 1.3.3, now none).
- Templates (docs/templates.md), each printing its closed-form check: traps in a layer of holes
  alone (pinned contacts as density setters; trap filling exactly p/(p + p₁)), a semiconductor
  electrode's Mott–Schottky plot (N_D back to 1e-4, flat band to 0.1 mV), a concentration cell
  with transference (ideal and Debye–Hückel, to 1 µV). Round 16's agents asked for them.

## 1.3.3 (2026-10-21)

- A terminal behind a resistance, solved cold, finds its load line's crossing by held solves
  first, rather than holding it at its source and relaxing the I R between: that took steps in
  proportion to R (a lit Schottky diode behind 1e5 Ω·m²: 105 s, now 33 ms at any R; 80 fuzzed
  diodes from 0.01 to 1e7 Ω·m²: 1835 s → 34 s, none failing either way). Holding at the source
  remains for several resistances, and where Kirchhoff gives the current.
- check()'s balance called a small real current "equilibrium" where the solve hadn't balanced it
  to round-off: a reverse diode behind 3.2e4 Ω·m², passing 1.3 µA/m² (4e-15 of what its holes
  could carry), its steady solve stalled at Kirchhoff 8e-5 without a warning. Such flows can't
  be told from round-off (which reaches 8e-12 of the scale in the stress devices), so where any
  comes within ε of its scale, balance names the largest instead of saying "equilibrium".
- A layer that can only hold one sign of charge (undoped, with holes alone) started full of its
  contact's carriers: a 100 nm hole-only layer held the anode's 1e27 m⁻³ throughout, 7 kV of
  space charge. With traps in it (h⁺ + T0 = T⁺), every step failed from there and the warning
  said to raise the trap's rate constant, which changed nothing. It now starts with no more
  charge than it holds with a thermal voltage across it, and solves cold (35 voltages, to 5e-14
  of the agent's seeded solves). The trap-free layer: 9 Newton iterations where it took 18.
  The rate-constant advice is now given only where the solve took time steps; where it failed
  from its first, it says to start nearer the reaction's equilibrium. (Round 16's cold agent.)
- From round 16's other agents (Mott–Schottky at Si | KCl, a concentration cell with
  transference, a Koutecký–Levich disk: all matched theory, to 0.02–0.2%): a `'bulk'` contact
  (`ohmic()`) on a layer of one carrier with nothing to neutralise it is an error naming the
  pinned contact, where its solve failed with "nothing specific"; a bath concentration of 0 says
  to give an absent species as a trace; an anchor on a species the library lacks says to list
  it. Docs: a pinned contact sets a carrier's edge density (zeroCharge for a hole barrier); a
  bath's offset puts its reference at V + offset; attaching Debye–Hückel to `aqueous()` and
  choosing `a`; impedance()'s `Z.re[k]`.

## 1.3.2 (2026-10-20)

From two more fuzzers (round 15), aimed at what changed this week:
- A resistance behind another terminal is added in series in the impedance: a floating
  contact's circuit row read its current through a metal (round-off) or a faulty semiconductor
  contact reading, and the response to the measured terminal's voltage, nearly a uniform shift
  of the levels, read its current as a difference of large terms (a Pt electrode behind 3000
  Ω·m², read at the bath: Z − R came out 70.5 for 3070.5; a MOS gate's C fell with its back
  contact's R; a MOS with a channel port read Re Z −10% of |Z| at equilibrium). Floating contacts
  now read at the most accurate cut, and that response through every terminal's shift passing
  nothing. A closed Fe³⁺/Fe²⁺ cell measured at a contact at I: 0 gave NaN; a singular
  factorisation threw a bare Error.
- A statistics model refusing a state (Debye–Hückel past its range) fails the solve or transient
  and says so, where it threw uncaught or said "nothing specific"; and Debye–Hückel's limiting
  law (its default) between baths, with no c0, no longer throws from the cold start.
- Terminals behind a resistance: a cold solve holds them at their source (or, beside terminals
  driven by currents, at V_src − I R, Kirchhoff's I) and puts the resistance back, or finds the
  load line's crossing by held solves; every floating terminal starts level with the held one.
  Cold solves behind resistances that failed (a Schottky diode behind 7 Ω·m²; a silver cell 16 V
  behind R) converge; some extreme cases still fail, loudly (ROADMAP).
- A transient that fails at its first step from c0's layout says to solve() first.
- Docs: taking a resistance off a terminal (`R: undefined`).

## 1.3.1 (2026-10-20)

- The impedance at a terminal driven by a current is now measured as its input impedance read
  the held way (δV = 1, Z = 1/δI): read through its own circuit row it was a barrier's or a
  metal's round-off, silently (a reverse-biased diode's contact 4.3% off dV/dI, a Schottky
  contact's Re Z −32 for 1282, a GaAs junction not passive). Held and driven now agree.
- An electrode on a metal of many cells, its current read at the contact: that reading's error
  estimate now counts the metal's current unknown's own round-off (G Δη to a huge G), so a cut
  through the solution reads it instead (a platinum electrode behind a Stern layer gave Z at 1
  nHz 8–20% off dV/dI, the same value on every grid); and the regions' uniform shift no longer
  moves a metal's current unknown as if it were φ.
- A steady solve from a cold start no longer starts from the faces between strictly neutral
  regions set to their t = 0⁺ equilibrium (since 1.2.3: it left a region 2 V off its face and
  some solves failed); a transient's first step still does.
- With no terminal held (one driven by a current, the other behind a resistance), the driven
  one starts level with the resistance's source; it started at NaN, and a metal contact's
  electrons asked for a c0 a conductor can't be given.
- A port's area under 1 cm²/cm³ is flagged as a likely unit slip; and the docs gain a blocking
  electrode's recipe, a port's zeroCharge frame, cMax from an ion's size, and the grids an
  impedance needs.

## 1.3.0 (2026-10-20)

- The impedance at a floating terminal that alone feeds what it charges (a MOS gate at open
  circuit, driven by a current) counted its current twice: its capacitance came out exactly 2×
  dQ/dV. It's now read by the change of that charge at every frequency, as time steps read it.
- A terminal behind a series resistance, measured at another, reads the current the others pass
  by Kirchhoff from their voltages: through a metal gate behind 1 kΩ·m², the back contact's Z
  was the round-off of the metal's huge conductance (Re Z −2.7 Ω·m² for 1000; 0.37% off behind
  0.01). Exact now to the solves' accuracy.
- `impedance()` returns `relError`, each Z's estimated error relative to |Z|, and warns where a Z
  isn't resolved (over 1%) or Re Z is under a tenth of its error: far below a capacitive
  device's relaxation almost no current flows, and blocking electrodes at 1e-4 Hz read Re Z 1e4
  times too large without a word. A frequency of Infinity is refused, where it returned NaN.

## 1.2.9 (2026-10-20)

- A steady solve on a device that goes by time steps (an amount no steady row can keep: a species
  that moves in only part of where it is, reacting) could report converged with that amount
  wrong: a closed Y + Z came out 1e8 times too large when a species with D ~ 1e-22 m²/s set the
  time scale, since a step that long holds the amount only through a storage term below
  round-off. Each such step is now checked against the amount, and one that moves it fails
  (the ramp then gets there in shorter steps, or the solve fails and says why). A material that
  no region uses no longer sets the time scale.
- A held-voltage solve after one at a current no longer ramps from the current's value as if it
  were a voltage (a diode solved at 50 A/m², then at −40 V, failed); and a steady solve that
  fails leaves where the state was solved as it was, so the next solve doesn't ramp from
  voltages it was never at.
- A terminal floated after its open-circuit search keeps what immobile species hold at each node
  (it held them at zero for that solve: right in the end, at 6× the cost).
- A steady solve that fails because a reaction is too slow for it to wait out (beyond ~1e12 of
  the slowest diffusion time) now names the reaction, where it said nothing specific.

## 1.2.8 (2026-10-19)

- Eddy mixing in a crowded solution (non-ideal statistics) now mixes concentration: in a
  neutral solution every species' mixing flux is −D_mix ∇c, as eddies carrying parcels of fluid
  give, where it was D_mix times the thermodynamic factor (2.1× too fast for a neutral species on a
  lattice a third to two-thirds full, 3–19% for a stirred salt). Its mobility is the statistics' K = ∂c/∂ζ in
  place of diag(c), still current-free and exactly zero at equilibrium; second order on the
  grid between crowded nodes, and unchanged (exact) where statistics are ideal. Its Jacobian
  needs K's slope, taken by central differences of the statistics model.
- A port's window holds exactly `to − from` of exchange, electrode and capacitance on any grid:
  each node whose box reaches into it takes the part of its box inside. Each node inside took its
  whole box before, a half cell past each end (25% too much for a 0.2 µm window on 0.05 µm cells;
  up to 27% in the tests; a cold review of `src/boundaries.js`). Windows covering a whole region
  are unchanged. A window between two nodes is now allowed (it was refused), except for a held
  level, which holds the nodes inside.

## 1.2.7 (2026-10-19)

The equations' assembly moves out of `src/solver.js` into `src/assemble.js` (the rows'
conventions), `src/regions.js` and `src/boundaries.js`, each with a contract at its head (every
solve bit for bit as before). Two cold reviews of them found:
- Flow toward −x past a cell Péclet number of ~710 gave NaN fluxes and failed to solve (the
  Scharfetter–Gummel weights underflowed and overflowed, 0·∞); toward +x it was exact. Past a
  drift of 300 thermal units the flux is now taken from its downstream end, the same flux: exact
  either way, ideal or crowded, and in a face's permeability and the one-way fluxes too.
- A terminal's current read from rows another terminal's voltage reaches (a contact's from its
  end box, with a port's window in it; a held level's from the rows it replaces) carried no
  ∂/∂V of the other: Newton took up to 2.3× the iterations, and the impedance, which didn't
  read those terms either, came out 23% below the steady dV/dI at such a contact (now equal to
  7 digits). And a bath's held level kept a port's ∂/∂V in the row it replaced (the impedance
  3e-5 off; Newton 1.4–1.6× the iterations). This was also the law sweep's last open
  disagreement: a capacitive contact beside a membrane capacitor lost K⁺ in transients in
  proportion to the tolerance; now its transients settle on the steady state to 1e-14 V in a
  third of the steps, and the sweep's 870 devices give 648 agreeing (607 before), 87 transients
  failing (115), none differing (13). With them right, a floating electrode started 1.7 V
  from its surface's balance (Argon's law8) now solves steady from its start, keeping its sites
  and charge; advance() still refuses that start, saying why.
- SRH whose carriers share a statistics model (lattice, Debye–Hückel) had its derivatives off
  by 8–20% (each carrier's excess potential taken as depending on its own concentration
  alone): 20 Newton iterations for 12. They're exact now, for any statistics.
- Contract and doc wording: eddy mixing gives −D_mix ∇c for a dilute neutral species (a
  crowded one's carries its thermodynamic factor); a few comments had ∂ζ/∂ln c backwards.

## 1.2.6 (2026-10-19)

Newton's iteration moves to `src/newton.js`, with a contract at its head (every solve in the
suite bit for bit as before). A cold review of it found:
- Time steps accepted on solves that had lost a mode. Where the factorised solves can't see a
  level (a MOS capacitor's inversion layer, its electrons reaching the back contact only by
  minority diffusion), Newton took the plain updates' convergence for the step's, and neither
  they nor the residual showed the level off: a gate step's charge ended 3.4e-5 off the steady
  one (now 4e-10), and a floating gate at rest drifted 8.5e-5 V by 1e5 s and took 63,000 steps
  to 1e7 s (now 1e-14 V, in 7). A device whose refined solves show such a mode is refined from
  then on; a few scheduled probes look for one that never stalls Newton. Strictly neutral
  transients, which have one too, come out closer (accepted steps up to 1.7e-5 thermal units
  off, now 1.9e-6). The open roadmap item on that drift is closed.
- The islands' second round ran at equilibrium on round-off currents (two iterations of six for
  nothing), and on a solve that began with the islands' rows in, it ended with them marked out.
- A steady solve failing its residual check recorded no conditioning for its message, and
  blamed a perturbed pivot that wasn't there.

## 1.2.5 (2026-10-19)

The cold start moves to `src/start.js`, with a contract (every solve bit for bit as before). A
cold review of it found:
- A floating electrode behind a resistance started where its reactions pass no current, not
  what the circuit says, and both solves failed for R ≤ 10 Ω·m² (iron in acid). It starts there.
- A strictly neutral region whose c0 leaves a charge no held level can balance started absurd
  (Cl⁻ at 1e26 mol/m³), and the transient failed saying something else. It says so, and what to
  change.
- A species fed by a contact's conductance or exchange link asked for c0, as if fed only by
  reactions. It starts at the link's outside level.
- A metal beside a semiconductor was shifted as if it were an insertion host: its start read
  −1.9e6 A/m² through a gate that passes none.
Six more starts, needlessly far off but absorbed by the first step, are in the roadmap.

## 1.2.4 (2026-10-19)

The time stepper moves to `src/timeSteps.js`, with a contract of its own (every solve in the suite
bit for bit as before). A cold review of it against that contract found:
- A step that failed left its start-of-step values changed, and a solution read after it gave
  a contact's flux wrong at the same state (a host emptied by its current: 8× off). It now leaves
  the state as it found it.
- A source's breakpoint just past the time asked for (a square wave's edge at
  0.7000000000000001) took `advance(0.7)` to it, and the next frame's `advance(0.7)` said it did
  nothing. It stops at the time asked for.

A transient or a steady solve that fails from a violent start says so, and how to start in
equilibrium instead: a floating double layer, uncharged, 0.1 V or more from the equilibrium of an
ion link or an electrode's reaction beside it (an electrode whose starting coverages balance its
reactions 1.7 V from where it starts, say). For a transient, `solve()` first, then `advance()`;
where the solve fails too, hold that terminal at a voltage, `solve()`, then let it float.

## 1.2.3 (2026-10-18)

Two strictly neutral regions whose `c0` leaves the face between them out of equilibrium (a
different fixed charge or immobile ion on each side) start with that face in equilibrium, as it
reaches it at t = 0⁺: its two nodes share the ions it passes, each one's amount kept. The first
step, made to take that jump, had met an exactly singular pivot, and the transient failed at
t = 0 (two of the law sweep's devices).

The Jacobian test now covers islands, long steps that read a law by its change, and electrodes'
surfaces and capacitances in time steps; tools for checking the core: `npm run fingerprint`
(every solve's state, before and after a refactor) and `tools/check-hook.js` (the laws' cheap
invariants, in any run).

## 1.2.2 (2026-10-18)

The steady system's conservation laws now live in `src/laws.js`, found from the device's structure
alone, with a contract at its head (what it reads, what it returns, what must hold;
[internals](docs/internals.md)). A cold review of that module against its contract found five
more laws kept wrongly, each now fixed and in `test/laws.test.js`:
- An immobile species linked across a face was kept node by node, though the face carries it
  between its two nodes (solve() left them at 1 and 0.1 for the transient's 0.4 and 0.4).
- Two node-by-node laws could take the same row, and one was lost (an immobile S⁺ with
  S⁺ + A(ads) + e⁻ = B(ads): θ_A settled at 1 for 0.3). Their rows are chosen by elimination,
  node by node.
- An immobile ion that a port at no current links was kept both node by node and in the port's
  circuit row, and the port's I = 0 was lost (0 V for −1.42 V).
- Two laws through what a capacitive contact at no current passes: the second left out the
  contact's charge, and the solve failed. The charge is kept once, in a circuit row, as an
  electrode's is.
- A capacitive contact behind a resistance: time steps reading its current by the change of
  what it passes left out its charging current, and failed. It's read by the flux.

A law that no row of the steady system can keep is set aside, and the steady solve goes by time
steps instead, where before it was dropped.

How the laws enter the Newton system (each evaluated on the state and written in place of the row
it takes, and the bordered solve that holds the dense ones aside) moves from the solver to
`src/lawRows.js`, with a contract of its own; every solve in the test suite comes out bit for bit
as before. A cold review of it against that contract found one slip: a node-by-node law's row, in
the window of an electrode at no current, kept the port reaction's ∂/∂V from the row it replaced.
The answer was right (the residual was), but Newton took an extra iteration to it.

## 1.2.1 (2026-10-18)

Three more conservation laws a steady solve kept wrongly, found the same day (two by Gemini 4
Argon's third round, one by a new sweep), each converging where a long `advance()` doesn't go:
- Two contacts at no current passing an ion, one a capacitor: the law kept only the charge of
  the contact whose circuit row it took. It keeps every feeding contact's now.
- A charged immobile species: at the nodes where nothing touches it, its steady balance is
  0 = 0, and its level stayed put while φ moved, so its concentration didn't (S⁺ fell to
  e^{−0.2/V_T} of itself with the bath moved 0.2 V, and an electrode settled 19 mV off). Those
  nodes now hold their concentrations.
- An immobile species adsorbing on an electrode spread over part of its region: its local law
  (S + Γaθ where the electrode is, S alone elsewhere) needed the two to cover the same nodes,
  and was dropped.

`npm run lawsweep` (tools/lawsweep.js) builds 810 small devices from these edges and compares
each steady solve with a settled transient; see docs/reliability.md. The law code names its
column spaces rather than doing arithmetic on raw indices.

## 1.2.0 (2026-10-18)

Fixes from a third outside review by Gemini 4 Argon: a breadth-first pass that flagged 35
things, each checked here, then a pointed hunt for steady states that drop a conservation law.

Wrong answers, fixed:
- **Steady states that kept the wrong amounts.** A steady solve replaces one redundant row per
  conserved combination with the combination's amount; seven combinations at the edges of that
  bookkeeping were dropped or weighed wrongly, each converging where a long `advance()` doesn't
  go: a floating electrode whose adsorbates gave it electrons (−53 mV for −37.8); two floating
  electrodes sharing a closed ion (1.3 V for −0.65); adsorbates reacting with a closed ion (the
  sites' total 0.125 for 0.3); a capacitive port or contact at no current passing an ion (the ion
  kept without the capacitor's charge, Q/F); an immobile species that adsorbs (a coverage added to
  a concentration without the sites per volume, Γa); and a face reaction making an immobile
  species beside a floating electrode (its rate said twice, the electrode's I = 0 lost). Each
  device is now a test against the transient.
- A face reaction's affinity at a contact took +Σνη where every other one takes −Σνη, so a
  reaction with a fixed participant could be held at equilibrium when it isn't: a face ran 3×
  too fast.
- `henderson()` returned 0 when the two solutions conduct equally; it's the limit, −V_T Σ z D Δc
  / g (8.56 mV in the example, beside Planck's 8.66). An empty solution is refused by both
  formulas.
- `trap()`'s midgap n₁ used √(N_c N_v e^{−(μ°_h − μ°_e)/RT}), not the sum: invisible with the
  library's materials (μ°_e = 0), 1.1% in a diode's current with φ's reference moved 1 V.
- `live()`: a change whose ramp passes through an invalid state (a bath neutral at both ends but
  not between) failed without trying the fresh solve that works.
- `ghkCurrent()` was NaN past u = −710; it's finite everywhere.
- The nerve demos dropped each call's first step (the trace is that call's own steps, all of
  them): myelin.html kept one in eight. And propagation.html paired the wrong spikes when two were in flight (17.7 m/s for 3.90).

Additions: grids take `hLeft` and `hRight`, as the types said; a solution says its `geometry`;
`themeColor()` takes φ's role. The types (`types.js`) now cover gates, permeability, SRH and
saturating face kinetics, baths on contacts and ports, and the solution's flux, D, T and rates.

Sharper errors: `combine()` given trap()'s whole result, a `bath()` option typo, a species on
both sides of a face equation, an unbalanced half-reaction's level, `hodgkinHuxley()`'s `g` and
`names` typos, `perovskiteCell({ light: -1 })`, `hysteresis()` with a turn outside the trace,
`themeColor()` with no such role, `speciesRole()` of a neutral or absent species, and
`particles()` off a plane (its fluxes per device, its amounts per area). A Debye–Hückel
composition that doesn't converge says so, and a partly given one inverts by Newton.

Smaller: `check()` gave two grid items with `order: false`; `describe()` printed α undefined;
a negative-time breakpoint stalled; the demos' readouts follow a slider while it's dragged, a
`?t=` link plays live after a restart, the particle loops rest offscreen, and cell.html and
axon.html take water's 25 °C data as their own temperature's, having checked that only D counts
there and moves nothing shown.

## 1.1.1 (2026-10-16)

Fixes from a second outside review by Gemini 4 Argon (in Antigravity, running its own scripts),
each finding rerun and checked before it was taken.

- The impedance with non-ideal statistics (Fermi–Dirac, lattice, Debye–Hückel, regular
  solutions) lost its small currents to round-off: those regions' storage and fluxes were
  assembled directly, where ideal ones are kept in difference form for an exact J·v, and their
  segments weren't cuts where the current could be read. A Fermi–Dirac MOS capacitor in
  inversion, its surface only 0.03 N_C, had Re Z = −10.8 Ω·m² against its Boltzmann twin's
  +2870, and its low-frequency step two decades off; it matches to 0.2% now. A blocking
  electrode in a crowded electrolyte had a negative real part at 1 mHz; it's positive, and a
  lattice gas with a vast site density matches ideal ions to six digits in Im Z.
- `aqueous()`'s water says its data are 25 °C's (`T: 298.15`), so a device at another
  temperature warns, as one with 300 K silicon does: its μ° (so K_w, ~6× off at 6.3 °C, and
  electrode potentials), permittivity and diffusivities don't hold there. Scaling them is on the
  roadmap.
- SRH with Fermi–Dirac carriers split their degeneracy evenly between n₁ and p₁ (or, with a
  given n1, put it all on p₁): a degenerate n⁺ region's γ_n reduced its holes' emission too.
  Detailed balance scales each carrier's by its own γ = 𝓕₁/₂(ζ)/e^ζ, and now so does the rate;
  the product n₁p₁ = n p e^{−a} was always right. It hardly changes a device (where a carrier is
  degenerate, it outnumbers n₁ by far). The rate also stays finite for a quasi-Fermi split past
  ~709 kT (e^{−a} overflowed), though no device we tried gets near one: a diode reverse-biased
  to 25 V keeps its split under 30 kT, generation refilling it.
- Conserved combinations came from eliminating the stretches in listing order, so a trace
  species could come out added to an abundant one: A + B ⇌ C with B at 1 M and A and C at
  1e-14 mol/m³, listed B first, gave B + C and A − B, where A + C was lost to round-off, and the
  solve didn't converge or converged with A + C 65% off. They're eliminated by starting amount,
  least first, then by name, and give the same combinations in any listing.
- The extra precision kept for each level (its low part, `uLo`) never reached a contact's row
  or a flat stretch's: they computed u + uLo − target, and u + uLo rounds to u. They subtract
  first now. An electrode at open circuit with a fast couple and a slow one (round 11's F5),
  whose steady states were 4 mV apart by the species' listing, now gives the same in both,
  its ledger closing to 4e-16. check()'s order test is now tested on a solve made to differ.
- A double layer across more than ~360 thermal voltages (9.25 V at 25 °C, in a crowded
  lattice-gas electrolyte) didn't solve, and its warning didn't say why: its co-ion, crowded out
  to ~1e-310 mol/m³, made a row whose largest entry was subnormal, and scaling the row by that
  entry's reciprocal overflowed to Infinity. Rows are divided by it now. The same layer solves to
  12 V and beyond, past where the co-ion underflows to zero.

## 1.1.0 (2026-10-16)

- `semiconductor(name, { T })` takes a temperature, 150 to 500 K, where it was refused: the gap
  moves by Varshni's shift from 300 K, N_c and N_v as T^1.5, and the mobilities by
  lattice-limited power laws (light doping), with D = μkT/q at T. At 300 K, or with no T, it
  returns the table exactly, as before. Checked against a silicon cell's open-circuit voltage,
  which falls 2.14 mV/K at 300 K, within Green's dV_oc/dT = −(E_g0/q − V_oc + γkT/q)/T for its
  transport's γ (it implies γ = 1.67, against 1.66 from its two parts of J_0).
- The kit's `trap()` writes a trap level that holds charge: its two states as immobile species,
  filled and emptied by capture, from the `srh` law's `{ tauN, tauP, n1 }` and a density. In
  steady state it recombines at the same rate, and its charge is in Poisson's equation, which
  `srh` leaves out (checked against n = N_D − N_t n/(n + n₁) for acceptor-like traps
  compensating donors, and the donor-like mirror). Explicit traps always worked; nothing in
  llms.txt said how.
- A material may carry the temperature its data are for, `T` (K), and `semiconductor()` always
  sets it (300 K by default). A device at another temperature now warns, in its solutions'
  warnings (so `check()`) and in `describe()`, naming both temperatures and the cure. Before,
  a device at 350 K on 300 K silicon had an intrinsic density 36% low with no word, and one left
  at the default 298.15 K, 13% low; `set({ T })` changed kT but not the data. To change T on a
  live device, `set({ T, materials: semiconductor('Si', { T }).materials })`. `trap()` takes its
  material's T. Hand-written materials without `T` are taken as written, as before.
- `describe()` lists the definition's own warnings too (the temperature one, an unresolved
  starting profile, a statistics model's conventions), as every solution already did.
- Error messages show the value given: a T of NaN or Infinity said "got null", and a string
  where a number belongs is named as one (`got "350" (a string)`). `build()` checks its `T`.
  A conductor material now refuses fields it doesn't take, as other materials do.
- A failed steady solve's warnings say why it failed, and leave out those judging a solution's
  accuracy (the grid, double layers, space charge at a contact): the state it stopped in isn't a
  solution, and a diode driven at a current of the wrong sign, stopped at 26 V, came with two
  spurious "space charge reaches the contact" warnings.
- `check()`: two bulk reactions with the same equation (radiative and SRH recombination, both
  `e- + h+ = 0`) were merged into one ledger term; each now has its own, named by its place.
- Docs: where N_c and N_v live in a material, χ in eV throughout, the device's 298.15 K default
  against the table's 300 K, a diode's J₀ ∝ T^(4−γ) e^(−E_g/kT) and its Arrhenius slope, junctions
  that fade when n_i passes the doping, and a recipe for an alloy (AlGaAs from GaAs).
- llms.txt: the junction template is a short diode (its Shockley check takes the quasi-neutral
  widths, not L), and the plot module draws profiles in x, not I–V curves.

## 1.0.1 (2026-10-13)

Fixes from an outside review of the physics and numerics by another model family (Gemini 4
Argon), each finding checked by a script before it was taken. Nothing in the API changes; the
surface-kinetics fix changes the rates of reactions with surface species that don't run only on
bare metal, which were wrong.

- A charge-free dielectric between strictly neutral (ε = 0) electrolytes, a film between two
  baths, had φ undefined: no solve, and φ NaN in the film. An ε = 0 region with ions now fixes φ
  across a face that isn't neutral, as a conductor does, and the film charges as a capacitor.
- A contact exchanging only a neutral species counted as passing current, so it could be the
  voltage another terminal's current drive was read against, and the solve then failed without
  saying why. It's refused at construction now.
- A gate contact at open circuit (`I: 0`, capacitive) started at 0 V rather than at its
  zero-charge level, so `solve()` kept the charge of that difference: C·1 V on a gate beside p-Si,
  the silicon inverted at open circuit. It starts uncharged now, as a floating port's capacitance
  did.
- Surface species' kinetics are Langmuir throughout. The Butler–Volmer prefactor took each at its
  activity θ/θ₀, so a reaction that needs no free site sped up as the surface filled: an adsorbed
  couple `'Oads + e- = Rads + Cl-'` converted 76× faster for ninefold coverages, where Langmuir
  gives 9×. Each now counts at its coverage θ, and a reaction's transition state holds the bare
  sites it fills (θ₀^m forward, θ₀^(m−Δ) back). `bare: true` keeps its meaning, a reaction that
  needs bare metal, and the passive film behaves as before; on an adsorption reaction it's no
  longer needed. A reaction with surface species and no `bare` runs at a different rate than in
  1.0.0. Equilibria are unchanged.
- A port holding an ion over a window that ends at a contact blocking it: the contact put the
  end node's deferred ion storage into the port's held-level row, pulling the level off (16 mV
  for 50 on a 1 µs step) and reporting a flux through the blocked contact. That ion's row is the
  port's now, storage and all.
- `impedance(f, { profiles: true })` gave numbers for concentrations inside a metal, where a
  solution has NaN.
- docs: a velocity link's flux is v c (e^(Δμ̄/RT) − 1), which is v (c_eq − c) only for dilute
  species.

## 1.0.0 (2026-10-13)

The API is stable from here. 1.0 was aimed at its likely users, coding agents asked to simulate
something or build a demo: getting a correct result on the first try, and noticing when they
haven't. Two rounds of agents built demos cold from llms.txt alone (a pn diode, a battery, an
impedance page, a solar cell, a cyclic voltammogram), each checked against theory (to 1% or
better, the impedance to 0.4–5%, where circuit theory leaves out migration), and what they tripped
on is fixed below.

- Every option name is checked. `solve()`, `step()`, `advance()`, `impedance()` and every kit and
  plot helper refuse an option they don't take and suggest the one meant (`advance(t, { dtmax })`
  ran at the default step size; `bandDiagram(sol, { engery: true })` drew the other picture). A
  misspelt contact in `set()` after a solve was accepted, ignored and kept; it's refused now.
- `check()`'s balance called a diode passing 0.1 A/m² "equilibrium": flows below 1e-8 of D·c/L of
  the majority carriers were taken for round-off. Flows that balance, as real ones do and
  round-off doesn't, now count down to 1e-20 of it.
- `hodgkinHuxley()` requires `T`: its rates scale with it, so it must be the device's (their
  6.3 °C under a body-temperature device doubled a spike's peak, silently).
  `semiconductor(name, { T })` is refused (the data are for 300 K).
- `impedance()` returns the steady state's `warnings` too.
- A face reaction beside a strictly neutral edge cell that holds the face's charge is warned of
  past a 1% shift: a Frumkin effect set by the mesh, which refining makes worse (an electrode's
  R_dc fell 16% from h = 300 nm to 1 nm, silently until ~3 nm).
- A floating port wired to an insertion host's carrier starts at the host's OCV, so a reading
  before the first step (or after a failed solve) means something; it read 0 V.
- An OCV curve too flat for its interpolation (a plateau) says what passes instead of "add
  points".
- llms.txt: a battery-particle template (a sphere discharged at two rates, against the quasi-steady
  profile), and notes found missing by agents building demos cold; repeats cut. Its six
  specialised templates (Schottky, thin-film transistor, corrosion, voltage clamp, action
  potential, axon) move to docs/templates.md, so llms.txt (~20k tokens) fits an agent's
  single read.
- Toward 1.0, the exports are only what's documented. `driftlet` no longer exports
  `BlockTridiagonal`, `bernoulli`, `bernoulliDerivative`, `buildGrid`, `gradedCells` or
  `normalizeDevice`, and `driftlet/kit` no longer exports `parseEquation` or `stoichiometry`.
- A solution's `gates.left/right` (the charge on a gate or Stern plate at a capacitive contact)
  is now `plates.left/right`: `gates` are a membrane's channel gates everywhere else.
- `advance(t)` read as a duration says so: called with a time already passed (or reached, outside
  an animation's `budgetMs`), it warns that t is absolute, rather than silently doing nothing.
- A grid of more than a million cells is refused at once, with the region and its length. A
  length in µm given as metres (`layer('Si', 1)`) used to build a grid of 1e8 cells, silently,
  until memory ran out.
- `build()` says what to write when a contact holds a carrier its layer lacks: `ohmic()` on a
  metal, whose default holds h⁺ too, now asks for `ohmic(V, ['e-'])`.

## 0.16.4 (2026-10-12)

- Steady solves depend less on the order species and reactions are listed in. A pivot that was
  round-off alone without being exactly zero (strictly neutral water whose level only the fast
  couple at its far face held: 7e-32 in one listing, 3e-16 in the other) scaled all that followed
  by 1e31, and the solve failed in that listing only; such pivots are now perturbed and refined
  like exact zeros. Which balance row a reaction's equilibrium stands in for was picked by where
  its species were listed, and an electrode's two couples solved in one listing and failed in
  another; the rows are now the same in any listing, the slowest reaction first. Of 600 random
  reacting cells, those that converged in only some listings or to different states fell from
  11 to 8. Devices with electrode ports remain at ~10%, much of it a second steady state (see the
  roadmap).
- `check()` solves the device again with its species listed in reverse, and fails where the two
  differ: one of them isn't steady, though its solve converged.
- `check()`'s balance fails where the solve left a reaction stuck (one sign of affinity wherever
  it acts) rather than call it equilibrium.

## 0.16.3 (2026-10-12)

Mostly found by round 11 of agents trying what's new cold (batteries at rest, slow couples and
mixed potentials, floating and resistive gates, an invariant fuzzer), whose results otherwise
matched theory: relaxed GITT voltages to 1e-9 V, Wagner–Traud mixed potentials to 1e-5 mV.

- A battery at rest steps out to any time. Each step's first guess extrapolated an insertion
  host's φ̂ too, a gauge that nothing pulls back, and through steps that double it ran off
  geometrically (1e11 thermal units by 1e5 s), until the levels measured from it lost their digits
  and every step failed (from 1e5 s at tol 1e-6, 400 s at 1e-8). It now reaches 1e9 s at any
  tolerance, the voltage at its hosts' OCV difference to 1e-12 V.
- A face reaction that alone changes what nothing else feeds (Ag⁺ in a closed solution, beside a
  faster couple on the same electrode) is held at equilibrium in steady solves by its affinity,
  not its rate, so it's right at any k0. At k0 1e-20 the rate was lost to diffusion's round-off:
  the solve settled where silver wasn't (−0.4661 V for −0.5004), silently, and 1e-15 to 1e-18
  failed. That covers an electrode at open circuit feeding a closed pool too (78 mV off before),
  and a couple whose species also complexes.
- A bulk or electrode-port reaction a steady state needs at equilibrium, too slow to see, is
  warned of rather than passed off as steady (a slow complexation had kept its starting
  composition, K = 0.1 for 7.5).
- A steady solve converges only where its residual is small, not just its update. A pivot that
  cancelled exactly, or a factorisation that lost a reaction's row, left a rate row unsolved
  under a small update: one couple written twice on an electrode at open circuit sat at 0.7293 V
  for 0.6906, silently, and in one species order only.
- `advance()` integrates short calls late in a run. It skipped any remainder under 1e-10 of the
  absolute time as round-off: a 0.01 s GITT pulse at 1e9 s was skipped whole (the time moved,
  nothing else did), and from 1e10 s a pulse train lost 17% of its charge.
- A floating terminal reports what its circuit passes, exactly: a gate behind R read its current
  as the flux into its metal, 1.5e-4 off wherever Newton stopped an update early.
- `set({ contacts: { left: { I: 0 } } })` on a contact `{ V, R }` drops the resistance too (it
  threw).
- A time step that fails says what usually does it, most likely first: a host or surface at its
  limit; an electrode at open circuit with no double layer, held only by a slow reaction (give
  its face a capacitance).

## 0.16.2 (2026-10-09)

- A terminal driven by a current that alone feeds what it keeps (a floating gate's metal, a
  host's electrons behind an open circuit) reads its current in a time step as that amount's
  change, where that's the quieter reading. A floating gate at rest took 5000 steps per 100 s,
  half rejected, its charging current lost below its metal's round-off (it now takes the 44 a
  held gate does); a closed host at open circuit drifted from its charge (to 0.3995 V from
  0.4 V by 1e10 s), and its steps failed by 1e14 s. A terminal behind a resistance reads its
  current the same way: a gate charged through one was 0.9% off its RC response, silently, and
  took 3280 steps for 5τ, half rejected; it now follows backward Euler's exactly, in 60.
- A steady solve from a transient's state that Newton can't take goes on as a cold device would,
  from the layout for its drives: a lit MOS capacitor a nanosecond after its gate jumped failed
  where a cold solve takes 27 iterations; it now takes 32. A continuation no longer starts from
  the last steady solve's voltages once a transient has moved the state.
- `set({ grid })` carries the state over, interpolated onto the new nodes, where the regions
  and terminals are the same: a floating gate kept nothing of its charge through a regrid.
- A solution warns of a species denser than any material (1e6 mol/m³): a contact holding one
  ion at a level far from its neighbours' held it at 1e37 mol/m³, its currents then reading
  1e28 A/m², with no warning.
- A species that can't move on either side of a face (D = 0: trap states) is blocked there by
  default. Crossing freely, its two edge boxes were held at one level, whatever flux that took:
  two regions' traps mixed, and steady solves failed.
- `check()` leaves a contact that blocks a species out of that species' ledger: the flux it read
  there was the end box's own imbalance, and counted as a source it had balanced the books of a
  state that wasn't steady.
- The stress test solves each case again with its species listed in reverse, and has a family of
  reacting solutions in several regions, with an electrode at no current: before 0.16.1's fixes
  it failed 237 of 1496 checks.

## 0.16.1 (2026-10-08)

Found by a round of agents trying the new steady solves cold (GITT on an insertion host,
floating gates, closed thin-layer cells), whose results otherwise matched theory, a closed
battery's rested voltage to 1e-11 V:

- A steady solve of a device driven by a waveform read it at its pseudo-transient steps' clock,
  where that ramp ran: a triangle wave's steady state came out at its value seconds later (1 V
  instead of 0), silently. It's read at the present time now.
- A level held flat (a species reaching one contact alone) is flat exactly, every node at its
  first's. Flat only to round-off after a jump, a MOS capacitor's bulk holes, behind a floated
  gate with the back contact jumped to −6 V, had read as a current 1000 times the true leakage,
  silently: the terminal currents didn't add up.
- A film whose ions are all given by `c0` starts its electrostatic potential balanced against
  its electrode's surface species too. An adsorbed couple had started 1.4 V off: cold solves
  failed or took the pseudo-transient ramp, and `advance()` from the start stalled.
- An insertion host's occupancy is inverted exactly on a steep tabulated OCV (a 60 mV step over
  Δx ≈ 0.1): the root solver zigzagged across the step's inflections, ran out of iterations at
  points that weren't roots, and time steps failed down to 1e-14 s.

A second agent compared steady solves with long transients across random devices, and found two
more, both silent, both now matching to round-off in every species order:

- Conserved amounts overlapping (two complexations sharing a species, A + B = AB and
  A + C = AC) could stand in for rows that weren't independent, one balance said twice and
  another not at all, depending on the order the species were listed in: c_A 7% off, a phantom
  flux through a contact that blocks it, an I = 0 terminal passing 20 A/m². It hit 8–13% of
  random reacting multi-region devices. The rows are chosen by elimination now.
- An electrode port at no current whose reactions use up a closed ion (M⁺ + e⁻ = M(s)) keeps
  that ion together with the charge on its capacitance (or alone, with none). Unseen, the steady
  solve had no law for it and landed anywhere: c(M⁺) 2.2e8 mol/m³ where it's 10.

## 0.16.0 (2026-10-08)

The steady solve, reworked around one idea: every row it changes from a time step's is a sum of
balance rows, written out exactly (a conserved amount, a level held flat, an island's balance),
with its conservation laws now worked out under the terminals' drives. [Numerics](docs/numerics.md#steady-state)
describes it that way now.

Silent wrong answers, fixed:

- A closed battery at open circuit keeps its state of charge: a cold `solve()` had converged to
  another of its steady states (4.145 V where its `c0` said 3.958 V). What a terminal driven at no
  current alone feeds is conserved, at what the state holds when the solve begins, so after a
  transient the steady state is where that transient relaxes. An insertion host starts with its
  ion level at the electrolyte's (its φ is a gauge), so the floating terminal of a closed cell
  starts at its OCV, and transients from `c0` run at any current (the agent guide's workaround is
  gone).
- Adsorbates on an electrode that only turn into each other keep their total on every site; such
  a device had failed to build.
- A MOS capacitor's back contact moved under its biased gate: where its carriers recombine (so
  weren't held flat), its inversion layer couldn't follow through a scarce-minority bulk, and of
  500 random MOS capacitors 38 failed and 5 converged to a gate charge up to 2× off. Species that
  react only among themselves, each reaching the same one contact and nothing else, are now held
  flat at its levels: in a steady state they're at equilibrium. The stress test moves the back
  contact now too.

New:

- A gate or a capacitance left floating (`I: 0`) keeps its charge in a steady solve, where it
  threw. Driven at a current, a terminal that only stores what comes in (a gate, a host filling)
  makes `solve()` fail at once with a warning saying so, rather than throwing or marching a held
  voltage 20 V each way.
- Steady solves go direct (rather than through huge time steps) for a floating metal (its amount
  the charge on its faces), and for trap states holding a closed population's electrons.
- A blocked ion's level is held flat across faces too: a closed zinc cell past its limiting
  current, its electrolyte in two regions, failed at 0.9 V and now solves as one region does.

## 0.15.1 (2026-10-08)

From a further round of cold agents (an ion-selective electrode, a diode's ideality, Hebb–Wagner
polarisation, a Gärtner photoanode), all matching their theory:

- The new warning of a space charge reaching a contact no longer fires on a quasi-neutral layer
  split off a junction's (it read round-off as a cut-off layer).
- `check()` compares a current too small for its ledgers to call moving (a diode at low bias,
  1e-4 A/m², changed 3.6% on a finer grid while `check()` said ok).
- Electrons or holes above their band's density of states under Boltzmann statistics are warned
  of (degenerate; a photoanode driven past its couple's diffusion limit converged that way).
- `describe()` names a bath without a reference species as read through its φ, and flags an SRH
  n₁ given per cm³.
- Docs: an exchange or partition constant as a μ° difference; `dt0` for a transient's first
  instants; a contact holding several species fixes its end's composition; a bath's composition
  `set()` mid-run.

## 0.15.0 (2026-10-08)

Mostly from four more rounds of cold agents (fresh tasks, from the agent guide alone): sixteen
of them, every device matching its theory once set up, and the places where it silently didn't.

Silent wrong answers, fixed:

- `photogeneration()` generates nothing outside `[from, to]`: light given to one layer of a
  material that's also elsewhere (a p⁺-i-n⁺ diode of one silicon) generated in the layers beside
  it too, 10–25% too much photocurrent. And an αL of exactly 50 no longer fails.
- A probe at a face reads the side where its species is (it read an electrode's metal side,
  NaN), and asks for `region` where both sides have it.
- `impedance()` at a held terminal with every other one driven by a current (no way back for the
  signal) is an error saying to measure at a driven one; it returned round-off.
- A port's window at a device end node holds its species there unless that contact links them:
  a wire on a particle's surface node alone now charges it (it passed nothing).
- `set()` of a parameter mid-run reads held waveforms at the run's time at once (they read t = 0
  until the next step).

New:

- A bath can name its own material (`bath: { c, material }`, or the kit's `bath(c, ref, drive,
  { material })`): a solution straight against an ion exchanger or a gel, whose levels the end
  node takes through a Donnan step (tested against Donnan exclusion and the Teorell–Meyer–Sievers
  salt flux, to 1e-8). Without it, a bath is the end material at that composition, fixed charge
  and all, and the error now says so and what to do.
- `set()` of a parameter mid-run (a rate constant, a diffusivity) goes on at the step size an
  adaptive transient had reached, rather than restarting from a tiny one: 7× fewer steps for a
  page changing k0 every frame.
- `particles()` stays a sample at any step: a cell a dot would hop out of many times in one step
  is a sea for that step and then drawn afresh, so a long step no longer over-fills cells (a
  checkerboard) or costs in proportion. It draws as many cells as asked, as nearly as the nodes
  allow (it drew 52 of 80 on a 1 µm grid); `cap` is a density; dots sit within a cell by its
  concentration; a solution on another grid redraws the lattice; bad options are errors, and a
  NaN or negative step (a first frame) moves nothing.
- The membrane page draws its ions as dots at its foot: chloride thinning across the membrane,
  Donnan-excluded, against seas of Na⁺.

Warnings and errors that say what happened:

- A space charge that reaches a contact holding its end neutral (a double layer or depletion
  longer than its region, cut off there: σ 58% low, silently) is warned of.
- Beside a strictly neutral material, a capacitive face's charge sits in the cell next to it,
  a diffuse layer that wide in series with C, so a fine grid lowered the double-layer
  capacitance silently (to 0.036 F/m² from 0.2 with 0.1 nm cells): warned of past 2%.
- `describe()` says where a bath's SHE level sits against its terminal when the bath is read
  through a reference ion (1.37 V below a 0.5 M Cl⁻ terminal on table μ°); warns of a bath out
  of equilibrium with a bulk reaction at its contact (H⁺ and OH⁻ a little off K_w, a current at
  zero bias); gives an ion exchanger's fixed charge in mol/m³; and flags a large k0 as an
  exchange current only at an electrode.
- A steady solve that fails where an ion is too scarce for double precision (a minority swept
  out of a junction) says so, instead of suggesting a floating region.
- `advance(NaN)` does nothing and says so in its warnings; `advance()` of a non-number is an
  error. A capacitance-only port given a terminal species that no material holds is told it
  needs none.

Faster:

- Block elimination skips the coupling blocks' zeros (bit-identical results): the nerve demos'
  factorisations are ~15% faster. The benchmarks gain a squid-axon spike.

Docs:

- The agent guide gains ion-exchange membranes, excitons in an organic cell, and how to start a
  closed battery (hold it at its OCV, then drive it).
- How fine a grid must be where nothing warns: a transient's diffusion layer, a spike's front, an
  impedance's reach into a porous electrode, a layer depleted past a limiting current.
- A MOS capacitor without a port solves, and its impedance shows the high-frequency C–V above the
  minority supply's knee; the library's K_w; an OCV curve far flatter than ideal at an end; the
  double layer's voltage limit (~350 V_T); conservation's drift is relative.

## 0.14.0

- `particles()` in the kit (experimental): a solution drawn as dots of a fixed amount each,
  hopping between display cells at one-way rates taken from the solution, so their density is
  its concentration and their net crossing rate its flux (tested against Fick's slab, a decaying
  species and Ussing's flux ratio). Dense species are seas that hold no dots but exchange them,
  so a junction shows its majority carriers as seas and its minority carriers one by one. The
  pn demo draws its carriers this way, at the bottom, on the band diagram, and the axon demo
  the ions crossing its membrane each way, at their unidirectional fluxes.
- Solutions carry each species' flux across every segment (`flux`), its diffusivity (`D`), the
  temperature (`T`), how each species crosses each contact and face (`links`), a permeable
  face's one-way fluxes (`oneWay`), and each bulk reaction's one-way forward rate (`forward`)
  and stoichiometry (`nu`).
- A visual identity: the logo's wordmark redrawn in Recursive's casual sans (as outlines, so it
  looks the same everywhere), and the demo site in paper and ink with the logo's vermilion, a
  gallery whose sections show each field's cast, charges drifting along a potential at its foot
  (cations down it, anions up), and a stamp on each card naming what its page is checked against.
- A starting `c0` profile steeper than the grid's cells under it is warned of in every
  solution, with where and the cells that would resolve it: the start was silently the profile
  sampled at the nodes (a liquid junction's potential then seemed to grow as it formed).
- `check()` in a transient says its grid isn't checked (`?`), rather than leaving the grid item
  out: a transient's answer depends on the whole run, so it's rerun on a finer grid by hand.
- A time step's Newton iteration stops once its contraction shows the next update would be under
  tolerance, rather than taking that update to show it: about a third fewer factorisations where
  steps are capped by `dtMax` (the nerve demos: a bare axon's step 4.4 → 3.3 ms), 4–8% fewer in
  the benchmarks' adaptive transients.
- The agent guide is shorter (a map of the templates up top, tighter front matter, the
  level-diagram and mistakes sections halved), with notes from a third round of cold agents: a
  BJT's base contact, the semiconductor data, `vacuumDipole` with `build()`, a cyclic
  voltammogram from the stirred-electrode template.

## 0.13.0 (2026-10-07)

- A port can take its outside's composition, `bath: { c }`: its V is then the outside's φ, and
  each linked species' level there follows from the composition (an offset no longer has to be
  worked out). `hodgkinHuxley({ T, area })` in the kit writes a membrane port's links, Hodgkin
  and Huxley's linear conductances gated as theirs.
- The action-potential demo can put the membrane behind Frankenhaeuser and Hodgkin's 30 nm
  periaxonal space: K⁺ piles up there with each spike (about 3.5 mM) and clears over 50 ms, and
  E_K, the rest and the after-hyperpolarisation follow it, which Hodgkin and Huxley's fixed E_K
  can't. A test checks that such a space clears as one compartment, e^(−tP/θ), to 2e-3.
- A contact `bath` without a reference species, `bath(c, drive)` in the kit: its terminal voltage
  is its φ (an ideal salt bridge), so between two such baths V_right − V_left is the membrane
  potential a voltage clamp sets. `hodgkinHuxley({ T, linear: true })` writes Hodgkin and
  Huxley's own linear channels for a face (gated conductance links); clamped, the K⁺ current
  is g_K n∞⁴ (V − E_K) to 2e-3.
- A contact link for a surface velocity, `{ type: 'velocity', v }`: N_in = v (c_eq − c), between
  blocked and held. Thermionic emission over a Schottky barrier (v = A*T²/(F N_c)), within a
  few percent of J = A*T² e^(−φ_B/V_T)(e^(V/V_T) − 1), or a contact's surface recombination
  velocity: minority electrons through a base reach it as n₀(e^(V/V_T) − 1)/(W/D + 1/S) to 1e-5.
- Fixed: after a change of the left contact's voltage that the direct solve couldn't reach, the
  continuation (which ramped only the right contact, from where it was last solved) had nothing
  to ramp and returned the old state as converged. It ramps whichever contact moved now, and a
  ramp that runs no solve doesn't claim one.
- A solve that fails leaves the device as it was before it (it used to leave the failed iterate,
  from which nothing could go on: a battery host filling at a current, which has no steady
  state, couldn't then be advanced). An unreachable driven current's warning says when the
  opposite sign would have passed (a terminal's current is into the device), and when nothing
  passes at any voltage (a device that only stores charge: advance it in time instead).
- Fixed: a transient a second or more into a run, after a jump that a fine grid resolves in
  steps of 1e-13 s, stalled and stopped (a potential step at t = 1 s on a 5 nm grid): the error
  estimate was built from differences of absolute times, which keep only a few digits there.
  It uses the steps' own lengths now. An `advance()` that stops short, other than on its
  `budgetMs`, says where and why in its warnings.
- Fixed: a current-driven solve at I = 0 could find its voltage and still report no
  convergence (its last stage asked for a current of exactly zero). A solve that doesn't
  converge always carries a warning now.
- Fixed: with any port, `impedance()` read a contact's current at the contact, where behind a
  metal region it's a large conductance times round-off: a MOS capacitor with a metal gate and
  its channel held by a port read Re Z = −21.7 Ω·m² at its gate, at every bias. It's read across
  the device where no port's window intervenes now, and the back contact's nearly uniform
  response is split off as an open electrolyte's is.
- Fixed: a port holding a level inside another port's window left that port's ∂res/∂V in the
  row it replaced (a stale entry, ~1e-6 of the row: it touched only that port's impedance, or
  its circuit if floating). A gate's exponential rate law is held finite at absurd voltages,
  and `describe()` shows gated conductance links' gates.

## 0.12.0 (2026-10-07)

- Voltage-gated channels: a face's `gates`, each a fraction open with Hodgkin–Huxley kinetics in
  the voltage across the face (α and β in NeuroML's three standard forms), and permeabilities
  scaled by them (`gates: { m: 3, h: 1 }`). They're unknowns of the face's block; solutions report
  `interfaces[f].gates` and `.V`. `hodgkinHuxley()` in the kit writes the squid axon's channels,
  with GHK permeabilities matched to HH's conductances at rest. Under a voltage clamp each gate
  sits at α/(α + β) and relaxes at α + β; a squid axon's action potential follows the
  space-clamped HH equations with GHK currents to within 1 mV, and its impedance at rest (the
  inductance Cole measured, and a resonance near 60 Hz) the linearised equations' to 5e-4.
- Probes at a face: `{ interface: f, species }` (the flux through it) and `{ interface: f, gate }`.
- Gates on a port too: a membrane all along a region (an axon's), each node's gates following
  the voltage across the port's capacitance there, scaling its conductance links (Hodgkin and
  Huxley's linear channels, in species voltages). A squid axon's action potential propagates
  at 18.73 m/s, the cable equation's speed to 2e-3, out of the ions' drift along the axon
  (Hodgkin and Huxley computed 18.8). Face conductance links can be gated as well. A myelinated
  axon, nodes of Ranvier and internodes as regions with ports of their own, conducts
  saltatorily, each node's arrival within 1 µs of a compartmental cable's.
- A device with many held terminals (an axon's nodes of Ranvier, each a port) steps faster: only
  the floating terminals' ∂res/∂V and ∂I/∂x are carried through each assembly (all of them while
  `impedance()` runs).
- A demo, [myelin](demos/myelin.html): a bare and a myelinated axon of the same radius racing, the
  myelinated spike jumping node to node over ten times faster on a tenth of the current; myelin
  thickness, node spacing, nodal channel density.
- A demo, [propagation](demos/propagation.html): a spike travelling along a squid axon at Hodgkin
  and Huxley's speed, its local circuit, the ions that carry the current along the axon (mostly
  K⁺), and each ion's driving force along it; radius (speed as √a), temperature (heat block at
  35 °C), Na⁺ channel block.
- A demo, [action potential](demos/axon.html): a squid axon's spikes, their currents and gates,
  and each ion's driving force through them; the stimulus, temperature, and Na⁺ and K⁺ channel
  block.

## 0.11.4 (2026-10-06)

- Islands behind neighbours that conduct 1e20 times less than they do (across faces that hold μ̄
  level) solve too: there the summed row takes in the outside edge node's balance, so the flux
  is carried by the outside's own first segment rather than by the face flux unknown, which
  elimination could leave to the island's cancellation. Seen through one face of two, the
  island's level had been overshot twofold and swung between the two contacts', and the solves
  kept the plain, wrong level.

## 0.11.3 (2026-10-06)

- A region held only through its faces (a conductance there 1e-24 of its own, or neighbours that
  conduct 1e16 times less) solves to the right level in steady state: its balance summed over
  it, where its own fluxes cancel exactly, goes in as a bordered row once the plain solves
  converge with terminal currents that don't add up. Such solves had converged silently to a
  wrong level, their currents 2× or 16× off; now right to ~1e-15, and directly.

## 0.11.2 (2026-10-06)

- J·v is exact where a solve needs it (the impedance's GMRES and Newton's refined solves): the
  dilute kernels' terms are kept in difference form, each flux on its η difference, instead of a
  central difference of the residual, whose truncation swamped a nearly uniform response. The
  impedance is 15–40% faster, and keeps GMRES's answer always (its fallback to the factorised
  solve, for the old operator's noise, is gone). Newton keeps every converged refinement: a GaAs
  junction without recombination, its ~1.5e-7 A/m² carried by minority carriers from the
  contacts, had cold and warm solves 1e-3 apart, now 1e-14; a dim solar cell's open circuit on a
  0.25 nm grid takes 258 factorisations (790).
- Newton also refines its solves when its undamped updates grow twice running: a bipolar
  stack's floating base (its holes held ~1e14 more weakly than they move within it) now solves
  in steady state, cold and swept, and a MOS capacitor's gate step over 1000 s takes 146
  factorisations (408).
- A current drive whose floated solve fails is found by held solves instead: the voltage that
  passes the target, by regula falsi within the bracket the continuation found, to 1e-10 of the
  current. A closed Fe³⁺/Fe²⁺ cell driven near its limit (Fe³⁺ 20 orders below Fe²⁺, the floated
  system 33 digits short) now solves. Stress: 11,380 of 11,381.

## 0.11.1 (2026-10-05)

- The impedance splits its response into a uniform shift of each region and the rest, where a
  reading is uncertain: a redox electrode at its open circuit against a bath had its DC
  conductance 2–40% low (the current is the slope of levels uniform to 1e-14 of the response);
  now it matches the steady dI/dV to six digits. GMRES's answer is kept where it cuts the
  residual tenfold (a thousandfold had thrown away a real improvement at 0.01 Hz). The stress
  test now passes every impedance at 500 devices per family (11,375 of 11,381 scenarios).

## 0.11.0 (2026-10-05)

Robustness, found by a new stress test of random devices and fixed where it pointed.

**Testing, and what it says**
- `npm run stress`: random but plausible devices in five families (semiconductor stacks, MOS
  capacitors, electrolyte cells, electrodes, liquid junctions), each solved cold, swept warm,
  driven at open circuit or a current, stepped in time and probed by its impedance, every result
  judged by `check()` and by invariants (flat levels at equilibrium, warm and cold agreeing, the
  impedance passive and its DC limit the steady dI/dV). At 500 per family, 11,371 of 11,381
  pass. [docs/reliability.md](docs/reliability.md) has the families, the results and the known
  limits, and the README says plainly what it's tested on, linking there.

**Steady solves**
- A MOS capacitor without a channel port is robust: steady solves pin a species' level flat at
  its contact's where one contact alone reaches it and nothing else touches it, rather than find
  it through the bulk's ~1e3 minority electrons per cm³, and Newton refines its solves by GMRES
  (J·v from the residual) when the factorisation loses a mode, as it does an inversion layer's
  level. A 10 mV gate step reaches the low-frequency charge in ~70 steps instead of 80,000.
- A blocked species mobile through one region is held flat too, at the level its amount fixes:
  a closed Zn | ZnSO₄ | Zn cell past its limiting current, its sulfate excluded to 1e-25 mol/m³,
  solves at any voltage in 6 iterations, where it had failed from 0.7 V.
- The block factorisation perturbs a pivot that cancels to exactly zero (static pivoting): GaAs
  stacks without recombination (minority carriers ~1 per m³) solve, and so does a region held
  only by face conductances 1e17 weaker than its insides. `BlockTridiagonal` takes it as
  `staticPivots` (off by default).
- A terminal driven by a current (open circuit) is held at a voltage and marched to the
  crossing: a solar cell's V_oc in dim light on a 0.25 nm grid, a lit Schottky diode's, a redox
  electrode driven at a current needing 3 V. A current no voltage reaches fails with a warning
  saying so, and what the voltages passed.
- Cold starts: the light's continuation starts at 1e-30 of it and hands a stall to the
  pseudo-transient from its dimmer solution; Newton's divergence check spares the first update
  (a flooded scarce population predicts 1e10 thermal units, which damping covers); the
  pseudo-transient's dt grows gently after a failure and tries the direct solve once past the
  slowest diffusion time; a level start that fails from a layout made for the target voltage is
  laid out again. A lit GaAs phototransistor solves in ~1000 iterations (it failed after
  20,000), a cold start with immobile traps in 191 (280).
- Fixed: a flat level through a face between two regions left the face's flux undetermined.

**Impedance**
- The current is read where its error is least: between the contacts of a device without
  ports, the total current is the same through every cut, so it's read across each segment
  too. A p⁺n⁺ junction without recombination had its capacitance 9× off at 100 Hz (the contact's
  sum of huge terms read a constant conductance of round-off); now its DC limit is the steady
  dI/dV and its capacitance dQ/dV. Where a reading's estimated error passes 1%, the solve is
  continued to GMRES's floor: a redox cell's DC conductance had been 50% off.
- GMRES judges convergence by the true residual (its running estimate had passed unconverged
  solves: n-Si | KCl had a negative resistance at 0.01 Hz), keeps its best iterate, and falls
  back to the factorised solve where it can't converge (a strictly neutral electrolyte above
  1 MHz had gone non-passive).

**Transients**
- A first step whose error doesn't shrink with it (a jump starting a self-similar profile) is
  taken rather than shrunk until Newton fails: transients from a jump take 5–30% fewer
  factorisations. A bath beside a strictly neutral region resolves short steps (a sharp
  3 M | 1 µM junction starts at tol 1e-6). Haynes–Shockley takes 7% fewer factorisations.

**API and checks**
- `set({ ports: { gate: { V: 0.2 } } })` patches ports by name; a new kind of drive drops the
  old, as for contacts.
- `check()` counts a species at rest below 1e-8 of what it or its reactions' (non-metal)
  partners could carry: a supporting ion's round-off flux, or a nearly absent species' reaction
  noise, had read as unsteady.
- Fixed: a `set()` that widened a surfaced window started the new nodes at θ = 0.5, not `theta0`.

**Demos and docs**
- The MOS demo: C–V at any frequency from 10 µHz to 1 MHz against the ideal low- and
  high-frequency curves, the lifetime, the capacitance against frequency, and where the AC
  charge is answered. The demos' charts take `logx`.
- From an outside agent building an OECT from llms.txt: a volumetric capacitance C* as
  `area: 1/t, C: C*·t`; Bernards–Malliaras as the charge-sheet formula without its V_T term;
  `R` and the impedance in Ω with a geometry; which current `trace` records; tightening `tol`
  before fitting a decay's time constant.

## 0.10.0 (2026-10-04)

- The saturation demo has a thin-film transistor below the silver cell: the gate a capacitance
  along the channel, its output characteristic against the charge-sheet model, and the bands
  pinching off at the drain under the gate's flat Fermi level. Each part's controls stay with it
  as you scroll.
- The live demos have a pause button, and pause themselves while scrolled out of view or in a
  hidden tab, so a page doesn't keep a CPU busy unseen.
- Transients in strictly neutral materials start better. The state a first step starts from
  needn't satisfy the algebraic equations (φ, an interface's unknowns), which jump in the first
  instant, and the error estimate had read that jump as error on every later step; the history
  now starts after it. A closed device end is solved in the better-conditioned charge rows like
  an interior node, so an electrode spread through neutral water up to one takes its first step
  at tol 1e-8. `npm run hard` runs a set of hard cases, with a baseline of what still fails.
- Fixed: an electrode surface's coverages weren't under the time step's error control (a Langmuir
  filling ran 4% off its exponential at any tolerance).
- Fixed: species fed only through an electrode surface (A⁺ + e⁻ = S, S + e⁻ = B⁻) looked fed from
  outside, so a steady solve didn't conserve their total; it now does, with what the surface
  holds.
- Fixed: a reaction marked `bare` on a port without surface species ran at zero.
- Fixed: a held port level beside another port's electrode reaction in the same window (the hold
  listed first) left the currents unbalanced.
- Fixed: capacitances on overlapping windows overwrote each other; they add (two gates on a
  channel).
- Fixed: `set()` to a new grid or geometry carried the old conserved amounts (a slab's mol/m² as
  a sphere's mol).
- Fixed: `check()` on a non-planar device misread a face's per-area rates against the totals, and
  says mol/s, A and C there; `describe()` likewise for current drives.
- A capacitance alone driven by a current starts uncharged and charges in a transient; `solve()`
  says it has no steady state instead of running its voltage off. `ports[k].sigma` is zero where a
  contact holds that charge, as the solver counts it. Unit warnings cover ports' k0 and C.
- A floating electrode with a double layer starts uncharged (as the neutral starting composition
  has it) and charges toward its mixed potential; it had started at the mixed potential, charged,
  and the first step failed. A terminal driven by a current where every held terminal passes
  nothing (closed ends) is now an error that says to hold one that does, where Newton diverged.
- device.md's ports section is arranged by what a port does, its outputs in one table; llms.txt
  has templates for corrosion under a drop (an electrode port, a double layer, a cross-section, an
  Evans diagram) and a thin-film transistor.

## 0.9.1 (2026-10-04)

- Fixed: with a capacitance through a port in strictly neutral water, the most abundant ion leaked
  on time steps (about 1e-6 of it, so `check()` failed conservation): the row that stands for
  charge continuity there assumed the ions' net charge constant, but against a double layer it's
  −aσ. It now counts that change.
- `polarization(..., { surface: 'equilibrium' })`: an electrode port's coverages re-equilibrated at
  each potential, the steady-state curve with a passive film's active–passive peak.
- A solution warns when an electrode's surface is covered to a bare fraction below 1e-10, where the
  solver struggles; the docs' film example forms in minutes, and they say a film's μ° is fitted.

## 0.9.0 (2026-10-04)

- A capacitance spread through a port's window, `capacitance: { C, zeroCharge }` with `area`:
  σ = C (V − zeroCharge − φ) per area of electrode, aσ in each node's charge balance (neutrality
  at ε = 0), and the charging current through the port. A gate along a channel (the
  gradual-channel model of a thin-film transistor), an organic electrochemical transistor's
  volumetric capacitance, a porous electrode's double layer. With it an electrode port's potential
  swings continuously when a passive film covers the last active patch. Validated: a TFT against
  the charge-sheet model from below threshold through saturation, the de Levie impedance, the
  gate's low-frequency impedance against dQ/dV (test/capacitance.test.js).
- An electrode port's surface: species on its sites with a coverage at each node (Langmuir,
  μ = μ° + RT ln(θ/θ₀), Γ mol of sites per m² of electrode), named in its reactions like species,
  and `bare: true` for a reaction that runs only on bare metal (its rate times θ₀). Adsorbed
  intermediates, and passive films as a coverage: a film forms where potential and pH favour it,
  and blocks dissolution, the active–passive curve. Solutions report `ports[k].coverage`, and
  `polarization()` holds the coverages with the solution. Validated: the Langmuir isotherm, the
  charge to fill the surface, the blocking (test/coverage.test.js). The bare fraction is carried to
  full precision, and a nearly full surface's storage computed from its small complements. When a
  film passivates an electrode's last active patch the mixed potential must jump; give the port a
  capacitance (its double layer) and the swing is continuous.
- An electrode spread through a port now requires its region strictly neutral (ε = 0): its double
  layers are below the grid, and with ε > 0 its reactions left the solution charged (steady solves
  converged, transients didn't).
- `build()` passes `geometry` through. The docs give the shapes of a port's outputs.

## 0.8.0 (2026-10-03)

- Devices with a cross-section A(x): `geometry: { type: 'spherical' | 'cylindrical', r0 }` (shells
  about a centre r0 to the left of x = 0) or `{ area: { x, values } }`. The finite volumes carry
  totals through A: boxes hold ∫A dx, faces and contacts pass their flux times A there, and each
  segment is weighted by its length over ∫dx/A, so steady diffusion between nodes is exact for
  any A. Currents, fluxes, amounts and charges are then totals (planar devices are unchanged, bit
  for bit, with A = 1 m²). Validated in test/geometry.test.js: steady diffusion to a sphere and a
  cylinder (exact on any grid), Cottrell's transient with the spherical term, uptake by a sphere
  from its surface (centre at x = 0), Debye–Hückel screening around a charged sphere.
- Electrodes spread through a window: a port with `reactions` (Butler–Volmer per area, as at a
  face) against its terminal species, a metal's carrier at the port's level, and an `area` of
  electrode per volume (a number or a profile). Used for the metal under a thin film of electrolyte,
  a crevice's walls, or a porous electrode with a well-conducting matrix. Held, it's a
  potentiostat; floating (or with nothing else to carry current) it settles at the mixed potential,
  each spot a net anode or cathode. Solutions report each reaction's rate along the window
  (`ports[k].x`, `.rates`, `.area`). Validated against the transmission line (linear kinetics along
  a bar) and the Wagner–Traud mixed potential of two couples. A floating electrode port starts at
  its mixed potential.
- `polarization(device, sol, where, V)` in the kit: an electrode's reactions (at a face, or at a
  spot of an electrode port) with the solution beside it held and the metal's level moved. It
  returns each reaction's rate, partial current (anodic positive) and redox level, and the net
  current: the curves of an Evans diagram. It uses the solver's own law, so at the metal's actual
  level it gives the solved rates (test/polarization.test.js, with the Tafel slopes).
- Fixed: a port that only exchanges (an O₂ supply from the air, say) in a strictly neutral region
  could stop a transient at its first step. With a face reaction setting the electrolyte's
  potential, as in a drop of salt water on iron, no step converged. The port's window is now solved
  in the same well-conditioned terms as the rest of the region. A port that exchanges only neutral
  species carries no current, and driving one by a current is now an error.
- The liquid-junction demo says what the minority ions show: Mg²⁺'s plateau, and K⁺ riding the
  front.

## 0.7.0 (2026-10-03)

- Membranes as faces: a species law `{ type: 'permeability', P }` (m/s), electrodiffusion through a
  thin membrane in a constant field (Goldman–Hodgkin–Katz), exactly zero where μ̄ is level. With a
  capacitive φ law, a cell membrane is one face. Validated: the GHK resting potential with the
  solutions strictly neutral or their diffuse layers resolved, the GHK current–voltage curve, the
  agreement with a resolved 5 nm lipid layer, and charging at the GHK current over C.
- Saturating kinetics for face reactions, `vmax` and `K` in place of `k0` and `alpha`:
  r = vmax Π (c/(c + K))^|ν| (1 − e^(−A/RT)), Michaelis–Menten in each substrate and exactly zero
  at A = 0, for pumps and transporters. The Na⁺/K⁺-ATPase on a membrane face, in a closed cell,
  gives the Mullins–Noda potential, stalls at its static head (3Δμ̄_Na − 2Δμ̄_K = ΔG_ATP) with
  nothing leaking back, and leaves Donnan equilibrium when off.
- `check()` keeps a ledger per compartment: a species a face lets through only by a law or a
  reaction gets one on each side, with what crosses as a term (in a cell: Na⁺ leaks in as fast as
  it's pumped out). `describe()` lists what crosses a face by a law, and saturating kinetics.
- Liquid-junction potentials in the kit: `henderson()` (the closed form JPCalc uses) and `planck()`
  (the steady state of constrained diffusion, by shooting on the Nernst–Planck equations), for any
  mixture and valences. Validated in test/junction.test.js against JPCalc's published values,
  against driftlet's own steady junction (to 2e-4 mV) and the stationary codes LJPcalc and JLJP
  (to 0.02 mV: a patch pipette's K-gluconate, ZnCl₂ | KCl), and a free-diffusion junction grown
  from a sharp boundary, constant in time and between the two.
- A liquid-junction demo: a patch pipette's junction growing from contact against Henderson,
  Planck and the published values (and why patch-clampers correct for it), ZnCl₂ | KCl, and a
  3 M KCl salt bridge whose charged frit turns permselective against a dilute sample.
- A charged-nanochannel demo: a channel 10 nm across with charged walls, resolved along its axis;
  Donnan layers at each mouth that overlap in dilute salt (where Poisson's equation, not
  electroneutrality, sets what it does), K⁺ selectivity, the conductance plateau at low salt
  against Teorell–Meyer–Sievers, the zero-current voltage across a salt gradient, and
  rectification by a one-sided or bipolar charge, explained as the pn junction it is. Validated in
  test/pore.test.js (TMS to 1% in a long pore, its end correction ∝ 1/L, rectification).
- A resting-potential demo: a closed cell's leaks and the Na⁺/K⁺ pump on a membrane face, V_m
  against Mullins–Noda, each ion's species voltage stepping at the membrane by its driving force
  V_m − E_i, and the run-down to Donnan equilibrium over hours when the pump stops.
- Probes read φ (`{ x, quantity: 'phi' }`), so a transient's trace can carry a membrane potential.
- A floating contact starts where the start's own composition puts it, so a cold-start
  transient's first trace point is right (it read the held terminal's voltage, off by a Nernst
  term or more).
- Docs: a cell-membrane template in the agent guide; a bath terminal reads its reference
  species' level, not φ; which contact a species without `c0` starts from; `set()` from
  `onsolution`; the worker from a CDN; the data's 25 °C. All from the membrane agent's debrief.

## 0.6.0 (2026-10-03)

- `check(device, sol)` in the kit: checks on a solved device, each saying what it compared, as
  `{ ok, items, text }`. Convergence; warnings and likely unit slips (marked `?`, a prompt to
  look); in a steady state, each species' ledger (what every terminal and reaction brings in or
  uses, summing to zero: J = F(G − R) under light, and where each carrier went), and the device
  solved again on a grid twice as fine (current, floating voltages and region charges to 1 %, the
  change estimating the grid's own error); in a transient, conservation. Validated on a lit
  silicon cell (the ledger term by term, and the grid change against a 16× finer solve) and run
  over every steady solve in the test suite without false alarms. The solar demo shows it, and
  its grid is finer for it (hmin 1 nm had left the emitter's depletion charge 2 % off).
- Solutions say whether they're a steady state, `sol.steady`.
- Curated devices in the kit: `perovskiteCell({ V, light, bulkSRH })`, IonMonger's default
  perovskite solar cell as a plain definition, and `PEROVSKITE_SCANS`, IonMonger's own J–V scans
  of it (current at 0 V, each sweep's P_max and V_oc, hysteresis index, at seven rates, with and
  without bulk SRH), so a demo can start from benchmarked numbers and show its agreement;
  `hysteresis(trace, turn)` reads the same figures from a run. The IonMonger test and the
  perovskite demo use them. Asked for by the perovskite agent.
- `recorder(device, { every, times, probes })` in the kit: a transient run in pieces (or in
  animation-frame budgets, step for step the same run), with the trace joined up from the start
  and whole solutions kept as frames at set times, `frame(t)` to scrub. Validated on a
  diffusion mode decaying frame by frame at its analytic rate.
- The IonMonger benchmark measures the loop as a current difference where it's gentle and as a
  voltage offset where it's steep: within 0.010 mA/cm² and 0.31 mV at all seven rates (the
  0.06–0.23 mA/cm² reported before was a sub-millivolt shift read on a near-vertical curve). The
  perovskite agent spotted this in its own comparison.
- Each solution reports its bulk reactions' rates, `bulkReactions[k]`: per node, per region and in
  all, so charge balance J = F(G − R) is a few lines (validated to 1e-6 in the IonMonger cell).
- `describe()`: an SRH reaction is listed where it runs; a region's Debye length counts only the
  mobile charge `c0` leaves unbalanced on top of `c0` itself (0.5.0 counted a perovskite's
  vacancies twice, once as themselves and once as balancing their background).

## 0.5.0 (2026-10-03)

- SRH (trap-assisted) recombination as a rate law, without trap species: in the bulk,
  `srh: { material: { tauN, tauP, n1 } }` in place of `kf`; at a face, `srh: { vn, vp, n1 }` in place
  of `k0` and `alpha`, with n and p each from its own side. Equilibrium stays exact (p₁ comes from
  the state), and at a face it saturates at one carrier's capture, as interface recombination in
  perovskite cells does. Validated against the bulk closed form, and at a face against the law
  and the device's bookkeeping.
- A benchmark against an independent code: perovskite J–V hysteresis (mobile iodide vacancies,
  interface SRH, with and without bulk SRH) against IonMonger at seven scan rates from 1 mV/s to
  1 kV/s. Hysteresis index within 5e-4, maximum power within 0.02 mW/cm², V_oc within 1 mV, whole
  loops within 0.06 mA/cm² (0.23 at the fastest-changing sweep). Three species and two face SRH
  laws; each scan takes 0.3 s against IonMonger's 50.
- Immobile reacting species (trap states, fixed charge states) in steady solves: a combination
  of them that reactions conserve is now held node by node, as a row of that node's block, so
  the steady solve goes direct instead of through giant time steps (which stalled when the
  traps relaxed slowly). Validated: explicit immobile traps recombine at exactly the SRH rate
  in steady state, their totals kept at every node.
- A cold start with slow ions alongside fast physics (a perovskite's vacancies with carriers and
  charged traps) solves: the steady solve's fallback time steps, and `advance()`'s first step,
  shrink as far as the device's fastest time scale, not only to a fraction of the slowest (or
  of the run's length). Both used to give up a few decades short. Reported, with a minimal
  repro and the diagnosis, by an agent building a perovskite demo.
- `traces()` and `bandDiagram()` take `energy: true`: the familiar band diagram, energy up (E_c,
  E_v and the quasi-Fermi levels in eV). The semiconductor demos (pn, solar, MOS, organic) now use
  it; species voltages stay where ions share the diagram (electrochemistry, the perovskite's
  vacancies). The docs say which picture to use when.
- Demo: a perovskite solar cell's J–V hysteresis from mobile iodide vacancies (IonMonger's default
  cell), with a scan-rate control, the vacancies' layers at each face, the steady and frozen
  limits, and the hysteresis index against scan rate with IonMonger's own points.
- `set()`: a contact given `V` or `I` drops the other, so `{ I: 0 }` switches a held contact to
  open circuit (it used to need `V: undefined` alongside).
- A face reaction's α may be 0 or 1 (plain mass action one way), not only strictly between.
- Each solution's `interfaces[f]` names the regions it joins, `left` and `right`.
- `describe()`: a region's Debye length counts the carriers balancing its doping, not only what
  `c0` lists (a trace in `c0` made a doped layer's read in µm instead of nm).

## 0.4.0 (2026-10-03)

- A bulk reaction's `kf` can vary with position: a profile `{ x, values }` against the device's
  x, averaged over each node's box, so the total rate is exact on any grid.
- `photogeneration({ material, flux, alpha, mu, from, to })` in the kit: Beer–Lambert absorption
  as a generation reaction. Validation: J_sc in an n⁺p cell against collection theory, from blue
  light lost in the emitter to red collected deep in the base.
- `photogeneration({ makes })`: light can make something other than e⁻ + h⁺, such as an
  exciton. Validation: an organic bilayer, with excitons as a third, neutral species diffusing to
  the donor/acceptor interface and splitting there (J_sc against exciton-diffusion theory), and
  V_oc from charge-transfer recombination by detailed balance.
- Solar demo: a wavelength control (silicon's α from Green 2008), the spectral response against
  collection theory, and where the light makes pairs and which are collected.
- Demo: an organic bilayer solar cell, where light makes neutral excitons that diffuse to the
  donor/acceptor interface and split; J_sc against donor thickness and V_oc by detailed balance,
  each against theory.
- The cold start of an undoped layer holding one carrier (which can't be neutral) keeps the
  running φ instead of driving it to an extreme, and φ starts from a pinned or gated left
  contact. Such devices used to fail on the first Newton step.
- A species fed only by reactions still needs a `c0`, and the error now says that it's only a
  starting point, not an amount it keeps.
- Breaking: a `c0` profile is `{ x, values }` (it was `{ x, c }`), the same shape as a `kf`
  profile and, against t, a waveform.

## 0.3.0 (2026-10-02)

- `c0` profiles: a region's initial concentration can be tabulated against x (`{ x, c }`,
  piecewise linear), so a transient starts from a state it didn't simulate reaching (a packet
  already injected, a gradient laid down). Species without a `c0` start at their contact's
  level, with $`\phi`$ chosen node by node for local neutrality, so a counter-ion or majority
  carrier follows the profile. `describe()` warns when a profile misses its region.
- A `c0` given for a species a contact feeds is now its starting state (it was ignored, the
  species starting at the contact's level); without one, nothing changes.
- Validation: a Gaussian hole packet laid down as a profile drifting, spreading and decaying at
  the ambipolar rates, and a salt's diffusion mode decaying at $`\pi^2 D/4L^2`$.
- Results identical across JavaScript engines: powers go through `powi`/`powr` instead of `**`,
  whose last bit differs between Node 22 and 24 (enough to flip a step in a long adaptive run).
- Demos: a real-browser smoke test in CI (`npm run smoke`: every page in headless Chrome, every
  control moved to its extremes), and screenshots retaken by script (`npm run shots`), each
  page held at a set state (`?t=…`, and `?phase=…` on the impedance page).

## 0.2.0 (2026-10-02)

- Kit sources: waveforms (`pulse`, `square`, `triangle`, `ramp`), `injector()` (a port that
  spreads a driven current evenly) and `recombination()` (from a minority lifetime).
- `advance(t, { probes })`: a species' concentration or voltage at points inside the device, in
  the trace after every accepted step.
- `units` back out of SI: `toPerCm3`, `toMolar`, `toCm2PerS`, `toUm`, `toNm`.
- Validation: a Haynes–Shockley pulse against the ambipolar drift, spread and decay.
- Newton damps only the device's potentials, not floating terminal voltages (which enter
  linearly): a current-driven port switching off, its voltage collapsing by hundreds of volts,
  no longer crawls. A strong Haynes–Shockley pulse takes 55% fewer factorisations.
- Device reference: what a driven port's conductance actually does (it shares the current; a
  small one spreads it evenly), correcting 0.1.2's note.
- `llms.txt`: good habits (draw the closed form alongside, stay honestly in 1D).

## 0.1.2 (2026-10-02)

- The npm package ships `docs/`, so the guide's references to them work from the tarball.
- `llms.txt`: a transient template (a pulse injected through a current-driven port, sampled
  downstream), and what makes transients expensive.
- Device reference: what a driven port's conductance does, and that a device's time starts at 0
  when it's made (`solve()` doesn't advance it).
- `SPEC.md`, the original design brief, retired: it lives on in the docs and in git history.

## 0.1.1 (2026-10-02)

The first release published by trusted publishing from GitHub Actions, with provenance.

- README: what driftlet is for, links to the live demos, npm and docs, and every demo in the
  table of fields.
- Guide and demos: the current a species carries flows down its species voltage $`V_i`$, so
  electrons and anions themselves move uphill (they said every species drifts down); $`V_i`$ is
  described as a display of $`\bar\mu_i`$, which also covers neutral species.

## 0.1.0 (2026-10-02)

First release: the solver (`driftlet`), the porcelain (`driftlet/kit`) and level-diagram plots
(`driftlet/plot`), with TypeScript declarations, the validation suite, and live demos.
