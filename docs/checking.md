# Checking a device and its answer

Is the definition what you meant (`describe`), does the answer hold up (`check`), how far off is the grid,
and where does the power go (`dissipation`): four helpers of [the kit](kit.md). Its neighbours:
[reading a result](running.md#results), and [reliability](reliability.md), what driftlet was tested against.

## Checking a definition

`describe(def)` compiles a definition (so one that 2.0 refuses throws its `DefinitionError`) and
returns a readable summary: each region with its doping, Debye length and the grid at its ends,
each face's structure, alignment, blocked species and reactions, the contacts (a bath read through
a reference ion says where its SHE level sits against the terminal voltage: 1.378 V below for
0.5 M Cl⁻ on table $`\mu^\circ`$), ports, bulk reactions, lights, and characteristic times
(dielectric relaxation, diffusion across each region). It ends with warnings:

- numbers that look like unit slips. `unitWarnings(def)` gives these alone, as
  `[{ code, message, fix, where }]`, `where` the number's path in the definition as written, `fix` what to write there: a D beyond
  1 m²/s (cm²/s?), a nonzero $`\mu^\circ`$ under 2000 J/mol (eV or kJ/mol?), a capacitance over
  10 F/m² (µF/cm²?), a concentration over 1000 M, lengths over a metre or under an atom, a T
  under 60 K (°C?), a light's flux over 10 mol/(m²·s), and so on. A diffusivity above 1 m²/s
  also appears in every result's `warnings`, with its path in `dev.definition` after merging the library;
- double layers the grid won't resolve: end cells coarser than the Debye length (a result's
  `warnings` check this again against the solved concentrations);
- an outside (a bath, a contact's levels) out of equilibrium with a bulk reaction that runs at the
  contact, which would run there for ever: H⁺ and OH⁻ in a bath a little off $`K_w`$ pass a
  current at zero bias;
- a face's reaction of several electrons left at the default `alpha`: Butler–Volmer passes them in one
  step, so four at 0.5 climb a decade of current every 30 mV, where oxygen is measured near 120. Each
  such reaction's line gives its two Tafel slopes, and the warning the `alpha` a measured one asks for;
- the definition's own warnings, which `compile` gives.

They're heuristics, prompts to check, never errors.

```js
import { units } from 'driftlet';
import { ohmic, semiconductor, describe, unitWarnings } from 'driftlet/kit';

const si = semiconductor('Si');
si.materials.Si.species['e-'].D = 36; // cm²/s, typed in as m²/s
const def = {
  T: 300,
  library: [si],
  regions: [
    { name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  grid: { hmin: 1e-9, hmax: 20e-9 },
};
console.log(describe(def)); // => 2 regions, donor-like 1.00e+17 cm⁻³, Debye length 13 nm, something here spreads at 36 m²/s, faster than in any real material
console.log(unitWarnings(def)[0].code); // => units.D
```

## Checking a result

`check(r, { refine, tol, order, stability })` checks a result, and says what it compared, so a page can show
that its numbers hold up. Each verdict rests on a second route to the same numbers, never on the
call's own say-so. `r` is the result a `solve`, an `advance`, a `branch` or a `carry` returned (a
result knows its device; a copy doesn't, and is refused, as is 1.x's `check(dev, sol)`).

- **result**: the call answered, with a solution. A failed result fails here and nothing else is
  checked. A carried state is a start, not a solution, and fails too: solve from it, then check.
- **warnings**: the result's warnings (unresolved double layers, steep profiles, statistics past
  where they hold) and the definition's likely unit slips. They're heuristics, so they're marked
  `?`, a prompt to look, and don't fail the check; one marked `note` is listed and leaves it `ok`.
- **balance**, in a steady state: each species' ledger, what comes in through each terminal and
  what each reaction, light or link makes or uses, in mol/(m²·s) and for a charged species as a
  current. The terms must sum to zero, to 1e-6 of the largest, or else within what the solve itself
  accepts on the ledger's rows (the sum of their tolerances, which it then names). Where even that
  tolerance is larger than the ledger's own terms (a current of 1e-10 A/m² through a metal, whose
  level the solve resolves to 1e-13 RT across its conductance), the flow is too small for this check
  to judge: the item is `?` (null), saying so. A species that a face lets through only by a law (a
  membrane's permeability, a conductance) has a ledger on each side, with what crosses as a term:
  in a cell, Na⁺ leaks into the cytoplasm as fast as the pump puts it out. Under light it's
  J = F(G − R), and it says where every carrier went: collected, or recombined in the bulk or at
  which face. A ledger whose terms are all round-off against what its channels could carry is at
  rest, and isn't listed; where none moves it says "nothing flows or reacts (equilibrium)". A term
  that isn't a number (NaN or ∞) fails the item.
- **power**, in a steady state: the second law's book. What the terminals and any light bring in,
  at the levels they hold, must equal what the channels dissipate. The species ledgers can't see a
  state that isn't steady inside, because their interior transport telescopes away; this one weighs
  every box's balance by its level, so it can.
- **stability**, in a steady state (unless `refine: false` or `stability: false`): whether the device would
  stay in it, by `dev.stability`. A steady state it would leave fails, with how soon ("within about 3.5 ms: … a small
  disturbance grows 2.7 times in that time, swinging at 87 Hz"): an axon held past the current it fires at has one,
  and so does every point on the middle leg of a folded curve, where a FAIL is what you'd expect. `?` where it can't
  be decided; `dev.stability({ from: r, contour: true })` often can, in a few times the time.
- **grid**, in a steady state (unless `refine: false`): the device regridded twice as fine
  (`dev.regrid`: half of each `hmin` and `hmax`, the square root of each `ratio`), the state
  carried there and solved. These must agree to `tol`: every terminal's current and charge; every ledger
  term (each terminal's supply of each species, each reaction's total, light, face links); each
  floating terminal's voltage (against the span of the terminals' voltages or the thermal voltage,
  so it doesn't matter where 0 V is); and each stored charge (a region's, a face's layers and
  surface, a plate's, a port's). Each is relative, above floors at round-off; a ledger's terms are
  judged on the scale of that ledger's own largest, so a minority carrier's recombination counts
  beside a majority current a million times larger. `tol` defaults to
  1e-2, about what a plot shows; a benchmark wants 1e-3 or less. Where the discretisation is second
  order, the change estimates about ¾ of this grid's own error. Where a varying flux drifts through
  cells longer than kT/(qE) it's first order (the result warns, `grid.drift`), and the change is
  about half the error. With nothing above its floor to
  compare it's `?`. Where the finer grid can't be solved it's `?` too, unless its refusal shows
  this grid's state lies past a limit (a limiting current, say) that the finer grid stops short
  of, which fails. It costs a solve, so run it once, not on every slider move. Beside the change it says
  what this grid's own estimate makes of its worst reading (below), and, where the two part, which to
  believe. Over twice `tol` the estimate fails the item, whether the change bears it out or missed it (a
  profile in `c0` with a peak between two nodes, which the finer grid is handed as the coarse one
  sampled it; a first-order drift). The change is the one to believe where the cells at a wall are long for the layer there.
- **order**, in a steady state of more than one species (unless `refine: false` or
  `order: false`): the device with its species listed in reverse, solved again. The same physics
  must give the same steady state: each terminal's voltage and current, each species' amount.
  Where it doesn't, a cold solve of the device as listed decides. If that agrees with `r`, the
  listing changes the answer, and the item fails. If it agrees with the reversed one, `r` is
  another steady state than a cold solve finds, and the item is `?`: the device has more than one
  (see [numerics](numerics.md#steady-state)), or `r` isn't steady, which balance and power say.
  That's rare, but it's a cheap check on a state the other items can't see past.
- **conservation**, in a transient: each conserved amount (a closed stretch's, a closed salt's, a
  terminal's charge with what it exchanges) at the state the call stepped from and at `r`, changed
  by exactly what a current drive prescribes. Where every amount is open to a held voltage or
  reacts, there's nothing to conserve, and it says so.
- **grid**, in a transient, fails if the wall half-cell alone screens the wall charge to within
  1% and the cell is wider than the local Debye length. Two coarse grids can agree even as both
  miss the charging curve. Rerun from the start with `hmin` well below that length. Otherwise
  the item is `?` because checking the whole history takes a second run on a finer grid.
  As in a steady state, `refine: false` skips this item.

It returns `{ ok, items, text, gridErrors }`: `ok` when nothing failed, an item per check
(`{ name, ok, summary, details }`, with `ok: null` for a prompt to look), `text`, a line per
check marked `ok`, `FAIL` or `?`, ready to log or put on the page, and `gridErrors`, how far each
reading of a steady state is off on this grid ([below](#how-far-off-the-grid-is)).

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor, check } from 'driftlet/kit';

// An n⁺p silicon cell under deep-red light (α = 1e5 /m, near 780 nm), at 0.5 V.
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'emitter', material: 'Si', length: units.um(0.5), donors: units.perCm3(1e19) },
    { name: 'base', material: 'Si', length: units.um(60), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0.5 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  light: { sun: { material: 'Si', flux: 3e-3, alpha: 1e5 } },
  grid: { hmin: units.nm(1), hmax: units.um(1) },
});
const report = check(dev.solve());
console.log(report.ok); // => false
console.log(report.text); // => ok   result, ok   balance, ok   power, ok   stability, FAIL grid, ok   order
// ok   result: a steady state, the solve's
// ok   warnings: none (and to note: Voltages can be off by 3.2 mV: e- at x = 292.4 nm in region 'emitter' is too
//      dense for the Boltzmann statistics used there, which count 1.1 times too many. (statistics.degenerate) Give
//      Si statistics: [{ type: 'fermi-dirac', species: ['e-'] }] (beside any it has), or a lower doping or drive.)
// ok   balance: 2 ledgers sum to zero (to 1e-16): each species' sources and sinks, mol/(m²·s), + in or made
//        e-: light 'sun': +2.99e-3 (289 A/m²); left contact: -1.94e-3 (-188 A/m²); right contact: -6.18e-4 (-59.7 A/m²); e- + h+ = 0: -4.30e-4 (-41.5 A/m²)
//        h+: light 'sun': +2.99e-3 (289 A/m²); right contact: -2.48e-3 (-239 A/m²); e- + h+ = 0: -4.30e-4 (-41.5 A/m²); left contact: -8.23e-5 (-7.94 A/m²)
// ok   power: what comes in (light 'sun' 146, the right terminal -89.8) is what is dissipated, 56.1 W/m², to 9e-16
// ok   stability: the device stays in this state: a small disturbance dies out, the slowest over about 840 ns
// FAIL grid: on a grid twice as fine (172 → 339 nodes), the largest change is region 'base' charge,
//      -1.8674e-3 → -1.8273e-3 C/m² (0.021, over 0.01: refine the grid (dev.regrid: hmin, hmax), most
//      likely where profiles are steepest)
// ok   order: the same steady state with the species listed in reverse (solved cold)
```

The currents are fine on this grid; it's the base's depletion charge that is off, by 3% (a grid twice as
fine takes three quarters of that away). At `hmin: units.nm(0.5)` the same check passes, its largest
change 8.5e-3.

### How far off the grid is

`check(r).gridErrors` is the grid's error in each reading of a steady state, the grid's value less the
continuum's, signed, in the reading's own unit, and in the result's own shape:
`gridErrors.terminals.right.current` is how far `r.terminals.right.current` is off. It has each
terminal's `V`, `current`, `charge` and `supply`, and the `total` of each of `bulkReactions`, `light` and
`interfaces['A|B'].rates`. It's an estimate made from the state alone ([how](internals.md#the-grids-error)),
with no finer grid, so `check(r, { refine: false })` gives it in a few milliseconds.

`gridErrors.trust` says what it's worth. `'about'`: the error, mostly to a few percent of itself, a double layer
thinner than its cell included, and what recombines in a depletion layer a few cells wide or inside one cell. `'at least'`: a floor, where a wall's cell is one to three Debye lengths long and can't be solved again (over a
graded material or a table of fixed charge, or an ion that doesn't move). Past that, or where a species runs out
within a cell (a limiting current's or a fast reaction's thin layer), `gridErrors` is `null`, and the
grid item says so in words; it is `null` too, with the reason there, for a device with a term it has no
estimate for (an insertion host, eddy mixing, Maxwell–Stefan transport), or where a trap's states fill and empty on a few cells of a
depletion layer, which puts numbers off in size and sign.

The 1% warning compares a supply with the largest term in that species' balance, and a reaction with
the smallest such scale among its species. The current between two terminals goes by the largest of the
charged species' scales in current units. With more terminals, each goes by its own carriers. At a base
that passes only holes, the collector's much larger electron current doesn't count. A reaction carrying a
small share of a current can be well off without a warning. For a [light yield](templates-semiconductors.md#a-light-emitting-diode),
compare the error in the radiative total with that total itself, or use `check(r)` to compare grids.

A signed error can be carried through arithmetic, as a percentage can't. Say you want a photoconductor's
gain: the extra current under light, per photon absorbed. Each current below is right to
5 parts in a million on this grid. But the extra is only a ten-thousandth of them, and it's 4% off:

```js
import { compile, units, FARADAY } from 'driftlet';
import { ohmic, semiconductor, check } from 'driftlet/kit';

// 300 µm of n-type silicon at 10 V, lit evenly and weakly: 1e-3 of its doping in pairs, living 1 µs
const N = units.perCm3(1e15), tau = 1e-6;
const bar = (rate) => compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [{ name: 'bar', material: 'Si', length: units.um(300), donors: N }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 10 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (tau * N) } }],
  light: { lamp: { material: 'Si', rate } },
}).solve();
const lit = bar((1e-3 * N) / tau), dark = bar(0), photons = FARADAY * lit.light.lamp.total; // A/m²
const current = (r) => r.terminals.right.current, off = (r) => check(r, { refine: false }).gridErrors.terminals.right.current;

const gain = (current(lit) - current(dark)) / photons, error = (off(lit) - off(dark)) / photons;
// (on a grid 480 times finer, 2.018)
console.log(gain.toFixed(3), error.toFixed(3), (gain - error).toFixed(3)); // => 2.104, 0.085, 2.019
console.log(lit.warnings.map((w) => w.code).join()); // => grid.drift
```

Correct a number on the page this way and say you did, or take the finer grid (`grid: { hmax: units.um(1) }`
leaves 0.1%) and keep the subtraction as the check on it.

## Where the power goes

`dissipation(r)` splits the book that `check()`'s power item keeps: in a steady state, what the
terminals and any light bring in is what the channels dissipate. (While a state moves, its stores
take some up or give some back: [below](#while-it-moves).) Each channel's share is its flux
times the drop in electrochemical potential it runs down, $`r\,A`$, never negative. A learner can
ask where a solar cell's light goes (recombination in the bulk, at a contact, carriers running
down their quasi-Fermi levels, the power delivered), or why a battery heats (the electrolyte's
resistance, each electrode's overpotential, concentration polarization), and draw the answer as a
bar chart or as a profile beside the band diagram.

It returns, in W/m² of device (W per metre for a cylinder, W for a sphere or a cross-section
profile; `unit` says which):

- `total`: the power dissipated, the same number as check's.
- `input` (`{ work, power }`: a light's, a pump's, a chemostat's) and `out` (`{ terminal, power,
  electrical, chemical }`), `ties` and `residual`, as the power item names them. `input = total +
  ties + Σ out + residual`, and in a steady state the residual is round-off. `out` is the free energy
  *leaving* at each terminal, what its species carry out at their levels: positive where a solar
  cell delivers, negative where a terminal drives the device. It is two parts. `electrical` is −I·V,
  with I into the device and V the terminal's reading (a metal's electrons, a bath's reference
  electrode or φ): what a source between the wires supplies or takes. `chemical` is the rest, the
  free energy a bath's ions bring in or take away beyond that (0, to rounding, at a contact that
  holds electrons and holes). So an electrical drive (a diode, a battery charging, an electrolysis)
  appears as negative `electrical`, never in `input`, which is empty there: the power it brings in
  is −Σ electrical. Each terminal's `electrical` depends on where 0 V is, and each `chemical` on the
  μ° table; their sums don't. Between two baths a membrane clamped at −70 mV with no pump dissipates
  2.46 mW/m²: the clamp supplies 0.28 (−Σ electrical) and the baths' mixing the rest (−Σ chemical).
- `parts`: one per mechanism and place, `{ label, mechanism, power, … }`. A `transport` part is one
  species' drift and diffusion in a region (`species`, `region`), a metal's conduction included; a
  `reaction` part is a reaction by its `equation`, in a region, at an `interface` or in a `port`;
  a `transfer` part is a species crossing a face by a law, a contact's rate link (a surface
  recombination velocity) or a port's link; an `adsorption` part is a face's adsorbate filling. A
  Maxwell–Stefan mixture or eddy mixing couples its species, so it's one part per region, `coupled`,
  with each species' share in `members`: a dragged species can run uphill in its own potential,
  so a share can be negative, though the part can't be.
- `byMechanism` and `byPlace`: the parts summed over places, or over mechanisms. Each `byMechanism`
  entry also carries its own `density`, per node (below; zeros for one that lives only at faces).
  Select by the fields, which are plain ASCII as the definition writes them
  (`d.byMechanism.find((m) => m.mechanism === 'transport' && m.species === 'e-')`); the `label` is
  typeset for display (`e⁻ transport`), not for matching.
- `profile`: `x` (the result's nodes), and per node the total power density in W/m³ (`density`)
  with the volume of the node's box (`volume`: its width in planar geometry). A reaction, a light or a port lives in its node's box. Transport lives on a
  segment between two nodes, and its power is split between their boxes as a uniform conductor's
  would be at a constant current: half each in planar geometry, by each half's $`\int dx/A`$ in a
  curved one. What a face or a contact dissipates has no width, so it's a sheet at its x
  (`sheets`, `{ x, power, label, place }` with its part's fields, `place` its `byPlace` entry's
  `label`; each `byPlace` entry says what its place is, `at`: `'region'`, `'interface'`, `'contact'` or
  `'port'`, as each `byMechanism` entry does). So
  $`\sum \mathtt{density}\cdot\mathtt{volume} + \sum \mathtt{sheets} = \mathtt{total}`$, and so do
  the parts, to round-off.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor, dissipation } from 'driftlet/kit';

// The n⁺p silicon cell above, under deep-red light, at 0.5 V.
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'emitter', material: 'Si', length: units.um(0.5), donors: units.perCm3(1e19) },
    { name: 'base', material: 'Si', length: units.um(60), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0.5 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  light: { sun: { material: 'Si', flux: 3e-3, alpha: 1e5 } },
  grid: { hmin: units.nm(1), hmax: units.um(1) },
});
const d = dissipation(dev.solve()), W = (p) => p.toFixed(1);
console.log(d.input.map((x) => `${x.work} ${W(x.power)}`).join(', ')); // => light: light 'sun' 145.9
console.log(d.out.map((x) => `${x.terminal} ${W(x.power)}`).join(', ')); // => left 0.0, right 89.8
console.log(`${W(d.total)} ${d.unit}`); // => 56.1 W/m²
console.log(d.parts.map((p) => `${p.label} ${W(p.power)}`).join(' · ')); // => h⁺ transport in 'emitter' 4.1, e⁻ transport in 'base' 31.2, e- + h+ = 0 in 'base' 20.5
// (and e⁻ transport in the emitter 0.0, h⁺ in the base 0.0, recombination in the emitter 0.3)

// Where along the cell: the power in the base's last micron, by the back contact.
const { x, density, volume } = d.profile, back = units.um(59.5);
const electrons = d.byMechanism.find((m) => m.mechanism === 'transport' && m.species === 'e-');
const near = (rho) => rho.reduce((a, v, k) => a + (x[k] >= back ? v * volume[k] : 0), 0);
console.log(W(near(density)), W(near(electrons.density))); // => 24.7, 24.7
```

Of the 146 W/m² the light gives the pairs, 90 is delivered and 56 is lost, and the largest loss
isn't recombination in the base (20.5) but electrons running down their quasi-Fermi level (31.2),
most of it (24.7) in the last micron before the back contact. That contact holds both carriers at
the metal's level, a sink, so the electrons made deep in the base that diffuse there instead of to
the junction fall the whole way from their quasi-Fermi level to the metal's. A back-surface field
or a passivated contact is what keeps that power. The holes do the same at the front, through the
emitter (4.1).

What the book counts:

- **Free energy, not heat where it's released.** Each part is T times the entropy its channel
  produces. The heat a thermometer would see differs locally by the reversible (Peltier and
  Thomson) heats where carriers change their entropy, at a junction or a contact. In a device driven
  electrically between like contacts those integrate to nothing, so the totals agree, but the
  profile is the lost work's, not the heat's.
- **The light's input is the pairs' free energy.** A light brings in what it makes its pairs with,
  at their levels ($`\bar\mu_{e^-} + \bar\mu_{h^+} = \Delta\mu`$, the quasi-Fermi levels' split), not
  the photons' energy ħω, and that gap has two parts. ħω − E_g heats the lattice at once, as the hot
  carriers cool to the band edges. E_g − Δμ is free energy lost to the entropy of making dilute
  pairs, but no heat yet: the pairs still carry their enthalpy, about E_g each, and it's released as
  heat where they recombine (or as Peltier heat at the contacts). So where recombination happens,
  the heat is about R·E_g, while this book's part there is R·Δμ.
- **"Recombination" is the reaction's own channel.** Minority carriers that reach an ohmic contact
  recombine there in a device physicist's words, but an equilibrium contact holds their level, so
  what they lose shows up as their transport just inside it (as above). A contact passed at a
  surface velocity is a `transfer` part, a sheet at the contact.
- **The device's edge.** What leaves at a terminal is counted at the device's edge, inside a
  drive's series resistance `R`, whose I²R is outside the book.
- **The result itself.** It must be the one the call returned: a copy no longer knows its device.

### While it moves

Of an `advance()`'s result, the same call answers for a battery charging, a capacitor discharging or a
nerve firing. Two fields carry what a steady state doesn't have:

- `stored`, `{ total, parts }`: the power each store of free energy is taking up at that instant
  (negative: giving back). A part is `{ label, store, power, … }`: `'chemical'` is a species in a region
  or on a surface (`species`, `region`, …), `'field'` the electric field in a region, `'capacitor'` a
  membrane's, a plate's or an electrode's charge, or a double layer. One species' part alone moves with its $`\mu^\circ`$, a choice of zero: where
  species react (electron–hole pairs, a couple), read their sum. Now `input = total + Σ out +
  stored.total` (with `ties` and `residual`, round-off and the solver's own tolerance), so a bar chart of what is burnt, stored and
  delivered adds up on every frame. A steady state's `stored.total` is 0.
- `run`: the same book in joules (J/m²), summed over every step since the run began, at `run.from` on
  the state's clock. Each entry has an `energy` in place of a `power`, and `run.stored` is the free energy
  gained since the start: what is left in the device. The run goes on through a chain of `advance()`
  calls, a switch from `V` to `I` included, so a frame loop reads it without adding anything up; a
  `solve()`, an `edit()` or a `regrid()` begins a new one.

A run has two entries of its own:

- **A jump** (`mechanism: 'jump'`, its place `'the circuit'`) is what was lost at the instant the drive
  stepped. A source that charges a capacitor at once does twice the work the capacitor keeps. The other
  half goes in whatever the charge crossed, however small its resistance.
  At that instant, before any step (a frame whose `budgetMs` ran out there), only `run` is known: `out` and `stored` as powers are NaN.
- **`stepError`** is what the time steps leave between the joules they passed and the change in what is
  stored, of either sign: the run's honest error bar. At the default `rtol` it's mostly about a thousandth
  of what is lost. Where little is lost beside what moves (a battery charged gently), or the steps
  are loose, it can be a tenth of it or more: draw it beside the rest, and tighten `rtol` to shrink it.
  It counts what is stored: where nothing is (a wire's heat under a changing voltage) it's 0, and the total is right to about 1%.
  Under `promise: false` it keeps the steps' books alone, not how far the path strayed: a nerve's heat under
  a current ramp read 46% low beside a `stepError` a thousandth of that. Take a heat from a call with the promise.

```js
import { compile, units } from 'driftlet';
import { aqueous, dissipation } from 'driftlet/kit';

// Salt water between two blocking plates: charge them at once, or slowly, and see what it costs.
const salt = { 'Na+': 100, 'Cl-': 100 }, plate = { V: 0, capacitance: { C: 0.2, zeroCharge: 0 }, species: { 'Na+': 'blocked', 'Cl-': 'blocked' } };
const dev = compile({
  T: 298.15,
  library: [aqueous(['Na+', 'Cl-'])],
  regions: [{ name: 'water', material: 'water', length: units.um(1), c0: salt }],
  contacts: { left: plate, right: plate },
  grid: { hmin: units.nm(0.3), hmax: units.nm(50) },
});
const rest = dev.solve(), uJ = (x) => (1e6 * x).toFixed(1);
const atOnce = dev.advance({ from: rest, by: 2e-4, V: { right: 0.1 } });
const slowly = dev.advance({ from: rest, by: 2e-4, V: { right: { t: [0, 1e-4], values: [0, 0.1] } } });
for (const r of [atOnce, slowly]) {
  const { run } = dissipation(r), work = -run.out.reduce((a, t) => a + t.electrical, 0);
  console.log(`${uJ(work)} µJ/m² put in, ${uJ(run.stored.total)} stored, ${uJ(run.total)} lost, ${uJ(run.stepError)} the steps' error`); // => 787.3, 394.0 stored, 393.7 lost, 394.5, 394.0 stored, 0.5 lost
}
```

Charged at once, half the work is lost; over 100 µs, long beside the cell's charging time, almost none is.

Beside a bath, `stored.total` alone isn't a physical number. A species' part counts its μ° with its
amount, so an ion that comes in from a bath carries its μ° from the terminal's `chemical` into `stored`.
Only their sum is free of the μ° table: read `stored.total + Σ chemical` there (a membrane discharging
between two baths gives up exactly what it burns). In a sealed device, a capacitor or a whole battery,
`stored.total` is what it holds.
