# The kit

`driftlet/kit` writes the pieces of a definition that are tedious by hand, on this page: contacts, data,
sunlight, traps, half-reactions, channels, waveforms, liquid junctions, a whole published cell. Two more pages
hold the rest: [checking](checking.md) (`describe`, `check`, `dissipation`) and [pages](pages.md) (`live`, Workers,
`traces`, `bandDiagram`, `lineChart`, `particles`).

It never makes a physical choice: alignments, offsets, rate constants and every other physical input stay
yours to give. (The one exception is a [curated cell](#a-curated-cell-ionmongers-perovskite), a whole device
from a published parameter set, with that code's own results to check a run against.) Every helper returns plain
data (JSON-able, so it can be printed, edited and posted to a Worker), or a number or array read from a result,
and refuses a bad argument with a `KitError` that names the fix; `live()` and `particles()` return objects with methods. Nothing here solves
or compiles but `check(r)`, which solves the result's device again, `describe(def)`, which compiles it, and `live(def)`, a device of its own.

The definition itself is written directly ([its page](definition.md)). 1.x's kit built it for you (`build`,
`layer`, `injector`, …); those helpers are retired, and each throws its 2.0 form
([below](#what-1xs-kit-did-that-the-definition-does-now)). The data library, with sources, is in [data](data.md).

## Contacts

`ohmic()` and `bath()` write a contact: its drive, its terminal, and how it holds each species.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0.5 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
console.log(JSON.stringify(ohmic({ V: 0.5 }))); // plain data: {"V":0.5,"terminal":"e-","phi":"bulk","species":{"e-":{"type":"equilibrium","offset":0},"h+":{…}}}
const r = dev.solve();
console.log(`I = ${r.terminals.right.current.toFixed(1)} A/m²`); // => I = 2206.8 A/m²
```

- **`ohmic({ carriers, V | I | R, phi })`** holds each carrier in equilibrium with a metal at the
  terminal's voltage, every offset 0. The default carriers are `['e-', 'h+']`, an
  infinite-recombination contact, so a bias across a doped bar drives its majority carriers too. It
  holds both at their dark densities: at the ends of a lit bar the majority is pinned down with the
  minority, and most of the voltage drops there, so give a photoconductor's contacts the majority alone,
  `ohmic({ carriers: ['e-'], phi: { type: 'pinned', zeroCharge: 'neutral' }, V })`. (With `'uncharged'` the
  current stands still, unsaid, past what diffusion brings: at 1 V, half of Ohm's in 10 µm of 1e14 cm⁻³.)
  In weak light the bar conducts as the majority's q·µ·n. The minority can't leave: past 0.1 V it
  piles up at one end; light adds less.
  `['e-']` is the current collector on a metal region. The terminal is the electrons (or the first
  carrier), and its φ law is `phi`, by default `'bulk'`, the charge-neutral end (any contact's φ
  law: [contacts](terminals.md#contacts)).
- **The drive** is the contact's default: `V` (held, V), `I` (a held current, A/m² into the
  device), or `V` with `R` (a source behind a series resistance, Ω·m²). A call's controls replace
  it (`dev.solve({ V: { right: 0.4 } })`). A waveform is refused here: it's a control of
  `advance()`, never part of the device.
- **A `'bulk'` end beside ε > 0 needs every charged species there held in equilibrium.** So
  `ohmic()` alone is refused beside a trap's states, and so is `ohmic({ carriers: ['e-'] })` on a
  semiconductor that has holes. Both take a plate at the neutral end's alignment,
  `ohmic({ V, phi: { type: 'pinned', zeroCharge: 'neutral' } })`, which gives `'bulk'`'s answers
  where `'bulk'` is admitted (the refusal names it; see [contacts](terminals.md#contacts)). The kit
  never picks the plate for you: it is another boundary condition, holding the field's charge under
  bias where `'bulk'` holds the end neutral.
- **`bath(c, { reference, V | I | R, offset, sealed, material })`** holds a composition `c`
  (mol/m³ by species, each above 0, neutral together) at its level, and reads its voltage through
  a named `reference`. Its material's statistics supply the [excess at that composition](terminals.md#contacts).
  There is no default reference:
  - a species of the bath (`'Cl-'`): the terminal's voltage is that ion's level. That's an
    electrode reversible to the ion whose other participants are elements in their standard
    states (for Cl⁻ a chlorine electrode), which is all one needs between two alike.
  - a kit electrode (`AgAgCl`, `RHE`): the terminal's voltage is that electrode's wire, dipped in
    the bath, at the bath's own chloride or pH. An Ag/AgCl wire sits $`-\mu^\circ_{\mathrm{AgCl}}/F`$ below the chloride
    level at the device's temperature (1.138 V at 25 °C).
  - `'phi'`: the terminal's voltage is the bath's φ, an ideal salt bridge, the convention of
    membrane potentials. It's exact only between ideal solutions of one material, so every bath
    of the device must then be read so, and 2.0 refuses it elsewhere.

  `offset` (V) places the reference species relative to the terminal, its level at V + `offset`; it adds to
  a kit electrode's own. To read against SHE, `{ reference: SHE, offset }` with `offset` the proton's
  (RT/F) ln a (−0.414 V at pH 7): without it `SHE` in a bath off 1 M H⁺ is an RHE, and the result
  warns, `definition.she`, giving the number. With kit aqueous data `'phi'` is the SHE scale too.
- **Every species that moves in the end region is in `c` or in `sealed`.** A bath is a reservoir,
  so a species it holds none of is given as 0 or a trace (0 is read as a trace, 1e-6 of the most it holds),
  which holds it near zero there. `sealed: ['K+']` says instead that the bath
  holds the species back, a wall to it. Leaving a species out of both is refused, because the two
  are different physics, as the example below shows.
- **A bath of its own material**: `material: 'water'` is a solution outside the end region (an ion
  exchanger's, say). Its composition is then neutral alone, and a Donnan step joins it to the end
  region at the contact.
- **In a Maxwell–Stefan material** a bath's composition must fill its volume,
  $`\sum_i \bar v_i c_i = 1`$ (refused otherwise, naming the concentration that fills it); a species
  taking room that the bath seals is what fills it. In a strictly neutral liquid under a closure of
  volumes the levels are full potentials, and a bath writes them at the **ambient pressure**, the
  pure solvent's:
  $`\mu_i = \mu_i^\circ + RT\,[\ln(c_i/c_\mathrm{ref}) + \bar v_i(1/\bar v_S - c_T)]`$ with
  $`c_T = \sum_i c_i`$ and $`\bar v_S`$ the solvent's partial molar volume. So pure solvent reads
  $`\mu^\circ + RT\ln(c_S/c_\mathrm{ref})`$, a level written by hand as
  $`\mu^\circ + RT\ln(c/c_\mathrm{ref})`$ agrees with a bath's in the dilute limit and differs by
  $`RT\bar v_i(c_T - 1/\bar v_S)`$ beyond it, and two baths at the ends of one liquid at different
  pressures are refused. The solvent is the liquid's one neutral species taking room; where
  several do (sucrose in water), name it, `maxwellStefan: { closure: { volumes, solvent: 'S' } }`.

```js
import { compile } from 'driftlet';
import { aqueous, bath, henderson, IONS } from 'driftlet/kit';

// HCl | KCl, 100 mM each, read by two chloride electrodes: the cell's voltage is the junction's.
const cell = (left, right) =>
  compile({
    T: 298.15,
    library: [aqueous(['H+', 'K+', 'Cl-'], { epsr: 0 })],
    regions: [{ name: 'junction', material: 'water', length: 100e-6 }],
    contacts: { left, right },
    grid: { hmin: 1e-6, hmax: 1e-6 },
  }).solve();
const mV = (r) => `${(1e3 * r.terminals.right.V).toFixed(2)} mV`;
const HCl = { 'H+': 100, 'Cl-': 100 }, KCl = { 'K+': 100, 'Cl-': 100 }, trace = 1e-4;

// each bath holds the other's cation at a trace: the ions cross, and the junction forms
const open = cell(
  bath({ ...HCl, 'K+': trace, 'Cl-': 100 + trace }, { reference: 'Cl-', V: 0 }),
  bath({ ...KCl, 'H+': trace, 'Cl-': 100 + trace }, { reference: 'Cl-', I: 0 }),
);
console.log(mV(open), `(Henderson: ${(1e3 * henderson(HCl, KCl, IONS)).toFixed(2)})`); // => 26.85 mV
// each bath a wall to the other's cation: each is shut in, and nothing forms
const walled = cell(bath(HCl, { reference: 'Cl-', V: 0, sealed: ['K+'] }), bath(KCl, { reference: 'Cl-', I: 0, sealed: ['H+'] }));
console.log(mV(walled)); // => 0.00 mV
```

## Library pieces and tables

A definition's `library` is a list of pieces, each `{ species, materials }`, merged by name. A
species given twice must agree (one may leave out its `cRef`). A material given by two pieces is merged where
their species are disjoint or the same: `[aqueous(['H+', 'Cl-']), { species: [{ name: 'H2', z: 0, cRef: 1000 }],
materials: { water: { species: { H2: { D: 5e-9, mu0: 17.6e3 } } } } }]` is one water. A field
both pieces give (`epsr`, `T`, `mu0T`, `statistics`, …) must be equal, and one the add-on leaves out
is the first piece's. What the merge would leave wrong is refused by name: a species added to a
material with `maxwellStefan` unless the add-on gives its pairs (`maxwellStefan: { D: { 'H2|H2O':
… } }`, merged in), and an ion added beside non-ideal `statistics` unless the add-on gives its
statistics (a model like the first piece's, with the new ion, joins it; a Debye–Hückel model that
differs from the first piece's in any field is refused, naming it, since a solution has one ionic
strength). A conductor is given once.

- **`semiconductor(name, { T, material })`**, **`aqueous(names, { epsr, T, material, D })`** and
  **`metal(name, { material })`** write pieces from the [data library](data.md), whose tables are
  `SEMICONDUCTORS`, `IONS`, `METALS`, `H2O` and `WATER_EPSR`. A piece made without a
  `T` follows the device's; one made at a `T` is refused in a device at another. `fixed: { H2O }`,
  liquid water's μ°, goes with it; `waterMu0(T)` gives that in J/mol at T (273.15 to 323.15 K).
- **A piece is plain data.** To add a species the tables lack, edit the piece:
  `lib.species.push({ name: 'H2', z: 0, cRef: 1000 })` and
  `lib.materials.water.species.H2 = { D: 5e-9, mu0: 17.6e3 }`. Tables give an aqueous μ° at 1 mol/L, so its `cRef` is
  1000 mol/m³: the gas at 1 bar (μ = 0) then dissolves to 1000·e^(−17.6e3/RT) = 0.83 mol/m³, as it does.
- **`tabulate(f, { x0, x1, n })`** samples a function at `n` evenly spaced points (201 by default)
  from `x0` to `x1`, in the device's x. It returns `{ x, values }`, the table a definition takes
  where a function can't go (a definition is plain data): a `c0`, a doping profile, a [grade](definition.md#graded-regions).
- **`units`** converts into SI from the units people type (`perCm3`, `perM3`, `molar`,
  `millimolar`, `eV` → J/mol, `nm`, `um`, `mm`, `mV`, `uAperCm2`, `mAperCm2`, `uFperCm2`,
  `mSperCm2`, `cm2PerS`, `cm3PerS`, `cm6PerS`) and back out for display (`toPerCm3`, `toMolar`,
  `toEV`, `toNm`, `toUm`, `toCm2PerS`). `driftlet` exports it too.

### Sunlight

`solarPhotonFlux(Eg)` gives the [AM1.5G reference photon flux](data.md#sunlight) above a finite,
nonnegative gap in eV, in mol/(m²·s). Use 0 for the full spectrum. A beam also needs an absorption
coefficient and a uniform generation rate needs the absorbed fraction and layer thickness.

`siliconSunlight({ material = 'Si', suns = 1 } = {})` returns five named beams for a definition's
[`light`](definition.md#light), fitted to cumulative absorption in 300 K crystalline silicon from 10 nm
to 1 mm. `suns` scales the fluxes at fixed spectral shape. Zero keeps the beam names with zero
flux so a slider can edit the same paths. It is silicon's alone (warning `light.silicon` on another semiconductor). `SILICON_SUNLIGHT_POWER` gives the full-spectrum
irradiance (`incident`) and irradiance by beam name (`bands`), in W/m² at one sun.

```js
import { FARADAY } from 'driftlet';
import { siliconSunlight, solarPhotonFlux } from 'driftlet/kit';

const light = siliconSunlight(); // use as def.light, or spread into it with other sources
console.log((FARADAY * solarPhotonFlux(1.12) / 10).toFixed(2)); // => 43.81 (mA/cm² if all are collected)
console.log(Object.keys(light).join(', ')); // => sun1, sun2, sun3, sun4, sun5
```

### Traps

**`trap(piece, { density, tauN, tauP, n1, charge, name, material, T })`** adds a trap level that
holds charge to a semiconductor's piece: its two states as immobile species (`X0`/`X-` for
`charge: 'acceptor'`, the default; `X+`/`X0` for `'donor'`), filled and emptied by capturing
electrons and holes. It returns `{ library, bulkReactions, c0, trap }`: the piece to list in place
of the one given, the two capture reactions, the trap's total split half full, and the trap's own
numbers. `trapC0(t, { donors, acceptors })` splits the same total as a layer of that doping holds
it at equilibrium, a start nearer where the solve ends.

In steady state a trap recombines at the [`srh` law](definition.md#bulk-reactions)'s rate with the
same `tauN` and `tauP` (s, at that density) and `n1` (mol/m³, default $`n_i`$); unlike `srh`, its
charge is in Poisson's equation. `n1` is the trap's level $`E_t`$, as the electron density that
would half-fill it under Boltzmann statistics. A second trap in the same material needs its own
`name` (the default is `'X'`): `trap(t1.library, { …, name: 'Y' })`.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor, trap, trapC0 } from 'driftlet/kit';

const ND = units.perCm3(1e17), NA = units.perCm3(1e16);
const t = trap(semiconductor('Si'), { density: units.perCm3(1e15), tauN: 1e-6, tauP: 1e-6 });
console.log(t.bulkReactions.map((b) => b.equation).join(', ')); // => e- + X0 = X-, X- + h+ = X0
// (the trap's states sit at each contact, so each is a plate at its neutral end's alignment)
const plate = (V) => ohmic({ V, phi: { type: 'pinned', zeroCharge: 'neutral' } });
const r = compile({
  T: 300,
  library: [t.library],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: ND, c0: trapC0(t, { donors: ND }) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: NA, c0: trapC0(t, { acceptors: NA }) },
  ],
  contacts: { left: plate(0), right: plate(0.3) },
  bulkReactions: t.bulkReactions,
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
}).solve();
// (the srh law with these lifetimes gives 1.047)
console.log(r.terminals.right.current.toFixed(3), 'A/m²'); // => 1.045
```

## Reactions and half-reactions

Reactions are written as equations, `'Ag+ + e- = Ag(s)'`, in the definition itself (a face's, a
port's, the bulk's: see the [device reference](faces.md#interfaces)). A coefficient is an integer
and a space (`2 e-`); names may start with digits (`3He`).

- **`half(equation, fixed)`** writes a half-reaction, electrons `e-` on exactly one side, as plain
  `{ equation, fixed }`. `fixed` gives the μ (J/mol) of each participant that isn't a species of
  the device (a solid, the solvent, a gas at a set pressure). Spread it into a face reaction with
  its kinetics: `{ ...half('Fe3+ + e- = Fe2+'), k0, alpha }`.
- **`level(r, half)`** is the electronic level the couple implies at each node, as an electron
  voltage: where an electrode exchanging electrons by that couple would sit in equilibrium with
  the local composition. It's the couple's redox level (`NaN` where a participant is absent, and
  refused, naming it, where one is absent at every node: inside an insertion host Li⁰ is the species
  and Li⁺ none, so `half('Li+ + e- = Li')` has no electron level there, and the refusal writes out
  Li⁺'s own level in equilibrium with the host's lithium and electrons,
  $`V_{\mathrm{Li}^+} = (\mu_\mathrm{Li} - \bar\mu_{e^-})/F`$, with its code; see
  [reading level diagrams](visualization.md)). With `{ standard: true }` every species is at its
  reference concentration instead, at its standard level $`\mu^\circ + zF\phi`$ (`r.muStd`; a
  neutral species' $`\mu^\circ`$ alone).
- **`SHE`**, **`RHE`** and **`AgAgCl`** are the kit's reference electrodes, each `{ equation, fixed, ion,
  offset }`: the couple with its solids' and gas's μ, the ion it exchanges, and that ion's level
  above the wire's electrons. `SHE` is
  2 H⁺ + 2 e⁻ ⇌ H₂ with $`\mu_{\mathrm{H_2}} = 0`$. What chemists call SHE is its standard level,
  `level(r, SHE, { standard: true })`, $`\phi`$ at every T with kit aqueous data. Its level in the solution as it is,
  `level(r, SHE)`, is the proton's, `r.V['H+']`: the reversible hydrogen electrode, 59 mV lower per pH
  unit. `RHE` is the same electrode under that name. `AgAgCl` is
  AgCl + e⁻ ⇌ Ag + Cl⁻, a wire in the solution's own chloride (not the saturated-KCl electrode, 0.197 V). The object's fields give the offset and AgCl's μ° at 25 °C
  (1.13788 V and −109.789 kJ/mol). As a reference, it uses the device's T between 0 and 50 °C,
  including in a port's bath, `level(r, AgAgCl)`, `traces()` and
  `zeroCharge: { E, vs: { ...AgAgCl, at: { 'Cl-': 1000 } } }`. Outside that range, or in
  `level()` with a detached copy of a result, it reads the 25 °C offset.
- **`agAgCl(T)`** gives the same electrode shape with its offset and fixed μ at T (273.15 to
  323.15 K). Use it for a detached result or to supply the solids' μ in a reaction,
  `{ ...half(AgAgCl.equation, agAgCl(T).fixed), k0 }`. A custom reference may give
  `{ ion, offset }` with its own constant offset. Where a reference carries an equation and
  fixed μ, they must agree with its offset.

```js
import { compile } from 'driftlet';
import { aqueous, metal, ohmic, half, level, polarization } from 'driftlet/kit';

const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 });
// a silver face at its measured rate: a Stern capacitor assumed uncharged at rest, its diffuse layer analytic
const zeroCharge = { E: 0, vs: { ...silver, at: { 'Ag+': 10 } } };
const face = { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.3 }, reactions: [{ ...silver, k0: 2.5, alpha: 0.26 }] };
const r = compile({
  T: 298.15,
  library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')],
  regions: [
    { name: 'anode', material: 'Ag', length: 1e-6 },
    { name: 'cell', material: 'water', length: 10e-6, c0: { 'Ag+': 10, 'NO3-': 10 } },
    { name: 'cathode', material: 'Ag', length: 1e-6 },
  ],
  interfaces: { 'anode|cell': face, 'cell|cathode': face },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.05 }) },
  grid: { hmin: 0.1e-6, hmax: 0.5e-6 },
}).solve();
const redox = level(r, silver); // V_Ag⁺(x) in the solution, NaN in the metals
console.log(`redox level at mid-cell: ${redox[r.x.length >> 1].toFixed(4)} V`); // => 0.0306 V
// The left electrode's polarization curve, 0.2 V either side of its own level (see below).
const own = r.V['e-'][0];
const curve = polarization(r, { interface: 'anode|cell' }, Array.from({ length: 81 }, (_, j) => own - 0.2 + j * 0.005));
console.log(curve.reactions[0].level.toFixed(4), curve.current[40].toFixed(4), r.terminals.left.current.toFixed(4)); // => 0.0011, -277.9887, -277.9887 (the couple's level there; the current at the metal's own level is the solve's)
```

### Polarization curves: an Evans diagram

`polarization(r, where, V, { surface })` evaluates every electrode reaction at one spot, with the
solution beside it held as the result has it and the metal's level set to each `V` (a number or a
list). It works at a face with a metal on one side (`{ interface: 'A|B' }`, V the carrier's
voltage at the metal's edge, `r.V['e-']` there) or at a spot of an
[electrode port](terminals.md#electrodes-spread-through-a-window) (`{ port: name, x }`, V its
terminal's, with its surface's coverages there held too).

It returns `{ V, current, reactions }`, plain arrays per V. Each reaction has its `rate`
(mol/(m²·s), forward as written), its partial `current` (A/m², anodic positive: into the solution)
and its `level`, where the rate vanishes (the couple's redox level there, as `level()` gives it).
A chemical step at a face (`2 H = H2` beside `H+ + e- = H`) comes back too, with its rate, no
current, and a level of NaN. The net `current` is their sum. Plotting log|current| against V gives
the Evans diagram. The net crosses zero at the spot's open-circuit potential, between the couples'
levels, and the metal's actual level is where the solve put it. Against SHE, subtract
`level(r, SHE, { standard: true })` at the spot; `level(r, RHE)` gives the RHE scale.

The rates are the solver's own compiled laws with the metal's level moved, so at the result's
level each is the result's to the last bit, a fast couple's near-equilibrium remainder too, and a
kinetics the solver gains is `polarization`'s with it. The result must be the one the call returned:
a copy (spread, cloned or posted) no longer knows its device, and is refused. So is a result made by
another copy of driftlet on the page (two bundles, or one beside `src/`), saying so: each copy knows
only its own results, and every helper above reads them the same way.

An electrode's surface (a face's or a port's) is held too by default. With
`{ surface: 'equilibrium' }` its coverages are re-equilibrated at each V instead: the steady-state
curve, where a passive film's active–passive peak shows (`curve.bare` and `curve.theta` give the
bare fraction and each species' coverage along it). Each reaction with surface species is at
equilibrium there, as far as they're independent (where two would set one species, the faster
does: the one with the larger exchange rate, with the surface as the result has it), and what they
leave free keeps its amount from the result: a tethered couple's total $`\theta_R + \theta_O`$,
with only its ratio set by V, or a species no reaction touches. Those reactions come back
`equilibrated: true`. At equilibrium they aren't idle: at the steady state each surface species is
made as fast as it's used, so an equilibrated step's rate is what that balance asks of it, given
the others' rates from their kinetics. The others limit the current, and the curve is the
quasi-equilibrium one: with Volmer (`H+ + e- = H`) faster than Tafel (`2 H = H2`), Volmer is
equilibrated and passes twice Tafel's rate, the Tafel-limited curve, whichever is listed first.

That needs the equilibrated step to be fast for what it passes. Passing a rate $`r`$ takes it an
affinity of about $`r/r_0`$ ($`r_0`$ its exchange rate), and the coverages it sets are about that
fraction off the surface's steady state, so past a tenth the curve is refused at that V, saying
which step and by how much: mixed control (Volmer and Tafel at the same k0), or a fast step
starved of sites (Volmer at a k0 of 1e2 against Tafel's 1e-3, in 100 mM acid, holds to −0.5 V,
its bare fraction within 5% of a solve's there, and is refused at −0.6 V, where Volmer would pass
0.42 of its exchange rate). There the surface's steady state is a solve's, at that level.

Concentrations are held, so these are the curves of that instant (for a mixed potential, the
kinetic picture). Away from the actual level the composition beside the electrode would change,
which is the transport the full solve accounts for.

## Channels

**`hodgkinHuxley({ T, g, leak, names })`** writes Hodgkin and Huxley's squid-axon membrane for a
[membrane face](faces.md#voltage-gated-channels): `{ gates, gating, species }`.

- `gates` are m, h and n, their 1952 rates at 6.3 °C scaled to `T` by Q₁₀ = 3. It's a squid's
  membrane: the gates outrun the capacitance as it warms, so its spike shrinks past about 298 K and at 37 °C
  a kick barely fires it (integrating their equations alone gives the same). For a nerve page keep `T` from 280 to 298.
- `species` are their linear conductances, `{ type: 'conductance', G, gates }`: Na⁺ (120 mS/cm²,
  gated m³h), K⁺ (36, n⁴) and a leak (0.3). Each current is g(V − E), E the ion's Nernst level
  between the two sides. `g: { Na, K, leak }` overrides them (S/m²), `leak` names the leak's ion
  (`'Cl-'` by default) and `names: { Na, K }` the other two.
- `gating` is `{ voltage: 'bath-to-bath' }`: their rates were fitted in the voltage between two
  electrodes in the baths. The face says which side is inside, and `compile` translates the rates
  to the membrane's own drop, in series with its diffuse layers.

Spread them into the face beside its capacitance, adding the other species' links:

```js
import { compile, units } from 'driftlet';
import { aqueous, bath, hodgkinHuxley, pulse } from 'driftlet/kit';

// A space-clamped squid axon at their 6.3 °C: sea water on the left, axoplasm on the right.
const T = 279.45, hh = hodgkinHuxley({ T });
const outside = { 'Na+': 400, 'K+': 16, 'Cl-': 380, 'A-': 36 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 };
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T }); // D at their temperature
water.species.push({ name: 'A-', z: -1, cRef: 1000 }); // the anions that don't cross
water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
const dev = compile({
  T,
  library: [water],
  regions: [
    { name: 'out', material: 'water', length: 1e-6 },
    { name: 'in', material: 'water', length: 1e-6 },
  ],
  interfaces: {
    'out|in': {
      capacitance: { C: units.uFperCm2(1) },
      diffuse: { epsr: 85 },
      gates: hh.gates,
      gating: { ...hh.gating, inside: 'in' },
      species: { ...hh.species, 'A-': 'blocked' },
    },
  },
  contacts: { left: bath(outside, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', I: 0 }) },
  grid: { hmin: 20e-9, hmax: 0.2e-6 },
});
const rest = dev.solve();
console.log(`rest: ${(1e3 * rest.terminals.right.V).toFixed(1)} mV`); // => -65.1 mV
// 20 µA/cm² into the axoplasm for half a millisecond
const stimulus = pulse({ start: 0.5e-3, width: 0.5e-3, amplitude: units.uAperCm2(20) });
const spike = dev.advance({ from: rest, by: 4e-3, I: { right: stimulus }, record: { every: 0.05e-3 } });
const V = spike.trace.terminals.right.V, k = V.indexOf(Math.max(...V));
console.log(`peak: ${(1e3 * V[k]).toFixed(1)} mV at ${(1e3 * spike.trace.t[k]).toFixed(2)} ms`); // => 39.4 mV at 2.65 ms
```

Along a [membrane port](terminals.md#a-membrane-through-a-window-gated-channels) (an axon along x),
each link's conductance is per volume: `hodgkinHuxley({ T, area })`, `area` the membrane per
volume (2/a for radius a), writes each `G` times it, and its `{ gates, species }` spread into the
port.

`ghkCurrent(z, inside, outside, V, T)` is the Goldman–Hodgkin–Katz current at unit permeability
(A/m² per m/s, outward, V = φ_in − φ_out), finite at any V. GHK currents rectify, so a
`permeability` link whose chord conductance at V is g has
P = g (V − E) / `ghkCurrent(z, inside, outside, V, T)`.

## Waveforms

Waveforms are plain `{ t, values, repeat? }`, piecewise linear on the state's clock, for a
terminal's `V` or `I`, or a [`light`](definition.md#light), in `advance()`'s controls. A step is two points at one time.

- **`pulse({ start, width, amplitude, rise, base })`**: from `base` up to `base + amplitude` at
  `start`, held for `width`. With a `rise` both edges are ramps of that length, and it keeps its
  area, `amplitude · width`; with none they're jumps.
- **`square({ high, low, period, duty })`**: `high` for `duty · period` (half by default), then
  `low`, repeating from t = 0.
- **`triangle({ from, to, period })`**: `from` → `to` over half a period and back, repeating (a
  voltammogram's sweep).
- **`ramp({ from, to, duration, start })`**: `from` → `to` over `duration`, then held.
- **`shift(wave, by)`** moves a waveform later by `by` seconds, or starts it at a result's time:
  `shift(pulse({ start: 1e-3, … }), r)` is 1 ms after `r`. The clock is absolute and the state
  carries it, so a second `advance` handed the same `pulse` finds it in the past, and reads its
  last value throughout (with the warning `advance.past-waveform`, said once along a chain of calls,
  so a paced loop that hands every frame the whole wave hears it once); `shift` is the spelling for
  "from now". The other way round, a frame that stops inside a wave and a next call that doesn't
  name it hold the wave at its value there (warning `advance.waveform-dropped`): hand every frame
  the wave, until it has ended. Late on the clock a short
  segment can't be placed: at $`t = 10^9`$ s the clock's resolution is 0.12 µs, so a 10 ns ramp
  would round to a step, and `shift` refuses any segment it would move by more than $`10^{-3}`$ of
  its length (run such a transient on a clock near zero).

The example below drives a port with a pulse and reads the transient at a point with
`record: { every, probes }`: `r.trace` holds each terminal's
`V`, `current` and charge `passed` at the recorded times, and `r.trace.probes[j]` each probe's
reading. Whole profiles to scrub through are the results of advances chained by `from`, each a
frame.

```js
import { compile, FARADAY, units } from 'driftlet';
import { ohmic, semiconductor, pulse } from 'driftlet/kit';

// Holes injected for 0.5 µs into n-Ge under 10 V/cm (Haynes–Shockley), read 1 mm downstream.
const ND = units.perCm3(1e15), W = 50e-6, width = 0.5e-6, tau = 20e-6;
const I = (0.01 * ND * FARADAY * W) / width; // 1% of n₀ over the window
const dev = compile({
  T: 300,
  library: [semiconductor('Ge')],
  regions: [{ name: 'bar', material: 'Ge', length: 3e-3, donors: ND }],
  contacts: { left: ohmic({ V: 3 }), right: ohmic({ V: 0 }) },
  // band-to-band recombination from the minority lifetime it gives: kf = 1/(τ·n_majority)
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Ge: 1 / (tau * ND) } }],
  // the injector: a port passing holes into a 50 µm window, 2.5 V above it at the peak current
  ports: { injector: { region: 'bar', window: [0.475e-3, 0.525e-3], terminal: 'h+', species: { 'h+': { type: 'conductance', G: I / (W * 2.5) } }, I: 0 } },
  grid: { hmin: 12.5e-6, hmax: 12.5e-6 },
});
const rest = dev.solve();
const run = dev.advance({
  from: rest,
  by: 8e-6,
  I: { injector: pulse({ start: 0.1e-6, width, amplitude: I, rise: 1e-9 }) },
  record: { every: 50e-9, probes: [{ x: 1.5e-3, species: 'h+' }] },
});
const seen = run.trace.probes[0], k = seen.indexOf(Math.max(...seen));
const excess = units.toPerCm3(seen[k] - rest.c['h+'][rest.x.length >> 1]);
console.log(`the pulse passes at ${(run.trace.t[k] * 1e6).toFixed(2)} µs, Δp ≈ ${excess.toExponential(1)} cm⁻³`); // => 5.45 µs, 6.7e+11 cm⁻³
```

The port is the injector. Its conductance is set small enough that at the peak
current the port sits a headroom (2.5 V here) above the window, so every node takes nearly the
same share, like a current source: where the window's level varies by ΔV, the shares vary by
±ΔV/(2·headroom). The recombination rate constant comes from a lifetime: a small
excess decays at $`1/(k_f(n_0 + p_0))`$, so that's τ where the majority is most of
$`n_0 + p_0`$.

## Liquid junctions

`henderson(left, right, ions, { T })` and `planck(left, right, ions, { T, steps })` give the
junction potential $`\phi_R - \phi_L`$ (V) between two neutral solutions (mol/m³ by ion), with
`ions` their `{ z, D }` (the data library's `IONS` has that shape). `T` is 298.15 K by default.

- **Henderson's** formula takes the junction to be the two solutions mixed in one proportion at
  every point (so every ion's mixing fraction follows the same curve). It's a closed form, exact
  for one salt, and what JPCalc and most electrophysiology corrections use.
- **Planck's** is the steady state of diffusion through a zone held between the two solutions,
  electroneutral and carrying no current, solved by shooting on the Nernst–Planck equations. It's
  exact for that junction, and equal to driftlet's own steady state between two baths. Its steps
  (`steps`, 4000 by default) are even in ln Σz²c, finest on the dilute side, where the field goes
  as 1/Σz²c. It checks itself against half its steps, and throws, naming `steps`, if they differ
  by more than a µV.

A neutral solute carries no current and feels no field, so it has no part in either: it's left out.

A junction growing freely from first contact is neither: simulate it, as a cold `advance()` from a `c0`
step (an ion one solution lacks at a trace, 1e-6 mol/m³). Its voltage is there once the step has spread over a few cells, about
hmin²/D; if the first steps stall at a step of 1 M, spread it over a few cells or give it coarser ones. For one salt all three agree; for mixtures they differ by up to a millivolt or so. Validated
against JPCalc (Henderson), and LJPcalc and JLJP (stationary Nernst–Planck), in
test/junction.test.js.

```js
import { henderson, planck, IONS } from 'driftlet/kit';

// 50 mM NaCl against 50 mM KCl, and a K-gluconate pipette (gluconate's D from its relative mobility, 0.33 of K⁺'s).
const ions = { ...IONS, 'gluconate-': { z: -1, D: 0.33 * IONS['K+'].D } };
console.log((1000 * henderson({ 'Na+': 50, 'Cl-': 50 }, { 'K+': 50, 'Cl-': 50 }, ions)).toFixed(2), 'mV'); // => -4.36 mV
const pipette = { 'K+': 140, 'gluconate-': 130, 'Cl-': 10 }, bath = { 'Na+': 145, 'K+': 5, 'Cl-': 150 };
console.log(`Henderson ${(1000 * henderson(pipette, bath, ions)).toFixed(2)} mV, Planck ${(1000 * planck(pipette, bath, ions)).toFixed(2)} mV`); // => Henderson 15.84 mV, Planck 16.28 mV
```

## A curated cell: IonMonger's perovskite

**`perovskiteCell({ V, light, bulkSRH })`** is IonMonger's default planar perovskite solar cell
(its `parameters_template.m`; Courtier, Cave, Walker, Richardson & Foster, J. Comput. Electron. 18,
1435 (2019)) as a plain definition, every parameter as IonMonger states it (print it to see them,
edit it to change one). Regions `'TiO₂'` (100 nm) | `'MAPbI₃'` (400 nm, mobile iodide vacancies
`'V+'` over an equal immobile background) | `'spiro-OMeTAD'` (200 nm), 298 K, Boltzmann statistics,
band edges on the vacuum scale with no dipole at either face. Each face passes its majority carrier
and recombines through interface SRH, which is IonMonger's interface law written out
($`n_1 = (d_E/n_0)\,n_i`$ at the TiO₂ face, $`n_i`$ at the spiro face); `bulkSRH` (true by default)
adds midgap SRH in the perovskite ($`\tau_n`$ = 3 ns, $`\tau_p`$ = 300 ns). The light, 1.4e21 photons/(m²·s) times `light` (suns), enters
through the TiO₂ and is absorbed in the perovskite at $`\alpha`$ = 1.3e7 /m. The TiO₂'s contact is held at
0 V and the spiro's at `V` (1.2 V by default), so a lit cell's photocurrent leaves by the spiro side:
its current into the device there, `r.terminals.right.current`, is negative. `V` is a number, the
definition's default drive; a scan is a waveform, given to a call as its control.

**`PEROVSKITE_SCANS`** holds IonMonger's own J–V scans of this cell: steady at 1.2 V under light,
then 1.2 → 0 → 1.2 V at seven rates from 1 mV/s to 1 kV/s, with bulk SRH (`full`) and without
(`noBulkSRH`). Per scan, `J0` (A/m², the current out at 0 V), each sweep's `Pmax` (W/m²) and `Voc`
(V), and the hysteresis index `hi`. driftlet's test suite runs every scan and holds it to IonMonger's
within 6e-4 in `hi`, 0.2 W/m² in `Pmax`, 1 mV in `Voc`, and the whole loop to 0.02 mA/cm² where the
curve is gentle and 0.5 mV where it is steep (about twice what it measures).

**`hysteresis(trace, { turn, terminal })`** reads the same figures from a run's trace: `r.trace` of an
advance with `record`, or one gathered across calls in the same shape. Either option may be left
out, and a number in their place is the turn (`hysteresis(trace, turn)`, 1.x's spelling, kept). `terminal` is the driven one,
by default the terminal whose V moves; the cell's voltage is its V less the other terminal's, and the
current out is −`current` (a trace's current is into the device), so power out V·I is positive where
the cell generates, whichever end is driven. Driven from its negative terminal, the cell generates
where its V and current out are both negative: read so (V < 0 at the loop's largest V·I), both are
flipped, so the voltage is the positive terminal's and `Voc` comes out positive from either end. `turn` (s) splits the loop, by default at the voltage's
extreme; each sweep is named by its direction, `rev` where the voltage falls and `fwd` where it
rises, whichever runs first. Per sweep, `Pmax` is the largest V·I among the trace's points and `Voc`
the voltage where the current out first falls through zero (interpolated; `NaN` if it never does).
It returns `{ rev, fwd, hi, turn }`, `hi` = $`(P_\text{max,rev} - P_\text{max,fwd})/P_\text{max,rev}`$. It refuses a sweep that
turns back, two sweeps the same way, and a sweep that delivers no power where a lit cell does (its
current out ≤ 0 at its short-circuit side, its lowest voltage read from the positive terminal: dark,
or the current's sign taken the wrong way).

```js
import { compile } from 'driftlet';
import { perovskiteCell, PEROVSKITE_SCANS, hysteresis } from 'driftlet/kit';

const rate = 10, half = 1.2 / rate; // V/s, s
const dev = compile(perovskiteCell()); // the spiro's contact held at 1.2 V
const held = dev.solve(); // preconditioned: the steady state at 1.2 V, lit
const scan = { t: [0, half, 2 * half], values: [1.2, 0, 1.2] };
const loop = dev.advance({ from: held, to: 2 * half, V: { right: scan }, maxStep: half / 240, record: { every: half / 240 } });
const ours = hysteresis(loop.trace), theirs = PEROVSKITE_SCANS.full.find((s) => s.rate === rate);
console.log(ours.turn); // => 0.12
console.log(ours.rev.Pmax.toFixed(1), theirs.rev.Pmax); // => 217.1 217.04
console.log(ours.fwd.Voc.toFixed(4), theirs.fwd.Voc); // => 1.1154 1.11509
console.log(ours.hi.toFixed(4), theirs.hi); // => 0.0023 0.00225
```

The [perovskite demo](https://marklundeberg.com/driftlet/demos/perovskite.html) runs this loop at
any rate as it animates, with the vacancies' layers beside it.

## Alignment from vacuum levels

`vacuumLevel`, `vacuumDipole` and `vacuumZeroCharge` turn vacuum-level estimates (electron
affinities, work functions, Trasatti's absolute SHE) into an interface's alignment. Each takes
the definition first (its library is read). See the [alignment guide](alignment.md).

## What 1.x's kit did that the definition does now

Each of these still imports, and throws a `KitError` naming its 2.0 form
([migration](migration.md#the-kit) has every row):

| 1.x | 2.0 |
|---|---|
| `build({ stack })`, `layer()`, `combine()` | the plain definition: `regions` with names, `interfaces: { 'A\|B': … }`, `contacts: { left, right }`, `library: [pieces]` |
| `alloy(from, to, L, opts)` | a [graded region](definition.md#graded-regions), `grade: { species, epsr }`, its profiles from `tabulate()` |
| `injector(…)` | a port with a conductance link and a driven `I` ([above](#waveforms)) |
| `recombination({ material, tau, majority })` | `bulkReactions: [{ equation: 'e- + h+ = 0', kf: { [material]: 1 / (tau * majority) } }]` |
| `photogeneration(…)` | `light: { name: { material, flux, alpha, from, to, toward, makes } }` |
| `recorder(dev, { every, times, probes })` | `advance({ from, by, record: { every \| times, probes } })` → `r.trace` |
