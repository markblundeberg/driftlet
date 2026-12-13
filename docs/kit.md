# The kit

`driftlet/kit` is the porcelain around the plain definition and its results. It writes the pieces
of a definition that are tedious by hand (a contact, a library piece, a waveform), and it reads a
result back (a redox level, a diagram's lines, a check that the answer holds up). It never makes a
physical choice. Alignments, offsets, rate constants and every other physical input stay yours to
give. The one exception is a [curated cell](#a-curated-cell-ionmongers-perovskite): a whole device
from a published parameter set, with that code's own results to check a run against.

Every helper returns plain data (JSON-able, so it can be printed, edited and posted to a Worker),
or a number or array read from a result, and refuses a bad argument with a `KitError` that names
the fix. Nothing here solves or compiles, with two exceptions: `check(r)` solves the result's device
again, and `describe(def)` compiles the definition. `particles(r)` returns a swarm with methods and
`live(def)` a device for sliders, the two that aren't plain data.

The definition itself is written directly, as the [device reference](device.md) describes. 1.x's
kit built it for you (`build`, `layer`, `injector`, …); those helpers are retired, and each throws
its 2.0 form ([below](#what-1xs-kit-did-that-the-definition-does-now)). The data library, with
sources, is in [data](data.md).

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
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
console.log(JSON.stringify(ohmic({ V: 0.5 }))); // plain data: {"V":0.5,"terminal":"e-","phi":"bulk","species":{"e-":{"type":"equilibrium","offset":0},"h+":{…}}}
const r = dev.solve();
console.log(`I = ${r.terminals.right.current.toFixed(1)} A/m²`); // => I = 2198.3 A/m²
```

- **`ohmic({ carriers, V | I | R, phi })`** holds each carrier in equilibrium with a metal at the
  terminal's voltage, every offset 0. The default carriers are `['e-', 'h+']`, an
  infinite-recombination contact, so a bias across a doped bar drives its majority carriers too;
  `['e-']` is the current collector on a metal region. The terminal is the electrons (or the first
  carrier), and its φ law is `phi`, by default `'bulk'`, the charge-neutral end (any contact's φ
  law: [contacts](device.md#contacts)).
- **The drive** is the contact's default: `V` (held, V), `I` (a held current, A/m² into the
  device), or `V` with `R` (a source behind a series resistance, Ω·m²). A call's controls replace
  it (`dev.solve({ V: { right: 0.4 } })`). A waveform is refused here: it's a control of
  `advance()`, never part of the device.
- **A `'bulk'` end beside ε > 0 needs every charged species there held in equilibrium.** So
  `ohmic()` alone is refused beside a trap's states, and so is `ohmic({ carriers: ['e-'] })` on a
  semiconductor that has holes. Both take a plate at the neutral end's alignment,
  `ohmic({ V, phi: { type: 'pinned', zeroCharge: 'neutral' } })`, which gives `'bulk'`'s answers
  where `'bulk'` is admitted (the refusal names it; see [contacts](device.md#contacts)). The kit
  never picks the plate for you: it is another boundary condition, holding the field's charge under
  bias where `'bulk'` holds the end neutral.
- **`bath(c, { reference, V | I | R, offset, sealed, material })`** holds a composition `c`
  (mol/m³ by species, each above 0, neutral together) at its level, and reads its voltage through
  a named `reference`. Its material's statistics supply the [excess at that composition](device.md#contacts).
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
  so a species it holds none of is given as a trace (1e-6 of the rest or so, with its
  counter-ions' share), which holds it near zero there. `sealed: ['K+']` says instead that the bath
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
species given twice must be given identically. A material given by two pieces is merged where
their species are disjoint: `[aqueous(['H+', 'Cl-']), { species: [{ name: 'H2', z: 0, cRef: 1000 }],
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
  `SEMICONDUCTORS`, `IONS`, `METALS`, `H2O` and `WATER_EPSR`. A piece is stamped with the
  temperature its data are for, and `compile` refuses it in a device at another. Use
  `fixed: { H2O: waterMu0(T) }` for liquid water's μ° in J/mol at T (273.15 to 323.15 K).
- **A piece is plain data.** To add a species the tables lack, edit the piece:
  `lib.species.push({ name: 'H2', z: 0, cRef: 1000 })` and
  `lib.materials.water.species.H2 = { D: 5e-9, mu0: 17.6e3 }`. Tables give an aqueous μ° at 1 mol/L, so its `cRef` is
  1000 mol/m³: the gas at 1 bar (μ = 0) then dissolves to 1000·e^(−17.6e3/RT) = 0.83 mol/m³, as it does.
- **`tabulate(f, { x0, x1, n })`** samples a function at `n` evenly spaced points (201 by default)
  from `x0` to `x1`, in the device's x. It returns `{ x, values }`, the table a definition takes
  where a function can't go (a definition is plain data): a `c0`, a doping profile, a [grade](device.md#graded-regions).
- **`units`** converts into SI from the units people type (`perCm3`, `perM3`, `molar`,
  `millimolar`, `eV` → J/mol, `nm`, `um`, `mm`, `mV`, `uAperCm2`, `mAperCm2`, `uFperCm2`,
  `mSperCm2`, `cm2PerS`, `cm3PerS`, `cm6PerS`) and back out for display (`toPerCm3`, `toMolar`,
  `toEV`, `toNm`, `toUm`, `toCm2PerS`). `driftlet` exports it too.

### Sunlight

`solarPhotonFlux(Eg)` gives the [AM1.5G reference photon flux](data.md#sunlight) above a finite,
nonnegative gap in eV, in mol/(m²·s). Use 0 for the full spectrum. A beam also needs an absorption
coefficient and a uniform generation rate needs the absorbed fraction and layer thickness.

`siliconSunlight({ material = 'Si', suns = 1 } = {})` returns five named beams for a definition's
[`light`](device.md#light), fitted to cumulative absorption in 300 K crystalline silicon from 10 nm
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

In steady state a trap recombines at the [`srh` law](device.md#bulk-reactions)'s rate with the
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
port's, the bulk's: see the [device reference](device.md#interfaces)). A coefficient is an integer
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
[electrode port](device.md#electrodes-spread-through-a-window) (`{ port: name, x }`, V its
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
[membrane face](device.md#voltage-gated-channels): `{ gates, gating, species }`.

- `gates` are m, h and n, their 1952 rates at 6.3 °C scaled to `T` by Q₁₀ = 3.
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

Along a [membrane port](device.md#a-membrane-through-a-window-gated-channels) (an axon along x),
each link's conductance is per volume: `hodgkinHuxley({ T, area })`, `area` the membrane per
volume (2/a for radius a), writes each `G` times it, and its `{ gates, species }` spread into the
port.

`ghkCurrent(z, inside, outside, V, T)` is the Goldman–Hodgkin–Katz current at unit permeability
(A/m² per m/s, outward, V = φ_in − φ_out), finite at any V. GHK currents rectify, so a
`permeability` link whose chord conductance at V is g has
P = g (V − E) / `ghkCurrent(z, inside, outside, V, T)`.

## Waveforms

Waveforms are plain `{ t, values, repeat? }`, piecewise linear on the state's clock, for a
terminal's `V` or `I`, or a [`light`](device.md#light), in `advance()`'s controls. A step is two points at one time.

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

A junction growing freely from first contact is neither: simulate it, as a transient from a `c0`
step. For one salt all three agree; for mixtures they differ by up to a millivolt or so. Validated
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

## Plotting

Results are plain arrays, ready for any plotting toolkit. Two helpers save the bookkeeping of a
level diagram:

- **`traces(r, { species, standard, phi, energy, levels, labels, shifts, definition })`** (in
  `driftlet/kit`) returns its lines as data, `{ x, series, regions, faces, range, energy }`. Each
  of `series` is `{ id, label, kind, role, slot, y }` against the shared `x`: per charged species
  its voltage $`V_i`$ (`kind: 'level'`, id `'V:e-'`) and standard level $`V^\circ_i`$
  (`'standard'`, id `'Vstd:e-'`, the band edges for e⁻ and h⁺), optionally $`\phi`$ (`phi: true`,
  or a list of regions to draw it in only, by name or material, such as an insulator's:
  `phi: ['SiO2']`; see [what's left out](visualization.md#whats-left-out-and-why)) and
  half-reaction levels (`levels: [{ half, label, standard }]`, kinds `'redox'` and
  `'redox-standard'`; `half` a `half()` or a kit electrode).
  - Labels typeset the species as a subscript (`V_{SO₄²⁻}`, the species as `typeset(name, z)`
    writes it); `labels` renames lines by id (`{ 'V:e-': 'Fermi level' }`); an id that isn't
    drawn is refused, naming those that are.
  - `shifts` gives species display offsets in volts (`{ 'K+': 3.5 }`), moving all of a species'
    lines together so that widely separated species share one readable plot; the label says so
    (⌇). A species not drawn is refused.
  - Each line has a colour `role` (`'electron'` for e⁻, `'cation'` (holes too), `'anion'`,
    `'redox'`, `'phi'`) and a `slot` within it, so a colour follows its species whichever lines
    are shown (`speciesRole(r, name)`, or `speciesRole(dev.definition, name)`, gives a species'
    own; a neutral's is `'neutral'`, the muted ink: it has no line of its own here, but its
    concentration drawn beside the diagram takes it). A couple is its equation and its `fixed`, so one equation at two fixed μ is two levels,
    labelled with them.
  - Undefined values are `NaN` (break the line there), and doubled interface nodes share an x, so
    steps draw as vertical lines. The arrays are copies, free to edit in place.
  - `regions` are `{ name, material, x0, x1 }`, `faces` their positions, `range` a suggested
    range, and `energy` whether the lines are electron energies (eV) or voltages (V).
- **`energy: true`** (in `traces` and `bandDiagram`) gives the familiar band diagram instead,
  energy up: electrons and holes as electron energies in eV (E_c and E_v from the standard levels,
  E_Fn and E_Fp, or E_F where there are no holes, from the levels), with redox levels and
  $`\phi`$ (as $`-q\phi`$) turned over too and shifts in eV; a standard redox level, drawn at
  $`-qV^\circ`$, is labelled E° there rather than V°. Ions have no band, so they're left off, and
  asking for one by name is an error. It's the right picture for semiconductor devices; species
  voltages earn their place where ions share the diagram (see
  [which to use](visualization.md)).
- **`bandDiagram(r, opts)`** in `driftlet/plot` draws them as an SVG string, with no DOM needed,
  in the style [reading level diagrams](visualization.md) explains: species voltages thick and
  solid, standard levels thin and solid, redox levels thick and dashed, standard redox levels thin
  and dashed, $`\phi`$ thin, dotted and grey; electrons steel blue, cations warm colours, anions
  cool ones, redox levels blue-violets (a palette checked for colour-vision deficiency, light and
  dark); a ⌇ across a shifted species, with a note. Its options are `traces`' and `levelChart`'s.
  - The colours are CSS custom properties (`--driftlet-electron`, `--driftlet-cation-1` …,
    `--driftlet-anion-1` …, `--driftlet-redox-1` …, `--driftlet-ink`, …) with defaults of no
    specificity, so a rule such as `.figure svg { --driftlet-electron: … }` restyles them; `THEME`
    and `themeColor(role, slot, { dark })` give them to other charts. They follow the colour scheme
    the diagram is drawn in: a page that doesn't declare one stays light on a dark-mode machine, and
    so does its diagram; a dark page declares `color-scheme: dark` (CSS, or `<meta name="color-scheme">`),
    or `data-theme="dark"` on its `<html>`, and `data-theme="light"` keeps it light.
  - `xlim` (m) zooms into a window, with ticks and range fitted to it; `ytick(v)` writes the y
    axis's tick labels; `width`, `height`, `title`, `ylabel` and `range` are what they say.
- **`levelChart(traces, opts)`** draws traces you've edited, or any profiles against x
  ($`\log_{10}`$ concentrations, say, with `ytick` writing powers of ten); without `range` it fits
  the range to the lines as drawn, and its y label follows the traces' `energy` ('electron energy
  (eV)' or 'voltage (V)'). Labels, titles and the y label mark subscripts TeX-style, `V_{e⁻}` or
  `C_ox` (a run of letters, digits and charge signs), drawn lowered and smaller; tooltips and the
  accessible name read `V_e⁻`. `labelParts(label)` splits a label into its plain and subscript
  runs, for other renderers.

- **`lineChart(series, opts)`** in `driftlet/plot` draws y against x, the chart beside a level
  diagram: an I–V curve, a voltammogram, a discharge curve, a transient. It's an SVG string in the
  same style and colours, light and dark. A series is `{ x, y, label, dash, dots, color }` (or
  `role` and `slot`, a species' colour as `themeColor` gives it; else the theme's colours in turn),
  and `series` is one or a list: `dash: true` for a closed form beside the simulation, `dots: true`
  for points in place of a line.
  - **Both axes are titled, with their units**: `xlabel` and `ylabel`, or the titles the series
    carry (`terminalCurve` writes them). A chart with neither is refused, and so is one whose
    series carry two different titles (a curve in ms beside one in s).
  - `xlog` and `ylog` draw an axis by $`\log_{10}`$, ticked at whole decades (1, 10, 100, or
    $`10^n`$ past 0.001 to 10⁴), or at 1, 2 and 5 of each decade where it spans fewer than three. A value
    ≤ 0 can't be drawn there: it's left off, and the chart says how many it left off (plot |I| for a
    current that changes sign).
  - `points: [{ x, y, label }]` marks points (an operating point, a maximum-power point), each
    labelled beside its dot. `xlim` and `ylim` are in the data's units; without them the axes fit
    what's drawn. `title`, `width`, `height`, and `xtick`/`ytick` (a tick's label from its value)
    are as `levelChart`'s. On a linear axis the zero line is darker, so a current's change of sign
    shows.
- **`terminalCurve(source, terminal, opts)`** in `driftlet/plot` reads one terminal's curve for it,
  as `{ x, y, xlabel, ylabel }`, from a sweep (a list of results, one per point), a `branch`
  result, or an `advance` recorded with `record`.
  - **The sign is the library's**: a current is into the device through that terminal, and the
    title says so ('current into right (A/m²)'); `out: true` turns it over and the title says 'out
    of'. A solar cell's delivered current is `out: true` at its p contact.
  - `x` and `y` pick the readings: `'V'` and `'current'` by default for a sweep or a branch, `'t'`
    and `'current'` for a trace, which also has `'passed'` (the charge since the call began).
  - Units: `current: 'mA/cm²'` (or 'A/m²', the default, or 'µA/cm²'); with a `geometry` the
    currents are totals, in 'A', 'mA', … ('A/m' along a cylinder). A charge is drawn in the same,
    as C. `time` is 's', 'ms', 'µs', 'ns', 'min' or 'h' (by default the one the trace reads best
    in), and `voltage` 'V' or 'mV'. `label` names the series in a legend.
  - A failed point in a sweep, or a failed advance, is refused with its reason, never skipped: a
    curve with a silent gap looks like physics.

A result knows its device, which is where a line's charge and a region's name come from. A copy
of a result (spread, cloned, posted from a Worker) has lost it, and is drawn with the definition
beside it: `traces(r, { definition: dev.definition })`. A branch's point is drawn by solving from
it, `dev.solve({ from: br.points[k].state })`.

```js
import { compile } from 'driftlet';
import { aqueous, bath, traces } from 'driftlet/kit';
import { bandDiagram } from 'driftlet/plot';

// 100 mM NaCl against 10 mM, read by two chloride electrodes at open circuit.
const dev = compile({
  T: 298.15,
  library: [aqueous(['Na+', 'Cl-'])],
  regions: [{ name: 'junction', material: 'water', length: 10e-6 }],
  contacts: { left: bath({ 'Na+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 10, 'Cl-': 10 }, { reference: 'Cl-', I: 0 }) },
  grid: { hmin: 0.2e-9, hmax: 50e-9, ratio: 1.15 },
});
const r = dev.solve();
console.log(traces(r, { phi: true }).series.map((s) => s.label).join(', ')); // => V_{Na⁺}, V°_{Na⁺}, V_{Cl⁻}, V°_{Cl⁻}, φ
const svg = bandDiagram(r, { title: 'liquid junction', phi: true, xlim: [0, 1e-6] });
console.log(svg.startsWith('<svg')); // => true (in a page: element.innerHTML = svg)
```

A sweep of a silicon pn junction on a log axis, beside the ideal diode through its point at 0.3 V:

```js figure=diode-iv
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';
import { lineChart, terminalCurve } from 'driftlet/plot';

const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
let s = dev.solve();
const sweep = []; // forward, the p side raised in 20 mV steps
for (let k = 1; k <= 40; k++) sweep.push((s = dev.solve({ from: s, V: { right: 0.02 * k } })));
const iv = terminalCurve(sweep, 'right', { label: 'drift–diffusion' });
console.log(iv.ylabel); // => current into right (A/m²)
// The ideal diode through the point at 0.3 V: J₀(e^{V/V_T} − 1), 60 mV a decade at 300 K.
const VT = (GAS_CONSTANT * 300) / FARADAY, k = 14, J0 = iv.y[k] / Math.expm1(iv.x[k] / VT);
const ideal = { x: iv.x, y: iv.x.map((V) => J0 * Math.expm1(V / VT)), dash: true, label: 'ideal diode' };
const svg = lineChart([iv, ideal], { ylog: true, points: [{ x: iv.x[k], y: iv.y[k], label: 'fitted here' }] });
console.log(`${(100 / Math.log10(iv.y[24] / iv.y[19])).toFixed(1)} mV a decade from 0.4 to 0.5 V`); // => 60.2
```

![The current into a silicon pn junction's p side against its voltage from 0.02 to 0.8 V, the current on a log axis. The drift–diffusion curve runs straight at 60 mV a decade beside the dashed ideal diode fitted at 0.3 V, and bends below it past about 0.65 V, where the injected electrons approach the p side's doping.](figures/diode-iv.svg)

Through the middle the two lie together, at the ideal diode's slope, $`V_T \ln 10`$ or 60 mV a
decade. Past about 0.65 V the simulated curve bends below: the electrons injected into the p side
approach its doping (a third of it at 0.7 V, all of it by 0.76 V), which is high injection, and by
0.8 V the slope is over 120 mV a decade.

## Checking a definition

`describe(def)` compiles a definition (so one that 2.0 refuses throws its `DefinitionError`) and
returns a readable summary: each region with its doping, Debye length and the grid at its ends,
each face's structure, alignment, blocked species and reactions, the contacts (a bath read through
a reference ion says where its SHE level sits against the terminal voltage: 1.378 V below for
0.5 M Cl⁻ on table $`\mu^\circ`$), ports, bulk reactions, lights, and characteristic times
(dielectric relaxation, diffusion across each region). It ends with warnings:

- numbers that look like unit slips. `unitWarnings(def)` gives these alone, as
  `[{ code, message, where }]`, `where` the number's path in the definition as written: a D beyond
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
console.log(describe(def)); // => 2 regions, donor-like 1.00e+17 cm⁻³, Debye length 13 nm, 36 m²/s is faster than any real material's
console.log(unitWarnings(def)[0].code); // => units.D
```

## Checking a result

`check(r, { refine, tol, order })` checks a result, and says what it compared, so a page can show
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
- **grid**, in a steady state (unless `refine: false`): the device regridded twice as fine
  (`dev.regrid`: half of each `hmin` and `hmax`, the square root of each `ratio`), the state
  carried there and solved. These must agree to `tol`: every terminal's current; every ledger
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
  believe: the estimate where it's over twice `tol` and the change missed it, which fails the item (a
  profile in `c0` with a peak between two nodes, which the finer grid is handed as the coarse one
  sampled it; a first-order drift); the change where the cells at a wall are long for the layer there.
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
console.log(report.text); // => ok   result, ok   balance, ok   power, FAIL grid, ok   order
// ok   result: a steady state, the solve's
// ?    warnings: 1: e- at x = 292.4 nm in region 'emitter' is too dense for Boltzmann statistics, which count
//      1.1 times too many there: a voltage can be off by 3.2 mV. Give Si statistics: [{ type: 'fermi-dirac',
//      species: ['e-'] }], or a lower doping or drive.
// ok   balance: 2 ledgers sum to zero (to 1e-16): each species' sources and sinks, mol/(m²·s), + in or made
//        e-: light 'sun': +2.99e-3 (289 A/m²); left contact: -1.94e-3 (-188 A/m²); right contact: -6.18e-4 (-59.7 A/m²); e- + h+ = 0: -4.30e-4 (-41.5 A/m²)
//        h+: light 'sun': +2.99e-3 (289 A/m²); right contact: -2.48e-3 (-239 A/m²); e- + h+ = 0: -4.30e-4 (-41.5 A/m²); left contact: -8.23e-5 (-7.94 A/m²)
// ok   power: what comes in (light 'sun' 146, the right terminal -89.8) is what is dissipated, 56.1 W/m², to 9e-16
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
thinner than its cell included (where a reaction in the bulk runs mostly inside one cell it's rougher: 11% said, 18%
true). `'at least'`: a floor, where a wall's cell is one to three Debye lengths long and can't be solved again (over a
graded material or a table of fixed charge, or an ion that doesn't move). Past that, or where a species runs out
within a cell (a limiting current's or a fast reaction's thin layer), `gridErrors` is `null`, and the
grid item says so in words; it is `null` too, with the reason there, for a device with a term it has no
estimate for (a port, a statistics model, a varying cross-section, a flow, a host).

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
console.log(d.input.map((x) => `${x.work} ${W(x.power)}`).join(', ')); // => light 'sun' 145.9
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
  membrane's, a plate's or an electrode's charge, or a double layer. Now `input = total + Σ out +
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
- **`stepError`** is what the time steps leave between the joules they passed and the change in what is
  stored, of either sign: the run's honest error bar. At the default `rtol` it's mostly about a thousandth
  of what is lost. Where little is lost beside what moves (a battery charged gently), or the steps
  are loose, it can be a tenth of it or more: draw it beside the rest, and tighten `rtol` to shrink it.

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

## Live demos

`live(def, opts)` wraps a device for sliders. Call `set(controls)` as often as a control moves,
and draw what comes back:

```js nocheck
const dev = live(def, { worker: true, onresult: (r, info) => (figure.innerHTML = bandDiagram(r)) });
slider.oninput = () => dev.set({ V: { right: +slider.value } });
```

- **`set(controls)`** is a drive, `{ V, I, R }` by terminal and `light`, as a verb's controls, merged into the
  drive the device holds: what the last `set()`s named, or the last `advance()` since (a waveform at its value where the frame
  stopped). It's a warm solve from the last good state, with no recompile; if that
  fails, a cold solve at the whole drive. Naming `I` at a terminal held at `V` switches it, and
  naming `V` switches it back: `set({ I: { right: 0 } })` disconnects the right one, a gate or a
  charged plate then keeping its charge through every `edit()` while its voltage moves, and
  `set({ V: { right: 1 } })` connects it again. A cold solve (`info.start`) knows no earlier charge:
  it takes none, and its warning `cold.sealed` says so.
- **`edit(patch)`** is a hardware change, as `dev.edit(patch)` takes it ('/'-paths by name,
  `{ 'regions/n/length': 2e-6 }`): the edited device, the last good state carried to it and solved
  at the drive (afresh, where the carry says it couldn't keep an amount). Between transient frames (the last result an `advance()` frame's, not steady) with no
  `set()` alongside, the carried state itself, its clock kept, so the next frame continues the
  transient on the edited device (a battery mid-discharge keeps its lithium). If that state can't be
  carried, the last frame and its device stay, with `info.failed` and the reason: a cold solve there would
  restart the clock and drop what the current has brought in.
- **`define(def)`** is a new definition, compiled and solved cold at its own drive.
- **`advance(opts)`** is one frame of a transient from the last result, with the live device's
  `budgetMs` and `promise` unless `opts` gives its own. Where the budget stopped it the result has
  `done: false`, and the next frame continues from there.
- Each returns a promise of `{ result, info }`. `result` is always the last good one (`null`
  before any), so a failure leaves the page showing what it showed. `info` is
  `{ ms, failed, start, worker, reason?, error?, warnings? }`: how long it took, where it started
  (`'from'` warm, `'carried'`, `'cold'`, `'stepped'`), the reason whenever it failed, and
  `error` too for a wrong change, which is refused alone, or a closed device. `ready` is the first solve's promise, and
  `onresult(result, info)` is called after every step: with each new result, and on a failure with
  the last good one and `info.failed` and `info.reason` (with the call's `code` and `detail`), so a page that listens only there sees a
  failure (one that ignores `info.failed` redraws what it had; `result` is `null` before any).
- Changes run one at a time. Queued `set()` and `edit()` calls run together, with edits in order
  and controls merged. For consecutive queued `define()` calls, only the latest definition is
  compiled and solved, and all those callers receive that answer. The initial solve, drive and
  hardware changes, and transient frames keep their places in the queue. On the page's own
  thread, each solve runs in its own task, so the page paints and takes input in between.
- **`worker: true`** runs the device in a Web Worker (a module worker), keeping the page
  responsive however long a solve takes. It works with the library loaded from a CDN too. Where a
  page's policy refuses Workers the device runs on the page's thread instead, with `info.worker`
  false.
  `close()` stops the worker, and every promise still owed resolves failed, as does any call after
  it. A device an edit replaced is released in the worker at once (`live.device` is the current
  one; an old one's calls reject), so a slider holds one device's worth there, as on the page. Without `live`, `compileInWorker(def)` in `driftlet/worker` is the same device as
  `compile(def)`'s with each verb a promise, and its results take every helper here; a page that
  edits it as a slider moves frees each replaced device with `old.release()`, as `live` does: its calls then reject, and its
  states no longer carry, so carry the last one onto the new device first.

```js
import { units } from 'driftlet';
import { ohmic, semiconductor, live } from 'driftlet/kit';

const dev = live({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: 1e-9, hmax: 20e-9 },
});
for (const V of [0.1, 0.2, 0.3, 0.4]) dev.set({ V: { right: V } }); // as a slider would
const { result, info } = await dev.set({ V: { right: 0.5 } });
console.log(`I(0.5 V) = ${result.terminals.right.current.toFixed(1)} A/m², a ${info.start === 'from' ? 'warm' : info.start} solve`); // => 2198.3 A/m², a warm solve
const longer = await dev.edit({ 'regions/n/length': 2e-6 });
console.log(longer.info.start, longer.result.terminals.right.current.toFixed(1)); // => carried, 2170.9
```

## A device in a Worker: `driftlet/worker`

`compileInWorker(def)` (from `driftlet/worker`, or the CDN's `…/dist/worker.js`) compiles the
definition in a Web Worker and resolves with a device that reads as `compile(def)`'s does:
- **At once:** `definition`, `terminals`, `x` and `gating`.
- **As promises:** `solve`, `advance`, `impedance`, `stability`, `branch` and `carry`, each with
  the same options, resolving with the same result to the last bit. A wrong call rejects with the
  same `CallError`.
- **`edit(patch)` and `regrid(grid)`** resolve with a new device in the same Worker (a new Worker
  costs about 0.2 s to start). Its `carry` takes the states of every device of its lineage the
  Worker still holds.
- **`release()`** frees a device an edit or a regrid replaced: its calls then reject, and its
  states no longer carry. Carry the state you'll start from onto the new device first.
- **`close()`** stops the Worker; every promise still owed, and every call after, rejects.

States cross both ways: a Worker result's state is `from` for the page's own `compile(def)` of the
same definition, and the reverse. Its results take every helper here, unlike a copy you post
yourself (which keeps its readouts but not its device). `traces`, `bandDiagram` and `level` read
the definition. `particles`, `polarization` and `check` compile the device on the page's thread
the first time they're called, and `check(r)` also solves there, so run it once, not every move.

Every call awaited, the same code runs on `compile(def)`'s device too, so a sweep can be tested in
Node first. A whole sweep, edited as a light slider moves, ends
[llms.txt's solar template](../llms.txt). `live(def, { worker: true })` does all of this for one
solve a move.

Loaded from a CDN, the Worker is a classic `blob:` script of the page's own that imports driftlet
with a dynamic `import()`. The browser fetches that as a script, under the page's `script-src`, which
a page allowed to load driftlet from the CDN already permits; a static import would be fetched as a
worker, under `worker-src`, which an AI chat's canvas limits to `blob:`. `dist/worker-thread.js`
loads its one shared chunk the same way, since Firefox fetches a dynamically imported module's own
static imports as a worker; so in a canvas, pin `dist/` (`src/`'s modules import each other
statically, which Firefox refuses there). A classic `blob:` Worker also starts in a sandboxed
frame's opaque origin. This was checked under a canvas's policy, sandboxed and not, in Chrome,
Firefox and WebKitGTK; `npm run smoke` holds it in Chrome. Where a policy refuses the Worker or the
import anyway, every call rejects with a `CallError` that names it, and `compile(def)` on the page's
own thread is the way on: `try { dev = await compileInWorker(def); } catch { dev = compile(def); }`
keeps a page working, the same code running on either.

## Particles

`particles(r, opts)` draws a result as dots, each a fixed amount of one species (`weight`,
mol/m²), hopping between the cells of a display lattice. The hops' one-way rates come from the
result, so on average the dots fill each cell as its concentration does and cross each boundary,
net, at its flux: they're a sample of the solution, not a separate model. Dots are made and unmade
by each reaction's one-way rates, bulk, at a face or at a port, and by a port's links (so in
equilibrium generation and recombination both go on, in balance), and wherever else the flux
diverges (light, a level a port holds), and enter and leave through the contacts and the faces their species cross. It takes a
planar device's result, the one the call returned (a copy is refused), and its species outside
Maxwell–Stefan mixtures, which have no one D.

- Across a boundary the one-way fluxes have the result's flux as their difference and
  Scharfetter–Gummel's exchange as their product, which gives a dot in a flat potential the
  diffusivity D. Where a link passes the species at a rate (a membrane's permeability or
  conductance; a contact's conductance, exchange or velocity), the dots cross at the link's own
  one-way fluxes, Ussing's unidirectional fluxes, as a tracer experiment counts them
  ([what that assumes](visualization.md#dots-and-what-their-traffic-assumes)).
- Concentrations span decades, so one weight can't draw them all. A cell that would hold more
  than `cap` dots is a **sea** instead: drawn as shading, holding no dots, exchanging them with
  its neighbours as a contact's reservoir does. A junction then shows its majority carriers as
  seas and its minority carriers as dots. Crossings between two seas through a membrane are
  `events`.
- Options: `species` (which to draw; default every species with a concentration), `dots` (about
  how many per species, for the default `weight`), or `weight` itself (mol/m² per dot, one for
  all or `{ name: weight }`; fixed for the swarm's life), `cap` (default ∞: no seas), `cells` (a
  target), `random`.
- `step(dt)` moves the dots on by dt of the device's time, and returns the swarm. A cell a dot
  would hop out of many times in one step (more than `maxHops`/4, default 200) is a sea for that
  step and is then drawn afresh, so a step far longer than the hop time costs little and is still
  a sample (only its dots' paths are lost). A NaN or negative dt (a first frame, a clock that
  stepped back) moves nothing.
- `update(r)` takes a new result. On a transient's frames, the dots move on at the new rates.
  With `{ resample: true }`, for a jump between steady states only (never a transient's frames,
  whose path it would lose), each cell's dots are thinned or added to by the change in what it
  should hold, which keeps them a Poisson sample while moving as few as can be. A result on
  another grid (a regridded device) redraws the lattice and places the dots afresh.
- The swarm has `dots` (`{ species, cell, x }`; each keeps its object while it lives, so a page
  can give it fields of its own, a height say), `cells` (`{ x0, x1, region }`: grid nodes in runs
  as near `L/cells` wide as the nodes allow, never across a region boundary or into a metal, so
  the count and widths come out a little off what was asked), `weight[name]`, `sea[name]` (1 per
  sea cell), `expected(name)` (dots per cell on average), `events` from the last step
  (`{ species, kind, x, dir }`: `'in'`, `'out'`, `'made'`, `'unmade'`, `'cross'`) and
  `crossed[name]` (`{ up, down }`: dots across boundary k, at `cells[k].x0`, toward +x and −x,
  k = 0 … cells.length, counted until you zero them). A sea is a reservoir, not a sample: nothing
  is counted between two seas (except through a membrane) and nothing made or unmade in one
  is an event.
- It's a sample, so its averages are noisy in the usual ways. Successive steps are correlated
  over a hop time, h²/D for a cell h wide, so a cell's count averages to its expectation only
  over many of those. And where the two-way traffic dwarfs the net (a dense species beside a sea,
  a majority carrier anywhere), the net crossing is the small difference of two large Poisson
  counts: its noise is √(up + down), not √(net).

```js
import { compile, GAS_CONSTANT } from 'driftlet';
import { particles } from 'driftlet/kit';

// A species diffusing through a gel slab between two baths: c falls from 1 to 0.1 mol/m³.
const RT = GAS_CONSTANT * 298.15;
const r = compile({
  T: 298.15,
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { gel: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'slab', material: 'gel', length: 1e-4 }],
  contacts: {
    left: { phi: 'uncharged', species: { X: { type: 'equilibrium', mu: 0 } } },
    right: { phi: 'uncharged', species: { X: { type: 'equilibrium', mu: RT * Math.log(0.1) } } },
  },
}).solve();
const swarm = particles(r, { dots: 300, cells: 20 });
for (let i = 0; i < 100; i++) swarm.step(0.01); // 1 s of the slab's time
console.log(`${swarm.dots.length} dots, each ${swarm.weight.X.toExponential(1)} mol/m²`); // => each 1.8e-7 mol/m²
```

The dots are a friendly first picture for teaching. Pages that explain driftlet itself lead with
the fields, so the [pn demo](https://marklundeberg.com/driftlet/demos/pn.html) draws its
carriers this way at the bottom, on the band diagram, and the
[axon demo](https://marklundeberg.com/driftlet/demos/axon.html) the ions crossing its
membrane in each direction, both sides seas (`cap: 0`).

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
| `alloy(from, to, L, opts)` | a [graded region](device.md#graded-regions), `grade: { species, epsr }`, its profiles from `tabulate()` |
| `injector(…)` | a port with a conductance link and a driven `I` ([above](#waveforms)) |
| `recombination({ material, tau, majority })` | `bulkReactions: [{ equation: 'e- + h+ = 0', kf: { [material]: 1 / (tau * majority) } }]` |
| `photogeneration(…)` | `light: { name: { material, flux, alpha, from, to, toward, makes } }` |
| `recorder(dev, { every, times, probes })` | `advance({ from, by, record: { every \| times, probes } })` → `r.trace` |
