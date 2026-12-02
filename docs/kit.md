# The kit

`driftlet/kit` is the porcelain: helpers that write the plain device definition for you, so a
device can be set up the way it's drawn and from familiar quantities. It never makes a physical
choice. Alignments, offsets, rate constants and every other physical input stay yours to give,
and what the kit produces is an ordinary definition you can print, edit and pass to
`new Device` (see the [device reference](device.md)).

Its data library, with sources, is described in [data](data.md).

## A device as a stack

`build()` takes the device left to right: a contact, then layers and the faces between them,
then a contact.

```js
import { Device, units } from 'driftlet';
import { build, layer, ohmic } from 'driftlet/kit';

const Si = {
  species: [
    { name: 'e-', z: -1 },
    { name: 'h+', z: 1 },
  ],
  materials: {
    Si: {
      epsr: 11.7,
      species: {
        'e-': { D: 36e-4, mu0: 0, cRef: units.perCm3(2.8e19) },
        'h+': { D: 12e-4, mu0: units.eV(1.12), cRef: units.perCm3(1.04e19) },
      },
    },
  },
};

const def = build({
  library: [Si],
  stack: [
    ohmic(0),
    layer('Si', units.um(1), { donors: units.perCm3(1e17) }),
    layer('Si', units.um(1), { acceptors: units.perCm3(1e16) }),
    ohmic(0.5),
  ],
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: 1e-9, hmax: 20e-9 },
});
console.log(JSON.stringify(def.regions)); // plain data: fixedCharge, in C/m³
const sol = new Device(def).solve();
console.log(`I = ${sol.current.toFixed(1)} A/m²`);
```

- **Layers** are regions: anything with a `material`. `layer(material, length, more)` writes
  one. Doping can be given as `donors` and `acceptors` (mol/m³) in place of `fixedCharge`, each a
  number or a profile `{ x, values }` against the device's x (graded doping: their difference is
  written as a `fixedCharge` profile on both profiles' points). A
  layer's `grade` passes through as written, its profiles against the device's x.
- **Alloys**: `alloy(from, to, length, { fraction, step | dipole, … })` is a layer whose
  composition goes from the library material `from` (fraction 0) toward `to` (1): `fraction` is
  `[a, b]`, linear across it (default `[0, 1]`), or a profile `{ x, values }` against the layer's
  own x, 0 at its start. Each value that differs between the two (each species' `mu0`, `cRef` and
  `D`, and `epsr`) goes linearly with the fraction, as a [graded region](device.md#graded-regions)
  that `build()` writes against the device's x; the two must be alike in all else. How the ends
  line up is an alignment, as at a face between them, with no default: `step: { species, value }`
  (for e⁻, the conduction-band offset, `to` minus `from`, J/mol) or `dipole` (V); every other
  charged species' offset follows from the two materials' $`\mu^\circ`$ (the valence band's from
  the gaps). It's folded into
  `to`'s $`\mu^\circ`$, so held at fraction 1 the layer is `to`, lined up as that face would line
  it up (to round-off, in the tests). A bowed value, $`(1-f)\,a + f\,b - C f(1-f)`$, takes
  `bow: { 'h+': { mu0: C }, epsr: C }` (J/mol for a μ°): a band gap's bowing goes to its band
  edges as you split it, as an alignment does (all on h⁺'s μ° bows the valence band alone). Each
  straight piece of the composition is then sampled at 128 points (its chords within C/131072). Anything else not linear in the
  composition (cRef, D) is a `grade` written by hand, or alloys joined at intermediate materials.
- **Faces** are anything else between layers: an interface's fields, exactly as in
  `interfaces[f]`. Two adjacent layers with no face between them get the default face, which
  between different materials is an error asking for the alignment, as always.
- **Contacts** are the first and last items. `ohmic(drive, carriers)` holds each carrier in
  equilibrium with a metal at the terminal voltage (default `['e-', 'h+']`, an
  infinite-recombination contact, so a bias across a doped bar drives its majority carriers too;
  `['e-']` alone is selective, and is the current collector on a metal region). `bath(c, reference, drive, { offset, material })` is a bath read by a reference
  electrode. Given the electrode's half-reaction (`AgAgCl`, or any `half()` that exchanges one of
  the bath's ions, the rest of it `fixed`), the terminal voltage is that electrode's own: where
  its wire would sit, dipped in the bath. Given a species (`'Cl-'`), it is that ion's level:
  an electrode reversible to it whose other participants are elements in their standard states
  (for Cl⁻ a chlorine electrode, −μ°(AgCl)/F = 1.138 V above an Ag/AgCl wire in the same bath),
  which is all one between two alike and not against a metal. (`offset` places the reference
  species relative to the terminal voltage, its level at V + `offset`, e.g. to read a
  solution's potentials against SHE; it adds to a reference electrode's own.) In a Maxwell–Stefan
  material a bath's composition must fill its volume, $`\sum_i \bar v_i c_i = 1`$ (refused otherwise, naming
  the solvent's concentration that fills it); a species taking room that the bath seals (its water,
  say, behind a membrane passing the salt) is what fills it. In a strictly neutral liquid under a
  closure of volumes the levels are full potentials, and a bath writes them at the **ambient
  pressure**, the pure solvent's: $`\mu_i = \mu_i^\circ + RT\,[\ln(c_i/c_\mathrm{ref}) + \bar v_i(1/\bar v_S - c_T)]`$
  with $`c_T = \sum_i c_i`$ and $`\bar v_S`$ the solvent's partial molar volume. So pure solvent reads
  $`\mu^\circ + RT\ln(c_S/c_\mathrm{ref})`$, a molar level written by hand ($`\mu^\circ + RT\ln(c/c_\mathrm{ref})`$,
  which is the full potential at $`\hat p = c_T`$) agrees with a bath's in the dilute limit and differs by
  $`RT\bar v_i(c_T - 1/\bar v_S)`$ beyond it, a region with no open end sits at the same pressure, and
  two baths of one liquid are at one (two at different pressures are refused). The solvent is the
  liquid's one neutral species taking room; where several do (sucrose in water), name it,
  `maxwellStefan: { closure: { volumes, solvent: 'S' } }`, or bath() refuses. Every species a bath lists is held at its level there, so
  one absent from the bulk (a product) is given as a trace, not 0. One the bath leaves out is not
  held at zero but blocked there, sealed in: HCl | KCl written without each other's cation gives
  E = 0, not its 26.85 mV junction, because each cation is walled in by the other's bath. (2.0's
  `bath()` refuses the omission, naming a trace or `sealed: [...]`, a wall said out loud.) `bath(c, drive)`, without a reference, is a bath whose terminal voltage is its
  φ: an ideal salt bridge, the convention of membrane potentials, so that between two such baths
  V_right − V_left is the φ difference a voltage clamp sets. A drive is a voltage, a waveform, or
  `{ V }`, `{ I }`, `{ V, R }`. A bath against a charged layer (an ion exchanger) gives its own
  `material`, as `bath(c, 0, { material: 'water' })`: a Donnan step then joins them at the contact.
- **`library`** takes pieces with `species` and `materials`, merged with any given directly
  (`combine()` does the merging on its own). A species or material given twice must be given
  identically.
- **`trap(lib, { density, tauN, tauP, n1, charge, name, material, T })`** adds a trap level that
  holds charge to a semiconductor's library piece: its two states as immobile species
  (`X0`/`X-` for `charge: 'acceptor'`, the default; `X+`/`X0` for `'donor'`), filled and emptied
  by capturing electrons and holes. It returns `{ library, bulkReactions, c0 }`: the library to
  give `build()` in place of `lib`, the two capture reactions, and the trap's total for each
  layer that has it, half full (`layer('Si', L, { donors, c0: t.c0 })`). `t.c0For({ donors,
  acceptors })` splits the same total as a layer of that doping holds it at equilibrium: in a
  junction, start each layer so (`layer('Si', L, { donors: ND, c0: t.c0For({ donors: ND }) })`),
  since from half full the traps sit decades from where they end at every node, and a cold solve
  can fail. It takes the layer's net doping alone, so where the traps' density is comparable to it
  the start is rough and the solve slower (hundreds of iterations, but it gets there); in an
  intrinsic layer inside a junction it's half full again, and a cold solve there is slow, not
  failing. In steady state it recombines at the
  `srh` law's rate with the same `tauN`, `tauP` (s, at that density) and `n1` (mol/m³, default
  n_i); unlike `srh`, its charge is in Poisson's equation
  ([device](device.md#bulk-reactions)). `n1` is the trap's level $`E_t`$, as the electron density
  that would half-fill it under Boltzmann statistics: under Fermi–Dirac the trap is half full where
  the electrons' level is at $`E_t`$, at another density. A second trap in the same material needs
  its own `name` (the default is `'X'`): `trap(t1.library, { …, name: 'Y' })`.
- Nested lists in the stack are flattened, so a helper can return several items.
- Reactions pass through as written (see below), and so do `T`, `grid`, `ports` and `geometry`.

## Reactions and half-reactions

Reactions are written as equations, `'Ag+ + e- = Ag(s)'`, in the definition itself (see the
[device reference](device.md#interfaces)), so `build()`, `new Device` and `set()` all take them.
A coefficient is an integer and a space (`2 e-`); names may start with digits (`3He`).

`half(equation, fixed)` writes a half-reaction, with electrons `e-` on one side, as plain
`{ equation, fixed }`: spread it into a face reaction with its kinetics. `level(sol, half)` is the
electronic level it implies at each node, as an electron voltage: where an electrode exchanging
electrons by that couple would sit in equilibrium with the local composition: the couple's redox
level (`NaN` where a participant is absent; see [reading level diagrams](visualization.md)). With `{ standard: true }` every species
is at its reference concentration instead. `SHE` is 2 H⁺ + 2 e⁻ ⇌ H₂ with
$`\mu_{\mathrm{H_2}} = 0`$, so its standard level is $`\phi + \mu^\circ_{\mathrm{H}^+}/F`$.
`AgAgCl` is AgCl(s) + e⁻ ⇌ Ag(s) + Cl⁻ with $`\mu^\circ_{\mathrm{AgCl}}`$ = −109.789 kJ/mol
(see [data](data.md)): `level(sol, AgAgCl)` is where a silver–silver chloride wire would sit at
each node, and `bath(c, AgAgCl)` a bath read by one.

```js
import { Device } from 'driftlet';
import { build, layer, ohmic, half, level, polarization } from 'driftlet/kit';

const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 });
const stern = { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0.1 }; // an assumed pzc
const def = build({
  species: [
    { name: 'Ag+', z: 1, cRef: 1000 },
    { name: 'NO3-', z: -1, cRef: 1000 },
    { name: 'e-', z: -1 },
  ],
  materials: {
    water: { epsr: 78.5, species: { 'Ag+': { D: 1.65e-9, mu0: 77.1e3 }, 'NO3-': { D: 1.9e-9, mu0: -111.3e3 } } },
    Ag: { conductor: { species: 'e-', conductivity: 6.3e7 } },
  },
  stack: [
    ohmic(0, ['e-']),
    layer('Ag', 1e-6),
    { ...stern, reactions: [{ ...silver, k0: 1e-3, alpha: 0.5 }] },
    layer('water', 10e-6, { c0: { 'Ag+': 10, 'NO3-': 10 } }),
    { ...stern, reactions: [{ ...silver, k0: 1e-3, alpha: 0.5 }] },
    layer('Ag', 1e-6),
    ohmic(0.05, ['e-']),
  ],
  grid: { hmin: 0.1e-9, hmax: 100e-9, ratio: 1.15 },
});
console.log(JSON.stringify(def.interfaces[0].reactions[0])); // { left: { e-: -1, Ag(s): 1 }, right: { Ag+: -1 }, … }
const dev = new Device(def), sol = dev.solve();
const redox = level(sol, silver); // V_Ag⁺(x) in the solution
console.log(`redox level at mid-cell: ${redox[sol.x.length >> 1].toFixed(4)} V`);
// The left electrode's polarization curve, 0.2 V either side of its own level (see below).
const metalSide = sol.V['e-'][0];
const curve = polarization(dev, sol, { face: 0 }, Array.from({ length: 81 }, (_, j) => metalSide - 0.2 + j * 0.005));
console.log(curve.reactions[0].level, curve.current[40]); // the couple's level here, and the current at the metal's own
```

### Polarization curves: an Evans diagram

`polarization(device, sol, where, V)` evaluates every electrode reaction at one spot with the
solution beside it held as `sol` has it and the metal's level set to each `V` (an electron
voltage, the terminals' convention). It works at a face (`{ face: f }`, the face's metal side) or
at a spot of an [electrode port](device.md#electrodes-spread-through-a-window)
(`{ port: name, x }`, with its surface's coverages there held too). Each reaction comes back with its rate (mol/(m²·s), forward), its partial
current (A/m², anodic positive: into the solution) and its `level`, where the rate vanishes (the
couple's redox level there, as `level()` gives it). A chemical step at a face (`2 H = H2` beside
`H+ + e- = H`) comes back too, with its rate, no current, and a level of NaN. The net current is their sum. Plotting
log|current| against V gives the Evans diagram. The net crosses zero at the spot's open-circuit
potential, between the couples' levels, and the metal's actual level is where the solve put it.
The law is the solver's own, so at that level the rates are the solution's. Against SHE, subtract
the SHE level (`sol.phi` with the usual tables' ions).

The example above ends with the left electrode's curve.

`sol` is read with the device's present kinetics, so it must be a solution of the device as it is
defined now: one from before a `set()` that rebuilt the device (a changed k0, a new grid) is
refused. A later solve or step is fine (each frame of a recorded run has its curve). Of the
device's present state, its levels are read as the solver holds them, so at the solved level the
rates are the solution's to the last bit, a fast couple's near-equilibrium remainder too.

An electrode's surface (a face's or a port's) is held too by default. With `{ surface: 'equilibrium' }`
(a fifth argument) its coverages are re-equilibrated at each V instead: the steady-state curve,
where a passive film's active–passive peak shows (`curve.bare` and `curve.coverage` give the bare
fraction and each species' coverage along it). Each reaction with surface species is at
equilibrium there, as far as they're independent (where two would set one species, the faster
does: the one with the larger exchange rate, its one-way rate at equilibrium, with the surface as
`sol` has it), and what they leave free keeps its amount from `sol`: a
tethered couple's total $`\theta_R + \theta_O`$, with only its ratio set by V, or a species no reaction touches.
Those reactions come back `equilibrated: true`. At equilibrium they aren't idle: at the steady
state each surface species is made as fast as it's used, so an equilibrated step's rate is what
that balance asks of it, given the others' rates from their kinetics. The others limit the
current, and the curve is the quasi-equilibrium one: with Volmer (`H+ + e- = H(ads)`) faster
than Tafel (`2 H(ads) = H2`), Volmer is equilibrated and passes twice Tafel's rate, the
Tafel-limited curve, whichever is listed first.

That needs the equilibrated step to be fast for what it passes. Passing a rate $`r`$ takes it an
affinity of about $`r/r_0`$ ($`r_0`$ its exchange rate), and the coverages it sets are about that
fraction off the surface's steady state, so past a tenth the curve is refused at that V, saying
which step and by how much: mixed control (Volmer and Tafel at the same k0), or a fast step
starved of sites (Volmer at a k0 of 1e2 against Tafel's 1e-3, in 100 mM acid, holds to −0.4 V,
its bare fraction 5% off the solve's there, and at −0.5 V would leave it a quarter off). There
the surface's steady state is a solve's, at that level.

Concentrations are held, so these are the curves of that instant (for a mixed potential, the
kinetic picture). Away from the actual level the composition beside the electrode would change,
which is the transport the full solve accounts for.

## Channels

**`hodgkinHuxley({ inside, outside, T, g, leak, leakZ, at, names, linear, area })`**: Hodgkin and Huxley's
squid-axon channels for a [membrane face](device.md#voltage-gated-channels) with the outside on its
left: `{ gates, species }`, the face's `gates` (m, h and n, their 1952 rates at 6.3 °C scaled to
`T` by Q₁₀ = 3) and links for Na⁺ (P·m³h), K⁺ (P·n⁴) and the leak (one ion, `leak`, of charge
`leakZ`: Cl⁻ by default). The currents are GHK's, which rectify, so each permeability is the one
whose chord conductance at `at` (−65 mV) is HH's `g` (120, 36 and 0.3 mS/cm²) at the
concentrations given. Spread it into the face beside its $`\phi`$ law, adding the other species'
links: `{ phi: { type: 'capacitive', C: 0.01 }, gates: hh.gates, species: { ...hh.species, 'A-': 'blocked' } }`.
With `linear: true` (and no concentrations) the face gets HH's own linear channels instead:
conductance links, `G` = g, gated the same, whose currents are g(V − E) with E each ion's Nernst
level at the concentrations either side; between two `bath`s without a reference species, that's
their voltage clamp. For a [membrane port](device.md#a-membrane-through-a-window-gated-channels) along a region (an axon
along x), give `area`, the membrane per volume (2/a for radius a), in place of `inside`, `outside`
and `at`: the links are then their linear conductances, `G` = g × area, gated the same, each ion's
reversal potential following from the port's `bath` and the concentrations inside.
`ghkCurrent(z, inside, outside, V, T)` is the GHK current (outward, A/m²) at unit permeability.

## Sources

Helpers that write sources as plain data:

- **Waveforms** for a terminal's `V` or `I`: `pulse({ start, width, amplitude, rise, base })`,
  `square({ high, low, period, duty })`, `triangle({ from, to, period })` (a voltammogram's sweep)
  and `ramp({ from, to, duration, start })`. Each returns `{ t, values }` (with `repeat` for the
  periodic ones), times from the device's time 0. A pulse keeps its area,
  `amplitude · width`, whatever its `rise`; with no rise its edges are jumps, which `advance()`
  lands on and handles exactly, so it must start after t = 0 (where a device starts, and `solve()`
  reads it). `step(dt)` doesn't land on them: it reads a drive at the step's end alone, so a pulse
  inside one step is missed whole (it warns). A ramp or an edge too short for the clock at its
  start (10 ns at t = 1e9 s) is refused.
- **`injector({ name, region, from, to, species, I, headroom, area })`**: a port that injects a species
  into a window at a driven current (a number or a waveform), spread evenly. Its conductance is
  set small enough that at the peak current the port sits `headroom` volts (default 2.5) above
  the window, so every node takes nearly the same share, like a current source: where the
  window's level varies by ΔV, the shares vary by ±ΔV/(2·headroom). In a device with a
  `geometry`, `I` is a current (A) and `area` (m², default 1) the window's cross-section, its
  mean where it varies: left at 1, the port sits headroom/area above the window.
- **`recombination({ material, tau, majority })`**: band-to-band recombination e⁻ + h⁺ ⇌ 0 as
  a bulk reaction, from the low-injection minority lifetime it gives at that majority density,
  $`k_f = 1/(\tau \cdot n_{\mathrm{maj}})`$. A small excess decays at
  $`1/(k_f(n_0 + p_0))`$, so that's τ where the majority is most of $`n_0 + p_0`$ (strongly
  extrinsic): at $`n_0/p_0 = 2`$ the excess decays in 2τ/3.
- **`photogeneration({ material, flux, alpha, mu, from, to, makes, toward })`**: light absorbed as it
  goes in (Beer–Lambert). A photon flux (mol/(m²·s); a power P at photon energy E is
  $`P/(E N_A)`$) enters the material at x = `from` heading toward +x and generates pairs at
  $`G(x) = \Phi\alpha e^{-\alpha(x - \mathrm{from})}`$ until `to`, and nothing outside (so `from` and
  `to` can pick out one layer of a material that's also elsewhere). With `toward: '-x'` it enters
  at `to` instead and heads back to `from` (a cell lit from the right, a photoanode lit through
  its electrolyte). It's
  photon ⇌ e⁻ + h⁺ from a photon reservoir at $`\mu`$ = `mu` (J/mol, well above the gap, e.g.
  `units.eV(3)`), with `kf` a profile against x. `makes` replaces the right-hand side: in an
  organic semiconductor, light makes neutral excitons, `makes: 'X'`. In a planar device the table generates exactly what the light
  loses, $`\Phi(1 - e^{-\alpha(\mathrm{to} - \mathrm{from})})`$ (with a `geometry` whose area
  varies, G is per volume and A(x) weighs it: a cross-section widening along the light generates
  more than the flux through its first face), and the solver averages it
  over each node's box, so the total stays right on a grid coarser than $`1/\alpha`$ (where
  carriers start within a cell still needs the grid). Light through several materials is one
  call per material, each with the flux that reaches it. To switch the light during a run (a
  pulse, a slider), `set()` the device's `bulkReactions` with a new flux: the state carries over,
  and so does an adaptive transient's step size.

Read a transient at points inside the device with `advance(t, { probes })` (see the
[device reference](device.md#using-a-device)). And `units` converts back out of SI for display:
`toPerCm3`, `toMolar`, `toCm2PerS`, `toUm`, `toNm`, `toEV`.

```js
import { Device, FARADAY, units } from 'driftlet';
import { build, layer, ohmic, semiconductor, pulse, injector, recombination } from 'driftlet/kit';

// Holes injected for 0.5 µs into n-Ge under 10 V/cm (Haynes–Shockley), read 1 mm downstream.
const ND = units.perCm3(1e15), I = (0.01 * ND * FARADAY * 50e-6) / 0.5e-6; // 1% of n₀ over 50 µm
const dev = new Device(
  build({
    T: 300,
    library: [semiconductor('Ge')],
    stack: [ohmic(3), layer('Ge', 3e-3, { name: 'bar', donors: ND }), ohmic(0)],
    bulkReactions: [recombination({ material: 'Ge', tau: 20e-6, majority: ND })],
    ports: [injector({ region: 'bar', from: 0.475e-3, to: 0.525e-3, species: 'h+', I: pulse({ width: 0.5e-6, amplitude: I, rise: 1e-9 }) })],
    grid: { hmin: 10e-6, hmax: 10e-6 },
  }),
);
dev.solve();
const run = dev.advance(8e-6, { dtMax: 20e-9, probes: [{ x: 1.5e-3, species: 'h+' }] });
const seen = run.trace.probes[0], k = seen.indexOf(Math.max(...seen));
console.log(`the pulse passes at ${(run.trace.t[k] * 1e6).toFixed(2)} µs, Δp ≈ ${units.toPerCm3(seen[k]).toExponential(1)} cm⁻³`);
```

## Liquid junctions

`henderson(left, right, ions, { T })` and `planck(left, right, ions, { T })` give the junction
potential $`\phi_R - \phi_L`$ (V) between two neutral solutions (mol/m³ by ion), with `ions` their
`{ z, D }` (the data library's `IONS` has that shape):

- **Henderson's** formula takes the junction to be the two solutions mixed in one proportion at
  every point (so every ion's mixing fraction follows the same curve). It's
  a closed form, exact for one salt, and what JPCalc and most electrophysiology corrections use.
- **Planck's** is the steady state of diffusion through a zone held between the two solutions,
  electroneutral and carrying no current, solved by shooting on the Nernst–Planck equations. It's
  exact for that junction, and equal to driftlet's own steady state between two baths. Its steps
  (`steps`, 4000 by default) are graded toward the dilute side, where the field goes as 1/Σz²c,
  and it shoots from there: one salt against the closed form, it's right to well under a µV from
  1:1 to 1e12:1 either way round. It checks itself against half its steps, and says so if they
  differ by more than a µV.

A neutral solute carries no current and feels no field, so it has no part in either: it's left out.

A junction growing freely from first contact is neither: simulate it, as a transient from a
`c0` step. For one salt all three agree; for mixtures they differ by up to a millivolt or so.
Validated against JPCalc (Henderson), and LJPcalc and JLJP (stationary Nernst–Planck), in
test/junction.test.js.

```js
import { henderson, planck, IONS } from 'driftlet/kit';

// 50 mM NaCl against 50 mM KCl, and a K-gluconate pipette (gluconate's D from its relative mobility, 0.33 of K⁺'s).
const ions = { ...IONS, 'gluconate-': { z: -1, D: 0.33 * IONS['K+'].D } };
console.log(1000 * henderson({ 'Na+': 50, 'Cl-': 50 }, { 'K+': 50, 'Cl-': 50 }, ions), 'mV');
const pipette = { 'K+': 140, 'gluconate-': 130, 'Cl-': 10 }, bath = { 'Na+': 145, 'K+': 5, 'Cl-': 150 };
console.log(`Henderson ${(1000 * henderson(pipette, bath, ions)).toFixed(2)} mV, Planck ${(1000 * planck(pipette, bath, ions)).toFixed(2)} mV`);
```

## Recording a transient

`recorder(device, { every, times, probes })` runs a transient in pieces and keeps what a demo
needs to show it: `trace`, the terminal current and voltage (each terminal's voltage, current and
charge passed in `trace.terminals`, and the probes' readings) at every
accepted step from the start, joined up across calls; and `frames`, whole solutions to scrub back
through or draw side by side. Frames are kept at the start, then at each of `times` or every
`every` seconds, which the stepping lands on exactly; with neither, at the end of each call.
Its `advance(tEnd, opts)` takes `Device.advance()`'s options, so an animation calls it once per
frame with a `budgetMs` (`done` says whether it got there), and a run in budgets is step for
step the run made in one go (a first step cut across calls included): its `dt0` is the call's
first step, its `maxSteps` the call's limit over all its pieces, and the solution it returns
counts the call's `steps`. Probes are given to `recorder()`, not to `advance()`, and the
recorder refuses to go on once the device's terminals change (a port added or removed): make
a new one then. Frames already passed when it's called (the device advanced on its own) are
skipped. `frame(t)` is the frame at or just before t.

```js
import { Device } from 'driftlet';
import { build, layer, bath, recorder } from 'driftlet/kit';

// A salt step relaxing: 100 mM KCl in from a bath, into 10 mM held behind a blocking wall.
const dev = new Device(
  build({
    species: [
      { name: 'K+', z: 1, cRef: 1000 },
      { name: 'Cl-', z: -1, cRef: 1000 },
    ],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    stack: [bath({ 'K+': 100, 'Cl-': 100 }, 'Cl-'), layer('water', 100e-6, { c0: { 'K+': 10, 'Cl-': 10 } }), { species: { 'K+': 'blocked', 'Cl-': 'blocked' }, phi: 'neutral' }],
    grid: { hmin: 2e-6, hmax: 2e-6 },
  }),
);
const rec = recorder(dev, { every: 1, probes: [{ x: 100e-6, species: 'K+' }] });
rec.advance(10, { tol: 1e-4 });
console.log(`${rec.frames.length} frames, ${rec.trace.t.length} steps; at the wall after 5 s: ${rec.frame(5).c['K+'].at(-1).toFixed(2)} mol/m³`);
```

## Curated devices

Whole devices from a published parameter set, with reference results from an independent code
to check a run against, so a demo starts from numbers that someone has measured or
benchmarked rather than invented ones. Each returns an ordinary definition (print it to see
every parameter, or edit it).

- **`perovskiteCell({ V, light, bulkSRH })`**: IonMonger's default planar perovskite solar
  cell (Courtier et al., J. Comput. Electron. 18, 1435 (2019)): TiO₂ (100 nm) | MAPbI₃ (400 nm)
  with mobile iodide vacancies over an equal immobile background | spiro-OMeTAD (200 nm), at
  298 K, lit through the TiO₂ (1.4e21 photons/(m²·s) at α = 1.3e7 /m, times `light`). SRH at
  both faces and, unless `bulkSRH: false`, in the perovskite. `V` drives the spiro side's contact,
  so photocurrent is positive. `PEROVSKITE_SCANS` holds IonMonger's own J–V scans of it (steady
  at 1.2 V under light, then 1.2 → 0 → 1.2 V, at seven rates from 1 mV/s to 1 kV/s): per scan
  the current at 0 V, each sweep's maximum power and V_oc, and the hysteresis index, with bulk
  SRH (`full`) and without (`noBulkSRH`). driftlet's test suite reproduces them (and the whole
  loops, to 0.03 mA/cm² where they're gentle and 1 mV where steep). `hysteresis(trace, turn)`
  reads the same figures from a run's trace.

```js
import { Device } from 'driftlet';
import { perovskiteCell, PEROVSKITE_SCANS, hysteresis, recorder } from 'driftlet/kit';

const rate = 10, half = 1.2 / rate; // V/s
const dev = new Device(perovskiteCell({ V: 1.2 }));
dev.solve();
dev.set({ contacts: { right: { V: { t: [0, half, 2 * half], values: [1.2, 0, 1.2] } } } });
const rec = recorder(dev);
rec.advance(2 * half, { tol: 1e-4, dtMax: (2 * half) / 480 });
const ours = hysteresis(rec.trace, half), theirs = PEROVSKITE_SCANS.full.find((s) => s.rate === rate);
console.log(`P_max ${ours.rev.Pmax.toFixed(1)} W/m² going down (IonMonger ${theirs.rev.Pmax}), hysteresis index ${ours.hi.toFixed(4)} (${theirs.hi})`);
```

## Plotting

Solutions are plain arrays, ready for any plotting toolkit. Two helpers save the bookkeeping of
a level diagram:

- `traces(sol, { species, standard, phi, levels, labels, shifts })` (in `driftlet/kit`) returns
  its lines as data: per charged species its voltage $`V_i`$ (`kind: 'level'`) and standard level
  $`V^\circ_i`$ (`'standard'`, the band edges for e⁻ and h⁺), optionally $`\phi`$ (`phi: true`, or a
  list of regions to draw it in only, by name or material, such as an insulator's:
  `phi: ['SiO2']`; see [what's left out](visualization.md#whats-left-out-and-why)) and
  half-reaction levels (`levels: [{ half, label, standard }]`, kinds `'redox'` and
  `'redox-standard'`). Labels typeset the species as a subscript (`V_{SO₄²⁻}`, the species as
  `typeset(name, z)` writes it); `labels` renames lines by id (`{ 'V:e-': 'Fermi level' }`).
  `shifts` gives species display offsets in volts (`{ 'K+': 3.5 }`), moving all of a species'
  lines together so that widely separated species share one readable plot; the label says so
  (⌇). Each line has a colour `role` (`'electron'` for e⁻, `'cation'` (holes too), `'anion'`,
  `'redox'`, `'phi'`) and a `slot` within it, so a colour follows its species whichever lines are
  shown (`speciesRole(sol, name)` gives a species' own); a couple is its equation and its `fixed`,
  so one equation at two fixed μ is two levels, labelled with them. Undefined values are `NaN` (break the line
  there), and doubled interface nodes share an x, so steps draw as vertical lines. The arrays
  are copies, free to edit in place. It also gives the regions (`{ name, material, x0, x1 }`),
  the faces' positions, a suggested range, and `energy`, whether the lines are electron energies
  (eV) or voltages (V).
- `energy: true` (in `traces` and `bandDiagram`) gives the familiar band diagram instead, energy
  up: electrons and holes as electron energies in eV (E_c and E_v from the standard levels, E_Fn
  and E_Fp, or E_F where there are no holes, from the levels), with redox levels and $`\phi`$ (as
  $`-q\phi`$) turned over too and shifts in eV; a standard redox level, drawn at $`-qV^\circ`$, is
  labelled E° there rather than V°. Ions have no band, so asking for one is an error.
  It's the right picture for semiconductor devices; species voltages earn their place where ions
  share the diagram (see [which to use](visualization.md)).
- `bandDiagram(sol, opts)` in `driftlet/plot` draws them as an SVG string, with no DOM needed, in
  the style [reading level diagrams](visualization.md) explains: species voltages thick and solid, standard levels thin and solid, redox
  levels thick and dashed, standard redox levels thin and dashed, $`\phi`$ thin, dotted and grey;
  electrons steel blue, cations warm colours, anions cool ones, redox levels blue-violets (a
  palette checked for colour-vision deficiency, light and dark); a ⌇ across a shifted species,
  with a note. The colours are CSS custom properties (`--driftlet-electron`,
  `--driftlet-cation-1` …, `--driftlet-anion-1` …, `--driftlet-redox-1` …, `--driftlet-ink`, …)
  with defaults of no specificity, so a rule such as `.figure svg { --driftlet-electron: … }`
  restyles them; `THEME` and `themeColor(role, slot, { dark })` give them to other charts.
  `xlim` (m) zooms into a window, with ticks and range fitted to it; `ytick(v)` writes the y
  axis's tick labels. `levelChart(traces, opts)` draws traces you've edited, or any profiles
  against x ($`\log_{10}`$ concentrations, say, with `ytick` writing powers of ten); without
  `range` it fits the range to the lines as drawn, and its y label follows the traces' `energy`
  ('electron energy (eV)' or 'voltage (V)'). Labels, titles and
  the y label mark subscripts TeX-style, `V_{e⁻}` or `C_ox` (a run of letters, digits and
  charge signs), drawn lowered and smaller; tooltips and the accessible name read `V_e⁻`.
  `labelParts(label)` splits a label into its plain and subscript runs, for other renderers.

```js
import { Device } from 'driftlet';
import { build, layer, bath } from 'driftlet/kit';
import { bandDiagram } from 'driftlet/plot';

const def = build({
  species: [
    { name: 'Na+', z: 1, cRef: 1000 },
    { name: 'Cl-', z: -1, cRef: 1000 },
  ],
  materials: { water: { epsr: 78.5, species: { 'Na+': { D: 1.33e-9, mu0: -261.9e3 }, 'Cl-': { D: 2.03e-9, mu0: -131.2e3 } } } },
  stack: [bath({ 'Na+': 100, 'Cl-': 100 }, 'Cl-'), layer('water', 10e-6), bath({ 'Na+': 10, 'Cl-': 10 }, 'Cl-', { I: 0 })],
  grid: { hmin: 0.2e-9, hmax: 50e-9, ratio: 1.15 },
});
const svg = bandDiagram(new Device(def).solve(), { title: 'liquid junction', phi: true, xlim: [0, 1e-6] });
console.log(svg.length); // in a page: element.innerHTML = svg
```

## Checking a definition

`describe(def)` validates a definition and returns a readable summary: each region with its
doping, Debye length and the grid at its ends, each face's law, alignment, blocked species and
reactions, the contacts (a bath read through a reference ion says where its SHE level sits
against the terminal voltage: 1.37 V below for 0.5 M Cl⁻ on table $`\mu^\circ`$), bulk reactions, and
characteristic times (dielectric relaxation, diffusion across each region). It ends with
warnings:

- numbers that look like unit slips (`unitWarnings(def)` gives these alone): a D beyond 1 m²/s
  (cm²/s?), a nonzero $`\mu^\circ`$ under 100 J/mol (eV or volts?), a capacitance over 10 F/m²
  (µF/cm²?), a concentration over 1000 M, lengths over a metre or under an atom, a T under
  200 K (°C?), and so on;
- double layers the grid won't resolve: end cells coarser than the Debye length (the solution's
  `warnings` check this again against the solved concentrations);
- an outside (a bath, a contact's levels) out of equilibrium with a bulk reaction that runs at the
  contact, which would run there for ever: H⁺ and OH⁻ in a bath a little off $`K_w`$ pass a current
  at zero bias;
- the definition's own warnings, which every solution repeats: a material whose data are for
  another temperature than the device's (`semiconductor('Si')` is 300 K's; the device's default
  is 298.15 K), a starting profile the grid doesn't resolve, conventions a statistics model
  relies on.

They're heuristics, prompts to check, never errors.

```js
import { units } from 'driftlet';
import { build, layer, ohmic, describe } from 'driftlet/kit';

const def = build({
  species: [
    { name: 'e-', z: -1 },
    { name: 'h+', z: 1 },
  ],
  materials: {
    Si: { epsr: 11.7, species: { 'e-': { D: 36, mu0: 0, cRef: units.perCm3(2.8e19) }, 'h+': { D: 12e-4, mu0: units.eV(1.12), cRef: units.perCm3(1.04e19) } } },
  },
  stack: [ohmic(0), layer('Si', 1e-6, { name: 'n', donors: units.perCm3(1e17) }), layer('Si', 1e-6, { name: 'p', acceptors: units.perCm3(1e16) }), ohmic(0)],
  grid: { hmin: 1e-9, hmax: 20e-9 },
});
console.log(describe(def)); // … warnings: materials.Si.species.e-.D: 36 m²/s is beyond any real diffusivity …
```

## Checking a result

`check(device, sol, { refine, tol, order })` checks a solved device, and says what it compared, so a
page can show that its numbers hold up. Pass the solution `solve()` or `advance()` returned,
with the Device that returned it (`check(new Device(def), sol)` is another device, at its start),
while it is still the device's state: the checks solve the device as it stands, so a solution
from before a later `set()`, solve or advance fails as **solution**, "not the device's present
state", with nothing else compared. Each solution knows which state of which device it's of, so
this holds for any change, a material's included. A copy (`{ ...sol }`, or a solution sent from
a worker) doesn't, and neither does another device's of the same definition: they're compared by
their numbers (nodes, time, the terminals' voltages, φ), which a change of a material alone can
slip past.

- **converged**: the solve converged (`check(device)`, or `check(device, device.solution())`, on a device not solved or advanced since it was built or `set()` fails here: its state is a layout, or a state whose equations `set()` has changed, not a solution).
- **warnings**: the solution's warnings (unresolved double layers, steep profiles, a weakly held
  part, a material's data for another temperature) and the definition's likely unit slips. They're heuristics, so they're marked `?`, a
  prompt to look, and don't fail the check.
- **balance**, in a steady state: each species' ledger, what comes in through each terminal and
  what each reaction (bulk, or at a face) makes or uses, in mol/(m²·s) and for a charged species
  as a current. The terms must sum to zero. A species that a face lets through only by a law (a
  membrane's permeability, a conductance) or by a reaction has a ledger on each side, with what
  crosses as a term: in a cell, Na⁺ leaks into the cytoplasm as fast as the pump puts it out. Under light it's J = F(G − R), and it says where
  every carrier went: collected, or recombined in the bulk or at which face. Each reaction is a
  term named by its equation; two with the same equation (radiative and SRH recombination, both
  `e- + h+ = 0`) are told apart by their place, `e- + h+ = 0 (bulkReactions[1])`, and
  `sol.bulkReactions[k]` has each one's rates. A species at rest
  (in equilibrium, flows only of round-off against what it could carry) isn't listed. Where none
  is left, it says "equilibrium" only if no flow comes within ε of what it could carry; otherwise
  it names the largest, which may be round-off or a real flow too small to check this way (a
  reverse diode's 1 µA/m², 4e-15 of what its holes could carry), and beside ledgers that do
  balance it names that one too. An electrode's surface species (at a face, or over a port's
  window) has a ledger of its own, what its reactions make and use. A term that isn't a number
  (NaN or ∞) fails the item.
- **conservation**, in a transient: every unreacting stretch, closed or reaching a terminal,
  keeps what it held plus what came in (through its terminals, for the latter). An amount or
  intake that isn't a number fails it.
- **order**, in a steady state (unless `refine: false` or `order: false`): the device solved from
  its definition twice, its species listed as given and in reverse. The same physics must give
  the same steady state, each terminal's voltage (to a µV of the span of the terminals' voltages,
  or of the thermal voltage) and current (to a millionth of itself, where anything flows) and each
  species' amount; where it
  doesn't, one of the two solves converged somewhere that isn't steady, without noticing, or the
  device has more than one steady state, which Newton picks by its path (an unstable one too:
  see [numerics](numerics.md#steady-state) for kicking a state to test it).
  That's rare (round 11's fuzzer found it in ~1% of random reacting devices, by this same test),
  but it's the cheapest check there is on a state the other items can't see past. Both solves
  start from the definition, not this state, so it costs two solves.
- **grid**, in a steady state (unless `refine: false`): the device solved again on a grid twice
  as fine everywhere (half of each `hmin` and `hmax`, the square root of each `ratio`), starting
  from this solution interpolated onto it. These must agree to `tol`:
  - every terminal's current (ports' too);
  - what each species brings in at the contacts and at each port (the charged ones too, so a grid
    too coarse where the currents cancel, at open circuit or by symmetry, still shows);
  - what each reaction turns over (a bulk one's total, a face's rate, a port's over its window);
  - each floating terminal's voltage (an open-circuit voltage, relative to the span of the
    terminals' voltages or the thermal voltage, whichever is larger, so it doesn't matter where
    0 V is);
  - the charges: each region's (with what its faces' diffuse layers hold), each diffuse layer's,
    each contact's D, a capacitive face's, and a port's.

  Each is relative, against itself, with the largest current or charge as a floor under the small
  ones. For charges, the floor is also 1e-9 of the gross ionic charge the regions hold, below which
  a strictly neutral region's charge is round-off. `tol` defaults to 1e-2, about what a plot
  shows; a benchmark wants 1e-3 or less. The discretisation is second order, so the change estimates
  this grid's own error (about ¾ of it); with nothing to compare it's `?`, and so it is where the
  finer grid can't be solved from this state and the state has a history (a transient, a floating
  terminal, a closed stretch) that a solve from cold would lose. Where an error doesn't shrink as the grid's
  steps halve (a port's window falling between nodes), this can't see it; nor where the grid is
  far coarser than what it should resolve while what it compares hardly depends on that (a binary
  salt reacting at its contacts, at open circuit on 4 cells: its voltage, set by the end
  concentrations, moved 4e-5 on halving while 22% off, though its fluxes, now compared, fail). It costs one more solve, so run it once, not on every
  slider move. In a transient it's `?`, not checked: the answer there depends on the whole run
  (and on drives set along the way), so run it again yourself on a grid twice as fine.

It returns `{ ok, items, text }`: `ok` when nothing failed, an item per check
(`{ name, ok, summary, details }`, with `ok: null` for a prompt to look), and `text`, a line
per check marked `ok`, `FAIL` or `?`, ready to log or put on the page.

```js
import { Device, units } from 'driftlet';
import { build, layer, ohmic, semiconductor, photogeneration, check } from 'driftlet/kit';

// An n⁺p silicon cell under blue-green light (α = 1e5 /m), at 0.5 V.
const W = units.um(60.5);
const dev = new Device(
  build({
    T: 300,
    library: [semiconductor('Si')],
    stack: [ohmic(0), layer('Si', units.um(0.5), { donors: units.perCm3(1e19) }), layer('Si', units.um(60), { acceptors: units.perCm3(1e16) }), ohmic(0.5)],
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }, photogeneration({ material: 'Si', flux: 3e-3, alpha: 1e5, mu: units.eV(3), to: W })],
    grid: { hmin: units.nm(1), hmax: units.um(1) },
  }),
);
const report = check(dev, dev.solve());
console.log(report.text);
// ok   balance: 2 ledgers sum to zero …
//        e-: photon = e- + h+: +2.99e-3 (289 A/m²); left contact: -2.23e-3 (-215 A/m²); …
// FAIL grid: on a grid twice as fine (172 → 339 nodes), the largest change is region 0 (Si)
//      charge, … (0.021, over 0.01: refine the grid …): the current is fine (1e-4), but the
//      emitter's depletion charge is 2 % off on this grid; hmin: units.nm(0.25) fixes it.
```

## Live demos

`live(def, opts)` wraps a device for sliders. Call `set(patch)` as often as a control moves
(the patch merges into the definition, as `Device.set()` does), and draw what comes back:

```js nocheck
const dev = live(def, { worker: true, onsolution: (sol, info) => (figure.innerHTML = bandDiagram(sol)) });
slider.oninput = () => dev.set({ contacts: { right: { V: +slider.value } } });
```

- Solves run one at a time, each warm-started from the last. Changes made while one runs are
  merged and solved together, so a fast slider never queues up stale work. On the page's own
  thread, each solve is its own task, so the page paints and takes input in between.
- A change that fails from the warm start is ramped to from the last good state, in more and
  more steps (every number that differs is interpolated), then tried from scratch. If all of
  that fails, the last good solution stays (none, `null`, if nothing has converged yet), with
  `info.failed` and the solver's `warnings`. An invalid change does the same, with `info.error`. `info.ramp` says how many ramp steps were
  needed, `info.ms` how long it took.
- `set()` returns a promise of `{ solution, info }`, and `ready` is the first solve's.
  `solution` is always the last good one.
- `worker: true` solves in a Web Worker (a module worker), keeping the page responsive however
  long a solve takes. It works with the library loaded from a CDN too. A change that can't be
  sent to a worker (a function, as custom statistics hold) is refused alone. `close()` stops
  the worker, and every promise still owed resolves failed, as does any `set()` after it.

```js
import { units } from 'driftlet';
import { build, layer, ohmic, live } from 'driftlet/kit';

const dev = live(
  build({
    species: [
      { name: 'e-', z: -1 },
      { name: 'h+', z: 1 },
    ],
    materials: {
      Si: { epsr: 11.7, species: { 'e-': { D: 36e-4, mu0: 0, cRef: units.perCm3(2.8e19) }, 'h+': { D: 12e-4, mu0: units.eV(1.12), cRef: units.perCm3(1.04e19) } } },
    },
    stack: [ohmic(0), layer('Si', 1e-6, { donors: units.perCm3(1e17) }), layer('Si', 1e-6, { acceptors: units.perCm3(1e16) }), ohmic(0)],
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: 1e-9, hmax: 20e-9 },
  }),
);
for (const V of [0.1, 0.2, 0.3, 0.4]) dev.set({ contacts: { right: { V } } }); // as a slider would
const { solution, info } = await dev.set({ contacts: { right: { V: 0.5 } } });
console.log(`I(0.5 V) = ${solution.current.toFixed(1)} A/m², in ${info.ms.toFixed(1)} ms`);
```

## Particles

`particles(sol, opts)` draws a solution as dots, each a fixed amount of one species (`weight`,
mol/m²), hopping between the cells of a display lattice. The hops' one-way rates come from the
solution, so on average the dots fill each cell as its concentration does and cross each
boundary, net, at its flux: they're a sample of the solution, not a separate model. Dots are
made and unmade by the bulk reactions' one-way rates (so in equilibrium generation and
recombination both go on, in balance) and wherever else the flux diverges (ports, face
reactions), and enter and leave through the contacts and any metal.

- Across a boundary the one-way fluxes have the solution's flux as their difference and
  Scharfetter–Gummel's exchange as their product, which gives a dot in a flat potential the
  diffusivity D. A face crossed by permeability uses its own one-way fluxes (the solution's
  `oneWay`), so the dots crossing each way are Ussing's unidirectional fluxes, as a tracer
  experiment counts them.
- Concentrations span decades, so one weight can't draw them all. A cell that would hold more
  than `cap` dots (for each width asked for that it spans: a density) is a **sea** instead: drawn as shading, holding no dots, exchanging them with
  its neighbours as a contact's reservoir does. A junction then shows its majority carriers as
  seas and its minority carriers as dots. Crossings between two seas through a membrane are
  `events`.
- Options: `species` (which to draw; default every species with a concentration), `dots`
  (about how many per species, for the default `weight`), or `weight` itself (mol/m² per dot,
  one for all or `{ name: weight }`; fixed for the swarm's life), `cap` (default ∞: no seas),
  `cells` (a target), `random`.
- `step(dt)` moves the dots on by dt of the device's time, and returns the swarm. A cell a dot
  would hop out of many times in one step (more than `maxHops`/4, default 200) is a sea for
  that step and is then drawn afresh, so a step far longer than the hop time costs little and
  is still a sample (only its dots' paths are lost). A NaN or negative dt (a first frame, a clock
  that stepped back) moves nothing.
- `update(sol)` takes a new solution. On a transient's frames, the dots move on at the new rates.
  With `{ resample: true }`, for a jump between steady states only (never a transient's frames,
  whose path it would lose), each cell's dots are thinned or added to by the change in what it
  should hold, which keeps them a Poisson sample while moving as few as can be. A solution on
  another grid (a resized device) redraws the lattice and places the dots afresh.
- The swarm has `dots` (`{ species, cell, x }`, placed within a cell by its concentration; each
  keeps its object while it lives, so a page can give it fields of its own, a height say),
  `cells` (`{ x0, x1, region }`: grid nodes in runs as near `L/cells` wide as the nodes allow,
  never across a region boundary or into a metal, so the count and widths come out a little off
  what was asked),
  `weight[name]`, `sea[name]` (1 per sea cell), `expected(name)` (dots per cell on average),
  `events` from the last step (`{ species, kind, x, dir }`: `'in'`, `'out'`, `'made'`,
  `'unmade'`, `'cross'`) and `crossed[name]` (`{ up, down }`: dots across boundary k, at
  `cells[k].x0`, toward +x and −x, k = 0 … cells.length, counted until you zero them). A sea
  is a reservoir, not a sample: nothing is counted between two seas (except through a
  permeable face) and nothing made or unmade in one is an event.
- It's a sample, so its averages are noisy in the usual ways. Successive steps are correlated
  over a hop time, h²/D for a cell h wide, so a cell's count averages to its expectation only
  over many of those. And where the two-way traffic dwarfs the net (a dense species beside a
  sea, a majority carrier anywhere), the net crossing is the small difference of two large
  Poisson counts: its noise is √(up + down), not √(net).

```js
import { Device, GAS_CONSTANT } from 'driftlet';
import { particles } from 'driftlet/kit';

// A species diffusing through a gel slab between two baths: c falls from 1 to 0.1 mol/m³.
const RT = GAS_CONSTANT * 298.15;
const sol = new Device({
  species: [{ name: 'X', z: 0 }],
  materials: { gel: { epsr: 0, species: { X: { D: 1e-9, mu0: 0, cRef: 1 } } } },
  regions: [{ material: 'gel', length: 1e-4 }],
  contacts: {
    left: { phi: 'neutral', species: { X: { type: 'equilibrium', mu: 0 } } },
    right: { phi: 'neutral', species: { X: { type: 'equilibrium', mu: RT * Math.log(0.1) } } },
  },
}).solve();
const swarm = particles(sol, { dots: 300, cells: 20 });
for (let i = 0; i < 100; i++) swarm.step(0.01); // 1 s of the slab's time
console.log(`${swarm.dots.length} dots, each ${swarm.weight.X.toExponential(1)} mol/m²`);
```

The dots are a friendly first picture for teaching. Pages that explain driftlet itself lead with
the fields, so the [pn demo](https://marklundeberg.com/driftlet/demos/pn.html) draws its
carriers this way at the bottom, on the band diagram, and the
[axon demo](https://marklundeberg.com/driftlet/demos/axon.html) the ions crossing its
membrane in each direction, both sides seas (`cap: 0`).

## Alignment from vacuum levels

`vacuumLevel`, `vacuumDipole` and `vacuumZeroCharge` turn vacuum-level estimates (electron
affinities, work functions, Trasatti's absolute SHE) into an interface's alignment. See the
[alignment guide](alignment.md).
