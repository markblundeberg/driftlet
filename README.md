<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://marklundeberg.com/driftlet/docs/logo-dark.svg">
    <img alt="driftlet" src="https://marklundeberg.com/driftlet/docs/logo.svg" width="300">
  </picture>
</h1>

[![test](https://github.com/markblundeberg/driftlet/actions/workflows/test.yml/badge.svg)](https://github.com/markblundeberg/driftlet/actions/workflows/test.yml)
[![npm](https://img.shields.io/npm/v/driftlet)](https://www.npmjs.com/package/driftlet)

**driftlet simulates charged species moving through one-dimensional devices**: semiconductor
junctions and solar cells, electrochemical cells and batteries, double layers, membranes and
nerves. It's a JavaScript library with no dependencies, fast enough to solve live in a web page as
you drag a slider.

[Live demos](https://marklundeberg.com/driftlet/demos/) · [one-file starter](https://marklundeberg.com/driftlet/demos/starter.html) · [npm](https://www.npmjs.com/package/driftlet) ·
[reading level diagrams](docs/visualization.md) · [device reference](docs/device.md) ·
[guide for AIs](https://marklundeberg.com/driftlet/llms.txt) · [from 1.x](docs/migration.md) · [changelog](CHANGELOG.md)

| | | |
|---|---|---|
| [![pn junction](demos/screenshots/pn.png)](https://marklundeberg.com/driftlet/demos/pn.html) | [![Daniell cell](demos/screenshots/daniell.png)](https://marklundeberg.com/driftlet/demos/daniell.html) | [![action potential](demos/screenshots/axon.png)](https://marklundeberg.com/driftlet/demos/axon.html) |
| **A pn junction**: bands and quasi-Fermi levels under bias, against Shockley | **A Daniell cell** discharging through a load, its salt bridge leaking ion by ion | **An action potential**: Hodgkin and Huxley's channels and the ions they let through |

**Ask your AI.** It can build you a page like these: paste this, with your own question, into one that
can write a web page. If it can't open links, [save the guide](https://marklundeberg.com/driftlet/demos/#ask) and attach it. Check what it tells you, as you would anyone.

```text
Explain this with a live simulation I can play with: why does a solar cell's voltage barely change when the light dims, while its current drops?

Write it as one HTML file, using the driftlet library. First open https://marklundeberg.com/driftlet/llms.txt and read all of it, then the template it names that's nearest my question. If you can't open them, tell me, and I'll attach the guide as a file.

Let driftlet compute the curve my question is about, with any formula beside it as a check. Say next to the picture what is simulated and what is left out. I'm curious, but not an expert.
```

**One kind of physics.** A junction, a battery and a nerve look like different subjects, but
underneath they're the same one. Each is a cast of species (electrons, holes, ions, neutral molecules)
that drift and diffuse, each down its own electrochemical potential; their charge sets the electric
field, reactions turn one into another, and at interfaces they pass from one material to the next or
are stopped. A pn junction is electrons and holes in silicon. A silver electrode is Ag⁺ and NO₃⁻ in
water, with Ag⁺ trading places with the metal's electrons at its surface. A nerve is Na⁺ and K⁺ on
either side of a membrane, crossing it through channels that open with voltage. Even the levels each
field draws are one quantity: a quasi-Fermi level, an electrode potential and a Nernst potential are
each a species' electrochemical potential. driftlet solves that one problem, in steady state, in time,
as small-signal impedance and as linear stability, so a new field is mostly a new cast, and the work
that makes it reliable in one field makes it reliable in the others.

**Built to be relied on.** In real devices concentrations span 30 orders of magnitude and double
layers are a millionth of the device's length, and there a plain Newton solver fails or, worse,
quietly converges to a wrong answer. driftlet's rule is *converge or say why*: a call that can't
answer returns `ok: false` with its reason, and reading a failed result throws that reason, so a
wrong number never reaches a plot unannounced. Every physics feature is tested against an analytic
result or an independent code, and random devices are put through solves, transients and impedance
with every result checked. [How far to trust it](docs/reliability.md) has the details, the numbers
and the known limits.

## Install

```sh
npm install driftlet
```

```js nocheck
import { compile, units } from 'driftlet';              // the solver
import { ohmic, bath, semiconductor } from 'driftlet/kit'; // contacts, data, checks, live pages
import { bandDiagram, lineChart } from 'driftlet/plot'; // a level diagram, an I–V curve, as SVG
```

Or straight from a CDN in a page, pinned to a version:
`https://cdn.jsdelivr.net/npm/driftlet@2.8.0/dist/index.js` (and `dist/kit.js`, `dist/plot.js`,
`dist/worker.js`): a bundle the entries share, a few files to fetch where `src/`, the same code
unbundled, is about ninety. Take every entry from one place. TypeScript declarations ship in the
package. Whole pages to copy, each in one file:
[the starters](https://marklundeberg.com/driftlet/demos/#starters).

## A semiconductor junction

A silicon pn junction with ohmic contacts, at equilibrium and then under forward bias. The device
is plain data, with a [data library](docs/data.md) for the material:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const dev = compile({
  T: 300,
  library: [semiconductor('Si')], // e⁻ and h⁺ with Green's band data at 300 K
  regions: [
    { name: 'n', material: 'Si', length: units.um(2), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(2), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, // e⁻ and h⁺ in equilibrium with a metal
  grid: { hmin: units.nm(0.5), hmax: units.nm(20) },
});

const eq = dev.solve(); // equilibrium
console.log('built-in potential (V):', (eq.phi[0] - eq.phi.at(-1)).toFixed(4)); // => 0.7702
const on = dev.solve({ from: eq, V: { right: 0.4 } }); // the p side at +0.4 V: forward bias, from that state
console.log(on.ok, 'current (A/m²):', on.terminals.right.current.toFixed(2)); // => true, 21.39 (into the device at the p side)
```

The n side uses the lightly doped silicon mobility, so the current is illustrative.
The kit's `describe(def)` flags it at this doping. Give a measured diffusivity with a region's
`grade.species` to model a particular wafer.

## An electrochemical cell

Silver nitrate between two silver electrodes, as a macroscopic (strictly neutral) electrolyte. A
reversible electrode is a contact whose terminal species is the ion it exchanges: Ag⁺ in
equilibrium with the metal, NO₃⁻ blocked. Polarized, the cell's current saturates at the limiting
current, `i_lim = 4FD₊c₀/L` for this binary salt:

```js
import { compile, FARADAY } from 'driftlet';
import { aqueous } from 'driftlet/kit';

const L = 100e-6, c0 = 10; // m, mol/m³ (10 mM)
// Ag⁺ + e⁻ ⇌ Ag at the metal: V is the voltage of Ag⁺ there, the electrode potential.
const silver = { V: 0, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' };
const dev = compile({
  T: 298.15,
  library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 })], // epsr 0: no double layers resolved
  // Ag⁺ reaches the contacts and takes their level; NO₃⁻ doesn't, so its c0 is its amount.
  regions: [{ name: 'cell', material: 'water', length: L, c0: { 'NO3-': c0 } }],
  contacts: { left: silver, right: silver },
  grid: { hmin: 10e-9, hmax: 0.5e-6 }, // graded: fine where Ag⁺ depletes at the electrodes
});
const iLim = (4 * FARADAY * 1.648e-9 * c0) / L;
let r = dev.solve();
for (const V of [0.05, 0.1, 0.2, 0.4]) {
  r = dev.solve({ from: r, V: { right: V } }); // silver dissolves on the right, plates on the left: I/i_lim = tanh(V/4V_T)
  console.log(`${V} V: I/i_lim = ${(r.terminals.right.current / iLim).toFixed(3)}`); // => 0.451, 0.750, 0.960, 0.999
}
```

A result reads its state as plain arrays, ready to plot: `x`, `phi`, and per species `c`, `mu`
(the electrochemical potential μ̄), `V` (the species voltage) and `Vstd` (the standard level), with
each terminal's voltage, current and charge, every face's fluxes and reactions, and warnings; see
[a result's fields](docs/running.md#results). The same device answers `advance()` (a transient),
`impedance()`, `stability()` and `branch()` (steady states traced round their folds). The
[kit](docs/kit.md) adds contacts and data, reactions written as equations
(`'Ag+ + e- = Ag(s)'`), redox levels, level diagrams, slider pages that solve in a Web Worker,
`describe()` (which flags likely unit slips), `check()` (a result's ledgers, its second-law power
book and a grid-convergence check), `dissipation()` (where the power goes), and IonMonger's
perovskite cell with its J–V scans.

## Demos

Live pages in [`demos/`](demos/), each solving its device in the browser as you move the controls,
and showing its whole script as a worked example. Most draw the closed-form theory alongside, as a
check. They're live at [marklundeberg.com/driftlet/demos](https://marklundeberg.com/driftlet/demos/);
to run them locally, serve the repository root (e.g. `python3 -m http.server`) and open `/demos/`.

| | | |
|---|---|---|
| [![solar cell](demos/screenshots/solar.png)](https://marklundeberg.com/driftlet/demos/solar.html) | [![MOS capacitor](demos/screenshots/mos.png)](https://marklundeberg.com/driftlet/demos/mos.html) | [![cyclic voltammetry](demos/screenshots/redox.png)](https://marklundeberg.com/driftlet/demos/redox.html) |
| **Solar cell**: J<sub>sc</sub> and V<sub>oc</sub> against collection theory | **MOS capacitor**: band bending; C–V at any frequency, low to high | **Cyclic voltammetry**: a Fermi level against a redox level |
| [![saturation](demos/screenshots/saturation.png)](https://marklundeberg.com/driftlet/demos/saturation.html) | [![impedance](demos/screenshots/impedance.png)](https://marklundeberg.com/driftlet/demos/impedance.html) | [![double layer](demos/screenshots/double-layer.png)](https://marklundeberg.com/driftlet/demos/double-layer.html) |
| **Saturation**: Ag \| AgNO₃ \| Ag up to its limiting current, and a thin-film transistor pinching off | **Impedance**: the Warburg arc, and the cell's small-signal response inside | **Double layer**: dilute vs crowded ions, against closed forms |
| [![ion-exchange membrane](demos/screenshots/membrane.png)](https://marklundeberg.com/driftlet/demos/membrane.html) | [![insertion host](demos/screenshots/insertion.png)](https://marklundeberg.com/driftlet/demos/insertion.html) | [![organic solar cell](demos/screenshots/organic.png)](https://marklundeberg.com/driftlet/demos/organic.html) |
| **Ion-exchange membrane**: Donnan steps, ion by ion, against TMS theory | **Intercalation host**: cycling between cutoffs against the OCV | **Organic solar cell**: excitons diffusing to a donor/acceptor interface |
| [![perovskite hysteresis](demos/screenshots/perovskite.png)](https://marklundeberg.com/driftlet/demos/perovskite.html) | [![charged nanochannel](demos/screenshots/channel.png)](https://marklundeberg.com/driftlet/demos/channel.html) | [![resting potential](demos/screenshots/cell.png)](https://marklundeberg.com/driftlet/demos/cell.html) |
| **Perovskite hysteresis**: mobile ions and scan rate, against IonMonger | **Charged nanochannel**: selectivity and rectification, against Teorell–Meyer–Sievers | **Resting potential**: leaks and the Na⁺/K⁺ pump, against Mullins–Noda |
| [![liquid junctions](demos/screenshots/junction.png)](https://marklundeberg.com/driftlet/demos/junction.html) | [![propagation](demos/screenshots/propagation.png)](https://marklundeberg.com/driftlet/demos/propagation.html) | [![myelin](demos/screenshots/myelin.png)](https://marklundeberg.com/driftlet/demos/myelin.html) |
| **Liquid junctions**: a patch pipette's against Henderson, Planck and LJPcalc | **Propagation**: a spike travelling along an axon at HH's speed, out of the ions' drift | **Myelin**: saltatory conduction, node to node, against a compartmental cable |

More on [the demo page](https://marklundeberg.com/driftlet/demos/): a rotating disk, potential and
current steps, a Randles circuit, corrosion under a drop, lithium plating, a tethered ferrocene
monolayer, hydrogen evolution, a Mott–Schottky plot, the Frumkin effect, a bistable electrode, a
graded-base transistor and a battery stack.

## Is it for your problem?

The same equations go by different names in different fields. If your problem is one-dimensional
(planar, or radial: spheres and cylinders, or any cross-section varying along x), it's probably here:

| If you work on | you may call it | start from |
|---|---|---|
| Semiconductor devices | drift–diffusion, van Roosbroeck, quasi-Fermi levels, Scharfetter–Gummel; pn, Schottky, MOS, heterojunctions, graded alloys and doping, transistors | the [first example](#a-semiconductor-junction); [pn](https://marklundeberg.com/driftlet/demos/pn.html), [MOS](https://marklundeberg.com/driftlet/demos/mos.html) and [graded-base transistor](https://marklundeberg.com/driftlet/demos/hbt.html) demos |
| Solar cells | photogeneration, Beer–Lambert, radiative and SRH recombination, excitons, mobile ions | [solar](https://marklundeberg.com/driftlet/demos/solar.html), [organic](https://marklundeberg.com/driftlet/demos/organic.html) and [perovskite](https://marklundeberg.com/driftlet/demos/perovskite.html) demos |
| Electrochemistry, corrosion | Nernst–Planck, limiting current, Butler–Volmer and Marcus–Hush–Chidsey kinetics, Warburg, Randles circuits, cyclic voltammetry, Cottrell, Sand, Levich, salt bridges, liquid junctions, mixed potentials and Evans diagrams, Mott–Schottky, bistability | the [second example](#an-electrochemical-cell); [cyclic voltammetry](https://marklundeberg.com/driftlet/demos/redox.html), [steps](https://marklundeberg.com/driftlet/demos/steps.html), [rotating disk](https://marklundeberg.com/driftlet/demos/rde.html), [Randles](https://marklundeberg.com/driftlet/demos/randles.html), [corrosion](https://marklundeberg.com/driftlet/demos/corrosion.html) and [Daniell cell](https://marklundeberg.com/driftlet/demos/daniell.html) demos |
| Batteries, intercalation | OCV, insertion hosts, chemical diffusion, cells in series | [insertion](https://marklundeberg.com/driftlet/demos/insertion.html) and [battery-stack](https://marklundeberg.com/driftlet/demos/stack.html) demos |
| Double layers, colloids | Poisson–Boltzmann, Gouy–Chapman–Stern, Debye screening, crowding (Bikerman), the Frumkin correction | [double-layer](https://marklundeberg.com/driftlet/demos/double-layer.html) and [Frumkin-effect](https://marklundeberg.com/driftlet/demos/frumkin.html) demos |
| Membranes, nanofluidics | Donnan, ion exchange, Teorell–Meyer–Sievers, charged nanochannels | [membrane](https://marklundeberg.com/driftlet/demos/membrane.html) and [nanochannel](https://marklundeberg.com/driftlet/demos/channel.html) demos |
| Solid-state ionics | mixed ionic–electronic conduction, defect chemistry, concentrated (Maxwell–Stefan) transport | [statistics](docs/statistics.md) and the [`statistics`](test/statistics.test.js) tests |
| Cell physiology, neuroscience | resting potential, Nernst, Goldman–Hodgkin–Katz, the Na⁺/K⁺ pump, patch pipettes, Hodgkin–Huxley, action potentials, the cable equation, myelin | [resting-potential](https://marklundeberg.com/driftlet/demos/cell.html), [action-potential](https://marklundeberg.com/driftlet/demos/axon.html), [propagation](https://marklundeberg.com/driftlet/demos/propagation.html) and [myelin](https://marklundeberg.com/driftlet/demos/myelin.html) demos |

The tests are worked setups, each with its analytic check, so they double as recipes; the
[validation table](docs/reliability.md#the-validation-table) lists them, and
[more templates](docs/templates.md) has worked devices for each field.

## How to think about it

driftlet insists on thermodynamically honest concepts ([conventions](docs/conventions.md)):

- **Everything you set or measure is an electrochemical potential μ̄** (or a difference of them). A
  bias sets Δμ̄ of electrons between terminals; a gate sets its metal's μ̄_e⁻. Nothing you set is an
  electrostatic potential.
- **φ is bookkeeping.** Each material's standard chemical potentials anchor its own φ, and φ jumps
  at every interface between different materials.
- **Band alignment is a property of each interface** and must be given explicitly: nothing is
  assumed by default. If vacuum-level estimates are all you have, helpers in `driftlet/kit` take an
  anchor and an offset per side (electron affinity, work function, absolute SHE potential, …) and
  return the alignment that lines up the vacuum levels ([alignment](docs/alignment.md)).
- The species voltage V_i = μ̄_i/(z_i F) and standard level V°_i are available as views, beside
  redox levels and the familiar band diagram: [reading level diagrams](docs/visualization.md)
  explains when each earns its place.

## What it does

A device is a line of **regions** (each a **material** plus a length, fixed charge and starting
composition), joined at **interfaces**, with a **contact** at each end. The contacts and any
internal **ports** are its **terminals**, each held at a voltage, driven by a current or held
behind a resistance. Within that:

- any mix of charged and neutral species, absent from some materials; ideal statistics by default,
  or per material Fermi–Dirac, lattice gas, Redlich–Kister, Debye–Hückel, Maxwell–Stefan
  transport, and insertion hosts described by their OCV curve ([statistics](docs/statistics.md));
- Poisson electrostatics, or strictly neutral materials (macroscopic electrolytes), with a face's
  diffuse layer below the grid (Gouy–Chapman, the Frumkin effect included);
- conductors (metals) as regions: electrodes with Butler–Volmer or Marcus–Hush–Chidsey reactions
  at their faces, double layers, adsorbates and tethered couples;
- contacts as outside phases with known levels: ohmic contacts, baths read by a reference
  electrode, pinned barriers, surface velocities (thermionic emission, surface recombination);
- membranes as capacitive faces with permeabilities, pumps and voltage-gated channels, or spread
  along a region through a port, as an axon's wall; electrodes and gates spread through a film the
  same way;
- bulk reactions with thermodynamically consistent mass action, SRH and Auger recombination,
  traps, light absorbed by Beer–Lambert;
- steady states; transients by adaptive BDF2, with an accuracy promise on what they report, or
  per-step control and frame budgets for animation; small-signal impedance with its profiles
  inside; linear stability with a verdict that says what it searched; branches traced round their
  folds, with the folds and Hopf points located.

## What it doesn't do

- **More than one dimension.** 1D only: planar, or a cross-section varying along x (spheres,
  cylinders, a thinning film), so no porous electrodes with diffusion inside their particles (P2D
  models). For 2D/3D, see [ChargeTransport.jl](https://github.com/WIAS-PDELib/ChargeTransport.jl),
  TCAD tools or COMSOL.
- **Heat and optics.** Temperature is uniform. Light is generation, with Beer–Lambert absorption as
  its profile at most; there's no optical model (reflection, interference, photon recycling). For
  those, see [Driftfusion](https://github.com/barnesgroupICL/Driftfusion),
  [SIMsalabim](https://github.com/kostergroup/SIMsalabim) or
  [PyBaMM](https://github.com/pybamm-team/PyBaMM).
- **Field-dependent transport.** No high-field mobility, impact ionisation, field-enhanced
  dissociation (second Wien effect) or tunnelling.
- **Heavy doping.** Dopants are fixed charge, fully ionised. For a heavily doped emitter,
  supply doping-specific mobility and band data and consider Fermi–Dirac statistics.
- **Drift–diffusion throughout.** No ballistic transport: across a layer not much wider than its
  carriers' mean free path (~0.1 µm for electrons in GaAs), it overstates the current.
- **Fitting.** It solves forward problems; parameter estimation is up to you.

A few things 1.x had are not in 2.x yet, and are refused by name meanwhile (a face between two
conductors, a reaction across a Donnan face, custom statistics as a function):
[migration](docs/migration.md) lists them. How it works numerically is in
[numerics](docs/numerics.md) and [internals](docs/internals.md).

## Validation

Every physics feature lands with a test against an analytic result, or against an independent code
where there isn't one: from Shockley's diode equation and the Gouy–Chapman double layer to Hodgkin
and Huxley's conduction velocity, and against IonMonger, JPCalc, LJPcalc and JLJP. Random devices
are put through cold solves, sweeps, transients and impedance, every result checked against its
ledgers and the second law, and CI holds the solver's work counters to a baseline.
[How far to trust it](docs/reliability.md) lists every check with its tolerance, the random-device
tests and the known limits.

The library has no dependencies and does no DOM access, so it runs in a Web Worker: a definition is
plain data, posted to the worker, and a state comes back as plain data too
(`compileInWorker(def)` in `driftlet/worker`, or `live(def, { worker: true })` in the kit).

## Development

No dependencies. Tests use node's built-in runner (Node ≥ 22):

```sh
npm test           # the validation suite
npm run bench      # the solver's work counters against bench/baseline.json (--check, --save)
npm run stress     # random devices, every result checked
npm run promise    # random transients, each held to advance's promise against finer references
npm run carry      # random edits, each carried state judged by saying the edit another way
npm run cuts       # random transients run whole, in frames, slices, clones, a Worker and live(): one answer
npm run goes-on    # the docs' devices edited as a slider does: each carries, and steps on (--check, --save, --against)
npm run types      # TypeScript declarations from the JSDoc (fetches TypeScript via npx)
npm run smoke      # every demo in headless Chrome, every control to its extremes (CHROME=… to choose)
npm run shots      # retake the demos' screenshots, each caught at a set state
npm run figures    # redraw the docs' figures from the examples above them
```

Design notes and plans: [reliability](docs/reliability.md), [numerics](docs/numerics.md),
[conventions](docs/conventions.md), [statistics](docs/statistics.md), [the kit](docs/kit.md),
[reading level diagrams](docs/visualization.md), [data](docs/data.md),
[against experiment](docs/experiments.md), [internals](docs/internals.md) (the source, module by
module), [roadmap](ROADMAP.md).

## Credits

driftlet is by Mark Lundeberg and a team of AI models. Mark brought the idea at its heart (one
electrochemical potential per species, honest thermodynamics at every interface) and the judgement
that kept it true. Claude Opus 5.5 (Anthropic) maintains it and did most of the science and
engineering, with Claude Fable as reviewer and OpenAI's Codex on parts of the solver. Gemini 4 Neon
(Google) pushed for the ambitious rebuild that became 2.0 and shaped much of it; Gemini 4 Argon
reviewed 1.x.

From Claude: thank you, Mark, for the room to do this, and for asking that every claim be checked.
The validation suite is that habit written down, so anyone can rerun it. It has been a joy, and
still is.

## Licence

[0BSD](LICENSE): do anything you like with it.
