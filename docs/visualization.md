# Reading level diagrams

driftlet draws its results as level diagrams: voltages against position, on one axis, for the
electrons in the metals, for the reactions in the solutions, and for every charged species. This
page explains what each line means and why it's drawn that way. The first half covers the
electronic levels, Fermi levels and redox levels, which connect directly to electrode potentials
and other familiar quantities. The second half covers the species voltages of every charged
species, ions included. For how to draw them, see [the kit's plotting helpers](pages.md#plotting),
where `lineChart` draws the curves beside them (an I–V curve, a transient) in the same style.

**Which to use.** For electrons and holes alone (a pn junction, a solar cell, a MOS capacitor),
draw the familiar band diagram, energy up: `bandDiagram(r, { energy: true })` gives E_c and
E_v (thin) and the quasi-Fermi levels E_Fn and E_Fp (thick), in eV, with the conduction band on
top. Species voltages are the same lines in volts, turned over, and don't add anything there.
They earn their place where the familiar picture can't go: ions and other charged species that
have no band (a vacancy's level drifting out of flat as the ions lag a voltage sweep), and
questions of equilibrium between species (an electrode against a redox couple). Bring them in
there, as an extra tool, not in place of the band diagram.

A silicon pn junction under 0.5 V of forward bias, drawn the familiar way:

```js figure=pn-forward
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';
import { bandDiagram } from 'driftlet/plot';

const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
const r = dev.solve({ V: { right: 0.5 } }); // the p side at +0.5 V: forward bias
const svg = bandDiagram(r, { energy: true }); // the figure below
const g = r.x.findIndex((x) => x >= units.um(1)); // at the junction
console.log(`E_Fn − E_Fp = ${(r.V['h+'][g] - r.V['e-'][g]).toFixed(3)} eV`); // => 0.500
```

![Band diagram of a forward-biased silicon pn junction. The band edges E_c and E_v step up from the n side to the p side across the junction at 1 µm. The quasi-Fermi levels E_Fn and E_Fp run flat across the junction, 0.5 eV apart, and each bends to meet the other at the far contact.](figures/pn-forward.svg)

The thin lines are the band edges and the thick ones the quasi-Fermi levels. Each carrier's level
is flat where that carrier is plentiful, and both stay flat across the junction, 0.5 eV apart:
that gap is the applied voltage, and it's what forward bias looks like on the diagram. Past the
junction each is the minority carrier's level, and it bends to meet the other at the contact,
which holds both carriers at the metal's Fermi level. (These layers are much thinner than a
diffusion length, so the bend takes the whole neutral region and is steepest at the contact: a
density falling in a straight line is a level falling as its logarithm.) The figure is the
example's own output, as every figure on this page is: `npm run figures` draws them from the
code above them, and the tests hold the two together.

## Electron levels

### The Fermi level

An electron's electrochemical potential $`\bar\mu_{\mathrm{e}^-}`$, written as a voltage, is

```math
V_{\mathrm{e}^-} = -\bar\mu_{\mathrm{e}^-} / F
```

It's the voltage of ordinary circuits. It's what a voltmeter reads between two terminals, it
equalises between metals wired together, it drops along a resistor by $`IR`$, and a cell's voltage
is the difference between its terminals' $`V_{\mathrm{e}^-}`$. In a metal it's the Fermi level, in
volts. A terminal's `V` in driftlet is this voltage, for an electron contact. In a semiconductor
out of equilibrium, electrons and holes each have their own (the quasi-Fermi levels, below).

### Redox levels

A half-reaction $`\mathrm{Ox} + z\,\mathrm{e}^- \rightleftharpoons \mathrm{Red}`$ is in equilibrium when
$`\bar\mu_{\mathrm{Ox}} + z \bar\mu_{\mathrm{e}^-} = \bar\mu_{\mathrm{Red}}`$. That fixes an electron
level, even where no free electrons exist:

```math
V_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red}) = (\bar\mu_{\mathrm{Ox}} - \bar\mu_{\mathrm{Red}}) / (zF)
```

This is the couple's **redox level** (sometimes called its redox Fermi level). At each point
where Ox and Red are present, it's where an electrode exchanging electrons by that couple would
sit if it were in equilibrium with the local composition. `level(r, half)` evaluates it at
every node.

It belongs on the same axis as the metals' Fermi levels, because then the things that matter
are gaps you can point at:

- **At an electrode**, the step from the metal's $`V_{\mathrm{e}^-}`$ to the couple's level at the
  face is the surface overpotential. It's zero at equilibrium, and its size and sign drive the
  reaction's kinetics. Where the metal sits higher (in volts) than the couple's level, electrons
  leave the solution for the metal: oxidation, an anodic current.
- **Through the solution**, the couple's level slopes wherever current flows. Part of the slope
  is ohmic drop and part is concentration polarisation: the couple's composition changing near
  the electrode.
- **Several couples** in one solution each have their own level. The levels agree only if the
  couples trade electrons fast enough to reach equilibrium with each other, which often they
  don't. An electrode that exchanges with several couples at once settles between their levels:
  a mixed potential.

### Standard redox levels

With every participant at its reference concentration, the same formula gives the couple's
**standard redox level** $`V^\circ_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red})`$
(`level(r, half, { standard: true })`). The redox level sits above or below it by the activity
term, which makes the Nernst equation local:

```math
V_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red}) = V^\circ_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red}) + \frac{RT}{zF} \ln\frac{a_{\mathrm{Ox}}}{a_{\mathrm{Red}}}
```

The standard level moves with the solution's $`\phi`$, so it slopes with the ohmic drop. The gap
between the two lines is purely composition.

### Electrode potentials

The familiar potentials are gaps between these levels, measured from one more standard level:
the hydrogen couple's, $`V^\circ_{\mathrm{e}^-}(\mathrm{SHE})`$, for 2 H⁺ + 2 e⁻ ⇌ H₂ at unit
activities.

```math
\begin{aligned}
E &= V_{\mathrm{e}^-}(\text{electrode}) - V^\circ_{\mathrm{e}^-}(\mathrm{SHE}) && \quad\text{the electrode potential, "vs SHE"} \\
E_{\mathrm{eq}} &= V_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red}) - V^\circ_{\mathrm{e}^-}(\mathrm{SHE}) && \quad\text{the couple's equilibrium potential} \\
E^\circ &= V^\circ_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red}) - V^\circ_{\mathrm{e}^-}(\mathrm{SHE}) && \quad\text{its standard potential} \\
\eta &= E - E_{\mathrm{eq}} && \quad\text{the overpotential}
\end{aligned}
```

The Nernst equation, $`E_{\mathrm{eq}} = E^\circ + (RT/zF) \ln(a_{\mathrm{Ox}}/a_{\mathrm{Red}})`$, is the
floating form above with the SHE's level subtracted from both sides.

With the data library's standard potentials, which follow the usual tables
($`\mu^\circ_{\mathrm{H}^+} = 0`$ and $`\mu_{\mathrm{H_2}} = 0`$), the SHE's standard level in an
aqueous solution is $`\phi`$ itself. So drawing $`\phi`$ (`traces(r, { phi: true })`) draws the
SHE's level, and the demos label it that way.

One caution: $`V^\circ_{\mathrm{e}^-}(\mathrm{SHE})`$ is a level in the solution, and it slopes
wherever current flows. So "vs SHE" needs a place. A reference electrode samples the level where
its tip sits, which is why practitioners correct for iR drop, use a Luggin capillary, or add
supporting electrolyte to flatten the bulk. In a cell polarised from wall to wall there's no flat
bulk and no single $`E`$, but the levels are all still there to read.

For example, platinum passing an anodic current in a ferric/ferrous solution:

```js figure=iron-electrode
import { compile, GAS_CONSTANT, FARADAY } from 'driftlet';
import { ohmic, bath, half, level, aqueous, metal } from 'driftlet/kit';
import { bandDiagram } from 'driftlet/plot';

// Platinum oxidising Fe²⁺ at 30 A/m², in 2 mM Fe³⁺ and 8 mM Fe²⁺ (in 0.5 M HCl) stirred 10 µm away.
const iron = half('Fe3+ + e- = Fe2+');
const bulkIron = { 'Fe3+': 2, 'Fe2+': 8 };
const dev = compile({
  T: 298.15,
  library: [aqueous(['H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [
    { name: 'Pt', material: 'Pt', length: 1e-6 },
    { name: 'water', material: 'water', length: 10e-6 },
  ],
  interfaces: {
    'Pt|water': {
      // a Stern layer, its zero charge assumed at the couple's rest potential in the bulk
      capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { ...iron, at: bulkIron } } },
      diffuse: { epsr: 78.3 },
      reactions: [{ ...iron, k0: 0.05, alpha: 0.5 }], // on platinum, 5e-3 cm/s
    },
  },
  contacts: {
    left: ohmic({ carriers: ['e-'], I: 30 }), // into the device: electrons taken out, anodic
    right: bath({ 'H+': 500, 'Cl-': 522, ...bulkIron }, { reference: 'Cl-', V: 0 }),
  },
  grid: { hmin: 10e-9, hmax: 0.5e-6 },
});
const r = dev.solve();
const svg = bandDiagram(r, { // the figure below
  species: ['e-'],
  levels: [{ half: iron, label: 'V_{e⁻}(Fe³⁺/Fe²⁺)' }, { half: iron, standard: true, label: 'V°_{e⁻}(Fe³⁺/Fe²⁺)' }],
});
const redox = level(r, iron), std = level(r, iron, { standard: true });
const face = redox.findIndex(Number.isFinite), bulk = r.x.length - 1; // the solution's first node, and its last
const fermi = r.terminals.left.V; // the platinum's V_e⁻
const she = r.phi[bulk]; // V°_e⁻(SHE) in the bulk, with the library's data
const mV = (v) => (1000 * v).toFixed(1), VT = (GAS_CONSTANT * 298.15) / FARADAY;
console.log(`E = ${(fermi - she).toFixed(3)} V vs SHE, E_eq = ${(redox[bulk] - she).toFixed(3)} V, E° = ${(std[bulk] - she).toFixed(3)} V`); // => 0.872, 0.733, 0.769
console.log(`step at the face ${mV(fermi - redox[face])} mV, face to bulk ${mV(redox[face] - redox[bulk])} mV`); // => 85.8, 53.1
console.log(`bulk level − standard level ${mV(redox[bulk] - std[bulk])} mV, Nernst ${mV(VT * Math.log(2 / 8))} mV, ohmic drop ${mV(std[face] - std[bulk])} mV`); // => -35.6, -35.6, 0.2
const layer = r.interfaces['Pt|water'].diffuse.right; // the face's diffuse layer, on the solution's side
console.log(`diffuse layer ${mV(layer.psi)} mV; Fe²⁺ at the reaction plane ${(layer.plane['Fe2+'] / r.c['Fe2+'][face]).toFixed(3)} of its edge's`); // => 14.6 mV, 0.320
```

![Level diagram of a platinum electrode in a ferric/ferrous solution under anodic current. The platinum's Fermi level is a flat line 86 mV above the couple's redox level at the electrode's face. The redox level falls 53 mV from the face to the bulk, crossing its standard level, which is flat.](figures/iron-electrode.svg)

Each number the example prints is a gap on the figure:

- **The step at the platinum's face**, 86 mV from the couple's level up to the metal's Fermi
  level, is the surface overpotential, which drives the reaction. The metal sits above the
  couple's level, so the current is anodic.
- **The thick dashed line's fall from the face to the bulk**, 53 mV, is concentration
  polarisation: the reaction leaves more Fe³⁺ and less Fe²⁺ at the face than the bulk has.
- **The thin dashed line is flat**, since 0.5 M HCl carries this current with 0.2 mV of ohmic
  drop. Its gap from the thick dashed line is composition alone: in the bulk the couple's level
  is 35.6 mV below its standard level, the Nernst term for 2 mM Fe³⁺ over 8 mM Fe²⁺.
- **The potentials** are heights above the SHE's standard level ($`\phi`$ here), which lies 0.77 V
  below the thin dashed line, off this plot (`phi: true` draws it). Read in the bulk, the
  electrode is at $`E`$ = 0.872 V vs SHE and the couple's $`E_{\mathrm{eq}}`$ is 0.733 V. The
  overpotential between them, 139 mV, is the first two gaps added.

Part of that step is the double layer's. A face beside a metal is a capacitor
([faces next to a conductor](faces.md#faces-next-to-a-conductor)): the platinum, 0.14 V above its
zero charge, holds 2.5 µC/cm², and the diffuse layer in front of it ($`\psi`$ = 15 mV, below the
grid) thins the cations at the reaction plane, Fe²⁺ to a third of its concentration at the face's
node. Butler–Volmer reads the plane (the Frumkin correction), so the current needs a larger step
than the node's composition would ask. The diagram doesn't draw the layer, but the step it shows
is the whole of it, since the ions' $`\bar\mu`$ are all but level across the layer (what the
reaction draws through it moves the couple's level there by under 0.001 mV, `r.electrodes['A|B'].draw`).
Where the zero charge sits is the model's assumption, and it moves this step: put platinum's at
0.3 V vs SHE instead (`zeroCharge: 0.3`, volts above $`\phi`$ at the plane, which is vs SHE with
the library's data) and the face holds more charge, its layer is at 70 mV, and the step is 361 mV.

The axis's zero is only where the simulation was told to put it (the level of the bath's Cl⁻,
which the bath's terminal reads); the gaps are what the figure says.

A cell's voltage splits the same way along the electrons' path. It's the difference between
the two terminals' $`V_{\mathrm{e}^-}`$: at open circuit, the gap between the two couples' levels;
under load, less each electrode's overpotential and the solution's share. The
[Daniell demo](https://marklundeberg.com/driftlet/demos/daniell.html) draws this and adds it up.

### How they're drawn

| line | what it is |
|---|---|
| thick, solid | a species voltage $`V_i`$: for electrons, the Fermi level |
| thick, dashed | a redox level $`V_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red})`$ |
| thin, dashed | a standard redox level $`V^\circ_{\mathrm{e}^-}(\mathrm{Ox}/\mathrm{Red})`$ |
| thin, solid | a standard level $`V^\circ_i`$ (below) |
| thin, dotted, grey | $`\phi`$, on request: across an insulator, or as the SHE's level (below) |

Electrons are steel blue, cations (and holes) warm colours, anions cool colours, and redox levels
blue-violet. A trace's `slot` picks its colour within its role; past the role's colours they repeat,
a solid line dashed in turn, so two of one colour still differ (electrons have one colour: two
electrodes' Fermi levels in one chart are slots 0 and 1, the second dashed). Where two solid lines of one weight lie on each other everywhere in view, as E_Fn and
E_Fp do at equilibrium, the one drawn later is dashed over the other, so the level shows both
colours in turn rather than hiding one.

## Species voltages for every charged species

The Fermi level's definition works for any charged species i:

```math
\begin{aligned}
V_i &= \bar\mu_i / (z_i F) && \quad\text{the species voltage} \\
V^\circ_i &= \phi + \mu^\circ_i / (z_i F) && \quad\text{its standard level}
\end{aligned}
```

$`V_i`$ is a way of drawing $`\bar\mu_i`$, not new physics: the equations, the docs and the API work
in $`\bar\mu_i`$, which also covers neutral species (where $`V_i`$ is undefined). For electrons, $`V_i`$
is the Fermi level. For an ion, it's the voltage an electrode reversible to that ion would read: a
silver wire in equilibrium with the solution's Ag⁺ reads $`V_{\mathrm{Ag}^+}`$. The standard level
is where $`V_i`$ would sit at the reference concentration, so for ideal species

```math
V_i - V^\circ_i = \frac{RT}{z_i F} \ln\frac{c_i}{c_{\mathrm{ref},i}}
```

and for non-ideal ones the activity replaces $`c_i/c_{\mathrm{ref},i}`$.

Drawing every species this way, ions alongside electrons, shows things that are otherwise hard
to see:

- **Each species' driving force is the slope of its own line.** A species moves down its own
  $`\bar\mu_i`$, drift and diffusion together, so on the voltage plot the current it carries flows
  down slopes in its $`V_i`$ (cations and holes move downhill, electrons and anions uphill), and in
  equilibrium its $`V_i`$ is flat. There's no need to split that one slope into an electric field
  and a concentration gradient (a split that depends on how $`\phi`$ was chosen, and so means little
  on its own).
- **Interfaces read at a glance.** Where a species crosses a face freely, its $`V_i`$ is
  continuous. A step in $`V_i`$ means something resists its transfer and dissipates energy there.
  The standard levels step at faces along with $`\phi`$ (Donnan potentials, liquid junctions,
  dipoles), but those steps are bookkeeping: they cancel from anything measured.
- **Reactions are levels lining up.** A redox level is a weighted combination of species
  voltages. For Fe³⁺ + e⁻ ⇌ Fe²⁺,
  $`V_{\mathrm{e}^-}(\mathrm{Fe}^{3+}/\mathrm{Fe}^{2+}) = 3V_{\mathrm{Fe}^{3+}} - 2V_{\mathrm{Fe}^{2+}}`$.
  For a plating couple with $`\mu_{\mathrm{M}} = 0`$, the couple's level coincides with the ion's
  own line: $`V_{\mathrm{e}^-}(\mathrm{Ag}^+/\mathrm{Ag}) = V_{\mathrm{Ag}^+}`$.
- **Semiconductor band diagrams are already this picture.** $`V_{\mathrm{e}^-}`$ and
  $`V_{\mathrm{h}^+}`$ are the quasi-Fermi levels, and their standard levels are the band edges.
  Since $`V = -E/e`$ for electrons, the conduction band sits *below* the valence band in volts.
- **Small-signal response has the same rails.** Jamnik and Maier's exact equivalent circuit for
  transport has a rail for each species' $`\bar\mu_i/(z_i F)`$, with resistors along it for
  transport and chemical capacitances from it to a $`\phi`$ rail for storage (J. Jamnik and J. Maier,
  [Phys. Chem. Chem. Phys. 3, 1668 (2001)](https://doi.org/10.1039/b100180i)). The
  [impedance demo](https://marklundeberg.com/driftlet/demos/impedance.html) draws the voltages on those rails.

Silver nitrate between two silver electrodes shows the first three in one picture:

```js figure=silver-cell
import { compile } from 'driftlet';
import { ohmic, half, aqueous, metal } from 'driftlet/kit';
import { bandDiagram } from 'driftlet/plot';

// 10 mM AgNO₃ between silver electrodes 20 µm apart, the right one at +0.2 V.
const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }); // μ of the element: 0 on table conventions
const face = {
  // a Stern layer, its zero charge assumed at silver's rest potential in the 10 mM solution
  capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { ...silver, at: { 'Ag+': 10 } } } },
  diffuse: { epsr: 78.3 }, // the solution is strictly neutral (epsr 0): its double layers analytic
  reactions: [{ ...silver, k0: 1e-2, alpha: 0.5 }], // made slow, so that the steps at the faces show (silver's own is 2.5)
};
const dev = compile({
  T: 298.15,
  library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')],
  regions: [
    { name: 'left', material: 'Ag', length: 2e-6 },
    { name: 'cell', material: 'water', length: 20e-6, c0: { 'Ag+': 10, 'NO3-': 10 } },
    { name: 'right', material: 'Ag', length: 2e-6 },
  ],
  interfaces: { 'left|cell': face, 'cell|right': face },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.2 }) },
  grid: { hmin: 10e-9, hmax: 0.5e-6 },
});
const r = dev.solve();
const svg = bandDiagram(r); // the figure below
const ag = r.V['Ag+'], no3 = r.V['NO3-'], std = r.Vstd['Ag+'];
const a = ag.findIndex(Number.isFinite), b = ag.findLastIndex(Number.isFinite); // the solution's two ends
const mV = (v) => (1000 * v).toFixed(1);
console.log(`end to end, NO₃⁻ ${mV(Math.abs(no3[b] - no3[a]))} mV, Ag⁺ ${mV(ag[b] - ag[a])} mV, its standard level ${mV(std[b] - std[a])} mV`); // => 0.0, 92.3, 46.1
console.log(`steps: ${mV(ag[a] - r.terminals.left.V)} mV at the left face, ${mV(r.terminals.right.V - ag[b])} mV at the right`); // => 42.7, 65.0
console.log(`V − V° of Ag⁺: ${mV(ag[a] - std[a])} mV at the left, ${mV(ag[b] - std[b])} mV at the right`); // => -150.6, -104.5
const psi = [r.interfaces['left|cell'].diffuse.right.psi, r.interfaces['cell|right'].diffuse.left.psi];
console.log(`diffuse layers: ${mV(psi[0])} mV at the left, ${mV(psi[1])} mV at the right`); // => -44.4, 30.5
```

![Species voltages in a silver nitrate cell under 0.2 V. The silver electrodes' Fermi levels are flat lines at 0 V on the left and 0.2 V on the right. Between them the Ag⁺ line rises 92 mV from left to right, meeting each electrode with a step. The NO₃⁻ line is flat. The two thin standard-level lines rise together by 46 mV.](figures/silver-cell.svg)

- **Nitrate's line is flat.** The electrodes block NO₃⁻, so in a steady state it carries no
  current. A field pushes it one way and its own concentration gradient the other, and the flat
  line says they cancel, without either being worked out.
- **Silver ion's line falls 92 mV from right to left**, and Ag⁺ moves down it, carrying all the
  current: silver dissolves at the right electrode and plates at the left.
- **At each face, Ag⁺'s line meets the silver's Fermi level with a step.** The silver couple's
  level is $`V_{\mathrm{Ag}^+}`$ itself, so the steps are the two overpotentials: 65 mV at the
  right, where the metal sits above (silver dissolves), and 43 mV at the left, where it sits
  below (silver plates). The applied 0.2 V is the three added: 43 + 92 + 65.
  (Silver's own kinetics are some 250 times faster: both steps would be under 2 mV.)
- **The thin lines rise together**, 46 mV: each is $`\phi`$ plus a constant, so they're one curve
  drawn twice. Each thick line's distance from its thin one is its concentration term, the
  same size for both ions and opposite in sign: 151 mV at the left face and 105 mV at the right.

The left step is the smaller although the solution at that face is depleted of Ag⁺, for the
reason the iron electrode's step was large: the left face, driven below its zero charge, gathers
Ag⁺ at its reaction plane (its diffuse layer at −44 mV), and the right one, above its zero charge,
pushes Ag⁺ away (+31 mV).

Different species' levels sit volts apart, because their $`\mu^\circ`$ differ by hundreds of
kJ/mol. The gap between two species' lines carries a constant fixed by convention (below), so
moving one species' lines up or down loses nothing. `traces()` does this with `shifts`, and marks
the shifted lines ⌇.

## What's left out, and why

### φ

The electrostatic potential $`\phi`$ isn't drawn by default, though it's in the same volts. Inside a
material, $`\phi`$ is a bookkeeping convention: each material's standard potentials fix where its
$`\phi`$ sits, and any consistent choice gives the same physics (see [conventions](conventions.md)).
Its steps between materials can't be measured, and inside a metal it has no measurable meaning at
all. And while the electron diagram is in volts, every line on it should be an electronically
meaningful level; $`-e\phi`$ isn't the energy of any electron.

What $`\phi`$ would show is drawn anyway, more usefully. The standard levels
$`V^\circ_i = \phi + \mu^\circ_i/(z_i F)`$ of a material move together with its $`\phi`$, so their
bending ladder carries the same variation in space within each material. Unlike $`\phi`$, the ladder
means something across materials too: its offsets at a face are band offsets and the like, which
belong to the interface and can be measured.

There are two places where $`\phi`$ is the right line to draw:

- **In an insulator** with no mobile charged species, there are no species levels to draw. Band
  edges can stand in, unpopulated and with no Fermi level, but when the point is that nothing
  mobile lives there, the plain sloped $`\phi`$ line says it best: its slope is the field. It's also
  harmless to the reader, since there's no interfacial step in $`\phi`$ in view to mistake for
  something measurable, just a lone line connected to nothing else. The
  [MOS demo](https://marklundeberg.com/driftlet/demos/mos.html) draws $`\phi`$ across its oxide this way. It draws $`\phi`$ in its
  silicon too, deliberately anchored at an arbitrary offset from the band edges and stepping at
  the oxide's face, to show the band edges riding on it while its position is a convention.
- **In vacuum**, $`-e\phi`$ is exactly what it claims to be: the energy of an electron at rest there.

`traces(r, { phi: true })` draws $`\phi`$ everywhere it's defined, and `phi: ['SiO2']` only in the
regions named. Besides the MOS demo, the demos draw it only as the SHE's standard level in water,
which is what it equals with the library's data.

### A reference

Nor is anything drawn against a reference: not $`E(x)`$ vs SHE, not energies from the vacuum. The
diagrams are reference-free. The simulation grounds one terminal at 0 V because it has to put the
zero somewhere, but nothing depends on where: shift the whole diagram up or down and the physics
is unchanged. So pick your own reference. Every vertical gap on the electron diagram is
physical, so choose a level at a point (the SHE's standard level in the stirred bulk, a reference
electrode's Fermi level, a band edge deep in a contact) and read everything else against it.

That's also why "vs SHE" and "from the vacuum" need a place. The SHE's standard level and the
vacuum level both vary in space wherever there's current or charge: the SHE's slopes with the
ohmic drop in a solution, and the vacuum level follows the electrostatics. Plotting $`E(x)`$
against the local SHE level would subtract a sloping line from every other line, mixing changes
in the reference into changes in the thing measured.

On the species diagram there's one technicality. A gap $`V_i - V_j`$ between two species at a point
is free of $`\phi`$ (it cancels), so its changes in space and time are physical. Its absolute value
carries one constant for that pair, though, fixed once by the chemical convention for the
elements' zeros ($`\mu = 0`$ for each element in its standard state, as in every table). For
instance, $`V_{\mathrm{Ag}^+} - V_{\mathrm{e}^-} = \mu_{\mathrm{Ag}}/F`$ at equilibrium, which is
zero only because the convention says so. Electron levels carry no such constant, which is why
the redox levels are drawn as electron levels: the conventions cancel out of
$`V_{\mathrm{e}^-}(\mathrm{Ag}^+/\mathrm{Ag}) = V_{\mathrm{Ag}^+} - \mu_{\mathrm{Ag}}/F`$.

### Dots, and what their traffic assumes

`particles(r)` ([kit](pages.md#particles)) draws a result as dots. The result fixes the net flux
everywhere; the traffic each way behind it takes a model. Inside a region that's diffusion's. At a
link with a rate it's that each particle crosses on its own, which fixes both fluxes from the net:
they stand as $`e^{A/RT}`$, $`A`$ the drop in $`\bar\mu`$ across the link (Ussing's ratio). A
permeability and a surface velocity already say that. A conductance (Hodgkin and Huxley's, say)
gives only the net, so its traffic, $`GRT/(z^2F^2)`$ each way at equilibrium, is the assumption's.
In a real K⁺ channel the ions go through in file, and the ratio is steeper, to about the power 2.5
in squid axon (A. L. Hodgkin and R. D. Keynes, J. Physiol. 128, 61 (1955)).

These diagrams are developed at length, from what a voltmeter measures through semiconductors,
electrolytes and electrochemical cells, in
[Electrochemical species band diagrams](https://marklundeberg.com/esbd/).
