# Conventions

Conventions are where users of any drift–diffusion code go wrong, so here they all are in one
place. driftlet's are chosen to be thermodynamically honest, and some of them are deliberately
stricter than you may be used to. The definition's keys are in the [device reference](device.md);
this page is what they mean.

## Principles

1. **Every control and every measurable is an electrochemical potential** $`\bar\mu`$, or a
   difference of them. A bias voltage sets a difference in $`\bar\mu`$ of electrons between
   terminals, $`V = -\Delta\bar\mu_{\mathrm{e}^-}/F`$. A gate sets its metal's $`\bar\mu_{\mathrm{e}^-}`$.
   Nothing you set is an electrostatic potential.
2. **$`\phi`$ is bookkeeping.** Any consistent $`\phi`$ gives identical physics. Each material's standard
   chemical potentials fix where its $`\phi`$ sits relative to its own levels, so $`\phi`$ jumps at
   every interface between different materials, by that interface's dipole. How big a dipole is
   depends on how each material was anchored, which is why it's arbitrary, correctly so. If you
   do have true mean inner potentials, you may anchor to them, but nothing requires it.
   Extrathermodynamic conventions are one way people settle a "real" $`\phi`$ per material. TATB,
   for instance, fixes single-ion transfer energies between solvents by assuming
   $`\Delta G_{\mathrm{tr}}(\mathrm{Ph_4As}^+) = \Delta G_{\mathrm{tr}}(\mathrm{Ph_4B}^-)`$. That's a
   statement about bulk single-ion energies, i.e. about how each solvent's $`\mu^\circ`$ are
   anchored. It says nothing about the dipole at an actual interface, which stays a separate
   input.
3. **Bulk standard potentials only mean something in neutral combinations**
   ($`\mu^\circ_{\mathrm{e}^-} + \mu^\circ_{\mathrm{h}^+}`$,
   $`\mu^\circ_{\mathrm{Na}^+} + \mu^\circ_{\mathrm{Cl}^-}`$,
   $`\mu^\circ_{\mathrm{Li}^+} + \mu^\circ_{\mathrm{e}^-}`$). How charged levels line up across a
   boundary between different materials is a property of that interface, and you must give it.
   There's no Anderson rule, no Schottky–Mott rule, and no implied common vacuum level: a face
   between two materials without one is refused (`DefinitionError: interfaces["a|b"]: an
   interface between different materials needs an alignment … there is no default`). Each
   interface's alignment is independent, even when the same pair of materials meets twice
   (e.g. with different adsorbates). When vacuum-level estimates are all you have, helpers in
   `driftlet/kit` turn anchors and offsets into an alignment (see the
   [alignment guide](alignment.md)). A [graded region](definition.md#graded-regions) is the same
   thing spread out. Physically, $`\phi`$'s freedom there is a whole function, absorbed by a
   built-in displacement as a face's dipole absorbs a step; driftlet takes that displacement
   only at faces, so within a region its freedom is a constant, and how a grading splits
   between the charged species (beyond their neutral combinations) is the alignment along it:
   an input, just the same.
4. **A work function belongs to a surface, not a material.**

Principle 2, run: move every $`\mu^\circ_i`$ of a material by $`z_i F s`$ and only its $`\phi`$
moves, by $`-s`$. The currents, the levels and the concentrations stay where they were.

```js
import { compile, units, FARADAY } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const forward = (si) => compile({
  T: 300,
  library: [si],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
}).solve({ V: { right: 0.5 } });

const s = 0.3, moved = semiconductor('Si'), band = moved.materials.Si.species;
band['e-'].mu0 += -1 * FARADAY * s; // z = −1
band['h+'].mu0 += +1 * FARADAY * s; // z = +1
const a = forward(semiconductor('Si')), b = forward(moved);
const apart = (u, v) => Math.max(...u.map((x, k) => Math.abs(x - v[k])));
console.log(a.terminals.right.current.toFixed(4), b.terminals.right.current.toFixed(4)); // => 2206.8215, 2206.8215
console.log((a.phi[0] - b.phi[0]).toFixed(4), apart(a.V['e-'], b.V['e-']) < 1e-12); // => 0.3000, true
```

## Electrochemical potential and its views

For species *i* with charge number $`z_i`$, in a material where its standard chemical potential
is $`\mu^\circ_i`$, the electrochemical potential splits as

```math
\bar\mu_i = \mu^\circ_i + z_i F \phi + RT \zeta_i
```

The reduced chemical potential $`\zeta_i`$ is what a material's **statistics** turn into a
concentration, $`c_i = c_i(\zeta)`$. The default is ideal (dilute) statistics,

```math
c_i = c_{\mathrm{ref},i} \cdot e^{\zeta_i}, \quad\text{i.e.}\quad \bar\mu_i = \mu^\circ_i + z_i F \phi + RT \ln(c_i / c_{\mathrm{ref},i})
```

with $`c_{\mathrm{ref},i}`$ the reference concentration that $`\mu^\circ_i`$ refers to. Non-ideal
statistics (degenerate carriers, crowding, activity coefficients) are chosen per material; see
[statistics](statistics.md). They reduce to the ideal form in the dilute limit (all of a model's
species dilute together), so $`\mu^\circ`$ and $`c_{\mathrm{ref}}`$ mean the same thing in every
model: the dilute (Henry's-law) reference.

The API speaks $`\bar\mu`$ in J/mol (`r.mu`; `units.eV` converts per-particle energies). Two
voltage views are provided for charged species (what they show, and why they're drawn, is in
[reading level diagrams](visualization.md)):

- the **species voltage** $`V_i = \bar\mu_i / (z_i F)`$ (`r.V`), which is what a voltmeter reads
  for electrons, and the analogous quantity a reversible electrode reads for an ion;
- the **standard level** $`V^\circ_i = \phi + \mu^\circ_i / (z_i F)`$ (`r.Vstd`), which plays the
  part of a band edge.

Plotted as voltages, a semiconductor's conduction-band level $`V^\circ_{\mathrm{e}^-}`$ sits
*below* its valence-band level $`V^\circ_{\mathrm{h}^+}`$. That's expected, since $`V = -E/e`$ for
electrons.

Electrons and holes are ordinary species: $`z = \mp 1`$, $`c_{\mathrm{ref}}`$ = effective density of
states, and $`\mu^\circ`$ = the band edges as molar energies (conduction band for e⁻, minus the
valence band for h⁺). With Fermi–Dirac statistics the same parameters give
$`c = N_c \mathcal{F}_{1/2}(\zeta)`$.

## Transport

Each species moves down its own electrochemical potential:

```math
\begin{aligned}
N_i &= -(D_i c_i / RT) \nabla\bar\mu_i && \quad\text{(particle flux, mol/(m}^2\cdot\text{s))} \\
J_i &= z_i F N_i = -\sigma_i \nabla V_i, \qquad \sigma_i = z_i^2 F^2 D_i c_i / RT
\end{aligned}
```

Drift and diffusion are one law, and the Einstein relation is automatic. $`D`$ is the coefficient
of $`c\nabla\bar\mu/RT`$, i.e. $`RT`$ times the mobility per mole, and it's the same parameter
whatever the statistics. For ideal statistics it's the ordinary diffusivity. With non-ideal
statistics the measured chemical diffusivity is $`D`$ times the thermodynamic factor,
$`\partial \ln a/\partial \ln c`$: the generalised Einstein relation, as for degenerate electrons.

Two optional transport terms describe a moving fluid, a region's `velocity` and `mixing`. 2.0
builds both under ideal statistics; in a material with a statistics model they are refused for
now (`DefinitionError: regions[0]: a flow or eddy mixing in 'water', under a statistics model, is
planned`).

- **Advection** by an imposed velocity $`v`$ adds $`v \cdot c_i`$ to every mobile species' flux.
- **Eddy mixing** adds $`-(D_{\mathrm{mix}}/RT) P \nabla\bar\mu`$, with
  $`P = K - K z z^\mathsf{T} K / (z^\mathsf{T} K z)`$ over the mobile species, and
  $`K = \partial c/\partial\zeta`$, which is $`\mathrm{diag}(c)`$ under ideal statistics.
  - It's an Onsager term: symmetric, positive semi-definite, and zero at equilibrium (flat
    $`\bar\mu`$), so double layers at rest are untouched.
  - The projection removes any current ($`z^\mathsf{T} P = 0`$). Eddies move neutral fluid, so
    they mix salt and stir concentration gradients but conduct nothing.
  - Where $`\mu^\circ`$ and $`c_{\mathrm{ref}}`$ are uniform, $`K\nabla\zeta = \nabla c`$, so it's
    $`-D_{\mathrm{mix}} [\nabla c - K z\, (z^\mathsf{T}\nabla c)/(z^\mathsf{T} K z)]`$, which is
    $`-D_{\mathrm{mix}} \nabla c`$ for every species in a neutral solution whose fixed charge is
    uniform ($`\sum_i z_i \nabla c_i = 0`$): eddies carry parcels of fluid, so they mix
    concentration, not activity. (Molecular diffusion differs on purpose: a molecule's own random
    walk is driven by the thermodynamic force, so its mobility is $`D c`$, above.) Where the fixed
    charge is graded, the ions' $`-D_{\mathrm{mix}} \nabla c`$ would carry a current, and the
    projection takes it out. For a neutral species it's $`-D_{\mathrm{mix}} \nabla c`$ wherever its
    $`\mu^\circ`$ and $`c_{\mathrm{ref}}`$ are uniform. For a binary salt it adds $`D_{\mathrm{mix}}`$
    to the salt's ambipolar diffusivity and leaves diffusion potentials unchanged
    (test/flow.test.js holds both).
  - In a region that grades $`\mu^\circ`$ or $`c_{\mathrm{ref}}`$ that identity breaks, and the law
    stays the one in $`\nabla\bar\mu`$ above: a uniform $`c`$ across the grade is still mixed down
    its level, $`-(D_{\mathrm{mix}}/RT)\, c\nabla\bar\mu`$. A sealed neutral species on a grade of
    $`2RT`$ in $`\mu^\circ`$ settles at $`c`$ in the ratio $`e^2`$ end to end, with or without mixing.

## Materials, regions, interfaces

A **material** holds bulk properties ($`\varepsilon`$, and $`D`$, $`\mu^\circ`$, $`c_{\mathrm{ref}}`$ per
species). A **region** is a material plus a length, fixed charge and starting composition. Every
**interface** between different materials takes exactly one alignment (see principle 3, and
[interfaces](faces.md#interfaces) for its two spellings, `dipole` and `step`), unless its law is
`'uncharged'`, where an alignment would have no effect and is refused. The electrostatic laws:

- `phi: 'pinned'` (the default): $`\phi`$ jumps by exactly the alignment, and the double layers on
  either side are resolved by the grid.
- `phi: 'uncharged'`: the macroscopic idealisation. No charge sits at the face, and $`\phi`$
  jumps by whatever local neutrality on each side requires (a Donnan or Galvani step). It's the
  default between two strictly neutral ($`\varepsilon = 0`$) materials.
- `capacitance: { C }`: a Helmholtz layer of capacitance $`C`$, charged by any departure of the
  jump from the alignment, $`D = -C\,(\Delta\phi - \mathtt{dipole})`$. A strictly neutral side
  holds its share of the charge in an analytic diffuse layer, `diffuse: { epsr }`.

A **conductor** (a metal, or a fast ion conductor) is a material of its own kind: its one level
is its carrier's (a metal's Fermi level), it has no $`\phi`$ (`r.phi` reads `NaN` there), and a
face beside it is either a double layer, a capacitor that ties the other side's $`\phi`$ to that level,
`capacitance: { C, zeroCharge }`, its `zeroCharge` the alignment, or uncharged, `phi: 'uncharged'`,
its $`C \to 0`$ limit: no charge, $`D = 0`$, and $`V_F - \phi`$ free, the face's reactions its only law
(see the [device reference](faces.md#faces-next-to-a-conductor)); neither is a default. Nothing
crosses a metal's face but by a reaction. 2.0 doesn't build a face between two conductors, or a
conductor's carrier crossing into the next region (each refused by name): a metal against a
semiconductor is a [contact](terminals.md#contacts). A metal region beside a semiconductor blocks its
electrons at the face, and that is written, `species: { 'e-': 'blocked' }` (a gate, an insulator's
capacitance); left out, it is refused, naming the contact.

A face between a strictly neutral ($`\varepsilon = 0`$) material and one with $`\varepsilon > 0`$,
such as a strictly neutral electrolyte against a semiconductor, can't be pinned: the neutral side
has no field to put its countercharge in a layer, and a pinned face holds none on its plane (2.0
refuses it, naming the choices). It's `capacitance: { C }` with `diffuse: { epsr }` on the neutral
side, whose alignment then plays the role of a potential of zero charge or a work function; or
`'uncharged'`, a Donnan face with no charge at all.

## Contacts and terminals

A contact is an interface with an **outside phase** whose levels are known, like one more region
with a fully known node. The outside phase's charged levels form a rigid ladder,
$`V_i = V + \mathtt{offset}_i`$, which the external circuit slides by the **terminal voltage** $`V`$
(the voltage of a named terminal species). The laws joining it to the device are those of internal
faces, with the outside phase as the other side: for species `'equilibrium'`, `'blocked'`,
`conductance`, `exchange` and `velocity`; for $`\phi`$, `'bulk'`, `'uncharged'`, `pinned` and
`capacitance` (the [device reference](terminals.md#contacts) has each). Contacts carry no reactions:
an electrode is a conductor region with reactions at its face, behind a contact that holds its
electrons.

- **Species in equilibrium** with the outside phase sit at $`V_i = V + \mathtt{offset}_i`$. The
  offset belongs to the outside phase: it's the chemical potential, per charge, of whatever
  neutral combination the species forms with the terminal species there. It's 0 for the
  terminal species itself. For an ion at a reversible electrode,
  $`\mathrm{M}^{n+} + n\,\mathrm{e}^- \rightleftharpoons \mathrm{M(s)}`$ gives
  $`\mu_{\mathrm{M}}/(nF)`$, which is 0 on the usual table convention: $`E^\circ`$ is carried by the
  ion's $`\mu^\circ`$ in the solution, not by the offset. It's never defaulted for any other
  species. Neutral species are fixed by an absolute $`\bar\mu`$.
- **Ohmic contacts** to a semiconductor are just $`V_{\mathrm{e}^-}`$ and/or $`V_{\mathrm{h}^+}`$ in
  equilibrium with the metal, `ohmic({ carriers, V })`:
  - both, at the same metal (the default), gives $`V_{\mathrm{h}^+} = V_{\mathrm{e}^-}`$, an
    infinite-recombination contact ($`n \cdot p = n_i^2`$ there, at any bias);
  - one alone gives a selective contact, which needs a plate rather than `'bulk'` (below).
- **Baths** are a shorthand, `bath(c, { reference, V })`. From a neutral composition, driftlet
  holds every species at the level that composition implies, and the terminal's V is what the
  `reference` reads: a species of the bath (the ion an electrode reversible to it senses, e.g.
  Cl⁻), a kit electrode, or `'phi'` where that's exact. A reference electrode is one more rung of
  the ladder: an Ag/AgCl wire sits a constant offset from its ion
  ($`-\mu^\circ_{\mathrm{AgCl}}/F`$ = 1.138 V below Cl⁻), and `bath(c, { reference: AgAgCl, V })`
  makes V that wire's voltage. A contact bath includes its material's [excess chemical potentials](terminals.md#contacts)
  at the bath composition.
- **Gates and Stern layers** are a capacitor to a conductor at the terminal voltage,
  `capacitance: { C, zeroCharge }`. Its `zeroCharge` is the value of $`V - \phi_{\mathrm{edge}}`$
  at which the plate is uncharged. For an electrode in a solution with table $`\mu^\circ`$ (where
  $`V - \phi`$ reads against SHE) that's the potential of zero charge; for a gate it sets the
  flat-band voltage, $`V_{\mathrm{FB}} = \mathtt{zeroCharge} + \phi_{\mathrm{bulk}}`$, with
  $`\phi_{\mathrm{bulk}}`$ in the semiconductor's own anchoring (−0.976 V in p-type silicon at
  1e17 cm⁻³ at 300 K, with the library's $`\mu^\circ_{\mathrm{e}^-} = 0`$: the example below). Like
  every alignment, it's a property of that interface.
- **`pinned`**, `phi: { type: 'pinned', zeroCharge }`, is the $`C \to \infty`$ limit (a Schottky
  barrier, an ideally blocking electrode), $`\phi_{\mathrm{edge}} = V - \mathtt{zeroCharge}`$: what
  a "fixed $`\phi`$" boundary honestly means. `zeroCharge: 'neutral'` puts the plate at the
  alignment where the end is neutral at equilibrium, computed once at compile.
- **`'bulk'`** says the end node is plain bulk (locally neutral, no double layer), while
  **`'uncharged'`** says no displacement passes the contact ($`D = 0`$), as for internal faces.
  Beside $`\varepsilon > 0`$, `'bulk'` stands in for the end's Gauss law, which is passive only while
  every charged species there is held in equilibrium; where one is blocked or passed at a rate
  (a selective contact's other carrier, a surface velocity, an electrode's spectator ion) 2.0
  refuses it and names the plate to give instead.
- **Electrode reactions** take their electrons from the conductor region at its Fermi level,
  which the contact behind it holds at $`\bar\mu_{\mathrm{e}^-} = -F \cdot V`$
  (`ohmic({ carriers: ['e-'], V })`).

A gate's `zeroCharge`, run: at $`V = \mathtt{zeroCharge} + \phi_{\mathrm{bulk}}`$ the plate holds
no charge, whatever `zeroCharge` is.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const zeroCharge = 0.3; // V − φ at the edge where this gate holds no charge: the interface's own
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [{ name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e17) }],
  contacts: {
    left: { V: 0, capacitance: { C: 3.45e-3, zeroCharge } }, // 10 nm of SiO₂, F/m²
    right: ohmic({ V: 0 }),
  },
  grid: { hmin: units.nm(0.5), hmax: units.nm(20) },
});
const phiBulk = dev.solve().phi.at(-1); // set by the bulk's composition, in silicon's anchoring
const flat = dev.solve({ V: { left: zeroCharge + phiBulk } });
console.log(phiBulk.toFixed(3), Math.abs(flat.terminals.left.charge) < 1e-12); // => -0.976, true
```

The electronic level of a standard hydrogen electrode in a solution is
$`V^\circ_{\mathrm{e}^-}(\mathrm{SHE}) = \phi + (\mu^\circ_{\mathrm{H}^+} - \tfrac{1}{2}\mu^\circ_{\mathrm{H_2}})/F`$.
The usual tables set $`\mu^\circ_{\mathrm{H}^+} = 0`$ (so that $`E^\circ(\mathrm{SHE}) = 0`$) and
$`\mu^\circ_{\mathrm{H_2}} = 0`$ for the element in its standard state, and then
$`V^\circ_{\mathrm{e}^-}(\mathrm{SHE}) = \phi`$ (the kit's `level(r, SHE, { standard: true })` reads
$`\phi`$ exactly). So with ion $`\mu^\circ`$ from such tables, $`V - \phi`$ in a solution is a potential
against SHE, and a metal's numeric `zeroCharge` ($`V - \phi`$ at zero charge, a pzc) reads directly
on the SHE scale. A measured pzc can also be given against a named couple,
`zeroCharge: { E, vs: { equation, fixed, at } }`, which doesn't depend on how the solution's
$`\mu^\circ`$ were anchored ([faces next to a conductor](faces.md#faces-next-to-a-conductor)).

## Terminals and signs

- A terminal's voltage $`V`$ is the shift of its outside phase's ladder, measured as the voltage of
  its terminal species. Every voltage is absolute (no terminal is special), and at least one
  terminal must be held at one: a call that drives every terminal by a current is refused.
- **A terminal's current is into the device** (conduction plus displacement),
  `r.terminals[name].current`, so in steady state they sum to zero. $`V \cdot I`$ is the electrical
  work done through it; an outside phase that exchanges several species also trades chemical free
  energy through its offsets. A forward-biased pn junction with its p side on the right carries a
  positive current into the right terminal and the same negative into the left.
- What belongs to a place in x is **toward +x**: `r.flux`, each segment's flux, and a face's.
- The voltage across the device is `r.terminals.right.V − r.terminals.left.V`. (1.x's `current`,
  the right contact's toward +x, and `terminalVoltage` are gone; reading them throws their 2.0
  form.)
- The [device reference](terminals.md#terminals) has the drives: `V`, `I`, and `V` behind `R`, each a
  control of the call.

## Units

SI throughout: m, mol/m³, J/mol, V, A/m², F/m² (per-area capacitance), C/m³ (fixed charge),
C/m² (sheet charge), S/m² (interface conductance), mol/(m²·s) (surface rate constants),
Ω·m² (a series resistance), s, K. Temperature is uniform, and the definition must give it: `T`
has no default.
