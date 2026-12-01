# Device reference

A device is defined by one plain object (serialisable, so it can be posted to a Web Worker),
passed to `new Device(def)`. Construction validates the definition and throws a `DeviceError`
naming the offending path (`contacts.left.species.Na+.offset: …`). (What depends on how the
device is connected is found where the solve starts, and throws a `SolverError` from the first
`solve()` or `advance()`, naming its path the same way: a species sealed in with no `c0`.) A field that doesn't belong
where it's written (a typo, or a value in the wrong object) is an error too, never ignored. Physically meaningful
choices are never defaulted silently: reference concentrations, standard potentials and
interface alignments must all be given.

Units are SI throughout: m, mol/m³, J/mol, V, A/m², F/m², s. Helpers in `units` convert
common ones (`units.molar`, `units.perCm3`, `units.eV`, `units.nm`, …). Constants are exported
too (`FARADAY`, `GAS_CONSTANT`, `EPS0`, …).

## Top level

| Key | Meaning |
|---|---|
| `T` | temperature, K (default 298.15, 25 °C; the library's semiconductors are for 300 K, so give them `T: 300`) |
| `species` | list of mobile species |
| `materials` | named materials: bulk properties |
| `regions` | the device, left to right: each a material plus length, fixed charge, composition |
| `interfaces` | one entry per face between consecutive regions (optional where defaults apply) |
| `bulkReactions` | homogeneous reactions |
| `contacts` | `{ left, right }` |
| `ports` | internal ports: outside phases exchanging with a window of nodes |
| `grid` | default spacing for every region |
| `geometry` | the cross-section $`A(x)`$: planar (default), spherical or cylindrical shells, or a profile (see [geometry](#geometry)) |

## Species

```js nocheck
species: [
  { name: 'e-', z: -1 },
  { name: 'Na+', z: 1, cRef: 1000 }, // optional default reference concentration, mol/m³
]
```

`z` is any integer up to 1e6 in size, including 0 for neutral species. A species can be absent from some
materials; its outputs are `NaN` there.

## Materials

```js nocheck
materials: {
  water: {
    epsr: 78.3, // relative permittivity; 0 makes the material strictly neutral
    species: {
      'Na+': { D: 1.33e-9, mu0: -261.9e3, cRef: 1000 },
    },
  },
}
```

Per species present: `D` (m²/s, the coefficient in the flux $`N = -(D c/RT)\nabla\bar\mu`$), `mu0`
(standard chemical potential, J/mol) and `cRef` (the concentration that `mu0` refers to; falls back
to the species' `cRef`, and must exist one way or the other). Species not listed are absent.

A material may say what temperature its numbers are for, `T` (K). `semiconductor()` sets it.
The device then warns, in its solutions' `warnings`, if that isn't its own `T` (to 0.01 K), since
the material's gap, densities of states and D are then another temperature's. A material without
`T` is taken as written. `mu0T` (K) says its μ° are for another temperature than the rest of its
data (`aqueous(names, { T })` sets it to 298.15): the device then warns only where a reaction's
net μ°, or a face passing a species to another material, reads them.

In a material, only *neutral combinations* of standard potentials mean anything physically.
Shifting every `mu0` by $`z_i F s`$ just moves the material's $`\phi`$, its bookkeeping anchor. See
[conventions](conventions.md).

`epsr: 0` makes a material **strictly neutral**: Poisson is replaced by local neutrality, and $`\phi`$
there is only a bookkeeping multiplier. Use it for macroscopic systems whose double layers you
don't want to resolve, such as electrolytes and mixed conductors. (Metals have their own kind of
material, below.)

**Conductors** (metals, and fast ion conductors) are their own kind of material:

```js nocheck
materials: { Au: { conductor: { species: 'e-', conductivity: 4.1e7 } } } // S/m
```

A conductor has one mobile carrier, and its only unknown is that carrier's $`\bar\mu`$: for a metal,
the Fermi level. There's no $`\varepsilon`$, no `mu0` or `cRef`, and $`\phi`$ is undefined inside. Its
bulk is neutral and incompressible, conduction is ohmic ($`J = -\sigma\nabla V`$), and any charge it
holds sits as a sheet at a charged face. Since nothing is stored inside, the carrier's level is
exactly linear across a conductor region, so the region is a single grid cell, whatever its length.
Conductor regions take no `fixedCharge`, `c0`, `grid`, `velocity` or `mixing`. A port on a conductor
attaches to all of it (see [ports](#internal-ports)). See
[Faces next to a conductor](#faces-next-to-a-conductor).

`statistics` (optional) lists non-ideal statistics models, each covering named species:
Fermi–Dirac, lattice gas (crowding), Redlich–Kister, Debye–Hückel, insertion hosts (OCV
curves) and custom functions. Species not listed are ideal. See [statistics](statistics.md).

```js nocheck
statistics: [{ type: 'lattice', species: ['Na+', 'Cl-'], cMax: 5000 }]
```

## Regions

```js nocheck
regions: [
  { name: 'n', material: 'Si', length: 2e-6, fixedCharge: 16.6 * FARADAY }, // C/m³
  { material: 'water', length: 1e-6, c0: { 'Na+': 10, 'Cl-': 10 } },
]
```

- `name`: optional, a string: a port can name its region by it, and `set()` carries a region's state by it.
- `fixedCharge`: immobile charge density (doping, ionomer), C/m³. Default 0. Or a profile
  `{ x: [...], values: [...] }` against the device's x, piecewise linear (graded doping), read
  at each node; the grid's resolution of it is checked as a starting profile's is. Each node's box
  takes its node's value, so a linear stretch's total is exact, and a step between two nodes too,
  but a step at a node puts that node's side on the whole box: the total is off by half the jump
  times the box (put an abrupt junction between nodes, or refine at it, where its charge matters). A `'bulk'`
  contact holds its end neutral with the fixed charge there counted. In an insertion host it's
  balanced by background electronic carriers, and must be a number.
- `c0`: initial concentrations, mol/m³: the starting state of each species given. Species
  connected to a contact don't need it (without it, they start from that contact's level: the
  left contact's if the species reaches it, else the right's, else a port's; but the right's
  first where only the right contact is `'bulk'`, its end plain bulk at its levels where a
  pinned or gated end is a barrier or a double layer). Any
  other species (blocked everywhere, or only made and consumed by
  reactions) does: its `c0` fixes the amount it conserves. Concentrations are positive ($`\bar\mu`$ is
  logarithmic in them); to have none of a species in a region, leave it out of that region's
  material. In a strictly neutral region, $`\sum z \cdot c_0`$ must be zero, but under a held
  port's capacitance (a capacitance through a window, below), whose charge balances it there:
  $`\phi`$ starts where $`\rho + a\sigma = 0`$, as the solve has it.
  Where two strictly neutral regions meet at a face that holds ions in equilibrium and their
  `c0` leaves it out of equilibrium (a different fixed charge or immobile ion on each side), the
  two nodes at the face start a transient in it, as the face reaches it at $`t = 0^+`$: the ions
  it passes shared between them so their $`\bar\mu`$ is equal across it and each side neutral,
  each one's amount over the two nodes kept, everything else as `c0` has it. And at $`t = 0^+`$
  the capacitors are uncharged: a box a port's or a capacitive contact's capacitance holds charge
  in keeps its `c0`, its $`\phi`$ where that leaves it neutral (a floating one's voltage following),
  so a sealed cell between plates at 0 and 1 V starts with $`\phi`$ at each plate's own; a box
  beside a capacitive face with a sheet charge holds that sheet's counter-charge, by its levels,
  each closed amount kept. (The first time step from a cold start does this; a steady solve starts
  from `c0` as given, which it reaches better from.)
  An entry can instead be a profile, `{ x: [...], values: [...] }`, against the device's x (m, not
  the region's own), piecewise linear between its points and constant beyond its ends, so a
  transient can start from a state it didn't simulate reaching: a packet already injected, a
  gradient laid down. Skip `solve()`, which goes straight to the steady state, and `advance()`
  from it. Species without a `c0` start from their contact's level, and $`\phi`$ is chosen node
  by node for local neutrality, so a mobile counter-ion follows the profile (electrons follow an
  injected hole packet); what the cold start leaves unbalanced settles within the first steps.
  That fill-in is right in a quasi-neutral bulk (it's what dielectric relaxation would do), not
  where the rest state carries charge: a packet laid into a junction starts with the junction
  itself unformed. The grid isn't refined to fit a profile: where it's steeper than the cells
  under it, the start is the profile sampled at the nodes, something else, and every solution
  warns of it with the cells that would resolve it (grade toward it, or put a region boundary
  there).
  For a spectator, the amount it conserves is the start's: the profile at each node times the
  node's box. That's the profile's integral where it's linear across each box in a planar device,
  and off by the cells' second order elsewhere: a sphere's 1 → 2 ramp on 8 cells holds 1.1e-3 more of it,
  on 64 cells 1.7e-5 (the start is sampled at the nodes, not averaged over their boxes, so that a
  c0 profile balancing a fixedCharge profile, which the solver reads at the nodes, starts neutral
  node by node). Where nothing else sets
  $`\phi`$ at the start, a region beside an electrode starts with the electrode's first reaction at
  equilibrium (the electrode at its open-circuit level); otherwise $`\phi`$ carries over from the
  left.
- `velocity`: imposed flow toward +x, m/s (default 0). It carries every mobile species
  ($`D > 0`$) along with the fluid. It's uniform within the region: in strict 1D, incompressible
  flow is the same everywhere. A step in velocity at a face means solvent enters or leaves
  there sideways *without* its solutes, which still cross the face by flux continuity: an ideal
  ultrafiltration membrane, where solutes pile up (concentration polarisation). It isn't a
  sideways inflow or outflow of solution.
- `mixing`: eddy (turbulent) mixing diffusivity $`D_{\mathrm{mix}}`$, m²/s (default 0). It mixes
  composition without carrying current, and does nothing at equilibrium (see
  [conventions](conventions.md#transport)). A strongly mixed region is the local stand-in for a
  well-stirred bath.
- `grid`: per-region override of the grid options (below).
- `grade`: a graded region, whose species' standard chemical potential, reference
  concentration and diffusion coefficient, and whose permittivity, vary within it:
  `{ 'e-': { mu0, cRef, D }, …, epsr }`, each a profile `{ x, values }` against the device's x
  (J/mol, mol/m³, m²/s, and $`\varepsilon_r`$; piecewise linear, constant beyond its ends), in
  place of the material's values. See [graded regions](#graded-regions).

### Graded regions

A graded band gap (an alloy whose composition changes across a layer), a density of states that
changes with it, or an ion's solvation changing across a mixed solvent: one region whose
species' $`\mu^\circ`$, $`c_{\mathrm{ref}}`$ and $`D`$, and whose $`\varepsilon_r`$, vary in x,
rather than a stack of layers.

```js
import { Device, units } from 'driftlet';
import { build, layer, ohmic, semiconductor } from 'driftlet/kit';

// A p layer whose gap widens by 0.28 eV across it: μ° raised 0.16 eV for e⁻ (E_c = μ°_e⁻ − Fφ,
// per mole) and 0.12 eV for h⁺ (E_v = −(μ°_h⁺ + Fφ)).
const si = semiconductor('Si'), mu0e = si.materials.Si.species['e-'].mu0, mu0h = si.materials.Si.species['h+'].mu0;
const L = units.um(2);
const def = build({
  T: 300,
  library: [si],
  stack: [
    ohmic(0),
    layer('Si', L, {
      acceptors: units.perCm3(1e17),
      grade: {
        'e-': { mu0: { x: [0, L], values: [mu0e, mu0e + units.eV(0.16)] } },
        'h+': { mu0: { x: [0, L], values: [mu0h, mu0h + units.eV(0.12)] } },
      },
    }),
    ohmic(0),
  ],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
const sol = new Device(def).solve();
const end = sol.x.length - 1, Ec = (g) => -sol.Vstd['e-'][g], Ev = (g) => -sol.Vstd['h+'][g]; // eV
// The holes, the majority, keep E_v flat (p = N_A throughout); the whole widening is E_c's: a
// slope of 0.14 eV/µm that drives the minority electrons toward x = 0 (a quasi-field).
console.log(`E_c rises ${(Ec(end) - Ec(0)).toFixed(4)} eV, E_v ${(Ev(end) - Ev(0)).toFixed(4)} eV`); // => 0.2800, 0.0000
```

- **Where the values are taken**: $`\mu^\circ`$ and $`c_{\mathrm{ref}}`$ at the nodes, and the
  Scharfetter–Gummel flux along each segment drifts down the whole change in
  $`z\hat\phi + \mu^\circ/RT - \ln c_{\mathrm{ref}}`$ across it. So a level $`\bar\mu`$ still
  carries exactly nothing, and a linear $`\mu^\circ`$ gives the exact flux on any grid (under ideal
  statistics; a Fermi–Dirac species' flux is second order, [numerics](numerics.md#fluxes)).
  $`D`$ and $`\varepsilon_r`$ at each segment's midpoint, where its flux and displacement are:
  second order in the cell, held to a series resistance ($`\Delta c / \int dx/D`$) and a series
  capacitance ($`\varepsilon_0 / \int dx/\varepsilon_r`$) in test/graded.test.js. `sol.D` reads
  the profile at the nodes. Grading leaves what a region is alone: a $`D`$ graded where the
  material's is 0, or an $`\varepsilon_r`$ in a strictly neutral one, is refused. (A species
  named `epsr` is still graded by that name; the permittivity then can't be.)
- **What a grading means, and its gauge.** In a graded medium, how a level's slope splits
  between $`\mu^\circ`$ and $`\phi`$ is a convention: $`\phi \to \phi + f(x)`$ with every
  $`\mu^\circ_i \to \mu^\circ_i - z_i F f(x)`$ leaves every $`\bar\mu_i`$, band edge and flux as
  they were, if a built-in displacement $`D_{\mathrm{inhomog}}`$ in
  $`D = -\varepsilon\nabla\phi + D_{\mathrm{inhomog}}`$ takes up $`\varepsilon f'`$ so that $`D`$
  doesn't change (ESBD's [inhomogeneities and electrostatics](https://marklundeberg.com/esbd/inhomog/)).
  driftlet takes $`D_{\mathrm{inhomog}}`$ only at faces, as their dipoles ($`\phi`$ steps, $`D`$
  doesn't); within a region $`D = -\varepsilon\nabla\phi`$, so a grading's $`\mu^\circ`$ are in
  the convention where $`D_{\mathrm{inhomog}} = 0`$ there. In that convention the split
  between the charged species is fixed, and it's an input, as an alignment is at a face: how a
  composition moves each level is yours to give, and nothing is defaulted. (Values from another
  convention, say against a mean inner potential, carry their own $`D_{\mathrm{inhomog}}`$, which
  enters $`D`$ as a built-in static polarization $`P_0(x)`$ would. Either fold it into the
  $`\mu^\circ`$, each $`\mu^\circ_i`$ moving by $`z_i F f`$ where $`\varepsilon f' = D_{\mathrm{inhomog}}`$,
  or keep those $`\mu^\circ`$ and give its bound charge: Poisson's equation sees only
  $`\rho - \nabla\cdot P_0`$, so $`-dP_0/dx`$ as a `fixedCharge` profile, and each jump of
  $`P_0`$ at a face as its `sheetCharge` ($`P_0`$ on the left minus on the right), is the same
  device, $`\phi`$ in that convention. A real polarization, a polar crystal's, goes in the same
  way: GaN's at an AlGaN face is a `sheetCharge`, a graded one a `fixedCharge` profile.) The test suite checks both halves on a graded diode:
  it's the limit of a staircase of thin uniform layers joined with no dipole (second order in
  the layers: 64 agree to 1.3e-4, with $`D`$ graded to 1e-5), and a staircase whose faces carry dipoles, with each layer's $`\mu^\circ`$ shifted to
  match, is the same device (to 1e-9).
- **Faces and contacts read the edge**: an alignment (`step`) beside a graded region is between
  the standard levels at its edge, and a bath at a graded end is the material as it is there. A
  port's bath reads $`\mu^\circ`$ and $`c_{\mathrm{ref}}`$ in its window; where a species' vary across
  the window, a composition outside gives it no one level, so its link must give the level
  itself (`mu`, or an `offset`).
- **Not yet graded**: the $`c_{\mathrm{ref}}`$ of a species under lattice, Debye–Hückel or
  insertion statistics (refused; its $`\mu^\circ`$ and $`D`$ can be, and a Fermi–Dirac species'
  $`c_{\mathrm{ref}}`$ too, both held to a staircase of Fermi–Dirac layers), the $`\mu^\circ`$ of an
  insertion host's ion or carrier under an `ocv` table (refused: the table sets their level
  absolutely, and a staircase of layers with other $`\mu^\circ`$ reads the same table), a built-in
  $`D_{\mathrm{inhomog}}(x)`$ within a region (another convention's polarization is fixed charge:
  above), and kinetics (a reaction's rate constants are the material's). `describe()` reports a region's material values.

## Interfaces

One entry per face, `interfaces[f]` sitting between `regions[f]` and `regions[f + 1]`. All
fields are optional where the defaults apply.

```js nocheck
interfaces: [
  {
    step: { species: 'e-', value: units.eV(0.25) }, // alignment: or { dipole: volts }
    phi: 'pinned', // 'pinned' | 'neutral' | { type: 'capacitive', C }
    sheetCharge: 0, // C/m², on the face's right plate
    diffuse: { epsr: 78.4 }, // a Gouy–Chapman layer below the grid, beside a strictly neutral side
    species: { 'Cl-': 'blocked', 'Li+': { type: 'conductance', G: 50 }, 'Na+': 'blocked' },
    reactions: [{ left: { 'Na+': -1 }, right: { 'Na+': 1 }, k0: 1e-3, alpha: 0.5 }], // Na⁺ crosses only by this
  },
]
```

**Alignment** (exactly one, for a face between *different* materials under a `pinned` or
`capacitive` law):
- `step: { species, value }`: the step in that charged species' standard level across the face,
  right minus left, $`(\mu^\circ_R + zF\phi_R) - (\mu^\circ_L + zF\phi_L)`$, in J/mol. For electrons
  that's the conduction-band offset.
- `dipole`: the $`\phi`$ jump, right minus left, in each material's own anchoring, in volts.
There is no default: omitting it is an error. When vacuum-level estimates are all you have,
`vacuumDipole` from `driftlet/kit` turns them into a `dipole` (see the
[alignment guide](alignment.md)). A face between regions of the same material
defaults to no dipole, even where gradings leave their edges at different levels: that step is
then the alignment, given by the gradings rather than written (a 0.2 eV band step passes
silently), so give the face a `dipole` or `step` where that isn't meant.

**Electrostatic law** `phi`:
- `'pinned'`: $`\phi`$ jumps by the alignment. The default, and exact when the grid resolves the
  double layers on both sides. Not between two $`\varepsilon = 0`$ materials: with no field on either side,
  nothing would determine the face's charge.
- `'neutral'`: no charge at the face and a free jump, set by neutrality on each side (Donnan).
  The alignment drops out and must not be given. This is the default between two $`\varepsilon = 0`$
  materials, and next to an insertion host (where $`\phi`$ is undefined).
- `{ type: 'capacitive', C }`: a Helmholtz layer, $`D = -C \cdot (\Delta\phi - \mathtt{dipole})`$, C
  in F/m². Beside a strictly neutral ($`\varepsilon = 0`$) material, the face's charge is held in
  the cell next to it, which acts as a diffuse layer half that cell wide, $`F^2 \sum_i z_i^2 c_i \, h/2RT`$
  in series with C. So keep that cell coarse rather than fine (a warning says when it costs C more
  than 2%, and how coarse is enough). A face reaction there sees that cell's composition, which
  holding the charge shifts by about $`z\sigma F/(C_{\mathrm{cell}} RT)`$ for an ion of charge $`z`$: a
  Frumkin effect set by the mesh, which doesn't settle as the cell shrinks (an electrode's DC
  resistance in ferri/ferrocyanide went from 56.6 to 47.4 Ω·cm² between 300 nm and 1 nm, the
  real one being 46.4). A warning says past 1%. A gated face's gates read its V, which includes
  that cell's drop, $`\sigma/C_{\mathrm{cell}}`$ on each such side: space-clamped Hodgkin–Huxley under
  0.05 A/m² had its face 0.037 mV short of the terminals' difference at hmin 20 nm and 0.39 mV at
  2 nm, which moved its Hopf current by 4.5%. A warning says past 1% of $`RT/F`$. A diffuse layer (next) puts that charge where it
  belongs, on any grid; a `zeroCharge` near the face's rest potential, so it holds little charge,
  avoids the question.

**Diffuse layer** `diffuse: { epsr }`: on each strictly neutral side of a charged (pinned or
capacitive) face, a Gouy–Chapman layer below the grid, of relative permittivity `epsr` (the bulk's
is 0, so it's given here: 78.4 for water at 25 °C). Its ions are in Boltzmann equilibrium with the
edge node's concentrations $`c_i`$ across a drop $`\psi = \phi_{\mathrm{plane}} - \phi_{\mathrm{edge}}`$
($`s = F\psi/RT`$), and it holds that side's share of the face's charge,

```math
q_d = -\operatorname{sign}(s)\sqrt{2\varepsilon RT \sum_i c_i \left(e^{-z_i s} - 1 + z_i s\right)}, \qquad
\Gamma_i = \int (c_i(x) - c_i)\,dx,\quad F \sum_i z_i \Gamma_i = q_d
```

as each ion's surface excess $`\Gamma_i`$ (by quadrature of the same first integral; exact for any
mixture, a uniform fixed charge included). The face's law then runs to the plane: the Stern drop
is $`V_F - \mathtt{zeroCharge} - \phi_{\mathrm{plane}}`$, or between two materials
$`\phi_{R,\mathrm{plane}} - \phi_{L,\mathrm{plane}} - \mathtt{dipole}`$. The edge box holds what the
layer holds, $`A\,\Gamma_i`$ of each ion, in every amount, conservation law and transient (so its
bulk stays neutral, and the salt a charging layer takes comes out of the solution), and a face
reaction's participant on that side reacts at the plane, at $`c_i e^{-z_i s}`$ with its $`\bar\mu`$
unchanged: Butler–Volmer then depends on the Stern drop alone, the Frumkin correction, and the
mesh no longer enters (the ferri/ferrocyanide electrode: 46.399 Ω·cm² on cells from 1 nm to 300 nm,
the limit of the same electrode resolved at ε = 78.4 as its cells shrink to 0.0125 nm). That holds
for steady states. In time, the layer is a store at the edge node's box, and it assumes that box is
wide against the layer: where a layer excludes ions over more than the edge half-cell (a charged face
in a dilute solution, on cells of a nm or two), that box's storage turns negative in some direction,
and a time step short enough to resolve it finds a mode growing at around D/δ²
(4.5e9 /s for 32 mM KNO₃ at 0.7 V on 1.5 nm cells). The resolved layer has no such mode. A
transient's solution warns, with the rate and the edge cell that's wide enough. Each
solution reports it as `interfaces[f].diffuse.left`/`.right`: `psi` (V), `charge` (C/m²), `excess`
(mol/m²), `plane` (each ion's concentration there) and `draw` (for each species a reaction draws
across the layer, its $`\bar\mu`$ at the plane less the edge node's, J/mol). With ideal ions it's a dilute layer, so a
warning says where its plane passes 5 M (a Stern C so large, or a zeroCharge so far from where the
face works, that its counter-ions would have no room there). Where the side's ions are on a
[lattice](statistics.md) instead, the layer crowds on the same sites (Bikerman): $`c_i e^{-z_i s}`$
over $`1 + \sum_j \theta_j (e^{-z_j s} - 1)`$, $`\theta_j = c_j/c_{\mathrm{max}}`$, and
$`\sum_i c_i (e^{-z_i s} - 1 + z_i s)`$ above becomes $`c_{\mathrm{max}}\ln(1 + \sum_j \theta_j (e^{-z_j s} - 1)) + s\sum_j c_j z_j`$, so the plane fills to $`c_{\mathrm{max}}`$
and no further, and a neutral species on the lattice is pushed out of it. Its ions must otherwise be
ideal (all of them on the one lattice, or none) and mobile, as must a neutral species on the lattice,
and SRH kinetics beside a layer isn't supported.

What a face reaction takes or makes at the plane crosses the layer, against the layer's
resistance to it, $`K_i = \int (c_i/c_i(x) - 1)\,dx`$ (a length, by the same quadrature): its level
at the plane is below the edge node's by what its flux $`N_i`$ toward the plane needs,
$`a_{\mathrm{plane}} = a_{\mathrm{edge}}\,(1 - N_i K_i/(D_i c_i))`$, one more unknown per such species
(the `plane` it reports includes it). That's exact for a species too dilute to shape the layer,
which is the case that matters: a reactant the face's charge repels, for which $`K_i`$ grows as
$`c_i/c_{i,\mathrm{plane}}`$, so the plane can run out of it. Its current then rises and falls as the
electrode is driven harder, Frumkin's dip (ferricyanide reduced at a negatively charged electrode
in 0.1 M KCl, as peroxodisulfate is): within 1.5e-6 of the same electrode resolved, where leaving
the resistance out had it 68% high; and a plane 99.7% full of ferrocyanide, which its other ions
cross only through it, puts the electrode's R_dc within 1e-8 of the resolved one's (6% off
without it). The [Frumkin-effect demo](https://marklundeberg.com/driftlet/demos/frumkin.html)
draws peroxodisulfate's dip at mercury against the closed forms, the layer opened up. Where the layer gathers a species, $`K_i < 0`$, bounded by about the layer's width: a
correction of order $`\lambda_D/L`$. What the layer doesn't cover:
- a salt run out at the electrode, toward and past an unsupported electrolyte's limiting current:
  the layer spreads into the solution there (an extended space charge), and where the resolved
  electrode's current climbs past the limit, the law's stays at it (silver deposited from 10 mM
  AgNO₃ across 100 µm: 8e-4 high at 96% of the limiting current, 1% low at −1.5 V, well past it);
- a solution beside it only a few Debye lengths wide (a nanopore, overlapping layers): the layer is
  taken whole, as if the solution went on;
- a permeability link's ions crossing it: at a membrane they're at the planes in equilibrium with
  the edges (the membrane, many orders less permeable than the layer, sets their flux). An ion that
  also reacts at that face (a pump beside its channel) is drawn by what the reactions take alone,
  and its channel reads the plane undrawn: the two agree where the draw is small, as at a
  membrane's fluxes (about 1e-8 of the level for 1e-7 mol/(m²·s) across a nanometre-wide layer),
  and part at fluxes the layer itself would limit (1.4 mol/(m²·s), a draw of −0.72);
- a draw that piles what a reaction makes past a crowded layer's sites (its plane over the
  lattice's capacity under a large current): warned of; resolve the layer on the grid there;
- ions of different sizes, and the field's lowering of ε near the plane: one site for every ion
  (Bikerman), and one permittivity;
- a reactant that packs the plane while current consumes it there: in proportion to the current
  (an Fe³⁺ plane 89% full under −1.76 A/m², 1.9e-3 from the resolved electrode; 1e-4 at a tenth of
  the rate constant, 9e-6 at a hundredth: round 17's fuzzer).

At a membrane between two solutions, a layer on each side: a
permeability link runs between the planes (Goldman–Hodgkin–Katz on the planes' concentrations,
across the drop between them), and gates follow the voltage between the planes, the one the
membrane itself has across it (`interfaces[f].V`), so a surface charge (`sheetCharge`) and the
ions that screen it shift a channel's gating and permeation, as divalent cations do. A face's
`sheetCharge` (refused on a `'neutral'` face, which holds no charge) sits on its right plate: beside a layer on the right, at that layer's plane (ions
adsorbed at the outer Helmholtz plane, the Stern layer between them and the left side). For a
charge on the left plate (an oxide's surface groups, its Stern layer on the solution's side),
build the stack the other way round.

**Species laws** `species` (default: local equilibrium, $`\bar\mu`$ continuous, where the species is
present on both sides and can move on one at least; blocked otherwise, so trap states with
$`D = 0`$ stay in their regions): `'equilibrium'`, `'blocked'`, or
`{ type: 'conductance', G }` ($`J = G \cdot (V_L - V_R)`$, G in S/m², charged species), or
`{ type: 'permeability', P }` (P in m/s; see [membranes](#membranes)). A species that
takes part in a reaction at the face and exists on both sides has no default: give its link
(`'blocked'` if it crosses only through the reaction), since free crossing alongside would
short-circuit the kinetics.

**Reactions** `reactions` at the face, each written as an equation or as its participants on
each side, with signed stoichiometric coefficients ($`\nu < 0`$ consumed, $`\nu > 0`$ produced by the forward
reaction):

```js nocheck
{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-4, alpha: 0.5 }                          // a metal on one side
{ equation: 'Ag+ + e- = Ag(s)', fixed: { 'Ag(s)': 0 }, k0: 1e-3 }               // Ag⁺ + e⁻ ⇌ Ag(s)
{ equation: 'Li+(left) = Li+(right)', k0: 1e-3 }                                // Li⁺ transfer
{ left: { 'e-': -1 }, right: { 'Fe3+': -1, 'Fe2+': 1 }, k0: 1e-4, alpha: 0.5 }  // by sides
```

In an equation, terms are separated by ` + ` (with spaces), sides by `=`, a coefficient is an
integer and a space (`2 e-`), and an empty side is `0`. Each participant goes to the side whose
material holds it (on a conductor's side, only its carrier); a species held on both sides is
labelled with its side, `'Li+(left)'`, or its material, `'Li+(graphite)'`.

For example, an intercalation electrode taking Li⁺ from the electrolyte through a
desolvation (or SEI) step has Li⁺ on both sides, with `species: { 'Li+': 'blocked' }` and the
transfer reaction above.

A participant is a species present on its side (on a conductor's side, only its carrier) or a
fixed-activity neutral, given by its $`\mu`$ in `fixed` (J/mol; the side doesn't matter). Charge must
balance. The rate per area, with $`a = A/RT = -\sum \nu\bar\mu/RT`$ over all participants, is
Butler–Volmer,

```math
r = k_0 \prod_{\nu<0} (c/c_{\mathrm{ref}})^{|\nu|(1-\alpha)} \prod_{\nu>0} (c/c_{\mathrm{ref}})^{\nu\alpha} \left(e^{\alpha a} - e^{-(1-\alpha)a}\right)
```

with $`k_0`$ in mol/(m²·s) and $`\alpha`$ (default 0.5) from 0 to 1 inclusive ($`\alpha = 0`$ makes the
forward rate plain mass action, independent of the energetics). A conductor's carrier has
activity 1 and no factor, and so has a fixed-activity neutral (H₂, Ag(s), H₂O): the products run
over the species present. That's mass action with rate constants that depend on the electrical part
of the affinity: exactly zero at $`A = 0`$, whatever $`k_0`$ and $`\alpha`$. Each participant is made or
consumed at its side's edge node, just behind any Stern layer, so Frumkin effects arise by
themselves. A face can carry several reactions; a conductor coupled to two couples settles at their
mixed potential. Each solution reports the rates as `interfaces[f].rates`. A steady state
doesn't depend on `k0` where the reaction alone changes what nothing else feeds (a closed pool),
since it must then be at equilibrium; steady solves hold it there at any `k0`. (Not where a
terminal driven by a nonzero current feeds that pool, nor for a bulk or port reaction; a steady
solve that leaves one of those far off its equilibrium says so.) In time, an
electrode at open circuit with no double-layer capacitance at its face has nothing to keep its
level but its reactions, and below an exchange current of ~1e-5 A/m² it can't take a step: give
the face a capacitance (`phi: { type: 'capacitive', C }`), as a real electrode has.

**Marcus–Hush–Chidsey kinetics** replaces `alpha` with `lambda`, the reorganization energy (J/mol;
`units.eV(0.5)` for 0.5 eV), for one electron to or from a metal (its carrier with $`|\nu z| = 1`$):

```js nocheck
{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-4, lambda: units.eV(0.5) }
```

Butler–Volmer's exponentials stand for one electron level in the metal. The metal has a band
of them, filled to the Fermi level, and Marcus's rate for each, weighted by its occupancy and summed
(Chidsey, Science 251, 919 (1991)), gives the forward rate constant $`\propto I(\lambda, a^\circ)`$,

```math
I(\lambda, a) = \int_{-\infty}^{\infty} \frac{e^{-(x - \lambda + a)^2/4\lambda}}{1 + e^{x}}\,dx, \qquad
r = k_0 \prod_{\nu<0} (c/c_{\mathrm{ref}})^{|\nu|} \,\frac{I(\lambda, a^\circ)}{I(\lambda, 0)} \left(1 - e^{-a}\right)
```

($`\lambda`$ and $`x`$, the electron's energy from the Fermi level, in units of RT), with
$`a^\circ = a + \sum \nu \ln(c/c_{\mathrm{ref}})`$ the affinity with every participant's concentration at
$`c_{\mathrm{ref}}`$ (concentrations, not activities: under non-ideal statistics $`a`$ keeps each activity
coefficient, so $`a^\circ`$ is zero at the couple's formal level for the composition there, not its
standard level), at the plane beside a diffuse layer. The backward rate
constant is $`I(\lambda, -a^\circ) = e^{-a^\circ} I(\lambda, a^\circ)`$, so it's still exactly zero at
$`A = 0`$, and $`k_0`$ means what it does for Butler–Volmer. Near $`a^\circ = 0`$ it is Butler–Volmer
with $`\alpha = \frac12`$; driven harder, the Tafel plot bends (its slope
$`\alpha \approx \frac12 - a^\circ/2\lambda`$ while $`|a^\circ| \ll \lambda`$, from Marcus's parabola for
$`\lambda \gg 1`$; the metal's spread of electrons slows that fall, by 30% at $`\lambda`$ = 8.6), and well
past $`a^\circ = \lambda`$ (half-way there) the rate constant levels off at $`k_0\sqrt{4\pi\lambda}/I(\lambda, 0)`$: every
occupied level is already below the reactant's. (Marcus's inverted region, for one level, is filled in by the
band.) $`I`$ is computed to ~1e−12 by the trapezoid rule, exponentially convergent here (checked
against mpmath), not by Zeng et al.'s closed form, which is within 12% up to $`\lambda`$ = 0.5 eV and
runs high past it (26% at 1 eV). Reorganization energies are typically 0.2 to 2 eV; `lambda` is in
J/mol, and a value under 1000 J/mol (0.01 eV) is warned of as a likely slip. At a face or an electrode
port (the same `lambda`, with the surface's Langmuir sites at either), and an electron to or from a
molecule or ion, not between a metal and a semiconductor's band (refused at both). With `k0` held, a larger λ doesn't slow the reaction
at equilibrium: k0 already holds the activation energy λ/4 there.

**Interface recombination through traps** (SRH at a face) replaces `k0` and `alpha` with
`srh: { vn, vp, n1 }`, on a reaction consuming one negative and one positive species and making
none, with no fixed participants, such as `'e-(left) + h+(right) = 0'`:

```math
r = \frac{n\,p\,(1 - e^{-A/RT})}{(n + n_1)/v_p + (p + p_1)/v_n}, \qquad p_1 = \frac{n\,p\,e^{-A/RT}}{n_1}
```

with n and p each at its own side's edge node, the capture velocities $`v_n`$ and $`v_p`$ in m/s,
and $`n_1`$ (mol/m³) the negative species' concentration with its level at the trap (default:
$`n_1 = p_1 = n_i`$, a trap at the intrinsic level, 13 meV below midgap in Si). Taking $`p_1`$ from the state keeps equilibrium exact whatever
lies between the two sides (a band offset, a $`\phi`$ jump). With Fermi–Dirac carriers, each
one's emission scales by its own $`\gamma = \mathcal{F}_{1/2}(\zeta)/e^\zeta`$, by detailed balance:
$`n_1`$ becomes $`\gamma_n n_1`$, and $`p_1`$ keeps the product. Where one carrier is plentiful the
rate saturates at the other's capture, $`r \to v_p\,p`$: holes reaching an electron-rich layer
recombine at $`v_p`$ however many electrons wait there, which plain mass action can't do.

**Saturating kinetics** (a transporter, a pump, an enzyme: something that turns over at most so
fast) replaces `k0` and `alpha` with `vmax` (mol/(m²·s)) and `K`, a half-saturation
concentration (mol/m³) for every species the forward reaction consumes:

```math
r = v_{\max} \prod_{\nu<0} \left(\frac{c}{c + K}\right)^{|\nu|} \left(1 - e^{-A/RT}\right)
```

Michaelis–Menten in each substrate, it runs at $`v_{\max}`$ when they're plentiful and the driving
force is large, and it's still exactly zero at $`A = 0`$, so a pump stalls where the free energy it
spends is used up: its static head. The backward rate is the one detailed balance implies, and
isn't itself saturating, so this is for reactions that run forward.

### A face's surface: a tethered couple, adsorbates

A metal's face can carry species on its surface, as an [electrode port](#an-electrodes-surface-adsorbates-and-passive-films)
can, in the same form: `surface: { name: { mu0, capacity, theta0 } }`, Langmuir coverages
$`\theta`$ on `capacity` $`\Gamma`$ mol of sites per m², neutral, held at the node beside the face on the
side facing the metal. A face reaction names them on the metal's side of its equation, with the
port's Langmuir kinetics (each at its coverage in the prefactor, $`\theta_0^{\,m}`$ forward and
$`\theta_0^{\,m-\Delta}`$ back, `bare: true` for one that needs a bare site, with surface species of its own or none), Butler–Volmer or
Marcus–Hush–Chidsey (whose forward and backward prefactors are Butler–Volmer's at $`\alpha = 0`$ and
$`\alpha = 1`$). The surface stores $`\Gamma\,d\theta/dt`$ per area of the face, conserved with what its
reactions take and make, through the impedance as well; each solution reports
`interfaces[f].coverage` and `.bare`. Ferrocene held at the end of a monolayer on gold, Chidsey's
experiment:

```js nocheck
{ surface: { Fc: { mu0: 0, capacity: 1e-6, theta0: 0.3 }, FcClO4: { mu0: -10e3, capacity: 1e-6, theta0: 0.1 } },
  reactions: [{ equation: 'Fc + ClO4- = FcClO4 + e-', k0: 1e-6, lambda: units.eV(0.85) }] }
```

For a surface wave's usual rate constant (a couple each on one site, converting into the other):
$`k_s = k_0/\Gamma`$ in s⁻¹, with the solution's participants at $`c_{\mathrm{ref}}`$ (ClO₄⁻ at 1 M here;
at other concentrations they scale the prefactor, as at any face). $`\alpha`$ belongs to the reaction as
written: written as an oxidation, as here, driftlet's $`\alpha`$ is the $`1-\alpha`$ of Laviron's papers,
which give the reduction's. The starting coverages must sum to under 1 (a site is always left bare),
so a monolayer starts all but fully reduced, and $`\Gamma`$ of the couple is the coverages' sum times the
capacity. The solution between the face and the reference adds its iR: keep it thin, or count it (10 µm
of 1 M salt, 1e−6 Ω·m², adds 27 mV to the peak separation at 3·10⁴ V/s). A whole cell, its voltammogram
peaking at $`0.99\,F^2\nu\Gamma/4RT`$ at 0 V at 0.01 V/s, where $`F\nu/RTk_s`$ is small:

```js nocheck
const G = 1e-6, ks = 10; // mol of sites per m²; the surface wave's rate constant, 1/s
const cell = (V) => build({
  library: [aqueous(['K+', 'ClO4-'], { epsr: 0 }), metal('Au')],
  stack: [
    ohmic(V, ['e-']), layer('Au', 1e-6),
    { surface: { Fc: { mu0: 0, capacity: G, theta0: 0.98 }, FcClO4: { mu0: 0, capacity: G, theta0: 0.01 } },
      reactions: [{ equation: 'Fc + ClO4- = FcClO4 + e-', k0: ks * G, alpha: 0.5 }] },
    layer('water', 100e-9), // thin: its iR is small
    bath({ 'K+': 1000, 'ClO4-': 1000 }, 'ClO4-'),
  ],
});
const dev = new Device(cell(-0.3));
dev.solve();
dev.set({ contacts: { left: { V: triangle({ from: -0.3, to: 0.3, period: 120 }) } } }); // 0.01 V/s
const { trace } = dev.advance(120, { tol: 1e-5 }); // trace.current against −trace.voltage, anodic positive
```

Only at a face with a metal on one side (a semiconductor's surface states aren't this), and a node
has one surface: not where an electrode port's window with a surface or gates reaches the face.
Validated in test/surface.test.js: a tethered couple's Nernstian coverages and their kept total
(1e-9), its relaxation after a potential step against $`e^{-kt}`$ with $`k`$ from Butler–Volmer and
Marcus–Hush–Chidsey (1e-4, out to 0.9 V), Laviron's voltammogram (the peak $`F^2\nu\Gamma/4RT`$ at
$`E^{\circ\prime}`$ to 2e-3, 90.6 mV wide to 5e-3) and adsorption impedance
($`R_s + R_{ct} + 1/i\omega C_{ad}`$, 1e-3), and a Langmuir electrosorption isotherm (1e-10).

### Membranes

A membrane thin against everything else (a lipid bilayer, 4–5 nm) is a face. Give it a
capacitive $`\phi`$ law, its capacitance (about 0.01 F/m², 1 µF/cm²), and a species law
`{ type: 'permeability', P }` for each ion that crosses it, through channels or carriers. The
flux is electrodiffusion across the membrane in a constant field (Goldman–Hodgkin–Katz),

```math
N = P\,\frac{z u\,(c_L - c_R\,e^{z u})}{e^{z u} - 1}, \qquad u = \frac{\phi_R - \phi_L}{V_T}
```

toward +x, with $`c_L`$ and $`c_R`$ at the face's two edge nodes and $`\phi_R - \phi_L`$ the capacitor's
voltage. (It's Scharfetter–Gummel across the face, with $`D/h \to P`$; where the two sides are
different materials, the step in standard level between them counts with $`z\Delta\phi`$, so the flux
is still exactly zero where $`\bar\mu`$ is level.) The solutions on either side can be strictly
neutral ($`\varepsilon = 0`$), the membrane's charge then held in each edge node's box, or resolve
their diffuse layers ($`\varepsilon > 0`$); either way the membrane potential comes out the same, to
a few microvolts. Pumps and other
transporters go on the same face as reactions with saturating kinetics, for example the
Na⁺/K⁺-ATPase between the outside (left) and the cytoplasm (right):

```js nocheck
{
  phi: { type: 'capacitive', C: 0.01 },
  species: { 'K+': { type: 'permeability', P: 1e-8 }, 'Na+': { type: 'permeability', P: 4e-10 }, 'Cl-': { type: 'permeability', P: 4.5e-9 }, 'A-': 'blocked' },
  reactions: [{ equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: 50e3, ADP: 0 }, vmax: 5e-7, K: { 'Na+': 10, 'K+': 1.5 } }],
}
```

`fixed` gives ATP's hydrolysis free energy (here 50 kJ/mol, with ADP and phosphate taken
together). Membrane potentials are $`\phi`$ differences between the two solutions, $`\phi_{\mathrm{in}} - \phi_{\mathrm{out}}`$,
read from `sol.phi` (or a `'phi'` probe in a transient). A bath contact's terminal voltage is
its reference species' level instead, what an electrode reversible to that species would read,
so between two different solutions it differs from $`\Delta\phi`$ by that species' Nernst term;
a bath given no reference has its $`\phi`$ as its terminal voltage, and between two of those the
terminals read $`\Delta\phi`$ itself.

### Voltage-gated channels

A permeability can be gated, as Hodgkin and Huxley's Na⁺ and K⁺ channels are: the face lists its
`gates`, each a fraction $`x`$ in [0, 1] with first-order kinetics in the voltage across the face's
layer, $`V = \phi_{\mathrm{right}} - \phi_{\mathrm{left}}`$ at its two edge nodes less the face's `dipole` (the drop the
layer itself carries, $`-D/C`$ at a capacitive face: the field the channels' sensors sit in, the same
however each side's $`\phi`$ is anchored),

```math
\frac{dx}{dt} = \alpha(V)\,(1 - x) - \beta(V)\,x ,
```

and a link names the gates that scale its $`P`$ (or a conductance link's $`G`$), with their exponents:
$`P\,m^3 h`$ for `{ m: 3, h: 1 }`. (A membrane along a region instead, an axon's, is a
[port](#a-membrane-through-a-window-gated-channels).)
Each of $`\alpha`$ and $`\beta`$ is one of NeuroML's three standard forms, with `rate` in 1/s and `midpoint`
and `scale` in volts:

| `type` | rate |
| --- | --- |
| `'exp'` | $`\mathtt{rate}\; e^{(V - \mathtt{midpoint})/\mathtt{scale}}`$ |
| `'sigmoid'` | $`\mathtt{rate} / (1 + e^{(\mathtt{midpoint} - V)/\mathtt{scale}})`$ |
| `'expLinear'` | $`\mathtt{rate}\; y/(1 - e^{-y})`$, $`y = (V - \mathtt{midpoint})/\mathtt{scale}`$ |

With the outside on the left, $`V`$ is the membrane potential $`\phi_{\mathrm{in}} - \phi_{\mathrm{out}}`$. Hodgkin and
Huxley's squid axon (at their 6.3 °C):

```js nocheck
{
  phi: { type: 'capacitive', C: 0.01 },
  gates: {
    m: { alpha: { type: 'expLinear', rate: 1000, midpoint: -0.040, scale: 0.010 }, beta: { type: 'exp', rate: 4000, midpoint: -0.065, scale: -0.018 } },
    h: { alpha: { type: 'exp', rate: 70, midpoint: -0.065, scale: -0.020 }, beta: { type: 'sigmoid', rate: 1000, midpoint: -0.035, scale: 0.010 } },
    n: { alpha: { type: 'expLinear', rate: 100, midpoint: -0.055, scale: 0.010 }, beta: { type: 'exp', rate: 125, midpoint: -0.065, scale: -0.080 } },
  },
  species: {
    'Na+': { type: 'permeability', P: 1.16e-6, gates: { m: 3, h: 1 } },
    'K+': { type: 'permeability', P: 1.33e-6, gates: { n: 4 } },
    'Cl-': { type: 'permeability', P: 6.4e-9 }, // the leak
    'A-': 'blocked',
  },
}
```

The gates scale permeabilities and nothing else: they hold no charge (the small gating current
of the channels' voltage sensors is left out, as Hodgkin and Huxley left it out), and each ion
still crosses by electrodiffusion down its own $`\bar\mu`$, so the dissipation stays positive whatever
they do. In steady state each gate is at $`\alpha/(\alpha + \beta)`$; each solution reports them as
`interfaces[f].gates` (`{ m, h, n }`), and `interfaces[f].V`, $`\phi_{\mathrm{right}} - \phi_{\mathrm{left}}`$. (Every face
between two regions of one material reports its `V`, gates or none: a membrane's voltage. Between
two materials it would be a Galvani potential, bookkeeping, and isn't reported. The gates follow
`V` less the face's `dipole`, which is `V` itself wherever there is no dipole.)

Two things differ from the textbook equations. The currents are GHK's, which rectify: a channel's
conductance depends on the voltage, so a permeability matches a conductance $`g`$ at one voltage
only (above, the chord conductances at rest, −65 mV, for Hodgkin and Huxley's 120, 36 and 0.3
mS/cm²; matched at the reversal potentials instead, the rest depolarises itself and the axon
fires on its own). Their own linear channels are conductance links: $`G\,(V_{i,L} - V_{i,R})`$
toward +x is $`g\,(E_i - V)`$, with $`E_i`$ the Nernst potential at the edge concentrations, so
`{ type: 'conductance', G: 360, gates: { n: 4 } }` is their K⁺ channel exactly
(`hodgkinHuxley({ T, linear: true })` writes all three). Between two baths whose terminal
voltage is their $`\phi`$, a held step is their voltage clamp, and the K⁺ current at its end is
$`g_K n_\infty^4 (V - E_K)`$ to 2e-3. And a cell without a pump has no resting steady state: `solve()` finds its
Donnan equilibrium, every permeant ion level across the membrane, which the real cell reaches
only over hours. Start a transient from the concentrations given (it settles to rest within
milliseconds), or keep the gradients with the Na⁺/K⁺ pump on the same face. Started from the
same state, a squid axon's action potential follows the space-clamped Hodgkin–Huxley equations
with GHK currents to within 1 mV; and in small signals, with the membrane held at rest between
two baths, `impedance()` gives the gates' inductance that Cole measured (the impedance inductive
below ~50 Hz and resonant near 60 Hz), the linearised equations' to 5e-4
([`gates`](../test/gates.test.js) test).

### Faces next to a conductor

A conductor has no $`\phi`$, so a face beside it can't take a `dipole` or `step` alignment. Its $`\phi`$
law is:

- `'neutral'` (no charge at the face): the default next to an $`\varepsilon = 0`$ material, and the only
  choice between two conductors; or
- `{ type: 'capacitive', C }` with `zeroCharge`: the other side's $`\phi`$ is tied to the conductor's
  level $`V_F`$ (the carrier's $`\bar\mu`$ as a voltage), with displacement
  $`C \cdot (V_F - \mathtt{zeroCharge} - \phi_{\mathrm{edge}})`$ toward the other side, which is the
  conductor's surface charge. `zeroCharge` is $`V_F - \phi_{\mathrm{edge}}`$ at zero charge
  (`vacuumZeroCharge` in `driftlet/kit` estimates it from a work function).

A `pinned` law isn't offered here: an internal conductor holds its surface charge in a
finite capacitance (a large C approaches the pinned limit). A pinned barrier is still available
with the metal as a contact.

The conductor's carrier can continue across as a species (e⁻ into a semiconductor,
`'equilibrium'` by default). An electrode is a conductor region with `reactions` at its face,
the metal's electrons taking part on its side at its Fermi level, behind a contact that holds
the electrons (`{ V, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' }`). A
floating conductor region with reactions on both faces is a bipolar electrode; between two
capacitive faces and nothing else, a floating gate, which keeps its charge
$`D_{\mathrm{right}} - D_{\mathrm{left}}`$ (its faces' `interfaces[f].D`) through any steady solve. A
port on it (a wire to the whole conductor, with a `conductance`) charges it, held at a voltage,
and leaves it charged, set to `I: 0`.

## Bulk reactions

```js nocheck
bulkReactions: [
  { equation: 'e- + h+ = 0', kf: { Si: 2e8 } },
  { equation: 'H+ + OH- = H2O', fixed: { H2O: -237.13e3 }, kf: { water: 1.4e8 } },
  { nu: { 'H+': -1, 'OH-': -1, H2O: 1 }, fixed: { H2O: -237.13e3 }, kf: { water: 1.4e8 } }, // the same, as nu
]
```

`equation`, or `nu` with signed stoichiometric coefficients ($`\nu < 0`$ consumed, $`\nu > 0`$ produced by
the forward reaction); a participant on both sides of an equation is an error (give the net
reaction). Participants that aren't species are fixed-activity neutrals, given by their $`\mu`$ in
`fixed` (J/mol), and `fixed` names nothing else (a species, or a name the reaction doesn't have, is an error). Charge must balance. The rate is mass action,
$`r = k_f \prod_{\nu<0} c^{|\nu|} (1 - e^{-A/RT})`$ with $`A = -\sum \nu\bar\mu`$ the affinity. That's
$`k_f \prod c_R - k_b \prod c_P`$, with $`k_b`$ fixed by the standard potentials for ideal statistics.
Equilibrium is exactly $`A = 0`$ under any statistics: the prefactor is in concentrations, the
affinity in activities, so the backward one-way rate is $`k_f \prod c_R\, e^{-A/RT}`$, and under
non-ideal statistics the $`k_b`$ that implies carries the activity coefficients (for $`A = B`$ with
A on a lattice of $`c_{\max} = c_{\mathrm{ref}}`$ and equal $`\mu^\circ`$, $`k_b = k_f (1 - \theta_A)`$). `kf` maps material
names to forward rate constants (units making r mol/(m³·s)), and the reaction runs only in
those materials.

That split is a choice of kinetics, the textbooks' (Sze; Selberherr) and the one SRH, Auger and
radiative coefficients are measured against: the prefactor is a rate of encounters, so it counts
concentrations, and the affinity carries the thermodynamics, so detailed balance holds under any
statistics. The other choice puts activities in the prefactor: generalised Planck emission (Würfel)
makes the radiative rate $`\propto e^{\Delta\mu/kT}`$ at fixed absorptivity, which is the activity
form, and it books a degenerate emitter's radiative rate $`1/\gamma_n`$ times higher (5.3 times at
$`n = 5 N_c`$) and its Auger rate $`1/\gamma_n^2`$ times (28 times). Neither is exact under degeneracy:
band filling lowers the absorptivity that generalised Planck holds fixed, and for a direct gap
the transitions conserve k, which neither form follows. Explicit kinetics in activities are a
reaction you write out with the activities you mean.

**SRH (trap-assisted) recombination** replaces `kf` with `srh`, a map from material names to
`{ tauN, tauP, n1 }`, on a reaction consuming one negative and one positive species and making
none, with no fixed participants (`'e- + h+ = 0'`):
$`r = n p (1 - e^{-A/RT}) / (\tau_p (n + n_1) + \tau_n (p + p_1))`$, with lifetimes in s and $`n_1`$ as
for [interface SRH](#interfaces) (default the intrinsic level, each node's in a graded region, and
$`p_1 = n_i^2/n_1`$ there; under Fermi–Dirac statistics each
carrier's emission term scales by its own $`\gamma`$, $`n_1 \to \gamma_n n_1`$ and $`p_1 \to \gamma_p p_1`$,
as at an interface). It's what explicit trap species reduce to when
the traps are few and fast, without them. Where their charge matters, write them out: two
immobile species (D = 0) for the trap's charge states, filled and emptied by
`'e- + X0 = X-'` and `'X- + h+ = X0'` (acceptor-like) at rates $`k_n = 1/(\tau_n N_t)`$ and
$`k_p = 1/(\tau_p N_t)`$, the filled state's $`\mu^\circ`$ an electron's $`\mu`$ at $`n_1`$ above the
empty one's. In steady state they recombine at the rate above exactly, each node keeps its
own trap total, and the trapped charge is in Poisson's equation. The kit's
[`trap()`](kit.md#a-device-as-a-stack) writes them from the same `{ tauN, tauP, n1 }` and a density.

```js nocheck
bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }]
```

**Auger recombination** replaces `kf` with `auger`, a map from material names to `{ Cn, Cp }`
(m⁶/(mol²·s); `units.cm6PerS` converts the usual cm⁶/s per particle²), on the same reactions as
SRH: $`r = (C_n n + C_p p)\, n p\, (1 - e^{-A/RT})`$, which is $`(C_n n + C_p p)(np - n_i^2)`$ for
Boltzmann carriers. Recombination by several routes is several reactions, each with its own law;
radiative recombination is mass action, `kf: { Si: units.cm3PerS(B) }`.

```js nocheck
bulkReactions: [
  { equation: 'e- + h+ = 0', auger: { Si: { Cn: units.cm6PerS(2.8e-31), Cp: units.cm6PerS(9.9e-32) } } },
  { equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } },
]
```

**Generation** is a reaction from a reservoir: photogeneration is
$`\text{photon} \to \mathrm{e}^- + \mathrm{h}^+`$, with the photons a fixed participant whose $`\mu`$
sits well above the gap, so that $`e^{-A/RT}`$ is negligible and the rate is `kf` itself, the
generation rate (mol/(m³·s)). The photons' $`\mu`$ is the honest part: light is a reservoir far from the
device's temperature, and the rate still vanishes at $`A = 0`$.

```js nocheck
bulkReactions: [{ equation: 'photon = e- + h+', fixed: { photon: units.eV(3) }, kf: { Si: 0.1 } }]
```

A rate constant can also vary with position: give it as a profile `{ x: [...], values: [...] }`
against the device's x (the same tables as `c0`), piecewise linear and constant beyond its ends,
used only at that material's nodes. Each node takes the profile's mean over its box (not its
value at the node), so the total rate is exact on any grid: light absorbed within a fraction of
a cell still generates what it should. The kit's `photogeneration()` writes Beer–Lambert
absorption this way.

## Contacts

A contact is an interface whose far side is an **outside phase with known levels**: think of it as
one more region whose node is fully known. The outside phase's levels form a rigid ladder,
$`V_i = V + \mathtt{offset}_i`$ for charged species ($`\bar\mu`$ given directly for neutral ones). The
offsets are the outside phase's own chemistry, and the external circuit slides the whole ladder by
the terminal voltage V: held, or floating under a current (see [terminals](#terminals)). The laws
joining it to the device are the same as at internal interfaces.

```js nocheck
contacts: {
  left: {
    V: 0, // terminal voltage, V
    terminal: 'e-', // the species whose voltage V is
    species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 }, 'Cl-': 'blocked' },
    phi: 'bulk', // 'bulk' | 'neutral' | 'pinned' | { type: 'capacitive', C }, with zeroCharge beside the last two
  },
  right: { bath: { c: { 'Na+': 10, 'Cl-': 10 }, reference: 'Cl-' } },
}
```

**Species laws** (default `'blocked'`):
- `'equilibrium'`: the species is in equilibrium with the outside phase, so it's held at
  $`V_i = V + \mathtt{offset}`$ (charged) or $`\bar\mu = \mathtt{mu}`$ (neutral, J/mol).
  - The offset defaults to 0 only for the terminal species. Any other species needs one,
    because it's a property of the outside phase: the chemical potential, per charge, of the
    neutral combination the species forms with the terminal species there.
  - For an ion at a reversible electrode,
    $`\mathrm{M}^{n+} + n\,\mathrm{e}^- \rightleftharpoons \mathrm{M(s)}`$ gives
    $`\mathtt{offset} = \mu_{\mathrm{M}}/(nF)`$, the metal's own chemical potential per charge, which
    is 0 on the usual table convention. ($`E^\circ`$ isn't the offset: it's already carried by the
    ion's $`\mu^\circ`$ in the solution.)
  - At a metal, holes and electrons share the metal's voltage: `offset: 0`.
- `{ type: 'conductance', G, offset }` (charged species): ohmic exchange with the outside level
  at $`V + \mathtt{offset}`$, $`J = G \cdot (V_{\mathrm{out}} - V_i)`$, G in S/m².
- `{ type: 'exchange', k, mu }` (neutral species):
  $`N_{\mathrm{in}} = k \cdot (\mu_{\mathrm{out}} - \mu)/RT`$, k in mol/(m²·s).
- `{ type: 'velocity', v, offset }` (or `mu`, for a neutral species): a surface velocity,
  $`N_{\mathrm{in}} = v\,c\,(e^{(\bar\mu_{\mathrm{out}} - \bar\mu)/RT} - 1)`$ with v in m/s: for dilute
  species that's $`v\,(c_{\mathrm{eq}} - c)`$, $`c_{\mathrm{eq}}`$ the end node's concentration in
  equilibrium with the outside level, and with any statistics it keeps the flux's sign that of
  the level difference (though it isn't then $`v\,(c_{\mathrm{eq}} - c)`$, which saturates). It lies between `'blocked'` (v → 0) and
  `'equilibrium'` (v → ∞): a contact's surface recombination velocity, or thermionic emission
  over a Schottky barrier (below). Not for a conductor's carrier, whose excess density is zero in
  its bulk: link it `'equilibrium'`, or by a `conductance` for a contact resistance.
- `'blocked'`: no flux.

A contact holding several species in equilibrium fixes the composition at its end: with Ag⁺ and
e⁻ both held in a silver halide, its electron and hole densities follow from their levels and
neutrality, not from `c0` (so a different fixed charge changes them). Read them from the solution.

**`bath`** (instead of `species` and `phi`): the outside phase is a neutral composition `c`
held in place by a charged `reference` species (the ion a reversible reference electrode
senses, e.g. Cl⁻ for Ag/AgCl), which is the terminal. Every bath species is in equilibrium at the level its
composition implies, and the $`\phi`$ law is `'bulk'`. An optional `offset` places the reference
species relative to V: at 0, V is the ion's own level, and a real electrode's wire sits a
constant from it, $`-\mu^\circ_{\mathrm{AgCl}}/F`$ = 1.138 V below Cl⁻'s for Ag/AgCl. Between two
alike the constant cancels; against a metal electrode, give it (the kit's `bath(c, AgAgCl)` does,
and writes the electrode's half-reaction as `electrode`, which is checked to balance against the
reference's charge, since the offset assumes it does). Without a `reference`, V is the bath's own $`\phi`$: an ideal salt bridge
(no junction potential), the convention by which membrane potentials are $`\phi`$ differences.
Between two such baths, a held $`V_{\mathrm{right}} - V_{\mathrm{left}}`$ is a voltage clamp. The bath is the end
material at that composition (which then balances any fixed charge there, as an insertion host's
background carriers do). A solution against a charged end region (an ion exchanger, a gel) names
its own material, `bath: { c, material: 'water' }`: its composition is then neutral by itself, its
levels are that material's, and the end node takes them through a Donnan step.

**`phi`**, required whenever any species connects at the contact (default `'neutral'`, or
`'bulk'` with a bath):
- `'bulk'`: the end node is plain bulk, locally neutral, with no double layer at the contact
  (ohmic contacts, baths). The outside takes whatever surface charge that needs. A double layer
  or depletion region that reaches it is cut off there (σ 58% low for a crowded layer 5 Debye
  lengths from the contact), which the solution's `warnings` say: lengthen the region.
- `'neutral'`: no charge at the face ($`D = 0`$), as for an internal `'neutral'` face.
- `{ type: 'capacitive', C }` with the contact's `zeroCharge`: a gate or Stern layer to a conductor
  at the terminal voltage V. The displacement into the device is
  $`C \cdot ((V - \mathtt{zeroCharge}) - \phi_{\mathrm{edge}})`$, so `zeroCharge` is the value of
  $`V - \phi_{\mathrm{edge}}`$ at which the interface carries no charge: the potential of zero charge
  (pzc) of an electrode, or for a gate the flat-band voltage less the semiconductor's bulk $`\phi`$
  ($`V_{\mathrm{FB}} = \mathtt{zeroCharge} + \phi_{\mathrm{bulk}}`$). So to start uncharged at
  V = 0, give `zeroCharge` = −φ_bulk, which the material's composition sets (`sol.phi` far from
  the face, after a solve).
- `'pinned'` with `zeroCharge`: the $`C \to \infty`$ limit,
  $`\phi_{\mathrm{edge}} = V - \mathtt{zeroCharge}`$. This is what a "fixed $`\phi`$" boundary honestly
  means. For example, a Schottky barrier $`\phi_B`$ on n-type material with
  $`\mu^\circ_{\mathrm{e}^-} = 0`$ is `zeroCharge: φ_B`. With a carrier linked in equilibrium, a
  pinned contact sets that carrier's density at the edge,
  $`c_{\mathrm{edge}} = c_{\mathrm{ref}} \exp\big((z F\,\mathtt{zeroCharge} - \mu^\circ)/RT\big)`$, so a contact that injects holes at
  $`N_v`$ (their `cRef`, $`\mu^\circ = 0`$) is `zeroCharge: 0`, and a 0.5 eV barrier for them is
  `zeroCharge: -0.5`. This is the contact for a layer of one carrier with nothing to neutralise it
  (a hole-only organic diode): `ohmic()`'s `'bulk'` law, local neutrality, can't hold there.

An ideally blocking electrode (inert: no reactions, nothing crossing) is a contact with no
terminal species and no links, `{ V, phi: 'pinned', zeroCharge }`: the solution's diffuse layer
is its whole double layer (the validation suite's Macdonald impedance is this cell), and a Stern layer in
series is `phi: { type: 'capacitive', C }` in place of `'pinned'`. (A metal layer behind a
capacitive face of large C does the same at more cost, and its C is warned of as a unit slip.)

A Schottky contact is that pinned barrier with its carriers passing at their emission velocities:
`{ V, terminal: 'e-', species: { 'e-': { type: 'velocity', v }, 'h+': { type: 'velocity', v: vp, offset: 0 } }, phi: 'pinned', zeroCharge: φ_B }`,
with Bethe's thermionic-emission velocity $`v = A^* T^2/(F N_c)`$ ($`N_c`$ in mol/m³, the data
library's `cRef` for e⁻; about $`2 \times 10^4`$ m/s in n-Si with the effective Richardson constant $`A^{**}`$ = 112 A/(cm²K²), Sze's, which includes quantum reflection and phonon scattering). The
forward current is then thermionic emission's, $`J = A^* T^2 e^{-\phi_B/V_T}(e^{V/V_T} - 1)`$,
lowered where the drift–diffusion through the depletion region can't keep up (Crowell and Sze's
combination): 4–6% short of it for a 0.85 eV barrier on 1e16 cm⁻³ n-Si from 0.1 to 0.4 V
([`contacts`](../test/contacts.test.js) test). With `'equilibrium'` links instead (an infinite
velocity) the barrier passes whatever the semiconductor brings to it, which is the diffusion
theory of the Schottky diode: there, 17 to 27 times more current. Neither has image-force
lowering or tunnelling.

Like every alignment, `zeroCharge` is a property of that interface. To estimate it from vacuum
levels, `vacuumZeroCharge(def, W, inside)` from `driftlet/kit` takes the work function W of the
conductor at the terminal voltage and the inside material's anchor and offset (see the
[alignment guide](alignment.md)).

Contacts carry no reactions. An electrode reaction belongs at the face of a conductor region,
with the contact behind it holding the conductor's electrons (see
[faces next to a conductor](#faces-next-to-a-conductor)).

## Internal ports

A port is an outside phase with known levels, like a contact's, attached to a window of nodes
inside one region instead of at an end: the 1D stand-in for whatever feeds, drains or charges the
region sideways. It's a [terminal](#terminals) like a contact (held at `V`, behind `R`, or driven
by `I`; a reference electrode is a port at `I: 0`), and in its window it does any of these, in
any combination:

| Field | What it adds | For |
|---|---|---|
| `species` | [levels held or exchanged](#levels-held-or-exchanged), per volume | source and drain grounding a channel, salt injected mid-solution, O₂ from the air |
| `reactions`, `area` | an [electrode spread through the window](#electrodes-spread-through-a-window) | a thin film on a metal, a crevice, a porous electrode |
| `surface` | [species on that electrode's sites](#an-electrodes-surface-adsorbates-and-passive-films) | adsorbates, a passive film |
| `capacitance`, `area` | [charge held across a capacitance](#a-capacitance-through-a-window) | a gate along a channel, a double layer |
| `gates` | [voltage-gated channels](#a-membrane-through-a-window-gated-channels) on its conductance links | an axon's membrane along it |

```js nocheck
ports: [{
  name: 'channel',           // a string (as a region's name is)
  region: 'Si',              // its name, or its index (a number)
  from: 495e-9, to: 500e-9,  // window, m from the region's left end (default: the whole region)
  V: 0,                      // or I, or V and R (see terminals)
  terminal: 'e-',            // the species whose level V is
  species: { 'e-': 'equilibrium' },
}]
```

The window holds exactly `to − from` of exchange, electrode and capacitance however the grid
falls: each node whose box reaches into it takes the part of its box inside. A held level
(`'equilibrium'`) holds the nodes inside the window, so it needs one there. Where an edge falls
between two nodes, the held species' link from the node outside runs to the edge itself, at the
held level there, so the current into the window is the same however the nodes fall (second order
in the grid; a node within a hundredth of a cell of the edge is on it). The storage beside the edge
is still the nodes' boxes', so a transient there, a source in that cell, and a Maxwell–Stefan
mixture's or eddy mixing's link (whose other species aren't held) see the edge at the next node: first
order. A window of no width
is the node at that point, its whole box (`to` equal to `from`: one merely narrow holds what its width does). Where the window reaches its region's end at a face that
carries the species in equilibrium, the level is held there through the face: at the next
region's first node, the same level by the link (the port's flux counts it all). So a node's
level is held by one port: two windows that both hold it there, overlapping or on either side of
such a face, are refused. A port that acts on no node at all (an electrode whose `area` is 0
throughout its window, a capacitance only in the box of an end node whose contact sets φ) is
refused too.

On a [conductor region](#materials), a port is a wire to the whole conductor: it takes no window,
only the conductor's carrier, and a conductance link's `G` is per area (S/m², a resistance
$`R \cdot A`$ to the port's voltage as $`G = 1/(R \cdot A)`$). That's how a floating electrode is tied
to ground through a resistor.

### Levels held or exchanged

```js nocheck
species: {
  'e-': 'equilibrium',                                // μ̄ held at V_i = V + offset throughout the window
  'Na+': { type: 'conductance', G: 1e9, offset: 0.2 }, // source G (V_out − V_i)/(zF) per volume, G in S/m³
  O2: { type: 'exchange', k: 1e-3, mu: -2e3 },         // neutral: source k (μ_out − μ)/RT per volume, k in mol/(m³·s)
}
```

Links and offsets are those of contacts, per volume instead of per area: 0 by default only for
the terminal species, and an absolute `mu` for neutral species. A held (`'equilibrium'`) level
whose window reaches a device end where the contact holds the same species is refused: the two
levels would meet one cell apart, and the current between them would be the grid's, doubling as
the cells halve. `from` and `to` default to the region's ends, so give the window a gap from that
contact (its drop then sits across the gap, and the current has its limit), or block the species
there. A port that exchanges only neutral species
carries no current, so its voltage means nothing: give it no drive (`V`, `R` or `I`) and no `terminal`.

A port driven by a current floats to whatever voltage delivers it: with a conductance `G` per
volume over a window of width $`w`$, about $`I/(G w)`$ above the window's level for that species. So
`G` decides how the current is shared across the window, not how much enters. A small `G` spreads
it evenly, like a current source; a large one pins the window near the port's level, and the
current enters wherever the species is drawn away fastest. At `I: 0` the port still ties that
species' level together across its window (a large `G` shorts the window for it), so keep such
windows narrow.

An exchange link's source is linear in $`\mu_{out} - \mu`$, so it grows without bound as the
species runs out ($`\ln c`$). A supply limited by diffusion through a film above the window, such
as O₂ reaching a thin layer of water from the air, is linear in $`c`$ instead: $`k(c_{sat} - c)`$. For
that, use a [bulk reaction](#bulk-reactions) with the outside phase as a fixed participant,
`{ equation: 'Air = O2', fixed: { Air: muSat }, kf: { water: profile } }`, whose rate is
$`k_f (1 - c/c_{sat})`$; a profile gives $`k_f`$ its spatial variation ($`D c_{sat}/h^2`$ under a film
of thickness $`h(x)`$).

A held level can also stand in for a supply. In a 1D MOS capacitor without a port, inversion
electrons arrive only by generation or by diffusion from the back contact. The steady state
still solves (to equilibrium), but they can't follow a signal faster than that supply: the
impedance gives the low-frequency C–V only below a knee at about 1/(2πτ_c), τ_c the time the
inversion charge takes to refill (10 s with a 1 µs lifetime; hours by diffusion alone through a
wafer), and the high-frequency curve above it. A port holding
the electrons beside the oxide, as source and drain would, supplies them at once, and the device
shows the low-frequency C–V at any frequency (a conductance link instead puts the knee where you
choose).

### Electrodes spread through a window

A port can hold an electrode: a metal whose carrier sits at the port's level, reacting all
through the window rather than at one face. That's the floor under a thin film of electrolyte, the
walls of a crevice or a pit, or the matrix of a porous electrode, wherever the metal conducts well
enough to be one level. Give the port its `reactions` (Butler–Volmer or Marcus–Hush–Chidsey, as
at a face), the carrier as its `terminal` (the species need be in no material), and the
electrode's `area` per volume of the window:

```js nocheck
ports: [{
  name: 'iron', region: 'film', terminal: 'e-', V: 0,
  area: 1 / 100e-6,           // m²/m³: a film 100 µm thick on the metal; or a profile against x
  reactions: [
    { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5 },
    { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O: -237.13e3 }, k0: 3e-9, alpha: 0.125 },
  ],
}]
```

Each node's rate per area is the face's law, with the region's species at that node and the
carrier at activity 1 and level $`V`$. Times the area per volume, it makes and consumes the
region's species there, and the electrons it takes or gives are the port's current. Held at a
voltage, the port is a potentiostat. At `I: 0` (or with nothing else to carry current), the
reactions settle at the mixed potential, the corrosion potential where anodic and cathodic
currents cancel over the window, while each node can be a net anode or a net cathode; a floating
one starts there (with any conductance or exchange links it has passing their share), for the start's composition (with a double layer, it starts uncharged and
charges toward it). A floating double layer that starts far from the equilibrium of a path
beside it (an ion link whose outside level was set for the charged steady state, a fast
reaction) closes the gap in the first instant, which a transient may not be able to follow: it
then stops saying so. For a start in equilibrium, `solve()` first, then change what the
experiment changes, then `advance()`; where the solve can't cross the gap either (it says so too),
hold the electrode at a voltage, `solve()`, then let it float (`I: 0`), which keeps the coverages
the held state gave it. An electrode that's the device's only path for current is at `I: 0` whatever
its drive: hold it at `V: 0`, which also fixes the level the water's φ is read against. Per volume of the window a rate is
`rates[q][j] * area[j]`, and per area of a film's floor (thickness h, `area` 1/h) the rate itself.

In 1D, a film on a metal is a slice along the metal: the film's thickness enters through `area`,
and through a bulk reaction for anything that reaches the film from above (O₂ from the air, see
above). Where the thickness varies, give the device its [cross-section](#geometry) too, so that ions
travelling along the film squeeze through where it thins: for a drop on a metal, seen from its
centre, $`A = 2\pi r\,h(r)`$ with `area` $`1/h(r)`$. The region must be strictly neutral
($`\varepsilon = 0`$), as in porous-electrode theory: each spot's double layer is below the grid, so
the reactions can't leave the solution charged (give the port a
[capacitance](#a-capacitance-through-a-window) for the double layer's charge).

Validated against the transmission line (linear kinetics along a bar, test/ports.test.js) and the
Wagner–Traud mixed potential of two Butler–Volmer couples.

### An electrode's surface: adsorbates and passive films

An electrode port can carry species on its surface, sharing its sites: an adsorbed intermediate,
or a passive film taken as a coverage. Each has a coverage $`\theta`$ at every node of the window,
Langmuir statistics, $`\mu = \mu^\circ + RT\ln(\theta/\theta_0)`$ with $`\theta_0 = 1 - \sum\theta`$ the
bare fraction, and `capacity` $`\Gamma`$, mol of sites per m² of electrode. Reactions name them like
species, and their kinetics are Langmuir: in the Butler–Volmer prefactor each surface species
counts at its coverage $`\theta`$ (as a solution species does at $`c/c_{\mathrm{ref}}`$), and a reaction
that fills $`\Delta`$ sites going forward holds $`m = \max(\Delta, 0)`$ bare ones in its transition
state, so its forward rate goes as $`\theta_0^{\,m}`$ and its backward as $`\theta_0^{\,m-\Delta}`$.
Adsorption goes on at a rate ∝ $`\theta_0`$ and off ∝ $`\theta`$, an adsorbed couple converts at a
rate ∝ its coverage, and $`2\mathrm{H_{ads}} \to \mathrm{H_2}`$ goes as $`\theta_H^2`$ and back as
$`\theta_0^2`$. A chemical step like that one, Tafel's `'2 Hads = H2'` beside Volmer's
`'H+ + e- = Hads'`, passes no electron: give it `k0` and no `alpha`, and it runs as
$`k_0 \prod x^{|\nu|}\,\theta_0^{\,m}\,(1 - e^{-A/RT})`$ over its reactants (each at $`\theta`$ or
$`c/c_{\mathrm{ref}}`$), Butler–Volmer with $`\alpha = 0`$. It needs a surface species taking part (else
it's a bulk reaction), and a port whose reactions are all chemical steps passes no current, so it
needs an electrochemical one or a capacitance beside them. A reaction with `bare: true` runs only on bare metal,
needing a bare site even where it fills none ($`m \ge 1`$): a metal dissolving, blocked by a film. (So
`bare` isn't symmetric under writing a reaction backwards: $`m \ge 1`$ either way, so with it
`'Hads = H+ + e-'` adsorbs, its backward rate, as $`\theta_0^2`$, where `'H+ + e- = Hads'` adsorbs as
$`\theta_0`$.) Equilibrium is exact
throughout, from the affinity. A species' `theta0` is its starting coverage (not the bare
fraction). Surface species carry no charge, so an adsorbed redox couple
balances its electrons through the solution: `'Oads + e- = Rads + Cl-'`, its coverages at
$`\theta_O/\theta_R = e^{(E - E^\circ)/V_T}`$ against the chloride's level.

```js nocheck
ports: [{
  name: 'iron', region: 'film', terminal: 'e-', V: 0, area: 1 / 100e-6,
  surface: { 'Fe(OH)2': { mu0: -490e3, capacity: 2e-5, theta0: 1e-6 } }, // theta0: the start
  reactions: [
    { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5, bare: true },  // dissolves where bare
    { equation: 'Fe(s) + 2 OH- = Fe(OH)2 + 2 e-', fixed: { 'Fe(s)': 0 }, k0: 1e-4, alpha: 0.5 }, // the film forms (in minutes), on bare sites
    { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O: -237.13e3 }, k0: 3e-9, alpha: 0.125 }, // on film or not
  ],
}]
```

A film forms where the potential and the pH favour it, through its own thermodynamics, and blocks
what needs bare metal: the dissolution current climbs with potential, peaks, and falls as the film
covers the metal, the active–passive curve. Each node's surface stores $`\Gamma\,d\theta/dt`$ per area
of electrode, so filling it passes a current, and what passes through a surface is conserved with
it. It's a monolayer picture: a real passive oxide is nanometres thick, grows, and breaks down
under chloride, none of which a coverage has.

Cautions:
- **Keep a film's stability within reason.** Blocking the bare fraction to 1e-3–1e-6 is already
  a passive metal; far below that ($`\theta_0 \lesssim 10^{-10}`$) the coverage's η barely affects
  anything and Newton struggles with it (a solution warns).
- **A film's μ° is a fitted number.** A monolayer given a bulk hydroxide's ΔG°f passivates iron far
  into neutral water, so choose it to put the passivation where the metal's chemistry does.
- **Without a double layer, passivation can jump.** With no capacitance the potential follows the
  kinetics instantly, and when the last active patch covers over, the potential where no current
  flows can vanish from the active branch: a discontinuity, where a transient stops. Give the port
  a [capacitance](#a-capacitance-through-a-window) and it's a quick, continuous swing, as on a real
  electrode.

Validated in test/coverage.test.js: the Langmuir isotherm against the electrode's potential (to
1e-9), filling against its exponential and its charge $`F\,\Gamma\,\Delta\theta`$ per area of electrode,
the active–passive curve with blocking exactly $`(1-\theta)`$ times Butler–Volmer, a steady state
through a surface intermediate where the transient ends, and an adsorbed couple at Nernst from a
cold start.

### A capacitance through a window

A port can hold charge across a capacitance spread through its window: per area of electrode,
$`\sigma = C\,(V - \mathtt{zeroCharge} - \phi)`$ on the port's side (C in F/m²), with `area` per volume
as for reactions, and the window holds the opposite. Each node's charge balance gains $`a\sigma`$:
Gauss's law averaged across the section, $`-\partial_x(\varepsilon\,\partial_x\phi) = \rho + a\sigma`$,
and at $`\varepsilon = 0`$ neutrality $`\rho + a\sigma = 0`$, the mobile species rearranging to supply
it (counter-ions in, co-ions out). The port passes the charging current, $`d(\int a\sigma\,dV)/dt`$,
none in a steady state. `zeroCharge` is in the frame a contact's is (see the capacitive contact
above): $`V - \phi`$ at zero charge, with $`\phi`$ the device's own, which a bath or contact sets
(beside a bath referenced to Cl⁻, with the library's μ°, it sits near −1.4 V). Omitted, it's 0, so
a port held at V = 0 there holds the charge of 1.4 V at rest; to have it uncharged, give `zeroCharge` = V −
φ at its window (`sol.phi` after a solve). In a strictly neutral region a held one starts with
that charge, its ions balancing it ($`\phi`$ starts where $`\rho + a\sigma = 0`$); where
$`\varepsilon > 0`$ the cold start leaves it unbalanced, and the first step moves $`\phi`$ to
undo it, the ions then bringing it back. Capacitances on overlapping windows add (a channel's
top and bottom gates). At an end whose contact sets $`\phi`$ (`'pinned'` or `'bulk'`), the end node's box is the
contact's: the port holds no capacitance there (its `sigma` reads 0 there, and its charge and charging
current leave that box out; the contact holds that charge), so a window reaching that end acts half a
cell shorter there (across a region pinned at both ends, by one cell: 12.5% of its charge on 8
uniform cells, 0.1% on the default grading). Grade the cells toward that end, or end the window short of it. A capacitance alone, driven by a current, only charges: it starts uncharged, `advance()`
follows it, and `solve()` refuses (there's no steady state, as for a gate contact driven by one).

```js nocheck
// a thin-film transistor: the gate along a 10 nm channel through 1 mF/m² (35 nm of SiO₂)
ports: [{ name: 'gate', region: 'channel', V: 1.5, area: 1 / 10e-9, capacitance: { C: 1e-3, zeroCharge: 0.3 } }]
// a porous electrode's double layer, alongside its reactions
ports: [{ name: 'iron', region: 'film', terminal: 'e-', V: 0, area: 1e4, capacitance: { C: 0.2, zeroCharge: -0.4 }, reactions: [/* … */] }]
```

A volumetric capacitance $`C^*`$ (F/m³, an organic electrochemical transistor's) goes in per
area of a nominal electrode: `area: 1 / t, capacitance: { C: Cstar * t }` for a film t thick
(`area: 1, C: Cstar` is the same physics, but reads to `describe()` like a unit slip). To read the
gate's voltage as the film's effective one, put the undisturbed film at φ = 0 (its carrier's
`cRef` at its doping, `mu0: 0`) and leave `zeroCharge` at 0. The gate charges the carriers
through their own chemical capacitance too, in series, so $`dQ/dV_G`$ comes out below $`C^*`$
(about 12% for holes at 1e20 cm⁻³ against 40 F/cm³).

That's the gradual-channel approximation of a field-effect transistor, exact for a thin film
with no body (a TFT, an organic or oxide transistor) while the channel is long against the gate
dielectric, and failing where it pinches off (where the 2D field takes over). It's also the
Bernards model of an organic electrochemical transistor (a volumetric capacitance; the
Bernards–Malliaras current is the charge-sheet formula below without its $`V_T`$ term, so they
part near pinch-off, where driftlet keeps the diffusion that formula drops), cable theory
for an axon's membrane, and a porous electrode's double layer. The gate's flat level pins the
channel's standard level through C, as a blocked spectator's flat level does in an electrolyte,
and the current saturates as the carriers run out at the drain, in both.

Validated in test/capacitance.test.js: a thin-film transistor's current against the
charge-sheet model, $`I/W = (\mu/L)[(\sigma_s^2 - \sigma_d^2)/(2C) + V_T(\sigma_s - \sigma_d)]`$, from
below threshold through saturation (second order in the grid); a porous electrode's de Levie
impedance $`\sqrt{r/y}\coth(L\sqrt{ry})`$, the double layer in series with the ions' chemical
capacitance; and the gate's low-frequency impedance against $`dQ/dV_G`$ from steady states.

### A membrane through a window: gated channels

A port with a capacitance can carry [gates](#voltage-gated-channels), as a face can: at each node of
its window, each gate is a fraction open with Hodgkin–Huxley kinetics in the voltage across the
port's capacitance there, $`V_m = \phi - (V - \mathtt{zeroCharge})`$, and its conductance links name
the gates that scale them (`G × m³h`). That's a membrane all along a region, between it and an
outside held by the port: an axon's, with x running along the axon. Per volume of axoplasm, a
cylinder of radius a has $`2/a`$ of membrane (`area`). Give the port the outside's composition as a
`bath`: its V is then the outside's $`\phi`$ (held at 0, with `zeroCharge: 0`), and each linked ion's
level there follows from the composition, $`(\mu^\circ + RT\ln(c_{out}/c_{\mathrm{ref}}))/(zF)`$ against
it for an ideal ion, as an `offset` would give it; through the window's statistics otherwise,
$`(\mu^\circ + RT\zeta(c_{out}))/(zF)`$, a single species' model as well (Fermi–Dirac, Langmuir: half
full with `cRef = cMax`, its $`\zeta`$ is 0, not $`\ln\tfrac12`$). (Only the linked ions' levels are
taken, so the bath needn't list
or balance the rest, except where the window's statistics couple species, a lattice's or
Debye–Hückel's: there one ion's level depends on the others', and the bath lists them all;
Fermi–Dirac bands are each on their own. An insertion host takes no bath: its ion and carrier
have only their combination's level. Nor does a conductor, which has no $`\mu^\circ`$ or
$`c_{\mathrm{ref}}`$: link its carrier.) A conductance link's current is then $`G\,(V_{i,out} - V_i)`$, which is
$`g\,a_m (E_i - V_m)`$: Hodgkin and Huxley's linear channel, with $`E_i`$ the Nernst potential at the
inside's concentration there. The kit's `hodgkinHuxley({ T, area })` writes their links so:

```js nocheck
const hh = hodgkinHuxley({ T, area: 2 / 238e-6 }); // a squid giant axon, radius 238 µm
ports: [{
  name: 'membrane', region: 'axon', V: 0, area: 2 / 238e-6,
  capacitance: { C: 0.01, zeroCharge: 0 },
  bath: { c: { 'Na+': 367, 'K+': 18.6, 'Cl-': 459 } }, // sea water, as far as the channels go
  gates: hh.gates,
  species: hh.species, // Na⁺ (G × m³h), K⁺ (G × n⁴), and the leak (Cl⁻), G = g × area
}]
```

With the axoplasm strictly neutral and the outside held (no resistance outside), the ions'
drift along x and the membrane's charging are cable theory, without its being put in: a squid
axon's action potential propagates at Hodgkin and Huxley's speed, 18.73 m/s for their 18.5 °C
axon (they computed 18.8 by hand), the cable equation's own to 2e-3
([`cable`](../test/cable.test.js) test). A myelinated axon is regions of one axoplasm, each node
of Ranvier and each internode its own, with a port each: the nodes' gated, the internodes' a small
capacitance (myelin) and nothing else. The grid refines at every node's faces, and the spike jumps
node to node, arriving at each within 1 µs of a compartmental cable's prediction (the same test).
Each solution's `ports[k]` reports the gates at each node of the window, `gates[name][j]`,
and the voltage they follow, `Vm[j]`.

What a transient starts from. A cold start (`advance(model, null, …)` at a held voltage)
projects each region's `c0` with every plate uncharged, so the membrane starts at
$`V_m = 0`$ (but beside a contact that holds its φ), the gates at their $`x_\infty(0)`$, and it
repolarises through a whole transient: on a 2 cm squid cable, 30 ms leaves it 7 µV from rest, and
a spike started there arrives some 10 µs late; from 60 ms it moves less than 0.1 µV. Let it settle
100 ms before you measure. With the injecting end held at a current the null start is still the
`c0` written, numbers or profiles: its seeds, with that terminal pinned at its voltage at rest
(`diagnostics.start: 'seeds'`), which settles to −64.9964 mV on the same cable. Only where no
region's `c0` is written is a held current's null start the device at rest, `solve()`'s steady
state with that terminal open (`start: 'rest'`), and without pumps that is the run-down axon:
$`V_m`$ −50 mV at the contact to −11 mV at the sealed end, Na⁺ in and K⁺ out through every link. A
gated window can't overlap another port's gated or surfaced one.

### What a solution reports

Each solution's `ports[k]`, as the port has them:

| Field | Contents |
|---|---|
| `name`, `V` | the port's name and voltage |
| `flux[name]`, `current` | what it brings into the device: each species (mol/(m²·s)) and the current (A/m², the charging current included), totals through a [cross-section](#geometry) |
| `x[j]`, `area[j]` | with reactions or a capacitance: the window's node j (m) and the electrode's area per volume there (m²/m³) |
| `rates[q][j]` | reaction q's net rate at node j, forward positive (forward less backward, not a one-way rate), mol/(m²·s) of electrode (reaction first, then node) |
| `coverage[name][j]`, `bare[j]` | with a surface: each species' coverage θ, and the bare fraction θ₀ to full precision |
| `sigma[j]`, `charge` | with a capacitance: σ per area of electrode (C/m²), and the total the port's side holds |
| `gates[name][j]`, `Vm[j]` | with gates: each gate's fraction open, and the voltage across the capacitance that they follow (V) |

The arrays are typed (`Float64Array`), so `Array.from` them before mapping to anything but
numbers. The kit's [`polarization()`](kit.md#polarization-curves-an-evans-diagram) gives each reaction's rate at a spot of the
electrode with its level moved, an Evans diagram.

## Terminals

The two contacts and every port are the device's terminals, named `left`, `right` and by each
port's `name`. Each is driven on its own:

```js nocheck
contacts: {
  left: { V: 0, ... },               // held at a voltage
  right: { I: -2, ... },             // driven by a current into the device, A/m² (I: 0 is open circuit)
},
ports: [{ name: 'ref', I: 0, ... },  // a reference electrode: no current, its voltage read off
        { name: 'wire', V: 0, R: 1e-3, ... }], // a source V behind a series resistance R (Ω·m², or Ω with a geometry)
```

- **`V`**: the terminal's voltage, the shift of its outside phase's ladder, as the voltage of
  its `terminal` species (a gate's is its own metal's electrons). Neither `V` nor `I` given
  means `V: 0`.
- **`I`**: the current into the device through this terminal (conduction plus displacement);
  the voltage floats and is solved for.
- **`V` and `R`**: a source behind a resistance, $`I = (V - V_{\mathrm{terminal}})/R`$.

At least one terminal must be held at a voltage, or the device's overall level floats, and if
one is driven by a current, a held one must pass current (a closed end held at a voltage fixes
nothing). Each part of the device cut off from the rest electrostatically (by neutral faces that
nothing charged crosses, nor a reaction moving charge) needs an anchor of its own, and a port
anchors one only held at a voltage: driven by a current (a reference electrode at `I: 0`), its
voltage floats with that part's φ, so it reads the part's level only where something else holds
it. In
steady state the terminal currents sum to zero. A contact can be driven by a current only if
something passes it (a linked species, or a gate's displacement).

**Waveforms.** `V` and `I` can be piecewise linear in time:
`{ t: [0, 1, 2], values: [0, 0.5, 0], repeat: true }` (s and V, or s and A/m²), constant beyond the
points, or periodic with period $`t_{\mathrm{last}} - t_0`$ when `repeat` is set: a triangle wave is a
cyclic voltammogram. A **step** is two points at one time,
`{ t: [0, 1e-3, 1e-3], values: [0, 0, 0.5] }`, and a repeating waveform whose last value differs
from its first jumps back each period (a sawtooth); a square wave is steps both ways. Write a jump
as a step rather than as a very fast ramp, which the time-step control has to resolve. A time step
ending at t sees the sources as they are just before t (so it ends on a jump's near side, and the
next step carries the jump); `solve()` and `impedance()` use the values at the present time, after
any jump there. `advance()` lands on every breakpoint and restarts its time stepping there. A
device's time starts at 0 when it's made, and waveforms are read against it: `solve()` doesn't
advance it, `advance()` and `step()` do.

## Grid

`{ hmin, hmax, ratio = 1.2, minCells = 8 }`, per device, overridable per region. With no grid
options at all (`grid: {}`, or options set to `undefined`, give none), each region is graded from `hmin` = 1/1000 to `hmax` = 1/20 of its length; given any,
those defaults are off, so `ratio` or `minCells` alone give uniform cells of length/`minCells` (a
`ratio` with neither `hmin` nor `hmax` is warned of). Cells grow
geometrically from `hmin` at both ends of each region up to `hmax`, scaled to fit exactly
(`hLeft` and `hRight` set one end's size instead, for a region fine at one end only). Each
region boundary becomes a pair of nodes at the same x, one per side. The grid is never refined
automatically. If a double layer that the model resolves is coarser than the local Debye
length, the solution's `warnings` say so. That's a floor, not an accuracy: a strongly polarised
layer screens over its local length (counter-ions piled up at the wall: 0.5 nm at 1 V on
0.1 mM, where λ_D is 30 nm), and σ to ~1% wants cells a few times finer than that (0.3 nm cells
there left σ 0.7% high, without a warning). Halve `hmin` and compare, and lower `ratio` too (with `hmin` and `hmax` given): where a
rate changes sharply across graded cells (SRH generation across a depletion layer), the error follows
the grading, not `hmin` (a reverse-biased diode's current was 0.6% low at ratio 1.2 and 1 nm, 1.0%
high at 0.25 nm, and 0.02% off at ratio 1.05 with either). `check()`'s grid item refines the grading too.

Grade the grid toward wherever a profile is steep: double layers, and electrodes where a species
is depleted. Near a limiting current the depleted species' profile is steep in a thin layer at
the electrode, and a uniform grid there overshoots: a 100 µm silver nitrate cell on 100 uniform
cells exceeds the limiting current by 1.4% at 0.5 V, while `{ hmin: 10e-9, hmax: 2e-6 }` stays
within 0.1% with as many nodes. Where a species carrying the current is steep across a region's
end cells in this way, the solution's `warnings` say so, with a rough estimate of the excess.

A homogeneous reaction feeding an electrode (a CE mechanism) works within its reaction layer,
$`\sqrt{D/k}`$, which wants cells of a third of it for ~0.5% and a tenth for ~0.1% (20% off at
ten times that, unwarned).

Past a limiting current, the depleted layer at a membrane or an electrode is nanometres thick,
and anything that happens in it (water splitting, say) needs cells a fraction of that: a bulk
water-splitting reaction at an ion-exchange membrane gave 2.7 times the limiting current on
50 nm cells and 1.03 times on 0.2 nm ones. Only `check()` catches it.

In a transient, a diffusion layer grows from the electrode as $`\sqrt{Dt}`$, through cells up to
`hmax` wide, and nothing warns while they're coarse: give `hmax` a small fraction of
$`\sqrt{Dt}`$ at the earliest time that matters. In a chronopotentiometry run, cells half
$`\sqrt{D\tau}`$ wide put the surface concentration 0.5% off, a fifteenth 0.06% (the error goes
as $`h^2`$).

## Geometry

A device is planar unless it says otherwise: a slab whose cross-section $`A`$ is 1 m², so every
current, flux, amount and charge reads per m². With `geometry`, the cross-section varies along x,
and the conservation laws hold for totals through it: a box holds $`\int A\,dx`$, and what crosses
a face is the flux there times $`A`$ there.

```js nocheck
geometry: { type: 'spherical', r0: 10e-6 },   // shells, r = r0 + x: a microelectrode of radius r0
geometry: { type: 'cylindrical', r0: 0 },     // a wire or fibre from its axis (per metre of length)
geometry: { area: { x: [0, 1e-3], values: [3e-6, 1e-7] } }, // A (m²) against x: a film thinning, a pit
```

This is how radial problems become 1D, with the right $`1/r^2`$ (or $`1/r`$) in every divergence and in
Gauss's law, without writing them out. The finite volumes integrate over shells, so conservation
is exact as in a slab. Each segment's transport is weighted by its length over $`\int dx/A`$, which
makes steady diffusion between two nodes exact for any $`A(x)`$ (the $`1/r`$ and $`\ln r`$ profiles
on any grid). Where $`A`$ vanishes at an end (a sphere's centre, `r0: 0`), the segment takes $`A`$ at
its middle, and nothing passes the end, so a contact there holds no level or $`\phi`$ (an
equilibrium link, a bath, or a pinned, bulk or capacitive law is refused): leave it out. Only an
end may have $`A = 0`$. Flow (`velocity`) is for
planar devices.

With a cross-section, the solution's currents, contact and port fluxes, terminal currents and
`charge` are totals (A, mol/s; per metre for cylinders), and so are `I` drives, a series `R`
and the impedance (Ω, not Ω·m²). Face laws,
rates, `interfaces[f].N` and `D`, and concentrations stay per area or per volume. Validated against
steady diffusion to a sphere and a cylinder (exact), Cottrell's transient with the spherical term,
uptake by a sphere filling from its surface, and Debye–Hückel screening around a charged sphere
(test/geometry.test.js).

## Using a device

```js nocheck
const dev = new Device(def);
const sol = dev.solve();                      // steady state (or equilibrium)
dev.set({ contacts: { right: { V: 0.3 } } }); // deep-merged change; the state is kept as a warm start
dev.set({ ports: { gate: { V: 0.2 } } });     // ports patched by name (an array replaces them all)
const sol2 = dev.solve();
const tr = dev.step(1e-6);                    // one backward-Euler step (auto-subdivided if needed)
const tr2 = dev.step(1e-6, { method: 'bdf2' }); // second-order BDF2 once a previous step exists
const run = dev.advance(1e-3, { tol: 1e-3 });  // adaptive steps to t = 1 ms
const frame = dev.advance(t1, { budgetMs: 8 }); // …or as far as 8 ms of compute allows
const Z = dev.impedance([1, 10, 100, 1e3]);    // small-signal impedance about the steady state
const now = dev.solution();                   // snapshot of the current state
```

- `solve(opts)` finds the steady state from the present one, without advancing time:
  [solve()](#solveopts).
- `step(dt, opts)` advances the transient by dt seconds: [step()](#stepdt-opts).
- `advance(tEnd, opts)` integrates adaptively to the absolute time `tEnd`, with variable-step
  BDF2 under error control, and returns the solution there with a `trace` of every accepted
  step: [advance()](#advancetend-opts).
- `impedance(frequencies, opts)` solves the steady state and linearises about it:
  [impedance()](#impedancefrequencies-opts).
- `set(patch)` changes the definition, keeping the state where it can: [set()](#setpatch).

For example, a silver nitrate cell between silver electrodes: its impedance spectrum, then the
current transient after a voltage step.

```js
import { Device } from 'driftlet';

const electrode = (V) => ({ V, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' });
const dev = new Device({
  species: [
    { name: 'Ag+', z: 1, cRef: 1000 },
    { name: 'NO3-', z: -1, cRef: 1000 },
  ],
  materials: { water: { epsr: 0, species: { 'Ag+': { D: 1.65e-9, mu0: 77.1e3 }, 'NO3-': { D: 1.9e-9, mu0: -111.3e3 } } } },
  regions: [{ material: 'water', length: 20e-6, c0: { 'NO3-': 10 } }],
  contacts: { left: electrode(0), right: electrode(0) },
  grid: { hmin: 10e-9, hmax: 0.5e-6 }, // graded: fine at the electrodes, where Ag⁺ depletes
});

const { f, Z } = dev.impedance([0.01, 1, 100, 1e4]);
f.forEach((fk, k) => console.log(`${fk} Hz: Z = ${Z.re[k].toExponential(3)} ${Z.im[k].toExponential(3)}i Ω·m²`));

dev.set({ contacts: { right: { V: 0.05 } } });
const run = dev.advance(1, { tol: 1e-3 }); // one second, adaptively
console.log(`${run.steps} steps; I(0.01 s) ≈ ${run.trace.current[run.trace.t.findIndex((t) => t >= 0.01)].toFixed(1)} A/m², I(1 s) = ${run.current.toFixed(2)} A/m²`);
```

### solve(opts)

The steady state (or equilibrium), from the present state, without advancing time. A solve that
fails reports the state it failed in, then leaves the device as it was before it. A solve that
spends its wall-time budget reports the restored state from before the attempt.

| option | default | what it does |
|---|---|---|
| `maxSteps` | 80 | time steps per pseudo-transient ramp, where the steady equations can't be solved directly (a whole number ≥ 1) |
| `tol` | 1e-11 | the largest potential change, in thermal units, that ends a ramp of giant steps (a positive number) |
| `continuation` | `true` | `false`: Newton from here and the pseudo-transient ramp only, no ramp of the contacts' voltages |
| `budgetMs` | `Infinity` | wall-time budget for the steady solve, in milliseconds (a non-negative number) |

Notes:

- **Budget spent.** Even at `budgetMs: 0`, if the solve needs Newton, it runs at least one full
  call to the Newton solver. It checks the clock before further rounds, ramp steps and
  continuation stages, so a round and the final readout can take the call over the budget.
  If the budget stops further work, the result has
  `converged: false`, `budgetSpent: true` and a warning with the elapsed time. The device rolls
  back to its starting state and a later `solve()` starts again from there. A solve that finishes
  before needing another check returns its usual result.
- **What it keeps.** If every species is fed by a contact, it solves the steady equations
  directly. Otherwise conserved amounts are kept exactly: blocked species, reactive moieties,
  and whatever a terminal driven at no current is the only way into (a closed battery at open
  circuit keeps its charge, the state of charge it holds when the solve begins; a gate left
  floating keeps the charge on its capacitance).
- **A terminal that only stores has no steady state.** Driven at any other current, such a
  terminal only stores what comes in (a host filling, a capacitor charging), and the solve says
  so at once. Where several terminals driven by currents feed one closed pool (two electrodes
  cycling one redox couple, a contact and a port passing K⁺ in and out), it's their net feed that
  stores, each current weighted by what it carries into the pool; a net feed under 1e-12 of the
  currents feeding it is taken as zero, and the pool keeps what it holds (any larger one is
  refused, as storing).
- **Where a direct solve fails, it ramps.** At a bias, it ramps the contacts' voltages from where
  they were last solved (the left one first, where it moved), or from level terminals on a cold
  start; with generation reactions (below), it ramps their rates up from nearly nothing.
- **A current drive is found by a march.** A terminal driven by a current (open circuit, say) is
  held at a voltage instead, the voltage marched until the current crosses its target (in
  shorter strides past a held solve that fails), and floated from there. If 20 V either way
  brings no crossing, the solve fails with a warning giving the ranges of voltages and currents
  the held solves passed, and why: past a limiting current, where the current stopped nearing
  its target, or a crossing further out than 20 V, where it was still nearing it at 20 V at a pace
  that would get there (an ohmic drop of more than 20 V, say, with where that pace passes it:
  solve it held near there, then drive it).
- **Out of steps while settling**, where something slow is relaxing (a reaction, a link), the
  warning says so and gives the `maxSteps` that lets it finish.
- **Converged, but warned.** A converged steady solve whose terminal currents don't add up, by
  more than they're known to, is warned of (a floating terminal's current is its circuit's,
  exactly, and the device carries it only to Newton's tolerance; behind a resistance small
  enough that the circuit's own reading is the rougher, the fluxes' is reported). So is a
  floating region the solve couldn't balance. Part of the device is then held only weakly and
  may be at the wrong level: check it against a long `advance()`, or a solve swept there in
  steps.

### step(dt, opts)

One transient step of dt seconds, halved internally where Newton needs it (`substeps` in the
result says into how many pieces).

| option | default | what it does |
|---|---|---|
| `method` | `'be'` | backward Euler, or `'bdf2'`: second order once a previous step exists |

Notes:

- **It doesn't land on a drive's breakpoints** (`advance()` does): it reads each drive at the
  step's end alone, so a breakpoint inside a step is crossed unlanded, a pulse inside one step
  missed whole, its charge lost. It says so in `warnings`, naming the terminal and the time. A
  jump inside a step is first order under either method, and BDF2 restarts at a breakpoint a
  step begins on.
- **After a jump at a step's start** (a `set()` of a drive, or a waveform's edge), the first
  step is backward Euler, and its current carries the jump's charge (the geometric capacitor's
  εΔV/L, a gate's C·ΔV) over dt. A BDF2 step after it differences from the state just after the
  jump, so its current is the rate alone: a resistor's σΔV/L. A transient much faster than the
  steps is a limit. It is over by the first step's end, but BDF2 reads its charge into the second
  step's current, ω²/(1+ω) of it over dt₂ (a pn diode's junction, charging in a nanosecond after
  a 10 mV step: +1.08 A/m² on a second 1 µs step, where −2.44e-4 is right and backward Euler
  reads −2.54e-4). Take that step with backward Euler, resolve the transient, or use
  `advance()`.
- **dt is a duration**: a negative, infinite or non-number one is refused, and a NaN or 0 does
  nothing and says so in `warnings`.
- **Its solution has no `trace`.** For the charge a terminal passes, read a stored charge (an
  interface's `D`, a port's `charge`), or use `advance()`, whose trace has each terminal's.

### advance(tEnd, opts)

Adaptive, variable-step BDF2 from the device's present state to the absolute time `tEnd`,
landing on it exactly. It returns the solution there, with `done` (whether `tEnd` was reached),
`rejected` (steps) and a `trace` of this call's accepted steps. (A first step, from a start or
after a breakpoint, is taken as two halves: it counts once in `steps`, and both halves are rows of
the trace, the first's carrying what passed in it.) Each note below names what it is about, so
that a search lands on a whole fact.

| option | default | meaning |
|---|---|---|
| `tol` | 1e-3 | local error per step, in thermal units of every potential ($`\phi`$ and each $`\bar\mu/RT`$): roughly 0.1% in concentrations per step |
| `dt0` | the last call's step, else 1e-4 of the interval | the first step |
| `dtMax` | none | the longest step, and so how finely `trace` and `probes` sample |
| `budgetMs` | none | return after this much wall time, with `done: false` (each call makes at least one attempt) |
| `maxSteps` | 100000 | stop there, with a warning saying so |
| `method` | `'bdf2'` | or `'be'`, backward Euler |
| `probes` | none | what to record inside the device at each accepted step (below) |

| `trace` field | what it holds, per accepted step |
|---|---|
| `t` | the time the step ended at |
| `current` | the right contact's, toward +x, as `sol.current` |
| `charge` | the charge the right contact has passed, toward +x: a running total (below) |
| `voltage` | the right contact's minus the left's: what a meter between the terminals reads, which at a bath is its reference's level, not $`\phi`$ |
| `terminals[name]` | `{ V, current, charge }` arrays for every terminal, the ports' too, as `sol.terminals` reads them (current and charge into the device) |
| `probes[k]` | probe k's readings |

Notes:

- **`tEnd` is absolute.** A solution's `time` is where the device is, so a further dt is
  `advance(sol.time + dt)`. A NaN does nothing, and its `warnings` say so; `Infinity` is an
  error (the long-time limit is `solve()`).
- **`tol` is absolute, in thermal units, and local.** Each step may err by `tol` ×
  $`V_T`$ (25.7 mV at 298 K) in every potential, so a small signal is followed only to about
  $`\mathrm{tol}\,V_T/\Delta V`$ of itself, and a current, a rate of change, worse: a decay's
  tail below that is noise, of either sign. To read a tail at $`e^{-n}`$ of its peak, after a
  step of $`\Delta V`$, give $`\mathrm{tol} < e^{-n}\,\Delta V/(80\,V_T)`$ (for 5 mV to 5 RC,
  1.6e-5).
- **The step size carries over between calls**, so an animation can call
  `advance(tNext, { budgetMs })` once per frame. A `dt0` given to a later call wins, say after
  a `set()` makes the first instants fast.
- **A trace's charge is in `charge`, not a sum of its currents.** `trace.charge` and each
  `terminals[name].charge` are running totals (C/m², or C through a cross-section) of what the
  terminal has passed into the device, integrated as the steps integrate a stored charge. The
  difference between two points is what passed between them. Where the device stores it (a
  double layer charging), that's the stored charge's change exactly, under either method; where
  it passes through (a resistor, an electrode fed by a bath), it's the steps' quadrature of the
  current, whose error each step keeps within `tol` of what the terminal has passed since the
  drives' last breakpoint (so to about `tol` under BDF2, and, first order, nearer
  $`\sqrt{\mathrm{tol}}`$ under backward Euler). Either way the terminals' charges sum to what
  the device stored. Only differences mean anything: the total counts from the device's making,
  and a steady solve passes none. Each point's current is the method's rate at the step's end:
  under BDF2 not the step's mean, so a sum of current × step misses (a double layer's RC
  charging, 9% at the default `tol`), and a trapezoid adds half the step after each jump
  besides.
- **`probes: [{ x, species, quantity, region }]`** read inside the device, as `trace.probes[k]`
  beside `trace.t`: a species' concentration (`quantity: 'c'`, the default, mol/m³) or species
  voltage (`'V'`), or $`\phi`$ itself (`'phi'`, no species), linearly between the nodes around
  `x` (at a face, the side where the species is; where both sides have it, `region` says
  which). That's what a detector at `x` sees. A concentration in a metal reads NaN, as `sol.c`
  does there (a metal has a level, `'V'`, but no concentration of its own).
- **`probes: [{ interface: f, species }]`** read a species' flux through a face (mol/(m²·s),
  toward +x, as `interfaces[f].N`): what crosses by its links, not what its reactions make or
  take (that is `interfaces[f].made`, and shows in the flux of the segment beside the face,
  `sol.flux`). `{ interface: f, gate }` reads a gate's fraction open.
- **Probes read at accepted steps**, which grow as a transient slows: give `dtMax` to resolve a
  signal in time.

Measured (newest first; a new caveat goes here, with its date):

- **A small step's tail** (9 Nov 2026): a double layer (blocking gold, 10 mM NaCl, RC = 1.5 µs)
  stepped by 5, 50 and 250 mV erred in its current by 3 to 8 × $`\mathrm{tol}\,V_T/\Delta V`$
  of the peak, against a run at `tol: 1e-6`; at the default `tol` the 5 mV step's current was
  wrong in sign past 5.4 RC. At the `tol` above, it was within 8% to 3 and 5 RC at all three.
- **The charge sum under BDF2**, the same 5 mV step (9 Nov 2026): Σ current × step came 22%
  short at the default `tol`, 5% at `1e-5`, exact under `'be'`; `charge` equals the stored
  charge to 1e-9 under either method (test/transient.test.js).
- **A trapezoid of the trace** counted a 1 ms current pulse 2.8× over.

### impedance(frequencies, opts)

Solves the steady state, then linearises about it: $`Z(f) = \delta V/\delta I`$ in Ω·m² at one
terminal, with I into the device.

| option | default | what it does |
|---|---|---|
| `terminal` | `'right'` | the terminal measured: its input impedance, whether it's held or driven by a current |
| `profiles` | `false` | `true`: each frequency's complex profiles too (below) |

| result field | what it holds |
|---|---|
| `f` | the frequencies, Hz |
| `Z` | `{ re, im }`, Ω·m² |
| `relError` | each Z's estimated error relative to $`\lvert Z\rvert`$: the round-off's (in the current, and the solves' residuals), not the grid's, and cautious: it can exceed the true error many times |
| `warnings` | the steady state's, and one where a Z isn't resolved or Re Z is under a tenth of its error, relError·$`\lvert Z\rvert`$ |
| `profiles[k]` | with `profiles: true`, frequency k's `{ phi, mu: {name}, c: {name} }`, each `{ re, im }` at the nodes (`NaN` where a quantity doesn't exist), per unit excitation: a volt, or an A/m² where the terminal is driven by a current |

Notes:

- **The other terminals keep their drives**: held ones at AC ground, driven ones open. So at
  least one other must be held for the current to return; with every other one driven, the
  impedance is infinite, and an error says to measure at a driven one.
- **A driven terminal is measured about the state its drive holds**: solve() it held, then set
  its I, solve(), then impedance().
- **A terminal behind a resistance can't be the one measured**: the resistance belongs to the
  external circuit.
- **The grid must resolve how far the signal reaches, and nothing warns of it.** In a porous
  electrode, $`\sqrt{\kappa/(\omega C a)}`$; at an electrode, the diffusion length
  $`\sqrt{2D/\omega}`$ at the highest frequency; and a double layer's capacitance wants cells
  well inside its Debye length (the warning about unresolved double layers starts only at
  $`\lambda_D`$).
- **An unresolved Z** is one with an error over 1%: far below a capacitive device's relaxation,
  almost no current flows, and what does is lost to round-off.
- **The profiles show the response's shape, not its current, where that's nearly a uniform
  shift** (an electrolyte at its open circuit, at low frequency: every level moves by nearly the
  same δμ̄, and the current is the slope of what's left). Z reads the shift and the rest apart;
  a current rebuilt from the published profiles across a cut lost that, and came out 24% off
  where Z was right to 1e-9. Read the current from Z.

Measured:

- **A porous electrode's cells**: of 2 µm against a 3.4 µm depth, Z 7% off, falling as the cells
  do.
- **A port's window edges** falling mid-cell, on a grid coarser than the diffusion length, moved a
  faradaic C 17%.
- **A double layer's cells**, 0.1 M NaCl: hmin λ_D/2.4 read C_dl 2.1% low, 0.1 nm 0.5% low, 0.05
  nm to 5e-4.

### stability(opts)

Is the steady state just solved one the device would stay in? `stability()` linearises the
time-dependent equations about it, under the device's own drives (a held terminal stays held, a
driven one keeps its current, a resistance keeps its R), and looks for the modes that decay
slowest or grow: $`\delta x \propto e^{\lambda t}`$, $`-J v = \lambda M v`$, with $`J`$ the steady
residual's Jacobian and $`M`$ the storage's. It analyses the state the device holds, without
solving again, so it keeps the branch `solve()` found: call `solve()` first.

```js
import { Device } from 'driftlet';

// A neutral species in a closed layer, 8 cells: its amount is conserved (taken out), and the
// slowest mode left is the discrete diffusion mode, −4D sin²(π/2N)/h² = −9743.4 /s.
const dev = new Device({
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { d: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
  regions: [{ material: 'd', length: 1e-6, c0: { X: 1 } }],
  grid: { hmin: 1.25e-7, hmax: 1.25e-7 },
});
dev.solve();
const st = dev.stability(); // { verdict, modes: [{ re, im, error, residual }], window, reason, ... }
console.log(st.verdict, st.modes[0].re.toFixed(1)); // => no growing mode found, -9743.4
```

| option | default | what it does |
|---|---|---|
| `shifts` | a few, log-spaced over the device's own rates | real shifts σ (1/s, > 0) to search near: each finds the modes nearest it |
| `frequencies` | none | f (Hz) for shifts on the imaginary axis, $`2\pi i f`$: for an oscillation (a Hopf pair) hidden behind slower real modes |
| `modes` | 8 | how many of the rightmost modes to return |
| `profiles` | `false` | `true`: each mode's shape, `{ phi, mu: {name}, c: {name}, termV }`, complex at the nodes |
| `kBar` | 10 | how many error bars Re λ must clear to count as growing (or decaying) |
| `debug` | `false` | `true`: the matrices and the directions removed, as plain arrays, for checking by another route |

| result field | what it holds |
|---|---|
| `verdict` | `'unstable'`: a verified mode with Re λ above kBar error bars. `'neutral within resolution'`: none grows, but one is within kBar bars of 0. `'no growing mode found'`: every mode found decays, within `window`. `'undecided'`: the method couldn't tell, and `reason` says why |
| `reason` | the verdict in words, with the window searched |
| `modes` | the verified modes, rightmost first: `re` (1/s), `im` (rad/s), `error` (1/s, from the round-off and the residual, by the left eigenvector), `residual` |
| `window` | `{ rLo, rHi, omegaHi }`: the growth rates and frequencies the shifts reached |
| `deflated` | the directions taken out before the search: conserved amounts, a floating terminal's charge, a node's local invariants |
| `drift` | how far the state is from steady for the time-dependent equations (thermal units): past 1e-5, `undecided` |
| `warnings` | the steady state's, and the search's own (a shift whose solve wasn't accurate, say) |

Notes:

- **There's never a bare "stable".** `'no growing mode found'` is a statement about the modes the
  shifts reached: one growing faster than `window.rHi`, or an oscillation above `window.omegaHi`
  (0 with real shifts alone), wasn't looked for. A Hopf pair behind many slower real modes
  wants `frequencies` near its own.
- **`'undecided'` is an answer**: the state isn't steady for the time-dependent equations (a
  `solve({ tol })` stopped early), a conserved amount couldn't be taken out, a growing candidate
  was found but couldn't be verified, or the lowest shift's solve wasn't accurate. Around 1–2%
  of random devices, more for semiconductors with extreme doping.
- **A zero mode isn't growth**: an amount nothing exchanges, or a neutral direction the device
  has (a floating island's charge, say), comes out as `'neutral within resolution'` where it
  isn't one driftlet knows to take out.
- **Linear and local**: a state that decays from small kicks can still be left by a large one (the
  space-clamped squid axon at 9 µA/cm², below its Hopf current, fires from a 5 mV kick).
- **The modes are the discretised model's**: a sub-grid diffuse layer on an edge cell narrower
  than its exclusion has modes growing at ~1e9 /s that the resolved layer doesn't (a transient's
  solution warns of it, above).

Measured (test/stability.test.js):

- **Hodgkin–Huxley** space-clamped, HH's own reversal potentials: the rest's pair crosses at
  9.7–9.8 µA/cm², ω 586 rad/s, against 9.7754 by HH's ODEs; growth against a kicked `advance()`
  to 1e-3 /s.
- **RC**: −1/RC exact to 1e-12 relative, also at a face capacitance of 1e16 F/m².
- **Diffusion** in a blocked layer of N cells: $`-4D\sin^2(n\pi/2N)/h^2`$ to 1e-15, n = 0 taken out.
- **A peaked Fe³⁺/Fe²⁺ cell** under a current drive: its falling branch grows at +150.65 /s,
  against a kicked `advance()` to 0.1%; the same branch held at a voltage decays. (Those are the
  numbers of the test's grid, which leaves the double layer unresolved and says so in a warning;
  the check is the eigenvalue against a kicked run on the same grid, not the cell's physics.)
- **Blind**: about 4,000 random devices from driftlet's generators, each `'unstable'` confirmed by
  a dense solve beside λ and a kicked step: none was a false alarm.

### branch(opts)

Walks the device's steady state along one terminal's drive (`V` or `I`, whichever that terminal
carries) toward `to`, and says at each point whether the device would stay there. Where an I–V
curve folds back on itself, the way an S-shaped or N-shaped curve does, sweeping the drive with
`solve()` jumps off the edge. `branch()` steps along the curve's own length instead (pseudo-arclength
continuation in state and drive together), so it goes round the fold and back along the far side.
Each point carries the verdict of `stability()` there, and the trace lists where stability is
gained or lost: folds, where the curve turns back, and Hopf points, where the device starts to
oscillate. Call `solve()` first. The device is left at its starting state and drive.

```js
import { Device, units } from 'driftlet';
import { build, layer, ohmic, semiconductor } from 'driftlet/kit';

// A silicon pn diode swept from 0 to 0.4 V: no fold, every point decays under voltage drive.
const dev = new Device(build({
  T: 300,
  library: [semiconductor('Si')],
  stack: [
    ohmic(0),
    layer('Si', units.um(1), { donors: units.perCm3(1e16) }),
    layer('Si', units.um(1), { acceptors: units.perCm3(1e16) }),
    ohmic(0),
  ],
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(5), hmax: units.nm(100) },
}));
dev.solve();
const br = dev.branch({ terminal: 'right', to: 0.4 });
console.log(br.end.startsWith('reached to'), br.events.length, br.points.at(-1).stability.verdict); // => true, 0, no growing mode found
```

| option | default | what it does |
|---|---|---|
| `terminal` | `'right'` | terminal name (`'left'`, `'right'`, or a port name); traced in that terminal's own drive kind (`V` or `I`) |
| `to` | required | target value of that terminal's drive (V, or A/m² / A in current mode) |
| `step` | automatic | maximum drive step `|Δp|` per continuation step |
| `maxSteps` | 200 | maximum continuation steps (so up to `maxSteps + 1` points) |
| `voltageBound` | 20 | maximum voltage excursion `|V − V_start|` (V) on any floating terminal before stopping |
| `budgetMs` | `Infinity` | wall-time budget in ms (unlimited never reads the clock; finite is checked across Newton rounds, stability shifts, and event bisection) |
| `stability` | `true` | `true` (or a `stability()` options object): run full `stability()` at every point; `false` skips stability marking |
| `solutions` | `false` | `true`: include the full `Solution` at each point (`pt.solution`) |

| result field | what it holds |
|---|---|
| `terminal` | name of the continued terminal |
| `kind` | `'V'` or `'I'` (the terminal's drive kind) |
| `points` | `[{ drive, terminals: { name: { V, current } }, stability?: { verdict, rate, im, error, reason, checked? }, solution? }, ...]` (always holds at least the start point; `checked: false` only when `budgetMs` ran out before point 0's `stability()` finished) |
| `events` | `[{ kind: 'fold' \| 'hopf' \| 'stability mismatch', drive, terminals, omega?, between: [k, k+1], located?, note? }, ...]` |
| `end` | why the trace stopped, in plain words: reached `to`, returned to starting drive after a fold, left a voltage bound, `maxSteps`, budget spent, continuation failure, or refused (with why) |
| `warnings` | the starting steady state's warnings plus any continuation caveats (e.g. frozen waveform drives) |

Notes:

- **A mark is for the drive as held.** One curve can be stable everywhere under voltage drive
  and have an unstable stretch under current drive. A $`\mathrm{Fe^{3+}/Fe^{2+}}`$ thin-layer cell
  whose current peaks at −108.12 A/m² (V = −1.1222 V) on its test's grid is that (−87.7 A/m² at
  −1.132 V once the grid resolves its double layer, which the coarse grid's warning says it
  doesn't): driven by current past the peak,
  the trace turns the peak as a fold and comes back along the far branch, where one real mode
  grows; held at a voltage, the same far branch is stable. Behind a series resistance R, the
  folds sit where the load line $`U = V + R\,I`$ (I the terminal's current as reported) touches the curve.
- **How events are found.** A fold is where the drive turns back. It is located on the arc
  between two points, and reported only once the accepted points' own drives turn back past
  round-off, so a curve that is merely flat gets none. If the trace ends right after a fold's step
  (at `maxSteps`, `voltageBound` or `budgetMs`), the fold is kept only if its located drive lies
  beyond both of its step's points, with a `note` that no later point confirmed it. A Hopf point
  is where a complex pair of modes crosses into growth, located on the arc, with `omega` in
  rad/s. Positions are relative to the drive's own scale, so drives in A over small areas, or a
  far `to`, lose no accuracy. An event that `budgetMs` cut short says `located: false`, with a
  `note`.
- **When the marks and events disagree, it says so.** Across a fold one real mode must change
  sign. Across a Hopf point, a pair. `branch()` counts the growing modes at each end of every
  step, and a step whose count changes with no event to explain it, or that ends on an
  `'undecided'` mark, is halved until the cause is found. If halving runs out first, the trace
  carries on and lists a `'stability mismatch'` event at that step rather than staying silent.
- **What it can miss.** With `stability: false` there are no counts to check, so an S whose two
  folds are narrower than one step can be stepped over. With marks on, a mode within its error
  bar of zero isn't resolved, and a window of instability that no listed mode shows at either end
  of a step can still be missed. Give a smaller `step` where it matters.
- **Each point is checked at its stated drive.** A point is accepted only once the state's update
  and the drive's are both converged, the drive's relative to its own local scale, so the
  tolerance doesn't depend on how far `to` is. The driven terminal's own equation must hold
  there too, and on a two-terminal device the two currents must balance.
- **Honest stops.** If the curve can't be followed further at the smallest stride (a singular
  Jacobian, a wall in the model), the trace stops, and `end` says where, and that `solve()` may
  carry on from there. It never hops to another branch to keep going. A trace that turns a fold
  and comes back through its starting drive stops there (`returned to starting drive … after
  fold`), so the points stay between the start and `to`.
- **Non-destructive.** The device's state, drives and learned solver history are restored bit for
  bit on return, even when `budgetMs` runs out or an option throws.

### set(patch)

Merges plain objects deeply into the definition (arrays are replaced; ports are patched by name,
and an array of them replaces them all), keeping the state where it can. A few things are replaced
whole rather than merged, since their keys are their own: a drive (`V`, `I`: a waveform), a
contact the kit wrote (`ohmic()`, `bath()`: `set({ contacts: { left: bath(c, 'Cl-') } })` is that
contact, with nothing left of an Ag/AgCl bath before it), and a link or a φ law given with its
`type`.

Notes:

- **A contact given `V` or `I` drops the other** (and given `I`, any series `R`):
  `{ contacts: { right: { I: 0 } } }` switches it to open circuit, whether it was held or behind a
  resistance. Given `V` alone, a terminal behind a resistance stays behind it: `{ V, R: undefined }`
  takes the resistance off (`R: 0` and `null` are refused, and `undefined` doesn't survive JSON,
  so a worker's patch says it this way in JavaScript).
- **Drives alone are cheap.** A patch that changes only the terminals' drives (`V`, `I`, `R`)
  updates them in place, keeping everything else.
- **Anything else rebuilds the device**, carrying the state over by what each value means: a
  region by its name (by place where it has none, or was renamed: as many regions as before, the
  same index; a name given twice counts as none), a node by where it sits along its region, a
  species by its name, a face by the regions on its two sides (in order: a device mirrored has new faces,
  which start at rest), a face's reaction by its participants, a gate or a surface species by its name, a surface by its port (or face), a
  terminal by its name. What has no match starts from its own start (its region's `c0`, a gate at
  rest, a coverage at `theta0`), and a region that had a state and gets none says so in the next
  solutions. A node that nothing changed is carried bit for bit. A change of the species (by name
  and charge) restarts the device from its regions' `c0`, its clock carrying on.
- **What's carried is physical**: concentrations, φ, coverages, gates, a face's fluxes and rates,
  a double layer's charge, a metal's current. Each is written back through the new definition, so
  a new `T`, μ°, `cRef` or statistics (a lattice's `cMax`, a model added or taken away) moves no
  concentration; a double layer whose law changed (`T`, its ε) keeps its charge, its drop
  adjusting; a surface whose capacity changed keeps its adsorbed amount (its new sites empty; refused where
  it no longer fits: a change of capacity mid-run is a modelling convenience, a slider, not a
  process, and a roughened electrode is its area); a
  plate or port at no current keeps its charge through a new capacitance (its voltage moving), and
  across a new geometry a terminal's stored and passed charges scale with its area (a contact's,
  a port's electrode; a port's stored charge node by node, its charge per area of electrode kept
  where the cross-section varies), so the terminals' charges still add up.
- **On a new grid** each species follows the profile Scharfetter–Gummel takes within each old cell
  (its drift, grading, flow and cross-section included, in logarithms), coverages and gates
  linearly within their own window (a window moved at the same width carries them with it; one
  widened keeps them where they were, its new part at its start). A node is placed by its fraction
  of its region's length, so a region resized upstream doesn't shift the one after it. Each closed
  amount, the surfaces' too, is held exactly; `solution()` shows that state, unsolved, until the
  next `solve()` or step.
- **A strictly neutral region (ε = 0) starts every step neutral**: each node's ions, fixed charge,
  ports' charges and the face's or contact's displacement its box holds summing to zero, as the
  step's own Gauss row has them (one owner, src/neutral.js). Each node gets there by its potential
  at the levels carried (the levels are what an open solution holds, and the potential is what
  neutrality makes of them), solved together with each closed amount and each floating capacitor's
  charge in one Newton solve. So a face's D or a held gate's charge lands where a fresh solve on the
  new grid has it (to 4e-9 of a face's D, in a sealed cell regridded mid-transient), and each held
  capacitor's start charge (a gate's, a capacitive contact's) is read off that state, at its old
  drive. A drive changed in the same `set()` is the next step's to pass, as a drive changed alone is.
- **A capacitor's hardware changed** (a gate's capacitance, window or electrode area; a gate added
  or taken away; a capacitive contact's C or zeroCharge) over a strictly neutral region: the
  concentrations under it can't move in an instant, nor can its charge, so both are kept, a new gate
  (or a window's new part, new membrane) starting uncharged, and the potential under it jumps until
  each box is neutral again. A window narrowed keeps what its remaining boxes held; a box it no
  longer covers gives up its gate's counter-charge to the solution. The next step then passes the
  charge between the capacitors on the same boxes, and from a held one's source, as currents, over
  the solution's RC time: a window widened under a clamp is charged by it through the solution, and
  a device left long enough is the one built that way. (Until 1.21 the carry read the new charges
  off the state instead, charging new membrane in an instant with no current through the clamp;
  a gate added beside another broke Kirchhoff by 1.9e5 A/m².) Beside a capacitive face to a metal,
  the jump moves the face's charge too, and the metal's sheet starts from its charge before the
  jump, as the gate's does: what passes between them goes through their terminals in the first
  step, whose charges passed (`d.solver.termCharge`) record it. With a regrid in the same `set()`,
  the group's start charges together are what the new grid's ions balance. A floating capacitor
  keeps its charge through any of these, its voltage moving. Over a region with ε > 0, where φ is
  Poisson's and nothing jumps, a held gate whose hardware changed likewise starts from the charge
  it held (a new one, or a capacitance new to a port, from none), and the first step passes the
  difference through its terminal, recorded. (In 1.22 and before it was read off the carried state
  at the new capacitance, an unrecorded jump: a thin-film transistor's gate C doubled, the first
  22 ms step's currents summed to −31 A/m² of 31.)
- **A steady state stands for its definition.** A grid patch alone on a steady state is solved
  again on the new grid before the next `step()`, `advance()` or rebuild (said in the next
  solutions if that fails); a grid patch together with anything else is the new grid first, solved,
  then the rest, as two `set()`s are, so the change's transient isn't lost.
- **A carried state keeps what it holds, in moles**: a stretch closed on its own keeps its amount
  exactly; any other takes what the old state held over its regions, region by region (a region
  resized, or put in a new geometry, keeps its concentrations, its amount scaling with its volume
  node by node, and a double layer beside it its excess per area;
  a fresh region, or one newly holding a species, adds its own start), each held exactly through
  the interpolation. A surface keeps its adsorbed moles where its window and electrode are
  unchanged; a window resized keeps its coverages where they were. So a new `c0` doesn't apply to a
  carried state, except for a species newly present (a region given a material that holds it, a
  region with no old match), which starts from it; to start over from `c0`, make a new `Device`.
  A device nothing has solved or stepped has no state of its own: a patch's `c0` (and its drives)
  is its start.
- **Nothing changed, nothing happens**: a patch that leaves the definition as it was (a page
  resending its drives) keeps everything, the time steps' history and a steady state's standing
  included. And a patch that fails leaves the device as it was.
- **A bath's composition is a contact's, not a `c0`**: changing it mid-run,
  `set({ contacts: { right: { bath: { c } } } })`, is a step in the sample.
- **The time stepping restarts its order**, as after any discontinuity, but a carried state goes
  on at the step size an adaptive transient had reached, so a page may change a rate constant or
  a diffusivity every frame.
- **Temperature comes with its materials**:
  `dev.set({ T: 350, materials: semiconductor('Si', { T: 350 }).materials })`. A `T` alone changes
  kT but not the materials' data (a material that carries its `T` then warns).

## Solutions

| Field | Contents |
|---|---|
| `x`, `region` | node positions and region index; each interface position appears twice (one node per side) |
| `species`, `regions` | `{ name, z }` for each species; `{ name, material, x0, x1 }` for each region (and `graded: true` for a [graded](#graded-regions) one) |
| `phi` | bookkeeping $`\phi`$, V (`NaN` where undefined) |
| `c[name]`, `mu[name]`, `muStd[name]` | concentration, $`\bar\mu`$, standard level $`\mu^\circ + zF\phi`$ (`NaN` where absent) |
| `V[name]`, `Vstd[name]` | species voltage $`\bar\mu/(zF)`$ and standard level as a voltage (charged species) |
| `flux[name]` | flux toward +x across each segment, between nodes `g` and `g + 1` (a face's across its pair of nodes), mol/(m²·s) (mol/s through a cross-section): the fluxes the balances add up |
| `D[name]` | diffusivity at each node, m²/s (`NaN` where absent, or in a metal) |
| `current`, `terminalVoltage` | the right contact's current toward +x (A/m², or A through a [cross-section](#geometry)), the device's where no port passes one (with ports the two contacts' differ by theirs: read `terminals`), and $`V_{\mathrm{right}} - V_{\mathrm{left}}`$ |
| `terminals[name]` | `{ V, current }` for each terminal (contacts and ports), current into the device |
| `contacts.left/right` | `{ V, flux: {name}, D, current, links: {name} }` at each contact, flux and current toward +x (out of the device at the right contact; `terminals` give it into the device); `links` names how each species that crosses it does (`'equilibrium'`, `'velocity'`, …) |
| `plates.left/right` | charge on a gate or Stern plate, where the contact is capacitive |
| `ports[k]` | `{ name, V, flux: {name}, current }`: what each internal port brings into the device (an electrode's `flux` is of what its reactions make and use in the solution, its carrier's being outside); an electrode's rates, coverages and charge [as well](#what-a-solution-reports) |
| `interfaces[f]` | `{ left, right, dipole, sheetCharge, D, N: {name}, rates, links: {name} }`, and `V` (φ_right − φ_left between its planes) where both sides are one material or it has gates: the names of the regions the face joins, what crosses it by its links, each face reaction's rate (mol/(m²·s)), and how each species that crosses it does; where it has reactions, `made: { left, right, surface }`, what they make of each species on each side and on its surface (mol/(m²·s), negative for what they take), so that in steady state the segment into the face carries N − made.left and the one out of it N + made.right; with a [surface](#a-faces-surface-a-tethered-couple-adsorbates), `coverage: {name}` and `bare`; for those crossing by permeability, `oneWay: { name: [toward +x, toward −x] }`, the one-way fluxes whose difference is `N` (Ussing's unidirectional fluxes) |
| `bulkReactions[k]` | `{ rate, forward, nu, regions, total }`: each bulk reaction's net forward rate at every node (mol/(m³·s), `NaN` at the nodes of a material it doesn't run in, `0` where a `kf` profile is 0), its one-way forward rate (the backward is `forward − rate`), what one forward reaction makes of each species (`nu`, negative for what it consumes), and integrated over each region and the device (mol/(m²·s), or mol/s through a [cross-section](#geometry)), as the balances count it: a charge-balance check is J = F(generation − recombination), which the kit's `check()` does for every species |
| `charge` | total charge in the device, C/m² (C through a cross-section): its regions' space charge and its faces' sheet charges, not the charge on a capacitive contact's or port's plates, so under a gate's bias it's the gate's opposite |
| `conservation` | per species stretch: amount, reference, intake through its contacts and ports (integrated over time as the steps integrate the balances: under BDF2, by its own quadrature), and drift, relative: (amount − reference − intake) over the largest of them |
| `warnings` | e.g. unresolved double layers, conventions a statistics model relies on, a material's data for another temperature, and for a failed solve, why (a driven current it can't pass, where the system is nearly singular). A failed steady solve's state isn't a solution, so the warnings about a solution's accuracy (the grid, double layers, space charge reaching a contact) are left out of it |
| `converged`, `iterations`, `steps`, `substeps`, `history`, `time`, `T` | solver bookkeeping, and the temperature |
| `budgetSpent` | `true` when `solve()` was interrupted by its wall-time budget, absent otherwise |
| `steady` | whether this is a converged steady state (from `solve()`), not a transient's: what `check()` in the kit decides its checks by |
| `done`, `rejected`, `trace` | from `advance()`: whether `tEnd` was reached; rejected steps; `{ t, current, voltage }` per accepted step, and `probes` if asked |

A stretch is a run of regions in which a species is present and connected. Its `drift`
compares its amount with the reference amount plus everything that came in through its
contacts and ports. It's `NaN` where a reaction also makes or consumes the species.
