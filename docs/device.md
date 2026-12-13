# Device reference

A device is one plain object (JSON-able, so it can be saved, or posted to a Web Worker), and
`compile(def)` makes an immutable device from it. The device holds no state: each call
(`solve`, `advance`, `impedance`, `stability`, `branch`) takes one options object, starts from the
state you pass as `from`, and returns one result. This page is the definition, key by key, then
[the calls](#using-a-device) and [what a result holds](#results).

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
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
const rest = dev.solve(); // cold: the definition's own start
const on = dev.solve({ from: rest, V: { right: 0.5 } }); // from that state, the p side raised 0.5 V
console.log(on.ok, on.terminals.right.current.toFixed(1), on.terminals.left.current.toFixed(1)); // => true, 2198.3, -2198.3
```

Three errors, each naming the fix:

- **`DefinitionError`**, from `compile`: a definition it can't build. Its message starts with the
  path of the offending field (`regions[0].name: give each region a name …`). A key that doesn't
  belong where it's written (a typo, or a value in the wrong object) is one too, with the nearest
  spelling, never ignored.
- **`CallError`**, from a call: an option it doesn't take, a terminal the device doesn't have, a
  state of another device.
- **`ResultError`**, from reading what a failed result lacks. A call that runs and can't answer
  doesn't throw: it returns `ok: false` with its `reason`, and reading its `state` or a readout
  then throws that reason, so a script that never tests `ok` stops at its first read.

Nothing that carries physics is defaulted: the temperature, reference concentrations, standard
potentials, the alignment at every face between two materials, a capacitor's zero charge, a bath's
reference.

Units are SI throughout: m, mol/m³, J/mol, V, A/m², F/m², s, K. `units` converts the ones people
type (`units.molar`, `units.perCm3`, `units.eV`, `units.nm`, …) and back (`units.toPerCm3`, …).
The constants are exported too (`FARADAY`, `GAS_CONSTANT`, `EPS0`, …). A script written for
driftlet 1.x moves by [the migration page](migration.md).

## Top level

| Key | Meaning |
|---|---|
| `T` | temperature, K. Required: there is no default |
| `library` | pieces of data, each `{ species, materials }`, merged by name: what the kit's `semiconductor()`, `aqueous()`, `metal()` and `trap()` return |
| `species` | the species, beside the library's |
| `materials` | named materials (bulk properties), beside the library's |
| `regions` | the device, left to right: each a name, a material and a length, with its fixed charge and starting composition |
| `interfaces` | the faces between consecutive regions, keyed `'A\|B'` by the two regions' names (needed only where a default doesn't apply) |
| `bulkReactions` | homogeneous reactions |
| `light` | light sources, keyed by name: generation at a set rate |
| `contacts` | `{ left, right }`: the two ends |
| `ports` | internal ports, keyed by name: outside phases exchanging with a window of nodes |
| `grid` | default spacing for every region |
| `geometry` | the cross-section $`A(x)`$: planar (the default), spherical or cylindrical shells, or a profile ([geometry](#geometry)) |
| `version` | `2`, or left out |

A **profile** is a table `{ x: [...], values: [...] }` read linearly against the device's x (m,
not a region's own) and held at its end values beyond them. Wherever this page says a value may
be a profile, that is the form. A function isn't data, and is refused: the kit's
`tabulate(f, { x0, x1, n })` makes its table. A table that covers under half of the region it is
given to (one written in the region's own x, say) is warned of on every result, code
`definition.profile`.

## Species

```js nocheck
species: [
  { name: 'e-', z: -1 },
  { name: 'Na+', z: 1, cRef: 1000 }, // optional default reference concentration, mol/m³
]
```

`z` is an integer, 0 for a neutral species. A species can be absent from some materials; its
readouts are `NaN` there.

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

Per species present: `D` (m²/s, the coefficient in the flux $`N = -(D c/RT)\nabla\bar\mu`$; 0 for
an immobile one), `mu0` (standard chemical potential, J/mol) and `cRef` (the concentration that
`mu0` refers to; it falls back to the species' `cRef`, and must exist one way or the other).
A band carrier may say so, `band: 'conduction'` (z = −1) or `'valence'` (z = +1), its `cRef` the
band's effective density of states, as `semiconductor()` marks e⁻ and h⁺: the degeneracy warning
reads it ([statistics](statistics.md)). Species not listed are absent.

A material may say what temperature its numbers are for, `T` (K); the kit's data stamp it. A
device at another temperature is then refused, naming how to make the material at the device's
(`semiconductor('Si', { T: 350 })`): a gap, a density of states and a D at another temperature are
another material. A material without `T` is taken as written. `mu0T` (K) says its μ° are for
a stated temperature. `aqueous(names, { T })` supplies all its data at T. When `mu0T` differs
from the device's temperature, the device warns (`definition.mu0T`; a note within 2 K) only where
something reads those μ°: a reaction's net μ°, or a face passing a species to another material.

In a material, only *neutral combinations* of standard potentials mean anything physically.
Shifting every `mu0` by $`z_i F s`$ just moves the material's $`\phi`$, its bookkeeping anchor. See
[conventions](conventions.md).

`epsr: 0` makes a material **strictly neutral**: Poisson is replaced by local neutrality, and $`\phi`$
there is only a bookkeeping multiplier. Use it for macroscopic systems whose double layers you
don't want to resolve, such as electrolytes and mixed conductors. A material whose species are all
neutral has no $`\phi`$ at all (`r.phi` reads `NaN` there).

**Conductors** (metals, and fast ion conductors) are their own kind of material:

```js nocheck
materials: { Au: { conductor: { species: 'e-', conductivity: 4.1e7 } } } // S/m
```

A conductor has one mobile carrier, and its only unknown is that carrier's $`\bar\mu`$: for a metal,
the Fermi level. There's no $`\varepsilon`$, no `mu0` or `cRef`, and $`\phi`$ is undefined inside. Its
bulk is neutral and incompressible, conduction is ohmic ($`J = -\sigma\nabla V`$), and any charge it
holds sits as a sheet at a charged face. Since nothing is stored inside, the carrier's level is
exactly linear across a conductor region, so the region is a single grid cell, whatever its length.
A conductor region takes no `fixedCharge`, `c0`, `grid`, `velocity` or `mixing`. A port on a
conductor attaches to all of it ([ports](#internal-ports)). See
[faces next to a conductor](#faces-next-to-a-conductor).

A conductor that also holds a neutral species on a lattice is an **insertion host** (a battery's
graphite or oxide): `inserted: { Li: { D, mu0, cMax, g } }`, Li⁰ = Li⁺ + e⁻ in the solid, with a
Frumkin interaction `g` or, in its place, a measured open-circuit curve `ocv: { x, E, muRef, z }`.
Its region then takes a `grid` and a `c0` for the inserted species
([internals](internals.md#insertion-hosts) has how it meets an electrolyte, through a
port's reaction, and how its port's voltage reads).

`statistics` (optional) lists non-ideal statistics models, each covering named species:
Fermi–Dirac, lattice gas (crowding), Redlich–Kister and Debye–Hückel. Species not listed are
ideal. See [statistics](statistics.md).

```js nocheck
statistics: [{ type: 'lattice', species: ['Na+', 'Cl-'], cMax: 5000 }]
```

`maxwellStefan: { closure, D: { 'A|B': Đ } }` replaces the species' own `D` with a concentrated
mixture's transport, every species of the material taking part
([internals](internals.md#starting-profiles-and-maxwellstefan)).

## Regions

```js nocheck
regions: [
  { name: 'n', material: 'Si', length: 2e-6, donors: units.perCm3(1e17) },
  { name: 'sol', material: 'water', length: 1e-6, c0: { 'Na+': 10, 'Cl-': 10 } },
]
```

- `name`: required, a string without `|` or `/`. Faces (`'n|sol'`), ports, edits
  (`'regions/n/length'`) and readouts are keyed by it.
- `donors`, `acceptors`: ionised dopant densities, mol/m³ (`units.perCm3`), each a number or a
  profile. They are fixed charge, $`F(N_D - N_A)`$.
- `fixedCharge`: immobile charge density (an ionomer's, a gel's), C/m³, a number or a profile,
  in place of `donors` and `acceptors` (one spelling or the other). Default 0. A profile is read
  at each node, and each node's box takes its node's value, so a linear stretch's total is exact,
  and a step between two nodes too, but a step at a node puts that node's side on the whole box:
  the total is off by half the jump times the box. Put an abrupt junction at a region boundary
  (two regions of one material need no face), where it falls between the boundary's two nodes.
- `c0`: starting concentrations, mol/m³, by species: each a positive number or a profile.
  - **Who needs one.** A species a contact or a port feeds doesn't: it starts from that contact's
    level. A species sealed in (blocked everywhere, or only made and consumed by reactions) does:
    its `c0` fixes the amount it conserves, and a call that starts cold without it returns
    `ok: false` naming the region and the species.
  - **Concentrations are positive** ($`\bar\mu`$ is logarithmic in them). To have none of a
    species in a region, leave it out of that region's material.
  - **What a cold start makes of it.** A cold `solve()` goes to the steady state, keeping each
    sealed stretch's total (the profile at each node times the node's box); the shape of a `c0`
    doesn't survive it. A cold `advance()` starts at the `c0` written, node by node, so a
    transient can start from a state it didn't simulate reaching: a packet already injected, a
    gradient laid down. Species without a `c0` start from their contact's level, and $`\phi`$ is
    chosen node by node for local neutrality, so a mobile counter-ion follows the profile
    (electrons follow an injected hole packet). That fill-in is right in a quasi-neutral bulk
    (it's what dielectric relaxation would do), not where the rest state carries charge: a packet
    laid into a junction starts with the junction itself unformed.
    Beside a membrane that holds a charge (a `sheetCharge`, an adsorbed ion), an analytic `diffuse`
    layer starts with that charge's counter-ions, drawn from the cell beside it.
  - **The grid isn't refined to fit a profile.** Where it's steeper than the cells under it, the
    start is the profile sampled at the nodes, something else, and nothing warns: give the
    region a grid that resolves it.
  - **In a strictly neutral region, write a neutral `c0`** ($`\sum z\,c_0`$ plus the fixed charge
    zero at every node, to $`10^{-9}`$ of its size), or leave one charged species' `c0` out to
    have it follow neutrality. Where every charged species has a `c0` and they don't balance, a
    cold `advance()` refuses, naming the node and a `c0` that would (a port's window holding a
    plate or an electrode is exempt: what it holds balances it); a cold `solve()`, which reads `c0`
    only as a seed for sealed totals, takes it.
- `velocity`: imposed flow toward +x, m/s (default 0). It carries every mobile species
  ($`D > 0`$) along with the fluid. It's uniform within the region: in strict 1D, incompressible
  flow is the same everywhere. A step in velocity at a face means solvent enters or leaves
  there sideways *without* its solutes, which still cross the face by flux continuity: an ideal
  ultrafiltration membrane, where solutes pile up (concentration polarisation). It isn't a
  sideways inflow or outflow of solution. Planar devices only.
- `mixing`: eddy (turbulent) mixing diffusivity $`D_{\mathrm{mix}}`$, m²/s (default 0). It mixes
  composition without carrying current, and does nothing at equilibrium (see
  [conventions](conventions.md#transport)). A strongly mixed region is the local stand-in for a
  well-stirred bath.
- `grid`: this region's own [grid](#grid) options.
- `grade`: a graded region, whose species' standard chemical potential, reference
  concentration and diffusion coefficient, and whose permittivity, vary within it:
  `{ species: { 'e-': { mu0, cRef, D }, … }, epsr }`, each a number or a profile (J/mol, mol/m³,
  m²/s, and $`\varepsilon_r`$), in place of the material's values. Next.

### Graded regions

A graded band gap (an alloy whose composition changes across a layer), a density of states that
changes with it, or an ion's solvation changing across a mixed solvent: one region whose
species' $`\mu^\circ`$, $`c_{\mathrm{ref}}`$ and $`D`$, and whose $`\varepsilon_r`$, vary in x,
rather than a stack of layers.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// A p layer whose gap widens by 0.28 eV across it: μ° raised 0.16 eV for e⁻ (E_c = μ°_e⁻ − Fφ,
// per mole) and 0.12 eV for h⁺ (E_v = −(μ°_h⁺ + Fφ)).
const si = semiconductor('Si'), mu0e = si.materials.Si.species['e-'].mu0, mu0h = si.materials.Si.species['h+'].mu0;
const L = units.um(2);
const dev = compile({
  T: 300,
  library: [si],
  regions: [{
    name: 'p', material: 'Si', length: L, acceptors: units.perCm3(1e17),
    grade: {
      species: {
        'e-': { mu0: { x: [0, L], values: [mu0e, mu0e + units.eV(0.16)] } },
        'h+': { mu0: { x: [0, L], values: [mu0h, mu0h + units.eV(0.12)] } },
      },
    },
  }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
const r = dev.solve();
const end = r.x.length - 1, Ec = (g) => -r.Vstd['e-'][g], Ev = (g) => -r.Vstd['h+'][g]; // eV
// The holes, the majority, keep E_v flat (p = N_A throughout); the whole widening is E_c's: a
// slope of 0.14 eV/µm that drives the minority electrons toward x = 0 (a quasi-field).
console.log(`E_c rises ${(Ec(end) - Ec(0)).toFixed(4)} eV, E_v ${Math.abs(Ev(end) - Ev(0)).toFixed(4)} eV`); // => 0.2800, 0.0000
```

- **Where the values are taken**: $`\mu^\circ`$ and $`c_{\mathrm{ref}}`$ at the nodes, and the
  Scharfetter–Gummel flux along each segment drifts down the whole change in
  $`z\hat\phi + \mu^\circ/RT - \ln c_{\mathrm{ref}}`$ across it. So a level $`\bar\mu`$ still
  carries exactly nothing, and a linear $`\mu^\circ`$ gives the exact flux on any grid under ideal
  statistics. $`D`$ and $`\varepsilon_r`$ are taken at each segment's midpoint, where its flux and
  displacement are: second order in the cell. Grading leaves what a region is alone: a $`D`$
  graded where the material's is 0, or an $`\varepsilon_r`$ in a strictly neutral one, is refused.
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
  way: GaN's at an AlGaN face is a `sheetCharge`, a graded one a `fixedCharge` profile.)
- **Faces and contacts read the edge**: an alignment (`step`) beside a graded region is between
  the standard levels at its edge, and a bath at a graded end is the material as it is there. Between two
  regions of one material a face needs no entry, graded or not: $`\phi`$ is continuous there, and a grade that
  ends at another $`\mu^\circ`$ than its neighbour's leaves that step in the band.
- **Not graded**: the $`c_{\mathrm{ref}}`$ of a species under lattice or Debye–Hückel statistics,
  a built-in $`D_{\mathrm{inhomog}}(x)`$ within a region (another convention's polarization is
  fixed charge: above), and kinetics (a reaction's rate constants are the material's).

## Interfaces

One entry per face that needs one, keyed `'A|B'` by the names of the regions it joins, left to
right. A face between two regions of one material needs none. (An array, one entry per face in
order, is read too.)

```js nocheck
interfaces: {
  'Si|Ge': { step: { species: 'e-', value: units.eV(-0.05) } },   // a heterojunction: its alignment
  'out|in': {                                                      // a membrane
    capacitance: { C: 0.01 },                                      // F/m²
    diffuse: { epsr: 74 },                                         // each strictly neutral side's double layer
    species: { 'K+': { type: 'permeability', P: 1e-8 }, 'A-': 'blocked' },
  },
  'Pt|sol': {                                                      // an electrode
    capacitance: { C: 0.2, zeroCharge: 0.3 },
    diffuse: { epsr: 78.4 },
    reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 0.05, alpha: 0.5 }],
  },
}
```

| Key | Meaning |
|---|---|
| `dipole`, `step` | the alignment between two materials: exactly one, never defaulted |
| `phi` | the electrostatic law where it isn't a capacitor: `'pinned'` (the default) or `'uncharged'` (beside a metal, no default: `'uncharged'` or a `capacitance`) |
| `capacitance` | `{ C, zeroCharge }`: a capacitor across the face (a membrane, a Helmholtz layer, a metal's double layer) |
| `diffuse` | `{ epsr }`: an analytic Gouy–Chapman layer on each strictly neutral side |
| `inner` | an inner Helmholtz plane on a side, and what adsorbs on it |
| `sheetCharge` | fixed charge on the face, C/m² |
| `species` | how each species crosses |
| `reactions` | reactions at the face |
| `surface` | species on a metal's face: a tethered couple, adsorbates |
| `gates`, `gating` | voltage-gated channels on its links |
| `planes`, `gaps` | the general form the keys above are shorthands for: each plane's `fixedCharge`, each gap's `dipole` and `C` ([internals](internals.md#faces)) |

**Alignment** (exactly one, at a face between *different* materials):
- `step: { species, value }`: the step in that charged species' standard level across the face,
  right minus left, $`(\mu^\circ_R + zF\phi_R) - (\mu^\circ_L + zF\phi_L)`$, in J/mol. For electrons
  that's the conduction-band offset.
- `dipole`: the $`\phi`$ jump, right minus left, in each material's own anchoring, in volts.

There is no default: omitting it is an error. When vacuum-level estimates are all you have,
`vacuumDipole` from `driftlet/kit` turns them into a `dipole` (see the
[alignment guide](alignment.md)). A face between regions of the same material has no dipole,
even where gradings leave their edges at different levels: that step is then the alignment, given
by the gradings rather than written, so give the face a `dipole` or `step` where that isn't meant.
A face beside a conductor takes neither: a conductor has no $`\phi`$, and its capacitor's
`zeroCharge` is its alignment ([below](#faces-next-to-a-conductor)).

**Electrostatic law**:
- `phi: 'pinned'`: $`\phi`$ jumps by the alignment. The default, and exact when the grid resolves
  the double layers on both sides.
- `phi: 'uncharged'`: no charge at the face and no displacement through it, $`\phi`$ jumping
  freely, set by neutrality on each side (a Donnan face). The alignment drops out. This is the
  default between two strictly neutral ($`\varepsilon = 0`$) materials, and beside a material with
  no $`\phi`$. Its links are a pinned face's: a permeability or a conductance crosses the free jump
  (a barrier between two solutions, every ion through it at its own P: GHK's flux, and at zero
  current GHK's potential), gates and reactions excepted.
- `capacitance: { C }`: a capacitor between the two sides, $`D = -C \cdot (\Delta\phi - \mathtt{dipole})`$,
  C in F/m²: a membrane, or a Helmholtz layer between two phases. Each side holds its share of the
  charge in its own diffuse layer: on the grid where $`\varepsilon > 0`$, and in an analytic one
  (`diffuse`, next) where the side is strictly neutral, which then needs it. Beside a metal it is
  `capacitance: { C, zeroCharge }`.

**Diffuse layer** `diffuse: { epsr }`: on each strictly neutral side of a capacitive face, a
Gouy–Chapman layer below the grid, of relative permittivity `epsr` (the bulk's is 0, so it's given
here: 78.4 for water at 25 °C). Its ions are in Boltzmann equilibrium with the edge node's
concentrations $`c_i`$ across a drop $`\psi = \phi_{\mathrm{plane}} - \phi_{\mathrm{edge}}`$
($`s = F\psi/RT`$), and it holds that side's share of the face's charge,

```math
q_d = -\mathrm{sign}(s)\sqrt{2\varepsilon RT \sum_i c_i \left(e^{-z_i s} - 1 + z_i s\right)}, \qquad
\Gamma_i = \int (c_i(x) - c_i)\,dx,\quad F \sum_i z_i \Gamma_i = q_d
```

as each ion's surface excess $`\Gamma_i`$ (exact for any mixture of ideal ions). The face's law
then runs to the plane: the Stern drop is $`V_F - \mathtt{zeroCharge} - \phi_{\mathrm{plane}}`$ at a
metal, or between two solutions $`\phi_{R,\mathrm{plane}} - \phi_{L,\mathrm{plane}} - \mathtt{dipole}`$.
The edge box holds what the layer holds, $`A\,\Gamma_i`$ of each ion, in every amount, conservation
law and transient (so its bulk stays neutral, and the salt a charging layer takes comes out of the
solution). A reaction's participant on that side reacts at the plane, at $`c_i e^{-z_i s}`$ with its
$`\bar\mu`$ unchanged: Butler–Volmer then depends on the Stern drop alone, the Frumkin correction,
and the mesh doesn't enter. What a reaction takes or makes there also crosses the layer against
the layer's resistance to it, $`K_i = \int (c_i/c_i(x) - 1)\,dx`$: a reactant the face's charge
repels can run out at the plane, so its current rises and then falls as the electrode is driven
harder (Frumkin's dip). Each result reports the layer as `interfaces['A|B'].diffuse.left` and
`.right`: `psi` (V), `charge` (C/m²), `excess` (mol/m²) and `plane` (each ion's concentration
there), and what a reaction draws across it in `electrodes['A|B'].draw`.

What it asks of the grid, and refuses by name otherwise:
- **An edge cell wider than the layer's exclusion.** The layer is a store at the edge node's box,
  and it is a stable one only while that box is wide against what the layer excludes: for a z:z
  salt, an edge half-cell above $`\lambda_D(1 - \mathrm{sech}(zs/2))`$. Below it the call
  returns `ok: false` naming the edge cell the state needs (10 mM salt at a 135 mV drop refuses a
  5 nm edge cell): give that region a larger `hmin`.
- **Bulk enough behind it.** The isotherm is a semi-infinite layer: a region under 2.65 Debye
  lengths long behind it (a nanopore, overlapping layers) is refused. Resolve it instead
  ($`\varepsilon > 0`$, cells inside the Debye length).
- **A nearly planar face.** With a [cross-section](#geometry), a layer whose Debye length is over
  1% of the face's radius of curvature is refused.

What it doesn't cover (resolve the layer on the grid for these): ions under a statistics model
(a lattice's crowding, Debye–Hückel: refused, since Gouy–Chapman's isotherm is of ideal ions); a
salt run out at the electrode, past an unsupported electrolyte's limiting current, where the real
layer spreads into the solution (refused as `limit.depleted`, with the current); ions of different sizes, and the field's lowering of ε near the
plane. [Internals](internals.md#diffuse-layers) has the layer's construction and
what each limit was measured to.

**Inner plane** `inner: { right: { C, adsorbates } }` (or `left`; or the side's region name,
`inner: { sol: … }` on `'Pt|sol'`): an inner Helmholtz plane on that side of a membrane or on a
metal's electrolyte side, `C` its gap to the side's outer plane
(F/m²), and the ions that adsorb on it specifically, `adsorbates: { 'Cl-': { mu0, sites, g, k,
theta0 } }`: `mu0` on the dissolved ion's own scale (its μ° plus the adsorption energy: for Cl⁻ bound by
10 kJ/mol, −131.2 − 10 kJ/mol; written as −10 alone, nothing adsorbs, and `definition.adsorbate-mu0`
says so), `sites` in mol/m², a Frumkin interaction `g` (0 is Langmuir), an adsorption rate `k`
(mol/(m²·s)). Each result reports the planes' $`\phi`$ as `interfaces['A|B'].planes` and each
adsorbate's `theta` and `mu` as `.adsorbates`
([internals](internals.md#inner-planes-and-adsorbates)).

**Fixed charge** `sheetCharge` (C/m²): at a pinned face on its plane; at a membrane on its right
plate, at that side's outer plane (ions adsorbed there, the Stern layer between them and the left
side), so for a charge on the left plate build the device the other way round. Not on an
`'uncharged'` face, which holds none, nor at a metal's face, which holds its own charge (a fixed
charge in front of a metal is an inner plane's adsorbate).

**Species laws** `species`. The default is local equilibrium, $`\bar\mu`$ continuous, where the
species is present on both sides and can move on one at least; blocked otherwise, so trap states
with $`D = 0`$ stay in their regions. Each may be:
- `'equilibrium'` or `'blocked'`;
- `{ type: 'conductance', G }`: $`J = G \cdot (V_L - V_R)`$, G in S/m² (charged species);
- `{ type: 'permeability', P }`: P in m/s ([membranes](#membranes)).

A species that takes part in a reaction at the face and exists on both sides has no default: give
its link (`'blocked'` if it crosses only through the reaction), since free crossing alongside
would short-circuit the kinetics. Nothing crosses a metal's face but by a reaction.

**Reactions** `reactions` at the face, each written as an equation, or as `nu` with signed
stoichiometric coefficients ($`\nu < 0`$ consumed, $`\nu > 0`$ produced by the forward reaction):

```js nocheck
{ equation: 'Fe3+ + e- = Fe2+', k0: 0.05, alpha: 0.5 }             // a metal on one side: this couple's rate on platinum
{ equation: 'Ag+ + e- = Ag(s)', fixed: { 'Ag(s)': 0 }, k0: 2.5, alpha: 0.26 }  // Ag⁺ + e⁻ ⇌ Ag(s), as measured
{ equation: 'Li+(left) = Li+(right)', k0: 1e-3 }                   // Li⁺ transfer (the rate illustrative)
{ nu: { 'e-': -1, 'Fe3+': -1, 'Fe2+': 1 }, k0: 0.05, alpha: 0.5 }  // the first, as nu
```

In an equation, terms are separated by ` + ` (with spaces), sides by `=`, a coefficient is an
integer and a space (`2 e-`), and an empty side is `0`. Each participant goes to the side whose
material holds it (on a conductor's side, only its carrier); a species held on both sides is
labelled with its side, `'Li+(left)'`, or its side's region or material, `'Li+(cathode)'`. For
example, an intercalation step taking Li⁺ through a desolvation (or SEI) barrier has Li⁺ on both
sides, with `species: { 'Li+': 'blocked' }` and the transfer reaction above.

A participant is a species present on its side or a fixed-activity neutral (a solid, the solvent,
a gas at a set pressure), given by its $`\mu`$ in `fixed` (J/mol; the side doesn't matter). Charge
must balance. The rate per area, with $`a = A/RT = -\sum \nu\bar\mu/RT`$ over all participants, is
Butler–Volmer,

```math
r = k_0 \prod_{\nu<0} (c/c_{\mathrm{ref}})^{|\nu|(1-\alpha)} \prod_{\nu>0} (c/c_{\mathrm{ref}})^{\nu\alpha} \left(e^{\alpha a} - e^{-(1-\alpha)a}\right)
```

with $`k_0`$ in mol/(m²·s) and $`\alpha`$ (default 0.5) from 0 to 1 inclusive ($`\alpha = 0`$ makes the
forward rate plain mass action, independent of the energetics). A conductor's carrier has
activity 1 and no factor, and so has a fixed-activity neutral: the products run over the species
present. That's mass action with rate constants that depend on the electrical part of the
affinity: exactly zero at $`A = 0`$, whatever $`k_0`$ and $`\alpha`$. A face can carry several
reactions; a conductor coupled to two couples settles at their mixed potential. Each result
reports the rates as `interfaces['A|B'].rates`, and what they make of each species on each side as
`.made`.

For a reaction transferring $`n`$ electrons, the full affinity changes by $`nF`$ per volt of
overpotential. At fixed concentrations the high-overpotential Tafel slopes have magnitudes
$`RT\ln(10)/(\alpha nF)`$ in the direction the reaction is written and $`RT\ln(10)/((1-\alpha)nF)`$ in the
other, so $`\alpha`$ is the cathodic coefficient of a reaction written as a reduction (`Fe3+ + e- = Fe2+`)
and the anodic one of the same couple written as an oxidation. A measured slope gives the product
$`\alpha n`$ or $`(1-\alpha)n`$, respectively.
For a textbook heterogeneous rate constant $`k^\circ`$ defined at a common $`c_\mathrm{ref}`$,
convert cm/s to m/s and multiply by $`c_\mathrm{ref}`$ in mol/m³ to get `k0`. At 1 M,
1 cm/s gives `k0: 10` mol/(m²·s). (Fe³⁺/Fe²⁺ on platinum is measured at 1e-3 to 3e-2 cm/s, and silver in Ag⁺ at
24 A/cm² for 1 M, $`k_0`$ = 2.5: N. Tanaka and R. Tamamushi's tables, Electrochim. Acta 9, 963 (1964).)

**Marcus–Hush–Chidsey kinetics** replaces `alpha` with `lambda`, the reorganization energy (J/mol;
`units.eV(0.5)` for 0.5 eV), for one electron to or from a metal (its carrier with $`|\nu z| = 1`$):

```js nocheck
{ equation: 'Fe3+ + e- = Fe2+', k0: 0.05, lambda: units.eV(0.5) }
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
$`c_{\mathrm{ref}}`$, at the plane beside a diffuse layer. The backward rate constant is
$`I(\lambda, -a^\circ) = e^{-a^\circ} I(\lambda, a^\circ)`$, so it's still exactly zero at $`A = 0`$,
and $`k_0`$ means what it does for Butler–Volmer. Near $`a^\circ = 0`$ it is Butler–Volmer with
$`\alpha = \frac12`$; driven harder, the Tafel plot bends (its slope
$`\alpha \approx \frac12 - a^\circ/2\lambda`$ while $`|a^\circ| \ll \lambda`$), and well past
$`a^\circ = \lambda`$ the rate constant levels off at $`k_0\sqrt{4\pi\lambda}/I(\lambda, 0)`$: every
occupied level is already below the reactant's. Reorganization energies are typically 0.2 to
2 eV. It is for an electron to or from a molecule or ion, at a face or an electrode port, not
between a metal and a semiconductor's band (refused). With `k0` held, a larger λ doesn't slow the
reaction at equilibrium: `k0` already holds the activation energy λ/4 there.

**Interface recombination through traps** (SRH at a pinned face) replaces `k0` and `alpha` with
`srh: { vn, vp, n1 }`, on a reaction consuming one negative and one positive species and making
none, with no fixed participants, such as `'e-(left) + h+(right) = 0'`:

```math
r = \frac{n\,p\,(1 - e^{-A/RT})}{(n + n_1)/v_p + (p + p_1)/v_n}, \qquad p_1 = \frac{n\,p\,e^{-A/RT}}{n_1}
```

with n and p each at its own side's edge node, the capture velocities $`v_n`$ and $`v_p`$ in m/s,
and $`n_1`$ (mol/m³) the negative species' concentration with its level at the trap (default:
$`n_1 = p_1 = n_i`$, a trap at the intrinsic level). Taking $`p_1`$ from the state keeps equilibrium
exact whatever lies between the two sides (a band offset, a $`\phi`$ jump). Where one carrier is
plentiful the rate saturates at the other's capture, $`r \to v_p\,p`$: holes reaching an
electron-rich layer recombine at $`v_p`$ however many electrons wait there, which plain mass action
can't do.

**Saturating kinetics** (a transporter, a pump, an enzyme: something that turns over at most so
fast) replaces `k0` and `alpha` with `saturating: { vmax, K, vmaxReverse }`, a reversible
two-state law (Haldane's reversible Michaelis–Menten):

```math
r = \frac{v_f X - v_r Y}{1 + X + Y}, \qquad X = \prod_{\nu<0}\left(\frac{c}{K}\right)^{|\nu|}, \qquad \frac{v_f X}{v_r Y} = e^{a},
```

with $`v_f`$ = `vmax` and $`v_r`$ = `vmaxReverse` (default `vmax`), mol/(m²·s), and a
half-saturation concentration `K` (mol/m³) for each reactant with a concentration, by its name in
the equation (`'Na+(right)'`) or its species'. A fixed participant (ATP) takes none, its
saturation being in `vmax`, nor does a metal's electron. The rate is zero only at $`a = 0`$, has
the affinity's sign everywhere, stays within $`-v_r < r < v_f`$, and is mass action where $`X`$ and
$`Y`$ are small: a pump stalls where the free energy it spends is used up, its static head. The
`K` are one joint binding step's ($`X = 1`$ with every reactant at its `K`). At a face, a
membrane and a port; not beside an electrode's analytic diffuse layer, nor on a surface's sites.

### A face's surface: a tethered couple, adsorbates

A metal's face can carry species on its surface, as an [electrode port](#an-electrodes-surface-adsorbates-and-passive-films)
can, in the same form: `surface: { name: { mu0, capacity, theta0 } }`, Langmuir coverages
$`\theta`$ on `capacity` $`\Gamma`$ mol of sites per m² (one for all: they share the sites), each
neutral. A face reaction names them like species, with the port's Langmuir kinetics (each at its
coverage in the prefactor, $`\theta_0^{\,m}`$ forward and $`\theta_0^{\,m-\Delta}`$ back for a
reaction that fills $`\Delta`$ sites, `bare: true` for one that needs a bare site), Butler–Volmer
or Marcus–Hush–Chidsey. A chemical step on the sites (Tafel's `'2 Hads = H2'`) takes no `alpha`.
The surface stores $`\Gamma\,d\theta/dt`$ per area of the face, conserved with what its reactions
take and make; each result reports `interfaces['A|B'].theta` (by species) and `.bare`.

Ferrocene held at the end of a monolayer on gold, Chidsey's experiment, as a surface wave: the
voltammogram of a couple each on one site peaks at $`F^2\nu\Gamma/4RT`$ above the double layer's
charging current, at the couple's formal potential, where the sweep is slow against the
couple's rate constant $`k_s = k_0/\Gamma`$.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { aqueous, bath, metal, ohmic, triangle } from 'driftlet/kit';

const T = 298.15, G = 1e-6, ks = 10; // mol of sites per m²; the surface wave's rate constant, 1/s
const sol = aqueous(['K+', 'ClO4-'], { epsr: 0 });
const phi = sol.materials.water.species['ClO4-'].mu0 / FARADAY; // the solution's φ where 1 M ClO₄⁻ reads V = 0
const dev = compile({
  T,
  library: [sol, metal('Au')],
  regions: [
    { name: 'gold', material: 'Au', length: 1e-6 },
    { name: 'sol', material: 'water', length: 100e-9, grid: { minCells: 4 } }, // thin: its iR is small
  ],
  interfaces: {
    'gold|sol': {
      capacitance: { C: 0.2, zeroCharge: -phi }, // uncharged at V = 0
      diffuse: { epsr: 78.4 },
      surface: { Fc: { mu0: 0, capacity: G, theta0: 0.98 }, FcClO4: { mu0: 0, capacity: G, theta0: 0.01 } },
      reactions: [{ equation: 'Fc + ClO4- = FcClO4 + e-', k0: ks * G, alpha: 0.5 }],
    },
  },
  contacts: { left: ohmic({ carriers: ['e-'], V: -0.3 }), right: bath({ 'K+': 1000, 'ClO4-': 1000 }, { reference: 'ClO4-', V: 0 }) },
});
const rest = dev.solve(); // at −0.3 V: all but fully reduced
const sweep = triangle({ from: -0.3, to: 0.3, period: 120 }); // 0.01 V/s
const run = dev.advance({ from: rest, by: 60, V: { left: sweep }, record: { every: 0.5 } }); // the anodic sweep
const { current: I, V } = run.trace.terminals.left; // into the gold: anodic positive
const k = I.indexOf(Math.max(...I)), wave = (FARADAY ** 2 * 0.01 * 0.99 * G) / (4 * GAS_CONSTANT * T);
console.log(`peak at ${V[k].toFixed(2)} V, ${((I[k] - I[20]) / wave).toFixed(3)} F²νΓ/4RT above the charging current`); // => 0.00 V, 0.998
```

The starting coverages must sum to under 1 (a site is always left bare), so a monolayer starts
all but fully reduced, and $`\Gamma`$ of the couple is the coverages' sum times the capacity (0.99
of it here). The solution's participants scale the prefactor as at any face (ClO₄⁻ at its
$`c_{\mathrm{ref}}`$, 1 M, here). $`\alpha`$ belongs to the reaction as written: written as an
oxidation, as here, driftlet's $`\alpha`$ is the $`1-\alpha`$ of Laviron's papers, which give the
reduction's. The solution between the face and the reference adds its iR: keep it thin, or count
it. Only at a face with a metal on one side (a semiconductor's surface states aren't this).

### Membranes

A membrane thin against everything else (a lipid bilayer, 4–5 nm) is a face. Give it its
capacitance (about 0.01 F/m², 1 µF/cm²), and a species law `{ type: 'permeability', P }` for each
ion that crosses it, through channels or carriers. The flux is electrodiffusion across the
membrane in a constant field (Goldman–Hodgkin–Katz),

```math
N = P\,\frac{z u\,(c_L - c_R\,e^{z u})}{e^{z u} - 1}, \qquad u = \frac{\phi_R - \phi_L}{V_T}
```

toward +x, with $`c_L`$ and $`c_R`$ the concentrations and $`\phi_R - \phi_L`$ the drop at the
membrane's two planes. (It's Scharfetter–Gummel across the face, with $`D/h \to P`$, so the flux is
exactly zero where $`\bar\mu`$ is level.) The solutions on either side can be strictly neutral
($`\varepsilon = 0`$), each with its analytic `diffuse` layer, or resolve their diffuse layers on the
grid ($`\varepsilon > 0`$). Pumps and other transporters go on the same face as reactions with
saturating kinetics. A cell with its Na⁺/K⁺-ATPase, the outside on the left:

```js
import { compile } from 'driftlet';
import { aqueous, bath } from 'driftlet/kit';

const T = 310;
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
water.species.push({ name: 'A-', z: -1, cRef: 1000 }); // the cell's impermeant anions
water.materials.water.species['A-'] = { D: 1e-10, mu0: 0 };
const out = { 'Na+': 145, 'K+': 4, 'Cl-': 110, 'A-': 39 }, cyto = { 'Na+': 12, 'K+': 140, 'Cl-': 10, 'A-': 142 };
const dev = compile({
  T,
  library: [water],
  regions: [
    { name: 'out', material: 'water', length: 1e-5, c0: out },
    { name: 'in', material: 'water', length: 1e-5, c0: cyto },
  ],
  interfaces: {
    'out|in': {
      capacitance: { C: 0.01 },
      diffuse: { epsr: 74 },
      species: { 'K+': { type: 'permeability', P: 1e-8 }, 'Na+': { type: 'permeability', P: 4e-10 }, 'Cl-': { type: 'permeability', P: 4.5e-9 }, 'A-': 'blocked' },
      reactions: [{
        equation: '3 Na+(in) + 2 K+(out) + ATP = 3 Na+(out) + 2 K+(in) + ADP',
        fixed: { ATP: 50e3, ADP: 0 }, // ATP's hydrolysis free energy, J/mol (ADP and phosphate together)
        saturating: { vmax: 1.4e-7, K: { 'Na+': 25.8, 'K+': 1.5 } },
      }],
    },
  },
  contacts: { left: bath(out, { reference: 'phi', V: 0 }) }, // the right end is sealed: the cell's inside
});
const r = dev.solve(); // the pump–leak steady state
const m = r.interfaces['out|in'];
console.log(`V_m = ${(1e3 * (r.phi.at(-1) - r.phi[0])).toFixed(1)} mV, ${(1e3 * m.V).toFixed(1)} of it the membrane's own; pump ${m.rates[0].rate.toExponential(2)} mol/(m²·s)`); // => -76.0 mV, -74.3, 5.89e-8
```

`interfaces['A|B'].V` is the membrane's own drop, right less left, between its outer planes. The membrane
potential an electrode pair in the baths measures, and Goldman's equation gives, is φ's difference
between the two solutions (`r.phi` at the ends, or the terminals' V between two baths read by
`reference: 'phi'`), which adds the two diffuse layers' drops: −76.0 mV here against −74.3. (It is read where both sides are one material, or the face has gates;
between two materials the $`\phi`$ step is a Galvani difference, bookkeeping, and reading it throws
saying so.) A bath's terminal voltage is its reference's reading instead, so between two different
solutions it differs from $`\Delta\phi`$ by that reference ion's Nernst term; between two baths
read by `reference: 'phi'` the terminals read $`\Delta\phi`$ itself, and a held difference is a
voltage clamp. A cell without a pump has no resting steady state: `solve()` finds its Donnan
equilibrium, every permeant ion level across the membrane, which the real cell reaches only over
hours. Start a transient from the concentrations given (a cold `advance()`; it settles to rest
within milliseconds), or keep the gradients with the pump, as here.

Each permeant ion's one-way fluxes are in `interfaces['A|B'].oneWay`, `[toward +x, toward −x]`
(Ussing's unidirectional fluxes), whose difference is its `flux`.

### Voltage-gated channels

A link can be gated, as Hodgkin and Huxley's Na⁺ and K⁺ channels are: the face lists its `gates`,
each a fraction $`x`$ in [0, 1] with first-order kinetics in the membrane's voltage $`V`$, inside
less outside,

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

Gates need `gating: { inside, voltage }`, both physics and neither defaulted:
- `inside`: the name of the region whose $`\phi`$, less the other's, the rates read.
- `voltage`: the voltage the rates were fitted in. `'bath-to-bath'` is the voltage between two
  electrodes in the baths, what Hodgkin and Huxley (and nearly every published fit) measured;
  `'membrane'` is the membrane's own drop. They differ by the two diffuse layers in series with
  the membrane, and `compile` translates a bath-to-bath fit for them (the rates' midpoints and
  scales × k, C ÷ k, with $`k = 1 - C \sum_{\mathrm{sides}} \lambda_D/\varepsilon`$ from each side's
  composition), so published numbers go in verbatim. `dev.gating` reads `k`.

Hodgkin and Huxley's squid axon, space-clamped between two baths, from the kit
(`hodgkinHuxley({ T })` writes their three gates and their linear channels as conductance links:
`{ type: 'conductance', G: 360, gates: { n: 4 } }` is their K⁺ channel exactly, since
$`G\,(V_{i,L} - V_{i,R})`$ is $`g\,(E_i - V)`$ with $`E_i`$ the Nernst potential):

```js
import { compile } from 'driftlet';
import { aqueous, bath, hodgkinHuxley } from 'driftlet/kit';

const T = 279.45; // their 6.3 °C
const hh = hodgkinHuxley({ T });
// the leak is Cl⁻'s, so how little of it is inside sets the rest; A⁻ is the axoplasm's other anions
const sea = { 'Na+': 400, 'K+': 16, 'Cl-': 380, 'A-': 36 }, axoplasm = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 };
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
water.species.push({ name: 'A-', z: -1, cRef: 1000 });
water.materials.water.species['A-'] = { D: 5e-10, mu0: 0 };
const dev = compile({
  T,
  library: [water],
  regions: [
    { name: 'out', material: 'water', length: 1e-5, c0: sea },
    { name: 'in', material: 'water', length: 1e-5, c0: axoplasm },
  ],
  interfaces: {
    'out|in': {
      capacitance: { C: 0.01 },
      diffuse: { epsr: 86 },
      gates: hh.gates, // m, h, n
      gating: { ...hh.gating, inside: 'in' }, // their fit's voltage, 'bath-to-bath'
      species: { ...hh.species, 'A-': 'blocked' }, // Na⁺ (G·m³h), K⁺ (G·n⁴) and the leak (Cl⁻)
    },
  },
  contacts: { left: bath(sea, { reference: 'phi', V: 0 }), right: bath(axoplasm, { reference: 'phi', V: -0.065 }) },
});
const r = dev.solve(); // a voltage clamp at −65 mV, their rest
const { m, h, n } = r.interfaces['out|in'].gates;
console.log(m.toFixed(3), h.toFixed(3), n.toFixed(3), dev.gating['out|in'].k.toFixed(3)); // => 0.053, 0.596, 0.318, 0.988
const free = dev.advance({ from: r, by: 0.05, I: { right: 0 } }); // let go, it stays: no current held it there
console.log(`${(1e3 * free.terminals.right.V).toFixed(1)} mV after 50 ms`); // => -65.1 mV after 50 ms
```

The gates scale links and nothing else: they hold no charge (the small gating current of the
channels' voltage sensors is left out, as Hodgkin and Huxley left it out), and each ion still
crosses down its own $`\bar\mu`$, so the dissipation stays positive whatever they do. In steady
state each gate is at $`\alpha/(\alpha + \beta)`$; each result reports them as
`interfaces['A|B'].gates` (`{ m, h, n }`). Gates are a membrane's, a capacitive face's: a pinned
face's drop is its dipole, fixed, so a gate there would never move, and is refused.

A permeability link is GHK's, which rectifies: its conductance depends on the voltage, so a
permeability matches a conductance $`g`$ at one voltage only.

### Faces next to a conductor

A conductor has no $`\phi`$, so a face beside it takes no `dipole` or `step`. It has one of two
laws, and there's no default (leaving it out is refused, naming both): a double layer, or none.

```js nocheck
'Pt|sol': { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.4 }, reactions: [/* … */] } // a double layer
'Pt|sol': { phi: 'uncharged', reactions: [/* … */] }                                             // none
```

**Uncharged** (`phi: 'uncharged'`) is the limit $`C \to 0`$: the face holds no charge and no
displacement passes it ($`D = 0`$ at the electrolyte's edge, a zero-field condition on its Gauss law,
or beside a strictly neutral one its edge's neutrality), and $`V_F - \phi_{\mathrm{edge}}`$ is free.
Its reactions are its only law: what they take from the metal they give the solution at the same
instant, so there is no charging current, its impedance has no $`C_{dl}`$ arc (Randles' circuit
with $`C_{dl} = 0`$), it reads the edge's concentrations with no Frumkin correction, and at rest it
sits at each couple's Nernst level exactly. It needs at least one reaction (with none its metal
would be disconnected from the solution: a blocking electrode is a double layer's), and takes no
`zeroCharge`, `diffuse`, `inner` or `surface`. It's the textbook simulation's electrode, the one
voltammetry and the Levich line are worked out for. Beside a resolved electrolyte (ε > 0) carrying a
current, the zero field at the wall where the bulk has one leaves a Debye-thin space charge there,
which moves the rate's prefactor by a part in $`\lambda_D \cdot c'/c`$.

**A double layer** (`capacitance: { C, zeroCharge }`) ties the other side's $`\phi`$ tied to the conductor's level $`V_F`$ (the carrier's $`\bar\mu`$ as a
voltage): the displacement toward the other side is
$`C \cdot (V_F - \mathtt{zeroCharge} - \phi_{\mathrm{plane}})`$, which is the conductor's surface
charge (`electrodes['A|B'].charge`). Beside a strictly neutral electrolyte it needs `diffuse` for the
countercharge. `zeroCharge` is where the capacitor holds no charge, and it is never defaulted:

- **an electrode potential against a named couple**, the form a measured potential of zero charge
  comes in: `{ E, vs: { equation, at, fixed } }`, E volts against a reference electrode of that
  couple in the solution beside the face at the composition `at` (any of that solution's species, so
  the bulk's composition can be given whole; it must name the couple's, every species of a statistics
  model they're in, and with an adsorbate every ion). Against Ag/AgCl in 1 M chloride:
  `{ E: 0.2, vs: { equation: 'AgCl + e- = Ag + Cl-', fixed: { AgCl: -109.789e3, Ag: 0 }, at: { 'Cl-': 1000 } } }`,
  or with the kit's electrode, `{ E: 0.2, vs: { ...AgAgCl, at: { 'Cl-': 1000 } } }` (read through
  its ion and offset, as a bath's reference is; spread with its `fixed` or `equation` edited, so that
  they no longer give its offset, it's refused: write that couple alone). It doesn't depend on how the solution's
  $`\mu^\circ`$ are anchored.
- **a number**: $`V_F - \phi_{\mathrm{plane}}`$ at zero charge, in the model's own gauge
  ($`\bar\mu = \mu^\circ + RT\ln(c/c_{\mathrm{ref}}) + zF\phi`$). `vacuumZeroCharge` in `driftlet/kit`
  estimates one from a work function ([alignment guide](alignment.md)).

An electrode is a conductor region with `reactions` at its face, the metal's electrons taking
part on its side at its Fermi level, behind a contact that holds the electrons
(`ohmic({ carriers: ['e-'], V })`). Nothing crosses a metal's face but by a reaction.

Not built yet (each refused by name): a face between two conductors, and a conductor's carrier continuing across its face as a species (e⁻ into a
semiconductor). A metal against a semiconductor is a [contact](#contacts) on the semiconductor's
end: `ohmic()`, or a pinned barrier with its carriers at their emission velocities (a Schottky
contact). Where a conductor's carrier is a species of the other side too (a metal region beside
silicon), its face blocks it, and says so: `species: { 'e-': 'blocked' }`, a gate's or an
insulator's capacitance with nothing crossing. Left out, the face is refused, naming the contact:
written as an electrode's face, a metal region on n-Si had passed nothing at any V, where its
writer meant an ohmic contact.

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
`fixed` (J/mol), and `fixed` names nothing else (a species there is an error). Charge must
balance. The rate is mass action,
$`r = k_f \prod_{\nu<0} c^{|\nu|} (1 - e^{-A/RT})`$ with $`A = -\sum \nu\bar\mu`$ the affinity. That's
$`k_f \prod c_R - k_b \prod c_P`$, with $`k_b`$ fixed by the standard potentials for ideal statistics.
Equilibrium is exactly $`A = 0`$ under any statistics: the prefactor is in concentrations, the
affinity in activities, so the backward one-way rate is $`k_f \prod c_R\, e^{-A/RT}`$, and under
non-ideal statistics the $`k_b`$ that implies carries the activity coefficients. `kf` maps material
names to forward rate constants (a number each, in units making r mol/(m³·s)), and the reaction
runs only in those materials.

That split is a choice of kinetics, the textbooks' (Sze; Selberherr) and the one SRH, Auger and
radiative coefficients are measured against: the prefactor is a rate of encounters, so it counts
concentrations, and the affinity carries the thermodynamics, so detailed balance holds under any
statistics. The other choice puts activities in the prefactor: generalised Planck emission (Würfel)
makes the radiative rate $`\propto e^{\Delta\mu/kT}`$ at fixed absorptivity, which is the activity
form. Neither is exact under degeneracy: band filling lowers the absorptivity that generalised
Planck holds fixed, and for a direct gap the transitions conserve k, which neither form follows.
Explicit kinetics in activities are a reaction you write out with the activities you mean.

**SRH (trap-assisted) recombination** replaces `kf` with `srh`, a map from material names to
`{ tauN, tauP, n1 }`, on `'e- + h+ = 0'`:
$`r = n p (1 - e^{-A/RT}) / (\tau_p (n + n_1) + \tau_n (p + p_1))`$, with lifetimes in s and $`n_1`$ as
for [interface SRH](#interfaces) (default the intrinsic level, each node's in a graded region, and
$`p_1 = n_i^2/n_1`$ there). It's what explicit trap species reduce to when the traps are few and
fast, without them. Where their charge matters, write them out: two immobile species (D = 0) for
the trap's charge states, filled and emptied by `'e- + X0 = X-'` and `'X- + h+ = X0'`
(acceptor-like) at rates $`k_n = 1/(\tau_n N_t)`$ and $`k_p = 1/(\tau_p N_t)`$, the filled state's
$`\mu^\circ`$ an electron's $`\mu`$ at $`n_1`$ above the empty one's. In steady state they recombine
at the rate above exactly, each node keeps its own trap total, and the trapped charge is in
Poisson's equation. The kit's `trap(piece, { density, tauN, tauP, n1 })` writes them from the same
numbers: `{ library, bulkReactions, c0, trap }`.

```js nocheck
bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }]
```

**Auger recombination** replaces `kf` with `auger`, a map from material names to `{ Cn, Cp }`
(m⁶/(mol²·s); `units.cm6PerS` converts the usual cm⁶/s per particle²), on the same reaction:
$`r = (C_n n + C_p p)\, n p\, (1 - e^{-A/RT})`$, which is $`(C_n n + C_p p)(np - n_i^2)`$ for
Boltzmann carriers. Recombination by several routes is several reactions, each with its own law;
radiative recombination is mass action, `kf: { Si: units.cm3PerS(B) }`.

```js nocheck
bulkReactions: [
  { equation: 'e- + h+ = 0', auger: { Si: { Cn: units.cm6PerS(2.8e-31), Cp: units.cm6PerS(9.9e-32) } } },
  { equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } },
]
```

**A reservoir** is a fixed participant: a supply from outside the device's 1D (O₂ reaching a film
of water from the air above it) is `{ equation: 'Air = O2', fixed: { Air: muSat }, kf: { water: k } }`,
whose rate is $`k_f (1 - c/c_{sat})`$, linear in $`c`$ and still zero at $`A = 0`$. A photon
reservoir, `{ equation: 'photon = e- + h+', fixed: { photon: units.eV(3) }, kf: { Si: 0.1 } }`,
generates at `kf` (mol/(m³·s)) while its $`\mu`$ sits well above the gap, and reversibly: for
light as a set rate, use `light`. A steady solve reaches either at one sun the same way, ramping
the rate up from the dark device's ([numerics](numerics.md)).

Each result reports `bulkReactions[k]`: `{ path, equation, rate, total, regions }`, the net
forward rate at every node (mol/(m³·s)), its total through the cross-section (mol/(m²·s)), and the
regions it runs in.

## Light

```js nocheck
light: {
  sun: { material: 'Si', flux: 1e-3, alpha: 1e6 },                 // a beam: mol/(m²·s) of photons, absorbed at α (1/m)
  blue: { flux: 1e-3, alpha: { AlGaAs: 2e7, GaAs: 1e6 } },         // a beam several materials absorb: each one's α, no material
  lamp: { material: 'Si', rate: 10, from: 0.9e-6, to: 1.1e-6 },    // or a uniform rate, mol/(m³·s), over [from, to]
}
```

A light source is generation at a rate the device doesn't set: each absorbed photon makes
`makes` (`'e- + h+'` by default), whatever the carriers' levels. A beam is Beer–Lambert's,
$`G = \Phi\alpha\,e^{-\alpha\,\mathrm{depth}}`$, entering from the left (`toward: '+x'`, the
default) or the right (`'-x'`), its depth the path through its own `material`: other materials
are transparent to it, and what isn't absorbed leaves the device. Each node takes what is
deposited in its box, so the total generated is $`\Phi(1 - e^{-\alpha d})`$ on any grid. `from` and
`to` (device x, m) bound either kind.

**One beam through several materials** is one source, with `alpha` by material and no `material`. It is
absorbed along its path, so what a window takes never reaches the layer behind it, at any
thickness of either:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// blue light through a p-AlGaAs window into a GaAs junction
const alloy = semiconductor('GaAs', { material: 'AlGaAs' });
alloy.materials.AlGaAs.species['h+'].mu0 = units.eV(1.80); // its gap; the mobilities are still GaAs's
const dev = compile({
  T: 300, library: [alloy, semiconductor('GaAs')],
  regions: [
    { name: 'window', material: 'AlGaAs', length: units.um(0.1), acceptors: units.perCm3(1e18) },
    { name: 'emitter', material: 'GaAs', length: units.um(0.5), acceptors: units.perCm3(1e17) },
    { name: 'base', material: 'GaAs', length: units.um(2.5), donors: units.perCm3(1e17) },
  ],
  interfaces: { 'window|emitter': { step: { species: 'e-', value: units.eV(-0.23) } } },
  contacts: { left: ohmic({ carriers: ['h+'], V: 0, phi: 'uncharged' }), right: ohmic({ carriers: ['e-'], V: 0, phi: 'uncharged' }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { AlGaAs: 4e8, GaAs: 4e8 } }],
  light: { blue: { flux: 1e-3, alpha: { AlGaAs: 2e7, GaAs: 1e6 } } },
  grid: { hmin: units.nm(0.5), hmax: units.nm(25) },
});
const share = (r) => { const { absorbed, transmitted } = r.light.blue; return [absorbed.window, absorbed.emitter + absorbed.base, transmitted].map((x) => `${(100 * x / 1e-3).toFixed(1)}%`).join(', '); };
console.log(share(dev.solve())); // => 86.5%, 12.9%, 0.7% (the window, the GaAs, and out of the back)
console.log(share(dev.edit({ 'regions/window/length': units.nm(25) }).solve())); // => 39.3%, 57.6%, 3.0%
```

A material `alpha` doesn't name is transparent to the beam. Two sources of one material each are two beams, and each takes all of its
own flux; where two have the same flux and go the same way, the result asks whether they were meant as one (`definition.beam-twice`).

For the AM1.5G reference spectrum in crystalline silicon at 300 K, use
`light: siliconSunlight()` from [the kit](kit.md#sunlight).

**A call turns it, as it does a voltage.** `light` is a control of `solve` and `advance`: a multiple of
what the definition gives, for every source or by name.

```js nocheck
dev.solve({ from, light: 0.5 });                                        // every source at half
dev.solve({ from, light: { sun: 0.1 } });                               // one by name, the others as they were
dev.advance({ from: lit, light: 0, I: { right: 0 }, by: 1e-4 });        // the lamp off: the photovoltage decays
dev.advance({ from, light: { sun: pulse({ width: 1e-6, amplitude: 1 }) }, by: 5e-6 }); // any waveform a voltage takes
```

1 is the definition's light and 0 is dark: the device without the source, at equilibrium with its
terminals at one voltage. It is a multiple, not a flux: with the definition at one sun
(`siliconSunlight()`), it reads in suns. What a call doesn't name keeps the light of the state it starts
from, through `edit`, `carry` and `regrid` too, and `impedance`, `stability` and `branch` read the
state's. Switching a light off at an open circuit and following the voltage is how lifetimes are
measured: [a template](templates.md#a-lamp-switched-off-the-photovoltages-decay).

Each result reports `light[name]`: `{ rate, total, multiple }`, the events it makes at every node
(mol/(m³·s), each making `makes`; `NaN` outside its material), their total through the
cross-section (mol/(m²·s)), read as `bulkReactions` are, and the call's multiple. A beam also says where its
photons went: `absorbed`, by region, and `transmitted`, what leaves the device; together they are its flux.

It is a driven source, not a reservoir: its rate doesn't depend on the quasi-Fermi splitting, so
there is no stimulated emission in it, and detailed balance with the light (Shockley–Queisser's)
appears only if you add radiative recombination yourself. Its `alpha` and its place are the
definition's: to change them, `dev.edit({ 'light/sun/alpha': 1e5 })`, and [carry](#regrid-edit-and-carry)
the state over. (A flux or rate of 0 in the definition is dark too, and no multiple lights it.) ([Internals](internals.md#light) has the second-law book that counts what
the light brings in, and its reciprocity with the dark device's response.)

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
    V: 0, // the terminal's drive where a call names none: V, or I, or V behind R
    terminal: 'e-', // the species whose voltage V is
    species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 }, 'Cl-': 'blocked' },
    phi: 'bulk', // 'bulk' | 'uncharged' | { type: 'pinned', zeroCharge }; or capacitance: { C, zeroCharge }
  },
  right: { bath: { c: { 'Na+': 10, 'Cl-': 10 }, reference: 'Cl-' }, V: 0 },
}
```

The kit writes the two common ones: `ohmic({ carriers, V })` (each carrier held in equilibrium
with a metal, `'bulk'`) and `bath(c, { reference, V })`. A contact left out, or one with no
species and no plate, is a sealed end: nothing passes it, and it takes no drive.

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
  equilibrium with the outside level. It lies between `'blocked'` (v → 0) and `'equilibrium'`
  (v → ∞): a contact's surface recombination velocity, or thermionic emission over a Schottky
  barrier (below).
- `'blocked'`: no flux.

At a conductor's contact the carrier is held in equilibrium, and a contact resistance is a series
resistance behind the terminal, the drive's `R` (a conductance link there is refused, saying so).

A contact holding several species in equilibrium fixes the composition at its end: with Ag⁺ and
e⁻ both held in a silver halide, its electron and hole densities follow from their levels and
neutrality, not from `c0`. Read them from the result.

**`bath`** (instead of `species` and `terminal`): the outside phase is a composition `c` read by
a `reference`. The chemical potential of each species in the bath is
$`\mu_i = \mu_i^\circ + RT\ln(c_i/c_{\mathrm{ref},i}) + RT\,\mathrm{ex}_i(c)`$.
The [statistics model](statistics.md) supplies the dimensionless excess $`\mathrm{ex}_i(c)`$ at the
bath's composition, for example $`\ln\gamma_i`$ for Debye–Hückel or
$`-\ln(1-\sum_j c_j/c_{\max})`$ on a shared lattice. Ideal species have zero excess. The model
uses the material's standard levels and reference concentrations, with the excess measured
relative to the ideal law at the same concentration. The composition must fit the model, leaving
vacant sites on a lattice and lying on Debye–Hückel's dilute branch. The contact holds each linked species'
electrochemical potential in equilibrium with the bath, and the terminal's V is what the reference
reads:

- **a species of `c`** (`'Cl-'`): an electrode reversible to that ion; V is the ion's own level.
- **a kit electrode** (`AgAgCl`, `RHE`): a real reference electrode's wire, dipped in the bath itself: a
  constant from its ion's level there ($`-\mu^\circ_{\mathrm{AgCl}}/F`$ below Cl⁻'s for Ag/AgCl, evaluated
  at the device's T from 0 to 50 °C, with 1.138 V at 25 °C). So `AgAgCl` moves with the bath's chloride
  (0.340 V against SHE in 10 mM; the saturated-KCl electrode of a data sheet, 0.197 V, has its own
  solution), and a hydrogen electrode with its pH. `SHE` dipped so is an RHE, and warns off 1 M H⁺,
  `definition.she`, with the `offset` that makes it read SHE. Between two alike
  the constant cancels; against a metal electrode it is what makes V the cell's voltage.
- **`'phi'`**: V is the bath's own $`\phi`$, an ideal salt bridge (no junction potential), the
  convention by which membrane potentials are $`\phi`$ differences. Allowed only where it is
  exact: every bath of the device read so, in one material with ideal statistics.

There is no default reference. The composition is neutral (with the end region's fixed charge),
and it accounts for every species that moves in the end material: each is in `c` (a trace,
`1e-6` or so, for one the bath holds none of: a reservoir holds it at ~0, it doesn't wall it in)
or named in `sealed`, held back by the bath. A bath's φ law is `'bulk'`; a bath that seals a
charged species beside a material of $`\varepsilon > 0`$ takes `phi: 'uncharged'` instead (the
refusal names the choices). `material` names the bath's own material where it is another than
the end's (a solution against an ion exchanger or a gel): its composition is then neutral by
itself, and the end node takes its levels through a Donnan step. The excess is evaluated in the
bath's own material in that case, using its whole listed composition, including species absent
from the end. Otherwise it is evaluated in the end material with its grade at the contact.
A species omitted from `c` contributes zero to the bath's occupancy or ionic strength.

**`phi`**, required whenever any species connects at the contact (but in a device that holds no
charge anywhere: its species all neutral, no fixed charge, and no φ law but `'uncharged'` written at
a contact or face. Its φ then decouples whatever its ε, Laplace's equation with zero field at both
ends setting it only to a constant nothing reads: it isn't solved for, and `r.phi` reads `NaN`, as in
a strictly neutral material of neutral species):
- `'bulk'`: the end node is plain bulk, locally neutral, with no double layer at the contact
  (ohmic contacts, baths). The outside takes whatever surface charge that needs. Beside a
  material of $`\varepsilon > 0`$ this holds the end neutral in place of its Gauss law, which is
  passive only while every charged species there is held in equilibrium, so it is refused where
  one is blocked or passed at a rate (one carrier of `ohmic({ carriers })`, a surface velocity,
  an electrode's spectator ion): the refusal names the plate to give instead.
- `'uncharged'`: no displacement passes the contact ($`D = 0`$): zero field there, the material
  continuing past it.
- `{ type: 'pinned', zeroCharge }`: a metal plate on the end, $`\phi_{\mathrm{edge}} = V - \mathtt{zeroCharge}`$.
  This is what a "fixed $`\phi`$" boundary honestly means. `zeroCharge` is a number, $`V - \phi`$
  at the end where the plate holds no charge, or `'neutral'`: the alignment at which this end is
  neutral at equilibrium, computed once at compile (what `'bulk'` is with every species held; the
  plate then holds the field's charge in transients and under a rate link's current). For
  example, a Schottky barrier $`\phi_B`$ on n-type material with $`\mu^\circ_{\mathrm{e}^-} = 0`$ is
  `zeroCharge: φ_B`. On p-type silicon a barrier $`\phi_B`$ for holes is `zeroCharge: E_g − φ_B`: either way it is
  $`E_c - E_F`$ at the metal (eV), because the library's h⁺ has the gap for its $`\mu^\circ`$. With a carrier linked in equilibrium, a pinned contact sets that carrier's
  density at the edge,
  $`c_{\mathrm{edge}} = c_{\mathrm{ref}} \exp\big((z F\,\mathtt{zeroCharge} - \mu^\circ)/RT\big)`$, so a contact
  that injects holes at $`N_v`$ (their `cRef`, $`\mu^\circ = 0`$) is `zeroCharge: 0`, and a 0.5 eV
  barrier for them is `zeroCharge: -0.5`. A plate that comes out holding more
  carriers than a solid has atoms, its sign turned over or the other band's edge meant, says so (`definition.barrier`). This is the contact for a layer of one carrier with
  nothing to neutralise it (a hole-only organic diode), where local neutrality can't hold.
- `capacitance: { C, zeroCharge }` (in place of `phi`): a gate or Stern layer to a conductor at
  the terminal voltage V. The displacement into the device is
  $`C \cdot ((V - \mathtt{zeroCharge}) - \phi_{\mathrm{edge}})`$, so `zeroCharge` is the value of
  $`V - \phi_{\mathrm{edge}}`$ at which the plate carries no charge: the potential of zero charge
  of an electrode, or for a gate the flat-band voltage less the semiconductor's bulk $`\phi`$
  ($`V_{\mathrm{FB}} = \mathtt{zeroCharge} + \phi_{\mathrm{bulk}}`$). So to start uncharged at
  V = 0, give `zeroCharge` = −φ_bulk, which the material's composition sets (`r.phi` far from
  the face, after a solve). The plate's charge is `r.terminals[name].charge`.

An ideally blocking electrode (inert: no reactions, nothing crossing) is a contact with no
terminal species and no links, `{ V, phi: { type: 'pinned', zeroCharge } }`: the solution's
diffuse layer, resolved on the grid, is its whole double layer, and a Stern layer in series is
`capacitance: { C, zeroCharge }` in place of the pinned law.

A Schottky contact is that pinned barrier with its carriers passing at their emission velocities:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const v = 2e4; // m/s: Bethe's thermionic-emission velocity, A*T²/(F N_c)
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: units.um(2), donors: units.perCm3(1e16) }],
  contacts: {
    left: {
      V: 0, terminal: 'e-',
      species: { 'e-': { type: 'velocity', v }, 'h+': { type: 'velocity', v, offset: 0 } },
      phi: { type: 'pinned', zeroCharge: 0.85 }, // a 0.85 eV barrier (μ°_e⁻ = 0 in the library's Si)
    },
    right: ohmic({ V: 0 }),
  },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(40) },
});
const on = dev.solve({ from: dev.solve(), V: { left: 0.3 } }); // forward: the metal raised 0.3 V
console.log(on.terminals.left.current.toFixed(1), on.terminals.left.links['e-']); // => 50.7, velocity
```

With $`v = A^* T^2/(F N_c)`$ ($`N_c`$ in mol/m³, the data library's `cRef` for e⁻) the forward
current is thermionic emission's, $`J = A^* T^2 e^{-\phi_B/V_T}(e^{V/V_T} - 1)`$, lowered where the
drift–diffusion through the depletion region can't keep up (Crowell and Sze's combination): here
4% short of it. With `'equilibrium'` links instead (an infinite velocity) the barrier passes
whatever the semiconductor brings to it, which is the diffusion theory of the Schottky diode:
there, 23 times more current. Neither has image-force lowering or tunnelling.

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
ports: {
  tap: {                         // its name: letters, digits and - _ . +
    region: 'n',                 // the region's name
    window: [0.9e-6, 1.1e-6],    // [x0, x1] in device x, m (default: the whole region)
    V: 0,                        // its drive where a call names none: V, or I, or V behind R
    terminal: 'e-',              // the species whose level V is
    species: { 'e-': 'equilibrium' },
  },
}
```

The window holds exactly `x1 − x0` of exchange, electrode and capacitance however the grid
falls: each node whose box reaches into it takes the part of its box inside. A window of no width
is refused (at a point, the host is a face or a contact). A port that acts on no node at all is
refused too.

On a [conductor region](#materials), a port is a wire to the whole conductor: it takes no window,
only the conductor's carrier, and a conductance link's `G` is per area (S/m², a resistance
$`R \cdot A`$ to the port's voltage as $`G = 1/(R \cdot A)`$). That's how a floating electrode is tied
to ground through a resistor, or a floating conductor between two capacitive faces (a floating
gate, which otherwise keeps its charge through any steady solve) is charged: held at a voltage,
then left charged at `I: 0`.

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
the cells halve. The window defaults to the whole region, so give it a gap from that contact (its
drop then sits across the gap, and the current has its limit), or block the species there. A port
that exchanges only neutral species carries no current, so it takes no drive.

A port driven by a current floats to whatever voltage delivers it: with a conductance `G` per
volume over a window of width $`w`$, about $`I/(G w)`$ above the window's level for that species. So
`G` decides how the current is shared across the window, not how much enters. A small `G` spreads
it evenly, like a current source; a large one pins the window near the port's level, and the
current enters wherever the species is drawn away fastest. At `I: 0` the port still ties that
species' level together across its window (a large `G` shorts the window for it: the port's
`shunt` readout is what passes from node to node through it), so keep such windows narrow.

An exchange link's source is linear in $`\mu_{out} - \mu`$, so it grows without bound as the
species runs out ($`\ln c`$). A supply limited by diffusion through a film above the window, such
as O₂ reaching a thin layer of water from the air, is linear in $`c`$ instead: for that, a
[bulk reaction](#bulk-reactions) with the outside phase as a fixed participant.

A held level can also stand in for a supply. In a 1D MOS capacitor without a port, inversion
electrons arrive only by generation or by diffusion from the back contact. The steady state
still solves (to equilibrium), but they can't follow a signal faster than that supply: the
impedance gives the low-frequency C–V only below a knee set by the time the inversion charge
takes to refill, and the high-frequency curve above it. A port holding the electrons beside the
oxide, as source and drain would, supplies them at once, and the device shows the low-frequency
C–V at any frequency (a conductance link instead puts the knee where you choose).

### Electrodes spread through a window

A port can hold an electrode: a metal whose carrier sits at the port's level, reacting all
through the window rather than at one face. That's the floor under a thin film of electrolyte, the
walls of a crevice or a pit, or the matrix of a porous electrode, wherever the metal conducts well
enough to be one level. Give the port its `reactions` (Butler–Volmer or Marcus–Hush–Chidsey, as
at a face), the carrier as its `terminal` (a declared species; it need be in no material), and
the electrode's `area` per volume of the window, one number:

```js nocheck
species: [{ name: 'e-', z: -1 }, /* … */],
ports: {
  iron: {
    region: 'film', terminal: 'e-', V: -0.5,
    area: 1 / 100e-6,           // m²/m³: a film 100 µm thick on the metal
    reactions: [ // (illustrative rates)
      { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5 },
      { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O: -237.13e3 }, k0: 3e-9, alpha: 0.125 },
    ],
  },
}
```

Each node's rate per area is the face's law, with the region's species at that node and the
carrier at activity 1 and level $`V`$. Times the area per volume, it makes and consumes the
region's species there, and the electrons it takes or gives are the port's current. Held at a
voltage, the port is a potentiostat. At `I: 0` the reactions settle at the mixed potential, the
corrosion potential where anodic and cathodic currents cancel over the window, while each node
can be a net anode or a net cathode (`ports[name].nodeCurrent` reads which). An electrode that's
the device's only path for current passes none whatever its drive: it holds `V: 0`, which also
fixes the level the solution's φ is read against.

In 1D, a film on a metal is a slice along the metal: the film's thickness enters through `area`,
and through a bulk reaction for anything that reaches the film from above. Where the thickness
varies, give the device its [cross-section](#geometry) too, so that ions travelling along the film
squeeze through where it thins. The region must be strictly neutral ($`\varepsilon = 0`$), as in
porous-electrode theory: each spot's double layer is below the grid, so the reactions can't leave
the solution charged (give the port a [capacitance](#a-capacitance-through-a-window) for the
double layer's charge).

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
`'H+ + e- = Hads'`, passes no electron: give it `k0` and no `alpha`. A reaction with `bare: true`
runs only on bare metal, needing a bare site even where it fills none ($`m \ge 1`$): a metal
dissolving, blocked by a film. (So `bare` isn't symmetric under writing a reaction backwards.)
Equilibrium is exact throughout, from the affinity. A species' `theta0` is its starting coverage
(not the bare fraction). Surface species carry no charge, so an adsorbed redox couple balances
its electrons through the solution: `'Oads + e- = Rads + Cl-'`.

```js nocheck
ports: {
  iron: {
    region: 'film', terminal: 'e-', V: 0, area: 1 / 100e-6,
    surface: { 'Fe(OH)2': { mu0: -490e3, capacity: 2e-5, theta0: 1e-6 } }, // theta0: the start
    reactions: [ // (illustrative rates)
      { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5, bare: true },  // dissolves where bare
      { equation: 'Fe(s) + 2 OH- = Fe(OH)2 + 2 e-', fixed: { 'Fe(s)': 0 }, k0: 1e-4, alpha: 0.5 }, // the film forms, on bare sites
      { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O: -237.13e3 }, k0: 3e-9, alpha: 0.125 }, // on film or not
    ],
  },
}
```

A film forms where the potential and the pH favour it, through its own thermodynamics, and blocks
what needs bare metal: the dissolution current climbs with potential, peaks, and falls as the film
covers the metal, the active–passive curve. Each node's surface stores $`\Gamma\,d\theta/dt`$ per area
of electrode, so filling it passes a current, and what passes through a surface is conserved with
it. It's a monolayer picture: a real passive oxide is nanometres thick, grows, and breaks down
under chloride, none of which a coverage has.

Cautions:
- **A film's μ° is a fitted number.** A monolayer given a bulk hydroxide's ΔG°f passivates iron far
  into neutral water, so choose it to put the passivation where the metal's chemistry does.
- **Without a double layer, passivation can jump.** With no capacitance the potential follows the
  kinetics instantly, and when the last active patch covers over, the potential where no current
  flows can vanish from the active branch: a discontinuity, where a transient stops. Give the port
  a [capacitance](#a-capacitance-through-a-window) and it's a quick, continuous swing, as on a real
  electrode.

### A capacitance through a window

A port can hold charge across a capacitance spread through its window: per area of electrode,
$`\sigma = C\,(V - \mathtt{zeroCharge} - \phi)`$ on the port's side (C in F/m²), with `area` per volume
as for reactions, and the window holds the opposite. Each node's charge balance gains $`a\sigma`$:
Gauss's law averaged across the section, $`-\partial_x(\varepsilon\,\partial_x\phi) = \rho + a\sigma`$,
and at $`\varepsilon = 0`$ neutrality $`\rho + a\sigma = 0`$, the mobile species rearranging to supply
it (counter-ions in, co-ions out). The port passes the charging current, none in a steady state.
`zeroCharge` is in the frame a contact's is: $`V - \phi`$ at zero charge, with $`\phi`$ the device's
own, which a bath or contact sets; to have a port uncharged at its V, give `zeroCharge` = V − φ at
its window (`r.phi` after a solve). Capacitances on overlapping windows add (a channel's top and
bottom gates). A capacitance alone, driven by a current, only charges: `advance()` follows it,
and `solve()` returns `ok: false` (there's no steady state, as for a gate contact driven by one).
The port's charge is `r.terminals[name].charge`.

```js nocheck
// a thin-film transistor: the gate along a 10 nm channel through 1 mF/m² (35 nm of SiO₂)
gate: { region: 'channel', V: 1.5, area: 1 / 10e-9, capacitance: { C: 1e-3, zeroCharge: 0.3 } }
// a porous electrode's double layer, alongside its reactions
iron: { region: 'film', terminal: 'e-', V: 0, area: 1e4, capacitance: { C: 0.2, zeroCharge: -0.4 }, reactions: [/* … */] }
```

A volumetric capacitance $`C^*`$ (F/m³, an organic electrochemical transistor's) goes in per
area of a nominal electrode: `area: 1 / t, capacitance: { C: Cstar * t }` for a film t thick. The
gate charges the carriers through their own chemical capacitance too, in series, so $`dQ/dV_G`$
comes out below $`C^*`$.

That's the gradual-channel approximation of a field-effect transistor, exact for a thin film
with no body (a TFT, an organic or oxide transistor) while the channel is long against the gate
dielectric, and failing where it pinches off (where the 2D field takes over). It's also the
Bernards model of an organic electrochemical transistor, cable theory for an axon's membrane,
and a porous electrode's double layer. In a pore, which C to give depends on the pore's width
against the Debye length; `ports[name].beta` reads the ratio of the port's capacitance to the
ions' own, and past 1 (activated carbon, low salt) the model has left de Levie's transmission
line ([internals](internals.md#ports)).

### A membrane through a window: gated channels

A port with a capacitance can carry [gates](#voltage-gated-channels), as a face can: at each node of
its window, each gate is a fraction open with Hodgkin–Huxley kinetics in the voltage across the
port's capacitance there, $`V_m = \phi - (V - \mathtt{zeroCharge})`$, and its conductance links name
the gates that scale them (`G × m³h`). That's a membrane all along a region, between it and an
outside held by the port: an axon's, with x running along the axon. Per volume of axoplasm, a
cylinder of radius a has $`2/a`$ of membrane (`area`). Give the port the outside's composition as a
`bath: { c, reference }`: read by `reference: 'phi'`, its V is the outside's $`\phi`$ (held at 0,
with `zeroCharge: 0`), and each linked ion's level there follows from the composition,
$`(\mu^\circ + RT\ln(c_{out}/c_{\mathrm{ref}}))/(zF)`$ against it, as an `offset` would give it. A
conductance link's current is then $`G\,(V_{i,out} - V_i)`$, which is $`g\,a_m (E_i - V_m)`$:
Hodgkin and Huxley's linear channel, with $`E_i`$ the Nernst potential at the inside's
concentration there. The kit's `hodgkinHuxley({ T })` writes their gates and links per area of
membrane; a port's `G` is per volume, so `hodgkinHuxley({ T, area })` writes each times `area`:

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { aqueous, bath, hodgkinHuxley, pulse, shift } from 'driftlet/kit';

const T = 291.65, VT = (GAS_CONSTANT * T) / FARADAY; // 18.5 °C
const area = 2 / 238e-6; // a squid giant axon, radius 238 µm: m² of membrane per m³ of axoplasm
const hh = hodgkinHuxley({ T, area }); // per volume: each G times area
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
water.species.push({ name: 'A-', z: -1, cRef: 1000 }); // the axoplasm's impermeant anions
water.materials.water.species['A-'] = { D: 0, mu0: 0 };
const axoplasm = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 };
// the outside, as far as the channels go: Hodgkin and Huxley's reversal potentials
const E = { 'Na+': 0.05, 'K+': -0.077, 'Cl-': -0.054387 }, z = { 'Na+': 1, 'K+': 1, 'Cl-': -1 };
const sea = Object.fromEntries(Object.keys(E).map((s) => [s, axoplasm[s] * Math.exp((z[s] * E[s]) / VT)]));
const dev = compile({
  T,
  library: [water],
  regions: [{ name: 'axon', material: 'water', length: 0.02, c0: axoplasm }],
  ports: {
    membrane: {
      region: 'axon', V: 0, area,
      capacitance: { C: 0.01, zeroCharge: 0 },
      bath: { c: sea, reference: 'phi' },
      gates: hh.gates,
      species: hh.species,
    },
  },
  contacts: { left: bath(axoplasm, { reference: 'phi', V: -0.065 }) }, // an electrode in the axoplasm; the far end sealed
  grid: { hmin: 5e-4, hmax: 5e-4 },
});
const rest = dev.advance({ by: 0.02, promise: false }); // cold: from c0, the membrane settling to rest
const stim = shift(pulse({ start: 1e-4, width: 5e-4, amplitude: 20 }), rest); // A/m², 0.1 ms from now
const probes = [{ x: 0.005, quantity: 'phi' }, { x: 0.015, quantity: 'phi' }];
const run = dev.advance({ from: rest, by: 2e-3, I: { left: stim }, promise: false, record: { every: 1e-5, probes } });
const peakAt = (v) => run.trace.t[v.indexOf(Math.max(...v))];
const [near, far] = run.trace.probes;
console.log(`rest ${(1e3 * rest.ports.membrane.Vm.at(-1)).toFixed(1)} mV; the spike peaks at ${(1e3 * Math.max(...near)).toFixed(0)} mV and travels at ${(0.01 / (peakAt(far) - peakAt(near))).toFixed(0)} m/s`); // => -65.0 mV, 25 mV, 19 m/s
```

With the axoplasm strictly neutral and the outside held (no resistance outside), the ions'
drift along x and the membrane's charging are cable theory, without its being put in: the spike
propagates at Hodgkin and Huxley's speed (they computed 18.8 m/s by hand for this axon; the 19
here is read off probes 10 µs apart, on 0.5 mm cells, under `promise: false`). A myelinated axon
is regions of one axoplasm, each node of Ranvier and each internode its own, with a port each:
the nodes' gated, the internodes' a small capacitance (myelin) and nothing else. Each result's
`ports[name]` reports the gates at each node of the window, `gates[name][j]`, and the voltage they
follow, `Vm[j]`.

What a transient starts from. A cold `advance()` starts at each region's `c0` with every plate
uncharged, so the membrane starts at $`V_m = 0`$ (but beside a contact that holds its φ), the
gates at their $`x_\infty(0)`$, and it repolarises through a whole transient: let it settle
before you measure, as above. A cold `solve()` is no substitute: an axon without pumps has no
resting steady state, and the steady state it finds is the run-down one, Na⁺ in and K⁺ out through
every link until each is level.

### What a result reports

A port is a terminal: its voltage, total current, stored charge and what it supplies are
`r.terminals[name]` (`{ V, current, charge, supply }`). `r.ports[name]` is what it does along its
window:

| Field | Contents |
|---|---|
| `x[j]` | the window's node j (m) |
| `nodeCurrent[j]` | what its links and reactions pass into the device at node j (A/m²; a plate's charging not included) |
| `shunt` | what passes from node to node through the port's outside phase, $`(\sum|I_j| - |\sum I_j|)/2`$: an electrode's corrosion current at open circuit, or a window shorted by a large `G` |
| `theta[name][j]`, `bare[j]` | with a surface: each species' coverage θ, and the bare fraction θ₀ |
| `beta` | with a capacitance: the port's capacitance against the ions' own, per volume |
| `gates[name][j]`, `Vm[j]` | with gates: each gate's fraction open, and the voltage across the capacitance that they follow (V) |

The kit's `polarization(r, { port, x }, V)` gives each reaction's rate at a spot of the electrode
with its level moved, an Evans diagram ([kit](kit.md#polarization-curves-an-evans-diagram)).

## Terminals

The two contacts and every port are the device's terminals, named `left` (the contact at x = 0),
`right` and by each port's name (`dev.terminals` lists them; `left` and `right` are there even
where a contact is left out, a wall whose current is 0, and a drive there is refused, saying so). A
terminal's drive is a **control of
the call**, by terminal name:

```js nocheck
dev.solve({ from, V: { right: 0.4 } });                    // held at a voltage
dev.solve({ from, I: { right: -2 } });                     // driven by a current into the device, A/m² (I: 0 is open circuit)
dev.solve({ from, V: { wire: 0 }, R: { wire: 1e-3 } });    // a source V behind a series resistance R (Ω·m², or Ω with a geometry)
```

- **`V`**: the terminal's voltage, the shift of its outside phase's ladder, as the voltage of
  its `terminal` species (a metal's electrons; a bath's reference's reading). It is in volts on
  one scale for every terminal, so `right.V − left.V` is what a voltmeter between the two wires
  reads.
- **`I`**: the current into the device through this terminal (conduction plus displacement);
  the voltage floats and is solved for.
- **`V` and `R`**: a source behind a resistance, $`I = (V - V_{\mathrm{terminal}})/R`$. A call's `R: { name: 0 }`
  takes a state's resistance away, the terminal held at `V` itself (a definition leaves `R` out for
  that: there an `R` is > 0).

A terminal the call doesn't name keeps the drive of the state it starts from; cold, the
definition's (a contact's or a port's own `V`, `I` or `R`, else `V: 0`). Naming `I` on a terminal
held at `V` (or the reverse) switches its kind for that call, the state carried exactly. A
result's `state.controls` is the drive it holds. [Light](#light) is a control beside these, held the same
way.

Every current is **into the device**: a diode with its p side on the right is forward biased at
`right.V > left.V`, and its current into the right terminal is positive. In steady state the
terminal currents sum to zero.

At least one terminal must be held at a voltage, or the device's overall level floats (refused,
naming what floats). A terminal nothing passes (a sealed end, a port of neutral
species) takes no drive. Where only one terminal passes anything, its current is zero at any
drive by charge conservation and its V only moves every level together: it holds `V: 0`. A
contact can be driven by a current only if something passes it (a linked species, or a plate's
displacement), and a terminal that only stores (a gate, a host filling) has no steady state at a
current: `solve()` says so, and `advance()` follows it.

**Waveforms.** In `advance()`, a `V` or an `I` may be piecewise linear in time:
`{ t: [0, 1, 2], values: [0, 0.5, 0], repeat: true }` (s and V, or s and A/m²), constant beyond the
points, or periodic with period $`t_{\mathrm{last}} - t_0`$ when `repeat` is set: a triangle wave is a
cyclic voltammogram. The kit writes them: `pulse`, `square`, `ramp`, `triangle`. A **step** is two
points at one time, `{ t: [0, 1e-3, 1e-3], values: [0, 0, 0.5] }`; write a jump as a step rather
than as a very fast ramp, which the time-step control has to resolve. `advance()` lands on every
breakpoint. A waveform is never part of a definition, and `solve()` holds numbers.

A waveform's `t` is on the **state's clock**: a result's `time` (s), which `advance()` moves and
`solve()` doesn't. So a second `advance()` handed the same `pulse` finds it in the past; the kit's
`shift(wave, r)` starts a waveform at a result's time. After a waveform, the state holds its last
value.

## Grid

`{ hmin, hmax, ratio = 1.2, minCells = 8, hLeft, hRight }`, per device, overridable per region.
With no grid options at all, each region is graded from `hmin` = 1/1000 to `hmax` = 1/20 of its
length; given any, those defaults are off, so `ratio` or `minCells` alone give uniform cells of
length/`minCells`. Cells grow geometrically from `hmin` at both ends of each region up to `hmax`,
scaled to fit exactly (`hLeft` and `hRight` set one end's size instead, for a region fine at one
end only). Each region boundary becomes a pair of nodes at the same x, one per side; `dev.x` is
the nodes' positions. A conductor region is one cell.

The grid is never refined automatically. `dev.regrid(grid)` makes the same device on another
grid. For a steady state, the kit's `check(r)` compares the result with the device regridded
twice as fine, and says how far off each reading is on this one
([`gridErrors`](kit.md#how-far-off-the-grid-is)). For a transient,
[check the whole run](kit.md#checking-a-result) on a finer grid.

- **A cold solve says where its grid makes a reading wrong**, code `grid.error`: a current, a
  voltage, a supply or a reaction's total off by more than 1%, with which way and about how much
  ("the right contact's current reads about 8% too small"), estimated from the solution itself
  ([how](internals.md#the-grids-error)). The warning carries `error` (signed, in the reading's unit)
  and `regrid`, a grid that should bring it under 1%, ready for `dev.regrid(warning.regrid)`. Where a
  double layer lies inside one cell, that grid gives it the `hmin` it needs. A blocking contact's charge is warned of
  too, since in a steady state it has nothing else to read. Any other
  stored charge isn't (`gridErrors` has it). A solve from a state, a
  slider's, isn't judged so (but for a salt running out, `grid.depleted`, below, and wherever `grid.debye` or `grid.drift` speaks), so read
  the warnings of the page's first solve.
- **A double layer or junction the grid doesn't resolve is warned of**, code `grid.debye`, where
  its cell against its local Debye length passes the point at which that kind of layer was
  measured to be 1% off; `r.gridLayers` lists every charged layer with its cell, Debye length
  and estimated error. A strongly polarised layer screens over its local length (counter-ions
  piled up at the wall), far shorter than the bulk's. Even a weakly polarised wall can hold
  almost all its screening charge in the first half-cell. Two coarse grids can then give much
  the same wrong charging curve. Reduce `hmin` well below the local Debye length and lower
  `ratio` toward 1 until further refinement barely moves the curve.
  At a blocking wall in an ideal electrolyte at rest the warning can also compare the charge
  with what the ion pressure and interior field support. A mismatch above 1% can trigger the
  warning even on a grid whose first cell looks fine. This ratio measures the layer itself.
  With a capacitor in series the terminal charge may change much less.
  It is a rule of thumb, worst cases measured on other devices: in a steady state the grid's own estimate judges what it doubts, and where
  every current, voltage and reaction (and a plate's charge) is within 1% all the same, and the layer is drawn thinner than a
  line, the warning is a note. So with `grid.drift`, next.
- **A varying flux drifting through long cells is warned of**, code `grid.drift`: where a cell is
  longer than $`kT/(qE)`$ (2.6 µm at 100 V/cm) and the flux changes along it (a packet moving
  through a bar, light or recombination in a field), Scharfetter–Gummel is first order and acts as
  extra diffusion along the drift, $`(\mathrm{Pe}/2)\coth(\mathrm{Pe}/2)`$ times the real one for
  a cell of drift $`\mathrm{Pe}`$ in kT. The warning names the region, species, field and an `hmax`
  that would do. A depletion region's flux is nearly constant, which the scheme is exact for, so a
  junction mostly doesn't trip it; what is generated inside one is swept out through its long cells,
  so a reverse-biased one can (a Si diode at −5 V with SRH, its current 2% low). In a transient it judges the moment, not the history: a packet
  keeps the width it was wrongly given, but the warning shrinks and can stop as it flattens, so heed
  even one from early in the run.
- **Grade toward wherever a profile is steep**: double layers, and electrodes where a species is
  depleted. In a strictly neutral salt with nothing else to carry the current (a lone AgNO₃, a battery's
  electrolyte, the water beside an ion-exchange membrane) the field goes as 1/c, and where c falls to near 0 inside
  one cell the grid passes more than the solution could: a limiting current that goes on climbing
  with the voltage, 11% over on cells a tenth of the layer. Every verb's state is judged, and warns,
  `grid.depleted`, where what flows may read over 1% too large, by how much and with the `hmin` that mends it.
- **Lower `ratio` where a rate changes sharply across graded cells** (SRH generation across a
  depletion layer): the error then follows the grading, not `hmin`.
- **A homogeneous reaction feeding an electrode** (a CE mechanism) works within its reaction
  layer, $`\sqrt{D/k}`$: give it cells a fraction of that.
- **In a transient, a diffusion layer grows from the electrode as $`\sqrt{Dt}`$**, so give `hmin` a
  small fraction of $`\sqrt{Dt}`$ at the earliest time that matters (half of it reads the current about
  1% low), and `hmax` one at the times the layer has reached the middle. While the front is still
  inside the first cell at a contact or a reacting face, the current there can read far too small, and
  the result says so, code `grid.front`. It judges the moment a call ends at, so a trace's first rows
  (`record`) may have been taken before the front was resolved with nothing said.
- **An analytic diffuse layer wants the opposite**: an edge cell *wider* than what the layer
  excludes ([above](#interfaces)).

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
on any grid):

```js
import { compile, GAS_CONSTANT } from 'driftlet';

// A neutral species diffusing to a sphere of radius r0 that consumes it, from c = 1 mol/m³ at r1:
// the steady supply is 4πD·c·r0·r1/(r1 − r0), on any grid.
const T = 298.15, D = 1e-9, r0 = 10e-6, L = 90e-6;
const dev = compile({
  T,
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { water: { epsr: 0, species: { X: { D, mu0: 0 } } } },
  regions: [{ name: 'shell', material: 'water', length: L }],
  contacts: {
    left: { species: { X: { type: 'equilibrium', mu: GAS_CONSTANT * T * Math.log(1e-9) } } }, // the sink: c = 1e-9
    right: { species: { X: { type: 'equilibrium', mu: 0 } } }, // c = cRef
  },
  geometry: { type: 'spherical', r0 },
});
const r = dev.solve();
const exact = (4 * Math.PI * D * r0 * (r0 + L)) / L;
console.log((r.terminals.right.supply.X / exact).toFixed(6)); // => 1.000000 (mol/s: a total through the sphere)
```

Where $`A`$ vanishes at an end (a sphere's centre, `r0: 0`), nothing passes the end, so a contact
there connects nothing (one that holds a level or sets φ there is refused): leave it out. Only an
end may have $`A = 0`$. Flow (`velocity`) is for planar devices.

With a cross-section, a result's terminal currents, supplies and charges, its `flux` and its
reactions' totals are totals through it (A, mol/s, C; per metre for cylinders), and so are `I`
drives, a series `R` and the impedance (Ω, not Ω·m²). Face laws, rates and concentrations stay
per area or per volume.

## Using a device

```js nocheck
const dev = compile(def);                                   // immutable: it holds no state
const rest = dev.solve();                                   // a steady state, cold: the definition's own start
const on = dev.solve({ from: rest, V: { right: 0.3 } });    // …from a state, at a drive
const run = dev.advance({ from: on, by: 1e-3, record: { every: 1e-5 } }); // a transient, by a duration
const z = dev.impedance({ from: on, f: [1, 10, 100, 1e3] }); // small-signal impedance about a steady state
const st = dev.stability({ from: on });                     // would the device stay there?
const br = dev.branch({ from: on, terminal: 'right', to: 1 }); // the curve of steady states, through folds
const fine = dev.regrid({ hmin: 1e-9 });                    // the same device on another grid
const next = fine.solve({ from: fine.carry(on) });          // a state moves to it by carry
```

Every verb takes one options object and returns one **result**:
`{ kind, ok, reason?, code?, fix?, detail?, warnings, diagnostics, state?, …readouts }`.

- **`ok`** is the test. Where it is false, `reason` says why in a sentence or two for the page's
  reader: what the device can't do, or what driftlet couldn't find. `fix` is what its author can change, in
  driftlet's own spelling. `code`, which ends the reason too, is its kind
  (`'limit.depleted'`, `'solve.not-found'`, `'grid.layer'`, …: [internals](internals.md#names-warnings-and-readouts)
  lists them), for a page to act on, and `detail` the solver's own account, whole. A cause is named only
  where the state shows it: `solve.not-found` says an answer wasn't found, not that there is none.
  Reading the result's `state` or a readout throws a `ResultError` with the reason.
- **`from`** is where the call starts: a result (`from: r`) or its state (`from: r.state`). Left
  out, the call starts **cold**, from the definition alone (`r.start` says `'cold'` or `'from'`).
  `from: undefined` is an error, so a loop that passes a failed step's state stops there instead
  of restarting cold. A state belongs to its device: another device's is refused, naming `carry`.
- **A state is a plain value**: keep it, copy it, post it to a Worker. `state.status` is
  `'steady'` (a solve's, a branch's point), `'stepped'` (an advance's) or `'carried'`;
  `state.time` is its clock and `state.controls` the drive it holds. `impedance`, `stability` and
  `branch` need a steady state, and never solve one for you.
- **`warnings`** is an array of `{ code, message, fix?, detail, where?, note? }`, `[]` where nothing is past its
  threshold: something likely not what was meant, or a caveat on the answer. `message` is for a page to
  show: what on it can't be trusted, and by how much, in no code but its own at the end, `(grid.error)`. `fix`
  is for its author: what to write to change that. `detail` is the measure behind it. `note: true` marks one with nothing in it for a reader (a budget's clean stop, a
  carry's fresh start, an error smaller than a plot shows), which a page leaves out. Filter on `code`
  (`'grid.debye'`, `'cold.sealed'`, `'advance.budget'`, …:
  [internals](internals.md#names-warnings-and-readouts) lists them).
- **`numerics`** holds each verb's solver internals by name; an unknown one is refused with the
  list. The knobs that are the call's own (`rtol`, `maxStep`, `budgetMs`) are at the top level.

For example, a silver nitrate cell between silver electrodes: its impedance spectrum and the salt's swing inside, then the
current transient after a voltage step.

```js
import { compile } from 'driftlet';

const electrode = { V: 0, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' };
const dev = compile({
  T: 298.15,
  species: [
    { name: 'Ag+', z: 1, cRef: 1000 },
    { name: 'NO3-', z: -1, cRef: 1000 },
  ],
  materials: { water: { epsr: 0, species: { 'Ag+': { D: 1.65e-9, mu0: 77.1e3 }, 'NO3-': { D: 1.9e-9, mu0: -111.3e3 } } } },
  regions: [{ name: 'cell', material: 'water', length: 20e-6, c0: { 'NO3-': 10 } }],
  contacts: { left: electrode, right: electrode },
  grid: { hmin: 10e-9, hmax: 0.5e-6 }, // graded: fine at the electrodes, where Ag⁺ depletes
});
const rest = dev.solve();

const z = dev.impedance({ from: rest, f: [0.01, 1e4] });
console.log(z.f.map((f, k) => `${f} Hz: ${z.Z.re[k].toExponential(3)} ${z.Z.im[k].toExponential(3)}i Ω·m²`).join('; ')); // => 3.228e-4 -2.051e-7i, 1.521e-4 -2.044e-6i
// inside, per volt: the salt's swing at the right electrode, spanning the cell at 10 mHz, a thin skin at 10 kHz
const zp = dev.impedance({ from: rest, f: [0.01, 1e4], profiles: true });
console.log(zp.points.map(({ profile: p }) => `${Math.hypot(p.c['Ag+'].re.at(-1), p.c['Ag+'].im.at(-1)).toFixed(3)} mM/V`).join(', ')); // => 97.304 mM/V, 3.452 mM/V

const run = dev.advance({ from: rest, by: 1, V: { right: 0.05 }, record: { times: [0.01, 1] } }); // one second, adaptively
console.log(run.trace.terminals.right.current.slice(1).map((I) => I.toFixed(1)).join(', ')); // => 200.7, 143.7 (A/m², at the two times; the first row, the start, left out)
```

### solve

`dev.solve({ from?, V?, I?, R?, light?, newtonOnly?, budgetMs?, numerics? })`: the steady state (or
equilibrium) at the call's drive. Its result carries `state` (status `'steady'`), `start`,
`done`, and the [readouts](#results).

| option | default | what it does |
|---|---|---|
| `from` | cold | the state to start from (or a result); left out, a cold start, but `from: undefined` is refused, so a loop never restarts cold by accident |
| `V`, `I`, `R` | the state's drive | [controls](#terminals), by terminal name |
| `light` | the state's light | a multiple of [the definition's](#light), for every source or by name |
| `newtonOnly` | `false` | `true`: Newton from the state given, or the reason it didn't converge; no ramps (needs `from`) |
| `budgetMs` | none | wall-time budget, ms |
| `numerics` | | `{ rtol }` (each row's tolerance, 1e-11), `{ maxIterations }` (200), … |

Notes:

- **It fights for convergence, or says why.** Where Newton from the start fails, solve ramps
  the drive, the light and other things by itself until it converges or has a reason. It never
  returns an unconverged state as a solution. To *see* a path, use [`branch`](#branch).
- **What it keeps.** If every species is fed by a contact, the steady state doesn't depend on
  the start. Otherwise conserved amounts are kept exactly, and whose they are depends on the
  start: cold, the definition's (`c0`); with `from`, the state's (a closed battery keeps the
  state of charge it holds; a floating gate keeps its charge). So after a transient, pass `from`
  to keep what the transient left. A cold start that had to choose a terminal's conserved charge
  under a held current (it starts uncharged) says so, code `cold.sealed`.
- **A terminal that only stores has no steady state** at a current (a host filling, a capacitor
  charging): `ok: false`, saying so. `advance()` it.
- **A current drive.** A terminal driven by a current has its voltage solved for with the rest.
  A current the device can't pass is a failed solve, `limit.depleted` where the ramp up to it ran out of a
  species that carries it: the reason names the species, where, about what current, and one that holds.
- **Budget spent.** The first Newton round is whole; a budget spent after it returns
  `ok: false`, `done: false`, the code `solve.budget`, and no state.
- **Converged, but not bounded.** A converged state whose distance from the root couldn't be
  bounded is returned with the warning `solve.unbounded`.
- **Steady only to what the solve resolves.** Where a reaction sits far from equilibrium (10 RT or
  more) at a rate nothing balances, too small for the solve to see (its sites all covered, its rate
  constant tiny), and nothing supplies it freely (a metal at a held current, a sealed species), the
  state is frozen, not at rest: it is returned with the warning `solve.frozen`, naming the reaction,
  its affinity and rate, and any floating terminal whose voltage is then the start's, not one a
  reaction sets. A held voltage supplies whatever such a reaction draws, and isn't warned of.

### advance

`dev.advance({ from?, by | to, until?, V?, I?, R?, light?, record?, rtol?, maxStep?, method?, step?, budgetMs?,
promise?, numerics? })`: adaptive, variable-step BDF2 from the state given (cold: the definition's
`c0`), to a time. Its result carries the state reached (status `'stepped'`), its readouts there,
`done`, and a `trace` where one was asked for.

| option | default | meaning |
|---|---|---|
| `by` or `to` | required, one of them | a duration (s), or a time on the state's clock (s) |
| `until` | none | `{ V: { right: 3 } }`, `{ current: { right: 0.1 } }`: stop when a terminal's V or current gets there, if it does before `by` or `to` ([below](#stopping-when-something-happens)) |
| `V`, `I`, `R` | the state's drive | controls; a `V` or `I` may be a [waveform](#terminals) on the state's clock |
| `light` | the state's light | a multiple of [the definition's](#light), for every source or by name; a waveform too |
| `record` | none | `{ every: Δt }` or `{ times: [t, …] }`, with `probes` beside either: what `trace` holds. `times` records those in the call's span, after its start to its end, and skips the rest, so a frame loop passes one grid every frame. A time within the clock's rounding ($`64\varepsilon\lvert t\rvert`$, at most $`10^{-9}`$ of the call's span) of the end, on either side, is the end; of the start, row 0; of another recorded time, that time: no two rows ulps apart. A frame's `to` summed frame by frame (`by`) drifts from a grid $`k\,\Delta t`$ past that after a thousand frames or so: take `to` from the grid, or from a wall clock |
| `rtol` | 1e-3 | the accuracy promised at the time reported (below) |
| `maxStep` | none | the longest step, s |
| `method` | `'bdf2'` | or `'be'`, backward Euler |
| `step` | none | a fixed step, s |
| `budgetMs` | none | wall-time budget in ms, checked between attempts |
| `promise` | `true` | `false`: per-step control, with no error estimate (below) |
| `numerics` | | `{ initialStep }`, `{ maxAttempts }`, `{ concentrationAtol }`, … |

| `trace` field | what it holds, per recorded time |
|---|---|
| `t` | the time (s): landed on by a step (under `promise: false`, read inside a step from its interpolant) |
| `terminals[name]` | `{ V, current, passed }` arrays for every terminal: current into the device, and the charge it has passed since the call began (C/m²); with the promise on, `currentError` (signed as the current less the true one) and `currentScale` beside them |
| `light[name]` | `{ multiple }`, the light's, on a device that has one |
| `total[name]` | what each terminal passed over the whole call |
| `impulses` | a jump's charge: what a step in a held voltage moved in an instant, by terminal |
| `probes[j]` | probe j's readings |

Notes:

- **Nothing is recorded unless asked.** Without `record`, reading `r.trace` throws saying so.
  `r.diagnostics.accepted` and `.rejected` count the steps.
- **`by` is a duration, `to` a time on the state's clock.** A further dt is `{ from: r, by: dt }`.
  A `by` too small to move the clock (a fast pulse late in a long run) is refused: put the
  protocol on a clock near zero.
- **What `rtol` promises**, at the time a call returns, not per step: each terminal current
  within `rtol` of itself, each stored amount within `rtol` of itself, each potential within
  (`rtol` + atol) RT, or once it has moved more than 40 RT since the promise began, within
  `rtol`/40 of its largest excursion. Each is held within 3× of that: a current or a floating
  voltage over it by the call's own steps makes the call refuse (`ok: false`, with the terminal and the
  ratio), and a state over it is returned with the warning `advance.state-error`. Along a chain of calls
  the errors add up: a reading that is over by what the calls before left is returned too, its error's
  size in the warning `advance.accuracy` (up to a tenth of a current, or kT/q of a voltage; past that it refuses). The promise begins at a
  solve's state or a cold start, and is carried through a chain of calls. A trace amount that
  stands in for zero can make it expensive: `numerics: { concentrationAtol }` (mol/m³) floors it.
  ([Internals](internals.md#transients) has what the estimate measures, and what was
  measured of it.)
- **`promise: false`** is per-step control at `rtol`, with no error estimate and no claim beyond
  each step's own: fewer steps, for a page's animation. A record time inside a step is read from
  the step's interpolant rather than landed on, its probes too: they read the step's interpolated
  state (its unknowns on BDF2's quadratic through the last three states, a BE step's line; the drive
  at the time; a face tie's flux, a rate as the current is, on the line between the step before's and
  the step's own).
- **`budgetMs`, for a frame.** A finite budget is checked between attempts, including rejected
  steps. The first attempt runs whole, even at `budgetMs: 0`. When the budget is spent, the call
  returns `ok: true, done: false`, the state and trace to there, and warning `advance.budget`.
  If no step passed, the clock stays put and the next trial travels with the state. Resume with
  the same call, its drive named again (`advance({ from: r, to, V: { right: wave }, budgetMs })`): a
  waveform the next call doesn't name is held at its value where the frame stopped, as after any
  waveform, and said (warning `advance.waveform-dropped`, once, naming the terminal and the value). A wave that has ended needs no
  more naming: a call that ends on a jump ends just before it, and the next call makes it, so a lamp pulsed to `to` is off after. If an accepted step or the next trial after a rejection
  falls below the absolute clock's resolution and leaves its timestamp unchanged, the call
  refuses, `detail` giving the step size, time and the last rejection where available. The solves a call
  takes after its steps (`advance.runaway`'s limiting current, a divergence's diagnosis in a
  refusal) take what's left of the budget and stop with it; a finding cut short is said unread
  (`advance.runaway` without its limit, `limitUnread: 'budget'`), never guessed.
- **A trace's row 0 is the call's start**, always: t0,
  the state just after a jump there (V the new drive's, `passed[0]` the jump's impulse whole), its
  current that state's reading, with no resolution (no step yet) and not judged against the promise
  (its error is the state's, carried in). Under `promise: false` a call that continues a stepped state
  with no jump at t0 takes that current from the state, the last row of the call that returned it, so a
  frame loop pays nothing for a row it drops (a kink in the drive at the joint then shows from the next
  row on); a start from a solve, a cold start or a jump at t0 still reads it. The times asked follow
  it. So a chain of calls that each end at their `to` repeats each joint's time: one call's last row
  and the next call's row 0, the same state unless the joint jumps, where the two rows draw the jump.
  A call a budget stopped ends between its rows (no row at its stop), so there the next call's row 0
  is the joint's only row, and the charge passed in the cut call's tail is in its `total`, not in its
  last `passed`. Joining traces into one
  curve, drop each later call's row 0 (or keep it where the joint jumps, a vertical step).
- **A row at a jump inside the call is its left side,** so the line to the next row is a ramp as long as the spacing. To draw it
  upright, ask for a time a hair after the jump too: `record: { times: [0.005, 0.005 + 1e-9, 0.009] }`.
- **A trace's charge is `passed`, not a sum of its currents.** Each `passed` is a running total
  of what the terminal has passed into the device since the call began, integrated as the steps
  integrate a stored charge; the difference between two times is what passed between them. A
  point's `current` is the rate at that time, not a step's mean. A jump's charge is in `passed`
  from row 0 on (`passed[0]` holds it whole) and itemised in `impulses`: don't add the two. Across a
  chain of calls, `total[name]` is what each call passed over its whole span, to wherever a budget
  stopped it, so their sum is the charge passed over the chain. (A terminal's *stored* charge is `r.terminals[name].charge`.)
- **`record.probes`** read inside the device at each recorded time, as `trace.probes[j]`:
  `{ x, species, quantity }` a species' concentration (`'c'`, mol/m³, the default), $`\bar\mu`$ (`'mu'`) or
  species voltage (`'V'`) at x, linearly between the nodes around it (at a face, `region` names
  the side); `{ x, quantity: 'phi' }` the potential there; `{ interface: 'A|B', flux: 'K+' }` a
  species' flux through a face (mol/(m²·s), toward +x); `{ interface: 'A|B', gate: 'm' }` a
  gate's fraction open.
- **A switch of a drive's kind** (a held voltage to a current) restarts the step history: the
  next step is backward Euler. That is the call's own doing, and the promise holds across it, so
  nothing is said (the warning `carry.restart` is for a carry onto a new device).

#### Stopping when something happens

`until` ends a run at the moment a terminal's voltage, or its current into the device, gets to a level:
a discharge to a cutoff, a hold until its current has died away. `by` (or `to`) is then the longest to
wait. `r.stopped` says what happened, `{ V: 'right', at: 3, time }` (or `{ current: 'right', … }`), and is
`null` where nothing did by then; `r.done` is true either way, and false only where a budget ran out first.

Here the plate of a capacitor is charged at a constant current to 0.5 V and then held there until its
current is down to a tenth, as a battery is:

```js
import { compile, EPS0 } from 'driftlet';
import { ohmic, metal } from 'driftlet/kit';

const d = 10e-9, I = 1, R = 0.1; // an oxide, m; A/m²; its leads, Ω·m²
const dev = compile({
  T: 298.15,
  library: [metal('Pt')],
  materials: { oxide: { epsr: 3.9, species: {} } },
  regions: [{ name: 'plate', material: 'Pt', length: 10e-9 }, { name: 'oxide', material: 'oxide', length: d }],
  interfaces: { 'plate|oxide': { capacitance: { C: 10, zeroCharge: 0 } } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } },
  grid: { hmin: 2e-9, hmax: 2e-9 },
});
const C = 1 / (d / (3.9 * EPS0) + 1 / 10);
const full = dev.advance({ from: dev.solve(), by: 1, I: { right: I }, until: { V: { right: 0.5 } } });
console.log(`${full.terminals.right.V.toFixed(4)} V at ${(full.stopped.time * 1e3).toFixed(3)} ms; C·V/I is ${((C * 0.5 * 1e3) / I).toFixed(3)}`); // => 0.5000 V at 1.726 ms; C·V/I is 1.726
const held = dev.advance({ from: full, by: 1, V: { right: 0.6 }, R: { right: R }, until: { current: { right: 0.1 } } });
console.log(`then ${((held.time - full.time) * 1e3).toFixed(3)} ms to a tenth; RC·ln 10 is ${(R * C * Math.log(10) * 1e3).toFixed(3)}`); // => 0.795 ms, 0.795
```

- **A number is reached from the side the reading starts on,** whichever that is. A jump of the drive that
  takes V past it has reached it: where a current's own IR drop is past the cutoff, the run ends at its
  start, its state just after the jump and `r.terminals.right.V` past the level. A current is read
  from just after the jump, so a step from rest runs through its peak and down to the level (behind an `R` it is known at
  that instant; at a held voltage the jump passes an impulse, and it is read from the end of the first step).
- **`{ below: 3 }` or `{ above: 4.2 }`, in the number's place, is a limit:** met at once where the run starts
  past it. Use one for a battery's cutoffs: a cell already below 3 V never gets to 3 by discharging. Starting on
  the level (where a call before stopped), a limit is met if the reading goes on past it, and a number isn't
  met again until the reading has left and come back, so turning the current round there runs on.
- **Several conditions** stop at the first to happen: `until: { V: { right: { below: 3 }, gate: 1 } }`.
- **How good the moment is.** The step that reaches the level is taken over to end there, so the state is
  one the run passes through, and going on from it is the run that never stopped. V is the level to about a
  hundredth of what `rtol` promises, and so is a current. The time is as good as the steps that led there:
  `stopped.timeError` (s, with the promise on) estimates how far off it is. It's small where the reading is
  steep, under a millisecond at the foot of a battery's discharge, and large where the reading crawls, since
  25 µV of V (`rtol`'s share) is then a long time: a level on a plateau says little of when.
- A level passed and come back from within one step is found. One passed by less than `rtol`'s scale may
  not be, and one only approached (a relaxation's end value) isn't reached: ask for 99% of it.
- **Near a limit of the device,** a lattice filling or a salt running out, V dives in the last milliseconds
  and the run without `until` refuses. With it, the run stops at the cutoff, whatever lies past.
- In a frame loop, pass the same `until` each frame, or each call to a time of your own: the state carries what was watched, and
  from which side, so however the run is cut it stops where one call does, also through a clone, a Worker or a `carry`. The frame
  it happens in finds it, over its `budgetMs` by a few steps if need be. A `record` ends with a row at the moment. With a fixed `step`, only the last step is cut.

### impedance

`dev.impedance({ from, terminal?, f | omega | rates, numerics? })`: linearises about the steady
state given, $`Z = \delta V/\delta I`$ at one terminal, with I into the device.

| option | default | what it does |
|---|---|---|
| `from` | required | a steady state (a solve's, a branch's point) |
| `terminal` | `'right'` | the terminal excited and measured |
| `f`, `omega` or `rates` | required, one of them | frequencies in Hz, angular frequencies in rad/s, or Laplace rates s (1/s, numbers or `{ re, im }`); a number or a list |
| `profiles` | `false` | `true`: each point carries its `profile`, the response inside the device |

| result field | what it holds |
|---|---|
| `f`, `omega` | the frequencies, Hz and rad/s |
| `Z`, `Y` | `{ re, im }` over the frequencies (`Z.re[k]`), Ω·m² and S/m² |
| `currents[name]` | every terminal's current (into the device) per volt at the excited one, S/m²: the transadmittances (a transistor's $`g_m`$ is `currents.right` with its base excited); `currents[terminal]` is `Y` |
| `points[k]` | each frequency's own account: `ok`, its `roundoff`, where its current was read; with `profiles: true`, its `profile` |

Notes:

- **The other terminals keep their drives**: held ones at AC ground, driven ones open (a
  reference electrode, a port held at `I: 0`, is open: its $`\delta I = 0`$, its V moving). A
  terminal held at a voltage where every other holds a current is refused (its Y is zero by
  Kirchhoff): measure at a driven one.
- **A refused frequency refuses the call**: `ok` is false, `reason` says how many were refused, and
  `detail` why the first was.
- **A terminal driven by a current is measured about the state its drive holds**:
  `dev.impedance({ from: dev.solve({ from, I: { right: 0 } }), f })` is the open-circuit
  impedance. Behind a resistance, `Y` is per volt of the source: the resistance is in series.
- **A double layer's capacitance wants cells inside its Debye length, and where it lacks them the result says
  how far off it is**, code `grid.debye`: "the impedance reads 400 times too small at 1 Hz, and is over 2% off up
  to 10000 Hz", with a `regrid` that mends it. A plate at its zero of charge holds no layer for a `solve` to warn of,
  and all of one in its response, so read this call's own `warnings`. `stability()` says the same of a mode such a layer slows.
- **The grid must also resolve how far the signal reaches, and nothing warns of that.** In a porous
  electrode, $`\sqrt{\kappa/(\omega C a)}`$; at an electrode, the diffusion length
  $`\sqrt{2D/\omega}`$ at the highest frequency.
- **A strictly neutral bulk has no displacement current of its own.** Above the frequency where
  it would set in (`r.neutralBulk` reads it), a warning says so, code `impedance.neutral-bulk`.
- **The response inside, `profiles: true`.** Each point's `profile` holds the complex small
  signal $`\delta X(x)`$ of every readout, the oscillation being $`\mathrm{Re}[\delta X(x)\,e^{i\omega t}]`$:
  `phi` (V), `mu` (J/mol) and `c` (mol/m³) per node, each `{ re, im }`, the terminals' `V` and
  `charge` (where a terminal has one: a plate's, a current-held terminal's), and what the device stores by name (a face's `diffuse` excesses,
  `gates`, `theta`; an electrode's `charge`; a port's), in the shape of a
  [stability mode's `profile`](#stability), so one reader draws both. It is **per volt of the
  excited terminal's $`\delta V`$**, whether a voltage or a current drives it (that terminal's `V`
  reads 1): the profile, `Y` and `currents` are one response in one unit, and per A/m² of a
  current drive (galvanostatic) it is the profile times `Z`. Behind a series resistance it is per
  volt of the source, as `Y` is, the terminal's own `V` then $`1 - RY`$. A species' voltage rail is `mu[name]` over $`z_i F`$.
  A failed point has none. The silver nitrate cell under [Using a device](#using-a-device) reads one.

### stability

`dev.stability({ from, modes?, shifts?, contour?, numerics? })`: is this steady state one the
device would stay in? It linearises the time-dependent equations about the state, under the
state's own drives (a held terminal stays held, a driven one keeps its current, a resistance
keeps its R), and looks for the modes that decay slowest or grow: $`\delta x \propto e^{\lambda t}`$.

```js
import { compile } from 'driftlet';

// A neutral species in a closed layer, 8 cells: its amount is conserved (taken out), and the
// slowest mode left is the discrete diffusion mode, −4D sin²(π/2N)/h² = −9743.4 /s.
const dev = compile({
  T: 298.15,
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { d: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'layer', material: 'd', length: 1e-6, c0: { X: 1 } }],
  grid: { hmin: 1.25e-7, hmax: 1.25e-7 },
});
const st = dev.stability({ from: dev.solve() });
console.log(st.verdict, st.modes[0].re.toFixed(1)); // => stable, -9743.4
```

| option | default | what it does |
|---|---|---|
| `from` | required | a steady state |
| `modes` | 4 | how many of the rightmost modes to return |
| `shifts` | chosen from the device's own rates | `[{ re, im }]` (1/s) to search near: a frequency f is `{ re: 0, im: 2πf }`, for an oscillation hidden behind slower real modes |
| `contour` | `false` | `true`: count the growing modes inside a contour, a second route to the verdict, often where the others can't decide (an axon's rest). It takes seconds (its budget `numerics.contourBudget`) |

| result field | what it holds |
|---|---|
| `verdict` | `'stable'`, `'unstable'` or `'undecided'` |
| `reason` | where `ok` is false: why it couldn't decide (the verdict is then `'undecided'`, with the modes it did verify); with `ok` true, where the verdict is `'undecided'` (`detail`: each certificate it tried and why it failed) or a certificate decided it while the mode list stayed unresolved |
| `modes` | the verified modes, rightmost first: `re` (1/s), `im` (rad/s), `error` (1/s), and its shapes, `profile` and `left` |
| `window` | what the search covered: `complete`, and `modesResolved` (whether `modes` is the leading list with no gap) |

Notes:

- **Read `modes[0]` as the leading mode only where `window.modesResolved`.** A verdict can also
  be decided by a certificate (the dissipation's, or the contour's count) while the list stayed
  unresolved; `reason` then says so after the verdict.
- **`'undecided'` is an answer**: the state isn't steady enough for the time-dependent
  equations, a conserved amount couldn't be taken out, or a growing candidate couldn't be
  verified. It can also come with `ok` true and every mode found decaying: a driven state (behind
  a resistance, a reaction far from equilibrium) whose modes couldn't all be counted and whose
  dissipation doesn't bound them; `detail` says which.
- **A mode's shapes** are in the result's own readouts: `profile` is each readout's change per
  unit of the mode (`phi`, `mu`, `c` per node, `terminals[name].V`, and what the device stores:
  a face's `gates` and `theta`, an electrode's `charge`, a port's `gates`), and `left` is the
  mode's amplitude per unit of each stored readout added, so Σ left·profile is 1 for its own
  mode and 0 for another. A `left` that can't be named in full is `null`, with the warning
  `stability.left`.
- **Linear and local**: a state that decays from small kicks can still be left by a large one
  (an axon below its Hopf current still fires from a kick).
- **The modes are the discretised model's.**

### branch

`dev.branch({ from, terminal?, to, stability?, budgetMs?, numerics? })`: walks the device's steady
state along one terminal's drive (its `V`, or its `I` where the state holds a current there)
toward `to`, and says at each point whether the device would stay there. Where an I–V curve folds
back on itself, the way an S-shaped or N-shaped curve does, sweeping the drive with `solve()`
jumps off the edge. `branch()` steps along the curve's own length instead (pseudo-arclength
continuation in state and drive together), so it goes round the fold and back along the far side.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// A silicon pn diode swept from 0 to 0.4 V: no fold, every point decays under voltage drive.
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e16) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(5), hmax: units.nm(100) },
});
const br = dev.branch({ from: dev.solve(), terminal: 'right', to: 0.4 });
const last = br.points.at(-1);
console.log(br.end, br.events.map((e) => e.kind).join(), last.stability.verdict, last.terminals.right.current.toFixed(1)); // => reached to, end, stable, 56.3
```

| option | default | what it does |
|---|---|---|
| `from` | required | a steady state: the branch starts at its drive |
| `terminal` | `'right'` | the terminal whose drive is followed, in its own kind (`V`, or `I` in A/m²) |
| `to` | required | where the branch ends |
| `stability` | `true` | `false`: no marks and no Hopf points, a curve at a fraction of the cost |
| `budgetMs` | none | wall-time budget, ms |
| `numerics` | | `{ maxSteps }`, … |

| result field | what it holds |
|---|---|
| `points` | `[{ V, I?, terminals: { name: { V, current } }, dIdV, stability, growing, state }, …]`: each a certified steady state with its `state`, so `dev.solve({ from: br.points[k].state })` reads everything there |
| `events` | `[{ kind: 'fold' \| 'hopf' \| 'mismatch' \| 'end', V, I, … }]`: where stability is gained or lost, and where the branch ended; `V` and `I` are the terminal's there |
| `end` | why the trace stopped, in words |
| `state` | its last point's, so `from: br` starts where the branch ended |
| `done` | `false` where `budgetMs` stopped it short of `to` |

Notes:

- **A mark is for the drive as held.** One curve can be stable everywhere under voltage drive
  and have an unstable stretch under current drive: a cell whose current peaks is that. Driven
  by current past the peak, the trace turns the peak as a fold and comes back along the far
  branch, where one real mode grows; held at a voltage, the same far branch is stable. Behind a
  series resistance R, the folds sit where the load line touches the curve; each point then also
  carries `source`, the source's voltage.
- **Events.** A fold is where the drive turns back; a Hopf point is where a complex pair of
  modes crosses into growth. A step whose count of growing modes changes with no event to
  explain it is reported as a `'mismatch'` (and a warning, `branch.mismatch`) rather than
  passed over in silence; an event found and not located is warned of, `branch.unlocated`. Two
  growing real modes that meet and leave the real axis as a pair (or a pair that splits on it)
  change no count, and are no mismatch. A point whose verdict is `'undecided'` keeps
  `stability()`'s reason in its mark.
- **What it can miss.** With `stability: false` there are no counts to check, so an S whose two
  folds are narrower than one step can be stepped over.
- **Honest stops.** If the curve can't be followed further, the trace stops, and `end` says
  where. It never hops to another branch to keep going.
- **`budgetMs`.** It stops between steps, at a point a continuation can start from: `ok: true`,
  `done: false`, its points so far, the warning `branch.budget`. Continue with
  `branch({ from: br, terminal, to, budgetMs })` along the same terminal to the same `to`; a
  chain retraces the uninterrupted trace's points.

### regrid, edit and carry

A device never changes. A new grid, or new hardware, is a new device, and a state moves to it by
`carry`:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e16) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(5), hmax: units.nm(100) },
});
const on = dev.solve({ V: { right: 0.5 } });
const fine = dev.regrid({ hmin: units.nm(2.5), hmax: units.nm(50) }); // same physics, a new grid
const longer = dev.edit({ 'regions/n/length': units.um(2) }); // new hardware: '/'-paths by name
const a = fine.solve({ from: fine.carry(on) }), b = longer.solve({ from: longer.carry(on) }); // each keeps on's drive
console.log([on, a, b].map((r) => r.terminals.right.current.toFixed(1)).join(', ')); // => 2605.2, 2604.8, 2288.2
```

- **`dev.regrid(grid)`**: the same device on another grid. The top-level options replace the
  definition's grid and every region's own; `regions: { name: options }` replaces those regions'.
- **`dev.edit(patch)`**: a hardware change. Each key is a `/`-path by name (`'regions/n/length'`,
  `'contacts/right'`, `'contacts/right/bath/c/Fe3+'`, `'interfaces/A|B/capacitance/C'`, `'light/sun/flux'`,
  `'materials/Si/species/e-/D'`), or, in a list whose entries have no names, by place
  (`'bulkReactions/0/srh/Si/tauN'`), each value replacing what is there whole (`undefined` drops
  it; `bulkReactions: […]` replaces the list). What isn't hardware is refused, naming its verb: a drive is a control of the call, a grid
  is `regrid`, and a new `c0` is a cold start's (compile the new definition).
- **`newDev.carry(state)`**: the state (or a result's) of a device of `newDev`'s lineage, mapped
  onto it: the `compile()` it came from and every regrid and edit of that, at any depth and either
  way (the device it was made from, one made from it, a sibling: a sweep of edits of one device
  carries each state onto the next, and a fine grid's state carries back to the coarse one). A
  device of another `compile()` is refused, though its names match. A state a device returned keeps
  that device's model, so it carries as long as you hold it; no device holds the ones it came from,
  so a chain `dev = dev.edit(…)` keeps one model. A spread copy (`{ ...r.state, uLo }`) shares the
  state's arrays and carries as it does; a clone or a posted copy keeps no device, and carries only
  onto its own. It returns a result whose `state` has status `'carried'`: a start, to solve or
  advance from, not yet a solution (its readouts show the mapped state). What's carried is
  physical, each value by what it means: a region by its name, a species by its name, a face by
  the regions on its two sides, a gate or a surface species by its name, a terminal by its name;
  every amount stays where it is, box by box, whatever the edit and however the device is driven: no ion has had time to
  move, so φ, the levels and a driven terminal's voltage are what jump. A longer region holds more of the same material,
  its sealed ions, traps and fixed charge at the concentrations they had (a cell's sealed totals are then those a cold start of the
  longer cell would have, however often a slider goes out and back). A partition coefficient (a `mu0`, a `cRef`) edited in one region moves nothing through its face until
  you advance. Onto a grid of other cells the state is interpolated, each region's totals kept. (A species
  that doesn't move, a trap or a fixed ion, is averaged over the new cells, so a length slider that changes their
  number back and forth flattens a sharp peak a little each time: carry each move from the state you started with, not from
  the last.) At a held current or behind a resistance, the ions, those at the contact and the charge it stores are kept as
  one total; one the new device can't hold refuses the carry, with both numbers. (A conserved total that
  moved in any other way is named in a warning, `carry.amount`: `live()` then solves a steady state afresh.) Across a change of `T` the composition is kept at every node
  and the potentials in volts (a held terminal's V, φ within a region but for a strictly neutral one, where the currents set it), a Donnan face's jump
  scaling with T as Donnan's does at a fixed composition; a Maxwell–Stefan mixture is refused
  there, as planned. What has no match starts cold, said in the warning
  `carry.restart` (`r.restarted`); a held voltage's stored charge that the carry moved is said in
  `carry.charge`. An edit takes no time, so it brings no ion in: a bath edited to another composition holds it at once, and the film beside it holds what it
  held until `advance` shows the rest diffusing in; a membrane whose capacitance is edited at open circuit keeps its charge. (Beside a contact held at a voltage, the ions it feeds
  do screen at once, within their layers: a gate's half removed over a salt solution is answered by the bath's ions at the carry, where the cell would take a microsecond. To see that
  transient, make the change as a drive and advance from the state before it: the gate as two ports, the half to remove stepped to its zero-charge voltage.)
  Electrons and holes that a contact feeds are there at once: what would bring them, the dielectric time, is shorter than any frame a page shows. `carry.charge` names what each species was supplied. The state keeps its drive and its clock: each terminal its kind and value (held at
  a voltage, at a current, or at a source behind R), so a solve from it that names nothing solves
  the new device at the state's own drive, as `solve({ from })` does on its own device.
  ([Internals](internals.md#carry-regrid-and-edit) has the rules.)

A change of temperature comes with its materials, as one edit:
`dev.edit({ T: 350, 'materials/Si': semiconductor('Si', { T: 350 }).materials.Si })`.

## Results

A solve's, an advance's and a carry's result read the state they hold. Each readout is made when
first read, as plain arrays and objects. Per node: indexed as `dev.x`; a face's two sides are two
nodes at one x.

Show the kit's [`statusLine(r)`](kit.md#the-status-line) beside every result. A warning can describe a
limit of the model at that state or a likely input slip, such as a diffusivity over 1 m²/s
(`units.D`, with its path in the merged definition).

| Field | Contents |
|---|---|
| `kind`, `ok`, `reason`, `code`, `fix`, `detail`, `warnings`, `diagnostics` | the verb, the test, why not (for the page, its kind, what its author can change, and the solver's own account), the caveats, the solver's own numbers (`diagnostics.iterations`; `.accepted`, `.rejected`) |
| `species` | the device's species, `[{ name, z }]` in the definition's order (every result, plain data: a page typesets a name and reads its charge from it) |
| `state`, `start`, `done`, `time` | the state (`status`, `time`, `controls`), `'cold'` or `'from'`, whether a budget stopped it, the state's clock (s) |
| `x`, `region` | node positions (m) and each node's region index |
| `phi` | bookkeeping $`\phi`$, V (`NaN` where undefined: a conductor, a material of neutral species) |
| `c[name]`, `mu[name]`, `muStd[name]` | concentration (mol/m³), $`\bar\mu`$ and the standard level $`\mu^\circ + zF\phi`$ (J/mol); `NaN` where the species is absent |
| `V[name]`, `Vstd[name]` | species voltage $`\bar\mu/(zF)`$ and standard level as a voltage (charged species) |
| `flux[name]` | flux toward +x across each segment, between nodes `g` and `g + 1` (a face's across its pair of nodes), mol/(m²·s) |
| `terminals[name]` | `{ V, current, charge, supply, links }`: voltage, current into the device (A/m²), the charge the contact's own plate stores (C/m²; 0 for an electrode behind a metal region, whose charge is at its face, `electrodes['A\|B'].charge`), each species it supplies (mol/(m²·s), into the device), and a contact's link types. A stepped state adds its current's parts and their estimated error (`conduction`, `displacement`, `currentError`, signed as the current less the true one) |
| `interfaces['A\|B']` | `{ flux, displacement, links, rates, made, oneWay, gates, planes, adsorbates, diffuse, sheetCharge, theta, bare, V, dipole }`: each linked species' flux left to right, the displacement through it (C/m², `null` where none passes), how each species crosses, each reaction's rate (`{ equation, rate, total }`), what the reactions make on each side (`made.left`, `.right`, `.surface`; negative for what they take), a permeability's one-way fluxes, and what the face has of the rest. `V` (a membrane's) and `dipole` throw saying why where the face has none |
| `ports[name]` | what a port does along its window ([above](#what-a-result-reports)) |
| `bulkReactions[k]` | `{ path, equation, rate, total, regions }`: the net forward rate at every node (mol/(m³·s)), and its total through the cross-section |
| `light[name]` | `{ rate, total, multiple, absorbed, transmitted }`: what each light source generates, its events per node (mol/(m³·s); `NaN` outside its materials) and their total through the cross-section, as `bulkReactions` read, at the call's multiple of the definition's light; a beam's photons by the region that took them, and those that leave the device |
| `amounts` | what the device conserves at its drive, each `{ label, amount, closed }`: the label in the definition's words (Ag \| AgNO₃ \| Ag's `"NO3- in region 'cell'"`; a trap's per-node states summed by region, on a 1 µm bar `"X0 + X- in region 'n' (each node's own, summed)"`; a terminal's charge as `"Q/F on port 'plate'"`, its charge over F, so mol/m² beside the rest, where `r.terminals.plate.charge` is Q in C/m²), the amount (mol/m²), and `closed`, false where a held current moves it (a plate charging). It follows the drive, not the verb: `[]` where the drive conserves nothing (every species' stretch open to a terminal held at a voltage: an insertion host at a held cell voltage), for a solve and an advance alike; hold a terminal at a current and what it exchanges is kept. Compare one result's with another's, or let `check(r)` do it |
| `electrodes['A\|B']` | each conductor's face, by its name: the metal's `charge` (C/m²), its edge cell against the Debye length, and what its reactions `draw` across an analytic layer (each entry a reaction, by its index on the face and its `equation`, and a `species`) |
| `electrolytes[k]` | each region of one cation and one anion: per node, the salt's `c`, `t0plus`, `conductivity` (S/m) and `thermodynamicFactor` |
| `gridLayers`, `resolution`, `layers`, `neutralBulk`, `mixtures` | indicators: each charged layer's cell against its Debye length and estimated error; each analytic layer's reach; a neutral bulk's onset frequency; a Maxwell–Stefan region's velocity |
| `trace`, `impulses` | an advance's, with `record` ([above](#advance)) |

Signs, everywhere: what belongs to a terminal is **into the device**; what belongs to a place in
x is **toward +x**. With a [cross-section](#geometry), per-area totals become totals through it.

A result knows its device, so the kit's helpers take it alone: `check(r)` (is this answer right?
its ledgers, the second law's book, the grid halved), `traces(r)` and `bandDiagram(r)` (level
diagrams), `level(r, half)`, `polarization(r, …)`. A copy of a result (spread, cloned, posted
from a Worker) keeps its readouts as values but is no longer a result: pass `from: copy.state`,
and give the helpers the definition (`traces(copy, { definition: dev.definition })`).
