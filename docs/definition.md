# The definition

What a device is made of, key by key: species, materials, regions, reactions, light, the grid and the
geometry. Its neighbours: [faces](faces.md) (the `interfaces` between regions), [terminals](terminals.md)
(contacts, ports and their drives), and [running it](running.md) (the calls, and what a result holds).

A device is one plain object (JSON-able, so it can be saved, or posted to a Web Worker), and
`compile(def)` makes an immutable device from it. The device holds no state: each call
(`solve`, `advance`, `impedance`, `stability`, `branch`) takes one options object, starts from the
state you pass as `from`, and returns one result.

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
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
const rest = dev.solve(); // cold: the definition's own start
const on = dev.solve({ from: rest, V: { right: 0.5 } }); // from that state, the p side raised 0.5 V
console.log(on.ok, on.terminals.right.current.toFixed(1), on.terminals.left.current.toFixed(1)); // => true, 2206.8, -2206.8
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

A material may say what temperature its numbers are for, `T` (K). A
device at another temperature is then refused, naming how to make the material at the device's
(`semiconductor('Si', { T: 350 })`): a gap, a density of states and a D at another temperature are
another material. The kit's `semiconductor()` and `aqueous()` made without a `T` follow the device's ([data](data.md)). A material without `T` is taken as written. `mu0T` (K) says its μ° are for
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
exactly linear across a conductor region, so the region is a single grid cell, whatever its length
(two where a wire is the whole device, with no port on it).
A conductor region takes no `fixedCharge`, `c0`, `grid`, `velocity` or `mixing`. A port on a
conductor attaches to all of it ([ports](terminals.md#internal-ports)). See
[faces next to a conductor](faces.md#faces-next-to-a-conductor).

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
- `c0`: starting concentrations, mol/m³, by species: each a positive number or a profile. 0 of an ion or a molecule beside others
  is read as a trace of it (1e-6 of the most there, or elsewhere), as in a bath: a level has no end at 0 (the note `definition.trace`).
  - **Who needs one.** A species a contact or a port feeds doesn't: it starts from that contact's
    level. A species sealed in (blocked everywhere, or only made and consumed by reactions) does:
    its `c0` fixes the amount it conserves, and a call that starts cold without it returns
    `ok: false` naming both. A uniform n-type bar's holes, its contacts for electrons only, have theirs from
    the doping: $`n\,p = n_i^2`$.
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

## Bulk reactions

```js nocheck
bulkReactions: [
  { equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }, // at traps: silicon's (below)
  { equation: 'e- + h+ = 0', kf: { GaAs: units.cm3PerS(B) } },         // directly, the pairs that make light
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
for [interface SRH](faces.md#interfaces) (default the intrinsic level, each node's in a graded region, and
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
regions named for it.

Set a material's `kf`, a reaction's `k0` or `saturating.vmax`, or a link's `P` or `G` to 0 to switch it off both ways. Its rate still reads 0 in place. With positive `vmax`, `vmaxReverse` must stay positive.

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
measured: [a template](templates-semiconductors.md#a-lamp-switched-off-the-photovoltages-decay).

Each result reports `light[name]`: `{ rate, total, multiple }`, the events it makes at every node
(mol/(m³·s), each making `makes`; `NaN` outside its material), their total through the
cross-section (mol/(m²·s)), read as `bulkReactions` are, and the call's multiple. A beam also says where its
photons went: `absorbed`, by region, and `transmitted`, what passes its far end (`to`, or the device's); together they are
its flux, at the call's multiple.

It is a driven source, not a reservoir: its rate doesn't depend on the quasi-Fermi splitting, so
there is no stimulated emission in it, and detailed balance with the light (Shockley–Queisser's)
appears only if you add radiative recombination yourself. Its `alpha` and its place are the
definition's: to change them, `dev.edit({ 'light/sun/alpha': 1e5 })`, and [carry](running.md#regrid-edit-and-carry)
the state over. (A flux or rate of 0 in the definition is dark too, and no multiple lights it.) ([Internals](internals.md#light) has the second-law book that counts what
the light brings in, and its reciprocity with the dark device's response.)

## Grid

`{ hmin, hmax, ratio = 1.2, minCells = 8, hLeft, hRight }`, per device, overridable per region.
With no grid options at all, each region is graded from `hmin` = 1/1000 to `hmax` = 1/20 of its
length, as with a `ratio` alone; given any other, those defaults are off, so `minCells` alone gives uniform cells of
length/`minCells`. Cells grow geometrically from `hmin` at both ends of each region up to `hmax`,
scaled to fit exactly (`hLeft` and `hRight` set one end's size instead, for a region fine at one
end only). Each region boundary becomes a pair of nodes at the same x, one per side; `dev.x` is
the nodes' positions. A conductor region is one cell, a wire with nothing else in the device two.

A [port](terminals.md#internal-ports) can change a current at once inside a region, and the grid has a node where one does: at each edge of a window
that holds a level (`'equilibrium'`, a contact pad). On a graded grid (`hmin` under `hmax`, or no options) the edges a current crosses between, two pads'
or a pad's and a contact's, are also as fine as the region's ends; on a uniform one an edge only cuts its cell in two. Two pads on one film take
some 110 nodes by default, for 55 without them. Where a plate stops that outweighs the film's own charge (a transistor's gate; a membrane's doesn't),
there are two nodes, a hair either side, and where ε > 0 the cells there start at the Debye length of what the gate holds at 1 V (at the default
`ratio`; shorter at a smaller one), on any grid: some 20 to 60 nodes more an end.

The grid is never refined automatically. `dev.regrid(grid)` makes the same device on another
grid. For a steady state, the kit's `check(r)` compares the result with the device regridded
twice as fine, and says how far off each reading is on this one
([`gridErrors`](checking.md#how-far-off-the-grid-is)). For a transient,
[check the whole run](checking.md#checking-a-result) on a finer grid.

- **A solve says where its grid makes a reading wrong**, code `grid.error`: a current, a
  voltage, a supply or a reaction's total off by more than 1% of its [scale](checking.md#how-far-off-the-grid-is),
  with which way and about how much ("the right contact's current reads about 8% too small"),
  estimated from the solution itself ([how](internals.md#the-grids-error)). The warning carries `error` (signed, in the reading's unit)
  and `regrid`, a grid that should bring it under 1%, ready for `dev.regrid(warning.regrid)`. Where a
  double layer lies inside one cell, that grid gives it the `hmin` it needs. With more than two
  terminals it refines the other regions too, since each current can depend on a different part of
  the device. A blocking contact's charge is warned of too, since in a steady state it has nothing else to read. Any other
  stored charge isn't (`gridErrors` has it). Every solve is judged, a slider's too: a grid right where the page opens can be
  too coarse at the slider's end. It's worked out when `r.warnings` is first read, in about half a millisecond,
  4 at most on the devices in these docs, so a curve read for its currents alone doesn't wait for it.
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
  It is a rule of thumb, worst cases measured on other devices: in a steady state the grid's own estimate judges what it doubts, and
  where every current, voltage and reaction (and a plate's charge) is within 1% all the same, the layer is drawn thinner than a
  line and nothing much reacts in it, the warning is a note. So with `grid.drift`, next.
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
  For a Maxwell–Stefan liquid the estimate covers one steady, strictly neutral, planar region
  with one solvent, no fixed charge or sources and one ion passing between reversible electrodes
  or from a bath. Check other mixtures and transients on a finer grid.
  In a transient at a held current a small error in the amount of salt left at an electrode can move
  the voltage a long way. `grid.salt-end` checks that voltage for [a battery's electrolyte](templates-electrochemistry.md#a-batterys-electrolyte-at-a-current-changed-while-it-runs)
  and other ideal salts of two opposite, equal-magnitude charges between like reversible electrodes.
  Its size is approximate. Repeat the run from the start on `dev.regrid(warning.regrid)` and compare
  at the same time. Shorten the cells throughout the layer, including the larger ones inside.
- **Lower `ratio` where a rate changes sharply across graded cells** (SRH generation across a
  depletion layer): the error then follows the grading, not `hmin`.
- **A homogeneous reaction feeding an electrode** (a CE mechanism) works within its reaction
  layer, $`\sqrt{D/k}`$: give it cells a fraction of that.
- **In a transient, a diffusion layer grows from the electrode as $`\sqrt{Dt}`$**, so give `hmin` a
  small fraction of $`\sqrt{Dt}`$ at the earliest time that matters (half of it reads the current about
  1% low), and `hmax` one at the times the layer has reached the middle. While the front is still
  inside the first cell at a contact or a reacting face, `grid.front` warns of a sharp change there.
  It names the time on the simulation clock. It cannot size the error at a terminal. In a porous
  electrode after a voltage step, for example, the current can read low while the charge passed
  reads high. The warning judges the moment a call ends at, so a trace's first rows
  (`record`) may have been taken before the front was resolved with nothing said.
- **An analytic diffuse layer wants the opposite**: an edge cell *wider* than what the layer
  excludes ([the diffuse layer](faces.md#interfaces)).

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
