# Numerics

What driftlet discretizes, how it solves the discrete equations, and which of its answers are
exact for them, which are estimated and which are only measured. This page is about the method (a picture of it is under
[Records](#records-one-way-to-write-every-law));
[internals](internals.md) covers the same ground module by module, with each module's contract,
and [reliability](reliability.md) is how far the answers have been checked against physics.

The guiding constraint: every equation couples a node only to its neighbours, so the Jacobian is
**block-tridiagonal**, and one Newton step is one block-Thomas sweep. What isn't local (a
conserved amount summed over a region, a terminal's voltage that a port reads over its window, an
island's summed balance, a terminal's current read at a cut) is a short dense **border** around
that matrix, solved through its Schur complement. Physics that would couple distant nodes in bulk
is out of scope.

## What's exact, and what isn't

| Claim | Status |
|---|---|
| At equilibrium every μ̄ is flat, and every rate is exactly zero there | exact for the discrete equations: each rate law carries a factor $`\mathrm{expm1}`$ of its affinity ([fluxes](#fluxes), [reactions](#reactions-and-storage)) |
| Every channel's rate goes onto each of its rows by its stoichiometry, so balances telescope, and a closed amount's change over a step obeys the step's own homogeneous recurrence | exact to Newton's tolerance ([conservation](#conservation-and-the-second-laws-book)) |
| Scharfetter–Gummel's flux is the exact constant flux between two nodes for a potential linear between them (with a flow, steady convection–diffusion on any grid) | exact for that two-point problem; second order for the PDE ([fluxes](#fluxes)) |
| At a steady state, the power the terminals and any light bring in equals what the channels dissipate | an identity of the discrete equations, closing to the rows' residuals ([the second law's book](#conservation-and-the-second-laws-book)) |
| A steady state's distance from the root, `errorBound` | an a posteriori estimate, not a bound ([steady state](#steady-state)) |
| `advance`'s `rtol`, at the time a call returns | measured on fifteen devices and a fuzzer, not proved ([time stepping](#time-stepping)) |
| An impedance point's current to 1e-6 of itself | the linear solve's round-off, estimated; nothing of the grid's error ([impedance](#small-signal-impedance)) |
| `stability()`'s verdict | decided for the discrete linearization by certificates, one of them sufficient and not necessary ([stability](#linear-stability)) |

None of these is a statement about the grid: every book above can balance while the answer is still 5%
off ([grid error](#grid-error) says why). How far a steady reading is off on its grid is estimated,
signed, from the solution (`check(r).gridErrors`, the warning `grid.error`); the kit's `check(r)` also solves on
a grid twice as fine. A transient's grid is checked by running it again on a finer one.

## Why these methods

The choices a numerical reader may ask about. The comparisons are the standard textbook ones, from
memory: we haven't built the alternatives and raced them, except where a number is given.

- **Plain JavaScript, not WebAssembly, and no dependencies.** A page needs no build step (npm's `dist/` is the same
  source bundled, and `src/` runs as it is), and a law is written in one place, where a reader can follow it. Devices are small enough to allow
  it: a few hundred nodes, a few unknowns each. A compiled kernel might well be faster; we haven't measured by how much.
- **Newton on every equation at once, not Gummel's alternation** (Poisson, then each carrier, in
  turn). The alternation is cheap and slows or stalls where the equations feed on each other: high injection,
  fast reactions, a terminal held at a current. Impedance, stability and `branch` need the whole Jacobian
  in any case.
- **BDF2 in time.** Gauss's law and the ties store nothing, and a double layer or a dielectric relaxes many
  decades faster than the ions, so the formula must damp what it steps over. Crank–Nicolson doesn't, and
  rings; backward Euler does, at first order. BDF2, once it is running, is second order for one solve a step, where TR-BDF2 and the
  implicit Runge–Kutta formulas take two or more. In return it needs a past, so each jump starts again
  from backward Euler, and over long steps it damps a
  growing oscillation as if it decayed (`advance` looks for one where a run comes to rest).
- **No pivoting between blocks.** Exchanging rows across blocks would fill in the band. A pivot that fails
  moves into the border instead, and the exact action refines what the factor got wrong
  ([linear algebra](#linear-algebra)).
- **The grid judged from one solution, not two.** A steady solve's own estimate says how far its grid puts each reading off, and which
  way, for a millisecond or so, a fifth to four fifths of a short warm solve ([grid error](#grid-error)). A second solve on a finer grid costs more than the
  first. `check(r)` does it, for when the answer matters more than the wait.

## The equations

In one dimension, inside each region, every species $`i`$ present there obeys a balance, a flux
law and its material's statistics, and the electrostatic potential obeys Gauss's law:

```math
\begin{aligned}
&\frac{\partial c_i}{\partial t} + \frac{\partial N_i}{\partial x} = \sum_r \nu_{ir}\, r_r
  && \quad\text{(conservation, with bulk reactions } r\text{)} \\
&N_i = -\frac{D_i c_i}{RT}\frac{\partial\bar\mu_i}{\partial x} + v\, c_i
  - \frac{D_{\mathrm{mix}}}{RT}\Big(P\,\frac{\partial\bar\mu}{\partial x}\Big)_i
  && \quad\text{(drift and diffusion, advection, eddy mixing)} \\
&\bar\mu_i = \mu^\circ_i + z_i F\phi + RT\zeta_i, \qquad c_i = c_i(\zeta)
  && \quad\text{(the material's statistics)} \\
&-\frac{\partial}{\partial x}\Big(\varepsilon\frac{\partial\phi}{\partial x}\Big) = F\sum_i z_i c_i + \rho_{\mathrm{fixed}}
  && \quad\text{(Gauss)}
\end{aligned}
```

Each reaction runs at a rate that vanishes with its affinity $`A`$, taken from its participants'
$`\bar\mu`$ (mass action: $`r = k_f \prod c^\nu\,(1 - e^{-A/RT})`$). In a strictly neutral material
($`\varepsilon = 0`$) Gauss's law becomes the constraint $`F\sum_i z_i c_i + \rho_{\mathrm{fixed}} = 0`$. A
**conductor** (a metal) has only its carrier, Ohm's law, no storage in its bulk and no $`\phi`$; an
**insertion host** is a conductor that also holds a neutral inserted species on a lattice; a
Maxwell–Stefan mixture replaces the flux law by its coupled friction law. At each face the laws
are local to the face (continuity of a level, a conductance, a blocked species, reactions with
their rates, a capacitance or a dipole for $`\phi`$), and contacts and ports join the device to
outside phases at known levels. [The device reference](device.md) has every option.

### Records: one way to write every law

2.0 compiles each feature of a definition into **records**, and the solver reads only those
(src/features.js builds them, src/layout.js resolves them). A record declares:

- **unknowns**, each in one block (a node's, or a face's);
- **channels**: a rate (a flux, a reaction, a displacement), a function of affine inputs of the
  unknowns, with an affinity and a stoichiometry $`\nu`$ over the rows it moves;
- **stores**: an amount on a balance row, its charge booked on a Gauss row;
- **holds**: a level a drive fixes (a contact's), which takes it out of the unknowns;
- **ties**: an ideal link, such as continuity of a level across a face.

One assembler evaluates them all (src/assemble.js): every channel's rate is scattered onto the
residual as $`F = -\sum \nu\,\mathrm{rate}`$, every store's amount into the storage $`S`$ of its row
and its charge into its Gauss row, and the operator's coefficients come from the same slopes. So
the residual, the Jacobian's entries and its exact action are one set of terms, not three
derivations that could drift apart. A law knows nothing of nodes or rows: it maps its inputs to a
value and its slopes (src/constitutive.js).

Compile checks what every record must satisfy before anything runs (src/layout.js): the
electrical gauge (every input unchanged by $`\hat\phi + s`$, $`\eta_i + z_i s`$ and each terminal's
$`\hat V + s`$), the chemical gauge (a shift of species references orthogonal to every reaction
changes nothing), each channel's affinity equal to $`-\sum \nu\,\eta`$ over its own endpoints, and its
declared second-law kind (dissipative, store, tie, driven or modulating) consistent with what it
is. src/probe.js then checks each kind at random admissible states: a dissipative rate has the
sign of its affinity and vanishes with it, a store's Jacobian on its own rows is symmetric (a free
energy's Hessian), a coupled group's conductances are symmetric and positive semidefinite.

![A region's two nodes and a face between two regions, drawn as records: each species' level is a rail of unknowns with φ's rail between the charged ones](diagrams/records-network.svg)

As a network: each species' level is a rail of unknowns, and φ's rail runs between the charged
ones. A store sits on a node's level, its charge zF booked to φ's Gauss row; a channel joins two
levels (a flux along a rail, a reaction across rails); displacement, εA/h, joins φ's nodes; a hold
fixes a contact's level; and a face is two nodes at one x, joined only by its own ties and
channels. A neutral species has no link to φ. Linearize every element at equilibrium and this is
the equivalent circuit of Jamnik and Maier (*Phys. Chem. Chem. Phys.* 3, 1668 (2001), Fig. 2d),
with the displacement rail in the middle and the stores as its chemical capacitors. Sah drew the
same three-rail line for electrons, holes and a trap (*Solid-State Electron.* 13, 1547 (1970),
Fig. 4.1a), and Oster, Perelson and Katchalsky the general network of stores, dissipative
couplings and reactions as transducers, with Tellegen's theorem over it (*Nature* 234, 393
(1971), Fig. 3 and eq. 27).

## Unknowns

At a node of an ordinary region the unknowns are $`\hat\phi = F\phi/RT`$ (bookkeeping, per
material) and $`\eta_i = \bar\mu_i/RT`$ for each species present. Faces add their own (a plane's
$`\hat\phi`$ beside a diffuse layer, a gate's fraction open, a surface's coverages as levels, a tie
kept as a multiplier), and a terminal driven by a current or through a resistance adds its voltage.
A held level is no unknown: its value is the drive's, and the held box's balance becomes a
**readback** row, evaluated by the same assembler, whose value is what the terminal supplies
([terminals](#terminals-and-drives)).

Concentrations follow through each material's statistics, $`c = c(\zeta)`$ with
$`\zeta_i = \eta_i - z_i\hat\phi - \mu^\circ_i/RT`$ (ideal: $`c_i = c_{\mathrm{ref},i}\,e^{\zeta_i}`$).
Working in $`\bar\mu`$ rather than $`c`$ is a trade:

- **For:** concentrations are positive with no clamping (which would break conservation);
  equilibrium is exactly flat $`\bar\mu`$; contacts, alignments, affinities and electrode kinetics
  are natural in $`\bar\mu`$.
- **Against:** storage is nonlinear in the unknowns, so conservation holds to Newton's tolerance
  rather than trivially; and a scarce species' level (a minority carrier's) is weakly determined,
  so Newton can swing it far. Damping and step control handle that.

Concentration variables (the usual TCAD choice) conserve at every iteration but need positivity
fixes that are fiddly or non-conservative; Slotboom variables $`e^{\eta}`$ overflow at modest
voltages.

### Compensated levels

A majority carrier carrying a small current needs a step in its quasi-Fermi level between
neighbouring nodes below the resolution of $`\eta`$ itself: holes in 1e16 cm⁻³ p-silicon carrying a
µA/m² reverse current need $`\Delta\eta \approx`$ 5e-16 across a 1 nm cell
($`J/(FDc)`$ times the cell), while $`\eta \approx 20`$ has an ulp of 3.6e-15. In plain doubles that
current would come out as zero or as a whole number of ulps. (Concentration variables meet the
same wall, as a cancellation between drift and diffusion.)

So every unknown is a double-double, `u + uLo`, and every input of a law is an affine form of the
unknowns summed in two words and rounded once (src/forms.js, src/kernels/sum.js): a difference
of neighbouring levels keeps its digits (their high parts subtract exactly, by Sterbenz's lemma),
and so does an affinity, whose terms carry $`\mu^\circ/RT`$ of tens while a fast reaction settles at
an affinity of its rate over $`k_f`$. Updates are added with an error-free two-sum. The
factorization is in plain doubles: Newton's fixed point is set by the residual, not the Jacobian,
so an inexact factor only slows convergence (residual in high precision, correction in low).

## Grid and geometry

Nodes sit at positions $`x_k`$, and each owns a box reaching halfway to each neighbour (a
vertex-centred finite volume, the box method): $`\mathrm{vol}_k = (h_{k-1} + h_k)/2`$. Every region
boundary is a **doubled node**, two nodes at one $`x`$, each owning a half-box on its own side, so no
segment straddles a material step and nothing is averaged across one (no harmonic mean of $`D`$ or
$`\varepsilon`$ at an interface).

```
region A                                   region B
 o-------o------o----o--o-o-o|o-o-o--o----o------o-------o
                             ^ doubled node: L and R at the same x
```

Grids grade geometrically from `hmin` at each region's ends up to `hmax` ([device](definition.md#grid);
src/grid.js, node for node as 1.26.0's but where a [pad or a gate stops](definition.md#grid), so tools/oracle can compare the two). They're never refined automatically, to avoid performance
surprises; instead, results report each charged layer's edge cell against its Debye length and an
analytic diffuse layer's reach, and warn where a resolved double layer is coarser than its 1% law
([reliability](reliability.md#known-limits)).

With a [`geometry`](definition.md#geometry) the device has a cross-section $`A(x)`$, and every balance is
for totals through it. A box's volume is $`\int A\,dx`$ over it, and a segment's $`1/h`$ becomes
$`1/\int dx/A`$, the weighting that makes steady diffusion between two nodes exact for any $`A`$;
where $`A`$ vanishes at an end (a sphere's centre), that segment takes $`A`$ at its middle. A channel's
rate stays per area and is scattered times its cross-section, never its affinity. A planar device
has every factor exactly 1.

| Place | Holds |
|---|---|
| **Node** (a box) | its unknowns; its stores (each species' amount, $`\mathrm{vol}\cdot c`$, and the fixed charge); its bulk reactions' channels; one Gauss row and one balance row per species |
| **Segment** (within one material) | a flux channel per mobile species and the displacement $`-\varepsilon\Delta\phi/h`$, each computed once and scattered with + onto one box and − onto the other |
| **Face** (zero width) | its planes and gaps: a tie across it or a multiplier for what crosses it, a capacitance's store, its reactions' channels ([faces](#faces)) |
| **Contact** | holds on the end node's levels or $`\phi`$, and links to the outside ([terminals](#terminals-and-drives)) |

Output arrays are per node, so a face's $`x`$ appears twice and a step plots as a vertical line.

## Fluxes

Within a segment (constant $`D`$, $`\mu^\circ`$, $`\varepsilon`$), the Scharfetter–Gummel flux is the exact
constant flux of the two-point problem with a potential linear between the nodes:

```math
N = \frac{D}{h} \left[ B(d)\, c_L - B(-d)\, c_R \right], \qquad d = z (\hat\phi_R - \hat\phi_L) + \Delta\frac{\mu^\circ}{RT}, \qquad B(x) = \frac{x}{e^x - 1}.
```

With $`c_R = c_L\,e^{e - d}`$, $`e = \eta_R - \eta_L`$, it is written as one product, from the end the
flux comes from (src/constitutive.js `sg`):

```math
N = -\frac{D}{h}\, c_L\, B(d)\, \mathrm{expm1}(e) \quad (e \le 0), \qquad
N = \frac{D}{h}\, c_R\, B(-d)\, \mathrm{expm1}(-e) \quad (e > 0).
```

It is exactly zero at $`e = 0`$ (flat $`\bar\mu`$), and precise relative to the level difference
rather than a cancellation of two large terms. Anchored upstream, each slope is one term and the
$`\mathrm{expm1}`$ factor stays in $`[-1, 0]`$; anchored downstream, the slope in the upstream
level would be a difference of two terms of size $`g\,c\,B\,e^{|e|}`$, cancelling to zero by
$`|e| \approx 37`$. $`B`$ and $`B'`$ come from Taylor series near 0 and `expm1` elsewhere
(src/kernels/bernoulli.js); $`B`$ underflows gracefully against a barrier, so no far-drift branch
is needed.

What "exact" means here: for the two-point problem, a constant flux through a linear potential.
The PDE's potential isn't piecewise linear, so the scheme as a whole is second order in the cell
width. src/probe.js's patch test asks every transport law that claims this exactness for its
consequences, which the second law can't see (a first-order drift scheme passes the second law):
at uniform concentration in any field the flux is $`G c A`$, and at zero field it is
$`G (c_L - c_R)`$, with one conductance $`G > 0`$ for every sample.

That second order holds once the cells are short against the drift length $`kT/(qE)`$. Where a cell's drift
$`\mathrm{Pe} = |d|`$ is large and the flux varies across it, $`N(x) = N_0 + s\,x`$, the scheme's
flux is $`N`$ averaged with weight $`e^{-\mathrm{Pe}\,x/h}`$ from the upstream end, off the
midpoint's by $`\lambda\,s\,h`$ with $`\lambda = (\coth(\mathrm{Pe}/2) - 2/\mathrm{Pe})/2`$:
about $`\mathrm{Pe}/12`$ in a short cell, $`1/2`$ in a long one, where it is first order and acts
as a diffusion $`(\mathrm{Pe}/2)\coth(\mathrm{Pe}/2)`$ times the species' own along the drift (a
drifting packet spreads that much too fast). A depletion region's cells are long too, but its flux
is nearly constant, which the scheme is exact for, and its one-way fluxes are far larger than the net, so
an error in the net barely moves its carriers. The result warns where the concentration this error
moves, summed over a region, passes 1% of the species' amount there (`grid.drift`,
src/conditions.js).

**Advection** at velocity $`v`$ shifts the drift and the level difference by the cell Péclet number,
$`d \to d - \mathrm{Pe}`$, $`e \to e - \mathrm{Pe}`$, $`\mathrm{Pe} = vh/D`$ (src/constitutive.js
`sgFlow`). That is the exact constant-flux solution of $`N = vc - D(c' + c\,\psi')`$ across the
cell, so steady convection–diffusion is exact on any grid, at any Péclet number of either sign,
upwinding itself where the flow dominates:

```js
import { compile, GAS_CONSTANT } from 'driftlet';

// A neutral tracer between two held levels, carried by a flow at a cell Péclet number of 2 (where
// central differences start to oscillate), on 8 cells. Steady convection–diffusion is exact on
// any grid, so every node and the flux are the closed form's to rounding.
const T = 298.15, RT = GAS_CONSTANT * T, D = 1e-9, L = 1e-4, Pe = 16, v = (Pe * D) / L;
const held = (c) => ({ species: { X: { type: 'equilibrium', mu: RT * Math.log(c) } } }); // c in mol/m³ (cRef 1)
const r = compile({
  T,
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { w: { epsr: 0, species: { X: { D, mu0: 0 } } } },
  regions: [{ name: 'w', material: 'w', length: L, c0: { X: 0.5 }, velocity: v }],
  contacts: { left: held(1), right: held(0.1) },
  grid: { hmin: L / 8, hmax: L / 8 },
}).solve();
const exact = (x) => 1 - (0.9 * Math.expm1((Pe * x) / L)) / Math.expm1(Pe); // c(0) = 1, c(L) = 0.1
const N = v * (1 + 0.9 / Math.expm1(Pe)); // its flux, v·c − D·c′, mol/(m²·s)
const worst = Math.max(...r.x.map((x, k) => Math.abs(r.c.X[k] / exact(x) - 1)));
const to = (e) => (e < 1e-13 ? 'exact' : 'off'); // (to 1e-13, rounding's reach)
console.log(`profile ${to(worst)}, flux ${to(Math.abs(r.terminals.left.supply.X / N - 1))}`); // => profile exact, flux exact
```

A flow's channel is driven (the pump does its work), and its rate times its affinity is split
exactly, for the fitted profile, into the pump's power and a dissipation that is never negative,
which the probes check at random states (internals, [flow and
mixing](internals.md#flow-and-mixing)). **Eddy mixing** is a coupled group per segment,
$`N_i = -(D_{\mathrm{mix}}/h)\sum_j P_{ij}\,\Delta\eta_j`$ with
$`P = C - (Cz)(Cz)^\mathsf{T}/(z^\mathsf{T}Cz)`$, $`C`$ the diagonal of each species' logarithmic-mean
concentration over the segment: it carries no current ($`z^\mathsf{T}P = 0`$), is zero at level
$`\bar\mu`$, and adds $`D_{\mathrm{mix}}`$ to a neutral species' diffusivity exactly. Flow and mixing are
for ideal statistics; under a statistics model they're refused by name.

**Non-ideal statistics** enter as an excess potential, $`\mathrm{ex} = \zeta - \ln(c/c_{\mathrm{ref}})`$
(zero when ideal), taken linear along the segment as $`\phi`$ is, so the same flux holds with
$`d' = d + \mathrm{ex}_R - \mathrm{ex}_L`$ (src/statistics.js `sgStat`). It is still exactly zero at
equilibrium (the $`\mathrm{expm1}(e)`$ factor is untouched), and in the continuum it is
$`-(Dc/RT)\,\partial\bar\mu/\partial x`$, the generalised Einstein relation, by construction. It is
exact where the excess is itself linear across the cell: a single lattice species with no field
along it (its excess, $`\ln(1 + w)`$, is then linear in $`x`$ at steady state). Elsewhere it is second
order. Against the exact two-point solution with a linear potential (shooting, with src/fermi.js's
$`\mathcal{F}_{1/2}`$), one segment of a Fermi–Dirac species with $`|\Delta\zeta| = 0.5`$ and a drift of
10 thermal units is off by 1.2e-4 at a mean $`\zeta`$ of −5, 1.0% at 0, 2.7% at 5, 2.1% at 10, 1.3% at
20 and 0.7% at 40; a lattice species with one thermal unit of drift across it, by 0.4% to 3.8%
($`|\Delta\zeta|`$ 0.5 to 2, mean $`\zeta`$ from −2 to 2), and with none, by rounding. Refined, the error
falls as $`h^2`$ once the drift per cell is small. A model couples each flux to every species at both
nodes through $`K = \partial c/\partial\zeta`$, which fills the blocks but keeps them tridiagonal.

### Statistics

Each model maps $`\zeta`$ to $`c`$ and to $`K = \partial c/\partial\zeta`$, the Hessian of a pressure, so
$`K`$ is symmetric, and positive definite where the model is convex (src/statistics.js). Every
$`c`$-dependent term differentiates through $`K`$. Fermi–Dirac integrals (src/fermi.js) use an
alternating series below $`x = -2`$, Sommerfeld's expansion above 50, and piecewise Chebyshev fits
between, built on first use from a quadrature. The lattice gas is in closed form; Redlich–Kister is
solved by safeguarded Newton in $`\ln(x/(1 - x))`$, its convexity checked at construction (with
$`\bar\mu`$ the unknown, a non-convex isotherm has three compositions at one level); Debye–Hückel by its
fixed point on the dilute branch, its fold refused within a margin
([limits](#limits-what-refuses-and-why)). Rate laws read concentrations in their prefactors and
$`-\sum\nu\eta`$ in their affinity, so detailed balance is the ideal law's
([device](definition.md#bulk-reactions)).

## Reactions and storage

A reaction's net rate is written from its larger one-way rate: from the forward rate as
$`r_f\,(-\mathrm{expm1}(-a))`$ for $`a > 0`$, and from the backward one as
$`r_b\,\mathrm{expm1}(a)`$ for $`a < 0`$ ($`a = A/RT`$), so each factor stays in $`(-1, 1)`$ and neither
one-way rate underflows against the other's overflow (src/constitutive.js `massAction`, `srh`,
`auger`; Butler–Volmer and Marcus–Hush–Chidsey alike, which fall back to a sum of logarithms where
the product isn't finite). Each is exactly zero at $`a = 0`$, free of cancellation near it, and
dissipative ($`r\,a > 0`$ away from 0) whatever its parameters. Its affinity is the compensated sum
above, so its rate doesn't depend on the order the equation is written in. Electrode kinetics,
surface sites, gates and analytic double layers are laws of the same kind at a face
([device](faces.md#interfaces)).

A store's change over a step is computed as a stable finite difference, not as the difference of
two amounts (src/storage.js): an ideal species' change is its old amount times
$`\mathrm{expm1}(\Delta\zeta)`$, with $`\Delta\zeta`$ formed from the inputs' difference before either
end is rounded, so a small change in a large amount keeps its digits. Only the Jacobian uses the
storage derivative $`M = \partial S/\partial x`$.

## Faces

A face is a stack: $`k`$ planes, each with a fixed charge, and $`k + 1`$ gaps between the left edge,
the planes and the right edge, each gap with a dipole and optionally a capacitance (internals,
[faces](internals.md#faces)). The common cases:

- **Pinned** (between two materials): one uncharged plane and thin gaps, so $`\phi`$ steps by the
  summed dipole. A species present on both sides crosses by its link, continuity of its $`\bar\mu`$ by
  default. A sheet charge is a constant store in the plane's Gauss row.
- **Capacitive**: a membrane between two regions of $`\varepsilon > 0`$, its displacement
  $`C(\phi_L - \phi_R + \text{dipole})`$ a store channel between the two edges' Gauss rows, with its
  links (continuity, a conductance, a GHK permeability as Scharfetter–Gummel across the face with
  $`D/h \to P`$), each optionally gated: a gate is a face unknown relaxing at
  $`\alpha(V)(1 - x) - \beta(V)\,x`$, $`V`$ the membrane's own drop.
- **Beside a conductor**: the metal's plane carries its carrier's level and no $`\phi`$; the gap to the
  electrolyte's edge holds $`C`$ and the potential of zero charge. The metal's surface charge is a
  store at its edge node booked in the electrolyte's Gauss row, so transients, conservation and
  impedance all see the charging current. Its reactions take the carrier at the metal's plane.
- **A diffuse layer** (`diffuse: { epsr }`, beside a strictly neutral solution): the layer's
  countercharge is an isotherm, exact multi-ion Gouy–Chapman (src/diffuse.js), on a plane of its
  own: its excesses are stores on the edge node's balance rows, its charge in the plane's Gauss row,
  together the gradient of one grand potential. Reactions at the plane read their participants
  there (Frumkin's correction), drawn across the layer against its resistance.

A tie across an interior face (continuity of a level, or of $`\phi`$ across a dipole) is **shared**
by default (src/ties.js): the right side's unknown is the left's, the two sides' rows are summed
into one, and the face carries no multiplier, so it is index 1. The flux or displacement through
it is read back from one side's completed balance (at a steady state its channels and charges;
over a step with the step's storage change too). A tie another law reads, or one of several
species, stays a multiplier, a slot of its own whose row is the tie; `ties: 'multipliers'` keeps
every tie that way (index 2 at a level tie), as the twin to check against.

## Terminals and drives

Every terminal (a contact, or a port) has a voltage and a current into the device. A contact
**holds** levels on its end node: each held level leaves the unknowns, and the end box's balance for
that species becomes its readback, the box's completed balance evaluated by the same assembler: at
a steady state the species' supply into the device, over a step that plus the box's storage
change. A contact's $`\phi`$ law is a hold too: `'bulk'` holds the box neutral (its row is the box's
charge, its Gauss balance a readback: the charge the field ends on), a pinned law holds
$`\hat\phi`$ at the plate's level, a capacitive one adds a plate store, and `'uncharged'` adds nothing.
So contact fluxes and terminal currents are never unknowns: they're readbacks, computed from the
same terms as the rows the solve satisfies, and Kirchhoff over them misses by exactly the rows'
summed residuals. At a steady state a terminal no steady current can pass (its charge enters a
conserved amount no other held current does: a blocking plate at the far end, its own plate, a
species it exchanges blocked inside; `src/facts.js` `forcedCurrent`) reads 0, which it is exactly
there: its supplies' sum is its held boxes' balance, which rounds at the size of the fluxes through
them (−5.6e7 A/m² on a cell whose ideal solution had reached 1e39 mol/m³; test/behind-r.test.js).

A terminal **driven by a current** $`I`$, or by a source $`V_{\mathrm{src}}`$ behind a resistance $`R`$,
has its voltage as an unknown in its end node's block, and a row of its own: its current, as
$`\sum z \times`$ (its held boxes' supplies), with their storage and the terminal's charge as its
storage, less its source's rate (a current source is a driven channel, $`I/F`$; a series resistance a
dissipative one, $`(\hat V_{\mathrm{src}} - \hat V)\,V_T/(RF)`$). Read at the contact box, a small current
is the majority carriers' drift and diffusion cancelling (5e10 A/m² on a diode's default grid
against a reverse current of 1e-6). So Newton reads that row **at a cut** (src/terminal-cuts.js): it
adds $`z`$ times every balance row on the terminal's side of the cut of least conductance (across a
junction's depletion region; or every balance row, or none, where nothing passes at a steady state
and the row then reads the resistor alone), a row operation whose internal transfers cancel exactly in the
stencils' integer weights, and the terminal's voltage becomes a border unknown. Where no terminal is at a voltage, one end at a
current and the other behind $`R`$, the resistance alone ties the whole device's level, by $`h/R`$ in a step, and a short step loses that in the
rounding of every charge stored: there the one behind $`R`$ takes the sum of every row, the other terminal's too, which is Kirchhoff's law,
$`\sum I = 0`$, with no storage and no $`h`$ in it, and a jump moves every potential together until it holds. A conductor behind
a driven contact has its rows folded into the terminal's, so the row reads the current at the face
rather than through the metal's conductance.

A **port** is a terminal attached sideways to a window of one region: its links and reactions are
channels on the window's nodes, a held level is a hold there, and a terminal voltage a law reads
beyond its block's neighbours is compiled as a global unknown in the border.

## Linear algebra

The operator (src/operator.js) is compiled once per layout: every stencil is a coefficient times an
affine form of the unknowns, with flat index arrays for where each entry lands. Two things are
built from it:

- **The exact action.** `apply` contracts each form (a difference of levels,
  $`\delta\eta_R - \delta\eta_L`$, or $`\delta\eta - z\,\delta\hat\phi`$), compensated, before multiplying by its
  coefficient, so a flux's two large entries, which cancel for a nearly uniform $`\delta\eta`$, never
  meet as separate terms. In an inversion layer's 0.1 nm cells those entries are ~1e11, and the
  assembled matrix's product keeps only their round-off; the action keeps the difference. A
  region's uniform shift ($`z_i s`$ on each $`\eta_i`$, $`s`$ on $`\hat\phi`$) gives exactly zero inside it, as
  it must.
- **The factor.** The same terms expanded, each entry a compensated sum rounded once, into a block
  LU of the interior, with partial pivoting within each diagonal block (zero diagonal entries are
  fine) and none between blocks, and a Schur complement for the border (src/border.js,
  src/kernels/blockTridiagonal.js). Each row is first divided by the power of two nearest its
  largest entry (equilibration, exact), so partial pivoting compares like with like where a carrier
  balance sits beside a Gauss row. Factor and solve allocate nothing.

Every solve that matters is **refined** against the exact action: a (hi, lo) iterate whose residual
is taken over every row, the border included, each row to its own floor. The factor is a
preconditioner, not trusted alone. A solve reports its backward error (each row's residual over
its own terms) and, where asked, a forward estimate (the factor's correction at the returned
iterate), and stops on whichever the caller needs.

What the factor can't do it says, rather than returning noise:

- **Digits lost.** Each pivot carries the sum of the magnitudes it was formed from, and its loss is
  $`\log_{10}(\sum|\mathrm{terms}|/|\mathrm{pivot}|)`$. A pivot that lost 14 digits or more moves its slot
  into the border, where the Schur complement is formed beside the magnitudes it cancels; a Schur
  complement still losing 15 moves the slot $`A^{-1}B`$ amplifies most; a factor that can't get
  under that is suspect, and the probe decides.
- **The probe.** Per-pivot digits miss rounding that accumulates across blocks (a floating chain
  of 2,000 nodes ends on a pivot 1e-15 of its own terms). So a factor also refines one fixed generic
  right-hand side, which a singular operator can't satisfy, and moves a slot into the border, or
  refuses, where that stalls. Newton runs it in report mode: an island fails a generic forcing and
  is solved all the same, its state judged by the identities below.
- **Static pivots and the reverse sweep** (real factors). A pivot that cancels to exactly zero, or to
  1e-18 of what formed it, is replaced by 1e-15 of that rather than failing; refinement corrects
  the rest. Elimination from the left can't keep a mode that only later blocks hold (a closed,
  strictly neutral compartment at the left end, its $`\phi`$ fixed by nothing but the face beyond
  it), so where a column cancels below 1e-15 of what formed it, the system is factored from the right
  too, and that one kept where it loses nothing: a device and its mirror image factor the same way
  round.

## Steady state

A steady state is where a transient from the present state ends. `solve()` finds it as the root of
the steady equations, $`F(x) = 0`$ with no storage term, without stepping there: slow physics
(minority carriers filling an inversion layer) can take hours. It doesn't advance the clock, and it
doesn't ask whether the state is stable ([stability](#linear-stability)). Reactions far from
equilibrium can have several steady states, and Newton finds whichever its path leads to.

### The steady system

Without storage the steady equations say nothing of what a transient conserves, so each **conserved
combination** replaces one balance row of its support by its amount, $`w^\mathsf{T}S(x) = \text{target}`$,
the target read once from the starting state (src/facts.js, src/steady.js). The combinations are
the left null space of an incidence matrix whose rows are the species' stretches (each connected
run of regions a species moves through) and each terminal's charge, and whose columns are every
reaction and exchange and each terminal's current: a terminal held at a voltage leaves its current
free, and a current drive prescribes it. So a sealed species keeps its amount, each moiety a
reaction network conserves keeps its total, a closed battery at open circuit keeps its state of
charge, a floating gate its charge, and an immobile trap's two states their total node by node (a
law reading only its own node's block is written into its row, with no border). The rows replaced
are chosen by elimination, largest amount first, so the set stays independent, and each replaced
row is still checked at the end: its discarded equation must telescope. A held current that changes
a conserved amount (a plate charging) has no steady state, and the solve refuses it by name.

**Islands.** A set of balance rows coupled strongly among themselves and weakly to the rest (a
transistor's open base, an inversion layer fed by minority diffusion, a well behind barriers, two
species a fast reaction joins beside a slow one) holds its level only through its leaks, which can
be many orders weaker than its own conduction: eliminated, the level is lost to round-off below
anything Newton sees. src/linear-analysis.js finds such sets (rows joined by channels within 1e-8 of
their group's strongest, held by no exchange as strongly, holding no law's row) and transforms them:
one row becomes a pin, $`x_k - s = 0`$, and the border row sums every row of the set, so internal
transfers cancel exactly (their scatter weights are ±1 on two of its rows), leaving the leaks. That
is an invertible row operation and a renaming, exact, and the factor no longer subtracts the
island's conductances from themselves. Newton uses island rows where a factor is refused or a solve
fails at a state with islands, and keeps them to the end of the run; impedance, stability and branch
apply the same transformation.

### Newton

Each correction solves $`K\delta = -F`$, refined against the exact action, each row to its own floor.
It's scaled so that no potential (a $`\hat\phi`$, a level, a terminal's voltage) moves more than 10
thermal units, one factor for the whole update so the damped step keeps Newton's direction, and then
halved until Deuflhard's natural monotonicity test passes: the simplified correction
$`K^{-1}F(x + \lambda\delta)`$, on the same factor, shrinks to $`\theta \le 1 - \lambda/4`$ of $`\delta`$ in the
largest potential's change. That test is affine-invariant, so no row scaling decides a step (a
residual merit let a slow reaction under fast diffusion look converged while its inventory moved 37%
a step). Where the iteration's correction passed its first measure unrefined, the simplified
correction is the factor's own substitution, unmeasured: that is what a measure passing at once
returns, and θ only decides the damping, while every correction is still measured. Where the correction needed refining, the simplified one is refined too.

**Converged** means every row within `rtol` (1e-11) of the sum of its terms' magnitudes or within
1e-13 thermal units of its sensitivity, each law within its amount's tolerance, and the next
correction below `stepTol` (1e-8 thermal units) in every potential; that correction is then taken
where every row still passes after it. Then three **global identities** that no row's test can see,
each a slow mode's: Kirchhoff over the terminals' supplies; each stretch's balance, then each
process's own combinations, then every set of processes slower than some conductance on the
combinations the faster ones conserve; and one flux along each stretch between its sources. Each is
judged against what the last correction would still move it by. The first that fails is the reason:
a converged state that breaks one is never returned.

**A slow part** can hide from all three: a film behind a barrier, fed only by a reaction at 1e-18 /s, whose
species stay where the start put them. So where they pass, every weighting $`w`$ of the species balances is
judged at once. At a steady state $`N R = 0`$, $`N`$ the integer stoichiometry and $`R`$ the rates, each known to a
width $`d_j`$ (its rounding, 1e-6 of itself, and what a level change of 1e-7 thermal units would move it by); the
state stands only if no $`w`$ has

```math
\Big|\sum_j a_j R_j\Big| > \sum_j |a_j|\, d_j, \qquad a = w^{\mathsf T} N
```

In $`a`$ every fast process inside the part has cancelled, in integers, before a rate is summed, so its size can't
cover the gap. Where some $`w`$ fails, its weighted balance becomes a row of its own, as an island's does, Newton goes
on from there, and everything is judged again: the film comes to the levels its slow feeds set. Where that fails
too, the solve refuses (`solve.slow`), naming the part, what feeds it, and how long it would take to settle.
A state one of the three refused goes the same way, once nothing else has worked.

**What an ok result promises** is `state.errorBound`, 2·`stepTol`: every potential within it of the
root, where the last correction was solved on rows that see every island's level and the finish was
quadratic (the last full step contracted by 1e-2 or less, or the correction is under 1e-3 of
`stepTol`). It's an a posteriori estimate of a contracting iteration, not a proof. Otherwise
`solve()` refines once more from the certified state, and where that doesn't bound it either, the
result says why (`solve.unbounded`); a run whose corrections met the rows' rounding floor bounds
nothing, however its last correction came out; nor does one that leaves a slow part's balance open by more than the
promise takes, until the refinement has solved for that part. Newton also ends a run that has stopped making
progress: 56 iterations in a row with a row failing, each step cut to 1/16 or less, over which the
worst residual didn't halve (of 27,564 Newton runs in test and stress, the longest such stretch in
one that went on to converge was 28).

### Reaching it

Unless an amount is fed for ever, so that there is no steady state to find, `solve()` tries these in turn, each only
where the last found nothing (`policyOf` in src/steady.js has the exact order; [internals](internals.md#steady-solve) has the reasons):

1. **Newton from the state given**, where there is one.
2. **The cold start** (src/start.js): a first state from the facts alone. Held levels spread along each stretch between
   its holds; $`\hat\phi`$ by local neutrality where a box holds charge of both signs, else interpolated; levels a
   reaction fixes, at zero affinity; a sealed stretch at the flat level its amount fixes; a gate at its steady
   fraction; a terminal whose voltage is an unknown where the levels it reaches put it. Where Newton fails from there,
   other starts: from the definition's `c0`, from concentrations mixed linearly between two baths (Henderson's
   profile), with each double layer balanced first.
3. **A ramp in the drives** from every terminal at one voltage, halving a step that fails. Past a limiting
   current it closes in on the limit and says so.
4. **A march in the voltage** of a terminal held at a current or behind a resistance, until its current crosses the one
   asked. It reaches a junction that passes next to nothing at rest (a silicon diode at 150 K, $`J_s \sim 10^{-27}`$ A/m²).
   At a held current of 0 where the rest is an equilibrium, the rest is the answer. Past the fold where a ramp in
   the current stalls (a switch), it lands on the leg a source would jump to. (Where no ramp had stalled, this comes after 6.)
5. **The same again on island rows** (above), where a factor was near singular.
6. **The light ramped up** from $`10^{-30}`$ of its rate, then **the faces' zero-charge offsets** from zero: both end on the device's own numbers.
7. **The last retries**, each within a share of work, so that a setting with no answer is told in time: a walk to the
   drive asked from the state given; Newton's steps **taken in densities**, where a level has an exponential to climb; a
   cell solved **from its other end**; a walk from the open circuit, which of several steady states finds the one that leads
   to as the supply is turned up. A terminal no steady current can pass is held at its source's voltage instead of all these.

`diagnostics` says which of the later ones found it: `ramp`, `march`, `equilibrium`, `light`, `homotopy`, `walk`, `densities`, `otherEnd`, `atSource`.

Each stage ends in the same Newton and the same identities; none returns a state at another drive or
of another device. A `budgetMs` stops the policy at an iteration after its first Newton round, with
`ok: false` and no state.

## Time stepping

`advance()` integrates the semi-discrete system $`dS/dt + F(x) = 0`$ (the algebraic rows, Gauss and
ties among them, store nothing) with backward Euler or variable-step BDF2 (src/advance.js,
src/step-equation.js). A step of length $`h`$ after one of $`h_{\mathrm{prev}}`$, $`q = h/h_{\mathrm{prev}}`$,
solves on its balance rows

```math
a\,(S_{n+1} - S_n) - b\,(S_n - S_{n-1}) + h\,F(x_{n+1}) = 0, \qquad a = \frac{1 + 2q}{1 + q}, \quad b = \frac{q^2}{1 + q},
```

which is BDF2, and backward Euler with $`a = 1`$, $`b = 0`$; the algebraic rows keep $`F(x_{n+1}) = 0`$
in their own units. Each store's change is the stable difference above. A step longer than twice the
last is taken as backward Euler, inside variable-step BDF2's zero-stability limit ($`1 + \sqrt{2}`$),
and so is the first step of a call and the first after a breakpoint or a jump.

**Conservation over a step.** Summed over a closed stretch, $`F`$ telescopes to zero, so the amount's
change obeys $`a\,\Delta S_{n+1} = b\,\Delta S_n`$: it stays zero if it starts zero, to Newton's
tolerance. A terminal's charge in a conserved combination moves by $`h\sum w\,I/F`$ where its current
is held. Each accepted step is audited for exactly this (Kirchhoff, conserved amounts, each stretch's
and process's budget, flux cuts, with the step's own time weights), each store allowed what the last
correction moves it by.

Fixed steps (`step`) show the orders, here on a mode whose exact discrete answer is known:

```js
import { compile } from 'driftlet';

// A neutral species in a closed layer of 8 equal cells, started on the grid's slowest diffusion
// mode, c = 1 + 0.1 cos(πx/L) at the nodes. Box-method diffusion has that mode exactly, decaying at
// λ = −4D sin²(π/2N)/h² (1.3% slower than the continuum's −Dπ²/L², second order in the cells), so
// the discrete equations' answer at any time is known, and a step's error is the stepping's alone.
const D = 1e-9, L = 1e-6, N = 8, h = L / N, x = Array.from({ length: N + 1 }, (_, j) => j * h);
const dev = compile({
  T: 298.15,
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { d: { epsr: 0, species: { X: { D, mu0: 0 } } } },
  regions: [{ name: 'layer', material: 'd', length: L, c0: { X: { x, values: x.map((s) => 1 + 0.1 * Math.cos((Math.PI * s) / L)) } } }],
  grid: { hmin: h, hmax: h },
});
const lambda = (-4 * D * Math.sin(Math.PI / (2 * N)) ** 2) / h ** 2, t = 2 / -lambda; // two e-folds
const run = (n, method) => dev.advance({ to: t, step: t / n, method }); // n fixed steps from c0
const error = (r) => (r.c.X[0] - 1) / (0.1 * Math.exp(lambda * t)) - 1; // the mode's amplitude, off exact
const ratios = (method) => {
  const e = [20, 40, 80].map((n) => error(run(n, method)));
  return [e[0] / e[1], e[1] / e[2]].map((q) => q.toFixed(1)).join(' ');
};
console.log(ratios('be')); // => 2.0 2.0 (halving h halves backward Euler's error: first order)
console.log(ratios('bdf2')); // => 4.2 4.0 (and quarters BDF2's: second order, after its first BE step)
const r = run(20, 'bdf2');
console.log(r.amounts[0].closed && Math.abs(r.amounts[0].amount / L - 1) < 1e-15 ? 'kept' : 'lost'); // => kept (the closed amount, to rounding)
```

**A start, and a jump.** A null start is projected onto the algebraic rows at fixed amounts (each
region's `c0` its seeds), or, for a terminal held at a current or behind a resistance with no `c0`
written, starts from the device at rest with that terminal open ($`I = 0`$). Either way a terminal
behind R starts with the charge it rests with, at the V it rests at, so a plate charges through R from
$`t = 0`$ on the RC curve (test/behind-r.test.js). A terminal that stores nothing (no plate, its boxes
strictly neutral) has no charge to keep: its V is set at once by its current at the `c0` written (behind
R, on its load line), so row 0 of a cold `advance()` is that state, a liquid junction's voltage already
there (test/junction-start.test.js). A jump in a held voltage projects the state onto the algebraic rows at the new
drive, every independent amount kept (src/step-start.js): the instantaneous response, its charge
per terminal returned as an impulse. It converges as a step does, at its rows' rounding where a
mode of φ rounds above Newton's own tolerance (a face inside one strictly neutral region: 2e-9 $`V_T`$). A terminal driven by a current or through a resistance keeps
its stored charge across a jump (it passes no impulse). A conductor held by a contact moves rigidly
with it; its RC, ~1e-14 s for a micron of platinum, is booked as an impulse rather than resolved. A
conductor no contact holds at a voltage (behind a port's conductance, behind its contact's
resistance, or floating) keeps its charge, so the jump is followed by its circuit's RC
(test/jump-behind-resistance.test.js).

**Charge clusters on short steps.** A strictly neutral node, or a face between two such sides, is a
closed charge cluster: shifting its potential moves no amount, and only $`h`$ times the transport
through it fixes it, so as $`h`$ falls below the cluster's charging time the step's matrix goes
singular. Where Gauss would lose the potential ($`h\,g < 10^{-4}\,a\,C`$, $`g`$ its transport
sensitivity, $`C`$ its capacity), one of its Gauss rows becomes its charge continuity, $`\sum z\,F`$
over its balance rows, a row of order one at every $`h`$ (src/clusters.js): the rule the jump's
projection follows at $`h = 0`$.

**Gauss rows as their change.** An absolute Gauss row rounds at $`\epsilon`$ of a box's charge. Below
the dielectric time that rounding moves the mode that shifts $`\hat\phi`$ by $`\delta`$ and each level by
$`z_i\delta`$ (which changes no amount, and is held by $`\varepsilon`$ alone) by about
$`\epsilon\,\Delta x\,\ell/\lambda_D^2`$ thermal units, $`\ell`$ the distance to the held end: 4e-7 to
4e-6 on electrolytes 1e5 to 1e6 Debye lengths long, past Newton's floor. So beside a conductor,
after a jump, from a start no step produced, and wherever Newton stalls near its root, the Gauss
rows are written as their change over the step, $`\Delta F`$, the start's residual carried rather than
repaired: their rounding is then $`\epsilon`$ of what the step changes, and the absolute rows are still
held to their own tolerance. (Repairing the residual at every step re-injects one rounding a step,
past the promise at `rtol` 1e-6.)

### Error control, and what `rtol` promises

A step's error is estimated, by default, against a quadratic predictor through the last three
accepted states (Milne's device: one Newton solve a step), the gap taken in the stored amounts where
BDF2's error lives and passed through the step's own factor, so a stiff or algebraic row gets only
what its coupling gives it. The first three steps after a start, a breakpoint or a jump, and every
backward Euler step, compare the step with two half steps instead (`errorEstimate: 'halves'` does
that throughout). The next step is $`h\cdot\max(0.5, \min(2, 0.75\,\rho))`$, $`\rho`$ the inverse of the
error ratio to the power $`1/(p + 1)`$ (one power lower where a current sets it); a rejected step is
halved. In a call's opening, where a shorter step read no better than a longer one (its error is then
the step's rounding, growing as $`1/h`$, not truncation), it tries longer steps instead, each accepted
only on its own estimate.

The promise (adaptive steps, the default) is at the time a call returns, not per step: every
potential within (`rtol` + `atol`) RT (or `rtol`/40 of its largest excursion, once it has
moved more than 40 RT), every stored amount within `rtol` of itself, every terminal current within
`rtol` of itself plus its resolution. How it's kept:

- Each step's local error is held to $`\kappa\cdot\mathrm{rtol}`$, $`\kappa = \sqrt{\mathrm{rtol}}`$. Held to
  `rtol` itself, BDF2's error at the end grows as the 2/3 power of the local tolerance where errors
  accumulate, so it falls behind `rtol` as `rtol` falls (a charged well's current came out 6.5, 14 and
  65 times `rtol` off at 1e-3, 1e-4 and 1e-6).
- The step's linearized error is carried forward, one back-substitution a step with the step's own
  factor and its defect $`-c_3 h^3 \ddot F`$ (backward Euler's $`(h^2/2)\dot F`$), through jumps and from call
  to call (`state.carried`); the returned state, each current and each floating voltage are judged
  by it. Over twice its scale the call reruns tighter; over three times after that, a current or a
  voltage refuses the call, and a state comes back with the warning `advance.state-error`; a reading
  over by what the calls before it left, or a small current's by what is small beside its largest, comes back with `advance.accuracy`.
- Each terminal's current at the returned time is read from the state, not from the last step's
  storage difference: with $`K^\mathsf{T}\lambda = \partial T/\partial x`$ ($`K`$ the step's matrix at $`h = 0`$,
  $`T`$ the terminal's stored charge), $`I/F = \sum g\,R - \lambda\cdot F`$, the discrete Shockley–Ramo
  theorem (src/state-current.js). `currentError` is $`\nabla I\cdot E`$ from the carried error, and
  `currentResolution` what an ulp of every row moves the reading by: where the promise stops.

It is **measured, not proved**: on fifteen devices against Richardson-extrapolated fixed-step
references, the worst error over currents, voltages, potentials and amounts, over its promised
scale, was 1.50 at `rtol` 1e-3, 1.00 at 1e-4 and 1.49 at 1e-6, and a fuzzer of the promise runs in CI
([reliability](reliability.md#accurate-in-time-advances-promise)). It covers the time stepping
since the start, not the grid, nor the start's own error.

**What local error control covers.** Each step's error is held, and that bounds the end's error only
where the trajectory forgets its errors, a flow that contracts: a decay, a relaxation, a response
that follows its drive. Where it doesn't, the errors add up or grow, and no step's check sees it; the
carried error sees some of it:

- On a **limit cycle** (an oscillation with no drive to lock its phase) the phase error grows
  linearly in time. The Brusselator's cycle at $`b = 3`$ runs fast by 8.1e-5 of $`t`$ at `rtol` 1e-3 and
  7.3e-6 at 1e-4, in proportion to `rtol`; its period is right to `rtol`, but its state at a given
  time drifts past the promise within some tens of periods. One call to 100 s ends 8.2× its scale,
  its rerun brings it to 1.6×, and a chain of calls that carries it past 3× says so.
- A **growing mode** started near its unstable steady state can be stepped over. Near the state the
  departure's error falls under the tolerance, the steps grow past the mode's period, and an implicit
  step that long damps a growing mode as it damps a decaying one (BDF2 damps an oscillation at
  $`\omega`$ by about $`\omega^4 h^3/4`$ a second). The Brusselator past its Hopf ($`b = 2.1`$), started 1e-4
  off its steady state, came back there to 2e-11, where the truth is a cycle from −28% to +45%.
  `advance()` warns (`advance.unstable-rest`, from `stability()` there) where its steps followed an
  oscillation into the state it ends at; a start at the steady state itself, or a growing mode with
  no oscillation to follow, it doesn't see.

What a caller can do: a tighter `rtol` (the phase error goes as `rtol`); a `maxStep` under the period
(a growth $`\sigma`$ survives BDF2's damping where $`\omega h < (4\sigma/\omega)^{1/3}`$: a step under $`P/18`$
for a growth of 1% of $`\omega`$, $`P/10`$ for 6%); and `stability()` on a rest state a call ends at.

**`promise: false`** is per-step control at `rtol`: no carried error, each current the step's
own reading, a record time inside a step read from the step's interpolant (BDF2's quadratic through
the last three step ends, backward Euler's line) rather than landed on, and no claim beyond each
step's. A `budgetMs` stops a call between attempts (the first runs whole) with the state so far, and
the state carries the controller's next step, so a chain of one-step frames takes the straight call's
steps. The facade refuses a `by` the clock can't represent to 0.1%; `retime()` moves a state's clock.

## Small-signal impedance

About a certified steady state, a unit perturbation of each driven terminal's drive gives, to first
order, on the solved rows (src/impedance.js)

```math
(J + i\omega M)\,\delta x + \Big(\frac{\partial F}{\partial \hat V} + i\omega\frac{\partial S}{\partial \hat V}\Big)\,\delta\hat V = 0,
```

$`J`$ and $`M`$ bound from their own stencils, never a difference of two assemblies. Each terminal's
$`\delta\hat V`$ is a border unknown pinned by its own row, so a stencil's drive part stays inside its form
and $`\delta\eta - z\,\delta\hat V`$ is contracted as one compensated difference (a forcing moved to the
right-hand side rounds away what passes: 3e-7 of a diode's current at 0.3 V). A held current's
terminal is excited by $`\delta(I/F)`$ and its $`Z = \delta V/\delta I`$ read directly; a source behind $`R`$
gives $`Y`$ per volt of the source. Each conserved combination takes a row as its amount's change,
$`w^\mathsf{T}M\,\delta x = -w^\mathsf{T}(\partial S/\partial\hat V)\,\delta\hat V`$, the same answer at every
$`\omega > 0`$ exactly (the replaced row is implied by the others), and it keeps the pencil regular as
$`\omega \to 0`$: a blocking device looks like a capacitor at low frequency, and $`\omega = 0`$ is the DC
limit on the fixed-amount manifold. Islands are transformed as in the steady solve (a MOS
capacitor's $`C(\omega)`$ from 1e-12 rad/s up, where every $`\omega \le 1`$ rad/s was refused without).

Each frequency is one complex factorization, refined against the exact action. The current is read
where its round-off is least: at each terminal's readback and, with two terminals at the ends, at
every cut between neighbouring nodes, where the total current, conduction plus $`i\omega F\,\delta D`$,
is the same (across a junction's depletion region, rather than at a contact whose terms are majority
conductances times a $`\delta\eta`$ cancelling its neighbour's to 1e-17). The readings must agree within
ten times their round-offs. A point is ok when its factor and solves converged, its current's
round-off is within `currentTol` (1e-6) of its size, and the readings agree; otherwise its numbers
are NaN, with a reason. What ok doesn't promise: a part of $`Z`$ far smaller than $`|Z|`$ (a nearly
ideal capacitor's loss) has no promise of its own, and nothing here knows the grid's error (the salt
cell on its default grid is 3.8e-3 from Macdonald's $`Z`$, beside a round-off of 9e-16). `rates`
evaluates the same response at complex Laplace rates.

## Linear stability

`stability()` freezes the drives at a certified steady state and asks for the modes of the pencil
$`-Jv = \lambda Mv`$, with each conserved amount's row and the island transformation as above
(src/stability.js; internals, [linear stability](internals.md#linear-stability)). The
modes come from shift-invert Arnoldi on the storage action $`M(J + sM)^{-1}`$, by default at DC and
at two shifts from the continuity rows' rate scales, each candidate verified on the pencil from both sides with an
error bar (iteration, entry round-off, and the state's own sensitivity at Newton's tolerance). A
mode list can miss a mode, so the verdict needs more:

- **`'unstable'`**: a verified growing mode more than ten error bars past the axis.
- **`'stable'`**, by one of three certificates: a complete finite count with every mode decaying;
  detailed balance to round-off (off-affinity slopes within 64 ε of each conductance, a coupled
  group's conductance matrix symmetric and positive semidefinite) with a convex store; or the
  **dissipation certificate**, Glansdorff and Prigogine's: with $`Q = \delta^2 F`$ the free energy's
  second variation (convex) and $`H`$ the excess dissipation, both on the states the algebraic rows
  allow, $`H - \tau Q`$ positive definite gives $`\mathrm{Re}\lambda \le -\tau`$ for every finite mode,
  however incomplete the search. It is sufficient and never necessary: near a fold, or with
  autocatalysis or a regenerative loop, $`H`$ is indefinite while every mode still decays. The
  inertias come from an unpivoted block $`LDL^\mathsf{T}`$ in the node blocks (src/storage-inertia.js):
  each count is exact for its computed pivots, and that their signs are right is measured, not
  proved.
- **`'stable'` or `'unstable'` at a driven terminal** (behind $`R`$, or at a held current), where none of these
  decides: if the dissipation certificate holds for the device with that terminal's $`\hat V`$ held, every growing
  mode of the driven one is a zero of $`1 + R\,Y(s)`$ ($`Y`$ the held device's admittance) with $`\mathrm{Re}\,s > 0`$,
  and the turning of $`1 + R\,Y(i\omega)`$ counts them. Each solve carries a bound for the whole interval about its
  frequency, and one definite form closes the count at infinity, so no frequency goes unjudged
  (src/stability-nyquist.js; [the argument](internals.md#counting-behind-a-resistance)). Within ten error
  bars of a mode on the axis (a fold, a Hopf point) it says nothing.
- **`contour: true`** counts the roots in the right half-plane independently, from the
  determinant's phase along the imaginary axis with enclosures of each pivot: certified for the
  discrete linearization at the state.
- Otherwise **`'undecided'`**, with the reason each certificate failed.

`branch()` traces steady states along one terminal's drive by pseudo-arclength continuation through
folds, on impedance's DC pencil with the arclength row in the driven terminal's place, each point
certified by Newton at its drive and marked by `stability()`.

## Carry, regrid and edit

A state belongs to the device that made it. `regrid()` and `edit()` compile new devices from the
model's own copy of its definition; `carry()` maps a state across by what each value means rather
than by slot (src/carry.js; internals, [carry](internals.md#carry-regrid-and-edit)):
unknowns at their place in their region, linearly between old nodes; every conserved stretch's
amount summed back, its levels shifted together, with $`\hat\phi`$ at strictly neutral nodes by
neutrality; then the step's own projection onto the algebraic rows, every box keeping its amount to
128 ulps. A terminal held at a voltage keeps it, and its stored charge is what Gauss makes of the
carried state (a regrid moves a plate's by its grid error, recorded and warned past 1e-9). The clock
is kept and the BDF2 history isn't, and impedance, stability and branch refuse a carried state until
it is solved again. A drive's kind (held at V, at I, behind R) is a control of the call, switched by
the same carry, exactly.

## Conservation and the second law's book

- **Discretely exact.** Every channel's rate goes onto each of its rows by its $`\nu`$: a transfer with
  +1 on one box and −1 on the other, a reaction by its stoichiometry. Summed over a stretch the
  transfers cancel and the reactions telescope by $`w\cdot\nu = 0`$, so the converged discrete solution
  conserves every amount and the total charge to round-off.
- **The iterate conserves to Newton's tolerance.** Storage is nonlinear in $`\eta`$, so a step's drift
  is its summed residual; the step audits it at acceptance, and the BDF2 recurrence keeps a closed
  amount's change zero (above).
- **Reported.** Every result's `amounts` lists each stretch's amount and whether it is closed; the
  kit's `check(r)` keeps each species' ledger ([kit](kit.md)).
- **The second law's book.** A channel's dissipation is its rate times its affinity, and the affinity
  is $`-\sum\nu\eta`$ over its own rows, so summed over channels,
  $`\sum_c r_c A_c = \sum_{\mathrm{rows}} \eta\,F`$. At a steady state $`F = 0`$ on the solved rows, and what
  is left is each held level times what its readback supplies, the power the terminals bring in
  (with a light's or a pump's work beside it). So input = dissipation + what leaves at the
  terminals is an identity of the discrete equations, closing to the rows' residuals, with each
  channel's term $`r\,A \ge 0`$ by its law (src/probe.js `ledger`; the kit's `dissipation(r)` splits it
  by mechanism and place, [checking](checking.md#where-the-power-goes)). Without external work, backward Euler lowers the convex
  free energy (the field's and the plates' included) on every step: by convexity its change is at
  most the new levels times the step's change of amounts, which is $`-h`$ times the dissipation. BDF2
  can raise it on a step.
- **While a state moves** the stores take up free energy too. Pairing each balance with its level and the
  step's own derivative $`D_h`$ of each Gauss row with its $`\hat\phi`$, input = dissipation + out +
  $`\sum_j \Xi_j\,D_h X_j`$ holds to rounding at every step, $`\Xi_j = \partial F/\partial X_j`$ what a
  store's amount $`X_j`$ costs to add to. Over a step the stores' free energy changes by
  $`\Xi_j\,\Delta X_j - B_j`$, with $`B_j = \int_0^1 (1-s)\,\Delta x\,K\,\Delta x\,ds \ge 0`$ from its law's
  slopes $`K`$, so a run's joules close with one term more, the time steps' own error (`stepError`):
  first order and positive under backward Euler, second order and of either sign under BDF2. At a jump of
  the drive the same $`B`$ is the half of the work that is lost at once (src/energy.js).

## Grid error

Every ledger and the second law's book close to round-off on any grid, even one whose current is 5%
off. The discrete equations aren't a damaged copy of the device. They are an honest device of their
own: a network of stores at the nodes joined by dissipating links. With constant coefficients, ideal
statistics and [Scharfetter–Gummel](#fluxes) segments on a planar steady state, that network is even a
device you could draw. Squash all the charge and every reaction onto thin sheets at the nodes and leave
the slabs between them empty, and driftlet's answer is that device's exact solution. (With graded
properties, other statistics or coupled fluxes it's no longer a device of slabs, but it's still a network that keeps
every law.) So conservation can't testify against a coarse grid. What can is what happens
inside a cell.

**The defect.** Take the continuum's true solution, read it off at the nodes, $`U`$, and put it into the
grid's equations $`F_h`$. They were solved by the grid's own answer $`u`$, $`F_h(u) = 0`$, so the true one
leaves something over:

```math
\tau = F_h(U).
```

$`\tau`$ is the phantom source you would have to inject at each node to make the true solution satisfy the
grid's equations. For small errors the rest is linear response, with Newton's own Jacobian $`J`$:

```math
J\,(U - u) \approx \tau .
```

This is the linearized error transport equation of finite-volume practice (Tyson 2018, eq. 2.10).
$`U`$ isn't known, but $`\tau`$ is local: it's what a cell's closed forms miss, read from the solved profiles
([the terms](internals.md#the-grids-error)).

- **In a segment**, Scharfetter–Gummel takes the flux as constant and the potential as straight. A source
  inside the cell changes the flux across it, and a charge bows the potential.
- **In a box**, a density or a rate is taken as its value at the node times the width.

One more back-substitution with the factor Newton left then gives the error in every reading at once, with its
sign. For example, 300 µm of lit n-type silicon at 100 V on an 89-node grid has a photoconductive gain of 2.298,
where the continuum's is 2.152: 6.79% high. The estimate, made from that grid's answer alone, says 6.74%. The
same error is a millionth of the terminal current, because the gain is a small difference of two large
currents. That's why the errors are given signed and in the reading's unit, so that [they can be
subtracted too](checking.md#how-far-off-the-grid-is).

**A layer inside one cell.** These terms are an expansion read from the coarse answer, and where a double layer is
thinner than the wall's first cell that answer hardly shows the layer: the expansion gives 0.9 of the error at
$`h = \lambda_D`$ and a little over half at $`5\,\lambda_D`$. So there the cell is solved again, on a mesh of its own,
Poisson's equation and the ions' constant fluxes between the values its two nodes have. The rest of the device sees
only two things of a cell. One is each ion's amount, weighed toward one end and toward the other:

```math
\int_0^h \Big(1 - \frac{x}{h}\Big)\,c_i\,dx , \qquad \int_0^h \frac{x}{h}\,c_i\,dx ,
```

where the grid takes $`h c_i/2`$ at each node. The other is its flux. With the true ones in the grid's place the wall
moves, and with it the cell's own ends, so a small Newton finds where the cell, the reactions at its wall and
the device behind them agree ([how](internals.md#a-layer-inside-one-cell)). Take a supercapacitor: 1 mm of 0.1 M
NaCl between two 0.2 F/m² plates, at 0.2 V on the default grid, each double layer a thousandth of a cell. Its charge is 26.7% high, by
Gouy, Chapman and Stern's formula, and the estimate says 26.7%. A grid twice as fine moves it 0.05%.

**Where it stops.** The device outside those cells is still linear about the coarse answer. Where the charge in the cells that are
left bends $`\phi`$ by more than $`3\,kT/e`$ across one, or a concentration there must change $`e`$-fold, the estimate is
given in words only. [Reliability](reliability.md#accurate-in-space) has the score.

**A layer's own test.** At rest, in a uniform planar ideal electrolyte with no fixed charge, the ions' osmotic
pressure less the field's stress is the same everywhere between two walls (Ben-Yaakov and Andelman 2010, eq. 4).
From an interior point $`b`$ to a blocking wall $`w`$, that fixes the wall charge its ions can support:

```math
Q_\Pi^2 = D_b^2 + 2\varepsilon RT \sum_i (c_{i,w} - c_{i,b}) .
```

Charge on a sheet breaks this balance: nothing holds the sheet against the field. On a uniform grid, in a weakly charged
layer, the solved charge is $`\sqrt{1 + (h/2\lambda_D)^2}`$ times $`Q_\Pi`$. `grid.debye` reports the ratio as
`pressureRatio`. It judges the layer, not the reading: behind a small capacitance in series, a layer hundreds of times
too stiff can move the plate's charge by 1%.

**A drifting packet** spreads too fast on long cells, by $`a\coth a`$ with $`a = vh/2D`$ ([`grid.drift`](definition.md#grid)).
Scharfetter–Gummel's hops between nodes have the right directions and the right mean time, but exponentially
distributed waits, and that randomness is the whole excess. A cleverer rule of hops doesn't help: on a uniform
grid, any linear scheme of positive rates that drifts at the right speed and obeys detailed balance, jumps of
several cells included, spreads a packet at least this much. A finer grid does help.

- W. C. Tyson, *On Numerical Error Estimation for the Finite-Volume Method with an Application to Computational
  Fluid Dynamics*, dissertation, Virginia Tech (2018).
- D. Ben-Yaakov and D. Andelman, "Revisiting the Poisson–Boltzmann theory: Charge surfaces, multivalent ions and
  inter-plate forces", *Physica A* **389**, 2956–2961 (2010).

## Strictly neutral materials

A material with $`\varepsilon = 0`$ has local neutrality in place of Gauss's law at its nodes and no
displacement along its segments; $`\phi`$ there is a multiplier fixed by neutrality given the levels.
The bulk limit $`\varepsilon \to 0`$ is smooth. At faces it isn't: with a pinned law and double layers the
grid can't resolve, the face's charge is crammed into the two half-boxes beside it and becomes
mesh-dependent, while the true $`\varepsilon \to 0`$ limit has no interface charge and a free Donnan-type
jump. So between two strictly neutral solutions the face is `'uncharged'` (its ties shared, the two
edges' rows summed), a pinned face beside an $`\varepsilon = 0`$ side is refused (summing a Gauss row with
a neutrality row would book its charge twice), and a double layer's charge comes from the analytic
Gouy–Chapman layer, at any grid ([faces](#faces)). In time, the cluster rule and the differenced
Gauss rows above keep such devices conditioned on short steps.

## Limits: what refuses and why

The rule is converge or say why: never a silent wrong answer. What the numerics refuse, each by
name:

- **A singular factor**: a pivot past 15 digits lost that no exchange into the border fixes, or a
  probe that can't refine; Newton first retries on island rows.
- **A steady state that isn't**: a converged state that fails Kirchhoff, a stretch's or a process's
  balance, or a flux along a stretch; a held current that changes a conserved amount (no steady
  state exists); a ramp past a limiting current.
- **A diffuse layer the grid can't hold** (src/conditions.js): the edge half-cell plus the layer must
  stay a positive-definite store on neutral changes of composition (for a z:z salt,
  $`h/2 > \lambda_D(1 - \mathrm{sech}(zs/2))`$); below it a storage coefficient crosses zero and a mode
  grows that the device doesn't have. And a layer's bulk must reach well past it ($`d \ge 2.65\,\lambda_D`$,
  where the semi-infinite isotherm's charge is off by about 1%). Each is checked at every state, and
  the refusal names the width the state needs.
- **Debye–Hückel at its fold**: a state within a margin of 1e-6 of where its dilute branch folds is
  refused; past where the law means anything (an ion's $`|\ln\gamma| > 1`$, or $`\kappa a > 1`$) it warns.
- **A `'bulk'` end beside $`\varepsilon > 0`$** where a species there is blocked or passed at a rate:
  neutrality there would float the end's $`\phi`$, and the contact would do work it doesn't book.
- **A held current's charge at an ohmic contact's held $`\phi`$**: that law's Newton system came back
  singular, so it is refused until solved (a pinned plate's is solved).
- **Time**: a step the clock can't resolve, a rerun that can't bring a current or a floating voltage
  inside three times its scale, an error estimate lost under the promise, the step budget spent.
- **Impedance**: a pencil singular at that frequency, an $`\omega`$ whose product with the smallest
  storage coefficient is subnormal, a $`Z`$ past the double range, and an admittance zero by structure
  (a held voltage where every other terminal holds its current).
- **Stability**: `'undecided'` where no certificate concludes, which is an answer, not an error.

What driftlet doesn't model (more than one dimension, tunnelling, impact ionisation, field-dependent
mobility, heat) is in the [README](../README.md#what-it-doesnt-do); features 1.x had that 2.x
doesn't yet, and what 1.x did differently, are in [migration](migration.md).
