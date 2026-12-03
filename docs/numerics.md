# Numerics

How driftlet turns the physics into equations and solves them. The guiding constraint: every
equation couples a node only to its neighbours, so the Jacobian is **block-tridiagonal** and
each Newton iteration is a single block-Thomas sweep. That constraint is what makes
interactive speeds possible, so non-local physics is out of scope.

## The equations

In one dimension, inside each region, every species $`i`$ present there obeys a balance, a flux
law and its material's statistics, and the electrostatic potential obeys Poisson's equation:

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
  && \quad\text{(Poisson)}
\end{aligned}
```

Each reaction runs at $`r = k_f \prod c^\nu\,(1 - e^{-A/RT})`$, its affinity $`A`$ from the reactants'
and products' $`\bar\mu`$. In a strictly neutral material ($`\varepsilon = 0`$) Poisson's equation becomes
the constraint $`F\sum_i z_i c_i + \rho_{\mathrm{fixed}} = 0`$. Some materials need less:

- A **conductor region** (a metal, a fast ion conductor) has only its carrier, with no storage in
  its bulk: $`\partial J/\partial x = 0`$ with Ohm's law $`J = -\sigma\,\partial V/\partial x`$, and no $`\phi`$.
- An **insertion host** holds its ion and carrier as one neutral combination, so $`\phi`$ cancels
  from everything there and is left undefined.
- A species absent from a material has no equations in it.

At each interface the laws are local to the face: per species, continuity of $`\bar\mu`$, a
conductance, a blocked face, or face reactions with their own rates; for $`\phi`$, an alignment
(dipole), neutrality or a Helmholtz capacitance, with the displacement continuous apart from any
sheet charge. Contacts and ports join the device to outside phases with known levels, and the
terminals to their circuits ([the device reference](device.md) has every option). The rest of
this page is how these become a block-tridiagonal Newton system.

## Unknowns

At a node of an ordinary region (a dielectric, a semiconductor, a resolved electrolyte), the
unknowns are:

- $`\hat\phi = F\phi/RT`$, the dimensionless (bookkeeping) electrostatic potential;
- $`\eta_i = \bar\mu_i/RT`$, the dimensionless electrochemical potential of each species present.

Each block holds only the unknowns that exist at its node, up to $`1 + (\text{number of species})`$.
A conductor region's nodes hold its carrier's $`\eta`$ and the flux through its single segment
([metal regions](#metal-regions)); an insertion host has no $`\phi`$ ([statistics](#statistics)), nor
does a charge-free region that nothing fixes it in (an oxide between silicon and a gate keeps its
$`\phi`$); a species absent from a material has no $`\eta`$ there; and each
interface adds a block of its own, for what crosses it ([interfaces](#interfaces-doubled-nodes-plus-a-flux-node)).

Concentrations follow from these through each material's statistics, $`c = c(\zeta)`$ with
$`\zeta_i = \eta_i - \mu^\circ_i/RT - z_i \hat\phi`$ (ideal: $`c_i = c_{\mathrm{ref},i} \cdot e^{\zeta_i}`$;
see [Statistics](#statistics) below). Working in $`\bar\mu`$ rather than $`c`$ is a deliberate
trade-off:

- **For $`\bar\mu`$:** concentrations are positive automatically, with no clamping (which would itself
  break conservation). Equilibrium is exactly flat $`\bar\mu`$. Contacts, alignments, affinities and
  Butler–Volmer are all natural in $`\bar\mu`$.
- **Against $`\bar\mu`$:**
  - Storage is nonlinear in the unknowns, so conservation holds to Newton's tolerance rather
    than trivially (see [Conservation](#conservation)).
  - A species' equations scale with its own concentration, so where it's scarce (minority
    carriers), its $`\bar\mu`$ is weakly determined and Newton can swing it wildly. Damping and time-step
    control deal with that.

Concentration variables (the usual TCAD choice) would conserve every iteration exactly, but
their positivity fixes are fiddly or non-conservative. Slotboom variables $`\exp(\eta)`$ overflow at
modest voltages.

### Extra precision where it matters: compensated μ̄

A majority carrier carrying a small current needs a quasi-Fermi step between neighbouring nodes
far below the resolution of $`\eta`$ itself. For example, holes in 1e16 cm⁻³ p-silicon carrying a
µA/m² reverse current need $`\Delta\eta \approx`$ 3e-19 across a cell, while $`\eta \approx 20`$ has an
ulp of 3.5e-15. In plain doubles that current would come out as exactly zero. (Concentration variables
hit the same wall, as cancellation between huge drift and diffusion terms.)

So every unknown is stored as a compensated double-double, `u + uLo`:

- Only *differences* of unknowns use the low part:
  $`\Delta\eta = (\mathrm{hi}_R - \mathrm{hi}_L) + (\mathrm{lo}_R - \mathrm{lo}_L)`$. Neighbouring
  values are close, so $`\mathrm{hi}_R - \mathrm{hi}_L`$ is exact (Sterbenz), and $`\Delta\eta`$ is
  recovered to ~1e-30 absolute.
- Updates use an error-free two-sum.
- The Jacobian and linear solve stay in plain doubles. Newton's fixed point is set by the
  residual, not the Jacobian, so an inexact Jacobian only slows convergence. This is the
  standard mixed-precision idea: residual in high precision, correction in low.

The cost is a few flops per unknown per iteration, lost in the noise. With it, left and right
contact currents agree to ~1e-10 down to µA/m² leakage; without it they disagreed by 3%.

## Grid and geometry

Nodes sit at positions $`x_k`$, and segments join consecutive nodes. Each node owns a box reaching
halfway to each neighbour (a vertex-centred finite volume, the "box method"):
$`\mathrm{vol}_k = (h_{k-1} + h_k)/2`$.

Every region boundary is a **doubled node**: two nodes at the same $`x`$, one per region, each
owning only a half-box on its own side. So no segment ever straddles a material step, and every
box is entirely one material.

```
region A                                   region B
 o-------o------o----o--o-o-o|o-o-o--o----o------o-------o
                             ^ doubled node: L and R at the same x
```

Grids grade geometrically from `hmin` at each region end up to `hmax`. They're never refined
automatically, to avoid performance surprises. Instead, solutions warn when a double layer the
model is meant to resolve is coarser than the local Debye length.

### A cross-section

With a [`geometry`](device.md#geometry), the device has a cross-section $`A(x)`$ (spherical
shells $`4\pi r^2`$, cylindrical $`2\pi r`$ with $`r = r_0 + x`$, or a profile), and every balance
is for totals through it:
$`\partial_t (A c_i) + \partial_x (A N_i) = A \sum_r \nu_{ir} r_r`$, and Gauss's law
$`-\partial_x (A\varepsilon\,\partial_x\phi) = A\rho`$. The box method carries this without writing out any
$`1/r`$ terms: a box's volume becomes $`\int A\,dx`$ over it (exactly, for each shape), and what a
segment, a face or a contact passes is multiplied by the area it passes through. A segment's
$`1/h`$ becomes $`1/\int dx/A`$ over it, its resistance per unit conductivity, which is the exact
weighting for steady diffusion (a constant total flux $`AN`$, so $`\Delta c = AN\int dx/A\,/D`$).
Scharfetter–Gummel keeps its form with that weighting, and so does the displacement. Where $`A`$
vanishes at an end (a sphere's centre), $`\int dx/A`$ diverges, so that segment takes $`A`$ at its
middle. A flux node's unknowns stay per area, entering each side's balance times the face's
area. A planar device has $`A = 1`$ and every factor is exactly 1, so it's unchanged to the last bit.

### What lives where

| Place | Holds |
|---|---|
| **Node** (box centre) | the unknowns $`\hat\phi`$, $`\eta_i`$, and hence $`c_i`$. The node's region supplies $`\mu^\circ`$, $`c_{\mathrm{ref}}`$, presence and fixed charge. Everything volumetric, times the box volume: storage $`\mathrm{vol}\cdot(c - c_{\mathrm{old}})/dt`$, space charge $`\mathrm{vol}\cdot(F\sum z c + \rho_{\mathrm{fixed}})`$, bulk reaction rates $`\mathrm{vol}\cdot\nu\cdot r`$. One Poisson row and one balance row per species. |
| **Segment** (always within one material) | particle fluxes $`N_i`$ (Scharfetter–Gummel, with the segment's $`D`$) and displacement $`D = -\varepsilon\Delta\phi/h`$ (the segment's $`\varepsilon`$). Each is computed **once** and added with + to the left box and − to the right box, which is what makes conservation telescope exactly. |
| **Interface** (zero width) | a zero-volume **flux node** between the doubled nodes (below). Its unknowns are what crosses ($`D_f`$ and each $`N_{f,i}`$); its rows are the surface's laws. |
| **Contact** | conditions on the outer face of the end node's half-box (below). |

Output arrays are indexed by node, so each interface $`x`$ appears twice and steps plot as true
vertical lines. Nothing is averaged across a material step: no harmonic means of $`D`$ or $`\varepsilon`$
across an interface, because no segment crosses one.

## Fluxes

Within a segment (constant $`D`$, $`\mu^\circ`$, $`\varepsilon`$), the Scharfetter–Gummel flux is the exact
constant-flux solution for a linear potential:

```math
N = \frac{D}{h} \left[ B(\Delta)\, c_L - B(-\Delta)\, c_R \right], \quad \Delta = z (\hat\phi_R - \hat\phi_L), \quad B(x) = \frac{x}{e^x - 1}
```

It's evaluated in an algebraically identical, better-conditioned form. Using
$`B(-\Delta) = B(\Delta)e^\Delta`$ and $`c_R e^\Delta = c_L e^{\Delta\eta}`$:

```math
N = -\frac{D}{h} \cdot B(\Delta) \cdot c_L \cdot \mathrm{expm1}(\eta_R - \eta_L)
```

This is exactly zero at equilibrium (flat $`\bar\mu`$), and it's precise relative to the quasi-Fermi
difference instead of being a cancellation of two large terms. $`B`$ and $`B'`$ are evaluated from a
Taylor series near 0 and with `expm1` elsewhere, finite for all arguments.

**Advection** at velocity $`v`$ adds to the drift: in the segment's Scharfetter–Gummel flux, the
potential and the quasi-Fermi difference are both shifted by the cell Péclet number
$`\mathrm{Pe} = v h/D`$, $`\Delta \to \Delta - \mathrm{Pe}`$, $`\Delta\eta \to \Delta\eta - \mathrm{Pe}`$.
That's the exact constant-flux solution of $`N = v c - D(c' + c \psi')`$ across the cell, so pure
convection–diffusion is exact on any grid, upwinding itself automatically at large $`\mathrm{Pe}`$.
Past a drift of 300 thermal units across a cell (flow toward −x past a cell Péclet number of 300),
the flux is taken from its downstream end, $`g B(-\Delta) c_R \operatorname{expm1}(-\Delta\eta)`$, the
same flux, since there $`B(\Delta)`$ underflows and $`\operatorname{expm1}(\Delta\eta)`$ overflows.

**Eddy mixing** is discretised on each segment as
$`N_i = -(D_{\mathrm{mix}}/h) \sum_j \bar P_{ij} \Delta\eta_j`$, where $`\bar P`$ is built from a
segment mobility $`\bar K`$. Between ideal ends $`\bar K`$ is the logarithmic mean of each
concentration, which makes a neutral species' mixing flux exactly $`-D_{\mathrm{mix}} \Delta c/h`$.
Between crowded ends it's $`\bar K = \tfrac12(R_L K_L R_L + R_R K_R R_R)`$ with
$`R = \mathrm{diag}(\sqrt{\bar c/c})`$ at each end: each end's $`K`$ rescaled to the logarithmic
means and averaged. That's the dilute form where statistics are ideal, positive definite, and
smooth in the state, and in a neutral solution it gives $`-D_{\mathrm{mix}} \Delta c/h`$ to second
order in the cells. (A secant $`\bar K`$, exact in $`\Delta c`$, can be built from the ends' $`c`$ and
$`\zeta`$ alone, but not smoothly: where a solution is uniform its correction depends on the
direction of $`\Delta\zeta`$, a kink right where a salt carries current.) The flux is exactly zero at
equilibrium, and exactly current-free ($`z^\mathsf{T}\bar P = 0`$ for any $`\bar P`$ built this way). Its
full Jacobian, including the dependence of $`\bar P`$ on both ends, keeps Newton quadratic. Through
$`K_L`$ and $`K_R`$ that needs $`\partial K/\partial\zeta`$, which the statistics models don't give, so
it's taken by central differences of the model (a step of 1e-5, accurate to about 1e-10).

With non-ideal statistics, $`\ln(c/c_{\mathrm{ref}}) = \zeta - \mathrm{ex}`$, where the excess
$`\mathrm{ex} = \zeta - \ln(c/c_{\mathrm{ref}})`$ is zero for ideal statistics. The excess enters
exactly like an extra potential, taken linear along the segment as $`\phi`$ is, so the same formula
holds with $`\Delta = z(\hat\phi_R - \hat\phi_L) + \mathrm{ex}_R - \mathrm{ex}_L`$. That's the
excess-chemical-potential generalisation of Scharfetter–Gummel: still exactly zero at
equilibrium, since the expm1 factor is untouched. It's exact for a single diffusing species on
a lattice with no field along it (neutral, or where $`\phi`$ is level: its excess is then
proportional to its grand potential, linear in $`x`$ at steady state) and second order otherwise,
a lattice species in a field included (one cell across $`\Delta\hat\phi = 1`$ is 5% off). A
Fermi–Dirac species' flux is second order too, not exact on any grid as ideal Scharfetter–Gummel
is: one segment against the exact two-point solution with a linear potential (mpmath's
$`\mathcal{F}_{1/2}`$, shooting; 2.0/review-stats `sg_exact.py`, rerun against this code) is
1.0% off at a mean $`\zeta`$ of 0, 2.7% at 5, 2.1% at 10, 1.3% at 20 and 0.7% at 40, with
$`|\Delta\zeta| = 0.5`$ and a drift of 10 thermal units across it (1e-4 at $`\zeta = -5`$), and
11% at worst for $`|\Delta\zeta| \le 2`$, $`|\Delta| \le 10`$ ($`\zeta`$ from 4 to 6). Refined, the
error falls as $`h^2`$ once the drift per cell is small, and about as $`h`$ while it is large. Its Jacobian couples each flux to every species at both nodes through
$`K`$, which fills the blocks but keeps them tridiagonal.

## Interfaces: doubled nodes plus a flux node

In the linear system, a zero-volume flux node sits between the two sides' nodes:

```
 … [node L] — [flux node f] — [node R] …
    φ̂_L, η_L     D_f, N_f,i      φ̂_R, η_R
```

Node L's balance rows treat $`D_f`$ and $`N_{f,i}`$ as outflow, and node R's treat them as inflow. The
flux node's own rows are the interface laws:

| Law | Row |
|---|---|
| $`\phi`$, `pinned` | $`\hat\phi_R - \hat\phi_L = \mathtt{dipole}/V_T`$ |
| $`\phi`$, `neutral` | $`D_f = 0`$ |
| $`\phi`$, `capacitive` | $`D_f + C \cdot V_T \cdot (\hat\phi_R - \hat\phi_L - \mathtt{dipole}/V_T) = 0`$ |
| species, equilibrium | $`\eta_R - \eta_L = 0`$ |
| species, blocked or absent on one side | $`N_f = 0`$ |
| species, conductance | $`N_f - G V_T (\eta_L - \eta_R)/(z^2 F) = 0`$ |
| face reaction $`k`$ | $`r_k - \mathrm{rate}_k(\mathrm{state}_L, \mathrm{state}_R) = 0`$, and each participant's edge node takes $`\nu \cdot r_k`$ |
| gate $`q`$ | $`(x_q - x_q^{\mathrm{old}})/dt - \alpha(V)(1 - x_q) + \beta(V)\,x_q = 0`$, $`V = V_T(\hat\phi_R - \hat\phi_L)`$; a gated permeability's $`P`$ takes $`\prod x^p`$ |

Every row couples only neighbours, with no penalty terms. A face reaction's rate is an unknown
of the face block, so the two edge nodes it couples meet only through the block between them;
so is a gate's fraction open, its row coupling it to the two edge nodes' $`\hat\phi`$, and the gated
fluxes to it, all within the face's block and its neighbours'. Newton's convergence and the time
step's error count a gate's change as they count a potential's in thermal units (1e-3 of $`m`$ is
0.3% of $`m^3`$), and a gate is evaluated in [0, 1] where Newton's iterates stray past its ends. A
membrane port's gates are unknowns of each window node's block, after its surface's coverages,
with the same row in the voltage across the port's capacitance there.
A species can take part in a reaction at a face and also cross it by a link (its flux slot)
at the same time; where it exists on both sides, that link must be given explicitly. A continuity
row has a zero diagonal block, but block Thomas still sees a non-singular block there once the
preceding elimination has run. Interface fluxes come out as unknowns, which is what the
solution reports per interface.

(An earlier design kept only the doubled nodes and put the flux in the right node's slot, with
the value read from the left node. That breaks tridiagonality, because the right node's other
segment then reaches two nodes back.)

A **sheet charge** at a face is booked in node R's Poisson row. With a `pinned` law that's
immaterial: the jump is fixed either way, and only the reported $`D_f`$ shifts by $`\sigma`$. With a
capacitive law it would matter, since the charge then sits on one plate or the other.

## Contacts

The end node's balance rows are complete except for the flux through the outer face. So
**before** a row is replaced by a contact condition, its residual *is* that flux (or
displacement). Contact fluxes and terminal currents are recovered exactly this way, with no
extra unknowns. Then:

- **Species in equilibrium with the outside phase:** the balance row becomes the Dirichlet row
  $`\eta = \mathtt{target}`$ (the known outside level).
- **$`\phi`$ `bulk`:** the Poisson row becomes local neutrality (total charge, mobile plus fixed, is
  zero). The recorded residual is the outside's surface charge.
- **$`\phi`$ `pinned`:** the Poisson row becomes the Dirichlet row
  $`\phi_{\mathrm{edge}} = V - \mathtt{zeroCharge}`$, again with the residual recorded as the outside's
  charge.
- **$`\phi`$ `capacitive`:** a term $`C \cdot ((V - \mathtt{zeroCharge}) - \phi_{\mathrm{edge}})`$ joins the
  Poisson row.
- **$`\phi`$ `neutral`:** nothing is added ($`D = 0`$ at the face).
- **Conductance links** add their fluxes to the balance rows. (Contacts carry no reactions:
  an electrode is a conductor region with reactions at its face.)

A left-end "contact flux node" would have a singular first block for block Thomas, which is why
contact fluxes are read from residuals instead. After each step these readouts (contact and port
fluxes, contact displacements, the last segment's current) are evaluated at the converged state
from only the boxes they come from, the two end nodes and the port windows with the segments and
faces that touch them, in the same order as a full assembly, so they're identical to one.

### Terminals

Every terminal (a contact, or a port) has a voltage $`V`$, held by its source or floating, and a
current into the device, $`I`$. Assembly records, for each:
- **$`B = \partial\,\mathrm{res}/\partial V`$**, a column: where its outside levels enter (Dirichlet
  rows, conductance links, a gate's or pinned $`\phi`$ law);
- **$`I`$ and $`C = \partial I/\partial x`$**, a row. A contact's current is read from its end box
  before the contact's own terms go in: the box's balance residuals are what must come through
  the contact (as for the flux readouts), plus the displacement through its $`\phi`$ law,
  $`(D_{\mathrm{in}} - D_{\mathrm{in},0})/dt`$. A port's is its sources over its window, with a held
  level's read from the row it replaces.

A floating terminal's voltage is an extra unknown, with its circuit law as an extra row:
$`I - I_{\mathrm{set}} = 0`$ (driven by a current) or $`I - (V_{\mathrm{src}} - V)/R = 0`$ (behind a
resistance). These don't fit the block-tridiagonal matrix $`T`$ (a port couples to its whole
window), so they're solved by bordering, together with a steady solve's dense rows, the
conserved amounts' and islands' (see [the steady system](#the-steady-system)): with
$`y = T^{-1}\,\mathrm{rhs}`$, $`X_k = T^{-1} B_k`$ and $`Q_q = T^{-1} e_q`$ (the response to a unit
pin; for a flat stretch's amount, to its shift), the update is
$`\delta = y + \sum Q_q \mu_q - \sum X_k\, \delta V_k`$, and the $`\mu`$ (pins) and $`\delta V`$ (terminals)
come from a small dense system of the extra rows. Each costs one more back-substitution per
Newton iteration.

A floating terminal (driven by a current, or behind a resistance) that alone feeds a conserved
combination (a host's electrons behind an open circuit, a gate's metal) can read its current
another way in a time step: as the combination's change, $`F\,(S - S^*)/(\lambda\, dt)`$, which the step's balance rows
sum to exactly (λ is its weight over the terminal's charge, $`w/z`$). Both readings are exact;
they differ in round-off, and in what Newton can see. Through a metal, the flux is $`G\,\Delta\eta`$
with its two $`\eta`$ all but equal: a floating gate's charging current fell below that at steps
of ~0.03 s, and the bordered system came out exactly singular (a gate at rest took 5000 steps
per 100 s, half rejected, where a held one takes 44). Over long steps the flux lets a closed host
drift from its charge (3 mV over 5e11 s, and steps failed by 4e12 s), where the change keeps
it. Over short ones the change is the amount's round-off over $`dt`$ (a cathode's 0.04 mol/m² of
electrons, 1e-6 A/m² at 1 µs), and the flux, its levels carried in two words, is far cleaner. So
a step reads the change where its round-off, $`\varepsilon F S/(\lambda\, dt)`$, is below 1e-6 of
the flux's estimate, $`\varepsilon\,\max|C|`$, and a step read by the flux that fails is tried once
more read by the change. (A gate charged through a resistance, read by its flux, was 0.9% off
backward Euler's exact RC response, silently; read by its change, it's exact to round-off.)

Sources are read at the end of a step (implicit), or at the present time in a steady solve.
`advance()` lands on every waveform breakpoint and restarts its order there.

## Statistics

Each node evaluates its material's statistics once per Newton iteration: $`c(\zeta)`$, the Jacobian
$`K = \partial c/\partial\zeta`$ ($`n \times n`$, symmetric positive definite), and the excess. Every
$`c`$-dependent term then differentiates through $`K`$:

- storage and space charge: $`\partial c_i/\partial\eta_j = K_{ij}`$,
  $`\partial c_i/\partial\hat\phi = -(Kz)_i`$;
- reaction prefactors: $`\partial \ln c_i/\partial\eta_j = K_{ij}/c_i`$;
- the $`\phi`$ row's response, and the Debye length in resolution warnings, use $`z^\mathsf{T} K z`$, the
  charge capacitance, in place of $`\sum z^2 c`$.

Nodes of ideal materials keep a separate fast path with $`K = \mathrm{diag}(c)`$ implied.

Model evaluation:

- **Explicit models** (Fermi–Dirac, lattice gas, insertion) evaluate $`c(\zeta)`$ in closed form.
- **Implicit models** solve a small problem per node: Redlich–Kister and tabulated OCVs by
  safeguarded Newton in $`\mathrm{logit}(x)`$; Debye–Hückel by Newton in $`\ln c`$, whose excess
  Hessian is rank one, so each step is a Sherman–Morrison update.
- **Fermi–Dirac integrals** $`\mathcal{F}_{1/2}`$ and $`\mathcal{F}_{-1/2}`$ use:
  - an alternating series below $`x = -2`$;
  - Sommerfeld's expansion above 50;
  - piecewise Chebyshev fits (degree 23, five intervals) in between, built on first use
    (~4 ms) from a trapezoid quadrature in $`u = \sqrt{t}`$.

  Relative error is ~6e-15.

Where a *concentration* is prescribed rather than a potential (bath compositions, spectators'
initial amounts), each model inverts itself for the $`\zeta`$ of those species, holding the others.
The lattice gas does this in closed form, and the others with the same scalar or small Newton
iterations.

An insertion host's species depend on $`\phi`$ only through their neutral combination, where it
cancels, so its $`\phi`$ rows are identity rows ($`\phi`$ undefined, like a region with no charged
species). The current-continuity constraint between ion and carrier comes from their balance rows.

## Metal regions

A metal node's only unknown is the carrier's $`\eta`$, its Fermi level. Its $`\phi`$ slot is free, and
it carries the carrier flux $`J`$ through the segment to the node's right instead. Each metal
segment then has two rows:

```math
\begin{aligned}
&\eta_R - \eta_L + J/g = 0 && \quad\text{(Ohm's law, } g = \sigma RT/(z^2F^2h)\text{)} \\
&\dots + J\ (\text{out of } L),\ -J\ (\text{into } R) && \quad\text{in the carrier balances}
\end{aligned}
```

This mixed form matters. A floating metal, held only by weak conductances $`G`$ such as its
electrode reactions, has its overall level set by $`G`$ alone, while every entry of an $`\eta`$-only
Jacobian is of order $`g`$. Eliminating it then computes the last pivot as $`g - g^2/(g + G) \approx G`$
with an absolute error of order $`\varepsilon \cdot g`$: digits are lost in proportion to $`g/G`$, and
beyond $`g/G \approx`$ 1e15 the pivot is noise or zero. ($`G`$ is already lost when the diagonal
$`g + G`$ is stored.) In mixed form the matrix holds $`1/g`$ instead, every coefficient is O(1), and
the limit $`\sigma \to \infty`$ is simply the constraint $`\eta_R = \eta_L`$. A
Grassmann–Taksar–Heyman-style elimination, which carries each row's leakage separately so that
pivots are built as sums, would also keep $`\eta`$ alone exact, but it needs to know which rows form
a conductance network.

A metal region is a single cell. Nothing is stored in its bulk, so $`\eta`$ is linear across it in
transients too, and one segment is exact. That also keeps $`g = \sigma RT/(z^2F^2L)`$ as small as the
region allows.

A metal's bulk holds no charge. Its surface charge at a capacitive face is the face's
displacement, booked as a sheet of excess carriers in the edge node's half-box. That gives the
edge node a storage term in $`D_f`$ (the neighbouring block), so transients, conservation and
impedance all see the charging current. A `pinned` law isn't offered at a metal face.
With nothing on the metal side depending on $`D_f`$, the steady system's flux block would be
singular to left-to-right elimination, and the charging current would need the charge read two
blocks away.

Electrode reactions at a conductor's face take its carrier at its edge node, like any face
reaction. Whether a stretch is fed is decided by its conserved combinations: weightings $`w`$ of
the stretches' amounts that no reaction changes ($`w \cdot \nu = 0`$ for every face and bulk
reaction) and that nothing outside feeds ($`w = 0`$ on stretches reached by a contact or a port),
the null space of that stoichiometry. A stretch in none of them is fed. So Ag⁺ between silver
electrodes is fed (Ag⁺ + e⁻ ⇌ Ag(s), the electrons fed by the contacts), and the steady equations
are solved directly; Fe³⁺ and Fe²⁺ between platinum electrodes aren't, since Fe³⁺ + e⁻ ⇌ Fe²⁺
conserves the iron whatever the electrons do, so their total is kept by huge steps (below). An
electrode surface's species are columns too, holding $`\Gamma \sum v\,a\,\theta`$, so species fed only
through one (A⁺ + e⁻ = S, S + e⁻ = B⁻) conserve their total with what the surface holds. A
floating conductor starts uncharged, with its carrier's level in equilibrium with the first
reaction on its left face that takes it.

## Internal ports

A port adds a source per volume to the balance rows of the nodes in its window, after every
other term at those nodes and before the contacts. A held (`'equilibrium'`) level replaces the
balance row with a Dirichlet row, after every port's other terms (another port's electrode can
react in the same window). The port's flux is then that row's residual, read just
before replacement, exactly as at a contact. Conductance and exchange links are linear in
$`(\bar\mu_{\mathrm{out}} - \bar\mu)`$. Everything stays on the node's own block. A contact's flux
readout at an end node already includes any port source there, so contact and port fluxes always
balance. A stretch reached by a port counts as fed, and its conservation intake includes the
port's flux. On a metal, a port spans both nodes of its single cell, with $`G`$ per area spread as
$`G/L`$ per volume, so each node gets half.

## Bulk reactions

$`r = k_f \prod c_R^\nu \cdot (-\mathrm{expm1}(-a))`$, with $`a = A/RT`$ computed from the
compensated $`\eta`$ and summed compensated too (src/sum.js: each $`\eta`$ carries its
$`\mu^\circ/RT`$, which can be tens while a fast reaction's $`a`$ is its rate over $`k_f`$, so a plain
sum's rounding would set that rate by the order the equation is written in). That's mass action
with the reverse rate implied by the standard potentials (for ideal statistics; under others, by
the activities too): exactly zero at $`A = 0`$, and free of cancellation near equilibrium. Sources enter each balance as
$`\nu \cdot r`$, with one $`r`$ per reaction per node, so every moiety (a combination that no reaction
changes) telescopes exactly.

## Assembly

Each region is assembled by the kernel for its kind, over all its nodes and segments at once:
- **conductor:** its carrier's balance, and Ohm's law in mixed form (below);
- **dilute** (ideal statistics, the fast path): storage, space charge and Scharfetter–Gummel
  fluxes, written straight into the blocks by local index; a dielectric is the case with no
  species;
- **concentrated** (any statistics): the same through $`K = \partial c/\partial\zeta`$ and the
  excess potential.

Faces, ports and contacts follow. Every kernel writes only the unknowns its region has.

## Linear algebra

Block Thomas with partial pivoting *within* each diagonal block (zero diagonal entries are
fine) but not *between* blocks. Rows are equilibrated (each divided by its largest Jacobian
entry) before factorisation. Storage is flat `Float64Array`s, and factor and solve allocate
nothing. For 300 nodes × 7 unknowns, one factor and solve takes ~0.4 ms in Node 22.

Block sizes differ from node to node: each block holds only the unknowns that exist there. A
node has $`M = 1 + n`$ slots ($`\hat\phi`$ and each species' $`\eta`$), but these aren't unknowns:
- a species absent from its material;
- $`\phi`$ where it's undefined;
- a conductor node's other species, and the flux slot of its last node;
- a blocked interface flux, or the displacement of a `'neutral'` face;
- a floating terminal's spare slots.

The state vector keeps every slot (one that isn't an unknown keeps its value), while the
residual, the update and the Jacobian are compact: assembly writes each entry straight into
blocks of $`m_b \times m_b`$, $`m_b \times m_{b-1}`$ and $`m_b \times m_{b+1}`$, through each slot's row
within its block, and drops terms in slots that aren't unknowns. Elimination costs $`\sum m_b^3`$
instead of $`n \cdot M^3`$, which pays wherever species are confined to some regions: for n-Si
against KCl, three unknowns of five at every node, it's a fifth of the work. A finite-difference
test checks the compact Jacobian column by column on devices that cover every assembly path.

### Exact J·v

The assembled matrix loses what a flux's two entries share. A Scharfetter–Gummel flux depends on
$`\eta`$ at its two ends through $`G`$ and $`-G(1 + E)`$, with $`E = \mathrm{expm1}(\Delta\eta)`$;
for a nearly uniform $`v`$ they cancel, and $`J \cdot v`$ keeps only round-off of $`G|v|`$, which in
an inversion layer's 0.1 nm cells ($`G`$ ~ 1e11) dwarfs the flux. Where a solve needs
$`J \cdot v`$ itself (GMRES, in the impedance and in Newton's refined solves), the kernels' terms
are kept aside instead, each evaluated on differences first:

```math
\delta N = a\,(\delta\eta_L - z\,\delta\hat\phi_L) + b\,(\delta\eta_R - \delta\eta_L) + d\,(\delta\hat\phi_R - \delta\hat\phi_L),
```

with $`a = -GE`$ (through $`c_L`$), $`b = -G(1 + E)`$ and $`d`$ the drift's. A node's storage and space
charge depend on $`\delta\eta_i - z_i\,\delta\hat\phi`$ alone, the displacement on
$`\delta\hat\phi_R - \delta\hat\phi_L`$. Non-ideal statistics couple the species ($`c_i`$
depends on every $`\zeta_j`$), so there a node's storage of $`i`$ has a term in each
$`\delta\eta_j - z_j\,\delta\hat\phi`$, through $`K_{ij}`$, and a flux has side terms in those at
either end (through $`c_L`$ and the excess potentials in its drift); each is in the same
differences. (Until 1.1.1 they were assembled directly, and a Fermi–Dirac MOS capacitor in
inversion, barely degenerate, came out with a negative resistance.) Everything else (faces,
contacts, ports, reactions, metal regions) is assembled into a matrix of its own. Rows that a contact or a
steady solve replaces drop the kept terms; the transformed rows of strictly neutral nodes combine
them as they combine the matrix's. A region's uniform shift ($`z_i s`$ on each $`\eta_i`$, $`s`$ on
$`\hat\phi`$) then gives exactly zero inside it, as it must. It replaced a central difference of
the residual, whose truncation (~1e-9 of $`|J||v|`$) swamped the answer for such a shift, and
which cost four assemblies per product.

## Newton

- The update of the device's potentials ($`\hat\phi`$, $`\eta`$) is limited to 10 thermal units per
  iteration by uniform scaling: one factor for the whole update, concentrations' $`\eta`$ with
  their $`\hat\phi`$, gates, coverages and floating terminal voltages alike, so the damped update
  keeps Newton's direction. Clipping each unknown at its own limit would not: where it bit,
  $`\eta - z\hat\phi`$ (a concentration) would move by up to a factor $`e^{10}`$ that Newton never
  asked for. Either way damping shapes only the path, since convergence needs a full, undamped
  update. A floating terminal voltage's update doesn't count toward the limit, though: it enters
  only linearly (conductance links, held levels, a capacitive face), so a large swing in it is
  safe. When it did count, a port driven by
  a current pulse, its voltage collapsing by hundreds of volts as the current switched off,
  dragged every unknown along 10 thermal units at a time (and a swing past 1e4 tripped the
  divergence check): the strong-injection Haynes–Shockley benchmark took 55% more
  factorisations.
- Converged when a full, undamped update is below 1e-10 (thermal units). Quadratic
  convergence makes the remaining residual negligible.
- Or converged as far as round-off allows: updates already below 1e-6 thermal units (~26 nV)
  that have stopped shrinking for two iterations. A badly conditioned system's round-off floor
  can sit above 1e-10: a strictly neutral material on a short step, where $`\phi`$ is fixed only
  through fluxes that the storage term dwarfs (a condition number of about $`h^2/(D \cdot dt)`$,
  much reduced by the change of variables below), converges quadratically to ~1e-9 and then
  rattles there. Short steps come right after every waveform breakpoint, so without this a
  cyclic voltammogram in a neutral electrolyte stalled at its turns.
- **Refined solves, where the factorisation loses a mode.** The assembled $`J`$ holds a flux's
  dependence on $`\eta`$ at its two ends as two entries; where they're huge, eliminating them loses
  what they share to round-off. In a MOS capacitor's inversion layer the electrons' cells, 0.1 nm
  wide, are coupled about $`h^2/(D\,dt)`$ ~ 1e-18 times more tightly than they store charge over a
  second, so the layer's overall level, set by its storage and the trickle of minority electrons
  from the bulk, is lost, and Newton's update there is noise. When Newton stalls short of
  convergence (updates below 1e-4 that stopped shrinking quadratically), or its undamped updates
  grow twice running (a bipolar stack's floating base, whose holes are held ~1e14 more weakly
  than they move within it, kept Newton wandering a thermal unit at a time), the solve is refined:
  GMRES on $`J\delta = r`$, the factorised system as the preconditioner and $`J \cdot v`$ exact, each
  flux on its $`\eta`$ difference (see [exact J·v](#exact-jv)), as the impedance does. A lost mode
  takes GMRES a couple of iterations. The refined update is kept where GMRES converged and it
  moves no level by a thermal unit or more; otherwise refining stops for the rest of the solve
  (on a device marked as below, for two iterations, three times at most).
  A MOS capacitor's gate step now reaches the low-frequency charge in ~30 steps (it took 80,000,
  and ended 1.5% off). Once refined, a solve stays refined: a GaAs junction without
  recombination, whose minority carriers reach it only from the contacts, passes ~1.5e-7 A/m²,
  which plain solves past the first refinement left to round-off (cold and warm solves 1e-3
  apart), and refined ones give to 1e-14. (When $`J \cdot v`$ was a central difference of the
  residual, its noise made refining past the first lost mode chase round-off, so it was kept
  only where its correction dwarfed the plain update.)
- Clear divergence (device updates beyond 1e4 after the first iteration, or ten times the
  first after six) bails out early, so the caller can take a smaller step. The first update is
  exempt: light flooding a population that starts at ~1e3 per m³ predicts, linearised in
  $`\eta`$, a change of 1e10 thermal units, which damping covers in a few iterations; bailing
  out there had a lit phototransistor's pseudo-transient fail at every step above 1e-21 s.
- A pivot that cancels to exactly zero in the block factorisation is perturbed to 1e-15 of its
  block's largest entry (static pivoting) rather than failing the solve. GaAs minority carriers,
  ~1 per m³ beside a face, are held through conductances 1e-16 of the face flux's coefficient in
  their row, and the elimination cancels them exactly: such devices now solve, even at
  equilibrium. Newton's updates stay meaningful (the factorisation only amplifies the residual,
  so a small update still means a small residual), and its refined solves correct the rest. So
  is a pivot that's round-off alone without being exactly zero, below 1e-18 of the magnitudes it
  was formed from (the running bound below, carried only for a block whose pivots look small):
  otherwise its value, whatever the round-off happened to leave, scales all that follows. Strictly
  neutral water whose level only the fast couple at its far face held had its last node's pivot
  at 7e-32 with the species listed one way and 3e-16 the other; at 7e-32 the face's block was
  scaled by 1e31, lost its own pivot outright, and the solve failed in that listing alone. (At
  1e-15 a pivot can still hold a digit Newton needs: a port's steady solve then wandered.)
- Elimination from the left can't survive a mode that only the blocks after it hold: a closed,
  strictly neutral compartment at the left end, its $`\phi`$ held by nothing but the face beyond
  it (the face's unknowns are fluxes, so the blocks up to it leave its level free). A whole pivot
  column then cancels to round-off (2.5e-33 of the 0.78 it was formed from), whichever row the
  pivot is taken from, and every block after it inherits the noise (the next one's entries reach
  4e32); the same device written the other way round factorises with pivot ratios of 1e-3. So
  where the factorisation from the left loses a column like that (every candidate below 1e-15
  of what it was formed from: a level lost to plain round-off sits at 1e-17 to 6e-15, not at the
  1e-18 that perturbs a pivot, and a mirrored membrane cell's solves were quiet at a backward
  error of 0.24 below that; Neon's review. Not above it: at 1e-14 a floating MOS gate's inversion
  layer counted as lost, and the factorisation from the right, kept, let it drift), the system is factorised from
  the right too (its blocks reversed), and that one kept where it loses nothing (no column, no
  perturbed pivot, every pivot ratio at least 1e-12): a device and its mirror image are then
  factorised the same way round. (Two reacting solutions with their bath on the right were
  refused cold, the bath on the left solved; round 9's mirror property.) A pivot that's small but
  formed from small entries, a population held weakly (a floating base, an inversion layer
  reached only by minority diffusion), leaves the left one standing, with the perturbed pivots
  and refined solves above: kept by pivot ratio alone, the right one let a floating MOS gate
  drift 9e-8 V from rest over 1e7 s. A device held only in its middle, closed at both ends, would
  need the two eliminations to meet there (a twisted factorisation), which isn't done.
- When a steady solve fails, the solution's warnings say how nearly singular the system was,
  and where. A running error bound through the factorisation compares each pivot with the
  magnitudes it was formed from, $`\log_{10}(\sum|\mathrm{terms}| / |\mathrm{pivot}|)`$: the digits
  lost. A part of the device held only weakly, such as a floating region coupled through tiny
  conductances, loses about $`\log_{10}(g/G)`$ and fails near 15. It's not reported for solves that
  converge, since digits can be lost harmlessly too (a saturated species whose $`\eta`$ nothing
  depends on). A converged steady solution whose terminal currents don't add up is reported,
  though: charge is kept, so a steady state's currents must sum to zero. It's reported where the
  sum is over 1e-15 A/m² of the contacts' area, 1e-6 of the largest current, and the gap between
  what each floating terminal passes and what its fluxes carry (but where the circuit's own reading,
  $`(V_{\mathrm{src}} - V)/R`$, carries more round-off than that gap, a few $`\epsilon`$ of $`V`$ over
  $`R`$, the fluxes' reading is reported and no gap kept: behind 1e-10 Ω·m² at −0.2 V that's
  4e-7 A/m², where a floating base passed 1.8e-13 and read 0), plus 1e-12 of the currents the
  species carry through the terminals. (Those can cancel: a cation-exchange membrane between 500
  and 10 mM KCl at no current passes ±93 A/m² of K⁺ and Cl⁻, and its held end reads 5e-13 A/m²,
  up to 5e-15 of them on grids of 40 to 1000 nodes. The misses below are 0.07 to 1 of them.) A
  floating terminal's current is
  its circuit's, exactly (a current source, or a resistance's $`(V_{\mathrm{src}} - V)/R`$); the rest
  of the device carries it only to Newton's tolerance or to its fluxes' round-off, so the sum is
  known only to that gap. Floating bases solved at the wrong level missed by 3% to 15% of their
  current with no terminal floating; 148 of the law sweep's devices at rest, all agreeing with
  their transients, missed by 1e-15 to 1e-13 A/m², each under a hundredth of its gap. (Until
  4 Nov the gap was guessed from the shape instead: those devices read their whole sum on one
  terminal, every other at ~0, so a sum over half the largest current was passed as round-off.
  Wrong states read that way too: behind a contact passing holes only, a floating base solved
  from cold at the wrong level put −1e-20 A/m² on one terminal and 4e-15 on the other, seven
  solves over two stacks, each confirmed by a transient to 1e18 s. A wrong level needs a weakly
  held region, though, so the shape still passes where the solver finds no island: a battery
  electrode at rest in [statistics.md](statistics.md) read its electrons' 1.2e-13 A/m² beside
  Li⁺'s 0. That one was Newton's tolerance, not round-off: its electrons conduct ~1e13 times what
  flows, so a level known to 1e-11 thermal units reads as a current. A steady convergence whose
  currents miss Kirchhoff now takes one more update (src/steady.js, `_polish`, in solveSteady's contract), and it reads
  3e-27; an insertion host at rest beside a bath, at a cross-section of 42 m², read 0.31 A into
  its electron contact before that, and 1e-26 A/m² after. Scales from the fluxes at each
  terminal don't separate them either. With $`\epsilon`$ times the charged species' fluxes at each
  contact, the sweep's readings at rest reach 1e16 of it and the four-layer stack's misses
  (ROADMAP) 3e14. With $`\epsilon`$ times what the end segment could carry, $`\sum_i |z_i| F D_i c_i / h`$,
  the sweep's reach 3e-6 of it and those misses only 2e-12 to 8e-7: the fluxes are computed in
  compensated forms, far more precise than that bound.)
- The last iteration usually only confirms convergence (updates go like 1e-2, 1e-9, 1e-15). A
  time step stops one iteration early where the convergence rate says the next update would be
  under the tolerance: with $`\theta`$ the last update over the one before (under 0.1, the update
  under 1e-6), $`\theta/(1-\theta)`$ of the update (Hairer and Wanner's estimate of the error
  left) under 1e-10. That saves a third of a typical step's work. Steady solves don't, since
  their acceptance is checked against the residual anyway.
- **A mode the plain solves never see, in time steps.** Neither a plain update nor the residual
  shows a lost mode. Newton accepted a MOS capacitor's gate step at updates of 1e-10 while the
  inversion layer's level sat 2.4e-4 thermal units off, the residual 7e-15 there and at the
  solution alike, and the gate's charge ended 3.4e-5 off the steady one (a cold review of
  `src/newton.js` found it: a tight re-solve from each accepted state was the instrument). So a
  refinement that corrects a time step's nearly converged plain update (under 1e-4) by more than
  its own size and 1e-6, by a correction the next update keeps, marks the device: from then on
  its time steps are refined throughout, converge only on a refined update, and don't stop
  early on the rate. The gate step then ends 4e-10 off, in fewer factorisations (121 against
  222; 2 steps rejected, not 5). A correction the next update undoes is $`J \cdot v`$'s own
  round-off in a row of huge entries (one ulp's worth, $`2^{-13}`$ or $`2^{-19}`$ exactly, on
  healthy devices), and marks nothing. A lost mode can also never stall Newton at all: a floating
  gate at rest in inversion converged quadratically at every step while the extrapolated guess's
  error in the layer's level grew, 8.5e-5 V by 1e5 s, and by 1e7 s took 63,000 steps. So a time
  step's 1st, 2nd, 4th, 8th… and every 32nd convergence on a device not yet marked is probed
  with one refined update at the accepted state; one over 1e-8 thermal units (about a dozen over
  the suite, which the next update undid on healthy devices) sends Newton on, refining, and the
  next update decides as above. The gate then stays within 1e-14 V, in 7 steps to 1e7 s. The
  probes and the refining cost the suite 2.5% more assemblies and 1.3% more factorisations;
  strictly neutral transients, marked, came out up to 1.7e-5 off and now 1.9e-6.
- Tried and rejected for large jumps (the retry at 3 thermal units per iteration takes 30–50
  iterations for a 1.4 V jump on a pn diode): per-component logarithmic damping, as in
  SPICE junction limiting, and an adaptive limit that grows while updates shrink. Both
  diverged more often and cost more overall.

## Time stepping

- **Backward Euler** is the default for `step(dt)`. It recursively halves the interval wherever
  Newton fails, always landing exactly on $`t + dt`$. Minority carriers that must rise by many
  orders of magnitude after a bias step are the typical cause.
- **Contact displacement** at the start of a step is carried over from the end of the previous
  one, including across `set()`, so a step change in a gate voltage shows up as displacement
  current.
- **BDF2** (`method: 'bdf2'`) is the variable-step second-order backward difference formula.
  With $`\omega = dt/dt_{\mathrm{prev}}`$, its storage term is
  $`[a_0 c - (1+\omega) c_n + \omega^2/(1+\omega)\, c_{n-1}]/dt`$, where $`a_0 = (1+2\omega)/(1+\omega)`$.
  - It's written in backward-Euler form, $`(c - c^*)/(dt/a_0)`$ with the history reference
    $`c^* = [(1+\omega) c_n - \omega^2/(1+\omega)\, c_{n-1}]/a_0`$. So assembly is shared, and the
    displacement histories (for terminal currents) take the same combination.
  - Conservation still telescopes. Closed amounts stay exact, since $`c^*`$ has the same amount
    as $`c_n`$ when $`c_n`$ and $`c_{n-1}`$ did. Open stretches add the history term
    $`\sum v (c^* - c_n)`$ to their intake.
  - A step ratio above 2 falls back to backward Euler for that step, to stay safely within
    variable-step BDF2's zero-stability limit ($`1 + \sqrt{2}`$).
- **Adaptive stepping** (`advance`):
  - The local error of each step is estimated against an explicit predictor through the
    previous states: quadratic after a BDF2 step, scaled by $`C_c/(C_c + C_p)`$, with
    $`C_c = h^3(1+\omega)^2/(\omega(1+2\omega))`$ and $`C_p = h(h+h_1)(h+h_1+h_2)`$; linear after
    backward Euler, scaled by $`h/(2h + h_1)`$. The first step, with no history, is checked by step
    doubling. The error is the largest over every potential that carries state, in thermal units:
    $`\hat\phi`$, each $`\eta`$, a surface's coverages, the gates, and the floating terminals'
    voltages (an RC charging behind a resistance, against a contact that holds $`\phi`$, moves
    nothing else).
  - A first step whose error doesn't shrink with it is taken anyway. A jump in a level held at a
    boundary (a bath's, after a voltage step) starts a profile self-similar in $`x/\sqrt{t}`$, so a
    first step of any length errs alike (0.11 thermal units over ten decades of step, in a
    0.6 M electrolyte with resolved double layers), down to the grid's own diffusion time,
    where Newton runs out of digits. Three tries in a row, each within a factor 2 of the last,
    mark the error as the jump's; backward Euler damps it as it should, and the steps grow
    from there. Transients that start with a jump take 5–30% fewer factorisations for it.
  - The state a first step starts from needn't satisfy the algebraic equations ($`\hat\phi`$ in a
    strictly neutral material, an interface's unknowns), after a start or a jump; they jump in
    the first instant. So the history starts from the first step's half step, not from there,
    and the second step is backward Euler: a predictor through the starting state saw the jump
    as error that shrank only as fast as the step, and a junction from a sharp boundary at a
    tight tolerance stepped down into round-off.
  - The error is measured in thermal units over every state potential ($`\hat\phi`$ where defined,
    each present $`\eta`$, an electrode surface's coverages as their $`\eta`$; a floating terminal's
    voltage follows from these). That includes species far below their
    largest concentration, such as minority carriers ahead of a diffusion front. Weighting
    them down (a mixed relative/absolute tolerance,
    $`\delta\eta \cdot c/(c + 10^{-10} c_{\mathrm{max}})`$) took a third fewer steps on a pn turn-on,
    but the tail's errors are swept into the front, and at matched accuracy of the terminal
    current it cost 50% more.
  - A step is rejected above `tol`. The next step size is
    $`h \cdot \min(2, \max(0.2, 0.9\, (\mathtt{tol}/\mathrm{err})^{1/(p+1)}))`$. Where the step
    this asks for can't move the clock (below the time's resolution), the run stops, converged
    false, and says so. That is what a `tol` below the estimate's own floor comes to: on steps far
    shorter than a device's dielectric relaxation time, with $`\varepsilon > 0`$, storage outweighs
    displacement by ~1e19 in the mode that shifts $`\hat\phi`$ with every $`\eta_i`$ by $`z_i \hat\phi`$, and
    the linear solve splits the two to only ~1e-7 (two routes to one state differ by 1–3e-7
    below steps of 1e-12 s, whatever the cross-section; at $`\varepsilon = 0`$, whose charge rows
    remove that mode, by 3e-14). So `tol` below about 2e-7 is out of reach just after a jump in
    such a device (Fable round 4's measurements); the default 1e-3 and the 1e-5 suggested for
    fitted tails are far above it.
  - Newton failure quarters the step. (Strictly neutral materials had tried longer first steps
    instead, shorter ones being worse conditioned there; with their ends and starts fixed, no
    case needs it.)
  - A target within round-off of the present time (1e-10 relative), such as an animation
    frame's that lands a hair past a breakpoint just reached, is snapped to rather than
    stepped to: a step of 1e-13 s can't be resolved.
  - Newton starts each step from its unknowns extrapolated through the last three states, which
    saves about a third of the iterations. Only its unknowns: the slots it never solves for
    include a gauge, an insertion host's $`\hat\phi`$, which extrapolated through steps that grow
    wandered off geometrically (to 1e11 thermal units by 1e5 s), until the levels measured from
    it lost their digits and every step failed.
  - The wall-clock budget is checked between steps.
- **What the error control covers** (1.x's `tol` and 2.0's `rtol` alike): it is local. Each step's
  error is held to a tolerance, and that bounds the returned state's error only where the trajectory
  forgets its errors, a flow that contracts, so an error made early decays, or at worst stays, while
  later ones join it: a decay, a relaxation to rest, a response that follows its drive. 2.0's promise
  (`advance()`'s head: each quantity within about rtol at the time a call returns) is measured on fifteen
  such devices. Each step is held to κ·rtol, κ = √rtol, which keeps the end's error proportional to
  rtol where errors accumulate, and the returned state is judged by its carried error: over twice its
  scale the call reruns tighter, over three times after that it is said (`advance.state-error`). Where
  the flow doesn't contract, the errors add up or grow, and no step's check sees it; the carried error
  sees some of it:
  - On a limit cycle, an oscillation that sustains itself with no drive to lock its phase, the phase
    error grows linearly with time. The Brusselator's cycle at $`b = 3`$ runs fast by 8.1e-5 of $`t`$ at
    rtol 1e-3 and 7.3e-6 at 1e-4, in proportion to rtol (step doubling 7.1e-5); its period is right to
    rtol, its state at a given time drifts past the promise within some tens of periods (32× rtol off
    at 100 s, fourteen periods, under the estimate before the Milne review's fixes, whose drift was
    2.3e-4). The state's carried error reads it: one call to 100 s ends 8.2× its scale, and its rerun
    at a tighter rtol brings it to 1.6×, the phase 5× nearer; a chain of calls that carries it past 3×
    is said (`advance.state-error`).
  - A growing mode started near its unstable steady state can be stepped over. Near the state the
    departure's error falls under the tolerance, the steps grow past the mode's period, and an implicit
    step that long damps a growing mode as it damps a decaying one (BDF2 damps an oscillation at
    $`\omega`$ by about $`\omega^4 h^3/4`$ a second). The Brusselator past its Hopf ($`b = 2.1`$, a mode
    growing at 0.05 s⁻¹ with period 6.3 s), started 1e-4 off its steady state, came back there to 2e-11,
    the longest step 165 s, where the truth is a cycle from −28% to +45%. 2.0's `advance()` warns
    (`advance.unstable-rest`, with the mode's growth rate and period from `stability()`) where its steps
    followed an oscillation into the steady state it ends at; a start at the steady state itself, or a
    growing mode with no oscillation to follow, it doesn't see.

  What a caller can do: a tighter rtol (the phase error goes as rtol); a step limit under the period,
  since a growth $`\sigma`$ survives BDF2's damping only where $`\omega h < (4\sigma/\omega)^{1/3}`$, a step
  under $`P/18`$ for a growth of 1% of $`\omega`$ and $`P/10`$ for 6%; step doubling (`errorEstimate:
  'halves'`), a little stricter; and `stability()` on a rest state the call ends at.

## Small-signal impedance

About a steady state, a small sinusoidal excitation at one terminal gives, to first order,

```math
\begin{aligned}
&(J + i\omega M)\, \delta x + \sum_k B_k\, \delta V_k = -B_T\, \delta V_T && \quad\text{(the grid's rows)} \\
&(C_k + i\omega C'_k)\, \delta x + (\partial I_k/\partial V_k + i\omega\dots)\, \delta V_k = \delta I_T\, \delta_{kT} && \quad\text{(each floating terminal's circuit row)}
\end{aligned}
```

- **$`J`$** is the steady Jacobian, **$`M`$** the Jacobian of the time-derivative terms (storage
  $`v \cdot K`$, displacement), and likewise $`C`$ and $`C'`$ for the terminal currents. The
  time-derivative parts are read off two assemblies, $`J(dt) = J + M/dt`$, with a tiny $`dt`$ so that
  the subtraction loses nothing.
- **At the measured terminal $`T`$,** its voltage is perturbed ($`\delta V_T = 1`$) and
  $`\delta I_T`$ read, held or driven by a current alike: $`Z = \delta V_T/\delta I_T`$ is its input
  impedance either way, with $`I`$ into the device. (Solving a driven one's $`\delta V_T`$ for a unit
  current instead read its current through its own circuit row, at the contact alone: a reverse
  diode's 4.3% off $`dV/dI`$.) The other terminals keep their drives: held ones at AC ground,
  driven ones open. A floating one's circuit row reads its current where that reading's error is
  least: at its contact, or at any cut between it and a port's window, the same current (through a
  metal it's the round-off of $`G\,\Delta\eta`$); and where every terminal but $`T`$ floats, the
  response to $`T`$ with them held (nearly every level shifted alike, its current a difference of
  large terms) is read through the identity that shifting every terminal alike passes nothing.

Each frequency costs one complex block-Thomas factorisation (rows scaled by their largest
entry), plus one back-substitution per floating terminal for the bordering. Conserved (blocked)
species make $`J`$ singular, but $`J + i\omega M`$ isn't for $`\omega > 0`$: at low frequency a blocking
device looks like a capacitor, as it should.

The factorised system is used as a preconditioner, not trusted alone: each solve runs GMRES with
an exact $`J \cdot v`$ (see [exact J·v](#exact-jv)). The assembled $`J`$ holds a flux's dependence
on $`\eta_L`$ and $`\eta_R`$ as two entries; in an inversion layer both are huge (~1e11), and for a
nearly uniform $`\delta\eta`$ they cancel to round-off of order 1e-5. That round-off had given a
MOS capacitor's inversion layer, fed by minority diffusion from a bulk with ~1e3 electrons per cm³
(a time constant of minutes), an exchange path that followed the gate at 1 Hz. Where the plain
solve is already accurate, one application of the operator confirms it. GMRES judges convergence only by the true residual,
recomputed at each restart: its own running estimate can drift far from it where the
preconditioner is nearly singular (an inversion layer's exchange, lost in the assembled
$`J`$, at a frequency of µHz), and had declared solves converged that weren't. It keeps its
best iterate, never worse than the factorised solve.

The current is read where its error is smallest. At a contact it is a sum of terms that can
be far larger than itself: across a junction without recombination, between heavily doped
sides, what passes is minority carriers of ~1e8 per m³, while the contact's terms are its
majority conductances times a $`\delta\eta`$ cancelling its neighbours' to 1e-17, and their
round-off reads as a constant conductance of order 1 S/m², a silicon p⁺n⁺ junction's capacitance
9× off at 100 Hz. Between the two contacts of a device without ports, the total current
(conduction plus displacement, $`i\omega\,\delta D`$) is the same through every cut, so it is also
read across each segment of a region (with any statistics), linearised as its flux is, and
the reading with the least estimated error is taken: in that junction, the depletion region's;
in a MOS capacitor, the oxide's displacement. A reading's error is its terms' round-off, and the
solves' error in $`\delta x`$ (their residual, relative to its largest entry) through its
coefficients: a contact's reading is a flux too (a held contact's balance row is replaced by its
level, so nothing solved pins it), and in a neutral bulk the current crosses a huge conductance
on a tiny gradient.

Where even the best reading's estimated error exceeds 1% of the current, the response is split
in two: a uniform shift of each region (every $`\eta_i`$ by $`z_i s_r`$ and $`\hat\phi`$ by $`s_r`$, with
$`s_r`$ fitted to the solve so far), which changes no flux and no concentration, so its $`J \cdot e`$ is
exactly zero inside each region and is taken at the faces and ends;
and the rest, small, solved for to GMRES's floor with its error now relative to itself, and read
separately. An electrolyte at its open circuit needs it: the response to its terminal is nearly
such a shift, and its current is the slope of levels uniform to 1e-14 of the response, more than
a double holds. A redox electrode's DC conductance had come out 2–40% low; now it matches the
steady dI/dV to six digits. (Not with ports, whose exchange sees the shift.) The real part of a nearly ideal capacitor, 1e-7 of $`|Z|`$, is still
only resolved to ~1e-4 of $`|Z|`$.

## Steady state

A steady state is where a transient from the present state ends. `solve()` finds it without
stepping there, as the solution of the steady equations ($`dt = \infty`$, no storage term): slow
physics can take seconds or hours, far beyond any $`L^2/D`$ estimate (exponentially scarce
minority carriers slowly filling an inversion layer behind a Schottky contact), and stepping
would never finish. Three things make that more than one Newton solve: without the storage term,
the steady equations say nothing of what the transient conserved; some levels are held so weakly
that a factorisation loses them; and Newton needs a start near enough. `solve()` does not advance
the clock. Nor does it ask whether the steady state is stable: an axon held at a current that
makes it fire over and over has a resting point all the same, which `solve()` returns, and only
a transient leaves it.

Reactions far from equilibrium can have more than one steady state, and Newton finds whichever
its path leads to, unstable ones included. Two couples on electrode ports (round 11's fuzzer)
had a state near the fast couple's equilibrium and one with its reactant at 1e-18 mol/m³; the
second passed every check, and two listings of three solved to it, yet a 10 mV kick took it to
the first within 2e5 s (where a long `advance()` from the start goes too). A transient from the
unstable state doesn't show this either: its steps soon outgrow the growth time (~3000 s here),
and an implicit step that long damps a growing mode as it damps a decaying one, so it sits there
to 1e12 s (what local error control covers, under Time stepping). To test a steady state, kick it
(a drive moved for a moment and put back) and advance with `dtMax` held below the times you care
about, a tenth of each interval as it grows: a stable state comes back. 2.0's `stability()` answers
directly, and its `advance()` warns where a transient that followed an oscillation ends at an unstable
state. (At equilibrium, nothing flowing, a state minimises a convex
free energy and is stable.)

### The steady system

Every row of a steady solve that differs from a time step's is a sum of balance rows, or (a
reaction's affinity) a condition equivalent to one. It's written out in its telescoped form,
never added up from the rows themselves, so what the sum leaves is exact, however small beside
the terms that cancel:

- **A conserved amount.** A combination of stretches (weights $`w`$) that no reaction changes and
  nothing outside feeds has balance rows that sum to zero identically in a steady state: the
  fluxes cancel across its stretches, and the reactions by $`w \cdot \nu = 0`$. One of those rows
  is redundant, and the combination's amount, $`\sum_k w_k \sum v c_k`$, stands in for it. That's
  what a time step's own sum, $`w \cdot (S - S_0)/dt = 0`$, says at any $`dt`$.

  The combinations are the null space of the stoichiometry (a row per reaction, over the
  stretches it touches) together with what the terminals feed, worked out once and again after a
  change of drive. A terminal held at a voltage (or behind a resistance, which holds it at steady
  state) feeds each stretch it links freely. One driven by a current feeds its charged species
  only as that current allows, in proportion to their charges. So:
  - a **spectator** (a species blocked all round) keeps its amount;
  - so does each **moiety**: the total iron of Fe³⁺, Fe²⁺ and FeCl²⁺ in a closed cell with a
    complexation reaction;
  - so does what a **terminal at no current** alone feeds. A closed battery at open circuit
    has one steady state per state of charge, and a solve that imposed only I = 0 had converged
    to another (4.145 V where its start said 3.958 V). A terminal that passes current only by
    charging a capacitance (a gate, a port's capacitance) is the same, its charge in place of an
    amount; and an electrode port's reactions draw on what the electrode holds, its charge
    $`Q/(zF)`$ a column of its own under a current, so a port at no current reducing a closed
    M⁺ (M⁺ + e⁻ = M(s)) keeps M⁺ + Q/F, or with no capacitance, M⁺ alone. Whatever such a
    terminal both passes and stores is kept together, as its current counts both: a capacitive
    port or contact at no current that passes K⁺ keeps $`n_K + Q/F`$ (a contact's Q its
    displacement $`D_\text{in}`$), and two floating electrodes sharing a closed Fe³⁺ keep the iron
    with both their charges, the law in one's circuit row moving with the other's voltage too.
    A charge is kept only in a circuit row, once: the first combination through it takes one,
    and the rest have its multiple taken off (a capacitor passing K⁺ under K⁺ + L⁻ = KL keeps
    $`n_K - n_L + D/F`$ there, and $`n_L + n_{KL}`$ in a balance row).
    At any other current such a terminal only stores what comes in, which has no steady state,
    and the solve says so at once.
  - an **immobile** combination (trap states X⁰ and X⁻ under e⁻ + X⁰ = X⁻, with D = 0) keeps it
    node by node, since nothing carries it anywhere, as do an electrode's surface species
    (adsorbates that only turn into each other keep their total on every site), its row local,
    one per node in its own block, a coverage counted as the sites it fills per volume,
    $`\Gamma a \theta`$, beside the concentrations. Each node's rows are chosen by elimination
    over the slots there, as below. Immobile means D = 0 in one region with no terminal feeding
    it: a species linked across a face is carried between the face's two nodes, and one a
    port links is carried between the port's nodes, kept with the port's charge in its circuit
    row. (The null space is taken with the immobile and
    surface columns first, so that these come out apart from the combinations that move.) A combination of immobile
    stretches with a moving one (the electrons the traps hold, $`e^- - X^0`$, in a closed film) is
    an amount like any other, its immobile parts summed over their nodes;
  - a **floating metal** keeps the charge on its faces, its sheets' displacement.

  A combination that none of these rows can keep (through a stretch immobile in part only, a
  face reaction joining two immobile stretches at a face, a charge with no circuit row left) is
  set aside, and the steady solve then goes by time steps, which keep every amount themselves.

  A closed stretch keeps the amount it was given (its `c0`, or what it held when `set()`
  closed it); a combination behind a terminal at no current keeps what the state holds when the
  solve begins. The amount's row is dense, so it's bordered (see [terminals](#terminals)): the
  factorised matrix gets a pin, an identity row, in place of the balance row, which makes the
  stretch's level a well-conditioned unknown, and the response to a unit pin (one more
  back-substitution) goes in at whatever weight satisfies the amount. Behind a terminal at no
  current, the amount stands in for the terminal's circuit row instead: at no current that row is
  the sum of the combination's balance rows, so it says nothing new. (An electrode's charge, which
  moves with the terminal's voltage, goes only there.) The rows replaced must be independent:
  each combination's weights over them a nonsingular matrix, or one balance is said twice and
  another not at all. Picked one combination at a time, two complexations sharing A
  (A + B = AB, A + C = AC) had −A + B + C in place of B's row, B + AB of AB's and A − B + AC of
  A's, and the solve converged to a state that wasn't steady, depending on the order the species
  were listed in. So they're chosen by elimination.

  Holding an amount through a storage term at a huge $`dt`$ instead is badly conditioned: the
  stretch's level is then held only by $`v \cdot c/dt`$, against internal conductances
  $`D \cdot c/h`$ larger by $`D \cdot dt/(hL)`$, around 1e12 for a micron-scale cell (see
  [metal regions](#metal-regions) for the same cancellation). Newton then needs dozens of
  iterations, or fails. It's left only where a species is still in one region and moves in the
  next: there, backward-Euler steps at a huge $`dt`$ (10⁶ × the slowest diffusion time) keep
  the storage term, growing ×10 (capped) while the state still moves, each spectator's level
  first shifted uniformly to restore its amount exactly (round-off creeps through the vanishing
  storage term), and one last step at the base huge $`dt`$, where pinning is tight. The amounts
  that only those steps keep are checked after each, and a step that moved one fails: where the
  slowest species is very slow (D ~ 1e-22 m²/s), the storage term falls below round-off against a
  fast species' conduction, and a closed Y + Z, Y still in part of its stretch, had converged 1e8
  times too large. The slowest diffusion time counts only materials some region is made of.
- **A flat level.** A species that no reaction or port touches, reached by one contact at most,
  carries no flux in a steady state: every sum of its balance rows from its closed end is the
  flux through one segment, zero. In an ideal region without flow or mixing that's a level flat
  across the segment, so its level is flat throughout: its contact's, or reaching none (a
  spectator), the level its amount fixes. Steady solves (not the impedance, where it carries a
  current) hold it there in place of its balances, rather than find it through its own
  conduction, which can be all but nothing. A level found that way can't be moved: a MOS
  capacitor's inversion electrons reach the back contact only through a bulk with ~1e3 of them
  per cm³, and with that contact moved, each solve failed through ~90 pseudo-transient steps;
  past a closed zinc cell's limiting current, extended space charge at the cathode excludes the
  blocked sulfate to ~1e-25 mol/m³, and the chain of conductances through it had lost the steady
  system 14 digits (steady solves failed from 0.7 V, and took 37,000 iterations at 0.6 V). (A
  level that starts flat stays exactly so either way: carrying nothing, the flux's expm1 form is
  exactly zero, whatever $`\phi`$ does.) A spectator's first node keeps its amount's row, a pin
  whose response is the whole stretch's shift, so the stretch moves as a whole. At a face inside
  the stretch whose link holds the level continuous, the face's flux, which only the replaced edge
  balances set, is pinned to zero too. (Not through flow or mixing, nor a concentrated material's
  cross-diffusion, where zero flux isn't a flat level.) Species that react only among themselves
  are held flat the same way where each reaches the same one contact and nothing else, their
  reactions balanced at its levels: one reservoir drives nothing, so in a steady state they're at
  equilibrium. A MOS capacitor's electrons and the holes they recombine with reach only its back
  contact; moved, slow generation through a bulk of GaAs with ~1e-4 electrons per cm³ couldn't
  carry the inversion layer's level with it (of 500 random MOS capacitors, 38 failed and 5
  converged to a gate charge up to 2× off).
- **A reaction's equilibrium.** A face reaction that alone changes some combination (left out, the
  combination would be conserved: Ag⁺ closed in a cell where Ag⁺ + e⁻ = Ag(s) is its one source, or
  Ag⁺ + AgNO₃ where it also complexes) makes that combination's summed balance its rate, which a
  steady state sets to zero. The rate is a poor row, though: $`k_0`$ times a function of the levels,
  beside the round-off of diffusion's terms in the same balances. An Ag⁺/Ag couple 1e-20 as fast as
  Fe³⁺/Fe²⁺ on the same platinum at open circuit was lost to it, the solve settling where silver
  wasn't (−0.4661 V, against the joint equilibrium's −0.5004 V), and 1e-15 to 1e-18 failed. The
  reaction's affinity, $`a = A_\text{fixed} - \sum \nu \eta = 0`$, says the same at any $`k_0`$
  (each kinetic form vanishes only there), so it stands in for one of the combination's balance
  rows, a pin like an amount's, chosen by the same elimination and ahead of the amounts: the slowest
  reaction first, and a row of one of its own species where one is left, never one picked by where
  the species are listed (the rows had differed with the species reversed, and an electrode's
  equilibrium solved in one listing and failed in the other). A reaction that changes its
  combination only through immobile species needs none: its rate already stands alone in their
  balance at the face's node. The combinations come from the null
  space with that reaction's row left out, any conserved amount added to one being as good (its
  summed balance vanishes too), so that one can be found with a row left to take: silver's e⁻ − Fe³⁺
  beside a closed iron couple whose affinity had Fe³⁺'s row is e⁻ + Fe²⁺ with the iron added. Never
  a metal's carriers' row or a row a terminal feeds, which carry its current (the platinum's
  electrons standing for an iron couple put the electrode at 602 V). And not where a terminal driven
  by a current feeds the combination, since the sum is then the rate plus what that terminal passes;
  a current held at zero passes nothing, so an open-circuit electrode feeding a closed pool of Ag⁺
  is covered (from an iron k₀ of 1e-15 beside it, that settled 78 mV off).

  Where a reaction can't stand on its affinity (a bulk reaction, whose rate summed over the
  region vanishing needn't make it vanish everywhere, or an electrode port's), a steady solve
  that leaves it with one sign of affinity wherever it acts, though nothing else changes what
  it does, can't be a steady state: its rate is merely too small to see. The solution warns of
  it, rather than pass the start's composition off as steady (a slow complexation had kept its
  starting composition, K = 0.1 for 7.5, without a word). Where no reservoir reaches (no
  contact, port, flow, or reaction with a fixed participant), a steady state is equilibrium: its
  dissipation, $`\sum J \cdot (-\nabla \eta) + \sum r a`$, sums to zero there and each term is
  non-negative. So the solution warns of any reaction there out of equilibrium, which catches
  what the one-reaction test can't: a cycle U ⇌ V ⇌ W ⇌ U, whose reactions each change nothing
  the other two don't, and one closed pool off equilibrium beside another at it. Likewise of a
  face's permeability or conductance with its two levels apart in a stretch that nothing makes
  or uses (it passes nothing in a steady state), of contacts' rate links whose summed rates
  don't balance, and of a gate behind a resistance away from its source.
- **An island's balance.** A piece of a stretch between its faces that nothing else feeds (no
  contact, port or reaction) holds its level only through its faces' fluxes, which can be far
  weaker than its own conduction: a face conductance of 1e-15 S/m² against a region conducting
  ~4e2 S/m, or neighbours that conduct 1e20 times less than it. Eliminated, the level was lost to
  round-off below anything Newton could see (the plain solves gave no update along it, so nothing
  stalled), and solves converged to a wrong one silently: currents 2× or 16× off. Summed over the
  piece's nodes, its balance rows are its faces' flux unknowns alone, $`A_R u_R - A_L u_L`$: the
  internal fluxes cancel exactly, by construction rather than in round-off. Across a face that
  holds $`\bar\mu`$ level, $`u`$ is set only by the edge balances, and eliminated it can come out
  of the piece's own, as $`G\,\Delta\eta`$ with its two $`\eta`$ all but equal; so there the
  outside edge node's balance is added too, $`u`$ cancels, and the outside's first segment
  carries the flux. (Seen through one face of two, a level behind neighbours 1e20 times less
  conductive was overshot twofold, and Newton swung it from one contact's level to the other's.)
  The sum replaces the middle node's balance, bordered like an amount. Every balance in the
  piece must still be present. A conserved amount or an affinity can already have taken a row
  there, even when the reaction is several regions away. Summing that piece would drop an
  independent balance and let a level develop a gradient at equilibrium.
  The response to the unit pin is the island's uniform shift, along with the response of
  $`\hat\phi`$ and the other species. Refined solves carry the pinned rows too.

  A piece fed only by its faces' reactions sums the same way, each rate an unknown of its face's
  block entering as $`-A\nu r`$; and so does a metal reached only by floating contacts, its sum
  the rates' against what the contacts pass, $`\sum I/(zF)`$ ($`I_\text{set}`$, or
  $`(V_\text{src} - V)/R`$, whose $`\partial/\partial V`$ the bordered system takes with the pin). A floating Pt
  with a fast couple ($`k_0`$ = 1) that a slow one (1e-20) and a slow transfer into the B⁻ pool
  beside it (1e-17) hold at 1.6e-21 mol/(m²·s) needs its electron balance to 1e-20 of the fast
  couple's gross rate: the Pt's own rows, each exact, were left 3e-18 off, a correction below what
  a solve through its conduction resolves, and the B⁻ pool's level, fed through fluxes each a
  difference of terms ~5e-3, was lost the same way. Converged silently, 80 mV from where a
  transient settles (round 11's fuzzer, its F5). Summed and pinned, though, the two sums are each
  dominated by their response to the fast couple, $`k_0 c`$ per thermal unit, and nearly
  dependent ("singular"); the same constraints in another basis, each rate in one sum only, the
  fastest first, drop the fast couple from all but one (e⁻ + 3 B⁻, which it doesn't change), and
  the solve lands on the transient's 0.195442 V to 1e-9, in either listing.

  A piece ends at its faces, but it isn't always held most weakly there. The holes of a floating
  p⁺ base between n layers, with no recombination, leak to the contacts through the n layers,
  where they're $`n_i^2/N`$ ~ 1e-5 per cm³ and conduct ~1e-24 of what they do at the junctions.
  Summed at the faces, the base's balance was a difference of terms 1e24 times larger than itself;
  its round was dropped, and a cold solve left the base at the emitter's level, its terminal
  currents 3.3e-11 and −3.9e-11 A/m² (the stress run's semi 220). So where the stretch's open
  end, the one a contact holds, is reached from a face through pieces in which nothing adds to
  the species' balance but their bulk reactions (dilute, without flow, mixing or a port, nor a
  reaction of it at a face crossed; the bulk reactions' rates are summed too, below), the sum
  reaches past the face to the least-conducting segment on the way, if that conducts under 1e-6
  of the first. That segment's Scharfetter–Gummel flux, with its exact derivatives, takes the
  place of the face's flux and the outside row. Every balance in between is in the sum, and still
  none is computed.

  A bulk reaction doesn't stop a sum. Its rate at a node is computed directly,
  $`r = P(1 - e^{-a})`$ with $`a`$ from the compensated levels, never as a difference of the two
  one-way rates, so each node's $`\mathrm{vol}\,\nu r`$ enters the sum as exactly as a face's rate
  does: the piece's own nodes', and an end piece's between the face and the segment its cut takes,
  each with the derivatives its node's row has (the same function, `_bulkRateInto`). Until 7 Nov a
  piece with a bulk reaction of the species got no island, and a cut stopped at an end piece with
  one: the floating base above at 250 K, with band-to-band recombination in all three layers,
  converged cold at −4e-10 V where it's −0.1477, its currents 900 times too large, and silent, its
  Kirchhoff miss (1.7e-17 A/m²) under the warning's floor (Fable 5.1's hunt A). Summed with its
  rates, it lands on a warm sweep's level to 1e-9 V in either listing, and a transient's to 4e-6 V.
  The recombination in the n layers matters to the answer: left out of the sum, the base settled
  at −0.1460 V with Kirchhoff off 0.3%. A cut's segment is chosen once a round, at the converged
  state the round starts from, and held: re-chosen at each update, the summed nodes moved under
  Newton as it walked the level (segments 38, 41, 47, 48 in turn), and the end piece's minority
  holes, held there by ~1e-24 of the junctions' conduction, took an update of 4e6 thermal units
  that ended the round.

  The reach doesn't stop at the next face. Until 9 Nov it did unless the neighbour was the end
  piece, and a base behind a fourth layer (n/p⁺/n/n⁺) was summed at the third layer's face: at
  200 K and −0.2 V a cold solve left it at 0.0002 V where its leaks balance at −0.1570 (warned),
  and a sweep to that bias at 0 V, its currents 7000 times too large, with nothing said. Three
  things were wrong, found with a survey of 360 such solves (five stacks, 150 to 300 K, six
  biases; cold, swept, and with the species listed in reverse) against the leaks' balance
  computed from each solution's φ alone: 221 were off, 61 with nothing said.
  - The sum now reaches through the layers between, to the first bottleneck outward: the least
    conducting segment before the conductance has risen 1e6 times again, where another pool
    would begin (a second base).
  - A layer the sum passes through had a sum of its own, and with its reach extended the same
    way, the same one. An island summed past its piece stands only if the row it replaces is in
    the pool it sums (its node conducting within 1e-6 of the span's best), and of two that would
    sum the same nodes, the more conductive stands; the others' rows stay their nodes' balances,
    for that round. Without the first rule an n layer's sum, reaching through the base, replaced
    a row 1e29 times less conductive than the base's: that node's own balance was lost in the
    difference, the flux through it jumped 29-fold, and the base sat 12 mV off, converged and
    balanced by every measure the solver had.
  - Each sum's row was its piece's first node's, which is its left neighbour's outside row
    (above), so a piece with an island to its right went without that row and read that face
    raw. A base with its fourth layer on the right failed where its mirror image solved. The row
    is the middle node's now.

  The imbalance is measured against what crosses the cuts, where an island is cut: a cut face's
  own flux is an unknown that round-off sets (1e25 times the leak, at a junction), and over it
  a base 0.25 mV off, its leaks 18% apart, read 3.5e-8 and asked for no round. And a cut island
  isn't under the 1e-40 mol/(m²·s) floor where what crosses it is over 1e-9 of its cuts'
  conductance, which is a level difference driving it and not round-off, however small: at 150 K
  these bases leak 1e-42. After all four, 57 of the 360 are off, and each says so: every one
  with the species listed holes first below 300 K (the factorisation loses a mode midway through
  the round's walk, the open item on listings in the roadmap) or at 150 K (the round stops
  partway down its walk, or ends microvolts off). Every as-listed solve from 200 K up, cold or swept, is at its balance to
  1e-5 V.

  Newton exact along such a level can be worse than Newton blind to it, far from the solution
  (cold at bias, a bipolar stack's floating base took 1e5 thermal units in its first update), so
  the summed rows go in only once the plain solves converge. An island at the wrong level then
  shows: it takes in a different current than it passes on. Its own balance, assembled as its
  pin sums it (out to its bottlenecks), misses by 0.5 to 1.5 of what crosses its faces, where
  right states miss by under 3e-9; over 1e-6, the rows go in. (Until 5 Nov only the terminal
  currents' sum asked, to 1e-9 of the largest and over 1e-18 A/m², which a second electrode's
  1 mA/m² beside a floating Pt hid, and a base at 200 K, its leaks 5e-27 A/m², passed under.)
  Newton then carries on with the summed rows, refined from their second update. A current that tiny against the conduction around it rides on $`\eta`$
  differences (~1e-28 for 5 fA/m² through 1e4 mol/m³ at D = 1e-4 m²/s) that the last update
  leaves known only to its own round-off, so where the currents still don't add up, one more
  update polishes them. If Newton doesn't converge again within a dozen updates (a GaAs stack's
  minority carriers, whose own rows rest on static pivots, at 1e-17 A/m² of noise), the plain
  solution stands. Updates that walk, over 1e-3 thermal units and no more than 1.01 times the last, don't count
  toward the dozen. A leak is exponential in the level it drains, so from above Newton brings the
  level down by about a thermal unit an update before it converges: a floating base 4 V_T high
  took ten, and at a dozen it had been cut off two short of converging (1.6e-9 and −1.9e-9 A/m² at
  its terminals). A steady solve that fails outright is tried once more with the summed rows in
  from the start. Such devices now solve directly, their currents right to ~1e-15. Where the
  round couldn't converge and the plain solution stands with an island still out of balance, the
  solution says so ("a floating region doesn't balance"). A round that converges with an island
  less balanced than it began (over 1e-6 and ten times its imbalance then) counts as failed: summed
  at a face, a piece's row can read noise and Newton satisfy it at the wrong level (a four-layer
  base at 250 K swept to −0.3 V, 30 mV off, its currents 13% apart at 3e-18 A/m²). Undone, it's
  warned of only where the terminals miss Kirchhoff too, relatively, the warning's absolute floor
  aside: 22 of the law sweep's devices, all agreeing with their transients, undo such a round
  whose balance is noise before and after. Unbalanced alone isn't the sign: where
  nothing crosses a piece's faces, its balance and what crosses are both noise (an open-circuit
  electrode at equilibrium read 2e-50 mol/(m²·s) one way round and 7e-34 the other, the whole of
  its balance each time, against real leaks as small as 2e-36). The round, from a right state,
  changes nothing; a warning would.

All four move a weakly held level as a whole, where a factorisation can't: an amount's, an
affinity's or an island's pin by a shift it solves for, a flat level by holding every node to one. What the
factorisation still loses elsewhere, Newton's refined solves recover ([Newton](#newton)).

None of them sums a species fed only at rates, through a port's links or a contact's, with no
equilibrium link anywhere to hold its level: an axon's Na⁺, which only its nodes' channels let in
and out. Its level can go where its links all but stop, and its rows can't see that it isn't steady.
A myelinated axon with a K⁺ electrode at one end converged cold at φ = +0.42 V. Its Na⁺ and Cl⁻ were
at 2e10 mol/m³, the h gates shut to 1.7e-12, and Na⁺ was leaking out through them at 2.7e-15
mol/(m²·s), every row solved to 1e-23 of its largest term. Since each link's rate is a law of
its own, the check is exact: a steady state's net intake of such a species is zero. It's read
against that intake's response to a uniform shift of the species' η, the level difference
that drives it: each open contact's link by its law's slope, the ports' by the shift itself. A
contact's reading comes from its end box, which a shift only scales. Right states read 1e-13
thermal units or less (the suite, and 1800 cases of the combos families); the axon read 35. Over
1e-6, Newton's convergence is refused, saying so, and the solve's stages go on: there the
retry with smaller updates found the axon's rest, −8.2 mV, each channel's ion at its bath's level.

### Reaching it

A solve that fails falls back stage by stage:

1. **Newton from here.** If it diverges, it's retried once with tighter damping (3 thermal units
   per iteration), enough for most large jumps, such as a cold start at forward bias. The solver
   skips this retry when the failed Newton rounds show that tighter damping and the extra
   iterations would repeat the same updates from the same state. Where no continuation applies,
   the first stage goes straight on into the pseudo-transient ramp (4).
   Where the state is a transient's, it can be a worse start than a cold one (a nanosecond after
   a lit MOS capacitor's gate jumps, its surface is in deep depletion, minority carriers ten
   orders below where they end): if Newton fails from there, the solve goes on as a cold device
   would, from the layout for the drives, keeping what it took from the state (its amounts and
   charges). Nor does a continuation start from the last steady solve's voltages once a
   transient has moved the state.
2. **One path, from a state the solver has to the one asked for** (`src/homotopy.js`), on a device
   that can be solved directly. A single parameter $`s`$ carries every drive at once, from
   $`s = 0`$ (the last solved state, or the device at equilibrium: its contacts level, its gates at
   their `zeroCharge`, no light) to the drives asked for at $`s = 1`$. Held voltages move linearly
   in $`s`$, the light is scaled by $`10^{30(s - 1)}`$, and a terminal driven by a current or behind
   a resistance obeys a blend $`\alpha(s)\,I_k + \beta(s)\,(V_k - v_0(s)) = \gamma(s)`$, from held
   at a voltage to its own drive. No terminal's drive is changed on the way, so what `solve()`
   keeps fixed from its start (the amounts it keeps, a floating region's charge) holds along all
   of the path. The path is followed by its length rather than by $`s`$ (pseudo-arclength
   continuation), so it can go round a point where $`s`$ turns back, where a walk in one drive can
   only halve its stride against it. Each step is a predictor along the path's tangent and a
   Newton corrector on the steady equations with one row more, solved with Newton's own
   block-tridiagonal factorisation. A path from the last solved state that fails is tried again
   cold, and a cold one can start with the contacts level, light a device with its terminals held
   first, or, for a single floating terminal, find its voltage by bracketing (Illinois) with the
   terminal held. The path stops, and the solve says why, where it folds back short of its target
   (Frumkin's dip) or reaches a state the activity model can't describe (Debye–Hückel past its
   range).
   Under a current drive the voltage moves a bounded amount a step, and the path has to arrive at
   $`s = 1`$ going forward. So where the I–V curve has a peak, the solve lands on the branch that
   rises from zero current, the stable one, and not on the falling branch beyond the peak, which
   passes the same current but which a current source can't hold. (A stress cell, Fe³⁺/Fe²⁺
   between Pt, peaks at −108 A/m² near −1.1 V; without those checks the path landed at −2.04 V
   for −62.9 A/m², where the ladder gives −0.93 V.) Past the peak it says that no steady state
   passes the current.
   A converged path gets one more Newton round in the device's own terms where its currents miss
   Kirchhoff or a floating region was left unbalanced. If the currents still miss, the solve goes
   back to where it started and climbs the ladder (3); a path that fails goes on to the
   pseudo-transient ramp (4).
3. **The ladder**, on a device solved by giant time steps, or after a path's answer was put back:
   a continuation for each kind of drive, each step a steady solve warm from the last:
   - **The light.** A device with generation reactions (species made only from, or turned only
     into, fixed reservoirs, such as photogeneration from a photon reservoir) can be held far
     from equilibrium even with its terminals level, where a voltage ramp can't help; nor can a
     time step, since light flooding minority carriers 20 orders below their lit level makes even
     a step of 1e-16 s a jump Newton can't take. The generation rates are scaled down to 10⁻³⁰ and
     ramped back up, ×100 a step while each solve converges and by the square root of the factor
     when one doesn't, giving up when that factor falls below 1.5 (crawling, which time steps do
     better); the pseudo-transient ramp then starts from the dimmer light's solution rather than
     cold. (At 10⁻¹², a GaAs layer's generation still exceeded its equilibrium recombination,
     ~3e-24 mol/m³ of minority electrons, a billionfold: the first step was the whole jump.) An
     illuminated 80 µm silicon diode solves cold this way in about 80 iterations. (A lit n⁺pn
     stack with a floating base crawled for 20,000 iterations: at a trillionth of the light, the
     base's level is held by couplings of ~1e-17.)
   - **A current.** A cold steady solve at open circuit can fail where the same state is easy
     warm (a solar cell in dim light on a fine grid). The terminal is held at a voltage instead,
     its steady solves having their own continuation, and the voltage marched from the start's,
     the step growing, until the current crosses its target: up where the current is below it,
     since raising a terminal's voltage raises the current into a passive device (the other way
     if 20 V brings no crossing). Bisection narrows the crossing to 0.1 mV, and the terminal is
     floated from beside it. Floated, the system can lose what held it doesn't (a closed
     Fe³⁺/Fe²⁺ cell driven near its limit, Fe³⁺ 20 orders below Fe²⁺: 33 digits short), but the
     current-driven steady state is the held one at the voltage that passes the target, so where
     the floated solve fails, held solves find that voltage instead, by regula falsi within the
     bracket, to 1e-10 of the current. (Not a terminal at no current that keeps an amount or a
     charge: every voltage passes nothing there.)
   - **A resistance.** A terminal behind a resistance R, its source at $`V_{\mathrm{src}}`$, is
     found the same way, held at voltages marched from the held terminal's level until the
     device's current crosses the load line's, $`(V_{\mathrm{src}} - V)/R`$, and floated from
     beside it. Held at its source instead and the resistance put back, the state would sit
     $`IR`$ from the answer, and the pseudo-transient relaxes that over $`RC`$ at the pace Newton
     takes through the swing: a lit Schottky diode passing 0.9 A/m² took 0.05 s behind
     1 Ω·m² and 105 s behind 10⁵ Ω·m² that way, and takes 33 ms behind any R by the load line
     (80 fuzzed diodes from 0.01 to 10⁷ Ω·m²: 1835 s → 34 s). That route remains for terminals the load line doesn't
     fit: several behind resistances, or one beside terminals all driven by currents, where
     Kirchhoff gives its current and it's held at $`V_{\mathrm{src}} - IR`$ (from there, putting
     $`R`$ back moves nothing).
   - **The voltages.** The right terminal's voltage ramped to its target: from the contacts'
     voltages at the last converged solve when the state is that solution (the left one first,
     where it moved), and otherwise from level terminals, where a cold start is consistent. (A
     device first solved after a `set()` was laid out for its new voltages; if the level start
     fails from there, it's laid out again, level, and retried.) The step starts at 1/8 of the
     way, grows ×1.5 on success and shrinks ×4 on failure. The ramp's own start, with the
     terminals level, ramps the light up when there is some.
4. **The pseudo-transient ramp.** $`dt`$ ramps up from a small value, through time, ending in
   the direct solve. After a failed step it grows ×2, then ×1.5 more each success, back to ×10.
   Once steps reach the slowest diffusion time, the direct solve is tried from there, once a
   decade of $`dt`$ (the state kept if it fails): with immobile traps and ions of D = 1e-17 m²/s,
   steps from 1e8 to 1e9 s kept failing on the way to the end. The ramp reaches about 1e12 times
   the slowest diffusion time, so a reaction slower than that, which alone settles a closed
   combination (no row of the steady system holds a reaction at equilibrium node by node), isn't
   waited out: the solve fails, or converges where it began, and its warnings name the reaction
   either way. A transient gets there (Y = Z at $`k_f`$ = 1e-12 s⁻¹ in 1610 steps).

Each of these carries cases that nothing else does (switched off one at a time, each fails
tests or stress cases the others pass).

## Conservation

- **Discretely exact.** Face fluxes are computed once and added ± to both neighbours, the
  interface flux unknowns do the same, and reactions are $`\nu \cdot r`$. So summed over boxes,
  everything telescopes, and the *converged* discrete solution conserves every amount and total
  charge to round-off.
- **The iterate conserves to Newton's tolerance.** Storage is nonlinear in $`\eta`$, so each step's
  drift is its summed residual. Converging to 1e-10 in $`\eta`$ makes that ~1e-15 per step in
  practice; but over steps of 1e10 s, the residual times $`dt`$ adds up, which is why a terminal
  at no current reads its current there by what it keeps ([terminals](#terminals)).
- **Kept node by node, by its change.** Still species that only turn into each other conserve
  their weighted sum at each node (a trap's two states, $`X^+ + X^0`$). Each one's balance sums
  its storage, $`\mathrm{vol}\,X/dt`$, with the rates that fill and empty it, which nearly cancel
  (under light, the capture rates run at the generation rate $`R`$), and its round-off,
  $`\varepsilon R\,\mathrm{vol}`$, buries the storage once $`dt`$ passes $`X/(\varepsilon R)`$: the
  balances then say only that the rates balance, as a steady state's do, and the total floats
  on round-off. A lit trap's total drifted 3.5e-7 by 1e6 s, and 38% by 1e10 s, the current
  50,000× off. So on a time step one of the balances is replaced by the sum, written from the
  concentrations' changes, $`\sum_i (w_i/w_k)\,\mathrm{vol}\,(c_i - c_i^*)/dt`$, with the rates
  left out, since they cancel exactly: the same equations, and the total kept to round-off. (Its
  row is a steady solve's local constraint's; at a strictly neutral node whose
  [charge rows](#strictly-neutral-materials-and-unresolved-double-layers) pivot on that species, another
  of the combination's species takes it.) Not yet a surface's coverages.
- **Reported.** Every solution's `conservation` lists each species stretch: its amount, its
  reference, what came in through its contacts and ports (integrated as the steps integrate the
  balances: under BDF2, by its quadrature, not a rectangle rule of the fluxes), and the resulting
  drift.

## Strictly neutral materials and unresolved double layers

A material with $`\varepsilon = 0`$ has local neutrality in place of Poisson, and no displacement
along its segments. $`\phi`$ there is a bookkeeping multiplier, fixed by neutrality given the
$`\bar\mu`$'s. It's reported as NaN if no charged species is present and nothing couples the region
electrostatically. The bulk $`\varepsilon \to 0`$ limit is smooth: the Poisson row simply
degenerates into neutrality. The same Newton count holds from $`\varepsilon_r = 78.5`$ down to 1e-6,
as in a linear prototype that motivated the design.

Interfaces are where it gets subtle. With a `pinned` law and double layers the grid can't
resolve (because $`\varepsilon`$ is tiny, or the cells are coarse), the charge the interface needs is
crammed into the two half-boxes beside it. The bulk stays right, but the interface compositions
and $`D_f`$ become mesh-dependent. The true $`\varepsilon \to 0`$ limit has no interface charge and a
free Donnan-type jump, which is the `neutral` law. The defaults follow from this: `neutral`
between two $`\varepsilon = 0`$ materials, `pinned` otherwise (and `pinned` between two
$`\varepsilon = 0`$ materials is an error: with no field on either side, nothing would determine its
charge). Solutions warn when a resolved-model double layer is under-resolved, and, beside a
capacitive face, where the edge cell holding its charge (a diffuse layer as wide as its box) costs
the capacitance 2%, shifts a reacting or crossing ion there by 1%, or puts 1% of $`RT/F`$ into the V
a gated face's gates read ([device.md](device.md), the capacitive law).

On a transient step, strictly neutral nodes are solved in better-conditioned terms. There, a
change of $`\hat\phi`$ with every $`\eta_i`$ shifted by $`z_i`$ times it leaves every concentration as it
was, so storage and neutrality don't see it. Only the fluxes do. But in $`(\hat\phi, \eta)`$ storage
and neutrality see it as pairs of huge entries that cancel, and round-off in that cancellation, of
order storage/flux ~ $`h^2/(D \cdot dt)`$ times the range of concentrations, swamps the fluxes that
fix it: a trace ion beside 3 M KCl lost about ten digits, and Newton stalled. So at each node that
stays neutral (interior nodes, edges at `neutral` faces, and a device's end where its contact is
closed to every ion and leaves $`\phi`$ alone; not the edge of a capacitive or pinned face, which
holds the face's charge, nor an end whose contact holds a level), assembled without storage and
neutrality:
- rows: the balance of the most abundant charged species (by $`z^2 c`$) becomes
  $`\sum (z_i/z_k) \times`$ each balance, which without storage is current continuity;
- columns: the unknowns become $`\hat\phi'`$ and $`\eta'_i = \eta_i - z_i \hat\phi`$ (the update is
  mapped back), in which storage and neutrality have no $`\hat\phi'`$ term at all;
- then storage (on the other balances) and neutrality go in, exactly, in those terms.

A start-of-step net charge (round-off in a solved state) isn't carried over: the neutrality row
holds the new state neutral. An end node that its contact holds (a bath, an electrode's level)
keeps its plain rows, but the contact's current there is read before the ions' storage goes in,
and a bulk law doesn't count the box's net charge as displacement: under neutrality neither
carries charge, and read from the box's balance their round-off (∝ c/dt) cancelled only roughly.
A bath floating on 1 µM beside 3 M KCl had rattled at 2e-5 thermal units on steps of 1e-14 s.
Not where a capacitive port's window reaches the end node under a `'neutral'` law: the port's
charge is in the box's neutrality there, so the ions' storage is its charging, which the contact
passes, and the current is read with it. Steady solves and the impedance keep the plain rows (there's no
storage at $`dt = \infty`$, and the impedance reads the storage matrix from them).

A sub-grid Gouy–Chapman law, treating the diffuse layers analytically when $`\lambda_D \ll h`$, is a
face's `diffuse: { epsr }` ([device.md](device.md)). It handles macroscopic devices with real
double-layer charge at any grid.

At an $`\varepsilon = 0`$ | $`\varepsilon > 0`$ face, the neutral side's boundary half-box holds the
face's charge. That slightly perturbs the carrier density there, by an amount that depends on the
mesh (0.3% on a Schottky test with the metal as an $`\varepsilon = 0`$ region). For a metal, a metal
region avoids this: its surface charge is a sheet that leaves its Fermi level untouched.
