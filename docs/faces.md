# Faces between regions

What happens where two regions meet: the alignment of two materials, double layers, what crosses and at
what rate, electrode reactions, membranes and their gated channels. Its neighbours: the rest of
[the definition](definition.md), and the device's ends and sideways connections, [terminals](terminals.md).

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
| `dipole`, `step` | the alignment between two materials: exactly one, never defaulted (two strictly neutral ones take none) |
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
harder (Frumkin's dip). One the charge gathers is read without the little it would gain (two silver electrodes in
0.1 M silver nitrate at 0.1 V: the current 0.04% low). Each result reports the layer as `interfaces['A|B'].diffuse.left` and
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
- **A nearly planar face.** With a [cross-section](definition.md#geometry), a layer whose Debye length is over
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

The default suits a junction, not a membrane: name every ion that is on both sides of one, an impermeant one as
`'blocked'`. One left out crosses as if no membrane were there, and beside another ion's rate the result says
so (`definition.unnamed`).

A species that takes part in a reaction at the face and exists on both sides has no default: give
its link (`'blocked'` if it crosses only through the reaction), since free crossing alongside
would short-circuit the kinetics. Carriers that recombine at the face do cross it besides: `'equilibrium'`. Nothing crosses a metal's face but by a reaction.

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
none, with no fixed participants, such as `'e-(left) + h+(right) = 0'` (a carrier present on both
sides needs its link too, `species: { 'e-': 'equilibrium', 'h+': 'equilibrium' }`):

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

A metal's face can carry species on its surface, as an [electrode port](terminals.md#an-electrodes-surface-adsorbates-and-passive-films)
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
[port](terminals.md#a-membrane-through-a-window-gated-channels).)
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
would be disconnected from the solution: a blocking electrode is a double layer's; with each at a
rate of 0, a slider's end, no current passes at any voltage), and takes no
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
semiconductor). A metal against a semiconductor is a [contact](terminals.md#contacts) on the semiconductor's
end: `ohmic()`, or a pinned barrier with its carriers at their emission velocities (a Schottky
contact). Where a conductor's carrier is a species of the other side too (a metal region beside
silicon), its face blocks it, and says so: `species: { 'e-': 'blocked' }`, a gate's or an
insulator's capacitance with nothing crossing. Left out, the face is refused, naming the contact:
written as an electrode's face, a metal region on n-Si had passed nothing at any V, where its
writer meant an ohmic contact.

### Two silver electrodes in silver nitrate

Each electrode is a metal region with the reaction at its face and a double layer: a Stern
capacitor, and its diffuse layer below the grid in the strictly neutral solution. Silver's kinetics
are fast, so the solution takes nearly all the voltage. Their measured rate is an apparent one, the
double layer's effect in it already, so the zero charge is put at silver's rest, where the layer adds
none (silver's own is [−0.7 V vs SHE](https://pmc.ncbi.nlm.nih.gov/articles/PMC7986653/)). The silver couple's redox level, read with the kit's
[`level`](kit.md#reactions-and-half-reactions), sits at Nernst's potential against SHE's standard
level (φ in water, with the library's μ°).

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, half, level, SHE, aqueous, metal } from 'driftlet/kit';

const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }); // μ of the element: 0 on table conventions
const face = {
  capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { ...silver, at: { 'Ag+': 10 } } } }, diffuse: { epsr: 78.4 },
  reactions: [{ ...silver, k0: 2.5, alpha: 0.26 }], // i₀ 24 A/cm² at 1 M Ag⁺, in HClO₄ (Tanaka and Tamamushi, Electrochim. Acta 9, 963 (1964))
};
const lib = aqueous(['H+', 'Ag+', 'NO3-'], { epsr: 0 });
const r = compile({
  T: 298.15,
  library: [lib, metal('Ag')],
  regions: [
    { name: 'anode', material: 'Ag', length: 1e-6 },
    { name: 'cell', material: 'water', length: 20e-6, c0: { 'H+': 1, 'Ag+': 10, 'NO3-': 11 } },
    { name: 'cathode', material: 'Ag', length: 1e-6 },
  ],
  interfaces: { 'anode|cell': face, 'cell|cathode': face },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.05 }) },
  grid: { hmin: 0.1e-6, hmax: 1e-6 },
}).solve();
const mid = r.x.length >> 1, VT = (GAS_CONSTANT * 298.15) / FARADAY, E0 = lib.materials.water.species['Ag+'].mu0 / FARADAY; // E° from the library's μ°
console.log(`I = ${r.terminals.right.current.toFixed(3)} A/m²`); // => 139.157 (silver dissolves on the right, plates on the left)
// The silver couple's redox level against SHE's standard level (φ in water), mid-cell: Nernst.
console.log((level(r, silver)[mid] - level(r, SHE, { standard: true })[mid]).toFixed(4), (E0 + VT * Math.log(r.c['Ag+'][mid] / 1000)).toFixed(4)); // => 0.6816, 0.6816
```
