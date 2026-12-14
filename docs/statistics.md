# Statistics

A material's **statistics** say how its concentrations follow from its species' potentials.
Every species *i* has a reduced chemical potential

```math
\zeta_i = (\bar\mu_i - z_i F \phi - \mu^\circ_i) / RT
```

and a statistics model gives the concentrations $`c(\zeta)`$ of the species it covers. Species
that aren't in any model are ideal, $`c = c_{\mathrm{ref}} \cdot e^\zeta`$, which is the default and
the right choice for dilute species. The models describe degenerate carriers, crowding on a
lattice, a regular solution's interactions and Debye–Hückel activity coefficients. A battery's
intercalation host is a material of its own kind, a conductor holding a neutral species on a
lattice ([below](#insertion-hosts)).

Three rules hold for every model:

- **The dilute limit is ideal.** Every model tends to $`c_{\mathrm{ref}} \cdot e^\zeta`$ as its
  species all go dilute together, so `mu0` and `cRef` keep one meaning (the dilute, Henry's-law
  reference state) whatever the statistics. Changing a material's statistics changes only its
  non-dilute behaviour. One species dilute among others that aren't still feels them: on a shared
  lattice its $`c/(c_{\mathrm{ref}} e^\zeta)`$ tends to the fraction of sites the others leave free,
  and in Debye–Hückel to $`1/\gamma`$ at their ionic strength.
- **The Jacobian is a chemical capacitance.** $`K = \partial c/\partial\zeta`$ is the Hessian of a
  convex potential (the pressure over RT, $`P(\zeta)`$, with $`c = \partial P/\partial\zeta`$: minus the
  grand potential density, $`\Omega/V = -RT\,P`$, so $`P = c_{\mathrm{ref}} e^\zeta`$ for an ideal species),
  so it's symmetric and positive definite. $`F^2 K/RT`$ is the chemical capacitance matrix per
  volume (F/m³; $`F^2 c/RT`$ for ideal statistics). A free energy that isn't convex (a miscibility
  gap) has three compositions at one level inside its loop, and needs phase separation
  (Cahn–Hilliard, on the [roadmap](../ROADMAP.md)): a Redlich–Kister excess with a gap is refused
  when the device is compiled, and a state at Debye–Hückel's fold is refused by name.
- **D keeps its meaning.** Fluxes are always $`N = -(D c/RT)\nabla\bar\mu`$, with $`D`$ the
  dilute-limit coefficient (constant mobility). The chemical diffusivity you'd measure is $`D`$
  times the thermodynamic factor $`\partial\ln a/\partial\ln c`$, the generalised Einstein
  relation. See [conventions](conventions.md#transport).

## Declaring statistics

`statistics` is a list of models on a material, each naming the species it covers. A species
belongs to at most one model, `ideal` among them. On a piece of the kit, add it to the material
the piece returns. Here silicon doped past its band's effective density of states, under
Boltzmann statistics and then Fermi–Dirac:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// silicon doped n⁺ at 1e20 cm⁻³, under Boltzmann (ideal) statistics and then Fermi–Dirac
const nPlus = (statistics) => {
  const si = semiconductor('Si');
  if (statistics) si.materials.Si.statistics = statistics;
  return compile({
    T: 300,
    library: [si],
    regions: [{ name: 'n', material: 'Si', length: units.nm(100), donors: units.perCm3(1e20) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  }).solve();
};
const boltzmann = nPlus(), fermi = nPlus([{ type: 'fermi-dirac', species: ['e-', 'h+'] }]);
const level = (r) => (r.Vstd['e-'][0] - r.V['e-'][0]).toFixed(4); // E_F − E_c, eV
console.log(`Boltzmann: E_F − E_c = ${level(boltzmann)} eV, ${boltzmann.warnings.map((w) => w.code)}`); // => 0.0324 eV, statistics.degenerate
console.log(`Fermi–Dirac: E_F − E_c = ${level(fermi)} eV, ${fermi.warnings.length} warnings`); // => 0.0629 eV, 0 warnings
```

| Model | Species | $`c(\zeta)`$ | Parameters |
|---|---|---|---|
| `ideal` | any | $`c_{\mathrm{ref}} e^\zeta`$, the default, named only to say so | none |
| `fermi-dirac` | any, each independently | $`c_{\mathrm{ref}} \mathcal{F}_{1/2}(\zeta)`$ (3D band); $`c_{\mathrm{ref}} \ln(1 + e^\zeta)`$ with `order: 0` (2D) | `order`: 1/2 (default) or 0 |
| `lattice` | any, sharing sites | $`c_a = c_{\mathrm{max}} w_a / (1 + \sum w)`$, $`w_a = (c_{\mathrm{ref},a}/c_{\mathrm{max}}) e^{\zeta_a}`$ | `cMax`, site density, mol/m³ |
| `redlich-kister` | one | on its own sites: $`\zeta = \ln(x/(1-x)) + \ln(c_{\mathrm{max}}/c_{\mathrm{ref}}) + (g(x) - g(0))/RT`$, $`x = c/c_{\mathrm{max}}`$ | `cMax`; `A`, J/mol |
| `debye-huckel` | charged | $`c_{\mathrm{ref}} e^\zeta / \gamma`$, $`\ln\gamma_i = -z_i^2 \ell_B \kappa / (2(1 + \kappa a))`$ | `epsr` (solvent, for the theory); `a`, m |

An ideal solution has no ceiling, and a real one does. Where a solution's ideal solutes (a material
with no band carrier, not a conductor or a Maxwell–Stefan mixture) sum past 10 mol/L at some node,
counting each ion, every result warns (`statistics.concentrated`, with the sum, each species there and
the place): by then each solute has about 5 waters, less than one hydration shell, and the common
salts have saturated (KCl at 4.6 mol/L, 9.2 of ions; NaCl's 6.1 is near it). A 3 M KCl salt bridge is
below it. A real electrode there forms a salt film or passivates; the model keeps going. It's a
ceiling, not an accuracy bar: an ideal ion's activity is already off by tens of mV from about 0.1
mol/L, which `debye-huckel` measures, and a crowded double layer wants `lattice`.

An inserted species (Li in a host) isn't a statistics model: it is an [insertion host](#insertion-hosts),
a conductor material of its own. `custom` statistics (a function) are refused, since a definition is data and a function
isn't (planned, ROADMAP.md, "src statistics").

### Fermi–Dirac

For electrons and holes, $`c_{\mathrm{ref}}`$ is the effective density of states and $`\mu^\circ`$ the
band edge, as for ideal statistics, and $`c = N_c \mathcal{F}_{1/2}(\zeta)`$ with the normalised
Fermi–Dirac integral ($`\mathcal{F}_j \to e^\zeta`$ for $`\zeta \to -\infty`$). driftlet evaluates
$`\mathcal{F}_{1/2}`$ and $`\mathcal{F}_{-1/2}`$ (its derivative) to about 2e-14 relative, against
mpmath, so equilibrium carrier densities are exact. `order: 0` is a two-dimensional density of
states, and it's exact in closed form.

When to give it: where a band carrier under ideal statistics passes a quarter of its
$`c_{\mathrm{ref}}`$, every result warns (`statistics.degenerate`, as above, with the ratio, the place
and how far Boltzmann's concentration is off there: 8.5% at a quarter), as a note while its voltages are within 5 mV. A band carrier is a
species its material marks `band: 'conduction'` or `'valence'`, as `semiconductor()` does,
whatever its name.

### Lattice gas

The listed species share $`c_{\mathrm{max}}`$ sites per volume and each occupies one, so no
concentration can exceed $`c_{\mathrm{max}}`$. With both ions of an electrolyte on one lattice, this
is the Bikerman / Kilic–Bazant–Ajdari model of a crowded double layer. At large potentials the
counter-ion saturates at $`c_{\mathrm{max}}`$, and the diffuse charge grows as $`\sqrt{\psi}`$ instead
of exponentially. The layer must then be resolved by the grid (a material of $`\varepsilon > 0`$): a
face's analytic diffuse layer is Gouy–Chapman's, of ideal ions, and beside ions on a lattice it is
refused by name ([faces](faces.md#interfaces)). With one species it's Langmuir filling of sites.
The dilute reference $`c_{\mathrm{ref}}`$ is kept. To use the half-filling convention of site models
($`e^\zeta = x/(1-x)`$), set `cRef` equal to `cMax`.

`cMax` from an ion's size: a cube of side $`a`$ per site gives $`c_{\mathrm{max}} = 1/(N_A a^3)`$, so
$`a`$ = 0.66 nm (a hydrated ion, about) is 5.8 M, and 0.5 nm is 13 M. The model counts sites only:
D falling with concentration, solvent counterflow and ion pairing are left out. On a material from
`aqueous()`, add it to the material it returns:

```js
import { AVOGADRO } from 'driftlet';
import { aqueous } from 'driftlet/kit';

const aq = aqueous(['Cu2+', 'SO42-', 'H+']);
aq.materials.water.statistics = [{ type: 'lattice', species: ['Cu2+', 'SO42-', 'H+'], cMax: 1 / (AVOGADRO * 0.66e-9 ** 3) }];
console.log(`${(aq.materials.water.statistics[0].cMax / 1000).toFixed(1)} M of sites`); // => 5.8 M
```

### Redlich–Kister

One species on its own $`c_{\mathrm{max}}`$ sites, with the excess Gibbs energy of mixing per site
$`x(1-x) \sum A_k (1-2x)^k`$. $`g(x)`$ in the table is its $`x`$-derivative, the excess chemical
potential. A single `A: [Ω]` is the regular solution,
$`\mu = \mu^\circ + RT \ln(x/(1-x)) + \Omega(1-2x) + \mathrm{const}`$. It's convex only for
$`\Omega < 2RT`$. Convexity, $`1 + x(1-x)\,g'(x)/RT > 0`$, is checked when the device is compiled,
at 4000 points across $`(0, 1)`$ and exactly for the regular solution, and a curve that fails it is
refused, naming where.

The table form is referred to the dilute limit. The half-filling convention of the battery
literature, $`\mu = \mu^\circ_{1/2} + RT \ln(x/(1-x)) + \Omega(1-2x)`$, corresponds to
`cRef = cMax` and `mu0` $`= \mu^\circ_{1/2} + A_0`$ (the excess at $`x = 0`$, $`\sum A_k`$ in general).

### Debye–Hückel

Extended Debye–Hückel activity coefficients for dilute electrolytes:
$`\ln\gamma_i = -z_i^2 \ell_B \kappa / (2(1 + \kappa a))`$, with the Bjerrum length
$`\ell_B = e^2/(4\pi\varepsilon kT)`$ and $`\kappa^2 = F^2 \sum z^2 c / (\varepsilon RT)`$, the sum over
the model's own species, from the solvent permittivity `epsr` (which defaults to the material's,
and must be given where that is 0) and a distance of closest approach `a` (default 0, the limiting
law). `a` is an ion size (a few ångström: tabulated per ion, as Kielland's sizes, or fitted to
measured γ±), and it matters: in 10 mM HCl, 4.5 Å against the limiting law moves the salt's level
$`(\bar\mu_{\mathrm{H^+}} + \bar\mu_{\mathrm{Cl^-}})/F`$ by 0.8 mV at a given composition (from the
formula above). One `a` serves the whole model, a mean size for its ions.

The law is first order in the ions' interaction, and every result says when a state is past where
it means anything: where some ion's $`\lvert\ln\gamma\rvert`$ or $`\kappa a`$ passes 1, it warns
(`statistics.debye-huckel`, with both numbers and the ionic strength; a 1:1 salt at 4 Å in water
reaches $`\kappa a = 1`$ at 0.58 M). Further on, the law's dilute branch folds, past which a level
has no composition: a state within 1e-6 of the fold is refused, naming it, its place and the ionic
strength.

In the theory, κ's sum runs over every ion in the solution, so **list them all in one model**: a
material takes one `debye-huckel` model (a second is refused, naming the first), since a model sees
only its own species. Two, one per salt, would put 10 mM NaCl in 90 mM KNO₃ at 4.5 Å at the
activity coefficients of 10 mM rather than 100 mM, its
$`(\bar\mu_{\mathrm{Na^+}} + \bar\mu_{\mathrm{Cl^-}})/F`$ 7.8 mV from the one model's (from the formula
above). An ion stated ideal beside the model is left out of κ too, as written; nothing warns of
that yet, nor of the next point (ROADMAP.md, "src statistics"). A library piece that adds
ions to a material under Debye–Hückel ([kit](kit.md)) joins its model or is refused.

Single-ion activity coefficients are a convention: only neutral combinations (the mean
activity $`\gamma_\pm`$) are measurable. In a strictly neutral ($`\varepsilon = 0`$) material only
those combinations matter, so that's where this model belongs. With $`\varepsilon > 0`$, the
resolved double layers depend on the convention.

At a [bath contact](terminals.md#contacts), the material's model gives the excess at the reservoir
composition. What an electrolyte under a model can't have yet, each refused by name: a port's
bath through the model, a face's analytic diffuse layer beside it, a graded ε under Debye–Hückel, Maxwell–Stefan
transport, a flow or eddy mixing, and a permeability at a pinned
face. Only an ideal or Fermi–Dirac species' `cRef` can be graded.

## Insertion hosts

In an intercalation host, an inserted ion enters together with its compensating electronic
carrier, $`\mathrm{Li}^+ + \mathrm{e}^-`$. Only their neutral combination has a well-defined
chemical potential, $`\mu_{\mathrm{Li}} = \bar\mu_{\mathrm{Li}^+} + \bar\mu_{\mathrm{e}^-}`$, and the
host's composition depends on nothing else. That's what an OCV curve measures.

So a host is written as that combination: a [conductor](definition.md#materials) (its electrons ohmic,
no $`\phi`$ inside) that also holds a neutral inserted species on a lattice of `cMax` sites,

```js nocheck
materials: {
  host: {
    conductor: { species: 'e-', conductivity: 100 }, // S/m
    inserted: { Li: { D: 1e-14, mu0: 0, cMax: 30000, g: 0 } }, // or ocv: { x, E, muRef, z } in place of g
  },
}
```

with Li⁰ a species of the device (`{ name: 'Li', z: 0 }`), and the region a `grid` and a `c0` for
it. The occupancy $`\theta = c/c_{\mathrm{max}}`$ follows Frumkin's isotherm,
$`\zeta = \ln(\theta/(1-\theta)) + g\theta`$ ($`g = 0`$ a lattice gas, $`g > 0`$ a repulsion, and
$`g \le -4`$ two phases: refused), or a measured curve in its place. Its chemical capacitance, the charge it stores per volt of its
OCV, is $`\lvert z\rvert F c_{\max}/\lvert\mathrm{d}E/\mathrm{d}x\rvert`$ per volume
($`F^2 c_{\mathrm{max}}\,\mathrm{d}\theta/\mathrm{d}\mu`$ for $`z = 1`$).

`ocv: { x, E, muRef, z }` gives the open-circuit voltage $`E(x)`$ of the host against a reference
electrode in which the combination has chemical potential `muRef` (J/mol, default 0), for an
inserted ion of charge `z` (default 1), so that $`\mu = \mathtt{muRef} - zFE(x)`$. Against Li metal,
on the usual table convention, `muRef` is 0. $`x`$ must increase and $`-zE`$ must too: $`E`$
strictly falls for a cation, rises for an anion. A flat plateau means phase separation, which
isn't supported yet. The table is read as $`\zeta = \ln(x/(1-x)) + r(x)`$: the residual $`r`$, the
host's non-ideality, is a shape-preserving cubic between points and continues linearly beyond
them. Ideal and regular-solution curves are therefore reproduced exactly (a table sampled from
Frumkin's isotherm is the Frumkin host, test/ocv.test.js), and $`x`$ stays within $`(0, 1)`$ at any
potential. The interpolated curve is checked for monotonicity at compile, exactly rather than
sampled: at every point, through both linear ends, and at its least slope inside each interval. A
curve far flatter than the ideal term near an end (E falling by millivolts over the last few
percent of x) can fail that check however many points it has, since r then changes as steeply as
the logarithm: give the ends some of the ideal slope (adding −a (RT/(zF)) ln(x/(1−x)) to E, with
a = 0.1 at points 0.01 apart, less with points closer together near the ends, passes). Since it
reads inside each interval and beyond the ends, a nearly flat stretch whose few close points step
the residual too steeply between them, or an end point whose slope turns the curve back beyond
it, is refused even where every point's $`E`$ is in order. With a table, the species' `mu0` shapes
nothing but the activity its reaction's rate reads, and so the rate: with
$`\zeta(\tfrac12) = (\mu(\tfrac12) - \mu^\circ)/RT`$ on the curve at half full, a reaction making the species has an
exchange rate $`e^{\alpha\zeta(1/2)}`$ of the one it would have with `mu0` on the curve (measured:
$`\ln i_0`$ falls 0.50 per $`RT`$ at $`\alpha = \tfrac12`$). `mu0` left at 0 beside a 4 V curve gives
$`e^{-78}`$, and nothing passes; where `mu0` sits 20 $`RT`$ (0.51 V) or more above the curve, every
result says so (`definition.host-mu0`), with the `mu0` that puts it on the curve, and a refusal it
causes names it.

The host meets its electrolyte through a [port](terminals.md#internal-ports) on its surface layer:
the port's outside phase is the electrolyte with its Li reference (its terminal Li⁺), and its
reaction `'Li+ + e- = Li'` takes Li⁺ from it, the host's electrons at the node and Li⁰ into the
lattice. The rate is Butler–Volmer in the activity $`e^{\zeta}`$ of Li⁰, its transition state taking
a vacant site (the exchange current $`F k_0\,\theta^\alpha(1-\theta)^{1-\alpha}e^{\alpha g\theta}`$,
vanishing at both ends). The electrons leave through a contact that holds them (the current
collector). **How the port's voltage reads:** its terminal is Li⁺, so the port's `V` less the
collector's is $`V_{\mathrm{Li^+}} - V_{\mathrm{e^-}} = +\mu_{\mathrm{Li}}/F`$, which rises as the host
fills: the opposite sign to an OCV against Li/Li⁺. To hold the host at $`E`$ vs Li, with `muRef` 0,
hold the port at $`-E`$ against the collector.

A held current fills (or empties) the surface faster than diffusion spreads it, at high rates, and
once the surface sites run out the current has no continuation: the voltage runs away, Sand's time
for a host. `advance()` refuses there in those words, with the most a surface at its limit carries
steadily at the host's mean fill $`\bar\theta`$: a constant flux into a slab, cylinder or sphere
of depth $`R`$, sealed at its centre, makes a quasi-steady parabola in
$`\Phi = c_{\max}\int D_{\mathrm{chem}}\,\mathrm{d}\theta`$ (the chemical diffusivity below), $`\Phi_s - \bar\Phi = qR/(d+2)`$
($`d`$ = 1, 2, 3), so $`q_{\max} \approx (d+2)\,c_{\max}\int_{\bar\theta}^{1} D_{\mathrm{chem}}\,\mathrm{d}\theta\,/R`$:
$`(d+2)Dc_{\max}(1-\bar\theta)/R`$ for an ideal host, and less for one whose ions attract, or whose curve
has a plateau. (It takes $`\Phi(\bar\theta)`$ for the mean of $`\Phi`$, so it can be high: by up to 15% at the
currents tried on the battery demo.) A smaller current, or a cutoff voltage tested between short calls, as in the example below.
Past the limit the run still goes on from its last state at another current, 0 or turned round.

Inside, the Li⁰ hops between neighbouring sites, a mean-field lattice-gas flux with mobility
$`D c_{\mathrm{max}}\theta(1-\theta)/RT`$: Fick's law exactly for a lattice gas, and in general a
chemical diffusivity $`D\,\theta(1-\theta)\,\mathrm{d}\zeta/\mathrm{d}\theta`$ (Darken's; test/host.test.js
holds the finite Warburg forms with it). $`D`$ is the dilute-limit coefficient, as everywhere.
For an ideal-solution curve, $`E = E^\circ - (RT/(zF))\ln(x/(1-x))`$, the chemical diffusivity is
$`D`$ itself at every filling. (A host modelled as an ion and its carrier, each at constant mobility,
gives $`D/(1-x)`$ there, and an ambipolar mix with the carrier's $`D`$; here the electrons are ohmic and
the Li⁰ neutral, so there is no ambipolar term.)

A host that only stores what comes in, filling at a constant current through its port, has no
steady state: `advance()` it from a state. At no current it has one per state of charge, and a
steady solve from a state at `I: 0` keeps the charge it holds, so in a titration (GITT) each rest's
OCV is `dev.solve({ from: pulse, I: { electrolyte: 0 } })` after the pulse's `advance()`, with no
need to wait out the relaxation. (A cold solve with the port's current held keeps the region's
`c0`, and warns `cold.sealed`.) In a sphere, `geometry: { type: 'spherical', r0: 0 }`, the centre
is a contact left out (sealed), and the collector and the port both sit at the surface; there a
terminal's current is a total through the shell, in A, not A/m².

A host belongs with [conductor regions](definition.md#materials) more than with the other
statistics here. Both are conductors with no $`\phi`$ of their own:
- **A metal** is the one-carrier case: its Fermi level is its only unknown.
- **An insertion host** adds the neutral combination: only its potential sets the composition.

Not yet (ROADMAP.md, "src hosts"): several inserted species sharing sites, two phases, a host's
face toward an electrolyte region, links into a host, a carrier with statistics of its own (a
semiconducting host), and a general mixed conductor with more mobile species, which needs fully
populated mutual capacitance and conductance matrices.

## Transport with non-ideal statistics

The flux law is $`N = -(D c/RT)\nabla\bar\mu`$ for every model. Writing $`\ln(c/c_{\mathrm{ref}}) = \zeta - \mathrm{ex}`$
with the excess $`\mathrm{ex} = \zeta - \ln(c/c_{\mathrm{ref}})`$ (zero for ideal statistics), the
excess acts like an extra potential. The Scharfetter–Gummel flux keeps its form with
$`\Delta = z\Delta\hat\phi + \Delta\mathrm{ex}`$ (see [numerics](numerics.md#fluxes)), so it's still
exactly zero at equilibrium. It's second-order accurate in the cell size (and exact for a single
diffusing species on a lattice with no field along it: neutral, or where $`\phi`$ is level), not
exact on any grid as Boltzmann carriers' flux is: in a degenerate band, 1–3% per cell at moderate
drifts, up to 11% ([numerics](numerics.md#fluxes)).

Reaction rates keep their concentration-based prefactors (mass action in $`c`$, and
$`c/c_{\mathrm{ref}}`$ in the Butler–Volmer forms), while the driving force is always the affinity
from $`\bar\mu`$. So equilibrium is exact for any statistics, and only the kinetics away from it
depend on that choice of prefactor ([device](definition.md#bulk-reactions)). A host's insertion is
the one exception, in the activity of its Li⁰ ([above](#insertion-hosts)).

Each species moves down its own $`\bar\mu`$. Cross-species transport is Maxwell–Stefan's
([device](definition.md#materials)), under ideal statistics only so far. Note that $`K`$ itself can
already be non-diagonal, e.g. on a shared lattice.

## Example: a lithium host against its OCV

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';

const T = 298.15, RT = GAS_CONSTANT * T, cMax = 30000;
const x = [0.05, 0.2, 0.4, 0.6, 0.8, 0.95];
const E = x.map((v) => 0.4 - (RT / FARADAY) * Math.log(v / (1 - v))); // an ideal-solution OCV, V vs Li

const dev = compile({
  T,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: {
    host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-14, mu0: 0, cMax, ocv: { x, E, muRef: 0 } } } },
  },
  regions: [{ name: 'host', material: 'host', length: 1e-6, c0: { Li: 0.5 * cMax }, grid: { hmin: 1e-9, hmax: 50e-9 } }],
  // electrons from a current collector on the right; the left end sealed (no contact)
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: 0 } },
  // Li⁺ from a lithium reference, via an electrolyte, into the host's first 2 nm
  ports: {
    electrolyte: { region: 'host', window: [0, 2e-9], terminal: 'Li+', area: 1 / 2e-9, V: -0.4, reactions: [{ equation: 'Li+ + e- = Li', k0: 1e-2 }] }, // any rate does: the solves below rest at equilibrium
  },
});
let r = dev.solve();
for (const vsLi of [0.5, 0.4, 0.3]) {
  r = dev.solve({ from: r, V: { electrolyte: -vsLi } }); // +μ_Li/F against the collector: −E vs Li
  console.log(`E = ${vsLi} V: x = ${(r.c.Li[r.x.length >> 1] / cMax).toFixed(4)}`); // => 0.0200, 0.5000, 0.9800
}
```
