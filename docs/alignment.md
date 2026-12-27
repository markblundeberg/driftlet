# Band alignment from vacuum levels

driftlet never decides how levels line up across an interface. Each interface's alignment is
its own physical property, and you give it explicitly (see [conventions](conventions.md)). But
sometimes vacuum-level reasoning is the only estimate available, and it's a useful worked
reference. This page sets it out as one recipe with two ingredients, and lists what it
assumes.

**Before reaching for it,** ask whether you need an alignment at all. If only macroscopic,
bulk-neutral behaviour matters, a `phi: 'uncharged'` interface (a Donnan face) makes the alignment
drop out, and none is needed: 2.0 refuses one given there.

## The recipe: an anchor and an offset per material

Every vacuum-level number in the literature describes **one material against vacuum**. It
picks a level inside the material (the **anchor**) and says how far above that level, in
electron energy, the vacuum level just outside the surface lies (the **offset**). In
driftlet's voltage units ($`V = -E/e`$ for electrons):

```math
V_{\mathrm{vac}} = V_{\mathrm{anchor}} - \mathtt{offset}
```

| Quantity | Anchor | Offset |
|---|---|---|
| electron affinity $`\chi`$ | conduction band = the e⁻ standard level | $`\chi`$ |
| ionisation energy | valence band = the h⁺ standard level | $`\chi + E_g`$ |
| work function W | Fermi level | W |
| Trasatti's absolute SHE, ≈ 4.44 V | the SHE level of a solution | 4.44 V |
| surface potential $`\chi_s`$ | the inner potential $`\phi`$ | $`\chi_s`$ |

Two materials are then aligned by **assuming their vacuum levels coincide** across the
interface. That assumption is the whole heuristic: Anderson's rule, the Schottky–Mott rule, a
gate's flat-band voltage and the pzc estimate are all this one recipe applied to different
pairs. It can combine any pair, for example a semiconductor (electron affinity) against an
aqueous electrolyte (absolute SHE).

### The anchors in driftlet

An anchor has to be a level that driftlet knows in terms of a material's $`\phi`$:

- **A charged species' standard level**, $`V^\circ_i = \phi + \mu^\circ_i/(z_i F)`$. For e⁻ and h⁺
  these are the band edges, which are electronic levels. For an ion, $`V^\circ_i`$ is simply that
  ion's standard level: a fixed offset from $`\phi`$, not by itself the level of any electrons.
- **The SHE level**, the electronic level of the standard hydrogen electrode in a solution:

  ```math
  V^\circ_{\mathrm{e}^-}(\mathrm{SHE}) = \phi + (\mu^\circ_{\mathrm{H}^+} - \tfrac{1}{2} \mu^\circ_{\mathrm{H}_2}) / F
  ```

  As an anchor this is `'H+'` (its standard level $`\phi + \mu^\circ_{\mathrm{H}^+}/F`$), with the H₂
  term folded into the offset: Trasatti's value becomes
  `{ anchor: 'H+', offset: 4.44 + μ°_H₂/(2F) }`. On the usual conventions
  ($`\mu^\circ_{\mathrm{H}_2} = 0`$ for the element in its standard state, and
  $`\mu^\circ_{\mathrm{H}^+} = 0`$ so that $`E^\circ(\mathrm{SHE}) = 0`$, as in the library's
  `aqueous()`), that's just offset 4.44 V. Trasatti's 4.44 V then works exactly like a
  semiconductor's electron affinity, with the SHE level in place of the conduction band. It needs
  H⁺ among the material's species (the helper refuses it otherwise, naming `aqueous([..., 'H+'])`).
  Other half-reactions could be used as anchors in principle, but each brings its own conventions
  (the neutral element's $`\mu`$, $`E^\circ(\mathrm{SHE}) = 0`$), so they're not offered as shortcuts
  here.
- **The Fermi level** of a metal, the proper reference for a work function. It's taken by
  `vacuumZeroCharge`, for a contact or a conductor region's face (below); `vacuumDipole` refuses a
  conductor, which has no $`\phi`$. A semiconductor's Fermi level moves with doping and bias, so its
  work function isn't a material constant: use its electron affinity instead.
- **$`\phi`$ itself** (`'phi'`), with a surface potential as the offset. That's discouraged, since
  $`\phi`$ is bookkeeping: its value inside a material depends on how that material's $`\mu^\circ`$ were
  anchored, and surface potentials are not measurable on their own. If you have settled that
  bookkeeping to your own satisfaction, it's available.

## In the API

The recipe lives in `driftlet/kit`, as helpers that read a definition's library (its pieces merged)
and return the value to put in it. The definition itself only takes the result (a `dipole` or a
`zeroCharge`), so what a device assumes stays visible in it.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor, vacuumDipole } from 'driftlet/kit';

// GaAs | Al₀.₃Ga₀.₇As: electron affinities on the e⁻ standard level (the conduction band)
const alloy = semiconductor('GaAs', { material: 'AlGaAs' });
alloy.materials.AlGaAs.species['h+'].mu0 = units.eV(1.798); // its gap (μ°_e⁻ stays 0)
const def = {
  T: 300,
  library: [semiconductor('GaAs'), alloy],
  regions: [
    { name: 'well', material: 'GaAs', length: units.um(0.5), donors: units.perCm3(1e16) },
    { name: 'barrier', material: 'AlGaAs', length: units.um(0.5), donors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
};
const dipole = vacuumDipole(def, { material: 'GaAs', anchor: 'e-', offset: 4.07 }, { material: 'AlGaAs', anchor: 'e-', offset: 3.8 });
def.interfaces = { 'well|barrier': { dipole } };
const r = compile(def).solve(), g = r.region.indexOf(1); // the barrier's first node, at the face
const Ec = (k) => -r.Vstd['e-'][k], Ev = (k) => -r.Vstd['h+'][k]; // eV
console.log(dipole.toFixed(2), (Ec(g) - Ec(g - 1)).toFixed(2), (Ev(g - 1) - Ev(g)).toFixed(3)); // => -0.27, 0.27, 0.104 (ΔE_c = χ_L − χ_R; ΔE_v from the gaps)
```

(The usual estimate for this pair is 62% of the gaps' difference, 0.23 eV, as
[data.md's alloy](data.md#alloys-and-other-materials-from-these) has it: affinities miss by tens of meV here.)

`vacuumDipole` gives $`\phi_R - \phi_L = (V_{\mathrm{vac}} - \phi)_L - (V_{\mathrm{vac}} - \phi)_R`$,
each side's $`V_{\mathrm{vac}} - \phi`$ coming from its anchor and offset (`vacuumLevel` gives one
side's). Its two sides are the face's, left then right as the regions run: given the other way
round, the dipole changes sign, and nothing can tell, since the helper doesn't know which face
it's for.

Where a conductor meets a material, the conductor's side is its work function W from its Fermi
level, and `vacuumZeroCharge(def, W, inside)` gives the `zeroCharge`
($`V_F - \phi_{\mathrm{edge}}`$ at zero charge), $`W + (V_{\mathrm{vac}} - \phi)_{\mathrm{inside}}`$,
which is $`W - \chi - \mu^\circ_{\mathrm{e}^-}/F`$ against an electron affinity. It goes where a
`zeroCharge` goes: a contact's pinned plate or capacitor, or the capacitor at a conductor region's
face. A metal against a semiconductor that passes carriers (a Schottky diode) is a contact in 2.0,
since a conductor region's carrier doesn't cross its face:

```js
import { compile, units, GAS_CONSTANT, FARADAY } from 'driftlet';
import { ohmic, semiconductor, vacuumZeroCharge } from 'driftlet/kit';

// Au | n-Si: a work function against silicon's electron affinity
const def = {
  T: 300,
  library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: units.um(2), donors: units.perCm3(1e16) }],
  grid: { hmin: units.nm(1), hmax: units.nm(40) },
};
const zeroCharge = vacuumZeroCharge(def, 4.75, { material: 'Si', anchor: 'e-', offset: 4.05 }); // W − χ
def.contacts = {
  left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: { type: 'pinned', zeroCharge } },
  right: ohmic({ V: 0 }),
};
const r = compile(def).solve(), VT = (GAS_CONSTANT * 300) / FARADAY;
const Nc = def.library[0].materials.Si.species['e-'].cRef;
console.log(zeroCharge.toFixed(2), (r.c['e-'][0] / (Nc * Math.exp(-zeroCharge / VT))).toFixed(4)); // => 0.70, 1.0000 (n at the metal is N_c·e^−φ_B/kT)
```

## Pairwise examples

**Semiconductor heterojunction (Anderson's rule).** Electron affinities on both sides,
`{ material, anchor: 'e-', offset: χ }`, give $`\Delta E_c = \chi_L - \chi_R`$ (the first example).
The valence-band offset then follows from the two gaps, already in your holes' $`\mu^\circ`$.
Ionisation energies on `'h+'` give the same thing from the other band.

**Metal | semiconductor (Schottky–Mott).** Work function against electron affinity gives the
n-type barrier $`\phi_B = W - \chi`$. With the metal as a contact, a pinned law
`phi: { type: 'pinned', zeroCharge: vacuumZeroCharge(def, W, { material, anchor: 'e-', offset: χ }) }`
puts the semiconductor's surface electron density at $`N_c e^{-\phi_B/kT}`$ (the second example);
give the carriers `velocity` links for thermionic emission ([contacts](terminals.md#contacts)). With the
metal as a region, the face is `capacitance: { C, zeroCharge }` with the same `zeroCharge`, and no
carrier crosses it: that's the gate below, not a diode.

**Gate | semiconductor (flat band).** The same with a capacitor, `capacitance: { C, zeroCharge }`.
Its `zeroCharge` is the anchor-level form of the textbook $`V_{\mathrm{FB}} = (W_g - W_s)/e`$, which
refers to the semiconductor's bulk Fermi level instead
([conventions](conventions.md#contacts-and-terminals) has $`V_{\mathrm{FB}} = \mathtt{zeroCharge} + \phi_{\mathrm{bulk}}`$,
run). Fixed charge in a real insulator shifts flat band further.

**Metal | gap | metal (a Kelvin probe).** Two metals joined by a wire charge each other until their Fermi
levels agree, and the vibrating probe nulls that charge with the difference of their work functions. The
metals are regions, the gap an empty material, and each face's `zeroCharge` its metal's W (the gap's
vacuum level is its φ):

```js
import { compile, units, EPS0 } from 'driftlet';
import { ohmic, metal } from 'driftlet/kit';

const W = { Au: 5.1, Zn: 4.3 }, gap = units.um(1), plate = (zeroCharge) => ({ capacitance: { C: 10, zeroCharge } });
const dev = compile({
  T: 300, library: [metal('Au'), metal('Zn')], materials: { vacuum: { epsr: 1, species: {} } },
  regions: [{ name: 'probe', material: 'Au', length: gap }, { name: 'gap', material: 'vacuum', length: gap }, { name: 'sample', material: 'Zn', length: gap }],
  interfaces: { 'probe|gap': plate(W.Au), 'gap|sample': plate(W.Zn) }, // C: far above the gap's own ε₀/d, so that it drops nothing
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
});
const charge = (V) => 1e6 * dev.solve({ V: { left: V } }).electrodes['probe|gap'].charge; // µC/m²
console.log(charge(0).toFixed(3), (-1e6 * EPS0 * (W.Au - W.Zn) / gap).toFixed(3), Math.abs(charge(W.Au - W.Zn)) < 1e-6); // => -7.083, -7.083, true
```

**Metal | electrolyte (potential of zero charge).** Work function against the absolute SHE gives
$`\mathrm{pzc} \approx W/e - 4.44\,\mathrm{V}`$ on the SHE scale (on the usual conventions above):
`zeroCharge: vacuumZeroCharge(def, W, { material: 'water', anchor: 'H+', offset: 4.44 })`, 0.66 V
for W = 5.1 V.

**Semiconductor | electrolyte.** Electron affinity against the absolute SHE places the band edges on
the SHE scale, $`E_c \approx -(\chi - 4.44)\,\mathrm{eV}`$ relative to SHE: the usual
photoelectrochemistry estimate. For silicon on the left of the water:

```js
import { compile, units } from 'driftlet';
import { ohmic, bath, semiconductor, aqueous, vacuumDipole, level, SHE } from 'driftlet/kit';

const T = 298.15; // the ions' temperature: silicon's data are moved to it
const def = {
  T,
  library: [semiconductor('Si', { T }), aqueous(['H+', 'Cl-'])], // the anchor needs H⁺ among the species
  regions: [
    { name: 'si', material: 'Si', length: units.um(1), donors: units.perCm3(1e16) },
    { name: 'sol', material: 'water', length: units.um(1) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: bath({ 'H+': 100, 'Cl-': 100 }, { reference: 'H+', V: 0 }) },
  grid: { hmin: units.nm(0.2), hmax: units.nm(20) },
};
const dipole = vacuumDipole(def, { material: 'Si', anchor: 'e-', offset: 4.05 }, { material: 'water', anchor: 'H+', offset: 4.44 });
def.interfaces = { 'si|sol': { dipole } };
const r = compile(def).solve(), g = r.region.indexOf(1);
const EcVsSHE = -(r.Vstd['e-'][g - 1] - level(r, SHE, { standard: true })[g]); // E_c above SHE at the face, eV: 4.44 − χ
console.log(dipole.toFixed(2), EcVsSHE.toFixed(2)); // => 0.39, 0.39
```

**Solvent | solvent.** Each solvent's own absolute-SHE-type value (its Trasatti-type offset)
aligns them, exactly as Anderson's rule aligns two semiconductors.

## What the heuristic assumes, and where it fails

1. **The vacuum level runs continuously through the interface.** In reality, the interface
   forms its own dipole (charge transfer, bonding, solvent orientation, adsorbates) beyond
   what the two free surfaces imply.
2. **Surface quantities are properties of the material.** They aren't: W, $`\chi`$ and 4.44 V are
   barrier heights of particular surfaces, and change with termination, adsorbates and
   preparation. The 4.44 V is itself the work function of a hydrogen electrode, not a
   universal zero.
3. **Alignments add up transitively** around any set of materials, and are uniform along each
   interface.

At covalent interfaces (common semiconductors, most metal–semiconductor contacts), measured
alignments often depart substantially from these rules, and Fermi-level pinning is common.
Ionic materials tend to follow them better. At metal–solution interfaces, the neglected
metal–solvent terms (orientation, chemisorption) are often a few tenths of a volt.
Whenever a measured offset, barrier, flat-band voltage or pzc exists, use it instead:
`step` and `dipole` take measured values directly, `zeroCharge` a flat-band voltage less the
semiconductor's φ in its bulk (`r.phi`), and a pzc measured against a reference electrode goes in as `zeroCharge: { E, vs: { equation, fixed, at } }`
([faces next to a conductor](faces.md#faces-next-to-a-conductor)).
