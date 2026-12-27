# Data library

`driftlet/kit` carries a small library of bulk properties, each with its source, so a demo can
start from vetted numbers. It's kept small on purpose, because a wrong library number is worse
than a wrong demo number. Each piece is plain data for a definition's `library`, stamped with
the temperature its numbers are for; a device at another temperature refuses it.

The library holds **bulk properties only**. How levels line up at an interface, a surface's
work function, a pzc and rate constants all belong to a particular interface or surface, so
you give them yourself (see [conventions](conventions.md)).

## Aqueous ions, 25 °C (and 0–50 °C)

`aqueous(names, { epsr, material, T, D })` returns water holding the named ions, as a library piece:
each ion a species with $`c_{\mathrm{ref}}`$ = 1000 mol/m³ (1 M), and the material `water` with its D
and $`\mu^\circ`$. `epsr` defaults to water's 78.30 at 25 °C (Malmberg and Maryott 1956); `epsr: 0`
makes the solution strictly neutral, for macroscopic models without double layers. The data are in
`IONS`, and $`\mu^\circ`$ of liquid water is `H2O` (−237.129 kJ/mol), for reactions such as
H₂O ⇌ H⁺ + OH⁻. What the table implies, read straight from it:

```js
import { FARADAY, GAS_CONSTANT } from 'driftlet';
import { IONS, H2O } from 'driftlet/kit';

const RT = GAS_CONSTANT * 298.15, mu = (ion) => IONS[ion].mu0;
const Kw = Math.exp(-(mu('H+') + mu('OH-') - H2O) / RT); // c_ref 1 M
console.log(Kw.toExponential(3), (1000 * Math.sqrt(Kw)).toExponential(4)); // => 1.011e-14, 1.0055e-4 (K_w; each ion in neutral water, mol/m³)
const AgCl = -109.789e3; // AgCl(s), Wagman et al.
console.log((-(mu('Cl-') - AgCl) / FARADAY).toFixed(4), Math.exp(-(mu('Ag+') + mu('Cl-') - AgCl) / RT).toExponential(2)); // => 0.2222, 1.77e-10 (E° of AgCl/Ag; K_sp)
console.log(((mu('Fe3+') - mu('Fe2+')) / FARADAY).toFixed(3), (mu('Fe2+') / (2 * FARADAY)).toFixed(2)); // => 0.769, -0.41 (E° of Fe³⁺/Fe²⁺ and Fe²⁺/Fe)
// The electrochemical series, E° of M^z+ + z e- = M(s) from the ion's μ° alone (the CRC's: −3.0401, −2.71, −2.931, 0.7996, 0.3419, −0.7618 V)
console.log(['Li+', 'Na+', 'K+', 'Ag+', 'Cu2+', 'Zn2+'].map((i) => (mu(i) / (IONS[i].z * FARADAY)).toFixed(3)).join(', ')); // => -3.040, -2.714, -2.936, 0.799, 0.339, -0.762
```

So $`K_w`$ = 1.011e-14 at 25 °C (pK_w 13.995): neutral water holds 1.0055e-4 mol/m³ of each ion,
which a bath with that reaction should hold too.

The table is at 25 °C, and its data follow the temperature from 273.15 to 323.15 K (0 to 50 °C): `aqueous(names, { T })`
gives them at T, and a piece made without a `T` takes the device's when it's compiled, each number still the table's
moving and each you gave, changed or added staying as written (`data.own` lists them, so one that happens to equal the
table's at some temperature stays too). Liquid water's own μ°, `fixed: { H2O }`, goes with
its ions, however their piece was made: the 25 °C value is read as the device's `T`'s.
`dev.edit({ T })` moves every piece that was at the device's `T`, made with one or not. A μ° of your own that isn't 0 (a dissolved
gas's) was worked out at one temperature: with one in it, or in a piece of yours beside it for the same material, a piece moves
by 2 K at most, and further on it's refused until you give that μ° at the new T, with `mu0T: T` beside it. Ions' numbers copied
into a material of your own, or put a step above, stay 25 °C's (`definition.mu0T` says so where they matter): write a membrane or a pore as
`aqueous(names, { material: 'membrane', D })`, which follows.
Read a piece's numbers in a formula of your own only from one made at that `T`.
- each D by Stokes–Einstein, $`D\eta/T`$ held at its 25 °C value. Water's viscosity comes from
  Korson, Drost-Hansen and Millero's fit (J. Phys. Chem. 73, 34, 1969), within 0.1% of IAPWS 2008
  from 0 to 45 °C. Against Boudreau's fits to the measured D (*Diagenetic Models*, 1997, from data
  at 0, 18 and 25 °C, each read as a ratio to its own 25 °C value), it is within 3% at 0 °C for
  Na⁺, Cl⁻ and SO₄²⁻, and 2–3% low at 18 °C; on the same table and formula, measured in driftlet 1.26.0, it was also
  within 3% at 0 °C for Ag⁺, Cu²⁺, Zn²⁺ and Fe²⁺, and 6–8% off for K⁺, NO₃⁻ (low) and Li⁺ (high) (not
  re-run here). Near 25 °C that is 2.6% per kelvin; 37 °C's D are 1.34 times 25 °C's. It runs low
  when cold (the Walden product λ°η of simple ions rises as water cools), and probably a few per
  cent high above 25 °C, where the fits stop. KCl's conductivity standards suggest about 9% high at
  50 °C ([against experiment](experiments.md)). For better, give your own `D` at T.
  H⁺ and OH⁻ move by proton hopping, which viscosity doesn't scale: theirs follow Boudreau's straight lines, 1.67% and
  2.05% of 25 °C's value per kelvin (read from the marelac package's table of them). PHREEQC's law for the two
  (phreeqc.dat, 2024) is within 1% of H⁺'s from 0 to 50 °C, and within 3% of OH⁻'s from 10 °C, 8% at 0 °C.
  `D` replaces any ion's D, at any `T` (from a limiting conductivity λ° at T,
  $`D = RT\lambda^\circ/(z^2F^2)`$ with λ° per mole of the ion, or $`D = RT\lambda^\circ/(|z|F^2)`$ with λ°
  per equivalent, as a table of ½Cu²⁺ gives it; S·m²/mol, 10⁻⁴ times S·cm²/mol).
- ε by Malmberg and Maryott's fit, scaled to 78.30 at 25 °C: 74.15 at 37 °C, 87.74 at 0 °C. A
  given `epsr` is kept.

- μ° from standard enthalpies of formation, with a constant formation heat capacity for H₂O(l),
  OH⁻, Cl⁻ and AgCl(s). For each species, let $`T_0`$ be 298.15 K, $`G_0`$ and $`H_0`$ its standard Gibbs
  energy and enthalpy of formation there, and $`\Delta_{\mathrm{f}} C_p^\circ`$ its heat capacity of
  formation on the same scale. The kit integrates $`dG^\circ/dT = -S^\circ`$ at standard pressure.

```math
\mu^\circ(T) = G_0 + \frac{T - T_0}{T_0}(G_0-H_0)
    + \Delta_{\mathrm{f}} C_p^\circ \left[T-T_0 - T\ln(T/T_0)\right].
```

The enthalpies and heat capacities come from Wagman et al., with the corrected nitrate enthalpy
(−207.36 kJ/mol). At 25 °C the calculation returns the tabulated values exactly.
[Wagman et al.](https://srd.nist.gov/JPCRD/jpcrdS2Vol11.pdf),
[Maribo-Mogensen, Table 4.4](https://backend.orbit.dtu.dk/ws/portalfiles/portal/101067804/Bj_rn_Maribo_Mogensen_978_87_93054_40_0_web.pdf#page=91).

Water's $`K_w`$ is within 3% of IAPWS over 0–50 °C (about 0.007 pH units for neutral water), and
Ag/AgCl's standard potential is within 0.25 mV of Bates and Bower's fit with hydrogen at 1 bar.
H⁺ and H₂(g) have zero formation quantities at every T by convention. The standard hydrogen
electrode is 0 V on the SHE scale at every T, so $`V-\phi`$ measures how other couples move against
it. [IAPWS R11-24](https://iapws.org/public/documents/5pjeC/Kw-2024.pdf),
[Bates and Bower, Eq. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4862806/),
[IUPAC Gold Book](https://goldbook.iupac.org/terms/view/S05917.html).

Among a reaction's `fixed`, liquid water's and silver chloride's μ° go with the ions (`H2O`, `H2O(l)`, `AgCl`, `AgCl(s)`, and `H2O / 2` under any name):
the table's 25 °C number, the kit's or one typed within 100 J/mol of it, is read at the device's T, by `level()` and `traces()`
too. Any other solid's or gas's stays as you wrote it, so at another T give its own there (PbO₂'s, say: left at 25 °C's, it
bends a warm battery's voltage). `waterMu0(T)` and `agAgCl(T).fixed` give the two at a T. The kit electrode `AgAgCl` used
as a reference reads at the device's temperature in this range. Its fields, `IONS` and the number `H2O` give the 25 °C values.

The aqueous material carries both `T` and `mu0T: T`. A device at a different temperature moves them to
its own where the piece was made without a `T`, and refuses the material where it was given one. Custom data with `mu0T` different from the device's T still
warn (`definition.mu0T`) where a reaction reads the material's net μ° or a species crosses to a
different material with a different μ°. Where the μ° cancel, as for channels and pumps transferring
ions between compartments of the same water, there is no warning.

| Ion | z | D (10⁻⁹ m²/s) | $`\mu^\circ`$ (kJ/mol) |
|---|---|---|---|
| H+ | +1 | 9.311 | 0 |
| Li+ | +1 | 1.029 | −293.31 |
| Na+ | +1 | 1.334 | −261.905 |
| K+ | +1 | 1.957 | −283.27 |
| Ag+ | +1 | 1.648 | 77.107 |
| Cu2+ | +2 | 0.714 | 65.49 |
| Zn2+ | +2 | 0.703 | −147.06 |
| Fe2+ | +2 | 0.719 | −78.9 |
| Fe3+ | +3 | 0.604 | −4.7 |
| OH- | −1 | 5.273 | −157.244 |
| Cl- | −1 | 2.032 | −131.228 |
| NO3- | −1 | 1.902 | −111.25 |
| SO42- | −2 | 1.065 | −744.53 |
| ClO4- | −1 | 1.792 | −8.52 |

`aqueous` takes an ion of two charges or three written `SO4--`, `SO4-2`, `SO4^2-` or `SO₄²⁻` too, and names it as you did.

- **D**: diffusivities at infinite dilution, from the CRC Handbook of Chemistry and Physics
  (97th ed., 2016), "Ionic Conductivity and Diffusion at Infinite Dilution" (P. Vanýsek, pp.
  5-75–5-76), whose conductivities are per equivalent (½Cu²⁺); by Nernst–Einstein the table
  reproduces them to 0.07%. They're limiting values, so at real concentrations ions move slower:
  at 1 M, KCl conducts about 25% below its limiting value, so a supporting electrolyte's
  resistance comes out that much low.
- **$`\mu^\circ`$**: standard Gibbs energies of formation, from Wagman et al., "The NBS tables of
  chemical thermodynamic properties" (J. Phys. Chem. Ref. Data 11, Suppl. 2, 1982; NO₃⁻'s is the
  value as corrected since, where the 1982 row prints −108.74 kJ/mol: see the tables' erratum,
  J. Phys. Chem. Ref. Data, 1989, [doi:10.1063/1.555845](https://doi.org/10.1063/1.555845)), on the usual
  table convention: $`\Delta_{\mathrm{f}} G^\circ(\mathrm{H}^+) = 0`$ and elements in their standard
  states at 0. With these $`\mu^\circ`$, the electronic level of a standard hydrogen electrode in
  the solution is $`\phi`$ itself (see [conventions](conventions.md)), so $`V - \phi`$ reads against
  SHE. They reproduce the electrochemical series to within 0.01 V (the example above).
- **Silver chloride**, for the `AgAgCl` reference electrode: $`\mu^\circ`$ = −109.789 kJ/mol, the
  same tables' $`\Delta_{\mathrm{f}} G^\circ`$ of AgCl(s). With the library's Cl⁻ it gives
  $`E^\circ(\mathrm{AgCl/Ag})`$ = 0.2222 V (tables list 0.2223), and with its Ag⁺ a solubility
  product of 1.77 × 10⁻¹⁰. In an ideal solution: a real electrode in 0.5 M KCl sits about 10 mV
  higher, by Cl⁻'s activity coefficient.
- **Standard state**: the tables use 1 mol/kg, and the library uses 1 M. In dilute water at 25 °C
  they differ by 0.3%, about 7 J/mol in $`\mu^\circ`$.
- **Iron**: Fe²⁺'s $`\Delta_{\mathrm{f}} G^\circ`$ gives $`E^\circ(\mathrm{Fe}^{2+}/\mathrm{Fe})`$ =
  −0.41 V, where the CRC series lists −0.447 V; sources disagree on iron. The difference between
  Fe³⁺ and Fe²⁺ gives $`E^\circ(\mathrm{Fe}^{3+}/\mathrm{Fe}^{2+})`$ = 0.769 V, against the
  tabulated 0.771 V, which is what a Fe³⁺/Fe²⁺ redox demo needs.

## Semiconductors, 300 K and other temperatures

`semiconductor(name, { material, T })` returns electrons `e-` and holes `h+` and the material:
$`c_{\mathrm{ref}} = N_c`$ and $`N_v`$, D from the mobilities by the Einstein relation at T,
$`\mu^\circ_{\mathrm{e}^-} = 0`$ (so $`\phi`$ sits at the conduction band) and
$`\mu^\circ_{\mathrm{h}^+} = E_g \cdot F`$. The table is for 300 K, the default; `T` (150 to 500 K)
moves it as [below](#at-other-temperatures). Statistics are ideal (Boltzmann); add Fermi–Dirac
statistics to the material for degenerate doping. The data are in `SEMICONDUCTORS`, in the
source's units (cm⁻³, cm²/(V·s), eV), each entry with its `source`. In the material they're in SI:
$`N_c`$ and $`N_v`$ are the `cRef` of e⁻ and h⁺ in mol/m³, at `materials.Si.species['e-'].cRef` and
`['h+'].cRef` (the `species` list carries only names and charges).

**The data follow the device's `T`.** A piece made without a `T` takes the device's when it's compiled (150 to
500 K): its gap, $`N_c`$, $`N_v`$ and D are then that temperature's, but for any you changed. One made at a `T` keeps
it, as `materials.Si.T`, and a device at another temperature refuses it, naming the call that makes the material at the device's:
`DefinitionError: materials.Si: its data are for 300 K and the device is at 350 K: make the material
at 350 K (semiconductor('Si', { T: 350 }) …`. A formula of yours that reads a piece's numbers wants one made at the
device's `T`. A material written by hand has no `T` and is taken as written.

To move a device to another temperature, edit its `T`, and carry a state over as a warm start:

```js nocheck
const hot = dev.edit({ T: 350 });
const r350 = hot.solve({ from: hot.carry(r300) });
```

A material with a `trap()` in it is remade in the same edit, `'materials/Si'` from `trap(semiconductor('Si', { T }), …)`: the
trap's level was worked out at its material's `T`. One holding any other μ° of your own is too.

| | $`\varepsilon_r`$ | $`E_g`$ (eV) | $`\chi`$ (eV) | $`N_c`$ (cm⁻³) | $`N_v`$ (cm⁻³) | $`\mu_n`$ (cm²/(V·s)) | $`\mu_p`$ (cm²/(V·s)) |
|---|---|---|---|---|---|---|---|
| Si | 11.9 | 1.1242 | 4.05 | 2.86 × 10¹⁹ | 3.10 × 10¹⁹ | 1500 | 450 |
| Ge | 16.0 | 0.66 | 4.0 | 1.04 × 10¹⁹ | 6.0 × 10¹⁸ | 3900 | 1900 |
| GaAs | 13.1 | 1.424 | 4.07 | 4.7 × 10¹⁷ | 7.0 × 10¹⁸ | 8500 | 400 |

- Sources: silicon's $`N_c`$, $`N_v`$ and $`E_g`$ are one set, Green's Table I at 300 K (M. A. Green,
  J. Appl. Phys. 67, 2944, 1990). Everything else is from Sze, *Physics of Semiconductor Devices*,
  2nd ed. (1981), appendix "Properties of Ge, Si and GaAs at 300 K", via 1.x (not opened).
  The mobilities are for lightly doped material.
- **Doped silicon.** `describe(def)` cautions where a region from `semiconductor('Si')` reaches
  10¹⁷ cm⁻³ of ionized dopants and still uses a tabulated diffusivity (an author's caution, not a
  result's warning: it holds for the device, and a page that shows `r.warnings` would carry it on
  every move; and in a junction the side that sets the current may be the lighter one, below it). The check sums
  donors and acceptors because both scatter carriers. When the region specifies `fixedCharge`,
  the check uses its magnitude divided by $`F`$ as an estimate. Supply a doping-specific $`D = \mu RT/F`$
  in m²/s for each carrier with [`grade.species`](definition.md#graded-regions). A uniform layer
  can use a number and a graded layer can use a profile.
- The electron affinity $`\chi`$ (an energy, in eV) is for vacuum-level estimates with
  `vacuumDipole` (anchor `'e-'`, `offset: chi`, the same number in volts; see the
  [alignment guide](alignment.md)). It isn't used otherwise, since an alignment is never implied.
- **Silicon's intrinsic concentration**: Green's set gives $`n_i`$ = 1.074 × 10¹⁰ cm⁻³ (his
  Table I prints 1.07 × 10¹⁰). Later work puts it lower, 9.65 × 10⁹ (Altermatt et al., J. Appl.
  Phys. 93, 1598, 2003). The library keeps the band data one source's, self-consistent, rather than
  matching a quoted $`n_i`$. What follows $`n_i^2`$ carries the difference: against 9.65 × 10⁹, a
  diode's $`J_0`$ comes out 1.24 times high and a cell's open-circuit voltage 5.5 mV low. To match
  it, widen the gap by $`2kT\ln(1.074/0.965)`$ = 5.5 meV (the material's `h+` `mu0`, in J/mol). For
  Ge and GaAs, the data reproduce Sze's quoted $`n_i`$ (2.4 × 10¹³ and 1.79 × 10⁶) to within 6% and
  11% (2.26 × 10¹³ and 1.98 × 10⁶). driftlet 1.x's silicon was Sze's (1.12 eV, 2.8 × 10¹⁹ and
  1.04 × 10¹⁹ cm⁻³, $`n_i`$ = 6.7 × 10⁹): $`n_i^2`$, and a silicon diode's current with it, is 2.59 times 1.x's at the same
  bias ([migration](migration.md#5-answers-that-move-without-an-error)).

### At other temperatures

With `T`, each 300 K number moves by a standard temperature law, through the 300 K table, so that
300 K is the table exactly:

- **Silicon** follows Green's own laws through his 300 K set: $`N_c \propto T^{1.58}`$ and
  $`N_v \propto T^{1.85}`$ (his eqs. 14 and 15, within about 2% over 200–500 K), and the gap's change
  from 300 K by his Table IV: its 150–300 K quadratic fit below 300 K, its 250–415 K line
  $`1.206 - 2.73\times10^{-4}\,T`$ eV above (extrapolated past 415 K). Its $`n_i(T)`$ is within 1% of
  his Table I from 150 to 500 K, and its gap within 0.5 meV (test/graded.test.js).
- **Ge and GaAs**: the gap by Varshni's form $`E_g(T) = E_{g0} - \alpha T^2/(T + \beta)`$ (Varshni,
  Physica 34, 149, 1967), with Thurmond's parameters as tabulated by Sze (Thurmond, J. Electrochem.
  Soc. 122, 1133, 1975), only its shift from 300 K used on the table's gap; $`N_c`$ and
  $`N_v \propto T^{3/2}`$, from parabolic bands with fixed effective masses.
- **Mobilities**, by the power laws for scattering by lattice vibrations,
  $`\mu \propto T^{-\gamma}`$ (Sze, ch. 1). They are approximate and hold for lightly doped material.
  Where scattering by ionized impurities matters (heavy doping, or the cold end of the range), the real
  mobility is lower and rises less on cooling. D is then $`\mu kT/q`$ at T, so it falls more slowly
  than μ.
- **Electron affinity** $`\chi`$ and **$`\varepsilon_r`$** stay at their 300 K values.

| | $`E_{g0}`$ (eV) | $`\alpha`$ (10⁻⁴ eV/K) | $`\beta`$ (K) | Varshni at 300 K (eV) | $`\gamma_n`$ | $`\gamma_p`$ |
|---|---|---|---|---|---|---|
| Si | (Green's Table IV) | | | | 2.42 | 2.20 |
| Ge | 0.7437 | 4.774 | 235 | 0.6634 | 1.66 | 2.33 |
| GaAs | 1.519 | 5.405 | 204 | 1.4225 | 1.0 | 2.1 |

Silicon's $`\gamma_n`$ and $`\gamma_p`$ are the "Compilation" row of Green's Table VI (200–300 K,
Jacoboni et al.'s), not the 2.5 he assigns to each. From the 300 K mobilities above they give 436 and
146 cm²/Vs at 500 K, 7% above his Table VII (408 ± 39 and 137 ± 23), within its uncertainty.

Outside 150–500 K the call is refused: the fits and the lattice-limited mobilities are not meant for
the cold, where impurities and freeze-out take over. With these laws, silicon's $`n_i`$ grows 8.3%
per kelvin near room temperature ($`\mathrm{d}\ln n_i/\mathrm{d}T`$). A silicon cell's open-circuit
voltage falls 2.29 mV/K at 300 K, which is Green's
$`\mathrm{d}V_{oc}/\mathrm{d}T = -(E_{g0}/q - V_{oc} + \gamma kT/q)/T`$ (Prog. Photovolt. 11, 333, 2003)
with $`E_{g0}`$ = 1.206 eV, the gap extrapolated linearly to 0 K. The two sides' saturation currents
give a weighted γ of 2.085, from $`N_c N_v \propto T^{3.43}`$ and the minority carriers'
$`D \propto T^{-1.42}`$ in the base and $`T^{-1.2}`$ in the emitter. Taking out the simulated
short-circuit current's small temperature drift gives γ = 2.094. [Validation test](../test/data.test.js)

```js
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// A 200 µm p base (1e16 cm⁻³, τ = 100 µs) under a 0.3 µm n⁺ emitter, lit uniformly.
const NA = units.perCm3(1e16), tau = 100e-6;
const Voc = (T) => compile({
  T,
  library: [semiconductor('Si', { T })],
  regions: [
    { name: 'emitter', material: 'Si', length: units.um(0.3), donors: units.perCm3(1e19) },
    { name: 'base', material: 'Si', length: units.um(200), acceptors: NA },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (tau * NA) } }],
  light: { lamp: { material: 'Si', rate: 20 } }, // mol/(m³·s) of pairs
  grid: { hmin: units.nm(1), hmax: units.um(2) },
}).solve({ I: { right: 0 } }).terminals.right.V; // open circuit
const V = Voc(300), slope = (Voc(305) - Voc(295)) / 10, VT = (GAS_CONSTANT * 300) / FARADAY;
const green = (gamma) => -(1.206 - V + gamma * VT) / 300;
console.log(V.toFixed(3), (1e3 * slope).toFixed(2), (1e3 * green(2.085)).toFixed(2)); // => 0.573, -2.29, -2.29 (V_oc in V, then mV/K: the run's, Green's)
```

**A diode's saturation current** follows from these laws. With $`n_i^2 \propto T^m e^{-E_g/kT}`$
($`m`$ = 3.43 for silicon, 3 for Ge and GaAs) and $`D = \mu kT/q \propto T^{1-\gamma}`$ ($`\gamma`$ of the
minority carrier that dominates), a short base, $`J_0 \propto n_i^2 D/W`$, gives

```math
J_0 \propto T^{m + 1 - \gamma}\, e^{-E_g(T)/kT}, \qquad E_a = -k\,\frac{\mathrm{d}\ln J_0}{\mathrm{d}(1/T)} = E_g - T\frac{\mathrm{d}E_g}{\mathrm{d}T} + (m + 1 - \gamma)\,kT .
```

So an Arrhenius plot of $`J_0`$ doesn't read the gap. $`E_g - T\,\mathrm{d}E_g/\mathrm{d}T`$ is the
gap extrapolated linearly to 0 K, 1.206 eV for silicon at 300 K, and the prefactor adds
$`(m + 1 - \gamma)kT`$, 0.052 eV for its electrons, about 1.26 eV in all. A long base,
$`J_0 \propto n_i^2\sqrt{D/\tau}`$, has $`(1-\gamma)/2`$ in place of $`1-\gamma`$ (1.28 eV), with τ as
you give it (the library doesn't move it with T).

**Hot, lightly doped junctions disappear.** $`n_i`$ grows fast: silicon's is 5.1 × 10¹³ cm⁻³ at
450 K and 2.9 × 10¹⁴ at 500 K, germanium's 6.4 × 10¹⁵ at 450 K and 2.1 × 10¹⁶ at 500 K. Where $`n_i`$
approaches the doping, both sides go intrinsic and the junction (its built-in voltage, its
rectification) fades away. Compare $`n_i(T)`$ with the doping before reading a trend in V(T)
across that range.

### Alloys and other materials from these

A material the library lacks can start from a near relative's entry, with its own numbers put
in. For example, Al₀.₃Ga₀.₇As from GaAs: give the holes' `mu0` the alloy's gap ($`E_g F`$), and set
whatever else differs, such as the mobilities and $`N_c`$, $`N_v`$. A field you don't set keeps
GaAs's value, its electron mobility of 8500 cm²/(V·s) included. Then give each face between the
two its band offset as a `step` on e⁻, $`\Delta E_c`$ right minus left (the valence-band offset
follows from the two gaps). `semiconductor(name, { T })` moves only the named material's own data,
by its laws: numbers you put in stay as given, so at another temperature move them yourself. The
material still carries the `T` it was made at.

```js
import { compile, units, GAS_CONSTANT, FARADAY } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// The usual estimates for x = 0.3 (E_g = 1.424 + 1.247x eV, ΔE_c ≈ 0.62 ΔE_g,
// m_e = 0.067 + 0.083x); check them against your source.
const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, x = 0.3;
const gap = 1.424 + 1.247 * x, dEc = 0.62 * (gap - 1.424);
const alloy = semiconductor('GaAs', { material: 'AlGaAs', T }), m = alloy.materials.AlGaAs;
m.species['h+'] = { ...m.species['h+'], mu0: units.eV(gap) };
m.species['e-'] = {
  ...m.species['e-'],
  D: 1000e-4 * VT, // μ_n = 1000 cm²/(V·s), a rough figure
  cRef: m.species['e-'].cRef * ((0.067 + 0.083 * x) / 0.067) ** 1.5, // N_c ∝ m_e^1.5
};
// A heterojunction diode, n-AlGaAs | p-GaAs, forward biased.
const dev = compile({
  T,
  library: [semiconductor('GaAs', { T }), alloy],
  regions: [
    { name: 'n', material: 'AlGaAs', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'GaAs', length: units.um(1), acceptors: units.perCm3(1e17) },
  ],
  interfaces: { 'n|p': { step: { species: 'e-', value: units.eV(-dEc) } } }, // GaAs's conduction band is lower
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { GaAs: 1e8, AlGaAs: 1e8 } }],
});
const r = dev.solve({ V: { right: 1.0 } });
// The wider gap keeps holes out of the n side: nearly all the current is electrons injected
// into the GaAs.
const { 'e-': e, 'h+': h } = r.terminals.left.supply;
console.log(r.warnings.length, (e / -h).toExponential(1)); // => 0, 2.5e+7
```

The face's link is `'equilibrium'` by default: μ̄ continuous across it, the diffusion theory of an
interface, as at a [Schottky contact](terminals.md#contacts) without `velocity` links. TCAD codes offer
thermionic emission over a band spike instead, and at 1.0 V this diode is at the edge of where the
two agree: its electron current is 0.11 of what thermionic emission could carry over the face (the
AlGaAs edge's electron density times $`\sqrt{kT/2\pi m_e}`$), and at 1.2 V eleven times it, so above
~1 V the diffusion limit overstates the current against a thermionic-emission model of the interface
(neither is the whole truth at an abrupt spike: tunnelling and the interface's roughness enter too).

## Sunlight

`solarPhotonFlux(Eg)` returns AM1.5G photons above the gap `Eg` in eV, in mol/(m²·s).
The [ASTM G173-03 global-tilt column in pvlib's ASTMG173.csv](https://github.com/pvlib/pvlib-python/blob/v0.13.1/pvlib/data/ASTMG173.csv)
covers 280–4000 nm and integrates to 1000.37 W/m². A reduced cumulative table gives
7.150 × 10⁻³ mol/(m²·s) at `Eg = 0` and 4.541 × 10⁻³ at 1.12 eV. With one collected pair
per above-gap photon that is 43.81 mA/cm² for silicon before optical and collection losses.

`siliconSunlight({ material: 'Si', suns: 1 })` takes those above-gap photons in five wavelength
bands. Each band's effective absorption coefficient is fitted to the single-pass absorption
in intrinsic crystalline silicon at 300 K using $`\alpha = 4\pi k/\lambda`$.
The optical constants come from [Green (2008)](https://doi.org/10.1016/j.solmat.2008.06.009)
via the public [Green-2008.yml table](https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Si/nk/Green-2008.yml).
The fit holds the cumulative photon absorption from the surface to each depth within 2% of
the full-spectrum integral from 10 nm to 1 mm. The local generation rate is the slope of that
cumulative curve and has its own error. On another semiconductor they are wrong, and a result says so (warning `light.silicon`).
The beams enter the silicon from the left without reflection
or light trapping. Each absorbed photon makes one pair. The
[fit script](../tools/fit-silicon-sunlight.py) rebuilds the table and validation data from the two sources.

| Beam | Absorption depth 1/α | One pair per photon |
| --- | --- | --- |
| `sun1` | 0.012 µm | 1.05 mA/cm² |
| `sun2` | 0.25 µm | 4.13 mA/cm² |
| `sun3` | 2.2 µm | 16.5 mA/cm² |
| `sun4` | 17.7 µm | 15.0 mA/cm² |
| `sun5` | 476 µm | 7.19 mA/cm² |

So silicon of thickness d absorbs $`\sum_k J_k(1 - e^{-\alpha_k d})`$: 12.0, 28.1, 37.9 and 41.3 mA/cm² at 1, 10, 100 and
500 µm, the most its short-circuit current can be there.

`SILICON_SUNLIGHT_POWER` gives the full ASTM irradiance (1000.37 W/m²) and its integral over
each of the five bands. The [solar demo](../demos/solar.html) divides each band's irradiance by
its photon flux to estimate the energy of its absorbed photons. This uses the mean energy of all
incident photons in that band. In the demo's 60.5 µm cell, the absorbed and unabsorbed above-gap
powers each agree with the full-spectrum integral within 5 W/m² at one sun. The accuracy of
this estimate depends on thickness.

## Metals, 20 °C

`metal(name, { material })` returns a conductor material carrying `e-`, with its conductivity
$`1/\rho`$ from the CRC Handbook's resistivities of pure metals at 293 K ("Electrical resistivity of
pure metals"). The data are in `METALS`, as `rho` (10⁻⁸ Ω·m) and `conductivity` (S/m). They
aren't cross-checked against a second table in the tests; a metal's conductivity only sets the
ohmic drop inside it, which is usually negligible. It is 293 K's whatever the device's `T`: the
material carries no `T`, so nothing moves it or refuses it (a metal's resistivity rises with
temperature). At another `T`, give your own `conductivity`.

| | Ag | Cu | Au | Al | Zn | Li | Pt |
|---|---|---|---|---|---|---|---|
| $`\rho`$ (10⁻⁸ Ω·m) | 1.587 | 1.678 | 2.214 | 2.65 | 5.90 | 9.28 | 10.5 |
| $`\sigma`$ (10⁷ S/m) | 6.30 | 5.96 | 4.52 | 3.77 | 1.69 | 1.08 | 0.952 |

There are no work functions: a work function belongs to a surface, not a metal, and it varies
by facet and adsorbate. Give a face's `zeroCharge` (or use `vacuumZeroCharge` with a work
function you've chosen for that surface).

## Example

```js
import { compile } from 'driftlet';
import { ohmic, half, level, SHE, aqueous, metal } from 'driftlet/kit';

// Platinum electrodes in Fe³⁺/Fe²⁺ chloride at equilibrium: the metal's Fermi level sits at the
// couple's redox level, which is E° against SHE where the two are equal.
const iron = half('Fe3+ + e- = Fe2+');
const face = {
  capacitance: { C: 0.2, zeroCharge: 0 }, // F/m², and a pzc of 0 V against SHE: the face's own, yours to give
  diffuse: { epsr: 78.4 },                // the solution's double layer (it is strictly neutral)
  reactions: [{ ...iron, k0: 0.05 }], // on platinum, 5e-3 cm/s
};
const r = compile({
  T: 298.15,
  library: [aqueous(['H+', 'Fe3+', 'Fe2+', 'Cl-'], { epsr: 0 }), metal('Pt')],
  regions: [
    { name: 'Pt1', material: 'Pt', length: 1e-6 },
    { name: 'sol', material: 'water', length: 1e-6, c0: { 'H+': 100, 'Fe3+': 10, 'Fe2+': 10, 'Cl-': 150 } },
    { name: 'Pt2', material: 'Pt', length: 1e-6 },
  ],
  interfaces: { 'Pt1|sol': face, 'sol|Pt2': face },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
  grid: { hmin: 1e-8, hmax: 5e-8 },
}).solve();
const g = r.x.length >> 1, she = level(r, SHE, { standard: true })[g];
console.log((r.V['e-'][0] - level(r, iron)[g]).toFixed(4), (level(r, iron, { standard: true })[g] - she).toFixed(4)); // => 0.0000, 0.7690 (V_F less the redox level; E° vs SHE)
console.log((r.V['e-'][0] - she).toFixed(4)); // => 0.7546 (V_F vs SHE: below E°, the faces charged)
```

Charging the two faces from a pzc of 0 V to the couple's 0.77 V took 0.13 C/m² from the iron in this
1 µm cell, reducing Fe³⁺ to 7.3 mM and raising Fe²⁺ to 12.8 mM, so the metal sits 14 mV below E°. In
a 100 µm cell the same charge moves the composition a hundredth as much, and the metal sits at
0.7689 V.
