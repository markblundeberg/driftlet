# How far to trust it

A drift–diffusion solver is quick to start and slow to finish. The first version solves a pn
junction; the trouble comes after, with what real devices ask of it:

- concentrations spanning 30 orders of magnitude in one device (majority carriers beside
  minority ones, a salt beside the ions its double layer excludes);
- double layers a millionth of the device's length, resolved or not;
- species whose amount is fixed rather than their level (a blocked ion, a floating base, a
  closed cell's salt), which makes the steady equations singular;
- populations held only by couplings far below double precision, which a factorisation loses to
  round-off;
- terminals driven by a current, which may be beyond what the device can pass;
- currents read from sums whose terms are 1e17 times bigger.

Each of these makes a plain Newton solver fail, or worse, converge to the wrong answer. This page
says what tests driftlet 2.0, what that testing found, and what is known not to work. Every number
on it was measured on 2.0's code just before its release (3–4 December 2026), with the run it came
from; where an instrument 1.26.0 had has no 2.x counterpart yet, it says so.

## Correct: the validation suite

Every physics feature is checked against an analytic result, or an independent code where there
isn't one: test/, 1,226 tests (a full run on 3 December, at bdc6032: 1,222 pass, none fail, 3
skipped, 1 todo, 15 minutes), each a worked device with its closed form. They include Shockley's
diode and Sah–Noyce–Shockley's depletion recombination, Haynes and Shockley's drifting packet,
collection under Beer–Lambert light, Gouy–Chapman–Stern double layers, Donnan and
Teorell–Meyer–Sievers partitions, Goldman–Hodgkin–Katz and Mullins–Noda, Hodgkin and Huxley's
gates and cable theory, the limiting current, Butler–Volmer and Marcus–Hush–Chidsey kinetics,
Laviron's voltammogram, the Macdonald and finite-length Warburg impedances, de Levie's porous
electrode, Cottrell and spherical diffusion, and the second law (what comes in through the
terminals equals what is dissipated). Against other codes: liquid-junction potentials against
JPCalc's published values and the stationary Nernst–Planck codes LJPcalc and JLJP, the
Marcus–Hush–Chidsey integral and Fermi–Dirac integrals against mpmath, and a degenerate diode
against an independent boundary-value solve. The [table below](#the-validation-table) lists each
with its tolerance. Against measurements, and where the model's physics stops matching an
experiment's, see [against experiment](experiments.md).

Each result can check itself too: `check(r)` from `driftlet/kit` balances every species' ledger,
the second law's book (which sees a state that isn't steady inside, where the ledgers'
transport telescopes away), the conserved amounts of a transient, and the grid (the device
regridded twice as fine) and the species' order ([checking a result](kit.md#checking-a-result)).

### The validation table

Each check, with the tolerance its test holds it to (relative unless a unit is given; several
numbers are the clauses' in order). The tests are worked setups, so they double as recipes: the
last column names the file in test/.

| What | Checked against | Tolerance | test/ |
|---|---|---|---|
| Equilibrium of a pn diode | every μ̄ flat; the built-in potential V_T ln(n_n p_p/n_i²), exact at neutral contacts | 1e-12 RT; 1e-12 | slice-devices |
| pn diode | built-in voltage; Shockley's short-diode I–V; Y(0) against dI/dV of two solves; C at −1 V against ε/w | 1e-4; 2e-3; 2e-5; 1e-3 | api-examples |
| Long diode with SRH, on three grids | Shockley's J₀ outside the depletion region; Sah–Noyce–Shockley's depletion recombination within its order; reverse generation, dJ/dW = −qn_i/2τ | 8e-3; ×0.9–1.35; 2e-2 | recombination |
| Haynes–Shockley pulse | an injected hole packet's drift, spread and decay at the ambipolar μ*, D*, 1/τ*; nothing lost while it goes in | 2e-4; 1e-2; 2e-3; 2e-3 | haynes-shockley |
| A packet laid down as a `c0` profile | the same rates from a Gaussian at t = 0 | 3e-4; 1e-2; 1e-3 | haynes-shockley |
| A packet on cells longer than kT/(qE) | its spread at (Pe/2)coth(Pe/2) times 2D*t, on cells of 7.7 and 0.77 kT; a photoconductor's gain on cells of 0.5 µm against the quasi-neutral closed form, 1 to 100 V | 5e-3; 3e-3 | drift-grid |
| Light | Beer–Lambert generation Φ(1 − e^(−αd)) on any grid, through a sphere or a cylinder too; a lit slab's J_sc against qGL·tanh(d/L), its J₀, and V_oc = V_T ln(J_sc/J₀ + 1) | 1e-12; 1e-3; 1e-3; 1e-3 V_T | light |
| Organic bilayer: excitons | J_sc from excitons diffusing to the donor/acceptor face and splitting there; V_oc from charge-transfer recombination | 5e-4; 1e-6 V | face-reactions |
| SRH recombination | a slab's decay at SRH's rate: stability's leading mode, and BDF2 extrapolated; at a face, zero in the dark, the law at its two edge nodes, every pair collected or recombined | 1e-12; 2e-8; 1e-9 | recombination, face-reactions |
| Silicon's band data | n_i(T) against Green's Table I, 150–500 K; E_g; n p = n_i² in a device | 1%; 0.5 meV; 1e-9 | graded |
| A lit silicon cell | dV_oc/dT against Green's formula with γ from minority-carrier diffusion in the base and emitter; V_oc against the low-injection diffusion result (−2.290 mV/K and 0.573 V at 300 K) | 0.1 in γ; 10 mV | data (10 Dec 2026, `6c7a2420`) |
| Contacts with a velocity | minority electrons through a base to a contact of velocity S, n₀(e^(V/V_T) − 1)/(W/D + 1/S); a Schottky diode's thermionic emission, short of A*T²e^(−φ_B/V_T) by its depletion region in series (J/J_TE 0.93–0.97), swept as built cold | 1e-9; 1e-6 | contact-links |
| Fermi–Dirac statistics | 𝓕_(±1/2) against mpmath; a degenerate n⁺/n junction's V_bi, on any grid; a degenerate n⁺p diode against an independent BVP | 2e-14; 1e-12; 1e-4 | statistics |
| Charged pore | conductance against salt as Teorell–Meyer–Sievers, down to its plateau; the zero-current potential across a salt gradient; a symmetric pore's I–V odd | 1e-2; 5e-3 to 1e-4; 1e-9 | pore |
| Cell membrane | between resolved layers, the chord resting potential, its own drop at C_eff/C_m, its RC impedance; GHK permeabilities at Goldman's voltage; with the Na⁺/K⁺ pump in a closed cell, Mullins–Noda and Cl⁻ at Nernst; the pump's static head 3Δμ̄_Na − 2Δμ̄_K = ΔG_ATP | 0.3 µV; 1e-4; 1e-4 of \|Z\|; 0.3 µV; 1e-9; 1e-9 | membrane, face-reactions |
| Hodgkin–Huxley gates | each gate at α/(α + β) of the membrane's drop; a space-clamped axon's rest and modes against HH's ODE; the axon fitted bath to bath at rest; its impedance at rest (Cole's inductive axon) as the grid resolves | 1e-12; 3 µV, 1e-4–3e-4; 0.01 mV; 3e-4 | hh, api-examples, axon |
| Cable | input impedance coth(L/λ)·λ/κ, second order in the grid; a subthreshold step spreading as the sealed cable's transient; a myelinated axon's spike, node by node, against a compartmental cable | ratio 4; 3e-3; 0.2 µs | cable, saltatory |
| Unmyelinated axon | spike speed against an independent integration of the Hodgkin–Huxley cable equation (18.729 vs 18.727 m/s); against Hodgkin and Huxley's published 18.8 m/s | 2e-3; 1e-2 | propagation (10 Dec 2026, `6c7a2420`) |
| Liquid junctions | one salt: Henderson, Planck and the steady junction agree; mixtures: Henderson against JPCalc's published values, the steady junction against Planck by shooting, Planck against LJPcalc and JLJP; a free-diffusion junction constant in time, between the two | 1e-6; 0.015 mV; 2e-4 mV; 0.02 mV; 5e-3 mV | junction |
| Concentration polarization | i = i_lim tanh(V/4V_T), and its inverse at a held current; the anion a conserved spectator | 2e-4 of i_lim; 1e-4 V_T; 1e-12 | silver-cell |
| Butler–Volmer electrode | its closed form and Tafel slopes; Nernst at rest, each face's affinity zero | 2e-3; 5e-3; 1e-9 | electrode |
| Marcus–Hush–Chidsey electrode | its integral and slope against mpmath at 30 digits; mixed kinetic/diffusion control, saturating below the limiting current | 1e-13; 5e-4 | marcus |
| Surface species at a face or port | a tethered couple's Nernst coverages and kept total; Laviron's voltammogram (peak F²νΓ/4RT, 90.6 mV wide) and adsorption impedance; a Langmuir electrosorption isotherm; hydrogen evolution's Volmer–Heyrovsky coverage, its bare fraction down to 5e-14 | 1e-9, 1e-12; 2e-3, 5e-3; 1e-3; 1e-10; 1e-11 | surface, port-surface |
| A floating electrode | a redox couple's rest potential read through its wire, on any grid | 1e-12 V | wire |
| Ion transfer, permeation | Butler–Volmer ion transfer at a pinned face; a neutral species' permeability, N = Δc/(L/D + 1/P), exact on any grid | 1e-8; 1e-10 | face-reactions, contact-links |
| Mass action | c(H⁺)c(OH⁻) = K_w with H₂O fixed; its relaxation in time; iron's Wagner–Traud mixed potential | 1e-9; 2e-6; 1e-6 V | fixed-participants |
| Second law | what comes in equal to what is dissipated, every term ≥ 0: a forward diode (its input all electrical), a junction at open circuit on chemical input alone, silver electrodes with a bipolar plate, a port behind a conductance | 1e-10 | secondlaw |
| Time integration | BE first order and BDF2 second on a diode ramp; closed isomers relaxing analytically; a blocking cell's RC time | ratios 2, 4 (±0.25); 9e-6; 4% | advance |
| Advection and eddy mixing | the exact convection–diffusion profile, any Péclet number; D + D_mix; a binary salt's junction EMF unchanged by mixing; a mixture's from Planck's toward Henderson's against an independent BVP | 1e-10; 1e-10; 1e-5 V; 3e-7 V | flow |
| Internal ports | de Levie's porous electrode against its closed form, second order; a window's electrode area exact on any grid, its DC capacitance; a well held through a window | 4e-6; 1e-13, 1e-5; second order | ports, port-links |
| A thin-film transistor | the charge-sheet current, below threshold to saturation; the gate's impedance against dQ/dV | 5e-4; 1e-6 | tft |
| Cross-sections | steady diffusion to a sphere and a cylinder, exact on any grid; Cottrell with the spherical term; a sphere filling from its surface; Debye–Hückel around a charged sphere, potential and charge | 1e-10; 3e-4; 2e-4; 1e-3, 3e-4 | geometry |
| Impedance | passive: Re Y the dissipation, Y's Hermitian part semidefinite; Z(0) = 1/(dI/dV), C(∞) geometric; Macdonald's blocking cell (Bazant–Thornton–Ajdari's numbers); the finite-length Warburg of Ag \| AgNO₃ \| Ag; a MOS capacitor in inversion, C = dQ/dV; a junction whose current is 1e-17 of its contacts' terms | 1e-12; 1e-8, 1e-7; 1e-5; 3e-5; 1e-6; 1e-4 | impedance, impedance-devices, silver-cell, impedance-islands |
| Non-ideal statistics | the generalised Einstein relation, N = (D/L)∫c dζ: the lattice gas exact, the others second order; Debye–Hückel's concentration-cell EMF | 1e-13; 1e-6 | statistics |
| A weakly charged blocking wall | salt-conserving Gouy–Chapman–Stern on a resolved grid, the linearised charge of a slit one Debye length wide, and the warning on four unresolved voltage-step readings | 2e-3, 1e-5, all four | layer-guard |
| Crowded double layer | the grid-integrated ionic charge of a 1:1 lattice gas against Kilic–Bazant–Ajdari at wall-to-bulk drops of +2, +10, +40 and −20 thermal voltages | 5e-4 | crowded-layer (10 Dec 2026, `6c7a2420`) |
| Intercalation host | a host slab's finite-space Warburg against its exact form; a galvanostatic charge adding I·t/F, the OCV at μ(θ), its slope | 2e-4; 1e-10, 1e-8 V, 1e-4 | host |
| MOS oxide charge | every state shifted by −Q/C_ox in gate voltage, exactly | 1e-12 | sheet-charge |
| An independent code | IonMonger's J–V scans of its default perovskite cell (mobile iodide vacancies), 1 mV/s to 1 kV/s, bulk SRH on and off: the hysteresis index, P_max, V_oc and the whole loop where gentle and where steep; the same cell's steady ledger, J = F(G − R) | 6e-4; 0.2 W/m²; 1 mV; 0.02 mA/cm², 0.5 mV; 1e-6 | perovskite |

A crowded layer is resolved on the grid, with a positive permittivity: an analytic `diffuse` face
uses Gouy–Chapman's ideal-ion isotherm, and compile refuses it beside ions on a lattice. The axon's
speed in the suite checks the model against the cable equation; against the squid axon itself, see
[against experiment](experiments.md#the-conduction-velocity-of-the-squid-axon).

## Accurate in time: advance's promise

A transient's accuracy is a promise of `advance`'s, stated at its head (src/advance.js) and
summarised in [device](device.md#advance): at the time a call returns, each terminal current
within `rtol` of itself, each stored amount within `rtol` of itself, each potential within
(`rtol` + atol) RT (or, once it has moved over 40 RT, `rtol`/40 of its largest excursion), each
held to 3×. A current or floating voltage past it refuses the call; a state past it comes back
with the warning `advance.state-error`, and a reading past it by what earlier calls left, with `advance.accuracy`. The steps hold the error locally, so the promise is
measured, not proved, and it holds where the flow forgets its errors (a decay, a relaxation, a
response that follows its drive). Each result says how far it thinks it is off, and checking that
on your own device is one more call:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// A silicon diode switched from 0 to 0.5 V, read 20 ps later: at the default rtol, and 100× tighter
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(5), hmax: units.nm(50) },
});
const rest = dev.solve();
const at = (rtol) => dev.advance({ from: rest, by: 2e-11, V: { right: 0.5 }, rtol });
const r = at(1e-3), ref = at(1e-5);
const { current, currentError } = r.terminals.right, I = ref.terminals.right.current;
console.log(`${current.toPrecision(5)} A/m², its own error estimate ${currentError.toFixed(1)}`); // => 1.5612e+6, -23.3
console.log(`off rtol 1e-5's by ${(current - I).toFixed(1)}, ${(Math.abs(current - I) / (1e-3 * Math.abs(I))).toFixed(3)} of rtol`); // => -23.0, 0.015
```

What's been measured:

- **Fifteen devices against fixed-step references** (bench's adaptive advances, an SRH slab and
  two strictly neutral salt cells, each against fixed-step BDF2 on a doubling grid,
  Richardson-extrapolated): the worst error over currents, voltages, potentials and amounts at four
  times a run, over its promised scale, is 1.50 at `rtol` 1e-3, 1.00 at 1e-4 and 1.49 at 1e-6, each
  a current (an ε = 0 CaCl₂ cell's, an ε = 0 NaCl cell's and a charged well's), every potential and
  amount under 0.2; the Fe cell sits at 0.013–0.019 and a diode held at −1 V's current at 0.032–0.054,
  in 28,941, 64,690 and 370,068 factorizations over the fifteen.
- **A fuzzer of the promise**, `npm run promise` (bench/promise.js), in CI: random devices from
  stress's families and a closed autocatalytic film, under jumps, ramps, sines, staircases, held
  currents, chains of calls, regrids, series resistances, ports and `rtol` from 1e-8 to 1e-3, each
  judged against two tighter references whose steps are capped (so that they can disagree), against
  twin starts a rounding apart, and, at rest, against the start itself, an exact answer. At its CI
  size (20 cases a family and six seeds, at bdc6032, 243 s): of 166 cases, 139 kept, 6 said (a
  warning names what is past the promise), none breached, 21 not judged (20 refused by advance, one
  without a reference). The worst kept: a potential at 1.80× its scale, a current at 1.32×. A long
  run (150 a family) earlier that day found one silent breach, a start from a solve's state read
  within a few dielectric times at `rtol` under 1e-5, off by rounding up to 90×; it is fixed
  (40c8e9f), and is now one of the fuzzer's seeds.
- **A fuzzer of the carry**, `npm run carry` (bench/carry.js), in CI: what an edit or a regrid leaves has no
  answer to look up, so the same device and edit are said another way and have to give the same state: lists in
  another order, a bath or its links, carriers under other names, two halves of an edit, there and back, two edits in either order,
  a nanokelvin more; and no instant edit may move what takes time, no grid what the device holds, and the next frame has to go on. Of 360 random
  devices (salts, pulses few cells see whole, reacting pools and binding sites, baths, membranes and axons, redox cells, semiconductors), 341 pass
  all they are asked, 7 are skipped and 12 miss something: φ by 2 mV, or 11% of one concentration at one node beside a steep front, at most. In a longer
  run (1200) the largest misses are a cross-section and a length edited together at open circuit, whose
  voltage depends on which comes first, or on having gone out and back, by up to 30 mV.
- **One run, cut many ways**, `npm run cuts` (bench/cuts.js), in CI: a random transient with `until` run whole, in frames of a budget, in
  slices, through clones, edits, a Worker and `live()`, all of which must stop at one moment or end in one state.
- **Whether a slider goes on**, `npm run goes-on` (bench/goes-on.js), in CI: the fuzzer above judges what a carry makes, this that
  there is one. The examples' devices on these pages and the stress families', at rest, at held currents and behind resistances, each with a tenth
  more length, half as much D again, a capacitance, a rate, a μ°: does the state carry, and does the next nanosecond run from it? All
  2872 cases do, from every state the device's own steps go on from, a stall that a start 1e-14 RT away doesn't have counted as luck (a drop that corrodes for ever has a steady state, at 10¹² mol/m³ of Fe²⁺, that nothing steps from). `--against path` sets two versions
  side by side: who goes where the other doesn't, and how far apart the voltages and currents are where both go.
- **Where it doesn't hold.** On a limit cycle the phase error grows with time (the Brusselator's
  cycle ran fast by 8e-5 of t at the default `rtol`; the state's carried error says so,
  `advance.state-error`, once past 3×). A growing mode started near its unstable steady state can
  be stepped over and damped (the Brusselator past its Hopf, started 1e-4 off, came back at its
  steady state, ok); a call whose steps followed an oscillation into its end state warns
  (`advance.unstable-rest`), and `stability()` on a rest state says whether a mode grows there.
- **`promise: false`** is per-step control at `rtol`, with no claim beyond each step:
  for a page's animation. On the Fe³⁺/Fe²⁺ CV it ran within 1.0e-3 of the promised trace's peak, on
  the axon's spike within 2.5 mV (test/advance-promise-off.test.js).

## Accurate in space

The laws hold on any grid, so nothing in a result's books says the grid is too coarse
([why](numerics.md#grid-error)). For a steady state, driftlet estimates it from the answer itself:
[`check(r).gridErrors`](kit.md#how-far-off-the-grid-is) is each reading's signed error, and a cold solve
warns, `grid.error`, where a current, voltage, supply or reaction total is off by over 1%, or a blocking contact's charge. What's been measured (12
December 2026, each estimate against the same device on cells 8 and 16 times finer, extrapolated, or 16 and 32 where those hadn't settled):

- **Random devices.** 591 cold solves: 90 devices from each of five stress families (electrodes, cells, junctions,
  semiconductors, MOS capacitors), as many membranes of fixed charge, and salt cells between two plates, their
  first cells from a tenth of a Debye length to a hundred and more. 195 have a reading off by over 1%. Of each one's worst reading, 189 are
  said to within a tenth of the error, up to a region's charge seven times too high. Five of the rest are junctions between strictly neutral
  solutions, said at a third to two thirds of their error, and one is an electrode whose current is off by 3%, which the estimate puts at
  4.6% and gives in words only. No reading that was right was called wrong. With every cell twice as long (501 devices): 239 of 244, and
  again none called wrong.
- **Kinds made to fool it.** Ions that bind each other inside a double layer (90 devices): 49 of 51 to within a tenth, and one device of the 90
  had a supply called 1% off that was right. Schottky diodes, lit and dark, with the depletion layer on few cells (90 devices): 59 of 79
  to within a tenth. What it misses there is recombination inside the layer, sometimes nearly all of its error, and it
  says `'about'` all the same. `check(r)`'s finer solve is the test of that: where the two part, the report says so.
- **Every page and docs example, solved cold**, at its sliders' ends, on its own grid and with the grid taken away: 730 solves.
  `grid.error` spoke on none of the first and four of the second, each rightly. Of the 7 others with a flow off by over 1%, 6 have
  a term it has no estimate for (eddy mixing, a port) and one already had `grid.debye`.
- **The pages' own grids.** No current, voltage, supply or reaction total on a demo or in the docs is more than 1.2% off, but for a sodium supply
  across the junction demo's salt bridge, 1.7%.
- **The default grid isn't a guarantee.** It suits most devices, but `perovskiteCell()` without the `grid` the kit gives it reads its
  current 4.9% low, and says so. Give a thin layer its own `hmin`.

**What a small signal drives.** `impedance()` and `stability()` size the layers their response charges, whatever the state
holds. On 120 random blocking cells at zero charge, with and without a Stern gap, first cells from a fiftieth of a Debye length
to some hundred, 192 of 360 impedances were off by over 2%, and each was sized to within 0.5% of its error (Macdonald's closed form). A
state that holds charge is rougher: on MOS capacitors it said 1.4 times what a finer grid showed. test/signal-layer.test.js
draws such cells at 0 to 0.15 V through every verb: each reading over 5% off is warned of, or fails `check(r)`.

**Where a rule of thumb is overruled.** `grid.debye` and `grid.drift` read a cell against a layer or a drift, not an
answer. At a steady state this estimate judges what they doubt: where it puts every current, voltage and reaction (and at a plate
every charge) within 1%, the place is drawn thinner than a line, and almost nothing reacts inside the layer, they are notes. On
the 823 of `bench`'s random devices that solve cold (150 drawn from each of 14 families, 13 December 2026) one of them spoke on 109.
`grid.error` gave the size on 53; 29 were made notes, and cells a third as long agree on all 29, the worst current 0.9% off; 23 are of
layers past what a solution holds; 4 stay. Where the estimate sees least, 1,200 diodes that recombine inside their depletion layer: 41
made notes, none over a current 2% off. Without the last condition, 4 of the first 300 were, by 3 to 7%.

**Where it doesn't reach.** Transients have no estimate: run one again on a finer grid. A charging double
layer whose cells are longer than its Debye length is warned of (`grid.debye`) from its first
instants, but the size of its error isn't: a 1 mm cell of 0.1 M salt on the default grid reads its charge 50% high at one
charging time. A front still inside a surface's first cell, just after a concentration step, is warned of (`grid.front`) while
it's there, again without a size: at 0.1 ms, on a 1 mm cell's default grid, the current reads 47% low.
Devices with a port, a statistics model, a varying cross-section, a flow or a host get no estimate, and `check(r)`'s finer solve is the test there.

## Robust: random devices

The validation suite shows driftlet is right where it converges. Whether it converges, on devices
nobody tuned it for, is what `npm run stress` (bench/stress.js) tests. It builds random but
plausible devices in six families, case k the same draws as 1.26.0's stress case k, so the two
compare case by case:

| Family | What's drawn |
|---|---|
| Semiconductor stacks | Si, Ge or GaAs; 1–3 layers n, p or intrinsic, doping 1e14–1e19 cm⁻³, 50 nm–10 µm each; no recombination, band-to-band or SRH (τ from 1 ns to 10 µs); sometimes lit; sometimes a Schottky contact |
| MOS capacitors | Si, Ge or GaAs, doped 1e15–1e18 cm⁻³; oxide 1–20 nm; Au, Al or Pt gate at any flat-band offset; with or without generation |
| Electrolyte cells | one to three salts from the data library's ions, 0.1 mM–1 M, 1 µm–1 mm; double layers resolved or strictly neutral; bath, reversible or blocking electrodes |
| Electrodes | Ag, Cu or Zn deposition, or Fe³⁺/Fe²⁺ on platinum, with Butler–Volmer kinetics over four decades of k₀; with or without a supporting salt; against a second electrode or a bath |
| Reacting solutions | complexations in 2–3 regions whose faces block some species, so conserved combinations overlap; against a bath, another bath, closed or a K⁺ electrode |
| Liquid junctions | two mixed solutions, 1 µM–1 M, sharp or graded, at open circuit |

Each device goes through what a user would do with it: a cold solve at no bias and at a bias; the
same device on a grid twice as fine and with its species listed in reverse; a warm sweep to that
bias; a cold solve behind a series resistance, from the same source, at 1e-3, 1 and 1e3 times the
device's own resistance there (and, across a cell biased from its open circuit, a load to 0 V at
1e3 times it); open circuit where it's lit or its electrodes differ, a current drive (a fraction
of what passes at 1 V), a MOS capacitor's back contact moved under its biased gate; a transient
after a step; and the impedance about equilibrium, from 1 µHz to 1 GHz. Every result is judged by
a second route, never by its own say-so: `check(r)`; levels flat with no current at equilibrium;
warm and cold solves agreeing; Ohm's law on the resistor, and the device held at the voltage it
reached behind it passing the same currents; the current driven being the one passed; the
impedance passive (to 1e-3 of
|Z|) and a MOS capacitance never above its oxide's; and the four drivers against each other at
the biased state (below). Each case is seeded from its family and index, so any failure reruns
alone (`npm run stress -- semi 4`).

At CI's 40 cases a family (bench/stress.json, saved on 6 December on Node 24 and checked on Node
22; the run takes about 4 minutes on two workers), 2,628 of 2,662 scenarios pass:

| Family | Cold at 0 V | Cold at bias | Grid (1%) | Species reversed | Warm sweep | Behind R | Open circuit, current or back contact | Transient | Impedance | Drivers agree |
|---|---|---|---|---|---|---|---|---|---|---|
| Semiconductor stacks | 40/40 | 40/40 | 37/40 | 40/40 | 40/40 | 120/120 | 11/11 | 40/40 | 29/29 | 80/80 |
| MOS capacitors | 40/40 | 40/40 | 40/40 | 40/40 | 40/40 | 120/120 | 40/40 | 40/40 | 40/40 | 80/80 |
| Electrolyte cells | 40/40 | 40/40 | 39/40 | 40/40 | 40/40 | 128/128 | 8/8 | 40/40 | 30/30 | 88/88 |
| Electrodes | 37/37 | 37/37 | 24/37 | 37/37 | 37/37 | 118/118 | 36/47 | 37/37 | 37/37 | 104/104 |
| Reacting solutions | 40/40 | 40/40 | 40/40 | 40/40 | 40/40 | 99/105 | 15/15 | 40/40 |  | 120/120 |
| Liquid junctions | 40/40 |  |  |  |  |  |  | 40/40 |  | 80/80 |

(A case whose open circuit fails goes no further, so a family can count under 40; impedance only
where there's an equilibrium to linearise about; no resistance where the far end is sealed, the
left then the only terminal anything passes. 151 of the passes are unsure, a check with nothing to
decide: a mode the terminal can't see, a grid change under its floor.) Every failure is a refusal
that says why, or the grid check finding a result off by more than 1%:

- **17 grid checks**: on a grid twice as fine, a current or a charge moves by 1–32% (3 stacks, 1
  cell, 13 electrodes). The result was right for its grid, and its grid too coarse; `check(r)` is
  how you find that.
- **8 electrode devices** are refused on the sweep to ±1 V that finds a current drive's limit: in 6
  a face's analytic diffuse layer needs an edge cell wider than its exclusion at the state reached
  (driftlet states that mesh condition and refuses a grid that breaks it rather than answer on it,
  since below it the lumped layer isn't passive; the refusal names the face, the width it has and the width it needs), in 2 the layer
  reaches across the bulk left at a depleted edge.
- **3 open circuits**: a Newton stall in three electrode devices.
- **6 loads to 0 V behind a resistance**, of a reacting solution's K⁺ electrode whose open circuit
  is near −4.5 V and through which no steady current can pass (its K⁺ blocked inside, or its
  inventory sealed): at a steady state nothing drops across R, so its V is the source's, 4.5 V from
  where it rests, and the refusal says so. Held there, the ideal-solution steady state puts K⁺Cl⁻
  in the region behind the block near 1e39 mol/m³ ($`e^{\Delta V/2V_T}`$ of its open circuit's), which the
  held device refuses too, or answers with `statistics.concentrated` (its current reading 0, as it is
  at any steady state of a terminal no steady current can pass). The 9 loads that pass current
  solve, at the current the resistor allows.

(Electrode 13 behind 1e3 times its resistance passes 1e-10 A/m², the current the device held at the
same voltage passes, to 2e-11; its ledgers, below the solve's own tolerance on their rows, are a
flow too small for `check(r)` to judge, which says so.)

Those six are 1.x's, and name few of the laws a definition can. Eight more draw the rest, as a page
would have them, flat or as a wire, a ball or a tapering film (bench/families.js, `wider`):

| Family | What's drawn |
|---|---|
| Insertion hosts | a battery's particle or film: its voltage curve in 5 to 200 points shaped like graphite's, a layered oxide's, a spinel's, or Frumkin's isotherm; charged to a cutoff, held, discharged and charged again in a page's frames |
| Membranes | two salines and a membrane with permeabilities, a pump, Hodgkin and Huxley's gates, an adsorbed ion or a fixed charge; its inside held or sealed |
| Electrodes, further | Fe³⁺/Fe²⁺, ferri/ferrocyanide, ferrocene, a quinone; Butler–Volmer, Marcus–Hush–Chidsey or saturating rates; chloride adsorbing, or a couple tethered to the metal |
| Crowded solutions | ions on a lattice against a plate to 1.5 V, Debye–Hückel's in water and in solvents of ε 25–36, a solute with a Redlich–Kister excess |
| Mixtures | three gases by Maxwell–Stefan between reservoirs or sealed, and a lithium salt in its solvent |
| Graded cells | Si or GaAs with traps, SRH and Auger, Fermi–Dirac carriers, a graded gap, a surface velocity; lit or dark |
| Porous electrodes | iron passivating under a film, hydrogen made on adsorbed hydrogen, an axon |
| Flows | salts carried and stirred between two baths, Péclet numbers to 50 |

A host's run is judged by what passed (what it holds, to 1e-6 of its sites) and by its curve (its
voltage at rest after each leg, to 1 µV). CI runs six cases of each; `npm run stress -- --n 0 --wider
100 --jobs 4` runs a hundred, some ten minutes: 8,656 of 8,732
scenarios pass (13 December). The rest are 60 grids too coarse for 1%, 15 refusals in 5 devices
(Debye–Hückel's law at its limit, a floating layer with traps behind a resistance, a lit n–p–n), and one
slope read two ways 5e-7 apart.

Under the devices, `npm run laws` asks each constitutive law alone: its value, slopes, inverse and
finite change at random points over the range a definition allows, its stiff ends among them, against
its formula in 240-bit arithmetic (bench/laws.js; a few hundred points a law in the suite). `npm run
covers -- --gaps` lists the laws and the definition's fields that no random device draws.

The stress test hasn't been run at 500 cases a family, the size 1.26.0's ran (16,379 of 16,381
passing there). Its CI runs `npm run stress -- --check`: any scenario failing that passes in the summary
fails the build.

## Consistent: the laws and the drivers

**The laws.** 2.0 differentiates every law by dual numbers, so a Jacobian entry is the law's own
derivative rather than a hand-written one. src/probe.js holds each compiled model to what its
physics requires, at random admissible states: each law's slopes against its duals and against
central differences, and the assembled $`J \cdot v`$ against central differences of the residual;
the second law per kind (every dissipative channel's rate the sign of its affinity, coupled
channels' Onsager matrix symmetric and semidefinite); both gauges (a shift of every potential, and
a shift of a reference that no reaction sees, change nothing); every store's amount rising with its
own level; and each transport law exact for drift–diffusion where it claims to be. Every feature's
test passes its devices through them, and test/slice-probes.test.js shows each probe failing on a
record broken on purpose.

**The drivers.** test/consistency.js asks four of the five verbs the same question at one steady
state: the DC admittance from `impedance` against fresh solves and against `branch`'s slope; the
leading mode's rate from `stability` against `advance` carrying a kick along it, projected with
the mode's left vector; and the conserved amounts held along `branch` and `advance`. It runs on
the suite's devices (test/consistency.test.js) and, in stress, at every biased state: 552 of 552
scenarios agree.

## Measured cost: bench

`npm run bench -- --check`, in CI on every push, runs 80 cases on 15 devices (cold and warm
solves, adaptive and fixed-step `advance`, `impedance`, `stability` and `branch`) and compares
their deterministic counters (factorizations, Newton iterations, steps) with bench/baseline.json.
A counter more than 2% worse fails; one that improves is re-saved in the same commit as the change.

1.26.0 had three more instruments that 2.x hasn't rebuilt: a law sweep (transients against steady
solves on ~1,000 devices, for each conservation law's amount), a mutation run over its law modules,
and a corpus of once-hard cases. They ran against 1.26.0's solver, and their findings are its own.

## When a page says (grid.error)

A warning's `message` and a refusal's `reason` are for the person at the page, and end in their code. A page
often has no console in view, so the code is what a reader can pass on: below, what each asks the
page's author for. The exact numbers are in the same warning's `fix` (a refusal's `r.fix`), which the kit's
[`statusLine`](kit.md#the-status-line) logs.

| Code | What to write |
| --- | --- |
| `grid.error`, `grid.drift`, `grid.debye` | a finer grid where the message says: `dev.regrid(w.regrid)` where the warning has a `regrid`, else that region's `grid: { hmin, hmax }`, at first a quarter of what they were |
| `grid.depleted`, `grid.front` | the same, at the end it names: a smaller `hmin` there (a front also passes by itself) |
| `grid.layer` | the other way: a longer first cell (`hLeft` or `hRight`, `hmin`) beside a face with `diffuse`, or an `epsr` and no `diffuse` |
| `statistics.degenerate` | `statistics: [{ type: 'fermi-dirac', species: ['e-'] }]` on the material, or a lower doping |
| `statistics.concentrated` | a smaller voltage or current, or less salt; in a solid, `statistics: [{ type: 'lattice', species, cMax }]` |
| `statistics.debye-huckel`, `statistics.fold` | less salt, or a narrower voltage range |
| `mixture.compression`, `stability.compression` | a contact holding every species, where the gas or liquid is closed in |
| `definition.barrier` | a pinned contact's `zeroCharge`: the barrier for electrons, or the gap less the barrier for holes |
| `definition.profile` | a table's `x` is the device's, not its region's |
| `definition.mu0T` | `mu0` at the device's `T`, with `mu0T` beside it |
| `definition.host-mu0`, `definition.adsorbate-mu0` | a `mu0` on the host's own `ocv` curve; an adsorbate's on the dissolved ion's scale |
| `definition.she` | `bath(c, { reference: SHE, offset })`, or `reference: RHE` |
| `definition.beam-twice` | one beam, `alpha: { material: α, … }`, for two that are one |
| `units.…` | the number the fix names, through the kit's `units` |
| `light.silicon` | a beam of the material's own: `flux: solarPhotonFlux(gap)`, `alpha` |
| `transport.doping-mobility` | the region's `D` at its doping, in `grade` (said by `describe`, not on a result) |
| `cold.sealed` | `from`: a result that holds the charge meant |
| `solve.frozen`, `solve.unbounded` | a start nearer the rest: solve at the voltage named, then let go; a second solve to compare |
| `solve.not-found`, `solve.unverified`, `solve.start` | nearer settings first, then `from` each in turn; `dev.edit` and `carry` for new hardware, never a new `compile`; a `c0` for what nothing supplies |
| `solve.budget`, `advance.budget`, `branch.budget` | nothing is wrong: call again `from` what came back, or a larger `budgetMs` |
| `limit.depleted`, `limit.full`, `steady.charging` | the device can't: an answer to show. Ask for less current, or run it with `advance` |
| `advance.runaway` | a smaller current, or `until` a voltage |
| `advance.start`, `advance.jump`, `advance.stopped`, `advance.drifted` | `from: dev.solve()`; a `ramp` for a step |
| `advance.steps`, `advance.clock` | more `numerics: { maxAttempts }` or a larger `rtol`; `retime(r, 0)` |
| `advance.accuracy`, `advance.state-error`, `advance.current-resolution` | a smaller `rtol` in every call of the run, or `promise: false` where rough will do |
| `advance.current-unestimated`, `advance.estimate-lost` | a second run to compare with |
| `advance.unstable-rest` | the `maxStep` named, to see it swing |
| `advance.past-waveform`, `advance.waveform-dropped` | `shift(wave, r)`; the wave again in every call |
| `carry.charge`, `carry.amount`, `carry.current`, `carry.not-found`, `from.unsteady` | a solve before going on, or a cold one on the new device |
| `layer.drop`, `layer.reach`, `layer.curved` | an `epsr` on that side in place of `diffuse`, so that the grid holds the layer; or more salt, less voltage |
| `impedance.neutral-bulk`, `impedance.no-dc`, `impedance.not-found` | the frequencies it can read, or an `epsr` |
| `branch.start`, `branch.steps`, `branch.stopped`, `branch.mismatch`, `branch.unlocated` | a start to one side; a smaller `numerics: { step }`; `stability: false` for the curve alone |
| `stability.undecided`, `stability.modes`, `stability.failed` | `contour: true`, or disturb it and `advance` |
| `drive.unsupported` | hold that terminal's `V` |
| `call.refused` | a mistake in the call: its reason says which, in the code's own words |
| `carry.restart`, `advance.split-unread`, `advance.gauss-fallback`, `advance.change-floor`, `stability.left` | nothing: always notes |

## Known limits

These are measured on 2.0, each with how.

- **A grid too coarse for an analytic diffuse layer is refused.** The edge cell beside a face's
  layer must be wider than the layer's exclusion, about λ_D(1 − sech(zs/2)) at a drop s in thermal
  units; at 10 mM and 135 mV a 5 nm edge cell is refused. In stress it refuses 6 of 37 electrode
  devices on the way to a current drive's limit. The message names the face and the width needed: give the region a larger
  `hmin` there.
- **A grid too coarse elsewhere** gives a result right for its grid. A resolved double layer on
  cells wider than its 1% law is warned (`grid.debye`), a pn junction on 100 nm cells too (its
  current 2–4% off: test/grid-layers.test.js), and so is a varying flux drifting through cells longer
  than kT/(qE) (`grid.drift`: a hole packet in silicon spreading at 3.87 times its D on cells of 7.7 kT,
  test/drift-grid.test.js); `check(r)`'s grid item measures the rest. 14 of
  stress's 197 grid checks move by more than 1%.
- **A cold solve can stall where a warm start converges.** In stress, 3 of 44 open circuits fail
  cold, by a Newton stall. What to try: a warm start from an easier device
  (solve it, `dev.edit` the change, `carry` the state). (The squid membrane of [against
  experiment](experiments.md#the-resting-potential-of-the-squid-axon) read by Cl⁻ stalled where
  read by φ it converged, its face's planes started at 0 against a bulk at −57.5 RT; the cold start
  now places them at their bulk's φ̂, and both spellings reach one state.)
- **A MOS gate step of volts can be refused under the promise.** stress's MOS 17 (Ge, on 35 nodes,
  stepped from +0.98 to −2.57 V) is refused at the default `rtol`, "their currents have no error
  estimate (the solve for left's Ramo weight (how its current reads the state): stalled)", on 71 nodes too; at
  `rtol` 5e-8 it spends advance's step budget, 99,981 steps, before 1e-13 s (test/messages.test.js
  holds that message). Under `promise: false` it runs, in 1,348 steps. Measured on 4 December, on
  24a1a3c.
- **Limit cycles and growing modes** (above, under the promise): the phase drifts in proportion to
  `rtol`, and a growing mode near its steady state can be damped by long steps.
- **A surface's bare fraction keeps its digits.** Hydrogen's bare fraction is held to 5e-14 within
  1e-11 of the closed form (test/port-surface.test.js), and a tethered couple 1 − 1e-15 covered keeps its total
  (test/polarization.test.js).
- **What a warning says to do is done.** Each warning's code has a small device in the suite where its `fix` is
  followed, with the numbers it gives, and the warning has to go; on 90 of `bench`'s random devices, each grid
  warning's advice mends the grid in at most three goes (warning-words).
- **A failed call says so.** A call that can't answer returns `ok: false` with its `reason`, and
  reading a failed result's state or readouts throws that reason (`ResultError`), so a script that
  never tests `ok` stops at its first read. A converged steady state whose distance from the root
  couldn't be bounded warns (`solve.unbounded`), and one that holds a reaction far from equilibrium
  at a rate too small to resolve, which nothing balances, warns that it's frozen, not at rest
  (`solve.frozen`); a transient state past its promise warns
  (`advance.state-error`); `stability` answers `undecided` where it can't decide; each impedance
  point carries its own `ok` and `roundoff`. In stress at CI's size, every result reported ok
  passed `check(r)`'s second law and the invariants above, and all but one its ledgers (an
  electrode behind a resistance, closing to 1.1e-4 of a 1e-10 A/m² current, its answer the held
  device's); the 17 grid checks are the other failures among them.
- What driftlet doesn't model at all (more than one dimension, cross-diffusion, heat, optics,
  field-dependent mobility, impact ionisation, tunnelling, ballistic transport) is in the
  [README](../README.md#what-it-doesnt-do), and open numerical work in the [roadmap](../ROADMAP.md).
