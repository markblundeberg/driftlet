# More templates

Templates for devices outside [llms.txt](../llms.txt)'s core set. Each block runs in the test
suite and prints its closed-form check beside what it computes. The definitions are plain data, as
the [device reference](device.md) describes, and the helpers are the [kit](kit.md)'s. A rate or a
barrier that was measured has its source in a comment; the rest (sizes, dopings, lifetimes, lamps,
rates without one) are chosen to show the effect.

On a page, show the result's warnings beside the answer. After checking `r.ok`, append
`r.warnings.filter(w => !w.note).map(w => w.message).join(' · ')` to the readout when there are warnings.

- semiconductors: [a Schottky diode](#a-schottky-diode), [a MOS capacitor](#a-mos-capacitor),
  [a thin-film transistor](#a-thin-film-transistor-a-capacitance-along-a-channel),
  [traps in a layer of holes alone](#traps-in-a-layer-of-holes-alone-a-space-charge-limited-diode),
  [a lamp switched off](#a-lamp-switched-off-the-photovoltages-decay);
- electrochemistry: [two silver electrodes](#two-silver-electrodes-in-silver-nitrate),
  [a battery's electrolyte at a current](#a-batterys-electrolyte-at-a-current-changed-while-it-runs) (its cell edited mid-run),
  [a cyclic voltammogram](#a-cyclic-voltammogram), [a battery particle discharging](#a-battery-particle-discharging),
  [corrosion under a drop](#corrosion-under-a-drop-an-electrode-spread-through-a-film)
  (an electrode spread through a film, and a cross-section that varies),
  [an electrode's double-layer capacitance](#an-electrodes-double-layer-capacitance-gouychapmanstern),
  [a semiconductor electrode's Mott–Schottky plot](#a-semiconductor-electrodes-mottschottky-plot),
  [a concentration cell with transference](#a-concentration-cell-with-transference);
- physiology: [a cell membrane's resting potential](#a-cell-membranes-resting-potential),
  [a voltage clamp](#a-voltage-clamp), [an action potential](#an-action-potential-ghk-channels),
  [one travelling along an axon](#an-action-potential-travelling-along-an-axon).

## a Schottky diode

A barrier pinned at the metal (`phi: { type: 'pinned', zeroCharge }`, `zeroCharge` the barrier
height on n-Si, whose $`\mu^\circ_{\mathrm{e}^-}`$ is 0, and $`E_g`$ less it on p-Si), crossed at the emission velocity: a
`velocity` link, $`N_{\mathrm{in}} = v\,(c_{\mathrm{eq}} - c)`$ ([contacts](device.md#contacts)). With
`'equilibrium'` links (an infinite velocity) it's the diffusion theory instead, 21 to 27 times the
current here.

```js
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, Si = semiconductor('Si');
const phiB = 0.85, A = 1.12e6; // the barrier (V); the effective Richardson constant A** for n-Si, A/(m²K²) (Sze's; A* from the masses, 2.2 × 120 A/(cm²K²), is 2.4× it)
const v = (A * T * T) / (FARADAY * Si.materials.Si.species['e-'].cRef); // Bethe's emission velocity, 2.2e4 m/s (cRef is N_c)
const dev = compile({
  T,
  library: [Si],
  regions: [{ name: 'n', material: 'Si', length: units.um(2), donors: units.perCm3(1e16) }],
  contacts: {
    left: {
      V: 0, terminal: 'e-',
      species: { 'e-': { type: 'velocity', v }, 'h+': { type: 'velocity', v, offset: 0 } },
      phi: { type: 'pinned', zeroCharge: phiB }, // E_c − E_F at the metal
    },
    right: ohmic({ V: 0 }),
  },
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
let s = dev.solve();
for (const V of [0.1, 0.2, 0.3]) {
  s = dev.solve({ from: s, V: { left: V } }); // the metal positive: forward
  const J = s.terminals.left.current, te = A * T * T * Math.exp(-phiB / VT) * Math.expm1(V / VT);
  console.log(`${V} V: J ${J.toExponential(3)} A/m², thermionic emission ${te.toExponential(3)}`); // => 2.397e-2, 1.166e+0, 5.546e+1 (a few percent below: the depletion region in series)
}
```

The same `velocity` link at an ohmic contact is its surface recombination velocity.

## a MOS capacitor

The gate is a metal region with a capacitive face to the oxide (a metal screens within Å, so C is
large) and the gate's alignment as `zeroCharge`. In 1D nothing supplies the inversion layer's
electrons (a MOSFET's source and drain do), so a port holds their level at the surface: the
low-frequency C–V at any frequency. Without it, the high-frequency curve shows above the minority
supply's knee (generation, or diffusion from the back contact). The capacitance is read from
[`impedance`](device.md#impedance) at the gate.

```js
import { compile, units, EPS0, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor, metal, vacuumZeroCharge } from 'driftlet/kit';

const tox = units.nm(10), Cox = (3.9 * EPS0) / tox, NA = units.perCm3(1e17), L = units.um(1);
const mos = (zeroCharge) => ({
  T: 300,
  library: [semiconductor('Si'), metal('Al')],
  materials: { SiO2: { epsr: 3.9, species: {} } }, // an insulator: no mobile species
  regions: [
    { name: 'Si', material: 'Si', length: L, acceptors: NA },
    { name: 'oxide', material: 'SiO2', length: tox },
    { name: 'gate', material: 'Al', length: units.nm(20) },
  ],
  interfaces: {
    'Si|oxide': { dipole: 0 }, // the oxide has no levels of its own, so any alignment does
    'oxide|gate': { capacitance: { C: 10, zeroCharge } },
  },
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) }, // the back contact; the gate's terminal
  ports: { channel: { region: 'Si', window: [L - units.nm(1), L], V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } } },
  grid: { hmin: units.nm(0.25), hmax: units.nm(50), ratio: 1.15 },
});
// The gate's alignment from vacuum levels: Al's work function 4.1 eV, Si's electron affinity 4.05 eV.
const zc = vacuumZeroCharge(mos(0), 4.1, { material: 'Si', anchor: 'e-', offset: 4.05 });
const dev = compile(mos(zc));
let s = dev.solve();
const VFB = zc + s.phi[0]; // flat band: the gate's zeroCharge above the bulk's φ
const C = (r) => -1 / (2 * Math.PI * 1e3 * dev.impedance({ from: r, f: 1e3 }).Z.im[0]); // F/m², at the gate
for (const Vg of [-2, VFB, 0, 0.4, 2]) {
  s = dev.solve({ from: s, V: { right: Vg } });
  console.log(`V_G ${Vg.toFixed(3)} V: C/C_ox ${(C(s) / Cox).toFixed(3)}`); // => 0.950, 0.701, 0.270, 0.400, 0.973
}
// At flat band the silicon is a capacitor of ε/L_D, its Debye length's.
const LD = Math.sqrt((11.9 * EPS0 * GAS_CONSTANT * 300) / (FARADAY * FARADAY * NA));
console.log(`flat band, theory: ${(1 / (1 + (Cox * LD) / (11.9 * EPS0))).toFixed(3)}`); // => 0.701
```

The gate metal's charge is `r.electrodes['oxide|gate'].charge` (C/m²). Draw it with
`bandDiagram(r, { energy: true, phi: ['oxide'] })`: across an insulator φ is the line to draw.

## a thin-film transistor (a capacitance along a channel)

A **port with a `capacitance`** holds charge $`\sigma = C\,(V - \mathtt{zeroCharge} - \phi)`$ per area of
electrode along its window, balanced by the region's ([a capacitance through a window](device.md#a-capacitance-through-a-window)):
a gate along a channel, a porous electrode's double layer. Here x runs from source to drain with
the gate spread along it, which is the gradual-channel approximation. In a strictly neutral film
($`\varepsilon = 0`$) of Boltzmann electrons its current has a closed form, the sheet charge
$`Q = Fct`$ integrated over the electrons' level V from source to drain,

```math
I_D = \frac{W}{L}\,\mu \int_0^{V_D} Q\,dV, \qquad Q = C\left(V_G - \mathtt{zeroCharge} - V - V_T \ln\frac{Q}{F t\, c_{\mathrm{ref}}}\right),
```

which the solve reproduces past pinch-off too, where a real transistor's 2D field takes over.

```js
import { compile, GAS_CONSTANT, FARADAY } from 'driftlet';

const T = 300, VT = (GAS_CONSTANT * T) / FARADAY;
const t = 20e-9, L = 10e-6, W = 100e-6, C = 1e-3, mu = 1e-3, cRef = 46, zeroCharge = 0.3; // film, length, width (m); F/m² of gate; m²/(V·s); mol/m³; V
const end = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'uncharged' }; // the film continues past it
const tft = compile({
  T,
  species: [{ name: 'e-', z: -1, cRef }], // an undoped film's electrons (N_c 2.8e19 cm⁻³)
  materials: { film: { epsr: 0, species: { 'e-': { D: mu * VT, mu0: 0 } } } }, // ε = 0: F·c·t balances σ
  regions: [{ name: 'channel', material: 'film', length: L }],
  contacts: { left: end, right: end }, // source, drain
  ports: { gate: { region: 'channel', V: 0, area: 1 / t, capacitance: { C, zeroCharge } } },
  grid: { hmin: L / 2000, hmax: L / 100, ratio: 1.05 }, // fine at the drain, where it pinches off
});
// the closed form: Q at each electron level V by Newton, then the integral by the midpoint rule
const Q = (Vg, V) => {
  let q = C * VT;
  for (let k = 0; k < 60; k++) q = Math.max(q - (q - C * (Vg - zeroCharge - V - VT * Math.log(q / (FARADAY * t * cRef)))) / (1 + (C * VT) / q), 1e-30);
  return q;
};
const gradual = (Vg, Vd, n = 4000) => (W / L) * mu * (Vd / n) * Array.from({ length: n }, (_, k) => Q(Vg, ((k + 0.5) / n) * Vd)).reduce((a, b) => a + b);
// The output characteristic at V_G = 2 V: linear, then saturating past V_D ≈ V_G − 0.3 V.
let s = tft.solve({ V: { gate: 2 } });
for (const Vd of [0.1, 0.5, 1, 1.5, 2, 3]) {
  s = tft.solve({ from: s, V: { right: Vd } });
  const I = s.terminals.right.current * t * W; // per m² of the film's section, into the device at the drain
  console.log(`V_D ${Vd.toFixed(1)} V: I_D ${(I * 1e6).toFixed(2)} µA, gradual channel ${(gradual(2, Vd) * 1e6).toFixed(2)}`); // => 1.75 µA, channel 1.75, 7.77 µA, channel 7.77, 13.10 µA, channel 13.10, 16.01 µA, channel 16.00, 16.69 µA, channel 16.68, 16.69 µA, channel 16.68
}
```

The ends are `phi: 'uncharged'` (no displacement into them, the film continuing past): `'bulk'`
would hold the end node neutral by its electrons alone, and is refused. The plate's charge per
area of electrode at node g is `C * (Vg - zeroCharge - s.phi[g])`; its total is
`s.terminals.gate.charge`. To sweep the gate, call with it: `tft.solve({ from: s, V: { gate: Vg } })`.
An organic electrochemical transistor is the same with a volumetric capacitance C*:
`area: 1 / t, capacitance: { C: Cstar * t }`.

## traps in a layer of holes alone (a space-charge-limited diode)

An organic layer with holes and no dopant can't be neutral anywhere, so a `'bulk'` contact law
can't hold at its ends: **pinned contacts** set the hole density at each edge instead
(`zeroCharge` = −barrier for holes of $`\mu^\circ = 0`$, density $`N_v e^{-\mathrm{barrier}/kT}`$). A **trap**
is two immobile species, empty and filled, and a reaction between them; its depth is the filled
one's $`\mu^\circ`$. In a steady state immobile traps sit at their reaction's equilibrium at every
node, under current too, so their filling is exactly $`p/(p + p_1)`$; past the trap-filled limit
the current climbs toward the trap-free space-charge-limited one. (The kit's
[`trap()`](kit.md#traps) writes a trap for a semiconductor with both carriers.)

```js
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';

const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, Nv = units.perCm3(1e21), Nt = units.perCm3(1e17), Et = 0.45;
// Holes alone (an organic semiconductor's), and a trap level Et above the valence band: empty T0,
// filled T+, h⁺ + T0 = T+. The filled one's μ° below the empty's sets the depth.
const lib = {
  species: [{ name: 'h+', z: 1, cRef: Nv }, { name: 'T0', z: 0, cRef: 1 }, { name: 'T+', z: 1, cRef: 1 }],
  materials: { org: { epsr: 3, species: { 'h+': { D: 1e-8 * VT, mu0: 0 }, T0: { D: 0, mu0: 0 }, 'T+': { D: 0, mu0: -units.eV(Et) } } } },
};
// Pinned contacts set the hole density at each edge: Nv at the anode, Nv·e^(−0.5 eV/kT) at the cathode.
const contact = (barrier) => ({ V: 0, terminal: 'h+', species: { 'h+': 'equilibrium' }, phi: { type: 'pinned', zeroCharge: -barrier } });
const diode = (traps) => compile({
  T, library: [lib],
  regions: [{ name: 'layer', material: 'org', length: 100e-9, c0: { T0: Nt / 2, 'T+': Nt / 2 } }],
  contacts: { left: contact(0), right: contact(0.5) },
  bulkReactions: traps ? [{ equation: 'h+ + T0 = T+', kf: { org: 1e6 } }] : [],
  grid: { hmin: 0.01e-9, hmax: 1e-9, ratio: 1.15 },
});
const trapped = diode(true), free = diode(false);
const p1 = Nv * Math.exp(-Et / VT); // the hole density at which a trap is half full
let s = trapped.solve(), f = free.solve();
for (const V of [1, 3, 10]) {
  s = trapped.solve({ from: s, V: { left: V } });
  f = free.solve({ from: f, V: { left: V } });
  // Immobile traps in a steady state sit at their reaction's equilibrium at every node: T+/Nt = p/(p + p1).
  const off = Math.max(...s.c['h+'].map((p, g) => Math.abs(s.c['T+'][g] / Nt - p / (p + p1))));
  const J = s.terminals.left.current, mid = s.x.length >> 1;
  console.log(`${V} V: J ${J.toExponential(3)} A/m², ${(J / f.terminals.left.current).toFixed(3)} of the trap-free; traps ${(100 * s.c['T+'][mid] / Nt).toFixed(1)}% full mid-layer; occupancy off p/(p + p1) by ${off.toExponential(1)}`); // => 0.050 of, 57.5% full, 0.260 of, 99.7% full, 0.796 of, 100.0% full
}
```

## a lamp switched off: the photovoltage's decay

Light a wafer at open circuit, switch the lamp off and watch the voltage fall: what is left to take the
pairs is recombination, so the slope gives the lifetime. Between contacts that each take one carrier, a
slab lit evenly stays uniform, its voltage the splitting of the quasi-Fermi levels,
$`V = V_T \ln(np/n_i^2)`$. While the pairs outnumber the dopants, $`n \approx p \propto e^{-t/(\tau_n + \tau_p)}`$
and $`V`$ falls at $`2V_T/(\tau_n + \tau_p)`$; once the holes are the dopants' again, only $`n`$ falls, at the
minority lifetime's $`V_T/\tau_n`$. Silicon's own Auger recombination takes a share that grows as the
pairs squared, 4% of them here at first, and by $`10^{18}`$ cm⁻³ most: then the first slope is Auger's and
the lifetime read from it is short. `light` is a multiple of the definition's, so 0 is the lamp off.

```js
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, tauN = 10e-6, tauP = 1e-6;
const dev = compile({
  T,
  library: [semiconductor('Si')],
  regions: [{ name: 'base', material: 'Si', length: units.um(10), acceptors: units.perCm3(1e15) }],
  contacts: {
    left: ohmic({ carriers: ['e-'], phi: 'uncharged', V: 0 }), // takes electrons alone, and no field of its own
    right: ohmic({ carriers: ['h+'], phi: 'uncharged' }),
  },
  bulkReactions: [
    { equation: 'e- + h+ = 0', srh: { Si: { tauN, tauP } } },
    { equation: 'e- + h+ = 0', auger: { Si: { Cn: units.cm6PerS(2.8e-31), Cp: units.cm6PerS(9.9e-32) } } }, // Dziewior and Schmid, Appl. Phys. Lett. 31, 346 (1977)
  ],
  light: { lamp: { material: 'Si', rate: units.perCm3(1e17) / (tauN + tauP) } }, // a flash, some 50 suns: 10¹⁷ cm⁻³ of pairs
  grid: { hmin: units.um(0.5), hmax: units.um(0.5) },
});
const lit = dev.solve({ I: { right: 0 } }); // open circuit, under the lamp
const run = dev.advance({ from: lit, light: 0, by: 160e-6, record: { every: 2e-6 } });
const { t } = run.trace, V = run.trace.terminals.right.V;
const slope = (a, b) => (V[a] - V[b]) / (t[b] - t[a]) / 1e3; // V/ms, between two rows
console.log(`lit: ${V[0].toFixed(3)} V; 160 µs on: ${V.at(-1).toFixed(3)} V`); // => 0.828 V; 160 µs on: 0.307 V
// the lifetimes, read off the curve: 2V_T over the first slope, V_T over the last
console.log(`at first ${slope(0, 5).toFixed(2)} V/ms: τn + τp = ${((2e3 * VT) / slope(0, 5)).toFixed(1)} µs, ${((tauN + tauP) * 1e6).toFixed(1)} put in`); // => 4.75 V/ms: τn + τp = 10.9 µs, 11.0 put in (Auger's share takes the difference)
console.log(`at last ${slope(75, 80).toFixed(2)} V/ms: τn = ${((1e3 * VT) / slope(75, 80)).toFixed(1)} µs, ${(tauN * 1e6).toFixed(1)} put in`); // => 2.59 V/ms: τn = 10.0 µs, 10.0 put in
```

For a lamp that flashes or is chopped, `light` takes the waveforms a voltage does:
`light: { lamp: pulse({ width: 1e-6, amplitude: 1 }) }`, or `square(…)`. A real junction's decay bends
away from these lines at low voltage, where its depletion layer gives back the charge it stored: add the junction and
it does.

## two silver electrodes in silver nitrate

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

## a battery's electrolyte at a current, changed while it runs

A lithium salt between two lithium electrodes: Li⁺ enters and leaves, the anion can't, so a current piles salt up at one end and
drains the other. Steady, the concentration is a straight line, $`c_0 \mp JL/(4FD_+)`$ at its ends, and the cell
reads $`2(RT/F)\ln(c_L/c_0)`$ of the two. Past $`J_{lim} = 4FD_+c_0/L`$ there is no steady state: the salt at one
electrode runs out at Sand's time, and the call that meets it refuses.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';

const T = 298.15, c0 = 1000, L = 100e-6, D = { 'Li+': 4e-11, 'PF6-': 8e-11 }; // 1 M; round numbers, not data
const electrode = { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium', 'PF6-': 'blocked' }, phi: 'bulk' };
let dev = compile({
  T,
  species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'PF6-', z: -1, cRef: 1000 }],
  materials: { liquid: { epsr: 0, species: { 'Li+': { D: D['Li+'], mu0: 0 }, 'PF6-': { D: D['PF6-'], mu0: 0 } } } }, // neutral
  regions: [{ name: 'cell', material: 'liquid', length: L, c0: { 'PF6-': c0 } }],
  contacts: { left: electrode, right: electrode },
  grid: { hmin: 0.3e-6, hmax: 3e-6 },
});

// On a page: one frame per requestAnimationFrame. The current goes in each call, since live().set() solves for the
// steady state, and a slider that changes the cell is an edit, the salt carried across with its clock.
let s = dev.solve(); // at rest
const run = (by, J) => { // J in A/m² (10 A/m² is 1 mA/cm²): + into the right electrode, deposited on the left
  const r = dev.advance({ from: s, by, I: { right: J }, promise: false }); // (a page adds budgetMs: 10)
  if (r.ok) s = r; // a refusal leaves s the last good frame: say r.reason, and stop the clock
  return r;
};
const change = (patch) => { const next = dev.edit(patch); s = next.carry(s); dev = next; };
const ends = () => [s.c['Li+'][0], s.c['Li+'].at(-1)].map((c) => (c / 1000).toFixed(3)).join(' and '), mV = () => ((s.terminals.right.V - s.terminals.left.V) * 1e3).toFixed(2);
const steady = (J, len) => { const d = (J * len) / (4 * FARADAY * D['Li+']); return `${((c0 - d) / 1000).toFixed(3)} and ${((c0 + d) / 1000).toFixed(3)} M, ${(((2 * GAS_CONSTANT * T) / FARADAY) * Math.log((c0 + d) / (c0 - d)) * 1e3).toFixed(2)} mV`; };

run(400, 30); // 3 mA/cm², long past L²/(π²·D_salt) = 19 s
console.log(`100 µm: ${ends()} M, ${mV()} mV; expected ${steady(30, L)}`); // => 100 µm: 0.806 and 1.194 M, 20.23 mV; expected 0.806 and 1.194 M, 20.23 mV
change({ 'regions/cell/length': 3 * L }); // the electrodes pulled apart mid-run: the same concentrations, over three times the length
console.log(`at once at 300 µm: ${ends()} M`); // => 0.806 and 1.194 M
run(3000, 30);
console.log(`later: ${ends()} M, ${mV()} mV; expected ${steady(30, 3 * L)}`); // => 0.417 and 1.583 M, 68.54 mV; expected 0.417 and 1.583 M, 68.55 mV

// Too fast: 30 mA/cm² through 100 µm, twice the limit, from rest, in frames of 0.1 s until the salt is gone.
change({ 'regions/cell/length': L });
s = dev.solve();
const start = s.time ?? 0;
while (s.c['Li+'][0] > 0.01 * c0 && run(0.1, 300).ok);
const tPlus = D['Li+'] / (D['Li+'] + D['PF6-']), Dsalt = 2 * tPlus * D['PF6-'];
const sand = Math.PI * Dsalt * ((FARADAY * c0) / (2 * 300 * (1 - tPlus))) ** 2;
console.log(`the salt runs out at ${(s.time - start).toFixed(1)} s; Sand's time ${sand.toFixed(1)} s`); // => 9.7 s; Sand's time 9.7 s
```

## a cyclic voltammogram

[llms.txt](../llms.txt)'s electrode in a stirred solution, driven by `triangle({ from, to, period })`:
the period is 2|to − from| over the scan rate, the scan starts at `from` at t = 0 from a solve
there, and the trace records a point every millivolt of sweep. For a diffusion peak
(Randles–Ševčík) the stagnant layer must be well past $`\sqrt{D t_{\mathrm{scan}}}`$, a few
hundred µm; a 20 µm layer gives a thin-layer wave.

```js
import { compile, GAS_CONSTANT, FARADAY } from 'driftlet';
import { ohmic, bath, half, aqueous, metal, AgAgCl, IONS, triangle } from 'driftlet/kit';

// Fe²⁺ alone (10 mM, a trace of Fe³⁺) in 1 M HCl (Fe³⁺ needs acid), swept at 0.1 V/s 0.3 V either side
// of E°, a stagnant layer five diffusion lengths deep. k0 is made fast (10: 1 cm/s) to show the reversible limit.
const c = 10, nu = 0.1, VT = (GAS_CONSTANT * 298.15) / FARADAY;
const bulk = { 'H+': 1000, 'Cl-': 1000 + 2 * c + 3e-3, 'Fe3+': 1e-3, 'Fe2+': c };
const dev = compile({
  T: 298.15,
  library: [aqueous(['H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [
    { name: 'Pt', material: 'Pt', length: 1e-6 },
    { name: 'layer', material: 'water', length: 250e-6, c0: bulk },
  ],
  interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 10 }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(bulk, { reference: AgAgCl, V: 0 }) },
  grid: { hmin: 10e-9, hmax: 2e-6 },
});
const E0 = 0.769 - (0.2222 - VT * Math.log(1.02)); // E° against the wire (E°(AgCl/Ag) at a(Cl⁻) = 1.02)
const from = E0 - 0.3, to = E0 + 0.3, period = (2 * (to - from)) / nu;
const sweep = (dev) => {
  const start = dev.solve({ V: { left: from } }); // at rest where the scan starts
  const run = dev.advance({ from: start, by: period, V: { left: triangle({ from, to, period }) }, record: { every: 1e-3 / nu } });
  const { V: E, current: I } = run.trace.terminals.left, ka = I.indexOf(Math.max(...I)), kc = I.indexOf(Math.min(...I)); // E against the wire; anodic positive
  return { peak: I[ka], Ea: E[ka], apart: ((E[ka] - E[kc]) * 1e3).toFixed(1) };
};
const { peak, Ea, apart } = sweep(dev);
const D = IONS['Fe2+'].D, Ehalf = E0 + VT * Math.log(Math.sqrt(D / IONS['Fe3+'].D));
console.log(`peak ${peak.toFixed(2)} A/m², Randles–Ševčík ${(0.4463 * FARADAY * c * Math.sqrt((nu * D) / VT)).toFixed(2)}`); // => 22.68, 22.78
console.log(`at E½ + ${((Ea - Ehalf) * 1e3).toFixed(1)} mV; peaks ${apart} mV apart`); // => 28.8 mV, 58.0 mV
// Real platinum is slower, 5e-3 cm/s (measured 1e-3 to 3e-2; Tanaka and Tamamushi, Electrochim. Acta 9, 963 (1964)).
const real = sweep(dev.edit({ 'interfaces/Pt|layer/reactions/0/k0': 0.05 }));
console.log(`on platinum: peak ${real.peak.toFixed(2)} A/m², peaks ${real.apart} mV apart`); // => 20.67 A/m², peaks 100.0 mV apart
```

The fast peak is 0.4% under Randles–Ševčík, 0.3 mV past its 28.5 mV (1.109 RT/F), and the peaks are
58.0 mV apart, against 57.7 for a reversible wave reversed 300 mV past E½. On real platinum the couple is
quasi-reversible at this rate: lower peaks, pushed apart. Each sweep is one call
under the accuracy promise (about 1,500 steps, 5 s on a desktop CPU): a page animates the same
sweep a frame at a time, one `advance` with `budgetMs` and `promise: false` per frame (llms.txt's
Transients). The layer's resistance is in series, so a layer deep enough for a slider's slowest
scan widens the peak spacing at its fastest, by several mV at 0.5 V/s through a millimetre of 1 M
KCl, about a third of that in HCl: check the spacing at the fast end, or say on the page why it grows. A double layer
(`capacitance` with `zeroCharge`, and `diffuse`) adds the charging current, its C_dl in the
impedance, and Frumkin's effect.

## a battery particle discharging

A battery's insertion electrode is a conductor holding neutral Li⁰ on a lattice of `cMax` sites,
described by its OCV curve ([statistics](statistics.md)): here one particle of a cathode, a sphere,
the single-particle model, with a real NMC811's size, sites, diffusivity and rate. Its curve is an ideal
solution's instead, flat near 4 V, so that the answers have a closed form. Li⁺ comes in from the electrolyte through a port's reaction at the
surface; the electrons come in through the current collector, a contact there too (so the current
into the device is negative to discharge a cathode). With no steady state while a current flows,
it's `advance()`d, `until` its voltage is down to a cutoff. Inserting into a host, the
reaction's transition state takes a vacant site: $`i_0 = F k_0\,\theta^\alpha(1-\theta)^{1-\alpha}`$ at
a filling θ, so half of F·k0 at θ = ½, 3.4 A/m² here: at 1C the crossing and the diffusion each take tens of mV,
which the voltage halfway is split into below. Where the curve slopes more than an ideal solution's, the lithium spreads
faster than `D`, by $`\theta(1-\theta)\,(F/RT)\,|dE/d\theta|`$: 1 here, 10 for a volt across the range at θ = ½.
To charge it as a phone is charged, turn the current round `until` V is `{ above: … }`, then hold that `V` `until` the
`current` is `{ below: … }` a twentieth.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY;
// NMC811 in an LG M50 cell (Chen et al., J. Electrochem. Soc. 167, 080534 (2020), as PyBaMM has it): m, m²/s, mol/m³ of sites
const R = 5.22e-6, D = 4e-15, cMax = 63104, x0 = 0.1, skin = 10e-9; // (x0 the starting fill; skin the window's depth, m)
const k0 = (3.42e-6 * Math.sqrt(1000) * cMax) / FARADAY; // its i₀ = 3.42e-6 √(c_e c (cMax − c)), in 1 M Li⁺: 7.1e-5 mol/(m²·s)
const E = (x) => 4 - VT * Math.log(x / (1 - x)), xs = Array.from({ length: 99 }, (_, k) => (k + 1) / 100);
const ocv = { x: xs, E: xs.map(E) }; // V against Li: an ideal solution's
const dev = compile({
  T,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: {
    // mu0 near μ on the curve (−F·E at half full): the reaction's rate reads the activity against it
    host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D, mu0: -4 * FARADAY, cMax, ocv } } },
  },
  geometry: { type: 'spherical', r0: 0 }, // x is the radius; currents are totals (A)
  regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: x0 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } }, // the collector; the centre sealed
  ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0 }] } },
  grid: { hmin: R / 400, hmax: R / 40 },
});
const volts = (r) => r.terminals.right.V - r.terminals.electrolyte.V; // the cell's voltage against Li
const rest = dev.solve(); // at open circuit, keeping its c0
console.log(`rest ${volts(rest).toFixed(4)} V, OCV ${E(x0).toFixed(4)}`); // => 4.0565, 4.0565
const Q = FARADAY * cMax * (4 / 3) * Math.PI * R ** 3, mV = (v) => (1e3 * v).toFixed(1); // C per unit x
for (const C of [0.2, 1, 5]) {
  const I = -(C * (1 - x0) * Q) / 3600, i = -I / (4 * Math.PI * R * R), q = i / FARADAY; // a C-rate; A/m² of its surface; the flux in, mol/(m²·s)
  const run = (from, to) => { // to a time, or to the cutoff if that comes first
    const r = dev.advance({ from, to, I: { right: I }, until: { V: { right: { below: 3.7 } } } });
    if (!r.ok) throw new Error(r.reason);
    return r;
  };
  let s = run(rest, 1800 / C), halfway = '';
  if (!s.stopped) {
    // Halfway: a constant flux q into a sphere of constant D makes a quasi-steady parabola, the surface qR/(5D)
    // above the mean, once t ≫ R²/(π²D) (700 s here), and i = 2 i₀ sinh(η/2V_T) crosses it. (An ideal host's chemical diffusivity is D.)
    const mean = (1 + x0) / 2, x = mean + (q * R) / (5 * D * cMax), eta = 2 * VT * Math.asinh(i / (2 * FARADAY * k0 * Math.sqrt(x * (1 - x))));
    halfway = `; halfway ${mV(E(mean) - volts(s))} mV down, ${mV(E(mean) - E(x))} of it diffusion and ${mV(eta)} the surface's reaction`;
    s = run(s, 7200 / C);
  }
  console.log(`${C}C: ${((100 * (-I * s.time)) / Q / (1 - x0)).toFixed(0)}% of the capacity${halfway}`); // => 97%, 6.4 mV, 2.4 of, 4.0 the, 87%, 32.7 mV, 12.3 of, 20.6 the, 48%
}
```

At 5C the surface fills while the particle's middle is as empty as it began, so the voltage reaches the
cutoff before halfway. The `mu0` matters: left at 0, 4 V from the curve, the reaction's exchange rate is
about e⁻⁷⁸ of `k0`, nothing can pass, and the first `advance` refuses at t = 0, naming the `mu0`
(`advance.jump`).

## corrosion under a drop (an electrode spread through a film)

A **port with reactions** is an electrode spread through a strictly neutral region: a metal under
a film of water, a crevice's walls, a porous electrode
([electrodes spread through a window](device.md#electrodes-spread-through-a-window)). Its
`terminal` is the metal's carrier, `area` its area per volume (1/h under a film h thick), each
reaction Butler–Volmer per area, and a `capacitance` the double layer. A
**[`geometry`](device.md#geometry)** gives the device a cross-section A(x): here x is the radius of
a drop, $`A = 2\pi r\,h(r)`$, and currents and amounts become totals (A, mol).

The drop thins toward its rim, so the iron's area per volume (1/h) and the O₂ supply through its
top ($`D c_{\mathrm{sat}}/h^2`$) vary along x. In 2.0.0 a port's `area` and a bulk reaction's `kf` are
single numbers (profiles are 2.x), so the drop is cut into rings: each a region of its own copy of
the water (a rate constant is per material) over its own stretch of iron, a port at its mid-radius
height. Every ring's port held at `V: 0` makes them one metal.

```js
import { compile, GAS_CONSTANT } from 'driftlet';
import { aqueous, polarization, H2O } from 'driftlet/kit';

// Salt water on iron: a drop 3 mm across. The iron dissolves and reduces O₂, which comes in from
// the air through the drop's top, fastest at the thin rim: the centre corrodes, the rim doesn't.
// (The k0 are illustrative, chosen to put the iron in the range of steel in sea water, about −0.4 V vs SHE.)
const T = 298.15, RT = GAS_CONSTANT * T, R = 3e-3, h0 = 1e-3, cO2 = 0.26, D = 2e-9;
const height = (r) => Math.max(h0 * (1 - (r / R) ** 2), 0.02 * h0); // the drop's
const lib = aqueous(['Na+', 'Cl-', 'Fe2+', 'OH-', 'H+'], { epsr: 0 }); // strictly neutral water
lib.species.push({ name: 'O2', z: 0, cRef: 1000 }, { name: 'e-', z: -1 }); // e⁻: the iron's, in no material
lib.materials.water.species.O2 = { D, mu0: 16.4e3 };
// six rings, each a region of its own copy of the water (for its O₂ supply) over its own stretch of iron
const rings = [0, 1, 2, 3, 4, 5].map((k) => ({ name: `ring${k}`, r: ((k + 0.5) / 6) * R }));
for (const { name } of rings) lib.materials[name] = lib.materials.water;
const perRing = (f) => Object.fromEntries(rings.map((ring) => [ring.name, f(ring)]));
const reactions = [
  { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5 },
  { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O }, k0: 3e-9, alpha: 0.125 }, // H2O: water's μ, −237.129 kJ/mol
];
const r = Array.from({ length: 61 }, (_, j) => (j / 60) * R);
const dev = compile({
  T,
  library: [lib],
  geometry: { area: { x: r, values: r.map((x) => 2 * Math.PI * x * height(x)) } }, // ions squeeze through the thin rim
  regions: rings.map(({ name }) => ({ name, material: name, length: R / 6, c0: { 'Na+': 500, 'Cl-': 500 + 2e-6, 'Fe2+': 1e-6, 'OH-': 1e-4, 'H+': 1e-4, O2: cO2 } })),
  bulkReactions: [
    { equation: 'H+ + OH- = H2O', fixed: { H2O }, kf: perRing(() => 1.4e8) },
    // O₂ from the air through the drop: a rate k_f (1 − c/c_sat), k_f = D c_sat/h² (not a port's
    // exchange link, whose rate is linear in μ rather than c)
    { equation: 'Air = O2', fixed: { Air: 16.4e3 + RT * Math.log(cO2 / 1000) }, kf: perRing(({ r }) => (D * cO2) / height(r) ** 2) },
  ],
  ports: perRing(({ name, r }) => ({
    region: name, terminal: 'e-',
    V: 0, // the only metal and the only path for current, so it passes none: held, it fixes the level φ is read against
    area: 1 / height(r), // m² of iron per m³ of water
    capacitance: { C: 0.2, zeroCharge: -0.4 }, // the double layer, uncharged near the iron's rest: the potential moves continuously
    reactions,
  })),
  grid: { hmin: 5e-6, hmax: 60e-6, ratio: 1.2 },
});
const sol = dev.advance({ by: 600 }); // ten minutes from the drop as it lands, the c0 written
console.log(`iron at ${(-sol.phi[0]).toFixed(3)} V against the water at the centre (SHE, with table μ°)`); // => -0.423
// each ring's net current into the water (A in all, with the geometry): anodic +
console.log(rings.map(({ name }) => (1e6 * sol.terminals[name].current).toFixed(2)).join(', '), 'µA from the centre out'); // => 0.27, 0.77, 1.17, 1.28, 0.37, -3.85
// The Evans diagram at the centre: each reaction's current with the iron's level moved, the water held.
const levels = [-0.55, -0.5, -0.45, -0.4].map((v) => v + sol.phi[0]);
const evans = polarization(sol, { port: 'ring0', x: 0 }, levels);
evans.reactions.forEach((rx, q) => console.log(`${reactions[q].equation}: ${rx.current.map((i) => i.toFixed(2)).join(', ')} A/m²`)); // => -0.51, -0.05, 0.18, 1.36, -2.32, -0.88
```

The centre rings are anodes and the rim the cathode, their currents summing to zero. Within a ring
each node can be a net anode or cathode too: `sol.ports[name].nodeCurrent` reads which. Species can
take an electrode's surface sites (`surface`, Langmuir coverages), and a reaction with
`bare: true` runs only on bare metal: a passive film
([an electrode's surface](device.md#an-electrodes-surface-adsorbates-and-passive-films)).

## an electrode's double-layer capacitance (Gouy–Chapman–Stern)

A blocking metal in dilute KCl, the solution strictly neutral (`epsr: 0`) and the face's double
layer below the grid: a Stern layer (`capacitance: { C, zeroCharge }` on the metal's face) and its
diffuse layer (`diffuse: { epsr }`; [faces next to a conductor](device.md#faces-next-to-a-conductor)).
The capacitance from `impedance()` at a low frequency has the classic minimum at the potential of
zero charge, where the diffuse layer is thickest, and follows Stern and Gouy–Chapman in series,
$`1/C = 1/C_H + 1/(\varepsilon\kappa\cosh(F\psi/2RT))`$, with the drop ψ the result reports. (The
salt the layer takes in or gives up comes from the bath by diffusion: at 0.1 Hz across this
100 µm it shows, 2e-5 at ±0.2 V.)

```js
import { compile, EPS0, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, bath, aqueous, metal } from 'driftlet/kit';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, CH = 0.2, epsr = 78.4; // a Stern layer of 20 µF/cm²
const salt = { 'K+': 10, 'Cl-': 10 }; // 10 mM KCl
const dev = compile({
  T,
  library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Pt')],
  regions: [
    { name: 'Pt', material: 'Pt', length: 1e-6 },
    { name: 'water', material: 'water', length: 100e-6, c0: salt },
  ],
  interfaces: { 'Pt|water': { capacitance: { C: CH, zeroCharge: 0 }, diffuse: { epsr } } }, // zeroCharge: V_F − φ_plane at zero charge
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(salt, { reference: 'Cl-', V: 0 }) },
  grid: { hmin: 1e-6, hmax: 10e-6 },
});
// The potential of zero charge: the metal's level at the solution's φ beside the face (zeroCharge 0).
let s = dev.solve();
const pzc = s.phi[s.region.indexOf(1)]; // (r.region[g] is each node's region, by index)
const kappa = Math.sqrt((2 * FARADAY ** 2 * 10) / (epsr * EPS0 * GAS_CONSTANT * T)); // 1/Debye length
for (const E of [-0.2, -0.1, 0, 0.1, 0.2]) {
  s = dev.solve({ from: s, V: { left: pzc + E } });
  const psi = s.interfaces['Pt|water'].diffuse.right.psi; // the diffuse layer's drop
  const f = 1e-3, { Z } = dev.impedance({ from: s, f }), C = -1 / (2 * Math.PI * f * Z.im[0]);
  const gcs = 1 / (1 / CH + 1 / (epsr * EPS0 * kappa * Math.cosh(psi / (2 * VT))));
  console.log(`${E.toFixed(1)} V from the pzc: C ${(100 * C).toFixed(3)} µF/cm², Gouy–Chapman–Stern ${(100 * gcs).toFixed(3)}`); // => 14.536, 12.252, 10.662
}
```

## a semiconductor electrode's Mott–Schottky plot

A semiconductor dipped in an electrolyte, the face between them **blocking** (no reactions), with
its **alignment** given (a `dipole`: what puts silicon's levels against the solution's is a
choice, here Si's electron affinity against an absolute SHE, not a datum). Its capacitance from
`impedance()`, read as R and C in series ($`C = -1/\omega Z''`$, as a blocking electrode is), at a
frequency where the space charge is what's measured, $`1/C^2`$ against the voltage across the
depletion range, gives back the doping from the slope and the flat band from the intercept less
kT/q. Start the fit several kT/q above the flat band, where the electrons' tail no longer bends the
line. Past about $`2\phi_F`$ of depletion, holes gather at the face in a steady state (inversion; an
ohmic contact on the electrons alone keeps them out, as a sweep too fast for them would): keep the
fit below it. The [Mott–Schottky demo](https://marklundeberg.com/driftlet/demos/mott-schottky.html)
shows where the line bends or misleads.

```js
import { compile, units, EPS0, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, bath, semiconductor, aqueous } from 'driftlet/kit';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, ND = units.perCm3(1e16);
const water = { 'K+': 100, 'Cl-': 100 }; // 0.1 M KCl
const lib = [semiconductor('Si', { T }), aqueous(['K+', 'Cl-'])];
// the bath's terminal on the SHE scale (without an offset it reads Cl⁻'s own level: the chlorine electrode's scale, 1.36 V above SHE)
const she = -(lib[1].materials.water.species['Cl-'].mu0 + GAS_CONSTANT * T * Math.log(water['Cl-'] / 1000)) / FARADAY;
// n-Si | a blocking face | 40 nm of the solution, resolved | the bath.
const dev = compile({
  T, library: lib,
  regions: [
    { name: 'Si', material: 'Si', length: units.um(2), donors: ND },
    { name: 'water', material: 'water', length: 40e-9, c0: water },
  ],
  interfaces: { 'Si|water': { dipole: 0.39 } }, // the alignment: Si's electron affinity against the solution, an assumption, not data
  contacts: { left: ohmic({ V: 0 }), right: bath(water, { reference: 'Cl-', V: 0, offset: she }) },
  grid: { hmin: 0.1e-9, hmax: 5e-9, ratio: 1.1 },
});
let s = dev.solve();
const pts = [];
for (const V of [0.1, 0.2, 0.3, 0.4]) { // V against SHE, the silicon positive: its electrons pushed back, a depletion layer
  s = dev.solve({ from: s, V: { left: V } });
  const { f, Z } = dev.impedance({ from: s, f: 1e5 }); // 100 kHz: the space charge, the double layer in series negligible
  const C = -1 / (2 * Math.PI * f[0] * Z.im[0]); // read as R and C in series, as a blocking electrode is
  pts.push([V, 1 / C ** 2]);
}
// 1/C² = 2/(F ε N_D) (V − V_fb − kT/q) in depletion (N_D in mol/m³, as driftlet's are)
const slope = (pts.at(-1)[1] - pts[0][1]) / (pts.at(-1)[0] - pts[0][0]), V0 = pts[0][0] - pts[0][1] / slope;
console.log(`N_D from the slope: ${units.toPerCm3(2 / (FARADAY * 11.9 * EPS0 * slope)).toPrecision(5)} cm⁻³ (1e16 put in)`); // => 1.0001e+16
// The model's own flat band: where the silicon holds no charge at the face (its displacement 0).
let lo = -1, hi = 0.1;
for (let k = 0; k < 24; k++) {
  const m = (lo + hi) / 2;
  if (dev.solve({ from: s, V: { left: m } }).interfaces['Si|water'].displacement < 0) lo = m;
  else hi = m;
}
console.log(`flat band: ${(V0 - VT).toFixed(4)} V from the intercept less kT/q, ${hi.toFixed(4)} V where the face holds no charge`); // => -0.1858 V from, -0.1858 V where
```

## a concentration cell with transference

Two electrodes reversible to Cl⁻, one held and one at open circuit, with two strengths of HCl
between them meeting at a **liquid junction**. For one salt the voltage doesn't depend on the
junction's profile, so contacts at both ends holding it stationary give the free-diffusion
junction's value: $`E = -2t_+ (RT/F)\ln(a_{\pm,2}/a_{\pm,1})`$, the junction's share
$`(2t_+ - 1)/(2t_+)`$. Activity coefficients go on the water's `statistics`
([statistics](statistics.md)).

Each end is a `bath(c, { reference: 'Cl-' })`. Cl⁻ is held at the terminal's level, and H⁺ sits above
it by HCl's chemical potential per charge, including the excess from the activity model,
$`(\mu^\circ_{\mathrm{H^+}} + \mu^\circ_{\mathrm{Cl^-}} + 2RT\ln(\gamma_\pm c/c_{\mathrm{ref}}))/F`$.

```js
import { compile, FARADAY, GAS_CONSTANT, EPS0, AVOGADRO } from 'driftlet';
import { aqueous, bath, IONS } from 'driftlet/kit';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const tPlus = IONS['H+'].D / (IONS['H+'].D + IONS['Cl-'].D);
for (const activity of [null, { type: 'debye-huckel', species: ['H+', 'Cl-'], epsr: 78.4, a: 0 }]) {
  // strictly neutral water, ε = 0: the junction is 2 mm wide, its double layers nothing to it
  const lib = aqueous(['H+', 'Cl-'], { epsr: 0 });
  if (activity) lib.materials.water.statistics = [activity];
  // the limiting law's ln γ± = −ℓ_B κ/2 (Bjerrum length, Debye κ) at c mol/m³ of HCl
  const eps = EPS0 * (activity?.epsr ?? 1), lB = FARADAY ** 2 / (4 * Math.PI * eps * RT * AVOGADRO);
  const lnGamma = (c) => (activity ? (-lB * Math.sqrt((2 * FARADAY ** 2 * c) / (eps * RT))) / 2 : 0);
  const electrode = (c, drive) => bath({ 'H+': c, 'Cl-': c }, { reference: 'Cl-', ...drive });
  const s = compile({
    T, library: [lib],
    regions: [
      { name: 'dilute', material: 'water', length: 2e-3, c0: { 'H+': 1, 'Cl-': 1 } }, // 1 mM HCl
      { name: 'strong', material: 'water', length: 2e-3, c0: { 'H+': 10, 'Cl-': 10 } }, // 10 mM
    ],
    contacts: { left: electrode(1, { V: 0 }), right: electrode(10, { I: 0 }) },
    grid: { hmin: 1e-7, hmax: 2e-5 },
  }).solve();
  const E = s.terminals.right.V - s.terminals.left.V, theory = -2 * tPlus * VT * (Math.log(10) + lnGamma(10) - lnGamma(1));
  console.log(`${activity ? 'Debye–Hückel' : 'ideal'}: ${(E * 1e3).toFixed(3)} mV, theory ${(theory * 1e3).toFixed(3)}; the junction's share ${((2 * tPlus - 1) / (2 * tPlus)).toFixed(4)}`); // => -97.122 mV, -97.123, -93.731 mV, -93.732
}
```

## a cell membrane's resting potential

A lipid bilayer is a face: a capacitor (1 µF/cm², 0.01 F/m²), its countercharge in a Gouy–Chapman
layer on each strictly neutral side (`diffuse`), crossed by channels with a permeability
(`{ type: 'permeability', P }`, m/s: Goldman–Hodgkin–Katz comes out of it) and by pumps, reactions
with [saturating kinetics](device.md#interfaces). The membrane potential is φ_in − φ_out, read from
`r.phi` at the two ends as below (`interfaces[face].V` is the membrane's own drop, between its
diffuse layers). A species the library lacks (A⁻ here) is added to its piece as plain data.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { bath, aqueous } from 'driftlet/kit';

const T = 310.15, VT = (GAS_CONSTANT * T) / FARADAY;
const out = { 'Na+': 145, 'K+': 5, 'Cl-': 110, 'A-': 40 }; // mM = mol/m³; A⁻: anions that don't cross
const inside = { 'Na+': 12, 'K+': 140, 'Cl-': 10, 'A-': 142 };
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T }); // strictly neutral solutions, D at 37 °C
water.species.push({ name: 'A-', z: -1, cRef: 1000 });
water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
const P = { 'K+': 1e-8, 'Na+': 0.04e-8, 'Cl-': 0.45e-8 }; // m/s, Hodgkin and Katz's ratios
const face = 'outside|cytoplasm';
const sol = compile({
  T,
  library: [water],
  regions: [
    { name: 'outside', material: 'water', length: 1e-6, c0: out },
    { name: 'cytoplasm', material: 'water', length: 5e-6, c0: inside }, // a closed cell: its contents set by leaks and the pump
  ],
  interfaces: {
    [face]: {
      capacitance: { C: 0.01 },
      diffuse: { epsr: 74 }, // water's at 37 °C
      species: { 'K+': { type: 'permeability', P: P['K+'] }, 'Na+': { type: 'permeability', P: P['Na+'] }, 'Cl-': { type: 'permeability', P: P['Cl-'] }, 'A-': 'blocked' },
      // The Na⁺/K⁺ pump (outside on the left): 3 Na⁺ out, 2 K⁺ in per ATP (50 kJ/mol), saturating.
      reactions: [{ equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: 50e3, ADP: 0 }, saturating: { vmax: 1.4e-7, K: { 'Na+': 25.8, 'K+': 1.5 } } }], // (vmax and K chosen, to balance these leaks)
    },
  },
  contacts: { left: bath(out, { reference: 'Cl-' }) }, // the extracellular fluid, held; the cell's far side sealed
  grid: { hmin: 50e-9, hmax: 200e-9 },
}).solve();
const g = sol.x.length - 1, ci = (s) => sol.c[s][g], Vm = sol.phi[g] - sol.phi[0];
// Mullins–Noda: in steady state the pump's 3:2 sets the ratio of the Na⁺ and K⁺ leaks.
const mn = VT * Math.log((1.5 * P['K+'] * out['K+'] + P['Na+'] * out['Na+']) / (1.5 * P['K+'] * ci('K+') + P['Na+'] * ci('Na+')));
console.log(`V_m = ${(Vm * 1e3).toFixed(2)} mV (Mullins–Noda ${(mn * 1e3).toFixed(2)}), inside Na⁺ ${ci('Na+').toFixed(1)} K⁺ ${ci('K+').toFixed(1)} mM`); // => -73.38 mV, -73.38
// Na⁺ leaks in (toward +x) as fast as the pump puts it out, three per cycle.
const { flux, rates } = sol.interfaces[face];
console.log(`Na⁺ in ${flux['Na+'].toExponential(3)} mol/(m²·s), 3 × pump ${(3 * rates[0].rate).toExponential(3)}`); // => 1.715e-7, 1.715e-7
```

Between two baths instead (the inside one `bath(inside, { reference: 'phi', I: 0 })`, every bath
then read by `'phi'`) and without the pump, V_m is GHK's. A closed cell without the pump runs down
to Donnan equilibrium, with no steady rest: start its transient cold from `c0`. Gated channels
(`hodgkinHuxley({ T })`) are in the templates below.

## a voltage clamp

A membrane face's `gates` (each a fraction open, $`dx/dt = \alpha(V)(1 - x) - \beta(V)x`$ in the
membrane's voltage, inside less outside) scale its links
([voltage-gated channels](device.md#voltage-gated-channels)). `hodgkinHuxley({ T })` (kit) writes
the squid axon's as Hodgkin and Huxley had them, conductances $`g(V - E)`$, their rates fitted in the
voltage between two electrodes in the baths (`gating: { voltage: 'bath-to-bath' }`). Between two
baths read by `reference: 'phi'`, $`V_{\mathrm{right}} - V_{\mathrm{left}}`$ is that voltage, so a held
step is their voltage clamp. The baths are strictly neutral, so the membrane's charge sits in
analytic Gouy–Chapman layers beside it (`diffuse`, which a gated face between strictly neutral
sides requires), and `compile` translates the fit's rates to the membrane's own drop in series
with them (`dev.gating` reads the factor, 0.988 here).

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { bath, aqueous, hodgkinHuxley } from 'driftlet/kit';

const T = 279.45, VT = (GAS_CONSTANT * T) / FARADAY; // HH's 6.3 °C
const out = { 'Na+': 440, 'K+': 20, 'Cl-': 450, 'A-': 10 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52, 'A-': 398 }; // squid, mM
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T }); // D at HH's 6.3 °C
water.species.push({ name: 'A-', z: -1, cRef: 1000 });
water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
const hh = hodgkinHuxley({ T });
const dev = compile({
  T,
  library: [water],
  regions: [
    { name: 'out', material: 'water', length: 1e-6, c0: out },
    { name: 'in', material: 'water', length: 1e-6, c0: inside },
  ],
  interfaces: {
    'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 85 }, gates: hh.gates, gating: { ...hh.gating, inside: 'in' }, species: { ...hh.species, 'A-': 'blocked' } },
  },
  contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', V: -0.065 }) },
  grid: { hmin: 20e-9, hmax: 0.2e-6 },
});
const rest = dev.solve(); // held at −65 mV, the gates at their values there
// Step to −10 mV and follow it for 10 ms, reading each channel's current off the face every 20 µs.
const step = -0.01, t = [], na = [], k = [];
let s = dev.advance({ from: rest, by: 0.02e-3, V: { right: step } });
while (s.time < 10e-3 - 1e-9) {
  s = dev.advance({ from: s, by: 0.02e-3 });
  const { flux } = s.interfaces['out|in']; // mol/(m²·s) toward +x: inward
  t.push(s.time); na.push(-FARADAY * flux['Na+']); k.push(-FARADAY * flux['K+']); // outward currents, A/m²
}
const peak = na.indexOf(Math.min(...na)), EK = VT * Math.log(out['K+'] / inside['K+']);
console.log(`I_Na peaks ${(t[peak] * 1e3).toFixed(2)} ms into the step, ${(na[peak] * 0.1).toFixed(2)} mA/cm²`); // => 0.72 ms, -1.48
console.log(`g_K after 10 ms: ${((k.at(-1) / (step - EK)) * 0.1).toFixed(2)} mS/cm²`); // => 21.09 (n is nearly at rest: HH's g n∞⁴ is a little over)
```

The run reads each channel off a chain of short advances, each result's
`interfaces['out|in'].flux`; one advance can record them instead, with probes,
`record: { every: 0.02e-3, probes: [{ interface: 'out|in', flux: 'Na+' }, { interface: 'out|in', flux: 'K+' }] }`. The
terminal current, `record: { every }`'s `trace.terminals.right.current`, is the three channels'
sum with the membrane's charging.

## an action potential (GHK channels)

`hodgkinHuxley`'s channels are linear, $`g(V - E)`$, as Hodgkin and Huxley wrote them; real
channels pass ions by Goldman–Hodgkin–Katz, $`P`$ times `ghkCurrent`, which rectifies. Matched to
their conductances at −65 mV, $`P = g\,(V - E)/`$`ghkCurrent(z, inside, outside, V, T)`, the GHK
cell fires a lower spike than the linear one: at positive V its Na⁺ conductance is lower and its K⁺
conductance higher. A pump-less cell has no steady rest (`solve()` finds the run-down one, every ion
level across the membrane), so its transient starts cold, from the concentrations given, and settles
for 20 ms before the stimulus: a pipette in the sealed cytoplasm passing K⁺, a port whose current is
a control.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { bath, aqueous, pulse, hodgkinHuxley, ghkCurrent } from 'driftlet/kit';

const T = 279.45, VT = (GAS_CONSTANT * T) / FARADAY; // HH's 6.3 °C
const out = { 'Na+': 440, 'K+': 20, 'Cl-': 450, 'A-': 10 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52, 'A-': 398 }; // squid, mM
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T }); // D at HH's 6.3 °C
water.species.push({ name: 'A-', z: -1, cRef: 1000 });
water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
const hh = hodgkinHuxley({ T }), z = { 'Na+': 1, 'K+': 1, 'Cl-': -1 }, Vm = -0.065;
// GHK channels matched to HH's conductances at −65 mV, gated as theirs are
const ghk = Object.fromEntries(Object.entries(hh.species).map(([ion, { G, gates }]) => {
  const E = (VT / z[ion]) * Math.log(out[ion] / inside[ion]); // its Nernst potential, inside less outside
  return [ion, { type: 'permeability', P: (G * (Vm - E)) / ghkCurrent(z[ion], inside[ion], out[ion], Vm, T), ...(gates && { gates }) }];
}));
const cell = compile({
  T,
  library: [water],
  regions: [
    { name: 'outside', material: 'water', length: 5e-6, c0: out },
    { name: 'cytoplasm', material: 'water', length: 20e-6, c0: inside },
  ],
  interfaces: {
    'outside|cytoplasm': { capacitance: { C: 0.01 }, diffuse: { epsr: 85 }, gates: hh.gates, gating: { ...hh.gating, inside: 'cytoplasm' }, species: { ...ghk, 'A-': 'blocked' } },
  },
  contacts: { left: bath(out, { reference: 'phi', V: 0 }) }, // the cytoplasm's far end sealed
  // the pipette: K⁺ in through a conductance from its terminal, held at a current
  ports: { pipette: { region: 'cytoplasm', window: [20e-6, 25e-6], terminal: 'K+', species: { 'K+': { type: 'conductance', G: 1e6 } }, I: 0 } },
  grid: { hmin: 50e-9, hmax: 1e-6 },
});
const stimulus = pulse({ start: 20e-3, width: 1e-3, amplitude: 0.1 }); // 10 µA/cm² of K⁺ for 1 ms at 20 ms
const run = cell.advance({ by: 30e-3, I: { pipette: stimulus }, promise: false, record: { every: 0.05e-3, probes: [{ x: 15e-6, quantity: 'phi' }] } });
const V = run.trace.probes[0]; // V_m: φ in the cytoplasm, the bath's at 0
console.log(`before the stimulus ${(1e3 * V[399]).toFixed(1)} mV, peak ${(1e3 * Math.max(...V)).toFixed(1)} mV`); // => -61.8, 12.7
```

With `hh.species` in place of `ghk` (the linear channels) the same cell rests at −61.4 mV and peaks
at 38.2 mV. `promise: false` (as in the axon below) runs this in a fifth of the factorizations, at
its per-step accuracy: with the promise at rtol 1e-6 the GHK cell rests at −61.9 mV and peaks at
12.7 (the linear one −61.5 and 38.2).

## an action potential travelling along an axon

Here x runs along the axon: the axoplasm is one region, and the membrane a port spanning it, a
capacitance and gated channels to an outside given as the port's `bath` (its V is then the
outside's $`\phi`$; [a membrane through a window](device.md#a-membrane-through-a-window-gated-channels)).
`hodgkinHuxley({ T })` writes HH's channels per area of membrane, and a port's conductances are per
volume, so each `G` is times `area`, the membrane per volume, 2/a. Cable theory isn't put in; it
comes out of the ions' drift. `ports.membrane.Vm[j]` and `ports.membrane.gates[name][j]` give the
membrane at each node. Both ends are sealed, and the stimulus is a second port injecting K⁺ near
one end, a current per volume (so a thinner axon needs it as $`1/a`$). A myelinated axon is
regions, each with its own port (an internode's just a small capacitance).

Nothing warns of a grid too coarse for the spike's front, so this template measures the speed on
two: it comes out 3% low on 2 mm cells and 0.2% low on 0.5 mm, against 18.74 m/s on 0.125 mm
cells (Hodgkin and Huxley computed 18.8), for a = 238 µm (scale $`h`$ with $`\sqrt a`$).

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { hodgkinHuxley, pulse, shift } from 'driftlet/kit';

const T = 291.65, VT = (GAS_CONSTANT * T) / FARADAY, a = 238e-6; // 18.5 °C, a squid giant axon
const inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 }; // mM
// Outside levels that put the Nernst potentials at HH's +50, −77 and −54.4 mV (leak as Cl⁻).
const outside = { 'Na+': 50 * Math.exp(0.05 / VT), 'K+': 400 * Math.exp(-0.077 / VT), 'Cl-': 52.5 * Math.exp(0.054387 / VT) };
// One D for the small ions, giving HH's 35.4 Ω·cm.
const D = 1 / 0.354 / ((FARADAY * FARADAY) / (GAS_CONSTANT * T)) / (50 + 400 + 52.5);
const sp = (d) => ({ D: d, mu0: 0 });
const hh = hodgkinHuxley({ T }), area = 2 / a; // m² of membrane per m³ of axoplasm
const axon = (h) => compile({
  T,
  species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'A-', z: -1, cRef: 1000 }],
  materials: { axoplasm: { epsr: 0, species: { 'Na+': sp(D), 'K+': sp(D), 'Cl-': sp(D), 'A-': sp(1e-12) } } },
  regions: [{ name: 'axon', material: 'axoplasm', length: 0.06, c0: inside }], // no contacts: both ends sealed
  ports: {
    membrane: {
      region: 'axon', V: 0, area, capacitance: { C: 0.01, zeroCharge: 0 }, bath: { c: outside, reference: 'phi' }, gates: hh.gates,
      species: Object.fromEntries(Object.entries(hh.species).map(([ion, link]) => [ion, { ...link, G: link.G * area }])),
    },
    stim: { region: 'axon', window: [0, 1e-3], terminal: 'K+', species: { 'K+': { type: 'conductance', G: 1e6 } }, I: 0 }, // a pipette
  },
  grid: { hmin: h, hmax: h },
});
const speeds = [2e-3, 0.5e-3].map((h) => {
  const dev = axon(h);
  const rest = dev.advance({ by: 30e-3, promise: false }); // settle to rest (no pump: cold, from the concentrations, not solve())
  const stimulus = shift(pulse({ start: 0, width: 0.2e-3, amplitude: 30 }), rest); // A/m³, from the rest's time
  const probes = [{ x: 0.02, quantity: 'phi' }, { x: 0.04, quantity: 'phi' }]; // φ inside, the outside's held at 0
  const run = dev.advance({ from: rest, by: 4e-3, I: { stim: stimulus }, promise: false, record: { every: 5e-6, probes } });
  const { t } = run.trace, at = (v) => { const k = v.findIndex((x) => x > 0); return t[k - 1] - ((t[k] - t[k - 1]) * v[k - 1]) / (v[k] - v[k - 1]); };
  return 0.02 / (at(run.trace.probes[1]) - at(run.trace.probes[0]));
});
console.log(`${speeds[0].toFixed(2)} m/s on 2 mm cells, ${speeds[1].toFixed(2)} m/s on 0.5 mm`); // => 18.19 m/s, 18.71 m/s
```

`promise: false` is per-step error control at `rtol`, without the accuracy promise on the terminal
currents ([advance](device.md#advance)): the speed is read from φ, which no terminal reports. With
the promise at rtol 1e-6 the same runs give 18.17 and 18.70 m/s (6 Dec 2026): the per-step tier is
within 1e-3 here.
