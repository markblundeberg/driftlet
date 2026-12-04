<!-- driftlet 2.0: its examples run against src2/ until the cutover (tools/trees.js) -->
# More templates

Templates for devices outside [llms.txt](../llms.txt)'s core set. Each block runs in the test
suite and prints its closed-form check beside what it computes. The definitions are plain data, as
the [device reference](device.md) describes, and the helpers are the [kit](kit.md)'s.

- semiconductors: [a Schottky diode](#a-schottky-diode), [a thin-film transistor](#a-thin-film-transistor-a-capacitance-along-a-channel),
  [traps in a layer of holes alone](#traps-in-a-layer-of-holes-alone-a-space-charge-limited-diode);
- electrochemistry: [corrosion under a drop](#corrosion-under-a-drop-an-electrode-spread-through-a-film)
  (an electrode spread through a film, and a cross-section that varies),
  [an electrode's double-layer capacitance](#an-electrodes-double-layer-capacitance-gouychapmanstern),
  [a semiconductor electrode's Mott–Schottky plot](#a-semiconductor-electrodes-mottschottky-plot),
  [a concentration cell with transference](#a-concentration-cell-with-transference);
- physiology: [a voltage clamp](#a-voltage-clamp), [an action potential](#an-action-potential-ghk-channels),
  [one travelling along an axon](#an-action-potential-travelling-along-an-axon).

## a Schottky diode

A barrier pinned at the metal (`phi: { type: 'pinned', zeroCharge }`, `zeroCharge` the barrier
height for Si, whose $`\mu^\circ_{\mathrm{e}^-}`$ is 0), crossed at the emission velocity: a
`velocity` link, $`N_{\mathrm{in}} = v\,(c_{\mathrm{eq}} - c)`$ ([contacts](device.md#contacts)). With
`'equilibrium'` links (an infinite velocity) it's the diffusion theory instead, 20 to 26 times the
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
  console.log(`${V} V: J ${J.toExponential(3)} A/m², thermionic emission ${te.toExponential(3)}`); // => 2.397e-2, 1.166e+0, 5.546e+1 (3–5% below: the depletion region in series)
}
```

The same `velocity` link at an ohmic contact is its surface recombination velocity.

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
  console.log(`V_D ${Vd.toFixed(1)} V: I_D ${(I * 1e6).toFixed(2)} µA, gradual channel ${(gradual(2, Vd) * 1e6).toFixed(2)}`); // => 1.75, 7.77, 13.10, 16.01, 16.69, 16.68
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
  console.log(`${V} V: J ${J.toExponential(3)} A/m², ${(J / f.terminals.left.current).toFixed(3)} of the trap-free; traps ${(100 * s.c['T+'][mid] / Nt).toFixed(1)}% full mid-layer; occupancy off p/(p + p1) by ${off.toExponential(1)}`); // => 0.050 of, 0.260 of, 0.796 of, 57.5% full, 99.7% full, 100.0% full
}
```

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
const idle = compile({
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
    capacitance: { C: 0.2, zeroCharge: -0.4 }, // the double layer: the potential moves continuously
    reactions: [], // added below
  })),
  grid: { hmin: 5e-6, hmax: 60e-6, ratio: 1.2 },
});
// A cold advance doesn't start this device in 2.0.0 (its projection stalls on the trace ions), so
// the run starts from the drop as it lands: the device without its reactions, solved, carried in.
const dev = idle.edit(Object.fromEntries(rings.map(({ name }) => [`ports/${name}/reactions`, reactions])));
const sol = dev.advance({ from: dev.carry(idle.solve()), by: 600 }); // ten minutes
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

Between ideal solutions each end is `bath(c, { reference: 'Cl-' })`. A bath reads its levels
through a statistics model only from 2.x (2.0.0 refuses it), so here each end is written out: Cl⁻
held at the terminal's level, and H⁺ above it by HCl's chemical potential per charge,
$`(\mu^\circ_{\mathrm{H^+}} + \mu^\circ_{\mathrm{Cl^-}} + 2RT\ln(\gamma_\pm c/c_{\mathrm{ref}}))/F`$. The cell's
voltage doesn't depend on how HCl's μ° is anchored, so the two are set to 0, which keeps the
written levels near φ = 0 (with the table's μ°, 2.0.0's cold start misses the 10 mM end under
Debye–Hückel).

```js
import { compile, FARADAY, GAS_CONSTANT, EPS0, AVOGADRO } from 'driftlet';
import { aqueous, IONS } from 'driftlet/kit';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const tPlus = IONS['H+'].D / (IONS['H+'].D + IONS['Cl-'].D);
for (const activity of [null, { type: 'debye-huckel', species: ['H+', 'Cl-'], epsr: 78.4, a: 0 }]) {
  // strictly neutral water, ε = 0: the junction is 2 mm wide, its double layers nothing to it
  const lib = aqueous(['H+', 'Cl-'], { epsr: 0 });
  for (const ion of ['H+', 'Cl-']) lib.materials.water.species[ion].mu0 = 0; // HCl's μ° drops out of E
  if (activity) lib.materials.water.statistics = [activity];
  // the limiting law's ln γ± = −ℓ_B κ/2 (Bjerrum length, Debye κ) at c mol/m³ of HCl
  const eps = EPS0 * (activity?.epsr ?? 1), lB = FARADAY ** 2 / (4 * Math.PI * eps * RT * AVOGADRO);
  const lnGamma = (c) => (activity ? (-lB * Math.sqrt((2 * FARADAY ** 2 * c) / (eps * RT))) / 2 : 0);
  // an electrode reversible to Cl⁻ in c mol/m³ of HCl: V is Cl⁻'s level, and H⁺'s sits above it
  const electrode = (c, drive) => ({
    ...drive, terminal: 'Cl-', phi: 'bulk',
    species: { 'Cl-': 'equilibrium', 'H+': { type: 'equilibrium', offset: (2 * RT * (Math.log(c / 1000) + lnGamma(c))) / FARADAY } },
  });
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
with them (`dev.gating` reads the factor, 0.987 here).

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
    'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.4 }, gates: hh.gates, gating: { ...hh.gating, inside: 'in' }, species: { ...hh.species, 'A-': 'blocked' } },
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
console.log(`g_K after 10 ms: ${((k.at(-1) / (step - EK)) * 0.1).toFixed(2)} mS/cm²`); // => 21.09: HH's 36 n∞⁴ is 21.5, which n nearly reaches by 10 ms
```

The run is a chain of short advances because a face's flux isn't in an advance's record for a
membrane's links in 2.0.0 (`record.probes` takes `{ interface: 'out|in', gate: 'm' }`, and a flux
only where species pass a face by a tie); each result's `interfaces['out|in'].flux` has it. The
terminal current, `record: { every }`'s `trace.terminals.right.current`, is the three channels'
sum with the membrane's charging.

## an action potential (GHK channels)

`hodgkinHuxley`'s channels are linear, $`g(V - E)`$, as Hodgkin and Huxley wrote them; real
channels pass ions by Goldman–Hodgkin–Katz, $`P`$ times `ghkCurrent`, which rectifies. Matched to
their conductances at −65 mV, $`P = g\,(V - E)/`$`ghkCurrent(z, inside, outside, V, T)`, the GHK
cell rests within 0.1 mV of the linear one but fires a lower spike: at positive V its Na⁺
conductance is lower and its K⁺ conductance higher. Here the stimulus is a current into the
cytoplasm through its bath, a pulse given to `advance` as a control.

```js
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';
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
const cell = (channels) => compile({
  T,
  library: [water],
  regions: [
    { name: 'outside', material: 'water', length: 5e-6, c0: out },
    { name: 'cytoplasm', material: 'water', length: 20e-6, c0: inside },
  ],
  interfaces: {
    'outside|cytoplasm': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.4 }, gates: hh.gates, gating: { ...hh.gating, inside: 'cytoplasm' }, species: { ...channels, 'A-': 'blocked' } },
  },
  contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', I: 0 }) }, // an electrode in each
  grid: { hmin: 50e-9, hmax: 1e-6 },
});
for (const [name, channels] of [['GHK', ghk], ['linear', hh.species]]) {
  const dev = cell(channels), rest = dev.solve(); // the cytoplasm's bath holds its composition: a rest to solve for
  const stimulus = pulse({ start: 0.5e-3, width: 1e-3, amplitude: units.uAperCm2(10) }); // into the cytoplasm
  const run = dev.advance({ from: rest, by: 4e-3, I: { right: stimulus }, record: { every: 0.02e-3 } });
  const V = run.trace.terminals.right.V; // V_m, bath to bath
  console.log(`${name}: rest ${(1e3 * rest.terminals.right.V).toFixed(1)} mV, peak ${(1e3 * Math.max(...V)).toFixed(1)} mV`); // => GHK: rest -62.6 mV, peak 12.7 mV, linear: rest -62.5 mV, peak 38.3 mV
}
```

The bath in the cytoplasm holds its composition, so the cell has a resting steady state to solve
for. A sealed cell without pumps has none (`solve()` finds the run-down one, every ion level
across the membrane); its transient starts cold, from the concentrations given, as the axon below
does.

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
cells, for a = 238 µm (scale $`h`$ with $`\sqrt a`$).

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
console.log(`${speeds[0].toFixed(2)} m/s on 2 mm cells, ${speeds[1].toFixed(2)} m/s on 0.5 mm`); // => 18.18 m/s, 18.70 m/s (HH computed 18.8)
```

`promise: false` is per-step error control at `rtol`, without the accuracy promise on the terminal
currents ([advance](device.md#advance)): the speed is read from φ, which no terminal reports. On
0.2 mm cells the promised run gave the same speed (18.69 m/s, each crossing read at the 5 µs
record nearest it), in 2.4 times the steps.
