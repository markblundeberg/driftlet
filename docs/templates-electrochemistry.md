# Templates: electrochemistry

Cells of two metals, voltammetry, double layers, corrosion, membranes and batteries. Each block is a whole device that runs and
prints its closed-form check; an electrode in stirred water, on a page that plays, is in [llms.txt](../llms.txt), and semiconductor
electrodes are with the [semiconductors](templates-semiconductors.md). Cells and nerves: [physiology](templates-physiology.md).
A rate or a barrier that was measured has its source in a comment; the rest (sizes, rates without one) are chosen to show
the effect. On a page, keep a line for what can't be trusted, `status.textContent = statusLine(r)`
([the kit's](pages.md#the-status-line)), after every result.

## two metals and a load (a lemon battery, a fuel cell)

Any cell between two pieces of metal: a reaction at each face, the liquid between, and a load, `V: 0` behind an `R`. Its open
voltage is the difference of the two reactions' own; a current costs some of it at each reaction, some in the liquid, and
`dissipation` says how much of each.

```js
import { compile } from 'driftlet';
import { ohmic, aqueous, metal, half, dissipation, H2O } from 'driftlet/kit';

const cell = ([m1, m2], liquid, gap, left, right) => compile({ // two metals, the liquid between them (mM), the reaction at each
  T: 298.15,
  library: [aqueous(Object.keys(liquid), { epsr: 0 }), ...[...new Set([m1, m2])].map((m) => metal(m))],
  regions: [
    { name: 'minus', material: m1, length: 1e-5 },
    { name: 'liquid', material: 'water', length: gap, c0: liquid },
    { name: 'plus', material: m2, length: 1e-5 },
  ],
  interfaces: { 'minus|liquid': { phi: 'uncharged', reactions: [left] }, 'liquid|plus': { phi: 'uncharged', reactions: [right] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
  grid: { hmin: gap / 5000, hmax: gap / 50 },
});
// where the volts went: each part's power over the current; with the voltage left they make up the open one
const lost = (r) => dissipation(r).parts.map((p) => [p.label, p.power / Math.abs(r.terminals.right.current)]).sort((a, b) => b[1] - a[1])
  .slice(0, 2).map(([what, v]) => `${v.toFixed(3)} V to ${what}`).join(', ');
const hydrogen = half('H+ + e- = H(g)', { 'H(g)': 0 }); // ½ H₂ at 1 bar

// Zinc and copper in acid juice at pH 2, 5 mm apart, with zinc salt in it. The rates are chosen: hydrogen is slow on copper.
const lemon = cell(['Zn', 'Cu'], { 'H+': 10, 'Zn2+': 100, 'Cl-': 210 }, 5e-3,
  { ...half('Zn2+ + 2 e- = Zn(s)', { 'Zn(s)': 0 }), k0: 1e-4 }, { ...hydrogen, k0: 1e-6 });
const open = lemon.solve({ I: { right: 0 } });
console.log(`lemon, open: ${open.terminals.right.V.toFixed(3)} V`); // => 0.673 V
for (const R of [10, 0.1]) { // the load times the metals' area: 0.1 Ω·m² is 1 kΩ on a square centimetre
  const r = lemon.advance({ from: open, by: 60, V: { right: 0 }, R: { right: R }, promise: false }), { V, current } = r.terminals.right;
  console.log(`${R} Ω·m² for a minute: ${V.toFixed(3)} V, ${(-current * V).toFixed(2)} W/m²; ${lost(r)}`); // => 0.579 V, 0.03 W/m²; 0.094 V to, 0.341 V, 1.16 W/m²; 0.311 V to
}
// Four in a row and a red lamp. Hold the cell's voltage, not its current: from open down to 0 each has an answer, and a current past what the
// acid can bring has none. Then halve the way to where the two currents meet.
const after = (V) => -lemon.advance({ from: open, by: 60, V: { right: V }, promise: false }).terminals.right.current; // A/m², a minute on
const lamp = (V) => 1e-3 * Math.exp((V - 1.7) / 0.05), area = 3e-4; // a red LED's amps, by hand; m² of each metal
let low = 0, high = open.terminals.right.V;
for (let k = 0; k < 12; k++) { const V = (low + high) / 2; if (area * after(V) > lamp(4 * V)) low = V; else high = V; }
console.log(`four in a row: ${(4 * low).toFixed(2)} V across the lamp, ${(1e3 * lamp(4 * low)).toFixed(2)} mA`); // => 1.65 V across the lamp, 0.37 mA

// Hydrogen and oxygen on platinum with 50 µm of acid between them: a fuel cell, or turned round an electrolyser. The oxygen (at 1 bar) a step of
// one electron too: four at once would count the acid's concentration four times.
const oxygen = half('H+ + e- = ½H2O-¼O2', { '½H2O-¼O2': H2O / 2 });
const fuel = cell(['Pt', 'Pt'], { 'H+': 1000, 'Cl-': 1000 }, 50e-6,
  { ...hydrogen, k0: 1e-2 }, { ...oxygen, k0: 1e-8 }); // (118 mV a decade; the rates chosen)
let s = fuel.solve({ I: { right: 0 } });
console.log(`fuel cell, open: ${s.terminals.right.V.toFixed(3)} V`); // => 1.229 V
for (const J of [100, 1000]) {
  s = fuel.solve({ from: s, I: { right: -J } }); // out of the oxygen side
  console.log(`${J / 10} mA/cm²: ${s.terminals.right.V.toFixed(3)} V; ${lost(s)}`); // => 0.633 V; 0.593 V to H+ + e- = ½H2O-¼O2, 0.490 V; 0.712 V to H+ + e- = ½H2O-¼O2
}
console.log(`turned round: ${fuel.solve({ I: { right: 1000 } }).terminals.right.V.toFixed(3)} V to split water`); // => 1.967 V
```

The lemon's zinc gives its electrons easily and the acid takes them slowly at the copper, so the copper's side is where the
voltage goes: a larger copper helps, a larger zinc hardly does. Later the acid beside it
runs out too, and the voltage sags again. Left out: the air's oxygen, which a real lemon uses first, the zinc that the
acid eats with nothing connected (give its face the hydrogen reaction too, and start by `advance()`: `solve()` ends at 0 V, the acid gone), and the double layers (`capacitance` on the faces),
without which every jump is instant. A gas held at a face never runs out; dissolved oxygen that does, and the
rust it makes, is [below](#corrosion-under-a-drop-an-electrode-spread-through-a-film).

## a cyclic voltammogram

The electrode in stirred water of [llms.txt](../llms.txt)'s last template, driven by `triangle({ from, to, period })`:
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
    { name: 'Pt', material: 'Pt', length: 1e-9 },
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

Theory puts the fast peak 28.5 mV (1.109 RT/F) past E½ and the peaks 57.7 mV apart. On real platinum the couple is
quasi-reversible at this rate: lower peaks, pushed apart. Each sweep is one
call (6 s; 1.5 with `promise: false`), played back from its trace. The layer's resistance is in series, so a layer deep enough for the slowest
scan widens the peak spacing at its fastest, by several mV at 0.5 V/s through a millimetre of 1 M
KCl: check the spacing at the fast end. A double layer
(`capacitance` with `zeroCharge`, and `diffuse`) adds the charging current, its C_dl in the
impedance, and Frumkin's effect.

## an electrode's double-layer capacitance (Gouy–Chapman–Stern)

A blocking metal in dilute KCl, the solution strictly neutral (`epsr: 0`) and the face's double
layer below the grid: a Stern layer (`capacitance: { C, zeroCharge }` on the metal's face) and its
diffuse layer (`diffuse: { epsr }`; [faces next to a conductor](faces.md#faces-next-to-a-conductor)).
The capacitance from `impedance()` at a low frequency has the classic minimum at the potential of
zero charge, where the diffuse layer is thickest, and follows Stern and Gouy–Chapman in series,
$`1/C = 1/C_H + 1/(\varepsilon\kappa\cosh(F\psi/2RT))`$, with the drop ψ the result reports. (The
salt the layer takes in or gives up comes from the bath by diffusion, so the frequency is low.)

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

## a supercapacitor (two porous electrodes)

Carbon full of holes has tens of thousands of times the wall of a flat plate, and each square metre of it holds charge as the
electrode above does. A port with a `capacitance` spread through a region is that carbon; the solution in the holes is the
region. The charge reaches the back of each electrode last, through the holes: twice as thick holds twice as much and takes
three times as long.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { aqueous } from 'driftlet/kit';

const T = 298.15, C = 0.1, a = 5e8, gap = 25e-6, wires = 1e-5; // 10 µF/cm² of carbon wall, 5e8 m² of it in a cubic metre (chosen); the separator, m; Ω·m²
const salt = { 'K+': 1000, 'Cl-': 1000 }, lib = aqueous(['K+', 'Cl-'], { epsr: 0 }), { 'K+': K, 'Cl-': Cl } = lib.materials.water.species;
K.D /= 5; Cl.D /= 5; // slower in the pores (chosen; here in the separator too)
const kappa = (FARADAY ** 2 * 1000 * (K.D + Cl.D)) / (GAS_CONSTANT * T);
const plate = (region) => ({ region, V: 0, area: a, capacitance: { C, zeroCharge: 0 } }); // all of the region: carbon and solution at every x
for (const L of [50e-6, 100e-6, 200e-6]) {
  const dev = compile({
    T, library: [lib],
    regions: [{ name: 'minus', material: 'water', length: L, c0: salt }, { name: 'gap', material: 'water', length: gap, c0: salt }, { name: 'plus', material: 'water', length: L, c0: salt }], // no contacts: sealed
    ports: { minus: plate('minus'), plus: plate('plus') },
    grid: { hmin: 0.5e-6, hmax: 4e-6 },
  });
  const run = dev.advance({ from: dev.solve(), by: 100, V: { plus: 1 }, R: { plus: wires }, promise: false, record: { times: Array.from({ length: 121 }, (_, k) => 1e-4 * 10 ** (k / 20)) } });
  const { t, terminals } = run.trace, Q = terminals.plus.passed, half = t.findIndex((_, k) => Q[k] > Q.at(-1) / 2);
  const full = (a * C * L) / 2, ohms = wires + (gap + (2 * L) / 3) / kappa; // per volt, two in series; each pore a third of its resistance
  console.log(`${L * 1e6} µm: ${Q.at(-1).toFixed(0)} C/m² at 1 V (a·C·L/2: ${full.toFixed(0)}), half of it in ${(1e3 * t[half]).toFixed(0)} ms, ${(t[half] / (full * ohms)).toFixed(2)} of capacitance times resistance`); // => 1242 C/m², in 25 ms, 0.68 of, 2483 C/m², in 71 ms, 0.70 of, 4967 C/m², in 224 ms, 0.71 of
}
```

Left out: ions too big for the narrowest holes, leakage, and the volt or so past which water splits. A sealed neutral cell needs
its wires' `R`: a jump of `V` with nothing in series refuses (`advance.jump`).

## corrosion under a drop (an electrode spread through a film)

A **port with reactions** is an electrode spread through a strictly neutral region: a metal under
a film of water, a crevice's walls, a porous electrode
([electrodes spread through a window](terminals.md#electrodes-spread-through-a-window)). Its
`terminal` is the metal's carrier, `area` its area per volume (1/h under a film h thick), each
reaction Butler–Volmer per area, and a `capacitance` the double layer. A
**[`geometry`](definition.md#geometry)** gives the device a cross-section A(x): here x is the radius of
a drop, $`A = 2\pi r\,h(r)`$, and currents and amounts become totals (A, mol).

The drop thins toward its rim, so the iron's area per volume (1/h) and the O₂ supply through its
top ($`D c_{\mathrm{sat}}/h^2`$) vary along x. A port's `area` and a bulk reaction's `kf` are
single numbers, so the drop is cut into rings: each a region of its own copy of
the water (a rate constant is per material) over its own stretch of iron, a port at its mid-radius
height. Every ring's port held at `V: 0` makes them one metal.

```js
import { compile, GAS_CONSTANT } from 'driftlet';
import { aqueous, polarization, H2O } from 'driftlet/kit';

// Salt water on iron: a drop 6 mm across. The iron dissolves everywhere, about evenly, and reduces O₂, which comes in from
// the air through the drop's top, fastest at the thin rim: so the centre is a net anode and the rim the cathode.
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

The centre rings are net anodes and the rim the cathode, their currents summing to zero, though the iron dissolves about as fast under
all six (0.54 A/m² at the centre, 0.53 at the rim): what differs is the O₂. Within a ring the sign of `sol.ports[name].nodeCurrent` tells
anode from cathode, node by node. A real rim is spared by the film its OH⁻ lets form: for that, species that take surface sites
(`surface`) and a reaction with `bare: true`, on bare metal only
([an electrode's surface](terminals.md#an-electrodes-surface-adsorbates-and-passive-films)).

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

## an ion-exchange membrane between two salts

A thick membrane is a region with `fixedCharge`, its faces to the water the default (a Donnan face between
strictly neutral solutions). Its fixed anions are balanced by Na⁺, which crosses; Cl⁻ is nearly shut out. At
rest it reads almost Nernst's voltage for the two salts, the dilute side positive. Driven, Na⁺ leaves the
dilute side's still water faster than diffusion brings salt to the membrane's face, the concentration there
falls in a straight line, and where it reaches nothing is the **limiting current**, with δ the still layer's
thickness:

```math
J_{\mathrm{lim}} = \frac{2 F D_{\mathrm{Na}} c}{\delta} - F N_{\mathrm{Cl}}\left(1 + \frac{D_{\mathrm{Na}}}{D_{\mathrm{Cl}}}\right),
```

the first term a perfect membrane's, the second the leak's ($`N_{\mathrm{Cl}}`$, its flux in the current's
direction, is negative).

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { bath, aqueous, IONS } from 'driftlet/kit';

const T = 298.15, still = 100e-6, ions = ['Na+', 'Cl-'], salt = (c) => ({ 'Na+': c, 'Cl-': c });
// strictly neutral, and in the membrane ions a tenth as fast as in water: near a Nafion's, chosen, as its 1 M of fixed anions is
const slow = aqueous(ions, { material: 'membrane', epsr: 0, D: { 'Na+': IONS['Na+'].D / 10, 'Cl-': IONS['Cl-'].D / 10 } });
const dev = compile({
  T,
  library: [aqueous(ions, { epsr: 0 }), slow],
  regions: [
    { name: 'dilute', material: 'water', length: still }, // the still water beside the membrane; the stirred salts are the baths
    { name: 'membrane', material: 'membrane', length: 180e-6, fixedCharge: -1000 * FARADAY }, // C/m³
    { name: 'strong', material: 'water', length: still },
  ],
  contacts: { left: bath(salt(10), { reference: 'phi', V: 0 }), right: bath(salt(100), { reference: 'phi', V: 0 }) }, // 10 and 100 mM
  grid: { hmin: 0.1e-6, hmax: 5e-6 }, // fine where the salt runs out
});
let s = dev.solve({ I: { left: 0 } });
console.log(`at rest ${(1e3 * s.terminals.left.V).toFixed(1)} mV, Nernst ${(((1e3 * GAS_CONSTANT * T) / FARADAY) * Math.log(10)).toFixed(1)}`); // => 56.5 mV, Nernst 59.2
const face = s.region.indexOf(1) - 1; // the last node of the dilute water
for (const V of [0, 0.1, 0.2, 0.3, 0.5, 1]) { // the dilute side positive: salt leaves it (electrodialysis). At 0 V, the salts drive the current themselves
  s = dev.solve({ from: s, V: { left: V } });
  console.log(`${V} V: ${s.terminals.left.current.toFixed(1)} A/m², ${s.c['Na+'][face].toFixed(2)} mM at the membrane`); // => -31.1 A/m², 22.46 mM, 14.0 A/m², 5.41 mM, 25.9 A/m², 0.93 mM, 28.0 A/m², 0.14 mM, 28.4 A/m², 0.00 mM, 28.4 A/m², 0.00 mM
}
const perfect = (2 * FARADAY * IONS['Na+'].D * 10) / still, leak = FARADAY * s.flux['Cl-'][0] * (1 + IONS['Na+'].D / IONS['Cl-'].D);
console.log(`the limit: ${perfect.toFixed(1)} for a perfect membrane, ${(perfect - leak).toFixed(1)} with this one's leak`); // => 25.7 for a perfect membrane, 28.3 with
const open = dev.edit({ 'regions/membrane/fixedCharge': 0 }).solve({ I: { left: 0 } }); // the filter gone: two waters that meet, a river and the sea
console.log(`with no fixed charge ${(1e3 * open.terminals.left.V).toFixed(1)} mV: Cl⁻ is the quicker, and gets ahead`); // => -12.3 mV
```

The membrane isn't what limits the current: the water beside it is, so stirring (a thinner layer) raises the
limit and a better membrane doesn't. **Past the limit this curve is flat and a real one climbs again,** the
water beside the membrane starting to swirl in the strong field (not 1D) and to split: say so where the
plateau is drawn. An anion-exchange membrane is the same with `fixedCharge` positive; a cell of both,
alternating, desalts. A bipolar membrane is one of each, back to back, with H⁺ and OH⁻ besides and an ε > 0
where they meet. What it passes is set by how fast water breaks up in that seam, sped up by
the field and a catalyst by a factor nothing here computes.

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
  grid: { hmin: 0.1e-6, hmax: 1e-6 }, // fine throughout: the last salt at an end sets the voltage
});

// The current goes in each call, since live().set() solves for the steady state, and a slider that changes the
// cell is an edit, the salt carried across with its clock.
let s = dev.solve(); // at rest
const run = (by, J) => { // J in A/m² (10 A/m² is 1 mA/cm²): + into the right electrode, deposited on the left
  const r = dev.advance({ from: s, by, I: { right: J }, promise: false });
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
console.log(`later: ${ends()} M, ${mV()} mV; expected ${steady(30, 3 * L)}`); // => 0.417 and 1.583 M, 68.55 mV; expected 0.417 and 1.583 M, 68.55 mV

// Too fast: 30 mA/cm² through 100 µm, twice the limit, from rest, in frames of 0.1 s until the salt is gone.
change({ 'regions/cell/length': L });
s = dev.solve();
const start = s.time ?? 0;
while (s.c['Li+'][0] > 0.005 * c0 && run(0.1, 300).ok);
const tPlus = D['Li+'] / (D['Li+'] + D['PF6-']), Dsalt = 2 * tPlus * D['PF6-'];
const sand = Math.PI * Dsalt * ((FARADAY * c0) / (2 * 300 * (1 - tPlus))) ** 2;
console.log(`the salt runs out at ${(s.time - start).toFixed(1)} s; Sand's time ${sand.toFixed(1)} s`); // => 9.7 s; Sand's time 9.7 s
```

## a battery particle discharging

An insertion electrode is a conductor holding neutral Li⁰ on a lattice of `cMax` sites,
described by its OCV curve ([statistics](statistics.md)): here one particle of a cathode, a sphere,
with a real NMC811's size, sites, diffusivity and rate. (A cathode fills as the phone is used.) Li⁺ comes
in from the electrolyte through a port's reaction at the surface; the electrons come in through the current collector, a contact there
too (so the current into the device is negative to discharge a cathode). A held current has no steady state here, so it's `advance()`d,
`until` a voltage, never `solve()`d or `live().set()`. A whole cell's voltage is its cathode's less its anode's, two such particles at
one current (graphite's flat curve is refused as it stands; the refusal says what to add).

Published numbers have the curve's effects in them. The device puts those in itself, and nothing warns if they're in twice:

- **`D`.** Lithium spreads faster than `D` by $`x(1-x)\,(F/RT)\,|dE/dx|`$ at a filling x, which a published D has in it already: divide by
  it. On this cathode's measured curve it is 24 when charged, 14 half way and 3 when flat, so no one `D` serves a page that goes from
  empty to full: its slow end comes out far too fast or too slow. **So the curve here is an ideal one, stretched** to the real one's
  voltage at both ends (up to 0.15 V high between, and near flat some twice too steep:
  what sags or comes back there reads double): n = 8.8 times faster at every filling, and `D / n` spreads as the published D does.
  (A page about the curve's shape gives `ocv` the measured points, and a `D` right at one filling.)
- **`mu0`** picks the filling where the port's reaction goes at `k0`'s rate, $`i_0 = F k_0 \sqrt{x(1-x)}`$: a tenth of the filling away it's five times off
  or more, too fast where fuller. So take it at the surface's filling where the page looks: at the charged end for a charge's limit, by
  an edit when the current goes off.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, logit = (x) => Math.log(x / (1 - x));
// NMC811 in an LG M50 cell (Chen et al., J. Electrochem. Soc. 167, 080534 (2020), as PyBaMM has it): m, m²/s, mol/m³ of sites
const R = 5.22e-6, D = 4e-15, cMax = 63104, skin = R / 500; // (skin: the window's depth, thin)
const k0 = (3.42e-6 * Math.sqrt(1000) * cMax) / FARADAY; // its i₀ = 3.42e-6 √(c_e c (cMax − c)), in 1 M Li⁺: 7.1e-5 mol/(m²·s)
const full = 0.261, empty = 0.9, top = 4.3, bottom = 3.57; // the share of its sites filled when charged and when flat; its volts against Li there
const n = (top - bottom) / (logit(empty) - logit(full)) / VT, E = (x) => top - n * VT * (logit(x) - logit(full)); // at rest, at a filling x
const mu0 = (x) => -FARADAY * (E(x) + VT * logit(x)); // the crossing's rate is k0's at this filling of the surface
const xs = Array.from({ length: 99 }, (_, k) => (k + 1) / 100);
const particle = (x0) => compile({ // x0: the filling it starts at
  T,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: D / n, mu0: mu0(full), cMax, ocv: { x: xs, E: xs.map(E) } } } } },
  geometry: { type: 'spherical', r0: 0 }, // x is the radius; currents are totals (A)
  regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: x0 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } }, // the collector; the centre sealed
  ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0 }] } },
  grid: { hmin: R / 400, hmax: R / 40 },
});
const volts = (r) => r.terminals.right.V - r.terminals.electrolyte.V, mV = (v) => (1e3 * v).toFixed(0); // the cell's voltage against Li
const Q = (empty - full) * FARADAY * cMax * (4 / 3) * Math.PI * R ** 3, I = Q / 3600; // C between full and flat; A at 1C, an hour of it
const i = I / (4 * Math.PI * R * R), crossing = (C, x) => 2 * VT * Math.asinh((C * i) / (2 * FARADAY * k0 * Math.sqrt(x * (1 - x)))); // V, by C i = 2 i₀ sinh(η/2V_T)
const quick = { promise: false }; // each step's accuracy alone, for a page

const dev = particle(full), rest = dev.solve(); // at open circuit, keeping its c0
console.log(`rest ${volts(rest).toFixed(3)} V`); // => 4.300 V
for (const C of [0.2, 1, 5]) {
  const r = dev.advance({ from: rest, by: 7200 / C, I: { right: -C * I }, until: { V: { right: { below: bottom + crossing(C, empty) } } }, ...quick }); // (mu0(full) lets it cross free when flat, so add it)
  console.log(`${C}C: ${((100 * C * I * r.time) / Q).toFixed(0)}% of it before ${bottom} V`); // => 97%, 86%, 46%
}
// Used at 1C for half an hour, then switched off: what the crossing took is back at once, what the spreading took creeps back.
const s = dev.advance({ from: rest, by: 1800, I: { right: -I }, ...quick });
const now = dev.edit({ 'materials/host/inserted/Li/mu0': mu0(s.c.Li.at(-1) / cMax) }), on = now.advance({ from: now.carry(s), by: 1, I: { right: -I }, ...quick });
// By hand: a flux q into a sphere makes a parabola, the surface qR/(5D) above the mean, once t ≫ R²/(20D) (340 s here).
const q = i / FARADAY, mean = (full + empty) / 2, x = mean + (q * R) / (5 * D * cMax);
console.log(`${mV(E(mean) - volts(on))} mV down; by hand ${mV(E(mean) - E(x))} to spread and ${mV(crossing(1, x))} to cross`); // => 91 mV down; by hand 77 to spread and 15 to cross
for (const wait of [0.01, 60, 600, 3600]) console.log(`off for ${wait} s: ${mV(volts(now.advance({ from: on, by: wait, I: { right: 0 }, ...quick })) - volts(on))} mV back`); // => 15 mV, 49 mV, 85 mV, 91 mV
// Charged: a steady current until 4.3 V, then that voltage held until the current is a tenth, and a twentieth.
const flat = particle(empty), held = (from, share) => flat.advance({ from, by: 36000, V: { right: top }, until: { current: { right: { below: share * I } } }, ...quick });
const push = flat.advance({ from: flat.solve(), by: 7200, I: { right: I }, until: { V: { right: { above: top } } }, ...quick });
const tenth = held(push, 0.1), done = held(tenth, 0.05), min = (a, b = 0) => ((a.time - (b.time ?? 0)) / 60).toFixed(0);
console.log(`${min(push)} min at full speed, to ${((100 * I * push.time) / Q).toFixed(0)}%; the rest takes ${min(done, push)}, its last halving ${min(done, tenth)}, by hand ${((Math.LN2 * R * R) / (Math.PI ** 2 * D) / 60).toFixed(0)}`); // => 51 min at full speed, to 86%; the rest takes 31, its last halving 9, by hand 8
```

At 5C the surface fills while the middle is as empty as it began, so over half the charge stays in. The lithium still spreading is most of the
loss, and the slow end of a charge. A particle model solved apart from driftlet gives 97, 86, 44%; 92 mV down, 15 of it back at once and 50 in a
minute, and a charge of 51 + 32 minutes. (A real cell loses more in its liquid and
other electrode; its double layers spread the first jump over milliseconds.)

## a film that ions and electrons enter (electrochromic)

Tungsten oxide between a wire, which gives electrons and blocks Li⁺, and an electrolyte, which gives Li⁺ and
blocks electrons. Each Li⁺ that comes in brings an electron round the circuit, and the blue is the
electrons': **the tint is the charge passed**, $`T = T_0\,10^{-\eta Q}`$. Both carriers sit on the oxide's
sites (`redlich-kister` for Li⁺, its `A` the slope of the voltage curve; `lattice` for the electrons), so a
film filled to x rests at $`E(x) = E_0 - ax - 2V_T \ln(x/(1-x))`$ against the Li⁺ side. With electrons the
faster, the film fills as fast as Li⁺ diffuses down that curve, $`D\,(F/RT)\,x\,|dE/dx|`$, 3 times its own D
when clear and 20 when dark. Then `I: 0` disconnects it, and it holds.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic } from 'driftlet/kit';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, L = 300e-9; // a 300 nm film
const cMax = 25000, E0 = 2.8, a = 1, eta = 4e-3, T0 = 0.8; // sites (mol/m³), the curve (V against Li⁺/Li), m²/C of tint, the bare film: round numbers near WO3's, chosen
const E = (x) => E0 - a * x - 2 * VT * Math.log(x / (1 - x));
const dev = compile({
  T,
  species: [{ name: 'e-', z: -1, cRef: cMax }, { name: 'Li+', z: 1, cRef: cMax }],
  materials: {
    WO3: {
      epsr: 0, // strictly neutral: an electron for every Li⁺
      species: { 'e-': { D: 1e-11, mu0: 0 }, 'Li+': { D: 1e-16, mu0: -E0 * FARADAY } }, // chosen
      statistics: [{ type: 'redlich-kister', species: ['Li+'], cMax, A: [(-a * FARADAY) / 2] }, { type: 'lattice', species: ['e-'], cMax }],
    },
  },
  regions: [{ name: 'film', material: 'WO3', length: L, c0: { 'Li+': 0.01 * cMax, 'e-': 0.01 * cMax } }],
  contacts: {
    left: ohmic({ carriers: ['e-'], V: 3, phi: 'uncharged' }), // the wire, at 3 V: clear
    right: { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium', 'e-': 'blocked' }, phi: 'uncharged' }, // the electrolyte
  },
  grid: { hmin: 1e-9, hmax: 6e-9 },
});
let s = dev.solve();
const clear = s.c['Li+'][0] / cMax;
let Q = 0; // the charge passed since, C/m²
const run = (by, drive) => {
  s = dev.advance({ from: s, by, record: { every: by }, ...drive });
  if (!s.ok) throw new Error(s.reason); // (a page shows it)
  Q -= s.trace.total.left; // electrons in at the left are a negative current there
  return `${(100 * T0 * 10 ** (-eta * Q)).toFixed(0)}% of the light, filled to ${(clear + Q / (FARADAY * cMax * L)).toFixed(3)}`;
};
console.log(`clear: filled to ${clear.toFixed(4)}, where the curve reads ${E(clear).toFixed(3)} V`); // => 0.0150, 3.000 V
for (const by of [5, 15, 20]) console.log(`at 2.4 V, ${by} s more: ${run(by, { V: { left: 2.4 } })}`); // => 35% of the light, 0.138, 16% of the light, 0.260, 8% of the light, 0.352
const held = run(3600, { I: { left: 0 } }), x = clear + Q / (FARADAY * cMax * L);
console.log(`an hour disconnected: ${held}, at ${s.terminals.left.V.toFixed(3)} V; the curve ${E(x).toFixed(3)}`); // => 8% of the light, filled to 0.352, at 2.479 V
```

Disconnected, the
tint stays while the voltage climbs back to the curve's, as the Li⁺ evens out through the film: **it's the
charge that tints.** A real window
fades over hours or days by what isn't here, electrons leaking through the electrolyte; and it has a second
film that gives up the Li⁺ this one takes, so half the voltage story is the other film's. A whole pane
darkens from its edges in, over minutes, because the clear conductor's sheet resistance is in the way.
