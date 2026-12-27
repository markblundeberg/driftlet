# Templates: semiconductors

Diodes, a MOS capacitor, transistors, traps, light in and light out, and semiconductors dipped in water. Each block is
a whole device that runs and prints its closed-form check; a solar cell is in [llms.txt](../llms.txt).
The other templates: [electrochemistry](templates-electrochemistry.md), [physiology](templates-physiology.md).

The definitions are plain data, as the [device reference](device.md) describes, and the helpers are
the [kit](kit.md)'s. A rate or a barrier that was measured has its source in a comment; the rest (sizes, dopings,
lifetimes, lamps, rates without one) are chosen to show the effect.

On a page, keep a line for what can't be trusted: `status.textContent = statusLine(r)`
([the kit's](pages.md#the-status-line)), after every result, an answer's or a failure's.

## a pn junction, swept

The device of [llms.txt](../llms.txt)'s live page, swept and checked against the textbook. Lit, it's a
[photodiode](#a-photodiode), or a solar cell, and wants other contacts.

```js
import { compile, units, FARADAY, GAS_CONSTANT, EPS0 } from 'driftlet';
import { ohmic, semiconductor, check } from 'driftlet/kit';
import { lineChart, terminalCurve } from 'driftlet/plot';

const lib = semiconductor('Si', { T: 300 }), ND = units.perCm3(1e17), NA = units.perCm3(1e16), tau = 1e-7; // s, chosen
const dev = compile({
  T: 300, // K; the library's data follow it
  library: [lib],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: ND },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: NA },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, // e⁻ and h⁺ in equilibrium with a metal
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }], // L = √(Dτ) ≈ 20 µm ≫ 1 µm: a short diode
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
let s = dev.solve(); // cold: from the definition alone
// Shockley's law for a short diode: each side's layer, less its share of the depletion width w, in place of L.
const { epsr, species: { 'e-': e, 'h+': h } } = lib.materials.Si, VT = (GAS_CONSTANT * 300) / FARADAY;
const ni2 = e.cRef * h.cRef * Math.exp(-h.mu0 / (GAS_CONSTANT * 300)), Vbi = VT * Math.log((ND * NA) / ni2);
console.log(`built in ${(s.phi[0] - s.phi.at(-1)).toFixed(3)} V, (kT/q) ln(N_A N_D/n_i²) ${Vbi.toFixed(3)}`); // => 0.770 V, 0.770
const shockley = (V) => {
  const w = Math.sqrt(((2 * epsr * EPS0 * (Vbi - V)) / FARADAY) * (1 / ND + 1 / NA)), n = 1e-6 - (w * NA) / (ND + NA), p = 1e-6 - (w * ND) / (ND + NA);
  return FARADAY * ni2 * (e.D / (NA * p) + h.D / (ND * n)) * Math.expm1(V / VT);
};
const sweep = [0.1, 0.2, 0.3, 0.4, 0.5].map((V) => (s = dev.solve({ from: s, V: { right: V } }))); // the p side raised: forward
const iv = terminalCurve(sweep, 'right', { label: 'simulated' }), ideal = { x: iv.x, y: iv.x.map(shockley), dash: true, label: 'Shockley' };
const svg = lineChart([iv, ideal], { ylog: true }); // on a page: element.innerHTML = svg
console.log(iv.ylabel, iv.y.map((I, k) => `${(I / ideal.y[k]).toFixed(2)}`).join(', ')); // => current into right (A/m²), 4.11, 1.54, 1.08, 1.00, 0.98
// (at low bias pairs recombine at the traps in the depletion layer, a current that goes as e^(V/2V_T) and that Shockley leaves out)
console.log(check(s).text); // for you, not the page: where each carrier went, and the same device on a grid twice as fine
```

## a photodiode

Red light on a reverse-biased junction, and the share of the photons it takes that comes out as current. **The
contacts decide it.** An `ohmic({ V })` pins both carriers, so a pair made near it recombines there, and the photocurrent
climbs with the bias as the depletion layer widens: a bare metal does that. A real photodiode keeps the minority
carriers off its metal with a heavily doped layer before each contact. Write that as a contact that takes its side's
majority carrier alone, the electrons at the n side and the holes at the p, its `phi` a plate at the silicon's own neutral level. (With
`phi: 'uncharged'` no field reaches the contact, and a depletion layer that gets there stops: at 1e14 cm⁻³ and 15 V the junction holds
1.3 V of them, unsaid.)

```js
import { compile, units, EPS0, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const lib = semiconductor('Si'), T = 300, NA = units.perCm3(1e17), ND = units.perCm3(1e15), alpha = 3.3e5, tau = 1e-6; // 1/m at some 640 nm; s, chosen
const flux = 10 / units.eV(1240 / 640); // 10 W/m² (1 mW/cm²) of 640 nm, in mol of photons/(m²·s)
const diode = (p, n) => compile({
  T,
  library: [lib],
  regions: [ // lit from the left, through the p side
    { name: 'p', material: 'Si', length: units.um(1), acceptors: NA },
    { name: 'n', material: 'Si', length: units.um(4), donors: ND },
  ],
  contacts: { left: p, right: n },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }],
  light: { beam: { material: 'Si', flux, alpha } },
  grid: { hmin: units.nm(1), hmax: units.nm(40) },
});
const takes = (carrier) => ohmic({ V: 0, carriers: [carrier], phi: { type: 'pinned', zeroCharge: 'neutral' } });
const one = diode(takes('h+'), takes('e-')), both = diode(ohmic({ V: 0 }), ohmic({ V: 0 }));
// Electrons out per photon taken, the dark current less: 1 is every pair collected.
const collected = (dev, reverse, light = 1) => {
  const dark = dev.solve({ light: 0, V: { right: reverse } }), lit = dev.solve({ from: dark, light }); // the n side raised: reverse
  return (lit.terminals.right.current - dark.terminals.right.current) / (FARADAY * lit.light.beam.total);
};
const shares = (dev) => [0, 1, 5].map((V) => collected(dev, V).toFixed(3)).join(', '); // at 0, 1 and 5 V of reverse bias
console.log(`one carrier at each: ${shares(one)}; at 1 V in half the light ${collected(one, 1, 0.5).toFixed(3)}`); // => 0.999, 0.999, 1.000; at 1 V in half the light 0.999
console.log(`both at each: ${shares(both)}`); // => 0.642, 0.684, 0.761
// By hand, for contacts that take both: a pair in the depletion layer (a to b) is collected, and one outside it
// with the chance it diffuses there before it meets the contact, x/a or (L - x)/(L - b).
const { epsr, species: { 'e-': e, 'h+': h } } = lib.materials.Si, VT = (GAS_CONSTANT * T) / FARADAY, L = 5e-6;
const Vbi = VT * Math.log((NA * ND) / (e.cRef * h.cRef * Math.exp(-h.mu0 / (GAS_CONSTANT * T))));
const byHand = (reverse) => {
  const w = Math.sqrt(((2 * epsr * EPS0 * (Vbi + reverse)) / FARADAY) * (1 / NA + 1 / ND)), a = 1e-6 - (w * ND) / (NA + ND), b = Math.min(a + w, L);
  let out = 0, all = 0;
  for (let x = 0.5e-9; x < L; x += 1e-9) { const made = Math.exp(-alpha * x); all += made; out += made * Math.min(x / a, 1, (L - x) / (L - b)); }
  return out / all;
};
console.log(`by hand ${[0, 1, 5].map((V) => byHand(V).toFixed(3)).join(', ')}`); // => by hand 0.647, 0.687, 0.763
```

**A lit bar** (a photoresistor) takes its majority carrier through such a contact at both ends. The minority then
never leaves. In weak light at 0.1 V the gain is near the textbook's, lifetime over crossing time: 130 for 150, in 10 µm of 1e14 cm⁻³
n-silicon at 1 µs. At 1 V the holes crowd at one end: 850 for 1500, or 480 to 1470 in stronger light. A real bar's ends let
some out: 0.3 µm at 1e18 before each plain `ohmic({ V })` gives 270, and no more at 3 V.

In an organic cell light makes excitons (a light's `makes: 'X'`), split at the donor/acceptor face by `'X = h+(left) + e-(right)'`.

## a Schottky diode

A barrier pinned at the metal (`phi: { type: 'pinned', zeroCharge }`, `zeroCharge` the barrier
height on n-Si, whose $`\mu^\circ_{\mathrm{e}^-}`$ is 0, and $`E_g`$ less it on p-Si), crossed at the emission velocity: a
`velocity` link, $`N_{\mathrm{in}} = v\,(c_{\mathrm{eq}} - c)`$ ([contacts](terminals.md#contacts)). With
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
[`impedance`](impedance.md#impedance) at the gate.

```js
import { compile, units, EPS0, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor, metal, vacuumZeroCharge } from 'driftlet/kit';

const tox = units.nm(10), Cox = (3.9 * EPS0) / tox, NA = units.perCm3(1e17), L = units.um(1);
const mos = (zeroCharge) => ({
  T: 300,
  library: [semiconductor('Si'), metal('Al')],
  materials: { SiO2: { epsr: 3.9, species: {} } }, // an insulator: no mobile species
  regions: [
    { name: 'Si', material: 'Si', length: L, acceptors: NA }, // (an edit of L leaves the port's window where it was: edit both)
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
  console.log(`V_G ${Vg.toFixed(3)} V: C/C_ox ${(C(s) / Cox).toFixed(3)}`); // => 0.950, 0.701, 0.270, 0.400, 0.972
}
// At flat band the silicon is a capacitor of ε/L_D, its Debye length's.
const LD = Math.sqrt((11.9 * EPS0 * GAS_CONSTANT * 300) / (FARADAY * FARADAY * NA));
console.log(`flat band, theory: ${(1 / (1 + (Cox * LD) / (11.9 * EPS0))).toFixed(3)}`); // => 0.701
```

The gate metal's charge is `r.electrodes['oxide|gate'].charge` (C/m²); `r.terminals.right.charge`, its wire's, is 0. Draw it with
`bandDiagram(r, { energy: true, phi: ['oxide'] })`: across an insulator φ is the line to draw.

Two things a page has to say. **At 0 V this gate already pulls:** aluminium's work function puts flat band at −0.93 V, so the
silicon is depleted there; a page that wants "nothing yet at 0" sets the slider from `VFB`, or chooses `zeroCharge`. And from 1 V up
the electrons are too dense for Boltzmann's statistics (`statistics.degenerate`, voltages up to 15 mV off at 2 V): for a strong gate, make the
piece first, `const Si = semiconductor('Si')`, add `Si.materials.Si.statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }]`, and put `Si`
in the library.

## a thin-film transistor (a capacitance along a channel)

A **port with a `capacitance`** holds charge $`\sigma = C\,(V - \mathtt{zeroCharge} - \phi)`$ per area of
electrode along its window, balanced by the region's ([a capacitance through a window](terminals.md#a-capacitance-through-a-window)):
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

## a bipolar transistor

Two junctions back to back, sharing a middle layer so thin that nearly every electron the emitter puts into it crosses to the
collector. The base's wire is a port across the middle region that passes holes alone, and the few it supplies let many times as many
electrons through. **At a working current most of those holes go back into the emitter;** the rest meet an electron on the way.

```js
import { compile, units, FARADAY } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'emitter', material: 'Si', length: units.um(1), donors: units.perCm3(1e18) },
    { name: 'base', material: 'Si', length: units.um(1), acceptors: units.perCm3(5e16) },
    { name: 'collector', material: 'Si', length: units.um(3), donors: units.perCm3(5e15) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 2 }) }, // the emitter's and the collector's
  ports: { base: { region: 'base', terminal: 'h+', V: 0, species: { 'h+': 'equilibrium' } } }, // holes only, all across the base
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(1), hmax: units.nm(50), ratio: 1.1 },
});
const gain = (r) => (r.terminals.right.current / r.terminals.base.current).toFixed(0);
let s = dev.solve({ I: { base: 0 } });
console.log(`no base current: ${s.terminals.right.current.toExponential(0)} A/m² leaks through`); // => 7e-3 A/m²
for (const Ib of [1, 10, 100, 1000]) { // the collector's current against the base's, A/m²
  s = dev.solve({ from: s, I: { base: Ib } });
  const back = (-FARADAY * s.terminals.left.supply['h+']) / Ib, met = (FARADAY * s.bulkReactions[0].total) / Ib; // the base's holes: out at the emitter's wire, and spent
  console.log(`base ${Ib}: collector ${s.terminals.right.current.toExponential(2)}, gain ${gain(s)} at ${s.terminals.base.V.toFixed(2)} V; ${(100 * back).toFixed(0)}% into the emitter, ${(100 * met).toFixed(0)}% met electrons`); // => 2.93e+1, gain 29 at 0.43 V; 37% into the emitter, 63% met, 5.14e+2, gain 51 at 0.50 V; 65% into the emitter, 35% met, 6.32e+3, gain 63 at 0.57 V; 81% into the emitter, 19% met, 6.76e+4, gain 68 at 0.63 V; 88% into the emitter, 12% met
}
let r = s; // that last base current held, the collector's voltage swept: flat, once past some 0.3 V
for (const V of [0.5, 0.2, 0.1]) { r = dev.solve({ from: r, V: { right: V } }); console.log(`collector at ${V} V: ${(r.terminals.right.current / s.terminals.right.current).toFixed(2)} of it`); } // => 0.96 of it, 0.92 of it, 0.38 of it
for (const [what, value] of [['length', units.um(0.5)], ['acceptors', units.perCm3(2.5e16)]]) {
  const other = dev.edit({ [`regions/base/${what}`]: value });
  console.log(`half the base's ${what}: gain ${gain(other.solve({ from: other.carry(s) }))}`); // => gain 167, gain 138
}
```

A base half as thick, or half as doped, more than doubles the gain, until (by 0.15 µm) the junctions' layers meet and it conducts unasked. At a small current more of the holes meet
electrons, in the junction, and the gain falls. Left out: the base's own resistance (a real wire is at its side), and the narrower gap
of a heavily doped emitter.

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
const diode = (traps) => compile({ // (without the reaction the trap level stays empty: no traps)
  T, library: [lib],
  regions: [{ name: 'layer', material: 'org', length: 100e-9, c0: { T0: Nt, 'T+': 0 } }],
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
  console.log(`${V} V: J ${J.toExponential(3)} A/m², ${(J / f.terminals.left.current).toFixed(3)} of the trap-free; traps ${(100 * s.c['T+'][mid] / Nt).toFixed(1)}% full mid-layer; occupancy off p/(p + p1) by ${off.toExponential(1)}`); // => 0.002 of, 57.5% full, 0.128 of, 99.7% full, 0.654 of, 100.0% full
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
    left: ohmic({ carriers: ['e-'], phi: 'uncharged', V: 0 }), // takes electrons alone, the minority here (so not `'neutral'`), and no field of its own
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

## a light-emitting diode

A thin layer of smaller gap between an n-type and a p-type cladding: the steps at its faces hold both
carriers in, and the pairs that meet there do one of three things. Those that meet directly (`kf`, a rate
$`Bnp`$) make light; those caught by a defect (`srh`) or a third carrier (`auger`) make heat. With as many
holes as electrons, N of each, the share that shines is the textbook $`BN^2/(AN + BN^2 + CN^3)`$: it climbs
with the current as pairs outrun the defects, then droops. The voltage goes with the gap: here blue needs
0.8 V more than red, the 0.8 eV between their gaps, with nothing else changed.

```js
import { compile, units, FARADAY } from 'driftlet';
import { ohmic } from 'driftlet/kit';

const T = 300, d = units.nm(20), tau = 50e-9; // the layer that shines; each carrier's lifetime at its defects, chosen
const B = units.cm3PerS(2e-11), C = units.cm6PerS(1.7e-30); // radiative, chosen; Auger, InGaN's (Shen et al., Appl. Phys. Lett. 91, 141101 (2007), 1.4 to 2.0e-30; from memory, not opened)
const nitride = (Eg) => ({ // the levels, mobilities and ε are round numbers near GaN's
  epsr: 9.5, statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'] }], // the layer fills past N_c
  species: {
    'e-': { D: units.cm2PerS(5), mu0: 0, cRef: units.perCm3(2.3e18) },
    'h+': { D: units.cm2PerS(0.3), mu0: units.eV(Eg), cRef: units.perCm3(2e19) },
  },
});
const led = (Eg) => compile({
  T,
  species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: { layer: nitride(Eg), cladding: nitride(Eg + 0.5) },
  regions: [
    { name: 'n', material: 'cladding', length: units.nm(100), donors: units.perCm3(3e18) },
    { name: 'layer', material: 'layer', length: d, grid: { hmin: units.nm(0.125), hmax: units.nm(1) } }, // resolve the narrow SRH peak at low current
    { name: 'p', material: 'cladding', length: units.nm(100), acceptors: units.perCm3(3e18) },
  ],
  // half of the extra gap is a step in the conduction band (right minus left), the rest in the valence band
  interfaces: { 'n|layer': { step: { species: 'e-', value: units.eV(-0.25) } }, 'layer|p': { step: { species: 'e-', value: units.eV(0.25) } } },
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [
    { equation: 'e- + h+ = 0', kf: { layer: B } }, // light
    { equation: 'e- + h+ = 0', srh: { layer: { tauN: tau, tauP: tau } } }, // heat, at a defect
    { equation: 'e- + h+ = 0', auger: { layer: { Cn: C / 2, Cp: C / 2 } } }, // heat, to a third carrier
  ],
  grid: { hmin: units.nm(0.25), hmax: units.nm(5) },
});
const shining = (J) => { // the textbook's share, N by bisection: AN + BN² + CN³ = J/(Fd), A = 1/(τn + τp)
  let lo = 0, hi = 1e3;
  for (let k = 0; k < 60; k++) { const N = (lo + hi) / 2; if (N / (2 * tau) + B * N ** 2 + C * N ** 3 < J / (FARADAY * d)) lo = N; else hi = N; }
  return (B * lo ** 2 * FARADAY * d) / J;
};
for (const [colour, Eg] of [['red', 1.9], ['blue', 2.7]]) {
  const s = led(Eg).solve({ I: { right: 1e5 } }); // 10 A/cm²
  console.log(`${colour}, ${(1240 / Eg).toFixed(0)} nm: ${s.terminals.right.V.toFixed(3)} V for a gap of ${Eg} eV`); // => 653 nm, 1.809 V, 459 nm, 2.609 V
}
const blue = led(2.7), low = 1; // A/m²
let s = blue.solve({ I: { right: low } });
console.log(`At ${low} A/m², ${((100 * FARADAY * s.bulkReactions[0].total) / low).toFixed(4)}% of the pairs make light`); // => 0.2755%
for (const J of [1e4, 1e5, 1e6, 1e7]) { // 1 to 1000 A/cm²
  s = blue.solve({ from: s, I: { right: J } });
  console.log(`${J / 1e4} A/cm²: ${((100 * FARADAY * s.bulkReactions[0].total) / J).toFixed(1)}% of the pairs make light, ABC ${(100 * shining(J)).toFixed(1)}%`); // => 47.2%, 30.1%, 65.7%, 62.9%, 68.6%, 69.8%, 53.8%, 54.4%
}
const lamp = led(2.7); // as a page's slider turns it up, from 0 V
s = lamp.solve();
for (let V = 0.2; V < 2.75; V += 0.1) {
  s = lamp.solve({ from: s, V: { right: V } });
  if (V > 2.25) console.log(`${V.toFixed(1)} V: ${s.terminals.right.current.toExponential(0)} A/m², ${(FARADAY * s.bulkReactions[0].total).toExponential(0)} of it making light`); // => 2e+1 A/m², 5e-1 of, 2e+2 A/m², 2e+1 of, 3e+3 A/m², 1e+3 of, 8e+4 A/m², 5e+4 of, 2e+6 A/m², 1e+6 of
}
```

Held at a voltage it's dark to 2.3 V or so, then ten times brighter for every 60 mV, and slower past 2.7 V: open a page on a voltage where it shines, and
draw the light against the voltage by its logarithm. (Under 1.8 V the grid is too coarse for the current, and says so: it's under a millionth of the lit one.)

At low current the defects catch most pairs in a narrow strip where the electron and hole concentrations
cross. Missing that peak raises the voltage needed for the same current, and with it the light. The layer's
own grid costs ten extra nodes here. With the claddings' grid throughout, 0.2755% would read 0.3189%.

Below some 10 A/cm² each side leaves more carriers in the layer than ABC counts, and more of the other's
find one. The barriers matter: with one gap throughout (no steps), 0.3% of the pairs meet in the layer at 10
A/cm², and the rest cross to the ohmic contacts. **At 10 A/cm² the voltage is below the gap, and that's
right:** qV is a pair's free energy, and what the photon has beyond it comes from the lattice as heat. A
lamp's own voltage is higher, its wires' and layers' resistance in series (`R` on the contact). The colour
is yours to write, 1240 nm·eV over the gap. And this is the light made, not the light that gets out; a blue
lamp's wells are 3 nm wide, where quantum levels and the crystal's polarisation fields (`sheetCharge`) move
the numbers, and its droop has more than one proposed cause.

## a lit semiconductor in water

p-type silicon in acid, sunlit through it: light makes pairs, the field at the surface sends the electrons
to the water, where they make hydrogen, and the holes go to the back contact. With `reference: RHE` the bath
reads hydrogen's own potential, so a plain metal would start at 0 V. The dark electrode passes next to
nothing, having no electrons to give; the lit one rests at the **photovoltage**, 0.58 V here, and passes its
photocurrent at every potential well below. At rest the light's pairs all recombine, in the bulk and at the
surface (velocity S), so the photovoltage is a solar cell's $`V_T \ln(J_{\mathrm{ph}}/J_0 + 1)`$, with
$`J_0 = (F n_i^2/N_A)\,(S + (D_n/L_n)\coth(L/L_n))`$.

```js
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, bath, aqueous, semiconductor, siliconSunlight, RHE } from 'driftlet/kit';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, NA = units.perCm3(1e16), L = units.um(100), tau = 10e-6; // chosen
const Si = semiconductor('Si', { T }), { 'e-': e, 'h+': h } = Si.materials.Si.species, acid = { 'H+': 1000, 'ClO4-': 1000 }; // 1 M
const electrode = ({ k0, S }) => compile({
  T,
  library: [Si, aqueous(['H+', 'ClO4-'], { epsr: 0 })],
  regions: [
    { name: 'acid', material: 'water', length: units.um(5), c0: acid, grid: { hmin: 0.5e-6, hmax: 1e-6 } },
    { name: 'Si', material: 'Si', length: L, acceptors: NA, grid: { hmin: units.nm(0.5), hmax: units.um(1) } },
  ],
  interfaces: {
    'acid|Si': {
      dipole: -0.39, capacitance: { C: 0.2 }, diffuse: { epsr: 78.4 }, // the band edges against the water: an estimate from electron affinities (docs/alignment.md), not data
      reactions: [ // each in proportion to the carriers at the surface (alpha 0: the bands' edges stay put, so the drive moves the carriers)
        { equation: 'e- + H+ = halfH2', fixed: { halfH2: 0 }, k0, alpha: 0 }, // hydrogen, at 1 bar
        { equation: 'e- + h+ = 0', k0: (S * e.cRef * h.cRef) / NA, alpha: 0 }, // recombination at the surface, at a velocity S (m/s) where the holes are the doping's
      ],
    },
  },
  contacts: { left: bath(acid, { reference: RHE, V: 0 }), right: ohmic({ V: 0 }) }, // the silicon's V is its potential against RHE
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }],
  light: siliconSunlight(), // one sun, from the left, through the water
});
const ni2 = e.cRef * h.cRef * Math.exp(-h.mu0 / (GAS_CONSTANT * T)), Ln = Math.sqrt(e.D * tau);
const surfaces = { 'a good surface': { k0: 1, S: 1 }, 'a slower catalyst': { k0: 0.03, S: 1 }, 'a bad surface': { k0: 1, S: 1000 } }; // chosen
for (const [name, p] of Object.entries(surfaces)) {
  const dev = electrode(p), dark = dev.solve({ light: 0, I: { right: 0 } });
  const rest = dev.solve({ from: dark, light: 1, I: { right: 0 } }); // the lit electrode at open circuit
  let lit = rest, unlit = dark;
  const J = [0.4, 0.3, 0.2, 0].map((V) => {
    lit = dev.solve({ from: lit, V: { right: V } });
    unlit = dev.solve({ from: unlit, V: { right: V } });
    return [lit, unlit].map((s) => s.terminals.right.current);
  });
  const J0 = ((FARADAY * ni2) / NA) * (p.S + e.D / Ln / Math.tanh(L / Ln)), theory = VT * Math.log(-J.at(-1)[0] / J0 + 1);
  const photovoltage = rest.terminals.right.V - dark.terminals.right.V; // (the dark rest is hydrogen's own potential, 0)
  console.log(`${name}: photovoltage ${photovoltage.toFixed(3)} V, theory ${theory.toFixed(3)}`); // => 0.577 V, theory 0.578, 0.577 V, theory 0.578, 0.496 V, theory 0.496
  console.log(`  at 0.4, 0.3, 0.2 and 0 V: lit ${J.map(([j]) => j.toFixed(0)).join(', ')} A/m², dark within ${Math.max(...J.map(([, j]) => Math.abs(j))).toFixed(2)}`); // => -22, -262, -340, -343 A/m², -1, -30, -271, -343 A/m², -1, -42, -299, -342 A/m²
}
```

Two things go wrong at a surface, and the curves tell them apart: a slower catalyst leaves the photovoltage
alone and moves the curve, the electrons piling up until they react as fast as they come; recombination
takes the photovoltage itself. **The photovoltage is all that light takes off the supply:** splitting water
asks 1.23 V and what both electrodes' reactions ask besides, so with no supply at all the photovoltage would
have to beat that, and no lamp gets silicon, with a 1.12 eV gap, there. For an n-type electrode making
oxygen, turn it round: `donors`, and `h+` in the reaction. On a slider, start from the last state (`from`;
for new hardware `edit`, then `carry`): started cold at a voltage far from rest, a device like this can
refuse. Where a catalyst is so slow that the electrons crowd at the surface, the result warns
(`statistics.degenerate`, `grid.debye`) and names the Fermi–Dirac statistics and the finer cells to give.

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
