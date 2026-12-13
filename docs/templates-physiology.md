# Templates: membranes and nerves

A cell's resting potential, the squid axon's channels clamped and let go, and spikes along an axon. Each block is a whole
device that runs and prints its check. The other templates: [semiconductors](templates-semiconductors.md),
[electrochemistry](templates-electrochemistry.md) (ion-exchange membranes are there).

The definitions are plain data, as the [device reference](device.md) describes, and the helpers are
the [kit](kit.md)'s. A rate or a barrier that was measured has its source in a comment; the rest (sizes, dopings,
lifetimes, lamps, rates without one) are chosen to show the effect.

On a page, show the result's warnings beside the answer. After checking `r.ok`, append
`r.warnings.filter(w => !w.note).map(w => w.message).join(' · ')` to the readout when there are warnings.

## a cell membrane's resting potential

A lipid bilayer is a face: a capacitor (1 µF/cm², 0.01 F/m²), its countercharge in a Gouy–Chapman
layer on each strictly neutral side (`diffuse`), crossed by channels with a permeability
(`{ type: 'permeability', P }`, m/s: Goldman–Hodgkin–Katz comes out of it) and by pumps, reactions
with [saturating kinetics](faces.md#interfaces). The membrane potential is φ_in − φ_out, read from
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
([voltage-gated channels](faces.md#voltage-gated-channels)). `hodgkinHuxley({ T })` (kit) writes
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

## a nerve given two kicks

[The voltage clamp](#a-voltage-clamp)'s membrane with its inside let go (`I: 0`): a kick of current through
it fires a spike, and for some milliseconds after, a second needs a harder kick, or none will do. Each
threshold is found by bisection from the state the first spike left, a wait after the first kick began,
"fired" meaning that V passes 0 mV once the kick is over.

```js
import { compile } from 'driftlet';
import { bath, aqueous, hodgkinHuxley, pulse, shift } from 'driftlet/kit';

const T = 279.45; // HH's 6.3 °C
const out = { 'Na+': 440, 'K+': 20, 'Cl-': 450, 'A-': 10 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52, 'A-': 398 }; // squid, mM
const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
water.species.push({ name: 'A-', z: -1, cRef: 1000 });
water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
const hh = hodgkinHuxley({ T });
const dev = compile({
  T,
  library: [water],
  regions: [{ name: 'out', material: 'water', length: 1e-6, c0: out }, { name: 'in', material: 'water', length: 1e-6, c0: inside }],
  interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 85 }, gates: hh.gates, gating: { ...hh.gating, inside: 'in' }, species: { ...hh.species, 'A-': 'blocked' } } },
  contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', I: 0 }) },
  grid: { hmin: 20e-9, hmax: 0.2e-6 },
});
const kicked = (from, uA, by) => { // a 0.5 ms kick of uA (µA/cm²), starting now
  const r = dev.advance({ from, by, I: { right: shift(pulse({ start: 0, width: 0.5e-3, amplitude: uA * 0.01 }), from) }, promise: false, record: { every: 0.05e-3 } });
  if (!r.ok) throw new Error(r.reason);
  return r;
};
const fires = (from, uA) => kicked(from, uA, 6e-3).trace.terminals.right.V.some((V, k) => k > 10 && V > 0); // (the kick ends at row 10)
const threshold = (from) => {
  let lo = 0, hi = 128;
  if (!fires(from, hi)) return 'none up to 128';
  while (hi - lo > 1) { const m = (lo + hi) / 2; if (fires(from, m)) hi = m; else lo = m; }
  return hi;
};
const rest = dev.solve(); // between two baths, a true rest
console.log(`at rest, ${(1e3 * rest.terminals.right.V).toFixed(1)} mV: ${threshold(rest)} µA/cm²`); // => -62.5 mV: 9 µA/cm²
for (const wait of [5, 7, 8, 10, 12, 16]) { // ms after a first kick of 30 µA/cm²
  const s = kicked(rest, 30, wait * 1e-3), { h, n } = s.interfaces['out|in'].gates;
  console.log(`${wait} ms: ${threshold(s)} µA/cm²; h ${h.toFixed(2)}, n ${n.toFixed(2)}`); // => none up to 128, 102, 71, 39, 22, 7
}
```

A separate integration of Hodgkin and Huxley's four equations gives these thresholds within the bisection's
1 µA/cm². It also says which gate is in the way, by putting one back at its resting value just before the
second kick. **In the squid's equations potassium does most of the blocking at 4 to 7 ms, not sodium's
inactivation, the usual first explanation.** At 6 ms the threshold is about 200 µA/cm² as the spike left it,
121 with h (sodium's inactivation) put back, 39 with n (potassium's gate), 25 with both, against 9 at rest.
Both count, so name both. By 16 ms the second kick is easier than the first, the membrane swinging back past
its rest. "None" is up to the kick you stop at: there's no sharp end to the refractory period, and a late
spike can be a small one, so the 0 mV that counts as firing is a choice to state.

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
outside's $`\phi`$; [a membrane through a window](terminals.md#a-membrane-through-a-window-gated-channels)).
`hodgkinHuxley({ T })` writes HH's channels per area of membrane, and a port's conductances are per
volume, so each `G` is times `area`, the membrane per volume, 2/a. Cable theory isn't put in; it
comes out of the ions' drift. `ports.membrane.Vm[j]` and `ports.membrane.gates[name][j]` give the
membrane at each node. Both ends are sealed, and the stimulus is a second port injecting K⁺ near
one end: A/m² of the axon's cross-section, shared over its window (so a thinner axon, with more membrane to its
volume, needs it as $`1/a`$). A myelinated axon is
one region with several ports, each with its `window`, an internode's just a small capacitance
([an axon in parts](#one-axon-several-ports-a-stretch-with-its-sodium-channels-blocked)).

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
  const stimulus = shift(pulse({ start: 0, width: 0.2e-3, amplitude: 30 }), rest); // A/m² of the axon's cross-section, from the rest's time
  const probes = [{ x: 0.02, quantity: 'phi' }, { x: 0.04, quantity: 'phi' }]; // φ inside, the outside's held at 0
  const run = dev.advance({ from: rest, by: 4e-3, I: { stim: stimulus }, promise: false, record: { every: 5e-6, probes } });
  const { t } = run.trace, at = (v) => { const k = v.findIndex((x) => x > 0); return t[k - 1] - ((t[k] - t[k - 1]) * v[k - 1]) / (v[k] - v[k - 1]); };
  return 0.02 / (at(run.trace.probes[1]) - at(run.trace.probes[0]));
});
console.log(`${speeds[0].toFixed(2)} m/s on 2 mm cells, ${speeds[1].toFixed(2)} m/s on 0.5 mm`); // => 18.19 m/s, 18.71 m/s
```

`promise: false` is per-step error control at `rtol`, without the accuracy promise on the terminal
currents ([advance](running.md#advance)): the speed is read from φ, which no terminal reports. With
the promise at rtol 1e-6 the same runs give 18.17 and 18.70 m/s (6 Dec 2026): the per-step tier is
within 1e-3 here.

## one axon, several ports: a stretch with its sodium channels blocked

An axon that changes along its length (a drugged stretch, a node of Ranvier, a bare end) stays **one
region**: give it one membrane port for each part, each with its `window`. The axoplasm has no faces then,
and nothing to align or to say at them. Here a stretch from x = 20 mm has a share of its Na⁺ channels shut,
and the question is whether the spike comes out at 55 mm.

```js
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';
import { hodgkinHuxley, pulse, shift } from 'driftlet/kit';

const T = 291.65, VT = (GAS_CONSTANT * T) / FARADAY, a = 238e-6, area = 2 / a, L = 0.06; // the axon above
const inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 }; // mM
const outside = { 'Na+': 50 * Math.exp(0.05 / VT), 'K+': 400 * Math.exp(-0.077 / VT), 'Cl-': 52.5 * Math.exp(0.054387 / VT) };
const D = 1 / 0.354 / ((FARADAY * FARADAY) / (GAS_CONSTANT * T)) / (50 + 400 + 52.5), sp = (d) => ({ D: d, mu0: 0 });
const hh = hodgkinHuxley({ T });
const membrane = (window, open = 1) => ({ // `open`: the share of Na⁺ channels left working
  region: 'axon', window, V: 0, area, capacitance: { C: 0.01, zeroCharge: 0 }, bath: { c: outside, reference: 'phi' }, gates: hh.gates,
  species: Object.fromEntries(Object.entries(hh.species).map(([ion, link]) => [ion, { ...link, G: link.G * area * (ion === 'Na+' ? open : 1) }])),
});
const axon = (length, open) => compile({
  T,
  species: Object.keys(inside).map((name) => ({ name, z: name.endsWith('+') ? 1 : -1, cRef: 1000 })),
  materials: { axoplasm: { epsr: 0, species: { 'Na+': sp(D), 'K+': sp(D), 'Cl-': sp(D), 'A-': sp(1e-12) } } },
  regions: [{ name: 'axon', material: 'axoplasm', length: L, c0: inside }],
  ports: {
    before: membrane([0, 0.02]), numb: membrane([0.02, 0.02 + length], open), after: membrane([0.02 + length, L]),
    stim: { region: 'axon', window: [0, 1e-3], terminal: 'K+', species: { 'K+': { type: 'conductance', G: 1e6 } }, I: 0 },
  },
  grid: { hmin: 1e-3, hmax: 1e-3 },
});
for (const [length, open] of [[0.02, 1], [0.02, 0.4], [0.02, 0.3], [0.005, 0.001]]) {
  const dev = axon(length, open), rest = dev.advance({ by: 30e-3, promise: false }); // settled, cold from the concentrations
  const stim = shift(pulse({ start: 0, width: 0.2e-3, amplitude: 30 }), rest);
  const run = dev.advance({ from: rest, by: 6e-3, I: { stim }, promise: false, record: { every: 0.02e-3, probes: [{ x: 0.055, quantity: 'phi' }] } });
  if (!run.ok) throw new Error(run.reason);
  const v = run.trace.probes[0], k = v.findIndex((V) => V > 0);
  console.log(`${length * 1e3} mm with ${100 * open}% open: ${k < 0 ? 'stopped' : `through, at 55 mm after ${((run.trace.t[k] - rest.time) * 1e3).toFixed(2)} ms`}`); // => through, 3.32 ms, through, 3.86 ms, stopped, through, 3.76 ms
}
```

A separate integration of the cable equation with Hodgkin and Huxley's gates puts the edge in the same
place: a 20 mm stretch passes the spike with 34% of its channels open and stops it with 32%, a 10 mm one
passes it at 30% and not at 20%, and 5 mm with none at all is jumped, the current from the live side
reaching across (this axon's length constant is some 7 mm). So a block needs a dose and a length, which is
the slip to avoid: channels shut isn't a spike stopped. The length scales as $`\sqrt a`$: by that rule 20 mm
here is under 1 mm on a fibre 1 µm across. (Give a share of none as a small one: a conductance of 0 is
refused.)
