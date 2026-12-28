# Impedance, stability and branches

Three calls about a steady state: its small-signal response (a C–V curve, a Nyquist plot), whether the
device would stay in it, and the curve of steady states through its folds. Each takes a steady state as
`from` and never solves one for you: that's [`solve`](running.md#solve).

## impedance

`dev.impedance({ from, terminal?, f | omega | rates, numerics? })`: linearises about the steady
state given, $`Z = \delta V/\delta I`$ at one terminal, with I into the device.

| option | default | what it does |
|---|---|---|
| `from` | required | a steady state (a solve's, a branch's point) |
| `terminal` | `'right'` | the terminal excited and measured |
| `f`, `omega` or `rates` | required, one of them | frequencies in Hz, angular frequencies in rad/s, or Laplace rates s (1/s, numbers or `{ re, im }`); a number or a list |
| `profiles` | `false` | `true`: each point carries its `profile`, the response inside the device |

| result field | what it holds |
|---|---|
| `f`, `omega` | the frequencies, Hz and rad/s |
| `Z`, `Y` | `{ re, im }` over the frequencies (`Z.re[k]`), Ω·m² and S/m² |
| `currents[name]` | every terminal's current (into the device) per volt at the excited one, S/m²: the transadmittances (a transistor's $`g_m`$ is `currents.right` with its base excited); `currents[terminal]` is `Y` |
| `points[k]` | each frequency's own account: `ok`, its `roundoff`, where its current was read; with `profiles: true`, its `profile` |

Notes:

- **The other terminals keep their drives**: held ones at AC ground, driven ones open (a
  reference electrode, a port held at `I: 0`, is open: its $`\delta I = 0`$, its V moving). A
  terminal held at a voltage where every other holds a current is refused (its Y is zero by
  Kirchhoff): measure at a driven one.
- **A refused frequency refuses the call**: `ok` is false, `reason` says how many were refused, and
  `detail` why the first was. It is most often 0 Hz where a steady current would charge the device for
  ever, a terminal behind a resistance, or a frequency too slow for the arithmetic.
- **A terminal driven by a current is measured about the state its drive holds**:
  `dev.impedance({ from: dev.solve({ from, I: { right: 0 } }), f })` is the open-circuit
  impedance. Behind a resistance, `Y` is per volt of the source: the resistance is in series.
- **A double layer's capacitance wants cells inside its Debye length, and where it lacks them the result says
  how far off it is**, code `grid.debye`: "the impedance reads 400 times too small at 1 Hz, and is over 2% off up
  to 10000 Hz", with a `regrid` that mends it. A plate at its zero of charge holds no layer for a `solve` to warn of,
  and all of one in its response, so read this call's own `warnings`. `stability()` says the same of a mode such a layer slows.
- **Current can crowd at a pad's edge even at zero bias.** With one terminal excited, `grid.error` with
  `signal: true` warns when the grid looks too coarse for the current through a port's ungated
  `conductance`. Compare on `dev.regrid(warning.regrid)`. The check estimates no signed error.
- **The grid must also resolve how far the signal reaches.** In a porous
  electrode, $`\sqrt{\kappa/(\omega C a)}`$; at an electrode, the diffusion length
  $`\sqrt{2D/\omega}`$ at the highest frequency. When a substantial part of the oscillating flow dies
  away and lags within the first two cells at a surface, `grid.front` with `signal: true` gives an approximate
  frequency limit (`f`, Hz). A porous electrode can look like a single capacitor above it, with a phase near
  −90° where it should be −45°. Repeat on `dev.regrid(warning.regrid)` and compare. This check is for
  `f` and `omega`, and can miss a small branch of the current or a front inside the device.
- **A strictly neutral bulk has no displacement current of its own.** Above the frequency where
  it would set in (`r.neutralBulk` reads it), a warning says so, code `impedance.neutral-bulk`.
- **The response inside, `profiles: true`.** Each point's `profile` holds the complex small
  signal $`\delta X(x)`$ of every readout, the oscillation being $`\mathrm{Re}[\delta X(x)\,e^{i\omega t}]`$:
  `phi` (V), `mu` (J/mol) and `c` (mol/m³) per node, each `{ re, im }`, the terminals' `V` and
  `charge` (where a terminal has one: a plate's, a current-held terminal's), and what the device stores by name (a face's `diffuse` excesses,
  `gates`, `theta`; an electrode's `charge`; a port's), in the shape of a
  [stability mode's `profile`](#stability), so one reader draws both. It is **per volt of the
  excited terminal's $`\delta V`$**, whether a voltage or a current drives it (that terminal's `V`
  reads 1): the profile, `Y` and `currents` are one response in one unit, and per A/m² of a
  current drive (galvanostatic) it is the profile times `Z`. Behind a series resistance it is per
  volt of the source, as `Y` is, the terminal's own `V` then $`1 - RY`$. A species' voltage rail is `mu[name]` over $`z_i F`$.
  A failed point has none. The silver nitrate cell under [Using a device](running.md#using-a-device) reads one.

A Nyquist plot is −Im Z against Re Z, and the double layer's capacitance is Im Y over 2πf where that stays level, above
the first arc's peak (a faster reaction moves the peak up: by `k0: 10` below, no level stretch is left). (`Z.re` and the rest are typed arrays: `Array.from` one
before mapping it to anything but numbers.) A metal in still water, its double layer and its reaction: an arc at high frequency, where the
double layer shorts the reaction out, then diffusion's:

```js
import { compile } from 'driftlet';
import { ohmic, bath, half, aqueous, metal } from 'driftlet/kit';
import { lineChart } from 'driftlet/plot';

const salt = { 'H+': 1000, 'Cl-': 1050, 'Fe3+': 10, 'Fe2+': 10 }; // mM
const dev = compile({
  T: 298.15,
  library: [aqueous(Object.keys(salt), { epsr: 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 50e-6, c0: salt }],
  interfaces: { 'Pt|layer': { capacitance: { C: 0.2, zeroCharge: 0.75 }, diffuse: { epsr: 78.4 }, reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 0.01 }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0.7 }), right: bath(salt, { reference: 'phi', V: 0 }) },
  grid: { hmin: 5e-8, hmax: 1e-6 },
});
const f = Array.from({ length: 61 }, (_, k) => 0.01 * 10 ** (k / 10)); // 10 mHz to 10 kHz
const { Z, Y } = dev.impedance({ from: dev.solve({ I: { left: 0 } }), terminal: 'left', f });
const svg = lineChart({ x: Z.re, y: Z.im.map((v) => -v), label: '10 kHz at the left, 10 mHz at the right' }, { xlabel: 'Re Z (Ω·m²)', ylabel: '−Im Z (Ω·m²)' });
console.log(`the face stores ${(Y.im[50] / (2 * Math.PI * f[50])).toFixed(3)} F/m² at 1 kHz`); // => 0.185 F/m²
```

## stability

`dev.stability({ from, modes?, shifts?, contour?, numerics? })`: is this steady state one the
device would stay in? It linearises the time-dependent equations about the state, under the
state's own drives (a held terminal stays held, a driven one keeps its current, a resistance
keeps its R), and looks for the modes that decay slowest or grow: $`\delta x \propto e^{\lambda t}`$.

```js
import { compile } from 'driftlet';

// A neutral species in a closed layer, 8 cells: its amount is conserved (taken out), and the
// slowest mode left is the discrete diffusion mode, −4D sin²(π/2N)/h² = −9743.4 /s.
const dev = compile({
  T: 298.15,
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { d: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'layer', material: 'd', length: 1e-6, c0: { X: 1 } }],
  grid: { hmin: 1.25e-7, hmax: 1.25e-7 },
});
const st = dev.stability({ from: dev.solve() });
console.log(st.verdict, st.modes[0].re.toFixed(1)); // => stable, -9743.4
```

| option | default | what it does |
|---|---|---|
| `from` | required | a steady state |
| `modes` | 4 | how many of the rightmost modes to return |
| `shifts` | chosen from the device's own rates | `[{ re, im }]` (1/s) to search near: a frequency f is `{ re: 0, im: 2πf }`, for an oscillation hidden behind slower real modes |
| `contour` | `false` | `true`: count the growing modes inside a contour, a second route to the verdict, often where the others can't decide (an axon's rest, a device with gates). It takes seconds (its budget `numerics.contourBudget`) |

| result field | what it holds |
|---|---|
| `verdict` | `'stable'`, `'unstable'` or `'undecided'` |
| `reason` | where `ok` is false: why it couldn't decide (the verdict is then `'undecided'`, with the modes it did verify); with `ok` true, where the verdict is `'undecided'` (`detail`: each certificate it tried and why it failed), was counted at a driven terminal (`stability.counted`, below), or was decided by a certificate while the mode list stayed unresolved |
| `modes` | the verified modes, rightmost first: `re` (1/s), `im` (rad/s), `error` (1/s), and its shapes, `profile` and `left` |
| `window` | what the search covered: `complete`, and `modesResolved` (whether `modes` is the leading list with no gap) |

Notes:

- **Read `modes[0]` as the leading mode only where `window.modesResolved`.** A verdict can also
  be decided by a certificate (the dissipation's, the count at a driven terminal, or the contour's)
  while the list stayed unresolved; `reason` then says so after the verdict.
- **Behind a resistance, or at a held current,** a state can be unstable that would hold at its
  voltage. Where the device held there is shown to settle by itself, `stability()` counts what the
  drive lets grow, from the terminal's response at every frequency (Nyquist's criterion), and
  decides either way: `stable` behind a resistor means no disturbance grows, not that none was found.
  `code` is then `stability.counted`.
- **`'undecided'` is an answer**: the state isn't steady enough for the time-dependent
  equations, a conserved amount couldn't be taken out, or a growing candidate couldn't be
  verified. It can also come with `ok` true and every mode found decaying: a state whose modes
  couldn't all be counted and whose dissipation doesn't bound them, even with its terminals held (a
  reaction far from equilibrium, a gate), or one right beside a fold; `detail` says which.
- **A mode's shapes** are in the result's own readouts: `profile` is each readout's change per
  unit of the mode (`phi`, `mu`, `c` per node, `terminals[name].V`, and what the device stores:
  a face's `gates` and `theta`, an electrode's `charge`, a port's `gates`), and `left` is the
  mode's amplitude per unit of each stored readout added, so Σ left·profile is 1 for its own
  mode and 0 for another. A `left` that can't be named in full is `null`, with the warning
  `stability.left`.
- **Linear and local**: a state that decays from small kicks can still be left by a large one
  (an axon below its Hopf current still fires from a kick).
- **The modes are the discretised model's.**

## branch

`dev.branch({ from, terminal?, to, stability?, budgetMs?, numerics? })`: walks the device's steady
state along one terminal's drive (its `V`, or its `I` where the state holds a current there)
toward `to`, and says at each point whether the device would stay there. Where an I–V curve folds
back on itself, the way an S-shaped or N-shaped curve does, sweeping the drive with `solve()`
jumps off the edge. `branch()` steps along the curve's own length instead (pseudo-arclength
continuation in state and drive together), so it goes round the fold and back along the far side.

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

// A silicon pn diode swept from 0 to 0.4 V: no fold, every point decays under voltage drive.
const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e16) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(5), hmax: units.nm(100) },
});
const br = dev.branch({ from: dev.solve(), terminal: 'right', to: 0.4 });
const last = br.points.at(-1);
console.log(br.end, br.events.map((e) => e.kind).join(), last.stability.verdict, last.terminals.right.current.toFixed(1)); // => reached to, end, stable, 57.3
```

| option | default | what it does |
|---|---|---|
| `from` | required | a steady state: the branch starts at its drive |
| `terminal` | `'right'` | the terminal whose drive is followed, in its own kind (`V`, or `I` in A/m²) |
| `to` | required | where the branch ends |
| `stability` | `true` | `false`: no marks and no Hopf points, a curve at a fraction of the cost |
| `budgetMs` | none | wall-time budget, ms |
| `numerics` | | `{ maxSteps }`, … |

| result field | what it holds |
|---|---|
| `points` | `[{ V, I, terminals: { name: { V, current } }, dIdV, stability, growing, state }, …]`: each a certified steady state with its `state`, so `dev.solve({ from: br.points[k].state })` reads everything there |
| `events` | `[{ kind: 'fold' \| 'hopf' \| 'mismatch' \| 'end', V, I, … }]`: where stability is gained or lost, and where the branch ended; `V` and `I` are the terminal's there, as on every point (for an event found and not located, the nearest it came) |
| `end` | why the trace stopped, in words |
| `state` | its last point's, so `from: br` starts where the branch ended |
| `done` | `false` where `budgetMs` stopped it short of `to` |

Notes:

- **A mark is for the drive as held.** One curve can be stable everywhere under voltage drive
  and have an unstable stretch under current drive: a cell whose current peaks is that. Driven
  by current past the peak, the trace turns the peak as a fold and comes back along the far
  branch, where one real mode grows; held at a voltage, the same far branch is stable. Behind a
  series resistance R, the folds sit where the load line touches the curve; each point then also
  carries `source`, the source's voltage.
- **Events.** A fold is where the drive turns back; a Hopf point is where a complex pair of
  modes crosses into growth. A step whose count of growing modes changes with no event to
  explain it is reported as a `'mismatch'` (and a warning, `branch.mismatch`) rather than
  passed over in silence; an event found and not located is warned of, `branch.unlocated`. Two
  growing real modes that meet and leave the real axis as a pair (or a pair that splits on it)
  change no count, and are no mismatch. A point whose verdict is `'undecided'` keeps
  `stability()`'s reason in its mark.
- **What it can miss.** With `stability: false` there are no counts to check: an S whose legs lie within
  about 0.4 kT/q of each other in every potential can be stepped over, however wide it is, and the trace goes on along the
  far leg with `ok: true`. With them on, an S or an unstable stretch narrower than a step (`diagnostics.step`, in the
  drive's units) can still fall between two points: set `numerics: { step }` below the narrowest you're looking for.
- **Honest stops.** If the curve can't be followed further, the trace stops, and `end` says
  where.
- **`budgetMs`.** It stops between steps, at a point a continuation can start from: `ok: true`,
  `done: false`, its points so far, the warning `branch.budget`. Continue with
  `branch({ from: br, terminal, to, budgetMs })` along the same terminal to the same `to`; a
  chain retraces the uninterrupted trace's points.
