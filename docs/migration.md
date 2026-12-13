# Moving from driftlet 1.x to 2.0

For an agent (or a person) moving a 1.x definition or script to 2.0. The five changes that bite
most often come first, each as a 1.x snippet and its 2.0 form; the tables after them hold every
other 1.x spelling, its 2.0 form, and what a copied 1.x line meets.

What changed, in one paragraph: in 1.x a `Device` was a mutable cursor that held a state, and
`set()` moved it. In 2.0 `compile(def)` makes an immutable device, a state is a plain value each
call returns, and each call starts from the state you pass it (`from`). Every call takes one
options object and returns one result, `{ kind, ok, reason?, warnings, … }`. A copied 1.x line
fails on first use, with a message naming its 2.0 form. A few answers change with no error at all:
those are change 5, so read it even if your script runs.

**How to read the snippets.** A block marked `1.x` ran on driftlet 1.26.0, and a block marked `2.0`
runs on 2.0; a number after `// =>` is what that line prints. Each block starts with the setup
block of its version above it (the device and the imports). A message quoted as
`CallError: …` is the one 2.0 throws at the 1.x spelling, verbatim up to the `…`. All of it runs in
test/api-migration.test.js: the 2.0 blocks against 2.x, and each quoted message against what 2.x
throws. The 1.x blocks stand as 1.26.0 printed them (they ran against it until 2.0 replaced it in
the tree).

**Status words**, in the tables: **not built** means a 1.x feature 2.x doesn't have yet: it is
refused by name meanwhile, and its row changes when it lands (where ROADMAP.md's Next has it, the
row says so); **dropped** means 2.x won't carry it, with the reason and what to write instead.

---

## The five that bite most often

### 1. A definition is plain data: named regions, no `build()`

1.x's kit `build({ stack })` read a list left to right, its ends the contacts. 2.0's definition
says the same thing directly: `regions` each with a `name`, `contacts: { left, right }`, and the
faces between regions in `interfaces`, keyed `'A|B'` by the names of the regions they join (here
two regions of one material need no face). `library` merges the data pieces by name, as `build()`
did. `T` has no default: 1.x's 298.15 K beside silicon data made for 300 K was a silent 0.6% in
kT. The kit's contacts take an options object.

```js 1.x setup
import { Device, units } from 'driftlet';
import { build, layer, ohmic, semiconductor } from 'driftlet/kit';

const def = build({
  T: 300,
  library: [semiconductor('Si')],
  stack: [
    ohmic(0),
    layer('Si', units.um(1), { name: 'n', donors: units.perCm3(1e17) }),
    layer('Si', units.um(1), { name: 'p', acceptors: units.perCm3(1e16) }),
    ohmic(0),
  ],
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
```

```js 2.0 setup
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

const def = {
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
};
```

What the 1.x spellings meet:
- `build(…)`: `KitError: build() became a plain definition in 2.0: library: [semiconductor('Si'), …], regions: [{ name, material, length }], interfaces: { 'A|B': … }, contacts: { left: ohmic({ V: 0 }), right: … }`
- `ohmic(0.5)`, and `ohmic({ V: 0 }, ['e-'])`: `KitError: ohmic takes an options object in 2.0: ohmic({ carriers: ['e-'], V })…`
- `bath(c, 'Cl-')`: `KitError: bath takes an options object in 2.0: bath(c, { reference, V })…`
- a definition without `T`: `DefinitionError: T: give the device's temperature in K…`
- a region without a name: `DefinitionError: regions[0].name: give each region a name (faces, ports, edits and readouts are keyed by it)`

A hand-written 1.x definition (`new Device({ species, materials, regions, interfaces: [...] })`)
moves the same way: name the regions, and key the faces. `interfaces` given as an array, one per
face in order, is still read.

### 2. `compile(def)`, and a state you pass: `from`

A device holds no state, so there is nothing for `set()` to move. A drive is a control of the call
(`V`, `I`, `R`, by terminal name), and each call starts from the state you pass as `from`: a result
or its `r.state`. Left out, `from` means a cold start, the definition's own (the result says
`start: 'cold'`). A terminal the call doesn't name keeps the drive of the state it starts from, as
`set()` held a drive for every later call.

```js 1.x
const dev = new Device(def);
dev.solve();
const I = [];
for (const V of [0.2, 0.4, 0.6]) {
  dev.set({ contacts: { right: { V } } }); // the drive, then a solve warm from the device's state
  I.push(dev.solve().terminals.right.current);
}
console.log(I.map((i) => i.toPrecision(3)).join(', ')); // => 0.00871, 18.7, 3.90e+4
```

```js 2.0
const dev = compile(def);
let s = dev.solve(); // cold: start === 'cold'
const I = [];
for (const V of [0.2, 0.4, 0.6]) {
  s = dev.solve({ from: s, V: { right: V } }); // warm from the last state, at this drive
  I.push(s.terminals.right.current);
}
console.log(I.map((i) => i.toPrecision(3)).join(', ')); // => 0.0224, 47.9, 9.89e+4
```

(The currents are 2.56× 1.x's: silicon's band data changed, change 5.)

`set()`'s other two jobs are verbs of their own, each returning a new device; a state moves to it
by `carry`, explicitly:

```js 1.x
const dev = new Device(def);
dev.set({ contacts: { right: { V: 0.5 } } });
dev.solve();
dev.set({ grid: { hmin: units.nm(0.5), hmax: units.nm(10) } }); // a regrid, the state carried
const fine = dev.solve().terminals.right.current;
dev.set({ regions: [{ ...def.regions[0], length: units.um(2) }, def.regions[1]] }); // new hardware
const long = dev.solve().terminals.right.current;
console.log(fine.toFixed(1), long.toFixed(1)); // => 858.2, 847.6
```

```js 2.0
const dev = compile(def);
const on = dev.solve({ V: { right: 0.5 } });
const fine = dev.regrid({ hmin: units.nm(0.5), hmax: units.nm(10) }); // same physics, a new grid
const longer = dev.edit({ 'regions/n/length': units.um(2) }); // new hardware: '/'-paths by name
const a = fine.solve({ from: fine.carry(on) }), b = longer.solve({ from: longer.carry(on) });
console.log(a.terminals.right.current.toFixed(1), b.terminals.right.current.toFixed(1)); // => 2197.1, 2170.9
```

What the 1.x spellings meet:
- `new Device(def)`: `CallError: Device became compile(def) in 2.0: a device is immutable and holds no state; each call takes { from: state } (dev.solve({ from: r, V: { right: 0.4 } }))`
- Keep page state beside the compiled device, for example `{ dev, rest }`, or in a `Map` keyed by
  the device. Assigning a new field such as `dev.rest` throws a `TypeError` with this guidance.
- `dev.set(…)`, any patch: `CallError: set() became three verbs in 2.0: a drive is a control of the call (dev.solve({ from, V: { right: 0.4 } })), a new grid is dev.regrid(grid), a hardware change is dev.edit(patch); a state moves to the new device by newDev.carry(state)`
- a state of the old device passed to the new one: `CallError: solve: from is a state of another device: carry it first, dev.carry(state)…`
- `dev.solution()`: `CallError: solution() is the result itself in 2.0 (r.phi, r.terminals)`

**Where 1.x's `dev.solve()` and 2.0's differ without an error:** after a transient, 1.x's solve
started from the device's state; 2.0's `dev.solve()` without `from` starts cold, from the
definition's `c0`. For a device whose contacts feed every species the steady state is the same
either way; for one with a sealed amount (a closed cell, a battery's host, a floating gate's
charge) it is the steady state of *the definition's* amounts, and the result warns
(`'cold.sealed'`). Pass `from` to keep the state's.

### 3. A current is into the device; `ok` is the test; a failed result throws when read

1.x's `sol.current` was the right contact's current toward +x, so a forward diode with its p side
on the right read negative. 2.0 has one sign rule: what belongs to a terminal is into the device
(`r.terminals[name].current`, A/m²; 1.x's `sol.terminals` already read this way), what belongs to a
place in x is toward +x. `sol.converged` is `r.ok`, and `r.reason` says why when it is false. A
failed result keeps no state: reading its `state` or a readout throws its reason, so a script that
never tests `ok` stops at its first read instead of carrying NaN.

```js 1.x
const dev = new Device(def);
dev.set({ contacts: { right: { V: 0.5 } } });
const sol = dev.solve();
console.log(sol.converged, sol.current.toFixed(1), sol.terminals.right.current.toFixed(1)); // => true, -858.7, 858.7
```

```js 2.0
const dev = compile(def);
const on = dev.solve({ V: { right: 0.5 } });
console.log(on.ok, on.terminals.right.current.toFixed(1), on.terminals.left.current.toFixed(1)); // => true, 2198.3, -2198.3
const cut = dev.solve({ from: on, V: { right: 0.7 }, newtonOnly: true, numerics: { maxIterations: 1 } });
console.log(cut.ok); // => false
try { cut.terminals; } catch (e) { console.log(e.name); } // => ResultError
```

What the 1.x spellings meet:
- `sol.current`: `ResultError: r.current (1.x: the right contact's current toward +x) became r.terminals.right.current, into the device: its negative`
- `sol.terminalVoltage`: `ResultError: r.terminalVoltage became r.terminals.right.V − r.terminals.left.V`
- `sol.converged`: `ResultError: r.converged became r.ok (and r.reason when it is false)`
- `sol.contacts`: `ResultError: contacts became terminals, into the device: r.terminals.left and r.terminals.right (at the right contact the sign flips from 1.x's toward +x)`
- a readout of a failed result: `ResultError: solve failed, so it has no terminals: …` (its reason)

Every other field of a 1.x solution is in the readouts table below; each one 2.0 names otherwise
or lacks throws its form when read.

### 4. `advance` takes one options object; a waveform is a control; a trace is asked for

1.x's `advance(tEnd, opts)` took an absolute end time and traced every accepted step. 2.0's takes
`{ from, by }` (a duration) or `{ from, to }` (a time on the state's clock), a waveform as a control
of the call (`V: { right: ramp(…) }`: never in the definition), and records only what you ask for,
`record: { every }` or `{ times }`. Each time is landed on, with requests near a breakpoint
coalescing on its left side at a jump (under `promise: false`, below, a time inside a step is read
from the step's interpolant). The trace's terminals are by name
and into the device; the charge each passed since the call began is `passed`.

```js 1.x
import { ramp } from 'driftlet/kit';
const dev = new Device(def);
dev.solve();
dev.set({ contacts: { right: { V: ramp({ from: 0, to: 0.5, duration: 0.5e-6 }) } } });
const run = dev.advance(1e-6); // to t = 1 µs
console.log(run.trace.current.at(-1).toFixed(1)); // => -858.7
```

```js 2.0
import { ramp } from 'driftlet/kit';
const dev = compile(def);
const run = dev.advance({ from: dev.solve(), by: 1e-6, V: { right: ramp({ from: 0, to: 0.5, duration: 0.5e-6 }) }, record: { every: 0.25e-6 } });
console.log(run.trace.t.length, run.trace.terminals.right.current.at(-1).toFixed(1)); // => 5, 2198.3
```

A trace's row 0 is the call's start, t0 (1.x's recorder kept the start frame too), so the four
landings come after it.

The accuracy knob changed too. 1.x's `tol` was each step's error in thermal units; 2.0's `rtol`
(1e-3) is relative, with global error control, and by default each terminal current's error is
carried and held within its promise (docs/internals.md). This run takes 405 steps in 2.0
(measured 3 Dec 2026, each step's error held to √rtol·rtol; 230 under a first try at rtol alone,
since removed). The 1.x run took 55 (measured at f295f98, where the two end currents agree to 12 digits
on 1.x's silicon).
`promise: false` is per-step control at rtol, as 1.x's pages ran, with no error estimate and no claim
on the error beyond each step's own, for a page's animation: 225 steps here, recorded or not, since a
record time inside a step is read from the step's interpolant (BDF2's quadratic, the current its slope;
`record.probes` from the state it interpolates) rather than cutting a step to land on it. What that measures: the Fe CV recorded every mV within 1.0e-3
of the peak of the promised trace, the axon's V_m within 2.5 mV at rtol 1e-3
(test/advance-promise-off.test.js); 1.x's pages, read at their own steps, ran within 4.3e-3 of that
CV's peak.

What the 1.x spellings meet:
- `dev.advance(tEnd)`: `CallError: advance takes one options object in 2.0: advance({ from, by: dt }) or advance({ from, to: t }) (1.x's advance(tEnd) was absolute)`
- `dev.step(dt)`: `CallError: step(dt) became advance({ from, by: dt, step: dt, method: 'be' }) in 2.0 (a fixed step; method 'bdf2' by default)`
- a waveform on a contact in the definition: `DefinitionError: contacts.right.V: a waveform is a control in 2.0, not part of the device: pass it to advance(), e.g. dev.advance({ from, by: t, V: { right: triangle(…) } })`
- `tol`: `CallError: advance: tol became rtol in 2.0: relative, with global error control (1e-3 by default), not 1.x's absolute thermal units`
- `run.trace` when nothing was recorded: `ResultError: advance records nothing unless asked in 2.0: record: { every: Δt } or { times: [t, …] } gives r.trace…`
- `run.trace.current`: `ResultError: trace.current (1.x: the right contact's, toward +x) became trace.terminals.right.current, into the device: its negative`
- `run.trace.terminals.right.charge`: `ResultError: trace.terminals[name].charge became .passed in 2.0 (the charge passed since the call began, apart from a terminal's stored charge)`

The clock is the state's, as in 1.x: a waveform's `t`, `record.times` and `to` are absolute. A
second `advance` handed the same `pulse` finds it in the past; the kit's `shift(wave, r)` starts a
waveform at a result's time. `by: 0` and `to: r.time` apply a drive jump at the same time as
the starting state. A positive `by`, unlike 1.x's absolute `advance(tEnd)`, lets the solver check
the intended duration before adding it to the clock. 2.0 refuses the call if the clock stays put
or the represented duration differs by more than 0.1%: the cutoff guards a pulse's length, not
accuracy, and smaller changes are accepted, with the accuracy promise at the reported time. For a
fast pulse late in a run, `retime(r, 0)` (exported beside `compile`) moves the state's clock near
zero, its transient history with it, so the next `advance` continues it as on the old clock; shift
the waveforms (`shift(wave, -r.time)`) and record times by the same amount, and track the absolute
time separately. Late on a clock a segment between breakpoints shorter than about eight of its
resolutions is one step; where that step is rejected the call refuses, naming the clock and retime.

### 5. Answers that move without an error

**Silicon's band data.** 2.0's `semiconductor('Si')` takes N_c, N_v and E_g as one set from Green
(J. Appl. Phys. 67, 2944, 1990): n_i = 1.07e10 cm⁻³ at 300 K, where 1.x's numbers (N_c 2.8e19 and
N_v 1.04e19 cm⁻³, a 1.12 eV gap) gave 6.7e9. A silicon diode's current is 2.56× 1.x's at the same
bias (n_i² is 2.59×), and its built-in voltage 24 mV lower (this one's, 0.795 → 0.770 V). To compare
with a number 1.x gave, put 1.x's three values back:

```js 2.0
const si = semiconductor('Si'), band = si.materials.Si.species;
band['e-'].cRef = units.perCm3(2.8e19); // 1.x's N_c
band['h+'].cRef = units.perCm3(1.04e19); // 1.x's N_v
band['h+'].mu0 = units.eV(1.12); // 1.x's gap
const dev = compile({ ...def, library: [si] });
console.log(dev.solve({ V: { right: 0.5 } }).terminals.right.current.toFixed(1)); // => 858.7 (the old one)
```

Ge and GaAs keep 1.x's numbers.

**Stability verdicts.** 1.x's `'no growing mode found'` is 2.0's `'stable'`, and its `'neutral
within resolution'` is `'undecided'`; `'unstable'` and `'undecided'` are as they were. A comparison
with the old strings is false, silently:

```js 1.x
const dev = new Device(def);
dev.solve();
console.log(dev.stability().verdict); // => no growing mode found
```

```js 2.0
const dev = compile(def);
console.log(dev.stability({ from: dev.solve() }).verdict); // => stable
```

**A cold `solve()`** (change 2): without `from`, the definition's amounts, not the last state's.

**A stored charge.** `r.terminals[name].charge` is new in 2.0: the charge a terminal's plate
stores. The charge a terminal *passed* during a run, 1.x's `trace.charge`, is
`trace.terminals[name].passed`.

**An insertion host's port voltage.** 2.0 writes a host as a conductor's `inserted` neutral Li⁰
on a Frumkin lattice, and its port's voltage against the collector is +μ_Li/F, opposite in sign to
an OCV against Li/Li⁺; 1.x's template read `terminals.wire.V > 3.9` as an OCV (ROADMAP.md, "src
hosts", and docs/internals.md, "Insertion hosts").

**An insertion host's diffusion.** 1.x's host was an ion and its carrier, each at a constant `D`,
so its chemical diffusivity was $`D\,(1/(1-x) - 2x\Omega/RT)`$ on a regular solution, growing without
bound as the host fills. 2.0's Li⁰ hops onto free sites only, a lattice gas, so it is
$`D\,(1 - 2x(1-x)\Omega/RT)`$: $`(1-x)`$ times 1.x's at every filling, and never above `D`. The same `D`
gives the same diffusion only near empty. To keep a measured $`D_{\mathrm{chem}}`$, scale `D` to it.
On demos/insertion.html (2 µm, `D` 1e-15 m²/s, Ω/RT 1.2), half full, that is 0.8e-15 m²/s in 1.x and
0.4e-15 in 2.0 (each measured from the host's Warburg impedance, to 0.2%). Cycled at 2 C, 1.x's loop
settled near full (x̄ 0.62 to 0.98), and 2.0's is symmetric about half full.

---

## Every 1.x spelling

### The calls

| 1.x | 2.0 | what a 1.x call meets |
|---|---|---|
| `new Device(def)` | `compile(def)` | change 2 |
| `dev.solve(opts)` | `dev.solve({ from?, V?, I?, R?, light?, newtonOnly?, numerics? })` | the name stays; without `from` it is cold |
| `dev.set(patch)` | a control; `dev.regrid(grid)`; `dev.edit(patch)`; `newDev.carry(state)` | change 2 |
| `set({ contacts: { right: { I: 0 } } })` (switch a held V to a current) | `dev.solve({ from, I: { right: 0 } })`: the kind is a control too | change 2's set() message |
| `dev.step(dt, { method })` | `dev.advance({ from, by: dt, step: dt, method: 'be' })` | change 4 |
| `dev.advance(tEnd, opts)` | `dev.advance({ from, to: tEnd })` or `{ from, by: dt }` | change 4 |
| `dev.impedance(freqs, { terminal })` | `dev.impedance({ from, terminal, f })`, about the steady state you pass | `CallError: impedance takes one options object in 2.0, impedance({ … }): impedance({ from, f: [...] }) about a steady state…` |
| `dev.impedance({ f })` after a solve | the same, with `from`: 2.0 never solves for you | `CallError: impedance: about a steady state: from: dev.solve(…) (2.0 doesn't solve one for you, so the state you read Z about is the one you have)` |
| `dev.stability(opts)` after a solve | `dev.stability({ from })` | verdicts: change 5 |
| `dev.branch({ terminal, to })` after a solve | `dev.branch({ from, terminal, to })` | `CallError: branch: from a steady state: from: dev.solve(…)` |
| `dev.solution()` | the result is the solution | change 2 |
| `dev.solution()` before any solve (the cold start's layout) | none: solve cold | dropped (2.0 has no unsolved state) |
| `dev.solver.time` | `r.time`, a result's clock | `CallError: the device holds no time in 2.0: r.time, a result's clock (a state is a value each call returns; dev.solver is gone)` |
| `dev.grid` | `dev.x`, node positions (m) | `CallError: dev.grid became dev.x (node positions, m) in 2.0; a new grid is dev.regrid(grid)` |
| `DeviceError` | `DefinitionError` (compile), `CallError` (a wrong call), `ResultError` (reading what a failed result lacks), `KitError` | `CallError: DeviceError became DefinitionError in 2.0 (compile's refusal of a definition); a wrong call throws a CallError, and reading what a failed result lacks a ResultError`, made or in `e instanceof DeviceError` |
| `SolverError` | `r.ok === false`, `r.reason` | `CallError: SolverError is gone in 2.0: a call that runs and can't answer returns ok: false with its reason (r.reason), and a wrong call throws a CallError` |

### Options

| 1.x | 2.0 | what a 1.x option meets |
|---|---|---|
| solve `tol` | `numerics: { rtol }`, a row tolerance (1e-11) | `CallError: solve: solve has no tol in 2.0: its row tolerance is solver internals, numerics: { rtol }…` |
| solve `continuation` | `dev.branch({ from, terminal, to })` for a path you want to see; solve ramps by itself | `CallError: solve: solve ramps and continues by itself in 2.0; a path you want to see is dev.branch({ from, terminal, to })` |
| solve `maxSteps` (continuation steps) | none: solve ramps until it converges or says why; Newton's are `numerics: { maxIterations }` | `CallError: solve: solve has no maxSteps in 2.0: it ramps and continues by itself until it converges or says why; its Newton iterations are numerics: { maxIterations } (200 by default)` |
| solve `budgetMs` | the same: spent → `ok: false, done: false`, code `solve.budget`, no state | — |
| advance `tol` | `rtol`, relative, global | change 4 |
| advance `dtMax` | `maxStep` | `CallError: advance: dtMax became maxStep in 2.0` |
| advance `dt0` | `numerics: { initialStep }` | `CallError: advance: dt0 became numerics.initialStep in 2.0` |
| advance `maxSteps` (a pause: after that many steps, not done, the state kept) | a page that framed a run by steps frames it by wall time, `budgetMs` (`ok: true, done: false`, the state reached; go on with `advance({ from: r, to, budgetMs })`), or by time, `by` or `to`. `numerics: { maxAttempts }` is no pause: it caps the step attempts and refuses past them ("step budget exhausted …") | `CallError: advance: advance has no maxSteps in 2.0: 1.x's paused the run after that many steps (not done, the state kept); 2.0 pauses by a page's frame, budgetMs …` |
| advance `budgetMs` (a page's frame) | spent → `ok: true, done: false`, the state reached, warning `advance.budget`. A rejected trial's next step travels with the state even when the clock stays put. Resume with `advance({ from: r, to, budgetMs })`. `record.every` counts from each frame's start and `record.times` gives one grid across frames: pass the whole grid every frame, and each call records the times in its span (after its start, to its end, one within the clock's rounding of either landing on it) and skips the rest | — |
| advance `probes` | `record: { every \| times, probes }`, read at each time landed on, `r.trace.probes[j]` | `CallError: advance: probes moved into record in 2.0: record: { every: Δt, probes: [{ x, species }, { interface: 'A|B', gate }] }…` |
| probe `{ interface: 0, species }` / `{ interface: 0, gate }`; `region: 1` | `{ interface: 'A|B', flux }` / `{ interface: 'A|B', gate }`; `region: 'name'` | a `CallError` naming the 2.0 form |
| advance's automatic trace, `done`, `rejected`, `steps` | `record`; `done`; `r.diagnostics.accepted`, `.rejected` | change 4; readouts below |
| 1.x's per-step accuracy | `promise: false`: per-step control at rtol, each record time inside a step read from its interpolant | — |
| impedance `frequencies` | `f` (Hz), or `omega` (rad/s), or `rates` (s⁻¹) | `CallError: impedance: frequencies became f in 2.0 (Hz, a list: impedance({ from, f: [1, 1e3] })), or omega in rad/s` |
| impedance `profiles` (δφ, δc per frequency), `r.profiles[k]` | `impedance({ from, f, profiles: true })`: each point's `profile`, the response inside the device in a stability mode's shape (`phi`, `mu`, `c` per node, `{ re, im }`; `terminals[name].V` and `.charge` (a plate's, a current-held terminal's), and what the device stores by name: `interfaces['A\|B'].diffuse`, `.gates`, `.theta`, `electrodes['A\|B'].charge`, `ports[name]`), per volt of the excited terminal's δV whether a voltage or a current drives it, as `Y` and `currents` are (1.x's driven terminal was per unit current: multiply by Z for that; behind a series R, per volt of the source); a failed point has none | `ResultError: r.profiles[k] became r.points[k].profile in 2.0: impedance({ from, f, profiles: true })…` |
| impedance `relError` | each frequency's `points[k].ok` and `.roundoff` | — |
| impedance: Z at the excited terminal alone | `Z` and `Y` there, and `currents[name]`, every terminal's current (into the device) per volt of the excited one's, S/m²: a transistor's $`g_m`$ is `currents.right` with its base excited, reciprocal ($`Y_{ab} = Y_{ba}`$) at equilibrium | — |
| stability `frequencies` (Hz) | `shifts`, in s⁻¹ | `CallError: stability: frequencies (Hz) became shifts, in s⁻¹: a frequency f is the shift { re: 0, im: 2πf }` |
| stability `profiles` (mode shapes), a mode's `profiles` | every mode's `profile`, each readout's change per unit of the mode (`phi`, `mu`, `c`, `terminals[name].V`, and what the device stores by the readout's name: `interfaces['A\|B'].gates`, `.theta`, `.diffuse[side].excess`, `electrodes['A\|B'].charge`, `ports[name].gates`, a current-held terminal's `charge`), and `left`, the mode's amplitude per unit of each stored readout added: summed over the stored readouts, left·profile is 1 for its own mode and 0 for another (1.x's `termV` is `profile.terminals[name].V`) | `CallError: stability: profiles: every mode carries its shapes in 2.0, r.modes[k].profile (each readout's change per unit of the mode) and r.modes[k].left (the mode's amplitude per unit of each stored readout)`; `ResultError: r.modes[k].profiles became r.modes[k].profile in 2.0 (phi, mu, c; termV is profile.terminals[name].V), with left, its dual` |
| stability `kBar`, `debug`; results `drift`, `deflated`, `rejectedSpurious`, `residual` | `modes: [{ re, im, error }]`, `window`, `diagnostics` | dropped (internals) |
| branch `maxSteps` (1.x returned the trace's points so far) | `budgetMs` stops a trace partway with its points (`ok: true, done: false`), or a nearer `to`. `numerics: { maxSteps }` caps the trace's steps and refuses past them (`maxSteps (N) reached at … V`) | `CallError: branch: branch has no maxSteps in 2.0: 1.x's returned the trace's points so far; 2.0 stops a trace partway by budgetMs …` |
| branch `budgetMs` | the same: spent → `ok: true, done: false`, its points so far (each with its state), warning `branch.budget`; continue from the last point along the same parameter, `branch({ from: br, terminal, to, budgetMs })`, which picks up the trace's tangent and step (a chain retraces the uninterrupted trace's points) | — |
| branch `voltageBound` | — | **not built**; meets `"… is not an option"` meanwhile |
| branch `stability` | the same: `stability: false` traces the curve with no marks and no Hopf points (a three-terminal BJT's base from 0.6 to 0.7 V, 24 points either way: 136–212 ms against 1.24–1.89 s marked, about 9×); `true`, each point marked, by default | — |
| branch `solutions` | each point carries its state: `br.points[k].state` | dropped; meets `"… is not an option"` |
| branch events `'fold'`, `'hopf'` | the same | — |
| branch event `'stability mismatch'` | a warning, code `'branch.mismatch'` | — |

### Readouts

| 1.x | 2.0 | what a 1.x read meets |
|---|---|---|
| `x`, `region`, `phi`, `c`, `mu`, `V`, `Vstd`, `time` | the same | — |
| `current`, `terminalVoltage`, `converged`, `contacts` | `terminals[name]`, `ok` | change 3 |
| `terminals[name].{ V, current }` | the same, with `charge` (stored) and `supply` (each species, mol/(m²·s)) | — |
| `plates` | `terminals[name].charge` | `ResultError: r.plates became r.terminals[name].charge in 2.0 (the charge a terminal's plate stores, C/m²)` |
| `steady` | `r.state.status === 'steady'` | `ResultError: r.steady became r.state.status === 'steady' in 2.0 (r.kind names the verb that made the result)` |
| `iterations` | `diagnostics.iterations` | `ResultError: r.iterations became r.diagnostics.iterations in 2.0` |
| `steps`, `rejected`, `substeps` | `diagnostics.accepted`, `.rejected` | `ResultError: r.steps became r.diagnostics in 2.0 (advance's accepted and rejected steps: r.diagnostics.accepted, .rejected)` |
| `history` | `diagnostics.history`; a transient's own is in `r.state` | `ResultError: r.history (the solver's bookkeeping) became r.diagnostics.history in 2.0…` |
| `T`, `geometry`, `regions` | `dev.definition.T`, `.geometry`, `.regions` | `ResultError: r.T became dev.definition.T in 2.0 (the device's temperature, which the definition must give)` (and so on for each) |
| `species` | the same, `[{ name, z }]` in the definition's order, on every result | — |
| `charge`, `conservation` | `amounts`, what the device conserves at its drive, each `{ label, amount, closed }` (`label` in the definition's words, `amount` mol/m², `closed` false where a held current moves it; a trap's per-node states summed by region) | `ResultError: r.conservation became r.amounts in 2.0 (what the device conserves, each { label, amount, closed }; 1.x's drift ledger is not kept: compare r.amounts between two results, or check(r)'s conservation)` |
| `flux[name]`, along x | the same: each segment's flux toward +x, a total through the cross-section (mol/(m²·s) planar), a face's segment its links' and ties' | — |
| `D[name]`, per node | the definition's `D` | **not built**: `ResultError: r.D[name] (1.x: each node's diffusivity) is not in 2.0.0 (2.x)…` |
| `muStd[name]` | the same: μ° + zFφ (J/mol), μ° alone for a neutral species | — |
| `interfaces[f]`, by index | `interfaces['A\|B']`, by the regions' names | — |
| `interfaces[f].{ D, N }` | `interfaces['A\|B'].{ displacement, flux }`, per m² of the face: a membrane's displacement too, and a conductance's or permeability's flux | — |
| `interfaces[f].rates` (each reaction's net rate, a number) | `interfaces['A\|B'].rates[k]` gives a reaction with `equation`, `rate` and `total`. Read `.rate` for the net rate per area | Coercing the entry throws a `ResultError` pointing to `.rate` |
| `interfaces[f].gates` | the same | — |
| `interfaces[f].coverage`, `.bare`, `made.surface` | `interfaces['A\|B'].theta` (each surface species' coverage by its name), `.bare` (θ₀, from the levels, keeping its digits as θ₀ → 0) and `made.surface`, as a port's `theta` and `bare` | — |
| `interfaces[f].{ made, oneWay, diffuse }` | the same, by the face's name; a diffuse layer's `plane` is the layer's concentration undrawn, and 1.x's `draw` is `electrodes[k].draw` (each reaction's θ, its plane's deficit). A participant the layer gathers (K < 0) is read undrawn, its face showing the plane's level, where 1.x bounded its row, w = −X/√(1 + X²), and put that face's level up to 1 RT under the plane's (steps.html's Fe³⁺ at η = −0.5 V: 25.7 mV in its drawing; against a resolved layer 2.0's face is the plane's to 0.004 RT, test/gathered-draw.test.js) | — |
| `interfaces[f].{ V, dipole }` | the same where each means something: `V` at a membrane (gates, or one material on both sides), between its outer planes; `dipole` where the face is aligned by one. Elsewhere reading one throws why (a Galvani difference; a metal's `zeroCharge`) | — |
| `interfaces[f].sheetCharge` | `interfaces['A\|B'].sheetCharge` (C/m²), at a pinned or capacitive face | — |
| `interfaces[f].links`, `contacts[side].links` | `interfaces['A\|B'].links`, `terminals[side].links`: each species passed, by its link's type | — |
| `ports[k]`, an array | `ports[name]` | `ResultError: r.ports[0] became r.ports[name] in 2.0, by the port's name…` |
| `ports[k].{ V, charge }` | `terminals[name].{ V, charge }`: a port is a terminal | `ResultError: r.ports.gate.charge became r.terminals.gate.charge in 2.0 (the charge its plate stores, C/m² of the device's cross-section)` (and `ResultError: r.ports.gate.V became r.terminals.gate.V in 2.0…`) |
| `ports[k].sigma`, per node | σ = C·(V − zeroCharge − φ) at each node of `ports[name].x`; its ∫aσ dx is `terminals[name].charge` | `ResultError: r.ports.gate.sigma (1.x: its plate's charge per area of electrode at each node, C/m²) is not read out in 2.0…` |
| `ports[k].current`, the total | `terminals[name].current`; per node of `ports[name].x`, `ports[name].nodeCurrent` (every port has a readout, an electrode of reactions alone too) | `ResultError: r.ports.gate.current (1.x: the total it brings into the device, A/m²) became r.terminals.gate.current in 2.0…` |
| `ports[k].flux[name]` | `terminals[name].supply`, what it supplies through its outside phase (an electrode's carrier's) | `ResultError: r.ports.gate.flux (1.x: each species it brings into the device, mol/(m²·s)) is not read out in 2.0…` |
| `ports[k].area`, per node | `dev.definition.ports[name].area`, one number | `ResultError: r.ports.gate.area (1.x: the electrode's area per volume at each node, m²/m³) became dev.definition.ports.gate.area in 2.0 (one number over its window)` |
| `ports[k].rates[q][j]` | not read out: `ports[name].nodeCurrent` per node, and kit `polarization(r, { port, x }, V)` each reaction's rate at a spot | `ResultError: r.ports.gate.rates (1.x: each reaction's net rate per node, mol/(m²·s) of electrode) is not read out in 2.0…` |
| `ports[k].coverage[name][j]`, `bare[j]` | `ports[name].theta[name][j]`, `bare[j]` | `ResultError: r.ports.gate.coverage became r.ports.gate.theta in 2.0 (with a surface: each species' coverage per node by its name, and bare, θ₀)` |
| `bulkReactions[k]` | still a record with per-node `rate` and integrated `total`. `regions` lists the names where it runs (1.x gave a total for each region). `path` and `equation` identify the reaction | — |
| (none: what a light generated) | `light[name]`, `{ rate, total, multiple }`, read as `bulkReactions` are | — |
| `electrodes[k]` | `electrodes['A\|B']`, by the face's name, as `interfaces`, `ports` and `terminals` | `ResultError: r.electrodes[0] became r.electrodes[name] in 2.0, by the face's name 'A\|B'…` |
| `warnings`, strings | `[{ code, message, fix, detail, where }]`, on every verb | — |
| `trace.t`, `.current`, `.voltage`, `.charge` | `trace.t`, `trace.terminals[name].{ current, V, passed }`, row 0 the call's start t0⁺ (1.x's recorder's start frame) | change 4 |
| `trace.probes` | `record.probes`, read as `r.trace.probes` | — |

### The definition

| 1.x | 2.0 | what it meets |
|---|---|---|
| `T` left out (298.15 K) | `T` required | change 1 |
| `version: 1` | `version: 2`, or none | `DefinitionError: version: 1 is driftlet 1.x's; this is driftlet 2, and a 1.x definition is migrated by the table in docs/migration.md…` |
| a material's data for another T (warned) | refused | `DefinitionError: materials.Si: its data are for 300 K and the device is at 350 K: make the material at 350 K…` |
| a region with no `name` | `name` required | change 1 |
| `c0` as a function | a table `{ x, values }` in device x; kit `tabulate(f, { x0, x1 })` | refused, naming `tabulate()` |
| a `c0` that isn't neutral in a strictly neutral region (ε = 0), refused with the definition | compiled (a cold `solve` takes it as a seed for sealed totals); a cold `advance`, which starts at each node's `c0`, refuses it before it starts | a CallError, "advance: a cold start begins at each region's c0, and regions[0].c0: at x = … m its charge, Σ z·c0, is … mol/m³, but 'water' is strictly neutral (ε = 0)…", naming a `c0` that would balance it |
| `grade: { 'e-': …, epsr }` | `grade: { species: { 'e-': … }, epsr }` | `DefinitionError: regions[0].grade.e-: grade's species moved under grade.species in 2.0…` |
| `interfaces: [f0, f1, …]` | `interfaces: { 'A\|B': … }` (the array still read) | — |
| a face's or contact's `phi: { type: 'capacitive', C }`, `zeroCharge` | `capacitance: { C, zeroCharge }` beside a conductor; between two materials with φ (a membrane), `capacitance: { C }`, the displacement through it $`-C\,(\Delta\phi - \mathtt{dipole})`$, so a zero charge at a drop is the face's `dipole` | `DefinitionError: contacts.left.phi: { type: 'capacitive', C } became capacitance: { C, zeroCharge } in 2.0 (zeroCharge inside it, as at a port)` |
| a contact's `phi: 'neutral'` | `phi: 'uncharged'` | `DefinitionError: contacts.left.phi: 'neutral' became 'uncharged' in 2.0 (no displacement passes the contact; 'bulk' is the charge-neutral end)` |
| a contact's `phi: 'bulk'` beside ε > 0 where a charged species there isn't held in equilibrium (blocked, or passed at a rate: an electrode's spectator ion, a minority carrier's surface velocity, a trap's states, one carrier of `ohmic({ carriers })`) | for a metal electrode, a plate at the neutral end's alignment, `phi: { type: 'pinned', zeroCharge: 'neutral' }` (`ohmic({ V, phi: { type: 'pinned', zeroCharge: 'neutral' } })`; never picked for you): V − φ at the end where its box holds no charge at the common zero-voltage reference, computed once at compile, counting a rate link's species at its link's level, a minority a recombination there ties to the held majority, and a trap's states at their captures' zero affinity (1.x's answers at every steady state those fix, its own where every species is held; it differs in transients and under a rate link's current, where the plate holds the field's charge); refused by name where a blocked ion that moves sits at the end (its amount there is the whole device's to set: Ag \| AgNO₃'s NO₃⁻), where a number is the remedy, `phi: { type: 'pinned', zeroCharge }` (V − φ at the end where it holds no charge), or `capacitance: { C, zeroCharge }`; `phi: 'uncharged'` where the material continues past the contact (zero field there); or hold the species. 1.x took it, and its end box's neutrality (in place of Gauss's law) let φ at the end float off V while the field's charge was booked at V: the contact did work it didn't book (Ag \| AgNO₃ 20 nm \| Ag with NO₃⁻ blocked: Re Y < 0 from 1e8 to 1e11 rad/s, −7.4% of \|Y\| at 1e9). An immobile species no reaction or light makes or takes is fixed charge, and doesn't count; at ε = 0, unchanged. `'uncharged'` puts the end's half box in series at high frequency (a jump's displacement, C(∞)), where a pinned plate doesn't | `DefinitionError: contacts.left.phi: 'bulk' holds the end of 'cell' (ε > 0) neutral in place of its Gauss law, which stays passive only while every charged species there is held in equilibrium…` |
| a bath that seals a charged species (`sealed`) beside ε > 0 | `{ ...bath(c, { … }), phi: 'uncharged' }` (the solution continuing past the contact), or the species at a trace in `c`; where what it leaves out is immobile (binding sites, a trap's states), a plate at its neutral end's alignment, `{ ...bath(c, { … }), phi: { type: 'pinned', zeroCharge: 'neutral' } }` | `DefinitionError: contacts.left.bath: it seals 'K+', a charged species of 'cell' (ε > 0), so the bath's neutral end…` |
| a face's `phi: 'neutral'` (a Donnan face) | `phi: 'uncharged'`, or `planes: []`; still the default between two strictly neutral (ε = 0) sides and beside a φ-free one | `DefinitionError: interfaces["a\|b"].phi: 'neutral' became 'uncharged' in 2.0 (a Donnan face: no charge on it and no displacement through it, φ jumping freely; between two strictly neutral (ε = 0) sides it is the default)` |
| a rate link across a Donnan face (`{ type: 'permeability', P }`, `{ type: 'conductance', G }` at a `phi: 'neutral'` face between two solutions: a barrier every ion crosses, Frankenhaeuser–Hodgkin's periaxonal space) | the same, at `phi: 'uncharged'`: GHK's flux (or $`G\,(V_{i,L} - V_{i,R})`$) through the face's free jump, each side's φ its own; with no tie across it the jump is the zero-current one, with an equilibrium link beside it the tied species' partition of the amounts at each instant. Gated links stay a membrane's (`capacitance`) | — |
| a reaction across a Donnan face (between two solutions, neither a conductor) | — | **not built**: `DefinitionError: interfaces["a\|b"].reactions: a reaction across a Donnan face (phi: 'uncharged') is not built yet; across a pinned face (an alignment, dipole or step) it is. One species crossing needs no reaction: species: { name: { type: 'conductance', G } } (S/m²) works here` |
| a face between two conductors (1.x's `phi: 'neutral'` there) | — | **not built**: `DefinitionError: interfaces["Pt\|Au"]: a face between two conductors (phi: 'uncharged') is planned, not built` |
| a metal region against a semiconductor (1.x passed the metal's e⁻ across the face, into the semiconductor's) | a contact on the semiconductor's end, `ohmic({ carriers, V })` or a Schottky barrier (a pinned `phi` with its carriers at their emission velocities); a metal region there blocks the e⁻, written `species: { 'e-': 'blocked' }` (a gate, an insulator's capacitance) | `DefinitionError: interfaces["Au\|Si"].species: 'Au' is a conductor whose carrier e- is also a species of 'Si', and nothing crosses a conductor's face but by a reaction, so this face blocks it: say so, species: { 'e-': 'blocked' }…` |
| a metal's face with `phi: 'neutral'` (1.x's bare face, its default beside a strictly neutral electrolyte) | `phi: 'uncharged'`: no double layer, no charge on the face and no displacement through it, V_F − φ at the edge free, its reactions carrying the whole current (Nernst exact at rest, no charging current, no C_dl in its impedance); at least one reaction (with none the metal is disconnected, refused), and no `capacitance`, `diffuse`, `inner` or `surface` beside it. Never the default: an omitted `phi` beside a metal is refused, naming it and a double layer, `capacitance: { C, zeroCharge }` (1.x defaulted to the bare face beside ε = 0, and asked beside ε > 0) | `DefinitionError: interfaces["Pt\|water"].phi: 'neutral' became 'uncharged' in 2.0 (beside a metal, 1.x's bare face: no double layer, no charge on it and no displacement through it, its reactions carrying the whole current)` |
| a face's `sheetCharge` | the same (C/m²): at a pinned face on its plane (in the general form, its plane's `fixedCharge`), at a membrane on its right plate, at that side's plane, as 1.x's; a metal's face holds its own charge, so it is refused there, as in 1.x | — |
| a face's `surface` (a tethered couple, Langmuir adsorbates, `bare`) | the same, at a face beside a conductor with a double layer (`capacitance: { C, zeroCharge }`; on an uncharged face, not built), its reactions Butler–Volmer or Marcus–Hush–Chidsey and drawn across an analytic layer as the face's others are. A chemical step on the sites (Tafel's `2 Hads = H2`) takes no `alpha`, as at a port (1.x took one). 1.x's warning of a surface covered to a bare fraction under 1e-10 is gone: θ₀ keeps its digits | — |
| face gates (rates read in φ_R − φ_L) | `gates` with `gating: { inside, voltage }` | `DefinitionError: interfaces["out\|in"].gating: gates read the membrane's voltage, inside less outside: give gating: { inside: 'in' or 'out', voltage: 'bath-to-bath' (the rates' fit, Hodgkin and Huxley's) or 'membrane' }` |
| `conductance`, `permeability` links at a pinned face | the same, ungated (a pinned face's drop is its dipole, fixed: gates are a membrane's, a capacitive face's) | `DefinitionError: interfaces["n\|p"].species.e-.gates: a pinned face's drop is its dipole, fixed, so a gate there never moves…` |
| a face reaction at a non-conductor face, `(left)`/`(right)` labels (ion transfer, a pump) | the same; a label may also be the side's region's name, `'Li+(cathode)'` | — (a species on both sides needs its link given, as in 1.x) |
| a face reaction by sides, `{ left: { 'Li+': -1 }, right: { 'Li+': 1 }, k0 }` | an equation (or `nu`) with labels, `'Li+(left) = Li+(right)'` | `DefinitionError: interfaces["n\|p"].reactions[0].left: 1.x's { left, right } spelling is an equation (or nu) in 2.0, …` |
| interface SRH, `srh: { vn, vp, n1 }` at a face; exciton splitting | the same, at a pinned face (its $`p_1 = n p\,e^{-a}/n_1`$ as 1.x's, the face's dipole in it) | — (at a capacitive face, whose drop would move p₁: **not built**) |
| a face or port reaction's `lambda` (Marcus–Hush–Chidsey) | the same | — |
| a reaction's `vmax`, `K` (saturating kinetics) | `saturating: { vmax, K, vmaxReverse }`, a reversible two-state law, its `K` refit (below); at a face, a membrane, an electrode's face (its layer resolved) and a port | `DefinitionError: interfaces["Pt\|water"].reactions[0].vmax: 1.x's vmax and K became saturating: { vmax, K, vmaxReverse } in 2.0, a reversible two-state law (Haldane's), bounded on reverse drive (at −vmaxReverse) where 1.x's grew without bound…` |
| a reaction's `fixed` participants (`'Ag(s)'`, H₂O, H₂, ATP) in `bulkReactions`, at a face, at a port | the same | — |
| `fixed: { photon: μ }` generating from a photon reservoir | the same (a reversible chemostat at μ, as 1.x's); for light as a constant rate, `light: { name: { material, rate } }` | — |
| (new) a zero charge against a couple with a solid | `zeroCharge: { E, vs: { equation: 'AgCl + e- = Ag + Cl-', fixed: { AgCl: μ, Ag: 0 }, at: { 'Cl-': c } } }` | — |
| a bulk reaction's `kf` as a profile | — | **not built** |
| a contact's `bath: { c }` with no reference | `bath: { c, reference }`; `reference: 'phi'` where it is exact (every bath an ideal solution of one material, each read so: kit.md) | `DefinitionError: contacts.left.bath.reference: give the bath's reference…` |
| a contact's `bath` of another material than its end's (a Donnan step there) | the same, `bath(c, { reference, material, V })` (a reference, as every bath) | — |
| a contact's `bath` under a statistics model | `bath(c, { reference, V })` includes the bath material's excess chemical potentials at `c`, also with `material` at a Donnan step | use a species or kit electrode as the reference, since `reference: 'phi'` is reserved for ideal baths |
| contact links `conductance`, `exchange`, `velocity` (surface recombination, thermionic emission) | the same; at a metal's contact a conductance is the drive's series resistance, `R = 1/G` | `DefinitionError: contacts.right.species.e-: 'Cu' is a conductor, whose carrier passes its contact in equilibrium: a contact resistance is a series resistance behind the terminal's V, R = 1/G (Ω·m²), the drive's R` |
| a terminal's `V: { t, values }` (or `pulse(…)`) | a control of `advance` | change 4 |
| `ports: [{ name, … }]` | `ports: { name: { … } }` | `DefinitionError: ports: in 2.0 ports are an object keyed by name, like contacts…` |
| a port's `from`, `to` (m from its region's left end) | `window: [x0, x1]`, in device x | `DefinitionError: ports.p.from: a port's window is window: [x0, x1] in device x in 2.0 (1.x's from/to were metres from its region's left end)` |
| a port's window of no width (`to === from`) | — | **not built** (ROADMAP, Next) |
| a port's `area` as a profile | — | **not built** (ROADMAP, Next) |
| `photogeneration(…)` in `bulkReactions` | `light: { name: { material, flux, alpha } }` | kit row below |
| one light through several materials | `light: { name: { flux, alpha: { AlGaAs: 2e7, GaAs: 1e6 } } }`, with no `material` | — |
| statistics `{ type: 'insertion', species: ['Li+', 'e-'], cMax, A }` (an insertion host: the ion and its carrier, each with its own `D`) | a conductor's `inserted: { Li: { D, mu0, cMax, g } }`, the neutral Li⁰ on a lattice, met by a port's reaction (docs/statistics.md); 1.x's regular-solution `A: [Ω]` is Frumkin's `g = −2Ω/RT`. Its chemical diffusivity is $`(1-x)`$ times 1.x's at the same `D` (change 5): scale `D` to keep a measured one | refused, naming `inserted` |
| statistics `ocv: { x, E, muRef }` (an insertion host) | a conductor's `inserted` species with `ocv: { x, E, muRef, z }` in place of Frumkin's `g`: E against a reference where its μ is `muRef` (default 0), μ = muRef − zFE, z the ion's charge (default 1); 1.x's interpolant, so 1.x's compositions on one table to 1e-13. Its `mu0` is the reference a reaction's rate reads its activity against | — |
| custom statistics (`evaluate`, a function) | named by a string through `compile(def, { extensions })` | **not built** (ROADMAP, Next) |
| statistics (a lattice, Debye–Hückel) in a face's analytic diffuse layer | resolve the layer on the grid, or ideal ions there | **dropped**: Gouy–Chapman's isotherm is of ideal ions, and the excesses under statistics have no closed form |
| a material given twice, identically, in a library | once | refused |
| everything else (`species`, `materials`, `fixedCharge`, `donors`, `acceptors`, `velocity`, `mixing`, `dipole`, `step`, `diffuse`, `capacitance` at a port, `geometry`, `grid`, the other statistics) | the same | — |

**A neutral plate beside a port or a Maxwell–Stefan mixture.** For `zeroCharge: 'neutral'`,
2.0 uses the contact and port reservoir levels with every terminal voltage set to zero. The
levels keep their offsets and neutral chemical potentials. An independent port drive can
charge the end box after compilation. If its reservoir disagrees with another on a species'
reference level, or if the port adds its own plate charge to the end box, give the contact a
numeric `zeroCharge`. The computed alignment also works for Maxwell–Stefan gases and
one-volume-carrier liquids with ε > 0 when the mixture has mobile charge and charge of both
signs, counting the fixed charge. An open reservoir's held levels must fill its volume.
For a strictly neutral Maxwell–Stefan liquid, use `phi: 'bulk'` to solve the end's neutrality
with the pressure-dependent closure. A pinned contact there needs a diffuse layer.

**A grid 2.0 refuses.** A face's analytic diffuse layer now states the mesh it needs: the cell at
its edge must be wider than the layer's exclusion, about λ_D(1 − sech(zs/2)) at a drop s in thermal
units. 1.x took any grid; at 10 mM salt and a 135 mV drop a 5 nm edge cell is refused where 1.x
answered. The refusal says so; give the region a larger `hmin` there.

**Saturating kinetics, rewritten.** 1.x's `vmax` and `K` were a one-sided law,
$`r = v_{\max}\prod_{\nu<0}\left(c/(c+K)\right)^{|\nu|}\left(1 - e^{-a}\right)`$: it had the affinity's
sign, so it dissipated, but its `vmax` bounded it only forward. Driven backward (the cell demo's
pump at $`\Delta G_{\mathrm{ATP}}`$ = 10 kJ/mol and $`V_m`$ = −400 mV, at 25 °C $`a = -26.1`$) it ran at
−9.48e3 mol/(m²·s), 1.9e10 times its `vmax`. 2.0's `saturating` is a reversible two-state law,
Haldane's reversible Michaelis–Menten:

```math
r = \frac{v_f X - v_r Y}{1 + X + Y}, \qquad X = \prod_{\nu<0}\left(\frac{c}{K}\right)^{|\nu|}, \qquad \frac{v_f X}{v_r Y} = e^{a},
```

with $`v_f`$ = `vmax` and $`v_r`$ = `vmaxReverse` (default `vmax`). Haldane's relation fixes the
backward step's saturation, so the rate is zero only at $`a = 0`$, has its sign everywhere
($`r\,a \ge 0`$), stays within $`-v_r < r < v_f`$, and is mass action where $`X`$ and $`Y`$ are small.
The affinity's electrical part moves the backward step alone, so driven forward the rate is the
substrates' alone. A `K` is given for each reactant with a concentration, by its name in the
equation (`'Na+(right)'`) or its species'; a fixed participant (ATP) takes none, its saturation in
`vmax`, nor does a metal's electron. Its `K` are one joint binding step's ($`X = 1`$ with every
reactant at its `K`), where 1.x's were independent sites', so 1.x's numbers give another curve:
refit them. For the cell demo's pump:

```js nocheck
// 1.x
{ equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: dG, ADP: 0 }, vmax: 5e-7, K: { 'Na+': 10, 'K+': 1.5 } }
// 2.0
{ equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: dG, ADP: 0 }, saturating: { vmax: 1.4e-7, K: { 'Na+': 25.8, 'K+': 1.5 } } }
```

That fit is within a factor 1.43 of 1.x's forward rate over $`\mathrm{Na}^+_{\mathrm{in}}`$ 5–100 mM
(at 37 °C and 4 mM K⁺ outside; 1.x's `K` kept, the two-state law's rate at rest is 10.8 times 1.x's).
Mass action (`k0` in place of `saturating`) still works, but it grows as $`\mathrm{Na}_{\mathrm{in}}^3`$
where a pump saturates: matched to 1.x at 12 mM, it runs 3.69, 20.3 and 125 times 1.x's rate at 24, 50
and 100 mM. Each participant is read at its side of the membrane (beside an analytic diffuse layer,
at the layer's plane, as the permeabilities are). Beside an electrode's analytic diffuse layer, and
on a face's or a port's sites, a two-state law is **not built**. (The blocks aren't run: `dG` is the reader's.
test/saturating.test.js runs this pump against Mullins–Noda's pump–leak potential and its static
head, and a uniporter against the closed form in series with diffusion.)

### The kit

| 1.x | 2.0 | what it meets |
|---|---|---|
| `build`, `layer`, `combine` | a plain definition; `library: [pieces]` merges by name | change 1, and `KitError: combine() became the definition's library: [pieces], merged by name…` |
| `alloy(from, to, L, opts)` | a graded region, `grade: { species, epsr }`, profiles from `tabulate()` | `KitError: alloy() became a graded region: regions: [{ name, material, length, grade: { species: { 'e-': { mu0, cRef, D } }, epsr } }] (each a profile { x, values }: kit tabulate())` |
| `ohmic(V, species)` | `ohmic({ carriers, V \| I \| R, phi })` (`phi` its φ law, `'bulk'` by default: a plate beside a trap is `ohmic({ V, phi: { type: 'pinned', zeroCharge: 'neutral' } })`) | change 1 |
| `bath(c, reference, drive, opts)` | `bath(c, { reference, V \| I \| R, offset, sealed, material })` | change 1 |
| `recorder(dev, { every, times })`, `frame(t)` | `advance({ from, by, record })`; frames from the states it returns | `KitError: recorder became advance's record option: dev.advance({ from, by, record: { every: dt } }) → result.trace` |
| `injector(…)` | a port | `KitError: injector() became a port: ports: { name: { region, window: [x0, x1], terminal, species: { name: { type: 'conductance', G } }, I } }` |
| `photogeneration(…)` | `light` | `KitError: photogeneration() became light: light: { sun: { material, flux, alpha } } (a source keyed by name)` |
| `recombination(…)` | `bulkReactions` | `KitError: recombination() became bulkReactions: [{ equation: 'e- + h+ = 0', kf \| srh \| auger }]` |
| `hodgkinHuxley({ inside, outside, T })` | `hodgkinHuxley({ T })`, and the face names its inside | `KitError: hodgkinHuxley no longer takes the baths: name the face's inside (gating: { ...hh.gating, inside: 'in' }) and compile translates the rates for its layers` |
| `pulse`, `square`, `ramp`, `triangle` | the same, plain `{ t, values, repeat? }`; and `shift` | — |
| `SHE`, `AgAgCl` (a `half()`, `{ equation, fixed }`) | `{ equation, fixed, ion, offset }`: the same couple, read through its ion (`offset` = its level above the wire's electrons); `AgAgCl`'s solids are `AgCl` and `Ag` (1.x: `AgCl(s)`, `Ag(s)`). As a reference it uses the device's T from 0 to 50 °C. Use `agAgCl(T).fixed` in explicit half-reactions. | — |
| `semiconductor`, `aqueous`, `metal`; `IONS`, `H2O`, `WATER_EPSR`, `METALS`, `SEMICONDUCTORS`; `units` | the same (silicon's data: change 5). `aqueous(names, { T })` now evaluates μ° at T. Use `waterMu0(T)` for liquid water in `fixed`. | — |
| `half(equation, fixed)` | the same | — |
| `level(sol, half, { standard })` → Float64Array | `level(r, half, { standard })` → a plain array, each participant's charge its device's (a copy of a result: read off it as μ̄/(FV), refused where μ̄ = 0 exactly); a kit electrode (`AgAgCl`, `SHE`, `{ ion, offset }`) read as `r.V[ion] − offset` (Ag/AgCl uses the device's T when available); `standard: true` reads each participant's μ° + zFφ as 1.x's did (a neutral's μ° from `r.muStd`; a copy of a result without `muStd` refused, naming `fixed`) | — |
| `trap(lib, opts)` → `{ library, bulkReactions, c0, c0For }` | `trap(piece, opts)` → `{ library, bulkReactions, c0, trap }`, plain; `t.c0For(doping)` → `trapC0(t, doping)` | reading `t.c0For` throws a `KitError` naming `trapC0` |
| `ghkCurrent`, `henderson`, `planck` | the same (refusals a `KitError`) | — |
| `vacuumLevel`, `vacuumDipole`, `vacuumZeroCharge` | the same, reading a 2.0 definition (its library merged) | — |
| `unitWarnings(def)` → strings `'path: message'` | `unitWarnings(def)` → `[{ code: 'units.D', message, fix: 'path: …', where: 'path' }]`, on 2.0's spelling | — |
| `describe(def)` | `describe(def)` of a 2.0 definition, compiled first (a definition 2.0 refuses throws its `DefinitionError`); faces by name, and a light's line | — |
| `check(dev, sol)` → items `converged`, `solution`, `warnings`, `balance`, `conservation`, `grid`, `order` | `check(r)`, the result knowing its device: items `result` (the call answered, with a solution: a carried state is a start, and fails), `warnings`, then for a steady state `balance` (each species' ledger, from the compiled channels: every feature's terms), `power` (new: the second law's book, what the terminals and light bring in = what is dissipated, which sees a state not steady inside where the ledgers' transport telescopes away), `grid` (`dev.regrid` twice as fine, the state carried there and solved), `order` (the species reversed by `dev.edit`); for a stepped state `conservation` (each conserved amount against the call's start, less what a current drive brought in: 1.x checked closed stretches against the definition's) and `grid` (false for a wall charge confined to one oversized half-cell, otherwise null). No `solution` item: a result is a value, never stale | `KitError: check takes a result in 2.0: check(r) (1.x's check(dev, sol) took the device and its solution; a 2.0 result knows its device)` |
| (new) where the power goes | kit `dissipation(r)`: `check(r)`'s power book split by mechanism (each species' transport, each reaction, each face's transfer), by place and along x (W/m³ per node, a face's part a sheet at its x), the parts summing to its total; a steady state only, a transient refused, saying why ([kit](checking.md#where-the-power-goes)) | — |
| `traces(sol, opts)`, `speciesRole(sol, name)`, `typeset(name, z)` | `traces(r, opts)`, `speciesRole(r, name)` (or `speciesRole(dev.definition, name)`), `typeset` the same; each species' charge and each region's name and material from the result's device (every region is named in 2.0, so a band reads `name (material)` where 1.x's unnamed `region k` read its material); a trace's `x` and `y` plain arrays (copies, as 2.0's results are plain; 1.x's were Float64Arrays); a copy of a result (posted from a Worker) is drawn with its definition, `traces(r, { definition: dev.definition })`; a branch's point by solving from it, `dev.solve({ from: br.points[k].state })` | `KitError: traces: this solve result is a copy (spread, cloned or posted from a Worker), which no longer knows its device: pass the device's definition with it, traces(r, { definition: dev.definition })` |
| `particles(sol, opts)`, `polarization(dev, sol, { face }, V, opts)` | `particles(r, opts)`, the same options and swarm, each reaction (bulk, at a face, at a port) making and unmaking dots at its one-way rates; `polarization(r, { interface: 'A\|B' }, V, { surface })` or `{ port: name, x }`, plain arrays (with a surface, `bare` and `theta`: 1.x's `coverage`, spelt as the readouts spell it, its old name refused), each rate the reaction's compiled law with the metal's level moved, the result's own to the bit at its level (a port's V its terminal's). A result knows its device, so 1.x's refusal of a solution from before a `set()` is gone | `KitError: polarization takes a result in 2.0: polarization(r, { interface: 'A\|B' } or { port: name, x }, V) (1.x's polarization(dev, sol, { face }, V) took the device and its solution; a 2.0 result knows its device)` |
| `live(def, { onsolution, worker, maxRamp })`, `.set(patch)` | `live(def, { onresult, worker, budgetMs, promise })`: `.set(controls)` a drive (`{ V: { right: 0.4 } }`), a warm solve from the last good state with no recompile, cold where that fails; `.edit(patch)` a hardware change (`dev.edit`'s patch), the last state carried to it; `.define(def)` a new definition, solved cold; `.advance(opts)` one frame of a transient from the last result (`budgetMs` and `promise: false` the live device's, for an animation). Each is a promise of `{ result, info }`, the result the last good one; changes made while one runs are solved together, once. No ramp: a 2.0 solve ramps by itself. A definition patch given to `set()` answers `info.failed`, naming `edit` and `define`. `onresult` is called on a failure too, with the last good result and `info.failed`, `info.reason`, as 1.x's `onsolution` was once a solve had succeeded (before any, 2.0 calls it with `null`, where 1.x didn't call it) | `KitError: live: onsolution became onresult in 2.0 (onresult(result, info), a result as a verb returns it)`; `KitError: live: maxRamp is gone in 2.0: …` |
| `perovskiteCell({ V, light, bulkSRH })`, `PEROVSKITE_SCANS`, `hysteresis(trace, turn)` | `perovskiteCell` the same cell as a 2.0 definition (regions and faces by name, the light a source), its `V` a number: a waveform or a held current is a call's control (`dev.advance({ from, to, V: { right: wave } })`); `PEROVSKITE_SCANS` the same; `hysteresis(trace, { turn, terminal })` (or `hysteresis(trace, turn)`, 1.x's) reads a 2.0 trace, `r.trace` or one gathered across calls (the current into the device, so the current out is −current; the cell's voltage the terminal's less the other's), each sweep named by its direction (`rev` where the voltage falls, whichever runs first), `turn` by default the voltage's extreme, and returns it beside 1.x's figures | `KitError: perovskiteCell: V is the spiro contact's voltage (V), a number: a waveform is a call's control in 2.0, dev.advance({ from, to, V: { right: wave } }) (got …`; `KitError: hysteresis: 1.x's trace { t, voltage, current } became a 2.0 trace, { t, terminals: { name: { V, current } } } (advance's with record: r.trace), its current into the device (the current out is read as −current)` |

### Plot, Worker, types

| 1.x | 2.0 | status |
|---|---|---|
| `driftlet/plot`: `bandDiagram(sol)` (with `energy: true`), `levelChart`, `THEME`, `themeColor`, `labelParts` | `bandDiagram(r)` (its options `traces`' and `levelChart`'s, `definition` among them for a copy of a result); `levelChart`, `THEME`, `themeColor`, `labelParts` the same; refusals are `KitError`s. The same SVG as 1.x's on the same device (src/plot.js; `driftlet/plot` once src is src) | in 2.0 |
| the kit's `live(def, { worker: true })` | the same, and `driftlet/worker` beneath it: `await compileInWorker(def)` is a device whose verbs run in a Web Worker, each a promise of the result `compile(def)`'s device returns, to the last bit (a wrong call rejects with the same error); `regrid` and `edit` in the same Worker; states cross both ways (a worker's state is `from` for the page's own `compile(def)` of the definition, and the reverse); its results take every helper (`traces`, `bandDiagram`, `level` at once; `particles`, `polarization` and `check` compile the device on the page's thread, once, and `check` solves there) | in 2.0 |
| TypeScript declarations (`types/`) | from 2.0's JSDoc (src/types.js and the public face's): `npm run types` emits them into `types/`, only those the exports reach; the definition, the options, each verb's result and its readouts are named types (`Definition`, `SolveResult`, `AdvanceTrace`, …) exported from `driftlet`, the kit's helpers typed, and test/types.test.js holds them to real results | in 2.0 |
| a saved state | a state from another driftlet version is refused: it is another model | states don't cross versions |
