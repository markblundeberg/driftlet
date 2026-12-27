# Running a device and reading its results

The calls: `solve` (a steady state), `advance` (a transient), `edit`, `regrid` and `carry` (new hardware,
the state kept), and what a result holds, field by field. Its neighbours: [the definition](definition.md),
the drives a call takes ([terminals](terminals.md)), and [impedance, stability and branches](impedance.md).

## Using a device

```js nocheck
const dev = compile(def);                                   // immutable: it holds no state
const rest = dev.solve();                                   // a steady state, cold: the definition's own start
const on = dev.solve({ from: rest, V: { right: 0.3 } });    // …from a state, at a drive
const run = dev.advance({ from: on, by: 1e-3, record: { every: 1e-5 } }); // a transient, by a duration
const z = dev.impedance({ from: on, f: [1, 10, 100, 1e3] }); // small-signal impedance about a steady state
const st = dev.stability({ from: on });                     // would the device stay there?
const br = dev.branch({ from: on, terminal: 'right', to: 1 }); // the curve of steady states, through folds
const fine = dev.regrid({ hmin: 1e-9 });                    // the same device on another grid
const next = fine.solve({ from: fine.carry(on) });          // a state moves to it by carry
```

Every verb takes one options object and returns one **result**:
`{ kind, ok, reason?, code?, fix?, detail?, warnings, diagnostics, state?, …readouts }`.

- **`ok`** is the test. Where it is false, `reason` says why in a sentence or two for the page's
  reader: what the device can't do, or what driftlet couldn't find. `fix` is what its author can change, in
  driftlet's own spelling. `code`, which ends the reason too, is its kind
  (`'limit.depleted'`, `'solve.not-found'`, `'grid.layer'`, …: [codes](codes.md)
  lists them), for a page to act on, and `detail` the solver's own account, whole. A cause is named only
  where the state shows it: `solve.not-found` says an answer wasn't found, not that there is none.
  Reading the result's `state` or a readout throws a `ResultError` with the reason.
- **`from`** is where the call starts: a result (`from: r`) or its state (`from: r.state`). Left
  out, the call starts **cold**, from the definition alone (`r.start` says `'cold'` or `'from'`).
  `from: undefined` is an error, so a loop that passes a failed step's state stops there instead
  of restarting cold. A state belongs to its device: another device's is refused, naming `carry`.
- **A state is a plain value**: keep it, copy it, post it to a Worker. `state.status` is
  `'steady'` (a solve's, a branch's point), `'stepped'` (an advance's) or `'carried'`;
  `state.time` is its clock and `state.controls` the drive it holds. `impedance`, `stability` and
  `branch` need a steady state, and never solve one for you.
- **`warnings`** is an array of `{ code, message, fix?, detail, where?, note? }`, `[]` where nothing is past its
  threshold: something likely not what was meant, or a caveat on the answer. `message` is for a page to
  show: what on it can't be trusted, and by how much, in no code but its own at the end, `(grid.error)`. `fix`
  is for its author: what to write to change that. `detail` is the measure behind it. `note: true` marks one with nothing in it for a reader (a budget's clean stop, a
  carry's fresh start, an error smaller than a plot shows), which a page leaves out. `message`, `fix`, `detail` and a refusal's
  `reason` are prose, and may be reworded in any release: read `code`, which is stable, and the named fields. A number a
  warning's `fix` works out is one of those too, a grid as `regrid` (`dev.regrid(w.regrid)`: one warning's, then solve again), else under its option's name (`offset`, `mu0`, `maxStep`, …). Filter on `code`
  (`'grid.debye'`, `'cold.sealed'`, `'advance.budget'`, …: [codes](codes.md) lists them).
- **`numerics`** holds each verb's solver internals by name; an unknown one is refused with the
  list. The knobs that are the call's own (`rtol`, `maxStep`, `budgetMs`) are at the top level.

For example, a silver nitrate cell between silver electrodes: its impedance spectrum and the salt's swing inside, then the
current transient after a voltage step.

```js
import { compile } from 'driftlet';

const electrode = { V: 0, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' };
const dev = compile({
  T: 298.15,
  species: [
    { name: 'Ag+', z: 1, cRef: 1000 },
    { name: 'NO3-', z: -1, cRef: 1000 },
  ],
  materials: { water: { epsr: 0, species: { 'Ag+': { D: 1.65e-9, mu0: 77.1e3 }, 'NO3-': { D: 1.9e-9, mu0: -111.3e3 } } } },
  regions: [{ name: 'cell', material: 'water', length: 20e-6, c0: { 'NO3-': 10 } }],
  contacts: { left: electrode, right: electrode },
  grid: { hmin: 10e-9, hmax: 0.5e-6 }, // graded: fine at the electrodes, where Ag⁺ depletes
});
const rest = dev.solve();

const z = dev.impedance({ from: rest, f: [0.01, 1e4] });
console.log(z.f.map((f, k) => `${f} Hz: ${z.Z.re[k].toExponential(3)} ${z.Z.im[k].toExponential(3)}i Ω·m²`).join('; ')); // => 3.228e-4 -2.051e-7i, 1.521e-4 -2.044e-6i
// inside, per volt: the salt's swing at the right electrode, spanning the cell at 10 mHz, a thin skin at 10 kHz
const zp = dev.impedance({ from: rest, f: [0.01, 1e4], profiles: true });
console.log(zp.points.map(({ profile: p }) => `${Math.hypot(p.c['Ag+'].re.at(-1), p.c['Ag+'].im.at(-1)).toFixed(3)} mM/V`).join(', ')); // => 97.304 mM/V, 3.452 mM/V

const run = dev.advance({ from: rest, by: 1, V: { right: 0.05 }, record: { times: [0.01, 1] } }); // one second, adaptively
console.log(run.trace.terminals.right.current.slice(1).map((I) => I.toFixed(1)).join(', ')); // => 200.7, 143.7 (A/m², at the two times; the first row, the start, left out)
```

## solve

`dev.solve({ from?, V?, I?, R?, light?, newtonOnly?, budgetMs?, numerics? })`: the steady state (or
equilibrium) at the call's drive. Its result carries `state` (status `'steady'`), `start`,
`done`, and the [readouts](#results).

| option | default | what it does |
|---|---|---|
| `from` | cold | the state to start from (or a result); left out, a cold start, but `from: undefined` is refused, so a loop never restarts cold by accident |
| `V`, `I`, `R` | the state's drive | [controls](terminals.md#terminals), by terminal name |
| `light` | the state's light | a multiple of [the definition's](definition.md#light), for every source or by name |
| `newtonOnly` | `false` | `true`: Newton from the state given, or the reason it didn't converge; no ramps (needs `from`) |
| `budgetMs` | none | wall-time budget, ms |
| `numerics` | | `{ rtol }` (each row's tolerance, 1e-11), `{ maxIterations }` (200), … |

Notes:

- **It fights for convergence, or says why.** Where Newton from the start fails, solve ramps
  the drive, the light and other things by itself until it converges or has a reason. It never
  returns an unconverged state as a solution. To *see* a path, use [`branch`](impedance.md#branch).
- **What it keeps.** If every species is fed by a contact, the steady state doesn't depend on
  the start. Otherwise conserved amounts are kept exactly, and whose they are depends on the
  start: cold, the definition's (`c0`); with `from`, the state's (a closed battery keeps the
  state of charge it holds; a floating gate keeps its charge). So after a transient, pass `from`
  to keep what the transient left. A cold start that had to choose a terminal's conserved charge
  under a held current (it starts uncharged) says so, code `cold.sealed`.
- **A terminal that only stores has no steady state** at a current (a host filling, a capacitor
  charging): `ok: false`, saying so. `advance()` it.
- **A current drive.** A terminal driven by a current has its voltage solved for with the rest.
  A current the device can't pass is a failed solve, `limit.depleted` where the ramp up to it ran out of a
  species that carries it: the reason names the species, where, about what current, and one that holds.
- **Budget spent.** The first Newton round is whole; a budget spent after it returns
  `ok: false`, `done: false`, the code `solve.budget`, and no state.
- **Converged, but not bounded.** A converged state whose distance from the root couldn't be
  bounded is returned with the warning `solve.unbounded`.
- **Steady, and out of reach.** Where only very slow flows set part of the device (a film behind a high barrier,
  fed by a reaction at 1e-18 /s), `solve()` returns the state that part ends at, with the warning `solve.slow`:
  which species, where, and how long the device would need to get there. For what it does meanwhile, `advance()`
  from `c0`, over times a hundred times shorter than that or less.
- **Steady only to what the solve resolves.** Where a reaction sits far from equilibrium (10 RT or
  more) at a rate nothing balances, too small for the solve to see (its sites all covered, its rate
  constant tiny), and nothing supplies it freely (a metal at a held current, a sealed species), the
  state is frozen, not at rest: it is returned with the warning `solve.frozen`, naming the reaction,
  its affinity and rate, and any floating terminal whose voltage is then the start's, not one a
  reaction sets. A held voltage supplies whatever such a reaction draws, and isn't warned of.

## advance

`dev.advance({ from?, by | to, until?, V?, I?, R?, light?, record?, rtol?, maxStep?, method?, step?, budgetMs?,
promise?, numerics? })`: adaptive, variable-step BDF2 from the state given (cold: the definition's
`c0`), to a time. Its result carries the state reached (status `'stepped'`), its readouts there,
`done`, and a `trace` where one was asked for.

| option | default | meaning |
|---|---|---|
| `by` or `to` | required, one of them | a duration (s), or a time on the state's clock (s) |
| `until` | none | `{ V: { right: 3 } }`, `{ current: { right: 0.1 } }`: stop when a terminal's V or current gets there, if it does before `by` or `to` ([below](#stopping-when-something-happens)) |
| `V`, `I`, `R` | the state's drive | controls; a `V` or `I` may be a [waveform](terminals.md#terminals) on the state's clock |
| `light` | the state's light | a multiple of [the definition's](definition.md#light), for every source or by name; a waveform too |
| `record` | none | `{ every: Δt }` or `{ times: [t, …] }`, with `probes` beside either: what `trace` holds. `times` records those in the call's span, after its start to its end, and skips the rest, so a frame loop passes one grid every frame. A time within the clock's rounding ($`64\varepsilon\lvert t\rvert`$, at most $`10^{-9}`$ of the call's span) of the end, on either side, is the end; of the start, row 0; of another recorded time, that time: no two rows ulps apart. A frame's `to` summed frame by frame (`by`) drifts from a grid $`k\,\Delta t`$ past that after a thousand frames or so: take `to` from the grid, or from a wall clock |
| `rtol` | 1e-3 | the accuracy promised at the time reported (below) |
| `maxStep` | none | the longest step, s |
| `method` | `'bdf2'` | or `'be'`, backward Euler |
| `step` | none | a fixed step, s |
| `budgetMs` | none | wall-time budget in ms, checked between attempts |
| `promise` | `true` | `false`: per-step control, with no error estimate (below) |
| `numerics` | | `{ initialStep }`, `{ maxAttempts }`, `{ concentrationAtol }`, … |

| `trace` field | what it holds, per recorded time |
|---|---|
| `t` | the time (s): landed on by a step (under `promise: false`, read inside a step from its interpolant) |
| `terminals[name]` | `{ V, current, passed }` arrays for every terminal: current into the device, and the charge it has passed since the call began (C/m²); with the promise on, `currentError` (signed as the current less the true one) and `currentScale` beside them |
| `light[name]` | `{ multiple }`, the light's, on a device that has one |
| `total[name]` | what each terminal passed over the whole call |
| `impulses` | a jump's charge: what a step in a held voltage moved in an instant, by terminal |
| `probes[j]` | probe j's readings |

Notes:

- **Nothing is recorded unless asked.** Without `record`, reading `r.trace` throws saying so.
  `r.diagnostics.accepted` and `.rejected` count the steps.
- **`by` is a duration, `to` a time on the state's clock.** A further dt is `{ from: r, by: dt }`.
  A `by` too small to move the clock (a fast pulse late in a long run) is refused: put the
  protocol on a clock near zero.
- **What `rtol` promises**, at the time a call returns, not per step: each terminal current
  within `rtol` of itself, each stored amount within `rtol` of itself, each potential within
  (`rtol` + atol) RT, or once it has moved more than 40 RT since the promise began, within
  `rtol`/40 of its largest excursion. Each is held within 3× of that: a current or a floating
  voltage over it by the call's own steps makes the call refuse (`ok: false`, with the terminal and the
  ratio), and a state over it is returned with the warning `advance.state-error`. Within it nothing is said: a current
  dying away over many calls can read 0.2 to 0.3% low at the default. Along a chain of calls
  the errors add up: a reading that is over by what the calls before left is returned too, its error's
  size in the warning `advance.accuracy` (up to a tenth of a current, or kT/q of a voltage; past that it refuses). So is a current that has
  fallen to little, its error small beside (3 × `rtol` of) the largest the run has reported there (`largest`). The promise begins at a
  solve's state or a cold start, and is carried through a chain of calls. A trace amount that
  stands in for zero can make it expensive: `numerics: { concentrationAtol }` (mol/m³) floors it.
  ([Internals](internals.md#transients) has what the estimate measures, and what was
  measured of it.)
- **`promise: false`** is per-step control at `rtol`, with no error estimate and no claim beyond
  each step's own: fewer steps, for a page's animation. A record time inside a step is read from
  the step's interpolant rather than landed on, its probes too: they read the step's interpolated
  state (its unknowns on BDF2's quadratic through the last three states, a BE step's line; the drive
  at the time; a face tie's flux, a rate as the current is, on the line between the step before's and
  the step's own).
- **A waveform a frame** (from the last value to a slider's, say) costs what the same drive costs as one
  call, under `promise: false`: each frame goes on at the steps the last one had. A new constant each frame is
  a jump, which takes its own small steps (tens of them, hundreds where a double layer charges), so for a
  dragged slider a short `ramp` to the new value is the cheaper way.
- **`budgetMs`, for a frame.** A finite budget is checked between attempts, including rejected
  steps. The first attempt runs whole, even at `budgetMs: 0`. When the budget is spent, the call
  returns `ok: true, done: false`, the state and trace to there, and warning `advance.budget`. Ten frames in a
  row stopped so, each asking for a new end, at under half the speed asked, add `advance.behind`.
  If no step passed, the clock stays put and the next trial travels with the state. Resume with
  the same call, its drive named again (`advance({ from: r, to, V: { right: wave }, budgetMs })`): a
  waveform the next call doesn't name is held at its value where the frame stopped, as after any
  waveform, and said (warning `advance.waveform-dropped`, once, naming the terminal and the value). A wave that has ended needs no
  more naming: a call that ends on a jump ends just before it, and the next call makes it, so a lamp pulsed to `to` is off after. A frame can stop among
  steps too short to change `r.time`, late on a page's clock: the state keeps the run's own time beside it, and the chain is still the
  one call. The solves a call
  takes after its steps (`advance.runaway`'s limiting current, a divergence's diagnosis in a
  refusal) take what's left of the budget and stop with it; a finding cut short is said unread
  (`advance.runaway` without its limit, `limitUnread: 'budget'`), never guessed.
- **A trace's row 0 is the call's start**, always: t0,
  the state just after a jump there (V the new drive's, `passed[0]` the jump's impulse whole), its
  current that state's reading, with no resolution (no step yet) and not judged against the promise
  (its error is the state's, carried in). Under `promise: false` a call that continues a stepped state
  with no jump at t0 takes that current from the state, the last row of the call that returned it, so a
  frame loop pays nothing for a row it drops (a kink in the drive at the joint then shows from the next
  row on); a start from a solve, a cold start or a jump at t0 still reads it. The times asked follow
  it. So a chain of calls that each end at their `to` repeats each joint's time: one call's last row
  and the next call's row 0, the same state unless the joint jumps, where the two rows draw the jump.
  A call a budget stopped ends between its rows (no row at its stop), so there the next call's row 0
  is the joint's only row, and the charge passed in the cut call's tail is in its `total`, not in its
  last `passed`. Joining traces into one
  curve, drop each later call's row 0 (or keep it where the joint jumps, a vertical step).
- **A row at a jump inside the call is its left side,** so the line to the next row is a ramp as long as the spacing. To draw it
  upright, ask for a time a hair after the jump too: `record: { times: [0.005, 0.005 + 1e-9, 0.009] }`. Within the clock's rounding
  of the jump ($`64\varepsilon\lvert t\rvert`$, 1.4e-11 s at 1000 s, or a millionth of the call's span where that's shorter, but a tick of the
  clock at least) a time is its left side still.
- **A trace's charge is `passed`, not a sum of its currents.** Each `passed` is a running total
  of what the terminal has passed into the device since the call began, integrated as the steps
  integrate a stored charge, the steps short enough for that too (a resistor's under a ramp, to about 0.1%); the difference between two times is what passed between them. A
  point's `current` is the rate at that time, not a step's mean. A jump's charge is in `passed`
  from row 0 on (`passed[0]` holds it whole) and itemised in `impulses`: don't add the two. Across a
  chain of calls, `total[name]` is what each call passed over its whole span, to wherever a budget
  stopped it, so their sum is the charge passed over the chain. (A terminal's *stored* charge is `r.terminals[name].charge`.)
- **`record.probes`** read inside the device at each recorded time, as `trace.probes[j]`:
  `{ x, species, quantity }` a species' concentration (`'c'`, mol/m³, the default), $`\bar\mu`$ (`'mu'`) or
  species voltage (`'V'`) at x, linearly between the nodes around it (on a face, `region` names
  the side; without it the one on the left is read, or beside a metal, which has no φ, the other, and the warning `record.face` says so where the
  two differ); `{ x, quantity: 'phi' }` the potential there; `{ interface: 'A|B', flux: 'K+' }` a
  species' flux through a face (mol/(m²·s), toward +x); `{ interface: 'A|B', gate: 'm' }` a
  gate's fraction open.
- **Where two different waters meet, a cold start at `I: 0` begins with their voltage already there,** the few charges it takes moved in no
  time. To watch it appear, hold it at nothing first for a time far under the device's own, `s = dev.advance({ by: 1e-15, V: { right: 0 } })`, and
  go on at `I: { right: 0 }`: salt at 10 mM against 500, 0.1 µm of water each, takes some ten nanoseconds (in water with its ε: with `epsr: 0` it's there at once). (A membrane's `capacitance` starts uncharged, and charges by itself.)
- **A switch of a drive's kind** (a held voltage to a current) restarts the step history: the
  next step is backward Euler. That is the call's own doing, and the promise holds across it, so
  nothing is said (the warning `carry.restart` is for a carry onto a new device).

### Stopping when something happens

`until` ends a run at the moment a terminal's voltage, or its current into the device, gets to a level:
a discharge to a cutoff, a hold until its current has died away. `by` (or `to`) is then the longest to
wait. `r.stopped` says what happened, `{ V: 'right', at: 3, time }` (or `{ current: 'right', … }`), and is
`null` where nothing did by then; `r.done` is true either way, and false only where a budget ran out first.

Here the plate of a capacitor is charged at a constant current to 0.5 V and then held there until its
current is down to a tenth, as a battery is:

```js
import { compile, EPS0 } from 'driftlet';
import { ohmic, metal } from 'driftlet/kit';

const d = 10e-9, I = 1, R = 0.1; // an oxide, m; A/m²; its leads, Ω·m²
const dev = compile({
  T: 298.15,
  library: [metal('Pt')],
  materials: { oxide: { epsr: 3.9, species: {} } },
  regions: [{ name: 'plate', material: 'Pt', length: 10e-9 }, { name: 'oxide', material: 'oxide', length: d }],
  interfaces: { 'plate|oxide': { capacitance: { C: 10, zeroCharge: 0 } } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } },
  grid: { hmin: 2e-9, hmax: 2e-9 },
});
const C = 1 / (d / (3.9 * EPS0) + 1 / 10);
const full = dev.advance({ from: dev.solve(), by: 1, I: { right: I }, until: { V: { right: 0.5 } } });
console.log(`${full.terminals.right.V.toFixed(4)} V at ${(full.stopped.time * 1e3).toFixed(3)} ms; C·V/I is ${((C * 0.5 * 1e3) / I).toFixed(3)}`); // => 0.5000 V at 1.726 ms; C·V/I is 1.726
const held = dev.advance({ from: full, by: 1, V: { right: 0.6 }, R: { right: R }, until: { current: { right: 0.1 } } });
console.log(`then ${((held.time - full.time) * 1e3).toFixed(3)} ms to a tenth; RC·ln 10 is ${(R * C * Math.log(10) * 1e3).toFixed(3)}`); // => 0.795 ms, 0.795
```

- **A number is reached from the side the reading starts on,** whichever that is. A jump of the drive that
  takes V past it has reached it: where a current's own IR drop is past the cutoff, the run ends at its
  start, its state just after the jump and `r.terminals.right.V` past the level. A current is read
  from just after the jump, so a step from rest runs through its peak and down to the level (behind an `R` it is known at
  that instant; at a held voltage the jump passes an impulse, and it is read from the end of the first step).
- **`{ below: 3 }` or `{ above: 4.2 }`, in the number's place, is a limit:** met at once where the run starts
  past it. Use one for a battery's cutoffs: a cell already below 3 V never gets to 3 by discharging. Starting on
  the level (where a call before stopped), a limit is met if the reading goes on past it, and a number isn't
  met again until the reading has left and come back, so turning the current round there runs on.
- **Several conditions** stop at the first to happen: `until: { V: { right: { below: 3 }, gate: 1 } }`.
- **How good the moment is.** The step that reaches the level is taken over to end there, so the state is
  one the run passes through, and going on from it is the run that never stopped. V is the level to about a
  hundredth of what `rtol` promises, and so is a current, unless it jumps past the level (a capacitor's where a ramp turns: the run ends just after). The time is as good as the steps that led there:
  `stopped.timeError` (s, with the promise on) estimates how far off it is. It's small where the reading is
  steep, under a millisecond at the foot of a battery's discharge, and large where the reading crawls, since
  25 µV of V (`rtol`'s share) is then a long time: a level on a plateau says little of when.
- A level passed and come back from within one step is found. One passed by less than `rtol`'s scale may
  not be, and one only approached (a relaxation's end value) isn't reached: ask for 99% of it.
- **Near a limit of the device,** a lattice filling or a salt running out, V dives in the last milliseconds
  and the run without `until` refuses. With it, the run stops at the cutoff, whatever lies past.
- In a frame loop, pass the same `until` each frame, or each call to a time of your own: the state carries what was watched, and
  from which side, so however the run is cut it stops where one call does, also through a clone, a Worker or a `carry`. The frame
  it happens in finds it, over its `budgetMs` by a few steps if need be. A `record` ends with a row at the moment. With a fixed `step`, only the last step is cut.

## regrid, edit and carry

A device never changes. A new grid, or new hardware, is a new device, and a state moves to it by
`carry`:

```js
import { compile, units } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';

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
const on = dev.solve({ V: { right: 0.5 } });
const fine = dev.regrid({ hmin: units.nm(2.5), hmax: units.nm(50) }); // same physics, a new grid
const longer = dev.edit({ 'regions/n/length': units.um(2) }); // new hardware: '/'-paths by name
const a = fine.solve({ from: fine.carry(on) }), b = longer.solve({ from: longer.carry(on) }); // each keeps on's drive
console.log([on, a, b].map((r) => r.terminals.right.current.toFixed(1)).join(', ')); // => 2616.6, 2616.1, 2300.8
```

- **`dev.regrid(grid)`**: the same device on another grid. The top-level options replace the
  definition's grid and every region's own; `regions: { name: options }` replaces those regions'.
- **`dev.edit(patch)`**: a hardware change. Each key is a `/`-path by name (`'regions/n/length'`,
  `'contacts/right'`, `'contacts/right/bath/c/Fe3+'`, `'interfaces/A|B/capacitance/C'`, `'light/sun/flux'`,
  `'materials/Si/species/e-/D'`), or, in a list whose entries have no names, by place
  (`'bulkReactions/0/srh/Si/tauN'`), each value replacing what is there whole (`undefined` drops
  it; `bulkReactions: […]` replaces the list). What isn't hardware is refused, naming its verb: a drive is a control of the call, a grid
  is `regrid`. A length moves its region's end and every region after it, and leaves what is written in the device's x: a port's `window`, a light's
  `from` and `to`, a profile, a `geometry`'s table. Give those in the same edit; one left at a place its region has moved from is named on every
  result (`definition.left-behind`) until an edit gives it, with its old numbers where it is meant to stay. A new `c0` (`'regions/film/c0'`) is read where a run starts cold; a carried state keeps the concentrations it had and says so
  (`carry.c0`), and is refused where nothing feeds the species, whose old amount every solve from it would keep: solve without `from`.
- **`newDev.carry(state)`**: the state (or a result's) of a device of `newDev`'s lineage, mapped
  onto it: the `compile()` it came from and every regrid and edit of that, at any depth and either
  way (the device it was made from, one made from it, a sibling: a sweep of edits of one device
  carries each state onto the next, and a fine grid's state carries back to the coarse one). A
  device of another `compile()` is refused, though its names match. A state a device returned keeps
  that device's model, so it carries as long as you hold it; no device holds the ones it came from,
  so a chain `dev = dev.edit(…)` keeps one model. A spread copy (`{ ...r.state, uLo }`) shares the
  state's arrays and carries as it does; a clone or a posted copy keeps no device, and carries only
  onto its own. It returns a result whose `state` has status `'carried'`: a start, to solve or
  advance from, not yet a solution (its readouts show the mapped state, and for a transient's its warnings say what the model
  can't describe there, since a page paints it before the next frame). What's carried is
  physical, each value by what it means: a region by its name, a species by its name, a face by
  the regions on its two sides, a gate or a surface species by its name, a terminal by its name;
  every amount stays where it is, box by box, whatever the edit and however the device is driven: no ion has had time to
  move, so φ, the levels and a driven terminal's voltage are what jump. A longer region holds more of the same material,
  its sealed ions, traps and fixed charge at the concentrations they had (a cell's sealed totals are then those a cold start of the
  longer cell would have, however often a slider goes out and back). A partition coefficient (a `mu0`, a `cRef`) edited in one region moves nothing through its face until
  you advance. Onto a grid of other cells the state is interpolated, each region's totals kept. (A species
  that doesn't move, a trap or a fixed ion, is averaged over the new cells, so a length slider that changes their
  number back and forth flattens a sharp peak a little each time: carry each move from the state you started with, not from
  the last.) At a held current or behind a resistance, the ions, those at the contact and the charge it stores are kept as
  one total; one the new device can't hold refuses the carry, with both numbers. (A conserved total that
  moved in any other way is named in a warning, `carry.amount`: `live()` then solves a steady state afresh.) Across a change of `T` the composition is kept at every node
  and the potentials in volts (a held terminal's V, φ within a region but for a strictly neutral one, where the currents set it), a Donnan face's jump
  scaling with T as Donnan's does at a fixed composition; a Maxwell–Stefan mixture is refused
  there, as planned. What has no match starts cold, said in the warning
  `carry.restart` (`r.restarted`); a held voltage's stored charge that the carry moved is said in
  `carry.charge`. An edit takes no time, so it brings no ion in: a bath edited to another composition holds it at once, and the film beside it holds what it
  held until `advance` shows the rest diffusing in; a membrane whose capacitance is edited at open circuit keeps its charge. (Beside a contact held at a voltage, the ions it feeds
  do screen at once, within their layers: a gate's half removed over a salt solution is answered by the bath's ions at the carry, where the cell would take a microsecond. To see that
  transient, make the change as a drive and advance from the state before it: the gate as two ports, the half to remove stepped to its zero-charge voltage.)
  Electrons and holes that a contact feeds are there at once: what would bring them, the dielectric time, is shorter than any frame a page shows. `carry.charge` names what each species was supplied. The state keeps its drive and its clock: each terminal its kind and value (held at
  a voltage, at a current, or at a source behind R), so a solve from it that names nothing solves
  the new device at the state's own drive, as `solve({ from })` does on its own device.
  ([Internals](internals.md#carry-regrid-and-edit) has the rules.)

A change of temperature is `dev.edit({ T: 350 })`: the library's data move with it, and nothing you typed does (a `D`, a `k0`, an
`ocv`), without a warning: write their new values in the same edit. A material holding a μ° of your own, a
trap's say, comes remade in the same edit, `'materials/Si'` beside `T` ([data](data.md#at-other-temperatures)).
A nerve's gates go in that edit too, `dev.edit({ T, 'interfaces/out|in/gates': hodgkinHuxley({ T }).gates })`; left behind, they are said
on every result (`units.gates`).

## Results

A solve's, an advance's and a carry's result read the state they hold. Each readout is made when
first read, as plain arrays and objects. Per node: indexed as `dev.x`; a face's two sides are two
nodes at one x.

Show the kit's [`statusLine(r)`](pages.md#the-status-line) beside every result. A warning can describe a
limit of the model at that state or a likely input slip, such as a diffusivity over 1 m²/s
(`units.D`, with its path in the merged definition).

| Field | Contents |
|---|---|
| `kind`, `ok`, `reason`, `code`, `fix`, `detail`, `warnings`, `diagnostics` | the verb, the test, why not (for the page, its kind, what its author can change, and the solver's own account), the caveats, the solver's own numbers (`diagnostics.iterations`; `.accepted`, `.rejected`) |
| `species` | the device's species, `[{ name, z }]` in the definition's order (every result, plain data: a page typesets a name and reads its charge from it) |
| `state`, `start`, `done`, `time` | the state (`status`, `time`, `controls`), `'cold'` or `'from'`, whether a budget stopped it, the state's clock (s) |
| `x`, `region` | node positions (m) and each node's region index |
| `phi` | bookkeeping $`\phi`$, V (`NaN` where undefined: a conductor, a material of neutral species) |
| `c[name]`, `mu[name]`, `muStd[name]` | concentration (mol/m³), $`\bar\mu`$ and the standard level $`\mu^\circ + zF\phi`$ (J/mol); `NaN` where the species is absent |
| `V[name]`, `Vstd[name]` | species voltage $`\bar\mu/(zF)`$ and standard level as a voltage (charged species) |
| `flux[name]` | flux toward +x across each segment, between nodes `g` and `g + 1` (a face's across its pair of nodes), mol/(m²·s) |
| `terminals[name]` | `{ V, current, charge, supply, links }`: voltage, current into the device (A/m²), the charge the contact's own plate stores (C/m²; 0 for an electrode behind a metal region, whose charge is at its face, `electrodes['A\|B'].charge`), each species it supplies (mol/(m²·s), into the device), and a contact's link types. A stepped state adds its current's parts and their estimated error (`conduction`, `displacement`, `currentError`, signed as the current less the true one) |
| `interfaces['A\|B']` | `{ flux, displacement, links, rates, made, oneWay, gates, planes, adsorbates, diffuse, sheetCharge, theta, bare, V, dipole }`: each linked species' flux left to right, the displacement through it (C/m², `null` where none passes), how each species crosses, each reaction's rate (`{ equation, rate, total }`), what the reactions make on each side (`made.left`, `.right`, `.surface`; negative for what they take), a permeability's one-way fluxes, and what the face has of the rest. `V` (a membrane's) and `dipole` throw saying why where the face has none |
| `ports[name]` | what a port does along its window ([its fields](terminals.md#what-a-result-reports)) |
| `bulkReactions[k]` | `{ path, equation, rate, total, regions }`: the net forward rate at every node (mol/(m³·s)), and its total through the cross-section |
| `light[name]` | `{ rate, total, multiple, absorbed, transmitted }`: what each light source generates, its events per node (mol/(m³·s); `NaN` outside its materials) and their total through the cross-section, as `bulkReactions` read, at the call's multiple of the definition's light; a beam's photons by the region that took them, and those that pass its far end (`to`, or the device's) |
| `amounts` | what the device conserves at its drive, each `{ label, amount, closed }`: the label in the definition's words (Ag \| AgNO₃ \| Ag's `"NO3- in region 'cell'"`; a trap's per-node states summed by region, on a 1 µm bar `"X0 + X- in region 'n' (each node's own, summed)"`; a terminal's charge as `"Q/F on port 'plate'"`, its charge over F, so mol/m² beside the rest, where `r.terminals.plate.charge` is Q in C/m²), the amount (mol/m²), and `closed`, false where a held current moves it (a plate charging). It follows the drive, not the verb: `[]` where the drive conserves nothing (every species' stretch open to a terminal held at a voltage: an insertion host at a held cell voltage), for a solve and an advance alike; hold a terminal at a current and what it exchanges is kept. Compare one result's with another's, or let `check(r)` do it |
| `electrodes['A\|B']` | each conductor's face, by its name: the metal's `charge` (C/m²), its edge cell against the Debye length, and what its reactions `draw` across an analytic layer (each entry a reaction, by its index on the face and its `equation`, and a `species`) |
| `electrolytes[k]` | each region of one cation and one anion: per node, the salt's `c`, `t0plus`, `conductivity` (S/m) and `thermodynamicFactor` |
| `gridLayers`, `resolution`, `layers`, `neutralBulk`, `mixtures` | indicators: each charged layer's cell against its Debye length and estimated error; each analytic layer's reach; a neutral bulk's onset frequency; a Maxwell–Stefan region's velocity |
| `trace`, `impulses` | an advance's, with `record` ([above](#advance)) |

Signs, everywhere: what belongs to a terminal is **into the device**; what belongs to a place in
x is **toward +x**. With a [cross-section](definition.md#geometry), per-area totals become totals through it.

A result knows its device, so the kit's helpers take it alone: `check(r)` (is this answer right?
its ledgers, the second law's book, the grid halved), `traces(r)` and `bandDiagram(r)` (level
diagrams), `level(r, half)`, `polarization(r, …)`. A copy of a result (spread, cloned, posted
from a Worker) keeps its readouts as values but is no longer a result: pass `from: copy.state`,
and give the helpers the definition (`traces(copy, { definition: dev.definition })`).
