# Differential oracle

Compare the same driftlet 1.x inputs and public call sequences across two checkouts.
Differences and refusals are evidence for review. They leave the exit status at zero.
An incomplete run, unreadable report, or broken adapter is a tool error.

## Run

Run these commands from the repo root with Node ≥ 22 and a Linux systemd user session.

```sh
oracle() {
  systemd-run --user --scope -q -p MemoryMax=4G -p MemorySwapMax=0 \
    chrt -i 0 ionice -c3 node tools/oracle/oracle.js "$@"
}
scratch="$HOME/.cache/driftlet-claude/2.0/oracle"
v1="$scratch/v1.26.0"   # a 1.x checkout: git worktree add "$v1" v1.26.0
oracle record "$scratch/corpus" --root "$v1"
oracle replay "$scratch/corpus" "$scratch/a" --root "$v1"
oracle replay "$scratch/corpus" "$scratch/b" --root "$PWD"
oracle compare "$scratch/a" "$scratch/b"
oracle selfcheck "$scratch/b"
```

Use empty output folders for recording and replay. The comparison and invariant checks
write `compare.{md,json}` and `selfcheck.{md,json}` in the second replay's directory
and the inspected directory, respectively. Each command reports its wall time.
Recording runs one test or benchmark process at a time. Replay runs up to two worker
processes. Each process scope has a 4 GB memory cap and no swap.

The recorder runs each `test/*.test.js` file of the `--root` checkout, then stress and
combos with `--n 8`: a 1.x checkout's, since this one's test/ and bench/ are 2.0's (the
cutover). Replay reads a checkout's `oracle-adapter.js` (this one's, for 2.0) or, where
there is none, the default adapter on its `src/index.js` (1.x). This tree's adapter goes through
2.0's public API alone (`compile` from `driftlet`): it translates each 1.x definition into the 2.0
definition a page could have written for the same device, runs 1.x's calls as 2.0's verbs (set as a
control, `regrid` or `edit` with `carry`), and leaves to 2.0 the refusal of what 2.0 doesn't build.
The head of [oracle-adapter.js](../../oracle-adapter.js) lists each translation.
Its preload uses fingerprint's 0.1 ms clock and instruments `src/index.js` in memory.
Each device attempt gets an origin and a JSON file, even if construction is refused
or there are no later calls. Public methods are detected on the prototype. The 1.x
methods are `solve`, `step`, `advance`, `impedance`, `stability`, `branch` and
`solution`, plus `set` (including regridding). Each top-level invocation is captured
before execution, including calls that later throw. The manifest lists definitions
skipped by origin, arguments it could not serialize and fixed-clock test or benchmark failures.
Test and benchmark logs are kept under `record-logs/`.

Inputs are cloned as JSON, with path annotations for undefined and nonfinite values,
sparse arrays, typed arrays and the kit's whole-contact mark. Functions and other
unsupported objects cause a capture skip. Later calls still replay after a skipped
call, so their state may differ from the recorded experiment. A `solverAccess` flag
marks scenarios where a caller touched the solver outside a public call. Reads
and direct edits to internals can share that flag, and replay only reconstructs
public state transitions. Hydrated clones, callbacks and private solver changes
therefore need interpretation against the original test. Time-budgeted calls replay
under the fixed clock starting afresh per scenario. The recorder targets the 1.x
constructor and benchmark loop layouts.

## Adapter

A checkout can export `create(definition)` and `call(device, kind, args)` from
`oracle-adapter.js` at its root. Both may be async. See [adapter-v1.js](adapter-v1.js)
for the default, which imports the target's `src/index.js`. The arguments are hydrated
1.x inputs, including the original `set` patch semantics. Construction can throw a
refusal with a message. Calls return `{ status: 'ok', data?, warnings?, context?, checks? }`
or `{ status: 'refused', message, data?, warnings? }`. A thrown exception from the
adapter's `call` itself is a tool error. Preserve the device across calls.

Use the default adapter's data shape and SI units. `data.state` holds node `x`,
`region`, `mu` (J/mol, species to arrays), `phi` (V), `terminals` (name to
`{ V, current }`, current into the device), time, terminal voltage, and conservation
amounts per stretch. The analysis calls return `{ f, Z: { re, im }, impedanceError }`,
`{ verdict, reason, modes }`, or `{ terminal, driveKind, end, points, events }`
as appropriate. Return arrays or typed arrays. Nonfinite numbers appear as
`"NaN"`, `"Infinity"` and `"-Infinity"` in the result JSON. An edit returning
the device itself records success and no numeric result. Branch solutions are
included when requested by the original call. Transient readouts use the state at
the end of the call. An advance that stopped cleanly
with `done: false` keeps its partial state. A branch that partially traced keeps
its points and end reason. Explicit refusals and nonconverged solves are classified
by status and their messages are retained.

`context` supplies `temperature` (K) and `currentArea` (1 for planar results,
representative terminal area in m² for total currents). `checks` can supply
`grossCurrent` (sum of absolute species current contributions in terminal units),
`terminalGross` (the same per terminal name), `naturalCurrent` (what the charged
species could carry: the largest |z|F·A·D·c_max/L over species and regions outside
metals), `chargeScale` (C/m², or C: the
stored charges a net charge or a transient current is a difference of, in magnitude:
each box's |z|F·c·vol, each segment's ε·A·(|φ_L| + |φ_R|)/h, each face's displacement,
sheet and diffuse charges, each plate's and port's charge), `amountScale` (per
conservation stretch, in the order of `conservation`: Σ|c|·vol over its nodes and its
diffuse layers' excess, its gross amount), `transient` (an accepted transient), `dt`
(the length of its last accepted step, s), and `equilibrium` (true for all species,
or an array of `{ species, from, to }` node ranges where levels should be flat).
`amounts` (2.0's own book of what the device conserves at its drive, each `{ label, amount, closed,
reference }`, the reference the transient call's start) takes the place of `conservation` for the
self-check's closed amounts where an adapter's version reads no per-stretch ledger.
These are scales, not results: compare reads them for tolerances and never compares them.

A result can also say what doesn't compare. `unread` lists data paths its version doesn't read
out (`'state.charge'`, `'points.state.conservation'`, array indices left out), and compare leaves
them out on both sides. `dropped: true` on a refusal says the 1.x call has no counterpart in its
version by design (a cold-start readout where no unsolved state exists); compare files the call
as `dropped`, and a replay carries on after it. Free text, a stability's or branch's `reason`
and a branch's `end`, isn't compared. Warnings are compared apart from the numbers, as cautions:
each call both versions answered is `both warned`, `only A warned` or `only B warned` (by
count, since each version words its own), and a caution doesn't decide the call's category.
Use a common gauge, node layout and ordering across adapters. Changes in node
count or branch point count are reported as differences; warnings, as cautions (above).

## Tolerances and invariants

Every tolerance is a resolution in the quantity's own scale, so that a quantity which
nets to ~0 (a neutral device's charge, a current at rest, a floating metal's excess
electrons) is compared at what its parts resolve, not at 1e-8 of its round-off. For a
scalar, let `s = max(|A|, |B|)`, with `RT` and `VT = RT/F` at the reported temperature;
a scale from `checks` is the larger of A's and B's. The top ten rank one worst scalar
per call by absolute difference divided by its tolerance. Remaining slots can show
structural or diagnostic changes. The reasons for each are at the head of
[compare.js](compare.js).

| Quantity | Absolute difference allowed |
| --- | --- |
| μ̄ | `1e-8 RT + 1e-9 s` |
| φ, terminal voltages, voltage drives | `1e-8 VT + 1e-9 s` |
| Terminal currents and current drives | `1e-7 max(s, terminalGross) + 1e-14 naturalCurrent`, and on a time step `+ 1e-13 chargeScale/dt` (without `naturalCurrent`, `1e-9 currentArea` in its place) |
| The device's net charge, `state.charge` | `1e-8 max(s, chargeScale)` |
| Each component of Z | `1e-7` times the larger complex magnitude at that frequency, floored at `1e-30` |
| A mode's `re`, `im` | `1e-8` times the larger of the two modes' magnitudes |
| Error estimates (impedanceError, a mode's `error`) | `½ s` (a factor of 2), or both under `1e-7` (relative) or `1e-8 \|λ\|` |
| Amounts and intake | `1e-8` times the larger stretch amount, reference, value or `amountScale`, floored at `1e-30` |
| Relative conservation drift | `1e-8` |
| Other scalars | `1e-8 max(s, 1e-30)` |
| Discrete indices and text | Exact |

`selfcheck` tests Kirchhoff at steady and accepted transient states, to
`1e-6 max(Σ|I|, grossCurrent) + 1e-14 naturalCurrent`, and on a time step
`+ 1e-13 chargeScale/dt` (without `naturalCurrent`, `1e-9 currentArea` in its place).
Each term is something the solve can't resolve below. A converged Newton update leaves
scaled residuals under 1e-6, so a steady balance holds to about 1e-6 of the species
flows it balances (a fast Fe²⁺/Fe couple at its mixed potential: production and
outflow 2e-6 apart, the terminals' miss 3e-8 of `grossCurrent`). A current at rest
is round-off in what could flow (4e-16 of `naturalCurrent`, at worst, on the 1.26
corpus). A transient's currents are differences of stored charges over the step, so
on a 1 ps step their round-off is ~ε_mach × chargeScale / 1 ps, whatever flows: on
the 1.26 corpus the worst miss beyond the other terms was 1.1e-14 chargeScale/dt,
and the one real break 5e-3 to 2e-2 of it. A device that stores far more charge than
passes in a step (an axon's bulk ions over a microsecond) is checked only that
coarsely. It checks that each
closed, nonreactive stretch keeps its reference amount within `1e-6` of its largest of
amount, reference and `amountScale` during transients. It checks μ̄ flatness to
`1e-6 RT` where the adapter can establish equilibrium, and checks terminal voltage
against right minus left to `1e-10 VT`. The default adapter checks equilibrium on
mobile stretches in reaction-free, advection-free, port-free devices under equal static
voltages and compatible reservoirs. The report gives check counts and ranks violations
by their error relative to the limit.
