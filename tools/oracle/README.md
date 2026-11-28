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
oracle record "$scratch/corpus" --root "$PWD"
oracle replay "$scratch/corpus" "$scratch/a" --root "$PWD"
oracle replay "$scratch/corpus" "$scratch/b" --root /path/to/second/checkout
oracle compare "$scratch/a" "$scratch/b"
oracle selfcheck "$scratch/b"
```

Use empty output folders for recording and replay. The comparison and invariant checks
write `compare.{md,json}` and `selfcheck.{md,json}` in the second replay's directory
and the inspected directory, respectively. Each command reports its wall time.
Recording runs one test or benchmark process at a time. Replay runs up to two worker
processes. Each process scope has a 4 GB memory cap and no swap.

The recorder runs each `test/*.test.js` file, then stress and combos with `--n 8`.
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
`transient` (an accepted transient), and `equilibrium` (true for all species,
or an array of `{ species, from, to }` node ranges where levels should be flat).
Use a common gauge, node layout and ordering across adapters. Changes in node
count, branch point count or warning text are reported as differences.

## Tolerances and invariants

For a scalar, let `s = max(|A|, |B|)`, with `RT` and `VT = RT/F` at the
reported temperature. The top ten rank one worst scalar per call by absolute
difference divided by its tolerance. Remaining slots can show structural or
diagnostic changes.

| Quantity | Absolute difference allowed |
| --- | --- |
| μ̄ | `1e-8 RT + 1e-9 s` |
| φ, terminal voltages, voltage drives | `1e-8 VT + 1e-9 s` |
| Terminal currents and current drives | `1e-9 currentArea + 1e-7 s` |
| Each component of Z | `1e-7` times the larger complex magnitude at that frequency, floored at `1e-30` |
| Amounts and intake | `1e-8` times the larger stretch amount, reference or value magnitude, floored at `1e-30` |
| Relative conservation drift | `1e-8` |
| Impedance and eigenvalue error estimates | `1e-6 max(s, 1e-15)` |
| Other scalars, including eigenvalues | `1e-8 max(s, 1e-30)` |
| Discrete indices and text | Exact |

`selfcheck` tests Kirchhoff at steady and accepted transient states, using
`1e-6 Σ|I| + 1e-12 grossCurrent + 1e-9 currentArea`. It checks that each
closed, nonreactive stretch keeps its reference amount within `1e-6` relative
during transients. It checks μ̄ flatness to `1e-6 RT` where the adapter can
establish equilibrium, and checks terminal voltage against right minus left
to `1e-10 VT`. The default adapter checks equilibrium on mobile stretches
in reaction-free, advection-free, port-free devices under equal static voltages
and compatible reservoirs. The report gives check counts and ranks violations
by their error relative to the limit.
