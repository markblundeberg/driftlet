# Putting a device on a page

Sliders that solve (`live`), a device in a Web Worker, charts and level diagrams as SVG, and particles:
helpers of [the kit](kit.md), `driftlet/plot` and `driftlet/worker`. Its neighbours: [the calls](running.md)
they wrap, and [reading level diagrams](visualization.md), what the lines mean.

## Live demos

`live(def, opts)` wraps a device for sliders. Call `set(controls)` as often as a control moves,
and draw what comes back:

```js nocheck
const dev = live(def, { worker: true, onresult(r, info) {
  status.textContent = statusLine(info);
  if (!info.failed) figure.innerHTML = bandDiagram(r, { energy: true, width: Math.min(640, figure.clientWidth || 640) });
} });
slider.oninput = () => dev.set({ V: { right: +slider.value } });
```

(`energy: true` is the band diagram of a semiconductor; leave it out where ions share the picture.)

- **`set(controls)`** is a drive, `{ V, I, R }` by terminal and `light`, as a verb's controls, merged into the
  drive the device holds: what the last `set()`s named, or the last `advance()` since (a waveform at its value where the frame
  stopped). It's a warm solve from the last good state, with no recompile; if that
  fails, a cold solve at the whole drive. Naming `I` at a terminal held at `V` switches it, and
  naming `V` switches it back: `set({ I: { right: 0 } })` disconnects the right one, a gate or a
  charged plate then keeping its charge through every `edit()` while its voltage moves, and
  `set({ V: { right: 1 } })` connects it again. A cold solve (`info.start`), as an edit of a
  region's `c0` starts, knows no earlier charge: it takes none, and its warning `cold.sealed` says so
  (or, where what is gone is a battery's lithium, `live.afresh`).
- **`edit(patch)`** is a hardware change, as `dev.edit(patch)` takes it ('/'-paths by name,
  `{ 'regions/n/length': 2e-6 }`): the edited device, the last good state carried to it and solved
  at the drive (afresh, where the carry says it couldn't keep an amount, or no state can be carried, as to a new port;
  if that loses what a run had brought in, the warning `live.afresh` says so). Between transient frames (the last result an `advance()` frame's, not steady) with no
  `set()` alongside, the carried state itself, its clock kept, so the next frame continues the
  transient on the edited device (a battery mid-discharge keeps its lithium). If that state can't be
  carried, the last frame and its device stay, with `info.failed` and the reason: a cold solve there would
  restart the clock and drop what the current has brought in.
- **`define(def)`** is a new definition, compiled and solved cold at its own drive.
- **`advance(opts)`** is one frame of a transient from the last result, with the live device's
  `budgetMs` and `promise` unless `opts` gives its own. Where the budget stopped it the result has
  `done: false`, and the next frame continues from there. Frame after frame stopped so, past ten, at under half the speed asked, brings the warning
  `advance.behind` (in `statusLine(info)`): a page asking for more than the computer can run, or one just past a jump, which soon catches up.
- **`solve(opts)`** and `impedance(opts)` are the device's own, on the side: a curve beside the picture,
  `dev.solve({ from: r, V: { right: v } })` in `onresult`. The live result stays (with `worker: true` each is a promise).
- The others each return a promise of `{ result, info }`. `result` is always the last good one (`null`
  before any), so a failure leaves the page showing what it showed. `info` is
  `{ ms, failed, start, worker, reason?, fix?, error?, warnings? }`: how long it took, where it started
  (`'from'` warm, `'carried'`, `'cold'`, `'stepped'`), the reason whenever it failed, and
  `error` too for a wrong change, which is refused alone, or a closed device. `ready` is the first solve's promise, and
  `onresult(result, info)` is called after every step: with each new result, and on a failure with
  the last good one and `info.failed` and `info.reason` (with the call's `code`, `fix` and `detail`), so a page that listens only there sees a
  failure (one that ignores `info.failed` redraws what it had; `result` is `null` before any).
  A change refused among others taken with it has such a call of its own, after their answer.
  Where a change was refused, by a solve (a V past what the device can pass) or an edit or a `define()` by its definition
  (water at 80 °C), the next slider's answer, and a run's next frame, are still the old device's, and say so (warning
  `live.left-out`) until that change is made again or its slider is put back with a call.
- Changes run one at a time. Queued `set()` and `edit()` calls run together, with edits in order
  and controls merged. For consecutive queued `define()` calls, only the latest definition is
  compiled and solved, and all those callers receive that answer. The initial solve, drive and
  hardware changes, and transient frames keep their places in the queue. On the page's own
  thread, each solve runs in its own task, so the page paints and takes input in between.
- **`worker: true`** runs the device in a Web Worker (a module worker), keeping the page
  responsive however long a solve takes. It works with the library loaded from a CDN too. Where a
  page's policy refuses Workers the device runs on the page's thread instead, with `info.worker`
  false.
  `close()` stops the worker, and every promise still owed resolves failed, as does any call after
  it. A device an edit replaced is released in the worker at once (`live.device` is the current
  one; an old one's calls reject), so a slider holds one device's worth there, as on the page. Without `live`, `compileInWorker(def)` in `driftlet/worker` is the same device as
  `compile(def)`'s with each verb a promise, and its results take every helper here; a page that
  edits it as a slider moves frees each replaced device with `old.release()`, as `live` does: its calls then reject, and its
  states still carry, quickest before the release.

```js
import { units } from 'driftlet';
import { ohmic, semiconductor, live } from 'driftlet/kit';

const dev = live({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: 1e-9, hmax: 20e-9 },
});
for (const V of [0.1, 0.2, 0.3, 0.4]) dev.set({ V: { right: V } }); // as a slider would
const { result, info } = await dev.set({ V: { right: 0.5 } });
console.log(`I(0.5 V) = ${result.terminals.right.current.toFixed(1)} A/m², a ${info.start === 'from' ? 'warm' : info.start} solve`); // => 2206.8 A/m², a warm solve
const longer = await dev.edit({ 'regions/n/length': 2e-6 });
console.log(longer.info.start, longer.result.terminals.right.current.toFixed(1)); // => carried, 2179.3
```

## A page that reads on a phone, and in the dark

A chart is an SVG 640 wide unless told otherwise, and one shrunk to a phone's 360 has letters half the size of the page's. So the page
says `<meta name="viewport" content="width=device-width, initial-scale=1">`, each chart is drawn at the width it has,
`width: Math.min(640, el.clientWidth || 640)` (an element in a hidden tab measures 0, which is refused), and each slider takes its own
line under its name. The chart that answers, the reply under it and then the control that changes them fit on one screen (some 650 px); the
small print comes after, then any other chart, its own control under it. The colour scheme goes on the root, `:root { color-scheme: light dark }` (or `dark`): on `body` alone the page
behind stays white, and the chart's ink goes pale on it.

A chart leaves out a label it has no room for: a point outside the frame, the name of a band or a layer too narrow for it. Put what
matters in the sentence too.

## A picture of the thing itself

A chart answers a question, and a picture says what it's about. A result holds most of the picture:

- **A layer, or a sphere cut open, coloured by what's in it.** A CSS gradient takes the result's own nodes:

```js nocheck
const shade = (r, name, full) => Array.from(r.x, (x, k) => [r.c[name][k] / full, (100 * x) / r.x.at(-1)])
  .filter(([c]) => c >= 0).map(([c, at]) => `rgb(46 139 87 / ${c}) ${at}%`); // (NaN where there's none: a metal)
water.style.background = `linear-gradient(90deg, ${shade(r, 'Na+', 100)})`; // full: the mol/m³ that's the full colour
grain.style.background = `radial-gradient(closest-side, ${shade(r, 'Li', cMax)}, transparent)`; // with a spherical geometry, r0: 0
```

- **A wall or a hill that few get past:** [dots](#particles), over the line that holds them back.
- **One colour for one thing,** in the picture, its chart and its sentence, and its name on the picture.

The look is the page's own: copper, sea water and a nerve have colours of their own, and two pages on different things needn't look alike.
The templates' style is only what the section above asks for.

## Playing something in time

[llms.txt](../llms.txt)'s last template is a whole page: a question, a run from rest that plays once, moment by moment, a picture of the thing with its
chart, a way to play it again, the last curve in grey. A longer run, or a harder device, wants the same few lines. Beside them:

- **Which moments.** Even steps where the drive keeps changing (a pulse, a scan); after a jump, close together at first,
  `end * (k / n) ** 2`, or evenly in log time, `first * 10 ** (k / 20)`, with `xlog: true`. Say how the page's time goes against the device's.
  Where the jump is what's drawn, begin the chart a little before it.
- **Going back.** Keep each frame's drawing and its sentence, and a slider shows any of them:

```js nocheck
frames.push([figure.innerHTML, readout.textContent]); when.max = frames.length - 1; when.value = when.max; // in the loop, once both are written, and after it, for the last sentence
when.addEventListener('input', () => { run++; [figure.innerHTML, readout.textContent] = frames[+when.value]; }); // (run++ ends a run still going)
```

  A run starts with `frames.length = 0`, and the slider with `max="0"`, there being nothing to show yet.

- **Against the wall clock,** for something with no end: each `requestAnimationFrame` asks for `to` its clock's time, with `budgetMs: 10`, its
  drive named again. A device just jumped takes hundreds of tiny steps in its first instants, so its first frames stop short, and
  `advance.behind` says that the run is behind when it soon catches up. Take the first stretch in one call without a budget, before the clock starts:
  about a second, in which the page stands still unless the device is in a Worker. (After a later jump the line can be a false alarm.) In a
  Worker leave `budgetMs` out: every call cut short costs a trip there and back, and the run hardly moves.
- **A moment shown is one call,** each awaited before the next: `live().advance()` doesn't merge frames as `set()` merges moves, and `set()` in the
  middle of a run jumps to the steady state. Until the last, a sentence says "so far"; if `until` or a refusal ends the run early, say that it did, and why.
  Then leave the picture at the moment the last sentence is about, or put it back there.

## The status line

`statusLine(r)` (driftlet/kit) is the one line of text a page owes its reader: why there is no answer (`r.reason`), or what can't
be trusted in the one shown (the `message` of each of `r.warnings` that isn't a note, the worst of each code), `''`
where nothing is wrong. Assign it after every result, so that it clears itself:

```js nocheck
status.textContent = statusLine(r);          // a result
status.textContent = statusLine(info);       // live's, in onresult
status.textContent = statusLine(dark, lit);  // several the page shows together
try { draw(r); } catch (e) { status.textContent = statusLine(e); } // an error thrown
```

After a sweep, give it the point the page stands on (or the one its headline reads), not every point: a warning's numbers differ from
point to point, and twenty of them say one thing.

It is written for a learner: no code, no option's name, and how far off a reading is. What its author can do about it, each
warning's `fix`, goes to the console, once a code; and the code ends each sentence, `(grid.error)`, so that a reader who pastes
the line to whoever made the page has said which it is ([what each asks for](codes.md)). Set it small and grey: most
of what it says is a reading a few percent off. An error thrown is said to be the page's mistake, unless its message is a
refusal's reason thrown on.

An error of driftlet's that nothing catches, such as a definition refused as the page loads, is shown in a bar along the
window's foot, with its message to paste to whoever made the page; it was a blank page and a line in the console. Catch it, or
call `preventDefault()` on the window's `error` or `unhandledrejection` event, and there's no bar.

## A device in a Worker: `driftlet/worker`

`compileInWorker(def)` (from `driftlet/worker`, or the CDN's `…/dist/worker.js`) compiles the
definition in a Web Worker and resolves with a device that reads as `compile(def)`'s does:
- **At once:** `definition`, `terminals`, `x` and `gating`.
- **As promises:** `solve`, `advance`, `impedance`, `stability`, `branch` and `carry`, each with
  the same options, resolving with the same result to the last bit. A wrong call rejects with the
  same `CallError`.
- **`edit(patch)` and `regrid(grid)`** resolve with a new device in the same Worker (a new Worker
  costs about 0.2 s to start). Its `carry` takes the states of every device of its lineage.
- **`release()`** frees a device an edit or a regrid replaced: its calls then reject. Its states still
  carry, but the Worker compiles the device again for that, so carry the one you'll start from first.
- **`close()`** stops the Worker; every promise still owed, and every call after, rejects.

States cross both ways: a Worker result's state is `from` for the page's own `compile(def)` of the
same definition, and the reverse. Its results take every helper here, unlike a copy you post
yourself (which keeps its readouts but not its device). `traces`, `bandDiagram` and `level` read
the definition. `particles`, `polarization` and `check` compile the device on the page's thread
the first time they're called, and `check(r)` also solves there, so run it once, not every move.

Every call awaited, the same code runs on `compile(def)`'s device too, so a sweep can be tested in
Node first. A whole sweep, edited as a light slider moves, ends
[llms.txt's solar template](../llms.txt). `live(def, { worker: true })` does all of this for one
solve a move.

With sliders of its own, let that template's sweeps take turns. Two edits at once both start from the old device, and the later one to
finish drops the other's change without a word: a thickness and a lifetime moved together left the thickness where it was. Here a move
ends the sweep before it at its next point, and the changes made meanwhile go in one edit:

```js nocheck
let run = 0, turn = Promise.resolve(), edits = null;
function sweep(suns, patch) { // what every slider calls: sweep(1, { 'regions/p/length': 2e-5 }).then((c) => c && draw(c))
  const me = ++run, over = () => me !== run;
  if (patch) edits = { ...edits, ...patch };
  return (turn = turn.catch(() => {}).then(() => { if (over()) return null; const p = edits; edits = null; return curve(suns, p, over); }));
}
// in curve(suns, patch, over), after each point's solve: if (over()) return null;
```

Name the whole version in a CDN's address (`driftlet@x.y.z`, never `@2`): the page and its Worker
are two files, and a cache can hand a range's from two releases, whose states differ.

Loaded from a CDN, the Worker is a classic `blob:` script of the page's own that imports driftlet
with a dynamic `import()`. The browser fetches that as a script, under the page's `script-src`, which
a page allowed to load driftlet from the CDN already permits; a static import would be fetched as a
worker, under `worker-src`, which an AI chat's canvas limits to `blob:`. `dist/worker-thread.js`
loads its one shared chunk the same way, since Firefox fetches a dynamically imported module's own
static imports as a worker; so in a canvas, pin `dist/` (`src/`'s modules import each other
statically, which Firefox refuses there). A classic `blob:` Worker also starts in a sandboxed
frame's opaque origin. This was checked under a canvas's policy, sandboxed and not, in Chrome,
Firefox and WebKitGTK; `npm run smoke` holds it in Chrome. Where a policy refuses the Worker or the
import anyway, every call rejects with a `CallError` that names it, and `compile(def)` on the page's
own thread is the way on: `try { dev = await compileInWorker(def); } catch { dev = compile(def); }`
keeps a page working, the same code running on either.

## Plotting

Results are plain arrays, ready for any plotting toolkit. Two helpers save the bookkeeping of a
level diagram:

- **`traces(r, { species, standard, phi, energy, levels, labels, shifts, definition })`** (in
  `driftlet/kit`) returns its lines as data, `{ x, series, regions, faces, range, energy }`. Each
  of `series` is `{ id, label, kind, role, slot, y }` against the shared `x`: per charged species
  its voltage $`V_i`$ (`kind: 'level'`, id `'V:e-'`) and standard level $`V^\circ_i`$
  (`'standard'`, id `'Vstd:e-'`, the band edges for e⁻ and h⁺), optionally $`\phi`$ (`phi: true`,
  or a list of regions to draw it in only, by name or material, such as an insulator's:
  `phi: ['SiO2']`; see [what's left out](visualization.md#whats-left-out-and-why)) and
  half-reaction levels (`levels: [{ half, label, standard }]`, kinds `'redox'` and
  `'redox-standard'`; `half` a `half()` or a kit electrode).
  - Labels typeset the species as a subscript (`V_{SO₄²⁻}`, the species as `typeset(name, z)`
    writes it); `labels` renames lines by id (`{ 'V:e-': 'Fermi level' }`); an id that isn't
    drawn is refused, naming those that are.
  - `shifts` gives species display offsets in volts (`{ 'K+': 3.5 }`), moving all of a species'
    lines together so that widely separated species share one readable plot; the label says so
    (⌇). A species not drawn is refused.
  - Each line has a colour `role` (`'electron'` for e⁻, `'cation'` (holes too), `'anion'`,
    `'redox'`, `'phi'`) and a `slot` within it, so a colour follows its species whichever lines
    are shown (`speciesRole(r, name)`, or `speciesRole(dev.definition, name)`, gives a species'
    own; a neutral's is `'neutral'`, the muted ink: it has no line of its own here, but its
    concentration drawn beside the diagram takes it). A couple is its equation and its `fixed`, so one equation at two fixed μ is two levels,
    labelled with them.
  - Undefined values are `NaN` (break the line there), and doubled interface nodes share an x, so
    steps draw as vertical lines. The arrays are copies, free to edit in place.
  - `regions` are `{ name, material, x0, x1 }`, `faces` their positions, `range` a suggested
    range, and `energy` whether the lines are electron energies (eV) or voltages (V).
- **`energy: true`** (in `traces` and `bandDiagram`) gives the familiar band diagram instead,
  energy up: electrons and holes as electron energies in eV (E_c and E_v from the standard levels,
  E_Fn and E_Fp, or E_F where there are no holes, from the levels), with redox levels and
  $`\phi`$ (as $`-q\phi`$) turned over too and shifts in eV; a standard redox level, drawn at
  $`-qV^\circ`$, is labelled E° there rather than V°. Ions have no band, so they're left off, and
  asking for one by name is an error. It's the right picture for semiconductor devices; species
  voltages earn their place where ions share the diagram (see
  [which to use](visualization.md)).
- **`bandDiagram(r, opts)`** in `driftlet/plot` draws them as an SVG string, with no DOM needed,
  in the style [reading level diagrams](visualization.md) explains: species voltages thick and
  solid, standard levels thin and solid, redox levels thick and dashed, standard redox levels thin
  and dashed, $`\phi`$ thin, dotted and grey; electrons steel blue, cations warm colours, anions
  cool ones, redox levels blue-violets (a palette checked for colour-vision deficiency, light and
  dark); a ⌇ across a shifted species, with a note. Its options are `traces`' and `levelChart`'s.
  - The colours are CSS custom properties (`--driftlet-electron`, `--driftlet-cation-1` …,
    `--driftlet-anion-1` …, `--driftlet-redox-1` …, `--driftlet-ink`, …) with defaults of no
    specificity, so a rule such as `.figure svg { --driftlet-electron: … }` restyles them; `THEME`
    and `themeColor(role, slot, { dark })` give them to other charts. They follow the colour scheme
    the diagram is drawn in: a page that doesn't declare one stays light on a dark-mode machine, and
    so does its diagram; a dark page declares `color-scheme: dark` (CSS, or `<meta name="color-scheme">`),
    or `data-theme="dark"` on its `<html>`, and `data-theme="light"` keeps it light.
  - `xlim` (m) zooms into a window, with ticks and range fitted to it; `ytick(v)` writes the y
    axis's tick labels; `width`, `height`, `title`, `ylabel` and `range` are what they say.
- **`levelChart(traces, opts)`** draws traces you've edited, or any profiles against x
  ($`\log_{10}`$ concentrations, say, with `ytick` writing powers of ten); without `range` it fits
  the range to the lines as drawn, and its y label follows the traces' `energy` ('electron energy
  (eV)' or 'voltage (V)'). Labels, titles and the y label mark subscripts TeX-style, `V_{e⁻}` or
  `C_ox` (a run of letters, digits and charge signs), drawn lowered and smaller; tooltips and the
  accessible name read `V_e⁻`. `labelParts(label)` splits a label into its plain and subscript
  runs, for other renderers.

- **`lineChart(series, opts)`** in `driftlet/plot` draws y against x: an I–V curve, a voltammogram, a
  transient, a concentration along the device. It's an SVG string in the
  same style and colours, light and dark, and cheap enough to redraw every frame. A series is `{ x, y, label, dash, dots, color }` (or
  `role` and `slot`, a species' colour as `themeColor` gives it; else the theme's colours in turn, past any the others have),
  and `series` is one or a list: `dash: true` for a closed form beside the simulation, `dots: true`
  for points in place of a line.
  - **Both axes are titled, with their units**: `xlabel` and `ylabel`, or the titles the series
    carry (`terminalCurve` writes them). A chart with neither is refused, and so is one whose
    series carry two different titles (a curve in ms beside one in s).
  - `xlog` and `ylog` draw an axis by $`\log_{10}`$, ticked at whole decades (1, 10, 100, or
    $`10^n`$ past 0.001 to 10⁴), or at 1, 2 and 5 of each decade where it spans fewer than three. A value
    ≤ 0 can't be drawn there: it's left off, and the chart says how many it left off (plot |I| for a
    current that changes sign). Curves a hundredfold apart want `ylog`, or a chart each: on a linear axis the lower one lies along zero.
  - `points: [{ x, y, label }]` marks points (an operating point, a maximum-power point), each
    labelled above its dot, or below it near the frame's top: the labels of two dots some 20 px apart can cover each other or change places.
  - `bands: [{ x0, x1, label, color }]` shades a stretch of x (a layer, a light's on time), named above the
    frame. `lines: [{ x, label, color }]`, or `{ y, label, color }`, draws a dashed line across the chart at one x
    or one y (a threshold, a textbook value, the moment an animation shows), named beside it. Both are in the
    axes' units, as everything here is: x in nm takes its bands in nm.
  - `xlim` and `ylim` are in the data's units, and a curve that leaves them is cut at the frame; without them, at an end
    left `null` (`[0, null]`), or at one that would leave every curve outside, the axes fit what's drawn. `title`, `width`, `height`, and `xtick`/`ytick` (a tick's label from its value)
    are as `levelChart`'s. On a linear axis the zero line is darker, so a current's change of sign
    shows.
- **`terminalCurve(source, terminal, opts)`** in `driftlet/plot` reads one terminal's curve for it,
  as `{ x, y, xlabel, ylabel }`, from a sweep (a list of results, one per point), a `branch`
  result, or an `advance` recorded with `record`.
  - **The sign is the library's**: a current is into the device through that terminal, and the
    title says so ('current into right (A/m²)'); `out: true` turns it over and the title says 'out
    of'. A solar cell's delivered current is `out: true` at its p contact.
  - `x` and `y` pick the readings: `'V'` and `'current'` by default for a sweep or a branch, `'t'`
    and `'current'` for a trace, which also has `'passed'` (the charge since the call began).
  - Units: `current: 'mA/cm²'` (or 'A/m²', the default, or 'µA/cm²'); with a `geometry` the
    currents are totals, in 'A', 'mA', … ('A/m' along a cylinder). A charge is drawn in the same,
    as C. `time` is 's', 'ms', 'µs', 'ns', 'min' or 'h' (by default the one the trace reads best
    in), and `voltage` 'V' or 'mV'. `label` names the series in a legend.
  - A failed point in a sweep, or a failed advance, is refused with its reason, never skipped: a
    curve with a silent gap looks like physics.

A result knows its device, which is where a line's charge and a region's name come from. A copy
of a result (spread, cloned, posted from a Worker) has lost it, and is drawn with the definition
beside it: `traces(r, { definition: dev.definition })`. A branch's point is drawn by solving from
it, `dev.solve({ from: br.points[k].state })`.

```js
import { compile } from 'driftlet';
import { aqueous, bath, traces } from 'driftlet/kit';
import { bandDiagram } from 'driftlet/plot';

// 100 mM NaCl against 10 mM, read by two chloride electrodes at open circuit.
const dev = compile({
  T: 298.15,
  library: [aqueous(['Na+', 'Cl-'])],
  regions: [{ name: 'junction', material: 'water', length: 10e-6 }],
  contacts: { left: bath({ 'Na+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 10, 'Cl-': 10 }, { reference: 'Cl-', I: 0 }) },
  grid: { hmin: 0.2e-9, hmax: 50e-9, ratio: 1.15 },
});
const r = dev.solve();
console.log(traces(r, { phi: true }).series.map((s) => s.label).join(', ')); // => V_{Na⁺}, V°_{Na⁺}, V_{Cl⁻}, V°_{Cl⁻}, φ
const svg = bandDiagram(r, { title: 'liquid junction', phi: true, xlim: [0, 1e-6] });
console.log(svg.startsWith('<svg')); // => true (in a page: element.innerHTML = svg)
```

A sweep of a silicon pn junction on a log axis, beside the ideal diode through its point at 0.5 V:

```js figure=diode-iv
import { compile, units, FARADAY, GAS_CONSTANT } from 'driftlet';
import { ohmic, semiconductor } from 'driftlet/kit';
import { lineChart, terminalCurve } from 'driftlet/plot';

const dev = compile({
  T: 300,
  library: [semiconductor('Si')],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
let s = dev.solve();
const sweep = []; // forward, the p side raised in 20 mV steps
for (let k = 1; k <= 40; k++) sweep.push((s = dev.solve({ from: s, V: { right: 0.02 * k } })));
const iv = terminalCurve(sweep, 'right', { label: 'drift–diffusion' });
console.log(iv.ylabel); // => current into right (A/m²)
// The ideal diode through the point at 0.5 V: J₀(e^{V/V_T} − 1), 60 mV a decade at 300 K.
const VT = (GAS_CONSTANT * 300) / FARADAY, k = 24, J0 = iv.y[k] / Math.expm1(iv.x[k] / VT);
const ideal = { x: iv.x, y: iv.x.map((V) => J0 * Math.expm1(V / VT)), dash: true, label: 'ideal diode' };
const svg = lineChart([iv, ideal], { ylog: true, points: [{ x: iv.x[k], y: iv.y[k], label: 'fitted here' }] });
const slope = (a, b) => ((1e3 * (iv.x[b] - iv.x[a])) / Math.log10(iv.y[b] / iv.y[a])).toFixed(1);
console.log(`${slope(19, 24)} mV a decade from 0.4 to 0.5 V, ${slope(4, 9)} from 0.1 to 0.2 V`); // => 60.4 mV, 80.0 from
```

![The current into a silicon pn junction's p side against its voltage from 0.02 to 0.8 V, the current on a log axis. Beside the dashed ideal diode fitted at 0.5 V, the drift–diffusion curve lies above it below about 0.3 V, where carriers recombine at traps inside the depletion layer, along it in the middle, and below it past about 0.65 V, where the injected electrons approach the p side's doping.](figures/diode-iv.svg)

Through the middle the two lie together, at the ideal diode's slope, $`V_T \ln 10`$ or 60 mV a
decade. Below about 0.3 V the simulated current is the larger: pairs recombine at traps inside the depletion
layer (`srh`), which goes as $`e^{V/2V_T}`$, so the slope heads for 120 mV a decade, an ideality of 2. Past about 0.65 V it bends below: the electrons injected into the p side
approach its doping (a third of it at 0.7 V, all of it by 0.76 V), which is high injection, and by
0.8 V the slope is over 120 mV a decade.

The same junction along x, its layers shaded and the depletion approximation's edges marked:

```js
import { compile, units, FARADAY, GAS_CONSTANT, EPS0 } from 'driftlet';
import { ohmic, semiconductor, traces } from 'driftlet/kit';
import { lineChart } from 'driftlet/plot';

const ND = units.perCm3(1e17), NA = units.perCm3(1e16), Si = semiconductor('Si');
const r = compile({
  T: 300,
  library: [Si],
  regions: [
    { name: 'n', material: 'Si', length: units.um(1), donors: ND },
    { name: 'p', material: 'Si', length: units.um(1), acceptors: NA },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
}).solve();
const um = (x) => x * 1e6, cm3 = (c) => c.map((v) => units.toPerCm3(v)); // the chart's units
const w = Math.sqrt(((2 * Si.materials.Si.epsr * EPS0 * (r.phi[0] - r.phi.at(-1))) / FARADAY) * (1 / ND + 1 / NA)); // the textbook's width
const edges = [1e-6 - (w * NA) / (NA + ND), 1e-6 + (w * ND) / (NA + ND)];
const svg = lineChart(
  [
    { x: r.x.map(um), y: cm3(r.c['e-']), label: 'electrons', role: 'electron' },
    { x: r.x.map(um), y: cm3(r.c['h+']), label: 'holes', role: 'cation' },
  ],
  {
    xlabel: 'x (µm)', ylabel: 'density (cm⁻³)', ylog: true, ylim: [1e2, 1e18],
    bands: traces(r).regions.map(({ name, x0, x1 }) => ({ x0: um(x0), x1: um(x1), label: name })),
    lines: edges.map((x, k) => ({ x: um(x), label: k ? 'depletion approximation' : undefined })),
  },
);
// the textbook's edge is sharp; here the holes thin out over tens of nm, and are half their doping about there
const half = r.x[r.c['h+'].findIndex((p, g) => r.x[g] > 1e-6 && p > NA / 2)];
console.log(`edges at ${edges.map((x) => um(x).toFixed(3)).join(' and ')} µm; the holes reach half their doping at ${um(half).toFixed(3)}`); // => 0.970 and 1.303 µm, 1.302
```

## Particles

`particles(r, opts)` draws a result as dots, each a fixed amount of one species (`weight`,
mol/m²), hopping between the cells of a display lattice. The hops' one-way rates come from the
result, so on average the dots fill each cell as its concentration does and cross each boundary,
net, at its flux: they're a sample of the solution, not a separate model. Dots are made and unmade
by each reaction's one-way rates, bulk, at a face or at a port, and by a port's links (so in
equilibrium generation and recombination both go on, in balance), and wherever else the flux
diverges (light, a level a port holds), and enter and leave through the contacts and the faces their species cross. It takes a
planar device's result, the one the call returned (a copy is refused), and its species outside
Maxwell–Stefan mixtures, which have no one D.

- Across a boundary the one-way fluxes have the result's flux as their difference and
  Scharfetter–Gummel's exchange as their product, which gives a dot in a flat potential the
  diffusivity D (in a battery's host D·(1 − θ): a hop needs a free site). Where a link passes the species at a rate (a membrane's permeability or
  conductance; a contact's conductance, exchange or velocity), the dots cross at the link's own
  one-way fluxes, Ussing's unidirectional fluxes, as a tracer experiment counts them
  ([what that assumes](visualization.md#dots-and-what-their-traffic-assumes)).
- Concentrations span decades, so one weight can't draw them all. A cell that would hold more
  than `cap` dots is a **sea** instead: drawn as shading, holding no dots, exchanging them with
  its neighbours as a contact's reservoir does. A junction then shows its majority carriers as
  seas and its minority carriers as dots. Crossings between two seas through a membrane are
  `events`.
- Options: `species` (which to draw; default every species with a concentration), `dots` (about
  how many per species, for the default `weight`), or `weight` itself (mol/m² per dot, one for
  all or `{ name: weight }`; fixed for the swarm's life), `cap` (default ∞: no seas), `cells` (a
  target), `random`.
- `step(dt)` moves the dots on by dt of the device's time, and returns the swarm. A cell a dot
  would hop out of many times in one step (more than `maxHops`/4, default 200) is a sea for that
  step and is then drawn afresh, so a step far longer than the hop time costs little and is still
  a sample (only its dots' paths are lost). A NaN or negative dt (a first frame, a clock that
  stepped back) moves nothing.
- `update(r)` takes a new result. On a transient's frames, the dots move on at the new rates,
  and once stepped as long as the results are apart (`step(by)`) they stand for the new one, however long the frame. What reacts in a frame is
  paced to bring the dots to its end, one species at a time: `events` show the change, and not what went both ways inside a long frame
  (a flash of light made and gone again). To count those, take frames shorter than the reaction and the light's changes. The few dots a frame's end adds or takes to stay a sample aren't events.
  The same result again changes nothing, and one from an earlier time (a restart) is drawn afresh.
  With `{ resample: true }`, for a jump between steady states only (never a transient's frames,
  whose path it would lose), each cell's dots are thinned or added to by the change in what it
  should hold, which keeps them a Poisson sample while moving as few as can be. A result on
  another grid (a regridded device) redraws the lattice and places the dots afresh.
- The swarm has `dots` (`{ species, cell, x }`; each keeps its object while it lives, so a page
  can give it fields of its own, a height say), `cells` (`{ x0, x1, region }`: grid nodes in runs
  as near `L/cells` wide as the nodes allow, never across a region boundary or into a metal, so
  the count and widths come out a little off what was asked), `weight[name]`, `sea[name]` (1 per
  sea cell), `expected(name)` (dots per cell on average), `events` from the last step
  (`{ species, kind, x, dir }`: `'in'`, `'out'`, `'made'`, `'unmade'`, `'cross'`) and
  `crossed[name]` (`{ up, down }`: dots across boundary k, at `cells[k].x0`, toward +x and −x,
  k = 0 … cells.length, counted until you zero them). A sea is a reservoir, not a sample: nothing
  is counted between two seas (except through a membrane) and nothing made or unmade in one
  is an event.
- It's a sample, so its averages are noisy in the usual ways. Successive steps are correlated
  over a hop time, h²/D for a cell h wide, so a cell's count averages to its expectation only
  over many of those. And where the two-way traffic dwarfs the net (a dense species beside a sea,
  a majority carrier anywhere), the net crossing is the small difference of two large Poisson
  counts: its noise is √(up + down), not √(net).

```js
import { compile, GAS_CONSTANT } from 'driftlet';
import { particles } from 'driftlet/kit';

// A species diffusing through a gel slab between two baths: c falls from 1 to 0.1 mol/m³.
const RT = GAS_CONSTANT * 298.15;
const r = compile({
  T: 298.15,
  species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { gel: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'slab', material: 'gel', length: 1e-4 }],
  contacts: {
    left: { phi: 'uncharged', species: { X: { type: 'equilibrium', mu: 0 } } },
    right: { phi: 'uncharged', species: { X: { type: 'equilibrium', mu: RT * Math.log(0.1) } } },
  },
}).solve();
const swarm = particles(r, { dots: 300, cells: 20 });
for (let i = 0; i < 100; i++) swarm.step(0.01); // 1 s of the slab's time
console.log(`${swarm.dots.length} dots, each ${swarm.weight.X.toExponential(1)} mol/m²`); // => each 1.8e-7 mol/m²
```

Beside a charged membrane, or in a metal or a doped semiconductor, the many (the ion that crosses, the majority carrier) are best a sea, `cap`,
and the few are the dots: say on the page which is which. The dots are a friendly first picture for teaching. Pages that explain driftlet itself lead with
the fields, so the [pn demo](https://marklundeberg.com/driftlet/demos/pn.html) draws its
carriers this way at the bottom, on the band diagram, and the
[axon demo](https://marklundeberg.com/driftlet/demos/axon.html) the ions crossing its
membrane in each direction, both sides seas (`cap: 0`).
