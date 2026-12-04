// promise: a fuzzer for what advance()'s head promises of an ok result (src2/advance.js, "What rtol
// promises"): at the time a call returns, every potential (φ̂, a level, a floating V) within
// (rtol + atol) RT, or 1/40 of its largest excursion past 40 RT; every stored amount within rtol of
// itself; each terminal current within rtol of itself + currentAtol + its resolution; the stated factor 3,
// and a state past it said (advance.state-error). stress2 judges a result's ledgers and the drivers
// against each other; the fifteen-device harness measures the promise on fixed devices. This one
// searches: random small devices (bench2/families.js's six families on coarse grids, stress2's case k
// the same device; a closed autocatalytic film; the reviews' own cases, family 'seed'), each under a
// random drive (a jump, a ramp, a tabulated sine, a held current, a cold start, a chain of calls with
// jumps and regrid + carry between them) at an rtol drawn from 1e-3 … 1e-8, through the public API.
//
// How a case is judged. Three runs of one scenario: P at the drawn rtol, and two references, A at
// rtol/100 and B at rtol/10 (never under 1e-10; a smaller gap where the step budget asks, 10 at least),
// their chains merged wherever a call only continues the one before (so a chain of frames is judged
// against one call: "a chain of calls measures as one call does"), and their steps capped at a fraction
// of P's own mean step over the same stretch (A's an eighth at the full gap, B's 0.4): where the drive's
// knots or the first steps' growth set P's steps and not its tolerance, a reference at a tighter rtol
// alone takes the very same steps, and a comparison that can't disagree would count as kept (7 of the
// first sample's 54 kept cases). A reference that still takes under twice P's steps judges nothing. For each promised quantity q with P's scale s (computed here from the head's words, not
// read from advance's judgment; a potential's excursion is the peak advance carries, checked from below
// against the motion between the start and the end):
//   error = |P − A|, u = |A − B| (what the reference says of itself: where the error goes as rtol, A's
//   own is u/9, so u is nine times generous), and for a current A's own reported resolution added to u:
//   a reading under short steps resolves less (a held diode's 4e-8 A/m² read to 5e-7 under P's steps and
//   to 5e-5 under a reference's, both honest), and two references that agree by chance resolve nothing;
//   kept        error ≤ 3·s
//   breach      error − u > 3·s             P is outside by more than the references disagree
//   unresolved  3·s < error ≤ 3·s + u       the references can't say; counted, never a pass
//   pair        |x − y| > 3·(s_x + s_y) for two ok, unwarned runs x, y of the three: one of them is
//               outside its own promise whichever is the truth. No reference is trusted for it, so it
//               is what convicts where the error is rounding (the references as noisy as P) and u is large.
// A tenth of the cases that start from a steady state are turned into a rest: the start's own controls
// held, nothing changing, so the truth is the start itself to solve's own bound (state.errorBound) and
// no reference is run: every potential and amount of P and its twins against where it began.
// P is run from twin starts too (--twins, 2 by default): the start's low words moved by 1e-16 RT, a
// two-hundredth of a rounding unit of a box's charge, each twin judged as P is, and against P itself
// (twins: two of them over 3·2·s apart). An error that is rounding's is a lottery on those bits (the
// reviews found theirs this way: of five twins some sat 1e-6 RT off and some 1e-9), and a twin costs a
// tenth of a reference. A cold start has no state to move, and no twins.
// A case whose P is refused, or said (advance.state-error, advance.gauss-fallback, advance.unstable-rest:
// its state is no longer promised; its currents still are), or whose reference failed or warned or would
// cost too much, is counted in its own bucket: never a pass. A breach is reported with the quantity, the
// three values, the scale and the command that reruns it.
// Is a reference at rtol 1e-10 the truth? It shares P's time formula, estimate and Newton, so an error
// that doesn't fall with rtol (rounding, a mode the norm can't see, a drive sampled too coarsely) is in A
// and B alike and u can't see it. Three guards: the pair test needs no truth; a chain's reference steps
// another sequence of calls; and --richardson gives a breach (or every case, --richardson all) a second
// opinion by another route, fixed-step BDF2 on a doubling grid extrapolated at order 2 (the fifteen-device
// harness's reference), where the scenario holds its controls between calls, with that reference's own error.
//
//   npm run promise2                       every family, 40 cases each, and the five seeds
//   npm run promise2 -- --n 200            more cases (the long local mode; --jobs 2 on a shared machine)
//   npm run promise2 -- cell 8             one case in full: its device, drive, runs and worst quantities
//   npm run promise2 -- cell 8 --def f     …and write its definition and scenario to f
//   npm run promise2 -- --save             write the summary as bench2/promise.json
//   npm run promise2 -- --check            every family at the summary's n (20: CI's, about four minutes in
//                                          four processes); fails (exit 1) on a breach the summary doesn't list
//   npm run promise2 -- --shard 2/4        every fourth case, from the second (a CI matrix; --list names them)
//   npm run promise2 -- --tree path        src2 and bench2/families.js of another tree (an old commit)
//   npm run promise2 -- --notes --out f    with why each unjudged case wasn't; every case's record to f
//   npm run promise2 -- seed 4 --plant amount   the judge's own break: P's first quantity of that kind moved
//                                          ten scales off before judging, which must come out a breach
//                                          (test2/promise-fuzz.test.js; --json prints the cases alone)
// Every case comes from its family and index alone (bench2/families.js's seeded generator).

import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';

const argv = process.argv.slice(2);
const VALUED = ['--n', '--def', '--against', '--jobs', '--shard', '--tree', '--richardson-m', '--twins', '--plant', '--out'];
const flag = (name, dflt) => {
  const k = argv.indexOf(`--${name}`);
  return k >= 0 ? argv[k + 1] : dflt;
};
const TREE = flag('tree') ? resolve(flag('tree')) : new URL('..', import.meta.url).pathname.replace(/\/$/, '');
const { compile, FARADAY, GAS_CONSTANT } = await import(`${TREE}/src2/index.js`);
const { ownerOf } = await import(`${TREE}/src2/api.js`);
const { stateModel } = await import(`${TREE}/src2/carry.js`);
const { evaluate, workspace } = await import(`${TREE}/src2/assemble.js`);
const { families: stressFamilies, rng, hash, T } = await import(`${TREE}/bench2/families.js`);

const checking = argv.includes('--check'), saved = checking ? JSON.parse(readFileSync(flag('against') ?? new URL('./promise.json', import.meta.url), 'utf8')) : null;
const N = +flag('n', checking ? saved.n : 40), save = argv.includes('--save');
const positional = argv.filter((a, k) => !a.startsWith('--') && !(k > 0 && (VALUED.includes(argv[k - 1]) || (argv[k - 1] === '--richardson' && a === 'all'))));
const [onlyFamily, onlyCase] = [positional[0], positional[1] === undefined ? undefined : +positional[1]];
const richMode = argv.includes('--richardson') ? (argv[argv.indexOf('--richardson') + 1] === 'all' ? 'all' : 'breaches') : null;

// The promise's constants, as the head states them (advance.js OPTIONS: atol 1e-7 thermal units,
// currentAtol 1e-10 A/m², the amount check's own floor 1e-30 mol/m² a box; 40 RT of excursion; factor 3).
const ATOL = 1e-7, CURRENT_ATOL = 1e-10, AMOUNT_FLOOR = 1e-30, EXCURSION = 40, FACTOR = 3;
// The references: A at rtol/gap and B at rtol/√gap, the gap GAP where the step budget allows it and
// GAP_LEAST at least; A never under REF_FLOOR (so P at 1e-8 has its A at 1e-10 and its B at 1e-9).
const GAP = 100, GAP_LEAST = 10, REF_FLOOR = 1e-10;
// Budgets in work, not milliseconds, so a run is the same on any machine (stress2's rule): a step costs
// about 800 + n²/nodes (its unknowns times its block's width, over a fixed part; 0.3 µs each on the
// machine this was sized on: 0.3 ms a step of a 25-node diode, 0.6 of a 72-node cell of three ions, 1.1 of
// a 20-node solution of twelve species). P's attempts over its whole chain; and the accepted steps a
// reference may be predicted to take (steps go as rtol^(−1/2): √gap times P's), past which the gap
// shrinks. A scenario P can't finish in its attempts, or whose reference at GAP_LEAST wouldn't fit, is
// shortened: every time of it (its calls' ends, its waveforms' knots, its record times) times SHORTER, up
// to SHORTENINGS times, the same drive faster and read sooner; only then is it counted not judged.
const P_WORK = 2.5e6, REF_WORK = 8e6, SHORTER = 1 / 30, SHORTENINGS = 3;
// (a reference's step cap: this fraction of √gap finer than P's mean step, A's; B's by the root of that)
const FINER = 0.8;
// the twin starts: how many beside P, and how far their low words are moved (thermal units)
const TWINS = +flag('twins', 2), TWIN_AMP = 1e-16;
const RT = GAS_CONSTANT * T;

// --- the devices: stress2's families on coarse grids (the promise is the time stepping's, not the
// grid's: a device of 20–80 nodes steps as its fine twin does, at a twentieth of the cost), and two of
// this file's own
const total = (def) => def.regions.reduce((s, g) => s + g.length, 0);
const COARSE = {
  semi: (def) => ({ hmin: 2e-9, hmax: total(def) / 12, ratio: 1.6 }),
  mos: (def, p) => {
    def.regions[1].grid = { hmin: p.tox / 3, hmax: p.tox / 2 };
    return { hmin: 2e-9, hmax: p.L / 12, ratio: 1.6 };
  },
  // (ε > 0: test2's 72-node copy of stress cell 8, its layers a nanometre's cell)
  cell: (def, p) => (p.epsr > 0 ? { hmin: 1e-9, hmax: p.L / 20, ratio: 1.5 } : { hmin: p.L / 60, hmax: p.L / 10, ratio: 1.5 }),
  echem: (def, p) => (p.epsr > 0 ? { hmin: 1e-9, hmax: p.L / 20, ratio: 1.5 } : { hmin: p.L / 60, hmax: p.L / 10, ratio: 1.5 }),
  react: () => ({ hmin: 2e-6, hmax: 1.2e-5 }),
  junction: (def, p) => ({ hmin: p.L / 80, hmax: p.L / 12, ratio: 1.5 }),
};
const families = {};
for (const name of Object.keys(stressFamilies)) {
  families[name] = (r) => {
    const made = stressFamilies[name](r);
    made.def.grid = COARSE[name](made.def, made.params);
    return made;
  };
}
// A closed film where X makes more X (A + X = W, W = 2 X: X grows as e^(k·A·t) from a seed until A runs
// out), from its written composition: amounts over tens of decades, each promised relative to itself
// (review-dec3b's F1: under the old default floor a seed at 1e-30 mol/m³ came out 2.2× high).
families.film = (r) => {
  const Tf = 298.15, RTf = GAS_CONSTANT * Tf, X0 = r.log(-30, -3), k1 = r.log(-0.5, 0.5), KW = r.log(2, 4), A0 = r.log(-0.5, 0.5);
  const sp = (mu0) => ({ D: 1e-9, mu0, cRef: 1 });
  const def = {
    T: Tf, species: ['A', 'X', 'W'].map((name) => ({ name, z: 0 })),
    materials: { film: { epsr: 10, species: { A: sp(30 * RTf), X: sp(0), W: sp(15 * RTf) } } },
    regions: [{ name: 'film', material: 'film', length: 1e-6, c0: { A: A0, X: X0, W: (k1 * A0 * X0) / KW }, grid: { minCells: 8 } }],
    bulkReactions: [{ equation: 'A + X = W', kf: { film: k1 } }, { equation: 'W = 2 X', kf: { film: KW } }],
    contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: {} }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: {} } },
  };
  // (the time X takes to reach A's amount: the span is drawn up to a little past it)
  const grow = Math.log(A0 / X0) / (k1 * A0);
  return { def, params: { X0, k1, KW, A0, grow }, plan: { side: 'right', cold: true, t: grow * r.u(0.2, 1.2), noDrive: true } };
};
// The three reviews' cases of 3 Dec 2026, each an ok, unwarned result outside the promise on the tree it
// was found on (the fail-first seeds; fixed cases, no draw):
//   0  review-dec3 F1: cell 8 stepped 62 mV, to 1 ns at rtol 1e-8 (the Gauss retry repaired its rows'
//      residual to rounding at each step, 1e-6 RT)
//   1  review-dec3b F3: the same to 1e-8 s in 100 calls at rtol 1e-8 (the first-form mode not carried
//      across calls: 3.55e-7 RT, 3.2×)
//   2  review-dec3b F1: the film seeded at 1e-30 mol/m³, to 15 s at rtol 1e-3 (levels under the default
//      amount floor: there P itself warns, and its references at 1e-4 and 1e-5, unwarned, sit 167× apart)
//   3  review-dec3c F2: case 1's chain, its last call starting on a jump of 1e-9 V and ending 1e-10 s
//      later (the jump's projection leaves 1.2e-6 RT for a few ε/σ)
//   4  case 3 without the chain: one jump from rest, read 1e-10 s later
// and this file's own find, 3 Dec 2026 (cell 133's, located on the reviews' cell):
//   5  cell 8 at rest, at equilibrium, held with nothing changed and read 1 ps later: φ̂ has moved 7e-7 RT
//      (6× the promise at rtol 1e-8; the same at 1e-3) and its twins sit 1e-5 apart, back to the start to
//      the last bit by 1 ns (ε/σ is 6e-11 s). From a solve's state the first steps run on the ordinary
//      rows, which hold Gauss's to their rounding; a jump's start was cured of it (case 4), a start with
//      no jump wasn't. (Read at 10 ps the same call is refused, "a terminal current overflows".)
const cell8 = () => {
  const ions = { 'Na+': { z: 1, D: 1.3993330231115009e-9, mu0: -261905 }, 'Cl-': { z: -1, D: 2.1315177683377585e-9, mu0: -131228 }, 'OH-': { z: -1, D: 5.273e-9, mu0: -157244 } };
  const c = { 'Na+': 691.5191266761378, 'Cl-': 489.89919448202335, 'OH-': 201.61993219411457 };
  return {
    T: 300, library: [{ species: Object.entries(ions).map(([name, s]) => ({ name, z: s.z, cRef: 1000 })),
      materials: { water: { epsr: 78.3, species: Object.fromEntries(Object.entries(ions).map(([n, s]) => [n, { D: s.D, mu0: s.mu0 }])), T: 300, mu0T: 298.15 } } }],
    regions: [{ name: 'cell', material: 'water', length: 0.0008758290756896417, c0: { ...c } }],
    contacts: { left: { bath: { c: { ...c }, reference: 'Cl-' }, V: 0 }, right: { V: 0, capacitance: { C: 0.03901802932435284, zeroCharge: 0 } } },
    grid: { hmin: 1e-9, hmax: 4e-5, ratio: 1.5 },
  };
};
const seedFilm = () => {
  const Tf = 298.15, RTf = GAS_CONSTANT * Tf, sp = (mu0) => ({ D: 1e-9, mu0, cRef: 1 });
  return {
    T: Tf, species: ['A', 'X', 'W'].map((name) => ({ name, z: 0 })),
    materials: { film: { epsr: 10, species: { A: sp(30 * RTf), X: sp(0), W: sp(15 * RTf) } } },
    regions: [{ name: 'film', material: 'film', length: 1e-6, c0: { A: 1, X: 1e-30, W: 1e-33 }, grid: { minCells: 8 } }],
    bulkReactions: [{ equation: 'A + X = W', kf: { film: 1 } }, { equation: 'W = 2 X', kf: { film: 1e3 } }],
    contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: {} }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: {} } },
  };
};
const dV8 = 0.06206241282983683, at8 = (V) => ({ V: { right: V } });
const frames = (n, span, V) => Array.from({ length: n }, (_, k) => ({ to: (span * (k + 1)) / n, controls: at8(V) }));
const SEEDS = [
  { def: cell8, rtol: 1e-8, scenario: { kind: 'jump', start: at8(0), calls: [{ to: 1e-9, controls: at8(dV8) }] } },
  { def: cell8, rtol: 1e-8, scenario: { kind: 'chain', start: at8(0), calls: frames(100, 1e-8, dV8) } },
  { def: seedFilm, rtol: 1e-3, scenario: { kind: 'cold', start: null, calls: [{ to: 15, controls: {} }] } },
  { def: cell8, rtol: 1e-8, scenario: { kind: 'chain', start: at8(0), calls: [...frames(99, 0.99e-8, dV8), { to: 1e-8, controls: at8(dV8 + 1e-9) }] } },
  { def: cell8, rtol: 1e-8, scenario: { kind: 'jump', start: at8(0), calls: [{ to: 1e-10, controls: at8(1e-9) }] } },
  { def: cell8, rtol: 1e-8, scenario: { kind: 'rest', start: at8(0), calls: [{ to: 1e-12, controls: at8(0) }] } },
];
families.seed = null; // (built by its index, below)

// --- the drive: a scenario { kind, start (a solve's controls, or null: cold), calls: [{ to, controls,
// regrid?, record? }] } drawn from its own stream, so stress2's device k stays its device k
const round = (x) => Number(x.toPrecision(6));
function drawScenario(family, made, r, dev) {
  const { plan, params, def } = made, side = plan.side;
  const rtol = 10 ** r.u(-8, -3);
  // (one case in eight steps under the other error estimate, step doubling: the promise is the same, and
  // its references, under the default, then share less with it)
  const halves = r.chance(0.125);
  const drawn = (x) => ({ rtol, ...(halves && { numerics: { errorEstimate: 'halves' } }), ...x });
  const hold = (V) => ({ V: { [side]: V } });
  // (a cell whose electrodes aren't alike is biased from its open circuit, as stress2 does)
  let V0 = 0;
  if (plan.relative) {
    const o = dev.solve({ I: { [side]: 0 } });
    if (!o.ok) return drawn({ refused: `no open circuit: ${first(o.reason)}` });
    V0 = o.terminals[side].V;
  }
  const cold = plan.cold || plan.transientOnly || plan.relax;
  // the span: the family's own (stress2's plan.t) down to 1e-4 of it; a device with resolved layers
  // now and then read within a few dielectric times of its drive's change (review-dec3c's F2)
  const layered = params.epsr > 0 && params.debye !== undefined;
  const short = layered && r.chance(0.35);
  const span = round(short ? r.log(-10.5, -8) : plan.t * r.log(-4, 0));
  if (cold) {
    // from the written composition: one call, or frames that only continue it
    const n = r.chance(0.3) ? Math.round(r.log(0.3, 1.5)) : 1;
    return drawn({ scenario: { kind: n > 1 ? 'cold chain' : 'cold', start: null, calls: Array.from({ length: n }, (_, k) => ({ to: (span * (k + 1)) / n, controls: {} })) } });
  }
  // the start: at rest, or (half the time, where the plan has a bias) at a fraction of its bias
  const Vs = round(V0 + (plan.V && r.chance(0.5) ? plan.V * r.u(0.2, 1) : 0));
  const start = hold(Vs);
  // the drive's size: the plan's step, down to 1e-3 of it and up to 3×; now and then a tiny one (a jump of
  // 1e-9 V is still a jump: its projection, its restart)
  // and on a semiconductor now and then volts, past the 40 RT where a potential's scale becomes its excursion's
  const volts = (family === 'semi' || family === 'mos') && r.chance(0.12);
  const size = round((volts ? r.u(1.2, 4) : r.chance(0.12) ? r.log(-12, -6) : plan.step * r.log(-3, 0.5)) * (r.chance(0.5) ? 1 : -1));
  const kinds = ['jump', 'jump', 'ramp', 'sine', 'chain', 'chain', 'stairs'];
  if (!plan.noSteadyCurrent && family !== 'mos') kinds.push('current');
  const kind = r.pick(kinds);
  const record = (calls) => {
    if (r.chance(0.3)) calls[0].record = [0.1, 0.5, 0.8].map((f) => round(span * f));
    return calls;
  };
  if (kind === 'jump') return drawn({ scenario: { kind, start, calls: record([{ to: span, controls: hold(round(Vs + size)) }]) } });
  if (kind === 'ramp') {
    // to its end over the whole call, or over a part of it and held
    const over = r.chance(0.5) ? span : round(span * r.u(0.1, 0.9));
    return drawn({ scenario: { kind, start, calls: record([{ to: span, controls: hold({ t: [0, over], values: [Vs, round(Vs + size)] }) }]) } });
  }
  if (kind === 'sine') {
    // a sine tabulated at 24 knots a cycle, 1–3 cycles (a waveform is linear between its knots)
    const cycles = r.pick([1, 2, 3]), n = 24 * cycles, t = [], values = [];
    for (let k = 0; k <= n; k++) { t.push((span * k) / n); values.push(round(Vs + size * Math.sin((2 * Math.PI * cycles * k) / n))); }
    return drawn({ scenario: { kind, start, calls: record([{ to: span, controls: hold({ t, values }) }]) } });
  }
  if (kind === 'current') {
    // the terminal switched to a held current, a fraction of what it passes at the start's bias + size
    const b = dev.solve(hold(round(Vs + (Math.abs(size) > 1e-3 ? size : plan.step))));
    if (!b.ok) return drawn({ refused: `no steady state to take a current from: ${first(b.reason)}` });
    const I = round(b.terminals[side].current * r.u(0.2, 1.1));
    if (!(Math.abs(I) > 1e-9)) return drawn({ scenario: { kind: 'jump', start, calls: record([{ to: span, controls: hold(round(Vs + size)) }]) } });
    return drawn({ scenario: { kind, start, calls: record([{ to: span, controls: { I: { [side]: I } } }]) } });
  }
  if (kind === 'stairs') {
    // a staircase: every call starts on a jump (review-dec3c's F2 is a frame read just after one)
    const n = Math.round(r.log(0.3, 1.3)), calls = [];
    let V = Vs;
    for (let k = 0; k < n; k++) { V = round(V + size / n); calls.push({ to: (span * (k + 1)) / n, controls: hold(V) }); }
    return drawn({ scenario: { kind, start, calls } });
  }
  // a chain: a jump, then calls that continue it (frames), jump again, or move to another grid and back
  // (regrid + carry); now and then many frames (review-dec3b's F3 took a hundred)
  const n = Math.round(r.chance(0.3) ? r.log(1.5, 2.2) : r.log(0.3, 1.2)), calls = [], frames = r.chance(0.5);
  let V = round(Vs + size), other = false;
  for (let k = 0; k < n; k++) {
    const call = { to: (span * (k + 1)) / n, controls: hold(V) };
    if (k > 0 && !frames) {
      const e = r.u(0, 1);
      if (e < 0.25) { V = round(V + size * r.u(-0.5, 0.5)); call.controls = hold(V); }
      else if (e < 0.4) { other = !other; call.regrid = other ? { ...def.grid, hmax: def.grid.hmax * 0.7 } : { ...def.grid }; }
    }
    calls.push(call);
  }
  return drawn({ scenario: { kind, start, calls } });
}

function caseOf(family, k) {
  if (family === 'seed') {
    const s = SEEDS[k];
    return s ? { def: s.def(), params: { seed: k }, plan: {}, fixed: s } : null;
  }
  return families[family](rng(hash(family) + k));
}

// --- running a scenario at one rtol; merged: every call that only continues the one before joined to it
const first = (e) => String(e?.message ?? e).split('\n')[0].slice(0, 220);
const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
const merged = (calls) => {
  const out = [];
  for (const c of calls) {
    const last = out.at(-1);
    // (a waveform's knots are on the state's clock, so equal waveforms continue too)
    if (last && !c.regrid && !c.record && !last.record && same(c.controls, last.controls)) last.to = c.to;
    else out.push({ ...c });
  }
  return out;
};
// a start's twin: its state with every unknown's low word moved by TWIN_AMP·(a seeded draw in ±½)
function twinOf(startResult, j) {
  let s = 12345 + j;
  const rnd = () => { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 - 0.5; };
  return { ...startResult.state, uLo: Float64Array.from(startResult.state.uLo, (v) => v + TWIN_AMP * rnd()) };
}
function run(dev0, startResult, scenario, rtol, { merge = false, attempts, step, numerics, maxStep } = {}) {
  let dev = dev0, r = startResult, t0 = startResult?.time ?? 0;
  const out = { calls: 0, accepted: 0, rejected: 0, factorizations: 0, warned: new Set(), landings: [], perCall: [] };
  const calls = merge ? merged(scenario.calls) : scenario.calls;
  // (the attempts are the whole chain's: each call is given what is left of them)
  let left = attempts ?? Infinity;
  for (const call of calls) {
    if (call.regrid) {
      const next = dev.regrid(call.regrid), carried = next.carry(r);
      if (!carried.ok) return { ...out, ok: false, reason: `carry before the call to ${call.to}: ${first(carried.reason)}` };
      dev = next; r = carried;
    }
    const a = dev.advance({
      ...(r && { from: r }), to: call.to, ...call.controls, ...(step ? { step: step(call, r) } : { rtol }),
      numerics: { ...numerics, ...(attempts && { maxAttempts: Math.max(1, left) }) }, ...(call.record && { record: { times: call.record } }),
      ...(maxStep && { maxStep: maxStep(t0, call.to) }),
    });
    out.calls++;
    const d = a.diagnostics ?? {};
    out.perCall.push({ to: call.to, accepted: d.accepted ?? 0 });
    left -= (d.accepted ?? 0) + (d.rejected ?? 0);
    t0 = call.to;
    out.accepted += d.accepted ?? 0; out.rejected += d.rejected ?? 0; out.factorizations += d.factorizations ?? 0;
    if (!a.ok) return { ...out, ok: false, reason: `call ${out.calls} of ${calls.length}, to ${call.to}: ${first(a.reason)}` };
    out.last = (a.warnings ?? []).map((w) => w.code);
    for (const code of out.last) out.warned.add(code);
    if (call.record) out.landings.push(a.trace);
    r = a;
  }
  return { ...out, ok: true, result: r, dev };
}

// --- what a result holds, in the promise's own terms: every potential row (thermal units), every
// store's amount (mol/m² of cross-section) with what a signed one's capacity is, each terminal's current
function readout(result) {
  const { model: base } = ownerOf(result), state = result.state, model = stateModel(base, state) ?? base, L = model.layout;
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  const ws = evaluate(model, state.u, state.uLo, Vhat, workspace(model));
  const pot = [];
  for (let k = 0; k < L.n; k++) if (L.kind[k] === 'phi' || L.kind[k] === 'level' || L.kind[k] === 'V') pot.push({ row: k, key: L.keys[k], kind: L.kind[k], value: state.u[k] + state.uLo[k] });
  const stores = [];
  for (const st of L.stores) {
    if (st.row < 0 && st.terminal < 0) continue;
    let slopes = 0;
    for (let k = 0; k < st.inputs.length; k++) slopes += Math.abs(ws.slopes[st.offset + k]);
    const stiff = st.terminal >= 0 || (st.law.signed && st.row >= 0 && st.row < L.n);
    stores.push({ id: st.id ?? String(st.index), amount: ws.amount[st.index], area: model.spec.grid.area[st.box] ?? 1, floor: stiff ? 64 * Number.EPSILON * slopes : 0, capacity: stiff && st.law.signed ? slopes : 0 });
  }
  const terminals = model.terminals.map((t, k) => ({ name: t.name, slot: L.terminalSlot[k], Vhat: Vhat[k], ...result.terminals[t.name] }));
  return { model, L, state, pot, stores, terminals, VT: model.VT };
}
// each potential's weight by P's own carried excursion: its largest motion since the promise began, the
// least over the terminals held at a voltage (the ground where none is), over 40 RT (advance's head)
function weights(P) {
  const { L, state } = P, ex = state.carried?.excursion, nT = L.terminalSlot.length, nRef = nT + 1;
  const w = new Float64Array(L.n).fill(1);
  if (!ex?.most || ex.most.length !== L.n * nRef) return { w, carried: false };
  const none = !L.terminalSlot.some((s) => s < 0), counts = Array.from({ length: nRef }, (_, t) => (t < nT ? L.terminalSlot[t] < 0 : none));
  const most = new Float64Array(L.n);
  for (let r = 0; r < L.n; r++) {
    let least = Infinity;
    for (let t = 0; t < nRef; t++) if (counts[t]) least = Math.min(least, ex.most[r * nRef + t]);
    most[r] = least;
    w[r] = Math.max(1, least / EXCURSION);
  }
  return { w, most, counts, carried: true };
}
// the motion of each potential between the promise's start and the end, by this file's own arithmetic:
// a lower bound of the peak advance carries (a carried peak under it is a bookkeeping fault)
function moved(start, P, counts) {
  if (!start || start.L.n !== P.L.n || !counts) return null;
  const { L } = P, nT = L.terminalSlot.length, out = new Float64Array(L.n);
  const Vof = (x, t) => (t === nT ? 0 : L.terminalSlot[t] >= 0 ? x.state.u[L.terminalSlot[t]] + x.state.uLo[L.terminalSlot[t]] : x.terminals[t].Vhat);
  for (const p of P.pot) {
    const r = p.row, d = p.value - (start.state.u[r] + start.state.uLo[r]);
    let least = Infinity;
    for (let t = 0; t <= nT; t++) if (counts[t]) least = Math.min(least, Math.abs(d - L.gauge[r] * (Vof(P, t) - Vof(start, t))));
    out[r] = least;
  }
  return out;
}

// --- the judgment
const SAID = { 'advance.state-error': ['potential', 'amount'], 'advance.gauss-fallback': ['potential', 'amount'], 'advance.unstable-rest': ['potential', 'amount', 'current', 'voltage'], 'advance.estimate-lost': ['current'], 'advance.current-unestimated': ['current'], 'advance.change-floor': ['amount'] };
const KINDS = ['potential', 'amount', 'current', 'voltage'];
// each promised quantity of P, the same quantity's values in the other runs, and each run's scale at its
// own rtol (rtols: P's, then the others'), by the head's words
function quantities(P, others, rtols, w) {
  const list = [], runs = [P, ...others];
  P.pot.forEach((p, j) => {
    list.push({ kind: p.kind === 'V' ? 'voltage' : 'potential', name: p.key, unit: 'RT', value: p.value, others: others.map((o) => o.pot[j].value), scales: rtols.map((x) => (x + ATOL) * w[p.row]), weight: w[p.row] });
  });
  P.stores.forEach((s, j) => {
    const size = Math.abs(others[0].stores[j].amount);
    list.push({ kind: 'amount', name: s.id, unit: 'mol/m²', value: s.amount, others: others.map((o) => o.stores[j].amount), scales: rtols.map((x) => AMOUNT_FLOOR * s.area + s.floor + Math.max(x * size, (x + ATOL) * s.capacity)) });
  });
  P.terminals.forEach((t, j) => {
    if (!Number.isFinite(t.current)) return;
    // (its passage through zero, where a run is in one: the head's Z, as that run's state carries it)
    const Z = runs.map((x) => { const pass = x.state.history?.passage; return pass ? Math.max(pass.L?.[j] ?? 0, x.state.time <= (pass.until?.[j] ?? -Infinity) ? pass.post?.[j] ?? 0 : 0) : 0; });
    const size = Math.abs(others[0].terminals[j].current);
    list.push({ kind: 'current', name: t.name, unit: 'A/m²', value: t.current, others: others.map((o) => o.terminals[j].current),
      scales: rtols.map((x, i) => x * Math.max(size, Z[i]) + CURRENT_ATOL + (runs[i].terminals[j].currentResolution ?? 0)), bound: others[0].terminals[j].currentResolution ?? 0, ...(Z[0] > size && { passage: Z[0] }) });
  });
  return list;
}
// a trace's landings: each terminal's current at each record time (and a floating V, where its weight is
// 1). A landing's passage through zero isn't in the trace but in the scale advance says it judged by
// (currentScale): where that is the larger it is taken, and said (byAdvance)
function landingQuantities(traces, rtols, P, w) {
  const list = [], [tP, ...tOthers] = traces;
  if (!tP) return list;
  tP.t.forEach((time, j) => {
    for (const t of P.terminals) {
      const of = (tr) => tr.terminals[t.name], size = Math.abs(of(tOthers[0]).current[j]);
      const own = rtols.map((x, i) => x * size + CURRENT_ATOL + (of(traces[i]).currentResolution?.[j] ?? 0));
      const said = traces.map((tr) => of(tr).currentScale?.[j] ?? 0);
      list.push({ kind: 'current', name: `${t.name} at t=${time}`, unit: 'A/m²', value: of(tP).current[j], others: tOthers.map((tr) => of(tr).current[j]), landing: true,
        scales: own.map((x, i) => Math.max(x, said[i])), bound: of(tOthers[0]).currentResolution?.[j] ?? 0, ...(said[0] > own[0] && { byAdvance: said[0] / own[0] }) });
      if (t.slot >= 0 && w[t.slot] === 1) list.push({ kind: 'voltage', name: `${t.name} at t=${time}`, unit: 'RT', value: of(tP).V[j] / P.VT, others: tOthers.map((tr) => of(tr).V[j] / P.VT), landing: true, scales: rtols.map((x) => x + ATOL), weight: 1 });
    }
  });
  return list;
}
function judge(list, said, twin = 0) {
  const worst = {}, findings = [];
  let loosened = 0;
  for (const q of list) {
    // (u: the references' disagreement, and what the reference says it can't resolve: q.bound, a current's
    // reported resolution in A, a rest's start's own error bound)
    const [a, b] = q.others, [s, sA, sB] = q.scales, error = Math.abs(q.value - a), u = Math.abs(a - b) + (q.bound ?? 0), ratio = error / s;
    if (q.byAdvance || q.passage) loosened++;
    const excused = said.has(q.kind);
    let verdict = 'kept';
    if (!(ratio <= FACTOR)) verdict = error - u > FACTOR * s ? 'breach' : 'unresolved';
    // (the pair test: two ok, unwarned runs further apart than three of both their scales)
    const pairs = [];
    if (q.truth) { /* (against an exact truth there is no second run to pair with) */ }
    else if (error > FACTOR * (s + sA)) pairs.push(`P, A ${(error / (s + sA)).toPrecision(3)}×`);
    if (!q.truth && Math.abs(q.value - b) > FACTOR * (s + sB)) pairs.push(`P, B ${(Math.abs(q.value - b) / (s + sB)).toPrecision(3)}×`);
    if (verdict === 'unresolved' && pairs.length) verdict = 'pair';
    const entry = { kind: q.kind, name: q.name, unit: q.unit, ratio, error, scale: s, u, P: q.value, A: a, B: b, verdict, ...(twin && { twin }), ...(q.weight > 1 && { weight: q.weight }), ...(q.passage > 0 && { passage: q.passage }), ...(q.byAdvance && { byAdvance: q.byAdvance }), ...(pairs.length && { pairs }), ...(q.landing && { landing: true }), ...(q.truth && { truth: true }) };
    const w = worst[q.kind];
    if (!w || !(ratio <= w.ratio)) worst[q.kind] = entry;
    if (verdict !== 'kept' && !excused) findings.push(entry);
    // (a twin against P itself: two runs at one rtol, each promised within 3·s of the truth)
    if (twin && !excused && q.first !== undefined && Math.abs(q.value - q.first) > 2 * FACTOR * s) findings.push({ ...entry, verdict: 'twins', ratio: Math.abs(q.value - q.first) / s, error: Math.abs(q.value - q.first), A: q.first, B: q.first, u: 0 });
    // (the references against each other: a breach at the references' own tolerances, with no P in it)
    if (!twin && !q.truth && Math.abs(a - b) > FACTOR * (sA + sB)) findings.push({ ...entry, verdict: 'reference pair', ratio: Math.abs(a - b) / (sA + sB), error: Math.abs(a - b), scale: sA + sB, name: `${q.name} (A against B)` });
  }
  return { worst, findings, loosened };
}

// --- Richardson: the scenario under fixed-step BDF2 on a doubling grid, each call [t0, t0 + T] in M steps
// of T/M, then each [T, 2T] in M, T = span·2^−K; at M, 2M and 4M, extrapolated at order 2 from the last
// two, its own error the change from the first two's extrapolation (advance-accuracy's reference). For a
// scenario whose controls are numbers (a waveform's knots would each need the grid restarted).
const RICH_K = 30, RICH_M = +flag('richardson-m', 32);
function richardsonFits(scenario) {
  return scenario.calls.length <= 4 && scenario.calls.every((c) => !c.regrid && !Object.values(c.controls).some((m) => Object.values(m).some((v) => typeof v === 'object')));
}
function richardsonRun(dev, startResult, scenario, M) {
  let r = startResult, t0 = startResult?.time ?? 0;
  for (const call of scenario.calls) {
    const span = call.to - t0;
    let Tk = span * 2 ** -RICH_K, at = t0;
    for (let k = 0; k <= RICH_K; k++) {
      const to = k === RICH_K ? call.to : t0 + Tk * (k === 0 ? 1 : 2 ** k), h = (to - at) / M;
      const a = dev.advance({ ...(r && { from: r }), to, ...call.controls, step: h, numerics: { maxAttempts: 4 * M + 64 } });
      if (!a.ok) return { ok: false, reason: `M=${M}, to ${to}: ${first(a.reason)}` };
      r = a; at = to;
    }
    t0 = call.to;
  }
  return { ok: true, result: r };
}
function richardsonJudge(dev, startResult, scenario, P, rtol, w) {
  const runs = [RICH_M, 2 * RICH_M, 4 * RICH_M].map((M) => richardsonRun(dev, startResult, scenario, M));
  const bad = runs.find((x) => !x.ok);
  if (bad) return { ok: false, reason: bad.reason };
  const [c, m, f] = runs.map((x) => readout(x.result)), ex = (a, b) => b + (b - a) / 3;
  const worst = {};
  for (const q of quantities(P, [c, m, f], [rtol, rtol, rtol, rtol], w)) {
    const [x, y, z] = q.others, ref = ex(y, z), own = Math.abs(ref - ex(x, y)), s = q.scales[0], ratio = Math.abs(q.value - ref) / s;
    const v = !(ratio <= FACTOR) ? (Math.abs(q.value - ref) - own > FACTOR * s ? 'breach' : 'unresolved') : 'kept';
    const e = { name: q.name, ratio, own: own / s, order: Math.abs((y - x) / (z - y)), verdict: v };
    if (!worst[q.kind] || ratio > worst[q.kind].ratio) worst[q.kind] = e;
  }
  return { ok: true, worst };
}

// a scenario with every time of it times f
function faster(scenario, f) {
  const wave = (v) => (v && typeof v === 'object' && Array.isArray(v.t) ? { ...v, t: v.t.map((t) => t * f) } : v);
  return { ...scenario, calls: scenario.calls.map((c) => ({ ...c, to: c.to * f, controls: Object.fromEntries(Object.entries(c.controls).map(([kd, m]) => [kd, Object.fromEntries(Object.entries(m).map(([name, v]) => [name, wave(v)]))])), ...(c.record && { record: c.record.map((t) => t * f) }) })) };
}

// --- one case
function runCase(family, k, verbose = false) {
  const out = { family, k };
  const made = caseOf(family, k);
  if (!made) return { ...out, verdict: 'no such case' };
  let dev;
  try { dev = compile(made.def); } catch (e) { return { ...out, verdict: 'unbuilt', note: `${e?.name ?? ''} ${first(e)}` }; }
  let drawn;
  try {
    drawn = made.fixed ? { rtol: made.fixed.rtol, scenario: structuredClone(made.fixed.scenario) } : drawScenario(family, made, rng(hash(`promise ${family}`) + k), dev);
    // (a tenth of the cases with a steady start become a rest, by a draw of its own stream so that no
    // other case moves: the start's controls held to the scenario's end)
    if (!made.fixed && drawn.scenario?.start && rng(hash(`promise rest ${family}`) + k).chance(0.1)) drawn.scenario = { kind: 'rest', start: drawn.scenario.start, calls: [{ to: drawn.scenario.calls.at(-1).to, controls: drawn.scenario.start }] };
  } catch (e) { return { ...out, verdict: 'unbuilt', note: `the drive: ${e?.name ?? ''} ${first(e)}` }; }
  const { rtol, numerics } = drawn;
  let scenario = drawn.scenario;
  out.rtol = rtol;
  if (numerics) out.numerics = numerics;
  if (drawn.refused) return { ...out, verdict: 'refused', note: drawn.refused };
  out.kind = scenario.kind; out.calls = scenario.calls.length; out.to = scenario.calls.at(-1).to;
  if (flag('def')) writeFileSync(flag('def'), JSON.stringify({ def: made.def, rtol, numerics, scenario }, null, 1));
  const body = () => {
    let start = null;
    if (scenario.start) {
      start = dev.solve(scenario.start);
      if (!start.ok) return { verdict: 'refused', note: `the start: ${first(start.reason)}` };
    }
    // (a step's work: from the start's state, or a cold start's own at a call of no length)
    const sized = start ?? dev.advance({ by: 0 });
    if (!sized.ok) return { verdict: 'refused', note: `the cold start: ${first(sized.reason)}` };
    // (a seed is a fixed case: run as written, never shortened, on ten times the budgets)
    const unit = 800 + sized.state.u.length ** 2 / dev.x.length, roomy = made.fixed ? 10 : 1;
    const P_ATTEMPTS = Math.round((roomy * P_WORK) / unit), REF_STEPS = Math.round((roomy * REF_WORK) / unit);
    out.size = { unknowns: sized.state.u.length, nodes: dev.x.length };
    out.factorizations = 0;
    // (a rest: the start's own controls held. Its truth is the start, within solve's own bound of the
    // steady state, state.errorBound; a start that carries none bounds nothing)
    const resting = scenario.kind === 'rest';
    if (resting && !(start.state.errorBound >= 0)) return { verdict: 'unjudged', note: "a rest from a start that carries no errorBound (solve's warning solve.unbounded)" };
    // P, its scenario shortened while it can't finish in its attempts or its reference wouldn't fit
    let p, gap;
    for (let shortened = 0; ; shortened++) {
      p = run(dev, start, scenario, rtol, { attempts: P_ATTEMPTS, numerics });
      out.steps = { P: p.accepted }; out.factorizations += p.factorizations;
      const spent = !p.ok && /step budget exhausted/.test(p.reason);
      if (!p.ok && !spent) return { verdict: 'refused', note: first(p.reason) };
      // (steps go as rtol^(−1/2), so A is predicted √gap times P's: the gap is GAP where that fits
      // REF_STEPS, less where it must be, GAP_LEAST at least)
      gap = !p.ok ? 0 : resting ? GAP : Math.min(GAP, (REF_STEPS / Math.max(1, p.accepted)) ** 2, rtol / REF_FLOOR);
      if (gap >= GAP_LEAST) break;
      if (shortened === SHORTENINGS || made.fixed) return spent ? { verdict: 'refused', note: first(p.reason) } : { verdict: 'unjudged', note: `reference too costly: P took ${p.accepted} steps, a reference at rtol/${GAP_LEAST} about ${Math.round(p.accepted * Math.sqrt(GAP_LEAST))} (the budget ${REF_STEPS} steps of ${out.size.unknowns} unknowns on ${out.size.nodes} nodes)` };
      scenario = faster(scenario, SHORTER);
      out.shortened = shortened + 1; out.to = scenario.calls.at(-1).to;
    }
    if (flag('def')) writeFileSync(flag('def'), JSON.stringify({ def: made.def, rtol, numerics, scenario }, null, 1));
    out.warned = [...p.warned];
    // the references, their chains merged: A at rtol/gap, B at rtol/√gap; a rest's is its start
    const refSaid = new Set();
    let rtols, A, B, refs;
    if (resting) {
      A = B = readout(start); rtols = [rtol, rtol, rtol]; refs = [{ landings: [] }, { landings: [] }];
      out.reference = { rest: true, errorBound: start.state.errorBound };
    } else {
      const rA = rtol / gap, rB = rtol / Math.sqrt(gap), refCalls = merged(scenario.calls).length;
      out.reference = { rA, rB, calls: refCalls };
      // (each reference's steps no longer than a fraction of P's mean step over the same stretch of the chain)
      const stepsIn = (t0, t1) => Math.max(1, p.perCall.filter((c) => c.to > t0 && c.to <= t1).reduce((t, c) => t + c.accepted, 0));
      const capped = (finer) => (t0, t1) => (t1 - t0) / (finer * stepsIn(t0, t1));
      refs = [[rA, FINER * Math.sqrt(gap)], [rB, FINER * gap ** 0.25]].map(([x, finer]) => run(dev, start, scenario, x, { merge: true, attempts: 3 * REF_STEPS, maxStep: capped(finer) }));
      out.steps.A = refs[0].accepted; out.steps.B = refs[1].accepted; out.factorizations += refs[0].factorizations + refs[1].factorizations;
      // (a reference that says something of its own state or currents is no reference for those)
      for (const [j, x] of refs.entries()) {
        if (!x.ok) return { verdict: 'unjudged', note: `reference ${'AB'[j]} (rtol ${[rA, rB][j].toExponential(1)}) refused: ${first(x.reason)}` };
        for (const c of x.last) for (const kd of SAID[c] ?? []) refSaid.add(kd);
      }
      if (!(refs[0].accepted >= 2 * p.accepted)) return { verdict: 'unjudged', note: `reference A took ${refs[0].accepted} steps to P's ${p.accepted}: no finer, and a comparison that couldn't disagree` };
      if (refSaid.has('potential')) return { verdict: 'unjudged', note: `a reference (rtol ${rA.toExponential(1)}, ${rB.toExponential(1)}) warned of its own state: ${[...new Set(refs.flatMap((x) => x.last))].filter((c) => SAID[c]).join(', ')}` };
      rtols = [rtol, rA, rB];
      A = readout(refs[0].result); B = readout(refs[1].result);
    }
    // (against a rest's start: no second run's scale, and what the start can't say of the steady state, solve's
    // bound on every potential, four of it on an amount relative to itself, and of a current solve's own
    // reading, 1e-6 of it and 0.1 nA/m², stress2's)
    const truth = (q) => {
      if (!resting) return q;
      const eb = start.state.errorBound, size = Math.abs(q.others[0]);
      return { ...q, truth: true, scales: [q.scales[0], 0, 0], bound: q.kind === 'amount' ? 4 * eb * size : q.kind === 'current' ? 1e-6 * size + 1e-10 : eb };
    };
    // P and its twins, each judged against the references, a twin against P too (a twin refused where P
    // wasn't is noted beside the case)
    const ps = [{ x: p, twin: 0 }];
    if (start) for (let j = 1; j <= TWINS; j++) {
      const t = run(dev, twinOf(start, j), scenario, rtol, { attempts: P_ATTEMPTS, numerics });
      out.factorizations += t.factorizations;
      if (t.ok) ps.push({ x: t, twin: j });
      else (out.twinsRefused ??= []).push(`twin ${j}: ${first(t.reason)}`);
    }
    out.twins = ps.length - 1;
    const all = [], worst = {};
    let P0, W0, list0;
    for (const { x, twin } of ps) {
      const P = readout(x.result);
      if (P.L.n !== A.L.n || P.L.n !== B.L.n) return { verdict: 'unjudged', note: 'the runs ended on different layouts' };
      const W = weights(P);
      // what the last call said: a state said to be past its promise isn't judged as one within it
      const said = new Set(x.last.flatMap((c) => SAID[c] ?? []));
      const list = quantities(P, [A, B], rtols, W.w).filter((q) => !refSaid.has(q.kind)).map(truth);
      x.landings.forEach((tr, j) => list.push(...landingQuantities([tr, refs[0].landings[j], refs[1].landings[j]], rtols, P, W.w).filter((q) => !refSaid.has(q.kind))));
      if (twin) list.forEach((q, i) => { if (list0[i]?.name === q.name) q.first = list0[i].value; });
      else {
        P0 = P; W0 = W; list0 = list;
        // (the judge's own break, --plant: one quantity of a kind moved ten scales and the references'
        // disagreement off, which a judge that can fail calls a breach)
        const planted = flag('plant') && list.find((q) => (flag('plant') === 'landing' ? q.landing && q.kind === 'current' : q.kind === flag('plant') && !q.landing));
        if (planted) planted.value = planted.others[0] + 10 * planted.scales[0] + 2 * Math.abs(planted.others[0] - planted.others[1]);
        // the scale against advance's own, at the row or store its end judgment names as its worst: two
        // readings of the head's words (a store's is rtol of P's own amount there, of A's here)
        const st = x.result.diagnostics?.currentPromise?.state, mine = st && list.find((q) => q.name === (st.row ?? st.store) && !q.landing);
        if (mine && st.scale > 0) out.scaleCheck = { name: mine.name, mine: mine.scales[0], advance: st.scale, ok: Math.abs(mine.scales[0] / st.scale - 1) <= (st.row !== undefined ? 1e-9 : 10 * rtol + 1e-9) };
        out.judged = Object.fromEntries(KINDS.map((kd) => [kd, list.filter((q) => q.kind === kd).length]));
        out.landings = list.filter((q) => q.landing).length;
        out.said = x.last.filter((c) => SAID[c]);
        out.earlier = [...x.warned].filter((c) => SAID[c] && !x.last.includes(c));
        // (the carried peak can't be under the motion from the start to the end, which this file measures
        // itself: checked row by row where it would loosen a scale, to a thousandth of the weight. A carry
        // maps the start onto another grid and back, so the two differ by its interpolation, 1e-5 of them)
        const own = moved(start && readout(start), P, W.counts);
        if (own && W.carried) for (const q of P.pot) if (Math.max(1, W.most[q.row] / EXCURSION) < Math.max(1, own[q.row] / EXCURSION) * (1 - 1e-3)) { all.push({ kind: 'potential', verdict: 'excursion', name: q.key, ratio: own[q.row] / W.most[q.row], error: own[q.row], scale: W.most[q.row], u: 0, P: W.most[q.row], A: own[q.row], B: own[q.row], unit: 'RT (the carried peak, under the motion from the start to the end)' }); break; }
        if (W.carried) out.loosest = Math.max(...P.pot.map((q) => W.w[q.row]));
      }
      const j = judge(list, said, twin);
      all.push(...j.findings);
      if (!twin) out.loosened = j.loosened;
      for (const [kd, e] of Object.entries(j.worst)) if (!worst[kd] || !(e.ratio <= worst[kd].ratio)) worst[kd] = e;
    }
    out.worst = Object.fromEntries(Object.entries(worst).map(([kd, e]) => [kd, { name: e.name, ratio: e.ratio, u: e.u / e.scale, ...(e.twin && { twin: e.twin }), ...(e.weight && { weight: e.weight }), ...(e.passage && { passage: e.passage }), ...(e.byAdvance && { byAdvance: e.byAdvance }) }]));
    if (refSaid.size) out.unjudgedKinds = [...refSaid];
    // one finding per kind of quantity and verdict: the worst, and how many quantities (over P and its twins) share it
    const groups = new Map();
    for (const f of all) {
      const key = `${f.kind}|${f.verdict}`, g = groups.get(key);
      if (!g) groups.set(key, { ...f, count: 1 });
      else { const n = g.count + 1; groups.set(key, { ...(f.ratio > g.ratio ? f : g), count: n }); }
    }
    const findings = [...groups.values()];
    out.findings = findings;
    const breaches = findings.filter((f) => f.verdict !== 'unresolved');
    if (richMode && (richMode === 'all' || breaches.length) && richardsonFits(scenario)) {
      try { out.richardson = richardsonJudge(dev, start, scenario, P0, rtol, W0.w); } catch (e) { out.richardson = { ok: false, reason: `threw: ${first(e)}` }; }
    }
    if (verbose) out.detail = { P: p, refs, scenario, params: made.params };
    if (breaches.length) return { verdict: 'breach' };
    if (findings.length) return { verdict: 'unresolved' };
    return { verdict: out.said.length ? 'said' : 'kept' };
  };
  const t = performance.now();
  let res;
  try { res = body(); } catch (e) { res = { verdict: 'threw', note: `${e?.name ?? ''} ${first(e)}` }; }
  out.ms = Math.round(performance.now() - t);
  return { ...out, ...res };
}

// --- run (with --jobs J, a pool of J persistent child processes taking one case at a time, longest
// first by bench2/promise-weights.json; merged in canonical order: stress2's pool)
const names = onlyFamily ? [onlyFamily] : Object.keys(families);
if (onlyFamily && !(onlyFamily in families)) throw new Error(`no family '${onlyFamily}' (known: ${Object.keys(families).join(', ')})`);
const count = (family) => (family === 'seed' ? SEEDS.length : N);
const jobs = Math.max(1, +flag('jobs', 1)), worker = argv.includes('--worker');
const pass = ['--tree', '--richardson', '--richardson-m'].flatMap((f) => { const k = argv.indexOf(f); return k < 0 ? [] : f === '--richardson' ? (argv[k + 1] === 'all' ? [f, 'all'] : [f]) : [f, argv[k + 1]]; });
const shard = (() => {
  const m = /^(\d+)\/(\d+)$/.exec(flag('shard', '1/1'));
  if (!m || +m[1] < 1 || +m[1] > +m[2]) throw new RangeError(`--shard takes k/n with 1 ≤ k ≤ n, got ${flag('shard')}`);
  return { k: +m[1] - 1, n: +m[2] };
})();
const t0 = performance.now();
if (worker) {
  const { createInterface } = await import('node:readline');
  for await (const line of createInterface({ input: process.stdin, crlfDelay: Infinity })) {
    if (!line) continue;
    const { idx, family, k } = JSON.parse(line);
    process.stdout.write(`${JSON.stringify({ idx, res: runCase(family, k) })}\n`);
  }
  process.exit(0);
}
const tasks = [];
for (const family of names) {
  const ks = onlyCase === undefined ? Array.from({ length: count(family) }, (_, k) => k) : [onlyCase];
  for (const k of ks) tasks.push({ family, k });
}
// (a shard is every n-th case of the canonical list, so each takes its share of every family)
const mine = tasks.filter((_, j) => j % shard.n === shard.k).map((x, idx) => ({ ...x, idx }));
const results = new Array(mine.length);
if (argv.includes('--list')) {
  console.log(mine.map((x) => `${x.family} ${x.k}`).join('\n'));
  process.exit(0);
}
if (jobs > 1 && onlyCase === undefined) {
  const { spawn } = await import('node:child_process');
  const { createInterface } = await import('node:readline');
  let weights = {};
  try { weights = JSON.parse(readFileSync(new URL('./promise-weights.json', import.meta.url), 'utf8')); } catch {}
  const vals = Object.values(weights).filter((v) => Number.isFinite(v) && v > 0);
  const mean = vals.length ? vals.reduce((a, b) => a + b, 0) / vals.length : 1;
  const weigh = (x) => { const w = weights[`${x.family} ${x.k}`]; return Number.isFinite(w) && w > 0 ? w : mean; };
  const queue = [...mine].sort((a, b) => weigh(b) - weigh(a) || a.idx - b.idx);
  let next = 0;
  const runWorker = () => new Promise((done, fail) => {
    const p = spawn(process.execPath, [new URL(import.meta.url).pathname, '--worker', ...pass], { stdio: ['pipe', 'pipe', 'inherit'] });
    const rl = createInterface({ input: p.stdout, crlfDelay: Infinity });
    let pending = null, failed = false;
    const dispatch = () => {
      if (next >= queue.length) { pending = null; p.stdin.end(); return; }
      pending = queue[next++];
      p.stdin.write(`${JSON.stringify({ idx: pending.idx, family: pending.family, k: pending.k })}\n`);
    };
    rl.on('line', (line) => {
      if (!line || failed) return;
      const { idx, res } = JSON.parse(line);
      results[idx] = res;
      dispatch();
    });
    p.on('error', (err) => { failed = true; fail(err); });
    p.on('close', (code) => {
      if (failed) return;
      if (code !== 0 || pending !== null) fail(new Error(`worker exited ${code}${pending ? ` on ${pending.family} ${pending.k}` : ''}`));
      else done();
    });
    dispatch();
  });
  await Promise.all(Array.from({ length: Math.min(jobs, mine.length) }, runWorker));
} else {
  for (const x of mine) results[x.idx] = runCase(x.family, x.k, onlyCase !== undefined);
}

// --- the report
const e3 = (x) => (Number.isFinite(x) ? Number(x).toPrecision(3) : String(x));
const rerun = (c) => `node bench2/promise.js ${c.family} ${c.k}${flag('tree') ? ` --tree ${flag('tree')}` : ''}`;
const line = (c, f) => `${c.family} ${c.k} · ${f.kind}: ${f.verdict}, ${f.name} ${e3(f.ratio)}× its scale (error ${e3(f.error)} of ${e3(f.scale)} ${f.unit}; P${f.twin ? `'s twin ${f.twin}` : ''} ${f.P}, ${f.verdict === 'twins' ? `P itself ${f.A}` : `A ${f.A}, B ${f.B}; ${f.truth ? `A the start itself, sure to ${e3(f.u / f.scale)}× by solve's bound` : `the references ${e3(f.u / f.scale)}× apart${f.kind === 'current' ? ' (A\'s resolution counted)' : ''}`}`}${f.pairs && f.verdict !== 'twins' ? `; pair ${f.pairs.join(', ')}` : ''}${f.weight ? `; weight ${e3(f.weight)}` : ''}${f.passage ? `; in a passage through zero of ${e3(f.passage)}` : ''}${f.byAdvance ? `; by advance's own landing scale, ${e3(f.byAdvance)}× the plain one` : ''}; ${f.count} such over P and ${c.twins} twin${c.twins === 1 ? '' : 's'}) [${c.kind}, ${c.calls} call${c.calls > 1 ? 's' : ''} to ${e3(c.to)} s${c.shortened ? ` (shortened ${c.shortened}×)` : ''}, rtol ${c.rtol.toExponential(2)}${c.numerics ? `, ${Object.entries(c.numerics).map(([k, v]) => `${k} '${v}'`).join(', ')}` : ''}${c.earlier?.length ? `; an earlier call said ${c.earlier.join(', ')}` : ''}]`;
// (--out f: every case's record, beside the report)
if (flag('out')) writeFileSync(flag('out'), JSON.stringify(results.map(({ detail, ...rest }) => rest)));
if (argv.includes('--json')) {
  console.log(JSON.stringify(results.map(({ detail, ...rest }) => rest)));
  process.exit(0);
}
if (onlyCase !== undefined) {
  for (const c of results) {
    const { detail, ...rest } = c;
    if (detail) {
      console.log(`${c.family} ${c.k}: ${JSON.stringify(detail.params)}`);
      const sc = detail.scenario, shown = sc.calls.length > 6 ? [...sc.calls.slice(0, 2), `… ${sc.calls.length - 4} more …`, ...sc.calls.slice(-2)] : sc.calls;
      console.log(`scenario (rtol ${c.rtol}): ${JSON.stringify({ ...sc, calls: shown })}`);
      const d = (x) => `${x.calls} call${x.calls > 1 ? 's' : ''}, ${x.accepted} steps (${x.rejected} rejected), ${x.factorizations} factorizations${x.warned.size ? `, warned ${[...x.warned].join(', ')}` : ''}`;
      console.log(c.reference.rest ? `P: ${d(detail.P)}\n(a rest: judged against its start, within solve's bound ${c.reference.errorBound} RT)` : `P: ${d(detail.P)}\nA (rtol ${c.reference.rA.toExponential(2)}): ${d(detail.refs[0])}\nB (rtol ${c.reference.rB.toExponential(2)}): ${d(detail.refs[1])}`);
    }
    console.log(JSON.stringify(rest, null, 1));
  }
}
const BUCKETS = ['kept', 'said', 'breach', 'unresolved', 'unjudged', 'refused', 'unbuilt', 'threw'];
const tally = {};
for (const c of results) {
  const key = `${c.family}: ${c.kind ?? 'no drive'}`;
  tally[key] ??= Object.fromEntries([['of', 0], ...BUCKETS.map((b) => [b, 0])]);
  tally[key].of++;
  tally[key][c.verdict] = (tally[key][c.verdict] ?? 0) + 1;
}
const breaches = [], unresolved = [], notes = [];
for (const c of results) {
  for (const f of c.findings ?? []) (f.verdict === 'unresolved' ? unresolved : breaches).push(line(c, f));
  if (['unjudged', 'refused', 'unbuilt', 'threw'].includes(c.verdict)) notes.push(`${c.family} ${c.k} · ${c.verdict}: ${c.note}`);
}
const ms = performance.now() - t0;
const width = Math.max(...Object.keys(tally).map((s) => s.length));
console.log(`${''.padEnd(width)}  ${BUCKETS.map((b) => b.padStart(10)).join('')}        of`);
for (const [key, v] of Object.entries(tally)) console.log(`${key.padEnd(width)}  ${BUCKETS.map((b) => String(v[b] || '·').padStart(10)).join('')}  ${String(v.of).padStart(8)}`);
const sum = Object.fromEntries(['of', ...BUCKETS].map((b) => [b, Object.values(tally).reduce((t, v) => t + (v[b] ?? 0), 0)]));
// (what was judged: the quantities of the cases that reached a judgment, and the worst kept ratio of each kind)
const reached = results.filter((c) => c.judged);
const judgedCount = Object.fromEntries(KINDS.map((kd) => [kd, reached.reduce((t, c) => t + c.judged[kd], 0)]));
const worstKept = Object.fromEntries(KINDS.map((kd) => {
  let w = null;
  for (const c of reached) if (c.verdict === 'kept' && c.worst[kd] && (!w || c.worst[kd].ratio > w.ratio)) w = { ...c.worst[kd], at: `${c.family} ${c.k}` };
  return [kd, w];
}));
console.log(`\n${sum.of} cases: ${sum.kept} kept, ${sum.said} said (a warning names what is past the promise), ${sum.breach} with a breach, ${sum.unresolved} unresolved, ${sum.unjudged + sum.refused + sum.unbuilt + sum.threw} not judged (${sum.unjudged} without a reference, ${sum.refused} refused, ${sum.unbuilt} unbuilt, ${sum.threw} threw); ${(ms / 1000).toFixed(1)} s${shard.n > 1 ? `, shard ${shard.k + 1}/${shard.n}` : ''}`);
const loosened = reached.reduce((t, c) => t + (c.loosened ?? 0), 0);
console.log(`Judged in ${reached.length} cases: ${KINDS.map((kd) => `${judgedCount[kd]} ${kd}s`).join(', ')}${loosened ? ` (${loosened} of the currents against a passage through zero's size, as advance carries or says it)` : ''}. The worst kept: ${KINDS.map((kd) => (worstKept[kd] ? `${kd} ${e3(worstKept[kd].ratio)}× (${worstKept[kd].at})` : `${kd} none`)).join(', ')}.`);
// (this file's scales against advance's own, wherever a judged case's end judgment named a row or a store)
const checkedScales = reached.filter((c) => c.scaleCheck), offScales = checkedScales.filter((c) => !c.scaleCheck.ok);
const loose = reached.filter((c) => c.loosest > 1);
console.log(`Potentials weighed by an excursion past ${EXCURSION} RT: in ${loose.length} of ${reached.length} cases${loose.length ? ` (the loosest ${e3(Math.max(...loose.map((c) => c.loosest)))}×)` : ''}.`);
console.log(`Scales against advance's own judgment (its worst row or store): ${checkedScales.length - offScales.length} of ${checkedScales.length} agree${offScales.length ? `; not: ${offScales.map((c) => `${c.family} ${c.k} ${c.scaleCheck.name} ${e3(c.scaleCheck.mine)} here, ${e3(c.scaleCheck.advance)} advance's`).join('; ')}` : ''}.`);
if (breaches.length) console.log(`\nBreaches (an ok, unwarned result outside its promise; rerun one with: ${rerun({ family: '<family>', k: '<case>' })}):\n  ${breaches.join('\n  ')}`);
if (unresolved.length) console.log(`\nUnresolved (over 3× by a reference that disagrees with its own check by as much):\n  ${unresolved.join('\n  ')}`);
if (argv.includes('--notes') && notes.length) console.log(`\nNot judged:\n  ${notes.join('\n  ')}`);
const rich = results.filter((c) => c.richardson);
if (rich.length) {
  console.log('\nRichardson (fixed-step BDF2 on a doubling grid, extrapolated; ratio to P\'s scale, its own error in the same units, the order its last two differences show):');
  for (const c of rich) console.log(`  ${c.family} ${c.k}: ${c.richardson.ok ? KINDS.filter((kd) => c.richardson.worst[kd]).map((kd) => { const x = c.richardson.worst[kd]; return `${kd} ${e3(x.ratio)}× (own ${e3(x.own)}, differences ${e3(x.order)}:1, ${x.verdict}) at ${x.name}`; }).join('; ') : `no reference: ${c.richardson.reason}`}`);
}
// A family in which nothing reaches a judgment proves nothing, and a summary would keep it quiet: refused
// on a whole run under --check and --save alike (stress2's rule for a family that builds nothing).
const whole = onlyCase === undefined && shard.n === 1;
const dead = whole && (checking || save) ? names.filter((f) => !results.some((c) => c.family === f && c.judged)).map((f) => `${f} (0 of ${count(f)} judged)`) : [];
if (dead.length) {
  console.log(`\nFamilies in which no case reached a judgment: ${dead.join('; ')}`);
  process.exitCode = 1;
}
// A breach is known by its case and the kind of quantity (its numbers may move, and which test convicts it).
const keyOf = (s) => s.slice(0, s.indexOf(': ', s.indexOf(' · ')));
if (checking) {
  const known = new Set(saved.breaches.map(keyOf)), now = new Set(breaches.map(keyOf));
  const ran = (s) => { const [fam, k] = s.split(' '); return mine.some((x) => x.family === fam && x.k === +k); };
  const fresh = breaches.filter((s) => !known.has(keyOf(s))), fixed = saved.breaches.filter((s) => ran(s) && !now.has(keyOf(s)));
  if (fixed.length) console.log(`\nKept now, a breach in bench2/promise.json (save the summary): ${[...new Set(fixed.map(keyOf))].join('; ')}`);
  if (fresh.length) {
    console.log(`\nNew breaches against bench2/promise.json:\n  ${fresh.join('\n  ')}`);
    process.exitCode = 1;
  } else console.log("\nNo breaches beyond bench2/promise.json's.");
}
if (save && dead.length) console.log('Not saved: a family above reaches no judgment.');
else if (save) {
  if (!whole) throw new Error('--save takes a whole run (no case, no shard)');
  writeFileSync(new URL('./promise.json', import.meta.url), JSON.stringify({ n: N, tally, judged: judgedCount, breaches, unresolved }, null, 2) + '\n');
  writeFileSync(new URL('./promise-weights.json', import.meta.url), JSON.stringify(Object.fromEntries(results.map((c) => [`${c.family} ${c.k}`, c.ms]).sort((a, b) => b[1] - a[1])), null, 1) + '\n');
  console.log('Saved bench2/promise.json and bench2/promise-weights.json');
}
