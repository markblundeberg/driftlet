// Work counters for driftlet 2.0's five drivers (src), as 1.x's bench/bench.js was for 1.x.
//
//   npm run bench               run, and compare with bench/baseline.json
//   npm run bench -- --save     run, and write the results as the new baseline
//   npm run bench -- --check    run, and exit non-zero if any counter got worse (for CI)
//   npm run bench -- --only <text>   only the cases whose name contains it
//
// Each case runs one driver on one device from a fixed state and records deterministic counters:
// the operator's (src/operator.js operatorWork: factorizations, solves, refinement steps, actions,
// and the factorizations' block work Σ m³), and the driver's own (Newton iterations, accepted and
// rejected steps, Arnoldi steps, contour attempts, branch points and corrector steps). They are the
// same on every machine, so they're what CI checks: a counter more than MARGIN above its baseline
// fails --check (a counter that wasn't in the baseline, or a case that refused, also fails). One
// below is reported as improved, so the baseline is re-saved deliberately, in the same commit as
// the change, and the diff shows the effect. Wall time (best of the runs) is recorded and reported,
// never compared: it's the saving machine's.

import { readFileSync, writeFileSync } from 'node:fs';
import { cpus } from 'node:os';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { advance } from '../src/advance.js';
import { impedance } from '../src/impedance.js';
import { stability } from '../src/stability.js';
import { branch } from '../src/branch.js';
import { solution } from '../src/readout.js';
import { operatorWork, resetOperatorWork } from '../src/operator.js';
import * as fx from '../test/slice-fixtures.js';
import * as sf from '../test/stability-fixtures.js';
import { feSpec } from '../test/electrode-fixtures.js';
import * as df from '../test/diffuse-fixtures.js';
import { cvCell, sweep } from '../test/cv-fixtures.js';
import { compile as compileDevice } from '../src/index.js';
import { semiconductor, ohmic, units } from '../src/kit.js';

// (2%: above the cross-platform rounding of a counter in the thousands, below one extra
// factorization in the smallest case's six)
const MARGIN = 0.02;
const argv = process.argv.slice(2), args = new Set(argv);
const only = argv.includes('--only') ? argv[argv.indexOf('--only') + 1] : null;
const baselineUrl = new URL('./baseline.json', import.meta.url);

// --- devices: the slice's, the electrode cell, and the drives
const drive = (def, side, c) => ({ ...def, contacts: { ...def.contacts, [side]: { ...def.contacts[side], V: undefined, ...c } } });
const steadyState = (m, controls = {}) => {
  const s = solve(m, null, controls);
  if (!s.ok) throw new Error(`the setup's solve refused: ${s.reason}`);
  return s.state;
};
// the current a device carries at a voltage, for its held-current twin
const currentAt = (def, side, V) => {
  const m = compile(def);
  return solution(m, steadyState(m, { V: { [side]: V } })).terminals[side].current;
};
const devices = [
  // name, definition, the terminal driven, its drive and a small step from it, advance's span
  { name: 'resistor', def: () => fx.resistor({ V: 0.01 }), side: 'right', kind: 'V', at: 0.01, step: 0.02, span: 1e-11 },
  { name: 'diode 0.3 V', def: () => fx.diode({ Va: 0.3 }), side: 'left', kind: 'V', at: 0.3, step: 0.32, span: 1e-7 },
  { name: 'diode −1 V', def: () => fx.diode({ Va: -1 }), side: 'left', kind: 'V', at: -1, step: -1.1, span: 1e-7 },
  { name: 'open base 0.2 V', def: () => sf.openBase(), side: 'right', kind: 'V', at: 0.2, step: 0.21, span: 1e-6 },
  { name: 'MOS 0.8 V', def: () => sf.mos(0.8), side: 'right', kind: 'V', at: 0.8, step: 0.85, span: 1e-6 },
  { name: 'salt cell 0.1 V', def: () => fx.salt({ V: 0.1 }), side: 'right', kind: 'V', at: 0.1, step: 0.11, span: 1e-6 },
  { name: 'isomer film 0.1 V', def: () => fx.isomers({ V: 0.1 }), side: 'right', kind: 'V', at: 0.1, step: 0.11, span: 1e-3 },
  { name: 'charged well B = 12, 0.2 V', def: () => fx.chargedWell(12), side: 'right', kind: 'V', at: 0.2, step: 0.21, span: 1e-6 },
  { name: 'Fe³⁺/Fe²⁺ cell at I = 0', def: () => feSpec({ I: 0 }), side: 'right', kind: 'I', at: 0, step: -10, span: 1e-6 },
  { name: 'diode held at its 0.3 V current', def: () => drive(fx.diode(), 'left', { I: currentAt(fx.diode(), 'left', 0.3) }), side: 'left', kind: 'I',
    at: () => currentAt(fx.diode(), 'left', 0.3), step: () => 1.1 * currentAt(fx.diode(), 'left', 0.3), span: 1e-7 },
  { name: 'diode held at its −1 V current', def: () => drive(fx.diode(), 'left', { I: currentAt(fx.diode(), 'left', -1) }), side: 'left', kind: 'I',
    at: () => currentAt(fx.diode(), 'left', -1), step: () => 1.01 * currentAt(fx.diode(), 'left', -1), span: 100 },
  { name: 'diode 0.3 V behind 1e-3 Ω·m²', def: () => drive(fx.diode(), 'left', { V: 0.3, R: 1e-3 }), side: 'left', kind: 'V', at: 0.3, step: 0.32, span: 1e-7 },
];
const value = (x) => (typeof x === 'function' ? x() : x);
const controlsFor = (d, x) => (d.kind === 'I' ? { I: { [d.side]: x } } : { V: { [d.side]: x } });

// --- cases: every driver on every device, plus contour on one small device and branch's sweeps
const cases = [];
for (const d of devices) {
  const setup = () => { const m = compile(d.def()); const at = value(d.at), step = value(d.step); return { m, s: steadyState(m, controlsFor(d, at)), at, step }; };
  cases.push(
    { name: `${d.name}: solve cold`, setup, run: ({ m, at }) => solve(m, null, controlsFor(d, at)) },
    { name: `${d.name}: solve warm, a step of the drive`, setup, run: ({ m, s, step }) => solve(m, s, controlsFor(d, step)) },
    { name: `${d.name}: advance adaptive`, setup, run: ({ m, s, step }) => advance(m, { ...s, time: 0 }, controlsFor(d, step), { t1: d.span }) },
    { name: `${d.name}: advance fixed, 20 steps`, setup, run: ({ m, s, step }) => advance(m, { ...s, time: 0 }, controlsFor(d, step), { t1: d.span, step: d.span / 20 }) },
    { name: `${d.name}: impedance, 1 … 1e9 rad/s`, setup, run: ({ m, s }) => impedance(m, s, { terminals: [d.side], omegas: Array.from({ length: 10 }, (_, k) => 10 ** k) }) },
    { name: `${d.name}: stability`, setup, run: ({ m, s }) => stability(m, s, {}) },
  );
}
const branchCases = [
  { name: 'diode 0 → 0.5 V', def: () => fx.diode(), terminal: 'left', to: 0.5 },
  { name: 'salt cell 0 → 0.3 V', def: () => fx.salt({ V: 0 }), terminal: 'right', to: 0.3 },
  { name: 'diode in its current, rest → its −1 V current', def: () => drive(fx.diode(), 'left', { I: 0 }), terminal: 'left', to: () => currentAt(fx.diode(), 'left', -1) },
  { name: 'diode 0 → 0.4 V, marked', def: () => fx.diode(), terminal: 'left', to: 0.4, stability: true },
];
for (const b of branchCases) {
  cases.push({ name: `branch: ${b.name}`, setup: () => { const m = compile(b.def()); return { m, s: steadyState(m) }; },
    run: ({ m, s }) => branch(m, s, { terminal: b.terminal, to: value(b.to), stability: b.stability ?? false }) });
}
// an ε = 0 device at detailed balance, where stability's 'stable' needs the storage form's inertia (as on the
// MOS, salt and isomer cases: their 'inertia' counter)
cases.push({ name: 'ε = 0 salt cell, analytic layers, 0.1 V: stability', setup: () => { const m = compile(df.saltCell({ V: 0.1 })); return { m, s: steadyState(m) }; }, run: ({ m, s }) => stability(m, s) });
cases.push({ name: 'isomer film 0.1 V: stability, contour', setup: () => { const m = compile(fx.isomers({ V: 0.1 })); return { m, s: steadyState(m) }; }, run: ({ m, s }) => stability(m, s, { contour: true }) });
// a demo's frame-shaped calls (2.0/frame-speed): the redox page's CV paced at 2 mV a frame, recorded every
// mV, from a state mid-sweep (its waveform linear between its knots, as the facade's: linearDrive), and the
// pn page's slider, one 10 mV step solved warm and its profiles read
cases.push({ name: 'Fe CV at 0.1 V/s: ten paced frames, 2 mV each, recorded every mV, promise: false', runs: 1,
  setup: () => {
    const m = compile(cvCell()), sw = sweep(0.1), at = { breakpoints: sw.breakpoints, promise: false, linearDrive: true };
    const mid = advance(m, steadyState(m, { V: { left: sw.from } }), sw.drive, { t1: 2, ...at });
    if (!mid.ok) throw new Error(`the sweep to 2 s refused: ${mid.reason}`);
    return { m, sw, at, s: mid.state };
  },
  run: ({ m, sw, at, s }) => {
    const total = { iterations: 0, accepted: 0, rejected: 0 };
    let r = { ok: true, state: s };
    for (let k = 0; k < 10 && r.ok; k++) {
      r = advance(m, r.state, sw.drive, { t1: r.state.time + 0.02, record: { every: 0.01 }, ...at });
      for (const key of Object.keys(total)) total[key] += r.diagnostics[key] ?? 0;
    }
    return { ok: r.ok, reason: r.reason, diagnostics: total };
  } });
cases.push({ name: 'pn diode (258 nodes): a slider step, 0.3 → 0.31 V warm, its profiles read', setup: () => {
  const um = 1e-6, NA = units.perCm3(1e16), dev = compileDevice({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1.5 * um, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1.5 * um, acceptors: NA }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (1e-6 * NA) } }], grid: { hmin: units.nm(0.5), hmax: units.nm(15) } });
  return { dev, r: dev.solve({ V: { right: 0.3 } }) };
}, run: ({ dev, r }) => { const s = dev.solve({ from: r, V: { right: 0.31 } }); void [s.phi, s.V, s.c, s.terminals.right.current]; return s; } });

// --- each driver's own counters, from its result
function driverCounters(r) {
  const d = r.diagnostics ?? {}, out = {};
  const put = (k, v) => { if (Number.isFinite(v)) out[k] = v; };
  put('iterations', d.iterations);
  put('ramp', d.ramp);
  put('accepted', d.accepted); put('rejected', d.rejected);
  put('arnoldi', d.steps); put('refinements', d.refinements);
  put('inertia', d.storage?.work); // (stability's storage-inertia check: Σ m³ of its block LDLᵀs)
  put('dissipation', d.dissipation?.work); // (its dissipation certificate's, the bound's search included)
  put('nyquist', d.nyquist?.work); // (the count at a driven terminal: its forms' Σ m³; its solves are the operator's)
  put('contour', d.contour?.attempts ?? d.contour?.segments);
  if (Array.isArray(r.points) && r.points[0]?.dIdV !== undefined) put('points', r.points.length);
  put('corrector', d.corrector); put('certifications', d.certifications);
  put('refinement', d.refinement?.iterations);
  return out;
}

// --- run
const results = {};
for (const c of cases) {
  if (only && !c.name.includes(only)) continue;
  let best = Infinity, counters = null, failure = null;
  for (let k = 0; k < (c.runs ?? 2); k++) {
    let input;
    try {
      input = c.setup ? c.setup() : {};
    } catch (error) {
      failure = `setup: ${error.message}`;
      break;
    }
    resetOperatorWork();
    const t0 = performance.now();
    let r;
    try {
      r = c.run(input);
    } catch (error) {
      failure = `threw: ${error.message}`;
      break;
    }
    const ms = performance.now() - t0;
    // (a refusal is an outcome too, its work counted: ok → refused fails --check, refused → ok improves)
    const refused = !r.ok && !(r.points?.length) ? String(r.detail ?? r.reason ?? r.points?.find((p) => p.reason)?.reason).slice(0, 120) : undefined;
    const now = { ...(refused && { refused }), ...operatorWork, ...driverCounters(r) };
    if (counters && JSON.stringify(now) !== JSON.stringify(counters)) { failure = `not deterministic: ${JSON.stringify(counters)} then ${JSON.stringify(now)}`; break; }
    counters = now;
    best = Math.min(best, ms);
  }
  results[c.name] = failure ? { failure } : { ms: +best.toFixed(2), ...counters };
}

// --- report
let baseline = null;
try {
  baseline = JSON.parse(readFileSync(baselineUrl, 'utf8'));
} catch {}
const base = baseline?.results ?? {};
const worse = [], better = [], keys = ['factorizations', 'solves', 'refinementSteps', 'applies', 'work', 'iterations', 'ramp', 'accepted', 'rejected', 'arnoldi', 'refinements', 'contour', 'points', 'corrector', 'certifications', 'refinement'];
const short = { factorizations: 'fact', solves: 'solves', refinementSteps: 'refine', applies: 'applies', work: 'work', iterations: 'it', accepted: 'acc', rejected: 'rej', arnoldi: 'arnoldi', points: 'points', corrector: 'corr' };
console.log(`driftlet 2.0 work counters (Node ${process.versions.node}, ${cpus()[0]?.model ?? 'unknown'})`);
if (baseline) console.log(`compared with the baseline from Node ${baseline.node}, ${baseline.cpu} (times are only comparable on the same machine; a counter more than ${100 * MARGIN}% above its baseline fails --check)`);
const human = (v) => (v >= 1e6 ? `${(v / 1e6).toFixed(2)}M` : v >= 1e4 ? `${(v / 1e3).toFixed(1)}k` : String(v));
const width = Math.max(...Object.keys(results).map((n) => n.length));
for (const [name, r] of Object.entries(results)) {
  const b = base[name];
  if (r.failure) { console.log(`${name.padEnd(width)}  FAILED ${r.failure}`); worse.push(`${name}: ${r.failure}`); continue; }
  const shown = ['factorizations', 'solves', 'refinementSteps', 'work', 'iterations', 'accepted', 'rejected', 'arnoldi', 'inertia', 'dissipation', 'nyquist', 'points', 'corrector'].filter((k) => k in r).map((k) => `${short[k] ?? k} ${human(r[k])}`).join(', ');
  const t = b?.ms ? ` (${r.ms > b.ms ? '+' : ''}${((100 * (r.ms - b.ms)) / b.ms).toFixed(0)}%)` : '';
  console.log(`${name.padEnd(width)}  ${String(r.ms).padStart(9)} ms${t.padEnd(7)}  ${shown}`);
  if (r.refused) console.log(`${''.padEnd(width)}  (refused: ${r.refused})`);
  if (!b) continue;
  if (b.failure) { better.push(`${name}: now runs (was ${b.failure})`); continue; }
  if (r.refused && !b.refused) { worse.push(`${name}: refused, where the baseline answered (${r.refused})`); continue; }
  if (!r.refused && b.refused) { better.push(`${name}: answers, where the baseline refused (${b.refused})`); continue; }
  for (const k of keys) {
    if (!(k in r) && !(k in b)) continue;
    if (!(k in b)) { worse.push(`${name}: ${k} ${r[k]} (not in the baseline)`); continue; }
    if (!(k in r)) { worse.push(`${name}: ${k} missing (baseline ${b[k]})`); continue; }
    if (r[k] > b[k] * (1 + MARGIN)) worse.push(`${name}: ${k} ${b[k]} → ${r[k]}`);
    else if (r[k] < b[k]) better.push(`${name}: ${k} ${b[k]} → ${r[k]}`);
  }
}
for (const name of Object.keys(results)) if (baseline && !(name in base)) console.log(`(new, not in the baseline: ${name})`);
if (!only) for (const name of Object.keys(base)) if (!(name in results)) worse.push(`${name}: in the baseline, not run`);
if (better.length) console.log(`Improved (re-save the baseline with --save):\n  ${better.join('\n  ')}`);
if (worse.length) console.log(`Worse than the baseline:\n  ${worse.join('\n  ')}`);
if (args.has('--save')) {
  if (only) throw new Error('--save with --only would drop the other cases from the baseline');
  writeFileSync(baselineUrl, JSON.stringify({ node: process.versions.node, cpu: cpus()[0]?.model ?? 'unknown', margin: MARGIN, results }, null, 2) + '\n');
  console.log(`Saved ${baselineUrl.pathname}`);
}
if (args.has('--check') && (worse.length || !baseline)) {
  console.log(baseline ? 'Counters regressed.' : 'No baseline to check against.');
  process.exit(1);
}
