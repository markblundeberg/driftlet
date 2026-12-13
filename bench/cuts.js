// cuts: one experiment, cut many ways. A page runs a transient whole, in frames of a budget, in slices to a time, through
// structured clones, carried onto another device, in a Worker or in live(): the device is one and so is its clock, so all must stop at one moment for
// one condition (advance's until), or where nothing stops them, end in one state.
//
//   devices   an oxide between two plates held at V(t); the same behind a resistance; charged at I(t); a battery particle at
//             I(t); a slab with a photovoltage, open or on a load, under light(t)
//   drives    a number, a ramp, a pulse, a square, a triangle, a step, some ending where the call does
//   until     one to three conditions, most at a level the run passes, some where it never gets
//   cuts      at random, at the drive's own corners, and a hair short of the moment, where a reading is already within its
//             promise of the level; a wave that has ended is no longer named; a lamp that moves nothing read is switched there
//
// The whole run is judged first, by the same run without until, recorded finely: the first record past a level is the moment.
//
//   npm run cuts                      200 experiments, under a minute, and those that fail (exit 1)
//   npm run cuts -- --count 1000      more of them
//   npm run cuts -- "rc 12"           one, in full
import { compile, EPS0, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { waveAt } from '../src/api.js';
import { live, pulse, ramp, square, triangle } from '../src/kit.js';
import { hash, rng } from './families.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / F, RTOL = 1e-3, HOUR = 3600;

// --- the devices: { def, C (what 1 V of it holds, C/m²), tau (its own time, s) }
const d = 10e-9, C = (3.9 * EPS0) / d;
const plate = {
  T, species: [{ name: 'X', z: 0, cRef: 1 }],
  materials: { oxide: { epsr: 3.9, species: { X: { D: 1e-12, mu0: 0 } } } },
  regions: [{ name: 'oxide', material: 'oxide', length: d, c0: { X: 1 } }],
  contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } },
  light: { lamp: { material: 'oxide', rate: 2, makes: { X: 1 } } }, grid: { minCells: 4 },
};
const L = 1e-7, cMax = 20000, Q = F * cMax * L;
const host = {
  T, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-14, mu0: -4 * F, cMax, g: 0 } } } },
  regions: [{ name: 'host', material: 'host', length: L, c0: { Li: 0.4 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
  ports: { electrolyte: { region: 'host', window: [0, L / 100], terminal: 'Li+', area: 100 / L, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } },
  grid: { hmin: L / 100, hmax: L / 10, ratio: 1.3 },
};
const NA = 1e-2, side = (s) => ({ V: 0, terminal: s, species: { [s]: 'equilibrium' }, phi: 'bulk' });
const cell = {
  T, species: [{ name: 'e-', z: -1, cRef: 1 }, { name: 'h+', z: 1, cRef: 1 }],
  materials: { abs: { epsr: 0, species: { 'e-': { D: 1e-3, mu0: 0 }, 'h+': { D: 1e-3, mu0: 24 * GAS_CONSTANT * T } } } },
  regions: [{ name: 'abs', material: 'abs', length: 20e-6, fixedCharge: -F * NA }],
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { abs: { tauN: 1e-6, tauP: 1e-6 } } }],
  contacts: { left: side('e-'), right: side('h+') }, light: { sun: { material: 'abs', rate: NA / 1e-6 } }, grid: { hmin: 2e-6, hmax: 2e-6 },
};

// --- the experiments
// a drive in time between two values over to: { drive (a number or a waveform), jumps (the times it has two sides) }
function driven(u, to, lo, hi) {
  const a = lo + (hi - lo) * u(), b = lo + (hi - lo) * u(), kind = ['number', 'ramp', 'pulse', 'ends', 'square', 'triangle', 'step'][Math.floor(7 * u())], part = 0.1 + 0.5 * u();
  const start = part * to, wave = kind === 'ramp' ? ramp({ from: a, to: b, duration: start + 0.3 * to, start: 0.1 * u() * to })
    : kind === 'pulse' ? pulse({ start, width: 0.3 * to, amplitude: b - a, base: a, rise: u() < 0.5 ? 0 : 0.1 * to })
      : kind === 'ends' ? pulse({ start, width: to - start, amplitude: b - a, base: a })
        : kind === 'square' ? square({ high: b, low: a, period: part * to }) : kind === 'triangle' ? triangle({ from: a, to: b, period: part * to })
          : { t: [0, start, start, to], values: [a, a, b, b] };
  return kind === 'number' ? b : wave;
}
const isWave = (w) => Array.isArray(w?.t);
// a wave's knots in (0, to), and those where it jumps
function corners(w, to) {
  const out = [];
  if (!isWave(w)) return out;
  const P = w.t.at(-1) - w.t[0], n = w.t.length;
  for (let q = 0; q === 0 || (w.repeat && w.t[0] + q * P < to); q++) w.t.forEach((t, k) => {
    const at = t + q * P, jump = (k + 1 < n && w.t[k + 1] === t && w.values[k + 1] !== w.values[k]) || (w.repeat && k === n - 1 && w.values[0] !== w.values[k]);
    if (at > 0 && at < to && !out.some((c) => c.t === at && (c.jump || !jump))) out.push({ t: at, jump });
  });
  return out;
}

export const KINDS = ['plate', 'rc', 'charge', 'host', 'cell'];
const R = 10, built = new Map(), compiled = (def) => built.get(def) ?? built.set(def, compile(def)).get(def);
export function experiment(kind, seed) {
  const g = rng(hash(`cuts ${kind}`) + seed), u = () => g.u(0, 1), promise = u() < 0.5, e = { kind, seed, name: `${kind} ${seed}`, start: {}, promise, inert: false };
  const set = (def, to, drive) => Object.assign(e, { def, to, drive });
  if (kind === 'plate') set(plate, 0.01, { V: { right: driven(u, 0.01, -1, 1) } });
  else if (kind === 'rc') { const to = R * C * (1 + 4 * u()); set(plate, to, { V: { right: driven(u, to, -1, 1) }, R: { right: R } }); }
  else if (kind === 'charge') set(plate, 0.01, { I: { right: driven(u, 0.01, -100 * C, 100 * C) } });
  else if (kind === 'host') set(host, HOUR, { I: { right: driven(u, HOUR, (-0.3 * Q) / HOUR, (0.3 * Q) / HOUR) } });
  else set(cell, 1e-5, { light: { sun: driven(u, 1e-5, 0, 3) }, ...(u() < 0.5 ? { I: { right: 0 } } : { V: { right: 0 }, R: { right: 1e-5 * (1 + 9 * u()) } }) });
  if (e.def === plate) { e.start.light = { lamp: 0 }; e.inert = true; } else if (e.def === cell) e.start = { light: { sun: u() < 0.5 ? 0 : 1 }, I: { right: 0 } };
  e.reads = kind === 'rc' ? ['V', 'current'] : kind === 'cell' && e.drive.R ? ['V', 'current'] : kind === 'plate' ? (isWave(e.drive.V.right) ? ['V'] : ['current']) : ['V'];
  e.wave = e.drive.light?.sun ?? e.drive.V?.right ?? e.drive.I?.right;
  if (u() < 0.25) e.step = e.to / Math.ceil(12 + 30 * u());
  e.dev = compiled(e.def);
  e.from = e.dev.solve(e.start);
  if (!e.from.ok) throw new Error(`${e.name}: ${e.from.reason}`);
  // (the run without until, at each of 400 times and just after each jump, under the promise: without it, a record inside a
  // step is the step's interpolant's)
  const knots = corners(e.wave, e.to), eps = 1e-7 * e.to, times = [eps, ...Array.from({ length: 400 }, (_, k) => ((k + 1) * e.to) / 400), ...knots.flatMap(({ t, jump }) => (jump ? [t, t + eps] : [t]))];
  const free = e.dev.advance({ from: e.from, to: e.to, ...e.drive, ...(e.step ? { step: e.step } : {}), record: { times } });
  if (!free.ok) return { ...e, refused: free.reason };
  // (how far fixed steps are off, against steps held to rtol: where the calls are cut moves them. Recorded on their own grid,
  // which starts again at each corner: a record between would cut them)
  if (e.step) {
    const starts = [0, ...knots.map((k) => k.t).sort((x, y) => x - y), e.to], grid = starts.slice(1).flatMap((end, j) => Array.from({ length: Math.ceil((end - starts[j]) / e.step) }, (_, i) => Math.min(end, starts[j] + (i + 1) * e.step)));
    const [a, b] = [{ step: e.step }, {}].map((o) => e.dev.advance({ from: e.from, to: e.to, ...e.drive, promise, ...o, record: { times: grid } })).map((r) => (r.ok ? r.trace.terminals.right : null));
    if (!a || !b) return { ...e, refused: 'on its fixed steps\' own grid' };
    e.blur = Object.fromEntries(['V', 'current'].map((of) => [of, a[of].reduce((most, x, k) => (Number.isFinite(x - b[of][k]) ? Math.max(most, Math.abs(x - b[of][k])) : most), 0)]));
  }
  Object.assign(e, { free, knots });
  const { right } = free.trace.terminals, n = 1 + Math.floor(3 * u());
  e.until = {};
  for (let k = 0; k < n; k++) {
    const of = e.reads[Math.floor(u() * e.reads.length)], v = right[of].filter(Number.isFinite), lo = Math.min(...v), hi = Math.max(...v), swing = hi - lo, reached = u() < 0.75;
    // (where it moves: a level on a flat stretch is one it grazes)
    const moving = v.filter((x, j) => j > 0 && j < v.length - 1 && Math.abs(v[j + 1] - v[j - 1]) > 2e-3 * swing), from = moving.length ? moving : v;
    const level = reached ? from[Math.floor(u() * from.length)] + 1e-4 * swing * (u() - 0.5) : u() < 0.5 ? lo - 0.1 * swing - 0.01 * (of === 'V' ? 1 : Math.abs(lo)) : hi + 0.1 * swing + 0.01 * (of === 'V' ? 1 : Math.abs(hi)), how = u();
    const name = k === 0 || !e.until[of] ? 'right' : null;
    if (name) e.until[of] = { right: how < 0.5 ? level : how < 0.75 ? { below: level } : { above: level } };
  }
  e.moment = moment(e);
  return e;
}
const scaleOf = (of, level) => (of === 'V' ? RTOL * VT : RTOL * Math.abs(level) + 1e-10);
const conditions = (until) => Object.entries(until).flatMap(([of, part]) => Object.values(part).map((x) => ({ of, level: typeof x === 'number' ? x : x.below ?? x.above, when: typeof x === 'number' ? 'reaches' : x.below !== undefined ? 'below' : 'above' })));

// The run without until as rows { t, V, current, jump (the drive jumps there, this row just after) }. Behind a resistance the
// plate's own V moves with no charge passed, so just after a jump its current is (the source − V)/R, in closed form.
function rowsOf(e) {
  const { t, terminals: { right } } = e.free.trace, jumps = new Map(e.knots.filter((k) => k.jump).map((k) => [k.t, true])), source = e.wave, out = [];
  const rows = t.map((at, k) => ({ t: at, V: right.V[k], current: right.current[k], jump: k === 0 }));
  const after = (row) => ({ ...row, jump: true, current: e.kind === 'rc' ? ((isWave(source) ? waveAt(source, row.t, 'right') : source) - row.V) / R : NaN });
  for (const row of rows) { if (row.jump) out.push(e.kind === 'rc' ? after(row) : row); else { out.push(row); if (jumps.has(row.t)) out.push(after(row)); } }
  return out;
}
// When that run first meets each condition: { of, level, after, by (the times of the rows either side), rate, leap (met in a
// jump), scale }, the first of them, null where none does, or { unsure } where the rows can't tell.
function moment(e) {
  const rows = rowsOf(e), start = e.from.terminals.right;
  let first = null, unsure = null;
  for (const { of, level, when } of conditions(e.until)) {
    const scale = scaleOf(of, level), read = rows.filter((r) => Number.isFinite(r[of]));
    // (a turn, a flat or an end that comes to the level or falls short of it by less than the steps are good to)
    const near = Math.max(6 * scale, 2 * (e.blur?.[of] ?? 0)), turns = read.filter((r, k) => k === read.length - 1 || (k > 0 && (r[of] - read[k - 1][of]) * (read[k + 1][of] - r[of]) <= 0)), graze = turns.find((r) => Math.abs(r[of] - level) < near);
    if (graze && (!unsure || graze.t < unsure.t)) unsure = { t: graze.t, why: 'it only grazes the level' };
    let was = of === 'V' ? start.V - level : NaN, last = { t: 0, v: NaN };
    for (let k = 0; k < rows.length; k++) {
      const { t, jump } = rows[k], v = rows[k][of];
      if (!Number.isFinite(v)) { if (of === 'current') was = NaN; continue; }
      const now = v - level, met = when === 'reaches' ? Number.isFinite(was) && !(of === 'current' && jump) && was * now <= 0 && was !== now : when === 'below' ? now < 0 : now > 0;
      if (met) {
        const leap = jump || t - last.t < 1e-5 * e.to, rate = leap ? 0 : Math.abs((v - last.v) / (t - last.t));
        if (!first || t < first.by) first = { of, level, after: last.t, by: t, rate, scale, leap, turn: turns.find((r) => r.t >= t)?.t ?? e.to };
        break;
      }
      was = now; last = { t, v };
    }
  }
  // (a crossing and the turn just past it are one graze; and coarse fixed steps can miss any turn's top)
  return unsure && (!first || e.step || unsure.t <= first.turn) ? { unsure: unsure.why } : first;
}

const NUDGED = { plate: { 'materials/oxide/species/X/D': 1e-12 }, host: { 'ports/electrolyte/area': 100 / L }, cell: { 'light/sun/rate': NA / 1e-6 } };

// --- the ways. Each → { r, frames }, r the result the run ends on
const runOf = (e) => ({ ...e.drive, until: e.until, promise: e.promise, ...(e.step && { step: e.step }) });
// (a drive without the waves that have ended by t; a plate's own V watched is refused once it holds still)
const unfinished = (e, t) => Object.fromEntries(Object.entries(e.drive).map(([k, part]) => [k, Object.fromEntries(Object.entries(part).filter(([, w]) => !isWave(w) || w.repeat || w.t.at(-1) > t || (k === 'V' && e.until.V)))]).filter(([, part]) => Object.keys(part).length));
async function pieces(e, cuts, step, start) {
  let r = null, t = 0, frames = 0;
  for (const to of cuts) {
    r = await step({ ...runOf(e), ...(t > 0 && { V: undefined, I: undefined, R: undefined, light: undefined, ...unfinished(e, t) }), to }, r ?? start);
    if (!r.ok || r.stopped) break;
    t = to; frames++;
  }
  return { r, frames };
}
const clean = (o) => Object.fromEntries(Object.entries(o).filter(([, v]) => v !== undefined));
export async function ways(e, { worker = null } = {}) {
  const g = rng(hash(`cut ${e.name}`)), u = () => g.u(0, 1), whole = e.dev.advance({ from: e.from, to: e.to, ...runOf(e) }), out = { whole: { r: whole } };
  if (!whole.ok) return out;
  // (a hair short of the moment: the reading within its promise of the level, by a half of it or far less)
  const m = e.moment, hair = whole.stopped && m && !m.leap && m.rate > 0 ? whole.time - (0.5 * 10 ** (-2.5 * u()) * m.scale) / m.rate : null, after = hair ?? e.to * u();
  const cuts = [...new Set([...Array.from({ length: 3 }, () => e.to * u()), ...e.knots.map((k) => k.t).slice(0, 8), ...(hair > 0 ? [hair] : []), e.to])].sort((a, b) => a - b);
  const frames = (extra = {}) => { let r = e.from, n = 0; do { r = e.dev.advance({ from: r, to: e.to, ...runOf(e), ...extra, budgetMs: 0 }); n++; } while (r.ok && !r.done && n < 5000); return { r, frames: n }; };
  out.frames = frames();
  out.slices = await pieces(e, cuts, (o, from) => e.dev.advance(clean({ ...o, from })), e.from);
  out.clones = await pieces(e, cuts, (o, from) => e.dev.advance(clean({ ...o, from: structuredClone(from.state ?? from) })), e.from);
  // (each slice on another device, its state carried to it: an edit too small to see)
  let dev = e.dev, edits = 0;
  out.carried = await pieces(e, cuts, (o, from) => { if (from !== e.from) { const next = dev.edit(Object.fromEntries(Object.entries(NUDGED[e.kind] ?? NUDGED.plate).map(([path, x]) => [path, x * (1 + 1e-9 * ++edits)]))), c = next.carry(from); if (!c.ok) return c; dev = next; from = c; } return dev.advance(clean({ ...o, from })); }, e.from);
  if (worker) { const w = await worker(e.def); out.worker = await pieces(e, cuts, async (o, from) => w.advance(clean({ ...o, from })), await w.solve(e.start)); }
  const page = live(e.def, { promise: e.promise });
  await page.ready;
  await page.set(e.start);
  out.live = await pieces(e, cuts, async (o) => { const { result, info } = await page.advance(clean(o)); return info.failed ? { ok: false, reason: info.reason } : result; }, null);
  page.close();
  if (e.inert) {
    const light = { lamp: { t: [0, after, after, e.to], values: [0, 0, 1, 1] } };
    out.lamp = { r: e.dev.advance({ from: e.from, to: e.to, ...runOf(e), light }), dosed: true };
    out['lamp, in frames'] = { ...frames({ light }), dosed: true };
  }
  return out;
}

// --- the verdict: { judged, faults: [{ way, why }] }, or { unjudged: why }
const at = (r) => (r.stopped ? `${Object.keys(r.stopped).find((k) => k === 'V' || k === 'current')} at ${r.stopped.at}, t = ${r.time}` : `nothing, at t = ${r.time}`);
export async function judge(e, options) {
  if (e.refused) return { unjudged: `the run without until refuses: ${e.refused}` };
  if (e.moment?.unsure) return { unjudged: e.moment.unsure };
  const runs = await ways(e, options), { whole: { r: whole }, ...others } = runs, m = e.moment, faults = [], blame = (way, why) => faults.push({ way, why });
  if (!whole.ok) return { unjudged: `the whole run refuses: ${whole.reason}` };
  // (a fixed step's accuracy is its own, and where its calls are cut moves its steps: to two of them)
  const gap = Math.max(e.to / 400, 2 * (e.step ?? 0));
  // (a reading off by a few of its promises is a moment off by that over its slope)
  const slack = m ? (m.leap ? 1e-9 * e.to : e.step ? gap : Math.min(0.05 * e.to, (8 * m.scale) / m.rate) + 1e-7 * e.to) : 0;
  if (e.step && !m?.leap) {
    // (several conditions stop at the first that each of them alone does, its steps the same)
    const alone = conditions(e.until).map(({ of, level, when }) => e.dev.advance({ from: e.from, to: e.to, ...runOf(e), until: { [of]: { right: when === 'reaches' ? level : { [when]: level } } } })), times = alone.filter((r) => r.stopped).map((r) => r.time), least = Math.min(...times);
    if (!times.length !== !whole.stopped || (whole.stopped && Math.abs(whole.time - least) > 0.05 * e.step)) blame('whole', `met ${at(whole)}; each condition alone, ${times.join(' and ') || 'nothing'}`);
  } else if (!m !== !whole.stopped) blame('whole', `met ${at(whole)}; the record says ${m ? `${m.of} at ${m.level} between ${m.after} and ${m.by} s` : 'nothing'}`);
  // (between two rows, or so near them)
  else if (m && (m.leap ? Math.abs(whole.time - m.by) > 1e-6 * e.to : !(whole.time >= m.after - gap - slack && whole.time <= m.by + gap + slack))) blame('whole', `met ${at(whole)}; the record says ${m.of} at ${m.level} ${m.leap ? `at ${m.by}` : `between ${m.after} and ${m.by}`} s`);
  for (const [way, { r, dosed }] of Object.entries(others)) {
    if (!r.ok) { blame(way, `refused: ${r.reason}`); continue; }
    if (!whole.stopped !== !r.stopped || (whole.stopped && (r.stopped.V !== whole.stopped.V || r.stopped.at !== whole.stopped.at)) || Math.abs(r.time - whole.time) > slack) { blame(way, `met ${at(r)}; the whole run, ${at(whole)}`); continue; }
    if (whole.stopped) continue;
    const lit = Object.entries(whole.light ?? {}).find(([name, l]) => l.multiple !== r.light[name].multiple && !dosed);
    if (lit) blame(way, `ends with ${lit[0]} at ${r.light[lit[0]].multiple}, the whole run at ${lit[1].multiple}`);
    if (e.step) continue;
    const [a, b] = [r, whole].map((x) => x.terminals.right), swing = Math.max(...e.free.trace.terminals.right.current.filter(Number.isFinite).map(Math.abs));
    if (Math.abs(a.V - b.V) > 8 * RTOL * VT) blame(way, `ends at ${a.V} V, the whole run at ${b.V} V`);
    if (Math.abs(a.current - b.current) > 8 * RTOL * swing + 1e-9) blame(way, `ends at ${a.current} A/m², the whole run at ${b.current}`);
    if (!dosed) whole.amounts.forEach((q, k) => { if (Math.abs(q.amount - r.amounts[k].amount) > 8 * RTOL * Math.abs(q.amount) + 1e-15) blame(way, `ends with ${r.amounts[k].amount} of ${q.label}, the whole run with ${q.amount}`); });
  }
  return { judged: Object.keys(others).length + 1, stopped: !!whole.stopped, faults };
}

if (process.argv[1] && import.meta.url === new URL(`file://${process.argv[1]}`).href) {
  const { compileInWorker } = await import('../src/worker.js'), { nodeWorker } = await import('../test/worker-fixtures.js');
  const open = new Map(), worker = async (def) => open.get(def) ?? open.set(def, await compileInWorker(def, { worker: nodeWorker })).get(def);
  const args = process.argv.slice(2), one = args.find((a) => /^[a-z]+ \d+$/.test(a)), count = args.includes('--count') ? +args[args.indexOf('--count') + 1] : 200;
  const list = one ? [one.split(' ')] : Array.from({ length: count }, (_, k) => [KINDS[k % KINDS.length], Math.floor(k / KINDS.length)]), unjudged = {};
  let judged = 0, stops = 0, runs = 0, bad = 0;
  const blamed = {};
  for (const [kind, seed] of list) {
    const e = experiment(kind, +seed), v = await judge(e, { worker });
    if (one) console.log({ drive: JSON.stringify(e.drive), start: e.start, until: JSON.stringify(e.until), to: e.to, step: e.step, promise: e.promise, moment: e.moment });
    if (v.unjudged) { const why = v.unjudged.split(':')[0]; (unjudged[why] ??= []).push(e.name); if (one) console.log(v); continue; }
    judged++; stops += v.stopped; runs += v.judged;
    if (v.faults.length) { bad++; console.log(`${e.name}${e.step ? ', fixed steps' : ''}, promise ${e.promise}`); for (const { way, why } of v.faults) { blamed[way] = (blamed[way] ?? 0) + 1; console.log(`  ${way}: ${why}`); } }
  }
  for (const w of open.values()) w.close();
  console.log(`${judged} of ${list.length} experiments judged (${stops} stopped by a condition), ${runs} runs; ${bad} fail${bad ? ` (${Object.entries(blamed).map(([w, n]) => `${w} ${n}`).join(', ')})` : ''}`);
  for (const [why, names] of Object.entries(unjudged)) console.log(`unjudged, ${why}: ${names.length} (${names.slice(0, 8).join(', ')})`);
  process.exitCode = bad ? 1 : 0;
}
