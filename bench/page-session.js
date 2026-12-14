// One page's session (bench/pages.js): a device, the sliders an author would give it, what a hand does to them, and the
// verdicts. A session is plain data, drawn from its number alone, so any part of it can be taken out and the rest played
// again: that is how a fault is cut down to the few moves that make it.
//
//   page      'solve' (a slider solves: live's set and edit) or 'play' (frames of advance, the sliders read each frame)
//   engine    'live' (live() on the page's thread), 'worker' (live() with its Worker), 'loop' (the page's own: docs' advance loop, edit and carry by hand)
//   script    gestures: drag, jump (to an end or anywhere), flurry (several sliders at once), play, pause, reset, kick, blink (a light off, or a
//             drive let go to its first value, and back), spectrum; then every slider home, and the device left to rest
//
// What is checked (each fault is { check, what, size, text }, `what` in words with no numbers: a cause to group by):
//   back      every slider home again: the state the page opened with; and wherever the script stopped, a fresh page's at the same settings
//   frames    a run in frames against the same drive as one call, and what frames refuse against what one call does
//   picture   what's drawn is the sliders' setting, finite, and draws
//   warning   the page that came home says what it said at first, no more and no less; a device out on a finer grid says so
//   error     nothing thrown, rejected or unreadable; a refusal has its code and a reason
//   refused   by code: whether a fresh page answers there, and whether the page goes on once the slider is back
//   slow      CPU time and steps a frame, against one call's
import { performance } from 'node:perf_hooks';
import { deviceOf, rng, hash, SHIPPED, nameOf, familyNames } from './page-devices.js';

const F = 96485.33212331001, RT = 8.31446261815324 * 298.15, VT = RT / F;
const clone = (v) => structuredClone(v), isObj = (v) => v !== null && typeof v === 'object' && !Array.isArray(v);
const cpu = () => { const { user, system } = process.cpuUsage(); return (user + system) / 1000; };
const first = (e) => String(e?.message ?? e).split('\n')[0].slice(0, 260);
// (numbers and names out, so that one cause reads alike from a hundred devices)
export const plain = (s) => String(s).replace(/"[^"]*"|'[^']*'/g, '…').replace(/[-−+]?\d[\d.,]*(?:e[-+]?\d+)?/g, '#').replace(/\s+/g, ' ').slice(0, 150);

/** The library of a tree (a URL ending in /), its clock a counter: each read 0.5 ms on (about a step of a middling device on a fair machine), so a budget is so many steps and a session is the same on any machine. */
let ticks = 0;
export async function library(root) {
  Object.defineProperty(globalThis.performance, 'now', { value: () => (ticks += 0.5), configurable: true, writable: true });
  const at = (n) => import(new URL(`src/${n}.js`, root).href);
  const [index, kit, plot] = await Promise.all([at('index'), at('kit'), at('plot')]);
  return { ...index, ...kit, ...plot, root };
}
const { Worker } = await import('node:worker_threads');
function workerOf(lib) {
  const code = `let t = 0; Object.defineProperty(performance, 'now', { value: () => (t += 0.5) }); const { parentPort } = await import('node:worker_threads'); const { serve } = await import(${JSON.stringify(new URL('src/worker-thread.js', lib.root).href)}); serve({ postMessage: (m) => parentPort.postMessage(m), addEventListener: (type, fn) => parentPort.on(type, (data) => fn({ data })) });`;
  const w = new Worker(new URL(`data:text/javascript,${encodeURIComponent(code)}`));
  // (one a call, as worker: true starts one: define()'s new device has its own)
  return { addEventListener: (type, fn) => w.on(type, type === 'message' ? (data) => fn({ data }) : fn), postMessage: (m) => w.postMessage(m), terminate: () => w.terminate() };
}

// --- the sliders
// { kind: 'V' | 'I' | 'light' | 'edit', terminal, paths, what, lo, hi, log, home, n }: an input of n steps, its value a drive's,
// or what an edit multiplies the definition's own numbers by
const snap = (c, v) => {
  if (v === c.home) return v;
  const to = c.log ? Math.log(v / c.lo) / Math.log(c.hi / c.lo) : (v - c.lo) / (c.hi - c.lo), k = Math.round(Math.min(1, Math.max(0, to)) * c.n) / c.n;
  return Number((c.log ? c.lo * (c.hi / c.lo) ** k : c.lo + (c.hi - c.lo) * k).toPrecision(5));
};
function editsOf(def) {
  const out = [], add = (what, paths, lo, hi, log = true) => { const at = paths.filter(([, v]) => v !== 0); if (at.length) out.push({ kind: 'edit', what, paths: at, lo, hi, log, home: 1, n: 100 }); };
  const num = (v) => typeof v === 'number' && Number.isFinite(v), each = (o) => Object.entries(o ?? {});
  // (a place in x written elsewhere, a window or a table: a length moves past it, and its author would move both)
  const placed = JSON.stringify([def.light, def.geometry, def.ports, def.regions.map((r) => [r.donors, r.acceptors, r.c0, r.grade, r.fixedCharge])]).match(/"(x|to|from|window)":/);
  if (!placed) for (const r of def.regions) add('regions/*/length', [[`regions/${r.name}/length`, r.length]], 0.3, 3);
  for (const r of def.regions) {
    for (const k of ['donors', 'acceptors']) if (num(r[k])) add(`regions/*/${k}`, [[`regions/${r.name}/${k}`, r[k]]], 0.1, 10);
    if (num(r.fixedCharge)) add('regions/*/fixedCharge', [[`regions/${r.name}/fixedCharge`, r.fixedCharge]], 0, 2, false);
    if (num(r.velocity)) add('regions/*/velocity', [[`regions/${r.name}/velocity`, r.velocity]], -1, 2, false);
  }
  (def.bulkReactions ?? []).forEach((rx, k) => {
    for (const [m, v] of each(rx.srh)) add('bulkReactions/*/srh/tau', ['tauN', 'tauP'].filter((q) => num(v[q])).map((q) => [`bulkReactions/${k}/srh/${m}/${q}`, v[q]]), 0.01, 100);
    for (const [m, v] of each(rx.kf)) if (num(v)) add('bulkReactions/*/kf', [[`bulkReactions/${k}/kf/${m}`, v]], 0.01, 100);
  });
  for (const [where, list] of [['interfaces', def.interfaces], ['ports', def.ports]]) for (const [name, f] of each(list)) {
    (f.reactions ?? []).forEach((rx, k) => { if (num(rx.k0)) add(`${where}/*/reactions/*/k0`, [[`${where}/${name}/reactions/${k}/k0`, rx.k0]], 0.01, 100); });
    if (num(f.capacitance?.C)) add(`${where}/*/capacitance/C`, [[`${where}/${name}/capacitance/C`, f.capacitance.C]], 0.3, 3);
    if (num(f.sheetCharge)) add(`${where}/*/sheetCharge`, [[`${where}/${name}/sheetCharge`, f.sheetCharge]], 0, 2, false);
    // (a channel blocked: from a hundredth of it to all. None is refused, "must be a positive number")
    for (const [s, l] of each(f.species)) for (const q of ['P', 'G']) if (num(l?.[q])) add(`${where}/*/species/*/${q}`, [[`${where}/${name}/species/${s}/${q}`, l[q]]], ...(Object.keys(f.gates ?? {}).length ? [0.01, 1, false] : [0.1, 10]));
  }
  for (const [side, c] of each(def.contacts)) if (isObj(c.bath?.c) && Object.values(c.bath.c).every(num)) add('contacts/*/bath/c', Object.entries(c.bath.c).map(([s, v]) => [`contacts/${side}/bath/c/${s}`, v]), 0.1, 10);
  for (const [m, mat] of each(def.materials)) for (const [s, q] of each(mat.species)) if (num(q.D) && q.D > 1e-30) add('materials/*/species/*/D', [[`materials/${m}/species/${s}/D`, q.D]], 0.1, 10);
  return out;
}
const patchOf = (c, v) => Object.fromEntries(c.paths.map(([p, x]) => [p, x * v]));

/** Session k, as data. */
export async function draw(k, lib, only) {
  const r = rng(hash('a page nobody wrote') + k), u = () => r.u(0, 1), name = only ?? (r.chance(0.5) ? nameOf(r.pick(SHIPPED)) : `${r.pick(familyNames)} ${Math.floor(u() * 1e6)}`);
  const d = await deviceOf(name, lib.root), dev = lib.compile(d.def), def = dev.definition, s = { k, device: name, kind: d.kind, t: d.t, settle: d.settle ?? 0, area: d.area ?? areaOf(def), controls: [] };
  const edits = editsOf(def), drives = [];
  const open = (side) => { const o = dev.solve({ I: { [side]: 0 } }); return o.ok ? o.terminals[side].V : 0; };
  const round = (v, to) => Math.round(v / to) * to;
  for (const [terminal, [lo, hi]] of Object.entries(d.drives ?? {})) {
    const V0 = d.about === 'rest' ? round(open(terminal), 0.005) : 0, at = def.contacts?.[terminal]?.V ?? def.ports?.[terminal]?.V ?? 0, home = d.about === 'rest' ? V0 : Math.min(hi, Math.max(lo, at));
    drives.push({ kind: 'V', terminal, what: 'V', lo: +(V0 + lo).toPrecision(6), hi: +(V0 + hi).toPrecision(6), home, n: r.pick([20, 50, 100, 200]) });
  }
  const current = (terminal, lo, hi) => ({ kind: 'I', terminal, what: 'I', lo, hi, home: 0, n: r.pick([20, 50, 100]) });
  for (const [terminal, [lo, hi]] of Object.entries(d.currents ?? {})) drives.push(current(terminal, lo, hi));
  if (d.particle) {
    // (its capacity's charge in an hour or so, either way: C-rates, as a battery's page asks)
    const I = d.cycle?.I ?? cRate(def), side = 'right';
    drives.push(current(side, -I * r.pick([1, 2, 5]), I * r.pick([1, 2, 5])));
  } else if (!d.settle && drives.length && drives[0].kind === 'V' && r.chance(0.2)) {
    // a page that drives a current: to what passes at its slider's end, or half as much again, past any limit
    const c = drives[0], past = r.pick([0.5, 0.9, 1.5]), [lo, hi] = [c.lo, c.hi].map((V) => { const e = dev.solve({ V: { [c.terminal]: V } }), I = e.ok ? e.terminals[c.terminal].current : 0; return Math.abs(I) > 1e-6 * s.area ? Math.sign(I) * nice(Math.abs(I) * past) : 0; });
    if (hi > Math.max(0, lo)) drives.splice(0, 1, current(c.terminal, Math.min(0, lo), hi));
  }
  // (a terminal has one drive, and one slider)
  for (const c of [...drives]) { const same = drives.filter((q) => q.terminal === c.terminal); while (same.length > 1) drives.splice(drives.indexOf(same.splice(Math.floor(u() * same.length), 1)[0]), 1); }
  if (d.light) drives.push({ kind: 'light', what: 'light', lo: 0, hi: r.pick([1, 2, 3]), home: 1, n: r.pick([20, 50]) });
  // two to four sliders, its drives first
  const many = r.pick([2, 3, 3, 4]), take = (from) => { const [c] = from.splice(Math.floor(u() * from.length), 1); s.controls.push(c); };
  while (s.controls.length < many && (drives.length || edits.length)) take(drives.length && (s.controls.length === 0 || r.chance(0.5) || !edits.length) ? drives : edits);
  // (a tube of gas between walls has nothing to slide: another device)
  if (!s.controls.length) { if (only) throw new Error(`"${only}" has nothing a page could put on a slider`); return { ...(await draw(k + 1e8, lib)), k }; }
  s.page = s.settle || d.particle ? 'play' : r.pick(['solve', 'solve', 'play']);
  s.engine = s.settle ? 'loop' : r.pick(['live', 'live', 'live', 'loop', 'worker']);
  s.promise = s.page === 'play' && r.chance(0.35);
  s.feed = r.pick(['held', 'held', 'ramp', 'once']);
  s.pace = r.pick(['by', 'clock']);
  s.budgetMs = s.page === 'play' && r.chance(0.5) ? r.pick([4, 10]) : null;
  s.by = s.t / r.pick([30, 60, 120, 240]);
  s.kick = d.kick ?? null;
  // --- the hand
  const drags = s.controls.map((_, c) => c), driven = drags.filter((c) => s.controls[c].kind !== 'edit'), somewhere = (c) => { const q = s.controls[c], end = r.chance(0.6); return snap(q, end ? (r.chance(0.5) ? q.lo : q.hi) : q.log ? q.lo * (q.hi / q.lo) ** u() : q.lo + (q.hi - q.lo) * u()); };
  const drag = (c, to, fast = r.chance(0.6)) => ({ do: 'drag', c, to, moves: fast ? r.pick([2, 3, 5]) : r.pick([8, 14, 20]), burst: r.pick([1, 1, 2, 5]) });
  s.script = [];
  if (s.page === 'play' && r.chance(0.5)) s.script.push({ do: 'play', frames: r.pick([3, 8, 15]) });
  for (let q = r.pick([2, 3, 4, 5, 6]); q > 0; q--) {
    const c = r.pick(drags), roll = u();
    if (roll < 0.35) s.script.push(drag(c, somewhere(c)));
    else if (roll < 0.5) s.script.push({ do: 'jump', c, to: somewhere(c) });
    else if (roll < 0.6) s.script.push({ do: 'drag', c, to: s.controls[c].home, moves: r.pick([1, 3, 8]), burst: r.pick([1, 3]) });
    else if (roll < 0.68) s.script.push({ do: 'flurry', moves: Array.from({ length: r.pick([2, 3, 4]) }, () => { const j = r.pick(drags); return { c: j, to: somewhere(j) }; }) });
    else if (roll < 0.75) s.script.push({ do: 'spectrum' });
    else if (roll < 0.82) s.script.push({ do: 'reset' });
    else if (s.page === 'play' && roll < 0.91) s.script.push({ do: 'pause', then: r.chance(0.5) ? null : { do: 'jump', c, to: somewhere(c) } });
    else if (driven.length) s.script.push(s.page === 'play' && r.chance(0.6) ? { do: 'kick', c: r.pick(driven), part: r.u(0.2, 1), width: r.u(0.1, 0.9), up: r.chance(0.5) } : { do: 'blink', c: r.pick(driven), hold: r.pick([1, 3, 10]) });
    else s.script.push({ do: 'jump', c, to: somewhere(c) });
    if (s.page === 'play') s.script.push({ do: 'play', frames: r.pick([2, 5, 10, 20]) });
  }
  return s;
}
const nice = (v) => { const p = 10 ** Math.floor(Math.log10(v)); return Number((Math.round((v / p) * 2) / 2 * p).toPrecision(3)) || v; };
function areaOf(def) {
  const g = def.geometry, L = def.regions.reduce((t, q) => t + q.length, 0);
  return !g ? 1 : g.type === 'spherical' ? 4 * Math.PI * ((g.r0 ?? 0) + L) ** 2 : g.type === 'cylindrical' ? 2 * Math.PI * ((g.r0 ?? 0) + L) : Array.isArray(g.area?.values) ? Math.max(...g.area.values) : 1;
}
function cRate(def) {
  const r = def.regions[0], host = Object.values(def.materials[r.material].inserted)[0], g = def.geometry, R = r.length;
  return nice((F * host.cMax * (g?.type === 'spherical' ? (4 / 3) * Math.PI * R ** 3 : g?.type === 'cylindrical' ? Math.PI * R ** 2 : R)) / 3600);
}

// --- what two results differ by, on what a page draws of them: null, or { of, size (of the plot's own range), text }
// gross: the largest current the session has passed, so that a rest's rounding isn't read as a current
export function apart(a, b, { gross, area, bar = 1e-3, only }) {
  let worst = null;
  const say = (of, size, text) => { if (size > bar && (!worst || size > worst.size)) worst = { of, size, text }; };
  for (const [n, p] of Object.entries(b.terminals)) {
    const q = a.terminals[n];
    if (!(Math.abs(q.V - p.V) <= bar * Math.max(0.1, Math.abs(p.V)))) say("a terminal's voltage", Math.abs(q.V - p.V) / Math.max(0.1, Math.abs(p.V)), `${n} at ${q.V} V, not ${p.V}`);
    const far = Math.abs(q.current - p.current), big = Math.max(Math.abs(q.current), Math.abs(p.current));
    if (far > 1e-9 * area + 1e-6 * gross) say("a terminal's current", far / big, `${n} passes ${q.current}, not ${p.current} A${area === 1 ? '/m²' : ''}`);
  }
  if (only === 'terminals') return worst;
  if (a.x.length === b.x.length && a.x.every((x, j) => Math.abs(x - b.x[j]) <= 1e-9 * b.x.at(-1))) {
    for (const n of Object.keys(b.c)) {
      const most = b.c[n].reduce((m, v) => (Number.isFinite(v) ? Math.max(m, v) : m), 0);
      let far = 0, at = 0;
      b.c[n].forEach((v, j) => { const f = Math.abs(v - a.c[n][j]); if (f > far) { far = f; at = j; } });
      if (far > bar * most && far > 1e-9) say('a concentration', far / most, `${n} at ${b.x[at].toPrecision(4)} m: ${a.c[n][at]}, not ${b.c[n][at]} mol/m³ (its most ${most})`);
      // (a level only where there's enough of it to have one: a depleted ion's is its floor's)
      let off = 0, where = 0;
      (b.mu[n] ?? []).forEach((v, j) => { const f = Math.abs(v - a.mu[n][j]) / RT; if (f > off && b.c[n][j] > 1e-6 * most) { off = f; where = j; } });
      if (off > 40 * bar) say('a level', off / 40, `μ̄ of ${n} at ${b.x[where].toPrecision(4)} m off by ${off.toFixed(3)} RT`);
    }
  }
  return worst;
}
// the same device's regions at half their cells' widths (a wire's one cell aside), as check(r) halves them
const finer = (def) => ({ regions: Object.fromEntries(def.regions.filter((r) => { const m = def.materials[r.material]; return !m.conductor || m.inserted; }).map((r) => {
  const given = Object.fromEntries(Object.entries({ ...def.grid, ...r.grid }).filter(([, v]) => v !== undefined)), g = Object.keys(given).length ? given : { hmin: r.length / 1000, hmax: r.length / 20 };
  return [r.name, { ratio: Math.sqrt(g.ratio ?? 1.2), minCells: 2 * (g.minCells ?? 8), ...Object.fromEntries(['hmin', 'hmax', 'hLeft', 'hRight'].filter((k) => g[k] !== undefined).map((k) => [k, g[k] / 2])) }];
})) });
const closedAmounts = (r) => r.amounts.filter((a) => a.closed);
const amountsApart = (a, b, bar) => { for (const p of closedAmounts(b)) { const q = a.amounts.find((x) => x.label === p.label), far = q ? Math.abs(q.amount - p.amount) : 0; if (far > bar * Math.abs(p.amount) + 1e-18) return { of: 'a sealed amount', size: far / Math.abs(p.amount || 1), text: `${p.label}: ${q.amount}, not ${p.amount} mol/m²` }; } return null; };
const codes = (r) => [...new Set((r.warnings ?? []).filter((w) => !w.note).map((w) => w.code))].sort();

// --- a waveform from what each frame was given: knots [t, v], two at one time a jump
class Track {
  constructor() { this.t = []; this.values = []; }
  add(knots, end) {
    const push = (t, v) => {
      const n = this.t.length;
      if (n && this.t[n - 1] === t && this.values[n - 1] === v) return;
      if (n > 1 && this.t[n - 1] === t && this.t[n - 2] === t) { this.values[n - 1] = v; if (this.values[n - 2] === v) { this.t.pop(); this.values.pop(); } return; }
      this.t.push(t); this.values.push(v);
    };
    let last = null;
    for (const [t, v] of knots) {
      if (t > end) { if (last && last[0] < end) push(end, last[1] + ((v - last[1]) * (end - last[0])) / (t - last[0])); return; }
      push(t, v); last = [t, v];
    }
    if (last[0] < end) push(end, last[1]);
  }
  get wave() { return this.values.every((v) => v === this.values[0]) ? this.values[0] : { t: this.t, values: this.values }; }
}

/** Plays a session: { faults, stats }. plant: a fault put in on purpose, to see its check find it. */
export async function play(s, lib, { plant = null, tell = () => {}, limitMs = 60000, calls = null } = {}) {
  const began = cpu(), faults = [], notes = [], stats = { frames: 0, solves: 0, ms: 0, worst: null, refusals: 0, judged: {}, unjudged: {} };
  const fault = (check, what, extra = {}) => { if (!faults.some((f) => f.check === check && f.what === what)) faults.push({ check, what, ...extra, step: doing }); };
  const judged = (c) => { stats.judged[c] = (stats.judged[c] ?? 0) + 1; }, unjudged = (c, why) => { (stats.unjudged[c] ??= {})[why] = (stats.unjudged[c][why] ?? 0) + 1; };
  const late = () => cpu() - began > limitMs;
  let doing = 'loading';
  const unhandled = (e) => fault('error', `unhandled: ${plain(first(e))}`, { text: first(e) });
  process.on('unhandledRejection', unhandled); process.on('uncaughtException', unhandled);
  const quiet = { warn: console.warn, error: console.error };
  console.warn = console.error = () => {};
  let page = null;
  try {
    const J = JSON.stringify, call = (line) => calls?.push(line);
    const { def } = await deviceOf(s.device, lib.root), base = lib.compile(def);
    const at = s.controls.map((c) => c.home), home = s.controls.map((c) => c.home);
    // the definition a page with its sliders there would write
    const defAt = (values) => { const patch = Object.assign({}, ...s.controls.map((c, j) => (c.kind === 'edit' && values[j] !== c.home ? patchOf(c, values[j]) : {}))); return Object.keys(patch).length ? base.edit(patch).definition : base.definition; };
    const driveAt = (values) => { const o = {}; s.controls.forEach((c, j) => { if (c.kind === 'light') o.light = values[j]; else if (c.kind !== 'edit') (o[c.kind] ??= {})[c.terminal] = values[j]; }); return o; };
    // (a run opens, and is reset, at rest: its current is switched on with the next frame)
    const idle = (values) => (s.page === 'play' ? values.map((v, j) => (s.controls[j].kind === 'I' ? 0 : v)) : values);
    const start = async (values, at0 = driveAt(values)) => {
      const dev = lib.compile(defAt(values));
      return s.settle ? { dev, r: dev.advance({ by: s.settle, promise: false }) } : { dev, r: dev.solve(at0) };
    };
    let gross = 0;
    page = await open();
    let last = page.r, good = [...at], opened = null;
    if (!last) return { faults, stats };
    opened = last;
    const seen = (r) => { for (const t of Object.values(r.terminals)) gross = Math.max(gross, Math.abs(t.current)); };
    seen(last); paint(last, page.info);

    // the page: one way to set, edit, advance and reset whatever the engine; each → { r (null on a refusal), info }
    async function open() {
      const p = { r: null, info: null, dev: null };
      if (s.engine === 'loop') {
        const take = (dev, r) => { if (r.ok) { p.r = r; p.dev = dev; return { r, info: r }; } return { r: null, info: r }; };
        p.load = async (values) => { call(`dev = compile(${calls ? J(defAt(values)) : ''}); s = ok(dev.${s.settle ? `advance({ by: ${s.settle}, promise: false })` : `solve(${J(driveAt(idle(values)))})`}) ?? s;`); const f = await start(values, driveAt(idle(values))); return take(f.dev, f.r); };
        p.set = async (changes) => {
          let dev = p.dev, from = p.r;
          for (const c of changes) if (c.kind === 'edit') call(`next = dev.edit(${J(c.patch)}); s = ok(next.carry(s)) ?? s; dev = next;`);
          call(`s = ok(dev.solve({ from: s, ...${J(driveAt(at))} })) ?? s;`);
          for (const c of changes) if (c.kind === 'edit') { const next = dev.edit(c.patch), carried = next.carry(from); if (!carried.ok) return { r: null, info: carried }; dev = next; from = carried; }
          return take(dev, dev.solve({ from, ...driveAt(at) }));
        };
        p.edit = async (patch) => { call(`next = dev.edit(${J(patch)}); s = ok(next.carry(s)) ?? s; dev = next;`); const next = p.dev.edit(patch), c = next.carry(p.r); return take(next, c); };
        p.advance = async (o) => (call(`s = ok(dev.advance({ from: s, ...${J(o)} })) ?? s;`), take(p.dev, p.dev.advance({ from: p.r, ...o })));
        p.device = () => p.dev;
        p.close = () => {};
      } else {
        let heard = null;
        const w = s.engine === 'worker' ? () => workerOf(lib) : null;
        const lv = lib.live(def, { ...(w && { worker: w }), onresult: (r, info) => { heard = { r, info }; } });
        const answer = async (q) => {
          const { result, info } = await q;
          if (heard && heard.info === info && heard.r !== result) fault('picture', 'onresult and the promise gave different results');
          if (!info.failed) p.r = result;
          return { r: info.failed ? null : result, info };
        };
        p.load = async (values, again) => { const drive = driveAt(idle(values)); call(again ? `show(await dev.define(${J(defAt(values))}));` : `dev = live(${J(def)}${w ? ', { worker }' : ''}); show(await dev.ready);`); if (Object.keys(drive).length) call(`show(await dev.set(${J(drive)}));`); const q = again ? lv.define(defAt(values)) : lv.ready; const f = await answer(q); if (!f.r) return f; return Object.keys(drive).length ? answer(lv.set(drive)) : f; };
        // (a burst: every event's call made before any is answered)
        p.set = async (changes) => { let out; call(`for (const q of [${changes.map((c) => (c.kind === 'edit' ? `dev.edit(${J(c.patch)})` : `dev.set(${J(c.drive)})`)).join(', ')}]) show(await q);`); const all = changes.map((c) => (c.kind === 'edit' ? lv.edit(c.patch) : lv.set(c.drive))); for (const q of all) out = await answer(q); return out; };
        p.edit = async (patch) => (call(`show(await dev.edit(${J(patch)}));`), answer(lv.edit(patch)));
        p.advance = async (o) => (call(`show(await dev.advance(${J(o)}));`), answer(lv.advance(o)));
        p.device = () => lv.device;
        p.close = () => { lv.close(); };
        p.live = lv;
      }
      const f = await timed('load', () => p.load(at));
      p.info = f?.info;
      if (!f?.r) refusal(f?.info, 'load');
      return p;
    }
    async function timed(kind, fn) {
      const t = cpu();
      let out;
      try { out = await fn(); } catch (e) {
        // (a wrong call throws a CallError: from a page that asked for nothing wrong, a fault)
        out = { r: null, info: { failed: true, reason: first(e), error: first(e), thrown: !['CallError', 'DefinitionError', 'KitError'].includes(e?.name) } };
      }
      if (plant === 'throw' && kind !== 'load') Promise.reject(new Error('planted'));
      if (plant === 'slow' && kind === 'frame') { const until = cpu() + 400; while (cpu() < until); }
      const ms = cpu() - t;
      stats.ms += ms;
      const d = out?.r?.diagnostics ?? {}, steps = (d.accepted ?? 0) + (d.rejected ?? 0);
      if (kind === 'frame') { stats.frames++; stats.steps = (stats.steps ?? 0) + steps; (stats.each ??= []).push(ms); } else stats.solves++;
      if (!stats.worst || ms > stats.worst.ms) stats.worst = { kind, ms: Math.round(ms), steps, at: doing };
      return out;
    }
    // what a page draws of each answer
    function paint(r, info) {
      try {
        const line = lib.statusLine(info);
        if (typeof line !== 'string') fault('picture', 'statusLine gave no string');
        if (!r) return;
        for (const [n, t] of Object.entries(r.terminals)) if (!Number.isFinite(t.V) || !Number.isFinite(t.current)) fault('picture', "a terminal's reading isn't a number", { text: `${n}: ${t.V} V, ${t.current}` });
        if (r.species.some((q) => q.z !== 0)) { const svg = lib.bandDiagram(r); if (/NaN|Infinity|undefined/.test(svg)) fault('picture', 'the level diagram has a NaN in it'); }
      } catch (e) { fault('picture', `drawing threw: ${plain(first(e))}`, { text: first(e) }); }
    }
    // is the picture of the sliders as they stand?
    function faithful(r) {
      if (!r) return;
      judged('picture');
      const u = r.state.controls;
      s.controls.forEach((c, j) => {
        if (c.kind === 'V' && !(Math.abs(r.terminals[c.terminal].V - at[j]) < 1e-6 * Math.max(1, Math.abs(at[j])))) fault('picture', "the answer isn't at the slider's voltage", { text: `${c.terminal} at ${r.terminals[c.terminal].V}, the slider at ${at[j]} V` });
        if (c.kind === 'I' && !(Math.abs(r.terminals[c.terminal].current - at[j]) <= 1e-2 * Math.abs(at[j]) + 1e-9 * s.area + 1e-6 * gross)) fault('picture', "the answer isn't at the slider's current", { text: `${c.terminal} passes ${r.terminals[c.terminal].current}, the slider at ${at[j]}` });
        if (c.kind === 'light' && Object.values(r.light).some((l) => Math.abs(l.multiple - at[j]) > 1e-9)) fault('picture', "the answer isn't at the slider's light", { text: `${JSON.stringify(Object.values(r.light).map((l) => l.multiple))}, the slider at ${at[j]}` });
        if (u === undefined) fault('picture', 'a state with no controls');
      });
    }
    let dead = false, stuck = 0;
    function refusal(info, where) {
      stats.refusals++;
      const why = info?.reason ?? info?.error;
      if (plant === 'mute' && info) info = { ...info, code: undefined };
      if (!info || !why) fault('error', `a failure with no reason (${where})`);
      else if (info.error || info.thrown) fault('error', `${info.thrown ? 'threw' : 'refused as a wrong call'} (${where}): ${plain(why)}`, { text: why });
      else if (!info.code || !why.includes(info.code)) fault('error', `a refusal without its code (${where})`, { text: why });
    }
    // a limit's sentence names a current: less than the one refused, and one the device does pass (its fix's "Hold I: { … }", solved)
    async function limitTrue(info) {
      if (!/^limit/.test(info?.code ?? '')) return;
      const amps = [...String(info.reason).matchAll(/([-−]?\d[\d.]*(?:e[-+]?\d+)?) A(?=[/ ).:,]|$)/g)].map((m) => Math.abs(Number(m[1].replace('−', '-')))), [asked, named] = /can be kept up steadily, not/.test(info.reason) ? [amps[1], amps[0]] : /it takes about|it gives about|out at about/.test(info.reason) ? [amps[0], amps.at(-1)] : [];
      if (named !== undefined && asked !== undefined) {
        judged('limits');
        if (named > 1.01 * asked) fault('warning', `${info.code}: it says the device passes more than the current it refused`, { size: named / asked - 1, text: info.reason });
      }
      const less = /I: \{ (?:(\w+)|'([^']+)'): ([-\d.e+]+) \}/.exec(info.fix ?? ''), terminal = less?.[1] ?? less?.[2];
      if (!less || late() || s.settle || s.controls.some((c) => c.terminal === terminal && c.kind !== 'I')) return;
      const drive = driveAt(at), held = { ...drive, I: { ...drive.I, [terminal]: Number(less[3]) } }, r = lib.compile(defAt(at)).solve(held);
      judged('limits');
      if (!r.ok && !r.reason.includes('steady.charging')) fault('warning', `${info.code}: the smaller current it says to hold is refused too`, { text: `${info.fix} | then: ${r.reason}` });
    }
    // a refusal at the sliders' setting: does a fresh page answer there?
    async function refused(info, where) {
      refusal(info, where);
      if (info?.error) return;
      await limitTrue(info);
      const code = info?.code ?? 'no code', held = s.controls.every((c, j) => c.kind !== 'I' || at[j] === 0);
      let f = null;
      if (late()) { unjudged('refused', `${code}: out of time for a fresh page`); return; }
      try { f = await start(at); } catch { /* its own refusal, told above */ }
      judged('refused');
      const text = `${info.reason} | ${info.detail ?? ''}`.slice(0, 500);
      if (f?.r.ok) fault('refused', `${code} (${where}), where a fresh page answers`, { code, text });
      else fault('refused', `${code} (${where}), a fresh page too${/^limit|steady/.test(code) ? `: a limit${held ? ', at held voltages' : ''}` : ''}`, { code, text });
    }

    // a fresh page's answer at these settings beside this one
    const unloaded = (r) => closedAmounts(r).length === 0;
    async function beside(r, values, against, where) {
      let b = against;
      if (!b) { let f; try { f = await start(values); } catch (e) { unjudged('back', `a fresh page refuses: ${plain(first(e))}`); return; } if (!f.r.ok) { fault('refused', `${f.r.code} on a fresh page, where this one answers`, { code: f.r.code, text: f.r.detail ?? f.r.reason }); return; } b = f.r; }
      const moved = amountsApart(r, b, 1e-6);
      if (moved && !against) { unjudged('back', 'what it holds sealed is its own'); return; }
      judged('back');
      const said = new Set([...codes(r), ...codes(b)]), told = ['solve.frozen', 'solve.slow', 'solve.unbounded', 'carry.amount', 'cold.sealed'].filter((c) => said.has(c));
      const far = apart(r, b, { gross, area: s.area }) ?? moved;
      if (!far) {
        if (!against) onFiner(b, where);
        // the same picture: does it say the same of it?
        if (b.kind === 'solve' && r.kind === 'solve') {
          judged('warning');
          const [x, y] = [codes(r), codes(b)].map((q) => q.filter((c) => !/^(cold|carry)\./.test(c)));
          const more = x.filter((c) => !y.includes(c)), less = y.filter((c) => !x.includes(c));
          if (more.length) fault('warning', `still says ${more.join(', ')} ${where}, which a fresh page doesn't`, { text: r.warnings.find((w) => w.code === more[0]).message });
          if (less.length) fault('warning', `doesn't say ${less.join(', ')} ${where}, which a fresh page does`, { text: b.warnings.find((w) => w.code === less[0]).message });
        }
        return;
      }
      if (told.length) { notes.push(`${where}: ${far.text}, said (${told.join(', ')})`); unjudged('back', `apart, and said: ${told.join(', ')}`); return; }
      if (moved) { fault('back', `${moved.of} isn't what it was ${where}`, { size: moved.size, text: `${moved.text}${far !== moved ? `; ${far.text}` : ''}` }); return; }
      const two = await rests(r, b);
      if (two) { unjudged('back', 'two steady states'); fault('two rests', `${two} ${where}`, { size: far.size, text: far.text }); } else fault('back', `${far.of} ${where}`, { size: far.size, text: far.text });
    }
    // the same setting on a grid twice as fine: a reading over 3% off with nothing said of it is a wrong picture unsaid
    let halved = 0;
    function onFiner(r, where) {
      if (halved++ > 1 || late()) return;
      const dev = lib.compile(defAt(at));
      let f;
      try { f = dev.regrid(finer(dev.definition)); } catch (e) { unjudged('grid', `refused: ${plain(first(e))}`); return; }
      const r1 = dev.solve({ from: clone(r.state) }), c = f.carry(r1), q = c.ok ? f.solve({ from: c }) : c;
      if (!q.ok) { unjudged('grid', `the finer one refuses: ${q.code}`); return; }
      judged('grid');
      const off = apart(plant === 'coarse' ? { terminals: Object.fromEntries(Object.entries(r1.terminals).map(([n, t]) => [n, { V: t.V, current: 1.1 * t.current }])) } : r1, q, { gross, area: s.area, bar: 0.03, only: 'terminals' }), said = codes(r1).filter((c) => /^(grid|layer|solve|statistics)\./.test(c));
      if (off && said.length) unjudged('grid', `over 3% off, and said: ${said.join(', ')}`);
      else if (off) fault('warning', `${off.of} over 3% off a grid twice as fine, and nothing says so`, { size: off.size, text: `${off.text} (on the finer grid) ${where}` });
    }
    // Two answers at one setting. Both steady by check's ledgers, each kept by a second solve from it, here and on a grid twice as fine, and still apart: the
    // device has two rests (a switch, a membrane that holds either way), and where a page ends is its history's. Else one of them is no answer.
    async function rests(a, b) {
      try {
        const alone = [a, b].map((r) => { const dev = lib.compile(defAt(at)), from = { ...clone(r.state) }; return { dev, from }; }), kept = alone.map(({ dev, from }) => dev.solve({ from, newtonOnly: true }));
        if (!kept.every((q) => q.ok) || !apart(kept[0], kept[1], { gross, area: s.area })) return null;
        if (kept.some((q) => lib.check(q, { refine: false }).items.some((it) => it.ok === false))) return null;
        const fine = kept.map((q, j) => { const { dev } = alone[j], next = dev.regrid(finer(dev.definition)), c = next.carry(q); return c.ok ? next.solve({ from: c }) : c; });
        if (!fine.every((q) => q.ok) || !apart(fine[0], fine[1], { gross, area: s.area })) return null;
        const firm = kept.map((q, j) => { const st = alone[j].dev.stability({ from: q }); return st.ok ? st.stable : null; });
        return `two steady states, ${firm.every((v) => v === true) ? 'both stable' : firm.some((v) => v === false) ? `${firm[0] === false ? 'this page' : 'a fresh page'} on an unstable one` : 'their stability not told'}`;
      } catch (e) { notes.push(`two answers, not told apart: ${first(e)}`); return null; }
    }

    // --- one move of the sliders, solved (a solve page), or handed to the next frame (a play page)
    const changeOf = (j, v) => { const c = s.controls[j]; return c.kind === 'edit' ? { kind: 'edit', patch: patchOf(c, v) } : { kind: c.kind, drive: c.kind === 'light' ? { light: v } : { [c.kind]: { [c.terminal]: v } } }; };
    async function solved(moves) {
      for (const m of moves) at[m.c] = m.to;
      const out = await timed('solve', () => page.set(moves.map((m) => changeOf(m.c, m.to))));
      paint(out.r, out.info);
      if (plant === 'late' && out.r) at[moves.at(-1).c] += 1e-3;
      if (out.r) { seen(out.r); faithful(out.r); good = [...at]; last = out.r; return true; }
      await refused(out.info, 'a solve');
      // the slider comes back to where it last answered
      const back = moves.map((m) => m.c).filter((c, i, all) => all.indexOf(c) === i && at[c] !== good[c]).map((c) => ({ c, to: good[c] }));
      for (const m of back) at[m.c] = m.to;
      if (back.length) {
        const again = await timed('solve', () => page.set(back.map((m) => changeOf(m.c, m.to))));
        judged('recovers');
        if (!again.r || plant === 'stuck') fault('refused', "the page doesn't come back once the slider does (a solve)", { text: again.info?.reason });
        else { last = again.r; await beside(last, at, unloaded(last) ? null : undefined, 'after a refusal'); }
      }
      return false;
    }

    // --- frames
    let seg = null, used = null, clock = null, judgedCalls = 0;
    const REF = { maxAttempts: 3000 }; // (a reference that needs more is no answer in time: unjudged)
    const begin = () => { seg = null; };
    async function frame(kick = null) {
      const r0 = page.r, t0 = r0.time ?? 0;
      if (clock === null) clock = t0;
      clock += s.by;
      const to = s.pace === 'clock' ? clock : t0 + s.by;
      if (!(to > t0)) return true;
      const o = { to, promise: s.promise, ...(s.budgetMs !== null && { budgetMs: s.budgetMs }) }, given = [];
      s.controls.forEach((c, j) => {
        if (c.kind === 'edit') return;
        const was = used?.[j] ?? at[j], v = at[j];
        let knots = s.feed === 'ramp' && was !== v ? [[t0, was], [to, v]] : [[t0, v]];
        if (kick && kick.c === j) { const t1 = t0 + kick.width * (to - t0); knots = [[t0, v + kick.by], [t1, v + kick.by], [t1, v], [to, v]]; }
        given.push({ c, j, knots });
        // ('once': a drive is named when it changes, and the state's own goes on)
        if (s.feed === 'once' && used && was === v && !(kick && kick.c === j)) return;
        const value = knots.length === 1 ? v : { t: knots.map((q) => q[0]), values: knots.map((q) => q[1]) };
        if (c.kind === 'light') o.light = value; else (o[c.kind] ??= {})[c.terminal] = value;
      });
      if (plant === 'slip' && stats.frames % 7 === 3) { const g = given.find((q) => q.c.kind === 'V'); if (g) { o.V ??= {}; o.V[g.c.terminal] = g.knots[0][1] + 0.02; } }
      const out = await timed('frame', () => page.advance(o));
      paint(out.r, out.info);
      seg ??= { r0, tracks: given.map(() => new Track()), ends: [], rows: [], steps: 0, cpu: 0 };
      if (!out.r) {
        const tried = { ...seg, tracks: given.map((g, i) => { const t = new Track(); t.t = [...seg.tracks[i].t]; t.values = [...seg.tracks[i].values]; t.add(g.knots, to); return t; }) };
        await frameRefused(out.info, tried, given, to);
        return false;
      }
      stuck = 0;
      const r = out.r, d = r.diagnostics;
      given.forEach((g, i) => seg.tracks[i].add(g.knots, r.time));
      const done = r.time >= to - 1e-9 * Math.abs(to);
      used = given.reduce((all, g) => { const k = g.knots.at(-1), p = g.knots[0]; all[g.j] = done || g.knots.length === 1 ? k[1] : g.knots.length === 2 ? p[1] + ((k[1] - p[1]) * (r.time - t0)) / (to - t0) : r.time - t0 > kick.width * (to - t0) ? at[g.j] : at[g.j] + kick.by; return all; }, {});
      seg.ends.push(r.time); seg.rows.push(r); seg.steps += (d.accepted ?? 0) + (d.rejected ?? 0); seg.given = given;
      seen(r); good = [...at]; last = r;
      if (done) faithful(r);
      return true;
    }
    const asCall = (g, extra) => { const o = { from: g.r0, ...extra }; g.given.forEach(({ c }, i) => { const v = g.tracks[i].wave; if (c.kind === 'light') o.light = v; else (o[c.kind] ??= {})[c.terminal] = v; }); return o; };
    async function frameRefused(info, tried, given, to) {
      refusal(info, 'a frame');
      await limitTrue(info);
      if (info?.error) { dead = ++stuck > 2; return; }
      judged('refused');
      const code = info?.code ?? 'no code', text = `${info.reason} | ${info.detail ?? ''}`.slice(0, 500);
      let one = null;
      tell(`${doing}, judging it`);
      try { if (!late()) one = page.local().advance(asCall({ ...tried, given }, { to, promise: s.promise })); } catch (e) { one = { ok: false, code: first(e) }; }
      tell(doing);
      if (!one) unjudged('refused', `${code}: out of time for one call`);
      else if (one.ok) fault('refused', `${code} (a frame), where one call runs the same`, { code, text });
      else fault('refused', `${code} (a frame), one call too${/^limit|steady/.test(code) ? ': a limit' : ''}`, { code, text });
      stuck++;
      // the sliders back to where the last frame ran, and on
      at.splice(0, at.length, ...good);
      clock = null; used = null; begin();
      const r0 = page.r, again = await timed('frame', () => page.advance({ by: s.by, promise: s.promise, ...driveAt(at) }));
      judged('recovers');
      if (again.r) { last = again.r; stuck = 0; return; }
      // (a full battery at its current stays full: with no current it must rest)
      const drive = driveAt(s.controls.map((c, j) => (c.kind === 'I' ? 0 : at[j]))), rest = await timed('frame', () => page.advance({ by: s.by, promise: s.promise, ...drive }));
      if (rest.r) { last = rest.r; s.controls.forEach((c, j) => { if (c.kind === 'I') at[j] = 0; }); good = [...at]; stuck = 0; return; }
      fault('refused', `${code}: the run doesn't go on once the slider is back (a frame)`, { code, text: rest.info?.reason });
      dead = page.r === r0;
    }
    // the frames since the last cut, against the same drive as one call
    async function oneCall() {
      try { await oneCallOf(); } finally { tell(doing); }
    }
    async function oneCallOf() {
      const g = seg;
      begin();
      // (a hardware drag cuts a run at every event: the stretches long enough to draw are judged, the first eight)
      if (!g || g.ends.length < 4 || late() || judgedCalls++ >= 8) return;
      const local = page.local(), times = g.ends, to = times.at(-1), since = cpu();
      tell(`${doing}, judging it`);
      let one;
      try { one = local.advance(asCall(g, { to, promise: true, numerics: REF, record: { times } })); } catch (e) { fault('frames', `one call refuses what frames ran as a wrong call: ${plain(first(e))}`, { text: first(e) }); return; }
      const took = cpu() - since;
      if (one.code === 'advance.steps') { unjudged('frames', 'one call takes over 3000 steps'); return; }
      if (!one.ok) { judged('refused'); fault('refused', `${one.code} in one call${s.promise ? '' : ', promised'}, where frames run the same`, { code: one.code, text: one.detail ?? one.reason }); return; }
      judged('frames');
      const bar = s.promise ? 0.01 : 0.03;
      const loudest = Math.max(...Object.values(one.trace.terminals).flatMap((t) => t.current.slice(-times.length).map(Math.abs)));
      // the worst point of any terminal's two curves: what rows read beside a call's trace, at its time or (near, s) as soon before or after: where a curve runs
      // off upright, a host's last sites going, an error in time alone isn't one a chart shows. Not across a jump, whose two sides are apart.
      const t = { of: (call) => { const m = new Map(call.trace.t.map((x, i) => [x, i])); return (x) => m.get(x) ?? call.trace.t.reduce((best, y, i) => (Math.abs(y - x) < Math.abs(call.trace.t[best] - x) ? i : best), 0); } };
      const jumps = new Set(g.tracks.flatMap((k) => k.t.filter((x, i) => k.t[i + 1] === x))), from = g.r0.time ?? 0;
      const sides = (x, near) => (near ? [...(x - near > from ? [x - near] : []), ...(jumps.has(x) ? [] : [x + near])] : []);
      const worstOf = (rows, call, near = 0) => {
        let worst = null;
        const row = t.of(call);
        for (const n of Object.keys(call.terminals)) for (const of of ['V', 'current']) {
          const all = call.trace.terminals[n][of], ref = times.map((x) => all[row(x)]), most = ref.reduce((m, v) => Math.max(m, Math.abs(v)), 0), lo = Math.min(...ref), hi = Math.max(...ref);
          // (the range a page's chart has: the swing for a voltage, from zero for a current)
          const range = of === 'V' ? Math.max(hi - lo, 0.01) : Math.max(most, 1e-2 * loudest, 1e-6 * gross, 1e-9 * s.area);
          rows(n, of).forEach((v, j) => {
            const about = [ref[j], ...sides(times[j], near).map((x) => all[row(x)]).filter(Number.isFinite)], far = Math.max(0, Math.min(...about) - v, v - Math.max(...about)) / range;
            // (a current as small as the reference's own scale, rtol·|I| + currentAtol, is nobody's reading)
            if (of === 'current' && far * range < 4 * (call.trace.terminals[n].currentScale?.[row(times[j])] ?? 0)) return;
            if (!(far <= bar) && (!worst || far > worst.size)) worst = { of, j, size: far, text: `${n}'s ${of} at ${times[j].toPrecision(5)} s: ${v}, ${ref[j]} in one call (the chart's range ${range.toPrecision(3)})` };
          });
        }
        return worst;
      }, drawn = (n, of) => g.rows.map((r) => r.terminals[n][of]), traced = (q) => { const row = t.of(q); return (n, of) => times.map((x) => q.trace.terminals[n][of][row(x)]); };
      let worst = worstOf(drawn, one) ?? amountsApart(g.rows.at(-1), one, 0.01), ref = one;
      const near = 0.005 * (to - from);
      if (worst) {
        // (who is off? a reference ten times tighter judges both, run on a moment past the end)
        const on = { ...g, tracks: g.tracks.map((k) => { const w = new Track(); w.t = [...k.t, to + near]; w.values = [...k.values, k.values.at(-1)]; return w; }) };
        const q = local.advance(asCall(on, { to: to + near, promise: true, rtol: 1e-4, numerics: REF, record: { times: [...new Set(times.flatMap((x) => [x, ...sides(x, near)]))].filter((x) => x > from && x <= to + near).sort((a, b) => a - b) } }));
        if (q.ok) { ref = q; worst = worstOf(drawn, q, near) ?? amountsApart(g.rows.at(-1), one, 0.01); const own = worstOf(traced(one), q, near); if (own) fault('frames', 'one call breaks its own promise', { size: own.size, text: own.text }); if (!worst) unjudged('frames', 'the reference was off, or only its moment'); }
        else { unjudged('frames', `off, and a tighter reference refuses: ${q.code}`); worst = null; }
      }
      if (worst) {
        const what = worst.of === 'V' ? 'a voltage' : worst.of === 'current' ? 'a current' : worst.of, by = codes(g.rows[worst.j ?? g.rows.length - 1]).concat(codes(g.rows.at(-1))).filter((c) => /^advance\./.test(c) && !['advance.budget', 'advance.behind'].includes(c));
        if (by.length) { unjudged('frames', `off, and said: ${[...new Set(by)].join(', ')}`); notes.push(worst.text); }
        else {
          const p = s.promise ? null : local.advance(asCall(g, { to, promise: false, record: { times } })), loose = p?.ok ? worstOf(traced(p), ref, near) : null;
          if (loose && loose.size > 0.5 * worst.size) fault('loose', `${what} off, one call without the promise too`, { size: worst.size, text: worst.text });
          else fault('frames', `${what} off in frames, where one call ${s.promise ? 'is right, under the promise' : 'without the promise is right'}`, { size: worst.size, text: worst.text });
        }
      }
      // (frames without the promise beside one call without it: a promised call's steps would hide frames that crawl)
      const alike = s.promise ? one : local.advance(asCall(g, { to, promise: false, numerics: REF })), count = (q) => (q.ok ? (q.diagnostics.accepted ?? 0) + (q.diagnostics.rejected ?? 0) : NaN), oneSteps = count(alike);
      if (!alike.ok) { unjudged('speed', `one call without the promise: ${alike.code}`); return; }
      judged('speed');
      stats.pairs = [...(stats.pairs ?? []), { frames: times.length, steps: g.steps, one: oneSteps, ms: Math.round(took) }];
      if (g.steps > 300 && g.steps > 2 * oneSteps) fault('slow', `frames take over twice one call's steps (${s.promise ? 'the promise on' : 'promise: false'})`, { size: g.steps / oneSteps, text: `sliders ${s.feed}: ${g.steps} steps in ${times.length} frames, ${oneSteps} in one call` });
    }
    // (the device at the present hardware on this thread, whatever the engine: its states cross)
    page.local = () => (s.engine === 'worker' ? lib.compile(page.device().definition) : page.device());

    async function spectrum() {
      const dev = page.local(), from = last.state.status === 'steady' ? last : null;
      let r = from;
      if (!r) { r = dev.solve({ from: clone(last.state), ...driveAt(at) }); if (!r.ok) { unjudged('spectrum', `no rest to read it at: ${r.code}`); return; } }
      const c = s.controls.find((q) => q.terminal), f = [1e-2, 10, 1e4, 1e7];
      if (!c) { unjudged('spectrum', 'no slider on a terminal to read it at'); return; }
      const z = dev.impedance({ from: from && s.engine !== 'worker' ? r : r.state, terminal: c.terminal, f });
      stats.solves++;
      if (z.code === 'call.refused') { unjudged('spectrum', 'nothing to read there'); return; }
      if (!z.ok) { fault('refused', `${z.code} (a spectrum)`, { code: z.code, text: z.detail ?? z.reason }); return; }
      judged('spectrum');
      if (![...z.Z.re, ...z.Z.im].every(Number.isFinite)) fault('picture', 'a spectrum with a NaN in it');
    }

    // --- the script
    for (const [j, g] of s.script.entries()) {
      doing = `${j + 1}. ${tellOf(s, g)}`;
      tell(doing);
      if (dead || late()) break;
      await act(g);
    }
    async function act(g) {
      if (g.do === 'drag' || g.do === 'jump') {
        const from = at[g.c], c = s.controls[g.c], n = g.moves ?? 1, way = Array.from({ length: n }, (_, k) => (k === n - 1 ? g.to : snap(c, c.log && from > 0 ? from * (g.to / from) ** ((k + 1) / n) : from + ((g.to - from) * (k + 1)) / n)));
        if (s.page === 'solve') {
          for (let k = 0; k < way.length; k += g.burst ?? 1) if (!(await solved(way.slice(k, k + (g.burst ?? 1)).map((to) => ({ c: g.c, to })))) || late()) return;
          if (g.do === 'jump' || (g.to !== c.home && (g.to === c.lo || g.to === c.hi))) if (unloaded(last) && !late()) await beside(last, at, null, "at a slider's end");
          return;
        }
        for (const to of way) { if (dead || late()) return; if (!(await moved([{ c: g.c, to }], g.burst ?? 1))) return; }
      } else if (g.do === 'flurry') {
        if (s.page === 'solve') await solved(g.moves);
        else await moved(g.moves, 1);
      } else if (g.do === 'play') {
        if (s.page === 'play') for (let k = 0; k < g.frames && !dead && !late(); k++) if (!(await frame())) return;
      } else if (g.do === 'pause') {
        clock = null;
        if (g.then) await moved([{ c: g.then.c, to: g.then.to }], 0);
      } else if (g.do === 'reset') {
        await oneCall();
        const out = await timed('solve', () => page.load(at, true));
        clock = null; used = null;
        paint(out.r, out.info);
        if (!out.r) { await refused(out.info, 'a reset'); return; }
        last = out.r; good = [...at]; if (s.page === 'solve') faithful(last);
      } else if (g.do === 'kick') {
        const c = s.controls[g.c], top = s.kick?.[c.terminal] ?? (c.hi - c.lo) * 0.5;
        if (s.page === 'play') await frame({ c: g.c, by: (g.up ? 1 : -1) * g.part * (c.kind === 'light' && !g.up ? at[g.c] : top), width: g.width });
      } else if (g.do === 'blink') {
        const was = at[g.c], to = s.controls[g.c].kind === 'light' ? 0 : s.controls[g.c].home;
        if (s.page === 'solve') { if (await solved([{ c: g.c, to }])) await solved([{ c: g.c, to: was }]); return; }
        at[g.c] = to;
        for (let k = 0; k < g.hold && !dead; k++) if (!(await frame())) return;
        at[g.c] = was;
        await frame();
      } else if (g.do === 'spectrum') await spectrum();
    }
    // sliders moved while it runs: a drive waits for the next frame, hardware is an edit now
    async function moved(moves, frames) {
      for (const m of moves) {
        at[m.c] = m.to;
        if (s.controls[m.c].kind !== 'edit') continue;
        await oneCall();
        const was = last, out = await timed('solve', () => page.edit(patchOf(s.controls[m.c], m.to)));
        paint(out.r, out.info);
        if (!out.r) {
          refusal(out.info, 'an edit');
          if (!out.info?.error) { judged('refused'); fault('refused', `${out.info.code} (an edit)`, { code: out.info.code, text: `${out.info.reason} | ${out.info.detail ?? ''}`.slice(0, 500) }); }
          at[m.c] = good[m.c];
          continue;
        }
        if (was.state.status !== 'steady' && Math.abs((out.r.time ?? 0) - (was.time ?? 0)) > 1e-9 * Math.abs(was.time ?? 0)) fault('back', "an edit between frames moved the run's clock", { text: `${was.time} s, then ${out.r.time}` });
        last = out.r; good[m.c] = at[m.c];
      }
      for (let k = 0; k < frames; k++) if (!(await frame())) return false;
      return true;
    }
    await oneCall();

    // --- every slider home, and left to rest
    doing = 'coming home';
    if (late()) { fault('slow', `the session ran past ${limitMs / 1000} s`, { size: limitMs, text: `${stats.frames} frames, ${stats.solves} solves` }); return finish(); }
    if (dead) return finish();
    if (s.page === 'solve') {
      const away = at.map((v, c) => ({ c, to: home[c] })).filter((m) => at[m.c] !== m.to);
      if (!away.length || (await solved(away))) {
        // (a last event that changes nothing: what is said then is of this state, not of the way here)
        const c = s.controls.findIndex((q) => q.kind !== 'edit'), still = c < 0 ? null : await timed('solve', () => page.set([changeOf(c, home[c])]));
        if (still?.r) last = still.r;
        if (plant === 'drift') last = { ...view(last), terminals: Object.fromEntries(Object.entries(last.terminals).map(([n, t]) => [n, { ...t, V: t.V + 5e-3 }])) };
        if (plant === 'stale') last = { ...view(last), warnings: [...last.warnings, { code: 'grid.error', message: 'planted' }] };
        await beside(last, at, opened, 'back at its first settings');
      } else fault('refused', "the way home is refused, where the page opened", {});
    } else if (!s.settle) {
      for (const [c, v] of home.entries()) if (at[c] !== v) await moved([{ c, to: v }], 0);
      const dev = page.local(), r = dev.solve({ from: s.engine === 'worker' ? clone(last.state) : last, ...driveAt(at) });
      stats.solves++;
      // (a rest the page asks for after a run: the device's own, wherever nothing is sealed or its contents were moved by the run)
      if (!r.ok) { refusal(r, 'left to rest'); judged('refused'); const f = await start(at); fault('refused', `${r.code} (left to rest), ${f.r.ok ? 'where a fresh page answers' : 'a fresh page too'}`, { code: r.code, text: r.detail ?? r.reason }); } else {
        last = r;
        if (unloaded(r)) await beside(r, at, null, 'left to rest after a run'); else unjudged('back', 'what it holds sealed is the run\'s');
      }
    }
    return finish();
    function view(r) { return { kind: r.kind, terminals: r.terminals, x: r.x, c: r.c, mu: r.mu, amounts: r.amounts, warnings: r.warnings, state: r.state }; }
    function finish() {
      const e = (stats.each ?? []).sort((a, b) => a - b), mid = e.length ? e[e.length >> 1] : 0, mode = `${s.promise ? 'the promise on' : 'promise: false'}, ${s.budgetMs === null ? 'no budget' : 'on a budget'}`;
      if (e.length > 5 && mid > 60) fault('slow', `the middle frame of a run takes over 60 ms (${mode})`, { size: mid, text: `${mid.toFixed(0)} ms of CPU, ${((stats.steps ?? 0) / stats.frames).toFixed(0)} steps a frame, ${last?.x?.length} nodes, sliders ${s.feed}` });
      else if (stats.worst?.kind === 'frame' && stats.worst.ms > 1000) fault('slow', `one frame takes over 1 s (${mode})`, { size: stats.worst.ms, text: `${stats.worst.ms} ms, ${stats.worst.steps} steps, at ${stats.worst.at}` });
      if (stats.worst?.kind === 'solve' && stats.worst.ms > 2000) fault('slow', 'one answer to a slider takes over 2 s', { size: stats.worst.ms, text: `${stats.worst.ms} ms at ${stats.worst.at}` });
      return { faults, stats, notes };
    }
  } catch (e) {
    // (the fuzzer's own, or the library's thrown where a page would not be calling)
    fault('error', `threw in the session: ${plain(first(e))}`, { text: String(e?.stack ?? e).split('\n').slice(0, 4).join(' | ') });
    return { faults, stats, notes };
  } finally {
    try { page?.close(); } catch { /* closing twice */ }
    await new Promise((r) => setTimeout(r, 0));
    Object.assign(console, quiet);
    process.off('unhandledRejection', unhandled); process.off('uncaughtException', unhandled);
    delete stats.each;
  }
}

const num = (v) => Number(v.toPrecision(4));
export const tellOf = (s, g) => {
  const c = (j) => { const q = s.controls[j]; return q.kind === 'edit' ? q.paths[0][0] + (q.paths.length > 1 ? ' …' : '') : q.kind === 'light' ? 'light' : `${q.kind}.${q.terminal}`; }, to = (m) => `${c(m.c)} to ${num(m.to)}${s.controls[m.c].kind === 'edit' ? '×' : ''}`;
  return g.do === 'drag' ? `drag ${to(g)} in ${g.moves}${g.burst > 1 ? `, ${g.burst} at a time` : ''}` : g.do === 'jump' ? `jump ${to(g)}` : g.do === 'flurry' ? `at once ${g.moves.map(to).join(', ')}` : g.do === 'play' ? `play ${g.frames}` : g.do === 'pause' ? `pause${g.then ? `, jump ${to(g.then)}` : ''}` : g.do === 'kick' ? `kick ${c(g.c)} ${g.up ? 'up' : 'down'} ${num(g.part)} for ${num(g.width)} of a frame` : g.do === 'blink' ? `${c(g.c)} off and on (${g.hold})` : g.do;
};
// the gesture's kind and what it moves, for a cause
export const sort = (s, g) => { const w = (j) => s.controls[j].what; return g.do === 'flurry' ? `several at once` : g.do === 'pause' ? (g.then ? `${w(g.then.c)} while paused` : 'pause') : g.c !== undefined ? `${g.do === 'jump' ? 'drag' : g.do} ${w(g.c)}` : g.do; };

/** The shortest session that still has the fault: gestures and frames taken out while it stays. */
export async function shrink(s, id, lib, options = {}, { tries = 30, ms = 60000 } = {}) {
  let best = s, left = tries;
  const began = cpu(), has = async (t) => { if (left-- <= 0 || cpu() - began > ms) return false; const { faults } = await play(t, lib, { ...options, limitMs: 20000 }); return faults.some((f) => idOf(f) === id); };
  const cut = async (t) => { if (await has(t)) { best = t; return true; } return false; };
  if (!(await has(s))) return { s, again: false };
  if (best.script.length > 1) await cut({ ...best, script: [] });
  for (let size = best.script.length >> 1; size >= 1; size >>= 1) for (let j = best.script.length - size; j >= 0; j -= size) if (best.script.length) await cut({ ...best, script: best.script.filter((_, q) => q < j || q >= j + size) });
  for (const [j, g] of best.script.entries()) {
    if (g.moves > 1) await cut({ ...best, script: best.script.map((q, i) => (i === j ? { ...q, moves: 1, burst: 1 } : q)) });
    for (let n = g.frames >> 1; n >= 1 && (await cut({ ...best, script: best.script.map((q, i) => (i === j ? { ...q, frames: n } : q)) })); n >>= 1);
  }
  if (best.engine === 'worker') await cut({ ...best, engine: 'live' });
  return { s: best, again: true };
}
export const idOf = (f) => `${f.check}: ${f.what}`;
