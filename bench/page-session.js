// One page's session (bench/pages.js): a device, the sliders an author would give it, what a hand does to them, and the
// verdicts. A session is plain data, drawn from its number alone, so any part of it can be taken out and the rest played
// again: that is how a fault is cut down to the few moves that make it.
//
//   page      'solve' (a slider solves: live's set and edit) or 'play' (frames of advance, the sliders read each frame)
//   engine    'live' (live() on the page's thread), 'worker' (live() with its Worker), 'loop' (the page's own: docs' advance loop, edit and carry by hand)
//   script    gestures: drag, jump (to an end or anywhere), flurry (several sliders at once), play, pause, reset, kick, blink (a light off, or a
//             drive let go to its first value, and back), spectrum, sweep (a curve from here), check (the kit's, behind a button), wave (a scan, a square, a
//             train of pulses handed over whole, a frame after a frame), until (run to a level, then turn round, let go or go on), define (a running page
//             given the device anew, or a wrong one); then every slider home, and the device left to rest
//   box       null, or why no page would be drawn so (boxOf, below)
//
// What is checked (each fault is { check, what, size, text }, `what` in words with no numbers: a cause to group by):
//   number    a terminal's current or charge over 2% off, or a voltage 5 mV, with nothing said of it: a drag's last answer against the device on a grid
//             twice as fine (and four times, to be sure the grid is why), and a run's first stretch from rest on such a grid
//   back      every slider home again: the state the page opened with; and wherever the script stopped, a fresh page's at the same settings
//   frames    a run in frames against the same drive as one call and at a tenth of its tolerance; a stop by until, its moment and its level
//   sums      the charge a run passed and the heat it made, against its own at four hundred steps: right currents at its steps' ends say nothing of them
//   picture   what's drawn is the sliders' setting, finite, and draws; a record's rows are the run's
//   warning   the page that came home says what it said at first, no more and no less; a run that falls behind its page says so; the check button agrees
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
  const [index, kit, plot, { internalsOf }] = await Promise.all([at('index'), at('kit'), at('plot'), at('api')]);
  // whether a held current keeps a charge there (a battery's filling, a plate's): the state's own history, which a fresh page hasn't got
  const keepsCharge = (dev, controls) => { const { model } = internalsOf(dev); return model.drive(controls ?? {}).conserved.some((w) => w.some(([s]) => s >= model.facts.ns)); };
  return { ...index, ...kit, ...plot, keepsCharge, root };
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
// (a temperature's: the definition's T with its library materials' data there, each entry moved as the library's own is, so that what the author gave by hand
// moves with it; and a nerve's gates, three times as quick every 10 K)
const patchOf = (c, v) => (c.what === 'T' ? c.patch(v) : Object.fromEntries(c.paths.map(([p, x]) => [p, x * v])));
export function temperature(def, lib) {
  const of = {}, gates = [];
  for (const [name, m] of Object.entries(def.materials)) {
    const si = m.data?.semiconductor, ions = Object.keys(m.species ?? {}).filter((q) => lib.IONS[q]);
    if (si) of[name] = { at: (T) => lib.semiconductor(si, { T }).materials[si], range: [250, 400] };
    else if (m.T !== undefined && ions.length) of[name] = { at: (T) => lib.aqueous(ions, { T, ...(m.epsr === 0 && { epsr: 0 }), D: Object.fromEntries(ions.filter((q) => q === 'H+' || q === 'OH-').map((q) => [q, lib.IONS[q].D * (1 + 0.016 * (T - 298.15))])) }).materials.water, range: [278, 318] }; // (they hop: some 1.6% a degree)
    else if (Object.keys(m.species ?? {}).length || m.inserted || m.maxwellStefan) return null; // (data of the page's own, for one temperature)
  }
  for (const [where, list] of [['interfaces', def.interfaces], ['ports', def.ports]]) for (const [n, f] of Object.entries(list ?? {})) for (const [g, q] of Object.entries(f.gates ?? {})) for (const side of ['alpha', 'beta']) if (q[side]?.rate) gates.push([`${where}/${n}/gates/${g}/${side}/rate`, q[side].rate]);
  if (!Object.keys(of).length || def.geometry === undefined && def.regions.some((r) => r.grade)) return null;
  const lo = Math.max(...Object.values(of).map((q) => q.range[0])), hi = Math.min(gates.length ? 305 : Infinity, ...Object.values(of).map((q) => q.range[1]));
  if (!(lo < hi && def.T >= lo && def.T <= hi)) return null;
  const patch = (T) => {
    const out = { T };
    for (const [name, { at }] of Object.entries(of)) {
      const was = def.materials[name], a = at(def.T), b = at(T), m = structuredClone(was);
      for (const k of ['T', 'mu0T']) if (m[k] !== undefined) m[k] = T;
      if (was.epsr > 0) m.epsr = was.epsr * (b.epsr / a.epsr);
      for (const [q, v] of Object.entries(m.species)) if (a.species[q]) { if (v.mu0 !== undefined) v.mu0 += b.species[q].mu0 - a.species[q].mu0; for (const k of ['D', 'cRef']) if (v[k] !== undefined && a.species[q][k] > 0) v[k] *= b.species[q][k] / a.species[q][k]; }
      out[`materials/${name}`] = m;
    }
    for (const [path, rate] of gates) out[path] = rate * 3 ** ((T - def.T) / 10);
    return out;
  };
  return { kind: 'edit', what: 'T', paths: [['T', def.T]], lo, hi, log: false, home: def.T, n: Math.round(hi - lo), patch };
}

// Is it a page an author would write? null, or what puts it outside: a temperature of 200 to 1300 K, a run of picoseconds to months, lengths of 0.3 nm to
// 1 m, solutions to 10 M and dopings to 10²⁰ cm⁻³, drives within 5 V of where the page opens, currents to 1 kA/cm², and a device that opens
// without the library saying its settings are past what its laws hold for.
function boxOf(def, { t, controls, area }) {
  const each = (o) => Object.values(o ?? {}), salt = (c) => Math.max(0, ...each(c).map((v) => (typeof v === 'number' ? v : Math.max(...(v?.values ?? [0])))));
  if (!(def.T >= 200 && def.T <= 1300)) return 'its temperature';
  if (!(t >= 1e-12 && t <= 1e7)) return "its run's length";
  for (const r of def.regions) {
    const m = def.materials[r.material];
    if (!(r.length >= 3e-10 && r.length <= 1)) return "a region's length";
    if (!m.inserted && !m.maxwellStefan && salt(r.c0) > 1e4) return 'a concentration past 10 M';
    if (Math.max(salt({ a: r.donors, b: r.acceptors })) > 166) return 'a doping past 1e20 cm⁻³';
  }
  if ([...each(def.contacts), ...each(def.ports)].some((c) => salt(c.bath?.c) > 1e4)) return 'a concentration past 10 M';
  for (const c of controls) {
    if (c.kind === 'V' && !(Math.max(Math.abs(c.hi - c.home), Math.abs(c.lo - c.home)) <= 5)) return 'volts past 5';
    if (c.kind === 'I' && !(Math.max(Math.abs(c.hi), Math.abs(c.lo)) <= 1e7 * area)) return 'a current past 1 kA/cm²';
  }
  return null;
}

/** Session k, as data (but for a temperature slider's patch, which hang() gives back its function). salt: another draw at the same number. */
export async function draw(k, lib, only, salt = 0) {
  const r = rng(hash(`a page nobody wrote${salt ? ` ${salt}` : ''}`) + k), u = () => r.u(0, 1), again = () => draw(k, lib, only, salt + 1);
  // (half the devices our own; the families' thrown back until one is in the box, eight times, but for one session in twenty)
  const wild = !only && r.chance(0.05), own = r.chance(0.5), name = only ?? (own && !wild ? nameOf(r.pick(SHIPPED)) : `${r.pick(familyNames)} ${Math.floor(u() * 1e6)}`);
  const d = await deviceOf(name, lib.root), dev = lib.compile(d.def), def = dev.definition, s = { k, device: name, kind: d.kind, t: d.t, settle: d.settle ?? 0, area: d.area ?? areaOf(def), controls: [] };
  const edits = editsOf(def), drives = [], warm = temperature(def, lib);
  const round = (v, to) => Math.round(v / to) * to, near0 = Object.keys(d.drives ?? {}).length && d.about === 'rest' ? (t) => { const o = dev.solve({ I: { [t]: 0 } }); return o.ok ? o.terminals[t].V : 0; } : () => 0;
  for (const [terminal, [lo, hi]] of Object.entries(d.drives ?? {})) {
    const V0 = d.about === 'rest' ? round(near0(terminal), 0.005) : 0, at = def.contacts?.[terminal]?.V ?? def.ports?.[terminal]?.V ?? 0, home = d.about === 'rest' ? V0 : Math.min(hi, Math.max(lo, at));
    drives.push({ kind: 'V', terminal, what: 'V', lo: +(V0 + lo).toPrecision(6), hi: +(V0 + hi).toPrecision(6), home, n: r.pick([20, 50, 100, 200]) });
  }
  const current = (terminal, lo, hi) => ({ kind: 'I', terminal, what: 'I', lo, hi, home: 0, n: r.pick([20, 50, 100]) });
  for (const [terminal, [lo, hi]] of Object.entries(d.currents ?? {})) drives.push(current(terminal, lo, hi));
  let load = null;
  if (d.particle) {
    // (its capacity's charge in an hour or so, either way: C-rates, as a battery's page asks)
    const I = d.cycle?.I ?? cRate(def), side = 'right';
    drives.push(current(side, -I * r.pick([1, 2, 5]), I * r.pick([1, 2, 5])));
  } else if (!d.settle && drives.length && drives[0].kind === 'V' && r.chance(0.35)) {
    const c = drives[0], past = r.pick([0.5, 0.9, 1.5]), ends = [c.lo, c.hi].map((V) => { const e = dev.solve({ V: { [c.terminal]: V } }); return e.ok ? e.terminals[c.terminal].current : 0; }), [lo, hi] = ends.map((I) => (Math.abs(I) > 1e-6 * s.area ? Math.sign(I) * nice(Math.abs(I) * past) : 0));
    if (r.chance(0.6)) {
      // a page that drives a current: to what passes at its slider's end, or half as much again, past any limit
      if (hi > Math.max(0, lo)) drives.splice(0, 1, current(c.terminal, Math.min(0, lo), hi));
    } else if (Math.abs(ends[1]) > 1e-6 * s.area) {
      // …or puts a load in series, a thousandth of the device's own resistance there to ten times it
      const own1 = nice(Math.abs(c.hi - c.home || 0.1) / Math.abs(ends[1]));
      load = { kind: 'R', terminal: c.terminal, what: 'R', lo: own1 * 1e-3, hi: own1 * 10, log: true, home: own1 * 0.1, n: 40 };
    }
  }
  // (a terminal has one drive, and one slider)
  for (const c of [...drives]) { const same = drives.filter((q) => q.terminal === c.terminal); while (same.length > 1) drives.splice(drives.indexOf(same.splice(Math.floor(u() * same.length), 1)[0]), 1); }
  if (d.light) drives.push({ kind: 'light', what: 'light', lo: 0, hi: r.pick([1, 2, 3]), home: 1, n: r.pick([20, 50]) });
  // two to four sliders, its drives first
  const many = r.pick([2, 3, 3, 4]), take = (from) => { const [c] = from.splice(Math.floor(u() * from.length), 1); s.controls.push(c); };
  while (s.controls.length < many && (drives.length || edits.length)) take(drives.length && (s.controls.length === 0 || r.chance(0.5) || !edits.length) ? drives : edits);
  if (load && s.controls.some((c) => c.kind === 'V' && c.terminal === load.terminal)) s.controls.push(load);
  // (a temperature moves every D with it, so the page has no slider on one)
  if (warm && r.chance(0.2)) s.controls = [...s.controls.filter((c) => !/^materials/.test(c.what)), warm];
  // (a tube of gas between walls has nothing to slide: another device)
  if (!s.controls.length) { if (only) throw new Error(`"${only}" has nothing a page could put on a slider`); return again(); }
  s.box = boxOf(def, s);
  // (our own open as their pages do, a caution and all)
  if (!s.box && !s.settle && !own) {
    const o = dev.solve(driveOf(s.controls, s.controls.map((c) => (c.kind === 'I' ? 0 : c.home)))), past = o.ok ? o.warnings.filter((w) => !w.note && /^(statistics|definition|units|mixture|transport|light)\./.test(w.code)) : [];
    if (past.length) s.box = `it opens saying ${past[0].code}`;
    else if (o.ok && Object.values(o.terminals).some((t) => Math.abs(t.current) > 1e7 * s.area)) s.box = 'it opens past 1 kA/cm²';
  }
  if (s.box && !only && !own && !wild && salt < 8) return again();
  s.page = s.settle || d.particle ? 'play' : r.pick(['solve', 'solve', 'play']);
  s.engine = s.settle ? 'loop' : r.pick(['live', 'live', 'live', 'loop', 'worker']);
  s.promise = s.page === 'play' && r.chance(0.35);
  s.feed = r.pick(['held', 'held', 'ramp', 'once']);
  s.pace = r.pick(['by', 'clock', 'end']);
  s.budgetMs = s.page === 'play' && r.chance(0.5) ? r.pick([4, 10]) : null;
  s.by = s.t / r.pick([30, 60, 120, 240]);
  s.kick = d.kick ?? null;
  s.record = s.page === 'play' && r.chance(0.3);
  s.rtol = s.page === 'play' && r.chance(0.15) ? 1e-4 : null;
  // --- the hand
  const drags = s.controls.map((_, c) => c), driven = drags.filter((c) => ['V', 'I', 'light'].includes(s.controls[c].kind)), hard = drags.filter((c) => s.controls[c].kind === 'edit'), held = driven.filter((c) => s.controls[c].kind === 'I');
  const somewhere = (c) => { const q = s.controls[c], end = r.chance(0.6); return snap(q, end ? (r.chance(0.5) ? q.lo : q.hi) : q.log ? q.lo * (q.hi / q.lo) ** u() : q.lo + (q.hi - q.lo) * u()); };
  const drag = (c, to, fast = r.chance(0.6)) => ({ do: 'drag', c, to, moves: fast ? r.pick([2, 3, 5]) : r.pick([8, 14, 20]), burst: r.pick([1, 1, 2, 5]) });
  const run = s.page === 'play', spot = () => r.pick(drags);
  // [its share, what it makes or null where the page has no such thing]
  const HAND = [
    [35, () => { const c = spot(); return drag(c, somewhere(c)); }],
    [14, () => { const c = spot(); return { do: 'jump', c, to: somewhere(c) }; }],
    [10, () => { const c = spot(); return { do: 'drag', c, to: s.controls[c].home, moves: r.pick([1, 3, 8]), burst: r.pick([1, 3]) }; }],
    [8, () => ({ do: 'flurry', moves: Array.from({ length: r.pick([2, 3, 4]) }, () => { const j = spot(); return { c: j, to: somewhere(j) }; }) })],
    [5, () => (s.settle ? null : { do: 'spectrum' })],
    [5, () => ({ do: 'reset' })],
    [4, () => (s.settle ? null : { do: 'check' })],
    [6, () => { const c = driven.filter((j) => s.controls[j].kind === 'V'); return run || !c.length ? null : { do: 'sweep', c: r.pick(c), points: r.pick([8, 16]) }; }],
    [8, () => { const c = spot(); return run ? { do: 'pause', then: r.chance(0.5) ? null : { do: 'jump', c, to: somewhere(c) } } : null; }],
    [8, () => (driven.length ? (run && r.chance(0.6) ? { do: 'kick', c: r.pick(driven), part: r.u(0.2, 1), width: r.u(0.1, 0.9), up: r.chance(0.5) } : { do: 'blink', c: r.pick(driven), hold: r.pick([1, 3, 10]) }) : null)],
    [run ? 16 : 0, () => (driven.length ? { do: 'wave', c: r.pick(driven), shape: r.pick(['scan', 'scan', 'square', 'pulses', 'ramp']), size: r.u(0.1, 0.6), period: r.pick([3, 6, 12, 25]), frames: r.pick([8, 15, 30]) } : null)],
    [run && held.length ? 25 : 4, () => (run && held.length ? { do: 'until', c: r.pick(held), by: r.log(-2, -0.4), then: r.pick(['turn', 'turn', 'let go', 'on']), frames: r.pick([20, 40]), turns: r.pick([1, 3]) } : null)],
    [5, () => { const c = hard.length ? r.pick(hard) : -1; return run ? (r.chance(0.3) && s.engine !== 'loop' ? { do: 'define', wrong: true } : c < 0 ? null : { do: 'define', c, to: somewhere(c) }) : null; }],
  ], all = HAND.reduce((q, [w]) => q + w, 0);
  s.script = run && r.chance(0.5) ? [{ do: 'play', frames: r.pick([3, 8, 15]) }] : [];
  for (let q = r.pick([2, 3, 4, 5, 6]); q > 0; ) {
    let roll = u() * all, j = 0;
    while (roll >= HAND[j][0]) roll -= HAND[j++][0];
    const g = HAND[j][1]();
    if (!g) continue;
    s.script.push(g);
    if (run && !['wave', 'until'].includes(g.do)) s.script.push({ do: 'play', frames: r.pick([2, 5, 10, 20]) });
    q--;
  }
  // (a fast device left alone for minutes or a day, then played on: its clock reads a number so large that a frame is thousands of its grains long. No fewer than a thousand)
  const T = Math.min(r.log(2, 5), s.by / (1000 * Number.EPSILON));
  if (run && !s.settle && r.chance(0.2) && T > 1 && T > 1e4 * s.t) s.script.splice(r.pick([0, 0, 1]), 0, { do: 'wait', to: Number(T.toPrecision(3)) }, { do: 'play', frames: r.pick([5, 10, 20]) });
  return s;
}
// the controls of a call, with the sliders there
export const driveOf = (controls, values) => { const o = {}; controls.forEach((c, j) => { if (c.kind === 'light') o.light = values[j]; else if (c.kind !== 'edit') (o[c.kind] ??= {})[c.terminal] = values[j]; }); return o; };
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
// the same device's regions at an f-th of their cells' widths (a wire's one cell aside), as check(r) halves them
const finer = (def, f = 2) => ({ regions: Object.fromEntries(def.regions.filter((r) => { const m = def.materials[r.material]; return !m.conductor || m.inserted; }).map((r) => {
  const given = Object.fromEntries(Object.entries({ ...def.grid, ...r.grid }).filter(([, v]) => v !== undefined)), g = Object.keys(given).length ? given : { hmin: r.length / 1000, hmax: r.length / 20 };
  return [r.name, { ratio: (g.ratio ?? 1.2) ** (1 / f), minCells: f * (g.minCells ?? 8), ...Object.fromEntries(['hmin', 'hmax', 'hLeft', 'hRight'].filter((k) => g[k] !== undefined).map((k) => [k, g[k] / f])) }];
})) });
const closedAmounts = (r) => r.amounts.filter((a) => a.closed);
const amountsApart = (a, b, bar) => { for (const p of closedAmounts(b)) { const q = a.amounts.find((x) => x.label === p.label), far = q ? Math.abs(q.amount - p.amount) : 0; if (far > bar * Math.abs(p.amount) + 1e-18) return { of: 'a sealed amount', size: far / Math.abs(p.amount || 1), text: `${p.label}: ${q.amount}, not ${p.amount} mol/m²` }; } return null; };
const codes = (r) => [...new Set((r.warnings ?? []).filter((w) => !w.note).map((w) => w.code))].sort();

// --- a waveform from what each frame was given: knots [t, v], two at one time a jump
// (tick: two corners nearer than this are one time. Frames summed end a few roundings from where their waves turn, and a call handed the
// two apart would have a step of 1e-18 s to take, which is the stitching's and no page's)
class Track {
  constructor(tick = 0) { this.t = []; this.values = []; this.tick = tick; }
  add(knots, end) {
    const push = (t, v) => {
      const n = this.t.length;
      if (n && t - this.t[n - 1] < this.tick) t = this.t[n - 1];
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

// a waveform's knots from a to b, as a call reads it: its value just after a, each corner between (a jump's two sides), its value just before b
export function knotsOf(w, a, b) {
  if (typeof w === 'number') return [[a, w], [b, w]];
  const n = w.t.length, P = w.t[n - 1] - w.t[0], all = [];
  if (w.repeat) for (let q = Math.floor((a - w.t[0]) / P) - 1; q <= Math.ceil((b - w.t[0]) / P) + 1; q++) w.t.forEach((t, j) => all.push([t + q * P, w.values[j]]));
  else w.t.forEach((t, j) => all.push([t, w.values[j]]));
  // (one cycle's end and the next one's start are one time, but for their rounding)
  for (let j = 1; j < all.length; j++) if (all[j][0] - all[j - 1][0] <= Math.max(1e-9 * (P || 1), 8 * Number.EPSILON * Math.abs(all[j][0]))) all[j][0] = all[j - 1][0];
  const at = (x, right) => {
    if (x < all[0][0]) return all[0][1];
    let j = right ? all.findLastIndex(([t]) => t <= x) : all.findLastIndex(([t]) => t < x);
    if (j < 0) return all[0][1];
    if (j >= all.length - 1) return all.at(-1)[1];
    const [t0, v0] = all[j], [t1, v1] = all[j + 1];
    return t1 > t0 ? v0 + ((v1 - v0) * (x - t0)) / (t1 - t0) : v1;
  };
  return [[a, at(a, true)], ...all.filter(([t]) => t > a && t < b), [b, at(b, false)]];
}

/** Plays a session: { faults, stats }. plant: a fault put in on purpose, to see its check find it. */
export async function play(s, lib, { plant = null, tell = () => {}, limitMs = 60000, calls = null, want = null } = {}) {
  // (want: the check a session is being cut down for, the others' own runs left out)
  const after = (...checks) => !want || checks.includes(want);
  const began = cpu(), faults = [], notes = [], stats = { frames: 0, solves: 0, ms: 0, worst: null, refusals: 0, judged: {}, unjudged: {}, price: {} };
  const fault = (check, what, extra = {}) => { if (!faults.some((f) => f.check === check && f.what === what)) faults.push({ check, what, ...extra, step: doing }); };
  const judged = (c) => { stats.judged[c] = (stats.judged[c] ?? 0) + 1; }, unjudged = (c, why) => { (stats.unjudged[c] ??= {})[why] = (stats.unjudged[c][why] ?? 0) + 1; };
  const late = () => cpu() - began > limitMs;
  // (what each check costs, CPU ms: what a run is made of, and what to spend more or less on)
  const priced = async (c, fn) => { const t = cpu(); try { return await fn(); } finally { stats.price[c] = (stats.price[c] ?? 0) + cpu() - t; } };
  // (two moments nearer than this are one: a frame's rounding, or the grain of the clock it waited to)
  const grain = Math.max(1e-9 * s.by, 8 * Number.EPSILON * Math.max(0, ...s.script.map((g) => (g.do === 'wait' ? g.to : 0))));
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
    const driveAt = (values) => driveOf(s.controls, values);
    // (a run opens, and is reset, at rest: its current is switched on with the next frame)
    const idle = (values) => (s.page === 'play' ? values.map((v, j) => (s.controls[j].kind === 'I' ? 0 : v)) : values);
    const start = async (values, at0 = driveAt(values)) => {
      const dev = lib.compile(defAt(values));
      return s.settle ? { dev, r: dev.advance({ by: s.settle, promise: false }) } : { dev, r: dev.solve(at0) };
    };
    let gross = 0, painted = 0;
    const drawn2 = {};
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
        p.load = async (values, again) => { const drive = driveAt(idle(values)); call(again ? `show(await dev.define(${J(defAt(values))}));` : `dev = live(${J(def)}); ${w ? '/* played in a Worker; here on its own thread */ ' : ''}show(await dev.ready);`); if (Object.keys(drive).length) call(`show(await dev.set(${J(drive)}));`); const q = again ? lv.define(defAt(values)) : lv.ready; const f = await answer(q); if (!f.r) return f; return Object.keys(drive).length ? answer(lv.set(drive)) : f; };
        // (a burst: every event's call made before any is answered)
        p.set = async (changes) => { let out; call(`for (const q of [${changes.map((c) => (c.kind === 'edit' ? `dev.edit(${J(c.patch)})` : `dev.set(${J(c.drive)})`)).join(', ')}]) show(await q);`); const all = changes.map((c) => (c.kind === 'edit' ? lv.edit(c.patch) : lv.set(c.drive))); for (const q of all) out = await answer(q); return out; };
        p.edit = async (patch) => (call(`show(await dev.edit(${J(patch)}));`), answer(lv.edit(patch)));
        p.advance = async (o) => (call(`show(await dev.advance(${J(o)}));`), answer(lv.advance(o)));
        p.define = async (d) => (call(`show(await dev.define(${J(d)}));`), answer(lv.define(d)));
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
        // (and the other pictures a page makes of it, now and then: the curve so far, the dots, the levels as data)
        (drawn2.x ??= []).push(r.time ?? drawn2.x.length); (drawn2.y ??= []).push(Object.values(r.terminals)[0].current);
        if (++painted % 12) return;
        const n = r.x.length, curve = lib.lineChart({ x: drawn2.x.slice(-200), y: drawn2.y.slice(-200), label: 'I' }, { xlabel: 't (s)', ylabel: 'I (A/m²)' });
        if (/NaN|Infinity|undefined/.test(curve)) fault('picture', 'a line chart has a NaN in it');
        if (r.species.some((q) => q.z !== 0) && lib.traces(r, { phi: true }).series.some((q) => q.y.length !== n)) fault('picture', "a level diagram's line isn't as long as its device");
        const def1 = base.definition;
        if (s.engine !== 'worker' && !def1.geometry && !Object.values(def1.materials).some((m) => m.maxwellStefan || m.inserted)) { let z = s.k; const dots = lib.particles(r, { dots: 60, cells: 12, cap: 5, random: () => (z = (z * 16807 + 11) % 2147483647) / 2147483647 }); dots.step(s.by); if (dots.dots.some((q) => !Number.isFinite(q.x))) fault('picture', 'a dot with no place'); }
      } catch (e) { fault('picture', `drawing threw: ${plain(first(e))}`, { text: first(e) }); }
    }
    // is the picture of the sliders as they stand?
    function faithful(r) {
      if (!r) return;
      judged('picture');
      const u = r.state.controls;
      s.controls.forEach((c, j) => {
        const behind = c.kind === 'V' ? s.controls.findIndex((q) => q.kind === 'R' && q.terminal === c.terminal) : -1;
        if (behind >= 0 && wave?.[j]) return; // (its source at the wave's value)
        if (behind >= 0) { const { V, current } = r.terminals[c.terminal]; if (!(Math.abs(at[j] - V - current * at[behind]) < 1e-6 * Math.max(1, Math.abs(at[j])) + 1e-3 * Math.abs(current * at[behind]))) fault('picture', "the load's volts aren't Ohm's", { text: `${c.terminal} at ${V} V passing ${current} behind ${at[behind]} from ${at[j]} V` }); } else
        if (c.kind === 'V' && !wave?.[j] && !(Math.abs(r.terminals[c.terminal].V - at[j]) < 1e-6 * Math.max(1, Math.abs(at[j])))) fault('picture', "the answer isn't at the slider's voltage", { text: `${c.terminal} at ${r.terminals[c.terminal].V}, the slider at ${at[j]} V` });
        if (c.kind === 'I' && !wave?.[j] && !(Math.abs(r.terminals[c.terminal].current - at[j]) <= 1e-2 * Math.abs(at[j]) + 1e-9 * s.area + 1e-6 * gross)) fault('picture', "the answer isn't at the slider's current", { text: `${c.terminal} passes ${r.terminals[c.terminal].current}, the slider at ${at[j]}` });
        if (c.kind === 'light' && !wave?.[j] && Object.values(r.light).some((l) => Math.abs(l.multiple - at[j]) > 1e-9)) fault('picture', "the answer isn't at the slider's light", { text: `${JSON.stringify(Object.values(r.light).map((l) => l.multiple))}, the slider at ${at[j]}` });
        if (u === undefined) fault('picture', 'a state with no controls');
      });
    }
    let dead = false, stuck = 0;
    // the waveforms handed over whole, by slider, and what a run is watched for; a frame's end where the page's clock stops; frames in a row its budget cut
    const wave = {};
    let until = null, end = null, behind = null, taught = 0;
    function refusal(info, where) {
      stats.refusals++;
      const why = info?.reason ?? info?.error;
      if (plant === 'mute' && info) info = { ...info, code: undefined };
      if (!info || !why) fault('error', `a failure with no reason (${where})`);
      // (more of one species than its statistics' sites hold: the slider's end, and the library says which)
      else if (info.error && /no composition of/.test(why)) fault('refused', `no such composition (${where}): a limit`, { text: why });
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
      if (!against && lib.keepsCharge(lib.compile(defAt(at)), r.state.controls)) { unjudged('back', 'the charge a held current keeps is its own'); return; }
      if (told.length) { notes.push(`${where}: ${far.text}, said (${told.join(', ')})`); unjudged('back', `apart, and said: ${told.join(', ')}`); return; }
      if (moved) { fault('back', `${moved.of} isn't what it was ${where}`, { size: moved.size, text: `${moved.text}${far !== moved ? `; ${far.text}` : ''}` }); return; }
      const two = await rests(r, b);
      if (two) { unjudged('back', 'two steady states'); fault('two rests', `${two} ${where}`, { size: far.size, text: far.text }); } else fault('back', `${far.of} ${where}`, { size: far.size, text: far.text });
    }
    // The numbers a page writes beside its picture, r's beside b's: a terminal's voltage by 5 mV, its current, its plate's charge and what it supplies of each
    // species by 2% (of the larger, and of no less than a thousandth of the device's largest of the kind: a leak a page never prints). null, or the worst
    function numbers(r, b) {
      let worst = null;
      const most = { current: 0, charge: 0, supply: 0 }, say = (of, off, a1, b1, unit) => { if (off > (worst?.size ?? 0)) worst = { of, size: off, text: `${a1} ${unit}, ${b1} on the finer` }; };
      for (const t of Object.values(b.terminals)) { most.current = Math.max(most.current, Math.abs(t.current)); most.charge = Math.max(most.charge, Math.abs(t.charge ?? 0)); for (const v of Object.values(t.supply ?? {})) most.supply = Math.max(most.supply, Math.abs(v)); }
      const floor = { current: 1e-9 * s.area + 1e-6 * gross, charge: 1e-7 * s.area, supply: 1e-8 * s.area + (1e-6 * gross) / F }; // (a supply: 1 mA/m²'s worth)
      for (const [n, q] of Object.entries(b.terminals)) {
        const p = r.terminals[n], part = (kind, x, y, name, unit) => { const far = Math.abs(x - y), big = Math.max(Math.abs(x), Math.abs(y), 1e-3 * most[kind]); if (far > 0.02 * big && far > floor[kind]) say(name, far / big, `${n}: ${x}`, y, unit); };
        if (Math.abs(p.V - q.V) > 5e-3) say('a voltage', Math.abs(p.V - q.V) / 0.25, `${n}: ${p.V}`, q.V, 'V');
        part('current', p.current, q.current, 'a current', 'A');
        // (a plate's, a pinned face's, a port's: at an ohmic end or a bath it's the field's last trace, which no page writes)
        const c = defAt(at).contacts?.[n];
        if (!c?.bath && c?.phi !== 'bulk') part('charge', p.charge ?? 0, q.charge ?? 0, "a plate's charge", 'C');
        for (const [sp, v] of Object.entries(q.supply ?? {})) part('supply', p.supply?.[sp] ?? 0, v, "a species' supply", `mol/s of ${sp}`);
      }
      return worst;
    }
    const GRID = /^(grid|layer|solve|limit)\./;
    // an answer against the same device on a grid twice as fine, carried there and solved; where a number is off, four times as fine too, and only where
    // that moves it less than the first did is the grid the reason. (Each is a compile and a solve, some three times the answer's own cost)
    let halved = 0;
    const onFiner = (r, where) => priced('number, finer grid', async () => {
      if (!after('number') || late() || halved >= 5) return;
      halved++;
      const dev = lib.compile(defAt(at));
      const solvedOn = (f, from) => { const g = dev.regrid(finer(dev.definition, f)), c = g.carry(from); return c.ok ? g.solve({ from: c }) : c; };
      const r1 = dev.solve({ from: clone(r.state) });
      if (!r1.ok) { unjudged('number', `the same device refuses its own state: ${r1.code}`); return; }
      let two;
      try { two = solvedOn(2, r1); } catch (e) { unjudged('number', `the finer grid refused: ${plain(first(e))}`); return; }
      if (!two.ok) { unjudged('number', `the finer grid refuses: ${two.code}`); return; }
      const shown = plant === 'coarse' ? { ...view(r), terminals: Object.fromEntries(Object.entries(r.terminals).map(([n, t]) => [n, { ...t, current: 1.1 * t.current }])) } : r, off = numbers(shown, two);
      judged('number');
      if (!off) return;
      const said = codes(r).filter((c) => GRID.test(c) || /^statistics\./.test(c));
      if (said.length) { unjudged('number', `off, and said: ${said.join(', ')}`); return; }
      let four = null;
      try { four = solvedOn(4, r1); } catch { /* as a refusal */ }
      const left = four?.ok ? numbers(two, four) : null;
      if (!four?.ok) { unjudged('number', 'off, and no grid four times as fine to say why'); return; }
      if (left && left.size > 0.7 * off.size) { unjudged('number', 'off, and on a finer grid still moving'); return; }
      const fresh = await start(at).catch(() => null), tells = fresh?.r.ok && codes(fresh.r).some((c) => GRID.test(c));
      // (is the library silent by its estimate, or for want of one? check(r) says: a flow, a port, a mixture have none)
      const why = !tells && lib.check(r1).items.find((it) => it.name === 'grid')?.summary.match(/own error (?:isn't|can't be) estimated(?: \((.*)\)|: (.*?)\.)/), none = why && [...new Set((why[1] ?? why[2]).replace(/ \('[^']*'\)| (in|at|on|to|of) '[^']*'/g, '').split('; '))].sort().join(', ');
      fault('number', `${off.of} off a grid twice as fine ${where}, ${tells ? 'as a fresh page would say' : none ? `where the library has no estimate (${none})` : 'and a fresh page says nothing either'}`, { size: off.size, text: off.text });
    });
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
      // (a page's clock may stop at the run's end, llms.txt's Math.min(end, …), and ask for it until the run is there)
      const to = s.pace === 'by' ? t0 + s.by : s.pace === 'end' && end !== null ? Math.min(end, clock) : clock;
      if (!(to > t0)) return true;
      const o = { to, promise: s.promise, ...(s.budgetMs !== null && { budgetMs: s.budgetMs }), ...(s.rtol && { rtol: s.rtol }), ...(until && plant !== 'overrun' && { until: until.ask }) }, given = [];
      // (a chart's points and a probe in the middle, on one grid for the whole run, as running.md says to)
      if (s.record) o.record = { times: Array.from({ length: 4 }, (_, j) => t0 + ((j + 1) * (to - t0)) / 4), probes: [probeOf(r0)] };
      s.controls.forEach((c, j) => {
        if (c.kind === 'edit') return;
        if (c.kind === 'R') { (o.R ??= {})[c.terminal] = at[j]; return; } // (a load is a number, the same all through a stretch: moved() cuts there)
        const was = used?.[j] ?? at[j], v = at[j];
        if (wave[j]) { given.push({ c, j, knots: knotsOf(wave[j], t0, to), whole: true }); if (c.kind === 'light') o.light = wave[j]; else (o[c.kind] ??= {})[c.terminal] = wave[j]; return; }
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
      if (out.r && s.record) recorded(out.r, o, t0);
      if (out.r) lateness(out.r, out.info, t0, to);
      seg ??= { until: until && { ...until }, r0, R: [...at], tracks: given.map(() => new Track(grain)), ends: [], rows: [], either: new Set(), steps: 0, cpu: 0 };
      if (!out.r) {
        const tried = { ...seg, tracks: given.map((g, i) => { const t = new Track(grain); t.t = [...seg.tracks[i].t]; t.values = [...seg.tracks[i].values]; t.add(g.knots, to); return t; }) };
        await frameRefused(out.info, tried, given, to);
        return false;
      }
      stuck = 0;
      const r = out.r, d = r.diagnostics;
      given.forEach((g, i) => seg.tracks[i].add(g.knots, r.time));
      // (wherever its clock stopped, a terminal held at a current or a voltage reads what it was given there: either side of a jump)
      const moved = r.time - (seg.ends.at(-1) ?? seg.r0.time ?? 0) > grain;
      for (const g of moved ? given : []) {
        const { kind, terminal } = g.c;
        if ((kind !== 'I' && kind !== 'V') || (kind === 'V' && s.controls.some((c) => c.kind === 'R' && c.terminal === terminal))) continue;
        const got = r.terminals[terminal][kind === 'V' ? 'V' : 'current'], w = g.knots.length > 1 ? { t: g.knots.map(([t]) => t), values: g.knots.map(([, v]) => v) } : g.knots[0][1], near = [-grain, 0, grain].flatMap((e) => { const x = Math.min(to, Math.max(t0, r.time + e)); return knotsOf(w, t0, x).slice(-2).filter(([t]) => Math.abs(t - x) <= grain).map(([, v]) => v); });
        const span = Math.max(...g.knots.map(([, v]) => Math.abs(v))), far = Math.max(Math.min(...near) - got, got - Math.max(...near));
        if (far > 0.005 * span + (kind === 'V' ? 1e-4 : 1e-9 * s.area + 1e-6 * gross) && !(kind === 'I' && far < 4 * (r.terminals[terminal].currentScale ?? 0))) fault('frames', `a frame's ${kind === 'V' ? 'voltage' : 'current'} isn't the one it was given`, { size: far / (span || 1), text: `${terminal} at ${r.time} s, in a frame to ${to}: ${got}, given ${near[0]} (${d.accepted} steps, ${d.rejected} turned back)` });
      }
      const done = r.time >= to - grain;
      used = given.reduce((all, g) => { if (g.whole) { all[g.j] = knotsOf(g.knots.length ? { t: g.knots.map((q) => q[0]), values: g.knots.map((q) => q[1]) } : at[g.j], t0, r.time).at(-1)[1]; return all; } const k = g.knots.at(-1), p = g.knots[0]; all[g.j] = done || g.knots.length === 1 ? k[1] : g.knots.length === 2 ? p[1] + ((k[1] - p[1]) * (r.time - t0)) / (to - t0) : r.time - t0 > kick.width * (to - t0) ? at[g.j] : at[g.j] + kick.by; return all; }, {});
      // (a frame its budget ended before its clock moved, on a drive's jump: a chart has no width to draw it in. And one ending on a jump of the wave it was given, but for a
      // rounding, may read either side: no row of it is held to a call's)
      const tick = grain, corner = given.some((g) => { const v = g.knots.filter(([t]) => Math.abs(t - r.time) < tick).map(([, q]) => q); return v.some((q) => q !== v[0]); });
      if (moved || r.stopped) { if (corner) seg.either.add(seg.ends.length); seg.ends.push(r.time); seg.rows.push(r); }
      seg.steps += (d.accepted ?? 0) + (d.rejected ?? 0); seg.given = given;
      seen(r); good = [...at]; last = r;
      if (done && !r.stopped) faithful(r);
      if (r.stopped) seg.stopped = r.stopped;
      return true;
    }
    // (a probe about a third of the way in: φ, or where there is none, a battery's host or a metal, what moves there)
    const probeOf = (r) => { const g = r.x.findIndex((x) => x >= 0.37 * r.x.at(-1)), n = Object.keys(r.c).find((q) => Number.isFinite(r.c[q][g])); return Number.isFinite(r.phi[g]) || !n ? { x: r.x[g], quantity: 'phi', region: base.definition.regions[r.region[g]].name } : { x: r.x[g], species: n, region: base.definition.regions[r.region[g]].name }; };
    // what a record holds: the times asked for, in order and to this frame's end, each a number; and its last row the state's own reading
    function recorded(r, o, t0) {
      judged('picture');
      const { t, terminals, probes } = r.trace, lists = [...Object.values(terminals).flatMap((q) => [q.V, q.passed]), ...(Number.isFinite(probes[0][0]) ? [probes[0]] : [])], late0 = t.some((x, j) => j && !(x > t[j - 1])) || t[0] !== t0 || t.at(-1) > r.time * (1 + 1e-12);
      if (late0) fault('picture', "a record's times are out of order or out of the frame", { text: `${[...t]} in ${t0} to ${r.time}` });
      if (lists.some((q) => q.length !== t.length || ![...q].every(Number.isFinite))) fault('picture', 'a record with a hole in it');
      if (!r.stopped && t.at(-1) === r.time) for (const [n, q] of Object.entries(r.terminals)) if (Math.abs(terminals[n].V.at(-1) - q.V) > 1e-3) fault('picture', "a record's last row isn't the state's reading", { size: Math.abs(terminals[n].V.at(-1) - q.V), text: `${n} at ${terminals[n].V.at(-1)} V, the state's ${q.V}` });
    }
    // frames their budget cuts short, one after another, at under a third of the speed the page's clock asks: the page must say so (advance.behind, after ten)
    function lateness(r, info, t0, to) {
      if (s.budgetMs === null || r.time >= to - grain || r.stopped) { behind = null; return; }
      const q = (behind ??= { n: 0, ran: 0, asked: 0, capped: 0 });
      q.n++; q.ran = 0.9 * q.ran + r.time - t0; q.asked = 0.9 * q.asked + s.by;
      // (an end asked again before the tenth late frame is a long call in slices, by advance.behind's own rule, and begins the count afresh)
      if (to === q.to && ++q.capped && q.n - q.capped < 12) { behind = null; return; }
      q.to = to;
      if (q.n < 14 || q.ran > 0.33 * q.asked) return;
      judged('lateness');
      if (plant === 'quiet' || !codes(info).includes('advance.behind')) fault('warning', `the run falls behind its page and nothing says so${q.capped ? ", the page's clock stopped at its end" : ''}`, { size: 1 - q.ran / q.asked, text: `${q.n} frames in a row cut by budgetMs, at ${(100 * q.ran / q.asked).toFixed(1)}% of the speed asked` });
    }
    const asCall = (g, extra) => { const o = { from: g.from ?? g.r0, ...extra }; s.controls.forEach((c, j) => { if (c.kind === 'R') (o.R ??= {})[c.terminal] = g.R[j]; }); g.given.forEach(({ c }, i) => { const v = g.tracks[i].wave; if (c.kind === 'light') o.light = v; else (o[c.kind] ??= {})[c.terminal] = v; }); return o; };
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
      clock = null; used = null; until = null; behind = null; for (const j in wave) delete wave[j]; begin();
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
      try { await priced('frames', oneCallOf); } finally { tell(doing); }
    }
    // a run watched for a level (until): the frames stop where one call does, at the level, and neither goes past it
    function stopsAlike(g) {
      const from = g.r0.time ?? 0, at1 = g.ends.at(-1), last2 = g.rows.slice(-2), { of, terminal, level } = g.until, slope = last2.length > 1 ? Math.abs((last2[1].terminals[terminal][of] - last2[0].terminals[terminal][of]) / (g.ends.at(-1) - g.ends.at(-2))) : Infinity;
      const on = (more) => ({ ...g, tracks: g.tracks.map((k) => { const w = new Track(); w.t = [...k.t, at1 + more]; w.values = [...k.values, k.values.at(-1)]; return w; }) }), more = g.stopped ? Math.max(s.by, 0.05 * (at1 - from)) : 0;
      let one;
      try { one = page.local().advance(asCall(more ? on(more) : g, { to: at1 + more, promise: true, numerics: REF, until: g.until.ask })); } catch (e) { fault('frames', `one call refuses the until frames took as a wrong call: ${plain(first(e))}`, { text: first(e) }); return; }
      if (!one.ok) { unjudged('until', `one call refuses: ${one.code}`); return; }
      judged('until');
      // (how far off in time the level may be met: one part in a hundred of the run, and as long as the reading takes to move 5 mV)
      const slack = 0.01 * (at1 - from) + (slope > 0 ? 5e-3 / slope : Infinity);
      if (g.stopped) {
        const V = g.rows.at(-1).terminals[terminal][of];
        if (Math.abs(V - level) > 2e-3 && Math.abs(V - last2[0].terminals[terminal][of]) < 0.5 * Math.abs(level - last2[0].terminals[terminal][of])) fault('frames', 'a run stopped short of the level it was watched for', { size: Math.abs(V - level) / 0.25, text: `${terminal} at ${V} V, the level ${level}` });
        if (!one.stopped) { if (more > slack) fault('frames', 'frames stopped at a level one call goes past', { text: `${terminal} at ${level} V: stopped at ${at1} s; one call ran to ${one.time}` }); } else if (Math.abs(one.time - at1) > slack) {
          // (without the promise, one call may stop as far off)
          const own = s.promise ? null : page.local().advance(asCall(on(more), { to: at1 + more, promise: false, numerics: REF, until: g.until.ask }));
          fault(own?.ok && own.stopped && Math.abs(own.time - at1) < 0.5 * Math.abs(one.time - at1) ? 'loose' : 'frames', "frames stop at another moment than one call's", { size: Math.abs(one.time - at1) / (at1 - from), text: `at ${level} V after ${at1 - from} s, one call after ${one.time - from} s` }); }
      } else if (one.stopped && at1 - one.time > slack) fault('frames', "frames ran past a level one call stops at", { size: (at1 - one.time) / (at1 - from), text: `${level} V on ${terminal}: one call stops at ${one.time} s, the frames are at ${at1}` });
    }
    // a stretch begun at a steady state, on a grid twice as fine: the state solved there, the same drive as one call
    let grids = 0;
    const onFinerRun = (g, worstOf, drawn, traced, longer) => priced('number, finer grid in time', async () => {
      if (!after('number') || late() || g.r0.state?.status !== 'steady' || grids++ > 1) return;
      const dev = lib.compile(page.device().definition);
      const ranOn = (n) => { const f = dev.regrid(finer(dev.definition, n)), c = f.carry(dev.solve({ from: clone(g.r0.state) })), r0 = c.ok ? f.solve({ from: c }) : c; return r0.ok ? f.advance(asCall({ ...g, r0, from: null, tracks: longer.tracks }, { to: longer.to, promise: true, numerics: REF, record: { times: longer.times } })) : r0; };
      let q;
      try { q = ranOn(2); } catch (e) { unjudged('number', `the finer grid refused a run: ${plain(first(e))}`); return; }
      if (!q.ok) { unjudged('number', `the finer grid refuses a run: ${q.code}`); return; }
      judged('number');
      const off = worstOf(plant === 'coarse' ? (n, of) => drawn(n, of).map((v) => (of === 'current' ? 1.1 * v : v)) : drawn, q, longer.near);
      if (!off) return;
      const said = [...new Set(g.rows.flatMap(codes))].filter((c) => GRID.test(c) || /^(statistics|advance)\./.test(c) && !['advance.budget', 'advance.behind'].includes(c));
      if (said.length) { unjudged('number', `a run off, and said: ${said.join(', ')}`); return; }
      let four = null;
      try { four = ranOn(4); } catch { /* as a refusal */ }
      if (!four?.ok) { unjudged('number', 'a run off, and no grid four times as fine to say why'); return; }
      const left = worstOf(traced(q), four, longer.near);
      if (left && left.size > 0.7 * off.size) unjudged('number', 'a run off, and on a finer grid still moving');
      else fault('number', `${off.of === 'V' ? 'a voltage' : 'a current'} off in a run, against a grid twice as fine`, { size: off.size, text: off.text });
    });
    async function oneCallOf() {
      let g = seg;
      begin();
      // (a hardware drag cuts a run at every event: of the stretches long enough to draw the first two are judged, and every other one to the eighth: a third of the bench's time)
      if (!after('frames', 'loose', 'slow', 'number', 'refused', 'sums')) return;
      if (g?.until && g.ends.length && !late() && after('frames')) await priced('until', () => stopsAlike(g));
      if (!g || g.ends.length < 4 || late()) return;
      if (judgedCalls++ > 1 && (judgedCalls % 2 || judgedCalls > 8)) return;
      // (at a late clock the call is made near zero: one made there as well would share what the clock does to the frames)
      const late0 = g.r0.time ?? 0;
      if (late0 > 1e3 * (g.ends.at(-1) - late0)) { const back = (x) => x - late0; judged('late clock'); g = { ...g, r0: { state: lib.retime(g.r0.state, 0), time: 0 }, from: lib.retime(g.r0.state, 0), ends: g.ends.map(back), tracks: g.tracks.map((k) => { const w = new Track(); w.t = k.t.map(back); w.values = k.values; return w; }) }; }
      const local = page.local(), times = g.ends, to = times.at(-1), since = cpu();
      tell(`${doing}, judging it`);
      let one;
      try { one = local.advance(asCall(g, { to, promise: true, numerics: REF, record: { times } })); } catch (e) { fault('frames', `one call refuses what frames ran as a wrong call: ${plain(first(e))}`, { text: first(e) }); return; }
      const took = cpu() - since;
      if (one.code === 'advance.steps') { unjudged('frames', 'one call takes over 3000 steps'); return; }
      if (!one.ok) { judged('refused'); fault('refused', `${one.code} in one call, promised, where frames run the same`, { code: one.code, text: one.detail ?? one.reason }); return; }
      judged('frames');
      if (want === 'refused') return;
      // (what a page writes: a voltage to 5 mV, a current to 2% of its chart)
      const bar = 0.02, barV = 5e-3;
      const loudest = Math.max(...Object.values(one.trace.terminals).flatMap((t) => t.current.slice(-times.length).map(Math.abs)));
      // the worst point of any terminal's two curves: what rows read beside a call's trace, at its time or anywhere within near (s) of it: where a curve runs
      // off upright, a host's last sites going, an error in time alone isn't one a chart shows.
      const t = { of: (call) => { const m = new Map(call.trace.t.map((x, i) => [x, i])); return (x) => m.get(x) ?? call.trace.t.reduce((best, y, i) => (Math.abs(y - x) < Math.abs(call.trace.t[best] - x) ? i : best), 0); } };
      const jumps = new Set(g.tracks.flatMap((k) => k.t.filter((x, i) => k.t[i + 1] === x))), from = g.r0.time ?? 0;
      const eps = 1e-6 * (to - from), onJump = (x) => [...jumps].some((y) => Math.abs(y - x) < 0.1 * eps);
      // (what to ask of a call for that: each moment's two sides, and, where a frame ends on a jump but for a rounding, just before and just after)
      const sides = (x, near) => (near ? [x - near, ...(onJump(x) ? [x - eps, x + eps] : []), x + near].filter((y) => y > from) : []);
      const worstOf = (rows, call, near = 0) => {
        let worst = null;
        const row = t.of(call);
        for (const n of Object.keys(call.terminals)) for (const of of ['V', 'current']) {
          const all = call.trace.terminals[n][of], ref = times.map((x) => all[row(x)]), most = ref.reduce((m, v) => Math.max(m, Math.abs(v)), 0), lo = Math.min(...ref), hi = Math.max(...ref);
          // (the range a page's chart has: the swing for a voltage, from zero for a current)
          const range = of === 'V' ? Math.max(hi - lo, 0.01) : Math.max(most, 1e-2 * loudest, 1e-6 * gross, 1e-9 * s.area);
          rows(n, of).forEach((v, j) => {
            if (g.either.has(j)) return;
            const about = [ref[j], ...(near ? all.filter((y, i) => Math.abs(call.trace.t[i] - times[j]) <= 1.001 * near && Number.isFinite(y)) : [])], far = Math.max(0, Math.min(...about) - v, v - Math.max(...about)) / range;
            // (a current as small as the reference's own scale, rtol·|I| + currentAtol, is nobody's reading)
            if (of === 'current' && far * range < 4 * (call.trace.terminals[n].currentScale?.[row(times[j])] ?? 0)) return;
            if (!(far <= bar || (of === 'V' && far * range <= barV)) && (!worst || far > worst.size)) worst = { of, j, size: far, text: `${n}'s ${of} at ${times[j].toPrecision(5)} s: ${v}, ${ref[j]} in one call (the chart's range ${range.toPrecision(3)})` };
          });
        }
        return worst;
      }, drawn = (n, of) => g.rows.map((r) => r.terminals[n][of]), traced = (q) => { const row = t.of(q); return (n, of) => times.map((x) => q.trace.terminals[n][of][row(x)]); };
      let worst = worstOf(drawn, one) ?? amountsApart(g.rows.at(-1), one, 0.01), ref = one;
      // (the same drive a moment past its end, read either side of each frame's)
      const near = 0.005 * (to - from), longer = { near, to: to + near, tracks: g.tracks.map((k) => { const w = new Track(); w.t = [...k.t, to + near]; w.values = [...k.values, k.values.at(-1)]; return w; }),
        times: [...new Set(times.flatMap((x) => [x, ...sides(x, near)]))].filter((x) => x > from && x <= to + near).sort((a, b) => a - b) };
      if (worst) {
        // (who is off? a reference ten times tighter judges both)
        const q = local.advance(asCall({ ...g, tracks: longer.tracks }, { to: longer.to, promise: true, rtol: 1e-4, numerics: REF, record: { times: longer.times } }));
        if (q.ok) { ref = q; worst = worstOf(drawn, q, near) ?? amountsApart(g.rows.at(-1), one, 0.01); const own = worstOf(traced(one), q, near); if (own) fault('frames', 'one call breaks its own promise', { size: own.size, text: own.text }); if (!worst) unjudged('frames', 'the reference was off, or only its moment'); }
        else { unjudged('frames', `off, and a tighter reference refuses: ${q.code}`); worst = null; }
      }
      if (!worst) await onFinerRun(g, worstOf, drawn, traced, longer);
      if (worst) {
        const what = worst.of === 'V' ? 'a voltage' : worst.of === 'current' ? 'a current' : worst.of, by = codes(g.rows[worst.j ?? g.rows.length - 1]).concat(codes(g.rows.at(-1))).filter((c) => /^advance\./.test(c) && !['advance.budget', 'advance.behind'].includes(c));
        if (by.length) { unjudged('frames', `off, and said: ${[...new Set(by)].join(', ')}`); notes.push(worst.text); }
        else {
          const p = s.promise ? null : local.advance(asCall(g, { to, promise: false, record: { times } })), loose = p?.ok ? worstOf(traced(p), ref, near) : null;
          if (loose && loose.size > 0.5 * worst.size) fault('loose', `${what} off, one call without the promise too`, { size: worst.size, text: worst.text });
          else fault('frames', `${what} off in frames, where one call ${s.promise ? 'is right, under the promise' : 'without the promise is right'}`, { size: worst.size, text: worst.text });
        }
      }
      // (the drive moving: at one value nothing is lost)
      if (after('sums') && g.tracks.some((k) => k.values.some((v) => v !== k.values[0]))) {
        const summed = (o) => local.advance(asCall(g, { to, promise: s.promise, ...(s.rtol && { rtol: s.rtol }), record: { times: [to] }, ...o })), heat = (q) => lib.dissipation(q).run.total - (g.r0.terminals && g.r0.state.energy ? lib.dissipation(g.r0).run.total : 0);
        const quick = summed({ numerics: REF }), fine = quick.ok && summed({ maxStep: (to - from) / 400, record: { times } });
        if (!fine?.ok) unjudged('sums', 'one of the two calls refuses');
        // (promise: false makes no claim past each step, and its stepError keeps only the steps' books: docs/checking.md)
        else if (!s.promise) unjudged('sums', 'promise: false, which claims nothing of a run');
        else {
          judged('sums');
          for (const n of Object.keys(fine.terminals)) {
            const { passed } = fine.trace.terminals[n], most = passed.reduce((m, v, i) => m + (i ? Math.abs(v - passed[i - 1]) : 0), 0), got = quick.trace.total[n] * (plant === 'booked' ? 1.1 : 1), apart = Math.abs(got - fine.trace.total[n]);
            if (apart > 0.02 * most && apart > 1e-3 * gross * (to - from) + 1e-9 * s.area * (to - from)) fault('sums', 'the charge a run passed is off its own at fine steps', { size: apart / most, text: `${n}: ${got} C/m², ${fine.trace.total[n]} in 400 steps and more` });
          }
          // (a heat off by what its own stepError says is said: the run's error bar)
          const a = heat(quick), b = heat(fine), bar = Math.abs(lib.dissipation(quick).run.stepError);
          if (g.r0.terminals && Math.abs(a - b) > 0.03 * Math.abs(b) + bar && Math.abs(b) > 1e-12 * s.area) fault('sums', 'the heat a run made is off its own at fine steps', { size: Math.abs(a / b - 1), text: `${a} J/m², ${b} in 400 steps and more` });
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
      const z = dev.impedance({ from: from && s.engine !== 'worker' ? r : r.state, terminal: c.terminal, f, ...(s.k % 2 && { profiles: true }) });
      stats.solves++;
      if (z.code === 'call.refused') { unjudged('spectrum', 'nothing to read there'); return; }
      if (!z.ok) { fault('refused', `${z.code} (a spectrum)`, { code: z.code, text: z.detail ?? z.reason }); return; }
      judged('spectrum');
      if (![...z.Z.re, ...z.Z.im].every(Number.isFinite)) fault('picture', 'a spectrum with a NaN in it');
      if (s.k % 2) for (const { profile: q } of z.points) if (q.phi.re.length !== r.x.length || Object.values(q.c).some(({ re }) => re.length !== r.x.length)) fault('picture', "a swing inside isn't as long as its device");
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
          if (g.do === 'jump' || (g.to !== c.home && (g.to === c.lo || g.to === c.hi))) if (unloaded(last) && !late()) await priced('back', () => beside(last, at, null, "at a slider's end"));
          await onFiner(last, 'where a slider was left');
          return;
        }
        for (const to of way) { if (dead || late()) return; if (!(await moved([{ c: g.c, to }], g.burst ?? 1))) return; }
      } else if (g.do === 'flurry') {
        if (s.page === 'solve') { if (await solved(g.moves)) await onFiner(last, 'after several at once'); }
        else await moved(g.moves, 1);
      } else if (g.do === 'play') {
        if (s.page !== 'play') return;
        // (a page whose clock stops at the run's end: two thirds of the way in, and the frames go on until the run is there, or twenty more)
        if (s.pace === 'end') end = (clock ?? page.r.time ?? 0) + Math.ceil((2 * g.frames) / 3) * s.by;
        for (let k = 0; k < g.frames + (end === null ? 0 : 20) && !dead && !late(); k++) { if (end !== null && (page.r.time ?? 0) >= end - grain) break; if (!(await frame())) return; }
        end = null; clock = null;
      } else if (g.do === 'pause') {
        clock = null;
        if (g.then) await moved([{ c: g.then.c, to: g.then.to }], 0);
      } else if (g.do === 'wait') {
        await oneCall();
        const o = { to: (page.r.time ?? 0) + g.to, promise: s.promise }, out = await timed('wait', () => page.advance(o));
        begin(); clock = null;
        paint(out.r, out.info);
        if (!out.r) { await refused(out.info, 'a long wait'); dead = true; return; }
        seen(out.r); last = out.r; good = [...at];
      } else if (g.do === 'reset') {
        await oneCall();
        await anew();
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
      else if (g.do === 'check') agrees();
      else if (g.do === 'sweep') await sweep(g);
      else if (g.do === 'wave') await playWave(g);
      else if (g.do === 'until') await playUntil(g);
      else if (g.do === 'define') await redefine(g);
    }
    // the kit's check behind its button: what it fails is a word the page's own picture lacked
    function agrees() {
      const r = page.r;
      if (r.state?.status !== 'steady' || s.engine === 'worker') { unjudged('check', 'no steady answer to ask it of, or a Worker\'s'); return; }
      const bad = lib.check(r, { refine: false }).items.filter((it) => it.ok === false);
      judged('check');
      if (bad.length && !codes(r).length) fault('warning', `the check button fails ${bad.map((it) => it.name).join(', ')} where the page says nothing`, { text: bad[0].summary });
    }
    // a curve from here to the slider's ends and back, as a page draws one beside its picture: every point answered, and the point here the page's own
    async function sweep(g) {
      const c = s.controls[g.c], dev = page.device(), V0 = at[g.c], path = [...Array.from({ length: g.points }, (_, k) => c.lo + ((c.hi - c.lo) * k) / (g.points - 1)), V0], from0 = page.r;
      let r = from0;
      for (const V of path) {
        const q = await timed('solve', async () => { const x = await dev.solve({ from: r, ...driveAt(at), V: { ...driveAt(at).V, [c.terminal]: V } }); return { r: x.ok ? x : null, info: x }; });
        if (late()) return;
        if (!q.r) { refusal(q.info, 'a sweep'); if (!q.info.error) { judged('refused'); fault('refused', `${q.info.code} (a sweep)${/^limit|steady/.test(q.info.code) ? ': a limit' : ''}`, { code: q.info.code, text: `at ${V} V: ${q.info.reason} | ${q.info.detail ?? ''}`.slice(0, 500) }); } return; }
        r = q.r; seen(r);
      }
      if (!unloaded(r)) { unjudged('back', 'a sweep moved what it holds sealed'); return; }
      judged('back');
      const far = apart(r, from0, { gross, area: s.area });
      if (far) { const two = await rests(r, from0); fault(two ? 'two rests' : 'back', two ? `${two} after a sweep` : `${far.of} after a sweep out and back`, { size: far.size, text: far.text }); }
    }
    // a waveform handed whole to every frame, begun where the clock is; then let go to the slider's value
    async function playWave(g) {
      const c = s.controls[g.c], t0 = page.r.time ?? 0, P = g.period * s.by, v = at[g.c], half = c.kind === 'light' ? v : g.size * (c.hi - c.lo), cut = (x) => Math.min(Math.max(x, Math.min(c.lo, v)), Math.max(c.hi, v)), [lo, hi] = [cut(v - half), cut(c.kind === 'light' ? v : v + half)];
      if (c.kind === 'R') return;
      wave[g.c] = g.shape === 'scan' ? { t: [t0, t0 + P / 4, t0 + (3 * P) / 4, t0 + P], values: [v, hi, lo, v], repeat: true }
        : g.shape === 'square' ? { t: [t0, t0 + P / 2, t0 + P / 2, t0 + P], values: [hi, hi, lo, lo], repeat: true }
          : g.shape === 'pulses' ? { t: [t0, t0 + P / 10, t0 + P / 10, t0 + P], values: [hi, hi, v, v], repeat: true } : { t: [t0, t0 + P], values: [v, hi] };
      for (let k = 0; k < g.frames && !dead && !late(); k++) if (!(await frame())) return;
      delete wave[g.c];
      for (let k = 0; k < 3 && !dead; k++) if (!(await frame())) return;
    }
    // a current held until the voltage gets to a level (a battery's cutoff, a nerve's threshold), and what a page does then
    async function playUntil(g) {
      const c = s.controls[g.c];
      await oneCall();
      if (at[g.c] === 0) at[g.c] = c.hi > 0 ? c.hi : c.lo;
      for (let turn = 0; turn <= g.turns && !dead && !late(); turn++) {
        // (two frames in, its ohmic part past: the level some way on, as far as it goes in half the frames left, or g.by if that's less)
        if (!(await frame())) return;
        const V1 = last.terminals[c.terminal].V;
        if (!(await frame())) return;
        await oneCall();
        const V0 = last.terminals[c.terminal].V, up = V0 >= V1, far = Math.min(g.by, Math.max(1e-3, 0.5 * g.frames * Math.abs(V0 - V1))), level = +(V0 + (up ? far : -far)).toPrecision(6);
        until = { of: 'V', terminal: c.terminal, level, ask: { V: { [c.terminal]: up ? { above: level } : { below: level } } } };
        let stopped = false;
        for (let k = 0; k < g.frames && !stopped && !dead && !late(); k++) { if (!(await frame())) return; stopped = !!page.r.stopped; }
        await oneCall();
        until = null; clock = null;
        if (!stopped) { unjudged('until', 'a level not got to'); return; }
        if (g.then === 'turn') at[g.c] = Math.min(c.hi, Math.max(c.lo, -at[g.c])); else if (g.then === 'let go') at[g.c] = 0;
        if (at[g.c] === 0 || g.then === 'on') { for (let k = 0; k < 5 && !dead; k++) if (!(await frame())) return; return; }
      }
    }
    // a running page given its device anew with a slider moved, or a wrong one, which it must refuse and run on as it was
    async function redefine(g) {
      if (!g.wrong) { await oneCall(); at[g.c] = g.to; await anew(); return; }
      const was = page.r, out = await timed('solve', () => page.define({ ...base.definition, regions: [] }));
      judged('define');
      if (out.r) { fault('error', 'a device with no regions was taken'); return; }
      if (!out.info?.error || !out.info.reason) fault('error', 'a wrong define() with no reason', { text: JSON.stringify(out.info) });
      if (page.live && page.live.result !== was) fault('picture', 'a wrong define() took the page\'s picture away');
    }
    async function anew() {
      const out = await timed('solve', () => page.load(at, true));
      clock = null; used = null; end = null; behind = null;
      for (const j in wave) delete wave[j];
      paint(out.r, out.info);
      if (!out.r) { await refused(out.info, 'a reset'); return; }
      last = out.r; good = [...at]; if (s.page === 'solve') faithful(last);
    }
    // sliders moved while it runs: a drive waits for the next frame, hardware is an edit now
    async function moved(moves, frames) {
      for (const m of moves) {
        if (s.controls[m.c].kind === 'R') await oneCall();
        at[m.c] = m.to;
        delete wave[m.c];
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
    if (late()) { unjudged('session', `cut short at ${limitMs / 1000} s of CPU`); return finish(); }
    if (dead) return finish();
    if (s.page === 'solve') {
      const away = at.map((v, c) => ({ c, to: home[c] })).filter((m) => at[m.c] !== m.to);
      if (!away.length || (await solved(away))) {
        // (a last event that changes nothing: what is said then is of this state, not of the way here)
        const c = s.controls.findIndex((q) => q.kind !== 'edit'), still = c < 0 ? null : await timed('solve', () => page.set([changeOf(c, home[c])]));
        if (still?.r) last = still.r;
        if (plant === 'drift') last = { ...view(last), terminals: Object.fromEntries(Object.entries(last.terminals).map(([n, t]) => [n, { ...t, V: t.V + 5e-3 }])) };
        if (plant === 'stale') last = { ...view(last), warnings: [...last.warnings, { code: 'grid.error', message: 'planted' }] };
        await priced('back', () => beside(last, at, opened, 'back at its first settings'));
      } else fault('refused', "the way home is refused, where the page opened", {});
    } else if (!s.settle) {
      for (const j in wave) delete wave[j];
      for (const [c, v] of home.entries()) if (at[c] !== v) await moved([{ c, to: v }], 0);
      const dev = page.local(), r = dev.solve({ from: s.engine === 'worker' ? clone(last.state) : last, ...driveAt(at) });
      stats.solves++;
      // (a rest the page asks for after a run: the device's own, wherever nothing is sealed or its contents were moved by the run)
      if (!r.ok) { refusal(r, 'left to rest'); judged('refused'); const f = await start(at); fault('refused', `${r.code} (left to rest), ${f.r.ok ? 'where a fresh page answers' : 'a fresh page too'}`, { code: r.code, text: r.detail ?? r.reason }); } else {
        last = r;
        if (unloaded(r)) await priced('back', () => beside(r, at, null, 'left to rest after a run')); else unjudged('back', 'what it holds sealed is the run\'s');
      }
    }
    return finish();
    function view(r) { return { kind: r.kind, terminals: r.terminals, x: r.x, c: r.c, mu: r.mu, amounts: r.amounts, warnings: r.warnings, state: r.state }; }
    function finish() {
      const e = (stats.each ?? []).sort((a, b) => a - b), mid = e.length ? e[e.length >> 1] : 0, mode = s.promise ? 'the promise on' : 'promise: false';
      // (not on a budget: here it is counted, not timed, so that a session is its number's alone)
      if (s.budgetMs === null && e.length > 5 && mid > 60) fault('slow', `the middle frame of a run takes over 60 ms (${mode})`, { size: mid, text: `${mid.toFixed(0)} ms of CPU, ${((stats.steps ?? 0) / stats.frames).toFixed(0)} steps a frame, ${last?.x?.length} nodes, sliders ${s.feed}` });
      else if (s.budgetMs === null && stats.worst?.kind === 'frame' && stats.worst.ms > 1000) fault('slow', `one frame takes over 1 s (${mode})`, { size: stats.worst.ms, text: `${stats.worst.ms} ms, ${stats.worst.steps} steps, at ${stats.worst.at}` });
      if (stats.worst?.kind === 'solve' && stats.worst.ms > 2000) fault('slow', 'one answer to a slider takes over 2 s', { size: stats.worst.ms, text: `${stats.worst.ms} ms at ${stats.worst.at}` });
      return { faults, stats, notes };
    }
  } catch (e) {
    // (the fuzzer's own, or the library's thrown where a page would not be calling)
    fault('error', `threw in the session: ${plain(first(e))}`, { text: String(e?.stack ?? e).split("\n").slice(0, 14).join(' | ') });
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
  const c = (j) => { const q = s.controls[j]; return q.what === 'T' ? 'T' : q.kind === 'edit' ? q.paths[0][0] + (q.paths.length > 1 ? ' …' : '') : q.kind === 'light' ? 'light' : `${q.kind}.${q.terminal}`; }, to = (m) => `${c(m.c)} to ${num(m.to)}${s.controls[m.c].kind === 'edit' && s.controls[m.c].what !== 'T' ? '×' : ''}`;
  return g.do === 'drag' ? `drag ${to(g)} in ${g.moves}${g.burst > 1 ? `, ${g.burst} at a time` : ''}` : g.do === 'jump' ? `jump ${to(g)}` : g.do === 'flurry' ? `at once ${g.moves.map(to).join(', ')}` : g.do === 'play' ? `play ${g.frames}` : g.do === 'pause' ? `pause${g.then ? `, jump ${to(g.then)}` : ''}` : g.do === 'kick' ? `kick ${c(g.c)} ${g.up ? 'up' : 'down'} ${num(g.part)} for ${num(g.width)} of a frame` : g.do === 'blink' ? `${c(g.c)} off and on (${g.hold})`
    : g.do === 'wave' ? `${g.shape} on ${c(g.c)}, ${num(g.size)} of its range, ${g.period} frames a period, for ${g.frames}` : g.do === 'until' ? `${c(g.c)} until ${num(g.by)} V on, then ${g.then}${g.then === 'turn' ? ` ×${g.turns}` : ''} (${g.frames})`
      : g.do === 'sweep' ? `sweep ${c(g.c)} in ${g.points}` : g.do === 'define' ? (g.wrong ? 'define a wrong device' : `define with ${to(g)}`) : g.do === 'wait' ? `wait ${num(g.to)} s in one call` : g.do;
};
// the gesture's kind and what it moves, for a cause
export const sort = (s, g) => { const w = (j) => s.controls[j].what; return g.do === 'flurry' ? `several at once` : g.do === 'pause' ? (g.then ? `${w(g.then.c)} while paused` : 'pause') : g.c !== undefined ? `${g.do === 'jump' ? 'drag' : g.do === 'wave' ? `a ${g.shape} on` : g.do} ${w(g.c)}` : g.do; };

/** The shortest session that still has the fault: gestures and frames taken out while it stays. */
export async function shrink(s, id, lib, options = {}, { tries = 30, ms = 90000 } = {}) {
  let best = s, left = tries, most = 60000;
  const began = cpu(), has = async (t) => { if (left-- <= 0 || cpu() - began > ms) return false; const { faults } = await play(t, lib, { ...options, limitMs: most, want: id.slice(0, id.indexOf(':')) }); return faults.some((f) => idOf(f) === id); };
  const cut = async (t) => { if (await has(t)) { best = t; return true; } return false; };
  if (!(await has(s))) return { s, again: false };
  // (a shorter one takes no longer than the whole did)
  most = Math.max(5000, 1.5 * (cpu() - began));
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
