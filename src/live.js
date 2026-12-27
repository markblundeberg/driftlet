// A live device for demos, for driftlet/kit: changes arrive faster than a device solves them, so those
// made while it works are taken together and solved once, warm from the last good state; the last
// good result is held through every failure. Optionally the device runs in a Web Worker
// (driftlet/worker), keeping the page responsive.
//
// CONTRACT
//
// live(def, { worker?, onresult?, budgetMs?, promise? }) → a live device:
// - set(controls): a drive, { V?, I?, R? } by terminal and light, as a verb's controls (dev.solve's), merged into
//   the drive the device holds (by terminal: naming I on one held at V switches it, as in a call; light by
//   source, one number for every source; a source an edit takes away takes its own along). It
//   is a warm solve from the last good state with no recompile; if that fails, a cold solve of the
//   device at the whole drive; if that fails too, the last good result stays (info.failed, its reason).
//   An answer that leaves out a change refused so, or an edit or a define() refused, and not asked for again, says it does: 'live.left-out'.
// - edit(patch): a hardware change, as dev.edit(patch) ('/'-paths by name): the edited device, the last
//   good state carried to it and solved at the drive; failing that, a cold solve of the edited device;
//   failing that, the device as it was and its last good result. Where the last good result is a
//   transient frame's (an advance's, its state not steady) and no set() comes with the edit, the
//   carried result itself (start 'carried', its clock kept, no solve): the next frame continues it. A
//   frame that can't be carried (with a set() or without) stays, and the device with it (info.failed, the carry's
//   reason): never a cold solve in the middle of a transient. A cold solve (after a set() too) that loses what the last good
//   state had taken in or given out, a battery's charge, says so: 'live.afresh'.
// - define(def): a new definition: compiled, and solved cold at its own drive (the drive set() made is
//   dropped).
// - advance(opts): one frame of a transient, dev.advance({ from: the last result, ...opts }) with the
//   live device's budgetMs and promise unless opts gives its own: done: false where the budget stopped
//   it, and the next frame continues from there (advance({ to, … }) again).
// - solve(opts), impedance(opts): the device's own verbs, for a curve beside the picture: they change nothing that's live.
// Each but those two returns a promise of { result, info }: result the last good result (null before any), info {
// ms, failed, start ('from' warm, 'carried', 'cold', 'stepped'), reason? (whenever it failed: the
// call's, a change's error, or the closing), code, fix and detail (the call's, beside its reason), error? (a wrong change, refused alone: an invalid set()
// or edit() among valid ones made with it; or the closing, the same words), warnings? }. Changes made while one runs are queued; when it ends, every queued set() and edit()
// is taken together (edits in order, controls merged) and solved once, and all their promises resolve
// with that answer. Consecutive queued define() calls compile and solve only the latest definition,
// and all their promises resolve with its answer. The initial solve, set()/edit() batches and each
// advance() keep their places in order. ready is the first solve's promise (cold, the definition's own drive); result the last good result; device the device (both read-only)
// (a CompiledDevice, or with worker a WorkerDevice: its results are rebuilt here and take every helper;
// one an edit replaced is released in its worker, so its own calls then reject).
// onresult(result, info) is called after every step: with each new result, and on a failure with the
// last good one (null before any) and info { failed: true, reason }, so a page that listens only there
// sees the failure (one that ignores info.failed redraws what it had). A change refused alone among others that were
// solved has a call of its own, as a failure's, after their answer. A throw in it is reported
// (reportError, or console.error) without stopping the device. close() stops the worker; every
// promise owed, and every call after, resolves failed.
// Without a worker, each step waits a macrotask first (setTimeout 0), so the page paints and takes
// input between solves; with one, the end of the page's own task, so what it asked for in one go is one step there too. With worker: true, where the page's policy or the browser refuses the Worker, the
// device runs so instead, and info.worker is false. budgetMs bounds an advance frame; a solve runs to its answer (in a worker it
// never blocks the page).
import { compile, CallError, controlsAfter, lightOf, lightSources, starts } from './api.js';
import { isWave, editDefinition } from './api-definition.js';
import { startInWorker, oneWorker } from './worker-device.js';
import { need, isObj, options } from './kit-error.js';
import { coded, fig } from './plain-words.js';

const now = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());
const pause = () => new Promise((resolve) => setTimeout(resolve, 0));
const KINDS = ['V', 'I', 'R'];
const isChange = (kind) => kind === 'set' || kind === 'edit';
// (a failure's info has its reason always, a change refused alone its error too: the same words)
const CLOSED = () => ({ ms: 0, failed: true, worker: false, reason: 'the live device was closed', error: 'the live device was closed' });

// one set()'s controls, checked alone (a refusal names the fix): { V, I, R } by a terminal of the device,
// each value a finite number, and light as a call's. (The solve checks the rest: a terminal nothing passes.)
function controlsError(c, device) {
  const { terminals } = device;
  if (!isObj(c)) return `live.set takes controls, { V: { right: 0.4 } } (V, I, R by terminal), got ${Array.isArray(c) ? 'an array' : typeof c}`;
  for (const k of Object.keys(c)) {
    if (k === 'light') {
      try { if (c.light !== undefined) lightOf('live.set', c.light, lightSources(device.definition.light)); } catch (error) { return error.message; }
      continue;
    }
    if (!KINDS.includes(k)) {
      if (['contacts', 'regions', 'bulkReactions', 'species', 'materials', 'interfaces', 'ports', 'T', 'grid'].includes(k)) return `live.set takes controls in 2.0 ({ V: { right } }); a hardware change is live.edit(patch) ('/'-paths by name), a new definition live.define(def)`;
      return `live.set: ${JSON.stringify(k)} is not a control (V, I and R, each by terminal, and light)`;
    }
    if (!isObj(c[k])) return `live.set: ${k} is an object by terminal name, { ${k}: { right: … } }`;
    for (const [t, v] of Object.entries(c[k])) {
      if (!terminals.includes(t)) return `live.set: ${k}.${t}: no terminal ${JSON.stringify(t)} (this device has ${terminals.join(', ')})`;
      if (typeof v !== 'number' || !Number.isFinite(v)) return `live.set: ${k}.${t} is a number (${k === 'V' ? 'V' : k === 'I' ? 'A/m² into the device' : 'Ω·m²'}), got ${JSON.stringify(v) ?? String(v)}`;
    }
  }
  return null;
}
// a drive with a set()'s controls merged in, by terminal: I replaces V and R there; V or R replaces I; light by source
function merged(drive, c, device) {
  const out = { V: { ...drive.V }, I: { ...drive.I }, R: { ...drive.R }, light: { ...drive.light, ...(c.light !== undefined && lightOf('live.set', c.light, lightSources(device.definition.light))) } };
  for (const k of KINDS) {
    for (const [t, v] of Object.entries(c[k] ?? {})) {
      if (k === 'I') { delete out.V[t]; delete out.R[t]; } else delete out.I[t];
      out[k][t] = v;
    }
  }
  return out;
}
const DRIVES = [...KINDS, 'light'];
// what the page asked for, was refused, and hasn't asked for since or taken back: its controls not those in force, its edits by path
function leftOut(wanted, refusedEdits, drive, def, r) {
  const out = [];
  for (const k of DRIVES) for (const [t, v] of Object.entries(wanted[k])) {
    const at = k === 'light' ? r.light?.[t] : r.terminals[t], here = at && { V: at.V, I: at.current, light: at.multiple }[k];
    if (!at || drive[k][t] === v || here === v) continue;
    out.push(k === 'V' ? `${fig(v, 4)} V at the '${t}' terminal (here ${fig(here, 4)} V)` : k === 'light' ? `${fig(v, 4)} times the light` : `${k === 'I' ? 'a current' : 'a resistance'} of ${fig(v, 4)} at the '${t}' terminal`);
  }
  // (an edit to what is there already is in the answer; the kit's note of who gave a number aside)
  const text = (d) => JSON.stringify(d, (k, v) => (k === 'own' ? undefined : v)), there = ([path, value]) => { try { return text(editDefinition(def, { [path]: value })) === text(def); } catch { return false; } };
  for (const e of refusedEdits) if (!e[0]) out.push('a new definition'); else if (!there(e)) out.push(`a new value of '${e[0]}'`);
  if (!out.length) return null;
  return {
    code: 'live.left-out', message: `This doesn't show a change that was refused before: ${out[0]}${out.length > 1 ? `, and ${out.length - 1} more` : ''}.`,
    fix: 'Make that change again (the same set(), edit() or define()), or put its slider back to what is shown, with a call too.', detail: `refused, and not in the answer: ${out.join('; ')}`,
  };
}
// what a state had gained or lost since its device's own start (own), and an answer from such a start (r) doesn't hold: an amount both conserve. (The own
// start asked too, since an edit may change that by itself: other fixed charge, other ions beside it)
function goneFrom(state, own, r) {
  const of = (x, label) => x?.amounts?.find((a) => a.label === label)?.amount, all = [state, r].flatMap((x) => (x.amounts ?? []).map((a) => Math.abs(a.amount)));
  const far = (a, b) => Math.abs(a - b) > 1e-3 * Math.max(Math.abs(a), Math.abs(b)) + 1e-9 * Math.max(...all), share = (g) => Math.abs(g.after / g.before - 1);
  const gone = (state.amounts ?? []).map(({ label, amount }) => ({ what: label, before: amount, after: of(r, label), own: of(own, label) })).filter((g) => g.after !== undefined && far(g.before, g.after) && !(g.own !== undefined && !far(g.before, g.own))).sort((a, b) => share(b) - share(a));
  if (!gone.length) return null;
  const [{ before, after }] = gone;
  return {
    code: 'live.afresh', amounts: gone.map(({ what, before, after }) => ({ what, before, after })),
    message: `This is worked out from the device as it was made: what went into it or out of it since then is gone${Math.abs(Math.log10(after / before)) < 4 ? `, and it holds ${fig(100 * (after / before))}% of what it held` : ''}.`,
    fix: 'Run it to where it was again from here (advance()), or give the edit the amount to start with (a c0).', detail: `the state before couldn't be kept, and the amounts are a cold start's: ${gone.map((g) => `${g.what}, ${fig(g.before, 4)} before and ${fig(g.after, 4)} here`).join('; ')}`,
  };
}
// a frame's controls as it leaves them: each wave at its value where the frame stopped
function left(o, state, device) {
  const now = controlsAfter(state), light = o.light === undefined ? undefined : lightOf('live.advance', o.light, lightSources(device.definition.light), { waves: true });
  return Object.fromEntries([...KINDS.map((k) => [k, o[k]]), ['light', light]].filter(([, part]) => part).map(([k, part]) => [k, Object.fromEntries(Object.entries(part).map(([name, v]) => [name, isWave(v) ? now[k][name] ?? 1 : v]))]));
}
const sameDrive = (a, b) => DRIVES.every((k) => Object.keys({ ...a[k], ...b[k] }).every((t) => a[k][t] === b[k][t]));
const callControls = (drive) => Object.fromEntries(DRIVES.filter((k) => Object.keys(drive[k]).length).map((k) => [k, drive[k]]));

/**
 * What a live device's step says beside its result.
 * @typedef {object} LiveInfo
 * @property {number} ms the step's wall time
 * @property {boolean} worker true where the device runs in a Web Worker: false without worker, or where the page refused one
 * @property {boolean} failed true where the change wasn't answered: the result is the last good one
 * @property {'from' | 'carried' | 'cold' | 'stepped'} [start] how the answer was reached
 * @property {string} [reason] why, where it failed (the call's reason, or a change's error), in words for the page
 * @property {string} [code] the call's code, where the call refused ('limit.depleted', …)
 * @property {string} [fix] what the page's author can write to change that, beside code
 * @property {string} [detail] the solver's own account of it, beside code
 * @property {string} [error] a wrong change, refused alone
 * @property {import('./types.js').Warning[]} [warnings] the answer's warnings
 * @property {boolean} [done] an advance frame's: false where its budget stopped it short of to
 */
/**
 * A live device's answer: a solve's, an advance frame's, or a carry's (an edit between transient
 * frames: the frame's state carried to the edited device, its clock kept, and the next frame continuing it).
 * @typedef {import('./types.js').SolveResult | import('./types.js').AdvanceResult | import('./types.js').CarryResult} LiveResult
 */
/** @typedef {{ result: LiveResult | null, info: LiveInfo }} LiveAnswer */
/**
 * A live device (the kit's live()).
 * @typedef {object} Live
 * @property {(controls: import('./types.js').Controls) => Promise<LiveAnswer>} set a drive: a warm solve from the last good state, no recompile
 * @property {(patch: Record<string, unknown>) => Promise<LiveAnswer>} edit a hardware change (dev.edit's patch), the last state carried
 * @property {(def: import('./types.js').Definition) => Promise<LiveAnswer>} define a new definition, solved cold
 * @property {(opts: Omit<import('./types.js').AdvanceOptions, 'from'>) => Promise<LiveAnswer>} advance one frame of a transient from the last result
 * @property {(opts?: import('./types.js').SolveOptions) => any} solve device.solve(opts), for a curve beside the picture: the live result stays (a Worker's: a promise)
 * @property {(opts: any) => any} impedance device.impedance(opts), as solve
 * @property {Promise<LiveAnswer>} ready the first solve
 * @property {LiveResult | null} result the last good result (null before any; read-only)
 * @property {import('./api.js').CompiledDevice | import('./worker.js').WorkerDevice | null} device the device (null until compiled; read-only)
 * @property {() => void} close stop the worker, if any; what's owed resolves failed
 */

/**
 * A device for live demos: set(controls) as often as a slider moves, and draw what comes back (or in
 * onresult). One step at a time, each warm from the last good state; changes made meanwhile are taken
 * together. With worker (true, a Worker-like object or a function returning one) the device runs in a
 * Web Worker (driftlet/worker), or, where the page won't start one, on the page's thread all the same.
 * @param {import('./types.js').Definition} def
 * @param {{ worker?: any, onresult?: (result: LiveResult | null, info: LiveInfo) => void, budgetMs?: number, promise?: boolean }} [opts]
 *   onresult: called after every step, on a failure too (the last good result, null before any; info.failed, info.reason)
 * @returns {Live}
 */
export function live(def, opts) {
  need(opts === undefined || !isObj(opts) || !('onsolution' in opts), 'live: onsolution became onresult in 2.0 (onresult(result, info), a result as a verb returns it)');
  need(opts === undefined || !isObj(opts) || !('maxRamp' in opts), "live: maxRamp is gone in 2.0: a solve ramps and continues by itself, and a change it can't reach from the last state is solved cold");
  options('live', opts, ['worker', 'onresult', 'budgetMs', 'promise']);
  const { worker = false, onresult, budgetMs, promise } = opts ?? {};
  need(onresult === undefined || typeof onresult === 'function', 'live: onresult is a function, onresult(result, info)');
  need(budgetMs === undefined || (typeof budgetMs === 'number' && budgetMs >= 0), `live: budgetMs is an advance frame's wall-time budget in ms, a number ≥ 0, got ${JSON.stringify(budgetMs)}`);
  need(promise === undefined || typeof promise === 'boolean', 'live: promise is true or false (advance frames: false for an animation that needs no error bound)');

  let local = !worker;
  let device = null, compileError = null, closed = false, last = null;
  const undriven = () => ({ V: {}, I: {}, R: {}, light: {} });
  // (drive: the controls in force; asked: those set() named, so that one that changes them is solved for)
  let drive = undriven(), asked = undriven();
  // (wanted: every control the page has asked for, a refused one too; refusedEdits: the edits refused, by path, a whole definition's '')
  let wanted = undriven(), refusedEdits = new Map();
  const complete = (r) => { const w = leftOut(wanted, refusedEdits, drive, device.definition, r); if (w) r.warnings.push(w); return r; };
  let queue = [], busy = false;
  // (result and device read-only: a page that wrote lv.result would have been warmed from its own value)
  const aside = (verb) => { need(!closed, `live: ${verb}() after close()`); need(device !== null, `live: ${verb}() is the device's, and there is none ${compileError ? `(${compileError.message})` : 'before the first result: call it in onresult, or after await dev.ready'}`); return /** @type {any} */ (device); };
  const api = /** @type {Live} */ ({
    get result() { return last; },
    get device() { return device; },
    // (each takes one argument: a second would be dropped, a change made without a word)
    set: (...a) => (one('set', a, '{ V: { right: 0.4 } }'), enqueue('set', copy(a[0]))),
    edit: (...a) => (one('edit', a, "{ 'regions/n/length': 2e-6 }"), enqueue('edit', a[0])),
    define: (...a) => (one('define', a, 'def'), enqueue('define', a[0])),
    advance: (...a) => (one('advance', a, '{ by: 1e-3, budgetMs: 10 }'), enqueue('advance', copy(a[0]))),
    // (a curve beside the picture: the device's own verbs, on the side of what's live)
    solve: (...a) => aside('solve').solve(...a),
    impedance: (...a) => aside('impedance').impedance(...a),
    close() {
      closed = true;
      if (device && !local) device.close();
      starting?.close();
      link?.close();
      const owed = queue;
      queue = [];
      for (const j of owed) j.resolve({ result: last, info: CLOSED() });
    },
    ready: /** @type {any} */ (null),
  });
  // (copied when given, so a page editing its object after set() is solved at the value it gave)
  function copy(v) {
    try { return structuredClone(v); } catch { return v; }
  }
  function one(verb, a, example) {
    need(a.length <= 1, `live.${verb} takes one argument, with everything in it: live.${verb}(${example}) (a second would be ignored)`);
  }
  function enqueue(kind, arg) {
    return new Promise((resolve) => {
      if (closed) return resolve({ result: last, info: CLOSED() });
      queue.push({ kind, arg, resolve });
      if (!busy) pump();
    });
  }
  // (a worker's compile under way, stopped by close() before it answers)
  let starting = null;
  // (a Worker given as itself, not as what starts one: there is no other, so every definition is compiled in it, and the
  // device one replaces is released there, where one with a Worker of its own is closed with it)
  const shared = worker && worker !== true && typeof worker !== 'function';
  let link = null;
  const retire = (d) => (shared ? d.release() : d.close());
  const make = async (d) => {
    if (local) return compile(d);
    if (shared) return (link ??= oneWorker(worker)).compile(d);
    let start = null;
    try {
      start = starting = startInWorker(d, worker === true ? undefined : worker);
      return await start.device;
    } catch (error) {
      // (no Worker of its own could be had: here, then. A definition's own error is the same on either side)
      if (worker !== true || device || closed || !(error instanceof CallError)) throw error;
      start?.close();
      local = true;
      return compile(d);
    } finally { if (starting === start) starting = null; }
  };

  async function pump() {
    busy = true;
    try {
      while (queue.length && !closed) {
        await (local ? pause() : null);
        if (closed || !queue.length) break;
        const { kind } = queue[0];
        let n = 1;
        while (n < queue.length) {
          const next = queue[n].kind;
          if (!(kind === 'define' ? next === 'define' : isChange(kind) && isChange(next))) break;
          n++;
        }
        const batch = queue.splice(0, n);
        const t0 = now();
        let out;
        try {
          if (kind === 'define' || kind === 'initial') out = await define(batch.at(-1).arg);
          else if (kind === 'advance') out = await frame(batch[0].arg);
          else out = await changes(batch);
        } catch (error) {
          out = { failed: true, error: `${error?.name ? `${error.name}: ` : ''}${error?.message ?? error}` };
        }
        if (closed) {
          for (const j of batch) j.resolve({ result: last, info: CLOSED() });
          break;
        }
        const info = { ms: now() - t0, ...out.info, failed: !out.result, worker: !local };
        if (out.result) last = out.result;
        if (!out.result) {
          // (reason always, on a failure: the call's, or a change refused alone's error)
          if (out.reason ?? out.error) info.reason = out.reason ?? out.error;
          if (out.detail) Object.assign(info, { ...(out.code && { code: out.code }), ...(out.fix && { fix: out.fix }), detail: out.detail });
          if (out.error) info.error = out.error;
        }
        const { code, fix, detail, ...plain } = info, alone = (own) => ({ ...plain, failed: true, reason: own, error: own });
        batch.forEach((j, k) => {
          const own = out.errors?.[k];
          j.resolve({ result: last, info: own ? alone(own) : info });
        });
        // (on a failure too, with the last good result: a page that listens only here sees it, and one
        // that ignores info.failed redraws what it had. Skipped on a failure, a slider page reading only
        // onresult showed nothing, not even in the console)
        // (and the changes refused alone among others that were solved, each once, after the answer: a status line
        // written from each call keeps what was refused)
        const refusals = out.errors && !out.errors.every(Boolean) ? [...new Set(out.errors.filter(Boolean))].map(alone) : [];
        for (const said of onresult ? [info, ...refusals] : []) {
          try {
            onresult(last, said);
          } catch (error) {
            // (the page's own error: reported as an uncaught one would be, without stopping the device)
            if (typeof globalThis.reportError === 'function') globalThis.reportError(error);
            else console.error(error);
          }
        }
      }
    } finally {
      busy = false;
    }
  }

  // a result's info: how it started, its warnings
  const infoOf = (r, start) => ({ start, ...(r.warnings?.length && { warnings: r.warnings }), ...(r.kind === 'advance' && { done: r.done }) });

  // the first device, or a whole new definition: compiled, and solved cold at its own drive
  // a refused call's account; after a warm solve and a cold one both refused, the one that names a cause (the warm one's,
  // where neither does), with both in detail
  const refused = ({ reason, code, fix, detail }) => ({ reason, code, fix, detail });
  const told = (warm, cold) => (!warm ? cold : { ...(warm.code === 'solve.not-found' && cold.code !== warm.code ? cold : warm), detail: ((a, b) => `${a}; and from cold${a === b ? ', the same' : `: ${b}`}`)(warm.detail ?? warm.reason, cold.detail ?? cold.reason) });
  async function define(d) {
    let next;
    try {
      next = await make(d);
    } catch (error) {
      if (!device) compileError = error;
      else refusedEdits = new Map([['', d]]);
      return { error: `${error?.name ? `${error.name}: ` : ''}${error?.message ?? error}` };
    }
    const r = await next.solve();
    if (!r.ok) {
      if (!device) { device = next; drive = undriven(); asked = undriven(); }
      else { refusedEdits = new Map([['', d]]); if (!local) retire(next); }
      return refused(r);
    }
    if (device && device !== next && !local) retire(device);
    device = next;
    drive = undriven(); asked = undriven(); wanted = undriven(); refusedEdits = new Map();
    return { result: r, info: infoOf(r, 'cold') };
  }

  // a transient's frame, or one an edit carried: its state isn't steady
  const transient = (r) => (r.kind === 'advance' || r.kind === 'carry') && r.state?.status !== 'steady';

  // queued set()s and edit()s, together: edits in order, controls merged, one solve
  async function changes(batch) {
    if (!device) return { error: compileError ? `${compileError.name ?? 'Error'}: ${compileError.message}` : 'the live device has no device' };
    const errors = batch.map(() => undefined), before = wanted;
    let next = device, nextDrive = drive, nextAsked = asked, edited = false;
    // (an edited device no longer wanted, released in its worker at once rather than when the page's
    // side collects it: a FinalizationRegistry may wait for a major collection, which a page that
    // allocates little seldom runs, while each device in the worker holds its compiled model)
    const drop = (d) => { if (!local && d !== device) d.release(); };
    let waiting = null; // (edits refused so far, to be tried with the next: two that only make sense together, a bath's ions, a T and its materials)
    for (const [k, j] of batch.entries()) {
      if (j.kind === 'set') {
        const why = controlsError(j.arg, next);
        if (why) errors[k] = why;
        else { const to = merged(nextDrive, j.arg, next); if (!sameDrive(to, nextDrive)) nextDrive = to; nextAsked = merged(nextAsked, j.arg, next); wanted = merged(wanted, j.arg, next); }
      } else {
        try {
          const was = next;
          try { next = await was.edit(waiting ? { ...waiting.patch, ...j.arg } : j.arg); for (const q of waiting?.at ?? []) errors[q] = undefined; waiting = null; } catch (error) { if (!waiting) throw error; next = await was.edit(j.arg); }
          drop(was);
          edited = true;
        } catch (error) {
          errors[k] = `${error?.name ? `${error.name}: ` : ''}${error?.message ?? error}`;
          if (isObj(j.arg)) waiting = { patch: { ...waiting?.patch, ...j.arg }, at: [...(waiting?.at ?? []), k] };
        }
      }
    }
    // (what the edits asked for, by path in the order they came: from now on refused(k), and so missing from the answers, or as asked)
    const edits = batch.flatMap((j, k) => (j.kind === 'edit' && isObj(j.arg) ? Object.entries(j.arg).map(([path, value]) => /** @type {[string, any, number]} */ ([path, value, k])) : []));
    const note = (refused) => { for (const [path, value, k] of edits) {
      for (const p of refusedEdits.keys()) if (p === path || p.startsWith(`${path}/`)) refusedEdits.delete(p);
      if (refused(k)) refusedEdits.set(path, value);
    } };
    if (errors.every(Boolean)) { drop(next); note(() => true); return { errors, error: errors[0] }; }
    if (edited && Object.keys(nextDrive.light).length) {
      const kept = new Set(Object.keys(next.definition.light ?? {})), light = Object.fromEntries(Object.entries(nextDrive.light).filter(([name]) => kept.has(name)));
      if (Object.keys(light).length < Object.keys(nextDrive.light).length) nextDrive = { ...nextDrive, light };
    }
    // (refused as a whole: what was asked for stays wanted, until it is asked for again or otherwise)
    const no = (out) => { drop(next); note(() => true); return { errors, ...out }; };
    const ctl = callControls(nextDrive), good = last, said = (error) => `${error?.name ? `${error.name}: ` : ''}${error?.message ?? error}`;
    let r = null, start = 'cold';
    try {
      // warm: from the last good state (carried to an edited device; a steady state carry can't map is cold)
      if (good) {
        // (with nothing but the edit, between frames, what's carried is the answer; else a solve is, from a start that needs less:
        // a carry's currents and the φ they set, most of its time in a strictly neutral electrolyte, the solve replaces)
        const shown = edited && nextDrive === drive && sameDrive(nextAsked, asked) && transient(good);
        let from = good;
        if (edited) {
          let why = null, refusal = null;
          try {
            const carried = await (shown ? next.carry(good) : starts.get(next)(good));
            from = carried.ok ? carried : null;
            if (!carried.ok) { refusal = carried; why = carried.reason; }
          } catch (error) {
            from = null;
            why = said(error);
          }
          // (in the middle of a transient a cold solve would be another run: its clock at 0, its drive and its amounts the
          // definition's. The last frame stays, and the device it is of)
          if (!from && transient(good)) {
            return no({ reason: coded("That change can't be carried into a run under way, so the run stays as it was before it.", 'carry.not-found'), code: 'carry.not-found', fix: `The edit can't be carried on from this frame (${why}): start the edited device afresh with define().`, detail: refusal?.detail ?? why });
          }
        }
        // (a transient frame's state, edited and carried, is the transient's: returned as carried, the
        // clock kept, so the next frame continues from it. Solved, a battery particle mid-discharge has
        // no steady state at its held current, and the cold fallback would send its filling back to c0's).
        // And one an edit carried before (kind 'carry', which only this
        // branch returns), so a second edit of a paused transient carries as the first did)
        if (from && shown) {
          r = from;
          start = 'carried';
          // (no time has passed: what was said of the run still holds, and the carry says what there is to say of the state)
          for (const w of good.warnings) if (/^advance\./.test(w.code) && w.code !== 'advance.settled' && !w.note) r.warnings.push(w);
        } else if (from !== good && from?.warnings.some((w) => w.amounts) && (r = await next.solve(ctl)).ok) {
          // (an amount the carry couldn't keep: at a steady state the device's own start has the right one)
          start = 'cold';
        } else if (from) {
          r = await next.solve({ from, ...ctl });
          start = edited ? 'carried' : 'from';
          if (!r.ok && edited) {
            const whole = await next.carry(good);
            if (whole.ok) r = await next.solve({ from: whole, ...ctl });
          }
          // (an amount the carry couldn't keep, the solve from it keeps as it is, and can't know: said here)
          if (r.ok && edited) for (const w of from.warnings ?? []) if (w.amounts) r.warnings.push(w);
        }
      }
      // cold: the device's own start, at the whole drive
      // (not where the warm solve tried that very start too, after the state's: steady.js ownCold)
      if (r && !r.ok && r.diagnostics?.ownCold) return no(refused(r));
      if (!r?.ok) {
        const warm = r;
        r = await next.solve(ctl);
        start = 'cold';
        if (!r.ok) return no(refused(told(warm, r)));
      }
      // (a battery's charge, gone with a state that couldn't be kept; not where the edit names a starting amount)
      if (good && start === 'cold' && !edits.some(([path]) => /(^|\/)(c0|theta0)(\/|$)/.test(path))) {
        let w = goneFrom(good, null, r);
        // (the edited device's own start, asked only where an amount differs: another cold solve, which mustn't cost the page its answer. Not to be had, nothing is said)
        if (w && edited) { let own = null; try { own = await device.solve(callControls(drive)); } catch { own = null; } w = own?.ok ? goneFrom(good, own, r) : null; }
        if (w) r.warnings.push(w);
      }
    } catch (error) {
      // (a wrong drive: the solve's own refusal, a CallError naming the fix)
      drop(next); wanted = before; note(() => true);
      return { errors, error: said(error) };
    }
    const was = device;
    device = next;
    if (!local && was !== next) was.release();
    drive = nextDrive; asked = nextAsked;
    // (an edit refused beside those solved is told by its own call, and from the next answer on)
    note(() => false);
    const result = complete(r);
    note((k) => Boolean(errors[k]));
    return { errors, result, info: infoOf(r, start) };
  }

  // one frame of a transient from the last result
  async function frame(o) {
    if (!device) return { error: compileError ? `${compileError.name ?? 'Error'}: ${compileError.message}` : 'the live device has no device' };
    const good = last;
    if (!good) return { error: 'live.advance: no result to advance from yet (the first solve failed)' };
    if (!isObj(o)) return { error: "live.advance takes advance's options, { to: t } or { by: dt } (from is the last result)" };
    if ('from' in o) return { error: 'live.advance starts from the last result: leave from out' };
    const call = { ...(budgetMs !== undefined && { budgetMs }), ...(promise !== undefined && { promise }), ...o, from: good };
    let r;
    try {
      r = await device.advance(call);
    } catch (error) {
      return { error: `${error?.name ? `${error.name}: ` : ''}${error?.message ?? error}` };
    }
    if (!r.ok) return refused(r);
    // (the controls it leaves in force are the device's, so a set() of another terminal's leaves them alone)
    const now = left(o, r.state, device), to = merged(drive, now, device);
    if (!sameDrive(to, drive)) drive = to;
    wanted = merged(wanted, now, device);
    return { result: complete(r), info: infoOf(r, 'stepped') };
  }

  api.ready = enqueue('initial', def);
  return api;
}
