// driftlet/worker's implementation (src/worker.js is the entry, and states the contract): the link to
// a Worker and its requests owed, the WorkerDevice, and live()'s own start (startInWorker, internal:
// its compile with a way to stop the worker before it answers).
import { CallError, ResultError, DefinitionError, compile, internalsOf, starts, adoptResult, failedFrom, isResultValue, fromAnotherCopy, anotherCopy, devicePrototype } from './api.js';
import { copyPlain } from './api-definition.js';
import { quiet } from './uncaught.js';

const ERRORS = { CallError, ResultError, DefinitionError };
const asError = ({ name, message }) => {
  const E = ERRORS[name];
  if (E) return new E(message);
  const e = new Error(message);
  e.name = name;
  return e;
};

// A Worker and its requests owed, by id.
class Link {
  #w; #owed = new Map(); #next = 1; #closed = false;
  constructor(worker) {
    this.#w = typeof worker === 'function' ? worker() : worker ?? startWorker();
    const receive = ({ data }) => {
      if (data?.id === 0 && data.loaded === false) return this.#failAll(`driftlet/worker: the worker couldn't load driftlet (${data.message}): the page's Content-Security-Policy may refuse it, or the URL may not answer; without a Worker (compile(), or live() without worker: true) driftlet runs on the page's own thread`);
      const owed = this.#owed.get(data?.id);
      if (!owed) return;
      this.#owed.delete(data.id);
      if (data.ok) owed.resolve(data.value);
      else owed.reject(asError(data.error));
    };
    if (typeof this.#w.addEventListener === 'function') this.#w.addEventListener('message', receive);
    else this.#w.onmessage = receive;
    const failed = (e) => this.#failAll(`driftlet/worker: the worker failed${e?.message ? `: ${e.message}` : ' (to load, or an error it threw outside a request): a page\'s Content-Security-Policy (worker-src) or sandbox can refuse a Worker, and without one (compile(), or live() without worker: true) driftlet runs on the page\'s own thread'}`);
    if (typeof this.#w.addEventListener === 'function') this.#w.addEventListener('error', failed);
    else this.#w.onerror = failed;
  }
  #failAll(message) {
    const owed = [...this.#owed.values()];
    this.#owed.clear();
    for (const o of owed) { const e = new CallError(message); o.reject(this.#closed ? quiet(e) : e); }
  }
  get closed() { return this.#closed; }
  request(op, device, arg, of) {
    return new Promise((resolve, reject) => {
      if (this.#closed) return reject(quiet(new CallError(`${op}: the worker was closed (dev.close()): compile again, compileInWorker(def)`)));
      const id = this.#next++;
      this.#owed.set(id, { resolve, reject });
      try {
        this.#w.postMessage({ id, op, device, arg, ...(of && { of }) });
      } catch (error) {
        this.#owed.delete(id);
        reject(new CallError(`${op}: can't be sent to a worker (${error?.message ?? error}): a definition and a call's options are plain data, with no functions`));
      }
    });
  }
  release(device) {
    if (this.#closed) return;
    try { this.#w.postMessage({ id: 0, op: 'release', device }); } catch { /* (gone) */ }
  }
  close() {
    if (this.#closed) return;
    this.#closed = true;
    this.#failAll('the worker was closed (dev.close())');
    return this.#w.terminate?.();
  }
}

function startWorker() {
  // (from the page's own origin, a module Worker of the thread, which script-src 'self' allows; from
  // another origin, the library on a CDN, or a sandboxed frame's opaque one, a classic script of the
  // page's own from a blob: URL that imports the thread. The origins decide, since Firefox reports a
  // cross-origin Worker only later, by an error event. The import is dynamic: a static one in a module
  // Worker is fetched as a worker, under the page's worker-src, which an AI chat's canvas limits to blob:,
  // and a dynamic one as a script, under script-src, which allows the CDN; dist/worker-thread.js loads its
  // chunk dynamically too (Firefox fetches a dynamically imported module's static imports as a worker).
  // Messages that arrive before the thread serves are held, by the boot script here (driftletBoot tells
  // the thread so) or by dist's thread itself, then dispatched in order. A classic blob: Worker starts in
  // an opaque origin, where Chrome starts no module one. A refused import is posted back as
  // { id: 0, loaded: false, message })
  const url = new URL('./worker-thread.js', import.meta.url), here = globalThis.origin; // ('null' in a sandboxed frame)
  const code = `globalThis.driftletBoot = true; const held = [], hold = (e) => held.push(e.data); addEventListener('message', hold); import(${JSON.stringify(url.href)}).then(() => { removeEventListener('message', hold); for (const data of held) dispatchEvent(new MessageEvent('message', { data })); }, (e) => postMessage({ id: 0, loaded: false, message: String(e?.message ?? e) }));`;
  try {
    if (here !== 'null' && url.origin === here) return new Worker(url, { type: 'module' });
    return new Worker(URL.createObjectURL(new Blob([code], { type: 'text/javascript' })));
  } catch (e) {
    throw new CallError(`driftlet/worker: the browser refused to start a Worker (${e?.message ?? e}): without one (compile(), or live() without worker: true) driftlet runs on the page's own thread`);
  }
}

const registry = typeof FinalizationRegistry === 'function' ? new FinalizationRegistry(({ link, device }) => link.release(device)) : null;
const RELEASED = (op) => `${op}: this device was released (dev.release()), freed in its worker: use the device it was edited or regridded into, or compile again`;
// (each state a WorkerDevice returned → that device, so a carry of a released device's state sends its
// definition along: the worker no longer holds the model the state belongs to, and compiles it again)
const stateDevices = new WeakMap();

// a call's options as posted: from as a state (a result's, refused as the device would refuse it)
function posted(verb, opts) {
  if (opts === null || typeof opts !== 'object' || !Object.hasOwn(opts, 'from')) return { arg: opts, from: null };
  const f = opts.from;
  if (fromAnotherCopy(f)) throw new CallError(`${anotherCopy(verb, f)} (or pass its state, ${verb === 'carry' ? 'dev.carry(r.state)' : 'from: r.state'})`);
  if (!isResultValue(f)) return { arg: opts, from: f ?? null };
  if (!f.ok) throw failedFrom(verb, f);
  return { arg: { ...opts, from: f.state }, from: f.state };
}

/** A compiled device whose verbs run in a Web Worker (compileInWorker): each a promise of the same result. */
export class WorkerDevice {
  #link; #info; #lineage; #local = null; #released = false;
  /** @param {Link} link @param {any} info (internal: made by compileInWorker, regrid and edit) @param {object} [lineage] (as api.js's) */
  constructor(link, info, lineage = {}) {
    this.#lineage = lineage;
    this.#link = link;
    this.#info = info;
    registry?.register(this, { link, device: info.device }, this);
    starts.set(this, (state) => this.#verb('carry', [state], 'start'));
    Object.freeze(this);
  }
  /** A copy of the definition, its library merged into species and materials. @type {import('./types.js').Definition} */
  get definition() { return copyPlain(this.#info.definition); }
  /** The terminals' names. @type {string[]} */
  get terminals() { return [...this.#info.terminals]; }
  /** Node positions (m), a copy. @type {Float64Array} */
  get x() { return Float64Array.from(this.#info.x); }
  /** Each gated face's calibration. @type {Record<string, { k: number, inside: string, voltage: 'membrane' | 'bath-to-bath' }>} */
  get gating() { return copyPlain(this.#info.gating); }
  // (the same device compiled on this thread, for the helpers that read the compiled model: once)
  #here() { return (this.#local ??= compile(this.#info.definition)); }

  async #verb(verb, args, op = verb) {
    if (this.#released) throw new CallError(RELEASED(verb));
    if (args.length === 0) return this.#adopt(await this.#link.request(verb, this.#info.device, undefined), null);
    const { arg, from } = verb === 'carry' ? posted('carry', { from: args[0] }) : posted(verb, args[0]);
    // (a first argument that isn't an options object is a 1.x form, which the device refuses in its own words)
    if (args.length > 1 && typeof args[0] === 'object' && args[0] !== null) throw new CallError(`${verb} takes one options object, with every option in it: dev.${verb}({ from: r, … }) (a second argument would be ignored)`);
    const value = await this.#link.request(op, this.#info.device, verb === 'carry' ? arg.from : arg, verb === 'carry' ? this.#releasedOf(arg.from) : undefined);
    return this.#adopt(value, verb === 'carry' ? null : from);
  }
  // (the released device of this one's lineage a state is of, for the worker to compile again)
  #releasedOf(state) {
    const source = state && typeof state === 'object' ? [state, state.u, state.uLo].map((a) => stateDevices.get(a)).find(Boolean) : undefined;
    return source && source !== this && source.#released && source.#lineage === this.#lineage ? { device: source.#info.device, definition: source.#info.definition } : undefined;
  }
  #adopt({ result, armor, call }, from) {
    const dev = this, here = () => this.#here();
    const owner = {
      device: dev, from, ...call,
      get local() { return here(); },
      get model() { return internalsOf(here()).model; },
      get meta() { return internalsOf(here()).meta; },
    };
    const r = adoptResult(result, armor, owner);
    // (its arrays too, so that a copy that shares them is known; a failed branch's points are states as well)
    const known = (from) => { try { const { state } = from; for (const a of [state, state?.u, state?.uLo]) if (a && typeof a === 'object') stateDevices.set(a, this); } catch { /* (a kind with no state, or a failed one: its getter says so when read) */ } };
    known(r);
    if (Array.isArray(r.points)) r.points.forEach(known);
    return r;
  }
  async #derived(op, arg) {
    if (this.#released) throw new CallError(RELEASED(op));
    return new WorkerDevice(this.#link, await this.#link.request(op, this.#info.device, arg), this.#lineage);
  }

  /**
   * @overload
   * @param {import('./types.js').SolveOptions} [opts]
   * @returns {Promise<import('./types.js').SolveResult>}
   */
  /** @param {any} [opts] */
  solve(opts) { return this.#verb('solve', [...arguments]); }
  /**
   * @overload
   * @param {import('./types.js').AdvanceOptions} opts
   * @returns {Promise<import('./types.js').AdvanceResult>}
   */
  /** @param {any} [opts] */
  advance(opts) { return this.#verb('advance', [...arguments]); }
  /**
   * @overload
   * @param {import('./types.js').ImpedanceOptions} opts
   * @returns {Promise<import('./types.js').ImpedanceResult>}
   */
  /** @param {any} [opts] */
  impedance(opts) { return this.#verb('impedance', [...arguments]); }
  /**
   * @overload
   * @param {import('./types.js').StabilityOptions} opts
   * @returns {Promise<import('./types.js').StabilityResult>}
   */
  /** @param {any} [opts] */
  stability(opts) { return this.#verb('stability', [...arguments]); }
  /**
   * @overload
   * @param {import('./types.js').BranchOptions} opts
   * @returns {Promise<import('./types.js').BranchResult>}
   */
  /** @param {any} [opts] */
  branch(opts) { return this.#verb('branch', [...arguments]); }
  /**
   * @overload
   * @param {import('./types.js').From} state
   * @returns {Promise<import('./types.js').CarryResult>}
   */
  /** @param {any} state */
  carry(state) {
    if (arguments.length !== 1 || state === undefined || state === null) return Promise.reject(new CallError('carry takes one state: dev.carry(r.state) (or a result r), a state of a device this one was made from by regrid or edit, or made with it from one'));
    if (isResultValue(state) && !state.ok) return Promise.reject(new ResultError(`carry: the result is a failed ${state.kind}, which has no state: ${state.reason}`));
    return this.#verb('carry', [state]);
  }
  /**
   * The same device on another grid, in the same Worker: the top-level options replace the
   * definition's grid and every region's own; regions: { name: options } replaces those regions'.
   * @overload
   * @param {import('./types.js').GridOptions & { regions?: Record<string, import('./types.js').GridOptions> }} grid
   * @returns {Promise<WorkerDevice>}
   */
  /** @param {any} grid */
  regrid(grid) { return arguments.length === 1 ? this.#derived('regrid', grid) : Promise.reject(new CallError('regrid takes one grid object: dev.regrid({ hmin, hmax, ratio, minCells, hLeft, hRight, regions: { name: options } })')); }
  /**
   * The device with a hardware change, in the same Worker ('/'-paths by name, as dev.edit's).
   * @overload
   * @param {Record<string, unknown>} patch
   * @returns {Promise<WorkerDevice>}
   */
  /** @param {any} patch */
  edit(patch) { return arguments.length === 1 ? this.#derived('edit', patch) : Promise.reject(new CallError("edit takes one patch: dev.edit({ 'regions/n/length': 2e-6 }) ('/'-paths by name, each value replacing what is there whole)")); }
  /**
   * Frees this device in its Worker now (its compiled model) rather than when the page's side collects
   * it: for a device an edit or a regrid replaced. Its calls after reject with a CallError; results it
   * returned keep their readouts, and their states still carry (the Worker compiles this device again for
   * that, so a carry before the release is quicker). The Worker and the rest of its devices run on
   * (close() stops them all).
   */
  release() {
    if (this.#released) return;
    this.#released = true;
    registry?.unregister(this);
    this.#link.release(this.#info.device);
  }
  /** Stops the Worker (this device's, and every device regrid or edit made in it). */
  close() { this.#link.close(); }
}
Object.setPrototypeOf(WorkerDevice.prototype, devicePrototype);

/**
 * Compiles a definition in a Web Worker: the device's verbs run there, each a promise of the result
 * compile(def)'s device would return.
 * @param {import('./types.js').Definition} def
 * @param {{ worker?: any }} [opts] worker: a Worker-like object, or a function returning one (default: driftlet's own, a classic blob: Worker that imports its worker-thread.js)
 * @returns {Promise<WorkerDevice>}
 */
export async function compileInWorker(def, opts) {
  if (opts !== undefined) {
    if (opts === null || typeof opts !== 'object' || Array.isArray(opts)) throw new CallError('compileInWorker(def, { worker }): its options are an object');
    for (const k of Object.keys(opts)) if (k !== 'worker') throw new CallError(`compileInWorker: ${JSON.stringify(k)} is not an option (compileInWorker takes worker: a Worker-like object, or a function returning one)${k === 'url' || k === 'extensions' ? '; extensions are not in 2.0.0' : ''}`);
  }
  return startInWorker(def, opts?.worker).device;
}

/**
 * (internal, for live(): the compile and a way to stop its worker before it answers)
 * @param {any} def @param {any} worker
 */
export function startInWorker(def, worker) {
  const link = new Link(worker);
  const device = link.request('compile', 0, def).then((info) => new WorkerDevice(link, info), (error) => {
    link.close();
    throw error;
  });
  return { device, close: () => link.close() };
}

/**
 * (internal, for live() given a Worker itself: one definition after another compiled in it, a refused one leaving it running)
 * @param {any} worker
 */
export function oneWorker(worker) {
  const link = new Link(worker);
  return { compile: async (/** @type {any} */ def) => new WorkerDevice(link, await link.request('compile', 0, def)), close: () => link.close() };
}
