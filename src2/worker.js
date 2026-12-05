// driftlet/worker: a compiled device whose verbs run in a Web Worker, so a page stays responsive while
// it solves. The same device and the same results as compile(def)'s, each verb a promise.
//
// CONTRACT
//
// compileInWorker(def, { worker? }) → Promise<WorkerDevice>: the definition compiled in a Worker (a
// module Worker running src2/worker-thread.js, started here; or the Worker-like object worker gives, or
// a function returning one: { postMessage, onmessage or addEventListener, onerror?, terminate }). A
// definition compile refuses rejects with its DefinitionError, the same message.
// A WorkerDevice reads as a CompiledDevice does, synchronously: definition, terminals, x, gating. Its
// verbs solve, advance, impedance, stability, branch and carry take the same options and resolve with
// the same result, to the last bit: a result of this device (its readouts the worker's, posted; every
// getter a clone drops armed again, so a failed result's readouts throw their reason and 1.x's
// renames throw theirs). A wrong call rejects with the CallError (or ResultError) compile(def)'s device
// throws, the same message; a value postMessage can't clone (a function) rejects with a CallError
// saying so. regrid(grid) and edit(patch) resolve with a WorkerDevice in the same Worker, whose carry
// takes the states of every device of its lineage (this one, its regrids and edits, theirs) that the
// Worker still holds: a state posted there is a copy, found by its key among them.
// States cross both ways: from takes a state or a result of this device, or of compile(def) on the
// page's thread (a state belongs to its model, by key, whichever thread computed it), and a result
// of this device is from for a page's own compile(def) of the same definition.
// The helpers take its results as they take a local one's: traces, bandDiagram, speciesRole and
// level read the definition (here at once); particles, polarization and check read the compiled model,
// so the first of them on a device compiles it on the page's thread, once (check(r) also solves there).
// close() stops the Worker: every promise still owed, and every call after, rejects with a CallError.
// The devices the Worker holds are released when their WorkerDevice is collected (FinalizationRegistry,
// where there is one).
import { CallError, ResultError, DefinitionError, compile, internalsOf, adoptResult, failedFrom, isResultValue, devicePrototype } from './api.js';
import { copyPlain } from './api-definition.js';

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
      const owed = this.#owed.get(data?.id);
      if (!owed) return;
      this.#owed.delete(data.id);
      if (data.ok) owed.resolve(data.value);
      else owed.reject(asError(data.error));
    };
    if (typeof this.#w.addEventListener === 'function') this.#w.addEventListener('message', receive);
    else this.#w.onmessage = receive;
    const failed = (e) => this.#failAll(`driftlet/worker: the worker failed${e?.message ? `: ${e.message}` : ' (to load, or an error it threw outside a request)'}`);
    if (typeof this.#w.addEventListener === 'function') this.#w.addEventListener('error', failed);
    else this.#w.onerror = failed;
  }
  #failAll(message) {
    const owed = [...this.#owed.values()];
    this.#owed.clear();
    for (const o of owed) o.reject(new CallError(message));
  }
  get closed() { return this.#closed; }
  request(op, device, arg) {
    return new Promise((resolve, reject) => {
      if (this.#closed) return reject(new CallError(`${op}: the worker was closed (dev.close()): compile again, compileInWorker(def)`));
      const id = this.#next++;
      this.#owed.set(id, { resolve, reject });
      try {
        this.#w.postMessage({ id, op, device, arg });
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
  const url = new URL('./worker-thread.js', import.meta.url);
  try {
    return new Worker(url, { type: 'module' });
  } catch {
    // (cross-origin, the library from a CDN: a same-origin module that imports it)
    const blob = new Blob([`import ${JSON.stringify(url.href)};`], { type: 'text/javascript' });
    return new Worker(URL.createObjectURL(blob), { type: 'module' });
  }
}

const registry = typeof FinalizationRegistry === 'function' ? new FinalizationRegistry(({ link, device }) => link.release(device)) : null;
// (each WorkerDevice's link and id, for releaseInWorker)
const handles = new WeakMap();
/**
 * (internal, for live(): a device it replaced, released in its worker now rather than when this side
 * collects it; its calls after reject, as for a device never compiled)
 * @param {WorkerDevice} dev
 */
export function releaseInWorker(dev) {
  const h = handles.get(dev);
  if (!h) return;
  handles.delete(dev);
  registry?.unregister(dev);
  h.link.release(h.device);
}

// a call's options as posted: from as a state (a result's, refused as the device would refuse it)
function posted(verb, opts) {
  if (opts === null || typeof opts !== 'object' || !Object.hasOwn(opts, 'from')) return { arg: opts, from: null };
  const f = opts.from;
  if (!isResultValue(f)) return { arg: opts, from: f ?? null };
  if (!f.ok) throw failedFrom(verb, f);
  return { arg: { ...opts, from: f.state }, from: f.state };
}

/** A compiled device whose verbs run in a Web Worker (compileInWorker): each a promise of the same result. */
export class WorkerDevice {
  #link; #info; #local = null;
  /** @param {Link} link @param {any} info (internal: made by compileInWorker, regrid and edit) */
  constructor(link, info) {
    this.#link = link;
    this.#info = info;
    registry?.register(this, { link, device: info.device }, this);
    handles.set(this, { link, device: info.device });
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

  async #verb(verb, args) {
    if (args.length === 0) return this.#adopt(await this.#link.request(verb, this.#info.device, undefined), null);
    const { arg, from } = verb === 'carry' ? posted('carry', { from: args[0] }) : posted(verb, args[0]);
    const value = await this.#link.request(verb, this.#info.device, verb === 'carry' ? arg.from : arg);
    return this.#adopt(value, verb === 'carry' ? null : from);
  }
  #adopt({ result, armor, call }, from) {
    const dev = this, here = () => this.#here();
    const owner = {
      device: dev, from, ...call,
      get local() { return here(); },
      get model() { return internalsOf(here()).model; },
      get meta() { return internalsOf(here()).meta; },
    };
    return adoptResult(result, armor, owner);
  }
  async #derived(op, arg) {
    return new WorkerDevice(this.#link, await this.#link.request(op, this.#info.device, arg));
  }

  /** @param {import('./types.js').SolveOptions} [opts] @returns {Promise<import('./types.js').SolveResult>} */
  solve(opts) { return this.#verb('solve', arguments.length ? [opts] : []); }
  /** @param {import('./types.js').AdvanceOptions} opts @returns {Promise<import('./types.js').AdvanceResult>} */
  advance(opts) { return this.#verb('advance', arguments.length ? [opts] : []); }
  /** @param {import('./types.js').ImpedanceOptions} opts @returns {Promise<import('./types.js').ImpedanceResult>} */
  impedance(opts) { return this.#verb('impedance', arguments.length ? [opts] : []); }
  /** @param {import('./types.js').StabilityOptions} opts @returns {Promise<import('./types.js').StabilityResult>} */
  stability(opts) { return this.#verb('stability', arguments.length ? [opts] : []); }
  /** @param {import('./types.js').BranchOptions} opts @returns {Promise<import('./types.js').BranchResult>} */
  branch(opts) { return this.#verb('branch', arguments.length ? [opts] : []); }
  /** @param {import('./types.js').From} state @returns {Promise<import('./types.js').CarryResult>} */
  carry(state) {
    if (arguments.length !== 1 || state === undefined || state === null) return Promise.reject(new CallError('carry takes one state: dev.carry(r.state) (or a result r), a state of a device this one was made from by regrid or edit, or made with it from one'));
    if (isResultValue(state) && !state.ok) return Promise.reject(new ResultError(`carry: the result is a failed ${state.kind}, which has no state: ${state.reason}`));
    return this.#verb('carry', [state]);
  }
  /** The same device on another grid, in the same Worker. @param {any} grid @returns {Promise<WorkerDevice>} */
  regrid(grid) { return arguments.length === 1 ? this.#derived('regrid', grid) : Promise.reject(new CallError('regrid takes one grid object: dev.regrid({ hmin, hmax, ratio, minCells, hLeft, hRight, regions: { name: options } })')); }
  /** The device with a hardware change, in the same Worker. @param {Record<string, unknown>} patch @returns {Promise<WorkerDevice>} */
  edit(patch) { return arguments.length === 1 ? this.#derived('edit', patch) : Promise.reject(new CallError("edit takes one patch: dev.edit({ 'regions/n/length': 2e-6 }) ('/'-paths by name, each value replacing what is there whole)")); }
  /** Stops the Worker (this device's, and every device regrid or edit made in it). */
  close() { this.#link.close(); }
}
Object.setPrototypeOf(WorkerDevice.prototype, devicePrototype);

/**
 * Compiles a definition in a Web Worker: the device's verbs run there, each a promise of the result
 * compile(def)'s device would return.
 * @param {import('./types.js').Definition} def
 * @param {{ worker?: any }} [opts] worker: a Worker-like object, or a function returning one (default: a module Worker of driftlet's own)
 * @returns {Promise<WorkerDevice>}
 */
export async function compileInWorker(def, opts) {
  if (opts !== undefined) {
    if (opts === null || typeof opts !== 'object' || Array.isArray(opts)) throw new CallError('compileInWorker(def, { worker }): its options are an object');
    for (const k of Object.keys(opts)) if (k !== 'worker') throw new CallError(`compileInWorker: ${JSON.stringify(k)} is not an option (compileInWorker takes worker: a Worker-like object, or a function returning one)${k === 'url' || k === 'extensions' ? '; extensions are not in 2.0.0' : ''}`);
  }
  return startInWorker(def, opts?.worker).device;
}

// (internal, for live(): the compile and a way to stop its worker before it answers)
export function startInWorker(def, worker) {
  const link = new Link(worker);
  const device = link.request('compile', 0, def).then((info) => new WorkerDevice(link, info), (error) => {
    link.close();
    throw error;
  });
  return { device, close: () => link.close() };
}
