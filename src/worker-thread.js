// The Web Worker behind driftlet/worker (src/worker.js): it compiles the definitions it's sent, keeps
// each device by an id, runs each verb on it and posts back the result, with what a structured clone
// drops (api.js armorOf) and the call that made it, for the page's side to rebuild the result
// (api.js adoptResult). Replies come in the order of the requests, each by its id.
//
// Loaded in a Worker (a module Worker of its own, or imported by driftlet's boot script), it serves that
// Worker's scope; dist's copy, which awaits its chunk first, holds the messages that arrive meanwhile.
// Imported anywhere else it does nothing until serve(port)
// is called with a port: { postMessage(m), and onmessage or addEventListener('message') } (a Node
// worker_threads parentPort, wrapped; test/fixtures/live-worker.js).
//
// Messages in: { id, op, device, arg, of }, op one of compile (arg the definition), regrid, edit, solve,
// advance, impedance, stability, branch, carry (arg as the verb's, from given as a state), start (a carry for a solve alone, live()'s), release
// (forget the device); of, with a carry or a start, the released device its state is of: { device, definition }. Out: { id, ok: true, value } or { id, ok: false, error: { name, message } }; a
// device's value is { device: id, definition, terminals, x, gating }, a result's { result, armor, call }.
import { compile, ownerOf, armorOf, claimState, kinOf, starts } from './api.js';

const VERBS = new Set(['solve', 'advance', 'impedance', 'stability', 'branch', 'carry']);

/**
 * Serves driftlet/worker's requests on a port.
 * @param {{ postMessage(m: any): void, onmessage?: any, addEventListener?: (type: 'message', fn: (e: { data: any }) => void) => void }} port
 */
export function serve(port) {
  const devices = new Map();
  // (the last released device a carry asked for, compiled again: a run of carries from it compiles it once)
  let next = 1, revived = { device: 0, dev: /** @type {any} */ (null) };
  const describe = (dev) => {
    const id = next++;
    devices.set(id, dev);
    return { device: id, definition: dev.definition, terminals: dev.terminals, x: dev.x, gating: dev.gating };
  };
  const held = (dev, of) => {
    if (!of) return devices.values();
    if (revived.device !== of.device) revived = { device: of.device, dev: kinOf(dev, of.definition) };
    return [revived.dev];
  };
  const answer = ({ id, op, device, arg, of }) => {
    if (op === 'compile') return describe(compile(arg));
    const dev = devices.get(device);
    if (op === 'release') return void devices.delete(device);
    if (!dev) throw new Error(`driftlet/worker: no device ${device} in the worker (released or never compiled)`);
    if (op === 'regrid' || op === 'edit') return describe(dev[op](arg));
    if (op === 'start') { claimState(dev, arg, held(dev, of), !!of); return posted(starts.get(dev)(arg)); }
    if (!VERBS.has(op)) throw new Error(`driftlet/worker: no such request '${op}'`);
    // (a state posted here is a copy, which keeps no device: carry finds its device among those held here,
    // by its key, in dev's lineage, or the released one it's of, compiled again)
    if (op === 'carry') claimState(dev, arg, held(dev, of), !!of);
    const r = op === 'carry' ? dev.carry(arg) : arg === undefined ? dev[op]() : dev[op](arg);
    return posted(r);
  };
  const posted = (r) => {
    const { controls, waves, t0, t1 } = ownerOf(r) ?? {};
    return { result: r, armor: armorOf(r), call: { ...(controls !== undefined && { controls }), ...(waves !== undefined && { waves }), ...(t0 !== undefined && { t0 }), ...(t1 !== undefined && { t1 }) } };
  };
  const receive = ({ data }) => {
    let reply;
    try {
      reply = { id: data.id, ok: true, value: answer(data) };
    } catch (error) {
      reply = { id: data.id, ok: false, error: { name: error?.name ?? 'Error', message: error?.message ?? String(error) } };
    }
    try {
      port.postMessage(reply);
    } catch (error) {
      // (a value the clone can't take: said, rather than the page left waiting)
      port.postMessage({ id: data.id, ok: false, error: { name: 'Error', message: `driftlet/worker: the answer couldn't be posted back: ${error?.message ?? error}` } });
    }
  };
  if (typeof port.addEventListener === 'function') port.addEventListener('message', receive);
  else port.onmessage = receive;
}

// (in a Worker: serve its own scope)
if (typeof WorkerGlobalScope !== 'undefined' && globalThis instanceof WorkerGlobalScope) serve(/** @type {any} */ (globalThis));
