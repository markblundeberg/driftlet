// The kit's refusal and its argument checks, shared by src/kit.js and the modules it re-exports
// (junction.js, unit-warnings.js): every kit refusal is a KitError naming the fix.
import { ours } from './uncaught.js';

/** A kit helper's refusal of its arguments: the message names the fix. */
export class KitError extends Error {
  /** @param {string} message */
  constructor(message) {
    super(message);
    this.name = 'KitError';
    ours(this);
  }
}
export const need = (ok, message) => { if (!ok) throw new KitError(message); };
export const isObj = (v) => v !== null && typeof v === 'object' && !Array.isArray(v);
export const num = (v) => typeof v === 'number' && Number.isFinite(v);
// an options object's keys, each one of known (undefined: no options)
export function options(fn, opts, known) {
  if (opts === undefined) return;
  need(isObj(opts), `${fn}: takes an options object (${known.join(', ')})`);
  for (const k of Object.keys(opts)) need(known.includes(k), `${fn}: ${JSON.stringify(k)} is not an option (${known.join(', ')})`);
}
