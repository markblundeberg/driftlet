// An indexed form is a sparse real covector on compact slots. Construction
// copies its indices and multipliers. Evaluation reads (u,uLo) and rounds the
// compensated dot product once. Pass a reusable two-double accumulator in loops.
import { addTerm } from './kernels/sum.js';

export function form(slots, weights) {
  if (slots.length !== weights.length) throw new RangeError('form: unmatched slots and weights');
  // (typed arrays, a form's own, copy by slice, an Int32Array's slots integers already: Int32Array.from
  // takes the iterator's path, and copying forms that way would be a tenth of a carry onto a new device)
  if (slots instanceof Int32Array && weights instanceof Float64Array) {
    for (let j = 0; j < slots.length; j++) if (slots[j] < 0) throw new RangeError('form: invalid slot');
    for (let j = 0; j < weights.length; j++) if (!Number.isFinite(weights[j])) throw new RangeError('form: invalid weight');
    return { slots: slots.slice(), weights: weights.slice() };
  }
  for (const k of slots) {
    if (!Number.isInteger(k) || k < 0 || k > 0x7fffffff) throw new RangeError('form: invalid slot');
  }
  for (const w of weights) if (!Number.isFinite(w)) throw new RangeError('form: invalid weight');
  return { slots: Int32Array.from(slots), weights: Float64Array.from(weights) };
}

export function evaluateForm(f, u, uLo, acc) {
  acc[0] = acc[1] = 0;
  for (let j = 0; j < f.slots.length; j++) {
    const k = f.slots[j];
    addTerm(acc, f.weights[j], u[k], uLo ? uLo[k] : 0);
  }
  return acc[0] + acc[1];
}
