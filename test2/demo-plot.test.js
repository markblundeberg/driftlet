// The demos' own autoscales (demos/helpers.js profiles(), demos/plot.js chart()) read a span or an end
// at roundoff of the data's values as zero: junction's zinc preset draws φ − φ_left, whose top is
// exactly 0 on one tree and 1.6e-13 mV on another (the same root by another Newton path, 2.0/speed-a),
// and profiles() padded the bottom of its axis on the one and the top on the other: the curve 16 px
// lower and a −20 mV tick added. chart() put flat data at ±1 of its value, but data flat to 1e-16 on
// an axis 1e-16 wide. Each is checked by drawing the same data with and without the roundoff.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { cellDef } from './plot-fixtures.js';

// (the stand-ins the demos' helpers read: a document for css(), a window for its pixel ratio)
globalThis.window ??= { devicePixelRatio: 1 };
globalThis.document ??= { documentElement: {} };
globalThis.getComputedStyle ??= () => ({ getPropertyValue: () => '' });
globalThis.location ??= { search: '' };

test("profiles(): an axis end within roundoff of 0 is 0, so junction's zinc φ draws alike on either tree", async () => {
  const { profiles } = await import('../demos/common2.js');
  const r = compile(cellDef()).solve();
  assert.ok(r.ok, r.reason);
  // φ − φ_left in mV, all ≤ 0 but its top: exactly 0, then 1.6e-13 mV (speed-a's measured roundoff)
  const n = r.x.length, curve = Array.from({ length: n }, (_, g) => -20 * Math.sin((Math.PI * g) / (n - 1)) * (g > 0 && g < n - 1 ? 1 : 0));
  const draw = (top) => {
    const el = { clientWidth: 600, innerHTML: '' }, c = curve.slice();
    c[n - 1] = top;
    profiles(el, r, { species: [{ c, label: 'φ − φ_left (mV)', kind: 'level' }], title: 'potential', ylabel: 'mV' });
    return el.innerHTML.replace(/driftlet-plot-[a-z0-9-]+/g, 'ID');
  };
  assert.equal(draw(1.6e-13), draw(0));
  // (a real end above 0, 1e-3 of the span, still pads the top)
  assert.notEqual(draw(0.02), draw(0));
});

test('chart(): data flat to roundoff of its values gets the flat axis, a unit about it', async () => {
  const { chart } = await import('../demos/plot.js');
  const draw = (ys) => {
    const texts = [];
    const kept = { font: '12px system-ui, sans-serif' };
    const ctx = new Proxy(kept, { get: (o, k) => (k in o ? o[k] : k === 'fillText' ? (t) => texts.push(String(t)) : k === 'measureText' ? (t) => ({ width: 6 * String(t).length }) : () => {}), set: (o, k, v) => ((o[k] = v), true) });
    chart({ clientWidth: 600, clientHeight: 300, setAttribute() {}, getContext: () => ctx }, { series: [{ x: [0, 1, 2], y: ys, label: 'V' }], xlabel: 't', ylabel: 'V' });
    return texts;
  };
  const flat = draw([5, 5, 5]);
  assert.deepEqual(draw([5, 5, 5 + 2e-15]), flat);
  assert.ok(flat.includes('4') && flat.includes('6'), `a unit about 5: ${flat.join(' ')}`);
  assert.notDeepEqual(draw([5, 5, 5.01]), flat);
});
