// The demos' own autoscales (demos/helpers.js profiles(), demos/plot.js chart()) read a span or an end
// at roundoff of the data's values as zero: junction's zinc preset draws φ − φ_left, whose top is
// exactly 0 on one tree and 1.6e-13 mV on another (the same root by another Newton path, 2.0/speed-a),
// and profiles() padded the bottom of its axis on the one and the top on the other: the curve 16 px
// lower and a −20 mV tick added. chart() put flat data at ±1 of its value, but data flat to 1e-16 on
// an axis 1e-16 wide. Each is checked by drawing the same data with and without the roundoff.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { cellDef } from './plot-fixtures.js';

// (the stand-ins the demos' helpers read: a document for css(), a window for its pixel ratio)
globalThis.window ??= { devicePixelRatio: 1 };
globalThis.document ??= { documentElement: {} };
globalThis.getComputedStyle ??= () => ({ getPropertyValue: () => '' });
globalThis.location ??= { search: '' };

test("profiles(): an axis end within roundoff of 0 is 0, so junction's zinc φ draws alike on either tree", async () => {
  const { profiles } = await import('../demos/common.js');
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

test('guess(): one curve from its start to the pen, gaps joined, what lay beyond the pen gone, and none once the run starts', async () => {
  const { guess } = await import('../demos/guess.js');
  const on = {}, canvas = { style: {}, addEventListener: (type, f) => (on[type] = f), setPointerCapture() {}, getBoundingClientRect: () => ({ left: 10, top: 20 }), getContext: () => ({ beginPath() {}, arc() {}, fill() {}, fillText() {} }) };
  let drawn = 0;
  const mine = guess(canvas, { xlim: [0, 8], ylim: [-100, 20], onchange: () => drawn++, n: 8 });
  const at = (x, y) => ({ clientX: 10 + x, clientY: 20 + y, pointerId: 1, button: 0, preventDefault() {} });
  mine.ask(-70);
  mine.over({ at: (X, Y) => [X, Y], to: (x, y) => [x, y] });
  assert.ok(mine.at(0) === -70 && !mine.drawn && Number.isNaN(mine.at(1)) && canvas.style.touchAction === 'none');
  const ys = () => mine.series().y;
  on.pointerdown(at(2, -50)); // a tap two hours in: joined to the start
  on.pointermove(at(4, -30));
  on.pointerup();
  on.pointermove(at(6, 0)); // (not down: nothing)
  assert.deepEqual(ys(), [-70, -60, -50, -40, -30, NaN, NaN, NaN, NaN]);
  on.pointerdown(at(3, 90)); // over what was drawn, and above the chart
  assert.deepEqual(ys(), [-70, -60, -50, 20, NaN, NaN, NaN, NaN, NaN]);
  on.pointermove(at(-3, -50)); // back past the start, which stays
  assert.deepEqual(ys(), [-70, -50, ...new Array(7).fill(NaN)]);
  mine.close();
  on.pointerdown(at(5, 0));
  assert.ok(drawn === 4 && ys()[1] === -50 && Number.isNaN(mine.at(5)) && canvas.style.touchAction === '');
});
