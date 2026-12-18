// bench/pages.js, kept running: the pages it plays at random are the bench's work (npm run pages); here, that it still finds every device
// it takes from our own pages, that a session is its number's alone, and that each check still finds the fault planted for it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { SHIPPED, deviceOf, nameOf } from '../bench/page-devices.js';
import { pulse, semiconductor, shift, square, triangle } from '../src/kit.js';
import { waveAt } from '../src/api.js';
import { draw, idOf, knotsOf, library, play, shrink, temperature } from '../bench/page-session.js';

const root = new URL('../', import.meta.url).href, lib = await library(root);

test('every template and demo it names still compiles a device, with the terminals its sliders drive', async () => {
  for (const s of SHIPPED) {
    const d = await deviceOf(nameOf(s), root), dev = compile(d.def);
    for (const t of Object.keys({ ...d.drives, ...d.currents, ...d.kick })) assert.ok(dev.terminals.includes(t), `${d.name}: no terminal ${t}`);
    if (d.light) assert.ok(Object.keys(dev.definition.light ?? {}).length, `${d.name}: no light`);
  }
});

// a small page of each sort, by hand: a diode whose bias, light-free lifetime and length move
const slider = (over) => ({ log: false, n: 100, ...over });
const page = (over) => ({
  k: 0, device: 'demos/starter', kind: 'demos/starter', t: 1e-8, settle: 0, area: 1, page: 'solve', engine: 'live', promise: false, feed: 'held', pace: 'by', budgetMs: null, by: 1e-10, kick: null,
  controls: [slider({ kind: 'V', terminal: 'right', what: 'V', lo: -0.5, hi: 0.7, home: 0 }), slider({ kind: 'edit', what: 'regions/*/length', paths: [['regions/p/length', 1e-6]], lo: 0.5, hi: 2, log: true, home: 1 })],
  script: [{ do: 'drag', c: 0, to: 0.5, moves: 3, burst: 1 }, { do: 'jump', c: 1, to: 2 }, { do: 'spectrum' }], ...over,
});
// (a running page: iron at an electrode in stirred acid, llms.txt's, its potential about its rest and its layer's length)
const running = (over) => page({
  device: 'llms: an electrode in a stirred solution', kind: 'llms', page: 'play', t: 0.03, by: 3e-4,
  controls: [slider({ kind: 'V', terminal: 'left', what: 'V', lo: 0.21, hi: 1.01, home: 0.51 }), slider({ kind: 'edit', what: 'regions/*/length', paths: [['regions/layer/length', 20e-6]], lo: 0.5, hi: 2, log: true, home: 1 })],
  script: [{ do: 'play', frames: 2 }, { do: 'drag', c: 0, to: 0.6, moves: 2, burst: 2 }, { do: 'kick', c: 0, part: 0.3, width: 0.5, up: true }, { do: 'jump', c: 1, to: 2 }, { do: 'play', frames: 8 }], ...over,
});
// (and a battery's particle, discharged to a level and turned round)
const battery = running({ device: 'electrochemistry: a battery particle', t: 3600, by: 60, area: 4 * Math.PI * 5.22e-6 ** 2, controls: [slider({ kind: 'I', terminal: 'right', what: 'I', lo: -2e-9, hi: 2e-9, home: 0 })],
  script: [{ do: 'drag', c: 0, to: -5e-10, moves: 1, burst: 1 }, { do: 'until', c: 0, by: 0.01, then: 'turn', frames: 30, turns: 1 }] });
const told = ({ faults }) => faults.filter((f) => f.check !== 'slow').map((f) => `${idOf(f)} | ${f.text}`);

test('a page that solves and one that plays, by each engine: nothing wrong, and something judged', async () => {
  for (const s of [page(), page({ engine: 'loop' }), running(), running({ engine: 'loop', promise: true, feed: 'ramp' }), running({ engine: 'worker', feed: 'once', budgetMs: 4, pace: 'clock' })]) {
    const r = await play(s, lib), { judged } = r.stats;
    assert.deepEqual(told(r), [], `${s.page}, ${s.engine}`);
    assert.ok(judged.back >= 1 && judged.picture >= 3 && (s.page === 'solve' ? judged.number >= 1 && judged.spectrum === 1 : judged.frames >= 2), `${s.page}, ${s.engine}: ${JSON.stringify(judged)}`);
  }
});

// (an unhandled rejection is node:test's own failure here: npm run pages -- --plant throw)
test('each check finds the fault planted for it', async () => {
  const past = running({ page: 'solve', controls: [slider({ kind: 'I', terminal: 'left', what: 'I', lo: -60, hi: 60, home: 0 })], script: [{ do: 'jump', c: 0, to: 60 }] }); // (60 A/m², where 5 and 10 mM pass 35 at most)
  // (with nothing planted: page() and running() are clean above, and this one is refused as it should be)
  assert.deepEqual(told(await play(past, lib)).map((f) => f.split(' | ')[0]), ['refused: limit.depleted (a solve), a fresh page too: a limit']);
  for (const [plant, s, id] of [
    ['drift', page(), "back: a terminal's voltage back at its first settings"],
    ['slip', running(), /^frames: a (voltage|current) off in frames/],
    ['slip', running(), "frames: a frame's voltage isn't the one it was given"],
    ['late', page(), "picture: the answer isn't at the slider's voltage"],
    ['stale', page(), /^warning: still says grid\.error/],
    ['coarse', page(), /^number: a current off a grid twice as fine/],
    ['coarse', running({ script: [{ do: 'play', frames: 5 }] }), /^number: a current off in a run/],
    ['booked', running({ promise: true, script: [{ do: 'wave', c: 0, shape: 'scan', size: 0.2, period: 12, frames: 8 }] }), /^sums: the charge a run passed is off/],
    ['overrun', battery, 'frames: frames ran past a level one call stops at'],
    ['quiet', running({ by: 0.03, budgetMs: 4, script: [{ do: 'wave', c: 0, shape: 'square', size: 0.2, period: 3, frames: 20 }] }), /^warning: the run falls behind its page/],
    ['mute', past, 'error: a refusal without its code (a solve)'],
    ['stuck', past, "refused: the page doesn't come back once the slider does (a solve)"],
    ['slow', running({ script: [{ do: 'play', frames: 7 }] }), /^slow: the middle frame of a run takes over/],
  ]) {
    const { faults } = await play(s, lib, { plant }), found = faults.map(idOf);
    assert.ok(found.some((f) => (typeof id === 'string' ? f === id : id.test(f))), `${plant}: ${JSON.stringify(found)}`);
  }
});

test('a session is its number, and a fault is cut down to the moves that make it', async () => {
  const [a, b] = [await draw(7, lib), await draw(7, lib)];
  assert.equal(JSON.stringify(a), JSON.stringify(b));
  const s = page({ script: [{ do: 'drag', c: 0, to: 0.6, moves: 4, burst: 1 }, { do: 'spectrum' }, { do: 'drag', c: 1, to: 2, moves: 2, burst: 1 }] }), id = "picture: the answer isn't at the slider's voltage";
  const { s: least, again } = await shrink(s, id, lib, { plant: 'late' });
  assert.ok(again && least.script.length <= 2 && least.script.every((g) => (g.moves ?? 1) === 1), JSON.stringify(least.script));
});

test('a waveform handed over whole is cut at a frame\'s ends as a call reads it, its jumps with both their sides', () => {
  for (const w of [square({ high: 2, low: -1, period: 0.7, duty: 0.3 }), triangle({ from: -1, to: 3, period: 1.1 }), shift(pulse({ start: 0.4, width: 0.5, amplitude: 2, base: 1 }), 0.1), { t: [0, 1, 1, 2], values: [0, 1, 3, 4] }]) {
    let cut = null;
    for (const [a, b] of [[0, 0.05], [0.05, 0.9], [0.9, 2.95], [2.95, 3]]) {
      const k = knotsOf(w, a, b);
      assert.ok(k.every(([t], j) => t >= a && t <= b && (!j || t >= k[j - 1][0])), JSON.stringify(k));
      assert.ok(Math.abs(k[0][1] - waveAt(w, a, 'right')) < 1e-12 && Math.abs(k.at(-1)[1] - waveAt(w, b, 'left')) < 1e-12, `${JSON.stringify(w)} from ${a} to ${b}: ${JSON.stringify(k)}`);
      for (const x of [0.37, 0.81]) { const t = a + x * (b - a), j = k.findLastIndex((q) => q[0] <= t), [p, q] = [k[j], k[j + 1]]; assert.ok(Math.abs(p[1] + ((q[1] - p[1]) * (t - p[0])) / (q[0] - p[0]) - waveAt(w, t, 'right')) < 1e-9, `at ${t}`); }
      cut = k;
    }
    assert.ok(cut);
  }
});

test("a temperature slider's patch is the library's own device at that temperature, what the author gave by hand moved with it", () => {
  const def = (T, D = 1) => { const lib = semiconductor('Si', { T }); lib.materials.Si.species['e-'].D *= D; return { T, library: [lib], regions: [{ name: 'a', material: 'Si', length: 1e-6, donors: 0.1 }], contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' } } }; };
  for (const D of [1, 0.3]) {
    const dev = compile(def(300, D)), c = temperature(dev.definition, lib), there = dev.edit(c.patch(360)).definition, own = compile(def(360, D)).definition;
    assert.ok(c.lo <= 300 && c.hi >= 360);
    for (const s of ['e-', 'h+']) for (const q of ['D', 'mu0', 'cRef']) { const [x, y] = [there, own].map((d) => d.materials.Si.species[s][q]); assert.ok(Math.abs(x - y) <= 1e-9 * Math.abs(y), `${s} ${q}: ${x} for ${y}`); }
  }
});

test('a page that hands its drive over whole, runs to a level and turns round, waits three years, and is given its device anew: nothing wrong', async () => {
  for (const [s, ask] of [
    [running({ record: true, script: [{ do: 'wave', c: 0, shape: 'scan', size: 0.2, period: 12, frames: 8 }, { do: 'wave', c: 0, shape: 'square', size: 0.1, period: 3, frames: 6 }, { do: 'define', wrong: true }, { do: 'define', c: 1, to: 1.5 }, { do: 'play', frames: 5 }] }), (j) => j.frames >= 2 && j.number >= 1 && j.define === 1],
    [battery, (j) => j.until >= 1],
    // (left alone for three years, a frame some twenty thousand of its clock's grains)
    [running({ script: [{ do: 'wait', to: 1e8 }, { do: 'play', frames: 6 }, { do: 'drag', c: 0, to: 0.6, moves: 2, burst: 2 }, { do: 'wave', c: 0, shape: 'scan', size: 0.2, period: 6, frames: 8 }] }), (j) => j['late clock'] >= 1 && j.frames >= 1],
    [page({ script: [{ do: 'sweep', c: 0, points: 5 }, { do: 'check' }] }), (j) => j.back >= 2 && j.check === 1],
  ]) {
    const r = await play(s, lib);
    assert.deepEqual(told(r), []);
    assert.ok(ask(r.stats.judged), JSON.stringify([r.stats.judged, r.stats.unjudged]));
  }
});
