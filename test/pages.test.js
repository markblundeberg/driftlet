// bench/pages.js, kept running: the pages it plays at random are the bench's work (npm run pages); here, that it still finds every device
// it takes from our own pages, that a session is its number's alone, and that each check still finds the fault planted for it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { SHIPPED, deviceOf, nameOf } from '../bench/page-devices.js';
import { draw, idOf, library, play, shrink } from '../bench/page-session.js';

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
const told = ({ faults }) => faults.filter((f) => f.check !== 'slow').map((f) => `${idOf(f)} | ${f.text}`);

test('a page that solves and one that plays, by each engine: nothing wrong, and something judged', async () => {
  for (const s of [page(), page({ engine: 'loop' }), running(), running({ engine: 'loop', promise: true, feed: 'ramp' }), running({ engine: 'worker', feed: 'once', budgetMs: 4, pace: 'clock' })]) {
    const r = await play(s, lib), { judged } = r.stats;
    assert.deepEqual(told(r), [], `${s.page}, ${s.engine}`);
    assert.ok(judged.back >= 1 && judged.picture >= 3 && (s.page === 'solve' ? judged.grid >= 1 && judged.spectrum === 1 : judged.frames >= 2), `${s.page}, ${s.engine}: ${JSON.stringify(judged)}`);
  }
});

// (an unhandled rejection is node:test's own failure here: npm run pages -- --plant throw)
test('each check finds the fault planted for it', async () => {
  const past = running({ page: 'solve', controls: [slider({ kind: 'I', terminal: 'left', what: 'I', lo: -60, hi: 60, home: 0 })], script: [{ do: 'jump', c: 0, to: 60 }] }); // (60 A/m², where 5 and 10 mM pass 35 at most)
  // (with nothing planted: page() and running() are clean above, and this one is refused as it should be)
  assert.deepEqual(told(await play(past, lib)).map((f) => f.split(' | ')[0]), ['refused: limit.depleted (a solve), a fresh page too: a limit']);
  for (const [plant, s, id] of [
    ['drift', page(), "back: a terminal's voltage back at its first settings"],
    ['slip', running(), /^frames: a current off in frames/],
    ['late', page(), "picture: the answer isn't at the slider's voltage"],
    ['stale', page(), /^warning: still says grid\.error/],
    ['coarse', page(), /^warning: a terminal's current over 3% off a grid twice as fine/],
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
  assert.deepEqual(a, b);
  const s = page({ script: [{ do: 'drag', c: 1, to: 2, moves: 2, burst: 1 }, { do: 'spectrum' }, { do: 'drag', c: 0, to: 0.7, moves: 4, burst: 1 }] }), id = "picture: the answer isn't at the slider's voltage";
  const { s: least, again } = await shrink(s, id, lib, { plant: 'late' });
  assert.ok(again && least.script.length <= 1 && (least.script[0]?.moves ?? 1) === 1, JSON.stringify(least.script));
});
