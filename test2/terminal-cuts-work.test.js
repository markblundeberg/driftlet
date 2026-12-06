// A held current's row is read at a cut (src2/terminal-cuts.js), chosen at every step equation's first
// state: once per advance call. Choosing it swept every channel at every candidate cut, O(cuts ×
// channels), 65% of a one-step call on junction's 501-node device (2.0/speed-a: 60 ms a call against 12
// a step inside a long call). Each cut's crossing channels are now the layout's, made once per terminal
// and kept: these tests hold the kept lists to the sweep they replace, entry for entry, and count the
// work.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { compile as compilePublic } from '../src2/index.js';
import { internalsOf } from '../src2/api.js';
import { bath } from '../src2/kit.js';
import { solve } from '../src2/steady.js';
import { workspace, evaluate } from '../src2/assemble.js';
import { terminalCuts, chooseCuts } from '../src2/terminal-cuts.js';
import { diode } from './slice-fixtures.js';

// a diode with one terminal at a held current, its p side on the left (mirrored: on the right, so
// the held terminal's side of a cut is node > g)
function heldDiode({ mirrored = false, held = 'left', cells = 200 } = {}) {
  const def = diode({ mirrored });
  const { V, ...contact } = def.contacts[held];
  def.contacts[held] = { ...contact, I: mirrored === (held === 'left') ? -10 : 10 };
  def.grid = { minCells: cells };
  return compile(def);
}
// bulk-pool.test's pool: a bath, a blocking face for K⁺, and a bulk contact at a held current on the right
function pool() {
  const L = 1e-5, profile = { x: [L, 2 * L], values: [12, 48] };
  const dev = compilePublic({
    T: 300, species: [{ name: 'K', z: 1, cRef: 1000 }, { name: 'A', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { K: { D: 1e-9, mu0: 0 }, A: { D: 2e-9, mu0: 0 } } } },
    regions: [{ name: 'bath', material: 'water', length: L, c0: { K: 10, A: 10 } },
      { name: 'pool', material: 'water', length: L, c0: { K: profile, A: profile } }],
    interfaces: { 'bath|pool': { phi: 'uncharged', species: { K: 'blocked' } } },
    contacts: { left: bath({ K: 10, A: 10 }, { reference: 'A', V: 0 }),
      right: { I: 0, terminal: 'K', phi: 'bulk', species: { K: 'equilibrium' } } },
    grid: { hmin: L / 16, hmax: L / 16 },
  });
  return internalsOf(dev).model;
}

// the sweep the kept lists replaced (terminal-cuts.js before 2.0/speed-a), word for word: every
// channel's net weight at every candidate cut, scored by its conductance
function sweep(model, info, ws) {
  const L = model.layout, n = L.n;
  const g = Float64Array.from(L.channels, (c) => {
    if (c.slot >= 0 || !c.law) return 0;
    let s = 0;
    c.inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (L.kind[x.form.slots[q]] === 'level' || L.kind[x.form.slots[q]] === 'phi' || L.kind[x.form.slots[q]] === 'V') s += Math.abs(ws.slopes[c.offset + j] * x.form.weights[q]); });
    return s;
  });
  const net = (j, cut) => { let w = 0; for (const e of info.ends[j]) w -= e.nu * info.weight(e.row, e.node, cut); return w; };
  let best = -1, bestScale = Infinity;
  for (const cut of info.cuts) {
    let scale = 0;
    for (let j = 0; j < L.channels.length; j++) { const w = net(j, cut); if (w !== 0) scale += Math.abs(w) * g[j]; }
    if (scale < bestScale) { bestScale = scale; best = cut; }
  }
  const nodeOfRow = (r) => (r === info.ts ? -1 : info.nodeOf(r));
  const weights = new Map();
  for (let r = 0; r < n; r++) { const w = info.weight(r, nodeOfRow(r), best, false); if (w !== 0) weights.set(r, w); }
  const channels = [];
  L.channels.forEach((c, j) => { const w = net(j, best); if (w !== 0) channels.push([c, w]); });
  return { at: best, weights, channels, residualWeight: (r) => info.weight(r, nodeOfRow(r), best, true) };
}

// a workspace whose slopes are drawn at random over decades (a deterministic draw), so that the cut
// with the least conductance moves from one draw to the next
function randomSlopes(model, seed) {
  const ws = workspace(model);
  let x = seed >>> 0;
  const next = () => { x = (Math.imul(x, 1664525) + 1013904223) >>> 0; return x / 4294967296; };
  for (let k = 0; k < ws.slopes.length; k++) ws.slopes[k] = Math.exp(40 * (next() - 0.5));
  return ws;
}

test('each candidate cut reads the channels a sweep of every channel at that cut reads, entry for entry, and so chooses the same cut', () => {
  const cases = [['diode, held on the left', heldDiode()], ['diode mirrored, held on the right', heldDiode({ mirrored: true, held: 'right' })],
    ['diode, held on the right (n side)', heldDiode({ held: 'right' })], ['bulk pool, held on the right', pool()]];
  for (const [name, model] of cases) {
    const terminals = terminalCuts(model);
    assert.equal(terminals.length, 1, `${name}: one terminal takes a cut`);
    const n = model.layout.n, ats = new Set();
    for (let seed = 1; seed <= 12; seed++) {
      const ws = randomSlopes(model, seed);
      const [got] = chooseCuts(model, terminals, ws, n), want = sweep(model, terminals[0], ws);
      ats.add(got.at);
      assert.equal(got.at, want.at, `${name}, draw ${seed}: the cut`);
      assert.equal(got.channels.length, want.channels.length, `${name}, draw ${seed}: the cut's channels`);
      got.channels.forEach(([c, w], i) => { assert.equal(c, want.channels[i][0]); assert.ok(Object.is(w, want.channels[i][1]), `${name}: a channel's net weight`); });
      assert.deepEqual([...got.weights], [...want.weights], `${name}, draw ${seed}: the rows' weights`);
      for (let r = 0; r < n; r++) assert.ok(Object.is(got.residualWeight(r), want.residualWeight(r)), `${name}: row ${r}'s weight in the residual`);
    }
    assert.ok(ats.size >= 3, `${name}: the draws chose ${ats.size} distinct cuts (the check has to see the choice move)`);
  }
  // and at a state: the forward-biased diode's, its cut at the junction (x = 2 µm)
  const model = heldDiode({ cells: 400 }), terminals = terminalCuts(model), r = solve(model, null, {});
  assert.ok(r.ok, r.reason);
  const ws = workspace(model);
  evaluate(model, r.state.u, r.state.uLo, r.state.driveSample, ws);
  const [got] = chooseCuts(model, terminals, ws, model.layout.n), want = sweep(model, terminals[0], ws);
  assert.equal(got.at, want.at);
  const junction = model.x.findIndex((x) => Math.abs(x - 2e-6) < 1e-12);
  assert.ok(junction > 0 && Math.abs(got.at - junction) <= 2, `the cut at the junction (node ${junction}), between nodes ${got.at} and ${got.at + 1}`);
});

test('choosing a cut reads each row\'s weight a number of times linear in the device, and a second choice at the same cut none', () => {
  const model = heldDiode({ cells: 400 }), L = model.layout;
  const [info] = terminalCuts(model);
  let reads = 0;
  const weight = info.weight;
  info.weight = (...args) => { reads++; return weight(...args); };
  const ends = L.channels.reduce((s, c) => s + c.ends.length, 0);
  // (the sweep's count, for scale: every end at every cut, ~1,600 × 400)
  const sweepReads = info.cuts.length * ends;
  const ws = randomSlopes(model, 7);
  chooseCuts(model, [info], ws, L.n);
  const first = reads;
  // a channel of e ends is read once per stretch of cuts between its ends' nodes, e + 1 at most
  const linear = L.channels.reduce((s, c) => s + c.ends.length * (c.ends.length + 1), 0) + 2 * L.n;
  assert.ok(first <= linear, `the first choice read ${first} weights, against ${linear} (the sweep read ${sweepReads})`);
  reads = 0;
  chooseCuts(model, [info], ws, L.n);
  assert.equal(reads, 0, 'the second choice, at the same cut, reads none');
  // at another state (other slopes), any cut: at most one more cut's rows
  reads = 0;
  for (let seed = 20; seed < 30; seed++) chooseCuts(model, [info], randomSlopes(model, seed), L.n);
  assert.ok(reads <= 10 * 2 * L.n, `ten more choices read ${reads}`);
});
