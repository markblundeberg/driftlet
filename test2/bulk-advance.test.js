// A 'bulk' contact (its end node held neutral, its Gauss balance the terminal's charge) whose
// charged species all pass at a rate (B4's links: a conductance, a velocity) is a closed charge
// cluster of one: neutrality and the kept amounts fix its charge twice, and nothing in its rows sets
// its φ̂ but h × its transport (clusters.js). Before B4b every step there was refused: the jump's
// projection singular ("singular Schur complement … ramp the drive", wrong advice), the step's
// neutral row cycling the step between 7.6e-19 s and 1.5e-18 s (continuity converging, the neutral
// row's Newton failing), a run with no change at all refused ("a terminal current overflows"). 1.x
// stepped all three (~/.cache/driftlet-claude/2.0/stage4/b4b-bulk/x/jump1.mjs; with 2.0's silicon its
// currents are 2.0's to 1.2e-6, the velocity's to 6e-11).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { semiconductor, units } from '../src2/kit.js';
import { compile as compileModel } from '../src2/compile.js';
import { translate } from '../src2/api-definition.js';
import { closedClusters } from '../src2/clusters.js';

const T = 300, W = 2e-6, NA = units.perCm3(1e16);
const base = (right) => ({
  T, library: [semiconductor('Si')],
  regions: [{ name: 'base', material: 'Si', length: W, acceptors: NA }],
  contacts: {
    left: { V: 0, terminal: 'h+', phi: 'bulk', species: { 'h+': 'equilibrium', 'e-': { type: 'equilibrium', offset: -0.1 } } },
    right: { V: 0, terminal: 'h+', phi: 'bulk', species: right },
  },
  grid: { hmin: 5e-9, hmax: 50e-9 },
});
const DEVICES = {
  'h+ by a conductance': { 'h+': { type: 'conductance', G: 1e3 }, 'e-': 'blocked' },
  'h+ by a velocity': { 'h+': { type: 'velocity', v: 1e3 }, 'e-': 'blocked' },
  'h+ by a conductance, e- by a velocity': { 'h+': { type: 'conductance', G: 1e3 }, 'e-': { type: 'velocity', v: 1e3, offset: 0 } },
};
const ok = (r, what) => { assert.equal(r.ok, true, `${what}: ${r.reason}`); return r; };
const close = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} against ${b} (${a / b - 1})`);

test('a bulk contact whose species all pass at a rate is a closed cluster of one, its neutrality row the one replaced; held, it is open', () => {
  const clusters = (right) => {
    const L = compileModel(translate(base(right)).def1).layout, n = L.n;
    const found = closedClusters(L, { eligible: () => true, frees: (st) => st.terminal >= 0 || ((st.row < 0 || st.row >= n) && st.inputs.length > 0), counts: (st) => st.of === 'species' && st.charge !== 0 && st.row >= 0 && st.row < n });
    return { L, found };
  };
  for (const right of Object.values(DEVICES)) {
    const { L, found } = clusters(right);
    assert.equal(found.length, 1, JSON.stringify(found));
    assert.equal(L.rowKind[found[0].row], 'neutrality');
    assert.equal(found[0].neutral, true);
    assert.equal(L.keys[found[0].row], `phi@${L.keys.filter((k) => k.startsWith('phi@')).length - 1}`);
  }
  // an equilibrium link holds h+ there: its hold supplies whatever charge neutrality needs
  assert.deepEqual(clusters({ 'h+': 'equilibrium', 'e-': { type: 'velocity', v: 1e3, offset: 0 } }).found, []);
});

test('it steps: a jump, a ramp and no change at all, each landing on the steady state; at a held current and behind R, the same', () => {
  for (const [label, right] of Object.entries(DEVICES)) {
    const dev = compile(base(right));
    const s2 = ok(dev.solve({ V: { right: 0.02 } }), label), s3 = ok(dev.solve({ from: s2, V: { right: 0.03 } }), label);
    const I2 = s2.terminals.right.current, I3 = s3.terminals.right.current;
    // (the base relaxes in ~1e-12 s: at 1 ns each run is the steady state, to its tolerances)
    const still = ok(dev.advance({ from: s2, by: 1e-9 }), `${label}: no change`);
    close(still.terminals.right.current, I2, 1e-9, `${label}: no change`);
    const jump = ok(dev.advance({ from: s2, by: 1e-9, V: { right: 0.03 } }), `${label}: a jump`);
    close(jump.terminals.right.current, I3, 1e-9, `${label}: a jump`);
    const ramp = ok(dev.advance({ from: s2, by: 1e-9, V: { right: { t: [0, 1e-10, 1e-9], values: [0.02, 0.03, 0.03] } } }), `${label}: a ramp`);
    close(ramp.terminals.right.current, I3, 1e-9, `${label}: a ramp`);
    const held = ok(dev.advance({ from: s2, by: 1e-9, I: { right: I3 } }), `${label}: held at a current`);
    close(held.terminals.right.V, 0.03, 1e-8, `${label}: held at its current, the voltage`);
    const R = 1e-4, behind = ok(dev.advance({ from: s2, by: 1e-9, V: { right: 0.03 + R * I3 }, R: { right: R } }), `${label}: behind R`);
    close(behind.terminals.right.V, 0.03, 1e-8, `${label}: behind R, the voltage`);
    close(behind.terminals.right.current, I3, 1e-8, `${label}: behind R, the current`);
  }
});

test('a bulk contact holding only its minority (e-) while its majority passes at a rate', { todo: 'B4b: the held minority opens the cluster, yet fixes the box\'s φ̂ only through n = p − N_A, a cancellation at 1e-15 of p, so for steps below the box\'s charging time (~5e-15 s) the step is singular to round-off ("a terminal current overflows"); 1.x steps it' }, () => {
  const dev = compile(base({ 'h+': { type: 'conductance', G: 1e3 }, 'e-': { type: 'equilibrium', offset: 0 } }));
  const s = ok(dev.solve({ V: { right: 0.02 } }), 'steady');
  ok(dev.advance({ from: s, by: 1e-9 }), 'no change');
});
