// A 'bulk' contact (its end node held neutral, its Gauss balance the terminal's charge) whose
// charged species all pass at a rate (B4's links: a conductance, a velocity) is a closed charge
// cluster of one: neutrality and the kept amounts fix its charge twice, and nothing in its rows sets
// its φ̂ but h × its transport (clusters.js). Before B4b every step there was refused: the jump's
// projection singular ("singular Schur complement … ramp the drive", wrong advice), the step's
// neutral row cycling the step between 7.6e-19 s and 1.5e-18 s (continuity converging, the neutral
// row's Newton failing), a run with no change at all refused ("a terminal current overflows"). 1.x
// stepped all three (~/.cache/driftlet-claude/2.0/stage4/b4b-bulk/x/jump1.mjs; with 2.0's silicon its
// currents are 2.0's to 1.2e-6, the velocity's to 6e-11).
// Since the equilibrium claim's piece such a contact is refused beside ε > 0 (definition.js: with no
// charged species held there, φ at the end floats and the contact does work it doesn't book), so
// silicon's own base takes 'uncharged' (the base continuing past the contact, zero field there),
// and the cluster of one is a strictly neutral (ε = 0) base's end box, where it remains.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { semiconductor, units } from '../src2/kit.js';
import { compile as compileModel } from '../src2/compile.js';
import { translate } from '../src2/api-definition.js';
import { closedClusters } from '../src2/clusters.js';

const T = 300, W = 2e-6, NA = units.perCm3(1e16), si = semiconductor('Si');
// the base: silicon (ε 11.7), its right contact 'uncharged'; or strictly neutral (ε = 0), 'bulk'
const base = (right, { neutral = false } = {}) => ({
  T, species: si.species, materials: { Si: { ...si.materials.Si, ...(neutral && { epsr: 0 }) } },
  regions: [{ name: 'base', material: 'Si', length: W, acceptors: NA }],
  contacts: {
    left: { V: 0, terminal: 'h+', phi: 'bulk', species: { 'h+': 'equilibrium', 'e-': { type: 'equilibrium', offset: -0.1 } } },
    right: { V: 0, terminal: 'h+', phi: neutral ? 'bulk' : 'uncharged', species: right },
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

test('a bulk contact whose species all pass at a rate: refused beside ε > 0; beside ε = 0 its end box\'s neutrality row closes a cluster with the rest; held, that cluster is gone', () => {
  for (const right of Object.values(DEVICES)) {
    assert.throws(() => compile({ ...base(right), contacts: { ...base(right).contacts, right: { ...base(right).contacts.right, phi: 'bulk' } } }), (e) => e.name === 'DefinitionError' && /^contacts\.right\.phi: 'bulk' holds the end of 'base' \(ε > 0\) neutral in place of its Gauss law/.test(e.message));
  }
  const clusters = (right) => {
    const L = compileModel(translate(base(right, { neutral: true })).def1).layout, n = L.n;
    const found = closedClusters(L, { eligible: () => true, frees: (st) => st.terminal >= 0 || ((st.row < 0 || st.row >= n) && st.inputs.length > 0), counts: (st) => st.of === 'species' && st.charge !== 0 && st.row >= 0 && st.row < n });
    return { L, found };
  };
  // (at ε = 0 every node is a closed cluster of its own; the end box's, its neutrality row a neutral
  // hold's, is the one marked neutral, its row the last φ)
  const last = (L) => `phi@${L.keys.filter((k) => k.startsWith('phi@')).length - 1}`;
  for (const right of Object.values(DEVICES)) {
    const { L, found } = clusters(right), end = found.filter((c) => c.neutral);
    assert.equal(end.length, 1, JSON.stringify(end));
    assert.ok(end[0].charge.some((r) => L.rowKind[r] === 'neutrality' && L.keys[r] === last(L)), JSON.stringify(end));
  }
  // an equilibrium link holds h+ there: its hold supplies whatever charge neutrality needs
  assert.deepEqual(clusters({ 'h+': 'equilibrium', 'e-': { type: 'velocity', v: 1e3, offset: 0 } }).found.filter((c) => c.neutral), []);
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
    // (a held current's jump through the velocity alone, or a source's behind R, is one Newton solve on
    // an exponential law: it stalls, by name with the remedy, and the ramp it names lands; with 'bulk'
    // it stepped, before the contact was refused)
    const jumped = dev.advance({ from: s2, by: 1e-9, I: { right: I3 } });
    if (label === 'h+ by a velocity') assert.match(jumped.reason ?? '', /^the voltage jump at t=0: Newton stalled at the voltage of contact 'right' \(a jump is projected in one solve: ramp the drive/);
    const held = label === 'h+ by a velocity' ? ok(dev.advance({ from: s2, by: 1e-9, I: { right: { t: [0, 1e-10, 1e-9], values: [I2, I3, I3] } } }), `${label}: a ramp to a held current`) : ok(jumped, `${label}: held at a current`);
    close(held.terminals.right.V, 0.03, 1e-8, `${label}: held at its current, the voltage`);
    const R = 1e-4, src = label === 'h+ by a velocity' ? { t: [0, 1e-10, 1e-9], values: [0.02 + R * I2, 0.03 + R * I3, 0.03 + R * I3] } : 0.03 + R * I3;
    const behind = ok(dev.advance({ from: s2, by: 1e-9, V: { right: src }, R: { right: R } }), `${label}: behind R`);
    close(behind.terminals.right.V, 0.03, 1e-8, `${label}: behind R, the voltage`);
    close(behind.terminals.right.current, I3, 1e-8, `${label}: behind R, the current`);
  }
});

// (B4b's todo was this contact as 'bulk': the held minority fixed the box's φ̂ only through n = p − N_A,
// a cancellation at 1e-15 of p, and steps below the box's charging time were singular to round-off. Beside
// ε > 0 it's refused now, the majority loose there; 'uncharged' steps it)
test('a contact holding only its minority (e-) while its majority passes at a rate: \'bulk\' refused beside ε > 0, \'uncharged\' steps', () => {
  const right = { 'h+': { type: 'conductance', G: 1e3 }, 'e-': { type: 'equilibrium', offset: 0 } };
  assert.throws(() => compile({ ...base(right), contacts: { ...base(right).contacts, right: { ...base(right).contacts.right, phi: 'bulk' } } }), (e) => /but 'h\+' is passed by a conductance link/.test(e.message));
  const dev = compile(base(right));
  const s = ok(dev.solve({ V: { right: 0.02 } }), 'steady');
  close(ok(dev.advance({ from: s, by: 1e-9 }), 'no change').terminals.right.current, s.terminals.right.current, 1e-9, 'no change');
});

// Finding 3 of the equilibrium claim's piece, rechecked on a pinned plate at the neutral end's alignment
// (zeroCharge 'neutral': each rate-linked carrier counted at its link's level): a held current's jump
// through the velocity steps, where at an 'uncharged' end it stalls (above). At t0⁺ a jump's
// displacement passes the plate, as it passed 'bulk''s contact, so the projection needn't push the
// held current through the exponential link in one Newton solve; with no displacement through an
// 'uncharged' contact it must. The plate holds the field's charge: the end depletes under the current
// (p 0.61 N_A there at 0.03 V, 12 mV over its last 100 nm) and the current is 619 kA/m², not
// 'uncharged''s 735 or 'bulk''s 731 (the same 6.19e5 on meshes 4× and 16× finer, to 4e-5). With e⁻
// blocked and no recombination at the end the plate is refused: their amount there is the device's.
test('a held current\'s jump through a velocity at a neutral-aligned plate: it steps, where at an \'uncharged\' end it stalls', () => {
  const both = { 'h+': { type: 'velocity', v: 1e3 }, 'e-': { type: 'velocity', v: 1e3, offset: 0 } };
  const plate = (right) => ({ ...base(right), contacts: { ...base(right).contacts, right: { ...base(right).contacts.right, phi: { type: 'pinned', zeroCharge: 'neutral' } } } });
  assert.throws(() => compile(plate(DEVICES['h+ by a velocity'])), (e) => e.name === 'DefinitionError' && /'e-' moves and is blocked here/.test(e.message));
  const dev = compile(plate(both)), s2 = ok(dev.solve({ V: { right: 0.02 } }), 'steady'), s3 = ok(dev.solve({ from: s2, V: { right: 0.03 } }), 'steady');
  close(s3.terminals.right.current, 6.1894e5, 1e-4, 'the current at 0.03 V');
  const I3 = s3.terminals.right.current;
  close(ok(dev.advance({ from: s2, by: 1e-7, I: { right: I3 } }), 'held at a current').terminals.right.V, 0.03, 1e-12, 'held at its current, the voltage');
  const R = 1e-4, behind = ok(dev.advance({ from: s2, by: 1e-7, V: { right: 0.03 + R * I3 }, R: { right: R } }), 'behind R');
  close(behind.terminals.right.V, 0.03, 1e-10, 'behind R, the voltage');
  // ('uncharged' on the same carriers: the stall, by name)
  const u = compile(base(both)), u2 = ok(u.solve({ V: { right: 0.02 } }), "'uncharged'"), u3 = ok(u.solve({ from: u2, V: { right: 0.03 } }), "'uncharged'");
  assert.match(u.advance({ from: u2, by: 1e-7, I: { right: u3.terminals.right.current } }).reason ?? '', /^the voltage jump at t=0: Newton stalled at the voltage of contact 'right'/);
});

