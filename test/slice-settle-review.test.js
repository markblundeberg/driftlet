// What the settled schema's cold review found (~/.cache/driftlet-claude/2.0/settle/review/, its
// report quoted in ../report.md), each case on the reviewer's own device: wrong records that got
// past compile and every probe, and states Newton returned ok that weren't steady. Each test is
// shown failing on the reviewed code (cf31843).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, CompileError } from '../src/compile.js';
import { solve, newton } from '../src/steady.js';
import { coldStart } from '../src/start.js';
import { advance } from '../src/advance.js';
import { solution } from '../src/readout.js';
import * as P from '../src/probe.js';
import * as dual from '../src/dual.js';
import { FARADAY as F, GAS_CONSTANT as R } from '../src/constants.js';
import * as fx from './slice-fixtures.js';

const RT = R * fx.T298;
const refused = (fn, pattern) => assert.throws(fn, (e) => e instanceof CompileError && pattern.test(e.message), String(pattern));
const mapStores = (change) => (records) => records.map((rec) => ({ ...rec, stores: rec.stores.map((st) => change(st) ?? st) }));
const mapHolds = (change) => (records) => records.map((rec) => ({ ...rec, holds: rec.holds.map((h) => change(h) ?? h) }));

test('review W9: a slot is one channel\'s rate: a second channel through it (a sealed species carried uphill) doesn\'t compile, in either order', () => {
  const def = { T: fx.T298, species: [{ name: 'X', z: 0 }, { name: 'Y', z: 0 }],
    materials: { film: { epsr: 10, species: { X: { D: 1e-9, mu0: 0, cRef: 1000 }, Y: { D: 1e-11, mu0: 0, cRef: 1000 } } } },
    regions: [{ material: 'film', length: 1e-7, c0: { X: 1, Y: 1 } }],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0, species: { X: { type: 'equilibrium', mu: -6.9 * RT } } }, right: { V: 0, phi: 'pinned', zeroCharge: 0, species: { X: { type: 'equilibrium', mu: -11.9 * RT } } } } };
  const eta = (g, i) => `eta@${g}:${i}`, nu = (i) => [[eta(3, i), -1], [eta(4, i), 1]];
  const link = (order) => (r) => [...r, { id: 'link', stores: [], holds: [], unknowns: [{ key: 'link:N', block: 'n3', kind: 'flux', gauge: 0 }],
    channels: order.map((i) => ({ id: i ? 'Y' : 'X', carries: 'species', secondLaw: 'tie', nu: nu(i), slot: 'link:N' })),
    ties: [{ slot: 'link:N', inputs: [{ terms: [[eta(4, 0), 1], [eta(3, 0), -1]] }] }] }];
  refused(() => compile(def, { records: link([1, 0]) }), /already link › Y's rate: a slot is one channel's/);
  refused(() => compile(def, { records: link([0, 1]) }), /already link › X's rate: a slot is one channel's/);
  // and riding on a rate slot (X's own SG flux given a slot of its own row)
  const ride = (r) => r.map((rec) => (rec.id !== 'segments:0' ? rec : { ...rec, unknowns: [...rec.unknowns, { key: 'sym:N', block: 'n3', kind: 'rate', gauge: 0 }],
    channels: [...rec.channels.map((c) => (c.id === 'sg@3:0' ? { ...c, slot: 'sym:N' } : c)), { id: 'Y-rides', carries: 'species', secondLaw: 'tie', nu: nu(1), slot: 'sym:N' }] }));
  refused(() => compile(def, { records: ride }), /a slot is one channel's/);
});

test('review W10, W11, W11b: a store\'s Gauss row and a hold\'s or a plate\'s terminal are what their inputs read', () => {
  // W10: Cl⁻'s stores near the salt cell's left plate naming no Gauss row (its charge in no box)
  refused(() => compile(fx.salt(), { records: mapStores((st) => (/^amount@[0-3]:1$/.test(st.id) ? (({ gauss, ...rest }) => rest)(st) : undefined)) }), /books it in a Gauss row \(gauss\): none named/);
  // … or one box over, or reading φ̂ with a weight that isn't −z
  refused(() => compile(fx.diode(), { records: mapStores((st) => (st.id === 'amount@1:1' ? { ...st, gauss: 'phi@0' } : undefined)) }), /not its own box's φ̂/);
  refused(() => compile(fx.diode(), { records: mapStores((st) => (st.id === 'amount@1:1' ? { ...st, inputs: [{ ...st.inputs[0], terms: [['eta@1:1', 1], ['phi@1', -2]] }] } : undefined)) }), /not −z/);
  // W11: the resistor's left hold on e⁻ naming the right terminal (its current read at the other)
  refused(() => compile(fx.resistor(), { records: mapHolds((h) => (h.key === 'eta@0:0' ? { ...h, terminal: 'right' } : undefined)) }), /its level reads left's voltage, but it names terminal right/);
  // W11b: the salt's left plate naming no terminal (its displacement current lost)
  refused(() => compile(fx.salt(), { records: mapStores((st) => (st.id === 'plate@left' ? (({ terminal, ...rest }) => rest)(st) : undefined)) }), /reads left's voltage, but it names no terminal/);
});

test('review W17, W15: Onsager reciprocity in a coupled group; a store whose amount falls as its level rises', () => {
  const onsager = { name: 'onsager', arity: 2, scratch: 1, affinity: { input: 0, sign: 1 },
    value(p, x, s) { s[0] = p[0]; s[1] = p[1]; return p[0] * x[0] + p[1] * x[1]; },
    dual(p, X, out, [a]) { dual.scale(out, X[0], p[0]); dual.scale(a, X[1], p[1]); return dual.add(out, out, a); } };
  const def = { T: fx.T298, species: [{ name: 'X', z: 0 }, { name: 'Y', z: 0 }],
    materials: { film: { epsr: 10, species: { X: { D: 1e-9, mu0: 0, cRef: 1000 }, Y: { D: 1e-9, mu0: 0, cRef: 1000 } } } },
    regions: [{ material: 'film', length: 1e-7, c0: { X: 1, Y: 1 } }],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } } };
  const pair = (L12, L21) => (r) => [...r, { id: 'drag', unknowns: [], stores: [], holds: [], ties: [], channels: [0, 1].map((i) => ({
    id: `drag${i}`, carries: 'species', secondLaw: 'dissipative', group: 'drag', law: onsager, params: [1e-3, i ? L21 : L12], nu: [[`eta@3:${i}`, -1], [`eta@4:${i}`, 1]],
    inputs: [i, 1 - i].map((j) => ({ terms: [[`eta@3:${j}`, 1], [`eta@4:${j}`, -1]] })) })) }];
  assert.deepEqual(P.coupled(compile(def, { records: pair(5e-4, 5e-4) })), []);
  // [[1, 0.9], [0.1, 1]]·1e-3: its symmetric part is definite, and it isn't reciprocal
  assert.ok(P.coupled(compile(def, { records: pair(9e-4, 1e-4) })).some((v) => /Onsager/.test(v.check)));
  // W15: the isomers with B immobile, B's stores reading −ζ (gauge-invariant, its refs true)
  const base = fx.isomers();
  base.materials.film.species.B.D = 0;
  assert.deepEqual(P.storage(compile(base)), []);
  const flip = mapStores((st) => (/^amount@\d+:1$/.test(st.id) ? { ...st, inputs: [{ terms: st.inputs[0].terms.map(([k, w]) => [k, -w]), constant: -st.inputs[0].constant, drive: [], refs: st.inputs[0].refs.map(([i, w]) => [i, -w]) }] } : undefined));
  assert.ok(P.storage(compile(base, { records: flip, checkGauge: true })).some((v) => /rises with its level/.test(v.check)));
  // and the two models are two (the key hashes the records)
  assert.notEqual(compile(base).key, compile(base, { records: flip }).key);
});

test('review W16 and the patch test\'s reach: a lamp (work named, a law of no inputs) compiles; a passive hop isn\'t held to drift–diffusion', () => {
  const gen = { name: 'generation', arity: 0, scratch: 0, value: (p) => p[0], dual: (p, X, out) => { out.fill(0); out[0] = p[0]; return out; } };
  const lamp = (r) => [...r, { id: 'light', unknowns: [], stores: [], holds: [], ties: [], channels: [{ id: 'G', carries: 'species', secondLaw: 'driven', nu: [['eta@5:0', 1]], law: gen, params: [1e-9], inputs: [], work: { by: 'light', name: 'lamp' } }] }];
  const m = compile(fx.isomers(), { records: lamp });
  assert.deepEqual(P.exempt(m).map((x) => x.channel), ['G']);
  // a passive hop, r = k·2·sinh(A/2), across one segment: admissible, and not SG's claim
  const hop = (r) => r.map((rec) => ({ ...rec, channels: rec.channels.map((c) => (c.id === 'sg@5:0' ? { ...c, law: fx.antiport, params: [1e-3], inputs: [{ terms: [['eta@5:0', 1], ['eta@6:0', -1]] }] } : c)) }));
  const h = compile(fx.isomers(), { records: hop });
  assert.deepEqual(P.secondLaw(h), []);
  const p = P.patch(h);
  assert.equal(p.length, 0);
  assert.ok(!p.conductances.has('sg@5:0') && p.conductances.has('sg@4:0'), 'the hop is not asked; SG beside it is');
});

// The dead end (the review's N8): X⁺ over a fixed charge, lead | barrier | well; the left contact
// holds X⁺, the right one blocks it, so X⁺'s level in the well must be the left contact's.
const deadEnd = (B) => {
  const mat = (m) => ({ epsr: 78, species: { 'X+': { D: 1e-9, mu0: m, cRef: 1000 } } });
  const reg = (material) => ({ material, length: 1e-7, fixedCharge: -1 * F, c0: { 'X+': 1 } });
  return { T: fx.T298, species: [{ name: 'X+', z: 1 }], materials: { lead: mat(0), barrier: mat(B * RT) },
    regions: [reg('lead'), reg('barrier'), reg('lead')], interfaces: Array(2).fill({ dipole: 0 }),
    contacts: { left: { V: 0, terminal: 'X+', phi: 'bulk', species: { 'X+': 'equilibrium' } }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } } };
};

test('review N8: a dead end behind a barrier, stepped in voltage: the far end is a cut, so a stepped state that didn\'t move is refused or right, never ok and 0.1 V off', () => {
  for (const B of [50, 60]) {
    const m = compile(deadEnd(B)), g = m.spec.grid, mid = (g.regionStart[2] + g.regionEnd[2]) >> 1;
    const r0 = solve(m, null, { V: { left: 0, right: 0 } });
    assert.ok(r0.ok, r0.reason);
    // (before: ok, with the well's X⁺ at 0.000000 V and every identity silent)
    const r1 = solve(m, r0.state, { V: { left: 0.1, right: 0 } });
    if (r1.ok) assert.ok(Math.abs(solution(m, r1.state).mu['X+'][mid] / F - 0.1) < 1e-6, `B ${B}: the well at ${solution(m, r1.state).mu['X+'][mid] / F} V`);
    else assert.match(r1.reason, /isn't one flux/);
  }
  // the neutral twin, handed a new held level: refused by name (before: ok and 2.00 RT off)
  const neutral = (mu) => ({ T: fx.T298, species: [{ name: 'A', z: 0 }], materials: { lead: { epsr: 10, species: { A: { D: 1e-9, mu0: 0, cRef: 1000 } } }, barrier: { epsr: 10, species: { A: { D: 1e-9, mu0: 60 * RT, cRef: 1000 } } } },
    regions: ['lead', 'barrier', 'lead'].map((material) => ({ material, length: 1e-7, c0: { A: 1 } })), interfaces: Array(2).fill({ dipole: 0 }),
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: mu * RT } } }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } } });
  const a = compile(neutral(-7)), b = compile(neutral(-5)), r = solve(a, null, {});
  assert.ok(r.ok, r.reason);
  const moved = newton(b, { ...r.state, modelKey: b.key }, {});
  assert.equal(moved.ok, false, 'a stretch handed a new held level and left where it was');
  assert.match(moved.reason, /isn't one flux/);
  // and solve, refused warm, starts cold and lands where it must: the well at the contact's level
  const fresh = solve(b, { ...r.state, modelKey: b.key }, {}), g = b.spec.grid, mid = (g.regionStart[2] + g.regionEnd[2]) >> 1;
  assert.ok(fresh.ok, fresh.reason);
  assert.ok(Math.abs(solution(b, fresh.state).mu.A[mid] / RT + 5) < 1e-9);
});

test('a refused Newton direction is retried on island rows: the dead end solves cold at every barrier, with either kind of tie', () => {
  // The well is an island, held to the lead by an e⁻ᴮ leak. Before, Newton had island rows only in
  // the ramp's retry (an equilibrium has no ramp), and the cold start's factor was refused
  // ("singular Schur complement") at scattered barriers: B = 40, 65, 80 with multipliers, 40, 60,
  // 65, 90 with shared ties.
  let retried = 0;
  for (const ties of ['multipliers', 'shared']) {
    for (let B = 30; B <= 90; B += 5) {
      const m = compile(deadEnd(B), { ties }), g = m.spec.grid, mid = (g.regionStart[2] + g.regionEnd[2]) >> 1;
      const r = solve(m, null, { V: { left: 0, right: 0 } });
      assert.ok(r.ok, `${ties}, B ${B}: ${r.reason}`);
      assert.ok(Math.abs(solution(m, r.state).mu['X+'][mid] / F) < 1e-9, `${ties}, B ${B}: the well at the contact's level`);
      if (r.diagnostics.islandRows) retried++;
    }
  }
  assert.ok(retried >= 4, `the island rows were reached (${retried} times)`);
});

test('review N1: recover the equal flux through two neutral barriers', () => {
  // the slice review's neutral well between two barriers, at B = 112, η 5 and 3 RT apart: before,
  // ok with −1.430e-48 into the well and −4.446e-47 out (the cuts' tolerance carried ε of the
  // lead's exchange upstream, 5.66e-46)
  const mat = (mu0) => ({ epsr: 10, species: { A: { D: 1e-9, mu0, cRef: 1000 } } });
  const def = { T: fx.T298, species: [{ name: 'A', z: 0 }], materials: { lead: mat(0), barrier: mat(112 * RT) },
    regions: ['lead', 'barrier', 'lead', 'barrier', 'lead'].map((material) => ({ material, length: 1e-7 })), interfaces: Array(4).fill({ dipole: 0 }),
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: -5 * RT } } }, right: { V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: 3 * RT } } } } };
  const model = compile(def), r = solve(model, null, {});
  assert.ok(r.ok, r.reason);
  const s = solution(model, r.state), want = fx.seriesLevels(model, s, 'A');
  assert.ok(s.mu.A.every((v, k) => Math.abs(v / RT - want[k]) < 1e-8));
});

test('review N7: an answered slow reaction balances at its original rate', () => {
  // neutral A held at both contacts 2 RT apart; B and C sealed; A ⇌ B at k₁ = 1e-18, B ⇌ C at k₂.
  // Before, with k₂ = 1: ok with B at −5.000 RT (the cold start's guess) for −5.566, every node
  // consuming B: Σ r(A ⇌ B) −2.913e-25 of a gross 2.913e-25
  const def = (k1, k2) => ({ T: fx.T298, species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }, { name: 'C', z: 0 }],
    materials: { film: { epsr: 10, species: { A: { D: 1e-9, mu0: 0, cRef: 1000 }, B: { D: 1e-9, mu0: 0, cRef: 1000 }, C: { D: 1e-9, mu0: 0, cRef: 1000 } } } },
    regions: [{ material: 'film', length: 1e-7, c0: { A: 1, B: 0.5, C: 0.5 } }],
    bulkReactions: [{ equation: 'A = B', kf: { film: k1 } }, ...(k2 > 0 ? [{ equation: 'B = C', kf: { film: k2 } }] : [])],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: -5 * RT } } }, right: { V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: -7 * RT } } } } });
  const want = Math.log((Math.exp(-5) + Math.exp(-7)) / 2);
  // (k₂ = 1: one Newton run from the cold start is refused, and solve goes on from there, B and C's balance on a row of its own)
  for (const k2 of [0, 1, 1e3]) {
    const model = compile(def(1e-18, k2)), r = solve(model, null, {});
    assert.ok(r.ok, `k₂ ${k2}: ${r.reason}`);
    assert.equal(!!r.diagnostics.mended, k2 === 1);
    if (k2 === 1) { const alone = newton(model, coldStart(model, [0, 0]), {}); assert.equal(alone.ok, false); assert.match(alone.reason, /doesn't (balance|come to rest)/); }
    const s = solution(model, r.state);
    assert.ok(s.mu.B.every(v => Math.abs(v / RT - want) < 1e-8), `k₂ ${k2}: B at its mean activity`);
    if (k2) assert.ok(s.mu.C.every(v => Math.abs(v / RT - want) < 1e-8), `k₂ ${k2}: C at its mean activity`);
    else assert.ok(s.mu.C.every(v => Math.abs(v / RT - Math.log(0.5 / 1000)) < 1e-8), 'C keeps its initial amount');
  }
  const model = compile(def(1, 1e3)), r = solve(model, null, {});
  assert.ok(r.ok, r.reason);
  assert.ok(solution(model, r.state).mu.B.every(v => Math.abs(v / RT - want) < 2e-3));
});

test('review: a start the slice can\'t make is a reason, not a throw', () => {
  // a sealed species with no c0
  const def = fx.isomers();
  delete def.regions[0].c0.B;
  const r = solve(compile(def), null, {});
  assert.equal(r.ok, false);
  assert.match(r.reason, /the cold start: .*sealed in/);
});

// A face multiplier's zero-diagonal block went singular under the default exchange budget on one
// mesh of the open-base npn (hmin ×5, hmax ×2): its cold start refused "the Newton system could not
// be solved at iteration 0: singular Schur complement" (the branch review, 2.0/branch-review).
// Newton now retries the factor with the budgets impedance and stability use.
test('the open base cold-starts on a mesh whose first factor needs another exchange budget', async () => {
  const { openBase } = await import('./stability-fixtures.js');
  const def = openBase();
  const regrid = { ...def, regions: def.regions.map((r) => (r.grid ? r : { ...r, grid: { hmin: r.length / 200, hmax: r.length / 10 } })) };
  const model = compile(regrid), s = solve(model, null);
  assert.ok(s.ok, s.reason);
  const L = model.layout, lo = {}, hi = {};
  for (let k = 0; k < L.n; k++) if (L.kind[k] === 'level') {
    const sp = L.species[k], v = s.state.u[k] + s.state.uLo[k];
    lo[sp] = Math.min(lo[sp] ?? Infinity, v); hi[sp] = Math.max(hi[sp] ?? -Infinity, v);
  }
  for (const sp of Object.keys(lo)) assert.ok(hi[sp] - lo[sp] <= 1e-12, `species ${sp}'s level spreads ${hi[sp] - lo[sp]} RT at equilibrium`);
});

test('steady Newton reaches the long-held forward open base past the drive-ramp stall', async () => {
  const { openBase } = await import('./stability-fixtures.js');
  const model = compile(openBase());
  const eq = solve(model, null);
  assert.ok(eq.ok, eq.reason);
  const controls = { V: { left: 0, right: 0.3 } };
  const fixed = solve(model, eq.state, controls);
  assert.ok(fixed.ok, fixed.reason);

  // Charge the same device by time integration, then let the minority-carrier
  // leaks relax the floating base over a long hold at the final voltage.
  const ramp = advance(model, { ...eq.state, time: 0 }, t => ({ V: { left: 0, right: 0.3 * t / 1e3 } }),
    { t1: 1e3, maxStep: 20 });
  assert.ok(ramp.ok, ramp.reason);
  const held = advance(model, ramp.state, controls, { t1: ramp.state.time + 1e9 });
  assert.ok(held.ok, held.reason);
  // With shared ties the last correction alone was 7.6e-9 RT while the
  // returned state was 1.6e-8 RT off. Use the same absolute limit in both modes.
  const tolerance = 1e-8;
  const { u, uLo } = fixed.state;
  for (let k = 0; k < model.layout.n; k++) {
    const kind = model.layout.kind[k];
    if (kind === 'phi' || kind === 'level') {
      const delta = (u[k] - held.state.u[k]) + (uLo[k] - held.state.uLo[k]);
      assert.ok(Math.abs(delta) < tolerance, `${model.layout.keys[k]} differs by ${delta} RT (tolerance ${tolerance})`);
    }
  }
});
