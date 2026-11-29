// What the settled schema's cold review found (~/.cache/driftlet-claude/2.0/settle/review/, its
// report quoted in ../report.md), each case on the reviewer's own device: wrong records that got
// past compile and every probe, and states Newton returned ok that weren't steady. Each test is
// shown failing on the reviewed code (cf31843).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, CompileError } from '../src2/compile.js';
import * as P from '../src2/probe.js';
import * as dual from '../src2/dual.js';
import { FARADAY as F, GAS_CONSTANT as R } from '../src2/constants.js';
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
    channels: order.map((i) => ({ id: i ? 'Y' : 'X', carries: 'species', nu: nu(i), slot: 'link:N' })),
    ties: [{ slot: 'link:N', inputs: [{ terms: [[eta(4, 0), 1], [eta(3, 0), -1]] }] }] }];
  refused(() => compile(def, { records: link([1, 0]) }), /already link › Y's rate: a slot is one channel's/);
  refused(() => compile(def, { records: link([0, 1]) }), /already link › X's rate: a slot is one channel's/);
  // and riding on a rate slot (X's own SG flux given a slot of its own row)
  const ride = (r) => r.map((rec) => (rec.id !== 'segments:0' ? rec : { ...rec, unknowns: [...rec.unknowns, { key: 'sym:N', block: 'n3', kind: 'rate', gauge: 0 }],
    channels: [...rec.channels.map((c) => (c.id === 'sg@3:0' ? { ...c, slot: 'sym:N' } : c)), { id: 'Y-rides', carries: 'species', nu: nu(1), slot: 'sym:N' }] }));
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
    id: `drag${i}`, carries: 'species', group: 'drag', law: onsager, params: [1e-3, i ? L21 : L12], nu: [[`eta@3:${i}`, -1], [`eta@4:${i}`, 1]],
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
  const lamp = (r) => [...r, { id: 'light', unknowns: [], stores: [], holds: [], ties: [], channels: [{ id: 'G', carries: 'species', nu: [['eta@5:0', 1]], law: gen, params: [1e-9], inputs: [], work: { by: 'light', name: 'lamp' } }] }];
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
