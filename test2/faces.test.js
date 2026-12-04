// The face contract's skeleton (2.0/stage2/a0-face-design.md): interfaces named by their regions,
// a face's planes and gaps, its unknowns as a typed list, and each channel's second-law kind.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as fx from './slice-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const plain = (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v);
const same = (a, b) => JSON.stringify(a.records, plain) === JSON.stringify(b.records, plain);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);

// a p|n heterojunction: the n side's material is silicon with its levels moved, so the face needs
// an alignment, a dipole of 0.05 V (φ_R − φ_L, read left to right)
function hetero({ mirrored = false, keyed = true, dipole = 0.05 } = {}) {
  const d = fx.diode({ Va: 0.2, mirrored });
  const si = d.materials.Si, moved = { ...si, species: Object.fromEntries(Object.entries(si.species).map(([k, v]) => [k, { ...v, mu0: v.mu0 + (k === 'e-' ? -3000 : 3000) }])) };
  d.materials = { Si: si, Si2: moved };
  d.regions = d.regions.map((r) => (r.name === 'n' ? { ...r, material: 'Si2' } : r));
  const key = mirrored ? 'n|p' : 'p|n', value = mirrored ? -dipole : dipole;
  d.interfaces = keyed ? { [key]: { dipole: value } } : [{ dipole: value }];
  return d;
}

test('named interfaces: an object keyed by the regions\' names is the array by position', () => {
  const a = compile(hetero({ keyed: false })), b = compile(hetero());
  assert.ok(same(a, b), 'the same records');
  assert.deepEqual(b.spec.faces.map((f) => [f.name, f.dipole]), [['p|n', 0.05]]);
  // spaces around the bar are the same name
  assert.ok(same(compile({ ...hetero(), interfaces: { ' p | n ': { dipole: 0.05 } } }), a));
});

test('named interfaces: the mirror twin under the reversed key is the same device', () => {
  const a = compile(hetero()), b = compile(hetero({ mirrored: true }));
  assert.deepEqual(b.spec.faces.map((f) => [f.name, f.dipole]), [['n|p', -0.05]]);
  const sa = solve(a, null), sb = solve(b, null);
  assert.ok(sa.ok && sb.ok, sa.reason ?? sb.reason);
  const pa = solution(a, sa.state), pb = solution(b, sb.state);
  near(pb.terminals.right.current, pa.terminals.left.current, 1e-9, 'the current, in at the p contact');
  const n = pa.phi.length;
  // φ read from the p contact: the same profile (each relative to its own p contact's φ)
  for (let g = 0; g < n; g++) near(pb.phi[n - 1 - g] - pb.phi[n - 1], pa.phi[g] - pa.phi[0], 1e-8, `φ at node ${g}`);
});

test('named interfaces: a key naming no face, in the wrong order, twice, or ambiguously is refused, saying which', () => {
  const d = hetero();
  refuses({ ...d, interfaces: { 'p|x': { dipole: 0.05 } } }, /interfaces\["p\|x"\]: names no face \(the faces are 'p\|n'\)/);
  refuses({ ...d, interfaces: { 'n|p': { dipole: 0.05 } } }, /interfaces\["n\|p"\]: names the face 'p\|n' in the wrong order/);
  refuses({ ...d, interfaces: { 'p|n': { dipole: 0.05 }, 'p | n': { dipole: 0.05 } } }, /interfaces\["p \| n"\]: names face 0 \('p\|n'\), which interfaces\["p\|n"\] already names/);
  refuses({ ...d, interfaces: { pn: { dipole: 0.05 } } }, /interfaces\["pn"\]: a face is named 'A\|B'/);
  refuses({ ...d, regions: d.regions.map((r, k) => (k === 1 ? { ...r, name: undefined } : r)) }, /keyed by region names \('A\|B'\), but regions\[1\] has no name/);
  // one name on two faces: lead | barrier | lead | barrier | lead has 'lead|barrier' at faces 0 and 2
  const w = fx.chargedWell(12), named = (names) => ({ ...w, regions: w.regions.map((r, k) => ({ ...r, name: names[k] })) });
  refuses({ ...named(['lead', 'barrier', 'lead', 'barrier', 'lead']), interfaces: { 'lead|barrier': { dipole: 0 } } }, /interfaces\["lead\|barrier"\]: names 2 faces \(0, 2\)/);
  const distinct = compile({ ...named(['lead', 'barrier', 'well', 'barrier2', 'lead2']), interfaces: { 'lead|barrier': { dipole: 0 }, 'barrier|well': { dipole: 0 }, 'well|barrier2': { dipole: 0 }, 'barrier2|lead2': { dipole: 0 } } });
  assert.deepEqual(distinct.spec.faces.map((f) => f.name), ['lead|barrier', 'barrier|well', 'well|barrier2', 'barrier2|lead2'], 'distinct names key their faces');
  // a face no key names is {}, and its messages name it by its key
  refuses({ ...named(['lead', 'barrier', 'well', 'barrier2', 'lead2']), interfaces: { 'lead|barrier': { dipole: 0 } } }, /^interfaces\["barrier\|well"\]: an interface between different materials needs an alignment/);
});

test('with no interfaces written, a face\'s refusal names it by the key that would write it, \'A|B\'', () => {
  // ('interfaces[0]' named a list the user never wrote: D2's finding 3, two ε = 0 regions of one salt)
  const { interfaces, ...bare } = hetero();
  refuses(bare, /^interfaces\["p\|n"\]: an interface between different materials needs an alignment/);
  const sp = { D: 1e-9, mu0: 0, cRef: 1000 }, c0 = { 'Na+': 10, 'Cl-': 10 };
  const gel = {
    T: 298.15, species: [{ name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }],
    materials: { gel: { epsr: 0, species: { 'Na+': sp, 'Cl-': sp } }, water: { epsr: 78, species: { 'Na+': sp, 'Cl-': sp } } },
    regions: [{ name: 'gel', material: 'gel', length: 1e-5, c0 }, { name: 'water', material: 'water', length: 1e-5, c0 }], contacts: { left: {}, right: {} },
  };
  refuses(gel, /^interfaces\["gel\|water"\]: a pinned face beside a strictly neutral \(ε = 0\) side has nothing to hold its charge/);
  // the array's index where the names key no one face (or a region has none): what would write it
  const { interfaces: _, ...w } = fx.chargedWell(12), named = (names) => ({ ...w, regions: w.regions.map((r, k) => ({ ...r, name: names[k] })) });
  refuses(named(['lead', 'barrier', 'lead', 'barrier', 'lead']), /^interfaces\[0\]: an interface between different materials needs an alignment/);
  refuses(named(['lead', 'barrier', 'well', 'barrier2', 'lead2']), /^interfaces\["lead\|barrier"\]: an interface between different materials needs an alignment/);
  refuses(named(['lead', undefined, 'well', 'barrier2', 'lead2']), /^interfaces\[0\]: an interface between different materials needs an alignment/);
});

test('planes and gaps: a one-plane face with thin gaps is today\'s dipole, the gaps\' dipoles summed', () => {
  const a = compile(hetero());
  assert.deepEqual(a.spec.faces[0].planes, [{ name: 'face', charge: 0 }]);
  assert.deepEqual(a.spec.faces[0].gaps, [{ dipole: 0.05, C: null }, { dipole: 0, C: null }], 'dipole is the left gap\'s');
  const keyed = (face) => ({ ...hetero(), interfaces: { 'p|n': face } });
  // the same face, spelled as its cross-section: the same records
  assert.ok(same(compile(keyed({ planes: [{ name: 'face' }], gaps: [{ dipole: 0.05 }, {}] })), a));
  assert.ok(same(compile(keyed({ planes: [{ name: 'face', fixedCharge: 0 }], dipole: 0.05 })), a), 'a face-level dipole with planes: the left gap\'s');
  // split across its two gaps: the same device (the tie reads their sum)
  const split = compile(keyed({ planes: [{ name: 'S' }], gaps: [{ dipole: 0.03 }, { dipole: 0.02 }] }));
  assert.deepEqual(split.spec.faces[0].planes.map((p) => p.name), ['S']);
  near(split.spec.faces[0].dipole, 0.05, 1e-15, 'the summed dipole');
  const sa = solve(a, null), ss = solve(split, null);
  near(solution(split, ss.state).terminals.left.current, solution(a, sa.state).terminals.left.current, 1e-12, 'current');
  // mirrored, the gaps reverse and their dipoles change sign
  const m = compile({ ...hetero({ mirrored: true }), interfaces: { 'n|p': { planes: [{ name: 'S' }], gaps: [{ dipole: -0.02 }, { dipole: -0.03 }] } } }), sm = solve(m, null);
  near(solution(m, sm.state).terminals.right.current, solution(a, sa.state).terminals.left.current, 1e-9, 'the mirror twin\'s current');
});

test('planes and gaps: every other structure is refused by name, as planned', () => {
  const keyed = (face) => ({ ...hetero(), interfaces: { 'p|n': face } });
  // (no plane, k = 0, is a Donnan face, built: its jump free, so a gap's dipole is refused; test2/donnan.test.js)
  refuses(keyed({ planes: [], gaps: [{ dipole: 0.05 }] }), /interfaces\["p\|n"\]\.gaps: a Donnan face \(phi: 'neutral'\) has a free φ jump/);
  refuses(keyed({ planes: [{ name: 'IHP' }, { name: 'OHP' }], gaps: [{}, {}, {}] }), /\.planes: a pinned face of 2 planes is planned, not built yet: it takes one plane/);
  // (a plane's fixedCharge, a sheet charge, is built: test2/sheet-charge.test.js)
  refuses(keyed({ planes: [{ name: 'S' }], gaps: [{ dipole: 0.05, C: 0.2 }, {}] }), /\.gaps\[0\]\.C: a capacitive gap in a pinned face is planned, not built yet/);
  refuses(keyed({ planes: [{ name: 'S', adsorbates: {} }], dipole: 0.05 }), /\.planes\[0\]\.adsorbates: a plane's adsorbates in a pinned face is planned, not built yet \(adsorbates on a plane beside a capacitor are its inner plane: inner\)/);
  refuses(keyed({ planes: [{ name: 'S' }], gaps: [{ dipole: 0.05 }] }), /\.gaps: a face of 1 plane has 2 gaps \(edge\|S\|edge\), got 1/);
  refuses(keyed({ gaps: [{ dipole: 0.05 }, {}], dipole: 0.05 }), /dipole and step are a one-plane face's spelling of its gaps' dipole; with gaps given, the dipole is on a gap/);
  refuses(keyed({ planes: [{ name: 'S' }] }), /an interface between different materials needs an alignment/);
});

import { CompileError } from '../src2/compile.js';
const plant = (def, edit, ties = 'shared') => compile(def, { ties, records: (recs) => recs.map((r) => (r.face ? { ...r, face: edit(r.face) } : r)) });

test('the face\'s unknowns, typed: shared, the tied φ̂ and levels in the interface block; with multipliers, the multipliers in the face\'s', () => {
  const s = compile(fx.diode({ Va: 0.3 }), { ties: 'shared' }), m = compile(fx.diode({ Va: 0.3 }), { ties: 'multipliers' });
  const [fs] = s.layout.faces, [fm] = m.layout.faces;
  assert.deepEqual([fs.name, fs.block, fs.structure, fs.planes], ['p|n', 'i0', 'pinned', [{ name: 'face', charge: 0 }]]);
  assert.deepEqual(fs.unknowns.map((e) => [e.kind, e.species ?? null, e.tie, e.secondLaw, e.planes]), [['phi', null, 'shared', 'tie', ['face']], ['level', 0, 'shared', 'tie', ['face']], ['level', 1, 'shared', 'tie', ['face']]]);
  // what each stores: a shared level books both edge boxes' amounts of its species; φ̂ the charges in
  // the summed Gauss row (both boxes' species and fixed charge)
  const L = s.spec.grid.regionEnd[0], R = s.spec.grid.regionStart[1];
  assert.deepEqual(fs.unknowns[1].stores, { of: 'species', ids: [`amount@${L}:0`, `amount@${R}:0`] });
  assert.deepEqual(fs.unknowns[0].stores, { of: 'charge', ids: [`amount@${L}:0`, `amount@${L}:1`, `fixed@${L}`, `amount@${R}:0`, `amount@${R}:1`, `fixed@${R}`] });
  assert.deepEqual([fm.block, ...fm.unknowns.map((e) => [e.kind, e.tie, e.stores])], ['f0', ['D', 'multiplier', null], ['flux', 'multiplier', null], ['flux', 'multiplier', null]]);
  // facts read the list: both edge boxes' level is one stretch, one compartment
  const [ff] = s.facts.faces;
  assert.equal(ff.name, 'p|n');
  assert.ok(ff.unknowns.filter((e) => e.kind === 'level').every((e) => Number.isInteger(e.stretch) && e.stretch >= 0));
  // readout reads it: each face's ties named by their face
  const r = solve(s, null);
  assert.deepEqual(solution(s, r.state).faces.map((f) => [f.name, f.kind, f.species, f.by]), [['p|n', 'D', null, 'readback'], ['p|n', 'flux', 'e-', 'readback'], ['p|n', 'flux', 'h+', 'readback']]);
});

test('layout refuses a face\'s list that isn\'t true of its unknowns, saying which', () => {
  const d = fx.diode({ Va: 0.3 });
  const refused = (edit, pattern, ties) => assert.throws(() => plant(d, edit, ties), (e) => e instanceof CompileError && pattern.test(e.message), `expected ${pattern}`);
  // an entry outside the face's block: a node's φ̂ listed as the face's
  refused((fc) => ({ ...fc, unknowns: [...fc.unknowns, { key: 'phi@3', kind: 'phi', planes: ['face'], secondLaw: 'tie', tie: 'shared' }] }), /face 'p\|n' \(face p\|n\) › φ at x = [0-9.]+ nm \(node 3, region 'p'\): sits in block n3, outside the face's i0/);
  // mis-typed: the multiplier D listed as a flux
  refused((fc) => ({ ...fc, unknowns: fc.unknowns.map((e) => (e.kind === 'D' ? { ...e, kind: 'flux' } : e)) }), /› the displacement across face '[^']+': listed as a flux, but it is a D/, 'multipliers');
  // a plane the face hasn't, and a second-law kind that isn't one
  refused((fc) => ({ ...fc, unknowns: fc.unknowns.map((e, j) => (j === 0 ? { ...e, planes: ['OHP'] } : e)) }), /names planes \["OHP"\], not this face's \(face\)/);
  refused((fc) => ({ ...fc, unknowns: fc.unknowns.map((e, j) => (j === 0 ? { ...e, secondLaw: 'ideal' } : e)) }), /its second-law kind must be one of dissipative, store, tie, driven, modulating, got "ideal"/);
  // a key that isn't solved
  refused((fc) => ({ ...fc, unknowns: [...fc.unknowns, { key: 'face@0:N:7', kind: 'flux', planes: ['face'], secondLaw: 'tie', tie: 'multiplier' }] }), /› the flux of species 7 across face '[^']+': not a solved unknown/);
});

import * as P from '../src2/probe.js';
import * as dual from '../src2/dual.js';
import { linear } from '../src2/constitutive.js';
const withChannel = (id, edit) => (recs) => recs.map((r) => ({ ...r, channels: r.channels.map((c) => (c.id === id ? edit(c) : c)) }));
const counts = (k) => Object.fromEntries(Object.entries(k).map(([name, v]) => [name, v.channels]));
const clean = (k, what) => { for (const [name, v] of Object.entries(k)) assert.deepEqual(v.violations, [], `${what}: ${name}`); };

test('second-law kinds: every slice channel declares one, and each kind\'s check passes on every slice device', () => {
  const devices = { ...fx.all(), well: fx.chargedWell(12), hetero: hetero() };
  for (const [name, def] of Object.entries(devices)) {
    for (const ties of ['shared', 'multipliers']) {
      const m = compile(def, { ties }), k = P.byKind(m, { samples: 2 });
      clean(k, `${name}, ${ties}`);
      assert.equal(Object.values(counts(k)).reduce((a, b) => a + b, 0), m.layout.channels.length, `${name}: every channel is one kind's`);
    }
  }
  // the diode: SG fluxes dissipate, displacements store, the face's three links are ties (with
  // multipliers; shared, they are no channels)
  const [s, m] = ['shared', 'multipliers'].map((ties) => counts(P.byKind(compile(fx.diode(), { ties }), { samples: 1 })));
  assert.deepEqual([s.tie, m.tie, m.store - s.store, m.dissipative - s.dissipative], [0, 3, 0, 0]);
  assert.ok(s.dissipative > 0 && s.store > 0 && s.driven === 0 && s.modulating === 0);
});

test('second-law kinds: an undeclared or contradicted kind is refused at compile, saying which', () => {
  const d = fx.diode(), refused = (records, pattern, ties = 'shared') => assert.throws(() => compile(d, { ties, records }), (e) => e instanceof CompileError && pattern.test(e.message), `expected ${pattern}`);
  refused(withChannel('sg@3:0', ({ secondLaw, ...c }) => c), /the transport in region 'p' › the flux of e- from x = [0-9.]+ nm to [0-9.]+ nm \(nodes 3–4, region 'p'\): declares no second-law kind \(secondLaw: one of dissipative, store, tie, driven, modulating\), got undefined/);
  refused(withChannel('sg@3:0', (c) => ({ ...c, secondLaw: 'tie' })), /the flux of e- from x = [0-9.]+ nm to [0-9.]+ nm \(nodes 3–4, region '[^']+'\): a tie is an ideal link, a slot with no law whose row is its tie \(this one has a law\)/);
  refused(withChannel('faceN@0:0', (c) => ({ ...c, secondLaw: 'dissipative' })), /the passage of e- across face '[^']+': a slot with no law is an ideal link, so its second-law kind is 'tie', not 'dissipative'/, 'multipliers');
  refused(withChannel('sg@3:0', (c) => ({ ...c, secondLaw: 'driven' })), /the flux of e- from x = [0-9.]+ nm to [0-9.]+ nm \(nodes 3–4, region '[^']+'\): a driven channel names what does its work/);
  refused(withChannel('sg@3:0', (c) => ({ ...c, secondLaw: 'store' })), /the flux of e- from x = [0-9.]+ nm to [0-9.]+ nm \(nodes 3–4, region '[^']+'\): a 'store' channel is a charge channel with a law/);
  refused(withChannel('disp@3', (c) => ({ ...c, secondLaw: 'dissipative' })), /the displacement from x = [0-9.]+ nm to [0-9.]+ nm \(nodes 3–4, region '[^']+'\): a dissipative channel is a species channel with a law/);
  refused(withChannel('sg@3:0', (c) => ({ ...c, secondLaw: 'modulating', bounds: [-1, 1] })), /the flux of e- from x = [0-9.]+ nm to [0-9.]+ nm \(nodes 3–4, region '[^']+'\): a modulating channel is a state's channel \(a gate's\) with a law/);
  // a gate (a state's channel) whose law claims an affinity, or relaxes two states, or has no bounds
  const gateWith = (edit) => (recs) => gate(0)(recs).map((r) => (r.id === 'gate' ? { ...r, channels: r.channels.map(edit) } : r));
  refused(gateWith((c) => ({ ...c, law: { ...c.law, affinity: { input: 0, sign: -1 } } })), /gate › theta: a modulating channel \(a gate\) has no affinity/);
  refused(gateWith(({ bounds, ...c }) => c), /gate › theta: a modulating channel's bounds are \[lo, hi\]/);
  refused(gateWith((c) => ({ ...c, carries: 'species' })), /gate › theta: endpoint theta@3 is not a balance row/);
});

// a nonlocal displacement, D = p·(φ̂_L − φ̂_R) + q·(φ̂_L − φ̂_{L−1}): gauge-invariant and of no
// affinity, so compile passes it; its Jacobian on its two rows isn't symmetric
const lopsided = { name: 'lopsided', arity: 2, scratch: 1,
  value(p, x, slope) { slope[0] = p[0]; slope[1] = p[1]; return p[0] * x[0] + p[1] * x[1]; },
  dual(p, X, out, t) { dual.scale(t[0], X[0], p[0]); dual.scale(out, X[1], p[1]); return dual.add(out, out, t[0]); } };
// a species store reading its box's φ̂ a second time: n = p·e^ζ·(1 + φ̂/10), no longer ∂n/∂φ̂ = −z·∂n/∂η
const leaky = { name: 'leaky', arity: 2, scratch: 2,
  value(p, x, slope) { const e = p[0] * Math.exp(x[0]), f = 1 + 0.1 * x[1]; slope[0] = e * f; slope[1] = 0.1 * e; return e * f; },
  dual(p, X, out, t) { dual.exp(t[0], X[0]); dual.scale(t[0], t[0], p[0]); dual.scale(t[1], X[1], 0.1); t[1][0] += 1; return dual.multiply(out, t[0], t[1]); } };
// a gate's relaxation r = k·(θ∞ − θ) on a state of its own (kind 'state', its fraction stored on its
// row), bounds [−1, 1]
const relax = (target) => ({ name: 'relax', arity: 1, scratch: 0,
  value(p, x, slope) { slope[0] = -p[0]; return p[0] * (target - x[0]); },
  dual(p, X, out) { dual.scale(out, X[0], -p[0]); out[0] += p[0] * target; return out; } });
const gate = (target, k = 1) => (recs) => [...recs, { id: 'gate', holds: [], ties: [],
  unknowns: [{ key: 'theta@3', block: 'n3', kind: 'state', gauge: 0 }],
  stores: [{ id: 'theta@3', of: 'state', row: 'theta@3', box: 3, measure: 1, law: linear, params: [1], inputs: [{ terms: [['theta@3', 1]] }], seed: NaN }],
  channels: [{ id: 'theta', carries: 'state', secondLaw: 'modulating', bounds: [-1, 1], nu: [['theta@3', 1]], law: relax(target), params: [k], inputs: [{ terms: [['theta@3', 1]] }] }] }];

test('second-law kinds: each check fails on a planted mis-declaration', () => {
  const kinds = (m) => P.byKind(m, { samples: 2 });
  // dissipative: an SG flux whose conductance is negative runs uphill
  const uphill = kinds(compile(fx.diode(), { records: withChannel('sg@3:0', (c) => ({ ...c, params: [-c.params[0]] })) }));
  assert.ok(uphill.dissipative.violations.some((v) => v.channel === 'sg@3:0' && v.check === 'rate·A > 0'), JSON.stringify(uphill.dissipative.violations.slice(0, 2)));
  // store: the nonlocal displacement, and the store reading φ̂ twice
  const nonlocal = kinds(compile(fx.diode(), { records: withChannel('disp@3', (c) => ({ ...c, law: lopsided, params: [c.params[0], 0.5 * c.params[0]], inputs: [c.inputs[0], { terms: [['phi@3', 1], ['phi@2', -1]] }] })) }));
  assert.ok(nonlocal.store.violations.some((v) => v.piece === 'disp@3' && /symmetric/.test(v.check)), 'the nonlocal displacement');
  assert.deepEqual(kinds(compile(fx.diode())).store.violations, [], 'and the true one is symmetric');
  const trap = (recs) => {
    const base = recs.flatMap((r) => r.stores).find((st) => st.id === 'amount@3:0');
    return [...recs, { id: 'trap', unknowns: [], channels: [], holds: [], ties: [], stores: [{ ...base, id: 'trap@3', law: leaky, params: [1e-3 * base.params[0]], seed: NaN, inputs: [base.inputs[0], { terms: [['phi@3', 1]] }] }] }];
  };
  const twice = kinds(compile(fx.diode(), { checkGauge: false, records: trap }));
  assert.ok(twice.store.violations.some((v) => v.piece === 'trap@3'), JSON.stringify(twice.store.violations.slice(0, 1)));
  // tie: a kept tie whose row isn't its link's affinity (a level step at the face) doesn't compile
  assert.throws(() => compile(fx.diode(), { ties: 'multipliers', records: (recs) => recs.map((r) => ({ ...r, ties: r.ties.map((t) => (t.slot === 'face@0:N:0' ? { ...t, inputs: [{ ...t.inputs[0], constant: -1 }] } : t)) })) }), /tie on the flux of e- across face 'p\|n': its row isn't the passage of e- across face 'p\|n''s affinity/);
  assert.deepEqual(kinds(compile(fx.diode(), { ties: 'multipliers' })).tie.violations, [], 'the true ties are conjugate');
  // driven: work named but declared dissipative, or a driven channel naming none: refused (above, and here)
  assert.throws(() => compile(fx.diode(), { records: withChannel('sg@3:0', (c) => ({ ...c, work: { by: 'pump', name: 'p' } })) }), /names what does its work \(pump\) is 'driven'/);
  // modulating: a gate relaxing to θ∞ = 0 holds its bounds; to θ∞ = 2 it pushes past its upper
  // bound; one whose rate grows with its state has a negative conductance
  const ok = kinds(compile(fx.isomers(), { checkGauge: false, records: gate(0) }));
  assert.deepEqual([ok.modulating.channels, ok.modulating.violations], [1, []]);
  const out = kinds(compile(fx.isomers(), { checkGauge: false, records: gate(2) })).modulating.violations;
  assert.ok(out.some((v) => /upper bound/.test(v.check)) && !out.some((v) => /lower bound|conductance/.test(v.check)), JSON.stringify(out.slice(0, 2)));
  const grows = kinds(compile(fx.isomers(), { checkGauge: false, records: gate(0, -1) })).modulating.violations;
  assert.ok(grows.some((v) => /conductance/.test(v.check)), JSON.stringify(grows.slice(0, 2)));
});

// A state (a gate's fraction) is the trace limit of a store, its density → 0: it may enter only a
// rate's kinetic prefactor. Read by a store, a displacement, a tie or a hold it would set an
// equilibrium with no free energy behind it (layout.js stateRule; Neon's review, 2 Dec)
test('a state enters only a kinetic prefactor: read by a species store or a tie, refused at compile, saying which', () => {
  const theta = (x) => ({ ...x, terms: [...(x.terms ?? []), ['theta@3', 0.1]] });
  const state = /reads a state \(a gate's fraction\), which may enter only a rate's kinetic prefactor/;
  const refused = (records, pattern, ties = 'shared') => assert.throws(() => compile(fx.diode(), { checkGauge: false, ties, records }), (e) => e instanceof CompileError && pattern.test(e.message), `expected ${pattern}`);
  const withGate = (edit) => (recs) => edit(gate(0)(recs));
  // (the gate alone compiles: its own store and its own channel read it)
  assert.ok(compile(fx.diode(), { checkGauge: false, records: gate(0) }));
  // a species store whose amount reads the gate: a charge with no free energy behind it
  refused(withGate((recs) => recs.map((r) => ({ ...r, stores: r.stores.map((st) => (st.id === 'amount@3:0' ? { ...st, inputs: [theta(st.inputs[0]), ...st.inputs.slice(1)] } : st)) }))), new RegExp(`the amount of e- at x = [0-9.]+ nm \\(node 3, region 'p'\\): a species store's input 0 ${state.source}`));
  // a kept tie reading it
  refused(withGate((recs) => recs.map((r) => ({ ...r, ties: r.ties.map((t) => (t.slot === 'face@0:N:0' ? { ...t, inputs: [theta(t.inputs[0])] } : t)) }))), new RegExp(`tie on the flux of e- across face 'p\\|n': a tie ${state.source}`), 'multipliers');
  // (a displacement reading it is refused already: its one input is its affinity, which must be its own drop)
  refused(withGate(withChannel('disp@3', (c) => ({ ...c, inputs: c.inputs.map(theta) }))), /the displacement from x = [0-9.]+ nm to [0-9.]+ nm .*its law's affinity input 0 isn't/);
});

import { checkConsistency } from './consistency.js';
test('the consistency harness on a face spelled by name and cross-section, and on its mirror twin', () => {
  for (const def of [{ ...hetero(), interfaces: { 'p|n': { planes: [{ name: 'S' }], gaps: [{ dipole: 0.03 }, { dipole: 0.02 }] } } }, hetero({ mirrored: true })]) {
    const m = compile(def), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const r = checkConsistency(m, s.state);
    assert.ok(r.ok, r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n'));
    for (const c of ['Y(0) vs fresh solves', 'Y(0) vs branch']) assert.equal(r.checks.find((x) => x.name === c)?.pass, true, c);
  }
});
