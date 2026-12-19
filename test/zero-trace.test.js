// 0 of an ion in a bath or a c0 that holds others is a trace of it: what a page writes for "pure water" or "no potassium
// outside". The definition keeps the 0, and a note says what stands for it, since a voltage can depend on it.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, describe, ohmic, semiconductor } from '../src/kit.js';
import { rng } from '../bench/families.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, phi = { reference: 'phi', V: 0 };
const ok = (r) => (assert.equal(r.ok, true, r.reason), r);
const slab = (ions, left, right, c0 = left, opts = phi) => compile({ T, library: [aqueous(ions, { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4, c0 }], contacts: { left: bath(left, opts), ...(right && { right: bath(right, opts) }) } });
const traces = (dev) => ok(dev.solve()).warnings.filter((w) => w.code === 'definition.trace');

test('pure water beside salt water: 0 salt conducts as its H⁺ and OH⁻ do', () => {
  const ions = ['Na+', 'Cl-', 'H+', 'OH-'], of = (c) => ({ 'Na+': c, 'Cl-': c, 'H+': 1e-4, 'OH-': 1e-4 });
  for (const c of [0, 0.01, 10]) {
    const dev = slab(ions, of(c), of(c)), D = dev.definition.materials.water.species;
    const sigma = ions.reduce((sum, n) => sum + (FARADAY / VT) * D[n].D * of(c)[n], 0);
    assert.ok(Math.abs((ok(dev.solve({ V: { right: 1e-3 } })).terminals.right.current * 1e-4) / 1e-3 / sigma - 1) < 1e-5, `${c} mol/m³`);
    assert.equal(dev.definition.contacts.left.bath.c['Na+'], c, 'the definition as written');
    assert.deepEqual(traces(dev).map((w) => [w.where, w.species, w.note]), c ? [] : [['regions[0].c0', ['Na+', 'Cl-'], true], ['contacts.left.bath.c', ['Na+', 'Cl-'], true], ['contacts.right.bath.c', ['Na+', 'Cl-'], true]]);
  }
});

test('a junction of two salts, each bath 0 of the other\'s cation, has Henderson\'s voltage', () => {
  const ions = ['H+', 'K+', 'Cl-'], dev = slab(ions, { 'H+': 100, 'K+': 0, 'Cl-': 100 }, { 'H+': 0, 'K+': 100, 'Cl-': 100 }, { 'H+': 50, 'K+': 50, 'Cl-': 100 });
  const D = dev.definition.materials.water.species, E = VT * Math.log((D['H+'].D + D['Cl-'].D) / (D['K+'].D + D['Cl-'].D));
  const r = ok(dev.solve({ I: { right: 0 } }));
  assert.ok(Math.abs(r.terminals.right.V - r.terminals.left.V - E) < 2e-5, `${r.terminals.right.V} against ${E}`);
});

test('0 in an edit, in a profile, and of what a bath seals; a bath of nothing, and 0 electrons, are refused', () => {
  const salt = (c) => ({ 'K+': c, 'Cl-': c }), dev = slab(['K+', 'Na+', 'Cl-'], { ...salt(10), 'Na+': 1, 'Cl-': 11 });
  const none = dev.edit({ 'contacts/left/bath/c': { ...salt(10), 'Na+': 0 } });
  assert.ok(Math.abs(ok(none.solve()).c['Na+'][0] - 1e-6) < 1e-10, 'a millionth of the most of it there is, the film\'s 1');
  const x = [0, 1e-4], front = compile({ ...dev.definition, regions: [{ ...dev.definition.regions[0], c0: { 'K+': { x, values: [10, 0] }, 'Cl-': { x, values: [10, 0] }, 'Na+': 0 } }] });
  assert.ok(front.advance({ by: 1e-3 }).ok);
  const sealed = slab(['K+', 'Na+', 'Cl-'], { ...salt(10), 'Na+': 0 }, null, { ...salt(10), 'Na+': 5, 'Cl-': 15 }, { ...phi, sealed: ['Na+'] });
  assert.deepEqual(traces(sealed), []);
  const empty = { ...salt(0), 'Na+': 0 };
  assert.deepEqual([...new Set(traces(dev.edit({ 'contacts/left/bath/c': empty })).map((w) => w.where))], ['contacts.left.bath.c'], 'distilled water beside the other bath: a trace of what that holds');
  assert.throws(() => compile({ ...dev.definition, regions: [{ ...dev.definition.regions[0], c0: undefined }], contacts: { left: { ...dev.definition.contacts.left, bath: { ...dev.definition.contacts.left.bath, c: empty } } } }), /give a concentration > 0/, 'no other place');
  assert.throws(() => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: 0.01, c0: { 'e-': 0, 'h+': 0.01 } }], contacts: { left: ohmic({ V: 0 }) } }), /c0\.e-/);
});

test('a place that holds nothing at all, clean dialysate beside blood, starts with a trace of what the other holds', () => {
  const P = 4e-7, L = 1e-5, c = 15;
  const build = (urea) => compile({
    T: 310, species: [{ name: 'urea', z: 0, cRef: 1000 }], materials: { water: { epsr: 0, species: { urea: { D: 1.5e-9, mu0: 0 } } } },
    regions: [{ name: 'blood', material: 'water', length: L, c0: { urea: c } }, { name: 'dialysate', material: 'water', length: L, c0: { urea } }],
    interfaces: { 'blood|dialysate': { species: { urea: { type: 'permeability', P } } } }, grid: { hmin: 2e-7, hmax: 1e-6 },
  });
  const dev = build(0), [w] = traces(dev);
  assert.deepEqual([w.where, w.species, +w.concentration.toPrecision(6)], ['regions[1].c0', ['urea'], 1.5e-5]);
  // two well-mixed layers level off as exp(−2Pt/L), the membrane being the slow step
  const t = 10, r = ok(dev.advance({ by: t })), left = c / 2 * (1 + Math.exp((-2 * P * t) / L));
  assert.ok(Math.abs(r.c.urea[0] / left - 1) < 2e-3, `${r.c.urea[0]} against ${left}`);
  assert.throws(() => compile({ ...dev.definition, regions: dev.definition.regions.map((g) => ({ ...g, c0: { urea: 0 } })) }), /c0\.urea/, 'none anywhere');
  // and as a bath that flows past: J = P·c from the blood's well-fed side
  const flow = compile({ T: 310, species: [{ name: 'urea', z: 0, cRef: 1000 }], materials: dev.definition.materials, regions: [{ name: 'film', material: 'water', length: L }],
    contacts: { left: bath({ urea: c }, phi), right: bath({ urea: 0 }, phi) } }), s = ok(flow.solve());
  assert.ok(Math.abs(s.flux.urea[0] / ((1.5e-9 * c) / L) - 1) < 1e-5, `${s.flux.urea[0]}`);
});

test('a bath of nothing takes its trace from the other bath, whatever the film starts with, and says so where its own voltage is read by it', () => {
  const salt = (x) => ({ 'Na+': x, 'Cl-': x }), cell = (start, reference, empty = salt(0)) => compile({
    T, library: [aqueous(['Na+', 'Cl-'], { epsr: 0, D: salt(1e-9) })], regions: [{ name: 's', material: 'water', length: 1e-4, c0: salt(start) }],
    contacts: { left: bath(salt(100), { reference, V: 0 }), right: bath(empty, { reference, I: 0 }) } });
  for (const start of [0.01, 1, 100]) {
    const r = ok(cell(start, 'Cl-').solve()), [w] = r.warnings.filter((x) => x.code === 'definition.trace');
    assert.ok(Math.abs(r.terminals.right.V - VT * Math.log(1e6)) < 1e-6, `${start}: ${r.terminals.right.V}`); // (RT/F·ln of the two baths', equal D leaving no junction)
    assert.ok(w && !w.note, 'said to whoever reads the voltage');
  }
  assert.ok(traces(cell(1, 'phi')).some((w) => !w.note), 'and of a bath of nothing, read by φ, since the junction\'s voltage is');
  // (several, each at its own trace, named)
  const three = compile({ T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4 }], contacts: { left: bath({ 'Na+': 100, 'K+': 1, 'Cl-': 101 }, phi), right: bath({ 'Na+': 0, 'K+': 0, 'Cl-': 0 }, phi) } });
  assert.deepEqual(traces(three).map((w) => [w.species, +w.concentration.toPrecision(3)]), [[['Na+'], 1e-4], [['K+'], 1e-6], [['Cl-'], 1.01e-4]]);
  // (what neither bath has is at one trace in both, and none of it flows; a solvent's amount makes no trace of an ion)
  const none = compile({ T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4, c0: { 'Na+': 50, 'K+': 50, 'Cl-': 100 } }], contacts: { left: bath({ 'Na+': 100, 'K+': 0, 'Cl-': 100 }, phi), right: bath({ 'Na+': 0, 'K+': 0, 'Cl-': 0 }, phi) } });
  const held = ok(none.solve());
  assert.ok(Math.abs(held.c['K+'][0] / held.c['K+'].at(-1) - 1) < 1e-9, `${held.c['K+'][0]}, ${held.c['K+'].at(-1)}`);
  const lib = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 }); lib.species.push({ name: 'W', z: 0, cRef: 1000 }); lib.materials.water.species.W = { D: 1e-9, mu0: 0 };
  const wet = compile({ T, library: [lib], regions: [{ name: 's', material: 'water', length: 1e-4 }], contacts: { left: bath({ 'Na+': 1e-3, 'K+': 0, 'Cl-': 1e-3, W: 55000 }, { reference: 'Cl-', V: 0 }) } });
  assert.ok(Math.abs(ok(wet.solve()).c['Cl-'][0] / 1e-3 - 1) < 1e-5, 'the reference is as written');
  assert.doesNotMatch(describe(three.definition), /Infinity|NaN/);
  assert.doesNotMatch(describe(cell(1, 'Cl-').definition), /Infinity|NaN/);
});

test('a bath of molecules alone takes phi: \'uncharged\', and describe says no voltage of it', () => {
  const film = (extra) => compile({ T: 310, species: [{ name: 'urea', z: 0, cRef: 1000 }], materials: { water: { epsr: 0, species: { urea: { D: 1.5e-9, mu0: 0 } } } }, regions: [{ name: 'f', material: 'water', length: 1e-5 }],
    contacts: { left: { ...bath({ urea: 15 }, { reference: 'urea', V: 0 }), ...extra }, right: { ...bath({ urea: 0 }, { reference: 'urea', V: 0 }), ...extra } } });
  assert.equal(ok(film({ phi: 'uncharged' }).solve()).flux.urea[0], ok(film({}).solve()).flux.urea[0]);
  assert.doesNotMatch(describe(film({}).definition), /Infinity|the bath φ/);
});

// Each of these was wrong in an earlier version of the rule (three cold reviews, 15 Dec 2026), where a 0 took its size from what stood beside it.
const water = (names, D, extra = []) => { const lib = aqueous(names, { epsr: 0, ...(D && { D: Object.fromEntries(names.map((n) => [n, D])) }) }); for (const x of extra) { lib.species.push({ name: x, z: 0, cRef: 1000 }); lib.materials.water.species[x] = { D: 1e-9, mu0: 0 }; } return lib; };
const film = (lib, left, right, reference = 'phi', more = {}) => compile({ T, library: [lib], regions: [{ name: 's', material: 'water', length: 1e-4, ...more.region }], contacts: { left: bath(left, { reference, V: 0 }), right: bath(right, { reference, ...(reference === 'phi' ? { V: 0 } : { I: 0 }) }) }, ...more.def });

test('a trace never carries a flux the wrong way, nor one at all of what no place has', () => {
  const J = (dev, n) => ok(dev.solve()).flux[n][20], three = water(['Na+', 'K+', 'Cl-'], 1e-9);
  const none = ok(film(three, { 'Na+': 100, 'K+': 0, 'Cl-': 100 }, { 'Na+': 1, 'K+': 0, 'Cl-': 1 }).solve()).c['K+'];
  assert.equal(none[0].toPrecision(6), none.at(-1).toPrecision(6), 'no potassium, at one trace on both sides');
  const K = J(film(three, { 'Na+': 100, 'K+': 0, 'Cl-': 100 }, { 'Na+': 1, 'K+': 1e-6, 'Cl-': 1.000001 }), 'K+');
  assert.ok(K < 0, `from the side that has it: ${K}`);
  const gas = water(['Na+', 'Cl-'], 1e-9, ['O2']), O2 = J(film(gas, { 'Na+': 100, 'Cl-': 100, O2: 1e-5 }, { 'Na+': 100, 'Cl-': 100, O2: 0 }), 'O2');
  assert.ok(Math.abs(O2 / ((1e-9 * 1e-5) / 1e-4) - 1) < 1e-4, `oxygen out, D·c/L: ${O2}`);
});

test('a reference written as a number stays it, in a charged gel too, and the order of the keys is nothing', () => {
  const gel = film(water(['Na+', 'K+', 'Cl-'], 1e-9), { 'Na+': 99.99991, 'K+': 1e-4, 'Cl-': 1e-5 }, { 'Na+': 100.000001, 'K+': 0, 'Cl-': 1e-6 }, 'Cl-', { region: { fixedCharge: -100 * FARADAY } });
  const V = ok(gel.solve()).terminals.right.V;
  assert.ok(Math.abs(V - VT * Math.log(10)) < 1e-5, `RT/F·ln 10 of the two chlorides: ${V}`);
  const lib = water(['Na+', 'K+', 'Cl-'], 1e-9), a = bath({ 'Na+': 100, 'K+': 1, 'Cl-': 101 }, phi), b = bath({ 'Na+': 1, 'K+': 0.01, 'Cl-': 1.01 }, phi);
  const sensor = (contacts) => ok(compile({ T, library: [lib], regions: [{ name: 's', material: 'water', length: 1e-4 }], contacts,
    ports: { probe: { region: 's', window: [0, 1e-5], I: 0, terminal: 'K+', bath: { c: { 'Na+': 0, 'K+': 0, 'Cl-': 0 }, reference: 'phi' }, species: { 'K+': { type: 'conductance', G: 1 } } } }, grid: { hmin: 2e-6, hmax: 2e-6 } }).solve());
  const one = sensor({ left: a, right: b }), other = sensor({ right: b, left: a });
  assert.equal(one.terminals.probe.V, other.terminals.probe.V);
  assert.ok(one.warnings.some((w) => w.code === 'definition.trace' && !w.note && w.species.includes('K+')), 'a voltage the trace sets is said aloud');
});

test('a zero is balanced on the most abundant ion, a divalent one\'s and a profile\'s at each knot', () => {
  const zn = film(water(['Na+', 'Zn2+', 'Cl-'], 1e-9), { 'Na+': 0, 'Zn2+': 50, 'Cl-': 100 }, { 'Na+': 0, 'Zn2+': 0, 'Cl-': 0 }), r = ok(zn.solve()), last = (n) => r.c[n].at(-1);
  assert.ok(Math.abs(last('Na+') + 2 * last('Zn2+') - last('Cl-')) < 1e-9 * last('Cl-'), 'neutral');
  for (const w of traces(zn).filter((q) => q.where === 'contacts.right.bath.c')) for (const n of w.species) assert.ok(Math.abs(w.concentration / last(n) - 1) < 1e-6, `said as it is: ${n} ${w.concentration}, ${last(n)}`);
  const x = [0, 5e-5, 1e-4], touch = (c0, names) => { const lib = water(names, 1e-9); return compile({ T, library: [lib], regions: [{ name: 's', material: 'water', length: 1e-4, c0 }], contacts: { left: bath(Object.fromEntries(names.map((n) => [n, typeof c0[n] === 'number' ? c0[n] : c0[n].values[0]])), phi) } }).advance({ by: 1e-3 }); };
  assert.ok(ok(touch({ 'Na+': 100, 'K+': { x, values: [1, 0, 1] }, 'Cl-': { x, values: [101, 100, 101] } }, ['Na+', 'K+', 'Cl-'])));
  assert.ok(ok(touch({ 'Zn2+': { x, values: [50, 0, 50] }, 'Cl-': { x, values: [100, 0, 100] } }, ['Zn2+', 'Cl-'])));
  assert.ok(ok(touch({ 'Na+': 100, 'K+': { x, values: [0, 0, 0] }, 'Cl-': 100 }, ['Na+', 'K+', 'Cl-'])));
});

test('random films with zeros: the same with its keys in another order, and nothing a trace decides goes unsaid', () => {
  const Z = { 'Na+': 1, 'K+': 1, 'Zn2+': 2, 'H+': 1, 'Cl-': -1, 'SO42-': -2 }, { pick, chance, log } = rng(20261215), back = (o) => Object.fromEntries(Object.entries(o).reverse());
  const mix = (names) => { // (neutral, some of it none, now and then all)
    const c = Object.fromEntries(names.map((n) => [n, chance(0.4) ? 0 : log(-2, 2)])), q = names.reduce((s, n) => s + Z[n] * c[n], 0), on = names.find((n) => Z[n] * q < 0);
    if (q) c[on] += Math.abs(q / Z[on]);
    return c;
  };
  const read = (names, l, r) => { const s = ok(compile({ T, library: [aqueous(names, { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-5 }], contacts: { left: bath(l, phi), right: bath(r, { reference: 'phi', I: 0 }) } }).solve()); return { V: s.terminals.right.V, aloud: s.warnings.some((w) => w.code === 'definition.trace' && !w.note), c: s.c }; };
  let quiet = 0;
  for (let k = 0; k < 60; k++) {
    const names = [...new Set(['Cl-', 'Na+', pick(Object.keys(Z)), pick(Object.keys(Z))])], l = mix(names), r = mix(names);
    if (![...Object.values(l), ...Object.values(r)].includes(0) || ![l, r].some((c) => Object.values(c).some(Boolean))) continue;
    const a = read(names, l, r), b = read([...names].reverse(), back(l), back(r));
    assert.ok(Math.abs(a.V - b.V) < 1e-8, `${JSON.stringify([l, r])}: ${a.V}, ${b.V}`);
    if (a.aloud) continue;
    quiet++;
    // (each trace a tenth of itself, written out, its charge on the most abundant ion)
    const tenth = (c, end) => { const out = { ...c }; let q = 0; for (const n of names) if (!c[n]) { out[n] = 0.1 * a.c[n].at(end); q += Z[n] * out[n]; } const on = names.reduce((m, n) => (c[n] > c[m] ? n : m)); out[on] -= q / Z[on]; return out; };
    const s = read(names, tenth(l, 0), tenth(r, -1));
    assert.ok(Math.abs(a.V - s.V) < 1e-4, `${JSON.stringify([l, r])}: ${a.V}, with traces a tenth ${s.V}`);
  }
  assert.ok(quiet > 10, `${quiet} judged`);
});

test('0 of one side of an electrode\'s couple is said aloud: the rest voltage is the trace\'s', async () => {
  const { half, metal } = await import('../src/kit.js'), { statusLine } = await import('../src/kit.js');
  const cell = (fe3) => { const c = { 'H+': 500, 'Cl-': 520 + 3 * fe3, 'Fe3+': fe3, 'Fe2+': 10 }; return compile({ T, library: [aqueous(['H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 20e-6, c0: c }],
    interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 0.05 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: bath(c, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 10e-9, hmax: 0.5e-6 } }); };
  const none = ok(cell(0).solve({ I: { left: 0 } })), less = ok(cell(1e-10).solve({ I: { left: 0 } }));
  assert.ok(Math.abs(none.terminals.left.V - less.terminals.left.V) > 0.1, `a voltage the trace sets: ${none.terminals.left.V}, ${less.terminals.left.V} at 1e-10`);
  assert.ok(none.warnings.some((w) => w.code === 'definition.trace' && !w.note && w.species.includes('Fe3+')), 'said aloud');
  assert.match(statusLine(none), /Fe3\+/);
});
