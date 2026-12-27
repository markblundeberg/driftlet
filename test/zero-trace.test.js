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

test('a trace is said aloud by the result that reads it: a half with no charge at rest, a trace a reaction eats; not at a V that\'s given, nor beside nothing to react with', async () => {
  const { live, metal, statusLine, waterMu0 } = await import('../src/kit.js'), E0 = 0.43, D = 7e-10;
  const wire = (ox, red, more = {}) => { // (ferrocenemethanol, FcMeOH, and its cation in 0.1 M KCl)
    const lib = aqueous(['K+', 'Cl-'], { epsr: 0 }), c = { 'K+': 100, 'Cl-': 100 + ox, 'Fc+': ox, Fc: red };
    lib.species.push({ name: 'Fc+', z: 1, cRef: 1000 }, { name: 'Fc', z: 0, cRef: 1000 }); Object.assign(lib.materials.water.species, { 'Fc+': { D, mu0: E0 * FARADAY }, Fc: { D, mu0: 0 } });
    return { T, library: [lib, metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'w', material: 'water', length: 1e-4, c0: c }], interfaces: { 'Pt|w': { phi: 'uncharged', reactions: [{ equation: 'Fc+ + e- = Fc', k0: 0.1 }] } },
      contacts: { left: ohmic({ carriers: ['e-'], I: 0 }), right: bath(c, { reference: 'phi', V: 0 }) }, ...more };
  };
  for (const [ox, red, name] of [[1, 0, 'Fc'], [0, 1, 'Fc+']]) {
    const dev = compile(wire(ox, red)), r = ok(dev.solve()), sign = ox ? 1 : -1;
    // Nernst: 59 mV for each tenfold less of the half there's none of, without end. The trace is a millionth of the salt's 100 or 101 mol/m³
    assert.ok(Math.abs(r.terminals.left.V - (E0 + sign * VT * Math.log(1 / 1e-4))) < 1e-3, `${name}: ${r.terminals.left.V}`);
    assert.ok(statusLine(r).startsWith(`A trace of ${name}, `), `${name} at rest: "${statusLine(r)}"`);
    if (!ox) continue;
    assert.match(statusLine(dev.impedance({ from: r, terminal: 'left', f: [1] })), /A trace of/);
    // (a sweep past E0, from where nothing flows: the electrode makes what's missing)
    const [a, b] = [0.75, 0.1], from = ok(dev.solve({ V: { left: a } })), cv = ok(dev.advance({ from, to: 0.5, V: { left: { t: [0, 0.5], values: [a, b] } }, promise: false }));
    assert.deepEqual([statusLine(from), cv.warnings.some((w) => w.code === 'definition.trace' && !w.note)], ['', false], name);
    // (nor on the way there behind a wire's own resistance, at the very V the trace would set: V is the source's; a voltmeter's, 1 MΩ·m², reads the trace's)
    const behind = (V, R) => statusLine(ok(dev.solve({ V: { left: V }, R: { left: R } })));
    assert.equal(behind(0.66, 1e-3), ''); assert.match(behind(0, 1e6), /A trace of/);
    // a current that has made some: Sand's 2I√(t/(πD))/F of it at the electrode
    const t = 0.1, I = -0.2, later = ok(dev.advance({ from: r, I: { left: I }, by: t, promise: false })), made = (2 * 0.2 * Math.sqrt(t / (Math.PI * D))) / FARADAY;
    assert.ok(Math.abs(later.c[name][dev.x.findIndex((x) => x > 1e-6) - 1] / made - 1) < 0.05 && !/A trace of/.test(statusLine(later)), `${name}: "${statusLine(later)}"`);
  }
  // a double layer on the grid, 1.2 V from its potential of zero charge: the electrode's own Fc⁺ is ten times the bath's, at the bath's level, and the voltage is the trace's all the same
  const layered = wire(0, 1, { interfaces: { 'Pt|w': { capacitance: { C: 5, zeroCharge: 1.2 }, reactions: [{ equation: 'Fc+ + e- = Fc', k0: 0.1 }] } }, grid: { hmin: 5e-10 } }); layered.library[0].materials.water.epsr = 78;
  const beside = ok(compile(layered).solve()), at = beside.c['Fc+'].findIndex((v) => v > 0);
  assert.ok(Math.abs(beside.terminals.left.V - (E0 - VT * Math.log(1 / 1e-4))) < 1e-3 && beside.c['Fc+'][at] > 5e-4, `${beside.terminals.left.V}, ${beside.c['Fc+'][at]}`);
  assert.ok(beside.warnings.some((w) => w.code === 'definition.trace' && !w.note), 'beside a double layer');
  let line = null; const page = live(wire(1, 1), { onresult: (r, info) => { line = statusLine(info); } });
  await page.ready; assert.equal(line, '');
  await page.edit({ 'contacts/right/bath/c': { 'K+': 100, 'Cl-': 101, 'Fc+': 1, Fc: 0 } });
  assert.match(line, /A trace of Fc,/, 'on a live page');

  // pH 3 beside pH 5 with water's own reaction, 10 µm: H⁺ less OH⁻ passes as Fick's law has it, and with OH⁻ as water leaves it so does H⁺; given none, its trace is ten thousand times that, and is eaten: √(D·k·c) of it
  const Kw = 1.008e-8, pH = (h, oh) => ({ 'K+': 100, 'H+': h, 'OH-': oh, 'Cl-': 100 + h - oh });
  const acid = (l, r) => ok(compile({ T, library: [aqueous(['K+', 'Cl-', 'H+', 'OH-'], { epsr: 0 })], regions: [{ name: 'w', material: 'water', length: 1e-5, c0: l }], contacts: { left: bath(l, phi), right: bath(r, phi) },
    bulkReactions: [{ equation: 'H+ + OH- = H2O', fixed: { H2O: waterMu0(T) }, kf: { water: 1.4e8 } }], grid: { hmin: 2e-9, hmax: 2e-7 } }).solve());
  const none = acid(pH(1, 0), pH(0.01, 0)), kw = acid(pH(1, Kw), pH(0.01, Kw / 0.01)), aloud = (r) => traces({ solve: () => r }).filter((w) => !w.note);
  const DH = 9.311e-9, fick = (DH * 0.99) / 1e-5, off = (r) => Math.abs(r.flux['H+'][0] / fick - 1);
  assert.ok(off(kw) < 0.01 && off(none) > 0.05, `${kw.flux['H+'][0]}, ${none.flux['H+'][0]} against ${fick}`);
  assert.deepEqual([aloud(kw), aloud(none).map((w) => w.where)], [[], ['contacts.left.bath.c', 'contacts.right.bath.c']]);
  assert.match(aloud(none)[0].message, /or a rate/);
  // A + B → P where B, a slider, is at 0
  const abc = (A, kf) => { const end = () => bath({ 'K+': 100, 'Cl-': 100, A, B: 0, P: 0 }, phi), sp = [['K+', 1], ['Cl-', -1], ['A', 0], ['B', 0], ['P', 0]].map(([name, z]) => ({ name, z, cRef: 1 }));
    return ok(compile({ T, species: sp, materials: { w: { epsr: 0, species: Object.fromEntries(sp.map(({ name }) => [name, { D: 1e-9, mu0: name === 'P' ? -6e4 : 0 }])) } }, regions: [{ name: 'd', material: 'w', length: 1e-4 }], contacts: { left: end(), right: end() }, bulkReactions: [{ equation: 'A + B = P', kf: { w: kf } }] }).solve()); };
  // (A at 0 too, however fast: a trace eating a trace)
  assert.deepEqual([aloud(abc(1, 1)), aloud(abc(0, 1e3))], [[], []]);
});

test('a membrane on ions it passes by permeability: 0 of one of several is a note, the voltage Goldman\'s; 0 of the only one is the voltage, and said', () => {
  const inside = { 'Na+': 50, 'K+': 400, 'Cl-': 450 }, P = { 'Na+': 1e-8, 'K+': 1e-8, 'Cl-': 5e-9 };
  const cell = (out, passes, drive) => ok(compile({ T, library: [aqueous(Object.keys(inside), { epsr: 0 })], regions: ['out', 'in'].map((name) => ({ name, material: 'water', length: 1e-7 })), contacts: { left: bath(out, phi), right: bath(inside, { reference: 'phi', ...drive }) },
    interfaces: { 'out|in': { phi: 'uncharged', species: Object.fromEntries(Object.keys(P).map((n) => [n, passes.includes(n) ? { type: 'permeability', P: P[n] } : 'blocked'])) } } }).solve());
  const aloud = (r) => r.warnings.filter((w) => w.code === 'definition.trace' && !w.note).flatMap((w) => w.species), V = (r) => r.terminals.right.V - r.terminals.left.V;
  const free = cell({ 'Na+': 0, 'K+': 20, 'Cl-': 20 }, Object.keys(P), { I: 0 }), goldman = VT * Math.log((20 + 0.5 * 450) / (400 + 50 + 0.5 * 20));
  assert.ok(Math.abs(V(free) - goldman) < 1e-4, `${V(free)}, Goldman's ${goldman}`);
  assert.deepEqual(aloud(free), []);
  // (K⁺ alone: Nernst's voltage from the trace, 1e-6 of 400)
  const none = { 'Na+': 20, 'K+': 0, 'Cl-': 20 }, only = cell(none, ['K+'], { I: 0 });
  assert.ok(Math.abs(V(only) - VT * Math.log(1e-6)) < 1e-4, `${V(only)}`);
  assert.deepEqual([aloud(only), aloud(cell(none, ['K+'], { V: -0.07 }))], [['K+'], []]);
});

test('an enzyme in salt water, its complex written 0: Michaelis and Menten\'s rate, or the trace is more enzyme and said', async () => {
  const { waterMu0 } = await import('../src/kit.js'), RT = GAS_CONSTANT * T, on = 1e4, off = 100, cat = 100, Km = (off + cat) / on, line = (c0, sp, bulkReactions) => { // (in 100 mM KCl, read by its K⁺)
    const lib = aqueous(['K+', 'Cl-', 'H+', 'OH-'], { epsr: 0 }); for (const [name, mu0] of Object.entries(sp)) { lib.species.push({ name, z: 0, cRef: 1 }); lib.materials.water.species[name] = { D: 1e-10, mu0 }; }
    return compile({ T, library: [lib], regions: [{ name: 'w', material: 'water', length: 1e-5, c0 }], contacts: { left: ohmic({ carriers: ['K+'], V: 0 }) }, bulkReactions }); };
  const aloud = (r) => r.warnings.filter((w) => w.code === 'definition.trace' && !w.note).length;
  for (const [E, said] of [[0.1, 0], [1e-4, 1]]) {
    const dev = line({ 'K+': 100, 'Cl-': 100, 'H+': 1e-4, 'OH-': 1.008e-4, E, S: 1, ES: 0, P: 0 }, { E: 0, S: 0, ES: -RT * Math.log(on / off), P: -4e4 }, [{ equation: 'E + S = ES', kf: { water: on } }, { equation: 'ES = E + P', kf: { water: cat } }]);
    const t = 0.01 / (cat * E), r = ok(dev.advance({ by: t, promise: false })), from = r.c.P[2], S = r.c.S[2], v = (ok(dev.advance({ from: r, by: t, promise: false })).c.P[2] - from) / t / ((cat * E * S) / (S + Km));
    assert.ok(said ? Math.abs(v - 2) < 0.02 : Math.abs(v - 1) < 0.02, `E ${E}: ${v} times the rate`); // (the trace, 1e-6 of 100: as much again as the enzyme)
    assert.equal(aloud(r), said, `E ${E}`);
  }
  // pH 6 in a beaker of 1 M KCl with OH⁻ written 0: the trace takes all the acid
  const beaker = (OH) => ok(line({ 'K+': 1000, 'Cl-': 1000 + 1e-3 - OH, 'H+': 1e-3, 'OH-': OH }, {}, [{ equation: 'H+ + OH- = H2O', fixed: { H2O: waterMu0(T) }, kf: { water: 1.4e8 } }]).solve()), pH = (r) => 3 - Math.log10(r.c['H+'][2]);
  const [none, kw] = [beaker(0), beaker(1.008e-5)];
  assert.ok(Math.abs(pH(kw) - 6) < 0.01 && pH(none) > 6.9, `pH ${pH(kw)}, ${pH(none)}`);
  assert.deepEqual([aloud(kw), aloud(none)], [0, 1]);
});

test('a contact that holds an ion at equilibrium, let go in a solution written 0 of it: the voltage is the trace\'s, and said', () => {
  const salt = { 'K+': 100, 'Cl-': 100 }, cell = (Ag) => compile({ T, library: [aqueous(['Ag+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-5 }], contacts: { left: { V: 0, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'K+': 'blocked', 'Cl-': 'blocked' }, phi: 'uncharged' }, right: bath({ 'Ag+': Ag, ...salt, 'Cl-': 100 + Ag }, phi) } });
  const aloud = (r) => r.warnings.filter((w) => w.code === 'definition.trace' && !w.note).length, open = { I: { left: 0 } }, [none, some] = [0, 1].map((Ag) => ok(cell(Ag).solve(open)));
  assert.ok(Math.abs(some.terminals.left.V - none.terminals.left.V - VT * Math.log(1e4)) < 2e-4, `${some.terminals.left.V - none.terminals.left.V} V`); // (Nernst: the trace is 1e-6 of 100)
  assert.deepEqual([aloud(none), aloud(some), aloud(ok(cell(0).solve()))], [1, 0, 0]); // (at a V that's given it's the current's to say)
  // a bath passes them all: let go, a 0 of one moves its voltage by nothing
  const film = (Na) => compile({ T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-5 }], contacts: { left: bath({ 'Na+': Na, 'K+': 100, 'Cl-': 100 + Na }, { ...phi }), right: bath({ 'Na+': 100, 'K+': 0, 'Cl-': 100 }, phi) } }).solve(open);
  const [z, tenth] = [0, 1e-5].map((Na) => ok(film(Na)));
  assert.ok(Math.abs(z.terminals.left.V - tenth.terminals.left.V) < 1e-5 && aloud(z) === 0, `${z.terminals.left.V} V`);
});
