// The public definition (src/api-definition.js): each 2.0 spelling against src's own, compiled to
// the same model where the translation is exact, and each refusal naming its path and its fix.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, DefinitionError } from '../src/index.js';
import { translate } from '../src/api-definition.js';
import { compile as compile2 } from '../src/compile.js';
import { semiconductor, ohmic, bath, aqueous, metal, half, AgAgCl, SHE, tabulate, triangle, units } from '../src/kit.js';
import { FARADAY, GAS_CONSTANT, EPS0 } from '../src/constants.js';
import { cvCell } from './cv-fixtures.js';
import { pore } from './port-fixtures.js';
import { axonDef } from './api-fixtures.js';

const refused = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'DefinitionError', e.message); assert.match(e.message, re); return true; });
const pn = (over = {}) => ({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, grid: { hmin: 5e-9, hmax: 50e-9 }, ...over,
});
const salt = (contacts, over = {}) => ({
  T: 298.15, library: [aqueous(['Na+', 'Cl-'])],
  regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1 } }], contacts, grid: { hmin: 2e-9, hmax: 2e-8 }, ...over,
});

test('the definition\'s top level: T required, version 2 or none, a key it doesn\'t take named with its 1.x rename or nearest spelling', () => {
  const { T, ...noT } = pn();
  refused(() => compile(noT), /^T: give the device's temperature in K \(2\.0 has no default/);
  refused(() => compile(pn({ version: 1 })), /^version: 1 is driftlet 1\.x's; this is driftlet 2, and a 1\.x definition is migrated by the table in docs\/migration\.md/);
  refused(() => compile(pn({ version: 3 })), /^version: 2 \(this is driftlet 2\) or none, got 3/);
  assert.equal(compile(pn({ version: 2 })).terminals.join(), 'left,right');
  refused(() => compile(pn({ faces: {} })), /^the definition\.faces: not a key here: did you mean interfaces\?/);
  refused(() => compile(pn({ contact: {} })), /^the definition\.contact: not a key here: did you mean contacts\?/);
  refused(() => compile(pn({ regions: [{ name: 'n', material: 'Si', lenght: 1e-6 }] })), /^regions\[0\]\.lenght: not a key here: did you mean length\?/);
  refused(() => compile(pn({ regions: [{ name: 'n', material: 'Si', length: 1e-6, doping: 1 }] })), /^regions\[0\]\.doping: not a key here: did you mean donors or acceptors \(mol\/m³\)\?/);
});

test('regions: a name each, no | or /, donors and acceptors as src\'s fixed charge, F·(N_D − N_A)', () => {
  refused(() => compile(pn({ regions: [{ material: 'Si', length: 1e-6 }] })), /^regions\[0\]\.name: give each region a name \(faces, ports, edits and readouts are keyed by it\)/);
  refused(() => compile(pn({ regions: [{ name: 'a|b', material: 'Si', length: 1e-6 }] })), /^regions\[0\]\.name "a\|b" holds '\|', which separates a face's two regions/);
  refused(() => compile(pn({ regions: [{ name: 'a/b', material: 'Si', length: 1e-6 }] })), /^regions\[0\]\.name "a\/b" holds '\/', which separates an edit path's names/);
  refused(() => compile(pn({ regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 1, fixedCharge: 1 }] })), /^regions\[0\]: give donors\/acceptors \(mol\/m³\) or fixedCharge \(C\/m³\), not both/);
  const t = translate(pn()).def1;
  assert.equal(t.regions[0].fixedCharge, FARADAY * units.perCm3(1e17));
  assert.equal(t.regions[1].fixedCharge, -FARADAY * units.perCm3(1e16));
  const a = compile(pn()).solve(), b = compile(pn({ regions: t.regions })).solve();
  assert.deepEqual(Array.from(a.phi), Array.from(b.phi));
});

test('plain data: a function is refused, naming the kit\'s tabulate(), and tabulate\'s table is the profile src seeds from', () => {
  const f = (x) => 1 + 1e6 * x;
  const plate = { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 }, def = salt({ left: plate, right: plate });
  refused(() => compile({ ...def, regions: [{ ...def.regions[0], c0: { 'Na+': f, 'Cl-': 1 } }] }), /^regions\[0\]\.c0\.Na\+: a function isn't data .*tabulate\(f, \{ x0, x1, n \}\)/);
  const table = tabulate(f, { x0: 0, x1: 1e-6, n: 11 });
  assert.equal(JSON.stringify(table), JSON.stringify({ x: table.x, values: table.values }));
  assert.equal(table.values.at(-1), f(1e-6));
  const cell = compile({ ...def, regions: [{ ...def.regions[0], c0: { 'Na+': table, 'Cl-': table } }] });
  assert.equal(cell.definition.regions[0].c0['Na+'].values.length, 11);
  refused(() => compile({ ...def, materials: { water: { ...def.library[0].materials.water, statistics: [{ type: 'custom', evaluate: () => 0 }] } }, library: undefined, species: def.library[0].species }), /statistics\[0\]\.evaluate: a function isn't data .*compile\(def, \{ extensions \}\)/);
});

// (a material given by two pieces merges where their species are disjoint: api-decisions' K6)
test('a species two pieces list takes its cRef from the one that gives it, in either order; two that differ are refused', () => {
  const metal = { species: [{ name: 'e-', z: -1 }], materials: { Pt: { conductor: { species: 'e-', conductivity: 1e7 } } } };
  const film = (cRef) => ({ species: [{ name: 'e-', z: -1, cRef }], materials: { film: { epsr: 0, species: { 'e-': { D: 1e-9, mu0: 0 } } } } });
  const current = (library) => compile({ T: 298.15, library, regions: [{ name: 'Pt', material: 'Pt', length: 1e-8 }], contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 1e-6 }) } }).solve().terminals.right.current;
  assert.equal(current([metal, film(1000)]), current([film(1000), metal]));
  assert.throws(() => compile({ T: 298.15, library: [film(1000), film(2000)], regions: [{ name: 'a', material: 'film', length: 1e-8 }] }), /given twice, differently/);
});

test('library: pieces merged by name; a species twice differently, or a material twice with a species differently, refused', () => {
  const slow = semiconductor('Si');
  slow.materials.Si.species['e-'].D /= 2;
  assert.ok(compile(pn({ library: [semiconductor('Si'), semiconductor('Si')] })), 'the same one twice is one');
  refused(() => compile(pn({ library: [semiconductor('Si'), slow] })), /^library\[1\]: material 'Si' is given by two pieces \(first in library\[0\]\) that both give 'e-', differently: merged pieces give disjoint species, or the same numbers .*for two different materials, rename one/);
  refused(() => compile(pn({ library: [semiconductor('Si'), { species: [{ name: 'e-', z: 1 }] }] })), /^library\[1\]: species 'e-' is given twice, differently/);
  const dev = compile(pn());
  assert.equal(dev.definition.library, undefined);
  assert.equal(dev.definition.materials.Si.T, 300);
});

test('a capacitor is capacitance: { C, zeroCharge } (D5): src\'s capacitive law exactly; 1.x\'s phi: { type: \'capacitive\' } and a bare zeroCharge refused by name', () => {
  const plate = { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 };
  const two = translate(salt({ left: plate, right: plate })).def1;
  assert.deepEqual(two.contacts.left, { V: 0, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 });
  // (the same model as src's own spelling)
  assert.equal(compile2(two).key, compile2({ ...two, contacts: { left: { V: 0, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 }, right: { V: 0, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 } } }).key);
  refused(() => compile(salt({ left: { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 }, right: plate })), /^contacts\.left\.phi: \{ type: 'capacitive', C \} became capacitance: \{ C, zeroCharge \} in 2\.0/);
  refused(() => compile(salt({ left: { capacitance: { C: 0.2 } }, right: plate })), /^contacts\.left\.capacitance\.zeroCharge: where the capacitor holds zero charge is physics, never defaulted/);
  refused(() => compile(salt({ left: { capacitance: { C: 0.2, zeroCharge: 0, Cs: 1 } }, right: plate })), /^contacts\.left\.capacitance\.Cs: not a key here/);
  refused(() => compile(salt({ left: { zeroCharge: 0, phi: 'pinned' }, right: plate })), /^contacts\.left\.zeroCharge: in 2\.0 a zero charge sits inside what it belongs to/);
  // a pinned law keeps its zero charge in it
  assert.deepEqual(translate(salt({ left: { phi: { type: 'pinned', zeroCharge: 0.1 } }, right: plate })).def1.contacts.left, { phi: { type: 'pinned' }, zeroCharge: 0.1 });
  // a face beside a metal: its zero charge is required, and src's message reads in 2.0's spelling
  const fe = cvCell(), face = fe.interfaces['Pt|water'];
  refused(() => compile({ ...fe, interfaces: { 'Pt|water': { capacitance: { C: 0.2 }, diffuse: face.diffuse, reactions: face.reactions } } }), /^interfaces\["Pt\|water"\]\.capacitance\.zeroCharge: where the capacitor holds zero charge is physics/);
});

test('φ law \'uncharged\' is src\'s \'neutral\'; 1.x\'s \'neutral\' is refused, naming the rename', () => {
  const plate = { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 };
  assert.equal(translate(salt({ left: { phi: 'uncharged' }, right: plate })).def1.contacts.left.phi, 'neutral');
  refused(() => compile(salt({ left: { phi: 'neutral' }, right: plate })), /^contacts\.left\.phi: 'neutral' became 'uncharged' in 2\.0 \(no displacement passes the contact; 'bulk' is the charge-neutral end\)/);
});

test('a bath: each species at its level against its reference (AgAgCl the Fe cell\'s hand offsets, a species, SHE), with 1.x\'s guards', () => {
  const c = 10, comp = { 'K+': 1000, 'Cl-': 1000 + 2 * c + 3e-3, 'Fe3+': 1e-3, 'Fe2+': c };
  const fe = cvCell();
  const def = { ...fe, interfaces: { 'Pt|water': { ...fe.interfaces['Pt|water'], phi: undefined, zeroCharge: undefined, capacitance: { C: 0.2, zeroCharge: fe.interfaces['Pt|water'].zeroCharge } } }, contacts: { left: ohmic({ carriers: ['e-'] }), right: bath(comp, { reference: AgAgCl, V: 0 }) } };
  const right = translate(def).def1.contacts.right, hand = fe.contacts.right;
  assert.equal(right.terminal, 'Cl-');
  for (const [s, l] of Object.entries(hand.species)) assert.ok(Math.abs(right.species[s].offset - l.offset) < 1e-12, `${s}: ${right.species[s].offset} against the fixture's ${l.offset}`);
  // a species as its own reference: Cl⁻ at the terminal's level, the rest by their offsets
  const byCl = translate({ ...def, contacts: { ...def.contacts, right: bath(comp, { reference: 'Cl-', V: 0 }) } }).def1.contacts.right;
  assert.equal(byCl.species['Cl-'].offset, 0);
  assert.ok(Math.abs(byCl.species['K+'].offset - (hand.species['K+'].offset - AgAgCl.offset)) < 1e-12);
  // SHE: H⁺ at the wire's level (offset 0, μ°(H⁺) = 0 at 1 M)
  const acid = translate(salt({ left: bath({ 'H+': 1000, 'Cl-': 1000 }, { reference: SHE, V: 0 }), right: bath({ 'H+': 1000, 'Cl-': 1000 }, { reference: SHE, V: 0 }) }, { library: [aqueous(['H+', 'Cl-'])], regions: [{ name: 'cell', material: 'water', length: 1e-6 }] })).def1.contacts.left;
  assert.equal(acid.species['H+'].offset, 0);
  // the guards
  const lone = (b, extra = {}) => salt({ left: { ...b, ...extra }, right: bath({ 'Na+': 1, 'Cl-': 1 }, { reference: 'Cl-', V: 0 }) });
  refused(() => compile(lone({ bath: { c: { 'Na+': 1, 'Cl-': 1 } } })), /^contacts\.left\.bath\.reference: give the bath's reference, a species \('Cl-'\) or a half-reaction \(AgAgCl\), or 'phi' where it is exact/);
  refused(() => compile(lone(bath({ 'Na+': 1, 'Cl-': 2 }, { reference: 'Cl-' }))), /^contacts\.left\.bath: its composition is not neutral \(net -1 mol\/m³ of charge\): add the counter-ions' share/);
  refused(() => compile(lone(bath({ 'Na+': 1, 'Cl-': 1 }, { reference: 'Cl-' }), { phi: 'pinned' })), /^contacts\.left: a bath is a neutral end \('bulk', the default\), the solution continuing past the contact \('uncharged'\), or a plate at its neutral end's alignment \(phi: \{ type: 'pinned', zeroCharge: 'neutral' \}\)/);
  refused(() => compile(lone(bath({ 'Na+': 1, 'Cl-': 1 }, { reference: 'Na+' }), { capacitance: { C: 1, zeroCharge: 0 } })), /^contacts\.left\.capacitance: a bath is a neutral end/);
  refused(() => compile(lone(bath({ 'Na+': 1, 'Cl-': 1, 'K+': 0.5 }, { reference: 'Cl-' }))), /^contacts\.left\.bath\.c\.K\+: no species 'K\+'/);
  refused(() => compile(lone(bath({ 'Na+': 1, 'Cl-': 1 }, { reference: 'K+' }))), /^contacts\.left\.bath\.reference: "K\+" must be a charged species of the bath \(Na\+, Cl-\), a kit electrode \(AgAgCl, SHE\) or 'phi'/);
});

test('a bath read as φ (D6): allowed where exact (every bath so, one ideal material), refused elsewhere by name', () => {
  const b = (ref) => bath({ 'Na+': 1, 'Cl-': 1 }, { reference: ref, V: 0 });
  assert.equal(compile(salt({ left: b('phi'), right: b('phi') })).terminals.length, 2);
  refused(() => compile(salt({ left: b('phi'), right: b('Cl-') })), /^contacts\.left\.bath\.reference: a bath read as its φ \('phi'\) is a voltage only against another bath read as φ in the same material \(contacts\.right's bath has a reference electrode\)/);
  const two = salt({ left: b('phi'), right: b('phi') }, { library: [aqueous(['Na+', 'Cl-']), aqueous(['Na+', 'Cl-'], { material: 'gel' })], regions: [{ name: 'a', material: 'water', length: 1e-6 }, { name: 'b', material: 'gel', length: 1e-6 }] });
  // one water under two names has one zero of φ: with no dipole between it reads as the one material does
  const slow = compile({ ...two, interfaces: { 'a|b': { dipole: 0 } }, contacts: { ...two.contacts, right: { ...b('phi'), V: 0.1 } } }), joined = compile(salt({ left: b('phi'), right: { ...b('phi'), V: 0.1 } }, { regions: [{ name: 'a', material: 'water', length: 2e-6 }] }));
  const [split, whole] = [slow, joined].map((d) => d.solve().terminals.right.current);
  assert.ok(whole > 0 && Math.abs(split / whole - 1) < 1e-9, `${split} ${whole}`);
  two.library[1].materials.gel.species['Na+'].mu0 = -1000;
  refused(() => compile(two), /a bath read as its φ \('phi'\) is a voltage only against another bath read as φ in the same material \(here 'water' and 'gel'\)/);
  const water = aqueous(['Na+', 'Cl-']);
  const dh = salt({ left: b('phi'), right: b('phi') }, { library: undefined, species: water.species, materials: { water: { ...water.materials.water, statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'] }] } } });
  refused(() => compile(dh), /'phi' is exact only between ideal solutions, and 'water' has a statistics model/);
});

// A port's bath under D6, as a contact's: its reference required; 'phi' (the port's V the outside's φ)
// only where every bath is read so in one material; a species or a kit electrode reads the port's V as
// that electrode in the outside. A salt held by a φ-read bath at 100 mM, a port along it leaking K⁺ and
// Cl⁻ to an outside at 10 mM, at I = 0: read by Cl⁻ (or AgAgCl, the same up to its constant on both
// baths) the port sits (RT/F)·ln 10 above its φ reading, the Cl⁻ electrodes' Nernst difference
test('a port\'s bath (D6): its reference required, \'phi\' only where every bath is, a species or AgAgCl read as that electrode in the outside', () => {
  const inside = { 'K+': 100, 'Cl-': 100 }, outside = { 'K+': 10, 'Cl-': 10 };
  const leaky = (portBath, ref) => ({
    version: 2, T: 298.15, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.957e-9, mu0: 0 }, 'Cl-': { D: 2.032e-9, mu0: 0 } } } },
    regions: [{ name: 'cell', material: 'water', length: 1e-4, c0: inside }],
    contacts: { left: bath(inside, { reference: ref, V: 0 }) },
    ports: { leak: { region: 'cell', window: [0, 1e-4], I: 0, bath: portBath, species: { 'K+': { type: 'conductance', G: 1 }, 'Cl-': { type: 'conductance', G: 1 } } } },
    grid: { hmin: 1e-5, hmax: 1e-5 } });
  refused(() => compile(leaky({ c: outside }, 'phi')), /^ports\.leak\.bath\.reference: give the bath's reference, a species \('Cl-'\) or a half-reaction \(AgAgCl\), or 'phi' where it is exact/);
  refused(() => compile(leaky({ c: outside, reference: 'phi' }, AgAgCl)), /^ports\.leak\.bath\.reference: a bath read as its φ \('phi'\) is a voltage only against another bath read as φ in the same material \(contacts\.left's bath has a reference electrode\)/);
  refused(() => compile(leaky({ c: outside, reference: 'Cl-' }, 'phi')), /^contacts\.left\.bath\.reference: a bath read as its φ \('phi'\) is a voltage only against another bath read as φ in the same material \(ports\.leak's bath has a reference electrode\)/);
  refused(() => compile(leaky({ c: outside, reference: 'Na+' }, 'Cl-')), /^ports\.leak\.bath\.reference: 'Na\+' must be a charged species of the bath \(K\+, Cl-\)/);
  const V = (b, ref) => { const r = compile(leaky(b, ref)).solve(); assert.equal(r.ok, true, r.reason); return r.terminals.leak.V; };
  const phi = V({ c: outside, reference: 'phi' }, 'phi'), nernst = ((GAS_CONSTANT * 298.15) / FARADAY) * Math.log(10);
  assert.ok(Math.abs(phi) < 1e-9, `φ-read, equal leaks: the port at the inside's φ, ${phi}`);
  for (const ref of ['Cl-', AgAgCl]) {
    const v = V({ c: outside, reference: ref }, ref);
    assert.ok(Math.abs(v - phi - nernst) < 1e-9, `${ref.ion ?? ref}: ${v} − ${phi} vs (RT/F)·ln 10 = ${nernst}`);
  }
  // a bath offset moves the port's reading by itself
  assert.ok(Math.abs(V({ c: outside, reference: 'Cl-', offset: 0.01 }, 'Cl-') - phi - nernst + 0.01) < 1e-9, 'offset');
});

test('ports keyed by name, the window in device x; 1.x\'s array and from/to refused; src\'s messages in the port\'s name', () => {
  const p = pore({ from: 1.3e-6, to: 8.7e-6 });
  const { ports, ...rest } = p, { name, from, to, ...port } = ports[0];
  // (the pore is the only region, from x = 0; put a 1 µm region before it and the window moves with it)
  const pre = { ...rest, regions: [{ name: 'skin', material: 'water', length: 1e-6, c0: rest.regions[0].c0 }, ...rest.regions] };
  const t = translate({ ...pre, ports: { electrode: { ...port, window: [1e-6 + from, 1e-6 + to] } } }).def1.ports[0];
  assert.equal(t.name, 'electrode');
  assert.ok(Math.abs(t.from - from) < 1e-18 && Math.abs(t.to - to) < 1e-18, `${t.from}, ${t.to}`);
  refused(() => compile(p), /^ports: in 2\.0 ports are an object keyed by name, like contacts/);
  refused(() => compile({ ...rest, ports: { electrode: { ...port, from, to } } }), /^ports\.electrode\.from: a port's window is window: \[x0, x1\] in device x in 2\.0 \(1\.x's from\/to were metres from its region's left end\)/);
  refused(() => compile({ ...rest, ports: { electrode: { ...port, region: 'cell' } } }), /^ports\.electrode\.region: no region "cell" \(the regions are 'pore'\)/);
  // (a refusal of src's own, its path respelt)
  refused(() => compile({ ...rest, ports: { electrode: { ...port, area: -1 } } }), /^ports\.electrode\.area/);
});

test('light keyed by name; a waveform on a terminal refused as a control of advance(); grade\'s species under grade.species', () => {
  refused(() => compile(pn({ light: [{ material: 'Si', flux: 1e21, alpha: 1e5 }] })), /^light: in 2\.0 light sources are an object keyed by name, like ports/);
  const lit = translate(pn({ light: { sun: { material: 'Si', flux: 1e21, alpha: 1e5 } } })).def1;
  assert.deepEqual(lit.light, [{ name: 'sun', material: 'Si', flux: 1e21, alpha: 1e5 }]);
  refused(() => compile(pn({ contacts: { left: ohmic({ V: 0 }), right: { ...ohmic(), V: triangle({ from: 0, to: 1, period: 1 }) } } })), /^contacts\.right\.V: a waveform is a control in 2\.0, not part of the device: pass it to advance\(\), e\.g\. dev\.advance\(\{ from, by: t, V: \{ right: triangle\(…\) \} \}\)/);
  const prof = { x: [0, 2e-6], values: [0, 1e3] };
  refused(() => compile(pn({ regions: [{ name: 'n', material: 'Si', length: 2e-6, grade: { 'e-': { mu0: prof } } }] })), /^regions\[0\]\.grade\.e-: grade's species moved under grade\.species in 2\.0/);
  const g = translate(pn({ regions: [{ name: 'n', material: 'Si', length: 2e-6, grade: { species: { 'e-': { mu0: prof } }, epsr: { x: [0, 2e-6], values: [11, 12] } } }] })).def1;
  assert.deepEqual(g.regions[0].grade, { 'e-': { mu0: prof }, epsr: { x: [0, 2e-6], values: [11, 12] } });
});

test('data carry their temperature: silicon at 350 K from data asked for at 300 K is refused, naming the call that makes it at T', () => {
  refused(() => compile(pn({ T: 350, library: [semiconductor('Si', { T: 300 })] })), /materials\.Si: its data are for 300 K and the device is at 350 K: make the material at 350 K \(semiconductor\('Si', \{ T: 350/);
  assert.equal(compile(pn({ T: 350, library: [semiconductor('Si', { T: 350 })] })).terminals.length, 2);
});

test('gates (D11): gating required; bath-to-bath scales each midpoint and scale by k = 1 − C·Σλ_D/ε and C by 1/k; an inside on the left flips them; read in the membrane\'s voltage, another axon', () => {
  const def = axonDef(), face = def.interfaces['out|in'];
  const { gating, ...ungated } = face;
  refused(() => compile({ ...def, interfaces: { 'out|in': ungated } }), /^interfaces\["out\|in"\]\.gating: gates read the membrane's voltage, inside less outside: give gating: \{ inside: 'in' or 'out', voltage: 'bath-to-bath'/);
  refused(() => compile({ ...def, interfaces: { 'out|in': { ...face, gating: { inside: 'in', voltage: 'bath' } } } }), /gating\.voltage: the voltage the rates were fitted in, 'bath-to-bath'/);
  // k from the two baths' Debye lengths in the face's ε (an independent sum here)
  const RT = GAS_CONSTANT * def.T, eps = 78.3 * EPS0;
  const lam = (c) => Math.sqrt((eps * RT) / (FARADAY * FARADAY * Object.values(c).reduce((q, x) => q + x, 0)));
  const k = 1 - 0.01 * (lam(def.contacts.left.bath.c) + lam(def.contacts.right.bath.c)) / eps;
  const { def1, gating: g } = translate(def);
  assert.ok(Math.abs(g['out|in'].k - k) < 1e-14, `${g['out|in'].k} against ${k}`);
  const m = def1.interfaces['out|in'];
  assert.ok(Math.abs(m.phi.C - 0.01 / k) < 1e-15);
  assert.ok(Math.abs(m.gates.m.alpha.midpoint - k * face.gates.m.alpha.midpoint) < 1e-15);
  assert.equal(m.gates.m.alpha.rate, face.gates.m.alpha.rate);
  const flipped = translate(axonDef({ mirrored: true })).def1.interfaces['in|out'];
  assert.ok(Math.abs(flipped.gates.h.beta.scale + k * face.gates.h.beta.scale) < 1e-15);
  // read unchanged it rests elsewhere: the draft's −65.338 mV, against −64.996 translated
  const Vm = (r) => (r.terminals.right.V - r.terminals.left.V) * 1e3;
  const asFit = compile(def).solve(), asMembrane = compile(axonDef({ voltage: 'membrane' })).solve();
  assert.ok(Math.abs(Vm(asFit) + 64.996) < 0.001, `${Vm(asFit)}`);
  assert.ok(Math.abs(Vm(asMembrane) + 65.338) < 0.001, `${Vm(asMembrane)}`);
});

// (the cold agent's one weak message: src said "names no face (the faces are )" for a face on a device of one region)
test('a face key that names no face: the faces listed, a device of one region said to have none, the wrong order named', () => {
  const plate = { capacitance: { C: 0.2, zeroCharge: 0 }, V: 0 };
  refused(() => compile(salt({ left: plate, right: plate }, { interfaces: { 'water|water': {} } })), /^interfaces\["water\|water"\]: names no face: a device of one region has no faces \(a face is between two regions, 'A\|B'\)$/);
  refused(() => compile(pn({ interfaces: { 'p|n': {} } })), /^interfaces\["p\|n"\]: names the face 'n\|p' in the wrong order: a face is named left to right, 'n\|p'$/);
  refused(() => compile(pn({ interfaces: { 'n|x': {} } })), /^interfaces\["n\|x"\]: names no face: the faces are 'n\|p'/);
});

test("a pinned φ is a contact's plate, { type: 'pinned', zeroCharge }, and a face's alignment, 'pinned': each other spelling refused naming the one that works", () => {
  // (a bare 'pinned' contact was refused as contacts.left.zeroCharge, a key 2.0 itself refuses; a face's
  // { type: 'pinned' } asked for a zeroCharge and then refused it: the api-final sweep)
  const si = semiconductor('Si', { T: 300 }), ge = semiconductor('Ge', { T: 300 });
  const diode = (left) => ({ T: 300, library: [si], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 1e-2 }], contacts: { left, right: ohmic({ V: 0 }) } });
  assert.throws(() => compile(diode({ ...ohmic({ V: 0 }), phi: 'pinned' })), { name: 'DefinitionError', message: /^contacts\.left\.phi: a plate says where it holds no charge, phi: \{ type: 'pinned', zeroCharge \}/ });
  compile(diode({ ...ohmic({ V: 0 }), phi: { type: 'pinned', zeroCharge: 'neutral' } }));
  const hetero = (face) => ({ T: 300, library: [si, ge], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 1e-2 }, { name: 'p', material: 'Ge', length: 1e-6, acceptors: 1e-2 }], interfaces: { 'n|p': face }, contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  for (const phi of [{ type: 'pinned' }, { type: 'pinned', zeroCharge: 0 }]) {
    assert.throws(() => compile(hetero({ phi, dipole: 0.1 })), { name: 'DefinitionError', message: /^interfaces\["n\|p"\]\.phi: a face's pinned φ is phi: 'pinned'/ }, JSON.stringify(phi));
  }
  compile(hetero({ phi: 'pinned', dipole: 0.1 }));
});

test('a refusal from inside the core names the path the definition wrote: a graded species under grade.species, a name written literally', () => {
  const L = 1e-6;
  const film = (over) => ({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'film', material: 'Si', length: L }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, grid: { hmin: 20e-9, hmax: 100e-9 }, ...over });
  const graded = film();
  graded.regions[0].grade = { species: { 'e-': { D: { x: [0, L], values: [1e-5, -1] } } } };
  refused(() => compile(graded), /^regions\[0\]\.grade\.species\.e-\.D\.values\[1\] must be a diffusion coefficient > 0/);
  // (a name holding '$&' or '$1' is text, not a replacement pattern)
  assert.doesNotThrow(() => compile(film({ light: { '$&': { material: 'Si', rate: 1 } } })));
  refused(() => compile(film({ light: { '$&': { material: 'Si', rate: -1 } } })), /^light\.\$&\.rate \(mol\/\(m³·s\), 0 is dark\) must be a number ≥ 0, got -1$/);
  refused(() => compile(film({ light: { '$1': { material: 'Si', rate: -1 } } })), /^light\.\$1\.rate /);
});

test('the electron and the hole are known where a material names them, and a dipole of 0 at a metal\'s face is none', () => {
  const cell = (species, face = {}) => ({
    T: 298.15,
    library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 })],
    ...(species && { species }),
    materials: { Ag: { conductor: { species: 'e-', conductivity: 6.3e7 } } },
    regions: [{ name: 'metal', material: 'Ag', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-5, c0: { 'Ag+': 100, 'NO3-': 100 } }],
    interfaces: { 'metal|sol': { phi: 'uncharged', reactions: [{ ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0: 1e-3 }], ...face } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.7 }), right: bath({ 'Ag+': 100, 'NO3-': 100 }, { reference: 'phi', V: 0 }) },
  });
  const I = (def) => { const r = compile(def).solve(); assert.ok(r.ok, r.reason); return r.terminals.left.current; };
  const listed = I(cell([{ name: 'e-', z: -1 }]));
  assert.ok(listed !== 0);
  assert.equal(I(cell()), listed);
  assert.equal(I(cell(undefined, { dipole: 0 })), listed);
  assert.throws(() => compile(cell(undefined, { dipole: 0.1 })), /dipole: a conductor has no φ/);
  // (any other name is still the definition's to give)
  assert.throws(() => compile({ ...cell(), materials: { Ag: { conductor: { species: 'e', conductivity: 1 } } } }), /conductor\.species: unknown species/);
});

test('a trace given no counter-ion\'s share doesn\'t unbalance a bath or a c0: the most abundant ion takes it, to 1e-5 of the charge and no more', () => {
  const junction = (d) => {
    const a = { 'Na+': 100 + d, 'K+': 1e-6, 'Cl-': 100 }, b = { 'Na+': 1e-6, 'K+': 100, 'Cl-': 100 + d };
    return { T: 298.15, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'a', material: 'water', length: 1e-5, c0: a }, { name: 'b', material: 'water', length: 1e-5, c0: b }],
      contacts: { left: bath(a, { reference: 'phi', V: 0 }), right: bath(b, { reference: 'phi', I: 0 }) } };
  };
  const exact = compile(junction(-1e-6 + 1e-6)), at = (dev, f) => { const r = f(dev); assert.ok(r.ok, r.reason); return r.terminals.right.V; };
  const given = junction(5e-4), before = JSON.stringify(given), dev = compile(given);
  assert.equal(JSON.stringify(given), before, 'the definition given is left as it was');
  for (const f of [(d) => d.solve(), (d) => d.advance({ by: 1e-3 })]) assert.ok(Math.abs(at(dev, f) - at(exact, f)) < 3e-7);
  refused(() => compile(junction(5e-3)), /^contacts\.left\.bath: its composition is not neutral/);
});

test('cold.sealed is for a charge the definition leaves unsaid: a plate let go of, not a battery at rest, whose charge its c0 gives', () => {
  const E = 4, cMax = 63104, R = 5e-6;
  const particle = () => compile({ // (docs/templates-electrochemistry.md's, its curve an ideal solution's)
    T: 298.15, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 4e-15, mu0: -E * FARADAY, cMax, g: 0 } } } },
    geometry: { type: 'spherical', r0: 0 }, regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: 0.5 * cMax } }],
    contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
    ports: { electrolyte: { region: 'particle', window: [R - 1e-8, R], terminal: 'Li+', area: 1e8, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 7e-5 }] } },
    grid: { hmin: R / 200, hmax: R / 20 },
  }).solve();
  const r = particle();
  assert.ok(r.ok, r.reason);
  assert.ok(Math.abs(r.terminals.right.V - r.terminals.electrolyte.V - E) < 1e-6);
  assert.deepEqual(r.warnings.map((w) => w.code), []);
});

test('and it speaks for every charge no c0 gives, on a metal\'s plate as on a contact\'s, whichever end is let go; not for a couple\'s wire', () => {
  const salt = { 'Na+': 100, 'Cl-': 100 }, couple = { 'H+': 1000, 'Cl-': 1050, 'Fe3+': 10, 'Fe2+': 10 }, rx = { reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] }, off = { I: 0 }, on = { V: 0 };
  const Pt = (name) => ({ name, material: 'Pt', length: 1e-6 }), face = (zeroCharge, more) => ({ capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.3 }, ...more }), e = (drive) => ohmic({ carriers: ['e-'], ...drive });
  const cell = (c0, first, second, left, right) => compile({ T: 298.15, library: [aqueous(Object.keys(c0), { epsr: 0 }), metal('Pt')], regions: [Pt('a'), { name: 'w', material: 'water', length: 1e-5, c0 }, ...(second ? [Pt('b')] : [])],
    interfaces: { 'a|w': first, ...(second && { 'w|b': second }) }, contacts: { left: e(left), right: second ? e(right) : bath(c0, { reference: 'phi', ...right }) } });
  // (the voltage of uncharged plates: their potentials of zero charge, one less the other)
  for (const [name, dev, V, said] of [
    ['a wire', cell(salt, face(0.1), null, off, on), 0.1, 'left'], ['its bath', cell(salt, face(0.1), null, on, off), 0.1, 'right'], ['two wires', cell(salt, face(0.1), face(-0.2), off, on), 0.3, 'left'],
    ['a couple\'s wire beside one that only stores', cell(couple, face(0.1, rx), face(-0.2), off, on), null, 'left'],
    ['a couple\'s wire', cell(couple, face(0.1, rx), null, off, on), null, null], ['the couple\'s bath', cell(couple, face(0.1, rx), null, on, off), null, null], ['a couple between its two wires', cell(couple, face(0.1, rx), face(-0.2, rx), off, on), 0, null],
  ]) for (const verb of name === 'two wires' || name === 'a couple\'s wire' ? ['solve', 'advance'] : ['solve']) {
    const r = verb === 'solve' ? dev.solve() : dev.advance({ by: 1e-9, promise: false });
    assert.ok(r.ok, `${name}: ${r.reason}`);
    assert.deepEqual(r.warnings.filter((w) => w.code === 'cold.sealed').flatMap((w) => w.terminals), said ? [said] : [], `${name}, ${verb}`);
    if (V !== null && verb === 'solve') assert.ok(Math.abs(r.terminals.left.V - r.terminals.right.V - V) < 1e-6, `${name}: ${r.terminals.left.V - r.terminals.right.V} V for ${V}`);
  }
});

test('two pieces of one material may give a species twice with the same numbers', () => {
  const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 }), water = lib.materials.water;
  const build = (extra) => compile({
    T: 298.15, library: [lib], species: [{ name: 'S', z: 0, cRef: 1 }], materials: { water: { ...water, species: { ...water.species, S: { D: 1e-9, mu0: 0 }, ...extra } } },
    regions: [{ name: 'w', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1, S: 1 } }], contacts: { left: ohmic({ carriers: ['Na+'], V: 0 }) },
  });
  assert.equal(build().definition.regions.length, 1);
  const fermi = semiconductor('Si'); fermi.materials.Si.statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];
  assert.equal(compile({ T: 300, library: [fermi, fermi], regions: [{ name: 'p', material: 'Si', length: 1e-7, acceptors: 1 }], contacts: { left: ohmic({ V: 0 }) } }).definition.materials.Si.statistics[0].species.length, 2);
  assert.throws(() => build({ 'Na+': { D: 5e-9, mu0: 0 } }), /that both give 'Na\+', differently/);
});

test("an add-on's note on where its numbers came from stands beside the kit's own, and the kit's changes no model", () => {
  const c = { 'K+': 1, 'Cl-': 1 }, end = bath({ ...c, X: 1 }, { reference: 'phi', V: 0 }), water = aqueous(Object.keys(c), { epsr: 0 });
  const add = (data) => ({ species: [{ name: 'X', z: 0, cRef: 1 }], materials: { water: { data, epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } } });
  const def = (library) => ({ T: 310, library, regions: [{ name: 'w', material: 'water', length: 1e-5, c0: { ...c, X: 1 } }], contacts: { left: end, right: end } });
  for (const library of [[water, add({ source: 'measured' })], [add({ source: 'measured' }), water]]) {
    const dev = compile(def(library)), { data, T } = dev.definition.materials.water;
    assert.deepEqual(data, { source: 'measured', solvent: 'water', T: 'device', own: 'epsr, species/X/D' });
    assert.equal(T, 310);
    assert.equal(dev.edit({ T: 300 }).definition.materials.water.T, 300, 'it still follows the device');
  }
  // a number written by hand stays, though it equals the table's; a T given to one piece is the material's, in either order
  const K = water.materials.water.species['K+'], chloride = aqueous(['Cl-'], { epsr: 0 }), byHand = { species: [{ name: 'K+', z: 1, cRef: 1000 }], materials: { water: { data: { source: 'measured' }, species: { 'K+': { ...K } } } } };
  for (const library of [[chloride, byHand, add()], [add(), byHand, chloride]]) {
    const { species } = compile({ ...def(library), T: 298.15 }).edit({ T: 310 }).definition.materials.water;
    assert.equal(species['K+'].D, K.D);
    assert.ok(species['Cl-'].D > 1.2 * chloride.materials.water.species['Cl-'].D);
  }
  const fixed = semiconductor('Si', { T: 300 }), free = semiconductor('Si');
  for (const library of [[fixed, free], [free, fixed]]) assert.deepEqual(compile({ T: 300, library, regions: [{ name: 'n', material: 'Si', length: 1e-7, donors: 1 }], contacts: { left: ohmic({ V: 0 }) } }).definition.materials.Si.data, { semiconductor: 'Si' });
  assert.throws(() => compile(def([add({ source: 'a' }), water, add({ source: 'b' })])), /that differ in data/);
  const plain = compile(def([water, add(undefined)])), { library: _, ...bare } = plain.definition;
  delete bare.materials.water.data;
  assert.equal(compile(bare).solve().state.modelKey, plain.solve().state.modelKey);
});
