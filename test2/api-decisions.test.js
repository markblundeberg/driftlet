// The maintainer's decisions on what the docs ports found awkward in 2.0's API (api-awkward's design
// questions, 4 Dec 2026), built: one test per decision, named for what a user sees.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import * as kit from '../src2/kit.js';
import { translate } from '../src2/api-definition.js';

// A port in an ε = 0 electrolyte, its plate a capacitor (C 0.3 F/m²) with or without a reaction
// through it, driven at a held current: its V is an unknown, so its current is its source's.
const portCell = (reactions) => {
  const L = 1e-5;
  return compile({
    T: 300,
    species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'M+', z: 1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283000 }, 'Cl-': { D: 2.03e-9, mu0: -131000 }, 'M+': { D: 1e-9, mu0: 70000 } } } },
    regions: [{ name: 'r0', material: 'water', length: L, c0: { 'K+': 30, 'M+': 50, 'Cl-': 80 } }, { name: 'r1', material: 'water', length: L, c0: { 'K+': 20, 'M+': 60, 'Cl-': 80 } }],
    interfaces: { 'r0|r1': { phi: 'uncharged', species: {} } },
    contacts: { left: { bath: { c: { 'K+': 20, 'Cl-': 20 }, reference: 'Cl-', sealed: ['M+'] }, V: 0 }, right: { phi: 'uncharged' } },
    ports: { el: { region: 'r1', window: [L, 2 * L], terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 }, ...(reactions && { reactions }) } },
    grid: { hmin: 4e-7, hmax: 3e-6 },
  });
};

test('D11: a terminal read from its source reports its true split, a capacitor port at a held current all displacement (it read conduction = current, displacement 0, beside its ledger\'s displacement)', () => {
  // a bare plate (api-awkward's scratch/d11.js): nothing passes it but its charge, so I = dQ/dt
  // exactly, displacement = I
  const { aqueous, bath, AgAgCl } = kit;
  const plate = compile({ T: 298.15, library: [aqueous(['Fe2+', 'Na+', 'Cl-', 'OH-', 'H+'], { epsr: 0 })], regions: [{ name: 'film', material: 'water', length: 1e-3 }],
    contacts: { left: bath({ 'Fe2+': 1e-3, 'Na+': 100, 'Cl-': 100.002, 'OH-': 1e-4, 'H+': 1e-4 }, { reference: AgAgCl, V: 0 }) },
    ports: { plate: { region: 'film', terminal: 'Cl-', V: 0, area: 1e4, capacitance: { C: 0.2, zeroCharge: -1.4 } } } });
  const a = plate.advance({ by: 1e-3, I: { plate: 1 } });
  assert.ok(a.ok, a.reason);
  const T = a.terminals.plate;
  assert.equal(T.current, 1);
  assert.ok(Math.abs(T.displacement - 1) <= 1e-12, `displacement ${T.displacement}`);
  assert.ok(Math.abs(T.conduction) <= 1e-12, `conduction ${T.conduction}`);
  assert.ok(Math.abs(T.ledger.displacement - 1) <= 1e-12, `ledger ${T.ledger.displacement}`);
  // with a reaction through the plate both parts are there, conduction its rate, displacement the
  // charge's rate: a second route, dQ/dt by a central difference of the plate's charge over ±1e-4 of t
  const both = portCell([{ equation: 'M+ + e- = M(s)', fixed: { 'M(s)': 0 }, k0: 2e-8, alpha: 0.5 }]), still = both.solve();
  assert.ok(still.ok, still.reason);
  for (const t of [1e-4, 1e-3]) {
    const opts = { I: { el: 1e-3 }, rtol: 1e-7 }, d = 1e-4 * t;
    const r = both.advance({ from: still, by: t, ...opts }), before = both.advance({ from: still, by: t - d, ...opts }), later = both.advance({ from: r, by: d, ...opts });
    for (const x of [r, later, before]) assert.ok(x.ok, x.reason);
    const S = r.terminals.el, dQdt = (later.terminals.el.charge - before.terminals.el.charge) / (2 * d);
    assert.ok(S.conduction > 1e-9 && S.displacement > 0.99e-3, `t ${t}: conduction ${S.conduction}, displacement ${S.displacement}`);
    assert.ok(Math.abs(S.conduction + S.displacement - S.current) <= 1e-15, `t ${t}: the parts sum to the current`);
    assert.ok(Math.abs(S.displacement - dQdt) <= 1e-6 * 1e-3, `t ${t}: displacement ${S.displacement}, dQ/dt ${dQdt}`);
    // (the step's ledger closes the same identity at the step's end)
    assert.ok(Math.abs(S.displacement - S.ledger.displacement) <= 1e-9 * 1e-3, `t ${t}: ledger ${S.ledger.displacement}`);
  }
});

test('K1: ohmic({ V, phi }) takes the φ law, the pinned plate beside a trap in one call; compile never picks the plate itself, and its refusal names this spelling', async () => {
  const { units } = await import('../src2/index.js');
  const { ohmic, semiconductor, trap, trapC0 } = kit;
  const ND = units.perCm3(1e17), NA = units.perCm3(1e16);
  const t = trap(semiconductor('Si'), { density: units.perCm3(1e15), tauN: 1e-6, tauP: 1e-6 });
  const diode = (contact) => compile({ T: 300, library: [t.library],
    regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: ND, c0: trapC0(t, { donors: ND }) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: NA, c0: trapC0(t, { acceptors: NA }) }],
    contacts: { left: contact(0), right: contact(0.3) }, bulkReactions: t.bulkReactions, grid: { hmin: 1e-9, hmax: 20e-9 } });
  // 'bulk' can't hold an end beside a trap's states: refused, naming the plate in the kit's spelling
  assert.throws(() => diode((V) => ohmic({ V })), (e) => e.name === 'DefinitionError' &&
    /^contacts\.left\.phi: 'bulk' holds the end of 'n' .*'X-' is blocked .*in the kit, ohmic\(\{ V, phi: \{ type: 'pinned', zeroCharge: 'neutral' \} \}\)/.test(e.message));
  const plate = { type: 'pinned', zeroCharge: 'neutral' };
  const one = diode((V) => ohmic({ V, phi: plate })).solve(), spread = diode((V) => ({ ...ohmic({ V }), phi: plate })).solve();
  assert.ok(one.ok, one.reason);
  // the same contact as the spread form, to the bit (1.0445 A/m² at 0.3 V)
  assert.equal(one.terminals.right.current, spread.terminals.right.current);
  assert.ok(Math.abs(one.terminals.right.current - 1.0445) < 1e-4, `${one.terminals.right.current}`);
  // the kit passes phi through as given (a copy), and a φ law the contact doesn't take is refused in the API's words
  assert.deepEqual(ohmic({ V: 0, phi: plate }).phi, plate);
  assert.notEqual(ohmic({ V: 0, phi: plate }).phi, plate);
  assert.equal(ohmic({ V: 0 }).phi, 'bulk');
  assert.throws(() => ohmic({ V: 0, phi: 3 }), (e) => e.name === 'KitError' && /^ohmic: phi is the contact's φ law/.test(e.message));
  assert.throws(() => diode((V) => ohmic({ V, phi: 'floppy' })), (e) => e.name === 'DefinitionError' &&
    /^contacts\.left\.phi: a contact's φ law is 'bulk' .*'uncharged' .*phi: \{ type: 'pinned', zeroCharge \}.*Got "floppy"/.test(e.message));
});

test('D13: inner takes the side\'s region name, inner: { sol: … } the same plane as inner: { right: … }, its messages saying it back as written; readouts keep left/right', () => {
  const { aqueous, metal, ohmic, bath } = kit;
  const def = (inner, names = ['Pt', 'sol']) => ({ T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: names[0], material: 'Pt', length: 1e-6 }, { name: names[1], material: 'water', length: 1e-4, grid: { hmin: 5e-9, hmax: 5e-6 } }],
    interfaces: { [names.join('|')]: { capacitance: { C: 0.2, zeroCharge: -1.2 }, diffuse: { epsr: 78.4 }, inner } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.1 }), right: bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }) } });
  const plane = { C: 0.8, adsorbates: { 'Cl-': { mu0: -6000, sites: 1e-6, g: 2, k: 1e3 } } };
  const [bySide, byName] = [{ right: plane }, { sol: plane }].map((inner) => compile(def(inner)).solve());
  assert.ok(byName.ok, byName.reason);
  // one device: the adsorbate's coverage to the bit, read under right's key as ever
  const face = (r) => r.interfaces['Pt|sol'];
  assert.ok(face(byName).adsorbates !== undefined && Object.keys(face(byName).adsorbates).length > 0, JSON.stringify(Object.keys(face(byName))));
  assert.deepEqual(face(byName).adsorbates, face(bySide).adsorbates);
  assert.deepEqual(face(byName).planes, face(bySide).planes);
  // a refusal inside it names the key as written
  assert.throws(() => compile(def({ sol: { C: 1 } })), (e) => e.name === 'DefinitionError' && /interfaces\["Pt\|sol"\]\.inner\.sol\.adsorbates must map a species/.test(e.message) && !/inner\.right/.test(e.message));
  // a key naming neither side, a side named twice, and a region named for the other side
  assert.throws(() => compile(def({ water: plane })), (e) => e.name === 'DefinitionError' && /\.inner\.water: an inner plane is keyed by its side, 'Pt' or 'left' \(the region on the left\), 'sol' or 'right'/.test(e.message));
  assert.throws(() => compile(def({ right: plane, sol: plane })), (e) => /\.inner: names the right side twice, as 'right' and 'sol'/.test(e.message));
  assert.throws(() => compile(def({ right: plane }, ['right', 'sol'])), (e) => /\.inner\.right: 'right' is a side and also the region on the left \('right'\), so it can't be read; rename the region/.test(e.message));
  // (a region named for its own side is read either way)
  const same = compile(def({ right: plane }, ['Pt', 'right'])).solve();
  assert.ok(same.ok, same.reason);
});

test('D15: a V→I switch the call names (a current pulse from a held transient) warns nothing; a carry onto a new device still says carry.restart', async () => {
  const { units } = await import('../src2/index.js');
  const { ohmic, semiconductor } = kit;
  const def = { T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 1e-9, hmax: 20e-9 } };
  const dev = compile(def), rest = dev.solve();
  // a state with step history: 1 ns after a step to 0.3 V
  const moving = dev.advance({ from: rest, by: 1e-9, V: { right: 0.3 } });
  assert.ok(moving.ok && moving.state.history?.step !== undefined, moving.reason);
  const pulse = dev.advance({ from: moving, by: 1e-9, I: { right: moving.terminals.right.current } });
  assert.ok(pulse.ok, pulse.reason);
  assert.deepEqual(pulse.warnings.map((w) => w.code), []);
  // and back, I→V
  const back = dev.advance({ from: pulse, by: 1e-9, V: { right: 0.3 } });
  assert.ok(back.ok, back.reason);
  assert.deepEqual(back.warnings.map((w) => w.code), []);
  // onto a regrid, the history isn't carried and that is said
  const fine = dev.regrid({ hmin: 1e-9, hmax: 10e-9 });
  const carried = fine.carry(moving);
  assert.equal(carried.restarted, true);
  assert.ok(carried.warnings.some((w) => w.code === 'carry.restart' && /onto a new device/.test(w.message)));
});

// a 1 µm + 1 µm silicon p-n diode (api-examples'), ohmic both ends
const diodeDef = async (o = {}) => {
  const { units } = await import('../src2/index.js');
  const { ohmic, semiconductor } = kit;
  return { T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 1e-9, hmax: 20e-9 }, ...o };
};

test('K3: a trace\'s row 0 is the call\'s start t0⁺, always: after a jump V the new drive\'s, passed the impulse whole, the current the state\'s reading there (never 0, also under promise: false); a chain\'s joint drawn between one call\'s end and the next\'s row 0', async () => {
  const dev = compile(await diodeDef()), rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  // a step to 0.3 V at the call's start: row 0 is t0⁺, the jump's projection, as a call of no duration returns it
  const a = dev.advance({ from: rest, by: 5e-9, V: { right: 0.3 }, record: { every: 1e-9 } });
  const jump = dev.advance({ from: rest, by: 0, V: { right: 0.3 } });
  assert.ok(a.ok && jump.ok, `${a.reason} ${jump.reason}`);
  const A = a.trace.terminals.right;
  assert.deepEqual(a.trace.t.slice(0, 2), [0, 1e-9]);
  assert.equal(a.trace.t.length, 6);
  assert.equal(A.V[0], 0.3, 'the new drive\'s V');
  assert.equal(A.passed[0], a.trace.impulses[0].terminals.right.charge, 'the impulse whole');
  assert.ok(A.passed[0] !== 0);
  assert.ok(Math.abs(A.current[0] - jump.terminals.right.current) <= 1e-12 * Math.abs(jump.terminals.right.current), `${A.current[0]} against the jump's own ${jump.terminals.right.current}`);
  // (its estimate the carried error's reading there, no resolution: no step)
  assert.ok(Number.isFinite(A.currentError[0]) && Number.isNaN(A.currentResolution[0]) && A.currentScale[0] > 0);
  // a chain: the next call's row 0 is this call's end, the same state, its reading the same (no jump: passed 0)
  const b = dev.advance({ from: a, by: 5e-9, record: { every: 1e-9 } });
  assert.ok(b.ok, b.reason);
  const B = b.trace.terminals.right;
  assert.equal(b.trace.t[0], a.time);
  assert.equal(B.passed[0], 0);
  assert.equal(B.V[0], A.V.at(-1));
  assert.ok(Math.abs(B.current[0] - A.current.at(-1)) <= 1e-9 * Math.abs(A.current.at(-1)), `${B.current[0]} against ${A.current.at(-1)}`);
  // and where the joint jumps (back to 0 V), it is drawn between the end and row 0
  const c = dev.advance({ from: a, by: 5e-9, V: { right: 0 }, record: { every: 1e-9 } });
  assert.ok(c.ok, c.reason);
  assert.equal(c.trace.t[0], a.time);
  assert.equal(c.trace.terminals.right.V[0], 0);
  assert.ok(Math.sign(c.trace.terminals.right.current[0]) !== Math.sign(A.current.at(-1)), 'the current reversed at the jump');
  // promise: false, where no step ledger exists at t0: the state's reading, as the promised call's
  const off = dev.advance({ from: a, by: 5e-9, record: { every: 1e-9 }, promise: false });
  assert.ok(off.ok, off.reason);
  assert.ok(off.trace.terminals.right.current[0] !== 0 && Math.abs(off.trace.terminals.right.current[0] - B.current[0]) <= 1e-9 * Math.abs(B.current[0]), `${off.trace.terminals.right.current[0]} against ${B.current[0]}`);
  // a cold advance's row 0 is its cold start; a call of no duration's trace is that one row
  const cold = dev.advance({ by: 2e-9, record: { every: 1e-9 } });
  assert.ok(cold.ok, cold.reason);
  assert.deepEqual(cold.trace.t, [0, 1e-9, 2e-9]);
  assert.ok(Number.isFinite(cold.trace.terminals.right.current[0]));
  const none = dev.advance({ from: rest, by: 0, V: { right: 0.3 }, record: { every: 1e-9 } });
  assert.deepEqual(none.trace.t, [0]);
  assert.equal(none.trace.terminals.right.current[0], jump.terminals.right.current);
  // row 0 isn't judged as a landing: a state carried in at rtol 1e-2, continued at 1e-7, carries an error
  // 576× its new scale at t0 that the steps take out (the end 0.005× it, no rerun); judged there, it refused
  const loose = dev.advance({ from: rest, by: 2e-10, V: { right: 0.3 }, rtol: 1e-2 });
  const tight = dev.advance({ from: loose, by: 1e-9, rtol: 1e-7, record: { every: 5e-10 } });
  assert.ok(loose.ok && tight.ok, `${loose.reason} ${tight.reason}`);
  const R = tight.trace.terminals.right;
  assert.ok(Math.abs(R.currentError[0]) > 100 * R.currentScale[0] && tight.diagnostics.rerun === undefined && tight.diagnostics.currentPromise.ratio < 1, `row 0 ${R.currentError[0]} against ${R.currentScale[0]}; ${JSON.stringify(tight.diagnostics.currentPromise)}`);
  // record.times still takes times after t0 only (t0 is row 0 anyway); from: undefined still refused
  const at0 = dev.advance({ from: rest, by: 1e-9, record: { times: [0] } });
  assert.ok(!at0.ok && /record\.times: each time is after the call's start/.test(at0.reason), at0.reason);
  assert.throws(() => dev.advance({ from: undefined, by: 1e-9 }), (e) => e.name === 'CallError');
});

test('D8: r.light[name] reads what each source generates, { rate per node, total }, read as bulkReactions are: a beam\'s total Φ(1 − e^{−αd}) on any grid, a lamp\'s rate its own inside its window', async () => {
  const Phi = 1e-3, alpha = 2e6, d = 2e-6;
  const dev = compile(await diodeDef({ light: { sun: { material: 'Si', flux: Phi, alpha }, lamp: { material: 'Si', rate: 10, from: 0.9e-6, to: 1.1e-6 } } }));
  const r = dev.solve({ V: { right: 0 } });
  assert.ok(r.ok, r.reason);
  assert.deepEqual(Object.keys(r.light), ['sun', 'lamp']);
  const exact = Phi * -Math.expm1(-alpha * d);
  assert.ok(Math.abs(r.light.sun.total / exact - 1) < 1e-12, `the beam makes ${r.light.sun.total} mol/(m²·s), Φ(1 − e^{−αd}) ${exact}`);
  assert.ok(Math.abs(r.light.lamp.total / (10 * 0.2e-6) - 1) < 1e-12, `the lamp makes ${r.light.lamp.total}, rate·width ${10 * 0.2e-6}`);
  const x = r.x, lamp = r.light.lamp.rate, sun = r.light.sun.rate;
  assert.equal(lamp.length, x.length);
  for (let g = 1; g < x.length - 1; g++) {
    const lo = (x[g - 1] + x[g]) / 2, hi = (x[g] + x[g + 1]) / 2;
    if (lo >= 0.9e-6 && hi <= 1.1e-6) assert.ok(Math.abs(lamp[g] - 10) < 1e-9, `node ${g}: ${lamp[g]}`);
    if (hi <= 0.9e-6 || lo >= 1.1e-6) assert.equal(lamp[g], 0, `node ${g}, outside the window`);
  }
  // (the beam's rate per node is its box's share over its volume: Φα·e^{−αx} at a node, to the box's curvature)
  const g = x.findIndex((v) => v > 0.5e-6);
  assert.ok(Math.abs(sun[g] / (Phi * alpha * Math.exp(-alpha * x[g])) - 1) < 1e-2, `node ${g}: ${sun[g]}`);
  // an unlit device reads {}
  assert.deepEqual(compile(await diodeDef()).solve().light, {});
});

test('4b: r.electrodes is keyed by face name, as interfaces, ports and terminals are; an index read throws the name', () => {
  const { aqueous, metal, ohmic, bath, AgAgCl } = kit;
  const r = compile({ T: 298.15, library: [aqueous(['Fe3+', 'Fe2+', 'K+', 'Cl-', 'H+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-4, grid: { hmin: 1e-8, hmax: 5e-6 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge: -0.3 }, diffuse: { epsr: 78.4 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.1 }), right: bath({ 'Fe3+': 1, 'Fe2+': 1, 'K+': 100, 'H+': 1, 'Cl-': 106 }, { reference: AgAgCl, V: 0 }) } }).solve();
  assert.ok(r.ok, r.reason);
  assert.deepEqual(Object.keys(r.electrodes), ['Pt|sol']);
  const e = r.electrodes['Pt|sol'];
  assert.ok(Number.isFinite(e.charge) && e.name === 'Pt|sol');
  assert.throws(() => r.electrodes[0], (err) => err.name === 'ResultError' && /^r\.electrodes\[0\] became r\.electrodes\[name\] in 2\.0, by the face's name 'A\|B' \(here r\.electrodes\["Pt\|sol"\]\)/.test(err.message));
});

test('K6: library merges two pieces of one material when their species are disjoint, a field on both equal; what the merge would leave wrong is refused by name', () => {
  const { aqueous, bath } = kit;
  const H2 = { species: [{ name: 'H2', z: 0, cRef: 1 }], materials: { water: { species: { H2: { D: 5e-9, mu0: 17.6e3 } } } } };
  const def = (library) => ({ T: 298.15, library, regions: [{ name: 'w', material: 'water', length: 1e-5 }],
    contacts: { left: bath({ 'H+': 100, 'Cl-': 100, H2: 0.5 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 1e-6, hmax: 1e-6 } });
  // the hand-made merge, the reference
  const base = aqueous(['H+', 'Cl-'], { epsr: 0 }), hand = { species: [...base.species, ...H2.species], materials: { water: { ...base.materials.water, species: { ...base.materials.water.species, ...H2.materials.water.species } } } };
  const merged = compile(def([aqueous(['H+', 'Cl-'], { epsr: 0 }), H2])).solve(), ref = compile(def([hand])).solve();
  assert.ok(merged.ok, merged.reason);
  assert.deepEqual(merged.c, ref.c);
  assert.deepEqual(merged.mu, ref.mu);
  // a field the add-on states is equal to the base's, or refused
  const at = (o) => ({ ...H2, materials: { water: { ...H2.materials.water, ...o } } });
  assert.ok(compile(def([aqueous(['H+', 'Cl-'], { epsr: 0 }), at({ epsr: 0 })])).solve().ok);
  assert.throws(() => compile(def([aqueous(['H+', 'Cl-'], { epsr: 0 }), at({ epsr: 78.4 })])), (e) => e.name === 'DefinitionError' &&
    /^library\[1\]: material 'water' is given by two pieces \(first in library\[0\]\) that differ in epsr \(0 in library\[0\], 78\.4 here\)/.test(e.message));
  // species given by both pieces
  assert.throws(() => compile(def([aqueous(['H+', 'Cl-'], { epsr: 0 }), aqueous(['Cl-'], { epsr: 0 })])), (e) => /^library\[1\]: material 'water' is given by two pieces \(first in library\[0\]\) that both give 'Cl-': merged pieces give disjoint species/.test(e.message));
  // into Maxwell–Stefan: refused without the new pairs
  const ms = { species: [{ name: 'A', z: 0, cRef: 1 }, { name: 'B', z: 0, cRef: 1 }], materials: { gas: { epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: { closure: { total: 40 }, D: { 'A|B': 2e-5 } } } } };
  const msDef = (library) => ({ T: 300, library, regions: [{ name: 'g', material: 'gas', length: 1e-3, c0: { A: 20, C: 1e-6 } }] });
  const C = (o) => ({ species: [{ name: 'C', z: 0, cRef: 1 }], materials: { gas: { species: { C: { mu0: 0 } }, ...o } } });
  assert.throws(() => compile(msDef([ms, C()])), (e) => /^library\[1\]: material 'gas' is given by two pieces .*carries maxwellStefan, whose pairs would leave 'C' out: give the add-on maxwellStefan: \{ D: \{ 'C\|A': Đ, … \} \}/.test(e.message));
  // with them, merged: the same mixture as written whole
  const withPairs = compile(msDef([ms, C({ maxwellStefan: { D: { 'A|C': 1e-5, 'B|C': 3e-5 } } })])).definition.materials.gas.maxwellStefan;
  assert.deepEqual(withPairs, { closure: { total: 40 }, D: { 'A|B': 2e-5, 'A|C': 1e-5, 'B|C': 3e-5 } });
  // a charged species into non-ideal statistics: refused unless the add-on states its statistics
  const dh = aqueous(['Na+', 'Cl-']);
  dh.materials.water.statistics = [{ type: 'debye-huckel', species: ['Na+', 'Cl-'] }];
  const K = (o) => ({ species: [{ name: 'K+', z: 1, cRef: 1000 }], materials: { water: { species: { 'K+': { D: 1.96e-9, mu0: -283e3 } }, ...o } } });
  // (read where the merge is, translate: a Debye–Hückel water beside a bath is planned, not built)
  const dhDef = (library) => ({ T: 298.15, library, regions: [{ name: 'w', material: 'water', length: 1e-5, c0: { 'Na+': 10, 'K+': 10, 'Cl-': 20 } }] });
  assert.throws(() => compile(dhDef([dh, K()])), (e) => /^library\[1\]: material 'water' is given by two pieces .*carries debye-huckel statistics, which would leave the ion 'K\+' out \(out of Debye–Hückel's κ, treated as ideal beside them\): give the add-on statistics for it/.test(e.message));
  const joined = translate(dhDef([dh, K({ statistics: [{ type: 'debye-huckel', species: ['K+'] }] })])).def1.materials.water.statistics;
  assert.deepEqual(joined, [{ type: 'debye-huckel', species: ['Na+', 'Cl-', 'K+'] }]);
  // (a neutral species beside them is no ion: merged as it is)
  assert.doesNotThrow(() => translate(dhDef([dh, { species: [{ name: 'N2', z: 0, cRef: 1 }], materials: { water: { species: { N2: { D: 2e-9, mu0: 0 } } } } }])));
  // (the inputs aren't changed)
  assert.equal(dh.materials.water.statistics[0].species.length, 2);
});

test('D7: r.amounts lists what the device conserves, labelled in the definition\'s words; a trap\'s per-node states summed by region, its amount N_t·L on any grid', async () => {
  const { units } = await import('../src2/index.js');
  const { ohmic, semiconductor, trap, trapC0 } = kit;
  const Nt = units.perCm3(1e15), ND = units.perCm3(1e17), NA = units.perCm3(1e16);
  const t = trap(semiconductor('Si'), { density: Nt, tauN: 1e-6, tauP: 1e-6 });
  const plate = { type: 'pinned', zeroCharge: 'neutral' };
  const amounts = (hmax) => compile({ T: 300, library: [t.library],
    regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: ND, c0: trapC0(t, { donors: ND }) }, { name: 'p', material: 'Si', length: 0.5e-6, acceptors: NA, c0: trapC0(t, { acceptors: NA }) }],
    contacts: { left: ohmic({ V: 0, phi: plate }), right: ohmic({ V: 0.3, phi: plate }) }, bulkReactions: t.bulkReactions, grid: { hmin: 1e-9, hmax } }).solve().amounts;
  const labels = [];
  for (const hmax of [20e-9, 10e-9]) {
    const a = amounts(hmax);
    labels.push(a.map((e) => e.label));
    // two entries, one a region: the trap's states, each node's own total summed (not one per node)
    assert.equal(a.length, 2, JSON.stringify(a.map((e) => e.label)));
    const [n, p] = ['n', 'p'].map((reg) => a.find((e) => new RegExp(`in region '${reg}' \\(each node's own, summed\\)$`).test(e.label)));
    assert.ok(n && p && /^X0 \+ X- in region 'n'/.test(n.label), JSON.stringify(a));
    assert.ok(n.closed && p.closed);
    assert.ok(Math.abs(n.amount / (Nt * 1e-6) - 1) < 1e-9 && Math.abs(p.amount / (Nt * 0.5e-6) - 1) < 1e-9, `hmax ${hmax}: ${n.amount}, ${p.amount} against N_t·L ${Nt * 1e-6}, ${Nt * 0.5e-6}`);
  }
  // (the labels are the grid's no more than the amounts are: they named the node count, Neon)
  assert.deepEqual(labels[0], labels[1]);
  // a plate charged by a held current: its charge is moved by the current, closed false
  const { aqueous, bath, AgAgCl } = kit;
  const cell = compile({ T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'film', material: 'water', length: 1e-3 }],
    contacts: { left: bath({ 'Na+': 100, 'Cl-': 100 }, { reference: AgAgCl, V: 0 }) },
    ports: { plate: { region: 'film', terminal: 'Cl-', V: 0, area: 1e4, capacitance: { C: 0.2, zeroCharge: -1.4 } } } });
  const held = cell.advance({ by: 1e-3, I: { plate: 1 } }), still = cell.solve();
  assert.ok(held.ok && still.ok, `${held.reason} ${still.reason}`);
  assert.deepEqual(still.amounts, []);
  const moved = held.amounts.filter((e) => !e.closed);
  assert.equal(moved.length, 1, JSON.stringify(held.amounts));
  assert.match(moved[0].label, /Q\/F on port 'plate'$/);
});
