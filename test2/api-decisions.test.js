// The maintainer's decisions on what the docs ports found awkward in 2.0's API (api-awkward's design
// questions, 4 Dec 2026), built: one test per decision, named for what a user sees.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import * as kit from '../src2/kit.js';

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
