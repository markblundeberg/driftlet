// review-dec4a's findings (a cold review of 3–4 Dec's merges): three silent wrong answers made loud
// or right, and three small ones. One test per finding, named for what a user would have met.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import * as kit from '../src2/kit.js';

// F1: vs: { ...AgAgCl, … } read ion and offset alone, so an edited fixed (μ°(AgCl) −100 kJ/mol, 101 mV
// of reference) or calomel's equation spread over AgAgCl came out as Ag/AgCl with no word. The
// electrode's equation and fixed now must give its offset, −Σ_fixed ν·μ/(ν_e·F), or it's refused by
// name; the couple written alone is read as written. The same check guards a bath's reference and level().
test('F1: a kit electrode spread with its fixed or its equation edited is refused by name (it read as the kit\'s electrode, 101 mV of reference with no word), and the couple alone reads as written', () => {
  const { aqueous, metal, ohmic, bath, level, half, AgAgCl, SHE } = kit;
  const cell = (zeroCharge, reference = AgAgCl) => ({ T: 298.15, library: [aqueous(['Fe3+', 'Fe2+', 'K+', 'Cl-', 'H+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-4, grid: { hmin: 5e-9, hmax: 5e-6 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.4 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.1 }), right: bath({ 'Fe3+': 1, 'Fe2+': 1, 'K+': 100, 'H+': 1, 'Cl-': 106 }, { reference, V: 0 }) } });
  const at = { 'Cl-': 500 }, q = (r) => r.electrodes['Pt|sol'].charge;
  const read = (vs) => { const r = compile(cell({ E: 0.2, vs })).solve(); assert.ok(r.ok, r.reason); return q(r); };
  // the kit's own electrodes agree with their couples to round-off: read as before
  const kitQ = read({ ...AgAgCl, at }), handQ = read({ equation: AgAgCl.equation, fixed: { ...AgAgCl.fixed }, at });
  assert.ok(Math.abs(kitQ - handQ) <= 1e-9 * Math.abs(handQ), `${kitQ} against ${handQ}`);
  // (the offset the couple gives, by hand: AgCl + e⁻ = Ag + Cl⁻, offset = (μ_Ag − μ_AgCl)/F)
  assert.ok(Math.abs((0 - AgAgCl.fixed.AgCl) / FARADAY - AgAgCl.offset) < 1e-15);
  // the edits, each refused, saying how far apart the two readings are: 9.789 kJ/mol over F, and
  // calomel's (μ_Hg2Cl2 −210.745 kJ/mol over 2F = 1.092 V) against Ag/AgCl's 1.138 V
  const edited = { ...AgAgCl, fixed: { AgCl: -100e3, Ag: 0 }, at };
  const dmV = (9.789e3 / FARADAY) * 1e3, calomel = { ...AgAgCl, equation: 'Hg2Cl2 + 2 e- = 2 Hg + 2 Cl-', fixed: { Hg2Cl2: -210.745e3, Hg: 0 }, at };
  const dCal = (AgAgCl.offset - 210.745e3 / (2 * FARADAY)) * 1e3;
  for (const [vs, mV] of [[edited, dmV], [calomel, dCal]]) {
    assert.throws(() => compile(cell({ E: 0.2, vs })), (e) => {
      assert.equal(e.name, 'DefinitionError', e.message);
      assert.match(e.message, /zeroCharge\.vs is a kit electrode read by its ion and offset, and its equation and fixed, which it also carries, must say the same electrode, and they don't/);
      assert.match(e.message, /or write the couple alone, vs: \{ equation, fixed, at \}, read as written/);
      const got = Number(/ ([\d.]+) mV apart/.exec(e.message)?.[1]);
      assert.ok(Math.abs(got - mV) <= 1e-3 * mV, `${got} mV apart against ${mV} by hand`);
      return true;
    });
  }
  // the couple alone is read as written: μ°(AgCl) −100 kJ/mol moves the charge by about C·101 mV
  const alone = read({ equation: AgAgCl.equation, fixed: { AgCl: -100e3, Ag: 0 }, at });
  assert.ok(Math.abs(alone - kitQ) > 1e-2, `${alone} against ${kitQ}`);
  // and the electrode alone, its offset edited, by its ion and offset (no couple to disagree with)
  const shifted = read({ ion: 'Cl-', offset: AgAgCl.offset + 0.05, at });
  assert.ok(Math.abs(shifted - kitQ) > 1e-3, `${shifted} against ${kitQ}`);
  // an edited offset beside the couple it no longer follows is refused too
  assert.throws(() => compile(cell({ E: 0.2, vs: { ...AgAgCl, offset: AgAgCl.offset + 0.05, at } })), /they don't: offset is 1\.18788\d* V .* 50\.00 mV apart/);
  // fixed without an equation, and nu beside ion, name what isn't read
  assert.throws(() => compile(cell({ E: 0.2, vs: { ion: 'Cl-', offset: AgAgCl.offset, fixed: { AgCl: -100e3 }, at } })), /zeroCharge\.vs is a kit electrode .*: fixed without an equation describes nothing/);
  // a bath's reference reads the same way
  assert.throws(() => compile(cell(0, { ...AgAgCl, fixed: { AgCl: -100e3, Ag: 0 } })), (e) => /contacts\.right\.bath\.reference is a kit electrode read by its ion and offset, .* they don't/.test(e.message));
  // and level(): SHE as the kit gives it reads, an edited H2 μ (1 bar → another pressure) is refused
  const r = compile(cell(0)).solve();
  assert.ok(r.ok, r.reason);
  const g = r.x.length - 3;
  assert.ok(Math.abs(level(r, SHE)[g] - level(r, half(SHE.equation, SHE.fixed))[g]) <= 1e-12);
  assert.throws(() => level(r, { ...SHE, fixed: { H2: 1e3 } }), (e) => e.name === 'KitError' && /^level: the electrode is a kit electrode .* they don't: .* or pass the couple alone, half\(equation, fixed\)$/.test(e.message));
  assert.ok(Number.isFinite(level(r, { ...half(SHE.equation, { H2: 1e3 }) })[g]));
});

// F2: K6 merges two library pieces of one material. An add-on's Debye–Hückel model joined the base's
// only if equal to it in every digit; otherwise it was appended, and the material had two models,
// each with its own κ over its own ions: ε_r 78.4000001 against 78.4 moved HCl + KCl's concentrations
// 6–10% with no word. Now the merge refuses a model that doesn't join, naming the field, and the
// definition takes one Debye–Hückel model a material (a solution has one ionic strength).
test('F2: a library add-on whose Debye–Hückel model differs from the base\'s in a digit is refused by name (it made a second model with its own κ, 6–10% off in silence), and the joined model\'s one κ holds Debye\'s limiting law', () => {
  const { aqueous } = kit;
  const T = 298.15, RT = GAS_CONSTANT * T;
  const dh = (species, o = {}) => ({ type: 'debye-huckel', species, epsr: 78.4, a: 0, ...o });
  const k = aqueous(['K+'], { epsr: 0 });
  const addOn = (stats) => ({ species: k.species, materials: { water: { species: { 'K+': k.materials.water.species['K+'] }, ...(stats && { statistics: stats }) } } });
  const base = (stats = [dh(['H+', 'Cl-'])]) => { const l = aqueous(['H+', 'Cl-'], { epsr: 0 }); if (stats) l.materials.water.statistics = stats; return l; };
  // HCl 10 + KCl 40 mol/m³ between contacts holding H⁺Cl⁻ and K⁺Cl⁻ at the activities of the ideal
  // 10·50 and 40·50 (mol/m³)², so in the bulk c_H·c_Cl·γ_H·γ_Cl = 500 and c_K·c_Cl·γ_K·γ_Cl = 2000
  const mu0 = (s) => (s === 'K+' ? k : base()).materials.water.species[s].mu0;
  const pair = (s, c) => (mu0(s) + mu0('Cl-') + RT * (Math.log(c / 1000) + Math.log(50 / 1000))) / FARADAY;
  const electrode = (d) => ({ ...d, terminal: 'Cl-', phi: 'bulk', species: { 'Cl-': 'equilibrium', 'H+': { type: 'equilibrium', offset: pair('H+', 10) }, 'K+': { type: 'equilibrium', offset: pair('K+', 40) } } });
  const def = (library, extra = {}) => ({ T, library, regions: [{ name: 'a', material: 'water', length: 2e-3, c0: { 'H+': 10, 'K+': 40, 'Cl-': 50 } }], contacts: { left: electrode({ V: 0 }), right: electrode({ I: 0 }) }, grid: { hmin: 1e-5, hmax: 1e-4 }, ...extra });
  // the add-on's model joins the base's: one model over three ions
  const dev = compile(def([base(), addOn([dh(['K+'])])]));
  assert.equal(dev.definition.materials.water.statistics.length, 1);
  const r = dev.solve();
  assert.ok(r.ok, r.reason);
  const g = 5, c = { H: r.c['H+'][g], K: r.c['K+'][g], Cl: r.c['Cl-'][g] };
  // Debye's limiting law (a = 0) with one κ over all three ions, by hand: ln γ = −z²·l_B·κ/2,
  // l_B = F²/(4π·ε·RT·N_A), κ² = F²·Σz²c/(ε·RT)
  const eps = 78.4 * 8.8541878128e-12, NA = 6.02214076e23;
  const lB = (FARADAY * FARADAY) / (4 * Math.PI * eps * RT * NA), kappa = Math.sqrt((FARADAY * FARADAY * (c.H + c.K + c.Cl)) / (eps * RT));
  const lnG = (-lB * kappa) / 2;
  assert.ok(lnG < -0.25, `a non-ideal solution: ln γ = ${lnG}`);
  assert.ok(Math.abs(Math.log(c.H * c.Cl) + 2 * lnG - Math.log(500)) < 1e-6, `ln(c_H·c_Cl·γ²) = ${Math.log(c.H * c.Cl) + 2 * lnG} against ln 500 = ${Math.log(500)}`);
  assert.ok(Math.abs(Math.log(c.K * c.Cl) + 2 * lnG - Math.log(2000)) < 1e-6, `ln(c_K·c_Cl·γ²) = ${Math.log(c.K * c.Cl) + 2 * lnG} against ln 2000`);
  // and the merged material is the hand-written one, to the bit
  const hand = base([dh(['H+', 'Cl-', 'K+'])]);
  hand.species.push(...k.species);
  hand.materials.water.species['K+'] = k.materials.water.species['K+'];
  const rh = compile(def([hand])).solve();
  assert.deepEqual([rh.c['H+'][g], rh.c['K+'][g], rh.c['Cl-'][g]], [c.H, c.K, c.Cl]);
  // a digit of ε_r, or a's, is refused by the field and both values
  const refused = (lib, re) => assert.throws(() => compile(def(lib)), (e) => { assert.equal(e.name, 'DefinitionError', e.message); assert.match(e.message, re); return true; });
  refused([base(), addOn([dh(['K+'], { epsr: 78.4000001 })])], /^library\[1\]: material 'water' is given by two pieces \(first in library\[0\]\), whose Debye–Hückel models differ in epsr \(78\.4 in library\[0\], 78\.4000001 here\): a solution has one ionic strength/);
  refused([base(), addOn([dh(['K+'], { a: 3e-10 })])], /whose Debye–Hückel models differ in a \(0 in library\[0\], 3e-10 here\)/);
  refused([base(), addOn([{ type: 'debye-huckel', species: ['K+'], a: 0 }])], /differ in epsr \(78\.4 in library\[0\], left out, the material's here\)/);
  // two models written by hand in one material: refused the same way
  const two = base([dh(['H+', 'Cl-'])]);
  two.species.push(...k.species);
  two.materials.water.species['K+'] = k.materials.water.species['K+'];
  two.materials.water.statistics.push(dh(['K+']));
  assert.throws(() => compile(def([two])), /materials\.water\.statistics\[1\]: 'water' has Debye–Hückel statistics already \(materials\.water\.statistics\[0\]\): a solution has one ionic strength/);
  // a Debye–Hückel add-on onto a base with none would leave the base's ions out of κ: refused, unless
  // the add-on names them (one model) or the base states them ideal
  refused([base(null), addOn([dh(['K+'])])], /the add-on brings Debye–Hückel statistics that would leave the base's ions 'H\+', 'Cl-' out of its κ/);
  assert.equal(compile(def([base(null), addOn([dh(['K+', 'H+', 'Cl-'])])])).definition.materials.water.statistics.length, 1);
  assert.ok(compile(def([base([{ type: 'ideal', species: ['H+', 'Cl-'] }]), addOn([dh(['K+'])])])).solve().ok);
});

// F3: a source-read terminal (behind R, or at a held current) splits its current by its charge's
// Ramo weight λ_Q. On a cell blocking at both ends the reading form's electrolyte floats between the
// device's two ends, λ_Q isn't found, and the split read NaN with no word while its ledger had it.
// Where the terminal's conduction is its supplies' rates alone (a capacitor plate: none; a port's plate
// with its reactions) the split is now read by its charge balance; where it isn't (a contact holding
// an ion beside its plate, whose held box stores), the NaN is said: advance.split-unread.
test('F3: a plate behind R on a cell blocking at both ends reads conduction 0 and displacement = dQ/dt (it read NaN, no warning), a port with a reaction there reads its split too, and a split that can\'t be read is warned of', () => {
  const { aqueous, metal, ohmic } = kit;
  const run = (def, opts, by, name) => {
    const dev = compile(def), rest = dev.solve();
    assert.ok(rest.ok, rest.reason);
    // (dQ/dt by central difference, d = 1e-4 of the time: its quotient's noise ~1e-5 of I, review-dec4a)
    const d = 1e-4 * by, r = dev.advance({ from: rest, by, ...opts, rtol: 1e-8 }), before = dev.advance({ from: rest, by: by - d, ...opts, rtol: 1e-8 });
    assert.ok(r.ok && before.ok, r.reason ?? before.reason);
    const later = dev.advance({ from: r, by: d, ...opts, rtol: 1e-8 });
    assert.ok(later.ok, later.reason);
    return { r, T: r.terminals[name], dQdt: (later.terminals[name].charge - before.terminals[name].charge) / (2 * d) };
  };
  // Pt | KCl (ε 78.4) | a capacitor plate, its source 50 mV behind R
  const plate = { T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 78.4 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-5, c0: { 'K+': 100, 'Cl-': 100 }, grid: { hmin: 2e-10, hmax: 5e-7 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge: 0 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: { V: 0, capacitance: { C: 0.05, zeroCharge: 0 } } } };
  for (const R of [1e-3, 1]) {
    const { r, T, dQdt } = run(plate, { V: { right: 0.05 }, R: { right: R } }, 1e-7, 'right');
    assert.ok(Math.abs(T.current) > 1e-3, `${T.current} A/m²`);
    assert.equal(T.conduction, 0);
    assert.equal(T.displacement, T.current);
    assert.ok(Math.abs(T.displacement - dQdt) <= 1e-4 * Math.abs(T.current), `R ${R}: displacement ${T.displacement} against dQ/dt ${dQdt}`);
    assert.ok(!r.warnings.some((w) => w.code === 'advance.split-unread'), JSON.stringify(r.warnings.map((w) => w.code)));
  }
  // Pt | a strictly neutral electrolyte on its analytic layer | a sealed end, and a port in it with a
  // plate and M⁺ + e⁻ = M(s): its conduction a real share (k0 2e-3), at a held current and behind R
  const L = 1e-5;
  const port = { T: 300, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'M+', z: 1, cRef: 1000 }, { name: 'e-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283000 }, 'Cl-': { D: 2.03e-9, mu0: -131000 }, 'M+': { D: 1e-9, mu0: 70000 } } }, Pt: { conductor: { species: 'e-', conductivity: 1e7 } } },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: L, c0: { 'K+': 50, 'M+': 50, 'Cl-': 100 }, grid: { hmin: 4e-7, hmax: 1e-6 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.4 } } },
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } }, right: { phi: 'uncharged' } },
    ports: { el: { region: 'sol', window: [1e-6 + 0.4 * L, 1e-6 + 0.6 * L], terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 }, reactions: [{ equation: 'M+ + e- = M(s)', fixed: { 'M(s)': 0 }, k0: 2e-3, alpha: 0.5 }] } } };
  for (const opts of [{ I: { el: 1 } }, { V: { el: 0.05 }, R: { el: 1e-2 } }]) {
    const { r, T, dQdt } = run(port, opts, 1e-4, 'el');
    assert.ok(Number.isFinite(T.conduction) && Number.isFinite(T.displacement), `${JSON.stringify(opts)}: conduction ${T.conduction}, displacement ${T.displacement}`);
    assert.ok(Math.abs(T.conduction) > 0.05 * Math.abs(T.current), `a real share: conduction ${T.conduction} of ${T.current}`);
    assert.equal(T.conduction + T.displacement, T.current);
    assert.ok(Math.abs(T.displacement - dQdt) <= 1e-4 * Math.abs(T.current), `${JSON.stringify(opts)}: displacement ${T.displacement} against dQ/dt ${dQdt}`);
    assert.ok(!r.warnings.some((w) => w.code === 'advance.split-unread'));
  }
  // a contact holding Cl⁻ beside its plate, behind R: its held box stores, so its conduction isn't its
  // supplies' rates alone, and the split stays unread: NaN, said, the current and the ledger standing
  const held = { ...plate, contacts: { ...plate.contacts, right: { V: 0, terminal: 'Cl-', species: { 'Cl-': 'equilibrium' }, capacitance: { C: 0.05, zeroCharge: 0 } } } };
  const dev = compile(held), rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  const r = dev.advance({ from: rest, by: 1e-7, V: { right: 0.05 }, R: { right: 1e-3 }, rtol: 1e-6 });
  assert.ok(r.ok, r.reason);
  const T = r.terminals.right, w = r.warnings.find((x) => x.code === 'advance.split-unread');
  assert.ok(Number.isFinite(T.current) && Number.isNaN(T.conduction) && Number.isNaN(T.displacement));
  assert.ok(w, JSON.stringify(r.warnings.map((x) => x.code)));
  assert.equal(w.terminal, 'right');
  assert.match(w.message, /^right's conduction and displacement at t=1e-7 aren't read .* its current, [\d.e-]+ A\/m², is its source's and stands, and r\.terminals\.right\.ledger has the last step's split/);
});

// F5: advance.past-waveform fired on every frame of a paced loop once the wave had ended (each frame
// handed the whole wave, as a demo's loop does), and on the frame starting exactly on its last edge,
// which that frame itself applies. A frame loop can't be told from the mistake the warning is for (a
// second call handed the first one's pulse), so it is said once along a chain of calls, and a wave
// ending at the call's start is past only where the state already holds its last value.
test('F5: a paced loop handed one pulse warns advance.past-waveform once, on the first frame wholly past it (it warned every frame, and on the frame applying its falling edge)', async () => {
  const { units } = await import('../src2/index.js');
  const { ohmic, semiconductor, pulse } = kit;
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 4e-9, hmax: 80e-9 } });
  const rest = dev.solve(), p = pulse({ start: 1e-9, width: 1e-9, amplitude: 0.3, rise: 0.2e-9 });
  // frames of 1.1 ns: the wave ends at 2.2000000000000003e-9 s, so its last sliver is frame 3's
  const said = [];
  let from = rest;
  for (let k = 1; k <= 5; k++) {
    const r = dev.advance({ from: k % 2 ? from : from.state, to: k * 1.1e-9, V: { right: p }, promise: false });
    assert.ok(r.ok, r.reason);
    said.push(r.warnings.filter((w) => w.code === 'advance.past-waveform').length);
    from = r;
  }
  // frame 4 is the first wholly past it, and said; frame 5, continuing that chain, not again
  assert.deepEqual(said, [0, 0, 0, 1, 0]);
  // a wave ending exactly at the call's start whose last value the state doesn't hold: its edge is
  // this call's, not past (the review's frame 3, a step at 2 µs)
  const step = { t: [0, 1e-9, 1e-9], values: [0, 0.2, 0] };
  const upTo = dev.advance({ from: rest, to: 1e-9, V: { right: step }, promise: false });
  assert.ok(upTo.ok && Math.abs(upTo.terminals.right.V - 0.2) < 1e-12, `${upTo.terminals.right.V}`);
  const edge = dev.advance({ from: upTo, by: 1e-9, V: { right: step }, promise: false });
  assert.ok(edge.ok, edge.reason);
  assert.equal(edge.warnings.some((w) => w.code === 'advance.past-waveform'), false, JSON.stringify(edge.warnings.map((w) => w.code)));
  assert.equal(edge.terminals.right.V, 0);
  // and one ending at the call's start whose last value the state holds is past
  const flat = dev.advance({ from: rest, to: 1e-9, V: { right: 0 }, promise: false });
  const late = dev.advance({ from: flat, by: 1e-9, V: { right: step }, promise: false });
  assert.equal(late.warnings.filter((w) => w.code === 'advance.past-waveform').length, 1);
  // a new chain handed the past wave is told again, and the message says what to do if it meant now
  const other = dev.advance({ from: rest, by: 3e-9, V: { right: 0.1 }, promise: false });
  const again = dev.advance({ from: other, by: 1e-9, V: { right: p }, promise: false });
  const w = again.warnings.find((x) => x.code === 'advance.past-waveform');
  assert.ok(w);
  assert.match(w.message, /so if you meant it to start now, shift\(wave, r\) starts a wave at r's time \(said once along a chain of calls: frames of one drive, each handed the whole wave, lose nothing\)$/);
});

// F6: a held V read back through unscale in r.terminals and a state's controls (0.5, as typed), but a
// trace pushed V̂·V_T: 0.49999999999999994. Every row of a trace's held V now reads as typed.
test('F6: a trace\'s held V reads back as typed, as r.terminals does (0.5 V read 0.49999999999999994 in the trace)', async () => {
  const { units } = await import('../src2/index.js');
  const { ohmic, semiconductor, ramp } = kit;
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 4e-9, hmax: 80e-9 } });
  const rest = dev.solve();
  // (0.5 and 0.45 are among the values V/V_T·V_T doesn't return at 300 K)
  for (const V of [0.5, 0.45, 0.3]) for (const promise of [true, false]) {
    const r = dev.advance({ from: rest, by: 1e-9, V: { right: V }, record: { every: 2.5e-10 }, promise });
    assert.ok(r.ok, r.reason);
    assert.equal(r.terminals.right.V, V);
    assert.deepEqual(r.trace.terminals.right.V, r.trace.terminals.right.V.map(() => V), `V ${V}, promise ${promise}`);
  }
  // a ramp's rows read the wave's own values, its last its end, as typed
  const r = dev.advance({ from: rest, by: 1e-9, V: { right: ramp({ from: 0, to: 0.5, duration: 1e-9 }) }, record: { every: 1e-10 } });
  assert.ok(r.ok, r.reason);
  assert.equal(r.trace.terminals.right.V.at(-1), 0.5);
});

// F4: two cold starts under Debye–Hückel refuse where a start carried in from the ideal solution
// solves: a sealed ion inside the model ('no level holds the starting amount of the amount of K+'),
// and HCl within 0.9 of its fold, whose window in φ̂ (±0.0027 RT) is narrower than the start's scan,
// refused as 'past its fold' as if the device were. Decided: each refusal now says what is true of
// the start and names the route that works; this test runs that route. (A start that finds the
// window itself, by the ideal solution's neutral φ̂ as the scan's hint, is the next step: the report.)
test('F4: a Debye–Hückel cold start that can\'t place a sealed ion, or HCl near its fold, says so of the start, not the device, and the carried route it names solves (to Debye\'s closed form near the fold)', async () => {
  const { EPS0, AVOGADRO } = await import('../src2/index.js');
  const { aqueous } = kit;
  const T = 298.15, RT = GAS_CONSTANT * T, DH = (species) => [{ type: 'debye-huckel', species, epsr: 78.4, a: 0 }];
  const carried = (dev, stats) => { const d = dev.edit({ 'materials/water/statistics': stats }), s = dev.solve(); assert.ok(s.ok, s.reason); return d.solve({ from: d.carry(s) }); };
  // a sealed K⁺ in HCl 100 + KCl 10 mol/m³ between HCl-reversible contacts, one model over the three ions
  const sealed = () => {
    const l = aqueous(['H+', 'Cl-', 'K+'], { epsr: 0 }), mu0 = (s) => l.materials.water.species[s].mu0;
    const electrode = (d) => ({ ...d, terminal: 'Cl-', phi: 'bulk', species: { 'Cl-': 'equilibrium', 'H+': { type: 'equilibrium', offset: (mu0('H+') + mu0('Cl-') + RT * (Math.log(100 / 1000) + Math.log(110 / 1000))) / FARADAY } } });
    return compile({ T, library: [l], regions: [{ name: 'a', material: 'water', length: 2e-3, c0: { 'H+': 100, 'K+': 10, 'Cl-': 110 } }], contacts: { left: electrode({ V: 0 }), right: electrode({ I: 0 }) }, grid: { hmin: 1e-5, hmax: 1e-4 } });
  };
  const withModel = sealed().edit({ 'materials/water/statistics': DH(['H+', 'Cl-', 'K+']) }).solve();
  assert.equal(withModel.ok, false);
  assert.match(withModel.reason, /^the cold start: region 'a': the amount of K\+ at x = 0 m .* is sealed in, and no level of its stretch holds its starting amount: its statistics model has no composition at any of its levels beside the others' at the start's φ̂ .* solve it with the model left out, then edit the model in and carry that state/);
  assert.doesNotMatch(withModel.reason, /the amount of the amount of/);
  const w = carried(sealed(), DH(['H+', 'Cl-', 'K+']));
  assert.ok(w.ok, w.reason);
  assert.ok(Math.abs(w.c['K+'][5] - 10) < 1e-9 && w.c['H+'][5] > 150, `K+ ${w.c['K+'][5]}, H+ ${w.c['H+'][5]}`);
  // HCl at 0.9 of its fold (Debye's limiting law: ln γ = −l_B·κ/2, the fold where ln γ = −2), its contacts
  // holding the activity c·γ, so the bulk is c
  const eps = EPS0 * 78.4, lB = (FARADAY * FARADAY) / (4 * Math.PI * eps * RT * AVOGADRO), lnG = (c) => (-lB * Math.sqrt((2 * FARADAY * FARADAY * c) / (eps * RT))) / 2;
  let lo = 1, hi = 1e6;
  for (let k = 0; k < 200; k++) { const m = Math.sqrt(lo * hi); if (lnG(m) > -2) lo = m; else hi = m; }
  const c = 0.9 * lo;
  const hcl = () => {
    const l = aqueous(['H+', 'Cl-'], { epsr: 0 }), mu0 = (s) => l.materials.water.species[s].mu0;
    const electrode = (d) => ({ ...d, terminal: 'Cl-', phi: 'bulk', species: { 'Cl-': 'equilibrium', 'H+': { type: 'equilibrium', offset: (mu0('H+') + mu0('Cl-') + 2 * RT * (Math.log(c / 1000) + lnG(c))) / FARADAY } } });
    return compile({ T, library: [l], regions: [{ name: 'a', material: 'water', length: 2e-3, c0: { 'H+': c, 'Cl-': c } }], contacts: { left: electrode({ V: 0 }), right: electrode({ I: 0 }) }, grid: { hmin: 1e-5, hmax: 1e-4 } });
  };
  const cold = hcl().edit({ 'materials/water/statistics': DH(['H+', 'Cl-']) }).solve();
  assert.equal(cold.ok, false);
  assert.match(cold.reason, /has no composition at ζ = .* on Debye–Hückel's dilute branch at the cold start's levels: past its fold there .* Either the device's own levels are past it .*, or only the start's guess is: .* solve with the model left out, then edit it in and carry that state/);
  const warm = carried(hcl(), DH(['H+', 'Cl-']));
  assert.ok(warm.ok, warm.reason);
  assert.ok(Math.abs(warm.c['H+'][5] / c - 1) < 1e-9, `H+ ${warm.c['H+'][5]} against c ${c}`);
});

// Neon's (A), behind docs-reliability's R1: the squid membrane between two baths read by Cl⁻ stalled
// cold at "φ at the plane of face 'out|in'", where read by φ it converged. A face plane's box holds no
// species of its own, and two Cl⁻-read baths pin no φ̂, so tier 2 put the planes at 0 while the bulk
// beside them sat at −57.5 RT: not covariant under a global shift of φ̂. A plane tier 2 can't place
// now starts at its diffuse layer's bulk node (ψ = 0). The two spellings are one device: the same
// state either way.
test('(A) a cold solve doesn\'t depend on how a bath is read: the squid membrane between baths read by Cl⁻ converges where read by φ it did, to the same state (it stalled at the face plane\'s φ row), its cold start\'s face planes at their edge\'s φ̂ under either reading', async () => {
  const { internalsOf } = await import('../src2/api.js');
  const { coldStart } = await import('../src2/start.js');
  const { aqueous, bath } = kit;
  const T = 273.15 + 18.5, IONS = ['K+', 'Na+', 'Cl-'], inside = { 'K+': 345, 'Na+': 72, 'Cl-': 61 };
  const water = aqueous(IONS, { epsr: 0, T });
  for (const name of ['A-', 'M+']) { water.species.push({ name, z: name === 'A-' ? -1 : 1, cRef: 1000 }); water.materials.water.species[name] = { D: 5e-10, mu0: 0 }; }
  const solution = (c) => { const s = Object.fromEntries(IONS.map((k) => [k, Math.max(c[k], 1e-6)])); const q = s['K+'] + s['Na+'] - s['Cl-']; return { ...s, 'A-': Math.max(q, 0) + 1, 'M+': Math.max(-q, 0) + 1 }; };
  const link = (P) => ({ type: 'permeability', P: Math.max(P, 1e-9) * 1e-8 });
  const device = (outside, P, grid, reference) => compile({ T, library: [water],
    regions: [{ name: 'out', material: 'water', length: 1e-6, c0: solution(outside) }, { name: 'in', material: 'water', length: 1e-6, c0: solution(inside) }],
    interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.3 }, species: { 'K+': link(P[0]), 'Na+': link(P[1]), 'Cl-': link(P[2]), 'A-': 'blocked', 'M+': 'blocked' } } },
    contacts: { left: bath(solution(outside), { reference, V: 0 }), right: bath(solution(inside), { reference, I: 0 }) }, grid });
  const squid = (...a) => device(...a).solve();
  // the cold start's face planes, covariant: each plane's ψ against its edge node is the same under
  // the two readings (read by Cl⁻ the planes sat at 0 against the edge's −79.7 RT; by φ at 0 against 0.24)
  {
    const starts = ['phi', 'Cl-'].map((ref) => { const model = internalsOf(device({ 'K+': 0, 'Na+': 465, 'Cl-': 587 }, [1, 0.04, 0.45], { hmin: 50e-9, hmax: 50e-9 }, ref)).model; return { model, u: coldStart(model, model.driveSample({})).u }; });
    const L = starts[0].model.layout, planes = [...L.keys.keys()].filter((q) => q < L.n && /^plane@/.test(L.keys[q]));
    assert.equal(planes.length, 2);
    for (const q of planes) {
      const g = [...L.keys.keys()].find((s) => s < L.n && L.kind[s] === 'phi' && /^phi@/.test(L.keys[s]) && L.node[s] === L.node[q]);
      const psi = starts.map(({ u }) => u[q] - u[g]);
      assert.ok(Math.abs(starts[1].u[g] - starts[0].u[g]) > 10, `the readings' gauges differ at ${L.keys[g]}`);
      assert.ok(Math.abs(psi[1] - psi[0]) < 1e-9, `${L.keys[q]} against ${L.keys[g]}: ψ ${psi[1]} read by Cl⁻, ${psi[0]} by φ`);
    }
  }
  // Hodgkin–Katz's solutions A (K⁺ 0 outside) and I, at rest and active, on a uniform grid and a graded one
  const cases = [[{ 'K+': 0, 'Na+': 465, 'Cl-': 587 }, [1, 0.04, 0.45], { hmin: 50e-9, hmax: 50e-9 }], [{ 'K+': 10, 'Na+': 711, 'Cl-': 796 }, [1, 0.04, 0.45], { hmin: 50e-9, hmax: 50e-9 }],
    [{ 'K+': 0, 'Na+': 465, 'Cl-': 587 }, [1, 20, 0.45], { hmin: 50e-9, hmax: 50e-9 }], [{ 'K+': 15, 'Na+': 450, 'Cl-': 587 }, [1, 0.04, 0.45], { hmin: 2e-9, hmax: 50e-9 }]];
  for (const [outside, P, grid] of cases) {
    const byPhi = squid(outside, P, grid, 'phi'), byCl = squid(outside, P, grid, 'Cl-');
    const label = `${JSON.stringify(outside)} P ${P} hmin ${grid.hmin}`;
    assert.ok(byPhi.ok, `${label}, read by φ: ${byPhi.reason}`);
    assert.ok(byCl.ok, `${label}, read by Cl⁻: ${byCl.reason}`);
    // the same state: φ up to the gauge (one constant), every concentration
    const shift = byCl.phi[0] - byPhi.phi[0];
    for (let g = 0; g < byPhi.x.length; g++) {
      assert.ok(Math.abs(byCl.phi[g] - shift - byPhi.phi[g]) < 1e-9, `${label}: φ at node ${g}, ${byCl.phi[g] - shift} against ${byPhi.phi[g]}`);
      for (const s of IONS) assert.ok(Math.abs(byCl.c[s][g] - byPhi.c[s][g]) <= 1e-8 * Math.max(byPhi.c[s][g], 1e-3), `${label}: ${s} at node ${g}`);
    }
    // (and a resting potential, φ_out − φ_in, of tens of mV)
    assert.ok(Math.abs(byPhi.phi[0] - byPhi.phi.at(-1)) > 0.03, `${label}: ${byPhi.phi[0] - byPhi.phi.at(-1)} V`);
  }
});

// Neon's (B), of D7's r.amounts: a terminal's charge entered an amount as Q/F (mol/m²) under the label
// "the charge on port 'plate'", where r.terminals.plate.charge is Q (C/m²): a hand check missed by
// 96,485×. And a trap's summed label named its node count, so a regrid changed it. Now 'Q/F on …', and
// '(each node's own, summed)' (api-decisions.test.js's D7 holds the latter on two grids).
test('(B) r.amounts words a terminal\'s charge as Q/F, and the entry moves by I·Δt/F at a held current (it read "the charge on", a hand check 96,485× off)', () => {
  const { aqueous, bath, AgAgCl } = kit;
  const cell = compile({ T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'film', material: 'water', length: 1e-3 }],
    contacts: { left: bath({ 'Na+': 100, 'Cl-': 100 }, { reference: AgAgCl, V: 0 }) },
    ports: { plate: { region: 'film', terminal: 'Cl-', V: 0, area: 1e4, capacitance: { C: 0.2, zeroCharge: -1.4 } } } });
  const I = 1, a = cell.advance({ by: 1e-3, I: { plate: I } }), b = cell.advance({ from: a, by: 2e-3, I: { plate: I } });
  assert.ok(a.ok && b.ok, `${a.reason} ${b.reason}`);
  const entry = (r) => r.amounts.find((e) => !e.closed);
  assert.match(entry(a).label, /Q\/F on port 'plate'$/);
  assert.doesNotMatch(entry(a).label, /the charge on/);
  // its change over the second call: I·Δt/F, mol/m² (by hand, the current's definition)
  const moved = entry(b).amount - entry(a).amount, want = (I * 2e-3) / FARADAY;
  assert.ok(Math.abs(moved / want - 1) < 1e-9, `${moved} mol/m² against I·Δt/F = ${want}`);
  // and the plate's own charge moved by I·Δt in C/m² (r.terminals, Q)
  assert.ok(Math.abs((b.terminals.plate.charge - a.terminals.plate.charge) / (I * 2e-3) - 1) < 1e-6);
});
