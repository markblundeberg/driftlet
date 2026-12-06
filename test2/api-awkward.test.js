// What two docs ports found awkward in 2.0's API (docs/kit.md and docs/device.md, 3 Dec 2026), each
// fixed where the right answer was plain: a refusal that names the fix, a default that does the
// guessable thing, an export. One test per item, named for what a user would have tripped on.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as kit from '../src2/kit.js';

const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });

test('the kit\'s electrodes are in the device\'s grammar with their solids\' and gas\'s μ: half(SHE.equation, SHE.fixed) is SHE, and a zero charge reads vs: { ...AgAgCl, at } as the hand-written couple', async () => {
  const { compile } = await import('../src2/index.js');
  const { aqueous, metal, ohmic, bath, half, level, AgAgCl, SHE } = kit;
  // (SHE's '0.5 H2' wasn't in the grammar: half(SHE.equation) threw)
  assert.deepEqual(half(SHE.equation, SHE.fixed), { equation: '2 H+ + 2 e- = H2', fixed: { H2: 0 } });
  assert.deepEqual(half(AgAgCl.equation, AgAgCl.fixed), { equation: 'AgCl + e- = Ag + Cl-', fixed: { AgCl: -109.789e3, Ag: 0 } });
  const cell = (zeroCharge, cl = 106) => ({ T: 298.15, library: [aqueous(['Fe3+', 'Fe2+', 'K+', 'Cl-', 'H+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-4, grid: { hmin: 5e-9, hmax: 5e-6 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.4 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.1 }), right: bath({ 'Fe3+': 1, 'Fe2+': 1, 'K+': 100, 'H+': 1, 'Cl-': cl }, { reference: AgAgCl, V: 0 }) } });
  // by hand, from the tables: the couple with its solids at their μ (the form that worked), and the
  // number it stands for, zeroCharge = E + (μ°(Cl⁻) + RT ln(c/c_ref))/(−F) − offset (an ideal solution)
  const hand = { E: 0.2, vs: { equation: 'AgCl + e- = Ag + Cl-', fixed: { AgCl: -109.789e3, Ag: 0 }, at: { 'Cl-': 500 } } };
  const kitVs = { E: 0.2, vs: { ...AgAgCl, at: { 'Cl-': 500 } } };
  const { FARADAY: F, GAS_CONSTANT: R } = await import('../src2/constants.js');
  const water = { mu0: aqueous(['Cl-']).materials.water.species['Cl-'].mu0, cRef: aqueous(['Cl-']).species[0].cRef };
  const number = 0.2 + (water.mu0 + R * 298.15 * Math.log(500 / water.cRef)) / -F - AgAgCl.offset;
  const read = (zc) => compile(cell(zc)).solve();
  const [a, b, c] = [hand, kitVs, number].map(read);
  for (const r of [a, b, c]) assert.ok(r.ok, r.reason);
  // (the same device three ways: the metal's charge, −9.57 mC/m², to round-off)
  const q = (r) => r.electrodes['Pt|sol'].charge;
  assert.ok(Math.abs(q(a)) > 1e-3, `a charged electrode: ${q(a)} C/m²`);
  for (const r of [b, c]) assert.ok(Math.abs(q(r) - q(a)) <= 1e-9 * Math.abs(q(a)), `${q(r)} against ${q(a)}`);
  // (and a planted wrong offset, 50 mV, is seen: about C·50 mV of charge, the layer's in series; an
  // electrode alone, since one spread from AgAgCl must agree with its couple, review-dec4a.test.js F1)
  const off = read({ E: 0.2, vs: { ion: AgAgCl.ion, offset: AgAgCl.offset + 0.05, at: { 'Cl-': 500 } } });
  assert.ok(Math.abs(q(off) - q(a)) > 1e-3, `an offset 50 mV off moves the charge: ${q(off)} against ${q(a)}`);
  // SHE's level read through its new equation and fixed, against its { ion, offset } reading
  const r = compile(cell(number)).solve();
  const g = r.x.length - 3, viaHalf = level(r, half(SHE.equation, SHE.fixed))[g], viaIon = level(r, SHE)[g];
  assert.ok(Math.abs(viaHalf - viaIon) <= 1e-12, `${viaHalf} against ${viaIon}`);
  // its refusals in the user's names
  assert.throws(() => read({ E: 0.2, vs: { ...AgAgCl } }), /zeroCharge\.vs\.at must give the electrode's ion its concentration \(mol\/m³\): at: \{ 'Cl-': c \}/);
  assert.throws(() => read({ E: 0.2, vs: { ion: 'Br-', offset: 0.1, at: { 'Br-': 1 } } }), /zeroCharge\.vs\.ion: 'Br-' is not a charged species of the device/);
  // (at takes the solution's other species, read for nothing here: one rule for at, the uncharged-face piece's item 3;
  // an absent or unknown one is still refused, so a typo is caught)
  const whole = read({ E: 0.2, vs: { ...AgAgCl, at: { 'Cl-': 500, 'K+': 100, 'Fe3+': 1 } } });
  assert.equal(q(whole), q(b), 'the bulk given whole: the same charge');
  assert.throws(() => read({ E: 0.2, vs: { ...AgAgCl, at: { 'Cl-': 500, 'e-': 1 } } }), /zeroCharge\.vs\.at\.e-: 'e-' is absent from 'water', the solution beside the face \(it holds Fe3\+, Fe2\+, K\+, Cl-, H\+\)/);
  assert.throws(() => read({ E: 0.2, vs: { ...AgAgCl, at: { 'Cl-': 500, 'CL-': 1 } } }), /zeroCharge\.vs\.at\.CL-: not a species of the device/);
});

test('level(r, half, { standard: true }) reads a neutral participant\'s μ° from r.muStd, which the result carries (it refused, saying a result doesn\'t)', async () => {
  const { compile } = await import('../src2/index.js');
  const { FARADAY: F } = await import('../src2/constants.js');
  const { aqueous, bath, half, level } = kit;
  const lib = aqueous(['H+', 'Cl-'], { epsr: 0 });
  lib.species.push({ name: 'H2', z: 0, cRef: 1 });
  lib.materials.water.species.H2 = { D: 5e-9, mu0: 17.6e3 };
  const r = compile({ T: 298.15, library: [lib], regions: [{ name: 'w', material: 'water', length: 1e-5 }],
    contacts: { left: bath({ 'H+': 100, 'Cl-': 100, H2: 0.5 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 1e-6, hmax: 1e-6 } }).solve();
  assert.ok(r.ok, r.reason);
  // 2H⁺ + 2e⁻ = H₂ with each at its reference: V_e = (μ°_H⁺ + Fφ)/F − μ°_H₂/(2F), by hand from Vstd
  const g = 3, std = level(r, half('2 H+ + 2 e- = H2'), { standard: true })[g];
  const hand = r.Vstd['H+'][g] - 17.6e3 / (2 * F);
  assert.ok(Math.abs(std - hand) <= 1e-12, `${std} against ${hand}`);
  // (and against the local level, apart by Nernst's RT/2F·ln(c_H2/c_ref) − RT/F·ln(c_H+/c_ref): not the same number)
  assert.ok(Math.abs(level(r, half('2 H+ + 2 e- = H2'))[g] - std) > 1e-3);
  // the same with its μ° given in fixed, as the old refusal said
  assert.ok(Math.abs(level(r, half('2 H+ + 2 e- = H2', { H2: 17.6e3 }), { standard: true })[g] - std) <= 1e-12);
  // a copy of a result without muStd is still refused, naming the fix
  const { muStd, ...copy } = JSON.parse(JSON.stringify(r));
  assert.ok(muStd.H2);
  kitError(() => level(copy, half('2 H+ + 2 e- = H2'), { standard: true }), /'H2' is neutral, its μ° read from the result's muStd, which this copy of a result lacks: pass the result itself, or give its μ° in the half-reaction's fixed/);
});

// (two pieces of one material now merge where their species are disjoint and their fields agree:
// api-decisions' K6; refused by name where they don't)
test('a material given by two library pieces that disagree is refused by name, where it said only to rename one', async () => {
  const { compile } = await import('../src2/index.js');
  const { aqueous, bath } = kit;
  const extra = { species: [{ name: 'H2', z: 0, cRef: 1 }], materials: { water: { epsr: 0, species: { H2: { D: 5e-9, mu0: 17.6e3 } } } } };
  const def = (library, materials) => ({ T: 298.15, library, ...(materials && { materials }), regions: [{ name: 'w', material: 'water', length: 1e-5 }], contacts: { left: bath({ 'H+': 100, 'Cl-': 100, H2: 0.5 }, { reference: 'Cl-', V: 0 }) } });
  assert.throws(() => compile(def([aqueous(['H+', 'Cl-']), extra])), (e) => {
    assert.equal(e.name, 'DefinitionError');
    assert.match(e.message, /^library\[1\]: material 'water' is given by two pieces \(first in library\[0\]\) that differ in epsr \(78\.\d+ in library\[0\], 0 here\): one material has one epsr, so give them equal, or leave it out of the add-on/);
    return true;
  });
  // (the definition's own materials named as the first)
  assert.throws(() => compile(def([extra], { water: extra.materials.water })), /material 'water' is given by two pieces \(first in materials\) that both give 'H2'/);
  // and the fix it names runs
  const lib = aqueous(['H+', 'Cl-']);
  lib.materials.water.species.H2 = { D: 5e-9, mu0: 17.6e3 };
  lib.species.push({ name: 'H2', z: 0, cRef: 1 });
  assert.ok(compile(def([lib])).solve().ok);
});

test('shift() refuses a wave whose segment rounds away late on the clock (a 10 ns ramp at t = 1e9 s became a step, silently), and keeps one it moves exactly', () => {
  const { shift, ramp, pulse } = kit;
  const r = ramp({ from: 0, to: 0.1, duration: 10e-9 });
  // (at 1e9 s the clock's resolution is 2^-23 s = 1.19e-7 s: 1e9 + 1e-8 is 1e9)
  assert.equal(1e9 + 10e-9, 1e9);
  kitError(() => shift(r, 1e9), /^shift: at 1000000000 s the wave's segment from 0 to 1e-8 s \(1e-8 s long\) rounds to 0 s on the clock \(its resolution there 1\.1920928955078125e-7 s\), a step where the wave ramps: run the transient on a local clock near zero/);
  // (and short of a step: 2 µs at 1e9 s rounds by up to 6e-8 s, 3%, past 1e-3)
  kitError(() => shift(ramp({ from: 0, to: 0.1, duration: 2e-6 }), 1e9), /rounds to [0-9.e-]+ s on the clock/);
  // a result's time, as shift(wave, r)
  kitError(() => shift(r, { time: 1e9, kind: 'advance' }), /^shift: at 1000000000 s/);
  // kept: a step (two points at one time) stays a step; segments moved within 1e-3 pass
  const p = shift(pulse({ start: 1e-3, width: 1e-3, amplitude: 1 }), 5);
  assert.deepEqual(p.t, [5.001, 5.001, 5.002, 5.002]);
  assert.deepEqual(shift(r, 1).t, [1, 1 + 10e-9]);
  assert.deepEqual(shift(ramp({ from: 0, to: 1, duration: 1 }), 1e9).t, [1e9, 1e9 + 1]);
});

test('a held voltage and a held current read back as the values given (0.5 V read 0.49999999999999994: V/V_T·V_T), in the result and in its state\'s controls', async () => {
  const { compile, units } = await import('../src2/index.js');
  const { ohmic, semiconductor } = kit;
  const pn = (right) => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 2e-9, hmax: 40e-9 } });
  const dev = pn(ohmic({ V: 0 }));
  const { GAS_CONSTANT, FARADAY } = await import('../src2/constants.js'), VT = (GAS_CONSTANT * 300) / FARADAY;
  assert.notEqual((0.5 / VT) * VT, 0.5, 'the round trip this test is about (V_T at 300 K)');
  const r = dev.solve({ V: { right: 0.5 } });
  assert.ok(r.ok, r.reason);
  assert.equal(r.terminals.right.V, 0.5);
  assert.equal(r.state.controls.V.right, 0.5);
  // (the definition's own V, and a held current at the left)
  assert.equal(pn(ohmic({ V: 0.5 })).solve().terminals.right.V, 0.5);
  const i = pn(ohmic({ I: 0 })).solve({ I: { right: 1.1 } });
  assert.ok(i.ok, i.reason);
  assert.equal(i.state.controls.I.right, 1.1);
  // unscaled: the value is one that scales back to the sample, the shortest; a computed one stays as it is
  const { unscaled } = await import('../src2/unscale.js');
  for (const v of [0.5, 0.3, -0.7, 1e-3, 0.123456789, 1.1, -2.5e-7]) for (const k of [VT, FARADAY]) assert.equal(unscaled(v / k, k), v, `${v} through ${k}`);
  const odd = 0.1234567890123457 / VT;
  assert.equal(unscaled(odd, VT) / VT, odd);
  // (a computed value, 17 digits, keeps its bits: a carried current a switch to I holds is the reading)
  const carried = 0.20456994592759287;
  assert.equal(unscaled(carried / FARADAY, FARADAY), carried);
});

test('an advance handed a waveform wholly in its past warns advance.past-waveform, naming the held value and shift (a second advance with the first one\'s pulse read 0, silently)', async () => {
  const { compile, units } = await import('../src2/index.js');
  const { ohmic, semiconductor, pulse, shift, triangle } = kit;
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 4e-9, hmax: 80e-9 } });
  // (edges with a rise, not jumps: a jump costs advance thousands of steps here)
  const rest = dev.solve(), p = pulse({ start: 1e-9, width: 1e-9, amplitude: 0.3, rise: 0.2e-9 });
  const a = dev.advance({ from: rest, by: 3e-9, V: { right: p } });
  assert.ok(a.ok, a.reason);
  assert.equal(a.warnings.some((w) => w.code === 'advance.past-waveform'), false, 'the pulse inside the call');
  const b = dev.advance({ from: a, by: 3e-9, V: { right: p } });
  assert.ok(b.ok, b.reason);
  const said = b.warnings.filter((w) => w.code === 'advance.past-waveform');
  assert.equal(said.length, 1, JSON.stringify(b.warnings));
  assert.equal(said[0].where, 'V.right');
  assert.match(said[0].message, /^V\.right: the waveform ends at t=2\.20*3?e-9 s, no later than this call's start at t=3e-9 s on the state's clock, so it holds its last value, 0, throughout: the clock is absolute, so if you meant it to start now, shift\(wave, r\) starts a wave at r's time \(said once along a chain of calls: frames of one drive, each handed the whole wave, lose nothing\)$/);
  // the fix it names says nothing; a repeating wave and a held number never warn
  for (const opts of [{ V: { right: shift(p, a) } }, { V: { right: { ...triangle({ from: 0, to: 0.01, period: 1e-9 }), repeat: true } } }, { V: { right: 0.1 } }, { V: { right: { t: [0, 1e-9], values: [0.2, 0.2] } } }]) {
    const c = dev.advance({ from: a, by: 3e-9, ...opts });
    assert.ok(c.ok, c.reason);
    assert.equal(c.warnings.some((w) => w.code === 'advance.past-waveform'), false, JSON.stringify(opts));
  }
});

test('a call from a state its call left inside a waveform, naming none of its terminals, warns advance.waveform-dropped, naming the held value and how to continue; one that passes the wave, or names a value, or follows a finished wave, does not', async () => {
  // (the fable-landing F5: a frame loop written from "continue with advance({ from: r, to, budgetMs })"
  // held a triangle at its first frame's 0.513 V for the rest of the sweep, warnings [])
  const { compile, units } = await import('../src2/index.js');
  const { ohmic, semiconductor, pulse } = kit;
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 4e-9, hmax: 80e-9 } });
  const rest = dev.solve(), p = pulse({ start: 1e-9, width: 1e-9, amplitude: 0.3, rise: 0.2e-9 });
  const dropped = (r) => r.warnings.filter((w) => w.code === 'advance.waveform-dropped');
  // stopped inside the pulse (a to there: a budget's stop is the same state, budgetMs 0 stops after a step)
  const mid = dev.advance({ from: rest, to: 1.5e-9, V: { right: p } });
  assert.ok(mid.ok, mid.reason);
  assert.equal(dropped(mid).length, 0);
  const held = dev.advance({ from: mid, to: 3e-9 });
  const [w] = dropped(held);
  assert.equal(w?.where, 'V.right', JSON.stringify(held.warnings));
  assert.match(w.message, /^V\.right: the call this state came from drove it by a waveform that goes on to t=2\.20*3?e-9 s past where that call stopped, t=1\.5e-9 s, and this call doesn't name right, so it holds the wave's value there, 0\.3, throughout: to continue the wave, pass it again \(advance\(\{ from: r, to, V: \{ right: wave \}, budgetMs \}\), as each frame of a loop does\); to hold it, name the value \(V: \{ right: 0\.3 \}\)$/);
  assert.ok(Math.abs(held.terminals.right.V - 0.3) < 1e-12, 'held, as it says');
  // the same from a budget's stop
  const cut = dev.advance({ from: rest, to: 3e-9, V: { right: p }, budgetMs: 0 });
  assert.ok(cut.ok && cut.done === false, JSON.stringify(cut.warnings));
  assert.equal(dropped(dev.advance({ from: cut, to: 3e-9, budgetMs: 0 })).length, 1, 'a frame that drops the wave');
  // what says nothing: the wave passed again, a value named, a call after a finished wave, and the next call along
  for (const opts of [{ V: { right: p } }, { V: { right: 0.3 } }, { I: { right: 0 } }]) assert.equal(dropped(dev.advance({ from: mid, to: 3e-9, ...opts })).length, 0, JSON.stringify(opts));
  const done = dev.advance({ from: rest, to: 3e-9, V: { right: p } });
  assert.equal(dropped(dev.advance({ from: done, by: 1e-9 })).length, 0, 'the wave over');
  assert.equal(dropped(dev.advance({ from: held, by: 1e-9 })).length, 0, 'said once');
});

test('a verb\'s "not an option" list leaves out what it refuses as planned (light, until), and the planned ones say "planned, not built yet", not the draft\'s or src2\'s', async () => {
  const { compile, units } = await import('../src2/index.js');
  const { ohmic, semiconductor } = kit;
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } });
  const message = (f) => { try { f(); } catch (e) { return e.message; } assert.fail('not refused'); };
  const s = message(() => dev.solve({ bogus: 1 })), a = message(() => dev.advance({ by: 1e-9, bogus: 1 }));
  assert.match(s, /^solve: "bogus" is not an option \(solve takes from, V, I, R, newtonOnly, budgetMs, numerics\)$/);
  assert.match(a, /^advance: "bogus" is not an option \(advance takes from, by, to, V, I, R, record, rtol, maxStep, method, step, budgetMs, numerics, promise\)$/);
  for (const m of [message(() => dev.solve({ light: { sun: 1 } })), message(() => dev.advance({ by: 1e-9, until: {} })), message(() => dev.advance({ by: 1e-9, record: 'steps' })), message(() => compile({}, { extensions: {} }))]) {
    assert.match(m, /planned, not built yet/);
    assert.doesNotMatch(m, /src2|the draft's/);
  }
});

test('an electrode\'s draw names each reaction by its index on the face and its equation, as faceReactions do (it read the solver\'s key, "bv0@0")', async () => {
  const { compile } = await import('../src2/index.js');
  const { aqueous, metal, ohmic, bath, AgAgCl } = kit;
  const r = compile({ T: 298.15, library: [aqueous(['Fe3+', 'Fe2+', 'K+', 'Cl-'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-4, grid: { hmin: 5e-9, hmax: 5e-6 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge: { E: 0.2, vs: { ...AgAgCl, at: { 'Cl-': 1000 } } } }, diffuse: { epsr: 78.4 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-4, alpha: 0.5 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.3 }), right: bath({ 'Fe3+': 1, 'Fe2+': 1, 'K+': 100, 'Cl-': 105 }, { reference: AgAgCl, V: 0 }) } }).solve();
  assert.ok(r.ok, r.reason);
  const draw = r.electrodes['Pt|sol'].draw;
  assert.deepEqual(draw.map((d) => [d.reaction, d.equation, d.species]), [[0, 'Fe3+ + e- = Fe2+', 'Fe3+'], [0, 'Fe3+ + e- = Fe2+', 'Fe2+']]);
  assert.equal(r.interfaces['Pt|sol'].rates[draw[0].reaction].equation, draw[0].equation);
});

test('polarization() at a port names each reaction by its equation, as at a face (it read "reaction 0")', async () => {
  const { compile } = await import('../src2/index.js');
  const { aqueous, bath, AgAgCl, polarization } = kit;
  const lib = aqueous(['Fe2+', 'Na+', 'Cl-', 'OH-', 'H+'], { epsr: 0 });
  lib.materials.water.species.O2 = { D: 2e-9, mu0: 16.4e3 };
  const dev = compile({ T: 298.15, library: [lib], species: [{ name: 'O2', z: 0, cRef: 1 }, { name: 'e-', z: -1 }],
    regions: [{ name: 'film', material: 'water', length: 1e-3 }],
    contacts: { left: bath({ 'Fe2+': 1e-3, 'Na+': 100, 'Cl-': 100.002, 'OH-': 1e-4, 'H+': 1e-4, O2: 0.25 }, { reference: AgAgCl, V: 0 }) },
    ports: { iron: { region: 'film', terminal: 'e-', V: -0.5, area: 1 / 100e-6, reactions: [{ equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5 }, { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O: -237.13e3 }, k0: 3e-9, alpha: 0.125 }] } } });
  const r = dev.solve();
  assert.ok(r.ok, r.reason);
  const p = polarization(r, { port: 'iron', x: 5e-4 }, [-0.6, -0.5]);
  assert.deepEqual(p.reactions.map((q) => q.equation), ['Fe2+ + 2 e- = Fe(s)', 'O2 + 2 H2O + 4 e- = 4 OH-']);
});

test('a c0 that isn\'t neutral in a strictly neutral region is refused at a cold advance, naming the region, the charge and a balancing c0 (its cold advance failed on a current\'s error); a cold solve, which reads it as a seed, is not', async () => {
  const { compile } = await import('../src2/index.js');
  const { FARADAY: F } = await import('../src2/constants.js');
  const { aqueous, bath, tabulate } = kit;
  const cell = (c0, region = {}) => { const k = region.fixedCharge ? 20 : 10; return { T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4, c0, ...region }],
    contacts: { left: bath({ 'K+': k, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }), right: bath({ 'K+': k, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }) } }; };
  const refused = (def, re) => {
    const dev = compile(def);
    assert.throws(() => dev.advance({ by: 1e-6 }), (e) => { assert.equal(e.name, 'CallError'); assert.match(e.message, re); return true; });
    // (a cold solve reads c0 as a seed, keeping only sealed totals: it answers, as before)
    assert.ok(dev.solve().ok);
    // (and an advance from a state doesn't start at c0)
    assert.ok(dev.advance({ from: dev.solve(), by: 1e-6 }).ok);
  };
  refused(cell({ 'K+': 10, 'Cl-': 11 }), /^advance: a cold start begins at each region's c0, and regions\[0\]\.c0: at x = 0 m its charge, Σ z·c0, is -1\.000 mol\/m³, but 'water' is strictly neutral \(ε = 0\) and every charged species there has a c0: make it neutral \(Cl- at 10 mol\/m³ there would balance it\), leave one charged species' c0 out to follow neutrality from its contact's level, or start from a state/);
  // a profile off neutrality only in its middle: named where
  const bump = tabulate((x) => 10 + 5 * Math.exp(-(((x - 5e-5) / 1e-5) * ((x - 5e-5) / 1e-5))), { x0: 0, x1: 1e-4, n: 101 });
  refused(cell({ 'K+': bump, 'Cl-': 10 }, { grid: { hmax: 2e-6 } }), /regions\[0\]\.c0: at x = [0-9.e-]+ m its charge/);
  // a fixed charge counts
  refused(cell({ 'K+': 10, 'Cl-': 10 }, { fixedCharge: -F * 10 }), /Σ z·c0 with the fixed charge, is -10\.00 mol\/m³, .*make it neutral \(balance it\)/);
  // what starts: neutral (as a profile too), a fixed charge balanced, a counter-ion left out
  for (const def of [cell({ 'K+': 10, 'Cl-': 10 }), cell({ 'K+': bump, 'Cl-': bump }, { grid: { hmax: 2e-6 } }), cell({ 'K+': 20, 'Cl-': 10 }, { fixedCharge: -F * 10 }), cell({ 'K+': bump }, { grid: { hmax: 2e-6 } })]) {
    const a = compile(def).advance({ by: 1e-6 });
    assert.ok(a.ok, a.reason);
  }
});

test('messages speak the API, not the build: a bound said, a profile planned, a window in device x, a layer\'s law and a held current\'s amount without src2\'s files or indices', async () => {
  const { compile, units } = await import('../src2/index.js');
  const { ohmic, semiconductor, aqueous, bath, metal } = kit;
  const INTERNAL = /src2|slice|[a-z]\.js\b|a0-face|combination \d|the draft's/;
  const said = (f) => { try { const r = f(); return r.reason ?? r.warnings?.map((w) => w.message).join(' | '); } catch (e) { return e.message; } };
  const pn = (extra = {}) => ({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 2e-9, hmax: 40e-9 }, ...extra });
  const messages = {
    // (1000001 is an integer: the bound was unsaid)
    z: said(() => compile({ ...pn(), species: [{ name: 'X', z: 1000001 }] })),
    kf: said(() => compile(pn({ bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: { x: [0, 2e-6], values: [1e8, 1e8] } } }] }))),
    // a port in the second region: its window in device x, as written, not metres into the region
    reach: said(() => compile(pn({ ports: { tap: { region: 'p', window: [1.5e-6, 2e-6], V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } } } }))),
    width: said(() => compile(pn({ ports: { tap: { region: 'p', window: [1.5e-6, 1.5e-6], V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } } } }))),
    debye: said(() => { const d = pn({ grid: undefined }); d.regions[0].length = 1; d.regions[1].length = 1; return compile(d).solve(); }),
    wave: said(() => compile(pn({ contacts: { left: ohmic({ V: 0 }), right: { ...ohmic({ V: 0 }), V: { t: [0, 1], values: [0, 1] } } } }))),
  };
  // a plate charged by a held current: no steady state, said in the definition's words
  const lib = aqueous(['Na+', 'Cl-'], { epsr: 0 });
  messages.charging = said(() => compile({ T: 298.15, library: [lib], regions: [{ name: 'film', material: 'water', length: 1e-4 }], contacts: { left: bath({ 'Na+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }) },
    ports: { plate: { region: 'film', terminal: 'Cl-', V: 0, area: 1e4, capacitance: { C: 0.2, zeroCharge: 0 } } } }).solve({ I: { plate: 1 } }));
  for (const [k, m] of Object.entries(messages)) {
    assert.equal(typeof m, 'string', k);
    assert.doesNotMatch(m, INTERNAL, `${k}: ${m}`);
  }
  assert.match(messages.z, /species\[0\]\.z \(charge number\) must be an integer, \|z\| ≤ 1e6, got 1000001/);
  assert.match(messages.kf, /kf\.Si: a rate constant ≥ 0 per material \(a profile across the region is planned for 2\.x, not built yet\)/);
  assert.match(messages.reach, /the window \[0\.0000015, 0\.000002\] reaches the right contact, .*end the window short of the contact \(window: \[x0, x1\] with x1 < 0\.000002,/);
  assert.match(messages.width, /the window \[0\.0000015, 0\.0000015\] has no width/);
  assert.match(messages.debye, /the error law measured for such layers would give/);
  assert.match(messages.wave, /\.V: a waveform is a control .*not part of the device/); // (the facade's own; definition.js's, for the internal API, now says the same)
  assert.match(messages.charging, /^the held current at plate changes a conserved amount at 1\.000e\+0 A\/m² of charge \(what passes in has no way out: a plate or a sealed store charging\): there is no steady state \(advance it\)/);
});

test('hodgkinHuxley({ T, area }) writes a port\'s per-volume links (1.x\'s area), G times area, and no gating, so it spreads into a port', () => {
  const { hodgkinHuxley } = kit;
  const T = 291.65, area = 2 / 238e-6, face = hodgkinHuxley({ T }), port = hodgkinHuxley({ T, area });
  assert.deepEqual(Object.keys(port).sort(), ['gates', 'species']);
  assert.deepEqual(port.gates, face.gates);
  for (const [s, link] of Object.entries(face.species)) {
    assert.equal(port.species[s].G, link.G * area, s);
    assert.deepEqual({ ...port.species[s], G: 0 }, { ...link, G: 0 }, s);
  }
  // 120 mS/cm² of Na⁺ on 8403 m²/m³ of membrane: 1.008e7 S/m³
  assert.ok(Math.abs(port.species['Na+'].G - 1200 * 2 / 238e-6) < 1e-6 * port.species['Na+'].G);
  kitError(() => hodgkinHuxley({ T, area: -1 }), /^hodgkinHuxley: area is the membrane per volume of a port's window \(m²\/m³; 2\/a for an axon of radius a\), got -1/);
});

test('an inner plane given no adsorbates is refused saying it would be a capacitor in series with the face\'s, and how to fold it in', async () => {
  const { compile } = await import('../src2/index.js');
  const { aqueous, metal, ohmic, bath } = kit;
  const def = (inner) => ({ T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-4, grid: { hmin: 5e-9, hmax: 5e-6 } }],
    interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge: -1.2 }, diffuse: { epsr: 78.4 }, inner } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }) } });
  assert.throws(() => compile(def({ right: { C: 1 } })), /inner\.right\.adsorbates must map a species to \{ mu0, sites, g, k \}: an inner plane is where a species adsorbs\. With none it holds no charge, and its gap is a capacitor in series with the face's: fold it into the face's capacitance\.C \(1\/C = 1\/C_face \+ 1\/1\)/);
});

test('dev.terminals lists left and right for a device with no contacts (walls), as its docs now say, and a drive there is refused saying nothing passes', async () => {
  const { compile } = await import('../src2/index.js');
  const dev = compile({ T: 300, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { m: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } }, regions: [{ name: 'a', material: 'm', length: 1e-6, c0: { X: 1 } }] });
  assert.deepEqual(dev.terminals, ['left', 'right']);
  assert.throws(() => dev.solve({ V: { left: 0.1 } }), (e) => { assert.equal(e.name, 'CallError'); assert.match(e.message, /^solve: V\.left: nothing passes it/); return true; });
  assert.equal(dev.solve().terminals.left.current, 0);
});

test('a result names its species, each { name, z } in the definition\'s order, as plain data: a posted copy keeps them, a failed result has them too', async () => {
  const { compile } = await import('../src2/index.js');
  const { plating } = await import('./uncharged-fixtures.js');
  const dev = compile(plating()), r = dev.solve({ I: { left: 0 } });
  const want = [{ name: 'Ag+', z: 1 }, { name: 'NO3-', z: -1 }, { name: 'e-', z: -1 }];
  assert.deepEqual(r.species, want);
  assert.deepEqual(structuredClone(r).species, want, 'it survives a postMessage');
  // (on every verb's result: a failed one, an impedance)
  const failed = dev.solve({ from: r, V: { left: 3 }, newtonOnly: true, numerics: { maxIterations: 1 } });
  assert.equal(failed.ok, false);
  assert.deepEqual(failed.species, want);
  assert.deepEqual(dev.impedance({ from: r, terminal: 'left', f: [1] }).species, want);
  // (a copy is the result's, not the device's: editing it changes neither)
  r.species[0].z = 7;
  assert.equal(dev.solve({ I: { left: 0 } }).species[0].z, 1);
});
