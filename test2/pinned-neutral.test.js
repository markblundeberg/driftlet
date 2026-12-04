// A pinned plate at the neutral end's alignment, a contact's phi: { type: 'pinned', zeroCharge: 'neutral' }
// (definition.js neutralPlan, alignment.js): V − φ at the end where its box holds no charge at
// equilibrium, computed once at compile. With every species there held it is what 'bulk' is (the end
// box neutral, the field's charge on the contact at V), so the two give one answer; beyond that it
// counts what equilibrium fixes at the end (a rate link's species at its outside level, a minority a
// recombination ties to the held majority, a trap's states at their captures' zero affinity) and
// refuses by name what it doesn't (a blocked ion that moves: the whole device sets its amount there).
// The trapped junction's own checks (the twin, the closed form at N_t = N_D) are in
// test2/recombination.test.js, the claim's devices in test2/equilibrium-devices.js.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { compile as compilePublic } from '../src2/index.js';
import { describe } from '../src2/describe.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { advance } from '../src2/advance.js';
import * as fx from './slice-fixtures.js';
import { trapped } from './recombination-fixtures.js';

const ok = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} against ${b} (${a - b})`);
const rel = (a, b) => Math.abs(a - b) / Math.abs(b);
const pinnedNeutral = (c) => ({ ...c, phi: 'pinned', zeroCharge: 'neutral' });

// The p-n diode with SRH at 0.5 V, both carriers held at both contacts: 'bulk' and the neutral plate
// are one device. The alignment is a bisection to the last bit of the end box's charge, 'bulk''s the
// Newton solve of its neutrality row, so the two agree to rounding: measured, zeroCharge 2.2e-16 V off
// 'bulk''s V − φ at the end, the current 2.6e-15, φ 1.7e-16 V, Y 4e-16 and the jump's impulse 2e-14
// relative. The bounds below are a few hundred ulps (a planted 1e-12 V shift of the alignment
// moves the current 2e-11: alignment.js's plant, the report).
test('every species held: the neutral plate is \'bulk\' — its alignment, the steady state, Y and a jump\'s impulse, to rounding', () => {
  const def = { ...fx.diode({ Va: 0.5 }), bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }] };
  const pin = { ...def, contacts: { left: pinnedNeutral(def.contacts.left), right: pinnedNeutral(def.contacts.right) } };
  const mb = compile(def), mp = compile(pin), sb = ok(solve(mb, null), "'bulk'"), sp = ok(solve(mp, null), 'neutral plate');
  const b = solution(mb, sb.state), p = solution(mp, sp.state), n = b.x.length - 1;
  near(mp.spec.contacts.left.phi.zeroCharge, b.terminals.left.V - b.phi[0], 4e-15, 'left: the alignment against \'bulk\'\'s V − φ at the end');
  near(mp.spec.contacts.right.phi.zeroCharge, b.terminals.right.V - b.phi[n], 4e-15, 'right: the alignment against \'bulk\'\'s');
  assert.ok(rel(p.terminals.left.current, b.terminals.left.current) <= 1e-13, `the current: ${p.terminals.left.current} against ${b.terminals.left.current}`);
  for (let k = 0; k <= n; k++) near(p.phi[k], b.phi[k], 1e-14, `φ at node ${k}`);
  const omegas = [1e3, 1e7, 1e10], Yb = impedance(mb, sb.state, { omegas, terminals: ['left', 'right'] }), Yp = impedance(mp, sp.state, { omegas, terminals: ['left', 'right'] });
  for (let k = 0; k < Yb.Y.re.length; k++) {
    const m = Math.hypot(Yb.Y.re[k], Yb.Y.im[k]);
    assert.ok(Math.hypot(Yp.Y.re[k] - Yb.Y.re[k], Yp.Y.im[k] - Yb.Y.im[k]) <= 1e-13 * m, `Y[${k}]: ${Yp.Y.re[k]} + ${Yp.Y.im[k]}i against ${Yb.Y.re[k]} + ${Yb.Y.im[k]}i`);
  }
  const jump = (m, s) => ok(advance(m, { ...s.state, time: 0 }, { V: { left: 0.3 } }, { t1: 1e-30, step: 1e-30 }), 'a jump').state.impulses[0].terminals.left.charge;
  const qb = jump(mb, sb), qp = jump(mp, sp);
  assert.ok(rel(qp, qb) <= 1e-12, `the jump's impulse: ${qp} against ${qb}`);
});

test('in the public spelling, phi: { type: \'pinned\', zeroCharge: \'neutral\' }, and describe() says where it put the plate', () => {
  const d = fx.diode({ Va: 0.2 });
  const pub = { ...d, version: 2, contacts: { left: { ...d.contacts.left, phi: { type: 'pinned', zeroCharge: 'neutral' } }, right: d.contacts.right } };
  const r = compilePublic(pub).solve(), b = compilePublic({ ...d, version: 2 }).solve();
  ok(r, 'public'); ok(b, "public 'bulk'");
  assert.ok(rel(r.terminals.left.current, b.terminals.left.current) <= 1e-13, `${r.terminals.left.current} against ${b.terminals.left.current}`);
  assert.match(describe(pub), /left: held at 0\.2 V \(terminal e-\); exchanges e-, h\+; φ pinned at zeroCharge 0\.9404 V \(the end's neutral alignment, computed\)/);
});

// A rate link's species counts at its outside level, where the link passes nothing (at equilibrium
// every link does): the holes of an n base leaving by a surface velocity, offset 0.05 V, align the plate
// where 'bulk' with the holes held at that offset would. A minority that a recombination running at the
// end ties to the held majority (SRH, e⁻ + h⁺ = 0) counts at that reaction's zero affinity: the electrons
// alone held, 0.05 V off the terminal, align where 'bulk' holding both at that offset does. (On a base
// doped at 1e10 cm⁻³ the holes are a third of the carriers, so the offset moves the alignment by 14 mV;
// read wrong, or the tie's sign flipped, the alignment moves past these bounds: the report's plants)
test('a rate link\'s species at its outside level, a minority tied to the held majority at zero affinity: each where \'bulk\' holding it there aligns', () => {
  const ND = fx.perCm3(1e10), r = fx.resistor({ ND, L: 1e-6, V: 0, carriers: ['e-', 'h+'] });
  const zc = (right, reactions) => compile({ ...r, ...(reactions && { bulkReactions: reactions }), contacts: { ...r.contacts, right } }).spec.contacts.right.phi.zeroCharge;
  const bulkAt = (offset, eOffset = 0) => {
    const right = { ...r.contacts.right, species: { 'e-': { type: 'equilibrium', offset: eOffset }, 'h+': { type: 'equilibrium', offset } } };
    const m = compile({ ...r, contacts: { ...r.contacts, right } }), s = ok(solve(m, null), "'bulk'"), sol = solution(m, s.state);
    return sol.terminals.right.V - sol.phi.at(-1);
  };
  const offset = 0.05, linked = zc(pinnedNeutral({ ...r.contacts.right, species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'velocity', v: 1e3, offset } } }));
  near(linked, bulkAt(offset), 2e-15, 'holes by a velocity at offset 0.05 V');
  assert.ok(Math.abs(linked - bulkAt(0)) > 1e-2, `the offset counts: ${linked - bulkAt(0)} V`);
  const srh = [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }];
  const tied = { V: 0, terminal: 'e-', species: { 'e-': { type: 'equilibrium', offset } } };
  near(zc(pinnedNeutral(tied), srh), bulkAt(offset, offset), 2e-15, 'the electrons alone held at 0.05 V under SRH, the holes tied');
  // (without a recombination at the end the holes are the device's to place: refused, below)
  assert.throws(() => zc(pinnedNeutral(fx.ohmic(0, ['e-']))), (e) => e instanceof SliceError && /'h\+' moves and is blocked here/.test(e.message));
});

test('refused by name, with why and what to give: a blocked ion that moves, held levels that admit no equilibrium through the trap, a capacitor', () => {
  // Ag | AgNO₃ | Ag with NO₃⁻ blocked: its amount at the end is set by the whole cell (its total,
  // conserved), not by the contact; in the public spelling, the path inside phi
  const sp = [{ name: 'Ag+', z: 1, cRef: 1000 }, { name: 'NO3-', z: -1, cRef: 1000 }];
  const mats = { water: { epsr: 78.5, species: { 'Ag+': { D: 1.6e-9, mu0: 0 }, 'NO3-': { D: 1.9e-9, mu0: 0 } } } };
  const ag = (phi) => ({ V: 0, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi });
  const cell = (c) => ({ T: 298.15, species: sp, materials: mats, regions: [{ name: 'cell', material: 'water', length: 20e-9, c0: { 'Ag+': 1, 'NO3-': 1 } }], contacts: { left: c, right: c }, grid: { hmin: 1e-9, hmax: 2e-9 } });
  assert.throws(() => compilePublic({ ...cell(ag({ type: 'pinned', zeroCharge: 'neutral' })), version: 2 }), (e) => e.name === 'DefinitionError' &&
    /^contacts\.left\.phi\.zeroCharge: 'neutral' aligns the plate where the end of 'cell' is neutral at equilibrium, but 'NO3-' moves and is blocked here, so its amount at the end is the whole device's to set .*Give zeroCharge a number \(V − φ at the end where the plate holds no charge, V\), or phi: 'uncharged' where the material continues past the contact/.test(e.message));
  // 'bulk' there: the refusal says why the neutral plate can't place it, and names the others first
  assert.throws(() => compilePublic({ ...cell(ag('bulk')), version: 2 }), (e) => e.name === 'DefinitionError' &&
    /Give phi: 'uncharged' where the material continues past the contact .*phi: \{ type: 'pinned', zeroCharge \} \(a number\), .*\. A plate at zeroCharge: 'neutral' can't place this end: 'NO3-' moves and is blocked here/.test(e.message));
  // the trapped junction with its electrons held 0.1 V off its holes at the left contact: the two
  // captures put the filled state's level 0.1 V apart, no equilibrium for the plate to align to
  const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16), t = trapped(fx.diode({ NA, ND }), { Nt: fx.perCm3(1e12), tauN: 1e-8, tauP: 1e-8, doping: [-NA, ND] });
  t.contacts.left.species['e-'] = { type: 'equilibrium', offset: -0.1 };
  assert.throws(() => compile(t), (e) => e instanceof SliceError && /^contacts\.left\.zeroCharge: 'neutral' aligns the plate where the end is neutral at equilibrium, but the levels this contact holds aren't in equilibrium with each other through bulkReactions\[\d\] \((e- \+ X0 = X-|X- \+ h\+ = X0)\), whose affinity at the end would be -?3\.8\d RT: there is no equilibrium at this end to align to/.test(e.message));
  // a capacitor's zeroCharge is its metal's
  const plates = fx.salt({});
  assert.throws(() => compile({ ...plates, contacts: { ...plates.contacts, left: { ...plates.contacts.left, zeroCharge: 'neutral' } } }), (e) => /zeroCharge: 'neutral' aligns a pinned plate .*a capacitor's zeroCharge is its metal's point of zero charge, a number/.test(e.message));
});

test('\'bulk\' beside a trap\'s states names the neutral plate first, and a bath beside an immobile site takes it', () => {
  const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16), t = trapped(fx.diode({ NA, ND }), { Nt: fx.perCm3(1e12), tauN: 1e-8, tauP: 1e-8, doping: [-NA, ND] });
  for (const side of ['left', 'right']) t.contacts[side] = { ...t.contacts[side], phi: 'bulk' };
  delete t.contacts.left.zeroCharge; delete t.contacts.right.zeroCharge;
  assert.throws(() => compilePublic({ ...t, version: 2 }), (e) => e.name === 'DefinitionError' &&
    /but 'X-' is blocked \(not held at this contact\): .*Give a metal plate, an electrode: phi: \{ type: 'pinned', zeroCharge: 'neutral' \} \(aligned once, at compile, where this end is neutral at equilibrium: what 'bulk' is with every species held; in the kit, ohmic\(\{ V, phi: \{ type: 'pinned', zeroCharge: 'neutral' \} \}\)\); or phi: 'uncharged'/.test(e.message));
  // a bath of NaCl beside immobile binding sites S⁻ ⇌ SNa (S⁻ + Na⁺ = SNa) it doesn't list: refused as
  // 'bulk', the neutral plate named first; given it, the sites sit at the binding's zero affinity there
  const cell = (left) => ({ version: 2, T: 298.15,
    species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'S-', z: -1, cRef: 10 }, { name: 'SNa', z: 0, cRef: 10 }],
    materials: { water: { epsr: 78.5, species: { 'Na+': { D: 1.3e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 }, 'S-': { D: 0, mu0: 0 }, SNa: { D: 0, mu0: -2e3 } } } },
    regions: [{ name: 'gel', material: 'water', length: 1e-6, c0: { 'Na+': 105, 'Cl-': 100, 'S-': 5, SNa: 5 } }],
    bulkReactions: [{ equation: 'S- + Na+ = SNa', kf: { water: 1 } }],
    contacts: { left, right: { V: 0, terminal: 'Na+', phi: 'uncharged', species: { 'Na+': { type: 'equilibrium', offset: 0 } } } }, grid: { hmin: 2e-9, hmax: 5e-8, ratio: 1.3 } });
  const salt = { c: { 'Na+': 100, 'Cl-': 100 }, reference: 'phi' };
  assert.throws(() => compilePublic(cell({ bath: salt, V: 0 })), (e) => e.name === 'DefinitionError' &&
    /^contacts\.left\.bath: it leaves out 'S-', a charged species of 'gel' \(ε > 0\), .*Give the contact a plate at its neutral end's alignment, \{ \.\.\.bath\(c, \{ … \}\), phi: \{ type: 'pinned', zeroCharge: 'neutral' \} \}/.test(e.message));
  const dev = compilePublic(cell({ bath: salt, V: 0, phi: { type: 'pinned', zeroCharge: 'neutral' } }));
  assert.match(describe(cell({ bath: salt, V: 0, phi: { type: 'pinned', zeroCharge: 'neutral' } })), /left: .*φ pinned at zeroCharge -?\d.* V \(the end's neutral alignment, computed\)/);
  ok(dev.solve(), 'the gel beside its bath');
});
