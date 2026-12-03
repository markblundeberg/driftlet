// The equilibrium claim: on an admitted mesh, at equilibrium, a discretized driftlet device carries
// no current and answers as a passive, reciprocal network, to rounding, not to the grid's error. Its
// checks (test2/equilibrium-claim.js: current, reciprocity, passivity, dissipation, storage, dc) on one
// device per feature (test2/equilibrium-devices.js), each on a coarse mesh, most with a third terminal
// (a port), where Onsager's symmetry has content beyond Kirchhoff and the gauge. Then the contact
// that broke it, 'bulk' at ε > 0 beside a charged species it doesn't hold, now refused by name, and
// its two remedies passing. Each check was shown catching a planted defect (the report lists them:
// draw.js's 91f8654 reverted, a Maxwell–Stefan cross term's sign, Break 1 on the tree before this
// piece, an SG flux off by an ulp's worth, the dissipation helper's cross-section).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { compile as compilePublic } from '../src2/index.js';
import { SliceError } from '../src2/definition.js';
import { equilibriumClaim, show, hermitianRange, TOL } from './equilibrium-claim.js';
import { claimDevices, OMEGAS } from './equilibrium-devices.js';
import { aqueous, bath } from '../src2/kit.js';
import * as fx from './slice-fixtures.js';

// a device's checks: every one ran and passed, but those named in notCovered, which must refuse with
// the reason given (a gap of the check's, not of the device: if it's covered one day, this says so)
function claims(name, def, omegas, { notCovered = {}, terminals } = {}) {
  const r = equilibriumClaim(def, { omegas });
  assert.ok(r.checks.length, `${name}: ${r.reason}`);
  for (const c of r.checks) {
    if (notCovered[c.name]) assert.ok(!c.pass && notCovered[c.name].test(c.at), `${name}, ${c.name}: expected not covered (${notCovered[c.name]}), got ${c.pass ? 'a pass' : c.at}`);
    else assert.ok(c.pass, `${name}:\n${show(r)}`);
  }
  const want = ['current', 'passivity', 'dissipation', 'storage', ...(r.terminals.length > 1 ? ['reciprocity'] : []), ...(omegas.includes(0) ? ['dc'] : [])];
  assert.deepEqual(r.checks.map((c) => c.name).sort(), want.sort(), `${name}: the checks run`);
  if (terminals) assert.equal(r.terminals.length, terminals, `${name}: terminals`);
  return r;
}

test('the equilibrium claim, feature by feature: I = 0, Y = Yᵀ, (Y + Yᴴ)/2 ⪰ 0, Re Y the dissipation, the store convex and Y(0) the solves\', each to rounding on a coarse mesh', () => {
  const devices = claimDevices();
  // (Maxwell–Stefan's liquid: its closure puts unknowns outside the node blocks, which storageInertia
  // doesn't cover, and its ω = 0 is refused by impedance (singular there): both the report's findings)
  const special = { 'Maxwell–Stefan: a concentrated Li⁺ X⁻ in S, a port on X⁻': { notCovered: { storage: /outside its node blocks/ } } };
  let ports = 0;
  for (const [name, { def, omegas }] of Object.entries(devices)) {
    const r = claims(name, def, omegas ?? OMEGAS, special[name]);
    if (r.terminals.length >= 3) ports++;
  }
  // (the features the brief names, each here, and most with three terminals or more)
  assert.ok(Object.keys(devices).length >= 19 && ports >= 14, `${Object.keys(devices).length} devices, ${ports} with three terminals or more`);
});

test('Break 1: phi \'bulk\' on an ε > 0 end beside a charged species it doesn\'t hold is refused by name, with its remedies; \'uncharged\' and a pinned plate pass the claim', () => {
  // Ag | 1 mM AgNO₃, 20 nm | Ag, NO₃⁻ blocked: before this piece Re Y < 0 from 1e8 to 1e11 rad/s
  // (−7.4% of |Y| at 1e9), storage 2 negative, a 3-port Y unsymmetric by 3.9e-4, all with ok: true.
  // The end box's neutrality stood in for its Gauss law while the field's charge landed on the plate
  // at V; with NO₃⁻ free to move there, φ at the end floated off V and the contact did unbooked work
  const sp = [{ name: 'Ag+', z: 1, cRef: 1000 }, { name: 'NO3-', z: -1, cRef: 1000 }];
  const mats = { water: { epsr: 78.5, species: { 'Ag+': { D: 1.6e-9, mu0: 0 }, 'NO3-': { D: 1.9e-9, mu0: 0 } } } };
  const ag = (phi, extra = {}) => ({ V: 0, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi, ...extra });
  const cell = (left, right = left) => ({ T: 298.15, species: sp, materials: mats, regions: [{ name: 'cell', material: 'water', length: 20e-9, c0: { 'Ag+': 1, 'NO3-': 1 } }], contacts: { left, right }, grid: { hmin: 1e-9, hmax: 2e-9 } });
  const refusal = /^contacts\.left\.phi: 'bulk' holds the end of 'cell' \(ε > 0\) neutral in place of its Gauss law, .*but 'NO3-' is blocked \(not held at this contact\): φ at the end would float with it .*Give phi: 'neutral' where the material continues past the contact .*phi: \{ type: 'pinned' \} with zeroCharge \(a number\), or a capacitive φ law.*\. A plate at zeroCharge 'neutral' can't place this end: 'NO3-' moves and is blocked here/;
  assert.throws(() => compile(cell(ag('bulk'))), (e) => e instanceof SliceError && refusal.test(e.message));
  // a rate link is as loose as a wall: NO₃⁻ passed by a conductance
  assert.throws(() => compile(cell({ ...ag('bulk'), species: { 'Ag+': 'equilibrium', 'NO3-': { type: 'conductance', G: 10, offset: 0 } } })), (e) => /but 'NO3-' is passed by a conductance link: /.test(e.message));
  // in the public spelling, through the facade: 'uncharged', the pinned law's zeroCharge inside it, a capacitance
  assert.throws(() => compilePublic({ ...cell(ag('bulk')), version: 2 }), (e) => e.name === 'DefinitionError' &&
    /Give phi: 'uncharged' where the material continues past the contact .*phi: \{ type: 'pinned', zeroCharge \} \(a number\), or a capacitive φ law, capacitance: \{ C, zeroCharge \}/.test(e.message));
  // held, NO₃⁻ makes it an auto-aligned plate again (both ions at their levels: admitted)
  compile(cell({ ...ag('bulk'), species: { 'Ag+': 'equilibrium', 'NO3-': { type: 'equilibrium', offset: 0 } } }));
  // at ε = 0 every box is neutral and nothing lands on the plate: unchanged
  compile({ ...cell(ag('bulk')), materials: { water: { ...mats.water, epsr: 0 } } });
  // the remedies pass the claim: 'uncharged' (zero field at the end) and a pinned plate, two terminals
  // and three (a port mid-cell)
  const mid = { name: 'mid', region: 'cell', from: 8e-9, to: 12e-9, V: 0, terminal: 'Ag+', species: { 'Ag+': { type: 'conductance', G: 1e4 } }, capacitance: { C: 0.1, zeroCharge: 0 }, area: 1e6 };
  for (const [name, left, right] of [['uncharged', ag('neutral'), ag('neutral')], ['pinned', ag('pinned', { zeroCharge: 0 }), ag('pinned', { zeroCharge: 0 })], ['uncharged | capacitive', ag('neutral'), ag({ type: 'capacitive', C: 0.2 }, { zeroCharge: 0.05 })]]) {
    claims(`${name}, two terminals`, cell(left, right), [0, ...[-2, 2, 6, 8, 9, 10, 11, 12].map((k) => 10 ** k)]);
    claims(`${name}, a port mid-cell`, { ...cell(left, right), ports: [mid] }, [0, ...[-2, 2, 6, 8, 9, 10, 11, 12].map((k) => 10 ** k)], { terminals: 3 });
  }
});

test('an immobile ion that nothing makes or takes is fixed charge: beside it a \'bulk\' end is admitted and passes the claim; one a reaction moves, or light makes, is refused', () => {
  // the resistor's silicon with an immobile cation T at 1e-3 of the doping, unheld at the ohmic ends
  const r = fx.resistor({ V: 0 });
  const withT = (extra = {}) => ({ ...r, species: [...r.species, { name: 'T', z: 1, cRef: 1 }], materials: { Si: { ...r.materials.Si, species: { ...r.materials.Si.species, T: { D: 0, mu0: 0 } } } },
    regions: [{ ...r.regions[0], c0: { T: 1e-3 * fx.perCm3(1e16) } }], grid: { hmin: 5e-8, hmax: 1e-7 }, ...extra });
  claims('an immobile T', withT(), [0, 1, 1e6, 1e9, 1e12]);
  // (T made by a reaction, or by light, moves in the end box: loose there)
  assert.throws(() => compile(withT({ species: [...withT().species, { name: 'U', z: 1, cRef: 1 }], materials: { Si: { ...withT().materials.Si, species: { ...withT().materials.Si.species, U: { D: 0, mu0: 0 } } } }, bulkReactions: [{ equation: 'T = U', kf: { Si: 1 } }] })),
    (e) => /but 'T' is blocked \(not held at this contact\) and 'U' is blocked/.test(e.message));
  assert.throws(() => compile(withT({ light: [{ name: 'lamp', material: 'Si', rate: 1e-9, makes: { T: 1, 'e-': 1 } }] })), (e) => /but 'T' is blocked/.test(e.message));
});

test('a bath on an ε > 0 end that seals a charged species is refused by name, phi: \'uncharged\' its remedy; one holding every ion stays \'bulk\'', () => {
  // A bath is a 'bulk' end, each species it lists held at its level: sealing a charged one (a wall to
  // it) leaves it loose at the end, Break 1 again (aqueous water: ε 78.4)
  const cell = (left, right) => ({ version: 2, T: 298.15, library: [aqueous(['H+', 'K+', 'Cl-'])], regions: [{ name: 'junction', material: 'water', length: 1e-6 }], contacts: { left, right }, grid: { hmin: 2e-9, hmax: 1e-7, ratio: 1.3 } });
  const h = bath({ 'H+': 100, 'Cl-': 100 }, { reference: 'phi', V: 0, sealed: ['K+'] }), k = bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'phi', V: 0, sealed: ['H+'] });
  assert.throws(() => compilePublic(cell(h, k)), (e) => e.name === 'DefinitionError' &&
    /^contacts\.left\.bath: it seals 'K\+', a charged species of 'junction' \(ε > 0\), .*Give the contact phi: 'uncharged' .*or hold 'K\+' at a trace/.test(e.message));
  // with 'uncharged' (the solution continuing past the contact: zero field there) it compiles and solves,
  // each cation's wall where it was: H⁺ = K⁺ = 100/√2 at the steady state, E = 0
  const r = compilePublic(cell({ ...h, phi: 'uncharged' }, { ...k, phi: 'uncharged' })).solve();
  assert.equal(r.ok, true, r.reason);
  assert.ok(Math.abs(r.terminals.right.V - r.terminals.left.V) < 1e-12 && Math.abs(r.c['K+'][0] - 100 / Math.SQRT2) < 1e-6 * 100, `E ${r.terminals.right.V - r.terminals.left.V}, K⁺ ${r.c['K+'][0]}`);
  // a bath holding every ion (traces for none) stays 'bulk', as before
  const tr = 1e-6, ok = compilePublic(cell(bath({ 'H+': 100, 'K+': tr, 'Cl-': 100 + tr }, { reference: 'phi', V: 0 }), bath({ 'K+': 100, 'H+': tr, 'Cl-': 100 + tr }, { reference: 'phi', I: 0 }))).solve();
  assert.equal(ok.ok, true, ok.reason);
});

test('the claim\'s checks are live: off equilibrium the current and Onsager\'s symmetry fail, and the Hermitian part\'s least eigenvalue is what it says', () => {
  // the diode forward at 0.3 V with its port: a current flows (no claim), and Y isn't symmetric
  const d = claimDevices()['ideal semiconductor: p-n diode, a port on n (coarse, uniform)'].def;
  const r = equilibriumClaim({ ...d, contacts: { ...d.contacts, left: { ...d.contacts.left, V: 0.3 } } }, { omegas: [1, 1e6, 1e9] });
  const by = Object.fromEntries(r.checks.map((c) => [c.name, c]));
  assert.ok(!by.current.pass && by.current.value > 1e-9, `current ${by.current.value}`);
  assert.ok(!by.reciprocity.pass && by.reciprocity.value > 1e-6, `reciprocity ${by.reciprocity.value}`);
  // the eigenvalue route against a 2 × 2 by hand: H = [[1, i·b], [−i·b, 1]] has 1 ± b
  const h = hermitianRange(2, (a, c) => (a === c ? [1, 0] : a === 0 ? [0, 0.6] : [0, 0.6]));
  assert.ok(Math.abs(h.least - 1) < 1e-15 && Math.abs(h.largest - 1) < 1e-15, `antisymmetric imaginary part is not Hermitian: ${h.least}, ${h.largest}`);
  const g = hermitianRange(2, (a, c) => (a === c ? [1, 0] : a === 0 ? [0, 0.6] : [0, -0.6]));
  assert.ok(Math.abs(g.least - 0.4) < 1e-15 && Math.abs(g.largest - 1.6) < 1e-15, `${g.least}, ${g.largest}`);
  // (and the tolerances are rounding's, a thousand-odd ulps, not a grid's)
  assert.ok(TOL.reciprocity <= 1e-12 && TOL.passivity <= 1e-12 && TOL.current <= 1e-12 && TOL.dissipation <= 1e-11);
  void fx;
});
