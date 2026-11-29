// The four drivers against each other (test2/consistency.js) on the slice's devices. Binding now:
// Y(0) from impedance = the slope of fresh steady solves = branch's dI/dV, and every conserved
// amount fixed along branch and advance, and stability's leading λ against advance carrying a kick
// along the mode, projected with the mode's left vector.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import * as fx from './slice-fixtures.js';
import * as sf from './stability-fixtures.js';
import { checkConsistency } from './consistency.js';

const run = (def) => {
  const model = compile(def), s = solve(model, null);
  assert.ok(s.ok, s.reason);
  return checkConsistency(model, s.state);
};
const byName = (r, name) => r.checks.find((c) => c.name === name);
const show = (r) => r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n');

for (const [name, def] of [
  ['resistor', fx.resistor()],
  ['diode, forward 0.3 V', fx.diode({ Va: 0.3 })],
  ['diode, reverse 1 V', fx.diode({ Va: -1 })],
  ['open-base npn', sf.openBase()],
]) {
  test(`drivers agree on the ${name}: Y(0) three ways and the leading mode's decay`, () => {
    const r = run(def);
    assert.ok(r.ok, show(r));
    for (const c of ['Y(0) vs fresh solves', 'Y(0) vs branch', 'decay vs advance']) assert.equal(byName(r, c)?.pass, true, `${c} must run and pass:\n${show(r)}`);
    assert.ok(byName(r, 'Y(0) vs fresh solves').value !== 0, 'a conducting device has a nonzero Y(0)');
  });
}

for (const [name, def] of [['salt cell', fx.salt()], ['isomer cell', fx.isomers()]]) {
  test(`drivers agree on the ${name}: blocked DC, amounts fixed along branch and advance`, () => {
    const r = run(def);
    assert.ok(r.ok, show(r));
    assert.ok(byName(r, 'Y(0) vs fresh solves').value === 0, 'a blocking cell has no DC admittance');
    for (const c of ['amounts along branch', 'amounts along advance', 'decay vs advance']) assert.equal(byName(r, c)?.pass, true, `${c} must run and pass:\n${show(r)}`);
  });
}

test('drivers agree on the MOS capacitor: blocked DC and the inversion-layer decay', () => {
  const r = run(sf.mos(0.8));
  assert.ok(r.ok, show(r));
  assert.ok(byName(r, 'Y(0) vs fresh solves')?.value === 0, 'a MOS capacitor has no DC admittance');
  for (const c of ['Y(0) vs fresh solves', 'Y(0) vs branch', 'decay vs advance']) {
    assert.equal(byName(r, c)?.pass, true, `${c} must run and pass:\n${show(r)}`);
  }
  for (const c of r.checks) if (c.pass === null) assert.ok(typeof c.note === 'string' && c.note.length > 10, `${c.name} skipped without a reason`);
});

// Under both new drives (A1): each device here held at a current (with its voltage-held twin, for
// the modes' swapped roles) and through a series resistance. A check that can't run on a device
// (a blocking cell has no DC response at held current, an even mode no terminal sees) is a skip
// with its reason, never a pass.
import { solution } from '../src2/readout.js';
import { switchDevice } from './branch-fixtures.js';
const drive = (def, side, c) => ({ ...def, contacts: { ...def.contacts, [side]: { ...def.contacts[side], V: undefined, ...c } } });
const S = switchDevice({});
for (const [name, def, side, records, V] of [
  ['resistor', fx.resistor({ V: 0.01 }), 'right', undefined, 0.01],
  ['diode, forward 0.3 V', fx.diode({ Va: 0.3 }), 'left', undefined, 0.3],
  ['salt cell', fx.salt({ V: 0 }), 'right', undefined, 0],
  ['switch, lower leg at 0.2 V', S.def, 'right', S.records, 0.2],
]) {
  test(`drivers agree on the ${name} at held current and through a resistance`, () => {
    const opts = records ? { records } : {};
    const vm = compile(def, opts), vs = solve(vm, null, { V: { [side]: V } });
    assert.ok(vs.ok, vs.reason);
    const I = solution(vm, vs.state).terminals[side].current;
    for (const [how, c, twin] of [['held current', { I }, { model: vm, state: vs.state }], ['behind R', { V: V + I * 1e-9, R: 1e-9 }, undefined]]) {
      const m = compile(drive(def, side, c), opts), s = solve(m, null);
      assert.ok(s.ok, `${how}: ${s.reason}`);
      const r = checkConsistency(m, s.state, { terminal: side, twin });
      assert.ok(r.ok, `${how}:\n${show(r)}`);
      assert.ok(r.checks.some((x) => x.pass === true), `${how}: some check ran`);
    }
  });
}
