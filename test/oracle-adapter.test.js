// The oracle's adapter (oracle-adapter.js) drives each terminal as its definition does: a port at its V,
// a held current as I, a source behind R as V with R. (Its controlsOf named left and right only, always
// as V: a port's V was missing, so every port device's cold start read c_ref·e^NaN and was refused, 234
// roots of the oracle's final run; and a contact held at a current was held at V = 0 instead, a silent
// wrong comparison: 2.0/oracle-final, "Oracle: bugs found" 1, its scratch fix landed by 2.0/oracle-fixes-a.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { create, call } from '../oracle-adapter.js';
import { wire } from './port-rest-fixtures.js';
import { cvCell } from './cv-fixtures.js';

test('the oracle adapter holds a port at its V: its cold start and solve', () => {
  const device = create(wire({ drive: { V: 0.01 } }));
  const cold = call(device, 'solution', []);
  assert.equal(cold.status, 'ok', cold.message);
  const r = call(device, 'solve', []);
  assert.equal(r.status, 'ok', r.message);
  assert.equal(r.data.state.terminals.wire.V, 0.01);
  const T = r.data.state.terminals;
  assert.ok(Math.abs(T.left.current + T.right.current + T.wire.current) <= 1e-12 * Math.abs(T.wire.current), 'Kirchhoff');
});

test('the oracle adapter drives a contact held at a current by its current, not at V = 0', () => {
  const def = cvCell(); delete def.contacts.left.V; def.contacts.left.I = 1e-3;
  const device = create(def), r = call(device, 'solve', []);
  assert.equal(r.status, 'ok', r.message);
  assert.ok(Math.abs(r.data.state.terminals.left.current - 1e-3) <= 1e-12, `left passes ${r.data.state.terminals.left.current}`);
  assert.ok(r.data.state.terminals.left.V > 0.1, `left floats to ${r.data.state.terminals.left.V} V`);
});
