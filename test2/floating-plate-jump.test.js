import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { families, rng, hash } from '../bench2/families.js';

test('a bath voltage jump with only a floating embedded electrode translates every potential together', () => {
  const { def, plan } = families.react(rng(hash('react') + 1));
  const d = compile(def), rest = d.solve();
  assert.ok(rest.ok, rest.reason);
  const step = d.advance({ from: rest, by: plan.t, V: { left: plan.step } });
  assert.ok(step.ok, step.reason);
  for (const [i, phi] of rest.phi.entries()) assert.ok(Math.abs(step.phi[i] - phi - plan.step) < 1e-9);
  assert.ok(Math.abs(step.terminals.el.V - rest.terminals.el.V - plan.step) < 1e-9);
  for (const [name, c] of Object.entries(rest.c))
    c.forEach((v, i) => { if (Number.isFinite(v)) assert.ok(Math.abs(step.c[name][i] - v) < 1e-8 * v, name); });
});

test('the transient at a floating plate between two reservoirs depends on the voltage difference', () => {
  const { def, plan } = families.react(rng(hash('react') + 13));
  const dev = compile(def);
  const open = dev.solve({ I: { right: 0 } });
  assert.ok(open.ok, open.reason);
  const V0 = open.terminals.right.V, rest = dev.solve({ V: { right: V0 } });
  assert.ok(rest.ok, rest.reason);
  const advance = (V) => dev.advance({ from: rest, by: plan.t, V });
  const a = advance({ right: V0 + plan.step }), b = advance({ left: -plan.step });
  assert.ok(a.ok, a.reason);
  assert.ok(b.ok, b.reason);
  // Gauge-equivalent steps: the field, concentrations and currents coincide.
  // Compare to the requested time tolerance (the adaptive grids can differ).
  assert.ok(Math.abs(a.terminals.right.current) > 1e-6);
  assert.ok(Math.abs(a.terminals.right.current / b.terminals.right.current - 1) < 2e-3);
  for (const [i, phi] of a.phi.entries()) assert.ok(Math.abs(phi - b.phi[i] - plan.step) < 1e-5);
});
