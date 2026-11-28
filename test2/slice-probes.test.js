// The probes (src2/probe.js) on the slice's four devices, and each shown failing on a record
// broken on purpose, so that its passing means something.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { secondLaw, electricalGauge, chemicalGauge, derivatives } from '../src2/probe.js';
import { sg, massAction } from '../src2/constitutive.js';
import * as fx from './slice-fixtures.js';

const defs = () => fx.all();
const none = (list, what) => assert.deepEqual(list.slice(0, 3), [], `${what}: ${list.length} violations`);
const some = (list, what) => assert.ok(list.length > 0, `${what}: the broken record passed`);

// Rewrite every channel of a given law in the built-in records.
const swap = (name, change) => (records) => records.map((rec) => ({
  ...rec, channels: rec.channels.map((c) => (c.law?.name === name ? change(c) : c)),
}));

test('second law, per channel: rate·A > 0 off equilibrium, rate = 0 at A = 0, on every device', () => {
  for (const [name, def] of Object.entries(defs())) none(secondLaw(compile(def)), name);
});

test('second law catches a Fickian flux in a field and a mass action run backwards', () => {
  // N = −g·c_ref·(e^{ζ_R} − e^{ζ_L}): diffusion of concentration, blind to the field. At flat μ̄
  // across a potential step it still flows.
  const fickian = {
    ...sg, name: 'fickian',
    value(p, x, s) {
      const cL = p[0] * Math.exp(x[0]), cR = p[0] * Math.exp(x[0] + x[1] - x[2]);
      s[0] = -(cR - cL); s[1] = -cR; s[2] = cR;
      return -(cR - cL);
    },
  };
  some(secondLaw(compile(fx.salt(), { records: swap('sg', (c) => ({ ...c, law: fickian })) })), 'fickian flux');
  // k_b from the wrong sign of the affinity: r = k_f·c_A·(1 − e^{+a})
  const backwards = {
    ...massAction, name: 'backwards',
    value(p, x, s) {
      const f = p[0] * Math.exp(p[1] * x[0]), r = f * -Math.expm1(x[1]);
      s[0] = p[1] * r; s[1] = -f * Math.exp(x[1]);
      return r;
    },
  };
  some(secondLaw(compile(fx.isomers(), { records: swap('massAction', (c) => ({ ...c, law: backwards })) })), 'backwards mass action');
  // and a channel whose ν is the reverse of the way its law runs
  some(secondLaw(compile(fx.isomers(), { records: swap('massAction', (c) => ({ ...c, nu: c.nu.map(([k, v]) => [k, -v]) })) })), 'reversed incidence');
});

test('electrical gauge: φ̂ + s, η_i + z_i·s, V̂ + s change no rate or residual, on every device', () => {
  for (const [name, def] of Object.entries(defs())) none(electricalGauge(compile(def)), name);
});

test('electrical gauge catches a drift read from one end: refused at compile, and by the probe', () => {
  // d = z·φ̂_R instead of z(φ̂_R − φ̂_L)
  const oneEnded = swap('sg', (c) => ({ ...c, inputs: [c.inputs[0], c.inputs[1], { ...c.inputs[2], terms: [c.inputs[2].terms[0]] }] }));
  assert.throws(() => compile(fx.diode({ Va: 0.3 }), { records: oneEnded }), /not invariant under the electrical gauge/);
  some(electricalGauge(compile(fx.diode({ Va: 0.3 }), { records: oneEnded, checkGauge: false })), 'one-ended drift');
});

test('chemical gauge: a species reference moved with its μ° and its reservoirs changes nothing', () => {
  const d = defs();
  none(chemicalGauge(d.resistor, [1.7]), 'resistor e⁻');
  none(chemicalGauge(d.diode, [-3.2, 2.5]), 'diode e⁻, h⁺ apart');
  none(chemicalGauge(d.salt, [4, -1.5]), 'salt Na⁺, Cl⁻ apart');
  none(chemicalGauge(d.isomers, [2.2, 2.2]), 'isomers, A and B together (λ orthogonal to A = B)');
  // A alone is not a reference shift but a new standard reaction energy: physics changes
  some(chemicalGauge(d.isomers, [2.2, 0]), 'A moved alone');
});

test('chemical gauge catches a flux whose ζ forgot μ°', () => {
  const noMu0 = swap('sg', (c) => ({ ...c, inputs: [{ ...c.inputs[0], constant: 0 }, c.inputs[1], c.inputs[2]] }));
  some(chemicalGauge(fx.diode({ Va: 0.3 }), [0, 2.5], { options: { records: noMu0 } }), 'ζ without μ°');
});

test('derivatives: every law against its duals and central differences, J·v against differences of F', () => {
  for (const [name, def] of Object.entries(defs())) none(derivatives(compile(def)), name);
});

test('derivatives catch an SG slope in d taken with B for B′', () => {
  const wrong = {
    ...sg, name: 'sg-wrong-slope',
    value(p, x, s) {
      const N = sg.value(p, x, s);
      s[2] = -p[0] * Math.exp(x[0]) * (x[2] / Math.expm1(x[2])) * Math.expm1(x[1]); // B(d), not B′(d)
      return N;
    },
  };
  some(derivatives(compile(fx.diode({ Va: 0.3 }), { records: swap('sg', (c) => ({ ...c, law: wrong })) })), 'B for B′');
});
