// The probes (src2/probe.js) on the slice's four devices, and each shown failing on a record
// broken on purpose, so that its passing means something.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { secondLaw, electricalGauge, chemicalGauge, derivatives, chargeSign } from '../src2/probe.js';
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
      const cL = p[0] * Math.exp(x[0]), cR = p[0] * Math.exp(x[1]);
      s[0] = cL; s[1] = -cR; s[2] = 0; s[3] = 0;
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
  // and a channel whose ν is the reverse of the way its law runs: its affinity input is no longer
  // −Σν·level over its own endpoints, so it doesn't compile (it did, and this probe caught it)
  assert.throws(() => compile(fx.isomers(), { records: swap('massAction', (c) => ({ ...c, nu: c.nu.map(([k, v]) => [k, -v]) })) }), /affinity input 1 isn't \(−Σν·level\)/);
});

test('electrical gauge: φ̂ + s, η_i + z_i·s, V̂ + s change no rate or residual, on every device', () => {
  for (const [name, def] of Object.entries(defs())) none(electricalGauge(compile(def)), name);
});

test('electrical gauge catches a drift read from one end: refused at compile, and by the probe', () => {
  // d = z·φ̂_R instead of z(φ̂_R − φ̂_L)
  const oneEnded = swap('sg', (c) => ({ ...c, inputs: [...c.inputs.slice(0, 3), { ...c.inputs[3], terms: [c.inputs[3].terms[0]] }] }));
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

test('chemical gauge catches a flux whose ζ forgot μ°: at compile where it names no μ°, by the probe where its number is wrong', () => {
  // SG borrows its ends' activities from the stores, so its ζ can't forget μ° unless it builds its
  // own: ζ = η − zφ̂ written out, with no μ° and no ref naming one, doesn't compile
  const own = (withRefs) => swap('sg', (c) => {
    const [, i] = c.nu[0][0].match(/:(\d+)$/), z = i === '0' ? -1 : 1;
    const zeta = (k) => ({ terms: [[k, 1], [k.replace(/^eta@(\d+):\d+$/, 'phi@$1'), -z]], constant: 0, refs: withRefs ? [[Number(i), -1]] : [] });
    return { ...c, inputs: [zeta(c.nu[0][0]), zeta(c.nu[1][0]), ...c.inputs.slice(2)] };
  });
  assert.throws(() => compile(fx.diode({ Va: 0.3 }), { records: own(false) }), /not invariant under a reference shift/);
  // one that names its μ° and drops the number compiles; the probe, moving the definition's μ°, sees it
  some(chemicalGauge(fx.diode({ Va: 0.3 }), [0, 2.5], { options: { records: own(true) } }), 'ζ without μ°');
});

test('derivatives: every law against its duals and central differences, J·v against differences of F', () => {
  for (const [name, def] of Object.entries(defs())) none(derivatives(compile(def)), name);
});

test('derivatives catch an SG slope in d taken with B for B′', () => {
  const B = (x) => (x === 0 ? 1 : x / Math.expm1(x));
  const wrong = {
    ...sg, name: 'sg-wrong-slope',
    value(p, x, s) {
      const N = sg.value(p, x, s), e = x[2], d = x[3];
      s[3] = e <= 0 ? -p[0] * Math.exp(x[0]) * B(d) * Math.expm1(e) : -p[0] * Math.exp(x[1]) * B(-d) * Math.expm1(-e); // B, not B′
      return N;
    },
  };
  some(derivatives(compile(fx.diode({ Va: 0.3 }), { records: swap('sg', (c) => ({ ...c, law: wrong })) })), 'B for B′');
});

test('SG at a large drop: each level\'s slope, composed from the forms, is one term from the upstream end', () => {
  // ∂N/∂η_L = g·c_L·B(d) and ∂N/∂η_R = −g·c_L·B(d)·e^{e} at fixed φ̂, for N = −g·c_L·B(d)·expm1(e).
  // Composed from the inputs (ζ_L, ζ_R, e, d): δη_L enters ζ_L (+1) and e (−1), δη_R ζ_R and e.
  const p = [2.5], d = 3, zL = -4, B = d / Math.expm1(d), cL = p[0] * Math.exp(zL);
  const slope = new Float64Array(4);
  for (const e of [-60, -37, -1e-3, 1e-3, 37, 60]) {
    sg.value(p, [zL, zL + e - d, e, d], slope);
    const dL = slope[0] - slope[2], dR = slope[1] + slope[2];
    assert.ok(Math.abs(dL / (cL * B) - 1) < 1e-12, `e ${e}: ∂N/∂η_L ${dL} vs ${cL * B}`);
    assert.ok(Math.abs(dR / (-cL * B * Math.exp(e)) - 1) < 1e-12, `e ${e}: ∂N/∂η_R`);
  }
  // anchored downstream (the design's first stencil, always on the left), the same composition
  // loses ∂N/∂η_L to cancellation from e ≈ 37
  const e = 37, N = -cL * B * Math.expm1(e), downstream = N - -cL * B * Math.exp(e);
  assert.ok(Math.abs(downstream / (cL * B) - 1) > 0.5, `downstream-anchored: ${downstream} vs ${cL * B}`);
});

// The cold review's wrong records that the first four probes passed (review.md, finding 2). Since
// the schema settled (~/.cache/driftlet-claude/2.0/settle/), most can't be declared at all: compile
// refuses them by name. Rewrites of one record field each.
const rewrite = (part, pick, change) => (records) => records.map((rec) => ({ ...rec, [part]: rec[part].map((x) => (pick(x) ? change(x) : x)) }));

test('the review\'s wrong records: refused at compile (W1, W2b, W3, W4, W5, W6), caught by a probe (W3′, W7)', () => {
  for (const [name, def] of Object.entries(defs())) none(chargeSign(compile(def)), `${name} chargeSign`);
  // W1: a face's equal-level tie with a built-in 1 RT step (a current from nothing at 0 V)
  assert.throws(() => compile(fx.diode(), { records: rewrite('ties', (t) => t.slot === 'face@0:N:0', (t) => ({ ...t, inputs: [{ ...t.inputs[0], constant: -1 }] })) }), /isn't the passage of e- across face 'p\|n''s affinity/);
  // W5: the left contact's hold pinning e⁻ one node in from where it supplies: a hold is one
  // declaration, its key both what it pins and where it supplies; a value reading a level refuses
  assert.throws(() => compile(fx.resistor(), { records: rewrite('holds', (h) => h.key === 'eta@0:0', (h) => ({ ...h, level: { ...h.level, terms: [['eta@1:0', 1]] } })) }), /comes from the drive alone/);
  // W2b: h⁺'s store booking twice its charge in Gauss: z is the level's gauge weight, declared once
  assert.throws(() => compile(fx.diode(), { records: rewrite('stores', (st) => st.row?.endsWith(':1'), (st) => ({ ...st, charge: 2 })) }), /charge and species are derived/);
  // W4: a terminal's charge typed by hand, backwards: a channel can't name one
  assert.throws(() => compile(fx.resistor(), { records: rewrite('channels', (c) => c.id === 'sg@0:0', (c) => ({ ...c, terminal: { name: 'left', charge: 1 } })) }), /terminal's charge is derived/);
  // W3: neutral B's store forgetting μ° (n_B/n_A = 1): with its ref gone, at compile; with the ref
  // kept and the number dropped (W3′), by the probe moving A and B's reference together
  assert.throws(() => compile(fx.isomers(), { records: rewrite('stores', (st) => st.row?.endsWith(':1'), (st) => ({ ...st, inputs: [{ ...st.inputs[0], constant: 0, refs: [] }] })) }), /not invariant under a reference shift/);
  some(chemicalGauge(fx.isomers(), [2.2, 2.2], { options: { records: rewrite('stores', (st) => st.row?.endsWith(':1'), (st) => ({ ...st, inputs: [{ ...st.inputs[0], constant: 0 }] })) } }), 'W3′ store without its μ° number');
  // W6: a Fickian flux exempting itself with a bare passive: false
  assert.throws(() => compile(fx.salt(), { records: swap('sg', (c) => ({ ...c, passive: false })) }), /a bare passive: false is refused/);
  // W7: negative permittivity, and a plate store with its capacitance reversed
  some(chargeSign(compile(fx.diode(), { records: rewrite('channels', (c) => c.id.startsWith('disp@'), (c) => ({ ...c, params: [-c.params[0]] })) })), 'W7 negative ε');
  some(chargeSign(compile(fx.salt(), { records: rewrite('stores', (st) => st.id.startsWith('plate@'), (st) => ({ ...st, params: [-st.params[0]] })) })), 'W7b reversed plate');
});

test('M·v against differences of the storage catches a storage slope pointed elsewhere', () => {
  // (the review's mut3: every M coefficient at slope 0 passed all of test2 before this check)
  const model = compile(fx.isomers());
  none(derivatives(model), 'isomers');
  const L = model.layout, srcM = L.stencils.srcM;
  const saved = Int32Array.from(srcM);
  const zero = L.channels.find((c) => c.law)?.offset ?? 0; // a channel's slope, not the store's
  srcM.fill(zero);
  try {
    assert.ok(derivatives(model).some((v) => v.check === 'M·v'), 'M·v catches it');
  } finally {
    srcM.set(saved);
  }
});
