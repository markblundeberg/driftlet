// The probes the settled schema added (src2/probe.js): coupled groups, named work, the patch
// test per transport channel, and the readbacks' derivatives; each shown failing on a record
// broken on purpose. (Decisions 7, 8 and 9 of briefs/V2-schema-settle.md: new probes, so on the
// code before them these tests fail at the import.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, CompileError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { secondLaw, coupled, patch, exempt, derivatives, electricalGauge } from '../src2/probe.js';
import * as dual from '../src2/dual.js';
import * as fx from './slice-fixtures.js';

const none = (list, what) => assert.deepEqual(list.slice(0, 3), [], `${what}: ${list.length} violations`);
const some = (list, what) => assert.ok(list.length > 0, `${what}: the broken record passed`);

// r = p₀·x₀ + p₁·x₁: one flux of an Onsager pair, its own affinity x₀ and its partner's x₁.
const onsager = {
  name: 'onsager', arity: 2, scratch: 1, affinity: { input: 0, sign: 1 },
  value(p, x, s) { s[0] = p[0]; s[1] = p[1]; return p[0] * x[0] + p[1] * x[1]; },
  dual(p, X, out, [a]) { dual.scale(out, X[0], p[0]); dual.scale(a, X[1], p[1]); return dual.add(out, out, a); },
};
// Two neutral species in a closed film, and one segment where X drags Y: L = [[L11, L12], [L12, L22]].
function dragged(L11, L12, L22, { group = 'drag', split = false } = {}) {
  const def = {
    T: fx.T298, species: [{ name: 'X', z: 0 }, { name: 'Y', z: 0 }],
    materials: { film: { epsr: 10, species: { X: { D: 1e-9, mu0: 0, cRef: 1000 }, Y: { D: 1e-9, mu0: 0, cRef: 1000 } } } },
    regions: [{ material: 'film', length: 1e-7, c0: { X: 1, Y: 1 } }],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } },
  };
  const eta = (g, i) => `eta@${g}:${i}`, A = (i) => ({ terms: [[eta(3, i), 1], [eta(4, i), -1]] });
  const channel = (i, j, own, cross) => ({ id: `drag${i}`, carries: 'species', secondLaw: 'dissipative', nu: [[eta(3, i), -1], [eta(4, i), 1]], law: onsager, params: [own, cross], inputs: [A(i), A(j)], ...(group && { group }) });
  const records = (r) => split
    ? [...r, { id: 'dragX', unknowns: [], stores: [], holds: [], ties: [], channels: [channel(0, 1, L11, L12)] }, { id: 'dragY', unknowns: [], stores: [], holds: [], ties: [], channels: [channel(1, 0, L22, L12)] }]
    : [...r, { id: 'drag', unknowns: [], stores: [], holds: [], ties: [], channels: [channel(0, 1, L11, L12), channel(1, 0, L22, L12)] }];
  return { def, records };
}

test('7. a coupled pair is one process: its dissipation and its Onsager matrix pass together, each flux alone need not', () => {
  // L = [[1, 0.5], [0.5, 1]]: positive definite, the second law holds for the pair
  const good = dragged(1e-3, 5e-4, 1e-3), model = compile(good.def, { records: good.records });
  none(coupled(model), 'a PSD pair');
  none(secondLaw(model), 'the rest, per channel (the pair is the group probe\'s)');
  none(electricalGauge(model), 'gauge');
  none(derivatives(model), 'derivatives');
  // the same correct pair checked channel by channel fails: X dragged uphill by Y's fall
  some(secondLaw(compile(good.def, { records: dragged(1e-3, 5e-4, 1e-3, { group: null }).records })), 'per-channel positivity on a correct coupled pair');
  // L₁₂² > L₁₁·L₂₂: a pair that makes free energy, caught as a pair
  const bad = dragged(1e-3, 2e-3, 1e-3);
  some(coupled(compile(bad.def, { records: bad.records })), 'a pair whose Onsager matrix is indefinite');
  // a group is one record's: split over two it doesn't compile
  const split = dragged(1e-3, 5e-4, 1e-3, { split: true });
  assert.throws(() => compile(split.def, { records: split.records }), (e) => e instanceof CompileError && /its group spans records/.test(e.message));
  // and the device with the good pair rests at flat levels
  const r = solve(model, null, {});
  assert.ok(r.ok, r.reason);
  const { mu } = solution(model, r.state);
  for (const v of Object.values(mu)) assert.ok(Math.max(...v) - Math.min(...v) < 1e-9 * 8.314 * 298.15);
});

test('8. a non-passive species channel names what does its work: it is listed, and the second law isn\'t asked of it', () => {
  const pumping = (second) => (records) => records.map((rec) => ({ ...rec, channels: rec.channels.map((c) => (c.id === 'sg@5:0' ? { ...c, secondLaw: second, passive: false, work: { by: 'pump', name: 'Na⁺ pump' } } : c)) }));
  const model = compile(fx.salt(), { records: pumping('exchange') });
  // (an exchange with a declared reservoir, by its second-law kind: still 'dissipative', it's refused)
  assert.throws(() => compile(fx.salt(), { records: pumping('dissipative') }), /names what does its work \(pump\) is an 'exchange' with a declared reservoir, not 'dissipative'/);
  assert.deepEqual(exempt(model), [{ record: 'segments:0', channel: 'sg@5:0', work: { by: 'pump', name: 'Na⁺ pump' } }]);
  none(secondLaw(model), 'the passive rest');
  assert.deepEqual(exempt(compile(fx.salt())), []);
  // bare, it doesn't compile; and a charge channel does no work
  assert.throws(() => compile(fx.salt(), { records: (r) => r.map((rec) => ({ ...rec, channels: rec.channels.map((c) => (c.id === 'sg@5:0' ? { ...c, passive: false } : c)) })) }), /a bare passive: false is refused/);
  assert.throws(() => compile(fx.salt(), { records: (r) => r.map((rec) => ({ ...rec, channels: rec.channels.map((c) => (c.id === 'disp@5' ? { ...c, work: { by: 'drive', name: 'x' } } : c)) })) }), /only a species channel does work/);
});

test('9. the patch test: every transport channel carries G·c·A at uniform c in any field, and G·(c_L − c_R) at zero field, G = D/h', () => {
  for (const [name, def] of Object.entries(fx.all())) {
    const model = compile(def), out = patch(model), g = model.spec.grid;
    none(out, name);
    const sg = model.layout.channels.filter((c) => c.id.startsWith('sg@'));
    assert.ok(sg.length > 0 && sg.every((c) => out.conductances.has(c.id)), `${name}: every transport channel tested, the contacts' included`);
    for (const c of sg) {
      const [k, i] = c.id.slice(3).split(':').map(Number), mat = model.spec.materials[model.spec.regions[g.nodeRegion[k]].material];
      const want = mat.D[i] / g.segLength[k];
      assert.ok(Math.abs(out.conductances.get(c.id) / want - 1) < 1e-12, `${name} ${c.id}: G ${out.conductances.get(c.id)} for D/h ${want}`);
    }
  }
  // W8: SG's drift with the wrong sign of z, a first-order scheme: admissible, gauge-invariant,
  // mirror-symmetric, and not exact
  const w8 = (records) => records.map((rec) => ({ ...rec, channels: rec.channels.map((c) => {
    if (!c.id.startsWith('sg@')) return c;
    const [L, R] = c.nu.map(([k]) => k.replace(/^eta@(\d+):\d+$/, 'phi@$1')), z = c.id.endsWith(':0') ? -1 : 1;
    return { ...c, inputs: [...c.inputs.slice(0, 3), { terms: [[R, -z], [L, z]] }] };
  }) }));
  const broken = compile(fx.diode({ Va: 0.3 }), { records: w8 });
  none(secondLaw(broken), 'W8 passes the second law');
  some(patch(broken), 'W8');
});

test('the drive stencils: ∂/∂V̂ of every row, readback and terminal charge against differences in V̂, and a drive weight halved caught', () => {
  // A held level substituted into an input, and a plate's V, are the drive: each stencil keeps its
  // input's drive part, so ∂/∂V̂ comes from the same terms as ∂/∂x (layout.js). The probe's
  // derivatives check them against central differences in each terminal's V̂ (assemble.js
  // driveDerivative), on the four devices; a weight halved in one stencil's drive is caught.
  for (const [name, def] of Object.entries(fx.all())) none(derivatives(compile(def)).filter((v) => v.check.startsWith('∂')), name);
  for (const [family, def] of [['J', fx.diode({ Va: 0.3 })], ['Jr', fx.diode({ Va: 0.3 })], ['Mq', fx.salt()]]) {
    const model = compile(def), st = model.layout.stencils[family].find((j) => j.drive);
    assert.ok(st, `${family} has a stencil reading the drive`);
    const saved = st.drive.weights[0];
    st.drive.weights[0] *= 0.5;
    try {
      const want = { J: '∂F/∂V̂', Jr: '∂R/∂V̂', Mq: '∂Q/∂V̂' }[family];
      assert.ok(derivatives(model, { samples: 4 }).some((v) => v.check.startsWith(want)), `${family}: ${want} catches it`);
    } finally {
      st.drive.weights[0] = saved;
    }
  }
});

test('readbacks and terminal charge: their stencils against differences, and a stencil pointed elsewhere caught', () => {
  for (const [name, def] of Object.entries(fx.all())) none(derivatives(compile(def)), name);
  for (const [which, name] of [['srcJr', 'Jr·v'], ['srcMq', 'Mq·v']]) {
    const model = compile(which === 'srcMq' ? fx.salt() : fx.diode({ Va: 0.3 })), src = model.layout.stencils[which];
    const saved = Int32Array.from(src);
    src.fill(model.layout.stores[0].offset); // the first species store's slope, not theirs
    try {
      assert.ok(derivatives(model).some((v) => v.check === name), `${name} catches it`);
    } finally {
      src.set(saved);
    }
  }
});
