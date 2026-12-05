// A state advance returns ok is one advance accepts. demos/bistable.html's electrode (Hg, an inner
// layer and an ideal Gouy–Chapman layer, peroxodisulfate reduction) behind R = 0.1 Ω·m², its source
// jumped 0.1 → −1.6 V, stepped one step a call (budgetMs: 0, an animation frame's budget spent at
// once): call 202, at t = 0.01936 s, refused the state call 201 had returned ok, "the starting state
// is algebraically inconsistent at φ at the plane of face 'Hg|stagnant layer'". Beside a conductor
// every Gauss row is stepped as its change over the step, its start's residual carried, never
// repaired (step-equation.js, its head): the plane's residual sat at −2.5e-21 → −3.7e-21 mol/m²
// over the whole transient. The restart's check held it to the row's floor at the state itself,
// rowTol·gross + levelTol·sensitivity, and as the interface crossed its point of zero charge the
// row's gross fell 3.6e-6 → 3.3e-8 and its sensitivity 6.3e-6 → 1.8e-7 (Gouy–Chapman's minimum), the
// floor to 3.65e-21: 1.009× over, by 2e-14 RT of potential. Unbudgeted the same steps pass (no
// restart lands near the crossing). A state now carries each carried row's allowance, the largest
// floor the row has had since its residual was set absolutely, and the restart holds the row to that.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { ohmic, bath, half, WATER_EPSR } from '../src2/kit.js';
import { internalsOf } from '../src2/api.js';

const T = 298.15, RT = GAS_CONSTANT * T;
const ions = { 'Na+': [1, 1.334e-9, -261905], 'F-': [-1, 1.475e-9, -278790], 'S2O82-': [-2, 1.145e-9, -1114900], 'SO42-': [-2, 1.065e-9, -744530] };
const names = Object.keys(ions), bulk = { 'Na+': 3.00004, 'F-': 1, 'S2O82-': 1, 'SO42-': 2e-5 }, L = 20e-6;
const electrode = () => compile({
  T,
  library: [{ species: [{ name: 'e-', z: -1 }, ...names.map((n) => ({ name: n, z: ions[n][0], cRef: 1000 }))], materials: { Hg: { conductor: { species: 'e-', conductivity: 1.04e6 } }, water: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D: ions[n][1], mu0: ions[n][2] }])) } } }],
  regions: [{ name: 'Hg', material: 'Hg', length: 1e-6 }, { name: 'stagnant layer', material: 'water', length: L, c0: bulk }],
  interfaces: { 'Hg|stagnant layer': { capacitance: { C: 0.17, zeroCharge: -0.19 }, diffuse: { epsr: WATER_EPSR }, reactions: [{ ...half('S2O82- + 2 e- = 2 SO42-'), k0: 2.5e-9, alpha: 0.125 }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(bulk, { reference: 'F-', V: 0, offset: -(ions['F-'][2] + RT * Math.log(1e-3)) / FARADAY }) },
  grid: { hmin: 100e-9, hmax: L / 30, ratio: 1.2 },
});

function start(dev) {
  const s = dev.solve({ V: { left: 0.1 }, R: { left: 0 } });
  assert.ok(s.ok, s.reason);
  const r = dev.solve({ from: s, V: { left: 0.1 }, R: { left: 0.1 } });
  assert.ok(r.ok, r.reason);
  return r;
}

// one step a call through the point of zero charge (t ≈ 0.0194 s), promised and not
for (const promise of [false, true]) {
  test(`advance: one-step frames behind R through the plane's point of zero charge each restart from the last (promise ${promise})`, () => {
    const dev = electrode();
    let s = start(dev), k = 0;
    for (; k < 2000 && s.time < 0.025; k++) {
      const r = dev.advance({ from: s, to: s.time + 1 / 60, V: { left: -1.6 }, R: { left: 0.1 }, rtol: 1e-4, promise, budgetMs: 0 });
      assert.ok(r.ok, `call ${k} from t = ${s.time}, the state call ${k - 1} returned ok: ${r.reason}`);
      s = r;
    }
    assert.ok(s.time >= 0.025, `reached t = ${s.time} in ${k} calls`);
  });
}

// A switch of a drive's kind (naming I on a terminal behind R, or R 0) carries the state exactly (carry.js
// rule 5), its residuals with it, so their allowances go too: dropped, every frame at the crossing
// refused the switch's state as its start
test('advance: a switch to a held current or a held V at the point of zero charge restarts from the frame it switched', () => {
  const dev = electrode();
  let s = start(dev);
  const near = [];
  for (let k = 0; k < 2000 && s.time < 0.0197; k++) {
    const r = dev.advance({ from: s, to: s.time + 1 / 60, V: { left: -1.6 }, R: { left: 0.1 }, rtol: 1e-4, promise: false, budgetMs: 0 });
    assert.ok(r.ok, r.reason);
    s = r;
    if (s.time > 0.0192) near.push(s);
  }
  assert.ok(near.length >= 5, `${near.length} frames near the crossing`);
  for (const f of near) {
    const toI = dev.advance({ from: f, to: f.time + 1e-4, I: { left: f.terminals.left.current }, rtol: 1e-4 });
    assert.ok(toI.ok, `to I at t = ${f.time}: ${toI.reason}`);
    const toV = dev.advance({ from: f, to: f.time + 1e-4, V: { left: f.terminals.left.V }, R: { left: 0 }, rtol: 1e-4 });
    assert.ok(toV.ok, `to V at t = ${f.time}: ${toV.reason}`);
  }
});

// The allowance is a rounding's, not a licence: a start whose plane is off by 1e-10 RT of φ (a
// residual ~1e5 times its allowance, read first at the node beside it) is still refused, by name
test('advance: a stepped state with its plane moved 1e-10 RT off is still refused as inconsistent', () => {
  const dev = electrode();
  let s = start(dev);
  for (let k = 0; k < 5; k++) {
    const r = dev.advance({ from: s, to: s.time + 1 / 60, V: { left: -1.6 }, R: { left: 0.1 }, rtol: 1e-4, budgetMs: 0 });
    assert.ok(r.ok, r.reason);
    s = r;
  }
  const { model } = internalsOf(dev);
  const slot = model.layout.keys.indexOf('plane@0:right');
  assert.ok(slot >= 0, 'the plane slot');
  const state = { ...s.state, u: Float64Array.from(s.state.u) };
  state.u[slot] += 1e-10;
  const r = dev.advance({ from: state, to: s.time + 1 / 60, V: { left: -1.6 }, R: { left: 0.1 }, rtol: 1e-4, budgetMs: 0 });
  assert.equal(r.ok, false);
  assert.match(r.reason, /the starting state is algebraically inconsistent at φ/);
});
