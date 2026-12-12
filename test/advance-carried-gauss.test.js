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
import { compile } from '../src/index.js';
import { ohmic } from '../src/kit.js';
import { internalsOf } from '../src/api.js';
import { electrode } from './bistable-fixtures.js';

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

// At a jump a closed cluster's charge is fixed by the amounts it keeps, so one of its Gauss rows follows from the
// others and leaves the equations (step-start.js). What is left on it is their rounding, 1e-19 mol/m² for 1 M of salt
// in 1 µm boxes, where the plane's own floor at its zero of charge is 3e-20: a constant current put through this cell
// ran to its end and was then refused as "algebraically inconsistent at φ at the plane of face 'Pt|water'", at every
// current, on cells of 1 µm and not of 0.5
test('advance: a constant current through an electrode cell from its zero of charge, its salt\'s rounding over the plane\'s floor', () => {
  const ion = { D: 1e-9, mu0: 0 }, face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e2, alpha: 0.5 }] };
  const cell = (h, salt) => compile({ T: 298.15, species: [['Fe3+', 3], ['Fe2+', 2], ['Na+', 1], ['Cl-', -1], ['e-', -1]].map(([name, z]) => ({ name, z, ...(name !== 'e-' && { cRef: 1000 }) })),
    materials: { water: { epsr: 0, species: { 'Fe3+': ion, 'Fe2+': ion, 'Na+': ion, 'Cl-': ion } }, Pt: { conductor: { species: 'e-', conductivity: 9.5e6 } } },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-4, c0: { 'Fe3+': 1, 'Fe2+': 1, 'Na+': salt, 'Cl-': salt + 5 } }, { name: 'Pt2', material: 'Pt', length: 1e-6 }],
    interfaces: { 'Pt|water': face, 'water|Pt2': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
    grid: { hmin: h, hmax: Math.max(h, 2e-6), ratio: 1.1 } });
  const V = [];
  for (const [h, salt] of [[1e-7, 1000], [1e-6, 1000], [3e-6, 1000], [3e-6, 5000]]) {
    const dev = cell(h, salt), rest = dev.solve(), r = dev.advance({ from: rest, by: 1e-2, I: { left: 19 } });
    assert.ok(r.ok, `cells of ${h} m, ${salt} mol/m³: ${r.reason}`);
    if (salt === 1000) V.push(r.terminals.left.V);
    // and from there in frames, the current reversed now and then, then left open
    let s = r;
    for (let k = 0; k < 12; k++) {
      s = dev.advance({ from: s, by: 1e-4 * (k + 1), I: { left: k % 4 === 3 ? -19 : 19 } });
      assert.ok(s.ok, `frame ${k}: ${s.reason}`);
    }
    const open = dev.advance({ from: s, by: 1e-2, I: { left: 0 } });
    assert.ok(open.ok, open.reason);
  }
  // (the same voltage as on cells ten times shorter, to what their grids differ by)
  assert.ok(Math.abs(V[1] / V[0] - 1) < 0.02, V.join(' '));
});
