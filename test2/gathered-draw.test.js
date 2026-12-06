// A participant the diffuse layer gathers and its reaction drains, read undrawn (draw.js): steps.html's
// Fe³⁺ at η = −0.5 V, gathered toward the negative plane and nearly exhausted there. Its draw indicator
// θ = N·K/(D·c) is −25, which draw.js's contract once read as the error of its plane activity. Against
// a resolved double layer (ε > 0 water, the grid 1/14 of λ_D) at the same held V, steady: the face's
// level is the plane's (the reactant's level falls toward where it is consumed, and across the layer
// it falls least: dĉ/dx = −N·e^{zψ}/D, e^{zψ} ≪ 1 where the layer gathers it), the current agrees to
// |K|/L (the layer's short cut against the cell), and the error of reading undrawn sits in the bulk
// just outside: its concentration high by N·|K|/D, constant, the same in every node (0.33 RT of level
// at 2 nm, under 0.06 beyond 8 nm). 1.x's bounded row, w = −X/√(1 + X²), put the face's level about
// 1 RT under the plane's, below every level the resolved profile has (the reactant climbing its own
// gradient to the plane: a negative resistance), which demo-f7 measured as 25.7 mV in steps' drawing.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { bath, half, aqueous, metal, ohmic, IONS, WATER_EPSR } from '../src2/kit.js';

const T = 298.15, RT = GAS_CONSTANT * T, iron = half('Fe3+ + e- = Fe2+'), L = 100e-6;
const E0 = (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY;
const bulk = { 'K+': 1000, 'H+': 100, 'Cl-': 1105, 'Fe3+': 1, 'Fe2+': 1 };
const she = -(IONS['Cl-'].mu0 + RT * Math.log(bulk['Cl-'] / 1000)) / FARADAY;
const cell = (resolved) => compile({
  T, library: [aqueous(['K+', 'H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: resolved ? WATER_EPSR : 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 4e-6 }, { name: 'still solution', material: 'water', length: L, c0: bulk }],
  interfaces: { 'Pt|still solution': { capacitance: { C: 0.2, zeroCharge: E0 }, ...(!resolved && { diffuse: { epsr: WATER_EPSR } }), reactions: [{ ...iron, k0: 0.05, alpha: 0.5 }] } },
  contacts: { left: ohmic({ carriers: ['e-'] }), right: bath(bulk, { reference: 'Cl-', offset: she }) },
  grid: { hmin: resolved ? 2e-11 : 2e-9, hmax: L / 60, ratio: 1.1 },
});
const steady = (resolved) => {
  const d = cell(resolved), rest = d.solve({ I: { left: 0 } });
  assert.ok(rest.ok, rest.reason);
  const s = d.solve({ from: rest, V: { left: rest.terminals.left.V - 0.5 } });
  assert.ok(s.ok, s.reason);
  return s;
};
// Fe³⁺'s c and level μ̄/RT at dx from the face, linear between nodes
const at = (r, dx) => {
  const g = r.region.indexOf(1), x0 = r.x[g];
  let k = g;
  while (k + 1 < r.x.length && r.x[k + 1] - x0 < dx) k++;
  const t = (dx - (r.x[k] - x0)) / (r.x[k + 1] - r.x[k]), lerp = (a) => a[k] + t * (a[k + 1] - a[k]);
  return { c: lerp(r.c['Fe3+']), level: lerp(r.mu['Fe3+']) / RT };
};

test('a reactant the diffuse layer gathers and its reaction drains, read undrawn: the face\'s level is the resolved layer\'s plane\'s, and the bulk beside it is high by N·|K|/D', () => {
  const a = steady(false), b = steady(true);
  const draw = a.electrodes['Pt|still solution'].draw.find((e) => e.species === 'Fe3+');
  assert.equal(draw.drawn, false);
  assert.ok(draw.theta < -10, `θ ${draw.theta}: the case is one where the indicator is large`);
  // the current: |K|/L apart (0.57 nm against 100 µm: 6e-6)
  const Ia = a.terminals.left.current, Ib = b.terminals.left.current;
  assert.ok(Math.abs(Ia / Ib - 1) < 5e-5, `${Ia} against the resolved ${Ib} A/m²`);
  // the face's level, the plane's (−24.09 RT here; 1.x's row put it about 1 RT under)
  const face = at(a, 0).level, plane = at(b, 0).level;
  assert.ok(Math.abs(face - plane) < 0.02, `the face's level ${face} RT, the resolved plane's ${plane}`);
  // the resolved profile's shape: the level rises from the plane outward, the plane's the lowest
  const prof = [0, 0.3e-9, 1e-9, 2e-9, 4e-9, 8e-9, 16e-9].map((dx) => at(b, dx).level);
  assert.ok(prof.every((v, k) => k === 0 || v > prof[k - 1]), `the resolved level outward: ${prof.map((v) => v.toFixed(3))}`);
  // the bulk beside it: high by N·|K|/D in concentration (K from the draw's θ = N·K/(D·c), c the face's),
  // the same offset at each distance, and so under 0.06 RT of level beyond 8 nm
  const N = -Ia / FARADAY, D = IONS['Fe3+'].D, K = (draw.theta * D * at(a, 0).c) / N, offset = (N * Math.abs(K)) / D;
  for (const dx of [4e-9, 8e-9, 16e-9, 100e-9]) {
    const dc = at(a, dx).c - at(b, dx).c;
    assert.ok(Math.abs(dc / offset - 1) < 0.05, `${dx * 1e9} nm: high by ${dc.toExponential(3)} mol/m³, N|K|/D ${offset.toExponential(3)}`);
    if (dx >= 8e-9) assert.ok(at(a, dx).level - at(b, dx).level < 0.06, `${dx * 1e9} nm: ${at(a, dx).level} against ${at(b, dx).level} RT`);
  }
});
