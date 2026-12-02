// A face's fixed charge (1.x's sheetCharge, C/m²; definition.js faceStack, features.js sheet): a
// constant store in its plane's Gauss row, at a pinned face (its one plane; or the general form's
// planes[0].fixedCharge) and at a membrane (its right plate, 1.x's: beside a layer on the right, at
// that layer's plane). Against closed forms: a MOS's oxide charge Q_ox shifts every state by −Q/C_ox
// in gate voltage, exactly (Gauss across a charge-free oxide); a charged colloid's face against
// Grahame's equation, exactly with the analytic diffuse layer (its isotherm is Gouy–Chapman's) and
// converging on it resolved; and 1.x on the same devices, to the last bits.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { compile as compile2 } from '../src2/index.js';
import { EPS0, FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { mos } from './stability-fixtures.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const charged = (Vg, Q) => { const d = mos(Vg); if (Q !== undefined) d.interfaces[0].sheetCharge = Q; return d; };
// (mos(): p-Si 1e16 cm⁻³ | 10 nm of oxide, εr 3.9 | the gate, pinned at V_g on the right)
const Cox = (3.9 * EPS0) / 1e-8;

test('MOS: an oxide charge Q shifts every state by −Q/C_ox in gate voltage, exactly; the gate\'s charge moves by −Q; 1.x\'s numbers', () => {
  for (const Q of [1e-3, -5e-4, 2e-3]) {
    for (const Vg of [-0.5, 0.2, 0.8]) {
      const a = solved(charged(Vg, Q)), b = solved(charged(Vg + Q / Cox)), gF = a.m.spec.grid.regionEnd[0];
      for (let g = 0; g <= gF; g++) {
        for (const s of ['e-', 'h+']) assert.ok(Math.abs(a.sol.c[s][g] / b.sol.c[s][g] - 1) < 1e-12, `Q ${Q}, V_g ${Vg}, node ${g}: ${s} ${a.sol.c[s][g]} vs ${b.sol.c[s][g]}`);
        assert.ok(Math.abs(a.sol.phi[g] - b.sol.phi[g]) < 1e-12, `Q ${Q}, V_g ${Vg}, node ${g}: φ`);
      }
      // Gauss: the gate holds what the silicon and the sheet don't
      assert.ok(Math.abs(a.sol.terminals.right.charge - (b.sol.terminals.right.charge - Q)) < 1e-15, `Q ${Q}, V_g ${Vg}: the gate's charge ${a.sol.terminals.right.charge} vs ${b.sol.terminals.right.charge} − Q`);
    }
  }
  // 1.x on the same device (its sheetCharge, x/mos1x.mjs): φ and n at the face
  for (const [Vg, Q, phiF, n] of [[0.2, 1e-3, -0.05568542449041108, 5.394276084681717], [0.8, -5e-4, -0.04366023947630295, 8.589094625459463]]) {
    const { m, sol } = solved(charged(Vg, Q)), gF = m.spec.grid.regionEnd[0];
    assert.ok(Math.abs(sol.phi[gF] - phiF) < 1e-14 && Math.abs(sol.c['e-'][gF] / n - 1) < 1e-12, `V_g ${Vg}, Q ${Q}: φ ${sol.phi[gF]} vs 1.x's ${phiF}, n ${sol.c['e-'][gF]} vs ${n}`);
  }
});

test('MOS with Q_ox: through the probes; the general form\'s plane charge is the same device; under advance the shifted device, state for state', () => {
  const { m, sol } = solved(charged(0.3, 1e-3));
  assert.deepEqual(P.secondLaw(m, { samples: 8 }), []);
  assert.deepEqual(P.derivatives(m, { samples: 4 }), []);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], kind);
  // planes: [{ name, fixedCharge }] is the one-plane face's sheetCharge
  const d = mos(0.3);
  d.interfaces[0] = { planes: [{ name: 'Si/ox', fixedCharge: 1e-3 }], gaps: [{ dipole: 0 }, { dipole: 0 }] };
  const b = solved(d).sol;
  assert.deepEqual(b.phi, sol.phi);
  // under advance too: a gate step with Q_ox is the step without it at the shifted voltages, state for
  // state (a trace of electrons is stranded at the face either way: no recombination here, an island)
  const run = (V0, V1, Q) => { const mm = compile(charged(V0, Q)), s0 = solve(mm, null), r = advance(mm, s0.state, { V: { right: V1 } }, { t1: 1e-7 }); assert.ok(s0.ok && r.ok, s0.reason ?? r.reason); return { mm, r: solution(mm, r.state) }; };
  const withQ = run(-0.5, -0.8, 1e-3), shifted = run(-0.5 + 1e-3 / Cox, -0.8 + 1e-3 / Cox), gF = withQ.mm.spec.grid.regionEnd[0];
  // (the two runs' steps differ, 865 and 872 once the O(h²) current check dropped κ, vs 1,897 and 1,943
  // before: the controller scales by the gate's charge, which differs by Q; so the two routes differ by
  // their steps' error — holes to 3.0e-10, stranded electrons to 4.6e-7, still 4–7 orders under rtol = 1e-3,
  // and the gate charge to 2.2e-14)
  for (let g = 0; g <= gF; g++) assert.ok(Math.abs(withQ.r.c['h+'][g] / shifted.r.c['h+'][g] - 1) < 1e-9 && Math.abs(withQ.r.c['e-'][g] / shifted.r.c['e-'][g] - 1) < 1e-6, `node ${g}: after the step`);
  assert.ok(Math.abs(withQ.r.terminals.right.charge - (shifted.r.terminals.right.charge - 1e-3)) < 1e-12, `the gate's charge after the step ${withQ.r.terminals.right.charge} vs ${shifted.r.terminals.right.charge} − Q`);
});

// A colloid's face: an insulating particle (εr 2, no species, its far end uncharged) | NaCl at c,
// σ on the face. All of σ is screened in the solution, so the diffuse drop is Grahame's,
// σ = √(8ε·RT·c)·sinh(Fψ₀/2RT) for a 1:1 salt.
const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
const grahame = (sigma, c) => 2 * VT * Math.asinh(sigma / Math.sqrt(8 * 78.3 * EPS0 * RT * c));
function colloid({ sigma = -0.02, c = 10, resolved = false, grid } = {}) {
  const off = (z) => (VT / z) * Math.log(c / 1000);
  return {
    T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { particle: { epsr: 2, species: {} }, water: { epsr: resolved ? 78.3 : 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    // (beside the analytic layer the water's cells are its bulk's: the layer's edge-cell rule wants them wide)
    regions: [{ name: 'particle', material: 'particle', length: 1e-8 }, { name: 'water', material: 'water', length: resolved ? 3e-7 : 1e-6, c0: { 'Na+': c, 'Cl-': c }, grid: grid ?? { hmin: 2e-8, hmax: 1e-7 } }],
    interfaces: { 'particle|water': resolved ? { dipole: 0, sheetCharge: sigma } : { capacitance: { C: 0.5 }, dipole: 0, diffuse: { epsr: 78.3 }, sheetCharge: sigma } },
    contacts: { left: { phi: 'uncharged' }, right: { V: 0, terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: off(1) }, 'Cl-': { type: 'equilibrium', offset: off(-1) } } } },
  };
}

test('a charged colloid face beside an analytic diffuse layer: its drop is Grahame\'s, the layer holds −σ, and the face reads its sheetCharge', () => {
  for (const sigma of [-0.05, -0.01, 0.002, 0.03]) {
    for (const c of [10, 100]) {
      const r = compile2(colloid({ sigma, c })).solve();
      assert.ok(r.ok, r.reason);
      const f = r.interfaces['particle|water'];
      assert.ok(Math.abs(f.diffuse.right.psi / grahame(sigma, c) - 1) < 1e-12, `σ ${sigma}, c ${c}: ψ₀ ${f.diffuse.right.psi} vs Grahame's ${grahame(sigma, c)}`);
      assert.ok(Math.abs(f.diffuse.right.charge + sigma) < 1e-14, `σ ${sigma}, c ${c}: the layer's charge ${f.diffuse.right.charge}`);
      assert.equal(f.sheetCharge, sigma);
      // on the face's right plate: the membrane between the planes carries none of it (the particle,
      // uncharged behind, holds no field), so its two planes sit at one φ (its dipole 0)
      // (the left plane, the particle's resolved side, is its edge node)
      const left = r.phi[r.region.lastIndexOf(0)];
      assert.ok(Math.abs(left - f.planes.right) < 1e-12, `σ ${sigma}, c ${c}: the membrane's planes ${left}, ${f.planes.right}`);
    }
  }
  // none given: 0, read as 1.x's was
  assert.equal(compile2(colloid({ sigma: 0 })).solve().interfaces['particle|water'].sheetCharge, 0);
});

test('the colloid resolved (εr 78.3, a pinned face): 1.x\'s ψ₀ on the same grids, to the last bits, converging on Grahame\'s', () => {
  // (1.x's sheetCharge on the same device and grids, x/colloid1x.mjs: σ −0.02 C/m², 10 mM. The box
  // scheme converges slowly in the edge cell here, 1.x's as 2.0's: 1.4e-4, 6.0e-5, 3.3e-5 off)
  const errors = [];
  for (const [s, oneX] of [[1, -0.06698078926006187], [0.5, -0.0669863990448223], [0.25, null]]) {
    const r = compile2(colloid({ resolved: true, grid: { hmin: 4e-11 * s, hmax: 1e-9 * s, ratio: 1.02 } })).solve();
    assert.ok(r.ok, r.reason);
    const g = r.region.indexOf(1), psi = r.phi[g] - r.phi.at(-1);
    if (oneX !== null) assert.ok(Math.abs(psi / oneX - 1) < 1e-13, `scale ${s}: ψ₀ ${psi} vs 1.x's ${oneX}`);
    errors.push(Math.abs(psi / grahame(-0.02, 10) - 1));
  }
  assert.ok(errors[0] < 2e-4 && errors[1] < errors[0] / 2 && errors[2] < errors[1] / 1.5, `|ψ₀/Grahame − 1|: ${errors}`);
});

test('a spherical colloid: its surface potential against Debye–Hückel\'s σa/(ε(1 + κa)), a sheet booked through the face\'s area at its radius', () => {
  // (a 5 nm particle in 10 mM NaCl, κa 1.646, σ small enough to be linear: ψ₀ ≈ 0.27 mV, its sinh's
  // correction ~(ψ₀/2V_T)²/6 = 2e-5; measured 4e-5 to 6e-5 off on these grids)
  const c = 10, a = 5e-9, kappa = Math.sqrt((2 * F * F * c) / (78.3 * EPS0 * RT));
  for (const sigma of [-1e-4, 2e-4]) {
    const def = colloid({ sigma, c, resolved: true, grid: { hmin: 1e-11, hmax: 5e-10, ratio: 1.02 } });
    def.geometry = { type: 'spherical', r0: 0 };
    def.regions[0] = { ...def.regions[0], length: a, grid: { hmin: 2.5e-10, hmax: 5e-10 } };
    def.regions[1].length = 1e-7;
    const r = compile2(def).solve();
    assert.ok(r.ok, r.reason);
    const g = r.region.indexOf(1), psi = r.phi[g] - r.phi.at(-1), want = (sigma * a) / (78.3 * EPS0 * (1 + kappa * a));
    assert.ok(Math.abs(psi / want - 1) < 2e-4, `σ ${sigma}: ψ₀ ${psi} vs ${want}`);
  }
});

test('sheetCharge: what is refused, by name', () => {
  // a metal's face holds its own charge
  const metalFace = { T: 298.15, species: [{ name: 'e-', z: -1 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { Pt: { conductor: { species: 'e-', conductivity: 1e7 } }, water: { epsr: 78.3, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } } },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'w', material: 'water', length: 1e-7, c0: { 'Na+': 10, 'Cl-': 10 } }],
    interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, sheetCharge: 1e-3 }],
    contacts: { left: { terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk', V: 0 }, right: {} } };
  refuses(metalFace, /interfaces\[0\]\.sheetCharge: a metal's face holds its own charge, its capacitance's C·\(V − zeroCharge − φ\)/);
  // with planes given, a charge is its plane's
  const d = mos(0.3);
  d.interfaces[0] = { sheetCharge: 1e-3, planes: [{ name: 'Si/ox' }], gaps: [{ dipole: 0 }, { dipole: 0 }] };
  refuses(d, /interfaces\[0\]\.sheetCharge: with planes given, a charge is its plane's fixedCharge/);
  const e = mos(0.3);
  e.interfaces[0].sheetCharge = 'big';
  refuses(e, /interfaces\[0\]\.sheetCharge \(C\/m²\) must be a finite number/);
  // between two sides of neutral species alone (no φ), nothing holds it
  const gas = { T: 298.15, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { a: { epsr: 0, species: { X: { D: 1e-5, mu0: 0 } } }, b: { epsr: 0, species: { X: { D: 1e-5, mu0: 0 } } } },
    regions: [{ name: 'a', material: 'a', length: 1e-3, c0: { X: 1 } }, { name: 'b', material: 'b', length: 1e-3, c0: { X: 1 } }], interfaces: [{ sheetCharge: 1e-3 }],
    contacts: { left: { species: { X: { type: 'equilibrium', mu: 0 } } }, right: {} } };
  refuses(gas, /interfaces\[0\]\.sheetCharge: neither side has a φ/);
});
