// A conductor's face beside a strictly neutral (ε = 0) electrolyte (Wave 2B): metal | Stern gap |
// the electrolyte's plane, its diffuse layer an exact Gouy–Chapman isotherm there (src2/diffuse.js),
// and Butler–Volmer read at that plane: Frumkin's correction. Each against a closed form, and
// against the same cell with its layer resolved on the grid (ε = 78.3, fine cells).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { advance } from '../src2/advance.js';
import { branch } from '../src2/branch.js';
import * as P from '../src2/probe.js';
import { checkConsistency } from './consistency.js';
import { FARADAY as F, GAS_CONSTANT as Rg, EPS0 } from '../src2/constants.js';
import { metal, held } from './electrode-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const T = 298.15, RT = Rg * T, f = F / RT, EPSR = 78.3, eps = EPSR * EPS0;
const ANALYTIC = { hmin: 5e-8, hmax: 1e-7, ratio: 1.2 }, RESOLVED = { hmin: 5e-11, hmax: 5e-9, ratio: 1.05 };

// Pt | NaCl | Pt, each face capacitive (C, zeroCharge) and blocking: the salt strictly neutral with
// an analytic layer on each face's plane, or resolved (ε = 78.3) on the grid
export function gcsCell(V, { analytic = true, C = 0.2, zc = 0.1, c0 = 10, L = 1e-6, grid, mirrored = false, permuted = false } = {}) {
  const species = [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }];
  return {
    T, species: permuted ? [...species].reverse() : species,
    materials: { water: { epsr: analytic ? 0 : EPSR, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: L, c0: { 'Na+': c0, 'Cl-': c0 } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [0, 1].map(() => ({ phi: { type: 'capacitive', C }, zeroCharge: zc, ...(analytic && { diffuse: { epsr: EPSR } }) })),
    contacts: mirrored ? { left: held({ V }), right: held() } : { left: held(), right: held({ V }) },
    grid: grid ?? (analytic ? ANALYTIC : RESOLVED),
  };
}
const mid = (m) => (m.spec.grid.regionStart[1] + m.spec.grid.regionEnd[1]) >> 1;
const conc = (m, sol, name, k) => {
  const i = m.spec.speciesIndex.get(name), mat = m.spec.materials[m.spec.regions[m.spec.grid.nodeRegion[k]].material];
  return mat.cRef[i] * Math.exp((sol.mu[name][k] - m.spec.species[i].z * F * sol.phi[k] - mat.mu0[i]) / RT);
};
// Stern and Grahame in series for a 1:1 salt at bulk c: C·(E − φ2) = √(8εRTc)·sinh(fφ2/2), E the
// face's drop from its zero charge; returns the metal's charge and the differential capacitance
function gcs(E, c, C = 0.2) {
  const g = (p) => Math.sqrt(8 * eps * RT * c) * Math.sinh((f * p) / 2);
  let lo = -3, hi = 3;
  for (let k = 0; k < 200; k++) { const p = (lo + hi) / 2; if (C * (E - p) - g(p) > 0) lo = p; else hi = p; }
  const p = (lo + hi) / 2, Cd = Math.sqrt(8 * eps * RT * c) * (f / 2) * Math.cosh((f * p) / 2);
  return { q: g(p), phi2: p, Cdl: 1 / (1 / C + 1 / Cd) };
}

test('a conductor\'s face beside an ε = 0 electrolyte takes a diffuse layer on its plane, and needs one; a resolved electrolyte takes none', () => {
  const d = gcsCell(0.1);
  assert.throws(() => compile({ ...d, interfaces: d.interfaces.map(({ diffuse, ...x }) => x) }), (e) => e instanceof SliceError && /its electrolyte is strictly neutral \(ε = 0\), so its countercharge needs a diffuse layer: give diffuse: \{ epsr \}/.test(e.message));
  const r = gcsCell(0.1, { analytic: false });
  assert.throws(() => compile({ ...r, interfaces: r.interfaces.map((x) => ({ ...x, diffuse: { epsr: EPSR } })) }), (e) => e instanceof SliceError && /a diffuse layer is a strictly neutral \(ε = 0\) electrolyte's; 'water' \(ε > 0\) resolves its own/.test(e.message));
  const m = compile(d);
  assert.deepEqual(m.spec.faces[0].planes.map((p) => [p.name, !!p.diffuse]), [['metal', false], ['edge', true]]);
  assert.equal(m.layers.length, 2, 'one layer on each face');
});

test('Gouy–Chapman–Stern at the blocking metal electrode: the analytic face is the closed form, and the resolved face agrees to its grid error', () => {
  // The analytic face is the model: Stern C in series with the Gouy–Chapman layer, at the bulk the
  // cell's layers leave (they take up salt: 1% of it at 0.3 V across this 1 µm cell). Each face sits
  // at ±V/2 from its zero charge (a symmetric salt, a blocking cell: σ_left = −σ_right).
  for (const V of [0.01, 0.1, 0.3]) {
    const states = [true, false].map((analytic) => {
      const m = compile(gcsCell(V, { analytic })), s = solve(m, null);
      assert.ok(s.ok, `${analytic ? 'analytic' : 'resolved'}, ${V} V: ${s.reason}`);
      const sol = solution(m, s.state);
      return { m, sol, q: sol.electrodes[1].charge, c: conc(m, sol, 'Na+', mid(m)) };
    });
    const [a, r] = states, closed = gcs(V / 2, a.c);
    near(a.q, closed.q, 1e-12, `${V} V: the analytic face's charge, Stern and Grahame`);
    near(a.sol.electrodes[0].charge, -a.q, 1e-12, `${V} V: and the left face's, its opposite`);
    near(r.q, a.q, 3e-4, `${V} V: the resolved face's (hmin 5e-11, ratio 1.05: its grid error)`);
    assert.equal(a.sol.electrodes[1].resolution, 0, 'an analytic layer has no cell to resolve');
  }
  // the cell's differential capacitance dσ/dV (each face moving by dV/2, its bulk with it)
  const at = (V, analytic) => { const m = compile(gcsCell(V, { analytic })), sol = solution(m, solve(m, null).state); return { q: sol.electrodes[1].charge, closed: gcs(V / 2, conc(m, sol, 'Na+', mid(m))).q }; };
  for (const V of [0.01, 0.3]) {
    const dV = 1e-3, [ap, am, rp, rm] = [at(V + dV, true), at(V - dV, true), at(V + dV, false), at(V - dV, false)];
    const Ca = (ap.q - am.q) / (2 * dV), Cr = (rp.q - rm.q) / (2 * dV);
    near(Ca, (ap.closed - am.closed) / (2 * dV), 1e-9, `${V} V: the analytic capacitance, the closed form's`);
    near(Cr, Ca, 5e-4, `${V} V: resolved against analytic`);
  }
});

test('the blocking electrode\'s admittance two ways, up to where the resolved salt\'s own displacement and layer dynamics enter', () => {
  // At zero charge (zeroCharge 0, V = 0) the analytic cell is exactly R_s + 2/(iωC_dl): the bulk a
  // resistor L/κ, each layer an equilibrium capacitance. The resolved cell differs by construction
  // where its salt's ε carries displacement (ω ~ κ/ε = 1.1e8 rad/s) and its layer charges by
  // diffusion (ω ~ D/λ_D² = 1.1e8 rad/s): compared up to 1e5 rad/s, three decades below. There its
  // Re Y is lower by ~3λ_D/L: its layer has a thickness, which the analytic one (on its plane) doesn't,
  // and the bulk resistor it charges through is shorter by it (0.89% at L = 1 µm, 0.065% at 10 µm).
  const omegas = [1, 1e3, 1e5], c0 = 10, L = 1e-6, C = 0.2;
  const Z = (analytic) => { const m = compile(gcsCell(0, { analytic, zc: 0 })), s = solve(m, null); assert.ok(s.ok, s.reason); const z = impedance(m, s.state, { terminals: ['right'], omegas }); assert.ok(z.ok, z.reason); return z; };
  const za = Z(true), zr = Z(false);
  const kappa = (F * F / RT) * 1e-9 * 2 * c0, Rs = L / kappa + 2e-6 / 9.523809523809524e6, Cd = Math.sqrt(8 * eps * RT * c0) * (f / 2), Cc = 1 / (2 / C + 2 / Cd);
  omegas.forEach((w, k) => {
    const re = Rs, im = -1 / (w * Cc), d = re * re + im * im;
    near(za.Y.re[k], re / d, 1e-12, `ω ${w}: Re Y, analytic`);
    near(za.Y.im[k], -im / d, 1e-12, `ω ${w}: Im Y, analytic`);
    near(zr.Y.im[k], za.Y.im[k], 3e-4, `ω ${w}: Im Y, resolved`);
    const gap = 1 - zr.Y.re[k] / za.Y.re[k];
    assert.ok(gap > 0.006 && gap < 0.012, `ω ${w}: Re Y, resolved below analytic by ${gap} (3λ_D/L = 0.0091)`);
  });
});

test('the analytic electrode through every driver: impedance, stability, a jump (no impulse: an ε = 0 bulk has no geometric capacitor) charging at R_s·C, branch, and the consistency harness', () => {
  const m = compile(gcsCell(0.1)), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const st = stability(m, s.state, { modes: 2 });
  assert.ok(st.ok && st.modes.every((q) => q.lambda.re < 0), st.reason ?? JSON.stringify(st.modes));
  // a 10 mV jump: the layers can't charge at once through the bulk, so nothing passes at the jump,
  // and the first current is ΔV/R_s; it settles on the steady plate at 0.11 V
  const a = advance(m, s.state, { V: { right: 0.11 } }, { t1: 1e-9 });
  assert.ok(a.ok, a.reason);
  for (const x of Object.values(a.state.impulses?.[0]?.terminals ?? {})) assert.ok(Math.abs(x.charge) < 1e-15, `impulse ${x.charge}`);
  const c = conc(m, solution(m, s.state), 'Na+', mid(m)), Rs = 1e-6 / ((F * F / RT) * 1e-9 * 2 * c);
  near(a.state.terminals.right.current, 0.01 / Rs, 2e-3, 'the first current, ΔV/R_s');
  const later = advance(m, a.state, { V: { right: 0.11 } }, { t1: 1e-3 }), steady = solve(m, s.state, { V: { right: 0.11 } });
  assert.ok(later.ok && steady.ok, later.reason ?? steady.reason);
  near(solution(m, later.state).electrodes[1].charge, solution(m, steady.state).electrodes[1].charge, 1e-7, 'charged to the steady plate');
  const cold = advance(m, null, { V: { right: 0.1 } }, { t1: 1e-6 });
  assert.ok(cold.ok, `a cold start: ${cold.reason}`);
  const b = branch(m, s.state, { terminal: 'right', to: 0.3 });
  assert.ok(b.ok, b.reason);
  near(solution(m, solve(m, s.state, { V: { right: 0.3 } }).state).terminals.right.V, b.points.at(-1).V, 1e-12, 'branch reaches 0.3 V');
  const r = checkConsistency(m, s.state, { terminal: 'right' });
  assert.ok(r.ok, r.checks.map((x) => `${x.name}: ${x.pass} ${x.note ?? ''}`).join('\n'));
  for (const k of ['derivatives', 'electricalGauge', 'storage']) assert.deepEqual(P[k](m), [], k);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 2 }))) assert.deepEqual(v.violations, [], kind);
  assert.deepEqual(P.chemicalGauge(gcsCell(0.1), [0.3, -0.2, 0.5], { samples: 2 }), []);
});

test('mirror and permutation of the analytic electrode: the same charges', () => {
  const q = (o) => { const m = compile(gcsCell(0.2, o)); return solution(m, solve(m, null).state).electrodes.map((e) => e.charge); };
  const base = q({}), mir = q({ mirrored: true }), per = q({ permuted: true });
  near(mir[0], base[1], 1e-10, 'mirrored'); near(mir[1], base[0], 1e-10, 'mirrored');
  near(per[0], base[0], 1e-12, 'permuted'); near(per[1], base[1], 1e-12, 'permuted');
});
