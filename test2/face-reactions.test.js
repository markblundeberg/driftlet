// Reactions at a face beside no conductor (1.x's #33, #34): at a pinned face or a capacitive one
// (a membrane), each participant on its side, a species held on both sides labelled with it,
// 'Li+(left)' or 'Li+(b)' (its region's name, or its material's where that names one side); at
// Butler–Volmer (k0, alpha), its prefactor at each participant's concentration on its own side (at the
// side's plane: the edge node, or beside an analytic diffuse layer the layer's plane, as the face's
// permeability links read it); or interface SRH, srh: { vn, vp, n1 } on a reaction consuming a
// negative and a positive species. Each against 1.x's own test and its closed form: excitons split at
// a donor|acceptor face (test/exciton.test.js: the collected current from exciton diffusion, V_oc from
// charge-transfer recombination), Li⁺ transfer between two ionic conductors (test/kinetics.test.js),
// SRH at an n⁺|p face (test/srh.test.js), and a cell's Na⁺/K⁺ pump (test/membrane.test.js: the
// pump–leak steady state is Mullins–Noda whatever the pump's kinetics, and a pump with nothing
// leaking back stalls at its static head). The pump here is Butler–Volmer; 1.x's test checked its
// one-sided vmax/K law, whose successor, a reversible two-state law, test2/saturating.test.js checks on
// the same cell (1.x's spelling refused by name, docs/migration.md).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { compile as compile2 } from '../src2/index.js';
import { checkConsistency } from './consistency.js';
import { EXCITON, exciton, IONIC, ionic, SRH, Si, srhFace, CELL, cell, pump } from './face-reactions-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const solved = (def, controls) => { const m = compile(def), s = solve(m, null, controls); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const rates = (sol, f = 0) => sol.faceReactions.filter((r) => r.face === f).map((r) => r.rate);
const clean = (m, what) => {
  assert.deepEqual(P.secondLaw(m, { samples: 16 }), [], `${what}: second law`);
  assert.deepEqual(P.derivatives(m, { samples: 4 }), [], `${what}: derivatives`);
  assert.deepEqual(P.electricalGauge(m, { samples: 4 }), [], `${what}: electrical gauge`);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], `${what}: ${kind}`);
};

test('excitons diffuse to the face and split there: the current is FΦ∫αe^{−αx}η(x)dx, η from exciton diffusion (1.x\'s exciton test)', () => {
  // Light enters through the anode, which blocks excitons (X′ = 0); the face takes them at the velocity
  // its splitting reaction gives, v = k₀e^{α(E_X − E_CT)/kT}/c_ref (X = h⁺ + e⁻ at α ½, its products at
  // their contacts' levels, near c_ref·e^{−E_CT/2kT}... folded into v), so −D X′ = v X there. Then
  // η(x) = cosh(x/L)/(cosh(d/L) + (D/vL) sinh(d/L)), L = √(Dτ), and the integral is closed-form. Every
  // split exciton is one electron of current, less what recombines at the face: J = F(r_split − r_CT).
  const { T, N, EX, HOMO, LUMO, tauX, alpha, flux, kSplit } = EXCITON, VT = (GAS_CONSTANT * T) / F;
  const v = (kSplit * Math.exp((0.5 * (EX - (HOMO - LUMO))) / VT)) / N;
  for (const [d, LX] of [[20e-9, 10e-9], [60e-9, 10e-9], [20e-9, 30e-9], [100e-9, 30e-9]]) {
    const { m, sol } = solved(exciton({ d, LX }));
    const D = (LX * LX) / tauX, k = 1 / LX;
    const integral = 0.5 * (-Math.expm1(-(alpha - k) * d) / (alpha - k) + -Math.expm1(-(alpha + k) * d) / (alpha + k));
    const split = (flux * alpha * integral) / (Math.cosh(d / LX) + (D / (v * LX)) * Math.sinh(d / LX));
    const [rSplit, rCT] = rates(sol);
    near(rSplit, split, 5e-4, `d ${d}, L ${LX}: split against theory`);
    // (holes leave by the anode: the left terminal's current, into the device, is −F(r_split − r_CT))
    near(-sol.terminals.left.current, F * (rSplit - rCT), 1e-12, `d ${d}, L ${LX}: J = F(r_split − r_CT)`);
    assert.ok(rCT < 1e-2 * rSplit, `little recombines at short circuit: ${rCT / rSplit}`);
    if (d === 20e-9 && LX === 10e-9) clean(m, 'exciton');
  }
});

test('the open-circuit voltage is set by charge-transfer recombination: V_oc = V_T ln(J_ph/J₀ + 1), J₀ = F k₀ e^{−(1−α)E_CT/kT}', () => {
  // At open circuit no current flows in either layer, so the levels are flat from each contact to the
  // face, μ̄_e + μ̄_h = qV_oc there, and e⁻ + h⁺ → 0 at Butler–Volmer is J₀(e^{V_oc/V_T} − 1): detailed
  // balance across the charge-transfer gap, whatever the layers' transport.
  const { T, HOMO, LUMO, kCT } = EXCITON, VT = (GAS_CONSTANT * T) / F;
  const J0 = F * kCT * Math.exp((-0.5 * (HOMO - LUMO)) / VT);
  for (const light of [0.01, 1, 3]) {
    const { sol } = solved(exciton({ d: 20e-9, LX: 10e-9, right: { I: 0 }, light }));
    const Voc = sol.terminals.left.V - sol.terminals.right.V; // the anode is the positive one
    const theory = VT * Math.log((F * rates(sol)[0]) / J0 + 1);
    assert.ok(Math.abs(Voc - theory) < 1e-6, `light ${light}×: V_oc ${Voc}, theory ${theory}`);
  }
});

test('ion transfer across a pinned face at Butler–Volmer: equilibrium, the rate law at the face\'s state, and each label naming the same side (1.x\'s kinetics test)', () => {
  const { T, X } = IONIC, RT = GAS_CONSTANT * T, k0 = 1e-3, a = 0.3;
  // Li⁺ is on both sides, so its link must be given: here it crosses only by the reaction
  refuses(ionic({ reactions: [{ equation: 'Li+(left) = Li+(right)', k0, alpha: a }] }), /interfaces\[0\]\.species\.Li\+: 'Li\+' takes part in reactions\[0\] and is on both sides, so give its link/);
  const spelt = ['Li+(left) = Li+(right)', 'Li+(a) = Li+(b)', 'Li+(A) = Li+(B)'].map((equation) => {
    const m = compile(ionic({ species: { 'Li+': 'blocked' }, reactions: [{ equation, k0, alpha: a }] }));
    const eq = solve(m, null);
    assert.ok(eq.ok, eq.reason);
    const sol = solution(m, eq.state);
    assert.ok(Math.abs(sol.terminals.right.current) < 1e-15, `${equation}: no current at equilibrium`);
    const mu = sol.mu['Li+'];
    assert.ok((Math.max(...mu) - Math.min(...mu)) / RT < 1e-12, `${equation}: Li⁺ flat at equilibrium`);
    const { grid: g } = m.spec, gL = g.regionEnd[0], gR = g.regionStart[1];
    const out = [];
    for (const V of [0.01, 0.2, -0.1]) {
      const s = solve(m, eq.state, { V: { right: V } });
      assert.ok(s.ok, s.reason);
      const r = solution(m, s.state);
      // (the overpotential is carried by thin space-charge layers either side of the pinned φ, so the
      // law is checked at the face's own state)
      const af = (r.mu['Li+'][gL] - r.mu['Li+'][gR]) / RT;
      const law = k0 * (r.c['Li+'][gL] / 1000) ** (1 - a) * (r.c['Li+'][gR] / 1000) ** a * (Math.exp(a * af) - Math.exp(-(1 - a) * af));
      near(rates(r)[0], law, 1e-8, `${equation}, V ${V}: the rate against its law`);
      // (the current into the device at the right terminal: Li⁺ leaving it toward −x, −F·r)
      near(r.terminals.right.current, -F * law, 1e-8, `${equation}, V ${V}: the current is F·r`);
      out.push(rates(r)[0]);
    }
    if (equation.includes('left')) clean(m, 'ion transfer');
    return out;
  });
  for (const s of spelt.slice(1)) s.forEach((r, k) => near(r, spelt[0][k], 1e-12, 'a region\'s or a material\'s label is the side\'s'));
  assert.ok(X > 0);
});

test('SRH at a face: zero in the dark, the law at the two edge nodes under light, and every pair either collected or recombined there (1.x\'s srh test)', () => {
  const { T, vn, vp, G, Lp } = SRH, RT = GAS_CONSTANT * T;
  const dark = solved(srhFace({ light: false }));
  assert.ok(Math.abs(rates(dark.sol)[0]) < 1e-20, `dark rate ${rates(dark.sol)[0]}`);
  for (const V of [0, 0.4, 0.5]) {
    const { m, sol } = solved(srhFace({ V }));
    const { grid: g } = m.spec, gL = g.regionEnd[0], gR = g.regionStart[1];
    const n = sol.c['e-'][gL], p = sol.c['h+'][gR], a = (sol.mu['e-'][gL] + sol.mu['h+'][gR]) / RT;
    const n1 = Math.sqrt(n * p * Math.exp(-a)); // (midgap, from the state: n·p·e^{−a} is n_i² across a face of dipole 0)
    const law = (n * p * -Math.expm1(-a)) / ((n + n1) / vp + (p + n1) / vn);
    near(rates(sol)[0], law, 1e-9, `V ${V}: the rate against its law`);
    // every pair made in the p side is collected (electrons out by the left) or recombines at the face
    // (electrons leave by the left: the current into the device there is +F(G·L − r))
    near(sol.terminals.left.current, F * (G * Lp - rates(sol)[0]), 1e-9, `V ${V}: J = F(G·L − r)`);
    if (V === 0.4) clean(m, 'face SRH');
  }
});

test('SRH at a face with a dipole: p₁ = n·p·e^{−a}/n₁ at the face\'s state, across its step; n1 given is the law\'s, with unequal velocities', () => {
  // A dipole moves φ between the two edge nodes, so n·p·e^{−a} there is n_i²·e^{−z·dipole/V_T}, not n_i²;
  // 1.x took p₁ from the state, and 2.0 from that product, fixed at a pinned face. (The dark rate is zero
  // at any p₁, the law vanishing with its affinity: what shows p₁ is a deep trap, n₁ small, its p₁
  // outweighing p in the denominator.)
  const { T } = SRH, RT = GAS_CONSTANT * T;
  for (const dipole of [0.05, -0.05]) {
    const dark = solved(srhFace({ light: false, dipole }));
    assert.ok(Math.abs(rates(dark.sol)[0]) < 1e-20, `dipole ${dipole}: dark rate ${rates(dark.sol)[0]}`);
  }
  // (and unequal velocities, which 1.x's test, at v_n = v_p, couldn't tell apart)
  const n1 = 1e-25, vn = 4 * SRH.vn, vp = SRH.vp / 4;
  for (const dipole of [0.05, -0.05]) {
    const { m, sol } = solved(srhFace({ V: 0.4, dipole, srh: { vn, vp, n1 } }));
    const { grid: g } = m.spec, gL = g.regionEnd[0], gR = g.regionStart[1];
    const n = sol.c['e-'][gL], p = sol.c['h+'][gR], a = (sol.mu['e-'][gL] + sol.mu['h+'][gR]) / RT;
    const p1 = (n * p * Math.exp(-a)) / n1;
    assert.ok(p1 > 10 * p, `dipole ${dipole}: p₁ ${p1} outweighs p ${p}, so the law reads it`);
    near(rates(sol)[0], (n * p * -Math.expm1(-a)) / ((n + n1) / vp + (p + p1) / vn), 1e-9, `dipole ${dipole}: n1 given`);
    if (dipole > 0) clean(m, 'face SRH with a dipole');
  }
});

test('SRH at a face under Fermi–Dirac statistics: each carrier\'s emission scales by its own γ = c/(c_ref·e^ζ), n₁ → γ_n·n₁, p₁ → γ_p·p₁ (1.x\'s degenerate SRH, at a face)', () => {
  // An n⁺⁺ side at 1e20 cm⁻³ (γ_n ≈ 0.75 at its edge, depleted toward the p side): the law with each γ read from the state, n₁ the
  // face's midgap √K (K = c_ref,n·c_ref,p·e^{−(μ°_n + μ°_p)/RT}, dipole 0), p₁ = K/n₁; and n1 given.
  const { T, vn, vp } = SRH, RT = GAS_CONSTANT * T, { 'e-': el, 'h+': ho } = Si.materials.Si.species;
  const K = el.cRef * ho.cRef * Math.exp(-(el.mu0 + ho.mu0) / RT);
  // (midgap; and a shallow trap, n₁ above n, where γ_n·n₁ is a quarter of the denominator: at midgap
  // or deeper it is negligible beside n, and the law couldn't tell γ_n from 1)
  for (const n1 of [undefined, 1e3]) {
    const { m, sol } = solved(srhFace({ V: 0.4, degenerate: true, srh: { vn: 4 * vn, vp: vp / 4, ...(n1 && { n1 }) } }));
    const { grid: g } = m.spec, gL = g.regionEnd[0], gR = g.regionStart[1];
    const n = sol.c['e-'][gL], p = sol.c['h+'][gR], a = (sol.mu['e-'][gL] + sol.mu['h+'][gR]) / RT;
    const gamma = (s, gg, sp) => sol.c[s][gg] / (sp.cRef * Math.exp((sol.mu[s][gg] - sp.mu0 - (s === 'e-' ? -1 : 1) * F * sol.phi[gg]) / RT));
    const gn = gamma('e-', gL, el), gp = gamma('h+', gR, ho), q1 = n1 ?? Math.sqrt(K);
    assert.ok(gn < 0.9 && Math.abs(gp - 1) < 1e-6, `degenerate electrons, Boltzmann holes: γ_n ${gn}, γ_p ${gp}`);
    const law = (n * p * -Math.expm1(-a)) / ((n + gn * q1) / (vp / 4) + (p + (gp * K) / q1) / (4 * vn));
    near(rates(sol)[0], law, 1e-9, `n1 ${n1 ?? 'midgap'}: the rate against its law with γ`);
    if (n1) assert.ok(gn * q1 > n, `the shallow trap's γ_n·n₁ ${gn * q1} outweighs n ${n}`);
    if (!n1) clean(m, 'face SRH, Fermi–Dirac');
  }
});

test('a Na⁺/K⁺ pump on a membrane, closed cell: the pump–leak steady state is Mullins–Noda, Cl⁻ at Nernst, and the pump runs at its law at the planes (1.x\'s membrane test)', () => {
  // No net flux of anything at steady state: Na⁺ leaks in as fast as the pump puts it out (3 per cycle),
  // K⁺ leaks out as it brings it in (2 per cycle), so the leaks are in the ratio 3:2 whatever the pump's
  // kinetics, V_m = V_T ln((r·P_K·K_o + P_Na·Na_o)/(r·P_K·K_i + P_Na·Na_i)), r = 3/2, in the bulks'
  // concentrations (each GHK leak at its planes' is the bulks' times one factor common to the cations).
  const { T, OUT, REST: Pm } = CELL, RT = GAS_CONSTANT * T, VT = RT / F;
  const Vm = (sol) => sol.phi.at(-1) - sol.phi[0];
  const inside = (sol) => Object.fromEntries(['Na+', 'K+', 'Cl-', 'A-'].map((s) => [s, sol.c[s].at(-1)]));
  const at = {};
  for (const resolved of [false, true]) {
    for (const k0 of [1, 10]) {
      const { m, sol } = solved(cell({ reactions: [pump(50e3, k0)], resolved }));
      const i = inside(sol), r = 1.5;
      const mn = VT * Math.log((r * Pm['K+'] * OUT['K+'] + Pm['Na+'] * OUT['Na+']) / (r * Pm['K+'] * i['K+'] + Pm['Na+'] * i['Na+']));
      near(Vm(sol), mn, 1e-9, `${resolved ? 'resolved' : 'ε = 0'}, k0 ${k0}: V_m against Mullins–Noda`);
      near(Vm(sol), -VT * Math.log(OUT['Cl-'] / i['Cl-']), 1e-9, 'Cl⁻ at its Nernst potential');
      // the rate at the face's state: Butler–Volmer at α ½ on the planes' concentrations (resolved: the
      // edge nodes; beside a diffuse layer, c_edge·e^{−z(φ_plane − φ_edge)/V_T})
      const { grid: g } = m.spec, gL = g.regionEnd[0], gR = g.regionStart[1];
      const plane = (side) => sol.faces.find((x) => x.kind === 'plane' && x.plane === side)?.value;
      const c = (s, gg, side) => sol.c[s][gg] * (resolved ? 1 : Math.exp((-(s === 'Cl-' ? -1 : 1) * (plane(side) - sol.phi[gg])) / VT));
      const A = 50e3 + 3 * (sol.mu['Na+'][gR] - sol.mu['Na+'][gL]) + 2 * (sol.mu['K+'][gL] - sol.mu['K+'][gR]), a = A / RT;
      const pre = k0 * ((c('Na+', gR, 'right') / 1000) ** 3 * (c('K+', gL, 'left') / 1000) ** 2 * (c('Na+', gL, 'left') / 1000) ** 3 * (c('K+', gR, 'right') / 1000) ** 2) ** 0.5;
      near(rates(sol)[0], pre * (Math.exp(a / 2) - Math.exp(-a / 2)), 1e-9, `${resolved ? 'resolved' : 'ε = 0'}, k0 ${k0}: the pump's rate against its law`);
      // the leaks, GHK across the membrane between its planes, J = P·u·(c_L − c_R·e^u)/(e^u − 1) toward
      // the cytoplasm, u = z(φ_R − φ_L)/V_T: Na⁺ leaks in exactly as fast as the pump puts it out (3 per
      // cycle), K⁺ out as fast as it brings it in (2)
      const phiP = (side, gg) => (resolved ? sol.phi[gg] : plane(side));
      const ghk = (s, Pm) => {
        const u = ((s === 'Cl-' ? -1 : 1) * (phiP('right', gR) - phiP('left', gL))) / VT;
        return (Pm * u * (c(s, gL, 'left') - c(s, gR, 'right') * Math.exp(u))) / Math.expm1(u);
      };
      near(ghk('Na+', Pm['Na+']), 3 * rates(sol)[0], 1e-8, 'Na⁺ leaks in as fast as it is pumped out');
      near(ghk('K+', Pm['K+']), -2 * rates(sol)[0], 1e-8, 'K⁺ leaks out as fast as it is pumped in');
      at[`${resolved}:${k0}`] = { K: i['K+'], V: Vm(sol) };
      if (!resolved && k0 === 1) clean(m, 'pump');
    }
    // a stronger pump keeps the cell further from equilibrium: more K⁺ in, more negative
    assert.ok(at[`${resolved}:10`].K > at[`${resolved}:1`].K && at[`${resolved}:10`].V < at[`${resolved}:1`].V, JSON.stringify(at));
  }
});

test('a pump with nothing leaking back stalls at its static head, 3Δμ̄_Na − 2Δμ̄_K = ΔG_ATP, its rate zero', () => {
  const { T, OUT } = CELL, RT = GAS_CONSTANT * T;
  for (const dG of [40e3, 50e3]) {
    const { sol } = solved(cell({ P: {}, reactions: [pump(dG)] }));
    const i = Object.fromEntries(['Na+', 'K+'].map((s) => [s, sol.c[s].at(-1)])), Vm = sol.phi.at(-1) - sol.phi[0];
    const dmu = (s) => RT * Math.log(i[s] / OUT[s]) + F * Vm; // μ̄_in − μ̄_out
    near(3 * -dmu('Na+') + 2 * dmu('K+'), dG, 1e-9, `ΔG ${dG}: the static head`);
    assert.ok(Math.abs(rates(sol)[0]) < 1e-20, `ΔG ${dG}: the stalled pump's rate ${rates(sol)[0]}`);
  }
});

test('the facade: a face keyed by its regions takes reactions labelled by region, and reports their rates by name', () => {
  const def = ionic({ species: { 'Li+': 'blocked' }, reactions: [{ equation: 'Li+(a) = Li+(b)', k0: 1e-3, alpha: 0.3 }] });
  const { interfaces: [face], ...rest } = def;
  const dev = compile2({ ...rest, version: 2, interfaces: { 'a|b': face } });
  const r = dev.solve({ V: { right: 0.05 } });
  assert.ok(r.ok, r.reason);
  // (the right contact raised: Li⁺ runs back, b to a, against the equation as written)
  const [rx] = r.interfaces['a|b'].rates;
  assert.ok(rx.rate < 0 && rx.equation === 'Li+(a) = Li+(b)' && r.interfaces['0'] === undefined, JSON.stringify(r.interfaces));
});

test('reactions at a non-conductor face: what is refused, by name', () => {
  const base = (rx, face = { species: { 'Li+': 'blocked' } }) => ionic({ ...face, reactions: [rx] });
  // a species held on both sides needs its side
  refuses(base({ equation: 'Li+ = 0', k0: 1 }), /interfaces\[0\]\.reactions\[0\]\.equation: 'Li\+' is on both sides \('a' and 'b'\), so say which: 'Li\+\(left\)' or 'Li\+\(right\)'/);
  // a label that names no side, or a side without the species
  refuses(base({ equation: 'Li+(c) = Li+(right)', k0: 1 }), /'Li\+\(c\)': 'c' names neither side of the face/);
  refuses(exciton({ d: 20e-9, LX: 10e-9, reactions: [{ equation: 'X = h+ + e-(left)', k0: 1 }] }), /'e-\(left\)': 'e-' is absent from 'donor' \(the face's left side\)/);
  // a participant twice, charge, a reaction that only moves nothing
  refuses(base({ equation: 'Li+(left) + Li+(a) = 2 Li+(right)', k0: 1 }), /'Li\+' \(left\) appears twice: give the net reaction/);
  refuses(exciton({ d: 20e-9, LX: 10e-9, reactions: [{ equation: 'X = h+', k0: 1 }] }), /charge doesn't balance/);
  refuses(base({ equation: 'Li+(left) = Li+(right)', k0: 1, alpha: 2 }), /alpha must be in \[0, 1\]/);
  refuses(base({ equation: 'Li+(left) = Li+(right)', k0: 1, vmax: 1, K: {} }), /reactions\[0\]\.vmax: 1\.x's vmax and K became saturating: \{ vmax, K, vmaxReverse \} in 2\.0/);
  refuses(base({ equation: 'Li+(left) = Li+(right)', k0: 1, lambda: 4e4 }), /reactions\[0\]\.lambda: Marcus–Hush–Chidsey is an electrode's \(a metal on one side\)/);
  // SRH: its fields, its stoichiometry, a face that holds a drop
  refuses(srhFace({ srh: { vn: 1 } }), /srh\.vp \(m\/s\) must be a positive number/);
  refuses(srhFace({ srh: { vn: 1, vp: 1, tauN: 1 } }), /srh\.tauN: not a field here/);
  refuses(srhFace({ equation: 'e-(left) + h+(right) = e-(right) + h+(left)' }), /SRH kinetics needs a reaction consuming one negative and one positive species and making none/);
  refuses(srhFace({ srh: undefined, k0: 1 }), /give k0 \(Butler–Volmer\), saturating \(a two-state law\) or srh \(SRH\), one of them/);
  // (a membrane holds a drop that moves: its p₁ would follow it)
  refuses(cell({ reactions: [{ equation: 'Na+(left) + Cl-(left) = 0', srh: { vn: 1, vp: 1 } }] }), /srh at a capacitive face is planned/);
});

test('a face reaction reading μ° of another temperature is warned of, and one whose μ° cancel (a pump within one water) isn\'t', () => {
  const d = ionic({ species: { 'Li+': 'blocked' }, reactions: [{ equation: 'Li+(left) = Li+(right)', k0: 1e-3 }] });
  d.materials.B.mu0T = 300; // (B's μ° for 300 K, the device at 298.15)
  const [w] = compile(d).spec.warnings;
  assert.ok(w?.code === 'definition.mu0T' && w.reads.includes('interfaces[0].reactions[0]'), JSON.stringify(w));
  const c = cell({ reactions: [pump()] });
  c.materials.water.mu0T = 298.15;
  assert.deepEqual(compile(c).spec.warnings, []);
});

// The drivers against each other on these devices (test2/consistency.js: "every driver must agree
// with every other before the feature is in"): impedance's Y(0) against fresh solves and branch's
// slope, stability's leading mode against advance, the amounts along branch and advance.
for (const [name, def, controls] of [
  ['Li⁺ transfer at 0.05 V', ionic({ species: { 'Li+': 'blocked' }, reactions: [{ equation: 'Li+(left) = Li+(right)', k0: 1e-3, alpha: 0.3 }] }), { V: { right: 0.05 } }],
  ['face SRH under light at 0.4 V', srhFace({ V: 0.4 })],
  ['the exciton cell at short circuit', exciton({ d: 20e-9, LX: 10e-9 })],
]) {
  test(`drivers agree with a face reaction beside no conductor: ${name}`, () => {
    const m = compile(def), s = solve(m, null, controls);
    assert.ok(s.ok, s.reason);
    const r = checkConsistency(m, s.state);
    const show = r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n');
    assert.ok(r.ok, show);
    for (const c of ['Y(0) vs fresh solves', 'Y(0) vs branch']) assert.equal(r.checks.find((x) => x.name === c)?.pass, true, `${c} must run and pass:\n${show}`);
  });
}
