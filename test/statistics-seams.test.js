// Where other features read a species under a statistics model (the stats review, 2.0/review-stats,
// and the expert reading, 2.0/expert-read): bulk reactions and faces' kinetics, an analytic diffuse
// layer beside a model, Debye–Hückel's range, Boltzmann's degeneracy, SG's far tail.
//
// Closed forms and references, each stated before testing:
// - Recombination in concentrations (fixtures/kinetics_fd.py, mpmath at 40 digits): at a node whose
//   carriers sit at ζ_n, ζ_p, n = N_c 𝓕_{1/2}(ζ_n), p = N_v 𝓕_{1/2}(ζ_p); radiative k n p (1 − e^{−a}),
//   Auger (C_n n + C_p p) n p (1 − e^{−a}), SRH n p (1 − e^{−a})/(τ_p(n + γ_n n₁) + τ_n(p + γ_p p₁)),
//   γ = 𝓕_{1/2}(ζ)/e^ζ (1.x's emission scaling); a = ζ_n + ζ_p + E_g/V_T. A shared lattice's A + B → C:
//   k c_A c_B (1 − e^{−a}), c_a = c_max w_a/(1 + Σw).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile } from '../src/compile.js';
import { compile as compileDevice } from '../src/api.js';
import { solve } from '../src/steady.js';
import { advance } from '../src/advance.js';
import { branch } from '../src/branch.js';
import { solution } from '../src/readout.js';
import * as K from '../src/conditions.js'; // (a namespace, as S)
import { semiconductor } from '../src/data.js';
import { evaluate, workspace } from '../src/assemble.js';
import * as P from '../src/probe.js';
import * as S from '../src/statistics.js'; // (a namespace: an export added here is undefined, not an import error, on older code)
import { sg } from '../src/constitutive.js';
import { thinCell, metal, held } from './electrode-fixtures.js';
import { saltCell } from './diffuse-fixtures.js';
import { bathCell } from './inner-fixtures.js';
import { SliceError } from '../src/compile.js';
import { pore } from './port-fixtures.js';
import { FARADAY as F, GAS_CONSTANT, AVOGADRO, EPS0 } from '../src/constants.js';

const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const fixture = (name) => readFileSync(new URL(`./fixtures/${name}`, import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);

// Each channel's rate at a state built by hand: φ̂ = 0, each species' level set from its ζ at every
// node (ζ = η − zφ̂ − μ°/RT), no solve: the laws alone (assemble.js evaluate).
function ratesAt(m, zeta, mu0 = m.spec.materials[0].mu0) {
  const L = m.layout, u = new Float64Array(L.n);
  for (const [k, s] of L.slotOf) {
    const hit = /^eta@\d+:(\d+)$/.exec(k);
    if (hit) u[s] = zeta[+hit[1]] + (mu0?.[+hit[1]] ?? 0) / m.RT;
  }
  const ws = workspace(m);
  evaluate(m, u, new Float64Array(L.n), m.driveSample({}), ws);
  return (id) => ws.rate[L.channels.find((ch) => ch.id === id).index];
}

test('bulk recombination under Fermi–Dirac reads concentrations: radiative, Auger and SRH at 5 and 20 N_c against mpmath (fixtures/kinetics_fd.py), at a = ±0.1 V/V_T; a shared lattice\'s mass action and a graded region\'s likewise', () => {
  const T = 300, RT = GAS_CONSTANT * T, Nc = 47.49, Nv = 51.48, Eg = 1.1242, k = 1e7, Cn = 1e-7, Cp = 3.6e-8, tauN = 1e-6, tauP = 3e-6;
  const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
  const vol = (m, g) => m.layout.stores.find((st) => st.id === `amount@${g}:0`).measure;
  const device = (rx, fd = true) => compile({
    T, species: [{ name: 'e-', z: -1, cRef: Nc }, { name: 'h+', z: 1, cRef: Nv }],
    materials: { Si: { epsr: 11.7, species: { 'e-': { D: 1e-2, mu0: 0 }, 'h+': { D: 1e-3, mu0: Eg * F } }, ...(fd && { statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'] }] }) } },
    regions: [{ material: 'Si', length: 1e-7, fixedCharge: F * 5 * Nc, grid: { hmin: 1e-8, hmax: 1e-8 } }],
    contacts: { left: hold, right: hold }, bulkReactions: [{ equation: 'e- + h+ = 0', ...rx }],
  });
  const laws = {
    radiative: { kf: { Si: k } }, auger: { auger: { Si: { Cn, Cp } } },
    srh: { srh: { Si: { tauN, tauP } } }, srhN1: { srh: { Si: { tauN, tauP, n1: 10 * Nc } } },
  };
  let rows = 0;
  for (const r of fixture('kinetics_fd.ndjson').filter((r) => !r.lattice)) {
    assert.ok(Math.abs(r.zn + r.zp + (Eg * F) / RT - (r.split * F) / RT) < 1e-9, 'the fixture\'s affinity');
    for (const [law, rx] of Object.entries(laws)) {
      const m = device(rx), rate = ratesAt(m, [r.zn, r.zp]), g = 4;
      const got = rate(`rx0@${g}`) / vol(m, g);
      assert.ok(Math.abs(got / r[law] - 1) < 1e-10, `${law} at ${r.ratio} N_c, ${r.split} V: ${got} against mpmath's ${r[law]} (${(got / r[law]).toPrecision(6)}×)`);
      rows++;
    }
  }
  assert.equal(rows, 16);
  // a shared lattice, A + B → C (refused before: a borrowed activity needs a store of one input)
  const lat = compile({
    T, species: ['A', 'B', 'C'].map((name) => ({ name, z: 0 })),
    materials: { w: { epsr: 0, species: { A: { D: 1e-9, mu0: 0, cRef: 1000 }, B: { D: 1e-9, mu0: 0, cRef: 500 }, C: { D: 1e-9, mu0: 0, cRef: 800 } },
      statistics: [{ type: 'lattice', species: ['A', 'B', 'C'], cMax: 3000 }] } },
    regions: [{ material: 'w', length: 1e-6, c0: { A: 100, B: 100, C: 100 }, grid: { hmin: 1e-7, hmax: 1e-7 } }],
    contacts: { left: {}, right: {} }, bulkReactions: [{ equation: 'A + B = C', kf: { w: k } }],
  });
  for (const r of fixture('kinetics_fd.ndjson').filter((r) => r.lattice)) {
    const got = ratesAt(lat, [r.zA, r.zB, r.zC])('rx0@3') / vol(lat, 3);
    assert.ok(Math.abs(got / r.rate - 1) < 1e-12, `lattice at ζ ${r.zA}, ${r.zB}, ${r.zC}: ${got} against ${r.rate}`);
  }
  none(P.derivatives(lat), 'the lattice\'s reaction: derivatives');
  none(P.secondLaw(lat), 'the lattice\'s reaction: second law');
  // a graded region's reaction reads the node's c_ref, as its store does: A → B at k c_A (1 − e^{−a}),
  // c_A = c_ref,A(x)·e^{ζ_A} with c_ref,A from 1000 to 4000 mol/m³ across the region
  const gr = compile({
    T, species: [{ name: 'A', z: 0, cRef: 1000 }, { name: 'B', z: 0, cRef: 1000 }],
    materials: { w: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 }, B: { D: 1e-9, mu0: 0 } } } },
    regions: [{ material: 'w', length: 1e-6, c0: { A: 100, B: 100 }, grade: { A: { cRef: { x: [0, 1e-6], values: [1000, 4000] } } }, grid: { hmin: 1e-7, hmax: 1e-7 } }],
    contacts: { left: {}, right: {} }, bulkReactions: [{ equation: 'A = B', kf: { w: k } }],
  });
  for (const g of [2, 7]) {
    const x = gr.spec.grid.x[g], cA = (1000 + 3000 * x / 1e-6) * Math.exp(-0.3), got = ratesAt(gr, [-0.3, -1.1])(`rx0@${g}`) / vol(gr, g);
    assert.ok(Math.abs(got / (k * cA * -Math.expm1(-0.8)) - 1) < 1e-12, `graded, node ${g}: ${got} against ${k * cA * -Math.expm1(-0.8)}`);
  }
  // the Boltzmann twin: the old laws, n = N_c e^ζ (a check that could disagree, and here doesn't)
  const r = fixture('kinetics_fd.ndjson')[0], m = device(laws.auger, false), got = ratesAt(m, [r.zn, r.zp])('rx0@4') / vol(m, 4);
  const n = Nc * Math.exp(r.zn), p = Nv * Math.exp(r.zp);
  assert.ok(Math.abs(got / ((Cn * n + Cp * p) * n * p * -Math.expm1(-(r.split * F) / RT)) - 1) < 1e-10, 'Boltzmann\'s Auger in N_c e^ζ');
});

test('Butler–Volmer at a resolved face and at a port reads concentrations: under a shared lattice of Fe³⁺ and Fe²⁺, its rate over the ideal twin\'s at one state is 1/(1 + w₃ + w₂), the exponents (1 − α) + α summing to 1', () => {
  const lattice = (d) => { d.materials.water.statistics = [{ type: 'lattice', species: ['Fe3+', 'Fe2+'], cMax: 100 }]; return d; };
  const zeta = [0.4, -0.7, -2.1, -1.6, 0]; // Fe³⁺, Fe²⁺, Na⁺, Cl⁻ (thinCell's order), e⁻
  const w = (1000 / 100) * Math.exp(zeta[0]) + (1000 / 100) * Math.exp(zeta[1]);
  const ideal = compile(thinCell(0)), lat = compile(lattice(thinCell(0)));
  const r0 = ratesAt(ideal, zeta, [0, 0, 0, 0, 0])('bv0@0'), r1 = ratesAt(lat, zeta, [0, 0, 0, 0, 0])('bv0@0');
  assert.ok(r0 !== 0 && Math.abs(r1 / r0 - 1 / (1 + w)) < 1e-13, `the face: ${r1 / r0} against ${1 / (1 + w)}`);
  // a port (its Fe³⁺/Fe²⁺ through the pore's window), the same ratio at a window node
  const cell = { from: 1.3e-6, to: 8.7e-6, grid: { hmin: 5e-8, hmax: 5e-8 }, extra: [['Fe3+', 3, 10], ['Fe2+', 2, 4]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] };
  const pz = [-2.1, -1.6, 0.4, -0.7, 0]; // Na⁺, Cl⁻, Fe³⁺, Fe²⁺ (the pore's order), e⁻
  const p0 = compile(pore(cell)), p1 = compile(lattice(pore(cell))), id = p0.layout.channels.find((c) => c.id.startsWith('pbv0@electrode:')).id;
  const q0 = ratesAt(p0, pz)(id), q1 = ratesAt(p1, pz)(id);
  assert.ok(q0 !== 0 && Math.abs(q1 / q0 - 1 / (1 + w)) < 1e-13, `the port: ${q1 / q0} against ${1 / (1 + w)}`);
  none(P.derivatives(lat), 'the face under a lattice: derivatives');
  none(P.secondLaw(lat), 'the face under a lattice: second law');
});

test('sgStat in the far tail: every model\'s flux and slopes finite where c underflows (ζ < −745), and equal to ideal SG\'s there; the excess ζ − ln(c/c_ref) from the model in the log domain, against the direct route where that is exact, and its slope against a difference', () => {
  // (2.0/review-stats finding 7: ex = ζ − ln(c/c_ref) was +∞ − ∞ once c underflowed, NaN flux)
  const models = {
    'fermi-dirac ½': [1, 1, 46.5], 'fermi-dirac 0': [2, 1, 46.5], lattice: [3, 1, 5000, 1000], 'redlich-kister': [4, 1, 3e4, 3e4, 2, -1.5, 0.4],
    'debye-huckel': [5, 2, 1e10, 7e-10, 4e-10, 1000, 1000, 1, -1],
  };
  const slope = new Float64Array(16), s0 = new Float64Array(4);
  for (const [name, M] of Object.entries(models)) {
    const m = M[1], at = (zL, zR, e, d) => S.sgStat.value([1, 0, 1, ...M], Float64Array.from([...Array(m).fill(zL), ...Array(m).fill(zR), e, d]), slope);
    for (const z of [-746, -800, -1e4]) {
      const N = at(z, z - 1, 0.5, 1.5), ideal = sg.value([1000], [z, z - 1, 0.5, 1.5], s0);
      assert.ok(N === 0 && ideal === 0, `${name} at ζ ${z}: ${N} (ideal SG ${ideal})`);
      assert.ok([...slope.slice(0, 2 * m + 2)].every(Number.isFinite), `${name} at ζ ${z}: slopes ${[...slope.slice(0, 2 * m + 2)]}`);
    }
    // one end underflowed, the other not: the flux from the live end
    const N = at(-800, -5, 793, -2);
    assert.ok(Number.isFinite(N) && N !== 0 && [...slope.slice(0, 2 * m + 2)].every(Number.isFinite), `${name}, one end at −800: ${N}`);
    // the excess against ζ − ln(c/c_ref) where c is well within range (both routes' rounding, ~|ζ|·ε),
    // and its slope against a central difference (whose rounding, ~|ζ|·ε/h, is the 1e-9)
    const dex = new Float64Array(m), dd = new Float64Array(m), c = new Float64Array(m), K = new Float64Array(m * m);
    const cref = M[0] === 3 ? M[3] : M[0] === 5 ? M[5] : M[0] === 4 ? M[3] : M[2];
    for (const z of [-40, -31, -30, -29, -5, 0, 2.5]) {
      const zs = Float64Array.from(Array(m).fill(z)), ex = S.excessOf(M, 0, zs, dex);
      S.evaluate(M, zs, c, K);
      assert.ok(Math.abs(ex - (z - Math.log(c[0] / cref))) < 1e-13 * Math.max(1, Math.abs(z)), `${name} at ζ ${z}: ex ${ex} against ${z - Math.log(c[0] / cref)}`);
      for (let b = 0; b < m; b++) {
        const up = Float64Array.from(zs), dn = Float64Array.from(zs), h = 1e-5;
        up[b] += h; dn[b] -= h;
        const fd = (S.excessOf(M, 0, up, dd) - S.excessOf(M, 0, dn, dd)) / (2 * h);
        assert.ok(Math.abs(dex[b] - fd) < 1e-8 * Math.abs(fd) + 1e-9, `${name} at ζ ${z}: ∂ex/∂ζ_${b} ${dex[b]} against ${fd}`);
      }
    }
  }
});

test('solve() with a fast reaction at the ohmic contacts\' nodes, its participants all held (its column empty: it changes no stretch, and its charge to the terminal sums to zero): ideal and Fermi–Dirac slabs solve, where slowGroups read col[0] of nothing', () => {
  // (2.0/review-stats finding 2; reached under ideal statistics too: radiative k = 1e13 m³/(mol·s) at
  // N_D = N_c, the contacts' reaction class a thousand times faster than the slowest)
  const si = semiconductor('Si', { T: 300 }), Nc = si.materials.Si.species['e-'].cRef, C = 1e-12 * AVOGADRO * AVOGADRO;
  const hold = (o) => ({ V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: o } }, phi: 'bulk' });
  const slab = (ratio, rx, fd) => {
    const mats = structuredClone(si.materials);
    if (fd) mats.Si.statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];
    return compile({ T: 300, species: si.species, materials: mats, regions: [{ material: 'Si', length: 2e-7, fixedCharge: F * ratio * Nc }],
      contacts: { left: hold(0.3), right: hold(0) }, bulkReactions: [{ equation: 'e- + h+ = 0', ...rx }] });
  };
  for (const [label, m] of [
    ['ideal, radiative 1e13 at N_c', slab(1, { kf: { Si: 1e13 } }, false)],
    ['ideal, Auger ×1000 at 20 N_c', slab(20, { auger: { Si: { Cn: 2.8e-28 * C, Cp: 1e-28 * C } } }, false)],
    ['Fermi–Dirac, Auger ×1000 at 20 N_c', slab(20, { auger: { Si: { Cn: 2.8e-28 * C, Cp: 1e-28 * C } } }, true)],
  ]) {
    const s = solve(m, null);
    assert.ok(s.ok, `${label}: ${s.reason}`);
  }
});

test('an analytic diffuse layer beside ions under a statistics model is refused by name (it is Gouy–Chapman\'s, of ideal ions), at a conductor\'s face and a membrane\'s; beside a model of neutral species alone, or resolved in cells, it builds', () => {
  // (2.0/review-stats finding 3: a 1 M salt on a lattice of 3000 sites compiled, its bulk at 600
  // mol/m³ and its layer working from 1000, the plane's potential bit-identical to the ideal salt's)
  const refused = (d, what) => assert.throws(() => compile(d), (e) => e instanceof SliceError && /statistics on its ions \(Na\+, Cl-\).*Gouy–Chapman's, of ideal ions: under statistics its excesses have no closed form, so resolve the layer in cells/.test(e.message), what);
  const electrode = (stat, epsr = 0) => ({
    T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'X', z: 0, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr, species: { 'Na+': { D: 2e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 }, X: { D: 1e-9, mu0: 0 } }, ...(stat && { statistics: [stat] }) }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 1e-5, c0: { 'Na+': 1000, 'Cl-': 1000, X: 10 } }],
    interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, ...(epsr === 0 && { diffuse: { epsr: 78.3 } }) }],
    contacts: { left: held({ V: 0.1 }), right: { V: 0, terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: 0 }, 'Cl-': { type: 'equilibrium', offset: 0 }, X: { type: 'equilibrium', mu: 0 } } } },
    grid: { hmin: 2e-8, hmax: 5e-7, ratio: 1.1 },
  });
  const lattice = { type: 'lattice', species: ['Na+', 'Cl-'], cMax: 3000 }, dh = { type: 'debye-huckel', species: ['Na+', 'Cl-'], epsr: 78.3, a: 4e-10 };
  refused(electrode(lattice), 'a conductor face beside a lattice');
  refused(electrode(dh), 'a conductor face beside Debye–Hückel');
  for (const stat of [lattice, dh]) {
    const d = saltCell();
    d.materials.salt.statistics = [stat];
    refused(d, `a membrane face beside ${stat.type}`);
  }
  // the null cases: a model of the neutral species alone; the same models with the layer resolved (ε > 0)
  assert.ok(compile(electrode({ type: 'lattice', species: ['X'], cMax: 3000 })));
  assert.ok(compile(electrode(lattice, 78.3)) && compile(electrode(dh, 78.3)));
  assert.ok(compile(electrode(null)) && compile(saltCell()));
});

// A 1:1 salt under Debye–Hückel (ε_r 78.3, 25 °C), Cl⁻-reversible at both ends, Na⁺ blocked at the right:
// a held voltage piles the salt up there (2.0/review-stats finding 4's cell, x/dh_drivers.mjs)
function dhCell(a, c0, { L = 1e-5 } = {}) {
  const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, Q = (F * F) / (78.3 * EPS0 * RT), lB = Q / (4 * Math.PI * AVOGADRO);
  const lng = (c) => { const k = Math.sqrt(2 * Q * c); return (-lB * k) / (2 * (1 + k * a)); };
  return compile({
    T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { w: { epsr: 0, species: { 'Na+': { D: 1.334e-9, mu0: 0 }, 'Cl-': { D: 2.032e-9, mu0: 0 } }, statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], epsr: 78.3, a }] } },
    regions: [{ material: 'w', length: L, c0: { 'Na+': c0, 'Cl-': c0 }, grid: { hmin: L / 200, hmax: L / 50 } }],
    contacts: {
      left: { terminal: 'Cl-', phi: 'bulk', V: 0, species: { 'Na+': { type: 'equilibrium', offset: 2 * VT * (Math.log(c0 / 1000) + lng(c0)) }, 'Cl-': { type: 'equilibrium', offset: 0 } } },
      right: { terminal: 'Cl-', phi: 'bulk', V: 0, species: { 'Na+': 'blocked', 'Cl-': { type: 'equilibrium', offset: 0 } } },
    },
  });
}

test('Debye–Hückel\'s range and fold: a state past |ln γ| ≤ 1 or κa ≤ 1 comes back with a warning from solve, branch, advance and solution(), a state past the fold is refused by name (conditions.js, as statistics.js\'s contract says), and the drivers name the fold where they crossed it mid-run', () => {
  // (2.0/review-stats finding 4: a 3 M salt polarised to 184 M came back plainly ok; the limiting
  // law's fold, crossed mid-run, read as "a rate or an amount overflows")
  const Q = (F * F) / (78.3 * EPS0 * GAS_CONSTANT * 298.15), lB = Q / (4 * Math.PI * AVOGADRO);
  const m = dhCell(4e-10, 3000), s0 = solve(m, null), s1 = solve(m, s0.state, { V: { right: -0.2 } });
  assert.ok(s0.ok && s1.ok, `${s0.reason} ${s1.reason}`);
  const w = s1.warnings?.find((x) => x.code === 'statistics.debye-huckel');
  assert.ok(w, `the 3 M salt polarised to −0.2 V comes back without a warning: ${JSON.stringify(s1.warnings)}`);
  // (the right end's c from its store, and κa and |ln γ| from it by the closed form: a check apart from dhState)
  const st = m.layout.stores.find((x) => x.id === `amount@${w?.node}:0`), c = solution(m, s1.state).workspace.amount[st.index] / st.measure, k = Math.sqrt(2 * Q * c);
  assert.ok(w && Math.abs(w.ionic / c - 1) < 1e-12 && Math.abs(w.kappaA / (k * 4e-10) - 1) < 1e-12 && Math.abs(w.lnGamma / ((lB * k) / (2 * (1 + k * 4e-10))) - 1) < 1e-12 && c > 1.8e5,
    `solve's warning ${JSON.stringify(w)}, c ${c}`);
  assert.match(w.detail, /Debye–Hückel past its range at an ionic strength of 184\.\d M/);
  assert.ok(solution(m, s1.state).warnings.some((x) => x.code === 'statistics.debye-huckel'), 'solution()');
  assert.ok(branch(m, s0.state, { terminal: 'right', to: -0.2 }).warnings?.some((x) => x.code === 'statistics.debye-huckel' && x.ionic > 1.8e5), 'branch');
  assert.ok(advance(m, s0.state, { V: { right: -0.2 } }, { t1: 1 }).warnings?.some((x) => x.code === 'statistics.debye-huckel' && x.ionic > 1.8e5), 'advance');
  // the null: 100 mM at rest, both bounds well inside (κa 0.42, |ln γ| 0.25); and the bounds' own edges
  const r = solve(dhCell(4e-10, 100), null);
  assert.ok(r.ok && !r.warnings.some((x) => x.code.startsWith('statistics.')), JSON.stringify(r.warnings));
  for (const [c0, warns] of [[560, false], [600, true]]) { // (κa = 1 at 577 mol/m³ for a = 4 Å)
    const q = solve(dhCell(4e-10, c0), null);
    assert.equal(q.warnings.some((x) => x.code.startsWith('statistics.')), warns, `${c0} mol/m³: ${JSON.stringify(q.warnings)}`);
  }
  // the fold, a = 0, as a refusal at a state built past it (admissible) and named by each driver crossing it
  const f = dhCell(0, 1000), rest = solve(f, null), u = Float64Array.from(rest.state.u), g = 30, fold = Math.log(8 / (Q * lB * lB * 1000)) - 2;
  const phiHat = u[f.layout.slotOf.get(`phi@${g}`)];
  u[f.layout.slotOf.get(`eta@${g}:0`)] = fold + 0.05 + phiHat; // (η = ζ + zφ̂, μ° = 0: both ions 0.05 past the fold)
  u[f.layout.slotOf.get(`eta@${g}:1`)] = fold + 0.05 - phiHat;
  assert.match(K.admissible(f, u, rest.state.uLo, rest.state.driveSample) ?? '', /amount@30:0 .* is past Debye–Hückel's fold/);
  assert.equal(K.admissible(f, rest.state.u, rest.state.uLo, rest.state.driveSample), null, 'the rest state, inside the fold');
  // (a driver reaching within DH_MARGIN of the fold names it there, "at Debye–Hückel's fold": since κ
  // reaches that margin, advance stops at 9e-7 where it used to read 1e-2 as past it)
  const fold1 = /(past|at) Debye–Hückel's fold/;
  const sv = solve(f, rest.state, { V: { right: -0.2 } }), bv = branch(f, rest.state, { terminal: 'right', to: -0.2 }), av = advance(f, rest.state, { V: { right: -0.2 } }, { t1: 1 });
  assert.ok(!sv.ok && fold1.test(sv.reason), `solve: ${sv.reason}`);
  assert.ok(fold1.test(bv.events.at(-1).why), `branch: ${bv.events.at(-1).why}`);
  assert.ok(!av.ok && fold1.test(av.reason), `advance: ${av.reason}`);
});

// The one-loop (Debye–Hückel) self-energy of a point ion at x0 in a planar electrolyte whose screening
// varies along x, in units of z²ℓ_B and lengths of 1/κ_b: (−∇² + κ²(x))G = 4πℓ_Bδ(r − r0), transformed
// across the plane, w = ∫_0^∞ k dk [g_k(x0, x0) − 1/(2k)], g_k = 1/(p_L − p_R) the 1D Green's function
// of −g″ + (k² + κ²)g = δ from the log-derivatives p = u′/u of its solutions decaying either way (each
// Riccati equation integrated by RK4 in its stable direction), the tail past K the local law's. The
// profile mirrored about x = 0 (no wall: the inhomogeneity alone). Uniform: −κ/2, the local law
function selfEnergy(kappa2, x0, { X = 40, h = 4e-3, K = 60 } = {}) {
  const riccati = (k, from, to, p) => {
    const n = Math.max(1, Math.ceil(Math.abs(to - from) / h)), dx = (to - from) / n, f = (x, q) => k * k + kappa2(Math.abs(x)) - q * q;
    for (let s = 0, x = from; s < n; s++, x += dx) {
      const k1 = f(x, p), k2 = f(x + dx / 2, p + (dx / 2) * k1), k3 = f(x + dx / 2, p + (dx / 2) * k2), k4 = f(x + dx, p + dx * k3);
      p += (dx / 6) * (k1 + 2 * k2 + 2 * k3 + k4);
    }
    return p;
  };
  const far = Math.sqrt(kappa2(X)), gk = (k) => 1 / (riccati(k, -X, x0, Math.hypot(k, far)) - riccati(k, X, x0, -Math.hypot(k, far)));
  const gx = [-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640], gw = [0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891];
  const T = Math.log1p(K), P = 60, k0 = Math.sqrt(kappa2(Math.abs(x0)));
  let w = -0.5 * (Math.hypot(K, k0) - K);
  for (let j = 0; j < P; j++) for (let q = 0; q < 5; q++) { const t = ((j + 0.5 + gx[q] / 2) * T) / P, k = Math.expm1(t); w += (T / P / 2) * gw[q] * Math.exp(t) * (k * gk(k) - 0.5); }
  return { nonlocal: w, local: -k0 / 2 };
}

test('Debye–Hückel in a resolved double layer: no bound on its unipolarity (Neon §5.2); against the one-loop self-energy in the layer\'s own profile the local law is within 11% at the wall, and the existing bounds catch the crowded wall', () => {
  // (the review's cell: 100 mM NaCl (its activity; 133.7 mM under DH), ε 78.3, a = 4 Å, a capacitive wall
  // at 0.25 V. The wall is 93% Cl⁻ (Na⁺ 28.6, Cl⁻ 793 mM), κa 0.84, ln γ −0.41: no warning, rightly: DH
  // is the weak-coupling limit of a unipolar fluid too (the one-component plasma's excess
  // free energy tends to −Γ^{3/2}/√3 per ion, DH's −κ³/12π per volume with κ from the mobile ions alone: from memory, the algebra by hand), and
  // what the layer adds, the composition changing across the ion's cloud, moves a point ion's energy by
  // 10.5% (0.04 in ln γ) at the wall and 0.4% one node in (0.265 nm), against the one-loop self-energy on
  // the device's own ionic-strength profile (selfEnergy above, mirrored: the wall's own one-sided
  // screening, 2/3 of the bulk's at contact for any wall, and its images are outside every statistics
  // model here). MSA gives +5.9% at the wall's ionic strength (the coupling). At 0.4 V the wall's κa is
  // 1.23 and the range warning names it)
  assert.ok(Math.abs(selfEnergy(() => 1, 0.3).nonlocal + 0.5) < 1e-9 && Math.abs(selfEnergy(() => 4, 0).nonlocal + 1) < 1e-9, 'the reference, uniform: −κ/2');
  const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, eps = 78.3 * EPS0, a = 4e-10, cb = 100, kb = Math.sqrt((2 * F * F * cb) / (eps * RT)), lB = (F * F) / (4 * Math.PI * AVOGADRO * eps * RT);
  const dev = compileDevice({
    T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 78.3, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } }, statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], a }] } },
    regions: [{ name: 'water', material: 'water', length: 50e-9 }],
    contacts: { left: { V: 0, capacitance: { C: 0.2, zeroCharge: 0 } }, right: { V: 0, terminal: 'Na+', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: VT * Math.log(cb / 1000) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(cb / 1000) } } } },
    grid: { hmin: 0.05e-9, hmax: 1e-9 },
  });
  const r = dev.solve({ V: { left: 0.25 } });
  assert.ok(r.ok, r.reason);
  const x = r.x, I = x.map((_, g) => (r.c['Na+'][g] + r.c['Cl-'][g]) / 2), kl = kb * Math.sqrt(I[0] / cb);
  const uni = Math.abs(r.c['Na+'][0] - r.c['Cl-'][0]) / (r.c['Na+'][0] + r.c['Cl-'][0]), lng = (lB * kl) / (2 * (1 + kl * a));
  assert.ok(uni > 0.92 && kl * a > 0.8 && kl * a < 1 && lng > 0.4 && lng < 0.42 && !r.warnings.some((w) => w.code.startsWith('statistics.')), `the wall: unipolarity ${uni}, κa ${kl * a}, |ln γ| ${lng}, ${JSON.stringify(r.warnings)}`);
  // κ²/κ_b² along the device (x in 1/κ_b from the wall), linear between nodes, the bulk's past the end
  const k2 = (xx) => {
    const X = xx / kb;
    if (X >= x.at(-1)) return I.at(-1) / cb;
    let lo = 0, hi = x.length - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (x[m] > X) hi = m; else lo = m; }
    const t = (X - x[lo]) / (x[hi] - x[lo]);
    return ((1 - t) * I[lo] + t * I[hi]) / cb;
  };
  const at = (g) => { const s = selfEnergy(k2, x[g] * kb); return s.nonlocal / s.local - 1; };
  const g1 = x.findIndex((v) => v > 0.25e-9), wall = at(0), inner = at(g1);
  assert.ok(Math.abs(wall) < 0.11 && Math.abs(wall) > 0.09 && Math.abs(inner) < 0.01, `the local law against the one-loop self-energy: ${wall} at the wall, ${inner} at ${x[g1]} m`);
  const r4 = dev.solve({ V: { left: 0.4 } }), w4 = r4.warnings.find((w) => w.code === 'statistics.debye-huckel');
  assert.ok(r4.ok && w4 && w4.kappaA > 1.2 && w4.node === 0, `0.4 V: ${JSON.stringify(r4.warnings)}`);
});

test('ideal electrons or holes past a quarter of their band\'s density of states come back with a warning (Boltzmann\'s c at a level 8.5% above Fermi–Dirac\'s there), the worst node of each region; below it, or under Fermi–Dirac, none', () => {
  // (2.0/review-stats finding 6; 1.x's stateWarnings at c > c_ref)
  const si = semiconductor('Si', { T: 300 }), Nc = si.materials.Si.species['e-'].cRef;
  const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
  const slab = (ratio, fd = false) => {
    const mats = structuredClone(si.materials);
    if (fd) mats.Si.statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];
    return compile({ T: 300, species: si.species, materials: mats, regions: [{ material: 'Si', length: 2e-7, fixedCharge: F * ratio * Nc }], contacts: { left: hold, right: hold } });
  };
  for (const [ratio, fd, want] of [[5, false, 5], [0.3, false, 0.3], [0.2, false, null], [5, true, null]]) {
    const m = slab(ratio, fd), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const w = s.warnings?.filter((x) => x.code === 'statistics.degenerate') ?? [];
    if (want === null) { assert.equal(w.length, 0, `${ratio} N_c${fd ? ' FD' : ''}: ${JSON.stringify(w)}`); continue; }
    assert.ok(w.length === 1 && w[0].species === 'e-' && Math.abs(w[0].ratio / want - 1) < 1e-6, `${ratio} N_c: ${JSON.stringify(w)}`);
    assert.deepEqual(solution(m, s.state).warnings.map((x) => x.message), s.warnings.filter((x) => x.code.startsWith('statistics.')).map((x) => x.message), 'solution() says the same');
  }
  assert.match(solve(slab(5), null).warnings.find((x) => x.code === 'statistics.degenerate').detail, /e- reaches 5\.00 of its cRef .* past 0\.25, .* Boltzmann's concentration is 2\.19 times Fermi–Dirac's/);
});

test('a conductor face\'s zero charge against a reference couple reads the couple\'s activities under the solution\'s model: Fe³⁺/Fe²⁺ under Debye–Hückel moves it by −V_T·(ln γ₂ − ln γ₃) = −5V_T·f(κ), κ from the named solution\'s whole ionic strength; at must name the model\'s every ion', () => {
  // (2.0/review-stats finding 10: definition.js zeroChargeOf read the couple's concentrations as ideal)
  const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, a = 3e-10, Q = (F * F) / (78.4 * EPS0 * RT), lB = Q / (4 * Math.PI * AVOGADRO);
  const at = { 'Fe3+': 10, 'Fe2+': 10, 'Na+': 100, 'Cl-': 150 };
  const cell = (stat, named) => {
    const d = thinCell(0, { zc: { E: 0.1, vs: { equation: 'Fe3+ + e- = Fe2+', at: named } } });
    if (stat) d.materials.water.statistics = [{ type: 'debye-huckel', species: ['Fe3+', 'Fe2+', 'Na+', 'Cl-'], a }];
    return d;
  };
  const zc = (d) => -compile(d).spec.faces[0].gaps[1].dipole; // (the metal on the left: its Stern gap's dipole is −zeroCharge)
  const k = Math.sqrt(Q * (9 * 10 + 4 * 10 + 100 + 150)), f = (lB * k) / (2 * (1 + k * a));
  assert.ok(Math.abs(zc(cell(false, { 'Fe3+': 10, 'Fe2+': 10 })) - 0.1) < 1e-15, 'ideal: E itself, the couple at equal concentrations');
  const got = zc(cell(true, at));
  assert.ok(Math.abs(got - (0.1 - 5 * VT * f)) < 1e-14, `Debye–Hückel: ${got} against ${0.1 - 5 * VT * f} (f ${f})`);
  assert.throws(() => compile(cell(true, { 'Fe3+': 10, 'Fe2+': 10 })), /at\.Na\+: 'Fe3\+' has debye-huckel statistics in 'water', whose activity depends on the model's every species there/);
  // with an adsorbate on an inner plane its zero charge is a triple layer of ideal ions: refused by name
  // under a model on a resolved electrolyte (an analytic one is refused already, for its layer)
  const d = bathCell(0, { ads: { species: 'Cl-', mu0: -137228, sites: 1e-6, g: 2, k: 1e3 }, ions: [['Na+', 1, 10], ['Cl-', -1, 17], ['Fe3+', 3, 1], ['Fe2+', 2, 2]], analytic: false,
    extra: { zeroCharge: { E: 0.2, vs: { equation: 'Fe3+ + e- = Fe2+', at: { 'Na+': 10, 'Cl-': 17, 'Fe3+': 1, 'Fe2+': 2 } } } } });
  const water = Object.keys(d.materials).find((k) => !d.materials[k].conductor);
  assert.ok(compile(d), 'the ideal triple layer builds');
  d.materials[water].statistics = [{ type: 'debye-huckel', species: ['Na+', 'Cl-', 'Fe3+', 'Fe2+'], a }];
  assert.throws(() => compile(d), /an adsorbate's zero charge is solved in the named solution with ideal ions \(Gouy–Chapman's triple layer\), and '.*' has debye-huckel statistics: planned/);
});

test('an ideal solution past 10 mol/L of solutes is warned (statistics.concentrated), at its region\'s worst node with the sum and its species; just under, not; a semiconductor\'s carriers are not solutes', async () => {
  // (fable-landing F2: copper held at 0.6 V against Ag/AgCl in KCl came back at 82 mol/L of Cu²⁺ at its
  // surface, every check ok. Ideal statistics has no ceiling; a real solution saturates near there)
  const { aqueous, metal: metalOf, half, ohmic, bath, AgAgCl, semiconductor: semi } = await import('../src/kit.js');
  const ofCode = (r) => r.warnings.filter((w) => w.code === 'statistics.concentrated');
  // 1. the threshold, by a closed form: a uniform KCl solution between two like baths holds c0 at every node
  // (3 M, a salt bridge's fill, and 4.9 M; then 5.1 M, 10.2 mol/L of ions)
  for (const [c, n] of [[3000, 0], [4900, 0], [5100, 1]]) {
    const salt = { 'K+': c, 'Cl-': c };
    const r = compileDevice({
      T: 298.15, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })],
      regions: [{ name: 'cell', material: 'water', length: 1e-5, c0: salt }],
      contacts: { left: bath(salt, { reference: 'phi', V: 0 }), right: bath(salt, { reference: 'phi', V: 0 }) },
    }).solve();
    assert.ok(r.ok, r.reason);
    const w = ofCode(r);
    assert.equal(w.length, n, `KCl at ${c / 1000} mol/L each ion: ${JSON.stringify(w)}`);
    if (n) {
      assert.ok(Math.abs(w[0].total - 2 * c) <= 1e-9 * c, `the sum ${w[0].total} against ${2 * c}`);
      assert.ok(Math.abs(w[0].severity - (2 * c) / K.CONCENTRATED) <= 1e-9, `severity ${w[0].severity}`);
      assert.match(w[0].detail, /^region 'cell': its ideal solutes sum to 10\.2 mol\/L at x = .* \((K\+|Cl-) 5\.10, (K\+|Cl-) 5\.10\), past 10 mol\/L, where an ideal solution means nothing/);
    }
  }
  // 2. the review's case: dissolving copper in KCl, its surface CuCl₂ past saturation at 0.6 V
  const bulk = { 'K+': 500, 'Cl-': 502, 'Cu2+': 1 };
  const dev = compileDevice({
    T: 298.15, library: [aqueous(['K+', 'Cl-', 'Cu2+'], { epsr: 0 }), metalOf('Cu')],
    regions: [{ name: 'Cu', material: 'Cu', length: 1e-6 }, { name: 'layer', material: 'water', length: 20e-6, c0: bulk }],
    interfaces: { 'Cu|layer': { phi: 'uncharged', reactions: [{ ...half('Cu2+ + 2 e- = Cu(s)', { 'Cu(s)': 0 }), k0: 1e-5 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.2 }), right: bath(bulk, { reference: AgAgCl, V: 0 }) },
    grid: { hmin: 20e-9, hmax: 1e-6 },
  });
  let r = dev.solve();
  assert.ok(r.ok, r.reason);
  assert.equal(ofCode(r).length, 0, 'at 0.2 V, 10 mM of Cu²⁺ at the surface');
  for (const V of [0.4, 0.5, 0.6]) {
    r = dev.solve({ from: r, V: { left: V } });
    if (V === 0.4) assert.equal(ofCode(r).length, 0, 'at 0.4 V, 1.8 M of CuCl₂ at the surface (5.6 M of ions): under its solubility');
  }
  assert.ok(r.ok, r.reason);
  const [w] = ofCode(r), g = w.node;
  const sum = r.c['K+'][g] + r.c['Cl-'][g] + r.c['Cu2+'][g];
  assert.ok(Math.abs(w.total / sum - 1) < 1e-12, `the sum ${w.total} against the result's ${sum}`);
  assert.equal(g, r.region.indexOf(r.region.find((x) => x !== r.region[0])), 'at the dissolving surface');
  // (by hand: the surface all CuCl₂, its Cl⁻ twice its Cu²⁺, the K⁺ pushed out, so ~3·c_Cu)
  assert.ok(Math.abs(r.c['Cl-'][g] / (2 * r.c['Cu2+'][g]) - 1) < 0.01 && w.total > 5e4, `${JSON.stringify(w.species)}`);
  assert.match(w.where, /layer/);
  // 3. a semiconductor's electrons aren't solutes (their caution is statistics.degenerate's)
  const si = compileDevice({
    T: 300, library: [semi('Si')],
    regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 2e4 }], // (mol/m³: 1.2e22 cm⁻³, past any solution's ceiling)
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  }).solve();
  assert.ok(si.ok && si.c['e-'][5] > 1e4 && ofCode(si).length === 0, `${si.c?.['e-']?.[5]} mol/m³ of electrons: ${JSON.stringify(ofCode(si))}`);
});
