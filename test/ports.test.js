// Internal ports (Wave 2B, third step; definition.js portsOf, features.js port): a face's
// processes spread over a window of nodes. A porous electrode's pore against de Levie's
// transmission line and an independent linearised solve, the same electrode through 1.26's ports,
// a window's electrode on any grid (1.x's P5), the probes and every driver.
//
// The ranges, known before testing: the pore 10 µm, 0.1 M NaCl (with 10 mM or 1 M of Fe³⁺/Fe²⁺), D
// 1e-9 m²/s, a = 1e6 m²/m³ of electrode, C = 0.2 F/m², 25 °C; ω from 1 to 1e7 rad/s; cells of 10
// and 5 nm. The 1D homogenisation (porous-electrode theory) is the model here, so it is exact at
// every ω for these tests. For a real pore it holds while the line's penetration depth
// 1/|γ| = √(κ/(ωaC)) is well above the pore's radius (~2/a = 2 µm here: ω ≲ 1e5 rad/s) and ω is
// below a double layer's own charging, D/λ_D² ~ 1e9 s⁻¹.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { impedance } from '../src/impedance.js';
import { stability } from '../src/stability.js';
import { advance } from '../src/advance.js';
import { branch } from '../src/branch.js';
import { solution } from '../src/readout.js';
import * as P from '../src/probe.js';
import { checkConsistency } from './consistency.js';
import { pore, deLevie, cothC, RT } from './port-fixtures.js';
import { FARADAY as F } from '../src/constants.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
// (a probe's findings, the first few shown: a deep comparison of thousands overwhelms the reporter)
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const rel = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]) / Math.hypot(b[0], b[1]);
const lines = (name) => readFileSync(new URL(`./fixtures/${name}`, import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
// the port's impedance (Ω·m²), each other terminal held
function Zport(def, omegas) {
  const m = compile(def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const z = impedance(m, s.state, { terminals: ['electrode'], omegas });
  assert.ok(z.ok, JSON.stringify(z.points?.map((p) => p.reason)));
  return { m, s, Z: omegas.map((_, k) => { const y = [z.Y.re[k], z.Y.im[k]], d = y[0] ** 2 + y[1] ** 2; return [y[0] / d, -y[1] / d]; }) };
}
// de Levie's line with a charge-transfer resistance beside C: y = a(jωC + 1/R_ct) per volume,
// Z = √(R/y)·coth(L√(Ry)), R = 1/κ (complex arithmetic on [re, im])
function deLevieRct(omega, { kappa, a = 1e6, C = 0.2, Rct, L = 1e-5 }) {
  const mul = (p, q) => [p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0]];
  const div = (p, q) => { const d = q[0] ** 2 + q[1] ** 2; return [(p[0] * q[0] + p[1] * q[1]) / d, (p[1] * q[0] - p[0] * q[1]) / d]; };
  const sqrt = (p) => { const r = Math.sqrt(Math.hypot(...p)), t = Math.atan2(p[1], p[0]) / 2; return [r * Math.cos(t), r * Math.sin(t)]; };
  const g = sqrt([a / Rct / kappa, (omega * a * C) / kappa]);
  return mul(div([1, 0], [kappa * g[0], kappa * g[1]]), cothC([g[0] * L, g[1] * L]));
}

test('de Levie\'s line: a blocking porous electrode, the double layer per volume through an ε = 0 pore, against its closed form; de Levie\'s own as its limit', () => {
  // (the Donnan pore: ρ = −aσ diffuses too, so the line conducts κ + D·aC, and a Donnan step at the
  // mouth takes (1 + β) back out: Z = coth(γL)/(κγ), γ² = jωaC/(κ + D·aC), port-fixtures.js, exact at
  // zero charge with equal D; de Levie's, κ alone, is β = D·aC/κ = 2.7e-4 from it here)
  const omegas = [1e2, 1e3, 1e4, 1e5, 1e6];
  const ref = lines('transmission.ndjson')[0];
  // the closed form against the independent solve (fixtures/transmission.py), every ω
  ref.omegas.forEach((w, k) => assert.ok(rel(deLevie(w), ref.Z[k]) < 1e-12, `closed form vs transmission.py at ${w}`));
  const { Z } = Zport(pore(), omegas);
  omegas.forEach((w, k) => {
    // (the grid's error ~ (γh)², 3e-6 at 1e6 rad/s on 10 nm cells)
    assert.ok(rel(Z[k], deLevie(w)) < 4e-6 * Math.max(1, w / 1e6), `ω ${w}: ${Z[k]} vs ${deLevie(w)}`);
    const off = rel(deLevie(w, { exact: false }), deLevie(w));
    assert.ok(off > 1e-4 && off < 3e-4, `ω ${w}: de Levie's own ${off.toExponential(2)} off, its D·aC/κ`);
  });
  // at 1e7 rad/s the line penetrates 0.6 µm: its error halves the cells and falls by four
  const e1 = rel(Zport(pore(), [1e7]).Z[0], deLevie(1e7)), e2 = rel(Zport(pore({ grid: { hmin: 5e-9, hmax: 5e-9 } }), [1e7]).Z[0], deLevie(1e7));
  assert.ok(e1 / e2 > 3.6 && e1 / e2 < 4.4 && e2 < 1e-5, `second order: ${e1} then ${e2}`);
});

test('solution().ports: β = aC/(F²Σz²c/RT), the Donnan pore\'s distance from de Levie\'s line, D·aC/κ at equal D', () => {
  for (const [o, beta] of [[{}, (1e6 * 0.2 * RT) / (F * F * 200)], [{ c: 10, area: 1e7 }, (1e7 * 0.2 * RT) / (F * F * 20)]]) {
    const m = compile(pore({ V: 0, ...o })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const [p] = solution(m, s.state).ports;
    assert.equal(p.name, 'electrode');
    assert.ok(Math.abs(p.beta / beta - 1) < 1e-9, `β ${p.beta} vs ${beta}`);
    const kappa = (2 * F * F * 1e-9 * (o.c ?? 100)) / RT;
    assert.ok(Math.abs(p.beta / ((1e-9 * (o.area ?? 1e6) * 0.2) / kappa) - 1) < 1e-9, 'D·aC/κ');
  }
  // charged, the ions crowd in (c± = c·e^{∓ψ}, Σz²c = 2c·cosh ψ at rest): β falls
  const m = compile(pore({ V: 0.05 })), s = solve(m, null), sol = solution(m, s.state);
  assert.ok(s.ok && sol.ports[0].beta < (1e6 * 0.2 * RT) / (F * F * 200), `${sol.ports[0].beta}`);
  // a port without a capacitance has none (an electrode of reactions alone is read out all the same:
  // its current per node, where 1.x read its rates)
  const fe = compile(pore({ C: 0, extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] }));
  const [only, ...rest] = solution(fe, solve(fe, null).state).ports;
  assert.ok(only.name === 'electrode' && !('beta' in only) && rest.length === 0, JSON.stringify(only));
});

test('the same pore reacting (Fe³⁺/Fe²⁺ through the port), against an independent linearised solve; de Levie\'s with R_ct beside C where the couple\'s own diffusion is negligible', () => {
  const om = [1, 1e2, 1e3, 1e4, 1e5, 1e6];
  for (const r of lines('transmission.ndjson').slice(1)) {
    const def = pore({ extra: [['Fe3+', 3, r.cFe], ['Fe2+', 2, r.cFe]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] });
    const { Z } = Zport(def, om);
    const kappa = ((F * F) / RT) * r.ions.reduce((q, i) => q + i.z * i.z * i.D * i.c, 0);
    const Rct = RT / (F * F * 1e-6 * (r.cFe / 1000));
    om.forEach((w, k) => {
      assert.ok(rel(Z[k], r.Z[k]) < 3e-6, `${r.cFe} mol/m³, ω ${w}: ${Z[k]} vs ${r.Z[k]}`);
      // de Levie's with R_ct: off by its D·aC/κ (1.4e-4 at 10 mM), and at 1 M by the couple's
      // diffusion below ~1/(L²/D) = 10 rad/s (6e-5 at 1 rad/s) and 3e-6 above
      const off = rel(deLevieRct(w, { kappa, Rct }), r.Z[k]);
      if (r.cFe === 10) assert.ok(off < 2e-4, `10 mM, ω ${w}: de Levie with R_ct ${off}`);
      else assert.ok(w === 1 ? off > 3e-5 && off < 1e-4 : off < 4e-6, `1 M, ω ${w}: de Levie with R_ct ${off}`);
    });
  }
});

test('the same electrode two ways: 2.0\'s port against 1.26\'s (fixtures/ports-126.mjs), the double layer alone and with a reaction, at 0 and 30 mV', () => {
  for (const c of lines('ports-126.ndjson')) {
    const { m, s, Z } = Zport(pore(c.cell), c.freqs.map((f) => 2 * Math.PI * f));
    // (1.26's node at each end of the electrode has half its box outside: the double layer's answer on these 50 nm cells is 9e-7 off its limit, and 2.0's is on it
    // to 1e-13, a node either side. With iron's ions too the pore holds enough that the grid is 1.26's)
    const tol = c.cell.extra ? 1e-9 : 2e-6;
    c.freqs.forEach((f, k) => assert.ok(rel(Z[k], c.Z[k]) < tol, `${c.label}, ${f} Hz: ${Z[k]} vs ${c.Z[k]}`));
    const I = solution(m, s.state).terminals.electrode.current;
    assert.ok(Math.abs(I - c.I) <= 1e-12 * Math.abs(c.I) + 1e-25, `${c.label}: I ${I} vs ${c.I}`);
  }
});

test('a window holds a·(to − from) of electrode on any grid (1.x\'s point window held a·C·h/2, the mesh\'s), its end box included; its DC capacitance the double layer in series with the ions\' own', () => {
  const C = 0.2, a = 1e6, c = 1000;
  // (at ε = 0 the double layer's countercharge is the ions' change, F²Σz²c/RT per volume in series)
  const Cion = (F * F * 2 * c) / RT;
  for (const grid of [{ hmin: 1e-7, hmax: 1e-7 }, { hmin: 3.7e-8, hmax: 3e-7, ratio: 1.2 }, { hmin: 2e-9, hmax: 4e-7, ratio: 1.3 }]) {
    for (const [from, to] of [[0, 1e-5], [1.234e-6, 7.77e-6], [3.3e-6, 1e-5], [0, 1.01e-7]]) {
      const m = compile(pore({ c, grid, from, to }));
      const area = m.layout.stores.filter((st) => st.id.startsWith('pcap@')).reduce((q, st) => q + st.measure, 0);
      assert.ok(Math.abs(area - a * (to - from)) <= 1e-13 * a * (to - from), `${JSON.stringify(grid)}, [${from}, ${to}]: ${area} m² of electrode`);
      const s = solve(m, null), w = 1e-2, z = impedance(m, s.state, { terminals: ['electrode'], omegas: [w] });
      assert.ok(s.ok && z.ok);
      // (a node only partly in the window has the ions of its whole box behind its share of the
      // electrode: off by up to aC/C_ion, 2.7e-5, of those nodes' share, 2h/(to − from))
      const Cdc = z.Y.im[0] / w, want = ((to - from) * a * C * Cion) / (a * C + Cion);
      const tol = 1e-7 + ((a * C) / Cion) * Math.min(1, (2 * grid.hmax) / (to - from));
      assert.ok(Math.abs(Cdc - want) <= tol * want, `${JSON.stringify(grid)}, [${from}, ${to}]: C ${Cdc} vs ${want}`);
    }
  }
  refuses(pore({ from: 5e-6, to: 5e-6 }), /the window \[[0-9.e-]+, [0-9.e-]+\] has no width: .* at a point that's a face's/);
  // its charge, held 1 mV past its zeroCharge: C_series·(V − zeroCharge) per (to − from), the
  // electrolyte's opposite beside it (its countercharge, the ions' change)
  for (const [V, zc] of [[0.251, 0.25], [-0.399, -0.4]]) {
    const m = compile(pore({ c, V, zeroCharge: zc, grid: { hmin: 1e-7, hmax: 1e-7 } })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const Q = solution(m, s.state).terminals.electrode.charge, want = (1e-5 * a * C * Cion * (V - zc)) / (a * C + Cion);
    assert.ok(Math.abs(Q - want) <= 1e-5 * Math.abs(want), `V ${V}, zeroCharge ${zc}: Q ${Q} vs ${want}`);
  }
});

test('the porous electrode through the probes and every driver; stable at rest; mirrored and reordered, the same impedance', () => {
  // (the couple's D apart from the salt's: equal ones put three diffusion modes at π²D/4L² together)
  const fe = (o = {}) => {
    const d = pore({ grid: { hmin: 2e-7, hmax: 2e-7 }, extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }], ...o });
    d.materials.water.species['Fe3+'].D = 6e-10; d.materials.water.species['Fe2+'].D = 7e-10;
    return d;
  };
  const def = fe({ V: 0.02 }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  // (species Na⁺, Cl⁻, Fe³⁺, Fe²⁺, e⁻: a shift respecting the couple, λ_Fe²⁺ = λ_Fe³⁺ + λ_e)
  none(P.chemicalGauge(def, [0.3, -0.2, 0.5, 0.1, -0.4]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
  const s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const rest = compile(fe()), sr = solve(rest, null);
  assert.equal(stability(rest, sr.state, { modes: 3 }).verdict, 'stable');
  // the blocking pore's slowest mode: the salt's sum diffusing out of it, π²D/4L² (a rate beside the
  // equilibria; its grid error (πh/2L)²/12, 2e-4 on 200 nm cells)
  const bp = compile(pore({ grid: { hmin: 2e-7, hmax: 2e-7 } })), sb = solve(bp, null), sm = stability(bp, sb.state, { modes: 2 });
  assert.equal(sm.verdict, 'stable');
  assert.ok(Math.abs(-sm.modes[0].lambda.re / ((Math.PI ** 2 * 1e-9) / (4 * 1e-10)) - 1) < 3e-4, `slowest ${sm.modes[0].lambda.re}`);
  const a = advance(m, s.state, { V: { electrode: 0.03 } }, { t1: 1e-3 });
  assert.ok(a.ok, a.reason);
  const b = branch(m, s.state, { terminal: 'electrode', to: 0.05 });
  assert.ok(b.ok, b.reason);
  const r = checkConsistency(m, s.state, { terminal: 'electrode' });
  assert.ok(r.ok && r.checks.filter((c) => c.pass === true).length >= 3, r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  // held at a current, and behind a resistance: the same steady state as at the voltage they settle at
  const I = solution(m, s.state).terminals.electrode.current;
  const held = fe(); delete held.ports[0].V; held.ports[0].I = I;
  const mh = compile(held), sh = solve(mh, null);
  assert.ok(sh.ok, sh.reason);
  assert.ok(Math.abs(solution(mh, sh.state).terminals.electrode.V - 0.02) < 1e-9, 'held at its current, back at 20 mV');
  const Rs = 2; // Ω·m²: the source at 0.02 + I·R
  const behind = fe({ V: 0.02 + I * Rs }); behind.ports[0].R = Rs;
  const mb = compile(behind), sbh = solve(mb, null);
  assert.ok(sbh.ok, sbh.reason);
  assert.ok(Math.abs(solution(mb, sbh.state).terminals.electrode.V - 0.02) < 1e-9, 'behind a resistance, at 20 mV');
  // mirrored (the bath at the left) and with the species listed backwards
  const om = [1, 1e3, 1e5];
  const base = Zport(fe(), om).Z;
  const mir = fe(); mir.contacts = { left: mir.contacts.right, right: {} };
  const rev = fe(); rev.species = [...rev.species].reverse();
  for (const [label, d] of [['mirrored', mir], ['reordered', rev]]) Zport(d, om).Z.forEach((z, k) => assert.ok(rel(z, base[k]) < 1e-10, `${label} at ${om[k]}: ${z} vs ${base[k]}`));
});

test('a blocking port at a held current: at I = 0 it solves (a cold start uncharged, V at its zeroCharge; a charged state keeps its charge, I·t), at I ≠ 0 no steady state, by name', () => {
  // (the ports review's finding 3: "operator: invalid or duplicate law row". The port's voltage is
  // global, a border row, and the law conserving its plates' charge takes that row, the current's,
  // which the held current makes an identity: the operator took a law's row in the interior only)
  for (const zeroCharge of [0, 0.25]) {
    const d = pore({ grid: { hmin: 2e-7, hmax: 2e-7 }, zeroCharge }); delete d.ports[0].V; d.ports[0].I = 0;
    const m = compile(d), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const t = solution(m, s.state).terminals.electrode;
    assert.ok(Math.abs(t.charge) < 1e-12 && Math.abs(t.V - zeroCharge) < 1e-9, `zeroCharge ${zeroCharge}: uncharged at V ${t.V}, charge ${t.charge}`);
    // charged by 1 mA/m² for 10 s, then held at I = 0 from there: the charge I·t stays
    // (fixed steps: adaptive BDF2 on this pore is the advance helper's, the review's finding 4)
    const a = advance(m, s.state, { I: { electrode: 1e-3 } }, { t1: 10, step: 0.5 });
    assert.ok(a.ok, a.reason);
    const warm = solve(m, a.state, { I: { electrode: 0 } });
    assert.ok(warm.ok, warm.reason);
    const w = solution(m, warm.state).terminals.electrode;
    assert.ok(Math.abs(w.charge / 1e-2 - 1) < 1e-9, `kept ${w.charge} C/m² of I·t = 1e-2`);
    const charging = solve(m, null, { I: { electrode: 1e-3 } });
    assert.ok(!charging.ok && /no steady state/.test(charging.reason), charging.reason);
  }
});

test('a source step behind R on the double-layer pore: the jump passes no impulse, the port\'s charge continuous, its first current at most ΔV/R', () => {
  // (the ports review's finding 5: "the jump changes terminal electrode's charge" on a pore at rest,
  // whose Q is rounding, 1e-67, against which the check measured a change of 1.7e-80: the check's
  // scale now has the terminal's capacitance in it. Fixed steps: adaptive BDF2 on this pore is the
  // advance helper's, finding 4)
  const R = 1, dV = 0.01, d = pore({ grid: { hmin: 2e-7, hmax: 2e-7 }, V: 0 }); d.ports[0].R = R;
  const m = compile(d), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const Q0 = solution(m, s.state).terminals.electrode.charge;
  const a = advance(m, s.state, { V: { electrode: dV } }, { t1: 4e-12, step: 1e-12 });
  assert.ok(a.ok, a.reason);
  const imp = a.state.impulses?.[0]?.terminals?.electrode?.charge ?? 0;
  assert.ok(Math.abs(imp) < 1e-15, `no impulse behind R: ${imp}`);
  const t = solution(m, a.state).terminals.electrode;
  assert.ok(t.current > 0 && t.current <= dV / R * (1 + 1e-9), `the first current ${t.current} ≤ ΔV/R ${dV / R}`);
  assert.ok(Math.abs(t.charge - Q0 - t.current * 4e-12) < 1e-3 * Math.abs(t.current * 4e-12) + 1e-20, 'the charge only what the current brought');
  const b = advance(m, a.state, { V: { electrode: dV } }, { t0: 4e-12, t1: 1e-3, step: 1e-5 });
  assert.ok(b.ok, b.reason);
});

test('the Fe pore from a null state: at a held current and behind R a refused cold run says to solve at the drive first, and that start advances', () => {
  // (the ports review's finding 6: its first instants are the cold guess relaxing, or the rest
  // state stepped to the current, far faster than the pore; a solve at the drive is the start.
  // Adaptive steps on this pore are the advance helper's, finding 4: here only the refusal's words)
  const fe = (o) => { const d = pore({ grid: { hmin: 2e-7, hmax: 2e-7 }, extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] }); delete d.ports[0].V; Object.assign(d.ports[0], o); return d; };
  for (const [o, step, start] of [[{ I: 1e-3 }, { I: { electrode: 2e-3 } }, 'the device at rest stepped to its held current'], [{ V: 0.02, R: 2 }, { V: { electrode: 0.03 } }, 'the cold guess']]) {
    const m = compile(fe(o));
    const cold = advance(m, null, {}, { t1: 1e-3 });
    if (!cold.ok) assert.match(cold.reason, new RegExp(`${start}.*: solve\\(model, null\\) at the drive and advance from its state\\)$`));
    const s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const warm = advance(m, s.state, step, { t1: 1e-3 });
    assert.ok(warm.ok, warm.reason);
  }
  // (a supplied state's refusal carries no such hint: it has a start)
  const m = compile(fe({ V: 0.02 })), s = solve(m, null);
  const tiny = advance(m, s.state, { V: { electrode: 0.03 } }, { t1: 1e-3, maxAttempts: 2 });
  assert.equal(tiny.ok, false);
  assert.doesNotMatch(tiny.reason, /solve\(model, null\)/);
});

test('ports: their spelling, and what is refused by name', () => {
  const p = (o) => { const d = pore(); d.ports[0] = { ...d.ports[0], ...o }; return d; };
  refuses(p({ region: 'nowhere' }), /ports\[0\]\.region: no region "nowhere"/);
  refuses(p({ name: 'right' }), /ports\[0\]\.name "right" is already a terminal's/);
  refuses(p({ from: 0, to: 2e-5 }), /the window \[0, 0\.00002\] must lie in 'pore'/);
  refuses(p({ area: 0 }), /ports\[0\]\.area \(m² of electrode per m³ of the window\) must be a positive number/);
  refuses(p({ capacitance: { C: 0.2 } }), /capacitance\.zeroCharge \(V − φ at zero charge, V\) must be a finite number/);
  refuses(p({ capacitance: undefined }), /ports\[0\]: it does nothing/);
  refuses(p({ species: { 'Na+': 'equilibrium' } }), /ports\[0\]\.species\.Na\+\.offset: give V_i − V \(V\); only the terminal species defaults/);
  const noTerminal = pore({ extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1 }] });
  delete noTerminal.ports[0].terminal;
  refuses(noTerminal, /species 'e-' is not present in any material, nor a port's terminal/);
  const fe = pore({ extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ = Fe2+', k0: 1 }] });
  refuses(fe, /charge doesn't balance/);
  const nothing = pore({ extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + Cl- = Fe2+', k0: 1 }] });
  refuses(nothing, /nothing crosses from the port's outside phase/);
  const eps = pore({ extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1 }] });
  eps.materials.water.epsr = 78;
  eps.contacts.left = { phi: 'neutral' };
  refuses(eps, /has ε > 0: an electrode spread through a window takes its double layers below the grid/);
});
