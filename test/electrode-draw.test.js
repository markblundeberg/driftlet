// The draw across an analytic diffuse layer (draw.js; 1.x's F7, Frumkin/Levich): a face reaction's
// participants cross the layer against its resistance K = ∫ (c/c(x) − 1) dx, in series with the
// reaction. Each closed form below names its boundary conditions and the range it was tested over.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { solution } from '../src/readout.js';
import { impedance } from '../src/impedance.js';
import { stability } from '../src/stability.js';
import { advance } from '../src/advance.js';
import { branch } from '../src/branch.js';
import * as P from '../src/probe.js';
import { checkConsistency } from './consistency.js';
import { layerResistance, layerDraw, diffuseUnits } from '../src/diffuse.js';
import { butlerVolmer } from '../src/constitutive.js';
import { butlerVolmerDrawn } from '../src/draw.js';
import { FARADAY as F } from '../src/constants.js';
import { RT, eps, conc, layerK, faceRate, DIP, dipCell } from './draw-fixtures.js';
import { feSpec } from './electrode-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const { A } = diffuseUnits(eps, RT, F);

test('the layer\'s resistance K: a z:z salt\'s closed form, a trace ion of another charge by quadrature, and a gathered ion\'s bound', () => {
  // A z:z salt at bulk c, the plane's drop s (thermal units), an ion of charge ±z: K = (2/κ)(e^{±z s/2} − 1)
  // (the Gouy–Chapman profile), tested for z = 1, 2, c = 10 and 1 mol/m³, s from −8 to 12
  const out = { dKdc: new Float64Array(2) };
  for (const [z, c] of [[1, 10], [2, 1]]) {
    const kappa = Math.sqrt((2 * F * F * z * z * c) / (eps * RT));
    for (const s of [-8, -1, 0.3, 4, 12]) for (const zi of [z, -z]) {
      layerResistance(Float64Array.of(c, c), Float64Array.of(z, -z), 2, s, A, zi, out);
      near(out.K, (2 / kappa) * Math.expm1((zi * s) / 2), 1e-13, `z ${z}, s ${s}, ion ${zi}`);
      // a gathered ion's K lies in (−2/κ, 0): of the layer's width
      if (zi * s < 0) assert.ok(out.K < 0 && out.K > -2 / kappa, `gathered: K ${out.K} against −2/κ ${-2 / kappa}`);
    }
  }
  // a trace ion of charge 3 or −2 in 10 mol/m³ NaCl, against the Poisson–Boltzmann first integral by
  // Simpson in ψ (draw-fixtures.js layerK, none of diffuse.js), drops of ±1 and ±4 thermal units
  for (const s of [-4, -1, 1, 4]) for (const zi of [3, -2]) {
    layerResistance(Float64Array.of(10, 10), Float64Array.of(1, -1), 2, s, A, zi, out);
    near(out.K, layerK([10, 10], [1, -1], zi, (s * RT) / F), 1e-9, `trace ${zi} at s ${s}`);
  }
});

test('the drawn law: the root of g(r), its sign the affinity\'s (dissipative), its slopes the finite differences\', Butler–Volmer\'s when nothing is drawn, and the one-to-one closed form', () => {
  // p: k0, α, m, exponents, ν, D, each participant's ion index, n, A, c_ref…, z… (draw.js)
  const ions = [-3, -4, 1, -1], cref = [1000, 1000, 1000, 1000];
  const law = (alpha, nu) => {
    const exps = nu.map((v) => (v < 0 ? -v * (1 - alpha) : v * alpha));
    return [1e-2, alpha, 2, ...exps, ...nu, 7e-10, 7e-10, 0, 1, 4, A, ...cref, ...ions];
  };
  const x0 = [Math.log(0.5e-3), Math.log(2e-3), 0, -3, Math.log(1e-3), Math.log(1e-3), Math.log(0.1), Math.log(0.1)];
  let rng = 7;
  const rand = () => { rng = (rng * 16807) % 2147483647; return rng / 2147483647; };
  for (let k = 0; k < 40; k++) {
    const alpha = rand(), nu = k % 2 ? [-1, 1] : [-1, 2], p = law(alpha, nu);
    const x = x0.map((v, j) => v + (j === 2 ? 8 * (rand() - 0.5) : j === 3 ? -6 * rand() : 2 * (rand() - 0.5)));
    const slope = new Float64Array(x.length), r = butlerVolmerDrawn.value(p, x, slope);
    // its sign the affinity's: r·a > 0 off a = 0
    assert.ok(r * x[2] > 0 || x[2] === 0, `sample ${k}: r ${r}, a ${x[2]}`);
    // central differences of each input
    for (let j = 0; j < x.length; j++) {
      const h = 1e-6, xp = [...x], xm = [...x];
      xp[j] += h; xm[j] -= h;
      const fd = (butlerVolmerDrawn.value(p, xp, new Float64Array(x.length)) - butlerVolmerDrawn.value(p, xm, new Float64Array(x.length))) / (2 * h);
      assert.ok(Math.abs(fd - slope[j]) <= 1e-6 * Math.abs(r) + 1e-6 * Math.abs(slope[j]) + 1e-30, `sample ${k}, input ${j}: ${slope[j]} vs ${fd}`);
    }
  }
  // at a = 0 exactly (equilibrium, r = 0, where impedance linearizes), drawn (s ≠ 0): the slopes still
  // the drawn law's, the finite differences', not the undrawn r̄'s (∂r/∂a = r₀/(1 + r₀Σν²κ) there; the
  // undrawn slope came back 56% high on a repelled ion, Neon's review of the equilibrium claim)
  for (const nu of [[-1, 1], [-1, 2]]) {
    const p = law(0.4, nu), x = [...x0];
    x[2] = 0;
    const slope = new Float64Array(x.length);
    assert.equal(butlerVolmerDrawn.value(p, x, slope), 0);
    for (let j = 0; j < x.length; j++) {
      const h = 1e-6, xp = [...x], xm = [...x];
      xp[j] += h; xm[j] -= h;
      const fd = (butlerVolmerDrawn.value(p, xp, new Float64Array(x.length)) - butlerVolmerDrawn.value(p, xm, new Float64Array(x.length))) / (2 * h);
      assert.ok(Math.abs(fd - slope[j]) <= 1e-6 * Math.abs(slope[j]) + 1e-12 * Math.abs(slope[2]) + 1e-30, `a = 0, ν ${nu}, input ${j}: ${slope[j]} vs ${fd}`);
    }
  }
  // at s = 0 nothing is drawn (K = 0): Butler–Volmer's own value, bit for bit
  const p = law(0.4, [-1, 1]), x = [...x0];
  x[3] = 0;
  const bv = butlerVolmer.value([1e-2, 0.4, 0.6, 0.4], x.slice(0, 3), new Float64Array(3));
  assert.equal(butlerVolmerDrawn.value(p, x, new Float64Array(x.length)), bv);
  // one reactant, one product: r = (r̄_f − r̄_b)/(1 + r̄_f κ_ox + r̄_b κ_red)
  const y = [...x0], out = { dKdc: new Float64Array(4) }, c = cref.map((cr, j) => cr * Math.exp(y[4 + j]));
  const kap = [0, 1].map((i) => { layerResistance(Float64Array.from(c), Float64Array.from(ions), 4, y[3], A, ions[i], out); return Math.max(out.K, 0) / (7e-10 * c[i]); });
  const pre = 1e-2 * Math.exp(0.6 * y[0] + 0.4 * y[1]), rf = pre * Math.exp(0.4 * y[2]), rb = pre * Math.exp(-0.6 * y[2]);
  near(butlerVolmerDrawn.value(p, y, new Float64Array(y.length)), (rf - rb) / (1 + rf * kap[0] + rb * kap[1]), 1e-13, 'one to one');
});

// Driven far past what its layer lets through, a reactant's plane runs out, (1 − |ν|κr)^|ν| = r/r̄_f: the rate is the layer's limit 1/(|ν|κ), which neither the
// affinity nor the plane's own concentration moves. At 2.7.0 its slopes there were the undrawn rate's rounding over the resistance, 0.18 of the rate a thermal unit for
// 6e-13, or NaN past 1e16 of the limit, and the rate itself a part in 10⁷ off.
test('a rate drawn far past its layer\'s limit: the limit, its slopes in the affinity the few parts in 10¹³ that are left', () => {
  for (const [nu, k0] of [[-2, 1e-11], [-1, 1e-11], [-1, 1e5], [-3, 1e-3]]) for (const a of [60, 90, 120, 300]) {
    const alpha = 0.6, q = -nu, s = 3, c = [5, 5], out = { dKdc: new Float64Array(2) }, D = 1e-10, p = [k0, alpha, 1, q * (1 - alpha), nu, D, 1, 2, A, 1000, 1000, 1, -1];
    layerResistance(Float64Array.from(c), Float64Array.of(1, -1), 2, -s, A, -1, out);
    const kappa = out.K / (D * c[1]), zeta = -4, x = [zeta, a, -s, ...c.map((v) => Math.log(v / 1000))], slope = new Float64Array(5), r = butlerVolmerDrawn.value(p, x, slope);
    // (d, what the draw leaves of the reactant: d^q = r/r̄_f − the backward rate's share, e^{−a}; by its own logarithm, from r at its limit)
    const limit = 1 / (q * kappa), rf = k0 * Math.exp(q * (1 - alpha) * zeta + alpha * a);
    if (!(rf > 1e6 * limit)) continue;
    let d = Math.exp(Math.log(limit / rf) / q);
    for (let k = 0; k < 50; k++) d = Math.exp(Math.log((limit * (1 - d)) / rf + Math.exp(-a)) / q);
    near(r, limit * (1 - d), 1e-14, `ν ${nu}, a ${a}: the rate`);
    // ∂r/∂a = (α·r̄_f·d^q + (1 − α)·r̄_b)/(1 + r̄_f·d^{q−1}·q²κ), ∂r/∂ζ = e·r over the same
    const over = 1 + rf * Math.exp((q - 1) * Math.log(d)) * q * q * kappa;
    near(slope[1], (alpha * rf * d ** q + (1 - alpha) * rf * Math.exp(-a)) / over, 1e-9, `ν ${nu}, a ${a}: ∂r/∂a`);
    near(slope[0], (q * (1 - alpha) * r) / over, 1e-9, `ν ${nu}, a ${a}: ∂r/∂ζ`);
    // (and moved by the layer's drop as the limit is: dr = −r·dK/K)
    near(slope[2], (-r * out.dKds) / out.K, 4 * d + 1e-9, `ν ${nu}, a ${a}: ∂r/∂s`);
  }
});

test('Frumkin\'s dip: ferricyanide at a negatively charged electrode in 0.1 M KCl, the analytic face its closed form, drawn; undrawn it overshoots; the resolved electrode converges to it', () => {
  // The closed form (draw-fixtures.js faceRate): Stern C in series with the multi-ion Gouy–Chapman
  // layer for φ2, Butler–Volmer at the plane's concentrations, and each participant drawn by its K (by
  // Simpson in ψ), r = (r̄_f − r̄_b)/(1 + r̄_f κ_ox + r̄_b κ_red); from the working face's edge node's bulk
  // and Fermi level. Tested from −0.1 to −1.3 V on the working electrode (φ2 to −0.128 V, K of
  // ferrocyanide to 1e-2 m), 1 mol/m³ each in 0.1 M KCl across 10 µm, the counter fast.
  const m = compile(dipCell(0));
  let state = null;
  const I = [], undrawn = [];
  for (let k = 1; k <= 13; k++) {
    const V = -0.1 * k, r = solve(m, state, { V: { left: V } });
    assert.ok(r.ok, `${V} V: ${r.reason}`);
    state = r.state;
    const sol = solution(m, state), E0 = m.spec.grid.regionStart[1];
    const c = DIP.names.map((n) => conc(m, sol, n, E0)), E = sol.mu['e-'][m.spec.grid.regionEnd[0]] / -F - sol.phi[E0];
    const fr = faceRate({ c, z: DIP.z, E, C: DIP.C, zc: DIP.zc, iox: 0, ired: 1, k0: DIP.k0, alpha: DIP.alpha, D: DIP.D });
    I.push(sol.terminals.left.current);
    near(I.at(-1), -F * fr.r, 1e-11, `${V} V: the closed form, drawn`);
    undrawn.push(fr.undrawn / fr.r);
  }
  // the dip: |I| falls from −0.1 to −0.3 V as the charging face repels ferricyanide, then rises
  assert.ok(Math.abs(I[2]) < Math.abs(I[1]) && Math.abs(I[1]) < Math.abs(I[0]) && Math.abs(I[3]) > Math.abs(I[2]), `the dip: ${I.slice(0, 4)}`);
  // and its maximum near −1.0 V is the layer's transport limit: undrawn, 25% high at −0.9 V, ×2.3 at −1.0
  near(undrawn[8], 1.2543, 1e-3, 'undrawn over drawn at −0.9 V'); near(undrawn[9], 2.333, 1e-3, 'at −1.0 V');
  assert.ok(Math.abs(I[9]) > Math.abs(I[8]) && Math.abs(I[9]) > Math.abs(I[10]), `a maximum at −1.0 V: ${I.slice(8, 11)}`);
  // the resolved electrode (ε = 78.3) on two grids, hmin and ratio − 1 halved: the gap falls ~4×
  const resolved = (grid) => { const mr = compile(dipCell(0, { analytic: false, grid })); let s = null; return [-0.3, -1.0, -1.3].map((V) => { const r = solve(mr, s, { V: { left: V } }); assert.ok(r.ok, r.reason); s = r.state; return solution(mr, s).terminals.left.current; }); };
  const g1 = resolved({ hmin: 1e-11, hmax: 1e-7, ratio: 1.025 }), g2 = resolved({ hmin: 5e-12, hmax: 5e-8, ratio: 1.0125 });
  [2, 9, 12].forEach((k, j) => {
    const a = I[k] / g1[j] - 1, b = I[k] / g2[j] - 1;
    assert.ok(Math.abs(b) < Math.abs(a) / 3 && Math.abs(b) < 1e-3, `${[-0.3, -1.0, -1.3][j]} V: resolved against analytic, ${a} then ${b}`);
  });
});

test('a gathered participant is read undrawn (its K < 0, a negative resistance): within its bound, N·|K|/(D·c), of the resolved electrode', () => {
  // ferrocyanide oxidized at a positively charged electrode, both anions gathered (K ≈ −1.5e-9 m),
  // +0.1 to +0.9 V: the analytic face against the resolved one (hmin 5e-12, ratio 1.0125), within
  // their bound N·|K|/(D·c) of the larger participant (9e-5 to 6e-3 here) and the grid
  const run = (o) => { const mm = compile(dipCell(0, o)); let s = null; return [0.1, 0.5, 0.9].map((V) => { const r = solve(mm, s, { V: { left: V } }); assert.ok(r.ok, r.reason); s = r.state; return solution(mm, s).terminals.left.current; }); };
  const a = run({}), r = run({ analytic: false, grid: { hmin: 5e-12, hmax: 5e-8, ratio: 1.0125 } });
  a.forEach((x, k) => near(x, r[k], [1e-4, 6e-3, 3e-4][k] + 1e-4, `${[0.1, 0.5, 0.9][k]} V`));
});

test('the drawn electrode through every driver, on Frumkin\'s cell and the Fe³⁺/Fe²⁺ cell near its fold: probes, impedance, stability, a jump, branch and the consistency harness; mirrored and permuted', () => {
  const fe = feSpec({ V: 0 });
  fe.materials.water = { ...fe.materials.water, epsr: 0 };
  fe.interfaces = fe.interfaces.map((x) => ({ ...x, diffuse: { epsr: 78.3 } }));
  fe.grid = { hmin: 1e-8, hmax: 1e-7, ratio: 1.1 };
  // (each reached from rest by a sweep: from a cold start at −0.5 V the dip cell is refused, Newton
  // stalling on its charged layer, round 2's item 6 family)
  for (const [name, def, side, V] of [['the dip cell', dipCell(0), 'left', -0.5], ['the Fe cell at −1.0 V', fe, 'right', -1.0]]) {
    const m = compile(def);
    let s = solve(m, null);
    for (let k = 1; k <= 10 && s.ok; k++) s = solve(m, s.state, { V: { [side]: (V * k) / 10 } });
    assert.ok(s.ok, `${name}: ${s.reason}`);
    for (const k of ['derivatives', 'electricalGauge']) assert.deepEqual(P[k](m), [], `${name}: ${k}`);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 2 }))) assert.deepEqual(v.violations, [], `${name}: ${kind}`);
    const z = impedance(m, s.state, { terminals: [side], omegas: [0, 1, 1e3, 1e5] });
    assert.ok(z.ok, `${name}: ${z.reason}`);
    const st = stability(m, s.state, { modes: 2 });
    assert.ok(st.ok && st.modes.every((q) => q.lambda.re < 0), `${name}: ${st.reason ?? JSON.stringify(st.modes)}`);
    const a = advance(m, s.state, { V: { [side]: V - 0.01 } }, { t1: 1e-3 });
    assert.ok(a.ok, `${name}: a jump: ${a.reason}`);
    const b = branch(m, s.state, { terminal: side, to: V - 0.05 });
    assert.ok(b.ok, `${name}: branch: ${b.reason}`);
    const r = checkConsistency(m, s.state, { terminal: side });
    assert.ok(r.ok && r.checks.every((c) => c.pass === true), `${name}: every check,\n${r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n')}`);
  }
  // mirrored (the working electrode on the right) and its species listed backwards: the same current
  const I = (o, side) => { const m = compile(dipCell(0, o)); let s = solve(m, null); for (let k = 1; k <= 8 && s.ok; k++) s = solve(m, s.state, { V: { [side]: -0.1 * k } }); assert.ok(s.ok, s.reason); return solution(m, s.state).terminals[side].current; };
  const base = I({}, 'left');
  near(I({ mirrored: true }, 'right'), base, 1e-9, 'mirrored');
  near(I({ permuted: true }, 'left'), base, 1e-12, 'permuted');
});

test('the draw\'s indicator: each participant\'s θ = N·K/(D·c) at the state, its feedback on the layer (J\'s closed form), small where θ is large', () => {
  // J = ∫ (c_i(x)/c_i)·K(x) dx, K(x) the layer's resistance beyond x: a z:z salt's closed form
  // (Gouy–Chapman), u = ±z·s/2 for an ion of charge ±z, J = (4/κ²)(1 − ln 2 − e^{−u} + ln(1 + e^{−u})),
  // tested for z = 1, 2 at 10 and 1 mol/m³, s from −8 to 12
  for (const [zz, c] of [[1, 10], [2, 1]]) for (const s of [-8, -1, 0.3, 4, 12]) for (const sign of [1, -1]) {
    const kap = Math.sqrt((2 * zz * zz * c * F * F) / (eps * RT)), u = (sign * zz * s) / 2;
    const r = layerDraw(Float64Array.from([c, c]), Float64Array.from([zz, -zz]), 2, s, A, sign * zz);
    near(r.J, (4 / (kap * kap)) * (1 - Math.log(2) - Math.exp(-u) + Math.log1p(Math.exp(-u))), 1e-12, `z ${zz}, c ${c}, s ${s}, ${sign > 0 ? '+' : '−'}: J`);
    near(r.K, (2 / kap) * Math.expm1(u), 1e-12, `z ${zz}, c ${c}, s ${s}: K`);
  }
  // Frumkin's dip at −1.0 and −1.3 V: θ of each participant against the closed form's r·K/(D·c), K by
  // Simpson (draw-fixtures.js), ferricyanide toward its transport limit (θ 0.57, then 0.996), and the
  // feedback below 1e-6 V_T (repelled: J/K ~ e^{−u}): the trace draw holds where θ is large
  const m = compile(dipCell(0));
  let state = null;
  for (let k = 1; k <= 13; k++) {
    const V = -0.1 * k, r = solve(m, state, { V: { left: V } });
    assert.ok(r.ok, r.reason);
    state = r.state;
    if (k < 10 || k === 12 || k === 11) continue;
    const sol = solution(m, state), E0 = m.spec.grid.regionStart[1];
    const c = DIP.names.map((n) => conc(m, sol, n, E0)), E = sol.mu['e-'][m.spec.grid.regionEnd[0]] / -F - sol.phi[E0];
    const fr = faceRate({ c, z: DIP.z, E, C: DIP.C, zc: DIP.zc, iox: 0, ired: 1, k0: DIP.k0, alpha: DIP.alpha, D: DIP.D });
    const draw = sol.electrodes[0].draw, ox = draw.find((d) => d.species === 'ferri'), red = draw.find((d) => d.species === 'ferro');
    near(ox.theta, (fr.r * fr.Kox) / (DIP.D[0] * c[0]), 1e-7, `${V} V: θ of ferricyanide`);
    near(red.theta, (-fr.r * fr.Kred) / (DIP.D[1] * c[1]), 1e-7, `${V} V: θ of ferrocyanide`);
    assert.ok(ox.drawn && red.drawn && ox.theta > (k === 10 ? 0.5 : 0.99) && Math.abs(ox.shift) < 1e-6 && Math.abs(red.shift) < 1e-6, `${V} V: ${JSON.stringify(draw)}`);
  }
});
