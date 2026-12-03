// Bulk recombination (Wave 2A, A2): SRH, Auger and radiative on 'e- + h+ = 0', 1.x's laws under
// ideal statistics, and explicit traps (immobile species, two capture reactions), aimed at a
// thyristor's S. Each closed form below is a uniform slab's or a long diode's.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { stability } from '../src2/stability.js';
import { solution } from '../src2/readout.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { srh, auger, massAction } from '../src2/constitutive.js';
import * as dual from '../src2/dual.js';
import * as P from '../src2/probe.js';
import * as fx from './slice-fixtures.js';
import { checkConsistency } from './consistency.js';
import * as X from './exact.js';
import { cm6, cm3, ni2, ni, slab, rx, trapped, carriers, longDiode, thyristor } from './recombination-fixtures.js';
import { FARADAY as F, GAS_CONSTANT, EPS0 } from '../src2/constants.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
// each law's value against its closed form, its slopes against central differences, its duals
// against both, and the backward-rate form below a = 0 against the forward one at its edge
test('SRH, Auger and mass action: closed forms, slopes, duals, and the two forms meeting at a = 0', () => {
  const vol = 3e-9, cn = fx.si.Nc, cp = fx.si.Nv, tp = 2e-6, tn = 1e-6, n1 = 3e-3, p1 = 7e-12 / n1;
  const laws = [
    ['srh', srh, [vol, cn, cp, tp, tn, tp * n1 + tn * p1], (n, p, a) => vol * n * p * -Math.expm1(-a) / (tp * (n + n1) + tn * (p + p1))],
    ['auger', auger, [vol, cn, cp, 2e-7, 5e-8], (n, p, a) => vol * (2e-7 * n + 5e-8 * p) * n * p * -Math.expm1(-a)],
    ['massAction', massAction, [vol * 4e3 * cn * cp, 1, 1], (n, p, a) => vol * 4e3 * n * p * -Math.expm1(-a)],
  ];
  const slope = new Float64Array(3), s2 = new Float64Array(3);
  const X = [0, 1, 2].map(() => new Float64Array(4)), out = new Float64Array(4), t = [0, 1, 2, 3].map(() => new Float64Array(4));
  for (const [name, law, p, closed] of laws) {
    assert.equal((law.affinity.input + 3) % 3, 2, `${name}: the affinity is the last input`);
    for (const [zn, zp, a] of [[-3, -20, 0.4], [-25, -2, -3], [-1, -1, 30], [-10, -12, -1e-9], [-30, -30, -699.99], [-30, -30, -700.01], [-400, -420, -800]]) {
      const x = [zn, zp, a], r = law.value(p, x, slope);
      assert.ok(Number.isFinite(r) && r * a > 0, `${name} at ${x}: r·a > 0`);
      if (a > -700) near(r, closed(cn * Math.exp(zn), cp * Math.exp(zp), a), 1e-13, `${name} at ${x}: the closed form`);
      for (let k = 0; k < 3; k++) {
        const h = 1e-6 * Math.max(1, Math.abs(x[k])), up = [...x], dn = [...x];
        up[k] += h; dn[k] -= h;
        const fd = (law.value(p, up, s2) - law.value(p, dn, s2)) / (2 * h);
        assert.ok(Math.abs(slope[k] - fd) <= 1e-6 * (Math.abs(fd) + Math.abs(r)), `${name} at ${x}: ∂/∂x${k} ${slope[k]} vs ${fd}`);
        X.forEach((reg, j) => dual.seed(reg, x[j], j));
      }
      law.dual(p, X, out, t);
      near(out[0], r, 1e-13, `${name} at ${x}: dual value`);
      for (let k = 0; k < 3; k++) near(out[1 + k], slope[k], 1e-12, `${name} at ${x}: dual slope ${k}`);
    }
    // the two forms meet at 0: the value through it, and each slope continuous
    const up = law.value(p, [-30, -31, 1e-13], s2), dn = law.value(p, [-30, -31, -1e-13], slope);
    near(up, -dn, 1e-12, `${name}: odd through a = 0`);
    for (let k = 0; k < 3; k++) near(k < 2 ? -slope[k] : slope[k], s2[k], 2e-13, `${name}: slope ${k} continuous at a = 0 (odd in a but ∂/∂a)`);
  }
});

// With the inputs a state has, n p e^{−a} = n_i² (ζ_n + ζ_p = a − E_g/RT), each law's value and
// three slopes against a 1600-bit reference (exact.js), a from ±1e-15 to ±740: e^{s} goes
// denormal for a < −665 in silicon and sooner for a wider gap, where a forward form underflows
// against e^{−a} (1.x's switch at −700 was 11% off at −699.9, and 0 from −690 for mass action).
// Depletion (n = p) and each majority, at three gaps, r·a > 0 throughout; the duals likewise.
test('the laws with a state\'s inputs, n p e^{−a} = n_i²: value and slopes against a 1600-bit reference from a = ±1e-15 to ±740', () => {
  const { fromDouble: Q, add, sub, mul, div, exp, toDouble } = X;
  const vol = 3e-9, cn = fx.si.Nc, cp = fx.si.Nv, tp = 2e-6, tn = 1e-6, Cn = 2e-7, Cp = 5e-8, k = 4e3;
  const RT = GAS_CONSTANT * 300, one = Q(1);
  const affinities = [1e-15, 1e-9, 1e-3, 0.3, 3, 30, 300, 600, 660, 680, 690, 695, 698, 699, 699.9, 700.01, 710, 740];
  const slope = new Float64Array(3), Xr = [0, 1, 2].map(() => new Float64Array(4)), out = new Float64Array(4), t = [0, 1, 2, 3].map(() => new Float64Array(4));
  let worst = 0, checked = 0;
  for (const EgV of [1.12, 1.42, 3.2]) {
    const Eg = (EgV * F) / RT, ni = Math.sqrt(cn * cp * Math.exp(-Eg)), n1 = ni, p1 = ni, K = tp * n1 + tn * p1;
    const laws = [
      // [name, law, p, reference (n, p, e^s, e^{s−a}) → [r, ∂/∂ζ_n, ∂/∂ζ_p, ∂/∂a] in rationals]
      ['srh', srh, [vol, cn, cp, tp, tn, K], (N, P, es, esa) => {
        const den = add(add(mul(Q(tp), N), mul(Q(tn), P)), Q(K)), c = mul(Q(vol * 1), mul(Q(cn), Q(cp)));
        const r = div(mul(c, sub(es, esa)), den);
        return [r, mul(r, sub(one, div(mul(Q(tp), N), den))), mul(r, sub(one, div(mul(Q(tn), P), den))), div(mul(c, esa), den)];
      }],
      ['auger', auger, [vol, cn, cp, Cn, Cp], (N, P, es, esa) => {
        const c = mul(Q(vol), mul(Q(cn), Q(cp))), fN = mul(Q(Cn), N), fP = mul(Q(Cp), P), f = add(fN, fP), e = mul(c, sub(es, esa));
        return [mul(f, e), mul(add(f, fN), e), mul(add(f, fP), e), mul(c, mul(f, esa))];
      }],
      ['massAction', massAction, [vol * k * cn * cp, 1, 1], (N, P, es, esa) => {
        const c = Q(vol * k * cn * cp), r = mul(c, sub(es, esa));
        return [r, r, r, mul(c, esa)];
      }],
    ];
    for (const sign of [-1, 1]) for (const mag of affinities) {
      const a = sign * mag, s = a - Eg;
      // depletion n = p; the n side (n = 1e17 cm⁻³, or n = p where that's the larger); the p side
      const zEq = (s + Math.log(cp / cn)) / 2, zMaj = Math.max(Math.log(fx.perCm3(1e17) / cn), zEq), zMajP = Math.max(Math.log(fx.perCm3(1e17) / cp), s - zEq);
      for (const [zn, zp] of [[zEq, s - zEq], [zMaj, s - zMaj], [s - zMajP, zMajP]]) {
        const x = [zn, zp, a], sq = add(Q(zn), Q(zp));
        const N = mul(Q(cn), exp(Q(zn))), P = mul(Q(cp), exp(Q(zp))), es = exp(sq), esa = exp(sub(sq, Q(a)));
        // the inputs' own rounding: e^{ζ} moves by |ζ| ulps of its argument, so allow 4 ulps per unit of |ζ_n| + |ζ_p| + |a|
        const tol = 2.3e-16 * (8 + 4 * (Math.abs(zn) + Math.abs(zp) + Math.abs(a)));
        for (const [name, law, p, ref] of laws) {
          const want = ref(N, P, es, esa);
          if (!want.every((w) => Number.isFinite(toDouble(w)))) continue; // past a double (a > 0 only)
          const r = law.value(p, x, slope);
          assert.ok(r * a > 0, `${name} at Eg ${EgV}, ${x}: r·a > 0 (${r})`);
          Xr.forEach((reg, j) => dual.seed(reg, x[j], j));
          law.dual(p, Xr, out, t);
          const got = [[r, ...slope], [...out]];
          for (const [g, what] of [[got[0], 'value'], [got[1], 'dual']]) for (let i = 0; i < 4; i++) {
            // (a dual's slope is a product rule's sum and may cancel against den's: held to the rate's scale)
            const scale = what === 'dual' && i > 0 && Math.abs(toDouble(want[i])) < Math.abs(r) ? Q(r) : want[i];
            const rel = Math.abs(toDouble(div(sub(Q(g[i]), want[i]), scale)));
            worst = Math.max(worst, rel / tol);
            checked++;
            assert.ok(rel <= (what === 'dual' ? 4 : 1) * tol, `${name} (${what}) at Eg ${EgV} eV, a ${a}, ζ ${zn}, ${zp}: ${['r', '∂/∂ζ_n', '∂/∂ζ_p', '∂/∂a'][i]} ${g[i]} is ${rel.toExponential(2)} off (allowed ${tol.toExponential(1)})`);
          }
        }
      }
    }
  }
  assert.ok(checked > 1500, `${checked} comparisons`);
});
test('bulk reactions: kf, srh or auger, one of them; SRH and Auger on a negative and a positive carrier making nothing', () => {
  const base = (r) => ({ ...fx.diode(), bulkReactions: [r] });
  refuses(base({ equation: 'e- + h+ = 0', kf: { Si: 1 }, srh: { Si: { tauN: 1, tauP: 1 } } }), /give kf \(mass action\), srh \(trap-assisted\) or auger, one of them/);
  refuses(base({ equation: 'e- + h+ = 0' }), /give kf \(mass action\), srh \(trap-assisted\) or auger, one of them/);
  refuses(base({ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6 } } }), /srh\.Si\.tauP must be a positive number/);
  refuses(base({ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6, n1: 0 } } }), /srh\.Si\.n1 must be a positive number/);
  refuses(base({ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6, Et: 0 } } }), /srh\.Si\.Et: not a field here/);
  refuses(base({ equation: 'e- + h+ = 0', auger: { Si: {} } }), /auger\.Si: give Cn or Cp/);
  refuses(base({ equation: 'e- + h+ = 0', auger: { Ge: { Cn: 1 } } }), /auger\.Ge: unknown material/);
  refuses(base({ equation: 'e- + h+ = 0', srh: {} }), /srh must map material names/);
  const three = { ...fx.diode(), species: [...carriers, { name: 'X-', z: -1 }], materials: { Si: { ...fx.silicon(), species: { ...fx.silicon().species, 'X-': { D: 0, mu0: 0, cRef: 1 } } } } };
  refuses({ ...three, bulkReactions: [{ nu: { 'e-': -1, 'h+': -1 }, srh: { Si: { tauN: 1, tauP: 1 } } }, { nu: { 'e-': -1, 'X-': 1 }, srh: { Si: { tauN: 1, tauP: 1 } } }] },
    /bulkReactions\[1\]: SRH kinetics needs a reaction consuming one negative and one positive species and making none/);
  refuses(base({ equation: '2 e- + 2 h+ = 0', auger: { Si: { Cn: 1 } } }), /Auger kinetics needs a reaction consuming one negative and one positive species/);
  refuses(base({ equation: 'e- + h+ = 0', fixed: { photon: 1 }, kf: { Si: 1 } }), /bulkReactions\[0\]\.fixed\.photon: not a participant of the reaction/);
  refuses(base({ equation: '0 = e- + h+', kf: { Si: 1 } }), /nothing is consumed \(generation from a reservoir needs a fixed participant/);
  // mass action of any order now: two reactants, radiative recombination among them
  assert.ok(compile(base(rx.radiative())).layout.channels.some((c) => c.law?.name === 'massAction'));
});

// A uniform n slab, a small excess of both carriers: its decay is SRH's linearised rate,
// (n0 + p0)/(τ_p (n0 + n1) + τ_n (p0 + p1)) (1/τ_p at n0 ≫ n1, p0), the leading mode of
// stability and the slope of advance's decay; the slab stays uniform (no field moves it)
test('a uniform slab decays at SRH\'s rate: stability\'s leading mode and advance, against the closed form', () => {
  const tauN = 1e-6, tauP = 2e-6, { n0, p0, def } = slab({ d: 0, reactions: [rx.srh({ tauN, tauP })] });
  const rate = (n0 + p0) / (tauP * (n0 + ni) + tauN * (p0 + ni));
  near(rate, 1 / tauP, 2e-6, 'the closed form is 1/τ_p in the n slab, to n1/n0');
  const m = compile(def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const st = stability(m, s.state, { modes: 2 });
  assert.ok(st.ok, st.reason);
  near(-st.modes[0].lambda.re, rate, 1e-12, 'leading mode vs the closed form');
  assert.equal(st.modes[0].lambda.im, 0);
  // advance from an excess 1e-3 of p0, fixed steps: BDF2 converges as h² on the closed form
  // (Richardson on 200 and 400 steps), BE as h
  const d = p0 * 1e-3, mx = compile(slab({ d, reactions: [rx.srh({ tauN, tauP })] }).def), L = 1e-6, t1 = 2e-6;
  const seen = (method, N) => {
    const a = advance(mx, null, {}, { t1, step: t1 / N, method });
    assert.ok(a.ok, a.reason);
    return -Math.log((solution(mx, a.state).amounts[1] - p0 * L) / (d * L)) / t1;
  };
  const [b200, b400] = [seen('bdf2', 200), seen('bdf2', 400)];
  near((4 * b400 - b200) / 3, rate, 2e-8, 'BDF2, extrapolated');
  near((b200 - rate) / (b400 - rate), 4, 0.02, 'BDF2 converges as h²');
  const [e200, e400] = [seen('be', 200), seen('be', 400)];
  near((e200 - rate) / (e400 - rate), 2, 0.02, 'BE converges as h');
  // by advance's own step control: its default norm measures each amount's error against the amount,
  // here the minority population, 1001 times the excess the closed form describes; errorScale
  // 'change' measures it against the amount's change, and meets rtol (with amountAtol below a box's
  // 3.5e-22 mol/m² of holes) down to its floor, 64·levelTol of the amount, which it reports
  const adaptive = (errorScale, rtol, errorControl) => {
    const a = advance(mx, null, {}, { t1, rtol, errorScale, amountAtol: 1e-40, ...(errorControl && { errorControl }) });
    assert.ok(a.ok, a.reason);
    return { rel: -Math.log((solution(mx, a.state).amounts[1] - p0 * L) / (d * L)) / t1 / rate - 1, floor: a.diagnostics.changeFloor ?? 0, steps: a.diagnostics.accepted };
  };
  assert.ok(Math.abs(adaptive('change', 1e-6).rel) <= 1e-6, 'adaptive, errorScale change, rtol 1e-6');
  assert.ok(Math.abs(adaptive('change', 1e-4).rel) <= 1e-4, 'adaptive, errorScale change, rtol 1e-4');
  // below the floor rtol buys nothing, and the result says so: rtol 1e-8 lands where 1e-6 did (6.0e-7)
  // with nearly every step decided by the floor
  const below = adaptive('change', 1e-8);
  assert.ok(Math.abs(below.rel) > 1e-7 && below.floor > 0.9 * below.steps, `the floor: ${below.rel}, ${below.floor} of ${below.steps} steps`);
  // 'amount': the background's scale. Per step (errorControl 'local', the control before 2.0's),
  // 4.6e-3 off at rtol 1e-6; at κ = √rtol from the start, 5.1e-5: 50 times rtol, the background
  // still setting the scale of what 'amount' promises. The default now keeps its try at κ = 1 where the
  // carried error reads the amounts within 2× (advance.js's head): the excess 4.4e-3 off, the amount
  // within its promise, rtol of itself
  assert.ok(Math.abs(adaptive('amount', 1e-6, 'local').rel) > 1e-3, 'per step, rtol 1e-6: the background\'s scale');
  const amount = adaptive('amount', 1e-6).rel, excess = Math.exp(-rate * t1) * d * L, total = p0 * L + excess;
  assert.ok(Math.abs(amount) > 1e-5, `at the end, rtol 1e-6: ${amount}, the background's scale`);
  assert.ok(Math.abs(amount * rate * t1 * excess) <= 3 * 1e-6 * total, `at the end, rtol 1e-6: the amount ${(Math.abs(amount * rate * t1 * excess) / (1e-6 * total)).toFixed(2)}× rtol of itself`);
});

// The same in a p slab, 1/τ_n to p1/p0: at 1e17 cm⁻³, where the fixture's n0 once cancelled
// (0.6% off, six times the excess advance follows), and at 1e18, where it was 0. The fixture's
// equilibrium first, then steady's against it, the leading mode, and advance's decay.
test('a p slab decays at SRH\'s rate too: the fixture\'s equilibrium, stability\'s leading mode and advance', () => {
  const tauN = 1e-6, tauP = 2e-6, L = 1e-6, t1 = 2e-6;
  for (const ND of [fx.perCm3(-1e17), fx.perCm3(-1e18)]) {
    const { n0, p0, def } = slab({ ND, reactions: [rx.srh({ tauN, tauP })] }), what = `ND ${ND}`;
    near(n0 * p0, ni2, 4e-16, `${what}: n0 p0 = n_i²`);
    near(n0 - p0, ND, 4e-16, `${what}: n0 − p0 = N_D`);
    const rate = (n0 + p0) / (tauP * (n0 + ni) + tauN * (p0 + ni));
    near(rate, 1 / tauN, 2e-6, `${what}: the closed form is 1/τ_n, to p1/p0`);
    const m = compile(def), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    near(solution(m, s.state).amounts[0], n0 * L, 1e-10, `${what}: steady's equilibrium is the fixture's`);
    const st = stability(m, s.state, { modes: 2 });
    assert.ok(st.ok, st.reason);
    near(-st.modes[0].lambda.re, rate, 1e-12, `${what}: leading mode vs the closed form`);
    // advance from an excess 1e-3 of n0, fixed steps, BDF2 extrapolated (Richardson on 200 and 400)
    const d = n0 * 1e-3, mx = compile(slab({ ND, d, reactions: [rx.srh({ tauN, tauP })] }).def);
    const seen = (N) => {
      const a = advance(mx, null, {}, { t1, step: t1 / N, method: 'bdf2' });
      assert.ok(a.ok, a.reason);
      return -Math.log((solution(mx, a.state).amounts[0] - n0 * L) / (d * L)) / t1;
    };
    const [b200, b400] = [seen(200), seen(400)];
    near((4 * b400 - b200) / 3, rate, 2e-8, `${what}: BDF2, extrapolated`);
    near((b200 - rate) / (b400 - rate), 4, 0.02, `${what}: BDF2 converges as h²`);
  }
});

// In a graded region the trap's default level is each node's n_i: a near-intrinsic n slab (3e9 cm⁻³)
// whose region grades e⁻'s μ° up by 4RT (n_i² e⁻⁴ of the material's, uniform), its leading mode
// against the closed form with the node's n_i (the material's read there was 65% off); and a given
// n₁ keeps p₁ = n_i²/n₁ at the node
test('in a graded region SRH\'s n₁ and p₁ are the node\'s: a graded slab decays at the closed form with the node\'s n_i', () => {
  const RT = GAS_CONSTANT * 300, tauN = 1e-6, tauP = 2e-6, L = 1e-6, ND = fx.perCm3(3e9), s = 4;
  const ni2n = ni2 * Math.exp(-s), nin = Math.sqrt(ni2n);
  const n0 = ND / 2 + Math.sqrt((ND * ND) / 4 + ni2n), p0 = ni2n / n0;
  for (const n1 of [undefined, 2 * nin]) {
    const { def } = slab({ ND, reactions: [rx.srh({ tauN, tauP, ...(n1 && { n1 }) })] });
    def.regions[0].c0 = { 'e-': n0, 'h+': p0 };
    def.regions[0].grade = { 'e-': { mu0: { x: [0, L], values: [s * RT, s * RT] } } };
    const m = compile(def), st0 = solve(m, null);
    assert.ok(st0.ok, st0.reason);
    const st = stability(m, st0.state, { modes: 2 }), N1 = n1 ?? nin, P1 = ni2n / N1;
    assert.ok(st.ok, st.reason);
    near(-st.modes[0].lambda.re, (n0 + p0) / (tauP * (n0 + N1) + tauN * (p0 + P1)), 1e-12, `n1 ${n1 ?? 'default'}: leading mode vs the closed form at the node's n_i`);
  }
});

test('at equilibrium every recombination\'s rate is 0 to rounding and nothing grows', () => {
  for (const [name, reactions] of [['srh', [rx.srh()]], ['auger', [rx.auger()]], ['radiative', [rx.radiative()]], ['all three', [rx.srh(), rx.auger(), rx.radiative()]]]) {
    for (const ND of [fx.perCm3(1e16), fx.perCm3(-1e15)]) {
      const m = compile(slab({ ND, reactions }).def), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const ws = evaluate(m, s.state.u, s.state.uLo, m.driveSample({}), workspace(m));
      for (const c of m.layout.channels.filter((ch) => ch.id.startsWith('rx'))) {
        // against its one-way rate (its law's ∂r/∂a at a = 0), to the state's own bound on its levels
        // (steady's errorBound, in RT: the affinity is a sum of two of them)
        const oneWay = ws.slopes[c.offset + 2];
        assert.ok(Math.abs(ws.rate[c.index]) <= (2 * s.state.errorBound + 1e-13) * oneWay, `${name}, ND ${ND}: ${c.id} ${ws.rate[c.index]} of ${oneWay}`);
      }
      // nothing grows: stable where the recombination is within nine decades of the dielectric
      // relaxation (1e10 /s); Auger or radiative alone in the p slab (0.1 and 10 /s) is too slow for
      // stability to resolve, and it says so (refused, or undecided), never a growing mode
      const st = stability(m, s.state, { modes: 1 }), slow = ND < 0 && reactions.length === 1 && name !== 'srh';
      if (slow) assert.notEqual(st.verdict, 'unstable', `${name}: ${st.verdict}`);
      else assert.equal(st.verdict, 'stable', `${name}, ND ${ND}: nothing grows (${st.reason ?? st.modes.map((q) => q.lambda.re)})`);
    }
  }
});

// radiative recombination is mass action: r = B·n p (1 − e^{−a}), its slab's rate B·(n0 + p0)
// and Auger's, (C_n n0 + C_p p0)(n0 + p0)
test('radiative recombination, mass action on e- + h+ = 0: the slab decays at B·(n0 + p0); Auger at (C_n n0 + C_p p0)(n0 + p0)', () => {
  const B = cm3(1e-11), { n0, p0, def } = slab({ reactions: [rx.radiative(B)] });
  const m = compile(def), st = stability(m, solve(m, null).state, { modes: 2 });
  assert.ok(st.ok, st.reason);
  near(-st.modes[0].lambda.re, B * (n0 + p0), 1e-12, 'radiative: leading mode');
  const Cn = cm6(2.8e-31), Cp = cm6(9.9e-32), a = slab({ reactions: [rx.auger(Cn, Cp)] }), ma = compile(a.def);
  const sa = stability(ma, solve(ma, null).state, { modes: 2 });
  assert.ok(sa.ok, sa.reason);
  near(-sa.modes[0].lambda.re, (Cn * a.n0 + Cp * a.p0) * (a.n0 + a.p0), 1e-12, 'Auger: leading mode');
});

// Auger at high injection, Δ ≫ N_D: dΔ/dt = −(C_n + C_p)Δ³ to leading order, so
// 1/Δ² − 1/Δ0² = 2(C_n + C_p)t. The slab's whole law (n = n0 + Δ, p = p0 + Δ) integrated as an ODE
// is the reference: advance must follow it; the cubic law is its high-injection limit.
test('Auger\'s decay at high injection follows its cubic law', () => {
  const Cn = cm6(2.8e-31), Cp = cm6(9.9e-32), ND = fx.perCm3(1e15), d0 = fx.perCm3(5e18);
  const { n0, p0, def } = slab({ ND, d: d0, reactions: [rx.auger(Cn, Cp)] }), L = 1e-6;
  const m = compile(def);
  // the ODE, RK4 in s = ln t from t = 1e-15 (Δ unchanged there to 1e-8)
  const f = (D) => -(Cn * (n0 + D) + Cp * (p0 + D)) * ((n0 + D) * (p0 + D) - ni2);
  const ode = (t1) => {
    let D = d0, t = 1e-15;
    const N = 20000, h = Math.log(t1 / t) / N;
    for (let k = 0; k < N; k++) {
      const g = (s, y) => Math.exp(s) * f(y), s = Math.log(t);
      const k1 = g(s, D), k2 = g(s + h / 2, D + (h / 2) * k1), k3 = g(s + h / 2, D + (h / 2) * k2), k4 = g(s + h, D + h * k3);
      D += (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4);
      t = Math.exp(s + h);
    }
    return D;
  };
  const cubic = (t) => 1 / Math.sqrt(1 / (d0 * d0) + 2 * (Cn + Cp) * t);
  // fixed steps (advance's own control took 7076 steps, 1627 rejected, over the first picosecond,
  // where the dielectric relaxation is ~1e-15 s: its business, not this law's); BDF2 converges on
  // the ODE as h²
  const at = (t1, N) => solution(m, advance(m, null, {}, { t1, step: t1 / N }).state).amounts[1] / L - p0;
  for (const t1 of [1e-8, 1e-7, 1e-6]) {
    const ref = ode(t1), [a1, a2] = [at(t1, 200), at(t1, 400)];
    near((4 * a2 - a1) / 3, ref, 3e-6, `t ${t1}: advance (extrapolated) vs the slab's ODE`);
    near((a1 - ref) / (a2 - ref), 4, 0.25, `t ${t1}: as h² (4, not BE's 2)`);
    // the cubic law, the ODE's limit at Δ ≫ N_D
    near(ref, cubic(t1), 2e-3, `t ${t1}: the ODE vs the cubic law`);
  }
  // its signature, Δ ∝ t^(−1/2) once 2(C_n + C_p)Δ0² t ≫ 1: the slope between 1 and 4 µs
  const [D1, D4] = [1e-6, 4e-6].map((t1) => at(t1, 400));
  const x = (t) => 2 * (Cn + Cp) * d0 * d0 * t;
  const slope = Math.log(D4 / D1) / Math.log(4);
  near(slope, -Math.log((1 + x(4e-6)) / (1 + x(1e-6))) / (2 * Math.log(4)), 2e-3, 'd ln Δ / d ln t, the cubic law\'s');
  assert.ok(Math.abs(slope + 0.5) < 0.02, `Δ ∝ t^(−1/2): slope ${slope}`);
});

test('explicit traps: immobile states and two capture reactions recombine at the srh law\'s rate', () => {
  const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16), tauN = 1e-8, tauP = 1e-8;
  const law = (Va) => ({ ...fx.diode({ NA, ND, Va }), bulkReactions: [rx.srh({ tauN, tauP })] });
  for (const [Nt, Va, tol] of [[fx.perCm3(1e12), 0.4, 1e-4], [fx.perCm3(1e12), 0.6, 1e-4], [fx.perCm3(1e10), 0.2, 1e-6]]) {
    const m = compile(trapped(fx.diode({ NA, ND, Va }), { Nt, tauN, tauP, doping: [-NA, ND] })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const ml = compile(law(Va)), sl = solve(ml, null);
    near(solution(m, s.state).terminals.left.current, solution(ml, sl.state).terminals.left.current, tol, `N_t ${Nt}, ${Va} V: traps vs the law`);
    assert.deepEqual(P.secondLaw(m), []);
  }
});

test('explicit traps from the cold start at N_t up to the doping: each node\'s traps shared where their captures balance, the state advance reaches', () => {
  // Before, steady refused from the cold start at N_t ≥ 1e11 cm⁻³ below 0.4–0.6 V, and at every
  // bias at 1e16 (21 of 25 cases at 1e12–1e16 × −0.5…0.6 V): at the junction's first n-side node,
  // whose φ̂ is the shared tie's, each trap state kept its n bulk's seed, the capture 18.5 RT from
  // zero affinity, and Newton's first correction moved the empty state's level by 5e6 RT. The start
  // now shares each node's traps where their two captures' net rate vanishes (start.js, a site's
  // two states). Truth by another route: advance from rest, and steady from where it stops.
  const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16), tauN = 1e-8, tauP = 1e-8, stepTol = 1e-8;
  const law = (Va) => ({ ...fx.diode({ NA, ND, Va }), bulkReactions: [rx.srh({ tauN, tauP })] });
  const distance = (m, a, b) => { let d = 0; for (let k = 0; k < m.layout.n; k++) if (m.layout.kind[k] === 'phi' || m.layout.kind[k] === 'level') d = Math.max(d, Math.abs((a.u[k] - b.u[k]) + (a.uLo[k] - b.uLo[k]))); return d; };
  const Nt = fx.perCm3(1e14), m = compile(trapped(fx.diode({ NA, ND, Va: 0.2 }), { Nt, tauN, tauP, doping: [-NA, ND] }));
  const c = solve(m, null);
  assert.ok(c.ok, c.reason);
  assert.equal(c.state.errorBound, 2 * stepTol);
  const a = advance(m, null, { V: { left: 0.2 } }, { t1: 1e-3 }), s = solve(m, a.state);
  assert.ok(s.ok, s.reason);
  assert.ok(distance(m, c.state, s.state) <= 2 * 2 * stepTol, `${distance(m, c.state, s.state)} RT from advance's`);
  near(solution(m, c.state).terminals.left.current, solution(compile(law(0.2)), solve(compile(law(0.2)), null).state).terminals.left.current, 3e-2, 'N_t 1e14 at 0.2 V');
  // N_t at the doping, at rest: every capture at zero affinity, every level of a carrier flat, no current
  const m16 = compile(trapped(fx.diode({ NA, ND, Va: 0 }), { Nt: fx.perCm3(1e16), tauN, tauP, doping: [-NA, ND] })), r = solve(m16, null);
  assert.ok(r.ok, r.reason);
  const sol = solution(m16, r.state), RT = GAS_CONSTANT * 300;
  for (let k = 0; k < m16.spec.grid.nNodes; k++) {
    assert.ok(Math.abs(sol.mu['X-'][k] - sol.mu.X0[k] - sol.mu['e-'][k]) <= 1e-7 * RT, `node ${k}: e- + X0 = X- at zero affinity`);
    assert.ok(Math.abs(sol.mu['e-'][k]) <= 1e-7 * RT && Math.abs(sol.mu['h+'][k]) <= 1e-7 * RT, `node ${k}: the carriers' levels flat`);
  }
  assert.ok(Math.abs(sol.terminals.left.current) < 1e-9, `${sol.terminals.left.current} A/m² at rest`);
});

test('the probes: duals, both gauges and the second law on SRH, Auger and radiative together; a backwards SRH is caught', () => {
  const def = { ...fx.diode({ Va: 0.3 }), bulkReactions: [rx.srh({ tauN: 1e-6, tauP: 3e-7, n1: fx.perCm3(1e12) }), rx.auger(), rx.radiative()] };
  const m = compile(def);
  assert.deepEqual(P.derivatives(m), []);
  assert.deepEqual(P.electricalGauge(m), []);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], kind);
  // (λ in the null space of e- + h+ = 0: both references moved oppositely; one alone is a new device)
  assert.deepEqual(P.chemicalGauge(def, [0.3, -0.3]), []);
  assert.ok(P.chemicalGauge(def, [0.3, 0]).length > 0, 'a reference moved off the reactions\' null space shows');
  const backwards = { ...srh, name: 'backwards', value(p, x, s) { return -srh.value(p, x, s); } };
  const swapped = compile(def, { records: (recs) => recs.map((r) => ({ ...r, channels: r.channels.map((c) => (c.law?.name === 'srh' ? { ...c, law: backwards } : c)) })) });
  assert.ok(P.secondLaw(swapped).length > 0, 'an SRH run backwards');
});

test('a slab with its carriers listed in the other order: the same rates', () => {
  for (const reactions of [[rx.srh()], [rx.auger(), rx.radiative()]]) {
    const [a, b] = [false, true].map((reversed) => { const m = compile(slab({ reactions, reversed }).def); return stability(m, solve(m, null).state, { modes: 2 }); });
    near(a.modes[0].lambda.re, b.modes[0].lambda.re, 1e-12, 'leading mode');
  }
});

// A jump's projection keeps each closed compartment's inventory, here the traps' at each node of a
// pn junction. At its face φ̂ is a shared tie: the n side's stores book their charge in the p side's
// Gauss row. (9002b80's projection read a store straddling two nodes from the slots, and kept such
// a compartment's level instead of its amount: as the junction's φ̂ settled at t0, the trap total at
// the n side's face node came out 479 times its seed.)
test('the projection at t0 keeps each closed compartment\'s amount, beside a shared tie of φ̂', () => {
  const Nt = fx.perCm3(1e14), NA = fx.perCm3(1e16), ND = fx.perCm3(1e16);
  const mt = compile(trapped(fx.diode({ NA, ND, Va: 0.2 }), { Nt, tauN: 1e-8, tauP: 1e-8, doping: [-NA, ND] }));
  const at = advance(mt, null, {}, { t1: 1e-15, step: 1e-15 });
  assert.ok(at.ok, at.reason);
  const ws = evaluate(mt, at.state.u, at.state.uLo, mt.driveSample({}), workspace(mt)), { grid } = mt.spec;
  for (let g = 1; g < grid.nNodes - 1; g++) {
    const total = ['X0', 'X-'].reduce((t, name) => t + ws.amount[mt.layout.stores.find((st) => st.id === `amount@${g}:${mt.spec.speciesIndex.get(name)}`).index], 0);
    near(total / grid.vol[g], Nt, 1e-9, `node ${g}: its trap total`);
  }
});

// A large reverse jump on the trapped junction: each node's traps keep their total, the contact
// nodes' too, where φ̂ starts moved with the held levels and the trap's own level with it (from φ̂
// moved alone, the contact node's trapped state sat e^{85} off and Newton stalled at its level).
// Every stored amount kept, the charge it moves is the geometric capacitor's, ε·ΔV/L.
test('a reverse jump on the trapped junction, 0.2 → −2 and −20 V: each node\'s trap total kept, the geometric impulse', () => {
  const Nt = fx.perCm3(1e10), NA = fx.perCm3(1e16), ND = fx.perCm3(1e16);
  const mt = compile(trapped(fx.diode({ NA, ND, Va: 0.2 }), { Nt, tauN: 1e-8, tauP: 1e-8, doping: [-NA, ND] })), s = solve(mt, null);
  assert.ok(s.ok, s.reason);
  const { grid } = mt.spec, id = (g, name) => mt.layout.stores.find((st) => st.id === `amount@${g}:${mt.spec.speciesIndex.get(name)}`).index;
  const totals = (state) => {
    const ws = evaluate(mt, state.u, state.uLo, state.driveSample, workspace(mt));
    return Array.from({ length: grid.nNodes }, (_, g) => ws.amount[id(g, 'X0')] + ws.amount[id(g, 'X-')]);
  };
  const was = totals(s.state);
  for (const V of [-2, -20]) {
    const a = advance(mt, { ...s.state, time: 0 }, { V: { left: V } }, { t1: 1e-30, step: 1e-30 });
    assert.ok(a.ok, `${V} V: ${a.reason}`);
    totals(a.state).forEach((t, g) => near(t, was[g], 1e-13, `${V} V, node ${g}: its trap total`));
    const geo = (fx.si.epsr * EPS0 * (V - 0.2)) / 4e-6;
    near(a.state.impulses[0].terminals.left.charge, geo, 1e-12, `${V} V: the geometric impulse`);
  }
});

// The trapped junction's contacts are pinned plates at zeroCharge 'neutral' (alignment.js): computed at
// compile, the trap's states at their captures' zero affinity beside the held carriers, their total N_t.
// Two routes to the same number:
// - the twin the fixture solved for it before, its ends 'uncharged' (zero field there, so the end box
//   all but neutral): the same to 1e-10 V where the end's own field is small (N_t 1e10 cm⁻³ at 0.2 V,
//   the jump's device); under more bias the twin's end box holds the field at its inner face and its
//   alignment drifts (6.0e-9 V at 0.4 V on N_t 1e12; 6.7e-6 V at 0.6 V), the computed one fixed;
// - at N_t = N_D on the n side, its neutral end in closed form: N_D + p = n + X⁻, X⁻ = N_t·n/(n + n_i)
//   (the filled state's μ° an electron's at n_i), p = n_i²/n, solved for n by bisection here; the end
//   node's n at rest, and the alignment from it, V − φ = −V_T·(ln(n/c_ref) + μ°/RT) at V = 0. (The twin
//   is 28 mV off there on the fixture's 2 µm side: n ≈ 8e-4 N_D, its Debye length a micron, and the
//   'uncharged' end box held 2e-3 N_D of charge; on a 32 µm side it agrees to 1e-12 V)
test('the trapped junction\'s plates at zeroCharge \'neutral\': the twin\'s alignment, and the neutral end in closed form at N_t = N_D', () => {
  const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16), VT = (GAS_CONSTANT * 300) / F;
  const twinOf = (def) => {
    const d = structuredClone(def);
    for (const side of ['left', 'right']) { d.contacts[side].phi = 'neutral'; delete d.contacts[side].zeroCharge; }
    const m = compile(d), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const sol = solution(m, s.state);
    return [sol.terminals.left.V - sol.phi[0], sol.terminals.right.V - sol.phi.at(-1)];
  };
  for (const [Nt, Va, tol] of [[fx.perCm3(1e10), 0.2, 1e-10], [fx.perCm3(1e12), 0.4, 1e-8]]) {
    const def = trapped(fx.diode({ NA, ND, Va }), { Nt, tauN: 1e-8, tauP: 1e-8, doping: [-NA, ND] }), m = compile(def);
    twinOf(def).forEach((z, k) => {
      const zc = m.spec.contacts[k ? 'right' : 'left'].phi.zeroCharge;
      assert.ok(Math.abs(zc - z) <= tol, `N_t ${Nt}, ${Va} V, ${k ? 'right' : 'left'}: ${zc} against the twin's ${z}`);
    });
  }
  const def = trapped(fx.diode({ NA, ND, Va: 0 }), { Nt: ND, tauN: 1e-8, tauP: 1e-8, doping: [-NA, ND] }), m = compile(def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  // n by bisection on ln n: N_D + n_i²/n − n − N_t·n/(n + n_i), falling in n
  let lo = Math.log(ni), hi = Math.log(ND);
  for (let k = 0; k < 200; k++) { const mid = 0.5 * (lo + hi), n = Math.exp(mid); if (ND + ni2 / n - n - (ND * n) / (n + ni) > 0) lo = mid; else hi = mid; }
  const n = Math.exp(0.5 * (lo + hi)), e = def.materials.Si.species['e-'];
  const sol = solution(m, s.state);
  near(sol.c['e-'].at(-1), n, 1e-11, 'the n end\'s n at rest, against the closed form');
  near(m.spec.contacts.right.phi.zeroCharge, -VT * (Math.log(n / e.cRef) + e.mu0 / (GAS_CONSTANT * 300)), 1e-12, 'its alignment, against the closed form');
});

// A slab under a plate at −5 V, its body grounded through its electrons: from the cold guess the
// projected start is a deep-depletion solve of its own with no continuation (24 iterations reach
// about −0.6 V; past −1 V it stalls, or its step matrix goes singular as the holes it keeps
// underflow), and refuses, saying where to start instead. steady's policy takes the drive cold,
// and advance continues from its state.
test('a cold advance under a plate at −5 V: refused with where to start instead, and from solve()\'s state it runs', () => {
  const { def } = slab({ ND: fx.perCm3(1e16), L: 3e-6, reactions: [rx.srh({ tauN: 1e-7, tauP: 1e-7 })] });
  // (its holes blocked there: 'neutral', the slab continuing past the contact; a 'bulk' end beside a
  // species it doesn't hold is refused beside ε > 0 since the equilibrium claim's piece)
  def.contacts.right = { ...fx.ohmic(0, ['e-']), phi: 'neutral' };
  const m = compile(def), drive = { V: { left: -5 } };
  const cold = advance(m, null, drive, { t1: 1e-12 });
  assert.ok(!cold.ok && /^the Gauss-consistent start: .*\(the cold start is projected in one solve at the drive: start from solve\(\)'s state there instead, or from rest with a ramp\)$/.test(cold.reason), cold.reason);
  const s = solve(m, null, drive);
  assert.ok(s.ok, s.reason);
  const a = advance(m, s.state, drive, { t1: 1e-9 });
  assert.ok(a.ok, a.reason);
});

// The long diode (recombination-fixtures' longDiode), its steady current split at the depletion
// approximation's edges: outside, Shockley's J0(e^{V_j/V_T} − 1) with coth for the contacts five
// diffusion lengths away, V_j the quasi-levels' split at the junction (the neutral regions' series
// resistance takes the rest of V: 12% of the current at 0.6 V); inside, Sah–Noyce–Shockley's
// F n_i e^{V_j/2V_T}·π V_T/(2τE), E where n = p (a textbook estimate, to its order: the field
// varies across the recombining layer); reverse, the generation current's slope in W, F n_i/(2τ).
// On three grids.
test('the long diode with SRH: Shockley\'s J0, Sah–Noyce–Shockley\'s depletion recombination, and reverse generation, on three grids', () => {
  const VT = (GAS_CONSTANT * 300) / F, eps = fx.si.epsr * EPS0;
  for (const scale of [2, 1, 0.5]) {
    const { def, NA, ND, Ln, Lp, Wp, Wn, tau } = longDiode({ scale });
    const m = compile(def), { grid } = m.spec, xs = grid.x, jn = grid.regionEnd[0];
    const Vbi = VT * Math.log((NA * ND) / ni2), Wdep = (V) => Math.sqrt((2 * eps * (Vbi - V - 2 * VT) * (1 / NA + 1 / ND)) / F);
    const coth = (x) => 1 / Math.tanh(x);
    const J0 = F * ni2 * ((fx.si.Dp / (Lp * ND)) * coth(Wn / Lp) + (fx.si.Dn / (Ln * NA)) * coth(Wp / Ln));
    const rxs = m.layout.channels.filter((c) => c.id.startsWith('rx'));
    let state = solve(m, null).state;
    const at = (V) => {
      const r = solve(m, state, { V: { left: V } });
      assert.ok(r.ok, `scale ${scale}, ${V} V: ${r.reason}`);
      const sol = solution(m, r.state), ws = evaluate(m, r.state.u, r.state.uLo, m.driveSample({ V: { left: V } }), workspace(m));
      const W = Wdep(V), xp = Wp - (W * ND) / (NA + ND), xn = Wp + (W * NA) / (NA + ND);
      let inside = 0;
      for (const c of rxs) { const x = xs[Number(c.id.split('@')[1])]; if (x > xp && x < xn) inside += F * ws.rate[c.index]; }
      return { J: sol.terminals.left.current, inside, sol, state: r.state };
    };
    const ratios = [];
    for (const V of [0.15, 0.3, 0.45, 0.55]) {
      const { J, inside, sol, state: s } = at(V);
      state = s;
      const Vj = (sol.mu['h+'][jn] - sol.mu['e-'][jn]) / F;
      near(J - inside, J0 * Math.expm1(Vj / VT), 8e-3, `scale ${scale}, ${V} V: outside the depletion region vs Shockley`);
      // E at the node where n = p (ζ_n = ζ_p + ln(N_v/N_c), μ° of the holes the gap)
      let g = -1, gap = Infinity;
      for (let k = 1; k < xs.length - 1; k++) {
        const d = sol.mu['e-'][k] / (GAS_CONSTANT * 300) + sol.phi[k] / VT - ((sol.mu['h+'][k] - fx.si.Eg) / (GAS_CONSTANT * 300) - sol.phi[k] / VT + Math.log(fx.si.Nv / fx.si.Nc));
        if (Number.isFinite(d) && Math.abs(d) < gap) { gap = Math.abs(d); g = k; }
      }
      const E = Math.abs((sol.phi[g + 1] - sol.phi[g - 1]) / (xs[g + 1] - xs[g - 1]));
      const sns = ((F * ni * Math.expm1(Vj / VT)) / Math.exp(Vj / (2 * VT))) * ((Math.PI * VT) / (2 * tau * E));
      ratios.push(inside / sns);
    }
    assert.ok(ratios.every((q) => q > 0.9 && q < 1.35), `scale ${scale}: SNS's estimate within its order (${ratios})`);
    // ideality 2 at low bias: the depletion region's share dominates, and its slope is near 1/(2V_T)
    const [a, b] = [0.1, 0.2].map((V) => at(V));
    const ideality = 0.1 / (VT * Math.log(b.J / a.J));
    assert.ok(ideality > 1.75 && ideality < 2, `scale ${scale}: ideality ${ideality} between 0.1 and 0.2 V`);
    // reverse: the generation current grows with W at F n_i/(2τ)
    const [r2, r8] = [-2, -8].map((V) => at(V));
    near((r8.J - r2.J) / (Wdep(-8) - Wdep(-2)), (-F * ni) / (2 * tau), 0.02, `scale ${scale}: dJ/dW, reverse`);
  }
});

// every driver against the others, on the new devices: held at a voltage, and at a current with its
// voltage-held twin (the device at the V it settles to)
test('every driver: the consistency harness on the SRH diode, the three-law diode and the thyristor\'s blocking leg', () => {
  const shown = (r) => r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n');
  for (const [name, reactions, Va] of [['SRH', [rx.srh({ tauN: 1e-7, tauP: 1e-7 })], 0.3], ['SRH, Auger, radiative', [rx.srh({ tauN: 1e-7, tauP: 3e-8, n1: fx.perCm3(1e12) }), rx.auger(), rx.radiative()], 0.5]]) {
    const vm = compile({ ...fx.diode({ Va }), bulkReactions: reactions }), vs = solve(vm, null).state;
    const rv = checkConsistency(vm, vs, { terminal: 'left' });
    assert.ok(rv.ok, `${name}, held at ${Va} V:\n${shown(rv)}`);
    const d = fx.diode({ Va }), I = solution(vm, vs).terminals.left.current;
    delete d.contacts.left.V;
    d.contacts.left.I = I;
    const im = compile({ ...d, bulkReactions: reactions }), ri = checkConsistency(im, solve(im, null).state, { terminal: 'left', twin: { model: vm, state: vs } });
    assert.ok(ri.ok, `${name}, held at ${I} A/m²:\n${shown(ri)}`);
    for (const r of [rv, ri]) assert.ok(r.checks.filter((c) => c.pass === true).length >= 3, shown(r));
  }
  const tm = compile(thyristor({ drive: { V: 2 } })), rt = checkConsistency(tm, solve(tm, null).state, { terminal: 'left' });
  assert.ok(rt.ok && rt.checks.every((c) => c.pass === true), `the thyristor at 2 V:\n${shown(rt)}`);
  assert.deepEqual(P.secondLaw(tm), []);
});
