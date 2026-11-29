import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { isomers, resistor, diode, salt, si, perCm3, chargedWell } from './slice-fixtures.js';
import { bistable, linearChemistry, mos, openBase } from './stability-fixtures.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { EPS0, FARADAY as F, GAS_CONSTANT as R } from '../src2/constants.js';

const { stability } = await import('../src2/stability.js').catch((error) => {
  if (error.code !== 'ERR_MODULE_NOT_FOUND' || !error.url?.endsWith('/src2/stability.js')) throw error;
  return {};
});

test('linear stability of closed isomers gives the analytic uniform reaction rate', () => {
  const def = isomers({ V: 0, kf: 7 });
  def.grid = { minCells: 16 };
  const model = compile(def);
  const steady = solve(model, null);
  assert.ok(steady.ok, steady.reason);
  const result = stability(model, steady.state, { modes: 1, shifts: [0] });
  assert.ok(result.ok, result.reason);
  const expected = -7 * (1 + Math.exp(-2000 / model.RT));
  const [leading] = result.modes;
  assert.ok(Math.abs(leading.lambda.re - expected) <= 1e-10 * Math.abs(expected), JSON.stringify(leading.lambda));
  assert.equal(leading.lambda.im, 0);
  assert.ok(leading.lambda.re + 10 * leading.error < 0);
});

function close(got, want, tolerance, what) {
  assert.ok(Math.abs(got - want) <= tolerance, `${what}: got ${got}, expected ${want} ± ${tolerance}`);
}

function analyze(def, { records, allowRefusal = false, ...options } = {}) {
  const model = compile(def, { records });
  const { ok, state, reason } = solve(model, null);
  assert.ok(ok, reason);
  const result = stability(model, state, options);
  if (!allowRefusal) assert.ok(result.ok, result.reason);
  return { model, state, result };
}

test('resistor charge diffusion adds the Dirichlet ladder to dielectric relaxation', (t) => {
  const ND = perCm3(1e16), L = 1e-4, N = 80, D = si.Dn;
  const dielectric = F * F * D * ND / (R * 300 * si.epsr * EPS0);
  const def = { ...resistor({ ND, L, V: 0 }), grid: { minCells: N } };
  const { result } = analyze(def, { modes: 2, shifts: [-dielectric] });
  assert.equal(result.verdict, 'stable');
  for (let j = 0; j < 2; j++) {
    const theta = Math.sin((j + 1) * Math.PI / (2 * N));
    const rate = -(dielectric + 4 * D * (N / L) * (N / L) * theta * theta);
    close(result.modes[j].lambda.re, rate, 1e-11 * dielectric, 'discrete charge diffusion');
    close(result.modes[j].lambda.re, -dielectric, 1e-5 * dielectric, 'long-device dielectric limit');
  }
  t.diagnostic(`Dielectric relaxation ${-dielectric} s⁻¹, first two finite modes ${result.modes.map(m => m.lambda.re)}`);
});

test('blocking salt has the neutral diffusion ladder and the thin-layer charging mode', (t) => {
  const D = 1e-9, c0 = 1, L = 1e-6, eps = 78.4 * EPS0, RT = R * 298.15;
  const ld = Math.sqrt(eps * RT / (2 * F * F * c0)), bulk = D / (ld * ld);
  const bta = -D / (ld * (L / 2));
  const wall = { V: 0, phi: 'pinned', zeroCharge: 0 };
  // Odd charge eigenfunction sinh(kx) in a symmetric cell: the fixed-potential and
  // zero-flux conditions give s = −D tanh(kd)/(λ_D² k d), k² = (s + D/λ_D²)/D.
  let exact = bta;
  for (let i = 0; i < 12; i++) {
    const kd = Math.sqrt((exact + bulk) / D) * L / 2;
    exact = -bulk * Math.tanh(kd) / kd;
  }
  const charging = [];
  for (const h of [2e-9, 1e-9]) {
    const definition = { ...salt({ V: 0, grid: { hmin: h, hmax: h } }), contacts: { left: wall, right: wall } };
    const { result } = analyze(definition, { modes: 6, shifts: [0], dimension: 36 });
    for (let n = 1; n <= 4; n++) {
      const k = n * Math.PI / L, lambda = -D * k * k;
      close(result.modes[n - 1].lambda.re, lambda, 5.5e-5 * Math.abs(lambda), 'diffusion');
    }
    const mode = result.modes[4];
    charging.push(mode.lambda.re);
    close(mode.lambda.re, bta, 0.012 * Math.abs(bta), 'BTA charging limit');
    // In the charging mode the two perturbations are opposite pointwise.
    let gross = 0, neutral = 0;
    const { 'Na+': a, 'Cl-': b } = mode.profile.c;
    for (let i = 0; i < a.re.length; i++) {
      gross = Math.max(gross, Math.abs(a.re[i]), Math.abs(b.re[i]));
      neutral = Math.max(neutral, Math.abs(a.re[i] + b.re[i]));
    }
    assert.ok(neutral < 1e-10 * gross, `neutral amplitude ${neutral} of ${gross}`);
  }
  const richardson = (4 * charging[1] - charging[0]) / 3;
  const refinement = (charging[0] - exact) / (charging[1] - exact);
  assert.ok(refinement > 3.8 && refinement < 4.2, `charging error ratio ${refinement}`);
  close(richardson, exact, 1.2e-5 * Math.abs(exact), 'charging pole of continuum PNP');
  t.diagnostic(`Charging: BTA ${bta}, exact continuum ${exact}, discrete ${charging}, extrapolated ${richardson} s⁻¹`);
});

test('equilibrium has no growing or complex rates, and the free-energy quotient is reciprocal', () => {
  const definitions = [resistor({ V: 0 }), diode(), salt({ V: 0.03 }), isomers({ V: 0 }), mos()];
  for (const def of definitions) {
    const { model, state, result } = analyze(def, { modes: 3 });
    const { workspace: ws } = solution(model, state), L = model.layout;
    const { modes } = result;
    for (const mode of modes) {
      const { profile, lambda, error } = mode;
      assert.ok(lambda.re + 10 * error < 0, JSON.stringify(lambda));
      assert.ok(Math.abs(lambda.im) <= 10 * error, JSON.stringify(lambda));
      let energy = 0, dissipation = 0;
      const real = (row) => profile.slots.re[row] + profile.lo.re[row];
      for (const st of L.stores) if (st.row >= 0 && st.row < L.n) {
        const name = model.spec.species[st.species].name;
        energy += st.measure * profile.c[name].re[st.box] * real(st.row);
      }
      for (const ch of L.channels) if (ch.carries === 'species' && ch.law) {
        let affinity = 0;
        for (const { row, nu } of ch.ends) if (row < L.n) affinity -= nu * real(row);
        dissipation += ch.affinity.sign * ws.slopes[ch.offset + ch.affinity.input] * affinity * affinity;
      }
      assert.ok(energy > 0 && dissipation > 0);
      close(-dissipation / energy, lambda.re, 5e-7 * Math.abs(lambda.re), 'free-energy quotient');
    }
    // For two modes, H A is symmetric: both mixed free-energy products must agree, and
    // their common value vanishes for distinct rates. Compute the two terms independently.
    const [a, b] = modes;
    let ab = 0, ba = 0, size = 0;
    for (const st of L.stores) if (st.row >= 0 && st.row < L.n) {
      const name = model.spec.species[st.species].name;
      const p = st.measure * a.profile.c[name].re[st.box] * b.profile.slots.re[st.row];
      const q = st.measure * b.profile.c[name].re[st.box] * a.profile.slots.re[st.row];
      ab += p; ba += q; size += Math.abs(p) + Math.abs(q);
    }
    close(ab, ba, 5e-7 * size, 'reciprocity of the amount-to-level response');
  }
});

test('all B-null invariants are absent from the finite profiles, including beside 10⁻¹¹ s⁻¹', () => {
  // Use the stable outer root. A conserved zero mode would sort ahead of
  // the physical reaction mode if the constraint were missing.
  const { def, records } = bistable(2e-11, 0.5, 0.5);
  const { model, result } = analyze(def, { records, modes: 1, shifts: [0] });
  const [mode] = result.modes;
  close(mode.lambda.re, -1e-11, 2e-19, 'nonconserved slow rate');
  // The record converts one A to one B at every box. Use the independently
  // specified total A+B, including both half cells.
  let sum = 0, gross = 0;
  const { A, B } = mode.profile.c;
  for (let i = 0; i < A.re.length; i++) {
    const vol = model.spec.grid.vol[i];
    sum += vol * (A.re[i] + B.re[i]);
    gross += vol * (Math.abs(A.re[i]) + Math.abs(B.re[i]));
  }
  assert.ok(gross > 0);
  close(sum, 0, 1e-13 * gross, 'total A plus B');
});

test('record-only bistability gives one growing mode at the middle root', () => {
  const { def, records } = bistable(20, 0.5);
  const { result } = analyze(def, { records, modes: 3, shifts: [0, 3] });
  assert.equal(result.verdict, 'unstable');
  assert.equal(result.modes.filter(m => m.lambda.re > 10 * m.error).length, 1);
  close(result.modes[0].lambda.re, 5, 1e-11, 'linearisation at the unstable root');
});

test('separate almost equal real modes and conjugate modes use their own residuals', () => {
  const diag = linearChemistry([[-1, 0], [0, -1.0000001]]);
  const clustered = analyze(diag.def, { records: diag.records, modes: 2, shifts: [0] }).result.modes;
  close(clustered[0].lambda.re, -1, 1e-12, 'first root');
  close(clustered[1].lambda.re, -1.0000001, 1e-12, 'second root');
  assert.ok(clustered.every(m => m.lambda.im === 0 && m.uncertainty.iteration < 1e-8));
  const oscillatory = linearChemistry([[2, -17], [17, 2]]);
  const { result } = analyze(oscillatory.def, { records: oscillatory.records, modes: 2, shifts: [{ re: 1, im: 17 }, { re: 1, im: -17 }] });
  assert.equal(result.verdict, 'unstable');
  for (const [k, expected] of [17, -17].entries()) {
    const m = result.modes[k];
    close(m.lambda.re, 2, 1e-11, 'Hopf growth');
    close(m.lambda.im, expected, 1e-11, 'Hopf frequency');
    assert.ok(m.residual.right < 1e-8 && m.residual.left < 1e-8);
  }
});

test('reflecting the stack or permuting species preserves the finite spectrum through ideal ties', () => {
  const NA = perCm3(2e17), ND = perCm3(1e16);
  const equivalent = [diode({ NA, ND }), diode({ NA, ND, mirrored: true }), diode({ NA, ND, mirrored: true })];
  equivalent[2].species.reverse();
  const reference = analyze(equivalent[0], { modes: 4, shifts: [0] }).result.modes;
  for (const def of equivalent.slice(1)) {
    const { model, result } = analyze(def, { modes: 4, shifts: [0] });
    // (a tie kept as a multiplier: its constraint on each mode's profile; a shared tie holds by
    // construction, R's unknown being L's)
    assert.ok(model.layout.ties.length + model.sharedTies.length >= 3);
    for (let j = 0; j < reference.length; j++) {
      const { lambda, error } = result.modes[j], expected = reference[j];
      close(lambda.re, expected.lambda.re, 10 * (error + expected.error), 'mirror or permutation');
      for (const { input, slot } of model.layout.ties) {
        const p = result.modes[j].profile;
        const tie = input.form.slots.reduce((sum, row, i) => sum + input.form.weights[i] * p.slots.re[row], 0);
        close(tie, 0, 1e-12, model.layout.keys[slot]);
      }
    }
  }
});

test('advance measures the leading closed-isomer decay through finite storage changes', (t) => {
  const { model, state, result } = analyze(isomers({ V: 0, kf: 10 }), { modes: 1, shifts: [0] });
  const mode = result.modes[0], base = solution(model, state);
  const perturbed = { ...state, u: state.u.slice(), uLo: state.uLo.slice() };
  const amplitude = 1e-4;
  for (const st of model.layout.stores) {
    if (st.row < 0 || st.row >= model.layout.n) continue;
    const name = model.spec.species[st.species].name;
    const dc = mode.profile.c[name].re[st.box];
    perturbed.uLo[st.row] += Math.log1p(amplitude * dc * st.measure / base.workspace.amount[st.index]);
  }
  const t1 = 0.05;
  const advanced = advance(model, perturbed, state.controls, { t1, step: t1 / 128, method: 'bdf2' });
  assert.ok(advanced.ok, advanced.reason);
  const molesA = (a) => model.layout.stores.reduce((v, st) => v + (st.species === 0 ? a.workspace.amount[st.index] : 0), 0);
  const initial = molesA(solution(model, perturbed)) - molesA(base);
  const final = molesA(solution(model, advanced.state)) - molesA(base);
  const measured = Math.log(final / initial) / t1;
  close(mode.lambda.re, measured, 5e-5 * Math.abs(measured), 'measured time-domain decay');
  t.diagnostic(`advance ${measured} s⁻¹, stability ${mode.lambda.re} s⁻¹`);
});

function impedanceZero(model, state, terminal, a, b, tolerance) {
  function Z(s) {
    const point = impedance(model, state, { rates: [s], terminals: [terminal] });
    assert.ok(point.ok, point.reason ?? point.points?.[0].reason);
    assert.ok(point.Z.im[0] === 0);
    return point.Z.re[0];
  }
  let fa = Z(a), fb = Z(b);
  assert.ok(fa > 0 && fb < 0, 'Z must change sign from positive to negative at the Y pole');
  // Stop while the samples are well conditioned. A secant through the
  // independently bracketed sign change then removes the bracket's width.
  while (b - a > tolerance) {
    const mid = a + (b - a) / 2, fm = Z(mid);
    if (fm > 0) { a = mid; fa = fm; }
    else { b = mid; fb = fm; }
  }
  return a - fa * (b - a) / (fb - fa);
}

test('continued terminal impedance locates the held-voltage pole of the blocking salt admittance', (t) => {
  const wall = { V: 0, phi: 'pinned', zeroCharge: 0 };
  const def = { ...salt({ V: 0, grid: { hmin: 3e-9, hmax: 3e-9 } }), contacts: { left: wall, right: wall } };
  const { model, state, result } = analyze(def, { modes: 5, shifts: [0] });
  const rate = impedanceZero(model, state, 'right', -215000, -200000, 0.1);
  close(result.modes[4].lambda.re, rate, 1e-7 * Math.abs(rate), 'impedance zero');
  const omega = 2e5;
  const ac = impedance(model, state, { omegas: [omega] });
  const laplace = impedance(model, state, { rates: [{ re: 0, im: omega }, { re: 0, im: -omega }] });
  assert.ok(ac.ok && laplace.ok);
  assert.equal(laplace.Y.re[0], ac.Y.re[0]);
  assert.equal(laplace.Y.im[0], ac.Y.im[0]);
  assert.equal(laplace.Y.re[1], ac.Y.re[0]);
  assert.equal(laplace.Y.im[1], -ac.Y.im[0]);
  t.diagnostic(`Z(s) zero ${rate} s⁻¹, mode ${result.modes[4].lambda.re} s⁻¹`);
});

test('the shared island border resolves the inversion layer, open base and charged well', (t) => {
  for (const [name, definition, terminal, a, b] of [
    ['MOS', mos(), 'right', -0.017, -0.016],
    ['npn', openBase(), 'left', -0.0385, -0.038],
  ]) {
    const { model, state, result } = analyze(definition, { modes: 1, shifts: [0] });
    const rate = impedanceZero(model, state, terminal, a, b, 2e-6);
    close(result.modes[0].lambda.re, rate, 1e-6 * Math.abs(rate), name);
    assert.ok(result.diagnostics.islands.length > 0);
    const without = stability(model, state, { modes: 1, shifts: [0], islands: false });
    assert.ok(!without.ok || Math.abs(without.modes[0].lambda.re / rate - 1) < 1e-6, without.reason);
    if (name === 'MOS') {
      // A shift 1.66e-10 s⁻¹ from the pole, 0.004 of the pole's own error bar (4.2e-8): singular to
      // working precision. With multipliers the first split leaves it unresolved and another
      // exchange budget factors it, recovering the same mode; with shared ties it is refused, by
      // that reason. Either way never another mode.
      const nearPole = stability(model, state, { modes: 1, shifts: [-0.016560931320732622] });
      assert.ok(Math.abs(-0.016560931320732622 - result.modes[0].lambda.re) < 0.01 * result.modes[0].error, 'the shift is the pole, to its error bar');
      if (model.ties === 'multipliers') assert.ok(nearPole.ok, nearPole.reason);
      if (nearPole.ok) close(nearPole.modes[0].lambda.re, rate, 1e-6 * Math.abs(rate), 'MOS after the exchange retry');
      else assert.match(nearPole.reason, /singular to working precision/);
    }
    t.diagnostic(`${name} zero ${rate} s⁻¹, mode ${result.modes[0].lambda.re} s⁻¹, without islands ${without.ok ? 'resolved' : 'refused'}`);
  }
  const { model, state, result } = analyze(chargedWell(28), { modes: 1, shifts: [0] });
  assert.ok(result.diagnostics.islands.length > 0);
  const off = stability(model, state, { modes: 1, shifts: [0], islands: false });
  // without the exact row sum the slow mode isn't resolved: refused (multipliers), or returned
  // with an error bar larger than its rate (shared ties: 1.2e-3 against −1.8e-4 s⁻¹)
  assert.ok(!off.ok || off.modes[0].error > Math.abs(off.modes[0].lambda.re), 'exact row sum is needed for this isolated slow mode at zero shift');
  assert.ok(result.modes[0].lambda.re < -10 * result.modes[0].error);
});

test('strong ideal face exchange keeps the finite reaction and diffusion modes', () => {
  const L = 1e-6, D = 1e-5, kf = 1, N = 16;
  const single = isomers({ L, kf, V: 0, muB: 0, cA: 1, cB: 1 });
  single.regions[0].grid = { minCells: N };
  for (const species of Object.values(single.materials.film.species)) species.D = D;
  const split = { ...single, regions: Array(2).fill({ ...single.regions[0], length: L / 2, grid: { minCells: N / 2 } }) };
  const { model, result } = analyze(split, { modes: 3, shifts: [0, 1e8] });
  assert.equal(model.layout.ties.length + model.sharedTies.length, 3, 'φ̂ and both species tied at the face (multipliers or shared)');
  const [reaction, diffusion, both] = result.modes;
  const s = Math.sin(Math.PI / (2 * N)), d = -4 * D * (N / L) * (N / L) * s * s;
  close(reaction.lambda.re, -2 * kf, 1e-12, 'reaction beside the face\'s ties');
  close(diffusion.lambda.re, d, 1e-6, 'first diffusion mode');
  close(both.lambda.re, d - 2 * kf, 1e-6, 'closely spaced diffusion plus reaction mode');
  // At this much tighter separation a factor can refuse the first two
  // diffusion roots. A faster verified mode must not silently replace them.
  const { result: unresolved } = analyze({ ...split, bulkReactions: [{ equation: 'A = B', kf: { film: 1e-4 } }] },
    { modes: 3, shifts: [0, 1e8], allowRefusal: true });
  if (unresolved.ok) {
    close(unresolved.modes[1].lambda.re, d, 1e-6, 'first diffusion rate in the tight pair');
    close(unresolved.modes[2].lambda.re, d - 2e-4, 1e-6, 'second diffusion rate in the tight pair');
  } else assert.match(unresolved.reason, /could not verify|cluster could not be split/);
});

test('a truncated window cannot rule out a far-away growing mode', () => {
  const { def, records } = linearChemistry([[-1, 0], [0, 1e13]], { diffusivity: 1e-13 });
  const { model, state, result } = analyze(def, { records, modes: 1, shifts: [0], dimension: 4 });
  assert.equal(result.verdict, 'undecided');
  assert.equal(result.window.complete, false);
  close(result.modes[0].lambda.re, -1, 1e-11, 'mode near the shift');
  const fast = stability(model, state, { modes: 1, shifts: [1e13 + 1e8] });
  assert.ok(fast.ok, fast.reason);
  assert.equal(fast.verdict, 'unstable');
  close(fast.modes[0].lambda.re, 1e13, 1e-2, 'mode in the fast window');
});

test('stability refuses an uncertified or stale state without changing a certified input', () => {
  const { model, state, result } = analyze(isomers({ V: 0 }), { modes: 1 });
  const saved = structuredClone(state);
  const warm = stability(model, state, { modes: 1 });
  assert.deepEqual(warm, result);
  assert.deepEqual(state, saved);
  assert.match(stability(model, { ...state, status: 'stepped' }).reason, /Newton certified/);
  const bad = { ...saved, u: saved.u.slice() };
  bad.u[0] += 0.02;
  assert.match(stability(model, bad).reason, /not steady/);
  assert.match(stability(model, state, { shifts: [{ re: 0 }] }).reason, /shifts/);
});

test('the left-vector angle enlarges the residual estimate for nonnormal kinetics', () => {
  const linear = (coupling) => {
    const { def, records } = linearChemistry([[-1, coupling], [0, -2]]);
    return analyze(def, { records, modes: 1, shifts: [0] }).result.modes[0];
  };
  const normal = linear(0), nonnormal = linear(1e4);
  close(nonnormal.lambda.re, -1, 1e-10, 'nonnormal eigenvalue');
  assert.ok(nonnormal.uncertainty.iteration > 100 * normal.uncertainty.iteration, `${nonnormal.uncertainty.iteration} vs ${normal.uncertainty.iteration}`);
});

test('continued displacement current has the complex rate of a dielectric', () => {
  const def = isomers({ V: 0 });
  const { model, state } = analyze(def, { modes: 1, shifts: [0] });
  const rate = { re: -17, im: 12 };
  const response = impedance(model, state, { rates: [rate] });
  assert.ok(response.ok, response.points?.[0].reason);
  const C = 10 * EPS0 / def.regions[0].length;
  close(response.Y.re[0], C * rate.re, 1e-14 * C, 'real displacement current');
  close(response.Y.im[0], C * rate.im, 1e-14 * C, 'imaginary displacement current');
  assert.deepEqual(response.points[0].s, rate);
});

test('MOS inversion resolves the leading pole on a refined silicon mesh', () => {
  const def = mos(1.5);
  def.regions[0].grid = { hmin: 1e-9, hmax: 1e-7 };
  const { result } = analyze(def);
  close(result.modes[0].lambda.re, -0.016202117007897716, 2e-11, 'independent box spectrum');
});

test('a bounded DC window cannot publish a list with missing faster growth', () => {
  const { def, records } = linearChemistry([[-1, 0], [0, 1e6]], { cells: 40 });
  const { model, state, result } = analyze(def, { records, modes: 4 });
  for (let j = 0; j < 4; j++) {
    const s = Math.sin(j * Math.PI / 80), truth = 1e6 - 6.4e6 * s * s;
    close(result.modes[j].lambda.re, truth, 1e-6, 'rightmost Neumann growth rate');
  }
  const narrow = stability(model, state, { modes: 4, shifts: [0] });
  assert.ok(!narrow.ok || narrow.window.rightmost === true);
  assert.ok(narrow.window.disks[0].convergedRadius >= 0);
});

test('the native balance certificate tolerates electrolyte roundoff and detects a driven resistor', () => {
  const atRest = analyze(salt({ V: 0 }), { modes: 1 }).result;
  assert.equal(atRest.diagnostics.detailedBalance, true);
  const driven = analyze(resistor({ V: 0.01 }), { modes: 1 }).result;
  assert.equal(driven.diagnostics.detailedBalance, false);
});

test('two-sided acceptance rejects false rates in the mirrored junction', () => {
  const def = { ...diode({ mirrored: true }), grid: { hmin: 2e-8, hmax: 2e-6 / 6, ratio: 1.5 } };
  const { result } = analyze(def);
  // Independent 60-digit box-model reference from the cold review.
  const rates = [-3742152606.382854, -11226457819.1036, -14464307898.524732, -30342917988.885037];
  for (let i = 0; i < rates.length; i++) close(result.modes[i].lambda.re, rates[i], 1e-6 * Math.abs(rates[i]), 'mirrored junction spectrum');
});

test('the left residual is checked independently of the small right residual in a well', () => {
  const def = chargedWell(20);
  def.contacts.right.V = 0;
  def.grid = { hmin: 1e-9, hmax: 1e-7 / 6, ratio: 1.5 };
  const { result } = analyze(def);
  const mode = result.modes[1];
  close(mode.lambda.re, -16457.712866267244, 1e-5, 'well decay');
  assert.ok(mode.residual.left <= 1e-6, `left residual ${mode.residual.left}`);
});

test('unresolvable inverse Ritz values stay outside the candidate list', () => {
  const { def, records } = linearChemistry([[-1, 0], [0, 1e9]]);
  const { result } = analyze(def, { records, modes: 1, shifts: [0] });
  const [disk] = result.window.disks;
  assert.ok(disk.candidateRadius <= disk.cutoffRadius * (1 + 8 * Number.EPSILON),
    `candidate radius ${disk.candidateRadius} exceeds ${disk.cutoffRadius}`);
});

test('native face ties remove two finite coordinates from a complete driven junction', () => {
  const def = { ...diode({ Va: 0.3 }), grid: { hmin: 2e-8, hmax: 2e-6 / 6, ratio: 1.5 } };
  const { result } = analyze(def, { modes: 4, dimension: 128 });
  assert.equal(result.diagnostics.rankBound, 66);
  assert.equal(result.window.complete, true);
  assert.equal(result.verdict, 'stable');
});

test('near a fold the nominal slope and sign uncertainty are reported separately', () => {
  const width = 0.5, rate = 4e-3;
  const y0 = (width / Math.sqrt(3)) * Math.sqrt(1 + 1e-15 / (rate * width * width));
  const { def, records } = bistable(rate, width, y0);
  const { result } = analyze(def, { records, modes: 1 });
  const [mode] = result.modes;
  assert.ok(mode.lambda.re > 0, 'the rounded Newton state is on the growing side');
  assert.ok(mode.uncertainty.entries > 0);
  assert.ok(mode.uncertainty.state > Math.abs(mode.lambda.re) / 10);
  assert.equal(result.verdict, 'undecided');
});

test('two independent storage directions count at a repeated rate', () => {
  const { def, records } = linearChemistry([[-1, 0], [0, -1]], { cells: 1, diffusivity: 1e-12 });
  def.grid = { minCells: 1, hmin: 1e-6, hmax: 1e-6 };
  const { model, result } = analyze(def, { records, modes: 4, shifts: [0] });
  assert.equal(model.spec.grid.nNodes, 2);
  assert.equal(result.modes.length, 4);
  for (const { lambda } of result.modes.slice(0, 2)) close(lambda.re, -1, 1e-10, 'repeated uniform root');
  assert.ok(result.modes[0].profile.c.A.re.some((v, j) =>
    Math.abs(v * result.modes[1].profile.c.B.re[j] - result.modes[0].profile.c.B.re[j] * result.modes[1].profile.c.A.re[j]) > 1e-3));
});

test('a reverse junction recovers the DC window and keeps the leading mode', () => {
  const doping = perCm3(1e17);
  const def = { ...diode({ Va: -1, L: 1e-6, NA: doping, ND: doping }), grid: { hmin: 1e-8, hmax: 1e-6 / 6, ratio: 1.5 } };
  const { model, state, result } = analyze(def, { modes: 1 });
  // Independent 60-digit box spectrum at this bias and mesh.
  close(result.modes[0].lambda.re, -15197822659.533356, 2e3, 'reverse-junction leading mode');
  assert.equal(result.window.leadingCovered, true);
  const dc = stability(model, state, { modes: 1, shifts: [0] });
  assert.ok(dc.ok, dc.reason);
  // with multipliers the shift at 0 fails to factor and is recovered at a positive shift (1593
  // s⁻¹); with the face's ties shared it factors at 0 itself
  if (model.ties === 'multipliers') assert.deepEqual(dc.window.disks[0].requestedShift, { re: 0, im: 0 });
  else assert.deepEqual([dc.window.disks[0].requestedShift, dc.window.disks[0].shift], [undefined, { re: 0, im: 0 }]);
  assert.equal(dc.window.leadingCovered, true);
  close(dc.modes[0].lambda.re, result.modes[0].lambda.re, 1e-3, 'DC-only recovery');
});

test('a singular DC pencil at a stationary reaction returns the neutral mode', () => {
  // This odd cubic has zero Jacobian on the uniform reaction direction at y = 0.
  const { def, records } = bistable(1, 0);
  const model = compile(def, { records });
  // The cubic and its companion with a linear term share y = 0, including the
  // electrostatics and both inventories. Use the companion to initialize the
  // exact root without asking Newton to invert its singular Jacobian.
  const regular = bistable(1, 0.5);
  const initial = solve(compile(regular.def, { records: regular.records }), null);
  assert.ok(initial.ok, initial.reason);
  const state = { ...initial.state, modelKey: model.key };
  for (const options of [{}, { modes: 1, shifts: [0] }]) {
    const result = stability(model, state, options);
    assert.ok(result.ok, result.reason);
    const [mode] = result.modes;
    assert.deepEqual(result.window.disks[0].requestedShift, { re: 0, im: 0 });
    assert.ok(Math.hypot(mode.lambda.re, mode.lambda.im) <= mode.error);
    assert.equal(mode.left?.constrained, true);
    assert.equal(mode.left.re.length, model.layout.n);
    assert.equal(result.verdict, 'undecided');
  }
});

test('a DC-only MOS search with one resolved scale points to the default shifts', () => {
  const { model, state } = analyze(mos(1.5));
  const result = stability(model, state, { shifts: [0] });
  assert.equal(result.ok, false);
  assert.equal(result.modes.length, 1);
  assert.match(result.reason, /omit shifts to use the default multiscale search/i);
});

test('a large positive shift cannot fill a gap behind an isolated slow isomer mode', () => {
  // (with the basis the caller's, 24: refused. Left to the default, the search runs again with a larger
  // basis until its windows cover the list: then the default search's own four)
  const def = { ...isomers({ V: 0, muB: 0, kf: 1e-4 }), grid: { minCells: 16 } };
  const { model, state, result } = analyze(def, { shifts: [1e6], dimension: 24, allowRefusal: true });
  assert.equal(result.ok, false);
  assert.equal(result.window.leadingCovered, false);
  close(result.modes[0].lambda.re, -2e-4, 1e-14, 'uniform conversion mode');
  assert.match(result.reason, /converged windows do not cover/);
  const retried = stability(model, state, { shifts: [1e6] }), plain = stability(model, state, {});
  assert.ok(retried.ok && plain.ok, retried.reason ?? plain.reason);
  assert.ok(retried.diagnostics.coverageRetries >= 1 && retried.window.leadingCovered);
  for (let i = 0; i < 4; i++) close(retried.modes[i].lambda.re, plain.modes[i].lambda.re, 1e-9, `the retried shift's mode ${i}`);
});
