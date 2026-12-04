// The four drivers against each other (test2/consistency.js) on the slice's devices. Binding now:
// Y(0) from impedance = the slope of fresh steady solves = branch's dI/dV, and every conserved
// amount fixed along branch and advance, and stability's leading λ against advance carrying a kick
// along the mode, projected with the mode's left vector.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import * as fx from './slice-fixtures.js';
import * as sf from './stability-fixtures.js';
import { checkConsistency, modeAmplitude, judgeDecay, bdf2Rate, bdf2Lambda } from './consistency.js';
import { stability } from '../src2/stability.js';

const run = (def) => {
  const model = compile(def), s = solve(model, null);
  assert.ok(s.ok, s.reason);
  return checkConsistency(model, s.state);
};
const byName = (r, name) => r.checks.find((c) => c.name === name);
const show = (r) => r.checks.map((c) => `${c.name}: ${c.pass} ${c.error ?? ''} ${c.note ?? ''}`).join('\n');

for (const [name, def] of [
  ['resistor', fx.resistor()],
  ['diode, forward 0.3 V', fx.diode({ Va: 0.3 })],
  ['diode, reverse 1 V', fx.diode({ Va: -1 })],
  ['open-base npn', sf.openBase()],
]) {
  test(`drivers agree on the ${name}: Y(0) three ways and the leading mode's decay`, () => {
    const r = run(def);
    assert.ok(r.ok, show(r));
    for (const c of ['Y(0) vs fresh solves', 'Y(0) vs branch', 'decay vs advance']) assert.equal(byName(r, c)?.pass, true, `${c} must run and pass:\n${show(r)}`);
    assert.ok(byName(r, 'Y(0) vs fresh solves').value !== 0, 'a conducting device has a nonzero Y(0)');
  });
}

for (const [name, def] of [['salt cell', fx.salt()], ['isomer cell', fx.isomers()]]) {
  test(`drivers agree on the ${name}: blocked DC, amounts fixed along branch and advance`, () => {
    const r = run(def);
    assert.ok(r.ok, show(r));
    assert.ok(byName(r, 'Y(0) vs fresh solves').value === 0, 'a blocking cell has no DC admittance');
    for (const c of ['amounts along branch', 'amounts along advance', 'decay vs advance']) assert.equal(byName(r, c)?.pass, true, `${c} must run and pass:\n${show(r)}`);
  });
}

test('drivers agree on the MOS capacitor: blocked DC and the inversion-layer decay', () => {
  const r = run(sf.mos(0.8));
  assert.ok(r.ok, show(r));
  assert.ok(byName(r, 'Y(0) vs fresh solves')?.value === 0, 'a MOS capacitor has no DC admittance');
  for (const c of ['Y(0) vs fresh solves', 'Y(0) vs branch', 'decay vs advance']) {
    assert.equal(byName(r, c)?.pass, true, `${c} must run and pass:\n${show(r)}`);
  }
  for (const c of r.checks) if (c.pass === null) assert.ok(typeof c.note === 'string' && c.note.length > 10, `${c.name} skipped without a reason`);
});

// Under both new drives (A1): each device here held at a current (with its voltage-held twin, for
// the modes' swapped roles) and through a series resistance. A check that can't run on a device
// (a blocking cell has no DC response at held current, an even mode no terminal sees) is a skip
// with its reason, never a pass.
import { solution } from '../src2/readout.js';
import { switchDevice } from './branch-fixtures.js';
const drive = (def, side, c) => ({ ...def, contacts: { ...def.contacts, [side]: { ...def.contacts[side], V: undefined, ...c } } });
const S = switchDevice({});
// what each must run and pass, at held current and behind R: the salt cell has no DC response at
// held current (it charges), and its leading mode is even, one no terminal sees; the leading mode
// behind R is not the one the terminal sees on any of these
const conducting = { I: ['Z(0) vs fresh solves', 'Z(0) vs branch', 'Z(ω) vs the twin\'s 1/Y', 'decay vs advance', 'pole of Z', 'zero of the voltage-held Y'], R: ['Y(0) vs fresh solves', 'Y(0) vs branch', 'decay vs advance'] };
const blocking = { I: ['Z(ω) vs the twin\'s 1/Y', 'decay vs advance', 'amounts along advance'], R: ['Y(0) vs fresh solves', 'Y(0) vs branch', 'amounts along branch', 'decay vs advance', 'amounts along advance'] };
for (const [name, def, side, records, V, required] of [
  ['resistor', fx.resistor({ V: 0.01 }), 'right', undefined, 0.01, conducting],
  ['diode, forward 0.3 V', fx.diode({ Va: 0.3 }), 'left', undefined, 0.3, conducting],
  ['salt cell', fx.salt({ V: 0 }), 'right', undefined, 0, blocking],
  ['switch, lower leg at 0.2 V', S.def, 'right', S.records, 0.2, { I: [...conducting.I, 'amounts along advance'], R: ['Y(0) vs fresh solves', 'Y(0) vs branch', 'amounts along branch', 'decay vs advance', 'amounts along advance', 'pole of Y'] }],
]) {
  test(`drivers agree on the ${name} at held current and through a resistance`, () => {
    const opts = records ? { records } : {};
    const vm = compile(def, opts), vs = solve(vm, null, { V: { [side]: V } });
    assert.ok(vs.ok, vs.reason);
    const I = solution(vm, vs.state).terminals[side].current;
    for (const [how, c, twin, require] of [['held current', { I }, { model: vm, state: vs.state }, required.I], ['behind R', { V: V + I * 1e-9, R: 1e-9 }, undefined, required.R]]) {
      const m = compile(drive(def, side, c), opts), s = solve(m, null);
      assert.ok(s.ok, `${how}: ${s.reason}`);
      const r = checkConsistency(m, s.state, { terminal: side, twin, require });
      assert.ok(r.ok, `${how}:\n${show(r)}`);
    }
  });
}

test('the harness at held current: each mode of the charged well\'s pair is a zero of the voltage-held Y (B = 12 and 16, 0.2 V)', () => {
  // (zeros: 6 checks every real mode among the leading six; the pair is modes 4 and 5)
  for (const B of [12, 16]) {
    const vm = compile(fx.chargedWell(B)), vs = solve(vm, null, { V: { right: 0.2 } });
    assert.ok(vs.ok, vs.reason);
    const I = solution(vm, vs.state).terminals.right.current, im = compile(drive(fx.chargedWell(B), 'right', { I })), is = solve(im, null);
    assert.ok(is.ok, is.reason);
    const r = checkConsistency(im, is.state, { terminal: 'right', twin: { model: vm, state: vs.state }, zeros: 6,
      require: ['zero of the voltage-held Y', 'zero of the voltage-held Y, mode 4', 'zero of the voltage-held Y, mode 5'] });
    assert.ok(r.ok, `B = ${B}:\n${show(r)}`);
  }
});

// The decay check's instrument: a kick of ±ε along the leading mode must read as ±ε (yᵀMx = 1), at
// any ε. Its reading is each store's stable change (storage.js), as advance's step equation books
// it; the difference of the two absolute storages it replaced read the kick to ε·Σ|y||S|/ε of
// itself, 4e-5 at ε = 1e-11 on the forward diode and 2e-5 at the check's own 1e-7 on stress2's
// echem 13, the last bit of Math.exp deciding its verdict (Node 22 against 24). The held-current
// diode's left vector sits on its terminal's row (1e10), which reads its supplies and its charge.
test('the decay check reads a kick along the mode as itself, to 1e-10 at ε from 1e-11 to 1e-5', () => {
  const held = (() => {
    const def = fx.diode({ Va: 0.3 }), vm = compile(def), vs = solve(vm, null, { V: { left: 0.3 } });
    const I = solution(vm, vs.state).terminals.left.current;
    return drive(def, 'left', { I });
  })();
  for (const [name, def] of [['forward diode', fx.diode({ Va: 0.3 })], ['diode at held current', held], ['salt cell', fx.salt()]]) {
    const model = compile(def), s = solve(model, null);
    assert.ok(s.ok, `${name}: ${s.reason}`);
    const st = stability(model, s.state, { modes: 2 }), mode = st.modes.find((m) => m.lambda.im === 0), L = model.layout;
    const amp = modeAmplitude(model, s.state, mode);
    assert.ok(amp?.left, `${name}: the mode has a left vector`);
    for (const eps of [1e-11, 1e-9, 1e-7, 1e-5]) {
      const [a, b] = [eps, -eps].map((e) => {
        const p = { ...s.state, u: s.state.u.slice(), uLo: s.state.uLo.slice() };
        for (let k = 0; k < L.n; k++) p.uLo[k] += e * (mode.profile.slots.re[k] + mode.profile.lo.re[k]);
        return amp.of(p);
      });
      const odd = (a - b) / (2 * eps);
      assert.ok(Math.abs(odd - 1) <= 1e-10, `${name}, ε ${eps}: the kick reads ${odd} of itself`);
    }
  }
});

// A step Newton at its rows' rounding: stress2's semi 18 as Node 24 draws it (Node 22's L2 is
// 3.2522068479786103e-7 m, an ulp shorter), a silicon p⁻n⁺n stack at 0.197 V. Under a kick of 1e-7
// its decay check's step Newton ran out of iterations at 1e-13 RT on the finest leg (node 64, x =
// 4.755 µm): unsure under one platform's draws, judged under the other's. Under the kick of 1e-6 it
// runs and is judged.
test('the decay check on a device whose step Newton ran out at 1e-13 RT under a kick of 1e-7: judged', async () => {
  const { compile: compileDef } = await import('../src2/index.js');
  const { ownerOf } = await import('../src2/api.js');
  const { stateModel } = await import('../src2/carry.js');
  const ohmic = { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } };
  const def = {
    T: 300,
    library: [{ species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si: { epsr: 11.9, T: 300, data: { semiconductor: 'Si' }, species: {
      'e-': { D: 0.0038777999679653298, mu0: 0, cRef: 47.491417321172015, band: 'conduction' },
      'h+': { D: 0.001163339990389599, mu0: 108468.81037302513, cRef: 51.476711082389244, band: 'valence' } } } } }],
    regions: [{ name: 'L0', material: 'Si', length: 5.172744480989652e-6, acceptors: 0.006188889913805415 }, { name: 'L1', material: 'Si', length: 2.6796870421770684e-7, donors: 8.660251438290848 },
      { name: 'L2', material: 'Si', length: 3.252206847978611e-7 }],
    contacts: { left: ohmic, right: ohmic }, bulkReactions: [],
    grid: { hmin: 1.0254995006510565e-10, hmax: 2.2452964085374132e-7, ratio: 1.1860809348430483 },
  };
  const r = compileDef(def).solve({ V: { right: 0.1972939349478109 } });
  assert.ok(r.ok, r.reason);
  const { model } = ownerOf(r), c = checkConsistency(stateModel(model, r.state) ?? model, r.state);
  const d = byName(c, 'decay vs advance');
  assert.equal(d?.pass, true, show(c));
});


// The kick's ladder: stress2's semi 8 (Node 22's draws), an intrinsic-on-n⁺ germanium stack at
// −0.414 V, whose kicked state at 1e-5 advance refuses as algebraically inconsistent (at φ, node 29),
// on either platform. The check takes the next kick, 1e-6, says so, and judges.
test('the decay check takes the largest kick advance runs: 1e-5 refused, 1e-6 judged, said', async () => {
  const { compile: compileDef } = await import('../src2/index.js');
  const { ownerOf } = await import('../src2/api.js');
  const { stateModel } = await import('../src2/carry.js');
  const ohmic = { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } };
  const def = {
    T: 300,
    library: [{ species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Ge: { epsr: 16, T: 300, data: { semiconductor: 'Ge' }, species: {
      'e-': { D: 0.010082279916709857, mu0: 0, cRef: 17.269606298608004, band: 'conduction' },
      'h+': { D: 0.004911879959422751, mu0: 63680.31920138461, cRef: 9.96323440304308, band: 'valence' } } } } }],
    regions: [{ name: 'L0', material: 'Ge', length: 2.1278905255554527e-6 }, { name: 'L1', material: 'Ge', length: 3.4004225246938687e-6, donors: 12.669053368813925 }],
    contacts: { left: ohmic, right: ohmic }, bulkReactions: [],
    grid: { hmin: 2.2840667855320105e-10, hmax: 8.392776530279442e-8, ratio: 1.1876691590901465 },
  };
  const r = compileDef(def).solve({ V: { right: -0.4139015397289769 } });
  assert.ok(r.ok, r.reason);
  const { model } = ownerOf(r), c = checkConsistency(stateModel(model, r.state) ?? model, r.state);
  const d = byName(c, 'decay vs advance');
  assert.equal(d?.pass, true, show(c));
  assert.match(d.note, /the kick 1e-6 \(advance refused at 1e-5: the starting state is algebraically inconsistent/);
});

// The Gauss retry's form, entered mid-run: stress2's semi 17 (Node 22's draws), a silicon stack with a lit,
// recombining n⁺ sliver at −0.127 V, λ −1.2249e8 s⁻¹. Its ordinary Gauss rows can't be held to the check's
// stepTol, so every run from the solve's state enters the retry's form at its own step, carrying its own
// residual (consistency.js, under STEP): the ± runs came to rest apart, and the step counts read λ 1.25e-6
// of it apart, 2.0e-6 with BDF2's coefficients planted off by δ = 1e-5 (3.5e-7 of λ), each passed on a twin
// σ of 6e-7. From the state warmed into the form: 2.2e-11 apart (7.3e-11 on Node 24), each within 1e-10 of
// λ, and the δ = 1e-5 plant read 3.505e-7 apart, failed (2.0/semi17). The runs from the solve's own state are
// judged too, as before the warming: from the warmed state every step is in the form, and b planted off
// by 1e-3 on the ordinary rows' steps alone read 8.6e-11 apart there and passed; from the solve's, 1.10e-5
// against 5.3e-6, failed (review-dec3c F3). Unplanted they read 1.245e-6 apart against 2.48e-6.
// Since 2.0/rest-start a run from a state no step produced (the solve's, kicked) takes the form from its first
// step, carrying its own start's residual, as from the warmed state: no run enters it mid-run, nothing is
// warmed, and the solve's own ladder reads the counts 4.7e-11 of λ apart. (b planted off on the ordinary rows'
// steps alone is then off on steps no run here takes.)
test('the decay check from a state in the Gauss retry\'s form: semi 17\'s counts agree to rounding, its runs from the solve\'s own state in the form from their first step', async () => {
  const { compile: compileDef } = await import('../src2/index.js');
  const { ownerOf } = await import('../src2/api.js');
  const { stateModel } = await import('../src2/carry.js');
  const ohmic = { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } };
  const def = {
    T: 300,
    library: [{ species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si: { epsr: 11.9, T: 300, data: { semiconductor: 'Si' }, species: {
      'e-': { D: 0.0038777999679653298, mu0: 0, cRef: 47.491417321172015, band: 'conduction' },
      'h+': { D: 0.001163339990389599, mu0: 108468.81037302513, cRef: 51.476711082389244, band: 'valence' } } } } }],
    regions: [{ name: 'L0', material: 'Si', length: 0.000007309916037950814 }, { name: 'L1', material: 'Si', length: 3.13555758967862e-7, donors: 0.3481274266950428 },
      { name: 'L2', material: 'Si', length: 0.000006152308382410006 }],
    contacts: { left: ohmic, right: ohmic },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 7.972772885383848e-8, tauP: 7.972772885383848e-8 } } }],
    light: { sun: { material: 'Si', flux: 0.004155507174260402, alpha: 104483.9948340691, to: 0.000013775780179328682 } },
    grid: { hmin: 6.796277798275519e-10, hmax: 5.785045163812231e-7, ratio: 1.1616218577325343 },
  };
  const r = compileDef(def).solve({ V: { right: -0.12722316381987198 } });
  assert.ok(r.ok, r.reason);
  const { model } = ownerOf(r), c = checkConsistency(stateModel(model, r.state) ?? model, r.state, { drivers: { branch: false } });
  const d = byName(c, 'decay vs advance');
  assert.equal(d?.pass, true, show(c));
  assert.equal(d.agreement.pass, true, d.note);
  assert.ok(d.agreement.difference <= 1e-9 * Math.abs(d.value), d.note);
  // (from the solve's own state, no run entering the form mid-run: nothing warmed)
  assert.doesNotMatch(d.note, /warmed|entering the form mid-run/);
  assert.equal(d.fromSolve, undefined, d.note);
});

// The decay check reads λ back through BDF2's recurrence (consistency.js, judgeDecay). On y' = −y over
// two legs (n steps to t1 = 0.5, n more to t2 = 1.5, the first step BE), a scheme of b·(1 + δ), a = 1 +
// b/q (δ = 0: BDF2; consistent at any δ, first order unless δ = 0), every step BE, or the step ratio
// taken from the wrong step (q = h_last/h). The check's own legs, n = 8 and 16 (q = 2 at t1): BDF2's
// rates give λ back to rounding and pass; every planted scheme fails the step counts' agreement, which
// is judged on the noise alone. On the legs the check used to take (48, 96, 192 equal steps,
// Richardson against 3× its spread) BE and δ = 1e-3 passed, and q never differed from 1. Then λ off by
// 1e-5 against a bar of 1e-7 fails λ and not the agreement (the note tells the two apart), noisy rates
// widen the bar by their noise, steps that aren't the recurrence's aren't judged, and a refused twin
// or a δn projection judges λ on the counts' disagreement without asserting it. Then a device.
test('the decay check reads λ back through BDF2\'s recurrence: a scheme that isn\'t BDF2 on its steps fails it', () => {
  const lam = -1, t1 = 0.5, t2 = 1.5;
  const rate = (n1, n2, scheme) => {
    const h1 = t1 / n1, h2 = (t2 - t1) / n2;
    let older = NaN, old = 1, atT1 = 1, last = 0;
    for (let k = 1; k <= n1 + n2; k++) {
      const h = k <= n1 ? h1 : h2, z = lam * h;
      let next;
      if (k === 1 || scheme === 'be') next = old / (1 - z);
      else {
        const q = scheme === 'q' ? last / h : h / last, b = (q * q / (1 + q)) * (1 + (typeof scheme === 'number' ? scheme : 0)), a = 1 + b / q;
        next = ((a + b) * old - b * older) / (a - z);
      }
      older = old; old = next; last = h;
      if (k === n1) atT1 = old;
    }
    return Math.log(old / atT1) / (t2 - t1);
  };
  const NS = [8, 16], pattern = [false, false], exact = (r) => (n) => ({ rate: r[NS.indexOf(n)] });
  for (const n of NS) {
    // (the recurrence is bdf2Rate's, and it rises with λ within a factor 2 of it, decay or growth)
    assert.ok(Math.abs(rate(n, n, 0) - bdf2Rate(lam, t1, t2, n)) < 1e-14, `n = ${n}: ${rate(n, n, 0)} vs ${bdf2Rate(lam, t1, t2, n)}`);
    for (const l0 of [-1, 1]) for (let f = 0.5; f <= 2; f += 0.05) {
      const l = l0 * f, slope = (bdf2Rate(l + 1e-7, t1, t2, n) - bdf2Rate(l - 1e-7, t1, t2, n)) / 2e-7;
      assert.ok(slope > 1 && slope < 1.1, `n = ${n}, λ = ${l}: slope ${slope}`);
    }
  }
  const good = NS.map((n) => rate(n, n, 0)), ok = judgeDecay(good, pattern, lam, 1e-7, t1, t2, exact(good));
  assert.equal(ok.pass, true, ok.note);
  assert.equal(ok.agreement.pass, true, ok.note);
  assert.ok(ok.agreement.lambdas.every((l) => Math.abs(l - lam) < 1e-13), ok.note);
  const old = [48, 96, 192], richardson = (r) => {
    const r1 = (4 * r[1] - r[0]) / 3, r2 = (4 * r[2] - r[1]) / 3;
    return Math.abs(r2 - lam) <= 3 * Math.abs(r2 - r1);
  };
  // what each plant moves λ̂ by between the counts (relative), at least
  for (const [what, scheme, apart] of [['every step BE', 'be', 3e-2], ['δ = 1e-3', 1e-3, 3e-5], ['δ = 1e-4', 1e-4, 3e-6], ['q from the wrong step', 'q', 2e-2]]) {
    const r = NS.map((n) => rate(n, n, scheme)), d = judgeDecay(r, pattern, lam, 1e-7, t1, t2, exact(r));
    assert.equal(d.pass, false, `${what}: ${d.note}`);
    assert.equal(d.agreement.pass, false, `${what}: ${d.note}`);
    assert.ok(d.agreement.difference > apart, `${what}: λ̂'s ${d.agreement.difference} apart`);
    assert.match(d.note, /DISAGREE/);
    if (scheme !== 'q' && scheme !== 1e-4) assert.ok(richardson(old.map((N) => rate(N / 3, (2 * N) / 3, scheme))), `${what}: the old check's λ passed it`);
  }
  // stability's λ off by 1e-5, its bar 1e-7: λ fails, the counts agree
  const off = judgeDecay(good, pattern, lam * (1 + 1e-5), 1e-7, t1, t2, exact(good));
  assert.equal(off.pass, false, off.note);
  assert.equal(off.agreement.pass, true, off.note);
  // rates at their rounding (1e-5 of λ apart from their twins at a tenth of the kick): the bar is the noise
  // and the counts' disagreement
  const noisy = good.map((r, i) => r + [3e-6, -2e-6][i]), n1 = judgeDecay(noisy, pattern, lam, 1e-9, t1, t2, (n) => ({ rate: noisy[NS.indexOf(n)] + 1e-4 }));
  assert.equal(n1.pass, true, n1.note);
  assert.ok(Math.abs(n1.tol - 3e-5 - n1.agreement.difference) < 1e-6 && Math.abs(n1.agreement.tol - 6e-5) < 1e-6, n1.note);
  // leg two restarted with BE: modelled, and read back
  const restarted = NS.map((n) => {
    let older = NaN, old = 1, atT1 = 1;
    for (let k = 1; k <= 2 * n; k++) {
      const z = lam * (k <= n ? t1 / n : (t2 - t1) / n); // (after a restart every step is leg two's: q = 1)
      const next = k === 1 || k === n + 1 ? old / (1 - z) : (2 * old - 0.5 * older) / (1.5 - z);
      older = old; old = next;
      if (k === n) atT1 = old;
    }
    return Math.log(old / atT1) / (t2 - t1);
  });
  const rs = judgeDecay(restarted, [true, true], lam, 1e-7, t1, t2, exact(restarted));
  assert.equal(rs.pass, true, rs.note);
  assert.equal(judgeDecay(restarted, pattern, lam, 1e-7, t1, t2, exact(restarted)).pass, false, 'read as one leg, the restart is a defect');
  // steps that aren't the recurrence's
  const odd = judgeDecay(good, [false, '16 + 17 steps, 1 + 0 of them BE'], lam, 1e-7, t1, t2, exact(good));
  assert.equal(odd.pass, null, odd.note);
  assert.match(odd.note, /aren't the recurrence's/);
  // a twin refused, and a δn projection: λ judged, the agreement not asserted
  for (const [d, why] of [[judgeDecay(good, pattern, lam, 1e-7, t1, t2, () => ({ fail: 'refused' })), /a tenth of the kick was refused/],
    [judgeDecay(good, pattern, lam, 1e-7, t1, t2, exact(good), { loose: true }), /no left vector/], [judgeDecay(good, pattern, lam, 1e-7, t1, t2, exact(good), { floored: 3 }), /Newton's floor/],
    // (and a run, or a twin, that entered the Gauss retry's form mid-run: its own residual carried, not 1/ε)
    [judgeDecay(good, pattern, lam, 1e-7, t1, t2, exact(good), { retried: 2 }), /2 runs entered the Gauss retry's form mid-run/],
    [judgeDecay(good, pattern, lam, 1e-7, t1, t2, (n) => ({ ...exact(good)(n), retries: 1 })), /a tenth of the kick entered the Gauss retry's form/]]) {
    assert.equal(d.pass, true, d.note);
    assert.equal(d.agreement.pass, null, d.note);
    assert.match(d.note, why);
  }
  // (there the bar is three of the counts' disagreement, as Richardson's spread was: a first-order
  // error, whose disagreement is the finer count's error, passes it; the counts with a twin are where
  // the order is seen)
  const be = NS.map((n) => rate(n, n, 'be')), fallback = judgeDecay(be, pattern, lam, 1e-7, t1, t2, () => ({ fail: 'refused' }));
  assert.ok(Math.abs(fallback.tol - 3 * fallback.agreement.difference) < 1e-15, fallback.note);
  // λ̂ back to rounding at any λ, decay or growth, on the check's times (t = T/|λ|); NaN for no rate
  for (const l of [-3e9, -1, 2e-3]) for (const n of NS) {
    const s1 = t1 / Math.abs(l), s2 = t2 / Math.abs(l);
    assert.ok(Math.abs(bdf2Lambda(bdf2Rate(l, s1, s2, n), s1, s2, n) / l - 1) < 1e-14, `λ = ${l}, n = ${n}`);
  }
  assert.ok(Number.isNaN(bdf2Lambda(Number.NaN, t1, t2, 8)));
  // the forward diode: the counts agree, and λ̂ is stability's λ far inside the bar
  const d = byName(run(fx.diode({ Va: 0.3 })), 'decay vs advance');
  assert.equal(d?.pass, true, d?.note);
  assert.equal(d.agreement.pass, true, d.note);
  assert.ok(Math.abs(d.reference / d.value - 1) < 1e-8, d.note);
});

// stability's bar is its λ's resolution (stability-error.js: the state's distance from its root
// measured, not its promise), and the decay check reads advance far inside 1e-7 of λ: a λ planted 1e-7
// off (either way) or 1e-6 off fails the check on the forward diode, which the λ as computed passes
// (the BDF2 test above). While the radius was errorBound's 2e-8 RT, stability's bar on this diode was
// 3.4e-7 of λ (now 2.2e-13), and the check passed every one of these.
test('a λ planted 1e-7 off fails the decay check: stability\'s bar resolves it', () => {
  const model = compile(fx.diode({ Va: 0.3 })), s = solve(model, null);
  assert.ok(s.ok, s.reason);
  const [mode] = stability(model, s.state, { modes: 1 }).modes;
  assert.ok(3 * mode.error < 1e-8 * Math.abs(mode.lambda.re), `bar ${mode.error} on λ ${mode.lambda.re}`);
  for (const plant of [1e-7, -1e-7, 1e-6]) {
    const d = byName(checkConsistency(model, s.state, { plant, drivers: { branch: false } }), 'decay vs advance');
    assert.equal(d?.pass, false, `λ × (1 + ${plant}): ${d?.note}`);
  }
});
