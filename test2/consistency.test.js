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
import { checkConsistency, modeAmplitude, orderOf, bdf2Rate } from './consistency.js';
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

// The order the decay check's extrapolation assumes (consistency.js, ORDER_FLOOR). With rates λ + a·h
// (a first-order history: every step BE, or BDF2's coefficients moved off second order but still
// consistent) Richardson's h² elimination leaves r2 − λ = a·h₀/6, which is exactly its spread, so the
// λ comparison passes at any a; the differences' ratio is what sees it. On y' = −y over the check's own
// legs (N/3 steps to t1 = 0.5, 2N/3 to t2 = 1.5): BDF2's rates pass, BE's (ratio 1.97) and BDF2 with
// b = (1 + δ)/2, a = 1 + b at δ = 1e-3 (3.94) fail while λ passes, rates whose measured noise can't
// separate 4 from 2 aren't judged, and steps that aren't the recurrence's aren't either. Then a device:
// the forward diode's order is judged, and its ratio is BDF2's on those steps to 1e-6.
test('the decay check asserts BDF2\'s order: a first-order history fails it where λ alone passes', () => {
  const NS = [48, 96, 192], lam = -1, t2 = 1.5, pattern = NS.map(() => [true, false]);
  // the legs' rate under a two-step scheme with b = (1 + δ)/2 (δ = 0: BDF2), or BE throughout
  const rate = (N, scheme) => {
    const z = (lam * t2) / N, n1 = N / 3;
    let older = NaN, old = 1, atT1 = 1;
    for (let k = 1; k <= N; k++) {
      const b = 0.5 * (1 + scheme), a = 1 + b;
      const next = k === 1 || scheme === 'be' ? old / (1 - z) : (a * old + b * (old - older)) / (a - z);
      older = old; old = next;
      if (k === n1) atT1 = old;
    }
    return Math.log(old / atT1);
  };
  const exact = (rates) => (N) => ({ rate: rates[NS.indexOf(N)] });
  const richardson = (r) => {
    const r1 = (4 * r[1] - r[0]) / 3, r2 = (4 * r[2] - r[1]) / 3;
    return { error: Math.abs(r2 - lam), tol: 3 * Math.abs(r2 - r1) };
  };
  // (the recurrence is bdf2Rate's: the same rates at δ = 0)
  for (const N of NS) assert.ok(Math.abs(rate(N, 0) - bdf2Rate((lam * t2) / N, N, true, false)) < 1e-12, `N = ${N}: ${rate(N, 0)} vs ${bdf2Rate((lam * t2) / N, N, true, false)}`);
  const good = NS.map((N) => rate(N, 0));
  const ok = orderOf(good, pattern, lam, t2, NS, exact(good));
  assert.equal(ok.pass, true, ok.note);
  assert.ok(Math.abs(ok.expected - 4.05907) < 1e-5, `BDF2's ratio on these steps: ${ok.expected}`);
  for (const [what, scheme, want] of [['BE', 'be', 1.97], ['δ = 1e-3', 1e-3, 3.94]]) {
    const r = NS.map((N) => rate(N, scheme)), R = richardson(r), o = orderOf(r, pattern, lam, t2, NS, exact(r));
    assert.ok(R.error <= R.tol, `${what}: λ alone passes (${R.error} ≤ ${R.tol})`);
    assert.equal(o.pass, false, `${what}: ${o.note}`);
    assert.ok(Math.abs(o.ratio - want) < 0.01, `${what}: ratio ${o.ratio}`);
  }
  // rates at their rounding: 1e-5 of λ apart from their twins at a tenth of the kick
  const noisy = orderOf(good.map((r, i) => r + [3e-6, -2e-6, 1e-6][i]), pattern, lam, t2, NS, (N) => ({ rate: good[NS.indexOf(N)] + 1e-4 }));
  assert.equal(noisy.pass, null, noisy.note);
  assert.match(noisy.note, /order not resolved/);
  // a BE step past a leg's start: not the recurrence's steps
  const odd = orderOf(good, [[true, false], '32 + 64 steps, 2 + 0 of them BE', [true, false]], lam, t2, NS, exact(good));
  assert.equal(odd.pass, null, odd.note);
  assert.match(odd.note, /aren't the recurrence's/);
  // a twin advance refused
  const refused = orderOf(good, pattern, lam, t2, NS, () => ({ fail: 'refused' }));
  assert.equal(refused.pass, null, refused.note);
  assert.match(refused.note, /a tenth of the kick was refused/);
  const d = byName(run(fx.diode({ Va: 0.3 })), 'decay vs advance');
  assert.equal(d?.order?.pass, true, d?.note);
  assert.ok(Math.abs(d.order.ratio / d.order.expected - 1) < 1e-6, d.note);
});
