import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { stability } from '../src2/stability.js';
import { solution } from '../src2/readout.js';
import { EPS0, FARADAY } from '../src2/constants.js';
import { diode, isomers, salt } from './slice-fixtures.js';
import { mos } from './stability-fixtures.js';

const voltage = (right, left = 0) => ({ V: { left, right } });
const zero = voltage(0);
const accept = (r) => {
  assert.ok(r.ok, r.reason);
  return r.state;
};
const rest = (m) => accept(advance(m, null, zero, { t1: 0 }));
const saltCell = () => compile(salt({ V: 0, grid: { hmin: 1e-9, hmax: 20e-9 } }));
const qRight = (m, s) => solution(m, s).terminals.right.charge;

test('a fixed MOS startup step resolves the weak inversion-layer decay', () => {
  const model = compile(mos(0.8)), steady = accept(solve(model, null));
  const spectrum = stability(model, steady, { modes: 2 });
  assert.ok(spectrum.ok, spectrum.reason);
  const [mode] = spectrum.modes;
  assert.ok(mode.left && !mode.left.constrained);
  const S = solution(model, steady).workspace.S;
  const amplitude = state => solution(model, state).workspace.S.reduce((sum, v, i) =>
    sum + (mode.left.re[i] + mode.left.lo.re[i]) * (v - S[i]), 0);
  const step = 0.94375;
  // The measurement's floor: the amplitude the same step leaves from the unkicked state (its
  // Newton's own round-off). At a 1e-9 kick it is 1.2e-6 (shared ties) to 2.1e-6 (multipliers) of
  // the kick's amplitude, and the amplification scatters by as much either way. With the readout's own:
  // each amount an ulp off, weighed by the left vector, at the start and the end. (A step from a solve's
  // state now takes Gauss's stable form, the start's residual carried, and the unkicked step leaves 1.7e-32,
  // where on the ordinary rows it repaired that residual, 1.2e-15: no floor of the measurement any more. The
  // kicked steps are the same to four digits either way, 2.533e-6 off at a 1e-9 kick, −3.6e-7 at 1e-8 and
  // −8.8e-10 at 1e-7, going as 1/kick: the readout's rounding, 2.3e-5, 2.3e-6 and 2.3e-7 of the kick's
  // amplitude by this sum; 2.0/rest-start)
  const read = (state) => solution(model, state).workspace.S.reduce((sum, v, i) =>
    sum + Math.abs(mode.left.re[i] + mode.left.lo.re[i]) * Number.EPSILON * (Math.abs(v) + Math.abs(S[i])), 0);
  const kicked = (kick) => {
    const start = { ...steady, u: steady.u.slice(), uLo: steady.uLo.slice() };
    for (let i = 0; i < model.layout.n; i++) {
      start.uLo[i] += kick * (mode.profile.slots.re[i] + mode.profile.lo.re[i]);
    }
    return { start, r: advance(model, start, steady.controls, { t1: step, step, stepTol: 1e-13 }) };
  };
  const still = kicked(0).r;
  assert.ok(still.ok, still.reason);
  const floor = Math.abs(amplitude(still.state));
  // BDF2 without previous history starts with BE. On a sufficiently small
  // kick along one mode, its amplification is 1/(1−hλ).
  for (const kick of [1e-7, 1e-9]) {
    const { start, r } = kicked(kick);
    assert.ok(r.ok, r.reason);
    assert.equal(r.diagnostics.accepted, 1);
    assert.equal(r.diagnostics.be, 1);
    assert.equal(r.diagnostics.rejected, 0);
    const got = amplitude(r.state) / amplitude(start);
    const expected = 1 / (1 - step * mode.lambda.re), resolution = (3 * floor + read(start) + read(r.state)) / Math.abs(amplitude(start));
    assert.ok(Math.abs(got - expected) < 2e-6 + resolution, `BE amplification ${got}, expected ${expected} (resolution ${resolution})`);
  }
});

test('default adaptive sampling sees a smooth pulse hidden from the whole-interval trial', () => {
  const m = saltCell(), start = rest(m), t1 = 3.5e-6;
  const drive = (t) => voltage(5e-4 * (1 - Math.cos(4 * Math.PI * t / t1)));
  assert.equal(drive(t1 / 2).V.right, 0);
  assert.equal(drive(t1).V.right, 0);
  const r = advance(m, start, drive, { t1 });
  const measured = qRight(m, accept(r));
  // The reviewer's fine BE/BDF2 and segmented 1.26 protocols agree on this charge.
  const expected = 8.09991e-6;
  assert.ok(Math.abs(measured - expected) < 2e-3 * expected, `charge ${measured} versus ${expected}`);
});

test('default startup follows the correct attractor of a bistable conversion', () => {
  const def = isomers({ muB: 0, cA: 1.01, cB: 0.99, V: 0 });
  def.bulkReactions = [];
  def.grid = { minCells: 4 };
  const law = {
    name: 'bistable conversion', arity: 1,
    value(p, x, d) {
      const concentration = 1000 * Math.exp(x[0]), y = concentration - 1;
      d[0] = -p[0] * (0.25 - 3 * y * y) * concentration;
      return -p[0] * y * (0.25 - y * y);
    },
  };
  const m = compile(def, {
    records(records, { grid }) {
      records.push({ id: 'bistable', stores: [], holds: [], ties: [], unknowns: [],
        channels: Array.from(grid.vol, (volume, g) => ({
          id: `conversion@${g}`, carries: 'species', secondLaw: 'driven', nu: [[`eta@${g}:0`, -1], [`eta@${g}:1`, 1]],
          law, params: [volume], work: { by: 'drive', name: 'bistable test' },
          inputs: [{ activities: [[`amount@${g}:0`, 1]] }],
        })),
      });
      return records;
    },
  });
  const s = accept(advance(m, rest(m), zero, { t1: 4e4 }));
  const y = solution(m, s).amounts[0] / 1e-6 - 1;
  assert.ok(Math.abs(y - 0.5) < 1e-4, `positive branch y = ${y}`);
});

test('regular diode current after a voltage jump is controlled by the error test', () => {
  const def = diode();
  def.grid = { minCells: 12 };
  const m = compile(def), start = accept(solve(m, null, zero)), bias = voltage(0, 0.3);
  const expected = solution(m, accept(solve(m, null, bias))).terminals.left.current;
  const s = accept(advance(m, start, bias, { t1: 1.1e-5 }));
  assert.ok(Math.abs(s.terminals.left.current - expected) < 1e-7, `regular current ${s.terminals.left.current}`);
  assert.equal(s.impulses[0].time, 0);
  const jump = s.impulses[0].terminals.left.charge;
  const geometric = m.spec.materials[0].epsr * EPS0 * 0.3 / m.spec.grid.length;
  assert.ok(Math.abs(jump - geometric) < 1e-15, `instantaneous part ${jump} versus ${geometric}`);
});

test('the right-limit sample retains the salt inventories and seeds BDF2 on step two', () => {
  const m = saltCell(), start = rest(m), h = 1e-6 / 20, bias = voltage(0.02);
  const first = accept(advance(m, start, bias, { t1: h, step: h }));
  const { u, uLo, V, time } = first.history.previous;
  const right = solution(m, { u, uLo, driveSample: V });
  const left = solution(m, start);
  assert.equal(time, 0);
  for (let j = 0; j < left.amounts.length; j++) {
    assert.ok(Math.abs(left.amounts[j] - right.amounts[j]) < 1e-18);
  }
  const firstCharge = first.impulses[0].terminals.right.displacement;
  assert.ok(firstCharge > 0);
  assert.ok(Math.abs((right.terminals.right.charge - left.terminals.right.charge) - firstCharge) < 1e-16);
  const second = advance(m, first, bias, { t1: 2 * h, step: h });
  accept(second);
  assert.equal(second.diagnostics.bdf2, 1);
  assert.equal(second.state.impulses, undefined);
});

test('a salt equilibrium at zero volts survives very short fixed and adaptive steps', () => {
  const m = saltCell();
  for (const start of [rest(m), accept(solve(m, null, zero))]) {
    for (const step of [1e-7, 1e-8, 1e-12, 1e-16, undefined]) {
      const r = advance(m, start, zero, { t1: step ? 3 * step : 3e-3, step });
      const s = accept(r);
      for (let k = 0; k < start.u.length; k++) {
        if (m.layout.rowKind[k] !== 'algebraic') assert.ok(Math.abs(s.u[k] - start.u[k]) < 1e-14);
      }
      assert.ok(Math.abs(s.terminals.right.current) < 1e-9);
    }
  }
});

test('nominal step ratios of two retain BDF2 at late times and real fallbacks are reported', () => {
  const def = isomers({ V: 0 });
  const m = compile(def), h = 1e-5;
  let s = rest(m), time = 0;
  for (let k = 0; k < 128; k++) {
    const step = k % 2 === 0 ? h : 2 * h;
    time += step;
    const r = advance(m, s, zero, { t1: time, step });
    s = accept(r);
    assert.equal(r.diagnostics.bdf2, k ? 1 : 0, `step ${k + 1}`);
  }
  const r = advance(m, s, zero, { t1: time + 6 * h, step: 6 * h });
  accept(r);
  assert.equal(r.diagnostics.ratioFallbacks, 1);
  assert.ok(Math.abs(r.diagnostics.maxFallbackRatio - 3) < 1e-12);
});

test('a picovolt salt response lands without chasing charge round-off', () => {
  const m = saltCell(), start = rest(m), drive = voltage(1e-12), t1 = 3e-7;
  const r = advance(m, start, drive, { t1 });
  const s = accept(r);
  assert.ok(r.diagnostics.accepted < 300, `accepted ${r.diagnostics.accepted} steps`);
  const geometric = 1e-12 / (2 / 0.2 + 1e-6 / (78.4 * EPS0));
  const q = qRight(m, s);
  assert.ok(q > geometric && q < 1e-12 * 0.027, `picovolt response ${q}`);
});

test('a reverse-biased diode under a small slow sine keeps its current to rtol (no hidden floor)', () => {
  // The re-check of the review's fixes (2.0/advance-recheck/repro-floor.mjs): a floor on the
  // adaptive current from every balance row's gross flux, 6.5e-5 A/m² here, passed a current 12%
  // off as ok. The truth from steady solves alone: the steady current plus the junction's
  // dD/dV · dV/dt, quasi-static at 10 Hz.
  const m = compile(diode()), f = 10, T = 1 / f, A = 0.01, V0 = -0.5;
  const volts = (left) => ({ V: { left, right: 0 } });
  const at = (V) => solve(m, null, volts(V)).state;
  const Dj = (V) => {
    const ws = solution(m, at(V)).workspace;
    return Math.max(...m.layout.channels.filter((c) => c.carries === 'charge').map((c) => Math.abs(FARADAY * ws.rate[c.index])));
  };
  const truth = solution(m, at(V0)).terminals.left.current + (Math.abs(Dj(V0 + 1e-3) - Dj(V0 - 1e-3)) / 2e-3) * A * 2 * Math.PI * f;
  const r = advance(m, at(V0), (t) => volts(V0 + A * Math.sin(2 * Math.PI * f * t)), { t1: 4 * T });
  const I = accept(r).terminals.left.current;
  // (the default rtol = 1e-3 promise is 3× = 3e-3; measured 2.72e-3, currentPromise 2.986×, in 6,245
  // factorizations — still 40× tighter than the 12% hidden-floor bug this guards)
  assert.ok(Math.abs(I / truth - 1) < 3e-3, `I_left ${I} against ${truth}`);
});
