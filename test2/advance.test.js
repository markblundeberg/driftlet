import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { storagePlan } from '../src2/storage.js';
import { sample } from '../src2/step-newton.js';
import { stepEquation } from '../src2/step-equation.js';
import { affine, evaluate } from '../src2/assemble.js';
import { EPS0, FARADAY as F } from '../src2/constants.js';
import { chargedWell, diode, isomers, perCm3, resistor, salt, si } from './slice-fixtures.js';
import { pore } from './port-fixtures.js';

const volts = (left, right) => ({ V: { left, right } });
const zero = volts(0, 0);
const near = (a, b, tolerance, name) => assert.ok(Math.abs(a - b) <= tolerance, `${name}: ${a} vs ${b}, tolerance ${tolerance}`);
function accepted(result) {
  assert.ok(result.ok, result.reason);
  return result.state;
}
const at = (m, state, drive, options) => accepted(advance(m, state, drive, options));
const initial = (m, drive = zero) => at(m, null, drive, { t1: 0 });

function oxide(C = 0.01) {
  const def = isomers({ L: 1e-8, V: 0 });
  def.materials.film.epsr = 4;
  def.bulkReactions = [];
  def.contacts.left.phi = { type: 'capacitive', C };
  def.grid = { minCells: 8 };
  return def;
}

test('finite changes retain sub-ulp ideal storage and plate displacement', () => {
  const m = compile(oxide());
  const s = initial(m, volts(0.1, 0)), x = sample(m), y = sample(m);
  x.u.set(s.u); x.uLo.set(s.uLo); x.V.set(s.driveSample);
  y.u.set(x.u); y.uLo.set(x.uLo); y.V.set(x.V);
  const st = m.layout.stores.find((st) => st.row >= 0 && st.row < m.layout.n);
  const ps = m.layout.slotOf.get('phi@0'), ds = 1e-18;
  y.uLo[st.row] += ds;
  y.uLo[ps] += ds;
  for (const z of [x, y]) evaluate(m, z.u, z.uLo, z.V, z.ws);
  const dS = new Float64Array(m.layout.stores.length), dQ = new Float64Array(2);
  storagePlan(m)(x, y, dS, dQ);
  assert.equal(x.ws.amount[st.index], y.ws.amount[st.index]);
  const expected = x.ws.amount[st.index] * Math.expm1(y.uLo[st.row] - x.uLo[st.row]);
  near(dS[st.index], expected, Math.abs(expected) * 1e-14, 'sub-ulp store change');
  near(dQ[0] * F, -0.01 * m.VT * (y.uLo[ps] - x.uLo[ps]), 1e-37, 'sub-ulp plate change');
});

test('cold voltage over a capacitor and dielectric starts with both plates charged', () => {
  const C = 0.01, m = compile(oxide(C)), V = volts(0.1, 0);
  const cold = initial(m, V), previous = solution(m, cold);
  const ceq = 1 / (1 / C + 1e-8 / (4 * EPS0)), q = ceq * 0.1;
  near(previous.terminals.left.charge, q, 1e-16, 'initial left charge');
  near(previous.terminals.right.charge, -q, 1e-16, 'initial right charge');
  const first = at(m, cold, V, { t1: 1e-12, step: 1e-12 });
  for (const term of Object.values(first.terminals)) near(term.current, 0, 1e-4, 'no cold-start impulse');
  const jump = at(m, cold, volts(0.2, 0), { t1: 1e-12, step: 1e-12 });
  near(jump.impulses[0].terminals.left.charge, q, 1e-16, 'physical first impulse');
  near(jump.impulses[0].terminals.right.charge, -q, 1e-16, 'opposing first impulse');
  for (const term of Object.values(jump.terminals)) near(term.current, 0, 1e-4, 'regular current after the jump');
  const after = at(m, jump, volts(0.2, 0), { t1: 2e-12, step: 1e-12 });
  for (const term of Object.values(after.terminals)) near(term.current, 0, 1e-4, 'no recycled jump in BDF2');
});

test('held half cells, displacement and free charge close Kirchhoff each step', () => {
  const def = resistor({ V: 0 });
  def.grid = { minCells: 9 };
  def.contacts.left.phi = { type: 'capacitive', C: 0.02 };
  def.contacts.left.zeroCharge = 0.2;
  const m = compile(def);
  const drive = (t) => volts(0.002 * Math.sin(t / 1e-11), 0);
  const q = (x) => {
    const s = solution(m, x);
    let bulk = 0;
    for (const st of m.layout.stores) {
      if (st.row < 0) continue;
      const v = st.charge * s.workspace.amount[st.index] * F;
      bulk += v;
    }
    const plates = s.terminals.left.charge + s.terminals.right.charge;
    return { bulk, plates };
  };
  for (const method of ['be', 'bdf2']) {
    let state = initial(m, drive), prev = q(state), older = prev;
    for (let k = 1; k <= 12; k++) {
      const dt = 2e-12;
      state = at(m, state, drive, { method, t1: k * dt, step: dt });
      // (the step's charge ledger: its storage changes over h by the time formula, as its rows read them)
      const curr = q(state), L = state.terminals.left.ledger, R = state.terminals.right.ledger;
      const b = method === 'bdf2' && k > 1 ? 0.5 : 0;
      const change = (name) => (1 + b) * (curr[name] - prev[name]) - b * (prev[name] - older[name]);
      const absolute = 2e-13;
      near((L.current + R.current) * dt, 0, absolute, 'total current');
      near((L.displacement + R.displacement) * dt, change('plates'), absolute, 'plate current');
      near((L.conduction + R.conduction) * dt, change('bulk'), absolute, 'supplied charge');
      near(curr.bulk + curr.plates, prev.bulk + prev.plates, absolute, 'Gauss ledger');
      older = prev;
      prev = curr;
    }
  }
});

test('closed isomers conserve at each step, relax analytically and dissipate under BE', () => {
  const cA = 1, cB = 0.5, length = 1e-6, muB = -2000, kf = 10, V = volts(0, 0.1);
  const m = compile(isomers({ cA, cB, L: length, muB, kf }));
  const K = Math.exp(-muB / m.RT), kb = kf / K, equilibrium = (cA + cB) / (1 + K);
  const total = (cA + cB) * length;
  const energy = (s) => {
    let result = 0;
    for (const st of m.layout.stores) {
      const amount = s.workspace.amount[st.index];
      const mu = m.spec.materials[0].mu0[st.species];
      result += amount * (mu + m.RT * (Math.log(amount / st.params[0]) - 1));
    }
    for (const c of m.layout.channels) {
      if (c.carries !== 'charge') continue;
      const q = s.workspace.rate[c.index];
      result += m.RT * q * q / (2 * c.params[0]);
    }
    return result;
  };
  for (const method of ['be', 'bdf2']) {
    let state = initial(m, V), prev = energy(solution(m, state));
    const steps = 128, t1 = 0.05, dt = t1 / steps;
    for (let k = 1; k <= steps; k++) {
      state = at(m, state, V, { t1: k * dt, step: dt, method });
      const s = solution(m, state), e = energy(s);
      near(s.amounts[0] + s.amounts[1], total, 64 * Number.EPSILON * total, 'isomer total');
      if (method === 'be') assert.ok(e < prev, `free energy rose at t=${state.time}`);
      prev = e;
    }
    const [a] = solution(m, state).amounts;
    const expected = equilibrium + (cA - equilibrium) * Math.exp(-(kf + kb) * t1);
    near(a / length, expected, method === 'be' ? 9e-4 : 9e-6, 'first-order reversible relaxation');
  }
});

test('constant equilibrium is fixed by both time formulas', () => {
  const m = compile(salt({ V: 0.01, grid: { hmin: 1e-9, hmax: 20e-9 } }));
  const V = volts(0, 0.01), s = accepted(solve(m, null, V));
  for (const method of ['be', 'bdf2']) {
    const y = at(m, s, V, { method, t1: 1e-6, step: 1e-7 });
    for (let r = 0; r < s.u.length; r++) {
      near((y.u[r] - s.u[r]) + (y.uLo[r] - s.uLo[r]), 0, 1e-13, m.layout.keys[r]);
    }
    for (const term of Object.values(y.terminals)) near(term.current, 0, 1e-8, 'current at equilibrium');
  }
});

test('mirror and species/reaction permutation reproduce the trajectory', () => {
  const def = isomers({ V: 0 });
  const mat = def.materials.film;
  mat.species.C = { D: 2e-9, mu0: 1400, cRef: 1000 };
  def.species.push({ name: 'C', z: 0 });
  def.bulkReactions.push({ equation: 'B = C', kf: { film: 1 } });
  def.regions = [
    { ...def.regions[0], length: 3e-7, c0: { A: 1, B: 0.5, C: 0.31 }, grid: { minCells: 4 } },
    { ...def.regions[0], length: 7e-7, c0: { A: 0.6, B: 0.7, C: 0.22 }, grid: { minCells: 5 } },
  ];
  def.contacts.left.phi = { type: 'capacitive', C: 0.03 };
  const mirrored = structuredClone(def);
  mirrored.species.reverse();
  mirrored.bulkReactions.reverse();
  mirrored.regions.reverse();
  mirrored.contacts = { left: def.contacts.right, right: def.contacts.left };
  const m = compile(def), n = compile(mirrored);
  let a = initial(m), b = initial(n), time = 0;
  for (let k = 0; k < 12; k++) {
    const dt = k % 2 ? 7e-5 : 4e-5;
    time += dt;
    const v = (t) => 0.2 * Math.sin(500 * t);
    a = at(m, a, (t) => volts(0, v(t)), { t1: time, step: dt });
    b = at(n, b, (t) => volts(v(t), 0), { t1: time, step: dt });
    const x = solution(m, a), y = solution(n, b);
    near(x.terminals.left.current, y.terminals.right.current, 1e-10, 'mirror current');
    near(x.terminals.right.current, y.terminals.left.current, 1e-10, 'mirror current');
    for (let j = 0; j < x.phi.length; j++) {
      const i = x.phi.length - 1 - j;
      near(x.phi[j], y.phi[i], 2e-13, 'mirror potential');
      for (const name of ['A', 'B', 'C']) near(x.mu[name][j], y.mu[name][i], 2e-8, `mirror ${name} level`);
    }
  }
});

test('adaptive steps reject inaccurate trials and preserve accepted history across a kink', () => {
  const m = compile(oxide()), C = 1 / (1 / 0.01 + 1e-8 / (4 * EPS0));
  const edge = 1e-6, drive = (t) => volts(t <= edge ? 1e5 * t : 0.1 - 3e4 * (t - edge), 0);
  const result = advance(m, null, drive, { t1: 2e-6, breakpoints: [edge] });
  const end = accepted(result);
  assert.equal(result.diagnostics.be, 2);
  near(end.terminals.left.current, -C * 3e4, 1e-8, 'post-kink slope');
  const chemistry = compile(isomers({ V: 0 }));
  const start = initial(chemistry);
  const before = structuredClone(start);
  const r = advance(chemistry, start, zero, { t1: 0.1, initialStep: 0.1, rtol: 3e-6 });
  const s = accepted(r);
  assert.ok(r.diagnostics.rejected > 0, 'large initial step must be rejected');
  assert.ok(r.diagnostics.bdf2 > 0, 'BDF2 after startup');
  const [amount] = solution(chemistry, s).amounts;
  const K = Math.exp(2000 / chemistry.RT), a = 1.5 / (1 + K);
  near(amount / 1e-6, a + (1 - a) * Math.exp(-1 - 1 / K), 1e-4, 'adaptive analytic answer');
  assert.deepEqual(start, before);
  const rejected = advance(chemistry, start, zero, { t1: 0.1, rtol: 1e-12, maxAttempts: 1 });
  assert.equal(rejected.ok, false);
  assert.equal(rejected.state, undefined);
  assert.deepEqual(start, before);
});

test('small blocking-cell voltage step follows the Stern and diffuse-layer RC time', (t) => {
  const length = 1e-6, C = 0.2, V = 1e-4, D = 1e-9, eps = 78.4 * EPS0;
  for (const factor of [1, 0.5]) {
    const m = compile(salt({ V: 0, L: length, C, grid: { hmin: factor * 1e-9, hmax: factor * 20e-9 } }));
    const debye = Math.sqrt(eps * m.RT / (2 * F * F));
    const cdl = 1 / (1 / C + debye / eps);
    const sigma = 2 * F * F * D / m.RT;
    const tau = length * cdl / (2 * sigma);
    const step = tau / 48, start = initial(m);
    const charged = (x) => solution(m, x).terminals.right.charge;
    const qInf = charged(accepted(solve(m, null, volts(0, V))));
    const qGeometric = V / (2 / C + length / eps);
    const y = at(m, start, volts(0, V), { method: 'bdf2', t1: tau, step });
    const fraction = (charged(y) - qGeometric) / (qInf - qGeometric);
    const measured = -tau / Math.log1p(-fraction);
    near(qInf, V * cdl / 2, 0.005 * V * cdl / 2, 'series capacitance');
    near(measured, tau, 0.04 * tau, 'charging time');
    for (const a of solution(m, y).amounts) near(a, length, 64 * Number.EPSILON * length, 'independent ion inventory');
    t.diagnostic(`hmin=${factor} nm, λD=${debye}, R=${length / sigma}, Ccell=${cdl / 2}, τRC=${tau}, measured=${measured}, qInf=${qInf}`);
  }
});

test('resistor voltage step has the ohmic current and the geometric displacement impulse', (t) => {
  const ND = perCm3(1e16), length = 1e-6, eps = si.epsr * EPS0, V = 0.01;
  const def = resistor({ ND, L: length, V: 0 });
  def.grid = { minCells: 12 };
  const m = compile(def), start = initial(m);
  const sigma = F * F * si.Dn * ND / m.RT, tau = eps / sigma;
  const first = at(m, start, volts(0, V), { t1: tau, step: tau });
  const next = at(m, first, volts(0, V), { t1: 2 * tau, step: tau });
  const dc = sigma * V / length;
  near(first.terminals.right.conduction, dc, dc * 1e-11, 'uniform ohmic current');
  near(first.impulses[0].terminals.right.displacement, eps * V / length, eps * V / length * 1e-10, 'geometric impulse');
  near(next.terminals.right.current, dc, dc * 1e-11, 'current after dielectric relaxation time');

  // A seeded sinusoidal perturbation independently exercises dielectric relaxation.
  // The linearized finite-volume rate on this uniform grid is σ/ε + D·4 sin²(π/2N)/h².
  const amplitude = 1e-5, mode = (x) => Math.sin(Math.PI * x / length);
  const perturbed = compile(def, {
    records(records, spec) {
      const { grid } = spec;
      for (const rec of records) for (const st of rec.stores) {
        if (st.of === 'species') st.seed = st.measure * ND * (1 + amplitude * mode(grid.x[st.box]));
      }
      return records;
    },
  });
  const p0 = initial(perturbed), p1 = at(perturbed, p0, zero, { t1: tau, step: tau / 80 });
  const h = length / 12, s = Math.sin(Math.PI / 24);
  const decay = Math.exp(-1 - tau * si.Dn * 4 * s * s / (h * h));
  const mid = perturbed.layout.stores.find((st) => st.row >= 0 && st.box === 6);
  const measured = (solution(perturbed, p1).workspace.amount[mid.index] / (mid.measure * ND) - 1) / amplitude;
  near(measured, decay, 1e-4, 'dielectric plus diffusion decay');
  t.diagnostic(`σ=${sigma}, ε/σ=${tau}, I=${dc}, mode decay=${measured} vs ${decay}`);
});

test('diode forward-bias transient reaches the independent steady solution', (t) => {
  const def = diode();
  def.grid = { minCells: 12 };
  const m = compile(def);
  const start = accepted(solve(m, null, zero)), bias = volts(0.3, 0);
  const transient = at(m, start, bias, { t1: 1e-7, step: 1e-9 });
  const steady = accepted(solve(m, null, bias));
  const target = solution(m, steady);
  const computed = solution(m, transient);
  for (let k = 0; k < target.phi.length; k++) near(computed.phi[k], target.phi[k], 1e-9, 'steady potential');
  for (const name of ['left', 'right']) {
    near(computed.terminals[name].current, target.terminals[name].current, 1e-8, 'steady terminal current');
  }
  t.diagnostic(`Ileft at 100 ns = ${computed.terminals.left.current} vs steady ${target.terminals.left.current}`);
});

test('smooth diode ramp gives BE and BDF2 order in state, both contact currents and face flux', (t) => {
  const def = diode();
  def.grid = { minCells: 8 };
  const m = compile(def), t1 = 3e-9;
  const drive = (t) => {
    const s = t / t1;
    return volts(0.08 + 0.11 * s + 0.07 * s * s, 0);
  };
  const start = accepted(solve(m, null, drive(0)));
  // (each species' face flux, the multiplier's value or a shared tie's step reading: solution().faces)
  const fluxes = (s) => solution(m, s).faces.filter((f) => f.kind === 'flux').map((f) => f.value * F);
  const run = (method, n) => {
    const s = at(m, start, drive, { t1, step: t1 / n, method });
    return [s.u, s.terminals.left.current, s.terminals.right.current, ...fluxes(s)];
  };
  const reference = run('bdf2', 1536);
  for (const [method, expected] of [['be', 1], ['bdf2', 2]]) {
    const errors = [];
    for (const n of [24, 48, 96]) {
      const [u, ...currents] = run(method, n);
      errors.push([u.reduce((max, v, k) => m.layout.rowKind[k] === 'algebraic' ? max : Math.max(max, Math.abs(v - reference[0][k])), 0),
        ...currents.map((value, k) => Math.abs(value - reference[k + 1]))]);
    }
    const orders = errors.slice(1).map((e, n) => e.map((value, k) => Math.log2(errors[n][k] / value)));
    t.diagnostic(`${method} errors [state, left, right, e-face, h-face] ${JSON.stringify(errors)} orders ${JSON.stringify(orders)}`);
    for (const order of orders[1]) near(order, expected, 0.25, method);
  }
});

test('variable-step BDF2 matches the unequal-step recurrence in amount', () => {
  const m = compile(isomers({ muB: 0, V: 0 }));
  let state = initial(m), previous = 0.25, older = 0, last = 0, time = 0;
  for (const h of [0.002, 0.004, 0.001, 0.0015, 0.002]) {
    const ratio = last ? h / last : 0;
    const a = 1 + ratio / (1 + ratio), b = ratio * ratio / (1 + ratio);
    const expected = ((a + b) * previous - b * older) / (a + 20 * h);
    time += h;
    const r = advance(m, state, zero, { t1: time, step: h });
    state = accepted(r);
    assert.equal(r.diagnostics.bdf2, Number(last > 0));
    near(solution(m, state).amounts[0] / 1e-6 - 0.75, expected, 2e-14, 'variable-step BDF2 recurrence');
    older = previous;
    previous = expected;
    last = h;
  }
});

test('BE dissipates ionic and electric free energy through the discrete energy identity', () => {
  const m = compile(salt({ V: 0, grid: { hmin: 1e-9, hmax: 30e-9 } }));
  const charged = accepted(solve(m, null, volts(0, 0.025)));
  const dt = 3e-7, eps = 78.4 * EPS0, C = 0.2;
  const ions = m.layout.stores.filter((st) => st.row >= 0);
  const plates = m.layout.stores.filter((st) => st.terminal >= 0);
  const channels = m.layout.channels.filter((c) => c.carries === 'species');
  function parts(state) {
    const s = solution(m, state), { amount, rate, acc } = s.workspace;
    let ideal = 0, field = 0, stern = 0, dissipation = 0;
    for (const st of ions) {
      const n = amount[st.index];
      ideal += m.RT * (n * Math.log(n / st.measure) - n + st.measure);
    }
    for (let g = 0; g < s.phi.length - 1; g++) {
      const dv = s.phi[g + 1] - s.phi[g];
      field += eps * dv * dv / (2 * (s.x[g + 1] - s.x[g]));
    }
    for (const st of plates) {
      const q = F * amount[st.index];
      stern += q * q / (2 * C);
    }
    for (const c of channels) dissipation += m.RT * rate[c.index] * affine(c.A, state.u, state.uLo, state.driveSample, acc);
    return { s, amount, energy: ideal + field + stern, dissipation };
  }
  function bregman(old, next) {
    let value = 0;
    for (const st of ions) {
      const n = next.amount[st.index], d = (old.amount[st.index] - n) / n;
      value += m.RT * n * ((1 + d) * Math.log1p(d) - d);
    }
    for (let g = 0; g < next.s.phi.length - 1; g++) {
      const dv = (old.s.phi[g + 1] - next.s.phi[g + 1]) - (old.s.phi[g] - next.s.phi[g]);
      value += eps * dv * dv / (2 * (next.s.x[g + 1] - next.s.x[g]));
    }
    for (const st of plates) {
      const dq = F * (old.amount[st.index] - next.amount[st.index]);
      value += dq * dq / (2 * C);
    }
    return value;
  }
  let x = charged, prev;
  for (let k = 1; k <= 12; k++) {
    x = at(m, x, zero, { t1: k * dt, step: dt, method: 'be' });
    if (!prev) {
      const { u, uLo, V } = x.history.previous;
      prev = parts({ u, uLo, driveSample: V });
    }
    const cur = parts(x);
    const drop = prev.energy - cur.energy, remainder = bregman(prev, cur);
    assert.ok(drop > 0 && cur.dissipation >= 0 && remainder >= 0);
    near(drop, x.lastStep * cur.dissipation + remainder, 1e-10 * drop, 'BE energy balance');
    prev = cur;
  }
});

test('BDF2 can increase ordinary free energy on an individual unforced step', () => {
  const m = compile(isomers({ muB: 0, V: 0 }));
  let state = initial(m);
  let previous = 0, previousX = 0.25, previousG = Infinity;
  const h = 0.05; // (k_f+k_b)h = 1; the exact BDF2 recurrence rises on step six
  for (let k = 1; k <= 6; k++) {
    state = at(m, state, zero, { t1: k * h, step: h });
    const a = solution(m, state).amounts[0] / 1e-6;
    const b = 1.5 - a;
    const energy = a * Math.log(a / 0.75) + b * Math.log(b / 0.75);
    if (k === 6) assert.ok(energy > previous);
    const x = a - 0.75, gap = 2 * x - previousX;
    const G = (x * x + gap * gap) / 2;
    assert.ok(G < previousG, 'Dahlquist two-level norm');
    previous = energy;
    previousX = x;
    previousG = G;
  }
  const settled = accepted(solve(m, state, zero));
  assert.equal(settled.time, state.time);
  assert.equal(settled.history, undefined);
});

test('initialization and continued steps return independent state and history buffers', () => {
  const m = compile(isomers({ V: 0 }));
  const s = at(m, null, zero, { t1: 0.001, step: 0.0005 });
  const before = structuredClone(s);
  const query = at(m, s, zero, { t1: s.time });
  assert.deepEqual(query, s);
  query.history.previous.u[0] += 1;
  query.terminals.left.current = 123;
  assert.deepEqual(s, before);
  const result = advance(m, s, zero, { t1: 0.0015, step: 0.0005 });
  const resumed = accepted(result);
  assert.equal(result.diagnostics.bdf2, 1);
  resumed.history.previous.u[0] += 1;
  assert.deepEqual(s, before);
});

test('the BDF2 pencil differentiates the physical step residual and leaves the tie rows algebraic', () => {
  const def = diode();
  def.grid = { minCells: 3 };
  const m = compile(def), L = m.layout;
  const drive = (t) => volts(0.01 + 2e6 * t, 0);
  const first = accepted(solve(m, null, drive(0)));
  const prev = at(m, first, drive, { t1: 2e-10, step: 2e-10 });
  const end = at(m, prev, drive, { t1: 5e-10, step: 3e-10 });
  function point(s) {
    const x = sample(m);
    x.u.set(s.u); x.uLo.set(s.uLo); x.V.set(s.driveSample);
    evaluate(m, x.u, x.uLo, x.V, x.ws);
    return x;
  }
  const older = point(first), old = point(prev), x = point(end);
  const equation = stepEquation(m, m.drive(), storagePlan(m), {}, {});
  const h = 3e-10, r = 1.5, a = (1 + 2 * r) / (1 + r), b = r * r / (1 + r);
  equation.use(old, older, h, h / r);
  const op = equation.bind(x);
  const direction = new Float64Array(L.n), action = new Float64Array(L.n);
  const plus = point(end), minus = point(end), eps = 1e-5;
  for (let col = 0; col < L.n; col++) {
    // Multiplier corrections have flux or displacement units. Rescale the latter
    // so the independent difference stays clear of Gauss assembly round-off.
    const unit = L.keys[col].endsWith(':D') ? 1e-8 : 1;
    direction[col] = unit;
    op.apply(direction, action);
    direction[col] = 0;
    plus.u[col] += eps * unit;
    minus.u[col] -= eps * unit;
    for (const q of [plus, minus]) evaluate(m, q.u, q.uLo, q.V, q.ws);
    const direct = (ws, i) => L.rowKind[i] === 'balance' ?
      a * ws.S[i] - (1 + r) * old.ws.S[i] + b * older.ws.S[i] + h * ws.F[i] : ws.F[i];
    for (let row = 0; row < L.n; row++) {
      const expected = (direct(plus.ws, row) - direct(minus.ws, row)) / (2 * eps);
      const delta = Math.abs(action[row] - expected);
      assert.ok(delta <= 3e-7 * Math.abs(action[row]) + 1e-16, `${L.keys[row]}, ${L.keys[col]}: ${action[row]} vs ${expected}`);
    }
    plus.u[col] = minus.u[col] = x.u[col];
  }
});

test('mirror symmetry holds through resistor, diode and blocking salt transients', () => {
  const fixtures = [
    [resistor({ V: 0 }), 5e-13, 0.001],
    [diode(), 1e-10, 0.012],
    [salt({ V: 0, grid: { hmin: 1e-9, hmax: 20e-9 } }), 2e-8, 0.001],
  ];
  for (const [def, h, amplitude] of fixtures) {
    const opposite = structuredClone(def);
    opposite.regions.reverse();
    opposite.species.reverse();
    opposite.contacts = { left: def.contacts.right, right: def.contacts.left };
    const m = compile(def), n = compile(opposite);
    let a = accepted(solve(m, null, zero)), b = accepted(solve(n, null, zero));
    for (let k = 1; k <= 5; k++) {
      const ramp = (t) => amplitude * Math.sin(t / (5 * h));
      a = at(m, a, (t) => volts(ramp(t), 0), { step: h, t1: k * h });
      b = at(n, b, (t) => volts(0, ramp(t)), { step: h, t1: k * h });
      const x = solution(m, a), y = solution(n, b);
      for (const [side, other] of [['left', 'right'], ['right', 'left']]) {
        const current = x.terminals[side].current;
        near(current, y.terminals[other].current, 1e-7 + 1e-8 * Math.abs(current), 'mirrored terminal');
      }
      for (let j = 0; j < x.phi.length; j++) {
        const i = x.phi.length - 1 - j;
        near(x.phi[j], y.phi[i], 1e-10, 'mirrored potential');
        for (const { name } of def.species) near(x.mu[name][j], y.mu[name][i], 1e-6, name);
      }
    }
  }
});

test('adaptive current comparison resolves round-off at a quiet pn junction', () => {
  // The oracle's transient after a zero-bias steady solve (003996), on the same mesh.
  const def = diode({ NA: perCm3(1e18), ND: perCm3(1e18), L: 1e-6, mirrored: true });
  def.grid = { hmin: 1e-9, hmax: 2e-8 };
  Object.assign(def.materials.Si, { epsr: 11.9 });
  def.materials.Si.species['e-'] = { D: 0.0038777999679653298, cRef: 46.495093880867714, mu0: 0 };
  def.materials.Si.species['h+'] = { D: 0.001163339990389599, cRef: 17.269606298608004, mu0: 108063.57197810723 };
  const m = compile(def), x = accepted(solve(m, null, zero));
  const y = at(m, x, zero, { t1: 1e-9 });
  for (let k = 0; k < x.u.length; k++) {
    if (m.layout.rowKind[k] !== 'algebraic') near((y.u[k] - x.u[k]) + (y.uLo[k] - x.uLo[k]), 0, 1e-12, 'unchanged level');
  }
  for (const t of Object.values(y.terminals)) {
    assert.ok(t.currentResolution > 0 && Number.isFinite(t.currentResolution));
    near(t.current, 0, Math.min(1e-6, t.currentResolution), 'quiet terminal within numerical resolution');
  }
});

// Time-shift invariance. A history-free start late on the clock (a state passed in without
// history, or the first step after a breakpoint or a jump) took steps measured against t itself:
// a MOS capacitor's femtosecond start is below the clock's resolution by t = 1 s, and every such
// call failed "step size underflows". The branch review's hold after a ramp with a breakpoint at
// its end, 2.0/branch-review. Steps now run on the offset from the segment's origin.
test('the same step response from t = 0 and from late on the clock, to the bit', async () => {
  const { mos } = await import('./stability-fixtures.js');
  const model = compile(mos(0.8)), s = solve(model, null, { V: { left: 0, right: 0.8 } });
  assert.ok(s.ok, s.reason);
  const run = (T, V) => advance(model, { ...s.state, time: T }, { V: { left: 0, right: V } }, { t1: T + 1 });
  for (const V of [0.8, 0.9]) {   // a hold, and a jump at t0
    const base = run(0, V);
    assert.ok(base.ok, base.reason);
    for (const T of [600, 1e8]) {
      const a = run(T, V);
      assert.ok(a.ok, `V = ${V}, t0 = ${T}: ${a.reason}`);
      assert.equal(a.state.time, T + 1);
      assert.deepEqual(a.state.u, base.state.u);
      assert.equal(a.state.terminals.right.current, base.state.terminals.right.current);
      assert.equal(a.diagnostics.accepted, base.diagnostics.accepted);
    }
  }
  // a ramp with a breakpoint at its end, then a hold from the breakpoint: the review's case
  const ramp = (t) => ({ V: { left: 0, right: 0.8 + 0.1 * Math.min(1, (t - 600) / 10) } });
  const r = advance(model, { ...s.state, time: 600 }, ramp, { t1: 610, breakpoints: [610] });
  assert.ok(r.ok, r.reason);
  const h = advance(model, r.state, { V: { left: 0, right: 0.9 } }, { t1: 620, breakpoints: [610] });
  assert.ok(h.ok, h.reason);
  assert.equal(h.state.time, 620);
});

// What rtol promises (advance.js's head): the error at the end of a call, not per step. The charged
// well (bench2's: three leads behind two barriers 12 RT high, stepped 0.2 → 0.21 V, its current
// falling from 70 to 4.7 A/m² over 1 µs) is the measured set's worst under the per-step control,
// its current 14 times rtol off at rtol 1e-4 (65 at 1e-6). The truth shares nothing with the
// adaptive control: fixed BDF2 steps on a doubling grid ([0, T0] in M steps of T0/M, then each
// [T, 2T] in M steps of T/M, T0 = 1e-6·2^−24 s), at M = 32, 64 and 128, Richardson-extrapolated.
test('the charged well\'s current at rtol 1e-4 is within 3·rtol of a fixed-step Richardson reference at the end, where the per-step control was 14× off', () => {
  const m = compile(chargedWell(12)), s = solve(m, null, volts(0, 0.2)), c = volts(0, 0.21), span = 1e-6;
  assert.ok(s.ok, s.reason);
  const fixedGrid = (M) => {
    let st = { ...s.state, time: 0 }, T = span * Math.pow(2, -24), h = T / M;
    const run = (t1) => { st = at(m, st, c, { t1, step: h }); };
    run(T);
    while (st.time < span) { run(2 * T); T *= 2; h = T / M; }
    return st.terminals.right.current;
  };
  const [i32, i64, i128] = [32, 64, 128].map(fixedGrid), rich = (a, b) => b + (b - a) / 3;
  const truth = rich(i64, i128), rtol = 1e-4;
  // (second order: successive differences in the ratio 4, and the extrapolation settled to a tenth of what's judged)
  near((i64 - i32) / (i128 - i64), 4, 0.05, 'the grid\'s order');
  assert.ok(Math.abs(truth - rich(i32, i64)) < 0.1 * rtol * Math.abs(truth), `the reference settled: ${Math.abs(truth - rich(i32, i64))}`);
  // ('local' under step doubling, the control before 2.0's, was 14× off; under Milne's estimate, the
  // default since, 'local' came to 1.49×: its estimate, the predictor's error, is 11/9 of the corrector's
  // at equal steps, and here overkeeps. The global control's promise is what the default must keep.)
  for (const [errorControl, within, errorEstimate] of [['global', true, undefined], ['local', false, 'halves']]) {
    const I = at(m, { ...s.state, time: 0 }, c, { t1: span, rtol, errorControl, ...(errorEstimate && { errorEstimate }) }).terminals.right;
    const ratio = Math.abs(I.current - truth) / (rtol * Math.abs(truth) + 1e-10 + I.currentResolution);
    assert.equal(ratio <= 3, within, `${errorControl}: ${ratio.toFixed(2)} times its promise (${I.current} against ${truth})`);
  }
});

// A voltage jump on a diode keeps every stored amount, so the charge it moves is the geometric
// capacitor's alone, ε·ΔV/L, whatever its size. Its projection's Newton started from the state
// before the jump, where each contact box's carriers sit e^{±ΔV/V_T} from their held levels, and
// moved at most 10 RT an iteration in the potentials, which a large step moves together: 0.2 →
// −2 V (85 RT) exceeded its 24 iterations, and −20 V overflowed the first assembly. Now the box's
// φ̂ starts moved with its held levels and the cap is on what the step moves in the laws' stores.
test('a diode takes a reverse jump of any size: the geometric impulse, its stored amounts kept', () => {
  const eps = si.epsr * EPS0, length = 4e-6;
  for (const [V0, V1] of [[0.2, -2], [0.2, -20], [0.2, -50], [-5, 0.6], [0.2, 0.8]]) {
    const m = compile(diode({ Va: V0 })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    // (one step of 1e-30 s after it: the state at the jump, t = 0⁺)
    const a = advance(m, { ...s.state, time: 0 }, { V: { left: V1 } }, { t1: 1e-30, step: 1e-30 });
    assert.ok(a.ok, `${V0} → ${V1} V: ${a.reason}`);
    const q = a.state.impulses[0].terminals.left, geo = (eps * (V1 - V0)) / length;
    near(q.displacement, geo, 1e-12 * Math.abs(geo), `${V0} → ${V1} V: the geometric impulse`);
    near(q.storage, 0, 1e-12 * Math.abs(geo), `${V0} → ${V1} V: no stored charge crosses`);
    // every amount the projection keeps (each node's carriers; a held box's float), as it was
    const before = sample(m), after = sample(m), L = m.layout;
    evaluate(m, s.state.u, s.state.uLo, s.state.driveSample, before.ws);
    evaluate(m, a.state.u, a.state.uLo, a.state.driveSample, after.ws);
    for (const st of L.stores) if (st.row >= 0 && st.row < L.n) near(after.ws.amount[st.index], before.ws.amount[st.index], 1e-13 * before.ws.amount[st.index], `${V0} → ${V1} V: store ${st.index} kept`);
  }
  // where its Newton can't (held here to 1 iteration), the refusal says what to do instead
  const m = compile(diode({ Va: 0.2 })), s = solve(m, null);
  const r = advance(m, { ...s.state, time: 0 }, { V: { left: -2 } }, { t1: 1e-30, step: 1e-30, maxIterations: 1 });
  assert.ok(!r.ok && /^the voltage jump at t=0: Newton exceeded 1 iterations .*: ramp the drive over a short time instead, or raise maxIterations\)$/.test(r.reason), r.reason);
});

// A capacitor's charge from rest has no amount of its own to be rtol of. The double-layer pore (a
// port's capacitive window along 10 µm of 100 mM NaCl, 200 nm cells), stepped 10 mV: its charge at
// the mouth sat at 1.5e-20 mol/m² of Newton's resolution, 3e-13 RT across its capacity, against rtol
// of a charge of 1e-19, and every step size was refused (ratio 200; the ports review, finding 4). A
// signed store is now judged against the potentials' tolerance across its capacity too. The truth:
// fixed steps of 1e-8 and 5e-9 s, Richardson-extrapolated, and that against the review's mpmath
// Talbot inversion of de Levie's κγ·tanh(γL)·ΔV/s² at 1e-5 s, 0.0135795 C/m² (the grid's error 4e-5).
test('a double-layer pore stepped 10 mV: advance runs, its charge within 3·rtol of a fixed-step reference; the Fe pore starts cold', () => {
  const p = compile(pore({ grid: { hmin: 2e-7, hmax: 2e-7 } })), ps = solve(p, null), c = { V: { electrode: 0.01 } }, t1 = 1e-5;
  assert.ok(ps.ok, ps.reason);
  const charge = (o) => solution(p, at(p, ps.state, c, { t1, ...o })).terminals.electrode.charge;
  const [q1, q2] = [charge({ step: 1e-8 }), charge({ step: 5e-9 })], truth = q2 + (q2 - q1) / 3;
  near(truth, 0.0135795, 1e-4 * 0.0135795, 'the fixed-step reference against the Talbot inversion');
  for (const rtol of [1e-3, 1e-4]) near(charge({ rtol }), truth, 3 * rtol * truth, `adaptive, rtol ${rtol}`);
  // (the ports review's finding 6: cold, at a held V, refused at 9.9e-9 s on the same ratio)
  const fe = pore({ grid: { hmin: 2e-7, hmax: 2e-7 }, extra: [['Fe3+', 3, 10], ['Fe2+', 2, 10]], terminal: 'e-', V: 0.02, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] });
  fe.materials.water.species['Fe3+'].D = 6e-10; fe.materials.water.species['Fe2+'].D = 7e-10;
  const m = compile(fe), a = advance(m, null, { V: { electrode: 0.02 } }, { t1: 1e-2 });
  assert.ok(a.ok, a.reason);
});

// A limit that was written here (advance.js's head, before the held-current promise): a current set
// by a potential drop far below the potentials' tolerance. The diode's reverse step, 1e-10 s on: its
// current is the depletion layer's recharge through the neutral p side, whose majority level drops
// 1.5e-7 RT; BDF2's phase error down that decay summed to 7% at rtol 1e-4, and nothing was said. Now
// the carried estimate sees it and the call reruns with steps that follow the current's e-fold time
// (the precise check, against the design study's three references: advance-current.test.js). The
// truth here: steps capped at 1e-13 s, and at 5e-14 s to show it settled.
test('the limit lifted: the reverse diode\'s current 1e-10 s after its step is within its promise, the call rerun on its estimate', () => {
  const m = compile(diode({ Va: -1 })), s = solve(m, null), c = { V: { left: -1.1 } }, t1 = 1e-7 * Math.pow(2, -10);
  assert.ok(s.ok, s.reason);
  const run = (o) => accepted(advance(m, { ...s.state, time: 0 }, c, { t1, rtol: 1e-3, ...o }));
  const [capped, finer] = [run({ maxStep: 1e-13 }), run({ maxStep: 5e-14 })].map((x) => x.terminals.left.current);
  near(capped, finer, 3e-3 * Math.abs(finer), 'the capped runs settled');
  const r = advance(m, { ...s.state, time: 0 }, c, { t1, rtol: 1e-3 }), y = accepted(r).terminals.left;
  assert.ok(r.diagnostics.rerun?.first.currentPromise.ratio > 10, 'the first run\'s estimate was over the promise');
  near(y.current, finer, 3 * (1e-3 * Math.abs(finer) + 1e-10 + y.currentResolution) + 2e-3 * Math.abs(finer), 'the rerun within its promise of the capped truth');
});

// A strictly neutral (ε = 0) semiconductor: each node's Gauss row is its own closed charge cluster,
// replaced by its charge continuity in the jump's projection (clusters.js). A fixed charge, which has
// no inputs and never changes, had counted as an unkept store that frees its cluster: every doped
// node's cluster was open, its Gauss row kept beside amounts that already fix its charge, and every
// jump and cold start was refused, "singular Schur complement" (the 2C builder's p slab with
// selective contacts, lit or dark). Truth: the jump keeps every amount, and ramps of 1e-10 and 1e-11 s
// converge on its state linearly in their duration (at 1e-8 s).
test('an ε = 0 p slab with selective contacts takes a voltage jump: its amounts kept, and fast ramps converge on its state', () => {
  const T = 298.15, RT = 8.31446261815324 * T, NA = 1e-2, d = 50e-6;
  const hold = (name) => ({ terminal: name, species: { [name]: { type: 'equilibrium' } }, phi: 'bulk' });
  const m = compile({ T, species: [{ name: 'e-', z: -1, cRef: 1 }, { name: 'h+', z: 1, cRef: 1 }],
    materials: { abs: { epsr: 0, species: { 'e-': { D: 1e-3, mu0: 0 }, 'h+': { D: 1e-3, mu0: 20 * RT } } } },
    regions: [{ name: 'abs', material: 'abs', length: d, fixedCharge: -F * NA, c0: { 'e-': 1e-6, 'h+': NA } }],
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { abs: 1 / (1e-6 * NA) } }],
    contacts: { left: { V: 0, ...hold('e-') }, right: { V: 0.02, ...hold('h+') } }, grid: { hmin: d / 400, hmax: d / 40, ratio: 1.1 } });
  const s = solve(m, null), L = m.layout, c = { V: { right: 0.04 } };
  assert.ok(s.ok, s.reason);
  const kick = at(m, s.state, c, { t1: 1e-30, step: 1e-30 }), before = sample(m), after = sample(m);
  evaluate(m, s.state.u, s.state.uLo, s.state.driveSample, before.ws);
  evaluate(m, kick.u, kick.uLo, kick.driveSample, after.ws);
  for (const st of L.stores) if (st.row >= 0 && st.row < L.n) near(after.ws.amount[st.index], before.ws.amount[st.index], 1e-13 * before.ws.amount[st.index], `${st.id} across the jump`);
  const dist = (x, y) => { let g = 0; for (let k = 0; k < L.n; k++) if (L.kind[k] === 'phi' || L.kind[k] === 'level') g = Math.max(g, Math.abs(x.u[k] + x.uLo[k] - y.u[k] - y.uLo[k])); return g; };
  const t1 = 1e-8, jumped = at(m, s.state, c, { t1, rtol: 1e-5 });
  const [g10, g11] = [1e-10, 1e-11].map((tr) => dist(at(m, s.state, (t) => ({ V: { right: 0.02 + 0.02 * Math.min(1, t / tr) } }), { t1, breakpoints: [tr], rtol: 1e-5 }), jumped));
  assert.ok(g10 < 3e-3 && g11 < 3e-4 && g10 / g11 > 5, `ramps converge on the jump: ${g10}, ${g11} RT`);
});

// A diffusion front's step count (the 2C builder's: X into 2 mm of water from 1 mM at the left, 1e5
// steps for 10 s at rtol 1e-7) is the controls' order, not a controller that won't grow: each step's
// local tolerance is κ·rtol (κ = √rtol under 'global'), BDF2's local error h³, so the steps go as
// rtol^(−1/2), and as rtol^(−1/3) under 'local'; rejections stay a few percent. (Under Milne's estimate,
// the default, 362, 1,270 and 4,326 steps at rtol 1e-3, 1e-4, 1e-5 for 1,674, 4,103 and 13,309
// factorizations; step doubling took 217, 672 and 2,113 steps for 2,361, 6,435 and 19,422.) (On this dissipative
// front 'local' already keeps the promise, 0.6–2.6 times rtol at the end, and 'global' overkeeps it,
// 0.03–0.06, at 3–7 times the steps: advance.js's head.)
test('a diffusion front\'s steps go as the control\'s order: rtol^(−1/2) under global, rtol^(−1/3) under local, and grow', () => {
  const T = 298.15, RT = 8.31446261815324 * T, c0 = 1e-6;
  const m = compile({ T, species: [{ name: 'X', z: 0, cRef: 1000 }], materials: { w: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: 2e-3, c0: { X: c0 } }],
    contacts: { left: { species: { X: { type: 'equilibrium', mu: RT * Math.log(1 / 1000) } } }, right: { species: { X: { type: 'equilibrium', mu: RT * Math.log(c0 / 1000) } } } },
    grid: { hmin: 2e-5, hmax: 4e-5, ratio: 1.05 } });
  for (const [errorControl, per, cap] of [['global', Math.sqrt(10), 5000], ['local', Math.cbrt(10), 800]]) {
    const runs = [1e-3, 1e-4, 1e-5].map((rtol) => advance(m, null, {}, { t1: 0.1, rtol, errorControl }));
    // (rejections: halvings of the cold start's first step, and under Milne's estimate 5–9 more where it
    // takes over at the fourth step, its predictor through the start's √t front reading 286× (local, 1e-3)
    // to 2e5× (global, 1e-5) its scale, a rejection halving the step; none after. Milne 14, 20, 23
    // under 'global' and 11, 14, 16 under 'local'; step doubling 8, 11, 14 and 6, 8, 9)
    for (const r of runs) { assert.ok(r.ok, r.reason); assert.ok(r.diagnostics.rejected <= Math.max(16, 0.05 * r.diagnostics.accepted), `${errorControl}: ${r.diagnostics.rejected} rejected of ${r.diagnostics.accepted}`); }
    const steps = runs.map((r) => r.diagnostics.accepted);
    assert.ok(steps[2] <= cap, `${errorControl}: ${steps[2]} steps at rtol 1e-5 (cap ${cap})`);
    for (const k of [1, 2]) near(steps[k] / steps[k - 1], per, 0.15 * per, `${errorControl}: steps per decade of rtol`);
  }
});
