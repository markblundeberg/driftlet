// Where the energy goes while a state moves (src/energy.js, the kit's dissipation(r) of an advance's
// result): what the stores take up beside what the channels burn, at the state and over the run.
// - closed forms: an insulator charged at once (half the source's work is lost), and by a ramp across a
//   membrane's conductance, RC²V²/T·(1 − (RC/T)(1 − e^(−T/RC))); a membrane's capacitor discharging
//   through it, ½CV²(1 − e^(−2t/RC)); a solute diffusing flat, RT·Σ c·ln c of the profiles themselves;
// - ΔF a state's: round a closed path of three random states no store gains anything, on every law
//   driftlet stores by (this alone sees a wrong split between the stores and the time steps' error: the
//   book closes whatever it is);
// - the book closes to rounding at the state and over the run, on the equilibrium claim's fixtures and the
//   stress families, old and wide, promised or not, a jump in each;
// - stepError: first order and positive under backward Euler, second order under BDF2;
// - a run goes on through a chain of calls, a switch of drive and retime(), and begins again at a solve.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, retime, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, dissipation } from '../src/kit.js';
import { compile as compileModel } from '../src/compile.js';
import { ownerOf } from '../src/api.js';
import { stateModel } from '../src/carry.js';
import { evaluate, workspace } from '../src/assemble.js';
import { storagePlan } from '../src/storage.js';
import { admissible } from '../src/conditions.js';
import { energyPlan, energyMeter } from '../src/energy.js';
import { solve } from '../src/steady.js';
import { advance } from '../src/advance.js';
import { compileInWorker } from '../src/worker.js';
import { nodeWorker, diode } from './worker-fixtures.js';
import { claimDevices } from './equilibrium-devices.js';
import { families, wider, rng, hash } from '../bench/families.js';

const T = 298.15, RT = GAS_CONSTANT * T, EPS0 = 8.8541878188e-12;
const close = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.abs(b), `${what}: ${a} against ${b} (${(Math.abs(a / b - 1)).toExponential(2)}, over ${tol})`);
const sum = (list, k) => list.reduce((a, x) => a + x[k], 0);
// a book's own sums: it closes, its parts are its total, and nothing dissipated is negative
function closes(d, what, tol = 1e-9) {
  for (const [b, k] of [[d, 'power'], [d.run, 'energy']]) {
    const floor = tol * b.scale + 1e-300, left = sum(b.input, k) - b.total - b.ties - sum(b.out, k) - b.stored.total - (b.stepError ?? 0);
    assert.ok(Number.isFinite(b.residual) && Math.abs(b.residual) <= floor, `${what}: the ${k} left over is ${b.residual}, of ${b.scale}`);
    assert.ok(Math.abs(left - b.residual) <= 1e-12 * b.scale + 1e-300, `${what}: the ${k} residual ${b.residual} against its terms' ${left}`);
    for (const list of [b.parts, b.byPlace, b.byMechanism]) assert.ok(Math.abs(sum(list, k) - b.total) <= 1e-12 * b.scale + 1e-300, `${what}: the ${k} parts sum to the total`);
    for (const p of b.parts) assert.ok(p[k] >= -floor, `${what}: ${p.label} is ${p[k]}`);
    assert.ok(Math.abs(sum(b.stored.parts, k) - b.stored.total) <= 1e-12 * b.scale + 1e-300, `${what}: the stores' ${k} sums to its total`);
  }
}

// a membrane between two like baths of salt, passing K⁺ alone: an RC circuit, its capacitance in series with
// the layers beside it (λ_D each, linear at these voltages), the salt a resistance far below 1/G
const Cm = 1e-3, G = 1, EPSR = 78.3;
const layer = Math.sqrt((EPSR * EPS0 * RT) / (2 * F * F * 1000)) / (EPSR * EPS0), C = 1 / (1 / Cm + 2 * layer), RC = C / G;
const membrane = (more = {}, salt = { 'K+': 1000, 'Cl-': 1000 }) => compile({
  T, library: [aqueous(Object.keys(salt), { epsr: 0 })],
  regions: [{ name: 'in', material: 'water', length: 1e-6, c0: salt }, { name: 'out', material: 'water', length: 1e-6, c0: salt }],
  interfaces: { 'in|out': { capacitance: { C: Cm }, diffuse: { epsr: EPSR }, species: { 'K+': { type: 'conductance', G }, 'Cl-': 'blocked' }, ...more } },
  contacts: { left: bath(salt, { reference: 'Cl-', V: 0 }), right: bath(salt, { reference: 'Cl-', V: 0 }) },
  grid: { hmin: 1e-7, hmax: 2e-7 },
});

test('a capacitor charged at once stores half the work the source does, and the jump loses the other half', () => {
  const L = 1e-8, epsr = 3.9, V = 0.7;
  const dev = compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { oxide: { epsr, species: { X: { D: 1e-12, mu0: 0 } } } }, regions: [{ name: 'oxide', material: 'oxide', length: L, c0: { X: 1 } }],
    contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: { X: 'blocked' } }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: { X: 'blocked' } } }, grid: { hmin: 1e-9, hmax: 1e-9 } });
  const r = dev.advance({ from: dev.solve(), by: 1e-9, V: { right: V } });
  assert.ok(r.ok, r.reason);
  const { run } = dissipation(r), half = (0.5 * epsr * EPS0 * V * V) / L;
  closes(dissipation(r), 'the oxide');
  close(run.stored.total, half, 1e-12, 'stored, ½CV²');
  close(run.total, half, 1e-12, 'lost, ½CV²');
  close(-sum(run.out, 'electrical'), 2 * half, 1e-12, "the source's work, CV²");
  assert.deepEqual(run.parts.map((p) => p.mechanism).filter((m) => m === 'jump'), ['jump']);
  assert.equal(run.byPlace.find((p) => p.at === 'circuit').energy, run.total);
  assert.equal(run.stored.parts.find((p) => p.store === 'field').region, 'oxide');
});

test("a membrane's capacitor discharging through its own conductance: ½CV²(1 − e^(−2t/RC)) lost, all of it there, and the stores give it up", () => {
  const V0 = 0.05, dev = membrane();
  // charged at once by the clamp, then let go: no current through the wires, the membrane's own discharges it
  const on = dev.solve({ V: { right: V0 } }), r = dev.advance({ from: on, by: 1.5 * RC, I: { right: 0 }, rtol: 1e-6 });
  assert.ok(r.ok, r.reason);
  const { run } = dissipation(r), whole = 0.5 * C * V0 * V0;
  closes(dissipation(r), 'the discharge');
  const link = run.parts.find((p) => p.mechanism === 'transfer' && p.species === 'K+');
  close(link.energy, whole * (1 - Math.exp(-3)), 2e-4, 'lost in the membrane');
  close(run.byPlace.find((p) => p.label === 'in|out').energy, link.energy, 1e-12, 'by place');
  // (what the stores gave up, but for the salt the baths took back: an ion's part and theirs both count its μ°)
  close(run.stored.total + sum(run.out, 'chemical'), -run.total, 2e-4, 'given up by what held it');
  close(run.stored.parts.find((p) => p.store === 'capacitor' && p.label.startsWith('capacitance')).energy, -link.energy * (C / Cm), 2e-4, 'the membrane itself, its share of the drop');
  assert.ok(Math.abs(sum(run.out, 'electrical')) < 1e-12 * whole, 'nothing through the wires');
  // and at the state: V²·G, what the capacitor gives up there
  const d = dissipation(r), V = V0 * Math.exp(-1.5);
  close(d.parts.find((p) => p.mechanism === 'transfer').power, G * V * V, 2e-4, 'burnt at the end');
  close(d.stored.total + sum(d.out, 'chemical'), -d.total, 1e-6, 'given up at the end');
});

test('charged by a ramp of length T, a capacitor loses RC²V²/T·(1 − (RC/T)(1 − e^(−T/RC))) in the resistance before it: near half the work for a fast one, little for a slow one', () => {
  // (nothing crosses the membrane now: the salt on its two sides is the resistance, L/σ)
  const dev = membrane({ species: { 'K+': 'blocked', 'Cl-': 'blocked' } }), V = 0.05, rest = dev.solve();
  const D = aqueous(['K+', 'Cl-'], { epsr: 0 }).materials.water.species, sigma = (F * F * 1000 * (D['K+'].D + D['Cl-'].D)) / RT, R = 2e-6 / sigma, tau = R * C;
  for (const T0 of [0.2 * tau, 2 * tau, 20 * tau]) {
    const r = dev.advance({ from: rest, by: T0 + 14 * tau, V: { right: { t: [0, T0], values: [0, V] } }, rtol: 1e-6 });
    assert.ok(r.ok, r.reason);
    const { run } = dissipation(r), x = tau / T0, lost = C * V * V * x * (1 + x * Math.expm1(-1 / x));
    closes(dissipation(r), `the ramp of ${T0 / tau} RC`);
    close(run.total, lost, 1e-3, `lost over a ramp of ${T0 / tau} RC`);
    close(run.stored.total, 0.5 * C * V * V, 1e-3, 'stored');
    assert.ok(Math.abs(sum(run.parts.filter((p) => p.mechanism === 'transport'), 'energy') / run.total - 1) < 1e-9, 'in the salt');
  }
});

test("a solute spreading out: what is dissipated is RT·Σ vol·c·ln c's fall between the two profiles", () => {
  const L = 1e-4, D = 1e-9;
  const dev = compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { gel: { epsr: 0, species: { X: { D, mu0: 2000 } } } },
    regions: [{ name: 'left', material: 'gel', length: L / 2, c0: { X: 9 } }, { name: 'right', material: 'gel', length: L / 2, c0: { X: 1 } }], contacts: { left: { V: 0, species: { X: 'blocked' } }, right: { V: 0, species: { X: 'blocked' } } }, grid: { hmin: L / 40, hmax: L / 40 } });
  const free = (r) => r.x.reduce((a, _, g) => a + dissipation(r).profile.volume[g] * r.c.X[g] * (2000 + RT * (Math.log(r.c.X[g]) - 1)), 0);
  const a = dev.advance({ by: (L * L) / D / 1000, promise: false }), b = dev.advance({ from: a, by: (L * L) / D / 5, rtol: 1e-6 });
  assert.ok(b.ok, b.reason);
  const was = dissipation(a).run, is = dissipation(b).run;
  closes(dissipation(b), 'the solute');
  close(is.stored.total - was.stored.total, free(b) - free(a), 1e-9, 'its free energy, from its profiles');
  close(is.total - was.total, free(a) - free(b), 1e-3, 'dissipated');
  assert.equal(is.from, 0);
});

test("a battery particle at 1C: what its lithium gives up, from the profile by the curve's own free energy, is what the wires take and what is lost", () => {
  // (docs/templates.md's: an ideal solution's curve, f = c_max·(RT·(x ln x + (1 − x) ln(1 − x)) − 4F·x))
  const R = 5e-6, cMax = 6e4, x0 = 0.1, skin = 1e-8, VT = RT / F, xs = Array.from({ length: 199 }, (_, k) => (k + 1) / 200);
  const dev = compile({ T, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 4e-15, mu0: -4 * F, cMax, ocv: { x: xs, E: xs.map((x) => 4 - VT * Math.log(x / (1 - x))) } } } } },
    geometry: { type: 'spherical', r0: 0 }, regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: x0 * cMax } }],
    contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
    ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 7e-5 }] } }, grid: { hmin: R / 400, hmax: R / 40 } });
  const rest = dev.solve(), I = (-0.9 * F * cMax * (4 / 3) * Math.PI * R * R * R) / 3600, r = dev.advance({ from: rest, by: 1800, I: { right: I } });
  assert.ok(r.ok, r.reason);
  const d = dissipation(r), { run } = d, free = (s) => s.c.Li.reduce((a, c, g) => { const x = c / cMax; return a + d.profile.volume[g] * cMax * (RT * (x * Math.log(x) + (1 - x) * Math.log1p(-x)) - 4 * F * x); }, 0);
  closes(d, 'the particle');
  assert.equal(run.unit, 'J');
  close(run.stored.total, free(r) - free(rest), 1e-6, "the lithium's free energy");
  const work = run.out.find((x) => x.terminal === 'right').electrical;
  close(run.total, free(rest) - free(r) - work, 2e-3, 'lost, beside what the wires took');
  assert.ok(run.total > 0.005 * work && run.total < 0.02 * work, `${run.total} J lost of ${work}`);
});

// --- ΔF is a state's, on every law

// three random states about one: every level, φ̂ and voltage moved, a mixture's pressures kept (its F takes
// the closure as given), the last back at the first
function roundTrip(model, state, rand, span) {
  const L = model.layout, changes = storagePlan(model), V0 = state.driveSample ?? model.driveSample(state.controls ?? {});
  // (a diffuse layer is an excess over a neutral edge, and its edge always is: its φ̂ put where it is so)
  const layers = L.channels.filter((c) => c.law?.name === 'diffuse-charge');
  const value = (x, u) => x.form.slots.reduce((a, s, k) => a + x.form.weights[k] * u[s], x.constant);
  const neutral = (u, { inputs, params: p }) => {
    const n = p[0], zeta = inputs.slice(1), edge = zeta.flatMap((x) => [...x.form.slots]).find((s) => L.kind[s] === 'phi');
    const charge = (at) => zeta.reduce((a, x, j) => a + p[4 + n + j] * p[4 + j] * Math.exp(value(x, at)), 0);
    if (layer0 === null) layer0 = new Map();
    const key = inputs[0], aim = layer0.get(key) ?? layer0.set(key, charge(state.u)).get(key);
    let lo = u[edge] - 20, hi = u[edge] + 20;
    for (let k = 0; k < 200; k++) { const mid = (lo + hi) / 2, v = Float64Array.from(u); v[edge] = mid; if (charge(v) > aim) lo = mid; else hi = mid; }
    u[edge] = (lo + hi) / 2;
  };
  let layer0 = null;
  const at = () => {
    // (a state the model has, nearer the first where none so far is: past a fold, or a layer's mesh condition, there is none)
    for (let reach = span; ; reach /= 2) for (let tries = 0; tries < 20; tries++) { const x = draw(reach); if (!admissible(model, x.u, x.uLo, V0)) return x; }
  };
  const draw = (span) => {
    const u = Float64Array.from(state.u, (v, r) => (['level', 'phi'].includes(L.kind[r]) ? v + span * (2 * rand() - 1) : v)), uLo = new Float64Array(L.n);
    for (const layer of layers) neutral(u, layer);
    return { u, uLo, V: V0, ws: evaluate(model, u, uLo, V0, workspace(model)) };
  };
  const [a, b, c] = [at(), at(), at()], dS = new Float64Array(L.stores.length), dQ = new Float64Array(model.terminals.length), none = new Float64Array(model.terminals.length);
  const meter = energyMeter(model, null, 0);
  let scale = 0;
  for (const [p, q] of [[a, b], [b, c], [c, a]]) {
    changes(p, q, dS, dQ);
    meter.jump(p, q, dS, none);
    scale = Math.max(scale, meter.out().jump);
  }
  const { stored } = meter.out();
  return { gap: Math.abs(stored.reduce((x, y) => x + y, 0)), scale };
}
// every fixture, and the families' devices, as src compiles them, each with a state of its own
function* devices(each) {
  // (three ions in like amounts beside analytic layers: between two neutral edges the straight path leaves
  // neutrality, which two ions' never does)
  {
    const ions = { 'Cu2+': 10, 'Na+': 10, 'Cl-': 30 }, dev = membrane({ species: { 'Cu2+': 'blocked', 'Na+': 'blocked', 'Cl-': 'blocked' }, capacitance: { C: 1 } }, ions), start = dev.solve({ V: { right: 0.1 } });
    yield { name: 'three ions beside analytic layers', model: ownerOf(start).model, state: start.state, dev, plan: { side: 'right', t: 1e-5 }, start };
  }
  for (const [name, { def }] of Object.entries(claimDevices())) {
    const model = compileModel(def), rest = solve(model, null, {});
    if (rest.ok) yield { name, model, state: rest.state, dev: null };
  }
  for (const set of [families, wider]) for (const f of Object.keys(set)) for (let k = 0; k < each; k++) {
    const { def, plan } = set[f](rng(hash(f) + k));
    let dev, r;
    try { dev = compile(def); r = plan.transientOnly ? dev.advance({ by: plan.t / 100, promise: false }) : dev.solve(plan.relative ? { I: { [plan.side]: 0 } } : {}); } catch { continue; }
    if (r.ok) { const own = ownerOf(r).model; yield { name: `${f} ${k}`, model: stateModel(own, r.state) ?? own, state: r.state, dev, plan, start: r }; }
  }
}

test('round a closed path of random states the stores gain nothing, whatever law they store by', () => {
  const laws = new Set();
  let n = 0;
  for (const { name, model, state } of devices(3)) {
    const rand = rng(hash(name)), held = energyPlan(model).stores.map((st) => st.law?.name ?? 'dipole');
    // (by how the law is integrated: a measured curve's plateaus are steps in its slope; the ideal and linear
    // stores are closed forms, and a diffuse layer beside them has to be as good: its path shows at 1e-7)
    const tol = held.includes('ocv-coverage') ? 1e-4 : held.includes('statistics') || held.includes('coverage') ? 1e-6 : 1e-10;
    // (a Debye–Hückel salt's states kept closer: the line between two can cross its fold, where it has none)
    const reach = model.spec.materials.some((m) => m.models?.some((q) => q.type === 'debye-huckel')) ? 0.05 : 1;
    for (const span of [0.01, 0.3 * reach, 2 * reach]) {
      const { gap, scale } = roundTrip(model, state, () => rand.u(0, 1), span);
      assert.ok(gap <= tol * scale, `${name}, ±${span} RT: ${gap} gained, of ${scale} (${(gap / scale).toExponential(2)})`);
    }
    for (const law of held) laws.add(law);
    n++;
  }
  assert.ok(n >= 45, `${n} devices`);
  for (const law of ['linear', 'ideal', 'statistics', 'coverage', 'ocv-coverage', 'diffuse-excess', 'diffuse-charge']) assert.ok(laws.has(law), `a store by ${law} among them`);
});

// --- the book

test("the book closes at the state and over the run, on the equilibrium claim's fixtures and the stress families, through a jump, promised or not", () => {
  let n = 0;
  const seen = new Set();
  for (const { name, model, state, dev, plan, start } of devices(2)) {
    if (!dev) {
      // (src's own drives on src's own definitions: a step, then a held current)
      const side = model.terminals.at(-1).name, V = (model.controlsOf(state.driveSample).V?.[side] ?? 0) + 0.02;
      const r = advance(model, state, { V: { [side]: V } }, { t0: 0, t1: 1e-6, promise: false });
      assert.ok(r.ok, `${name}: ${r.reason}`);
      const { amount } = evaluate(model, r.state.u, r.state.uLo, r.state.driveSample, workspace(model));
      const e = r.state.energy, { entries } = energyPlan(model), of = (v, k) => entries.reduce((a, x, j) => a + (x.kind === k ? v[j] : 0), 0);
      for (const [what, v, jump] of [['power', e.power, 0], ['run', e.run, e.jump]]) {
        // (and what rounding alone moves: ε of every amount, at its level)
        const held = energyPlan(model).stores.reduce((a, st) => a + (st.at < model.layout.stores.length ? Math.abs(amount[st.at]) : 0), 0) * 40 * model.RT;
        const scale = Math.max(v.reduce((a, x) => a + Math.abs(x), 0), 1e-5 * held), left = of(v, 'input') - of(v, 'loss') - of(v, 'tie') - of(v, 'electrical') - of(v, 'chemical') - of(v, 'stored') - jump;
        assert.ok(Math.abs(left) <= 1e-9 * scale, `${name}: the ${what} left over is ${left}, of ${scale}`);
      }
      n++;
      continue;
    }
    for (const promise of n % 2 ? [true] : [false]) {
      const V = (start.terminals[plan.side]?.V ?? 0) + (plan.step || 0.02);
      const a = dev.advance({ from: start, by: plan.t / 9, promise, ...(!plan.transientOnly && { V: { [plan.side]: V } }) });
      if (!a.ok) continue;
      const b = dev.advance({ from: a, by: plan.t / 9, promise });
      if (!b.ok) continue;
      for (const r of [a, b]) { const d = dissipation(r); closes(d, name); for (const p of d.stored.parts) seen.add(p.store); }
      n++;
    }
  }
  assert.ok(n >= 40, `${n} devices`);
  assert.deepEqual([...seen].sort(), ['capacitor', 'chemical', 'field']);
});

test("a light switched on: what it makes its pairs with is stored, burnt and delivered, and a flow's pump the same", () => {
  const cell = compile({ ...diode(), light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e6 } } }), dark = cell.solve({ light: 0, I: { right: 0 } });
  let r = cell.advance({ from: dark, by: 1e-9, light: 1 });
  for (let k = 0; k < 3 && r.ok; k++) { closes(dissipation(r), `lit, frame ${k}`); r = cell.advance({ from: r, by: 1e-7 }); }
  assert.ok(r.ok, r.reason);
  const { run } = dissipation(r), [sun] = run.input;
  assert.ok(sun.work.startsWith('light') && sun.energy > 0 && run.stored.total > 0 && run.stored.total < sun.energy, JSON.stringify([run.input, run.stored.total]));
  const { def } = wider.flow(rng(hash('flow'))), dev = compile(def), w = dev.advance({ from: dev.solve(), by: 1e-2, V: { right: 0.05 } });
  assert.ok(w.ok, w.reason);
  closes(dissipation(w), 'the flow');
  assert.ok(dissipation(w).run.input.some((x) => x.work.startsWith('flow') && x.energy !== 0), 'a pump');
});

// --- the time steps' own error

test("stepError is the time formula's: first order and positive under backward Euler, second order under BDF2", () => {
  const dev = membrane(), on = dev.solve({ V: { right: 0.05 } }), whole = 0.5 * C * 0.0025;
  const run = (method, N) => {
    const r = dev.advance({ from: on, by: RC, step: RC / N, method, I: { right: 0 } });
    assert.ok(r.ok, r.reason);
    closes(dissipation(r), `${method}, ${N} steps`);
    return dissipation(r).run.stepError;
  };
  // BE: Σ ½C(ΔV)² over the decay, ½·whole·(1 − e^(−2))·h/RC to first order
  const be = [40, 80].map((N) => run('be', N)), bdf = [40, 80, 160].map((N) => run('bdf2', N));
  close(be[1], (whole * (1 - Math.exp(-2))) / 160, 0.03, "backward Euler's");
  assert.ok(be[0] > 0 && Math.abs(be[0] / be[1] - 2) < 0.05, `backward Euler's halves with the step: ${be}`);
  assert.ok(Math.abs(bdf[1] / bdf[2] - 4) < 0.4, `BDF2's quarters with the step: ${bdf}`);
  assert.ok(Math.abs(bdf[1]) < 0.05 * be[1], `BDF2's ${bdf[1]} beside backward Euler's ${be[1]}`);
});

// --- the run

test('the run goes on through a chain of calls, a switch of drive and retime(), and begins again at a solve', () => {
  const dev = membrane(), on = dev.solve(), I = { right: 1 }, t = 0.3 * RC;
  const one = dev.advance({ from: on, by: t, I, rtol: 1e-6 });
  let r = on;
  for (let k = 0; k < 6; k++) { r = dev.advance({ from: r, by: t / 6, I, rtol: 1e-6 }); assert.ok(r.ok, r.reason); }
  const a = dissipation(one).run, b = dissipation(r).run;
  for (const k of ['total']) close(b[k], a[k], 1e-4, `the chain's ${k}`);
  close(b.stored.total, a.stored.total, 1e-4, "the chain's stores");
  assert.equal(b.from, 0);
  // the current's source switched to a clamp: the same run, what it held kept whole
  const held = dev.advance({ from: r, by: 0, V: { right: r.terminals.right.V } });
  const later = dev.advance({ from: held, by: t, V: { right: r.terminals.right.V } });
  assert.ok(later.ok, later.reason);
  const c = dissipation(later).run;
  assert.equal(c.from, 0);
  closes(dissipation(later), 'after the switch');
  assert.ok(c.total > b.total && c.to > b.to);
  // on another clock the run began as long ago as it did
  const moved = dissipation(dev.advance({ from: retime(later, 5), by: t })).run;
  close(moved.to - moved.from, later.time + t, 1e-9, "the run's length");
  assert.ok(moved.total > c.total);
  // a steady state has no run behind it, and reads so: the same fields, nothing in them
  const s = dissipation(dev.solve({ from: later }));
  assert.deepEqual([s.run.total, s.run.stored.total, s.run.from === s.run.to, s.stored], [0, 0, true, { total: 0, parts: [] }]);
});

test("at the state, electrical is −I·V at the step's own current, which the state's reading meets", () => {
  const dev = membrane(), r = dev.advance({ from: dev.solve(), by: 0.3 * RC, V: { right: 0.04 }, rtol: 1e-6 }), d = dissipation(r);
  const { current, ledger, V } = r.terminals.right;
  close(d.out.find((x) => x.terminal === 'right').electrical, -ledger.current * V, 1e-12, 'electrical');
  close(ledger.current, current, 1e-4, "the step's current and the state's");
});

test("a Worker's frames answer as the page's own do", async () => {
  const here = compile(diode()), there = await compileInWorker(diode(), { worker: nodeWorker });
  try {
    const V = { right: 0.3 }, a = here.advance({ from: here.solve(), by: 1e-9, V }), b = await there.advance({ from: await there.solve(), by: 1e-9, V });
    assert.deepEqual(dissipation(b), dissipation(a));
    assert.ok(dissipation(a).run.total > 0);
  } finally { there.close(); }
});

test('just after a jump, with no step behind it (a frame whose budget ran out there): the run counts the jump, what the stores take up is NaN', () => {
  const plate = { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: { X: 'blocked' } };
  const dev = compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { oxide: { epsr: 3.9, species: { X: { D: 1e-12, mu0: 0 } } } }, regions: [{ name: 'oxide', material: 'oxide', length: 1e-8, c0: { X: 1 } }], contacts: { left: plate, right: plate }, grid: { hmin: 1e-9, hmax: 1e-9 } });
  const r = dev.advance({ from: dev.solve(), by: 0, V: { right: 0.7 } }), d = dissipation(r);
  assert.ok(d.total >= 0 && Number.isFinite(d.run.total), `${d.total}`);
  for (const v of [d.stored.total, d.residual, d.out[0].power]) assert.ok(Number.isNaN(v), `${v}`);
  // the plates' charge crosses at once from a source at 0.7 V: half of what it gives is lost in the circuit
  const given = -d.run.out.reduce((a, x) => a + x.energy, 0), lost = d.run.parts.find((x) => x.mechanism === 'jump').energy;
  assert.ok(given > 0 && Math.abs(lost / given - 0.5) < 1e-9, `${lost} of ${given}`);
  assert.ok(Math.abs(d.run.residual) < 1e-9 * given);
});
