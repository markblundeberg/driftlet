// A region's c0 as a profile (Wave 2C, third step): a concentration per species, a table { x, values }
// against the device's x, or a function of x; each node's seed is its value there. solve(null) keeps
// a sealed stretch's seeds' total, and advance from a null state keeps each node's seed (the
// pulse in test/flow.test.js); the cold start puts each seeded store at its seed for that projection.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { advance } from '../src/advance.js';
import { solution } from '../src/readout.js';
import { GAS_CONSTANT, FARADAY } from '../src/constants.js';
import { compile as compileDevice } from '../src/index.js';
import { fuzzerCell } from './fixed-fixtures.js';

const T = 298.15, RT = GAS_CONSTANT * T;
// a neutral X sealed in (both contacts connect nothing), its start c0
const sealed = (c0, { L = 1e-4, grid = { hmin: L / 37, hmax: L / 9, ratio: 1.3 } } = {}) => ({
  T, species: [{ name: 'X', z: 0, cRef: 1000 }],
  materials: { w: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'w', material: 'w', length: L, c0: { X: c0 } }],
  contacts: { left: {}, right: {} }, grid,
});
const cOf = (sol, g) => 1000 * Math.exp(sol.mu.X[g] / RT);

test('c0 as a table or a function of x: solve(null) settles a sealed stretch at its seeds\' total, Σ vol·c0(x_g), uniform', () => {
  // (sealed, nothing in or out: the steady state is uniform at the inventory the start puts in, each
  // node's box times c0 at the node; a linear table's sum is its integral exactly on any grid, the
  // trapezoid rule's, so the mean is 2 mol/m³ here; a function's is its sampled sum)
  const L = 1e-4;
  for (const [c0, want] of [
    [{ x: [0, L], values: [1, 3] }, () => 2],
    [(x) => 1 + 2 * Math.sin((Math.PI * x) / L) ** 2, (m) => m.layout.stores.reduce((q, st) => q + st.seed, 0) / L],
  ]) {
    for (const grid of [{ hmin: L / 5, hmax: L / 5 }, { hmin: L / 37, hmax: L / 9, ratio: 1.3 }]) {
      const m = compile(sealed(c0, { grid })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const sol = solution(m, s.state), c = want(m);
      for (let g = 0; g < sol.x.length; g++) assert.ok(Math.abs(cOf(sol, g) / c - 1) < 1e-12, `node ${g}: ${cOf(sol, g)} vs ${c}`);
    }
  }
  // a table's seeds are its values at the nodes
  const m = compile(sealed({ x: [0, L], values: [1, 3] }, { grid: { hmin: L / 4, hmax: L / 4, minCells: 4 } }));
  assert.deepEqual(m.layout.stores.map((st) => st.seed / st.measure), [1, 1.5, 2, 2.5, 3]);
});

test('advance from a null state keeps each node\'s c0, and the cold start reaches a seed 12 decades below a held level', () => {
  // (the projection keeps each node's seed: the first sample after a short step is the table,
  // relaxed by diffusion over 1 µs, ~√(Dt) = 30 nm against 25 µm cells; a held level of 1 against
  // a start of 1e-12 was refused, "Newton exceeded 24 iterations", before the seeded cold start)
  const L = 1e-4, m = compile(sealed({ x: [0, L / 2, L], values: [1, 5, 2] }, { grid: { hmin: L / 4, hmax: L / 4, minCells: 4 } }));
  const a = advance(m, null, {}, { t1: 1e-6 });
  assert.ok(a.ok, a.reason);
  const sol = solution(m, a.state);
  [1, 3, 5, 3.5, 2].forEach((c, g) => assert.ok(Math.abs(cOf(sol, g) / c - 1) < 1e-3, `node ${g}: ${cOf(sol, g)} vs ${c}`));
  const held = sealed(1e-12);
  held.contacts.right = { species: { X: { type: 'equilibrium', mu: RT * Math.log(1 / 1000) } } };
  const hm = compile(held), h = advance(hm, null, {}, { t1: 1e-3, rtol: 1e-5 });
  assert.ok(h.ok, h.reason);
});

test('at a held current too, advance from a null state starts at a c0 profile, each terminal whose V is an unknown at its rest V: a salt\'s cosine relaxes at D_salt·(π/L)²', () => {
  // (Li⁺ X⁻, dilute, between two lithium electrodes, the left held at 0 V, the right at a held
  // current. A null start at a held current is the device at rest (advance.js), which for a c0 profile
  // was uniform at 1000, ok, the profile gone (the review's finding 2: a decay rate 65 times too fast
  // read from a profile that was never there). Now the seeds are projected with the right terminal at
  // its rest V. At I = 0 and ε = 0 the current is 0 everywhere, so Li⁺ and X⁻ move together and the
  // walls pass neither: the salt diffuses at D_salt = 2D₊D₋/(D₊ + D₋) with no flux at either end, its
  // cosine an eigenmode, Δc(t) = c(0) − c(L) = 1000·e^{−D_salt(π/L)²t}, second order in the grid: 8.4e-4
  // then 2.1e-4 on 20 and 40 cells)
  const L = 1e-4, Dp = 3e-10, Dm = 7e-10;
  // (at ε 78 the electrodes, X⁻ blocked there, are 'uncharged': a 'bulk' end beside a charged species it
  // doesn't hold is refused there since the equilibrium claim's piece)
  const li = (epsr) => ({ terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: epsr > 0 ? 'neutral' : 'bulk' });
  const cell = (epsr, right, c0, cells) => ({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }],
    materials: { el: { epsr, species: { 'Li+': { D: Dp, mu0: 0 }, 'X-': { D: Dm, mu0: 0 } } } }, regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': c0, 'X-': c0 } }],
    contacts: { left: { V: 0, ...li(epsr) }, right: { ...right, ...li(epsr) } }, grid: { hmin: L / cells, hmax: L / cells } });
  const cos = (x) => 1000 * (1 + 0.5 * Math.cos((Math.PI * x) / L)), salt = (sol, g) => 1000 * Math.exp((sol.mu['X-'][g] + 96485.33212 * sol.phi[g]) / RT);
  // (and behind a resistance, whose terminal's V is an unknown too: at ε 78 its cold projection stalled)
  for (const epsr of [0, 78]) for (const right of [{ I: 0 }, { I: 10 }, { V: 0.01, R: 10 }]) {
    const m = compile(cell(epsr, right, cos, 10)), a = advance(m, null, {}, { t1: 1e-9 });
    assert.ok(a.ok, `ε ${epsr}, ${JSON.stringify(right)}: ${a.reason}`);
    assert.equal(a.diagnostics.start, 'seeds');
    const sol = solution(m, a.state);
    for (const g of [0, 5, 10]) assert.ok(Math.abs(salt(sol, g) / cos(sol.x[g]) - 1) < 1e-4, `ε ${epsr}, ${JSON.stringify(right)}, node ${g}: ${salt(sol, g)} vs ${cos(sol.x[g])}`);
  }
  const t = 1, want = 1000 * Math.exp(-((2 * Dp * Dm) / (Dp + Dm)) * (Math.PI / L) ** 2 * t);
  const err = [20, 40].map((cells) => {
    const m = compile(cell(0, { I: 0 }, cos, cells)), a = advance(m, null, {}, { t1: t, rtol: 1e-6 });
    assert.ok(a.ok, a.reason);
    const sol = solution(m, a.state);
    return Math.abs((salt(sol, 0) - salt(sol, cells)) / want - 1);
  });
  assert.ok(err[1] < 3e-4 && err[0] / err[1] > 3.5, `Δc against 1000·e^{−D_salt(π/L)²t}: ${err}`);
  // a uniform c0 (numbers) is a c0 written too, its seeds the start (D2's finding 2: at rest a
  // pump-less axon's numbers were gone, test/saltatory.test.js); with none written, a held current's
  // null start is the device at rest (drives.test.js: here X⁻ is sealed in, so its c0 is needed)
  for (const c0 of [1000, 700]) {
    const m = compile(cell(0, { I: 10 }, c0, 10)), r = advance(m, null, {}, { t1: 1e-9 });
    assert.ok(r.ok, r.reason);
    assert.equal(r.diagnostics.start, 'seeds');
    const sol = solution(m, r.state);
    for (const g of [5, 10]) assert.ok(Math.abs(salt(sol, g) / c0 - 1) < 1e-4, `c0 ${c0}, node ${g}: ${salt(sol, g)}`);
  }
});

test('c0: its spelling, and what is refused by name', () => {
  const refuses = (c0, pattern) => assert.throws(() => compile(sealed(c0)), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
  refuses({ x: [0, 1e-4], values: [1, -1] }, /c0\.X\.values\[1\] must be a concentration > 0/);
  refuses((x) => (x > 5e-5 ? -1 : 1), /c0\.X: -1 at x = .* is no concentration/);
  refuses(() => NaN, /c0\.X: NaN at x = 0 m is no concentration/);
  refuses(() => { throw new Error('boom'); }, /c0\.X: the function threw at x = 0 m \(boom\)/);
  refuses('lots', /c0\.X \(mol\/m³, a number or a profile \{ x, values \}\)/); // (a function is the internal API's: the facade refuses one first, api-definition.js)
});

// A level only reactions reach starts at its c0 where the definition gives one (start.js tier 3), as a
// steady solve from c0 as given: the Brusselator (instability-fixtures), driven 12 RT from every step's
// equilibrium, stalled cold at iteration 36 from levels its start chained at zero affinity from the
// reservoirs (X at 1.6e5, Y at 4e10, for a steady state x* = 1, y* = b). From its c0, or c0 a factor 3
// off either way, or every c0 1, it converges to x* = a, y* = b/a; without c0 for X, Y and W it refuses
// quickly, naming them and c0.
test('a level only reactions reach starts at its c0: the Brusselator\'s cold solve converges from a guess, and without one says which species need it', async () => {
  const { brusselatorDef } = await import('./instability-fixtures.js');
  const RT = GAS_CONSTANT * 298.15, g = 12, mu0 = { X: 0, Y: 2 * g * RT };
  for (const [b, c0] of [[1.5, null], [3, null], [1.5, { X: 3, Y: 4.5, W: 4.5e-3 }], [1.5, { X: 1 / 3, Y: 0.5, W: 0.5e-3 }], [3, { X: 1, Y: 1, W: 1 }]]) {
    const def = brusselatorDef(b);
    if (c0) Object.assign(def.regions[0].c0, c0);
    const m = compile(def), s = solve(m, null), what = `b ${b}, c0 ${JSON.stringify(c0 ?? 'the steady state')}`;
    assert.ok(s.ok, `${what}: ${s.reason}`);
    const sol = solution(m, s.state), c = (name) => Math.exp((sol.mu[name][3] - mu0[name]) / RT);
    assert.ok(Math.abs(c('X') - 1) < 1e-4 && Math.abs(c('Y') / b - 1) < 1e-4, `${what}: x ${c('X')}, y ${c('Y')} against 1, ${b}`);
  }
  const bare = brusselatorDef(1.5);
  for (const k of ['X', 'Y', 'W']) delete bare.regions[0].c0[k];
  // (solve's steps in densities get there without one, after that refusal)
  const answered = solve(compile(bare), null), { mu } = solution(compile(bare), answered.state), at = (name) => Math.exp((mu[name][3] - mu0[name]) / RT);
  assert.ok(answered.ok && Math.abs(at('X') - 1) < 1e-4 && Math.abs(at('Y') / 1.5 - 1) < 1e-4, `x ${at('X')}, y ${at('Y')} against 1, 1.5`);
  const r = solve(compile(bare), null, {}, { identities: false });
  assert.equal(r.ok, false);
  assert.match(r.reason, /The cold start put 'X', 'W', 'Y' at a reaction's zero affinity with the held levels \(no c0 for them\).*give them c0, a guess at the steady state/);
  assert.ok(answered.diagnostics.iterations < 400, `${answered.diagnostics.iterations} iterations`);
});

// The same refusal names a species no c0 would move without asking for one: bench's react 249 (a port
// M⁺ + e⁻ = M(s) and a contact held at I = 0, M⁺ sealed with its c0 in every region) stalls cold, and
// said 'give it c0' of M⁺, which had one, and which, charged, the retry from seeds never takes (start.js
// tier 3 takes a neutral store's alone). Nor would it of a stack's Li⁺ or its plates' e⁻ (dec6-fixes).
test('a refusal names a charged species the cold start chained without asking for its c0: react 249\'s M⁺', async () => {
  const { families, hash, rng } = await import('../bench/families.js');
  const made = families.react(rng(hash('react') + 249));
  assert.ok(made.def.regions.every((g) => g.c0['M+'] > 0), 'M⁺ has a c0 in every region');
  // (the cold start's own refusal, which identities: false leaves as the policy's last word; solve() goes on from it, its steps in densities)
  const { internalsOf } = await import('../src/api.js'), { atCall } = await import('../src/carry.js');
  const refusal = (dev) => { const at = atCall(internalsOf(dev).model, null, { I: { right: 0 } }); return solve(at.model, null, at.controls, { identities: false }); };
  const dev249 = compileDevice(made.def), r = refusal(dev249), solved = dev249.solve({ I: { right: 0 } });
  assert.equal(solved.ok, true, solved.detail);
  const twin = dev249.solve({ V: { right: solved.terminals.right.V } });
  assert.ok(twin.ok && Object.values(twin.terminals).every((t) => Math.abs(t.current) < 1e-20), 'held at the voltage found, it passes nothing');
  assert.equal(r.ok, false);
  assert.match(r.reason, /The cold start put 'M\+' at a reaction's zero affinity with the held levels, which can be far from the steady state, and a c0 doesn't move that start \(a charged species' level there follows its reactions and the bulk's neutrality\)\. Where the device solves at another drive/);
  assert.doesNotMatch(r.reason, /give (it|them) c0/);
  // (react 320's plain cold start, the solve's retry without the floated voltage, meets a singular
  // border at its first iteration: no drive was stepped, so the refusal says the guess is far, not 'a
  // smaller step of the drive, or the amounts' c0', which every amount it names has; and the route from
  // another drive's state is said once. Its floated start led the solve's refusal with that until the
  // floating pass read its port from K⁺'s transport first; it now stalls at iteration 20: refusals-d)
  const dev320 = compileDevice(families.react(rng(hash('react') + 320)).def), r320 = refusal(dev320);
  assert.equal(r320.ok, false);
  assert.doesNotMatch(r320.reason, /a smaller step of the drive|give (it|them) c0/);
  assert.equal(r320.reason.split('Where the device solves at another drive').length, 2);
  const { coldStart } = await import('../src/start.js');
  const { newton } = await import('../src/steady.js');
  const at = atCall(internalsOf(dev320).model, null, { I: { right: 0 } });
  const plain = newton(at.model, coldStart(at.model, at.model.driveSample(at.controls), { floating: false }), at.controls);
  assert.equal(plain.ok, false);
  assert.match(plain.reason, /^the Newton system could not be solved at iteration 0: the operator's border.*At the cold start's guess no correction moves them consistently: no drive was stepped, so it's the guess that's far from a steady state\./s);
  assert.doesNotMatch(plain.reason, /a smaller step of the drive/);
});

test('a junction\'s 1 nM trace between two baths: the cold solve stalled from levels spread linearly between them, and converges from concentrations mixed linearly (Henderson\'s profile), to the staged route\'s state', () => {
  // C1's CaCl₂ 50 + MgCl₂ 50 | LiCl 100 mM (Ng and Barry), each bath's absent ions a trace. Tier 1's
  // levels, linear in x, mixed the baths' concentrations geometrically: Li⁺ near its 1 nM bath came
  // out up to 2e6× under the steady state's about linear profile, Newton's first correction asked
  // 9e5 RT of its level, damped to 3e-6, and stalled (1.x's cold start converged). The retry mixes
  // each such stretch's concentrations linearly between its holds (start.js tier 2c).
  const D = { Li: 1.030e-9, Mg: 0.7063e-9, Ca: 0.7920e-9, Cl: 2.032e-9 }, z = { Li: 1, Mg: 2, Ca: 2, Cl: -1 }, names = ['Ca', 'Mg', 'Cl', 'Li'];
  const junction = (trace) => {
    const side = (s) => { const c = Object.fromEntries(names.map((n) => [n, Math.max(s[n] ?? 0, trace)])); c.Cl += names.reduce((q, n) => q + z[n] * c[n], 0); return c; };
    return compileDevice({ T, species: names.map((n) => ({ name: n, z: z[n], cRef: 1000 })), materials: { water: { epsr: 78.5, species: Object.fromEntries(names.map((n) => [n, { D: D[n], mu0: 0 }])) } },
      regions: [{ name: 'zone', material: 'water', length: 100e-6 }], grid: { hmin: 1e-6, hmax: 1e-6 },
      contacts: { left: { V: 0, bath: { c: side({ Ca: 50, Mg: 50, Cl: 200 }), reference: 'Cl' } }, right: { I: 0, bath: { c: side({ Li: 100, Cl: 100 }), reference: 'Cl' } } } });
  };
  const cold = junction(1e-6).solve();
  assert.ok(cold.ok, cold.reason);
  assert.equal(cold.diagnostics.mixedStart, true);
  // the staged route to the same state: a 10 µM trace solves cold, edited down two decades at a time,
  // each solve from the last state carried over (C1's, 6e-7 mV from Planck's shooting)
  let at = junction(1e-2), from = at.solve();
  for (const trace of [1e-4, 1e-6]) {
    const { contacts } = junction(trace).definition;
    at = at.edit({ 'contacts/left/bath': contacts.left.bath, 'contacts/right/bath': contacts.right.bath });
    from = at.solve({ from: at.carry(from.state) });
    assert.ok(from.ok, from.reason);
  }
  const dphi = (r) => r.phi.at(-1) - r.phi[0];
  assert.ok(Math.abs(dphi(cold) - dphi(from)) < 1e-10, `${dphi(cold)} V cold, ${dphi(from)} V staged`);
  assert.ok(Math.abs(dphi(cold) + 8.406e-3) < 1e-5, `${dphi(cold)} V`);
  // at 1 fM (14 decades) both starts fail here: the refusal names the species and the staged route
  const far = junction(1e-12).solve();
  if (!far.ok) assert.match(far.detail, /'Li' \(1\d\.\d decades\).*span that much between the holds that feed them.*Stage it: solve the device with the small concentration raised/s);
});

// 1.x's fuzzer cell (test/fixed-fixtures.js fuzzerCell): the cold start set A⁺, AG⁴⁺ and G³⁺ at their
// couples' zero affinity with φ̂ still at tier 2's 0 in the strictly neutral water (no level there
// known yet), so A⁺ started at 2e11 mol/m³ against F⁻'s 469, and Newton's linear solve failed (15.4
// digits lost). From φ̂ by the bulk's neutrality it converged, and the slow couple (k₀ 4e-15, its rate
// 8e-32 mol/(m²·s), under every row's floor) kept the inventory the start had chained from the left
// electrode's V at the right's, 1.39 RT off: slowGroups refused it. From the V Newton found, every
// couple at rest (Loose-ends 3, item 4: steady's neutralStart retry, 93–110 iterations over 5–6 runs).
// Since dec6-fixes the first start has both: φ̂ by neutrality in the water, which tier 2 placed blind
// (start.js 3a), and the left electrode's V from the couples' chain (floatingVoltages): 15 iterations, 2 runs.
test('a cold start\'s charged levels set by reactions take φ̂ from neutrality, and a floating electrode its V from the couples\' chain: 1.x\'s fuzzer cell at equilibrium, in any listing, from the first start', () => {
  const VL = (22363 - 25802) / FARADAY;
  for (const order of ['as written', 'species reversed', 'reactions reversed']) {
    const m = compile(fuzzerCell(order)), r = solve(m, null);
    assert.ok(r.ok, `${order}: ${r.reason}`);
    assert.equal(r.diagnostics.neutralStart, undefined, order);
    assert.ok(r.diagnostics.iterations <= 30, `${order}: ${r.diagnostics.iterations} iterations`);
    const sol = solution(m, r.state);
    assert.ok(Math.abs(sol.terminals.left.V - VL) < 1e-9, `${order}: V_L ${sol.terminals.left.V} for ${VL}`);
    // the water at the couples' equilibrium: A⁺ holds F⁻'s charge, G³⁺ and AG⁴⁺ crowded out
    const g = sol.x.findIndex((x) => x > 2e-6);
    assert.ok(Math.abs(sol.c['A+'][g] / sol.c['F-'][g] - 1) < 1e-12 && sol.c['G3+'][g] < 1e-20 && sol.c['AG4+'][g] < 1e-15, `${order}: ${JSON.stringify(Object.fromEntries(Object.entries(sol.c).map(([k, v]) => [k, v[g]])))}`);
  }
});
