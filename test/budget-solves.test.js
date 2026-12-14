// A budgeted advance holds its budget past its steps too: the solves it takes after them (advance.runaway's
// limiting current, the rest check's state, a divergence's diagnosis) take what's left of the budget,
// strictly (no Newton round whole), and a finding cut short is said unread, never guessed. Before,
// steps.html's cell past Sand's τ, budgetMs 60, took 5.5 s: the runaway's limit, a steady ramp in the
// held current, ran whole once the 8 steps it needs fit in the frame (demo-f7's finding 3).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { bath, half, aqueous, metal, ohmic, IONS, WATER_EPSR } from '../src/kit.js';

const T = 298.15, iron = half('Fe3+ + e- = Fe2+'), L = 100e-6, c = 1;
const E0 = (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY;
const bulk = { 'K+': 1000, 'H+': 100, 'Cl-': 1105, 'Fe3+': c, 'Fe2+': c };
const she = -(IONS['Cl-'].mu0 + GAS_CONSTANT * T * Math.log(bulk['Cl-'] / 1000)) / FARADAY;
// steps.html's cell: Fe³⁺/Fe²⁺ at a Pt face, 1 mM each in 1 M KCl, still solution 100 µm to a stirred bath
const cell = (face) => compile({
  T, library: [aqueous(['K+', 'H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 4e-6 }, { name: 'still solution', material: 'water', length: L, c0: bulk }],
  interfaces: { 'Pt|still solution': { ...face, reactions: [{ ...iron, k0: 0.05, alpha: 0.5 }] } },
  contacts: { left: ohmic({ carriers: ['e-'] }), right: bath(bulk, { reference: 'Cl-', offset: she }) },
  grid: { hmin: 2e-9, hmax: L / 60, ratio: 1.1 },
});
const i = 5, tau = (Math.PI * IONS['Fe3+'].D * c * c * FARADAY * FARADAY) / (4 * i * i); // Sand's τ at 0.5 mA/cm², 0.177 s

test('advance.runaway inside a budget: its limiting current\'s solve takes what the steps left, and the warning says the limit went unestimated', () => {
  const dev = cell({ capacitance: { C: 0.2, zeroCharge: E0 }, diffuse: { epsr: WATER_EPSR } });
  const s = dev.advance({ from: dev.solve({ I: { left: 0 } }), to: tau, I: { left: -i }, promise: false });
  // (the 8 steps past τ take ~60 ms here, the limit's steady ramp 5 s: a budget of 1.5 s fits the first
  // with room on a loaded machine and not the second)
  const budgetMs = 1500, t0 = performance.now();
  const r = dev.advance({ from: s, to: 1.1 * tau, I: { left: -i }, promise: false, budgetMs });
  const ms = performance.now() - t0;
  assert.ok(r.ok && r.done, r.reason ?? `stopped at t = ${r.diagnostics.lastTime}`);
  const w = r.warnings.find((x) => x.code === 'advance.runaway');
  assert.ok(w, `no advance.runaway: ${r.warnings.map((x) => x.code)}`);
  assert.equal(w.limit, null);
  assert.equal(w.limitUnread, 'budget');
  assert.match(w.detail, /its limiting current unestimated: the call's budget \(budgetMs 1500\) was spent first/);
  // (strict: past its budget by one Newton iteration at most, ~5 ms here; before, 5.5 s)
  assert.ok(ms < budgetMs + 500, `${ms.toFixed(0)} ms for budgetMs ${budgetMs}`);
});

test('a budgeted advance that fails past Sand\'s τ: its diagnosis\'s solve takes what the steps left, and the reason still names the reactant exhausted', (t) => {
  const dev = cell({ phi: 'uncharged' });
  const s = dev.advance({ from: dev.solve({ I: { left: 0 } }), to: 0.98 * tau, I: { left: -i }, promise: false });
  // (from 0.98τ the steps reach the failure in ~1.1 s, 27 of them, and the diagnosis's steady solve takes
  // 2.5 s more unbudgeted, its reason then "the steady ramp also found depletion there")
  const budgetMs = 1800, t0 = performance.now();
  const r = dev.advance({ from: s, to: 1.3 * tau, I: { left: -i }, promise: false, budgetMs });
  const ms = performance.now() - t0;
  // (unbudgeted, 1.8 s past it here; a slow CI machine took 0.6)
  assert.ok(ms < budgetMs + 1000, `${ms.toFixed(0)} ms for budgetMs ${budgetMs}`);
  if (r.ok) {
    // (a machine slow enough that the steps alone fill the budget stops before the failure: the frame held)
    assert.equal(r.done, false);
    t.diagnostic(`the steps filled the budget before the failure (t = ${r.diagnostics.lastTime}): the diagnosis wasn't reached`);
    return;
  }
  assert.match(r.detail, /^left's V diverges under its held current: Fe3\+ at face 'Pt\|still solution' is \d\.\d\de-\d+ of its most in the device, exhausted by the reaction there, the mark of a held current past a transition time \(Sand's/);
  assert.match(r.detail, /whether any steady state holds this current, which a steady solve from there tells, is unchecked: the call's budget \(budgetMs 1800\) was spent first/);
});

// (the budget read on a counting clock, each read of performance.now one ms later than the last, so
// where it cuts the steps is fixed. Past Sand's τ the steps collapse under the clock's resolution, 1.1e-17 to 1.7e-18 s
// where it is 2.8e-17, and a budget of 97 to 109 reads runs out on one of them: the frame goes on as one call would, to the
// refusal that names the reactant, and never says the clock is the trouble)
test('a budgeted advance past Sand\'s τ, cut wherever its steps collapse: every reason names the reactant exhausted (a counting clock: deterministic)', (t) => {
  const dev = cell({ phi: 'uncharged' });
  const s = dev.advance({ from: dev.solve({ I: { left: 0 } }), to: 0.98 * tau, I: { left: -i }, promise: false });
  let reads = 0;
  t.mock.method(globalThis.performance, 'now', () => reads++);
  for (const budgetMs of [96, 99, 103, 107, 112]) {
    reads = 0;
    const r = dev.advance({ from: s, to: 1.3 * tau, I: { left: -i }, promise: false, budgetMs });
    assert.equal(r.ok, false, `budgetMs ${budgetMs}: ok at t = ${r.diagnostics?.lastTime}`);
    assert.match(r.detail, /^left's V diverges under its held current: Fe3\+ at face 'Pt\|still solution' is \d\.\d\de-\d+ of its most in the device, exhausted by the reaction there, the mark of a held current past a transition time \(Sand's/, `budgetMs ${budgetMs}`);
    assert.match(r.detail, new RegExp(`is unchecked: the call's budget \\(budgetMs ${budgetMs}\\) was spent first`), `budgetMs ${budgetMs}`);
    assert.doesNotMatch(r.detail, /leaves the clock unchanged/, `budgetMs ${budgetMs}`);
  }
});

// (each frame goes on on its segment's own clock, no finer than the one call's: begun anew at each, the steps collapsed twice as far)
test('a run past Sand\'s τ in frames of one attempt is refused after about the attempts one call takes', (t) => {
  const dev = cell({ phi: 'uncharged' }), drive = { to: 1.3 * tau, I: { left: -i }, promise: false };
  const s = dev.advance({ from: dev.solve({ I: { left: 0 } }), to: 0.98 * tau, I: { left: -i }, promise: false });
  const tried = (r) => r.diagnostics.accepted + r.diagnostics.rejected, one = dev.advance({ from: s, ...drive });
  let reads = 0, r = s, attempts = 0;
  t.mock.method(globalThis.performance, 'now', () => reads++);
  do { r = dev.advance({ from: r, ...drive, budgetMs: 0 }); attempts += tried(r); } while (r.ok && attempts < 1000);
  assert.ok(!one.ok && !r.ok, `${one.ok}, ${r.ok}`);
  assert.ok(Math.abs(attempts / tried(one) - 1) < 0.2, `${attempts} attempts in frames, ${tried(one)} in one call`);
});

test('steady\'s strict budget, advance\'s for its solves: no Newton round runs whole, where a page\'s solve keeps its first', async () => {
  // (budgetMs 0: a page's budgeted solve still makes progress, its first round whole; advance's solves after
  // its steps are optional findings, so theirs stops at the first iteration's clock read)
  const { translate } = await import('../src/api-definition.js');
  const { compile: compileModel } = await import('../src/compile.js');
  const { solve } = await import('../src/steady.js');
  const model = compileModel(translate({
    T, library: [aqueous(['K+', 'H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 4e-6 }, { name: 'still solution', material: 'water', length: L, c0: bulk }],
    interfaces: { 'Pt|still solution': { phi: 'uncharged', reactions: [{ ...iron, k0: 0.05, alpha: 0.5 }] } },
    contacts: { left: ohmic({ carriers: ['e-'] }), right: bath(bulk, { reference: 'Cl-', offset: she }) },
    grid: { hmin: 2e-9, hmax: L / 60, ratio: 1.1 },
  }).def1);
  const lenient = solve(model, null, { I: { left: -2 * i } }, { budgetMs: 0 });
  const strict = solve(model, null, { I: { left: -2 * i } }, { budgetMs: 0, budgetStrict: true });
  assert.equal(strict.ok, false);
  assert.equal(strict.diagnostics.budget?.spent, true, strict.reason);
  // (rounds counts the round the budget cut, too: strict, the first; lenient, the first whole and the next cut)
  assert.equal(strict.diagnostics.budget.rounds, 1);
  assert.equal(lenient.ok, false);
  assert.ok(lenient.diagnostics.budget?.rounds >= 2, lenient.reason);
});
