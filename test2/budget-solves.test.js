// A budgeted advance holds its budget past its steps too: the solves it takes after them (advance.runaway's
// limiting current, the rest check's state, a divergence's diagnosis) take what's left of the budget,
// strictly (no Newton round whole), and a finding cut short is said unread, never guessed. Before,
// steps.html's cell past Sand's τ, budgetMs 60, took 5.5 s: the runaway's limit, a steady ramp in the
// held current, ran whole once the 8 steps it needs fit in the frame (demo-f7's finding 3).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { bath, half, aqueous, metal, ohmic, IONS, WATER_EPSR } from '../src2/kit.js';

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
  assert.match(w.message, /its limiting current unestimated: the call's budget \(budgetMs 1500\) was spent first/);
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
  assert.ok(ms < budgetMs + 500, `${ms.toFixed(0)} ms for budgetMs ${budgetMs}`);
  if (r.ok) {
    // (a machine slow enough that the steps alone fill the budget stops before the failure: the frame held)
    assert.equal(r.done, false);
    t.diagnostic(`the steps filled the budget before the failure (t = ${r.diagnostics.lastTime}): the diagnosis wasn't reached`);
    return;
  }
  assert.match(r.reason, /^left's V diverges under its held current: Fe3\+ at face 'Pt\|still solution' is \d\.\d\de-\d+ of its most in the device, exhausted by the reaction there, the mark of a held current past a transition time \(Sand's/);
  assert.match(r.reason, /whether any steady state holds this current, which a steady solve from there tells, is unchecked: the call's budget \(budgetMs 1800\) was spent first/);
});

// (the budget read on a counting clock, each read of performance.now one ms later than the last, so
// where it cuts the steps is fixed. Past Sand's τ the steps collapse, and attempts 98 to 110 follow an
// accepted step that left the clock unchanged (t = 0.17694301336974977, steps of 1.1e-17 to 1.7e-18 s,
// under its resolution of 2.8e-17): a budget of 97 to 109 reads ran out on one of them (95 and under,
// before the failure: the frame held), and the reason was "step size underflows … the accepted step of 5.64e-18 s leaves the clock unchanged … singular
// Schur complement", no reactant named, where 96 and 110 named Fe³⁺ exhausted. CI's node 26 and node 24
// runners met it on the wall clock, once each, with steps of 5.64e-18 and 1.73e-18 s: refusals-d)
test('a budgeted advance past Sand\'s τ, cut wherever its steps collapse: every reason names the reactant exhausted (a counting clock: deterministic)', (t) => {
  const dev = cell({ phi: 'uncharged' });
  const s = dev.advance({ from: dev.solve({ I: { left: 0 } }), to: 0.98 * tau, I: { left: -i }, promise: false });
  let reads = 0, clockUnchanged = 0;
  t.mock.method(globalThis.performance, 'now', () => reads++);
  for (const budgetMs of [96, 99, 103, 107, 112]) {
    reads = 0;
    const r = dev.advance({ from: s, to: 1.3 * tau, I: { left: -i }, promise: false, budgetMs });
    assert.equal(r.ok, false, `budgetMs ${budgetMs}: ok at t = ${r.diagnostics?.lastTime}`);
    assert.match(r.reason, /^left's V diverges under its held current: Fe3\+ at face 'Pt\|still solution' is \d\.\d\de-\d+ of its most in the device, exhausted by the reaction there, the mark of a held current past a transition time \(Sand's/, `budgetMs ${budgetMs}`);
    assert.match(r.reason, new RegExp(`is unchecked: the call's budget \\(budgetMs ${budgetMs}\\) was spent first`), `budgetMs ${budgetMs}`);
    if (/the accepted step of [\d.e-]+ s leaves the clock unchanged/.test(r.reason)) clockUnchanged++;
  }
  // (the cuts reached the exit that went undiagnosed: should the reads per attempt change, the window moves,
  // and this says so rather than passing on budgets that miss it)
  assert.ok(clockUnchanged >= 2, `${clockUnchanged} of the budgets cut on an accepted step that left the clock unchanged`);
});

test('steady\'s strict budget, advance\'s for its solves: no Newton round runs whole, where a page\'s solve keeps its first', async () => {
  // (budgetMs 0: a page's budgeted solve still makes progress, its first round whole; advance's solves after
  // its steps are optional findings, so theirs stops at the first iteration's clock read)
  const { translate } = await import('../src2/api-definition.js');
  const { compile: compileModel } = await import('../src2/compile.js');
  const { solve } = await import('../src2/steady.js');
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
