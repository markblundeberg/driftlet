// Refusals whose words weren't true (2.0/refusal-audit: of 22 refusals at advance's defaults in the promise
// fuzzer's long run, 19 said something untrue), each on its fuzzer case at its drawn numbers
// (refusal-fixtures.js). A1, a first step too short, is test/advance-opening.test.js.
// A2. A current zero by construction refused on its estimate: react 72, a strictly neutral cell with one bath
//     contact and a far end that passes nothing, its left current −1.7e-15 A/m², a cold chain of three frames
//     refused at the second, "its estimated error −4.67e-8 A/m² … 333× its scale … and 21.9× was carried in".
//     The estimate was the Ramo reading's response to the carried error's inconsistent part; by Kirchhoff the
//     current is zero at every instant, and is now read so (state-current.js, zeroed).
// A3. "Over the promised 3×" at 2.07×, "343× carried in" from a state that had passed at 1.52×: the carried-in
//     ratio left out the resolution the promise's scale counts. Now it is the previous call's own end ratio,
//     and a call within 3× is ok whatever came in (cell 42, a 14-call chain refused at its fifth).
// A4. The cold hint ("solve(model, null) at the drive and advance from its state") on any step failure from a
//     null state, a free junction's after 99,989 accepted steps: now only in its first steps, fewer than 100
//     accepted (the cold-starts piece's rule, 3110a27, which this branch's own, a c0 never hinted, gave way to:
//     an iron cell from its c0 relaxes the cold guess's double layers in its first steps; test/cold-starts).
// B. A spent budget said neither that its steps had passed nor what would do.
// C2. A current over its promise after a jump that no rerun reaches (react 65): its words name currentAtol.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { families, rng, hash } from '../bench/families.js';
import { drawn } from './refusal-fixtures.js';

// a drawn chain at advance's defaults (its own rtol and numerics), each call from the last; extra numerics
// merged into every call. → { ok, n (calls run), last (the last ok result), r (the refused one, if any), results }
function chain(name, numerics = {}, upTo = Infinity) {
  const rec = drawn[name], dev = compile(rec.def), sc = rec.scenario;
  let from = null;
  if (sc.start) { const s = dev.solve(sc.start); assert.ok(s.ok, `${name} start: ${s.reason}`); from = s; }
  const results = [];
  for (const call of sc.calls.slice(0, upTo)) {
    const r = dev.advance({ ...(from && { from }), to: call.to, ...call.controls, rtol: rec.rtol, numerics: { ...(rec.numerics ?? {}), ...numerics }, ...(call.record && { record: { times: call.record } }) });
    results.push(r);
    if (!r.ok) return { ok: false, n: results.length, last: from, r, results };
    from = r;
  }
  return { ok: true, n: results.length, last: from, results };
}

test('a strictly neutral cell whose only current-carrying contact passes nothing by Kirchhoff: its chain of frames runs, its current read as 0 with no error', () => {
  const c = chain('react 72');
  assert.ok(c.ok, `call ${c.n}: ${c.r?.reason}`);
  for (const r of c.results) {
    const T = r.terminals.left;
    assert.equal(T.current, 0);
    assert.equal(T.currentError, 0);
    assert.equal(T.currentResolution, 0);
  }
  // the same stretch as one call agrees with the chain's end state, its states' promise kept in both
  const rec = drawn['react 72'], dev = compile(rec.def), one = dev.advance({ to: rec.scenario.calls[2].to, rtol: rec.rtol });
  assert.ok(one.ok, one.reason);
  for (const r of [one, c.last]) assert.ok(!(r.diagnostics.currentPromise.state?.ratio > 3), JSON.stringify(r.diagnostics.currentPromise.state));
});

test('a chain carries in its error on the scale the promise passed it at: each call\'s carriedIn is the call before\'s end ratio, and the chain runs', () => {
  const c = chain('cell 42');
  assert.ok(c.ok, `call ${c.n}: ${c.r?.reason}`);
  // the state's reading is the same reading at the seam (constant controls, no jump): carried in at the ratio
  // the call before ended on, its resolution in the scale (343× and 1.52× at semi 18's 12th call before)
  for (let k = 1; k < c.results.length; k++) {
    const before = c.results[k - 1].diagnostics, now = c.results[k].diagnostics;
    if (before.rerun || JSON.stringify(c.results[k - 1].state.controls) !== JSON.stringify(c.results[k].state.controls)) continue;
    const p = before.currentPromise, end = Math.max(...Object.values(c.results[k - 1].terminals).map((T) => Math.abs(T.currentError) / (drawn['cell 42'].rtol * Math.abs(T.current) + 1e-10 + T.currentResolution)));
    assert.ok(Math.abs(now.currentPromise.carriedIn - end) <= 0.02 * end + 1e-12, `call ${k + 1}: carried in ${now.currentPromise.carriedIn}, the call before ended at ${end} (${p.ratio})`);
  }
});

test('a step failure from a null state names the cold start only in its first steps: not a free junction\'s after hundreds of them', () => {
  // junction 93, a free junction from its c0 at rtol 1.9e-8, its budget spent at 9.8 ms after 99,989 accepted
  // steps (here a budget of 400, every attempt accepted but a few): no "solve(model, null) at the drive"
  const c = chain('junction 93', { maxAttempts: 400 }, 1);
  assert.equal(c.ok, false);
  assert.match(c.r.detail, /^step budget exhausted/);
  assert.doesNotMatch(c.r.detail, /from a null state|solve\(/);
  assert.ok(c.r.diagnostics.accepted >= 100, `${c.r.diagnostics.accepted} accepted`);
  // a cold start failing in its first instants still names it (mos 49's device, from null)
  const rec = drawn['mos 49'];
  assert.ok(rec.def.regions.every((x) => x.c0 === undefined));
  const r = compile(rec.def).advance({ to: 1e-3, V: { right: 0 }, rtol: rec.rtol, numerics: { maxAttempts: 2 } });
  assert.equal(r.ok, false);
  assert.match(r.detail, /\(from a null state, its first steps follow the cold guess's relaxation: dev\.solve\(\{ V: … \}\) at the drive and advance from its result\)$/);
});

test('a spent budget says its steps were being accepted, how far they got, and what reaches further: and that does', () => {
  const rec = drawn['react 72'], dev = compile(rec.def), call = { to: rec.scenario.calls[0].to, rtol: rec.rtol };
  const r = dev.advance({ ...call, numerics: { maxAttempts: 120 } });
  assert.equal(r.ok, false);
  assert.match(r.detail, /^step budget exhausted at t=\S+ \(last accepted step of .* s: local error ratio .*\); of the 120 attempts \(numerics\.maxAttempts\), (\d+) were accepted steps and (\d+) rejected, to t=\S+ of to=0\.204403: the steps were being accepted, and the budget, not a failing step, stopped the call, its steps (\S+) s at the budget's half-way mark and (\S+) s at its end: a larger numerics\.maxAttempts reaches further, or a looser rtol, the steps going about as rtol\^\(−1\/2\); a run paused partway, its state kept, as 1\.x's maxSteps paused one, is budgetMs's \(ok, done: false\), a page's frame$/);
  const [, acc, rej, h1, h2] = r.detail.match(/(\d+) were accepted steps and (\d+) rejected.*its steps (\S+) s at the budget's half-way mark and (\S+) s at its end/);
  assert.equal(+acc + +rej, 120);
  assert.equal(+acc, r.diagnostics.accepted);
  assert.ok(+h2 > +h1, `the steps growing: ${h1} → ${h2}`);
  // the default budget reaches to
  const enough = dev.advance(call);
  assert.ok(enough.ok, enough.reason);
});

test('a budget spent in a current\'s rerun says it was the rerun, what set it off, and that currentAtol loosens its cap', () => {
  // mos 49: its first run reaches to in 14,229 steps with its current 67× its scale (currentAtol's) at a record
  // time; the rerun, its steps capped to that current's e-fold time, spent 99,986 steps to a fifth of the way.
  // currentAtol 1e-8 A/m² runs with no rerun (2.0/refusal-audit's B1). Here a budget of 20,000.
  const c = chain('mos 49', { maxAttempts: 20000 });
  // (the first run stands: its error is small beside the 3·10⁸ A/m² the switch passed. The failed rerun's words are kept beside it)
  assert.ok(c.ok, c.r?.reason);
  assert.match(c.last.diagnostics.rerun.failed, /^step budget exhausted at t=.*, in the call's rerun: its first run reached to in \d+ steps with (left|right)'s current .*× its scale .* and the rerun's steps were capped to that current's e-fold time, which follows its scale: the steps were being accepted, .*: a larger currentAtol, or rtol, loosens the cap; or a larger numerics\.maxAttempts reaches further/);
  const fixed = chain('mos 49', { maxAttempts: 20000, currentAtol: 1e-8 });
  assert.ok(fixed.ok, fixed.r?.reason);
  // and a chain's call after a rerun, its state carrying the cap on (cell 42's fifth call reruns): the sixth at
  // a budget of 4, too few without the cap as well, says its steps were capped and why (mos 138's third call of 13 spent its budget so, unsaid)
  const five = chain('cell 42', {}, 5);
  assert.ok(five.ok && five.results[4].diagnostics.rerun && five.last.state.carried.capped, 'cell 42\'s fifth call reruns and carries its cap on');
  const rec = drawn['cell 42'], call = rec.scenario.calls[5];
  const r = compile(rec.def).advance({ from: five.last, to: call.to, ...call.controls, rtol: rec.rtol, numerics: { maxAttempts: 4 } });
  assert.equal(r.ok, false);
  assert.match(r.detail, /, its steps capped to a current's e-fold time, a rerun's cap the state carried on from an earlier call \(state\.carried\.capped\), which follows the current's scale: .*a larger currentAtol, or rtol, loosens the cap/);
});

test('a jump that takes a current from large to small doesn\'t end the chain on the error the large one left: it is said, and currentAtol takes the warning away', () => {
  // react 65: at its 22nd call a jump takes its current from 121 to −3.4 A/m²; the error carried in, 0.25× the scale before it,
  // is 9× the scale after (against a run at rtol/100, 8.5–8.9×: true), and the three reruns leave it there. 2.8.0 refused
  const c = chain('react 65'), said = (q) => q.results.flatMap((r, k) => r.warnings.filter((w) => w.code === 'advance.accuracy').map((w) => ({ ...w, call: k + 1 })));
  assert.ok(c.ok && c.n === 33, `call ${c.n}: ${c.r?.reason}`);
  const all = said(c), [w] = all;
  assert.ok(w.call === 22 && w.ratio > 8 && w.ratio < 10 && w.largest > 120 && w.note, JSON.stringify(w));
  const fixed = chain('react 65', { currentAtol: Math.abs(w.error) / 2 });
  assert.ok(fixed.ok && said(fixed).length < all.length && !said(fixed).some((x) => x.call === 22), `call ${fixed.n}: ${fixed.r?.reason}`);
});

// A cold call at a held current starts from the device at rest; where no rest is found (stress's react 3: solutions that complex in three regions, an electrode in one at no
// current) it says so. In 2.6.0 and 2.7.0 it threw "Cannot access 'time' before initialization": the refusal read how far the run had got before there was a run.
test('a cold call whose device finds no rest refuses, in words', () => {
  const r = compile(families.react(rng(hash('react') + 3)).def).advance({ by: 0, promise: false });
  assert.ok(!r.ok, 'this device has a rest now: this test needs one that has none');
  assert.match(r.reason, /couldn't find this device at rest, with no current, where a run at a set current starts/);
});

// A double layer's capacitance cut to a third at once keeps its charge, so puts 2 V more across a zinc face: a rate of 1e25
// mol/(m²·s), whose steps are lost to rounding. "Change the drive more gently" was no help to whoever moved a hardware slider.
test('a run an edit threw is told what does work, and it does: a solve on the edited device, or the edit in smaller ones', () => {
  const dev = compile(families.echem(rng(hash('echem') + 1)).def), face = 'cell|counter', C = dev.definition.interfaces[face].capacitance.C;
  const edited = (from, f) => { const next = dev.edit({ [`interfaces/${face}/capacitance/C`]: f * C }), c = next.carry(from); assert.ok(c.ok, c.reason); return { next, c }; };
  const rest = dev.solve(), { next, c } = edited(rest, 0.3), by = 1e-3, promise = false, run = next.advance({ from: c, by, promise });
  assert.equal(run.code, 'advance.stopped', 'should it run one day, this test has done its work');
  assert.match(run.fix, /solve on the edited device before running on, from: dev\.solve\(\{ from \}\), or make the edit in smaller ones/);
  const settled = next.solve({ from: c });
  assert.ok(settled.ok && next.advance({ from: settled, by, promise }).ok);
  let s = rest;
  for (const f of [0.7, 0.5, 0.4, 0.3]) { const { next: n, c: from } = edited(s, f); s = n.advance({ from, by, promise }); assert.ok(s.ok, `×${f}: ${s.reason}`); }
});
