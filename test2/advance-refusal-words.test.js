// Refusals whose words weren't true (2.0/refusal-audit: of 22 refusals at advance's defaults in the promise
// fuzzer's long run, 19 said something untrue), each on its fuzzer case at its drawn numbers
// (refusal-fixtures.js). A1, a first step too short, is test2/advance-opening.test.js.
// A2. A current zero by construction refused on its estimate: react 72, a strictly neutral cell with one bath
//     contact and a far end that passes nothing, its left current −1.7e-15 A/m², a cold chain of three frames
//     refused at the second, "its estimated error −4.67e-8 A/m² … 333× its scale … and 21.9× was carried in".
//     The estimate was the Ramo reading's response to the carried error's inconsistent part; by Kirchhoff the
//     current is zero at every instant, and is now read so (state-current.js, zeroed).
// A3. "Over the promised 3×" at 2.07×, "343× carried in" from a state that had passed at 1.52×: the carried-in
//     ratio left out the resolution the promise's scale counts. Now it is the previous call's own end ratio,
//     and a call within 3× is ok whatever came in (cell 42, a 14-call chain refused at its fifth).
// A4. The cold hint ("solve(model, null) at the drive and advance from its state") on any step failure from a
//     null state: told to a free junction from its c0, whose relaxation is the question asked.
// B. A spent budget said neither that its steps had passed nor what would do.
// C2. A current over its promise after a jump that no rerun reaches (react 65): its words name currentAtol.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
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

