// branch's budgetMs (1.x's #87, decided for 2.0 on 1 Dec): a trace a page can't wait for, in frames. Once
// the budget is spent, between steps, at a point a continuation can start from (its stability mark
// decided, certified at fixed drive), the trace ends ok: true, done: false, with its points so far, each
// with its state, and the warning 'branch.budget', "budget spent, not refused", naming how to go on: from
// the last point along the same parameter, branch({ from: br, terminal, to, budgetMs }). That point's state
// carries the trace's own (state.branch: its tangent, its step, the start's drive, its scales, its mark),
// so the call from it continues the trace rather than starting a new one: past a fold a new trace from
// the last point would set off toward to, back along the leg it came by. With no budget the clock is
// never read and nothing changes. The clock is performance.now(), mocked to tick 1 ms a read, so
// budgetMs 0 is one step a call.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile as compile2 } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { branch } from '../src2/branch.js';
import { compile } from '../src2/index.js';
import { semiconductor, ohmic, units } from '../src2/kit.js';
import { switchDevice, brusselator } from './branch-fixtures.js';

const ticking = (t) => {
  const clock = { reads: 0 };
  t.mock.method(performance, 'now', () => clock.reads++);
  return clock;
};
// a chain of one-step calls (budgetMs 0): its points, each call's first the last one's last, and events
function chain(model, start, opts) {
  let br = branch(model, start, { ...opts, budgetMs: 0 }), calls = 1;
  const points = [...br.points], events = br.events.filter((e) => e.kind !== 'end');
  while (br.ok && br.diagnostics.budget?.stopped && calls < 2000) {
    br = branch(model, br.points.at(-1).state, { ...opts, budgetMs: 0 });
    assert.ok(br.ok, br.reason);
    points.push(...br.points.slice(1));
    events.push(...br.events.filter((e) => e.kind !== 'end'));
    calls++;
  }
  return { br, points, events, calls };
}
const kinds = (events) => events.map((e) => e.kind);

test('branch budgetMs through two folds and a Hopf point: a chain of one-step calls retraces the straight trace, its points and its events', (t) => {
  const clock = ticking(t);
  // The switch's S (test2/branch.test.js): up to the upper fold at 0.5 V, back along the middle leg past
  // the lower at 0.3 V, then on to 1 V; the Brusselator's Hopf point at 0.3 V.
  const S = switchDevice(), B = brusselator();
  for (const [name, def, records, to, slack] of [['switch', S.def, S.records, 1, 1e-11], ['Brusselator', B.def, B.records, 0.6, 1e-14]]) {
    const model = compile2(def, { records }), start = solve(model, null).state;
    const reads = clock.reads, straight = branch(model, start, { to });
    assert.equal(straight.ok, true, straight.reason);
    assert.equal(clock.reads, reads, 'with no budget the clock is never read');
    const c = chain(model, start, { to });
    assert.equal(c.br.ok, true, c.br.reason);
    assert.equal(c.br.end, straight.end);
    assert.ok(c.calls > 10, `${name}: ${c.calls} calls`);
    assert.equal(c.points.length, straight.points.length, `${name}: ${c.points.length} points against ${straight.points.length}`);
    // to rounding: each continuation builds its operator plans afresh (the straight call reuses its own),
    // the first difference 9e-16 of a thermal unit in a state at the switch's point 43, which its folds
    // grow to 2.5e-13 V in the points beside them; the Brusselator's chain is the straight trace bit for bit
    // (a mark beside a fold, its zero mode within its bar, can be undecided on one side of a rounding and
    // decided on the other: such a point may differ, decided against undecided, never in a decided count)
    const flips = [];
    c.points.forEach((P, k) => {
      const Q = straight.points[k];
      assert.ok(Math.abs(P.V - Q.V) <= slack, `${name}, point ${k}: ${P.V} against ${Q.V} V`);
      assert.equal(P.certified, Q.certified, `${name}, point ${k}`);
      if (P.growing !== Q.growing) {
        assert.ok(P.growing === null || Q.growing === null, `${name}, point ${k}'s growing modes: ${P.growing} against ${Q.growing}`);
        flips.push([k, P.V]);
      }
    });
    assert.ok(flips.length <= 2 && flips.every(([, V]) => Math.min(Math.abs(V - 0.3), Math.abs(V - 0.5)) < 1e-3), `${name}: marks undecided on one side only at ${JSON.stringify(flips)}`);
    const se = straight.events.filter((e) => e.kind !== 'end');
    assert.deepEqual(kinds(c.events), kinds(se));
    c.events.forEach((e, k) => assert.ok(e.located === se[k].located && Math.abs(e.V - se[k].V) <= slack, `${name}: ${e.kind} at ${e.V} against ${se[k].V}`));
  }
});

test('branch budgetMs through the facade: done false, the points so far, "budget spent, not refused" and how to go on; from: br continues, and another to is a new trace', (t) => {
  const clock = ticking(t);
  const diode = compile({
    version: 2, T: 300, library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: units.nm(1), hmax: units.nm(20) },
  });
  const eq = diode.solve(), straight = diode.branch({ from: eq, to: 0.5 });
  assert.equal(straight.ok && straight.done, true, straight.reason);
  assert.equal(clock.reads, 0);
  assert.equal(diode.branch({ from: eq, to: 0.5, budgetMs: Infinity }).done, true);
  assert.equal(clock.reads, 0, 'nor with an infinite budget');
  const first = diode.branch({ from: eq, to: 0.5, budgetMs: 0 });
  assert.equal(first.ok, true, first.reason);
  assert.equal(first.done, false);
  assert.equal(first.points.length, 2);
  assert.equal(first.state, first.points[1].state);
  const said = first.warnings.find((w) => w.code === 'branch.budget');
  assert.ok(said, JSON.stringify(first.warnings));
  assert.match(said.message, /^budget spent, not refused: the trace stopped at V = \S+ V \(point 1 of the trace\) after 1 ms \(budgetMs 0\), short of to \(0\.5 V\); its points so far are returned \(done: false\): continue from the last point along the same parameter with branch\(\{ from: br, terminal: 'right', to: 0\.5, budgetMs \}\)/);
  assert.equal(first.events.at(-1).kind, 'end');
  assert.match(first.end, /^budget spent at /);
  // the chain through the facade: from: br each time
  let br = first, calls = 1;
  const points = [...first.points];
  while (!br.done && calls < 200) { br = diode.branch({ from: br, to: 0.5, budgetMs: 0 }); assert.equal(br.ok, true, br.reason); points.push(...br.points.slice(1)); calls++; }
  assert.equal(points.length, straight.points.length);
  points.forEach((P, k) => assert.ok(Math.abs(P.V - straight.points[k].V) <= 1e-14 && Math.abs(P.terminals.right.current - straight.points[k].terminals.right.current) <= 1e-12 * Math.abs(straight.points[k].terminals.right.current) + 1e-20, `point ${k}`));
  // another to from the stopped point is a new trace, from its own drive
  const other = diode.branch({ from: first, to: 0.2 });
  assert.equal(other.ok, true, other.reason);
  assert.equal(other.points[0].V, first.points[1].V);
  assert.equal(other.end, 'reached to (0.2 V)');
  for (const bad of [-1, NaN, '12']) assert.throws(() => diode.branch({ from: eq, to: 0.5, budgetMs: bad }), (e) => e.name === 'CallError' && /^branch: budgetMs is a wall-time budget in ms, a number ≥ 0 \(Infinity for none\)/.test(e.message), String(bad));
});
