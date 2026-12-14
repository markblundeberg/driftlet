// What a device with no steady state is told, and how soon: a proof where there is one, the limiting current where that is
// what ran out, and otherwise a bounded amount of work. (test/endless-fixtures.js: each device's lack of one is the fixture's
// own, by a conserved amount or a closed form.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { live, semiconductor, units } from '../src/kit.js';
import { CompiledDevice } from '../src/api.js';
import { operatorWork } from '../src/operator.js';
import { diode } from './worker-fixtures.js';
import { rng } from '../bench/families.js';
import { endless } from './endless-fixtures.js';

const drawn = (kind, seed) => { const x = endless[kind](rng(seed * 7919 + 13)); return { ...x, dev: compile(x.def) }; };

test('light that makes what nothing takes back: no steady state, said before any solving, whatever the rate', () => {
  for (const kind of ['made', 'half', 'holes', 'starved']) for (let seed = 0; seed < 20; seed++) {
    const { dev, call } = drawn(kind, seed), before = operatorWork.factorizations, r = dev.solve(call);
    assert.equal(r.code, 'steady.filling', `${kind} ${seed}: ${r.ok ? 'answered' : r.reason}`);
    assert.equal(operatorWork.factorizations, before, `${kind} ${seed}: without a factor`);
  }
});

test('and it is so: run in time, the amount goes up at the light\'s rate', () => {
  // holes made in silicon whose contacts pass electrons alone: their number is the light's rate times the time
  const G = 1e-3, L = 1e-6, end = { V: 0, terminal: 'e-', phi: { type: 'pinned', zeroCharge: 0 }, species: { 'e-': 'equilibrium', 'h+': 'blocked' } };
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'a', material: 'Si', length: L, donors: units.perCm3(1e17) }], contacts: { left: end, right: { ...end } }, light: { sun: { material: 'Si', rate: G } } });
  const r = dev.solve();
  assert.match(r.reason, /the light 'sun' keeps making holes/);
  const dark = dev.solve({ light: 0 });
  assert.equal(dark.ok, true, dark.detail);
  const total = (s) => s.x.slice(1).reduce((t, x, k) => t + ((x - s.x[k]) * (s.c['h+'][k] + s.c['h+'][k + 1])) / 2, 0);
  const on = dev.advance({ from: dark, light: 1, by: 1e-3, promise: false });
  assert.equal(on.ok, true, on.detail);
  assert.ok(Math.abs((total(on) - total(dark)) / (G * L * 1e-3) - 1) < 1e-6, `${total(on) - total(dark)} mol/m² of holes, ${G * L * 1e-3} made`);
  // (a way out, at either contact or by recombination, and there is one)
  for (const more of [{ 'contacts/right': { ...end, species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } } } }, { bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }] }]) {
    const open = dev.edit(more).solve();
    assert.equal(open.ok, true, `${JSON.stringify(more)}: ${open.detail}`);
  }
});

test('a current past a salt\'s limit names the limit, films behind barriers or no: the closed form, within 3%', () => {
  let named = 0;
  for (const seed of [0, 5, 6, 8, 17, 20, 28, 31]) {
    const { dev, call, over } = drawn('limit', seed), r = dev.solve(call), limit = call.I.right / Math.abs(over);
    assert.equal(r.ok, false);
    if (r.code !== 'limit.depleted') continue;
    named++;
    const about = Number(/at about (-?[\d.]+(?:e-?\d+)?)/.exec(r.reason)[1]);
    assert.ok(Math.abs(about / limit - 1) < 0.03, `${seed}: ${about} against ${limit}`);
  }
  assert.equal(named, 8);
});

test('where nothing says why, a refusal\'s work is bounded by what its tries have needed', () => {
  // (in thousands of passes over the rows: steady.js TRY: a cold start's shares in the dark add to 2,400, after the policy's own work)
  for (const [kind, seed] of [['limit', 1], ['limit', 16], ['limit', 37]]) {
    const { dev, call } = drawn(kind, seed), at = () => operatorWork.work / 30, before = at(), r = dev.solve(call);
    assert.equal(r.ok, false);
    assert.ok(r.diagnostics.iterations < 1200, `${kind} ${seed}: ${r.diagnostics.iterations} iterations`);
    assert.ok(at() - before < 4e6, `${kind} ${seed}: ${(at() - before).toPrecision(3)} passes' worth of factors`);
  }
});

test('live() asks once for a refusal: the warm solve has tried the cold start a second would', async (t) => {
  // a diode asked for a reverse current no junction passes: nothing of the state's is conserved, so the solve from it falls back on
  // the device's own cold start, and refuses for both
  const l = live(diode()), real = CompiledDevice.prototype.solve;
  await l.ready;
  let solves = 0;
  CompiledDevice.prototype.solve = function (...a) { solves++; return real.apply(this, a); };
  t.after(() => { CompiledDevice.prototype.solve = real; });
  const { result, info } = await l.set({ I: { right: -1 } });
  assert.ok(info.failed && result.ok, 'refused, the last answer kept');
  assert.equal(solves, 1);
  // (and goes on from where it was)
  assert.equal((await l.set({ V: { right: 0.3 } })).info.failed, false);
});
