// A promised run isn't lost on a current that has fallen to little. What was made of its error while it was large is still there,
// however finely the steps are cut again, and measured against what is left of it, it is past any promise: the run is returned and the error's size
// said (advance.accuracy). That size is held here to the same run a hundred times tighter. The devices are the docs' own.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src/index.js';
import { ohmic, semiconductor, square } from '../src/kit.js';
import { deviceOf } from '../bench/page-devices.js';
import { families, rng, hash } from '../bench/families.js';

const root = new URL('../', import.meta.url).href, ok = (r, what = '') => { assert.ok(r.ok, `${what} ${r.reason} | ${r.detail}`); return r; };
const said = (r) => r.warnings.filter((w) => w.code === 'advance.accuracy');

test('a double layer charged and let go by a square wave: the last of a decay is said, not refused', async () => {
  const d = await deviceOf("electrochemistry: an electrode's double-layer capacitance", root), [term, [, hi]] = Object.entries(d.drives)[0], dev = compile(d.def), rest = ok(dev.solve({ I: { [term]: 0 } })).terminals[term].V, from = ok(dev.solve({ V: { [term]: rest } })), period = 0.3 * d.t;
  const call = { from, by: 2 * period, V: { [term]: square({ low: rest, high: rest + 0.4 * hi, period }) }, record: { every: period / 20 } }, r = ok(dev.advance(call)), tight = ok(dev.advance({ ...call, rtol: 1e-6, promise: false }));
  const [w] = said(r), I = r.trace.terminals[w.terminal], T = tight.trace.terminals[w.terminal], j = r.trace.t.indexOf(w.time), most = Math.max(...I.current.map(Math.abs));
  assert.ok(w.largest <= most * (1 + 1e-9) && Math.abs(w.error) <= 3e-3 * w.largest, JSON.stringify(w));
  // (what it says the error is, is what it is, there and at the rest of the record)
  assert.ok(Math.abs(I.current[j] - T.current[j]) <= 2 * Math.abs(w.error), `${I.current[j]} for ${T.current[j]}, said ${w.error}`);
  I.current.forEach((v, k) => k && assert.ok(Math.abs(v - T.current[k]) <= 3e-3 * most, `${v} for ${T.current[k]} at ${r.trace.t[k]} s`));
});

test('a lit electrode\'s frames go on through its current\'s zero, and the frame that meets it says by how much it is off', async () => {
  const d = await deviceOf('semiconductors: a lit semiconductor in water', root), base = compile(d.def), path = 'interfaces/acid|Si/reactions/0/k0', k0 = base.definition.interfaces['acid|Si'].reactions[0].k0, by = 4.1666666666666667e-7, V = { right: 0.575 };
  const run = (rtol) => { let dev = base, s = ok(dev.solve({ V })); const out = [], on = (light) => { s = ok(dev.advance({ from: s, by, light, V, rtol }), `frame ${out.length + 1}`); out.push(s); };
    for (const light of [1, 1, 1, 0, 0, 0, 1]) on(light);
    for (let k = 1; k <= 14; k++) { const next = dev.edit({ [path]: Number((k0 * 100 ** (k / 14)).toPrecision(5)) }); s = ok(next.carry(s)); dev = next; on(1); }
    return out; };
  const loose = run(1e-3), tight = run(1e-5), I = (r) => r.terminals.right.current;
  assert.ok(loose.some((r, k) => k > 6 && I(r) * I(loose[k - 1]) < 0), 'the current goes through zero');
  assert.ok(loose.some((r) => said(r).length), 'said somewhere');
  loose.forEach((r, k) => { const off = Math.abs(I(r) - I(tight[k])), w = said(r)[0], promised = 3 * (1e-3 * Math.abs(I(tight[k])) + (r.terminals.right.currentResolution ?? 0)); assert.ok(off <= 2 * Math.max(promised, Math.abs(w?.error ?? 0)), `frame ${k + 1}: ${I(r)} for ${I(tight[k])}, said ${w?.error}`); });
});

// (dark for 0.45 µs, the currents have fallen a millionfold and a rerun has left its cap on the steps; the light then starts a current from nothing,
// and steps that follow its e-folds are shorter than the clock tells apart)
test('a rerun that can\'t be made leaves the run that was: a lamp put on again after a long dark', () => {
  const N = units.perCm3, dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 5e-7, donors: N(1e18) }, { name: 'p', material: 'Si', length: 1e-5, acceptors: N(1e16) }], contacts: { left: ohmic(), right: ohmic() },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }], light: { sun: { material: 'Si', flux: 2e-3, alpha: 5e5 } }, grid: { hmin: 5e-10, hmax: 2e-7 } });
  let s = ok(dev.solve({ light: 0 }));
  for (let k = 0; k < 40; k++) s = ok(dev.advance({ from: s, by: 3e-8, light: Math.floor(k / 15) % 2 ? 0 : 1 }), `frame ${k + 1}`);
  const lit = ok(dev.solve({ light: 1 })).terminals.right.current;
  assert.ok(Math.abs(s.terminals.right.current / lit - 1) < 0.05, `${s.terminals.right.current} for ${lit}`);
});

test('an error the reader would see is still refused: a run held to steps too long for it', () => {
  // (the same diode switched on, its largest step a tenth of the run and no room for a rerun's: what it would show is off by more than the current's own largest allows)
  const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 5e-7, donors: units.perCm3(1e18) }, { name: 'p', material: 'Si', length: 1e-5, acceptors: units.perCm3(1e16) }], contacts: { left: ohmic(), right: ohmic() }, grid: { hmin: 5e-10, hmax: 2e-7 } });
  const s = ok(dev.solve()), coarse = dev.advance({ from: s, by: 1e-9, V: { right: 0.7 }, rtol: 1e-7, numerics: { maxAttempts: 400 } });
  assert.ok(!coarse.ok, 'four hundred steps aren\'t enough for 1e-7');
  assert.match(coarse.code, /^advance\.(accuracy|steps)$/);
});

// (bench/promise.js's semi 12 and 15. The first run of each ends 150 to 170 times over its scale, small beside the spike at its jump; the rerun that keeps the
// promise takes ten times the steps. Returned for want of those, the first run handed its error to the next call, which refused on it)
test('a rerun out of attempts asks for more of them: the run before it, past the promise, isn\'t returned in its place', () => {
  for (const [k, start, right, to, rtol, few] of [[12, 0.148937, 0.148785, 1.0914666666666666e-12, 2.913040617347882e-7, 3000], [15, 0, 0.000572711, 7.238144444444443e-14, 1.19e-7, 4000]]) {
    const dev = compile(families.semi(rng(hash('semi') + k)).def), from = ok(dev.solve({ V: { right: start } })), go = (maxAttempts) => dev.advance({ from, to, V: { right }, rtol, ...(maxAttempts && { numerics: { maxAttempts } }) });
    const r = go(few), whole = k === 12 ? null : ok(go());
    assert.equal(r.code, 'advance.steps', `semi ${k}: ${r.reason ?? r.warnings.map((w) => w.message)}`);
    assert.match(r.detail, /in the call's rerun: its first run reached to in \d+ steps with \w+'s current \d{3}× its scale/);
    if (whole) assert.ok(whole.diagnostics.currentPromise.ratio <= 3 && !said(whole).length, `semi ${k}, with the attempts it takes: ${whole.diagnostics.currentPromise.ratio}`);
  }
});
