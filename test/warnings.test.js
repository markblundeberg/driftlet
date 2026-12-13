// One warnings channel on every verb (the Stage 3 draft's §6.5): solve, newton, advance, impedance,
// stability, branch and solution() each return warnings, an array of { code, message, detail, where?, …its
// numbers } ([] where there are none, ok or refused), in the definition's names. What routes through
// it: conditions.js cautions (statistics past their range, a layer the grid doesn't resolve), a cold
// start's conserved amounts, a steady state with no error bound, steps on errorScale 'change''s floor,
// a branch's unlocated events, an impedance past an ε = 0 bulk's onset.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve, newton } from '../src/steady.js';
import { advance } from '../src/advance.js';
import { impedance } from '../src/impedance.js';
import { stability } from '../src/stability.js';
import { branch } from '../src/branch.js';
import { solution } from '../src/readout.js';
import { RAW } from '../src/names.js';
import { saltCell } from './diffuse-fixtures.js';
import * as fx from './slice-fixtures.js';
import * as sf from './stability-fixtures.js';
import { slab, rx } from './recombination-fixtures.js';

const shaped = (r, what) => {
  assert.ok(Array.isArray(r.warnings), `${what}: warnings is an array (${JSON.stringify(r.warnings)})`);
  for (const w of r.warnings) {
    assert.ok(typeof w.code === 'string' && /^[a-z]+\.[a-z-]+$/.test(w.code) && typeof w.message === 'string' && w.message.length > 0 && typeof w.detail === 'string' && w.detail.length > 0, `${what}: ${JSON.stringify(w)}`);
    assert.ok(!RAW.test(w.message) && !RAW.test(w.detail) && (w.where === undefined || (typeof w.where === 'string' && !RAW.test(w.where))), `${what}: named (${w.message} | ${w.where})`);
  }
  return r.warnings;
};
const codes = (r) => r.warnings.map((w) => w.code);

// a sealed salt cell between Stern plates, its ions' c0 given
const plates = { phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, V: 0 };
const sealed = { T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
  materials: { water: { epsr: 78.4, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } } },
  regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'Na+': 1, 'Cl-': 1 } }], contacts: { left: plates, right: plates },
  grid: { hmin: 2e-10, hmax: 2e-8, ratio: 1.1 } };

test('every verb returns warnings, an array of { code, message, where? } in the definition\'s names, ok or refused', () => {
  const m = compile(fx.diode({ Va: 0.3 })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  shaped(s, 'solve');
  shaped(newton(m, s.state), 'newton');
  shaped(newton(m, null), 'newton refused');
  shaped(advance(m, s.state, {}, { t1: 1e-9 }), 'advance');
  shaped(advance(m, s.state, {}, { t1: 1e-9, rtol: -1 }), 'advance refused');
  shaped(impedance(m, s.state, { terminals: 'right', omegas: [1e3] }), 'impedance');
  shaped(impedance(m, s.state, { terminals: 'nowhere', omegas: [1e3] }), 'impedance refused');
  shaped(stability(m, s.state), 'stability');
  shaped(branch(m, s.state, { terminal: 'right', to: 0.35 }), 'branch');
  shaped(solve(m, null, { V: { nowhere: 1 } }), 'solve refused');
  shaped(solution(m, s.state), 'solution()');
});

test('a cold start says when it chose for the user: a terminal\'s charge conserved under a held current starts at 0; a sealed cell\'s c0 is no news', () => {
  // (it spoke on every first solve of every sealed cell, teaching its reader to skip it: the groundwork review's finding 11)
  const m = compile(sealed), cold = solve(m, null);
  assert.ok(cold.ok, cold.reason);
  assert.ok(!codes(shaped(cold, 'cold solve') && cold).includes('cold.sealed'), 'the sealed cell: its amounts are the c0 it gave');
  const gate = sf.mos(0.8), held = { ...gate, contacts: { ...gate.contacts, right: { ...gate.contacts.right, V: undefined, I: 0 } } };
  const g = compile(held), r = solve(g, null);
  assert.ok(r.ok, r.reason);
  const w = shaped(r, 'cold solve at a held current').find((x) => x.code === 'cold.sealed');
  assert.ok(w && w.terminals.includes('right'), JSON.stringify(r.warnings));
  assert.match(w.detail, /^a cold start: the charge of 'right', conserved under its held current, starts at 0 \(uncharged\), which the definition doesn't say: start from a state to keep its own$/);
  assert.ok(!codes(solve(g, r.state)).includes('cold.sealed'), 'from a state');
  assert.ok(codes(advance(g, null, {}, { t1: 1e-12 })).includes('cold.sealed'), 'a cold advance');
  assert.ok(!codes(advance(g, r.state, {}, { t1: 1e-12 })).includes('cold.sealed'), 'an advance from a state');
});

test('a warning\'s fields are in the definition\'s names: its record named as its message is', () => {
  const si = { ...fx.diode({ Va: 0 }), materials: { Si: { ...fx.silicon(), species: { 'e-': { ...fx.silicon().species['e-'], band: 'conduction' }, 'h+': { ...fx.silicon().species['h+'], band: 'valence' } } } } };
  si.regions = si.regions.map((r) => ({ ...r, fixedCharge: r.fixedCharge * 2e4 }));
  const r = solve(compile(si), null), w = r.warnings.filter((x) => x.record !== undefined);
  assert.ok(r.ok && w.length > 0, `${r.reason} ${JSON.stringify(r.warnings)}`);
  for (const x of w) assert.ok(!RAW.test(x.record) && /^region '/.test(x.record), x.record);
});

test('a layer the grid doesn\'t resolve: grid.debye is each layer solution().gridLayers reads past its 1% law, from every verb', () => {
  // the blocking salt cell resolved on the grid (ε = 78.3), its capacitive face's sides: 5 nm edge cells against λ_D ≈ 3 nm, then 0.1 nm ones
  for (const [grid, warns] of [[{ hmin: 5e-9, hmax: 1e-7 }, true], [{ hmin: 1e-10, hmax: 1e-7, ratio: 1.15 }, false]]) {
    const m = compile(saltCell({ V: 0.1, analytic: false, grid })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const w = shaped(s, 'solve').filter((x) => x.code === 'grid.debye'), layers = solution(m, s.state).gridLayers.filter((l) => l.error > 0.01);
    assert.equal(w.length, layers.length, `${JSON.stringify(w)} against ${JSON.stringify(layers)}`);
    assert.equal(w.length > 0, warns, JSON.stringify(layers));
    for (const [k, x] of w.entries()) {
      assert.ok(x.kind === 'plate' && x.resolution === layers[k].resolution && x.error === layers[k].error, `${JSON.stringify(x)} vs ${JSON.stringify(layers[k])}`);
      assert.match(x.detail, /^a layer the grid doesn't resolve \(nodes \d+–\d+, x = [0-9.e-]+ to [0-9.e-]+ m\): at its wall the cell, [0-9.]+e-9 m, is [0-9.]+ times the local Debye length/);
    }
    // (the same from advance at its end, impedance and stability at the state they read, and solution())
    for (const [r, what] of [[advance(m, s.state, {}, { t1: 1e-12 }), 'advance'], [impedance(m, s.state, { terminals: 'right', omegas: [1] }), 'impedance'], [stability(m, s.state), 'stability'], [solution(m, s.state), 'solution()']]) {
      assert.equal(shaped(r, what).filter((x) => x.code === 'grid.debye').length, w.length, what);
    }
  }
});

test('an impedance past a tenth of an ε = 0 bulk\'s onset (κ/ε, where its own displacement would set in) says so; below it, nothing', () => {
  const m = compile(saltCell({ V: 0 })), s = solve(m, null), onset = solution(m, s.state).neutralBulk[0].onset;
  assert.ok(onset > 1e8 && onset < 1.2e8, `onset ${onset}`);
  const low = impedance(m, s.state, { terminals: 'right', omegas: [1, 0.05 * onset] }), high = impedance(m, s.state, { terminals: 'right', omegas: [1, 0.2 * onset] });
  assert.ok(low.ok && high.ok, `${low.reason} ${high.reason}`);
  assert.ok(!codes(low).includes('impedance.neutral-bulk'), JSON.stringify(low.warnings));
  const w = shaped(high, 'impedance').filter((x) => x.code === 'impedance.neutral-bulk');
  assert.ok(w.length === 2 && w.every((x) => x.onset > 1e8), JSON.stringify(w));
  assert.match(w[0].detail, /^region 'a' is strictly neutral \(ε = 0\), and its own displacement, which the model leaves out, sets in near κ\/ε = /);
});

test('steps whose accuracy is errorScale \'change\'\'s floor, not rtol\'s, are counted in a warning', () => {
  // (test/recombination.test.js's SRH slab, its small excess decaying, at rtol 1e-8 by the amounts'
  // change: below its floor, nearly every step is decided by it)
  const reactions = [rx.srh({ tauN: 1e-6, tauP: 2e-6 })], { p0 } = slab({ reactions });
  const r = advance(compile(slab({ d: 1e-3 * p0, reactions }).def), null, {}, { t1: 2e-6, rtol: 1e-8, errorScale: 'change', concentrationAtol: 0 });
  assert.ok(r.ok, r.reason);
  const w = shaped(r, 'advance').find((x) => x.code === 'advance.change-floor');
  assert.ok(w && w.steps === r.diagnostics.changeFloor && w.steps > 0, JSON.stringify(r.warnings));
  assert.match(w.detail, new RegExp(`^${w.steps} of its ${r.diagnostics.accepted} steps had their amounts' error set by the step Newton's resolution`));
});
