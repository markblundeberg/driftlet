// What a page shows of a refusal (src/refusals.js): reason, for a learner who can't check it; fix, for the page's author; code,
// its kind, at the reason's end; and detail, the solver's own account whole. One small device for each kind. Each reason is held
// to its length and its words, in no code; then what its fix says to do is done, on the same device, with the numbers it gives
// and not the test's own, and the run has to go.
// A reason that names a cause (limit.depleted) is checked against a closed form the solver never sees.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, retime, units, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import * as kit from '../src/kit.js';
import { compile as compileCore } from '../src/compile.js';
import { plainly } from '../src/refusals.js';
import { coded } from '../src/plain-words.js';
import { families, rng, hash } from '../bench/families.js';
import { saltCell, NACL } from './diffuse-fixtures.js';
import { electrode } from './bistable-fixtures.js';
import { problems } from './page-words.js';

const { ohmic, semiconductor, bath, aqueous, metal, ramp, IONS } = kit;
const T = 298.15, RT = GAS_CONSTANT * T;
const ok = (r, what = '') => { assert.ok(r.ok, `${what} ${r.reason} | ${r.detail}`); return r; };
// the numbers a reason gives to write: hold I: { name: x }, stop at to: t, or any key: x
const said = (r, key) => { const m = new RegExp(`\\b${key}: (-?\\d+(?:\\.\\d+)?(?:e-?\\d+)?)`).exec(r.fix); assert.ok(m, `no ${key} in: ${r.fix}`); return Number(m[1]); };
const held = (r) => { const m = /I: \{ '?([^':]+)'?: (-?\d+(?:\.\d+)?(?:e-?\d+)?) \}/.exec(r.fix); assert.ok(m, `no current to hold in: ${r.fix}`); return { [m[1]]: Number(m[2]) }; };

// --- devices
// a closed binary salt between electrodes reversible to its cation: the ions' steady limiting current is z·F·D·(1 + z/z')·2c/L
const salt = ({ D = 4e-11, Dx = 8e-11, c = 1000, L = 1e-4, z = 1, zx = 1 } = {}) => {
  const el = { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium', X: 'blocked' }, phi: 'bulk' };
  return Object.assign(compile({ T, species: [{ name: 'Li+', z, cRef: 1000 }, { name: 'X', z: -zx, cRef: 1000 }], materials: { liquid: { epsr: 0, species: { 'Li+': { D, mu0: 0 }, X: { D: Dx, mu0: 0 } } } },
    regions: [{ name: 'cell', material: 'liquid', length: L, c0: { 'Li+': c * zx, X: c * z } }], contacts: { left: el, right: { ...el } }, grid: { hmin: L / 500, hmax: L / 50 } }), {});
};
const saltLimit = ({ D = 4e-11, c = 1000, L = 1e-4, z = 1, zx = 1 } = {}) => (z * F * D * (1 + z / zx) * 2 * c * zx) / L;
// a trace of iron in support between a Pt face and a stirred bath L away: F·D·c/L either way
const iron = ({ ox = 1, red = 1, L = 5e-5 } = {}) => { const s = { 'K+': 1000, 'Cl-': 1000 + 3 * ox + 2 * red, 'Fe3+': ox, 'Fe2+': red };
  return compile({ T, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: L, c0: s, grid: { hmin: L / 500, hmax: L / 50 } }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0.4 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-4 }] } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: bath(s, { reference: 'Cl-', V: 0 }) } }); };
const water = (names, more = {}) => ({ species: names.map(([name, z]) => ({ name, z, cRef: 1000 })), materials: { water: { epsr: 78.4, species: Object.fromEntries(names.map(([n]) => [n, { D: 1e-9, mu0: 0 }])), ...more } } });
const plate = (more) => ({ phi: { type: 'pinned', zeroCharge: 0 }, ...more });
const cell = ({ c0 = { 'Na+': 100, 'Cl-': 100 }, lib } = {}) => compile({ T, library: [water([['Na+', 1], ['Cl-', -1]], lib)], regions: [{ name: 'cell', material: 'water', length: 1e-6, c0 }], contacts: { left: plate({ V: 0 }), right: plate({ V: 0 }) }, grid: { hmin: 1e-10, hmax: 5e-8, ratio: 1.1 } });
const diode = (acceptors = 1e16) => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(acceptors) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 4e-9, hmax: 80e-9 } });
// Pt | 10 mM NaCl | bath with the analytic layer, its edge cell hLeft
const silver = () => { const s = { 'Ag+': 10, 'NO3-': 10 }; return compile({ T, library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')], regions: [{ name: 'Ag', material: 'Ag', length: 1e-6 }, { name: 'layer', material: 'water', length: 2e-5, c0: s }],
  interfaces: { 'Ag|layer': { capacitance: { C: 0.2, zeroCharge: 0.1 }, diffuse: { epsr: 78.4 }, reactions: [{ ...kit.half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0: 1e-2 }] } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.68 }), right: bath(s, { reference: 'phi', V: 0 }) }, grid: { hmin: 1e-7, hmax: 1e-6 } }); };
const layered = ({ c = 10, L = 1e-5, hmin = 1e-9 } = {}) => { const s = { 'Na+': c, 'Cl-': c }; return compile({ T, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'cell', material: 'water', length: L, c0: s, grid: { hmin, hmax: L / 20 } }],
  interfaces: { 'Pt|cell': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.4 } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(s, { reference: 'Cl-', V: 0 }) } }); };
export const particle = (mu0 = 0) => { const cMax = 3e4, R = 5e-6, skin = R / 50; return compile({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'Li', z: 0 }, { name: 'e-', z: -1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-14, mu0: mu0 - 4 * F, cMax, ocv: { x: [0.01, 0.5, 0.99], E: [4.1, 4, 3.9] } } } } }, geometry: { type: 'spherical', r0: 0 }, regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: 0.5 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } }, ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } }, grid: { hmin: R / 400, hmax: R / 40 } }); };
const regridded = (r, dev) => { const [, name, options] = /Give region '([^']*)' a grid with (.*): diffuse puts/.exec(r.fix), g = dev.definition.regions.find((x) => x.name === name).grid; return dev.regrid({ regions: { [name]: { ...g, ...Object.fromEntries(options.split(/, | and /).map((x) => x.split(': ')).map(([k, v]) => [k, Number(v)])) } } }); };
const mos = () => { const N = units.perCm3(1e17); return compile({ T: 300, library: [semiconductor('Si'), { materials: { oxide: { epsr: 3.9, species: {} } } }], regions: [{ name: 'Si', material: 'Si', length: 5e-7, acceptors: N }, { name: 'ox', material: 'oxide', length: 2e-9 }], interfaces: { 'Si|ox': { dipole: 0 } }, contacts: { left: ohmic({ V: 0 }), right: plate({ V: 0.5 }) }, grid: { hmin: 2e-10, hmax: 1e-8 } }); };

// Each kind: make() → { r, heed() } the refusal, and the run again as it says (or why, where it can't be followed here).
const CASES = {
  'limit.depleted, steady': { code: 'limit.depleted', make: () => { const dev = salt(), from = ok(dev.solve()), r = dev.solve({ from, I: { right: 200 } }); return { r, heed: () => [dev.solve({ from, I: held(r) }), dev.solve({ I: held(r) })] }; } },
  ...Object.fromEntries([true, false].map((promise) => [`limit.depleted, promise ${promise}`, { code: 'limit.depleted', make: () => { const dev = salt(), from = ok(dev.solve()), r = dev.advance({ from, by: 15, I: { right: 300 }, promise }); return { r, heed: () => [dev.advance({ from, by: 15, I: held(r), promise }), dev.advance({ from, to: said(r, 'to'), I: { right: 300 }, promise })] }; } }])),
  'limit.depleted, an electrode': { code: 'limit.depleted', make: () => { const dev = iron(), from = ok(dev.solve()), r = dev.solve({ from, I: { left: -5 } }); return { r, heed: () => dev.solve({ from, I: held(r) }) }; } },
  // (stopped by its double layer, which the missing reactant leaves to carry the current: the layer is what fails, and
  // the current why. V had run off volts by then, so no earlier time is offered)
  'limit.depleted, an electrode in time': { code: 'limit.depleted', make: () => { const dev = iron({ L: 1.1e-4 }), from = ok(dev.solve()), by = 60, r = dev.advance({ from, by, I: { left: -2.2 }, promise: false }); assert.doesNotMatch(r.reason, /stop sooner/); return { r, heed: () => dev.advance({ from, by, I: held(r), promise: false }) }; } },
  'steady.charging': { make: () => { const dev = cell(), r = dev.solve({ I: { right: 1 } }); return { r, heed: () => [dev.solve({ I: held(r) }), dev.advance({ from: ok(dev.solve()), I: { right: 1 }, by: 1e-3 })] }; } },
  'steady.filling': { make: () => { const end = (holes) => ({ V: 0, terminal: 'e-', phi: { type: 'pinned', zeroCharge: 0 }, species: { 'e-': 'equilibrium', 'h+': holes } }), lit = (right) => compile({ T: 300, library: [kit.semiconductor('Si')], regions: [{ name: 'a', material: 'Si', length: 1e-6, donors: units.perCm3(1e16) }], contacts: { left: end('blocked'), right: end(right) }, light: { sun: { material: 'Si', rate: 1e-3 } } }), dev = lit('blocked'), r = dev.solve(); return { r, heed: () => [lit({ type: 'equilibrium', offset: 0 }).solve(), dev.advance({ from: ok(dev.solve({ light: 0 })), light: 1, by: 1e-6 })] }; } },
  'limit.saturated': { make: () => { const dev = diode(1e17), from = ok(dev.solve()), r = dev.solve({ from, I: { right: -1 } }); return { r, heed: () => { assert.match(r.fix, /Hold the voltage instead, V: \{ right: … \}/); return [dev.solve({ from, V: { right: -1 } }), dev.solve({ from, I: held(r) })]; } }; } },
  'solve.not-found, Newton alone': { code: 'solve.not-found', make: () => { const dev = diode(), from = ok(dev.solve()), r = dev.solve({ from, V: { right: 5 }, newtonOnly: true }); return { r, heed: () => { let s = from; for (let V = 0.05; V < 5.01; V += 0.05) s = ok(dev.solve({ from: s, V: { right: V }, newtonOnly: true }), `${V} V`); return s; } }; } },
  'solve.start': { make: () => { const r = cell({ c0: { 'Na+': 100 } }).solve(); return { r, heed: () => { const name = /reaches the (\S+) in/.exec(r.reason)[1]; return cell({ c0: { 'Na+': 100, [name]: 100 } }).solve(); } }; } },
  'solve.budget': { make: () => { const dev = diode(), from = ok(dev.solve()), go = (more) => dev.solve({ from, V: { right: 20 }, ...more }), r = go({ budgetMs: 0 }); assert.equal(r.done, false); return { r, heed: () => go() }; } },
  'advance.clock': { make: () => { const dev = diode(), s = retime(ok(dev.solve()), 1e6), r = dev.advance({ from: s, by: 1e-11, V: { right: 0.1 } }); return { r, heed: () => dev.advance({ from: retime(s, 0), by: 1e-11, V: { right: 0.1 } }) }; } },
  'advance.steps': { make: () => { const dev = diode(), from = ok(dev.solve()), go = (maxAttempts) => dev.advance({ from, by: 1e-9, V: { right: 0.5 }, ...(maxAttempts && { numerics: { maxAttempts } }) }), r = go(60); return { r, heed: () => { assert.match(r.fix, /Leave numerics: \{ maxAttempts \} out/); return go(); } }; } },
  'limit.depleted, an analytic layer': { code: 'limit.depleted', make: () => { const dev = silver(), from = ok(dev.solve({ I: { left: 0 } })), r = dev.solve({ from, V: { left: from.terminals.left.V - 1.5 } }); return { r, heed: () => dev.solve({ from, V: { left: from.terminals.left.V - 0.7 } }) }; } },
  'grid.layer': { make: () => { const dev = layered(), r = dev.solve({ V: { left: 0.2 } }); return { r, heed: () => regridded(r, dev).solve({ V: { left: 0.2 } }) }; } },
  'grid.layer, capped three ways': { code: 'grid.layer', make: () => { const dev = layered({ c: 0.1, L: 5e-7, hmin: 2.5e-8 }), at = { V: { left: 0.3 } }, r = dev.solve(at); for (const k of ['hLeft', 'hmax', 'minCells']) said(r, k); return { r, heed: () => regridded(r, dev).solve(at) }; } },
  // (longer, the region's layer then asks for a longer first cell, and that too is followed)
  'layer.reach': { make: () => { const at = { V: { left: 0.2 } }, of = (L) => layered({ c: 0.01, L, hmin: L / 40 }), r = of(2e-7).solve(at); return { r, heed: () => { const dev = of(2e-6), x = dev.solve(at); assert.equal(x.code, 'grid.layer', x.reason); return regridded(x, dev).solve(at); } }; } },
  'impedance.no-dc': { make: () => { const dev = cell(), from = ok(dev.solve({ I: { right: 0 } })), r = dev.impedance({ from, f: [0, 1] }); return { r, heed: () => dev.impedance({ from, f: [1e-3, 1] }) }; } },
  'impedance.not-found': { make: () => { const dev = diode(), from = ok(dev.solve()), r = dev.impedance({ from, f: [1e-310, 1] }); return { r, heed: () => [dev.impedance({ from, f: [0, 1] }), dev.impedance({ from, f: [1] })] }; } },
  'stability.modes': { open: true, make: () => { const dev = salt(), from = ok(dev.solve()); return { r: dev.stability({ from }) }; } },
  'stability.counted': { open: true, make: () => { const dev = electrode(), from = ok(dev.solve({ from: ok(dev.solve({ V: { left: 0.3 } })), V: { left: 0.3 }, R: { left: 0.1 } })), r = dev.stability({ from }); assert.equal(r.verdict, 'stable'); return { r }; } },
  'branch.steps': { make: () => { const dev = diode(), from = ok(dev.solve()), go = (maxSteps) => dev.branch({ from, to: 0.1, numerics: { maxSteps } }), r = go(4); return { r, heed: () => go(said(r, 'maxSteps')) }; } },
  'branch.stopped': { make: () => { const dev = salt(), from = ok(dev.solve({ I: { right: 0 } })), r = dev.branch({ from, to: 300, stability: false }); return { r, heed: () => dev.branch({ from, to: said(r, 'to'), stability: false }) }; } },
  'drive.unsupported': { make: () => { const dev = mos(), from = ok(dev.solve()), r = dev.solve({ from, I: { left: 0 } }); return { r, heed: () => [dev.solve({ from, V: { left: 0 } }), dev.advance({ from, I: { left: 0 }, V: { right: 0.55 }, by: 1e-9, promise: false })] }; } },
  'advance.jump': { make: () => { const dev = particle(4 * F), from = ok(dev.solve()), r = dev.advance({ from, by: 1, I: { right: -1e-10 } }); return { r, heed: (w) => particle(0).advance({ from: particle(0).solve(), by: 1, I: { right: -1e-10 } }) }; } },
};

for (const [name, { code = name, make, open }] of Object.entries(CASES)) {
  test(name, () => {
    const { r, heed } = make();
    assert.equal(r.ok, !!open, r.reason);
    assert.equal(r.code, code, r.detail);
    assert.deepEqual(problems({ code: r.code, message: r.reason, fix: r.fix, detail: r.detail }, { unsized: true }), [], r.reason);
    for (const x of heed ? [heed()].flat() : []) ok(x, r.reason);
  });
}

// Every kind's words, those no small device here meets too: each from facts made up for it, held to the same.
test('every kind of refusal: its length, its words, something to write', () => {
  const model = compileCore(saltCell({ ions: NACL(10), V: 0.01, L: 1e-6, grid: { hmin: 1e-8, hmax: 1e-7 } })), i = 1, node = 0, face = { kind: 'layer', face: 'a|b', side: 'right', region: 0 };
  const held = { terminal: 'electrolyte', current: -123.456, time: 1234.5, to: 2000, species: [0, 1], node: 3 };
  const FAULTS = [{ kind: 'newton', guessed: [0, 1] }, { kind: 'newton', wide: [0], decades: 12.3 }, { kind: 'unverified' }, ...['c0', 'crowded', 'level', 'statistics', undefined].map((how) => ({ kind: 'start', how, species: i, node })), { kind: 'rest' }, { kind: 'state' }, { kind: 'unsteady' }, { kind: 'unsupported' },
    { kind: 'depleted', ...held }, { kind: 'saturated', terminal: 'right', asked: -300, volts: -68, current: -258, broken: true, flat: true }, { kind: 'saturated', terminal: 'n+ side', asked: 1e-3, volts: 1050, current: 1.234e-5, broken: false, flat: true }, { kind: 'saturated', terminal: 'right', asked: 1e9, volts: 140, current: 1.2e8, broken: true, flat: false }, { kind: 'filling', species: [0, 1], lights: ['sun', 'lamp'], more: true }, { kind: 'filling', species: [1], lights: ['sun'], more: false }, { kind: 'full', full: true, ...held, most: 12.3 }, { kind: 'full', full: false, ...held }, { kind: 'runaway', ...held, from: 0.5, to: -35.9, unread: true }, { kind: 'runaway', ...held, from: 0.5, to: -35.9 }, { kind: 'lost', time: 0, cold: true, shaped: true }, { kind: 'lost', time: 0, cold: true }, { kind: 'lost', time: 1e-9 }, { kind: 'lost', ...held }, { kind: 'depleted', ...held, limit: -61.7, slow: true }, { kind: 'drifted', time: 10.97 }, { kind: 'attempts', attempts: 20000, time: 1e-3, to: 2 },
    { kind: 'jump', time: 0, terminals: [{ name: 'right', from: 0, to: 5, kind: 'V' }] }, { kind: 'jump', time: 0, terminals: [] }, ...['current', 'voltage'].flatMap((what) => [true, false].map((carriedIn) => ({ kind: 'accuracy', what, terminal: 'right', error: 1.234e-3, time: 2.5, rtol: 1e-3, carriedIn }))), { kind: 'unestimated', terminals: ['left', 'right'], carried: true },
    { kind: 'fold' }, { ...face, how: 'cell', key: 'hLeft', cell: 1e-9, want: 2e-9, drop: 0.2 }, { ...face, how: 'drop', drop: 0.43 }, { ...face, how: 'reach', debye: 1e-7, span: 2e-7, held: true }, { ...face, how: 'curved', debye: 1e-9, radius: 1e-8 },
    { kind: 'points', failed: 1, of: 1, omega: 6.28 }, { kind: 'points', failed: 2, of: 4, omega: 6.28, cause: { behind: 'right' } }, { kind: 'points', failed: 2, of: 4, omega: 6.28, rate: 1, cause: 'still' }, { kind: 'undecided' }, { kind: 'undecided', contour: true }, { kind: 'modes', verdict: 'stable', asked: 4 }, { kind: 'counted', verdict: 'stable', terminal: 'left', behind: true, growing: 0 }, { kind: 'counted', verdict: 'unstable', terminal: 'left', behind: false, growing: 2 }, { kind: 'search' },
    { kind: 'stuck' }, { kind: 'stuck', steep: true }, { kind: 'stuck', steep: false }, { kind: 'stopped', reached: 0.5, to: 1, unit: 'V', terminal: 'right', points: 1 }, { kind: 'mismatch', reached: 0.5, at: 0.4, unit: 'V', terminal: 'right' }, { kind: 'unplaced' }, { kind: 'doping', regions: ['a', 'b'] }];
  const bad = [];
  for (const verb of ['solve', 'advance']) for (const fault of FAULTS) {
    const { code, reason, fix } = plainly(verb, { reason: 'the solver', fault, modes: [{ re: -1, error: 0 }, { re: -2, error: 0 }] }, model);
    assert.match(code, /^[a-z]+\.[a-z-]+$/);
    const wrong = problems({ code, message: coded(reason, code), fix, detail: 'the solver' }, { unsized: true }); if (wrong.length) bad.push(`${code}: ${wrong}: ${reason} | ${fix}`);
    assert.doesNotMatch(reason, /undefined|NaN|null|  /, reason);
  }
  assert.deepEqual(bad, []);
});

// A named cause against what the solver never sees: the closed form of a steady limiting current, over random cells. At
// twice it and at 5% over it, both refusals name what carries the current and a limit within 3% of the closed form (the
// grid's own error: cells of L/50 off the wall); 5% under it, there is an answer.
test('a depletion named is the closed-form limiting current, over random salts and electrodes', () => {
  const r = rng(hash('refusals')), seen = { named: 0, unsure: 0 };
  for (let k = 0; k < 16; k++) {
    const pick = k % 2 === 0;
    const p = pick ? { D: r.log(-11, -9), Dx: r.log(-11, -9), c: r.log(0, 3), L: r.log(-5, -3), z: r.pick([1, 2]), zx: r.pick([1, 2]) } : { ox: r.log(-1, 0.5), red: r.log(-1, 0.5), L: r.log(-5, -4) };
    const sign = r.pick([1, -1]), dev = pick ? salt(p) : iron(p), side = pick ? 'right' : 'left', what = JSON.stringify({ ...p, sign });
    const limit = sign * (pick ? saltLimit(p) : (F * (sign > 0 ? p.red * IONS['Fe2+'].D : p.ox * IONS['Fe3+'].D)) / p.L), from = ok(dev.solve());
    ok(dev.solve({ from, I: { [side]: 0.95 * limit } }), `5% under ${what}`);
    for (const f of [1.05, 2]) {
      const x = dev.solve({ from, I: { [side]: f * limit } });
      assert.equal(x.ok, false, `${f}× ${what}`);
      if (x.code !== 'limit.depleted') { seen.unsure++; assert.match(x.code, /^(solve\.not-found|layer\.|grid\.)/); continue; }
      seen.named++;
      const about = Number(/at about (-?[\d.]+(?:e-?\d+)?)/.exec(x.reason)[1]);
      assert.ok(Math.abs(about / limit - 1) < 0.03, `${about} against ${limit}: ${what}`);
      assert.match(x.reason, pick ? /Li\+/ : sign > 0 ? /Fe2\+/ : /Fe3\+/);
      ok(dev.solve({ from, I: held(x) }), what);
    }
  }
  assert.ok(seen.named >= 28, JSON.stringify(seen));
});

// Two bench devices with no closed form, against themselves. react 4, ions held back by a face between two rooms: traces go
// first, and a ramp that lost Newton early named their going, 598 A/m², where a solve at 628 answers. echem 2, copper
// plating at 59 A/m²: its double layer passes what diffuse holds before the copper runs out, so a current under the
// copper's limit has no answer either, and the layer is what to say.
test('a limit named is one: an answer 5% under it, none 5% over, and none past it held at a voltage', () => {
  const dev = compile(families.react(rng(hash('react') + 4)).def), from = ok(dev.solve({ I: { right: 0 } })), x = dev.solve({ from, I: { right: 1590 } });
  assert.equal(x.code, 'limit.depleted', x.reason);
  const about = Number(/at about ([\d.]+)/.exec(x.reason)[1]);
  ok(dev.solve({ from, I: { right: 0.95 * about } }));
  assert.equal(dev.solve({ from, I: { right: 1.05 * about } }).ok, false, `${about} A/m² isn't the limit`);
  // (its grid passes a little more than the solution could, by what the state's warning says, and the limit named is the solution's)
  let s = from, most = 0;
  for (let k = 1; k <= 20; k++) { const v = dev.solve({ from: s, V: { right: from.terminals.right.V + 0.1 * k } }); if (!v.ok) break; s = v; most = Math.max(most, v.terminals.right.current / (1 + (v.warnings.find((w) => w.code === 'grid.depleted')?.error ?? 0))); }
  assert.ok(most > 0.9 * about && most < 1.01 * about, `${most} at a held voltage, ${about} named`);
});
// Two couples at one face, the second 0.6 V lower: the first reactant's limit (1.2 A/m²) is passed on the second, and the
// current is at a limit (13 A/m²) when both are gone, so both are named.
test('a current carried on by a second reaction runs out of both reactants, and says both', () => {
  const c = { 'K+': 1000, 'Cl-': 1035, 'Fe3+': 1, 'Fe2+': 1, 'A3+': 10, 'A2+': 1e-9 }, L = 5e-5, lib = aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), { water } = lib.materials, { 'Fe3+': ox, 'Fe2+': red } = water.species;
  const dev = compile({ T, species: [...lib.species, { name: 'A3+', z: 3, cRef: 1000 }, { name: 'A2+', z: 2, cRef: 1000 }], materials: { water: { ...water, species: { ...water.species, 'A3+': { ...ox, mu0: (ox.mu0 ?? 0) - 0.6 * F }, 'A2+': red } } }, library: [metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: L, c0: c, grid: { hmin: L / 500, hmax: L / 50 } }], contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: bath(c, { reference: 'Cl-', V: 0 }) },
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0.4 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-4 }, { equation: 'A3+ + e- = A2+', k0: 1e-4 }] } } });
  const from = ok(dev.solve({ I: { left: 0 } })), first = (F * ox.D) / L;
  ok(dev.solve({ from, I: { left: -4 * first } }));
  for (const x of [dev.solve({ from, I: { left: -22 * first } }), dev.advance({ from, I: { left: -22 * first }, by: 100, promise: false })]) { assert.equal(x.code, 'limit.depleted', x.reason); assert.match(x.reason, /Fe3\+ and A3\+ at face/); }
});
// A lattice filled by a negative current: the current it names has the held one's sign, so a page can copy it.
test('a full surface names a current of the held one\'s sign', () => {
  const dev = particle(0), r = dev.advance({ from: ok(dev.solve()), by: 1e5, I: { right: -1.2e-8 }, promise: false });
  assert.equal(r.code, 'limit.full', r.reason);
  assert.match(r.reason, /takes about -\d/);
});
test('a reactant scarce before the run began isn\'t what stopped it', () => {
  const dev = compile(families.echem(rng(hash('echem') + 19)).def), r = dev.advance({ from: ok(dev.solve({ I: { right: 0 } })), I: { right: 4320 }, by: 1, promise: false });
  assert.equal(r.code, 'advance.stopped', r.reason);
  assert.doesNotMatch(r.reason, /Fe3\+/);
});
test('a current stopped by its double layer, not by its ions, says so: the limit further on is none to hold', () => {
  const dev = compile(families.echem(rng(hash('echem') + 2)).def), from = ok(dev.solve({ I: { right: 0 } })), x = dev.solve({ from, I: { right: 59 } });
  assert.equal(x.code, 'layer.drop', x.reason);
  assert.equal(dev.solve({ from, I: { right: 48 } }).code, 'layer.drop');
  ok(dev.solve({ from, I: { right: 20 } }));
});

// The other side: a solver that fails for its own reasons names no cause. Each of these has an answer, found another way.
test('where only the solver failed, no cause is named', () => {
  const dev = diode(), from = ok(dev.solve());
  for (const r of [dev.solve({ from, V: { right: 5 }, newtonOnly: true }), dev.solve({ from, V: { right: 0.6 }, newtonOnly: true, numerics: { maxIterations: 2 } }), dev.advance({ from, V: { right: 0.5 }, by: 1e-9, step: 1e-9, numerics: { maxIterations: 1 } })]) {
    assert.equal(r.ok, false);
    assert.match(r.code, /^(solve\.not-found|advance\.(stopped|jump))$/, r.reason);
    assert.match(r.reason, /^driftlet couldn't/);
  }
});

test('impedance.not-found where every frequency was too slow: the way out it gives is one', () => {
  const dev = diode(), from = ok(dev.solve()), r = dev.impedance({ from, f: [1e-310, 1e-309] });
  assert.ok(!r.ok && /too slow for its arithmetic/.test(r.reason) && r.fix === 'Use higher frequencies, or f: 0 for the steady limit.', `${r.reason} ${r.fix}`); // (a finer grid only makes it slower)
  assert.ok(dev.impedance({ from, f: [1e-3] }).ok && dev.impedance({ from, f: [0] }).ok);
});
