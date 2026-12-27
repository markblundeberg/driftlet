// What a page shows of a warning (src/plain-words.js): message, for a reader who can't check it, and detail, for whoever
// looks into it. One small device for each code. Each message is held to its length, its words, a number where the
// check has a size, and something the author can write. Then that is done, on the same device, with the numbers the
// message gives and not the test's own, and the warning has to go; where it can't, the case says why.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { compile, units, FARADAY, GAS_CONSTANT } from '../src/index.js';
import * as kit from '../src/kit.js';
import { lemon } from './run-flat-fixture.js';
import { internalsOf, ownerOf } from '../src/api.js';
import { compile as compileCore } from '../src/compile.js';
import { solve as solveCore, steadyWarnings } from '../src/steady.js';
import { advance as advanceCore } from '../src/advance.js';
import { branch as branchCore } from '../src/branch.js';
import { stability as stabilityCore } from '../src/stability.js';
import { stateModel, currentUnread } from '../src/carry.js';
import { leftMissing } from '../src/mode-shapes.js';
import { fig, figLength, spots, coded } from '../src/plain-words.js';
import { families, rng, hash } from '../bench/families.js';
import { claimDevices } from './equilibrium-devices.js';
import { slab, rx } from './recombination-fixtures.js';
import { brusselator, switchDevice, bistableAt } from './branch-fixtures.js';
import { drawn } from './refusal-fixtures.js';
import { axonDef } from './api-fixtures.js';
import { problems } from './page-words.js';

const { ohmic, semiconductor, bath, aqueous, metal, half, AgAgCl, IONS, perovskiteCell, pulse, ramp, shift, check } = kit;
const T = 298.15, RT = GAS_CONSTANT * T;
const ok = (r) => { assert.ok(r.ok, r.reason); return r; };
const numberAfter = (text, name) => Number(new RegExp(`\\b${name}:? (-?\\d+(?:\\.\\d+)?(?:e-?\\d+)?)`).exec(text)?.[1]);

// two films joined through a barrier of 60 RT, the first's B and C fed at 1e-18 /s: and the level its c0 gives them
function slowFilms() {
  const sp = { D: 1e-9, mu0: 0, cRef: 1000 }, film = { epsr: 10, species: { A: sp, B: sp, C: sp } }, up = { ...sp, mu0: 60 * RT }, c0 = { A: 1, B: 0.5, C: 0.5 }, hold = (mu) => ({ V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: { A: { type: 'equilibrium', mu: mu * RT } } });
  return [compile({ T, species: ['A', 'B', 'C'].map((name) => ({ name, z: 0 })), materials: { one: film, wall: { epsr: 10, species: { A: sp, B: up, C: up } }, two: film },
    regions: [{ name: 'one', material: 'one', length: 1e-7, c0 }, { name: 'wall', material: 'wall', length: 1e-7, c0: { A: 1, B: 0.5 * Math.exp(-60), C: 0.5 * Math.exp(-60) } }, { name: 'two', material: 'two', length: 1e-7, c0 }], interfaces: [{ dipole: 0 }, { dipole: 0 }],
    bulkReactions: [['A = B', 1e-18], ['A = C', 1e-18], ['B = C', 1]].map(([equation, k]) => ({ equation, kf: { one: k, two: 1 } })), contacts: { left: hold(-5), right: hold(-7) } }), Math.log(0.5 / 1000)];
}

// the grid a message gives, written into the definition it was read on
function gridBy(def, message) { // (a fix)
  const next = structuredClone(def), name = /region '([^']*)'/.exec(message)?.[1], all = [next.grid, ...next.regions.map((r) => r.grid)].filter(Boolean);
  const by = /divided by (\d+), with ratio: ([\d.]+\d)/.exec(message);
  if (by) { for (const g of all) { for (const k of ['hmin', 'hmax']) if (g[k]) g[k] /= by[1]; g.ratio = +by[2]; } return next; }
  const said = message.slice(message.search(/(?:Set |grid: \{|, or hmin)/)), got = {};
  for (const k of ['hmin', 'hmax', 'ratio']) { const v = numberAfter(said, k); if (Number.isFinite(v)) got[k] = v; }
  if (/hmin and hmax:/.test(said)) got.hmin = got.hmax;
  assert.ok(Object.keys(got).length, message);
  if (name) { const reg = next.regions.find((r) => r.name === name); reg.grid = { ...reg.grid, ...got }; } else next.grid = { ...next.grid, ...got };
  return next;
}
const definitionOf = (r) => ownerOf(r).device.definition;
// the grid as every warning of a code asks, and the run again
const regridded = (code, run) => (w, r) => run(compile(r.warnings.filter((x) => x.code === code).reduce((def, x) => gridBy(def, x.fix), definitionOf(r))));

// What a fix gives to write, its warning has as a field too, so that nobody reads it out of prose: a grid as regrid, else a number
// under its option's name; but for mu0T, which is the device's T, a held current, nine tenths of limit, and a voltage at terminal, V.
// (an option's value in the definition as it is, a beam's or a diffusivity's, is no news: not asked for)
function unfielded(w) {
  if (/^(Nothing here|As one beam)/.test(w.fix ?? 'As one beam')) return [];
  const grids = Object.values(w.regrid?.regions ?? {}), near = (a, b) => Number.isFinite(b) && Math.abs(a - b) <= 0.05 * Math.abs(b), out = [];
  for (const [said, key, number] of w.fix.matchAll(/(\w+)(?: and hmax)?: (-?\d+(?:\.\d+)?(?:e-?\d+)?)/g)) {
    const v = Number(number), has = /^(hmin|hmax|hLeft|hRight|ratio|minCells)$/.test(key) ? grids.map((g) => g[key]) : key === 'mu0T' ? [w.T] : key === w.terminal ? [w.V, 0.9 * w.limit] : [w[key]];
    if (v !== 0 && !has.some((x) => near(v, x))) out.push(said);
  }
  for (const [said, field, number] of [[/solarPhotonFlux\(([\d.]+)\)/, 'gap'], [/add ([\de.-]+) to each x/, 'from'], [/take it from x = ([\de.-]+)/, 'from']].flatMap(([re, f]) => { const m = re.exec(w.fix); return m ? [[m[0], f, m[1]]] : []; })) if (!near(Number(number), w[field])) out.push(said);
  return out;
}
// (and the grid in regrid is the one the sentence makes, to the node; cells all cut by one factor are said to two figures)
function sameGrid(w, r) {
  if (!w.regrid || /^Nothing here/.test(w.fix) || w.finer || w.trust) return;
  const { device } = ownerOf(r), by = compile(gridBy(device.definition, w.fix));
  assert.deepEqual([...device.regrid(w.regrid).x], [...by.x], w.fix);
}

// --- devices
const salted = (names, more = {}) => ({ species: names.map(([name, z]) => ({ name, z, cRef: 1000 })), materials: { water: { epsr: 78.4, species: Object.fromEntries(names.map(([n]) => [n, { D: 1e-9, mu0: 0 }])), ...more } } });
const NaCl = [['Na+', 1], ['Cl-', -1]], plate = (more) => ({ phi: { type: 'pinned', zeroCharge: 0 }, ...more });
const cell = ({ V = 0, hmin = 1e-10, c = 100, length = 1e-6, right = plate({ V }), reg, lib } = {}) => compile({ T, library: [salted(NaCl, lib)], regions: [{ name: 'cell', material: 'water', length, c0: { 'Na+': c, 'Cl-': c }, ...reg }], contacts: { left: plate({ V: 0 }), right }, grid: { hmin, hmax: 5e-8, ratio: 1.1 } });
const diode = (patch = (d) => d) => compile(patch({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 4e-9, hmax: 80e-9 } }));
const bar = () => { const N = units.perCm3(1e15), tau = 1e-6; return compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'bar', material: 'Si', length: 300e-6, donors: N }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (tau * N) } }], light: { lamp: { material: 'Si', rate: 1e-3 * N / tau } } }); };
const mu = (c) => ({ type: 'equilibrium', mu: RT * Math.log(c) });
const film = (c) => compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } }, regions: [{ name: 'film', material: 'w', length: 1e-3, c0: { X: 1 } }], contacts: { left: { species: { X: mu(c) } } }, grid: { hmin: 2e-7, hmax: 2e-5, ratio: 1.2 } });
// A used up by a fast reaction inside a film whose cells are longer than the layer it reacts in
const layer = (grid = { hmin: 1e-7, hmax: 1e-6 }) => compile({ T, species: ['A', 'B'].map((name) => ({ name, z: 0, cRef: 1 })), materials: { w: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 }, B: { D: 1e-9, mu0: -2e4 } } } }, regions: [{ name: 'film', material: 'w', length: 1e-5, c0: { A: 1, B: 1e-3 } }],
  contacts: { left: { species: { A: mu(1), B: mu(1e-3) } } }, bulkReactions: [{ equation: 'A = B', kf: { w: 1e7 } }], grid });
const iron = (Tk, water) => compile({ T: Tk, library: [water, metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
  interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { equation: 'Fe3+ + e- = Fe2+', at: { 'Fe3+': 1000, 'Fe2+': 1000 } } } }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }] } },
  contacts: { left: ohmic({ carriers: ['e-'] }), right: bath({ 'K+': 1000, 'Cl-': 1020.003, 'Fe3+': 1e-3, 'Fe2+': 10 }, { reference: AgAgCl, V: 0 }) }, grid: { hmin: 10e-9, hmax: 1e-6 } });
const particle = (mu0) => { const cMax = 3e4, R = 5e-6, skin = R / 50; return compile({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'Li', z: 0 }, { name: 'e-', z: -1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-14, mu0, cMax, ocv: { x: [0.01, 0.5, 0.99], E: [4.1, 4, 3.9] } } } } }, geometry: { type: 'spherical', r0: 0 }, regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: 0.5 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } }, ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } }, grid: { hmin: R / 400, hmax: R / 40 } }); };
const tube = (contacts) => compile({ T, species: ['A', 'B'].map((name) => ({ name, z: 0, cRef: 1 })), materials: { gas: { epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: { closure: { total: 40 }, D: { 'A|B': 1e-5 } } } }, regions: [{ name: 'tube', material: 'gas', length: 0.1, c0: { A: 20, B: 20 } }], contacts, grid: { hmin: 0.01, hmax: 0.01 }, bulkReactions: [{ equation: 'A = 2 B', kf: { gas: 5 } }] });
// two couples tethered to a face they fill but for a share b
const tethered = (b) => { const s = { 'Na+': 100, 'Cl-': 100 }, lib = salted(NaCl, { epsr: 0 }); return compile({ T, library: [lib, metal('Pt')], regions: [{ name: 'm', material: 'Pt', length: 1e-7 }, { name: 'el', material: 'water', length: 1e-6, c0: s }],
  interfaces: { 'm|el': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, surface: Object.fromEntries([[0, 0, 0.7], [1, -10e3, 0.3]].flatMap(([k, mu0, share]) => ['Ox', 'Red'].map((n) => [`${n}${k}`, { capacity: 1e-5, mu0, theta0: (share * (1 - b)) / 2 }]))), reactions: [0, 1].map((k) => ({ equation: `Ox${k} + Na+ + e- = Red${k}`, k0: 1e-2, alpha: 0.5 })) } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(s, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 1e-8, hmax: 1e-7 } }); };
const floating = () => { const c = { 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }; return compile({ T, library: [{ species: [['K+', 1], ['Cl-', -1], ['Fe3+', 3], ['Fe2+', 2]].map(([name, z]) => ({ name, z, cRef: 1000 })), materials: { water: { epsr: 0, T, mu0T: T, species: { 'K+': { D: 1.957e-9, mu0: -283270 }, 'Cl-': { D: 2.032e-9, mu0: -131228 }, 'Fe3+': { D: 6.04e-10, mu0: -4700 }, 'Fe2+': { D: 7.19e-10, mu0: -78900 } } } } }, metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5, c0: c }], interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0.6 }, diffuse: { epsr: 78.4 }, surface: { Clads: { mu0: -62000, capacity: 2e-5, theta0: 0.1 } }, reactions: [{ equation: 'Cl- = Clads + e-', k0: 0.001, alpha: 0.5 }, { equation: 'Fe3+ + e- = Fe2+', k0: 0.001, bare: true }] } },
  contacts: { left: { I: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } }, right: { V: 0, bath: { c, reference: 'Cl-' } } }, grid: { hmin: 1e-8, hmax: 1e-6 } }); };
// (a solve from a state as it stands, the warnings its own state carries)
const steadyOf = (dev, r) => ({ ok: true, state: r.state, terminals: r.terminals, warnings: steadyWarnings(stateModel(internalsOf(dev).model, r.state), { ok: true, state: r.state, diagnostics: {} }) });
const brusselatorFilm = (b, off) => { const K = 1e3, g = 12 * RT, M = { A: g, B: 3 * g, D: 0, E: -g, X: 0, Y: 2 * g, W: g }, at = { A: M.A, B: M.B + RT * Math.log(b), D: M.D, E: M.E }, held = Object.fromEntries(Object.entries(at).map(([n, m]) => [n, { type: 'equilibrium', mu: m }]));
  return compile({ T, species: Object.keys(M).map((name) => ({ name, z: 0 })), materials: { film: { epsr: 10, species: Object.fromEntries(Object.entries(M).map(([n, mu0]) => [n, { D: 'ABDE'.includes(n) ? 1e-3 : 1e-9, mu0, cRef: 1 }])) } }, regions: [{ name: 'film', material: 'film', length: 1e-6, c0: { A: 1, B: b, D: 1, E: 1, X: 1 + off, Y: b, W: b / K }, grid: { minCells: 8 } }],
    bulkReactions: [['A = X', 1], ['2 X + Y = W', 1], ['W = 3 X', K], ['B + X = Y + D', 1], ['X = E', 1]].map(([equation, kf]) => ({ equation, kf: { film: kf } })), contacts: { left: plate({ V: 0, species: held }), right: plate({ V: 0, species: held }) } }); };
const junction = (T1, ions, left, right, { x, L, grid, epsr }) => compile({ T: T1, species: ions.map(([name, z]) => ({ name, z, cRef: 1000 })), materials: { water: { epsr, species: Object.fromEntries(ions.map(([n, , D]) => [n, { D, mu0: 0 }])) } }, grid, regions: [{ name: 'zone', material: 'water', length: L, c0: Object.fromEntries(ions.map(([n]) => [n, { x: x.map((v) => v * L), values: [left[n], left[n], right[n], right[n]] }])) }], contacts: { left: { V: 0, bath: { c: left, reference: 'Cl-' } }, right: { I: 0, bath: { c: right, reference: 'Cl-' } } } });
const sharp = () => junction(300, [['Na+', 1, 1.3993330231115009e-9], ['Zn2+', 2, 7.374296216247264e-10], ['Cl-', -1, 2.1315177683377585e-9], ['SO42-', -2, 1.1171586728738744e-9]], { 'Na+': 456.1947811469336, 'Zn2+': 0.4511588351034126, 'Cl-': 143.5375839485088, 'SO42-': 156.7797574343158 }, { 'Na+': 1.0080665773451025, 'Zn2+': 0.17889756663585832, 'Cl-': 0.5508284385839783, 'SO42-': 0.4075166360164204 }, { x: [0, 0.45, 0.55, 1], L: 0.00035013889092151847, grid: { hmin: 1e-9, hmax: 3.5e-5, ratio: 1.5 }, epsr: 78.3 });
const traces = () => junction(293.15, [['Na+', 1, 1.312e-9], ['Cl-', -1, 1.998e-9], ['Cs+', 1, 2.024e-9], ['F-', -1, 1.45e-9]], { 'Na+': 10, 'Cl-': 10, 'Cs+': 135, 'F-': 135 }, { 'Na+': 145, 'Cl-': 145, 'Cs+': 1e-6, 'F-': 1e-6 }, { x: [0, 0.49, 0.51, 1], L: 4e-4, grid: { hmin: 4e-6, hmax: 4e-6 }, epsr: 0 });
// a lit wafer's voltage after its lamp goes off, in forty calls that each leave the next a little of their error
const wafer = (rtol, calls = 40, rough = null) => { const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'base', material: 'Si', length: 1e-5, acceptors: units.perCm3(1e16) }], contacts: { left: ohmic({ carriers: ['e-'], phi: 'uncharged', V: 0 }), right: ohmic({ carriers: ['h+'], phi: 'uncharged' }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-4, tauP: 3e-4 } } }], light: { lamp: { material: 'Si', rate: units.perCm3(2.37e20) } }, grid: { hmin: 1e-6, hmax: 1e-6 } });
  let s = ok(dev.solve({ I: { right: 0 } })); for (let k = 1; k <= calls; k++) s = ok(dev.advance({ from: s, to: (1.48e-3 * k) / calls, light: 0, rtol, ...(rough && k < calls && { rtol: rough, numerics: { errorControl: 'local' } }) })); return s; };
// a seed of X too small for the floor set over it, growing
const seed = () => compile({ T, species: ['A', 'X', 'W'].map((name) => ({ name, z: 0 })), materials: { film: { epsr: 10, species: { A: { D: 1e-9, mu0: 30 * RT, cRef: 1 }, X: { D: 1e-9, mu0: 0, cRef: 1 }, W: { D: 1e-9, mu0: 15 * RT, cRef: 1 } } } }, regions: [{ name: 'film', material: 'film', length: 1e-6, c0: { A: 1, X: 1e-30, W: 1e-33 }, grid: { minCells: 8 } }],
  bulkReactions: [{ equation: 'A + X = W', kf: { film: 1 } }, { equation: 'W = 2 X', kf: { film: 1e3 } }], contacts: { left: plate({ V: 0 }), right: plate({ V: 0 }) } });
// two rooms no ion passes between, a plated port in the second: no current's weight on the state is single there
const twoRooms = () => { const L = 1e-5; return compile({ T: 300, species: [['K+', 1], ['Cl-', -1], ['M+', 1]].map(([name, z]) => ({ name, z, cRef: 1000 })).concat({ name: 'e-', z: -1 }), materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283000 }, 'Cl-': { D: 2.03e-9, mu0: -131000 }, 'M+': { D: 1e-9, mu0: 70000 } } } },
  regions: [{ name: 'r0', material: 'water', length: L, c0: { 'K+': 30, 'M+': 50, 'Cl-': 80 } }, { name: 'r1', material: 'water', length: L, c0: { 'K+': 20, 'M+': 60, 'Cl-': 80 } }], interfaces: { 'r0|r1': { phi: 'uncharged', species: {} } }, contacts: { left: { bath: { c: { 'K+': 20, 'Cl-': 20 }, reference: 'Cl-', sealed: ['M+'] }, V: 0 }, right: { phi: 'uncharged' } },
  ports: { el: { region: 'r1', window: [L, 2 * L], terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 }, reactions: [{ equation: 'M+ + e- = M(s)', fixed: { 'M(s)': 0 }, k0: 2e-8, alpha: 0.5 }] } }, grid: { hmin: 4e-7, hmax: 3e-6 } }); };
const gated = (window) => compile({ T, library: [salted(NaCl, { epsr: 0 })], regions: [{ name: 'el', material: 'water', length: 1e-6, c0: { 'Na+': 100, 'Cl-': 100 } }], contacts: { left: { phi: 'uncharged', species: { 'Na+': 'blocked', 'Cl-': 'blocked' } }, right: { V: 0, bath: { c: { 'Na+': 100, 'Cl-': 100 }, reference: 'phi' } } },
  ports: Object.fromEntries(Object.entries(window).map(([n, w]) => [n, { region: 'el', area: 1e6, V: 0.3, capacitance: { C: 1, zeroCharge: 0 }, window: w }])), grid: { hmax: 1.25e-7, minCells: 8 } });
const halfCell = (epsr) => { const s = { 'Na+': 10, 'Cl-': 10 }; return compile({ T, library: [aqueous(['Na+', 'Cl-'], { epsr }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'cell', material: 'water', length: 1e-5, c0: s, ...(epsr && { grid: { hmin: 2e-10, hmax: 5e-7 } }) }],
  interfaces: { 'Pt|cell': { capacitance: { C: 0.2, zeroCharge: 0 }, ...(!epsr && { diffuse: { epsr: 78.4 } }) } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(s, { reference: 'Cl-', V: 0 }) } }); };
const wave = () => pulse({ start: 1e-9, width: 1e-9, amplitude: 0.3, rise: 0.2e-9 });
const liquid = (right) => { const base = claimDevices()['Maxwell–Stefan: a concentrated Li⁺ X⁻ in S, a port on X⁻'].def, mat = base.materials.el; return compileCore({ ...base, materials: { el: { ...mat, maxwellStefan: { ...mat.maxwellStefan, closure: { volumes: { 'Li+': 1e-4, 'X-': 0, S: 1e-4 } } } } }, contacts: { ...base.contacts, ...(right && { right }) } }); };
const traced = (D, options) => { const m = compileCore(D.def, { records: D.records }), from = ok(solveCore(m, null)).state; return (more) => branchCore(m, from, { ...options, ...more }); };
const fading = () => { const reactions = [rx.srh({ tauN: 1e-6, tauP: 2e-6 })], { p0 } = slab({ reactions }); return advanceCore(compileCore(slab({ d: 1e-3 * p0, reactions }).def), null, {}, { t1: 2e-6, rtol: 1e-8, errorScale: 'change', concentrationAtol: 0 }); };
const chain = (name, rtol, calls) => { const rec = drawn[name], dev = compile(rec.def); let from; for (const call of rec.scenario.calls.slice(0, calls)) from = ok(dev.advance({ ...(from && { from }), to: call.to, ...call.controls, rtol, numerics: rec.numerics ?? {} })); return from; };
const { def: ironDef, plan: ironPlan } = families.echem(rng(hash('echem') + 5020));

// Each code: make() → { r, heed?(w, r) } the result that carries it, and the run again as the message says; stays, why the
// warning can't go by it; turns, how many times it takes.
const CASES = {
  'grid.error': { make: () => { const { grid, ...def } = perovskiteCell(); return { r: compile({ ...def, regions: def.regions.map(({ grid: g, ...r }) => r) }).solve(), heed: regridded('grid.error', (d) => d.solve()) }; } },
  'grid.error, by its regrid': { make: () => { const dev = cell({ V: 0.2, hmin: 2e-9 }); return { r: dev.solve(), heed: (w) => dev.regrid(w.regrid).solve() }; } },
  'grid.error, every cell': { turns: 2, make: () => ({ r: layer({ hmin: 3e-8, hmax: 1e-6 }).solve(), heed: regridded('grid.error', (d) => d.solve()) }) },
  // (its region given a grid of its own: cells cut without their ratio left it at 2.2% however often)
  'grid.error, a region\'s own grid': { turns: 2, make: () => { const { def, plan } = families.echem(rng(hash('echem') + 126)), own = structuredClone(def), run = (d) => (d.solve ? d : compile(d)).solve({ V: { [plan.side]: plan.V } }); own.regions.find((r) => r.name === 'cell').grid = { ...def.grid, hmin: 1.5e-11, ratio: 1.2 }; return { r: run(own), heed: regridded('grid.error', run) }; } },
  'grid.error, past any number': { turns: 4, make: () => ({ r: layer().solve(), heed: regridded('grid.error', (d) => d.solve()) }) },
  // (cold, grid.error speaks beside it with the plate's charge and how far off it is, and it is a note: next)
  // (warm too: a rule of thumb that speaks is judged by the grid's own estimate)
  'grid.debye, warm': { note: true, make: () => { const run = (d) => d.solve({ from: ok(d.solve()), V: { right: 0.02 } }); return { r: run(cell({ hmin: 4e-10 })), heed: regridded('grid.debye', run) }; } },
  'grid.debye, beside its number': { note: true, make: () => { const dev = cell({ V: 0.02, hmin: 4e-10 }); return { r: dev.solve(), heed: (w, r) => dev.regrid(r.warnings.find((x) => x.code === 'grid.error').regrid).solve() }; } },
  'grid.debye, its first cell short enough': { note: true, make: () => { const run = (d) => d.solve({ from: ok(d.solve()), V: { right: 0.001 } }), slow = cell({ length: 1e-3 }).definition; slow.grid = { hmin: 0.24e-9, hmax: 5e-5, ratio: 1.2 }; return { r: run(compile(slow)), heed: regridded('grid.debye', run) }; } },
  'grid.debye, in a run': { make: () => { const run = (d) => d.advance({ from: ok(d.solve()), by: 1e-9, V: { right: 0.1 }, promise: false }); return { r: run(cell({ hmin: 2e-9 })), heed: regridded('grid.debye', run) }; } },
  'grid.depleted': { make: () => { const b = { 'Ag+': 10, 'NO3-': 10 }, dev = compile({ T, library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')], regions: [{ name: 'Ag', material: 'Ag', length: 1e-6 }, { name: 'layer', material: 'water', length: 20e-6, c0: b }],
    interfaces: { 'Ag|layer': { phi: 'uncharged', reactions: [{ ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0: 1e-2 }] } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.68 }), right: bath(b, { reference: 'phi', V: 0 }) }, grid: { hmin: 2e-6, hmax: 2e-6 } }), run = (d) => d.solve({ from: ok(d.solve({ I: { left: 0 } })), V: { left: -0.35 } }); return { r: run(dev), heed: regridded('grid.depleted', run) }; } },
  'statistics.concentrated, at an analytic layer': { make: () => { const b = { 'K+': 100, 'Cl-': 100 }, run = (C) => compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Au')], regions: [{ name: 'Au', material: 'Au', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5, c0: b }], interfaces: { 'Au|water': { capacitance: { C, zeroCharge: 0 }, diffuse: { epsr: 78.4 } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.6 }), right: bath(b, { reference: 'phi', V: 0 }) } }).solve(); return { r: run(1), heed: () => run(0.2) }; } },
  'definition.she': { make: () => { const b = { 'K+': 100, 'H+': 1e-4, 'Cl-': 135.0001, 'Fe3+': 5, 'Fe2+': 10 }, run = (reference) => compile({ T, library: [aqueous(Object.keys(b), { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 2e-5, c0: b }], interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] } }, contacts: { left: ohmic({ carriers: ['e-'], I: 0 }), right: bath(b, { ...reference, V: 0 }) } }).solve(); return { r: run({ reference: kit.SHE }), heed: (w) => { const s = run({ reference: kit.SHE, offset: numberAfter(w.fix, 'offset') }); assert.ok(Math.abs(s.terminals.left.V - 0.7512) < 2e-4, `${s.terminals.left.V}`); assert.equal(run({ reference: kit.RHE }).warnings.length, 0); return s; } }; } },
  'definition.adsorbate-mu0': { make: () => { const b = { 'K+': 100, 'Cl-': 100 }, run = (mu0) => compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Au')], regions: [{ name: 'Au', material: 'Au', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5, c0: b }], interfaces: { 'Au|water': { capacitance: { C: 0.3, zeroCharge: 0 }, diffuse: { epsr: 78.4 }, inner: { right: { C: 0.6, adsorbates: { 'Cl-': { mu0, sites: 1e-6, k: 1e-3 } } } } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(b, { reference: 'phi', V: 0 }) } }).solve(); return { r: run(-1e4), heed: (w) => run(Number(/mu0: (-?\d+)/.exec(w.fix)[1])) }; } },
  'grid.drift': { make: () => { const run = (d) => d.solve({ V: { right: 100 } }); return { r: run(bar()), heed: regridded('grid.drift', run) }; } },
  'grid.salt-end': { make: () => {
    const el = { V: 0, terminal: 'Na+', phi: 'bulk', species: { 'Na+': 'equilibrium', 'Cl-': 'blocked' } };
    const dev = compile({ T, library: [salted(NaCl, { epsr: 0 })], regions: [{ name: 'cell', material: 'water', length: 1e-4, c0: { 'Cl-': 1000 } }],
      contacts: { left: el, right: el }, grid: { hmin: 3e-7, hmax: 3e-6 } });
    const run = (d) => d.advance({ from: ok(d.solve()), by: 0.512, I: { right: 7500 }, promise: false });
    return { r: run(dev), heed: (w) => run(dev.regrid(w.regrid)) };
  } },
  'grid.front': { make: () => ({ r: film(1e-6).advance({ to: 1e-5 }), heed: regridded('grid.front', (d) => d.advance({ to: 1e-5 })) }) },
  'statistics.concentrated': { make: () => { const run = (c) => { const s = { 'K+': c, 'Cl-': c }; return compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'cell', material: 'water', length: 1e-5, c0: s }], contacts: { left: bath(s, { reference: 'phi', V: 0 }), right: bath(s, { reference: 'phi', V: 0 }) } }).solve(); }; return { r: run(5100), heed: (w) => run(0.45e3 * Number(/past the (\d+) /.exec(w.message)[1])) }; } },
  'transport.outrun': { make: () => { const bar = (L) => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: L, donors: units.perCm3(1e17) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } }).solve({ V: { right: 1 } }); return { r: bar(1e-7), heed: (w) => bar(w.length) }; } },
  'transport.breakdown': { make: () => { const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 5e-7, donors: units.perCm3(1e18) }, { name: 'p', material: 'Si', length: 1e-5, acceptors: units.perCm3(1e16) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, grid: { hmin: 2e-10, hmax: 1e-7 } });
    return { r: dev.solve({ V: { right: -100 } }), heed: (w) => { assert.match(w.fix, /Keep the reverse voltage lower/); return dev.solve({ V: { right: -20 } }); } }; } },
  'statistics.degenerate': { make: () => { const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e20) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) } }); return { r: dev.solve(), heed: (w, r) => { const def = definitionOf(r), [, name, type, sp] = /Give (\w+) statistics: \[\{ type: '([^']*)', species: \['([^']*)'\] \}\]/.exec(w.fix); def.materials[name].statistics = [{ type, species: [sp] }]; const s = ok(compile(def).solve()), mid = r.phi.length >> 1;
    // (the doping sets the density, and the contacts the level: what the statistics move is φ, by what it says)
    assert.ok(Math.abs(1e3 * Math.abs(s.phi[mid] - r.phi[mid]) / Number(/off by ([\d.]+) mV/.exec(w.message)[1]) - 1) < 0.06, `${s.phi[mid]} ${r.phi[mid]}`); return s; } }; } },
  'statistics.debye-huckel': { make: () => { const run = (c) => cell({ c, hmin: 5e-11, length: 1e-7, lib: { statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], a: 4e-10 }] } }).solve(); return { r: run(800), heed: (w) => run(990 * Number(/past the ([\d.]+) M/.exec(w.message)[1])) }; } },
  'mixture.compression': { make: () => ({ r: tube({ left: {}, right: {} }).solve(), heed: () => tube({ left: {}, right: { species: { A: mu(20), B: mu(20) } } }).solve() }) },
  'mixture.compression, a liquid': { make: () => ({ r: solveCore(exchanging(), null), heed: () => solveCore(exchanging(true), null) }) },
  'definition.profile': { make: () => { const table = (a) => diode((d) => { d.regions[1].acceptors = { x: [a, a + 1e-6], values: [units.perCm3(1e16), units.perCm3(5e15)] }; return d; }).solve(); return { r: table(0), heed: (w) => table(Number(/add ([\d.e-]+) to each x/.exec(w.fix)[1])) }; } },
  'steady.run-flat': { make: () => { const dev = compile(lemon()); return { r: dev.solve({ V: { right: 0.3 } }), heed: () => dev.advance({ V: { right: 0.3 }, by: 1 }) }; } },
  'steady.run-flat, on from a run': { make: () => { const dev = compile(lemon()), from = ok(dev.advance({ V: { right: 0.3 }, by: 1 })); return { r: dev.solve({ from, V: { right: 0.3 } }), heed: () => dev.advance({ from, V: { right: 0.3 }, by: 1 }) }; } },
  'definition.trace': { note: true, make: () => { const at = (k) => { const c = { 'K+': k, 'Na+': 100, 'Cl-': 100 + k }; return compile({ T: 298.15, library: [aqueous(['K+', 'Na+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-6, c0: { 'K+': 1, 'Na+': 100, 'Cl-': 101 } }], contacts: { left: bath(c, { reference: 'phi', V: 0 }) } }).solve(); }; return { r: at(0), heed: () => at(1e-6) }; } },
  'definition.left-behind': { make: () => { const L = 1e-6, dev = diode((d) => { d.ports = { tap: { region: 'p', window: [2 * L - 5e-8, 2 * L], V: 0, terminal: 'h+', species: { 'h+': { type: 'conductance', G: 1e6 } } } }; return d; }), run = (more) => dev.edit({ 'regions/p/length': 1.5 * L, ...more }).solve(); return { r: run(), heed: (w) => { const [, path, x0, x1] = /'(ports\/tap\/window)': \[([\d.e-]+), ([\d.e-]+)\]/.exec(w.fix); return run({ [path]: [Number(x0), Number(x1)] }); } }; } },
  // (each way the fix gives, taken in turn: one ion shut out, the other let through at a rate)
  'definition.unnamed': { make: () => { const run = (more) => { const out = { 'Na+': 145, 'K+': 5, 'Cl-': 150 }, inn = { 'Na+': 10, 'K+': 140, 'Cl-': 150 }; return compile({ T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: ['out', 'in'].map((name) => ({ name, material: 'water', length: 1e-6 })), interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78 }, species: { 'K+': { type: 'permeability', P: 1e-7 }, ...more } } }, contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inn, { reference: 'phi', I: 0 }) } }).solve(); };
    return { r: run({}), heed: (w) => { const [, name, link] = /write each: '([^']*)': '(\w+)'/.exec(w.fix); return run({ [name]: link, ...Object.fromEntries(w.species.filter((n) => n !== name).map((n) => [n, { type: 'permeability', P: 1e-9 }])) }); } }; } },
  'definition.mu0T': { make: () => { const water = aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }); water.materials.water.T = 310.15; const run = (w) => iron(310.15, w).solve({ V: { left: 0.4 } }); return { r: run(water), heed: (w) => run(aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0, T: numberAfter(w.fix, 'mu0T') })) }; } },
  'definition.host-mu0': { make: () => ({ r: particle(0).solve(), heed: (w) => particle(numberAfter(w.fix, 'mu0')).solve() }) },
  'definition.barrier': { make: () => { const run = (zeroCharge, more) => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 2e-6, ...more }], contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: { type: 'pinned', zeroCharge } }, right: ohmic({ V: 0 }) }, grid: { hmin: 1e-9, hmax: 4e-8 } }).solve();
    // (a 0.85 eV barrier for e-, then a 0.4 eV one for h+, each by what the message says B is)
    return { r: run(-0.85, { donors: units.perCm3(1e16) }), heed: (w) => { const [, e, h] = /B eV is zeroCharge: (.*) for e-, (.*) for h\+/.exec(w.fix), at = (law, B) => new Function('B', `return ${law}`)(B); const p = ok(run(at(h, 0.4), { acceptors: units.perCm3(1e16) })); assert.deepEqual(p.warnings, []); return run(at(e, 0.85), { donors: units.perCm3(1e16) }); } }; } },
  'definition.beam-twice': { make: () => { const run = (light) => { const b = semiconductor('GaAs', { material: 'AlGaAs' }); return compile({ T: 300, library: [semiconductor('GaAs'), b], regions: [{ name: 'w', material: 'AlGaAs', length: 1e-7, donors: units.perCm3(1e16) }, { name: 'a', material: 'GaAs', length: 1e-6, donors: units.perCm3(1e16) }], interfaces: { 'w|a': { dipole: 0 } }, contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, light }).solve(); };
    return { r: run({ a: { material: 'AlGaAs', flux: 1e-3, alpha: 2e7 }, b: { material: 'GaAs', flux: 1e-3, alpha: 1e6 } }), heed: (w) => { const s = ok(run(new Function(`return { ${/As one beam: (.*)\.$/.exec(w.fix)[1]} }`)())); assert.ok(Math.abs(s.light.a.total / 1e-3 - w.one) < 1e-9); return s; } }; } },
  'units.D': { make: () => { const run = (D) => diode((d) => { d.library[0].materials.Si.species['e-'].D = D; return d; }).solve(); return { r: run(36), heed: (w) => run(units.cm2PerS(Number(/units\.cm2PerS\(([\d.]+)\)/.exec(w.fix)[1]))) }; } },
  'units.gates': { make: () => { const run = (by) => compile(axonDef()).edit(by).solve(), at = { T: 300 }; return { r: run(at), heed: (w) => run({ ...at, ...Function('hodgkinHuxley', `return { ${/\(('interfaces.*)\)/.exec(w.fix)[1]} }`)(kit.hodgkinHuxley) }) }; } },
  'light.silicon': { make: () => { const run = (light) => diode((d) => { d.library = [semiconductor('GaAs')]; for (const g of d.regions) g.material = 'GaAs'; d.bulkReactions[0].kf = { GaAs: 1e8 }; d.light = light; return d; }).solve(), r = run(kit.siliconSunlight({ material: 'GaAs' })); return { r, heed: (w) => { const beam = { material: 'GaAs', flux: kit.solarPhotonFlux(Number(/solarPhotonFlux\(([\d.]+)\)/.exec(w.fix)[1])), alpha: 1e6 }; assert.ok(beam.flux < kit.solarPhotonFlux(1.12) && beam.flux > 0.99 * kit.solarPhotonFlux(1.424)); return run({ sun: beam }); } }; } },
  'cold.sealed': { make: () => { const dev = cell({ right: plate({ I: 0 }) }); return { r: dev.solve(), heed: (w, r) => dev.solve({ from: ok(dev.solve({ V: { right: 0.1 } })), I: { right: 0 } }) }; } },
  'solve.frozen': { make: () => { const dev = floating(), held = ok(dev.solve({ V: { left: 2.8242797822700827 } })); return { r: steadyOf(dev, ok(dev.advance({ from: held, by: 0, I: { left: 0 } }))), heed: (w) => { const V = numberAfter(w.fix, 'left'), s = ok(dev.solve({ from: ok(dev.solve({ V: { left: V } })), I: { left: 0 } })); assert.ok(Math.abs(s.terminals.left.V - V) < 1e-3, `it rests at ${s.terminals.left.V}, not ${V}`); return s; } }; } },
  'solve.slow': { stays: 'the state is right, and so is the time; a shorter run from c0 shows the film where it began, as the message says', make: () => { const [dev, level0] = slowFilms(), r = ok(dev.solve()); return { r, heed: () => { const soon = dev.advance({ by: 1e6, promise: false }); assert.ok(soon.ok, soon.reason); assert.ok(Math.abs(soon.mu.B[0] / RT - level0) < 1e-6, `${soon.mu.B[0] / RT}`); assert.ok(Math.abs(r.mu.B[0] / RT - level0) > 1); return r; } }; } },
  'solve.unbounded': { stays: 'it asks for a look, not a change', make: () => ({ r: tethered(2e-15).solve(), heed: (w, r) => { assert.match(w.fix, /compare it with a solve/); assert.equal(check(r).items.find((i) => i.name === 'balance').ok, true); return r; } }) },
  'advance.runaway': { make: () => { const dev = iron(T, aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 })), from = ok(dev.solve({ V: { left: 0.25 } })), D = IONS['Fe2+'].D, i = 277.5, run = (I, by) => dev.advance({ from, I: { left: I }, by }); return { r: run(i, 2 * Math.PI * D * ((10 * FARADAY) / (2 * i)) ** 2), heed: (w) => run(numberAfter(w.fix.slice(w.fix.indexOf('Hold')), 'left'), 10 * 50e-6 ** 2 / D) }; } },
  'advance.unstable-rest': { make: () => { const dev = brusselatorFilm(2.1, 1e-4); return { r: dev.advance({ to: 500 }), heed: (w) => { const r = dev.advance({ to: 200, maxStep: numberAfter(w.fix, 'maxStep') }); assert.ok(Math.abs(r.c.X[4] - 1) > 0.05, 'it swings'); return r; } }; } },
  'advance.gauss-fallback': { note: true, make: () => { const dev = sharp(), from = ok(dev.advance({ by: 1e-9 })); return { r: dev.advance({ from, by: 4e-9, V: { left: ramp({ from: 0, to: 0.25, start: from.state.time, duration: 2e-9 }) }, numerics: { initialStep: 1.5e-9 } }) }; } },
  'advance.split-unread': { note: true, stays: 'it names where the split can be read, which the message says to show', make: () => { const dev = compile({ T, library: [salted([['K+', 1], ['Cl-', -1]]), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-5, c0: { 'K+': 100, 'Cl-': 100 }, grid: { hmin: 2e-10, hmax: 5e-7 } }], interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge: 0 } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: { V: 0, terminal: 'Cl-', species: { 'Cl-': 'equilibrium' }, capacitance: { C: 0.05, zeroCharge: 0 } } } }); return { r: dev.advance({ from: ok(dev.solve()), by: 1e-7, V: { right: 0.05 }, R: { right: 1e-3 } }), heed: (w, r) => { const path = /Show (r\.terminals\.right\.ledger)/.exec(w.fix)[1].split('.').slice(1), split = path.reduce((o, k) => o[k], r); assert.ok(Number.isFinite(split.conduction) && Number.isFinite(split.displacement)); return r; } }; } },
  'advance.budget': { note: true, make: () => { const dev = diode(); return { r: dev.advance({ from: ok(dev.solve()), by: 1e-9, V: { right: 0.3 }, budgetMs: 0 }), heed: (w, r) => { let x = r, n = 0; while (!x.done && n++ < 5000) x = ok(dev.advance({ from: x, to: numberAfter(w.fix, 'to'), budgetMs: 20 })); return x; } }; } },
  // (a page whose clock asks every frame for more than it can run: let go on, with time for its steps, it gets there)
  'advance.behind': { make: () => { const dev = diode(), film = (from, by, n) => { let r = from; for (let k = 0; k < n; k++) r = ok(dev.advance({ from: r, by, V: { right: 0.3 }, promise: false, budgetMs: 0 })); return r; };
    return { r: film(ok(dev.solve()), 1e-6, 12), heed: (w, r) => ok(dev.advance({ from: r, by: 1e-6, V: { right: 0.3 }, promise: false, budgetMs: 1e4 })) }; } },
  // (a frame that inherits an error a plot would show: 'local' steps made it, and the frame can't rerun)
  'advance.budget, over what it promised': { make: () => { const dev = traces(), run = (rtol, more) => dev.advance({ from: ok(dev.advance({ to: 3e-4, rtol: 10 * rtol, numerics: { errorControl: 'local' } })), to: 1e-2, rtol, budgetMs: 0, numerics: { initialStep: 1e-6 }, ...more });
    return { r: run(3e-3), heed: () => { for (const s of [run(3e-4), run(3e-3, { promise: false })]) assert.deepEqual(ok(s).warnings.map((w) => [w.code, w.note]), [['advance.budget', true]]); return { ok: true, warnings: [] }; } }; } },
  'advance.state-error': { make: () => { const dev = seed(), run = (more) => dev.advance({ to: 20, numerics: { concentrationAtol: 1e-20, ...more } }); return { r: run(), heed: (w) => { const at = numberAfter(w.fix, 'concentrationAtol'); assert.ok(at > 0 && at <= 1e-22); return run({ concentrationAtol: at }); } }; } },
  'advance.state-error, too small to see': { note: true, make: () => { const dev = traces(), run = (rtol) => dev.advance({ from: ok(dev.advance({ to: 3e-4, rtol, numerics: { errorControl: 'local' } })), to: 3.05e-4 }); return { r: run(1e-3), heed: () => run(1e-4) }; } },
  // (an error a plot would show: 'local' steps at 1% made it)
  'advance.accuracy': { make: () => ({ r: wafer(1e-3, 2, 1e-2), heed: (w) => { assert.ok(wafer(1e-3, 1).warnings.every((x) => x.code !== 'advance.accuracy')); return wafer(numberAfter(w.fix, 'rtol'), 2); } }) },
  'advance.accuracy, too small to see': { note: true, stays: 'the error is a tenth as large, and so is what is asked of it', make: () => ({ r: wafer(2e-4), heed: (w) => wafer(numberAfter(w.fix, 'rtol')) }) },
  'advance.current-resolution': { note: true, make: () => ({ r: chain('cell 42', drawn['cell 42'].rtol, 4) }) },
  'advance.settled': { make: () => { const dev = compile({ T, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'cover', material: 'water', length: 1e-3, c0: { 'Na+': 1, 'Cl-': 1 } }], contacts: Object.fromEntries([['left', 500], ['right', 1]].map(([side, c]) => [side, bath({ 'Na+': c, 'Cl-': c }, { reference: 'phi', V: 0 })])) }); return { r: ok(dev.advance({ from: ok(dev.solve()), by: 1 })), heed: () => dev.advance({ by: 1 }) }; } },
  'advance.past-waveform': { make: () => { const dev = diode(), a = ok(dev.advance({ from: ok(dev.solve()), by: 3e-9, V: { right: wave() } })), run = (V) => dev.advance({ from: a, by: 3e-9, V: { right: V } }); return { r: run(wave()), heed: () => run(shift(wave(), a)) }; } },
  'record.face': { make: () => { const dev = diode(), run = () => dev.advance({ from: ok(dev.solve()), by: 1e-9, V: { right: 0.1 }, record: { every: 1e-9, probes: [{ x: 1e-6, quantity: 'phi' }] } }), axon = compile(axonDef()), at = (more) => axon.advance({ from: ok(axon.solve()), by: 1e-6, record: { every: 1e-6, probes: [{ x: 1e-6, species: 'K+', ...more }] } }); assert.ok(ok(run()).warnings.every((w) => w.code !== 'record.face'), 'a junction\'s φ is one'); return { r: at(), heed: (w) => at({ region: /region: '(\w+)'/.exec(w.fix)[1] }) }; } },
  'advance.waveform-dropped': { make: () => { const dev = diode(), a = ok(dev.advance({ from: ok(dev.solve()), to: 1.5e-9, V: { right: wave() } })), run = (more) => dev.advance({ from: a, to: 3e-9, ...more }); return { r: run(), heed: () => run({ V: { right: wave() } }) }; } },
  'advance.current-unestimated': { stays: 'it asks for a second run to compare with, which has no estimate either', make: () => { const dev = twoRooms(), from = ok(dev.solve()), run = (more) => dev.advance({ from, by: 3e-11, I: { el: 1e-3 }, ...more }); return { r: run(), heed: (w, r) => { const s = run({ rtol: numberAfter(w.fix, 'rtol') }); assert.ok(Math.abs(ok(s).terminals.left.current - r.terminals.left.current) < 1e-3 * Math.abs(r.terminals.left.current) + 1e-9); return r; } }; } },
  'advance.estimate-lost': { stays: 'it asks for a second run to compare with, which has no estimate either', make: () => { const dev = diode(), { state } = ok(dev.solve()), run = (step) => dev.advance({ from: { ...state, time: 0, carried: { lost: 'the step ending at t=1e-12: its back-substitution stalled' } }, by: 1e-9, V: { right: 0.01 }, step }); return { r: run(5e-12), heed: (w, r) => { const s = run(numberAfter(w.fix, 'step')); assert.ok(Math.abs(ok(s).terminals.right.current / r.terminals.right.current - 1) < 0.1); return r; } }; } },
  'advance.change-floor': { note: true, make: () => ({ r: fading() }) },
  'carry.restart': { note: true, make: () => { const dev = diode(); return { r: dev.edit({ 'regions/n/length': 1.1e-6 }).carry(ok(dev.advance({ from: ok(dev.solve()), by: 1e-9, V: { right: 0.2 } }))) }; } },
  'carry.charge': { make: () => { const dev = gated({ g1: [0, 6e-7] }); return { r: dev.edit({ 'ports/g1/window': [0, 3e-7] }).carry(ok(dev.solve())), heed: () => { const split = gated({ ga: [0, 3e-7], gb: [3e-7, 6e-7] }), s = ok(split.advance({ from: ok(split.solve()), by: 0.1, V: { gb: 0 } })); assert.ok(Math.abs(s.terminals.ga.charge - 0.0899) < 1e-3); return s; } }; } },
  'carry.charge, its doping': { make: () => { const ND = units.perCm3(1e16), dev = (N, c) => compile({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { Si: { epsr: 11.7, species: { 'e-': { D: 3.6e-3, mu0: 0, cRef: 48 } } } }, regions: [{ name: 'n', material: 'Si', length: 1e-6, fixedCharge: N * FARADAY, c0: { 'e-': c } }], contacts: { left: plate({ V: 0 }), right: plate({ V: 0 }) } }), d = dev(ND, ND); return { r: d.edit({ 'regions/n/fixedCharge': 2 * ND * FARADAY }).carry(ok(d.solve())), heed: () => dev(2 * ND, 2 * ND).solve() }; } },
  'carry.charge, a new grid': { note: true, make: () => { const dev = cell({ V: 0.1 }); return { r: dev.regrid({ hmin: 5e-10, hmax: 2e-8 }).carry(ok(dev.solve())) }; } },
  'carry.c0': { make: () => { const dev = diode(), next = dev.edit({ 'regions/n/c0': { 'e-': 2e-2 } }); return { r: next.carry(ok(dev.solve())), heed: () => next.solve() }; } },
  'carry.amount': { make: () => { const dev = compile({ ...ironDef, contacts: { ...ironDef.contacts, [ironPlan.side]: { ...ironDef.contacts[ironPlan.side], V: ironPlan.V } } }), next = dev.edit({ 'regions/cell/length': 0.8 * ironDef.regions.find((r) => r.name === 'cell').length }); return { r: next.carry(ok(dev.solve())), heed: () => next.solve() }; } },
  'impedance.neutral-bulk': { make: () => { const run = (dev, top) => dev.impedance({ from: ok(dev.solve()), terminal: 'left', f: [1e3, top] }), dev = halfCell(0); return { r: run(dev, 1e8), heed: (w) => run(dev, Number(/Above about ([\d.e]+) Hz/.exec(w.message)[1])) }; } },
  'impedance.neutral-bulk, resolved': { make: () => { const run = (dev) => dev.impedance({ from: ok(dev.solve()), terminal: 'left', f: [1e3, 1e8] }); return { r: run(halfCell(0)), heed: () => run(halfCell(78.4)) }; } },
  'stability.compression': { make: () => { const judge = (m) => stabilityCore(m, ok(solveCore(m, null)).state, { modes: 3 }); return { r: judge(exchanging()), heed: () => judge(exchanging(true)) }; } },
  'branch.unlocated': { make: () => { const run = traced(switchDevice({}), { to: 0.6, maxLocate: 1, locateTol: 1e-16 }); return { r: run(), heed: (w) => run({ step: numberAfter(w.fix, 'step'), maxLocate: 60, locateTol: 1e-10 }) }; } },
  'branch.mismatch': { make: () => { const run = traced(switchDevice({}), { to: 0.6, maxLocate: 1, locateTol: 1e-16 }); return { r: run(), heed: (w) => run({ step: numberAfter(w.fix, 'step'), maxLocate: 60, locateTol: 1e-10 }) }; } },
  'branch.budget': { note: true, make: () => { const dev = diode(); return { r: dev.branch({ from: ok(dev.solve()), terminal: 'right', to: 0.5, budgetMs: 0 }), heed: (w, r) => { let x = r, n = 0; while (!x.done && n++ < 500) x = ok(dev.branch({ from: x, terminal: 'right', to: numberAfter(w.fix, 'to'), budgetMs: 200 })); return x; } }; } },
};
// the sealed liquid that exchanges its solvent at one end, at the level it rests at; open: its Li⁺, which takes room too
function exchanging(open = false) {
  const m = liquid(), s = ok(solveCore(m, null)), j = m.layout.slotOf.get('eta@5:2');
  return liquid({ V: 0, terminal: 'X-', phi: 'bulk', species: { 'X-': { type: 'equilibrium', offset: 0 }, ...(open && { 'Li+': { type: 'equilibrium', offset: 0 } }), S: { type: 'equilibrium', mu: GAS_CONSTANT * m.spec.T * (s.state.u[j] + s.state.uLo[j]) } } });
}

const UNSIZED = new Set(['definition.unnamed', 'cold.sealed', 'advance.current-unestimated', 'advance.estimate-lost', 'carry.current', 'carry.c0', 'stability.compression']); // (nothing there has a size)
// (no device here makes a mode whose left is null: the words alone)
test('stability.left: a note, whichever of its causes', () => {
  for (const w of [leftMissing(['compress@0'], 3), leftMissing([], 2)]) assert.deepEqual([problems({ ...w, message: coded(w.message, w.code) }), w.note], [[], true]);
  assert.equal(leftMissing([], 0), null);
});

// (nor one whose carried state can't have its currents read)
test('carry.current: the words', () => assert.deepEqual(problems(((w) => ({ ...w, message: coded(w.message, w.code) }))(currentUnread('a singular matrix')), { unsized: true }), []));

test('numbers as code reads them, and places without their nodes', () => {
  assert.deepEqual([1e-6, 0.25, 2.9e6, -385941.2, 0].map((v) => fig(v)), ['1e-6', '0.25', '2.9e6', '-390000', '0']);
  assert.deepEqual([3.9e-10, 2e-5, 0].map((v) => figLength(v)), ['0.39 nm', '20 µm', '0 m']);
  assert.equal(spots("Na+ at x = 0 m (node 0, the left end of region 'cell') and x = 2.5 µm (node 7, regions[1])"), "Na+ at the left end of region 'cell' and x = 2.5 µm in regions[1]");
});

// The same of devices nobody chose: bench's families, each grid warning's advice followed until nothing is said of the grid.
test('random devices: what a grid warning says to write mends the grid, in three goes at most', () => {
  const CODES = ['grid.error', 'grid.debye', 'grid.drift'], of = (r) => r.warnings.filter((w) => CODES.includes(w.code) && !w.note), goes = [0, 0, 0, 0];
  let solved = 0;
  for (const [family, n] of [['echem', 30], ['cell', 30], ['semi', 30]]) for (let k = 0; k < n; k++) {
    const { def, plan } = families[family](rng(hash(family) + k)), run = (d) => compile(d).solve(plan.side ? { V: { [plan.side]: plan.V } } : {});
    let r = run(def), d = def, go = 0;
    if (!r.ok) continue;
    solved++;
    for (; of(r).length; go++) {
      assert.ok(go < 3, `${family} ${k}: ${of(r).map((w) => w.message)}`);
      d = of(r).reduce((x, w) => gridBy(x, w.fix), d); r = ok(run(d));
    }
    goes[go]++;
  }
  assert.ok(solved > 80 && goes[1] + goes[2] + goes[3] > 12, `judged ${goes} (by goes) of ${solved} solved`);
});

for (const [name, { make, stays, note = false, turns = 1 }] of Object.entries(CASES)) {
  const code = name.split(',')[0];
  test(`${name}: what it says, and what doing it does`, () => {
    const { r, heed } = make(), of = (x) => x.warnings.filter((w) => w.code === code);
    const w = of(r).find((x) => !note || x.note);
    assert.ok(w, `not said: ${JSON.stringify(r.warnings?.map((x) => [x.code, x.message]))} ${r.reason ?? ''}`);
    for (const x of r.warnings) assert.deepEqual(problems({ ...x, message: coded(x.message, x.code) }, { unsized: UNSIZED.has(x.code) }), [], `${x.code}: ${x.message}`);
    for (const x of r.warnings) { assert.deepEqual(unfielded(x), [], `${x.code}: ${x.fix} | ${Object.keys(x)}`); sameGrid(x, r); }
    assert.equal(w.note === true, note, w.message);
    if (!heed) { assert.ok(note, 'a warning says what to do'); return; }
    let next = r;
    for (let k = 0; k < turns && of(next).length; k++) next = heed(of(next)[0], next);
    assert.ok(next.ok, next.reason);
    assert.equal(of(next).length > 0, stays !== undefined, `${stays ?? 'it goes'}: ${JSON.stringify(of(next).map((x) => x.message))}`);
  });
}

test('a regrid keeps what the region\'s own grid had: dev.regrid replaces it whole', () => {
  const own = { hmin: 2e-9, hmax: 5e-8, ratio: 1.1 }, dev = cell({ reg: { grid: own } }), r = ok(dev.advance({ from: ok(dev.solve()), by: 1e-9, V: { right: 0.1 }, promise: false })), w = r.warnings.find((x) => x.code === 'grid.debye');
  assert.deepEqual(w.regrid, { regions: { cell: { ...own, hmin: w.regrid.regions.cell.hmin } } });
  assert.ok(w.regrid.regions.cell.hmin < own.hmin); sameGrid(w, r);
});

// Every code a page can show, a warning's or a refusal's, has a row in codes.md's table (what it asks the page's author for), and
// every warning's a case above: the codes as the source writes them, so a new one is missed here.
test('every code the source can say is raised above, and is in the table a reader\'s paste is looked up in', () => {
  const root = new URL('../', import.meta.url), table = readFileSync(new URL('docs/codes.md', root), 'utf8'), listed = new Set([...table.matchAll(/^\| (.*?) \|/gm)].flatMap(([, row]) => [...row.matchAll(/`([a-z]+\.[\w-]+)`/g)].map((m) => m[1])));
  const codes = new Set(), refusals = new Set();
  for (const f of readdirSync(new URL('src/', root)).filter((n) => n.endsWith('.js'))) for (const [, code] of readFileSync(new URL(`src/${f}`, root), 'utf8').matchAll(/code: (?:p\.lost \? )?'([a-z]+\.[\w-]+)'/g)) (f === 'refusals.js' ? refusals : codes).add(code);
  codes.add('advance.current-unestimated'); // (the other half of its line's choice)
  assert.ok(codes.size >= 40 && refusals.size >= 30, `${codes.size} warnings, ${refusals.size} refusals`);
  assert.deepEqual([...codes, ...refusals].filter((c) => !listed.has(c) && !c.startsWith('units.')), [], 'not in codes.md');
  assert.deepEqual([...listed].filter((c) => !codes.has(c) && !refusals.has(c)), [], 'in codes.md, and said nowhere');
  // (made without a device here, or elsewhere: the two above, live's own, describe's, and the gates' rates, kit-helpers')
  const raised = new Set([...Object.keys(CASES).map((n) => n.split(',')[0]), 'stability.left', 'carry.current', 'carry.not-found', 'live.left-out', 'live.afresh', 'transport.doping-mobility']);
  assert.deepEqual([...codes].filter((c) => !raised.has(c)), [], 'never raised here');
});

test('a current past the limit, plating: the words and the number point toward 0, not past it, and the current they name can be held', () => {
  const bulk = { 'Na+': 500, 'Cl-': 520, 'Cu2+': 10 }, dev = compile({ T: 298.15, library: [kit.aqueous(['Na+', 'Cl-', 'Cu2+'], { epsr: 0 }), kit.metal('Cu')], regions: [{ name: 'Cu', material: 'Cu', length: 1e-6 }, { name: 'layer', material: 'water', length: 5e-5, c0: bulk }],
    interfaces: { 'Cu|layer': { phi: 'uncharged', reactions: [{ ...kit.half('Cu2+ + 2 e- = Cu(s)', { 'Cu(s)': 0 }), k0: 1e-2, alpha: 0.5 }] } }, contacts: { left: kit.ohmic({ carriers: ['e-'], I: 0 }), right: kit.bath(bulk, { reference: kit.AgAgCl, V: 0 }) }, grid: { hmin: 2e-7, hmax: 2e-6 } });
  const rest = dev.solve(), w = [0.05, 0.052, 0.053, 0.0535, 0.0538].map((by) => dev.advance({ from: rest, I: { left: -200 }, by }).warnings?.find((x) => x.code === 'advance.runaway')).find(Boolean); assert.ok(w, 'it runs away');
  const hold = Number(/Hold I: \{ left: (-[\d.]+) \}, or one nearer 0/.exec(w.fix)[1]), r = dev.advance({ from: rest, I: { left: hold }, by: 1 }); assert.ok(hold > -200 && hold < 0); assert.ok(r.ok && !r.warnings.some((x) => x.code === 'advance.runaway'), `at ${hold}`);
});
