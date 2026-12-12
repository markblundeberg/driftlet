// Closed amounts that don't move (src/carry.js rule 2): a trap's two states, a fixed ion, a bound partner, a
// redox site, a port's surface film, each conserved box by box. Onto another grid or an edited device every
// new box takes the old amount that lies where it is. Truth by other routes: the definition's own density, a
// cold solve of the new device, each region's total by the box rule on the public profiles, and the same
// transient on the unedited device. (In 2.0.0 to 2.2.0 each box took its whole region's amount: a trap's
// density 50 to 4000 times too high, the current 2 to 60 times off, or every digit, with no warning.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY } from '../src/index.js';
import { ohmic, semiconductor, trap, trapC0, live, check } from '../src/kit.js';
import { compile as compileCore } from '../src/compile.js';
import { solve as solveCore } from '../src/steady.js';
import { solution } from '../src/readout.js';
import { regrid, edit, carry } from '../src/carry.js';
import { film } from './port-rest-fixtures.js';
import { nodeWorker } from './worker-fixtures.js';

const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.abs(b), `${what}: ${a} against ${b} (${(a / b - 1).toExponential(2)}, allowed ${tol})`);
const ok = (r) => { assert.ok(r.ok, r.reason); return r; };
const ND = units.perCm3(1e17), NA = units.perCm3(1e16), Nt = units.perCm3(1e15);
const traps = trap(semiconductor('Si'), { density: Nt, tauN: 1e-6, tauP: 1e-6 });
const plate = (V) => ohmic({ V, phi: { type: 'pinned', zeroCharge: 'neutral' } });
const times = (c, f) => Object.fromEntries(Object.entries(c).map(([k, v]) => [k, f * v]));
const GRID = { hmin: 2e-9, hmax: 4e-8 };
// docs/kit.md's trap example, the p side's traps `more` times as dense
const diode = ({ grid = GRID, more = 1, acceptors = NA } = {}) => ({
  T: 300, library: [traps.library],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: ND, c0: trapC0(traps, { donors: ND }) }, { name: 'p', material: 'Si', length: 1e-6, acceptors, c0: times(trapC0(traps, { acceptors: NA }), more) }],
  contacts: { left: plate(0), right: plate(0.3) }, bulkReactions: traps.bulkReactions, grid,
});
const sum = (r, names, k) => names.reduce((s, n) => s + r.c[n][k], 0);
// each region's amount of the named species together, mol/m², by the box rule on x
function totals(r, names) {
  const ends = [0];
  for (let k = 1; k < r.x.length; k++) if (r.x[k] === r.x[k - 1]) ends.push(k);
  return ends.map((a, q) => {
    const b = (ends[q + 1] ?? r.x.length) - 1;
    let s = 0;
    for (let k = a; k <= b; k++) s += (((k > a ? r.x[k] - r.x[k - 1] : 0) + (k < b ? r.x[k + 1] - r.x[k] : 0)) / 2) * sum(r, names, k);
    return s;
  });
}

const sp = (D, more = {}) => ({ D, cRef: 1, mu0: 0, ...more });
const salt = { hmin: 2e-8, hmax: 1e-7 };
// a mobile A, sealed or fed, binding to X that can't move: A + X = AX
const binding = (sealed, geometry) => ({
  T: 300, species: ['A', 'X', 'AX', 'S'].map((name) => ({ name, z: 0 })), materials: { m: { epsr: 0, species: { A: sp(1e-9), X: sp(0), AX: sp(0), S: sp(1e-9) } } },
  regions: [{ name: 'film', material: 'm', length: 1e-5, c0: { A: 2, X: { x: [0, 1e-5], values: [1, 4] }, AX: 0.5, S: 1 } }],
  contacts: { right: { species: { S: { type: 'equilibrium', mu: 0 }, ...(!sealed && { A: { type: 'equilibrium', mu: 900 } }) } } }, bulkReactions: [{ equation: 'A + X = AX', kf: { m: 1 } }], grid: { hmin: 1e-7, hmax: 1e-6 }, ...(geometry && { geometry }),
});
// electrons hopping between redox sites, the sites' charge balanced by a mobile anion
const ion = (D, mu0 = 0) => ({ D, cRef: 1000, mu0 }), end = (V, phi) => ({ terminal: 'e-', species: { 'e-': 'equilibrium' }, phi, V });
const redox = (epsr, phi = 'uncharged') => ({
  T: 298.15, species: [{ name: 'e-', z: -1 }, { name: 'Ox+', z: 1 }, { name: 'Red', z: 0 }, { name: 'X-', z: -1 }], materials: { f: { epsr, species: { 'e-': ion(1e-9), 'Ox+': ion(0), Red: ion(0, -3000), 'X-': ion(1e-9) } } },
  regions: [{ name: 'film', material: 'f', length: 1e-6, c0: { 'e-': 1, 'Ox+': 100, Red: 50, 'X-': 99 } }], contacts: { left: end(0, phi), right: end(0.02, phi) }, bulkReactions: [{ equation: 'Ox+ + e- = Red', kf: { f: 1 } }], grid: salt,
});
const dopant = {
  T: 300, library: [semiconductor('Si'), { species: [{ name: 'D+', z: 1 }], materials: { Si: { species: { 'D+': sp(0) } } } }],
  regions: [{ name: 'a', material: 'Si', length: 1e-6, c0: { 'D+': ND } }, { name: 'b', material: 'Si', length: 1e-6, c0: { 'D+': NA } }], contacts: { left: plate(0), right: plate(0.1) }, grid: GRID,
};
const KINDS = [
  // [what, definition, the sites, the species whose D is edited, how near a cold solve's sites: to round-off where
  // the density is uniform, to the old grid's sampling of it where it's graded,
  // 3·10⁵ mol/m⁴ over a quarter of a 1 µm cell against 2.5 mol/m³]
  ['a trap, three times denser on the p side', diode({ more: 3 }), ['X0', 'X-'], 'e-', 1e-12],
  ['a dopant that is a species', dopant, ['D+'], 'e-', 1e-12],
  ['redox sites at neutral nodes', redox(0), ['Ox+', 'Red'], 'X-', 1e-12],
  ['redox sites, ε 10', redox(10), ['Ox+', 'Red'], 'X-', 1e-12],
  ['a partner bound to a sealed, mobile one, graded', binding(true), ['X', 'AX'], 'S', 0.03],
  ['the same fed from a bath, in a ball', binding(false, { type: 'spherical', r0: 1e-5 }), ['X', 'AX'], 'S', 0.03],
];

test('an amount that doesn\'t move keeps its place through a regrid and an edit: every node\'s sites, and the current, those of a cold solve on the new device', () => {
  for (const [what, def, sites, mobile, tol] of KINDS) {
    const dev = compile(def), r = ok(dev.solve()), m = def.regions[0].material, path = `materials/${m}/species/${mobile}/D`;
    const finer = { hmin: def.grid.hmin / 2, hmax: def.grid.hmax / 2, ratio: 1.1 }, coarser = { hmin: 2 * def.grid.hmin, hmax: 2 * def.grid.hmax };
    for (const [way, next, allowed] of [['finer', dev.regrid(finer), tol], ['coarser', dev.regrid(coarser), tol], ['edited', dev.edit({ [path]: 1.1 * dev.definition.materials[m].species[mobile].D }), 1e-12]]) {
      const c = ok(next.carry(r)), s = ok(next.solve({ from: c })), cold = ok(next.solve());
      for (let k = 0; k < s.x.length; k++) {
        near(sum(c, sites, k), sum(cold, sites, k), allowed, `${what}, ${way}, carried, node ${k}`);
        near(sum(s, sites, k), sum(cold, sites, k), allowed, `${what}, ${way}, solved, node ${k}`);
      }
      const I = cold.terminals.right.current;
      if (I) near(s.terminals.right.current, I, 1e-9, `${what}, ${way}: the current`);
      // what the new boxes took sums to what the old ones held, region by region (the box rule is the planar one)
      if (!def.geometry) totals(c, sites).forEach((q, j) => near(q, totals(r, sites)[j], 1e-13, `${what}, ${way}: region ${j}'s total`));
    }
  }
});

test('a partner bound to a sealed mobile one: A + AX and X + AX both kept through a regrid', () => {
  const dev = compile(binding(true)), r = ok(dev.solve()), next = dev.regrid({ hmin: 5e-8, hmax: 5e-7 }), s = ok(next.solve({ from: next.carry(r) }));
  // (1.0 mol/m³ of A free: 2 + 0.5 and 2.5 + 0.5 of each in all, K = 1)
  near(totals(s, ['A', 'AX'])[0], 2.5e-5, 1e-12, 'A + AX'); near(totals(s, ['X', 'AX'])[0], 3e-5, 1e-12, 'X + AX');
});

test('redox sites keep their amounts, each state\'s, through an edit that moves φ to keep the film neutral, at an end held neutral by its contact too', () => {
  for (const phi of ['uncharged', 'bulk']) {
    const dev = compile(redox(0, phi)), r = ok(dev.solve()), next = dev.edit({ 'regions/film/fixedCharge': 20 * FARADAY }), c = ok(next.carry(r));
    assert.ok(Math.abs(c.phi[5] - r.phi[5]) > 1e-3 && Math.abs(c.phi[0] - r.phi[0]) > 1e-3, `φ moves: ${r.phi[0]} → ${c.phi[0]} V`);
    for (const name of ['Ox+', 'Red']) for (let k = 0; k < c.x.length; k++) near(c.c[name][k], r.c[name][k], 1e-12, `${phi}: ${name} at node ${k}`);
    near(totals(c, ['X-'])[0], totals(r, ['X-'])[0], 1e-12, `${phi}: X-`);
  }
});

test('through a length, the species listed in reverse, there and back, each region keeps its own traps to rounding', () => {
  const dev = compile(diode({ more: 3 })), r = ok(dev.solve()), was = totals(r, ['X0', 'X-']), sites = ['X0', 'X-'];
  near(was[1], 3 * Nt * 1e-6, 1e-12, 'the p side holds three times the density');
  const keeps = (q, what) => totals(ok(q), sites).forEach((v, j) => near(v, was[j], 1e-13, `${what}: region ${j}`));
  const long = dev.edit({ 'regions/p/length': 2e-6 }), short = dev.edit({ 'regions/n/length': 0.7e-6 });
  for (const [what, d] of [['p twice as long', long], ['n shorter', short], ['in reverse', dev.edit({ species: [...dev.definition.species].reverse() })]]) { keeps(d.carry(r), what); keeps(d.solve({ from: d.carry(r) }), `${what}, solved`); }
  // (twice as long, every box's traps half as dense)
  const c = long.carry(r), p = c.x.findIndex((x, k) => k && x === c.x[k - 1]);
  for (let k = 0; k < c.x.length; k++) near(sum(c, sites, k), k < p ? Nt : 1.5 * Nt, 1e-12, `node ${k}`);
  const fine = dev.regrid({ hmin: 1e-9, hmax: 2e-8, ratio: 1.1 }), back = ok(dev.solve({ from: dev.carry(fine.carry(r)) }));
  keeps(back, 'there and back');
  near(back.terminals.right.current, r.terminals.right.current, 1e-10, 'there and back: the current');
});

test('a transient carried to a finer grid goes on as it would have', () => {
  const dev = compile(diode()), r = ok(dev.solve()), mid = ok(dev.advance({ from: r, by: 1e-7, V: { right: 0.35 } }));
  const fine = dev.regrid({ hmin: 1e-9, hmax: 2e-8, ratio: 1.1 }), c = fine.carry(mid);
  // (0.2%, the two grids' own difference)
  near(ok(fine.advance({ from: c, by: 1e-7 })).terminals.right.current, ok(dev.advance({ from: mid, by: 1e-7 })).terminals.right.current, 3e-3, 'the current 0.1 µs on');
});

test('a doping slider on a trap device: live() here and in a Worker, five edits on, reads what a cold solve does', { timeout: 60000 }, async () => {
  const want = ok(compile(diode({ acceptors: NA * 1.05 })).solve()).terminals.right.current;
  for (const opts of [{}, { worker: nodeWorker }]) {
    const lv = live(diode(), opts);
    try {
      let a = await lv.ready;
      for (let k = 1; k <= 5; k++) a = await lv.edit({ 'regions/p/acceptors': NA * (1 + 0.01 * k) });
      assert.equal(a.info.start, 'carried');
      near(a.result.terminals.right.current, want, 1e-9, 'the current');
    } finally { lv.close(); }
  }
});

test('check() passes docs/kit.md\'s trap device, its boxes\' ledgers gathered by region: the grid item compares each region\'s trapping', () => {
  const r = ok(compile(diode({ grid: { hmin: 1e-9, hmax: 2e-8 } })).solve()), report = check(r), item = (n) => report.items.find((i) => i.name === n);
  assert.ok(report.ok && report.items.every((i) => i.ok === true), report.text);
  const d = item('grid').details.diffs.find((q) => q.what === 'X0 in p: e- + X0 = X-');
  // (each pair trapped on the p side: the region's share of the recombination, by the profiles)
  const rate = r.bulkReactions[0].rate, p = r.x.findIndex((x, k) => k && x === r.x[k - 1]);
  let trapped = 0;
  for (let k = p; k < r.x.length; k++) trapped += (((k > p ? r.x[k] - r.x[k - 1] : 0) + (k < r.x.length - 1 ? r.x[k + 1] - r.x[k] : 0)) / 2) * rate[k];
  near(d.a, -trapped, 1e-9, 'the p side\'s trapping');
  assert.ok(d.rel < 1e-2 && d.b !== 0, `${d.a} → ${d.b}`);
  // a line a species and region, not one a box
  assert.equal(item('balance').details.lines.length, 6, item('balance').details.lines.join('\n'));
  assert.match(report.text, /X0 in p \(74 boxes, summed\)/);
});

test('a port\'s surface film in a sealed region keeps its coverage, node by node, through a regrid and an edit', () => {
  const reaction = (k0) => [{ equation: 'Cl- = Clads + e-', k0, alpha: 0.5 }];
  const def = { ...film({ surface: { Clads: { mu0: 0, capacity: 1e-5, theta0: 0.5 } }, reactions: reaction(1e-3) }), contacts: { left: {}, right: {} } };
  const m = compileCore(def), s = solveCore(m, null, {});
  assert.ok(s.ok, s.reason);
  for (const next of [regrid(m, { hmin: 2e-8, hmax: 5e-8 }), edit(m, { 'ports/electrode/reactions': reaction(2e-3) })]) {
    const c = carry(next, s.state);
    assert.ok(c.ok, c.reason);
    const a = solveCore(next, c.state, {}), theta = (st) => solution(next, st).ports[0].theta.Clads;
    assert.ok(a.ok, a.reason);
    for (const th of [...theta(c.state), ...theta(a.state)]) near(th, 0.5, 1e-12, 'its coverage');
  }
});

test('an ion a driven contact feeds keeps its amount beside the box that contact holds', () => {
  // (the held box is the terminal's: counted in with the region's, the bulk gains it and the plate its charge)
  const ions = (D) => ({ 'M+': { D, cRef: 1000, mu0: 0 }, 'X-': { D: 1e-9, cRef: 1000, mu0: 0 } }), drive = { I: { left: 0.5 } };
  const dev = compile({ T: 300, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 78, species: ions(1e-9) } }, regions: [{ name: 'el', material: 'w', length: 1e-6, c0: { 'M+': 10, 'X-': 10 } }],
    contacts: { left: { terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: 'uncharged', V: 0 }, right: { capacitance: { C: 0.1, zeroCharge: 0 }, V: 0 } }, grid: { hmin: 5e-9, hmax: 1e-7 } });
  const r = ok(dev.advance({ by: 1e-4, ...drive })), next = dev.edit({ 'materials/w/species/M+/D': 1.1e-9 }), c = ok(next.carry(r));
  near(totals(c, ['M+'])[0], totals(r, ['M+'])[0], 1e-12, 'M+');
  near(c.terminals.right.charge, -0.5 * 1e-4, 1e-9, 'the plate\'s charge, I·t');
  assert.deepEqual(c.warnings.map((w) => w.code), ['carry.restart']);
  near(ok(next.advance({ from: c, by: 1e-4, ...drive })).terminals.right.charge, -0.5 * 2e-4, 1e-9, 'and after as long again');
});

test('a cell at open circuit against a blocking plate, regridded: the voltage that holds the same plate charge', () => {
  const def = { T: 300, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 78, species: { 'M+': { D: 1e-9, cRef: 1000, mu0: 0 }, 'X-': { D: 1e-9, cRef: 1000, mu0: 0 } } } }, regions: [{ name: 'el', material: 'w', length: 1e-7, c0: { 'M+': 10, 'X-': 10 } }],
    contacts: { left: { capacitance: { C: 0.1, zeroCharge: 0 }, V: 0 }, right: { terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: 'uncharged', V: 0 } }, grid: { hmin: 2e-10, hmax: 5e-9 } };
  const dev = compile(def), open = ok(dev.solve({ from: ok(dev.solve({ V: { right: -0.05 } })), I: { right: 0 } })), Q = open.terminals.left.charge;
  assert.ok(Math.abs(Q) > 1e-4, `a charged plate: ${Q} C/m²`);
  const next = dev.regrid({ hmin: 4e-10, hmax: 1e-8 }), s = ok(next.solve({ from: next.carry(open) }));
  near(s.terminals.left.charge, Q, 1e-9, 'the plate\'s charge');
  // (a second route: held at a voltage, from the definition's amounts, at the voltage the open circuit read)
  near(ok(next.solve({ V: { right: s.terminals.right.V } })).terminals.left.charge, Q, 1e-7, 'held there from cold');
  assert.ok(Math.abs(s.terminals.right.V - open.terminals.right.V) < 1e-3, `${open.terminals.right.V} → ${s.terminals.right.V} V`);
});
