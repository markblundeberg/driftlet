// The grid's own error where a page hears it (src/grid-voice.js): a solve's warning grid.error, and check(r)'s
// gridErrors, signed, in the result's own shape. Truth by other routes: refined solves, a continuum integrated
// here, Gouy–Chapman with its salt conserved, and the photoconductor's gain on Astra's grid of h_max L/9600.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY, GAS_CONSTANT, EPS0 } from '../src/index.js';
import { aqueous, ohmic, semiconductor, perovskiteCell, check, live } from '../src/kit.js';
import { compile as compileCore } from '../src/compile.js';
import { solve as solveCore } from '../src/steady.js';
import { ownerOf } from '../src/api.js';
import { compileInWorker } from '../src/worker.js';
import { gridWarning, trustOf } from '../src/grid-voice.js';
import { nodeWorker } from './worker-fixtures.js';
import { families, rng, hash } from '../bench/families.js';

const ok = (r) => { assert.ok(r.ok, r.reason); return r; };
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.abs(b), `${what}: ${a} against ${b} (allowed ${tol})`);
const said = (r) => r.warnings.find((w) => w.code === 'grid.error');
const item = (report, name = 'grid') => report.items.find((i) => i.name === name);
const noGrid = ({ grid, ...def }) => ({ ...def, regions: def.regions.map(({ grid: own, ...r }) => r) });

// a lit and a dark bar of n-Si 1e15 cm⁻³, 300 µm, ohmic ends, 1 µs, lit uniformly to 1e-3 of its doping
const N = units.perCm3(1e15), tau = 1e-6;
const bar = (rate, grid) => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'bar', material: 'Si', length: 300e-6, donors: N }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (tau * N) } }], light: { lamp: { material: 'Si', rate } }, ...(grid && { grid }) });

test('the photoconductor, through the public door: its gain, a difference of two currents, is off by the difference of their two gridErrors, though neither current is off by 1e-4 of itself', () => {
  for (const [V, grid, truth] of [[100, undefined, 2.1516183512178224], [10, undefined, 2.0179337074911587], [10, { hmin: 10e-9, hmax: 3e-6 }, 2.0179337074911587], [1, undefined, 1.1531478674157896]]) {
    const [lit, dark] = [1e-3 * N / tau, 0].map((rate) => ok(bar(rate, grid).solve({ V: { right: V } }))), per = FARADAY * lit.light.lamp.total;
    const [a, b] = [lit, dark].map((r) => check(r, { refine: false }).gridErrors), gain = (lit.terminals.right.current - dark.terminals.right.current) / per;
    near((a.terminals.right.current - b.terminals.right.current) / per, gain - truth, 0.03, `${V} V: the gain's error`);
    assert.ok(Math.abs(a.terminals.right.current / lit.terminals.right.current) < 1e-4, 'the current alone is right');
    assert.equal(a.light.lamp.total, 0);
  }
});

test('a cold solve says a current 5% low: the perovskite cell on the default grid, its error\'s sign and size, and a regrid that mends it', () => {
  const dev = compile(noGrid(perovskiteCell())), r = ok(dev.solve()), w = said(r), I = r.terminals.right.current;
  assert.ok(w, JSON.stringify(r.warnings));
  const fine = ok(compile({ ...noGrid(perovskiteCell()), regions: perovskiteCell().regions.map(({ grid, ...q }) => ({ ...q, grid: { hmin: q.length / 8000, hmax: q.length / 160, ratio: Math.pow(1.2, 1 / 8), minCells: 64 } })) }).solve()).terminals.right.current;
  assert.ok(I < 0.96 * fine, `${I} against ${fine}`);
  // the left contact's current is the right's turned over: its magnitude low
  const current = { 'left current': -1, 'right current': 1 }[w.reading];
  assert.ok(current, w.reading);
  assert.ok(w.error * current < 0 && w.error * current > 1.1 * (I - fine) && w.error * current < 0.9 * (I - fine), `${w.error} of ${I - fine}`);
assert.match(w.detail, /^this grid is too coarse for the answer: it makes the (left|right) contact's current about 4\.\d% too small .* A layer of charge lies inside the cell at x = 500 nm \(node 110, the left end of region 'spiro-OMeTAD'\): give it cells of its own, dev\.regrid\(warning\.regrid\), or in region 'spiro-OMeTAD' grid: \{ hmin: .*, hmax: 1e-8, ratio: 1\.2 \}$/);
  const mended = ok(dev.regrid(w.regrid).solve());
  near(mended.terminals.right.current, fine, 0.01, 'regridded as it says');
  assert.equal(said(mended), undefined);
  // and as a slider moves, what a page opened there would say
  const [warm, cold] = [r, undefined].map((from) => said(ok(dev.solve({ ...(from && { from }), V: { right: 1.15 } }))));
  assert.deepEqual([warm.reading, warm.trust, warm.message, warm.regrid], [cold.reading, cold.trust, cold.message, cold.regrid]);
  near(warm.error, cold.error, 1e-6, 'its size');
});

// (the estimate waits for a reader: a hundred points read for their currents make none)
test('r.warnings is the state\'s own whenever it is read: at once, or after the device has solved, stepped and answered for others', () => {
  const dev = compile(noGrid(perovskiteCell())), at = (V) => ok(dev.solve({ V: { right: V } })), now = at(1.15).warnings, late = at(1.15), other = ok(dev.solve({ from: late, V: { right: 0.2 } }));
  ok(dev.advance({ from: other, by: 1e-9 })); dev.impedance({ from: late, f: [1e3], terminal: 'right' });
  assert.deepEqual(late.warnings.map(({ message, code }) => [code, message]), now.map(({ message, code }) => [code, message]));
  assert.ok(said(late));
  near(said(late).error, now.find((w) => w.code === 'grid.error').error, 1e-6, 'its size');
  // a list like any other: one list, that keeps what is put in it, and goes with the result
  late.warnings.push({ code: 'mine' });
  assert.equal(late.warnings.at(-1).code, 'mine');
  assert.ok(Object.keys(late).includes('warnings') && { ...late }.warnings === late.warnings);
});

// (a junction's salt, right where the page opens; ten times as fast an ion, at its slider's end, and a supply reads 56% too large)
test('a grid that was right where the page opened is heard of at the slider\'s end: an edit carried and solved, and live\'s, as from cold', async () => {
  const base = compile(families.junction(rng(hash('junction') + 532018)).def), D = base.definition.materials.water.species['NO3-'].D;
  let dev = base, r = ok(base.solve());
  assert.equal(said(r), undefined);
  for (const f of [2, 5, 10]) { dev = dev.edit({ 'materials/water/species/NO3-/D': f * D }); r = ok(dev.solve({ from: dev.carry(r) })); }
  assert.match(said(r)?.message ?? 'nothing', /^The left contact's supply of SO42- reads about 5\d% too large/);
  assert.equal(said(r).message, said(ok(dev.solve())).message);
  const page = live(base.definition);
  try {
    assert.equal(said((await page.edit({ 'materials/water/species/NO3-/D': D })).result), undefined);
    const { result, info } = await page.edit({ 'materials/water/species/NO3-/D': 10 * D });
    assert.deepEqual([info.start, said(result)?.message], ['carried', said(r).message]);
  } finally { page.close(); }
});

test('a grid that is right says nothing, one a drift\'s warning has spoken for says nothing twice, and one with a layer in a cell says what that does to its readings', () => {
  const diode = (grid) => ({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], ...(grid && { grid }) });
  for (const grid of [{ hmin: 1e-9, hmax: 20e-9 }, undefined]) for (const V of [-0.5, 0, 0.4, 0.7]) assert.deepEqual(ok(compile(diode(grid)).solve({ V: { right: V } })).warnings, [], `${V} V`);
  assert.deepEqual(ok(compile(perovskiteCell()).solve()).warnings, []);
  // the lit bar at 100 V on 15 µm cells: grid.drift, once
  assert.deepEqual(ok(bar(1e-3 * N / tau).solve({ V: { right: 100 } })).warnings.map((w) => [w.code, w.note]), [['grid.drift', undefined]]);
  // a cell whose reaction the grid puts 3% off beside a layer it doesn't resolve: grid.debye names the layer, grid.error the reading
  const { def, plan } = families.echem(rng(hash('echem') + 19)), cell = compile(def), V = ok(cell.solve({ I: { [plan.side]: 0 } })).terminals[plan.side].V, r = ok(cell.solve({ V: { [plan.side]: V + plan.V } }));
  assert.deepEqual(r.warnings.map((w) => w.code), ['grid.debye', 'grid.error']);
  assert.match(said(r).detail, /makes the left contact's supply of e- about 3(\.\d)?% too (large|small)/);
  assert.ok(item(check(r, { order: false })).details.errors.some((q) => q.kind === 'reaction' && Math.abs(q.relative) > 0.02));
});

test('a reading is judged on its own ledger: a trickle 1% off itself beside the light that made it is not a misread', () => {
  const r = ok(bar(1e-3 * N / tau).solve({ V: { right: 3 } })), { errors } = item(check(r, { order: false })).details, of = (key) => errors.find((q) => q.key === key);
  // the holes' ledger: lit in, out at a contact, recombined
  for (const key of ['left supply h+', 'right supply h+', 'bulk 0']) near(of(key).scale, r.light.lamp.total, 1e-9, key);
  assert.ok(Math.abs(of('bulk 0').error / of('bulk 0').value) > 0.01 && Math.abs(of('bulk 0').relative) < 0.005);
  // the current on the electrons', a voltage on the terminals' span
  near(of('right current').scale, Math.abs(r.terminals.right.current), 1e-3, 'the current'); near(of('right V').scale, 3, 1e-12, 'a voltage');
});

test('a solve that says it returns the same bits as one that doesn\'t', () => {
  const dev = compile(noGrid(perovskiteCell())), r = ok(dev.solve()), { model } = ownerOf(r), bare = solveCore(model, null, {});
  assert.ok(said(r) && bare.ok && !bare.warnings.some((w) => w.code === 'grid.error'));
  assert.deepEqual(r.state.u, bare.state.u); assert.deepEqual(r.state.uLo, bare.state.uLo); assert.deepEqual(r.state.targets, bare.state.targets);
  assert.deepEqual(r.diagnostics, bare.diagnostics);
});

// A blocking salt cell between plates at its point of zero charge, its first cell m Debye lengths: Gouy–Chapman for two
// layers that share a closed salt (Astra's salt.mjs)
const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / FARADAY, EPS = 78.4 * 8.8541878128e-12, C0 = 100, SPAN = 1e-6, DEBYE = Math.sqrt((EPS * RT) / (2 * FARADAY * FARADAY * C0));
const salt = (V, m, more) => compile({ T, species: [{ name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { water: { epsr: 78.4, species: Object.fromEntries(['Na+', 'Cl-'].map((n) => [n, { D: 1e-9, mu0: 0, cRef: 1e3 }])) } },
  regions: [{ name: 'bath', material: 'water', length: SPAN, c0: { 'Na+': C0, 'Cl-': C0 }, ...more }], contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } }, right: { V, phi: { type: 'pinned', zeroCharge: 0 } } }, grid: { hmin: m * DEBYE, hmax: Math.max(SPAN / 20, m * DEBYE), ratio: 1.1 } });
function layerCharge(V) {
  let lo = 0, hi = V / 2, q = 0;
  for (let k = 0; k < 80; k++) {
    const v = (lo + hi) / 2, a = ((2 * DEBYE) / SPAN) * (Math.cosh(v / (2 * VT)) - 1), y = Math.hypot(1, a) - a;
    q = Math.sqrt(8 * EPS * RT * C0) * y * Math.sinh(v / (2 * VT));
    if (v < V / 2) lo = v; else hi = v;
  }
  return q;
}
test('a layer in a wide first cell, solved again inside it: the number to 4%, to thirty Debye lengths, at a millivolt and at 0.2 V', () => {
  for (const [V, m] of [[0.001, 0.3], [0.001, 0.9], [0.001, 2], [0.001, 30], [0.02, 2], [0.2, 2], [0.2, 5], [0.2, 30]]) {
    const r = ok(salt(V, m).solve()), e = check(r, { refine: false }).gridErrors, off = r.terminals.right.charge - layerCharge(V);
    assert.equal(e.trust, 'about', `${V} V, ${m} λ_D`);
    near(e.terminals.right.charge, off, 0.04, `${V} V, ${m} λ_D, the grid ${(100 * off / layerCharge(V)).toFixed(1)}% off`);
  }
});
test('a layer in a first cell that can\'t be solved again, over a table of fixed charge: the number to a tenth where the cell is under a Debye length, a floor past it, though the bow is small; words alone past that', () => {
  const table = { fixedCharge: { x: [0, SPAN], values: [1e-9, 1e-9] } };
  // (at 1 mV the bow h²ρ/ε is 0.02 to 2, and the error goes as h/λ_D whatever the drive)
  for (const [V, m, trust] of [[0.001, 0.3, 'about'], [0.001, 0.9, 'about'], [0.001, 2, 'at least'], [0.02, 2, 'at least'], [0.2, 0.1, 'about']]) {
    const r = ok(salt(V, m, table).solve()), e = check(r, { refine: false }).gridErrors, off = r.terminals.right.charge - layerCharge(V), ratio = e.terminals.right.charge / off;
    assert.equal(e.trust, trust, `${V} V, ${m} λ_D`);
    assert.ok(trust === 'about' ? ratio > 0.88 && ratio < 1.02 : ratio > 0.5 && ratio < 1, `${V} V, ${m} λ_D: ${ratio} of the error`);
  }
  const past = ok(salt(0.2, 5, table).solve()), report = check(past, { order: false });
  assert.equal(report.gridErrors, null);
  assert.match(item(report).summary, /This grid's own error can't be estimated: the cells at x = .* are too long for the layer of charge there/);
  assert.doesNotMatch(item(report).summary, /% too/);
});

// A film of fixed sites whose density peaks between two nodes: A + X = AX, B + X = AX, A + B = 2 held at its right end.
// A − 1 = u obeys u″ = s(x)·u/2D, s the sites, u′(0) = 0, u(L) = ½ (an outside review's peak.mjs).
const LENGTH = 1e-5, sites = (height) => ({ x: [0, LENGTH / 2, 0.525 * LENGTH, 0.55 * LENGTH, LENGTH], values: [1, 1, 1 + height, 1, 1] });
function film(height, cells) {
  const sp = (D) => ({ D, cRef: 1, mu0: 0 }), hold = (c) => ({ type: 'equilibrium', mu: GAS_CONSTANT * 300 * Math.log(c) });
  return compile({ T: 300, species: ['A', 'B', 'X', 'AX'].map((name) => ({ name, z: 0 })), materials: { m: { epsr: 0, species: { A: sp(1e-9), B: sp(1e-9), X: sp(0), AX: sp(0) } } },
    regions: [{ name: 'film', material: 'm', length: LENGTH, c0: { A: 1.5, B: 0.5, X: sites(height), AX: 1 } }], contacts: { right: { species: { A: hold(1.5), B: hold(0.5) } } },
    bulkReactions: [{ equation: 'A + X = AX', kf: { m: 1 } }, { equation: 'B + X = AX', kf: { m: 1 } }], grid: { minCells: cells } });
}
function supplied(height) {
  const M = 20000, dx = LENGTH / M;
  let u = 1, du = 0;
  for (let k = 0; k < M; k++) {
    const x = (k + 0.5) * dx, q = Math.sqrt((2 + height * Math.max(0, 1 - Math.abs(x - 0.525 * LENGTH) / (0.025 * LENGTH))) / 2e-9), ch = Math.cosh(q * dx), sh = Math.sinh(q * dx);
    [u, du] = [ch * u + (sh * du) / q, q * sh * u + ch * du];
  }
  return (0.5e-9 * du) / u;
}
test('a peak of sites between the nodes, which a carry to any finer grid can\'t show: a cold solve knows the c0 it sampled, warns, and check() fails what it passed', () => {
  for (const [height, tol] of [[2, 0.1], [20, 0.1], [200, 0.2]]) {
    const dev = film(height, 20), r = ok(dev.solve()), report = check(r), off = r.terminals.right.supply.A - supplied(height);
    near(report.gridErrors.terminals.right.supply.A, off, tol, `height ${height}`);
    assert.ok(said(r) && said(r).error * Math.sign(said(r).value) < 0, JSON.stringify(r.warnings));
    // (and a solve from it, which keeps those sites, says it too)
    near(said(ok(dev.solve({ from: r })))?.error, said(r).error, 1e-6, 'from a state');
    assert.equal(item(report).ok, false);
    assert.ok(item(report).details.diffs.every((d) => d.rel < 1e-3), 'the finer grid, carried to, sees nothing');
    assert.match(item(report).summary, /Believe the estimate: the finer solve was given this grid's own sample of the definition's c0/);
  }
  // half a percent of it: nothing said
  assert.deepEqual(ok(film(0.5, 20).solve()).warnings, []);
  // and sites a history brought, carried from a finer grid, aren't the definition's sample: nothing is missed of them
  const fine = film(200, 160), coarse = fine.regrid({ minCells: 20 }), r = ok(coarse.solve({ from: coarse.carry(ok(fine.solve())) }));
  assert.deepEqual(r.warnings, []);
  assert.ok(Math.abs(check(r, { refine: false }).gridErrors.terminals.right.supply.A) < 0.02 * supplied(200));
});

test('the same errors by two routes: gridErrors beside the finer solve\'s change, and a warning\'s; signed, in the result\'s shape', () => {
  const dev = compile(noGrid(perovskiteCell())), r = ok(dev.solve()), report = check(r, { order: false }), e = report.gridErrors, w = said(r);
  assert.equal(e.trust, 'about');
  near(e.terminals[w.reading.split(' ')[0]].current, w.error, 1e-6, 'the warning\'s');
  near(e.terminals.left.current, -e.terminals.right.current, 1e-9, 'one current');
  // what a terminal supplies and what it passes: F times its carrier's
  near(e.terminals.right.current, FARADAY * e.terminals.right.supply['h+'], 1e-9, 'the right contact\'s holes');
  assert.deepEqual(Object.keys(e.interfaces), ['TiO₂|MAPbI₃', 'MAPbI₃|spiro-OMeTAD']);
  assert.equal(e.interfaces['MAPbI₃|spiro-OMeTAD'].rates.length, 1);
  assert.equal(item(report).ok, false);
  assert.match(item(report).summary, /, over 0\.01: refine the grid .*\. By this grid's own estimate the worst is .*, and the finer solve agrees$/);
  // halving the cells takes three quarters of a second-order error: and the estimate is the error
  const d = item(report).details.diffs.find((q) => q.what === 'right current'), ratio = (d.a - d.b) / e.terminals.right.current;
  assert.ok(ratio > 0.65 && ratio < 0.85, `${ratio}`);
});

test('no estimate, no number: a device with a term it has none for, and a transient', () => {
  const pass = (V) => ({ V, terminal: 'e-', phi: 'uncharged', species: { 'e-': 'equilibrium' } });
  const mixed = compile({ T: 300, species: [{ name: 'e-', z: -1, cRef: 46 }], materials: { film: { epsr: 0, species: { 'e-': { D: 2.6e-5, mu0: 0 } } } }, regions: [{ name: 'ch', material: 'film', length: 1e-6, donors: 0.01, mixing: 1e-6 }], contacts: { left: pass(0), right: pass(0.1) } });
  const report = check(ok(mixed.solve()));
  assert.equal(report.gridErrors, null);
  assert.match(item(report).summary, /This grid's own error isn't estimated \(eddy mixing in 'ch'\)/);
  const t = ok(bar(0).advance({ by: 1e-9 }));
  assert.equal(check(t).gridErrors, null);
});

test('past three Debye lengths, or one RT of correction, a warning has words and no number; the sizes\' cuts', () => {
  const size = (end, debye, largest = 0.1) => trustOf({ bow: { end, debye, inside: 50 }, largest });
  assert.deepEqual([size(0.9, 0.9), size(1.1, 0), size(0, 1.1), size(2.9, 2.9), size(3.1, 0), size(0, 3.1), size(0, 0, 1.2), size(NaN, 0)], ['about', 'at least', 'at least', 'at least', 'none', 'none', 'none', 'none']);
  // (beside a cell solved again, how far the charge bends φ alone)
  assert.deepEqual([2.9, 3.1, NaN].map((past) => trustOf({ bow: { end: 0, debye: 0, inside: 50, past }, largest: 0.1 })), ['about', 'none', 'none']);
  // (grid.debye speaks first wherever these devices reach that: an estimate made to)
  const dev = compile(noGrid(perovskiteCell())), r = ok(dev.solve()), { model } = ownerOf(r);
  const layered = (error) => gridWarning(model, r.state, { ok: true, readings: new Map([['right current', { kind: 'current', error, unit: 'A/m²' }]]), largest: 0.2, bow: { end: 8, inside: 0, node: 110, debye: 2 } }, dev.definition), w = layered(-400);
  assert.equal(w.trust, 'none');
  assert.equal(w.error, undefined);
  // (a finer grid to try all the same: that end's cells, a quarter as long)
  assert.ok(dev.regrid(w.regrid).x.length > dev.x.length);
  assert.match(w.detail, /the cells at x = .*region 'spiro-OMeTAD'\) are too long for the layer of charge there, so the right contact's current may be well off/);
  assert.doesNotMatch(w.detail, /%/);
  // (its size is a guess, so a small one isn't raised)
  assert.equal(layered(-150), null);
  // and where a species runs out within a cell, with no charge about: A = B, its reaction layer √(D/k) 0.3 µm in 20 µm cells
  const film2 = (cell) => compile({ T: 300, species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }], materials: { w: { epsr: 0, species: { A: { D: 1e-9, cRef: 1, mu0: 0 }, B: { D: 1e-9, cRef: 1, mu0: -2e4 } } } }, regions: [{ name: 'w', material: 'w', length: 1e-4, c0: { A: 1e-6, B: 1e-6 } }],
    contacts: { right: { species: { A: { type: 'equilibrium', mu: 0 }, B: { type: 'equilibrium', mu: -2e4 - GAS_CONSTANT * 300 * Math.log(1e6) } } } }, bulkReactions: [{ equation: 'A = B', kf: { w: 1e4 } }], grid: { hmin: cell, hmax: 2e-5 } }).solve();
  const q = ok(film2(2e-5)), v = said(q), right = ok(film2(1e-8)).terminals.right.supply.A;
  assert.ok(q.terminals.right.supply.A > 5 * right, 'well off');
  assert.equal(v.trust, 'none');
  assert.match(v.detail, /the cells at x = .*region 'w'.* are too long for a concentration that falls away within one of them, so .* may be well off/);
  assert.match(item(check(q, { order: false })).summary, /can't be estimated: the cells at x = .* are too long for a concentration that falls away within one of them/);
});

test('a Worker\'s result: the warning posted with its regrid, the errors checked here', { timeout: 60000 }, async () => {
  const dev = await compileInWorker(noGrid(perovskiteCell()), { worker: nodeWorker });
  try {
    const r = ok(await dev.solve()), w = said(r), here = ok(compile(noGrid(perovskiteCell())).solve());
    assert.deepEqual(w, said(here));
    near(check(r, { refine: false }).gridErrors.terminals.right.current, check(here, { refine: false }).gridErrors.terminals.right.current, 1e-9, 'its current\'s error');
    assert.equal(said(ok(await (await dev.regrid(w.regrid)).solve())), undefined);
  } finally { dev.close(); }
});

test('a plate\'s charge many times off fails check() where the finer solve agrees, said in times and not by its sign', () => {
  // 0.1 M KCl between two pinned plates 1 mm apart, 50 mV, the default grid: the charge is h/2λ too large, against Gouy and Chapman's
  const T = 298.15, RT = GAS_CONSTANT * T, c = 100, lib = aqueous(['K+', 'Cl-']), eps = lib.materials.water.epsr * EPS0, plate = { V: 0, phi: { type: 'pinned', zeroCharge: 0 } };
  const dev = compile({ T, library: [lib], regions: [{ name: 'cell', material: 'water', length: 1e-3, c0: { 'K+': c, 'Cl-': c } }], contacts: { left: plate, right: plate } });
  const r = ok(dev.solve({ V: { right: 0.05 } })), want = Math.sqrt(8 * eps * RT * c) * Math.sinh((FARADAY * 0.05) / (4 * RT)), times = r.terminals.right.charge / want;
  assert.ok(times > 500, `${times}`);
  const report = check(r, { order: false }), grid = item(report);
  assert.equal(report.ok, false);
  assert.equal(grid.ok, false);
  assert.ok(grid.details.diffs.some((d) => /the left contact's charge/.test(d.what)), 'the plates\' charges are compared');
  assert.match(grid.summary, /contact's charge, about 560 times too large, and the finer solve agrees/);
  // (a negative charge too large isn't "too low")
  const warned = said(ok(dev.solve({ V: { right: -0.05 } })));
  assert.match(warned.message, /contact's charge reads about 560 times too large/);
  // the grid the warning asks for: right, and passed
  const mended = ok(dev.regrid(warned.regrid).solve({ V: { right: 0.05 } }));
  near(mended.terminals.right.charge, want, 1e-2, 'mended');
  assert.equal(check(mended, { order: false }).ok, true);
});

test('a reading off by over twice tol fails check() where the estimate and the finer solve agree on it, though the change alone is under tol', () => {
  // a gate on p-Si in strong inversion, 5 nm cells at the wall: its charge 2.1% high against 0.05 nm ones, 0.95% on a grid twice as fine
  const mos = (grid) => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e17) }],
    contacts: { left: { V: 0, capacitance: { C: 3.45e-3, zeroCharge: 0.3 } }, right: ohmic({ V: 0 }) }, grid }).solve({ V: { left: 1.5 } });
  const r = ok(mos({ hmin: 5e-9, hmax: 50e-9 })), fine = ok(mos({ hmin: 5e-11, hmax: 5e-9, ratio: 1.1 })), off = r.terminals.left.charge / fine.terminals.left.charge - 1;
  assert.ok(off > 0.02 && off < 0.023, `${off}`);
  const grid = item(check(r, { order: false }));
  assert.ok(grid.details.diffs.every((d) => d.rel < 0.01), 'the change passes tol');
  assert.equal(grid.ok, false, grid.summary);
  assert.match(grid.summary, /about 2\.1% too large, and the finer solve agrees: that is over 0\.02, so refine the grid/);
});

test('a base port holding holes throughout a junction: the current, its signed error and the grid the page recommends', () => {
  const dev = compile({
    T: 300, library: [semiconductor('Si')],
    regions: [
      { name: 'emitter', material: 'Si', length: 0.5e-6, donors: units.perCm3(1e18) },
      { name: 'base', material: 'Si', length: 0.3e-6, acceptors: units.perCm3(1e17) },
      { name: 'collector', material: 'Si', length: 1e-6, donors: units.perCm3(1e16) },
    ],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 2 }) },
    ports: { base: { region: 'base', terminal: 'h+', species: { 'h+': 'equilibrium' }, V: 0.5 } },
    bulkReactions: [{ equation: 'h+ + e- = 0', srh: { Si: { tauN: 1e-8, tauP: 1e-8 } } }],
    grid: { hmin: 10e-9, hmax: 100e-9 },
  });
  const r = ok(dev.solve()), w = said(r), e = check(r, { refine: false }).gridErrors.terminals;
  const reference = dev.regrid({ hmin: 2e-9, hmax: 2e-9 }), fine = ok(reference.solve());
  const base = (s) => s.terminals.base.current, gain = (s) => s.terminals.right.current / base(s);
  assert.ok(base(r) > 1.07 * base(fine) && gain(r) < 0.96 * gain(fine));
  near(e.base.current, base(r) - base(fine), 0.02, 'the base current excess');
  assert.equal(w.reading, 'base current');
  assert.match(w.message, /current at port 'base' reads at least 7% too large/);
  const mended = ok(dev.regrid(w.regrid).solve());
  near(base(mended), base(fine), 0.01, 'the base current on the suggested grid');
  near(gain(mended), gain(fine), 0.01, 'the gain on it');

  // The layer in the emitter still needs cells where the collector takes the warning.
  const bias = { V: { base: 0.4 } }, low = said(ok(dev.solve(bias)));
  near(base(ok(dev.regrid(low.regrid).solve(bias))), base(ok(reference.solve(bias))), 0.01, 'the base at 0.4 V');
});

test('a slider past the estimate\'s range: the voltage across a thinning salt is never over 2% off unsaid, up to 1 kA/m\u00b2', () => {
  // (at a bar of 5% it was said at 430 A/m\u00b2, 29 mV off, and not from 450 to past 600, 72 mV off)
  const c = { 'Na+': 0.4875, 'Zn2+': 0.158, 'Cl-': 0.8035 }, thin = Object.fromEntries(Object.entries(c).map(([n, v]) => [n, v / 10]));
  const cell = (f) => compile({ T: 300, library: [aqueous(Object.keys(c), { epsr: 0, T: 300, D: { 'Cl-': 9.3e-10 } })], regions: [{ name: 'cell', material: 'water', length: 8.32e-6, c0: c }],
    contacts: { left: { bath: { c, reference: 'Cl-' }, V: 0 }, right: { bath: { c: thin, reference: 'Cl-' }, V: 0 } }, grid: { hmin: 6.85e-9 / f, hmax: 1.128e-7 / f, ratio: 1 + 0.1333 / f } });
  const page = cell(1), fine = cell(8);
  let off = 0;
  for (const I of [300, 400, 450, 500, 600, 800, 1000]) {
    const drive = { I: { right: I } }, r = ok(page.solve(drive)), want = ok(fine.solve(drive)).terminals.right.V, far = Math.abs(r.terminals.right.V / want - 1);
    if (far > 0.02) { off++; assert.ok(said(r), `${I} A/m\u00b2: ${r.terminals.right.V} V against ${want}, and nothing said`); }
  }
  assert.ok(off >= 3, `${off} off by over 2%`);
});
