// grid.debye and grid.drift are rules of thumb about a cell; the grid's own estimate (grid-error.js) knows the answer it is asked
// about, and overrules them where it has judged what they doubt (api.js withGridError). What makes that safe is checked here by a
// second route, the same device on cells three times shorter: a warning made quiet had no current, voltage or reaction off by over
// 1.5%, on devices nobody chose; and the charge on a plate, where the rule is right, stays loud.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY } from '../src/index.js';
import { ohmic, semiconductor, statusLine } from '../src/kit.js';
import { families, rng, hash } from '../bench/families.js';

const RULES = ['grid.debye', 'grid.drift'], loud = (r) => r.warnings.filter((w) => !w.note), ok = (r) => { assert.ok(r.ok, r.reason); return r; };
// a definition with every cell a third as long, or null where it gives no grid
function finer(def) {
  const d = structuredClone(def), grids = [d.grid, ...d.regions.map((r) => r.grid)].filter(Boolean);
  for (const g of grids) { for (const k of ['hmin', 'hmax', 'hLeft', 'hRight']) if (g[k]) g[k] /= 3; g.ratio = 1 + ((g.ratio ?? 1.2) - 1) / 3; if (g.minCells) g.minCells *= 3; }
  return grids.length ? d : null;
}
// what two solves of one device part by: each terminal's current and each reaction's total, over the largest flow of charge through a
// terminal; a voltage over the terminals' span
function apart(r, f) {
  const flows = (x) => Object.values(x.terminals).flatMap((t) => [Math.abs(t.current), ...Object.values(t.supply ?? {}).map((v) => Math.abs(v) * FARADAY)]), size = Math.max(...flows(f)), V = Object.values(f.terminals).map((t) => t.V).filter(Number.isFinite), span = Math.max(Math.max(...V) - Math.min(...V), 0.0257);
  if (!(size > 0)) return 0;
  let most = 0;
  for (const [name, t] of Object.entries(r.terminals)) { most = Math.max(most, Math.abs(t.current - f.terminals[name].current) / size); if (Number.isFinite(t.V)) most = Math.max(most, Math.abs(t.V - f.terminals[name].V) / span); }
  (r.bulkReactions ?? []).forEach((q, k) => { most = Math.max(most, (Math.abs(q.total - f.bulkReactions[k].total) * FARADAY) / Math.max(size, Math.abs(f.bulkReactions[k].total) * FARADAY)); });
  return most;
}

test('a rule made quiet was wrong to speak: random devices against cells a third as long', () => {
  const seen = { solved: 0, spoke: 0, quiet: 0, judged: 0 };
  for (const [family, n] of [['echem', 100], ['semi', 50]]) for (let k = 0; k < n; k++) {
    const { def, plan } = families[family](rng(hash(family) + k)), run = (d) => d.solve(plan.side ? { V: { [plan.side]: plan.V } } : {}), dev = compile(def), r = run(dev);
    if (!r.ok) continue;
    seen.solved++;
    const of = r.warnings.filter((w) => RULES.includes(w.code)), quiet = of.filter((w) => w.note && /drawn (?:thinner|in the wrong place, by less)/.test(w.message));
    if (of.length) seen.spoke++;
    if (!quiet.length) continue;
    seen.quiet++;
    const d = finer(dev.definition), f = d && run(compile(d));
    if (!f?.ok) continue;
    seen.judged++;
    assert.ok(apart(r, f) < 0.015, `${family} ${k}: ${quiet.map((w) => w.message)}, and it is ${(100 * apart(r, f)).toPrecision(2)}% off`);
  }
  assert.ok(seen.quiet >= 7 && seen.judged >= seen.quiet - 2, JSON.stringify(seen));
});

// A lit bar of CdS between two metals that hold its ends dark, a page's light sensor: cells of five and more Debye lengths beside each
// end, which the rule called 3 to 6% off. Its current is right to 0.5%.
test('a light sensor is left in peace, cold and as its slider moves', () => {
  const per = (n) => units.perCm3(n), L = 5e-4, bar = (grid) => compile({ T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: { CdS: { epsr: 8.9, species: { 'e-': { D: 7.76e-4, mu0: 0, cRef: 3.7 }, 'h+': { D: 2.59e-10, mu0: units.eV(2.42), cRef: 30 } } } },
    regions: [{ name: 'film', material: 'CdS', length: L, donors: per(1.74e12) }], contacts: { left: ohmic({ V: 1 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { CdS: { tauN: 1e-6, tauP: 1e-2 } } }], light: { lamp: { material: 'CdS', rate: per(1.14e14) / 1e-2 } }, grid });
  const dev = bar({ hmin: 20e-9, hmax: 10e-6 }), fine = bar({ hmin: 2e-9, hmax: 2e-6, ratio: 1.08 });
  let s = ok(dev.solve({ light: 1 })), spoke = 0;
  for (const light of [1, 10, 100, 1000]) {
    if (light > 1) s = ok(dev.solve({ from: s, light }));
    spoke += s.warnings.filter((w) => w.code === 'grid.debye').length;
    const I = ok(fine.solve({ light })).terminals.left.current;
    assert.ok(Math.abs(s.terminals.left.current / I - 1) < 0.01, `${light}: ${s.terminals.left.current} against ${I}`);
    assert.equal(statusLine(s), '', `${light}`);
  }
  assert.ok(spoke >= 3, `the rule spoke ${spoke} times`);
});

// Where the estimate sees least: a diode whose current is recombination inside its depletion layer, on few cells. It can call such a
// current right that is 3 to 7% off (reliability.md), so the rule speaks on wherever something reacts in the layer it doubts.
test('diodes that recombine inside their depletion layer: no warning is made quiet over a current 2% off', () => {
  const r = rng(hash('pnhunt')), P = units.perCm3, seen = { solved: 0, spoke: 0, quiet: 0, kept: 0 };
  const diode = (p, f) => compile({ T: 300, library: [semiconductor(p.mat)], regions: [{ name: 'a', material: p.mat, length: p.La, donors: P(p.Nd) }, ...(p.Li ? [{ name: 'i', material: p.mat, length: p.Li }] : []), { name: 'b', material: p.mat, length: p.Lb, acceptors: P(p.Na) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { [p.mat]: { tauN: p.tau, tauP: p.tau } } }], ...(p.lit && { light: { sun: { material: p.mat, flux: 3e-3, alpha: p.alpha } } }), grid: { hmin: p.hmin / f, hmax: p.hmax / f, ratio: 1 + 0.2 / f } }).solve({ V: { right: p.V } });
  for (let k = 0; k < 300; k++) {
    const p = { mat: r.pick(['Si', 'GaAs', 'Ge']), Nd: r.log(15, 18), Na: r.log(15, 18), La: r.log(-6.5, -5), Lb: r.log(-6.5, -5), Li: r.pick([0, 0, r.log(-6.5, -5.5)]), tau: r.log(-10, -6), lit: r.pick([true, false]), alpha: r.log(4.5, 6.5), hmin: r.log(-8.3, -7), V: r.pick([-3, -1, 0.2, 0.4, 0.6]) };
    p.hmax = p.hmin * r.pick([1, 3, 10]);
    const s = diode(p, 1);
    if (!s.ok) continue;
    seen.solved++;
    if (!s.warnings.some((w) => RULES.includes(w.code))) continue;
    seen.spoke++;
    if (loud(s).some((w) => w.code.startsWith('grid.'))) { seen.kept++; continue; }
    const f = diode(p, 5);
    if (!f.ok) continue;
    seen.quiet++;
    assert.ok(Math.abs(s.terminals.right.current / f.terminals.right.current - 1) < 0.02, `${k}: ${s.terminals.right.current} against ${f.terminals.right.current}, ${JSON.stringify(p)}`);
  }
  assert.ok(seen.solved > 280 && seen.quiet >= 5 && seen.kept > 80, JSON.stringify(seen));
});

// The rule's percent is a law of the cell's length alone. On cells a depletion layer is lost in, the estimate gives no size, and neither may the rule.
// (right: the SRH rate integrated through the layer, each carrier's level flat and the field Poisson's first integral, and Shockley's two diffusion currents)
test('a current many times off, which the estimate can\'t size, isn\'t said to be 2% off by the rule', () => {
  for (const [Nd, Na, Ln, Lp, tau, V, right] of [[1e18, 1e16, 1e-6, 100e-6, 1e-5, 0.1, 1.969e-5], [1e18, 1e17, 1e-6, 50e-6, 1e-6, 0.05, 1.244e-5], [1e19, 3e17, 2e-6, 500e-6, 1e-6, 0.2, 2.064e-4]]) {
    const dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: Ln, donors: units.perCm3(Nd) }, { name: 'p', material: 'Si', length: Lp, acceptors: units.perCm3(Na) }],
      contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }] });
    const r = ok(dev.solve({ V: { right: V } })), times = r.terminals.right.current / right, line = statusLine(r);
    assert.ok(times > 2.5 || times < 0.1, `${times} of the current`);
    assert.match(line, /may be well off|times too (?:large|small)/, `${times}: ${line}`);
    assert.doesNotMatch(line, /about [\d.]+%/);
  }
});

// A Schottky contact on cells of its own Debye length: the current is right to half a percent and its charge, a capacitance's, isn't.
test('a plate whose charge the grid misreads stays loud, though every current is right', () => {
  const { def, plan } = families.semi(rng(hash('semi') + 42)), dev = compile(def), at = plan.side ? { V: { [plan.side]: plan.V } } : {}, r = ok(dev.solve(at)), f = ok(compile(finer(dev.definition)).solve(at));
  assert.ok(apart(r, f) < 0.01);
  assert.ok(Math.abs(r.terminals.left.charge / f.terminals.left.charge - 1) > 0.05);
  assert.deepEqual(loud(r).filter((w) => RULES.includes(w.code)).map((w) => [w.code, w.kind]), [['grid.debye', 'plate']]);
});
