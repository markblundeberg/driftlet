// A region made longer or shorter holds more, or less, of the same material (src/carry.js rule 2d): what a page's
// thickness slider shows is what a cold start of the edited device would, and a slider dragged there and back leaves nothing behind. And what a
// reservoir feeds is carried beside the reservoir's own level (rule 2).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { families, rng, hash } from '../bench/families.js';
import { perovskiteCell, ohmic, bath, half, metal, aqueous, AgAgCl, semiconductor, live } from '../src/kit.js';

const ok = (r, what = '') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} against ${b} (allowed ${tol})`);
const same = (a, b, tol, what) => near(a, b, tol * Math.abs(b), what);
const ion = (D, mu0 = 0) => ({ D, mu0, cRef: 1000 }), fast = { promise: false };
const totals = (r) => Object.fromEntries(r.amounts.map((a) => [a.label, a.amount]));
const plate = (V) => ({ V, capacitance: { C: 0.1, zeroCharge: 0 } });
const node = (r, n) => r.c[n].find(Number.isFinite);

test('the kit\'s perovskite cell, its absorber thinner and thicker: J_sc, V_oc and the most power it gives are the new cell\'s own', () => {
  const def = perovskiteCell({ V: 0 }), dev = compile(def), s = ok(dev.solve()), L = def.regions.find((r) => r.name === 'MAPbI₃').length;
  for (const f of [0.95, 1.05, 1.25]) {
    const next = dev.edit({ 'regions/MAPbI₃/length': f * L }), c = ok(next.carry(s)), [a, b] = [c, undefined].map((from) => ok(next.solve(from ? { from } : {}))), [oa, ob] = [a, b].map((from) => ok(next.solve({ from, I: { right: 0 } })));
    assert.deepEqual(c.warnings.filter((w) => w.amounts || w.regions), [], `×${f}: nothing to say`);
    same(a.terminals.right.current, b.terminals.right.current, 1e-6, `×${f}: J_sc`); near(oa.terminals.right.V, ob.terminals.right.V, 1e-7, `×${f}: V_oc`);
    const power = (from) => Math.max(...[0.85, 0.95, 1].map((V) => { const r = ok(next.solve({ from, V: { right: V } })); return -V * r.terminals.right.current; }));
    same(power(a), power(b), 1e-6, `×${f}: P`);
  }
});

test('the same cell in mid-run, its film uniform or graded along with its background: a slider\'s step is a ripple in the next frames, not a spike', () => {
  for (const graded of [0, 0.2]) {
    const def = perovskiteCell({ V: 0 }), film = def.regions.find((r) => r.name === 'MAPbI₃'), x0 = def.regions.slice(0, def.regions.indexOf(film)).reduce((v, r) => v + r.length, 0), N = film.c0['V+'], L = film.length;
    if (graded) { const x = [0, 0.42, 0.57, 1.5].map((f) => x0 + f * L), g = [1 - graded, 1 - graded, 1 + graded, 1 + graded]; film.c0 = { 'V+': { x, values: g.map((v) => v * N) } }; film.fixedCharge = { x, values: g.map((v) => v * film.fixedCharge) }; }
    const dev = compile(def), s = ok(dev.advance({ from: ok(dev.solve()), by: 1e-3, V: { right: 0.5 }, ...fast })), next = dev.edit({ 'regions/MAPbI₃/length': 1.02 * L }), c = ok(next.carry(s)), cold = ok(next.solve());
    same(totals(c)["V+ in region 'MAPbI₃'"], totals(cold)["V+ in region 'MAPbI₃'"], 1e-9, 'the vacancies'); same(ok(next.solve({ from: c, V: { right: 0 } })).terminals.right.current, cold.terminals.right.current, 1e-6, 'J_sc');
    for (const by of [1e-12, 1e-10, 1e-7]) near(ok(next.advance({ from: c, by, ...fast })).terminals.right.current, s.terminals.right.current, 10, `${by} s on, graded by ${graded}: J (of 220 A/m² at short circuit)`);
  }
});

test('a background\'s charge edited beside vacancies sealed in: the film is charged, as a cold start of that definition has it', () => {
  const def = perovskiteCell({ V: 0 }), dev = compile(def), next = dev.edit({ 'regions/MAPbI₃/fixedCharge': 1.05 * def.regions.find((r) => r.name === 'MAPbI₃').fixedCharge });
  const a = ok(next.solve({ from: ok(next.carry(ok(dev.solve()))) })), b = ok(next.solve()); same(a.terminals.right.current, b.terminals.right.current, 1e-6, 'J_sc');
});

test('a diode its traps limit (J ∝ L⁻³ and steeper), made half as thick again: the traps at their density, the current the new diode\'s', () => {
  const T = 300, Nv = units.perCm3(1e21), Nt = units.perCm3(1e17), contact = (b, V) => ({ V, terminal: 'h+', species: { 'h+': 'equilibrium' }, phi: { type: 'pinned', zeroCharge: -b } });
  const dev = compile({ T, species: [{ name: 'h+', z: 1, cRef: Nv }, { name: 'T0', z: 0, cRef: 1 }, { name: 'T+', z: 1, cRef: 1 }], materials: { org: { epsr: 3, species: { 'h+': { D: (1e-8 * GAS_CONSTANT * T) / FARADAY, mu0: 0 }, T0: { D: 0, mu0: 0 }, 'T+': { D: 0, mu0: -units.eV(0.45) } } } },
    regions: [{ name: 'layer', material: 'org', length: 1e-7, c0: { T0: Nt / 2, 'T+': Nt / 2 } }], contacts: { left: contact(0, 3), right: contact(0.5, 0) }, bulkReactions: [{ equation: 'h+ + T0 = T+', kf: { org: 1e6 } }], grid: { hmin: 1e-11, hmax: 1e-9, ratio: 1.15 } });
  const thick = dev.edit({ 'regions/layer/length': 1.5e-7 }), a = ok(thick.solve({ from: ok(thick.carry(ok(dev.solve()))) })), b = ok(thick.solve());
  same(a.terminals.left.current, b.terminals.left.current, 1e-6, 'J'); const m = a.x.length >> 1; same(a.c.T0[m] + a.c['T+'][m], Nt, 1e-9, 'the traps\' density');
});

// silver in dilute nitric silver nitrate, strictly neutral, each face with its double layer below the grid
const silverCell = () => {
  const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), face = { capacitance: { C: 0.2, zeroCharge: 0.1 }, diffuse: { epsr: 78.4 }, reactions: [{ ...silver, k0: 1e-3, alpha: 0.5 }] };
  return compile({ T: 298.15, library: [aqueous(['H+', 'Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')], regions: [{ name: 'anode', material: 'Ag', length: 1e-6 }, { name: 'cell', material: 'water', length: 20e-6, c0: { 'H+': 1, 'Ag+': 10, 'NO3-': 11 } }, { name: 'cathode', material: 'Ag', length: 1e-6 }],
    interfaces: { 'anode|cell': face, 'cell|cathode': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.05 }) }, grid: { hmin: 0.1e-6, hmax: 1e-6 } });
};
test('a silver cell lengthened while it runs, at its voltage and its current: the new cell\'s nitrate and current', () => {
  const dev = silverCell(), s = ok(dev.solve()), next = dev.edit({ 'regions/cell/length': 22e-6 }), cold = ok(next.solve());
  const V = ok(next.solve({ from: ok(next.carry(s)) })), I = ok(next.solve({ from: ok(next.carry(ok(dev.solve({ from: s, I: { right: s.terminals.right.current } })))), V: { right: 0.05 } }));
  for (const [how, r] of [['at its voltage', V], ['at its current', I]]) { same(r.terminals.right.current, cold.terminals.right.current, 1e-6, `${how}: I`); for (const [k, v] of Object.entries(totals(cold))) same(totals(r)[k], v, 1e-9, `${how}: ${k}`); }
});

test('lithium | a solid electrolyte of one ion | lithium, its thickness edited in mid-run: carried, from 0.05% to 10%, and on to the new cell\'s current', () => {
  const face = { phi: 'uncharged', reactions: [{ ...half('Li+ + e- = Li(s)', { 'Li(s)': 0 }), k0: 1e-3 }] }, L = 20e-6;
  const dev = compile({ T: 300, species: [{ name: 'e-', z: -1 }, { name: 'Li+', z: 1 }], materials: { Li: { conductor: { species: 'e-', conductivity: 1e7 } }, se: { epsr: 0, species: { 'Li+': ion(1e-12) } } }, regions: [{ name: 'a', material: 'Li', length: 1e-6 }, { name: 'se', material: 'se', length: L, fixedCharge: -1000 * FARADAY, c0: { 'Li+': 1000 } }, { name: 'b', material: 'Li', length: 1e-6 }],
    interfaces: { 'a|se': face, 'se|b': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.05 }) }, grid: { hmin: 5e-8, hmax: 1e-6 } });
  const mid = ok(dev.advance({ from: ok(dev.solve()), by: 1, ...fast }));
  for (const f of [1.0005, 1.02, 1.1]) { const next = dev.edit({ 'regions/se/length': f * L }), c = ok(next.carry(mid), `×${f}`); same(node(c, 'Li+'), 1000, 1e-9, 'its Li⁺'); same(ok(next.advance({ from: c, by: 1, ...fast })).terminals.right.current, ok(next.solve()).terminals.right.current, 1e-6, `×${f}: I`); }
});

test('a junction whose donors are ions that barely move, reverse biased, its n side made longer and shorter: the donors as dense as they were, in the depletion layer too', () => {
  const N = units.perCm3(1e16), si = semiconductor('Si'), def = { T: 300, library: [si], species: [{ name: 'D+', z: 1 }], regions: [{ name: 'n', material: 'Si', length: 1e-6, c0: { 'D+': N } }, { name: 'p', material: 'Si', length: 1e-6, acceptors: N, c0: { 'D+': 1e-6 * N } }], contacts: { left: { ...ohmic({ V: 0 }), phi: 'uncharged' }, right: { ...ohmic({ V: -2 }), phi: 'uncharged' } }, grid: { hmin: 1e-9, hmax: 2e-8 } };
  const dev = compile({ ...def, library: [], species: [...si.species, ...def.species], materials: { Si: { ...si.materials.Si, species: { ...si.materials.Si.species, 'D+': { D: 1e-40, mu0: 0, cRef: 1 } } } } }), s = ok(dev.advance({ by: 1e-9, ...fast }));
  // (on as many cells; onto others the grid's own error moves them too, by 1% at the layer's edge)
  for (const f of [1.002, 0.998]) { const c = ok(dev.edit({ 'regions/n/length': f * 1e-6 }).carry(s)); assert.equal(c.x.length, s.x.length); c.c['D+'].forEach((v, k) => { if (c.region[k] === 0 && c.region[k + 1] === 0) same(v, s.c['D+'][k], 2e-6, `×${f}, at ${c.x[k]} m`); }); }
});

test('a MOS capacitor\'s bulk made longer and shorter, its contact open, at a current and behind a resistance: the length is the neutral bulk\'s, its depletion layer and its voltage as they were', () => {
  for (const k of [0, 8]) {
    const { def } = families.mos(rng(hash('mos') + k)), dev = compile(def), s = ok(dev.solve()), L = def.regions[0].length;
    for (const [how, drive] of [['open', { by: 1e-6, I: { left: 0 } }], ['1 A/m²', { by: 1e-9, I: { left: 1 } }], ['behind R', { by: 1e-8, V: { left: 0.01 }, R: { left: 1e-3 } }]]) {
      const from = ok(dev.advance({ from: s, ...drive, ...fast }));
      for (const f of [1.1, 0.95]) { const what = `mos ${k}, ${how}, ×${f}`, next = dev.edit({ 'regions/bulk/length': f * L }), c = ok(next.carry(from), what), on = ok(next.advance({ from: c, by: 1e-9, ...fast, numerics: { maxAttempts: 200 } }), what); for (const r of [c, on]) near(r.terminals.left.V, from.terminals.left.V, 5e-4, `${what}: V`); }
    }
    // (and beside the oxide, the carriers of the new device's own rest)
    const next = dev.edit({ 'regions/bulk/length': 1.1 * L }), c = ok(next.carry(s)), cold = ok(next.solve()), most = cold.c['h+'].find(Number.isFinite); c.c['h+'].forEach((v, g) => { if (Number.isFinite(v)) near(v, cold.c['h+'][g], 5e-3 * most, `holes at ${c.x[g]} m`); });
  }
});

test('a slider dragged out and back twenty times with no time between, a film\'s ion layers in mid-run: each layer as it was, to a few parts in a thousand', () => {
  let d = compile({ T: 298.15, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { w: { epsr: 78, species: { 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: [{ name: 'one', material: 'w', length: 1e-6, c0: { 'K+': 1, 'Cl-': 1 } }], contacts: { left: plate(0), right: plate(0.3) } });
  const s = ok(d.advance({ from: ok(d.solve({ V: { right: 0 } })), by: 2e-6, V: { right: 0.3 }, ...fast })); let c = s;
  for (let k = 0; k < 20; k++) for (const f of [1.02, 1.05, 1.1, 1.05, 1.02, 1]) { d = d.edit({ 'regions/one/length': f * 1e-6 }); c = ok(d.carry(c)); }
  for (const n of ['K+', 'Cl-']) { const most = s.c[n].reduce((m, v) => Math.max(m, v), 0); s.c[n].forEach((v, g) => near(c.c[n][g], v, 1e-2 * most, `${n} at ${s.x[g]} m`)); }
});

test('a porous electrode in part of a region, the region made longer and shorter past it, however the cell is driven: the electrode keeps its ions and its charge, and what is new is neutral', () => {
  const L = 1e-5, dev = (window) => compile({ T: 300, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }, { name: 'M+', z: 1 }, { name: 'e-', z: -1 }], materials: { water: { epsr: 0, species: { 'K+': ion(2e-9, -283000), 'Cl-': ion(2e-9, -131000), 'M+': ion(1e-9, 70000) } } },
    regions: [{ name: 'r0', material: 'water', length: L, c0: { 'K+': 30, 'M+': 50, 'Cl-': 80 } }, { name: 'r1', material: 'water', length: L, c0: { 'K+': 20, 'M+': 60, 'Cl-': 80 } }], interfaces: { 'r0|r1': { phi: 'uncharged', species: {} } }, contacts: { left: { bath: { c: { 'K+': 20, 'Cl-': 20 }, reference: 'Cl-', sealed: ['M+'] }, V: 0 }, right: { phi: 'uncharged' } },
    ports: { el: { region: 'r1', window, terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 }, reactions: [{ equation: 'M+ + e- = M(s)', fixed: { 'M(s)': 0 }, k0: 2e-8, alpha: 0.5 }] } }, grid: { hmin: 4e-7, hmax: 3e-6 } });
  for (const window of [[L, 2 * L], [1.2 * L, 1.7 * L]]) {
    const d = dev(window), s = ok(d.solve()), at = s.terminals.el.V, inside = (r, n) => { let sum = 0; for (let g = 1; g < r.x.length; g++) { const [a, b] = [Math.max(r.x[g - 1], window[0]), Math.min(r.x[g], window[1])]; if (b > a && r.region[g - 1] === 1) sum += (b - a) * 0.5 * (r.c[n][g - 1] + r.c[n][g]); } return sum; };
    for (const [how, drive] of [['left at V', {}], ['left behind R', { V: { left: 0.01 }, R: { left: 1e-3 } }], ['left at 1 A/m², el at V', { I: { left: 1 }, V: { el: at } }], ['left and el behind R', { V: { left: 0.01, el: at }, R: { left: 1e-3, el: 1e-3 } }]]) {
      const from = ok(d.advance({ from: s, by: 1e-8, ...drive, ...fast }), how);
      for (const f of window[1] < 2 * L ? [1.1, 0.8, 1.5] : [1.1, 1.5]) {
        const what = `${window}, ${how}, ×${f}`, next = d.edit({ 'regions/r1/length': f * L }), c = ok(next.carry(from), what), on = ok(next.advance({ from: c, by: 1e-9, ...fast }), what), back = ok(next.edit({ 'regions/r1/length': L }).carry(c), what);
        if (drive.V?.el === undefined) same(c.terminals.el.charge, from.terminals.el.charge, 1e-9, `${what}: its charge`); near(on.terminals.el.V, from.terminals.el.V, 2e-3, `${what}: V`);
        for (const n of ['K+', 'Cl-']) same(inside(c, n), inside(from, n), 2e-2, `${what}: ${n} in the electrode`);
        near(back.terminals.el.V, from.terminals.el.V, 1e-5, `${what}: V, and back`);
      }
    }
  }
});

test('no terminal at a voltage, one behind a resistance: a junction, of a semiconductor or of two salt solutions, lengthened, or an ion in it less soluble: each carried, the voltage what the currents make it', () => {
  const liquid = compile({ T: 298.15, library: [aqueous(['Na+', 'Cl-'])], regions: [{ name: 'junction', material: 'water', length: 200e-9, c0: { 'Na+': 30, 'Cl-': 30 } }], contacts: { left: bath({ 'Na+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }), right: bath({ 'Na+': 10, 'Cl-': 10 }, { reference: 'Cl-', I: 0 }) }, grid: { hmin: 2e-10, hmax: 5e-9 } });
  const junction = compile(families.junction(rng(hash('junction') + 4)).def), L = junction.definition.regions.find((r) => r.name === 'a').length;
  for (const [name, dev, patch] of [['a junction', junction, { 'regions/a/length': 1.1 * L }], ['a liquid junction', liquid, { 'materials/water/species/Na+/mu0': liquid.definition.materials.water.species['Na+'].mu0 + 500 }], ['a liquid junction', liquid, { 'regions/junction/length': 220e-9 }]]) {
    const from = ok(dev.advance({ from: ok(dev.solve()), by: 1e-8, V: { left: 0.01 }, R: { left: 1e-3 }, ...fast })), next = dev.edit(patch), c = ok(next.carry(from), name), on = ok(next.advance({ from: c, by: 1e-9, ...fast }), name);
    for (const r of [c, on]) { near(r.terminals.left.V, 0.01, 1e-7, `${name}: V`); near(r.terminals.right.V, from.terminals.right.V, 2e-3, `${name}: the open end's`); }
  }
});

test('a transistor whose base is held all through by its wire, the base made thinner and thicker: the collector current is the new one\'s', () => {
  const n = units.perCm3(1e17), dev = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'emitter', material: 'Si', length: 3e-7, donors: 10 * n }, { name: 'base', material: 'Si', length: 2e-7, acceptors: n }, { name: 'collector', material: 'Si', length: 6e-7, donors: n / 10 }], bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 1 }) }, ports: { base: { region: 'base', terminal: 'h+', species: { 'h+': 'equilibrium' }, V: 0.6 } }, grid: { hmin: 5e-10, hmax: 2e-8 } });
  const s = ok(dev.solve()); for (const f of [0.85, 1.2]) { const next = dev.edit({ 'regions/base/length': f * 2e-7 }); same(ok(next.solve({ from: ok(next.carry(s)) })).terminals.right.current, ok(next.solve()).terminals.right.current, 1e-6, `×${f}: I_C`); }
});

test('a background written as a table along the device, its film made longer: the ions go with it, the film neutral and flat as a cold one', () => {
  const x = [0, 4e-7, 6e-7, 1e-6, 2e-6], N = [20, 20, 60, 60, 60], dev = compile({ T: 300, species: [{ name: 'V+', z: 1 }], materials: { w: { epsr: 30, species: { 'V+': ion(1e-12) } } }, regions: [{ name: 'film', material: 'w', length: 1e-6, fixedCharge: { x, values: N.map((v) => -v * FARADAY) }, c0: { 'V+': { x, values: N } } }], contacts: { left: plate(0), right: plate(0) }, grid: { hmin: 1e-9, hmax: 2e-8 } });
  for (const f of [1.1, 0.95]) { const next = dev.edit({ 'regions/film/length': f * 1e-6 }), c = ok(next.carry(ok(dev.solve({ from: ok(dev.solve()), I: { right: 0 } })))), cold = ok(next.solve({ from: ok(next.solve()), I: { right: 0 } })); for (const [k, v] of Object.entries(totals(cold))) if (/V\+/.test(k)) same(totals(c)[k], v, 1e-9, k); near(c.terminals.right.V, cold.terminals.right.V, 0.02, `×${f}: V`); near(Math.max(...c.phi) - Math.min(...c.phi), Math.max(...cold.phi) - Math.min(...cold.phi), 0.02, `×${f}: φ's span`); }
});

test('a film shortened by nearly half while one wall is stripped of its ions, at its voltage and open: what the layer can\'t give its neighbours do, and it comes back whole', () => {
  const dev = compile({ T: 300, species: [{ name: 'M+', z: 1 }], materials: { w: { epsr: 30, species: { 'M+': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: 1e-7, fixedCharge: -50 * FARADAY, c0: { 'M+': 50 } }], contacts: { left: plate(0), right: plate(2) }, grid: { hmin: 2e-10, hmax: 3e-9 } });
  const held = ok(dev.solve()), free = ok(dev.solve({ from: held, I: { right: 0 } })), M = (r) => totals(r)["M+ in region 'a'"];
  assert.ok(Math.min(...held.c['M+']) < 1e-9, 'stripped');
  for (const f of [0.6, 0.9, 1.3]) for (const s of [held, free]) { const next = dev.edit({ 'regions/a/length': f * 1e-7 }), c = ok(next.carry(s), `×${f}`); same(M(c), f * M(s), 1e-12, `×${f}: M⁺`); near(c.terminals.right.V, 2, 0.35, `×${f}: V`); same(M(ok(dev.carry(c))), M(s), 1e-12, `×${f} and back`); same(ok(next.solve({ from: c, V: { right: 2 } })).terminals.right.charge, ok(next.solve()).terminals.right.charge, 1e-6, `×${f}: the wall's charge`); }
});

test('a film of salt one contact feeds the cation of, its length edited at its voltage and open: one profile either way, and the voltage it had', () => {
  const dev = compile({ T: 300, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 78, species: { 'M+': ion(1e-9), 'X-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: 1e-7, c0: { 'M+': 10, 'X-': 10 } }], contacts: { left: { terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: 'uncharged', V: 0 }, right: plate(0.2) }, grid: { hmin: 2e-10, hmax: 3e-9 } });
  const held = ok(dev.solve()), open = ok(dev.solve({ from: held, I: { right: 0 } }));
  for (const f of [1.2, 0.8]) { const next = dev.edit({ 'regions/a/length': f * 1e-7 }), [a, b] = [held, open].map((s) => ok(next.carry(s))); a.c['X-'].forEach((v, k) => same(v, b.c['X-'][k], 3e-4, `×${f}, node ${k}`)); near(b.terminals.right.V, 0.2, 5e-3, `×${f}: V`); }
});

// Ions sealed across two regions, which share them as the bias has it
const pair = ({ names, a, b, qa = 0, qb = 0, mu = 0, L }) => compile({ T: 300, species: names.map(([name, z]) => ({ name, z })), materials: Object.fromEntries([['a', 0], ['b', mu]].map(([m, v]) => [m, { epsr: 78, species: Object.fromEntries(names.map(([n, z]) => [n, ion(1e-9, z > 0 ? v : 0)])) }])),
  regions: [{ name: 'A', material: 'a', length: L, c0: a, fixedCharge: qa * FARADAY }, { name: 'B', material: 'b', length: L, c0: b, fixedCharge: qb * FARADAY }], interfaces: { 'A|B': { dipole: 0, species: Object.fromEntries(names.map(([n]) => [n, 'equilibrium'])) } }, contacts: { left: plate(0), right: plate(0) }, grid: { hmin: 2e-10, hmax: L / 30 } });
const cation = [['M+', 1]], salt = [['M+', 1], ['X-', -1]];
for (const [name, k] of Object.entries({
  'one ion over two backgrounds': { names: cation, a: { 'M+': 100 }, b: { 'M+': 40 }, qa: -100, qb: -40 },
  'a salt, less soluble on one side': { names: salt, a: { 'M+': 10, 'X-': 10 }, b: { 'M+': 10, 'X-': 10 }, mu: 2000 },
  'a salt put in at 10 and 100 mM, mixed since': { names: salt, a: { 'M+': 10, 'X-': 10 }, b: { 'M+': 100, 'X-': 100 } },
  'two cations beside a charged film': { names: [['M+', 1], ['K+', 1], ['X-', -1]], a: { 'M+': 10, 'K+': 5, 'X-': 15 }, b: { 'M+': 60, 'K+': 50, 'X-': 10 }, qb: -100 },
})) test(`ions sealed across two regions, one lengthened at one bias and shortened at another, three times over: ${name}`, () => {
  for (const L of [2e-7, 1e-5]) {
    const dev = pair({ ...k, L }), s0 = ok(dev.solve()), here = totals(s0), mid = ok(dev.advance({ by: (L * L) / 1e-9 / 20, I: { right: 0 }, ...fast }));
    for (const f of [1.1, 0.8]) {
      const next = dev.edit({ 'regions/A/length': f * L }), there = totals(ok(next.solve()));
      let s = ok(dev.solve({ from: s0, V: { right: 0.3 } }));
      for (let turn = 0; turn < 3; turn++) {
        const c = ok(next.carry(s), `×${f}`); for (const [w, v] of Object.entries(there)) same(totals(c)[w], v, 1e-12, `×${f}, there ${turn}: ${w}, against the cold cell's`);
        s = ok(dev.solve({ from: ok(dev.carry(ok(next.solve({ from: c, V: { right: -0.3 } })))), V: { right: 0.3 } })); for (const [w, v] of Object.entries(here)) same(totals(s)[w], v, 1e-12, `×${f}, back ${turn}: ${w}`);
      }
      // (no net charge: in mid-run at open circuit, over 10 µm, one ion in a million would be volts)
      near(ok(next.carry(mid)).terminals.right.V, mid.terminals.right.V, 0.01, `×${f}, in mid-run: V`);
    }
  }
});

test('a pair one of which is spent, its cell made shorter: no total is a part in 200 from the new cell\'s, what misses is said, and a page solves the cell afresh', async () => {
  const { def, plan } = families.echem(rng(hash('echem') + 5020)), L = def.regions.find((r) => r.name === 'cell').length, dev = compile({ ...def, contacts: { ...def.contacts, [plan.side]: { ...def.contacts[plan.side], V: plan.V } } });
  const s = ok(dev.solve()), next = dev.edit({ 'regions/cell/length': 0.8 * L }), cold = ok(next.solve()), c = ok(next.carry(s)), iron = (r) => Object.entries(totals(r)).find(([l]) => /Fe/.test(l))[1];
  same(iron(c), iron(cold), 5e-4, 'the iron');
  const said = c.warnings.find((x) => x.code === 'carry.amount'); assert.ok(said, 'said'); for (const { what, before, after } of said.amounts) { same(before, totals(cold)[what], 1e-9, `${what}, as it should be`); same(after, before, 5e-3, what); }
  const lv = live(dev.definition); try { await lv.ready; const e = await lv.edit({ 'regions/cell/length': 0.8 * L }); assert.equal(e.info.start, 'cold'); same(e.result.terminals.right.current, cold.terminals.right.current, 1e-9, 'I'); } finally { lv.close(); }
});

// llms.txt's stirred electrode: Fe³⁺ and Fe²⁺ from a bath, E° written in the ion's μ° or in the reaction
const stirred = (X = 0) => { const bulk = { 'K+': 500, 'Cl-': 535, 'Fe3+': 5, 'Fe2+': 10 }, rx = half('Fe3+ + e- + X = Fe2+', { X });
  return { T: 298.15, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 20e-6, c0: bulk }], interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...rx, k0: 1e-3 }] } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: bath(bulk, { reference: AgAgCl, V: 0 }) }, grid: { hmin: 1e-8, hmax: 1e-6 } }; };
test('E° edited beside a bath, written in the ion\'s μ° or in the reaction: V jumps by it, no ion moves, and the run goes on', () => {
  const dev = compile(stirred()), m0 = dev.definition.materials.water.species['Fe3+'].mu0, rest = ok(dev.solve({ I: { left: 0 } })), run = ok(dev.advance({ from: rest, by: 0.01, I: { left: 20 }, ...fast }));
  for (const mV of [50, -5, 5]) { const X = (mV * FARADAY) / 1000, ways = [dev.edit({ 'materials/water/species/Fe3+/mu0': m0 + X }), dev.edit({ 'interfaces/Pt|layer/reactions': stirred(X).interfaces['Pt|layer'].reactions })];
    for (const [what, s] of [['at rest', rest], ['in mid-run', run]]) for (const [k, next] of ways.entries()) {
      const c = ok(next.carry(s)), on = ok(next.advance({ from: c, by: 0.01, ...fast })), want = s.terminals.left.V + mV / 1000;
      near(c.terminals.left.V, want, 1e-6, `${mV} mV ${what}, way ${k}: V`); for (const n of ['Fe3+', 'Fe2+', 'K+', 'Cl-']) c.c[n].forEach((v, g) => { if (Number.isFinite(v)) same(v, s.c[n][g], 1e-9, n); });
      near(on.terminals.left.V, ok(dev.advance({ from: s, by: 0.01, ...fast })).terminals.left.V + mV / 1000, 1e-6, `${mV} mV ${what}, way ${k}: V 10 ms on`);
    } }
  // (the bath's wire the one a current drives: its voltage goes the other way, within a step)
  const turned = ok(dev.solve({ from: rest, V: { left: rest.terminals.left.V }, I: { right: 0 } })), back = ok(dev.edit({ 'materials/water/species/Fe3+/mu0': m0 + 0.05 * FARADAY }).carry(turned));
  same(node(back, 'Fe3+'), 5, 1e-6, 'Fe³⁺ at the electrode'); near(back.terminals.right.V, ok(dev.edit({ 'interfaces/Pt|layer/reactions': stirred(0.05 * FARADAY).interfaces['Pt|layer'].reactions }).carry(turned)).terminals.right.V, 1e-9, 'V of the bath\'s wire, either way');
  near(ok(dev.edit({ 'materials/water/species/Fe3+/mu0': m0 + 0.05 * FARADAY }).advance({ from: back, by: 1e-9, ...fast })).terminals.right.V, turned.terminals.right.V - 0.05, 1e-6, 'and 1 ns on');
  const K = ok(dev.edit({ 'materials/water/species/K+/mu0': dev.definition.materials.water.species['K+'].mu0 + 5000 }).carry(turned)); near(K.terminals.right.V, turned.terminals.right.V, 1e-9, 'K⁺\'s μ°: no voltage'); same(node(K, 'K+'), 500, 1e-9, 'K⁺');
  // (the bath read by another electrode: the voltage by as much as the two differ, and nothing moves)
  const bulk = stirred().contacts.right.bath.c, wire = ok(dev.edit({ 'contacts/right': bath(bulk, { reference: 'Cl-', V: 0 }) }).carry(run));
  near(run.terminals.left.V - wire.terminals.left.V, wire.phi[2] * -1 + run.phi[2], 1e-9, 'V, and φ in the solution'); assert.ok(Math.abs(wire.terminals.left.V - run.terminals.left.V) > 1); same(node(wire, 'Fe3+'), node(run, 'Fe3+'), 1e-9, 'Fe³⁺');
  // (a bath of another composition is the reservoir's change, not the material's: what is beside it stays, and the bath's ions come in their time)
  same(node(ok(dev.edit({ 'contacts/right': bath({ 'K+': 500, 'Cl-': 550, 'Fe3+': 10, 'Fe2+': 10 }, { reference: AgAgCl, V: 0 }) }).carry(rest)), 'Fe3+'), 5, 1e-9, 'Fe³⁺ at the electrode, the bath\'s doubled');
});

test('a gas a bath feeds through a film, its solubility tripled in mid-run: none has had time to come', () => {
  const T = 298.15, mu = (c) => GAS_CONSTANT * T * Math.log(c / 1000), gas = (mu0) => ({ T, species: [{ name: 'O2', z: 0 }, { name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { film: { epsr: 0, species: { O2: ion(1e-11, mu0), 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: [{ name: 'film', material: 'film', length: 1e-4, c0: { O2: 1e-3, 'K+': 10, 'Cl-': 10 } }],
    contacts: { left: { terminal: 'K+', phi: 'bulk', species: { 'K+': 'equilibrium', 'Cl-': { type: 'equilibrium', offset: 0.05 }, O2: { type: 'equilibrium', mu: mu(1) } }, V: 0 }, right: { terminal: 'K+', phi: 'bulk', species: { 'K+': 'equilibrium', 'Cl-': { type: 'equilibrium', offset: 0.05 }, O2: 'blocked' }, V: 0 } }, grid: { hmin: 1e-7, hmax: 2e-6 } });
  const dev = compile(gas(0)), s = ok(dev.advance({ by: 50, ...fast })), next = dev.edit({ 'materials/film/species/O2/mu0': mu(1000 / 3) }), c = ok(next.carry(s)), inside = (r) => r.c.O2.map((v, k) => [v, k]).slice(1);
  for (const [v, k] of inside(c)) same(v, s.c.O2[k], 1e-9, `node ${k}`); same(c.c.O2[0], 3 * s.c.O2[0], 1e-9, 'at the bath');
});

test('the corrosion drop of docs/templates-electrochemistry.md, its double layer in half-molar salt, edited as it runs: φ is held by a charge the ions\' sums hardly show, and every edit is carried', () => {
  const T = 298.15, RT = GAS_CONSTANT * T, R = 3e-3, height = (r) => Math.max(1e-3 * (1 - (r / R) * (r / R)), 2e-5), lib = aqueous(['Na+', 'Cl-', 'Fe2+', 'OH-', 'H+'], { epsr: 0 }), H2O = -237129;
  lib.species.push({ name: 'O2', z: 0, cRef: 1000 }, { name: 'e-', z: -1 }); lib.materials.water.species.O2 = { D: 2e-9, mu0: 16.4e3 };
  const rings = [0, 1, 2, 3, 4, 5].map((k) => ({ name: `ring${k}`, r: ((k + 0.5) / 6) * R })), per = (f) => Object.fromEntries(rings.map((q) => [q.name, f(q)])), x = Array.from({ length: 61 }, (_, j) => (j / 60) * R), rx = (k0) => [{ equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0, alpha: 0.5 }, { equation: 'O2 + 2 H2O + 4 e- = 4 OH-', fixed: { H2O }, k0: 3e-9, alpha: 0.125 }];
  for (const { name } of rings) lib.materials[name] = lib.materials.water;
  const dev = compile({ T, library: [lib], geometry: { area: { x, values: x.map((r) => 2 * Math.PI * r * height(r)) } }, regions: rings.map(({ name }) => ({ name, material: name, length: R / 6, c0: { 'Na+': 500, 'Cl-': 500 + 2e-6, 'Fe2+': 1e-6, 'OH-': 1e-4, 'H+': 1e-4, O2: 0.26 } })),
    bulkReactions: [{ equation: 'H+ + OH- = H2O', fixed: { H2O }, kf: per(() => 1.4e8) }, { equation: 'Air = O2', fixed: { Air: 16.4e3 + RT * Math.log(0.26 / 1000) }, kf: per(({ r }) => (2e-9 * 0.26) / (height(r) * height(r))) }],
    ports: per(({ name, r }) => ({ region: name, terminal: 'e-', V: 0, area: 1 / height(r), capacitance: { C: 0.2, zeroCharge: -0.4 }, reactions: rx(5e-6) })), grid: { hmin: 5e-6, hmax: 60e-6, ratio: 1.2 } });
  const all = (path, v) => Object.fromEntries(rings.map(({ name }) => [`ports/${name}/${path}`, v])), edits = [all('reactions', rx(1e-5)), all('capacitance/C', 0.3), all('capacitance/zeroCharge', -0.35), { 'materials/ring0/species/Cl-/mu0': (dev.definition.materials.ring0.species['Cl-'].mu0 ?? 0) + 1 }, { 'regions/ring5/length': 5.1e-4 }].map((p) => dev.edit(p));
  const salt = (r) => Object.entries(totals(r)).filter(([l]) => /Na|Cl/.test(l)).map(([, v]) => v), landed = salt(ok(edits[4].advance({ by: 1e-6, ...fast })));
  assert.equal(landed.length, 2);
  let s = null;
  for (const to of [0.1, 1, 3, 10, 30, 60, 120, 300, 600, 1200, 2400, 3600]) {
    s = ok(dev.advance({ ...(s && { from: s }), to }));
    edits.forEach((next, k) => { const c = ok(next.carry(s), `${to} s, edit ${k}`); if (k === 4) salt(c).forEach((v, q) => same(v, landed[q], 1e-9, `${to} s, the rim's ring longer: the salt of a drop landed so`)); });
  }
});

test('a blocking salt put on a cylinder, its walls of two areas: no charge on its ions, the charge on its plates a cold start\'s, and a length before or after', () => {
  const dev = compile({ T: 298.15, species: salt.map(([name, z]) => ({ name, z })), materials: { w: { epsr: 78, species: { 'M+': ion(1e-9), 'X-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: 1e-7, c0: { 'M+': 10, 'X-': 10 } }], contacts: { left: plate(0), right: plate(0.2) }, grid: { hmin: 2e-10, hmax: 4e-9 } });
  const s = ok(dev.solve()), round = { geometry: { type: 'cylindrical', r0: 5e-8 } }, long = { 'regions/a/length': 1.5e-7 }, Q = (r) => r.terminals.right.charge;
  const on = dev.edit(round), c = ok(on.carry(s)), a = totals(c); same(a["M+ in region 'a'"], a["X- in region 'a'"], 1e-9, 'its ions'); same(Q(ok(on.solve({ from: c }))), Q(ok(on.solve())), 1e-9, 'Q, against cold');
  const both = dev.edit({ ...round, ...long }), first = dev.edit(long);
  for (const from of [on.edit(long).carry(c), first.edit(round).carry(ok(first.carry(s))), both.carry(s)]) same(Q(ok(both.solve({ from: ok(both.carry(ok(from))) }))), Q(ok(both.solve())), 1e-9, 'with a length, either first or both at once');
});

test('a background graded along the device, of ions that can\'t move or a fixed charge, its film made longer onto other cells: the same ions, node for node', () => {
  const x = [0, 4e-8, 6e-8, 1e-6], N = [20, 20, 60, 60], film = (charge) => compile({ T: 300, species: [{ name: 'M+', z: 1 }, { name: 'N-', z: -1 }], materials: { w: { epsr: 78, species: { 'M+': ion(1e-9), 'N-': ion(0) } } }, regions: [{ name: 'a', material: 'w', length: 1e-7, ...(charge && { fixedCharge: { x, values: N.map((v) => -v * FARADAY) } }), c0: { 'M+': { x, values: N }, 'N-': charge ? 1e-12 : { x, values: N } } }], contacts: { left: plate(0), right: plate(0.1) }, grid: { hmin: 2e-10, hmax: 4e-9 } });
  const [a, b] = [false, true].map((charge) => { const dev = film(charge), next = dev.edit({ 'regions/a/length': 1.3e-7 }); assert.notEqual(next.x.length, dev.x.length); return ok(next.carry(ok(dev.solve()))); });
  a.c['M+'].forEach((v, k) => same(v, b.c['M+'][k], 1e-9, `M⁺ at node ${k}`));
});

test('a temperature and its materials in one edit, or two, beside a bath at open circuit: every concentration stays, and a nanokelvin is nothing', () => {
  const dev = compile({ T: 298.15, species: salt.map(([name, z]) => ({ name, z })), materials: { w: { epsr: 78, species: { 'M+': ion(1e-9), 'X-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: 1e-7, c0: { 'M+': 10, 'X-': 10 } }], contacts: { left: bath({ 'M+': 10, 'X-': 10 }, { reference: 'M+', V: 0 }), right: bath({ 'M+': 10, 'X-': 10 }, { reference: 'M+', I: 0 }) }, grid: { hmin: 1e-9, hmax: 4e-9 } });
  const s = ok(dev.solve()), hot = { T: 318.15 }, mu = { 'materials/w/species/M+/mu0': 5000 }, flat = (r, what) => { for (const n of ['M+', 'X-']) ok(r).c[n].forEach((v, k) => same(v, 10, 1e-9, `${what}: ${n} at node ${k}`)); };
  flat(dev.edit({ ...hot, ...mu }).carry(s), 'at once'); flat(dev.edit(hot).edit(mu).carry(ok(dev.edit(hot).carry(s))), 'T first'); flat(dev.edit(mu).edit(hot).carry(ok(dev.edit(mu).carry(s))), 'μ° first'); flat(dev.edit({ T: 298.15 + 1e-9, ...mu }).carry(s), 'a nanokelvin');
});

test('a membrane\'s capacitance doubled at open circuit: its charge stays, so V halves, and its leaks bring it back; through a leak of nothing as through a wall', () => {
  const out = { 'Na+': 440, 'K+': 20, 'Cl-': 460 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 450 }, cell = (leak) => compile({ T: 298.15, species: [['Na+', 1], ['K+', 1], ['Cl-', -1]].map(([name, z]) => ({ name, z })), materials: { w: { epsr: 0, species: { 'Na+': ion(1e-9), 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: [{ name: 'out', material: 'w', length: 1e-6, c0: out }, { name: 'in', material: 'w', length: 1e-6, c0: inside }],
    interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78 }, species: { 'Na+': leak(0.1), 'K+': leak(10), 'Cl-': leak(1) } } }, contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', V: 0 }) } });
  const dev = cell((G) => ({ type: 'conductance', G })), s = ok(dev.solve({ I: { right: 0 } })), next = dev.edit({ 'interfaces/out|in/capacitance/C': 0.02 }), c = ok(next.carry(s)), V = (r) => r.terminals.right.V;
  same(V(c), V(s) / 2, 0.03, 'V, halved'); near(V(ok(next.advance({ from: c, by: 1e-9, ...fast }))), V(c), 1e-5, 'V a nanosecond on'); same(V(ok(next.advance({ from: c, by: 0.05, ...fast }))), V(s), 1e-3, 'V, brought back');
});

test('strictly neutral water at a held current, its ion made twice as fast: the voltage it needs, in the frame carried', () => {
  const eq = { type: 'equilibrium', offset: 0 }, end = { phi: 'uncharged', species: { 'M+': eq, 'X-': 'blocked' } }, dev = compile({ T: 298.15, species: salt.map(([name, z]) => ({ name, z })), materials: { w: { epsr: 0, species: { 'M+': ion(1e-9), 'X-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: 1e-7, c0: { 'M+': 10, 'X-': 10 } }], contacts: { left: { V: 0, ...end }, right: { I: 1e4, ...end } } });
  const s = ok(dev.solve()), next = dev.edit({ 'materials/w/species/M+/D': 2e-9 }), c = ok(next.carry(s)); near(c.terminals.right.V, ok(next.advance({ from: c, by: 1e-12, ...fast })).terminals.right.V, 1e-5, 'V, and a picosecond on'); same(c.terminals.right.V, s.terminals.right.V * (2 / 3), 1e-3, 'V');
});

test('a pulse of salt mixed to a uniform film, put on other cells: every grid holds what the film held, whatever its nodes make of the pulse; and a film made longer from there holds that much more', () => {
  const L = 1e-6, pulse = { x: [0, 0.43 * L, 0.45 * L, 0.47 * L, L], values: [1, 1, 101, 1, 1] }, cells = (n) => ({ hmin: L / n, hmax: L / n, ratio: 1, minCells: n });
  for (const z of [1, 0]) {
    const dev = compile({ T: 300, species: [{ name: 'A', z }, { name: 'B', z: -z }], materials: { w: { epsr: 78, species: { A: ion(1e-9), B: ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { A: pulse, B: pulse } }], contacts: { left: plate(0), right: plate(0) }, grid: cells(200) });
    const s = ok(dev.solve()); same(node(s, 'A'), 3, 1e-9, 'mixed');
    for (const n of [10, 20, 40, 100]) {
      const other = dev.regrid(cells(n)), c = ok(other.carry(s)), long = ok(other.edit({ 'regions/a/length': 1.5 * L }).carry(c)), held = Object.values(totals(long));
      for (const r of [c, ok(other.solve({ from: c }))]) for (const sp of ['A', 'B']) r.c[sp].forEach((v, k) => same(v, 3, 1e-9, `z = ${z}, ${n} cells: ${sp} at node ${k}`));
      // (the pulse is in the half kept, so the half added is at 1; or, from a state whose grid missed the pulse, at what it holds)
      assert.ok(held.every((v) => v > 3.4e-6 && v < 4.6e-6), `z = ${z}, ${n} cells, 1.5 times as long: ${held}`);
    }
  }
});

test('strictly neutral water at open circuit, with isomers its baths hold back: an edit of their equilibrium, or of the salt\'s D ten times over, lets no time pass for them', () => {
  const def = { T: 300, species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }, { name: 'K', z: 1 }, { name: 'Cl', z: -1 }], materials: { w: { epsr: 0, species: { A: ion(1e-9), B: ion(1e-9), K: ion(1e-9), Cl: ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: 1e-3, c0: { A: 5, B: 5, K: 10, Cl: 10 } }],
    contacts: { left: bath({ K: 10, Cl: 10 }, { sealed: ['A', 'B'], reference: 'phi', V: 0 }), right: bath({ K: 10, Cl: 10 }, { sealed: ['A', 'B'], reference: 'phi', V: 0 }) }, grid: { hmin: 1e-4, hmax: 1e-4, ratio: 1 }, bulkReactions: [{ equation: 'A = B', kf: { w: 1e6 } }] };
  let dev = compile(def), c = ok(dev.solve({ I: { right: 0 } }));
  for (let k = 0; k <= 10; k++) {
    dev = dev.edit(k ? { 'materials/w/species/K/D': 1e-9 * (1 + 0.1 * k) } : { 'materials/w/species/B/mu0': -GAS_CONSTANT * 300 * Math.log(9) });
    c = ok(dev.carry(c)); c.c.A.forEach((v, q) => same(v, 5, 1e-9, `edit ${k}: A at node ${q}`));
  }
});

test('an axon\'s patch with the anions its membrane blocks, its capacitance doubled at open circuit: the charge stays, so V halves', () => {
  const out = { 'Na+': 440, 'K+': 20, 'Cl-': 400, 'A-': 60 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 }, leak = (G) => ({ type: 'conductance', G });
  const dev = compile({ T: 298.15, species: [['Na+', 1], ['K+', 1], ['Cl-', -1], ['A-', -1]].map(([name, z]) => ({ name, z })), materials: { w: { epsr: 0, species: { 'Na+': ion(1.3e-9), 'K+': ion(2e-9), 'Cl-': ion(2e-9), 'A-': ion(5e-10) } } }, regions: [{ name: 'out', material: 'w', length: 1e-6, c0: out }, { name: 'in', material: 'w', length: 1e-6, c0: inside }],
    interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78 }, species: { 'Na+': leak(0.1), 'K+': leak(10), 'Cl-': leak(1), 'A-': 'blocked' } } }, contacts: { left: bath(out, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', V: 0 }) } });
  const s = ok(dev.solve({ I: { right: 0 } })), c = ok(dev.edit({ 'interfaces/out|in/capacitance/C': 0.02 }).carry(s)); assert.ok(s.terminals.right.V < -0.06); same(c.terminals.right.V, s.terminals.right.V / 2, 0.03, 'V, halved');
});

test('an ion adsorbed on an electrode, its energy edited: the coverage is what it was, held or open, however slowly it is exchanged', () => {
  for (const k of [1e-30, 1e-4]) {
    const dev = compile({ T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-5, c0: { 'Na+': 20, 'Cl-': 20 } }],
      interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge: 0.05 }, diffuse: { epsr: 78.3 }, inner: { right: { C: 0.8, adsorbates: { 'Cl-': { mu0: -145e3, sites: 1e-5, g: 0, k } } } } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.12 }), right: bath({ 'Na+': 20, 'Cl-': 20 }, { reference: 'phi', V: 0 }) }, grid: { hmin: 1e-7, hmax: 5e-7 } });
    const s = ok(dev.solve()), next = dev.edit({ 'interfaces/Pt|sol/inner/right/adsorbates/Cl-/mu0': -155e3 }), theta = (r) => r.interfaces['Pt|sol'].adsorbates['edge-inner']['Cl-'].theta;
    assert.ok(theta(s) > 0.01); for (const at of [s, ok(dev.solve({ from: s, I: { left: 0 } }))]) { const c = ok(next.carry(at)); same(theta(c), theta(at), 1e-9, `k = ${k}: θ`); }
  }
});

test('a pore made wider or narrower in its middle, its salt the same throughout: every concentration stays, its c0 a number or a table of two points', () => {
  const L = 1e-6, at = [0, 0.4, 0.5, 0.6, 1].map((f) => f * L), neck = (f) => ({ area: { x: at, values: [1, 1, f, 1, 1].map((v) => v * 1e-12) } });
  for (const c0 of [10, { x: [0, L], values: [10, 10] }]) {
    const dev = compile({ T: 300, geometry: neck(1), species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { w: { epsr: 78, species: { 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { 'K+': c0, 'Cl-': c0 } }], contacts: { left: plate(0), right: plate(0) }, grid: { hmin: L / 40, hmax: L / 40, ratio: 1 } }), s = ok(dev.solve());
    for (const f of [0.25, 4]) for (const n of ['K+', 'Cl-']) ok(dev.edit({ geometry: neck(f) }).carry(s)).c[n].forEach((v, k) => same(v, 10, 1e-9, `middle ×${f}: ${n} at node ${k}`));
  }
});

test('a silver cell at a held current, one electrode\'s capacitance nudged to and fro: the next frame goes on from every carried state', () => {
  const dev0 = silverCell(), path = 'interfaces/anode|cell/capacitance/C', at = ok(dev0.solve());
  for (const f of [1.01, 1.5]) {
    let dev = dev0, s = ok(dev0.solve({ from: at, I: { right: at.terminals.right.current } }));
    for (let k = 0; k < 12; k++) { dev = dev.edit({ [path]: 0.2 * (k % 2 ? 1 : f) }); s = ok(dev.carry(s), `×${f}, edit ${k}`); ok(dev.advance({ from: s, by: 1e-9, ...fast }), `×${f}, after edit ${k}`); }
  }
});

test('a pore\'s middle widened, its grid refined, and both undone: a mixed salt is at 3 mM again, however its c0 pulse was sampled on the way', () => {
  const L = 1e-6, pulse = { x: [0, 0.43 * L, 0.45 * L, 0.47 * L, L], values: [1, 1, 101, 1, 1] }, cells = (n) => ({ hmin: L / n, hmax: L / n, ratio: 1, minCells: n }), neck = (f) => ({ area: { x: [0, 0.35, 0.45, 0.55, 1].map((x) => x * L), values: [1, 1, f, 1, 1].map((v) => v * 1e-12) } });
  for (const n of [50, 100]) {
    const dev = compile({ T: 300, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { w: { epsr: 78, species: { 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { 'K+': pulse, 'Cl-': pulse } }], contacts: { left: plate(0), right: plate(0) }, geometry: neck(1), grid: cells(n) });
    let d = dev, s = ok(dev.solve()); same(node(s, 'K+'), 3, 1e-9, 'mixed');
    for (const step of [(q) => q.edit({ geometry: neck(4) }), (q) => q.regrid(cells(200)), (q) => q.edit({ geometry: neck(1) }), () => dev]) { d = step(d); s = ok(d.carry(s)); }
    for (const sp of ['K+', 'Cl-']) s.c[sp].forEach((v, k) => same(v, 3, 1e-9, `${n} cells: ${sp} at node ${k}`));
  }
});

test('a mixed pulse on 13 cells, which see less of it than there is: a pore\'s middle and length edited to and fro, solved or stepped between, forty times, and the salt is what it was', () => {
  const L = 1e-6, pulse = { x: [0, 0.32 * L, 0.5 * L, 0.68 * L, L], values: [1, 1, 11, 1, 1] }, neck = (f) => ({ area: { x: [0, 0.4, 0.5, 0.6, 1].map((x) => x * L), values: [1, 1, f, 1, 1].map((v) => v * 1e-12) } });
  let d = compile({ T: 300, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { w: { epsr: 78, species: { 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { 'K+': pulse, 'Cl-': pulse } }], contacts: { left: plate(0), right: plate(0) }, geometry: neck(1), grid: { hmin: L / 13, hmax: L / 13, ratio: 1, minCells: 13 } });
  let s = ok(d.solve()); const was = node(s, 'K+'), edits = [{ geometry: neck(4) }, { 'regions/a/length': 1.3 * L }, { geometry: neck(1) }, { 'regions/a/length': L }];
  assert.ok(was < 2.78 && was > 2.74, `${was} for 2.8`);
  for (let k = 0; k < 40; k++) { d = d.edit(edits[k % 4]); const c = ok(d.carry(s), `edit ${k}`); s = ok(k % 3 ? d.solve({ from: c }) : d.advance({ from: c, by: 1e-5, ...fast }), `edit ${k}`); }
  for (const sp of ['K+', 'Cl-']) s.c[sp].forEach((v, k) => same(v, was, 1e-9, `${sp} at node ${k}`));
});

test('the same pulse: its ions stopped and let go again remember their dose; and a film that a bath has filled, sealed again, is the bath\'s, at 2.82828 mM as at 2.82829', () => {
  const L = 1e-6, pulse = { x: [0, 0.32 * L, 0.5 * L, 0.68 * L, L], values: [1, 1, 11, 1, 1] }, neck = (f) => ({ area: { x: [0, 0.4, 0.5, 0.6, 1].map((x) => x * L), values: [1, 1, f, 1, 1].map((v) => v * 1e-12) } });
  const dev = compile({ T: 300, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { w: { epsr: 78, species: { 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { 'K+': pulse, 'Cl-': pulse } }], contacts: { left: plate(0), right: plate(0) }, geometry: neck(1), grid: { hmin: L / 13, hmax: L / 13, ratio: 1, minCells: 13 } });
  const s0 = ok(dev.solve()), was = node(s0, 'K+'), D = (v) => ({ 'materials/w/species/K+/D': v, 'materials/w/species/Cl-/D': v });
  const go = (edits, d = dev, s = s0) => { for (const e of edits) { d = d.edit(e); s = ok(d.carry(s)); } return { d, s }; };
  const thawed = go([{ geometry: neck(0.25) }, D(0), D(1e-9), { geometry: neck(1) }]).s; for (const v of thawed.c['K+']) same(v, was, 1e-9, 'stopped and let go');
  for (const c of [2.82828, 2.82829]) {
    const open = go([{ 'contacts/right': bath({ 'K+': c, 'Cl-': c }, { reference: 'phi', V: 0 }) }]), full = ok(open.d.solve({ from: open.s })), shut = go([{ 'contacts/right': plate(0) }, { geometry: neck(0.25) }], open.d, full).s;
    for (const v of shut.c['K+']) same(v, c, 1e-6, `${c} mM, sealed and narrowed`);
  }
});

test('a width put back in the same edit that joins two chambers, or switches a reaction on: each total as c0 makes it in that shape, as in two edits', () => {
  const L = 1e-6, neutral = { D: 1e-9, cRef: 10, mu0: 0 }, seals = { left: plate(0), right: plate(0) }, grid = (n) => ({ hmin: L / n, hmax: L / n, ratio: 1, minCells: n }), shape = (x, f) => ({ area: { x, values: [1, 1, f, 1, 1].map((v) => v * 1e-12) } });
  // a valve between two, the left one's salt written thickest beside it
  const at = [0, 0.75, 1, 1.25, 2].map((x) => x * L), link = (t) => ({ dipole: 0, species: { K: t, Cl: t } }), c = { x: [0, 0.75 * L, L], values: [1, 1, 33] };
  const shut = compile({ T: 300, species: [{ name: 'K', z: 1 }, { name: 'Cl', z: -1 }], materials: { w: { epsr: 78, species: { K: neutral, Cl: neutral } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { K: c, Cl: c } }, { name: 'b', material: 'w', length: L, c0: { K: 1, Cl: 1 } }], contacts: seals, interfaces: { 'a|b': link('blocked') }, geometry: shape(at, 1), grid: grid(40) });
  // and a pulse of A and B in a neck, 2 A = B off
  const neck = [0, 0.4, 0.5, 0.6, 1].map((x) => x * L), pulse = { x: [0, 0.32 * L, 0.5 * L, 0.68 * L, L], values: [1, 1, 11, 1, 1] };
  const off = compile({ T: 300, species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }], materials: { w: { epsr: 78, species: { A: neutral, B: neutral } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { A: pulse, B: pulse } }], contacts: seals, bulkReactions: [{ equation: '2 A = B', kf: { w: 0 } }], geometry: shape(neck, 1), grid: grid(50) });
  for (const [what, dev, places, change, held] of [['a valve', shut, at, { 'interfaces/a|b': link('equilibrium') }, (r) => r.c.K[0]], ['a reaction', off, neck, { 'bulkReactions/0/kf': { w: 1e3 } }, (r) => r.c.A[0] + 2 * r.c.B[0]]]) {
    const narrow = dev.edit({ geometry: shape(places, 0.1) }), s = ok(narrow.solve({ from: ok(narrow.carry(ok(dev.solve()))) })), both = narrow.edit({ geometry: shape(places, 1), ...change });
    same(held(ok(both.solve({ from: ok(both.carry(s), what) }))), held(ok(both.solve())), 1e-9, what);
  }
});

test('two chambers with a pulse each: joined while sealed they hold both doses, whatever is edited after; joined while open to a bath they hold the bath\'s, sealed again', () => {
  const L = 1e-6, at = (k, h) => ({ x: [0, (k + 0.32) * L, (k + 0.5) * L, (k + 0.68) * L, 2 * L], values: [1, 1, h, 1, 1] }), shut = { 'K+': 'blocked', 'Cl-': 'blocked' }, pass = { 'K+': 'equilibrium', 'Cl-': 'equilibrium' };
  const neck = (f) => ({ area: { x: [0, 0.4, 0.5, 0.6, 1].map((x) => x * 2 * L), values: [1, 1, f, 1, 1].map((v) => v * 1e-12) } }), join = { 'interfaces/a|b/species': pass };
  const dev = compile({ T: 300, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { w: { epsr: 78, species: { 'K+': ion(1e-9), 'Cl-': ion(1e-9) } } }, regions: ['a', 'b'].map((name, k) => ({ name, material: 'w', length: L, c0: { 'K+': at(k, 11 + 9 * k), 'Cl-': at(k, 11 + 9 * k) } })),
    interfaces: { 'a|b': { dipole: 0, species: shut } }, contacts: { left: plate(0), right: plate(0) }, geometry: neck(1), grid: { hmin: L / 13, hmax: L / 13, ratio: 1, minCells: 13 } });
  const go = (edits) => { let d = dev, s = ok(dev.solve()); for (const e of edits) { d = d.edit(e); s = ok(d.solve({ from: ok(d.carry(s)) })); } return s; }, K = (r) => r.amounts.filter((a) => a.label.startsWith('K+')).reduce((v, a) => v + a.amount, 0);
  same(K(go([{ geometry: neck(0.25) }, join, { geometry: neck(4) }, { geometry: neck(1) }])), K(ok(dev.solve())), 1e-9, 'both doses');
  const c = (1 + 0.18 * 10 + 1 + 0.18 * 19) / 2; // (the mean of both, where a guess would take it for the recipe's)
  const s = go([{ 'contacts/left': bath({ 'K+': c, 'Cl-': c }, { reference: 'phi', V: 0 }) }, join, { 'contacts/left': plate(0) }, { geometry: neck(4) }]); for (const v of s.c['K+']) if (Number.isFinite(v)) same(v, c, 1e-6, 'the bath\'s');
});

test('a narrowed pore where 2 A = B is switched on, and its width put back: A + 2B is what it was, on cells that see the pulses whole and on cells that don\'t', () => {
  const L = 1e-6, pulse = { x: [0, 0.32 * L, 0.5 * L, 0.68 * L, L], values: [1, 1, 11, 1, 1] }, neck = (f) => ({ area: { x: [0, 0.4, 0.5, 0.6, 1].map((x) => x * L), values: [1, 1, f, 1, 1].map((v) => v * 1e-12) } });
  for (const n of [13, 50]) {
    const dev = compile({ T: 300, species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }], materials: { w: { epsr: 78, species: { A: ion(1e-9), B: ion(1e-9) } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { A: pulse, B: pulse } }], contacts: { left: plate(0), right: plate(0) }, geometry: neck(1), grid: { hmin: L / n, hmax: L / n, ratio: 1, minCells: n } });
    let d = dev, s = ok(dev.solve()); const dose = (r) => node(r, 'A') + 2 * node(r, 'B'), was = dose(s);
    for (const e of [{ geometry: neck(0.25) }, { bulkReactions: [{ equation: '2 A = B', kf: { w: 1000 } }] }, { geometry: neck(1) }]) { d = d.edit(e); s = ok(d.solve({ from: ok(d.carry(s)) })); }
    assert.ok(Math.abs(node(s, 'A') / 1000 * (node(s, 'A') / 1000) / (node(s, 'B') / 1000) - 1) < 1e-6, 'the reaction at rest'); same(dose(s), was, 1e-9, `${n} cells`);
  }
});
