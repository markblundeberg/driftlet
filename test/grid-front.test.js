// A front still inside a surface's first cell, where the grid can't show how steep it is (conditions.js trapped):
// said while the flux is off, against Cottrell's and Sand's laws, and not said once it isn't.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { aqueous, bath, check, half, metal as silver, ohmic } from '../src/kit.js';
import { FARADAY as F, GAS_CONSTANT as R } from '../src/constants.js';
import { feSpecies, metal } from './electrode-fixtures.js';

const T = 298.15, D = 1e-9, L = 1e-3;
const mu = (c) => ({ type: 'equilibrium', mu: R * T * Math.log(c) });
// a neutral solute, 1 mol/m³, held at c at one end (sealed at the other)
function film(c, { side = 'left', grid, geometry, species = ['X'], other, bulkReactions } = {}) {
  const at = Object.fromEntries(species.map((s, k) => [s, mu(k ? 1.5 : c)]));
  return compile({ T, species: species.map((name) => ({ name, z: 0, cRef: 1 })), geometry, grid, bulkReactions,
    materials: { w: { epsr: 0, species: Object.fromEntries(species.map((s) => [s, { D, mu0: 0 }])) } },
    regions: [{ name: 'w', material: 'w', length: L, c0: Object.fromEntries(species.map((s, k) => [s, k ? 1e-6 : 1])) }],
    contacts: { [side]: { species: at }, ...(other && { [side === 'left' ? 'right' : 'left']: { species: at } }) } });
}
const fronts = (r) => { assert.ok(r.ok, r.reason); return r.warnings.filter((w) => w.code === 'grid.front'); };

test('after a concentration step it speaks while the current is off against Cottrell, and stops as the error does', () => {
  for (const [side, sign] of [['left', 1], ['right', 1]]) for (const grid of [undefined, { hmin: 2e-7, hmax: 2e-5, ratio: 1.2 }]) {
    const dev = film(1e-6, { side, grid });
    let r, spoke = 0, silent = 0;
    for (const to of [1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 1]) {
      r = dev.advance({ ...(r && { from: r }), to });
      const [w, ...rest] = fronts(r), low = 1 - (Math.abs(r.terminals[side].supply.X) * sign) / Math.sqrt(D / (Math.PI * to));
      assert.equal(rest.length, 0);
      assert.equal(w !== undefined, low > 0.06, `${side}, ${to} s: ${(100 * low).toFixed(1)}% low, ${w?.message ?? 'nothing said'}`);
      if (w) { spoke++; assert.equal(w.side, side); assert.equal(w.species, 'X'); assert.match(w.detail, /X's front is still inside the first cell at .*region 'w'.*hmin/); } else silent++;
      const grid_ = check(r).items.find((q) => q.name === 'grid');
      assert.equal(grid_.ok, w ? false : null, grid_.summary);
    }
    assert.ok(spoke >= 2 && silent >= 3, `${spoke} ${silent}`);
  }
});

test('an electrode after a voltage step, and after a step of its current, beside cells ten times shorter: each said while it is off', () => {
  const c = 1, sp = { D, mu0: 0 }, face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e2, alpha: 0.5 }] };
  const metalContact = ohmic({ carriers: ['e-'], V: 0 });
  const [coarse, fine] = [1, 0.1].map((f) => compile({ T, species: feSpecies(),
    materials: { water: { epsr: 0, species: { 'Fe3+': sp, 'Fe2+': sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal() },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-4, c0: { 'Fe3+': c, 'Fe2+': c, 'Na+': 1000, 'Cl-': 1005 } }, { name: 'Pt2', material: 'Pt', length: 1e-6 }],
    interfaces: { 'Pt|water': face, 'water|Pt2': face }, contacts: { left: metalContact, right: metalContact }, grid: { hmin: f * 5e-7, hmax: 2e-6, ratio: 1.1 } }));
  const rest = [coarse.solve(), fine.solve()];
  for (const t of [1e-5, 1e-4, 1e-2]) {
    // (a small step's current is as far off as a large one's: the whole of it is the signal)
    for (const V of [0.6, -1e-3]) {
      const step = [coarse, fine].map((d, k) => d.advance({ from: rest[k], by: t, V: { left: V } })), [i, ref] = step.map((r) => r.terminals.left.current), low = 1 - i / ref;
      assert.equal(fronts(step[1]).length, 0);
      assert.equal(fronts(step[0]).length, Math.abs(low) > 0.06 ? 2 : 0, `${V} V, ${t} s: the current ${(100 * low).toFixed(1)}% low`);
    }
    // (the voltage a current held from here takes, through the concentrations at the electrodes)
    const I = 0.3 * F * c * Math.sqrt(D / t), held = [coarse, fine].map((d, k) => d.advance({ from: rest[k], by: t, I: { left: I } })), short = 1 - held[0].terminals.left.V / held[1].terminals.left.V;
    assert.equal(fronts(held[0]).length, short > 0.1 ? 2 : 0, `${t} s at a held current: the voltage ${(100 * short).toFixed(1)}% low`);
    assert.equal(fronts(held[1]).length, 0);
  }
});

test('not said: at a steady state, at rest, at a flux\'s turning point, or for a trace beside a main flux; said however small the step', () => {
  assert.deepEqual(fronts(film(1e-6, { other: true }).solve({})), []);
  assert.deepEqual(fronts(film(1).advance({ to: 1e-5 })), []);
  for (const c of [0.5, 0.97, 1.001, 1 - 1e-5]) assert.equal(fronts(film(c).advance({ to: 1e-5 })).length, 1, `to ${c}`);
  // two species stepping together: one warning a surface
  assert.equal(fronts(film(1e-6, { species: ['X', 'Y'] }).advance({ to: 1e-5 })).length, 1);
  // X diffusing steadily through the film, and a trace of Y, a thousandth of its flux, stepping at its inlet
  const both = (y) => compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }, { name: 'Y', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { X: { D, mu0: 0 }, Y: { D, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: L, c0: { X: { x: [0, L], values: [1, 1e-6] }, Y: 1e-12 } }],
    contacts: { left: { species: { X: mu(1), Y: mu(y) } }, right: { species: { X: mu(1e-6), Y: mu(1e-12) } } } });
  assert.deepEqual(fronts(both(1e-5).advance({ to: 1e-5 })), []);
  assert.equal(fronts(both(1e-1).advance({ to: 1e-5 })).length, 1, 'and as a main flux it is said');
  // X made evenly between two held ends, on two cells: the fluxes either side of the middle node run apart, a
  // turning point and not a front (exact on any grid)
  const lit = (right) => compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { X: { D, mu0: 0 } } } }, regions: [{ name: 'w', material: 'w', length: L, c0: { X: 1 } }],
    contacts: { left: { species: { X: mu(1) } }, ...(right && { right: { species: { X: mu(1) } } }) }, grid: { hmin: L / 2, hmax: L / 2, minCells: 2 }, light: { lamp: { material: 'w', makes: 'X', rate: 1e-2 } } });
  const turning = lit(true).advance({ to: 1e3 });
  assert.equal(turning.x.length, 3);
  assert.deepEqual(fronts(turning), []);
  // and with its right end sealed, two thirds of the left's flux is made in the next box: at rest that is the steady
  // estimate's to judge (grid.error)
  assert.deepEqual(fronts(lit(false).solve()), []);
});

test('a pore just after a voltage step reads current low and passed charge high. The warning names the instant and leaves the sign open', () => {
  const h = 1e-6, salt = 1000, C = 4e7, ion = { D: 5e-11, mu0: 0 }, ions = { 'Na+': salt, 'Cl-': salt };
  const dev = compile({ T, species: [{ name: 'Na+', z: 1, cRef: salt }, { name: 'Cl-', z: -1, cRef: salt }],
    materials: { w: { epsr: 0, species: { 'Na+': ion, 'Cl-': ion } } }, regions: [{ name: 'pore', material: 'w', length: 32 * h, c0: ions }],
    ports: { wall: { region: 'pore', V: 0, area: 4e8, capacitance: { C: 0.1, zeroCharge: 0 } } },
    contacts: { left: bath(ions, { reference: 'phi', V: 0 }) }, grid: { hmin: h, hmax: h } });
  // The long pore's linear response, with the ions' chemical drop in series. The mouth's half-box charges instantly.
  const t = 2.5e-5, U = 0.05, k = 2 * F ** 2 * ion.D * salt / (R * T), Ceff = C / (1 + ion.D * C / k);
  const I = U * Math.sqrt(k * Ceff / (Math.PI * t));
  const r = dev.advance({ from: dev.solve(), by: t, V: { wall: U }, record: { times: [t] } }), [w] = fronts(r);
  assert.ok(r.terminals.wall.current < 0.8 * I);
  assert.ok(r.trace.total.wall > 1.2 * (2 * t * I));
  assert.ok(w && !w.note);
  assert.match(w.message, /2\.5e-5 s/);
  assert.doesNotMatch(w.message, /too small|too large|all of it/);
});

test('two liquids just joined: the flux through the join, half of exact while the front is in the first cells, is said; right, it isn\'t', () => {
  const joined = (b, grid) => compile({ T, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { X: { D, mu0: 0 } } } }, grid, regions: ['a', 'b'].map((name, k) => ({ name, material: 'w', length: L, c0: { X: k ? b : 2 } })) });
  const off = (r, by) => r.interfaces['a|b'].flux.X / (0.5 * Math.sqrt(D / (Math.PI * by))) - 1;
  for (const by of [1e-5, 1e-4]) {
    const dev = joined(1), r = dev.advance({ by }), [w, more] = fronts(r);
    assert.ok(off(r, by) < -0.4 && w && !more, `${by} s`);
    assert.deepEqual(Object.keys(w.regrid.regions), ['a', 'b']);
    const mended = dev.regrid(w.regrid).advance({ by });
    assert.ok(Math.abs(off(mended, by)) < 0.05 || fronts(mended).length, `${off(mended, by)}`);
  }
  for (const by of [1e-3, 1, 1000]) assert.deepEqual(fronts(joined(1).advance({ by })), [], `${by} s`);
  assert.deepEqual(fronts(joined(2).advance({ by: 1e-5 })), [], 'the same liquid twice');
});

test('a little more salt beside a film, carrying no current, is said; what a steady light makes and lets out is not', () => {
  const D = 1e-9, names = ['K+', 'Cl-'], salt = (c) => Object.fromEntries(names.map((n) => [n, c]));
  const film = compile({ T: 300, species: names.map((name) => ({ name, z: name === 'K+' ? 1 : -1, cRef: 100 })), materials: { w: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { D, mu0: 0 }])) } },
    regions: [{ name: 'w', material: 'w', length: 1e-3, c0: salt(100) }], contacts: { left: bath(salt(101), { reference: 'phi', V: 0 }) } });
  for (const by of [1e-5, 10]) {
    const r = film.advance({ by }), off = r.terminals.left.supply['K+'] / Math.sqrt(D / (Math.PI * by)) - 1;
    assert.equal(r.warnings.some((w) => w.code === 'grid.front'), Math.abs(off) > 0.08, `${by} s: off ${off}`);
  }
  for (const light of [{ rate: 1e-5 }, { flux: 1e-6, alpha: 1e6 }]) {
    const lit = compile({ T: 300, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { X: { D, mu0: 0 } } } }, regions: [{ name: 'w', material: 'w', length: 1e-3, c0: { X: 1 } }],
      contacts: { left: { species: { X: { type: 'equilibrium', mu: 0 } } } }, light: { lamp: { material: 'w', makes: 'X', ...light } } });
    assert.deepEqual(lit.advance({ from: lit.solve(), by: 1 }).warnings.map((w) => w.code), []);
  }
  // just switched on, it fills the box past the end while little of it leaves: 2G√(Dt/π), for nine times that on the default cells
  // (at 1.4 what the step drives out is just what the light makes in the box past the end)
  for (const c0 of [1, 1.1, 1.4]) {
    const lit = compile({ T: 300, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { X: { D, mu0: 0 } } } }, regions: [{ name: 'w', material: 'w', length: 1e-4, c0: { X: c0 } }], grid: { hmin: 2e-6, hmax: 2e-6 },
      contacts: { left: { species: { X: { type: 'equilibrium', mu: 0 } } } }, light: { lamp: { material: 'w', makes: 'X', rate: 100 } } });
    const r = lit.advance({ by: 1e-5 }), exact = (c0 - 1) * Math.sqrt(D / (Math.PI * 1e-5)) + 200 * Math.sqrt((D * 1e-5) / Math.PI);
    assert.ok(Math.abs(-r.terminals.left.supply.X / exact - 1) > 0.7);
    assert.deepEqual(r.warnings.map((w) => w.code), ['grid.front']);
  }
  // water whose H⁺ and OH⁻ are written a little off its own product: it makes them, and they leave in pairs
  const c = { 'Na+': 100, 'Cl-': 100, 'H+': 1e-4, 'OH-': 1.02e-4 };
  const water = compile({ T: 298.15, grid: { hmin: 1e-6, hmax: 5e-6 }, library: [aqueous(Object.keys(c))], regions: [{ name: 'w', material: 'water', length: 1e-4, c0: c }], contacts: { left: bath(c, { reference: 'phi', V: 0 }) },
    bulkReactions: [{ equation: 'H+ + OH- = H2O(l)', kf: { water: 1.4e8 }, fixed: { 'H2O(l)': -237140 } }] });
  for (const by of [1e-3, 1]) assert.deepEqual(water.advance({ from: water.solve(), by }).warnings.map((w) => w.code), []);
});

test('a little silver plated from 10 µM: 1 mV or 100, its first 10 µs are said, and the warning\'s grids come to the closed form', () => {
  const T0 = 298.15, U = R * T0 / F, c = 0.01, ions = { 'Ag+': c, 'K+': 1000, 'NO3-': 1000 + c }, E0 = 0.7992, rest = E0 + U * Math.log(c / 1000), t = 1e-5;
  const dev = compile({ T: T0, library: [silver('Ag'), aqueous(Object.keys(ions), { epsr: 0, T: T0 })],
    regions: [{ name: 'Ag', material: 'Ag', length: 1e-7 }, { name: 'sol', material: 'water', length: 1e-3, c0: ions }],
    interfaces: { 'Ag|sol': { phi: 'uncharged', reactions: [{ ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0: 2.5, alpha: 0.26 }] } },
    contacts: { left: ohmic({ V: rest, carriers: ['e-'] }), right: bath(ions, { reference: 'phi', V: 0 }) } });
  const E = dev.solve({ I: { left: 0 } }).terminals.left.V, Dag = dev.definition.materials.water.species['Ag+'].D;
  for (const v of [-1e-3, -1e-2, 2e-3]) {
    // j = k c (1 − e^{v/U}) e^{x²} erfc(x), x = k √(t/D)
    const k = 2.5e-3 * Math.exp(-0.26 * (E + v - E0) / U), x = k * Math.sqrt(t / Dag);
    let erfcx = 0;
    for (let i = 0; i < 4000; i++) { const u = (i + 0.5) * 0.005; erfcx += (2 / Math.sqrt(Math.PI)) * Math.exp(-u * u - 2 * x * u) * 0.005; }
    const want = -F * k * c * -Math.expm1(v / U) * erfcx;
    let d = dev, r, rounds = 0;
    for (; rounds < 5; rounds++) {
      r = d.advance({ from: d.solve({ V: { left: E } }), by: t, V: { left: E + v } });
      const off = r.terminals.left.current / want - 1, [w] = fronts(r);
      if (!rounds) assert.ok(off > 1 && w, `${v} V: ${off}`);
      if (!w) { assert.ok(Math.abs(off) < 0.03, `${v} V, after ${rounds} grids: ${off}`); break; }
      d = d.regrid(w.regrid);
    }
    assert.ok(rounds > 0 && rounds < 4, `${rounds} grids`);
  }
});

test('an insertion film 1 mV off its voltage: the Li⁺ that enters its first cell, five times too much at 10 µs, is said', () => {
  const cMax = 25000, E0 = 2.8, start = 0.01 * cMax;
  const film = (grid) => compile({ T, species: [{ name: 'e-', z: -1, cRef: cMax }, { name: 'Li+', z: 1, cRef: cMax }],
    materials: { WO3: { epsr: 0, species: { 'e-': { D: 1e-11, mu0: 0 }, 'Li+': { D: 1e-16, mu0: -E0 * F } }, statistics: [{ type: 'redlich-kister', species: ['Li+'], cMax, A: [-F / 2] }, { type: 'lattice', species: ['e-'], cMax }] } },
    regions: [{ name: 'film', material: 'WO3', length: 3e-7, c0: { 'Li+': start, 'e-': start } }],
    contacts: { left: ohmic({ carriers: ['e-'], V: 3, phi: 'uncharged' }), right: { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium', 'e-': 'blocked' }, phi: 'uncharged' } }, grid });
  const run = (dev) => dev.advance({ from: dev.solve(), by: 1e-5, V: { left: 3.001 } }), coarse = run(film({ hmin: 1e-9, hmax: 6e-9 })), fine = run(film({ hmin: 1e-11, hmax: 6e-9 }));
  assert.ok(coarse.terminals.left.current / fine.terminals.left.current > 3, `${coarse.terminals.left.current} for ${fine.terminals.left.current}`);
  assert.deepEqual(fronts(coarse).map((w) => [w.species, w.side]), [['Li+', 'right']]);
  assert.deepEqual(fronts(fine), []);
});
