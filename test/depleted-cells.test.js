// A neutral salt that runs out inside a grid cell (src/conditions.js, grid.depleted): what passes reads too large, and the
// warning says by how much. Truth by the closed form of a binary salt's current (its co-ion blocked), which no grid
// enters, and by fine grids for a membrane and a mixture. Then what must stay quiet, and the refusals at the limit.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, EPS0, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, half, metal, ohmic } from '../src/kit.js';
import { rng, hash } from '../bench/families.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY;
const ok = (r) => { assert.ok(r.ok, r.reason); return r; };
const said = (r) => r.warnings.find((w) => w.code === 'grid.depleted');
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} against ${b}`);

// a salt M X beside an electrode reversible to M at the left, a stirred bath at the right: past rest by −V, its current is
// limit·(1 − exp(−V/(V_T·(1/z + 1/|z'|)))), limit = z·F·D·(1 + z/|z'|)·c/L
const salt = ({ z = 1, zx = -1, D = 1e-9, Dx = 2e-9, L = 20e-6, c = 10, grid, geometry } = {}) => {
  const bulk = { M: c, X: (-c * z) / zx };
  const dev = compile({ T, species: [{ name: 'M', z, cRef: 1000 }, { name: 'X', z: zx, cRef: 1000 }], ...(geometry && { geometry }), materials: { water: { epsr: 0, species: { M: { D, mu0: 0 }, X: { D: Dx, mu0: 0 } } } },
    regions: [{ name: 'layer', material: 'water', length: L, c0: bulk }], contacts: { left: { V: 0, terminal: 'M', species: { M: 'equilibrium', X: 'blocked' }, phi: 'bulk' }, right: bath(bulk, { reference: 'phi', V: 0 }) }, ...(grid && { grid }) });
  const rest = ok(dev.solve({ I: { left: 0 } })), V0 = rest.terminals.left.V, limit = (z * FARADAY * D * (1 + z / -zx) * c) / (geometry ? (1 / geometry.r0 - 1 / (geometry.r0 + L)) / (4 * Math.PI) : L);
  return { dev, rest, limit, at: (V) => ({ V: { left: V0 - V } }), exact: (V) => limit * (1 - Math.exp(-V / (VT * (1 / z + 1 / -zx)))) };
};

test('random salts past their limiting current, on 8 cells to the default grid: a current over 2% off is warned of, by its size to a twentieth of it, and one warned of is off', () => {
  const r = rng(hash('depleted cells')), seen = { off: 0, quiet: 0 };
  for (let k = 0; k < 40; k++) {
    const [z, zx] = r.pick([[1, -1], [2, -1], [1, -2], [2, -2], [3, -1]]), n = r.pick([8, 12, 20, 40, 100, 0]);
    const { dev, rest, at, exact } = salt({ z, zx, D: r.log(-11, -8), Dx: r.log(-11, -8), L: r.log(-6, -3), c: r.log(-1, 3), grid: n ? { minCells: n } : undefined });
    let s = rest;
    for (const V of [0.05, 0.2, 0.5, 1, 3]) {
      s = ok(dev.solve({ from: s, ...at(V) }));
      const off = -s.terminals.left.current / exact(V) - 1, w = said(s), what = `${z}:${zx}, ${n || 'default'} cells, ${V} V: ${off}`;
      if (w) { seen.off++; assert.ok(off > 0.0099, what); near(w.error, off, 0.05 * off, what); near(w.severity, off / (1 + off), 1e-3 + 0.05 * off, what); } else { seen.quiet++; assert.ok(Math.abs(off) < 0.02, what); }
      if (!n) assert.equal(w, undefined, what);
    }
  }
  assert.ok(seen.off >= 70 && seen.quiet >= 70, JSON.stringify(seen));
});

test('its advice ends the creep: the same voltage on the cells it asks for is at the limit, and quiet', () => {
  const coarse = { hmin: 2e-6, hmax: 2e-6 }, first = salt({ grid: coarse }), r = ok(first.dev.solve({ from: first.rest, ...first.at(1) })), w = said(r);
  assert.ok(-r.terminals.left.current > 1.1 * first.limit, 'the plateau creeps');
  assert.deepEqual(w.species, ['M', 'X']);
  const next = salt({ grid: { ...coarse, hmin: Number(/hmin: ([\d.e-]+)/.exec(w.fix)[1]) } }), s = ok(next.dev.solve({ from: next.rest, ...next.at(1) }));
  near(-s.terminals.left.current / next.limit, 1, 0.01, 'at the limit');
  assert.equal(said(s), undefined);
});

test('a spherical electrode, its resistance nearly all in the first cells, creeps the more, and is sized as well', () => {
  for (const [r0, n, over] of [[5e-6, 10, 0.5], [5e-6, 40, 0.1], [5e-5, 10, 0.15]]) {
    const { dev, rest, at, exact } = salt({ geometry: { type: 'spherical', r0 }, grid: { minCells: n } }), r = ok(dev.solve({ from: ok(dev.solve({ from: rest, ...at(0.3) })), ...at(1) })), off = -r.terminals.left.current / exact(1) - 1;
    assert.ok(off > over, `${off}`);
    near(said(r).error, off, 0.02 * off, `r0 ${r0}, ${n} cells`);
  }
});

test('desalination: an ion-exchange membrane between two waters passes its limiting current by as much as is said, and a battery\'s electrolyte', () => {
  const c = 10, X = 1500, b = { 'Na+': c, 'Cl-': c }, water = aqueous(['Na+', 'Cl-'], { epsr: 0 });
  const cell = (grid) => compile({ T, library: [water], materials: { cem: { epsr: 0, species: { 'Na+': { D: 1.33e-10, mu0: 0 }, 'Cl-': { D: 2e-10, mu0: 0 } } } },
    regions: [['feed', 'water'], ['cem', 'cem'], ['out', 'water']].map(([name, material]) => ({ name, material, length: 1e-4, ...(name === 'cem' && { fixedCharge: -X * FARADAY, c0: { 'Na+': 1.001 * X, 'Cl-': 1e-3 * X } }), grid: grid ?? undefined })),
    contacts: { left: bath(b, { reference: 'phi', V: 0 }), right: bath(b, { reference: 'phi', V: 0 }) } });
  const limit = (2 * FARADAY * water.materials.water.species['Na+'].D * c) / 1e-4, run = (grid) => { const dev = cell(grid); let s = ok(dev.solve()); for (const V of [0.1, 0.3, 1]) s = ok(dev.solve({ from: s, V: { left: V } })); return s; };
  const coarse = run({ minCells: 12 }), fine = run({ hmin: 1e-9, hmax: 2e-6 }), off = coarse.terminals.left.current / fine.terminals.left.current - 1;
  near(fine.terminals.left.current / limit, 1, 0.02, 'the closed form, the membrane leaking a little');
  assert.ok(off > 0.08);
  near(said(coarse).error, off, 0.02 * off, 'said');
  assert.equal(said(fine), undefined);
  // a closed cell, 4F·D₊·c₀/L: each end's salt is the other's
  const el = { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium', 'PF6-': 'blocked' }, phi: 'bulk' }, J = (4 * FARADAY * 4e-11 * 1000) / 1e-4;
  for (const h of [1e-5, 5e-6]) {
    const dev = compile({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'PF6-', z: -1, cRef: 1000 }], materials: { liquid: { epsr: 0, species: { 'Li+': { D: 4e-11, mu0: 0 }, 'PF6-': { D: 8e-11, mu0: 0 } } } }, regions: [{ name: 'cell', material: 'liquid', length: 1e-4, c0: { 'PF6-': 1000 } }], contacts: { left: el, right: el }, grid: { hmin: h, hmax: h } });
    const s = ok(dev.solve({ from: ok(dev.solve({ from: ok(dev.solve()), V: { right: 0.2 } })), V: { right: 1 } })), by = s.terminals.right.current / J - 1;
    near(said(s).error, by, 0.15 * by, `${h} m cells`);
  }
});

test('quiet where the flux law is right: supporting salt, a drop with no gradient, a membrane and a porous electrode at equilibrium, whichever way an ion that can\'t move is written', () => {
  // Fe³⁺ a hundredth of the salt, on ten cells: flat at its limit
  const bulk = { 'K+': 500, 'Cl-': 535, 'Fe3+': 5, 'Fe2+': 10 }, dev = compile({ T, library: [aqueous(Object.keys(bulk), { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 20e-6, c0: bulk }],
    interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: bath(bulk, { reference: 'phi', V: 0 }) }, grid: { hmin: 2e-6, hmax: 2e-6 } });
  const rest = ok(dev.solve({ I: { left: 0 } }));
  for (const V of [0.5, 2]) assert.equal(said(ok(dev.solve({ from: rest, V: { left: rest.terminals.left.V - V } }))), undefined, `${V} V`);
  // 20 V down a uniform solution, 80 RT a cell
  const u = { 'K+': 10, 'Cl-': 10 }, bar = compile({ T, library: [aqueous(Object.keys(u), { epsr: 0 })], regions: [{ name: 'bar', material: 'water', length: 1e-3, c0: u }], contacts: { left: bath(u, { reference: 'phi', V: 0 }), right: bath(u, { reference: 'phi', V: 0 }) }, grid: { minCells: 10 } });
  assert.equal(said(ok(bar.solve({ V: { left: 20 } }))), undefined);
  // a fixed charge that rises and falls within the region, at rest and a millivolt from it: the ions follow it, most of its step in one cell
  const X = { x: [0, 4e-5, 4.5e-5, 5.5e-5, 6e-5, 1e-4], values: [0, 0, -300, -300, 0, 0].map((x) => x * FARADAY) }, gel = compile({ T, library: [aqueous(Object.keys(u), { epsr: 0 })], regions: [{ name: 'gel', material: 'water', length: 1e-4, fixedCharge: X, c0: u }], contacts: { left: bath(u, { reference: 'phi', V: 0 }), right: bath(u, { reference: 'phi', V: 0 }) }, grid: { minCells: 20 } });
  for (const V of [0, 1e-3]) assert.equal(said(ok(gel.solve({ V: { left: V } }))), undefined, `${V} V across the gel`);
  // ions adsorbed at the region's edge aren't in its salt: a membrane passing a little current past them
  const thin = { 'Na+': 10, 'Cl-': 10 }, skin = compile({ T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { salt: { epsr: 0, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 1e-9, mu0: 0 } } } }, regions: ['a', 'b'].map((name) => ({ name, material: 'salt', length: 1e-6, c0: thin })),
    interfaces: { 'a|b': { capacitance: { C: 0.2 }, diffuse: { epsr: 78.3 }, inner: { right: { C: 0.8, adsorbates: { 'Cl-': { mu0: -6000, sites: 1e-6, k: 1 } } } }, species: { 'Na+': { type: 'conductance', G: 50 }, 'Cl-': 'blocked' } } }, contacts: { left: bath(thin, { reference: 'phi', V: 0 }), right: bath(thin, { reference: 'phi', V: 0.1 }) }, grid: { hmin: 5e-8, hmax: 1e-7 } });
  assert.equal(said(ok(skin.solve())), undefined);
  // a third ion that can't move, D 0 or 1e-40, is the same device, and a salt beside it runs out as one
  const [still, slow] = [0, 1e-40].map((D) => { const d = compile({ T, species: [{ name: 'M', z: 1, cRef: 1000 }, { name: 'X', z: -1, cRef: 1000 }, { name: 'P', z: -1, cRef: 1000 }], materials: { water: { epsr: 0, species: { M: { D: 1e-9, mu0: 0 }, X: { D: 2e-9, mu0: 0 }, P: { D, mu0: 0 } } } },
    regions: [{ name: 'layer', material: 'water', length: 2e-5, c0: { M: 10.1, X: 10, P: 0.1 } }], contacts: { left: { V: 0, terminal: 'M', species: { M: 'equilibrium', X: 'blocked', P: 'blocked' }, phi: 'bulk' }, right: { ...bath({ M: 10.1, X: 10, P: 0.1 }, { reference: 'phi', V: 0 }) } }, grid: { minCells: 10 } }); return said(ok(d.advance({ from: ok(d.advance({ by: 1e-6, promise: false })), by: 5, V: { left: -1 }, promise: false }))); });
  assert.ok(still && slow);
  near(slow.error / still.error, 1, 1e-6, 'D 1e-40 against D 0');
});

test('a run is judged too: a current past the limit held on coarse cells meets no Sand\'s time, and says why', () => {
  const { dev, rest, limit } = salt({ grid: { hmin: 2e-6, hmax: 2e-6 } }), I = { left: -1.1 * limit };
  const r = ok(dev.advance({ from: rest, by: 5, I }));
  near(said(r).error, 0.1, 0.002, 'what it passes over the limit');
  const fine = salt({ grid: { hmin: 2e-8, hmax: 1e-6 } }), x = fine.dev.advance({ from: fine.rest, by: 5, I });
  assert.equal(x.code, 'limit.depleted', x.reason);
});

test('a sealed salt approaching Sand time warns of the voltage lost before the first cell halves', () => {
  const L = 1e-4, D = 4e-11, J = 300, g = J / (2 * FARADAY * D), el = { V: 0, terminal: 'P', phi: 'bulk', species: { P: 'equilibrium', X: 'blocked' } };
  const dev = compile({ T, species: [{ name: 'P', z: 1, cRef: 1000 }, { name: 'X', z: -1, cRef: 1000 }],
    materials: { m: { epsr: 0, species: { P: { D, mu0: 0 }, X: { D: 2 * D, mu0: 0 } } } },
    regions: [{ name: 'cell', material: 'm', length: L, c0: { X: 1000 } }], contacts: { left: el, right: el }, grid: { hmin: 3e-7, hmax: 3e-6 } });
  // Fixed end slopes g. Odd cosine modes cancel the steady line at rest. Integrate dx/c on x = L s².
  const exact = (t) => {
    const modes = Array.from({ length: 8 }, (_, i) => (2 * i + 1) * Math.PI);
    const c = (x) => 1000 + g * L * (x - 0.5) + modes.reduce((a, k) => a + 4 * g * L * Math.exp(-k * k * (4 * D / 3) * t / (L * L)) / (k * k) * Math.cos(k * x), 0);
    let sum = 0;
    for (let i = 0; i < 1024; i++) { const s = (i + 0.5) / 1024; sum += 2 * s / c(s * s); }
    return VT * (4 * Math.log(c(1) / c(0)) + 2 * g * L * sum / 1024) / 3;
  };
  const warning = (r) => r.warnings.find((w) => w.code === 'grid.salt-end'), volts = (r) => Math.abs(r.terminals.right.V - r.terminals.left.V);
  let r = ok(dev.solve());
  for (let i = 1; i <= 97; i++) {
    r = ok(dev.advance({ from: r, by: 0.1, I: { right: J }, promise: false }));
    const w = warning(r);
    if (i < 94) { assert.equal(w, undefined); continue; }
    const off = exact(i / 10) - volts(r);
    assert.ok(w && w.node === 0 && off > 0.005, `${i / 10} s, ${off} V`);
    near(w.voltageError, off, 0.2 * off, w.message);
    if (i === 96) assert.ok(2 * r.c.P[0] > r.c.P[1]);
  }
  const fine = dev.regrid(warning(r).regrid), run = (d, I) => ok(d.advance({ from: ok(d.solve()), by: 9.6, I, promise: false }));
  const fixed = run(fine, { right: J }), reversed = run(dev, { left: J });
  assert.equal(warning(fixed), undefined);
  near(volts(fixed), exact(9.6), 0.002, 'replayed on the recommended grid');
  assert.equal(warning(reversed).node, reversed.x.length - 1);
  assert.equal(warning(ok(dev.advance({ from: reversed, by: 1e-5, I: { left: 0 }, promise: false }))), undefined);
});


test('a refusal\'s limiting current is the solution\'s on any grid', () => {
  for (const grid of [{ hmin: 2e-6, hmax: 2e-6 }, { minCells: 8 }, undefined]) {
    const { dev, rest, limit } = salt({ grid }), I = { left: -2 * limit };
    for (const x of [dev.solve({ from: rest, I }), dev.advance({ from: rest, by: 5, I })]) {
      assert.equal(x.code, 'limit.depleted', x.reason);
      near(-Number(/[aA]bout (-[\d.]+) A/.exec(x.reason)[1]) / limit, 1, 0.005, `${JSON.stringify(grid)}: ${x.reason}`);
    }
  }
});

test('an analytic double layer whose salt has run out says so, with the current, and never asks for a coarser cell', () => {
  const bulk = { 'Ag+': 10, 'NO3-': 10 }, water = aqueous(Object.keys(bulk), { epsr: 0 }), limit = (2 * FARADAY * water.materials.water.species['Ag+'].D * 10) / 20e-6;
  const device = (grid) => compile({ T, library: [water, metal('Ag')], regions: [{ name: 'Ag', material: 'Ag', length: 1e-6 }, { name: 'layer', material: 'water', length: 20e-6, c0: bulk }],
    interfaces: { 'Ag|layer': { capacitance: { C: 0.2, zeroCharge: 0.1 }, diffuse: { epsr: 78.4 }, reactions: [{ ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0: 1e-2 }] } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.68 }), right: bath(bulk, { reference: 'phi', V: 0 }) }, grid });
  for (const grid of [{ hmin: 0.1e-6, hmax: 1e-6 }, { hmin: 3.4e-6, hmax: 3.4e-6, minCells: 5 }]) {
    const dev = device(grid), rest = ok(dev.solve({ I: { left: 0 } })), E = rest.terminals.left.V;
    let s = rest;
    for (const V of [0.3, 0.5, 0.7, 0.8]) s = ok(dev.solve({ from: s, V: { left: E - V } }));
    const x = dev.solve({ from: s, V: { left: E - 1.5 } });
    assert.equal(x.code, 'limit.depleted', x.reason);
    assert.match(x.reason, /^The Ag\+ and NO3- at face 'Ag\|layer' have run out/);
    assert.doesNotMatch(x.reason, /hLeft|hmax|minCells/);
    near(Number(/about ([\d.]+) A/.exec(x.reason)[1]) / limit, 1, 0.01, x.reason);
    assert.ok(x.detail.includes('limiting current'));
  }
  // (a layer too thick for its region with nothing flowing is still the layer's own)
  const thin = compile({ ...device({ hmin: 1e-6, hmax: 1e-6 }).definition, regions: [{ name: 'Ag', material: 'Ag', length: 1e-6 }, { name: 'layer', material: 'water', length: 5e-9, c0: bulk }], grid: undefined });
  assert.equal(thin.solve({ V: { left: 0.1 } }).code, 'layer.reach');
});

test('an analytic layer\'s plane past what a solution holds is named with Grahame\'s concentration there', () => {
  const bulk = { 'K+': 100, 'Cl-': 100 }, C = 1;
  const dev = compile({ T, library: [aqueous(Object.keys(bulk), { epsr: 0 }), metal('Au')], regions: [{ name: 'Au', material: 'Au', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-5, c0: bulk }],
    interfaces: { 'Au|water': { capacitance: { C, zeroCharge: 0 }, diffuse: { epsr: 78.4 } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(bulk, { reference: 'phi', V: 0 }) } });
  const at = (V) => ok(dev.solve({ from: ok(dev.solve()), V: { left: V } })), plane = (r) => r.warnings.filter((w) => w.code === 'statistics.concentrated');
  // (0.3 V: 9.8 mol/L, an ordinary layer)
  for (const V of [0.1, 0.3]) assert.deepEqual(plane(at(V)), []);
  for (const V of [0.6, 1]) {
    const r = at(V), [w] = plane(r), q = r.electrodes['Au|water'].charge;
    // the contact theorem: Σc at the plane, less the bulk's, is q²/(2εRT)
    near(w.total / (200 + (q * q) / (2 * 78.4 * EPS0 * GAS_CONSTANT * T)), 1, 1e-6, `${V} V`);
    assert.equal(w.where, "face 'Au|water'");
    assert.ok(w.species['Cl-'] > 0.999 * w.total, 'a positive metal draws the anions');
  }
});

test('an adsorbate\'s mu0 written as an adsorption energy alone is named, with the mu0 meant, which adsorbs', () => {
  const bulk = { 'K+': 100, 'Cl-': 100 }, water = aqueous(Object.keys(bulk), { epsr: 0 }), ion = water.materials.water.species['Cl-'].mu0;
  const run = (mu0) => ok(compile({ T, library: [water, metal('Au')], regions: [{ name: 'Au', material: 'Au', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-4, c0: bulk }],
    interfaces: { 'Au|water': { capacitance: { C: 0.3, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, inner: { right: { C: 0.6, adsorbates: { 'Cl-': { mu0, sites: 1e-6, k: 1e-3 } } } } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0.3 }), right: bath(bulk, { reference: 'phi', V: 0 }) }, grid: { hmin: 1e-6, hmax: 1e-5 } }).solve());
  const wrong = run(-10e3), w = wrong.warnings.find((x) => x.code === 'definition.adsorbate-mu0'), theta = (r) => Object.values(r.interfaces['Au|water'].adsorbates)[0]['Cl-'].theta;
  assert.ok(theta(wrong) < 1e-15);
  const meant = Number(/mu0: (-\d+)/.exec(w.fix)[1]), right = run(meant);
  near(meant, ion - 10e3, 1, 'the mu0 meant');
  assert.ok(theta(right) > 0.5);
  for (const e of [-60e3, -10e3, 0, 20e3]) assert.ok(!run(ion + e).warnings.some((x) => x.code === 'definition.adsorbate-mu0'), `${e}`);
});

test('a concentrated salt at its limit, sealed and against a bath, reads high by the share grid.depleted reports', () => {
  // 1:1, only M passes. Write q = c_M + c_X, u = v_S, v the volume per ion. G′ = (u − v)² q/u + 1/(1 − v q).
  // The current in units F Đ_MS/L is ΔG. A bath fixes q at the rich end. A closed cell fixes ∫q dG / ∫dG.
  const u = 18e-6, v = 10e-6, L = 1e-4, D = 1e-9, m = 2000, a = ((u - v) * (u - v)) / u;
  const G = (q) => (a * q * q) / 2 - Math.log1p(-v * q) / v;
  const H = (q) => (a * q * q * q) / 3 - (Math.log1p(-v * q) + v * q) / (v * v);
  let lo = m, hi = 2 * m;
  for (let k = 0; k < 60; k++) { const q = (lo + hi) / 2; if (H(q) < m * G(q)) lo = q; else hi = q; }
  const el = { V: 0, terminal: 'M', species: { M: 'equilibrium', X: 'blocked', S: 'blocked' }, phi: 'bulk' };
  for (const [n, open] of [[10, false], [20, false], [10, true]]) {
    const dev = compile({ T, species: [{ name: 'M', z: 1, cRef: 1000 }, { name: 'X', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
      materials: { el: { epsr: 0, species: { M: { mu0: 0 }, X: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { M: v, X: v, S: u } }, D: { 'M|S': D, 'X|S': 7e-10, 'M|X': 3e-10 } } } },
      regions: [{ name: 'cell', material: 'el', length: L, c0: { M: 1000, X: 1000 } }], grid: { minCells: n },
      contacts: { left: open ? bath({ M: 1000, X: 1000, S: (1 - v * m) / u }, { reference: 'M', V: 0 }) : el, right: el } });
    let r = ok(dev.solve());
    for (let k = 1; k <= 20; k++) {
      r = ok(dev.solve({ from: r, V: { left: k / 10 } }));
      if (k === 1) assert.equal(said(r), undefined);
    }
    const limit = (FARADAY * D * G(open ? m : lo)) / L, off = r.terminals.left.current / limit - 1, w = said(r);
    assert.ok(off > 0.1 && w, `${n} cells, open ${open}, ${off} over`);
    assert.equal(w.node, n);
    assert.deepEqual(w.species, ['M', 'X']);
    near(w.error, off, 0.05 * off, 'limiting current');
  }
});

test('the same 60% drop in one Maxwell–Stefan cell can put the current either way', () => {
  // Đ_MS/Đ_MX = v_X/u makes the blocked X equation independent of the grid's flux after subtracting
  // (v_X/u) times the solvent's. Both grids therefore have the exact endpoints at this voltage.
  const u = 1e-3, v = 1e-4, D = 1e-10, L = 1e-4;
  for (const b of [1000, 4000]) {
    const a = 0.4 * b, s = (c) => (1 - 2 * v * c) / u, dt = 2 * (b - a) + s(b) - s(a);
    const V = VT * (2 * Math.log(b / a) - 2 * v * dt + (v / u) * (u * dt - Math.log(s(b) / s(a))));
    const exact = (FARADAY * D / L) * ((2 * (u - v) * (u - v) * (b * b - a * a)) / u - Math.log(s(b) / s(a)) / v);
    const dev = compile({ T, species: [{ name: 'M', z: 1, cRef: 1000 }, { name: 'X', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
      materials: { el: { epsr: 0, species: { M: { mu0: 0 }, X: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { M: v, X: v, S: u } }, D: { 'M|S': D, 'X|S': 7e-10, 'M|X': 1e-9 } } } },
      regions: [{ name: 'cell', material: 'el', length: L, c0: { M: b, X: b } }], grid: { minCells: 1 },
      contacts: { left: { V: 0, terminal: 'M', species: { M: 'equilibrium' }, phi: 'bulk' }, right: bath({ M: b, X: b, S: s(b) }, { reference: 'M', V: 0 }) } });
    const r = ok(dev.solve({ from: ok(dev.solve()), V: { right: V } })), off = r.terminals.right.current / exact - 1;
    near(r.c.M[0] / b, 0.4, 1e-10, 'the end ratio');
    if (b === 1000) { assert.ok(off > 0.06); near(said(r).error, off, 1e-10, 'high'); }
    else { assert.ok(off < -0.03); assert.equal(said(r), undefined); }
  }
});
