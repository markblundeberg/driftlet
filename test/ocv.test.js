// An insertion host given by its open-circuit voltage (src/ocv.js; host.js tableStore, hopTable):
// inserted: { Li: { D, mu0, cMax, ocv: { x, E, muRef, z } } } in place of Frumkin's g, 1.x's
// statistics ocv (src/statistics.js tableOccupancy) on 2.0's host. The table is read as
// ζ = ln(θ/(1 − θ)) + r(θ), ζ = (muRef − zF·E − μ°)/RT, r Fritsch–Carlson's shape-preserving cubic
// through the knots, linear beyond them, so a Frumkin (regular-solution) curve, whose residual gθ is
// linear, is reproduced exactly: the checks against closed forms are that one (a table sampled from
// Frumkin's isotherm is the Frumkin host, its impedance, its galvanostatic charge and its rest OCV), a
// curve the cubic can't reproduce converging on its closed form as the knots close in (second order:
// its residual has an extremum, where PCHIP flattens), the inversion θ(ζ) round-tripping to the last
// bits, and the refusals of a curve that isn't single-valued. And the table posts to a Worker.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { impedance } from '../src/impedance.js';
import { advance } from '../src/advance.js';
import { solution } from '../src/readout.js';
import { ocvTable, tableCoverage, tableZeta } from '../src/ocv.js';
import { tableStore } from '../src/host.js';
import * as P from '../src/probe.js';
import { compile as compile2 } from '../src/index.js';
import { compileInWorker } from '../src/worker.js';
import { nodeWorker } from './worker-fixtures.js';
import { slab, RT, VT } from './host-fixtures.js';
import { FARADAY as F } from '../src/constants.js';
import { rkConvex, rkOccupancy } from '../src/statistics.js';
import { rng, hash } from '../bench/families.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const fail = (m) => { throw new Error(m); };
const L = 1e-5, cMax = 3e4, GRID = { hmin: 2e-9, hmax: 4e-7, ratio: 1.1 };
// Frumkin's OCV against Li/Li⁺ (muRef 0): μ = μ° + RT(ln(θ/(1 − θ)) + gθ) = −F·E
const frumkinE = (g, mu0) => (t) => -(mu0 + RT * (Math.log(t / (1 - t)) + g * t)) / F;
const KNOTS = Array.from({ length: 19 }, (_, k) => 0.05 * (k + 1));
// the slab (host-fixtures.js) with its Li on a table in place of g
function tabled(o, E, x = KNOTS, extra = {}) {
  const def = slab(o), { g, ...Li } = def.materials.host.inserted.Li;
  def.materials.host.inserted.Li = { ...Li, ocv: { x, E: x.map(E), ...extra } };
  return def;
}
function inventory(m, state) {
  const ws = solution(m, state).workspace;
  return m.layout.stores.filter((st) => st.id.startsWith('amount@')).reduce((q, st) => q + ws.amount[st.index], 0);
}
const Zport = (def, omegas) => {
  const m = compile(def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const z = impedance(m, s.state, { terminals: ['electrolyte'], omegas });
  assert.ok(z.ok);
  return omegas.map((_, k) => [z.Y.re[k], z.Y.im[k]]);
};

test('a Frumkin host sampled into an OCV table is the Frumkin host: its impedance, a galvanostatic charge and its rest OCV, to rounding', () => {
  const om = [1e-5, 1e-2, 1];
  for (const [g, mu0, theta] of [[0, 0, 0.3], [2, 3000, 0.3], [-3, -2000, 0.6]]) {
    const label = `g ${g}, μ° ${mu0}, θ ${theta}`, E = frumkinE(g, mu0);
    // (the impedance about rest: the table's θ(ζ), dθ/dζ and its hop's prefactor are Frumkin's)
    // (g given to the fixture for its port's rest voltage, then the table in its place)
    const za = Zport(slab({ theta, g, mu0 }), om), zb = Zport(tabled({ theta, g, mu0 }, E), om);
    om.forEach((w, k) => assert.ok(Math.hypot(za[k][0] - zb[k][0], za[k][1] - zb[k][1]) <= 1e-10 * Math.hypot(...za[k]), `${label}, ω ${w}: Y ${zb[k]} vs Frumkin's ${za[k]}`));
    // a charge at 0.05 A/m² for 2000 s and a rest: the inventory adds to I·t/F, the voltages agree,
    // and at rest the voltage reads the table, E(θ̄) against Li/Li⁺ is −V_port (μ_Li = F·V_port here)
    const run = (def) => {
      const m = compile({ ...def, ports: def.ports.map((p) => ({ ...p, V: undefined, I: 0 })) }), s0 = solve(m, null);
      assert.ok(s0.ok, s0.reason);
      const a = advance(m, s0.state, { I: { electrolyte: 0.05 } }, { t1: 2e3 });
      const r = advance(m, a.state, { I: { electrolyte: 0 } }, { t0: 2e3, t1: 2e5 });
      assert.ok(a.ok && r.ok, a.reason ?? r.reason);
      return { N: inventory(m, r.state) - inventory(m, s0.state), Va: solution(m, a.state).terminals.electrolyte.V, V: solution(m, r.state).terminals.electrolyte.V, th: inventory(m, r.state) / (cMax * L) };
    };
    const fa = run(slab({ theta, g, mu0, grid: GRID })), ta = run(tabled({ theta, g, mu0, grid: GRID }, E));
    assert.ok(Math.abs(ta.N - (0.05 * 2e3) / F) <= 1e-10 * ((0.05 * 2e3) / F), `${label}: the charge passed ${ta.N}`);
    assert.ok(Math.abs(ta.Va - fa.Va) < 1e-10 && Math.abs(ta.V - fa.V) < 1e-10, `${label}: under current ${ta.Va} vs ${fa.Va}, at rest ${ta.V} vs ${fa.V}`);
    assert.ok(Math.abs(-ta.V - E(ta.th)) < 1e-9, `${label}: the rest OCV ${-ta.V} vs the table's E(θ̄) ${E(ta.th)} at θ̄ ${ta.th}`);
  }
});

// A curve the cubic can't reproduce, ζ = ln(θ/(1 − θ)) + θ + 0.4·sin(πθ) (its residual turns over
// near θ 0.85, where the interpolant flattens: second order there), tabulated 1/n apart
const zTrue = (t) => Math.log(t / (1 - t)) + t + 0.4 * Math.sin(Math.PI * t);
const thetaTrue = (z) => { let lo = 1e-12, hi = 1 - 1e-12; for (let k = 0; k < 200; k++) { const m = 0.5 * (lo + hi); if (zTrue(m) > z) hi = m; else lo = m; } return 0.5 * (lo + hi); };
const sampled = (n) => { const x = Array.from({ length: n - 1 }, (_, k) => (k + 1) / n); return { x, E: x.map((t) => (-RT * zTrue(t)) / F) }; };

test('a curve the interpolant can\'t reproduce: θ(ζ) converges on its closed form as the knots close in, in the table and in a host at rest', () => {
  const out = new Float64Array(3), errors = [];
  for (const n of [10, 20, 40]) {
    const p = ocvTable(sampled(n), 0, RT, 'ocv', fail);
    let worst = 0;
    for (let t = 0.1; t <= 0.9001; t += 0.01) worst = Math.max(worst, Math.abs(tableCoverage(p, 0, zTrue(t), out)[0] - t));
    errors.push(worst);
  }
  // (measured: 2.46e-4, 6.27e-5, 1.85e-5)
  assert.ok(errors[0] < 3e-4 && errors[0] / errors[1] > 3.5 && errors[1] / errors[2] > 3, `|θ − θ_true| at 1/10, 1/20, 1/40: ${errors}`);
  // the host at rest at a port voltage V: uniform at the θ whose ζ is V/V_T − μ°/RT
  for (const V of [-0.03, 0, 0.04]) {
    const def = slab({ theta: 0.5, V, grid: GRID }), { g, ...Li } = def.materials.host.inserted.Li;
    def.materials.host.inserted.Li = { ...Li, ocv: sampled(40) };
    const m = compile(def), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const th = inventory(m, s.state) / (cMax * L), want = thetaTrue(V / VT);
    assert.ok(Math.abs(th - want) < 2e-5, `V ${V}: θ ${th} vs the curve's ${want}`);
    assert.ok(Math.abs(th - tableCoverage(ocvTable(sampled(40), 0, RT, 'ocv', fail), 0, V / VT, out)[0]) < 1e-12, `V ${V}: the device's θ is the table's`);
  }
});

// 1.x itself (src/statistics.js tableOccupancy, through its docs/statistics.md example: a host of
// Li⁺ and e⁻ under insertion statistics at rest at a collector voltage V, E(x) = V) on this curve
// tabulated 1/20 apart, and at twelve uneven knots (UNEVEN, where the interior slopes' weights
// differ), and raised 0.4 V: its x at seven V, inside the knots and beyond both ends
// (~/.cache/driftlet-claude/2.0/stage4/floor-physics/x/ocv1x.mjs, 1 Dec 2026).
const UNEVEN = [0.02, 0.05, 0.1, 0.18, 0.3, 0.45, 0.6, 0.72, 0.83, 0.9, 0.95, 0.98];
const ONE_X = [[0.55, 0.0028866186088818743], [0.47, 0.0547916037637659], [0.4, 0.3355191164926903], [0.33, 0.8445376455292657], [0.3, 0.9467884190336303], [0.2, 0.998869592549332], [0.15, 0.9998384245225899]];
const ONE_X_UNEVEN = [[0.55, 0.002886792885814323], [0.47, 0.054794210820337995], [0.4, 0.33566802342360774], [0.33, 0.8444333904047925], [0.3, 0.9467906373676456], [0.2, 0.9988696771689817], [0.15, 0.9998384378725277]];

test('1.x on the same table: the composition at each OCV is 1.x\'s, in the table and in a host at rest (its port at −E against the collector)', () => {
  const t = sampled(20), table = { x: t.x, E: t.E.map((e) => e + 0.4) }, p = ocvTable(table, 0, RT, 'ocv', fail), out = new Float64Array(3);
  for (const [V, x] of ONE_X) assert.ok(Math.abs(tableCoverage(p, 0, (-F * V) / RT, out)[0] / x - 1) < 1e-13, `E ${V}: θ ${out[0]} vs 1.x's ${x}`);
  const q = ocvTable({ x: UNEVEN, E: UNEVEN.map((v) => (-RT * zTrue(v)) / F + 0.4) }, 0, RT, 'ocv', fail);
  for (const [V, x] of ONE_X_UNEVEN) assert.ok(Math.abs(tableCoverage(q, 0, (-F * V) / RT, out)[0] / x - 1) < 1e-13, `uneven knots, E ${V}: θ ${out[0]} vs 1.x's ${x}`);
  for (const [V, x] of ONE_X.slice(1, 5)) {
    const def = slab({ theta: 0.5, V: -V, grid: GRID }), { g, ...Li } = def.materials.host.inserted.Li;
    def.materials.host.inserted.Li = { ...Li, ocv: table };
    const m = compile(def), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    assert.ok(Math.abs(inventory(m, s.state) / (cMax * L) / x - 1) < 1e-11, `E ${V}: the host's θ ${inventory(m, s.state) / (cMax * L)} vs 1.x's ${x}`);
  }
});

test('the inversion: θ → ζ → θ to its last bits, inside the knots and beyond them; θ in (0, 1) and dθ/dζ > 0 at any ζ, never NaN', () => {
  const p = ocvTable(sampled(20), 0, RT, 'ocv', fail), out = new Float64Array(3), z = new Float64Array(2);
  for (const t of [1e-12, 1e-6, 0.01, 0.033, 0.2, 0.5, 0.77, 0.97, 0.999, 1 - 1e-6, 1 - 1e-12]) {
    tableCoverage(p, 0, tableZeta(p, 0, t, z)[0], out);
    // (each side to its own digits: 1 − θ isn't θ's complement in doubles near 1)
    const err = t < 0.5 ? Math.abs(out[0] - t) / t : Math.abs(out[1] - (1 - t)) / (1 - t);
    assert.ok(err < 1e-13 || (t > 0.5 && Math.abs(out[1] - (1 - t)) < 4 * Number.EPSILON), `θ ${t}: back as ${out[0]}, 1 − θ ${out[1]} (${err})`);
    // dθ/dζ is the reciprocal of the table's dζ/dθ
    assert.ok(Math.abs(out[2] * z[1] - 1) < 1e-12, `θ ${t}: dθ/dζ ${out[2]} against 1/(dζ/dθ) ${1 / z[1]}`);
  }
  for (const zeta of [-1e4, -745, -40, 0, 40, 745, 1e4]) {
    tableCoverage(p, 0, zeta, out);
    assert.ok(out[0] >= 0 && out[0] <= 1 && out[1] >= 0 && out[1] <= 1 && out[2] >= 0 && out.every(Number.isFinite), `ζ ${zeta}: ${[...out]}`);
  }
  // the host's store and its inverse (the cold start's seed relation): ζ at its own amount
  for (const zeta of [-6, -0.3, 2.5]) {
    const q = [7, ...p], amount = tableStore.value(q, [zeta], new Float64Array(1));
    assert.ok(Math.abs(tableStore.inverse(q, amount) - zeta) < 1e-12, `ζ ${zeta}: the store's inverse ${tableStore.inverse(q, amount)}`);
  }
  // muRef and z: the same curve against another reference, and an anion's host (E rising) mirrored
  const shift = ocvTable({ ...sampled(20), E: sampled(20).E.map((e) => e + 0.1), muRef: F * 0.1 }, 0, RT, 'ocv', fail);
  const anion = ocvTable({ ...sampled(20), E: sampled(20).E.map((e) => -e), z: -1 }, 0, RT, 'ocv', fail);
  for (const zeta of [-3, 0.4, 2]) {
    const a = tableCoverage(p, 0, zeta, new Float64Array(3))[0];
    assert.ok(Math.abs(tableCoverage(shift, 0, zeta, out)[0] - a) < 1e-13 && Math.abs(tableCoverage(anion, 0, zeta, out)[0] - a) < 1e-13, `ζ ${zeta}: muRef and z`);
  }
});

// Newton on these inversions can hop between two points inside its bracket for ever, and gave back whichever it was on after
// 200 rounds: a layered oxide's table (E = 4.45 − x less the ideal term) read a filling up to 0.12 off at one level in 3000,
// and a three-term Redlich–Kister host up to 0.87. Both at random fillings, the level the closed form's.
test('no level is inverted wrongly: a sloping table and a Redlich–Kister host at random fillings', () => {
  const r = rng(hash('inversions')), out = new Float64Array(3), zeta = new Float64Array(2);
  const E = (x) => 4.45 - x - VT * Math.log(x / (1 - x)), x = Array.from({ length: 99 }, (_, k) => (k + 1) / 100), p = ocvTable({ x, E: x.map(E) }, -E(0.5) * F, RT, 'ocv', (m) => assert.fail(m));
  const A = [-11.7, -1.19, -3.55], M = [4, 1, 1, 1, 3, ...A], g = (v) => { const u = 1 - 2 * v; return u * (A[0] + u * (A[1] + u * A[2])) - ((1 - u * u) / 2) * (A[1] + 2 * u * A[2]); };
  assert.ok(rkConvex(A).least > 0);
  for (let k = 0; k < 60000; k++) {
    const v = r.u(0.001, 0.999);
    tableCoverage(p, 0, tableZeta(p, 0, v, zeta)[0], out);
    assert.ok(Math.abs(out[0] - v) < 1e-12, `the table at ${v}: ${out[0]}`);
    rkOccupancy(Math.log(v / (1 - v)) + g(v) - g(0), M, out);
    assert.ok(Math.abs(out[0] - v) < 1e-9, `Redlich–Kister at ${v}: ${out[0]}`);
  }
});
// The page that met it: a particle of that oxide, charged at a constant current to a cutoff, held there, then discharged and
// charged again slowly, in frames of half a minute. It stalled ten minutes in.
test('a battery particle on a sloping table cycles in frames, no step of it stalled', () => {
  const R = 5e-6, cMax = 50000, skin = 1e-8, E = (x) => 4.45 - x - VT * Math.log(x / (1 - x)), x = Array.from({ length: 99 }, (_, k) => (k + 1) / 100), one = (0.65 * F * cMax * (4 / 3) * Math.PI * R ** 3) / 3600;
  const dev = compile2({ T: 298.15, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }], materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 4e-16, mu0: -E(0.5) * F, cMax, ocv: { x, E: x.map(E) } } } } }, geometry: { type: 'spherical', r0: 0 },
    regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: 0.9 * cMax } }], contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } }, grid: { hmin: R / 400, hmax: R / 40 },
    ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 0.05 }] } } });
  let s = dev.solve(), refused = 0;
  for (const call of [{ I: { right: one }, until: { V: { right: { above: 4.2 } } } }, { V: { right: 4.2 }, until: { current: { right: { below: one / 20 } } } }, { I: { right: -one / 2 }, until: { V: { right: { below: 3.3 } } } }, { I: { right: one / 5 }, until: { V: { right: { above: 3.7 } } } }]) {
    for (let k = 0; k < 900; k++) { s = dev.advance({ from: s, by: 30, promise: false, ...call }); assert.ok(s.ok, s.detail); refused += s.diagnostics.rejected; if (s.stopped) break; }
    assert.ok(s.stopped, JSON.stringify(call));
  }
  assert.ok(refused <= 20, `${refused} steps taken over`);
});
test('the host on a table through the probes: the second law, its laws\' derivatives, its stores', () => {
  const m = compile(tabled({ theta: 0.4, grid: GRID }, (t) => (-RT * zTrue(t)) / F));
  for (const v of [P.secondLaw(m, { samples: 8 }), P.derivatives(m, { samples: 4 })]) assert.deepEqual(v, []);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], kind);
});

test('OCV tables: what is refused, by name (a plateau, a curve that turns back, a table and g both)', () => {
  const E = frumkinE(0, 0);
  refuses(tabled({}, () => 0.1), /inserted\.Li\.ocv\.E must be strictly decreasing with x for an ion of charge 1 \(E\[1\] = 0\.1 after 0\.1; a plateau is two phases, planned\)/);
  refuses(tabled({}, (t) => -E(t)), /ocv\.E must be strictly decreasing/);
  refuses(tabled({}, E, [0.1, 0.5, 1]), /ocv\.x\[2\] must be a site fraction in \(0, 1\), got 1/);
  refuses(tabled({}, E, [0.1, 0.5, 0.4]), /ocv\.x must be strictly increasing/);
  refuses(tabled({}, E, [0.5]), /ocv: x and E need the same length, at least 2/);
  refuses(tabled({}, E, KNOTS, { z: 0.5 }), /ocv\.z must be a nonzero integer/);
  refuses(tabled({}, E, KNOTS, { Eref: 0 }), /ocv\.Eref: not a field here \(x, E, muRef, z\)/);
  // a curve falling in order at every knot but nearly flat between them (a plateau's few millivolts)
  const plateau = (t) => (t < 0.3 ? 0.2 - 0.5 * (t - 0.3) : t > 0.7 ? 0.198 - 0.5 * (t - 0.7) : 0.2 - 0.005 * (t - 0.3));
  refuses(tabled({}, plateau), /ocv: near x = [0-9.]+ the curve is flat or turns back against the ideal-solution slope, \(RT\/F\)·ln\(x\/\(1 − x\)\), as on a two-phase plateau \(planned\)/);
  const both = tabled({}, E);
  both.materials.host.inserted.Li.g = 1;
  refuses(both, /inserted\.Li: give g \(Frumkin's isotherm\) or ocv \(a measured curve\), not both/);
});

// The facade's host (a port by name), its table plain data: through a Worker, the same device
function hostDef(ocv) {
  return {
    T: 298.15, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: 1e8 }, inserted: { Li: { D: 1e-14, mu0: 0, cMax, ocv } } } },
    regions: [{ name: 'host', material: 'host', length: L, c0: { Li: 0.3 * cMax }, grid: GRID }],
    contacts: { left: {}, right: { terminal: 'e-', species: { 'e-': 'equilibrium' } } },
    ports: { electrolyte: { region: 'host', window: [0, 2e-9], terminal: 'Li+', area: 5e8, I: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1e-2 }] } },
  };
}

test('a table is plain data: the definition posts to a Worker and its device there is the device here, to the last bit', async () => {
  const def = hostDef(sampled(20)), here = compile2(def);
  assert.deepEqual(compile2(JSON.parse(JSON.stringify(def))).key ?? null, here.key ?? null);
  const there = await compileInWorker(def, { worker: nodeWorker });
  try {
    const a = await there.advance({ by: 100, I: { electrolyte: 0.05 }, promise: false }), b = here.advance({ by: 100, I: { electrolyte: 0.05 }, promise: false });
    assert.equal(a.ok, true, a.reason);
    assert.deepStrictEqual(structuredClone(a), structuredClone(b));
    assert.ok(a.terminals.electrolyte.V !== undefined && Number.isFinite(a.terminals.electrolyte.V));
  } finally {
    there.close?.();
    there.terminate?.();
  }
});
// A current switched on at a slow electrode moves its voltage at once by tens of kT/e: Newton's first correction, the current over the conductance at rest, is e^{that} of
// kT/e. At 2.7.0 its line search gave up 12 halvings down, and a battery nearly empty refused to charge: "the voltage jump at t=0: Newton stalled at the level of e-".
test('a current set at a sluggish host from rest: Tafel\'s voltage at once, to nine decades past its exchange current', () => {
  const E = (x) => 4.45 - x - VT * Math.log(x / (1 - x)), x = Array.from({ length: 33 }, (_, k) => (k + 1) / 34), alpha = 0.4, k0 = 1e-9, x0 = 0.07, cMax = 5e4;
  const dev = compile2({ T: 298.15, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }], materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-14, mu0: -E(0.5) * F, cMax, ocv: { x, E: x.map(E) } } } } },
    regions: [{ name: 'film', material: 'host', length: 1e-6, c0: { Li: x0 * cMax } }], contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } }, grid: { hmin: 5e-9, hmax: 5e-8 },
    ports: { electrolyte: { region: 'film', window: [0, 1e-8], terminal: 'Li+', area: 1e8, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0, alpha }] } } });
  const rest = dev.solve(), z = (x0 - 0.5) / VT + Math.log(x0 / (1 - x0)), i0 = F * k0 * Math.exp(alpha * z) * (1 - x0); // (F·k₀ at its activity e^ζ, ζ = (E(½) − E)/V_T, and the vacant sites)
  for (const I of [1e-4, 1e-2, 1, 100]) {
    const r = dev.advance({ from: rest, by: 1e-9, I: { right: I }, promise: false });
    assert.ok(r.ok, `${I} A/m²: ${r.reason}`);
    // (into the collector, out at the skin: the lithium leaves, e^{(1 − α)·η}, as written Li⁺ + e⁻ → Li)
    const eta = r.terminals.right.V - rest.terminals.right.V, tafel = (VT / (1 - alpha)) * Math.log(I / i0);
    assert.ok(Math.abs(eta - tafel) < 1e-3 * VT + 1e-4 * Math.abs(tafel), `${I} A/m²: ${eta} V, Tafel's ${tafel} (i₀ ${i0})`);
  }
});
