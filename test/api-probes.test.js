// advance's record.probes (1.x's advance probes, #78; the Stage 3 draft's §4: "probes moved into record"):
// what a detector inside the device reads at each time the record lands on: a species' c, μ or V, or φ,
// at a point x, and at a face a species' flux through it or a gate's fraction open. Each is read
// through the same readout as the result's own (r.c, r.phi, r.interfaces), so a probe at the call's end
// is the end state's readout, and between nodes it is the linear interpolation of the two.
// (1.x read probes at every accepted step; 2.0 reads them at the record's times, which the steps land on
// exactly: a probe as dense as the steps is record: { every } at the resolution wanted.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { pulse, units, semiconductor, ohmic, aqueous, metal, bath, half } from '../src/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src/constants.js';
import { axonDef, hhOde, saltDef, saltL as L, saltBar as cbar, saltAmp as amp, saltMode as mode, saltTau as tau } from './api-fixtures.js';

// the linear interpolation of a node profile at x, inside the region whose nodes are [g0, g1]
const between = (xs, ys, x, g0 = 0, g1 = xs.length - 1) => {
  let g = g0;
  while (g + 1 < g1 && xs[g + 1] < x) g++;
  const w = (x - xs[g]) / (xs[g + 1] - xs[g]);
  return (1 - w) * ys[g] + w * ys[g + 1];
};

test('record.probes: the salt\'s decaying mode at the sealed end is c̄ + a·e^{−t/τ} at every time landed on; a probe at the end is the end state\'s readout', () => {
  const dev = compile(saltDef());
  const probes = [{ x: L, species: 'K+' }, { x: L / 3, species: 'Cl-', quantity: 'c' }, { x: L / 3, quantity: 'phi' }, { x: L / 3, species: 'K+', quantity: 'mu' }, { x: L / 3, species: 'K+', quantity: 'V' }];
  const r = dev.advance({ to: 2 * tau, rtol: 1e-6, record: { every: tau / 16, probes } });
  assert.equal(r.ok, true, r.reason);
  const { t, probes: [wall, cl, phi, mu, V] } = r.trace;
  assert.equal(t.length, 33); // (row 0 the cold start, t = 0: the mode at its full amplitude)
  for (const p of r.trace.probes) assert.equal(p.length, t.length);
  // the mode: within 1e-3 of its excess at every landing (1.x's bound; the grid's own error in the mode's
  // rate is (πh/2L)²/12 ≈ 8e-5, 2e-4 of e^{−t/τ} at 2τ)
  wall.forEach((c, k) => assert.ok(Math.abs((c - cbar) / (amp * Math.exp(-t[k] / tau)) - 1) < 1e-3, `t = ${t[k]}: ${c} against ${cbar + amp * Math.exp(-t[k] / tau)}`));
  // strictly neutral, so Cl⁻ = K⁺ everywhere, and the profile at L/3 is the mode's there
  cl.forEach((c, k) => assert.ok(Math.abs((c - cbar) / (amp * mode(L / 3) * Math.exp(-t[k] / tau)) - 1) < 2e-3, `t = ${t[k]}: Cl⁻ ${c} at L/3`));
  // at the end: each probe is the end state's own readout, interpolated between its two nodes
  const x = r.x;
  assert.equal(wall.at(-1), r.c['K+'].at(-1));
  assert.equal(t.at(-1), r.time);
  const ends = [between(x, r.c['Cl-'], L / 3), between(x, r.phi, L / 3), between(x, r.mu['K+'], L / 3), between(x, r.V['K+'], L / 3)];
  [cl, phi, mu, V].forEach((p, j) => assert.ok(Math.abs(p.at(-1) - ends[j]) <= 1e-14 * Math.max(1, Math.abs(ends[j])), `probe ${j + 1}: ${p.at(-1)} against the readout's ${ends[j]}`));
  // and V is μ/(zF) of the same level (read through the statistics from c, so to 1e-10 or so, not the bit)
  assert.ok(Math.abs(V.at(-1) - mu.at(-1) / FARADAY) < 1e-9, `${V.at(-1)} V against μ/F ${mu.at(-1) / FARADAY}`);
});

test('record.probes on the axon: φ at the two baths is each terminal\'s V, and the gates m and h are Hodgkin and Huxley\'s own', () => {
  const axon = compile(axonDef()), rest = axon.solve();
  assert.equal(rest.ok, true, rest.reason);
  const end = axon.x.at(-1);
  const probes = [{ x: 0, quantity: 'phi' }, { x: end, quantity: 'phi' }, { interface: 'out|in', gate: 'm' }, { interface: 'out|in', gate: 'h' }];
  const every = 0.05e-3;
  const ap = axon.advance({ from: rest, by: 6e-3, rtol: 1e-4, I: { right: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(20) }) }, record: { every, probes } });
  assert.equal(ap.ok, true, ap.reason);
  const { t, terminals: { left, right }, probes: [phiL, phiR, m, h] } = ap.trace;
  // a bath with reference 'phi' reads φ at its end: the probes there are the terminals' V
  phiL.forEach((v, k) => assert.ok(Math.abs(v - left.V[k]) < 1e-12, `t = ${t[k]}: φ(0) ${v} against left.V ${left.V[k]}`));
  phiR.forEach((v, k) => assert.ok(Math.abs(v - right.V[k]) < 1e-12, `t = ${t[k]}: φ(end) ${v} against right.V ${right.V[k]}`));
  // the gates against Hodgkin and Huxley's ODE (RK4, no driftlet code), through the spike: the
  // membrane's voltage within ~0.1 mV of it (test/api-examples.test.js), so the gates within a few
  // thousandths
  const ode = hhOde({ I: (s) => (s >= 1e-3 && s < 2e-3 ? 20 : 0), V0: (rest.terminals.right.V - rest.terminals.left.V) * 1e3, tEnd: 6e-3, every });
  // (row 0 the call's start, rest's own gates; the ODE's samples begin a spacing later)
  assert.equal(ode.m.length, t.length - 1);
  assert.ok(Math.abs(m[0] - rest.interfaces['out|in'].gates.m) < 1e-12 && Math.abs(h[0] - rest.interfaces['out|in'].gates.h) < 1e-12, `row 0: m ${m[0]}, h ${h[0]}`);
  const worst = (a, b) => Math.max(...a.slice(1).map((v, k) => Math.abs(v - b[k])));
  assert.ok(Math.max(...m) > 0.9, `m peaks at ${Math.max(...m)}: the spike fired`);
  assert.ok(worst(m, ode.m) < 5e-3, `m: the largest gap from HH's ODE is ${worst(m, ode.m)}`);
  assert.ok(worst(h, ode.h) < 5e-3, `h: the largest gap from HH's ODE is ${worst(h, ode.h)}`);
  // at the end: the result's own readouts
  const face = ap.interfaces['out|in'];
  assert.equal(m.at(-1), face.gates.m);
  assert.equal(h.at(-1), face.gates.h);
});

test('record.probes at an open face: a species\' flux through it, toward +x, is what the result reports there, and late in the step the carriers\' fluxes carry the terminal\'s current', () => {
  // a silicon p-n diode (test/api-examples.test.js's), stepped from rest to 0.5 V forward: at the
  // junction n|p the electrons' and holes' fluxes, read at each landing; by 10 µs the step has settled, so
  // F·(J_h − J_e) at the face is the current through the device, minus the right terminal's (into it)
  const diode = compile({
    version: 2, T: 300, library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: units.nm(1), hmax: units.nm(20) },
  });
  const rest = diode.solve();
  const r = diode.advance({ from: rest, by: 1e-5, V: { right: 0.5 }, record: { times: [1e-9, 1e-7, 1e-5], probes: [{ interface: 'n|p', flux: 'e-' }, { interface: 'n|p', flux: 'h+' }] } });
  assert.equal(r.ok, true, r.reason);
  const [e, h] = r.trace.probes;
  assert.equal(e.length, 4);
  assert.equal(e.at(-1), r.interfaces['n|p'].flux['e-']);
  assert.equal(h.at(-1), r.interfaces['n|p'].flux['h+']);
  const I = r.terminals.right.current, through = FARADAY * (h.at(-1) - e.at(-1));
  assert.ok(I > 1, `forward: ${I} A/m²`);
  assert.ok(Math.abs(through + I) < 1e-4 * I, `F·(J_h − J_e) at n|p, ${through} A/m², against the right terminal's ${I} into the device`);
});

test('record.probes: each probe is checked by name, before any step', () => {
  const dev = compile(saltDef()), axon = compile(axonDef());
  const refused = (d, probes, re, record = { every: 1 }) => assert.throws(() => d.advance({ by: 1, record: { ...record, probes } }), (e) => e.name === 'CallError' && re.test(e.message), `${JSON.stringify(probes)}`);
  refused(dev, [{ x: L, species: 'K+' }], /^advance: record\.probes are read at the record's times: give every or times beside them/, {});
  refused(dev, { x: L }, /^advance: record\.probes is a list of probes/);
  refused(dev, [{ x: L, species: 'Na+' }], /^advance: record\.probes\[0\]\.species: no species "Na\+" \(this device has K\+, Cl-\)/);
  refused(dev, [{ x: 2 * L, species: 'K+' }], /^advance: record\.probes\[0\]\.x \(0\.0002 m\) is outside the device \(0 to 0\.0001 m\)/);
  refused(dev, [{ x: L, species: 'K+', quantity: 'n' }], /^advance: record\.probes\[0\]\.quantity is 'c' \(mol\/m³, the default\), 'mu' \(J\/mol\), 'V' \(the species voltage, V\) or 'phi' \(φ, V\)/);
  refused(dev, [{ x: L, quantity: 'c' }], /^advance: record\.probes\[0\]\.species: 'c' is a species' quantity: name it/);
  refused(dev, [{ x: L, speices: 'K+' }], /^advance: record\.probes\[0\]: "speices" is not a probe's key: did you mean species\?/);
  refused(dev, [{ x: L, species: 'K+', region: 0 }], /^advance: record\.probes\[0\]\.region is a region's name \(water\)/);
  // a face is named 'A|B' in 2.0 (1.x numbered them), and a species' flux there is { flux }
  refused(axon, [{ interface: 0, species: 'Na+' }], /^advance: record\.probes\[0\]\.interface: a face is named in 2\.0, 'out\|in' \(1\.x numbered them\), and a species' flux through it is \{ interface: 'out\|in', flux: 'Na\+' \}/);
  refused(axon, [{ interface: 'in|out', gate: 'm' }], /^advance: record\.probes\[0\]\.interface: no face "in\|out" \(this device has 'out\|in'\)/);
  refused(axon, [{ interface: 'out|in', gate: 'q' }], /^advance: record\.probes\[0\]\.gate: 'out\|in' has no gate "q" \(it has m, h, n\)/);
  refused(axon, [{ interface: 'out|in', flux: 'Na+', gate: 'm' }], /^advance: record\.probes\[0\]: a face's probe reads one of flux \(a species' name\) or gate \(a gate's name\)/);
  // (a membrane's links are reported, as r.interfaces reports them: refusal-round2; A⁻ is blocked)
  refused(axon, [{ interface: 'out|in', flux: 'A-' }], /^advance: record\.probes\[0\]\.flux: 'out\|in' reports no flux of "A-" \(it reports Na\+, K\+, Cl-\)/);
});

test('record.probes on a face between two regions: the side region names, or else the left one, said where the two sides differ', () => {
  const axon = compile(axonDef()), rest = axon.solve();
  const run = (probes) => { const r = axon.advance({ from: rest, by: 1e-4, record: { every: 1e-4, probes } }); assert.equal(r.ok, true, r.reason); return r; };
  const r = run([{ x: 1e-6, species: 'K+', region: 'in' }, { x: 1e-6, species: 'K+', region: 'out' }, { x: 1e-6, species: 'K+' }, { x: 1e-6, quantity: 'phi' }]);
  const [inside, outside, plain] = r.trace.probes;
  assert.ok(inside[0] > 5 * outside[0], `K⁺ inside ${inside[0]}, outside ${outside[0]} mol/m³ at the membrane`);
  assert.deepEqual(plain, outside, 'the left side');
  const said = r.warnings.filter((w) => w.code === 'record.face');
  assert.deepEqual(said.map((w) => w.probe), [2, 3], 'the two that named none, K⁺ and the membrane\'s voltage both differing across it');
  assert.match(said[0].message, /^K\+ is read at 1 µm, right on the boundary of 'out' and 'in', where its two sides differ: [\d.]+ mol\/m³ in 'out', the side shown, and 400 mol\/m³ in 'in'/);
  // (named as it says, nothing is left to say)
  assert.deepEqual(run([{ x: 1e-6, species: 'K+', region: 'in' }]).warnings.filter((w) => w.code === 'record.face'), []);
});

test('a face written as its own number is the face, where the lengths before it sum an ulp short', () => {
  const wall = { phi: 'uncharged', species: { X: { type: 'equilibrium', mu: 0 } } }, gel = (mu0) => ({ epsr: 0, species: { X: { D: 1e-9, mu0 } } });
  const dev = compile({ T: 300, species: [{ name: 'X', z: 0, cRef: 1 }], materials: { water: gel(0), oil: gel(-300 * GAS_CONSTANT * Math.log(100)) },
    regions: [{ name: 'water', material: 'water', length: 5 * 1e-6 }, { name: 'oil', material: 'oil', length: 1e-6 }], contacts: { left: wall, right: wall } });
  const rest = dev.solve();
  assert.notEqual(rest.x[rest.region.indexOf(1)], 5e-6);
  const r = dev.advance({ from: rest, by: 1, record: { every: 1, probes: [{ x: 5e-6, species: 'X' }] } });
  assert.ok(Math.abs(r.trace.probes[0].at(-1) - 1) < 1e-9, `${r.trace.probes[0].at(-1)} mol/m³, the water's being 1`);
  assert.deepEqual(r.warnings.map((w) => w.code), ['record.face']);
});

// A metal has no φ, and its electrons no concentration: at its face the point is the other side's, whichever side the metal is on.
test('record.probes on a metal\'s face: φ and its carrier\'s density are the other side\'s, never a blank; its levels are read as ever', () => {
  const c = { 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, plate = { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] }, wet = { name: 'sol', material: 'water', length: 1e-6, c0: c }, pt = { name: 'Pt', material: 'Pt', length: 1e-6 };
  const lib = [aqueous(Object.keys(c), { epsr: 0 }), metal('Pt')], ion = (V) => bath(c, { reference: 'Cl-', V }), lead = (V) => ohmic({ carriers: ['e-'], V });
  const gate = { T: 300, library: [metal('Au'), semiconductor('Si')], regions: [{ name: 'Au', material: 'Au', length: 1e-6 }, { name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e16) }],
    interfaces: { 'Au|n': { capacitance: { C: 0.01, zeroCharge: 0 }, species: { 'e-': 'blocked' } } }, contacts: { left: lead(0.2), right: ohmic({ V: 0 }) } };
  const cells = [['Pt', 'sol', { T: 298.15, library: lib, regions: [pt, wet], interfaces: { 'Pt|sol': plate }, contacts: { left: lead(0.1), right: ion(0) } }, Object.keys(c)],
    ['Pt', 'sol', { T: 298.15, library: lib, regions: [wet, pt], interfaces: { 'sol|Pt': plate }, contacts: { left: ion(0), right: lead(0.1) } }, Object.keys(c)], ['Au', 'n', gate, ['e-', 'h+']]];
  for (const [solid, other, def, species] of cells) {
    const dev = compile(def), rest = dev.solve(), read = (points) => { const r = dev.advance({ from: rest, by: 1e-9, record: { every: 1e-9, probes: points.map((p) => ({ x: 1e-6, ...p })) } }); assert.ok(rest.ok && r.ok, rest.reason ?? r.reason); return r; };
    const asked = [{ quantity: 'phi' }, ...species.flatMap((name) => ['c', 'mu', 'V'].map((quantity) => ({ species: name, quantity })))].filter((p) => !(p.species === 'e-' && p.quantity !== 'c'));
    const bare = read(asked), named = read(asked.map((p) => ({ ...p, region: other })));
    assert.ok(bare.trace.probes.flat().every(Number.isFinite), `${solid}|${other}: ${JSON.stringify(bare.trace.probes)}`);
    assert.deepEqual(bare.trace.probes, named.trace.probes);
    assert.deepEqual(bare.warnings.filter((w) => w.code === 'record.face'), [], 'one side to read, and nothing to say');
    // the metal's own level, which it alone has or which differs across the plate
    const [V, at] = read([{ species: 'e-', quantity: 'V' }, { species: 'e-', quantity: 'V', region: solid }]).trace.probes;
    assert.ok(Math.abs(at[0] - (solid === 'Au' ? 0.2 : 0.1)) < 1e-9 && V[0] === at[0], `${V[0]}, ${at[0]}`);
  }
});

test('record.probes on a face inside one material: one value, the uncut device\'s, and nothing said', () => {
  // the same salt cut in three at a third and a half, a probe at every sixth of it by a sum of steps, whose last
  // comes out an ulp past the end
  const whole = saltDef(), { length, ...region } = whole.regions[0];
  const cut = { ...whole, regions: [['a', 1 / 3], ['b', 1 / 6], ['c', 1 / 2]].map(([name, part]) => ({ ...region, name, length: part * length })), grid: { hmin: length / 60, hmax: length / 60 } };
  const xs = []; for (let k = 0, x = 0; k <= 6; k++, x += L / 6) xs.push(x);
  const probes = [...xs.map((x) => ({ x, species: 'K+' })), ...xs.map((x) => ({ x, quantity: 'phi' })), { x: L * (1 + 4e-16), species: 'K+' }];
  const run = (def) => { const r = compile(def).advance({ to: tau / 2, rtol: 1e-6, record: { every: tau / 8, probes } }); assert.equal(r.ok, true, r.reason); return r; };
  const a = run(cut), b = run({ ...whole, grid: cut.grid });
  assert.deepEqual(a.warnings.filter((w) => w.code === 'record.face'), []);
  a.trace.probes.forEach((p, j) => p.forEach((v, k) => assert.ok(Math.abs(v - b.trace.probes[j][k]) <= 1e-6 * Math.max(1, Math.abs(v)), `probe ${j} at row ${k}: ${v} cut, ${b.trace.probes[j][k]} whole`)));
  assert.deepEqual(a.trace.probes.at(-1), a.trace.probes[6], 'an ulp past the end is the end');
});

test('probes given beside the record are the record\'s; with no record, refused, naming where they go', () => {
  const dev = compile(saltDef()), probes = [{ x: L, species: 'K+' }], every = tau / 2;
  const inside = dev.advance({ to: tau, record: { every, probes } }), beside = dev.advance({ to: tau, record: { every }, probes });
  assert.ok(inside.ok && inside.trace.probes[0].length === 3, inside.reason);
  assert.deepEqual(beside.trace.probes, inside.trace.probes);
  assert.throws(() => dev.advance({ to: tau, probes }), /probes moved into record/);
});

test("a solved state's clock is 0, as its result's: a waveform may start at state.time", () => {
  const dev = compile({
    T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, grid: { hmin: units.nm(5), hmax: units.nm(100) },
  });
  const r = dev.solve(), by = 1e-9, at = r.state.time;
  assert.deepEqual([r.time, at], [0, 0]);
  const go = (t) => { const a = dev.advance({ from: r, to: by, V: { right: { t, values: [0, 0.01] } } }); assert.ok(a.ok, a.reason); return a; };
  const on = go([at, at + by]);
  assert.equal(on.terminals.right.current, go([0, by]).terminals.right.current);
  assert.equal(dev.solve({ from: on }).state.time, on.time);
});
