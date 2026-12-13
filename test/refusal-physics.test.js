// Refusals that were in solver words for physical limits, or for a start the library could make
// (2.0/refusals-c, from front-docs' cold agents and findings 2 and 3): an insertion host whose mu0 sits
// volts above its OCV curve, a host whose surface fills under a held current, and a trace of 1e-6
// mol/m³ beside 1 M in a cold c0.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { ohmic, half, aqueous, metal } from '../src/kit.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };

// docs/templates-electrochemistry.md's battery particle: Li⁰ on cMax sites by an ideal 4 V OCV table, a sphere, Li⁺ in through a
// port's Li⁺ + e⁻ = Li, the collector a contact at I = 0
const R = 5e-6, D = 1e-14, cMax = 50000, x0 = 0.1, skin = 10e-9;
const xs = Array.from({ length: 99 }, (_, k) => (k + 1) / 100);
const ocv = { x: xs, E: xs.map((x) => 4 - VT * Math.log(x / (1 - x))) };
const particle = (mu0, { length = R, alpha } = {}) => compile({
  T, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D, mu0, cMax, ocv } } } },
  geometry: { type: 'spherical', r0: 0 },
  regions: [{ name: 'particle', material: 'host', length, c0: { Li: x0 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
  ports: { electrolyte: { region: 'particle', window: [length - skin, length], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1, ...(alpha && { alpha }) }] } },
  grid: { hmin: length / 400, hmax: length / 40 },
});
const Q = FARADAY * cMax * (4 / 3) * Math.PI * R ** 3, xEnd = 1 / (1 + Math.exp(-0.1 / VT));
const current = (C) => -(C * (xEnd - x0) * Q) / 3600;

// mu0 is the reference a reaction reads Li's activity e^ζ against; a table's curve doesn't move with it.
// Left at 0, 4 V above the curve (ζ(½) = −155.7), the reaction's exchange rate is e^{α·ζ(½)} = e^−78 of
// what it would be with mu0 on the curve, and the first advance refused "Newton stalled at the voltage of
// contact 'right' (… ramp the drive …)". Now every result carries a warning saying so, with the mu0 to
// give, and the refusal names it in place of the ramp. The warning's claim is checked by a second route:
// the exchange current read from a 1 ns current step's overpotential, η = (RT/F)·i/i₀, at mu0 on the curve
// and 0.2 V above it, falls by e^{α·0.2/V_T} (α = ½ and 0.3).
test('a host whose mu0 sits volts above its OCV curve: a warning on every result with the mu0 to give, the refusal naming it, and the advice runs', () => {
  const far = particle(0), rest = ran(far.solve(), 'the far host at rest');
  const w = rest.warnings.find((x) => x.code === 'definition.host-mu0');
  assert.ok(w, `warnings: ${JSON.stringify(rest.warnings.map((x) => x.code))}`);
  assert.ok(Math.abs(w.zeta + 4 / VT) < 1e-6, `ζ(½) ${w.zeta} against −4 V/V_T = ${-4 / VT}`);
  const given = Math.round(-4 * FARADAY);
  assert.match(w.detail, new RegExp(`mu0: ${given}$`));
  const step = far.advance({ from: rest, by: 180, I: { right: current(0.2) } });
  assert.ok(!step.ok && /mu0 sits 4\.00 V above its ocv curve/.test(step.detail) && !/ramp the drive/.test(step.detail), step.detail);
  // (the advice: mu0 as the warning gives it)
  const near = particle(given), nearRest = ran(near.solve(), 'mu0 on the curve, at rest');
  assert.ok(!nearRest.warnings.some((x) => x.code === 'definition.host-mu0'), 'no warning with mu0 on the curve');
  const run = ran(near.advance({ from: nearRest, by: 180, I: { right: current(0.2) } }), '0.2C for 180 s');
  assert.ok(run.terminals.right.V < nearRest.terminals.right.V, 'discharging a cathode lowers its voltage');
  // (below the curve the reaction is fast, not stuck: no warning)
  assert.ok(!particle(given - 0.5 * FARADAY).solve().warnings.some((x) => x.code === 'definition.host-mu0'));
  // (the exchange current against mu0's offset, by the overpotential of a small current step)
  for (const alpha of [0.5, 0.3]) {
    const i0 = (off) => {
      const dev = particle(given + off * FARADAY, { length: 1e-6, alpha }), r0 = ran(dev.solve(), 'rest');
      const i = -1e-12, a = ran(dev.advance({ from: r0, by: 1e-9, I: { right: i } }), 'a 1 ns step');
      return Math.abs((VT * i) / (a.terminals.right.V - r0.terminals.right.V));
    };
    const slope = Math.log(i0(0) / i0(0.2)) / (0.2 / VT);
    assert.ok(Math.abs(slope - alpha) < 0.01, `α ${alpha}: ln i₀ falls ${slope} per RT of mu0 above the curve`);
  }
});

// At 20C in one 90 s call the particle's surface fills while its middle is still emptyish, and the call
// stalled "at t=71.5 … Newton stalled at the level of Li at x = 5 µm". That is a physical limit: a
// lattice full at its surface takes no more, and a held current has no continuation (Sand's time for a
// host). The refusal now says so, and the most a full surface carries steadily at the host's mean fill:
// a constant flux into a sphere makes the quasi-steady parabola c_s − c̄ = qR/(5D), so q_max = 5D·c_max·
// (1 − θ̄)/R. Checked: θ̄ by counting the charge passed to the stall, and q_max from it; the advice, short
// calls testing V at the same current, reaches the 3.9 V cutoff (39% of the window, the template's).
test('a host whose surface fills under a held current: the refusal names the full surface and the most it carries, and short calls testing V reach the cutoff', () => {
  const dev = particle(-4 * FARADAY), rest = ran(dev.solve(), 'rest'), I = current(20);
  const r = dev.advance({ from: rest, by: 90, I: { right: I } });
  assert.ok(!r.ok, 'refused');
  assert.match(r.detail, /^the held current has filled the amount of Li at x = 5 µm .* full at its surface takes no more/);
  const t = +/past t=([\d.]+) /.exec(r.detail)[1], mean = +/θ̄ = ([\d.]+),/.exec(r.detail)[1], qMax = +/\/R = ([\d.e+-]+) mol/.exec(r.detail)[1];
  const counted = x0 + (Math.abs(I) * t) / (FARADAY * cMax * (4 / 3) * Math.PI * R ** 3);
  assert.ok(Math.abs(mean - counted) < 5e-3, `θ̄ ${mean} against the charge passed, ${counted}`);
  assert.ok(Math.abs(qMax / ((5 * D * cMax * (1 - mean)) / R) - 1) < 2e-3, `q_max ${qMax} against 5D·c_max(1 − θ̄)/R`);
  let s = rest;
  while (s.terminals.right.V - s.terminals.electrolyte.V > 3.9) s = ran(dev.advance({ from: s, by: 36 / 20, I: { right: I } }), `at t = ${s.time}`);
  const used = (-I * s.time) / Q / (xEnd - x0);
  assert.ok(Math.abs(used - 0.39) < 0.01, `${used} of the window at the cutoff`);
});

// A salt-bridge concentration cell advanced from its unmixed c0 (front-docs' cold agent): 0.1 M | 3.5 M
// KCl | 0.01 M HCl between Ag/AgCl wires, each solution's absent ion at a trace. At 1e-6 mol/m³ the cold
// start refused ("the Gauss-consistent start: Newton exceeded 24 iterations at the level of K+ … start
// from solve()'s state there instead", a solve that would mix the cell away): K⁺, held and reacted
// nowhere, started flat at its seeds' total, ~1,750 mol/m³ in the HCl, 21 RT above its 1e-6, and the
// projection walked down the exponential. It now starts each node at its seed. Checked: the start's K⁺
// is the c0 at every node, and the emf at 0.1 s is the 1e-4 trace's (where it ran before) to 0.05 mV.
test('a trace of 1e-6 beside 1 M in a cold c0 starts at its seed and runs', async () => {
  const { internalsOf } = await import('../src/api.js');
  const { atCall } = await import('../src/carry.js');
  const { coldStart } = await import('../src/start.js');
  const { affine } = await import('../src/assemble.js');
  const cell = (TRACE) => {
    const lib = aqueous(['H+', 'K+', 'Cl-'], { epsr: 0 }), muCl = lib.materials.water.species['Cl-'].mu0;
    const face = { phi: 'uncharged', reactions: [{ ...half('AgCl(s) + e- = Ag(s) + Cl-', { 'AgCl(s)': muCl + FARADAY * 0.2222, 'Ag(s)': 0 }), k0: 1e-2 }] };
    return compile({
      T, library: [lib, metal('Ag')],
      regions: [
        { name: 'wireL', material: 'Ag', length: 1e-6 },
        { name: 'left', material: 'water', length: 1e-3, c0: { 'H+': 100, 'K+': TRACE, 'Cl-': 100 + TRACE } },
        { name: 'bridge', material: 'water', length: 2e-3, c0: { 'H+': TRACE, 'K+': 3500, 'Cl-': 3500 + TRACE } },
        { name: 'right', material: 'water', length: 1e-3, c0: { 'H+': 10, 'K+': TRACE, 'Cl-': 10 + TRACE } },
        { name: 'wireR', material: 'Ag', length: 1e-6 },
      ],
      interfaces: { 'wireL|left': face, 'right|wireR': face },
      contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], I: 0 }) },
      grid: { hmin: 0.2e-6, hmax: 20e-6, ratio: 1.1 },
    });
  };
  const dev = cell(1e-6), drive = { I: { right: 0 } };
  const at = atCall(internalsOf(dev).model, null, drive), model = at.model, L = model.layout, K = model.spec.speciesIndex.get('K+');
  const Vhat = model.driveSample(at.controls), start = coldStart(model, Vhat, { seeds: true }), acc = new Float64Array(2);
  // (by row: the two half-boxes either side of a face within one water share a level, so that node
  // holds their seeds' total, which is what the projection keeps there)
  const byRow = new Map();
  for (const st of L.stores) {
    if (st.of !== 'species' || st.isotherm || L.species[st.row] !== K || !(st.measure > 0)) continue;
    const X = st.inputs.map((x) => affine(x, start.u, start.uLo, Vhat, acc));
    const e = byRow.get(st.row) ?? { amount: 0, seed: 0, id: st.id };
    e.amount += st.law.value(st.params, Float64Array.from(X), new Float64Array(X.length)); e.seed += st.seed;
    byRow.set(st.row, e);
  }
  let checked = 0;
  for (const { amount, seed, id } of byRow.values()) {
    assert.ok(Math.abs(amount / seed - 1) < 1e-9, `K⁺ at ${id}: ${amount} against its seeds' ${seed} mol/m²`);
    checked++;
  }
  assert.ok(checked > 100, `${checked} K⁺ rows`);
  const s6 = ran(dev.advance({ to: 0.1, ...drive, promise: false }), 'the 1e-6 trace, from c0');
  const s4 = ran(cell(1e-4).advance({ to: 0.1, ...drive, promise: false }), 'the 1e-4 trace, from c0');
  const emf = (r) => r.terminals.right.V - r.terminals.left.V;
  assert.ok(Math.abs(emf(s6) - emf(s4)) < 5e-5, `emf ${emf(s6)} V at 1e-6, ${emf(s4)} at 1e-4`);
});

// check()'s order item solves the device with its species reversed at the state's drive; a state's
// controls name a terminal that passes nothing (a sealed end), which a call refuses to drive ("nothing
// passes it"), so on docs/templates-physiology.md's membrane template, sealed at the cell's far side, the item read '?'
// (front-docs' finding 1). It now leaves such a terminal out, as a call must.
test('check()\'s order item on a device with a sealed end: judged, not \'?\'', async () => {
  const { check, bath } = await import('../src/kit.js');
  const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T: 310.15 });
  water.species.push({ name: 'A-', z: -1, cRef: 1000 });
  water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
  const out = { 'Na+': 145, 'K+': 5, 'Cl-': 110, 'A-': 40 }, inside = { 'Na+': 12, 'K+': 140, 'Cl-': 10, 'A-': 142 };
  const r = ran(compile({
    T: 310.15, library: [water],
    regions: [{ name: 'outside', material: 'water', length: 1e-6, c0: out }, { name: 'cytoplasm', material: 'water', length: 5e-6, c0: inside }],
    interfaces: { 'outside|cytoplasm': { capacitance: { C: 0.01 }, diffuse: { epsr: 74 }, species: { 'K+': { type: 'permeability', P: 1e-8 }, 'Na+': { type: 'permeability', P: 0.04e-8 }, 'Cl-': { type: 'permeability', P: 0.45e-8 }, 'A-': 'blocked' },
      reactions: [{ equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: 50e3, ADP: 0 }, saturating: { vmax: 1.4e-7, K: { 'Na+': 25.8, 'K+': 1.5 } } }] } },
    contacts: { left: bath(out, { reference: 'Cl-' }) },
    grid: { hmin: 50e-9, hmax: 200e-9 },
  }).solve(), 'the membrane');
  const order = check(r).items.find((it) => it.name === 'order');
  assert.equal(order.ok, true, order.summary);
});

// The small three (front-docs' findings 4–6): henderson() with an argument missing threw a raw
// TypeError; describe() called the face between two regions of one strictly neutral material "donnan";
// check's conservation named an amount spanning three regions by its first ("H+ in left").
test('henderson() refuses a missing argument by its form; describe() calls one material continuing "same material"; conservation names every region an amount spans', async () => {
  const { henderson, planck, IONS, describe, check, bath } = await import('../src/kit.js');
  const { KitError } = await import('../src/kit-error.js');
  assert.throws(() => henderson(), (e) => e instanceof KitError && /^henderson\(left, right, ions, \{ T \}\): left is a solution's composition/.test(e.message));
  assert.throws(() => henderson({ 'K+': 100, 'Cl-': 100 }, { 'K+': 10, 'Cl-': 10 }), (e) => e instanceof KitError && /ions is a table of each ion's \{ z, D/.test(e.message));
  assert.throws(() => planck({ 'K+': 1, 'Cl-': 1 }, 5, IONS), (e) => e instanceof KitError && /right is a solution's composition.*got number 5/.test(e.message));
  // (and a well-formed call is the textbook's: KCl 100 | 10 mM, (2t₊ − 1)·V_T·ln 10, t₊ from IONS' D)
  const tp = IONS['K+'].D / (IONS['K+'].D + IONS['Cl-'].D);
  assert.ok(Math.abs(henderson({ 'K+': 100, 'Cl-': 100 }, { 'K+': 10, 'Cl-': 10 }, IONS) - (2 * tp - 1) * VT * Math.log(10)) < 1e-12);
  const lib = aqueous(['K+', 'Cl-'], { epsr: 0 });
  const def = { T, library: [lib], regions: [
    { name: 'left', material: 'water', length: 1e-4, c0: { 'K+': 10, 'Cl-': 10 } },
    { name: 'bridge', material: 'water', length: 1e-4, c0: { 'K+': 100, 'Cl-': 100 } },
    { name: 'frit', material: 'water', length: 1e-4, fixedCharge: -FARADAY * 5, c0: { 'K+': 100, 'Cl-': 95 } }],
  contacts: { left: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-' }) } };
  const faces = describe(def).split('\n').filter((l) => / \| /.test(l));
  assert.deepEqual(faces, ['  left | bridge: same material', '  bridge | frit: same material, its fixed charge different either side: a Donnan face (φ jumps by the Donnan potential the two charges set)']);
  // (K⁺ sealed at the bath, across all three regions, advanced: its amount is the three regions')
  const lib3 = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 }), salt = (c) => ({ 'Na+': 10, 'K+': c, 'Cl-': 10 + c });
  const sealed = compile({ T, library: [lib3], regions: [
    { name: 'left', material: 'water', length: 1e-4, c0: salt(10) }, { name: 'bridge', material: 'water', length: 1e-4, c0: salt(100) }, { name: 'frit', material: 'water', length: 1e-4, c0: salt(50) }],
  contacts: { left: bath({ 'Na+': 10, 'Cl-': 10 }, { reference: 'Cl-', sealed: ['K+'] }) } });
  const a = ran(sealed.advance({ by: 1e-3, promise: false }), 'the sealed K⁺');
  const cons = check(a, { refine: false }).items.find((it) => it.name === 'conservation');
  assert.ok(cons.ok && /in left, bridge and frit|\(the device's\)/.test(cons.summary), cons.summary);
});
