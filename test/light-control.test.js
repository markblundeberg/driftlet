// Light as a control of the call, light: 0.5 or { sun: 0.5 }, a multiple of what the definition gives:
// the same device as the definition with each flux (or rate) times that, at every verb. Checked against
// - the edit: dev.edit({ 'light/sun/flux': x·flux }), another device solving the same physics;
// - closed forms, their numbers the definition's: a lamp switched off and the photovoltage's decay at any
//   injection, its low and high injection slopes, and a slab's 1/(1 + iωτ) under a sine of light;
// - the books through a pulse: the charge collected is the photons', and the light's free energy is what
//   the pulse dissipates.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { ohmic, semiconductor, siliconSunlight, perovskiteCell, pulse, ramp, shift, check, dissipation, live, traces } from '../src/kit.js';
import { families, rng, hash } from '../bench/families.js';

const ok = (r, what = r.kind) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const close = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.max(Math.abs(a), Math.abs(b)), `${what}: ${a} against ${b} (${(Math.abs(a - b) / Math.max(Math.abs(a), Math.abs(b))).toExponential(2)}, over ${tol})`);
const threw = (fn) => { try { fn(); } catch (error) { return error; } return assert.fail('nothing thrown'); };

// --- devices
const radiative = [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }];
const silicon = () => ({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: units.um(0.5), donors: units.perCm3(1e19) }, { name: 'p', material: 'Si', length: units.um(100), acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: radiative, light: siliconSunlight(), grid: { hmin: 1e-9, hmax: 1e-6 },
});
// (two sources: a beam and a lamp in the middle)
const diode = () => ({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e18) }, { name: 'p', material: 'Si', length: 5e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }, { equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }],
  light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e6 }, lamp: { material: 'Si', rate: 1e3, from: 2e-6, to: 3e-6 } }, grid: { hmin: 1e-9, hmax: 0.2e-6 },
});
// A slab at open circuit between contacts that each take one carrier, strictly neutral, one D for both: lit
// evenly it is uniform, so its V is the quasi-Fermi levels' splitting, and its pairs' one equation is
// dΔ/dt = G − R(Δ). Radiative, R = k(Δ(n₀ + p₀) + Δ²); SRH at midgap, R = (np − n_i²)/(τp(n + n_i) + τn(p + n_i)).
const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, NA = 1e-2, D = 1e-3, gap = 24, ni = Math.exp(-gap / 2), d = 20e-6;
const p0 = NA / 2 + Math.sqrt(NA * NA / 4 + ni * ni), n0 = ni * ni / p0;
const slab = ({ rx, rate = 1, NA: doping = NA }) => ({
  T, species: [{ name: 'e-', z: -1, cRef: 1 }, { name: 'h+', z: 1, cRef: 1 }],
  materials: { abs: { epsr: 0, species: { 'e-': { D, mu0: 0 }, 'h+': { D, mu0: gap * RT } } } },
  regions: [{ name: 'abs', material: 'abs', length: d, fixedCharge: -F * doping }],
  bulkReactions: [{ equation: 'e- + h+ = 0', ...rx }],
  contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' }, right: { V: 0, terminal: 'h+', species: { 'h+': 'equilibrium' }, phi: 'bulk' } },
  light: { sun: { material: 'abs', rate } }, grid: { hmin: d / 20, hmax: d / 20 },
});
const scaledLight = (def, x) => Object.fromEntries(Object.entries(def.light).map(([n, l]) => { const k = l.rate !== undefined ? 'rate' : 'flux', by = typeof x === 'number' ? x : x[n] ?? 1; return [`light/${n}/${k}`, by * l[k]]; }));

// the readouts of two results of one steady state on two devices, to the solver's own tolerance: each
// potential to 1e-9 V, each current to 1e-9 of the largest a carrier makes there (its own round-off's scale)
function sameState(a, b, what, tol = 1e-9) {
  const big = Math.max(...Object.values(a.light).map((l) => F * l.total), ...Object.values(b.terminals).map((t) => Math.abs(t.current)), 1e-6);
  for (const t of Object.keys(b.terminals)) {
    assert.ok(Math.abs(a.terminals[t].current - b.terminals[t].current) <= tol * big, `${what}: the current at ${t}, ${a.terminals[t].current} against ${b.terminals[t].current}`);
    assert.ok(Math.abs(a.terminals[t].V - b.terminals[t].V) <= tol, `${what}: ${t}'s V, ${a.terminals[t].V} against ${b.terminals[t].V}`);
  }
  for (const s of Object.keys(b.V)) for (let g = 0; g < b.x.length; g++) if (Number.isFinite(b.V[s][g])) assert.ok(Math.abs(a.V[s][g] - b.V[s][g]) <= tol, `${what}: V(${s}) at node ${g}, ${a.V[s][g]} against ${b.V[s][g]}`);
  for (const n of Object.keys(b.light)) close(a.light[n].total, b.light[n].total, 1e-12, `${what}: light '${n}'`);
  b.bulkReactions.forEach((rx, k) => assert.ok(Math.abs(a.bulkReactions[k].total - rx.total) * F <= tol * big, `${what}: ${rx.equation}, ${a.bulkReactions[k].total} against ${rx.total}`));
}

// --- one device, two ways
test('solve at light x is the device edited to x times the light: cold and warm, held at V, open and behind R', () => {
  const litStack = (k) => families.semi(rng(hash(`semi:${k}`)));
  const cases = [['silicon cell', silicon()], ['diode with two sources', diode()], ['perovskite cell', perovskiteCell({ V: 0.5 })]];
  for (let k = 0, found = 0; found < 3 && k < 60; k++) { const c = litStack(k); if (c.def.light) { cases.push([`stack ${k}`, c.def]); found++; } }
  assert.equal(cases.length, 6, 'three lit stacks found');
  for (const [name, def] of cases) {
    const dev = compile(def), lit = dev.solve();
    if (!lit.ok) continue;
    for (const x of [0, 1e-4, 0.3, 2]) {
      const other = dev.edit(scaledLight(dev.definition, x));
      for (const drive of [{}, { I: { right: 0 } }, { V: { right: 0 }, R: { right: 1e-3 } }]) {
        const b = other.solve(drive);
        if (!b.ok) continue;
        const what = `${name}, light ${x}, ${JSON.stringify(drive)}`;
        sameState(ok(dev.solve({ light: x, ...drive }), what), b, `${what}, cold`);
        sameState(ok(dev.solve({ from: lit, light: x, ...drive }), what), b, `${what}, warm`);
      }
    }
  }
});

test('one source by name, the others as they were; what a call does not name holds what from had', () => {
  const def = diode(), dev = compile(def), a = ok(dev.solve({ light: { sun: 0.25 } }));
  sameState(a, ok(dev.edit(scaledLight(def, { sun: 0.25 })).solve()), 'the sun alone');
  assert.deepEqual(a.state.controls.light, { sun: 0.25, lamp: 1 });
  assert.deepEqual([a.light.sun.multiple, a.light.lamp.multiple], [0.25, 1]);
  const b = ok(dev.solve({ from: a, V: { right: 0.2 } }));
  sameState(b, ok(dev.edit(scaledLight(def, { sun: 0.25 })).solve({ V: { right: 0.2 } })), 'held from the state');
  const c = ok(dev.solve({ from: b, light: { lamp: 0 } }));
  assert.deepEqual(c.state.controls.light, { sun: 0.25, lamp: 0 });
  // (and across a switch of a terminal's kind, whose state moves onto the drive's own variant)
  const open = ok(dev.solve({ from: c, I: { right: 0 } }));
  assert.deepEqual(open.state.controls.light, { sun: 0.25, lamp: 0 });
  sameState(open, ok(dev.edit(scaledLight(def, { sun: 0.25, lamp: 0 })).solve({ I: { right: 0 } })), 'open');
});

test('a cold solve whose drive has to be ramped keeps the light it was given through the ramp', () => {
  // (the ramp's stages make their own controls: each has the call's light, or the last is another device's)
  const def = silicon(), dev = compile(def);
  for (const V of [-40, 0.9]) {
    const a = ok(dev.solve({ V: { right: V }, light: 0.1 })), b = ok(dev.edit(scaledLight(def, 0.1)).solve({ V: { right: V } }));
    assert.equal(a.light.sun1.multiple, 0.1);
    sameState(a, b, `ramped to ${V} V`);
  }
});

// --- light 1, and the dark
test('light 1 is the definition: a call that names it is the call that does not, to the last bit, and the state looks as it did', () => {
  for (const def of [silicon(), diode()]) {
    const dev = compile(def), a = ok(dev.solve()), b = ok(dev.solve({ light: 1 }));
    assert.deepEqual(b.state.u, a.state.u);
    assert.deepEqual(b.state.uLo, a.state.uLo);
    assert.deepEqual(b.terminals, a.terminals);
    assert.equal(a.state.controls.light, undefined);
    const run = (o) => ok(dev.advance({ from: a, V: { right: 0.3 }, by: 1e-7, ...o }));
    assert.deepEqual(run({ light: 1 }).state.u, run({}).state.u);
    assert.deepEqual(run({ light: 1 }).terminals, run({}).terminals);
  }
});

test('light 0 is dark: V_oc, every current and every reaction 0 as the edit to 0 has them, and nothing left of the lit state', () => {
  const def = diode(), dev = compile(def), lit = ok(dev.solve({ I: { right: 0 } })), dark = dev.edit(scaledLight(def, 0));
  assert.ok(lit.terminals.right.V > 0.3);
  const from = ok(dev.solve({ from: lit, light: 0 })), cold = ok(dev.solve({ light: 0 })), edited = ok(dark.solve());
  for (const r of [from, cold]) {
    assert.ok(Math.abs(r.terminals.right.V) <= 1e-9, `V_oc ${r.terminals.right.V}`);
    assert.deepEqual([r.light.sun.total, r.light.lamp.total], [0, 0]);
    const split = r.V['h+'].map((v, g) => v - r.V['e-'][g]);
    assert.ok(Math.max(...split.map(Math.abs)) <= 1e-9, `the levels split by ${Math.max(...split.map(Math.abs))} V`);
  }
  const worst = (r) => Math.max(...Object.values(r.terminals).map((t) => Math.abs(t.current)));
  assert.ok(worst(cold) <= 10 * worst(edited) + 1e-12, `dark currents ${worst(cold)}, the edit's ${worst(edited)}`);
  // back on: the lit state again
  sameState(ok(dev.solve({ from, light: 1 })), lit, 'lit again');
});

test('light 0 conserves what the dark device conserves: a sealed species only the light makes, and one only another does', () => {
  const X = { ...slab({ rx: { kf: { abs: 1e8 } } }) };
  X.species = [...X.species, { name: 'X', z: 0, cRef: 1 }, { name: 'Y', z: 0, cRef: 1 }];
  X.materials = { abs: { epsr: 0, species: { ...X.materials.abs.species, X: { D, mu0: 0 }, Y: { D, mu0: 0 } } } };
  X.regions = [{ ...X.regions[0], c0: { 'e-': n0, 'h+': p0, X: 1, Y: 2 } }];
  X.light = { sun: { material: 'abs', rate: 1, makes: { X: 1 } }, lamp: { material: 'abs', rate: 1, makes: { Y: 1 } } };
  const dev = compile(X), dark = dev.edit({ 'light/sun/rate': 0, 'light/lamp/rate': 0 }).solve();
  const off = ok(dev.solve({ light: 0 }));
  assert.deepEqual(off.amounts.map((a) => [a.label, a.closed]), ok(dark).amounts.map((a) => [a.label, a.closed]));
  off.amounts.forEach((a, k) => close(a.amount, dark.amounts[k].amount, 1e-12, a.label));
  // (and an advance's state holds the same amounts as laws, which check() reads a cold start's against)
  assert.equal(ok(dev.advance({ from: off, by: 1e-9 })).state.targets.length, 2);
  // (lit, X piles up without end, and there is no steady state to find)
  assert.equal(dev.solve({ light: { lamp: 0 } }).ok, false);
  // a flash of one makes exactly its photons' worth, and then, dark, a solve keeps it; so with the other, whose
  // amount is the one conserved while the first is on
  const flash = ok(dev.advance({ from: off, light: { sun: pulse({ width: 1e-6, amplitude: 1 }) }, by: 2e-6 }));
  assert.equal(flash.state.targets.length, 2);
  assert.ok(check(flash).items.find((i) => i.name === 'conservation').ok !== false);
  const kept = ok(dev.solve({ from: flash, light: 0 }));
  close(kept.c.X[3], 1 + 1e-6, 1e-12, 'X');
  close(kept.c.Y[3], 2, 1e-12, 'Y');
  const second = ok(dev.advance({ from: kept, light: { sun: 0, lamp: 1 }, by: 1e-6 })), rest = ok(dev.solve({ from: second, light: 0 }));
  close(rest.c.X[3], 1 + 1e-6, 1e-12, 'X after the lamp');
  close(rest.c.Y[3], 2 + 1e-6, 1e-12, 'Y after the lamp');
});

// --- in time, against the edit and the carry
test('a transient stepped in light is the carried one: lamp off, lamp to half, at a held V and open', () => {
  // (the perovskite's, whose vacancies make each call a second's work, held alone)
  for (const [name, def, by, drives] of [['diode', diode(), 1e-7, [{}, { I: { right: 0 } }]], ['perovskite cell', perovskiteCell({ V: 0.5 }), 1e-6, [{}]]]) {
    const dev = compile(def);
    for (const drive of drives) {
      const from = ok(dev.solve(drive));
      for (const x of name === 'diode' ? [0, 0.5] : [0]) {
        const other = dev.edit(scaledLight(dev.definition, x)), opts = { by };
        const a = ok(dev.advance({ from, light: x, ...opts })), b = ok(other.advance({ from: ok(other.carry(from)), ...opts }));
        const what = `${name} ${JSON.stringify(drive)} to ${x}`, big = Math.max(1e-2, Math.abs(from.terminals.right.current));
        assert.ok(Math.abs(a.terminals.right.current - b.terminals.right.current) <= 2 * 3e-3 * big, `${what}: ${a.terminals.right.current} against ${b.terminals.right.current} A/m²`);
        assert.ok(Math.abs(a.terminals.right.V - b.terminals.right.V) <= 2 * 3e-3 * 0.026, `${what}: ${a.terminals.right.V} against ${b.terminals.right.V} V`);
        assert.equal(a.impulses, undefined, `${what}: a light passes no impulse`);
        // (and no more work than the carried state's run)
        const tries = (r) => r.diagnostics.accepted + r.diagnostics.rejected;
        assert.ok(tries(a) <= tries(b) + 2, `${what}: ${tries(a)} steps tried, the carried run ${tries(b)}`);
      }
    }
  }
});

test('a waveform of light: its steps and corners are landed on, at a jump the two sides are its own, and frames are the straight run', () => {
  const dev = compile(slab({ rx: { kf: { abs: 1e8 } } })), dark = ok(dev.solve({ light: 0, I: { right: 0 } }));
  const w = pulse({ start: 1e-7, width: 2e-7, amplitude: 1, base: 0 });
  const r = ok(dev.advance({ from: dark, light: { sun: w }, to: 5e-7, record: { times: [0.5e-7, 2e-7, 4e-7] } }));
  assert.deepEqual(r.trace.light.sun.multiple.slice(1, 4), [0, 1, 0]);
  assert.equal(r.light.sun.multiple, 0);
  // the pairs made: on for 2e-7 s, less what recombined
  const at = (t) => ok(dev.advance({ from: dark, light: w, to: t, rtol: 1e-6 }));
  close(at(1.5e-7).c['e-'][2] - dark.c['e-'][2], 1 * 0.5e-7, 0.06, 'half way up (τ = 1 µs takes 2.5%)');
  close(at(1e-7).c['e-'][2], dark.c['e-'][2], 1e-9, 'a call ending on the jump ends on its left');
  let s = dark;
  for (let k = 1; k <= 10; k++) s = ok(dev.advance({ from: s, light: w, to: k * 0.5e-7, rtol: 1e-5 }));
  close(s.terminals.right.V, at(5e-7).terminals.right.V, 1e-4, 'ten frames against one call');
  const line = ok(dev.advance({ from: dark, light: ramp({ from: 0, to: 2, duration: 1e-6 }), to: 0.5e-6 }));
  close(line.light.sun.multiple, 1, 1e-12, 'half way along a ramp to 2');
});

// --- closed forms
// V and its rate from the pairs' own equation, at any injection
const ofV = (V, a0, b0) => { const np = a0 * b0 * Math.exp(V / VT), s = a0 + b0; return (-s + Math.sqrt(s * s + 4 * (np - a0 * b0))) / 2; };
test('a lamp switched off at open circuit: V falls at (RT/F)·R(Δ)·(1/n + 1/p), RT/F over τ in low injection and 2RT/F over τn + τp in high', () => {
  const tau = { tauN: 2e-6, tauP: 3e-6 }, R = (x) => ((n0 + x) * (p0 + x) - ni * ni) / (tau.tauP * (n0 + x + ni) + tau.tauN * (p0 + x + ni));
  const dev = compile(slab({ rx: { srh: { abs: tau } } }));
  for (const [light, span, slope, tol] of [[5, 8e-6, VT / tau.tauN, 0.01], [1e8, 10e-6, (2 * VT) / (tau.tauN + tau.tauP), 0.01]]) {
    const lit = ok(dev.solve({ light, I: { right: 0 } })), n = 40, times = Array.from({ length: n }, (_, k) => ((k + 1) * span) / n);
    close(R(ofV(lit.terminals.right.V, n0, p0)), light, 1e-9, 'lit, the pairs made recombine');
    const run = ok(dev.advance({ from: lit, light: 0, by: span, rtol: 1e-6, record: { times } })), V = run.trace.terminals.right.V, t = run.trace.t;
    // dV/dt between records (centred) against the pairs' own, at the V there
    const rate = (v) => { const x = ofV(v, n0, p0); return -VT * R(x) * (1 / (n0 + x) + 1 / (p0 + x)); };
    for (let k = 2; k < V.length - 2; k += 6) close((V[k - 2] - 8 * V[k - 1] + 8 * V[k + 1] - V[k + 2]) / (12 * (t[k + 1] - t[k])), rate(V[k]), 2e-4, `light ${light}: dV/dt at ${t[k]} s`);
    const mid = V.length >> 1;
    close((V[mid] - V[mid + 4]) / (t[mid + 4] - t[mid]), slope, tol, `light ${light}: the textbook slope`);
  }
});

test('a slab under a sine of light answers 1/(1 + iωτ): its size and its phase', () => {
  // linear about a steady light: the pairs' rate constant there, k(n₀ + p₀ + 2Δ)
  const k = 1e8, dev = compile(slab({ rx: { kf: { abs: k } } })), base = ok(dev.solve({ I: { right: 0 } })), x0 = base.c['e-'][5] - n0, tau = 1 / (k * (n0 + p0 + 2 * x0));
  const N = 64;
  for (const wt of [0.3, 1, 3]) {
    const P = (2 * Math.PI * tau) / wt, cycles = Math.ceil(4 * wt / Math.PI) + 3, a = 1e-3;
    // (a wave straight between N points a period: its first harmonic is what a linear response answers to)
    const wave = { t: Array.from({ length: cycles * N + 1 }, (_, j) => (j * P) / N), values: Array.from({ length: cycles * N + 1 }, (_, j) => 1 + a * Math.sin((2 * Math.PI * j) / N)) };
    const times = wave.t.slice(-N - 1, -1);
    const r = ok(dev.advance({ from: base, light: wave, to: wave.t.at(-1), rtol: 1e-5, record: { times, probes: [{ x: d / 2, species: 'e-', quantity: 'c' }] } }));
    const y = r.trace.t.map((t, j) => [t, r.trace.probes[0][j]]).filter(([t]) => times.includes(t));
    assert.equal(y.length, N);
    let re = 0, im = 0; // Σ y·e^{−iωt}·2/N, against −i·a·shape·G·τ/(1 + iωτ)
    for (const [t, v] of y) { re += ((v - n0 - x0) * Math.cos((2 * Math.PI * t) / P) * 2) / N; im -= ((v - n0 - x0) * Math.sin((2 * Math.PI * t) / P) * 2) / N; }
    const shape = (Math.sin(Math.PI / N) / (Math.PI / N)) ** 2, size = Math.hypot(re, im), lag = -(Math.atan2(im, re) + Math.PI / 2);
    close(size, (a * shape * tau) / Math.sqrt(1 + wt * wt), 2e-3, `ωτ ${wt}: the size`);
    assert.ok(Math.abs(lag - Math.atan(wt)) < 3e-3, `ωτ ${wt}: it lags by ${lag}, atan ωτ is ${Math.atan(wt)}`);
  }
});

// --- the books through a pulse
test('every pair a flash makes is collected where nothing recombines: the charge passed is F times the photons', () => {
  const def = slab({ rx: { kf: { abs: 0 } } }), dev = compile(def);
  const dark = ok(dev.advance({ light: 0, by: 0 }));
  const w = pulse({ start: 0, width: 1e-7, amplitude: 0.7, rise: 1e-8 }), photons = d * w.t.reduce((q, t, k) => (k ? q + ((t - w.t[k - 1]) * (w.values[k] + w.values[k - 1])) / 2 : 0), 0); // (∫ of the wave, at rate 1)
  const r = ok(dev.advance({ from: dark, light: w, by: 2e-5, rtol: 1e-5, record: { times: [1e-5] } }));
  for (const [t, sign] of [['left', 1], ['right', -1]]) close(sign * r.trace.total[t], F * photons, 1e-6, `the charge at ${t}`);
});

test("a pulse's energy: what the light brings in at the pairs' levels is what the cell dissipates, back at rest", () => {
  const dev = compile(diode()), rest = ok(dev.solve({ light: 0 })), w = pulse({ width: 4e-9, amplitude: 1, rise: 1e-9 });
  const vol = rest.x.map((x, g, X) => ((g < X.length - 1 && rest.region[g + 1] === rest.region[g] ? X[g + 1] - x : 0) + (g > 0 && rest.region[g - 1] === rest.region[g] ? x - X[g - 1] : 0)) / 2);
  const power = (r) => {
    const split = r.mu['e-'].map((m, g) => m + r.mu['h+'][g]);
    const into = Object.values(r.light).reduce((q, l) => q + l.rate.reduce((s, v, g) => s + (v || 0) * vol[g] * split[g], 0), 0);
    let lost = r.bulkReactions[0].rate.reduce((s, v, g) => s + (v || 0) * vol[g] * split[g], 0);
    for (const s of ['e-', 'h+']) for (let g = 0; g < r.x.length - 1; g++) if (Number.isFinite(r.flux[s][g])) lost += r.flux[s][g] * (r.mu[s][g] - r.mu[s][g + 1]);
    return [into, lost];
  };
  let s = rest, t = 0, In = 0, Out = 0, last = power(rest);
  for (let h = 1e-11; t < 2e-6; ) {
    // (a frame a step, short at the pulse's corners and growing after it)
    const corner = [1e-9, 5e-9, 6e-9].find((c) => c > t * (1 + 1e-9)) ?? Infinity, to = t + h >= corner * (1 - 1e-9) ? corner : t + h;
    const r = ok(dev.advance({ from: s, light: w, to, promise: false, rtol: 1e-4 })), now = power(r);
    In += ((now[0] + last[0]) / 2) * (to - t); Out += ((now[1] + last[1]) / 2) * (to - t);
    h = to === corner ? 1e-11 : Math.min(h * 1.05, 2e-8); t = to; s = r; last = now;
  }
  assert.ok(In > 0);
  close(Out, In, 5e-3, 'dissipated against brought in');
});

// --- the other verbs, and the kit
test('impedance, stability, branch, dissipation and check read the light of the state', () => {
  const def = diode(), dev = compile(def), other = dev.edit(scaledLight(def, 0.3));
  const a = ok(dev.solve({ light: 0.3, V: { right: 0.3 } })), b = ok(other.solve({ V: { right: 0.3 } }));
  const za = ok(dev.impedance({ from: a, f: [1, 1e6, 1e9] })), zb = ok(other.impedance({ from: b, f: [1, 1e6, 1e9] }));
  for (let k = 0; k < 3; k++) { close(za.Z.re[k], zb.Z.re[k], 1e-7, 'Re Z'); close(za.Z.im[k], zb.Z.im[k], 1e-7, 'Im Z'); }
  const sa = ok(dev.stability({ from: a, modes: 2 })), sb = ok(other.stability({ from: b, modes: 2 }));
  assert.equal(sa.verdict, 'stable');
  close(sa.modes[0].re, sb.modes[0].re, 1e-7, 'the slowest mode');
  const pa = ok(dev.branch({ from: a, to: 0.5, stability: false })), pb = ok(other.branch({ from: b, to: 0.5, stability: false }));
  sameState(dev.solve({ from: pa }), other.solve({ from: pb }), "the branch's end");
  assert.ok(pa.points.every((p) => p.state.controls.light.sun === 0.3), 'every point at the light');
  const da = dissipation(a), db = dissipation(b);
  close(da.input[0].power, db.input[0].power, 1e-9, "the light's power");
  assert.ok(Math.abs(da.residual) <= 1e-9 * da.scale, `the book's residual ${da.residual}`);
  const c = check(a);
  assert.ok(c.ok, c.summary);
  const e = check(b);
  assert.equal(c.gridErrors.trust, e.gridErrors.trust);
  close(c.gridErrors.terminals.right.current, e.gridErrors.terminals.right.current, 1e-3, "the grid's error in the current");
});

// (at equilibrium in the dark, detailed balance decides stability, and the light's channels, off, have no part in it)
test('in the dark at equilibrium, on a plane, a wire and a sphere: stable as the edit to 0 says, the same modes and impedance', () => {
  for (const geometry of [undefined, { type: 'cylindrical', r0: 1e-6 }, { type: 'spherical', r0: 1e-6 }]) {
    const dev = compile({ ...diode(), ...(geometry && { geometry }) }), other = dev.edit(scaledLight(dev.definition, 0)), what = geometry?.type ?? 'planar';
    const a = ok(dev.solve({ light: 0 })), b = ok(other.solve()), sa = ok(dev.stability({ from: a })), sb = ok(other.stability({ from: b }));
    assert.equal(sa.verdict, 'stable', what); assert.equal(sb.verdict, 'stable', what);
    close(sa.modes[0].re, sb.modes[0].re, 1e-9, `${what}: the slowest mode`);
    const f = [1e3, 1e8], za = ok(dev.impedance({ from: a, f })), zb = ok(other.impedance({ from: b, f }));
    f.forEach((_, k) => close(za.Z.re[k], zb.Z.re[k], 1e-9, `${what}: Re Z`));
  }
});
test('edit, carry and regrid keep the light: by name, an added source at its definition', () => {
  const dev = compile(diode()), a = ok(dev.solve({ light: { sun: 0.2, lamp: 3 } }));
  const thick = dev.edit({ 'regions/p/length': 6e-6 }), b = ok(thick.solve({ from: ok(thick.carry(a)) }));
  assert.deepEqual(b.state.controls.light, { sun: 0.2, lamp: 3 });
  const fine = dev.regrid({ hmin: 0.7e-9, hmax: 0.1e-6 });
  assert.deepEqual(ok(fine.carry(a)).state.controls.light, { sun: 0.2, lamp: 3 });
  const swapped = dev.edit({ light: { extra: { material: 'Si', rate: 5 }, sun: { material: 'Si', flux: 1e-3, alpha: 1e6 } }, 'light/lamp': undefined });
  assert.deepEqual(ok(swapped.carry(a)).state.controls.light, { extra: 1, sun: 0.2 });
});

test('a state saved before light was a control loads as light 1', () => {
  const dev = compile(diode()), a = ok(dev.advance({ from: ok(dev.solve({ V: { right: 0.1 } })), V: { right: 0.2 }, by: 1e-8 }));
  const s = structuredClone(a.state), old = { ...s, driveSample: s.driveSample.slice(0, 2), history: { ...s.history, previous: { ...s.history.previous, V: s.history.previous.V.slice(0, 2) } } };
  const go = (from) => ok(dev.advance({ from, by: 1e-8 }));
  assert.deepEqual(go(old).terminals, go(s).terminals);
  assert.deepEqual(ok(dev.solve({ from: old })).terminals, ok(dev.solve({ from: s })).terminals);
  const r = ok(dev.solve({ V: { right: 0.1 } })).state, o = { ...structuredClone(r), driveSample: r.driveSample.slice(0, 2) };
  assert.deepEqual(ok(dev.impedance({ from: o, f: 1e3 })).Z, ok(dev.impedance({ from: r, f: 1e3 })).Z);
  assert.equal(ok(dev.stability({ from: o })).verdict, 'stable');
  assert.equal(ok(dev.branch({ from: o, to: 0.2, stability: false })).end, ok(dev.branch({ from: r, to: 0.2, stability: false })).end);
});

// --- what is refused, and what is said
test('a wrong light names what to write', () => {
  const dev = compile(diode()), dark = compile({ ...diode(), light: undefined });
  const say = (o, re, d = dev) => { for (const call of [() => d.solve(o), () => d.advance({ by: 1e-9, ...o })]) { const e = threw(call); assert.equal(e.name, 'CallError'); assert.match(e.message, re); } };
  say({ light: -0.5 }, /light must be a multiple of the definition's light, a number ≥ 0 \(1 is the definition, 0 is dark\)/);
  say({ light: { sun: NaN } }, /light\.sun must be a multiple/);
  say({ light: { sun: '1' } }, /light\.sun must be a multiple/);
  say({ light: { moon: 1 } }, /light\.moon: no light 'moon' \(this device has sun, lamp\)/);
  say({ light: 0.5 }, /this device has no light.*light: \{ sun: \{ material, flux, alpha \} \}/, dark);
  assert.match(threw(() => dev.solve({ light: pulse({ width: 1, amplitude: 1 }) })).message, /solve: light: a waveform is a control of advance\(\)/);
  assert.match(threw(() => dev.advance({ by: 1, light: { sun: pulse({ width: 1, amplitude: -1 }) } })).message, /light\.sun\.values\[1\] must be a multiple/);
  // a source the definition leaves dark: no multiple of 0 lights it
  const off = dev.edit({ 'light/sun/flux': 0 });
  assert.match(threw(() => off.solve({ light: { sun: 0.5 } })).message, /light\.sun: its flux is 0 in the definition, so every multiple of it is dark/);
  ok(off.solve({ light: 0.5 })); // (the lamp still takes it)
  ok(off.solve({ light: { sun: 0 } }));
});

test('a waveform of light dropped by the next call, or over before it, is said as a terminal’s is', () => {
  const dev = compile(slab({ rx: { kf: { abs: 1e8 } } })), dark = ok(dev.solve({ light: 0, I: { right: 0 } })), w = pulse({ start: 1e-7, width: 3e-7, amplitude: 1 });
  const codes = (r) => r.warnings.map((x) => x.code);
  const a = ok(dev.advance({ from: dark, light: w, to: 2e-7 })), b = ok(dev.advance({ from: a, by: 1e-8 }));
  const said = b.warnings.find((x) => x.code === 'advance.waveform-dropped');
  assert.equal(said?.where, 'light.sun');
  assert.match(said.message, /Pass the wave again, light: \{ sun: wave \}/);
  assert.equal(b.light.sun.multiple, 1);
  assert.ok(!codes(ok(dev.advance({ from: a, light: w, by: 1e-8 }))).includes('advance.waveform-dropped'));
  const late = ok(dev.advance({ from: a, light: w, to: 1e-6 }));
  assert.ok(codes(ok(dev.advance({ from: late, light: w, by: 1e-7 }))).includes('advance.past-waveform'));
  assert.ok(!codes(ok(dev.advance({ from: late, light: shift(w, late), by: 1e-7 }))).includes('advance.past-waveform'));
});

test('live.set({ light }) is a warm solve on the same device, merged with the drive and kept by an edit', async () => {
  const lv = live(diode()), first = (await lv.ready).result, was = lv.device;
  const a = await lv.set({ light: 0.3 });
  assert.equal(a.info.start, 'from');
  assert.equal(lv.device, was, 'no recompile');
  assert.equal(a.result.light.sun.multiple, 0.3);
  const [, b] = await Promise.all([lv.set({ light: { sun: 0.5 } }), lv.set({ V: { right: 0.2 } })]);
  assert.deepEqual([b.result.light.sun.multiple, b.result.light.lamp.multiple, b.result.terminals.right.V], [0.5, 0.3, 0.2]);
  const c = await lv.edit({ 'regions/p/length': 6e-6 });
  assert.deepEqual([c.result.light.sun.multiple, c.result.light.lamp.multiple], [0.5, 0.3]);
  assert.match((await lv.set({ light: -1 })).info.error, /light must be a multiple/);
  assert.match((await lv.set({ light: { moon: 1 } })).info.error, /no light 'moon'/);
  lv.close();
  assert.ok(first.ok);
});

test('a light tick is one warm solve: no compile, and no more Newton than a voltage tick', () => {
  const dev = compile(silicon()), lit = ok(dev.solve());
  let light = 0, volts = 0, s = lit, v = lit;
  for (let k = 0; k < 10; k++) {
    s = ok(dev.solve({ from: s, light: 0.5 + 0.45 * Math.sin(k / 3) })); light += s.diagnostics.iterations;
    v = ok(dev.solve({ from: v, V: { right: 0.2 + 0.1 * Math.sin(k / 3) } })); volts += v.diagnostics.iterations;
  }
  assert.ok(light <= 1.5 * volts, `${light} iterations against ${volts}`);
});
