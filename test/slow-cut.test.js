// A part of a device only very slow flows reach (src/slow-cut.js): found where every row and every other check passes,
// solved for, or refused. The criterion and the elimination are Astra's, the cases that break a simpler repair Neon's
// (13 Dec 2026).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { newton, solve } from '../src/steady.js';
import { solution } from '../src/readout.js';
import { slowCut } from '../src/slow-cut.js';
import { plainly } from '../src/refusals.js';
import { named } from '../src/names.js';
import { compile as compilePublic, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { families, hash, rng } from '../bench/families.js';
import { draw, truthGap, RT, Vt } from './film-stacks.js';
import { endless } from './endless-fixtures.js';
import { problems } from './page-words.js';
import { coded } from '../src/plain-words.js';

// The verdict itself, on small random balances: 3 boxes, 4 to 9 channels of one to three ends in integers, rates and
// widths small integers, so every sum is exact. The oracle: the balances the widths allow are a zonotope, and a point is
// outside a full-dimensional one exactly where a facet's normal says so; with three boxes every facet's normal is the
// cross product of two columns.
test('the verdict against every facet, on random small balances', () => {
  const r = rng(5), seen = { covered: 0, fail: 0, undecided: 0 }, by = { forest: 0, elimination: 0 };
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  for (let k = 0; k < 3000; k++) {
    const m = 4 + Math.floor(r.u(0, 6)), cols = [];
    for (let j = 0; j < m; j++) {
      const c = [0, 0, 0], ends = r.pick([1, 2, 2, 2, 3]), from = Math.floor(r.u(0, 3));
      for (let e = 0; e < ends; e++) c[(from + e) % 3] = r.pick(ends === 2 && r.chance(0.7) ? [[1, -1][e]] : [-2, -1, 1, 2]);
      cols.push(c);
    }
    const rate = cols.map(() => Math.round(r.u(-5, 5))), most = r.pick([2, 5, 12]), width = cols.map(() => (r.chance(0.08) ? Infinity : Math.round(r.u(0, most))));
    const normals = cols.flatMap((a, i) => cols.slice(i + 1).map((b) => cross(a, b))).filter((w) => w.some(Boolean));
    if (!normals.some((w) => cols.some((c) => dot(w, c) !== 0))) continue; // (the columns don't span: no facets)
    const gap = (w) => { let sum = 0, allowed = 0; cols.forEach((c, j) => { const a = dot(w, c); if (a) { sum += a * rate[j]; allowed += Math.abs(a) * width[j]; } }); return [sum, allowed]; };
    const truly = normals.some((w) => { const [sum, allowed] = gap(w); return Math.abs(sum) > allowed; }) ? 'fail' : 'covered';
    const channels = cols.map((c, j) => { const rows = [0, 1, 2].filter((i) => c[i]), nu = rows.map((i) => c[i]); return { carries: 'species', rows, stoich: nu, nu, index: j, scale: 1, slot: width[j] === Infinity ? 0 : -1, law: {}, inputs: [] }; });
    // (a free channel is a multiplier, its rate its slot's: each one its own)
    const u = []; channels.forEach((c, j) => { if (c.slot === 0) { c.slot = u.length; u.push(rate[j]); } });
    const v = slowCut({ channels, n: 3, kind: [] }, u, { rate, slopes: [] }, { relative: 0, level: 0, velocity: new Map(), more: () => width, sharp: { relative: 0, level: 0, velocity: 0, off: Infinity } });
    seen[v.status]++;
    if (v.by) by[v.by]++;
    if (v.status === 'undecided') continue;
    assert.equal(v.status, truly, JSON.stringify({ cols, rate, width, v }));
    if (v.status === 'fail') {
      const w = [0, 0, 0]; v.rows.forEach((i, q) => { w[i] = v.weights[q]; });
      const [sum, allowed] = gap(w);
      assert.ok(Math.abs(sum) > allowed && sum === v.gap && allowed === v.allowed, JSON.stringify({ w, sum, allowed, v }));
    }
  }
  // (these are drawn near the limit, where a third are left undecided; no film stack or ordinary device was)
  assert.ok(seen.fail > 500 && by.forest > 200 && by.elimination > 200, JSON.stringify({ seen, by }));
  assert.ok(seen.undecided < seen.fail + seen.covered, JSON.stringify(seen));
});

test('at the bottom of the doubles a witness is no proof: undecided', () => {
  const channels = [0, 1].map((j) => ({ carries: 'species', rows: [0], stoich: [1], nu: [1], index: j, scale: 1, slot: -1, law: {}, inputs: [] }));
  const of = (s) => slowCut({ channels: channels.map((c) => ({ ...c })), n: 1, kind: [] }, [], { rate: [3 * s, -s], slopes: [] }, { relative: 1e-6, level: 0, velocity: new Map(), more: () => [0, 0], sharp: { relative: 0, level: 0, velocity: 0, off: 0 } }).status;
  assert.equal(of(1e-280), 'fail');
  assert.equal(of(1e-300), 'undecided');
  assert.equal(of(Number.MIN_VALUE), 'undecided');
});

// Stacks 2.7.0 called steady with a film where the cold start put it, 0.01 to 16 RT off (217 with an errorBound): each now
// right. 47 and 21 hide two parts; 217's levels start 16 RT away; 27, 47, 72, 94, 141 and 187 are charged.
const FROZEN = [10, 21, 27, 47, 56, 72, 94, 111, 132, 141, 149, 187, 217, 245, 255];
test('films that stayed at the cold start come to the levels of their network', () => {
  let parts = 0;
  for (const seed of FROZEN) {
    const { def, info } = draw(seed), m = compile(def), r = solve(m, null, {});
    assert.ok(r.ok, `${seed}: ${r.reason}`);
    const gap = truthGap(m, r.state, def, info);
    assert.ok(gap.worst < 1e-7, `${seed}: ${gap.worst} RT off at ${gap.where}`);
    if (r.state.errorBound) assert.ok(gap.worst <= r.state.errorBound, `${seed}: ${gap.worst} past its bound`);
    assert.ok(r.diagnostics.slowParts >= 1, `${seed}: solved for no part`);
    parts = Math.max(parts, r.diagnostics.slowParts);
  }
  assert.ok(parts >= 2, 'and one of them hides two');
});

// Stacks where an older check sees the imbalance first (a stretch's flux, the slow processes) and every start is refused:
// solve's last resort goes on from the state refused. 1231, 1245 and 402 and the rest, each right by its network.
test('films an older check refuses: solved for from the state it refused, at the levels of their network', () => {
  for (const seed of [15, 18, 20, 63, 74, 402, 800, 852, 1231, 1245]) {
    const { def, info } = draw(seed), m = compile(def), r = solve(m, null, {});
    assert.ok(r.ok, `${seed}: ${r.reason}`);
    assert.equal(r.diagnostics.mended, true, `${seed}`);
    assert.ok(r.diagnostics.slowParts >= 1, `${seed}`);
    const gap = truthGap(m, r.state, def, info);
    assert.ok(gap.worst < 1e-7, `${seed}: ${gap.worst} RT off at ${gap.where}`);
  }
});

// A device of bench's the last resort answers, and shouldn't be believed: a Zn electrode whose mu0 puts 5e28 mol/L of Zn(OH)₂
// beside it. The answer is the model's all the same, a binary salt's diffusion between its ends: I = z₊F·D₊(1 + z₊/|z₋|)·Δc/L.
test('an ordinary cell the last resort answers carries its closed-form current, says its salt isn\'t real, and no years', () => {
  const { def, plan } = families.cell(rng(hash('cell') + 4)), dev = compilePublic(def), r = dev.solve({ from: dev.solve(), V: { right: plan.V } });
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.mended, true);
  // (c beside the electrode, by hand: Zn²⁺ at the metal's 0 V, OH⁻ at the bath's −F·V, blocked and so flat, and 2c of it)
  const { 'Zn2+': zn, 'OH-': oh } = def.library[0].materials.water.species, RT300 = GAS_CONSTANT * 300;
  const c = 1000 * Math.cbrt(Math.exp((-zn.mu0 + 2 * (-FARADAY * plan.V - oh.mu0)) / RT300) / 4), I = (2 * FARADAY * zn.D * 3 * c) / def.regions[0].length;
  assert.ok(Math.abs(r.c['Zn2+'][0] / c - 1) < 1e-6, `${r.c['Zn2+'][0]} mol/m³ for ${c}`);
  assert.ok(Math.abs(r.terminals.left.current / I - 1) < 5e-3, `${r.terminals.left.current} for ${I}`); // (its cells by the bath too long by 0.3%)
  assert.ok(r.warnings.some((w) => w.code === 'statistics.concentrated'));
  assert.ok(!r.warnings.some((w) => w.code === 'solve.slow'));
});

// The other side: where there is no steady state, none is found, whichever part is solved for. (How each has none is
// the fixture's: a source nothing takes up, or a current past what diffusion carries.)
test('a device with no steady state stays refused', () => {
  for (const [kind, seeds] of Object.entries({ limit: [0], made: [0, 2, 4], half: [0, 2], holes: [0], starved: [0, 2] })) {
    for (const seed of seeds) {
      const { def, call } = endless[kind](rng(seed * 7919 + 13)), r = compilePublic(def).solve(call);
      assert.equal(r.ok, false, `${kind} ${seed}: answered`);
      assert.match(r.code, kind === 'limit' ? /^(solve\.(not-found|unverified|slow)|limit\.depleted)$/ : /^steady\.filling$/, `${kind} ${seed}: ${r.reason}`);
    }
  }
});

// A bound is read off the last correction, which is as blind to a slow part's level as the rows. Stack 406 came back 2.8e-7
// RT off under a bound of 2e-8, every check passing at its width, and 2452 2.7e-8 off: the refinement solves for the part.
test('a bound holds where a slow part is nearly right', () => {
  for (const seed of [406, 2452]) {
    const { def, info } = draw(seed), m = compile(def), r = solve(m, null, {});
    assert.ok(r.ok, r.reason);
    const gap = truthGap(m, r.state, def, info);
    assert.ok(r.state.errorBound, `${seed}: ${r.diagnostics.unbounded}`);
    assert.ok(gap.worst <= r.state.errorBound / 10, `${seed}: ${gap.worst} RT off at ${gap.where}, bound ${r.state.errorBound}`);
  }
  // (and one run alone, which refines nothing, says how far off it is, and promises nothing: the network's 2.77e-7)
  const { def, info } = draw(406), m = compile(def), whole = solve(m, null, {}), off = { ...whole.state, u: Float64Array.from(whole.state.u) };
  for (let k = 0; k < m.layout.n; k++) if (['B', 'C'].includes(m.spec.species[m.layout.species[k]]?.name) && m.spec.grid.nodeRegion[m.layout.node[k]] === 0) off.u[k] += 2.77e-7;
  const r = newton(m, off, {});
  assert.ok(r.ok && !r.state.errorBound, r.reason ?? 'bounded');
  assert.ok(Math.abs(r.diagnostics.slowOff / truthGap(m, r.state, def, info).worst - 1) < 0.1, `${r.diagnostics.slowOff} said`);
});

test('random stacks: the network\'s levels, or refused', () => {
  const seen = { right: 0, refused: 0 }, N = 12;
  for (let seed = 2000; seed < 2000 + N; seed++) {
    const { def, info } = draw(seed), m = compile(def), r = solve(m, null, {});
    if (!r.ok) { seen.refused++; continue; }
    const gap = truthGap(m, r.state, def, info);
    assert.ok(gap.worst < 1e-6, `${seed}: ok, ${gap.worst} RT off at ${gap.where}`);
    seen.right++;
  }
  // (most are answered; which of the rest refuse turns on the last digits, and so on the node running it)
  assert.ok(seen.right >= N / 2, JSON.stringify(seen));
});

// two films of three species, A held at both ends; B and C's barrier H RT high
const sp = { D: 1e-9, mu0: 0, cRef: 1000 };
const films = ({ H = 60, rx, more = {}, contacts, ends = [-5, -7] }) => {
  const c0 = { A: 1, B: 0.5, C: 0.5, ...more }, names = Object.keys(c0), full = { epsr: 10, species: Object.fromEntries(names.map((n) => [n, sp])) };
  const barrier = { epsr: 10, species: Object.fromEntries(names.map((n) => [n, n === 'B' || n === 'C' ? { ...sp, mu0: H * RT } : sp])) }, cb = { ...c0, B: 0.5 * Math.exp(-H), C: 0.5 * Math.exp(-H) };
  const hold = (mu) => ({ V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: mu * RT } } });
  return { T: 298.15, species: names.map((name) => ({ name, z: 0 })), materials: { film1: full, barrier, film3: full },
    regions: [{ name: 'film1', material: 'film1', length: 1e-7, c0 }, { name: 'barrier', material: 'barrier', length: 1e-7, c0: cb }, { name: 'film3', material: 'film3', length: 1e-7, c0 }], interfaces: Array(2).fill({ dipole: 0 }),
    bulkReactions: rx.map(([equation, a, b]) => ({ equation, kf: { film1: a, film3: b } })), contacts: contacts ?? { left: hold(ends[0]), right: hold(ends[1]) } };
};

// Where the film's fast reaction is 2 B = C, what it conserves is B + 2C, and the part's rows are weighed 1 and 2. Film 1 is
// uniform (to 1e-5: its fast reaction is that much slower than its diffusion), so its one unknown b = e^{μ_B/RT}, C's being b²,
// solves the part's balance by hand: k·(ā − b) + 2k·(ā − b²) = the leak through the barrier, ā A's mean activity there.
test('a part weighed 1 and 2 (2 B = C fast): its level is its scalar balance\'s', () => {
  for (const H of [50, 60]) {
    const m = compile(films({ H, rx: [['A = B', 1e-18, 1], ['A = C', 1e-18, 1], ['2 B = C', 1, 1]] })), r = solve(m, null, {});
    assert.ok(r.ok, r.reason);
    const { mu } = solution(m, r.state), L = 1e-7, aL = Math.exp(-5), aR = Math.exp(-7), mean = aL - (aL - aR) / 6, k = 1e-18 * L, g = (1e-9 * Math.exp(-H)) / L;
    const far = [mu.B.at(-1), mu.C.at(-1)].map((v) => Math.exp(v / RT)), off = (b) => k * (3 * mean - b - 2 * b * b) + g * (far[0] - b + 2 * (far[1] - b * b));
    let lo = 0, hi = 1;
    for (let q = 0; q < 100; q++) { const b = (lo + hi) / 2; if (off(b) > 0) lo = b; else hi = b; }
    assert.ok(Math.abs(mu.B[0] / RT - Math.log(lo)) < 1e-5, `H ${H}: B at ${mu.B[0] / RT}, its balance says ${Math.log(lo)}`);
    assert.ok(Math.abs(mu.C[0] / RT - 2 * Math.log(lo)) < 1e-5);
    assert.equal(r.diagnostics.slowParts, 1);
  }
});

test('beside a sealed species and its law, and beside a sealed pair, the part is found and the laws hold', () => {
  const rx = [['A = B', 1e-18, 1], ['A = C', 1e-18, 1], ['B = C', 1, 1]], levels = [];
  for (const [more, extra] of [[{}, []], [{ E: 2 }, []], [{ E: 2, G: 1 }, [['E = G', 1, 1]]]]) {
    const def = films({ rx: [...rx, ...extra], more }), m = compile(def), r = solve(m, null, {});
    assert.ok(r.ok, r.reason);
    assert.equal(r.diagnostics.slowParts, 1);
    const { mu } = solution(m, r.state);
    levels.push(mu.B[0] / RT);
    const sealed = Object.keys(more).length, sum = Object.values(more).reduce((a, b) => a + b, 0);
    for (const n of Object.keys(more)) assert.ok(Math.abs(mu[n][0] / RT - Math.log(sum / sealed / 1000)) < 1e-9, `${n} at ${mu[n][0] / RT}`);
  }
  for (const v of levels) assert.ok(Math.abs(v - -5.156203838603001) < 1e-7, `${levels}`); // (the star elimination's, test/solve.test.js)
});

// Sealed, the films share one conserved total, and at rest every level is equal, at the concentration c0's total makes. The
// part is then known only beside the law: what its row would say, the others imply (slow-cut.js, spare).
test('sealed films: every level equal at rest, the total c0\'s', () => {
  const wall = { V: 0, phi: 'pinned', zeroCharge: 0 };
  for (const [H, k, b1, b3] of [[50, 1e-18, 2, 0.5], [50, 1e-22, 1, 3], [60, 1e-18, 3, 1]]) {
    const def = films({ H, rx: [['A = B', k, 1], ['A = C', k, 1], ['B = C', 1, 1]], contacts: { left: wall, right: wall } });
    def.regions[0].c0 = { A: 1, B: b1, C: b1 };
    def.regions[2].c0 = { A: 1, B: b3, C: b3 };
    const m = compile(def), r = solve(m, null, {});
    assert.ok(r.ok, r.reason);
    assert.equal(r.diagnostics.laws, 1);
    assert.equal(r.diagnostics.slowParts, 1);
    // (A in three films, B and C in two, the barrier's e^−H of them nothing)
    const level = Math.log((3 + 2 * b1 + 2 * b3) / 7 / 1000), { mu } = solution(m, r.state);
    for (const n of ['A', 'B', 'C']) for (const v of mu[n]) assert.ok(Math.abs(v / RT - level) < 1e-8, `H ${H}, ${n}: ${v / RT} for ${level}`);
  }
});

test('a held current and a series resistance: the same part, at the V they find', () => {
  for (const [seed, drive] of [[94, { I: 0 }], [72, { I: 1e-3 }], [141, { V: 0.02, R: 10 }], [72, { V: 0.02, R: 1e3 }]]) {
    const { def, info } = draw(seed), right = def.contacts.right;
    delete right.V;
    Object.assign(right, drive);
    const m = compile(def), r = solve(m, null, {});
    assert.ok(r.ok, `${seed}: ${r.reason}`);
    const V = solution(m, r.state).terminals.right.V, gap = truthGap(m, r.state, def, { ...info, R: info.R + V / Vt });
    assert.ok(gap.worst < 1e-6, `${seed} ${JSON.stringify(drive)}: ${gap.worst} RT off at ${gap.where}`);
    assert.ok(r.diagnostics.slowParts >= 1);
  }
});

// With B ⇌ C fast, film 1's B and C are alike and uniform, and their one unknown solves by hand: fed at k from A at its mean
// activity ā there, and leaking through the barrier, whose conductance is D·e^−H/L beside the film's k·L. So do the years:
// the film comes to rest at the rate k + D·e^−H/L². From H = 50, where the leak sets it, to 65, where the feeds do.
test('a film\'s level, and the time it takes to get there, are its scalar balance\'s, from a leak to a feed', () => {
  for (const [H, k] of [[50, 1e-18], [55, 1e-18], [60, 1e-18], [65, 1e-22], [60, 1e-26]]) {
    const m = compile(films({ H, rx: [['A = B', k, 1], ['A = C', k, 1], ['B = C', 1, 1]] })), r = solve(m, null, {});
    assert.ok(r.ok, r.reason);
    const { mu } = solution(m, r.state), aL = Math.exp(-5), aR = Math.exp(-7), mean = aL - (aL - aR) / 6, leak = (1e-9 * Math.exp(-H)) / 1e-14, far = Math.exp(mu.B.at(-1) / RT);
    const level = Math.log((k * mean + leak * far) / (k + leak));
    for (const n of ['B', 'C']) assert.ok(Math.abs(mu[n][0] / RT - level) < 1e-5, `H ${H}, k ${k}: ${n} at ${mu[n][0] / RT}, by hand ${level}`);
    const { time, species } = r.diagnostics.slowest;
    assert.ok(Math.abs(time * (k + leak) - 1) < 1e-5, `H ${H}, k ${k}: ${time} s, by hand ${1 / (k + leak)}`);
    assert.deepEqual(species, [1, 2]);
    const w = r.warnings.find((x) => x.code === 'solve.slow');
    assert.ok(w && !w.note && w.where === "region 'film1'", w?.message);
    assert.equal(Number(/about (\S+) years/.exec(w.message)[1]), Number((1 / (k + leak) / 3.15576e7).toPrecision(2)));
  }
});

test('what it says: the species, the place, what feeds it and how long, and a page\'s words', () => {
  const m = compile(films({ rx: [['A = B', 1e-18, 1], ['A = C', 1e-18, 1], ['B = C', 1, 1]] })), r = solve(m, null, {}, { identities: false }), said = named(m.spec, r.diagnostics.unchecked);
  assert.ok(r.ok && !r.state.errorBound);
  assert.match(said, /B \+ C, between x = 0 m \(node 0, the left end of region 'film1'\)/);
  assert.match(said, /bulkReactions\[0\] in region 'film1' -?\d/);
  assert.match(said, /the flux of [BC] from x = /);
  assert.doesNotMatch(said, /bulkReactions\[2\]/, 'the fast one has cancelled');
  assert.match(said, /takes 6\.\de\+18 s/); // (two species at e^−5 of 1000 mol/m³ in 100 nm, 1.35e-6 mol/m², over 1.95e-25 mol/(m²·s))
  for (const verb of ['solve', 'advance']) for (const fault of [{ kind: 'slow', species: [1, 2], node: 3, time: 1.7e17 }, { kind: 'slow', species: [1], node: 3, time: 1234 }]) {
    const { code, reason, fix } = plainly(verb, { reason: 'the solver', fault }, m);
    assert.equal(code, 'solve.slow');
    assert.deepEqual(problems({ code, message: coded(reason, code), fix, detail: 'the solver' }), [], reason);
    assert.match(reason, fault.time > 1e6 ? /the B and C in region 'film1': about 5.4e9 years/ : /the B in region 'film1': about 1200 s/);
  }
});

test('nothing slow, nothing changed: the same films with a barrier of 20 RT, resolvable reactions, or alike ends', () => {
  const rx = (k) => [['A = B', k, 1], ['A = C', k, 1], ['B = C', 1, 1]];
  for (const def of [films({ H: 20, rx: rx(1e-18) }), films({ rx: rx(1e-6) }), films({ rx: rx(1) }), films({ rx: rx(1e-18), ends: [-5, -5] })]) {
    const r = solve(compile(def), null, {});
    assert.ok(r.ok, r.reason);
    assert.equal(r.diagnostics.slowParts, undefined);
    assert.ok(r.state.errorBound);
  }
});
