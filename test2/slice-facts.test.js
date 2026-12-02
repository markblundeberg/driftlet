// The derived facts (src2/facts.js, src2/integer.js): exact conserved combinations, the hold
// ledger, row ownership, cadences, and a feature no code names, declared only by its record.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, CompileError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { leftNullSpace, moieties, conservedBasis, rank } from '../src2/integer.js';
import { CADENCE } from '../src2/facts.js';
import { secondLaw, electricalGauge, derivatives } from '../src2/probe.js';
import { FARADAY as F } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';
import { antiport } from './slice-fixtures.js';

const times = (w, B) => B[0].map((_, j) => w.reduce((s, x, i) => s + x * B[i][j], 0));

test('moieties by sparse double description: the dense algorithm\'s rays in its order, and a stretch per node that nothing touches costs it no cube', () => {
  // the dense double description, as integer.js had it (every dot over every row; every support and
  // pair filtered per column)
  const prim = (v) => { let g = 0n; for (const x of v) { let [a, b] = [x < 0n ? -x : x, g]; while (b) [a, b] = [b, a % b]; g = a; } return g > 1n ? v.map((x) => x / g) : v; };
  const dense = (B) => {
    const rows = B.length, cols = B[0].length, sup = (v) => v.flatMap((x, k) => (x !== 0n ? [k] : [])), sub = (a, b) => a.every((k) => b.includes(k));
    let rays = Array.from({ length: rows }, (_, i) => Array.from({ length: rows }, (_, k) => (k === i ? 1n : 0n)));
    for (let j = 0; j < cols; j++) {
      const b = B.map((row) => BigInt(row[j])), dot = (w) => w.reduce((t, x, k) => t + x * b[k], 0n), zero = [], plus = [], minus = [];
      for (const w of rays) { const d = dot(w); (d === 0n ? zero : d > 0n ? plus : minus).push([w, d]); }
      const next = zero.map(([w]) => w);
      for (const [p, dp] of plus) for (const [q, dq] of minus) next.push(prim(p.map((x, k) => dp * q[k] - dq * x)));
      const S = next.map(sup);
      rays = next.filter((w, a) => !S.some((t, c) => c !== a && sub(t, S[a]) && (t.length < S[a].length || c < a)));
    }
    return rays.map((w) => w.map(Number));
  };
  let seed = 31;
  const r = () => (seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0) / 4294967296;
  for (let k = 0; k < 300; k++) {
    const rows = 2 + Math.floor(r() * 9), cols = 1 + Math.floor(r() * 8), B = Array.from({ length: rows }, () => new Array(cols).fill(0));
    for (let j = 0; j < cols; j++) for (let q = 1 + Math.floor(r() * 3); q > 0; q--) B[Math.floor(r() * rows)][j] = Math.floor(r() * 5) - 2;
    assert.deepEqual(moieties(B), dense(B), `incidence ${JSON.stringify(B)}`);
  }
  // 600 stretches no process touches (an immobile species, one per node) beside 20 that 600 exchanges
  // join: 4.1 s dense (rows²·columns), 0.1 s now. (The cable fixture's solve at 400 nodes spent 9 s
  // here at 0 Newton iterations, its A⁻ at D = 0: the ports review's cable helper, finding 5.)
  const iso = 600, B = Array.from({ length: iso + 20 }, () => new Array(600).fill(0));
  for (let j = 0; j < 600; j++) { B[iso + (j % 20)][j] = 1; B[iso + ((j * 7 + 3) % 20)][j] = -1; }
  const t = performance.now(), ms = moieties(B), took = performance.now() - t;
  assert.equal(ms.length, iso + 6);
  assert.ok(took < 1500, `${took.toFixed(0)} ms`);
});

test('integer null space by sparse Gauss–Jordan: the dense form\'s basis to the bit, from dense or sparse columns, and a trap\'s per-node totals cost it no cube', () => {
  // the dense elimination, as integer.js had it (every row reduced in full at every pivot, the first
  // candidate row the pivot)
  const g2 = (a, b) => { a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a; };
  const prim = (v) => { let g = 0n; for (const x of v) g = g2(g, x); if (g > 1n) for (let k = 0; k < v.length; k++) v[k] /= g; return v; };
  const denseNull = (B) => {
    const rows = B.length, cols = rows ? B[0].length : 0, A = Array.from({ length: cols }, (_, j) => Array.from({ length: rows }, (_, i) => BigInt(B[i][j])));
    const pivots = [];
    for (let c = 0, r = 0; c < rows && r < A.length; c++) {
      const p = A.findIndex((row, i) => i >= r && row[c] !== 0n);
      if (p < 0) continue;
      [A[r], A[p]] = [A[p], A[r]];
      if (A[r][c] < 0n) A[r] = A[r].map((x) => -x);
      prim(A[r]);
      for (let i = 0; i < A.length; i++) {
        if (i === r || A[i][c] === 0n) continue;
        const a = A[r][c], b = A[i][c], g = g2(a, b);
        A[i] = prim(A[i].map((x, k) => (a / g) * x - (b / g) * A[r][k]));
      }
      pivots.push(c); r++;
    }
    const basis = [];
    for (let f = 0; f < rows; f++) {
      if (pivots.includes(f)) continue;
      let L = 1n;
      pivots.forEach((p, j) => { if (A[j][f] !== 0n) L = (L * A[j][p]) / g2(L, A[j][p]); });
      const w = new Array(rows).fill(0n);
      w[f] = L;
      pivots.forEach((p, j) => { if (A[j][f] !== 0n) w[p] = (-A[j][f] * L) / A[j][p]; });
      basis.push(prim(w).map(Number));
    }
    return basis;
  };
  let seed = 17;
  const r = () => (seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0) / 4294967296;
  for (let k = 0; k < 400; k++) {
    const rows = 1 + Math.floor(r() * 14), cols = 1 + Math.floor(r() * 12), dens = r();
    const B = Array.from({ length: rows }, () => new Array(cols).fill(0));
    for (let j = 0; j < cols; j++) for (let i = 0; i < rows; i++) if (r() < 0.6 * dens) B[i][j] = Math.floor(r() * 7) - 3;
    const sparse = { rows, columns: B[0].map((_, j) => B.flatMap((row, i) => (row[j] ? [[i, row[j]]] : []))) };
    const want = denseNull(B);
    assert.deepEqual(leftNullSpace(B), want, `incidence ${JSON.stringify(B)}`);
    assert.deepEqual(leftNullSpace(sparse), want);
    if (rows <= 10) assert.deepEqual(conservedBasis(sparse), conservedBasis(B));
  }
  // a trap's incidence: e⁻ and h⁺ a stretch each, X⁰ and X⁻ a stretch per node, two reactions a node,
  // two contacts exchanging e⁻ and h⁺ (their currents free). Its conserved totals are the per-node
  // X⁰ + X⁻. Dense, the first row as each pivot filled every process with the first node's amounts:
  // 4.3 s at 300 nodes for conservedBasis (and minutes at 1,300; C1's trap junction spent 25 s of its
  // 28 s solve here at 1,302 nodes). Now 16 ms at 300, 113 at 1,300, 634 at 5,000.
  const n = 400, ns = 2 + 2 * n, columns = [];
  for (let g = 0; g < n; g++) columns.push([[0, -1], [2 + 2 * g, -1], [3 + 2 * g, 1]], [[1, -1], [3 + 2 * g, -1], [2 + 2 * g, 1]]);
  for (const t of [0, 1]) columns.push([[0, 1], [ns + t, 1]], [[1, 1], [ns + t, -1]]);
  for (const t of [0, 1]) columns.push([[ns + t, 1]]);
  const t0 = performance.now(), { basis, dimension, nonnegative } = conservedBasis({ rows: ns + 2, columns }), took = performance.now() - t0;
  assert.equal(dimension, n);
  assert.equal(nonnegative, n);
  basis.forEach((w, g) => assert.deepEqual(w.flatMap((x, s) => (x ? [[s, x]] : [])), [[2 + 2 * g, 1], [3 + 2 * g, 1]]));
  assert.ok(took < 2000, `${took.toFixed(0)} ms`);
});

test('integer null space: exact, complete, and minimal nonnegative moieties where they exist', () => {
  // an exchange XL + YR → XR + YL over four stretches: three conserved, four extreme moieties
  const B = [[-1], [1], [1], [-1]]; // rows XL, XR, YL, YR
  const N = leftNullSpace(B);
  assert.equal(N.length, 3);
  for (const w of N) assert.deepEqual(times(w, B), [0]);
  const ms = moieties(B).map((w) => w.join(' ')).sort();
  assert.deepEqual(ms, ['0 0 1 1', '0 1 0 1', '1 0 1 0', '1 1 0 0'].sort());
  const { basis, dimension, nonnegative } = conservedBasis(B);
  assert.equal(dimension, 3);
  assert.equal(nonnegative, 3);
  assert.equal(rank(basis), 3);
  // A → B with both fed: nothing conserved; 2A = B alone: 1·A + 2·B
  assert.equal(leftNullSpace([[-1, 1, 0], [1, 0, 1]]).length, 0);
  assert.deepEqual(conservedBasis([[-2], [1]]).basis, [[1, 2]]);
  // a cycle that only a signed combination keeps: w = (1, −1) and no nonnegative moiety
  const signed = conservedBasis([[1], [1]]);
  assert.equal(signed.dimension, 1);
  assert.equal(signed.nonnegative, 0);
  assert.deepEqual(times(signed.basis[0], [[1], [1]]), [0]);
  // random integer incidences: every basis vector annihilates B exactly; rank + nullity = rows
  let s = 9;
  const rand = () => ((s = (Math.imul(s, 1664525) + 1013904223) >>> 0) % 7) - 3;
  for (let k = 0; k < 40; k++) {
    const rows = 2 + (k % 6), cols = 1 + (k % 5);
    const M = Array.from({ length: rows }, () => Array.from({ length: cols }, rand));
    const null_ = leftNullSpace(M);
    for (const w of null_) assert.ok(times(w, M).every((x) => x === 0));
    assert.equal(null_.length + rank(M[0].map((_, j) => M.map((row) => row[j]))), rows);
  }
});

test('the ledger refuses two holds on one quantity, joined across an equilibrium face too', () => {
  // a hold names the level it holds and its value from the drive; nothing else
  const extraHold = (node, i, id) => ({
    id, unknowns: [], channels: [], stores: [], ties: [],
    holds: [{ key: `eta@${node}:${i}`, terminal: 'left', level: { terms: [], constant: 0, drive: [['left', -1]], refs: [[i, 1]] } }],
  });
  // the left contact already holds e⁻ at node 0
  assert.throws(() => compile(fx.resistor(), { records: (r) => [...r, extraHold(0, 0, 'second')] }), /already held by contact 'left': two holds on one level/);
  // a hold at each edge of the diode's face: one level, joined by the face's link
  const def = fx.diode(), model = compile(def), { regionEnd, regionStart } = model.spec.grid;
  assert.doesNotThrow(() => compile(def, { records: (r) => [...r, extraHold(regionEnd[0], 0, 'a')] }));
  assert.throws(() => compile(def, { records: (r) => [...r, extraHold(regionEnd[0], 0, 'a'), extraHold(regionStart[1], 0, 'b')] }),
    (e) => e instanceof CompileError && /one level, joined by face '[^']+' › the passage of [^ ]+ across face '[^']+'/.test(e.message));
  // and a pinned φ̂ beside a neutral one across a face: one potential held twice
  const twoPhi = (r, spec) => [...r, { id: 'pin', unknowns: [], channels: [], stores: [], ties: [], holds: [{ key: `phi@${spec.grid.regionStart[1]}`, terminal: 'right', level: { terms: [], constant: 0, drive: [['right', 1]] } }, { key: `phi@${spec.grid.regionEnd[0]}`, terminal: 'left', neutral: true }] }];
  assert.throws(() => compile(def, { records: twoPhi }), /one level, joined by face '[^']+' › the displacement of face '[^']+'.*two holds on one quantity/);
});

test('rows have one writer: no feature writes a physical row, every slot has its equation', () => {
  const base = { stores: [], holds: [], ties: [], channels: [] };
  // a tie claiming a balance row
  assert.throws(() => compile(fx.resistor(), { records: (r) => [...r, { ...base, id: 'x', unknowns: [], ties: [{ slot: 'eta@3:0', inputs: [{ terms: [['eta@3:0', 1]] }] }] }] }), /one of x's own unknowns/);
  // a slot nobody writes an equation for
  assert.throws(() => compile(fx.resistor(), { records: (r) => [...r, { ...base, id: 'y', unknowns: [{ key: 'y:r', block: 'n3', kind: 'rate', gauge: 0 }] }] }), /nothing writes an equation for y:r/);
  // a key declared twice, a key nobody declares
  assert.throws(() => compile(fx.resistor(), { records: (r) => [...r, { ...base, id: 'z', unknowns: [{ key: 'phi@3', block: 'n3', kind: 'phi', gauge: 1 }] }] }), /already declared by regions\[0\]/);
  assert.throws(() => compile(fx.resistor(), { records: (r) => [...r, { ...base, id: 'w', channels: [{ id: 'c', carries: 'species', secondLaw: 'tie', nu: [['eta@99:0', 1]], slot: 'q' }], unknowns: [] }] }), /no unknown the level of e- at node 99/);
  // the old shape of a hold, a slot with its own row, is refused by name
  assert.throws(() => compile(fx.resistor(), { records: (r) => [...r, { ...base, id: 'v', unknowns: [{ key: 'v:N', block: 'n0', kind: 'flux', gauge: 0 }], holds: [{ slot: 'v:N', what: { kind: 'level' }, inputs: [{ terms: [['eta@0:0', 1]] }] }] }] }), /it takes no slot/);
});

test('cadences: definition facts once per model, drive facts per drive kind, state facts per state', () => {
  assert.equal(CADENCE.stretches, 'definition');
  assert.equal(CADENCE.conserved, 'drive');
  assert.equal(CADENCE.amounts, 'state');
  const model = compile(fx.salt());
  assert.equal(model.drive({ V: { right: 0.1 } }), model.drive({ V: { right: 0.5 } }), 'a setpoint is not a new drive kind');
  // a terminal's drive kind is its definition's: a current drive is another model's (its laws
  // facts of their own: a plate charging at I/F), never a control of this one
  const def = fx.salt(), I = compile({ ...def, contacts: { ...def.contacts, right: { ...def.contacts.right, V: undefined, I: 0 } } }).drive();
  assert.deepEqual(I.terminalKinds, ['V', 'I']);
  assert.notDeepEqual(I.conserved, model.drive().conserved);
  assert.throws(() => model.drive({ kind: { right: 'I' } }), /contacts\.right: driven by a voltage in its definition, not by a current/);
  assert.throws(() => model.drive({ kind: { right: 'R' } }), /not by a source behind a series resistance/);
  assert.ok(Object.isFrozen(model) && Object.isFrozen(model.drive()));
  // two solves from one model leave it as it was: the scratch is the call's own
  const a = solve(model, null, {}), b = solve(model, null, {});
  assert.deepEqual(Array.from(a.state.u), Array.from(b.state.u));
});

// An exchange the library has never heard of: X(left) + Y(right) ⇌ X(right) + Y(left) at a face
// that blocks both, through a rate slot of the face block whose row is its law.
function exchange(spec) {
  const { regionEnd, regionStart } = spec.grid, L = regionEnd[0], R = regionStart[1];
  const [X, Y] = [0, 1], eta = (g, i) => `eta@${g}:${i}`;
  return {
    id: 'exchange:0', unknowns: [{ key: 'exchange@0:r', block: 'f0', kind: 'rate', gauge: 0 }], stores: [], holds: [], ties: [],
    channels: [{
      id: 'antiport', carries: 'species', secondLaw: 'dissipative', join: 'rate', passive: true, slot: 'exchange@0:r', law: antiport, params: [1e-3],
      nu: [[eta(L, X), -1], [eta(R, X), 1], [eta(R, Y), -1], [eta(L, Y), 1]],
      inputs: [{ terms: [[eta(L, X), 1], [eta(R, X), -1], [eta(R, Y), 1], [eta(L, Y), -1]], constant: 0 }],
    }],
  };
}

test('an unfamiliar feature declared only by its record: laws, ledger, assembler and probes take it in', () => {
  const gel = { epsr: 78, species: { 'X+': { D: 1e-9, mu0: 0, cRef: 1000 }, 'Y+': { D: 1e-9, mu0: 0, cRef: 1000 } } };
  const region = (cX, cY) => ({ material: 'gel', length: 1e-6, fixedCharge: -(cX + cY) * F, c0: { 'X+': cX, 'Y+': cY } });
  const def = {
    T: fx.T298, species: [{ name: 'X+', z: 1 }, { name: 'Y+', z: 1 }], materials: { gel },
    regions: [region(1.5, 0.5), region(0.5, 1.5)],
    interfaces: [{ species: { 'X+': 'blocked', 'Y+': 'blocked' } }],
    contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } },
  };
  // without it, four inventories; with it, three, from the four moieties its column leaves
  assert.equal(compile(def).drive().conserved.length, 4);
  const model = compile(def, { records: (r, spec) => [...r, exchange(spec)] });
  const drive = model.drive();
  assert.equal(drive.dimension, 3);
  assert.equal(drive.nonnegative, 3);
  assert.equal(drive.moieties.length, 4);
  for (const probe of [secondLaw, electricalGauge, derivatives]) assert.deepEqual(probe(model).slice(0, 3), [], probe.name);
  const result = solve(model, null, {});
  assert.ok(result.ok, result.reason);
  // the exchange runs until X : Y is one ratio on both sides: each side keeps its cations, so
  // X and Y share out evenly, 1 mol/m³ each over 1 µm
  const sol = solution(model, result.state);
  const [XL, XR, YL, YR] = [0, 1, 2, 3].map((k) => sol.amounts[k]);
  for (const a of [XL, XR, YL, YR]) assert.ok(Math.abs(a - 1e-6) < 1e-17, `${[XL, XR, YL, YR]}`);
  // its rate, the slot, is zero at the solution, and its affinity too
  assert.ok(Math.abs(result.state.u[model.layout.slotOf.get('exchange@0:r')]) < 1e-20);
});
