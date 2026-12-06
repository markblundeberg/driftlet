// The step equation's symbolic part (step-equation.js) is a function of the model alone, built once per
// model and leased to each equation, and its closed charge clusters (clusters.js) are found once per
// part. Two costs a slider move paid (2.0/speed-a): carry's current reading kept its lease, so every
// equation after it on the model rebuilt the part and its reading's form (26 ms of a 42 ms carry on
// membrane's cell, and each advance call on a carried device after it); and with a cluster at every node,
// a strictly neutral electrolyte's, finding them swept every store and every stencil once per cluster,
// O(n²). These tests count the builds, and hold the clusters to the sweep they replace, entry for entry.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { compile as compileModel } from '../src2/compile.js';
import { internalsOf } from '../src2/api.js';
import { bath } from '../src2/kit.js';
import { symbolicWork } from '../src2/step-equation.js';
import { closedClusters } from '../src2/clusters.js';
import { feSpec } from './electrode-fixtures.js';

// a strictly neutral salt (ε = 0) between a bath and a blocking wall, with a gate over half of it: a
// closed cluster at every node beyond the bath's
const salt = { 'Na+': 20, 'Cl-': 20 };
const neutral = ({ gate = false, c = 20 } = {}) => ({
  T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], grid: { hmax: 2.5e-8, minCells: 4 },
  materials: { a: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
  regions: [{ name: 'R', material: 'a', length: 1e-6, c0: salt }],
  contacts: { left: bath({ 'Na+': c, 'Cl-': c }, { reference: 'Cl-', V: 0 }), right: { phi: 'uncharged', species: { 'Na+': 'blocked', 'Cl-': 'blocked' } } },
  ...(gate && { ports: { gate: { region: 'R', window: [5e-7, 1e-6], area: 1e6, I: 0, capacitance: { C: 1, zeroCharge: 0 } } } }),
});

test('carry releases the model\'s symbolic part: carries onto a device and advances from them build it once', () => {
  const dev = compile(neutral()), r = dev.solve();
  assert.ok(r.ok, r.reason);
  const e = dev.edit({ 'contacts/left': bath({ 'Na+': 25, 'Cl-': 25 }, { reference: 'Cl-', V: 0 }) });
  const before = symbolicWork.built;
  const k = e.carry(r);
  assert.ok(k.ok, k.reason);
  assert.ok(e.carry(r).ok);
  let s = e.advance({ from: k, by: 1e-6 });
  assert.ok(s.ok, s.reason);
  for (let i = 0; i < 3; i++) { s = e.advance({ from: s, by: 1e-6 }); assert.ok(s.ok, s.reason); }
  assert.equal(symbolicWork.built - before, 1, `two carries and four advance calls on one device built its symbolic part ${symbolicWork.built - before} times`);
});

// clusters.js's closedClusters before 2.0/speed-a, word for word: every store swept per cluster
function sweptClusters(L, { eligible, frees, counts, bulk = false, joins = () => null }) {
  const parent = new Map(), find = (x) => { while (parent.get(x) !== x) x = parent.get(x); return x; };
  const open = new Set();
  const alias = new Map((L.holds ?? []).filter((h) => h.neutral).map((h) => [h.box, h.slot]));
  const gaussOf = (st) => alias.get(st.gauss) ?? st.gauss;
  for (let g = 0; g < L.n; g++) if ((L.rowKind[g] === 'gauss' || L.rowKind[g] === 'neutrality') && eligible(g)) parent.set(g, g);
  for (const c of L.channels) {
    if (c.carries !== 'charge' || !c.law) continue;
    const rows = Array.from(c.rows).filter((r) => parent.has(r));
    if (c.readback.length || rows.length !== c.rows.length || (c.support.length && !bulk)) { for (const r of rows) open.add(r); continue; }
    for (let k = 1; k < rows.length; k++) parent.set(find(rows[k]), find(rows[0]));
  }
  const byRow = new Map();
  for (const st of L.stores) {
    if (!parent.has(st.gauss) || st.charge === 0 || !counts(st)) continue;
    if (byRow.has(st.row)) parent.set(find(st.gauss), find(byRow.get(st.row)));
    else byRow.set(st.row, st.gauss);
  }
  const joined = new Map();
  for (const st of L.stores) {
    const g = gaussOf(st);
    if (!parent.has(g) || st.charge === 0) continue;
    const t = joins(st);
    if (t !== null && t !== undefined) {
      if (joined.has(t)) parent.set(find(g), find(joined.get(t))); else joined.set(t, g);
      continue;
    }
    if (frees(st)) open.add(g);
  }
  const roots = new Map();
  for (const g of parent.keys()) {
    const r = find(g);
    if (!roots.has(r)) roots.set(r, { rows: [], open: false });
    const e = roots.get(r);
    e.rows.push(g);
    if (open.has(g)) e.open = true;
  }
  const out = [];
  for (const { rows, open: isOpen } of roots.values()) {
    if (isOpen) continue;
    const inCluster = new Set(rows), weights = new Map();
    for (const st of L.stores) if (inCluster.has(gaussOf(st)) && joins(st) === null && counts(st)) weights.set(st.row, L.gauge[st.row]);
    for (const [ts, g] of joined) if (inCluster.has(g)) weights.set(ts, L.gauge[ts]);
    if (!weights.size) continue;
    const charge = [...rows, ...[...alias].filter(([, s]) => inCluster.has(s)).map(([rb]) => rb)];
    out.push({ gauss: rows, row: rows[rows.length - 1], sources: [...weights], charge, neutral: rows.some((r) => L.rowKind[r] === 'neutrality') });
  }
  return out;
}

test('closed clusters read each cluster\'s own stores: the clusters a sweep of every store finds, entry for entry', () => {
  const layouts = [['strictly neutral salt', internalsOf(compile(neutral())).model],
    ['strictly neutral salt under a gate', internalsOf(compile(neutral({ gate: true }))).model],
    ['the Fe cell', compileModel(feSpec({ V: 0 }))]];
  for (const [name, model] of layouts) {
    const L = model.layout, n = L.n;
    const plates = new Map(L.stores.filter((st) => st.terminal >= 0).map((st) => [st.terminal, L.terminalSlot[st.terminal]]).filter(([, ts]) => ts >= 0));
    const base = { eligible: () => true, frees: (st) => st.terminal >= 0 || ((st.row < 0 || st.row >= n) && st.inputs.length > 0), counts: (st) => st.of === 'species' && st.charge !== 0 && st.row >= 0 && st.row < n };
    let found = 0;
    for (const opts of [base, { ...base, bulk: true }, { ...base, joins: (st) => plates.get(st.terminal) ?? null }, { ...base, bulk: true, joins: (st) => plates.get(st.terminal) ?? null }]) {
      const got = closedClusters(L, opts), want = sweptClusters(L, opts);
      assert.deepEqual(got, want, name);
      found += got.length;
    }
    assert.ok(found > 0, `${name}: some clusters to compare`);
  }
});
