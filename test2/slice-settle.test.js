// The fact schema as settled after the slice's cold review (~/.cache/driftlet-claude/2.0/settle/):
// one test per decision of the brief (briefs/V2-schema-settle.md), each shown failing on the code
// before it (e4ead52) with tools/failfirst.sh. This file reads only compile, solve, the readout,
// the cold start, the assembler and the compiled layout, so that its tests run on the old code
// too and fail there one by one; the new probes' own tests are in slice-settle-probes.test.js.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, CompileError } from '../src2/compile.js';
import { solve, newton } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { coldStart } from '../src2/start.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { bernoulli } from '../src2/kernels/bernoulli.js';
import { FARADAY as F, GAS_CONSTANT as R } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';

const RT = R * fx.T298;
const steady = (def, controls, options) => {
  const model = compile(def);
  const result = solve(model, null, controls, options);
  assert.ok(result.ok, result.reason);
  return { model, result, sol: solution(model, result.state) };
};
const Vhat = (model) => Float64Array.from(model.terminals, (t) => t.V / model.VT);

const well = fx.chargedWell;

test('1. a held level is not an unknown: a contact\'s levels leave the layout, and it supplies its held box\'s completed balance', () => {
  const { model, sol } = steady(fx.diode({ Va: 0.3 }));
  const L = model.layout, last = model.x.length - 1;
  for (const k of ['eta@0:0', 'eta@0:1', `eta@${last}:0`, `eta@${last}:1`]) assert.ok(!L.slotOf.has(k), `${k} is the drive's, not an unknown`);
  // the only multiplier slots left are a face's ties kept as multipliers: no contact pairs a level
  // it holds with a flux it supplies (an index-2 pair, a Jordan block at infinity in stability's
  // pencil); with shared ties the diode has none at all (its three ties are shared)
  const multipliers = L.channels.filter((c) => c.slot >= 0 && !c.law);
  assert.ok(multipliers.every((c) => c.record.startsWith('face:')), multipliers.map((c) => c.id).join());
  assert.equal(multipliers.length + model.sharedTies.length, 3, 'the face\'s three ties, as multipliers or shared');
  // the supply is the held box's balance: at a steady state, exactly the end segment's flux
  const rate = (id) => sol.workspace.rate[L.channels.find((c) => c.id === id).index];
  const supply = (key) => sol.supply.find((s) => s.key === key).value;
  assert.equal(supply('eta@0:0'), rate('sg@0:0'));
  assert.equal(supply(`eta@${last}:1`), -rate(`sg@${last - 1}:1`));
  // and the terminals' currents, read back from their own boxes, close Kirchhoff to rounding
  const { left, right } = sol.terminals;
  assert.ok(Math.abs(left.current + right.current) <= 1e-12 * left.current, `${left.current}, ${right.current}`);
});

test('2. a capacitor\'s plate charge is a store: Gauss reads it, the terminal\'s charge is it, and a current drive conserves n + Q/F', () => {
  const { model, sol } = steady(fx.salt());
  const L = model.layout, plates = L.stores.filter((st) => st.terminal >= 0);
  assert.equal(plates.length, 2, 'a plate store per terminal');
  assert.ok(L.channels.every((c) => c.terminal === undefined && !(c.carries === 'charge' && c.ends.length === 1)), 'no charge channel at a terminal');
  const plateR = plates.find((st) => model.terminals[st.terminal].name === 'right');
  assert.equal(sol.terminals.right.charge, F * sol.workspace.amount[plateR.index]);
  // a cation exchanged at a capacitive contact: held at a voltage, nothing is conserved (the
  // contact feeds it); driven by a current, n + Q_left/F is, changing at I/F
  const def = {
    T: fx.T298, species: [{ name: 'X+', z: 1 }], materials: { m: { epsr: 78, species: { 'X+': { D: 1e-9, mu0: 0, cRef: 1000 } } } },
    regions: [{ material: 'm', length: 1e-7, fixedCharge: -F, c0: { 'X+': 1 } }],
    contacts: { left: { V: 0, terminal: 'X+', species: { 'X+': 'equilibrium' }, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 }, right: { V: 0.05, phi: 'pinned', zeroCharge: 0 } },
  };
  const m = compile(def);
  assert.equal(m.drive().conserved.length, 0);
  const I = compile({ ...def, contacts: { ...def.contacts, left: { ...def.contacts.left, V: undefined, I: 0 } } }).drive();
  assert.deepEqual(I.conserved, [[[0, 1], [1, 1]]], 'over (the stretch, Q_left, Q_right), its nonzeros: n + Q_left/F');
  assert.deepEqual(I.prescribed, [[[0, 1]]], 'changing at I_left/F');
  // and held at a voltage it solves, the plate's charge in the end box's Gauss row
  const s = steady(def).sol;
  assert.ok(Math.abs(s.terminals.left.current) < 1e-12 && Math.abs(s.terminals.left.charge + s.terminals.right.charge) > 0);
});

test('4. ζ is the store\'s, once: a flux and a reaction read the activity the store computes', () => {
  // A's stores get μ° one RT higher, in the store alone; SG and mass action must follow it
  const def = fx.isomers();
  const shifted = (records) => records.map((rec) => ({
    ...rec, stores: rec.stores.map((st) => (st.id.startsWith('amount@') && st.id.endsWith(':0') ? { ...st, inputs: [{ ...st.inputs[0], constant: st.inputs[0].constant - 1 }] } : st)),
  }));
  const model = compile(def, { records: shifted }), L = model.layout, g = model.spec.grid;
  const u = coldStart(model, Vhat(model)).u.slice();
  for (let s = 0; s < L.n; s++) if (L.kind[s] === 'level') u[s] += 0.3 * Math.sin(s); // a nonuniform state
  const ws = evaluate(model, u, null, Vhat(model), workspace(model));
  const conc = (node, i) => { const st = L.stores.find((x) => x.id === `amount@${node}:${i}`); return ws.amount[st.index] / st.measure; };
  const eta = (node, i) => u[L.slotOf.get(`eta@${node}:${i}`)];
  const D = def.materials.film.species.A.D;
  for (const c of L.channels.filter((x) => x.id.startsWith('sg@') && x.id.endsWith(':0'))) {
    const k = Number(c.id.slice(3, c.id.indexOf(':'))), h = g.segLength[k];
    // neutral, one material: d = 0, N = −(D/h)·c_L·expm1(η_R − η_L), c_L the store's
    const want = -(D / h) * conc(k, 0) * bernoulli(0) * Math.expm1(eta(k + 1, 0) - eta(k, 0));
    assert.ok(Math.abs(ws.rate[c.index] - want) <= 1e-12 * Math.abs(want), `${c.id}: ${ws.rate[c.index]} for ${want}`);
  }
  for (const c of L.channels.filter((x) => x.id.startsWith('rx0@'))) {
    const node = Number(c.id.slice(4)), vol = g.vol[node];
    const want = def.bulkReactions[0].kf.film * vol * conc(node, 0) * -Math.expm1(-(eta(node, 0) - eta(node, 1)));
    assert.ok(Math.abs(ws.rate[c.index] - want) <= 1e-12 * Math.abs(want), `${c.id}: ${ws.rate[c.index]} for ${want}`);
  }
});

test('5. a reservoir\'s level is declared once, by its hold: a finite-rate contact compiles and closes Kirchhoff; a law reading another level doesn\'t compile', () => {
  // the resistor with its left contact's e⁻ exchanged at a finite rate with a reservoir at the
  // terminal's level (a hold on a level off the grid), r = k·2·sinh(A/2), A = η_res − η_0
  const def = fx.resistor(), V = def.contacts.right.V, VT = (R * fx.T300) / F;
  def.contacts.left = { V: 0, phi: 'pinned', zeroCharge: 0 };
  const contact = (k, step = 0) => (records) => [...records, {
    id: 'kinetic:left', stores: [], ties: [],
    unknowns: [{ key: 'res@left:0', block: null, kind: 'level', species: 0, gauge: -1, chem: 0 }],
    holds: [{ key: 'res@left:0', terminal: 'left', level: { terms: [], constant: 0, drive: [['left', -1]], refs: [[0, 1]] } }],
    channels: [{ id: 'exchange', carries: 'species', secondLaw: 'dissipative', nu: [['eta@0:0', 1], ['res@left:0', -1]], law: fx.antiport, params: [k],
      inputs: [{ terms: [['res@left:0', 1], ['eta@0:0', -1]], constant: step }] }],
  }];
  const current = (k) => {
    const model = compile(def, { records: contact(k) }), r = solve(model, null, {});
    assert.ok(r.ok, r.reason);
    const { left, right } = solution(model, r.state).terminals;
    assert.ok(Math.abs(left.current + right.current) <= 1e-12 * right.current, `Kirchhoff at k ${k}: ${left.current}, ${right.current}`);
    return right.current;
  };
  // slow: the whole drop across the contact, I = F·k·2·sinh(V/2V_T) (the bulk takes 2e-4 of it)
  const slow = current(1e-2);
  assert.ok(Math.abs(slow / (F * 1e-2 * 2 * Math.sinh(V / (2 * VT))) - 1) < 1e-3, `${slow}`);
  // fast: the same pinned contact held in equilibrium (electrons accumulated at N_c under the
  // pinned φ, which conducts better than the neutral bulk's ohmic σV/L). (Stiffer, k = 1e9, the
  // supply is resolved only to its row's floor, 1e-13 RT of that conductance: Kirchhoff to 4e-9.)
  const eq = structuredClone(fx.resistor());
  eq.contacts.left = { V: 0, terminal: 'e-', phi: 'pinned', zeroCharge: 0, species: { 'e-': { type: 'equilibrium', offset: 0 } } };
  const held = steady(eq).sol.terminals.right.current, fast = current(1e6);
  assert.ok(slow < current(1e3) && current(1e3) < fast && fast < held && Math.abs(fast / held - 1) < 1e-4, `${fast} for ${held}`);
  // a law whose affinity input reads the reservoir 1 RT off its declared level: refused
  assert.throws(() => compile(def, { records: contact(1e3, 1) }), (e) => e instanceof CompileError && /affinity input 0 isn't/.test(e.message));
});

test('10a. the cold start bisects neutrality only in a box with charge of both signs, else Laplace\'s line', () => {
  // the review's finding 3: one cation held at the left, φ pinned at both ends, no fixed charge.
  // Bisected, the start parked φ̂ at 718 (where the amount underflows) and the first factor failed.
  const def = { T: fx.T298, species: [{ name: 's0', z: 1 }], materials: { a: { epsr: 20, species: { s0: { D: 1e-9, mu0: -3605, cRef: 1000 } } } },
    regions: [{ material: 'a', length: 3e-8, c0: { s0: 0.57 }, grid: { hmin: 1e-9, hmax: 3e-9 } }],
    contacts: { left: { V: 0.021, phi: 'pinned', zeroCharge: 0, species: { s0: { type: 'equilibrium', offset: -0.4 } } }, right: { V: 0.055, phi: 'pinned', zeroCharge: 0 } } };
  const model = compile(def), start = coldStart(model, Vhat(model));
  const phi = Array.from(start.u).filter((_, s) => model.layout.kind[s] === 'phi');
  assert.ok(phi.every((v) => Math.abs(v) < 5), `the start's φ̂ within the drive's range: ${Math.min(...phi)}…${Math.max(...phi)}`);
  steady(def);
});

test('10b. no row has a zero floor: a balance fed only by a face\'s flux borrows its partner\'s, and the device solves', async () => {
  // the review's finding 4: one neutral species, immobile in a, mobile in b; regions a | a | b
  const def = { T: fx.T298, species: [{ name: 's0', z: 0 }],
    materials: { a: { epsr: 20, species: { s0: { D: 0, mu0: -912.0153561234474, cRef: 1000 } } }, b: { epsr: 20, species: { s0: { D: 1e-9, mu0: 2330.010185018182, cRef: 1000 } } } },
    regions: ['a', 'a', 'b'].map((material, k) => ({ material, length: 3e-8, c0: { s0: [1.1080052447505295, 0.6144834952428937, 1.2477099089883268][k] }, grid: { hmin: 1e-9, hmax: 3e-9 } })),
    interfaces: [{ dipole: -0.04276732325088233 }, { dipole: 0.025370821519754828 }],
    contacts: { left: { V: 0.020639868592843415, phi: 'pinned', zeroCharge: 0, species: { s0: { type: 'equilibrium', mu: -141.59042201936245 } } }, right: { V: -0.02533384463749826, phi: 'pinned', zeroCharge: 0 } } };
  const { floors } = await import('../src2/steady.js');
  assert.equal(typeof floors, 'function', 'the floors are a function of their own');
  const opts = { rtol: 1e-11, atolRT: 1e-13 };
  for (const ties of ['multipliers', 'shared']) {
    const model = compile(def, { ties }), result = solve(model, null);
    assert.ok(result.ok, `${ties}: ${result.reason}`);
    const L = model.layout, ws = evaluate(model, result.state.u, result.state.uLo, Vhat(model), workspace(model));
    const out = floors(L, ws, opts, new Float64Array(L.n)), own = (r) => opts.rtol * ws.scale[r] + opts.atolRT * ws.rowJ[r];
    assert.ok(out.every((v) => v > 0), `${ties}: every floor positive`);
    if (ties === 'multipliers') {
      // the immobile node at the a | b face: only the face's flux slot reaches its row
      const [lRow, rRow] = L.channels.find((c) => c.id === 'faceN@1:0').rows;
      assert.ok(own(lRow) < 1e-12 * own(rRow), `its own floor is nothing (rtol of its flux's dust): ${own(lRow)} beside ${own(rRow)}`);
      assert.equal(out[lRow], own(rRow), 'it borrows the mobile side\'s');
    } else {
      // shared: the two sides' rows are one, the mobile side's terms in it, so its own floor is
      // the mobile side's (no row is fed by a face's flux alone)
      const row = L.slotOf.get(model.sharedTies.find((t) => t.face === 1 && t.kind === 'level').keep);
      assert.ok(own(row) > 0 && out[row] === own(row), `the summed row's own floor: ${own(row)}, ${out[row]}`);
    }
  }
});

test('10c. a row is floored at least where its multiplier is resolved: an immobile node across a face from a mobile one', async () => {
  // the slice review's charged fuzz, seed 7, trial 22: three species, s1 and s2 immobile in a,
  // a | b with a face linking them. The balance of s1 at a's first node holds only the face's flux
  // N, so its own floor was rtol·|N| (1.8e-60 against N 1.8e-49, which the linear solve resolves to
  // 1e-51), and the solve stalled at iteration 2. The partner's floor resolves N; with it, it solves.
  const def = JSON.parse((await import('node:fs')).readFileSync(new URL('./fixtures/settle-fuzz-charged-22.json', import.meta.url), 'utf8'));
  const { model, result } = steady(def);
  const { left, right } = solution(model, result.state).terminals;
  assert.ok(Math.abs(left.current + right.current) <= 1e-9 * Math.max(Math.abs(left.current), 1e-30), `${left.current}, ${right.current}`);
});

test('the charged well at B = 100 recovers a constant leak flux', () => {
  const { model, result, sol } = steady(well(100));
  const plain = newton(model, coldStart(model, Vhat(model)), {});
  assert.equal(plain.ok, false);
  assert.match(plain.reason, /no step down to|isn't one flux/);
  assert.equal(result.diagnostics.probeIslandRetry, true);
  const want = fx.seriesLevels(model, sol, 'X+');
  assert.ok(sol.mu['X+'].every((v, k) => Math.abs(v / RT - want[k]) < 1e-8));
});

test('identities: each careful check is reached and says why, where the cheaper ones pass', () => {
  // with identities: false Newton returns the state its rows and its correction accept, with every
  // identity's verdict: here each is the one that sees the slow mode, and the state is wrong
  const blind = (def) => {
    const model = compile(def), r = solve(model, null, {}, { identities: false });
    assert.ok(r.ok, r.reason);
    return { model, r, sol: solution(model, r.state), id: r.diagnostics.identities };
  };
  // the cuts: the charged well at B = 60, its well 0.087 V low (it sits at 0.099980 V wherever the
  // barriers dominate: B = 16 … 28, and 1.26.0), the stretches passing. (Kirchhoff's verdict on this
  // blind state rides on terminal currents of ~1e-21 A/m² that the ramp's route decides: null from the
  // last point alone, failing from steady's secant predictor, at every B I tried from 50 to 80; the cuts
  // catch it either way, and every identity is judged, none behind another)
  const w = blind(well(60)), g = w.model.spec.grid, mid = (g.regionStart[2] + g.regionEnd[2]) >> 1;
  assert.equal(w.id.stretches, null);
  assert.match(w.id.cuts, /isn't one flux/);
  assert.ok(Math.abs(w.sol.mu['X+'][mid] / F - 0.09998) > 0.05, `the well at ${w.sol.mu['X+'][mid] / F} V`);
  const certified = solve(w.model, null, {});
  assert.ok(certified.ok, certified.reason);
  const s = solution(w.model, certified.state), want = fx.seriesLevels(w.model, s, 'X+');
  assert.ok(s.mu['X+'].every((v, i) => Math.abs(v / RT - want[i]) < 1e-8));
  // a stretch's balance alone: the isomers frozen at k_f = 1e-18, n_B/n_A where it began
  const z = blind(fx.isomers({ kf: 1e-18 }));
  assert.equal(z.id.kirchhoff, null);
  assert.equal(z.id.cuts, null);
  assert.match(z.id.stretches, /doesn't balance/);
  assert.ok(Math.abs(z.sol.amounts[1] / z.sol.amounts[0] - 0.5) < 1e-6, `${z.sol.amounts[1] / z.sol.amounts[0]} for K = 2.24`);
  // Kirchhoff, reached: the well at B = 52 (with the others; a charged stretch's imbalance is in
  // the terminals' currents too, so Kirchhoff never catches alone)
  const k = blind(well(52));
  assert.match(k.id.kirchhoff, /Kirchhoff fails/);
  // and on the slice's four devices, every identity silent
  for (const [name, def] of Object.entries(fx.all())) {
    const r = solve(compile(def), null, {});
    assert.deepEqual(r.diagnostics.identities, { kirchhoff: null, stretches: null, cuts: null }, name);
  }
});
