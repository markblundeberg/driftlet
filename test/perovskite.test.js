// The kit's perovskite cell on 2.0, against an independent code: J–V hysteresis in IonMonger's default
// planar cell (TiO₂ | MAPbI₃ with mobile iodide vacancies | spiro-OMeTAD), computed by IonMonger
// (finite elements in MATLAB/Octave, Courtier et al. 2019) and by driftlet, scan by scan from 1 mV/s to
// 1 kV/s, with bulk SRH on and off. The scans and how they were made are in test/fixtures/ionmonger.
// 1.x's test/ionmonger.test.js, ported, its tolerances tightened (each about twice what 2.0 measures).
//
// 2.0 differs from 1.x here: perovskiteCell's V is a number (a waveform is a call's control, so the
// loop is advance({ from: held, V: { right: wave } })); hysteresis reads a 2.0 trace, whose current is
// into the device (the current out is −current), and names each sweep by its direction where 1.x's
// called the one before the turn rev; and the scan runs under advance's promise (rtol 1e-3), where
// 1.x's took tol 1e-4 per step. The cell is 1.x's to the parameter: its steady currents agree with
// 1.x's within 3e-9 at 0 to 1.2 V (measured 6 Dec 2026, kit-c6 scratch/vs1x.mjs), which this file
// can't check once src/ is 2.0.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile } from '../src/index.js';
import { perovskiteCell, PEROVSKITE_SCANS, hysteresis, describe } from '../src/kit.js';
import { AVOGADRO, FARADAY, GAS_CONSTANT } from '../src/constants.js';

const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });
const reference = (set, rate) => readFileSync(new URL(`fixtures/ionmonger/${set}_${rate}.csv`, import.meta.url), 'utf8').trim().split('\n').map((line) => line.split(',').map(Number));
// IonMonger's rows [t, V, J (mA/cm², photocurrent positive)] as a 2.0 trace: current into the device, A/m²
const asTrace = (rows) => ({ t: rows.map((r) => r[0]), terminals: { right: { V: rows.map((r) => r[1]), current: rows.map((r) => -10 * r[2]) } } });
const RATES = [0.001, 0.01, 0.1, 1, 10, 100, 1000];
const SETS = [['full', 'full', true, "IonMonger's full defaults"], ['scan', 'noBulkSRH', false, 'bulk SRH off']];

test("perovskiteCell is IonMonger's parameters_template.m, every number as IonMonger states it (read back from the definition)", () => {
  // IonMonger 2.0's parameters_template.m, transcribed from its text (per m³, eV, m²/s, s, m/s, m)
  const IM = { T: 298, b: 400e-9, epsp: 24.1, alpha: 1.3e7, Ec: -3.7, Ev: -5.4, Dn: 1.7e-4, Dp: 1.7e-4, gc: 8.1e24, gv: 5.8e24, N0: 1.6e25, DIinf: 6.5e-8, EAI: 0.58,
    dE: 1e24, gcE: 5e25, EcE: -4.0, bE: 100e-9, epsE: 10, DE: 1e-5, dH: 1e24, gvH: 5e25, EvH: -5.1, bH: 200e-9, epsH: 3, DH: 1e-6,
    tn: 3e-9, tp: 3e-7, vnE: 1e5, vpE: 10, vnH: 0.1, vpH: 1e5, Fph: 1.4e21 };
  const def = perovskiteCell(), M = def.materials, per = (c) => c * AVOGADRO, eV = (mu) => mu / FARADAY;
  const kT = (GAS_CONSTANT * IM.T) / FARADAY; // V (IonMonger's kB·T, its kB CODATA 2014's: 4e-7 apart)
  const same = (a, b, what) => assert.ok(Math.abs(a / b - 1) < 1e-12, `${what}: ${a} against IonMonger's ${b}`);
  same(def.T, IM.T, 'T');
  assert.deepEqual(def.regions.map((r) => [r.name, r.material]), [['TiO₂', 'TiO₂'], ['MAPbI₃', 'MAPbI₃'], ['spiro-OMeTAD', 'spiro-OMeTAD']]);
  [IM.bE, IM.b, IM.bH].forEach((L, k) => same(def.regions[k].length, L, `${def.regions[k].name} width`));
  same(def.regions[0].fixedCharge / FARADAY, IM.dE / AVOGADRO, 'TiO₂ donors');
  same(-def.regions[1].fixedCharge / FARADAY, IM.N0 / AVOGADRO, 'the vacancies\' background');
  same(per(def.regions[1].c0['V+']), IM.N0, 'the mean vacancy density');
  same(-def.regions[2].fixedCharge / FARADAY, IM.dH / AVOGADRO, 'spiro acceptors');
  [['TiO₂', IM.epsE], ['MAPbI₃', IM.epsp], ['spiro-OMeTAD', IM.epsH]].forEach(([m, e]) => same(M[m].epsr, e, `${m} εr`));
  const S = (m, s) => M[m].species[s];
  same(eV(S('TiO₂', 'e-').mu0), IM.EcE, 'TiO₂ E_c'); same(per(S('TiO₂', 'e-').cRef), IM.gcE, 'TiO₂ g_c'); same(S('TiO₂', 'e-').D, IM.DE, 'TiO₂ D');
  same(eV(S('MAPbI₃', 'e-').mu0), IM.Ec, 'E_c'); same(per(S('MAPbI₃', 'e-').cRef), IM.gc, 'g_c'); same(S('MAPbI₃', 'e-').D, IM.Dn, 'D_n');
  same(-eV(S('MAPbI₃', 'h+').mu0), IM.Ev, 'E_v'); same(per(S('MAPbI₃', 'h+').cRef), IM.gv, 'g_v'); same(S('MAPbI₃', 'h+').D, IM.Dp, 'D_p');
  same(S('MAPbI₃', 'V+').D, IM.DIinf * Math.exp(-IM.EAI / kT), 'D_I');
  assert.ok(Math.abs(S('MAPbI₃', 'V+').D / 1.0e-17 - 1) < 0.02, `D_I ${S('MAPbI₃', 'V+').D} m²/s (IonMonger's 1e-17 at 298 K, its header says)`);
  same(-eV(S('spiro-OMeTAD', 'h+').mu0), IM.EvH, 'spiro E_v'); same(per(S('spiro-OMeTAD', 'h+').cRef), IM.gvH, 'spiro g_v'); same(S('spiro-OMeTAD', 'h+').D, IM.DH, 'spiro D');
  // the faces: IonMonger's R_l (nondimensionalise.m) written out is SRH with n₁ = (d_E/n₀)·n_i at the TiO₂
  // face and n₁ = n_i at the spiro face, n₀ = g_c e^((EfE − E_c)/kT), EfE = E_cE + kT ln(d_E/g_cE)
  const ni = Math.sqrt(IM.gc * IM.gv) * Math.exp((IM.Ev - IM.Ec) / (2 * kT)), n0 = IM.gc * Math.exp((IM.EcE + kT * Math.log(IM.dE / IM.gcE) - IM.Ec) / kT);
  const [etl, htl] = [def.interfaces['TiO₂|MAPbI₃'], def.interfaces['MAPbI₃|spiro-OMeTAD']];
  assert.equal(etl.dipole, 0); assert.equal(htl.dipole, 0);
  assert.equal(etl.reactions[0].equation, 'e-(left) + h+ = 0'); assert.equal(htl.reactions[0].equation, 'e- + h+(right) = 0');
  same(etl.reactions[0].srh.vn, IM.vnE, 'v_nE'); same(etl.reactions[0].srh.vp, IM.vpE, 'v_pE'); same(per(etl.reactions[0].srh.n1), (IM.dE / n0) * ni, 'n₁ at the TiO₂');
  same(htl.reactions[0].srh.vn, IM.vnH, 'v_nH'); same(htl.reactions[0].srh.vp, IM.vpH, 'v_pH'); same(per(htl.reactions[0].srh.n1), ni, 'n₁ at the spiro');
  const srh = def.bulkReactions[0].srh['MAPbI₃'];
  same(srh.tauN, IM.tn, 'τ_n'); same(srh.tauP, IM.tp, 'τ_p'); assert.equal(srh.n1, undefined, 'midgap: n₁ = n_i, the default');
  assert.deepEqual(perovskiteCell({ bulkSRH: false }).bulkReactions, []);
  same(per(def.light.sun.flux), IM.Fph, 'the photon flux'); same(def.light.sun.alpha, IM.alpha, 'α');
  same(per(perovskiteCell({ light: 0.25 }).light.sun.flux), 0.25 * IM.Fph, 'a quarter sun');
  assert.deepEqual([def.light.sun.material, def.light.sun.from, def.light.sun.toward], ['MAPbI₃', undefined, undefined], 'lit from x = 0, through the TiO₂');
  assert.deepEqual([def.contacts.left.V, def.contacts.right.V, perovskiteCell({ V: 0.9 }).contacts.right.V], [0, 1.2, 0.9]);
  assert.equal(JSON.stringify(JSON.parse(JSON.stringify(def))), JSON.stringify(def), 'plain data');
});

test('perovskiteCell refuses what it doesn\'t take, naming the 2.0 spelling', () => {
  kitError(() => perovskiteCell({ V: { t: [0, 1], values: [1.2, 0] } }), /a waveform is a call's control in 2\.0, dev\.advance\(\{ from, to, V: \{ right: wave \} \}\)/);
  kitError(() => perovskiteCell({ V: { I: 0 } }), /a held current is a call's control in 2\.0, dev\.solve\(\{ I: \{ right: 0 \} \}\)/);
  kitError(() => perovskiteCell({ v: 1 }), /"v" is not an option \(V, light, bulkSRH\)/);
  kitError(() => perovskiteCell({ light: -1 }), /light is the illumination in suns, ≥ 0/);
  kitError(() => perovskiteCell({ bulkSRH: 'no' }), /bulkSRH is true/);
  kitError(() => perovskiteCell(1.2), /takes an options object/);
});

test('the cell in steady state: dark at 0 V it is at equilibrium (no current, no reaction); lit, every pair made is collected or recombines, J = F(G − R_bulk − R_faces), Beer–Lambert absorbed in full, the vacancies all kept; describe() reads it right', () => {
  const dark = compile(perovskiteCell({ V: 0, light: 0 })).solve();
  assert.ok(dark.ok, dark.reason);
  assert.ok(Math.abs(dark.terminals.right.current) < 1e-12, `dark at 0 V: ${dark.terminals.right.current} A/m²`);
  for (const f of Object.values(dark.interfaces)) assert.ok(Math.abs(f.rates[0].total) < 1e-20, `${f.rates[0].equation}: ${f.rates[0].total}`);
  const b = 400e-9, N0 = 1.6e25 / AVOGADRO, Fph = 1.4e21 / AVOGADRO, alpha = 1.3e7;
  const dev = compile(perovskiteCell());
  let r = dev.solve();
  for (const V of [1.2, 1.1, 0.9, 0]) {
    r = dev.solve({ from: r, V: { right: V } });
    assert.ok(r.ok, r.reason);
    const G = r.light.sun.total, Rb = r.bulkReactions[0].total, Rf = Object.values(r.interfaces).reduce((s, f) => s + f.rates[0].total, 0);
    assert.ok(Math.abs(G / (Fph * -Math.expm1(-alpha * b)) - 1) < 1e-9, `Beer–Lambert, absorbed in full: ${G}`);
    const Jout = -r.terminals.right.current;
    assert.ok(Math.abs(Jout / (FARADAY * (G - Rb - Rf)) - 1) < 1e-6, `${V} V: J ${Jout} against F(G − R) ${FARADAY * (G - Rb - Rf)}`);
    assert.ok(Math.abs(r.terminals.left.current + r.terminals.right.current) < 1e-9 * Math.abs(Jout), 'one current through');
    // (the vacancies are confined to the perovskite: their amount is c0's, N₀·b)
    assert.deepEqual(r.amounts.map((a) => [a.label, a.closed]), [["V+ in region 'MAPbI₃'", true]]);
    assert.ok(Math.abs(r.amounts[0].amount / (N0 * b) - 1) < 1e-12, `${V} V: the vacancies hold ${r.amounts[0].amount / (N0 * b)} of N₀·b`);
  }
  // at 0 V it is near IonMonger's own J0 at the slowest scan (a loop at 1 mV/s is nearly steady there)
  assert.ok(Math.abs(-r.terminals.right.current - PEROVSKITE_SCANS.full[0].J0) < 0.5, `J at 0 V: ${-r.terminals.right.current} A/m²`);
  // the perovskite's Debye length is its vacancies' alone (the background doesn't move)
  const text = describe(perovskiteCell());
  const lambda = Math.sqrt((24.1 * 8.8541878128e-12 * GAS_CONSTANT * 298) / (FARADAY * FARADAY * N0));
  assert.match(text, new RegExp(`MAPbI₃ \\[MAPbI₃\\] .*Debye length ${(lambda * 1e9).toPrecision(3)} nm`));
  assert.match(text, /e- \+ h\+ = 0 \(SRH\) in MAPbI₃/);
});

test("PEROVSKITE_SCANS is IonMonger's runs, as hysteresis() reads them from its scans (as 2.0 traces)", () => {
  assert.ok(Object.isFrozen(PEROVSKITE_SCANS.full[0].rev));
  for (const [set, key] of SETS) {
    assert.deepEqual(PEROVSKITE_SCANS[key].map((r) => r.rate), RATES);
    for (const ref of PEROVSKITE_SCANS[key]) {
      const rows = reference(set, ref.rate), half = 1.2 / ref.rate, m = hysteresis(asTrace(rows), half);
      const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${set} ${ref.rate} V/s ${what}: ${a} vs ${b}`);
      near(m.hi, ref.hi, 5e-6, 'hi');
      near(rows.find(([t]) => Math.abs(t - half) < 1e-9 * half)[2] * 10, ref.J0, 0.006, 'J0');
      for (const s of ['rev', 'fwd']) {
        near(m[s].Pmax, ref[s].Pmax, 0.006, `${s} Pmax`);
        near(m[s].Voc, ref[s].Voc, 5e-6, `${s} Voc`);
      }
      // the turn read from the trace is the scan's own (IonMonger's rows land on it)
      near(hysteresis(asTrace(rows)).turn, half, 1e-9 * half, 'the default turn');
    }
  }
});

test('hysteresis on loops with a known answer: power out is −V·I, the cell\'s voltage against the other terminal, each sweep named by its direction, the turn at the voltage\'s extreme; refusals that say why', () => {
  // two straight J–V lines, I_out = a(V_oc − V): P_max = a·V_oc²/4 at V_oc/2, a point of the grid (V every 10 mV)
  const line = { rev: [400, 1.1], fwd: [380, 1.0] };
  const out = (s, V) => line[s][0] * (line[s][1] - V);
  const t = [], V = [], Iout = [];
  for (let k = 0; k <= 240; k++) {
    const down = k <= 120, v = down ? 1.2 - 0.01 * k : 0.01 * (k - 120);
    t.push(k * 0.05); V.push(v); Iout.push(out(down ? 'rev' : 'fwd', v));
  }
  const expect = (m, what) => {
    for (const s of ['rev', 'fwd']) {
      const [a, Voc] = line[s];
      assert.ok(Math.abs(m[s].Pmax / ((a * Voc * Voc) / 4) - 1) < 1e-12, `${what} ${s}: P_max ${m[s].Pmax}`);
      assert.ok(Math.abs(m[s].Voc - Voc) < 1e-12, `${what} ${s}: V_oc ${m[s].Voc}`);
    }
    const hi = (400 * 1.21 - 380 * 1.0) / (400 * 1.21);
    assert.ok(Math.abs(m.hi - hi) < 1e-12, `${what}: hi ${m.hi} against ${hi}`);
  };
  const right = { t, terminals: { right: { V, current: Iout.map((i) => -i) } } };
  expect(hysteresis(right, 6), 'one terminal');
  expect(hysteresis(right), 'the turn read from the trace');
  assert.equal(hysteresis(right).turn, 6);
  expect(hysteresis(right, { turn: 6, terminal: 'right' }), 'terminal named');
  expect(hysteresis(right, { terminal: 'right' }), 'terminal named, the turn read');
  expect(hysteresis(right, { turn: 6 }), 'the turn as an option');
  kitError(() => hysteresis(right, 6, { terminal: 'right' }), /hysteresis\(trace, turn, \{ terminal \}\) became hysteresis\(trace, \{ turn, terminal \}\)/);
  kitError(() => hysteresis(right, { turns: 6 }), /"turns" is not an option \(turn, terminal\)/);
  // both terminals, the left at 0.3 V: the cell's voltage is the difference
  expect(hysteresis({ t, terminals: { left: { V: V.map(() => 0.3), current: Iout }, right: { V: V.map((v) => v + 0.3), current: Iout.map((i) => -i) } } }, 6), 'both terminals');
  // the same cell turned around, driven at the left: the terminal that moves, its current out −current
  expect(hysteresis({ t, terminals: { left: { V, current: Iout.map((i) => -i) }, right: { V: V.map(() => 0), current: Iout } } }, 6), 'driven at the left');
  // driven at its negative terminal (F1, fable-landing): the left moves through −V with the right at 0, so
  // the cell's voltage against the other terminal is −V, and the current into the left is the current out
  // of the cell (+Iout). Read from either end it is one loop: the polarity flipped, the same figures (a
  // reading of this trace as V < 0 swapped the sweeps and gave V_oc −1.0 V and an index of −0.495 on
  // IonMonger's own loop)
  const negative = { t, terminals: { left: { V: V.map((v) => -v), current: Iout }, right: { V: V.map(() => 0), current: Iout.map((i) => -i) } } };
  expect(hysteresis(negative, 6), 'driven at the negative terminal');
  expect(hysteresis(negative), 'driven at the negative terminal, its turn read');
  expect(hysteresis({ t, terminals: { left: negative.terminals.left } }, 6), 'the negative terminal alone');
  // …and one that stays below V_oc from that end (0.9 → 0 → 0.9 V): read, not refused; V_oc never reached
  const short = (tr) => ({ t: t.slice(30, 211), terminals: Object.fromEntries(Object.entries(tr.terminals).map(([k, v]) => [k, { V: v.V.slice(30, 211), current: v.current.slice(30, 211) }])) });
  for (const [what, tr] of [['positive', right], ['negative', negative]]) {
    const m = hysteresis(short(tr));
    assert.ok(Math.abs(m.rev.Pmax / ((400 * 1.1 * 1.1) / 4) - 1) < 1e-12 && Math.abs(m.fwd.Pmax / ((380 * 1.0 * 1.0) / 4) - 1) < 1e-12, `below V_oc from the ${what} end: ${JSON.stringify(m)}`);
    assert.ok(Number.isNaN(m.rev.Voc) && Number.isNaN(m.fwd.Voc), `below V_oc from the ${what} end: V_oc ${m.rev.Voc}, ${m.fwd.Voc}`);
  }
  // the forward sweep first, 0 → 1.2 → 0: rev is still the sweep where the voltage falls
  const fwdFirst = { t, terminals: { right: { V: [...V.slice(120), ...V.slice(1, 121)], current: [...Iout.slice(120), ...Iout.slice(1, 121)].map((i) => -i) } } };
  expect(hysteresis(fwdFirst, 6), 'the forward sweep first');
  expect(hysteresis(fwdFirst), 'the forward sweep first, its turn read');
  // a point the solve couldn't read (NaN, as IonMonger's first row) is left out
  expect(hysteresis({ t, terminals: { right: { V, current: [NaN, ...right.terminals.right.current.slice(1)] } } }, 6), 'a NaN');
  // refusals
  kitError(() => hysteresis({ t, voltage: V, current: Iout }, 6), /1\.x's trace \{ t, voltage, current \} became a 2\.0 trace/);
  kitError(() => hysteresis({ kind: 'advance', ok: true, terminals: {} }, 6), /hysteresis\(r\.trace\), not the result/);
  kitError(() => hysteresis(right, 20), /turn is the time the scan turns, inside the trace \(0 to 12 s\)/);
  kitError(() => hysteresis(right, 3), /the voltage turns back inside the sweep after the turn/);
  const falling = { t: t.slice(0, 121), terminals: { right: { V: V.slice(0, 121), current: right.terminals.right.current.slice(0, 121) } } };
  kitError(() => hysteresis(falling, 3), /both sweeps fall in voltage/);
  // the current's sign wrong (the current out given as the current into the device): no power where a lit cell delivers it
  kitError(() => hysteresis({ t, terminals: { right: { V, current: Iout } } }, 6), /the rev sweep delivers no power where a lit cell does/);
  kitError(() => hysteresis({ t, terminals: { right: { V, current: Iout.map(() => 0) } } }, 6), /delivers no power/);
  kitError(() => hysteresis({ t, terminals: { left: { V, current: Iout }, right: { V, current: Iout } } }, 6), /both terminals' V move: name the driven one/);
  kitError(() => hysteresis({ t, terminals: { a: right.terminals.right, b: right.terminals.right, c: right.terminals.right } }, 6), /two-terminal cell/);
  kitError(() => hysteresis(right, { turn: 6, terminal: 'left' }), /terminal "left" isn't in the trace \(it has 'right'\)/);
  kitError(() => hysteresis(right, { turn: 6, termnial: 'right' }), /"termnial" is not an option/);
});

// The loop: steady at 1.2 V under light, then 1.2 → 0 → 1.2 V at the scan rate, from the held state,
// advance under its promise, each step at most 1/480 of the loop and the trace read every 1/480
function scan(dev, held, rate) {
  const half = 1.2 / rate;
  const r = dev.advance({ from: held, to: 2 * half, V: { right: { t: [0, half, 2 * half], values: [1.2, 0, 1.2] } }, maxStep: (2 * half) / 480, record: { every: (2 * half) / 480 } });
  assert.ok(r.ok && r.done !== false, `${rate} V/s: ${r.reason}`);
  assert.deepEqual(r.warnings.map((w) => w.code), [], `${rate} V/s`);
  return { trace: r.trace, rows: r.trace.t.map((t, k) => [t, r.trace.terminals.right.V[k], -r.trace.terminals.right.current[k] / 10]), half };
}

for (const [set, key, bulkSRH, what] of SETS) {
  test(`perovskite hysteresis against IonMonger (${what}), 1 mV/s to 1 kV/s: the index, J at 0 V, maximum power, V_oc and the whole J–V loop (to 0.02 mA/cm² where gentle, 0.5 mV where steep)`, () => {
    const dev = compile(perovskiteCell({ bulkSRH }));
    const held = dev.solve();
    assert.ok(held.ok, held.reason);
    for (const b of PEROVSKITE_SCANS[key]) {
      const { trace, rows: ours, half } = scan(dev, held, b.rate), theirs = reference(set, b.rate);
      const a = hysteresis(trace, half), at = `${b.rate} V/s`;
      // (measured 6 Dec 2026, worst of the seven: hi 2.9e-4, J0 0.020 A/m², P_max 0.077 W/m², V_oc 0.66 mV,
      // the loop 0.011 mA/cm² where gentle and 0.31 mV where steep; 1.x's test held 1.5e-3, —, 0.5, 2 mV,
      // 0.03 and 1 mV)
      assert.ok(Math.abs(a.hi - b.hi) < 6e-4, `${at}: hysteresis index ${a.hi} against IonMonger's ${b.hi}`);
      const J0 = ours.find(([t]) => Math.abs(t - half) < 1e-9 * half)[2] * 10;
      assert.ok(Math.abs(J0 - b.J0) < 0.05, `${at}: J at 0 V ${J0} against ${b.J0} A/m²`);
      for (const s of ['rev', 'fwd']) {
        assert.ok(Math.abs(a[s].Pmax - b[s].Pmax) < 0.2, `${at} ${s}: P_max ${a[s].Pmax} against ${b[s].Pmax} W/m²`);
        assert.ok(Math.abs(a[s].Voc - b[s].Voc) < 1e-3, `${at} ${s}: V_oc ${a[s].Voc} against ${b[s].Voc} V`);
      }
      // The loop itself, at IonMonger's own points (matched in time): as a current difference where the
      // curve is gentle, and as a voltage offset where it's steep (near V_oc it falls at up to 1100
      // mA/cm² per volt, so a sub-millivolt shift would read as a large current gap).
      let gentle = 0, steep = 0;
      for (let q = 1; q < theirs.length - 1; q++) {
        const [t, V, J] = theirs[q];
        if (!Number.isFinite(J) || V > 1.15 || t <= 0) continue;
        const k = ours.findIndex(([tk]) => tk >= t);
        if (k <= 0) continue;
        const [[t0, , J0a], [t1, , J1]] = [ours[k - 1], ours[k]];
        const gap = Math.abs(J0a + ((J1 - J0a) * (t - t0)) / (t1 - t0) - J);
        const slope = Math.abs((theirs[q + 1][2] - theirs[q - 1][2]) / (theirs[q + 1][1] - theirs[q - 1][1])); // mA/cm² per V
        if (slope < 50) gentle = Math.max(gentle, gap);
        else steep = Math.max(steep, gap / slope);
      }
      assert.ok(gentle < 0.02, `${at}: J differs by up to ${gentle} mA/cm² where the curve is gentle`);
      assert.ok(steep < 0.5e-3, `${at}: the steep part is offset by up to ${steep * 1000} mV`);
    }
  });
}
