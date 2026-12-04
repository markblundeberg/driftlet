// A held current's Ramo weight that can't be found is never read as a number (state-current.js's
// refresh, advance.js's readings; the Neon landing review's finding 1). A refresh whose left solve
// failed left an earlier refresh's usable standing, and advance read every terminal after the failed
// one on a zeroed λ: its current its supplies' rates alone (0 at a capacitive port), its estimate 0, ok
// and silent. On the 24-port myelinated axon the left solve stalled for real, on a row whose exact
// terms vanish (the stimulus port's V at a held current): the internodes read 0 where their ledgers
// said 7.74 A/m².
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile as compileModel } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { stateCurrent } from '../src2/state-current.js';
import { stepEquation } from '../src2/step-equation.js';
import { storagePlan } from '../src2/storage.js';
import { sample } from '../src2/step-newton.js';
import { evaluate } from '../src2/assemble.js';
import { compile, FARADAY as F, GAS_CONSTANT } from '../src2/index.js';
import { hodgkinHuxley, semiconductor, metal, ohmic } from '../src2/kit.js';
import { pore } from './port-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };

// A failure planted in the reading's left solves: every operator shares one prototype, and only
// state-current.js's refresh calls solveT from that file. p.at(fail): from here, fail(k) is asked at
// each solve, k the reading's factorizations since (one a refresh that weighs).
function plant(proto) {
  const { factor, solveT } = proto, from = () => /state-current\.js/.test(new Error().stack);
  const p = { refreshes: 0, fail: () => false };
  proto.factor = function (options) { if (from()) p.refreshes++; return factor.call(this, options); };
  proto.solveT = function (rhs, out, options) {
    if (from() && p.fail(p.refreshes)) return { ok: false, reason: 'planted', steps: 0, backward: 1, forward: Infinity, digitsLost: 0, x: out };
    return solveT.call(this, rhs, out, options);
  };
  p.at = (fail) => { p.refreshes = 0; p.fail = fail; };
  p.restore = () => { proto.factor = factor; proto.solveT = solveT; };
  return p;
}

// The pore (three terminals, none a source: no Kirchhoff mirror), its electrode stepped from rest. Its
// readings refresh after the jump (1), at each landing (once each, at x: the error is ∇I·E there, advance.js
// errorsAt), and at the end.
test('a left solve that fails is named, never read as a zero: refused under the promise, a warning under \'local\', at the end and at a landing', () => {
  const m = compileModel(pore({ grid: { hmin: 2e-7, hmax: 2e-7 } })), s = ran(solve(m, null, {}), 'at rest');
  const eqn = stepEquation(m, m.drive(), storagePlan(m), { rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8 }, { conservationError: 0 });
  const sc = stateCurrent(m, eqn), x = sample(m);
  x.u.set(s.state.u); x.uLo.set(s.state.uLo); x.V.set(s.state.driveSample); evaluate(m, x.u, x.uLo, x.V, x.ws);
  assert.ok(sc.refresh(x).usable, 'the first refresh');
  const p = plant(Object.getPrototypeOf(sc.state.op));
  try {
    // refresh's own contract: a failed left solve is this refresh's, not usable, lost, and named
    p.at(() => true);
    const r = sc.refresh(x);
    assert.ok(!r.usable && !r.ok && r.lost && /the solve for right's Ramo weight \(how its current reads the state\): planted/.test(r.why), JSON.stringify({ ...r, op: undefined }));
    const s0 = { ...s.state, time: 0 }, c = { V: { electrode: 0.005 } }, names = ['left', 'right', 'electrode'];
    const refused = (a, what) => {
      assert.equal(a.ok, false, `${what}: ${a.ok && JSON.stringify(a.state.terminals.electrode)}`);
      assert.match(a.reason, /contact 'left', contact 'right', port 'electrode': their currents have no error estimate \(the solve for right's Ramo weight \(how its current reads the state\): planted\), so the promise on them can't be kept$/, what);
    };
    const warned = (a, what) => {
      ran(a, what);
      const w = a.warnings.find((y) => y.code === 'advance.estimate-lost');
      assert.ok(w && names.every((n) => w.terminals.includes(n)) && /planted/.test(w.message), `${what}: ${JSON.stringify(a.warnings)}`);
      return a;
    };
    // at the end (refresh 2): each current its ledger's, its estimate NaN, never 0 read as one
    // (under the promise: its estimate lost at the end, the call is refused)
    p.at((k) => k >= 2);
    refused(advance(m, s0, c, { t1: 1e-6 }), 'at the end, the promise');
    p.at((k) => k >= 2);
    const end = warned(advance(m, s0, c, { t1: 1e-6, errorControl: 'local' }), 'at the end, \'local\'');
    for (const n of names) {
      const y = end.state.terminals[n];
      assert.ok(Number.isNaN(y.currentError) && y.current === y.ledger.current, `${n}: ${y.current} (ledger ${y.ledger.current}), its estimate ${y.currentError}`);
    }
    assert.ok(Math.abs(end.state.terminals.electrode.current) > 1e3, 'the electrode\'s current, the ledger\'s');
    // at a landing alone (its refresh, 2; the second landing, 3, and the end, 4, read). Under the promise,
    // with a budget the whole call fits in (the call as without one)
    const record = { at: [5e-7, 1e-6] }, landing = (k) => k === 2;
    p.at(landing);
    refused(advance(m, s0, c, { t1: 1e-6, record, budgetMs: 1e9 }), 'at a landing, the promise');
    p.at(landing);
    const landed = warned(advance(m, s0, c, { t1: 1e-6, errorControl: 'local', record }), 'at a landing, \'local\'');
    for (const n of names) {
      const tr = landed.trace.terminals[n];
      // (row 0 the call's start, read before any refresh the plant reaches: its estimate the carried one's)
      assert.ok(Number.isFinite(tr.currentError[0]) && Number.isNaN(tr.currentError[1]) && Number.isFinite(tr.currentError[2]) && Number.isFinite(landed.state.terminals[n].currentError), `${n}: ${tr.currentError}`);
    }
    assert.ok(Math.abs(landed.trace.terminals.electrode.current[1]) > 1e3, `the landing's current, the ledger's: ${landed.trace.terminals.electrode.current[1]}`);
  } finally {
    p.restore();
  }
});

// The myelinated axon of saltatory.test.js (nodes of Ranvier every millimetre, 24 ports and the
// stimulus), cold from its c0, its stimulus held at I = 0.
const T = 273.15 + 18.5, RT = GAS_CONSTANT * T, VT = RT / F, mV = 1e-3;
const z = { 'Na+': 1, 'K+': 1, 'Cl-': -1, 'A-': -1 };
const E = { 'Na+': 50 * mV, 'K+': -77 * mV, 'Cl-': -54.387 * mV };
const IN = { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 };
const OUT = Object.fromEntries(['Na+', 'K+', 'Cl-'].map((sp) => [sp, IN[sp] * Math.exp((z[sp] * E[sp]) / VT)]));
const G = { 'Na+': 1200, 'K+': 360, 'Cl-': 3 }, Cm = 0.01;
const DA = 1e-11, D = (1 / 0.354 / ((F * F) / RT) - DA * IN['A-']) / (IN['Na+'] + IN['K+'] + IN['Cl-']);
const a5 = 5e-6, am5 = 2 / a5, nodes = 12, Ln = 1e-6, Li = 1e-3, P = Ln + Li, gN = 5;
function axon() {
  const gates = hodgkinHuxley({ T }).gates, offset = (sp) => (VT / z[sp]) * Math.log(OUT[sp] / 1000), sp = (Dv) => ({ D: Dv, mu0: 0, cRef: 1000 });
  const ports = {};
  for (let k = 0; k < nodes; k++) {
    ports[`node${k}`] = {
      region: 'axon', window: [k * P, k * P + Ln], V: 0, terminal: 'K+', area: am5, capacitance: { C: Cm, zeroCharge: 0 }, gates,
      species: {
        'Na+': { type: 'conductance', G: gN * G['Na+'] * am5, offset: offset('Na+'), gates: { m: 3, h: 1 } },
        'K+': { type: 'conductance', G: gN * G['K+'] * am5, offset: offset('K+'), gates: { n: 4 } },
        'Cl-': { type: 'conductance', G: G['Cl-'] * am5, offset: offset('Cl-') },
      },
    };
    if (k < nodes - 1) ports[`myelin${k}`] = { region: 'axon', window: [k * P + Ln, (k + 1) * P], V: 0, area: am5, capacitance: { C: Cm / 200, zeroCharge: 0 } };
  }
  ports.stim = { region: 'axon', window: [0, Ln], V: 0, terminal: 'K+', species: { 'K+': { type: 'conductance', G: 100 / (Ln * 2.5) } } };
  return {
    T, species: Object.entries(z).map(([name, zz]) => ({ name, z: zz })),
    materials: { axoplasm: { epsr: 0, species: { 'Na+': sp(D), 'K+': sp(D), 'Cl-': sp(D), 'A-': sp(DA) } } },
    regions: [{ name: 'axon', material: 'axoplasm', length: (nodes - 1) * P + Ln, c0: IN }],
    contacts: { left: {}, right: {} }, ports, grid: { hmin: 20e-6, hmax: 20e-6 },
  };
}

// The review's call, 6.884e-5 s under 'local': at its end the factor of the reading's equation lost 8.2
// digits and put 3e-14 into the stimulus port's λ_V, whose row K_VV·λ_V = 0 is a single term, so its
// backward error stayed 1 while refinement took 9 digits off it a step: "stalled". Now no row is asked
// below 1e-13 of the rhs's largest entry, and every current is the state's, equal to its ledger here.
// And under the promise at 1e-8 s the resolution's left solve stalled on rows where μ is subnormal (the
// spike hasn't reached them), 23 of the 24 currents unestimated.
test('the myelinated axon: every port\'s Ramo weight found, its current never 0 where its ledger isn\'t, and its resolution under the promise', () => {
  const dev = compile(axon());
  const r = ran(dev.advance({ by: 6.884e-5, I: { stim: 0 }, rtol: 1e-4, numerics: { errorControl: 'local' } }), 'to 6.884e-5 s, \'local\'');
  assert.equal(r.diagnostics.currentReading, undefined);
  assert.deepEqual(r.warnings.map((w) => w.code), []);
  let ports = 0;
  for (const [n, y] of Object.entries(r.state.terminals)) {
    if (!(Math.abs(y.ledger.current) > 1e-6)) continue;
    ports++;
    assert.ok(Math.abs(y.current - y.ledger.current) <= 1e-6 * Math.abs(y.ledger.current) && Number.isFinite(y.currentError) && y.currentError !== 0, `${n}: ${y.current} (ledger ${y.ledger.current}), its estimate ${y.currentError}`);
  }
  assert.equal(ports, 23, 'each node and internode carries a current');
  const p = ran(dev.advance({ by: 1e-8, I: { stim: 0 }, rtol: 1e-4 }), 'to 1e-8 s, the promise');
  assert.ok(!p.diagnostics.currentPromise.unestimated && p.diagnostics.currentReading === undefined, `${p.diagnostics.currentPromise.unestimated?.length} unestimated: ${p.diagnostics.currentReading}`);
  assert.ok(p.diagnostics.currentPromise.ratio <= 3, `${p.diagnostics.currentPromise.ratio}`);
  for (const [n, y] of Object.entries(p.state.terminals)) assert.ok(Number.isFinite(y.currentResolution) && Number.isFinite(y.currentError), `${n}: ${y.currentResolution}`);
});

// stress2's mos 0 (GaAs, p 3.9e16 cm⁻³, a 1 nm oxide under a Pt gate, SRH at 8 ns), its gate stepped
// 0.15 V and read 3.3e-5 s on. The left contact's λ is ±1, but the factor's first answer for it was
// 2^34 off on a depleted carrier's rows (holes at the inverted surface, electrons in the p bulk: a
// column of K scaled by a density near 1e-30), and refinement, taking ten digits a step off the
// correction, was called stalled on its forward estimate |d|/|x|, near 1 while the error exceeds the
// iterate (operator.js). On 2b4128a this case stalled at every refresh and returned the ledger's
// current, its estimate NaN, under advance.current-unestimated; on a657799 it was refused as lost.
// The reference, two routes: promise: false at rtol 1e-7 and 1e-8, −5.570061557766609e-7 and
// −5.57006155776686e-7 A/m² (and the promise at rtol 1e-6, −5.570061557767033e-7).
test('a MOS whose minority carriers are depleted: the left contact\'s Ramo weight found, its current held to the promise against a reference', () => {
  const dev = compile({
    T: 300,
    library: [semiconductor('GaAs'), metal('Pt'), { species: [], materials: { SiO2: { epsr: 3.9, species: {} } } }],
    regions: [
      { name: 'bulk', material: 'GaAs', length: 9.379453101309188e-7, acceptors: 0.03929377267293621 },
      { name: 'oxide', material: 'SiO2', length: 1.0108841615788033e-9, grid: { hmin: 1.0108841615788033e-10, hmax: 2.527210403947008e-10 } },
      { name: 'gate', material: 'Pt', length: 50e-9 },
    ],
    interfaces: { 'bulk|oxide': { dipole: 0 }, 'oxide|gate': { capacitance: { C: 100, zeroCharge: -0.5141153098084033 } } },
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { GaAs: { tauN: 7.969514327682294e-9, tauP: 7.969514327682294e-9 } } }],
    grid: { hmin: 2.842926753795941e-10, hmax: 1.7185570741411824e-8, ratio: 1.1046176618733443 },
  });
  const rest = ran(dev.solve({ V: { right: 0 } }), 'at rest');
  const a = ran(dev.advance({ from: rest, by: 3.31913024245634e-5, V: { right: 0.14962284149136396 } }), 'the step');
  assert.equal(a.diagnostics.currentReading, undefined);
  assert.ok(!a.warnings.some((w) => /^advance\.(current-unestimated|estimate-lost)$/.test(w.code)), JSON.stringify(a.warnings.map((w) => w.code)));
  const { left, right } = a.terminals, ref = -5.57006155776686e-7;
  assert.ok(Number.isFinite(left.currentError) && Number.isFinite(left.currentResolution), `${left.currentError}, ${left.currentResolution}`);
  // (the promise: within 3·rtol of it, rtol 1e-3, its floors aside)
  assert.ok(Math.abs(left.current - ref) <= 3e-3 * Math.abs(ref), `${left.current} against ${ref}`);
  assert.ok(Math.abs(right.current + left.current) <= 1e-9 * Math.abs(ref), `Kirchhoff: ${right.current}, ${left.current}`);
});
