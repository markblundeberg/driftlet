// A terminal whose V is an unknown (a held current's) held to advance's promise (its head): within 3×
// of (rtol + atol)·V_T at the call's end and at each landing of a trace, by a rerun that steps as at a
// tighter rtol, or refused by name. The case: the HH axon's spike, V_m growing on its own on the
// upstroke, where the carried error (voltageError) grows with it: at 2.2 ms the first run is 7.2× its
// scale under Milne's estimate and 4.8× under step doubling, at rtol 1e-3 and 1e-4 alike (the error
// goes as rtol there, so a tighter rtol, not the e-fold cap, brings it in).
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src/advance.js';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { axon } from './hh-fixtures.js';
import { compile as facade, units } from '../src/index.js';
import { ohmic, semiconductor } from '../src/kit.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
// a 0.2 A/m² pulse over 1–2 ms from rest
const drive = (t, side) => ({ I: { right: (t > 1e-3 || (t === 1e-3 && side === 'right')) && (t < 2e-3 || (t === 2e-3 && side === 'left')) ? 0.2 : 0 } });
const setup = () => {
  const m = compile(axon({ I: 0, analytic: true })), rest = ran(solve(m, null, { I: { right: 0 } }), 'rest');
  return { m, s0: { ...rest.state, time: 0 }, slot: m.layout.terminalSlot[1] };
};
// V_m at 2.2 ms: Milne's estimate at rtol 1e-8 (21,151 steps; its own carried estimate 2.7e-9 V, 1e-4
// of the scale at rtol 1e-3, 1e-3 at 1e-4; at rtol 1e-7 −0.0197152951)
const TRUTH = -0.0197153014675;

test('the axon\'s membrane V on its upstroke, a held current\'s: within 3× of (rtol + atol)·V_T after a rerun at a tighter rtol, voltageError its error', () => {
  const { m, s0, slot } = setup();
  for (const [rtol, errorEstimate] of [[1e-3, undefined], [1e-4, undefined], [1e-3, 'halves']]) {
    const a = ran(advance(m, s0, drive, { t1: 2.2e-3, breakpoints: [1e-3, 2e-3], rtol, ...(errorEstimate && { errorEstimate }) }), `rtol ${rtol}`);
    const V = (a.state.u[slot] + a.state.uLo[slot]) * m.VT, scale = (rtol + 1e-7) * m.VT, error = V - TRUTH;
    const vr = a.diagnostics.voltageRerun;
    assert.ok(vr && vr.runs[0].voltage.ratio > 3, `the first run over 3×: ${JSON.stringify(vr?.runs?.[0]?.voltage)}`);
    assert.match(vr.why, /^right's V's estimated error .* mV at t=0\.0022 was .*× its scale/);
    assert.ok(Math.abs(error) <= 3 * scale, `rtol ${rtol} ${errorEstimate ?? ''}: ${(Math.abs(error) / scale).toFixed(2)}× its scale, ${V} against ${TRUTH}`);
    assert.ok(Math.abs(a.state.terminals.right.voltageError / error - 1) <= 0.1, `voltageError ${a.state.terminals.right.voltageError} against the true error ${error}`);
    assert.ok(a.diagnostics.currentPromise.voltage.ratio <= 3);
  }
});

// The same spike recorded every 0.05 ms over 15 ms: its end is back at rest, the error damped, but the
// landing at 2.2 ms is held to the promise as the end is, so the call reruns for it.
test('a trace\'s landing on the upstroke is held to the promise on V as the call\'s end is', () => {
  const { m, s0 } = setup();
  const a = ran(advance(m, s0, drive, { t1: 15e-3, breakpoints: [1e-3, 2e-3], record: { every: 0.05e-3 } }), 'the spike recorded');
  const vr = a.diagnostics.voltageRerun, first = vr?.runs?.[0]?.voltage;
  assert.ok(first && first.landing && first.ratio > 3 && first.time > 2e-3 && first.time < 2.6e-3, `the first run's worst V on a landing of the upstroke: ${JSON.stringify(first)}`);
  const k = a.trace.t.findIndex((t) => Math.abs(t - 2.2e-3) < 1e-12), V = a.trace.terminals.right.V[k] - a.trace.terminals.left.V[k];
  assert.ok(Math.abs(V - TRUTH) <= 3 * 1e-3 * m.VT, `V_m at 2.2 ms on the trace: ${V} against ${TRUTH}, ${(Math.abs(V - TRUTH) / (1e-3 * m.VT)).toFixed(2)}× rtol·V_T`);
  assert.ok(a.diagnostics.currentPromise.voltage.ratio <= 3);
  // (its steps, held under the landings' 0.05 ms, short against its oscillation: no stability() check)
  assert.equal(a.diagnostics.restCheck, undefined, JSON.stringify(a.diagnostics.restCheck));
});

// A V error carried in over 3× (a state from errorControl 'local', which holds no promise at the end and
// doesn't rerun) can't be removed by rerunning the next call: refused at once, by name.
test('a held current\'s V error carried in over 3× its scale is said by name and size, and refused where it is past V_T', () => {
  const { m, s0 } = setup();
  const loose = ran(advance(m, s0, drive, { t1: 2.2e-3, breakpoints: [1e-3, 2e-3], errorControl: 'local' }), 'under local'), out = loose.state.terminals.right.voltageError;
  assert.ok(Math.abs(out) > 3 * 1e-3 * m.VT, `carried out: ${out} V`);
  const on = ran(advance(m, loose.state, drive, { t1: 2.3e-3 }), 'on'), w = on.warnings.find((x) => x.code === 'advance.accuracy');
  assert.ok(w && w.what === 'voltage' && w.terminal === 'right' && w.carriedIn > 3 && w.own <= 3, JSON.stringify(w));
  assert.equal(w.error, on.state.terminals.right.voltageError);
  // (the estimate is linear: one of some V_T says only that the state is nowhere near)
  const grown = (1.5 * m.VT) / Math.abs(out), E = loose.state.carried.E.map((v) => v * grown), far = advance(m, { ...loose.state, carried: { ...loose.state.carried, E } }, drive, { t1: 2.3e-3 });
  assert.equal(far.ok, false);
  assert.match(far.reason, /^right's V: its estimated error .* mV at t=.* is .*× its scale \(\(rtol \+ atol\)·V_T, .* mV\), over the promised 3×, and .*× its scale was carried in from before this call \(state\.carried\), which no rerun of this call removes/);
});

// The Milne review's M5: a held current's V on the lattice host (host-fixtures slab(), θ = 0.3, a port
// holding 1 A/m²: three terminals on a conductor, the step's matrix at h = 0 singular). Its V's carried
// error needs no reading of the current; it came back with no voltageError where the current was unread.
// The current is now read too (its terminals store nothing: their weights are zero, 2.0/conductor-
// reading), and the V's promise is as it was. V at 2000 s: −2.57756070e-3 V (rtol 1e-6 and 1e-7
// extrapolated as rtol; 1e-5 and 1e-6 give −2.57756059e-3), with the insertion's transition state
// taking a site (host.js vacant); the activity's kinetics alone read −2.60290378e-3 by the same route.
const HOST_V = -0.0025775607011;
test('a held current\'s V on a conductor with three terminals: its current read, voltageError returned, its V\'s error, and its promise kept', async () => {
  const { slab } = await import('./host-fixtures.js');
  const m = compile(slab({ theta: 0.3, I: 0, grid: { hmin: 2e-9, hmax: 4e-7, ratio: 1.1 } })), s0 = { ...ran(solve(m, null), 'rest').state, time: 0 };
  const slot = m.layout.terminalSlot[m.terminals.findIndex((t) => t.name === 'electrolyte')], drive = { I: { electrolyte: 1 } };
  for (const options of [{}, { errorControl: 'local' }]) {
    const a = ran(advance(m, s0, drive, { t1: 2000, ...options }), JSON.stringify(options));
    assert.ok(!a.warnings.some((w) => w.code === 'advance.current-unestimated') && Number.isFinite(a.state.terminals.right.currentError), 'the current read');
    const T = a.state.terminals.electrolyte, error = (a.state.u[slot] + a.state.uLo[slot]) * m.VT - HOST_V, scale = (1e-3 + 1e-7) * m.VT;
    assert.ok(Number.isFinite(T.voltageError), `${JSON.stringify(options)}: voltageError ${T.voltageError}`);
    assert.ok(Math.abs(T.voltageError / error - 1) <= 0.15, `${JSON.stringify(options)}: voltageError ${T.voltageError} V against the true error ${error} V`);
    assert.ok(Math.abs(a.diagnostics.currentPromise.voltage.ratio - Math.abs(T.voltageError) / scale) <= 1e-9, 'the promise reads the same estimate');
  }
  // (and an error over 3× carried in from a 'local' run said by name and size, this call's own share within its promise)
  const loose = ran(advance(m, s0, drive, { t1: 1000, rtol: 1e-2, errorControl: 'local' }), 'under local');
  const on = advance(m, loose.state, drive, { t1: 2000, rtol: 1e-4 });
  const w = ran(on, 'on').warnings.find((x) => x.code === 'advance.accuracy');
  assert.match(w.detail, /^electrolyte's V: its estimated error .* mV at t=2000 is .*× its scale, over the promised 3×, .*× of it carried in from before this call/);
  assert.ok(w.ratio > 3 && w.ratio - w.carriedIn <= 3 && Math.abs(w.error / (on.state.terminals.electrolyte.voltageError) - 1) < 1e-9, JSON.stringify(w));
});
// A page that follows a lit wafer's voltage after its lamp goes off, in forty recorded frames, each a call under the promise.
// The errors they leave add up, 3.00× at the 34th, which was refused: 16 µV off, on a curve of half a volt.
test('a chain of calls whose errors add up past the promise goes on, and says by how much', () => {
  const T = 300, tau = 1e-4, end = 1.48e-3, dev = facade({ T, library: [semiconductor('Si')], regions: [{ name: 'base', material: 'Si', length: 1e-5, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ carriers: ['e-'], phi: 'uncharged', V: 0 }), right: ohmic({ carriers: ['h+'], phi: 'uncharged' }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: 3 * tau } } }], light: { lamp: { material: 'Si', rate: units.perCm3(2.37e20) } }, grid: { hmin: 1e-6, hmax: 1e-6 } });
  const lit = dev.solve({ I: { right: 0 } }), true_ = dev.advance({ from: lit, to: end, light: 0, rtol: 1e-6 }).terminals.right.V;
  let s = lit, said = 0;
  for (let k = 1; k <= 40; k++) {
    s = dev.advance({ from: s, to: (end * k) / 40, light: 0, rtol: 2e-4 });
    assert.ok(s.ok, `frame ${k}: ${s.detail}`);
    const w = s.warnings.find((x) => x.code === 'advance.accuracy');
    if (w) { said++; assert.ok(w.note && w.ratio > 3 && w.carriedIn > 2, JSON.stringify(w)); }
  }
  const off = s.terminals.right.V - true_, w = s.warnings.find((x) => x.code === 'advance.accuracy');
  assert.ok(said > 0 && w, 'it is said');
  assert.ok(Math.abs(w.error / off - 1) < 0.25, `said ${w.error} V, off by ${off} V`);
});
