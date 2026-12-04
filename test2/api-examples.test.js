// The Stage 3 API draft's three worked examples (§5), through the facade alone (src2/index.js and
// src2/kit.js), each against an answer that shares no code with driftlet: Shockley's short diode
// and the depletion capacitance (Sze), Randles–Ševčík and 1.x's template for a reversible CV, and
// Hodgkin and Huxley's own ODE, integrated here by RK4. And one chained session through every verb.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { semiconductor, ohmic, bath, aqueous, metal, AgAgCl, triangle, pulse, units, IONS } from '../src2/kit.js';
import { FARADAY, GAS_CONSTANT, EPS0 } from '../src2/constants.js';
import { axonDef, hhOde } from './api-fixtures.js';

const close = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} against ${b} (${((a / b - 1) * 100).toFixed(4)}%, allowed ${rel * 100}%)`);

// --- 5.1 a silicon p-n diode
const T = 300, NA = units.perCm3(1e16), ND = units.perCm3(1e17), W = units.um(1);
const diodeDef = () => ({
  version: 2,
  T,
  library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: W, donors: ND }, { name: 'p', material: 'Si', length: W, acceptors: NA }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});

test('the diode: I–V against Shockley\'s short diode, Y(0) against dI/dV, C at −1 V against ε/w', () => {
  const diode = compile(diodeDef());
  const eq = diode.solve();
  assert.equal(eq.ok, true, eq.reason);
  assert.equal(eq.start, 'cold');
  const si = diode.definition.materials.Si, e = si.species['e-'], h = si.species['h+'];
  const VT = (GAS_CONSTANT * T) / FARADAY, ni2 = e.cRef * h.cRef * Math.exp(-h.mu0 / (GAS_CONSTANT * T));
  const Vbi = VT * Math.log((ND * NA) / ni2);
  close(eq.phi[0] - eq.phi.at(-1), Vbi, 1e-4, 'built-in voltage');
  // (each side's quasi-neutral width less its share of the depletion width, with its Debye tails' 2kT/q)
  const depletion = (V) => Math.sqrt(((2 * si.epsr * EPS0 * (Vbi - V - 2 * VT)) / FARADAY) * (1 / ND + 1 / NA));
  const shockley = (V) => { const w = depletion(V); return FARADAY * ni2 * (e.D / (NA * (W - (w * ND) / (ND + NA))) + h.D / (ND * (W - (w * NA) / (ND + NA)))) * Math.expm1(V / VT); };
  let s = eq;
  // (the draft's 0.11%, 0.05%, −0.08%; without the 2kT/q Shockley is 1.5–2.2% off, so 0.2% tells)
  for (const V of [0.2, 0.4, 0.5]) {
    s = diode.solve({ from: s, V: { right: V } });
    assert.equal(s.ok, true, s.reason);
    assert.equal(s.start, 'from');
    close(s.terminals.right.current, shockley(V), 2e-3, `the current into the p side at ${V} V`);
  }
  const z = diode.impedance({ from: s, f: [1e-3] });
  assert.equal(z.ok, true, z.reason);
  const up = diode.solve({ from: s, V: { right: 0.5 + 1e-4 } }), dn = diode.solve({ from: s, V: { right: 0.5 - 1e-4 } });
  close(z.Y.re[0], (up.terminals.right.current - dn.terminals.right.current) / 2e-4, 2e-5, 'Y(1 mHz) against dI/dV from two solves');
  const rev = diode.solve({ from: eq, V: { right: -1 } });
  const zr = diode.impedance({ from: rev, f: [1e3, 1e6] });
  assert.equal(zr.ok, true, zr.reason);
  // (the draft's 1 in 1e4; without the 2kT/q, 1.5% low)
  zr.f.forEach((f, k) => close(zr.Y.im[k] / (2 * Math.PI * f), (si.epsr * EPS0) / depletion(-1), 1e-3, `C at −1 V, ${f} Hz`));
});

// --- 5.2 a cyclic voltammogram of Fe²⁺ at platinum
test('the Fe²⁺ CV: its peak against Randles–Ševčík, E½ and the peak separation against 1.x\'s template (22.66 A/m², 28.7 mV, 58.0 mV)', () => {
  const c = 10, nu = 0.1, Tc = 298.15, VT = (GAS_CONSTANT * Tc) / FARADAY;
  const cell = compile({
    version: 2,
    T: Tc,
    library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 250e-6 }],
    interfaces: {
      'Pt|water': {
        capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { equation: 'Fe3+ + e- = Fe2+', at: { 'Fe3+': 1000, 'Fe2+': 1000 } } } },
        diffuse: { epsr: 78.3 },
        reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }],
      },
    },
    contacts: {
      left: ohmic({ carriers: ['e-'] }),
      right: bath({ 'K+': 1000, 'Cl-': 1000 + 2 * c + 3e-3, 'Fe3+': 1e-3, 'Fe2+': c }, { reference: AgAgCl, V: 0 }),
    },
    grid: { hmin: 10e-9, hmax: 2e-6 },
  });
  const E0 = 0.769 - (0.2222 - VT * Math.log(1.02)); // E° against the wire
  const from = E0 - 0.3, to = E0 + 0.3, period = (2 * (to - from)) / nu;
  const start = cell.solve({ V: { left: from } });
  assert.equal(start.ok, true, start.reason);
  const cv = cell.advance({ from: start, by: period, V: { left: triangle({ from, to, period }) }, record: { every: 1e-3 / nu } });
  assert.equal(cv.ok, true, cv.reason);
  assert.equal(cv.trace.t.length, 1201); // (the start, then 1,200 landings)
  const E = cv.trace.terminals.left.V.map((v, k) => v - cv.trace.terminals.right.V[k]);
  const I = cv.trace.terminals.left.current;
  const ka = I.indexOf(Math.max(...I)), kc = I.indexOf(Math.min(...I));
  const D = IONS['Fe2+'].D, Ehalf = E0 + VT * Math.log(Math.sqrt(D / IONS['Fe3+'].D));
  // Randles–Ševčík 22.780; the draft's run 22.660 (0.53% under), 1.x's template 22.66
  close(I[ka], 0.4463 * FARADAY * c * Math.sqrt((nu * D) / VT), 1e-2, 'the anodic peak against Randles–Ševčík');
  assert.ok(Math.abs(I[ka] - 22.66) < 0.01, `the peak, 1.x's template 22.66 A/m²: ${I[ka]}`);
  // Nicholson and Shain's 28.5 mV (1.109 RT/F) and 57.7 mV, the layer's iR 0.38 mV more; 1.x's 28.7 and 58.0
  assert.ok(Math.abs((E[ka] - Ehalf) * 1e3 - 28.76) < 0.1, `E_pa − E½ ${(E[ka] - Ehalf) * 1e3} mV, the template's 28.7`);
  assert.ok(Math.abs((E[ka] - E[kc]) * 1e3 - 58.0) < 0.1, `the peaks ${(E[ka] - E[kc]) * 1e3} mV apart, the template's 58.0`);
});

// --- 5.3 a squid axon's action potential
test('the axon: rest and a spike against Hodgkin and Huxley\'s ODE, the gates fitted bath-to-bath; 2 µA/cm² stays below threshold; mirrored, the same axon', () => {
  const Vm = (r, R, L) => r.terminals[R].V - r.terminals[L].V;
  const odeRest = hhOde({ I: () => 0, V0: -65, tEnd: 0.2, every: 0.2 }).v[0];
  const traces = [];
  for (const mirrored of [false, true]) {
    // (mirrored: the inside on the left, the face 'in|out', the same gates and the same gating)
    const axon = compile(axonDef({ mirrored }));
    const [R, L, face] = mirrored ? ['left', 'right', 'in|out'] : ['right', 'left', 'out|in'];
    close(axon.gating[face].k, 0.9870903118757784, 1e-12, 'the membrane\'s share of the bath-to-bath voltage');
    const rest = axon.solve();
    assert.equal(rest.ok, true, rest.reason);
    assert.ok(Math.abs(Vm(rest, R, L) * 1e3 - odeRest) < 0.01, `rest ${Vm(rest, R, L) * 1e3} mV, HH's ODE ${odeRest}`);
    for (const [uA, gap, fires] of mirrored ? [[20, 0.1, true]] : [[2, 0.02, false], [20, 0.1, true]]) {
      // (rtol 1e-4: at the default 1e-3 the upstroke lands 0.18 mV off, half a microsecond on a 400 mV/ms rise)
      // (a waveform is on the state's clock: from a later state, shift(pulse(…), r) starts it at r.time)
      const ap = axon.advance({ from: rest, by: 15e-3, rtol: 1e-4, I: { [R]: pulse({ start: 1e-3, width: 1e-3, amplitude: units.uAperCm2(uA) }) }, record: { every: 0.05e-3 } });
      assert.equal(ap.ok, true, ap.reason);
      // (row 0 the call's start, rest's own V_m; the ODE's samples begin a spacing later)
      const v0 = ap.trace.terminals[R].V.map((x, k) => (x - ap.trace.terminals[L].V[k]) * 1e3), v = v0.slice(1);
      assert.ok(Math.abs(v0[0] - Vm(rest, R, L) * 1e3) < 1e-9, `row 0 ${v0[0]} mV against rest's ${Vm(rest, R, L) * 1e3}`);
      const ode = hhOde({ I: (t) => (t >= 1e-3 && t < 2e-3 ? uA : 0), V0: odeRest, tEnd: 15e-3, every: 0.05e-3 });
      assert.equal(v.length, ode.v.length);
      const worst = Math.max(...v.map((x, q) => Math.abs(x - ode.v[q])));
      // (the draft: 0.00 and 0.07 mV, the ODE's own floor ~0.03 mV; the rates read in the membrane's voltage: 0.38 and 4.5)
      assert.ok(worst < gap, `${uA} µA/cm²${mirrored ? ', mirrored' : ''}: the largest gap from HH's ODE over 15 ms is ${worst} mV`);
      assert.equal(Math.max(...v) > 0, fires, `${uA} µA/cm²: peak ${Math.max(...v)} mV`);
      if (uA === 20) traces.push(v);
    }
  }
  assert.ok(Math.max(...traces[0].map((x, k) => Math.abs(x - traces[1][k]))) < 1e-6, 'the mirrored axon\'s spike is the axon\'s');
});

// --- one session through every verb: solve, advance with record, regrid, carry, advance, impedance, branch
test('a chained session: solve, advance with record, regrid, carry, advance, solve, impedance, branch, each against the same device answered another way', () => {
  const diode = compile(diodeDef());
  const on = diode.solve({ V: { right: 0.4 } });
  assert.equal(on.ok, true, on.reason);
  // a step to 0.45 V at 1 µs, recorded; the right terminal not named keeps on's drive before it
  const run = diode.advance({ from: on, by: 5e-6, V: { right: { t: [1e-6, 1e-6], values: [0.4, 0.45] } }, record: { every: 0.5e-6 } });
  assert.equal(run.ok, true, run.reason);
  assert.equal(run.trace.t.length, 11);
  close(run.trace.terminals.right.current[0], on.terminals.right.current, 1e-9, 'row 0, the call\'s start, is on\'s state: its current');
  close(run.trace.terminals.right.current[1], on.terminals.right.current, 1e-3, 'before the step, the trace holds on\'s current');
  assert.equal(run.trace.terminals.right.V.at(-1), 0.45);
  // a finer grid: the state carried onto it keeps its clock and its drive
  const fine = diode.regrid({ hmin: units.nm(0.5), hmax: units.nm(10) });
  assert.ok(fine.x.length > diode.x.length);
  assert.throws(() => fine.solve({ from: run }), /carry it first, dev\.carry\(state\)/);
  const carried = fine.carry(run);
  assert.equal(carried.ok, true, carried.reason);
  assert.equal(carried.restarted, true, 'a mid-transient carry ends the transient');
  assert.equal(carried.state.time, run.state.time);
  close(carried.terminals.right.V, 0.45, 1e-12, 'the carried state\'s drive');
  // on to steady: advancing 100 lifetimes reaches the state a solve at 0.45 V finds
  const later = fine.advance({ from: carried, by: 1e-4 });
  assert.equal(later.ok, true, later.reason);
  const steady = fine.solve({ from: later });
  assert.equal(steady.ok, true, steady.reason);
  close(later.terminals.right.current, steady.terminals.right.current, 2e-3, 'advance\'s end against the steady state');
  const cold = fine.solve({ V: { right: 0.45 } });
  close(steady.terminals.right.current, cold.terminals.right.current, 1e-9, 'from the carried transient against cold');
  // impedance about it: Y(0) is the branch's dI/dV there
  const z = fine.impedance({ from: steady, f: [1e-3] });
  assert.equal(z.ok, true, z.reason);
  const br = fine.branch({ from: steady, terminal: 'right', to: 0.5 });
  assert.equal(br.ok, true, br.reason);
  close(br.points[0].dIdV.right, z.Y.re[0], 1e-5, 'the branch\'s dI/dV at its start against Y(1 mHz)');
  const at5 = fine.solve({ from: steady, V: { right: 0.5 } });
  close(br.points.at(-1).terminals.right.current, at5.terminals.right.current, 1e-8, 'the branch\'s end against a solve at 0.5 V');
});
