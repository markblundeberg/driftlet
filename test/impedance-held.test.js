// Impedance beside a terminal held at a current: at AC it is an open circuit, δI = 0 by its own row (a
// reference electrode is one, a port at I = 0), its V moving. The second route is the same state with
// those terminals held at the voltages they rest at: its admittance matrix over every terminal, the held
// ones eliminated, δI_P = 0 (the Schur complement), is the same Z for a linear response, exactly. Before
// (the oracle's F5, 2.0/oracle-fixes-a), every such Z was refused as an underflow ("reads exactly 0 …
// its terms underflow"), and the public result said only "impedance: refused".
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src/index.js';
import { ohmic, semiconductor } from '../src/kit.js';
import { internalsOf } from '../src/api.js';
import { impedance } from '../src/impedance.js';

// Ag | 16.5 µm AgNO₃ (ε = 0) | Ag with two porous ports, each a capacitance and an NO₃⁻ conductance
// (combos/basic[2] drivenZ, the oracle's corpus 004476). 1.26 read Z at right 1.108e-4 − 2.96e-7i Ω·m² at
// 0.0606 Hz with the ports held at ±26.7 A/m²; 2.0 reads 1.10842e-4 − 2.932e-7i at 0.06 Hz.
const L = 1.6502650184747664e-05;
const port = (from, to, drive) => ({ region: 'w', window: [from * L, to * L], area: 7059.186926402767, capacitance: { C: 0.2, zeroCharge: 0 }, ...drive, species: { 'NO3-': { type: 'conductance', G: 1e8, offset: 0 } } });
const ag = (V) => ({ V, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' });
const cell = (d1, d2) => ({
  T: 298.15, species: [{ name: 'Ag+', z: 1 }, { name: 'NO3-', z: -1 }],
  materials: { water: { epsr: 0, species: { 'Ag+': { D: 1.65e-9, mu0: 77100, cRef: 1000 }, 'NO3-': { D: 1.9e-9, mu0: -111300, cRef: 1000 } } } },
  regions: [{ name: 'w', material: 'water', length: L, c0: { 'NO3-': 24.688209941881183 } }],
  contacts: { left: ag(0), right: ag(0.018089360906742513) },
  grid: { hmin: 8.251325092373831e-09, hmax: 3.3005300369495327e-07 },
  ports: { p1: port(0.1, 0.4, d1), p2: port(0.6, 0.9, d2) },
});
const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1]];
const div = (a, b) => { const d = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; };

test('Z beside two ports held at a current: the voltage-held twin\'s Y with the ports open, to round-off', () => {
  const f = [0.06, 6, 600];
  for (const I of [26.687916125308348, 0]) {
    const dev = compile(cell({ I: -I }, { I })), s = dev.solve({});
    assert.ok(s.ok, s.reason);
    const z = dev.impedance({ from: s, terminal: 'right', f });
    assert.ok(z.ok, `I = ${I}: ${z.reason}`);
    for (const p of ['p1', 'p2']) assert.ok(z.currents[p].re.every((v) => v === 0) && z.currents[p].im.every((v) => v === 0), `${p} holds its current: δI = 0`);
    // the twin: the ports held at the voltages they rest at, the same state; Y over right, p1, p2
    const twin = compile(cell({ V: s.terminals.p1.V }, { V: s.terminals.p2.V })), st = twin.solve({});
    assert.ok(Math.abs(st.terminals.p1.current + I) <= 1e-9 * (I + 1), `the twin's p1 passes ${st.terminals.p1.current}`);
    const raw = impedance(internalsOf(twin).model, st.state, { terminals: ['right', 'p1', 'p2'], omegas: f.map((x) => 2 * Math.PI * x) });
    assert.ok(raw.ok, raw.reason);
    for (let q = 0; q < f.length; q++) {
      const y = (a, b) => [raw.Y.re[(q * 3 + a) * 3 + b], raw.Y.im[(q * 3 + a) * 3 + b]];
      // δV_P = −Y_PP⁻¹·Y_Pr·δV_r (Cramer), δI_r = (Y_rr − Y_rP·Y_PP⁻¹·Y_Pr)·δV_r
      const det = sub(mul(y(1, 1), y(2, 2)), mul(y(1, 2), y(2, 1)));
      const x1 = div(sub(mul(y(1, 0), y(2, 2)), mul(y(1, 2), y(2, 0))), det), x2 = div(sub(mul(y(1, 1), y(2, 0)), mul(y(2, 1), y(1, 0))), det);
      const want = div([1, 0], sub(sub(y(0, 0), mul(y(0, 1), x1)), mul(y(0, 2), x2)));
      const gap = Math.hypot(z.Z.re[q] - want[0], z.Z.im[q] - want[1]) / Math.hypot(...want);
      assert.ok(gap <= 1e-12, `I = ${I}, ${f[q]} Hz: Z ${z.Z.re[q]} ${z.Z.im[q]}i against the open twin's ${want[0]} ${want[1]}i (${gap.toExponential(2)} apart)`);
    }
  }
});

// A frequency refused among others: the public result carries its reason (an ω whose product with the
// smallest storage coefficient is subnormal), and how many were refused.
test('an impedance with a refused frequency says why on the public result', () => {
  const dev = compile(cell({ I: 0 }, { I: 0 })), s = dev.solve({});
  const z = dev.impedance({ from: s, terminal: 'right', f: [1, 1e-310] });
  assert.equal(z.ok, false);
  assert.match(z.detail, /^impedance: 1 of 2 frequencies refused: .*ω = /, z.detail);
  assert.doesNotMatch(z.reason, /^impedance: refused$/);
});

// At open circuit a diode's p side and its terminal float together, joined to the rest by the junction's leak alone: below a
// hertz or so the pencil at the held current lost every digit and the spectrum was refused, though the same device held at
// the voltage it has there reads. Judged by neither route: the slope of V against I from solves, and the junction's C.
test('a diode at open circuit has its spectrum at any frequency: R/(1 + iωRC), R the slope of solves and C the reading at 100 Hz; its points in their places', () => {
  for (const dopings of [[1e17, 1e16], [1e18, 1e17]]) {
    const dev = compile({
      T: 300, library: [semiconductor('Si')],
      regions: [{ name: 'n', material: 'Si', length: 1.5e-6, donors: units.perCm3(dopings[0]) }, { name: 'p', material: 'Si', length: 1.5e-6, acceptors: units.perCm3(dopings[1]) }],
      contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
      bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-6, tauP: 1e-6 } } }], grid: { hmin: 1e-9, hmax: 20e-9 },
    });
    const open = dev.solve({ I: { right: 0 } }), dV = 1e-4, I = [-dV, dV].map((V) => dev.solve({ from: open, V: { right: V } }).terminals.right.current), R = (2 * dV) / (I[1] - I[0]);
    const f = [100, 1e-6, 1e-4, 3, 0.01, 1e6], z = dev.impedance({ from: open, f, profiles: true });
    assert.ok(z.ok, z.detail);
    const C = -1 / (2 * Math.PI * f[0] * z.Z.im[0]);
    f.slice(0, 5).forEach((hz, k) => {
      const t = 2 * Math.PI * hz * R * C, re = R / (1 + t * t), im = -re * t, size = Math.hypot(re, im);
      assert.ok(Math.hypot(z.Z.re[k] - re, z.Z.im[k] - im) < 2e-3 * size, `${hz} Hz: ${z.Z.re[k]} ${z.Z.im[k]}i against ${re} ${im}i`);
    });
    const held = dev.impedance({ from: dev.solve({ from: open, V: { right: open.terminals.right.V } }), f, profiles: true });
    f.forEach((hz, k) => {
      const p = z.points[k], q = held.points[k], size = Math.hypot(held.Z.re[k], held.Z.im[k]);
      assert.equal(p.omega, 2 * Math.PI * hz);
      assert.ok(Math.hypot(z.Z.re[k] - held.Z.re[k], z.Z.im[k] - held.Z.im[k]) < 1e-6 * size, `${hz} Hz against the voltage held`);
      const worst = p.profile.phi.re.reduce((w, v, g) => Math.max(w, Math.abs(v - q.profile.phi.re[g]), Math.abs(p.profile.phi.im[g] - q.profile.phi.im[g])), 0);
      assert.ok(worst < 1e-6, `${hz} Hz: φ per volt off by ${worst}`);
    });
  }
});
