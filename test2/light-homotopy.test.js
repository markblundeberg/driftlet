// The light homotopy (steady.js lightHomotopy, 1.x's generation continuation): where the cold policy
// stalls under a light, every light's rate scaled from 1e-30 up to its own, each stage warm from the
// last. stress2's semi 15, a lit GaAs pn junction (bench2/families.js, its draws written out here): its
// cold solve stalled at the junction under the whole light (dark it converged in 10 iterations, under a
// tenth of the light in 31), and its open circuit converged under Node 22's draws by way of the charge
// homotopy and stalled under Node 24's, which differ from 22's by an ulp in L0's length and doping
// (V8's Math.pow): the verdict turned on rounding. Truth by a route that shares nothing with the
// homotopy: devices compiled with the light at k/8 of its flux, each Newton warm from the last and
// refined (bounded), the last the device itself.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { internalsOf } from '../src2/api.js';
import { newton, bounded } from '../src2/steady.js';

// (semi 15 as Node 24 draws it; Node 22's L0 is 1.7349120310576516e-7 m with acceptors 5.5126070712586674)
const junction = ({ flux = 0.001255898371039509, L0 = 1.734912031057652e-7, NA = 5.512607071258667 } = {}) => ({
  T: 300,
  library: [{
    species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: { GaAs: { epsr: 13.1, T: 300, data: { semiconductor: 'GaAs' }, species: {
      'e-': { D: 0.021974199818470205, mu0: 0, cRef: 0.7804533615717079, band: 'conduction' },
      'h+': { D: 0.0010340799914574212, mu0: 137395.11294359344, cRef: 11.623773470216928, band: 'valence' } } } },
  }],
  regions: [{ name: 'L0', material: 'GaAs', length: L0, acceptors: NA }, { name: 'L1', material: 'GaAs', length: 1.9831113212789362e-7, donors: 0.2595572660266719 }],
  contacts: {
    left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, capacitance: { C: 10, zeroCharge: 0.6726591242663558 } },
    right: { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } },
  },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { GaAs: { tauN: 3.154379244894678e-7, tauP: 3.154379244894678e-7 } } }],
  light: { sun: { material: 'GaAs', flux, alpha: 149023.34610149765, to: 3.718023352336588e-7 } },
  grid: { hmin: 3.016504560167879e-10, hmax: 7.747367170740844e-9, ratio: 1.1335587442014368 },
});
const distance = (m, a, b) => {
  let d = 0;
  for (let k = 0; k < m.layout.n; k++) if (m.layout.kind[k] === 'phi' || m.layout.kind[k] === 'level') d = Math.max(d, Math.abs((a.u[k] - b.u[k]) + (a.uLo[k] - b.uLo[k])));
  return d;
};

test('a lit junction the cold policy stalls on is reached by the light ramped up from 1e-30, the state a warm ladder of dimmer devices reaches', () => {
  const r = compile(junction()).solve({ V: { right: 0 } });
  assert.ok(r.ok, r.reason);
  assert.ok(r.diagnostics.light?.stages >= 1 && r.diagnostics.light.scale === 1, `by the light homotopy: ${JSON.stringify(r.diagnostics.light)}`);
  // the ladder: the light at 1/8 of its flux cold (the policy converges there unaided), then 2/8 … 8/8
  const at = (k) => internalsOf(compile(junction({ flux: (k / 8) * 0.001255898371039509 }))).model;
  const first = compile(junction({ flux: 0.001255898371039509 / 8 })).solve({ V: { right: 0 } });
  assert.ok(first.ok && first.diagnostics.light === undefined, `an eighth of the light, cold, unaided: ${first.reason ?? JSON.stringify(first.diagnostics.light)}`);
  let m, s = first.state;
  for (let k = 2; k <= 8; k++) {
    m = at(k);
    const n = newton(m, { ...s, modelKey: m.key }, { V: { right: 0 } });
    assert.ok(n.ok, `the ladder at ${k}/8: ${n.reason}`);
    s = bounded(m, n, { V: { right: 0 } }).state;
  }
  // (each within its errorBound, 2·stepTol = 2e-8 RT, of the root)
  assert.ok(distance(m, r.state, s) <= 4e-8, `${distance(m, r.state, s)} RT from the ladder's`);
  assert.equal(r.state.errorBound, 2e-8, 'its distance from the root is bounded');
});

test('its open circuit converges under either platform\'s draws, an ulp apart, to the same voltage', () => {
  const V = [{}, { L0: 1.7349120310576516e-7, NA: 5.5126070712586674 }].map((d) => {
    const o = compile(junction(d)).solve({ I: { right: 0 } });
    assert.ok(o.ok, o.reason);
    return o.terminals.right.V;
  });
  // (V_oc of a lit GaAs junction, 0.78 V; the two devices differ by 1e-16 of a length and a doping)
  assert.ok(V[0] < -0.7 && V[0] > -0.9, `V_oc ${V[0]}`);
  assert.ok(Math.abs(V[0] - V[1]) <= 1e-9, `${V[0]} and ${V[1]}`);
});
