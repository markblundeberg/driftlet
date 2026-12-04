// Cold starts where a user starts (2.0/cold-starts): a demo page starts from a null state, and the
// templates found three ordinary devices whose cold start failed. Each test checks the cold start
// against a second route to the same state: the same device started from a state carried in, the
// same physics written without the part that broke it, or the same solve from an ideal state. The
// start changes Newton's first guess, never the equations it solves, so the root must be the one the
// second route reaches.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, EPS0, AVOGADRO } from '../src2/index.js';
import { aqueous, bath, hodgkinHuxley, ghkCurrent } from '../src2/kit.js';
import { bisect } from '../src2/start.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const most = (a, b) => a.reduce((m, v, k) => Math.max(m, Math.abs(v - b[k])), 0);

// An iron port in a 1 mm film of 0.5 M NaCl, a trace of Fe²⁺ (the corrosion-under-a-drop template's
// electrode). The cold start (start.js tier 3) set Fe²⁺'s level at zero affinity with the iron, ~2 M at
// zeroCharge −0.4 V and 6.5e16 mol/m³ at 0, while the projection keeps its seed: from 1e-6 mol/m³ Newton
// walked the exponential down 1 RT an iteration and exceeded its 24 (at 1e-4 it needed 16), and at
// zeroCharge 0 the first factor was singular. Now a charged store kept at its seed starts there.
const ironLib = () => {
  const lib = aqueous(['Na+', 'Cl-', 'Fe2+'], { epsr: 0 });
  lib.species.push({ name: 'e-', z: -1 });
  return lib;
};
const reactions = [{ equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 5e-6, alpha: 0.5 }];
const iron = (rx, c, zeroCharge) => ({
  T: 298.15, library: [ironLib()],
  regions: [{ name: 'film', material: 'water', length: 1e-3, c0: { 'Na+': 500, 'Cl-': 500 + 2 * c, 'Fe2+': c } }],
  ports: { iron: { region: 'film', terminal: 'e-', V: 0, area: 1e3, capacitance: { C: 0.2, zeroCharge }, reactions: rx } },
  grid: { hmin: 2e-5, hmax: 2e-5 },
});

test('a trace species beside a port\'s reaction starts cold: the run is the one from the same state carried in from the reactionless device', () => {
  for (const [c, zeroCharge] of [[1e-6, -0.4], [1e-6, 0]]) {
    const cold = ran(compile(iron(reactions, c, zeroCharge)).advance({ by: 0.1 }), `cold, Fe2+ ${c}, zeroCharge ${zeroCharge}`);
    // (the second route, the template's workaround: the reactionless device's cold solve, which holds
    // every seed, carried into the device with the reaction)
    const idle = compile(iron([], c, zeroCharge)), dev = idle.edit({ 'ports/iron/reactions': reactions });
    const warm = ran(dev.advance({ from: dev.carry(idle.solve()), by: 0.1 }), 'carried');
    for (const s of ['Fe2+', 'Na+', 'Cl-']) {
      const e = most(cold.c[s], warm.c[s]) / Math.max(...warm.c[s]);
      assert.ok(e < 1e-9, `${s} at zeroCharge ${zeroCharge}: the cold run is ${e.toExponential(2)} of its peak from the carried one`);
    }
    assert.ok(Math.max(...cold.c['Fe2+']) > 10 * c, 'and the iron dissolved: Fe2+ above its seed');
  }
});
