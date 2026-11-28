// Two passes of 1.26 that read a fact the laws already own by a rule of their own, each found by a
// research pass over the record of such faults (Claude Opus 5.5) and built and run by its cold
// review (Claude Fable 5.2), 28 Nov 2026. Each test's comment gives the old numbers.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Device, FARADAY, GAS_CONSTANT } from '../src/index.js';

// An immobile Y under a frozen Y = Z, 1.6 RT off at one interior node of B, on the giant-step path
// (Y mobile in A and still in B: an unkept law; W likewise, so the path stays giant with a port on
// Y). The node is a fringe node of an equilibrium port's window (in its window's boxes, outside the
// nodes whose level of Y it holds), so the port doesn't move Y there. The stuck check counted every
// window node as one a port acts on, where laws.js's portNodes counts only those it does: the
// solve converged with Y at 5, where the steady state has 1, and stuckReactions() was empty. The
// same node 30 nm outside the window warned ("out of equilibrium by up to 41.6 mV").
const fringe = (from, port = true) => {
  const T = 300, um = 1e-6, mob = { D: 1e-9, mu0: 0, cRef: 1e3 }, e = { D: 1e-4, mu0: 0, cRef: 1e3 };
  return {
    T,
    species: [{ name: 'e-', z: -1 }, { name: 'Y', z: 0 }, { name: 'Z', z: 0 }, { name: 'W', z: 0 }, { name: 'U', z: 0 }],
    materials: {
      m1: { epsr: 10, species: { 'e-': e, Y: mob, Z: mob, W: mob, U: mob } },
      m2: { epsr: 10, species: { 'e-': e, Y: { ...mob, D: 0 }, Z: mob, W: { ...mob, D: 0 } } },
    },
    regions: [
      { name: 'A', material: 'm1', length: um, fixedCharge: FARADAY, c0: { Y: 1, Z: 1, W: 1, U: 1 } },
      { name: 'B', material: 'm2', length: um, fixedCharge: FARADAY, c0: { Z: 1, W: 1, Y: { x: [1.2 * um, 1.3 * um, 1.4 * um], values: [1, 5, 1] } } },
    ],
    interfaces: [{ dipole: 0 }],
    bulkReactions: [{ equation: 'Y = Z', kf: { m1: 1e-30, m2: 1e-30 } }, { equation: 'W = U', kf: { m1: 1 } }],
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' }, right: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' } },
    ...(port ? { ports: [{ name: 'p', region: 'B', from: (from - 1) * um, to: 0.77 * um, species: { Y: { type: 'equilibrium', mu: GAS_CONSTANT * T * Math.log(1e-3) } } }] } : {}),
    grid: { hmin: 0.1 * um, hmax: 0.1 * um },
  };
};

test('stuckReactions: a frozen reaction at a fringe node of a port is warned of, as outside the window', () => {
  const runs = [1.33, 1.36].map((from) => {
    const d = new Device(fringe(from)), s = d.solver, p = s.model.ports[0], g = s.model.grid;
    const k = Array.from(g.x).findIndex((x, j) => Math.abs(x - 1.3e-6) < 1e-12 && g.nodeRegion[j] === 1);
    const sol = d.solve();
    assert.equal(s._directSteady(), false);
    assert.ok(sol.converged);
    assert.ok(Math.abs(sol.c.Y[k] - 5) < 1e-9, `Y ${sol.c.Y[k]}`); // (left where it began: the case the check is for)
    return { inWindow: p.nodes.includes(k), held: p.held[1].includes(k), stuck: s.stuckReactions(), warnings: sol.warnings };
  });
  // The first a fringe node of the window, the second outside it; neither held by the port.
  assert.deepEqual(runs.map((r) => [r.inWindow, r.held]), [[true, false], [false, false]]);
  for (const { stuck, warnings } of runs) {
    // (one node: the nodes the port holds Y at, off Z's equilibrium too, are still exempt)
    assert.equal(stuck.length, 1);
    assert.equal(stuck[0].where, 'bulkReactions[0]');
    assert.equal(stuck[0].immobile, 1);
    assert.ok(Math.abs(stuck[0].affinity - Math.log(5)) < 1e-9, `affinity ${stuck[0].affinity} for ln 5`);
    assert.ok(warnings.some((w) => w.startsWith('bulkReactions[0]: out of equilibrium')));
  }
});
