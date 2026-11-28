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

// A closed e⁻ stretch over metal | semiconductor A | B, a gate over A, on the giant-step path
// (Y = Z in A, Y still in B: an unkept law). The giant steps' spectator renormalisation skipped a
// stretch whose first region is a conductor, meant for a floating metal (which holds its charge on
// its faces): it took this one for a metal when the metal was listed first, so its amount crept and
// the cold solve failed, blaming bulkReactions[0]; mirrored, it converged (semiconductor e⁻
// 2.000604307e-4 mol/m², the metal's sheet −6.043072e-8). The rule laws.js's islands have used
// since 1.19: a conductor's stretch is one whose every region is a conductor.
const mixed = (mirror) => {
  const e = { D: 1e-4, mu0: 0, cRef: 1e3 }, y = { D: 1e-9, mu0: 0, cRef: 1e3 };
  const M = { name: 'M', material: 'm', length: 1e-6 };
  const A = { name: 'A', material: 'a', length: 1e-6, fixedCharge: 100 * FARADAY, c0: { 'e-': 100, Y: 1, Z: 0.01 } };
  const B = { name: 'B', material: 'b', length: 1e-6, fixedCharge: 100 * FARADAY, c0: { 'e-': 100, Y: 2 } };
  const closed = { phi: 'neutral', species: { 'e-': 'blocked' } };
  const mf = { phi: { type: 'capacitive', C: 0.1 }, zeroCharge: 0, species: { 'e-': 'equilibrium' } };
  return {
    T: 300,
    species: [{ name: 'e-', z: -1 }, { name: 'Y', z: 0 }, { name: 'Z', z: 0 }],
    materials: { m: { conductor: { species: 'e-', conductivity: 1e7 } }, a: { epsr: 10, species: { 'e-': e, Y: y, Z: y } }, b: { epsr: 10, species: { 'e-': e, Y: { ...y, D: 0 } } } },
    regions: mirror ? [B, A, M] : [M, A, B],
    interfaces: mirror ? [{ dipole: 0 }, mf] : [mf, { dipole: 0 }],
    bulkReactions: [{ equation: 'Y = Z', kf: { a: 1 } }],
    contacts: { left: closed, right: closed },
    ports: [{ name: 'gate', region: 'A', from: 0, to: 0.3e-6, V: 0.5, area: 1, capacitance: { C: 1e-3, zeroCharge: 0 } }],
    grid: { minCells: 40 },
  };
};

test('giant steps: a closed metal | semiconductor e⁻ stretch solves cold either way round', () => {
  const parts = [false, true].map((mirror) => {
    const d = new Device(mixed(mirror)), s = d.solver, sol = d.solve();
    assert.equal(s._directSteady(), false);
    assert.ok(sol.converged, `${mirror ? 'B | A | M' : 'M | A | B'}: ${sol.warnings[0]}`);
    let semi = 0, sheet = 0;
    for (let k = 0; k < s.nNodes; k++) {
      const v = s.model.grid.vol[k] * s.c[k * s.n];
      if (s.nodeConductor[k] >= 0) sheet += v;
      else semi += v;
    }
    return { semi, sheet };
  });
  for (const { semi, sheet } of parts) {
    // (the closed stretch's e⁻ kept: 2e-4 mol/m² between A and B's c0, the metal starting
    // uncharged; both ways round it ends 7.8e-12 of itself high, as 1.26's mirror did)
    assert.ok(Math.abs(semi + sheet - 2e-4) < 1e-10 * 2e-4, `total ${semi + sheet}`);
    assert.ok(sheet < -6e-8 && sheet > -6.1e-8, `sheet ${sheet}`);
  }
  assert.ok(Math.abs(parts[0].semi - parts[1].semi) < 1e-9 * parts[0].semi);
  assert.ok(Math.abs(parts[0].sheet - parts[1].sheet) < 1e-6 * Math.abs(parts[0].sheet));
});
