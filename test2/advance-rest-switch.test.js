import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { aqueous, bath, half, IONS, metal, ohmic, WATER_EPSR } from '../src2/kit.js';

test('a nearly uncharged Fe redox face can ramp from its open-circuit rest', () => {
  const T = 298.15, RT = GAS_CONSTANT * T;
  const bulk = { 'K+': 500, 'Cl-': 525, 'Fe3+': 5, 'Fe2+': 5 };
  const iron = half('Fe3+ + e- = Fe2+');
  const dev = compile({
    T,
    library: [aqueous(Object.keys(bulk), { epsr: 0 }), metal('Pt')],
    regions: [
      { name: 'Pt', material: 'Pt', length: 4e-6 },
      { name: 'stagnant layer', material: 'water', length: 1e-4, c0: bulk },
    ],
    interfaces: {
      'Pt|stagnant layer': {
        capacitance: { C: 1e-5, zeroCharge: { E: 0, vs: { ...iron, at: { 'Fe3+': 5, 'Fe2+': 5 } } } },
        diffuse: { epsr: WATER_EPSR },
        reactions: [{ ...iron, k0: 10, alpha: 0.5 }],
      },
    },
    contacts: {
      left: ohmic({ carriers: ['e-'] }),
      right: bath(bulk, { reference: 'Cl-', offset: -(IONS['Cl-'].mu0 + RT * Math.log(bulk['Cl-'] / 1000)) / FARADAY }),
    },
    grid: { hmin: 1e-7, hmax: 1.25e-5 },
  });
  const rest = dev.solve({ I: { left: 0 } });
  assert.ok(rest.ok, rest.reason);
  const V0 = rest.terminals.left.V;
  const nernst = (IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY;
  assert.ok(Math.abs(V0 - nernst) < 1e-12, `open circuit at ${V0} V, Nernst gives ${nernst} V`);

  const to = 1e-4, rtol = 1e-4;
  // The first leg of the 0.1 V/s sweep. At these starting steps the sampled
  // voltage is still V0. Roundoff in a closed cluster's previous charge
  // increment, divided by h in its continuity row, used to stall BDF2 here.
  const V = { left: { t: [0, 5, 15, 20], values: [V0, V0 + 0.5, V0 - 0.5, V0], repeat: true } };
  const run = (from, tol, drive = V) => {
    const result = dev.advance({ from, to, V: drive, rtol: tol, record: { times: [to / 2] } });
    assert.ok(result.ok, result.reason);
    assert.deepEqual(result.warnings, []);
    assert.deepEqual(result.trace.impulses, []);
    return result;
  };
  const ramp = run(rest, rtol);
  const held = dev.solve({ from: rest, V: { left: V0 } });
  assert.ok(held.ok, held.reason);
  const heldRamp = run(held, rtol);
  const fine = run(rest, rtol / 10);
  const unchanged = run(rest, rtol, { left: V0 });
  assert.ok(Math.abs(unchanged.terminals.left.current) < 1e-10, 'the held rest passes no current');
  assert.ok(Math.abs(unchanged.trace.total.left) < to * 1e-10, 'the held rest passes no charge');
  assert.ok(ramp.terminals.left.current > 0.1, 'the ramp drives a measurable oxidation current');

  for (const reference of [heldRamp, fine]) {
    for (const name of ['left', 'right']) {
      const trace = ramp.trace.terminals[name], other = reference.trace.terminals[name];
      // The initial sample is a read of the supplied state. The promise judges the landings.
      for (let k = 1; k < ramp.trace.t.length; k++) {
        assert.ok(Math.abs(trace.current[k] - other.current[k]) <= 3 * trace.currentScale[k],
          `${name} current at ${ramp.trace.t[k]} s: ${trace.current[k]} vs ${other.current[k]}`);
      }
    }
    for (let k = 0; k < ramp.phi.length; k++) {
      if (Number.isNaN(ramp.phi[k]) && Number.isNaN(reference.phi[k])) continue; // the metal has no φ
      assert.ok(Math.abs(ramp.phi[k] - reference.phi[k]) <= 3 * (rtol + 1e-7) * RT / FARADAY, `potential at node ${k}`);
    }
    for (const name of Object.keys(bulk)) {
      for (let k = 0; k < ramp.c[name].length; k++) {
        const c = ramp.c[name][k], expected = reference.c[name][k];
        if (Number.isNaN(c) && Number.isNaN(expected)) continue;
        assert.ok(Math.abs(c - expected) <= 3 * rtol * expected, `${name} concentration at node ${k}`);
      }
    }
  }
});
