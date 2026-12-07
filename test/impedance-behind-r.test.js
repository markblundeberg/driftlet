// Impedance beside a terminal behind a resistance, at low ω: a Pt | SiO₂ | Ge MOS capacitor read at its
// gate, the Ge's contact behind R = 10 Ω·m² (1.x impedance.test's "a resistance behind another terminal
// adds R in series", the oracle's corpus 001864 and F9, 2.0/oracle-fixes-b). The region the contact holds
// moves with its V, joined to the rest by R and the displacement alone, and the pencil loses 22 digits
// eliminating toward it: refused at 0.01 to 100 Hz (not fixed here). The refusal now names the route that
// works, and this test runs it: the contact held at its voltage, Z of the device alone, plus R in series
// (1.26 read 10 − 3388i at 0.01 Hz). Second routes: Z = R − i/(ωC), C the same at every ω, and the direct
// pencil where it does solve (1e4 Hz).
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

const def = (R) => ({
  T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: {
    Ge: { T: 300, epsr: 16, species: { 'e-': { D: 0.010082279916709857, mu0: 0, cRef: 17.269606298608004 }, 'h+': { D: 0.004911879959422751, mu0: 63680.31920138461, cRef: 9.96323440304308 } } },
    Pt: { conductor: { species: 'e-', conductivity: 9523809.523809524 } }, SiO2: { epsr: 3.9, species: {} },
  },
  regions: [{ name: 'pt', material: 'Pt', length: 2e-8 }, { name: 'ox', material: 'SiO2', length: 6.986606306604468e-9 }, { name: 'sc', material: 'Ge', length: 1e-6, fixedCharge: -134409.34366598088 }],
  interfaces: { 'pt|ox': { capacitance: { C: 10, zeroCharge: 1.5315184918232259 } }, 'ox|sc': { dipole: 0 } },
  contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } }, right: { V: 0, R, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' } },
  grid: { hmin: 2.5e-10, hmax: 2e-8, ratio: 1.2 },
});

test('Z at a gate with the far contact behind R: the refusal at low ω names the series route, which gives R − i/(ωC)', () => {
  const R = 10, dev = compile(def(R)), r = dev.solve();
  assert.ok(r.ok, r.reason);
  const f = [0.01, 1, 100, 1e4];
  const direct = dev.impedance({ from: r, terminal: 'left', f });
  assert.equal(direct.ok, false);
  assert.match(direct.reason, /Beside 'right', behind a resistance: .* the resistance adds in series, Z \+ R for two terminals \(dev\.impedance\(\{ from: dev\.solve\(\{ from: r, V: \{ right: r\.terminals\.right\.V \}, R: \{ right: 0 \} \}\), … \}\)\)/);
  // the route it names
  const held = dev.solve({ from: r, V: { right: r.terminals.right.V }, R: { right: 0 } });
  assert.ok(held.ok, held.reason);
  const z = dev.impedance({ from: held, terminal: 'left', f });
  assert.ok(z.ok, z.reason);
  const C = f.map((x, k) => -1 / (2 * Math.PI * x * z.Z.im[k]));
  for (let k = 0; k < f.length; k++) {
    assert.ok(Math.abs(z.Z.re[k]) <= 1e-6 * R, `${f[k]} Hz: the device alone has no series resistance, Re Z = ${z.Z.re[k]}`);
    assert.ok(Math.abs(C[k] - C[0]) <= 1e-6 * C[0], `${f[k]} Hz: C ${C[k]} against ${C[0]} F/m²`);
  }
  assert.ok(Math.abs(R + z.Z.re[0] - 10) <= 1e-6 && Math.abs(z.Z.im[0] / -3388 - 1) <= 1e-3, `0.01 Hz: ${R + z.Z.re[0]} ${z.Z.im[0]}i against 1.26's 10 − 3388i`);
  // the direct pencil where it solves agrees with the route
  const k = 3, d = dev.impedance({ from: r, terminal: 'left', f: [f[k]] });
  assert.ok(d.ok, d.reason);
  assert.ok(Math.hypot(d.Z.re[0] - (z.Z.re[k] + R), d.Z.im[0] - z.Z.im[k]) <= 1e-6 * Math.hypot(R, z.Z.im[k]), `1e4 Hz: direct ${d.Z.re[0]} ${d.Z.im[0]}i, route ${z.Z.re[k] + R} ${z.Z.im[k]}i`);
});
