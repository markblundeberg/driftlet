// 1.26's ports on the cells of test2/ports.test.js, the second route to the same electrode: its
// impedance at the port (Hz in, Ω·m² out) and its steady current, written as ndjson.
// Run from the repository: node test2/fixtures/ports-126.mjs > test2/fixtures/ports-126.ndjson
// (src/ is 1.26.0, whose ports were validated on their own: test/ports.test.js)
import { Device } from '../../src/index.js';
import { pore, CASES126 } from '../port-fixtures.js';

for (const c of CASES126) {
  const dev = new Device(pore(c.cell)), s = dev.solve();
  const z = dev.impedance(c.freqs, { terminal: 'electrode' });
  console.log(JSON.stringify({ ...c, I: s.ports[0].current, Z: c.freqs.map((_, k) => [z.Z.re[k], z.Z.im[k]]) }));
}
