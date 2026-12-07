// 1.26's ports on the cells of test2/ports.test.js, the second route to the same electrode: its
// impedance at the port (Hz in, Ω·m² out) and its steady current, written as ndjson.
// Run from the repository, with a 1.26.0 checkout (src/ is 1.x's there, whose ports were validated on
// their own: test/ports.test.js):
//   node test2/fixtures/ports-126.mjs <1.26.0 checkout> > test2/fixtures/ports-126.ndjson
import { pathToFileURL } from 'node:url';
import { join, resolve } from 'node:path';
import { pore, CASES126 } from '../port-fixtures.js';

if (!process.argv[2]) throw new Error('usage: node test2/fixtures/ports-126.mjs <a 1.26.0 checkout>');
const { Device } = await import(pathToFileURL(join(resolve(process.argv[2]), 'src/index.js')).href);

for (const c of CASES126) {
  const dev = new Device(pore(c.cell)), s = dev.solve();
  const z = dev.impedance(c.freqs, { terminal: 'electrode' });
  console.log(JSON.stringify({ ...c, I: s.ports[0].current, Z: c.freqs.map((_, k) => [z.Z.re[k], z.Z.im[k]]) }));
}
