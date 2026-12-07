// 1.26's ports on the devices of test2/port-rest-fixtures.js, the second route to each: its port's
// steady current and, where given, its impedance (Hz in, Ω·m² out), written as ndjson.
// Run from the repository, with a 1.26.0 checkout (src/ is 1.x's there, whose ports were validated on
// their own: test/ports.test.js, coverage.test.js, cable.test.js):
//   node test2/fixtures/ports-rest-126.mjs <1.26.0 checkout> > test2/fixtures/ports-rest-126.ndjson
import { pathToFileURL } from 'node:url';
import { join, resolve } from 'node:path';
import { well, bar, her, cable, wire, E_REST } from '../port-rest-fixtures.js';

if (!process.argv[2]) throw new Error('usage: node test2/fixtures/ports-rest-126.mjs <a 1.26.0 checkout>');
const { Device } = await import(pathToFileURL(join(resolve(process.argv[2]), 'src/index.js')).href);

const CASES = [
  { kind: 'links', label: 'the well at 20 mV', device: 'well', args: { h: 2e-6 }, port: 'well' },
  { kind: 'links', label: 'the bar, G 1e6, at 10 mV', device: 'bar', args: { G: 1e6, h: 2e-6, drive: { V: 0.01 } }, port: 'p', freqs: [0.1, 100] },
  { kind: 'surface', label: 'HER through H_ads at −0.2 V', device: 'her', args: { V: -0.2, mu0: -5e4 }, port: 'electrode' },
  { kind: 'surface', label: 'HER through H_ads at −0.5 V, its bare fraction ~1e-10', device: 'her', args: { V: -0.5, mu0: -5e4 }, port: 'electrode' },
  // (the cable's window from the first node's box on: 1.26 leaves the box of an end whose contact
  // sets φ to the contact, a capacitance or gates there half a cell short, its P5 quirk, 2.7% of Z at
  // 50 Hz on 1 mm cells; 2.0 holds a·(to − from) on any grid)
  { kind: 'cable', label: 'the squid axon\'s cable at rest', device: 'cable', args: { h: 1e-3, port: { from: 5e-4 } }, port: 'left', freqs: [0.5, 50] },
  { kind: 'wire', label: 'the floating electrode, wired at 10 mV past its rest', device: 'wire', args: { drive: { V: E_REST + 0.01 } }, port: 'wire', freqs: [1, 1000] },
];
const make = { well, bar, her, cable, wire };
for (const c of CASES) {
  const dev = new Device(make[c.device](c.args)), s = dev.solve();
  const I = c.port === 'left' ? s.terminals?.left?.current ?? s.current : s.ports.find((p) => p.name === c.port).current;
  const out = { ...c, I };
  if (c.freqs) { const z = dev.impedance(c.freqs, { terminal: c.port }); out.Z = c.freqs.map((_, k) => [z.Z.re[k], z.Z.im[k]]); }
  console.log(JSON.stringify(out));
}
