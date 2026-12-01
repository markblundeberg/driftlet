// A port's or a light source's name is carried in the solver's keys, so one the keys can't carry is
// refused at compile, naming the character; and names.js, meeting a key that runs on past where its
// pattern stops, leaves it raw and tells the observer (the groundwork review's finding 7: a port
// 'WE:1' read 'pcap@WE:1:3' as port 'WE' at node 1, past the suite's scan).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { named, observe, RAW } from '../src2/names.js';
import { pore } from './port-fixtures.js';

const withPort = (name) => { const d = pore({ C: 0.2 }); d.ports = d.ports.map((p) => ({ ...p, name })); return d; };

test('a port named with the keys\' punctuation or a space is refused at compile, naming the character and a name that works', () => {
  for (const [name, what] of [['WE:1', '":"'], ['working electrode', 'a space'], ["tip's", `"'"`], ['WE(1)', '"("'], ['Pt,ring', '","'], ['a@b', '"@"']]) {
    assert.throws(() => compile(withPort(name)), (e) => e instanceof SliceError && e.message.startsWith(`ports[0].name: the port's name ${JSON.stringify(name)} holds ${what}, which the solver's keys can't carry`), name);
  }
  for (const name of ['WE1', 'WE-1', 'working_electrode', 'café', 'Pt.ring+']) assert.equal(compile(withPort(name)).spec.ports[0].name, name);
});

test('a key names.js reads short of is left raw and reported, not mis-named', () => {
  const m = compile(withPort('WE')), seen = [];
  observe((e) => seen.push(e));
  try {
    // (a key of a name the grammar can't carry, as compile no longer lets one through)
    const text = 'refused at pcap@WE:1:3 there';
    const out = named(m.spec, text);
    assert.ok(RAW.test(out) && out.includes('pcap@WE:1:3'), out);
    assert.ok(seen.some((e) => e.kind === 'misparse' && e.text.startsWith('pcap@WE:1:3')), JSON.stringify(seen));
    // an ordinary key still reads
    assert.match(named(m.spec, 'at pcap@WE:3, refused'), /^at the capacitor of port 'WE' at x = [0-9.]+ [nµ]m \(node 3, region 'pore'\), refused$/);
  } finally { observe(null); }
});

test('an unnamed light source is light-0, a name the keys carry (it was "light 0", refused by its own rule)', async () => {
  const { semiconductor } = await import('../src2/data.js');
  const si = semiconductor('Si'), hold = { terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk', V: 0 };
  const m = compile({ T: 300, species: si.species, materials: si.materials, regions: [{ name: 'a', material: 'Si', length: 1e-6 }],
    light: [{ material: 'Si', rate: 1e3 }], contacts: { left: hold, right: hold }, grid: { hmin: 2e-8, hmax: 1e-7 } });
  assert.equal(m.spec.light[0].name, 'light-0');
  assert.throws(() => compile({ ...m.spec && {}, T: 300, species: si.species, materials: si.materials, regions: [{ name: 'a', material: 'Si', length: 1e-6 }],
    light: [{ name: 'the sun', material: 'Si', rate: 1e3 }], contacts: { left: hold, right: hold } }), /light\[0\]\.name: the source's name "the sun" holds a space/);
});
