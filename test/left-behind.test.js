// A length edited alone (src/left-behind.js): what is written in the device's x stays where it was, and every result of that device says so, however it was
// reached, until an edit names the place. What was meant to stand where it stands (an electrode inside its region, a pipette, a table that was flat) hears nothing.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, live, ohmic, semiconductor, statusLine, tabulate } from '../src/kit.js';
import { nodeWorker } from './worker-fixtures.js';

const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, um = units.um, ok = (r) => { assert.ok(r.ok, r.reason); return r; };
const left = ({ warnings = [] }) => warnings.filter((w) => w.code === 'definition.left-behind'), places = (r) => left(r).map((w) => w.where);
const near = (a, b, tol, what) => assert.ok(Math.abs(a / b - 1) < tol, `${what}: ${a} against ${b}`);
// a neutral film of electrons, 100 S/m, between two pads at its ends: J = σV over the gap between them
const n = 100, D = (100 * VT) / (FARADAY * n), pad = (window, V) => ({ region: 'film', window, V, terminal: 'e-', species: { 'e-': 'equilibrium' } });
const film = (L, more = {}) => ({ T, species: [{ name: 'e-', z: -1, cRef: 100 }], materials: { film: { epsr: 0, species: { 'e-': { D, mu0: 0 } } } }, regions: [{ name: 'film', material: 'film', length: L, fixedCharge: FARADAY * n }],
  ports: { source: pad([0, um(5)], 0), drain: pad([L - um(5), L], 0.01), ...more }, grid: { hmin: um(0.1), hmax: um(1) } });
const ohm = (gap) => (100 * 0.01) / gap;

test('a film made longer between its pads: the far one stays, said on every result, through further edits and a regrid; given with the length, or the length put back, Ohm\'s law and nothing said', () => {
  const dev = compile(film(um(20))), s = ok(dev.solve()), J = (r) => r.terminals.drain.current;
  near(J(s), ohm(um(10)), 1e-6, 'as made'); assert.deepEqual(left(s), []);
  const alone = dev.edit({ 'regions/film/length': um(30) }), r = ok(alone.solve({ from: alone.carry(s) })), [w] = left(r);
  assert.ok(w, 'nothing said');
  near(J(r), ohm(um(10)), 1e-6, 'its current is the old gap\'s'); near(w.off, um(10), 1e-9, 'how far'); assert.match(w.message, /'drain' was at the end of 'film', and is now 10 µm from it/);
  // (the near pad, whose end of the film didn't move, isn't named)
  for (const [what, q] of Object.entries({ carry: alone.carry(s), advance: alone.advance({ from: r, by: 1e-9 }), impedance: alone.impedance({ from: r, terminal: 'drain', f: 1 }), 'another edit': alone.edit({ T: 310 }).solve(), 'a regrid': alone.regrid({ hmin: um(0.2) }).solve(), 'and on to 40 µm': alone.edit({ 'regions/film/length': um(40) }).solve(), 'its ports sent back whole': dev.edit({ 'regions/film/length': um(30), ports: dev.definition.ports }).solve() })) assert.deepEqual(places(q), ['ports/drain/window'], what);
  const both = ok(dev.edit({ 'regions/film/length': um(30), 'ports/drain/window': [um(25), um(30)] }).solve()), later = ok(alone.edit({ 'ports/drain/window': [um(25), um(30)] }).solve());
  for (const q of [both, later]) { near(J(q), ohm(um(20)), 1e-6, 'with its pad'); assert.deepEqual(left(q), []); }
  assert.deepEqual(left(alone.edit({ 'regions/film/length': um(20) }).solve()), [], 'put back');
  assert.deepEqual(left(alone.edit({ 'ports/drain/window': [um(15), um(20)] }).solve()), [], 'named where it stands: meant');
});

// a film in two layers, 'skin' and 'body', from a contact on the left to a wire in the body: J = σV over the way to it
const layers = (skin, wire) => ({ ...film(um(1)), regions: [['skin', skin], ['body', um(100)]].map(([name, length]) => ({ name, material: 'film', length, fixedCharge: FARADAY * n })),
  contacts: { left: ohmic({ carriers: ['e-'], V: 0, phi: 'uncharged' }) }, ports: { wire: { ...pad(wire, 0.01), region: 'body' } }, grid: { hmin: um(0.05), hmax: um(1) } });
test('a wire inside the second layer, the first made thinner or thicker: the second moves whole and the wire doesn\'t, so its current stays too, said; and by Ohm\'s law with the fix\'s numbers', () => {
  const dev = compile(layers(um(50), [um(70), um(75)])), J = (r) => r.terminals.wire.current;
  for (const skin of [20, 65]) {
    const path = 'regions/skin/length', r = ok(dev.edit({ [path]: um(skin) }).solve()), [w] = left(r); assert.ok(w, 'nothing said');
    near(J(r), ohm(um(70)), 1e-6, 'the old way'); near(w.off, um(Math.abs(skin - 50)), 1e-6, 'how far'); assert.match(w.message, skin === 20 ? /^'wire' stayed where it was while 'body' moved 30 µm/ : /moved 15 µm/);
    const [, x0, x1] = /\[([\d.e-]+), ([\d.e-]+)\]/.exec(w.fix), both = ok(dev.edit({ [path]: um(skin), 'ports/wire/window': [+x0, +x1] }).solve()); near(J(both), ohm(um(skin + 20)), 1e-6, 'with its wire'); assert.deepEqual(left(both), []);
  }
  // (a boundary moved past it, the body as much shorter: the wire is where it was in the device)
  const moved = ok(dev.edit({ 'regions/skin/length': um(60), 'regions/body/length': um(90) }).solve()); near(J(moved), ohm(um(70)), 1e-6, 'as far from the contact'); assert.deepEqual(left(moved), []);
});

test('on a live page, here and in a Worker, the line stays while the place does', async () => {
  for (const worker of [false, nodeWorker]) {
    const page = live(film(um(20)), { worker });
    try {
      await page.ready;
      for (const change of [() => page.edit({ 'regions/film/length': um(30) }), () => page.set({ V: { drain: 0.02 } }), () => page.edit({ 'regions/film/length': um(25) })]) { const { info } = await change(); assert.ok(!info.failed, info.reason); assert.match(statusLine(info), /'drain' was at the end of 'film'.*\(definition\.left-behind\)$/); }
      // (two calls in one go, as two sliders' handlers make them)
      const [, { info, result }] = await Promise.all([page.edit({ 'regions/film/length': um(30) }), page.edit({ 'ports/drain/window': [um(25), um(30)] })]);
      assert.equal(statusLine(info), ''); near(result.terminals.drain.current, 2 * ohm(um(20)), 1e-6, 'Ohm\'s law');
    } finally { page.close(); }
  }
});

test('a cone and a profile: the length alone reads another stretch of the table, said; a cone\'s current by Ohm\'s law, κπr₀r₁V/L, where its table comes along', () => {
  const [r0, r1, L] = [500e-9, 50e-9, 12e-6], salt = { 'K+': 100, 'Cl-': 100 }, area = (l) => tabulate((x) => Math.PI * (r0 + ((r1 - r0) * x) / l) ** 2, { x0: 0, x1: l, n: 401 });
  const dev = compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0, T })], geometry: { area: area(L) }, regions: [{ name: 'pore', material: 'water', length: L }], contacts: { left: bath(salt, { reference: 'phi', V: 0 }), right: bath(salt, { reference: 'phi', V: 0.1 }) }, grid: { hmin: 2e-8, hmax: 5e-8 } });
  const ions = dev.definition.materials.water.species, kappa = ((FARADAY * 100) / VT) * (ions['K+'].D + ions['Cl-'].D), I = (d) => { const r = ok(d.solve()); return [r.terminals.right.current, places(r)]; };
  for (const l of [L / 2, 2 * L]) {
    const right = (0.1 * kappa * Math.PI * r0 * r1) / l, [alone, said] = I(dev.edit({ 'regions/pore/length': l })), [with_, none] = I(dev.edit({ 'regions/pore/length': l, 'geometry/area': area(l) }));
    assert.ok(alone / right > 3 || alone / right < 1 / 3, `${alone} for ${right}`); assert.deepEqual(said, ['geometry/area']); near(with_, right, 5e-3, 'with its shape'); assert.deepEqual(none, []);
  }
  // an implant at a junction, in the region behind the one made longer; and flat by its own far end, which may move
  const N = units.perCm3(1e16), implant = tabulate((x) => N * (1 + 9 * Math.exp(-(((x - 1e-6) / 1e-7) ** 2))), { x0: 1e-6, x1: 2e-6, n: 81 });
  const diode = compile({ T, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: implant }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, light: { lamp: { material: 'Si', rate: 1, from: 0, to: 1e-6 } }, grid: { hmin: 2e-9, hmax: 5e-8 } });
  assert.deepEqual(places(diode.edit({ 'regions/n/length': 1.2e-6 }).solve()), ['light/lamp/to', 'regions/p/acceptors']);
  for (const f of [0.6, 3]) assert.deepEqual(places(diode.edit({ 'regions/p/length': f * 1e-6 }).solve()), [], `the p side ${f} times as long`);
});

test('what stands where it stands hears nothing: an electrode inside its region, a pipette at an end, a neck far from the end that moves, a wide electrode a hair off its end, a boundary moved in a cone', () => {
  const pipette = { region: 'film', window: [um(18), um(20)], terminal: 'e-', species: { 'e-': { type: 'conductance', G: 1e6 } }, I: 0 }, probe = { region: 'film', window: [um(9), um(10)], terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 };
  const def = film(um(20), { pipette, probe }); delete def.ports.drain; def.contacts = { right: ohmic({ carriers: ['e-'], V: 0.01, phi: 'uncharged' }) };
  const neck = { area: { x: [0, um(4), um(5), um(6)], values: [1e-12, 1e-12, 2e-13, 1e-12] } };
  for (const f of [1.02, 1.5, 4]) for (const d of [def, { ...def, geometry: neck }]) assert.deepEqual(places(ok(compile(d).edit({ 'regions/film/length': f * um(20) }).solve())), [], `×${f}`);
  // 10 µm of electrode behind a skin that goes from 10 to 12 nm: Ohm's law to 1e-4 where it is
  const thin = ok(compile(layers(10e-9, [um(90) + 10e-9, um(100) + 10e-9])).edit({ 'regions/skin/length': 12e-9 }).solve()); near(thin.terminals.wire.current, ohm(um(90) + 12e-9), 1e-4, 'a skin'); assert.deepEqual(left(thin), []);
  // a cone in two parts, the boundary between them moved and its length as it was: σπr₀r₁V/L still
  const [r0, r1, L] = [500e-9, 50e-9, um(12)], end = (V) => ohmic({ carriers: ['e-'], V, phi: 'uncharged' }), two = layers(um(5), [0, 0]); two.regions[1].length = um(7); delete two.ports;
  const cone = compile({ ...two, contacts: { left: end(0), right: end(0.01) }, geometry: { area: tabulate((x) => Math.PI * (r0 + ((r1 - r0) * x) / L) ** 2, { x0: 0, x1: L, n: 401 }) } }), r = ok(cone.edit({ 'regions/skin/length': um(6), 'regions/body/length': um(6) }).solve());
  near(r.terminals.right.current, ohm(L) * Math.PI * r0 * r1, 1e-3, 'a cone'); assert.deepEqual(left(r), []);
  assert.deepEqual(places(cone.edit({ 'regions/skin/length': um(6) }).solve()), ['geometry/area'], 'the cone made longer');
});
