// A held current that electrons and holes don't supply, and a field past what their gap stands. A page that asks a solar cell for more
// than its photocurrent hears which current it levels off at, not a voltage of thousands of volts nor "there may still be
// one"; a device that does pass the current is never told it can't, however flat its curve was for the first thirty volts; and a voltage past
// breakdown, which the model leaves out, says so. Held to what the solver doesn't see: the photons absorbed, the same device's curve by held
// voltages, and the breakdown voltages textbooks give for silicon.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY as F } from '../src/index.js';
import { aqueous, bath, ohmic, semiconductor, live } from '../src/kit.js';

const N = (cm3) => units.perCm3(cm3), ok = (r, what = '') => { assert.ok(r.ok, `${what} ${r.reason} | ${r.detail}`); return r; };
const pn = ({ p = 1e16, n = 1e18, P = 1e-5, material = 'Si', light, tau = 1e-6, T = 300 } = {}) => compile({ T, library: [semiconductor(material, { T })],
  regions: [{ name: 'n', material, length: 5e-7, donors: N(n) }, { name: 'p', material, length: P, acceptors: N(p) }], contacts: { left: ohmic(), right: ohmic() },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { [material]: { tauN: tau, tauP: tau } } }], grid: { hmin: 2e-10, hmax: P / 60 }, ...(light && { light }) });
const codes = (r) => r.warnings.map((w) => w.code);

test('a lit cell asked for more than its photocurrent names the current it levels off at', () => {
  // (no more than the light's, F·flux·(1 − e^{−αL}), a pair a photon; and most of them, what the two contacts take back being the rest)
  const dev = pn({ light: { sun: { material: 'Si', flux: 2e-3, alpha: 5e5 } } }), photo = F * 2e-3 * (1 - Math.exp(-5e5 * 1.05e-5));
  const r = dev.solve({ I: { right: -1.5 * photo } });
  assert.equal(r.code, 'limit.saturated', r.reason);
  assert.match(r.reason, /levels off this way/);
  const [, about, at] = /about (-[\d.]+) A\/m² at (-[\d.]+) V/.exec(r.reason).map(Number);
  assert.ok(about / -photo < 1 && about / -photo > 0.7, `${about} A/m², the light's ${-photo}`);
  assert.ok(Math.abs(ok(dev.solve({ V: { right: at } })).terminals.right.current / about - 1) < 0.01);
  // (its fix: hold less, or hold the voltage; and a current just inside still has its voltage)
  const hold = Number(/right: (-[\d.]+)/.exec(r.fix)[1]);
  assert.ok(ok(dev.solve({ I: { right: hold } })).terminals.right.V > 0);
  ok(dev.solve({ I: { right: 0.97 * about } }));
});

// The check for "can't": a device's curve by held voltages, one from the last, and currents along it asked cold.
const along = (dev, t, volts) => { let s = null; return volts.map((V) => { s = ok(dev.solve({ ...(s && { from: s }), V: { [t]: V } }), `${V} V`); return s.terminals[t].current; }); };
const asked = (dev, t, V, I) => { const r = ok(dev.solve({ I: { [t]: I } }), `${I} A/m², passed at ${V} V:`); assert.ok(Math.abs(r.terminals[t].V / V - 1) < 0.01, `${r.terminals[t].V} V for ${V}`); };
const stack = (layers, tau, grid = { hmin: 2e-9, hmax: 1e-7 }) => compile({ T: 300, library: [semiconductor('Si')], regions: layers.map(([name, length, d]) => ({ name, material: 'Si', length, ...(d > 0 ? { donors: N(d) } : { acceptors: N(-d) }) })), contacts: { left: ohmic(), right: ohmic() },
  bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }], grid });

test('a floating base whose depletion reaches through: flat to thirty volts, then a millionfold, and each current is answered', () => {
  const dev = stack([['e', 1e-6, 1e18], ['b', 8e-6, -1e15], ['c', 1e-6, 1e18]], 1e-8), I = along(dev, 'right', [5, 10, 20, 30, 40, 50]);
  assert.ok(I[3] < 5 * I[1] && I[4] > 10 * I[3] && I[5] > 1e5 * I[4], `${I}`);
  asked(dev, 'right', 40, I[4]); asked(dev, 'right', 50, I[5]);
});

test('a Schottky diode in reverse: its thermionic current flat to 25 V, and rising from there', () => {
  const T = 300, Si = semiconductor('Si'), v = (1.12e6 * T * T) / (F * Si.materials.Si.species['e-'].cRef);
  const dev = compile({ T, library: [Si], regions: [{ name: 'n', material: 'Si', length: 2e-6, donors: N(1e16) }], contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': { type: 'velocity', v }, 'h+': { type: 'velocity', v, offset: 0 } }, phi: { type: 'pinned', zeroCharge: 0.85 } }, right: ohmic({ V: 0 }) }, grid: { hmin: 1e-9, hmax: 2e-8 } });
  const at = [-5, -15, -25, -30, -35], I = along(dev, 'left', at);
  assert.ok(I[1] / I[0] < 1.02 && I[4] / I[1] > 1.3, `${I}`);
  for (const k of [2, 3, 4]) asked(dev, 'left', at[k], I[k]);
});

test('four layers: a current they pass blocking is answered, and one they pass only latched, at under a volt', () => {
  const dev = stack([['n+', 5e-7, 1e19], ['p', 1e-6, -1e17], ['n-', 1.8e-5, 1e14], ['p+', 5e-7, -1e19]], 1e-8, { hmin: 5e-10, hmax: 1e-7 }), I = along(dev, 'right', [0.7, 1.5, 3, 5, 8]);
  asked(dev, 'right', 8, I[4]);
  const on = ok(dev.solve({ I: { right: 1e4 } }));
  assert.ok(on.terminals.right.V > 0.6 && on.terminals.right.V < 0.9, `${on.terminals.right.V} V`);
});

test('a dark junction past its leak: answered where the voltage is found, and else told the current and voltage it was seen to pass', () => {
  const dev = pn(), [leak] = along(dev, 'right', [-40]);
  asked(dev, 'right', -40, leak);
  const r = dev.solve({ I: { right: -100 } });
  assert.equal(r.code, 'limit.saturated', r.reason);
  const [, about, at] = /is about (-[\d.e-]+) A\/m² at (-[\d.]+) V/.exec(r.reason).map(Number), [held] = along(dev, 'right', [-10, at]).slice(-1);
  assert.ok(at < -40 && Math.abs(held / about - 1) < 0.05, `${held} held at ${at} V, ${about} said`);
});

// (light on p silicon, the hydrogen it makes at an acid of 1 mM: F·D·c/L, the protons')
test('a photocathode past what the acid brings it runs out of H+, whatever its light could pass', () => {
  const T = 298.15, L = 5e-6, acid = { 'H+': 1, 'Na+': 1000, 'ClO4-': 1001 }, Si = semiconductor('Si', { T }), { 'e-': e, 'h+': h } = Si.materials.Si.species, lib = aqueous(['H+', 'Na+', 'ClO4-'], { epsr: 0 });
  const dev = compile({ T, library: [Si, lib], regions: [{ name: 'acid', material: 'water', length: L, c0: acid, grid: { hmin: 1e-7, hmax: 1e-6 } }, { name: 'Si', material: 'Si', length: 3e-5, acceptors: N(1e16), grid: { hmin: 1e-9, hmax: 1e-6 } }],
    interfaces: { 'acid|Si': { dipole: -0.39, capacitance: { C: 0.2 }, diffuse: { epsr: 78.4 }, reactions: [{ equation: 'e- + H+ = halfH2', fixed: { halfH2: 0 }, k0: 1, alpha: 0 }, { equation: 'e- + h+ = 0', k0: (e.cRef * h.cRef) / N(1e16), alpha: 0 }] } },
    contacts: { left: bath(acid, { reference: 'phi', V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-5, tauP: 1e-5 } } }], light: { sun: { material: 'Si', flux: 5e-3, alpha: 5e5 } } });
  const limit = (F * lib.materials.water.species['H+'].D * 1) / L, r = dev.solve({ I: { right: -1.2 * limit } });
  assert.equal(r.code, 'limit.depleted', r.reason);
  assert.match(r.reason, /H\+/);
  assert.ok(Math.abs(Number(/at about (-[\d.]+)/.exec(r.reason)[1]) / -limit - 1) < 0.03, `${r.reason}, F·D·c/L ${limit}`);
  ok(dev.solve({ I: { right: -0.9 * limit } }));
});

test('a current that is only a matter of voltage is never called level', () => {
  // (a bar of silicon, ohmic: 0.1 mm of 1e15 cm⁻³ at 1e6 A/m² takes some 50 V; a diode forward; and the same diode backwards within its leakage)
  const bar = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'bar', material: 'Si', length: 1e-4, donors: N(1e15) }], contacts: { left: ohmic(), right: ohmic() } });
  const V1 = ok(bar.solve({ I: { right: 1e4 } })).terminals.right.V;
  for (const I of [1e5, 1e6, -1e6]) { const r = ok(bar.solve({ I: { right: I } }), `${I} A/m²`); assert.ok(Math.abs(r.terminals.right.V / ((V1 * I) / 1e4) - 1) < 0.05, `${r.terminals.right.V} V at ${I}`); }
  const d = pn(), back = ok(d.solve({ V: { right: -5 } })).terminals.right.current;
  ok(d.solve({ I: { right: 1e5 } })); ok(d.solve({ I: { right: 0.9 * back } }));
});

test('a slider past the photocurrent comes back', async () => {
  const dev = live({ ...pn({ light: { sun: { material: 'Si', flux: 2e-3, alpha: 5e5 } } }).definition }), { result } = await dev.set({ I: { right: 0 } });
  const past = await dev.set({ I: { right: -400 } });
  assert.equal(past.info.code, 'limit.saturated', past.info.reason);
  const back = await dev.set({ I: { right: 0 } });
  assert.ok(!back.info.failed && Math.abs(back.result.terminals.right.V - result.terminals.right.V) < 1e-6);
  dev.close();
});

// Sze's one-sided abrupt junctions in silicon (from memory): some 300 V at 1e15 cm⁻³, 60 V at 1e16, 11 V at 1e17.
test('a junction past its breakdown voltage says so, and not at a third of it', () => {
  for (const [p, P, volts] of [[1e15, 4e-5, 300], [1e16, 1e-5, 60]]) {
    const dev = pn({ p, P, n: 1e19 });
    let s = ok(dev.solve()), said = null;
    assert.ok(!codes(s).includes('transport.breakdown'));
    for (const f of [0.1, 0.2, 0.33, 0.5, 0.7, 1, 1.4]) { s = ok(dev.solve({ from: s, V: { right: -f * volts } }), `${f} of ${volts} V`); const on = codes(s).includes('transport.breakdown'); if (on) said ??= f; assert.ok(!(said && !on), `on at ${said}, off at ${f}`); }
    assert.ok(said > 0.33 && said <= 1.4, `1e${Math.log10(p)} cm⁻³: said from ${said} of ${volts} V`);
  }
});

test('a strong field with few volts in it is no breakdown: a heavy junction at rest, an inverted surface; a wide gap stands more', () => {
  assert.ok(!codes(ok(pn({ p: 1e19, n: 1e19, P: 5e-7 }).solve())).includes('transport.breakdown'));
  const mos = compile({ T: 300, library: [semiconductor('Si'), { materials: { oxide: { epsr: 3.9, species: {} } } }], regions: [{ name: 'Si', material: 'Si', length: 1e-6, acceptors: N(1e17) }, { name: 'ox', material: 'oxide', length: 5e-9 }], interfaces: { 'Si|ox': { dipole: 0 } }, contacts: { left: ohmic(), right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } }, grid: { hmin: 1e-10, hmax: 2e-8 } });
  assert.ok(!codes(ok(mos.solve({ V: { right: 5 } }))).includes('transport.breakdown'));
  // (gallium arsenide's 1.42 eV against silicon's 1.12, at one voltage; and germanium's 0.66)
  const at = (material, V) => { const dev = pn({ material, p: 1e16, n: 1e18 }); let s = null; for (let v = 5; v <= V; v += 5) s = ok(dev.solve({ ...(s && { from: s }), V: { right: -v } }), `${material} ${v} V`); return s.warnings.find((w) => w.code === 'transport.breakdown'); };
  const [si, ga, ge] = [at('Si', 45), at('GaAs', 45), at('Ge', 20)];
  assert.ok(si && ge && !ga, JSON.stringify([si?.volts, ga?.volts, ge?.volts]));
  const gas = at('GaAs', 130);
  for (const [w, gap] of [[si, 1.12], [ge, 0.66], [gas, 1.42]]) assert.ok(Math.abs(w.gap - gap) < 0.02, `${w.gap} eV for ${gap}`);
});

test('one field across a junction is one, whichever side of it the volts are on', () => {
  // (1e18 cm⁻³ either side: 15.5 V in all, half in each)
  const dev = pn({ p: 1e18, n: 1e18, P: 5e-7 }), r = ok(dev.solve({ from: ok(dev.solve({ V: { right: -7 } })), V: { right: -15 } })), w = r.warnings.find((x) => x.code === 'transport.breakdown');
  assert.ok(w && w.volts > 12 && w.volts < 16.5, JSON.stringify(w?.volts));
  // (and the same silicon written as two regions says the same)
  const split = (parts) => { const d = compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 3e-7, donors: N(1e19) }, ...parts.map((length, k) => ({ name: `p${k}`, material: 'Si', length, acceptors: N(1e17) }))], contacts: { left: ohmic(), right: ohmic() }, grid: { hmin: 5e-10, hmax: 1e-8 } }); let q = ok(d.solve()); for (const V of [-8, -16, -25]) q = ok(d.solve({ from: q, V: { right: V } })); return q.warnings.find((x) => x.code === 'transport.breakdown').volts; };
  const [one, two] = [split([2e-6]), split([2e-7, 1.8e-6])];
  assert.ok(Math.abs(two / one - 1) < 0.02, `${one} V, and ${two} in two regions`);
});
