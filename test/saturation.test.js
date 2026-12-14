// A held current that electrons and holes don't supply, and a field past what their gap stands. A page that asks a solar cell for more
// than its photocurrent hears which current it levels off at, not a voltage of thousands of volts nor "there may still be
// one"; and a voltage past breakdown, which the model leaves out, says so. Held to what the solver doesn't see: the photons
// absorbed, the same device at a held voltage, and the breakdown voltages textbooks give for silicon.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY as F } from '../src/index.js';
import { ohmic, semiconductor, live } from '../src/kit.js';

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
  const [, about, at] = /about (-[\d.]+) A\/m² at (-[\d.]+) V/.exec(r.reason).map(Number);
  assert.ok(about / -photo < 1 && about / -photo > 0.7, `${about} A/m², the light's ${-photo}`);
  assert.ok(Math.abs(ok(dev.solve({ V: { right: at } })).terminals.right.current / about - 1) < 0.01);
  // (its fix: hold less, or hold the voltage; and a current just inside still has its voltage)
  const hold = Number(/right: (-[\d.]+)/.exec(r.fix)[1]);
  assert.ok(ok(dev.solve({ I: { right: hold } })).terminals.right.V > 0);
  ok(dev.solve({ I: { right: 0.97 * about } }));
});

test('the volts it says a current would take are no more than it does take', () => {
  for (const [dev, I] of [[pn({ light: { sun: { material: 'Si', flux: 2e-3, alpha: 5e5 } } }), (i) => 1.03 * i], [pn(), (i) => 4 * i]]) {
    const r = dev.solve({ I: { right: I(ok(dev.solve({ V: { right: -10 } })).terminals.right.current) } });
    if (r.ok) continue; // (near enough for the solver to land on)
    assert.equal(r.code, 'limit.saturated', r.reason);
    const m = /A\/m² would take some (\d+) V or more/.exec(r.reason), volts = m ? Number(m[1]) : 1000, asked = Number(/(-[\de.+-]+) A\/m²(?: would|, so)/.exec(r.reason)[1]);
    let s = null; for (const V of [-10, -20, -40, -80, -160, -320, -640].filter((v) => v > -0.8 * volts).concat(-0.8 * volts)) s = ok(dev.solve({ ...(s && { from: s }), V: { right: V } }), `${V} V`);
    assert.ok(Math.abs(s.terminals.right.current) < Math.abs(asked), `${s.terminals.right.current} at ${-0.8 * volts} V, of ${asked}: ${r.reason}`);
  }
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
  assert.ok(Math.abs(si.gap - 1.12) < 0.1 && Math.abs(ge.gap - 0.66) < 0.1, `${si.gap}, ${ge.gap} eV`);
});
