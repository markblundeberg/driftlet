import { createHash } from 'node:crypto';
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import * as kit from '../src/kit.js';
import { FARADAY as F, GAS_CONSTANT as R } from '../src/constants.js';

const T25 = 298.15, temperatures = [273.15, T25, 310.15, 323.15];
const near = (got, want, tol, name) => assert.ok(Math.abs(got - want) <= tol, `${name}: ${got} vs ${want} (±${tol})`);
const salt = { 'K+': 1000, 'Cl-': 1000 };
const grid = { hmin: 1e-6, hmax: 1e-6 };

function solved(def) {
  const dev = compile(def), r = dev.solve();
  assert.equal(r.ok, true, r.reason);
  return { dev, r };
}

test('aqueous at 25 °C keeps every shipped number bit for bit', () => {
  const names = Object.keys(kit.IONS);
  const data = kit.aqueous(names, { T: T25 });
  const { data: made, ...water } = kit.aqueous(names).materials.water, { data: given, ...stated } = data.materials.water;
  assert.deepEqual([water, made, given], [stated, { solvent: 'water', T: 'device' }, { solvent: 'water' }], 'and says whether it was given a T');
  delete data.materials.water.data;
  assert.equal(createHash('sha256').update(JSON.stringify(data)).digest('hex'),
    '601bdfeac3718314414919a2caf8766ac391206471cf0bc217022ca1125c8059');
  assert.equal(kit.waterMu0?.(T25) ?? kit.H2O, kit.H2O);
  assert.deepEqual(kit.agAgCl?.(T25) ?? kit.AgAgCl, kit.AgAgCl);
});

test('warm aqueous couples have Bratsch’s standard reduction potential slopes', () => {
  // Bratsch 1989, table 1. The Fe²⁺/Fe comparison allows for the different tabulated entropies.
  const couples = [
    ['Li⁺/Li', { 'Li+': 1 }, 1, -0.514], ['Na⁺/Na', { 'Na+': 1 }, 1, -0.757],
    ['K⁺/K', { 'K+': 1 }, 1, -1.074], ['Ag⁺/Ag', { 'Ag+': 1 }, 1, -0.989],
    ['Cu²⁺/Cu', { 'Cu2+': 1 }, 2, 0.011], ['Zn²⁺/Zn', { 'Zn2+': 1 }, 2, 0.119],
    ['Fe²⁺/Fe', { 'Fe2+': 1 }, 2, 0.070, 0.12],
    ['Fe³⁺/Fe²⁺', { 'Fe3+': 1, 'Fe2+': -1 }, 1, 1.175],
    ['Cl₂/Cl⁻', { 'Cl-': -2 }, 2, -1.248],
  ];
  const names = Object.keys(kit.IONS);
  const dT = 0.01;
  const at = (T) => kit.aqueous(names, { T, D: { 'H+': 9e-9, 'OH-': 5e-9 } }).materials.water.species;
  const a = at(T25 - dT), b = at(T25 + dT);
  for (const name of names) {
    assert.ok(Number.isFinite(a[name].mu0) && Number.isFinite(b[name].mu0), name);
  }
  for (const [name, terms, n, slope, tol = 0.01] of couples) {
    const dg = Object.entries(terms).reduce((sum, [ion, nu]) => sum + nu * (b[ion].mu0 - a[ion].mu0), 0);
    near(1000 * dg / (n * F * 2 * dT), slope, tol, name);
  }
});

test('water in a sealed box has the IAPWS ion product from 0 to 50 °C', () => {
  // IAPWS R11-24 with SR6-08 liquid density at 1 bar, converted from molal to molar.
  const expected = [1.13064e-15, 1.00711e-14, 2.36291e-14, 5.30793e-14];
  for (const [i, T] of temperatures.entries()) {
    const c = 1000 * Math.sqrt(expected[i]);
    const { r } = solved({
      version: 2, T, library: [kit.aqueous(['H+', 'OH-'], { T, D: { 'H+': 9e-9, 'OH-': 5e-9 } })],
      regions: [{ name: 'box', material: 'water', length: 10e-6, c0: { 'H+': c, 'OH-': c } }],
      bulkReactions: [{ equation: 'H2O = H+ + OH-', fixed: { H2O: kit.waterMu0?.(T) ?? kit.H2O }, kf: { water: 1e-3 } }],
      contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } },
      grid,
    });
    const j = r.x.length >> 1;
    near(r.c['H+'][j] * r.c['OH-'][j] / 1e6, expected[i], 0.03 * expected[i], `K_w at ${T} K`);
  }
});

function saltCell(T, ref) {
  return {
    version: 2, T, library: [kit.aqueous(Object.keys(salt), { T, epsr: 0 })],
    regions: [{ name: 'cell', material: 'water', length: 10e-6, c0: salt }],
    contacts: { left: kit.bath(salt, { reference: ref, V: 0 }) },
    grid,
  };
}

test('Ag/AgCl in a bath follows Bates and Bower at unit chloride activity', () => {
  // Eq. 4, converted from a 1 atm hydrogen standard state to 1 bar.
  const expected = [0.23643508, 0.22223380, 0.21406004, 0.20430710];
  for (const [i, T] of temperatures.entries()) {
    const ref = JSON.parse(JSON.stringify(kit.AgAgCl));
    const { r } = solved(saltCell(T, ref));
    near(-r.phi[0], expected[i], 0.00025, `Ag/AgCl at ${T} K`);
  }
});

test('Ag/AgCl uses the device temperature in port baths', () => {
  const T = 323.15, { AgAgCl } = kit;
  const def = saltCell(T, 'Cl-');
  def.ports = { leak: {
    region: 'cell', window: [0, 10e-6], I: 0, bath: { c: salt, reference: { ...AgAgCl } },
    species: { 'K+': { type: 'conductance', G: 1 }, 'Cl-': { type: 'conductance', G: 1 } },
  } };
  const { r } = solved(def);
  near(r.terminals.leak.V - r.phi[0], 0.20430710, 0.00025, 'port’s Ag/AgCl vs the local SHE standard');
});

test('Ag/AgCl levels use the device temperature and accept explicit fixed participants', () => {
  const T = 323.15, { AgAgCl } = kit;
  const { dev, r } = solved(saltCell(T, 'Cl-'));
  const copy = structuredClone(r), explicit = kit.agAgCl?.(T) ?? AgAgCl;
  const E = kit.level(r, AgAgCl, { standard: true })[0];
  near(E - r.phi[0], 0.20430710, 0.00025, 'owned level');
  near(kit.level(r, kit.half(explicit.equation, explicit.fixed), { standard: true })[0], E, 1e-12, 'explicit half');
  near(kit.level(copy, explicit, { standard: true })[0], E, 1e-12, 'detached level with explicit electrode');
  const plotted = kit.traces(copy, { definition: dev.definition, levels: [{ half: AgAgCl, standard: true }, { half: explicit, standard: true }] });
  near(plotted.series.find((s) => s.kind === 'redox-standard').y[0], E, 1e-12, 'detached trace with definition');
  assert.equal(plotted.series.find((s) => s.id === 'level:0').slot, plotted.series.find((s) => s.id === 'level:1').slot);
  const pinned = { ion: AgAgCl.ion, offset: AgAgCl.offset };
  assert.equal(kit.level(r, pinned)[0], r.V['Cl-'][0] - pinned.offset);
  assert.equal(kit.level(copy, AgAgCl)[0], kit.level(r, pinned)[0]);
});

test('Ag/AgCl moves the voltage of zero charge with the device temperature', () => {
  const T = 323.15, { AgAgCl, SHE } = kit;
  const c = { 'H+': 1, 'K+': 999, 'Cl-': 1000 };
  function charge(zeroCharge) {
    const { r } = solved({
      version: 2, T, library: [kit.aqueous(Object.keys(c), { T, epsr: 0, D: { 'H+': 9e-9 } }), kit.metal('Pt')],
      regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 10e-6 }],
      interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.3 } } },
      contacts: { left: kit.ohmic({ carriers: ['e-'], V: 0.25 }), right: kit.bath(c, { reference: SHE, V: 0 }) },
      grid,
    });
    return r.electrodes['Pt|water'].charge;
  }
  const ag = charge({ E: 0.1, vs: { ...AgAgCl, at: c } });
  const hydrogen = (E) => charge({ E: E - R * T * Math.log(c['H+'] / 1000) / F, vs: { ...SHE, at: c } });
  // Compare against the same double layer referenced to SHE. A 0.25 mV uncertainty brackets the charge.
  const limits = [0.20430710 - 0.00025, 0.20430710 + 0.00025].map((v) => hydrogen(0.1 + v));
  assert.ok(ag >= Math.min(...limits) && ag <= Math.max(...limits), `Ag/AgCl charge ${ag} vs ${limits}`);
});

test('the SHE standard state remains exactly zero at every temperature', () => {
  for (const T of temperatures) {
    const c = { 'H+': 100, 'Cl-': 100 };
    const def = saltCell(T, kit.SHE);
    def.library = [kit.aqueous(Object.keys(c), { T, epsr: 0, D: { 'H+': 9e-9 } })];
    def.regions[0].c0 = c;
    def.contacts.left = kit.bath(c, { reference: kit.SHE, V: 0 });
    assert.equal(def.library[0].materials.water.species['H+'].mu0, 0, `μ°(H⁺) at ${T} K`);
    const { r } = solved(def);
    assert.equal(kit.level(r, kit.SHE, { standard: true })[0], r.phi[0]);
    near(kit.level(r, kit.SHE)[0] - r.phi[0], R * T * Math.log(0.1) / F, 1e-14, 'SHE Nernst shift at nonunit activity');
  }
});
