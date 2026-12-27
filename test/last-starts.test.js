// What solve() tries once its cold start, its ramp and its homotopies have all refused (steady.js lastly): Newton's
// steps in densities, the device held at its source's voltage, from its other end, and from where it does solve. Each
// is judged by a route of its own: a closed form, small warm steps from a drive that solves, or the same cell solved
// from its other end. And what it must not do: move an answer solve() already had (stress.js's fixed families hold
// that), or keep a page waiting at a setting with none.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { families, rng, hash } from '../bench/families.js';
import { photocathode, T } from './photo-fixtures.js';
import { GAS_CONSTANT } from '../src/constants.js';

const RT = GAS_CONSTANT * T;
// how far apart two results' levels are anywhere, RT
const apart = (a, b) => Object.keys(a.mu).reduce((most, n) => a.mu[n].reduce((m, v, k) => (Number.isFinite(v) ? Math.max(m, Math.abs(v - b.mu[n][k]) / RT) : m), most), 0);
const drawn = (family, k) => { const { def, plan } = families[family](rng(hash(family) + k)); return { dev: compile(def), def, side: plan.side }; };

test('a dark photocathode with no supply: a face fast enough has its electrons at hydrogen\'s level, short of it by ln(1 + a/k₀)', () => {
  // the hydrogen at the face puts electrons into a layer the p-type oxide holds empty of them, until their level is the
  // couple's, half a water's free energy above the bulk's (the counter electrode's O₂). What the oxide carries off is
  // proportional to their density there, so the shortfall is ln(1 + a/k₀): its e-fold less 1 goes as 1/k₀
  const short = (kw) => {
    const r = photocathode({ kw, kr: 1 }).solve({ light: 0 });
    assert.equal(r.ok, true, r.detail);
    const face = r.region.indexOf(2), above = r.mu['e-'][face] - r.mu['e-'].at(-1);
    return { couple: -(r.mu['e-'][face] + r.mu['H+'][face - 1]) / RT, bulk: (118565 - above) / RT };
  };
  const [slow, fast] = [1e7, 1e9].map(short);
  assert.ok(Math.abs(fast.bulk) < 1e-3, `${fast.bulk} RT short of half a water's free energy above the bulk`);
  assert.ok(Math.abs(Math.expm1(slow.couple) / Math.expm1(fast.couple) / 100 - 1) < 1e-4, `${slow.couple} and ${fast.couple} RT short of the couple's level`);
});

test('a page\'s lit photocathode, cold, at each setting it refused: the state small steps from a drive that solved lead to', () => {
  for (const [what, o, from, to] of [['no supply', {}, 0.8, 0], ['a fast catalyst', { kw: 1e4 }, 0.6, 1], ['a long lifetime', { tau: 1e-6 }, 0.6, 1]]) {
    const dev = photocathode(o), r = dev.solve({ V: { right: -to } });
    assert.equal(r.ok, true, `${what}: ${r.detail}`);
    let s = dev.solve({ V: { right: -from } });
    for (let k = 1; k <= 8 && s.ok; k++) s = dev.solve({ from: s, V: { right: -(from + ((to - from) * k) / 8) } });
    assert.equal(s.ok, true, `${what}, the walk: ${s.detail}`);
    assert.ok(apart(r, s) < 1e-7, `${what}: ${apart(r, s)} RT from the walk's`);
  }
});

test('where no start at the voltage asked solves, solve() walks there from one that does, and says from where', () => {
  // (a gap of 3.2 eV, carriers that live 10 ps: cold, it solves from 0.3 to 1.1 V alone)
  const dev = photocathode({ eg: 3.2, tau: 1e-11 }), far = dev.solve({ V: { right: -1.8 } });
  assert.equal(far.ok, true, far.detail);
  assert.ok(far.diagnostics.walk?.runs < 30 && Number.isFinite(far.diagnostics.walk.from.V.right), JSON.stringify(far.diagnostics.walk));
  let s = dev.solve({ V: { right: -1 } });
  for (let k = 1; k <= 16 && s.ok; k++) s = dev.solve({ from: s, V: { right: -(1 + 0.05 * k) } });
  assert.equal(s.ok, true, s.detail);
  assert.ok(apart(far, s) < 1e-7, `${apart(far, s)} RT from 0.05 V steps'`);
  // (and from the state given, where one is: the branch it is on)
  const near = dev.solve({ V: { right: -1 } }), on = dev.solve({ from: near, V: { right: -1.8 } });
  assert.equal(on.ok, true, on.detail);
  assert.ok(apart(on, s) < 1e-7);
  const past = dev.solve({ from: near, V: { right: -2.4 } });
  assert.equal(past.ok, true, past.detail);
  assert.ok(Math.abs(past.diagnostics.walk.from.V.right + 1) < 1e-12, JSON.stringify(past.diagnostics.walk));
});

test('a cell at open circuit solves from whichever electrode is the open one', () => {
  // a cell of two metals' own salts, e⁻ 1e34 times off its place at the far electrode where the levels are chained from the near one
  for (const k of [23, 39]) {
    const { dev, side } = drawn('echem', k), r = dev.solve({ I: { [side]: 0 } });
    assert.equal(r.ok, true, `echem ${k}: ${r.detail}`);
    const other = side === 'right' ? 'left' : 'right', s = dev.solve({ V: { [side]: 0 }, I: { [other]: 0 } });
    assert.equal(s.ok, true, `echem ${k}, ${other} open: ${s.detail}`);
    assert.ok(Math.abs(r.terminals[side].V - r.terminals[other].V + s.terminals[other].V) < 1e-9, `echem ${k}: ${r.terminals[side].V} V, and ${-s.terminals[other].V} V from the other end`);
  }
});

test('behind a resistance no steady current can pass, a terminal rests at its source\'s voltage', () => {
  // a region that blocks what its contact passes, loaded to 0 V from an open circuit at −4.47 V: nothing drops across the 1e9 Ω·m², and
  // solved behind it a current too small for any check to see leaves V a tenth of a volt off
  // (19 walks there from its open circuit, through steps whose rows all pass while a stretch doesn't balance)
  for (const k of [23, 19]) {
    const { dev, side } = drawn('react', k), r = dev.solve({ V: { [side]: 0 }, R: { [side]: 1e9 } });
    assert.equal(r.ok, true, `react ${k}: ${r.detail}`);
    assert.ok(Math.abs(r.terminals[side].V) < 1e-9, `react ${k}: ${r.terminals[side].V} V`);
  }
});

test('a setting with no steady state is refused within a bounded amount of work', () => {
  // a gate left open over an undoped film holds no charge, and the film's electrons are all the charge it faces: none is their only answer, at a level of −∞
  const end = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'uncharged' };
  const tft = compile({
    T: 300, species: [{ name: 'e-', z: -1, cRef: 46 }], materials: { film: { epsr: 0, species: { 'e-': { D: 2.6e-5, mu0: 0 } } } }, regions: [{ name: 'channel', material: 'film', length: 1e-5 }],
    contacts: { left: end, right: end }, ports: { gate: { region: 'channel', V: 0, area: 5e7, capacitance: { C: 1e-3, zeroCharge: 0.3 } } }, grid: { hmin: 1e-7, hmax: 1e-6 },
  });
  for (const [name, dev, call] of [['an open gate', tft, { I: { gate: 0 } }], ['2 V on a cell whose copper runs out', drawn('cell', 2009).dev, { V: { right: 2 } }]]) {
    const r = dev.solve(call);
    assert.equal(r.ok, false, name);
    assert.ok(r.diagnostics.iterations < 2000, `${name}: ${r.diagnostics.iterations} iterations`);
  }
});
