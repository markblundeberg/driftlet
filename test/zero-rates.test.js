// A zero rate removes a path from the balances but leaves its place on the page.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, DefinitionError, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, check, describe, dissipation, live, metal, ohmic, polarization } from '../src/kit.js';
import { nodeWorker } from './worker-fixtures.js';

const T = 298.15, grid = { hmin: 1e-7, hmax: 1e-7 };
const ok = (r) => { assert.ok(r.ok, r.reason); return r; };
function readings(r) {
  return [r.c, r.phi, r.V, Object.values(r.terminals).map((t) => t.current)];
}
function near(r, ref) {
  const values = (s) => readings(s).flatMap((v) => Object.values(v).flat());
  const target = values(ref);
  values(r).forEach((v, j) => assert.ok(Object.is(v, target[j]) || Math.abs(v - target[j]) < 1e-8 * Math.max(1, Math.abs(v)), `entry ${j}: ${v} vs ${target[j]}`));
}
const acid = { 'H+': 100, 'Cl-': 100 };
const region = (name) => ({ name, material: 'water', length: 1e-6, c0: acid });
const water = () => aqueous(['H+', 'Cl-'], { epsr: 0 });
const held = (V) => bath(acid, { reference: 'Cl-', V });
const across = { equation: 'H+(left) = H+(right)' };
function membrane(link, reactions = []) {
  return { T, grid, library: [water()], regions: [region('a'), region('b')],
    interfaces: { 'a|b': { capacitance: { C: 0.01 }, diffuse: { epsr: 78 }, species: { 'H+': link, 'Cl-': 'blocked' }, reactions } },
    contacts: { left: held(0), right: held(0.02) } };
}

const redox = { equation: 'H+ + e- = H0', fixed: { H0: 0 }, k0: 1e-6 };
function electrode(port, reactions, surface) {
  const site = { reactions, surface };
  const def = { T, grid, library: [water(), metal('Pt')], regions: [region('w')], contacts: { right: held(0) } };
  if (port) def.ports = { p: { region: 'w', V: 0.02, terminal: 'e-', area: 1e4, ...site } };
  else {
    def.regions.unshift({ name: 'm', material: 'Pt', length: 1e-7 });
    def.contacts.left = ohmic({ carriers: ['e-'], V: 0.02 });
    def.interfaces = { 'm|w': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78 }, ...site } };
  }
  return def;
}

function compare(def, absent, path, value) {
  const dev = compile(def), off = ok(dev.solve()), ref = ok(compile(absent).solve());
  assert.deepEqual(readings(off), readings(ref));
  assert.deepEqual(off.amounts, ref.amounts);
  assert.equal(path.split('/').reduce((o, k) => o[k], dev.definition), 0);
  const on = dev.edit({ [path]: value }), back = on.edit({ [path]: 0 });
  const warm = ok(on.solve({ from: ok(on.carry(off)) }));
  assert.notEqual(warm.state.modelKey, off.state.modelKey);
  near(warm, ok(compile(on.definition).solve()));
  const again = ok(back.solve({ from: ok(back.carry(warm)) }));
  near(again, off);
  assert.equal(again.state.modelKey, off.state.modelKey);
  return off;
}

for (const type of ['conductance', 'permeability']) test(`a membrane's ${type} at zero blocks just that link`, () => {
  const field = type === 'conductance' ? 'G' : 'P';
  const r = compare(membrane({ type, [field]: 0 }), membrane('blocked'), `interfaces/a|b/species/H+/${field}`, field === 'G' ? 1 : 1e-8);
  const f = r.interfaces['a|b'];
  assert.equal(f.flux['H+'], 0);
  if (field === 'P') assert.deepEqual(f.oneWay['H+'], [0, 0]);
  assert.equal(dissipation(r).parts.find((p) => p.interface === 'a|b' && p.mechanism === 'transfer').power, 0);
});

const carrier = (vmax) => ({ ...across, saturating: { vmax, K: { 'H+': 100 } } });
const vmaxPath = 'interfaces/a|b/reactions/0/saturating/vmax';
for (const sat of [false, true]) test(`a face's ${sat ? 'vmax' : 'k0'} at zero leaves the next reaction at index 1`, () => {
  const next = { ...across, k0: 1e-6 }, first = sat ? carrier(0) : { ...across, k0: 0 };
  const def = membrane('blocked', [first, next]);
  const r = compare(def, membrane('blocked', [next]), sat ? vmaxPath : 'interfaces/a|b/reactions/0/k0', 1e-6);
  const rates = r.interfaces['a|b'].rates;
  assert.equal(rates.length, 2);
  assert.equal(rates[0].rate, 0);
  assert.ok(Math.abs(rates[1].rate) > 0);
  assert.deepEqual(dissipation(r).parts.filter((p) => p.mechanism === 'reaction').map((p) => p.power > 0), [false, true]);
  assert.deepEqual(dissipation(r).run.parts.filter((p) => p.mechanism === 'reaction').map((p) => p.energy), [0, 0]);
  assert.ok(describe(def).includes(across.equation));
  assert.match(describe(def), /switched off/);
  const report = check(r);
  assert.ok(report.items.find((it) => it.name === 'order').ok);
  const errors = report.gridErrors.interfaces['a|b'].rates;
  assert.equal(errors.length, 2);
  assert.equal(errors[0].total, 0);
});

for (const port of [false, true]) for (const surface of [false, true]) test(`a ${port ? 'port' : 'metal face'}'s ${surface ? 'surface' : 'electrode'} step at zero`, () => {
  const sites = surface ? { H: { capacity: 1e-5, mu0: 0, theta0: 0.1 } } : undefined;
  const first = surface ? { equation: '2 H = H2', fixed: { H2: 0 }, k0: 0 } : { ...redox, k0: 0 };
  const next = surface ? { equation: 'H+ + e- = H', k0: 1e-4 } : redox;
  const make = (rx) => electrode(port, rx, sites);
  const r = compare(make([first, next]), make([next]), (port ? 'ports/p' : 'interfaces/m|w') + '/reactions/0/k0', 1e-7);
  const p = polarization(r, port ? { port: 'p' } : { interface: 'm|w' }, [-0.1, 0.1], surface ? { surface: 'equilibrium' } : {});
  assert.equal(p.reactions.length, 2);
  assert.ok([...p.reactions[0].current, ...p.reactions[0].rate].every((v) => v === 0));
  assert.equal(p.reactions[1].equation, next.equation);
  if (!port) {
    assert.equal(r.interfaces['m|w'].rates[0].rate, 0);
    if (!surface) {
      const draw = r.electrodes['m|w'].draw;
      assert.deepEqual(draw.map((d) => d.reaction), [0, 1]);
      assert.ok(draw[0].theta === 0);
    }
  }
});

test('a voltage step with a reaction off gives it zero power and zero energy over the run', () => {
  const step = (reactions) => {
    const dev = compile(membrane('blocked', reactions));
    return ok(dev.advance({ from: ok(dev.solve()), V: { right: 0.021 }, by: 1e-6, promise: false }));
  };
  const active = { ...across, k0: 1e-6 }, r = step([carrier(0), active]);
  assert.deepEqual(readings(r), readings(step([active])));
  const d = dissipation(r);
  assert.equal(d.parts.find((p) => p.mechanism === 'reaction').power, 0);
  assert.equal(d.run.parts.find((p) => p.mechanism === 'reaction').energy, 0);
});

test('bulk kf off in one material, running in the other', () => {
  const def = membrane('equilibrium');
  def.materials = { other: water().materials.water };
  def.regions[1].material = 'other';
  def.interfaces['a|b'].dipole = 0;
  def.bulkReactions = [{ equation: 'H+ + Cl- = HCl', fixed: { HCl: 0 }, kf: { water: 0, other: 0.001 } }];
  const absent = structuredClone(def);
  delete absent.bulkReactions[0].kf.water;
  const r = compare(def, absent, 'bulkReactions/0/kf/water', 0.001);
  assert.equal(r.bulkReactions.length, 1);
  assert.match(describe(def), /water \(switched off\), other/);
  assert.ok(r.bulkReactions[0].rate.every((v, g) => r.region[g] === 0 ? v === 0 : Math.abs(v) > 0));
});

test('the current tends to zero linearly with G between held baths', () => {
  const current = (G) => ok(compile(membrane({ type: 'conductance', G })).solve()).terminals.left.current;
  assert.ok(Math.abs(current(0)) < 1e-14);
  for (const G of [1, 0.01, 0.0001]) assert.ok(Math.abs(current(G) / G + 0.02) < 1e-6);
});

test('live edits carry in both directions in a Worker and on the page', async () => {
  const def = membrane('blocked', [carrier(1e-6)]), here = live(def), there = live(def, { worker: nodeWorker });
  try {
    for (const vmax of [0, 1e-6]) {
      const [a, b] = await Promise.all([here, there].map((s) => s.edit({ [vmaxPath]: vmax })));
      assert.equal(a.info.start, 'carried');
      assert.equal(b.info.start, 'carried');
      assert.deepEqual(readings(ok(a.result)), readings(ok(b.result)));
      near(a.result, ok(compile(membrane('blocked', [carrier(vmax)])).solve()));
    }
  } finally { here.close(); there.close(); }
});

test('kidney cell with its pump off: each leak at Nernst, the impermeant anion conserved', () => {
  const T = 310.15, w = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
  w.species.push({ name: 'A-', z: -1, cRef: 1000 });
  w.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
  const out = { 'Na+': 145, 'K+': 5, 'Cl-': 110, 'A-': 40 }, inside = { 'Na+': 12, 'K+': 140, 'Cl-': 10, 'A-': 142 };
  const face = { capacitance: { C: 0.01 }, diffuse: { epsr: 74 },
    species: { 'K+': { type: 'permeability', P: 1e-8 }, 'Na+': { type: 'permeability', P: 0.04e-8 }, 'Cl-': { type: 'permeability', P: 0.45e-8 }, 'A-': 'blocked' },
    reactions: [{ equation: '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP', fixed: { ATP: 50e3, ADP: 0 }, saturating: { vmax: 0, K: { 'Na+': 25.8, 'K+': 1.5 } } }] };
  const def = { T, library: [w], grid: { hmin: 50e-9, hmax: 200e-9 }, regions: [{ ...region('a'), c0: out }, { ...region('b'), length: 5e-6, c0: inside }], interfaces: { 'a|b': face }, contacts: { left: bath(out, { reference: 'Cl-' }) } };
  const dev = compile(def);
  const r = ok(dev.solve());
  assert.deepEqual(ok(dev.solve({ I: { left: 0 } })).c, r.c);
  const running = dev.edit({ [vmaxPath]: 1.4e-7 });
  const warm = ok(running.solve({ from: ok(running.carry(r)) }));
  const back = running.edit({ [vmaxPath]: 0 });
  near(ok(back.solve({ from: ok(back.carry(warm)) })), r);
  face.reactions = [];
  const ref = ok(compile(def).solve());
  assert.deepEqual(readings(r), readings(ref));
  assert.deepEqual(r.amounts, ref.amounts);
  for (const [ion, z] of [['K+', 1], ['Na+', 1], ['Cl-', -1]]) {
    const E = GAS_CONSTANT * T / (z * FARADAY) * Math.log(out[ion] / r.c[ion].at(-1));
    assert.ok(Math.abs(r.phi.at(-1) - r.phi[0] - E) < 1e-9);
  }
});

test('invalid rates and a one-sided reverse stop are still refused', () => {
  for (const v of [-1, NaN, '0']) {
    const bulk = membrane('equilibrium');
    bulk.bulkReactions = [{ equation: 'H+ + Cl- = HCl', fixed: { HCl: 0 }, kf: { water: v } }];
    for (const def of [bulk, electrode(true, [{ ...redox, k0: v }]), membrane('blocked', [carrier(v)]), membrane('blocked', [{ ...across, k0: v }]), membrane({ type: 'conductance', G: v }), membrane({ type: 'permeability', P: v })]) {
      assert.throws(() => compile(def), DefinitionError);
    }
  }
  const rx = carrier(1e-6);
  rx.saturating.vmaxReverse = 0;
  assert.throws(() => compile(membrane('blocked', [rx])), /vmaxReverse/);
});

test('the last path to a bath closes: a new total, carried at the amount just sealed in', () => {
  const def = { T, grid, species: [{ name: 'S', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { S: { D: 1e-9, mu0: 0 } } } },
    regions: ['a', 'b'].map((name) => ({ name, material: 'w', length: 1e-6, c0: { S: 3 } })),
    interfaces: { 'a|b': { species: { S: { type: 'permeability', P: 1e-6 } } } },
    contacts: { left: { species: { S: { type: 'equilibrium', mu: 0 } } } } };
  const on = compile(def), open = ok(on.solve()), off = on.edit({ 'interfaces/a|b/species/S/P': 0 });
  const closed = ok(off.solve()), carried = ok(off.solve({ from: ok(off.carry(open)) }));
  def.interfaces['a|b'].species.S = 'blocked';
  const ref = ok(compile(def).solve());
  assert.deepEqual(readings(closed), readings(ref));
  assert.deepEqual(closed.amounts, ref.amounts);
  assert.ok(Math.abs(closed.c.S.at(-1) - 3) < 1e-10);
  assert.ok(Math.abs(carried.c.S.at(-1) - 1) < 1e-10);
  const back = off.edit({ 'interfaces/a|b/species/S/P': 1e-6 });
  near(ok(back.solve({ from: ok(back.carry(closed)) })), open);
});

for (const port of [false, true]) test(`a zero conductance supplies nothing at a ${port ? 'port' : 'contact'}`, () => {
  const end = { V: 0.01, species: { 'H+': { type: 'conductance', G: 0, offset: 0 }, 'Cl-': { type: 'conductance', G: port ? 1e7 : 10, offset: 0 } } };
  const def = { T, grid, library: [water()], regions: [region('w')], contacts: { left: held(0) } };
  if (port) def.ports = { p: { region: 'w', ...end } };
  else def.contacts.right = { phi: 'uncharged', ...end };
  const absent = structuredClone(def);
  delete (port ? absent.ports.p : absent.contacts.right).species['H+'];
  const r = compare(def, absent, (port ? 'ports/p' : 'contacts/right') + '/species/H+/G', port ? 1e7 : 10);
  assert.equal(r.terminals[port ? 'p' : 'right'].supply['H+'], 0);
  assert.equal(dissipation(r).parts.find((p) => p.species === 'H+' && (port ? p.port : p.contact)).power, 0);
  end.species['Cl-'].G = 0;
  for (const V of [0.01, 0.1]) assert.equal(ok(compile(def).solve({ V: { [port ? 'p' : 'right']: V } })).terminals[port ? 'p' : 'right'].current, 0);
});

for (const port of [false, true]) test(`the only path at ${port ? 'a port' : 'an uncharged metal'} switched off passes no current at any voltage, and opens again`, () => {
  // (a page's slider of a catalyst's one rate, at its end)
  const def = electrode(port, [{ ...redox, k0: 0 }]), at = port ? 'p' : 'left', path = port ? 'ports/p/reactions/0/k0' : 'interfaces/m|w/reactions/0/k0';
  if (!port) def.interfaces['m|w'] = { phi: 'uncharged', reactions: [{ ...redox, k0: 0 }] };
  const dev = compile(def), on = dev.edit({ [path]: 1e-6 });
  for (const V of [-0.2, 0, 0.02]) {
    const r = ok(dev.solve({ V: { [at]: V } }));
    assert.equal(r.terminals[at].current, 0);
    assert.equal(r.terminals[at].V, V);
    near(ok(on.solve({ from: ok(on.carry(r)), V: { [at]: V } })), ok(on.solve({ V: { [at]: V } })));
    assert.deepEqual(r.warnings.filter((w) => !w.note).map((w) => w.code), []);
  }
  const r = ok(dev.solve()), shut = ok(dev.advance({ from: ok(dev.carry(ok(on.solve()))), by: 1e-3 }));
  assert.ok(Math.abs(shut.terminals[at].current) < 1e-9 && check(r).ok);
  // (a current has nowhere to go, and its voltage nothing to set it)
  assert.throws(() => dev.solve({ I: { [at]: 0 } }), port ? /./ : /nothing sets the voltage across 'm\|w': every reaction there has a rate of 0/);
});

test('a surface that nothing makes or uses is refused still', () => {
  assert.throws(() => compile(electrode(false, [{ equation: 'H+ + e- = H', k0: 0 }, redox], { H: { capacity: 1e-5, mu0: 0 } })), /no reaction/);
});

test('vmax zero stops both directions even with an explicit reverse limit', () => {
  for (const vmaxReverse of [0, 1e-5]) {
    const rx = carrier(0);
    rx.saturating.vmaxReverse = vmaxReverse;
    const def = membrane('blocked', [rx]);
    assert.equal(ok(compile(def).solve()).interfaces['a|b'].rates[0].rate, 0);
    assert.match(describe(def), /switched off/);
  }
});

test('a two-state port keeps its affinity and has zero rate in either direction', () => {
  const { equation, fixed } = redox;
  const rx = { equation, fixed, saturating: { vmax: 0, K: { 'H+': 30 } } };
  const r = compare(electrode(true, [rx, redox]), electrode(true, [redox]), 'ports/p/reactions/0/saturating/vmax', 1e-6);
  const p = polarization(r, { port: 'p' }, [-0.1, 0.1]);
  assert.deepEqual(p.reactions[0].rate, [0, 0]);
  assert.equal(p.reactions[0].level, p.reactions[1].level);
});

test('a zero link at a Donnan face keeps the other species tied and its flux readable', () => {
  const def = membrane('blocked');
  const face = (link) => ({ species: { 'H+': link, 'Cl-': 'equilibrium' } });
  def.interfaces['a|b'] = face({ type: 'permeability', P: 0 });
  const absent = { ...def, interfaces: { 'a|b': face('blocked') } };
  const r = compare(def, absent, 'interfaces/a|b/species/H+/P', 1e-8);
  assert.equal(r.interfaces['a|b'].flux['H+'], 0);
  assert.ok(Number.isFinite(r.interfaces['a|b'].flux['Cl-']));
});
