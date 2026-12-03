import { test } from 'node:test';
import assert from 'node:assert/strict';
import { rng } from '../bench2/families.js';
import { compile } from '../src2/compile.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import { solution } from '../src2/readout.js';
import { solve } from '../src2/steady.js';

const T = 300, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const L = 1e-6, cRef = 100;
const equilibrium = (offset) => ({ type: 'equilibrium', offset });
const plate = (contact, zeroCharge = 'neutral') => ({ ...contact, phi: 'pinned', zeroCharge });
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} vs ${b} (tolerance ${tol})`);
const compare = (a, b) => Math.max(...a.map((x, k) => Math.abs(x - b[k])));

function salt() {
  return {
    T,
    species: [{ name: 'M', z: 1, cRef }, { name: 'X', z: -1, cRef }],
    materials: { salt: { epsr: 78, species: { M: { D: 1e-9, mu0: 0 }, X: { D: 2e-9, mu0: 0 } } } },
    regions: [{ name: 'cell', material: 'salt', length: L, c0: { M: cRef, X: cRef } }],
    grid: { hmin: L / 24, hmax: L / 24 },
  };
}

function steady(def) {
  const model = compile(def), result = solve(model, null);
  assert.ok(result.ok, result.reason);
  return { model, state: result.state, read: solution(model, result.state) };
}

// Ideal 1:1 salt: neutrality at the reference gives ψ = (offset_M + offset_X)/(2 V_T).
// The explicit plate is an independent route at bias. The physical end goes off neutrality as the
// port moves its anion level, but changing the port's definition drive never realigns the plate.
test('a port-held ion sets the end alignment at zero drive, including its offset', () => {
  for (const side of ['left', 'right']) {
    const offset = 0.036, zc = -offset / 2;
    for (const V of [0, 0.023]) {
      const def = salt();
      const opposite = side === 'left' ? 'right' : 'left';
      const end = { V: 0, terminal: 'M', species: { M: 'equilibrium' } };
      const other = { ...end, phi: 'bulk', species: { ...end.species, X: equilibrium(offset) } };
      const port = { name: 'side-feed', region: 'cell', from: side === 'left' ? 0 : 0.75 * L,
        to: side === 'left' ? 0.25 * L : L, V, terminal: 'X', species: { X: equilibrium(offset) } };
      const device = { ...def, ports: [port], contacts: { [side]: plate(end), [opposite]: other } };
      const p = steady(device), k = side === 'left' ? 0 : p.read.x.length - 1;
      near(p.model.spec.contacts[side].phi.zeroCharge, zc, 2e-15, 'computed alignment');
      near(p.read.phi[k], -zc, 2e-15, 'pinned potential');
      near(p.read.c.X[k] / p.read.c.M[k], Math.exp(-V / VT), 2e-13, 'end anion/cation ratio');
      if (V === 0) {
        near(p.read.terminals['side-feed'].current, 0, 1e-8, 'reference port current');
      } else {
        const twin = steady({ ...device, contacts: { ...device.contacts, [side]: plate(end, zc) } });
        near(compare(p.read.phi, twin.read.phi), 0, 2e-14, 'potential against the explicit plate');
        const current = twin.read.terminals['side-feed'].current;
        assert.ok(Math.abs(current) > 1, 'the port drives current at bias');
        near(p.read.terminals['side-feed'].current / current, 1, 2e-12, 'port current against the explicit plate');
      }
    }
  }
});

test('a rate-linked port sets the end alignment at its outside level if the reservoirs agree', () => {
  const def = salt(), offset = 0.036;
  const end = { V: 0, terminal: 'M', species: { M: 'equilibrium' } };
  const other = { ...end, phi: 'bulk', species: { ...end.species, X: equilibrium(offset) } };
  const ports = [{ name: 'side-feed', region: 'cell', from: 0, to: L / 2, V: 0, terminal: 'X',
    species: { X: { type: 'conductance', G: 1e9, offset } } }];
  const device = { ...def, ports, contacts: { left: plate(end), right: other } };
  const p = steady(device);
  near(p.model.spec.contacts.left.phi.zeroCharge, -offset / 2, 2e-15, 'alignment of an ion linked at a rate');
  near(p.read.terminals['side-feed'].current, 0, 1e-8, 'rate-linked port current at the reference');
  device.contacts.left.species = { ...end.species, X: equilibrium(0) };
  assert.throws(() => compile(device), /port 'side-feed' and another reservoir give 'X' different levels.*Give zeroCharge a number/);
});

test('a port with a separate capacitive plate needs an explicit end alignment', () => {
  const def = salt();
  const end = { V: 0, terminal: 'M', species: { M: 'equilibrium', X: equilibrium(0) }, phi: 'bulk' };
  const ports = [{ name: 'gate', region: 'cell', from: 0, to: L / 2, V: 0, area: 1e6, capacitance: { C: 1, zeroCharge: 0 } }];
  assert.throws(() => compile({ ...def, ports, contacts: { left: plate(end), right: end } }),
    /port 'gate' adds its own plate charge to the end box.*Give zeroCharge a number/);
});

function mixture({ open, gas = false, epsr = 78 }) {
  const def = salt(), vol = 1 / 1000;
  const cM = 80, cX = 60, cS = 1000;
  const zc = -0.019;
  def.species.push({ name: 'S', z: 0, cRef: cS });
  def.regions[0].c0 = { M: cM, X: cX, S: cS };
  def.regions[0].fixedCharge = FARADAY * (cX - cM);
  def.materials.salt = {
    epsr, species: { M: { mu0: 0 }, X: { mu0: 0 }, S: { mu0: 0 } },
    maxwellStefan: {
      closure: gas ? { total: cM + cX + cS } : { volumes: { M: 0, X: 0, S: vol } },
      D: { 'M|S': 1e-9, 'X|S': 2e-9, 'M|X': 7e-10 },
    },
  };
  const end = (V) => ({ V, terminal: 'M', phi: 'bulk', species: {
    M: equilibrium(VT * Math.log(cM / cRef) - zc),
    X: equilibrium(-VT * Math.log(cX / cRef) - zc),
    ...(open && { S: { type: 'equilibrium', mu: 0 } }),
  } });
  def.contacts = { left: end(0), right: end(0.012) };
  return { def, zc, cM, cX, cS };
}

for (const [name, setup] of [
  ['volume-open liquid', { open: true }],
  ['volume-sealed liquid', { open: false }],
  ['volume-open gas', { open: true, gas: true }],
]) {
  test(`a Maxwell–Stefan ${name} matches 'bulk' at bias and its analytic neutral composition`, () => {
    const { def, zc, cM, cX, cS } = mixture(setup);
    const b = steady(def);
    const p = steady({ ...def, contacts: { left: plate(def.contacts.left), right: plate(def.contacts.right) } });
    for (const side of ['left', 'right']) {
      const k = side === 'left' ? 0 : p.read.x.length - 1;
      near(p.model.spec.contacts[side].phi.zeroCharge, zc, 2e-15, `${side} alignment`);
      near(p.read.c.M[k], cM, 2e-10, `${side} cation`);
      near(p.read.c.X[k], cX, 2e-10, `${side} anion`);
      near(p.read.c.S[k], cS, 2e-9, `${side} solvent`);
      const current = b.read.terminals[side].current;
      assert.ok(Math.abs(current) > 1, 'the bias drives current');
      near(p.read.terminals[side].current / current, 1, 3e-11, `${side} current against bulk`);
    }
    near(compare(p.read.phi, b.read.phi), 0, 2e-12, 'potential against bulk');
  });
}

test('a neutral plate refuses an open gas whose held composition violates its closure', () => {
  const { def } = mixture({ open: true, gas: true });
  def.contacts.left = plate(def.contacts.left);
  def.contacts.left.species.S.mu = RT * Math.log(1.07);
  assert.throws(() => compile(def), /contacts\.left\.zeroCharge.*'cell'.*reservoir.*closure.*Give zeroCharge a number/);
});

test('a Maxwell–Stefan gas with only neutral species has no unique neutral alignment', () => {
  const def = salt();
  def.species.forEach((sp) => { sp.z = 0; });
  def.materials.salt = {
    epsr: 78, species: { M: { mu0: 0 }, X: { mu0: 0 } },
    maxwellStefan: { closure: { total: 200 }, D: { 'M|X': 1e-9 } },
  };
  const held = { type: 'equilibrium', mu: 0 }, end = { V: 0, species: { M: held, X: held } };
  def.contacts = { left: plate(end), right: plate(end, 0) };
  assert.throws(() => compile(def), /'cell' is a Maxwell–Stefan mixture with only neutral species.*neutrality cannot determine.*Give zeroCharge a number/);
});

test('a one-sign Maxwell–Stefan mixture needs opposite fixed charge for a finite neutral alignment', () => {
  const { def, zc, cM, cX } = mixture({ open: true });
  def.species[1].z = 1;
  for (const c of Object.values(def.contacts)) c.species.X = equilibrium(VT * Math.log(cX / cRef) - zc);
  const fixed = -FARADAY * (cM + cX);
  def.regions[0].fixedCharge = fixed;
  const b = steady(def);
  const contacts = { left: plate(def.contacts.left), right: plate(def.contacts.right) };
  const p = steady({ ...def, contacts });
  near(p.model.spec.contacts.left.phi.zeroCharge, zc, 2e-15, 'alignment with opposite fixed charge');
  near(compare(p.read.phi, b.read.phi), 0, 2e-12, 'potential against bulk');
  def.regions[0].fixedCharge = 0;
  contacts.right = plate(def.contacts.right, zc);
  assert.throws(() => compile({ ...def, contacts }),
    /'cell' is a Maxwell–Stefan mixture whose species and fixed charge all have one sign.*Give zeroCharge a number/);
});

test('a pressure-carrying Maxwell–Stefan liquid needs a diffuse layer at a pinned contact', () => {
  const { def } = mixture({ open: false, epsr: 0 });
  def.contacts.left = plate(def.contacts.left);
  assert.throws(() => compile(def), /'cell'.*Maxwell–Stefan.*closure.s pressure.*'bulk'.*diffuse layer/);
});

test('random all-held devices agree with bulk within the two steady error bounds', () => {
  for (let seed = 0; seed < 24; seed++) {
    const r = rng(seed), def = salt();
    const zs = r.pick([[1, -1], [1, -2], [2, -1, 1], [2, -1, 0]]);
    const names = zs.map((_, i) => `s${i}`);
    def.T = r.u(280, 340);
    const vt = GAS_CONSTANT * def.T / FARADAY;
    def.species = names.map((name, i) => ({ name, z: zs[i], cRef: r.log(0.5, 2) }));
    def.materials.salt.epsr = r.u(22, 85);
    def.materials.salt.species = Object.fromEntries(names.map((name) => [name, { D: r.log(-9.7, -8.7), mu0: r.u(-3e3, 3e3) }]));
    const c0 = Object.fromEntries(names.map((name, i) => [name, def.species[i].cRef * r.u(0.7, 1.3)]));
    const charge = names.reduce((sum, name, i) => sum + zs[i] * c0[name], 0);
    const length = r.log(-7.6, -6.9);
    def.regions = Array.from({ length: r.pick([1, 2, 3]) }, (_, i) => ({
      name: `layer${i}`, material: 'salt', length, c0,
      fixedCharge: -FARADAY * (charge + r.u(-0.15, 0.15)),
    }));
    const end = (V) => ({ V, terminal: names[0], phi: 'bulk', species: Object.fromEntries(names.map((name, i) => {
      const mu = def.materials.salt.species[name].mu0 + vt * FARADAY * Math.log(c0[name] / def.species[i].cRef);
      return [name, zs[i] ? equilibrium(mu / (FARADAY * zs[i])) : { type: 'equilibrium', mu }];
    })) });
    const bias = r.u(0.012, 0.036) * r.pick([-1, 1]);
    def.contacts = { left: end(0), right: end(bias) };
    def.grid = { hmin: length / 20, hmax: length / r.u(7, 12), ratio: r.u(1.05, 1.3) };
    const span = length * def.regions.length;
    if (r.chance(0.5)) def.geometry = { area: { x: [0, span], values: [r.u(0.5, 1), r.u(1, 1.5)] } };

    const b = steady(def);
    const p = steady({ ...def, contacts: { left: plate(def.contacts.left), right: plate(def.contacts.right) } });
    assert.ok(Number.isFinite(b.state.errorBound) && Number.isFinite(p.state.errorBound), `seed ${seed} must have both bounds`);
    const bound = b.state.errorBound + p.state.errorBound;
    near(compare(p.read.phi, b.read.phi), 0, vt * bound, `seed ${seed} φ`);
    for (const name of names) near(compare(p.read.mu[name], b.read.mu[name]), 0, vt * FARADAY * bound, `seed ${seed} μ of ${name}`);
    // Ideal SG at fixed reservoir levels, with no sources: the species' resistances add.
    // Each resistance is an integral of exp(zφ̂ + μ°/RT) over its segment, so its relative
    // change is bounded by expm1(|z|·bound). All charged species' currents have the same sign.
    const rel = Math.expm1(Math.max(...zs.map(Math.abs)) * bound);
    for (const side of ['left', 'right']) {
      const current = b.read.terminals[side].current;
      assert.ok(Math.abs(current) > 1, `seed ${seed} must drive current`);
      near(p.read.terminals[side].current, current, rel * Math.abs(current), `seed ${seed} ${side} current`);
    }
  }
});
