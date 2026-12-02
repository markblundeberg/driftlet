// Version-pinned stress2 draws. The generator's powers can round differently between V8 versions.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { ownerOf } from '../src2/api.js';
import { stateModel } from '../src2/carry.js';
import { checkConsistency } from './consistency.js';

const ohmic = { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } };

test('the slow GaAs decay balances its hole flux and storage', () => {
  const def = {
    T: 300,
    library: [{ species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { GaAs: { epsr: 13.1, T: 300, data: { semiconductor: 'GaAs' }, species: {
      'e-': { D: 0.021974199818470205, mu0: 0, cRef: 0.7804533615717079, band: 'conduction' },
      'h+': { D: 0.0010340799914574212, mu0: 137395.11294359344, cRef: 11.623773470216928, band: 'valence' },
    } } } }],
    regions: [
      { name: 'L0', material: 'GaAs', length: 3.209427087382262e-7, acceptors: 0.02420811524487995 },
      { name: 'L1', material: 'GaAs', length: 5.790443759269116e-6, acceptors: 0.07540656626491155 },
      { name: 'L2', material: 'GaAs', length: 5.1796706815508285e-6, donors: 0.0038633923682318 },
    ],
    contacts: {
      left: { V: 0, terminal: 'e-', species: { ...ohmic.species, 'e-': 'equilibrium' },
        capacitance: { C: 10, zeroCharge: 0.26243361576460256 } },
      right: ohmic,
    },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { GaAs: 4276742746.92867 } }],
    grid: { hmin: 8.472141487552949e-10, hmax: 3.412442956476172e-7, ratio: 1.1934104624111206 },
  };
  checkDecay(def, -0.0478377407183872, 1e-3);
});

test('the lit silicon decay resolves the Gauss correction', () => {
  const def = {
    T: 300,
    library: [{ species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si: { epsr: 11.9, T: 300, data: { semiconductor: 'Si' }, species: {
      'e-': { D: 0.0038777999679653298, mu0: 0, cRef: 47.491417321172015, band: 'conduction' },
      'h+': { D: 0.001163339990389599, mu0: 108468.81037302513, cRef: 51.476711082389244, band: 'valence' },
    } } } }],
    regions: [
      { name: 'L0', material: 'Si', length: 7.309916037950814e-6 },
      { name: 'L1', material: 'Si', length: 3.13555758967862e-7, donors: 0.3481274266950428 },
      { name: 'L2', material: 'Si', length: 6.152308382410007e-6 },
    ],
    contacts: { left: ohmic, right: ohmic },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 7.972772885383848e-8, tauP: 7.972772885383848e-8 } } }],
    light: { sun: { material: 'Si', flux: 0.004155507174260402, alpha: 104483.9948340691, to: 1.3775780179328682e-5 } },
    grid: { hmin: 6.796277798275519e-10, hmax: 5.785045163812231e-7, ratio: 1.1616218577325343 },
  };
  checkDecay(def, -0.12722316381987198, 5e-5);
});

function checkDecay(def, bias, tolerance) {
  const r = compile(def).solve({ V: { right: bias } });
  assert.ok(r.ok, r.reason);
  const { model } = ownerOf(r);
  const result = checkConsistency(stateModel(model, r.state) ?? model, r.state, { drivers: { branch: false } });
  const decay = result.checks.find(({ name }) => name === 'decay vs advance');
  assert.equal(decay?.pass, true, decay?.note);
  // Also bound the error independently of the harness's Richardson spread.
  assert.ok(Math.abs(decay.reference / decay.value - 1) < tolerance, JSON.stringify(decay));
}
