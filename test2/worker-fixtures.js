// Fixtures for driftlet/worker's and live()'s tests (test2/worker.test.js, test2/live.test.js): a Node
// worker_threads Worker serving src2/worker-thread.js, wrapped as a Web Worker is (postMessage,
// addEventListener('message' | 'error'), terminate), a small silicon diode, and a platinum electrode
// in Fe³⁺/Fe²⁺ (test2/api-migration.test.js's).
import { Worker } from 'node:worker_threads';
import { semiconductor, ohmic, units, aqueous, metal, bath } from '../src2/kit.js';

export const nodeWorker = () => {
  const w = new Worker(new URL('./fixtures/live-worker.js', import.meta.url));
  return {
    addEventListener: (type, fn) => w.on(type, type === 'message' ? (data) => fn({ data }) : fn),
    postMessage: (m) => w.postMessage(m),
    terminate: () => w.terminate(),
  };
};
export const diode = (V = 0) => ({
  version: 2, T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(2), hmax: units.nm(50) },
});
// (E° of Fe³⁺/Fe²⁺ against the bath's Cl⁻ electrode near 0.54 V)
export const electrode = () => ({
  version: 2, T: 298.15, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
  interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 20e-9, hmax: 5e-6 },
});
