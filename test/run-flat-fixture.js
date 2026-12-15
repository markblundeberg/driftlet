// A zinc and a copper plate in acid (a lemon battery): zinc dissolves, hydrogen forms, and nothing brings either ion back
import { aqueous, half, metal, ohmic } from '../src/kit.js';
const E = half('Zn2+ + 2 e- = Zn(s)', { 'Zn(s)': 0 }), H = half('2 H+ + 2 e- = H2', { H2: 0 });
export const lemon = (right = { ...H, k0: 0.01, alpha: 0.25 }) => ({
  T: 298.15, library: [aqueous(['H+', 'Zn2+', 'Cl-'], { epsr: 0 }), metal('Zn'), metal('Cu')],
  regions: [{ name: 'zinc', material: 'Zn', length: 1e-6 }, { name: 'juice', material: 'water', length: 5e-3, c0: { 'H+': 100, 'Zn2+': 1, 'Cl-': 102 } }, { name: 'copper', material: 'Cu', length: 1e-6 }],
  interfaces: { 'zinc|juice': { phi: 'uncharged', reactions: [{ ...E, k0: 0.01, alpha: 0.5 }] }, 'juice|copper': { phi: 'uncharged', reactions: [right] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) }, grid: { hmin: 2e-6, hmax: 1e-4 },
});
export const zinc = { ...E, k0: 0.01, alpha: 0.5 };
