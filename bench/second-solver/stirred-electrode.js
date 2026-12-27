// Iron at a platinum electrode behind 20 µm of still water, stepped: llms.txt's template through 2.8.0, kept for pages.mjs.
import { compile, GAS_CONSTANT, FARADAY } from 'driftlet';
import { ohmic, bath, half, aqueous, metal, AgAgCl, IONS } from 'driftlet/kit';

const bulk = { 'H+': 500, 'Cl-': 535, 'Fe3+': 5, 'Fe2+': 10 }; // mM (Fe³⁺ needs acid)
const dev = compile({
  T: 298.15,
  library: [aqueous(['H+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [
    { name: 'Pt', material: 'Pt', length: 1e-6 },
    { name: 'layer', material: 'water', length: 20e-6, c0: bulk }, // the stagnant layer
  ],
  // no double layer (the textbook electrode); k0 as measured on Pt, near 5e-3 cm/s: i₀ ≈ 34 A/m² at these mM
  interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 0.05 }] } },
  contacts: {
    left: ohmic({ carriers: ['e-'], V: 0.5 }), // the working electrode's terminal: the platinum's electrons, near its rest
    right: bath(bulk, { reference: AgAgCl, V: 0 }), // the stirred bulk, read by an Ag/AgCl wire in it
  },
  grid: { hmin: 10e-9, hmax: 0.5e-6 },
});
const rest = dev.solve({ I: { left: 0 } }); // no current: the couple's Nernst potential
const VT = (GAS_CONSTANT * 298.15) / FARADAY, Erest = rest.terminals.left.V; // against the reference
const Eref = 0.2222 - VT * Math.log(0.535); // the wire against SHE: E°(AgCl/Ag) − V_T ln a(Cl⁻)
console.log(`rest ${Erest.toFixed(4)} V vs Ag/AgCl; E° + V_T ln(c₃/c₂) − E_ref = ${(0.769 + VT * Math.log(5 / 10) - Eref).toFixed(4)} V`); // => 0.5130 V vs, 0.5129 V
// A potential step to 0.5 V past rest: Fe²⁺ is depleted as at a plane, Cottrell's F·c·√(D/πt), until
// the depletion reaches the bulk, about 0.2·L²/D on (0.1 s here).
const held = dev.solve({ from: rest, V: { left: Erest } }); // the same state, its terminal now held
const step = { V: { left: Erest + 0.5 } }, cottrell = (t) => FARADAY * 10 * Math.sqrt(IONS['Fe2+'].D / (Math.PI * t));
const run = dev.advance({ from: held, by: 0.03, ...step, record: { times: [3e-3, 1e-2, 3e-2] } });
const { t, terminals } = run.trace; // row 0 is the call's start, just after the step
for (let k = 1; k < t.length; k++) console.log(`${t[k] * 1e3} ms: ${terminals.left.current[k].toFixed(1)} A/m², Cottrell ${cottrell(t[k]).toFixed(1)}`); // => 265.3 A/m², Cottrell 266.5, 145.1 A/m², Cottrell 146.0, 83.7 A/m², Cottrell 84.3
