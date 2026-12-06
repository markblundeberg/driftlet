// A stack of n Li cells in series (demos/stack.html's), started cold: each electrode a face on a metal
// held on a two-phase plateau, graphite's LiC₁₂/LiC₆ at 0.09 V and LiFePO₄'s FePO₄/LiFePO₄ at 3.43 V
// against lithium, and the plate between two cells one metal region with a reaction on each face, each
// cell's 1 M LiPF₆ sealed between its metals. The plate floats: no contact holds its level, and the two
// faces' equilibria with the electrolytes either side fix it, as a bipolar electrode's are, at k·OCV
// above the − end for plate k. At open circuit every face is at zero affinity and the stack's voltage
// is n·OCV, exactly; driven at a current, identical cells in series add to n times one cell's voltage.
//
// Before dec6-fixes, two cells or more refused cold at I = 0 (n = 2: Newton stalled at the first
// electrolyte's φ row, residual 4.7e50; n = 3: the first factor singular), and held at n·OCV they
// converged in 133 (n = 2) and 200 (n = 3) iterations. Two faults, both in the cold start (start.js):
// tier 2 put each electrolyte's φ̂ at the anchors' mean, 0, knowing no level there, and tier 3 then
// chained Li⁺ up ~130 RT a cell through the plates, so cell 2's Li⁺ started at e^126 of its c_ref (3a
// now revisits a box tier 2 placed blind); and the + end, held at a current, started at the − end's
// voltage, its LiFePO₄ face 130·n RT from equilibrium, a Butler–Volmer rate e^{65n} of its exchange
// current (floatingVoltages now takes it from the faces' chain).
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { ohmic, metal } from '../src2/kit.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY;
const c = 1000, tplus = 0.38, Dsalt = 3e-10;
const DLi = Dsalt / (2 * (1 - tplus)), DPF6 = (DLi * (1 - tplus)) / tplus;
const E = { anode: 0.09, cathode: 3.43 }, OCV = E.cathode - E.anode;
const L = 100e-6, foil = 20e-6, i0 = 100;
const library = [
  { species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'PF6-', z: -1, cRef: 1000 }], materials: { electrolyte: { epsr: 0, species: { 'Li+': { D: DLi, mu0: 0 }, 'PF6-': { D: DPF6, mu0: 0 } } } } },
  metal('Cu', { material: 'copper' }), metal('Al', { material: 'aluminium' }), metal('Al', { material: 'Cu-Al foil' }),
];
const graphite = { phi: 'uncharged', reactions: [{ equation: 'Li+ + e- + LiC12 = 2 LiC6', fixed: { LiC12: 0, LiC6: (-E.anode * FARADAY) / 2 }, k0: i0 / FARADAY }] };
const lfp = { phi: 'uncharged', reactions: [{ equation: 'Li+ + e- + FePO4 = LiFePO4', fixed: { FePO4: 0, LiFePO4: -E.cathode * FARADAY }, k0: i0 / FARADAY }] };
const metalOf = (k, n) => (k === 0 ? 'copper' : k === n ? 'aluminium' : `plate ${k}`);
function stack(n) {
  const regions = [{ name: 'copper', material: 'copper', length: foil }], interfaces = {};
  for (let k = 1; k <= n; k++) {
    regions.push({ name: `electrolyte ${k}`, material: 'electrolyte', length: L, c0: { 'Li+': c, 'PF6-': c } }, { name: metalOf(k, n), material: k === n ? 'aluminium' : 'Cu-Al foil', length: foil });
    interfaces[`${metalOf(k - 1, n)}|electrolyte ${k}`] = graphite;
    interfaces[`electrolyte ${k}|${metalOf(k, n)}`] = lfp;
  }
  return {
    T, library, regions, interfaces,
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: n * OCV }) },
    grid: { hmin: 0.2e-6, hmax: 4e-6, ratio: 1.15 },
  };
}
const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const volts = (r) => r.terminals.right.V - r.terminals.left.V;
// a metal region's Fermi level, −μ̄_e/F (V), at its middle node
const fermi = (r, names, name) => { const k = names.indexOf(name), g = r.region.findIndex((q, j) => q === k && r.region[j + 1] === k); return -r.mu['e-'][g] / FARADAY; };

test('a floating stack of n Li cells solves cold at open circuit: V = n·OCV, each plate k at k·OCV, every face at rest, in a few iterations', () => {
  for (const n of [1, 2, 3, 6]) {
    const dev = compile(stack(n));
    const open = ran(dev.solve({ I: { right: 0 } }), `n ${n}, cold at I = 0`);
    assert.ok(Math.abs(volts(open) - n * OCV) <= 1e-9, `n ${n}: ${volts(open)} V against ${n * OCV}`);
    // (the bipolar plates' levels: each face at its couple's equilibrium with its own cell's salt)
    const names = stack(n).regions.map((g) => g.name), at = (name) => fermi(open, names, name);
    for (let k = 1; k < n; k++) assert.ok(Math.abs(at(`plate ${k}`) - at('copper') - k * OCV) <= 1e-9, `n ${n}: plate ${k} at ${at(`plate ${k}`) - at('copper')} V above the copper`);
    for (const [face, f] of Object.entries(open.interfaces)) assert.ok(Math.abs(f.rates[0].rate) <= 1e-12 * (i0 / FARADAY), `n ${n}, ${face}: rate ${f.rates[0].rate}`);
    // (the start was the state: base refused n ≥ 2 and took 106 iterations at n = 1)
    assert.ok(open.diagnostics.iterations <= 3, `n ${n}: ${open.diagnostics.iterations} iterations at I = 0`);
    // held at n·OCV, cold: the same state, no current (base: 6, 133 and 200 iterations for n = 1–3)
    const held = ran(dev.solve(), `n ${n}, cold held at n·OCV`);
    assert.ok(Math.abs(held.terminals.right.current) <= 1e-9, `n ${n}: ${held.terminals.right.current} A/m² at n·OCV`);
    assert.ok(held.diagnostics.iterations <= 3, `n ${n}: ${held.diagnostics.iterations} iterations held at n·OCV`);
  }
});

test('the stack driven cold at a current: identical cells in series give n times one cell\'s voltage', () => {
  // (base refused n = 3 and 6 cold at every current here: the first factor singular)
  const one = compile(stack(1));
  for (const I of [-400, 400]) {
    const V1 = volts(ran(one.solve({ I: { right: -I } }), `one cell at ${I} A/m²`));
    for (const n of [3, 6]) {
      const r = ran(compile(stack(n)).solve({ I: { right: -I } }), `n ${n} at ${I} A/m²`);
      // (to the solver's tolerance on each cell's voltage, ~1e-10 V: measured 1e-9 for n = 3 at 400)
      assert.ok(Math.abs(volts(r) - n * V1) <= 1e-8 * n, `n ${n} at ${I} A/m²: ${volts(r)} V against ${n} × ${V1}`);
      assert.ok(Math.sign(I) * (n * OCV - volts(r)) > 0.1 * n, `n ${n} at ${I} A/m²: discharging lowers V, charging raises it (${volts(r)})`);
      assert.ok(r.diagnostics.iterations <= 30, `n ${n} at ${I}: ${r.diagnostics.iterations} iterations`);
    }
  }
});

// A metal face with a double layer holds its charge as the metal's electrons' excess, a store that
// straddles the face (Ag | 50 µm of Ag⁺, Na⁺, SO₄²⁻ | Ag, bench2's echem cell 5, its faces capacitive
// and diffuse). Tier 3a, where it moves an electrolyte's φ̂ by neutrality, starts each face plane beside
// it at the same φ̂, its diffuse layer uncharged; it took the metal's straddling store for the plane's
// own species and left both planes at tier 2's 0 while the bulk moved to −27.9 RT, and Newton took 32
// iterations where from φ̂ all at 0 it took 11 (now 6). Checked against the start itself: each plane
// whose diffuse layer's edge box 3a revisited starts at that box's φ̂.
test('a metal face\'s planes follow its electrolyte\'s φ̂ when the cold start moves it by neutrality', async () => {
  const { families, hash, rng } = await import('../bench2/families.js');
  const { internalsOf } = await import('../src2/api.js');
  const { atCall } = await import('../src2/carry.js');
  const { coldStart } = await import('../src2/start.js');
  const { def, params } = families.echem(rng(hash('echem') + 5));
  def.grid = { hmin: params.L / 60, hmax: params.L / 10, ratio: 1.5 };
  def.interfaces['cell|counter'].capacitance.C = 1e-5;
  const dev = compile(def), at = atCall(internalsOf(dev).model, null, { I: { right: 0 } }), model = at.model, Lay = model.layout;
  const start = coldStart(model, model.driveSample(at.controls));
  let planes = 0;
  for (const st of Lay.stores) {
    if (!st.isotherm) continue;
    for (const x of st.inputs) for (const q of x.form.slots) {
      if (q === st.gauss || Lay.kind[q] !== 'phi') continue;
      planes++;
      assert.equal(start.u[q], start.u[st.gauss], `the plane at slot ${q} against its edge box's φ̂`);
    }
  }
  assert.ok(planes > 0, 'the device has face planes beside diffuse layers');
  // (and the bulk the start moved is the steady state's: φ̂ there −27.9 RT)
  const rest = ran(dev.solve({ I: { right: 0 } }), 'echem 5 at rest');
  assert.ok(rest.diagnostics.iterations <= 8, `${rest.diagnostics.iterations} iterations (32 before the planes followed, 11 from φ̂ all at 0)`);
});

// A floating terminal that no reaction chain reaches from the held levels: bench2's react 84, a port
// (M⁺ + e⁻ = M(s)) and a K⁺-reversible contact both held at I = 0 beside a bath held at V, M⁺ sealed
// with its c0. At I = 0 the inventories are what's conserved, so the start places M⁺ and the contact's
// K⁺ from their seeds (tier 4) and takes each floating voltage at zero affinity with them. Before, both
// started at the bath's 0 V, M⁺ chained from there 28 RT from its inventory's level, and the first
// linear solve lost every digit; the refusal said to give M⁺ a c0, which it had. Checked against the
// transient from c0 at I = 0 (advanced to 1e8 s, every relaxation done: −4.429780 V and −0.797526 V,
// measured, dec6-fixes) and against the inventory itself.
test('a floating port and contact start from the sealed inventories: react 84 solves cold at I = 0, its M⁺ total its c0\'s', async () => {
  const { families, hash, rng } = await import('../bench2/families.js');
  const made = families.react(rng(hash('react') + 84));
  const r = ran(compile(made.def).solve({ I: { right: 0 } }), 'react 84 at I = 0');
  assert.ok(Math.abs(r.terminals.right.V + 4.429780) < 2e-6 && Math.abs(r.terminals.el.V + 0.797526) < 2e-6, `V ${r.terminals.right.V}, port ${r.terminals.el.V}`);
  assert.ok(Math.abs(r.terminals.right.current) < 1e-12 && Math.abs(r.terminals.el.current) < 1e-12, 'no current');
  const total = (name) => { let q = 0; for (let g = 1; g < r.x.length; g++) q += 0.5 * (r.c[name][g] + r.c[name][g - 1]) * (r.x[g] - r.x[g - 1]); return q; };
  const c0 = made.def.regions.reduce((q, g) => q + g.c0['M+'] * g.length, 0);
  assert.ok(Math.abs(total('M+') / c0 - 1) < 1e-9, `M⁺: ${total('M+')} against c0's ${c0} mol/m²`);
});

// Where Newton fails from the floating start, steady retries from the held terminal's voltage, the start
// before it: react 34's bath contact at I = 0 started 2.8 RT from its steady V by its sealed stretch's
// inventory, and stalled; from the held bath's 0 V, 0.5 RT off, it converges, to base's V.
test('a floating start that stalls falls back to the held terminal\'s voltage: react 34 at I = 0', async () => {
  const { families, hash, rng } = await import('../bench2/families.js');
  const r = ran(compile(families.react(rng(hash('react') + 34)).def).solve({ I: { right: 0 } }), 'react 34 at I = 0');
  assert.equal(r.diagnostics.floatingStart, false);
  // (base's cold solve, 8 iterations: −0.012777781536211048 V)
  assert.ok(Math.abs(r.terminals.right.V + 0.012777781536211048) < 1e-12, `${r.terminals.right.V}`);
});

// The port's own start, read off the cold start itself: in react 63, an ordinary case, the port's V at
// zero affinity with M⁺ at its inventory's level is 0.11 V (4.3 RT) from where the solve ends, M⁺'s
// profile and the bulk reactions doing the rest (5 iterations; 38 with the port left at the bath's V,
// 0.85 V off; the family's first 100 cells, 908 iterations against 1,763 then and 1,838 on base).
test('a floating port starts at zero affinity with its sealed ion\'s inventory: react 63\'s start is 0.11 V from the steady V, not 0.85', async () => {
  const { families, hash, rng } = await import('../bench2/families.js');
  const { internalsOf } = await import('../src2/api.js');
  const { atCall } = await import('../src2/carry.js');
  const { coldStart } = await import('../src2/start.js');
  const dev = compile(families.react(rng(hash('react') + 63)).def);
  const at = atCall(internalsOf(dev).model, null, { I: { right: 0 } }), model = at.model;
  const start = coldStart(model, model.driveSample(at.controls)), t = model.terminals.findIndex((q) => q.name === 'el');
  const r = ran(dev.solve({ I: { right: 0 } }), 'react 63');
  const V0 = start.u[model.layout.terminalSlot[t]] * model.VT;
  assert.ok(Math.abs(V0 - r.terminals.el.V) < 0.2, `the port starts at ${V0} V, steady at ${r.terminals.el.V}`);
});
