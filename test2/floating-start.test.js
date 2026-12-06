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

// Behind a resistance the terminal's voltage is an unknown too, and the cold start took it at its
// source's: a stack from a 0 V source put its far LiFePO₄ face n·130 RT from its couple (260 RT at
// n = 2, a residual of 1e53 at its first row), and Newton took 73–806 iterations through R = 1e-3–1e9
// Ω·m² (ramps of 4 stages from n = 2). Now it starts at its open circuit (floatingVoltages, the faces'
// chain), the large-R end, every face at zero affinity, and takes 0–38. Checked against the circuit:
// V = V_source − I·R exactly, the same stack driven cold at the current it found gives the same V,
// and at R = 1e9 Ω·m² (8 nA/m²) V is n·OCV.
test('the stack behind a resistance solves cold from its open circuit: V on the load line, the same as at the current it found', () => {
  for (const n of [2, 3]) {
    const dev = compile(stack(n));
    for (const R of [1e-3, 1, 1e3, 1e9]) {
      const r = ran(dev.solve({ V: { right: 0 }, R: { right: R } }), `n ${n} behind ${R} Ω·m²`);
      const I = r.terminals.right.current, V = volts(r);
      assert.ok(Math.abs(V - (0 - I * R)) <= 1e-9 * Math.max(1, Math.abs(V)), `n ${n}, R ${R}: V ${V} against the source less I·R, ${-I * R}`);
      const atI = ran(dev.solve({ I: { right: I } }), `n ${n} at ${I} A/m²`);
      assert.ok(Math.abs(volts(atI) - V) <= 1e-8 * n, `n ${n}, R ${R}: ${V} V behind R, ${volts(atI)} V at its current`);
      if (R === 1e9) assert.ok(Math.abs(V - n * OCV) <= 1e-6, `n ${n}: ${V} V against n·OCV ${n * OCV}`);
      // (measured 0–3 for R ≥ 1, 25 and 38 at 1e-3; base 196–806)
      assert.ok(r.diagnostics.iterations <= (R >= 1 ? 4 : 45), `n ${n}, R ${R}: ${r.diagnostics.iterations} iterations`);
    }
  }
});

// bistable's mercury electrode (test2/bistable-fixtures.js, peroxodisulfate reduced at a mercury drop
// in its stagnant layer) behind a series resistance, cold: base refused every source voltage (worst
// row φ at the face's plane, residual 1e-6, or "stopped making progress", 9.9e10 times its tolerance),
// where 1.x converged by its continuation, held at the source, then behind R. Now the electrode starts
// at its couple's open circuit. Checked against that continuation and against a jump from the
// definition's own state (both warm, the same answer to 1e-9); the values are bistable-src2's 1.x
// comparison's (7.543 against 1.x's 7.545 A/m² at 0.3 V, 0.262 at −1.5 V).
test('bistable\'s electrode behind a resistance solves cold, as 1.x\'s continuation through the held source does', async () => {
  const { electrode } = await import('./bistable-fixtures.js');
  const dev = electrode(), base = ran(dev.solve({}), 'the definition\'s drive');
  for (const [U, R, expected] of [[0.3, 0.1, 7.543], [-1.5, 0.1, 0.2622], [-0.8, 0.05, 0.1130]]) {
    const cold = ran(dev.solve({ V: { left: U }, R: { left: R } }), `cold at ${U} V behind ${R} Ω·m²`);
    const held = ran(dev.solve({ from: base, V: { left: U }, R: { left: 0 } }), `held at ${U} V`);
    const via = ran(dev.solve({ from: held, V: { left: U }, R: { left: R } }), `${U} V, then behind ${R}`);
    const i = (r) => -r.terminals.left.current;
    assert.ok(Math.abs(i(cold) - i(via)) <= 1e-9 * Math.abs(i(via)), `(${U}, ${R}): cold ${i(cold)}, via the held source ${i(via)} A/m²`);
    assert.ok(Math.abs(i(cold) / expected - 1) < 1e-3, `(${U}, ${R}): ${i(cold)} A/m² against ${expected}`);
    assert.ok(cold.diagnostics.iterations <= 25, `(${U}, ${R}): ${cold.diagnostics.iterations} iterations (13–20 measured)`);
  }
});

// A port held at I = 0 beside a sealed bath behind R (bench2's react 25: the bath passes no current, so
// it sits at its source): the bath finds no open-circuit voltage of its own, keeps its source's, and the
// pass that reads the port's runs again with the bath's levels in it. Read in one pass with the bath's
// levels left out, the port started at 0.60 V against its −0.857, and took 46 iterations (base, whose
// start never floated a terminal behind R, took 5, as now).
test('a terminal behind R that finds no open circuit keeps its source, and the others\' voltages are read with its levels: react 25', async () => {
  const { families, hash, rng } = await import('../bench2/families.js');
  const { internalsOf } = await import('../src2/api.js');
  const { atCall } = await import('../src2/carry.js');
  const { coldStart } = await import('../src2/start.js');
  const dev = compile(families.react(rng(hash('react') + 25)).def), controls = { V: { left: 0 }, R: { left: 1 } };
  const at = atCall(internalsOf(dev).model, null, controls), model = at.model, slot = (name) => model.layout.terminalSlot[model.terminals.findIndex((q) => q.name === name)];
  const start = coldStart(model, model.driveSample(at.controls));
  const r = ran(dev.solve(controls), 'react 25 behind R');
  assert.equal(start.u[slot('left')], 0, 'the bath starts at its source');
  assert.ok(Math.abs(start.u[slot('el')] * model.VT - r.terminals.el.V) < 0.01, `the port starts at ${start.u[slot('el')] * model.VT} V, steady at ${r.terminals.el.V}`);
  assert.ok(Math.abs(r.terminals.left.V) < 1e-12 && r.diagnostics.iterations <= 8, `V ${r.terminals.left.V}, ${r.diagnostics.iterations} iterations`);
});

// Where both contacts feed a carrier (bench2's semi 10, a p-type bar between a capacitive and an ohmic
// contact), the pass that reads a floating voltage takes no level from that terminal's own holds: from
// them, tier 1's interpolation put the contact link's zero affinity 2 mV from the source (−1.4576 V
// against −1.4596), a start no different, from which Newton failed and ran again (208 iterations to
// 408; the family behind 1 Ω·m², 1,210 to 1,705). Without them its links read the other contact's
// levels, its open circuit: −0.00018 V is where it ends, behind 1 Ω·m² at 1.46 A/m² (the family now
// takes 639).
test('a floating voltage isn\'t read back from the terminal\'s own holds: semi 10 behind R starts at its open circuit, not 2 mV off its source', async () => {
  const { families, hash, rng } = await import('../bench2/families.js');
  const { internalsOf } = await import('../src2/api.js');
  const { atCall } = await import('../src2/carry.js');
  const { coldStart } = await import('../src2/start.js');
  const made = families.semi(rng(hash('semi') + 10)), controls = { V: { right: made.plan.V }, R: { right: 1 } };
  const dev = compile(made.def), at = atCall(internalsOf(dev).model, null, controls), model = at.model;
  const start = coldStart(model, model.driveSample(at.controls)), V0 = start.u[model.layout.terminalSlot[1]] * model.VT;
  const r = ran(dev.solve(controls), 'semi 10 behind 1 Ω·m²');
  assert.ok(Math.abs(V0 - r.terminals.right.V) < 1e-3, `starts at ${V0} V, ends at ${r.terminals.right.V} (the source ${made.plan.V})`);
  assert.ok(r.diagnostics.iterations <= 30, `${r.diagnostics.iterations} iterations (208 from the source, 408 from 2 mV off it)`);
});

// Behind R, a level a reaction gives first and a sealed inventory's last: bench2's echem 14 (Ag⁺ between
// two silver faces, the right behind R) read its metal's sealed electrons first, at its source (0.08 V),
// and refused as base did; its face's couple, at zero affinity, says 3.61 V, its open circuit, where it
// ends behind 1 and 1e3 Ω·m², at the current the same cell held at that V passes.
test('behind R a reaction\'s open circuit comes before a sealed inventory\'s: echem 14 solves cold behind R', async () => {
  const { families, hash, rng } = await import('../bench2/families.js');
  const made = families.echem(rng(hash('echem') + 14)), dev = compile(made.def), Vs = made.plan.V;
  for (const R of [1, 1e3]) {
    const r = ran(dev.solve({ V: { right: Vs }, R: { right: R } }), `echem 14 behind ${R} Ω·m²`);
    const I = r.terminals.right.current, V = r.terminals.right.V;
    assert.ok(Math.abs(V - (Vs - I * R)) <= 1e-9, `R ${R}: V ${V} against ${Vs - I * R}`);
    const held = ran(dev.solve({ V: { right: V } }), `held at ${V} V`);
    assert.ok(Math.abs(held.terminals.right.current - I) <= 1e-6 * Math.abs(I), `R ${R}: ${I} A/m² behind R, ${held.terminals.right.current} held at its V`);
    assert.ok(r.diagnostics.iterations <= 10, `R ${R}: ${r.diagnostics.iterations} iterations`);
  }
});

// An insertion host's collector held at I = 0, cold (dec5-fixes' finding): Li⁰ on a lattice of cMax
// sites (Frumkin g = 0, an ideal lattice gas) at c0 = x0·cMax, Li⁺ in through a port's Li⁺ + e⁻ = Li
// at 0 V. The collector's e⁻ is joined to the sealed Li only through that reaction, which has two
// unknowns until tier 4 places Li from its c0, so the floating pass read nothing and the start took the
// port's 0 V; tier 3 then chained Li from e⁻ there, the host full (θ ≈ 1 against 3%; the law's
// residual cMax·L·(1 − x0) = 0.0388 mol/m², the stall's), and Newton stalled at iteration 7. The pass
// now chains once more after the inventories. The answer is the lattice gas's own:
// E = −(μ° + RT ln(x0/(1 − x0)))/F against the port, 3.12915 V.
test('an insertion host solves cold at open circuit: its collector at the lattice gas\'s E(x0), its Li its c0', () => {
  const T = 298.15, RT = GAS_CONSTANT * T, cMax = 20000, L = 2e-6, mu0 = -293.3e3, x0 = 0.03, skin = 5e-9;
  const E = -(mu0 + RT * Math.log(x0 / (1 - x0))) / FARADAY;
  const dev = compile({
    T, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-15, mu0, cMax, g: 0 } } } },
    regions: [{ name: 'host', material: 'host', length: L, c0: { Li: x0 * cMax } }],
    contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
    ports: { electrolyte: { region: 'host', window: [0, skin], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } },
    grid: { hmin: 5e-9, hmax: 40e-9, ratio: 1.1 },
  });
  const r = ran(dev.solve({ I: { right: 0 } }), 'the host cold at I = 0');
  assert.ok(Math.abs(r.terminals.right.V - r.terminals.electrolyte.V - E) <= 1e-9, `${r.terminals.right.V - r.terminals.electrolyte.V} V against E(x0) ${E}`);
  for (let g = 0; g < r.x.length; g++) assert.ok(Math.abs(r.c.Li[g] / (x0 * cMax) - 1) <= 1e-9, `Li at node ${g}: ${r.c.Li[g]} against ${x0 * cMax}`);
  assert.ok(r.diagnostics.iterations <= 3, `${r.diagnostics.iterations} iterations`);
});
