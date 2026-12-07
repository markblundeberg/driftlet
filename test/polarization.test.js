// polarization(r, where, V) (src/polarization.js): polarization curves at an electrode with the
// solution beside it held, the curves of an Evans diagram. 1.x's test/polarization.test.js,
// test/neon4-polarization.test.js and the polarization cases of marcus, coverage and round5-check,
// on 2.0 devices. The curves are the solver's own channels, so at the metal's actual level each rate is
// the result's to the bit; away from it each is checked against its closed form (Butler–Volmer's
// Tafel slopes, a couple's level, Marcus–Hush–Chidsey's integral, Nernst for a tethered couple) or
// against solves at each level (the steady-state curves).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, units } from '../src/index.js';
import { aqueous, metal, ohmic, bath, half, level, polarization, KitError } from '../src/kit.js';
import { mhcIntegral } from '../src/kernels/marcus.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} vs ${b}`);
const kitError = (f, re) => assert.throws(f, (e) => e instanceof KitError && re.test(e.message), `expected a KitError ${re}`);
const solved = (def, opts) => { const dev = compile(def), r = dev.solve(opts); assert.ok(r.ok, r.reason); return { dev, r }; };

// Ag | 20 µm of AgNO₃ | Ag, the right metal 50 mV up: Ag⁺ + e⁻ = Ag at both faces (k0 1e-7, slow
// enough that its draw across the diffuse layer moves a Tafel slope by under 1e-5).
const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 });
const silverCell = (alpha) => {
  const face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ ...silver, k0: 1e-7, alpha }] };
  return {
    version: 2, T, library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')],
    regions: [{ name: 'a', material: 'Ag', length: 1e-6 }, { name: 'w', material: 'water', length: 20e-6, c0: { 'Ag+': 10, 'NO3-': 10 } }, { name: 'b', material: 'Ag', length: 1e-6 }],
    interfaces: { 'a|w': face, 'w|b': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.05 }) }, grid: { hmin: 0.2e-6, hmax: 1e-6 },
  };
};

test('at a face: the solved rate at the metal\'s own level to the bit, the couple\'s level where the rate vanishes, Tafel slopes (1 − α) and α, metal on either side', () => {
  const alpha = 0.3, { r } = solved(silverCell(alpha));
  for (const [name, metalNode, edge] of [['a|w', r.region.lastIndexOf(0), r.region.indexOf(1)], ['w|b', r.region.indexOf(2), r.region.lastIndexOf(1)]]) {
    const Ve = r.V['e-'][metalNode];
    const p = polarization(r, { interface: name }, [Ve, Ve + 0.3, Ve + 0.4, Ve - 0.3, Ve - 0.4]), rx = p.reactions[0];
    assert.equal(rx.rate[0], r.interfaces[name].rates[0].rate, `${name}: the solved rate`);
    assert.equal(rx.equation, silver.equation);
    // the couple's level at the face is silver's redox level in the solution beside it
    near(rx.level, level(r, silver)[edge], 1e-12, `${name}: the couple's level`);
    // anodic (into the solution, positive) above the level; slopes per volt of the current's logarithm
    assert.ok(p.current[1] > 0 && p.current[3] < 0 && p.current[0] === rx.current[0]);
    const slope = (j, k) => Math.log(Math.abs(p.current[k] / p.current[j])) / Math.abs(p.V[k] - p.V[j]);
    near(slope(1, 2), (1 - alpha) / VT, 1e-4, `${name}: anodic Tafel slope`);
    near(slope(3, 4), alpha / VT, 1e-4, `${name}: cathodic Tafel slope`);
  }
  // the left face's current into the solution is the left terminal's current into the device
  const left = polarization(r, { interface: 'a|w' }, r.V['e-'][r.region.lastIndexOf(0)]).current[0];
  assert.ok(left < 0);
  near(left, r.terminals.left.current, 1e-9, 'the cell current');
});

// Fe²⁺ + 2e⁻ = Fe and 2H⁺ + 2e⁻ = H₂ on an iron electrode spread through 10 µm of acid (a port), its
// terminal floating (I = 0): a mixed potential. (No capacitance: its window's reactions alone.)
const ironCell = () => ({
  version: 2, T,
  library: [aqueous(['Fe2+', 'H+', 'Cl-'], { epsr: 0 }), { species: [{ name: 'e-', z: -1 }] }],
  regions: [{ name: 'film', material: 'water', length: 10e-6 }],
  ports: { iron: { region: 'film', window: [0, 10e-6], I: 0, terminal: 'e-', area: 1e3, reactions: [
    { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 1e-7, alpha: 0.5 },
    { equation: '2 H+ + 2 e- = H2', fixed: { H2: 0 }, k0: 1e-9, alpha: 0.5 },
  ] } },
  contacts: { right: bath({ 'Fe2+': 10, 'H+': 10, 'Cl-': 30 }, { reference: 'Cl-', V: 0 }) },
  grid: { hmin: 1e-6, hmax: 1e-6 },
});

test('at an electrode port: each couple\'s Butler–Volmer rate from the levels at the node, the net crossing zero at the floating metal\'s mixed potential', () => {
  const { r } = solved(ironCell());
  const E = r.terminals.iron.V, g = 4, x = r.x[g];
  const p = polarization(r, { port: 'iron', x }, [E - 0.05, E, E + 0.05]);
  // each rate against its closed form at the node: k0·Π (c/c_ref)^{(1−α)|ν|}·(e^{αa} − e^{−(1−α)a}),
  // a = −Σν μ̄/RT, the metal's electrons at −F·V
  const muE = (V) => -FARADAY * V;
  const bv = (pre, a) => pre * (Math.exp(a / 2) - Math.exp(-a / 2));
  [E - 0.05, E, E + 0.05].forEach((V, j) => {
    const aFe = (r.mu['Fe2+'][g] + 2 * muE(V) - 0) / RT, aH = (2 * r.mu['H+'][g] + 2 * muE(V) - 0) / RT;
    near(p.reactions[0].rate[j], bv(1e-7 * Math.sqrt(r.c['Fe2+'][g] / 1000), aFe), 1e-9, `iron at ${V}`);
    near(p.reactions[1].rate[j], bv(1e-9 * (r.c['H+'][g] / 1000), aH), 1e-9, `hydrogen at ${V}`);
  });
  const [fe, h2] = p.reactions;
  // iron's level below, hydrogen's above, the metal between them, its net current ~0 there (not
  // exactly: the whole window balances, each spot only nearly)
  near(fe.level, r.V['Fe2+'][g], 1e-12, "iron's level, Fe²⁺'s species voltage");
  assert.ok(fe.level < E && E < h2.level);
  assert.ok(p.current[0] < 0 && p.current[2] > 0 && Math.abs(p.current[1]) < 1e-3 * fe.current[1]);
  assert.ok(fe.current[1] > 0 && h2.current[1] < 0, 'iron dissolving, hydrogen evolving');
  // the window's net current is zero (I = 0): Σ over its nodes of what the reactions pass, per
  // electrode area times its area there, from each node's polarization at E
  const w = r.x.map((_, k) => k), total = w.reduce((t, k) => t + polarization(r, { port: 'iron', x: r.x[k] }, E).current[0] * 1e3 * (k === 0 || k === r.x.length - 1 ? 0.5e-6 : 1e-6), 0);
  assert.ok(Math.abs(total) < 1e-9 * Math.abs(fe.current[1]) * 1e3 * 10e-6, `the window's net current ${total}`);
});

// Pt | Fe³⁺/Fe²⁺ in Cl⁻ | a bath, the face beside an analytic diffuse layer, Fe³⁺ + e⁻ = Fe²⁺ by
// Butler–Volmer or Marcus–Hush–Chidsey (λ 0.5 eV): 1.x's "beside a diffuse layer" cell.
const FE = { 'Fe3+': 1, 'Fe2+': 5, 'Cl-': 13 };
const feCell = (kin, V, k0 = 1e-2) => ({
  version: 2, T, library: [aqueous(['Fe3+', 'Fe2+', 'Cl-'], { epsr: 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 20e-6, c0: { ...FE } }],
  interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0.2 }, diffuse: { epsr: 78.4 }, reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0, ...kin }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V }), right: bath(FE, { reference: 'Cl-', V: 0 }) },
  grid: { hmin: 1e-7, hmax: 2e-6 },
});

test('beside a diffuse layer, Butler–Volmer and Marcus–Hush–Chidsey: the solved (Frumkin-corrected, drawn) rate at the metal\'s own level, to the bit', () => {
  for (const V of [0.9, -0.3, 0.2]) {
    for (const kin of [{ lambda: units.eV(0.5) }, { alpha: 0.5 }]) {
      const { r } = solved(feCell(kin, V)), M = r.region.lastIndexOf(0);
      const p = polarization(r, { interface: 'Pt|water' }, r.V['e-'][M]);
      assert.equal(p.reactions[0].rate[0], r.interfaces['Pt|water'].rates[0].rate, `${kin.lambda ? 'MHC' : 'BV'} at ${V}`);
    }
  }
});

test('a Marcus–Hush–Chidsey curve bends from α = ½: its local transfer coefficient 0.4 V below the couple\'s level, against the integral', () => {
  // (k0 1e-6: slow enough that 0.4 V down its draw across the layer is ~1e-5 of the plane's activity;
  // at 1e-2 the rate there is the layer's transport limit, its local α 0.05)
  const lambda = units.eV(0.5), { r } = solved(feCell({ lambda }, 0.5, 1e-6)), M = r.region.lastIndexOf(0);
  const p0 = polarization(r, { interface: 'Pt|water' }, r.V['e-'][M]), Veq = p0.reactions[0].level;
  const p = polarization(r, { interface: 'Pt|water' }, [Veq - 0.4, Veq - 0.401]), rate = p.reactions[0].rate;
  const local = (j, k) => Math.log(Math.abs(rate[k] / rate[j])) / (Math.abs(p.V[k] - p.V[j]) / VT);
  // cathodic, the forward rate alone: ∝ I(λ, a°), a° = a − ln(c_O/c_R) the standard affinity at the
  // plane (a = (V_eq − V)/V_T), its concentrations held
  const plane = r.interfaces['Pt|water'].diffuse.right.plane, lnQ = Math.log(plane['Fe3+'] / plane['Fe2+']);
  const integral = (V) => mhcIntegral(lambda / RT, (Veq - V) / VT - lnQ).I;
  const want = Math.log(integral(p.V[1]) / integral(p.V[0])) / (0.001 / VT);
  assert.ok(local(0, 1) < 0.4, `local α ${local(0, 1)} 0.4 V down`);
  near(local(0, 1), want, 2e-3, 'the local α against the integral');
});

// --- the surface in equilibrium at each V (Neon's fourth review of 1.x's polarization, R4 3.1, 3.2)
const salt = { 'Na+': 100, 'Cl-': 100 };
const ions = (names, D) => ({
  species: names.map(([name, z]) => ({ name, z, cRef: 1000 })),
  materials: { el: { epsr: 0, species: Object.fromEntries(names.map(([name]) => [name, { D: D[name] ?? 1e-9, mu0: 0 }])) } },
});
// a Pt face in 100 mM NaCl with tethered couples Ox_k + Na⁺ + e⁻ = Red_k, the metal at V
const tethered = (V, couples) => ({
  version: 2, T, library: [ions([['Na+', 1], ['Cl-', -1]], { 'Na+': 1.33e-9, 'Cl-': 2.03e-9 }), metal('Pt')],
  regions: [{ name: 'm', material: 'Pt', length: 1e-7 }, { name: 'el', material: 'el', length: 1e-6, c0: salt }],
  interfaces: { 'm|el': {
    capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 },
    surface: Object.fromEntries(couples.flatMap(({ mu0, theta0 }, k) => [[`Ox${k}`, { capacity: 1e-5, mu0, theta0 }], [`Red${k}`, { capacity: 1e-5, mu0, theta0 }]])),
    reactions: couples.map((_, k) => ({ equation: `Ox${k} + Na+ + e- = Red${k}`, k0: 1e-2, alpha: 0.5 })),
  } },
  contacts: { left: ohmic({ carriers: ['e-'], V }), right: bath(salt, { reference: 'Cl-', V: 0 }) },
  grid: { hmin: 1e-8, hmax: 1e-7 },
});
// each couple's coverages against the closed form, nothing passing: its total kept from r, its ratio
// Nernst's, ln(θ_Red/θ_Ox) falling by (V − V₀)/V_T; and the bare fraction r's, at every V
const againstNernst = (r, Vs, n) => {
  const curve = polarization(r, { interface: 'm|el' }, Vs, { surface: 'equilibrium' });
  const f = r.interfaces['m|el'], V0 = r.V['e-'][r.region.lastIndexOf(0)];
  let worst = 0;
  Vs.forEach((V, j) => {
    for (let k = 0; k < n; k++) {
      const ox = f.theta[`Ox${k}`], red = f.theta[`Red${k}`], L = Math.log(red / ox) - (V - V0) / VT;
      worst = Math.max(worst, Math.abs(curve.theta[`Ox${k}`][j] / ((ox + red) / (1 + Math.exp(L))) - 1), Math.abs(curve.theta[`Red${k}`][j] / ((ox + red) / (1 + Math.exp(-L))) - 1));
    }
    worst = Math.max(worst, Math.abs(curve.bare[j] / f.bare - 1));
  });
  return worst;
};

// R4 3.1: a tethered couple 99.99% covered, solved at 0.1 V and swept to −0.5, threw "didn't
// converge" in 1.x (the gradient's rounding over a Hessian of 5e-5), and at 1e-15 bare the free
// direction from Gram–Schmidt let the bare fraction drift to half of the solution's. 1.x's fix, ported.
test('surface: equilibrium: a tethered couple 99.99%, 99.999999% and 99.9999999999999% covered keeps its total and follows Nernst over ±1 V', () => {
  for (const [mu0, bare] of [[0, 1e-4], [0, 1e-8], [-45 * RT, 1e-15]]) {
    const { r } = solved(tethered(0.1, [{ mu0, theta0: (1 - bare) / 2 }]));
    const worst = againstNernst(r, [-0.5, 0, 0.5, -1, 1], 1);
    assert.ok(worst < 1e-12, `bare ${bare}: ${worst.toExponential(2)} off the closed form`);
  }
});

// (solved at 0.1 V, where Newton bounds it: at 0 V its couples' common mode is known only to u/b,
// 0.05 RT, and the solve takes it resolved to that, unbounded: test/rounding-floor.test.js)
test('surface: equilibrium: two tethered couples, nearly full, keep their totals and the bare fraction over ±2 V', () => {
  const b = 2e-15, { r } = solved(tethered(0.1, [{ mu0: 0, theta0: (0.7 * (1 - b)) / 2 }, { mu0: -10e3, theta0: (0.3 * (1 - b)) / 2 }]));
  assert.ok(r.interfaces['m|el'].bare < 1e-14, `bare ${r.interfaces['m|el'].bare}`);
  const worst = againstNernst(r, [-2, -1.1, -0.3, 0.4, 1.2, 2], 2);
  assert.ok(worst < 1e-11, `${worst.toExponential(2)} off the closed form`);
});

// Volmer–Tafel hydrogen evolution in 100 mM HCl: Volmer fast (k0 1e2), Tafel slow (1e-3), listed either
// way round, the metal at V, H₂ fixed at μ 0 (1.x's device); with h2: true, H₂ a species too, a bath of
// 1 mol/m³ (1.x's round-5 A8 device)
const her = (V, order, kV = 1e2, kT = 1e-3, { h2 = false } = {}) => {
  const rxs = { volmer: { equation: 'H+ + e- = H', k0: kV, alpha: 0.5 }, tafel: { equation: '2 H = H2', k0: kT, ...(!h2 && { fixed: { H2: 0 } }) } };
  const acid = { 'H+': 100, 'Cl-': 100, ...(h2 && { H2: 1 }) };
  return {
    version: 2, T, library: [ions([['H+', 1], ['Cl-', -1], ...(h2 ? [['H2', 0]] : [])], { 'H+': 9.3e-9, 'Cl-': 2.03e-9, H2: 5e-9 }), metal('Pt')],
    regions: [{ name: 'm', material: 'Pt', length: 1e-7 }, { name: 'el', material: 'el', length: 1e-6, c0: acid }],
    interfaces: { 'm|el': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, surface: { H: { capacity: 1e-5, mu0: 0, theta0: 0.1 } }, reactions: order.map((x) => rxs[x]) } },
    contacts: { left: ohmic({ carriers: ['e-'], V }), right: bath(acid, { reference: 'Cl-', V: 0 }) },
    grid: { hmin: 1e-8, hmax: 1e-7 },
  };
};

// R4 3.2: which step was held at equilibrium went by listing order; listed [Tafel, Volmer], Tafel was
// held, θ_H stuck at ½, and the curve read 1.2e5 times the solved current, unwarned. The faster step,
// by exchange rate, is held, whichever is listed first.
test('surface: equilibrium: Volmer–Tafel holds the fast step at equilibrium whichever is listed first, at the solve\'s current', () => {
  const curves = [['volmer', 'tafel'], ['tafel', 'volmer']].map((order) => {
    const { r } = solved(her(-0.2, order));
    const c = polarization(r, { interface: 'm|el' }, [r.V['e-'][r.region.lastIndexOf(0)]], { surface: 'equilibrium' });
    const volmer = c.reactions.find((x) => x.equation === 'H+ + e- = H'), tafel = c.reactions.find((x) => x.equation === '2 H = H2');
    assert.equal(volmer.equilibrated, true, order.join());
    assert.equal(tafel.equilibrated, undefined, order.join());
    assert.ok(Number.isNaN(tafel.level), 'a chemical step has no level');
    near(c.current[0], r.terminals.left.current, 1e-4, `${order}: the current against the solve's`);
    return c;
  });
  assert.equal(curves[1].current[0], curves[0].current[0]);
  assert.equal(curves[1].theta.H[0], curves[0].theta.H[0]);
});

// What Volmer before Tafel had hidden in 1.x: a step held at equilibrium is a quasi-equilibrium only
// while it's fast for what it passes. Both at k0 1e-3, the curve read −20.8 A/m² against the solve's
// −8.0, unwarned; now refused past a tenth of its exchange rate, naming the step. Volmer fast, the
// curve from one solution against solves at each V to −0.5 V (its bare fraction 2.5% off there), and
// refused at −0.6 V, where Volmer would pass 0.42 of its exchange rate. (1.x's device, with no diffuse
// layer, was refused at −0.5 V, 0.33; 2.0's face has its Frumkin layer, H⁺ gathered at the plane.)
test('surface: equilibrium refuses a step too slow for what it passes, and says which; fast, the curve is the solves\'', () => {
  for (const V of [0.1, -0.1]) {
    const { r } = solved(her(V, ['volmer', 'tafel'], 1e-3, 1e-3, { h2: true }));
    kitError(() => polarization(r, { interface: 'm|el' }, r.V['e-'][r.region.lastIndexOf(0)], { surface: 'equilibrium' }),
      /isn't near equilibrium: H\+ \+ e- = H, held at equilibrium as the fastest step .* would pass .* times its exchange rate/);
  }
  const { r } = solved(her(-0.2, ['volmer', 'tafel'])), shift = r.V['e-'][r.region.lastIndexOf(0)] + 0.2;
  const Vs = [0, -0.2, -0.4, -0.5], curve = polarization(r, { interface: 'm|el' }, Vs.map((V) => V + shift), { surface: 'equilibrium' });
  Vs.forEach((V, j) => {
    const { r: at } = solved(her(V, ['volmer', 'tafel']));
    near(curve.bare[j], at.interfaces['m|el'].bare, 0.05, `V ${V}: the bare fraction against a solve's`);
    near(curve.current[j], at.terminals.left.current, 2e-3, `V ${V}: the current against a solve's`);
  });
  kitError(() => polarization(r, { interface: 'm|el' }, [-0.6 + shift], { surface: 'equilibrium' }), /isn't near equilibrium: H\+ \+ e- = H, .* would pass 0\.00200 mol\/\(m²·s\), 0\.42\d times its exchange rate/);
});

// An iron electrode port in NaOH (1.x's coverage.test): Fe²⁺ + 2e⁻ = Fe on the bare metal, and a
// passivating film Fe + 2OH⁻ = Fe(OH)₂ + 2e⁻ on the same sites. Dissolution climbs with V (Tafel) and
// falls once the film covers (Flade): the active–passive curve, by solves at each V and by one
// polarization curve with the film re-equilibrated.
const G = 1e-5, FILM = 10e-6;
const ironFilm = (V, { surface, reactions }) => ({
  version: 2, T, library: [aqueous(['Na+', 'OH-', 'Fe2+'], { epsr: 0 }), { species: [{ name: 'e-', z: -1 }] }],
  regions: [{ name: 'film', material: 'water', length: FILM }],
  ports: { metal: { region: 'film', window: [0, FILM], V, terminal: 'e-', area: 1e4, surface, reactions } },
  contacts: { right: bath({ 'Na+': 100, 'OH-': 102, 'Fe2+': 1 }, { reference: 'OH-', V: 0 }) },
  grid: { hmin: FILM / 20, hmax: FILM / 20 },
});

test('at a port, a metal passivating: Butler–Volmer on the bare fraction at its own level, and the steady-state curve (the film re-equilibrated) against solves, through the active–passive peak', () => {
  const adsorb = { equation: 'OH- = OHads + e-', k0: 1e-4, alpha: 0.5, bare: true };
  const { r: probe } = solved(ironFilm(0, { surface: { OHads: { mu0: 0, capacity: G } }, reactions: [adsorb] }));
  const muFe2 = probe.mu['Fe2+'][3], muOH = probe.mu['OH-'][3];
  const muFe = muFe2 - 2 * FARADAY * -0.15; // Fe²⁺ + 2e⁻ ⇌ Fe in equilibrium at V = −0.15
  const mu0 = muFe + 2 * muOH + 2 * FARADAY * 0.05; // the film half covers at 0.05 V
  const surface = { 'Fe(OH)2': { mu0, capacity: G } };
  const iron = { equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': muFe }, k0: 1e-6, alpha: 0.5, bare: true };
  const film = { equation: 'Fe(s) + 2 OH- = Fe(OH)2 + 2 e-', fixed: { 'Fe(s)': muFe }, k0: 1e-4, alpha: 0.5, bare: true };
  const Vs = [-0.05, 0, 0.05, 0.1, 0.15, 0.2, 0.25], g = 3;
  const dissolving = Vs.map((V) => {
    const { r } = solved(ironFilm(V, { surface, reactions: [iron, film] }));
    const theta = r.ports.metal.theta['Fe(OH)2'][g], pol = polarization(r, { port: 'metal', x: r.x[g] }, V);
    // the film in equilibrium with the solution beside it, θ/(1 − θ) = e^((μ_Fe + 2μ̄_OH⁻ + 2FV − μ°)/RT)
    near(theta, 1 / (1 + Math.exp(-(muFe + 2 * r.mu['OH-'][g] + 2 * FARADAY * V - mu0) / RT)), 1e-6, `V ${V}: the film's coverage`);
    // dissolution on the bare fraction: Butler–Volmer times (1 − θ)
    const a = (r.mu['Fe2+'][g] - 2 * FARADAY * V - muFe) / RT, bv = 1e-6 * Math.sqrt(r.c['Fe2+'][g] / 1000) * (Math.exp(a / 2) - Math.exp(-a / 2));
    near(pol.reactions[0].rate[0], bv * (1 - theta), 1e-9, `V ${V}: dissolution`);
    near(pol.theta['Fe(OH)2'][0], theta, 1e-12, `V ${V}: the coverage as held`);
    assert.throws(() => pol.coverage, { name: 'KitError', message: /polarization's coverage became theta/ }, "the draft's name, refused with the readouts' spelling");
    assert.ok(!Object.keys(pol).includes('coverage'));
    return pol.reactions[0].current[0];
  });
  const { r: r0 } = solved(ironFilm(0, { surface, reactions: [iron, film] }));
  const curve = polarization(r0, { port: 'metal', x: r0.x[g] }, Vs, { surface: 'equilibrium' });
  assert.ok(curve.reactions[1].equilibrated && !curve.reactions[0].equilibrated, 'the film held at equilibrium, dissolution not');
  curve.reactions[0].current.forEach((i, j) => near(i, dissolving[j], 2e-2, `V ${Vs[j]}: the steady-state curve against the solve`));
  const peak = dissolving.indexOf(Math.max(...dissolving));
  assert.ok(peak > 0 && peak < Vs.length - 1, `the peak inside: ${dissolving}`);
  assert.ok(dissolving.at(-1) < dissolving[peak] / 10, `passive: ${dissolving}`);
});

test('polarization is asked clearly: a result and a place by name; 1.x\'s form, a copy, a face with no metal and a bad V refused, naming the fix', () => {
  const { dev, r } = solved(silverCell(0.5));
  kitError(() => polarization(dev, r, { face: 0 }, 0), /polarization takes a result in 2\.0: polarization\(r, \{ interface: 'A\|B' \}/);
  kitError(() => polarization(r, { face: 0 }, 0), /a face is named in 2\.0, \{ interface: 'A\|B' \} \(1\.x's \{ face: index \}\)/);
  kitError(() => polarization(r, {}, 0), /say where/);
  kitError(() => polarization(r, { interface: 'a|b' }, 0), /no interface "a\|b" \(the device's: 'a\|w', 'w\|b'\)/);
  kitError(() => polarization(r, { port: 'x' }, 0), /no port "x" \(the device's: none\)/);
  kitError(() => polarization({ ...r }, { interface: 'a|w' }, 0), /a copy .* no longer knows its device/);
  kitError(() => polarization(r, { interface: 'a|w' }, 'up'), /V is the metal's level/);
  kitError(() => polarization(r, { interface: 'a|w' }, 0, { surface: 'steady' }), /surface must be 'held'/);
  kitError(() => polarization(r, { interface: 'a|w' }, 0, { held: true }), /"held" is not an option/);
  // a membrane between two solutions: no electrode level
  const { r: m } = solved({
    version: 2, T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })],
    regions: [{ name: 'out', material: 'water', length: 1e-6 }, { name: 'in', material: 'water', length: 1e-6 }],
    interfaces: { 'out|in': { capacitance: { C: 0.01 }, diffuse: { epsr: 78.3 }, species: { 'K+': { type: 'permeability', P: 1e-6 }, 'Cl-': 'blocked' } } },
    contacts: { left: bath({ 'K+': 5, 'Cl-': 5 }, { reference: 'phi', V: 0 }), right: bath({ 'K+': 140, 'Cl-': 140 }, { reference: 'phi', V: 0 }) },
    grid: { hmin: 20e-9, hmax: 0.2e-6 },
  });
  kitError(() => polarization(m, { interface: 'out|in' }, 0), /interfaces\['out\|in'\] has no metal on either side/);
});

// A branch's result holds points, each a state, and no profile of its own: traces refused it by name,
// while particles and polarization read r.interfaces and r.V off it and threw a raw TypeError, against
// declarations that offered BranchResult (Neon's API lock (c), 7 Dec). Now each refuses it as traces
// does, naming the route that works, and the route works; a result with no state (an impedance's) is
// refused as holding none.
test("a branch's result is refused by particles and polarization as by traces, naming the solve from one of its points; that solve reads", async () => {
  const { electrode } = await import('./worker-fixtures.js');
  const { particles, traces } = await import('../src/kit.js');
  const dev = compile(electrode());
  const rest = dev.solve();
  const br = dev.branch({ from: rest, terminal: 'left', to: 0.05, stability: false });
  assert.ok(br.ok, br.reason);
  const route = /a branch result's points are states.*dev\.solve\(\{ from: br\.points\[k\]\.state \}\)/;
  for (const call of [() => traces(br), () => particles(br), () => polarization(br, { interface: 'Pt|water' }, [0, 0.1])])
    assert.throws(call, (e) => e instanceof KitError && route.test(e.message));
  const z = dev.impedance({ from: rest, f: [1e3] });
  assert.throws(() => polarization(z, { interface: 'Pt|water' }, 0), (e) => e instanceof KitError && /an impedance result holds no state to read/.test(e.message));
  assert.throws(() => particles(z), (e) => e instanceof KitError && /an impedance result holds no state to draw/.test(e.message));
  const point = dev.solve({ from: br.points.at(-1).state });
  assert.ok(point.ok, point.reason);
  assert.equal(polarization(point, { interface: 'Pt|water' }, [0, 0.1]).current.length, 2);
  assert.ok(particles(point, { dots: 20, random: () => 0.5 }).dots);
});
