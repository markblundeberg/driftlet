// The kit's trap() on 2.0 devices (1.x's test/srh.test.js, its trap() tests): a trap level that holds
// charge, its two states immobile species filled and emptied by capture, e⁻ + X⁰ = X⁻ and X⁻ + h⁺ =
// X⁰ (acceptor-like) or X⁺ + e⁻ = X⁰ and X⁰ + h⁺ = X⁺ (donor-like). In steady state it recombines at
// the srh law's rate, R = (np − n_i²)/(τ_p(n + n₁) + τ_n(p + p₁)), and its charge is in Poisson's
// equation.
//
// 2.0 differs from 1.x here: trap() returns plain data, so 1.x's c0For(doping) method is the kit's
// trapC0(t, { donors, acceptors }) (t.c0For throws, naming it), and trap() adds t.trap, the numbers
// trapC0 reads. Under light 1.x made uniform generation from a fixed photon, which waits for fixed
// participants (#44, B2): here light: { flux, alpha } at α = 1 /m is uniform over 10 µm to 1e-5, and
// the trap's own capture rates (r.bulkReactions) are checked against R_SRH(n, p) node by node,
// which needs no uniformity at all.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { semiconductor, trap, trapC0, ohmic, units } from '../src/kit.js';
import { readFileSync } from 'node:fs';
import { FARADAY, GAS_CONSTANT } from '../src/constants.js';

const V1 = JSON.parse(readFileSync(new URL('./fixtures/v126.json', import.meta.url), 'utf8')); // 1.26's answers (fixtures/v126.mjs)
const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });
const T = 300, RT = GAS_CONSTANT * T;
const Si = semiconductor('Si');
const { 'e-': el, 'h+': ho } = Si.materials.Si.species;
const ni2 = el.cRef * ho.cRef * Math.exp(-(ho.mu0 + el.mu0) / RT);
// The root of f on [lo, hi] by bisection (f changes sign there).
const root = (f, lo, hi) => {
  for (let k = 0; k < 200; k++) {
    const m = 0.5 * (lo + hi);
    if (f(lo) * f(m) <= 0) hi = m;
    else lo = m;
  }
  return 0.5 * (lo + hi);
};
// (each ohmic contact 'uncharged', the semiconductor continuing past it: the traps in its end box take
// and give charge at their capture rates, and a 'bulk' end, its neutrality in place of Gauss's law,
// then lets φ there float off V; refused beside ε > 0 since the equilibrium claim's piece. At N_t = N_D
// the store went non-convex, two directions, on 1.x's 'bulk')
const contact = (opts) => ({ ...ohmic(opts), phi: 'uncharged' });
const holding = (carriers) => ({ left: contact({ carriers, V: 0 }), right: contact({ carriers, V: 0 }) });

test("trap(): under light each capture runs at the srh law's rate, R_SRH(n, p) node by node, and the pair at the generation rate", () => {
  const ND = units.perCm3(1e15), Nt = units.perCm3(1e12), tauN = 2e-6, tauP = 1e-6, n1 = units.perCm3(1e12), G = 1e-2;
  const lit = trap(Si, { density: Nt, tauN, tauP, n1 });
  const r = compile({
    T, library: [lit.library], regions: [{ name: 'n', material: 'Si', length: 10e-6, donors: ND, c0: lit.c0 }],
    bulkReactions: lit.bulkReactions, light: { lamp: { material: 'Si', flux: G, alpha: 1 } }, contacts: holding(['e-']),
  }).solve();
  assert.ok(r.ok, r.reason);
  const [capE, capH] = r.bulkReactions.map((b) => b.rate);
  for (let g = 0; g < r.x.length; g++) {
    const n = r.c['e-'][g], p = r.c['h+'][g], R = (n * p - ni2) / (tauP * (n + n1) + tauN * (p + ni2 / n1));
    assert.ok(Math.abs(capE[g] / R - 1) < 1e-6 && Math.abs(capH[g] / R - 1) < 1e-6, `node ${g}: ${capE[g]}, ${capH[g]} vs R_SRH ${R}`);
  }
  // holes blocked at both ends, every pair recombines where it's made: R = G e^{−αx} ≈ G mid-way
  const mid = r.x.length >> 1;
  assert.ok(Math.abs(capE[mid] / G - 1) < 1e-4, `${capE[mid]} against G ${G}`);
});

test('trap(): in the dark its charge compensates the doping: acceptor-like on n-type, n = N_D − N_t n/(n + n₁); donor-like on p-type, p + X⁺ = N_A', () => {
  for (const charge of ['acceptor', 'donor']) {
    const Nd = units.perCm3(1e16), Ntd = units.perCm3(5e15), n1d = units.perCm3(1e15);
    const t = trap(Si, { density: Ntd, tauN: 1e-6, tauP: 1e-6, n1: n1d, charge });
    const dop = charge === 'acceptor' ? { donors: Nd } : { acceptors: Nd };
    const r = compile({ T, library: [t.library], regions: [{ name: 's', material: 'Si', length: 2e-6, ...dop, c0: { ...t.c0, [charge === 'acceptor' ? 'h+' : 'e-']: 1e-12 } }], bulkReactions: t.bulkReactions, contacts: holding(charge === 'acceptor' ? ['e-'] : ['h+']) }).solve();
    assert.ok(r.ok, `${charge}: ${r.reason}`);
    const g = r.x.length >> 1, ne = r.c['e-'][g], ph = r.c['h+'][g];
    if (charge === 'acceptor') {
      const want = root((x) => x + (Ntd * x) / (x + n1d) - Nd, 0, Nd);
      assert.ok(Math.abs(ne / want - 1) < 1e-6 && Math.abs(r.c['X-'][g] / ((Ntd * ne) / (ne + n1d)) - 1) < 1e-6, `acceptor: n ${ne} vs ${want}`);
    } else {
      // p + X⁺ = N_A, with X⁺ = N_t (1 − f) and f = n/(n + n₁), n = n_i²/p
      const want = root((x) => x + Ntd * (1 - ni2 / x / (ni2 / x + n1d)) - Nd, 1e-30, Nd);
      assert.ok(Math.abs(ph / want - 1) < 1e-6, `donor: p ${ph} vs ${want}`);
    }
  }
});

test("trap()'s midgap default is the material's n_i whatever its φ reference: moving μ°(e⁻) by −F and μ°(h⁺) by +F changes no current", () => {
  // n_i² = N_c N_v e^{−(μ°_e + μ°_h)/RT}, a sum that a shift of the φ reference leaves alone (with the
  // difference, 1.x's diode's SRH current moved 1.1% under a 1 V shift)
  const diode = (shift) => {
    const S = semiconductor('Si'), m = S.materials.Si.species;
    m['e-'] = { ...m['e-'], mu0: m['e-'].mu0 - shift * FARADAY };
    m['h+'] = { ...m['h+'], mu0: m['h+'].mu0 + shift * FARADAY };
    const t = trap(S, { density: units.perCm3(1e15), tauN: 1e-6, tauP: 1e-6 });
    const r = compile({
      T, library: [t.library], bulkReactions: t.bulkReactions,
      regions: [{ name: 'n', material: 'Si', length: 2e-6, donors: units.perCm3(1e17), c0: trapC0(t, { donors: units.perCm3(1e17) }) }, { name: 'p', material: 'Si', length: 2e-6, acceptors: units.perCm3(1e17), c0: trapC0(t, { acceptors: units.perCm3(1e17) }) }],
      contacts: { left: contact({ V: 0 }), right: contact({ V: 0.5 }) },
    }).solve();
    assert.ok(r.ok, r.reason);
    return r.terminals.right.current;
  };
  const [I0, I1] = [diode(0), diode(1)];
  assert.ok(Math.abs(I0) > 1e-6, `a forward current: ${I0} A/m²`);
  assert.ok(Math.abs(I1 / I0 - 1) < 1e-6, `${I0} vs ${I1} A/m²`);
});

test('trapC0(t, doping): each layer of a pn junction starts with its traps at their equilibrium filling, and solves cold', () => {
  // (Fable round 3's semiconductor review, on 1.x: from c0's half filling the kit's own recipe failed
  // cold at 0 V, the traps 6 decades from equilibrium at every node. 2.0 converges from either, so
  // the grid here is coarser than 1.x's (1.x's 1302 nodes took 2.0 28 s a solve, in the exact
  // integer echelon of the traps' 1302 per-node totals: a scaling finding, C1's report))
  const Nt = units.perCm3(1e14), D = units.perCm3(1e16);
  const t = trap(semiconductor('Si'), { density: Nt, tauN: 1e-7, tauP: 2e-7 });
  const mk = (cn, cp) => compile({
    T: 300, library: [t.library], bulkReactions: t.bulkReactions,
    regions: [{ name: 'n', material: 'Si', length: 50e-6, donors: D, c0: cn }, { name: 'p', material: 'Si', length: 50e-6, acceptors: D, c0: cp }],
    contacts: { left: contact({ V: 0 }), right: contact({ V: 0 }) }, grid: { hmin: 1e-8, hmax: 2e-6, ratio: 1.3 },
  });
  const r = mk(trapC0(t, { donors: D }), trapC0(t, { acceptors: D })).solve();
  assert.ok(r.ok && r.diagnostics.iterations < 30, `${r.reason ?? ''} ${r.diagnostics.iterations} iterations`);
  assert.ok(Math.abs(r.terminals.right.current) < 1e-12);
  // its split: the total kept, the filled fraction n/(n + n₁) at n = N_D/2 + √(N_D²/4 + n_i²) (2.0's
  // silicon is Green's, n_i 1.07e10 cm⁻³ where 1.x's was 6.7e9: the empty share 1.1e-6, not 0.7e-6);
  // and 1.x's c0For on the same piece, 1.x's silicon
  const n = trapC0(t, { donors: D }), ni = t.trap.ni, ne = D / 2 + Math.sqrt((D * D) / 4 + ni * ni);
  assert.ok(Math.abs(n.X0 + n['X-'] - Nt) < 1e-12 * Nt && Math.abs(n['X-'] / (Nt * ne / (ne + ni)) - 1) < 1e-15, JSON.stringify(n));
  const one = V1.trapSi, t2 = trap(one.Si, { density: Nt, tauN: 1e-7, tauP: 2e-7 });
  assert.deepEqual(one.opts, { density: Nt, tauN: 1e-7, tauP: 2e-7 });
  assert.deepEqual(one.c0For.map((c) => c.dop), [{ donors: D }, { acceptors: D }, {}]);
  for (const { dop, c0 } of one.c0For) assert.deepEqual(trapC0(t2, dop), c0);
  // and from the half filling, where 1.x failed cold, 2.0 reaches the same state
  const half = mk(t.c0, t.c0).solve();
  assert.ok(half.ok, half.reason);
  for (const g of [0, r.x.length >> 1, r.x.length - 1]) assert.ok(Math.abs(half.c['X-'][g] / r.c['X-'][g] - 1) < 1e-6, `node ${g}`);
});

test("trap() writes plain data, 1.x's library and reactions, and refuses what isn't a trap", () => {
  const opts = { density: units.perCm3(1e15), tauN: 1e-6, tauP: 2e-6, n1: units.perCm3(1e10), charge: 'donor', name: 'Y' };
  const t = trap(Si, opts), t1 = V1.trapDonor; // (1.x's trap(Si, opts), on 2.0's silicon)
  assert.deepEqual([t1.Si, t1.opts], [semiconductor('Si', { T: 300 }), opts]);
  assert.deepEqual(JSON.parse(JSON.stringify(t)), t);
  assert.deepEqual(t.library, t1.library);
  assert.deepEqual(t.bulkReactions, t1.bulkReactions);
  assert.deepEqual(t.c0, t1.c0);
  assert.deepEqual(t.trap, { name: 'Y', material: 'Si', empty: 'Y+', full: 'Y0', density: opts.density, n1: opts.n1, ni: Math.sqrt(ni2) });
  // (its level is 300 K's, so its silicon doesn't follow a device elsewhere)
  assert.throws(() => compile({ T: 350, library: [t.library], regions: [{ name: 's', material: 'Si', length: 1e-6, c0: t.c0 }], contacts: {} }), /materials\.Si: its data are for 300 K and the device is at 350 K/);
  kitError(() => t.c0For({ donors: 1 }), /c0For\(doping\) became the kit's trapC0\(t, \{ donors, acceptors \}\)/);
  kitError(() => trap(Si, { density: 1, tauN: 1e-6 }), /tauP must be the hole lifetime/);
  kitError(() => trap(Si, { density: 1, tauN: 1e-6, tauP: 1e-6, T: 350 }), /material 'Si' is for 300 K/);
  kitError(() => trap(Si, { density: 1, tauN: 1e-6, tauP: 1e-6, charge: 'neutral' }), /charge must be 'acceptor' \(0\/−\) or 'donor' \(\+\/0\)/);
  kitError(() => trap(t.library, { density: 1, tauN: 1e-6, tauP: 1e-6, name: 'Y' }), /already has 'Y0', a trap named 'Y'/);
  kitError(() => trap(Si, { density: 1, tauN: 1e-6, tauP: 1e-6, tau: 1 }), /trap: "tau" is not an option/);
  kitError(() => trapC0(t, { donors: -1 }), /the layer's doping/);
  kitError(() => trapC0(t1, { donors: 1 }), /t is what trap\(\) returned/);
});

// A pn junction with its traps, stepped. Each node's trap total X⁰ + X⁻ is a conserved combination of
// its own (two immobile one-row stretches), and each stretch's budget was audited tighter than
// Newton's row test admits: a capture's one-way rates are ~3e16 times its net in a neutral region, so
// its net is known no better than a level change of levelTol moves it (2e-14 RT across its
// conductance), and a jump's first step was refused there at every h (4.1e-38 of 2.6e-37 mol/m²
// against 1.7e-38, the row's own floor 6.6e-24). The trap empties at e_n + e_p ≈ 1.5e3 /s (a midgap
// level), so 20 ms relaxes it e^−29: there the stepped state is the steady state at 0.05 V.
const trapJunction = (() => {
  let made = null;
  return () => {
    if (made) return made;
    const Nt = units.perCm3(1e14), D = units.perCm3(1e16);
    const t = trap(semiconductor('Si'), { density: Nt, tauN: 1e-7, tauP: 2e-7 });
    const dev = compile({
      T: 300, library: [t.library], bulkReactions: t.bulkReactions,
      regions: [{ name: 'n', material: 'Si', length: 50e-6, donors: D, c0: trapC0(t, { donors: D }) }, { name: 'p', material: 'Si', length: 50e-6, acceptors: D, c0: trapC0(t, { acceptors: D }) }],
      contacts: { left: contact({ V: 0 }), right: contact({ V: 0 }) }, grid: { hmin: 1e-7, hmax: 1e-6, ratio: 1.2 },
    });
    const rest = dev.solve(), on = dev.solve({ V: { right: 0.05 } });
    assert.ok(rest.ok && on.ok, `${rest.reason ?? ''} ${on.reason ?? ''}`);
    // the worst node's total against N_t (readout's X⁰ + X⁻, in doubles: ~ε)
    const totals = (s) => Math.max(...s.c.X0.map((v, g) => Math.abs((v + s.c['X-'][g]) / Nt - 1)));
    const worst = (s, ref, k) => Math.max(...s.c[k].map((v, g) => Math.abs(v / ref.c[k][g] - 1)));
    return (made = { dev, rest, on, totals, worst });
  };
})();

// From rest to 20 ms in decades, each landing's totals read; the step's own conservation measure
// (each step's, the worst per call) at rounding; the end at the steady state.
function relaxes(V) {
  const { dev, rest, on, totals, worst } = trapJunction();
  let s = rest;
  for (const to of [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 2e-2]) {
    s = dev.advance({ from: s, to, V: { right: V } });
    assert.ok(s.ok, `to ${to} s: ${s.reason}`);
    assert.ok(totals(s) <= 4 * Number.EPSILON, `to ${to} s: the totals ${totals(s)} off`);
    assert.ok(s.diagnostics.conservationError <= 4 * Number.EPSILON, `to ${to} s: conservation ${s.diagnostics.conservationError}`);
  }
  const I = s.terminals.right.current, I0 = on.terminals.right.current;
  assert.ok(Math.abs(I / I0 - 1) < 1e-8, `${I} vs the steady ${I0} A/m²`);
  for (const k of ['X-', 'X0', 'e-', 'h+']) assert.ok(worst(s, on, k) < 1e-8, `${k}: ${worst(s, on, k)}`);
}

test('trap(): a pn junction with its traps steps across a jump to 0.05 V, the per-node totals kept to rounding, to its steady state', () => {
  relaxes(0.05);
});

test('trap(): a pn junction with its traps follows a ramp to 0.05 V over 1 µs as fixed 4 ns steps do, and relaxes to its steady state', () => {
  const { dev, rest, worst } = trapJunction();
  const ramp = { t: [0, 1e-6], values: [0, 0.05] };
  // at 1 µs (the displacement current, ~12 A/m²): measured 1.1e-6 apart in current, 1.2e-6 in X⁻
  const fixed = dev.advance({ from: rest, by: 1e-6, V: { right: ramp }, step: 4e-9 }), run = dev.advance({ from: rest, by: 1e-6, V: { right: ramp } });
  assert.ok(fixed.ok && run.ok, `${fixed.reason ?? ''} ${run.reason ?? ''}`);
  const I = run.terminals.right.current, If = fixed.terminals.right.current;
  assert.ok(Math.abs(I / If - 1) < 1e-4, `${I} vs fixed steps' ${If} A/m²`);
  for (const k of ['X-', 'X0']) assert.ok(worst(run, fixed, k) < 1e-4, `${k}: ${worst(run, fixed, k)}`);
  relaxes(ramp);
});

// A layer between two of the other type, with no contact of its own: a gallium arsenide p–n–p with a trap in it, its base's electrons fed only over two barriers of 1.3 eV.
// At 2.7.0 half of such stacks had no steady state found, at rest too, where the answer is known: every carrier's level flat, and each trap full as 1/(1 + n₁/n).
test('trap(): a p–n–p and an n–p–n of GaAs, base floating: at rest an equilibrium, each trap filled as its electrons say; biased, its ledgers close', () => {
  const T = 300, RT = GAS_CONSTANT * T, lib = semiconductor('GaAs'), sp = lib.materials.GaAs.species, ni = Math.sqrt(sp['e-'].cRef * sp['h+'].cRef * Math.exp(-(sp['e-'].mu0 + sp['h+'].mu0) / RT));
  const hold = { ...ohmic({ V: 0 }), phi: { type: 'pinned', zeroCharge: 'neutral' } };
  let solved = 0;
  for (const layers of [[['p', 5e17, 8e-7], ['n', 1e17, 3e-7], ['p', 5e17, 5e-7]], [['p', 5e18, 8e-7], ['n', 4e17, 1.5e-7], ['p', 3e15, 5e-7]], [['n', 1e18, 5e-7], ['p', 1e17, 2e-7], ['n', 1e16, 1e-6]]]) {
    for (const charge of ['acceptor', 'donor']) for (const [n1, density] of [[ni, 1e15], [1e3 * ni, 1e14]]) {
      const t = trap(lib, { density: units.perCm3(density), tauN: 4e-9, tauP: 4e-9, n1, charge });
      const dev = compile({ T, library: [t.library], bulkReactions: t.bulkReactions, contacts: { left: hold, right: hold },
        regions: layers.map(([type, N, length], k) => { const dope = { [type === 'n' ? 'donors' : 'acceptors']: units.perCm3(N) }; return { name: `L${k}`, material: 'GaAs', length, ...dope, c0: trapC0(t, dope) }; }) });
      const what = `${layers.map(([type, N]) => type + N).join('/')}, ${density} cm⁻³ ${charge} at ${n1 / ni} n_i`, r = dev.solve();
      assert.ok(r.ok, `${what}: ${r.reason}`);
      for (const n of ['e-', 'h+']) { const mu = r.mu[n].filter(Number.isFinite); assert.ok(Math.max(...mu) - Math.min(...mu) < 1e-6 * RT, `${what}: ${n}'s level varies by ${(Math.max(...mu) - Math.min(...mu)) / RT} RT`); }
      const { full } = t.trap;
      r.c[full].forEach((c, k) => { const f = 1 / (1 + n1 / r.c['e-'][k]); assert.ok(Math.abs(c / t.trap.density - f) < 1e-6, `${what}: at node ${k} ${c / t.trap.density} full, its electrons say ${f}`); });
      const biased = dev.solve({ V: { right: 0.3 } });
      assert.ok(biased.ok, `${what}, 0.3 V: ${biased.reason}`);
      const I = [biased.terminals.left.current, biased.terminals.right.current];
      assert.ok(Math.abs(I[0] + I[1]) <= 1e-6 * Math.abs(I[0]) + 1e-12, `${what}: ${I} A/m² in and out`);
      solved++;
    }
  }
  assert.equal(solved, 12);
});
