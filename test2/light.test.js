// Light (Wave 2C): a declared external source, making its species where it is absorbed at a rate the
// light alone sets (r ≠ 0 at A = 0: a 'driven' channel, its work the light's, named). Beer–Lambert per
// volume, weighted by A(x), each node taking ∫A·G dx over its box; or a uniform rate. The second-law
// ledger (probe.js ledger) counts what it brings in at the levels of what it makes. Each closed form
// with its boundary conditions and the range it holds over beside it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { checkConsistency, checkReciprocity } from './consistency.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
// A p-type absorber, strictly neutral (ε = 0), d thick: N_c = N_v = 1 mol/m³, a gap of 20 RT (n_i² =
// e^{−20} mol²/m⁶), N_A = 1e-2 mol/m³ (p₀ = N_A to 2e-5, n₀ = n_i²/p₀ = 2.1e-7), D the same for both
// carriers, radiative recombination k(np − n_i²) with τ = 1/(k N_A) = 1 µs (L = √(Dτ) = 31.6 µm); an
// electron-selective contact on the left (e⁻ held, h⁺ blocked) and a hole-selective one on the right
// (h⁺ held, e⁻ blocked), each 'bulk'; the light uniform, or Beer–Lambert.
const NA = 1e-2, D = 1e-3, tau = 1e-6, k = 1 / (tau * NA), Ld = Math.sqrt(D * tau);
function cell({ d = 50e-6, light = [{ name: 'sun', material: 'abs', rate: 1 }], left = { V: 0 }, right = { V: 0 }, grid = { hmin: d / 400, hmax: d / 40, ratio: 1.1 }, reversed = false, order } = {}) {
  const e = { terminal: 'e-', species: { 'e-': { type: 'equilibrium' } }, phi: 'bulk' }, h = { terminal: 'h+', species: { 'h+': { type: 'equilibrium' } }, phi: 'bulk' };
  const species = [{ name: 'e-', z: -1, cRef: 1 }, { name: 'h+', z: 1, cRef: 1 }];
  return {
    T, species: order === 'reversed' ? species.reverse() : species,
    materials: { abs: { epsr: 0, species: { 'e-': { D, mu0: 0 }, 'h+': { D, mu0: 20 * RT } } } },
    regions: [{ name: 'abs', material: 'abs', length: d, fixedCharge: -F * NA, c0: { 'e-': 1e-6, 'h+': NA } }],
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { abs: k } }],
    contacts: reversed ? { left: { ...left, ...h }, right: { ...right, ...e } } : { left: { ...left, ...e }, right: { ...right, ...h } },
    light, grid,
  };
}
const ni2 = Math.exp(-20), p0 = NA / 2 + Math.sqrt((NA * NA) / 4 + ni2), n0 = ni2 / p0;
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
// a species' total amount (mol/m²) over the device, from its stores
const total = (m, sol, name) => {
  const i = m.spec.speciesIndex.get(name);
  return m.layout.stores.filter((st) => st.of === 'species' && st.id.startsWith('amount@') && st.id.endsWith(`:${i}`)).reduce((q, st) => q + sol.workspace.amount[st.index], 0);
};
// the light's channels' summed rate (mol/(m²·s), or mol/s through a cross-section)
const generated = (m, sol) => m.layout.channels.filter((c) => c.id.startsWith('light@')).reduce((q, c) => q + sol.workspace.rate[c.index] * c.scale, 0);

test('a uniformly lit absorber at open circuit: n = n₀ + Δ throughout, k(Δ(n₀ + p₀) + Δ²) = G (n₀ + Gτ in low injection), and V_oc = (RT/F)·ln[(1 + Δ/n₀)(1 + Δ/p₀)]', () => {
  // (open circuit, each contact blocking the carrier it doesn't hold: no current anywhere, so no
  // gradient, and generation balances recombination node by node, exact on any grid at any G; V_oc
  // the quasi-Fermi levels' splitting, V_h at the right less V_e at the left)
  const d = 50e-6;
  for (const G of [1, 1e3]) {
    const delta = (-(n0 + p0) + Math.sqrt((n0 + p0) ** 2 + (4 * G) / k)) / 2;
    for (const grid of [{ hmin: d / 4, hmax: d / 4 }, { hmin: d / 400, hmax: d / 40, ratio: 1.1 }]) {
      const { m, sol } = solved(cell({ light: [{ name: 'sun', material: 'abs', rate: G }], right: { I: 0 }, grid }));
      const V = sol.terminals.right.V - sol.terminals.left.V, want = VT * Math.log((1 + delta / n0) * (1 + delta / p0));
      assert.ok(Math.abs(V / want - 1) < 1e-9, `G ${G}: V_oc ${V} vs ${want}`);
      assert.ok(Math.abs(total(m, sol, 'e-') / ((n0 + delta) * d) - 1) < 1e-9, `G ${G}: n ${total(m, sol, 'e-') / d} vs ${n0 + delta}`);
      assert.ok(Math.abs(generated(m, sol) / (G * d) - 1) < 1e-12, 'all of G·d generated');
    }
    // (Δ = Gτ·N_A/(n₀ + p₀ + Δ): Gτ to (n₀ + Δ)/p₀ = 1.2e-4 here)
    if (G === 1) assert.ok(Math.abs(delta / (G * tau) - 1) < 2e-4, `n₀ + Gτ in low injection: Δ ${delta} vs Gτ ${G * tau}`);
  }
});

test('its short-circuit current, qG over the collection length L·tanh(d/L); V_oc against kT·ln(I_sc/I₀ + 1), I₀ from the dark device', () => {
  // (short circuit: the excess Δn obeys DΔn″ − Δn/τ + G = 0 with Δn(0) = 0 at the electron-selective
  // contact and Δn′(d) = 0 at the blocking one, so the electron current out at the left is
  // qGL·tanh(d/L), L = √(Dτ): in low injection, a quasi-neutral base with linear recombination. The
  // field's share of the minority current is of order n/p (2e-5 here) and Gτ/p₀ (1e-4): the
  // tolerance, 1e-3, with the grid's error below it. The dark device forward-biased at 5 mV gives
  // I₀ = I/(e^{V/V_T} − 1) = qn₀(D/L)·tanh(d/L), and by superposition V_oc = kT·ln(I_sc/I₀ + 1))
  const d = 50e-6, G = 1, Isc = F * G * Ld * Math.tanh(d / Ld), I0 = F * n0 * (D / Ld) * Math.tanh(d / Ld);
  const sc = solved(cell({ light: [{ name: 'sun', material: 'abs', rate: G }] }));
  const I = Math.abs(sc.sol.terminals.left.current);
  assert.ok(Math.abs(I / Isc - 1) < 1e-3, `I_sc ${I} vs qGL·tanh(d/L) ${Isc} A/m²`);
  const dark = solved(cell({ light: [], right: { V: 0.005 } }));
  const i0 = Math.abs(dark.sol.terminals.right.current) / Math.expm1(0.005 / VT);
  assert.ok(Math.abs(i0 / I0 - 1) < 1e-3, `I₀ ${i0} vs qn₀(D/L)tanh(d/L) ${I0}`);
  const oc = solved(cell({ light: [{ name: 'sun', material: 'abs', rate: G }], right: { I: 0 } }));
  const Voc = oc.sol.terminals.right.V - oc.sol.terminals.left.V;
  assert.ok(Math.abs(Voc - VT * Math.log(I / i0 + 1)) < 1e-3 * VT, `V_oc ${Voc} vs kT ln(I_sc/I₀ + 1) ${VT * Math.log(I / i0 + 1)}`);
});

test('Beer–Lambert: each node takes what\'s deposited in its box, so the light generates Φ(1 − e^{−αd}) on any grid; through a sphere or a cylinder, A_entry·Φ(1 − e^{−αd}), its photons conserved, both ways', () => {
  // (G = Φα·e^{−α·depth} on [from, to], toward +x or −x; its integral over each box in closed form, so
  // the total is exact however coarse the grid against 1/α)
  const d = 50e-6, Phi = 1e-3;
  for (const alpha of [1e2, 1e5, 1e7]) {
    for (const toward of ['+x', '-x']) {
      for (const grid of [{ hmin: d / 3, hmax: d / 3 }, { hmin: d / 300, hmax: d / 30, ratio: 1.2 }]) {
        const { m, sol } = solved(cell({ light: [{ name: 'sun', material: 'abs', flux: Phi, alpha, toward }], grid }));
        const want = -Phi * Math.expm1(-alpha * d);
        assert.ok(Math.abs(generated(m, sol) / want - 1) < 1e-12, `α ${alpha}, ${toward}: ${generated(m, sol)} vs ${want}`);
      }
    }
  }
  // a window [from, to] inside the device: only there
  const { m, sol } = solved(cell({ light: [{ name: 'sun', material: 'abs', flux: Phi, alpha: 1e5, from: 10e-6, to: 30e-6 }], grid: { hmin: d / 7, hmax: d / 7 } }));
  assert.ok(Math.abs(generated(m, sol) / (-Phi * Math.expm1(-1e5 * 20e-6)) - 1) < 1e-12, 'a window');
  // through a cross-section the beam spreads or converges with it, its photons conserved: Φ is per
  // area at the face it enters by, and the light makes A_entry·Φ·(1 − e^{−αd}), every photon absorbed
  // making one pair, on any grid: a sphere and a cylinder from r₀ = 1 µm, lit outward and inward
  // (G per volume times A(x) made 34.8 pairs per absorbed photon outward, 0.45 inward: the 2C
  // review's finding 4)
  for (const type of ['spherical', 'cylindrical']) {
    for (const toward of ['+x', '-x']) {
      const r0 = 1e-6, alpha = 1e5, geo = cell({ light: [{ name: 'sun', material: 'abs', flux: Phi, alpha, toward }], grid: { hmin: d / 11, hmax: d / 11 } });
      geo.geometry = { type, r0 };
      const S = solved(geo), Aat = (r) => (type === 'spherical' ? 4 * Math.PI * r * r : 2 * Math.PI * r);
      const want = Aat(toward === '+x' ? r0 : r0 + d) * -Phi * Math.expm1(-alpha * d);
      assert.ok(Math.abs(generated(S.m, S.sol) / want - 1) < 1e-12, `${type}, ${toward}: ${generated(S.m, S.sol)} pairs vs ${want} photons absorbed (mol/s)`);
    }
  }
  // a beam can't enter at a sphere's centre (A = 0 there)
  const centre = cell({ light: [{ name: 'sun', material: 'abs', flux: Phi, alpha: 1e5 }] });
  centre.geometry = { type: 'spherical', r0: 0 };
  centre.contacts.left = {};
  assert.throws(() => compile(centre), (e) => e instanceof SliceError && /cross-section is 0 .* no photons enter there/.test(e.message));
});

test('the second law\'s ledger under light: what the light brings in at the levels of what it makes = dissipation + what leaves, at short circuit, open circuit and under load', () => {
  // (at a steady state each solved balance row's rates sum to 0, so Σ s·r·A over the species channels
  // is Σ R_h·η_h over the held boxes: the identity, to rounding, at any state; at short circuit with
  // both levels at 0 nothing leaves with any free energy, so all of the input is dissipated)
  for (const [label, right] of [['short circuit', { V: 0 }], ['open circuit', { I: 0 }], ['a load', { V: 0.03 }]]) {
    const { m, s } = solved(cell({ light: [{ name: 'sun', material: 'abs', flux: 1e-4, alpha: 3e4 }], right }));
    const book = P.ledger(m, s.state);
    const input = book.input.reduce((q, e) => q + e.power, 0), out = book.out.reduce((q, e) => q + e.power, 0);
    assert.ok(Math.abs(book.residual) < 1e-12 * book.scale, `${label}: residual ${book.residual} of ${book.scale}`);
    assert.ok(input > 0 && book.dissipation > 0 && book.input[0].work === "light: light 'sun'", `${label}: ${JSON.stringify(book)}`);
    if (label === 'short circuit') assert.ok(Math.abs(out) < 1e-12 * input, `nothing leaves with free energy at short circuit: ${out}`);
    if (label === 'a load') assert.ok(out > 0, 'a cell under load delivers work');
  }
});

test('a lit cell through the probes and every driver; mirrored (lit from the other side, the stack reversed) and reordered, the same', () => {
  const lightB = [{ name: 'sun', material: 'abs', flux: 1e-4, alpha: 3e4 }];
  const def = cell({ light: lightB, right: { V: 0.02 } }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  none(P.chemicalGauge(def, [0.3, -0.3]), 'chemical gauge');
  const kinds = P.byKind(m, { samples: 4 });
  for (const [kind, v] of Object.entries(kinds)) none(v.violations, kind);
  assert.ok(P.exempt(m).some((e) => e.work.by === 'light'), 'the light named among the driven');
  const { s, sol } = solved(def);
  // (stability: its leading mode the base's slowest, Δn = 0 at the collecting contact and Δn′ = 0 at
  // the other, λ = −(1/τ_eff + D(π/2d)²) in low injection, τ_eff = 1/(k(n₀ + p₀)); the verdict
  // 'stable', by the dissipation certificate: no detailed balance under light, and no complete count)
  const st = stability(m, s.state, { modes: 2 });
  assert.equal(st.verdict, 'stable', st.reason);
  const slow = -(k * (n0 + p0) + D * (Math.PI / (2 * 50e-6)) ** 2);
  assert.ok(Math.abs(st.modes[0].lambda.re / slow - 1) < 1e-3, `slowest ${st.modes[0].lambda.re} vs ${slow}`);
  const z = impedance(m, s.state, { terminals: ['right'], omegas: [1, 1e4, 1e7] });
  assert.ok(z.ok, z.reason);
  // (a ramp: this ε = 0 cell with selective 'bulk' contacts can't take a jump, lit or dark, on
  // origin/next as here, "singular Schur complement" in the jump's projection: listed as a refusal)
  const a = advance(m, s.state, (t) => ({ V: { right: 0.02 + 0.02 * Math.min(1, t / 1e-8) } }), { t1: 1e-5, breakpoints: [1e-8] });
  assert.ok(a.ok, a.reason);
  const b = branch(m, s.state, { terminal: 'right', to: 0.08 });
  assert.ok(b.ok, b.reason);
  // the harness on two devices: under Beer–Lambert at 20 mV, and uniformly lit at a held current
  for (const dd of [def, cell({ right: { V: 0.01 } })]) {
    const mm = compile(dd), ss = solve(mm, null);
    assert.ok(ss.ok, ss.reason);
    const r = checkConsistency(mm, ss.state, { terminal: 'right' });
    assert.ok(r.ok && r.checks.every((c) => c.pass !== false), r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  }
  // mirrored: the stack reversed (holes collected on the left), lit toward −x from the right end
  const I = sol.terminals.right.current;
  const mir = solved(cell({ light: [{ ...lightB[0], toward: '-x' }], reversed: true, left: { V: 0.02 }, right: { V: 0 } }));
  assert.ok(Math.abs(mir.sol.terminals.left.current / I - 1) < 1e-9, `mirrored: ${mir.sol.terminals.left.current} vs ${I}`);
  const rev = solved(cell({ light: lightB, right: { V: 0.02 }, order: 'reversed' }));
  assert.ok(Math.abs(rev.sol.terminals.right.current / I - 1) < 1e-12, 'reordered');
  // the mesh instrument: uniform cells of d/10, d/100 and d/1000 (Beer–Lambert's total exact on each;
  // the collection the grid's own, second order: the two differences 100 apart, the finest 1e-5 off)
  const at = (h) => solved(cell({ light: lightB, right: { V: 0.02 }, grid: { hmin: h, hmax: h } })).sol.terminals.right.current;
  const Is = [at(50e-6 / 10), at(50e-6 / 100), at(50e-6 / 1000)];
  assert.ok(Math.abs(Is[2] / Is[1] - 1) < 1e-4 && Math.abs((Is[0] - Is[1]) / (Is[1] - Is[2])) > 50, `the mesh: ${Is}`);
});

test('reciprocity (arXiv:2011.04311, Eq. 9): the absorber\'s photocurrent map is the dark bias\'s δV_h − δV_e, to rounding, from either contact, and in low injection Donolato\'s collection probability cosh((d − x)/L)/cosh(d/L)', () => {
  // (test2/consistency.js checkReciprocity: route 1, each node's pair source driven alone, its
  // short-circuit current per pair; route 2, the dark device biased at a contact, the splitting of
  // the levels at that node per volt; and Eq. 8, the lit cell's own short-circuit current against
  // Σ r·F·g. Here the products' levels are one held and one solved at the contacts' nodes. Biased at
  // the hole contact, the holes' level is flat at δV̂ = 1 and the splitting u = δη̂_e + δη̂_h solves
  // Du″ − u/τ = 0 with u(0) = 1 at the electron contact and u′(d) = 0 at the blocking one: Donolato's
  // map, in a quasi-neutral base with linear recombination, the field's share of order n/p (2e-5)
  // and Gτ/p₀: read 3.1e-5 off on this grid)
  const d = 50e-6;
  for (const light of [[{ name: 'sun', material: 'abs', rate: 1e-3 }], [{ name: 'sun', material: 'abs', flux: 1e-8, alpha: 3e4 }]]) {
    const right = checkReciprocity(cell({ light }), { sample: 100 }), left = checkReciprocity(cell({ light }), { terminal: 'left', sample: 100 });
    for (const [side, r] of [['right', right], ['left', left]]) assert.ok(r.ok && r.r.length > 50, `${side}: ${r.checks.filter((c) => !c.pass).map((c) => `${c.name}: ${c.value} vs ${c.reference} (${c.error} > ${c.tol}) ${c.note ?? ''}`).join('\n')}`);
    right.r.forEach((e, j) => {
      const want = Math.cosh((d - e.x) / Ld) / Math.cosh(d / Ld);
      assert.ok(Math.abs(e.r2 - want) < 1e-4 && Math.abs(left.r[j].r2 + e.r2) < 64 * Number.EPSILON, `${e.id} at ${e.x}: r ${e.r2} vs ${want}; from the left ${left.r[j].r2}`);
    });
  }
});

test('a beam crosses other materials intact: an absorber behind a window makes Φ·A_entry·(1 − e^{−αd}), lit either way, through a sphere, and over two runs of its material one beam', () => {
  // (the absorber's light, from and to at the device's ends: its depth is the path through its own
  // material, the window (another material, no source of its own) transparent. Counted from where
  // it entered, a 20 µm window at α = 1e5 /m took e^{−2} of it: 1.344e-7 made of 9.933e-7, the rest
  // absorbed nowhere (the MS review's finding 4). Two runs of the absorber with the window between:
  // one beam, Φ(1 − e^{−α(d₁ + d₂)}) in all, the second run's share e^{−αd₁} of what the first left.
  // Through a sphere about r₀ = 10 µm the beam's photons, A_entry·Φ, enter at the entry face)
  const Phi = 1e-6, alpha = 1e5, w = 20e-6, d = 50e-6;
  const made = (m) => m.layout.channels.filter((c) => c.id.startsWith('light@')).reduce((q, c) => q + c.params[0], 0);
  const stack = (names, toward, geometry) => {
    const def = cell({ d, light: [{ name: 'sun', material: 'abs', flux: Phi, alpha, ...(toward && { toward }) }], grid: { hmin: 1e-6, hmax: 2e-6 } });
    // (ε 10 both sides, so the faces between them are pinned ones: compile alone reads the rates)
    def.materials = { abs: { ...def.materials.abs, epsr: 10 }, win: { ...def.materials.abs, epsr: 10 } };
    const len = { abs: d, abs2: 10e-6, win: w };
    def.regions = names.map((nm) => ({ ...def.regions[0], name: nm, material: nm === 'win' ? 'win' : 'abs', length: len[nm] }));
    def.interfaces = names.slice(1).map(() => ({ dipole: 0 }));
    // (and the selective contacts 'neutral': at ε > 0 a 'bulk' end beside a carrier it doesn't hold is
    // refused, the equilibrium claim's Break 1)
    for (const side of ['left', 'right']) def.contacts[side] = { ...def.contacts[side], phi: 'neutral' };
    if (geometry) def.geometry = geometry;
    return compile(def);
  };
  const want = Phi * -Math.expm1(-alpha * d);
  for (const [names, toward] of [[['win', 'abs'], undefined], [['abs', 'win'], '-x'], [['win', 'abs', 'win'], undefined], [['win', 'abs', 'win'], '-x']]) {
    const got = made(stack(names, toward));
    assert.ok(Math.abs(got / want - 1) < 1e-12, `${names.join('|')} lit ${toward ?? '+x'}: ${got} vs ${want}`);
  }
  // two runs of the absorber: one beam
  const two = stack(['abs', 'win', 'abs2']), both = Phi * -Math.expm1(-alpha * (d + 10e-6));
  assert.ok(Math.abs(made(two) / both - 1) < 1e-12, `two runs: ${made(two)} vs ${both}`);
  const second = two.layout.channels.filter((c) => c.id.startsWith('light@')).filter((c) => two.spec.grid.x[c.support[0][0]] > d + w - 1e-12).reduce((q, c) => q + c.params[0], 0);
  assert.ok(Math.abs(second / (Phi * Math.exp(-alpha * d) * -Math.expm1(-alpha * 10e-6)) - 1) < 1e-12, `the second run's share: ${second}`);
  // through a sphere, a window in front of the absorber both ways (entering at r₀ + 0, or at the far end)
  for (const [names, toward] of [[['win', 'abs'], undefined], [['abs', 'win'], '-x']]) {
    const r0 = 10e-6, m = stack(names, toward, { type: 'spherical', r0 }), entry = 4 * Math.PI * (toward ? r0 + w + d : r0) ** 2;
    assert.ok(Math.abs(made(m) / (entry * want) - 1) < 1e-12, `a sphere, ${names.join('|')}: ${made(m)} vs ${entry * want}`);
  }
});

test('light: its spelling, and what is refused by name', () => {
  const refuses = (light, pattern, extra = {}) => assert.throws(() => compile({ ...cell({ light }), ...extra }), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
  refuses([{ material: 'abs', rate: 1, makes: 'e-' }], /charge doesn't balance/);
  refuses([{ material: 'nope', rate: 1 }], /unknown material/);
  refuses([{ material: 'abs', rate: 1, flux: 1, alpha: 1 }], /not both/);
  refuses([{ material: 'abs', flux: 1 }], /alpha/);
  refuses([{ material: 'abs', flux: 1, alpha: 1, toward: 'up' }], /toward/);
  refuses([{ material: 'abs', rate: 1, from: 3e-5, to: 2e-5 }], /holds nothing/);
  refuses([{ material: 'abs', rate: 1, makes: { 'e-': 1, 'h+': 0 } }], /positive integer/);
  refuses([{ name: 'a', material: 'abs', rate: 1 }, { name: 'a', material: 'abs', rate: 2 }], /each source's own/);
  // two sources add; the light's channels name it
  const { m, sol } = solved(cell({ light: [{ name: 'a', material: 'abs', rate: 1 }, { name: 'b', material: 'abs', rate: 2 }] }));
  assert.ok(Math.abs(generated(m, sol) / (3 * 50e-6) - 1) < 1e-12);
  assert.deepEqual([...new Set(P.exempt(m).filter((e) => e.work.by === 'light').map((e) => e.work.name))].sort(), ["light 'a'", "light 'b'"]);
});
