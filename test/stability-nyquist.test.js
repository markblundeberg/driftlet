// The count of growing modes at a driven terminal (src/stability-nyquist.js): with the terminal held, the dissipation
// certificate shows every mode decays, those the terminal can't see among them; then 1 + R·Y(iω) turns once about zero for
// each mode the drive lets grow. Held here to the whole spectrum by a route of its own (dense-modes.js: J and M written out,
// σM(J + σM)⁻¹ in double-double, QR), to impedance() at the edges where stability is lost, and to a device half of which no
// terminal sees. Astra's winding of the same response on the bistable page's device (13 Dec 2026), with a reduction, a
// tail and an interval bound of its own, gave the runs of counts the last test repeats.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, GAS_CONSTANT } from '../src/index.js';
import { internalsOf } from '../src/api.js';
import { stateModel } from '../src/carry.js';
import { solve } from '../src/steady.js';
import { electrode, electrodeDefinition } from './bistable-fixtures.js';
import { thyristor } from './recombination-fixtures.js';
import { denseModes } from './dense-modes.js';

const modelOf = (dev, s) => stateModel(internalsOf(dev).model, s.state ?? s) ?? internalsOf(dev).model;
const growing = (dev, s) => denseModes(modelOf(dev, s), s.state ?? s).filter((q) => q.re > 0).length;
// the page's electrode on eight equal cells, its numbers moved as given
function small({ k0, C, zeroCharge, L = 20e-6 } = {}) {
  const def = electrodeDefinition(), face = def.interfaces['Hg|stagnant layer'];
  def.regions[1].length = L; def.grid = { hmin: L / 8, hmax: L / 8, ratio: 1 };
  if (k0) face.reactions[0].k0 = k0;
  if (C) face.capacitance = { C, zeroCharge };
  return compile(def);
}
// the electrode held at E, and the same state behind R or at its own current
const heldAt = (dev, Es) => Es.reduce((s, E) => { const r = dev.solve({ ...(s && { from: s }), V: { left: E }, R: { left: 0 } }); assert.ok(r.ok, r.reason); return r; }, null);
const driven = (dev, s, R) => {
  const { V, current } = s.terminals.left, r = dev.solve(R === Infinity ? { from: s, I: { left: current } } : { from: s, V: { left: V + R * current }, R: { left: R } });
  assert.ok(r.ok && Math.abs(r.terminals.left.V - V) < 1e-6, `${r.reason ?? r.terminals.left.V}: the same state`);
  return r;
};

// a search kept from the growing modes: one mode, a basis of three, about a fast decaying rate
const blindly = { modes: 1, shifts: [{ re: -1e7, im: 0 }], numerics: { dimension: 3 } };

test('behind a resistance and at a current: the count against the whole dense spectrum, the verdict never against it, and stable said where it was undecided', () => {
  const tally = { stable: 0, unstable: 0, undecided: 0, counted: 0 }, blind = [0, 0, 0];
  for (const [numbers, Es] of [[{}, [0.3, -0.1, -0.2, -0.3, -0.5]], [{ k0: 2e-8, C: 0.3, zeroCharge: -0.3 }, [0.3, -0.2, -0.45]], [{ k0: 4e-10, C: 0.08, zeroCharge: -0.1, L: 5e-6 }, [0.2, -0.15, -0.3]]]) {
    const dev = small(numbers);
    Es.forEach((E, k) => {
      const held = heldAt(dev, Es.slice(0, k + 1));
      assert.equal(growing(dev, held), 0, `${E} V, held: the dense spectrum decays`);
      for (const R of [1e-3, 0.01, 0.05, 0.3, 3]) {
        const r = driven(dev, held, R), st = dev.stability({ from: r }), dense = growing(dev, r), what = `${JSON.stringify(numbers)} at ${E} V behind ${R}: ${st.verdict}, ${dense} growing`;
        tally[st.verdict]++;
        if (st.verdict === 'stable') assert.equal(dense, 0, what);
        if (st.verdict === 'unstable') assert.ok(dense > 0, what);
        const n = st.diagnostics.nyquist;
        if (n && n.unstable !== null) { tally.counted++; assert.equal(n.unstable, dense, what); }
        // (where the search, blinded, has no growing mode, the count alone finds how many there are)
        const b = dev.stability({ from: r, ...blindly }), m = b.diagnostics.nyquist;
        if (b.modes.every((q) => !(q.re > 0)) && m?.unstable !== null) {
          assert.equal(m.unstable, dense, `${what}, blind`);
          assert.equal(b.verdict, dense ? 'unstable' : 'stable', `${what}, blind: ${b.detail}`);
          blind[dense]++;
        }
        if (st.verdict === 'stable') {
          assert.equal(st.code, 'stability.counted', what);
          assert.match(st.reason, /^The state is stable: with 'left' held at its voltage every disturbance would die away, and none grows with the resistance there\./);
          assert.match(st.detail, /every frequency covered/);
        }
      }
    });
  }
  assert.ok(blind[0] >= 28 && blind[1] >= 8 && blind[2] >= 3, `counted blind, with 0, 1 and 2 growing: ${blind}`);
  assert.ok(tally.stable >= 28 && tally.unstable >= 15 && tally.undecided <= 4, JSON.stringify(tally));
  // and at the current it passes, the resistance's limit: the plateau of the limiting current stable
  const dev = small(), plateau = heldAt(dev, [0.3]), falling = heldAt(dev, [0.3, -0.1, -0.3]);
  for (const [s, verdict] of [[driven(dev, plateau, Infinity), 'stable'], [driven(dev, falling, Infinity), 'unstable']]) {
    const st = dev.stability({ from: s });
    assert.equal(st.verdict, verdict, st.detail);
    assert.equal(growing(dev, s) > 0, verdict === 'unstable');
  }
});

test('close up: either side of the resistance that loses stability, by impedance() of the held state, at a fold (Y(0) = −1/R) and at a Hopf point (Y(iω) = −1/R), stable on the one, unstable on the other, and unsure within rounding', () => {
  const dev = small(), Y = (s, w) => { const z = dev.impedance({ from: s, omega: [w], terminal: 'left' }); assert.ok(z.ok, z.reason); return [z.Y.re[0], z.Y.im[0]]; };
  const fold = heldAt(dev, [0.3, -0.1, -0.3, -0.42]), hopf = heldAt(dev, [0.3, -0.1, -0.25]);
  let lo = 100, hi = 5000; // (im Y changes sign once between, below it inductive: the falling current lagging)
  assert.ok(Y(hopf, lo)[1] * Y(hopf, hi)[1] < 0);
  for (let k = 0; k < 60; k++) { const w = Math.sqrt(lo * hi); if (Y(hopf, w)[1] * Y(hopf, lo)[1] > 0) lo = w; else hi = w; }
  for (const [s, at, count, near] of [[fold, Y(fold, 0)[0], 1, 1e-2], [hopf, Y(hopf, lo)[0], 2, 1e-4]]) {
    const R = -1 / at;
    assert.ok(R > 0);
    for (const e of [3e-2, near]) {
      const below = dev.stability({ from: driven(dev, s, R * (1 - e)) }), above = dev.stability({ from: driven(dev, s, R * (1 + e)) });
      assert.equal(below.verdict, 'stable', `${e} below ${R}: ${below.detail}`);
      assert.equal(above.verdict, 'unstable', `${e} above ${R}: ${above.detail}`);
      assert.equal(above.modes.filter((m) => m.re > 0).length, count);
    }
    for (const e of [-1e-12, 1e-12]) assert.equal(dev.stability({ from: driven(dev, s, R * (1 + e)) }).verdict, 'undecided', `${e} from ${R}`);
  }
});

// Two halves that don't talk: a salt's current between the terminals, and in the same film Schlögl's network among neutral
// species (A + 2X = W, W = 3X, X = B: dx/dt = 6x² − x³ − 11x + 6, its roots 1, 2 and 3, the middle one growing at 1 s⁻¹ less
// W's lag). No terminal sees the network, so 1 + RY is the same beside all three roots, and turns about nothing.
function deaf(x) {
  const T = 298.15, RT = GAS_CONSTANT * T, K = 1e3, muW = RT * Math.log(K / 2), muA = muW - RT * Math.log(K / 12), muB = RT * Math.log(6 / 11), w = (12 * x * x + 2 * x * x * x) / (2 * K);
  const sp = (D, mu0) => ({ D, mu0, cRef: 1 });
  const contact = () => ({ V: 0, terminal: 'K+', phi: 'bulk', species: { 'K+': 'equilibrium', 'Cl-': { type: 'equilibrium', offset: 0 }, A: { type: 'equilibrium', mu: muA }, B: { type: 'equilibrium', mu: muB }, X: 'blocked', W: 'blocked' } });
  const dev = compile({ T, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }, ...['A', 'B', 'X', 'W'].map((name) => ({ name, z: 0 }))],
    materials: { film: { epsr: 0, species: { 'K+': sp(1.96e-9, 0), 'Cl-': sp(2.03e-9, 0), A: sp(1e-3, muA), B: sp(1e-3, muB), X: sp(1e-9, 0), W: sp(1e-9, muW) } } },
    regions: [{ name: 'film', material: 'film', length: 1e-6, c0: { 'K+': 10, 'Cl-': 10, A: 1, B: 1, X: x, W: w } }],
    bulkReactions: [['A + 2 X = W', 12], ['W = 3 X', K], ['X = B', 11]].map(([equation, kf]) => ({ equation, kf: { film: kf } })),
    contacts: { left: contact(), right: contact() }, grid: { minCells: 5, hmax: 2e-7 } });
  // (the root from beside it: X and W set at its levels, then Newton)
  const at = (call) => {
    const s = dev.solve(call); assert.ok(s.ok, s.reason);
    const m = modelOf(dev, s), L = m.layout, names = m.spec.species.map((q) => q.name), u = Float64Array.from(s.state.u), level = { X: Math.log(x), W: Math.log(w) + muW / RT };
    for (let i = 0; i < L.n; i++) if (L.kind[i] === 'level' && names[L.species[i]] in level) u[i] = level[names[L.species[i]]];
    const r = solve(m, { ...s.state, u, uLo: new Float64Array(L.n), status: 'start' });
    assert.ok(r.ok, r.reason);
    return r.state;
  };
  return { dev, at };
}
test('a mode no terminal can see: half the device unstable and its current\'s half not, it is never called stable, whether the search finds the growing mode or is kept from it; at the network\'s stable roots it is', () => {
  const R = 1e-4, drives = [{ V: { right: 0.02 }, R: { right: R } }, { I: { right: 30 } }], admittance = [];
  for (const x of [1, 2, 3]) {
    const { dev, at } = deaf(x);
    for (const drive of drives) {
      const state = at(drive), dense = growing(dev, state), st = dev.stability({ from: state }), blind = dev.stability({ from: state, ...blindly });
      assert.equal(dense, x === 2 ? 1 : 0, `root ${x}`);
      if (x === 2) {
        assert.equal(st.verdict, 'unstable');
        assert.ok(Math.abs(st.modes[0].re - 1) < 0.1, `${st.modes[0].re}`);
        assert.equal(blind.verdict, 'undecided', blind.detail);
        assert.ok(blind.modes.every((m) => m.re < 0), 'kept from the growing mode');
        assert.match(blind.detail, /counting what grows at 'right' failed: with it held at its voltage the device isn't shown to settle by itself/);
      } else assert.equal(st.verdict, 'stable', st.detail);
    }
    const z = dev.impedance({ from: at(drives[0]), omega: [0, 1, 100], terminal: 'right' });
    admittance.push([...z.Y.re, ...z.Y.im]);
  }
  for (const y of admittance) y.forEach((v, k) => assert.ok(Math.abs(v - admittance[0][k]) <= 1e-9 * Math.abs(admittance[0][0]), 'what the terminal sees is the same at all three'));
});

test('a held device that isn\'t stable: the thyristor\'s middle leg at its own current is never counted, and the reason says the terminal held was not shown to settle', () => {
  const dev = compile(thyristor({ scale: 16, drive: { I: 0.3 } })), s = dev.solve();
  assert.ok(s.ok, s.reason);
  const held = dev.stability({ from: dev.solve({ from: s, V: { left: s.terminals.left.V } }) });
  assert.equal(held.verdict, 'unstable', held.detail);
  const st = dev.stability({ from: s });
  assert.equal(st.diagnostics.nyquist?.unstable ?? null, null);
  assert.equal(st.verdict, 'undecided');
  assert.match(st.detail, /the device isn't shown to settle by itself/);
});

test('the bistable page\'s trace at 0.05 Ω·m²: every state decided, stable outside the S, and the runs of growing modes as Astra\'s count of the same response has them', () => {
  const dev = electrode(), top = dev.solve({ V: { left: 0.3 }, R: { left: 0 } });
  const b = dev.branch({ from: dev.solve({ from: top, V: { left: 0.3 }, R: { left: 0.05 } }), terminal: 'left', to: -1.6 });
  assert.ok(b.end.startsWith('reached'), b.end);
  assert.deepEqual([...new Set(b.points.map((p) => p.stability.verdict))].sort(), ['stable', 'unstable']);
  assert.deepEqual(b.points.map((p) => p.growing).filter((n, k, all) => n !== all[k - 1]), [0, 2, 1, 2, 0]);
  assert.ok(b.points.every((p) => (p.growing === 0) === (p.stability.verdict === 'stable')));
});
