// A port's species links (1.x's P1 and P2; definition.js portsOf, features.js port): a level held
// through a window, and a conductance or an exchange per volume. Closed forms in
// test2/port-rest-fixtures.js, each with its boundary conditions and range.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import * as P from '../src2/probe.js';
import { checkConsistency, checkScaledTwin } from './consistency.js';
import { well, wellClosed, twoRegions, bar, barZ, BAR, exchange, drivers, RT, VT, off } from './port-rest-fixtures.js';
import { FARADAY as F } from '../src2/constants.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const lines = (name) => readFileSync(new URL(`./fixtures/${name}`, import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };

test('a well held through a window: the salt\'s line into it and its current against the closed form, second order in the grid; the window its nodes in [from, to]', () => {
  const ref = wellClosed();
  let last = null;
  for (const h of [4e-6, 2e-6, 1e-6]) {
    const { sol } = solved(well({ h }));
    const I = sol.terminals.well.current;
    let ec = 0, ep = 0;
    sol.x.forEach((x, g) => {
      const c = 1000 * Math.exp(sol.mu['Na+'][g] / RT - sol.phi[g] / VT);
      ec = Math.max(ec, Math.abs(c / ref.c(x) - 1)); ep = Math.max(ep, Math.abs(sol.phi[g] - ref.phi(x)));
    });
    const e = Math.abs(I / ref.I - 1);
    // (the grid's error: 1.5e-4 of I on 2 µm cells, 1e-6 V in φ)
    assert.ok(e < 40 * (h / 1e-6) ** 2 * 1e-6 && ec < 2e-5 * (h / 1e-6) ** 2 && ep < 3e-7 * (h / 1e-6) ** 2, `h ${h}: I ${I} vs ${ref.I} (${e}), c ${ec}, φ ${ep}`);
    if (last) assert.ok(last / e > 3.8 && last / e < 4.2, `second order: ${last} then ${e}`);
    last = e;
    // its current all crosses at the window's edge: the left contact passes it back
    assert.ok(Math.abs(sol.terminals.left.current + I) < 1e-10 * Math.abs(I));
  }
  // and the readout: per node of the held window, what it supplies (all at its first node)
  const p = solution(...(() => { const r = solved(well()); return [r.m, r.s.state]; })()).ports[0];
  assert.ok(Math.abs(p.x[0] - 6e-5) < 1e-15, `${p.x[0]}`);
  assert.ok(Math.abs(p.nodeCurrent[0] / wellClosed().I - 1) < 2e-4 && p.nodeCurrent.slice(1).every((v) => Math.abs(v) < 1e-9 * Math.abs(p.nodeCurrent[0])), JSON.stringify(p.nodeCurrent.slice(0, 3)));
});

test('a held window\'s edge between nodes: the held species\' link runs to the edge, its level there, so the current is second order wherever the edge falls; ideal, under a model, graded, with a flow', () => {
  // (Snapped to the next node, the window started there: −1.6% at 61 µm on 2 µm cells, −2.9% at
  // 60.2, −1.3% at 60.2 on 1 µm, first order in h: the review's finding 6.) The closed form at the
  // stated edge, within the on-node grid error's envelope (1.5e-4 at 2 µm, 3.7e-5 at 1 µm)
  for (const a of [6.1e-5, 6.02e-5, 5.9e-5, 6.19e-5]) for (const h of [2e-6, 1e-6]) {
    const I = solved(well({ a, h })).sol.terminals.well.current, e = I / wellClosed({ a }).I - 1;
    assert.ok(Math.abs(e) < 50e-6 * (h / 1e-6) ** 2, `a ${a}, h ${h}: ${e}`);
  }
  // the window's other edge (to), mirrored: the same line
  const mir = well({ a: 6.1e-5 }); mir.contacts = { left: {}, right: mir.contacts.left }; mir.ports[0].from = 0; mir.ports[0].to = 3.9e-5;
  assert.ok(Math.abs(solved(mir).sol.terminals.well.current / wellClosed({ a: 6.1e-5 }).I - 1) < 2e-4, 'mirrored');
  // off the ideal path, against a fine grid with a node at the edge (each 1.5e-2 … 1.7e-2 off before)
  const variants = {
    lattice: (d) => { d.materials.water.statistics = [{ type: 'lattice', species: ['Na+', 'Cl-'], cMax: 3000 }]; },
    'Debye–Hückel': (d) => { d.materials.water.statistics = [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], epsr: 78.3, a: 4e-10 }]; },
    flow: (d) => { d.regions[0].velocity = -2e-5; },
    'graded D': (d) => { d.regions[0].grade = { 'Na+': { D: { x: [0, 1e-4], values: [1.334e-9, 0.6e-9] } } }; },
  };
  for (const [name, edit] of Object.entries(variants)) {
    const I = (h) => { const d = well({ a: 6.1e-5, h }); edit(d); return solved(d).sol.terminals.well.current; };
    const e = I(2e-6) / I(2.5e-7) - 1;
    assert.ok(Math.abs(e) < 2e-4, `${name}: the cut at 2 µm against 0.25 µm: ${e}`);
  }
});

test('a held level at a region\'s last node, an equilibrium link onward: held at both of the link\'s nodes, the link idle (1.x held the next region\'s first node instead); every driver steps it', () => {
  // (Held at one end, the face's tie stayed a multiplier on a held level, and a voltage step was
  // refused: "Newton exceeded 24 iterations at phi@17" from the window reaching the face, "the jump
  // charges do not balance" from the next region's first node.) The current through [0, 50 µm] of
  // water to the held window and the gel past it: the same whether the window reaches the face from
  // the left, or starts at it from the right (its level the same either side, by the link)
  const toFace = solved(twoRegions({ from: 3e-5 })), fromFace = solved(twoRegions({ region: 'b', from: 0, to: 2e-5 }));
  // (the window from 30 µm: the line over 30 µm; from the face at 50 µm: over 50, 3/5 of the current)
  assert.ok(Math.abs(fromFace.sol.terminals.well.current / toFace.sol.terminals.well.current - 0.6) < 1e-3, `${fromFace.sol.terminals.well.current} vs ${toFace.sol.terminals.well.current}`);
  for (const r of [toFace, fromFace]) {
    // both nodes of the face held (the readout lists them), no flux reported for its idle link
    const p = r.sol.ports[0];
    assert.ok(p.x.filter((x) => Math.abs(x - 5e-5) < 1e-15).length === 2, JSON.stringify(p.x));
    assert.ok(!r.sol.faces.some((f) => f.kind === 'flux'), JSON.stringify(r.sol.faces));
    const a = advance(r.m, r.s.state, { V: { well: 0.025 } }, { t1: 1e-2 });
    assert.ok(a.ok, a.reason);
  }
  // two holds on one level, by name: a contact's and a port's, and two ports' across the link
  const two = twoRegions({ from: 3e-5 });
  two.ports.push({ name: 'other', region: 'b', from: 0, to: 1e-5, V: 0.02, species: { 'Na+': { type: 'equilibrium', offset: off(1, 30) } } });
  refuses(two, /ports\[1\]\.species\.Na\+: ports\[0\] holds 'Na\+'s level at x = 5\.000e-5 m, which an equilibrium link ties to its node at x = 5\.000e-5 m/);
  const atContact = twoRegions({ from: 0, to: 1e-5 });
  delete atContact.contacts.left.species['Na+'];
  // ('neutral': the port holds Na⁺ at the end node, not the contact, so a 'bulk' end there, its φ tied
  // to two terminals' V, is refused beside ε > 0 since the equilibrium claim's piece)
  atContact.contacts.left.phi = 'neutral';
  delete atContact.ports[0].species['Cl-']; // (the contact's: held by both, it is refused, below)
  assert.ok(solved(atContact).s.ok, 'at the device end: the contact connects no Na⁺, so the port holds it there');
  const overlap = well(); overlap.ports.push({ name: 'p2', region: 'w', from: 8e-5, V: 0.02, species: { 'Cl-': { type: 'equilibrium', offset: off(-1, 30) } } });
  refuses(overlap, /ports\[1\]\.species\.Cl-: ports\[0\] holds 'Cl-'s level at the same node/);
});

test('a conductance per volume along a resistive bar: its impedance √(r/G)·coth(γL), real at every ω, second order in the grid; at I = 0 between two held ends, its shunt', () => {
  for (const G of [1e6, 1e8]) {
    const { Z: Zc, gamma } = barZ(G);
    let last = null;
    for (const h of [2e-6, 1e-6, 5e-7]) {
      const { m, s } = solved(bar({ G, h }));
      const z = impedance(m, s.state, { terminals: ['p'], omegas: [1e-2, 1, 1e3] });
      assert.ok(z.ok);
      const Z = [0, 1, 2].map((k) => { const d = z.Y.re[k] ** 2 + z.Y.im[k] ** 2; return [z.Y.re[k] / d, -z.Y.im[k] / d]; });
      const e = Math.abs(Z[0][0] / Zc - 1);
      Z.forEach((q) => assert.ok(Math.abs(q[0] / Z[0][0] - 1) < 1e-12 && Math.abs(q[1]) < 1e-12 * q[0], `G ${G}, h ${h}: Z ${q} not real and flat`));
      // (the line's grid error, (γh)²/12 of Z: 1.2e-4 at G 1e8 on 1 µm cells)
      assert.ok(e < 0.2 * (gamma * h) ** 2, `G ${G}, h ${h}: Z ${Z[0][0]} vs ${Zc} (${e}, γh ${gamma * h})`);
      if (last) assert.ok(last / e > 3.8 && last / e < 4.2, `second order: ${last} then ${e}`);
      last = e;
    }
  }
  // At I = 0 with the bar's ends held 10 mV apart, the port floats to their mean and carries the
  // shunt: v − V_p = A·sinh(γ(x − L/2)), A·sinh(γL/2) = V₁/2, its exchange G(v − V_p) per volume;
  // the shunt (Σ|I_g| − |ΣI_g|)/2 = G·A·(cosh(γL/2) − 1)/γ, and what the left end passes,
  // σ·A·γ·cosh(γL/2) (both exact for the line; second order on the grid)
  const G = 1e8, V1 = 0.01, { gamma, sigma } = barZ(G), L = BAR.L;
  const { sol } = solved(bar({ G, h: 5e-7, drive: { I: 0 }, rightV: V1 }));
  const A = V1 / 2 / Math.sinh((gamma * L) / 2);
  assert.ok(Math.abs(sol.terminals.p.V - V1 / 2) < 1e-12, `the port at ${sol.terminals.p.V}`);
  const shunt = (G * A * (Math.cosh((gamma * L) / 2) - 1)) / gamma, left = sigma * A * gamma * Math.cosh((gamma * L) / 2);
  // (the grid's error, 0.2·(γh)² as for Z above: 1.3e-3 on these 0.5 µm cells, γh = 0.08)
  const tol = 0.2 * (gamma * 5e-7) ** 2;
  assert.ok(Math.abs(sol.ports[0].shunt / shunt - 1) < tol, `shunt ${sol.ports[0].shunt} vs ${shunt}`);
  assert.ok(Math.abs(Math.abs(sol.terminals.left.current) / left - 1) < tol, `left ${sol.terminals.left.current} vs ${left}`);
  // (without the port the bar alone would pass σV₁/L, 7 times less: the window is shorted)
  assert.ok(Math.abs(sol.terminals.left.current) > 5 * ((sigma * V1) / L));
});

test('an exchange per volume: its relaxation from twice c_out against the exact ∫du/ln u, its slowest mode −k/c_out', () => {
  const cOut = 10, k = 1;
  const m = compile(exchange({ c0: 20, cOut, k })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const st = stability(m, s.state, { modes: 1 });
  assert.equal(st.verdict, 'stable');
  // (uniform: the film's own diffusion, π²D/L² ~ 1e2 s⁻¹, is far faster)
  assert.ok(Math.abs(st.modes[0].lambda.re / (-k / cOut) - 1) < 1e-10, `${st.modes[0].lambda.re}`);
  const a = advance(m, null, {}, { t1: 20, rtol: 1e-6 });
  assert.ok(a.ok, a.reason);
  const c = 1000 * Math.exp(solution(m, a.state).mu.X[5] / RT);
  // t(u) = (c_out/k)·∫_u^2 du/ln u, by Gauss–Legendre on 64 panels; bisect u at t = 20
  const T = (u) => { let sum = 0; const n = 64, xs = [-0.906179845938664, -0.538469310105683, 0, 0.538469310105683, 0.906179845938664], ws = [0.236926885056189, 0.478628670499366, 0.568888888888889, 0.478628670499366, 0.236926885056189];
    for (let j = 0; j < n; j++) { const lo = u + ((2 - u) * j) / n, hi = u + ((2 - u) * (j + 1)) / n; xs.forEach((x, q) => { sum += ((hi - lo) / 2) * ws[q] / Math.log((lo + hi) / 2 + ((hi - lo) / 2) * x); }); }
    return (cOut / k) * sum; };
  let lo = 1 + 1e-9, hi = 2;
  for (let j = 0; j < 80; j++) { const mid = (lo + hi) / 2; if (T(mid) > 20) lo = mid; else hi = mid; }
  assert.ok(Math.abs(c / (cOut * lo) - 1) < 2e-6, `c(20 s) ${c} vs ${cOut * lo}`);
  // (no current passes: the port takes no drive, terminal, or I)
  const d = exchange(); d.ports[0].I = 0;
  refuses(d, /ports\[0\]\.I: this port passes no current \(it exchanges only neutral species\)/);
});

test('ports\' links through the probes, every driver (held at a current too), consistency, scaled twins, mirrored and reordered', () => {
  const def = well({ h: 4e-6 }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  none(P.chemicalGauge(def, [0.3, -0.2]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
  const mb = compile(bar());
  for (const [kind, v] of Object.entries(P.byKind(mb, { samples: 4 }))) none(v.violations, kind);
  none(P.derivatives(mb), 'derivatives (bar)');
  // (the bar stores nothing, so it has no mode for consistency's decay and pole checks: Y(0) two ways)
  for (const [label, d, port, checks] of [['the well', def, 'well', 3], ['the bar', bar({ G: 1e6, h: 4e-6, drive: { V: 0.01 } }), 'p', 2]]) {
    const r = drivers(d, { port, jumpT: 1e-2 });
    for (const k of ['solve', 'newton', 'impedance', 'advance', 'branch', 'heldSolve', 'heldImpedance', 'heldAdvance', 'heldBranch', 'heldCold', 'behindR']) assert.equal(r[k], 'ok', `${label}: ${k}: ${r[k]}`);
    // (stability: 'stable' held at V; at a held current 'undecided', the dissipation certificate's
    // known limit on driven devices, ROADMAP)
    assert.match(r.stability, /^ok (stable|undecided)$/, `${label}: ${r.stability}`);
    assert.ok(Math.abs(r.heldV - r.V) < 1e-9 && Math.abs(r.behindV - r.V) < 1e-9, `${label}: held at its current ${r.heldV}, behind R ${r.behindV}, vs ${r.V}`);
    const mm = compile(d), s = solve(mm, null), cc = checkConsistency(mm, s.state, { terminal: port });
    assert.ok(cc.ok && cc.checks.filter((c) => c.pass === true).length >= checks, cc.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
    const tw = checkScaledTwin(d, { terminal: port });
    assert.ok(tw.ok, tw.checks.filter((c) => !c.pass).map((c) => `${c.a} ${c.driver}: ${c.note}`).join('\n'));
  }
  // mirrored (the bath at the right, the window from the left) and with the species listed backwards
  const base = solved(well()).sol.terminals.well.current;
  const mir = well(); mir.contacts = { left: {}, right: mir.contacts.left }; mir.ports[0].from = 0; mir.ports[0].to = 4e-5;
  assert.ok(Math.abs(solved(mir).sol.terminals.well.current / base - 1) < 1e-12, 'mirrored');
  assert.ok(Math.abs(solved(well({ reversed: true })).sol.terminals.well.current / base - 1) < 1e-12, 'reordered');
});

test('the same links through 1.26 (fixtures/ports-rest-126.mjs): the well\'s current and the bar\'s impedance', () => {
  for (const c of lines('ports-rest-126.ndjson').filter((q) => q.kind === 'links')) {
    const def = c.device === 'well' ? well(c.args) : bar(c.args), { m, s, sol } = solved(def);
    const I = sol.terminals[c.port].current;
    assert.ok(Math.abs(I - c.I) <= 1e-11 * Math.abs(c.I) + 1e-20, `${c.label}: I ${I} vs ${c.I}`);
    if (c.Z) {
      const z = impedance(m, s.state, { terminals: [c.port], omegas: c.freqs.map((f) => 2 * Math.PI * f) });
      c.freqs.forEach((f, k) => { const d = z.Y.re[k] ** 2 + z.Y.im[k] ** 2, Z = [z.Y.re[k] / d, -z.Y.im[k] / d]; assert.ok(Math.hypot(Z[0] - c.Z[k][0], Z[1] - c.Z[k][1]) < 1e-9 * Math.hypot(...c.Z[k]), `${c.label} at ${f} Hz: ${Z} vs ${c.Z[k]}`); });
    }
  }
});

test('a held window that reaches a contact holding the same species is refused by name: the two levels one cell apart, its current the grid\'s', () => {
  // (the review's well with from: 0, the default: I = 5342, 10 684, 21 368, 42 735 A/m² at h = 4, 2,
  // 1, 0.5 µm, I·h constant, ok, no warning)
  const p = (o, mirror) => { const d = well(); d.ports[0] = { ...d.ports[0], ...o }; if (mirror) d.contacts = { left: {}, right: d.contacts.left }; return d; };
  for (const o of [{ from: 0 }, { from: undefined }, { from: 0, to: 1e-6 }]) refuses(p(o), /ports\[0\]\.species\.Na\+: the window \[0, [^\]]+\] reaches the left contact, which holds 'Na\+' at its own level: .* growing as 1\/h; end the window short of the contact \(window: \[x0, x1\] with x0 > 0/);
  refuses(p({ from: 6e-5, to: 1e-4 }, true), /reaches the right contact, which holds 'Na\+' at its own level: .*x1 < 0\.0001,/);
  // short of the contact, the current has its limit: the closed form over that distance, second
  // order (4 µm: 3.0%, 0.80%, 0.20% on 2, 1, 0.5 µm cells)
  const e = [2e-6, 1e-6, 5e-7].map((h) => solved(well({ a: 4e-6, h })).sol.terminals.well.current / wellClosed({ a: 4e-6 }).I - 1);
  assert.ok(e[2] > 0 && e[2] < 2.5e-3 && e[0] / e[1] > 3.5 && e[1] / e[2] > 3.8, `${e}`);
});

test('links: their spelling, and what is refused by name', () => {
  const p = (o) => { const d = well(); d.ports[0] = { ...d.ports[0], ...o }; return d; };
  refuses(p({ species: { 'Na+': { type: 'equilibrium' } } }), /ports\[0\]\.species\.Na\+\.offset: give V_i − V \(V\); only the terminal species defaults/);
  refuses(p({ species: { 'Na+': { type: 'exchange', k: 1, mu: 0 } } }), /a charged species passes by \{ type: 'conductance', G \}/);
  refuses(p({ species: { 'Na+': { type: 'conductance', G: 1, offset: 0, gates: { m: 1 } } } }), /the port has no gate 'm'/);
  refuses(p({ species: { Mg: 'equilibrium' } }), /ports\[0\]\.species\.Mg: unknown species 'Mg'/);
  refuses(p({ from: 9.95e-5, to: 9.99e-5 }), /holds no grid node for its level; widen it or refine the grid/);
  refuses(p({ area: 1e5 }), /ports\[0\]\.area: only an electrode/);
  refuses(p({ species: undefined }), /ports\[0\]: it does nothing \(give a capacitance, reactions or species links\)/);
  const b = exchange(); b.ports[0].bath = { c: { X: 5 } }; delete b.ports[0].species.X.mu;
  assert.ok(compile(b), 'a bath gives a neutral link its μ');
});
