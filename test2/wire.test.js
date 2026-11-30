// A port on a conductor: a wire (1.x's P7; definition.js portsOf, features.js port): no window,
// its carrier's link alone, G per area spread over the conductor's length. A metal's IR drop, and a
// floating electrode tied through a wire (port-rest-fixtures.js metalBar, wire: closed forms there).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import * as P from '../src2/probe.js';
import { checkConsistency, checkScaledTwin } from './consistency.js';
import { metalBar, wire, E_REST, drivers, rel } from './port-rest-fixtures.js';
import { FARADAY as F } from '../src2/constants.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const lines = (name) => readFileSync(new URL(`./fixtures/${name}`, import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const Zof = (z, k) => { const d = z.Y.re[k] ** 2 + z.Y.im[k] ** 2; return [z.Y.re[k] / d, -z.Y.im[k] / d]; };

test('a wire\'s IR drop: G per area lumped on the metal\'s one cell, G/2 a half box, its far node on the divider of σ/ℓ and G/2; exact', () => {
  for (const [sigma, G] of [[1e3, 1e5], [1e7, 1e5], [1e3, 1e9]]) {
    const len = 1e-3, V = 0.01, { sol } = solved(metalBar({ sigma, len, G, V }));
    const v1 = (V * (G / 2)) / (sigma / len + G / 2), I = (G / 2) * V + (G / 2) * (V - v1);
    // (the metal's far node: its carrier's level, V = −μ̄_e/F)
    assert.ok(Math.abs(-sol.mu['e-'][1] / F - v1) < 1e-12 * V, `σ ${sigma}, G ${G}: v₁ ${-sol.mu['e-'][1] / F} vs ${v1}`);
    assert.ok(Math.abs(sol.terminals.wire.current / I - 1) < 1e-12 && Math.abs(sol.terminals.left.current / I + 1) < 1e-12, `σ ${sigma}, G ${G}: I ${sol.terminals.wire.current} vs ${I}`);
  }
});

test('a floating electrode read through its wire at I = 0: the couple\'s rest potential, E_rest = V_T·(η_Fe³⁺ − η_Fe²⁺), on any grid; tied at V through G, on the divider of the wire\'s 1/G and its own DC resistance', () => {
  for (const G of [1e-3, 10, 1e5]) {
    const { sol } = solved(wire({ drive: { I: 0 }, G }));
    assert.ok(Math.abs(sol.terminals.wire.V - E_REST) < 1e-12, `G ${G}: the wire reads ${sol.terminals.wire.V} vs ${E_REST}`);
    assert.ok(Math.abs(-sol.mu['e-'].at(-1) / F - E_REST) < 1e-12, 'and the metal sits there');
  }
  // tied at E_rest + 1 mV through G: the current (V − E_rest)/(1/G + R_cell) to first order, R_cell the
  // electrode's own DC resistance, from the impedance of the same cell with its metal held directly
  // (its far contact, the wire gone), at ω → 0
  const held = wire({ G: 10 }); delete held.ports;
  held.contacts.right = { terminal: 'e-', phi: 'bulk', species: { 'e-': 'equilibrium' }, V: E_REST };
  const mh = compile(held), sh = solve(mh, null), zh = impedance(mh, sh.state, { terminals: ['right'], omegas: [1e-4] });
  assert.ok(sh.ok && zh.ok);
  const Rcell = Zof(zh, 0)[0];
  for (const G of [1, 10, 100]) {
    const dV = 1e-4, I = solved(wire({ drive: { V: E_REST + dV }, G })).sol.terminals.wire.current;
    // (second order in dV/V_T: 4e-3 of it)
    assert.ok(Math.abs(I / (dV / (1 / G + Rcell)) - 1) < 5e-3, `G ${G}: I ${I} vs ${dV / (1 / G + Rcell)} (R_cell ${Rcell})`);
  }
});

test('the wire through the probes and every driver (held at a current too), consistency, scaled twins, reordered, and 1.26\'s floating electrode', () => {
  const def = wire({ drive: { V: E_REST + 0.01 } }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  // (Fe³⁺, Fe²⁺, Na⁺, Cl⁻, e⁻: λ_Fe²⁺ = λ_Fe³⁺ + λ_e)
  none(P.chemicalGauge(def, [0.3, -0.1, 0.2, -0.3, -0.4]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
  const r = drivers(def, { port: 'wire', dV: 0.005 });
  for (const k of ['solve', 'newton', 'impedance', 'advance', 'branch', 'heldSolve', 'heldImpedance', 'heldAdvance', 'heldBranch', 'heldCold', 'behindR']) assert.equal(r[k], 'ok', `${k}: ${r[k]}`);
  assert.match(r.stability, /^ok (stable|undecided)$/, r.stability);
  assert.ok(Math.abs(r.heldV - r.V) < 1e-9 && Math.abs(r.behindV - r.V) < 1e-9, `held at its current ${r.heldV}, behind R ${r.behindV}, vs ${r.V}`);
  const s = solve(m, null), cc = checkConsistency(m, s.state, { terminal: 'wire' });
  assert.ok(cc.ok && cc.checks.filter((c) => c.pass === true).length >= 3, cc.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  const tw = checkScaledTwin(def, { terminal: 'wire' });
  assert.ok(tw.ok, tw.checks.filter((c) => !c.pass).map((c) => `${c.a} ${c.driver}: ${c.note}`).join('\n'));
  const Z = (d) => { const mm = compile(d), ss = solve(mm, null), z = impedance(mm, ss.state, { terminals: ['wire'], omegas: [1, 1e3] }); assert.ok(z.ok); return [0, 1].map((k) => Zof(z, k)); };
  const base = Z(def);
  Z(wire({ drive: { V: E_REST + 0.01 }, reversed: true })).forEach((q, k) => assert.ok(rel(q, base[k]) < 1e-10, `reordered: ${q} vs ${base[k]}`));
  for (const c of lines('ports-rest-126.ndjson').filter((q) => q.kind === 'wire')) {
    const { m: mm, s: ss, sol } = solved(wire(c.args));
    assert.ok(Math.abs(sol.terminals.wire.current / c.I - 1) < 1e-9, `${c.label}: I ${sol.terminals.wire.current} vs 1.26's ${c.I}`);
    const z = impedance(mm, ss.state, { terminals: ['wire'], omegas: c.freqs.map((f) => 2 * Math.PI * f) });
    c.freqs.forEach((f, k) => assert.ok(rel(Zof(z, k), c.Z[k]) < 1e-8, `${c.label} at ${f} Hz: ${Zof(z, k)} vs 1.26's ${c.Z[k]}`));
  }
});

test('wires: their spelling, and what is refused by name', () => {
  const p = (o) => { const d = wire(); d.ports[0] = { ...d.ports[0], ...o }; return d; };
  refuses(p({ from: 0 }), /ports\[0\]: 'Pt' is a conductor, and a port on a conductor is a wire to the whole of it: give no window/);
  refuses(p({ species: { 'Na+': { type: 'conductance', G: 1, offset: 0 } } }), /ports\[0\]\.species\.Na\+: 'Na\+' is absent from 'Pt'/);
  refuses(p({ capacitance: { C: 0.1, zeroCharge: 0 }, area: 1 }), /capacitance: 'Pt' has no φ for a capacitance to hold against/);
  refuses(p({ reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1 }], area: 1 }), /'Fe3\+' is neither in 'Pt' nor the port's terminal|a port on it is a wire: reactions belong on a face/);
  const unwired = wire(); delete unwired.ports;
  refuses(unwired, /contacts\.right\.species: a conductor's contact holds its carrier, 'e-', in equilibrium$/);
});
