// Four edges the equilibrium claim (test2/equilibrium-claim.test.js) left open, each measured and
// then answered or refused with its cause: a Maxwell–Stefan liquid's dc admittance; Y(0) where no
// dc path joins two terminals (an exact zero by structure, or, where only the field couples them, a
// refusal that says so); a held current through rate links at a strictly neutral 'bulk' end; ...
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { saltCell } from './diffuse-fixtures.js';
import { claimDevices } from './equilibrium-devices.js';
import { compile as compilePublic } from '../src2/index.js';
import { ownerOf } from '../src2/api.js';
import { semiconductor, units } from '../src2/kit.js';

const T = 298.15, VT = GAS_CONSTANT * T / F;

// Li | Li⁺X⁻ in a solvent S | Li, X⁻ and S sealed at both ends (the region's compression its border
// unknown), the solvent alone taking room (v̄ 0 for the ions): stefan.test.js's electrolyte
const msCell = ({ cells = 10, ports } = {}) => {
  const L = 1e-4, li = (V) => ({ V, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  return { T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: 1e-4 } }, D: { 'Li+|S': 3e-10, 'X-|S': 7e-10, 'Li+|X-': 1e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': 1000, 'X-': 1000 } }], contacts: { left: li(0), right: li(0) }, grid: { hmin: L / cells, hmax: L / cells }, ...(ports && { ports }) };
};

test('a sealed Maxwell–Stefan cell\'s dc admittance: Y(0) solved (its solvent\'s rows lent v\'s resolution), the polarized cell\'s closed form and two steady solves', () => {
  // At dc the cell polarizes to its steady state: X⁻ and S at rest (sealed; v = 0, nothing makes
  // volume), Li⁺ alone moving, so per unit area −∇η₊ = (c₋/Đ₊₋ + c_S/Đ₊S)·u₊/c_T, and δη₊ across the
  // cell is the electrodes' δV̂: R(0) = V_T·L·(c/Đ₊₋ + c_S/Đ₊S)/(F·c·c_T), c_T = 2c + c_S, about a
  // uniform equilibrium whose coefficients are constant (so the mesh's answer is the closed form's to
  // rounding: the mean c̃ of a uniform state is c on every segment). Before: "the solve at ω = 0 rad/s
  // did not converge: stalled after 0 steps, backward 1.00e+0", every terminal, 10 cells or 40. The
  // factor was regular (its solve equal to a dense complete-pivoting one in every digit printed); the
  // solvent's balance rows, c_S·v alone (its diffusive flux identically 0 where it alone takes room),
  // had no floor at ω = 0, so the factor's 1e-21 m/s of rounding in δv (exactly 0) was all of their terms
  const c = 1000, cS = 1e4, cT = 2 * c + cS, L = 1e-4;
  const Y0 = F * c * cT / (VT * L * (c / 1e-10 + cS / 3e-10));
  for (const cells of [10, 40]) {
    const m = compile(msCell({ cells })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const z = impedance(m, s.state, { terminals: ['right'], omegas: [0, 1e-3] });
    assert.ok(z.points[0].ok, `${cells} cells, ω = 0: ${z.points[0].reason}`);
    const y0 = z.Y.re[0], y3 = z.Y.re[1];
    assert.ok(Math.abs(y0 - Y0) < 1e-9 * Y0, `${cells} cells: Y(0) ${y0} vs the closed form ${Y0}`);
    assert.ok(Math.abs(z.Y.im[0]) === 0, `Im Y(0) ${z.Y.im[0]}`);
    // (ω → 0 continuous: Y(1e-3) − Y(0) is the polarization's O(ω²) loss, here 1e-6 of Y)
    assert.ok(y3 > y0 && y3 - y0 < 1e-5 * y0, `${cells} cells: Y(1e-3) ${y3} vs Y(0) ${y0}`);
    // a second route: two fresh steady solves at ±1 µV
    const at = (v) => solution(m, solve(m, s.state, { V: { ...s.state.controls.V, right: v } }).state).terminals.right.current;
    const g = (at(1e-6) - at(-1e-6)) / 2e-6;
    assert.ok(Math.abs(g - y0) < 1e-7 * y0, `${cells} cells: Y(0) ${y0} vs two solves ${g}`);
  }
});

test('Y(0) where no dc path joins two terminals: exactly 0 where a terminal\'s conduction reaches no other (a pseudo-capacitance, a blocking face), refused naming the field where only it couples them; a leaky face of 1e20 Ω·m² is still a path', () => {
  const VT0 = VT, port = (name, region, V) => ({ name, region, from: 0.3e-6, to: 0.7e-6, V, terminal: 'Na+', species: { 'Na+': { type: 'conductance', G: 1e3 } }, offset: VT0 * Math.log(0.01) });
  const y0 = (def, terms) => {
    const m = compile(def), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    terms ??= m.terminals.map((t) => t.name);
    return { m, s, terms, z: impedance(m, s.state, { terminals: terms, omegas: [0] }) };
  };
  // The adsorbing port at rest (S0 + OH⁻ = Cads + e⁻ on Langmuir sites, a bath right, the left sealed).
  // At dc the reaction's δrate is 0 (Cads and S0, immobile, have no other channel: their balances force
  // it), so the bath's dc conduction reaches no other terminal, nor the metal's: every Y(0) is exactly
  // 0, in any state (Kirchhoff on a closed charge). Before: "the current at ω = 0 rad/s (terminal right,
  // driven at right) isn't resolved: 7.2207e-26 … at best to 7.22e-26"
  {
    const { z, terms } = y0(claimDevices()['adsorption through a reaction: the adsorbing port at rest'].def);
    assert.ok(z.points[0].ok, z.points[0].reason);
    assert.deepEqual(terms, ['left', 'right', 'metal']);
    assert.ok([...z.Y.re, ...z.Y.im].every((v) => v === 0), `Y(0) ${[...z.Y.re]}`);
  }
  // The blocking salt cell with a port each side ({left, pa} in 'a', {right, pb} in 'b'): Y_left,right(0)
  // couples two terminals that each share their conduction with another, through the face's field
  // alone: 0 at an equilibrium, but not by structure (off one, a field effect), and here the state's
  // rounding: refused, saying so. Before: "isn't resolved: 6.1622e-27 … at best to 6.16e-27", a
  // numerical failure's words
  {
    const d = { ...saltCell({ V: 0.1, grid: { hmin: 1e-7, hmax: 2e-7 } }), ports: [port('pa', 'a', 0), port('pb', 'b', 0.1)] };
    const { z } = y0(d);
    assert.ok(!z.points[0].ok && /^Y_left,right at ω = 0 rad\/s isn't resolved: no dc path reaches left's conduction from right, so the two couple through the field alone \(across a blocking face or a capacitor\), which moves a dc current only off equilibrium: at an equilibrium it is 0, and here it reads .* the state's rounding.*take Y at a small ω > 0$/.test(z.points[0].reason), z.points[0].reason);
    // (without the ports each terminal is alone: every entry exactly 0)
    const two = y0(saltCell({ V: 0.1, grid: { hmin: 1e-7, hmax: 2e-7 } })).z;
    assert.ok(two.points[0].ok && [...two.Y.re].every((v) => v === 0), two.points[0].reason);
  }
  // A leaky face (Na⁺ by a conductance G) is a dc path, however weak: G = 1e-20 S/m² reads −G to 1e-6
  // between the two baths; beside the ports 1e-12 reads −G, and 1e-23, which the readings resolve to
  // 2e-26 only, is refused as unresolved, neither zeroed nor blamed on the field (1e-20 there sits at
  // the line, 2e-6 of itself, and goes either way with the last digit of V_T)
  for (const [G, ports, want] of [[1e-20, false, -1e-20], [1e-12, true, -1e-12], [1e-23, true, null]]) {
    const d = saltCell({ V: 0.1, grid: { hmin: 1e-7, hmax: 2e-7 } });
    d.interfaces[0].species['Na+'] = { type: 'conductance', G };
    if (ports) d.ports = [port('pa', 'a', 0), port('pb', 'b', 0.1)];
    const { z } = y0(d), p = z.points[0];
    if (want === null) assert.ok(!p.ok && /^the current at ω = 0 rad\/s \(terminal left, driven at right\) isn't resolved: /.test(p.reason), `G ${G}: ${p.reason}`);
    else {
      assert.ok(p.ok, `G ${G}, ports ${ports}: ${p.reason}`);
      assert.ok(Math.abs(z.Y.re[1] - want) < 1e-6 * Math.abs(want), `G ${G}, ports ${ports}: Y_left,right(0) ${z.Y.re[1]}`);
    }
  }
});

test('a blocking face gives exact Y(0) zeros beside a conducting bath and port', () => {
  const def = saltCell({ V: 0, analytic: false, grid: { hmin: 1e-7, hmax: 2e-7 } });
  // The tap exchanges Na⁺ only with the left region. The right bath has no DC return path across
  // the face, even while the tap and left bath exchange a nonzero current.
  def.ports = [{ name: 'tap', region: 'a', from: 0.3e-6, to: 0.7e-6, V: 0, terminal: 'Na+',
    species: { 'Na+': { type: 'conductance', G: 1e3 } }, offset: VT * Math.log(0.01) }];
  const model = compile(def), rest = solve(model, null);
  assert.ok(rest.ok, rest.reason);
  const names = ['left', 'right', 'tap'];
  const z = impedance(model, rest.state, { terminals: names, omegas: [0] });
  assert.ok(z.ok, z.points[0].reason);
  const currentsAt = (drive, v) => {
    const s = solve(model, rest.state, { V: { ...rest.state.controls.V, [drive]: v } });
    assert.ok(s.ok, s.reason);
    return solution(model, s.state).terminals;
  };
  for (const [col, drive] of names.entries()) {
    const h = 1e-3, plus = currentsAt(drive, h), minus = currentsAt(drive, -h);
    for (const [row, response] of names.entries()) {
      const slope = (plus[response].current - minus[response].current) / (2 * h);
      const entry = row * names.length + col;
      const label = `Y_${response},${drive}(0)`;
      if (response === 'right' || drive === 'right') {
        assert.equal(z.Y.re[entry], 0, label);
        assert.ok(Math.abs(slope) < 1e-12, `${label}: steady difference ${slope}`);
      } else {
        assert.ok((drive === response ? slope : -slope) > 1e-4, `${label}: steady difference ${slope}`);
        assert.ok(Math.abs(z.Y.re[entry] - slope) <= 1e-8 * Math.abs(slope),
          `${label}: ${z.Y.re[entry]} vs steady difference ${slope}`);
      }
      assert.equal(z.Y.im[entry], 0, label);
    }
  }
});

test('a held current through rate links at a strictly neutral (ε = 0) \'bulk\' end: the projected jump agrees with a fast ramp', (t) => {
  // The base of bulk-advance.test.js at ε = 0, its right end 'bulk' (a pinned plate is refused beside
  // ε = 0: it needs a diffuse layer), every carrier there passed at a rate. A consistent t0⁺ exists:
  // the amounts kept, φ̂ arranges so the current is I through every cut (each box neutral), and V is
  // the link's law at the end box's amounts. The terminal's only storage is that box's charge, held
  // neutral: identically 0. But the link's outside level is a readback with no node, so the terminal
  // wasn't called chargeless, its storage target (charge unchanged) repeated neutrality, and nothing set
  // V̂: every held-current jump and every jump behind R was refused, "singular Schur complement … ramp
  // the drive", and for a velocity the ramp it names underflowed too ("step size underflows at t=1.5e-28")
  const T = 300, W = 2e-6, NA = units.perCm3(1e16), si = semiconductor('Si');
  const base = (right) => ({ T, species: si.species, materials: { Si: { ...si.materials.Si, epsr: 0 } }, regions: [{ name: 'base', material: 'Si', length: W, acceptors: NA }],
    contacts: { left: { V: 0, terminal: 'h+', phi: 'bulk', species: { 'h+': 'equilibrium', 'e-': { type: 'equilibrium', offset: -0.1 } } }, right: { V: 0, terminal: 'h+', phi: 'bulk', species: right } }, grid: { hmin: 5e-9, hmax: 50e-9 } });
  const ok = (r, what) => { assert.equal(r.ok, true, `${what}: ${r.reason}`); return r; };
  const close = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} against ${b} (${a / b - 1})`);
  for (const [label, right] of Object.entries({
    'h+ by a conductance': { 'h+': { type: 'conductance', G: 1e3 }, 'e-': 'blocked' },
    'h+ by a velocity': { 'h+': { type: 'velocity', v: 1e3 }, 'e-': 'blocked' },
    'h+ by a conductance, e- by a velocity': { 'h+': { type: 'conductance', G: 1e3 }, 'e-': { type: 'velocity', v: 1e3, offset: 0 } },
    'both by a velocity': { 'h+': { type: 'velocity', v: 1e3 }, 'e-': { type: 'velocity', v: 1e3, offset: 0 } },
  })) {
    const dev = compilePublic(base(right)), s2 = ok(dev.solve({ V: { right: 0.02 } }), label), s3 = ok(dev.solve({ from: s2, V: { right: 0.03 } }), label);
    const I2 = s2.terminals.right.current, I3 = s3.terminals.right.current;
    // One fixed step leaves the projected t0⁺ sample in history, before integration can correct it.
    const end = 1e-16;
    const early = ok(dev.advance({ from: s2, by: end, step: end, I: { right: I3 } }), `${label}: first step`);
    assert.equal(early.diagnostics.accepted, 1);
    assert.equal(early.state.impulses.length, 1);
    const { u, uLo, V: driveSample, time } = early.state.history.previous;
    assert.equal(time, s2.state.time ?? 0);
    const projected = solution(ownerOf(early).model, { ...early.state, u, uLo, driveSample, time, terminals: undefined });
    const fastRamp = ok(dev.advance({ from: s2, by: end,
      I: { right: { t: [0, 1e-4 * end, end], values: [I2, I3, I3] } },
    }), `${label}: fast ramp`);
    assert.equal(fastRamp.state.impulses?.length ?? 0, 0);
    const difference = Math.abs(projected.terminals.right.V - fastRamp.terminals.right.V);
    const reading = `${label}: V(t0⁺) ${projected.terminals.right.V}, fast ramp V(${end} s) ${fastRamp.terminals.right.V}, gap ${difference} V`;
    assert.ok(difference < 1e-12, reading);
    t.diagnostic(reading);

    // (the base relaxes in ~1e-12 s: at 1 ns each run is the steady state at 0.03 V)
    const jump = ok(dev.advance({ from: s2, by: 1e-9, I: { right: I3 } }), `${label}: a held current's jump`);
    close(jump.terminals.right.V, 0.03, 1e-8, `${label}: held at its current, the voltage`);
    const ramp = ok(dev.advance({ from: s2, by: 1e-9, I: { right: { t: [0, 1e-10, 1e-9], values: [I2, I3, I3] } } }), `${label}: a ramp to a held current`);
    close(ramp.terminals.right.V, 0.03, 1e-8, `${label}: ramped to its current, the voltage`);
    const R = 1e-4, behind = ok(dev.advance({ from: s2, by: 1e-9, V: { right: 0.03 + R * I3 }, R: { right: R } }), `${label}: behind R`);
    close(behind.terminals.right.V, 0.03, 1e-8, `${label}: behind R, the voltage`);
    close(behind.terminals.right.current, I3, 1e-8, `${label}: behind R, the current`);
  }
});
