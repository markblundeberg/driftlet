// Impedance profiles (src/api.js impedance's profiles: true; src/impedance.js, src/mode-shapes.js):
// each point's response in the result's readouts, per volt of the excited terminal's δV, against
// finite-length diffusion's closed form, against the current the point reports (no theory), against
// the same response driven by a current, and against 1.x's profiles on demos/impedance.html's cell.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';
import { bath, aqueous, metal, ohmic } from '../src/kit.js';
import { readFileSync } from 'node:fs';

const T = 298.15, RT = R * T, L = 20e-6, c0 = 10;
const lib = aqueous(['Ag+', 'NO3-'], { epsr: 0 });
const { D: Dp } = lib.materials.water.species['Ag+'], { D: Dm } = lib.materials.water.species['NO3-'];
const Ds = (2 * Dp * Dm) / (Dp + Dm), tMinus = Dm / (Dp + Dm); // the salt's ambipolar D; nitrate's transference number
const silver = (more = {}) => ({ V: 0, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk', ...more });
// A silver electrode at x = 0 facing a stagnant layer of 10 mM AgNO₃, strictly neutral, its far end a
// bath that holds the salt at c0 (a silver reference reads its V): finite-length diffusion.
const layer = (grid = { hmin: 2e-9, hmax: 0.1e-6 }, left = silver()) => ({
  T, library: [lib], regions: [{ name: 'layer', material: 'water', length: L, c0: { 'NO3-': c0 } }],
  contacts: { left, right: bath({ 'Ag+': c0, 'NO3-': c0 }, { reference: 'Ag+', V: 0 }) }, grid,
});
const cx = {
  mul: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]],
  div: (a, b) => { const m = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m]; },
  abs: (a) => Math.hypot(a[0], a[1]),
  sub: (a, b) => [a[0] - b[0], a[1] - b[1]],
  add: (a, b) => [a[0] + b[0], a[1] + b[1]],
  sinh: ([x, y]) => [Math.sinh(x) * Math.cos(y), Math.cosh(x) * Math.sin(y)],
  cosh: ([x, y]) => [Math.cosh(x) * Math.cos(y), Math.sinh(x) * Math.sin(y)],
};
const at = (a, g) => [a.re[g], a.im[g]];

test('a stagnant layer before a fixed bulk: δc(x) = δc(0)·sinh(k(L − x))/sinh(kL), k = √(iω/D), δc(0) from the current the point reports, second order in the grid', () => {
  // Strictly neutral binary salt: δc obeys iωδc = D_s δc'' exactly, D_s = 2D₊D₋/(D₊ + D₋), with
  // δc(L) = 0 at the bath. Nitrate is blocked at the silver, so there δJ₊ = δi/F and
  // −D_s δc'(0) = t₋·δi/F, t₋ = D₋/(D₊ + D₋): δc(x) = t₋·Y·sinh(k(L − x))/(F·D_s·k·cosh(kL)) per
  // volt, its size tied to the Y the point reports, its shape and phase to the closed form. ωτ
  // (τ = L²/D_s) from 0.1 (|kL| 0.3: nearly linear) through 10 to 1000 (|kL| 32: gone within L/2).
  // Both ions' c, each through its own store (Ag⁺'s at x = 0 a held box's, read through its hold's
  // level, which moves with the drive). On uniform grids of 40 and 20 nm the largest error over the
  // nodes falls 4.00-fold at each ω (measured: 6.7e-8, 4.8e-6, 5.0e-4 of |δc(0)| on the coarse one),
  // and Richardson's extrapolation is within 1e-14, 8e-12 and 9e-8 of the closed form. (A phase off
  // by a conjugate, or a profile per δV̂ instead of per volt, misses by order 1.)
  const tau = (L * L) / Ds, omega = [0.1, 10, 1000].map((w) => w / tau);
  const runs = [40e-9, 20e-9].map((h) => {
    const dev = compile(layer({ hmin: h, hmax: h })), rest = dev.solve();
    assert.ok(rest.ok, rest.reason);
    const r = dev.impedance({ from: rest, terminal: 'left', omega, profiles: true });
    assert.ok(r.ok, r.reason);
    return { x: dev.x, r };
  });
  omega.forEach((w, q) => {
    const k = [Math.sqrt(w / (2 * Ds)), Math.sqrt(w / (2 * Ds))], kL = [k[0] * L, k[1] * L]; // √(iω/D)
    const theory = (Y, x) => cx.mul(cx.div(cx.mul([tMinus / (F * Ds), 0], Y), cx.mul(k, cx.cosh(kL))), cx.sinh([k[0] * (L - x), k[1] * (L - x)]));
    for (const sp of ['Ag+', 'NO3-']) {
      // each run's error at the coarse grid's nodes (every second fine one), over |δc(0)|
      const errors = runs.map(({ x, r }, j) => {
        const Y = [r.Y.re[q], r.Y.im[q]], c = r.points[q].profile.c[sp], s = cx.abs(theory(Y, 0));
        return Array.from(runs[0].x, (xx, g) => cx.div(cx.sub(at(c, g << j), theory(Y, xx)), [s, 0]));
      });
      let e1 = 0, e2 = 0, rich = 0;
      errors[0].forEach((e, g) => {
        const f = errors[1][g];
        e1 = Math.max(e1, cx.abs(e)); e2 = Math.max(e2, cx.abs(f));
        rich = Math.max(rich, cx.abs(cx.sub(cx.mul([4 / 3, 0], f), cx.mul([1 / 3, 0], e))));
      });
      const what = `ωτ ${(w * tau).toPrecision(3)}, ${sp}`;
      assert.ok(e1 < 1e-3, `${what}: δc off the closed form by ${e1} of δc(0) on 40 nm`);
      assert.ok(e1 / e2 > 3.9 && e1 / e2 < 4.1, `${what}: second order (${e1}, ${e2})`);
      assert.ok(rich <= 1e-6, `${what}: Richardson's extrapolation off the closed form by ${rich} of δc(0)`);
    }
    // μ̄ and c are one response: δμ̄(Ag⁺) + δμ̄(NO₃⁻) = 2RT·δc/c0 at every node (φ cancels; ideal, at a uniform rest)
    const p = runs[1].r.points[q].profile, c = p.c['Ag+'], big = (2 * RT / c0) * Math.max(...Array.from(c.re, (_, g) => cx.abs(at(c, g))));
    Array.from(c.re).forEach((_, g) => {
      const d = cx.sub([p.mu['Ag+'].re[g] + p.mu['NO3-'].re[g], p.mu['Ag+'].im[g] + p.mu['NO3-'].im[g]], [(2 * RT / c0) * c.re[g], (2 * RT / c0) * c.im[g]]);
      assert.ok(cx.abs(d) < 1e-11 * big, `ωτ ${(w * tau).toPrecision(3)}, node ${g}: δμ̄₊ + δμ̄₋ − 2RT·δc/c0 = ${d}`);
    });
  });
  // at the bath δc = 0 (its box held there); at ωτ = 1000 δc(L/2) is e^(−Re k·L/2) = e^−11.2 of δc(0),
  // to 2.3% of itself on 20 nm cells (the discrete decay rate's error over 11 e-foldings)
  const { x, r } = runs[1], far = r.points[2].profile.c['Ag+'], mid = x.findIndex((v) => v >= L / 2);
  assert.ok(cx.abs(at(far, x.length - 1)) <= 1e-12 * cx.abs(at(far, 0)), 'δc at the bath');
  const decay = cx.abs(at(far, mid)) / cx.abs(at(far, 0)), e = Math.exp(-Math.sqrt(omega[2] / (2 * Ds)) * (L / 2));
  assert.ok(Math.abs(decay / e - 1) < 0.05, `ωτ 1000: |δc(L/2)/δc(0)| ${decay} vs ${e}`);
});

test('no theory: the driven terminal\'s δV is the drive, its δμ̄ at the electrode δV·zF, the face flux times F the point\'s current, the same profile driven by a current', () => {
  // Per volt of δV at the excited terminal, both ways it is driven. The current through x = 0 from the
  // profile alone: Ag⁺'s flux across the first segment, at rest −(D₊c0/RT)·Δδμ̄/h (the rest is
  // uniform, so any consistent flux reads this to second order in h·k), plus what its first half-cell
  // stores, iω·δc·h/2; nitrate blocked; strictly neutral, no displacement. Equal to the point's Y
  // (measured within 1e-12: the discrete flux at a uniform rest is this one exactly). Driven by its
  // current, per volt, the profile is the voltage-held one to 3e-14 of each panel's largest.
  const dev = compile(layer()), rest = dev.solve();
  const omega = [3, 300, 3e4];
  const byV = dev.impedance({ from: rest, terminal: 'left', omega, profiles: true });
  const open = dev.solve({ from: rest, I: { left: 0 } });
  assert.ok(open.ok, open.reason);
  const byI = dev.impedance({ from: open, terminal: 'left', omega, profiles: true });
  assert.ok(byV.ok && byI.ok, byV.reason ?? byI.reason);
  const h = dev.x[1] - dev.x[0];
  omega.forEach((w, q) => {
    const Y = [byV.Y.re[q], byV.Y.im[q]];
    for (const [how, r] of [['held at V', byV], ['held at I', byI]]) {
      const p = r.points[q].profile;
      assert.deepEqual([p.terminals.left.V.re, p.terminals.left.V.im], [1, 0], `${how}: the driven terminal's δV is the drive`);
      assert.ok(cx.abs(cx.sub(cx.div(at(p.mu['Ag+'], 0), [F, 0]), [1, 0])) < 1e-12, `${how}, ω ${w}: δμ̄(Ag⁺)/F at the silver ${at(p.mu['Ag+'], 0)} per volt`);
      const mu = p.mu['Ag+'], c = p.c['Ag+'];
      const flux = [(-Dp * c0 / RT) * (mu.re[1] - mu.re[0]) / h, (-Dp * c0 / RT) * (mu.im[1] - mu.im[0]) / h];
      const stored = cx.mul([0, w * h / 2], at(c, 0));
      const I = [F * (flux[0] + stored[0]), F * (flux[1] + stored[1])];
      assert.ok(cx.abs(cx.sub(I, Y)) <= 1e-10 * cx.abs(Y), `${how}, ω ${w}: F·(flux + storage) at the face ${I} vs Y ${Y}`);
    }
    // one response: driven by its current, per volt of the δV it makes, it is the voltage-held one
    const a = byV.points[q].profile, b = byI.points[q].profile;
    for (const sp of ['Ag+', 'NO3-']) {
      for (const key of ['c', 'mu']) {
        const s = Math.max(...a[key][sp].re.map((_, g) => cx.abs(at(a[key][sp], g))));
        a[key][sp].re.forEach((_, g) => assert.ok(cx.abs(cx.sub(at(a[key][sp], g), at(b[key][sp], g))) <= 1e-12 * s, `ω ${w}: ${key} ${sp} at node ${g}: ${at(a[key][sp], g)} (V) vs ${at(b[key][sp], g)} (I)`));
      }
    }
    assert.deepEqual([a.terminals.right.V.re, a.terminals.right.V.im], [0, 0], 'the other terminal, held, at AC ground');
  });
  // Behind a series resistance R the unit is the source's volt, as Y's is: the terminal's own δV is
  // 1 − R·Y, and the profile the voltage-held one times that (measured 3e-15 apart)
  const Rs = 1e-4, byR = dev.impedance({ from: dev.solve({ from: rest, R: { left: Rs } }), terminal: 'left', omega, profiles: true });
  assert.ok(byR.ok, byR.reason);
  omega.forEach((w, q) => {
    const p = byR.points[q].profile, a = byV.points[q].profile, drop = cx.sub([1, 0], cx.mul([Rs, 0], [byR.Y.re[q], byR.Y.im[q]]));
    assert.ok(cx.abs(cx.sub([p.terminals.left.V.re, p.terminals.left.V.im], drop)) < 1e-12, `behind R, ω ${w}: the terminal's δV ${JSON.stringify(p.terminals.left.V)} vs 1 − R·Y ${drop}`);
    for (const key of ['c', 'mu']) for (const sp of ['Ag+', 'NO3-']) {
      const s = Math.max(...Array.from(a[key][sp].re, (_, g) => cx.abs(at(a[key][sp], g))));
      Array.from(a[key][sp].re).forEach((_, g) => assert.ok(cx.abs(cx.sub(at(p[key][sp], g), cx.mul(at(a[key][sp], g), drop))) <= 1e-12 * s, `behind R, ω ${w}: ${key} ${sp} at node ${g}`));
    }
  });
});

test('demos/impedance.html\'s cell: every number its spatial panels draw, against 1.x\'s profiles at its frequencies', () => {
  // The page's Ag | 10 mM AgNO₃ | Ag, 20 µm, strictly neutral, excited at the right: δμ̄ and δc per node
  // per volt, at the spectrum's 29 frequencies (10 mHz to 100 kHz) and the slider's two ends. A second
  // route: 1.x's linear solve (GMRES on its own assembly). Measured: within 1.6e-10 of each panel's
  // largest value (1.x's own relError reaches 1.6e-8 here; Z agrees to 1.3e-12). 1.x's profiles are
  // 1.26's, recorded to 12 digits in fixtures/v126.json (fixtures/v126.mjs: the same cell in 1.x's
  // build, its two silver ends 'equilibrium' in Ag⁺, NO₃⁻ blocked).
  const one = JSON.parse(readFileSync(new URL('./fixtures/v126.json', import.meta.url), 'utf8')).impedanceProfiles;
  const dev = compile({ T, library: [lib], regions: [{ name: 'water', material: 'water', length: L, c0: { 'NO3-': c0 } }], contacts: { left: silver(), right: silver() }, grid: { hmin: 10e-9, hmax: 0.5e-6 } });
  const f = [...Array.from({ length: 29 }, (_, k) => 10 ** (-2 + k * 0.25)), 10 ** 5];
  // (to the last bit or so: 10 ** x rounds differently on node 24 and 26 than on 22, where 1.26's were
  // recorded, 0.05623413251903491 against 0.056234132519034905; CI on 1fe16fd)
  assert.equal(one.f.length, f.length);
  one.f.forEach((x, k) => assert.ok(Math.abs(x - f[k]) <= 4e-16 * f[k], `f[${k}]: 1.26's ${x}, now ${f[k]}`));
  const old = one, now = dev.impedance({ from: dev.solve(), f, profiles: true });
  assert.ok(now.ok, now.reason);
  assert.equal(old.profiles.length, f.length);
  f.forEach((fq, q) => {
    const a = old.profiles[q], b = now.points[q].profile;
    for (const [what, u, v] of [['phi', a.phi, b.phi], ...['mu', 'c'].flatMap((key) => ['Ag+', 'NO3-'].map((sp) => [`${key} ${sp}`, a[key][sp], b[key][sp]]))]) {
      const s = Math.max(...v.re.map((_, g) => cx.abs(at(v, g))));
      let worst = 0;
      v.re.forEach((_, g) => { worst = Math.max(worst, cx.abs(cx.sub(at(u, g), at(v, g))) / s); });
      assert.ok(worst <= 1e-8, `${fq} Hz, ${what}: 2.0 off 1.x by ${worst} of its largest`);
    }
  });
});

test('a profile is plain data: it posts out of a Worker; a face\'s stores and a plate\'s charge, per volt both ways driven', () => {
  // A platinum electrode with a double layer and a redox couple, against a bath, about its
  // open-circuit rest: driven by its current and by its voltage the profile per volt is one, every
  // leaf (the face's diffuse excesses and the electrode's charge by name; measured 1e-15 apart, of
  // each leaf's largest), and structuredClone (what postMessage does) keeps every number. The metal's
  // electrons at the left contact move with δV: δμ̄(e⁻) = −F per volt.
  const dev = compile({
    T, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 10e-9, hmax: 2e-6 },
  });
  const open = dev.solve({ I: { left: 0 } });
  assert.ok(open.ok, open.reason);
  const held = dev.solve({ from: open, V: { left: open.terminals.left.V } });
  const f = [1, 1e3], byI = dev.impedance({ from: open, terminal: 'left', f, profiles: true }), byV = dev.impedance({ from: held, terminal: 'left', f, profiles: true });
  assert.ok(byI.ok && byV.ok, byI.reason ?? byV.reason);
  const copy = structuredClone(byI.points);
  f.forEach((_, q) => {
    const a = byV.points[q].profile, b = byI.points[q].profile;
    const leaves = [['phi', a.phi, b.phi], ['mu e-', a.mu['e-'], b.mu['e-']], ['electrode charge', a.electrodes['Pt|water'].charge, b.electrodes['Pt|water'].charge]];
    for (const sp of ['K+', 'Cl-', 'Fe3+', 'Fe2+']) leaves.push([`c ${sp}`, a.c[sp], b.c[sp]], [`mu ${sp}`, a.mu[sp], b.mu[sp]], [`excess ${sp}`, a.interfaces['Pt|water'].diffuse.right.excess[sp], b.interfaces['Pt|water'].diffuse.right.excess[sp]]);
    for (const [what, u, v] of leaves) {
      const U = u.re.length === undefined ? { re: [u.re], im: [u.im] } : u, W = v.re.length === undefined ? { re: [v.re], im: [v.im] } : v;
      const s = Math.max(...Array.from(U.re, (_, g) => (Number.isNaN(U.re[g]) ? 0 : cx.abs(at(U, g)))));
      Array.from(U.re).forEach((re, g) => { if (!Number.isNaN(re)) assert.ok(cx.abs(cx.sub(at(U, g), at(W, g))) <= 1e-11 * s, `${f[q]} Hz, ${what} [${g}]: ${at(U, g)} (V) vs ${at(W, g)} (I)`); });
    }
    for (const [how, pr] of [['V', a], ['I', b]]) assert.ok(cx.abs(cx.sub(at(pr.mu['e-'], 0), [-F, 0])) < 1e-12 * F, `held at ${how}: δμ̄(e⁻) at the contact ${at(pr.mu['e-'], 0)}`);
    assert.deepEqual(copy[q].profile.mu['Fe3+'].re, b.mu['Fe3+'].re);
    assert.deepEqual(copy[q].profile.electrodes, b.electrodes);
  });
});

test('a blocking plate, driven by its voltage and by its current: its charge per volt is C·(δV − δφ at its edge), and iω times it is Y', () => {
  // Symmetric 1 mM salt between two capacitive plates (C = 0.2 F/m²), 1 µm, at rest; the left plate
  // held at its current, so its charge is a readout of the profile (its row's storage): nothing
  // crosses a plate, so the current into it is iω·δQ, exactly, and the plate's law reads δQ =
  // C·(δV − δφ_edge). Both measured within 7e-15; at 1 kHz δQ is 0.02663 F/m² per volt, the cell's
  // series capacitance (Bazant–Thornton–Ajdari's 0.0265, impedance-devices.test.js).
  const salt = { T, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'A-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 78.4, species: { 'K+': { D: 1e-9, mu0: 0 }, 'A-': { D: 1e-9, mu0: 0 } } } },
    regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: { 'K+': 1, 'A-': 1 } }],
    contacts: { left: { V: 0, capacitance: { C: 0.2, zeroCharge: 0 } }, right: { V: 0, capacitance: { C: 0.2, zeroCharge: 0 } } }, grid: { hmin: 2e-9, hmax: 2e-9 } };
  // Held at its voltage, the plate's charge is the readback's (its Mq stencils, with the drive's part);
  // held at its current, its row's storage: two routes, the same per volt about the same rest (1e-15).
  const dev = compile(salt), held = dev.solve(), rest = dev.solve({ from: held, I: { left: 0 } });
  assert.ok(held.ok && rest.ok, held.reason ?? rest.reason);
  const omega = [1e3, 1e6, 1e8];
  const byI = dev.impedance({ from: rest, terminal: 'left', omega, profiles: true }), byV = dev.impedance({ from: held, terminal: 'left', omega, profiles: true });
  assert.ok(byI.ok && byV.ok, byI.reason ?? byV.reason);
  omega.forEach((w, q) => {
    for (const [how, r] of [['I', byI], ['V', byV]]) {
      const p = r.points[q].profile, Q = [p.terminals.left.charge.re, p.terminals.left.charge.im], Y = [r.Y.re[q], r.Y.im[q]];
      assert.ok(cx.abs(cx.sub(cx.mul([0, w], Q), Y)) <= 1e-12 * cx.abs(Y), `held at ${how}, ω ${w}: iω·δQ ${cx.mul([0, w], Q)} vs Y ${Y}`);
      const law = cx.mul([0.2, 0], cx.sub([1, 0], at(p.phi, 0)));
      assert.ok(cx.abs(cx.sub(Q, law)) <= 1e-12 * cx.abs(Q), `held at ${how}, ω ${w}: δQ ${Q} vs C·(δV − δφ_edge) ${law}`);
      // (the right plate, held at AC ground, carries the opposite charge: nothing else stores it)
      const QR = [p.terminals.right.charge.re, p.terminals.right.charge.im];
      assert.ok(cx.abs(cx.add(Q, QR)) <= 1e-10 * cx.abs(Q), `held at ${how}, ω ${w}: the right plate's δQ ${QR} against ${Q}`);
    }
    const a = byV.points[q].profile.terminals.left.charge, b = byI.points[q].profile.terminals.left.charge;
    assert.ok(cx.abs(cx.sub([a.re, a.im], [b.re, b.im])) <= 1e-12 * cx.abs([a.re, a.im]), `ω ${w}: the plate's charge held at V ${JSON.stringify(a)} and at I ${JSON.stringify(b)}`);
  });
});

test('profiles is a boolean, and the raw solver hook is refused by name', () => {
  const dev = compile(layer({ hmin: 0.5e-6, hmax: 0.5e-6 })), rest = dev.solve();
  assert.throws(() => dev.impedance({ from: rest, f: [1], profiles: 'yes' }), /profiles is true or false/);
  assert.throws(() => dev.impedance({ from: rest, f: [1], numerics: { response: () => {} } }), /numerics\.response.*profiles: true/);
  // (off by default: no profile computed or carried)
  assert.equal(dev.impedance({ from: rest, f: [1] }).points[0].profile, undefined);
});
