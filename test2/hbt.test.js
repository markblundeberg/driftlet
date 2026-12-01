// A graded-base heterojunction bipolar transistor on 2.0 (1.x's test/demos.test.js on demos/hbt.html,
// whose page theory it ports): Al_xGa₁₋ₓAs graded across a p-type base, so the conduction band
// tilts and the electrons cross the base in a quasi-field. Kroemer's (1954) transit time for a base
// of width W whose quasi-field drops the electrons' potential by η kT across it is
//   τ_B = (W²/D) [1/η − (1 − e^{−η})/η²]   (W²/2D at η = 0),
// η the conduction band's drop less the change in ln N_c, both linear across the base.
//
// 2.0 differs from 1.x here in spelling: 1.x's alloy() became a graded region (grade: { species,
// epsr }, profiles in device x), written out below as alloy() wrote it, each value linear in the
// composition and the alignment (the conduction band 62% of the gap's change) folded into
// Al₀.₃GaAs's μ°; the stack is plain regions, the base contact a port by name, and the regions'
// names come from the definition (dev.definition.regions), a result no longer carrying them. The
// transit time reads the electrons' flux along x (B7's r.flux), checked here against the collector's
// terminal current, where the electrons alone carry it. On 1 Dec 2026 2.0's τ_B was Kroemer's to
// 1.6e-3 at V_BE 1.1 V, every grading (the page says 0.4%). Each
// cold solve took ~6 s (the steady policy's ramp, 132 stages here) where 1.x's took ~0.2 s; from a
// secant predictor (steady.js, loose-ends 3 item 5) 10 stages, ~0.8 s. Each grading is solved cold
// once and the other V_BE reached from it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY as F, GAS_CONSTANT } from '../src2/index.js';
import { ohmic, semiconductor } from '../src2/kit.js';

const T = 300, VT = (GAS_CONSTANT * T) / F, X = 0.3;
// The alloy's ends: GaAs from the library, and Al₀.₃GaAs from it (docs/data.md's estimates). The
// electrons in the p-type base move at a minority carrier's mobility, 2000 cm²/(V·s), at both ends.
const gaas = semiconductor('GaAs', { T }), A = gaas.materials.GaAs;
const Dn = 2000e-4 * VT, mass = (x) => 0.067 + 0.083 * x;
A.species['e-'] = { ...A.species['e-'], D: Dn };
const B = { epsr: 13.1 - 3 * X, cRef: A.species['e-'].cRef * Math.pow(mass(X) / mass(0), 1.5), gap: units.eV(1.424 + 1.247 * X) };
// how the two line up: e⁻'s standard level 62% of the gap's change higher in Al₀.₃GaAs. As 1.x's
// alloy(), the alignment is folded into its μ°: the dipole d = (step − Δμ°_e)/(z_e F), μ°_i + z_i F d.
const d = (units.eV(0.62 * 1.247 * X) - (0 - A.species['e-'].mu0)) / -F;
const muB = { 'e-': 0 - F * d, 'h+': B.gap + F * d };
const WB = units.nm(100), NA = units.perCm3(1e18), tauN = 0.5e-9;

// The grading g (eV) is the gap's drop across the base: positive, the aluminium is at the emitter
// side (x_E = g/1.247); negative, at the collector side.
const ends = (g) => (g >= 0 ? [g / 1.247, 0] : [0, -g / 1.247]);
const lerp = (a, b, f) => a + (b - a) * f;
// a region of GaAs graded from composition f0 to f1 (fractions of X) across [x0, x0 + length]
const alloy = (name, length, [f0, f1], x0, doping) => {
  const p = (a, b) => ({ x: [x0, x0 + length], values: [lerp(a, b, f0), lerp(a, b, f1)] });
  return {
    name, material: 'GaAs', length, ...doping,
    grade: { species: { 'e-': { mu0: p(A.species['e-'].mu0, muB['e-']), cRef: p(A.species['e-'].cRef, B.cRef) }, 'h+': { mu0: p(A.species['h+'].mu0, muB['h+']) } }, epsr: p(A.epsr, B.epsr) },
  };
};
const LEN = [150, 30, 100, 10, 390, 100].map(units.nm), X0 = LEN.map((_, k) => LEN.slice(0, k).reduce((a, b) => a + b, 0));
const hbt = (g, VBE) => {
  const [xE, xC] = ends(g);
  return compile({
    T, library: [gaas],
    regions: [
      alloy('emitter', LEN[0], [1, 1], X0[0], { donors: units.perCm3(5e17) }),
      alloy('emitter grade', LEN[1], [1, xE / X], X0[1], { donors: units.perCm3(5e17) }),
      alloy('base', LEN[2], [xE / X, xC / X], X0[2], { acceptors: NA }),
      alloy('collector grade', LEN[3], [xC / X, 0], X0[3], { donors: units.perCm3(1e16) }),
      { name: 'collector', material: 'GaAs', length: LEN[4], donors: units.perCm3(1e16) },
      { name: 'subcollector', material: 'GaAs', length: LEN[5], donors: units.perCm3(3e17) },
    ],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 2 }) }, // the emitter; the collector at V_CE = 2 V
    // the base contact: the holes held at V_BE across the base
    ports: { base: { region: 'base', terminal: 'h+', species: { 'h+': 'equilibrium' }, V: VBE } },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { GaAs: 1 / (tauN * NA) } }],
    grid: { hmin: units.nm(0.2), hmax: units.nm(5) },
  });
};
// Each grading is its own device: solved cold at V_BE 1.1 V, then at 0.95 and 1.25 V from that state
// (a chain: the drive changes, the device doesn't). → { [V_BE]: { dev, r } }
const VBES = [0.95, 1.1, 1.25];
const runs = (g) => {
  const dev = hbt(g, 1.1), mid = dev.solve();
  assert.ok(mid.ok, `grading ${g}, V_BE 1.1, cold: ${mid.reason}`);
  return Object.fromEntries(VBES.map((V) => {
    const r = V === 1.1 ? mid : dev.solve({ from: mid, V: { base: V } });
    assert.ok(r.ok, `grading ${g}, V_BE ${V}, from 1.1 V: ${r.reason}`);
    return [V, { dev, r }];
  }));
};
const solved = (g, VBE) => {
  const dev = hbt(g, VBE), r = dev.solve();
  assert.ok(r.ok, `grading ${g}, V_BE ${VBE}: ${r.reason}`);
  return { dev, r };
};

// The base transit time τ_B = Q_n / J_C, Q_n the electrons in the neutral base (where p > N_A/2,
// its edges interpolated between nodes), and the neutral base's width.
function transit({ dev, r }) {
  const p = r.c['h+'], n = r.c['e-'], x = r.x, half = 0.5 * NA, base = dev.definition.regions.findIndex((q) => q.name === 'base');
  const gs = [];
  x.forEach((_, g) => r.region[g] === base && p[g] > half && gs.push(g));
  const g0 = gs[0], g1 = gs[gs.length - 1];
  const cross = (a, b) => {
    const t = Math.log(half / p[a]) / Math.log(p[b] / p[a]);
    return { x: x[a] + t * (x[b] - x[a]), n: Math.exp(Math.log(n[a]) + t * Math.log(n[b] / n[a])) };
  };
  const L = cross(g0 - 1, g0), R = cross(g1, g1 + 1);
  let Q = ((L.n + n[g0]) / 2) * (x[g0] - L.x) + ((n[g1] + R.n) / 2) * (R.x - x[g1]);
  for (let g = g0 + 1; g <= g1; g++) Q += ((n[g] + n[g - 1]) / 2) * (x[g] - x[g - 1]);
  return { tau: Q / r.flux['e-'][g1], width: R.x - L.x, from: L.x, to: R.x };
}
const kroemer = (W, eta) => (Math.abs(eta) < 1e-6 ? (W * W) / (2 * Dn) : ((W * W) / Dn) * (1 / eta - (1 - Math.exp(-eta)) / (eta * eta)));
const Nc = (x) => lerp(A.species['e-'].cRef, B.cRef, x / X);
const eta = (g, W) => {
  const [xE, xC] = ends(g);
  return (g / VT - Math.log(Nc(xE) / Nc(xC))) * (W / WB);
};

test('a graded-base HBT: the base transit time is Kroemer\'s at every grading and V_BE, and β rises as τ_B falls', () => {
  const gradings = Array.from({ length: 13 }, (_, k) => -0.12 + 0.02 * k), all = gradings.map(runs);
  for (const VBE of VBES) {
    // the width fitted on the ungraded transistor (τ₀ = W²/2D), then for each grading scaled with
    // its own neutral width
    const flatRun = all[6][VBE], flat = transit(flatRun), W0 = Math.sqrt(2 * Dn * flat.tau);
    // "the width … comes out 3 nm wider than the neutral base"
    assert.ok(W0 - flat.width > 2e-9 && W0 - flat.width < 4e-9, `V_BE ${VBE}: fitted ${W0}, neutral ${flat.width}`);
    // (the flux read along x is the collector's current where the electrons alone carry it)
    const { r } = flatRun, g = r.x.length - 3;
    assert.ok(Math.abs((F * r.flux['e-'][g]) / r.terminals.right.current - 1) < 1e-9, `flux ${F * r.flux['e-'][g]} vs I_C ${r.terminals.right.current}`);
    const pts = gradings.map((grading, k) => {
      const run = all[k][VBE], t = transit(run), W = W0 * (t.width / flat.width), th = kroemer(W, eta(grading, W));
      // "within 0.4% across the whole range, slowed down as well as sped up, at every V_BE"
      assert.ok(Math.abs(t.tau / th - 1) < 0.004, `V_BE ${VBE}, grading ${grading}: τ ${t.tau} vs Kroemer ${th}`);
      const beta = run.r.terminals.right.current / run.r.terminals.base.current;
      // the base current is mostly the electrons recombining on the way across, Q/τ_n: in the
      // neutral base R = n/τ_n, so its share of J_B is β τ_B/τ_n
      const share = (beta * t.tau) / tauN;
      assert.ok(share > 0.48 && share < 0.93, `V_BE ${VBE}, grading ${grading}: recombination's share ${share}`);
      return { tau: t.tau, beta };
    });
    assert.ok(pts.every((p, k) => k === 0 || (p.tau < pts[k - 1].tau && p.beta > pts[k - 1].beta)), 'τ falls and β rises with the grading');
  }
  // a warm solve is the cold one's: V_BE 0.95 on the ungraded device, from 1.1 V and from nothing
  const cold = hbt(0, 0.95).solve(), warm = all[6][0.95].r;
  assert.ok(cold.ok, cold.reason);
  assert.ok(Math.abs(warm.terminals.right.current / cold.terminals.right.current - 1) < 1e-9, `I_C ${warm.terminals.right.current} warm, ${cold.terminals.right.current} cold`);
});

test('the graded base\'s conduction band slopes at up to 1.2 meV/nm, read as the electrons\' standard level, μ°(x) − Fφ', () => {
  const run = solved(0.12, 1.1), { r } = run, t = transit(run);
  // E_c (eV) = −Vstd_e⁻; checked against the grading's μ° and φ at a node mid-base
  const Ec = (x) => -r.Vstd['e-'][r.x.findIndex((v) => v >= x)];
  const gm = r.x.findIndex((v) => v >= X0[2] + WB / 2), f = lerp(0.12 / 1.247 / X, 0, (r.x[gm] - X0[2]) / WB);
  assert.ok(Math.abs(-r.Vstd['e-'][gm] - (lerp(A.species['e-'].mu0, muB['e-'], f) / F - r.phi[gm])) < 1e-9, 'Vstd is μ°/(zF) + φ');
  const slope = ((Ec(t.from + 10e-9) - Ec(t.to - 10e-9)) / (t.to - t.from - 20e-9)) * 1e-9;
  assert.ok(Math.abs(slope - 1.2e-3) < 0.1e-3, `E_c's slope ${slope} eV/nm`);
});

// The cold solve's ramp (steady.js's predictor): from the last accepted point alone, a 1/32 step jumped
// the collector contact's held levels by 2.418 RT while the interior stayed, Newton's first correction
// of the exponential residual was e^Δ − 1 (−10.219 RT for the electrons, −92 for the minority holes,
// which move by +2.42), maxStep damped it to 0.106 and the holes diverged: every 1/32 step failed and
// every 1/64 converged, 132 stages. From the line through the last two points: 10.
test('the HBT\'s cold solve ramps from a secant predictor: 10 stages where the last point alone took 132', () => {
  const r = hbt(0, 1.1).solve();
  assert.ok(r.ok, r.reason);
  assert.ok(r.diagnostics.ramp <= 16, `${r.diagnostics.ramp} ramp stages`);
});
