// dissipation(r) (src2/dissipation.js): where the power goes in a steady state, the second law's book
// (probe.js ledger, check()'s power item) split by mechanism, by place and along x. Each part is
// checked against a closed form computed from the definition alone, and where one exists, against an
// exact identity on a second route (the result's own levels, its reaction rates, level()):
// - resistors: a uniform n-type silicon bar, a copper wire, KCl between two Cl⁻ electrodes at a small
//   current, a silicon spherical shell: I²R, spread as j²/σ;
// - a Butler–Volmer face: i·η, η from level() and from inverting Butler–Volmer;
// - concentration polarization at a supported Fe³⁺/Fe²⁺ electrode: the couple's transport is I times
//   its Nernstian concentration overpotential, RT/F·ln(c ratios), and its profile ρ(x) = J·RT·∇ln c;
// - an ideal-diode solar cell (flat quasi-Fermi levels): the light's input F·G·W·V = bulk
//   recombination + a contact's surface recombination + I·V, each by its closed form;
// - the book: Σ parts = the total = Σ density·volume + Σ sheets on every fixture of the equilibrium
//   claim biased off rest and the stress families (ports, faces' links, Maxwell–Stefan, mixing,
//   adsorption, a spherical shell, gates), every part ≥ 0, no channel left unclassified;
// - refusals: a transient, a copy, a failed result, an impedance's.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, units, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { ohmic, bath, half, aqueous, metal, semiconductor, dissipation, level, check, KitError } from '../src2/kit.js';
import { compile as compileModel } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { split, CHANNEL_KINDS } from '../src2/dissipation.js';
import { claimDevices } from './equilibrium-devices.js';
import { families, rng, hash } from '../bench2/families.js';

const F = FARADAY;
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);
const close = (a, b, tol, what) => assert.ok(rel(a, b) <= tol, `${what}: ${a} against ${b} (${rel(a, b).toExponential(2)}, over ${tol})`);
const partOf = (d, label) => d.parts.find((p) => p.label === label)?.power ?? 0;
// the book's own identities: the parts sum to the total, and so does the profile with its sheets
function sums(d, what) {
  const tol = 1e-12 * d.scale + 1e-300;
  const parts = d.parts.reduce((a, p) => a + p.power, 0);
  const along = d.profile.density.reduce((a, v, g) => a + v * d.profile.volume[g], 0) + d.profile.sheets.reduce((a, s) => a + s.power, 0);
  assert.ok(Math.abs(parts - d.total) <= tol, `${what}: Σ parts ${parts} against the total ${d.total}`);
  assert.ok(Math.abs(along - d.total) <= tol, `${what}: Σ density·volume + Σ sheets ${along} against the total ${d.total}`);
  const book = d.input.reduce((a, x) => a + x.power, 0) - d.total - d.ties - d.out.reduce((a, x) => a + x.power, 0);
  assert.ok(Math.abs(book - d.residual) <= tol, `${what}: input − total − ties − out ${book} against the residual ${d.residual}`);
  for (const p of d.parts) assert.ok(p.power >= -tol, `${what}: ${p.label} is ${p.power} (< 0)`);
  for (const p of d.parts) assert.notEqual(p.mechanism, 'other', `${what}: ${p.label} left unclassified`);
}

// --- resistors

test('a uniform n-type silicon bar: its I²R is all electron transport, spread evenly as j²/σ', () => {
  const T = 300, RT = GAS_CONSTANT * T, Si = semiconductor('Si'), ND = units.perCm3(1e16), L = units.um(10), V = 1e-3;
  const r = compile({ T, library: [Si], regions: [{ name: 'bar', material: 'Si', length: L, donors: ND }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V }) }, grid: { hmin: L / 50, hmax: L / 50 } }).solve();
  const d = dissipation(r);
  sums(d, 'the bar');
  // σ = F²·D·n/RT, n = N_D (the holes, n_i²/N_D, 1e-12 of it); I = σV/L
  const sigma = (F * F * Si.materials.Si.species['e-'].D * ND) / RT, j = (sigma * V) / L;
  close(d.total, (j * j * L) / sigma, 1e-9, 'I²R');
  close(partOf(d, "e⁻ transport in 'bar'"), d.total, 1e-9, "the electrons' share");
  assert.ok(partOf(d, "h⁺ transport in 'bar'") < 1e-9 * d.total, "the holes' share is the minority's");
  assert.equal(d.unit, 'W/m²');
  for (let g = 0; g < r.x.length; g++) close(d.profile.density[g], (j * j) / sigma, 1e-9, `j²/σ at node ${g}`);
  // a mechanism's profile is found by its fields, not by a typeset label (no keyed profile to misspell)
  const electrons = d.byMechanism.find((m) => m.mechanism === 'transport' && m.species === 'e-');
  close(electrons.density[7], (j * j) / sigma, 1e-9, "the electrons' series");
  assert.equal(d.profile.byMechanism, undefined);
  // what leaves at a terminal is −I·V (I into the device): negative where the terminal drives it, and
  // an electrical drive is never input
  assert.deepEqual(d.input, []);
  close(d.out.find((o) => o.terminal === 'right').power, -r.terminals.right.current * V, 1e-12, 'out = −I·V');
  assert.ok(d.out.find((o) => o.terminal === 'right').power < 0, 'a driving terminal: out < 0');
  assert.deepEqual(d.profile.sheets, []);
});

test("a copper wire carrying 1 A/cm²: its conductor's I²R, as j²/σ", () => {
  const L = 1e-3, j = 1e4, cu = metal('Cu'), sigma = cu.materials.Cu.conductor.conductivity;
  const r = compile({ T: 293, library: [cu], regions: [{ name: 'wire', material: 'Cu', length: L }],
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], I: -j }) }, grid: { hmin: L / 20, hmax: L / 20 } }).solve();
  const d = dissipation(r);
  sums(d, 'the wire');
  close(d.total, (j * j * L) / sigma, 1e-12, 'I²R');
  close(partOf(d, "e⁻ transport in 'wire'"), d.total, 1e-12, "the carrier's share");
  for (let g = 0; g < r.x.length; g++) close(d.profile.density[g], (j * j) / sigma, 1e-12, `j²/σ at node ${g}`);
});

test("KCl between two Cl⁻ electrodes: K⁺ blocked, the steady resistance is the anion's alone, RT·L/(F²·D·c), its loss Cl⁻'s", () => {
  // At steady state K⁺ is still, in equilibrium in φ, so Cl⁻'s level falls by 2RT·ln(c_hi/c_lo) and
  // its flux is −2D∇c: j = 2FD|∇c|, the loss j·2RT|∇ln c| = RT·j²/(F²·D·c), j²/κ with κ = F²Dc/RT the
  // anion's conductivity (not KCl's: the cation, blocked, carries nothing). The total, exactly, is
  // j·2RT/F·ln(c_hi/c_lo), c linear about c₀ by ∓jL/(4FD).
  const T = 300, RT = GAS_CONSTANT * T, c0 = 100, L = 100e-6, V = 1e-5, lib = aqueous(['K+', 'Cl-'], { epsr: 0, T });
  const D = lib.materials.water.species['Cl-'].D;
  const ag = (V) => ({ V, terminal: 'Cl-', phi: 'bulk', species: { 'Cl-': { type: 'equilibrium', offset: 0 } } });
  const r = compile({ T, library: [lib], regions: [{ name: 'salt', material: 'water', length: L, c0: { 'K+': c0, 'Cl-': c0 } }],
    contacts: { left: ag(0), right: ag(V) }, grid: { hmin: L / 100, hmax: L / 100 } }).solve();
  const d = dissipation(r);
  sums(d, 'the KCl cell');
  const j = Math.abs(r.terminals.right.current), kappa = (F * F * D * c0) / RT, dc = (j * L) / (4 * F * D);
  close(j, (kappa * V) / L, 1e-6, 'the current, V/R');
  close(d.total, ((j * 2 * RT) / F) * Math.log((c0 + dc) / (c0 - dc)), 1e-9, "j·2RT/F·ln(c_hi/c_lo)");
  close(d.total, (j * j * L) / kappa, 1e-6, 'I²R');
  close(partOf(d, "Cl⁻ transport in 'salt'"), d.total, 1e-12, "Cl⁻'s share");
  for (let g = 0; g < r.x.length; g++) close(d.profile.density[g], (j * j) / kappa, 5e-4, `j²/κ at node ${g}`);
});

test('a silicon spherical shell: I²R through its shells, (1/r₁ − 1/r₂)/(4πσ), its density I²/(σA²) box by box, in W', () => {
  const T = 300, RT = GAS_CONSTANT * T, Si = semiconductor('Si'), ND = units.perCm3(1e16), r0 = units.um(2), L = units.um(10), V = 1e-3;
  const r = compile({ T, library: [Si], geometry: { type: 'spherical', r0 }, regions: [{ name: 'shell', material: 'Si', length: L, donors: ND }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V }) }, grid: { hmin: L / 100, hmax: L / 100 } }).solve();
  const d = dissipation(r);
  sums(d, 'the shell');
  assert.equal(d.unit, 'W');
  const sigma = (F * F * Si.materials.Si.species['e-'].D * ND) / RT, R = (1 / r0 - 1 / (r0 + L)) / (4 * Math.PI * sigma), I = V / R;
  close(d.total, I * I * R, 1e-9, 'I²R');
  // each box's volume, ∫4πr²dr over [x − h/2, x + h/2] (half a box at each end), and its share of
  // ∫ρ dV with ρ = I²/(σA²): (I²/σ)·∫dr/A = (I²/σ)(1/r_lo − 1/r_hi)/(4π), exactly what a segment's
  // power split by each half's ∫dx/A puts there (split by volume, it was 3.4e-3 off at the inner box)
  const h = L / 100;
  for (let g = 1; g < r.x.length - 1; g++) {
    const lo = r0 + r.x[g] - h / 2, hi = r0 + r.x[g] + h / 2, vol = (4 * Math.PI * (hi * hi * hi - lo * lo * lo)) / 3;
    close(d.profile.volume[g], vol, 1e-9, `the box at node ${g}`);
    close(d.profile.density[g], ((I * I) / sigma) * ((1 / lo - 1 / hi) / (4 * Math.PI)) / vol, 1e-9, `the box-averaged density at node ${g}`);
  }
});

// --- an electrode: Butler–Volmer, and concentration polarization

const T25 = 298.15, RT25 = GAS_CONSTANT * T25, VT25 = RT25 / F;
const iron = half('Fe3+ + e- = Fe2+'), cFe = 0.1, salt = 1000, Llayer = 50e-6, k0 = 1e-4;
const ironLib = aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0, T: T25 });
const bulk = { 'K+': salt, 'Cl-': salt + 5 * cFe, 'Fe3+': cFe, 'Fe2+': cFe };
// Pt | 50 µm of 0.1 mM Fe³⁺, 0.1 mM Fe²⁺ in 1 M KCl | the stirred bulk; a bare face, no double layer
const ironCell = () => compile({
  T: T25, library: [ironLib, metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: Llayer, c0: bulk }],
  interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...iron, k0, alpha: 0.5 }] } },
  contacts: { left: ohmic({ carriers: ['e-'] }), right: bath(bulk, { reference: 'Cl-' }) },
  grid: { hmin: Llayer / 200, hmax: Llayer / 200 },
});
const DO = ironLib.materials.water.species['Fe3+'].D, DR = ironLib.materials.water.species['Fe2+'].D, cRef = 1000;
const Ilim = (F * DO * cFe) / Llayer; // Fe³⁺'s limiting current, cathodic
function ironAt(fractions) {
  const dev = ironCell();
  let r = dev.solve({ I: { left: 0 } });
  return fractions.map((f) => (r = dev.solve({ from: r, I: { left: f * Ilim } })));
}
// supported: the couple only diffuses (1 M KCl beside 0.1 mM: its migration ~1e-4 of its flux), at its
// face rate ρ (forward, Fe³⁺ consumed: ρ = −I/F, I into the platinum)
const surface = (rho) => ({ cO: cFe - (rho * Llayer) / DO, cR: cFe + (rho * Llayer) / DR });

test('a Butler–Volmer face: its part is i·η, η from level() (to rounding) and from Butler–Volmer inverted at the closed-form surface (a sheet at the face)', () => {
  for (const r of ironAt([-0.5, -0.9, 0.5])) {
    assert.ok(r.ok, r.reason);
    const d = dissipation(r);
    sums(d, 'the iron cell');
    const rho = r.interfaces['Pt|layer'].rates[0].rate, face = partOf(d, "Fe3+ + e- = Fe2+ at 'Pt|layer'");
    close(rho, -r.terminals.left.current / F, 1e-9, 'the face rate, the current');
    // η: the couple's level at the solution's edge against the platinum's electron voltage there
    const edge = r.region.indexOf(1), metalEdge = edge - 1; // (r.region: each node's region, by index)
    const eta = level(r, iron)[edge] - r.V['e-'][metalEdge];
    close(face, rho * F * eta, 1e-9, 'i·η (level)');
    // and Butler–Volmer at α = ½: ρ = k0·√(c_O c_R)/c_ref · 2 sinh(a/2), a = Fη/RT
    const { cO, cR } = surface(rho), a = 2 * Math.asinh(rho / ((2 * k0 * Math.sqrt(cO * cR)) / cRef));
    close(face, rho * a * RT25, 2e-3, 'i·η (Butler–Volmer, closed-form surface)');
    const sheet = d.profile.sheets.find((s) => s.label === "Fe3+ + e- = Fe2+ at 'Pt|layer'");
    assert.ok(sheet && sheet.x === r.x[edge] && sheet.power === face && sheet.mechanism === 'reaction' && sheet.equation === 'Fe3+ + e- = Fe2+' && sheet.interface === 'Pt|layer', "the face's part is a sheet at the face, with its fields");
  }
});

test("concentration polarization: the couple's transport is I × RT/F·ln(c ratios) (its Nernstian overpotential), its profile J·RT·∇ln c box by box", () => {
  for (const r of ironAt([-0.5, -0.9, 0.5])) {
    const d = dissipation(r), rho = r.interfaces['Pt|layer'].rates[0].rate, { cO, cR } = surface(rho);
    const O = partOf(d, "Fe³⁺ transport in 'layer'"), R = partOf(d, "Fe²⁺ transport in 'layer'");
    // exactly, by telescoping: a constant flux ρ through the layer, so its loss is ρ·(the drop in μ̄
    // from the face's edge to the bath)
    const edge = r.region.indexOf(1), last = r.x.length - 1;
    // (Fe³⁺ runs in from the bath at ρ, Fe²⁺ out to it)
    close(O, rho * (r.mu['Fe3+'][last] - r.mu['Fe3+'][edge]), 1e-9, "Fe³⁺: ρ·Δμ̄ (the result's levels)");
    close(R, rho * (r.mu['Fe2+'][edge] - r.mu['Fe2+'][last]), 1e-9, "Fe²⁺: ρ·Δμ̄ (the result's levels)");
    // and the closed form, from the definition alone
    close(O, rho * RT25 * Math.log(cFe / cO), 2e-3, 'Fe³⁺: ρ·RT·ln(c_b/c_s)');
    close(R, rho * RT25 * Math.log(cR / cFe), 2e-3, 'Fe²⁺: ρ·RT·ln(c_s/c_b)');
    const I = -r.terminals.left.current, etaConc = VT25 * (Math.log(cFe / cO) + Math.log(cR / cFe));
    close(O + R, I * etaConc * Math.sign(rho) * Math.sign(I), 2e-3, 'I·η_conc');
    // the supporting ions are still: they dissipate nothing a bar would show
    assert.ok(partOf(d, "K⁺ transport in 'layer'") + partOf(d, "Cl⁻ transport in 'layer'") < 1e-6 * d.total, 'K⁺ and Cl⁻ still');
    // ρ(x) = ρ²·RT·(1/(D_O c_O(x)) + 1/(D_R c_R(x))), c linear from the face, averaged over each
    // interior box [x − h/2, x + h/2]: ∫dx/(c_s + s·(x − x_f)) = ln(c(hi)/c(lo))/s
    const h = Llayer / 200, xf = r.x[edge], sO = rho / DO, sR = -rho / DR; // (Fe³⁺ rising toward the bath, Fe²⁺ falling)
    const avg = (c0, s, lo, hi) => Math.log((c0 + s * (hi - xf)) / (c0 + s * (lo - xf))) / (s * (hi - lo));
    for (let g = edge + 1; g < last; g++) {
      const lo = r.x[g] - h / 2, hi = r.x[g] + h / 2;
      const want = rho * rho * RT25 * (avg(cO, sO, lo, hi) / DO + avg(cR, sR, lo, hi) / DR);
      close(d.profile.density[g], want, 3e-3, `the density at node ${g}`);
    }
  }
});

// --- an ideal-diode solar cell

test("an ideal-diode solar cell: the light's input F·G·W·V is bulk recombination + a contact's surface recombination + I·V, each by its closed form", () => {
  // A 1 µm p-type absorber, its carriers 100× silicon's D (so the quasi-Fermi levels are flat to
  // ~1e-8), between an electron-selective contact (e⁻ held at 0 V, h⁺ blocked) and a hole contact
  // at V (h⁺ held; e⁻ by a surface velocity S, or blocked), lit uniformly at G. Flat levels split by
  // qV everywhere: n·p = n_i²·e^v (v = V/V_T), p = N_A + n; each pair made brings in F·V, each
  // recombined loses F·V: in the bulk, k_f(np − n_i²)·W; at the contact, S·n·(1 − e^{−v}).
  const T = 300, RT = GAS_CONSTANT * T, VT = RT / F;
  const Si = semiconductor('Si'), sp = Si.materials.Si.species;
  sp['e-'].D *= 100; sp['h+'].D *= 100;
  const ni2 = sp['e-'].cRef * sp['h+'].cRef * Math.exp(-(sp['h+'].mu0 + sp['e-'].mu0) / RT);
  const NA = units.perCm3(1e16), W = units.um(1), kf = 1e5, S = 1e-3, G = 5, V = 0.6;
  const cell = (eLink) => compile({
    T, library: [Si], regions: [{ name: 'absorber', material: 'Si', length: W, acceptors: NA }],
    contacts: {
      left: ohmic({ carriers: ['e-'], V: 0, phi: 'uncharged' }),
      right: { V, terminal: 'h+', phi: 'uncharged', species: { 'h+': { type: 'equilibrium', offset: 0 }, 'e-': eLink } },
    },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: kf } }],
    light: { sun: { material: 'Si', rate: G } },
    grid: { hmin: units.nm(1), hmax: units.nm(20) },
  });
  const ev = Math.exp(V / VT), n = (-NA + Math.sqrt(NA * NA + 4 * ni2 * ev)) / 2;
  const light = F * G * W * V, bulkRec = F * V * kf * ni2 * (ev - 1) * W, surfRec = F * V * S * n * (1 - 1 / ev);
  for (const [name, eLink, surf] of [['no surface recombination', 'blocked', 0], ['a surface velocity', { type: 'velocity', v: S, offset: 0 }, surfRec]]) {
    const r = cell(eLink).solve();
    assert.ok(r.ok, r.reason);
    const d = dissipation(r);
    sums(d, name);
    close(d.input[0].power, light, 1e-6, `${name}: the light's input`);
    assert.equal(d.input[0].work, "light: light 'sun'");
    close(partOf(d, "e- + h+ = 0 in 'absorber'"), bulkRec, 1e-6, `${name}: bulk recombination`);
    if (surf) close(partOf(d, "e⁻ transfer at the right contact"), surf, 1e-6, `${name}: surface recombination`);
    else assert.equal(partOf(d, 'e⁻ transfer at the right contact'), 0);
    const out = d.out.reduce((a, x) => a + x.power, 0);
    close(out, -r.terminals.right.current * V, 1e-12, `${name}: what leaves is I·V`);
    close(out, light - bulkRec - surf, 1e-6, `${name}: I·V = light − recombination`);
    // the transport losses are the levels' slopes, which the large D makes ~1e-8 of the rest
    assert.ok(partOf(d, "e⁻ transport in 'absorber'") + partOf(d, "h⁺ transport in 'absorber'") < 1e-7 * d.total, `${name}: transport negligible`);
    if (surf) {
      // the split between bulk and face: W·k_f·(np − n_i²)/(S·n·(1 − e^{−v})), here (N_A + n)·k_f·W/S
      close(partOf(d, "e- + h+ = 0 in 'absorber'") / partOf(d, 'e⁻ transfer at the right contact'), ((NA + n) * kf * W) / S, 1e-6, `${name}: bulk : surface`);
      const sheet = d.profile.sheets[0];
      assert.ok(sheet.x === W && sheet.place === 'the right contact' && sheet.mechanism === 'transfer' && sheet.species === 'e-' && sheet.contact === 'right', `${name}: the surface's sheet at the contact`);
    }
  }
});

// --- the book on everything else

test("the book on the equilibrium claim's fixtures, biased 20 mV off rest at each terminal: parts ≥ 0 sum to the total, as does the profile with its sheets, none unclassified", () => {
  const seen = new Set();
  let n = 0;
  for (const [name, { def }] of Object.entries(claimDevices())) {
    const model = compileModel(def), rest = solve(model, null, {});
    assert.ok(rest.ok, `${name}: ${rest.reason}`);
    for (const t of model.terminals.map((q) => q.name)) {
      const s = solve(model, rest.state, { V: { [t]: (rest.terminals?.[t]?.V ?? 0) + 0.02 } });
      if (!s.ok) continue;
      const d = split(model, s.state);
      sums(d, `${name} at ${t}`);
      for (const p of d.parts) {
        seen.add(p.coupled ?? p.mechanism);
        if (p.members) assert.ok(Math.abs(p.members.reduce((a, m) => a + m.power, 0) - p.power) <= 1e-12 * d.scale, `${name}: ${p.label}'s members sum to it`);
      }
      n++;
    }
  }
  assert.ok(n >= 40, `${n} states`);
  for (const k of ['transport', 'reaction', 'transfer', 'adsorption', 'maxwell-stefan', 'mixing']) assert.ok(seen.has(k), `a ${k} part among the fixtures`);
});

test('the book on the stress families, 5 devices each, biased 50 mV: parts ≥ 0 sum to the total', () => {
  let n = 0;
  for (const family of Object.keys(families)) {
    for (let k = 0; k < 5; k++) {
      const { def, plan } = families[family](rng(hash(family) + k));
      if (plan.transientOnly) continue;
      let dev, r;
      try {
        dev = compile(def);
        const V0 = plan.relative ? dev.solve({ I: { [plan.side]: 0 } }).terminals?.[plan.side]?.V : 0;
        if (!Number.isFinite(V0)) continue;
        r = dev.solve({ V: { [plan.side]: V0 + 0.05 } });
      } catch {
        continue;
      }
      if (!r.ok) continue;
      sums(dissipation(r), `${family} ${k}`);
      n++;
    }
  }
  assert.ok(n >= 20, `${n} devices`);
});

test("a flow's channel: what the pump puts in, its r·A + carried power dissipated as the species' transport", () => {
  const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, L = 1e-4;
  const salt = (c) => ({ 'Na+': { type: 'equilibrium', offset: VT * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(c / 1000) } });
  const def = { T, species: [{ name: 'X', z: 0, cRef: 1000 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { w: { epsr: 78, species: { X: { D: 1e-9, mu0: 0 }, 'Na+': { D: 1.3e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: L, c0: { X: 1, 'Na+': 10, 'Cl-': 10 }, velocity: 1e-5 }],
    contacts: { left: { V: 0, terminal: 'Na+', phi: 'bulk', species: { X: { type: 'equilibrium', mu: RT * Math.log(1e-3) }, ...salt(10) } },
      right: { V: 0, terminal: 'Na+', phi: 'bulk', species: { X: { type: 'equilibrium', mu: RT * Math.log(2e-3) }, ...salt(10) } } },
    grid: { hmin: L / 40, hmax: L / 40 } };
  const model = compileModel(def), s = solve(model, null, {});
  assert.ok(s.ok, s.reason);
  const d = split(model, s.state);
  sums(d, 'the flow');
  const pump = d.input.find((x) => x.work === 'flow: the flow in w');
  assert.ok(pump && pump.power !== 0, "the pump's work is input");
  assert.ok(partOf(d, "X transport in 'w'") > 0, "X's advection–diffusion dissipates");
});

test('every species channel features.js compiles is a kind dissipation() knows', () => {
  const src = readFileSync(new URL('../src2/features.js', import.meta.url), 'utf8');
  const prefixes = new Set([...src.matchAll(/id: `([A-Za-z]+)[@$][^`]*`, carries: 'species'/g)].map((m) => m[1]));
  assert.ok(prefixes.size >= 14, `${prefixes.size} kinds found`);
  const known = new Set(Object.values(CHANNEL_KINDS).flat());
  for (const p of prefixes) assert.ok(known.has(p), `a species channel '${p}@…' that dissipation() doesn't classify: add it to CHANNEL_KINDS and to a part`);
  // and the other way: nothing listed that features.js no longer makes
  for (const p of known) assert.ok(prefixes.has(p), `CHANNEL_KINDS lists '${p}', which features.js no longer compiles`);
});

// --- refusals

test('refused, saying why: a transient, a carried state, a copy, a failed result, an impedance, extra arguments', () => {
  const dev = ironCell(), rest = dev.solve({ I: { left: 0 } });
  const refuses = (fn, re) => assert.throws(fn, (e) => e instanceof KitError && re.test(e.message), String(re));
  const r = dev.solve({ from: rest, I: { left: -0.5 * Ilim } });
  const stepped = dev.advance({ from: r, by: 1e-3, promise: false });
  assert.ok(stepped.ok, stepped.reason);
  refuses(() => dissipation(stepped), /^dissipation: the state is a transient \(status "\w+"\), and its book needs each store's rate of change/);
  refuses(() => dissipation({ ...rest }), /is a copy \(spread, cloned or posted\)/);
  refuses(() => dissipation(dev.impedance({ from: rest, terminal: 'left', f: [10] })), /an impedance result reads the state it was given and holds none/);
  refuses(() => dissipation(rest, {}), /takes the result alone/);
  refuses(() => dissipation(dev), /takes a result/);
  const failed = dev.solve({ from: rest, I: { left: -3 * Ilim } });
  assert.equal(failed.ok, false);
  refuses(() => dissipation(failed), /^dissipation: the solve failed, so it has no state to read: /);
  // and a steady state of the same device answers, as check()'s power item does
  const d = dissipation(r), power = check(r, { refine: false }).items.find((it) => it.name === 'power');
  assert.equal(power.details.dissipation, d.total);
});

test("each terminal's out is electrical, −I·V at its reading, plus chemical, its species' free energy beyond it: at a bath the second is no rounding, at a metal it is; their sums are μ°-free, the terms not", () => {
  // (out at a bath is Σ −supply·μ̄ over its ions: a membrane clamped at −70 mV with no pump read
  // 2.46 mW/m² out of the clamp where it supplies 0.28, the baths' mixing the rest; and each
  // terminal's share moved with the μ° table: the fable-landing F6)
  const T = 310.15, outside = { 'Na+': 145, 'K+': 5, 'Cl-': 110, 'A-': 40 }, inside = { 'Na+': 12, 'K+': 140, 'Cl-': 10, 'A-': 142 };
  const cell = (shiftK) => {
    const water = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T });
    water.species.push({ name: 'A-', z: -1, cRef: 1000 });
    water.materials.water.species['A-'] = { D: 0.5e-9, mu0: 0 };
    water.materials.water.species['K+'].mu0 += shiftK; // (on both sides: no physics moves)
    return compile({
      T, library: [water],
      regions: [{ name: 'outside', material: 'water', length: 1e-6, c0: outside }, { name: 'cytoplasm', material: 'water', length: 1e-6, c0: inside }],
      interfaces: { 'outside|cytoplasm': { capacitance: { C: 0.01 }, diffuse: { epsr: 74 }, species: { 'K+': { type: 'permeability', P: 1e-8 }, 'Na+': { type: 'permeability', P: 0.04e-8 }, 'Cl-': { type: 'permeability', P: 0.45e-8 }, 'A-': 'blocked' } } },
      contacts: { left: bath(outside, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', V: -0.07 }) },
      grid: { hmin: 50e-9, hmax: 200e-9 },
    }).solve();
  };
  const sums = (d) => ({ electrical: d.out.reduce((a, o) => a + o.electrical, 0), chemical: d.out.reduce((a, o) => a + o.chemical, 0) });
  const r = cell(0), d = dissipation(r), r2 = cell(1e4), d2 = dissipation(r2);
  assert.ok(r.ok && r2.ok);
  for (const o of d.out) {
    const t = r.terminals[o.terminal];
    close(o.electrical, -t.current * t.V, 1e-14, `${o.terminal}: −I·V`);
    close(o.electrical + o.chemical, o.power, 1e-14, `${o.terminal}: the parts sum to out`);
    // (by hand: out is Σ −supply·μ̄ over its ions at the bath's node)
    const g = o.terminal === 'left' ? 0 : r.x.length - 1;
    close(o.power, Object.entries(t.supply).reduce((p, [s, q]) => p - q * r.mu[s][g], 0), 1e-12, `${o.terminal}: Σ −supply·μ̄`);
  }
  const s = sums(d), s2 = sums(d2);
  // the clamp supplies −Σ I·V; the baths the rest of what's dissipated
  close(-s.electrical, r.terminals.left.current * r.terminals.left.V + r.terminals.right.current * r.terminals.right.V, 1e-14, 'the clamp');
  assert.ok(-s.electrical > 0 && -s.chemical > 5 * -s.electrical, `the clamp ${-s.electrical} W/m², the baths ${-s.chemical}`);
  close(-(s.electrical + s.chemical), d.total, 1e-12, 'what comes in is dissipated (no input)');
  close(s2.electrical, s.electrical, 1e-12, 'Σ electrical across a μ° shift');
  close(s2.chemical, s.chemical, 1e-9, 'Σ chemical across a μ° shift');
  const right = (x) => x.out.find((o) => o.terminal === 'right');
  assert.ok(rel(right(d2).chemical, right(d).chemical) > 1e-3, `a terminal's chemical share moves with μ°: ${right(d).chemical} → ${right(d2).chemical}`);
  assert.match(check(r).text, /the right terminal [-0-9.e+]+ \(electrical [-0-9.e+]+, its species' [-0-9.e+]+\)/);
  // a pn diode forward between metals' contacts: all electrical, its chemical rounding
  const diode = compile({
    T: 300, library: [semiconductor('Si')],
    regions: [{ name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e17) }, { name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }],
    contacts: { left: ohmic({ V: 0.5 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  }).solve();
  const dd = dissipation(diode);
  for (const o of dd.out) assert.ok(Math.abs(o.chemical) <= 1e-9 * Math.abs(dd.total), `${o.terminal}: chemical ${o.chemical} of ${dd.total}`);
  assert.doesNotMatch(check(diode).text, /electrical/);
});
