// One beam through several materials (light: { sun: { flux, alpha: { A: …, B: … } } }), the caution where it is written as
// several, and light into a species under a statistics model. A beam's photons are counted by hand, region by region in the
// order it meets them: Φ_k → Φ_k·e^{−α_k·d_k}, what each takes the difference.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';
import { ohmic, semiconductor, siliconSunlight, describe, check } from '../src/kit.js';

const T = 300, VT = (R * T) / F;
const ok = (r) => { assert.ok(r.ok, r.reason); return r; };
const codes = (r) => r.warnings.map((w) => w.code);
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.abs(b), `${what}: ${a} against ${b}`);

const PHI = 1e-3, A = 2e7, G = 1e6, dWin = units.um(0.1);
const alloy = semiconductor('GaAs', { material: 'AlGaAs' });
alloy.materials.AlGaAs.species['h+'].mu0 = units.eV(1.798);
// a p-AlGaAs window on a GaAs junction
const cell = (light, edit = (d) => d) => edit({
  T, library: [alloy, semiconductor('GaAs')],
  regions: [{ name: 'window', material: 'AlGaAs', length: dWin, acceptors: units.perCm3(1e18) }, { name: 'emitter', material: 'GaAs', length: units.um(0.5), acceptors: units.perCm3(2e16) }, { name: 'base', material: 'GaAs', length: units.um(2.5), donors: units.perCm3(1e16) }],
  interfaces: { 'window|emitter': { step: { species: 'e-', value: units.eV(-0.23) } } },
  contacts: { left: ohmic({ carriers: ['h+'], V: 0, phi: 'uncharged' }), right: ohmic({ carriers: ['e-'], V: 0, phi: 'uncharged' }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { GaAs: 4e8, AlGaAs: 4e8 } }],
  light, grid: { hmin: units.nm(0.5), hmax: units.nm(25) },
});
const blue = { flux: PHI, alpha: { AlGaAs: A, GaAs: G } };

test('one beam through random stacks: what each region takes is Beer–Lambert\'s in the order the beam meets them, and pairs made + photons let through = photons sent', () => {
  let seed = 7;
  const rnd = () => (seed = (seed * 48271) % 2147483647) / 2147483647, U = (a, b) => a + (b - a) * rnd(), L = (a, b) => Math.exp(U(Math.log(a), Math.log(b)));
  const semi = (gap) => ({ epsr: 12, species: { 'e-': { D: 3e-3, mu0: 0, cRef: 40 }, 'h+': { D: 1e-3, mu0: gap * F, cRef: 20 } } }), materials = { A: semi(1.4), B: semi(1.5), C: semi(1.6) }, names = ['A', 'B', 'C'];
  const seen = { judged: 0, '+x': 0, '-x': 0, curved: 0, windowed: 0, left: 0, most: 0 };
  for (let t = 0; t < 40; t++) {
    const regions = Array.from({ length: 1 + Math.floor(4 * rnd()) }, (_, j) => ({ name: `r${j}`, material: names[Math.floor(3 * rnd())], length: L(5e-8, 3e-6), [rnd() < 0.5 ? 'donors' : 'acceptors']: L(1e-3, 1) }));
    const W = regions.reduce((s, r) => s + r.length, 0), named = names.filter(() => rnd() < 0.75), toward = rnd() < 0.5 ? '+x' : '-x', flux = L(1e-5, 1e-2);
    const alpha = Object.fromEntries((named.length ? named : ['A']).map((m) => [m, L(1e4, 1e8)]));
    const a = rnd() < 0.3 ? U(0, 0.4) * W : 0, b = rnd() < 0.3 ? U(0.6, 1) * W : W, geometry = t % 4 === 3 ? { type: t % 8 === 3 ? 'spherical' : 'cylindrical', r0: L(1e-6, 1e-5) } : undefined;
    const area = (x) => (!geometry ? 1 : geometry.type === 'spherical' ? 4 * Math.PI * (geometry.r0 + x) ** 2 : 2 * Math.PI * (geometry.r0 + x));
    const r = compile({ T, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials, regions, ...(geometry && { geometry }), interfaces: regions.slice(1).map(() => ({ dipole: 0 })), contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
      bulkReactions: [{ equation: 'e- + h+ = 0', kf: { A: 1e5, B: 1e5, C: 1e5 } }], light: { sun: { flux, alpha, toward, from: a, to: b } }, grid: { hmin: L(1e-9, 5e-8), hmax: 2e-7 } }).solve();
    if (!r.ok) continue;
    seen.judged++; seen[toward]++; if (geometry) seen.curved++; if (b - a < W) seen.windowed++;
    const { absorbed, transmitted, total } = r.light.sun, sent = flux * area(toward === '+x' ? a : b);
    let x = 0, beam = sent;
    const runs = regions.map(({ name, material, length }) => { const d = Math.max(0, Math.min(x + length, b) - Math.max(x, a)); x += length; return { name, al: alpha[material], d }; });
    for (const { name, al, d } of toward === '+x' ? runs : runs.reverse()) {
      if (al === undefined) { assert.ok(!(name in absorbed), `${name} is transparent`); continue; }
      const takes = beam * -Math.expm1(-al * d);
      assert.ok(Math.abs(absorbed[name] - takes) < 1e-11 * sent, `stack ${t}, ${name}: ${absorbed[name]} against ${takes}`);
      beam -= takes;
    }
    assert.ok(Math.abs(transmitted - beam) < 1e-11 * sent && Math.abs(total + transmitted - sent) < 1e-11 * sent, `stack ${t}: ${total} made, ${transmitted} through, ${sent} sent`);
    seen.most = Math.max(seen.most, total / sent);
  }
  assert.ok(seen.judged >= 38 && Math.min(seen['+x'], seen['-x'], seen.windowed) >= 10 && seen.curved >= 8 && seen.most <= 1 + 1e-11, JSON.stringify(seen));
});

test('one beam through a window and the cell behind it is the two sources with the flux each is left, and stays so when the window is edited, the light turned and the beam one of several', () => {
  const dev = compile(cell({ blue })), r = ok(dev.solve()), two = (d) => ({ w: { material: 'AlGaAs', flux: PHI, alpha: A }, g: { material: 'GaAs', flux: PHI * Math.exp(-A * d), alpha: G } });
  const s = ok(compile(cell(two(dWin))).solve());
  near(r.terminals.left.current, s.terminals.left.current, 1e-10, 'J_sc');
  assert.ok(![...codes(r), ...codes(s)].some((c) => c.startsWith('definition.')), 'nothing to ask');
  near(r.light.blue.absorbed.window, s.light.w.total, 1e-12, 'the window'); near(r.light.blue.absorbed.emitter + r.light.blue.absorbed.base, s.light.g.total, 1e-12, 'the GaAs');
  // the same flux in each, as if neither shaded the other: 1.81 pairs a photon; one beam can't pass 1
  const naive = ok(compile(cell(two(0))).solve());
  near((naive.light.w.total + naive.light.g.total) / PHI, -Math.expm1(-2) - Math.expm1(-3), 1e-9, 'counted twice');
  near(r.light.blue.total / PHI, -Math.expm1(-5), 1e-12, 'counted once');
  // a thickness slider, carried: the beam follows; a stale hand-attenuated flux doesn't
  const thick = dev.edit({ 'regions/window/length': 2 * dWin }), c = ok(thick.solve({ from: thick.carry(r) }));
  near(c.light.blue.absorbed.window / PHI, -Math.expm1(-4), 1e-12, 'a thicker window'); near(c.light.blue.total / PHI, -Math.expm1(-7), 1e-12, 'and the rest');
  near(c.terminals.left.current, ok(compile(cell(two(2 * dWin), (d) => { d.regions[0].length = 2 * dWin; return d; })).solve()).terminals.left.current, 1e-9, 'its J_sc');
  near(ok(dev.edit({ 'light/blue/alpha/GaAs': 2 * G }).solve()).light.blue.total / PHI, -Math.expm1(-8), 1e-12, 'one α edited');
  const half = ok(dev.solve({ from: r, light: 0.5 }));
  near(half.light.blue.transmitted, r.light.blue.transmitted / 2, 1e-15, 'what gets through, at half'); near(half.light.blue.absorbed.window, r.light.blue.absorbed.window / 2, 1e-14, 'what is absorbed');
  // the sunlight's five beams, each with the window's α beside silicon's own; a graded base takes the light its material does
  const sun = Object.fromEntries(Object.entries(siliconSunlight({ material: 'GaAs' })).map(([name, b]) => [name, { flux: b.flux, alpha: { GaAs: b.alpha, AlGaAs: b.alpha / 10 } }]));
  const graded = ok(compile(cell(sun, (d) => { d.regions[2].grade = { species: { 'h+': { mu0: { x: [0, units.um(3.2)], values: [units.eV(1.42), units.eV(1.44)] } } } }; return d; })).solve());
  for (const [name, b] of Object.entries(sun)) near(graded.light[name].total, b.flux * -Math.expm1(-(b.alpha.AlGaAs * dWin + b.alpha.GaAs * units.um(3))), 1e-12, name);
  const items = Object.fromEntries(check(r).items.map((i) => [i.name, i.ok]));
  assert.ok(items.balance && items.power, 'every pair and every watt is in the books');
  assert.match(describe(cell({ blue })), /blue: 1\.00e-3 mol\/\(m²·s\) of photons, α 2\.00e\+7 \/m in AlGaAs, 1\.00e\+6 \/m in GaAs \(Beer–Lambert, one beam\)/);
});

test('a beam\'s alpha by material is refused, naming what to write, beside a material or a rate, empty, negative, or where a material can\'t take it', () => {
  const refuses = (sun, at) => assert.throws(() => compile(cell({ sun })), (e) => e.name === 'DefinitionError' && at.test(e.message) || assert.fail(`${at}: ${e.message}`));
  refuses({ material: 'GaAs', flux: 1, alpha: { AlGaAs: 1 } }, /^light\.sun: alpha names the beam's materials .*leave material out and give 'GaAs' its α/);
  refuses({ flux: 1, alpha: 1e6 }, /^light\.sun\.material: .*alpha: \{ 'AlGaAs': 1e6, 'GaAs': 1e6 \}/);
  refuses({ flux: 1, alpha: {} }, /^light\.sun\.alpha: give each material/);
  refuses({ flux: 1, alpha: { Si: 1e6 } }, /^light\.sun\.alpha\.Si: unknown material/);
  refuses({ flux: 1, alpha: { GaAs: -1 } }, /^light\.sun\.alpha\.GaAs/);
  refuses({ rate: 1, alpha: { GaAs: 1 } }, /not both/);
  const electronsOnly = (d) => { d.library = [semiconductor('GaAs'), { materials: { AlGaAs: { epsr: 12, species: { 'e-': alloy.materials.AlGaAs.species['e-'] } } } }]; d.contacts.left = ohmic({ carriers: ['e-'], V: 0, phi: 'uncharged' }); delete d.bulkReactions[0].kf.AlGaAs; return d; };
  assert.throws(() => compile(cell({ sun: blue }, electronsOnly)), /^DefinitionError: light\.sun\.makes: 'h\+' is absent from 'AlGaAs' \(left out of alpha, 'AlGaAs' is transparent/);
});

test('two beams that look like one, the same flux the same way in two materials, ask whether they are (definition.beam-twice), on the result and in describe(); two that can\'t be one don\'t', () => {
  const w = { material: 'AlGaAs', flux: PHI, alpha: A }, g = { material: 'GaAs', flux: PHI, alpha: G };
  const said = (light) => ok(compile(cell(light)).solve()).warnings.filter((x) => x.code === 'definition.beam-twice');
  const [one] = said({ w, g });
  near(one.made, -Math.expm1(-2) - Math.expm1(-3), 1e-12, 'pairs a photon'); near(one.one, -Math.expm1(-5), 1e-12, 'as one beam');
  assert.deepEqual(one.lights, [['w', 'g']]);
  assert.match(describe(cell({ w, g })), /warnings:\n {2}Lights 'w' \(AlGaAs\) and 'g' \(GaAs\) have the same flux/);
  assert.equal(said({ w: { ...w, toward: '-x' }, g: { ...g, toward: '-x' } }).length, 1, 'from the right');
  // five beams of sunlight in each: one warning for them all
  const both = (m) => Object.entries(siliconSunlight({ material: m })).map(([k, b]) => [`${k}-${m}`, b]);
  assert.deepEqual(said(Object.fromEntries([...both('AlGaAs'), ...both('GaAs')])).map((x) => x.lights.length), [3]);
  for (const [why, light] of Object.entries({
    'each the flux it is left': { w, g: { ...g, flux: PHI * Math.exp(-2) } },
    'from the two ends': { w, g: { ...g, toward: '-x' } },
    'a window that takes 0.5%': { w: { ...w, alpha: 5e4 }, g },
    'two in one material': { a: g, b: { ...g, alpha: 2 * G } },
    'two colours, said so': { w: { flux: PHI, alpha: { AlGaAs: A } }, g: { flux: PHI, alpha: { GaAs: G } } },
    'a uniform rate': { w, g: { material: 'GaAs', rate: 1 } },
    'one of them dark': { w: { ...w, flux: 0 }, g: { ...g, flux: 0 } },
  })) assert.equal(said(light).length, 0, why);
});

// 2/√π·∫√x/(1 + e^{x − η}) dx with x = t², Simpson's rule, and its inverse: none of src's
const half = (eta) => {
  const n = 2000, h = Math.sqrt(Math.max(eta, 0) + 45) / n;
  let s = 0;
  for (let k = 0; k <= n; k++) { const t = k * h; s += ((k === 0 || k === n ? 1 : k % 2 ? 4 : 2) * 2 * t * t) / (1 + Math.exp(t * t - eta)); }
  return (2 / Math.sqrt(Math.PI)) * (s * h) / 3;
};
const inverse = (y) => { let a = -60, b = 200; for (let k = 0; k < 70; k++) { const m = (a + b) / 2; if (half(m) < y) a = m; else b = m; } return (a + b) / 2; };
// a layer of Nd donors between a contact for each carrier, recombining at k·n·p·(1 − e^{−qV/kT})
const Nc = 40, Nv = 20, Eg = 1.1, k = 1e3, d = 5e-6;
const layer = (Nd, { statistics, light, photon, epsr = 12 } = {}) => ({ T, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: { s: { epsr, species: { 'e-': { D: 3e-3, mu0: 0, cRef: Nc }, 'h+': { D: 1e-3, mu0: Eg * F, cRef: Nv } }, ...(statistics && { statistics }) } }, regions: [{ name: 'a', material: 's', length: d, donors: Nd }],
  contacts: { left: ohmic({ carriers: ['e-'], V: 0, phi: 'uncharged' }), right: ohmic({ carriers: ['h+'], V: 0, phi: 'uncharged' }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { s: k } }, ...(photon ? [{ equation: 'photon = e- + h+', fixed: { photon: units.eV(4) }, kf: { s: photon } }] : [])], ...(light && { light: { sun: { material: 's', ...light } } }), grid: { hmin: d / 60, hmax: d / 20 } });
const fermi = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];

test('light under Fermi–Dirac: a lit layer at open circuit against the closed form, from thin to ten times degenerate, and Boltzmann\'s at low filling', () => {
  // (n = N_d + p and k·n·p = G, the reverse rate e^{−1.1 eV/kT} of it or less; V = (E_g + ζ_n + ζ_p), each ζ the inverse F½)
  for (const [Nd, G] of [[1e-3, 10], [4, 10], [40, 1e6], [400, 10], [400, 1e6]]) {
    const p = (2 * G) / k / (Nd + Math.sqrt(Nd * Nd + (4 * G) / k)), n = Nd + p;
    const r = ok(compile(layer(Nd, { statistics: fermi, light: { rate: G } })).solve({ I: { right: 0 } }));
    const want = Eg + VT * (inverse(n / Nc) + inverse(p / Nv));
    assert.ok(Math.abs(r.terminals.right.V - want) < 1e-9, `N_d ${Nd}, G ${G}: V_oc ${r.terminals.right.V} against ${want}`);
    near(r.light.sun.total, G * d, 1e-12, 'what it makes'); near(r.c['e-'][5], n, 1e-9, 'n');
    const ideal = ok(compile(layer(Nd, { light: { rate: G } })).solve({ I: { right: 0 } })).terminals.right.V;
    // (F½ = e^ζ(1 − e^ζ/√8 …): the voltage Boltzmann misses, (n/N_c + p/N_v)/√8 of V_T where both are thin)
    if (n < 0.01 * Nc) near(r.terminals.right.V - ideal, (VT * (n / Nc + p / Nv)) / Math.SQRT2 / 2, 2e-3, 'the first correction');
    else if (Nd === 400) assert.ok(r.terminals.right.V - ideal > 0.05, `Boltzmann is ${r.terminals.right.V - ideal} V short`);
  }
});

test('light under every statistics model is a photon reservoir\'s generation at the same rate, short-circuited and open', () => {
  const models = { 'fermi-dirac': {}, 'fermi-dirac, order 0': { order: 0 }, lattice: { cMax: 60 }, 'debye-huckel': { a: 3e-10, epsr: 78.5 } };
  for (const [name, more] of Object.entries(models)) for (const epsr of [0, 12]) {
    const statistics = [{ type: name.split(',')[0], species: ['e-', 'h+'], ...more }], G = 1e5;
    const lit = compile(layer(30, { statistics, epsr, light: { rate: G } })), fed = compile(layer(30, { statistics, epsr, photon: G }));
    for (const drive of [{}, { I: { right: 0 } }]) {
      const [a, b] = [ok(lit.solve(drive)).terminals.right, ok(fed.solve(drive)).terminals.right];
      assert.ok(Math.abs(a.current - b.current) < 1e-9 * F * G * d && Math.abs(a.V - b.V) < 1e-12, `${name}, ε_r ${epsr}: ${a.current} A/m², ${a.V} V against ${b.current}, ${b.V}`);
    }
  }
});

test('what statistics.degenerate says to write on a lit cell can be written, and clears it', () => {
  const si = semiconductor('Si'), dev = compile({ T, library: [si], regions: [{ name: 'n', material: 'Si', length: units.um(0.3), donors: units.perCm3(1e19) }, { name: 'p', material: 'Si', length: units.um(20), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], light: siliconSunlight(), grid: { hmin: units.nm(1), hmax: units.um(1) } });
  const r = ok(dev.solve()), w = r.warnings.find((x) => x.code === 'statistics.degenerate');
  assert.match(w.message, /Give Si statistics: \[\{ type: 'fermi-dirac', species: \['e-'\] \}\]/);
  const s = ok(dev.edit({ 'materials/Si/statistics': [{ type: 'fermi-dirac', species: ['e-'] }] }).solve());
  assert.deepEqual(codes(s), []);
  // (the emitter's field moves by mV; what a junction 20 µm deep collects hardly does)
  near(s.terminals.right.current, r.terminals.right.current, 1e-3, 'J_sc');
});
