// The degeneracy caution reads a carrier's role, not its name (conditions.js; the groundwork
// review's finding 6: Boltzmann carriers at 3.5 c_ref warned when named e-/h+, silent as n/p or
// electron/hole). A material's species with band: 'conduction' | 'valence' is a band carrier, its cRef
// the band's effective density of states; semiconductor() stamps it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { semiconductor } from '../src2/data.js';
import { FARADAY as F, AVOGADRO } from '../src2/constants.js';

const lib = semiconductor('Si'), perCm3 = (n) => (n * 1e6) / AVOGADRO;
const ohmic = (e, h) => ({ V: 0, terminal: e, phi: 'bulk', species: { [e]: 'equilibrium', [h]: { type: 'equilibrium', offset: 0 } } });
const slab = (e, h, entry = (s) => s) => ({ T: 300, species: [{ name: e, z: -1 }, { name: h, z: 1 }],
  materials: { Si: { epsr: lib.materials.Si.epsr, T: 300, species: { [e]: entry(lib.materials.Si.species['e-']), [h]: entry(lib.materials.Si.species['h+']) } } },
  regions: [{ name: 'n++', material: 'Si', length: 1e-7, fixedCharge: F * perCm3(1e20) }], contacts: { left: ohmic(e, h), right: ohmic(e, h) }, grid: { hmin: 1e-9, hmax: 1e-8 } });
const degenerate = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { s, m, w: s.warnings.filter((x) => x.code === 'statistics.degenerate') }; };

test('a band carrier past a quarter of its density of states is warned of whatever its name; one that says no band, not', () => {
  assert.deepEqual([lib.materials.Si.species['e-'].band, lib.materials.Si.species['h+'].band], ['conduction', 'valence']);
  for (const [e, h] of [['e-', 'h+'], ['n', 'p'], ['electron', 'hole']]) {
    const { s, m, w } = degenerate(slab(e, h));
    const ratio = solution(m, s.state).c[e][5] / lib.materials.Si.species['e-'].cRef;
    assert.ok(ratio > 3 && w.length === 1 && w[0].species === e, `${e}/${h}: c/cRef ${ratio}, ${JSON.stringify(w.map((x) => x.message))}`);
    assert.match(w[0].message, new RegExp(`^region 'n\\+\\+': ${e.replace('+', '\\+')} reaches [0-9.]+ of its cRef`));
  }
  // (the same numbers with no band: an ideal species at c_ref is a model's choice, not a band filling)
  const bare = ({ band, ...rest }) => rest;
  assert.equal(degenerate(slab('e-', 'h+', bare)).w.length, 0, 'named e-/h+ with no band');
});

test('a band is conduction or valence, its carrier\'s charge the band\'s', () => {
  assert.throws(() => compile(slab('n', 'p', (s) => ({ ...s, band: 'conductance' }))), (e) => e instanceof SliceError && /^materials\.Si\.species\.n\.band: 'conduction' or 'valence'/.test(e.message));
  const swapped = slab('n', 'p');
  swapped.materials.Si.species.n.band = 'valence';
  assert.throws(() => compile(swapped), /materials\.Si\.species\.n\.band: a valence band's carrier has z = 1, and 'n' has -1/);
});
