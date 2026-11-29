// The face contract's skeleton (2.0/stage2/a0-face-design.md): interfaces named by their regions,
// a face's planes and gaps, its unknowns as a typed list, and each channel's second-law kind.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as fx from './slice-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const plain = (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v);
const same = (a, b) => JSON.stringify(a.records, plain) === JSON.stringify(b.records, plain);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);

// a p|n heterojunction: the n side's material is silicon with its levels moved, so the face needs
// an alignment, a dipole of 0.05 V (φ_R − φ_L, read left to right)
function hetero({ mirrored = false, keyed = true, dipole = 0.05 } = {}) {
  const d = fx.diode({ Va: 0.2, mirrored });
  const si = d.materials.Si, moved = { ...si, species: Object.fromEntries(Object.entries(si.species).map(([k, v]) => [k, { ...v, mu0: v.mu0 + (k === 'e-' ? -3000 : 3000) }])) };
  d.materials = { Si: si, Si2: moved };
  d.regions = d.regions.map((r) => (r.name === 'n' ? { ...r, material: 'Si2' } : r));
  const key = mirrored ? 'n|p' : 'p|n', value = mirrored ? -dipole : dipole;
  d.interfaces = keyed ? { [key]: { dipole: value } } : [{ dipole: value }];
  return d;
}

test('named interfaces: an object keyed by the regions\' names is the array by position', () => {
  const a = compile(hetero({ keyed: false })), b = compile(hetero());
  assert.ok(same(a, b), 'the same records');
  assert.deepEqual(b.spec.faces.map((f) => [f.name, f.dipole]), [['p|n', 0.05]]);
  // spaces around the bar are the same name
  assert.ok(same(compile({ ...hetero(), interfaces: { ' p | n ': { dipole: 0.05 } } }), a));
});

test('named interfaces: the mirror twin under the reversed key is the same device', () => {
  const a = compile(hetero()), b = compile(hetero({ mirrored: true }));
  assert.deepEqual(b.spec.faces.map((f) => [f.name, f.dipole]), [['n|p', -0.05]]);
  const sa = solve(a, null), sb = solve(b, null);
  assert.ok(sa.ok && sb.ok, sa.reason ?? sb.reason);
  const pa = solution(a, sa.state), pb = solution(b, sb.state);
  near(pb.terminals.right.current, pa.terminals.left.current, 1e-9, 'the current, in at the p contact');
  const n = pa.phi.length;
  // φ read from the p contact: the same profile (each relative to its own p contact's φ)
  for (let g = 0; g < n; g++) near(pb.phi[n - 1 - g] - pb.phi[n - 1], pa.phi[g] - pa.phi[0], 1e-8, `φ at node ${g}`);
});

test('named interfaces: a key naming no face, in the wrong order, twice, or ambiguously is refused, saying which', () => {
  const d = hetero();
  refuses({ ...d, interfaces: { 'p|x': { dipole: 0.05 } } }, /interfaces\["p\|x"\]: names no face \(the faces are 'p\|n'\)/);
  refuses({ ...d, interfaces: { 'n|p': { dipole: 0.05 } } }, /interfaces\["n\|p"\]: names the face 'p\|n' in the wrong order/);
  refuses({ ...d, interfaces: { 'p|n': { dipole: 0.05 }, 'p | n': { dipole: 0.05 } } }, /interfaces\["p \| n"\]: names face 0 \('p\|n'\), which interfaces\["p\|n"\] already names/);
  refuses({ ...d, interfaces: { pn: { dipole: 0.05 } } }, /interfaces\["pn"\]: a face is named 'A\|B'/);
  refuses({ ...d, regions: d.regions.map((r, k) => (k === 1 ? { ...r, name: undefined } : r)) }, /keyed by region names \('A\|B'\), but regions\[1\] has no name/);
  // one name on two faces: lead | barrier | lead | barrier | lead has 'lead|barrier' at faces 0 and 2
  const w = fx.chargedWell(12), named = (names) => ({ ...w, regions: w.regions.map((r, k) => ({ ...r, name: names[k] })) });
  refuses({ ...named(['lead', 'barrier', 'lead', 'barrier', 'lead']), interfaces: { 'lead|barrier': { dipole: 0 } } }, /interfaces\["lead\|barrier"\]: names 2 faces \(0, 2\)/);
  const distinct = compile({ ...named(['lead', 'barrier', 'well', 'barrier2', 'lead2']), interfaces: { 'lead|barrier': { dipole: 0 }, 'barrier|well': { dipole: 0 }, 'well|barrier2': { dipole: 0 }, 'barrier2|lead2': { dipole: 0 } } });
  assert.deepEqual(distinct.spec.faces.map((f) => f.name), ['lead|barrier', 'barrier|well', 'well|barrier2', 'barrier2|lead2'], 'distinct names key their faces');
  // a face no key names is {}, and its messages name it by its key
  refuses({ ...named(['lead', 'barrier', 'well', 'barrier2', 'lead2']), interfaces: { 'lead|barrier': { dipole: 0 } } }, /^interfaces\["barrier\|well"\]: an interface between different materials needs an alignment/);
});

test('planes and gaps: a one-plane face with thin gaps is today\'s dipole, the gaps\' dipoles summed', () => {
  const a = compile(hetero());
  assert.deepEqual(a.spec.faces[0].planes, [{ name: 'face', charge: 0 }]);
  assert.deepEqual(a.spec.faces[0].gaps, [{ dipole: 0.05, C: null }, { dipole: 0, C: null }], 'dipole is the left gap\'s');
  const keyed = (face) => ({ ...hetero(), interfaces: { 'p|n': face } });
  // the same face, spelled as its cross-section: the same records
  assert.ok(same(compile(keyed({ planes: [{ name: 'face' }], gaps: [{ dipole: 0.05 }, {}] })), a));
  assert.ok(same(compile(keyed({ planes: [{ name: 'face', fixedCharge: 0 }], dipole: 0.05 })), a), 'a face-level dipole with planes: the left gap\'s');
  // split across its two gaps: the same device (the tie reads their sum)
  const split = compile(keyed({ planes: [{ name: 'S' }], gaps: [{ dipole: 0.03 }, { dipole: 0.02 }] }));
  assert.deepEqual(split.spec.faces[0].planes.map((p) => p.name), ['S']);
  near(split.spec.faces[0].dipole, 0.05, 1e-15, 'the summed dipole');
  const sa = solve(a, null), ss = solve(split, null);
  near(solution(split, ss.state).terminals.left.current, solution(a, sa.state).terminals.left.current, 1e-12, 'current');
  // mirrored, the gaps reverse and their dipoles change sign
  const m = compile({ ...hetero({ mirrored: true }), interfaces: { 'n|p': { planes: [{ name: 'S' }], gaps: [{ dipole: -0.02 }, { dipole: -0.03 }] } } }), sm = solve(m, null);
  near(solution(m, sm.state).terminals.right.current, solution(a, sa.state).terminals.left.current, 1e-9, 'the mirror twin\'s current');
});

test('planes and gaps: every other structure is refused by name, as planned', () => {
  const keyed = (face) => ({ ...hetero(), interfaces: { 'p|n': face } });
  refuses(keyed({ planes: [], gaps: [{ dipole: 0.05 }] }), /interfaces\["p\|n"\]\.planes: a face with no plane \(k = 0: a Donnan face\) is planned \(2B/);
  refuses(keyed({ planes: [{ name: 'IHP' }, { name: 'OHP' }], gaps: [{}, {}, {}] }), /\.planes: a face of 2 planes is planned \(2B/);
  refuses(keyed({ planes: [{ name: 'S', fixedCharge: 0.01 }], dipole: 0.05 }), /\.planes\[0\]\.fixedCharge: a charge on a plane \(a sheet charge\) is planned \(A2\/2B\)/);
  refuses(keyed({ planes: [{ name: 'S' }], gaps: [{ dipole: 0.05, C: 0.2 }, {}] }), /\.gaps\[0\]\.C: a capacitive gap is planned \(2B/);
  refuses(keyed({ planes: [{ name: 'S', adsorbates: {} }], dipole: 0.05 }), /\.planes\[0\]\.adsorbates: a plane's adsorbates is planned \(2B\)/);
  refuses(keyed({ planes: [{ name: 'S' }], gaps: [{ dipole: 0.05 }] }), /\.gaps: a face of 1 plane has 2 gaps \(edge\|S\|edge\), got 1/);
  refuses(keyed({ gaps: [{ dipole: 0.05 }, {}], dipole: 0.05 }), /dipole and step are a one-plane face's spelling of its gaps' dipole; with gaps given, the dipole is on a gap/);
  refuses(keyed({ planes: [{ name: 'S' }] }), /an interface between different materials needs an alignment/);
});
