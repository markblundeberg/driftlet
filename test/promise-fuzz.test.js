// bench/promise.js, the fuzzer for advance's promise, held to its own job: a judge that can fail. Each kind
// of promised quantity (a potential, a stored amount, a terminal current, a floating voltage, a trace's
// landing) is moved ten of its scales off in P before judging (--plant), and the case must come out a
// breach of that kind where, unplanted, it is kept; --check must fail on a breach its summary doesn't
// list and pass on one it does, and on a case its summary judged that isn't judged now; the shards must
// partition the cases. A case whose reference A is no reference is judged on B alone, and with neither on
// its twins; advance's own bookkeeping is held to the head (a scale planted ten times loose in a copy of
// src is a 'loose scale'); and the reach draws every option it names. (That the fuzzer finds real breaches
// is shown on the trees before the fixes, in its reports and bench/promise-plants.js:
// ~/.cache/driftlet-claude/2.0/promise-fuzz, ~/.cache/driftlet-claude/2.0/fuzz-reach.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { cpSync, mkdirSync, mkdtempSync, readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const script = new URL('../bench/promise.js', import.meta.url).pathname;
const run = (...args) => spawnSync(process.execPath, [script, ...args], { encoding: 'utf8' });
const cases = (...args) => {
  const r = run(...args, '--json');
  assert.equal(r.status, 0, r.stderr);
  return JSON.parse(r.stdout);
};

// seed 4: one jump of the blocking cell, read 0.1 ns later (potentials, amounts, currents);
// junction 9: a liquid junction grown from its written composition, its far bath floating (a voltage);
// cell 3: a jump recorded at three times and its end (landings)
for (const [family, k, kinds] of [['seed', 4, ['potential', 'amount', 'current']], ['junction', 9, ['voltage']], ['cell', 3, ['landing']]]) {
  test(`${family} ${k} is kept, and a planted ${kinds.join(', ')} is a breach`, () => {
    const [plain] = cases(family, String(k));
    assert.equal(plain.verdict, 'kept', JSON.stringify(plain));
    for (const kind of kinds) {
      const [c] = cases(family, String(k), '--plant', kind);
      assert.equal(c.verdict, 'breach', `${kind}: ${JSON.stringify(c)}`);
      const f = c.findings.find((x) => x.verdict === 'breach');
      assert.ok(f, `${kind}: no breach among ${JSON.stringify(c.findings)}`);
      assert.equal(f.kind, kind === 'landing' ? 'current' : kind);
      if (kind === 'landing') assert.ok(f.landing);
      // (ten scales and the references' own disagreement off the reference, by construction)
      assert.ok(f.ratio > 9.9 && f.ratio < 30, `${kind}: ${f.ratio}`);
    }
  });
}

test('--check fails on a breach its summary lacks, and passes on one it lists', () => {
  const dir = mkdtempSync(join(tmpdir(), 'promise-'));
  const without = join(dir, 'without.json'), listing = join(dir, 'with.json');
  writeFileSync(without, JSON.stringify({ n: 1, breaches: [] }));
  writeFileSync(listing, JSON.stringify({ n: 1, breaches: ['seed 4 · potential: breach, …'] }));
  const fresh = run('seed', '4', '--plant', 'potential', '--check', '--against', without);
  assert.equal(fresh.status, 1, fresh.stdout);
  assert.match(fresh.stdout, /New breaches against bench\/promise\.json:\n {2}seed 4 · potential: breach/);
  const known = run('seed', '4', '--plant', 'potential', '--check', '--against', listing);
  assert.equal(known.status, 0, known.stdout);
  assert.match(known.stdout, /No breaches beyond/);
  // (and a listed breach that is kept now is said, not failed)
  const fixed = run('seed', '4', '--check', '--against', listing);
  assert.equal(fixed.status, 0, fixed.stdout);
  assert.match(fixed.stdout, /Kept now, a breach in bench\/promise\.json[^\n]*seed 4 · potential/);
});

test('the shards partition the cases', () => {
  const list = (...args) => run('--n', '3', '--list', ...args).stdout.trim().split('\n');
  const all = list(), parts = [1, 2, 3].map((k) => list('--shard', `${k}/3`));
  assert.ok(all.length > 20 && all.includes('seed 4') && all.includes('film 2'));
  assert.deepEqual(parts.flat().sort(), [...all].sort());
  assert.equal(new Set(parts.flat()).size, all.length);
  for (const p of parts) assert.ok(Math.abs(p.length - all.length / 3) < 1);
});

// cell 3 (a jump, 0.4 s): reference A taken as refused leaves it to B alone, which keeps it and convicts a
// planted potential by the pair test; both taken as refused, its twins alone, unjudged unless they convict
test('without reference A the case is judged on B alone, and without either on its twins', () => {
  const [byB] = cases('cell', '3', '--plant', 'refA');
  assert.equal(byB.verdict, 'kept', JSON.stringify(byB));
  assert.equal(byB.reference.alone, 'B');
  const [plantedB] = cases('cell', '3', '--plant', 'refA,potential');
  assert.equal(plantedB.verdict, 'breach', JSON.stringify(plantedB));
  assert.ok(plantedB.findings.some((f) => f.kind === 'potential' && f.verdict === 'pair'), JSON.stringify(plantedB.findings));
  const [byTwins] = cases('cell', '3', '--plant', 'refs');
  assert.equal(byTwins.verdict, 'unjudged', JSON.stringify(byTwins));
  assert.match(byTwins.note, /twins agree with P/);
  const [plantedT] = cases('cell', '3', '--plant', 'refs,potential');
  assert.equal(plantedT.verdict, 'breach', JSON.stringify(plantedT));
  assert.ok(plantedT.findings.every((f) => f.verdict === 'twins'), JSON.stringify(plantedT.findings));
});

test('--check fails on a case its summary judged that is unjudged now', () => {
  const dir = mkdtempSync(join(tmpdir(), 'promise-'));
  const summary = join(dir, 'judged.json');
  writeFileSync(summary, JSON.stringify({ n: 1, breaches: [], cases: { 'cell 3': 'kept' } }));
  const left = run('cell', '3', '--plant', 'refs', '--check', '--against', summary);
  assert.equal(left.status, 1, left.stdout);
  assert.match(left.stdout, /Left the judged set against bench\/promise\.json[^\n]*\n {2}cell 3, kept in the summary, unjudged now/);
  const still = run('cell', '3', '--check', '--against', summary);
  assert.equal(still.status, 0, still.stdout);
});

// cell 10 (a jump turned current waveform, 0.3 s): advance's carried error for its floating V, read against
// the head's scale, equals advance's own ratio; in a copy of src judging that V against ten times its
// tolerance, the fuzzer calls it a loose scale (bench/promise-plants.js plants the other scales)
test("advance's own bookkeeping is held to the head: a scale planted loose is a 'loose scale'", () => {
  const [plain] = cases('cell', '10');
  assert.equal(plain.verdict, 'kept', JSON.stringify(plain));
  assert.equal(plain.axis.axis, 'wave');
  assert.ok(Math.abs(plain.voltageCheck.mine / plain.voltageCheck.advance - 1) < 1e-9, JSON.stringify(plain.voltageCheck));
  assert.ok(plain.carriedCheck.mine <= plain.carriedCheck.advance * (1 + 1e-9), JSON.stringify(plain.carriedCheck));
  const root = new URL('..', import.meta.url).pathname, tree = mkdtempSync(join(tmpdir(), 'promise-tree-'));
  cpSync(join(root, 'src'), join(tree, 'src'), { recursive: true });
  mkdirSync(join(tree, 'bench'));
  for (const file of ['families.js', 'curves.js']) cpSync(join(root, 'bench', file), join(tree, 'bench', file));
  const file = join(tree, 'src/advance.js'), src = readFileSync(file, 'utf8'), from = 'const ratio = Math.abs(E[ts]) / potTol(ts);';
  assert.equal(src.split(from).length, 2, "the floating V's ratio line moved: update this plant");
  writeFileSync(file, src.replace(from, 'const ratio = Math.abs(E[ts]) / (10 * potTol(ts));'));
  const [loose] = cases('cell', '10', '--tree', tree);
  assert.equal(loose.verdict, 'breach', JSON.stringify(loose));
  const f = loose.findings.find((x) => x.verdict === 'loose scale');
  assert.ok(f && f.kind === 'voltage' && Math.abs(f.ratio - 10) < 1e-6, JSON.stringify(loose.findings));
});

test('the reach draws every option it names, and the cross-sections build', () => {
  const r = run('--n', '8', '--draws');
  assert.equal(r.status, 0, r.stderr);
  for (const axis of ['R', 'cAtol', 'change', 'wave', 'port', 'paced', 'unpromised']) assert.match(r.stdout, new RegExp(`"axis":"${axis}"`), axis);
  const geo = r.stdout.split('\n').filter((l) => l.startsWith('geo '));
  assert.equal(geo.length, 8);
  assert.ok(geo.filter((l) => !/unbuilt/.test(l)).length >= 6, geo.join('\n'));
});

// At 300 K the bath's positive and negative inventories nearly cancel. A switch from held voltage
// to held current keeps the bath charge to the precision of those inventories.
test('echem 19 is judged through a current step at an almost-neutral bath', () => {
  const [c] = cases('echem', '19');
  assert.equal(c.verdict, 'kept', JSON.stringify(c));
});
