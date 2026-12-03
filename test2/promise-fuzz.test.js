// bench2/promise.js, the fuzzer for advance's promise, held to its own job: a judge that can fail. Each kind
// of promised quantity (a potential, a stored amount, a terminal current, a floating voltage, a trace's
// landing) is moved ten of its scales off in P before judging (--plant), and the case must come out a
// breach of that kind where, unplanted, it is kept; --check must fail on a breach its summary doesn't
// list and pass on one it does; the shards must partition the cases. (That the fuzzer finds real
// breaches is shown on the trees before three fixes, in its report: ~/.cache/driftlet-claude/2.0/promise-fuzz.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { mkdtempSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const script = new URL('../bench2/promise.js', import.meta.url).pathname;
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
  assert.match(fresh.stdout, /New breaches against bench2\/promise\.json:\n {2}seed 4 · potential: breach/);
  const known = run('seed', '4', '--plant', 'potential', '--check', '--against', listing);
  assert.equal(known.status, 0, known.stdout);
  assert.match(known.stdout, /No breaches beyond/);
  // (and a listed breach that is kept now is said, not failed)
  const fixed = run('seed', '4', '--check', '--against', listing);
  assert.equal(fixed.status, 0, fixed.stdout);
  assert.match(fixed.stdout, /Kept now, a breach in bench2\/promise\.json[^\n]*seed 4 · potential/);
});

test('the shards partition the cases', () => {
  const list = (...args) => run('--n', '3', '--list', ...args).stdout.trim().split('\n');
  const all = list(), parts = [1, 2, 3].map((k) => list('--shard', `${k}/3`));
  assert.ok(all.length > 20 && all.includes('seed 4') && all.includes('film 2'));
  assert.deepEqual(parts.flat().sort(), [...all].sort());
  assert.equal(new Set(parts.flat()).size, all.length);
  for (const p of parts) assert.ok(Math.abs(p.length - all.length / 3) < 1);
});
