// promise-plants: bench/promise.js's planted breaks, one or more a reach (the options and drives it draws beyond
// the plain ones), each a case that must come out a breach on a broken tree and kept (or said) on this one. A
// break is a copy of this tree's src with one line changed (its pattern must occur once, so a src that moves
// on says so here), an older commit's src (git archive: the bug as it was), or one of the fuzzer's own
// --plant's on this tree (a frame handed on wrong; references taken as refused). A mutant that changes what
// problem is solved (how a waveform is read, say) changes P and its references alike and is no judge's break,
// so each break here is one of the promise's own: a scale, a floor, a check, a frame's handoff.
//
//   node bench/promise-plants.js              every break (about four minutes in two processes)
//   node bench/promise-plants.js R cAtol      those named
//   node bench/promise-plants.js --keep dir   the broken trees built in dir, and kept
//
// Exit 1 where a break isn't caught or a case isn't kept on this tree.
import { spawnSync } from 'node:child_process';
import { cpSync, mkdirSync, mkdtempSync, readFileSync, writeFileSync, rmSync, symlinkSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const here = new URL('..', import.meta.url).pathname.replace(/\/$/, '');
const script = join(here, 'bench/promise.js');
const argv = process.argv.slice(2), keep = argv.includes('--keep') ? argv[argv.indexOf('--keep') + 1] : null;
const only = argv.filter((a, k) => !a.startsWith('--') && argv[k - 1] !== '--keep');

// each break: a name, what it breaks, the tree (a mutation of this src, a commit, or this tree with --plant),
// the cases, and the verdict the broken run must give each
const BREAKS = [
  { name: 'R', what: "a source behind a series R no voltage reference for a potential's excursion (excursionRefs, before d370925)",
    mutate: ['advance.js', "source = (t) => kinds[t] === 'V' || kinds[t] === 'R'", "source = (t) => kinds[t] === 'V'"], cases: ['semi 61'] },
  { name: 'R, as it was', what: 'the tree before d370925 (review-dec3c F5, fixed there)', commit: 'f190732', cases: ['semi 61'] },
  { name: 'cAtol', what: "concentrationAtol's floor a millionfold (a unit slip on a box's measure)",
    mutate: ['advance.js', 'else floors[st.index] = c * st.measure;', 'else floors[st.index] = c * st.measure * 1e6;'], cases: ['semi 10', 'film 27'] },
  { name: 'change', what: "errorScale 'change' read as 'amount' in the step's norm",
    mutate: ['advance.js', "  const byChange = opts.errorScale === 'change';\n  // each step's local tolerance", "  const byChange = false;\n  // each step's local tolerance"], cases: ['react 33'] },
  { name: 'wave', what: "a held current's unknown V judged against ten times its tolerance (its rerun and refusal with it)",
    mutate: ['advance.js', 'const ratio = Math.abs(E[ts]) / potTol(ts);\n      if (!worstVoltage || ratio > worstVoltage.ratio) worstVoltage = { terminal: model.terminals[k].name, ratio, error: E[ts] * model.VT, scale: potTol(ts) * model.VT,',
      'const ratio = Math.abs(E[ts]) / (10 * potTol(ts));\n      if (!worstVoltage || ratio > worstVoltage.ratio) worstVoltage = { terminal: model.terminals[k].name, ratio, error: E[ts] * model.VT, scale: 10 * potTol(ts) * model.VT,'], cases: ['cell 10'] },
  { name: 'port', what: "a port's cross-section read a millionfold (currentAtol on its current with it)",
    mutate: ['advance.js', 'return p ? p.nodes.reduce((q, nd) => q + nd.w, 0) / (p.to - p.from) : 1;', 'return p ? 1e6 * p.nodes.reduce((q, nd) => q + nd.w, 0) / (p.to - p.from) : 1;'], cases: ['geo 76'] },
  { name: 'geo', what: "currentAtol not intensive: a contact's cross-section read as 1 m² (the 2C review's finding 2)",
    mutate: ['advance.js', "      return grid.area[g] > 0 ? grid.area[g] : grid.segArea[t.name === 'left' ? 0 : grid.nNodes - 2];", '      return 1;'], cases: ['geo 95'] },
  { name: 'paced', what: 'a budgetMs frame handed on a step ahead of its clock (history moved with it)', plant: 'clock', cases: ['geo 8'] },
  { name: 'unpromised', what: 'the last promise: false frame handed on a step ahead of its clock', plant: 'clock', cases: ['semi 8'] },
  { name: 'B alone', what: 'reference A taken as refused, on the tree before the jump fix (cell 23, a breach there)', commit: 'c098816', plant: 'refA', cases: ['cell 23'] },
  { name: 'twins alone', what: 'both references taken as refused, on the same tree', commit: 'c098816', plant: 'refs', cases: ['cell 23'] },
  // (the gate itself: every promised call under rtol 3e-9 refused, review-dec3d's plant, so every case whose
  // references both fall under it leaves the judged set; --check at n 3 against the saved summary must fail)
  { name: 'check', what: 'every promised adaptive call under rtol 3e-9 refused (review-dec3d finding 4): --check must fail on the cases that leave the judged set',
    mutate: ['advance.js', '  const invalid = optionsProblem(opts);\n  if (invalid) return fail(invalid);\n', '  const invalid = optionsProblem(opts);\n  if (invalid) return fail(invalid);\n  if (opts.promise !== false && opts.step === undefined && opts.rtol < 3e-9 && t1 > t0) return fail(\'planted: refused under rtol 3e-9\');\n'], check: 3 },
];

const dir = keep ?? mkdtempSync(join(tmpdir(), 'promise-plants-'));
mkdirSync(dir, { recursive: true });
function treeOf(b) {
  if (!b.mutate && !b.commit) return null;
  const t = join(dir, b.name.replace(/\W+/g, '-'));
  mkdirSync(join(t, 'bench'), { recursive: true });
  if (b.commit) {
    // (a commit from before the cutover holds 2.0 in src2/ and bench2/, and 1.x in src/: its 2.0 files,
    // linked from where this tree has them, so their own imports of ../src2/ still resolve)
    const before = spawnSync('git', ['-C', here, 'cat-file', '-e', `${b.commit}:src2`]).status === 0;
    const [src, families] = before ? ['src2', 'bench2/families.js'] : ['src', 'bench/families.js'];
    const tar = spawnSync('git', ['-C', here, 'archive', b.commit, src, families], { maxBuffer: 1 << 28 });
    if (tar.status !== 0) throw new Error(`git archive ${b.commit}: ${tar.stderr}`);
    const x = spawnSync('tar', ['-x', '-C', t], { input: tar.stdout });
    if (x.status !== 0) throw new Error(`tar: ${x.stderr}`);
    if (before) {
      symlinkSync(src, join(t, 'src'));
      symlinkSync(join('..', families), join(t, 'bench/families.js'));
    }
    return t;
  }
  cpSync(join(here, 'src'), join(t, 'src'), { recursive: true });
  cpSync(join(here, 'bench/families.js'), join(t, 'bench/families.js'));
  const [file, from, to] = b.mutate, p = join(t, 'src', file), src = readFileSync(p, 'utf8'), n = src.split(from).length - 1;
  if (n !== 1) throw new Error(`${b.name}: the line to break occurs ${n} times in src/${file} (src has moved on: update this break)`);
  writeFileSync(p, src.replace(from, to));
  return t;
}
const runCase = (c, extra) => {
  const r = spawnSync(process.execPath, [script, ...c.split(' '), '--json', ...extra], { encoding: 'utf8', maxBuffer: 1 << 26 });
  if (r.status !== 0) return { verdict: 'threw', note: r.stderr.split('\n').slice(-3).join(' ') };
  return JSON.parse(r.stdout)[0];
};
const worst = (c) => (c.findings ?? []).filter((f) => f.verdict !== 'unresolved').sort((a, b) => b.ratio - a.ratio)[0];
let failed = 0;
const rows = [];
for (const b of BREAKS.filter((x) => !only.length || only.includes(x.name) || only.includes(x.name.split(',')[0]))) {
  const t = treeOf(b), extra = [...(t ? ['--tree', t] : []), ...(b.plant ? ['--plant', b.plant] : [])];
  if (b.check) {
    // (--check on the broken tree must exit 1, naming cases that left the judged set; on this tree, 0)
    const gate = (x) => spawnSync(process.execPath, [script, '--check', '--n', String(b.check), '--jobs', '2', ...x], { encoding: 'utf8', maxBuffer: 1 << 26 });
    const plain = gate([]), broken = gate(extra), left = (broken.stdout.match(/Left the judged set[^\n]*\n((?: {2}[^\n]*\n)*)/)?.[1] ?? '').trim().split('\n').filter(Boolean);
    const caught = broken.status === 1 && left.length > 0, clean = plain.status === 0;
    if (!caught || !clean) failed++;
    rows.push(`${caught && clean ? 'caught' : 'MISSED'}  ${b.name}: --check --n ${b.check} (this tree: exit ${plain.status}); broken: exit ${broken.status}, ${left.length} case${left.length === 1 ? '' : 's'} left the judged set${left[0] ? `, e.g. ${left[0].slice(0, 160)}` : ''}  [${b.what}]`);
    console.log(rows.at(-1));
    continue;
  }
  for (const c of b.cases) {
    // (on this tree as it is, unplanted: kept or said; a break on an older commit has no such twin here)
    const plain = b.commit ? null : runCase(c, []), broken = runCase(c, extra), f = worst(broken);
    const caught = broken.verdict === 'breach', clean = !plain || ['kept', 'said'].includes(plain.verdict);
    if (!caught || !clean) failed++;
    rows.push(`${caught && clean ? 'caught' : 'MISSED'}  ${b.name}: ${c}${plain ? ` (this tree: ${plain.verdict})` : ''}; broken: ${broken.verdict}${f ? `, ${f.kind} ${f.verdict} ${f.name} ${Number(f.ratio).toPrecision(3)}×` : broken.note ? `, ${broken.note}` : ''}  [${b.what}]`);
    console.log(rows.at(-1));
  }
}
if (!keep) rmSync(dir, { recursive: true, force: true });
console.log(failed ? `\n${failed} break${failed > 1 ? 's' : ''} missed, or a case not kept on this tree` : `\nEvery break caught (${rows.length}), every case kept on this tree.`);
process.exitCode = failed ? 1 : 0;
