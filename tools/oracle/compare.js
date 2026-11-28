import { join } from 'node:path';
import { originGroup, originName, readJSON, readManifest } from './format.js';
import { amount, cell, F, R, writeReport } from './report.js';

const categories = ['agree', 'differ', 'only A converged', 'only B converged', 'both refused', 'skipped'];
const tally = () => Object.fromEntries(categories.map((name) => [name, 0]));

function tolerance(path, a, b, A, B) {
  const field = path.at(-1);
  const scale = Math.max(Math.abs(a), Math.abs(b));
  const temperature = Math.max(A.context?.temperature ?? 298.15, B.context?.temperature ?? 298.15);
  const RT = R * temperature, VT = RT / F;
  if (path.includes('mu')) return 1e-8 * RT + 1e-9 * scale;
  if (path.includes('phi') || field === 'V' || field === 'terminalVoltage' ||
      (field === 'drive' && A.data?.driveKind === 'V' && B.data?.driveKind === 'V')) {
    return 1e-8 * VT + 1e-9 * scale;
  }
  if (field === 'current' || (field === 'drive' && A.data?.driveKind === 'I' && B.data?.driveKind === 'I')) {
    const area = Math.max(A.context?.currentArea ?? 1, B.context?.currentArea ?? 1);
    return 1e-9 * area + 1e-7 * scale;
  }
  if (path[0] === 'Z') {
    const i = field;
    const size = ({ data: { Z } }) => Math.hypot(
      ...(Array.isArray(Z.re) && Array.isArray(Z.im) ? [Z.re[i], Z.im[i]].filter(Number.isFinite) : []),
    );
    return 1e-7 * Math.max(size(A), size(B), scale, 1e-30);
  }
  if (path.includes('conservation')) {
    if (field === 'drift') return 1e-8;
    if (['amount', 'reference', 'intake'].includes(field)) {
      const stretch = (result) => path.slice(0, -1).reduce((value, k) => value[k], result.data);
      const values = [stretch(A), stretch(B)].flatMap(({ amount, reference }) => [amount, reference]);
      return 1e-8 * Math.max(scale, 1e-30, ...values.filter(Number.isFinite).map(Math.abs));
    }
  }
  if (field === 'error' || path[0] === 'impedanceError') return 1e-6 * Math.max(scale, 1e-15);
  if (['region', 'regions', 'between'].includes(path.at(-2))) return 0; // indices
  return 1e-8 * Math.max(scale, 1e-30);
}

function pathName(path) {
  return path.reduce((name, k) => name + (typeof k === 'number' ? `[${k}]` : `${name ? '.' : ''}${k}`), '');
}

function differences(A, B) {
  let worst, numericCount = 0, otherCount = 0;
  const other = [];
  function metadata(path, a, b, issue) {
    otherCount++;
    if (other.length < 8) other.push({ quantity: pathName(path), a, b, issue });
  }
  function visit(a, b, path) {
    if (a === b) return;
    if (typeof a === 'number' && typeof b === 'number') {
      const delta = Math.abs(a - b), limit = tolerance(path, a, b, A, B);
      if (delta > limit) {
        numericCount++;
        const ratio = delta / limit;
        if (!worst || ratio > worst.ratio) worst = { quantity: pathName(path), a, b, delta, limit, ratio };
      }
    } else if (Array.isArray(a) && Array.isArray(b)) {
      if (a.length !== b.length) metadata([...path, 'length'], a.length, b.length, 'different lengths');
      for (let i = 0; i < Math.min(a.length, b.length); i++) visit(a[i], b[i], [...path, i]);
    } else if (a && b && typeof a === 'object' && typeof b === 'object' && !Array.isArray(a) && !Array.isArray(b)) {
      for (const k of [...new Set([...Object.keys(a), ...Object.keys(b)])].sort()) {
        if (!Object.hasOwn(a, k) || !Object.hasOwn(b, k)) {
          metadata([...path, k], Object.hasOwn(a, k) ? 'present' : 'missing', Object.hasOwn(b, k) ? 'present' : 'missing', 'different fields');
        } else visit(a[k], b[k], [...path, k]);
      }
    } else {
      metadata(path, typeof a === 'object' && a !== null ? 'object' : a, typeof b === 'object' && b !== null ? 'object' : b, 'different values');
    }
  }
  visit(A.data ?? {}, B.data ?? {}, []);
  visit(A.warnings ?? [], B.warnings ?? [], ['warnings']);
  return { numericCount, otherCount, ...(worst && { worst }), ...(other.length && { other }) };
}

function classify(A, B) {
  if (!A || !B || A.kind !== B.kind) {
    return { category: 'differ', otherCount: 1, other: [{ quantity: 'kind', a: A?.kind, b: B?.kind, issue: 'different call sequence' }] };
  }
  if (A.status === 'skipped' || B.status === 'skipped') {
    return { category: 'skipped', messageA: A.message, messageB: B.message };
  }
  if (A.status === 'refused' || B.status === 'refused') {
    const category = A.status === B.status ? 'both refused' : A.status === 'ok' ? 'only A converged' : 'only B converged';
    return {
      category, messageA: A.message, messageB: B.message,
      ...(category === 'both refused' && { sameRefusal: A.message === B.message }),
    };
  }
  const diff = differences(A, B);
  return { category: diff.numericCount || diff.otherCount ? 'differ' : 'agree', ...diff };
}

function summaryTable(label, entries) {
  return [
    `| ${label} | ${categories.join(' | ')} |`,
    `| ${[label, ...categories].map(() => '---').join(' | ')} |`,
    ...Object.entries(entries).map(([name, counts]) =>
      `| ${cell(name)} | ${categories.map((c) => counts[c]).join(' | ')} |`),
  ].join('\n');
}

export function compare(a, b) {
  const A = readManifest(a, 'replay'), B = readManifest(b, 'replay');
  if (A.manifest.corpus !== B.manifest.corpus || A.files.join() !== B.files.join()) {
    throw new Error('compare requires two complete replays of the same corpus');
  }
  const counts = tally(), byOrigin = Object.create(null), bySource = Object.create(null), byKind = Object.create(null);
  const scenarios = [], ranked = [], structural = [];
  let changedRefusals = 0;
  for (const file of A.files) {
    const left = readJSON(join(a, file)), right = readJSON(join(b, file));
    if (left.id !== right.id || originName(left.origin) !== originName(right.origin)) throw new Error(`${file}: scenario identity differs`);
    const { id, origin, solverAccess } = left;
    const callsA = [{ ...left.constructor, kind: 'constructor' }, ...left.calls];
    const callsB = [{ ...right.constructor, kind: 'constructor' }, ...right.calls];
    const calls = [];
    for (let index = 0; index < Math.max(callsA.length, callsB.length); index++) {
      const kind = callsA[index]?.kind ?? callsB[index].kind;
      const comparison = classify(callsA[index], callsB[index]);
      const { category, worst, sameRefusal } = comparison;
      calls.push({ index, kind, ...comparison });
      counts[category]++;
      (byOrigin[originName(origin)] ??= tally())[category]++;
      (bySource[originGroup(origin)] ??= tally())[category]++;
      (byKind[kind] ??= tally())[category]++;
      if (worst) ranked.push({ id, origin, index, kind, ...worst });
      else if (category === 'differ' && structural.length < 10) {
        structural.push({ id, origin, index, kind, ...comparison.other[0] });
      }
      if (sameRefusal === false) changedRefusals++;
    }
    scenarios.push({ id, origin, solverAccess, calls });
  }
  const worst = ranked.sort((a, b) => b.ratio - a.ratio).slice(0, 10);
  const table = [
    '| Scenario and origin | Call | Quantity | A | B | Absolute Δ | Tolerance | Δ/tolerance |',
    '| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |',
    ...worst.map((r) => `| ${r.id} ${cell(originName(r.origin))} | ${r.index} ${r.kind} | ${cell(r.quantity)} | ${amount(r.a)} | ${amount(r.b)} | ${amount(r.delta)} | ${amount(r.limit)} | ${amount(r.ratio)} |`),
  ].join('\n');
  const otherWorst = structural.slice(0, 10 - worst.length);
  const otherTable = otherWorst.map((r) =>
    `- ${r.id} ${originName(r.origin)}, call ${r.index} ${r.kind}, ${r.quantity}: ${r.issue} (${r.a} → ${r.b})`).join('\n');
  const markdown = [
    '# Differential oracle', `A: \`${a}\`  \nB: \`${b}\`\n`,
    summaryTable('All calls', { Total: counts }),
    `Both refused with different messages in ${changedRefusals} calls. JSON includes every call, refusal message, and up to eight structural or diagnostic differences per call.`,
    '## Worst numeric differences', worst.length ? table : 'No numeric differences exceeded tolerance.',
    ...(otherWorst.length ? ['## Structural or diagnostic differences', otherTable] : []),
    '## By source', summaryTable('Source', bySource),
    '<details><summary>By test or generated case</summary>', summaryTable('Origin', byOrigin), '</details>',
    '## By call kind', summaryTable('Call', byKind),
  ].join('\n\n');
  console.log(`${scenarios.length} scenarios: ${categories.map((c) => `${counts[c]} ${c}`).join(', ')}.`);
  if (counts.differ + counts['only A converged'] + counts['only B converged'] + changedRefusals === 0) {
    console.log('All comparable results match, including refusal messages.');
  }
  for (const x of worst) console.log(`  ${x.id} ${originName(x.origin)} | ${x.index} ${x.kind} | ${x.quantity} | Δ ${amount(x.delta)} (${amount(x.ratio)}× tolerance)`);
  for (const x of otherWorst) console.log(`  ${x.id} ${originName(x.origin)} | ${x.index} ${x.kind} | ${x.quantity} | ${x.issue}`);
  writeReport(b, 'compare', { version: 1, a, b, counts, byOrigin, bySource, byKind, changedRefusals, worst, otherWorst, scenarios }, markdown);
}
