import { join } from 'node:path';
import { originGroup, originName, readJSON, readManifest } from './format.js';
import { amount, cell, F, R, writeReport } from './report.js';

const categories = ['agree', 'differ', 'only A converged', 'only B converged', 'both refused', 'dropped', 'skipped'];
const cautionKinds = ['both warned', 'only A warned', 'only B warned'];
const tally = () => Object.fromEntries(categories.map((name) => [name, 0]));

// Tolerances. Each quantity is compared against its own scale, so that a difference counts where
// it is larger than what the two results can resolve of that quantity, and not where a quantity
// that nets to ~0 (a neutral device's charge, a current at rest) differs in its round-off. For a
// scalar, s = max(|A|, |B|); RT and VT = RT/F at the larger reported temperature. The scales an
// adapter gives in `checks` (README, "Adapter") are taken as the larger of A's and B's; where
// neither gives one, the term falls back as marked.
//
// - μ̄: 1e-8 RT + 1e-9 s. φ, terminal voltages and voltage drives: 1e-8 VT + 1e-9 s. (The levels
//   are the solution; every other tolerance is meant to be what 1e-8 thermal units allows.)
// - A terminal's current, and a current drive: 1e-7 max(s, the terminal's gross species current,
//   Σ|z F N_i| over what crosses it) + 1e-14 naturalCurrent (what the charged species could
//   carry: a current at rest resolves to ~4e-16 of it), plus on a time step 1e-13 chargeScale/dt,
//   the stored charges' round-off over the step. Without naturalCurrent, 1e-9 currentArea instead.
// - The device's net charge, `state.charge`: 1e-8 max(s, chargeScale), the stored charges it
//   is the net of (each box's |z|F c vol, the displacements, sheets, plates and ports).
// - Each component of Z: 1e-7 times the larger complex magnitude at that frequency, floored at
//   1e-30. A mode's `re` and `im`: 1e-8 times the larger of the two modes' magnitudes.
// - Error estimates (impedanceError, a mode's `error`): round-off estimates, which the docs call
//   cautious and which move with anything; they agree within a factor of 2 (½ s), or both under
//   what the estimated quantity is compared to (1e-7 for a relative error, 1e-8 |λ| for a mode).
// - Amounts and intake: 1e-8 times the larger stretch amount, reference, value or gross amount
//   (amountScale: Σ|c| vol, a floating metal's excess nets to ~0 between its faces), floored at
//   1e-30. Relative conservation drift: 1e-8.
// - Other scalars (node positions, times, …): 1e-8 max(s, 1e-30). Indices and text: exact.
function tolerance(path, a, b, A, B) {
  const field = path.at(-1);
  const scale = Math.max(Math.abs(a), Math.abs(b));
  const hint = (name) => Math.max(A.checks?.[name] ?? -Infinity, B.checks?.[name] ?? -Infinity);
  const temperature = Math.max(A.context?.temperature ?? 298.15, B.context?.temperature ?? 298.15);
  const RT = R * temperature, VT = RT / F;
  if (path.includes('mu')) return 1e-8 * RT + 1e-9 * scale;
  if (path.includes('phi') || field === 'V' || field === 'terminalVoltage' ||
      (field === 'drive' && A.data?.driveKind === 'V' && B.data?.driveKind === 'V')) {
    return 1e-8 * VT + 1e-9 * scale;
  }
  if (field === 'current' || (field === 'drive' && A.data?.driveKind === 'I' && B.data?.driveKind === 'I')) {
    const area = Math.max(A.context?.currentArea ?? 1, B.context?.currentArea ?? 1);
    const name = path.at(-3) === 'terminals' ? path.at(-2) : undefined;
    const gross = Math.max(0, ...[A, B].map((r) => r.checks?.terminalGross?.[name] ?? 0));
    const natural = hint('naturalCurrent');
    const stored = Math.max(0, ...[A, B].map(({ checks }) =>
      checks?.transient && checks.dt > 0 ? 1e-13 * (checks.chargeScale ?? 0) / checks.dt : 0));
    return 1e-7 * Math.max(scale, gross) + (natural >= 0 ? 1e-14 * natural : 1e-9 * area) + stored;
  }
  if (field === 'charge' && path.at(-2) === 'state') {
    return 1e-8 * Math.max(scale, hint('chargeScale'), 1e-30);
  }
  if (path[0] === 'Z') {
    const i = field;
    const size = ({ data: { Z } }) => Math.hypot(
      ...(Array.isArray(Z.re) && Array.isArray(Z.im) ? [Z.re[i], Z.im[i]].filter(Number.isFinite) : []),
    );
    return 1e-7 * Math.max(size(A), size(B), scale, 1e-30);
  }
  if (path.at(-3) === 'modes') {
    const mode = ({ data }) => data.modes?.[path.at(-2)];
    const size = Math.max(...[A, B].map((r) => Math.hypot(mode(r)?.re ?? 0, mode(r)?.im ?? 0)).filter(Number.isFinite), scale);
    if (field === 'error') return Math.max(0.5 * scale, 1e-8 * size, 1e-300);
    return 1e-8 * Math.max(size, 1e-30);
  }
  if (path[0] === 'impedanceError') return Math.max(0.5 * scale, 1e-7);
  if (path.includes('conservation')) {
    if (field === 'drift') return 1e-8;
    if (['amount', 'reference', 'intake'].includes(field)) {
      const k = path.at(-2);
      const stretch = (result) => path.slice(0, -1).reduce((value, key) => value[key], result.data);
      const values = [stretch(A), stretch(B)].flatMap(({ amount, reference }) => [amount, reference]);
      const gross = path.length === 4 ? [A, B].map((r) => r.checks?.amountScale?.[k] ?? 0) : [];
      return 1e-8 * Math.max(scale, 1e-30, ...[...values, ...gross].filter(Number.isFinite).map(Math.abs));
    }
  }
  if (field === 'error') return 1e-6 * Math.max(scale, 1e-15);
  if (['region', 'regions', 'between'].includes(path.at(-2))) return 0; // indices
  return 1e-8 * Math.max(scale, 1e-30);
}

function pathName(path) {
  return path.reduce((name, k) => name + (typeof k === 'number' ? `[${k}]` : `${name ? '.' : ''}${k}`), '');
}

// What isn't compared (README, "Adapter"): a field either adapter lists in `unread` (data paths,
// array indices left out: 'state.charge', 'points.state.conservation'), since its version doesn't
// read that quantity out; and free text, a stability's or branch's `reason` and a branch's `end`,
// worded by each version (the verdict, the events and the points are compared). Warnings are
// compared apart, as cautions (each call's 'both warned', 'only A warned' or 'only B warned'), and
// don't decide a call's category: their wording is each version's own.
const FREE_TEXT = new Set(['reason', 'end']);
function differences(A, B) {
  let worst, numericCount = 0, otherCount = 0;
  const other = [];
  const unread = new Set([...(A.unread ?? []), ...(B.unread ?? [])]);
  const skip = (path) => unread.has(path.filter((k) => typeof k !== 'number').join('.')) || FREE_TEXT.has(path.at(-1));
  function metadata(path, a, b, issue) {
    otherCount++;
    if (other.length < 8) other.push({ quantity: pathName(path), a, b, issue });
  }
  function visit(a, b, path) {
    if (a === b || skip(path)) return;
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
        if (skip([...path, k])) continue;
        if (!Object.hasOwn(a, k) || !Object.hasOwn(b, k)) {
          metadata([...path, k], Object.hasOwn(a, k) ? 'present' : 'missing', Object.hasOwn(b, k) ? 'present' : 'missing', 'different fields');
        } else visit(a[k], b[k], [...path, k]);
      }
    } else {
      metadata(path, typeof a === 'object' && a !== null ? 'object' : a, typeof b === 'object' && b !== null ? 'object' : b, 'different values');
    }
  }
  visit(A.data ?? {}, B.data ?? {}, []);
  return { numericCount, otherCount, ...(worst && { worst }), ...(other.length && { other }) };
}

function caution(A, B) {
  const a = (A?.warnings ?? []).length > 0, b = (B?.warnings ?? []).length > 0;
  return a && b ? 'both warned' : a ? 'only A warned' : b ? 'only B warned' : null;
}
const wording = (w) => (typeof w === 'string' ? w : `${w?.code ?? ''}: ${w?.message ?? ''}`);

function classify(A, B) {
  if (!A || !B || A.kind !== B.kind) {
    return { category: 'differ', otherCount: 1, other: [{ quantity: 'kind', a: A?.kind, b: B?.kind, issue: 'different call sequence' }] };
  }
  if (A.status === 'skipped' || B.status === 'skipped') {
    return { category: 'skipped', messageA: A.message, messageB: B.message };
  }
  // a call one adapter says its version has no counterpart for, by design (a cold-start readout in a
  // version with no unsolved state): neither an answer nor a refusal to weigh
  if (A.dropped || B.dropped) return { category: 'dropped', messageA: A.message, messageB: B.message };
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
  const cautions = Object.fromEntries(cautionKinds.map((k) => [k, 0])), cautionExamples = Object.fromEntries(cautionKinds.slice(1).map((k) => [k, []]));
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
      const warned = callsA[index]?.status === 'ok' && callsB[index]?.status === 'ok' ? caution(callsA[index], callsB[index]) : null;
      if (warned) {
        cautions[warned]++;
        comparison.caution = warned;
        comparison.warningsA = (callsA[index].warnings ?? []).map(wording);
        comparison.warningsB = (callsB[index].warnings ?? []).map(wording);
        if (cautionExamples[warned]?.length < 10) cautionExamples[warned].push({ id, origin, index, kind, warnings: warned === 'only A warned' ? comparison.warningsA : comparison.warningsB });
      }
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
    '## Cautions', `Calls both versions answered, by their warnings: ${cautionKinds.map((k) => `${cautions[k]} ${k}`).join(', ')}. Warnings don't decide a call's category.`,
    ...cautionKinds.slice(1).filter((k) => cautionExamples[k].length).map((k) => [`${k}:`, ...cautionExamples[k].map((x) =>
      `- ${x.id} ${originName(x.origin)}, call ${x.index} ${x.kind}: ${cell(x.warnings.join(' / ').slice(0, 300))}`)].join('\n')),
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
  writeReport(b, 'compare', { version: 1, a, b, counts, cautions, byOrigin, bySource, byKind, changedRefusals, worst, otherWorst, scenarios }, markdown);
}
