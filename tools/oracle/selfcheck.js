import { join } from 'node:path';
import { originName, readJSON, readManifest } from './format.js';
import { amount, cell, F, R, writeReport } from './report.js';

export function selfcheck(dir) {
  const { manifest, files } = readManifest(dir, 'replay');
  const violations = [], checked = Object.create(null);
  let states = 0;
  for (const file of files) {
    const { id, origin, calls } = readJSON(join(dir, file));
    for (const [index, call] of calls.entries()) {
      const { data, context, checks, status, kind } = call;
      if (status !== 'ok') continue;

      function test(invariant, quantity, error, limit, values) {
        checked[invariant] = (checked[invariant] ?? 0) + 1;
        if (!Number.isFinite(error) || error > limit) {
          violations.push({ id, origin, index: index + 1, kind, invariant, quantity, error, limit, ratio: error / limit, values });
        }
      }
      const temperature = context?.temperature ?? 298.15;
      const VT = R * temperature / F, area = context?.currentArea ?? 1;
      function checkState(state, path, hints) {
        states++;
        const terminals = state.terminals ?? {};
        const currents = Object.values(terminals).map((terminal) => terminal.current);
        if ((state.steady || hints?.transient) && currents.length > 0) {
          const finite = currents.every(Number.isFinite);
          const sum = finite ? currents.reduce((total, current) => total + current, 0) : Infinity;
          const net = finite ? currents.reduce((total, current) => total + Math.abs(current), 0) : 0;
          // Each term is a resolution in the device's own scale (README, "Tolerances and
          // invariants"): the Newton contract's 1e-6 of the species currents through the terminals,
          // round-off in what the charged species could carry (or, where the adapter doesn't say,
          // 1e-9 A/m²), and on a time step the stored charges' round-off over the step.
          const gross = Math.max(net, hints?.grossCurrent ?? 0);
          const carry = hints?.naturalCurrent !== undefined ? 1e-14 * hints.naturalCurrent : 1e-9 * area;
          const stored = hints?.transient && hints.dt > 0 ? 1e-13 * (hints.chargeScale ?? 0) / hints.dt : 0;
          const limit = 1e-6 * gross + carry + stored;
          test('Kirchhoff', `${path}.terminals`, Math.abs(sum), limit, { sum, currents });
        }
        if (terminals.left && terminals.right && state.terminalVoltage !== undefined) {
          const expected = terminals.right.V - terminals.left.V;
          test('terminal voltage', `${path}.terminalVoltage`, Math.abs(state.terminalVoltage - expected), 1e-10 * VT,
            { actual: state.terminalVoltage, expected });
        }
        if (hints?.equilibrium) {
          const ranges = hints.equilibrium === true
            ? Object.keys(state.mu ?? {}).map((species) => ({ species, from: 0, to: state.mu[species].length - 1 }))
            : hints.equilibrium;
          for (const { species, from, to } of ranges) {
            const levels = state.mu?.[species];
            let lo = Infinity, hi = -Infinity, count = 0;
            for (let k = from; levels && k <= to; k++) {
              if (!Number.isFinite(levels[k])) continue;
              count++;
              lo = Math.min(lo, levels[k]);
              hi = Math.max(hi, levels[k]);
            }
            if (count >= 2) {
              test('equilibrium', `${path}.mu.${species}[${from}…${to}]`, (hi - lo) / (R * temperature), 1e-6,
                { min: lo, max: hi });
            }
          }
        }
        if (hints?.transient) {
          // the adapter's own book of what the device conserves at its drive (checks.amounts: each
          // { label, amount, closed, reference }, the reference the call's start), where its version
          // reads one out in place of 1.x's per-stretch ledger
          for (const { label, amount, closed, reference } of hints.amounts ?? []) {
            if (!closed || !Number.isFinite(reference)) continue;
            const scale = Math.max(Math.abs(amount), Math.abs(reference), 1e-300);
            test('closed amount', `${path}.amounts.${label}`, Math.abs(amount - reference) / scale, 1e-6, { amount, reference });
          }
          for (const [k, stretch] of (state.conservation ?? []).entries()) {
            if (stretch.connected || stretch.reactive) continue;
            const { species, regions, amount, reference, intake } = stretch;
            // Against the stretch's gross amount where the adapter gives it: a floating metal's
            // excess carriers net to ~0 between the ±σ at its faces.
            const scale = Math.max(Math.abs(amount), Math.abs(reference), hints.amountScale?.[k] ?? 0, 1e-300);
            test('closed amount', `${path}.conservation.${species}[${regions.join('…')}]`,
              Math.abs(amount - reference) / scale, 1e-6, { amount, reference, intake });
          }
        }
      }
      if (data?.state) checkState(data.state, 'state', checks);
      for (const [i, point] of (data?.points ?? []).entries()) {
        if (point.state) checkState(point.state, `points[${i}].state`);
      }
    }
  }
  violations.sort((a, b) => b.ratio - a.ratio);
  const worst = violations.slice(0, 10);
  const table = [
    '| Scenario and origin | Call | Invariant | Quantity | Error | Limit | Error/limit |',
    '| --- | --- | --- | --- | ---: | ---: | ---: |',
    ...worst.map((r) => `| ${r.id} ${cell(originName(r.origin))} | ${r.index} ${r.kind} | ${r.invariant} | ${cell(r.quantity)} | ${amount(r.error)} | ${amount(r.limit)} | ${amount(r.ratio)} |`),
  ].join('\n');
  const summary = `${manifest.scenarios} scenarios, ${states} states. ${violations.length} violations across ${Object.values(checked).reduce((a, b) => a + b, 0)} checks.`;
  console.log(summary);
  for (const entry of worst) {
    console.log(`  ${entry.id} ${originName(entry.origin)} | ${entry.index} ${entry.kind} | ${entry.invariant} | ${entry.quantity} | ${amount(entry.ratio)}× limit`);
  }
  const markdown = [
    '# Oracle selfcheck', summary,
    ...Object.entries(checked).map(([name, count]) =>
      `- ${name}: ${violations.filter((v) => v.invariant === name).length} violations in ${count} checks`),
    '## Worst violations', worst.length ? table : 'No violations.',
  ].join('\n\n');
  writeReport(dir, 'selfcheck', { version: 1, scenarios: manifest.scenarios, states, checked, violations }, markdown);
}
