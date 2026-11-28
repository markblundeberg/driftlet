import { createHash } from 'node:crypto';
import { closeSync, mkdirSync, openSync, readdirSync, readFileSync, rmSync } from 'node:fs';
import { join, relative } from 'node:path';
import { fileURLToPath } from 'node:url';
import { emptyDirectory, originName, scenarioID, writeJSON } from './format.js';
import { runNode } from './process.js';

const preload = new URL('./record-hook.js', import.meta.url).href;

function collect(dir, store, state) {
  // IDs in each journal follow construction order. A worker gets its own journal so a
  // terminated worker still leaves its complete calls and doesn't race another writer.
  const journals = readdirSync(dir).sort((a, b) => a.localeCompare(b, 'en', { numeric: true }));
  for (const journal of journals) {
    const devices = new Map();
    for (const line of readFileSync(join(dir, journal), 'utf8').trimEnd().split('\n')) {
      const { id, origin, skipped, definition, call, solverAccess } = JSON.parse(line);
      if (skipped) {
        const key = originName(origin), counts = state.skippedDefinitions[key] ??= {};
        counts[skipped] = (counts[skipped] ?? 0) + 1;
      } else if (definition) {
        devices.set(id, { origin, definition, calls: [] });
      } else {
        const device = devices.get(id);
        if (solverAccess) device.solverAccess = true;
        else device.calls.push(call);
      }
    }
    for (const device of devices.values()) {
      const id = scenarioID(state.scenarios++);
      state.calls += device.calls.length;
      state.skippedCalls += device.calls.filter((call) => call.skipped).length;
      if (device.solverAccess) state.withSolverAccess++;
      const scenario = { id, ...device };
      state.digest.update(JSON.stringify(scenario)).update('\n');
      writeJSON(join(store, `${id}.json`), scenario);
    }
  }
}

export async function record(dir, root) {
  emptyDirectory(dir);
  const logs = join(dir, 'record-logs'), journals = join(dir, 'journals');
  mkdirSync(logs);
  mkdirSync(journals);
  const tests = readdirSync(join(root, 'test'), { recursive: true }).filter((name) => name.endsWith('.test.js')).sort();
  const jobs = [
    ...tests.map((name) => ({ suite: 'test', file: join('test', name), args: [] })),
    { suite: 'stress', file: 'bench/stress.js', args: ['--n', '8'] },
    { suite: 'combos', file: 'bench/combos/run.js', args: ['--n', '8'] },
  ];
  const state = {
    scenarios: 0, calls: 0, skippedCalls: 0, withSolverAccess: 0, skippedDefinitions: Object.create(null),
    digest: createHash('sha256'),
  };
  const jobsWithFailures = [];
  for (const [index, { suite, file, args }] of jobs.entries()) {
    const job = join(journals, String(index));
    mkdirSync(job);
    const log = join(logs, `${scenarioID(index)}-${file.replaceAll('/', '-')}.log`);
    const fd = openSync(log, 'w');
    let status, signal;
    try {
      ({ status, signal } = await runNode([file, ...args], {
        cwd: root,
        env: {
          ...process.env,
          NODE_OPTIONS: `${process.env.NODE_OPTIONS ?? ''} --import=${preload}`.trim(),
          DRIFTLET_ORACLE_ROOT: root,
          DRIFTLET_ORACLE_SUITE: suite,
          DRIFTLET_ORACLE_TEST: file,
          DRIFTLET_ORACLE_JOURNALS: job,
        },
        stdio: ['ignore', fd, fd],
      }));
    } finally {
      closeSync(fd);
    }
    if (signal || status !== 0) {
      jobsWithFailures.push({ file, status, signal, log: relative(dir, log) });
      console.log(`record: ${file} exited with ${signal ?? status}; see ${log}`);
    }
    collect(job, dir, state);
    rmSync(job, { recursive: true });
  }
  rmSync(journals, { recursive: true });
  const { digest, ...counts } = state;
  const skipped = Object.values(counts.skippedDefinitions).flatMap(Object.values).reduce((a, b) => a + b, 0);
  if (!counts.scenarios) throw new Error(`record: no scenarios captured; inspect ${logs}`);
  writeJSON(join(dir, 'manifest.json'), {
    version: 1, kind: 'corpus', corpus: digest.digest('hex'), ...counts,
    skipped, jobs: jobs.length, jobsWithFailures,
  });
  console.log(`Recorded ${counts.scenarios} scenarios, ${counts.calls} calls, ${skipped} skipped definitions and ${counts.skippedCalls} skipped calls (${jobsWithFailures.length} of ${jobs.length} jobs exited nonzero).`);
}
