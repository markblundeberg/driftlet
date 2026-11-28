import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { emptyDirectory, readManifest, scenarioFiles, writeJSON } from './format.js';
import { runNode } from './process.js';

const worker = fileURLToPath(new URL('./replay-worker.js', import.meta.url));

export async function replay(corpus, out, root) {
  const { manifest, files } = readManifest(corpus, 'corpus');
  emptyDirectory(out);

  // Two workers plus the CLI keeps the total at three Node processes.
  const workers = Math.min(2, files.length);
  const results = await Promise.allSettled(Array.from({ length: workers }, (_, shard) =>
    runNode([worker, corpus, out, root, String(shard), String(workers)], { cwd: root, stdio: 'inherit' }),
  ));
  for (const [i, result] of results.entries()) {
    if (result.status === 'rejected') throw result.reason;
    const { status, signal } = result.value;
    if (status !== 0) throw new Error(`replay worker ${i} exited with ${signal ?? status}`);
  }
  if (scenarioFiles(out).length !== files.length) throw new Error('replay is missing scenario output');
  writeJSON(join(out, 'manifest.json'), {
    version: 1, kind: 'replay', corpus: manifest.corpus, root,
    scenarios: files.length, calls: manifest.calls,
  });
  console.log(`Replayed ${files.length} scenarios, ${manifest.calls} calls, with ${workers} capped worker processes.`);
}
