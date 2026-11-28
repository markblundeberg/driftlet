#!/usr/bin/env node
import { resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const usage = `Usage:
  node tools/oracle/oracle.js record CORPUS_DIR [--root TREE]
  node tools/oracle/oracle.js replay CORPUS_DIR OUT_DIR --root TREE
  node tools/oracle/oracle.js compare OUT_A OUT_B
  node tools/oracle/oracle.js selfcheck OUT_DIR`;

try {
  const [command, ...args] = process.argv.slice(2);
  if (command === '--help' && args.length === 0) {
    console.log(usage);
  } else {
    let root;
    const at = args.indexOf('--root');
    if (at !== -1) {
      const [, tree] = args.splice(at, 2);
      if (!tree || tree.startsWith('--')) throw new Error('--root needs a checkout directory');
      root = resolve(tree);
    }
    if (args.some((arg) => arg.startsWith('--'))) throw new Error('unknown option');
    const paths = args.map((path) => resolve(path));
    const start = process.hrtime.bigint();
    if (command === 'record' && paths.length === 1) {
      const { record } = await import('./record.js');
      await record(paths[0], root ?? fileURLToPath(new URL('../../', import.meta.url)));
    } else if (command === 'replay' && paths.length === 2 && root) {
      const { replay } = await import('./replay.js');
      await replay(...paths, root);
    } else if (command === 'compare' && paths.length === 2 && !root) {
      const { compare } = await import('./compare.js');
      compare(...paths);
    } else if (command === 'selfcheck' && paths.length === 1 && !root) {
      const { selfcheck } = await import('./selfcheck.js');
      selfcheck(paths[0]);
    } else {
      throw new Error(usage);
    }
    console.log(`${command} took ${(Number(process.hrtime.bigint() - start) / 1e9).toFixed(2)} s`);
  }
} catch (error) {
  console.error(error.message);
  process.exitCode = 2;
}
