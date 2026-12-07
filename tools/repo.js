// The repository's root, and the pages whose examples the docs tests run (test/docs.test.js) and
// whose figures tools/figures.js draws.
import { existsSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join, resolve } from 'node:path';

export const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');

/** The pages whose examples the docs tests run: the README, the agent guide and docs/*.md. */
export function docFiles() {
  const docs = existsSync(join(root, 'docs')) ? readdirSync(join(root, 'docs')).filter((f) => f.endsWith('.md')).sort() : [];
  return ['README.md', 'llms.txt', ...docs.map((f) => `docs/${f}`)];
}
