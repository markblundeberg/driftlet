// Which source tree a page of the docs runs against, while 1.x and 2.0 share the repo (on `next`,
// before the cutover renames src2/ to src/). A page rewritten for 2.0 says so on its first line,
//
//   <!-- driftlet 2.0: its examples run against src2/ until the cutover (tools/trees.js) -->
//
// (a comment: GitHub and npm don't show it). test2/docs.test.js runs the marked pages against
// src2/, and test/docs.test.js (1.x's) the rest against src/. A demo page is 2.0's when its
// script imports '../src2/'. After the cutover src/ is 2.0's, every page runs against it, and
// test2's docs test refuses a marker left behind. (`oneX` is test2/api-migration.test.js's rule.)
import { existsSync, readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join, resolve } from 'node:path';

export const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const pkg = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'));

/** src/ is 1.x's (and 2.0 is src2/): `next` before the cutover. */
export const oneX = pkg.version.startsWith('1.') && existsSync(join(root, 'src/device.js'));

/** The first line that marks a page as 2.0's. */
export const MARK = /^<!-- driftlet 2\.0\b/;
export const marked = (text) => MARK.test(text);

/** The tree a page's examples import: 'src2' for a marked page before the cutover, else 'src'. */
export const treeOf = (text) => (oneX && marked(text) ? 'src2' : 'src');

/** A demo page's tree, by what its module scripts import. */
export const pageTreeOf = (html) => (oneX && /from '\.\.\/src2\//.test(html) ? 'src2' : 'src');

/** The pages whose examples the docs tests run: the README, the agent guide and docs/*.md. */
export function docFiles() {
  const docs = existsSync(join(root, 'docs')) ? readdirSync(join(root, 'docs')).filter((f) => f.endsWith('.md')).sort() : [];
  return ['README.md', 'llms.txt', ...docs.map((f) => `docs/${f}`)];
}
