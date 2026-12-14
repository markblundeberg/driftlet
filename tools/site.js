// The website as it's published (.github/workflows/pages.yml): the repository's files, its demos loading
// the built library from dist/ where in the repository they load src/, a few files for about a hundred.
//
//   npm run build && npm run site      into _site/ (SITE=1 npm run smoke runs the demos from there)
//
// The demos themselves aren't built: an import of one of src/'s entries is pointed at dist/'s, and each
// page names the modules it will need in its head (modulepreload), so that they're fetched together and
// not one found inside another. Everything else is copied as it is, src/ too: the links to it hold.
import { execFileSync } from 'node:child_process';
import { cpSync, existsSync, mkdirSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs';
import { dirname, join, posix } from 'node:path';
import { pathToFileURL } from 'node:url';
import { root } from './repo.js';

const ENTRY = /(['"])\.\.\/src\/(index|kit|plot|worker)\.js\1/g;
const IMPORT = /(?:\bfrom|\bimport)\s*(['"])(\.{1,2}\/[^'"]+\.js)\1/g;

/** A demo's code with its imports of src/'s entries pointed at dist/'s. Throws on any other module of src/ (a second copy of driftlet). */
export function onDist(code, name = 'the code') {
  const out = code.replace(ENTRY, '$1../dist/$2.js$1');
  const left = [...out.matchAll(IMPORT)].find((m) => m[2].startsWith('../src/'));
  if (left) throw new Error(`site: ${name} imports ${left[2]}, which dist/ has no entry for`);
  return out;
}

/** The modules a module's static imports reach, as paths in the site, nearest first. read(path) → its code. */
export function modulesOf(code, from, read) {
  const found = new Set(), queue = [[code, from]];
  for (let next; (next = queue.shift());) {
    for (const m of next[0].matchAll(IMPORT)) {
      const path = posix.join(posix.dirname(next[1]), m[2]);
      if (found.has(path)) continue;
      found.add(path);
      queue.push([read(path), path]);
    }
  }
  return [...found];
}

/** A demo page on dist/: its module script's imports, and a modulepreload in its head for each module they reach. */
export function sitePage(html, name, read) {
  return html.replace(/(<script type="module">)([\s\S]*?)(<\/script>)/, (_, open, script, close) => open + onDist(script, name) + close)
    .replace('</head>', () => {
      const script = /<script type="module">([\s\S]*?)<\/script>/.exec(html)?.[1] ?? '';
      const links = modulesOf(onDist(script, name), name, read).map((p) => `<link rel="modulepreload" href="${posix.relative(posix.dirname(name), p).replace(/^(?!\.)/, './')}">\n`);
      return `${links.join('')}</head>`;
    });
}

/** The site, built into `out`; returns its pages and the modules each loads. */
export function buildSite(out = join(root, '_site')) {
  if (!existsSync(join(root, 'dist/index.js'))) throw new Error('site: dist/ has no bundle: npm run build first');
  rmSync(out, { recursive: true, force: true });
  const files = execFileSync('git', ['ls-files', '-z', '--cached', '--others', '--exclude-standard'], { cwd: root, encoding: 'utf8' }).split('\0').filter((f) => f && !f.startsWith('.') && existsSync(join(root, f)));
  for (const f of files) {
    mkdirSync(dirname(join(out, f)), { recursive: true });
    cpSync(join(root, f), join(out, f));
  }
  cpSync(join(root, 'dist'), join(out, 'dist'), { recursive: true });
  const demos = readdirSync(join(root, 'demos')), read = (path) => readFileSync(join(out, path), 'utf8'), pages = {};
  for (const f of demos.filter((d) => d.endsWith('.js'))) writeFileSync(join(out, 'demos', f), onDist(read(`demos/${f}`), `demos/${f}`));
  for (const f of demos.filter((d) => d.endsWith('.html'))) {
    const html = sitePage(read(`demos/${f}`), `demos/${f}`, read);
    writeFileSync(join(out, 'demos', f), html);
    pages[f] = [...html.matchAll(/<link rel="modulepreload" href="([^"]+)">/g)].map((m) => m[1]);
  }
  return { out, files: files.length, pages };
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  const { out, files, pages } = buildSite(process.argv[2] && join(process.cwd(), process.argv[2]));
  const most = Math.max(...Object.values(pages).map((p) => p.length));
  console.log(`${out}: ${files} files and dist/; ${Object.keys(pages).length} pages in demos/, each loading ${most} modules at most`);
}
