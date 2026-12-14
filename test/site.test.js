// The website's build (tools/site.js): the demos on the built library. The site itself is run in CI's
// bundle job (npm run site, then smoke with SITE=1); here, the rewriting, with no bundle needed.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { root } from '../tools/repo.js';
import { onDist, modulesOf, sitePage } from '../tools/site.js';

const text = (f) => readFileSync(join(root, f), 'utf8');
// dist/ stood in for: entries that share a chunk
const read = (path) => (path.startsWith('dist/') ? (path.includes('chunk') ? '' : 'import{a as b}from"./chunk-X.js";') : onDist(text(path), path));

test("an import of one of src/'s entries is dist/'s, and nothing else moves", () => {
  assert.equal(onDist("import { compile } from '../src/index.js';\nimport { live } from '../src/kit.js'; // ../src/index.js"),
    "import { compile } from '../dist/index.js';\nimport { live } from '../dist/kit.js'; // ../src/index.js");
  assert.throws(() => onDist("import { x } from '../src/kernels/marcus.js';", 'demos/y.html'), /demos\/y\.html imports \.\.\/src\/kernels\/marcus\.js/);
});

test('a page names every module its script reaches, once, by the path it loads it from', () => {
  assert.deepEqual(modulesOf("import { compile } from '../dist/index.js';\nimport { levels } from './common.js';", 'demos/x.html', read).sort(),
    ['demos/common.js', 'demos/helpers.js', 'dist/chunk-X.js', 'dist/index.js', 'dist/kit.js', 'dist/plot.js']);
});

for (const f of readdirSync(join(root, 'demos')).filter((d) => d.endsWith('.html'))) {
  test(`demos/${f} on the site loads dist/ alone, and preloads what it imports`, () => {
    const page = sitePage(text(`demos/${f}`), `demos/${f}`, read);
    assert.doesNotMatch(page.replace(/<!--[\s\S]*?-->/g, ''), /['"]\.\.\/src\//);
    const script = /<script type="module">([\s\S]*?)<\/script>/.exec(page)[1];
    const imports = [...script.matchAll(/from '(\.[^']+)'/g)].map((m) => m[1]);
    const preloads = [...page.matchAll(/<link rel="modulepreload" href="([^"]+)">/g)].map((m) => m[1]);
    assert.equal(new Set(preloads).size, preloads.length);
    for (const i of imports) assert.ok(preloads.includes(i), `${i} isn't preloaded`);
    if (f !== 'index.html') assert.ok(imports.length > 0);
    assert.equal(page.replace(/<link rel="modulepreload"[^>]*>\n/g, '').replaceAll("'../dist/", "'../src/"), text(`demos/${f}`), 'nothing else changes');
  });
}
