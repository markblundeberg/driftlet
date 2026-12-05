import { test } from 'node:test';
import assert from 'node:assert/strict';
import { existsSync, readFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { root, oneX, marked, treeOf, pageTreeOf, docFiles } from '../tools/trees.js';
import { figuresOf, figureBlocks, drawFigure } from '../tools/figures.js';
import { blocksOf, runExample, runPage, sameDrawing, listingOf, toRepo } from './docs-run.js';

// 2.0's docs, run: every ```js block in the README, the agent guide and docs/*.md runs against
// 2.0 and prints what its `// =>` comments say, every ```html page draws and redraws, every figure
// is what its block draws (test2/docs-run.js says how, and tools/figures.js). Until the cutover,
// a page is 2.0's when its first line says so (tools/trees.js), its examples import src2/, and the
// rest stay 1.x's test/docs.test.js's; after it, every page is 2.0's, and no marker is left.
const pkg = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'));
const text = (file) => readFileSync(join(root, file), 'utf8');
const files = docFiles().filter((f) => existsSync(join(root, f)) && treeOf(text(f)) === (oneX ? 'src2' : 'src'));

for (const file of files) {
  const tree = treeOf(text(file));
  const { examples, pages } = blocksOf(text(file));
  examples.forEach(({ code, line }, k) => {
    test(`${file}: example ${k + 1} (line ${line}) runs on 2.0, and prints what its comments say`, () => runExample(code, tree, `${file}:${line}`));
  });
  pages.forEach(({ page, line }, k) => {
    test(`${file}: page ${k + 1} (line ${line}) draws on 2.0, and redraws when its control moves`, () => runPage(page, tree, `${file}:${line}`));
  });
  if (!file.startsWith('docs/')) continue;
  for (const block of figuresOf(file, text(file))) {
    test(`${file}: figure ${block.name} is what its example draws on 2.0, and the page shows it`, async () => {
      const path = join(root, 'docs/figures', `${block.name}.svg`);
      assert.ok(existsSync(path), `no docs/figures/${block.name}.svg: npm run figures`);
      assert.ok(sameDrawing(readFileSync(path, 'utf8'), await drawFigure(block)), `docs/figures/${block.name}.svg isn't what its example in ${file} draws now: npm run figures, and look at what changed`);
      assert.ok(text(file).includes(`](figures/${block.name}.svg)`), `${file} doesn't show figures/${block.name}.svg`);
    });
  }
}

test('every figure in docs/figures is drawn by one example (on either tree)', () => {
  const names = figureBlocks().map((b) => b.name);
  assert.deepEqual([...new Set(names)], names, 'two examples draw a figure of the same name');
  const svgs = existsSync(join(root, 'docs/figures')) ? readdirSync(join(root, 'docs/figures')) : [];
  assert.deepEqual(svgs.sort(), names.map((n) => `${n}.svg`).sort());
});

test(`the 2.0 pages (${files.join(', ') || 'none yet'}) carry the marker on their first line, and no page below it`, () => {
  // (below the first line a page would run as 1.x's, and its 2.0 examples fail there)
  for (const f of docFiles().filter((f) => existsSync(join(root, f)))) {
    const below = text(f).split('\n').slice(1).findIndex((l) => /<!-- driftlet 2\.0\b/.test(l));
    assert.equal(below, -1, `${f}:${below + 2}: the 2.0 marker belongs on the first line`);
  }
});

test('after the cutover, no page still carries the 2.0 marker', { skip: oneX && 'src/ is 1.x: the marker says which pages are 2.0\'s' }, () => {
  assert.deepEqual(docFiles().filter((f) => existsSync(join(root, f)) && marked(text(f))), [], 'strip the first line `<!-- driftlet 2.0 … -->` (tools/trees.js)');
});

// The front door, once the agent guide is 2.0's: its CDN pin, and the starter page as its template.
const guide = files.includes('llms.txt');
test('the agent guide pins the CDN version being released', { skip: !guide && 'llms.txt is still 1.x\'s' }, () => {
  const pinned = new Set([...text('llms.txt').matchAll(/driftlet@([^/]+)\//g)].map((m) => m[1]));
  assert.equal(pinned.size, 1, [...pinned].join(', '));
  if (pkg.version !== '0.0.0') assert.deepEqual([...pinned], [pkg.version]);
});

test("the starter page is the agent guide's slider template", { skip: !guide && 'llms.txt is still 1.x\'s' }, () => {
  const block = /## Template: a live page with a slider[\s\S]*?```html\n([\s\S]*?)```/.exec(text('llms.txt'))?.[1];
  assert.ok(block, 'llms.txt has a "## Template: a live page with a slider" with an ```html page');
  const page = text('demos/starter.html');
  assert.equal(listingOf(page), block, 'the listing on demos/starter.html differs from llms.txt');
  const running = /<script type="module">\n([\s\S]*?)<\/script>/.exec(page)[1];
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(block)[1];
  assert.equal(running, toRepo(script, pageTreeOf(page)), 'the script running on demos/starter.html differs from llms.txt');
  for (const id of ['V', 'readout', 'figure']) assert.ok(page.includes(`id="${id}"`), `no #${id} on the page`);
});

// Each recipe page beside the starter (demos/*-starter.html) that runs on 2.0 shows, as a page to
// copy, exactly the script it runs, imports aside, at the CDN version being released; and so does
// the starter itself while the agent guide, whose template it is, is still 1.x's.
for (const name of readdirSync(join(root, 'demos')).filter((f) => f.endsWith('-starter.html') || (f === 'starter.html' && !guide))) {
  const page = text(`demos/${name}`), tree = pageTreeOf(page);
  if (tree !== (oneX ? 'src2' : 'src')) continue;
  test(`demos/${name}: its listing is the script it runs, on 2.0`, () => {
    const shown = listingOf(page);
    const running = /<script type="module">\n([\s\S]*?)<\/script>/.exec(page)[1];
    const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(shown)[1];
    assert.equal(running, toRepo(script, tree), `the script running on demos/${name} differs from its listing`);
    const pins = new Set([...shown.matchAll(/driftlet@([^/]+)\//g)].map((m) => m[1]));
    if (pkg.version !== '0.0.0') assert.deepEqual([...pins], [pkg.version], 'its CDN pin is the version being released');
    for (const id of [...shown.matchAll(/id="(\w+)"/g)].map((m) => m[1])) assert.ok(page.includes(`id="${id}"`), `no #${id} on the page`);
  });
}

// (These two read every page, either tree's: they're about markdown, not code.)
test("the docs' inline math is $`…`$, which markdown's emphasis rules can't break", () => {
  for (const file of [...docFiles().filter((f) => f.startsWith('docs/')), 'ROADMAP.md', 'CHANGELOG.md']) {
    const prose = text(file).replace(/```[\s\S]*?```/g, '');
    prose.split('\n').forEach((line, k) => {
      const bare = line.replace(/\$`[^`]*`\$/g, '').replace(/`[^`]*`/g, '');
      assert.ok(!/(?<!\\)\$/.test(bare), `${file}:${k + 1}: a bare $ (write inline math as $\`…\`$): ${line.trim()}`);
    });
  }
});

test('the docs hold no control characters (a \\b or \\v written through an unescaped string)', () => {
  for (const file of [...docFiles().filter((f) => existsSync(join(root, f))), 'ROADMAP.md', 'CHANGELOG.md', 'AGENTS.md']) {
    text(file)
      .split('\n')
      .forEach((line, k) => assert.ok(!/[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]/.test(line), `${file}:${k + 1}: a control character in: ${JSON.stringify(line)}`));
  }
});
