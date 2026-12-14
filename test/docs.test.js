import { test } from 'node:test';
import assert from 'node:assert/strict';
import { existsSync, readFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { root, docFiles } from '../tools/repo.js';
import { figuresOf, figureBlocks, drawFigure } from '../tools/figures.js';
import { blocksOf, runExample, runPage, sameDrawing, listingOf, toRepo } from './docs-run.js';

// The docs, run: every ```js block in the README, the agent guide and docs/*.md runs against src/
// and prints what its `// =>` comments say, every ```html page draws and redraws, every figure is
// what its block draws (test/docs-run.js says how, and tools/figures.js).
const pkg = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'));
const text = (file) => readFileSync(join(root, file), 'utf8');
const files = docFiles().filter((f) => existsSync(join(root, f)));

for (const file of files) {
  const { examples, pages } = blocksOf(text(file));
  examples.forEach(({ code, line }, k) => {
    test(`${file}: example ${k + 1} (line ${line}) runs, and prints what its comments say`, () => runExample(code, `${file}:${line}`));
  });
  pages.forEach(({ page, line }, k) => {
    test(`${file}: page ${k + 1} (line ${line}) draws, and redraws when its control moves`, () => runPage(page, `${file}:${line}`));
  });
  if (!file.startsWith('docs/')) continue;
  for (const block of figuresOf(file, text(file))) {
    test(`${file}: figure ${block.name} is what its example draws, and the page shows it`, async () => {
      const path = join(root, 'docs/figures', `${block.name}.svg`);
      assert.ok(existsSync(path), `no docs/figures/${block.name}.svg: npm run figures`);
      assert.ok(sameDrawing(readFileSync(path, 'utf8'), await drawFigure(block)), `docs/figures/${block.name}.svg isn't what its example in ${file} draws now: npm run figures, and look at what changed`);
      assert.ok(text(file).includes(`](figures/${block.name}.svg)`), `${file} doesn't show figures/${block.name}.svg`);
    });
  }
}

test('every figure in docs/figures is drawn by one example', () => {
  const names = figureBlocks().map((b) => b.name);
  assert.deepEqual([...new Set(names)], names, 'two examples draw a figure of the same name');
  const svgs = existsSync(join(root, 'docs/figures')) ? readdirSync(join(root, 'docs/figures')) : [];
  assert.deepEqual(svgs.sort(), names.map((n) => `${n}.svg`).sort());
});

// The front door: the agent guide's CDN pin, and the starter page as its template.
test('the agent guide pins the CDN version being released', () => {
  const pinned = new Set([...text('llms.txt').matchAll(/driftlet@([^/]+)\//g)].map((m) => m[1]));
  assert.equal(pinned.size, 1, [...pinned].join(', '));
  if (pkg.version !== '0.0.0') assert.deepEqual([...pinned], [pkg.version]);
  assert.deepEqual(new Set([...text('README.md').matchAll(/driftlet@([^/]+)\//g)].map((m) => m[1])), pinned, 'the README too');
});

test('llms.txt fits in one read: under 38,000 bytes', () => {
  // (Codex shows an agent 10,000 tokens of a command's output and cuts the middle out of the rest: at 39,964 bytes ten of ten lost part of the baths and ports)
  const bytes = Buffer.byteLength(text('llms.txt'));
  assert.ok(bytes < 38000, `${bytes} bytes: what a page needs later goes in docs/`);
});

test("the starter page is the agent guide's slider template", () => {
  const block = /## Template: a live page with a slider[\s\S]*?```html\n([\s\S]*?)```/.exec(text('llms.txt'))?.[1];
  assert.ok(block, 'llms.txt has a "## Template: a live page with a slider" with an ```html page');
  const page = text('demos/starter.html');
  assert.equal(listingOf(page), block, 'the listing on demos/starter.html differs from llms.txt');
  const running = /<script type="module">\n([\s\S]*?)<\/script>/.exec(page)[1];
  const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(block)[1];
  assert.equal(running, toRepo(script), 'the script running on demos/starter.html differs from llms.txt');
  for (const id of ['V', 'readout', 'figure']) assert.ok(page.includes(`id="${id}"`), `no #${id} on the page`);
});

// Each recipe page beside the starter (demos/*-starter.html) shows, as a page to copy, exactly the
// script it runs, imports aside, at the CDN version being released.
for (const name of readdirSync(join(root, 'demos')).filter((f) => f.endsWith('-starter.html'))) {
  const page = text(`demos/${name}`);
  test(`demos/${name}: its listing is the script it runs`, () => {
    const shown = listingOf(page);
    const running = /<script type="module">\n([\s\S]*?)<\/script>/.exec(page)[1];
    const script = /<script type="module">\n([\s\S]*?)<\/script>/.exec(shown)[1];
    assert.equal(running, toRepo(script), `the script running on demos/${name} differs from its listing`);
    const pins = new Set([...shown.matchAll(/driftlet@([^/]+)\//g)].map((m) => m[1]));
    if (pkg.version !== '0.0.0') assert.deepEqual([...pins], [pkg.version], 'its CDN pin is the version being released');
    for (const id of [...shown.matchAll(/id="(\w+)"/g)].map((m) => m[1])) assert.ok(page.includes(`id="${id}"`), `no #${id} on the page`);
  });
}

// (These two read the ROADMAP and CHANGELOG too: they're about markdown, not code.)
test("the docs' inline math is $`…`$, which markdown's emphasis rules can't break", () => {
  for (const file of [...docFiles().filter((f) => f.startsWith('docs/')), 'ROADMAP.md', 'CHANGELOG.md']) {
    const prose = text(file).replace(/```[\s\S]*?```/g, '');
    prose.split('\n').forEach((line, k) => {
      const bare = line.replace(/\$`[^`]*`\$/g, '').replace(/`[^`]*`/g, '');
      assert.ok(!/(?<!\\)\$/.test(bare), `${file}:${k + 1}: a bare $ (write inline math as $\`…\`$): ${line.trim()}`);
    });
  }
});

// GitHub's math renderer refuses \operatorname ("The following macros are not allowed"), and shows the
// whole display as source: write \mathrm{expm1}, \mathrm{Re} and the like instead.
test('the docs use no macro GitHub refuses to render (\\operatorname)', () => {
  for (const file of [...docFiles().filter((f) => existsSync(join(root, f))), 'README.md', 'ROADMAP.md', 'CHANGELOG.md', 'AGENTS.md']) {
    // the math only: ```math displays and $`…`$ spans (a code span may name the macro)
    const math = [...text(file).matchAll(/```math\n([\s\S]*?)```|\$`([^`]*)`\$/g)].map((m) => m[1] ?? m[2]);
    for (const tex of math) assert.ok(!tex.includes('\\operatorname'), `${file}: \\operatorname, which GitHub won't render (write \\mathrm{…}): ${tex.trim().slice(0, 120)}`);
  }
});

test('the docs hold no control characters (a \\b or \\v written through an unescaped string)', () => {
  for (const file of [...docFiles().filter((f) => existsSync(join(root, f))), 'ROADMAP.md', 'CHANGELOG.md', 'AGENTS.md']) {
    text(file)
      .split('\n')
      .forEach((line, k) => assert.ok(!/[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]/.test(line), `${file}:${k + 1}: a control character in: ${JSON.stringify(line)}`));
  }
});

// The prompt to paste into an AI, in the README and on the gallery: one text, and it names the guide where it's served.
test('the README and the gallery give the same prompt', () => {
  const shown = /<pre id="prompt">([\s\S]*?)<\/pre>/.exec(text('demos/index.html'))[1].replace(/<\/?span[^>]*>/g, '').replaceAll('&#x27;', "'");
  const given = /```text\n(Explain this[\s\S]*?)\n```/.exec(text('README.md'))[1];
  assert.equal(shown, given);
  assert.ok(given.includes('https://marklundeberg.com/driftlet/llms.txt '));
});
