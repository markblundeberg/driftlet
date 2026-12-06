import { test } from 'node:test';
import assert from 'node:assert/strict';
import { mkdtempSync, mkdirSync, readdirSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { root } from '../tools/trees.js';
import { slug, anchorsOf, linksOf, brokenLinks } from './links.js';

// Every relative link and #anchor in the front docs and docs/*.md resolves on GitHub: the file is
// there, and the anchor is a heading on its page as GitHub slugs it (test2/links.js says how).
const DOCS = ['README.md', 'llms.txt', 'AGENTS.md', 'ROADMAP.md', 'CHANGELOG.md', ...readdirSync(join(root, 'docs')).filter((f) => f.endsWith('.md')).sort().map((f) => `docs/${f}`)];

test("a heading's anchor is GitHub's slug of it as rendered", () => {
  // (the first five are anchors the docs already link to)
  assert.equal(slug("What 1.x's kit did that the definition does now"), 'what-1xs-kit-did-that-the-definition-does-now');
  assert.equal(slug('Starting profiles and Maxwell–Stefan on the slice'), 'starting-profiles-and-maxwellstefan-on-the-slice');
  assert.equal(slug('traps in a layer of holes alone (a space-charge-limited diode)'), 'traps-in-a-layer-of-holes-alone-a-space-charge-limited-diode');
  assert.equal(slug('Limits: what refuses and why'), 'limits-what-refuses-and-why');
  assert.equal(slug('5. Answers that move without an error'), '5-answers-that-move-without-an-error');
  assert.equal(slug('2. `compile(def)`, and a state you pass: `from`'), '2-compiledef-and-a-state-you-pass-from');
  assert.equal(slug('Aqueous ions, 25 °C (and 0–50 °C)'), 'aqueous-ions-25-c-and-050-c');
  assert.equal(slug('### φ'.slice(4)), 'φ');
  assert.equal(slug('a [linked](x.md) **bold** word_with_underscores'), 'a-linked-bold-word_with_underscores');
});

test("a page's anchors are its headings' slugs, a repeat numbered, and explicit ids; a heading in a code fence is none", () => {
  const page = '# Top\n\n## Notes\n\n```sh\n# not a heading\n```\n\n## Notes\n\n<a id="here"></a>\n\n### `code` heading ###\n';
  assert.deepEqual([...anchorsOf(page)].sort(), ['code-heading', 'here', 'notes', 'notes-1', 'top']);
});

test("a page's links: inline, image, reference and href, none inside code", () => {
  const page = 'See [a](a.md#x) and ![b](b.svg "title").\n`[not](c.md)`\n```\n[not](d.md)\n```\n[ref]: e.md#y\n<img src="f.svg">\n';
  assert.deepEqual(linksOf(page), [{ target: 'a.md#x', line: 1 }, { target: 'b.svg', line: 1 }, { target: 'e.md#y', line: 6 }, { target: 'f.svg', line: 7 }]);
});

test('a missing file, a missing anchor, an anchor on a non-markdown file and a line past the end each fail, naming the link', () => {
  const dir = mkdtempSync(join(tmpdir(), 'driftlet-links-'));
  try {
    mkdirSync(join(dir, 'docs'));
    writeFileSync(join(dir, 'docs/b.md'), "# B\n\n## What it doesn't do\n");
    writeFileSync(join(dir, 'c.js'), 'one\ntwo\n');
    writeFileSync(join(dir, 'a.md'), [
      '[ok](docs/b.md#what-it-doesnt-do) [ok](#a) [ok](c.js#L2) [ok](https://example.com/#nope) [ok](docs/)',
      '# A',
      '[bad](docs/missing.md)',
      '[bad](docs/b.md#what-it-does-not-do)',
      '[bad](c.js#top)',
      '[bad](c.js#L9)',
      '[bad](#nowhere)',
      '[bad](../outside.md)',
    ].join('\n'));
    const { bad, checked } = brokenLinks(dir, ['a.md']);
    assert.equal(checked, 10);
    assert.deepEqual(bad, [
      'a.md:3: docs/missing.md: no file docs/missing.md',
      'a.md:4: docs/b.md#what-it-does-not-do: docs/b.md has no heading #what-it-does-not-do',
      "a.md:5: c.js#top: c.js isn't markdown, so GitHub gives it no #top",
      'a.md:6: c.js#L9: c.js has 2 lines',
      'a.md:7: #nowhere: a.md has no heading #nowhere',
      'a.md:8: ../outside.md: outside the repository',
    ]);
  } finally {
    rmSync(dir, { recursive: true });
  }
});

test(`every relative link and #anchor in ${DOCS.length} pages (the README, llms.txt, AGENTS.md, ROADMAP, CHANGELOG, docs/*.md) resolves`, () => {
  const { bad, checked } = brokenLinks(root, DOCS);
  assert.ok(checked > 200, `only ${checked} links read: is linksOf reading the pages?`);
  assert.deepEqual(bad, [], `${bad.length} of ${checked} links broken:\n${bad.join('\n')}`);
});
