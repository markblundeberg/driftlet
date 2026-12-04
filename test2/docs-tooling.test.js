import { test } from 'node:test';
import assert from 'node:assert/strict';
import { oneX, marked, treeOf, pageTreeOf } from '../tools/trees.js';
import { figuresOf, drawFigure } from '../tools/figures.js';
import { blocksOf, runExample, runPage, sameDrawing, local, entry } from './docs-run.js';

// The docs tooling held to fixture pages: test2/docs.test.js runs 2.0's pages with these functions,
// and until the G pieces port a page with plain ```js blocks it runs none, so what it would do is
// shown here. (A planted wrong claim, a block on the wrong tree, a page that doesn't redraw: each
// must fail, with a message naming it.)
const TWO = oneX ? 'src2' : 'src';
const fence = '```';
const salt = `import { compile } from 'driftlet';
import { aqueous, bath } from 'driftlet/kit';
const c = { 'Na+': 1, 'Cl-': 1 };
const cell = compile({
  T: 298.15, library: [aqueous(['Na+', 'Cl-'])], regions: [{ name: 'cell', material: 'water', length: 1e-6, c0: c }],
  contacts: { left: bath(c, { reference: 'Cl-', V: 0 }), right: bath(c, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 2e-9, hmax: 2e-8 },
});
`;
const example = `${salt}const r = cell.solve({ V: { right: 0.01 } });
console.log(r.ok, Object.keys(r.terminals).join(', ')); // => true, left, right
console.log(r.terminals.right.current.toPrecision(3)); // => 126 (A/m²: Ohm's κV/L, κ = F²c·ΣD/RT = 0.01264 S/m)
`;
const page = `<input id="V" type="range" min="0" max="0.1" step="0.01" value="0.01">
<div id="figure"></div>
<script type="module">
import { compile } from 'https://cdn.jsdelivr.net/npm/driftlet@1.26.0/src/index.js';
import { aqueous, bath } from 'https://cdn.jsdelivr.net/npm/driftlet@1.26.0/src/kit.js';
import { bandDiagram } from 'https://cdn.jsdelivr.net/npm/driftlet@1.26.0/src/plot.js';
${salt.split('\n').slice(2).join('\n')}
const V = document.getElementById('V'), figure = document.getElementById('figure');
const draw = () => { figure.innerHTML = bandDiagram(cell.solve({ V: { right: +V.value } })); };
V.addEventListener('input', draw);
draw();
</script>
`;
const figure = `${salt}import { bandDiagram } from 'driftlet/plot';
bandDiagram(cell.solve({ V: { right: 0.01 } }), { title: 'a salt cell' });
`;
const doc = (first) => `${first}# A page

${fence}js
${example}${fence}

${fence}js figure=fixture-salt
${figure}${fence}

${fence}html
${page}${fence}

${fence}js 1.x
new Device(def).solve();
${fence}

${fence}js 2.0
compile(def).solve();
${fence}

${fence}js nocheck
a fragment {
${fence}
`;
const MARKED = '<!-- driftlet 2.0: its examples run against src2/ until the cutover (tools/trees.js) -->\n';

test("a page is 2.0's by its first line, and its blocks are the plain js ones (1.x, 2.0 and nocheck fences skipped)", () => {
  assert.equal(marked(doc(MARKED)), true);
  assert.equal(treeOf(doc(MARKED)), TWO);
  assert.equal(treeOf(doc('')), 'src');
  assert.equal(treeOf(`\n${doc(MARKED)}`), 'src', 'the mark on the first line only');
  assert.equal(pageTreeOf("import { compile } from '../src2/index.js';"), TWO);
  assert.equal(pageTreeOf("import { Device } from '../src/index.js';"), 'src');
  const { examples, pages } = blocksOf(doc(MARKED));
  assert.deepEqual(examples.map((e) => e.code), [example, figure]);
  assert.deepEqual(examples.map((e) => e.line), [4, 17]);
  assert.deepEqual(pages.map((p) => p.page), [page]);
  assert.deepEqual(figuresOf('docs/x.md', doc(MARKED)).map(({ name, tree }) => [name, tree]), [['fixture-salt', TWO]]);
  assert.deepEqual(figuresOf('docs/x.md', doc('')).map(({ tree }) => tree), ['src']);
});

test("imports of 'driftlet', its subpaths and its CDN copy point at the page's tree", () => {
  const code = "import { a } from 'driftlet';\nimport { b } from 'driftlet/kit';\nimport { c } from 'https://cdn.jsdelivr.net/npm/driftlet@9.9.9/src/plot.js';";
  assert.equal(local(code, TWO), `import { a } from '${entry(TWO, 'index')}';\nimport { b } from '${entry(TWO, 'kit')}';\nimport { c } from '${entry(TWO, 'plot')}';`);
});

test('an example runs on 2.0 and its claims hold; a wrong claim, a non-finite number or a claim on a silent line fails, naming it', async () => {
  await runExample(example, TWO, 'x.md:4');
  await assert.rejects(runExample(example.replace('=> 126', '=> 127'), TWO, 'x.md:4'), /x\.md:4: the comment says 127, the line printed "126"/);
  await assert.rejects(runExample(example.replace('=> true, left', '=> true, middle'), TWO, 'x.md:4'), /the comment says middle/);
  await assert.rejects(runExample(`${example}console.log(0 / 0);\n`, TWO, 'x.md:4'), /x\.md:4: printed NaN/);
  await assert.rejects(runExample('const a = 1; // => 1\n', TWO, 'x.md:4'), /belongs on the line that logs/);
  // parentheses on a word are printed text and checked; an aside after a space is prose, skipped
  await runExample(`${salt}console.log(\`I(10 mV) = \${cell.solve({ V: { right: 0.01 } }).terminals.right.current.toPrecision(3)}\`); // => I(10 mV) = 126 (Ohm's law)\n`, TWO, 'x.md:5');
  await assert.rejects(runExample(`${salt}console.log(\`I(10 mV) = 126\`); // => I(20 mV) = 126\n`, TWO, 'x.md:5'), /the comment says I\(20 mV\) = 126/);
  await assert.rejects(runExample('console.log(1); // =>\n', TWO, 'x.md:4'), /with nothing to check/);
});

test("a 2.0 example fails on 1.x's tree, and a 1.x example on 2.0's", { skip: !oneX && 'src/ is 2.0 now' }, async () => {
  await assert.rejects(runExample(example, 'src'), /compile/);
  await assert.rejects(runExample("import { Device } from 'driftlet';\nnew Device({});\n", TWO), /Device|compile/);
});

test('an html page draws on 2.0 and redraws when its control moves; one that never redraws fails', async () => {
  await runPage(page, TWO, 'x.md:13');
  await assert.rejects(runPage(page.replace("V.addEventListener('input', draw);", ''), TWO, 'x.md:13', { ms: 300 }), /x\.md:13: it redraws/);
  await assert.rejects(runPage(page.replace('figure.innerHTML = ', 'void '), TWO, 'x.md:13', { ms: 300 }), /it draws an SVG/);
});

test("a figure block draws one diagram through 2.0's plot, the same twice; a second diagram or another state is a different figure", async () => {
  const [block] = figuresOf('docs/x.md', doc(MARKED));
  const a = await drawFigure(block), b = await drawFigure(block);
  assert.match(a, /^<svg[\s\S]*driftlet-figure-fixture-salt[\s\S]*a salt cell[\s\S]*<\/svg>\n$/);
  assert.ok(sameDrawing(a, b));
  assert.equal(sameDrawing(a, await drawFigure({ ...block, code: block.code.replace('right: 0.01', 'right: 0.05') })), false);
  await assert.rejects(drawFigure({ ...block, code: `${block.code}bandDiagram(cell.solve());\n` }), /must draw one diagram.*it drew 2/);
  assert.equal(sameDrawing('<path d="M 1.00 2.00"/>', '<path d="M 1.01 2.00"/>'), true, 'a 0.01 px step is the same drawing');
  assert.equal(sameDrawing('<path d="M 1.00 2.00"/>', '<path d="M 1.03 2.00"/>'), false);
});
