import { test } from 'node:test';
import assert from 'node:assert/strict';
import { figuresOf, drawFigure } from '../tools/figures.js';
import { blocksOf, runExample, runPage, sameDrawing, local, entry, claimItems, claimNumbers, claimMiss } from './docs-run.js';

// The docs tooling held to fixture pages: test/docs.test.js runs the docs' pages with these
// functions, and here each is shown on a page made for it. (A planted wrong claim, a page that
// doesn't redraw: each must fail, with a message naming it.)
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
console.log(r.terminals.right.current.toPrecision(3)); // => 126 (A/m²: Ohm's κV/L, κ = F²c·ΣD/RT)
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
const doc = `# A page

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
test("a page's blocks are the plain js ones (1.x, 2.0 and nocheck fences skipped)", () => {
  const { examples, pages } = blocksOf(doc);
  assert.deepEqual(examples.map((e) => e.code), [example, figure]);
  assert.deepEqual(examples.map((e) => e.line), [3, 16]);
  assert.deepEqual(pages.map((p) => p.page), [page]);
  assert.deepEqual(figuresOf('docs/x.md', doc).map(({ name }) => name), ['fixture-salt']);
});

test("imports of 'driftlet', its subpaths and its CDN copy (src/ or the bundle) point at src/", () => {
  const code = "import { a } from 'driftlet';\nimport { b } from 'driftlet/kit';\nimport { c } from 'https://cdn.jsdelivr.net/npm/driftlet@9.9.9/src/plot.js';\nimport { d } from 'https://cdn.jsdelivr.net/npm/driftlet@9.9.9/dist/worker.js';";
  assert.equal(local(code), `import { a } from '${entry('index')}';\nimport { b } from '${entry('kit')}';\nimport { c } from '${entry('plot')}';\nimport { d } from '${entry('worker')}';`);
});

test('an example runs on 2.0 and its claims hold; a wrong claim, a non-finite number or a claim on a silent line fails, naming it', async () => {
  await runExample(example, 'x.md:4');
  await assert.rejects(runExample(example.replace('=> 126', '=> 127'), 'x.md:4'), /x\.md:4: the comment says 127, the line printed "126"/);
  await assert.rejects(runExample(example.replace('=> true, left', '=> true, middle'), 'x.md:4'), /the comment says middle/);
  await assert.rejects(runExample(`${example}console.log(0 / 0);\n`, 'x.md:4'), /x\.md:4: printed NaN/);
  await assert.rejects(runExample('const a = 1; // => 1\n', 'x.md:4'), /belongs on the line that logs/);
  // parentheses on a word are printed text and checked; an aside after a space is prose, skipped
  await runExample(`${salt}console.log(\`I(10 mV) = \${cell.solve({ V: { right: 0.01 } }).terminals.right.current.toPrecision(3)}\`); // => I(10 mV) = 126 (Ohm's law)\n`, 'x.md:5');
  await assert.rejects(runExample(`${salt}console.log(\`I(10 mV) = 126\`); // => I(20 mV) = 126\n`, 'x.md:5'), /the comment says I\(20 mV\) = 126/);
  await assert.rejects(runExample('console.log(1); // =>\n', 'x.md:4'), /with nothing to check/);
});

test("a claim's items stand whole in what the line printed, in order, each once; the words of an aside or past a colon are prose", () => {
  const holds = (claim, out) => claimMiss(claimItems(claim), out) === undefined;
  // what the substring rule let through (the numerics-doc piece's break survived on the first)
  assert.equal(holds('true, true', 'false true'), false, 'one true printed, two claimed');
  assert.equal(holds('1.5', '11.52'), false);
  assert.equal(holds('1.5', '1.52'), false);
  assert.equal(holds('1.5', '1.50'), false, 'a claim gives every digit printed');
  assert.equal(holds('2.5', '2.5e+7'), false, 'nor drops an exponent');
  assert.equal(holds('0.27', '-0.27'), false, 'nor a minus sign');
  assert.equal(holds('7', '2.5e+7'), false, "nor is an exponent's digit");
  assert.equal(holds('ok', 'okay'), false);
  assert.equal(holds('3, 1', '1 3'), false, 'in the order printed');
  assert.equal(holds('16.68, 16.69', '16.69 16.68'), false);
  // and what it must still let through
  assert.equal(holds('true, true', 'true true'), true);
  assert.equal(holds('0.27', '+0.27'), true, 'a + is the same number');
  assert.equal(holds('-0.27, 0.27, 0.104 (ΔE_c = χ_L − χ_R)', '-0.27 0.27 0.104'), true);
  assert.equal(holds('−0.976', '-0.976'), true, '− is read as -');
  assert.equal(holds('5.45 µs, 1961', 'peak at 5.45 µs: μ_p ≈ 1961 cm²/(V·s)'), true, 'items may be several words, units glued on');
  assert.equal(holds('100%', 'charged to 100% of it'), true);
  assert.equal(holds('[1, 2]', '[1,2]'), true, 'a printed array, its commas splitting the items');
  assert.equal(holds('I(0.5 V) = 2198.3 A/m², a warm solve', 'I(0.5 V) = 2198.3 A/m², a warm solve'), true, 'parentheses on a word are printed text');
  assert.equal(holds("2198.3 (Shockley's, near enough)", '2198.3'), true, 'an aside after a space is prose');
  assert.equal(holds('2198.3: into the p side, forward', '2198.3'), true, 'after a colon, prose');
  assert.equal(holds('0.050 of, 57.5% full, 0.260 of', '0.050 of the trap-free; 57.5% full\n0.260 of the trap-free'), true, 'across a loop\'s lines');
  assert.deepEqual(claimItems('a, (an aside) b; c, d'), ['a', 'b']);
});

test('every number in a claim is held, in an aside or past a colon or semicolon too', async () => {
  const line = (claim, out = '`lit: ${(0.949).toFixed(3)} V; 160 µs on: ${(0.374).toFixed(3)} V`') => runExample(`console.log(${out}); // => ${claim}\n`, 'x.md:4');
  await line('0.949 V; 160 µs on: 0.374 V');
  await assert.rejects(line('0.949 V; 160 µs on: 0.400 V'), /the comment says 0\.400, the line printed/);
  await assert.rejects(line('0.949 V: then 0.400'), /the comment says 0\.400/);
  await assert.rejects(line('0.949 V (0.400 at the end)'), /the comment says 0\.400/);
  await assert.rejects(line('0.949 V (0.949 again)'), /the comment says 0\.949/, 'printed once, claimed twice');
  await assert.rejects(line('0.949 V; 0.374, then 160 µs'), /the comment says 160/, 'in order');
  assert.deepEqual(claimNumbers('−0.5 V, 2.5e+7 of Fe2+ and n₀ (4V_T, 10¹⁸, x1, 57.5%); 1e−3'), ['-0.5', '2.5e+7', '4V_T', '10¹⁸', '57.5', '1e-3']);
});

test('an example whose claim matches only as a substring, out of order or twice over fails, naming the item', async () => {
  const two = `${salt}const r = cell.solve({ V: { right: 0.01 } });\nconsole.log(r.ok, r.terminals.right.current.toPrecision(4));`;
  await runExample(`${two} // => true, 126.4\n`, 'x.md:4');
  await assert.rejects(runExample(`${two} // => true, 126\n`, 'x.md:4'), /the comment says 126, the line printed "true 126\.4"/);
  await assert.rejects(runExample(`${two} // => true, 26.4\n`, 'x.md:4'), /the comment says 26\.4/);
  await assert.rejects(runExample(`${two} // => 126.4, true\n`, 'x.md:4'), /the comment says true/);
  await assert.rejects(runExample(`${two} // => true, true\n`, 'x.md:4'), /the comment says true/);
});

test('an html page draws on 2.0 and redraws when its control moves; one that never redraws fails', async () => {
  await runPage(page, 'x.md:13');
  await assert.rejects(runPage(page.replace("V.addEventListener('input', draw);", ''), 'x.md:13', { ms: 300 }), /x\.md:13: it redraws/);
  await assert.rejects(runPage(page.replace('figure.innerHTML = ', 'void '), 'x.md:13', { ms: 300 }), /it draws an SVG/);
});

test("a figure block draws one diagram through 2.0's plot, the same twice; a second diagram or another state is a different figure", async () => {
  const [block] = figuresOf('docs/x.md', doc);
  const a = await drawFigure(block), b = await drawFigure(block);
  assert.match(a, /^<svg[\s\S]*driftlet-figure-fixture-salt[\s\S]*a salt cell[\s\S]*<\/svg>\n$/);
  assert.ok(sameDrawing(a, b));
  assert.equal(sameDrawing(a, await drawFigure({ ...block, code: block.code.replace('right: 0.01', 'right: 0.05') })), false);
  await assert.rejects(drawFigure({ ...block, code: `${block.code}bandDiagram(cell.solve());\n` }), /must draw one chart.*it drew 2/);
  assert.equal(sameDrawing('<path d="M 1.00 2.00"/>', '<path d="M 1.01 2.00"/>'), true, 'a 0.01 px step is the same drawing');
  assert.equal(sameDrawing('<path d="M 1.00 2.00"/>', '<path d="M 1.03 2.00"/>'), false);
});
