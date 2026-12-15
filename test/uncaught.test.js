// A driftlet error nothing on the page catches is written on the page (src/uncaught.js). The browser's side is
// tools/smoke.js's, on test/fixtures/uncaught.html; here, a page of stand-ins.
import assert from 'node:assert/strict';
import test from 'node:test';

const element = () => ({ children: [], style: {}, attributes: {}, textContent: '', listeners: {}, parent: null,
  setAttribute(k, v) { this.attributes[k] = v; }, addEventListener(k, f) { this.listeners[k] = f; },
  append(...els) { for (const e of els) { e.parent = this; if (!this.children.includes(e)) this.children.push(e); } },
  remove() { this.parent.children = this.parent.children.filter((e) => e !== this); }, get firstChild() { return this.children[0]; } });
const later = () => new Promise((r) => setTimeout(r, 5));

test('an uncaught driftlet error is shown on the page, once, and a caught one, a closed worker\'s or the page\'s own is not', async () => {
  const body = element(), on = {};
  globalThis.document = { body, createElement: element };
  globalThis.addEventListener = (k, f) => { (on[k] ??= []).push(f); };
  const { compile, CallError } = await import('../src/index.js'), { aqueous } = await import('../src/kit.js'), { quiet } = await import('../src/uncaught.js');
  const caught = (f) => { try { f(); } catch (e) { return e; } };
  const fire = async (k, e, defaultPrevented = false) => { for (const f of on[k] ?? []) f({ error: e, reason: e, defaultPrevented }); await later(); };
  assert.deepEqual(on, {}, 'importing it watches nothing');
  const refused = caught(() => compile({ T: 300 })), kit = caught(() => aqueous(['Xx+']));
  assert.equal(on.error.length, 1, 'one watch, however many errors');
  await later();
  assert.equal(body.children.length, 0, 'made and caught');
  await fire('error', new Error('its own'));
  await fire('error', refused, true);
  await fire('unhandledrejection', quiet(new CallError('the worker was closed')));
  assert.equal(body.children.length, 0);
  await fire('error', refused);
  assert.equal(body.children.length, 1);
  const [bar] = body.children;
  assert.ok(bar.firstChild.textContent.endsWith(`DefinitionError: ${refused.message}`));
  await fire('unhandledrejection', kit);
  assert.deepEqual([body.children.length, bar.firstChild.textContent.endsWith(`KitError: ${kit.message}`)], [1, true], 'the latest, in the same bar');
  bar.children[1].listeners.click();
  await fire('error', kit);
  assert.equal(body.children.length, 0, 'closed, it stays so for that message');
  await fire('error', refused);
  assert.equal(body.children.length, 1);
  bar.children[1].listeners.click();
  await fire('error', kit);
  assert.equal(body.children.length, 0, 'and for each message closed');
});
