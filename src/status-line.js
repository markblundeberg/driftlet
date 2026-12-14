// One line of status for a page, for driftlet/kit: why there is no answer, or what can't be trusted in the one shown.
//
// CONTRACT
//
// statusLine(...of) → the line, '' where there is nothing to say. Each of `of` is a verb's result, a live device's info (what
// onresult and each promise give beside the result), an object with a result's warnings, and its reason where it failed, kept for it ({ warnings, reason? }), or an error caught; null and undefined are passed over. From each, in
// order: a failure's reason; an answer's warnings that aren't notes, one of each code, the most severe, and how many more
// like it; an error's message, said to be the page's mistake unless it carries a refusal's code (a reason thrown on).
// What they say twice is said once. Anything else is refused by name (a check report, which has ok and a text of its own). Text, for textContent: a message may hold < or & from a name.
// Beside it, for the author: the fix and detail of each code it shows go to the console, once a code, so that a slider
// doesn't fill it. Nothing else is kept between calls.
import { coded } from './plain-words.js';
import { KitError, isObj } from './kit-error.js';

const CODED = /\([a-z]+\.[\w-]+\)$/, logged = new Set();

function tell(code, text, { fix, detail } = {}) {
  if (logged.has(code) || typeof console === 'undefined') return;
  logged.add(code);
  console.warn(`driftlet: ${text}${fix ? `\n  fix: ${fix}` : ''}${detail && detail !== fix ? `\n  detail: ${detail}` : ''}`);
}
const mistake = (text) => (CODED.test(text) ? text : `A mistake in this page, not in the device: ${text}`);

function linesOf(it) {
  if (it === undefined || it === null) return [];
  if (it instanceof Error) {
    const text = mistake(it.message);
    if (text !== it.message && typeof console !== 'undefined') console.error(it);
    return [text];
  }
  const failed = isObj(it) && (it.ok === false || it.failed === true || (it.ok === undefined && Array.isArray(it.warnings) && typeof it.reason === 'string' && it.reason !== ''));
  if (isObj(it) && Array.isArray(it.items) && typeof it.text === 'string') throw new KitError('statusLine: this is a check report, not a result: show its text, check(r).text, and statusLine(r) for the result itself');
  const kept = isObj(it) && it.ok === undefined && Array.isArray(it.warnings) && it.warnings.every((w) => isObj(w) && typeof w.message === 'string');
  if (!isObj(it) || !(kept || typeof it.failed === 'boolean' || (typeof it.ok === 'boolean' && (it.kind !== undefined || it.reason !== undefined || Array.isArray(it.warnings))))) throw new KitError("statusLine takes results, a live device's info, or errors: status.textContent = statusLine(r)");
  if (failed) {
    const text = it.code || kept ? it.reason : mistake(it.reason); // (one kept beside its warnings may be in the page's own words)
    tell(it.code ?? text, text, it);
    return [text];
  }
  const of = new Map();
  for (const w of it.warnings ?? []) if (!w.note) of.set(w.code, [...(of.get(w.code) ?? []), w]);
  return [...of].map(([code, all]) => {
    const worst = all.reduce((a, b) => (b.severity > a.severity ? b : a)), text = coded(worst.message, code);
    tell(code, text, worst);
    return all.length > 1 ? `${text} And ${all.length - 1} more like it.` : text;
  });
}

/**
 * One line for a page's status: why there is no answer, or what can't be trusted in the one shown, '' where there is
 * nothing to say. Give it a result, a live device's info, or a caught error (several, where the page shows several). What
 * the page's author can do about each goes to the console, once.
 * @param {...any} of results, live infos, caught errors, or { warnings, reason? } kept from a result; null and undefined are passed over
 * @returns {string}
 */
export function statusLine(...of) {
  return [...new Set(of.flatMap(linesOf))].join(' · ');
}
