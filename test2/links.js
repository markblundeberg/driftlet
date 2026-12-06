// The docs' relative links, resolved the way GitHub resolves them (test2/links.test.js): a link's
// file exists, and its #anchor is a heading on that page, slugged as GitHub slugs it, or an
// explicit <a id> / <a name>. Absolute URLs (http:, https:, mailto:) are left alone. Fenced code and
// inline code are not prose, so a link written inside them is not a link.
import { existsSync, readFileSync, statSync } from 'node:fs';
import { dirname, join, relative, resolve } from 'node:path';

/** Prose: fenced blocks (``` or ~~~) and inline code spans blanked, line count kept. */
export const prose = (text) =>
  text
    .replace(/^(```|~~~)[^\n]*\n[\s\S]*?^\1[^\n]*$/gm, (m) => m.replace(/[^\n]/g, ' '))
    .replace(/(`+)(?!\$)[\s\S]*?\1/g, (m, ticks, k, s) => (s[k - 1] === '$' ? m : m.replace(/[^\n]/g, ' ')));

/**
 * GitHub's anchor for a heading (github-slugger, on the heading as rendered): markup dropped (code
 * ticks, math's $, emphasis, a link's target, HTML tags), lower case, every character that isn't a
 * letter, a mark, a decimal digit, a space, - or _ removed, each space a -.
 */
export function slug(heading) {
  const text = heading
    .replace(/!?\[([^\]]*)\]\([^)]*\)/g, '$1')
    .replace(/<[^>]+>/g, '')
    .replace(/\$`([^`]*)`\$/g, '$1')
    .replace(/`([^`]*)`/g, '$1')
    .replace(/(\*\*|__|\*|\b_)(\S[\s\S]*?)\1/g, '$2')
    .trim();
  return text.toLowerCase().replace(/[^\p{L}\p{M}\p{Nd} _-]/gu, '').replace(/ /g, '-');
}

/** A markdown page's anchors: its ATX headings' slugs (a repeat gets -1, -2 …) and explicit ids. */
export function anchorsOf(text) {
  const seen = new Map(), out = new Set();
  const p = prose(text);
  for (const m of p.matchAll(/^ {0,3}#{1,6}[ \t]+(.*?)[ \t]*#*[ \t]*$/gm)) {
    // (the heading's own text, code spans and all: prose() blanked them)
    const raw = text.slice(m.index, m.index + m[0].length).replace(/^ {0,3}#{1,6}[ \t]+/, '').replace(/[ \t]+#+[ \t]*$/, '');
    let s = slug(raw), n = seen.get(s) ?? 0;
    seen.set(s, n + 1);
    out.add(n ? `${s}-${n}` : s);
  }
  for (const m of p.matchAll(/<a\s[^>]*?(?:id|name)="([^"]+)"/g)) out.add(m[1]);
  return out;
}

const lineAt = (text, k) => text.slice(0, k).split('\n').length;

/** A page's links `{ target, line }`: inline [..](..) and images, reference definitions, href/src. */
export function linksOf(text) {
  const p = prose(text), out = [];
  for (const m of p.matchAll(/\]\(\s*<?([^)\s>]+)>?(?:\s+"[^"]*")?\s*\)/g)) out.push({ target: m[1], line: lineAt(p, m.index) });
  for (const m of p.matchAll(/^ {0,3}\[[^\]]+\]:\s*<?(\S+?)>?(?:\s|$)/gm)) out.push({ target: m[1], line: lineAt(p, m.index) });
  for (const m of p.matchAll(/\b(?:href|src)="([^"]+)"/g)) out.push({ target: m[1], line: lineAt(p, m.index) });
  return out.sort((a, b) => a.line - b.line);
}

/** Every broken relative link in `files` (paths relative to `root`), as `file:line: target: why`. */
export function brokenLinks(root, files) {
  const pages = new Map(), bad = [];
  const page = (abs) => {
    if (!pages.has(abs)) pages.set(abs, readFileSync(abs, 'utf8'));
    return pages.get(abs);
  };
  let checked = 0;
  for (const file of files) {
    const here = join(root, file);
    for (const { target, line } of linksOf(page(here))) {
      if (/^[a-z][a-z0-9+.-]*:/i.test(target) || target.startsWith('//')) continue;
      checked++;
      const hash = target.indexOf('#');
      const path = decodeURIComponent(hash < 0 ? target : target.slice(0, hash));
      const anchor = hash < 0 ? '' : decodeURIComponent(target.slice(hash + 1));
      const abs = path ? (path.startsWith('/') ? join(root, path) : resolve(dirname(here), path)) : here;
      const shown = relative(root, abs);
      const at = `${file}:${line}: ${target}`;
      if (shown.startsWith('..')) { bad.push(`${at}: outside the repository`); continue; }
      if (!existsSync(abs)) { bad.push(`${at}: no file ${shown}`); continue; }
      if (!anchor) continue;
      if (statSync(abs).isDirectory()) { bad.push(`${at}: an anchor on a directory`); continue; }
      const lines = /^L(\d+)(?:-L(\d+))?$/.exec(anchor);
      if (lines) {
        const n = page(abs).replace(/\n$/, '').split('\n').length;
        if (+(lines[2] ?? lines[1]) > n) bad.push(`${at}: ${shown} has ${n} lines`);
      } else if (!/\.md$/.test(abs)) bad.push(`${at}: ${shown} isn't markdown, so GitHub gives it no #${anchor}`);
      else if (!anchorsOf(page(abs)).has(anchor)) bad.push(`${at}: ${shown} has no heading #${anchor}`);
    }
  }
  return { bad, checked };
}
