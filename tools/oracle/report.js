import { writeFileSync } from 'node:fs';
import { join } from 'node:path';

export const R = 8.31446261815324;
export const F = 96485.33212331001;

export function writeReport(dir, name, data, markdown) {
  const json = join(dir, `${name}.json`), md = join(dir, `${name}.md`);
  writeFileSync(json, JSON.stringify(data, (_, v) =>
    typeof v === 'number' && !Number.isFinite(v) ? String(v) : v, 2) + '\n');
  writeFileSync(md, markdown + '\n');
  console.log(`Reports at ${md} and ${json}`);
}

export function cell(value) {
  return String(value).replaceAll('|', '\\|').replaceAll('\n', ' ');
}

export function amount(value) {
  if (typeof value !== 'number' || !Number.isFinite(value)) return String(value);
  return value === 0 ? '0' : value.toExponential(6);
}
