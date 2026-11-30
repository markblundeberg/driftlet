// Preloaded by tools/refusals.js into every test process (node --import): each refusal, warning and
// thrown message the verbs and compile name (src2/names.js observe) is appended to the file
// DRIFTLET_REFUSAL_LOG names, one JSON line each.
import { appendFileSync } from 'node:fs';
import { observe } from '../src2/names.js';

const file = process.env.DRIFTLET_REFUSAL_LOG;
if (file) observe((entry) => appendFileSync(file, `${JSON.stringify({ ...entry, test: process.argv[1] })}\n`));
