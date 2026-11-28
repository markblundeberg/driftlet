import { register } from 'node:module';
import { pathToFileURL } from 'node:url';
import { join } from 'node:path';
import { fixedClock } from './format.js';

const root = process.env.DRIFTLET_ORACLE_ROOT;
const url = (file) => pathToFileURL(join(root, file)).href;
fixedClock();
register('./record-loader.js', import.meta.url, {
  data: {
    device: url('src/index.js'),
    tests: `${url('test')}/`,
    stress: url('bench/stress.js'),
    combos: url('bench/combos/run.js'),
  },
});
