// Shared by the demo pages that run on driftlet 2.0 (src2/ until the cutover, when this file
// becomes common.js and src2/ becomes src/): the helpers in ./helpers.js, with levels() and
// profiles() drawn by 2.0's plot. A page on 1.x imports ./common.js instead.

import { bandDiagram, levelChart } from '../src2/plot.js';
import { traces, speciesRole, typeset } from '../src2/kit.js';
import { drawings } from './helpers.js';

export { showCode, fitted, onScreen, jumpTo, jumpPending, fromQuery, pauser, sliceNotation } from './helpers.js';

// (a 2.0 result knows its device: traces() reads the regions' extents and each charged species'
// typeset name, its line labelled V_{name}; a neutral species keeps its name, digits lowered)
export const { levels, profiles } = drawings({
  bandDiagram,
  levelChart,
  layout: (r) => {
    const tr = traces(r, { standard: false });
    const line = new Map(tr.series.map((s) => [s.species, s]));
    return {
      regions: tr.regions,
      faces: tr.faces,
      name: (name) => (line.has(name) ? /^V_\{(.*)\}$/.exec(line.get(name).label)[1] : typeset(name, 0)),
      role: (name) => speciesRole(r, name),
    };
  },
});
