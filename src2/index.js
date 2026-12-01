// driftlet 2.0's entry ('driftlet' once 2.0 is released; src/index.js is 1.x's until then): compile
// and its errors (api.js), the units and constants 1.x exported beside them, and 1.x's retired
// exports as stubs that throw their 2.0 form (a missing export can't carry a message: the Stage 3
// API draft §4, D1, D10).
export { compile, Device, DeviceError, SolverError, DefinitionError, CallError, ResultError } from './api.js';
export { units, build, layer, combine, alloy, recorder, injector, photogeneration, recombination } from './kit.js';
export { ELEMENTARY_CHARGE, AVOGADRO, BOLTZMANN, FARADAY, GAS_CONSTANT, EPS0 } from './constants.js';
