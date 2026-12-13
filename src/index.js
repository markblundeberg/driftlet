// driftlet's entry ('driftlet'): compile
// and its errors (api.js), the units and constants 1.x exported beside them, and 1.x's retired
// exports as stubs that throw their 2.0 form (a missing export can't carry a message).
export { compile, retime, Device, DeviceError, SolverError, DefinitionError, CallError, ResultError } from './api.js';
export { units, build, layer, combine, alloy, recorder, injector, photogeneration, recombination } from './kit.js';
export { ELEMENTARY_CHARGE, AVOGADRO, BOLTZMANN, FARADAY, GAS_CONSTANT, EPS0 } from './constants.js';

// The public types (src/types.js; `npm run types` emits them as declarations)
/** @typedef {import('./api.js').CompiledDevice} CompiledDevice */
/** @typedef {import('./types.js').Definition} Definition */
/** @typedef {import('./types.js').SpeciesDef} SpeciesDef */
/** @typedef {import('./types.js').MaterialDef} MaterialDef */
/** @typedef {import('./types.js').LibraryPiece} LibraryPiece */
/** @typedef {import('./types.js').RegionDef} RegionDef */
/** @typedef {import('./types.js').InterfaceDef} InterfaceDef */
/** @typedef {import('./types.js').ContactDef} ContactDef */
/** @typedef {import('./types.js').PortDef} PortDef */
/** @typedef {import('./types.js').BathDef} BathDef */
/** @typedef {import('./types.js').PortBathDef} PortBathDef */
/** @typedef {import('./types.js').MaterialSpeciesDef} MaterialSpeciesDef */
/** @typedef {import('./types.js').StatisticsDef} StatisticsDef */
/** @typedef {import('./types.js').ContactLink} ContactLink */
/** @typedef {import('./types.js').FaceLink} FaceLink */
/** @typedef {import('./types.js').GateRate} GateRate */
/** @typedef {import('./types.js').Capacitance} Capacitance */
/** @typedef {import('./types.js').ZeroCharge} ZeroCharge */
/** @typedef {import('./types.js').Numerics} Numerics */
/** @typedef {import('./types.js').BulkReactionDef} BulkReactionDef */
/** @typedef {import('./types.js').FaceReactionDef} FaceReactionDef */
/** @typedef {import('./types.js').LightDef} LightDef */
/** @typedef {import('./types.js').GridOptions} GridOptions */
/** @typedef {import('./types.js').Profile} Profile */
/** @typedef {import('./types.js').Waveform} Waveform */
/** @typedef {import('./types.js').Warning} Warning */
/** @typedef {import('./types.js').Controls} Controls */
/** @typedef {import('./types.js').AdvanceControls} AdvanceControls */
/** @typedef {import('./types.js').State} State */
/** @typedef {import('./types.js').From} From */
/** @typedef {import('./types.js').Probe} Probe */
/** @typedef {import('./types.js').SolveOptions} SolveOptions */
/** @typedef {import('./types.js').AdvanceOptions} AdvanceOptions */
/** @typedef {import('./types.js').Until} Until */
/** @typedef {import('./types.js').Level} Level */
/** @typedef {import('./types.js').ImpedanceOptions} ImpedanceOptions */
/** @typedef {import('./types.js').StabilityOptions} StabilityOptions */
/** @typedef {import('./types.js').BranchOptions} BranchOptions */
/** @typedef {import('./types.js').Diagnostics} Diagnostics */
/** @typedef {import('./types.js').Readouts} Readouts */
/** @typedef {import('./types.js').TerminalReadout} TerminalReadout */
/** @typedef {import('./types.js').InterfaceReadout} InterfaceReadout */
/** @typedef {import('./types.js').PortReadout} PortReadout */
/** @typedef {import('./types.js').AdvanceTrace} AdvanceTrace */
/** @typedef {import('./types.js').Impulse} Impulse */
/** @typedef {import('./types.js').SolveResult} SolveResult */
/** @typedef {import('./types.js').AdvanceResult} AdvanceResult */
/** @typedef {import('./types.js').ImpedanceResult} ImpedanceResult */
/** @typedef {import('./types.js').StabilityResult} StabilityResult */
/** @typedef {import('./types.js').BranchResult} BranchResult */
/** @typedef {import('./types.js').BranchPoint} BranchPoint */
/** @typedef {import('./types.js').BranchEvent} BranchEvent */
/** @typedef {import('./types.js').CarryResult} CarryResult */
/** @typedef {import('./types.js').Result} Result */
