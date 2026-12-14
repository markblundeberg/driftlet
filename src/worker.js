// driftlet/worker: a compiled device whose verbs run in a Web Worker, so a page stays responsive while
// it solves. The same device and the same results as compile(def)'s, each verb a promise.
//
// CONTRACT
//
// compileInWorker(def, { worker? }) → Promise<WorkerDevice>: the definition compiled in a Worker (a
// classic blob: Worker that imports worker-thread.js, started here; or the Worker-like object worker gives, or
// a function returning one: { postMessage, onmessage or addEventListener, onerror?, terminate }). A
// definition compile refuses rejects with its DefinitionError, the same message.
// A WorkerDevice reads as a CompiledDevice does, synchronously: definition, terminals, x, gating. Its
// verbs solve, advance, impedance, stability, branch and carry take the same options and resolve with
// the same result, to the last bit: a result of this device (its readouts the worker's, posted; every
// getter a clone drops armed again, so a failed result's readouts throw their reason and 1.x's
// renames throw theirs). A wrong call rejects with the CallError (or ResultError) compile(def)'s device
// throws, the same message; a value postMessage can't clone (a function) rejects with a CallError
// saying so. regrid(grid) and edit(patch) resolve with a WorkerDevice in the same Worker, whose carry
// takes the states of every device of its lineage (this one, its regrids and edits, theirs) that the
// Worker still holds: a state posted there is a copy, found by its key among them.
// States cross both ways: from takes a state or a result of this device, or of compile(def) on the
// page's thread (a state belongs to its model, by key, whichever thread computed it), and a result
// of this device is from for a page's own compile(def) of the same definition.
// The helpers take its results as they take a local one's: traces, bandDiagram, speciesRole and
// level read the definition (here at once); particles, polarization and check read the compiled model,
// so the first of them on a device compiles it on the page's thread, once (check(r) also solves there).
// close() stops the Worker: every promise still owed, and every call after, rejects with a CallError.
// release() frees one device in the Worker now (a device an edit or a regrid replaced: a page that edits
// on every slider move would otherwise hold each compiled model until the page's side collects it); its
// calls after reject with a CallError; its results keep their readouts, and their states still carry,
// the Worker compiling the device again for it (a carry before the release is quicker, as live() does).
// Otherwise the devices the Worker holds are released when their WorkerDevice is collected
// (FinalizationRegistry, where there is one).
//
// (The implementation is src/worker-device.js; this entry exports WorkerDevice and compileInWorker alone.)
export { WorkerDevice, compileInWorker } from './worker-device.js';
