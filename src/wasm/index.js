/**
 * The C kernel built to WebAssembly. Load it with instantiateTmmWasm() or
 * initTmmWasmFromUrl(), then call the package's calls on the instance under
 * the same names, with the same arguments and results. The stack calls
 * and coefficient-jet calls are in src/js/calls.js. The instance also
 * offers the jet arithmetic of src/js/jet.js and omegaFromLambdaNm.
 *
 * The bindings are split by area as the C sources are: rta.js, growing.js,
 * derivatives.js, phase.js and jet.js, on the kernel memory of memory.js.
 * loader.js loads the module and wraps an instance.
 */

export {
    TmmWasmInstance, instantiateTmmWasm, initTmmWasmFromUrl, setTmmWasmEnabled,
    __setTmmWasmInstanceForTest, initTmmWasmMainThread, getTmmWasmBytesForWorker,
    noteTmmWasmBytes, awaitTmmWasmReady, isTmmWasmEnabled, isTmmWasmReady,
    tmmWasmActive, getTmmWasm,
} from './loader.js';
