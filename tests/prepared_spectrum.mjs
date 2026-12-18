/** A prepared spectrum must give the same nine arrays as a fresh call at each thickness vector. */
import assert from 'node:assert/strict';
import * as js from '../src/js/index.js';
import { TmmWasmInstance } from '../src/wasm/index.js';
import { ANGLES, GRID_STACK, LAMBDAS, hasSimd, loadKernel } from './design.mjs';

const bare = { incident: 1, substrate: 1.52, layers: [] };
const film = { ...bare, layers: [{ n: 1.38, d: 60 }] };

function withThicknesses(stack, d) {
    return { ...stack, layers: stack.layers.map((layer, i) => ({ ...layer, d: d[i] })) };
}

function snapshot(api, angle, pol) {
    const stack = structuredClone(GRID_STACK);
    stack.layers[0].n = Float64Array.from(stack.layers[0].n);
    const wavelengths = Float64Array.from(LAMBDAS);
    const options = { angle: typeof angle === 'number' ? angle : Float64Array.from(angle), pol };
    const band = api.prepareRtaSpectrum(stack, wavelengths, options);
    wavelengths.fill(550);
    options.angle.fill?.(0);
    options.pol = 'p';
    stack.incident.n.fill(1.4);
    stack.substrate.n.fill(1);
    stack.layers[0].n.fill(1);
    stack.layers[2].k.fill(0);
    stack.layers.reverse();
    const reference = d => api.rtaSpectrum(withThicknesses(GRID_STACK, d), LAMBDAS, { angle, pol });
    try {
        const d = Float64Array.of(12, 144, 7, 85);
        const first = band.evaluate(d);
        const expected = reference(d);
        assert.deepEqual(first, expected);
        d.set([0, -1, 21, 100]);
        const second = band.evaluate(d);
        assert.deepEqual(second, reference(d));
        assert.deepEqual(first, expected, 'a later evaluation overwrote an earlier result');
        second.R.fill(7);
        second.Ts.fill(7);
        assert.deepEqual(band.evaluate(Array.from(d)), reference(d));
    } finally {
        band.free();
    }
}

function mixed(api) {
    const stack = { ...bare, layers: [{ n: 2.2, d: 72 }, { n: 1.5, k: 1e-6, d: 0 }, { n: 1.4, d: 90 }] };
    const flagged = structuredClone(stack);
    flagged.layers[1].incoherent = true;
    const mask = [false, true, false];
    const options = { angle: 45 };
    const inline = api.prepareRtaSpectrum(flagged, LAMBDAS, options);
    const separate = api.prepareRtaSpectrumMixed(stack, mask, LAMBDAS, options);
    flagged.layers[1].incoherent = false;
    mask.fill(false);
    try {
        // The middle layer is initially absent, then thick, absent and thick again.
        for (const glass of [0, 1e6, -1, 0, 2e6]) {
            const d = [65, glass, 101];
            const trial = withThicknesses(stack, d);
            const expected = api.rtaSpectrumMixed(trial, [false, true, false], LAMBDAS, options);
            if (glass > 0) assert.notDeepEqual(expected, api.rtaSpectrum(trial, LAMBDAS, options));
            assert.deepEqual(inline.evaluate(d), expected);
            assert.deepEqual(separate.evaluate(d), expected);
        }
    } finally {
        inline.free();
        separate.free();
    }
}

function boundaryCases(api) {
    for (const stack of [bare, film]) {
        for (const grid of [[], [550]]) {
            const band = api.prepareRtaSpectrum(stack, grid);
            const thicknesses = stack.layers.map(layer => layer.d);
            assert.deepEqual(band.evaluate(thicknesses), api.rtaSpectrum(stack, grid));
            band.free();
        }
    }
    const prepare = opts => api.prepareRtaSpectrum(film, LAMBDAS, opts);
    assert.throws(() => prepare({ pol: 'P' }), /pol/);
    assert.throws(() => prepare({ angle: [23] }), /angle/);
    assert.throws(() => api.prepareRtaSpectrum(film, 550), /wavelengths/);
    assert.throws(() => api.prepareRtaSpectrumMixed(film, [1], LAMBDAS), /incoherent/);
    const flagged = { ...bare, layers: [{ n: 1.5, d: 0, incoherent: true }] };
    assert.throws(() => api.prepareRtaSpectrumMixed(flagged, [true], LAMBDAS), /incoherent/);

    const band = prepare();
    for (const bad of [null, undefined, [], [1, 2], 65, ['65'], new Array(1), [false]]) {
        assert.throws(() => band.evaluate(bad), /thickness/);
    }
    assert.deepEqual(band.evaluate(Float32Array.of(60)), api.rtaSpectrum(film, LAMBDAS));
    // Reading the vector can execute caller code before the kernel starts.
    const reentrant = Object.defineProperty([60], 0, { get() { band.free(); return 60; } });
    assert.throws(() => band.evaluate(reentrant), /freed/);
    band.free();
    assert.throws(() => band.evaluate([60]), /freed/);
}

function wasmMemory(api) {
    // Growing memory during allocation detaches source views of the same heap.
    const ptr = api.malloc(8 * LAMBDAS.length);
    const n = new Float64Array(api.memory.buffer, ptr, LAMBDAS.length).fill(1.38);
    const malloc = api.malloc;
    let band;
    try {
        api.malloc = bytes => {
            api.memory.grow(1);
            return malloc(bytes);
        };
        band = api.prepareRtaSpectrum({ ...bare, layers: [{ n, d: 60 }] }, LAMBDAS);
    } finally {
        api.malloc = malloc;
        api.free(ptr);
    }

    const evaluate = api._tmm_prepared_rta_spectrum_evaluate;
    try {
        const expected = api.rtaSpectrum(film, LAMBDAS);
        const first = band.evaluate([60]);
        api.memory.grow(1);
        assert.deepEqual(first, expected);
        // A failed call must never return the previous spectrum from scratch.
        api._tmm_prepared_rta_spectrum_evaluate = () => 0;
        assert.throws(() => band.evaluate([20]), /failed/);
        api._tmm_prepared_rta_spectrum_evaluate = evaluate;
        assert.deepEqual(band.evaluate([60]), expected);
    } finally {
        api._tmm_prepared_rta_spectrum_evaluate = evaluate;
        band.free();
    }
}

function cachedModule(api) {
    const exports = { ...api.exports };
    delete exports._initialize;
    delete exports.__wasm_call_ctors;
    delete exports.tmm_prepared_rta_spectrum_free;
    assert.throws(() => new TmmWasmInstance({ exports }), /tmm_prepared_rta_spectrum_free/);
    delete exports.tmm_prepare_rta_spectrum;
    delete exports.tmm_prepared_rta_spectrum_evaluate;
    const cached = new TmmWasmInstance({ exports });
    const band = cached.prepareRtaSpectrum(film, LAMBDAS);
    try {
        assert.deepEqual(cached.rtaSpectrum(film, LAMBDAS), api.rtaSpectrum(film, LAMBDAS));
        assert.deepEqual(band.evaluate([60]), js.rtaSpectrum(film, LAMBDAS));
    } finally {
        band.free();
        cached.free(cached._scratchPtr);
    }
}

function check(api, name) {
    for (const pol of ['avg', 's', 'p']) {
        for (const angle of [0, 45, ANGLES]) snapshot(api, angle, pol);
    }
    mixed(api);
    boundaryCases(api);
    if (api.memory) {
        wasmMemory(api);
        cachedModule(api);
    }
    console.log(`PASS : prepared spectra (${name})`);
}

check(js, 'JavaScript');
check(await loadKernel(), 'scalar WebAssembly');
if (hasSimd) check(await loadKernel('tmm_kernel_simd.wasm'), 'SIMD WebAssembly');
