/** A coherent spectrum for one polarization agrees bit for bit with both existing calls. */
import assert from 'node:assert/strict';
import * as js from '../src/js/index.js';
import { ANGLES, GRID_STACK, LAMBDAS, loadKernel, pointStack, sameBits } from './design.mjs';

const bare = { incident: 1, substrate: 1.5, layers: [] };
const wavelengths = Float64Array.from(LAMBDAS);

function spectrum(api, angle, pol) {
    const options = { angle, pol };
    const single = api.rtaSpectrumPolarized(GRID_STACK, wavelengths, options);
    const both = api.rtaSpectrum(GRID_STACK, wavelengths, options);
    assert.deepEqual(Object.keys(single), ['R', 'T', 'A']);
    for (const key of ['R', 'T', 'A']) {
        assert.ok(single[key] instanceof Float64Array);
        sameBits(single[key], both[key], `${key} selected from full spectrum`);
        sameBits(single[key], both[key + pol], `${key}${pol} from full spectrum`);
    }
    for (const [i, lambda] of wavelengths.entries()) {
        const theta = typeof angle === 'number' ? angle : angle[i];
        const expected = api.rta(pointStack(i), lambda, { angle: theta, pol });
        const point = { R: single.R[i], T: single.T[i], A: single.A[i] };
        sameBits(point, expected, `${pol} at ${lambda} nm, ${theta}°`);
    }
}

function invalid(api) {
    const run = (options, stack = bare) => api.rtaSpectrumPolarized(stack, wavelengths, options);
    for (const pol of [undefined, 'avg', 'S', 'unpolarized', 0, null]) {
        assert.throws(() => run({ pol }), /pol must be 's' or 'p'/);
        assert.throws(() => run({ pol, angle: ANGLES }), /pol must be 's' or 'p'/);
    }
    assert.throws(() => run(), /pol must be 's' or 'p'/);
    assert.throws(() => run({ pol: 's', angle: [30] }), /angle must be/);
    assert.throws(() => run({ pol: 'p', angles: ANGLES }), /unknown option 'angles'/);
    assert.throws(() => api.rtaSpectrumPolarized(bare, 550, { pol: 's' }), /wavelengths must be/);
    for (const incoherent of [true, false]) {
        const layers = [{ n: 1.5, d: 1e6, incoherent }];
        assert.throws(() => run({ pol: 's' }, { ...bare, layers }), /incoherent/);
    }
}

function check(api, name) {
    for (const pol of ['s', 'p']) {
        for (const angle of [0, 57, ANGLES, Float64Array.from(ANGLES)]) spectrum(api, angle, pol);
        const normal = api.rtaSpectrumPolarized(bare, [550], { pol });
        const { R, T, A } = api.rta(bare, 550, { pol });
        sameBits(normal, { R: [R], T: [T], A: [A] }, 'normal glass interface');
        const empty = api.rtaSpectrumPolarized(bare, [], { pol });
        sameBits(empty, { R: [], T: [], A: [] }, 'empty spectrum');
    }
    invalid(api);
    console.log(`PASS : single-polarization spectra (${name})`);
}

check(js, 'JavaScript');
check(await loadKernel(), 'WebAssembly');
