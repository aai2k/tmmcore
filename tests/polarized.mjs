/** A coherent spectrum for one polarization agrees bit for bit with both existing calls. */
import assert from 'node:assert/strict';
import * as js from '../src/js/index.js';
import { ANGLES, GRID_STACK, LAMBDAS, hasSimd, loadKernel, pointStack, sameBits } from './design.mjs';

const bare = { incident: 1, substrate: 1.5, layers: [] };
const wavelengths = Float64Array.from(LAMBDAS);

function spectrum(api, angle, pol, { stack, grid = wavelengths, at = () => stack }) {
    const options = { angle, pol };
    const single = api.rtaSpectrumPolarized(stack, grid, options);
    const both = api.rtaSpectrum(stack, grid, options);
    assert.deepEqual(Object.keys(single), ['R', 'T', 'A']);
    for (const key of ['R', 'T', 'A']) {
        assert.ok(single[key] instanceof Float64Array);
        sameBits(single[key], both[key], `${key} selected from full spectrum`);
        sameBits(single[key], both[key + pol], `${key}${pol} from full spectrum`);
    }
    for (const [i, lambda] of grid.entries()) {
        const theta = typeof angle === 'number' ? angle : angle[i];
        const expected = api.rta(at(i), lambda, { angle: theta, pol });
        const point = { R: single.R[i], T: single.T[i], A: single.A[i] };
        assert.ok(Object.values(expected).every(Number.isFinite), `nonfinite point at ${lambda} nm, ${theta}°`);
        sameBits(point, expected, `${pol} at ${lambda} nm, ${theta}°`);
    }
}

function transparent(api, pol) {
    const angles = [0, 45, 37, 61, 64, -0, -29, 55, 80];
    const film = n => ({ ...bare, layers: [{ n, d: 60 }, { n: 1.46, d: 95 }, { n, d: 120 }] });
    // Cover every remainder for both two- and four-wavelength groups.
    for (const size of [2, 3, 6, 7, 8, 9]) {
        const grid = Float64Array.from({ length: size }, (_, i) => 400 + i * 37.5);
        const high = grid.map((_, i) => 2.4 - i * 0.01);
        for (const angle of [0, 57, angles.slice(0, size)]) {
            spectrum(api, angle, pol, { grid, stack: film(high), at: i => film(high[i]) });
        }
    }
}

function absorbing(api, pol) {
    // A clear pair, a pair with loss in just one lane, a lossy pair and a tail.
    // Keep multiplying through clear films after the complex product starts.
    const grid = [415, 460, 495, 540, 595, 650, 735];
    const losses = [0, -0, 0.0005, 0, 0.02, 0.1, 0.2];
    const cap = { n: 2.2, d: 60 };
    const metal = { n: 0.15, k: 3.2, d: 22 };
    const spacer = { n: 1.46, d: 95 };
    const film = k => ({ n: 2.1, k, d: 75 });
    const coating = k => ({ ...bare, layers: [cap, film(k), spacer, metal, spacer, cap] });
    for (const angle of [0, 45, [0, 62, -23, 39, 81, -0, 54]]) {
        spectrum(api, angle, pol, { grid, stack: coating(losses), at: i => coating(losses[i]) });
    }

    // One lane reaches the opaque correction after a shared absorbing prefix.
    const opaque = k => ({ ...bare, layers: [metal, { n: 2, k, d: 5000 }, spacer] });
    const thick = [0.01, 1, 0.2, 0, 0, 0.7, 0.1];
    spectrum(api, 42, pol, { grid, stack: opaque(thick), at: i => opaque(thick[i]) });
}

function limits(api, pol) {
    // Only the stop band reaches the threshold for rescaling the product.
    const pair = [{ n: 2, d: 68.75 }, { n: 1, d: 137.5 }];
    spectrum(api, 0, pol, {
        grid: [550, 690, 510, 611, 732],
        stack: { ...bare, layers: Array(360).fill(pair).flat() },
    });
    // For n = 2 to 1, the sine of the second angle rounds to exactly 0.5.
    const angles = [28, 30.000000000000004, 30, 30.00000000000001, 65];
    const gap = { incident: 2, substrate: 2, layers: [{ n: 1, d: 120 }] };
    spectrum(api, angles, pol, { stack: gap });
    const coated = [{ n: 2.1, k: 0.0005, d: 65 }, ...gap.layers, { n: 2.3, d: 50 }];
    spectrum(api, angles, pol, { stack: { ...gap, layers: coated } });
    spectrum(api, angles, pol, { stack: { ...gap, substrate: 1, layers: [{ n: 1.5, d: 90 }] } });
    spectrum(api, [0, 89.9999999, 60, 90, 45], pol, { stack: { ...bare, layers: gap.layers } });

    // Only some wavelengths need the opaque-layer correction and matrix rescaling.
    const losses = [0, 1, 0, 0.7, 0.01];
    for (const incident of [1, { n: 1.5, k: 0.01 }]) {
        const thick = k => ({
            incident, substrate: { n: 1.52, k: 0.02 },
            layers: Array.from({ length: 6 }, () => ({ n: 2, k, d: 5000 })),
        });
        spectrum(api, ANGLES, pol, { stack: thick(losses), at: i => thick(losses[i]) });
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
        for (const angle of [0, 57, ANGLES, Float64Array.from(ANGLES)]) {
            spectrum(api, angle, pol, { stack: GRID_STACK, at: pointStack });
        }
        transparent(api, pol);
        absorbing(api, pol);
        limits(api, pol);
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
check(await loadKernel(), 'scalar WebAssembly');
if (hasSimd) check(await loadKernel('tmm_kernel_simd.wasm'), 'SIMD WebAssembly');
