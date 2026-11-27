// Record the public API on the same cases in JavaScript and C (WebAssembly).
// Run from the repository root: node rust/tools/reference/public-api.mjs
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import * as js from '../../../src/js/index.js';

const wasmBytes = readFileSync(new URL('../../../src/wasm/tmm_kernel.wasm', import.meta.url));
const c = await js.instantiateTmmWasm(wasmBytes);
assert.ok(c, 'could not load the C kernel');

const wavelengths = [435, 550, 710, 920, 1030];
const angles = [0, 27, 42, 58, 63];
const silver = { n: 0.15, k: 3.2 };
const high = { n: wavelengths.map(lambda => 2.33 + 3000 / lambda ** 2), k: 0.001 };
const stack = {
    incident: { n: 1.08, k: 0.015 },
    substrate: { n: [1.53, 1.52, 1.51, 1.50, 1.49], k: 0.02 },
    layers: [
        { ...high, d: 86 },
        { n: 1.79, d: 0 },
        { n: 1.61, d: -1 },
        { ...silver, d: 23 },
        { n: 1.42, d: 147 },
    ],
};
const pointIndex = (medium, i) => ({
    n: Array.isArray(medium.n) ? medium.n[i] : medium.n,
    k: medium.k ?? 0,
});
const point = i => ({
    incident: pointIndex(stack.incident, i),
    substrate: pointIndex(stack.substrate, i),
    layers: stack.layers.map(layer => ({ ...pointIndex(layer, i), d: layer.d })),
});

const arrays = value => {
    if (ArrayBuffer.isView(value) || Array.isArray(value)) return Array.from(value, arrays);
    if (value !== null && typeof value === 'object') {
        return Object.fromEntries(Object.entries(value).map(([key, item]) => [key, arrays(item)]));
    }
    return value;
};

function compare(a, b, name) {
    if (a !== null && typeof a === 'object') {
        assert.deepEqual(Object.keys(a).sort(), Object.keys(b).sort(), name);
        for (const key of Object.keys(a)) compare(a[key], b[key], `${name}.${key}`);
        return;
    }
    if (Object.is(a, b)) return;
    assert.ok(Math.abs(a - b) <= 1e-12 + 1e-10 * Math.abs(b), `${name}: JS ${a}, C ${b}`);
}

function record(name, evaluate) {
    const reference = arrays(evaluate(c));
    compare(arrays(evaluate(js)), reference, name);
    return reference;
}

const candidates = [silver, { n: [1.54, 1.53, 1.52, 1.51, 1.50] }];
const fractions = [0.25, 0.75];
const index = 2;
const thicknesses = [0, -1, null, 37, 145, 6000];
const phaseGlass = wavelengths.map(lambda => {
    const wl = js.wavelengthOmegaJet(lambda, js.omegaFromLambdaNm(lambda));
    return js.jetAdd(js.jetConstant(1.49), js.jetScale(js.jetReciprocal(js.jetMultiply(wl, wl)), 3000));
});
const sines = phaseGlass.map(n => js.jetDivide(js.jetConstant(0.6), n));
const phaseStack = {
    incident: { n: phaseGlass },
    substrate: 1,
    layers: [{ n: 1.38, d: 135 }, { n: 2.11, k: 0.002, d: 75 }, { n: 1.63, d: 0 }],
};

const results = {
    stack, wavelengths, angles, candidates, fractions, index, thicknesses, phaseStack, sines,
    rta: record('rta', api => api.rta(point(index), wavelengths[index], { angle: angles[index] })),
    spectrum: record('rtaSpectrum', api => api.rtaSpectrum(stack, wavelengths, { angle: angles })),
    jacobian: record('jacobian', api => api.jacobian(point(index), wavelengths[index], { angle: angles[index] })),
    jacobian_spectrum: record('jacobianSpectrum', api => api.jacobianSpectrum(stack, wavelengths, { angle: angles })),
    hessian: record('hessian', api => api.hessian(point(index), wavelengths[index], { angle: angles[index] })),
    hessian_spectrum: record('hessianSpectrum', api => api.hessianSpectrum(stack, wavelengths, { angle: angles })),
    needle_scan: record('needleScan', api => api.needleScan(point(index), wavelengths[index], {
        angle: angles[index], candidates: candidates.map(n => pointIndex(n, index)), fractions,
    })),
    needle_scan_spectrum: record('needleScanSpectrum', api => api.needleScanSpectrum(stack, wavelengths, {
        angle: angles, candidates, fractions,
    })),
    phase: record('phaseSpectrum', api => api.phaseSpectrum(phaseStack, wavelengths, { sine: sines, pol: 'p' })),
    phase_jacobian: record('phaseJacobianSpectrum', api => api.phaseJacobianSpectrum(phaseStack, wavelengths, {
        sine: sines, pol: 'p',
    })),
    monitor: record('monitorCurve', api => api.monitorCurve(point(index), wavelengths[index], {
        angle: angles[index], top: silver, thicknesses: thicknesses.map(d => d ?? NaN),
    })),
    deposition: record('depositionSpectra', api => api.depositionSpectra(stack, wavelengths, { angle: angles })),
    growing: record('growingStack', api => {
        const handle = api.growingStack(stack, wavelengths, { angle: angles });
        try {
            const base = handle.sample(0);
            handle.setTop(silver);
            const opaque = handle.sample(6000);
            handle.setTop(high);
            return [base, opaque, handle.sample(37)];
        } finally {
            handle.free();
        }
    }),
};

writeFileSync(new URL('../../tests/data/public-api.json', import.meta.url), JSON.stringify(results) + '\n');
