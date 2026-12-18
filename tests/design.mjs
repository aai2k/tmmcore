/**
 * Four Cauchy layers, one of them a metal, on dispersive glass.
 *
 * Cauchy indices n = A + B/λ² (B in nm²) with a constant k, as numbers and as
 * a jet in ω for the phase calls.
 */

import assert from 'node:assert/strict';
import { readFileSync, existsSync } from 'node:fs';
import { createRequire } from 'node:module';
import { omegaFromLambdaNm } from '../src/js/phase.js';
import * as J from '../src/js/jet.js';
import { instantiateTmmWasm } from '../src/wasm/index.js';

// A module declaring a function type that returns v128. Probe independently
// so that an invalid SIMD build fails the tests on a supported engine.
export const hasSimd = WebAssembly.validate(Uint8Array.of(0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123));

/** Resolve the same package exports as Node callers. */
export async function loadKernel(file = 'tmm_kernel.wasm') {
    if (!existsSync(new URL('../src/wasm/tmm_kernel.wasm', import.meta.url))) {
        console.log('SKIP : src/wasm/tmm_kernel.wasm not built. Build it with: npm run build:wasm');
        process.exit(0);
    }
    const path = createRequire(import.meta.url).resolve(`tmmcore/${file}`);
    return instantiateTmmWasm(readFileSync(path));
}

export const LAMBDAS = [420, 500, 550, 633, 800];
export const ANGLES = [0, 20, 40, 61, 79];

const material = (A, B, k) => ({
    n: lambda => A + B / (lambda * lambda),
    k: () => k,
    jet: lambda => {
        const lambdaJet = J.wavelengthOmegaJet(lambda, omegaFromLambdaNm(lambda));
        const inverseSquare = J.jetReciprocal(J.jetMultiply(lambdaJet, lambdaJet));
        return J.jetAdd(J.jetConstant(A, k), J.jetScale(inverseSquare, B));
    },
});

export const DESIGN = {
    incident: material(1, 0, 0),
    substrate: material(1.5, 4200, 0),
    layers: [
        [material(2.2, 4.0e4, 2e-4), 62],
        [material(1.44, 4.0e3, 0), 105],
        [material(0.15, 0, 3.2), 22],
        [material(2.2, 4.0e4, 2e-4), 41],
    ],
};
export const N = DESIGN.layers.length;

// The design as a stack, each value picked by `pick` from a function
// of λ: one value per wavelength for a grid call, one number for a point.
function stackOf(pick, jets) {
    const medium = m => (jets ? { n: pick(m.jet) } : { n: pick(m.n), k: pick(m.k) });
    return {
        incident: medium(DESIGN.incident),
        substrate: medium(DESIGN.substrate),
        layers: DESIGN.layers.map(([m, d]) => ({ ...medium(m), d })),
    };
}
const overGrid = f => LAMBDAS.map(f);
const atPoint = i => f => f(LAMBDAS[i]);
export const GRID_STACK = stackOf(overGrid, false);
export const GRID_JET_STACK = stackOf(overGrid, true);
export const pointStack = i => stackOf(atPoint(i), false);
export const pointJetStack = i => stackOf(atPoint(i), true);

export const counts = { values: 0 };

/** Every number in `expected` against the same place in `actual`, bit for bit. */
export function sameBits(actual, expected, what) {
    if (typeof expected === 'number') {
        counts.values++;
        if (!Object.is(actual, expected)) assert.fail(`${what}: ${actual} against ${expected}`);
        return;
    }
    if (expected === null) return assert.equal(actual, null, what);
    assert.ok(actual !== null && typeof actual === 'object', `${what}: missing`);
    if (ArrayBuffer.isView(expected) || Array.isArray(expected)) {
        assert.equal(actual.length, expected.length, `${what}: length`);
    }
    for (const name of Object.keys(expected)) sameBits(actual[name], expected[name], `${what}.${name}`);
}
